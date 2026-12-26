// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "drivensubstructure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
#include <Eigen/Dense>
#include "fem/interpolator.hpp"
#include "fem/substructure.hpp"
#include "fem/substructuremodel.hpp"
#include "linalg/blockcyclic.hpp"
#include "linalg/hierarchicalschur.hpp"
#include "linalg/lowertriangle.hpp"
#include "linalg/nesteddissection.hpp"
#include "linalg/orthog.hpp"
#include "linalg/rap.hpp"
#include "linalg/schurfactory.hpp"
#include "models/portexcitations.hpp"
#include "models/romoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"

namespace palace
{

namespace
{

// Free a vector's storage (v = {} empties it but keeps its capacity).
template <typename V>
void Release(V &v)
{
  V().swap(v);
}

// The assembled real (imag = false) or imaginary part of an operator, if any, owned. The
// assembly reads the eliminated true DOFs on the host through the operator's alias of the
// list of the space operator, which on MFEM's debug device protects the list's device copy
// without the list's record of it: a read of the list itself on the host restores it, for
// its next read on the device (in GetExcitationVector, to expand the environment).
std::unique_ptr<mfem::HypreParMatrix> StealPart(const ComplexOperator *A, bool imag,
                                                const mfem::Array<int> &eliminated)
{
  const auto *part =
      A ? dynamic_cast<const ParOperator *>(imag ? A->Imag() : A->Real()) : nullptr;
  auto X = part ? part->StealParallelAssemble() : nullptr;
  eliminated.HostRead();
  return X;
}

}  // namespace

DrivenSubstructure::DrivenSubstructure(SpaceOperator &space_op,
                                       const std::vector<int> &region_attributes,
                                       const std::vector<int> &environment_attributes,
                                       LinearSolver solver, SymbolicFactorization ordering,
                                       bool expand, bool nested_dissection,
                                       EnvironmentCondensation condensation,
                                       long long leaf_rows, double compression_tol)
  : DrivenSubstructure(space_op, region_attributes, environment_attributes, nullptr, 0, 1.0,
                       solver, ordering, expand, nested_dissection, condensation, leaf_rows,
                       compression_tol)
{
}

DrivenSubstructure::DrivenSubstructure(SpaceOperator &space_op,
                                       const std::vector<int> &region_attributes,
                                       const std::vector<int> &environment_attributes,
                                       const DrivenSubstructureModel &model,
                                       int region_mesh_interface, double length_scale)
  : DrivenSubstructure(space_op, region_attributes, environment_attributes, &model,
                       region_mesh_interface, length_scale, LinearSolver::DEFAULT,
                       SymbolicFactorization::DEFAULT, false, false,
                       EnvironmentCondensation::DEFAULT, kNestedDissectionLeafRows, 0.0)
{
}

DrivenSubstructure::DrivenSubstructure(
    SpaceOperator &space_op, const std::vector<int> &region_attributes,
    const std::vector<int> &environment_attributes, const DrivenSubstructureModel *saved,
    int region_mesh_interface, double length_scale, LinearSolver solver,
    SymbolicFactorization ordering, bool expand, bool nested_dissection,
    EnvironmentCondensation condensation, long long leaf_rows, double compression_tol)
  : space_op(space_op), solver(solver), ordering(ordering), online(saved != nullptr),
    expand(expand), nested_dissection(nested_dissection), condensation(condensation),
    leaf_rows(leaf_rows), compression_tol(compression_tol), region_attrs(region_attributes)
{
  MFEM_VERIFY(compression_tol >= 0.0 &&
                  (compression_tol == 0.0 ||
                   (!online && condensation == EnvironmentCondensation::HIERARCHICAL)),
              "The compression of the condensation of the environment needs its "
              "hierarchical condensation (\"Condensation\": \"Hierarchical\"), offline!");
  // The hierarchical condensation factors its leaves by MUMPS.
  if (!online && condensation == EnvironmentCondensation::HIERARCHICAL)
  {
    MFEM_VERIFY(SchurSolverFor(solver, SchurKind::ENVIRONMENT) == LinearSolver::MUMPS,
                "The hierarchical condensation of the environment needs MUMPS!");
  }
  env.attrs = environment_attributes;
  const auto &fes = space_op.GetNDSpace().Get();
  const auto &mesh = *fes.GetParMesh();
  CheckSubstructuringAttributes(mesh, region_attrs, env.attrs);
  fp_centers =
      saved ? saved->fp_centers
            : palace::FingerprintCenters(space_op.GetNDSpace().GetParMesh(), env.attrs);

  // Interface DOFs: on region and environment elements; environment (region) interior: on
  // environment (region) elements only; all without the Dirichlet DOFs.
  mfem::Array<int> rm, em;
  {
    mfem::Array<int> ra(region_attrs.data(), static_cast<int>(region_attrs.size())),
        ea(env.attrs.data(), static_cast<int>(env.attrs.size()));
    MarkInterfaceTrueDofs(const_cast<mfem::ParFiniteElementSpace &>(fes), ra, ea, rm, em);
  }
  const int nt = fes.GetTrueVSize();
  std::vector<char> dbc(nt, 0);
  const auto &dbc_list = space_op.GetNDDbcTDofLists().back();
  const int *dl = dbc_list.HostRead();
  for (int q = 0; q < dbc_list.Size(); q++)
  {
    dbc[dl[q]] = 1;
  }
  MPI_Comm comm = fes.GetComm();

  // A mesh of the region alone (online): Γ also holds the region's DOFs on Γ's faces at the
  // points of the saved interface DOFs, where the environment was cut off.
  std::vector<char> cut(nt, 0);
  // With the saved model, the mesh holds its environment or, read as the region alone, the
  // model's collar (see AddModelCollar).
  region_only = saved && region_mesh_interface > 0;
  if (region_only)
  {
    std::vector<char> region_side(nt);
    for (int i = 0; i < nt; i++)
    {
      region_side[i] = rm[i] && !em[i] && !dbc[i];
    }
    cut = RegionMeshInterface(const_cast<mfem::ParFiniteElementSpace &>(fes), region_side,
                              {}, saved->signatures, saved->sig_w, region_mesh_interface,
                              length_scale);
  }
  iface = SubstructureInterface(ClassifyInterfaceTrueDofs(rm, em, dbc, cut),
                                fes.GetMyTDofOffset(), comm);
  for (int i = 0; i < nt; i++)
  {
    if (!iface.gamma[i] && !iface.env_int[i])
    {
      env.pinned.Append(i);
    }
  }

  // Wave ports: each inside the region or the environment, away from Γ, so that its modal
  // terms (if active) border the environment's system or are the region's, and its overlap
  // is a functional of that side's field.
  for (const auto &[idx, data] : space_op.GetWavePortOp())
  {
    const auto &list = data.GetAttrList();
    auto mark = BoundaryTrueDofs(std::vector<int>(list.begin(), list.end()));
    double n[3] = {0.0, 0.0, 0.0};  // environment interior, interface, region interior
    for (int i = 0; i < nt; i++)
    {
      n[0] += mark[i] && iface.env_int[i];
      n[1] += mark[i] && iface.gamma[i];
      n[2] += mark[i] && iface.region_int[i];
    }
    Mpi::GlobalSum(3, n, comm);
    MFEM_VERIFY(
        n[1] == 0.0 && (n[0] == 0.0 || n[2] == 0.0),
        "Wave port " << idx
                     << " touches the substructuring interface: wave ports must lie "
                        "inside the region or the environment!");
    if (n[0] > 0.0)
    {
      env.wave_ports.push_back(idx);
    }
    wave_port_dofs[idx] = std::move(mark);
  }
}

std::vector<int> DrivenSubstructure::EnvironmentWavePorts() const
{
  return env.wave_ports;
}

std::vector<std::pair<int, WavePortOperator::ModalCorrectionTerm>>
DrivenSubstructure::ModalTerms(const Side &side, double omega)
{
  // The terms of the side's active wave ports (each term carries its port).
  std::vector<std::pair<int, WavePortOperator::ModalCorrectionTerm>> terms;
  if (side.wave_ports.empty())
  {
    return terms;
  }
  for (auto &term : space_op.GetWavePortOp().GetModalCorrectionTerms(
           omega, space_op.GetNDSpace(), space_op.GetNDDbcTDofLists().back()))
  {
    const int port = term.port;
    if (std::ranges::find(side.wave_ports, port) != side.wave_ports.end())
    {
      terms.emplace_back(port, std::move(term));
    }
  }
  return terms;
}

DrivenSubstructure::~DrivenSubstructure() = default;

std::vector<std::unique_ptr<mfem::HypreParMatrix>>
DrivenSubstructure::ExtraParts(const Side &side, double omega)
{
  std::unique_ptr<ComplexOperator> A2;
  {
    AssemblyDomains::Restriction restriction(space_op.GetAssemblyDomains(), side.attrs);
    A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
  }
  std::vector<std::unique_ptr<mfem::HypreParMatrix>> X(2);
  for (int p = 0; p < 2; p++)
  {
    X[p] = StealPart(A2.get(), p == 1, space_op.GetEliminatedTrueDofs());
    if (X[p])
    {
      X[p]->EliminateBC(side.pinned, Operator::DIAG_ZERO);
    }
  }
  return X;
}

namespace
{

// A(ω) = K + iω C - ω² M + A2(ω): the coefficients of the parts Kr, Ki, Cr, Ci, Mr, Mi, and
// of A2r, A2i.
std::array<std::complex<double>, 8> Coefficients(double omega)
{
  const double w2 = omega * omega;
  return {1.0, {0.0, 1.0}, {0.0, omega}, -omega, -w2, {0.0, -w2}, 1.0, {0.0, 1.0}};
}

// The parts of imaginary coefficients, Ki, Cr and Mi, which a real system has on the
// unknowns of its complex terms alone.
constexpr std::array<int, 3> kImaginaryParts = {1, 2, 5};

// The default most elements of the environment in a leaf of the hierarchical condensation,
// in their unknowns (see Factor): the fastest leaves on large chips at second and third
// order.
constexpr long long kLeafElements = 3000000;

// The tiles of the hierarchical condensation's fronts in block low-rank form, the block
// size of their grids (see EliminateFrontBlr): tiles of 256 leave the panels' updates about
// as few dense flops as tiles of 512, with half the solve of each panel's tile column.
constexpr int kBlrTile = 256;

// The default most processes of a leaf of the hierarchical condensation, about (see
// Factor): MUMPS's partial factorization of a large leaf gains little beyond them.
constexpr long long kLeafProcesses = 128;

// The most unknowns of complex terms of a real system, unless Γ has more (their dense
// elimination costs about as much as the factorization of S_E at that size), and at most
// half its rows (beyond which a complex factorization costs no more).
constexpr long long kComplexTermUnknowns = 4096;

// A coefficient in the arithmetic of the system: its real part for a real one.
template <typename T>
T Coefficient(std::complex<double> c)
{
  if constexpr (std::is_same_v<T, double>)
  {
    return c.real();
  }
  else
  {
    return c;
  }
}

}  // namespace

void DrivenSubstructure::Setup(Side &side, double omega, int ny,
                               const VectorFunction &vector)
{
#if defined(MFEM_USE_MUMPS)
  static_assert(std::is_same_v<MUMPS_INT, int>, "MUMPS_INT must be a 32-bit int!");
#endif
  // The factored system is the side's interior and Γ, numbered by rank (see SideSystem):
  // the pinned DOFs would be identity rows, and MUMPS's per-rank workspace grows with the
  // system size.
  const auto &fes = space_op.GetNDSpace().Get();
  MPI_Comm comm = fes.GetComm();
  const int nt = fes.GetTrueVSize();
  std::vector<char> keep(nt, 1);
  for (int i : side.pinned)
  {
    keep[i] = 0;
  }

  // The frequency-independent parts, assembled once and one at a time: the pattern of the
  // stiffness matrix on the system, which contains those of the other parts, coupling DOFs
  // of elements of the side.
  side.system.reset();
  for (int op = 0; op < 3; op++)
  {
    auto parts = SideParts(side, op);
    for (int p = 0; p < 2; p++)
    {
      const auto &X = parts[p];
      if (op == 0 && p == 0)
      {
        MFEM_VERIFY(X, "Missing stiffness matrix of a substructure operator!");
        side.system = std::make_unique<SideSystem>(
            std::vector<const mfem::HypreParMatrix *>{X.get()}, keep);
        side.system->parts.resize(6);
      }
      else if (X)
      {
        auto &part = side.system->parts[2 * op + p];
        part.assign(side.system->parts[0].size(), 0.0);
        side.system->AddPart(*X, 1.0, part);
      }
    }
  }
  auto &sys = *side.system;

  // The modal terms of the side's wave ports border the system, with an extra unknown per
  // term on the last rank, against the DOFs of the term's port. Its diagonal is -σ and its
  // entries √(gσ) s, with σ the largest diagonal entry of the side's operator at this
  // frequency, so that the bordering does not change the scale of the factored matrix.
  const auto terms = ModalTerms(side, omega);
  {
    const auto coef = Coefficients(omega);
    side.border = 0.0;
    for (std::size_t q = 0; q < sys.irn.size(); q++)
    {
      if (sys.irn[q] == sys.jcn[q])
      {
        std::complex<double> d = 0.0;
        for (int p = 0; p < 6; p++)
        {
          d += sys.parts[p].empty() ? 0.0 : coef[p] * sys.parts[p][q];
        }
        side.border = std::max(side.border, std::abs(d));
      }
    }
    Mpi::GlobalMax(1, &side.border, comm);
    side.border = (side.border > 0.0) ? side.border : 1.0;
  }
  const int nterm = static_cast<int>(terms.size());
  const bool last = (Mpi::Rank(comm) == Mpi::Size(comm) - 1);
  MFEM_VERIFY(sys.n_glob + nterm + ny <= std::numeric_limits<int>::max(),
              "The system of the environment needs fewer than 2^31 unknowns (32-bit "
              "indices)!");
  side.term_ports.clear();
  side.term_dofs.assign(nterm, {});
  for (int t = 0; t < nterm; t++)
  {
    side.term_ports.push_back(terms[t].first);
    const auto &mark = wave_port_dofs.at(terms[t].first);
    const int row = static_cast<int>(sys.n_glob + t + 1);
    for (int i = 0; i < nt; i++)
    {
      if (mark[i] && sys.Index(i) >= 0)
      {
        side.term_dofs[t].push_back(i);
        sys.irn.push_back(row);
        sys.jcn.push_back(static_cast<int>(sys.Index(i) + 1));
      }
    }
    if (last)
    {
      sys.irn.push_back(row);
      sys.jcn.push_back(row);
      sys.rows.push_back(-1);
    }
  }

  // The vectors y border the system after the modal terms, an extra unknown per vector on
  // the last rank, a Schur variable, against the DOFs of its support: its nonzeros, and the
  // DOFs of the side's wave ports it touches, whose modes change with the frequency.
  const int nwp = static_cast<int>(side.wave_ports.size());
  std::vector<const char *> port_mark(nwp);
  for (int p = 0; p < nwp; p++)
  {
    port_mark[p] = wave_port_dofs.at(side.wave_ports[p]).data();
  }
  std::vector<double> big(ny, 0.0), touch(static_cast<std::size_t>(ny) * nwp, 0.0);
  std::vector<std::vector<int>> nonzeros(ny);
  ComplexVector y;
  std::vector<HYPRE_BigInt> rows;  // the system rows off Γ of the complex terms (see below)
  long long imag_terms = 0;        // and the entries of all of them, on Γ too
  for (int k = 0; k < ny; k++)
  {
    vector(k, y);
    const double *yr = y.Real().HostRead(), *yi = y.Imag().HostRead();
    for (int i = 0; i < y.Size(); i++)
    {
      if (sys.Index(i) >= 0 && (yr[i] != 0.0 || yi[i] != 0.0))
      {
        nonzeros[k].push_back(i);
        big[k] = std::max(big[k], std::abs(std::complex<double>(yr[i], yi[i])));
        if (yi[i] != 0.0)
        {
          imag_terms++;
          if (iface.index[i] < 0)
          {
            rows.push_back(sys.Index(i));
          }
        }
        for (int p = 0; p < nwp; p++)
        {
          touch[static_cast<std::size_t>(k) * nwp + p] += port_mark[p][i];
        }
      }
    }
  }
  y = ComplexVector();
  Mpi::GlobalMax(ny, big.data(), comm);
  Mpi::GlobalMax(ny * nwp, touch.data(), comm);
  side.border_dofs.assign(ny, {});
  side.border_scale.assign(ny, 1.0);
  for (int k = 0; k < ny; k++)
  {
    side.border_scale[k] = (big[k] > 0.0) ? side.border / big[k] : 1.0;
    const int row = static_cast<int>(sys.n_glob + nterm + k + 1);
    auto nz = nonzeros[k].begin();
    for (int i = 0; i < nt; i++)
    {
      bool in = (nz != nonzeros[k].end() && *nz == i);
      nz += in;
      for (int p = 0; !in && p < nwp; p++)
      {
        in = sys.Index(i) >= 0 && touch[static_cast<std::size_t>(k) * nwp + p] > 0.0 &&
             port_mark[p][i];
      }
      if (in)
      {
        side.border_dofs[k].push_back(i);
        sys.irn.push_back(row);
        sys.jcn.push_back(static_cast<int>(sys.Index(i) + 1));
      }
    }
    std::vector<int>().swap(nonzeros[k]);
    if (last)
    {
      sys.rows.push_back(-1);
    }
  }
  // The system is real at every frequency but for its complex terms if A2(ω) has no
  // imaginary part and no modal terms border it: the rows off Γ of its entries of imaginary
  // coefficients (Ki, Cr and Mi, symmetric) and of the imaginary entries of its bordering
  // vectors then join the Schur variables, if few (as for an environment lossless but for
  // its lumped ports), so that it is factored in real arithmetic and they are eliminated
  // densely in complex arithmetic (see Condense), their factors kept with expand (see
  // SolveRealEnvironment).
  auto extra = ExtraParts(side, omega);
  side.extra = extra[0] || extra[1];
  const auto gamma = sys.Indices(iface.tdofs);
  std::vector<std::pair<HYPRE_BigInt, int>> gamma_pos(gamma.size());
  for (std::size_t g = 0; g < gamma.size(); g++)
  {
    gamma_pos[g] = {gamma[g], static_cast<int>(g)};
  }
  std::ranges::sort(gamma_pos);
  auto on_gamma = [&gamma_pos](HYPRE_BigInt r)
  {
    const auto it = std::ranges::lower_bound(gamma_pos, std::make_pair(r, -1));
    return (it != gamma_pos.end() && it->first == r) ? it->second : -1;
  };
  std::vector<std::size_t> imag_q;
  for (std::size_t q = 0; q < sys.parts[0].size(); q++)
  {
    bool imag = false;
    for (int p : kImaginaryParts)
    {
      imag = imag || (!sys.parts[p].empty() && sys.parts[p][q] != 0.0);
    }
    if (imag)
    {
      imag_q.push_back(q);
      for (const HYPRE_BigInt r :
           {HYPRE_BigInt(sys.irn[q] - 1), HYPRE_BigInt(sys.jcn[q] - 1)})
      {
        if (on_gamma(r) < 0)
        {
          rows.push_back(r);
        }
      }
    }
  }
  std::ranges::sort(rows);
  rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
  // Gathered if few on all the processes (a row of them being on few processes). Complex
  // terms on Γ alone (an impedance on Γ, say) have no unknowns off Γ to eliminate them by,
  // and a real condensation would leave them out: such a system is complex.
  const long long most = std::max<long long>(iface.size, kComplexTermUnknowns);
  long long counts[2] = {static_cast<long long>(rows.size()),
                         imag_terms + static_cast<long long>(imag_q.size())};
  Mpi::GlobalSum(2, counts, comm);
  side.real = !extra[1] && terms.empty() && counts[0] <= 8 * most &&
              (counts[0] > 0 || counts[1] == 0);
  if (side.real)
  {
    const int nranks = Mpi::Size(comm), m = static_cast<int>(rows.size());
    std::vector<int> cnt(nranks), dsp(nranks, 0);
    MPI_Allgather(&m, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
    std::partial_sum(cnt.begin(), cnt.end() - 1, dsp.begin() + 1);
    std::vector<HYPRE_BigInt> all(static_cast<std::size_t>(dsp.back()) + cnt.back());
    MPI_Allgatherv(rows.data(), m, HYPRE_MPI_BIG_INT, all.data(), cnt.data(), dsp.data(),
                   HYPRE_MPI_BIG_INT, comm);
    std::ranges::sort(all);
    all.erase(std::unique(all.begin(), all.end()), all.end());
    side.real = static_cast<long long>(all.size()) <= most &&
                2 * static_cast<long long>(all.size()) <= sys.n_glob;
    side.complex_rows = side.real ? std::move(all) : std::vector<HYPRE_BigInt>{};
  }
  // The rows among the Schur variables of the entries of imaginary coefficients.
  const int np = static_cast<int>(side.complex_rows.size());
  auto at = [&](HYPRE_BigInt r)
  {
    const int g = on_gamma(r);
    return (g >= 0) ? np + g
                    : static_cast<int>(std::ranges::lower_bound(side.complex_rows, r) -
                                       side.complex_rows.begin());
  };
  if (side.real)
  {
    for (std::size_t q : imag_q)
    {
      side.imag_entries.push_back(
          {static_cast<int>(q), at(sys.irn[q] - 1), at(sys.jcn[q] - 1)});
    }
  }
  if (side.real && np > 0)
  {
    Mpi::Print(
        comm,
        " Condensation of the environment in real arithmetic, with the {:d} unknowns "
        "of its complex terms among the Schur variables\n",
        np);
  }
  else
  {
    Mpi::Print(comm, " Condensation of the environment in {} arithmetic\n",
               side.real ? "real" : "complex");
  }
  if (side.real)
  {
    side.val_real.resize(sys.irn.size());
    Fill(side, omega, extra, terms, ny, vector, side.val_real, &side.border_imag);
  }
  else
  {
    side.val.resize(sys.irn.size());
    Fill(side, omega, extra, terms, ny, vector, side.val);
  }
}

std::array<std::unique_ptr<mfem::HypreParMatrix>, 2>
DrivenSubstructure::SideParts(const Side &side, int op) const
{
  std::unique_ptr<ComplexOperator> A;
  {
    AssemblyDomains::Restriction restriction(space_op.GetAssemblyDomains(), side.attrs);
    A = (op == 0)   ? space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO)
        : (op == 1) ? space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO)
                    : space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  }
  std::array<std::unique_ptr<mfem::HypreParMatrix>, 2> X;
  for (int p = 0; p < 2; p++)
  {
    X[p] = StealPart(A.get(), p == 1, space_op.GetEliminatedTrueDofs());
    if (X[p])
    {
      X[p]->EliminateBC(side.pinned, Operator::DIAG_ZERO);
    }
  }
  return X;
}

template <typename T>
void DrivenSubstructure::Fill(
    const Side &side, double omega,
    const std::vector<std::unique_ptr<mfem::HypreParMatrix>> &extra,
    const std::vector<std::pair<int, WavePortOperator::ModalCorrectionTerm>> &terms, int ny,
    const VectorFunction &vector, std::vector<T> &val,
    std::vector<GridEntry<std::complex<double>>> *border_imag) const
{
  // A real system takes its parts of real coefficients, those of imaginary coefficients
  // being its complex terms (see Setup), and has no modal terms (so none at any frequency:
  // see below).
  constexpr bool real = std::is_same_v<T, double>;
  const auto coef = Coefficients(omega);
  const auto &parts = side.system->parts;
  std::fill(val.begin(), val.end(), T(0.0));
  for (int p = 0; p < 6; p++)
  {
    if (real && std::ranges::find(kImaginaryParts, p) != kImaginaryParts.end())
    {
      continue;
    }
    const T c = Coefficient<T>(coef[p]);
    for (std::size_t q = 0; q < parts[p].size(); q++)
    {
      val[q] += c * parts[p][q];
    }
  }
  for (int p = 0; p < 2; p++)
  {
    if (extra[p])
    {
      MFEM_VERIFY(!real || p == 0, "The real system of the environment has an imaginary "
                                   "part of A2 at another frequency!");
      side.system->AddPart(*extra[p], Coefficient<T>(coef[6 + p]), val);
    }
  }
  MFEM_VERIFY(terms.size() == side.term_dofs.size(),
              "The modal terms of the wave ports changed between frequencies!");
  const bool last = (Mpi::Rank(space_op.GetComm()) == Mpi::Size(space_op.GetComm()) - 1);
  std::size_t q = parts[0].size();
  for (std::size_t t = 0; t < terms.size(); t++)
  {
    MFEM_VERIFY(terms[t].first == side.term_ports[t],
                "The modal terms of the wave ports changed between frequencies!");
    if constexpr (!real)
    {
      const std::complex<double> c = std::sqrt(terms[t].second.g * side.border);
      const double *sr = terms[t].second.s->Real().HostRead(),
                   *si = terms[t].second.s->Imag().HostRead();
      for (int i : side.term_dofs[t])
      {
        val[q++] = c * std::complex<double>(sr[i], si[i]);
      }
    }
    if (last)
    {
      val[q++] = -side.border;
    }
  }

  // The bordering vectors, each taken in turn, scaled, on their supports, which are to hold
  // all of their entries on the system.
  MFEM_VERIFY(static_cast<std::size_t>(ny) == side.border_dofs.size(),
              "The vectors bordering the system of the environment changed between "
              "frequencies!");
  // A real system's take their real parts, their imaginary entries on its Schur variables
  // (in its lower triangle, against the vectors' unknowns after them) taken in border_imag,
  // and none elsewhere.
  const auto &sys = *side.system;
  const int nb = static_cast<int>(side.complex_rows.size()) + iface.size;
  double outside = 0.0, imag = 0.0;
  if (border_imag)
  {
    border_imag->clear();
  }
  ComplexVector y;
  for (int k = 0; k < ny; k++)
  {
    vector(k, y);
    const double *yr = y.Real().HostRead(), *yi = y.Imag().HostRead();
    for (int i : side.border_dofs[k])
    {
      if constexpr (real)
      {
        val[q++] = side.border_scale[k] * yr[i];
        if (yi[i] != 0.0)
        {
          const int a = SchurRow(side, i);
          imag += (a < 0);
          if (a >= 0 && border_imag)
          {
            border_imag->push_back({nb + k, a, {0.0, side.border_scale[k] * yi[i]}});
          }
        }
      }
      else
      {
        val[q++] = side.border_scale[k] * std::complex<double>(yr[i], yi[i]);
      }
      outside -= (yr[i] != 0.0 || yi[i] != 0.0);
    }
    for (int i = 0; i < y.Size(); i++)
    {
      outside += sys.Index(i) >= 0 && (yr[i] != 0.0 || yi[i] != 0.0);
    }
  }
  Mpi::GlobalSum(1, &outside, space_op.GetComm());
  MFEM_VERIFY(outside == 0.0, "A vector bordering the system of the environment has "
                              "entries outside its support at the first frequency!");
  if constexpr (real)
  {
    Mpi::GlobalSum(1, &imag, space_op.GetComm());
    MFEM_VERIFY(imag == 0.0, "A vector bordering the real system of the environment has "
                             "imaginary entries off its Schur variables at another "
                             "frequency!");
  }
}

int DrivenSubstructure::SchurRow(const Side &side, int i) const
{
  const int np = static_cast<int>(side.complex_rows.size());
  if (iface.index[i] >= 0)
  {
    return np + iface.index[i];
  }
  const HYPRE_BigInt r = side.system->Index(i);
  const auto it = std::ranges::lower_bound(side.complex_rows, r);
  return (r >= 0 && it != side.complex_rows.end() && *it == r)
             ? static_cast<int>(it - side.complex_rows.begin())
             : -1;
}

std::vector<GridEntry<std::complex<double>>>
DrivenSubstructure::ComplexTerms(Side &side, double omega) const
{
  const auto coef = Coefficients(omega);
  const auto &parts = side.system->parts;
  std::vector<GridEntry<std::complex<double>>> entries;
  entries.swap(side.border_imag);
  for (const auto &[q, a, b] : side.imag_entries)
  {
    std::complex<double> v = 0.0;
    for (int p : kImaginaryParts)
    {
      if (!parts[p].empty())
      {
        v += coef[p] * parts[p][q];
      }
    }
    entries.push_back({std::max(a, b), std::min(a, b), v});
  }
  return entries;
}

void DrivenSubstructure::Factor(Side &side, double omega, int ny,
                                const VectorFunction &vector)
{
  if (!side.schur && !side.schur_real)
  {
    // The Schur variables: the unknowns of the complex terms of a real system, Γ, in
    // interface order, then the bordering unknowns, which follow the system and the modal
    // terms' unknowns; with complex terms, on their grid until those are eliminated.
    MPI_Comm comm = space_op.GetComm();
    const int np = static_cast<int>(side.complex_rows.size());
    schur_grid = std::make_unique<BlockCyclicGrid>(comm, iface.size + ny, Mpi::Size(comm));
    if (np > 0)
    {
      env_grid =
          std::make_unique<BlockCyclicGrid>(comm, np + iface.size + ny, Mpi::Size(comm));
    }
    const auto *grid = (np > 0) ? env_grid.get() : schur_grid.get();
    auto &sys = *side.system;
    const HYPRE_BigInt n_sys =
        sys.n_glob + static_cast<HYPRE_BigInt>(side.term_dofs.size());
    const int n_loc = static_cast<int>(sys.rows.size());
    std::vector<HYPRE_BigInt> schur_vars(side.complex_rows);
    const auto gamma = sys.Indices(iface.tdofs);
    schur_vars.insert(schur_vars.end(), gamma.begin(), gamma.end());
    for (int k = 0; k < ny; k++)
    {
      schur_vars.push_back(n_sys + k);
    }
    // MUMPS analyzes a matrix with a Schur complement on its host alone: with
    // nested_dissection, the system is ordered in parallel by nested dissection of its
    // partition and MUMPS is given the order; a hierarchical condensation condenses it over
    // that tree instead.
    const auto type = SchurSolverFor(solver, SchurKind::ENVIRONMENT);
    const bool hierarchical = (condensation == EnvironmentCondensation::HIERARCHICAL);
    std::vector<int> perm;
    if (type == LinearSolver::MUMPS && (nested_dissection || hierarchical))
    {
      // Its time and the growth of the peak memory of the processes, with the orderings of
      // the leaves of several processes on their first processes.
      const long peak0 = memory_reporting::GetPeakMemory();
      MPI_Barrier(comm);
      const double t0 = MPI_Wtime();
      // The leaves' size: given, or by default the unknowns of kLeafElements elements of
      // the environment on at most about kLeafProcesses processes for the hierarchical
      // condensation, and kNestedDissectionLeafRows for MUMPS's ordering.
      long long rows = leaf_rows;
      if (rows == 0 && hierarchical)
      {
        const auto &mesh = *space_op.GetNDSpace().Get().GetParMesh();
        double elements = 0.0;
        for (int e = 0; e < mesh.GetNE(); e++)
        {
          elements +=
              (std::ranges::find(env.attrs, mesh.GetAttribute(e)) != env.attrs.end());
        }
        Mpi::GlobalSum(1, &elements, comm);
        rows = static_cast<long long>(static_cast<double>(kLeafElements) *
                                      static_cast<double>(sys.n_glob) /
                                      std::max(elements, 1.0)) +
               1;
        rows = std::min(rows, static_cast<long long>(static_cast<double>(sys.n_glob) *
                                                     kLeafProcesses / Mpi::Size(comm)) +
                                  1);
      }
      else if (rows == 0)
      {
        rows = kNestedDissectionLeafRows;
      }
      // The rows of a mesh entity's unknowns ordered together in the leaves, a row of no
      // true DOF (a bordering unknown) alone.
      const auto entity = TrueDofEntities(space_op.GetNDSpace().Get());
      std::vector<long long> groups(n_loc);
      for (int r = 0; r < n_loc; r++)
      {
        groups[r] =
            (sys.rows[r] >= 0) ? entity[sys.rows[r]] : -1 - static_cast<long long>(r);
      }
      auto nd = NestedDissection(comm, n_loc, sys.irn, sys.jcn, sys.rows,
                                 *space_op.GetNDSpace().Get().Dof_TrueDof_Matrix(),
                                 schur_vars, rows, groups);
      MPI_Barrier(comm);
      const double seconds = MPI_Wtime() - t0;
      double grow[2];
      grow[0] = grow[1] = static_cast<double>(memory_reporting::GetPeakMemory() - peak0);
      Mpi::GlobalMax(1, &grow[0], comm);
      Mpi::GlobalSum(1, &grow[1], comm);
      long long leaves = 0, separators = 0, largest = 0;
      for (std::size_t k = 0; k < nd.size.size(); k++)
      {
        const bool leaf =
            std::ranges::find(nd.parent, static_cast<int>(k)) == nd.parent.end();
        (leaf ? leaves : separators) += nd.size[k];
        largest = leaf ? largest : std::max(largest, nd.size[k]);
      }
      Mpi::Print(
          comm,
          " Nested dissection of the environment over {:d} processes, into leaves of "
          "at most {:d} unknowns, in {:.1f} s (peak memory per rank +{} max, +{} "
          "avg): {:d} unknowns in the leaves, {:d} in the separators (largest {:d}, at "
          "the root {:d})\n",
          Mpi::Size(comm), rows, seconds, memory_reporting::FormatBytes(grow[0]),
          memory_reporting::FormatBytes(grow[1] / Mpi::Size(comm)), leaves, separators,
          largest, nd.size.empty() ? 0 : nd.size[0]);
#if defined(MFEM_USE_MUMPS)
      // With expand, the factors are kept for the solves of ExpandEnvironment and Modes, on
      // the system's rows.
      if (hierarchical && side.real)
      {
        side.schur_real = std::make_unique<HierarchicalSchurSolver>(
            comm, n_sys + ny, n_loc,
            HierarchicalSchurSolver::Coo{std::move(sys.irn), std::move(sys.jcn),
                                         std::move(side.val_real)},
            schur_vars, nd, (compression_tol > 0.0) ? kBlrTile : 64, compression_tol, ny,
            expand, expand ? sys.rows : std::vector<int>{});
        return;
      }
      if (hierarchical)
      {
        side.schur = std::make_unique<ComplexHierarchicalSchurSolver>(
            comm, n_sys + ny, n_loc,
            ComplexHierarchicalSchurSolver::Coo{std::move(sys.irn), std::move(sys.jcn),
                                                std::move(side.val)},
            schur_vars, nd, (compression_tol > 0.0) ? kBlrTile : 64, compression_tol, ny,
            expand, expand ? sys.rows : std::vector<int>{});
        return;
      }
#endif
      perm = std::move(nd.perm);
    }
    // Full rank: BLR at round-off compresses an environment's factors little, and its
    // clustering takes about 250 B per row of the whole matrix on every process in the
    // analysis.
    if (side.real)
    {
      side.schur_real = MakeSchurFactorization<double>(
          type, ordering, comm, n_sys + ny, n_loc,
          {std::move(sys.irn), std::move(sys.jcn), std::move(side.val_real)}, schur_vars,
          sys.rows, false, true, grid, !expand, std::move(perm), 0.0);
      return;
    }
    side.schur = MakeSchurFactorization<std::complex<double>>(
        type, ordering, comm, n_sys + ny, n_loc,
        {std::move(sys.irn), std::move(sys.jcn), std::move(side.val)}, schur_vars, sys.rows,
        false, true, grid, !expand, std::move(perm), 0.0);
    return;
  }

  // The entries at a new frequency, in place.
  auto extra = ExtraParts(side, omega);
  MFEM_VERIFY(side.extra == (extra[0] || extra[1]),
              "The frequency-dependent part of a substructure operator changed!");
  if (side.real)
  {
    Fill(side, omega, extra, ModalTerms(side, omega), ny, vector, side.schur_real->Values(),
         &side.border_imag);
    side.schur_real->Refactor();
    return;
  }
  Fill(side, omega, extra, ModalTerms(side, omega), ny, vector, side.schur->Values());
  side.schur->Refactor();
}

MPI_Comm DrivenSubstructure::GetComm() const
{
  return space_op.GetComm();
}

void DrivenSubstructure::Condense(double omega, int ny, const VectorFunction &vector)
{
  MFEM_VERIFY(!online, "An online substructure has no environment to condense!");
  env_omega = omega;
  if (!env.schur && !env.schur_real)
  {
    // The pattern first, so that the assembled operators are released before the
    // factorization.
    Setup(env, omega, ny, vector);
  }
  // The Schur complement onto Γ and the bordering unknowns is [S_E, Y_Γ - A_ΓE A_EE^-1 Y_E;
  // ., -Y_E^T A_EE^-1 Y_E] for the scaled vectors Y, on the grid, which MUMPS hands over
  // (and allocates again at the next factorization), or which the others scatter from rank
  // 0. Each process takes its share of S_E, and rank 0 the columns of the bordering
  // unknowns, scaled back.
  Release(S);
  Release(red_y);
  Release(pair_y);
  Factor(env, omega, ny, vector);
  const int nG = iface.size;
  // A real Schur complement, in the complex form of the region's and the model's: with
  // complex terms, onto their unknowns too, which are then eliminated.
  std::vector<std::complex<double>> blocks;
  if (env.real && env_grid)
  {
    blocks = EliminateLeadingComplex(
        *env_grid, env.schur_real->ReleaseSchurBlocks(*env_grid), ComplexTerms(env, omega),
        ComplexTermUnknowns(), *schur_grid, expand ? &env_front : nullptr,
        expand ? &env_kept : nullptr);
  }
  else if (env.real)
  {
    const auto real_blocks = env.schur_real->ReleaseSchurBlocks(*schur_grid);
    blocks.assign(real_blocks.begin(), real_blocks.end());
  }
  else
  {
    blocks = env.schur->ReleaseSchurBlocks(*schur_grid);
  }
  S = ShareFromGrid(*schur_grid, blocks, nG);
  const auto cols = schur_grid->GatherColumnsToRoot(blocks, nG, ny);
  if (Mpi::Root(space_op.GetComm()))
  {
    const auto &a = env.border_scale;
    const std::size_t m = static_cast<std::size_t>(nG) + ny;
    red_y.resize(static_cast<std::size_t>(nG) * ny);
    pair_y.resize(static_cast<std::size_t>(ny) * ny);
    for (int k = 0; k < ny; k++)
    {
      for (int r = 0; r < nG; r++)
      {
        red_y[static_cast<std::size_t>(k) * nG + r] = cols[k * m + r] / a[k];
      }
      for (int j = 0; j < ny; j++)
      {
        pair_y[static_cast<std::size_t>(k) * ny + j] =
            -cols[k * m + nG + j] / (a[j] * a[k]);
      }
    }
  }
}

namespace
{

// b on the masked local true DOFs (and on Γ with gamma), 0 elsewhere.
ComplexVector Masked(const ComplexVector &b, const std::vector<char> &mask,
                     const std::vector<char> *gamma = nullptr)
{
  const int nt = static_cast<int>(mask.size());
  ComplexVector y(nt);
  const double *br = b.Real().HostRead(), *bi = b.Imag().HostRead();
  double *yr = y.Real().HostWrite(), *yi = y.Imag().HostWrite();
  for (int i = 0; i < nt; i++)
  {
    const bool keep = mask[i] || (gamma && (*gamma)[i]);
    yr[i] = keep ? br[i] : 0.0;
    yi[i] = keep ? bi[i] : 0.0;
  }
  return y;
}

}  // namespace

std::vector<EnvironmentModes::Mode>
DrivenSubstructure::Modes(double omega, const EnvironmentModes::Options &opts,
                          const EnvironmentModes::VectorFunction &vector, int num_vectors,
                          EnvironmentModes::Statistics *stats)
{
  MFEM_VERIFY(!online && (env.schur || env.schur_real) && expand,
              "The environment's modes need its factors, kept with expand!");
  MFEM_VERIFY(omega == env_omega, "The environment's modes need its factorization at "
                                  "their shift, that of its last condensation!");
  const EnvironmentModes::InteriorSolve solve =
      [this](const ComplexVector &x, ComplexVector &y)
  {
    if (env.real)
    {
      SolveRealEnvironment(x, {}, y);
    }
    else
    {
      env.schur->SolveInternal({&x}, {&y});
    }
  };
  return EnvironmentModes::Solve(space_op, iface, solve, omega, opts, vector, num_vectors,
                                 stats);
}

void DrivenSubstructure::ExpandEnvironment(const ComplexVector &b, ComplexVector &E)
{
  MFEM_VERIFY(!online && (env.schur || env.schur_real) && expand,
              "ExpandEnvironment needs the environment's factors, kept with expand!");
  // The reduction of b paired with the expansion of the values of E on Γ, gathered on root
  // in interface order.
  ComplexVector x = Masked(b, iface.env_int, &iface.gamma);
  std::vector<std::complex<double>> red;
  if (!env.real)
  {
    env.schur->Reduce({&x}, red);
  }
  const int nt = static_cast<int>(iface.gamma.size());
  const double *er = E.Real().HostRead(), *ei = E.Imag().HostRead();
  std::vector<std::complex<double>> u_gamma;
  u_gamma.reserve(iface.count);
  for (int i = 0; i < nt; i++)
  {
    if (iface.gamma[i])
    {
      u_gamma.emplace_back(er[i], ei[i]);
    }
  }
  auto u = iface.GatherRows(space_op.GetComm(), u_gamma, 1);
  if (env.real)
  {
    SolveRealEnvironment(x, u, x);
  }
  else
  {
    // The bordering unknowns at 0: their columns are the vectors, not unknowns of the
    // environment.
    if (Mpi::Root(space_op.GetComm()))
    {
      u.resize(u.size() + env.border_dofs.size(), 0.0);
    }
    env.schur->Expand(u, {&x});
  }
  const double *xr = x.Real().HostRead(), *xi = x.Imag().HostRead();
  double *Er = E.Real().HostReadWrite(), *Ei = E.Imag().HostReadWrite();
  for (int i = 0; i < nt; i++)
  {
    if (iface.env_int[i])
    {
      Er[i] = xr[i];
      Ei[i] = xi[i];
    }
  }
}

void DrivenSubstructure::SolveRealEnvironment(
    const ComplexVector &b, const std::vector<std::complex<double>> &u_gamma,
    ComplexVector &x)
{
  MFEM_VERIFY(env.schur_real && expand && (env_grid || env.complex_rows.empty()),
              "SolveRealEnvironment needs a real environment's factors, kept with expand!");
  MPI_Comm comm = space_op.GetComm();
  const bool root = Mpi::Root(comm);
  const int np = ComplexTermUnknowns(), nG = iface.size;
  const int ns = np + nG + static_cast<int>(env.border_dofs.size());
  // The real and imaginary parts, reduced onto the Schur variables [the complex terms'
  // unknowns, Γ, the bordering unknowns], a batch of two.
  Vector br(b.Real()), bi(b.Imag());
  std::vector<double> red;
  env.schur_real->Reduce({&br, &bi}, red);
  // The values on the Schur variables: on Γ given, the bordering unknowns at 0 (their
  // columns are the vectors, not unknowns of the environment), and the complex terms'
  // unknowns solving their reduced system with those, by its kept elimination.
  std::vector<std::complex<double>> u(root ? ns : 0, 0.0);
  for (int k = 0; root && k < nG && !u_gamma.empty(); k++)
  {
    u[np + k] = u_gamma[k];
  }
  if (np > 0)
  {
    // [the reduced right-hand side on V, the values on B] on every process, and on the
    // grid's first process column its rows of each.
    std::vector<std::complex<double>> v(ns);
    for (int r = 0; root && r < ns; r++)
    {
      v[r] = (r < np) ? std::complex<double>(red[r], red[ns + r]) : u[r];
    }
    MPI_Bcast(v.data(), ns, mpi::DataType<std::complex<double>>(), 0, comm);
    const auto &grid = *env_grid;
    const bool first = grid.InGrid() && grid.MyCol() == 0;
    std::vector<std::complex<double>> B(first ? grid.LeadingDim() : 1, 0.0);
    auto rows = [&](bool on_v)
    {
      for (int l = 0; first && l < grid.LocalRows(); l++)
      {
        const int g = grid.GlobalRow(l);
        if ((g < np) == on_v)
        {
          B[l] = v[g];
        }
      }
    };
    rows(true);
    FrontForward(grid, env_front, np, ns - np, env_kept, B, 1);
    rows(false);
    FrontBackward(grid, env_front, np, ns - np, env_kept, B, 1);
    std::vector<std::complex<double>> xp(np, 0.0);
    for (int l = 0; first && l < grid.LocalRows(); l++)
    {
      const int g = grid.GlobalRow(l);
      if (g < np)
      {
        xp[g] = B[l];
      }
    }
    MPI_Reduce(root ? MPI_IN_PLACE : xp.data(), xp.data(), np,
               mpi::DataType<std::complex<double>>(), MPI_SUM, 0, comm);
    std::copy(xp.begin(), xp.begin() + (root ? np : 0), u.begin());
  }
  // The parts expanded from their values there.
  std::vector<double> us(root ? 2 * static_cast<std::size_t>(ns) : 0);
  for (int r = 0; root && r < ns; r++)
  {
    us[r] = u[r].real();
    us[ns + r] = u[r].imag();
  }
  env.schur_real->Expand(us, {&br, &bi});
  x.Real() = br;
  x.Imag() = bi;
}

std::vector<char>
DrivenSubstructure::BoundaryTrueDofs(const std::vector<int> &bdr_attributes) const
{
  return palace::BoundaryTrueDofs(
      const_cast<mfem::ParFiniteElementSpace &>(space_op.GetNDSpace().Get()),
      bdr_attributes);
}

std::vector<int> DrivenSubstructure::InterfaceBoundaryAttributes(
    const std::vector<int> &bdr_attributes) const
{
  // On the local DOFs, also those other ranks own: 2 on Γ, 1 on the Dirichlet boundary
  // (which Γ excludes, and which a face on Γ can touch), else 0.
  auto &fes = const_cast<mfem::ParFiniteElementSpace &>(space_op.GetNDSpace().Get());
  const auto &mesh = *fes.GetParMesh();
  mfem::Vector t(fes.GetTrueVSize());
  t = 0.0;
  const auto &dbc_list = space_op.GetNDDbcTDofLists().back();
  const int *dl = dbc_list.HostRead();
  for (int q = 0; q < dbc_list.Size(); q++)
  {
    t(dl[q]) = 1.0;
  }
  for (int i = 0; i < t.Size(); i++)
  {
    if (iface.gamma[i])
    {
      t(i) = 2.0;
    }
  }
  mfem::ParGridFunction g(&fes);
  g.SetFromTrueDofs(t);
  const int amax = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::vector<int> found(amax + 1, 0);
  mfem::Array<int> dofs;
  const double *h_g = g.HostRead();
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int a = mesh.GetBdrAttribute(be);
    if (found[a] || std::ranges::find(bdr_attributes, a) == bdr_attributes.end())
    {
      continue;
    }
    fes.GetBdrElementDofs(be, dofs);
    bool all = true, any = false;
    for (int d : dofs)
    {
      const double v = h_g[(d >= 0) ? d : -1 - d];
      all = all && v > 0.5;
      any = any || v > 1.5;
    }
    found[a] = all && any;
  }
  MPI_Allreduce(MPI_IN_PLACE, found.data(), amax + 1, MPI_INT, MPI_MAX, fes.GetComm());
  std::vector<int> attrs;
  for (int a = 1; a <= amax; a++)
  {
    if (found[a])
    {
      attrs.push_back(a);
    }
  }
  return attrs;
}

RegionMeshRecords DrivenSubstructure::WriteRegionMesh(
    const std::string &model_path, const std::vector<int> &port_attributes,
    double length_scale, double length_unit, const std::vector<int> &cracked) const
{
  // The region, and the environment elements touching the DOFs of the environment's ports
  // or the region's Dirichlet DOFs (on Γ, set by boundary conditions of the environment).
  auto &fes = const_cast<mfem::ParFiniteElementSpace &>(space_op.GetNDSpace().Get());
  if (fes.GetParMesh()->Nonconforming())
  {
    // As for the static substructuring: the submesh of a nonconforming mesh also selects by
    // the attributes of the parents of refined elements, which the written environment
    // elements do not shift.
    Mpi::Warning(fes.GetComm(),
                 "No mesh of the region is written for a nonconforming mesh: online runs "
                 "need the full mesh!\n");
    return {};
  }
  std::vector<char> keep = BoundaryTrueDofs(port_attributes);
  mfem::Array<int> rm, em, ra, ea;
  for (int a : region_attrs)
  {
    ra.Append(a);
  }
  for (int a : env.attrs)
  {
    ea.Append(a);
  }
  MarkInterfaceTrueDofs(fes, ra, ea, rm, em);
  const auto &dbc_list = space_op.GetNDDbcTDofLists().back();
  const int *dl = dbc_list.HostRead();
  for (int q = 0; q < dbc_list.Size(); q++)
  {
    keep[dl[q]] = keep[dl[q]] || rm[dl[q]];
  }
  auto records = palace::WriteRegionMesh(model_path, fes, region_attrs, env.attrs, keep,
                                         length_scale, length_unit, cracked);
  if (records.written)
  {
    Mpi::Print(" Writing the mesh of the region alone for online runs to {}, and the "
               "interface to {}\n",
               RegionMeshPath(model_path), InterfaceMeshPath(model_path));
  }
  return records;
}

const Vector &DrivenSubstructure::FingerprintField(int k) const
{
  if (!fp_fields[k])
  {
    fp_fields[k] = palace::FingerprintField(space_op.GetNDSpace().Get(), k, fp_centers[k]);
  }
  return *fp_fields[k];
}

std::vector<double> DrivenSubstructure::EnvironmentFingerprint(double omega) const
{
  const auto &fes = space_op.GetNDSpace().Get();
  MPI_Comm comm = space_op.GetComm();
  const int nt = fes.GetTrueVSize();
  double counts[2] = {0.0, 0.0};
  for (int i = 0; i < nt; i++)
  {
    counts[0] += iface.env_int[i];
    counts[1] += iface.gamma[i];
  }
  Mpi::GlobalSum(2, counts, comm);
  std::vector<double> fp = {counts[0], counts[1]};
  // A_E(ω) r = (K + iω C - ω² M + A2(ω)) r, partially assembled on the environment.
  std::unique_ptr<ComplexOperator> K, C, M, A2;
  {
    AssemblyDomains::Restriction restriction(space_op.GetAssemblyDomains(), env.attrs);
    K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
  }
  ComplexVector r(nt), y(nt);
  r.UseDevice(true);
  y.UseDevice(true);
  for (int k = 0; k < 3; k++)
  {
    r.Real() = FingerprintField(k);
    r.Imag() = 0.0;
    y = 0.0;
    K->AddMult(r, y, 1.0);
    if (C)
    {
      C->AddMult(r, y, std::complex<double>(0.0, omega));
    }
    if (M)
    {
      M->AddMult(r, y, -omega * omega);
    }
    if (A2)
    {
      A2->AddMult(r, y, 1.0);
    }
    double v[2] = {mfem::InnerProduct(r.Real(), y.Real()),
                   mfem::InnerProduct(r.Real(), y.Imag())};
    Mpi::GlobalSum(2, v, comm);
    fp.push_back(v[0]);
    fp.push_back(v[1]);
  }
  return fp;
}

std::vector<double> DrivenSubstructure::SourceFingerprint(const ComplexVector &b) const
{
  const auto &fes = space_op.GetNDSpace().Get();
  const double *br = b.Real().HostRead(), *bi = b.Imag().HostRead();
  constexpr int nfp = DrivenSubstructureModel::kSourceFp;
  double v[nfp] = {};
  for (int i = 0; i < fes.GetTrueVSize(); i++)
  {
    v[0] = std::max(v[0], (iface.env_int[i] && (br[i] != 0.0 || bi[i] != 0.0)) ? 1.0 : 0.0);
  }
  for (int k = 0; k < 3; k++)
  {
    const double *rr = FingerprintField(k).HostRead();
    for (int i = 0; i < fes.GetTrueVSize(); i++)
    {
      if (iface.env_int[i])
      {
        v[1 + 2 * k] += rr[i] * br[i];
        v[2 + 2 * k] += rr[i] * bi[i];
      }
    }
  }
  Mpi::GlobalMax(1, v, space_op.GetComm());
  Mpi::GlobalSum(nfp - 1, v + 1, space_op.GetComm());
  return {v, v + nfp};
}

bool DrivenSubstructure::OnInterface(const ComplexVector &b) const
{
  const double *br = b.Real().HostRead(), *bi = b.Imag().HostRead();
  int on = 0;
  for (std::size_t i = 0; i < iface.gamma.size() && !on; i++)
  {
    on = iface.gamma[i] && (br[i] != 0.0 || bi[i] != 0.0);
  }
  Mpi::GlobalMax(1, &on, space_op.GetComm());
  return on != 0;
}

namespace
{

// The records of a driven model in its file (see substructuring::ModelFile): the interface
// records and those of its mesh of the region (see RegionMeshRecords); the header, a record
// per field or group of fields after DHED [kVersion], and the record of the environment
// (later ones supersede them, as the frequencies of an adaptive sweep are added; a reader
// skips the records it does not know); and the condensed environment at each frequency, in
// the order of the frequencies, a real record DRRL or a complex one DREC, or in block
// low-rank form DRBL or DCBL (see AppendRecord). The header records: DFPC [the
// fingerprint centers, 9 doubles], DENF [env_fp], DEXC [excitations], DSFP [exc_fp], DPRT
// [ports], DPRA [port_attributes], DFRQ [omega], DWGT [weights, empty for an exact model],
// DSMP [error, tol, passivity, converged (1 or 0)] and, for records in block low-rank
// form, DBLK [compression_tol (a double), then int32s: the number of clusters, their
// offsets and the permutation of the clusters].
using ModelFile = substructuring::ModelFile;
using substructuring::InterfaceRecords;
constexpr std::uint32_t kHeaderTag = ModelFile::Tag("DHED"),
                        kCentersTag = ModelFile::Tag("DFPC"),
                        kEnvFpTag = ModelFile::Tag("DENF"),
                        kExcitationsTag = ModelFile::Tag("DEXC"),
                        kSourceFpTag = ModelFile::Tag("DSFP"),
                        kPortsTag = ModelFile::Tag("DPRT"),
                        kPortAttributesTag = ModelFile::Tag("DPRA"),
                        kFrequenciesTag = ModelFile::Tag("DFRQ"),
                        kWeightsTag = ModelFile::Tag("DWGT"),
                        kSamplingTag = ModelFile::Tag("DSMP"),
                        kLimitedTag = ModelFile::Tag("DLIM"),
                        kModesTag = ModelFile::Tag("DMOD"),
                        kModesWindowTag = ModelFile::Tag("DMWN"),
                        kEnvRecordTag = substructuring::kEnvironmentRecordTag,
                        kRecordTag = ModelFile::Tag("DREC"),
                        kRealRecordTag = ModelFile::Tag("DRRL"),
                        kCompressedRecordTag = ModelFile::Tag("DRBL"),
                        kCompressedComplexRecordTag = ModelFile::Tag("DCBL"),
                        kClustersTag = ModelFile::Tag("DBLK");

// Append the entries of x as the record tag.
template <typename T>
void AppendArray(const std::string &path, std::uint32_t tag, const std::vector<T> &x)
{
  ModelFile::Append(path, MPI_COMM_SELF, tag, static_cast<long long>(sizeof(T) * x.size()),
                    [&](std::ostream &f)
                    {
                      f.write(reinterpret_cast<const char *>(x.data()),
                              static_cast<std::streamsize>(sizeof(T) * x.size()));
                    });
}

// The entries of the blocks of a record in block low-rank form on those clusters, of those
// ranks in order (0 if they are not as many as the blocks).
std::size_t CompressedEntries(const PointClusters &clusters,
                              const std::vector<int> &block_ranks)
{
  const int nc = clusters.Size();
  if (static_cast<long long>(block_ranks.size()) != TriangleSize(nc))
  {
    return 0;
  }
  std::size_t entries = 0, b = 0;
  for (int j = 0; j < nc; j++)
  {
    for (int i = j; i < nc; i++)
    {
      entries += BlrSymmetric<double>::Entries(clusters.Length(i), clusters.Length(j),
                                               block_ranks[b++]);
    }
  }
  return entries;
}

// The records of the frequencies of a model file.
std::vector<ModelFile::Record> FrequencyRecords(const ModelFile &file)
{
  std::vector<ModelFile::Record> records;
  for (const auto &r : file.records)
  {
    if (r.tag == kRecordTag || r.tag == kRealRecordTag || r.tag == kCompressedRecordTag ||
        r.tag == kCompressedComplexRecordTag)
    {
      records.push_back(r);
    }
  }
  return records;
}

}  // namespace

bool DrivenSubstructureModel::SameEnvironment(const std::vector<double> &a,
                                              const std::vector<double> &b)
{
  return FingerprintsMatch(a, b, 2, kEnvironmentTol, true);
}

bool DrivenSubstructureModel::SameSource(const double *a, const double *b, double tol)
{
  return a[0] == b[0] &&
         PairingsMatch({a + 1, kSourceFp - 1}, {b + 1, kSourceFp - 1}, tol, true);
}

std::vector<std::complex<double>> BarycentricInterpolant::Sample(std::size_t j) const
{
  const std::size_t m = z.size();
  std::vector<std::complex<double>> x(Q[0].size(), 0.0);
  for (std::size_t i = 0; i <= j; i++)
  {
    const auto r = R[j * m + i];
    for (std::size_t q = 0; q < x.size(); q++)
    {
      x[q] += r * Q[i][q];
    }
  }
  return x;
}

void BarycentricInterpolant::AddSample(double omega,
                                       const std::vector<std::complex<double>> &x)
{
  // Orthonormalize x against the previous samples (classical Gram-Schmidt, twice), for the
  // factor R of the samples. The snapshots {x_j, iω_j x_j} are [Q 0; 0 Q] [R; R iΩ], so
  // their MRI weights are the right singular vector of [R; R iΩ] of least singular value,
  // also when it is rank deficient: weights that annihilate it reproduce the samples'
  // rational function (the adaptive driven solver's indicator, which only places samples,
  // takes the least singular value above its tolerance instead).
  const std::size_t m = z.size(), n = x.size();
  MFEM_VERIFY(m == 0 || Q[0].size() == n, "Samples of different sizes!");
  std::vector<std::complex<double>> v(x), r(m + 1, 0.0), d(m);
  for (int pass = 0; pass < 2; pass++)
  {
    for (std::size_t i = 0; i < m; i++)
    {
      d[i] = 0.0;
      for (std::size_t q = 0; q < n; q++)
      {
        d[i] += std::conj(Q[i][q]) * v[q];
      }
    }
    Mpi::GlobalSum(static_cast<int>(m), d.data(), comm);
    for (std::size_t i = 0; i < m; i++)
    {
      for (std::size_t q = 0; q < n; q++)
      {
        v[q] -= d[i] * Q[i][q];
      }
      r[i] += d[i];
    }
  }
  double nv = 0.0;
  for (const auto &c : v)
  {
    nv += std::norm(c);
  }
  Mpi::GlobalSum(1, &nv, comm);
  r[m] = std::sqrt(nv);
  for (auto &c : v)
  {
    c = (nv > 0.0) ? c / r[m].real() : 0.0;
  }
  Q.push_back(std::move(v));
  std::vector<std::complex<double>> R1((m + 1) * (m + 1), 0.0);
  for (std::size_t j = 0; j < m; j++)
  {
    std::copy(R.begin() + j * m, R.begin() + (j + 1) * m, R1.begin() + j * (m + 1));
  }
  std::copy(r.begin(), r.end(), R1.begin() + m * (m + 1));
  R = std::move(R1);
  z.push_back(omega);

  const int k = static_cast<int>(m + 1);
  Eigen::MatrixXcd A(2 * k, k);
  for (int j = 0; j < k; j++)
  {
    for (int i = 0; i < k; i++)
    {
      A(i, j) = R[j * k + i];
      A(k + i, j) = R[j * k + i] * std::complex<double>(0.0, z[j]);
    }
  }
  Eigen::JacobiSVD<Eigen::MatrixXcd, Eigen::ComputeFullV> svd(A);
  const auto q = svd.matrixV().col(k - 1);
  w.assign(q.data(), q.data() + k);
}

std::vector<std::complex<double>> BarycentricInterpolant::Coefficients(
    const std::vector<double> &z, const std::vector<std::complex<double>> &w, double omega)
{
  std::vector<std::complex<double>> a(z.size(), 0.0);
  std::complex<double> sum = 0.0;
  for (std::size_t j = 0; j < z.size(); j++)
  {
    if (std::abs(omega - z[j]) <= 1.0e-14 * std::abs(z[j]))
    {
      std::fill(a.begin(), a.end(), 0.0);
      a[j] = 1.0;
      return a;
    }
    a[j] = w[j] / (omega - z[j]);
    sum += a[j];
  }
  for (auto &c : a)
  {
    c /= sum;
  }
  return a;
}

std::vector<std::complex<double>>
BarycentricInterpolant::BasisCoefficients(double omega) const
{
  // y = R a.
  const std::size_t m = z.size();
  const auto a = Coefficients(z, w, omega);
  std::vector<std::complex<double>> y(m, 0.0);
  for (std::size_t j = 0; j < m; j++)
  {
    for (std::size_t i = 0; i <= j; i++)
    {
      y[i] += R[j * m + i] * a[j];
    }
  }
  return y;
}

std::vector<std::complex<double>> BarycentricInterpolant::Evaluate(double omega) const
{
  const auto y = BasisCoefficients(omega);
  std::vector<std::complex<double>> x(Q.empty() ? 0 : Q[0].size(), 0.0);
  for (std::size_t i = 0; i < Q.size(); i++)
  {
    for (std::size_t q = 0; q < x.size(); q++)
    {
      x[q] += Q[i][q] * y[i];
    }
  }
  return x;
}

namespace
{

// Im S_E on a grid, from the share of each process of the lower triangle of S_E, and
// ‖S_E‖_F. Collective.
std::pair<std::vector<double>, double> ImaginaryPart(const std::complex<double> *share,
                                                     int n, const BlockCyclicGrid &grid)
{
  MPI_Comm comm = grid.GetComm();
  const auto range = TriangleShare(n, comm);
  const long long e0 = range[0];
  double f = 0.0;
  auto [a, b] = TriangleEntry(n, e0);
  for (long long e = e0; e < range[1]; e++)
  {
    f += ((a == b) ? 1.0 : 2.0) * std::norm(share[e - e0]);
    if (++a == n)
    {
      a = ++b;
    }
  }
  Mpi::GlobalSum(1, &f, comm);
  std::vector<double> A(grid.LocalSize(), 0.0);
  RedistributeTriangle<double>(
      comm, n,
      [share, e0](long long e, long long m, double *x)
      {
        for (long long k = 0; k < m; k++)
        {
          x[k] = share[e - e0 + k].imag();
        }
      },
      {}, [&grid](int g, int h) { return grid.Owner(g, h); },
      [&grid](int g, int h) { return grid.LocalIndex(g, h); }, A);
  return {std::move(A), std::sqrt(f)};
}

}  // namespace

double DrivenSubstructureModel::Passivity(const std::complex<double> *share, int n,
                                          const BlockCyclicGrid &grid)
{
  auto [A, f] = ImaginaryPart(share, n, grid);
  const double lambda = LeastEigenvalue(grid, A);
  return (f > 0.0) ? lambda / f : 0.0;
}

bool DrivenSubstructureModel::Passive(const std::complex<double> *share, int n, double tol,
                                      const BlockCyclicGrid &grid)
{
  auto [A, f] = ImaginaryPart(share, n, grid);
  const int rank = Mpi::Rank(grid.GetComm());
  for (int g = 0; grid.InGrid() && g < n; g++)
  {
    if (grid.Owner(g, g) == rank)
    {
      A[grid.LocalIndex(g, g)] += tol * f;
    }
  }
  return PositiveDefinite(grid, A);
}

double BarycentricInterpolant::FindMaxError() const
{
  return MinimizeBarycentricDenominator(z, w.data());
}

double
BarycentricInterpolant::FindMaxError(const std::function<bool(double)> &excluded) const
{
  // As MinimizeBarycentricDenominator, on its grid.
  MFEM_VERIFY(z.size() >= 2, "Maximum error can only be found once two sample points have "
                             "been added to the rational model!");
  const double start = *std::ranges::min_element(z), end = *std::ranges::max_element(z);
  constexpr int nr_sample = 1000000;
  const double delta = (end - start) / nr_sample;
  double best_v = std::numeric_limits<double>::infinity();
  int best_i = -1;
  for (int i = 0; i <= nr_sample; i++)
  {
    const double x = start + i * delta;
    if (excluded(x))
    {
      continue;
    }
    std::complex<double> q = 0.0;
    for (std::size_t j = 0; j < z.size(); j++)
    {
      q += w[j] / (z[j] - x);
    }
    const double v = std::abs(q);
    if (v < best_v)
    {
      best_v = v;
      best_i = i;
    }
  }
  return (best_i < 0) ? std::numeric_limits<double>::quiet_NaN() : start + best_i * delta;
}

namespace
{

// Samples within this share of the band of each other are near; this many near ones above
// the tolerance limit their region.
constexpr double kNear = 1.0e-3;
constexpr std::size_t kRepeats = 3;

}  // namespace

bool SampleAccuracy::Excludes(double omega) const
{
  return std::ranges::any_of(
      regions, [&](const Region &r)
      { return omega >= r.lo - r.margin && omega <= r.hi + r.margin; });
}

void SampleAccuracy::Add(double omega, double e)
{
  if (!std::isfinite(e) || e <= tol)
  {
    return;
  }
  const double near = kNear * width;
  double lo = omega, hi = omega, level = e;
  std::size_t count = 1;
  for (const auto &[w, err] : above)
  {
    if (std::abs(w - omega) <= near)
    {
      lo = std::min(lo, w);
      hi = std::max(hi, w);
      level = std::min(level, err);
      count++;
    }
  }
  above.emplace_back(omega, e);
  if (count < kRepeats)
  {
    return;
  }
  // The regions it meets are one with it, twice as wide as the widest of them; then those
  // which meet each other are one, in the order of the band.
  double margin = near;
  for (const auto &r : regions)
  {
    if (hi + margin >= r.lo - r.margin && lo - margin <= r.hi + r.margin)
    {
      margin = std::max(margin, 2.0 * r.margin);
    }
  }
  regions.push_back({lo, hi, margin, level});
  std::ranges::sort(regions, {}, [](const Region &r) { return r.lo - r.margin; });
  std::vector<Region> merged;
  for (const auto &r : regions)
  {
    if (!merged.empty() && r.lo - r.margin <= merged.back().hi + merged.back().margin)
    {
      auto &m = merged.back();
      const double a = std::min(m.lo - m.margin, r.lo - r.margin),
                   b = std::max(m.hi + m.margin, r.hi + r.margin);
      m.margin = std::max(m.margin, r.margin);
      m.lo = a + m.margin;
      m.hi = std::max(b - m.margin, m.lo);
      m.level = std::min(m.level, r.level);
    }
    else
    {
      merged.push_back(r);
    }
  }
  regions = std::move(merged);
}

std::vector<double> SampleAccuracy::Limited() const
{
  std::vector<double> out;
  for (const auto &r : regions)
  {
    out.push_back(r.lo - r.margin);
    out.push_back(r.hi + r.margin);
    out.push_back(r.level);
  }
  return out;
}

std::string LimitedRegions(const std::vector<double> &limited, double unit)
{
  std::string out;
  for (std::size_t k = 0; k + 2 < limited.size(); k += 3)
  {
    out += fmt::format("{}{:.6g}-{:.6g} ({:.1e})", out.empty() ? "" : ", ",
                       limited[k] * unit, limited[k + 1] * unit, limited[k + 2]);
  }
  return out;
}

std::array<std::size_t, 4> DrivenSubstructureModel::PartSizes() const
{
  const std::size_t n = nG, ne = excitations.size(), np = ports.size();
  return {n * (n + 1) / 2, n * ne, n * np, np * ne};
}

std::vector<std::complex<double>> DrivenSubstructureModel::Flatten(Record &&r)
{
  std::vector<std::complex<double>> x = std::move(r.S);
  x.insert(x.end(), r.g.begin(), r.g.end());
  x.insert(x.end(), r.h.begin(), r.h.end());
  x.insert(x.end(), r.c.begin(), r.c.end());
  r = Record();
  return x;
}

std::vector<std::complex<double>>
DrivenSubstructureModel::ModalPart::Coupling(std::size_t m, double omega) const
{
  const std::complex<double> iw(0.0, omega);
  std::vector<std::complex<double>> u(uK[m].size());
  for (std::size_t i = 0; i < u.size(); i++)
  {
    u[i] = uK[m][i] + iw * uC[m][i] - omega * omega * uM[m][i];
  }
  return u;
}

std::complex<double> DrivenSubstructureModel::ModalPart::Pole(std::size_t m,
                                                              double omega) const
{
  return -1.0 / ((std::complex<double>(0.0, omega) - lambda[m]) * norm[m]);
}

void DrivenSubstructureModel::ModalPart::Add(const EnvironmentModes::Mode &mode,
                                             double omega, int num_sources,
                                             const SubstructureInterface &iface,
                                             MPI_Comm comm)
{
  MFEM_VERIFY(mode.uK.size() == static_cast<std::size_t>(iface.count) &&
                  static_cast<int>(mode.pairings.size()) >= num_sources,
              "A mode's couplings or pairings do not match the environment!");
  auto gather = [&](const std::vector<std::complex<double>> &rows)
  {
    std::vector<std::complex<double>> all(iface.size);
    MPI_Allgatherv(rows.data(), iface.count, mpi::DataType<std::complex<double>>(),
                   all.data(), iface.counts.data(), iface.offsets.data(),
                   mpi::DataType<std::complex<double>>(), comm);
    return all;
  };
  lambda.push_back(mode.lambda);
  norm.push_back(mode.norm);
  uK.push_back(gather(mode.uK));
  uC.push_back(gather(mode.uC));
  uM.push_back(gather(mode.uM));
  // The sources' pairings at omega are iω φᵀ b¹.
  const std::complex<double> iw(0.0, omega);
  for (int k = 0; k < num_sources; k++)
  {
    src.push_back(mode.pairings[k] / iw);
  }
  port.insert(port.end(), mode.pairings.begin() + num_sources, mode.pairings.end());
}

namespace
{

// x += the modal part at ω (of sign) of the parts of a record of this process: its share
// [e0, e1) of the lower triangle of S_E, and, if g, g (nG x ne), h (nG x np) and c (np x
// ne), column-major.
void AddModalTerms(const DrivenSubstructureModel::ModalPart &modal, int nG, int ne, int np,
                   double omega, double sign, long long e0, long long e1,
                   std::complex<double> *S, std::complex<double> *g,
                   std::complex<double> *h, std::complex<double> *c)
{
  const std::size_t nm = modal.Size();
  std::vector<std::vector<std::complex<double>>> u(nm);
  std::vector<std::complex<double>> f(nm);
  for (std::size_t m = 0; m < nm; m++)
  {
    u[m] = modal.Coupling(m, omega);
    f[m] = sign * modal.Pole(m, omega);
  }
  auto [a, b] = TriangleEntry(nG, e0);
  for (long long e = e0; e < e1; e++)
  {
    std::complex<double> s = 0.0;
    for (std::size_t m = 0; m < nm; m++)
    {
      s += f[m] * u[m][a] * u[m][b];
    }
    S[e - e0] += s;
    if (++a == nG)
    {
      a = ++b;
    }
  }
  if (!g)
  {
    return;
  }
  const std::complex<double> iw(0.0, omega);
  for (std::size_t m = 0; m < nm; m++)
  {
    for (int k = 0; k < ne; k++)
    {
      const std::complex<double> fs = f[m] * iw * modal.src[m * ne + k];
      for (int i = 0; i < nG; i++)
      {
        g[static_cast<std::size_t>(k) * nG + i] += fs * u[m][i];
      }
      for (int j = 0; j < np; j++)
      {
        c[static_cast<std::size_t>(k) * np + j] -= fs * modal.port[m * np + j];
      }
    }
    for (int j = 0; j < np; j++)
    {
      const std::complex<double> fp = f[m] * modal.port[m * np + j];
      for (int i = 0; i < nG; i++)
      {
        h[static_cast<std::size_t>(j) * nG + i] += fp * u[m][i];
      }
    }
  }
}

}  // namespace

void DrivenSubstructureModel::AddModalPart(double omega, double sign, Record &r,
                                           MPI_Comm comm) const
{
  if (modal.Size() == 0)
  {
    return;
  }
  const int ne = static_cast<int>(excitations.size()), np = static_cast<int>(ports.size());
  const auto [e0, e1] = TriangleShare(nG, comm);
  MFEM_VERIFY(r.S.size() == static_cast<std::size_t>(e1 - e0),
              "A record's share of S_E is not that of this process!");
  const bool parts = !r.g.empty() || !r.h.empty() || !r.c.empty();
  MFEM_VERIFY(!parts || (r.g.size() == static_cast<std::size_t>(nG) * ne &&
                         r.h.size() == static_cast<std::size_t>(nG) * np &&
                         r.c.size() == static_cast<std::size_t>(np) * ne),
              "A record's parts do not match its model!");
  AddModalTerms(modal, nG, ne, np, omega, sign, e0, e1, r.S.data(),
                parts ? r.g.data() : nullptr, r.h.data(), r.c.data());
}

void DrivenSubstructureModel::AddModalPart(double omega, double sign,
                                           std::vector<std::complex<double>> &x,
                                           MPI_Comm comm) const
{
  if (modal.Size() == 0)
  {
    return;
  }
  const int ne = static_cast<int>(excitations.size()), np = static_cast<int>(ports.size());
  const auto [e0, e1] = TriangleShare(nG, comm);
  const auto sz = PartSizes();
  const std::size_t share = static_cast<std::size_t>(e1 - e0), rest = sz[1] + sz[2] + sz[3];
  MFEM_VERIFY(x.size() == share || x.size() == share + rest,
              "A flat record is not that of this process!");
  std::complex<double> *g = (x.size() > share) ? x.data() + share : nullptr;
  AddModalTerms(modal, nG, ne, np, omega, sign, e0, e1, x.data(), g,
                g ? g + sz[1] : nullptr, g ? g + sz[1] + sz[2] : nullptr);
}

std::size_t DrivenSubstructureModel::RecordBytes() const
{
  const auto sz = PartSizes();
  return sizeof(std::complex<double>) * (sz[0] + sz[1] + sz[2] + sz[3]);
}

std::size_t DrivenSubstructureModel::RealRecordBytes(int r) const
{
  const auto sz = PartSizes();
  return sizeof(double) * (sz[0] + 1 + static_cast<std::size_t>(r) * (nG + 1)) +
         sizeof(std::complex<double>) * (sz[1] + sz[2] + sz[3]);
}

std::size_t
DrivenSubstructureModel::CompressedRecordBytes(const std::vector<int> &block_ranks,
                                               int r) const
{
  const auto sz = PartSizes();
  MFEM_VERIFY(static_cast<long long>(block_ranks.size()) == TriangleSize(clusters.Size()),
              "The blocks of a compressed record are not those of its clusters!");
  const std::size_t entries = CompressedEntries(block_ranks);
  std::size_t bytes = sizeof(long long) + sizeof(int) * block_ranks.size() +
                      ((r >= 0) ? sizeof(double) : sizeof(std::complex<double>)) * entries +
                      sizeof(std::complex<double>) * (sz[1] + sz[2] + sz[3]);
  if (r >= 0)
  {
    bytes += sizeof(double) * (1 + static_cast<std::size_t>(r) * (nG + 1));
  }
  return bytes;
}

std::size_t
DrivenSubstructureModel::CompressedEntries(const std::vector<int> &block_ranks) const
{
  return palace::CompressedEntries(clusters, block_ranks);
}

void DrivenSubstructureModel::SetCompression(double tol)
{
  compression_tol = tol;
  clusters = (tol > 0.0) ? BisectPoints(SignaturePoints(signatures, sig_w),
                                        std::clamp(nG / 16, kMinClusterLeaf, kClusterLeaf))
                         : PointClusters();
}

void DrivenSubstructureModel::WriteHeader(const std::string &path, bool create) const
{
  MFEM_VERIFY(weights.empty() || weights.size() == omega.size(),
              "Invalid substructuring model header!");
  if (create)
  {
    ModelFile::Create(path, MPI_COMM_SELF);
    InterfaceRecords{nG, sig_w, signatures, length_scale}.Append(path, MPI_COMM_SELF);
    if (region_mesh.written)
    {
      AppendRegionMeshRecords(path, MPI_COMM_SELF, region_mesh);
    }
  }
  std::vector<double> centers;
  for (const auto &c : fp_centers)
  {
    centers.insert(centers.end(), c.begin(), c.end());
  }
  const bool compressed = compression_tol > 0.0;
  AppendArray(path, kHeaderTag,
              std::vector<int>{(modal.Size() > 0)
                                   ? (compressed ? kCompressedModalVersion : kModalVersion)
                                   : (compressed ? kCompressedVersion : kVersion)});
  AppendArray(path, kCentersTag, centers);
  AppendArray(path, kEnvFpTag, env_fp);
  AppendArray(path, kExcitationsTag, excitations);
  AppendArray(path, kSourceFpTag, exc_fp);
  AppendArray(path, kPortsTag, ports);
  AppendArray(path, kPortAttributesTag, port_attributes);
  AppendArray(path, kFrequenciesTag, omega);
  AppendArray(path, kWeightsTag, weights);
  AppendArray(path, kSamplingTag,
              std::vector<double>{error, tol, passivity, converged ? 1.0 : 0.0});
  AppendArray(path, kLimitedTag, limited);
  if (compressed)
  {
    const std::vector<int> &off = clusters.offset, &perm = clusters.perm;
    const int nc = clusters.Size();
    ModelFile::Append(path, MPI_COMM_SELF, kClustersTag,
                      static_cast<long long>(sizeof(double) +
                                             sizeof(int) * (1 + off.size() + perm.size())),
                      [&](std::ostream &f)
                      {
                        f.write(reinterpret_cast<const char *>(&compression_tol),
                                sizeof(double));
                        f.write(reinterpret_cast<const char *>(&nc), sizeof(int));
                        f.write(reinterpret_cast<const char *>(off.data()),
                                static_cast<std::streamsize>(sizeof(int) * off.size()));
                        f.write(reinterpret_cast<const char *>(perm.data()),
                                static_cast<std::streamsize>(sizeof(int) * perm.size()));
                      });
  }
  const std::vector<char> record = environment.Serialize();
  ModelFile::Append(
      path, MPI_COMM_SELF, kEnvRecordTag, static_cast<long long>(record.size()),
      [&](std::ostream &f)
      { f.write(record.data(), static_cast<std::streamsize>(record.size())); });
}

void DrivenSubstructureModel::AppendRecord(const std::string &path, const Record &r,
                                           MPI_Comm comm) const
{
  // S_E by the columns of its lower triangle, from the shares of the processes, then g, h
  // and c: real, with its imaginary part as r, the r eigenvalues and the nG x r factor of
  // U diag(lambda) U^T after it, when that part is of low rank, else complex.
  using T = std::complex<double>;
  const auto size = TriangleShareSizes(nG, comm);
  const auto low =
      LowRankImaginaryPart(comm, nG, r.S, kRealRecordTol, nG / kRealRecordRankDivisor);
  if (compression_tol > 0.0)
  {
    AppendCompressedRecord(path, r, low ? &*low : nullptr, comm);
    return;
  }
  auto writer = [](std::ostream &f)
  {
    return [&f]<typename V>(const V *x, std::size_t n)
    {
      f.write(reinterpret_cast<const char *>(x),
              static_cast<std::streamsize>(sizeof(V) * n));
    };
  };
  auto tail = [&](std::ostream &f)
  {
    auto write = writer(f);
    write(r.g.data(), r.g.size());
    write(r.h.data(), r.h.size());
    write(r.c.data(), r.c.size());
  };
  if (!low)
  {
    ModelFile::Append(
        path, comm, kRecordTag, static_cast<long long>(RecordBytes()),
        [&](std::ostream &f)
        {
          auto write = writer(f);
          ToRoot<T>(comm, r.S, size, kTriangleChunk,
                    [&](const T *x, std::size_t n) { write(x, n); });
          tail(f);
        },
        [&]() { ToRoot<T>(comm, r.S, size, kTriangleChunk, {}); });
    return;
  }
  std::vector<double> re(r.S.size());
  for (std::size_t q = 0; q < re.size(); q++)
  {
    re[q] = r.S[q].real();
  }
  const int rank = low->Rank();
  ModelFile::Append(
      path, comm, kRealRecordTag, static_cast<long long>(RealRecordBytes(rank)),
      [&](std::ostream &f)
      {
        auto write = writer(f);
        ToRoot<double>(comm, re, size, kTriangleChunk,
                       [&](const double *x, std::size_t n) { write(x, n); });
        const double rr = rank;
        write(&rr, 1);
        write(low->lambda.data(), low->lambda.size());
        write(low->U.data(), low->U.size());
        tail(f);
      },
      [&]() { ToRoot<double>(comm, re, size, kTriangleChunk, {}); });
}

void DrivenSubstructureModel::AppendCompressedRecord(const std::string &path,
                                                     const Record &r,
                                                     const LowRankPart *low,
                                                     MPI_Comm comm) const
{
  // S_E (its real part, for a real record) in block low-rank form within compression_tol
  // ‖S_E‖₂: the number of blocks and the ranks of all of them, the blocks of the processes
  // in rank order (which is that of the blocks), then the imaginary part of a real record
  // and g, h and c.
  auto layout = std::make_shared<const BlrLayout>(comm, PointClusters(clusters));
  auto write = [](std::ostream &f, const auto *x, std::size_t n)
  {
    f.write(reinterpret_cast<const char *>(x),
            static_cast<std::streamsize>(sizeof(*x) * n));
  };
  auto append = [&]<typename T>(const BlrSymmetric<T> &B, std::uint32_t tag)
  {
    std::vector<int> ranks;
    std::vector<T> data;
    for (const auto &blk : B.Blocks())
    {
      ranks.push_back(blk.rank);
      data.insert(data.end(), blk.data.begin(), blk.data.end());
    }
    const int nprocs = Mpi::Size(comm);
    std::vector<int> counts(nprocs), displs(nprocs);
    for (int q = 0; q < nprocs; q++)
    {
      counts[q] = static_cast<int>(layout->First(q + 1) - layout->First(q));
      displs[q] = static_cast<int>(layout->First(q));
    }
    const bool root = Mpi::Root(comm);
    std::vector<int> all(root ? layout->NumBlocks() : 0);
    MPI_Gatherv(ranks.data(), static_cast<int>(ranks.size()), MPI_INT, all.data(),
                counts.data(), displs.data(), MPI_INT, 0, comm);
    long long n_data = static_cast<long long>(data.size());
    std::vector<long long> sizes(nprocs);
    MPI_Allgather(&n_data, 1, MPI_LONG_LONG, sizes.data(), 1, MPI_LONG_LONG, comm);
    const int rank = low ? low->Rank() : -1;
    const long long bytes =
        root ? static_cast<long long>(CompressedRecordBytes(all, rank)) : 0;
    ModelFile::Append(
        path, comm, tag, bytes,
        [&](std::ostream &f)
        {
          const long long nb = layout->NumBlocks();
          write(f, &nb, 1);
          write(f, all.data(), all.size());
          ToRoot<T>(comm, data, sizes, kTriangleChunk,
                    [&](const T *x, std::size_t n) { write(f, x, n); });
          if (low)
          {
            const double rr = rank;
            write(f, &rr, 1);
            write(f, low->lambda.data(), low->lambda.size());
            write(f, low->U.data(), low->U.size());
          }
          write(f, r.g.data(), r.g.size());
          write(f, r.h.data(), r.h.size());
          write(f, r.c.data(), r.c.size());
        },
        [&]() { ToRoot<T>(comm, data, sizes, kTriangleChunk, {}); });
  };
  if (low)
  {
    std::vector<double> re(r.S.size());
    for (std::size_t q = 0; q < re.size(); q++)
    {
      re[q] = r.S[q].real();
    }
    append(BlrSymmetric<double>(layout, re, compression_tol * low->norm),
           kCompressedRecordTag);
  }
  else
  {
    append(BlrSymmetric<std::complex<double>>(
               layout, r.S, compression_tol * TriangleNorm(comm, nG, r.S)),
           kCompressedComplexRecordTag);
  }
}

void DrivenSubstructureModel::WriteModes(const std::string &path) const
{
  // Each mode: λ, n, uK, uC and uM on Γ, its pairings with the sources and with the port
  // functionals.
  const std::size_t ne = excitations.size(), np = ports.size();
  std::vector<std::complex<double>> x;
  for (std::size_t m = 0; m < modal.Size(); m++)
  {
    x.push_back(modal.lambda[m]);
    x.push_back(modal.norm[m]);
    for (const auto *u : {&modal.uK[m], &modal.uC[m], &modal.uM[m]})
    {
      x.insert(x.end(), u->begin(), u->end());
    }
    x.insert(x.end(), modal.src.begin() + m * ne, modal.src.begin() + (m + 1) * ne);
    x.insert(x.end(), modal.port.begin() + m * np, modal.port.begin() + (m + 1) * np);
  }
  AppendArray(path, kModesTag, x);
  AppendArray(path, kModesWindowTag,
              std::vector<double>{modal.lo, modal.hi, modal.band_lo, modal.band_hi,
                                  modal.reach, modal.tol});
}

namespace
{

// The entries of the last record of a tag (a whole number of them), with incomplete(false)
// for a missing or partial one. Collective.
template <typename V>
void ReadTag(const ModelFile &file, const std::string &path, MPI_Comm comm,
             std::uint32_t tag, V &v, const std::function<void(bool)> &incomplete)
{
  using T = typename V::value_type;
  const auto *r = file.Find(tag);
  incomplete(r && r->size % static_cast<long long>(sizeof(T)) == 0);
  const std::vector<char> p = ModelFile::ReadPayload(path, *r, comm);
  incomplete(p.size() == static_cast<std::size_t>(r->size));
  v.resize(p.size() / sizeof(T));
  std::memcpy(v.data(), p.data(), p.size());
}

}  // namespace

void DrivenSubstructureModel::ReadShared(const ModelFile &file, const std::string &path,
                                         MPI_Comm comm,
                                         const std::function<void(bool)> &incomplete,
                                         const std::function<void(bool)> &version)
{
  auto read = [&](std::uint32_t tag, auto &v)
  { ReadTag(file, path, comm, tag, v, incomplete); };
  std::vector<int> head;
  read(kHeaderTag, head);
  version(head.size() == 1 &&
          (head[0] == kVersion || head[0] == kModalVersion || head[0] == kComplexVersion ||
           head[0] == kComplexModalVersion || head[0] == kCompressedVersion ||
           head[0] == kCompressedModalVersion));
  std::vector<double> centers;
  read(kCentersTag, centers);
  incomplete(centers.size() == 9);
  for (int k = 0; k < 3; k++)
  {
    std::copy_n(centers.begin() + 3 * k, 3, fp_centers[k].begin());
  }
  read(kEnvFpTag, env_fp);
  read(kExcitationsTag, excitations);
  read(kSourceFpTag, exc_fp);
  incomplete(exc_fp.size() == kSourceFp * excitations.size());
  read(kPortsTag, ports);
  read(kPortAttributesTag, port_attributes);
  InterfaceRecords iface;
  incomplete(iface.Read(path, file, comm));
  nG = iface.n;
  sig_w = iface.width;
  signatures = std::move(iface.signatures);
  length_scale = iface.length;
  // The modal part of a model of the modal version, which its records exclude, and the
  // window of the search of a run with "EnvironmentModes", even one that found no mode.
  modal = {};
  if (head[0] == kModalVersion || head[0] == kComplexModalVersion ||
      head[0] == kCompressedModalVersion)
  {
    std::vector<std::complex<double>> x;
    read(kModesTag, x);
    incomplete(SetModalPart(x));
  }
  if (file.Find(kModesWindowTag))
  {
    std::vector<double> w;
    read(kModesWindowTag, w);
    incomplete(w.size() == 6);
    modal.lo = w[0];
    modal.hi = w[1];
    modal.band_lo = w[2];
    modal.band_hi = w[3];
    modal.reach = w[4];
    modal.tol = w[5];
  }
  // The clusters of the records in block low-rank form.
  compression_tol = 0.0;
  clusters = {};
  if (head[0] == kCompressedVersion || head[0] == kCompressedModalVersion)
  {
    const auto *r = file.Find(kClustersTag);
    incomplete(r != nullptr);
    const std::vector<char> p = ModelFile::ReadPayload(path, *r, comm);
    int nc = -1;
    if (p.size() >= sizeof(double) + sizeof(int))
    {
      std::memcpy(&compression_tol, p.data(), sizeof(double));
      std::memcpy(&nc, p.data() + sizeof(double), sizeof(int));
    }
    incomplete(nc >= 0 && compression_tol > 0.0 &&
               p.size() == sizeof(double) + sizeof(int) * (2 + nc + std::size_t(nG)));
    std::vector<int> off(nc + 1), perm(nG);
    const char *q = p.data() + sizeof(double) + sizeof(int);
    std::memcpy(off.data(), q, sizeof(int) * off.size());
    std::memcpy(perm.data(), q + sizeof(int) * off.size(), sizeof(int) * perm.size());
    clusters = PointClusters(std::move(perm), std::move(off));
  }
}

void DrivenSubstructureModel::ReadHeader(const std::string &path, MPI_Comm comm)
{
  const auto file = ModelFile::Read(path, comm);
  MFEM_VERIFY(file.version > 0, "Cannot read the driven substructuring model \""
                                    << path
                                    << "\" (run offline first, without \"ModelFile\")!");
  auto incomplete = [&](bool ok)
  {
    MFEM_VERIFY(ok, "The saved substructuring model \""
                        << path
                        << "\" is incomplete: rerun offline (without \"ModelFile\")!");
  };
  ReadShared(file, path, comm, incomplete,
             [&](bool ok)
             {
               MFEM_VERIFY(ok, "The saved substructuring model \""
                                   << path
                                   << "\" was written by another version of Palace: rerun "
                                      "offline (without \"ModelFile\")!");
             });
  auto read = [&](std::uint32_t tag, auto &v)
  { ReadTag(file, path, comm, tag, v, incomplete); };
  std::vector<double> sampling;
  read(kFrequenciesTag, omega);
  read(kWeightsTag, weights);
  incomplete(!omega.empty() && (weights.empty() || weights.size() == omega.size()));
  read(kSamplingTag, sampling);
  incomplete(sampling.size() == 4);
  error = sampling[0];
  tol = sampling[1];
  passivity = sampling[2];
  converged = sampling[3] != 0.0;
  // A model whose samples limit no region, or saved before the record was, has none.
  limited.clear();
  if (file.Find(kLimitedTag))
  {
    read(kLimitedTag, limited);
  }
  const auto *e = file.Find(kEnvRecordTag);
  incomplete(e);
  const auto record =
      EnvironmentRecord::Deserialize(ModelFile::ReadPayload(path, *e, comm));
  incomplete(record.has_value());
  environment = *record;
}

bool DrivenSubstructureModel::SetModalPart(const std::vector<std::complex<double>> &x)
{
  const std::size_t ne = excitations.size(), np = ports.size(),
                    stride = 2 + 3 * static_cast<std::size_t>(nG) + ne + np;
  if (x.empty() || x.size() % stride != 0)
  {
    return false;
  }
  for (std::size_t q = 0; q < x.size(); q += stride)
  {
    auto it = x.begin() + q;
    modal.lambda.push_back(*it++);
    modal.norm.push_back(*it++);
    for (auto *u : {&modal.uK, &modal.uC, &modal.uM})
    {
      u->emplace_back(it, it + nG);
      it += nG;
    }
    modal.src.insert(modal.src.end(), it, it + ne);
    modal.port.insert(modal.port.end(), it + ne, it + ne + np);
  }
  return true;
}

void DrivenSubstructureModel::ReadModes(const std::string &path, MPI_Comm comm)
{
  const auto file = ModelFile::Read(path, comm);
  MFEM_VERIFY(file.version > 0,
              "Cannot read the environment's modes \""
                  << path
                  << "\" (save them first, with "
                     "config[\"Solver\"][\"Substructuring\"][\"EnvironmentModesOnly\"])!");
  auto incomplete = [&](bool ok)
  {
    MFEM_VERIFY(ok,
                "The saved environment's modes \""
                    << path
                    << "\" are incomplete: save them again, with "
                       "config[\"Solver\"][\"Substructuring\"][\"EnvironmentModesOnly\"]!");
  };
  ReadShared(file, path, comm, incomplete,
             [&](bool ok)
             {
               MFEM_VERIFY(ok, "The saved environment's modes \""
                                   << path
                                   << "\" were written by another version of Palace: save "
                                      "them again, with "
                                      "config[\"Solver\"][\"Substructuring\"]["
                                      "\"EnvironmentModesOnly\"]!");
             });
  // A model whose search found no mode has no modal part, but its window.
  incomplete(file.Find(kModesWindowTag) != nullptr);
}

int DrivenSubstructureModel::NumRecords(const std::string &path) const
{
  return static_cast<int>(FrequencyRecords(ModelFile::Read(path, MPI_COMM_SELF)).size());
}

void DrivenSubstructureModel::TruncateRecords(const std::string &path, int n) const
{
  // Before the tag and size of the next record, if any, else at the end of the last
  // complete record (dropping an incomplete one).
  const auto file = ModelFile::Read(path, MPI_COMM_SELF);
  const auto records = FrequencyRecords(file);
  const auto end = (static_cast<std::size_t>(n) < records.size())
                       ? records[n].pos - static_cast<long long>(sizeof(std::uint32_t) +
                                                                 sizeof(long long))
                       : file.records.back().pos + file.records.back().size;
  std::filesystem::resize_file(path, end);
}

bool DrivenSubstructureModel::SameHeader(const DrivenSubstructureModel &saved,
                                         double source_tol) const
{
  auto same = [](const std::vector<std::array<double, 6>> &a,
                 const std::vector<std::array<double, 6>> &b)
  {
    return std::ranges::equal(a, b, [](const auto &x, const auto &y)
                              { return MomentsMatch(x, y, kEnvironmentTol); });
  };
  const EnvironmentRecord &env = environment, &saved_env = saved.environment;
  if (saved.nG != nG || saved.sig_w != sig_w || saved.signatures != signatures ||
      saved.excitations != excitations || saved.exc_fp.size() != exc_fp.size() ||
      saved.ports != ports || saved.port_attributes != port_attributes ||
      saved.omega != omega || saved.weights != weights ||
      saved.length_scale != length_scale || saved.compression_tol != compression_tol ||
      !SameEnvironment(saved.env_fp, env_fp) || saved_env.attributes != env.attributes ||
      saved_env.bdr_attributes != env.bdr_attributes ||
      saved_env.config_hash != env.config_hash ||
      saved_env.excitations_hash != env.excitations_hash ||
      !same(saved_env.moments, env.moments) ||
      !same(saved_env.bdr_moments, env.bdr_moments))
  {
    return false;
  }
  for (std::size_t e = 0; e < excitations.size(); e++)
  {
    if (!SameSource(exc_fp.data() + kSourceFp * e, saved.exc_fp.data() + kSourceFp * e,
                    source_tol))
    {
      return false;
    }
  }
  return true;
}

std::vector<DrivenSubstructureModel::RecordLayout>
DrivenSubstructureModel::RecordLayouts(const std::string &path, MPI_Comm comm) const
{
  // The rank of a real record after its real part, and the ranks of the blocks of one in
  // block low-rank form before them (then the rank of a real one after them), read on
  // root.
  const auto records = FrequencyRecords(ModelFile::Read(path, comm));
  std::vector<double> ranks(records.size(), -1.0);
  std::vector<std::vector<int>> blocks(records.size());
  if (Mpi::Root(comm))
  {
    std::ifstream f(path, std::ios::binary);
    for (std::size_t j = 0; j < records.size() && f; j++)
    {
      const auto tag = records[j].tag;
      if (tag == kRealRecordTag)
      {
        f.seekg(records[j].pos + static_cast<long long>(sizeof(double) * PartSizes()[0]));
        f.read(reinterpret_cast<char *>(&ranks[j]), sizeof(double));
      }
      else if (tag == kCompressedRecordTag || tag == kCompressedComplexRecordTag)
      {
        long long nb = 0;
        f.seekg(records[j].pos);
        f.read(reinterpret_cast<char *>(&nb), sizeof(nb));
        if (!f || nb != TriangleSize(clusters.Size()))
        {
          ranks[j] = -2.0;
          continue;
        }
        blocks[j].resize(nb);
        f.read(reinterpret_cast<char *>(blocks[j].data()),
               static_cast<std::streamsize>(sizeof(int) * blocks[j].size()));
        if (f && tag == kCompressedRecordTag)
        {
          f.seekg(records[j].pos +
                  static_cast<long long>(sizeof(long long) + sizeof(int) * nb +
                                         sizeof(double) * CompressedEntries(blocks[j])));
          f.read(reinterpret_cast<char *>(&ranks[j]), sizeof(double));
        }
      }
      ranks[j] = f ? ranks[j] : -2.0;
    }
  }
  Mpi::Broadcast(static_cast<int>(ranks.size()), ranks.data(), 0, comm);
  std::vector<RecordLayout> layouts;
  for (std::size_t j = 0; j < records.size(); j++)
  {
    int nb = static_cast<int>(blocks[j].size());
    Mpi::Broadcast(1, &nb, 0, comm);
    blocks[j].resize(nb);
    Mpi::Broadcast(nb, blocks[j].data(), 0, comm);
    const auto tag = records[j].tag;
    const int r = static_cast<int>(ranks[j]);
    const bool complex = (tag == kRecordTag || tag == kCompressedComplexRecordTag);
    std::size_t bytes = 0;
    if (tag == kRecordTag)
    {
      bytes = RecordBytes();
    }
    else if (tag == kRealRecordTag)
    {
      bytes = (r >= 0) ? RealRecordBytes(r) : 0;
    }
    else if (nb > 0 && (complex || r >= 0))
    {
      bytes = CompressedRecordBytes(blocks[j], complex ? -1 : r);
    }
    MFEM_VERIFY(records[j].size == static_cast<long long>(bytes),
                "Truncated substructuring model \"" << path << "\"!");
    layouts.push_back({records[j].pos, complex ? -1 : r, std::move(blocks[j])});
  }
  return layouts;
}

std::vector<int> EnvironmentPorts(const IoData &iodata, const DrivenSubstructure &ds,
                                  std::vector<int> &port_attributes)
{
  std::vector<int> env_ports;
  port_attributes.clear();
  auto add = [&port_attributes](std::vector<int> attrs)
  {
    std::ranges::sort(attrs);
    port_attributes.push_back(static_cast<int>(attrs.size()));
    port_attributes.insert(port_attributes.end(), attrs.begin(), attrs.end());
  };
  for (const auto &[idx, data] : iodata.boundaries.lumpedport)
  {
    std::vector<int> attrs;
    for (const auto &elem : data.elements)
    {
      attrs.insert(attrs.end(), elem.attributes.begin(), elem.attributes.end());
    }
    auto mark = ds.BoundaryTrueDofs(attrs);
    double n[3] = {0.0, 0.0, 0.0};  // environment interior, interface, region interior
    for (std::size_t i = 0; i < mark.size(); i++)
    {
      n[0] += mark[i] && ds.GetInterface().env_int[i];
      n[1] += mark[i] && ds.GetInterface().gamma[i];
      n[2] += mark[i] && ds.GetInterface().region_int[i];
    }
    Mpi::GlobalSum(3, n, ds.GetComm());
    MFEM_VERIFY(n[1] == 0.0 && (n[0] == 0.0 || n[2] == 0.0),
                "Lumped port " << idx
                               << " touches the substructuring interface: a saved driven "
                                  "model needs the lumped ports away from it!");
    if (n[0] > 0.0)
    {
      env_ports.push_back(idx);
      add(attrs);
    }
  }
  for (int idx : ds.EnvironmentWavePorts())
  {
    env_ports.push_back(-idx);
    add(iodata.boundaries.waveport.at(idx).attributes);
  }
  return env_ports;
}

int FindValue(const std::vector<double> &y, double x, double tol)
{
  for (std::size_t j = 0; j < y.size(); j++)
  {
    if (std::abs(y[j] - x) <= tol * std::max(std::abs(x), std::abs(y[j])))
    {
      return static_cast<int>(j);
    }
  }
  return -1;
}

double SourceTolerance(const IoData &iodata, const PortExcitations &port_excitations,
                       const std::vector<int> &env_ports, int excitation_idx)
{
  double tol = 1.0e-10;
  for (int p : port_excitations.excitations.at(excitation_idx).wave_port)
  {
    if (std::ranges::find(env_ports, -p) != env_ports.end())
    {
      tol = std::max(tol, 100.0 * iodata.boundaries.waveport.at(p).eig_tol);
    }
  }
  return tol;
}

}  // namespace palace
