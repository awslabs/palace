// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "environmentoperator.hpp"

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <numbers>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include "linalg/lowertriangle.hpp"
#include "models/portexcitations.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

extern "C"
{
  void zgemm_(const char *, const char *, const int *, const int *, const int *,
              const std::complex<double> *, const std::complex<double> *, const int *,
              const std::complex<double> *, const int *, const std::complex<double> *,
              std::complex<double> *, const int *);
}

namespace palace
{

using namespace std::complex_literals;

EnvironmentOperator::EnvironmentOperator(const IoData &iodata, SpaceOperator &space_op,
                                         int grid_procs)
  : EnvironmentOperator(iodata, space_op, nullptr, {}, grid_procs)
{
}

EnvironmentOperator::EnvironmentOperator(const IoData &iodata, SpaceOperator &space_op,
                                         const DrivenSubstructureModel &sampled,
                                         const RecordFunction &record,
                                         const ExpandFunction &expand)
  : EnvironmentOperator(iodata, space_op, &sampled, record, 0)
{
  MFEM_VERIFY(!expand || model.weights.empty(),
              "A rational substructuring model does not expand its environment!");
  this->expand = expand;
}

EnvironmentOperator::EnvironmentOperator(const IoData &iodata, SpaceOperator &space_op,
                                         const DrivenSubstructureModel *sampled,
                                         const RecordFunction &record, int grid_procs)
  : comm(space_op.GetComm()), root(Mpi::Root(comm)),
    model_path(iodata.solver.substructuring->model_file),
    region_attrs(iodata.solver.substructuring->region_attributes)
{
  const auto &sub = *iodata.solver.substructuring;
  const double unit_GHz = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
                          (2 * std::numbers::pi);

  // The mesh and the configuration of the environment are those of the model (the sources
  // of the excitations, which may be fewer, are checked one by one below), or a mesh of the
  // region alone was read with the model's collar (see AddModelCollar). A model sampled in
  // this run is of its environment.
  if (sampled)
  {
    model = *sampled;
  }
  else
  {
    model.ReadHeader(model_path, comm);
    region_mesh = model.environment.CheckMesh(
        space_op.GetNDSpace().GetParMesh(), *iodata.resolved_config,
        DrivenSubstructureModel::kEnvironmentTol, iodata.region_mesh_interface > 0);
    model.environment.CheckConfig(*iodata.resolved_config, sub.environment_attributes,
                                  region_mesh);
  }
  auto ds = std::make_unique<DrivenSubstructure>(
      space_op, sub.region_attributes, sub.environment_attributes, model,
      region_mesh ? iodata.region_mesh_interface : 0,
      iodata.units.GetMeshLengthRelativeScale());
  if (region_mesh)
  {
    // Γ is on the boundary of the mesh of the region, so a boundary term on it would be the
    // region's alone: in a full run it is of the side of the lower-numbered element (so
    // possibly in S_E), and a conducting sheet couples the two sides. (A model holds no
    // lumped port or surface current on Γ.)
    std::vector<int> attrs;
    for (const auto &data : iodata.boundaries.impedance)
    {
      attrs.insert(attrs.end(), data.attributes.begin(), data.attributes.end());
    }
    for (const auto &data : iodata.boundaries.rational_impedance)
    {
      attrs.insert(attrs.end(), data.attributes.begin(), data.attributes.end());
    }
    for (const auto &data : iodata.boundaries.conductivity)
    {
      attrs.insert(attrs.end(), data.attributes.begin(), data.attributes.end());
    }
    const std::vector<int> on_gamma = ds->InterfaceBoundaryAttributes(attrs);
    MFEM_VERIFY(on_gamma.empty(),
                "On the mesh of the region, boundary conditions on the substructuring "
                "interface (attributes "
                    << fmt::format("{}", fmt::join(on_gamma, ", "))
                    << ") would be held by the region alone: run online on the full mesh!");
  }
  nG = ds->GetInterface().size;
  Mpi::Print("\nSubstructuring: |Γ| = {:d} interface unknowns\n", nG);
  if (!sampled)
  {
    Mpi::Print(" Environment: loaded from {}\n", model_path);
  }
  std::vector<int> port_attributes;
  env_ports = EnvironmentPorts(iodata, *ds, port_attributes);

  // The interface, the local true DOFs of Γ in its order, and the pinned DOFs.
  iface = ds->GetInterface();
  const auto &dbc = space_op.GetNDDbcTDofLists().back();
  std::vector<char> is_dbc(iface.gamma.size(), 0);
  const int *dl = dbc.HostRead();
  for (int q = 0; q < dbc.Size(); q++)
  {
    is_dbc[dl[q]] = 1;
  }
  for (std::size_t i = 0; i < iface.gamma.size(); i++)
  {
    if (iface.gamma[i])
    {
      gamma_local.push_back(static_cast<int>(i));
    }
    else if (!iface.region_int[i] && !is_dbc[i])
    {
      pinned.Append(static_cast<int>(i));
    }
  }
  grid.emplace(comm, nG, grid_procs);
  for (int l = 0; l < grid->LocalRows(); l++)
  {
    grid_rows.push_back(grid->GlobalRow(l));
  }
  for (int l = 0; l < grid->LocalCols(); l++)
  {
    grid_cols.push_back(grid->GlobalCol(l));
  }

  np = static_cast<int>(env_ports.size());
  ne = static_cast<int>(model.excitations.size());

  // The interface, environment and ports of the model.
  const auto &nd = space_op.GetNDSpace().Get();
  const auto signatures = TrueDofSignatures(nd, ds->GetInterface().index, nG);
  auto matched = (model.nG == nG)
                     ? MatchSignatureBasis(signatures, model.signatures, model.sig_w)
                     : std::nullopt;
  MFEM_VERIFY(matched, InterfaceDiffersMessage(
                           signatures, SignatureWidth(nd), model.signatures, model.sig_w,
                           iodata.units.GetMeshLengthRelativeScale(), sub.model_file));
  gamma_map = std::move(*matched);
  saved_to_current.resize(nG);
  for (int g = 0; g < nG; g++)
  {
    for (const auto &[a, coef] : gamma_map.rows[g])
    {
      saved_to_current[a].emplace_back(g, coef);
    }
  }
  // The couplings of the modes on the current interface: dual vectors, as g and h.
  for (std::size_t m = 0; m < model.modal.Size(); m++)
  {
    modal_u.push_back({gamma_map.DualRows(model.modal.uK[m], 1),
                       gamma_map.DualRows(model.modal.uC[m], 1),
                       gamma_map.DualRows(model.modal.uM[m], 1)});
  }
  if (region_mesh)
  {
    Mpi::Print(" The mesh holds the region (the environment is that of the model)\n");
  }
  else if (!sampled)
  {
    MFEM_VERIFY(DrivenSubstructureModel::SameEnvironment(
                    ds->EnvironmentFingerprint(model.omega[0]), model.env_fp),
                kEnvironmentDiffers);
  }
  MFEM_VERIFY(env_ports == model.ports && port_attributes == model.port_attributes,
              "The environment's ports differ from those of the saved substructuring "
              "model, in their indices or attributes!");
  if (!sampled)
  {
    record_layout = model.RecordLayouts(model_path, comm);
    MFEM_VERIFY(record_layout.size() >= model.omega.size(),
                "Truncated substructuring model \"" << model_path << "\"!");
  }

  // Records in block low-rank form: those of a model saved so, or those of a model saved
  // without, or the samples of this run, with "ModelCompressionTol".
  if (model.compression_tol == 0.0 && sub.model_compression_tol > 0.0)
  {
    model.SetCompression(sub.model_compression_tol);
  }
  if (model.compression_tol > 0.0)
  {
    blr = std::make_shared<const BlrLayout>(comm, PointClusters(model.clusters));
  }

  // The frequencies of the sweep: anywhere between the samples of a rational model, or at
  // the frequencies of an exact one.
  const auto &omega_sample = iodata.solver.driven.sample_f;
  if (!model.weights.empty())
  {
    // The band the sampling checked, which the samples at the shifts of the environment's
    // modes extend beyond.
    const auto [lo, hi] = std::ranges::minmax(model.omega);
    const double band_lo = (model.modal.band_hi > 0.0) ? model.modal.band_lo : lo,
                 band_hi = (model.modal.band_hi > 0.0) ? model.modal.band_hi : hi;
    for (double omega : omega_sample)
    {
      MFEM_VERIFY(omega >= band_lo * (1.0 - 1.0e-10) && omega <= band_hi * (1.0 + 1.0e-10),
                  fmt::format("Frequency {:.6g} GHz is outside the band of the saved "
                              "substructuring model ({:.6g} to {:.6g} GHz)!",
                              omega * unit_GHz, band_lo * unit_GHz, band_hi * unit_GHz));
    }
    for (std::size_t j = 0; j < model.omega.size(); j++)
    {
      records.push_back(sampled ? Distribute(record(j), false)
                                : ReadRecord(static_cast<int>(j), false));
    }
    const auto real = std::ranges::count_if(records, [](const Rows &r) { return r.real; });
    Mpi::Print(
        " Rational substructuring model: {:d} samples from {:.3e} to {:.3e} GHz ({:d} "
        "of them real)\n",
        model.omega.size(), lo * unit_GHz, hi * unit_GHz, real);
    if (blr)
    {
      long long held = 0;
      for (const auto &r : records)
      {
        held += static_cast<long long>(r.real ? r.Br.Entries() : r.Bc.Entries());
      }
      Mpi::GlobalSum(1, &held, comm);
      Mpi::Print(
          " Records in block low-rank form within {:.1e} of their 2-norm: {:.1f}% of "
          "the entries of their lower triangles\n",
          model.compression_tol,
          100.0 * static_cast<double>(held) /
              (static_cast<double>(TriangleSize(nG)) * records.size()));
    }
    if (!sampled && !model.converged)
    {
      Mpi::Warning("The saved rational substructuring model did not converge (its sampling "
                   "stopped at {:d} samples, with an error of {:.3e} for \"AdaptiveTol\" "
                   "{:.3e}), so that the results between its samples are unreliable: "
                   "rerun the offline sweep (with a larger "
                   "config[\"Solver\"][\"Substructuring\"][\"AdaptiveMaxSamples\"] if its "
                   "sampling reached it)!\n",
                   model.omega.size(), model.error, model.tol);
    }
    if (!sampled && !model.limited.empty())
    {
      Mpi::Warning(
          "The samples of the saved rational substructuring model are not accurate "
          "to its \"AdaptiveTol\" {:.3e} in {:d} regions of its band: {} GHz (the "
          "least error of their samples), so that the results there are as "
          "accurate as those samples only!\n",
          model.tol, model.limited.size() / 3, LimitedRegions(model.limited, unit_GHz));
    }
    if (!sampled && model.passivity < -model.tol)
    {
      Mpi::Warning("The saved rational substructuring model is not passive between its "
                   "samples (least eigenvalue of Im S_E / ‖S_E‖ {:.3e} below the "
                   "samples'): rerun the offline sweep with a larger "
                   "config[\"Solver\"][\"Substructuring\"][\"AdaptiveMaxSamples\"]!\n",
                   model.passivity);
    }
  }
  else
  {
    if (sampled)
    {
      exact_records = record;
    }
    for (double omega : omega_sample)
    {
      MFEM_VERIFY(FindValue(model.omega, omega) >= 0,
                  fmt::format("Frequency {:.6g} GHz is not in the saved substructuring "
                              "model: online driven substructuring runs at saved "
                              "frequencies only (or anywhere in the band of a model saved "
                              "by an adaptive sweep)!",
                              omega * unit_GHz));
    }
  }

  // The model columns of the excitations with environment sources, which must lie away
  // from Γ (as the lumped ports do).
  const auto &port_excitations = space_op.GetPortExcitations();
  ComplexVector rhs(space_op.GetNDSpace().GetTrueVSize());
  rhs.UseDevice(true);
  for (const auto &[idx, spec] : port_excitations)
  {
    space_op.GetExcitationVector(idx, model.omega[0], rhs);
    MFEM_VERIFY(!ds->OnInterface(rhs),
                "Excitation " << idx
                              << " has sources on the substructuring interface: a saved "
                                 "driven model, or an adaptive sweep, needs the sources "
                                 "(surface currents, current dipoles) away from it!");
    const auto fp = ds->SourceFingerprint(rhs);
    const double tol = SourceTolerance(iodata, port_excitations, env_ports, idx);
    int col = -1;
    for (std::size_t e = 0; e < model.excitations.size(); e++)
    {
      if (model.excitations[e] == idx &&
          DrivenSubstructureModel::SameSource(
              fp.data(), model.exc_fp.data() + DrivenSubstructureModel::kSourceFp * e, tol))
      {
        col = static_cast<int>(e);
      }
    }
    MFEM_VERIFY(fp[0] == 0.0 || col >= 0,
                "Excitation " << idx
                              << " has environment sources that differ from the saved "
                                 "substructuring model!");
    MFEM_VERIFY(!region_mesh || col >= 0 ||
                    std::ranges::find(model.excitations, idx) == model.excitations.end(),
                "Excitation " << idx
                              << " has environment sources that the mesh of the region "
                                 "does not hold: run online on the full mesh!");
    if (col >= 0)
    {
      ex_col[idx] = col;
    }
  }
}

EnvironmentOperator::~EnvironmentOperator() = default;

EnvironmentOperator::Rows
EnvironmentOperator::Distribute(std::vector<std::complex<double>> &&x, bool on_grid) const
{
  const auto range = TriangleShare(nG, comm);
  const auto m = static_cast<std::size_t>(range[1] - range[0]);
  Rows rows = DistributeVectors(root ? x.data() + m : nullptr);
  x.resize(m);
  x.shrink_to_fit();
  if (on_grid)
  {
    rows.S = ToGrid(x);
    return rows;
  }
  // A record of a rational model, held real when its imaginary part is of low rank, as a
  // saved model holds it.
  auto low = LowRankImaginaryPart(comm, nG, x, DrivenSubstructureModel::kRealRecordTol,
                                  nG / DrivenSubstructureModel::kRealRecordRankDivisor);
  if (!low)
  {
    const double norm = blr ? TriangleNorm(comm, nG, x) : 0.0;
    rows.S = std::move(x);
    if (blr)
    {
      Compress(rows, norm);
    }
    return rows;
  }
  rows.real = true;
  rows.Sr.resize(m);
  for (std::size_t q = 0; q < m; q++)
  {
    rows.Sr[q] = x[q].real();
  }
  x = {};
  SetImaginaryPart(rows, std::move(low->lambda), std::move(low->U));
  if (blr)
  {
    Compress(rows, low->norm);
  }
  return rows;
}

void EnvironmentOperator::Compress(Rows &rows, double norm) const
{
  const double thr = model.compression_tol * norm;
  if (rows.real)
  {
    rows.Br = BlrSymmetric<double>(blr, rows.Sr, thr);
    rows.Sr = {};
  }
  else
  {
    rows.Bc = BlrSymmetric<std::complex<double>>(blr, rows.S, thr);
    rows.S = {};
  }
  rows.compressed = true;
}

template <typename T>
BlrSymmetric<T> EnvironmentOperator::ReadBlocks(long long pos,
                                                const std::vector<int> &block_ranks) const
{
  // The blocks of this process are consecutive in the file.
  const auto &cl = blr->Clusters();
  auto entries = [&](long long b)
  {
    const auto [i, j] = blr->Block(b);
    return BlrSymmetric<T>::Entries(cl.Length(i), cl.Length(j), block_ranks[b]);
  };
  std::size_t before = 0;
  for (long long b = 0; b < blr->LocalFirst(); b++)
  {
    before += entries(b);
  }
  std::vector<typename BlrSymmetric<T>::Block> blocks;
  std::ifstream f(model_path, std::ios::binary);
  f.seekg(pos + static_cast<std::streamoff>(sizeof(T) * before));
  for (long long b = blr->LocalFirst(); b < blr->LocalEnd(); b++)
  {
    auto &blk = blocks.emplace_back();
    blk.rank = block_ranks[b];
    blk.data.resize(entries(b));
    f.read(reinterpret_cast<char *>(blk.data.data()),
           static_cast<std::streamsize>(sizeof(T) * blk.data.size()));
  }
  int ok = f.good() || blocks.empty();
  Mpi::GlobalMin(1, &ok, comm);
  MFEM_VERIFY(ok, "Truncated substructuring model \"" << model_path << "\"!");
  return BlrSymmetric<T>(blr, std::move(blocks));
}

std::vector<std::complex<double>>
EnvironmentOperator::ToGrid(const std::vector<std::complex<double>> &share) const
{
  // S_E on the current interface (S_cur = M^-T S M^-1) on the grid, from the shares.
  using T = std::complex<double>;
  const long long e0 = TriangleShare(nG, comm)[0];
  std::vector<T> S(grid->LocalSize(), 0.0);
  RedistributeTriangle<T>(
      comm, nG, [&share, e0](long long e, long long m, T *y)
      { std::copy_n(share.data() + (e - e0), m, y); }, saved_to_current,
      [this](int g, int h) { return grid->Owner(g, h); },
      [this](int g, int h) { return grid->LocalIndex(g, h); }, S);
  return S;
}

EnvironmentOperator::Rows EnvironmentOperator::ReadRecord(int j, bool on_grid) const
{
  // The parts after S_E, small, on root, and the imaginary part of a real record after its
  // real part: by the columns of its lower triangle, or after the number and ranks of its
  // blocks, its blocks in block low-rank form.
  using C = std::complex<double>;
  const auto sz = model.PartSizes();
  const auto &layout = record_layout[j];
  const long long pos = layout.pos;
  const int rank = layout.rank;
  const std::size_t r = std::max(rank, 0), width = (rank < 0) ? sizeof(C) : sizeof(double);
  const long long blocks_pos =
      layout.Compressed()
          ? pos + static_cast<long long>(sizeof(long long) +
                                         sizeof(int) * layout.block_ranks.size())
          : pos;
  const long long real_end =
      blocks_pos +
      static_cast<long long>(width * (layout.Compressed()
                                          ? model.CompressedEntries(layout.block_ranks)
                                          : sz[0]));
  const long long head =
      real_end +
      ((rank < 0) ? 0LL : static_cast<long long>(sizeof(double) * (1 + r * (nG + 1))));
  std::vector<C> tail;
  std::vector<double> lambda, U;
  if (root)
  {
    tail.resize(sz[1] + sz[2] + sz[3]);
    lambda.resize(r);
    U.resize(r * nG);
    std::ifstream f(model_path, std::ios::binary);
    if (rank >= 0)
    {
      f.seekg(real_end + static_cast<long long>(sizeof(double)));
      f.read(reinterpret_cast<char *>(lambda.data()),
             static_cast<std::streamsize>(sizeof(double) * lambda.size()));
      f.read(reinterpret_cast<char *>(U.data()),
             static_cast<std::streamsize>(sizeof(double) * U.size()));
    }
    f.seekg(head);
    f.read(reinterpret_cast<char *>(tail.data()),
           static_cast<std::streamsize>(tail.size() * sizeof(C)));
    MFEM_VERIFY(f, "Truncated substructuring model \"" << model_path << "\"!");
  }
  Rows rows = DistributeVectors(root ? tail.data() : nullptr);
  if (layout.Compressed())
  {
    if (rank >= 0)
    {
      rows.real = true;
      SetImaginaryPart(rows, std::move(lambda), std::move(U));
      rows.Br = ReadBlocks<double>(blocks_pos, layout.block_ranks);
    }
    else
    {
      rows.Bc = ReadBlocks<C>(blocks_pos, layout.block_ranks);
    }
    rows.compressed = true;
    if (!on_grid)
    {
      return rows;
    }
    // S_E on the grid: the blocks, then the imaginary part of a real record.
    std::vector<C> S;
    CompressedToGrid({1.0}, {&rows}, S);
    AddImaginaryParts({1.0}, {rows}, S);
    rows.S = std::move(S);
    rows.real = rows.compressed = false;
    rows.Br = {};
    rows.Bc = {};
    rows.lambda = rows.U = rows.U_rows = rows.U_cols = {};
    return rows;
  }
  if (rank < 0)
  {
    rows.S = on_grid ? ReadSchur<C>(pos) : ReadShare<C>(pos);
    if (!on_grid && blr)
    {
      Compress(rows, TriangleNorm(comm, nG, rows.S));
    }
    return rows;
  }
  rows.real = true;
  SetImaginaryPart(rows, std::move(lambda), std::move(U));
  if (!on_grid)
  {
    rows.Sr = ReadShare<double>(pos);
    if (blr)
    {
      Compress(rows,
               TriangleNorm(comm, nG, std::vector<C>(rows.Sr.begin(), rows.Sr.end())));
    }
    return rows;
  }
  // S_E on the grid: its real part, then its imaginary part.
  const auto re = ReadSchur<double>(pos);
  rows.S.assign(re.begin(), re.end());
  AddImaginaryParts({1.0}, {rows}, rows.S);
  rows.real = false;
  rows.lambda = rows.U = rows.U_rows = rows.U_cols = {};
  return rows;
}

template <typename T>
std::vector<T> EnvironmentOperator::ReadShare(long long pos) const
{
  const auto range = TriangleShare(nG, comm);
  std::vector<T> S(static_cast<std::size_t>(range[1] - range[0]));
  std::ifstream f(model_path, std::ios::binary);
  f.seekg(pos + static_cast<std::streamoff>(sizeof(T)) * range[0]);
  f.read(reinterpret_cast<char *>(S.data()),
         static_cast<std::streamsize>(sizeof(T) * S.size()));
  int ok = f.good();
  Mpi::GlobalMin(1, &ok, comm);
  MFEM_VERIFY(ok, "Truncated substructuring model \"" << model_path << "\"!");
  return S;
}

template <typename T>
std::vector<T> EnvironmentOperator::ReadSchur(long long pos) const
{
  // Each process reads its share of the lower triangle (see TriangleShare), whose entries
  // go to the entries of S_cur = M^-T S M^-1 on the grid they add to.
  std::vector<T> local(grid->LocalSize(), T(0.0));
  std::ifstream f(model_path, std::ios::binary);
  bool ok = f.good();
  RedistributeTriangle<T>(
      comm, nG,
      [&](long long e, long long m, T *x)
      {
        f.seekg(pos + static_cast<std::streamoff>(sizeof(T)) * e);
        f.read(reinterpret_cast<char *>(x), static_cast<std::streamsize>(sizeof(T) * m));
        ok = ok && f.good();
      },
      saved_to_current, [&](int g, int h) { return grid->Owner(g, h); },
      [&](int g, int h) { return grid->LocalIndex(g, h); }, local);
  int all = ok;
  Mpi::GlobalMin(1, &all, comm);
  MFEM_VERIFY(all, "Truncated substructuring model \"" << model_path << "\"!");
  return local;
}

void EnvironmentOperator::SetImaginaryPart(Rows &rows, std::vector<double> &&lambda,
                                           std::vector<double> &&U) const
{
  // U_cur = C U with C = M^-T, as ToGrid maps S, on the rows of the grid's rows and
  // columns of this process.
  int r = static_cast<int>(lambda.size());
  Mpi::Broadcast(1, &r, 0, comm);
  lambda.resize(r);
  U.resize(static_cast<std::size_t>(r) * nG);
  Mpi::Broadcast(r, lambda.data(), 0, comm);
  Mpi::BroadcastLarge(static_cast<std::int64_t>(U.size()), U.data(), 0, comm);
  auto rows_of = [&](const std::vector<int> &dofs)
  {
    const std::size_t L = dofs.size();
    std::vector<double> X(L * r, 0.0);
    for (std::size_t l = 0; l < L; l++)
    {
      for (const auto &[a, coef] : gamma_map.rows[dofs[l]])
      {
        for (int c = 0; c < r; c++)
        {
          X[l + c * L] += coef * U[a + static_cast<std::size_t>(c) * nG];
        }
      }
    }
    return X;
  };
  rows.U_rows = rows_of(grid_rows);
  rows.U_cols = rows_of(grid_cols);
  rows.lambda = std::move(lambda);
  rows.U = root ? std::move(U) : std::vector<double>{};
}

void EnvironmentOperator::AddImaginaryParts(const std::vector<std::complex<double>> &a,
                                            const std::vector<Rows> &recs,
                                            std::vector<std::complex<double>> &C) const
{
  // One product of the rows of the factors, each column scaled by a_k i lambda_kc, with
  // those of the columns.
  using Cx = std::complex<double>;
  const int Lr = static_cast<int>(grid_rows.size()),
            Lc = static_cast<int>(grid_cols.size());
  int R = 0;
  for (const auto &rec : recs)
  {
    R += rec.real ? static_cast<int>(rec.lambda.size()) : 0;
  }
  if (R == 0 || Lr == 0 || Lc == 0)
  {
    return;
  }
  std::vector<Cx> A(static_cast<std::size_t>(Lr) * R), B(static_cast<std::size_t>(Lc) * R);
  int off = 0;
  for (std::size_t k = 0; k < recs.size(); k++)
  {
    const auto &rec = recs[k];
    const int r = rec.real ? static_cast<int>(rec.lambda.size()) : 0;
    for (int c = 0; c < r; c++)
    {
      const Cx coef = a[k] * 1i * rec.lambda[c];
      for (int l = 0; l < Lr; l++)
      {
        A[l + static_cast<std::size_t>(off + c) * Lr] = coef * rec.U_rows[l + c * Lr];
      }
      for (int l = 0; l < Lc; l++)
      {
        B[l + static_cast<std::size_t>(off + c) * Lc] = rec.U_cols[l + c * Lc];
      }
    }
    off += r;
  }
  AddGridProduct(A, B, R, C);
}

void EnvironmentOperator::AddGridProduct(const std::vector<std::complex<double>> &A,
                                         const std::vector<std::complex<double>> &B, int k,
                                         std::vector<std::complex<double>> &C) const
{
  const int Lr = static_cast<int>(grid_rows.size()),
            Lc = static_cast<int>(grid_cols.size());
  if (k == 0 || Lr == 0 || Lc == 0)
  {
    return;
  }
  const std::complex<double> one = 1.0;
  const int lld = static_cast<int>(grid->LeadingDim());
  zgemm_("N", "T", &Lr, &Lc, &k, &one, A.data(), &Lr, B.data(), &Lc, &one, C.data(), &lld);
}

void EnvironmentOperator::AddModalGrid(double omega,
                                       std::vector<std::complex<double>> &C) const
{
  // Σ_m f_m u_m(ω) u_m(ω)ᵀ, f_m the pole's coefficient, as AddModalPart adds by the shares.
  using Cx = std::complex<double>;
  const int k = static_cast<int>(modal_u.size()), Lr = static_cast<int>(grid_rows.size()),
            Lc = static_cast<int>(grid_cols.size());
  std::vector<Cx> A(static_cast<std::size_t>(Lr) * k), B(static_cast<std::size_t>(Lc) * k);
  const Cx iw = 1i * omega;
  for (int m = 0; m < k; m++)
  {
    const Cx f = model.modal.Pole(m, omega);
    const auto &[uK, uC, uM] = modal_u[m];
    auto u = [&](int g) { return uK[g] + iw * uC[g] - omega * omega * uM[g]; };
    for (int l = 0; l < Lr; l++)
    {
      A[l + static_cast<std::size_t>(m) * Lr] = f * u(grid_rows[l]);
    }
    for (int l = 0; l < Lc; l++)
    {
      B[l + static_cast<std::size_t>(m) * Lc] = u(grid_cols[l]);
    }
  }
  AddGridProduct(A, B, k, C);
}

void EnvironmentOperator::CompressedToGrid(const std::vector<std::complex<double>> &a,
                                           const std::vector<const Rows *> &recs,
                                           std::vector<std::complex<double>> &C) const
{
  // Each block combined on its process, then its entries, mapped onto the current
  // interface, to the processes holding the entries they add to (as ToGrid maps).
  C.assign(grid->LocalSize(), 0.0);
  blr->ToTarget(
      [&](long long b, std::vector<std::complex<double>> &D)
      {
        for (std::size_t k = 0; k < recs.size(); k++)
        {
          recs[k]->real ? recs[k]->Br.AddBlock(b, a[k], D)
                        : recs[k]->Bc.AddBlock(b, a[k], D);
        }
      },
      saved_to_current, [this](int g, int h) { return grid->Owner(g, h); },
      [this](int g, int h) { return grid->LocalIndex(g, h); }, C);
}

EnvironmentOperator::Rows
EnvironmentOperator::DistributeVectors(const std::complex<double> *tail) const
{
  // On root, g and h on the current interface (dual quantities transform as
  // x_cur = M^-T x), and c.
  std::vector<std::complex<double>> all_g, all_h, c;
  if (root)
  {
    const auto sz = model.PartSizes();
    const auto *gp = tail, *hp = gp + sz[1], *cp = hp + sz[2];
    auto dual = [&](const std::complex<double> *y)
    { return gamma_map.DualRows(std::vector<std::complex<double>>(y, y + nG), 1); };
    for (int e = 0; e < ne; e++)
    {
      const auto ge = dual(gp + static_cast<std::size_t>(e) * nG);
      all_g.insert(all_g.end(), ge.begin(), ge.end());
    }
    for (int j = 0; j < np; j++)
    {
      const auto hj = dual(hp + static_cast<std::size_t>(j) * nG);
      all_h.insert(all_h.end(), hj.begin(), hj.end());
    }
    c.assign(cp, cp + sz[3]);
  }

  // The rows of Γ of each process.
  Rows rows;
  auto scatter = [&](const std::vector<std::complex<double>> &all, int k)
  {
    const auto *x = all.data() + static_cast<std::size_t>(k) * nG;
    return iface.ScatterRows(comm,
                             root ? std::vector<std::complex<double>>(x, x + nG)
                                  : std::vector<std::complex<double>>(),
                             1);
  };
  for (int e = 0; e < ne; e++)
  {
    rows.g.push_back(scatter(all_g, e));
  }
  for (int j = 0; j < np; j++)
  {
    rows.h.push_back(scatter(all_h, j));
  }
  rows.c.resize(static_cast<std::size_t>(np) * ne);
  if (root)
  {
    rows.c = c;
  }
  Mpi::Broadcast(static_cast<int>(rows.c.size()), rows.c.data(), 0, comm);
  return rows;
}

std::vector<std::complex<double>> EnvironmentOperator::Coefficients(double omega) const
{
  auto a = BarycentricInterpolant::Coefficients(model.omega, model.weights, omega);
  // The modal terms: u_m(ω) u_m(ω)ᵀ f_m(ω) = Σ_pq s_p s_q f_m u_p u_qᵀ and the sources'
  // iω src f_m u_m(ω) = Σ_p iω s_p f_m src u_p, for s = (1, iω, -ω²) and f_m the pole's
  // coefficient (the sources' src in their pairings).
  const std::array<std::complex<double>, 3> s = {1.0, 1i * omega, -omega * omega};
  for (std::size_t m = 0; m < modal_u.size(); m++)
  {
    const std::complex<double> f = model.modal.Pole(m, omega);
    for (int t = 0; t < 6; t++)
    {
      const auto [p, q] = ModalPair(t);
      a.push_back(f * s[p] * s[q]);
    }
    for (int p = 0; p < 3; p++)
    {
      a.push_back(f * 1i * omega * s[p]);
    }
  }
  return a;
}

std::array<int, 2> EnvironmentOperator::ModalPair(int t)
{
  static constexpr std::array<std::array<int, 2>, 6> pairs = {
      {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}}};
  return pairs[t];
}

void EnvironmentOperator::AddModalRows(
    double omega, const std::function<std::complex<double>(std::size_t)> &coef,
    std::vector<std::complex<double>> &rows) const
{
  const std::complex<double> iw = 1i * omega;
  for (std::size_t m = 0; m < modal_u.size(); m++)
  {
    const std::complex<double> c = coef(m);
    const auto &[uK, uC, uM] = modal_u[m];
    for (std::size_t a = 0; a < rows.size(); a++)
    {
      const std::size_t i = iface.offset + a;
      rows[a] += c * (uK[i] + iw * uC[i] - omega * omega * uM[i]);
    }
  }
}

template <typename T>
std::vector<std::complex<double>>
EnvironmentOperator::ModalProduct(std::size_t k, const std::vector<T> &x) const
{
  const std::size_t m = (k - records.size()) / kModalTerms,
                    t = (k - records.size()) % kModalTerms;
  std::vector<std::complex<double>> y(nG, 0.0);
  if (t >= 6)
  {
    return y;
  }
  const auto [p, q] = ModalPair(static_cast<int>(t));
  const auto &up = modal_u[m][p], &uq = modal_u[m][q];
  std::complex<double> dp = 0.0, dq = 0.0;
  for (int i = 0; i < nG; i++)
  {
    dp += up[i] * x[i];
    dq += uq[i] * x[i];
  }
  for (int i = 0; i < nG; i++)
  {
    y[i] = up[i] * dq + ((p != q) ? uq[i] * dp : 0.0);
  }
  return y;
}

namespace
{

// The combination of a part of the records with their coefficients a at ω.
template <typename Records, typename Part>
std::vector<std::complex<double>> Combine(const std::vector<std::complex<double>> &a,
                                          const Records &records, Part part)
{
  std::vector<std::complex<double>> x(part(records[0]).size(), 0.0);
  for (std::size_t k = 0; k < records.size(); k++)
  {
    const auto &y = part(records[k]);
    for (std::size_t q = 0; q < x.size(); q++)
    {
      x[q] += a[k] * y[q];
    }
  }
  return x;
}

}  // namespace

void EnvironmentOperator::Prepare(double omega)
{
  if (omega == omega_cur)
  {
    return;
  }
  if (records.empty())
  {
    const int j = FindValue(model.omega, omega);
    cur = exact_records ? Distribute(exact_records(j), true) : ReadRecord(j, true);
    omega_fun = omega;
  }
  else
  {
    // The shares of the records, real or complex, combined with the modal part, on the
    // grid (or their blocks, combined on the grid with the modal part), then the imaginary
    // parts of the real records there.
    const auto a = Coefficients(omega);
    if (blr)
    {
      std::vector<const Rows *> recs;
      for (const auto &r : records)
      {
        recs.push_back(&r);
      }
      CompressedToGrid(a, recs, cur.S);
      AddModalGrid(omega, cur.S);
    }
    else
    {
      const auto range = TriangleShare(nG, comm);
      std::vector<std::complex<double>> S(static_cast<std::size_t>(range[1] - range[0]),
                                          0.0);
      for (std::size_t k = 0; k < records.size(); k++)
      {
        const auto &r = records[k];
        for (std::size_t q = 0; q < S.size(); q++)
        {
          S[q] += a[k] * (r.real ? std::complex<double>(r.Sr[q]) : r.S[q]);
        }
      }
      model.AddModalPart(omega, 1.0, S, comm);
      cur.S = ToGrid(S);
    }
    AddImaginaryParts(a, records, cur.S);
    cur.g.resize(ne);
    for (int e = 0; e < ne; e++)
    {
      cur.g[e] = Combine(a, records, [e](const Rows &r) -> const auto & { return r.g[e]; });
      AddModalRows(
          omega, [&, e](std::size_t m)
          { return model.modal.Pole(m, omega) * 1i * omega * model.modal.src[m * ne + e]; },
          cur.g[e]);
    }
  }
  omega_cur = omega;
}

void EnvironmentOperator::PrepareFunctionals(double omega)
{
  if (omega == omega_fun)
  {
    return;
  }
  if (records.empty())
  {
    omega_cur = std::numeric_limits<double>::quiet_NaN();
    Prepare(omega);
    return;
  }
  // The port values need only the functionals: S_E, of |Γ|² entries, is not formed.
  const auto a = Coefficients(omega);
  cur.c = Combine(a, records, [](const Rows &r) -> const auto & { return r.c; });
  cur.h.resize(np);
  for (int j = 0; j < np; j++)
  {
    cur.h[j] = Combine(a, records, [j](const Rows &r) -> const auto & { return r.h[j]; });
    AddModalRows(
        omega, [&, j](std::size_t m)
        { return model.modal.Pole(m, omega) * model.modal.port[m * np + j]; }, cur.h[j]);
  }
  // The pairings' modal part, Σ_m (φᵀ d_j)(φᵀ b_e) / ((iω - λ_m) n_m).
  for (std::size_t m = 0; m < modal_u.size(); m++)
  {
    const std::complex<double> f = model.modal.Pole(m, omega);
    for (int e = 0; e < ne; e++)
    {
      for (int j = 0; j < np; j++)
      {
        cur.c[static_cast<std::size_t>(e) * np + j] -=
            f * 1i * omega * model.modal.src[m * ne + e] * model.modal.port[m * np + j];
      }
    }
  }
  omega_fun = omega;
}

std::vector<std::complex<double>>
EnvironmentOperator::LocalInterfaceValues(const ComplexVector &x) const
{
  const double *xr = x.Real().HostRead(), *xi = x.Imag().HostRead();
  std::vector<std::complex<double>> v(gamma_local.size());
  for (std::size_t a = 0; a < gamma_local.size(); a++)
  {
    v[a] = {xr[gamma_local[a]], xi[gamma_local[a]]};
  }
  return v;
}

std::vector<double> EnvironmentOperator::LocalInterfaceValues(const Vector &x) const
{
  const double *px = x.HostRead();
  std::vector<double> v(gamma_local.size());
  for (std::size_t a = 0; a < gamma_local.size(); a++)
  {
    v[a] = px[gamma_local[a]];
  }
  return v;
}

std::vector<std::complex<double>>
EnvironmentOperator::AllInterfaceValues(const ComplexVector &x) const
{
  const auto type = mpi::DataType<std::complex<double>>();
  const auto x_loc = LocalInterfaceValues(x);
  std::vector<std::complex<double>> xG(nG);
  MPI_Allgatherv(x_loc.data(), static_cast<int>(x_loc.size()), type, xG.data(),
                 iface.counts.data(), iface.offsets.data(), type, comm);
  return xG;
}

std::vector<double> EnvironmentOperator::AllInterfaceValues(const Vector &x) const
{
  const double *px = x.HostRead();
  std::vector<double> x_loc(gamma_local.size()), xG(nG);
  for (std::size_t a = 0; a < gamma_local.size(); a++)
  {
    x_loc[a] = px[gamma_local[a]];
  }
  MPI_Allgatherv(x_loc.data(), static_cast<int>(x_loc.size()), MPI_DOUBLE, xG.data(),
                 iface.counts.data(), iface.offsets.data(), MPI_DOUBLE, comm);
  return xG;
}

std::vector<std::complex<double>>
EnvironmentOperator::Product(const std::vector<std::complex<double>> &S,
                             const std::vector<std::complex<double>> &x) const
{
  // The products of the local parts, summed over the grid.
  std::vector<std::complex<double>> y(nG, 0.0);
  const std::size_t lld = grid->LeadingDim();
  for (std::size_t jl = 0; jl < grid_cols.size(); jl++)
  {
    const auto xj = x[grid_cols[jl]];
    const auto *col = S.data() + lld * jl;
    for (std::size_t il = 0; il < grid_rows.size(); il++)
    {
      y[grid_rows[il]] += col[il] * xj;
    }
  }
  Mpi::GlobalSum(nG, y.data(), comm);
  return y;
}

template <typename T, typename V, typename Entry>
std::vector<T> EnvironmentOperator::ShareProduct(const std::vector<V> &S,
                                                 const std::vector<T> &x, Entry entry,
                                                 const Rows *imag, T coef) const
{
  // The products with the entries of the share and their transposes.
  return SavedProduct(
      x,
      [&](const std::vector<T> &xs, std::vector<T> &ys)
      {
        if (S.empty())
        {
          return;
        }
        auto [a, b] = TriangleEntry(nG, TriangleShare(nG, comm)[0]);
        for (const auto &s : S)
        {
          const T v = entry(s);
          ys[a] += v * xs[b];
          if (a != b)
          {
            ys[b] += v * xs[a];
          }
          if (++a == nG)
          {
            a = ++b;
          }
        }
      },
      imag, coef);
}

template <typename T, typename Local>
std::vector<T> EnvironmentOperator::SavedProduct(const std::vector<T> &x, Local local,
                                                 const Rows *imag, T coef) const
{
  // S_cur = C S C^T with C = M^-T (saved_to_current): x in the saved basis, the products
  // of the processes, summed, and back on Γ.
  std::vector<T> xs(nG, T(0.0)), ys(nG, T(0.0)), y(nG, T(0.0));
  for (int a = 0; a < nG; a++)
  {
    for (const auto &[g, c] : saved_to_current[a])
    {
      xs[a] += c * x[g];
    }
  }
  local(xs, ys);
  if (imag && root)
  {
    // ys += coef U diag(lambda) U^T xs.
    for (std::size_t c = 0; c < imag->lambda.size(); c++)
    {
      const double *u = imag->U.data() + c * nG;
      T ux = T(0.0);
      for (int i = 0; i < nG; i++)
      {
        ux += u[i] * xs[i];
      }
      ux *= coef * imag->lambda[c];
      for (int i = 0; i < nG; i++)
      {
        ys[i] += ux * u[i];
      }
    }
  }
  Mpi::GlobalSum(nG, ys.data(), comm);
  for (int a = 0; a < nG; a++)
  {
    for (const auto &[g, c] : saved_to_current[a])
    {
      y[g] += c * ys[a];
    }
  }
  return y;
}

void EnvironmentOperator::AddMult(double omega, const ComplexVector &x, ComplexVector &y)
{
  Prepare(omega);
  AddInterfaceValues(Product(cur.S, AllInterfaceValues(x)), y);
}

void EnvironmentOperator::RecordAddMult(std::size_t k, const ComplexVector &x,
                                        ComplexVector &y) const
{
  if (k >= records.size())
  {
    AddInterfaceValues(ModalProduct(k, AllInterfaceValues(x)), y);
    return;
  }
  const auto &r = records[k];
  using C = std::complex<double>;
  if (r.compressed)
  {
    auto product = [](const auto &B)
    { return [&B](const std::vector<C> &xs, std::vector<C> &ys) { B.AddMult(xs, ys); }; };
    AddInterfaceValues(r.real
                           ? SavedProduct(AllInterfaceValues(x), product(r.Br), &r, C(1i))
                           : SavedProduct(AllInterfaceValues(x), product(r.Bc)),
                       y);
    return;
  }
  AddInterfaceValues(
      r.real ? ShareProduct(
                   r.Sr, AllInterfaceValues(x), [](double s) { return C(s); }, &r, C(1i))
             : ShareProduct(r.S, AllInterfaceValues(x), [](C s) { return s; }),
      y);
}

void EnvironmentOperator::AddInterfaceValues(const std::vector<std::complex<double>> &yG,
                                             ComplexVector &y) const
{
  const int off = iface.offset;
  double *yr = y.Real().HostReadWrite(), *yi = y.Imag().HostReadWrite();
  for (std::size_t a = 0; a < gamma_local.size(); a++)
  {
    yr[gamma_local[a]] += yG[off + a].real();
    yi[gamma_local[a]] += yG[off + a].imag();
  }
}

void EnvironmentOperator::AddSchurBlocks(double omega, std::vector<std::complex<double>> &C)
{
  Prepare(omega);
  MFEM_VERIFY(C.size() == cur.S.size(), "Wrong size of a matrix on the grid of S_E!");
  for (std::size_t q = 0; q < C.size(); q++)
  {
    C[q] += cur.S[q];
  }
}

bool EnvironmentOperator::AddExcitation(int excitation_idx, double omega,
                                        ComplexVector &RHS)
{
  const auto it = ex_col.find(excitation_idx);
  if (it == ex_col.end())
  {
    return false;
  }
  Prepare(omega);
  const auto &g = cur.g[it->second];
  double *br = RHS.Real().HostReadWrite(), *bi = RHS.Imag().HostReadWrite();
  for (std::size_t a = 0; a < gamma_local.size(); a++)
  {
    br[gamma_local[a]] += g[a].real();
    bi[gamma_local[a]] += g[a].imag();
  }
  return true;
}

void EnvironmentOperator::RecordAddMultPart(std::size_t k, bool imag, const Vector &x,
                                            Vector &y) const
{
  std::vector<double> yG;
  if (k >= records.size())
  {
    for (const auto &v : ModalProduct(k, AllInterfaceValues(x)))
    {
      yG.push_back(imag ? v.imag() : v.real());
    }
  }
  else
  {
    // For a real record, its real part alone, or its imaginary part alone.
    const auto &r = records[k];
    if (r.compressed)
    {
      using C = std::complex<double>;
      if (r.real)
      {
        yG = imag
                 ? SavedProduct(
                       AllInterfaceValues(x), [](const auto &, auto &) {}, &r, 1.0)
                 : SavedProduct(AllInterfaceValues(x),
                                [&r](const std::vector<double> &xs, std::vector<double> &ys)
                                { r.Br.AddMult(xs, ys); });
      }
      else
      {
        const auto xr = AllInterfaceValues(x);
        const auto yc = SavedProduct(std::vector<C>(xr.begin(), xr.end()),
                                     [&r](const std::vector<C> &xs, std::vector<C> &ys)
                                     { r.Bc.AddMult(xs, ys); });
        for (const auto &v : yc)
        {
          yG.push_back(imag ? v.imag() : v.real());
        }
      }
    }
    else if (r.real)
    {
      yG = imag ? ShareProduct(
                      std::vector<double>{}, AllInterfaceValues(x),
                      [](double s) { return s; }, &r, 1.0)
                : ShareProduct(r.Sr, AllInterfaceValues(x), [](double s) { return s; });
    }
    else
    {
      yG = ShareProduct(r.S, AllInterfaceValues(x), [imag](std::complex<double> s)
                        { return imag ? s.imag() : s.real(); });
    }
  }
  const int off = iface.offset;
  double *py = y.HostReadWrite();
  for (std::size_t a = 0; a < gamma_local.size(); a++)
  {
    py[gamma_local[a]] += yG[off + a];
  }
}

std::vector<std::complex<double>>
EnvironmentOperator::RecordExcitationPairings(int excitation_idx, const Vector &v) const
{
  const auto it = ex_col.find(excitation_idx);
  if (it == ex_col.end())
  {
    return {};
  }
  const double *pv = v.HostRead();
  std::vector<std::complex<double>> p(NumRecords(), 0.0);
  for (std::size_t k = 0; k < records.size(); k++)
  {
    const auto &g = records[k].g[it->second];
    for (std::size_t a = 0; a < gamma_local.size(); a++)
    {
      p[k] += pv[gamma_local[a]] * g[a];
    }
  }
  // The modal terms of the sources, src u_p of each mode (none for the products).
  for (std::size_t m = 0; m < modal_u.size(); m++)
  {
    const std::complex<double> src = model.modal.src[m * ne + it->second];
    for (int q = 0; q < 3; q++)
    {
      auto &pk = p[records.size() + kModalTerms * m + 6 + q];
      for (std::size_t a = 0; a < gamma_local.size(); a++)
      {
        pk += pv[gamma_local[a]] * modal_u[m][q][iface.offset + a] * src;
      }
    }
  }
  Mpi::GlobalSum(static_cast<int>(p.size()), p.data(), comm);
  return p;
}

void EnvironmentOperator::PortValues(int excitation_idx, double omega,
                                     const ComplexVector &E,
                                     std::map<int, std::complex<double>> &V,
                                     std::map<int, std::complex<double>> &S)
{
  PortValues(excitation_idx, omega, LocalInterfaceValues(E), V, S);
}

void EnvironmentOperator::PortValues(int excitation_idx, double omega,
                                     const std::vector<std::complex<double>> &e_gamma,
                                     std::map<int, std::complex<double>> &V,
                                     std::map<int, std::complex<double>> &S)
{
  V.clear();
  S.clear();
  if (np == 0)
  {
    return;
  }
  PrepareFunctionals(omega);
  // V_j = c_jk + h_j^T u_Γ, from the rows of Γ of each process.
  MFEM_VERIFY(e_gamma.size() == gamma_local.size(),
              "The values on the interface do not match its DOFs on this process!");
  std::vector<std::complex<double>> values(np, 0.0);
  for (int j = 0; j < np; j++)
  {
    for (std::size_t a = 0; a < e_gamma.size(); a++)
    {
      values[j] += cur.h[j][a] * e_gamma[a];
    }
  }
  Mpi::GlobalSum(np, values.data(), comm);
  const auto it = ex_col.find(excitation_idx);
  for (int j = 0; j < np; j++)
  {
    if (it != ex_col.end())
    {
      values[j] += cur.c[static_cast<std::size_t>(it->second) * np + j];
    }
    const int p = env_ports[j];
    ((p > 0) ? V[p] : S[-p]) = values[j];
  }
}

}  // namespace palace
