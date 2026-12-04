// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "gmg.hpp"

#include <chrono>
#include <cmath>
#include <complex>
#include <Eigen/Dense>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "fem/fespace.hpp"
#include "linalg/chebyshev.hpp"
#include "linalg/distrelaxation.hpp"
#include "linalg/rap.hpp"
#include "utils/communication.hpp"
#include "utils/enum_string.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

namespace palace
{

template <OperatorType OperType>
GeometricMultigridSolver<OperType>::GeometricMultigridSolver(
    MPI_Comm comm, std::unique_ptr<Solver<OperType>> &&coarse_solver,
    const std::vector<const Operator *> &P, const std::vector<const Operator *> *G,
    int cycle_it, int smooth_it, int cheby_order, double cheby_sf_max, double cheby_sf_min,
    bool cheby_4th_kind, int cheby_max_order, int cheby_order_aux,
    MultigridAuxiliaryResidual aux_residual)
  : Solver<OperType>(), pc_it(cycle_it), P(P.begin(), P.end()), A(P.size() + 1),
    dbc_tdof_lists(P.size()), B(P.size() + 1), X(P.size() + 1), Y(P.size() + 1),
    R(P.size() + 1), use_timer(false), coarse_timer(false), patches(P.size() + 1),
    perf(P.size() + 1), role(perf::CurrentRole()), coarse_tally(-1)
{
  // Configure levels of geometric coarsening. Multigrid vectors will be configured at first
  // call to Mult. The multigrid operator size is set based on the finest space dimension.
  const auto n_levels = P.size() + 1;
  MFEM_VERIFY(n_levels > 0,
              "Empty finite element space hierarchy during multigrid solver setup!");
  MFEM_VERIFY(!G || G->size() == n_levels,
              "Invalid input for distributive relaxation smoother auxiliary space transfer "
              "operators (mismatch in number of levels)!");

  // Use the supplied level 0 (coarse) solver.
  B[0] = std::move(coarse_solver);

  // Configure level smoothers. Use distributive relaxation smoothing if an auxiliary
  // finite element space was provided.
  for (std::size_t l = 1; l < n_levels; l++)
  {
    if (G)
    {
      const int cheby_smooth_it = 1;
      B[l] = std::make_unique<DistRelaxationSmoother<OperType>>(
          comm, *(*G)[l], smooth_it, cheby_smooth_it, cheby_order, cheby_sf_max,
          cheby_sf_min, cheby_4th_kind, cheby_max_order, cheby_order_aux, aux_residual);
    }
    else
    {
      const int cheby_smooth_it = smooth_it;
      if (cheby_4th_kind)
      {
        B[l] = std::make_unique<ChebyshevSmoother<OperType>>(
            comm, cheby_smooth_it, cheby_order, cheby_sf_max, cheby_max_order);
      }
      else
      {
        B[l] = std::make_unique<ChebyshevSmoother1stKind<OperType>>(
            comm, cheby_smooth_it, cheby_order, cheby_sf_max, cheby_sf_min);
      }
    }
  }
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::EnableTimer()
{
  use_timer = true;
  if (auto *wrapper = dynamic_cast<MfemWrapperSolver<OperType> *>(B[0].get()))
  {
    wrapper->EnableTimer(true, Timer::KSP_COARSE_SOLVE);
    coarse_timer = true;
  }
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::SetOperator(const OperType &op, bool reuse_coarse)
{
  using ParOperType = std::conditional_t<std::is_same_v<OperType, ComplexOperator>,
                                         ComplexParOperator, ParOperator>;

  const auto *mg_op = dynamic_cast<const BaseMultigridOperator<OperType> *>(&op);
  MFEM_VERIFY(mg_op, "GeometricMultigridSolver requires a MultigridOperator or "
                     "ComplexMultigridOperator argument provided to SetOperator!");

  const auto n_levels = A.size();
  MFEM_VERIFY(
      mg_op->GetNumLevels() == n_levels &&
          (!mg_op->HasAuxiliaryOperators() || mg_op->GetNumAuxiliaryLevels() == n_levels),
      "Invalid number of levels for operators in multigrid solver setup!");
  for (std::size_t l = 0; l < n_levels; l++)
  {
    A[l] = &mg_op->GetOperatorAtLevel(l);
    MFEM_VERIFY(
        A[l]->Width() == A[l]->Height() &&
            (n_levels == 1 ||
             (A[l]->Height() == ((l < n_levels - 1) ? P[l]->Width() : P[l - 1]->Height()))),
        "Invalid operator sizes for GeometricMultigridSolver!");

    const auto *PtAP_l = dynamic_cast<const ParOperType *>(&mg_op->GetOperatorAtLevel(l));
    MFEM_VERIFY(
        PtAP_l,
        "GeometricMultigridSolver requires ParOperator or ComplexParOperator operators!");
    if (l < n_levels - 1)
    {
      dbc_tdof_lists[l] = PtAP_l->GetEssentialTrueDofs();
    }

    auto *dist_smoother = dynamic_cast<DistRelaxationSmoother<OperType> *>(B[l].get());
    if (dist_smoother)
    {
      MFEM_VERIFY(mg_op->HasAuxiliaryOperators(),
                  "Distributive relaxation smoother relies on both primary space and "
                  "auxiliary space operators for multigrid smoothing!");
      dist_smoother->SetOperators(mg_op->GetOperatorAtLevel(l),
                                  mg_op->GetAuxiliaryOperatorAtLevel(l));
    }
    else if (l > 0 || !reuse_coarse || !coarse_ready)
    {
      B[l]->SetOperator(mg_op->GetOperatorAtLevel(l));
      coarse_ready = coarse_ready || (l == 0);
    }

    X[l].SetSize(A[l]->Height());
    Y[l].SetSize(A[l]->Height());
    R[l].SetSize(A[l]->Height());
    X[l].UseDevice(true);
    Y[l].UseDevice(true);
    R[l].UseDevice(true);
  }

  SetSliverPatchOperators();
  CheckSmootherOrders();

  // Resolved Chebyshev smoother parameters per level (level 0 is the coarse solver).
  auto Cheby = [](const Solver<OperType> *B) -> nlohmann::json
  {
    if (const auto *c = dynamic_cast<const ChebyshevSmoother<OperType> *>(B))
    {
      return {{"Order", c->GetOrder()},
              {"LambdaMax", c->GetMaxEigenvalue()},
              {"SinglePrecisionDirections", c->UsesSinglePrecision()}};
    }
    if (const auto *c = dynamic_cast<const ChebyshevSmoother1stKind<OperType> *>(B))
    {
      return {{"Order", c->GetOrder()},
              {"LambdaMax", c->GetMaxEigenvalue()},
              {"SinglePrecisionDirections", c->UsesSinglePrecision()}};
    }
    return nullptr;
  };
  auto levels = nlohmann::json::array();
  for (std::size_t l = 1; l < n_levels; l++)
  {
    if (const auto *d = dynamic_cast<const DistRelaxationSmoother<OperType> *>(B[l].get()))
    {
      nlohmann::json level = {{"Primary", Cheby(d->GetSmoother())},
                              {"Auxiliary", Cheby(d->GetAuxiliarySmoother())},
                              {"Residual", ToString(d->GetAuxiliaryResidual())}};
      if (d->GetGradientError() >= 0.0)
      {
        level["GradientError"] = d->GetGradientError();
      }
      if (d->GetAuxiliaryGradientError() >= 0.0)
      {
        level["AuxiliaryGradientError"] = d->GetAuxiliaryGradientError();
      }
      if (d->GetExactAuxiliaryInput())
      {
        level["ExactAuxiliaryInput"] = true;
      }
      levels.push_back(std::move(level));
    }
    else
    {
      levels.push_back(Cheby(B[l].get()));
    }
  }
  if (!levels.empty())
  {
    perf::SetInfo(perf::LinearSolverPath(role, "Chebyshev"), levels);
  }

  this->height = op.Height();
  this->width = op.Width();
}

template <OperatorType OperType>
double GeometricMultigridSolver<OperType>::ProbeResidual(int &its, double tol) const
{
  // Relative residual of GMRES for the preconditioned operator M A of the finest level,
  // from a random unit start vector (seeded by process, so the same for each probe), after
  // its iterations or as soon as it is below tol (its is then set to the iterations done).
  // The Krylov basis is orthogonalized by classical Gram-Schmidt, applied twice.
  using ParOperType = std::conditional_t<std::is_same_v<OperType, ComplexOperator>,
                                         ComplexParOperator, ParOperator>;
  const auto &op = *A.back();
  MPI_Comm comm = static_cast<const ParOperType &>(op).GetComm();
  const int n = op.Height();
  std::vector<VecType> V(its + 1);
  VecType t(n);
  t.UseDevice(true);
  V[0].SetSize(n);
  V[0].UseDevice(true);
  linalg::SetRandom(comm, V[0]);
  linalg::Normalize(comm, V[0]);
  Eigen::MatrixXcd H = Eigen::MatrixXcd::Zero(its + 1, its);
  double res = 1.0;
  int k = 0;
  while (k < its && res > tol)
  {
    auto &w = V[k + 1];
    w.SetSize(n);
    w.UseDevice(true);
    op.Mult(V[k], t);
    Mult(t, w);
    for (int pass = 0; pass < 2; pass++)
    {
      for (int i = 0; i <= k; i++)
      {
        const auto h = linalg::Dot(comm, w, V[i]);
        H(i, k) += h;
        linalg::AXPY(-h, V[i], w);
      }
    }
    const double norm = linalg::Norml2(comm, w);
    H(k + 1, k) = norm;
    k++;

    // Residual of the least squares problem min ‖e₁ - H y‖ (the Hessenberg matrix is at
    // most probe_max_its wide).
    const Eigen::MatrixXcd Hk = H.topLeftCorner(k + 1, k);
    Eigen::VectorXcd e1 = Eigen::VectorXcd::Zero(k + 1);
    e1(0) = 1.0;
    res = (e1 - Hk * Hk.colPivHouseholderQr().solve(e1)).norm();
    if (!(norm > 0.0))
    {
      break;
    }
    w *= 1.0 / norm;
  }
  its = k;
  return res;
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::CheckSmootherOrders()
{
  // The smoothers whose order was raised at setup, through the distributive relaxation
  // smoother when there is one (whose auxiliary space smoother follows).
  std::vector<std::size_t> raised;
  std::vector<int> orders(A.size(), 0);
  for (std::size_t l = 1; l < A.size(); l++)
  {
    const Solver<OperType> *smoother = B[l].get();
    if (const auto *d = dynamic_cast<const DistRelaxationSmoother<OperType> *>(smoother))
    {
      smoother = d->GetSmoother();
    }
    if (const auto *c = dynamic_cast<const ChebyshevSmoother<OperType> *>(smoother))
    {
      orders[l] = c->GetOrder();
      if (c->GetOrder() > c->GetBaseOrder())
      {
        raised.push_back(l);
      }
    }
  }
  if (raised.empty())
  {
    return;
  }
  auto SetOrders = [&](bool base)
  {
    for (auto l : raised)
    {
      if (auto *d = dynamic_cast<DistRelaxationSmoother<OperType> *>(B[l].get()))
      {
        const auto &c = static_cast<const ChebyshevSmoother<OperType> &>(*d->GetSmoother());
        d->SetSmootherOrder(base ? c.GetBaseOrder() : orders[l]);
      }
      else
      {
        auto &c = static_cast<ChebyshevSmoother<OperType> &>(*B[l]);
        c.SetOrder(base ? c.GetBaseOrder() : orders[l]);
      }
    }
  };

  if (orders == probe_orders)
  {
    if (!probe_keep)
    {
      SetOrders(true);
    }
    return;
  }

  // The probe norms are global, so all processes take the same decision.
  int its = probe_max_its;
  const double res_raised = ProbeResidual(its, probe_tol);
  SetOrders(true);
  const double res_base = ProbeResidual(its, 0.0);
  const bool keep = !(res_base < std::pow(res_raised, probe_max_ratio));
  if (keep)
  {
    SetOrders(false);
  }
  probe_orders = orders;
  probe_keep = keep;
  using ParOperType = std::conditional_t<std::is_same_v<OperType, ComplexOperator>,
                                         ComplexParOperator, ParOperator>;
  MPI_Comm comm = static_cast<const ParOperType *>(A.back())->GetComm();
  if (print_probe)
  {
    Mpi::Print(
        comm,
        " Raised Chebyshev smoothing order {}: GMRES probe residual {:.3e} after {:d} "
        "iterations, {:.3e} with the base order\n",
        keep ? "kept" : "not used", res_raised, its, res_base);
    print_probe = false;
  }
  perf::SetInfo(perf::LinearSolverPath(role, "ChebyshevOrderProbe"),
                {{"Iterations", its},
                 {"RaisedResidual", res_raised},
                 {"BaseResidual", res_base},
                 {"Raised", keep}});
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::SetSliverPatches(double min_angle, int layers,
                                                          int max_size)
{
  MFEM_VERIFY(min_angle >= 0.0 && layers <= 1 && max_size > 0,
              "Invalid sliver patch parameters for GeometricMultigridSolver!");
  sliver_angle = min_angle;
  sliver_layers = layers;
  sliver_max_size = max_size;
  sliver_mesh = nullptr;
  for (auto &patch : patches)
  {
    patch.reset();
  }
  patches_checked.clear();
  patch_spaces.clear();
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::SetSliverPatchOperators()
{
  using ParOperType = std::conditional_t<std::is_same_v<OperType, ComplexOperator>,
                                         ComplexParOperator, ParOperator>;
  if (sliver_angle <= 0.0 || A.size() < 2)
  {
    return;
  }
  const auto t0 = std::chrono::steady_clock::now();
  auto Space = [this](std::size_t l) -> const FiniteElementSpace &
  { return static_cast<const ParOperType *>(A[l])->TrialFiniteElementSpace(); };
  MPI_Comm comm = Space(A.size() - 1).GetComm();
  patch_spaces.resize(A.size(), nullptr);
  patches_checked.resize(A.size(), false);
  bool print = false;
  for (std::size_t l = 1; l < A.size(); l++)
  {
    const auto &fespace = Space(l);
    if (patch_spaces[l] != &fespace)
    {
      // Find the slivers of the mesh once (the levels of a p-multigrid hierarchy share it).
      const auto &mesh = fespace.GetParMesh();
      if (&mesh != sliver_mesh)
      {
        SliverStatistics stats;
        slivers = FindSliverElements(mesh, sliver_angle, &stats);
        sliver_mesh = &mesh;
        sliver_count = stats.num_slivers;
        if (sliver_count > 0)
        {
          Mpi::Print(comm,
                     " Sliver patch solves: {:d} tetrahedra with a minimum dihedral angle "
                     "below {:g} degrees (smallest {:.3g})\n",
                     sliver_count, sliver_angle, stats.min_angle);
          if (!SliverPatchesSupported())
          {
            Mpi::Warning(comm, "Sliver patch solves are disabled with device and OpenMP "
                               "backends!\n");
          }
          print = true;
        }
      }
      patches[l].reset();
      patches_checked[l] = false;
      patch_layers.resize(A.size(), 0);
      patch_work.resize(A.size(), 0.0);
      if (sliver_count > 0)
      {
        auto MakePatches = [&](int layers)
        {
          patch_layers[l] = layers;
          return std::make_unique<SliverPatchSolver<OperType>>(
              fespace, slivers, layers,
              static_cast<const ParOperType *>(A[l])->GetEssentialTrueDofs(),
              sliver_max_size, std::is_same_v<OperType, ComplexOperator>);
        };
        // The dense work of an application, Σₚ nₚ² on the process of the patches, relative
        // to the smoothing work of the level on that process, its true dofs times the order
        // of the Chebyshev smoother: when the vertex-star patches are expensive (large
        // merged clusters of slivers), the level keeps no patch solves.
        const Solver<OperType> *smoother = B[l].get();
        if (const auto *d =
                dynamic_cast<const DistRelaxationSmoother<OperType> *>(smoother))
        {
          smoother = d->GetSmoother();
        }
        int order = 1;
        if (const auto *c = dynamic_cast<const ChebyshevSmoother<OperType> *>(smoother))
        {
          order = c->GetOrder();
        }
        else if (const auto *c =
                     dynamic_cast<const ChebyshevSmoother1stKind<OperType> *>(smoother))
        {
          order = c->GetOrder();
        }
        patches[l] = MakePatches((sliver_layers < 0) ? 1 : sliver_layers);
        patch_work[l] =
            patches[l]->PatchWork() / (std::max(fespace.GetTrueVSize(), 1) * double(order));
        Mpi::GlobalMax(1, &patch_work[l], comm);
        if (sliver_layers < 0 && patch_work[l] > max_patch_work_ratio)
        {
          patches[l].reset();
          patch_layers[l] = -1;
        }
      }
      patch_spaces[l] = &fespace;
    }
    if (patches[l] && patch_spaces[l] == &fespace && !patches_checked[l])
    {
      // Slivers are rare: patches covering a large fraction of a large level are not
      // slivers (for example, with too large a threshold for the mesh), and many large
      // patches are expensive and can be unstable for indefinite operators.
      long long data[2] = {patches[l]->NumTrueDofs(), 0};
      Mpi::GlobalSum(1, data, comm);
      data[1] = fespace.GlobalTrueVSize();
      patches_checked[l] = true;
      if (data[0] > max_patch_fraction * data[1] && data[0] > max_patch_dofs_small)
      {
        Mpi::Warning(
            comm,
            "Sliver patch solves disabled on multigrid level {:d}: the patches of the "
            "tetrahedra with a minimum dihedral angle below {:g} degrees cover {:.2f}% "
            "of the true dofs (more than {:g}%)!\n",
            l, sliver_angle, 100.0 * data[0] / data[1], 100.0 * max_patch_fraction);
        patches[l].reset();
      }
    }
    if (patches[l])
    {
      patches[l]->SetOperator(*A[l]);
    }
  }
  if (print)
  {
    // Summary of the first setup for the slivers of a mesh (global).
    double setup =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    Mpi::GlobalMax(1, &setup, comm);
    auto info = nlohmann::json::array();
    for (std::size_t l = 1; l < A.size(); l++)
    {
      if (!patches[l] && patch_layers[l] < 0)
      {
        Mpi::Print(comm,
                   "  Level {:d} (p = {:d}): no patch solves (patch work ratio {:.3g}, "
                   "more than {:g})\n",
                   l, Space(l).GetMaxElementOrder(), patch_work[l], max_patch_work_ratio);
        info.push_back({{"Level", l}, {"Patches", 0}, {"WorkRatio", patch_work[l]}});
        continue;
      }
      long long data[7] = {0, 0, 0, 0, 0, 0, 0};
      int max_size = 0;
      if (patches[l])
      {
        data[0] = patches[l]->NumPatches();
        data[1] = patches[l]->NumTrueDofs();
        data[2] = patches[l]->NumSlivers();
        data[3] = patches[l]->NumRemoteTrueDofs();
        data[4] = (patches[l]->NumPatches() > 0 && !patches[l]->IsActive());
        data[5] = patches[l]->NumExcludedLDofs()[0];
        data[6] = patches[l]->NumExcludedLDofs()[1];
        max_size = patches[l]->MaxPatchSize();
      }
      Mpi::GlobalSum(7, data, comm);
      Mpi::GlobalMax(1, &max_size, comm);
      Mpi::Print(comm,
                 "  Level {:d} (p = {:d}): {:d} patches with {:d} true dofs (largest {:d}, "
                 "{:d} on other processes) for {:d} slivers{}\n",
                 l, Space(l).GetMaxElementOrder(), data[0], data[1], max_size, data[3],
                 data[2],
                 data[4] ? fmt::format(", inactive on {:d} processes", data[4]) : "");
      if (patches[l])
      {
        Mpi::Print(comm, "   Patch layers: {:d} (patch work ratio {:.3g})\n",
                   patch_layers[l], patch_work[l]);
      }
      if (data[5] > 0 || data[6] > 0)
      {
        Mpi::Print(comm, "   L-dofs left out: {:d} constrained, {:d} essential\n", data[5],
                   data[6]);
      }
      info.push_back({{"Level", l},
                      {"Patches", data[0]},
                      {"TrueDofs", data[1]},
                      {"MaxSize", max_size},
                      {"Slivers", data[2]},
                      {"RemoteTrueDofs", data[3]},
                      {"Inactive", data[4]},
                      {"Layers", patch_layers[l]},
                      {"WorkRatio", patch_work[l]}});
    }
    Mpi::Print(comm, "  Patch setup time: {:.3f} s (max)\n", setup);
    perf::SetInfo(perf::LinearSolverPath(role, "SliverPatches"), info);
  }
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::SetPerfTallies(const std::string &prefix,
                                                        Timer::Index parent)
{
  // The coarse solve of the timed multigrid is charged to its own exclusive row.
  perf[0].pre = perf::RegisterTally(prefix + "/MG/Coarse",
                                    (use_timer && parent == Timer::KSP_PRECONDITIONER)
                                        ? Timer::KSP_COARSE_SOLVE
                                        : parent);
  for (std::size_t l = 1; l < B.size(); l++)
  {
    const auto lp = fmt::format("{}/MG/L{}/", prefix, l);
    perf[l].pre = perf::RegisterTally(lp + "PreSmooth", parent);
    perf[l].post = perf::RegisterTally(lp + "PostSmooth", parent);
    perf[l].res = perf::RegisterTally(lp + "Residual", parent);
    perf[l].restr = perf::RegisterTally(lp + "Restriction", parent);
    perf[l].prol = perf::RegisterTally(lp + "Prolongation", parent);
    perf[l].patch = perf::RegisterTally(lp + "SliverPatch", parent);
    B[l]->SetPerfTallies(lp + "Smoother", parent);
  }
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::Mult(const VecType &x, VecType &y) const
{
  // Initialize.
  const auto n_levels = A.size();
  MFEM_ASSERT(!this->initial_guess,
              "Geometric multigrid solver does not use initial guess!");
  MFEM_ASSERT(n_levels > 1 || pc_it == 1,
              "Single-level geometric multigrid will not work with multiple iterations!");

  // Apply V-cycle. The initial guess for y is zero'd at the first pre-smooth iteration.
  X.back() = x;
  for (int it = 0; it < pc_it; it++)
  {
    VCycle(n_levels - 1, (it > 0));
  }
  y = Y.back();
}

namespace
{

inline void RealMult(const Operator &op, const Vector &x, Vector &y)
{
  op.Mult(x, y);
}

inline void RealMult(const Operator &op, const ComplexVector &x, ComplexVector &y)
{
  op.Mult(x.Real(), y.Real());
  op.Mult(x.Imag(), y.Imag());
}

inline void RealMultTranspose(const Operator &op, const Vector &x, Vector &y)
{
  op.MultTranspose(x, y);
}

inline void RealMultTranspose(const Operator &op, const ComplexVector &x, ComplexVector &y)
{
  op.MultTranspose(x.Real(), y.Real());
  op.MultTranspose(x.Imag(), y.Imag());
}

}  // namespace

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::VCycle(int l, bool initial_guess) const
{
  // Pre-smooth, with zero initial guess (Y = 0 set inside). This is the coarse solve at
  // level 0. Important to note that the smoothers must respect the initial guess flag
  // correctly (given X, Y, compute Y <- Y + B (X - A Y)) .
  B[l]->SetInitialGuess(initial_guess);
  const auto &t = perf[l];
  if (l == 0)
  {
    BlockTimer bt(Timer::KSP_COARSE_SOLVE, use_timer && !coarse_timer);
    perf::ScopedTally st(t.pre);
    perf::ScopedTally st_coarse(coarse_tally);
    B[l]->Mult(X[l], Y[l]);
    return;
  }
  {
    perf::ScopedTally st(t.pre);
    B[l]->Mult2(X[l], Y[l], R[l]);
  }

  // Compute residual.
  {
    perf::ScopedTally st(t.res);
    A[l]->Mult(Y[l], R[l]);
    linalg::AXPBY(1.0, X[l], -1.0, R[l]);
  }

  // Exact sliver patch solves, before the coarse-grid correction (complex operators, with
  // the residual updated) or for the same residual (real operators, for symmetry).
  if (patches[l] && patches[l]->IsActive())
  {
    perf::ScopedTally st(t.patch);
    if constexpr (std::is_same_v<OperType, ComplexOperator>)
    {
      patches[l]->AddMultUpdate(R[l], Y[l]);
    }
    else
    {
      patches[l]->AddMult(R[l], Y[l]);
    }
  }

  // Coarse grid correction.
  {
    perf::ScopedTally st(t.restr);
    RealMultTranspose(*P[l - 1], R[l], X[l - 1]);
    if (dbc_tdof_lists[l - 1])
    {
      linalg::SetSubVector(X[l - 1], *dbc_tdof_lists[l - 1], 0.0);
    }
  }
  VCycle(l - 1, false);

  // Prolongate and add.
  {
    perf::ScopedTally st(t.prol);
    RealMult(*P[l - 1], Y[l - 1], R[l]);
    Y[l] += R[l];
  }

  // Post-smooth, with nonzero initial guess.
  perf::ScopedTally st(t.post);
  B[l]->SetInitialGuess(true);
  B[l]->MultTranspose2(X[l], Y[l], R[l]);
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::SetAuxiliaryResidual(
    MultigridAuxiliaryResidual residual)
{
  for (std::size_t l = 1; l < B.size(); l++)
  {
    if (auto *d = dynamic_cast<DistRelaxationSmoother<OperType> *>(B[l].get()))
    {
      d->SetAuxiliaryResidual(residual);
    }
  }
}

template <OperatorType OperType>
void GeometricMultigridSolver<OperType>::SetAuxiliaryGradientCheck(bool check)
{
  for (std::size_t l = 1; l < B.size(); l++)
  {
    if (auto *d = dynamic_cast<DistRelaxationSmoother<OperType> *>(B[l].get()))
    {
      d->SetAuxiliaryGradientCheck(check);
    }
  }
}

template class GeometricMultigridSolver<Operator>;
template class GeometricMultigridSolver<ComplexOperator>;

}  // namespace palace
