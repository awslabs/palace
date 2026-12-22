// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "substructuringsolverimpl.hpp"

#include <cmath>
#include <complex>
#include <span>
#include "linalg/hierarchicalschur.hpp"
#include "linalg/lowertriangle.hpp"
#include "utils/timer.hpp"

namespace palace
{

void SubstructuringSolver::Impl::ComputeSourceModes(const std::vector<int> &ids,
                                                    const std::vector<Source> &src)
{
  EnsureEnv(true);
  MPI_Comm comm = parent_fes.GetComm();
  const int K = static_cast<int>(ids.size());
  src_ids = ids;
  src_fp.assign(2 * K, 0.0);
  std::vector<mfem::Vector> b(K), W(K, mfem::Vector(nt)), q(K, mfem::Vector(nt));
  std::vector<const mfem::Vector *> X(K);
  std::vector<mfem::Vector *> Y(K);
  for (int k = 0; k < K; k++)
  {
    std::array<double, 3> fp;
    b[k] = EnvSource(src[k], fp);
    src_fp[2 * k] = fp[1];
    src_fp[2 * k + 1] = fp[2];
    W[k] = 0.0;
    X[k] = &b[k];
    Y[k] = &W[k];
  }
  if (K > 0)
  {
    ApplyAeeInvMulti(X, Y);
  }
  mfem::Vector t(nt);
  auto rows = [&](std::vector<double> &out, int k, const mfem::Vector &v)
  {
    const double *vv = v.HostRead();
    for (int i = 0; i < nt; i++)
    {
      if (iface.gamma[i])
      {
        out[static_cast<std::size_t>(iface.index[i] - iface.offset) * K + k] = vv[i];
      }
    }
  };
  SG_rows.assign(static_cast<std::size_t>(iface.count) * K, 0.0);
  std::vector<mfem::Vector> KW(K, mfem::Vector(nt)), MD(K, mfem::Vector(nt)),
      D(K, mfem::Vector(nt));
  // By condensations: h_k = Z^T q_k for q_k = (A_env - D_env) W_k - b^E_k, and with S^Kin
  // h^kin_k = Z^T M_kin^E D_k for D_k = W_k - a_k. The London mass is in A_env, the sheet
  // mass not: the energies c take the sheet loads MD, the kinetic parts the loads MK.
  const bool kin = have_skin;
  std::vector<mfem::Vector> MK(kin && MlondonEnv() ? K : 0, mfem::Vector(nt));
  std::vector<const mfem::Vector *> V(kin ? 2 * K : K);
  for (int k = 0; k < K; k++)
  {
    Aenv().Mult(W[k], t);
    t.Neg();
    t += b[k];  // g_k = b^E_k|_Gamma - (A_env W_k)|_Gamma
    rows(SG_rows, k, t);
    Aenv().Mult(W[k], q[k]);
    Denv().Mult(W[k], t);
    q[k] -= t;
    q[k] -= b[k];
    V[k] = &q[k];
    D[k] = W[k];
    if (src[k].HasA())
    {
      D[k] -= *src[k].a;
    }
    MD[k] = 0.0;
    if (has_sheets)
    {
      MsheetEnv().Mult(D[k], MD[k]);
    }
    if (kin)
    {
      V[K + k] = &MD[k];
      if (!MK.empty())
      {
        KineticEnvMult(D[k], MK[k]);
        V[K + k] = &MK[k];
      }
    }
  }
  std::vector<double> hrows;
  CondenseRows(V, hrows);
  const int nv = static_cast<int>(V.size());
  SH_rows.assign(static_cast<std::size_t>(iface.count) * K, 0.0);
  SHkin_rows.assign(kin ? static_cast<std::size_t>(iface.count) * K : 0, 0.0);
  for (int r = 0; r < iface.count; r++)
  {
    for (int k = 0; k < K; k++)
    {
      const std::size_t q0 = static_cast<std::size_t>(r) * nv,
                        rk = static_cast<std::size_t>(r) * K + k;
      SH_rows[rk] = hrows[q0 + k];
      if (kin)
      {
        SHkin_rows[rk] = hrows[q0 + K + k];
      }
    }
  }
  SC.assign(static_cast<std::size_t>(K) * K, 0.0);
  SCkin.assign(kin ? static_cast<std::size_t>(K) * K : 0, 0.0);
  std::vector<mfem::Vector> JE(K, mfem::Vector(nt));
  for (int k = 0; k < K; k++)
  {
    Kenv().Mult(W[k], KW[k]);
    JE[k] = 0.0;
    if (src[k].HasJ())
    {
      const double *J = src[k].J->HostRead();
      double *je = JE[k].HostWrite();
      for (int i = 0; i < nt; i++)
      {
        je[i] = iface.env_int[i] ? J[i] : 0.0;
      }
    }
  }
  SB.assign(static_cast<std::size_t>(K) * K, 0.0);
  for (int i = 0; i < K; i++)
  {
    for (int j = 0; j < K; j++)
    {
      const std::size_t ij = static_cast<std::size_t>(i) * K + j;
      const double sheets = D[i] * MD[j];
      SC[ij] = (W[i] * KW[j]) + sheets - (JE[i] * W[j]) - (JE[j] * W[i]);
      SB[ij] = b[i] * W[j];
      if (kin)
      {
        SCkin[ij] = MK.empty() ? sheets : D[i] * MK[j];
      }
    }
  }
  if (K > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, SC.data(), K * K, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, SB.data(), K * K, MPI_DOUBLE, MPI_SUM, comm);
    if (kin)
    {
      MPI_Allreduce(MPI_IN_PLACE, SCkin.data(), K * K, MPI_DOUBLE, MPI_SUM, comm);
    }
  }
  src_ready = true;
}

bool SubstructuringSolver::Impl::SourceModesMatch(const std::vector<int> &ids,
                                                  const std::vector<Source> &src,
                                                  std::vector<int> &col,
                                                  std::vector<char> &need)
{
  col.assign(ids.size(), -1);
  need.assign(ids.size(), 0);
  // On the mesh of the region, whether each source has DOFs in it: one without them is of
  // the environment, whose modes the model must hold.
  std::vector<double> reach(region_only ? ids.size() : 0, 0.0);
  for (std::size_t j = 0; j < reach.size(); j++)
  {
    reach[j] = std::max(src[j].HasA() ? src[j].a->Normlinf() : 0.0,
                        src[j].HasJ() ? src[j].J->Normlinf() : 0.0);
  }
  if (!reach.empty())
  {
    MPI_Allreduce(MPI_IN_PLACE, reach.data(), static_cast<int>(reach.size()), MPI_DOUBLE,
                  MPI_MAX, parent_fes.GetComm());
  }
  bool ok = true;
  for (std::size_t j = 0; j < ids.size(); j++)
  {
    std::array<double, 3> fp;
    (void)EnvSource(src[j], fp);  // collective: always evaluated
    for (std::size_t k = 0; src_ready && k < src_ids.size(); k++)
    {
      if (src_ids[k] == ids[j])
      {
        col[j] = static_cast<int>(k);
      }
    }
    if ((region_only || model_sources.contains(ids[j])) && col[j] >= 0)
    {
      // The model holds the environment and its sources, also those without a generator
      // here (left out of the mesh of the region).
      need[j] = 1;
      continue;
    }
    MFEM_VERIFY(!region_only || reach[j] > 0.0,
                (ids[j] > 0 ? "Excitation " : "The aperture of surface current ")
                    << std::abs(ids[j])
                    << " has no DOFs in the mesh of the region and is not in the saved "
                       "substructuring model: run on the full mesh!");
    if (fp[0] == 0.0)
    {
      col[j] = -1;
      continue;
    }
    need[j] = 1;
    if (col[j] < 0)
    {
      ok = false;
      continue;
    }
    ok = ok && PairingsMatch(std::span<const double>(fp).subspan(1),
                             std::span<const double>(src_fp).subspan(2 * col[j], 2),
                             kFingerprintTol);
  }
  return ok;
}

namespace
{

std::string FactorizationName(const SchurOptions &options)
{
  return options.hierarchical ? std::string("MUMPS hierarchical condensation")
                              : SchurFactorizationName(options.type);
}

}  // namespace

SchurOptions SubstructuringSolver::Impl::EnvOptions(bool condense) const
{
  const auto &sub = *iodata.solver.substructuring;
  SchurOptions options;
  options.type = SchurSolverFor(sub.direct_solver, SchurKind::ENVIRONMENT);
  options.ordering = iodata.solver.linear.sym_factorization;
  options.grid = condense ? gamma_grid.get() : nullptr;
  options.nested_dissection = condense && sub.parallel_ordering;
  options.hierarchical =
      condense && sub.condensation == EnvironmentCondensation::HIERARCHICAL;
  MFEM_VERIFY(!options.hierarchical || options.type == LinearSolver::MUMPS,
              "The hierarchical condensation of the environment needs MUMPS!");
  options.space = &parent_fes;
  options.attributes = env_attributes;
  options.leaf_rows = sub.leaf_size;
  return options;
}

void SubstructuringSolver::Impl::EnsureEnv(bool condense)
{
  MFEM_VERIFY(!region_only,
              "Substructuring on the mesh of the region cannot solve the environment (an "
              "excitation not in the saved model, or general Dirichlet data): run on the "
              "full mesh!");
  condense = condense || iodata.solver.substructuring->condensation ==
                             EnvironmentCondensation::HIERARCHICAL;
  if (env_schur && (env_condenses || !condense))
  {
    return;
  }
  BlockTimer bt(Timer::KSP_SETUP);
  // The environment's side: its interior and, to condense onto it, Gamma as the Schur
  // variables.
  std::vector<char> keep(nt);
  for (int i = 0; i < nt; i++)
  {
    keep[i] = iface.env_int[i] || (condense && iface.gamma[i]);
  }
  SideSystem side({&Aenv()}, keep);
  const auto gamma = condense ? side.Indices(iface.tdofs) : std::vector<HYPRE_BigInt>{};
  MFEM_VERIFY(gamma_grid, "The environment is factored before the interface is numbered!");
  env_schur.reset();
  // The factors are kept for the solves of the static path: the lifts of the terminals and
  // of the sources, and the recovery of the environment's field.
  SchurOptions options = EnvOptions(condense);
  options.spd = true;
  env_factorization = FactorizationName(options);
  env_border = 0;
  env_schur = MakeSchurFactorization<double>(
      parent_fes.GetComm(), side.n_glob, static_cast<int>(side.rows.size()),
      {std::move(side.irn), std::move(side.jcn), std::move(side.parts[0])}, gamma,
      side.rows, options);
  env_condenses = condense;
}

void SubstructuringSolver::Impl::CondenseWithModes(const std::vector<int> &ids,
                                                   const std::vector<mfem::Vector> &x,
                                                   bool keep_factors)
{
  MFEM_VERIFY(!region_only && gamma_grid,
              "The environment is condensed on the full mesh, after the interface is "
              "numbered!");
  BlockTimer bt(Timer::KSP_SETUP);
  MPI_Comm comm = parent_fes.GetComm();
  const int K = static_cast<int>(ids.size()), nG = iface.size;
  mode_ids = ids;
  mode_fp.assign(2 * K, 0.0);
  std::vector<const mfem::Vector *> X(K);
  for (int k = 0; k < K; k++)
  {
    X[k] = &x[k];
  }
  const std::vector<mfem::Vector> t = EnvApply(X);
  std::vector<const mfem::Vector *> T(K);
  for (int k = 0; k < K; k++)
  {
    const auto fp = LiftFingerprint(x[k], t[k]);
    mode_fp[2 * k] = fp[0];
    mode_fp[2 * k + 1] = fp[1];
    T[k] = &t[k];
  }
  std::vector<char> keep(nt);
  for (int i = 0; i < nt; i++)
  {
    keep[i] = iface.env_int[i] || iface.gamma[i];
  }
  SideSystem side({&Aenv()}, keep);
  const std::vector<double> scale = side.Border(T);
  std::vector<HYPRE_BigInt> schur_vars(K);
  for (int k = 0; k < K; k++)
  {
    schur_vars[k] = side.n_glob + k;
  }
  const auto gamma = side.Indices(iface.tdofs);
  schur_vars.insert(schur_vars.end(), gamma.begin(), gamma.end());
  const BlockCyclicGrid grid(comm, K + nG);
  SchurOptions options = EnvOptions(true);
  options.spd = true;
  options.keep = keep_factors;
  options.grid = &grid;
  options.border = K;
  env_factorization = FactorizationName(options);
  env_schur.reset();
  auto schur = MakeSchurFactorization<double>(
      comm, side.n_glob + K, static_cast<int>(side.rows.size()),
      {std::move(side.irn), std::move(side.jcn), std::move(side.parts[0])}, schur_vars,
      side.rows, options);
  const std::vector<double> S = schur->ReleaseSchurBlocks(grid);
  S_grid = ReleaseTrailing(comm, grid, S, K, *gamma_grid);

  // The bordering columns, on root: the condensed loads by rows (G_rows) and the pairings
  // -t_k . A_EE^-1 t_l, from the lower triangle, scaled back.
  const std::vector<double> cols = grid.GatherColumnsToRoot(S, 0, K);
  const std::size_t m = static_cast<std::size_t>(K) + nG;
  std::vector<double> full, pairs(static_cast<std::size_t>(K) * K, 0.0);
  if (Mpi::Root(comm))
  {
    full.resize(static_cast<std::size_t>(nG) * K);
    for (int k = 0; k < K; k++)
    {
      for (int r = 0; r < nG; r++)
      {
        full[static_cast<std::size_t>(r) * K + k] = cols[k * m + K + r] / scale[k];
      }
      for (int l = k; l < K; l++)
      {
        const double p = cols[k * m + l] / (scale[k] * scale[l]);
        pairs[static_cast<std::size_t>(k) * K + l] = p;
        pairs[static_cast<std::size_t>(l) * K + k] = p;
      }
    }
  }
  G_rows = iface.ScatterRows(comm, full, K);
  Mpi::Broadcast(K * K, pairs.data(), 0, comm);
  // C_kl = x_k . t_l - t_k . w_l, the second term the pairing.
  Cmode.assign(static_cast<std::size_t>(K) * K, 0.0);
  for (int k = 0; k < K; k++)
  {
    for (int l = 0; l < K; l++)
    {
      Cmode[static_cast<std::size_t>(k) * K + l] = x[k] * t[l];
    }
  }
  if (K > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, Cmode.data(), K * K, MPI_DOUBLE, MPI_SUM, comm);
  }
  for (std::size_t q = 0; q < Cmode.size(); q++)
  {
    Cmode[q] += pairs[q];
  }
  modes_ready = true;
  if (keep_factors)
  {
    env_schur = std::move(schur);
    env_condenses = true;
    env_border = K;
  }
}

void SubstructuringSolver::Impl::RecoverEnvInterior(std::vector<mfem::Vector> &u,
                                                    const std::vector<mfem::Vector> *f)
{
  if (region_only)
  {
    Mpi::Warning(parent_fes.GetComm(),
                 "Substructuring on the mesh of the region writes the fields in the "
                 "region and on the interface only!\n");
    return;
  }
  EnsureEnv();
  const int n = static_cast<int>(u.size());
  std::vector<mfem::Vector> rhs(n, mfem::Vector(nt));
  std::vector<const mfem::Vector *> X(n);
  std::vector<mfem::Vector *> Y(n);
  for (int k = 0; k < n; k++)
  {
    Aenv().Mult(u[k], rhs[k]);
    rhs[k].Neg();
    if (f)
    {
      rhs[k] += (*f)[k];
    }
    X[k] = &rhs[k];
    Y[k] = &rhs[k];  // solve in place
  }
  if (n > 0)
  {
    ApplyAeeInvMulti(X, Y);
  }
  for (int k = 0; k < n; k++)
  {
    const double *r = rhs[k].HostRead();
    double *uu = u[k].HostReadWrite();
    for (int i = 0; i < nt; i++)
    {
      if (iface.env_int[i])
      {
        uu[i] = r[i];
      }
    }
  }
}

mfem::DenseMatrix SubstructuringSolver::Impl::EnergyGram(const std::vector<mfem::Vector> &u)
{
  const int n = static_cast<int>(u.size());
  mfem::DenseMatrix E(n);
  mfem::Vector Ku(nt), t(nt);
  for (int j = 0; j < n; j++)
  {
    K_region_e->Mult(u[j], Ku);
    Kenv().Mult(u[j], t);
    Ku += t;
    for (int i = 0; i < n; i++)
    {
      E(i, j) = u[i] * Ku;
    }
  }
  if (n > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, E.GetData(), n * n, MPI_DOUBLE, MPI_SUM,
                  parent_fes.GetComm());
  }
  return E;
}

std::array<double, 2>
SubstructuringSolver::Impl::LiftFingerprint(const mfem::Vector &x,
                                            const mfem::Vector &t) const
{
  const mfem::Vector &r = CachedFingerprintField(0);
  const double rAr = EnvironmentFingerprint()[2];  // r^T A_env r
  double loc[2] = {x * t, r * t}, glob[2];
  MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_SUM, parent_fes.GetComm());
  return {glob[0], glob[0] + 2.0 * glob[1] + rAr};
}

void SubstructuringSolver::Impl::ComputeModes(const std::vector<int> &ids,
                                              const std::vector<mfem::Vector> &x)
{
  EnsureEnv();
  MPI_Comm comm = parent_fes.GetComm();
  const int K = static_cast<int>(ids.size());
  mode_ids = ids;
  std::vector<mfem::Vector> t(K, mfem::Vector(nt)), w(K, mfem::Vector(nt));
  std::vector<int> touches(K, 0);
  mode_fp.assign(2 * K, 0.0);
  {
    std::vector<const mfem::Vector *> X(K);
    for (int k = 0; k < K; k++)
    {
      X[k] = &x[k];
    }
    t = EnvApply(X);
  }
  for (int k = 0; k < K; k++)
  {
    const auto fp = LiftFingerprint(x[k], t[k]);
    mode_fp[2 * k] = fp[0];
    mode_fp[2 * k + 1] = fp[1];
    const double *tt = t[k].HostRead();
    for (int i = 0; i < nt && !touches[k]; i++)
    {
      touches[k] = (iface.env_int[i] && tt[i] != 0.0);
    }
  }
  if (K > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, touches.data(), K, MPI_INT, MPI_MAX, comm);
  }
  // w_k = A_EE^-1 t_k|_E, for the lifts that touch the environment interior (zero for the
  // others).
  {
    std::vector<const mfem::Vector *> X;
    std::vector<mfem::Vector *> Y;
    for (int k = 0; k < K; k++)
    {
      w[k] = 0.0;
      if (touches[k])
      {
        X.push_back(&t[k]);
        Y.push_back(&w[k]);
      }
    }
    if (!X.empty())
    {
      ApplyAeeInvMulti(X, Y);
    }
  }
  // g_k = (t_k - A_env w_k)|_Gamma and C_kl = x_k . t_l - t_k . w_l.
  mfem::Vector tmp(nt);
  G_rows.assign(static_cast<std::size_t>(iface.count) * K, 0.0);
  for (int k = 0; k < K; k++)
  {
    Aenv().Mult(w[k], tmp);
    const double *tk = t[k].HostRead(), *tt = tmp.HostRead();
    for (int i = 0; i < nt; i++)
    {
      if (iface.gamma[i])
      {
        G_rows[static_cast<std::size_t>(iface.index[i] - iface.offset) * K + k] =
            tk[i] - tt[i];
      }
    }
  }
  Cmode.assign(static_cast<std::size_t>(K) * K, 0.0);
  for (int k = 0; k < K; k++)
  {
    for (int l = 0; l < K; l++)
    {
      Cmode[static_cast<std::size_t>(k) * K + l] = (x[k] * t[l]) - (t[k] * w[l]);
    }
  }
  if (K > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, Cmode.data(), K * K, MPI_DOUBLE, MPI_SUM, comm);
  }
  modes_ready = true;
}

bool SubstructuringSolver::Impl::ModesMatch(const std::vector<int> &ids,
                                            const std::vector<mfem::Vector> &xd,
                                            std::vector<int> &col,
                                            std::vector<char> &need) const
{
  const std::size_t n = ids.size();
  col.assign(n, -1);
  need.assign(n, 0);
  // Whether each excitation has DOFs in the mesh (on the mesh of the region, one without
  // them is of the environment) and its lift reaches the environment (A_env x != 0), and,
  // on the full mesh, the fingerprint of its lift.
  constexpr std::size_t kBlock = 4;  // bounds the memory of the full vectors
  std::vector<std::array<double, 2>> fps(n);
  std::vector<double> reach(2 * n, 0.0);
  for (std::size_t j0 = 0; j0 < n; j0 += kBlock)
  {
    std::vector<mfem::Vector> x;
    std::vector<const mfem::Vector *> X;
    for (std::size_t j = j0; j < std::min(n, j0 + kBlock); j++)
    {
      x.push_back(DirichletField(xd[j]));
    }
    for (const auto &v : x)
    {
      X.push_back(&v);
    }
    const std::vector<mfem::Vector> t = EnvApply(X);
    for (std::size_t j = j0; j < j0 + x.size(); j++)
    {
      reach[j] = t[j - j0].Normlinf();
      reach[n + j] = xd[j].Normlinf();
      if (!region_only)
      {
        fps[j] = LiftFingerprint(x[j - j0], t[j - j0]);
      }
    }
  }
  if (n > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, reach.data(), static_cast<int>(2 * n), MPI_DOUBLE, MPI_MAX,
                  parent_fes.GetComm());
  }
  bool ok = true;
  for (std::size_t j = 0; j < n; j++)
  {
    for (std::size_t k = 0; modes_ready && k < mode_ids.size(); k++)
    {
      col[j] = (mode_ids[k] == ids[j]) ? static_cast<int>(k) : col[j];
    }
    if (region_only && col[j] >= 0)
    {
      continue;  // the environment, and so its modes, are those of the model
    }
    MFEM_VERIFY(!region_only || reach[n + j] > 0.0,
                "Excitation " << ids[j]
                              << " has no DOFs in the mesh of the region and is not in the "
                                 "saved substructuring model: run on the full mesh!");
    if (reach[j] == 0.0)
    {
      col[j] = -1;  // zero modes
      continue;
    }
    need[j] = 1;
    if (col[j] < 0 || region_only)
    {
      ok = false;
      continue;
    }
    ok = ok &&
         FingerprintsMatch(fps[j], std::span<const double>(mode_fp).subspan(2 * col[j], 2),
                           0, kFingerprintTol);
  }
  return ok;
}

void SubstructuringSolver::Impl::ApplyAeeInvMulti(
    const std::vector<const mfem::Vector *> &X, const std::vector<mfem::Vector *> &Y) const
{
  MFEM_ASSERT(X.size() == Y.size(), "ApplyAeeInvMulti size mismatch!");
  BlockTimer bt(Timer::KSP);
  MFEM_VERIFY(env_schur, "Environment solver used before EnsureEnv()!");
  // The internal solve: Gamma held at 0, and 0 off the environment's side.
  env_schur->SolveInternal(X, Y);
}

void SubstructuringSolver::Impl::CondenseRows(const std::vector<const mfem::Vector *> &V,
                                              std::vector<double> &rows) const
{
  MFEM_ASSERT(env_condenses, "The environment does not condense onto Gamma!");
  // The condensations (rank 0, nG x |V|, column-major), to the owners of their rows.
  const int nG = iface.size, nv = static_cast<int>(V.size());
  std::vector<double> g, full;
  env_schur->Condense(V, g);
  if (Mpi::Root(parent_fes.GetComm()))
  {
    // Gamma's rows, after those of the bordering vectors.
    const std::size_t ns = static_cast<std::size_t>(env_border) + nG;
    full.resize(static_cast<std::size_t>(nG) * nv);
    for (int k = 0; k < nv; k++)
    {
      for (int q = 0; q < nG; q++)
      {
        full[static_cast<std::size_t>(q) * nv + k] = g[env_border + q + ns * k];
      }
    }
  }
  rows = iface.ScatterRows(parent_fes.GetComm(), full, nv);
}

void SubstructuringSolver::Impl::MaterializeWithEnergy()
{
  // The energy operator S^K = S_E - P^T D P, for the lift P of Gamma into the environment
  // and the regularization D of A_env, and the kinetic one S^Kin = P^T M_kin^E P, by the
  // complex step: the Schur complement onto Gamma of A + ih X, condensed in complex
  // arithmetic, is S_E + ih P^T X P to O(h^2), so that its real part is S_E and its
  // imaginary part over h the condensation of X, both to rounding (no difference is taken).
  // One condensation gives S_E and S^K, and a refactorization with M_kin^E in place of D
  // gives S^Kin; the factors are discarded, the solves of the sources and of the field
  // coming later from the environment's own factorization (see EnsureEnv).
  MFEM_VERIFY(gamma_grid, "The environment is condensed before the interface is numbered!");
  BlockTimer bt(Timer::KSP_SETUP);
  MPI_Comm comm = parent_fes.GetComm();
  MPI_Barrier(comm);
  const double t0 = MPI_Wtime();
  const bool kin = EnvKinetic();
  std::vector<char> keep(nt);
  for (int i = 0; i < nt; i++)
  {
    keep[i] = iface.env_int[i] || iface.gamma[i];
  }
  SideSystem side({&Aenv(), &Denv(), has_sheets ? &MsheetEnv() : nullptr, MlondonEnv()},
                  keep);
  const std::complex<double> ih(0.0, kComplexStep), one(1.0, 0.0), zero(0.0, 0.0);
  // A + ih X, positive definite but for its small imaginary part, is factored without
  // numerical pivoting, as A is: pivoting would delay the small pivots of the
  // regularization's directions, past MUMPS's workspace.
  SchurOptions options = EnvOptions(true);
  options.spd = true;
  options.keep = false;
  options.refactor = kin;
  env_factorization =
      FactorizationName(options) + " in complex arithmetic (the complex step)";
  auto schur = MakeSchurFactorization<std::complex<double>>(
      comm, side.n_glob, static_cast<int>(side.rows.size()),
      {side.irn, side.jcn, side.Values<std::complex<double>>({one, ih, zero, zero})},
      side.Indices(iface.tdofs), side.rows, options);
  auto S = schur->ReleaseSchurBlocks(*gamma_grid);
  S_grid.resize(S.size());
  SK_grid.resize(S.size());
  for (std::size_t i = 0; i < S.size(); i++)
  {
    S_grid[i] = S[i].real();
    SK_grid[i] = S[i].real() - S[i].imag() / kComplexStep;
  }
  have_sk = true;
  SKin_grid.clear();
  have_skin = kin;
  if (kin)
  {
    schur->Values() = side.Values<std::complex<double>>({one, zero, ih, ih});
    schur->Refactor();
    S = schur->ReleaseSchurBlocks(*gamma_grid);
    SKin_grid.resize(S.size());
    for (std::size_t i = 0; i < S.size(); i++)
    {
      SKin_grid[i] = S[i].imag() / kComplexStep;
    }
  }
  MPI_Barrier(comm);
  Mpi::Print(
      comm,
      " Energy operator{} of the model by the complex step, from {:d} condensation{} "
      "in complex arithmetic, in {:.1f} s\n",
      kin ? "s S^K and S^Kin" : " S^K", kin ? 2 : 1, kin ? "s" : "", MPI_Wtime() - t0);
}

}  // namespace palace
