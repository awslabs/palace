// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "substructuringsolverimpl.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>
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
  std::vector<mfem::Vector> JE(K);
  for (int k = 0; k < K; k++)
  {
    Kenv().Mult(W[k], KW[k]);
    JE[k] = EnvInteriorPart(src[k].J);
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

std::vector<char> SubstructuringSolver::Impl::EnvSide(bool gamma) const
{
  std::vector<char> keep(nt);
  for (int i = 0; i < nt; i++)
  {
    keep[i] = iface.env_int[i] || (gamma && iface.gamma[i]);
  }
  return keep;
}

std::vector<int> SubstructuringSolver::Impl::ParentRows(const std::vector<int> &rows) const
{
  std::vector<int> parent;
  if (broken)
  {
    parent.resize(rows.size());
    for (std::size_t r = 0; r < rows.size(); r++)
    {
      parent[r] = (rows[r] >= 0) ? ParentTrueDof(rows[r]) : -1;
    }
  }
  return parent;
}

mfem::Vector SubstructuringSolver::Impl::EnvInteriorPart(const mfem::Vector *v,
                                                         bool interior) const
{
  mfem::Vector p(nt);
  p = 0.0;
  if (v)
  {
    const double *vv = v->HostRead();
    double *pp = p.HostReadWrite();
    for (int i = 0; i < nt; i++)
    {
      pp[i] = ((iface.env_int[i] != 0) == interior) ? vv[i] : 0.0;
    }
  }
  return p;
}

bool SubstructuringSolver::Impl::HierarchicalEnv() const
{
  const auto &sub = *iodata.solver.substructuring;
  return !sub.Online() && sub.condensation == EnvironmentCondensation::HIERARCHICAL;
}

SchurOptions SubstructuringSolver::Impl::EnvOptions(bool condense) const
{
  const auto &sub = *iodata.solver.substructuring;
  SchurOptions options;
  options.type = SchurSolverFor(sub.direct_solver, SchurKind::ENVIRONMENT);
  options.ordering = iodata.solver.linear.sym_factorization;
  options.spd = true;
  options.grid = condense ? gamma_grid.get() : nullptr;
  options.nested_dissection = condense && sub.parallel_ordering;
  options.hierarchical = condense && HierarchicalEnv();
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
  condense = condense || HierarchicalEnv();
  if (env_schur && (env_condenses || !condense))
  {
    return;
  }
  BlockTimer bt(Timer::KSP_SETUP);
  // The environment's side: its interior and, to condense onto it, Gamma as the Schur
  // variables.
  SideSystem side({&Aenv()}, EnvSide(condense));
  const auto gamma = condense ? side.Indices(iface.tdofs) : std::vector<HYPRE_BigInt>{};
  MFEM_VERIFY(gamma_grid, "The environment is factored before the interface is numbered!");
  env_schur.reset();
  SchurOptions options = EnvOptions(condense);
  options.space_rows = ParentRows(side.rows);
  env_factorization = SchurFactorizationName(options);
  env_schur = MakeSchurFactorization<double>(
      parent_fes.GetComm(), side.n_glob, static_cast<int>(side.rows.size()),
      {std::move(side.irn), std::move(side.jcn), std::move(side.parts[0])}, gamma,
      side.rows, options);
  env_condenses = condense;
}

template <typename T>
SubstructuringSolver::Impl::Bordered<T>::Bordered(
    Impl &impl, SideSystem &side, const std::vector<const mfem::Vector *> &Y,
    const std::vector<T> &coef, SchurOptions options)
  : impl(impl), nb(static_cast<int>(Y.size()))
{
  MPI_Comm comm = impl.parent_fes.GetComm();
  std::vector<HYPRE_BigInt> vars(nb);
  std::iota(vars.begin(), vars.end(), side.n_glob);
  const auto gamma = side.Indices(impl.iface.tdofs);
  vars.insert(vars.end(), gamma.begin(), gamma.end());
  scale = side.Border(Y);
  options.space_rows = impl.ParentRows(side.rows);
  if (nb > 0)
  {
    grid = std::make_unique<BlockCyclicGrid>(comm, nb + impl.iface.size);
    options.grid = grid.get();
    options.border = nb;
  }
  auto val = side.Values<T>(coef);
  using Coo = typename SchurFactorization<T>::Coo;
  schur = MakeSchurFactorization<T>(
      comm, side.n_glob + nb, static_cast<int>(side.rows.size()),
      options.refactor ? Coo{side.irn, side.jcn, std::move(val)}
                       : Coo{std::move(side.irn), std::move(side.jcn), std::move(val)},
      vars, side.rows, options);
}

template <typename T>
std::vector<T> SubstructuringSolver::Impl::Bordered<T>::Release(std::vector<T> &cols)
{
  if (nb == 0)
  {
    return schur->ReleaseSchurBlocks(*impl.gamma_grid);
  }
  const std::vector<T> S = schur->ReleaseSchurBlocks(*grid);
  cols = grid->GatherColumnsToRoot(S, 0, nb);
  return ReleaseTrailing(impl.parent_fes.GetComm(), *grid, S, nb, *impl.gamma_grid);
}

template <typename T>
T SubstructuringSolver::Impl::Bordered<T>::Pair(const std::vector<T> &cols, int p,
                                                int q) const
{
  const std::size_t m = static_cast<std::size_t>(nb) + impl.iface.size;
  const auto [lo, hi] = std::minmax(p, q);
  return cols[lo * m + hi] / (scale[p] * scale[q]);
}

template <typename T>
T SubstructuringSolver::Impl::Bordered<T>::Onto(const std::vector<T> &cols, int r,
                                                int q) const
{
  const std::size_t m = static_cast<std::size_t>(nb) + impl.iface.size;
  return cols[q * m + nb + r] / scale[q];
}

std::vector<mfem::Vector>
SubstructuringSolver::Impl::LiftLoads(const std::vector<int> &ids,
                                      const std::vector<mfem::Vector> &x)
{
  const int K = static_cast<int>(ids.size());
  std::vector<const mfem::Vector *> X(K);
  for (int k = 0; k < K; k++)
  {
    X[k] = &x[k];
  }
  std::vector<mfem::Vector> t = EnvApply(X);
  mode_ids = ids;
  mode_fp.assign(2 * K, 0.0);
  for (int k = 0; k < K; k++)
  {
    const auto fp = LiftFingerprint(x[k], t[k]);
    mode_fp[2 * k] = fp[0];
    mode_fp[2 * k + 1] = fp[1];
  }
  return t;
}

void SubstructuringSolver::Impl::SetModeEnergies(const std::vector<mfem::Vector> &x,
                                                 const std::vector<mfem::Vector> &t,
                                                 const std::vector<double> &pairs)
{
  const int K = static_cast<int>(x.size());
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
    MPI_Allreduce(MPI_IN_PLACE, Cmode.data(), K * K, MPI_DOUBLE, MPI_SUM,
                  parent_fes.GetComm());
  }
  for (std::size_t q = 0; q < Cmode.size(); q++)
  {
    Cmode[q] += pairs[q];
  }
  modes_ready = true;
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
  const std::vector<mfem::Vector> t = LiftLoads(ids, x);
  std::vector<const mfem::Vector *> T(K);
  for (int k = 0; k < K; k++)
  {
    T[k] = &t[k];
  }
  SideSystem side({&Aenv()}, EnvSide(true));
  SchurOptions options = EnvOptions(true);
  options.keep = keep_factors;
  env_factorization = SchurFactorizationName(options);
  env_schur.reset();
  Bordered<double> B(*this, side, T, {1.0}, options);
  std::vector<double> cols;
  S_grid = B.Release(cols);
  // The condensed loads by rows (G_rows) and the pairings, from root.
  std::vector<double> full, pairs(static_cast<std::size_t>(K) * K, 0.0);
  if (Mpi::Root(comm))
  {
    full.resize(static_cast<std::size_t>(nG) * K);
    for (int k = 0; k < K; k++)
    {
      for (int r = 0; r < nG; r++)
      {
        full[static_cast<std::size_t>(r) * K + k] = B.Onto(cols, r, k);
      }
      for (int l = 0; l < K; l++)
      {
        pairs[static_cast<std::size_t>(k) * K + l] = B.Pair(cols, k, l);
      }
    }
  }
  G_rows = iface.ScatterRows(comm, full, K);
  Mpi::Broadcast(K * K, pairs.data(), 0, comm);
  SetModeEnergies(x, t, pairs);
  if (keep_factors)
  {
    env_schur = std::move(B.schur);
    env_condenses = true;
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
  const std::vector<mfem::Vector> t = LiftLoads(ids, x);
  std::vector<mfem::Vector> w(K, mfem::Vector(nt));
  std::vector<int> touches(K, 0);
  for (int k = 0; k < K; k++)
  {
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
  // g_k = (t_k - A_env w_k)|_Gamma, and the pairings -t_k . w_l of C_kl.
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
  std::vector<double> pairs(static_cast<std::size_t>(K) * K);
  for (int k = 0; k < K; k++)
  {
    for (int l = 0; l < K; l++)
    {
      pairs[static_cast<std::size_t>(k) * K + l] = -(t[k] * w[l]);
    }
  }
  if (K > 0)
  {
    MPI_Allreduce(MPI_IN_PLACE, pairs.data(), K * K, MPI_DOUBLE, MPI_SUM, comm);
  }
  SetModeEnergies(x, t, pairs);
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
    full.resize(static_cast<std::size_t>(nG) * nv);
    for (int k = 0; k < nv; k++)
    {
      for (int q = 0; q < nG; q++)
      {
        full[static_cast<std::size_t>(q) * nv + k] =
            g[q + static_cast<std::size_t>(nG) * k];
      }
    }
  }
  rows = iface.ScatterRows(parent_fes.GetComm(), full, nv);
}

SubstructuringSolver::Impl::SourceLoads
SubstructuringSolver::Impl::BorderSources(const std::vector<const Source *> &src,
                                          std::vector<mfem::Vector> &&b, bool kin)
{
  const int K = static_cast<int>(src.size());
  SourceLoads L;
  L.ib.resize(K);
  L.ir.resize(K);
  L.ij.assign(K, -1);
  L.im.assign(K, -1);
  L.u.resize(K);
  L.aO.resize(K);
  L.mu.resize(K);
  std::vector<double> aO_norm(K, 0.0);
  for (int k = 0; k < K; k++)
  {
    if (src[k]->HasA())
    {
      L.aO[k] = EnvInteriorPart(src[k]->a, false);
      aO_norm[k] = L.aO[k].Normlinf();
    }
  }
  if (K > 0)
  {
    Mpi::GlobalMax(K, aO_norm.data(), parent_fes.GetComm());
  }
  for (int k = 0; k < K; k++)
  {
    const Source &s = *src[k];
    L.ib[k] = L.ir[k] = static_cast<int>(L.y.size());
    L.ij[k] = s.HasJ() ? L.ib[k] : -1;
    L.y.push_back(std::move(b[k]));
    if (!s.HasA())
    {
      continue;
    }
    mfem::Vector JE = EnvInteriorPart(s.J), aE(*s.a), rho(JE), t(nt);
    aE -= L.aO[k];
    L.u[k].SetSize(nt);
    L.u[k] = 0.0;
    if (has_sheets)
    {
      MsheetEnv().Mult(*s.a, L.u[k]);
      MsheetEnv().AddMult(L.aO[k], rho);
    }
    Kenv().Mult(aE, t);
    rho -= t;
    Denv().Mult(aE, t);
    rho -= t;
    L.ir[k] = static_cast<int>(L.y.size());
    L.y.push_back(std::move(rho));
    if (s.HasJ())
    {
      L.ij[k] = static_cast<int>(L.y.size());
      L.y.push_back(std::move(JE));
    }
    if (kin && aO_norm[k] > 0.0)
    {
      L.mu[k].SetSize(nt);
      KineticEnvMult(L.aO[k], L.mu[k]);
      L.im[k] = static_cast<int>(L.y.size());
      L.y.push_back(L.mu[k]);
    }
  }
  return L;
}

void SubstructuringSolver::Impl::SetSourceModes(
    const std::vector<int> &ids, const std::vector<const Source *> &src,
    const SourceLoads &L, const Bordered<std::complex<double>> &B,
    const std::vector<std::complex<double>> &cols1,
    const std::vector<std::complex<double>> &cols2, bool kin)
{
  MPI_Comm comm = parent_fes.GetComm();
  const int K = static_cast<int>(ids.size()), nG = iface.size;
  // The products off the interior: u_i^T a_O,j and a_O,i^T M_kin^E a_O,j.
  std::vector<double> dots(2 * static_cast<std::size_t>(K) * K, 0.0);
  for (int i = 0; i < K; i++)
  {
    for (int j = 0; j < K; j++)
    {
      const std::size_t q = static_cast<std::size_t>(i) * K + j;
      dots[q] = (src[i]->HasA() && src[j]->HasA()) ? L.u[i] * L.aO[j] : 0.0;
      dots[K * K + q] = (src[i]->HasA() && L.im[j] >= 0) ? L.aO[i] * L.mu[j] : 0.0;
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, dots.data(), static_cast<int>(dots.size()), MPI_DOUBLE,
                MPI_SUM, comm);

  // The modes, on root, with Im_1 and Im_2 the imaginary parts over h of the two
  // condensations (X = D_env, then M_kin^E):
  //   g = Z^T b, h = -Z^T D_env W - g = Im_1 - g, h^kin = Z^T M_kin^E D,
  //   B_ij = b_i^T W_j, c^kin_ij = D_i^T M_kin^E D_j and
  //   c_ij = -W_i^T D_env W_j - J^E_i^T W_j - u_i^T D_j (the u and J terms of the energy
  //   cancel, with K_env = A_env - M_sheet^E - D_env).
  const double h = kComplexStep;
  std::vector<double> G, H, Hkin;
  SB.assign(static_cast<std::size_t>(K) * K, 0.0);
  SC.assign(static_cast<std::size_t>(K) * K, 0.0);
  SCkin.assign(kin ? static_cast<std::size_t>(K) * K : 0, 0.0);
  if (Mpi::Root(comm))
  {
    G.resize(static_cast<std::size_t>(nG) * K);
    H.resize(G.size());
    Hkin.resize(kin ? G.size() : 0);
    for (int r = 0; r < nG; r++)
    {
      for (int k = 0; k < K; k++)
      {
        const std::size_t rk = static_cast<std::size_t>(r) * K + k;
        const std::complex<double> gb = B.Onto(cols1, r, L.ib[k]);
        G[rk] = gb.real();
        H[rk] = gb.imag() / h - gb.real();
        if (kin)
        {
          Hkin[rk] = -B.Onto(cols2, r, L.ir[k]).imag() / h -
                     ((L.im[k] >= 0) ? B.Onto(cols1, r, L.im[k]).real() : 0.0);
        }
      }
    }
    // With J^E_i^T W_j = -Re S(J_i, b_j) and u_i = b_i - J^E_i on the interior.
    auto real = [&](int p, int q) { return (p < 0) ? 0.0 : B.Pair(cols1, p, q).real(); };
    for (int i = 0; i < K; i++)
    {
      for (int j = 0; j < K; j++)
      {
        const std::size_t q = static_cast<std::size_t>(i) * K + j;
        SB[q] = -real(L.ib[i], L.ib[j]);
        const double uD = src[i]->HasA()
                              ? real(L.ib[i], L.ir[j]) - real(L.ij[i], L.ir[j]) + dots[q]
                              : 0.0;
        SC[q] = -B.Pair(cols1, L.ib[i], L.ib[j]).imag() / h + real(L.ij[i], L.ib[j]) + uD;
        if (kin)
        {
          SCkin[q] = B.Pair(cols2, L.ir[i], L.ir[j]).imag() / h + real(L.im[j], L.ir[i]) +
                     real(L.im[i], L.ir[j]) + dots[K * K + q];
        }
      }
    }
  }
  src_ids = ids;
  SG_rows = iface.ScatterRows(comm, G, K);
  SH_rows = iface.ScatterRows(comm, H, K);
  SHkin_rows = kin ? iface.ScatterRows(comm, Hkin, K) : std::vector<double>();
  Mpi::Broadcast(K * K, SB.data(), 0, comm);
  Mpi::Broadcast(K * K, SC.data(), 0, comm);
  if (kin)
  {
    Mpi::Broadcast(K * K, SCkin.data(), 0, comm);
  }
  src_ready = true;
}

void SubstructuringSolver::Impl::CondenseWithEnergy(const std::vector<int> &ids,
                                                    const std::vector<Source> &src)
{
  // The complex step: the Schur complement onto Gamma of A + ih X, condensed in complex
  // arithmetic, is S_E + ih P^T X P to O(h^2), P the lift of Gamma into the environment,
  // its real and imaginary parts to rounding: with X = D_env it gives S_E and S^K = S_E -
  // P^T D_env P, refactored with X = M_kin^E S^Kin = P^T M_kin^E P. The factors are
  // discarded, the field's solves coming from the environment's own factorization.
  //
  // A bordered load y gives Z^T y - ih Z^T X W_y onto Gamma and -y^T W_z + ih W_y^T X W_z
  // with another (W_y = A_EE^-1 y). A source borders its load b and, with a generator
  // a = a_E + a_O (a_E on the environment's interior), rho = M_sheet^E a_O + J^E -
  // (K_env + D_env) a_E, whose W_rho - a_O is D = W - a without the cancellation of W and a
  // on a stiff sheet, and M_kin^E a_O for the kinetic parts.
  MFEM_VERIFY(gamma_grid, "The environment is condensed before the interface is numbered!");
  BlockTimer bt(Timer::KSP_SETUP);
  MPI_Comm comm = parent_fes.GetComm();
  MPI_Barrier(comm);
  const double t0 = MPI_Wtime();
  const bool kin = EnvKinetic();
  SideSystem side({&Aenv(), &Denv(), has_sheets ? &MsheetEnv() : nullptr, MlondonEnv()},
                  EnvSide(true));
  // The sources with an environment part.
  std::vector<int> req_ids;
  std::vector<const Source *> req;
  std::vector<mfem::Vector> b;
  src_fp.clear();
  for (std::size_t j = 0; j < ids.size(); j++)
  {
    std::array<double, 3> fp;
    mfem::Vector bj = EnvSource(src[j], fp);
    if (fp[0] != 0.0)
    {
      req_ids.push_back(ids[j]);
      req.push_back(&src[j]);
      b.push_back(std::move(bj));
      src_fp.insert(src_fp.end(), {fp[1], fp[2]});
    }
  }
  const SourceLoads L = BorderSources(req, std::move(b), kin);
  std::vector<const mfem::Vector *> Y(L.y.size());
  for (std::size_t c = 0; c < Y.size(); c++)
  {
    Y[c] = &L.y[c];
  }

  // A + ih X is factored without numerical pivoting, as A is: pivoting would delay the
  // regularization's small pivots past MUMPS's workspace.
  SchurOptions options = EnvOptions(true);
  options.keep = false;
  options.refactor = kin;
  env_factorization =
      SchurFactorizationName(options) + " in complex arithmetic (the complex step)";
  const std::complex<double> ih(0.0, kComplexStep), one(1.0, 0.0), zero(0.0, 0.0);
  Bordered<std::complex<double>> B(*this, side, Y, {one, ih, zero, zero}, options);
  std::vector<std::complex<double>> cols1, cols2;
  auto S = B.Release(cols1);
  S_grid.resize(S.size());
  SK_grid.resize(S.size());
  for (std::size_t i = 0; i < S.size(); i++)
  {
    S_grid[i] = S[i].real();
    SK_grid[i] = S[i].real() - S[i].imag() / kComplexStep;
  }
  have_sk = true;
  // The regularization's condensation P^T D P = S_E - S^K is positive and small next to S_E
  // on its diagonal, unless the environment's system does not resolve its regularization,
  // nor S^K with it; S^Kin = P^T M_kin^E P lies between 0 and S_E.
  const std::vector<double> dE = gamma_grid->Diagonal(S_grid);
  double reg = 0.0;
  {
    const std::vector<double> dK = gamma_grid->Diagonal(SK_grid);
    for (std::size_t i = 0; i < dE.size(); i++)
    {
      reg = std::max(reg, (dE[i] > 0.0) ? std::abs(dE[i] - dK[i]) / dE[i]
                                        : std::numeric_limits<double>::infinity());
    }
  }
  MFEM_VERIFY(reg <= kMaxRegularizationFraction,
              "The energy operator S^K of the substructuring model is not resolved: the "
              "condensation of the regularization reaches "
                  << reg << " of S_E on its diagonal (at most "
                  << kMaxRegularizationFraction
                  << "). Run without saving a model (\"SaveModel\": false)!");
  SKin_grid.clear();
  have_skin = kin;
  if (kin)
  {
    B.schur->Values() = side.Values<std::complex<double>>({one, zero, ih, ih});
    B.schur->Refactor();
    S = B.Release(cols2);
    SKin_grid.resize(S.size());
    for (std::size_t i = 0; i < S.size(); i++)
    {
      SKin_grid[i] = S[i].imag() / kComplexStep;
    }
    const std::vector<double> dKin = gamma_grid->Diagonal(SKin_grid);
    double out = 0.0;
    for (std::size_t i = 0; i < dE.size(); i++)
    {
      out = std::max(out, std::max(-dKin[i], dKin[i] - dE[i]) / dE[i]);
    }
    MFEM_VERIFY(out <= kMaxRegularizationFraction,
                "The kinetic energy operator S^Kin of the substructuring model is not "
                "resolved: its diagonal leaves that of S_E by "
                    << out << " of it. Run without saving a model (\"SaveModel\": false)!");
  }
  B.schur.reset();
  if (!req.empty())
  {
    SetSourceModes(req_ids, req, L, B, cols1, cols2, kin);
  }
  const int K = static_cast<int>(req.size());
  MPI_Barrier(comm);
  Mpi::Print(
      comm,
      " Energy operator{} of the model by the complex step, from {:d} condensation{} "
      "in complex arithmetic{}, in {:.1f} s; the condensation of the regularization at "
      "most {:.1e} of S_E on its diagonal\n",
      kin ? "s S^K and S^Kin" : " S^K", kin ? 2 : 1, kin ? "s" : "",
      (K > 0) ? fmt::format(", with the modes of {:d} source{} bordering {}", K,
                            (K > 1) ? "s" : "", kin ? "them" : "it")
              : "",
      MPI_Wtime() - t0, reg);
}

}  // namespace palace
