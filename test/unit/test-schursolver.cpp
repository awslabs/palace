// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include "linalg/blockcyclic.hpp"
#include "linalg/directschur.hpp"
#include "linalg/lowertriangle.hpp"
#include "linalg/mumpsschur.hpp"
#include "linalg/schurfactory.hpp"
#include "linalg/schursolver.hpp"
#include "linalg/subsetschur.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// The dense matrix of A, on every rank.
mfem::DenseMatrix Dense(const mfem::HypreParMatrix &A)
{
  const int n = static_cast<int>(A.GetGlobalNumRows()), n_loc = A.Height();
  const HYPRE_BigInt row0 = A.GetRowStarts()[0];
  mfem::DenseMatrix D(n);
  D = 0.0;
  mfem::Vector e(n_loc), col(n_loc);
  for (int j = 0; j < n; j++)
  {
    e = 0.0;
    if (j >= row0 && j < row0 + n_loc)
    {
      e(static_cast<int>(j - row0)) = 1.0;
    }
    A.Mult(e, col);
    for (int i = 0; i < n_loc; i++)
    {
      D(static_cast<int>(row0) + i, j) = col(i);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, D.Data(), n * n, MPI_DOUBLE, MPI_SUM, A.GetComm());
  return D;
}

// The global vector of the local parts x, on every rank.
mfem::Vector Gather(const mfem::Vector &x, int n, HYPRE_BigInt row0, MPI_Comm comm)
{
  mfem::Vector g(n);
  g = 0.0;
  for (int i = 0; i < x.Size(); i++)
  {
    g(static_cast<int>(row0) + i) = x(i);
  }
  MPI_Allreduce(MPI_IN_PLACE, g.GetData(), n, MPI_DOUBLE, MPI_SUM, comm);
  return g;
}

}  // namespace

TEST_CASE("Schur solvers give the Schur complement and the internal solves",
          "[schursolver][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  mfem::Mesh serial = mfem::Mesh::MakeCartesian2D(6, 6, mfem::Element::QUADRILATERAL);
  mfem::ParMesh mesh(comm, serial);
  serial.Clear();
  mfem::H1_FECollection fec(2, 2);
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  mfem::ConstantCoefficient one(1.0);
  mfem::ParBilinearForm a(&fes);
  a.AddDomainIntegrator(new mfem::DiffusionIntegrator(one));
  a.AddDomainIntegrator(new mfem::MassIntegrator(one));
  a.Assemble();
  a.Finalize();
  std::unique_ptr<mfem::HypreParMatrix> A(a.ParallelAssemble());
  const int n = static_cast<int>(A->GetGlobalNumRows()), n_loc = A->Height();
  const HYPRE_BigInt row0 = A->GetRowStarts()[0];

  // Scattered Schur variables, in an order other than that of their rows, and rows of
  // neither kind (as Dirichlet rows), outside the system.
  std::vector<HYPRE_BigInt> schur_vars;
  std::vector<int> internal;
  std::vector<int> pos(n, -1);
  std::vector<char> other(n, 0);
  for (int g = n - 1; g >= 0; g--)
  {
    if (g % 5 == 2)
    {
      pos[g] = static_cast<int>(schur_vars.size());
      schur_vars.push_back(g);
    }
  }
  for (int g = 0; g < n; g++)
  {
    other[g] = (pos[g] < 0 && g % 7 == 3);
    if (pos[g] < 0 && !other[g])
    {
      internal.push_back(g);
    }
  }
  const int ns = static_cast<int>(schur_vars.size()),
            ni = static_cast<int>(internal.size());
  // The dense references: A_II^-1 and S = A_SS - A_SI A_II^-1 A_IS.
  const mfem::DenseMatrix D = Dense(*A);
  mfem::DenseMatrix A_II(ni), A_IS(ni, ns), S_ref(ns);
  for (int i = 0; i < ni; i++)
  {
    for (int j = 0; j < ni; j++)
    {
      A_II(i, j) = D(internal[i], internal[j]);
    }
    for (int j = 0; j < ns; j++)
    {
      A_IS(i, j) = D(internal[i], static_cast<int>(schur_vars[j]));
    }
  }
  for (int i = 0; i < ns; i++)
  {
    for (int j = 0; j < ns; j++)
    {
      S_ref(i, j) = D(static_cast<int>(schur_vars[i]), static_cast<int>(schur_vars[j]));
    }
  }
  mfem::DenseMatrixInverse A_II_inv(A_II);
  mfem::DenseMatrix Y(ni, ns), AtY(ns);
  A_II_inv.Mult(A_IS, Y);
  mfem::MultAtB(A_IS, Y, AtY);
  S_ref.Add(-1.0, AtY);

  // The system of A without the other rows, factored by MUMPS, by STRUMPACK's partial
  // factorization (or with one solve per Schur variable without its Schur complement
  // interface), and with the solves of SuperLU_DIST.
  std::vector<std::string> backends;
#if defined(MFEM_USE_MUMPS)
  backends.push_back("MUMPS");
  backends.push_back("MUMPS, blocks of 4");
#endif
#if defined(MFEM_USE_STRUMPACK)
  backends.push_back("STRUMPACK");
#endif
#if defined(MFEM_USE_SUPERLU)
  backends.push_back("SuperLU_DIST");
#endif
  if (backends.empty())
  {
    return;
  }
  const std::string backend = GENERATE_COPY(from_range(backends));
  CAPTURE(backend, ns);
  auto make = [&]() -> std::unique_ptr<SchurFactorization<double>>
  {
    std::vector<char> keep(n_loc);
    for (int i = 0; i < n_loc; i++)
    {
      keep[i] = !other[row0 + i];
    }
    SideSystem side({A.get()}, keep);
    const int n_sys = static_cast<int>(side.rows.size());
    SchurFactorization<double>::Coo coo{std::move(side.irn), std::move(side.jcn),
                                        std::move(side.parts[0])};
    const auto vars = side.Indices(schur_vars);
#if defined(MFEM_USE_MUMPS)
    if (backend == "MUMPS" || backend == "MUMPS, blocks of 4")
    {
      // In blocks of 4, several blocks of S on each process of the grid.
      return std::make_unique<MumpsSchurSolver>(
          comm, side.n_glob, n_sys, std::move(coo), vars, 0.0, false, true, side.rows,
          SymbolicFactorization::DEFAULT, (backend == "MUMPS") ? 64 : 4);
    }
#endif
    return std::make_unique<DirectSchurSolver>(
        comm, side.n_glob, n_sys, std::move(coo), vars, side.rows,
        (backend == "STRUMPACK") ? LinearSolver::STRUMPACK : LinearSolver::SUPERLU);
  };

  // The Schur complement on rank 0.
  const std::unique_ptr<SchurFactorization<double>> solver = make();
  {
    const std::vector<double> S = solver->ReleaseSchur();
    CHECK(S.size() == (Mpi::Root(comm) ? static_cast<std::size_t>(ns) * ns : 0));
    double err = 0.0;
    for (int j = 0; j < ns && S.size() == static_cast<std::size_t>(ns) * ns; j++)
    {
      for (int i = 0; i < ns; i++)
      {
        err =
            std::max(err, std::abs(S[i + static_cast<std::size_t>(ns) * j] - S_ref(i, j)));
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, comm);
    CHECK(err <= 1.0e-12 * S_ref.MaxMaxNorm());
  }

  // Two internal solves in place: A_II^-1 b on the internal variables, 0 on the Schur ones
  // and on the other rows.
  std::vector<mfem::Vector> x(2, mfem::Vector(n_loc));
  for (int i = 0; i < n_loc; i++)
  {
    x[0](i) = std::sin(1.0 + static_cast<double>(row0 + i));
    x[1](i) = std::cos(2.0 * static_cast<double>(row0 + i));
  }
  std::vector<mfem::Vector> ref(2);
  for (int k = 0; k < 2; k++)
  {
    const mfem::Vector g = Gather(x[k], n, row0, comm);
    mfem::Vector b(ni), y(ni);
    for (int i = 0; i < ni; i++)
    {
      b(i) = g(internal[i]);
    }
    A_II_inv.Mult(b, y);
    ref[k].SetSize(n);
    ref[k] = 0.0;
    for (int i = 0; i < ni; i++)
    {
      ref[k](internal[i]) = y(i);
    }
  }
  solver->SolveInternal({&x[0], &x[1]}, {&x[0], &x[1]});
  for (int k = 0; k < 2; k++)
  {
    double err = 0.0;
    for (int i = 0; i < n_loc; i++)
    {
      err = std::max(err, std::abs(x[k](i) - ref[k](static_cast<int>(row0) + i)));
    }
    MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, comm);
    CHECK(err <= 1.0e-12 * ref[k].Normlinf());
  }

  // Two condensations onto the Schur variables, on rank 0: x_S - A_SI A_II^-1 x_I.
  std::vector<mfem::Vector> xc(2, mfem::Vector(n_loc));
  for (int i = 0; i < n_loc; i++)
  {
    xc[0](i) = std::cos(3.0 + static_cast<double>(row0 + i));
    xc[1](i) = std::sin(0.5 * static_cast<double>(row0 + i));
  }
  std::vector<double> g;
  solver->Condense({&xc[0], &xc[1]}, g);
  CHECK(g.size() == (Mpi::Root(comm) ? static_cast<std::size_t>(ns) * 2 : 0));
  for (int k = 0; k < 2; k++)
  {
    const mfem::Vector xg = Gather(xc[k], n, row0, comm);
    mfem::Vector b(ni), y(ni), g_ref(ns);
    for (int i = 0; i < ni; i++)
    {
      b(i) = xg(internal[i]);
    }
    A_II_inv.Mult(b, y);
    A_IS.MultTranspose(y, g_ref);
    double err = 0.0, scale = 0.0;
    for (int i = 0; i < ns; i++)
    {
      g_ref(i) = xg(static_cast<int>(schur_vars[i])) - g_ref(i);
      scale = std::max(scale, std::abs(g_ref(i)));
      if (g.size() == static_cast<std::size_t>(ns) * 2)
      {
        err = std::max(err, std::abs(g[i + static_cast<std::size_t>(ns) * k] - g_ref(i)));
      }
    }
    CHECK(err <= 1.0e-12 * scale);
  }
}

#if defined(MFEM_USE_MUMPS)

namespace
{

// The largest difference of two vectors' local entries over the processes, against their
// largest entry.
template <typename T>
double Difference(const std::vector<T> &a, const std::vector<T> &b, MPI_Comm comm)
{
  double d[2] = {static_cast<double>(a.size() != b.size()), 0.0};
  for (std::size_t i = 0; i < std::min(a.size(), b.size()); i++)
  {
    d[0] = std::max(d[0], std::abs(a[i] - b[i]));
    d[1] = std::max(d[1], std::abs(b[i]));
  }
  MPI_Allreduce(MPI_IN_PLACE, d, 2, MPI_DOUBLE, MPI_MAX, comm);
  return d[0] / std::max(d[1], 1.0e-300);
}

// The entries of a batch of vectors (local, in their order), as a flat vector.
template <typename T, typename V>
std::vector<T> Entries(const std::vector<V> &X)
{
  std::vector<T> e;
  for (const auto &x : X)
  {
    for (int i = 0; i < x.Size(); i++)
    {
      if constexpr (std::is_same_v<T, double>)
      {
        e.push_back(x(i));
      }
      else
      {
        e.push_back(T(x.Real()(i), x.Imag()(i)));
      }
    }
  }
  return e;
}

// The factorization of a system on a subset of the processes against that on all of them:
// its Schur complement on a grid of all the processes (also after a refactor at other
// values) and on rank 0, its internal solves, condensations, and reductions and
// expansions, on a system of rows of neither kind, as in the test above. With empty_last,
// the rows of the last process are all eliminated, none a Schur variable: it gives none,
// its vectors the parent ones still.
template <typename T>
void CheckSubset(int processes, bool empty_last = false)
{
  using VecType = typename SchurFactorization<T>::VecType;
  constexpr bool real = std::is_same_v<T, double>;
  MPI_Comm comm = Mpi::World();
  mfem::Mesh serial = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
  mfem::ParMesh mesh(comm, serial);
  serial.Clear();
  mfem::H1_FECollection fec(2, 2);
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  mfem::ConstantCoefficient one(1.0);
  mfem::ParBilinearForm k(&fes), m(&fes);
  k.AddDomainIntegrator(new mfem::DiffusionIntegrator(one));
  k.AddDomainIntegrator(new mfem::MassIntegrator(one));
  m.AddDomainIntegrator(new mfem::MassIntegrator(one));
  k.Assemble();
  k.Finalize();
  m.Assemble();
  m.Finalize();
  std::unique_ptr<mfem::HypreParMatrix> K(k.ParallelAssemble()), M(m.ParallelAssemble());
  const int n = static_cast<int>(K->GetGlobalNumRows()), n_loc = K->Height();
  HYPRE_BigInt row0 = K->GetRowStarts()[0], last0 = n;
  if (empty_last)
  {
    std::vector<HYPRE_BigInt> starts(Mpi::Size(comm));
    MPI_Allgather(&row0, 1, HYPRE_MPI_BIG_INT, starts.data(), 1, HYPRE_MPI_BIG_INT, comm);
    last0 = starts.back();
  }
  std::vector<HYPRE_BigInt> schur_vars;
  for (int g = n - 1; g >= 0; g--)
  {
    if (g % 5 == 2 && g < last0)
    {
      schur_vars.push_back(g);
    }
  }
  std::vector<char> keep(n_loc);
  for (int i = 0; i < n_loc; i++)
  {
    const HYPRE_BigInt g = row0 + i;
    keep[i] = g < last0 && !(g % 5 != 2 && g % 7 == 3);
  }
  SideSystem side({K.get(), M.get()}, keep);
  const int n_sys = static_cast<int>(side.rows.size()),
            ns = static_cast<int>(schur_vars.size());
  const auto vars = side.Indices(schur_vars);
  std::vector<T> coef = {T(1.0), T(0.0)};
  if constexpr (!real)
  {
    coef[1] = T(0.0, 0.3);
  }
  const auto val = side.Values(coef);
  const BlockCyclicGrid grid(comm, ns, Mpi::Size(comm), 4);
  auto make = [&](bool subset) -> std::unique_ptr<SchurFactorization<T>>
  {
    typename SchurFactorization<T>::Coo coo{side.irn, side.jcn, val};
    SchurOptions options;
    options.type = LinearSolver::MUMPS;
    options.spd = real;
    options.refactor = true;
    options.compression_tol = kBlrTol;
    options.grid = &grid;
    if (subset)
    {
      return std::make_unique<SubsetSchurFactorization<T>>(
          comm, processes, side.n_glob, n_sys, std::move(coo), vars, side.rows, options);
    }
    return MakeSchurFactorization<T>(comm, side.n_glob, n_sys, std::move(coo), vars,
                                     side.rows, options);
  };
  const auto all = make(false), part = make(true);
  CAPTURE(processes, real, ns);
  CHECK(Difference(part->ReleaseSchurBlocks(grid), all->ReleaseSchurBlocks(grid), comm) <=
        1.0e-12);

  // Two vectors, and their internal solves, condensations, and reductions and expansions.
  auto vectors = [&](double phase)
  {
    std::vector<VecType> X(2, VecType(n_loc));
    for (int j = 0; j < 2; j++)
    {
      for (int i = 0; i < n_loc; i++)
      {
        const double x = std::sin(phase + (j + 1.0) * static_cast<double>(row0 + i));
        if constexpr (real)
        {
          X[j](i) = x;
        }
        else
        {
          X[j].Real()(i) = x;
          X[j].Imag()(i) = std::cos(phase - static_cast<double>(row0 + i));
        }
      }
    }
    return X;
  };
  auto pointers = [](std::vector<VecType> &X)
  {
    std::vector<VecType *> p;
    for (auto &x : X)
    {
      p.push_back(&x);
    }
    return p;
  };
  auto const_pointers = [](const std::vector<VecType> &X)
  {
    std::vector<const VecType *> p;
    for (const auto &x : X)
    {
      p.push_back(&x);
    }
    return p;
  };
  {
    const auto X = vectors(0.5);
    std::vector<VecType> Ya(2, VecType(n_loc)), Yp(2, VecType(n_loc));
    all->SolveInternal(const_pointers(X), pointers(Ya));
    part->SolveInternal(const_pointers(X), pointers(Yp));
    CHECK(Difference(Entries<T>(Yp), Entries<T>(Ya), comm) <= 1.0e-12);
    std::vector<T> ga, gp;
    all->Condense(const_pointers(X), ga);
    part->Condense(const_pointers(X), gp);
    CHECK(Difference(gp, ga, comm) <= 1.0e-12);
  }
  {
    const auto B = vectors(1.5);
    std::vector<T> ra, rp;
    all->Reduce(const_pointers(B), ra);
    part->Reduce(const_pointers(B), rp);
    CHECK(Difference(rp, ra, comm) <= 1.0e-12);
    std::vector<VecType> Xa(2, VecType(n_loc)), Xp(2, VecType(n_loc));
    all->Expand(ra, pointers(Xa));
    part->Expand(ra, pointers(Xp));
    CHECK(Difference(Entries<T>(Xp), Entries<T>(Xa), comm) <= 1.0e-12);
  }

  // Refactored at other values, on the grid, then on rank 0 (each release hands the Schur
  // complement over).
  auto refactor = [&]()
  {
    for (auto *f : {all.get(), part.get()})
    {
      auto &v = f->Values();
      for (std::size_t e = 0; e < v.size(); e++)
      {
        v[e] = val[e] * T(2.0);
      }
      f->Refactor();
    }
  };
  refactor();
  CHECK(Difference(part->ReleaseSchurBlocks(grid), all->ReleaseSchurBlocks(grid), comm) <=
        1.0e-12);
  refactor();
  const auto Sp = part->ReleaseSchur(), Sa = all->ReleaseSchur();
  CHECK(Sp.size() == (Mpi::Root(comm) ? static_cast<std::size_t>(ns) * ns : 0));
  CHECK(Difference(Sp, Sa, comm) <= 1.0e-12);
}

}  // namespace

TEST_CASE("A Schur factorization on a subset of the processes is that on all of them",
          "[schursolver][Parallel]")
{
  const int np = Mpi::Size(Mpi::World());
  for (int processes : {1, std::max(1, np - 1)})
  {
    CheckSubset<double>(processes);
    CheckSubset<std::complex<double>>(processes);
    if (np > 1)
    {
      CheckSubset<double>(processes, true);
      CheckSubset<std::complex<double>>(processes, true);
    }
  }
}

#endif

}  // namespace palace
