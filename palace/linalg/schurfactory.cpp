// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "schurfactory.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include "linalg/blockcyclic.hpp"
#include "linalg/directschur.hpp"
#include "linalg/hierarchicalschur.hpp"
#include "linalg/mumpsschur.hpp"
#include "linalg/nesteddissection.hpp"
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

namespace palace
{

namespace
{

bool Built(LinearSolver type)
{
  switch (type)
  {
#if defined(MFEM_USE_STRUMPACK)
    case LinearSolver::STRUMPACK:
      return true;
#endif
#if defined(MFEM_USE_MUMPS)
    case LinearSolver::MUMPS:
      return true;
#endif
#if defined(MFEM_USE_SUPERLU)
    case LinearSolver::SUPERLU:
      return true;
#endif
    default:
      return false;
  }
}

#if defined(MFEM_USE_MUMPS)

// The default leaves of the hierarchical condensation (see SchurOptions): the unknowns of
// at most kLeafElements elements of the system's attributes, on at most about
// kLeafProcesses processes, beyond which MUMPS's partial factorization of a leaf gains
// little.
constexpr long long kLeafElements = 3000000;
constexpr long long kLeafProcesses = 128;

// The tiles of the hierarchical condensation's fronts in block low-rank form, the block
// size of their grids (see EliminateFrontBlr): tiles of 256 leave the panels' updates about
// as few dense flops as tiles of 512, with half the solve of each panel's tile column.
constexpr int kBlrTile = 256;

// The nested dissection of a system's rows (the true DOFs of options.space, or
// options.space_rows) into leaves of at most options.leaf_rows rows (see SchurOptions),
// printed with its time and memory. Collective.
NestedDissectionOrder Dissect(MPI_Comm comm, int n_loc, const std::vector<int> &irn,
                              const std::vector<int> &jcn, const std::vector<int> &rows,
                              const std::vector<HYPRE_BigInt> &schur_vars,
                              const SchurOptions &options)
{
  MFEM_VERIFY(options.space,
              "A nested dissection of a system needs the space of its true DOFs!");
  const auto &space = *options.space;
  const std::vector<int> &dofs = options.space_rows.empty() ? rows : options.space_rows;
  MFEM_VERIFY(static_cast<int>(dofs.size()) == n_loc,
              "A nested dissection of a system needs the true DOF of each local row!");
  const long peak0 = memory_reporting::GetPeakMemory();
  MPI_Barrier(comm);
  const double t0 = MPI_Wtime();
  // The leaves' size: given, or by default the unknowns of kLeafElements elements of the
  // attributes on at most about kLeafProcesses processes for the hierarchical condensation,
  // and kNestedDissectionLeafRows for MUMPS's ordering.
  long long leaf_rows = options.leaf_rows;
  if (leaf_rows == 0 && options.hierarchical)
  {
    // The system's rows of true DOFs, and the elements of its attributes.
    double count[2] = {0.0, 0.0};
    for (int r : dofs)
    {
      count[0] += (r >= 0);
    }
    const auto &mesh = *space.GetParMesh();
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      count[1] += (std::ranges::find(options.attributes, mesh.GetAttribute(e)) !=
                   options.attributes.end());
    }
    Mpi::GlobalSum(2, count, comm);
    leaf_rows = static_cast<long long>(static_cast<double>(kLeafElements) * count[0] /
                                       std::max(count[1], 1.0)) +
                1;
    leaf_rows = std::min(
        leaf_rows, static_cast<long long>(count[0] * kLeafProcesses / Mpi::Size(comm)) + 1);
  }
  else if (leaf_rows == 0)
  {
    leaf_rows = kNestedDissectionLeafRows;
  }
  // The rows of a mesh entity's unknowns ordered together in the leaves, a row of no true
  // DOF (a bordering unknown) alone.
  const auto entity = TrueDofEntities(space);
  std::vector<long long> groups(n_loc);
  for (int r = 0; r < n_loc; r++)
  {
    groups[r] = (dofs[r] >= 0) ? entity[dofs[r]] : -1 - static_cast<long long>(r);
  }
  auto tree = NestedDissection(comm, n_loc, irn, jcn, dofs, *space.Dof_TrueDof_Matrix(),
                               schur_vars, leaf_rows, groups);
  MPI_Barrier(comm);
  const double seconds = MPI_Wtime() - t0;
  double grow[2];
  grow[0] = grow[1] = static_cast<double>(memory_reporting::GetPeakMemory() - peak0);
  Mpi::GlobalMax(1, &grow[0], comm);
  Mpi::GlobalSum(1, &grow[1], comm);
  long long leaves = 0, separators = 0, largest = 0;
  for (std::size_t k = 0; k < tree.size.size(); k++)
  {
    const bool leaf =
        std::ranges::find(tree.parent, static_cast<int>(k)) == tree.parent.end();
    (leaf ? leaves : separators) += tree.size[k];
    largest = leaf ? largest : std::max(largest, tree.size[k]);
  }
  Mpi::Print(comm,
             " Nested dissection of the environment over {:d} processes, into leaves of "
             "at most {:d} unknowns, in {:.1f} s (peak memory per rank +{} max, +{} "
             "avg): {:d} unknowns in the leaves, {:d} in the separators (largest {:d}, at "
             "the root {:d})\n",
             Mpi::Size(comm), leaf_rows, seconds, memory_reporting::FormatBytes(grow[0]),
             memory_reporting::FormatBytes(grow[1] / Mpi::Size(comm)), leaves, separators,
             largest, tree.size.empty() ? 0 : tree.size[0]);
  if (options.hierarchical)
  {
    // Only MUMPS takes the order of the whole system, which rank 0 holds.
    std::vector<int>().swap(tree.perm);
  }
  return tree;
}

#endif

}  // namespace

LinearSolver SchurSolverFor(LinearSolver requested, SchurKind kind, HYPRE_BigInt n_schur,
                            int num_procs)
{
  if (Built(requested))
  {
    return requested;
  }
#if defined(PALACE_WITH_STRUMPACK_SCHUR)
  if (kind == SchurKind::REGION && n_schur <= kRegionStrumpackSchur &&
      num_procs >= kRegionStrumpackProcs)
  {
    return LinearSolver::STRUMPACK;
  }
#else
  MFEM_CONTRACT_VAR(kind);
  MFEM_CONTRACT_VAR(n_schur);
  MFEM_CONTRACT_VAR(num_procs);
#endif
  for (const auto type :
       std::array{LinearSolver::MUMPS, LinearSolver::STRUMPACK, LinearSolver::SUPERLU})
  {
    if (Built(type))
    {
      return type;
    }
  }
  MFEM_ABORT("Substructuring needs a sparse direct solver: STRUMPACK, MUMPS or "
             "SuperLU_DIST!");
  return LinearSolver::DEFAULT;
}

const char *DirectSolverName(LinearSolver type)
{
  switch (type)
  {
    case LinearSolver::STRUMPACK:
      return "STRUMPACK";
    case LinearSolver::MUMPS:
      return "MUMPS";
    default:
      return "SuperLU_DIST";
  }
}

std::string SchurFactorizationName(LinearSolver type)
{
#if defined(PALACE_WITH_STRUMPACK_SCHUR)
  const bool partial = (type != LinearSolver::SUPERLU);
#else
  const bool partial = (type == LinearSolver::MUMPS);
#endif
  return std::string(DirectSolverName(type)) +
         (partial ? " partial factorization" : " factorization");
}

std::string SchurFactorizationName(const SchurOptions &options)
{
  return options.hierarchical ? std::string("MUMPS hierarchical condensation")
                              : SchurFactorizationName(options.type);
}

template <typename T>
std::unique_ptr<SchurFactorization<T>>
MakeSchurFactorization(MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc,
                       typename SchurFactorization<T>::Coo &&coo,
                       const std::vector<HYPRE_BigInt> &schur_vars, std::vector<int> rows,
                       const SchurOptions &options)
{
  MFEM_VERIFY(!options.hierarchical || options.type == LinearSolver::MUMPS,
              "The hierarchical condensation of the environment needs MUMPS!");
  // The compression keeps the tiles of the last rows dense (see HierarchicalSchurSolverT).
  MFEM_VERIFY(options.compression_tol == 0.0 ||
                  std::all_of(schur_vars.end() - options.border, schur_vars.end(),
                              [&](HYPRE_BigInt g) { return g >= n_glob - options.border; }),
              "A compressed condensation needs the bordering rows last among the Schur "
              "variables!");
#if defined(MFEM_USE_MUMPS)
  if (options.type == LinearSolver::MUMPS)
  {
    // MUMPS analyzes a matrix with a Schur complement on its host alone: with a nested
    // dissection, the matrix is ordered in parallel and MUMPS is given the order, or the
    // hierarchical condensation condenses it over the tree instead, with keep for the
    // solves of vectors of the rows.
    std::vector<int> perm;
    if (options.nested_dissection || options.hierarchical)
    {
      auto order =
          options.order ? options.order : std::make_shared<NestedDissectionOrder>();
      auto &tree = *order;
      if (tree.leaf.empty())
      {
        tree = Dissect(comm, n_loc, coo.irn, coo.jcn, rows, schur_vars, options);
      }
      if (options.hierarchical)
      {
        return std::make_unique<HierarchicalSchurSolverT<T>>(
            comm, n_glob, n_loc, std::move(coo), schur_vars, tree,
            (options.compression_tol > 0.0) ? kBlrTile : 64, options.compression_tol,
            options.border, options.keep,
            options.keep ? std::move(rows) : std::vector<int>{}, options.spd);
      }
      perm = tree.perm;
    }
    // Without internal variables, the Schur complement is the matrix itself, which a
    // partial factorization does not take (MUMPS's analysis fails on it):
    // DirectSchurSolverT gives it without a factorization.
    if (n_glob > static_cast<HYPRE_BigInt>(schur_vars.size()))
    {
      const auto *grid = options.grid;
      return std::make_unique<MumpsSchurSolverT<T>>(
          comm, n_glob, n_loc, std::move(coo), schur_vars, options.compression_tol,
          options.refactor, options.spd, std::move(rows), options.ordering,
          grid ? grid->BlockSize() : 64, grid ? grid->NumProcessRows() : 0,
          grid ? grid->NumProcessCols() : 0, !options.keep, std::move(perm));
    }
  }
#endif
  return std::make_unique<DirectSchurSolverT<T>>(comm, n_glob, n_loc, std::move(coo),
                                                 schur_vars, std::move(rows), options.type,
                                                 options.ordering);
}

template std::unique_ptr<SchurFactorization<double>> MakeSchurFactorization<double>(
    MPI_Comm, HYPRE_BigInt, int, SchurFactorization<double>::Coo &&,
    const std::vector<HYPRE_BigInt> &, std::vector<int>, const SchurOptions &);
template std::unique_ptr<SchurFactorization<std::complex<double>>>
MakeSchurFactorization<std::complex<double>>(
    MPI_Comm, HYPRE_BigInt, int, SchurFactorization<std::complex<double>>::Coo &&,
    const std::vector<HYPRE_BigInt> &, std::vector<int>, const SchurOptions &);

}  // namespace palace
