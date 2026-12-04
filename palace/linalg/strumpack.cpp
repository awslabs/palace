// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "strumpack.hpp"

#include <type_traits>

#if defined(MFEM_USE_STRUMPACK)

#include <algorithm>
#include <complex>
#include <functional>
#include <string_view>
#include <vector>
#include <StrumpackConfig.hpp>
#include <StrumpackSparseSolverMPIDist.hpp>
#include "utils/communication.hpp"

namespace palace
{

namespace
{

strumpack::CompressionType GetCompressionType(SparseCompression type)
{
  switch (type)
  {
    case SparseCompression::HSS:
      return strumpack::CompressionType::HSS;
    case SparseCompression::BLR:
      return strumpack::CompressionType::BLR;
    case SparseCompression::HODLR:
      return strumpack::CompressionType::HODLR;
    case SparseCompression::ZFP:
      return strumpack::CompressionType::LOSSY;
    case SparseCompression::BLR_HODLR:
      return strumpack::CompressionType::BLR_HODLR;
      break;
    case SparseCompression::ZFP_BLR_HODLR:
      return strumpack::CompressionType::ZFP_BLR_HODLR;
      break;
    case SparseCompression::NONE:
      return strumpack::CompressionType::NONE;
  }
  return strumpack::CompressionType::NONE;  // For compiler warning
}

// Column ordering. The default is parallel nested dissection (PT-Scotch distributed
// separators on at most 256 processes, METIS for the subgraph of each process; see
// extern/patch/STRUMPACK/patch_ptscotch_ordering.diff) instead of METIS on a single
// process, whose time grows with the matrix size while the other processes wait. Small
// matrices on few processes, such as those of the wave port mode problems, which are
// factorized at each exact port solve, are ordered faster by METIS.
strumpack::ReorderingStrategy GetReordering(SymbolicFactorization reorder, MPI_Comm comm,
                                            HYPRE_BigInt glob_n)
{
  switch (reorder)
  {
    case SymbolicFactorization::SCOTCH:
      return strumpack::ReorderingStrategy::SCOTCH;
    case SymbolicFactorization::PTSCOTCH:
      return strumpack::ReorderingStrategy::PTSCOTCH;
    case SymbolicFactorization::AMD:
      return strumpack::ReorderingStrategy::AMD;
    case SymbolicFactorization::RCM:
      return strumpack::ReorderingStrategy::RCM;
    case SymbolicFactorization::PARTITION:
#if defined(STRUMPACK_HAS_PARTITION_ORDERING)
      // Nested dissection along the distribution of the rows over the processes (the mesh
      // partition): no graph is gathered or partitioned. Meant for partitions whose
      // numbering is hierarchical (recursive bisection, space-filling curves).
      if (Mpi::Size(comm) > 1)
      {
        return strumpack::ReorderingStrategy::PARTITION;
      }
#endif
      break;
    case SymbolicFactorization::METIS:
    case SymbolicFactorization::DEFAULT:
    case SymbolicFactorization::PORD:
      break;
  }
#if defined(STRUMPACK_USE_PTSCOTCH)
  if (reorder != SymbolicFactorization::METIS && Mpi::Size(comm) > 1 && glob_n >= 50000)
  {
    return strumpack::ReorderingStrategy::PTSCOTCH;
  }
#endif
  return strumpack::ReorderingStrategy::METIS;
}

}  // namespace

template <typename StrumpackSolverType>
StrumpackSolverBase<StrumpackSolverType>::StrumpackSolverBase(
    MPI_Comm comm, SymbolicFactorization reorder, SparseCompression compression,
    double lr_tol, int butterfly_l, int lossy_prec, bool reorder_reuse,
    bool selective_inversion, int print)
  : StrumpackSolverType(comm), comm(comm),
    default_reorder(reorder == SymbolicFactorization::DEFAULT)
{
  // Configure the solver.
  this->SetPrintFactorStatistics(print > 1);
  this->SetPrintSolveStatistics(print > 1);
  this->SetKrylovSolver(strumpack::KrylovSolver::DIRECT);  // Always as a preconditioner or
                                                           // direct solver
  this->SetMatching(strumpack::MatchingJob::NONE);
  if (!default_reorder)
  {
    this->SetReorderingStrategy(GetReordering(reorder, comm, 0));
  }
  this->SetReorderingReuse(
      reorder_reuse);  // If true repeated calls use same sparsity pattern

  // Configure compression.
  this->SetCompression(GetCompressionType(compression));
  switch (compression)
  {
    case SparseCompression::ZFP:
      if (lossy_prec <= 0)
      {
        this->SetCompression(strumpack::CompressionType::LOSSLESS);
      }
      else
      {
        this->SetCompressionLossyPrecision(lossy_prec);
      }
      break;
    case SparseCompression::ZFP_BLR_HODLR:
      this->SetCompressionLossyPrecision(lossy_prec);
    case SparseCompression::HODLR:
    case SparseCompression::BLR_HODLR:
      this->SetCompressionButterflyLevels(butterfly_l);
    case SparseCompression::HSS:
    case SparseCompression::BLR:
      this->SetCompressionRelTol(lr_tol);
      break;
    case SparseCompression::NONE:
      break;
  }
  // if (mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
  // {
  //   this->EnableGPU();  // XX TODO: GPU support disabled for now
  // }
  // else
  {
    this->DisableGPU();
  }

  if constexpr (std::is_same_v<StrumpackSolverType, mfem::STRUMPACKSolver>)
  {
    // The solve phase is applied once per Krylov iteration and is bound by the slowest
    // process: map the elimination tree to processes by factor memory (what the solve
    // reads) rather than by factorization flops.
    this->solver_->options().set_proportional_mapping(
        strumpack::ProportionalMapping::FACTOR_MEMORY);
#if defined(STRUMPACK_HAS_SELECTIVE_INVERSION)
    // Store the inverses of the distributed separator blocks so that the distributed
    // triangular solves become matrix products (latency bound at scale); ill-conditioned
    // blocks keep their triangular solves.
    if (selective_inversion)
    {
      this->solver_->options().enable_selective_inversion();
    }
#endif
  }
}

template <typename StrumpackSolverType>
void StrumpackSolverBase<StrumpackSolverType>::SetOperator(const Operator &op)
{
  // Convert the input operator to a distributed STRUMPACK matrix. This is very similar to
  // the MFEM's STRUMPACKRowLocMatrix from a HypreParMatrix but avoids using the
  // communicator from the Hypre matrix in the case that the solver is constructed on a
  // different communicator. The sparsity pattern is not declared symmetric: hypre's
  // parallel matrix products can store explicit zeros without their transposes on small
  // partitions, and STRUMPACK then orders and builds its elimination tree from an
  // unsymmetric graph, which fails or hangs. STRUMPACK symmetrizes the pattern instead,
  // which adds no entries when it is already symmetric.
  const auto *hA = dynamic_cast<const mfem::HypreParMatrix *>(&op);
  MFEM_VERIFY(hA && hA->GetGlobalNumRows() == hA->GetGlobalNumCols(),
              "StrumpackSolver requires a square HypreParMatrix operator!");
  auto *parcsr = (hypre_ParCSRMatrix *)const_cast<mfem::HypreParMatrix &>(*hA);
  hypre_CSRMatrix *csr = hypre_MergeDiagAndOffd(parcsr);
  hypre_CSRMatrixMigrate(csr, HYPRE_MEMORY_HOST);

  // Create the STRUMPACKRowLocMatrix by taking the internal data from a hypre_CSRMatrix.
  HYPRE_BigInt glob_n = hypre_ParCSRMatrixGlobalNumRows(parcsr);
  HYPRE_BigInt first_row = hypre_ParCSRMatrixFirstRowIndex(parcsr);
  HYPRE_Int n_loc = hypre_CSRMatrixNumRows(csr);
  HYPRE_Int *I = hypre_CSRMatrixI(csr);
  HYPRE_BigInt *J = hypre_CSRMatrixBigJ(csr);
  double *data = hypre_CSRMatrixData(csr);

  // Safe to delete the matrix since STRUMPACK copies it on input. Also clean up the Hypre
  // data structure once we are done with it.
#if !defined(HYPRE_BIGINT)
  mfem::STRUMPACKRowLocMatrix A(comm, n_loc, first_row, glob_n, glob_n, I, J, data, false);
#else
  int n_loc_int = static_cast<int>(n_loc);
  MFEM_ASSERT(n_loc == (HYPRE_Int)n_loc_int,
              "Overflow error for local sparse matrix size!");
  mfem::Array<int> II(n_loc_int + 1);
  for (int i = 0; i <= n_loc_int; i++)
  {
    II[i] = static_cast<int>(I[i]);
    MFEM_ASSERT(I[i] == (HYPRE_Int)II[i], "Overflow error for local sparse matrix index!");
  }
  mfem::STRUMPACKRowLocMatrix A(comm, n_loc_int, first_row, glob_n, glob_n, II.HostRead(),
                                J, data, false);
#endif
  if (default_reorder)
  {
    this->SetReorderingStrategy(
        GetReordering(SymbolicFactorization::DEFAULT, comm, glob_n));
  }
  StrumpackSolverType::SetOperator(A);
  hypre_CSRMatrixDestroy(csr);
}

template <typename StrumpackSolverType>
void StrumpackSolverBase<StrumpackSolverType>::SetReorderReuse(bool reorder_reuse)
{
  StrumpackSolverType::SetReorderingReuse(
      reorder_reuse);  // If true repeated calls use same sparsity pattern
}

template class StrumpackSolverBase<mfem::STRUMPACKSolver>;
template class StrumpackSolverBase<mfem::STRUMPACKMixedPrecisionSolver>;

namespace
{

// Merged (diagonal and off-diagonal blocks, global column indices) rows of a parallel
// matrix on the host.
struct MergedRows
{
  hypre_CSRMatrix *csr;
  MergedRows(const mfem::HypreParMatrix &A)
  {
    csr =
        hypre_MergeDiagAndOffd((hypre_ParCSRMatrix *)const_cast<mfem::HypreParMatrix &>(A));
    hypre_CSRMatrixMigrate(csr, HYPRE_MEMORY_HOST);
  }
  ~MergedRows() { hypre_CSRMatrixDestroy(csr); }
};

}  // namespace

struct StrumpackComplexSolver::Impl
{
  strumpack::SparseSolverMPIDist<std::complex<double>, HYPRE_BigInt> solver;
  std::size_t pattern = 0;
  bool reordered = false;
  mutable std::vector<std::complex<double>> b, x;
  Impl(MPI_Comm comm) : solver(comm, false) {}
};

StrumpackComplexSolver::StrumpackComplexSolver(MPI_Comm comm, SymbolicFactorization reorder,
                                               bool reorder_reuse, bool selective_inversion,
                                               int print)
  : impl(std::make_unique<Impl>(comm)), comm(comm), reorder_reuse(reorder_reuse)
{
  // Same configuration as the real-valued solver (without compression).
  auto &opts = impl->solver.options();
  opts.set_verbose(print > 1);
  opts.set_Krylov_solver(strumpack::KrylovSolver::DIRECT);
  opts.set_matching(strumpack::MatchingJob::NONE);
  opts.set_reordering_method(GetReordering(reorder, comm, 0));
  opts.set_compression(strumpack::CompressionType::NONE);
  opts.set_proportional_mapping(strumpack::ProportionalMapping::FACTOR_MEMORY);
#if defined(STRUMPACK_HAS_SELECTIVE_INVERSION)
  if (selective_inversion)
  {
    opts.enable_selective_inversion();
  }
#endif
  opts.disable_gpu();
  default_reorder = (reorder == SymbolicFactorization::DEFAULT);
}

StrumpackComplexSolver::~StrumpackComplexSolver() = default;

void StrumpackComplexSolver::SetOperator(const mfem::HypreParMatrix *Ar,
                                         const mfem::HypreParMatrix *Ai,
                                         mfem::Solver *real_solver)
{
  // Rows of Ar + i Ai (either part can be missing) with sorted global column indices. As
  // for the real-valued solver, the sparsity pattern is not declared symmetric.
  MFEM_VERIFY(Ar || Ai, "Empty operator for StrumpackComplexSolver!");
  std::vector<HYPRE_BigInt> I, J;
  std::vector<std::complex<double>> V;
  {
    using Entry = std::pair<HYPRE_BigInt, std::complex<double>>;
    const std::unique_ptr<MergedRows> rows[2] = {
        Ar ? std::make_unique<MergedRows>(*Ar) : nullptr,
        Ai ? std::make_unique<MergedRows>(*Ai) : nullptr};
    const int n = hypre_CSRMatrixNumRows(rows[Ar ? 0 : 1]->csr);
    I.assign(n + 1, 0);
    std::vector<Entry> row;
    for (int i = 0; i < n; i++)
    {
      row.clear();
      for (int part = 0; part < 2; part++)
      {
        if (!rows[part])
        {
          continue;
        }
        const auto *csr = rows[part]->csr;
        for (auto k = hypre_CSRMatrixI(csr)[i]; k < hypre_CSRMatrixI(csr)[i + 1]; k++)
        {
          const double v = hypre_CSRMatrixData(csr)[k];
          row.emplace_back(hypre_CSRMatrixBigJ(csr)[k], (part == 0)
                                                            ? std::complex<double>(v)
                                                            : std::complex<double>(0.0, v));
        }
      }
      std::sort(row.begin(), row.end(),
                [](const Entry &a, const Entry &b) { return a.first < b.first; });
      for (const auto &[j, v] : row)
      {
        if (static_cast<HYPRE_BigInt>(J.size()) > I[i] && J.back() == j)
        {
          V.back() += v;
        }
        else
        {
          J.push_back(j);
          V.push_back(v);
        }
      }
      I[i + 1] = J.size();
    }
  }
  const int size = Mpi::Size(comm);
  const HYPRE_BigInt n_loc = I.size() - 1;
  std::vector<HYPRE_BigInt> starts(size + 1, 0);
  MPI_Allgather(&n_loc, 1, HYPRE_MPI_BIG_INT, starts.data() + 1, 1, HYPRE_MPI_BIG_INT,
                comm);
  for (int p = 0; p < size; p++)
  {
    starts[p + 1] += starts[p];
  }

  // The column ordering of the previous matrix is reused for the same sparsity pattern.
  std::hash<std::string_view> hash;
  const std::size_t pattern =
      hash({reinterpret_cast<const char *>(J.data()), J.size() * sizeof(HYPRE_BigInt)}) ^
      (hash({reinterpret_cast<const char *>(I.data()), I.size() * sizeof(HYPRE_BigInt)})
       << 1);
  int reuse = (reorder_reuse && impl->reordered && pattern == impl->pattern);
  Mpi::GlobalMin(1, &reuse, comm);
  impl->pattern = pattern;
  auto &solver = impl->solver;
  int failed;
  if (reuse)
  {
    solver.update_matrix_values(n_loc, I.data(), J.data(), V.data(), starts.data(), false);
  }
  else
  {
    if (default_reorder)
    {
      solver.options().set_reordering_method(
          GetReordering(SymbolicFactorization::DEFAULT, comm, starts[size]));
    }
    solver.set_distributed_csr_matrix(n_loc, I.data(), J.data(), V.data(), starts.data(),
                                      false);
    // The ordering of a real-valued solver for the same sparsity pattern is moved to this
    // solver (STRUMPACK checks the pattern and computes a new ordering if it differs).
    auto *real = dynamic_cast<StrumpackSolver *>(real_solver);
#if defined(STRUMPACK_HAS_REORDER_FROM)
    failed = ((real ? solver.reorder_from(*real->GetSolver()) : solver.reorder()) !=
              strumpack::ReturnCode::SUCCESS);
#else
    failed = (real && false) || (solver.reorder() != strumpack::ReturnCode::SUCCESS);
#endif
    Mpi::GlobalMax(1, &failed, comm);
    MFEM_VERIFY(!failed, "STRUMPACK column ordering of the complex-valued matrix failed!");
    impl->reordered = true;
  }
  failed = (solver.factor() != strumpack::ReturnCode::SUCCESS);
  Mpi::GlobalMax(1, &failed, comm);
  MFEM_VERIFY(!failed, "STRUMPACK factorization of the complex-valued matrix failed!");
  impl->b.resize(n_loc);
  impl->x.resize(n_loc);
}

void StrumpackComplexSolver::Mult(const ComplexVector &x, ComplexVector &y) const
{
  auto &b = impl->b, &s = impl->x;
  const int n = static_cast<int>(b.size());
  const double *xr = x.Real().HostRead(), *xi = x.Imag().HostRead();
  for (int i = 0; i < n; i++)
  {
    b[i] = {xr[i], xi[i]};
  }
  impl->solver.solve(b.data(), s.data());
  double *yr = y.Real().HostWrite(), *yi = y.Imag().HostWrite();
  for (int i = 0; i < n; i++)
  {
    yr[i] = s[i].real();
    yi[i] = s[i].imag();
  }
}

}  // namespace palace

#endif
