// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "strumpack.hpp"

#if defined(MFEM_USE_STRUMPACK)

#include <complex>
#include <cstdlib>
#include <string>
#include <type_traits>
#include "utils/communication.hpp"
#include "utils/enum_string.hpp"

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

}  // namespace

int ConfigureStrumpackLabSwitches(int butterfly_l)
{
  const int lab = butterfly_l / 1000;
  if (lab <= 0)
  {
    return butterfly_l;
  }
  MFEM_VERIFY(lab < 65536, "The thousands of \"STRUMPACKButterflyLevels\" ("
                               << lab << ") have a lab value which is not assigned!");
  // The STRUMPACK lab patches read environment variables, at every ordering and symbolic
  // factorization or once per process at their first use. They are set here on every
  // process of the solver, before its first ordering, and stay set for the run.
  std::string acting;
  auto Set = [&acting](const char *name, const char *value, const char *what)
  {
    setenv(name, value, 1);
    acting += acting.empty() ? "" : ", ";
    acting += what;
  };
  if (lab & 1)
  {
    Set("STRUMPACK_PTS1_STATS", "1", "tree statistics lines");
  }
  if (lab & 2)
  {
    // With the log line of the pts-lab2 build, kept as it was.
    Set("STRUMPACK_LAB_STATS", "1", "statistics lines");
    Mpi::Print(" LAB pts-lab2: this STRUMPACK solver object prints the statistics lines "
               "(#LAB4, #LAB4T, #LAB4P)\n");
  }
  if (lab & 4)
  {
    Set("STRUMPACK_PTS1_SHARED", "1", "permutation once per node");
  }
  if (lab & 8)
  {
    Set("STRUMPACK_PTS1_SEP_ORDER", "hash", "separator rows in the mixed order");
  }
  if (lab & 16)
  {
    Set("STRUMPACK_PTS1_HYBRID", "1", "hybrid (tree recursion below PT-Scotch)");
  }
  if (lab & 32)
  {
    Set("STRUMPACK_PTS1_HYBRID_ROWS", "40000", "hybrid row threshold 40000");
  }
  if (lab & 64)
  {
    Set("STRUMPACK_PTS1_KEEP_ROWS", "1", "subtree exchange");
  }
  if (lab & 128)
  {
    Set("STRUMPACK_PTS1_BAL", "0.1", "PT-Scotch imbalance 10%");
  }
  switch ((lab / 256) & 3)
  {
    case 1:
      Set("STRUMPACK_PTSCOTCH_NPROCS", "512", "at most 512 PT-Scotch processes");
      break;
    case 2:
      Set("STRUMPACK_PTSCOTCH_NPROCS", "1024", "at most 1024 PT-Scotch processes");
      break;
    case 3:
      Set("STRUMPACK_PTSCOTCH_NPROCS", "1000000000", "PT-Scotch on all processes");
      break;
    default:
      break;
  }
  if (lab & 1024)
  {
    Set("STRUMPACK_PTS1_BAL", "0.05", "PT-Scotch imbalance 5%");
    Set("STRUMPACK_PTS1_UFACTOR", "50", "hybrid METIS separator imbalance 5%");
    Set("STRUMPACK_PTS1_LEAFMAP", "1", "every leaf on one process");
  }
  // The setup changes (strumpack_setup_changes.diff): they act with every ordering.
  if (lab & 2048)
  {
    Set("STRUMPACK_SETUP_LEAF_GATHER", "1", "leaf orderings to the node leaders in chunks");
  }
  if (lab & 4096)
  {
    Set("STRUMPACK_SETUP_SUBTREE", "1", "leaf trees sent per process");
  }
  if (lab & 8192)
  {
    Set("STRUMPACK_SETUP_NOWAIT", "1", "mapping sends not waited for");
  }
  if (lab & 16384)
  {
    Set("STRUMPACK_SETUP_LAZY_BLACS", "1", "BLACS contexts on demand");
  }
  if (lab & 32768)
  {
    Set("STRUMPACK_SETUP_STATS", "1", "setup statistics lines");
  }
  Mpi::Print(" LAB pts-lab3: STRUMPACK lab switches {:d} for this solver object: {}{}\n",
             lab, acting.empty() ? "none" : acting,
             (lab & 2044) ? " (ordering switches act with \"ColumnOrdering\": \"PTScotch\")"
                          : " (no ordering switch)");
  return butterfly_l % 1000;
}

int ConfigureStrumpackLabSwitchesSecondKey(int lossy_prec)
{
  const int lab = lossy_prec / 1000;
  if (lab <= 0)
  {
    return lossy_prec;
  }
  MFEM_VERIFY(lab < 65536, "The thousands of \"STRUMPACKLossyPrecision\" ("
                               << lab << ") have a lab value which is not assigned!");
  MFEM_VERIFY((lab & 6) != 6, "The lab values 2 and 4 of \"STRUMPACKLossyPrecision\" "
                              "exclude each other!");
  MFEM_VERIFY((lab & 96) != 96, "The lab values 32 and 64 of \"STRUMPACKLossyPrecision\" "
                                "exclude each other!");
  MFEM_VERIFY((lab & 6144) != 6144,
              "The lab values 2048 and 4096 of \"STRUMPACKLossyPrecision\" exclude each "
              "other!");
  std::string acting;
  auto Set = [&acting](const char *name, const char *value, const char *what)
  {
    setenv(name, value, 1);
    acting += acting.empty() ? "" : ", ";
    acting += what;
  };
  if (lab & 1)
  {
    Set("STRUMPACK_MTB_ISOLATED", "1",
        "rows without off-diagonal entries dealt to the leaves (tree-parallel METIS)");
  }
  if (lab & 2)
  {
    Set("STRUMPACK_ISO_FRONTS", "8",
        "fronts of at most 8 rows without off-diagonal entries");
  }
  if (lab & 4)
  {
    Set("STRUMPACK_ISO_FRONTS", "1", "one front per row without off-diagonal entries");
  }
  if (lab & 8)
  {
    Set("STRUMPACK_SOLVE_PROF", "1", "solve profile lines");
  }
  if (lab & 16)
  {
    // Nothing to set: see GetStrumpackLabSelectiveInversion.
    acting += acting.empty() ? "" : ", ";
    acting += "selective inversion of the coarse solvers flipped";
  }
  if (lab & 32)
  {
    Set("STRUMPACK_MAPPING_SEQ_LIMIT", "1", "mapping limit 1");
  }
  if (lab & 64)
  {
    Set("STRUMPACK_MAPPING_SEQ_LIMIT", "1.15", "mapping limit 1.15");
  }
  if (lab & 128)
  {
    // Nothing to set: see ConfigurePreconditionerSolver.
    acting += acting.empty() ? "" : ", ";
    acting += "eliminated unknowns not given to the direct solver";
  }
  if (lab & 256)
  {
    Set("STRUMPACK_SOLVE_GEMV", "1", "matrix-vector update products (one column)");
  }
  if (lab & 512)
  {
    Set("STRUMPACK_SOLVE_KEEP", "1", "work arrays of the sequential solve kept");
  }
  // The remedies for small connected components (strumpack_forest_lab.diff,
  // strumpack_solve_balance_lab.diff) and the solve kernels
  // (strumpack_solve_kernels_lab.diff).
  if (lab & 1024)
  {
    Set("STRUMPACK_FOREST", "1", "small connected components below the leaves");
  }
  if (lab & 2048)
  {
    Set("STRUMPACK_PM_FRONT_COST", "1000", "mapping cost per front 1000");
  }
  if (lab & 4096)
  {
    Set("STRUMPACK_PM_FRONT_COST", "4000", "mapping cost per front 4000");
  }
  if (lab & 8192)
  {
    Set("STRUMPACK_PM_MINMAX", "1", "mapping split by the larger work per process");
  }
  if (lab & 16384)
  {
    Set("STRUMPACK_PM_DP", "16",
        "mapping split by the largest work of a process (16 processes)");
  }
  if (lab & 32768)
  {
    Set("STRUMPACK_SOLVE_KERNELS", "1", "solve kernels for 2 to 4 columns");
  }
  Mpi::Print(" LAB pts-lab4: STRUMPACK lab switches of the second key {:d} for this solver "
             "object: {}\n",
             lab, acting);
  return lossy_prec % 1000;
}

bool GetStrumpackLabSelectiveInversion(bool selective_inversion, int lossy_prec)
{
  if (!((lossy_prec / 1000) & 16))
  {
    return selective_inversion;
  }
  Mpi::Print(" LAB pts-lab4: selective inversion of this STRUMPACK coarse solver object "
             "flipped: {}\n",
             selective_inversion ? "off" : "on");
  return !selective_inversion;
}

template <typename ScalarType>
void ConfigureStrumpackCompression(strumpack::SPOptions<ScalarType> &opts,
                                   SparseCompression compression, double lr_tol,
                                   int butterfly_l, int lossy_prec)
{
  // LAB, not for a pull request: a "STRUMPACKButterflyLevels" of 1000 or more carries lab
  // switches in its thousands (see ConfigureStrumpackLabSwitches); the rest is the number
  // of butterfly levels. The same for "STRUMPACKLossyPrecision" (see
  // ConfigureStrumpackLabSwitchesSecondKey); the rest is the precision.
  butterfly_l = ConfigureStrumpackLabSwitches(butterfly_l);
  lossy_prec = ConfigureStrumpackLabSwitchesSecondKey(lossy_prec);
  opts.set_compression(GetCompressionType(compression));
  switch (compression)
  {
    case SparseCompression::ZFP:
      if (lossy_prec <= 0)
      {
        opts.set_compression(strumpack::CompressionType::LOSSLESS);
      }
      else
      {
        opts.set_lossy_precision(lossy_prec);
      }
      break;
    case SparseCompression::ZFP_BLR_HODLR:
      opts.set_lossy_precision(lossy_prec);
    case SparseCompression::HODLR:
    case SparseCompression::BLR_HODLR:
      opts.HODLR_options().set_butterfly_levels(butterfly_l);
    case SparseCompression::HSS:
    case SparseCompression::BLR:
      opts.set_compression_rel_tol(lr_tol);
      break;
    case SparseCompression::NONE:
      break;
  }
}

template void ConfigureStrumpackCompression(strumpack::SPOptions<double> &,
                                            SparseCompression, double, int, int);
template void ConfigureStrumpackCompression(strumpack::SPOptions<std::complex<double>> &,
                                            SparseCompression, double, int, int);

template <typename StrumpackSolverType>
StrumpackSolverBase<StrumpackSolverType>::StrumpackSolverBase(
    MPI_Comm comm, SymbolicFactorization reorder, SparseCompression compression,
    double lr_tol, int butterfly_l, int lossy_prec, bool reorder_reuse, int print,
    bool factor_size_mapping, bool selective_inversion)
  : StrumpackSolverType(comm), comm(comm)
{
  // Configure the solver.
  this->SetPrintFactorStatistics(print > 1);
  this->SetPrintSolveStatistics(print > 1);
  this->SetKrylovSolver(strumpack::KrylovSolver::DIRECT);  // Always as a preconditioner or
                                                           // direct solver
  this->SetMatching(strumpack::MatchingJob::NONE);
  switch (reorder)
  {
    case SymbolicFactorization::METIS:
      this->SetReorderingStrategy(strumpack::ReorderingStrategy::METIS);
      // this->SetReorderingStrategy(strumpack::ReorderingStrategy::AND);
      break;
    case SymbolicFactorization::PARMETIS:
      this->SetReorderingStrategy(strumpack::ReorderingStrategy::PARMETIS);
      break;
    case SymbolicFactorization::SCOTCH:
      this->SetReorderingStrategy(strumpack::ReorderingStrategy::SCOTCH);
      break;
    case SymbolicFactorization::PTSCOTCH:
      ConfigureStrumpackPTScotch();
      this->SetReorderingStrategy(strumpack::ReorderingStrategy::PTSCOTCH);
      break;
    case SymbolicFactorization::AMD:
      this->SetReorderingStrategy(strumpack::ReorderingStrategy::AMD);
      // this->SetReorderingStrategy(strumpack::ReorderingStrategy::MMD);
      break;
    case SymbolicFactorization::RCM:
      this->SetReorderingStrategy(strumpack::ReorderingStrategy::RCM);
    case SymbolicFactorization::PORD:
    case SymbolicFactorization::DEFAULT:
      // Should have good default.
      break;
  }
  // LAB (pts-lab2): "Default" is the tree-parallel METIS ordering in the real-valued solver
  // (see GetStrumpackCoarseDefaultReordering); the mixed precision solver keeps main's.
  // One line per solver object names the ordering asked for (for the mixed precision
  // solver, that of its single precision solver, which computes the ordering).
  if constexpr (std::is_same_v<StrumpackSolverType, mfem::STRUMPACKSolver>)
  {
    if (reorder == SymbolicFactorization::DEFAULT)
    {
      this->SetReorderingStrategy(GetStrumpackCoarseDefaultReordering());
    }
    Mpi::Print(comm,
               " LAB pts-lab2: STRUMPACK solver object (real), \"ColumnOrdering\": \"{}\", "
               "ordering asked for: {}\n",
               ToString(reorder),
               strumpack::get_name(this->solver_->options().reordering_method()));
  }
  else
  {
    Mpi::Print(
        comm,
        " LAB pts-lab2: STRUMPACK solver object (mixed precision), \"ColumnOrdering\": "
        "\"{}\", ordering asked for: {}\n",
        ToString(reorder),
        strumpack::get_name(this->solver_->solver().options().reordering_method()));
  }
  this->SetReorderingReuse(
      reorder_reuse);  // If true repeated calls use same sparsity pattern

  // Configure compression.
  ConfigureStrumpackCompression(this->solver_->options(), compression, lr_tol, butterfly_l,
                                lossy_prec);

  // Store the permutation once per node. The mixed precision solver computes the ordering
  // in its single precision solver, which has its own options.
  if constexpr (std::is_same_v<StrumpackSolverType, mfem::STRUMPACKMixedPrecisionSolver>)
  {
    EnableStrumpackSharedPermutation(this->solver_->solver().options());
  }
  else
  {
    EnableStrumpackSharedPermutation(this->solver_->options());

    // Map the elimination tree by factor size (the mixed precision solver keeps the
    // STRUMPACK default).
    if (factor_size_mapping)
    {
      SetStrumpackFactorSizeMapping(this->solver_->options());
    }
  }

  // Selective inversion of the distributed fronts. Never for the mixed precision solver:
  // the inverted factors of its single precision factorization would not be accurate
  // enough with the condition number limit which Palace sets.
  if constexpr (std::is_same_v<StrumpackSolverType, mfem::STRUMPACKSolver>)
  {
    if (selective_inversion)
    {
      EnableStrumpackSelectiveInversion(this->solver_->options());
    }
  }
  // if (mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
  // {
  //   this->EnableGPU();  // XX TODO: GPU support disabled for now
  // }
  // else
  {
    this->DisableGPU();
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

}  // namespace palace

#endif
