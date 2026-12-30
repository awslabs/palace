// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "cudsscomplex.hpp"

#if defined(MFEM_USE_CUDSS)

#include <algorithm>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <vector>
#include <cudss.h>
#include "linalg/complexcsr.hpp"
#include "utils/communication.hpp"

#define PalaceCuDSSCall(expr)                                                           \
  do                                                                                    \
  {                                                                                     \
    const cudssStatus_t status_ = (expr);                                               \
    MFEM_VERIFY(status_ == CUDSS_STATUS_SUCCESS,                                        \
                "cuDSS call " #expr " failed with status " << static_cast<int>(status_) \
                                                           << "!");                     \
  } while (0)

namespace palace
{

namespace
{

#if CUDSS_VERSION >= 800
constexpr auto CUDSS_INDEX_TYPE = CUDSS_R_32I;
constexpr auto CUDSS_VALUE_TYPE = CUDSS_C_64F;
#else
constexpr auto CUDSS_INDEX_TYPE = CUDA_R_32I;
constexpr auto CUDSS_VALUE_TYPE = CUDA_C_64F;
#endif

// Device buffer which grows to the largest size requested.
struct DeviceBuffer
{
  void *ptr = nullptr;
  std::size_t bytes = 0;

  DeviceBuffer() = default;
  DeviceBuffer(const DeviceBuffer &) = delete;
  DeviceBuffer &operator=(const DeviceBuffer &) = delete;
  ~DeviceBuffer()
  {
    if (ptr)
    {
      mfem::CuMemFree(ptr);
    }
  }

  void Reserve(std::size_t n)
  {
    n = std::max<std::size_t>(n, 1);
    if (n > bytes)
    {
      if (ptr)
      {
        mfem::CuMemFree(ptr);
      }
      mfem::CuMemAlloc(&ptr, n);
      bytes = n;
    }
  }

  template <typename T>
  void CopyFrom(const std::vector<T> &v)
  {
    Reserve(v.size() * sizeof(T));
    if (!v.empty())
    {
      mfem::CuMemcpyHtoD(ptr, v.data(), v.size() * sizeof(T));
    }
  }
};

}  // namespace

struct CuDSSComplexSolver::Data
{
  cudssHandle_t handle = nullptr;
  cudssConfig_t config = nullptr;
  cudssData_t solver_data = nullptr;
  cudssMatrix_t A = nullptr, X = nullptr, B = nullptr;
  MPI_Comm comm = MPI_COMM_NULL;

  // Device copies of the local rows of the matrix in CSR format with global column indices,
  // and of the local entries of the right-hand side and solution.
  DeviceBuffer I, J, V, x, b;
  int n_loc = 0;

  // Host copy of the right-hand side and solution, for vectors which are not on the device.
  std::vector<std::complex<double>> host;

  // Hash of the sparsity pattern of the factored matrix, for the reuse of the analysis.
  std::size_t pattern = 0;

  // No status checks, since these also run in the destructor.
  void DestroyMatrices()
  {
    for (auto *M : {&A, &X, &B})
    {
      if (*M)
      {
        cudssMatrixDestroy(*M);
        *M = nullptr;
      }
    }
  }

  void DestroySolverData()
  {
    if (solver_data)
    {
      cudssDataDestroy(handle, solver_data);
      solver_data = nullptr;
    }
  }

  ~Data()
  {
    MFEM_STREAM_SYNC;
    DestroyMatrices();
    DestroySolverData();
    if (config)
    {
      cudssConfigDestroy(config);
    }
    if (handle)
    {
      cudssDestroy(handle);
    }
  }
};

CuDSSComplexSolver::CuDSSComplexSolver(MPI_Comm comm, MatrixSymmetry sym,
                                       bool drop_small_entries, bool reorder_reuse,
                                       int print)
  : Solver<ComplexOperator>(), comm(comm), sym(sym), drop_small_entries(drop_small_entries),
    reorder_reuse(reorder_reuse), print(print), data(std::make_unique<Data>())
{
  auto &d = *data;
  d.comm = comm;
  PalaceCuDSSCall(cudssCreate(&d.handle));
  PalaceCuDSSCall(cudssSetStream(d.handle, 0));  // MFEM's default stream
  if (Mpi::Size(comm) > 1)
  {
    // Null picks the library from the environment variable CUDSS_COMM_LIB.
    const char *comm_lib = std::getenv("CUDSS_COMM_LIB");
#if defined(MFEM_CUDSS_COMM_LIB)
    if (!comm_lib)
    {
      comm_lib = MFEM_CUDSS_COMM_LIB;
    }
#endif
    PalaceCuDSSCall(cudssSetCommLayer(d.handle, comm_lib));
  }
#if defined(MFEM_USE_OPENMP)
  // Null picks the library from the environment variable CUDSS_THREADING_LIB.
  const char *threading_lib = std::getenv("CUDSS_THREADING_LIB");
#if defined(MFEM_CUDSS_THREADING_LIB)
  if (!threading_lib)
  {
    threading_lib = MFEM_CUDSS_THREADING_LIB;
  }
#endif
  PalaceCuDSSCall(cudssSetThreadingLayer(d.handle, threading_lib));
#endif
  PalaceCuDSSCall(cudssConfigCreate(&d.config));
}

CuDSSComplexSolver::~CuDSSComplexSolver() = default;

void CuDSSComplexSolver::SetOperator(const ComplexOperator &op)
{
  auto &d = *data;
  const bool distributed = (Mpi::Size(comm) > 1);
  const bool symmetric = (sym != MatrixSymmetry::UNSYMMETRIC);
  HYPRE_BigInt n_glob, row_start;
  std::vector<int> I, J;
  std::vector<std::complex<double>> V;
  bool same;
  {
    ComplexLocalCSR csr(op, drop_small_entries);

    // cuDSS gets a copy of the matrix: release the parallel assembled parts (as
    // MfemWrapperSolver does for the sparse direct solvers).
    ReleaseParallelAssemble(op);
    MFEM_VERIFY(csr.n_glob <= std::numeric_limits<int>::max() &&
                    csr.J.size() <=
                        static_cast<std::size_t>(std::numeric_limits<int>::max()),
                "CuDSSComplexSolver does not support 64-bit indices!");
    same = csr.SamePattern(comm, d.pattern) && d.A && reorder_reuse;
    n_glob = csr.n_glob;
    row_start = csr.first_row;
    d.n_loc = csr.n_loc;

    // Only the lower triangle of a symmetric matrix (complex symmetric, not Hermitian), as
    // for MUMPS: the pattern of the assembled matrix need not be exactly symmetric.
    const std::size_t nnz = csr.J.size();
    I.reserve(d.n_loc + 1);
    J.reserve(symmetric ? nnz / 2 + d.n_loc : nnz);
    V.reserve(J.capacity());
    I.push_back(0);
    for (int i = 0; i < d.n_loc; i++)
    {
      for (auto k = csr.I[i]; k < csr.I[i + 1]; k++)
      {
        if (symmetric && csr.J[k] > row_start + i)
        {
          continue;
        }
        J.push_back(static_cast<int>(csr.J[k]));
        V.push_back(csr.V[k]);
      }
      I.push_back(static_cast<int>(J.size()));
    }
  }

  if (!same)
  {
    // Analysis, unless the analysis of a previous matrix with the same sparsity pattern on
    // all processes is reused. A new data object releases the factors of the previous
    // matrix before the analysis, and the matrix objects are destroyed before the buffers
    // they refer to are reallocated.
    MFEM_STREAM_SYNC;
    d.DestroyMatrices();
    d.DestroySolverData();
    d.I.CopyFrom(I);
    d.J.CopyFrom(J);
    d.V.CopyFrom(V);
    PalaceCuDSSCall(cudssDataCreate(d.handle, &d.solver_data));
    if (distributed)
    {
#if CUDSS_VERSION >= 800
      PalaceCuDSSCall(cudssDataSet(d.handle, d.solver_data, CUDSS_DATA_COMM_HOST, &d.comm,
                                   sizeof(MPI_Comm *)));
      PalaceCuDSSCall(cudssDataSet(d.handle, d.solver_data, CUDSS_DATA_COMM_DEVICE, &d.comm,
                                   sizeof(MPI_Comm *)));
#else
      PalaceCuDSSCall(cudssDataSet(d.handle, d.solver_data, CUDSS_DATA_COMM, &d.comm,
                                   sizeof(MPI_Comm *)));
#endif
    }
    const auto mtype = symmetric ? CUDSS_MTYPE_SYMMETRIC : CUDSS_MTYPE_GENERAL;
    const auto mview = symmetric ? CUDSS_MVIEW_LOWER : CUDSS_MVIEW_FULL;
    const auto nnz = static_cast<std::int64_t>(J.size());
#if CUDSS_VERSION >= 800
    PalaceCuDSSCall(cudssMatrixCreateCsr(
        &d.A, n_glob, n_glob, nnz, d.I.ptr, nullptr, d.J.ptr, d.V.ptr, CUDSS_INDEX_TYPE,
        CUDSS_INDEX_TYPE, CUDSS_VALUE_TYPE, mtype, mview, CUDSS_BASE_ZERO));
#else
    PalaceCuDSSCall(cudssMatrixCreateCsr(&d.A, n_glob, n_glob, nnz, d.I.ptr, nullptr,
                                         d.J.ptr, d.V.ptr, CUDSS_INDEX_TYPE,
                                         CUDSS_VALUE_TYPE, mtype, mview, CUDSS_BASE_ZERO));
#endif
    PalaceCuDSSCall(cudssMatrixCreateDn(&d.B, n_glob, 1, n_glob, nullptr, CUDSS_VALUE_TYPE,
                                        CUDSS_LAYOUT_COL_MAJOR));
    PalaceCuDSSCall(cudssMatrixCreateDn(&d.X, n_glob, 1, n_glob, nullptr, CUDSS_VALUE_TYPE,
                                        CUDSS_LAYOUT_COL_MAJOR));
    if (distributed)
    {
      const auto row_end = static_cast<std::int64_t>(row_start + d.n_loc - 1);
      for (auto *M : {&d.A, &d.B, &d.X})
      {
        PalaceCuDSSCall(cudssMatrixSetDistributionRow1d(
            *M, static_cast<std::int64_t>(row_start), row_end));
      }
    }
    PalaceCuDSSCall(cudssExecute(d.handle, CUDSS_PHASE_ANALYSIS, d.config, d.solver_data,
                                 d.A, d.X, d.B));
  }
  else
  {
    d.V.CopyFrom(V);
    PalaceCuDSSCall(cudssMatrixSetValues(d.A, d.V.ptr));
  }
  PalaceCuDSSCall(cudssExecute(d.handle, CUDSS_PHASE_FACTORIZATION, d.config, d.solver_data,
                               d.A, d.X, d.B));
  MFEM_STREAM_SYNC;  // The factorization can be asynchronous
  int info = 0;
  std::size_t size_written = 0;
  PalaceCuDSSCall(cudssDataGet(d.handle, d.solver_data, CUDSS_DATA_INFO, &info,
                               sizeof(info), &size_written));
  info = std::abs(info);
  Mpi::GlobalMax(1, &info, comm);
  MFEM_VERIFY(info == 0, "cuDSS numerical factorization failed (info = " << info << ")!");
  if (print > 0)
  {
    std::int64_t lu_nnz = 0;
    PalaceCuDSSCall(cudssDataGet(d.handle, d.solver_data, CUDSS_DATA_LU_NNZ, &lu_nnz,
                                 sizeof(lu_nnz), &size_written));
    Mpi::Print(comm, " cuDSS complex factorization: {:d} rows, {:d} factor entries\n",
               n_glob, lu_nnz);
  }

  // Storage for the local entries of the right-hand side and solution.
  d.x.Reserve(d.n_loc * sizeof(std::complex<double>));
  d.b.Reserve(d.n_loc * sizeof(std::complex<double>));
  this->height = op.Height();
  this->width = op.Width();
}

void CuDSSComplexSolver::Mult(const ComplexVector &x, ComplexVector &y) const
{
  auto &d = *data;
  const std::size_t bytes = d.n_loc * sizeof(std::complex<double>);
  const bool device = mfem::Device::Allows(mfem::Backend::CUDA_MASK);
  if (x.UseDevice() && device)
  {
    x.Get(static_cast<std::complex<double> *>(d.b.ptr), d.n_loc, true);
  }
  else
  {
    d.host.resize(d.n_loc);
    x.Get(d.host.data(), d.n_loc, false);
    mfem::CuMemcpyHtoD(d.b.ptr, d.host.data(), bytes);
  }
  PalaceCuDSSCall(cudssMatrixSetValues(d.B, d.b.ptr));
  PalaceCuDSSCall(cudssMatrixSetValues(d.X, d.x.ptr));
  PalaceCuDSSCall(
      cudssExecute(d.handle, CUDSS_PHASE_SOLVE, d.config, d.solver_data, d.A, d.X, d.B));
  if (y.UseDevice() && device)
  {
    y.Set(static_cast<const std::complex<double> *>(d.x.ptr), d.n_loc, true);
  }
  else
  {
    d.host.resize(d.n_loc);
    mfem::CuMemcpyDtoH(d.host.data(), d.x.ptr, bytes);
    y.Set(d.host.data(), d.n_loc, false);
  }
}

}  // namespace palace

#endif
