// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_COMMUNICATION_HPP
#define PALACE_UTILS_COMMUNICATION_HPP

#include <algorithm>
#include <complex>
#include <cstdint>
#include <limits>
#include <numeric>
#include <type_traits>
#include <vector>
#include <fmt/color.h>
#include <fmt/format.h>
#include <fmt/printf.h>
#include <fmt/ranges.h>
#include <mfem.hpp>

namespace palace
{

namespace mpi
{

template <typename T>
inline MPI_Datatype DataType();

template <>
inline MPI_Datatype DataType<char>()
{
  return MPI_CHAR;
}

template <>
inline MPI_Datatype DataType<signed char>()
{
  return MPI_SIGNED_CHAR;
}

template <>
inline MPI_Datatype DataType<unsigned char>()
{
  return MPI_UNSIGNED_CHAR;
}

template <>
inline MPI_Datatype DataType<signed short>()
{
  return MPI_SHORT;
}

template <>
inline MPI_Datatype DataType<unsigned short>()
{
  return MPI_UNSIGNED_SHORT;
}

template <>
inline MPI_Datatype DataType<signed int>()
{
  return MPI_INT;
}

template <>
inline MPI_Datatype DataType<unsigned int>()
{
  return MPI_UNSIGNED;
}

template <>
inline MPI_Datatype DataType<signed long int>()
{
  return MPI_LONG;
}

template <>
inline MPI_Datatype DataType<unsigned long int>()
{
  return MPI_UNSIGNED_LONG;
}

template <>
inline MPI_Datatype DataType<signed long long int>()
{
  return MPI_LONG_LONG;
}

template <>
inline MPI_Datatype DataType<unsigned long long int>()
{
  return MPI_UNSIGNED_LONG_LONG;
}

template <>
inline MPI_Datatype DataType<float>()
{
  return MPI_FLOAT;
}

template <>
inline MPI_Datatype DataType<double>()
{
  return MPI_DOUBLE;
}

template <>
inline MPI_Datatype DataType<long double>()
{
  return MPI_LONG_DOUBLE;
}

template <>
inline MPI_Datatype DataType<std::complex<float>>()
{
  return MPI_C_COMPLEX;
}

template <>
inline MPI_Datatype DataType<std::complex<double>>()
{
  return MPI_C_DOUBLE_COMPLEX;
}

template <>
inline MPI_Datatype DataType<std::complex<long double>>()
{
  return MPI_C_LONG_DOUBLE_COMPLEX;
}

template <>
inline MPI_Datatype DataType<bool>()
{
  return MPI_C_BOOL;
}

template <typename T, typename U>
struct ValueAndLoc
{
  T val;
  U loc;
};

template <>
inline MPI_Datatype DataType<ValueAndLoc<float, signed int>>()
{
  return MPI_FLOAT_INT;
}

template <>
inline MPI_Datatype DataType<ValueAndLoc<double, signed int>>()
{
  return MPI_DOUBLE_INT;
}

template <>
inline MPI_Datatype DataType<ValueAndLoc<long double, signed int>>()
{
  return MPI_LONG_DOUBLE_INT;
}

template <>
inline MPI_Datatype DataType<ValueAndLoc<signed short, signed int>>()
{
  return MPI_SHORT_INT;
}

template <>
inline MPI_Datatype DataType<ValueAndLoc<signed int, signed int>>()
{
  return MPI_2INT;
}

template <>
inline MPI_Datatype DataType<ValueAndLoc<signed long int, signed int>>()
{
  return MPI_LONG_INT;
}

}  // namespace mpi

//
// A simple convenience class for easy access to some MPI functionality. This is similar to
// mfem::Mpi and ideally should inherit from it, but the constructor being private instead
// of protected doesn't allow for that.
//
class Mpi
{
public:
  // Singleton creation.
  static void Init(int requested = default_thread_required)
  {
    Init(nullptr, nullptr, requested);
  }
  static void Init(int &argc, char **&argv, int requested = default_thread_required)
  {
    Init(&argc, &argv, requested);
  }

  // Finalize MPI (if it has been initialized and not yet already finalized).
  static void Finalize()
  {
    if (IsInitialized() && !IsFinalized())
    {
      MPI_Finalize();
    }
  }

  // Return true if MPI has been initialized.
  static bool IsInitialized()
  {
    int is_init;
    int ierr = MPI_Initialized(&is_init);
    return ierr == MPI_SUCCESS && is_init;
  }

  // Return true if MPI has been finalized.
  static bool IsFinalized()
  {
    int is_finalized;
    int ierr = MPI_Finalized(&is_finalized);
    return ierr == MPI_SUCCESS && is_finalized;
  }

  // Call MPI_Abort with the given error code.
  static void Abort(int code, MPI_Comm comm = World()) { MPI_Abort(comm, code); }

  // Barrier on the communicator.
  static void Barrier(MPI_Comm comm = World()) { MPI_Barrier(comm); }

  // Return processor's rank in the communicator.
  static int Rank(MPI_Comm comm)
  {
    int rank;
    MPI_Comm_rank(comm, &rank);
    return rank;
  }

  // Return communicator size.
  static int Size(MPI_Comm comm)
  {
    int size;
    MPI_Comm_size(comm, &size);
    return size;
  }

  // Return communicator size.
  static bool Root(MPI_Comm comm) { return Rank(comm) == 0; }

  // Wrapper for MPI_AllReduce.
  template <typename T>
  static void GlobalOp(int len, T *buff, MPI_Op op, MPI_Comm comm)
  {
    MPI_Allreduce(MPI_IN_PLACE, buff, len, mpi::DataType<T>(), op, comm);
  }

  // Global minimum (in-place, result is broadcast to all processes).
  template <typename T>
  static void GlobalMin(int len, T *buff, MPI_Comm comm)
  {
    GlobalOp(len, buff, MPI_MIN, comm);
  }

  // Global maximum (in-place, result is broadcast to all processes).
  template <typename T>
  static void GlobalMax(int len, T *buff, MPI_Comm comm)
  {
    GlobalOp(len, buff, MPI_MAX, comm);
  }

  // Global sum (in-place, result is broadcast to all processes).
  template <typename T>
  static void GlobalSum(int len, T *buff, MPI_Comm comm)
  {
    GlobalOp(len, buff, MPI_SUM, comm);
  }

  // Global minimum with index (in-place, result is broadcast to all processes).
  template <typename T, typename U>
  static void GlobalMinLoc(int len, T *val, U *loc, MPI_Comm comm)
  {
    std::vector<mpi::ValueAndLoc<T, U>> buffer(len);
    for (int i = 0; i < len; i++)
    {
      buffer[i].val = val[i];
      buffer[i].loc = loc[i];
    }
    GlobalOp(len, buffer.data(), MPI_MINLOC, comm);
    for (int i = 0; i < len; i++)
    {
      val[i] = buffer[i].val;
      loc[i] = buffer[i].loc;
    }
  }

  // Global maximum with index (in-place, result is broadcast to all processes).
  template <typename T, typename U>
  static void GlobalMaxLoc(int len, T *val, U *loc, MPI_Comm comm)
  {
    std::vector<mpi::ValueAndLoc<T, U>> buffer(len);
    for (int i = 0; i < len; i++)
    {
      buffer[i].val = val[i];
      buffer[i].loc = loc[i];
    }
    GlobalOp(len, buffer.data(), MPI_MAXLOC, comm);
    for (int i = 0; i < len; i++)
    {
      val[i] = buffer[i].val;
      loc[i] = buffer[i].loc;
    }
  }

  // Global logical or (in-place, result is broadcast to all processes).
  static void GlobalOr(int len, bool *buff, MPI_Comm comm)
  {
    GlobalOp(len, buff, MPI_LOR, comm);
  }

  // Global logical and (in-place, result is broadcast to all processes).
  static void GlobalAnd(int len, bool *buff, MPI_Comm comm)
  {
    GlobalOp(len, buff, MPI_LAND, comm);
  }

  // Global broadcast from root.
  template <typename T>
  static void Broadcast(int len, T *buff, int root, MPI_Comm comm)
  {
    MPI_Bcast(buff, len, mpi::DataType<T>(), root, comm);
  }

  // Global broadcast from root for buffers whose length may exceed INT_MAX (e.g. a
  // serialized multi-GB mesh). Chunks the transfer to respect the int count limit of the
  // classic MPI interface. The chunk length is exposed for testing the chunking logic
  // with small buffers.
  template <typename T>
  static void BroadcastLarge(std::int64_t len, T *buff, int root, MPI_Comm comm,
                             std::int64_t max_chunk = std::numeric_limits<int>::max())
  {
    MFEM_ASSERT(len >= 0 && max_chunk > 0, "Invalid BroadcastLarge lengths!");
    for (std::int64_t offset = 0; offset < len; offset += max_chunk)
    {
      const int n = static_cast<int>(std::min(max_chunk, len - offset));
      MPI_Bcast(buff + offset, n, mpi::DataType<T>(), root, comm);
    }
  }

  // Allgather a fixed count of items per rank; every rank ends up with the concatenated
  // result (sized sendcount * Size(comm)) in recvbuf.
  template <typename T>
  static void Allgather(int sendcount, const T *sendbuf, T *recvbuf, MPI_Comm comm)
  {
    MPI_Allgather(sendbuf, sendcount, mpi::DataType<T>(), recvbuf, sendcount,
                  mpi::DataType<T>(), comm);
  }

  // Allgather a variable number of items per rank; recvcounts/displs are per-rank arrays
  // sized Size(comm). Every rank ends up with the complete concatenated picture.
  template <typename T>
  static void Allgatherv(int sendcount, const T *sendbuf, T *recvbuf, const int *recvcounts,
                         const int *displs, MPI_Comm comm)
  {
    MPI_Allgatherv(sendbuf, sendcount, mpi::DataType<T>(), recvbuf, recvcounts, displs,
                   mpi::DataType<T>(), comm);
  }

  // Print methods only print on the root process of MPI_COMM_WORLD or a given MPI_Comm.
  template <typename... T>
  static void Print(MPI_Comm comm, fmt::format_string<T...> fmt, T &&...args)
  {
    if (Root(comm))
    {
      fmt::print(fmt, std::forward<T>(args)...);
    }
  }

  template <typename... T>
  static void Print(fmt::format_string<T...> fmt, T &&...args)
  {
    Print(World(), fmt, std::forward<T>(args)...);
  }

  template <typename... T>
  static void Printf(MPI_Comm comm, const char *format, T &&...args)
  {
    if (Root(comm))
    {
      fmt::printf(format, std::forward<T>(args)...);
    }
  }

  template <typename... T>
  static void Printf(const char *format, T &&...args)
  {
    Printf(World(), format, std::forward<T>(args)...);
  }

  template <typename... T>
  static void Warning(MPI_Comm comm, fmt::format_string<T...> fmt, T &&...args)
  {
    Print(comm, "\n{}\n", fmt::styled("--> Warning!", fmt::fg(fmt::color::yellow)));
    Print(comm, fmt, std::forward<T>(args)...);
    Print(comm, "\n");
  }

  template <typename... T>
  static void Warning(fmt::format_string<T...> fmt, T &&...args)
  {
    Warning(World(), fmt, std::forward<T>(args)...);
  }

  // Return the global communicator.
  static MPI_Comm World() { return MPI_COMM_WORLD; }

  // Default level of threading used in MPI_Init_thread unless provided to Init.
#if defined(MFEM_USE_OPENMP)
  inline static int default_thread_required = MPI_THREAD_FUNNELED;
#else
  inline static int default_thread_required = MPI_THREAD_SINGLE;
#endif

private:
  // Prevent direct construction of objects of this class.
  Mpi() = default;
  ~Mpi() { Finalize(); }

  // Access the singleton instance.
  static Mpi &Instance()
  {
    static Mpi mpi;
    return mpi;
  }

  static void Init(int *argc, char ***argv, int requested)
  {
    // The Mpi object below needs to be created after MPI_Init() for some MPI
    // implementations.
    MFEM_VERIFY(!IsInitialized(), "MPI should not be initialized more than once!");
    int provided;
    MPI_Init_thread(argc, argv, requested, &provided);
    MFEM_VERIFY(provided >= requested,
                "MPI could not provide the requested level of thread support!");
    // Initialize the singleton Instance.
    Instance();
  }
};

namespace mpi
{

// The displacements of counts.
inline std::vector<int> Displacements(const std::vector<int> &counts)
{
  std::vector<int> d(counts.size(), 0);
  std::partial_sum(counts.begin(), counts.end() - !counts.empty(), d.begin() + !d.empty());
  return d;
}

// Sends the plain records E grouped by process (out[q], released as they are copied) and
// returns those received, in process order, with their counts. The counts are of records,
// so that more than 2 GB can pass. Collective.
template <typename E>
std::vector<E> Exchange(MPI_Comm comm, std::vector<std::vector<E>> out,
                        std::vector<int> *count = nullptr)
{
  static_assert(std::is_trivially_copyable_v<E>);
  const int nranks = Mpi::Size(comm);
  auto fits = [comm](std::size_t n)
  {
    bool ok = n <= static_cast<std::size_t>(std::numeric_limits<int>::max());
    Mpi::GlobalAnd(1, &ok, comm);
    MFEM_VERIFY(ok, "More than 2^31 entries to exchange on a process!");
    return n;
  };
  const std::size_t nsend = fits(std::accumulate(out.begin(), out.end(), std::size_t(0),
                                                 [](std::size_t n, const std::vector<E> &o)
                                                 { return n + o.size(); }));
  std::vector<int> scnt(nranks), rcnt(nranks);
  for (int q = 0; q < nranks; q++)
  {
    scnt[q] = static_cast<int>(out[q].size());
  }
  MPI_Alltoall(scnt.data(), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);
  std::vector<E> sbuf;
  sbuf.reserve(nsend);
  for (auto &o : out)
  {
    sbuf.insert(sbuf.end(), o.begin(), o.end());
    std::vector<E>().swap(o);
  }
  std::vector<E> in(fits(std::accumulate(rcnt.begin(), rcnt.end(), std::size_t(0))));
  MPI_Datatype type;
  MPI_Type_contiguous(static_cast<int>(sizeof(E)), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  MPI_Alltoallv(sbuf.data(), scnt.data(), Displacements(scnt).data(), type, in.data(),
                rcnt.data(), Displacements(rcnt).data(), type, comm);
  MPI_Type_free(&type);
  if (count)
  {
    *count = std::move(rcnt);
  }
  return in;
}

// The entries of every process, in rank order, on all of them. Collective.
template <typename T>
std::vector<T> Concatenate(MPI_Comm comm, const std::vector<T> &mine)
{
  const int n = static_cast<int>(mine.size());
  std::vector<int> cnt(Mpi::Size(comm));
  Mpi::Allgather(1, &n, cnt.data(), comm);
  const auto dsp = Displacements(cnt);
  std::vector<T> all(static_cast<std::size_t>(dsp.back()) + cnt.back());
  Mpi::Allgatherv(n, mine.data(), all.data(), cnt.data(), dsp.data(), comm);
  return all;
}

}  // namespace mpi

}  // namespace palace

#endif  // PALACE_UTILS_COMMUNICATION_HPP
