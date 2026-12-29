// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SPREAD_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SPREAD_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>
#include <mpi.h>

namespace palace::identv2
{

// THE ROOT'S WORK SPREAD OVER THE RANKS. The stages of the matching run on the root, which
// alone holds the gathered geometry; inside a stage the work on INDEPENDENT ITEMS (a
// claim's readings, a chain, an owner) is a pure function of an item's own numbers. The
// root packs each item with what its kernel reads and nothing else (no list of the whole
// chip goes to a rank), the ranks answer the items in blocks while they would otherwise
// wait, and the root takes the results in the items' own order: the same routine on the
// same numbers on another rank of the same binary, so every result is the root's own to
// the bit. Nothing is added across items away from the root.

// The packed bytes a caller hands to one Run (an item larger than this goes alone): what
// the root holds of a call besides its results, and what a waiting rank holds at most.
constexpr std::size_t kSpreadCallBytes = std::size_t(64) << 20;

// The tag of the spread's messages on the run's communicator.
constexpr int kRootSpreadTag = 7741;

// The packed forms: plain values and vectors of plain values, in a fixed order. A plain
// value is an arithmetic or enum value or a std::array of plain values (copied byte for
// byte), or a std::pair of them (its two members in turn). A pointer, a view, a string or
// a struct is refused when compiled: a struct is packed member by member by its own
// routine, and a pointer or a view would carry an address instead of the numbers.
template <class T>
inline constexpr bool kSpreadBytes = std::is_arithmetic_v<T> || std::is_enum_v<T>;
template <class U, std::size_t N>
inline constexpr bool kSpreadBytes<std::array<U, N>> =
    kSpreadBytes<U> && sizeof(std::array<U, N>) == N * sizeof(U);
template <class T>
inline constexpr bool kSpreadPair = false;
template <class A, class B>
inline constexpr bool kSpreadPair<std::pair<A, B>> = kSpreadBytes<A> && kSpreadBytes<B>;
template <class T>
concept SpreadPlain = kSpreadBytes<T> || kSpreadPair<T>;

struct SpreadWriter
{
  std::string out;
  template <SpreadPlain T>
  void Put(const T &v)
  {
    if constexpr (kSpreadPair<T>)
    {
      Put(v.first), Put(v.second);
    }
    else
    {
      out.append(reinterpret_cast<const char *>(&v), sizeof(T));
    }
  }
  template <SpreadPlain T>
  void PutVector(const std::vector<T> &v)
  {
    PutRange(v.data(), v.size());
  }
  template <SpreadPlain T>
  void PutRange(const T *v, std::size_t n)  // read back as a vector
  {
    Put<std::uint64_t>(n);
    if constexpr (kSpreadPair<T>)
    {
      for (std::size_t i = 0; i < n; i++)
      {
        Put(v[i]);
      }
    }
    else
    {
      out.append(reinterpret_cast<const char *>(v), n * sizeof(T));
    }
  }
  void PutBytes(std::string_view s)
  {
    Put<std::uint64_t>(s.size());
    out.append(s);
  }
};

struct SpreadReader
{
  std::string_view in;
  std::size_t at = 0;
  void Need(std::size_t n) const
  {
    if (in.size() - at < n)
    {
      throw std::runtime_error("identification v2 spread: a truncated block");
    }
  }
  template <SpreadPlain T>
  T Get()
  {
    T v;
    if constexpr (kSpreadPair<T>)
    {
      v.first = Get<typename T::first_type>(), v.second = Get<typename T::second_type>();
    }
    else
    {
      Need(sizeof(T));
      std::memcpy(&v, in.data() + at, sizeof(T));
      at += sizeof(T);
    }
    return v;
  }
  template <SpreadPlain T>
  std::vector<T> Vector()
  {
    const auto n = Get<std::uint64_t>();
    std::vector<T> v;
    if constexpr (kSpreadPair<T>)
    {
      Need(n);  // an element holds at least a byte
      v.resize(n);
      for (T &x : v)
      {
        x = Get<T>();
      }
    }
    else
    {
      if (n > (in.size() - at) / sizeof(T))
      {
        Need(in.size() + 1);
      }
      v.resize(n);
      if (n > 0)
      {
        std::memcpy(v.data(), in.data() + at, n * sizeof(T));
      }
      at += n * sizeof(T);
    }
    return v;
  }
  std::string_view Bytes()
  {
    const auto n = Get<std::uint64_t>();
    Need(n);
    const std::string_view s = in.substr(at, n);
    at += n;
    return s;
  }
};

// The kernels by kind: one item's packed input to its packed result; each a pure function
// (identificationv2spread.cpp names the routine of each kind).
enum class SpreadKind : std::int32_t
{
  kEnd = 0,
  kS2ReadItems = 1,  // identificationv2sections: the S2 readings of one claim's items
  // identificationv2readingpack: one chain's reading; one chain's stations' curvature
  kChainReading = 2,
  kStationCurvature = 3,
  // identificationv2handover: the reading pairs of a block of 3D owners, each decided
  kWithin3DPairs = 4,
  // identificationv2wiring: the SMPs of a block of stations (their own rows of the lists)
  kStationSmps = 5,
  // identificationv2fold: one edge's fold reading from its flood on
  kFoldSections = 6,
  // identificationv2context: a chain's uncertain corners (a block of its members against
  // its own corners; its seam read)
  kUncertainCorners = 7
};
std::string SpreadKernel(SpreadKind kind, std::string_view item);

// A call of the spread that did not complete: some kernel failed (on any rank; the text of
// the first failure in the items' order), or the call itself raised (its text). Its caller
// answers the call's items again by its own one-by-one form on the root, so that a stop is
// raised where and as that form raises it.
class SpreadFailure : public std::runtime_error
{
public:
  using std::runtime_error::runtime_error;
};

// ONE OPENING OF THE SPREAD, a RootSpread made on EVERY rank at the place where the root
// starts a part of its stages that the other ranks only wait for. The root calls Run from
// inside its stages and Finish at their end; every other rank calls Finish at the same
// place of the code and answers the root's blocks there until the root's Finish (it does
// nothing else while the spread is open, so the root makes no collective call inside it).
// The root's destructor finishes a spread that an exception left open, so that no rank is
// left waiting.
class RootSpread
{
public:
  explicit RootSpread(MPI_Comm comm);
  ~RootSpread();
  RootSpread(const RootSpread &) = delete;
  RootSpread &operator=(const RootSpread &) = delete;

  // On the root: the result of each item by the kernel of `kind`, in the items' order. The
  // items go out in contiguous blocks of about equal bytes, one a rank (the root answers
  // the last block itself); with one rank, or one item, the root answers alone, by the
  // same kernel on the same packed items. A kernel's failure on any rank, and any other
  // exception inside the call (a block the root or a rank cannot hold), is raised here as
  // SpreadFailure once every reply of the call is in (every rank is ready for the next
  // call).
  std::vector<std::string> Run(SpreadKind kind,
                               const std::vector<std::string> &items) const;

  // The root: the spread's end, told to every other rank. Every other rank: answers the
  // root's blocks until then. Collective (each rank calls it once; a second call does
  // nothing).
  void Finish();

  // The ranks of the spread (a caller sizes its blocks by it).
  int Size() const { return size_; }

private:
  MPI_Comm comm_;
  int size_ = 1, rank_ = 0;
  bool finished_ = false;
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SPREAD_HPP
