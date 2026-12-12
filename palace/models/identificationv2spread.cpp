// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2spread.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <exception>
#include "models/identificationv2fold.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2wiring.hpp"

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace palace::identv2
{

void ReleaseFreedMemory()
{
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
}

namespace
{

constexpr int kRootSpreadTag = 7741;

void SendBlock(MPI_Comm comm, int to, const std::array<std::int64_t, 2> &head,
               const std::string &bytes)
{
  MPI_Send(head.data(), 2, MPI_INT64_T, to, kRootSpreadTag, comm);
  for (std::int64_t at = 0; at < head[1]; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, head[1] - at));
    MPI_Send(bytes.data() + at, k, MPI_CHAR, to, kRootSpreadTag, comm);
  }
}

// head: {the kind (a reply: 0 answered, 1 failed), the bytes that follow}.
std::string RecvBlock(MPI_Comm comm, int from, std::array<std::int64_t, 2> &head)
{
  MPI_Recv(head.data(), 2, MPI_INT64_T, from, kRootSpreadTag, comm, MPI_STATUS_IGNORE);
  std::string bytes(static_cast<std::size_t>(head[1]), '\0');
  for (std::int64_t at = 0; at < head[1]; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, head[1] - at));
    MPI_Recv(bytes.data() + at, k, MPI_CHAR, from, kRootSpreadTag, comm, MPI_STATUS_IGNORE);
  }
  return bytes;
}

// A block's items answered in their order: the packed results, or the first failure's
// text (failed set).
std::string AnswerBlock(SpreadKind kind, std::string_view block, bool &failed)
{
  failed = false;
  try
  {
    SpreadReader r{block};
    SpreadWriter w;
    const auto n = r.Get<std::uint64_t>();
    w.Put<std::uint64_t>(n);
    for (std::uint64_t k = 0; k < n; k++)
    {
      w.PutBytes(SpreadKernel(kind, r.Bytes()));
    }
    return std::move(w.out);
  }
  catch (const std::exception &e)
  {
    failed = true;
    return e.what();
  }
  catch (...)
  {
    failed = true;
    return "identification v2 spread: an unknown exception in a kernel";
  }
}

}  // namespace

std::string SpreadKernel(SpreadKind kind, std::string_view item)
{
  switch (kind)
  {
    case SpreadKind::kS2ReadItems:
      return S2ReadItemsKernel(item);
    case SpreadKind::kWithin3DPairs:
      return Within3DPairsKernel(item);
    case SpreadKind::kStationSmps:
      return StationSmpsKernel(item);
    case SpreadKind::kChainReading:
      return ChainReadingKernel(item);
    case SpreadKind::kStationCurvature:
      return StationCurvatureKernel(item);
    case SpreadKind::kUncertainCorners:
      return UncertainCornersKernel(item);
    case SpreadKind::kFoldSections:
      return FoldSectionsKernel(item);
    case SpreadKind::kEnd:
      break;
  }
  throw std::logic_error("identification v2 spread: no kernel of this kind");
}

RootSpread::RootSpread(MPI_Comm comm) : comm_(comm)
{
  MPI_Comm_size(comm_, &size_);
  MPI_Comm_rank(comm_, &rank_);
}

RootSpread::~RootSpread()
{
  if (rank_ == 0 && !finished_)
  {
    Finish();  // an exception left the session open: the other ranks are released
  }
}

void RootSpread::Finish()
{
  if (finished_)
  {
    return;
  }
  finished_ = true;
  if (rank_ == 0)
  {
    const std::array<std::int64_t, 2> end = {static_cast<std::int64_t>(SpreadKind::kEnd),
                                             0};
    for (int r = 1; r < size_; r++)
    {
      SendBlock(comm_, r, end, std::string());
    }
    ReleaseFreedMemory();  // the items the root packed
    return;
  }
  for (;;)
  {
    std::array<std::int64_t, 2> head = {0, 0};
    const std::string block = RecvBlock(comm_, 0, head);
    if (head[0] == static_cast<std::int64_t>(SpreadKind::kEnd))
    {
      ReleaseFreedMemory();  // the blocks this rank answered
      return;
    }
    bool failed = false;
    const std::string reply = AnswerBlock(static_cast<SpreadKind>(head[0]), block, failed);
    SendBlock(comm_, 0, {failed ? 1 : 0, static_cast<std::int64_t>(reply.size())}, reply);
  }
}

std::vector<std::string> RootSpread::Run(SpreadKind kind,
                                         const std::vector<std::string> &items) const
{
  if (rank_ != 0 || finished_)
  {
    throw std::logic_error("identification v2 spread: Run is the root's, in its session");
  }
  const std::size_t n = items.size();
  std::vector<std::string> results(n);
  if (n == 0)
  {
    return results;
  }
  // K blocks of contiguous items, each of at least one item and of about equal bytes:
  // block b is items [lo[b], lo[b + 1]); blocks 0 .. K - 2 go to ranks 1 .. K - 1 and the
  // root answers the last.
  const std::size_t K = std::min<std::size_t>(static_cast<std::size_t>(size_), n);
  std::uint64_t total = 0;
  for (const auto &s : items)
  {
    total += s.size() + sizeof(std::uint64_t);
  }
  std::vector<std::size_t> lo(K + 1, n);
  lo[0] = 0;
  std::uint64_t so_far = 0;
  for (std::size_t i = 0, b = 1; i < n && b < K; i++)
  {
    so_far += items[i].size() + sizeof(std::uint64_t);
    if (so_far * K >= total * b || n - (i + 1) == K - b)
    {
      lo[b++] = i + 1;
    }
  }
  const auto pack = [&](std::size_t b)
  {
    SpreadWriter w;
    w.Put<std::uint64_t>(lo[b + 1] - lo[b]);
    for (std::size_t i = lo[b]; i < lo[b + 1]; i++)
    {
      w.PutBytes(items[i]);
    }
    return std::move(w.out);
  };
  for (std::size_t b = 0; b + 1 < K; b++)
  {
    const std::string block = pack(b);
    SendBlock(comm_, static_cast<int>(b) + 1,
              {static_cast<std::int64_t>(kind), static_cast<std::int64_t>(block.size())},
              block);
  }
  std::vector<std::string> failures(K);  // by block: the text of its first failure
  const auto take = [&](std::size_t b, const std::string &reply, bool failed)
  {
    if (failed)
    {
      failures[b] = reply.empty() ? "identification v2 spread: a kernel failed" : reply;
      return;
    }
    try
    {
      SpreadReader r{reply};
      if (r.Get<std::uint64_t>() != lo[b + 1] - lo[b])
      {
        throw std::runtime_error("identification v2 spread: a block's results are short");
      }
      for (std::size_t i = lo[b]; i < lo[b + 1]; i++)
      {
        results[i] = std::string(r.Bytes());
      }
    }
    catch (const std::exception &e)
    {
      failures[b] = e.what();
    }
  };
  bool failed = false;
  const std::string own = AnswerBlock(kind, pack(K - 1), failed);
  take(K - 1, own, failed);
  for (std::size_t b = 0; b + 1 < K; b++)
  {
    std::array<std::int64_t, 2> head = {0, 0};
    const std::string reply = RecvBlock(comm_, static_cast<int>(b) + 1, head);
    take(b, reply, head[0] != 0);
  }
  for (const auto &text : failures)  // the first block in the items' order
  {
    if (!text.empty())
    {
      throw std::runtime_error(text);
    }
  }
  return results;
}

}  // namespace palace::identv2
