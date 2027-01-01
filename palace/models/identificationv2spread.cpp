// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2spread.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <exception>
#include "models/identificationv2devicekernels.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2wiring.hpp"

namespace palace::identv2
{

namespace
{

// A block's bytes go in messages of at most this size, so that bytes nobody can hold are
// received into one buffer on the stack and dropped.
constexpr std::int64_t kSpreadMessageBytes = std::int64_t(1) << 16;

// A rank's reply to a block it could not hold.
constexpr std::string_view kUnheldBlockText =
    "identification v2 spread: a rank could not hold its block";

// An MPI error in a block's messages ends the job here, with its line on this rank: the
// run's communicator returns MPI errors to the caller instead of ending the job, and after
// one the root and a rank would no longer agree on which message comes next.
void CheckMessage(MPI_Comm comm, int rc, const char *what)
{
  if (rc != MPI_SUCCESS)
  {
    char text[MPI_MAX_ERROR_STRING] = {};
    int n = 0;
    MPI_Error_string(rc, text, &n);
    std::fprintf(stderr, "identification v2 spread: an MPI error in %s: %.*s\n", what, n,
                 text);
    MPI_Abort(comm, 1);
  }
}

void SendBlock(MPI_Comm comm, int to, const std::array<std::int64_t, 2> &head,
               std::string_view bytes)
{
  CheckMessage(comm, MPI_Send(head.data(), 2, MPI_INT64_T, to, kRootSpreadTag, comm),
               "a block's head sent");
  for (std::int64_t at = 0; at < head[1]; at += kSpreadMessageBytes)
  {
    const auto k = static_cast<int>(std::min(kSpreadMessageBytes, head[1] - at));
    CheckMessage(comm, MPI_Send(bytes.data() + at, k, MPI_CHAR, to, kRootSpreadTag, comm),
                 "a block's bytes sent");
  }
}

// The n bytes of a block from `from` received and dropped. Nothing is allocated, so this
// cannot fail but by an MPI error, which ends the job (CheckMessage).
void DropBytes(MPI_Comm comm, int from, std::int64_t n)
{
  std::array<char, static_cast<std::size_t>(kSpreadMessageBytes)> sink;
  for (std::int64_t at = 0; at < n; at += kSpreadMessageBytes)
  {
    const auto k = static_cast<int>(std::min(kSpreadMessageBytes, n - at));
    CheckMessage(
        comm,
        MPI_Recv(sink.data(), k, MPI_CHAR, from, kRootSpreadTag, comm, MPI_STATUS_IGNORE),
        "a block's bytes dropped");
  }
}

// head: {the kind (a reply: 0 answered, 1 failed), the bytes that follow}. Every message
// of the block is received, returned or not: bytes that cannot be held are dropped, then
// the allocation's exception is raised.
std::string RecvBlock(MPI_Comm comm, int from, std::array<std::int64_t, 2> &head)
{
  CheckMessage(
      comm,
      MPI_Recv(head.data(), 2, MPI_INT64_T, from, kRootSpreadTag, comm, MPI_STATUS_IGNORE),
      "a block's head received");
  std::string bytes;
  try
  {
    bytes.resize(static_cast<std::size_t>(head[1]));
  }
  catch (...)
  {
    DropBytes(comm, from, head[1]);
    throw;
  }
  for (std::int64_t at = 0; at < head[1]; at += kSpreadMessageBytes)
  {
    const auto k = static_cast<int>(std::min(kSpreadMessageBytes, head[1] - at));
    CheckMessage(comm,
                 MPI_Recv(bytes.data() + at, k, MPI_CHAR, from, kRootSpreadTag, comm,
                          MPI_STATUS_IGNORE),
                 "a block's bytes received");
  }
  return bytes;
}

// The reply of a block sent to `from`, received and dropped (nothing is allocated).
void DropReply(MPI_Comm comm, int from)
{
  std::array<std::int64_t, 2> head = {0, 0};
  CheckMessage(
      comm,
      MPI_Recv(head.data(), 2, MPI_INT64_T, from, kRootSpreadTag, comm, MPI_STATUS_IGNORE),
      "a reply's head dropped");
  DropBytes(comm, from, head[1]);
}

// A failure's text, or no text where even that cannot be held.
std::string FailureText(const char *what) noexcept
{
  try
  {
    return what;
  }
  catch (...)
  {
    return std::string();
  }
}

// A block's items answered in their order: the packed results, or the first failure's
// text (failed set). It raises nothing, so that a rank always replies.
std::string AnswerBlock(SpreadKind kind, std::string_view block, bool &failed) noexcept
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
    return FailureText(e.what());
  }
  catch (...)
  {
    failed = true;
    return FailureText("identification v2 spread: an unknown exception in a kernel");
  }
}

// K blocks of contiguous items, each of at least one item and of about equal bytes: block
// b is items [lo[b], lo[b + 1]).
std::vector<std::size_t> BlockStarts(std::span<const std::string> items, std::size_t K)
{
  const std::size_t n = items.size();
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
  return lo;
}

// Block b packed: its count of items, then the items.
std::string PackBlock(std::span<const std::string> items,
                      const std::vector<std::size_t> &lo, std::size_t b)
{
  SpreadWriter w;
  w.Put<std::uint64_t>(lo[b + 1] - lo[b]);
  for (std::size_t i = lo[b]; i < lo[b + 1]; i++)
  {
    w.PutBytes(items[i]);
  }
  return std::move(w.out);
}

// Block b's reply taken: its items' results in their places, or its failure's text.
void TakeReply(const std::vector<std::size_t> &lo, std::size_t b, const std::string &reply,
               bool failed, std::vector<std::string> &results,
               std::vector<std::string> &failures)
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
}

}  // namespace

std::string SpreadKernel(SpreadKind kind, std::string_view item)
{
  switch (kind)
  {
    case SpreadKind::kS2ReadItems:
      return S2ReadItemsKernel(item);
    case SpreadKind::kChainReading:
      return ChainReadingKernel(item);
    case SpreadKind::kStationCurvature:
      return StationCurvatureKernel(item);
    case SpreadKind::kWithin3DPairs:
      return Within3DPairsKernel(item);
    case SpreadKind::kStationSmps:
      return StationSmpsKernel(item);
    case SpreadKind::kFoldSections:
      return FoldSectionsKernel(item);
    case SpreadKind::kUncertainCorners:
      return UncertainCornersKernel(item);
    case SpreadKind::kFinders3D:
      return Finders3DKernel(item);
    case SpreadKind::kOwnRowCuts:
      return OwnRowCutsKernel(item);
    case SpreadKind::kNearTriangles:
      return NearTrianglesKernel(item);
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
    Finish();  // an exception left the spread open: the other ranks are released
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
      SendBlock(comm_, r, end, std::string_view());
    }
    return;
  }
  // A rank's loop raises nothing (but by an MPI error, which ends the job): a block it
  // cannot hold is received and dropped, and its reply is that failure.
  for (;;)
  {
    std::array<std::int64_t, 2> head = {0, 0};
    std::string block;
    bool held = true;
    try
    {
      block = RecvBlock(comm_, 0, head);
    }
    catch (...)
    {
      held = false;
    }
    if (head[0] == static_cast<std::int64_t>(SpreadKind::kEnd))
    {
      return;
    }
    bool failed = true;
    const std::string reply =
        held ? AnswerBlock(static_cast<SpreadKind>(head[0]), block, failed) : std::string();
    const std::string_view out = held ? std::string_view(reply) : kUnheldBlockText;
    SendBlock(comm_, 0, {failed ? 1 : 0, static_cast<std::int64_t>(out.size())}, out);
  }
}

std::vector<std::string> RootSpread::Run(SpreadKind kind,
                                         const std::vector<std::string> &items) const
{
  if (rank_ != 0 || finished_)
  {
    throw std::logic_error(
        "identification v2 spread: Run is the root's, while the spread is open");
  }
  if (call_open_)
  {
    throw std::logic_error("identification v2 spread: Run while a call's replies are owed");
  }
  const std::size_t n = items.size();
  std::vector<std::string> results(n);
  if (n == 0)
  {
    return results;
  }
  // K blocks of contiguous items of about equal bytes: blocks 0 .. K - 2 go to ranks
  // 1 .. K - 1 and the root answers the last.
  const std::size_t K = std::min<std::size_t>(static_cast<std::size_t>(size_), n);
  const std::vector<std::size_t> lo = BlockStarts(items, K);
  const auto pack = [&](std::size_t b) { return PackBlock(items, lo, b); };
  std::vector<std::string> failures;  // by block: the text of its first failure
  const auto take = [&](std::size_t b, const std::string &reply, bool failed)
  { TakeReply(lo, b, reply, failed, results, failures); };
  // Blocks 0 .. sent - 1 are with their ranks, and the replies of blocks 0 .. read - 1 are
  // in. Any exception (an allocation in a pack, a reply the root cannot hold) is raised as
  // SpreadFailure once the reply of every block sent is received and dropped: every rank
  // is then ready for the next call, and the caller answers the items again on the root.
  std::size_t sent = 0, read = 0;
  const auto drop = [&]()
  {
    for (; read < sent; read++)
    {
      DropReply(comm_, static_cast<int>(read) + 1);
    }
  };
  try
  {
    for (; sent + 1 < K; sent++)
    {
      const std::string block = pack(sent);
      SendBlock(comm_, static_cast<int>(sent) + 1,
                {static_cast<std::int64_t>(kind), static_cast<std::int64_t>(block.size())},
                block);
    }
    failures.resize(K);
    bool failed = false;
    const std::string own = AnswerBlock(kind, pack(K - 1), failed);
    take(K - 1, own, failed);
    while (read < sent)
    {
      const std::size_t b = read++;  // its reply is received whole, returned or not
      std::array<std::int64_t, 2> head = {0, 0};
      const std::string reply = RecvBlock(comm_, static_cast<int>(b) + 1, head);
      take(b, reply, head[0] != 0);
    }
  }
  catch (const std::exception &e)
  {
    drop();
    throw SpreadFailure(e.what());
  }
  catch (...)
  {
    drop();
    throw SpreadFailure("identification v2 spread: an unknown exception on the root");
  }
  for (const auto &text : failures)  // the first block in the items' order
  {
    if (!text.empty())
    {
      throw SpreadFailure(text);
    }
  }
  return results;
}

SpreadCall::SpreadCall(const RootSpread &spread, SpreadKind kind,
                       std::span<const std::string> items)
  : spread_(spread), kind_(kind), items_(items)
{
  if (spread_.rank_ != 0 || spread_.finished_)
  {
    throw std::logic_error(
        "identification v2 spread: a call is the root's, while the spread is open");
  }
  if (spread_.call_open_)
  {
    throw std::logic_error(
        "identification v2 spread: a call while a call's replies are owed");
  }
  // K blocks to ranks 1 .. K; with no other rank one block, the root's, answered by
  // Results.
  const std::size_t K =
      std::min<std::size_t>(static_cast<std::size_t>(spread_.size_) - 1, items_.size());
  lo_ = BlockStarts(items_, std::max<std::size_t>(K, 1));
  spread_.call_open_ = open_ = true;
  try
  {
    for (; sent_ < K; sent_++)
    {
      const std::string block = PackBlock(items_, lo_, sent_);
      SendBlock(spread_.comm_, static_cast<int>(sent_) + 1,
                {static_cast<std::int64_t>(kind_), static_cast<std::int64_t>(block.size())},
                block);
    }
  }
  catch (const std::exception &e)
  {
    Close();
    throw SpreadFailure(e.what());
  }
  catch (...)
  {
    Close();
    throw SpreadFailure("identification v2 spread: an unknown exception on the root");
  }
}

SpreadCall::~SpreadCall()
{
  if (open_)
  {
    Close();
  }
}

void SpreadCall::Close() noexcept
{
  for (; read_ < sent_; read_++)
  {
    DropReply(spread_.comm_, static_cast<int>(read_) + 1);
  }
  spread_.call_open_ = open_ = false;
}

std::vector<std::string> SpreadCall::Results()
{
  if (!open_)
  {
    throw std::logic_error("identification v2 spread: a call's results are taken once");
  }
  std::vector<std::string> results, failures;  // failures by block: its first failure
  try
  {
    results.resize(items_.size());
    failures.resize(lo_.size() - 1);
    if (spread_.size_ == 1 && !items_.empty())
    {
      bool failed = false;
      const std::string own = AnswerBlock(kind_, PackBlock(items_, lo_, 0), failed);
      TakeReply(lo_, 0, own, failed, results, failures);
    }
    while (read_ < sent_)
    {
      const std::size_t b = read_++;  // its reply is received whole, returned or not
      std::array<std::int64_t, 2> head = {0, 0};
      const std::string reply = RecvBlock(spread_.comm_, static_cast<int>(b) + 1, head);
      TakeReply(lo_, b, reply, head[0] != 0, results, failures);
    }
  }
  catch (const std::exception &e)
  {
    Close();
    throw SpreadFailure(e.what());
  }
  catch (...)
  {
    Close();
    throw SpreadFailure("identification v2 spread: an unknown exception on the root");
  }
  Close();                           // every reply is in
  for (const auto &text : failures)  // the first block in the items' order
  {
    if (!text.empty())
    {
      throw SpreadFailure(text);
    }
  }
  return results;
}

}  // namespace palace::identv2
