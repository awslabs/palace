// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the stations' curvature read in pieces
// (identificationv2readingpack.hpp: StationCurvaturePieces, StationPieceStart,
// SpreadStationCurvatures): a chain's reading at a slice of its points is the whole
// reading's slice, every field to the bit; the rule's pieces by the fair share and its
// bound on the hat weights; chains read over the ranks, a long one in pieces,
// equal to the one-by-one reading; a chain of 200,000 stations at 3,840 ranks through the
// kernel. Run at 1, 2, 4 and 8 ranks: every rank opens the spread; the root alone reads.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2guard.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statement.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// Hand-made chains (rows x, y in R): a notched rectangle and a 24-gon (closed), an L and
// a sawtooth (open); each chain's context: the other chains' nodes.
StatementInput HandChains()
{
  StatementInput in;
  in.chains.push_back({{0, 0, 12, 0, 12, 5, 7, 5, 7, 3.5, 5, 3.5, 5, 5, 0, 5}, true, true});
  std::vector<double> gon;
  for (int k = 0; k < 24; k++)
  {
    gon.push_back(30.0 + 6.0 * std::cos(k * 3.14159265358979323846 / 12.0));
    gon.push_back(6.0 * std::sin(k * 3.14159265358979323846 / 12.0));
  }
  in.chains.push_back({gon, true, false});
  in.chains.push_back({{-20, 0, -10, 0, -10, 9}, false, true});
  std::vector<double> saw;
  for (int k = 0; k <= 16; k++)
  {
    saw.push_back(k * 1.5), saw.push_back(-12.0 + ((k % 2) ? 1.0 : 0.0));
  }
  in.chains.push_back({saw, false, true});
  for (std::size_t c = 0; c < in.chains.size(); c++)
  {
    in.others.emplace_back();
    for (std::size_t o = 0; o < in.chains.size(); o++)
    {
      if (o != c)
      {
        const auto &P = in.chains[o].P;
        in.others.back().insert(in.others.back().end(), P.begin(), P.end());
      }
    }
  }
  return in;
}

// n reading coordinates over [-0.5, T + 0.5] in no order (a golden-ratio walk), so that
// every piece holds points from all along the chain, some beyond its ends.
std::vector<double> Coordinates(const ChainReading &r, std::size_t n)
{
  std::vector<double> q(n);
  for (std::size_t k = 0; k < n; k++)
  {
    q[k] = std::fmod(0.6180339887498949 * static_cast<double>(k), 1.0) * (r.atoms.T + 1.0) -
           0.5;
  }
  return q;
}

template <typename T>
bool SameBits(const std::vector<T> &a, const std::vector<T> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

template <typename T>
void Append(std::vector<T> &to, const std::vector<T> &from)
{
  to.insert(to.end(), from.begin(), from.end());
}

// A piece's reading appended to the pieces' before it, every field.
void Append(PointReading &to, const PointReading &from)
{
  Append(to.code, from.code), Append(to.theta, from.theta), Append(to.L, from.L);
  Append(to.nsub, from.nsub), Append(to.kR, from.kR), Append(to.band, from.band);
  Append(to.mask, from.mask), Append(to.coarse, from.coarse), Append(to.poly, from.poly);
  Append(to.tail, from.tail), Append(to.tail_cls, from.tail_cls);
}

// Every field of two readings by its bits.
void CheckSame(const PointReading &a, const PointReading &b)
{
  CHECK(SameBits(a.code, b.code));
  CHECK(SameBits(a.theta, b.theta));
  CHECK(SameBits(a.L, b.L));
  CHECK(SameBits(a.nsub, b.nsub));
  CHECK(SameBits(a.kR, b.kR));
  CHECK(SameBits(a.band, b.band));
  CHECK(SameBits(a.mask, b.mask));
  CHECK(SameBits(a.coarse, b.coarse));
  CHECK(SameBits(a.poly, b.poly));
  CHECK(SameBits(a.tail, b.tail));
  CHECK(SameBits(a.tail_cls, b.tail_cls));
}

// The code and kR of one kStationCurvature reply, appended.
void AppendReply(PointReading &to, const std::string &reply)
{
  SpreadReader from{reply};
  Append(to.code, from.Vector<std::int8_t>());
  Append(to.kR, from.Vector<double>());
  CHECK(from.at == reply.size());
}

}  // namespace

TEST_CASE("IdentificationV2 station curvature: a chain read in pieces of its points is the "
          "whole chain's reading",
          "[identificationv2][Serial]")
{
  const StatementInput in = HandChains();
  const std::vector<ChainReading> readings = Classify(in);
  REQUIRE(readings.size() == in.chains.size());
  std::size_t section = 0, weighted = 0;
  for (std::size_t c = 0; c < readings.size(); c++)
  {
    const ChainReading &r = readings[c];
    const Guard guard(r.guard_X);
    const std::vector<double> q = Coordinates(r, 5000);
    const PointReading whole = Read(guard, r, q);
    for (const std::size_t k : {1, 2, 3, 7, 64, 5000})
    {
      INFO("chain " << c << ", " << k << " pieces");
      PointReading cut;
      for (std::size_t j = 0; j < k; j++)
      {
        const std::size_t lo = StationPieceStart(j, q.size(), k),
                          hi = StationPieceStart(j + 1, q.size(), k);
        Append(cut, Read(guard, r, std::span(q).subspan(lo, hi - lo)));
      }
      CheckSame(whole, cut);
    }
    section += std::count(whole.code.begin(), whole.code.end(), std::int8_t(0));
    weighted += r.ks.periodic ? 1 : r.ks.parts.size();
  }
  CHECK(section > 0);   // points read SECTION: their kR is the hat sum's
  CHECK(weighted > 0);  // and the hat sums have weights
}

TEST_CASE("IdentificationV2 station curvature: a chain's pieces by the fair share and its "
          "hat weights",
          "[identificationv2][Serial]")
{
  ChainReading r;  // no weight: the weights' bound holds

  CHECK(StationCurvaturePieces(r, 100, 100) == 1);    // at most a share
  CHECK(StationCurvaturePieces(r, 101, 100) == 2);    // the share's ask
  CHECK(StationCurvaturePieces(r, 1000, 10) == 100);  // one share a piece
  CHECK(StationCurvaturePieces(r, 1001, 10) == 101);  // one station above 100 shares
  CHECK(StationCurvaturePieces(r, 1000, 0) == 1);     // no share
  r.ks.periodic_a = {1.0, std::nextafter(0x1p960, 0.0)};
  CHECK(StationCurvaturePieces(r, 1000, 10) == 100);
  for (const double w : {0x1p960, -0x1p960, std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::quiet_NaN()})
  {
    INFO("a hat weight " << w);
    r.ks.periodic_a.back() = w;
    CHECK(StationCurvaturePieces(r, 1000, 10) == 1);  // read whole
    r.ks.periodic_a.back() = 1.0;
    r.ks.parts.push_back({0.0, 1.0, {0.5, 0.7}, {2.0, w}});
    CHECK(StationCurvaturePieces(r, 1000, 10) == 1);  // a part's weight alike
    r.ks.parts.clear();
  }
  for (const std::size_t n : {1, 7, 1000})
  {
    for (const std::size_t k : {std::size_t(1), std::size_t(3), n})
    {
      CHECK(StationPieceStart(0, n, k) == 0);
      CHECK(StationPieceStart(k, n, k) == n);
      for (std::size_t j = 0; j < k && k <= n; j++)
      {
        CHECK(StationPieceStart(j + 1, n, k) > StationPieceStart(j, n, k));
      }
    }
  }
}

TEST_CASE("IdentificationV2 station curvature: chains read over the ranks, a long one in "
          "pieces, are the one-by-one readings",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const std::vector<ChainReading> readings = Classify(HandChains());
    const double X = readings[0].guard_X;
    const std::vector<std::size_t> stations{300, 20000, 0,
                                            450};  // a long chain, an empty one
    REQUIRE(readings.size() == stations.size());
    std::vector<const ChainReading *> of;
    std::vector<std::vector<double>> q;
    std::vector<PointReading> got(readings.size());
    for (std::size_t c = 0; c < readings.size(); c++)
    {
      CHECK(readings[c].guard_X == X);
      of.push_back(stations[c] ? &readings[c] : nullptr);
      q.push_back(Coordinates(readings[c], stations[c]));
      got[c].code.assign(stations[c], std::int8_t(-1));
      got[c].kR.assign(stations[c], -1.0);
    }
    std::vector<std::size_t> placed(readings.size(), 0);
    std::size_t pieces = 0;
    const auto place = [&](std::size_t c, std::size_t first, const PointReading &r)
    {
      REQUIRE(first + r.code.size() <= stations[c]);
      std::copy(r.code.begin(), r.code.end(), got[c].code.begin() + first);
      std::copy(r.kR.begin(), r.kR.end(), got[c].kR.begin() + first);
      placed[c] += r.code.size(), pieces++;
    };
    const StationCurvatureSpread told = SpreadStationCurvatures(
        spread, X, of, stations, [&](std::size_t c) { return q[c]; }, place);
    // The pieces the rule asks at this rank count; from 2 ranks on the long chain is cut.
    const std::size_t P = static_cast<std::size_t>(spread.Size()), all = 20750;
    std::size_t asked = 0, long_pieces = 0;
    for (std::size_t c = 0; c < readings.size(); c++)
    {
      INFO("chain " << c << " at " << P << " ranks");
      CHECK(placed[c] == stations[c]);
      const PointReading whole = Read(Guard(X), readings[c], q[c]);
      CHECK(SameBits(got[c].code, whole.code));
      CHECK(SameBits(got[c].kR, whole.kR));
      const std::size_t k =
          stations[c] ? StationCurvaturePieces(readings[c], stations[c], (all + P - 1) / P)
                      : 0;
      asked += k, long_pieces = (c == 1) ? k : long_pieces;
    }
    CHECK(pieces == asked);
    CHECK((P == 1 ? long_pieces == 1 : long_pieces >= 2));
    CHECK(told.pieces == asked);
    CHECK(told.cut == (P == 1 ? 0 : 1));
    CHECK(told.calls >= 1);
    // Coordinates that are not one a station: refused before any call.
    CHECK_THROWS_AS(SpreadStationCurvatures(
                        spread, X, of, stations, [&](std::size_t c)
                        { return std::vector<double>(stations[c] + 1, 0.5); }, place),
                    std::logic_error);
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 station curvature: a chain of 200,000 stations at 3,840 ranks",
          "[identificationv2][Serial]")
{
  // The scale of a chip: its longest chain beside short ones, cut by the rule at 3,840
  // ranks into one share a piece; each piece's item holds the reading and its own
  // stations, no more than the whole item, and their kernel replies are the whole item's.
  const std::vector<ChainReading> readings = Classify(HandChains());
  const ChainReading &r = readings[1];
  const double X = r.guard_X;
  const std::size_t n = 200000, P = 3840, share = (n + 3 * 500 + P - 1) / P;
  const std::vector<double> q = Coordinates(r, n);
  const std::string whole = PackStationCurvatureItem(X, r, q);
  const std::size_t H = whole.size() - sizeof(double) * n;
  const std::size_t k = StationCurvaturePieces(r, n, share);
  CHECK(k == (n - 1) / share + 1);
  PointReading cut, all;
  std::size_t bytes = 0;
  for (std::size_t j = 0; j < k; j++)
  {
    const std::size_t lo = StationPieceStart(j, n, k), hi = StationPieceStart(j + 1, n, k);
    const std::string item =
        PackStationCurvatureItem(X, r, std::span(q).subspan(lo, hi - lo));
    CHECK(hi - lo <= share);
    CHECK(item.size() <= whole.size());
    bytes += item.size();
    AppendReply(cut, StationCurvatureKernel(item));
  }
  CHECK(bytes == k * H + sizeof(double) * n);
  AppendReply(all, StationCurvatureKernel(whole));
  CHECK(SameBits(cut.code, all.code));
  CHECK(SameBits(cut.kR, all.kR));
}

TEST_CASE("IdentificationV2 station curvature: a call's replies are one a piece, each read "
          "to its end",
          "[identificationv2][Serial]")
{
  // Two pieces of one chain through the kernel: their replies read back are the whole
  // reading's slices; a reply too few or too many, one short, one with a byte after its
  // readings, or at the other piece's count, throws as a call that does not complete.
  const std::vector<ChainReading> readings = Classify(HandChains());
  const ChainReading &r = readings[0];
  const double X = r.guard_X;
  const std::vector<double> q = Coordinates(r, 40);
  const std::vector<std::size_t> counts{25, 15};
  const std::string a =
      StationCurvatureKernel(PackStationCurvatureItem(X, r, std::span(q).subspan(0, 25)));
  const std::string b =
      StationCurvatureKernel(PackStationCurvatureItem(X, r, std::span(q).subspan(25, 15)));
  const std::vector<PointReading> got =
      UnpackStationCurvatureReplies(std::vector<std::string>{a, b}, counts);
  REQUIRE(got.size() == 2);
  PointReading cut;
  Append(cut.code, got[0].code), Append(cut.code, got[1].code);
  Append(cut.kR, got[0].kR), Append(cut.kR, got[1].kR);
  const PointReading whole = Read(Guard(X), r, q);
  CHECK(SameBits(cut.code, whole.code));
  CHECK(SameBits(cut.kR, whole.kR));
  using Replies = std::vector<std::string>;
  for (const Replies &bad :
       {Replies{a}, Replies{a, b, b}, Replies{a, b.substr(0, b.size() - 1)},
        Replies{a + std::string(1, '\0'), b}, Replies{b, a}})
  {
    CHECK_THROWS_AS(UnpackStationCurvatureReplies(bad, counts), std::runtime_error);
  }
}

TEST_CASE("IdentificationV2 station curvature: the fair share is the ceiling of the "
          "stations over the ranks",
          "[identificationv2][Serial][Parallel]")
{
  // A chain of exactly ceil(S / P) stations, S not a multiple of P: one piece under the
  // share's ceiling, two under its floor. Read over the ranks, it is one piece; every other
  // chain is in the rule's pieces; at one rank nothing is cut.
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const std::vector<ChainReading> readings = Classify(HandChains());
    const double X = readings[0].guard_X;
    const std::size_t P = static_cast<std::size_t>(spread.Size()), others = 300 + 450;
    std::size_t L = (P == 1) ? 751 : 0;
    for (std::size_t l = 1; L == 0 && l <= others + 1; l++)
    {
      L = ((l + others) % P != 0 && (l + others + P - 1) / P == l) ? l : 0;
    }
    REQUIRE(L > 0);
    const std::size_t S = L + others, share = (S + P - 1) / P;
    CHECK(StationCurvaturePieces(readings[1], L, share) == 1);
    CHECK(StationCurvaturePieces(readings[1], L, S / P) == (P == 1 ? 1 : 2));
    const std::vector<std::size_t> stations{300, L, 0, 450};
    std::vector<const ChainReading *> of;
    std::vector<std::vector<double>> q;
    for (std::size_t c = 0; c < readings.size(); c++)
    {
      of.push_back(stations[c] ? &readings[c] : nullptr);
      q.push_back(Coordinates(readings[c], stations[c]));
    }
    std::vector<std::size_t> pieces(readings.size(), 0);
    std::vector<PointReading> got(readings.size());
    SpreadStationCurvatures(
        spread, X, of, stations, [&](std::size_t c) { return q[c]; },
        [&](std::size_t c, std::size_t first, const PointReading &r)
        {
          CHECK(first == got[c].code.size());
          Append(got[c].code, r.code), Append(got[c].kR, r.kR), pieces[c]++;
        });
    for (std::size_t c = 0; c < readings.size(); c++)
    {
      INFO("chain " << c << " at " << P << " ranks");
      CHECK(pieces[c] ==
            (stations[c] ? StationCurvaturePieces(readings[c], stations[c], share) : 0));
      const PointReading whole = Read(Guard(X), readings[c], q[c]);
      CHECK(SameBits(got[c].code, whole.code));
      CHECK(SameBits(got[c].kR, whole.kR));
    }
    CHECK(pieces[1] == 1);
  }
  spread.Finish();
}
