// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_READING_PACK_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_READING_PACK_HPP

#include <cstddef>
#include <functional>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

// A CHAIN'S READING IN THE SPREAD'S PACKED FORM (identificationv2spread.hpp): every member
// of ChainReading and of the types it holds, in their order, its parameters among them,
// read back as the same object to the bit. The two kernels of the root's spread that it
// opens:
//  kChainReading: X, one chain and its context nodes -> the chain's reading, by StageA and
//  StageB under the Guard of X (no sink), as Classify calls them a chain;
//  kStationCurvature: X, a chain's reading and its stations' reading coordinates -> each
//  one's code and kR, by Read under the Guard of X: one call a chain, or a piece of its
//  stations (SpreadStationCurvatures), as the device stage makes it.
void PackChainReading(SpreadWriter &w, const ChainReading &reading);
ChainReading UnpackChainReading(SpreadReader &in);

std::string PackChainReadingItem(double X, const StatementChain &chain,
                                 std::span<const double> others);
std::string ChainReadingKernel(std::string_view item);

std::string PackStationCurvatureItem(double X, const ChainReading &reading,
                                     std::span<const double> q);
std::string StationCurvatureKernel(std::string_view item);

// The pieces kStationCurvature reads a chain of `stations` stations in: one where it holds
// at most `share` stations, or where a hat weight of its reading's section density (ks) is
// not below 2^960 in magnitude; else ceil(stations / share). Each piece's item holds the
// reading and its own stations' coordinates: no larger than the whole chain's item, and
// held like any other item of the spread, one call at a time. Read answers each point from
// it and the chain alone but for HatSum's column count (the widest window of a call),
// which pads each point's terms with zeros: Fsum leaves zeros out and rounds the exact
// sum, and only where a partial overflows does its fallback read the count; weights below
// 2^960 (a B-spline weight is at most 2/3) leave every partial below 2^1023, so a piece's
// answer is the whole chain's at its stations.
std::size_t StationCurvaturePieces(const ChainReading &reading, std::size_t stations,
                                   std::size_t share);

// Piece j of n stations read in k pieces: [StationPieceStart(j, n, k), StationPieceStart(j
// + 1, n, k)), floor(j n / k) on.
std::size_t StationPieceStart(std::size_t j, std::size_t n, std::size_t k);

// The replies of one call of kStationCurvature, one a piece of counts[j] stations, each
// read to its end as that piece's code and kR. Throws where the replies are not one a piece
// or a reply holds other than its piece's readings (fewer, more, or bytes left after them).
std::vector<PointReading>
UnpackStationCurvatureReplies(std::span<const std::string> replies,
                              std::span<const std::size_t> counts);

// The chains' station readings over the ranks as kStationCurvature items, in calls of at
// most kSpreadCallBytes: chain c (in the chains' order; none where stations[c] is 0) read
// at coordinates(c), its stations[c] reading coordinates, whole or in
// StationCurvaturePieces pieces under the fair share ceil(S / P) of the S stations over the
// spread's P ranks; each piece's code and kR handed to place(c, its first station, its
// reading) as its call ends. Throws where a call does not complete or its replies are not
// its pieces' readings (UnpackStationCurvatureReplies). Returns the chains it cut (read in
// more than one piece), all its items (a whole chain or a piece) and its calls.
struct StationCurvatureSpread
{
  std::size_t cut = 0, pieces = 0, calls = 0;
};
StationCurvatureSpread SpreadStationCurvatures(
    const RootSpread &spread, double X, std::span<const ChainReading *const> readings,
    std::span<const std::size_t> stations,
    const std::function<std::vector<double>(std::size_t)> &coordinates,
    const std::function<void(std::size_t, std::size_t, const PointReading &)> &place);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_READING_PACK_HPP
