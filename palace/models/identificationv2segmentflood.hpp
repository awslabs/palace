// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SEGMENT_FLOOD_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SEGMENT_FLOOD_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"

namespace mfem
{

class ParMesh;

}  // namespace mfem

namespace palace::identv2
{

class WalkMesh;

//
// THE GENERAL SEGMENT FLOOD (lane idv2-wire-mx, commit MX2b; ruling WM-R5 Q1): a segment
// walked from its seed cells through the face neighbours whose box, expanded by a
// tolerance, meets it (local, or a ghost: forwarded to its rank in the next round, once),
// never across a crack or the domain's wall; every cell it reaches clips it exactly
// (ClipSegment on WalkMesh's lattice cell: a property of the cell and the segment, the same
// bits on every rank). It is the station walk's flood (identificationv2stationwalk.cpp,
// SegmentWalker and WalkSegments) as a function of a segment, its seeds and the tolerance:
// the same record, frame, box test and order, pinned bit for bit against it by
// test-identificationv2segmentflood.cpp; the station walk calling this one is MINORS-OWED
// 163. Not part of Palace's interface.
//

// A SEGMENT TO FLOOD: its ends p0 -> p1 and a vector m not parallel to it (mesh units). A
// segment lying in a face's plane is held by the side its frame decides: the quantised
// directions of m, d = (p1 - p0) / |p1 - p0| and (m x (p1 - p0)) / |m x (p1 - p0)|
// (QuantiseDirection), the station walk's frame with m its placed inward normal.
struct FloodSegment
{
  Point3 p0{}, p1{}, m{};
};

// A SEED: the calling rank's segment `segment` starts its flood in the local element
// `element` of rank `rank`.
struct FloodSeed
{
  std::size_t segment = 0;
  int rank = -1, element = -1;
};

// ONE FLOODED SEGMENT ON A RANK THAT IT REACHED: the asking rank (`owner`) and the
// segment's index there (`id`), its ends and m as sent, the local cells it visited
// (sorted; a visited cell need not hold a piece) and each held piece (t0 < t1) with its
// local cell, in the order the flood clipped them.
struct FloodedSegment
{
  int owner = 0;
  std::int64_t id = 0;
  Point3 p0{}, p1{}, m{};
  std::vector<int> visited;
  std::vector<std::pair<int, SegmentPiece>> pieces;
};

// THE SEEDS BY POSITION (collective): per point (3 values a point, mesh units) of the
// calling rank's segment segment_of[i], the cell DistributedPointLocator finds (no gslib
// fallback); a point it finds in no cell gives no seed (the station walk's seeding).
std::vector<FloodSeed> LocateFloodSeeds(mfem::ParMesh &mesh, std::span<const double> points,
                                        std::span<const std::size_t> segment_of);

// THE FLOOD (collective): every rank's segments walked from their seeds (a segment without
// a seed reaches no cell); per rank the segments it reached, ordered by (owner, id).
// `delta_out` (mesh units) expands every cell's box. A seed naming a segment the rank does
// not have, or a rank or element out of range, is a defect told on every rank before the
// first exchange (StopOnAnyRank: std::runtime_error on every rank).
std::vector<FloodedSegment> FloodSegments(WalkMesh &walk,
                                          std::span<const FloodSegment> segments,
                                          std::span<const FloodSeed> seeds,
                                          double delta_out);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SEGMENT_FLOOD_HPP
