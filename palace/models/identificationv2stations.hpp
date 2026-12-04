// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STATIONS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STATIONS_HPP

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace palace::identv2
{

//
// THE SECTIONS AT THEIR STATIONS (package P7, commit p7-5; design note 7.1, 7.3, 7.4, 7.5,
// 19.6; rulings P7-R4, P7-R5): a section owner's stretch on the device's edge polyline is
// cut at the current mesh's nodes on it; on each sub-interval the stored 2D section model
// is applied at p + 1 Gauss-Legendre stations (p the device order) and at p + 2 beside (the
// quadrature indicator). This unit is the arithmetic on data (compiled with floating-point
// contraction off, as the walk's): the rule, the breakpoints, the stations. Lengths in um.
//

// The n-point Gauss-Legendre rule on [-1, 1] (Newton's iteration on P_n from the
// asymptotic guesses, to the last bit of binary64): nodes ascending, weights summing to 2.
struct GaussLegendreRule
{
  std::vector<double> x, w;
};
GaussLegendreRule GaussLegendre(int n);

// The cumulative arclength at each point of a polyline (x y z a point): 0 at the first.
std::vector<double> PolylineArclengths(std::span<const double> polyline);

// The arclength of a point on the polyline: its projection onto the FIRST segment (in
// order) of least distance, when that distance is at most `tolerance` (a mesh node of the
// stretch; design note 7.1); std::nullopt otherwise. Clamped to the segment.
std::optional<double> ArclengthOnPolyline(std::span<const double> polyline,
                                          std::span<const double> arclengths,
                                          const std::array<double, 3> &point,
                                          double tolerance);

// THE BREAKPOINTS OF A STRETCH (design note 7.1, 7.5; rule I4 on the CURRENT mesh, P7-R5):
// the span's ends xi0 < xi1, the polyline's vertices strictly inside the span (the anchors,
// exact), and every mesh node's arclength in `mesh_xi` more than `tolerance` from the
// span's ends and from every anchor and from the mesh node kept before it (in ascending
// order): ascending, each sub-interval inside one polyline segment. The same bits from the
// same inputs in any order of `mesh_xi`.
std::vector<double> StationBreakpoints(std::span<const double> arclengths, double xi0,
                                       double xi1, std::vector<double> mesh_xi,
                                       double tolerance);

// ONE STATION (design note 7.1): its set (0: the p + 1 stations, 1: the p + 2 beside), its
// sub-interval and Gauss index, its arclength xi and weight w_j (sub-interval length / 2),
// its point on the polyline and the unit tangent of the polyline segment holding it.
struct Station
{
  int set = 0;
  std::size_t interval = 0;
  int gauss = 0;
  double xi = 0.0, weight = 0.0;
  std::array<double, 3> point{}, tangent{};
};

// THE STATIONS OF A STRETCH: per sub-interval of `breakpoints` (ascending), its p + 1
// stations then its p + 2, in Gauss order; the summation order of design note 19.6.
std::vector<Station> MakeStations(std::span<const double> polyline,
                                  std::span<const double> arclengths,
                                  std::span<const double> breakpoints, int order);

// A STATION'S FRAME (design note 7.3): its point p_j, n = MetalSide (e_z x t) / |e_z x t|
// (in plan, toward the key's metal side: own metal at x > 0 in the section frame) and up =
// s_z e_z (s_z = +1 where the owner's sheet's substrate side is the entry's, page B, H2;
// P6-R33). A knot (x, y) is placed at (p_j + x n + y up) x length_scale (um to the mesh's
// unit).
struct StationFrame
{
  std::array<double, 3> origin{}, normal{}, up{};
};
StationFrame FrameOfStation(const Station &station, int metal_side, int s_z);
std::array<double, 3> PlacedKnot(const StationFrame &frame, const double *xy,
                                 double length_scale);

// THE WALL'S SUB-SEGMENTS (design note 7.3, 7.4 (1)): the closed wall (segment k: knot k ->
// k + 1 mod n) cut into maximal straight runs of segments, broken at every knot where the
// direction turns (|d_a x d_b| > kWallTurnBar |d_a| |d_b| or d_a . d_b <= 0) and at both
// ends of every contact run (a knot of group >= 0 whose neighbour is of another group:
// where a cracked sheet can cross the wall, which the walk never crosses). Per sub-segment:
// its first knot and segment count, each of its knots' parameter t on it (0 at the first, 1
// at the last, the projection between), its unit inward normal in the section frame (the
// knots run counterclockwise: page N5). The same for every station. Throws on a wall with
// no break, fewer than three knots or a segment of zero length.
inline constexpr double kWallTurnBar = 1.0e-12;
struct WallSubSegment
{
  std::size_t first = 0, segments = 0;
  std::vector<double> t;
  std::array<double, 2> inward{};
};
std::vector<WallSubSegment> WallSubSegments(std::span<const double> xy,
                                            std::span<const int> group);

// THE SEEDS OF A PLACED SUB-SEGMENT P0 -> P1 (mesh units; design note 19.4 in 1D): the
// points P0 + 2 tau (d + m) and P1 + 2 tau (-d + m), d = (P1 - P0) / |P1 - P0| and m the
// placed inward normal: each 2 tau inside the sub-segment and toward the wall's inside, so
// that it is located off the crack or face the sub-segment ends on or lies in.
std::array<std::array<double, 3>, 2> SubSegmentSeeds(const std::array<double, 3> &p0,
                                                     const std::array<double, 3> &p1,
                                                     const std::array<double, 3> &inward,
                                                     double tau);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STATIONS_HPP
