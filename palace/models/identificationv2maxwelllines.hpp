// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_LINES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_LINES_HPP

#include <array>
#include <cstdint>
#include <span>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"

namespace palace::identv2
{

class WalkMesh;

//
// THE LINE PIECES OF A MAXWELL FIELD (lane idv2-wire-mx, commit MX1b; contract 3.1 (1);
// design note P7M 2.2-2.4; ruling WM-R2 QM3): the cells a placed triangle's walk visited
// (WalkSettings::record_visits) clip its six segments exactly, and each held piece carries
// its Gauss points; the owner checks that the pieces it reads tile each segment (ledger
// L7). Not part of Palace's interface.
//
// A placed triangle's segments, in the stored vertex order: edge k (segment k = 0, 1, 2)
// from v_k to v_k+1 (MaxwellWall's local edge k), median k (segment 3 + k) from v_k to its
// a-orbit point a_k = A v_k + (1 - A) / 2 (v_k+1 + v_k+2), its stretches cut at
// kMedianStationB and kMedianStationCentroid.
inline constexpr int kLineSegments = 6;

// A SEGMENT OF A PLACED TRIANGLE: its ends p0, p1 (mesh units; the line E.dl is integrated
// along) and the lattice ends of its DECISION LINE (the line the cells clip): an edge's
// ends each moved by 2 tau toward the triangle's centroid, a chord inside the triangle, so
// that an edge on a crack, on the domain's wall or in a face plane is held by the cells on
// its triangle's side, the side the triangle's walk visits (settled wording, named for
// review); a median's is the median itself (inside its triangle but for its vertex). A
// piece's parameter t is the same on both lines.
struct LineSegment
{
  Point3 p0{}, p1{};
  Lattice3 q0{}, q1{};
};
std::array<LineSegment, kLineSegments> LineSegmentsOf(const PlacedTriangle &triangle,
                                                      const Lattice &lattice, double tau);

// ONE HELD PIECE [t0, t1] of a segment in a cell: the placement's owner rank and the
// triangle's index there (WalkVisit), the segment, a median's stretch (0 for an edge), the
// rank that holds the cell and the cell there.
struct LinePiece
{
  int owner = 0;
  std::int64_t triangle = 0;
  int segment = 0, stretch = 0, holder = 0, element = -1;
  double t0 = 0.0, t1 = 0.0;
};

// THE PIECES OF A RANK'S VISITS (not collective): every visited cell clips every segment of
// the triangle (ClipSegment on WalkMesh's lattice cell, the triangle's quantised frame n_t,
// e1, e2 for the ties: the 1D exactly-once rule, P7-R12, R47); a median's piece is cut at
// its stations. Ordered by (owner, triangle, segment, t0, t1).
std::vector<LinePiece> ClipVisitedLines(WalkMesh &walk, std::span<const WalkVisit> visits,
                                        double tau);

// THE GAUSS POINTS OF A PIECE (P7M 2.1): `rule` = GaussLegendre(LineGaussCount(p)), n =
// floor(p / 2) + 1 points, at x = p0 + t (p1 -
// p0); on an affine cell E.t of a Nedelec field of order p is of degree p - 1 along any
// line (the space's degree-p part is normal to x), so ceil(p / 2) points are exact and
// n is one more at even p: kept so that no served value moves (M1 MINOR-4); their
// reference coordinates in the holding cell (on its rank) by ExtendedReference
// (the cell's map extended: an edge's point lies within 2 tau of its cell) and their
// weights (t1 - t0) w_g / 2: the piece's integral of E.dl is SUM weight E(x) . (p1 - p0).
int LineGaussCount(int order);
struct LinePoint
{
  mfem::IntegrationPoint ip;
  double weight = 0.0;
};
std::vector<LinePoint> PieceGaussPoints(mfem::ParMesh &mesh, const LinePiece &piece,
                                        const LineSegment &segment,
                                        const GaussLegendreRule &rule);

// THE PIECES ON THEIR OWNERS (collective): every piece sent to its owner rank; there, the
// pieces of its triangles ordered by (triangle, segment, t0, t1, holder): the same order at
// every rank count and partition. A triangle index beyond 2^53 is a defect (it travels as a
// double).
std::vector<LinePiece> GatherLinePieces(std::span<const LinePiece> pieces, MPI_Comm comm);

// The same with each piece's values (MX2, the field form): `width` values a piece of
// `pieces` (values[width x i] on) travel beside it; `out` holds them in the returned
// pieces' order. Equal pieces (one holder's) keep the holder's order.
std::vector<LinePiece> GatherLinePieces(std::span<const LinePiece> pieces,
                                        std::span<const double> values, int width,
                                        MPI_Comm comm, std::vector<double> &out);

// THE SAME, READ IN PLACE (a memory form; the same pieces in the same order with the same
// values): the sender writes each record once, straight into its send buffer (its
// `values` are released before the exchange: they are taken by value), and the owner
// keeps the received records as they came: piece k's `width` values start at
// records[at[k]]. A value then exists once on its sender and once on its owner while the
// exchange runs, and once after it (the two forms above copy the values out). A rank
// whose records exceed one exchange's count (2^31 - 1 doubles) is a defect told on every
// rank.
struct GatheredLinePieces
{
  std::vector<LinePiece> pieces;  // ordered by (triangle, segment, t0, t1, holder)
  std::vector<double> records;    // as received: 7 + width doubles a piece
  std::vector<std::size_t> at;    // pieces[k]'s values: records[at[k]] on
  int width = 0;
  const double *Values(std::size_t k) const { return records.data() + at[k]; }
};
GatheredLinePieces GatherLinePiecesInPlace(std::span<const LinePiece> pieces,
                                           std::vector<double> values, int width,
                                           MPI_Comm comm);

// THE TILING OF ONE SEGMENT (ledger L7, contract 4): the pieces one triangle gives it,
// sorted by (t0, t1): the length of [0, 1] they leave uncovered and the length covered
// twice, each beyond kLineTilingTolerance (a crack's sliver, as the old route's); tiled:
// both 0.
inline constexpr double kLineTilingTolerance = 1.0e-10;
struct LineTiling
{
  double uncovered = 0.0, doubled = 0.0;
  bool tiled = false;
};
LineTiling TileSegment(std::span<const LinePiece> pieces);

// THE READERS OF A WALL'S EDGES (contract 3.1 (1); P7M C-M1; ruling P7M-R3): per edge of
// the wall (MaxwellWall::edges' order) the triangles whose pieces give its integral, each
// with its local edge and weight: its edge owner at 1; an edge with both ends SHEET
// vertices held by two triangles, both at 1/2 (each triangle's walk reads its own side: on
// a cracked sheet the mean of the two faces; elsewhere the two sides' tangential traces are
// one).
struct EdgeReader
{
  int triangle = 0, edge = 0;
  double weight = 1.0;
};
std::vector<std::vector<EdgeReader>> EdgeReaders(const MaxwellWall &wall,
                                                 std::span<const std::uint8_t> sheet);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_LINES_HPP
