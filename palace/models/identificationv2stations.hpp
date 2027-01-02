// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STATIONS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STATIONS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2walk.hpp"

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
// kWallTurnBar's basis: it bounds the sine of a turn. Knots written along one straight side
// turn by round-off only (a few 1e-16 in binary64, 1e3 times below the bar); the corners of
// the stored section squares turn by 90 deg. A turn below the bar taken as straight moves a
// knot off its run's line by at most 1e-12 of the segment's length: the load b moves by
// that order relative, far below the model's accuracy.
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

// THE EXACT CLIP OF A SUB-SEGMENT BY A CELL (design note 7.4 (1), 19.6; the walk's lattice
// and exactly-once rule in 1D, rulings P7-R12, P7-R47): its ends q0, q1 on the lattice; per
// face of the cell (canonical vertices, a slave face on its master's plane) the exact
// values v = N . (q - a) at both ends in 128-bit integers; both of the cell's side or 0
// with one of them: no cut; a crossing at t = v0 / (v0 - v1) in binary64 from the exact
// values (the same bits for the two cells of a face); both 0 (the sub-segment lies in the
// face's plane): the perturbed sign along `frame` (the placed inward normal, the direction,
// their product) decides. Held: t0 < t1 (a piece of positive length); a degenerate cell
// holds nothing.
struct SegmentPiece
{
  double t0 = 0.0, t1 = 1.0;
  bool held = false;
};
SegmentPiece ClipSegment(const LatticeCell &cell, const Lattice3 &q0, const Lattice3 &q1,
                         const std::array<Lattice3, 3> &frame);

// THE PER-PIECE FORM (design note 7.4 (2), (3)): a piece [t0, t1]'s p + 1 evaluation
// parameters (the Chebyshev points of the first kind, descending: all inside the piece) and
// the Lagrange interpolant of its p + 1 values there (the barycentric form), exact for a
// polynomial of degree p in t: the device field on a line through an affine cell.
std::vector<double> PieceParameters(double t0, double t1, int order);
double InterpolatePiece(std::span<const double> values, double t0, double t1, double u);

// One field's values on one piece of a sub-segment (p + 1, at PieceParameters).
struct PieceValues
{
  double t0 = 0.0, t1 = 0.0;
  std::vector<double> values;
};

// THE LOAD OF A SUB-SEGMENT (design note 7.4 (3), (4); the vertex form's b, P7-R23): per
// wall segment of the sub-segment (in order) and per piece meeting it (`pieces` sorted by
// t0, t1), the ceil((p + 2) / 2) Gauss points of their common part (exact for the degree p
// + 1 integrand phi g), g interpolated from the piece, added to the segment's two knots:
// b[i] += w g (1 - lambda), b[i + 1] += w g lambda, w in um (`length` the sub-segment's,
// um).
void AddSubSegmentLoad(const WallSubSegment &sub, std::size_t knots, double length,
                       std::span<const PieceValues> pieces, int order,
                       std::vector<double> &b);

// The part of [0, 1] no piece covers (the union of the sorted pieces), a fraction.
double UncoveredFraction(std::span<const PieceValues> pieces);

//
// THE MESH SIDE (identificationv2stationwalk.cpp, compiled as the walk's unit: MFEM's face
// tables through WalkMesh): the stretches of a DEVELOPER LIST, the current mesh's nodes on
// them, the 1D walk of the placed walls' sub-segments, the per-piece values, the K-vector
// and the owner's station sum. No product path calls it yet (the wiring is commit p7-6's).
//

// One section owner of the developer list (the lane's contract 1): its canonical index, the
// section build's name, the device's edge polyline (x y z a point, um) and the span [xi0,
// xi1] of arclength on it, the metal side (+1: n = e_z x t, the left of the polyline's
// sense) and the owner's sheet's substrate side, per stored group its reading points (x y z
// each, um; group 0 first): THE GROUPS MAP, read by position (rulings P7-R33, P7-R35).
// `fallback`: the word that sends the owner to the fallback (empty: served).
struct SectionStretch
{
  std::int64_t owner = -1;
  std::string build;
  std::vector<double> polyline;
  double xi0 = 0.0, xi1 = 0.0;
  int metal_side = 1, substrate_side = 1;
  std::vector<std::vector<double>> group_points;
  std::string fallback;
  // The served build's contact places the lookup did not read (WR-R54; ContactPlaceBit) BY
  // PIECE of the stretch (WR-R75: the run kept whole): piece k from places_xi[k] (um along
  // the polyline; increasing, the first 0) to the next's or xi1; empty: every place read.
  std::vector<double> places_xi;
  std::vector<std::uint8_t> unread_places;
};

// The places not read at arclength xi (um) of the stretch: the last piece starting at or
// before xi (a station at a piece's start reads that piece); 0 without pieces.
std::uint8_t UnreadPlacesAt(const SectionStretch &s, double xi);

// {"Stretches": [{"Owner", "Build", "Polyline", "Span", "MetalSide", "SubstrateSide",
// "GroupPoints"}]}: every field required, typed and finite, no other field, owners strictly
// increasing, a polyline of two points or more with no segment of zero length, 0 <= xi0 <
// xi1 <= its length, the sides -1 or +1, every group at least one point. Throws
// std::runtime_error naming what fails.
std::vector<SectionStretch> ParseStretchList(const nlohmann::json &list);

// Each stretch's work for the owner blocks (design note 19.2; a gap of wording: the
// stations are not known before the mesh nodes are): ceil((xi1 - xi0) / R), at least 1.
std::vector<std::int64_t> StretchWork(const std::vector<SectionStretch> &stretches,
                                      double R);

// THE STATIONS ON THE CURRENT MESH (design note 7.1, 7.5; rulings P7-R5, P7-R58): every
// rank reads its own vertices from the nodes (WalkVertex), takes those within `tau` (um) of
// a stretch's polyline and sends their arclengths to the stretch's owner rank (`rank_of`,
// per stretch of the list: OwnerBlocks's); the owner makes the breakpoints
// (StationBreakpoints) and the stations (MakeStations at `order`, the device field's). Per
// stretch of the list, on its owner rank (elsewhere empty). Collective. A RANK'S PART OF
// THE LIST: with `global` given, the list is the rank's part of the pass's whole list (its
// own stretches whole and, of every other stretch whose StretchVertexBox meets its
// MeshVertexBox, the polyline and the span), in the whole list's order, global[i] the
// index of stretch i there (increasing; a vertex's message names its stretch by it). A
// stretch left out of the part fails the box test of every vertex of the rank, so the
// stations are the whole list's, bit for bit. A message naming a stretch its owner does
// not hold stops the run on every rank, the first such stretch and its rank named
// (std::runtime_error, StopOnAnyRank).
struct StretchStations
{
  std::vector<double> breakpoints;
  std::vector<Station> stations;
};
std::vector<StretchStations> StationsOnMesh(mfem::ParMesh &mesh,
                                            const std::vector<SectionStretch> &stretches,
                                            std::span<const int> rank_of, int order,
                                            double length_scale, double tau,
                                            std::span<const std::int64_t> global = {});

// The box a vertex is tested against before a stretch's polyline is read: the polyline's
// hull widened by `tau` (um; x y z low, then high; +inf / -inf with no point).
std::array<double, 6> StretchVertexBox(std::span<const double> polyline, double tau);

// The hull of this rank's mesh vertices as StationsOnMesh reads them (WalkVertex over
// `length_scale`: um; low, then high; +inf / -inf on a rank with no vertex).
std::array<double, 6> MeshVertexBox(mfem::ParMesh &mesh, double length_scale);

// THE 1D WALK'S SETTINGS (the lane's contract 5; mesh units): tau = kInFaceToleranceOverR R
// (the seeds' and the probes' offsets 2 tau), delta_out = kDeltaOutOverR R (the box reach
// of the walk, and THE CLIP BAR: a station whose wall no piece covers over more than
// delta_out is CLIPPED); length_scale: um to the mesh's unit; t_um the matching tolerance
// (um; the contact runs' readable bar 2 t, ContactReadable: rulings WR-R27, WM-R12).
// consume_amplitudes: a station's amplitudes at a field are dropped once its energies are
// formed; their one later reader, the run's cell form energy, reads the p + 1 stations
// (set 0) of a build whose cell form is read (D-READ), whose term (OwnedCellEnergy over the
// owned slot 0) is formed first.
struct StationWalkSettings
{
  double tau = 0.0, delta_out = 0.0, length_scale = 1.0, t_um = 0.0;
  bool consume_amplitudes = false;
};

// ONE STATION AT ONE FIELD (design note 4.1, 7.4): the load b (one value a knot; emptied
// once the K-vector is formed from it: Q3, ruling WR-R58), the
// K-vector a = (alpha, beta) in the stored row order, the energies per interface type over
// the owned slot 0 (J per 1-um slice); `cell`, the cell form's energy over the owned slot 0
// where it is formed in the walk (consume_amplitudes; the amplitudes then emptied). A
// STATION: CLIPPED when its uncovered wall length
// (um) exceeds the clip bar (ruling BR-R1 (2a) = P10BC-R15: left out of the sums, counted;
// the fallback is commit p7-7's); per field its values.
struct StationField
{
  std::vector<double> load, amplitudes;
  std::vector<TypeEnergy> energies;
  std::optional<double> cell;
};
struct StationRecord
{
  bool clipped = false;
  double uncovered = 0.0;
  std::vector<StationField> fields;
};

// ONE OWNER'S APPLICATION (design note 19.6): `fallback` empty or its word (LISTING, STAMP,
// SECTION: the build is not a BUILT section); per station its record; per field the group
// potentials (CONDUCTORS by ReadGroupPotentials's rule: then that field's sums are empty)
// and THE STATION SUMS U_T over the stations not clipped, of the p + 1 stations [0] and of
// the p + 2 [1], each summed over the sub-intervals in order, a sub-interval's stations in
// Gauss order: w_j E_T(j), J; the clipped stations' count and weight (um) per set.
// On a clipped stretch the two sets leave out different lengths, so their difference is
// no indicator until p7-7's fallback serves the clipped weights of both (owed to p7-7).
struct StretchApplication
{
  std::size_t stretch = 0;
  std::string fallback;
  std::vector<StationRecord> stations;
  std::vector<GroupPotentials> groups;
  std::vector<std::array<std::vector<TypeEnergy>, 2>> sums;
  std::array<std::size_t, 2> clipped = {0, 0};
  std::array<double, 2> clipped_weight = {0.0, 0.0};
  // THE CONTACT CHECK (rulings WR-R27, WM-R12 (3), WR-R83): per field the largest departure
  // of a readable contact run over the stations, over the drive (ContactRunDeparture; NaN:
  // not read); beyond kRoundOffBar the run is CONDUCTORS at that field. `spread`: per field
  // the largest group spread over the drive (NaN: none finite), the printed margin of the
  // spread check. `sliver`: a contact run of the section is not readable (CONTACT-SLIVER,
  // counted; the run still served).
  std::vector<double> contact, spread;
  bool sliver = false;
  // THE PLACES NOT READ (ruling WR-R54): the section's contact runs at the places the
  // lookup did not read (left out of the check), those places, and the groups that had a
  // readable run and are left with none (the check blind there). Counts in double, summed
  // over the stretch's pieces of places (WR-R75).
  double unread_runs = 0.0, unread_places = 0.0, blind_groups = 0.0;
  // THE WALLS CENSUS'S KNOTS READ FROM THEIR WALKED LEAVES (WalkedKnotEdges): per station
  // one value a knot of the wall, its leaf's longest edge where that leaf alone holds the
  // knot, NaN where the census locates it; read and freed by the census's section hook.
  std::vector<std::vector<double>> knot_edges;
};
// ONE STATION'S CONTACT CHECK (rulings WR-R27 (2), WR-R32; the Maxwell route's unit): the
// potential at the wall's contact knots from `wall`'s pieces (the piece holding the knot's
// parameter; NaN at a free knot), V = ReadableGroupPotentials over `groups`, and the
// departure ContactRunDeparture of the readable `runs` against V over the drive `drive`
// (the excitation's largest |phi|: ruling WR-R83); +inf where a readable run's reading knot
// is uncovered (no piece holds it).
double SectionContactDeparture(std::span<const ContactRun> runs,
                               std::span<const WallSubSegment> subs,
                               std::span<const int> group,
                               const std::vector<std::vector<PieceValues>> &wall,
                               double drive, std::size_t groups);

// THE SECTION INTEGRAND (rulings WM-R4, WM-R6): an optional replacement of what a piece
// sends and of how its owner reads one station's wall; an empty member: today's arithmetic.
// `piece`, on the piece's cell's rank: the p + 1 values of `field` (may be null) the piece
// sends, written into `values` (one a parameter; `ip` their reference points in `cell`; the
// item p0 -> p1, mesh units). `station`, on the owner: one station's wall (application
// `app`, station `j`) at field `field`, per sub-segment in order (`lengths` theirs, um) its
// pieces sorted by (t0, t1): their values made the potentials at their parameters, and
// `groups` the station's group potentials (conductors: the run is CONDUCTORS at that
// field). With `station` the probes are not walked and the application's groups hold zeros
// (the reading: the caller's). `feet` (ruling WM-R28; optional), on the owner: per
// application and station, extra segments in the stored section's coordinates (x0, y0 ->
// x1, y1; the side n_x, n_y that holds a segment lying in a face's plane), placed by the
// station's frame and walked with its wall by the same walk, never loaded; before `station`
// at each field, `foot` receives each extra segment's pieces (in the order given, sorted by
// (t0, t1)). `feet` also takes the station's contact places the lookup did not read
// (UnreadPlacesAt, rulings WR-R54, WR-R75; WM-R37). Without `feet` the walk is
// bit-equal.
struct SectionIntegrand
{
  std::function<void(const mfem::ParGridFunction *field, int cell,
                     std::span<const mfem::IntegrationPoint> ip,
                     const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                     std::span<double> values)>
      piece;
  // Optional, in place of `piece` when set (the same rank): every field's values of the
  // piece at once, values[f * ip.size() + q] = what `piece` writes for fields[f] at ip[q],
  // to the bit.
  std::function<void(std::span<const mfem::ParGridFunction *const> fields, int cell,
                     std::span<const mfem::IntegrationPoint> ip,
                     const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                     std::span<double> values)>
      pieces;
  std::function<void(std::size_t app, std::size_t j, std::size_t field,
                     const StoredBuild &build, std::span<const WallSubSegment> subs,
                     std::span<const double> lengths,
                     std::vector<std::vector<PieceValues>> &wall, GroupPotentials &groups)>
      station;
  std::function<std::vector<std::array<double, 6>>(
      std::size_t app, std::size_t j, const StoredBuild &build, std::uint8_t unread_places)>
      feet;
  std::function<void(std::size_t app, std::size_t j, std::size_t field,
                     std::vector<std::vector<PieceValues>> &&pieces)>
      foot;
};

// THE HOLDERS MADE IN ONE APPLICATION OF THE SECTIONS (a memory count in bytes, log only:
// no value, count or choice reads it), a rank's, each as its vectors' sizes at its
// largest: the seeds and their records, the walked pieces with their cells' visits, the
// values' exchange's records sent and got, the pieces by owned item, the walk's and the
// locator's tables; `at_exchange`: the seeds, their records and the walked lists still held
// (their capacities) when the values' exchange starts.
struct SectionApplicationBytes
{
  double seeds = 0.0, walked = 0.0, sent = 0.0, got = 0.0, pieces = 0.0, tables = 0.0,
         at_exchange = 0.0;
};

// THE WALK'S CARRIED STOP: what ApplySectionsAtStations throws, after the walk's last
// collective step, for a stop this rank raised in a step of its own.
struct SectionWalkStop : std::runtime_error
{
  using std::runtime_error::runtime_error;
};

// THE SECTIONS AT THEIR STATIONS OF THIS RANK'S BLOCK (design note 7.3, 7.4, 19.6): per
// stretch the owner rank holds (rank_of), each station's wall placed and cut into its
// sub-segments, each group's reading points as probes 2 tau long along +e_z; each item
// seeded at both ends (DistributedPointLocator) and walked through face neighbours (local,
// ghost: shipped to its rank in the next round) whose box expanded by delta_out meets it,
// never across a crack or the domain's wall; every cell it reaches clips it (ClipSegment on
// WalkMesh's lattice cell) and evaluates each field at the p + 1 parameters of its piece
// (ExtendedReference from the nodes); one record a piece to the owner, which sorts an
// item's pieces by (t0, t1) and assembles b in the fixed order: BIT-EQUAL at every rank
// count and partition given the same field. `excitation`: per field its largest potential
// (the group spread's bar). Scalar fields; with `integrand` any fields it reads
// (`excitation` then unread: it may be empty). `bytes`: its holders' bytes (log only;
// null: not counted). Collective. A stop this rank raises in it (its items, floods, pieces'
// values or assembly) leaves it on this rank only, after the values' exchange, its last
// collective step, which it still takes part in, as a SectionWalkStop: the caller tells it
// on every rank. Any other exception (one raised inside a collective step) leaves as it
// comes.
std::vector<StretchApplication> ApplySectionsAtStations(
    mfem::ParMesh &mesh, const std::vector<SectionStretch> &stretches,
    std::span<const int> rank_of, const std::vector<StretchStations> &stations,
    const HeldEntries &held, std::span<const mfem::ParGridFunction *const> fields,
    std::span<const double> excitation, const StationWalkSettings &settings,
    const SectionIntegrand &integrand = {}, SectionApplicationBytes *bytes = nullptr);

// THE BINARY64 DEVELOPER DUMP OF THE SECTIONS (design note 14, T18-a; ruling P7-R13; the 3D
// form's OwnerDumpFiles, followed): one OwnerDumpRecord a served station and field (owner,
// field, the build; no vertex values: a section's wall reads pieces, not vertices; the load
// b, the group potentials with V_ref first, the amplitudes, the energies), in the order
// (owner, field, station), gathered on the root; and stations.npy ('<f8', one row a record:
// xi, weight, uncovered (um), clipped (0 or 1), set, sub-interval, Gauss index) in the same
// order. The files on the root (empty elsewhere), for WriteOwnerDump. Collective.
std::map<std::string, std::string>
StationDumpFiles(const std::vector<StretchApplication> &apps,
                 const std::vector<SectionStretch> &stretches,
                 const std::vector<StretchStations> &stations, MPI_Comm comm);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STATIONS_HPP
