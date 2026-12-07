// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_APPLICATION_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_APPLICATION_HPP

#include <array>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace palace::identv2
{

//
// THE ARRAY CORE OF THE APPLICATION OF STORED RESPONSES (package P7; design note 2, 4.1,
// 21): plain binary64 arrays in and out, no mesh, no file. A stored entry is a P1 wall (the
// triangles of a window or corner cut, or the closed polyline of a section model), the
// contact group of each vertex, the drive basis (one lift per group but the reference, then
// the K wall modes) and the responses Q over that basis. Its translation unit is compiled
// with floating-point contraction off, as P1's array units (palace/CMakeLists.txt).
//

enum class StoredRowKind : std::uint8_t
{
  kLift,
  kMode
};

// One stored response (SPEC S1.59): the symmetric matrix Q over the basis rows (row-major)
// of one interface type in one owned slot, and Palace's energy of the entry's CHECK source
// for it where the store keeps one.
struct StoredResponse
{
  int slot = 0;
  std::string type;
  std::vector<double> Q;
  std::optional<double> check_energy;
};

// A sub-slot of a corner cut (design note 21): its slot id and its piece of the
// representative's stretch, a polyline in the entry's frame (x, y, z per point; neither its
// sense nor the sub-slots' stored order is read, ruling P7-R24).
struct StoredSubSlot
{
  int slot = 0;
  std::vector<double> polyline;
};

// A stored entry as arrays (design note 2.1, 2.2). wall_dimension 2: a window or corner
// cut, triangles, x y z per vertex in the entry's frame; 1: a section model, the segments
// of its closed wall, x y per knot in the section's plane. group: per vertex its contact
// group, -1 on the free wall, 0 for the reference conductor (which has no lift). The rows
// of the drive basis are in the stored order, one value per vertex each; a lift's row_group
// is its group (1 or more), a mode's -1.
struct StoredEntry
{
  int wall_dimension = 2;
  std::vector<double> X;
  std::vector<int> cells;
  std::vector<int> group;
  int groups = 1;
  std::vector<StoredRowKind> row_kind;
  std::vector<int> row_group;
  std::vector<double> rows;
  std::vector<StoredResponse> responses;
  std::vector<double> check_combination;  // the CHECK source over the rows; empty: none
  std::vector<StoredSubSlot> sub_slots;   // a corner cut's; empty: none
};

// The bars of the at-load checks (design note 2.4; named settings, S0.6): the modes
// M-orthonormal on the wall's own P1 mass; each Q symmetric relative to its largest entry;
// the CHECK source's c^T Q c against Palace's energy of it.
inline constexpr double kStoredModeOrthonormalityBar = 1.0e-10;
inline constexpr double kStoredResponseSymmetryBar = 1.0e-12;
inline constexpr double kStoredCheckEnergyBar = 1.0e-9;

// What the load makes of an entry (design note 2.4, 4.1): accepted, or refused to the
// fallback with reason STAMP (SPEC S1.57), the check that failed in `refusal` and its name
// in `check` (the schema page's R8 / R9: BASIS, ORTHONORMAL, SYMMETRY, CHECK; STRUCTURE for
// the sizes, indices and finite values the store reader checks before); the mode rows and
// each group's lift row (-1 for the reference group) in the stored order; the mass products
// of the gauge, made at load (design note 4.1, the vertex form, ruling P7-R23): M 1 and,
// per group k = 1 .. G - 1, M l_k (l_k the whole lift row; block k - 1), one value per
// vertex each (G vectors of the wall's size an entry). Nothing is recomputed from a basis:
// the stored rows are the ones the responses are over.
struct PreparedEntry
{
  bool accepted = false;
  std::string refusal;
  std::string check;
  std::vector<int> mode_row;
  std::vector<int> lift_row;
  std::vector<double> mass_reference;
  std::vector<double> mass_lift;
};
inline constexpr const char *kStoredEntryRefusalReason = "STAMP";

// M v on the wall's own P1 mass, one value per vertex: per triangle |T| / 12 (1 + delta_ij)
// (the offline wallbasis.surface_fem), per segment |S| / 6 (1 + delta_ij).
std::vector<double> WallMassProduct(const StoredEntry &entry, std::span<const double> v);

// THE AT-LOAD CHECKS (design note 2.4), once per entry and run: the sizes and indices;
// every value finite; rows = lifts + K with one lift for each group but the reference;
// every mode 0 on every contact vertex and every lift 1 on its group's contacts and 0 on
// the others'; the modes M-orthonormal; each Q symmetric; the CHECK source's c^T Q c
// against its stored energy. A failure refuses the entry; an accepted one carries its
// mass products.
PreparedEntry PrepareStoredEntry(const StoredEntry &entry);

// THE PROJECTION IN THE REFERENCE CONDUCTOR'S GAUGE (design note 4.1; SPEC S1.61, S1.62;
// decision 2427): the L2 projection of g onto the wall with the contact vertices at their
// conductors' potentials, from the load b (b_i = the wall integral of phi_i g, one value
// per vertex; the contact rows of b are not read) and each group's potential (group 0's is
// V_ref). Returns a = (alpha, beta) in the stored row order: alpha_k = V_k - V_ref and
// beta = Z^T r over the free vertices, r = b - V_ref (M 1) - sum_k alpha_k (M l_k) formed
// at each free vertex first (the vertex form), summed in vertex and group order (no mass
// inverse). Throws on a refused entry or a size mismatch.
std::vector<double> ProjectWallLoad(const StoredEntry &entry, const PreparedEntry &prepared,
                                    std::span<const double> b,
                                    std::span<const double> group_potentials);

// a^T Q a over the stored rows (row-major Q), summed row by row in the stored order.
double ResponseEnergy(std::span<const double> Q, std::span<const double> a);

// The energies per slot of a member served by the entry (design note 4.1): for each
// interface type, in the order of its first stored response, the sum of a^T Q a over the
// responses whose slot is one of `owned_slots`, in the stored order.
struct TypeEnergy
{
  std::string type;
  double energy = 0.0;
};
std::vector<TypeEnergy> OwnedSlotEnergies(const StoredEntry &entry,
                                          std::span<const double> a,
                                          std::span<const int> owned_slots);

// G-R6 (design note 21; rulings P7-R10, Q18 (A), P7-R24): which of the representative's
// stored sub-slots serve a corner member. `member_stretch` = the member's owned stretch
// mapped into the entry's frame (a polyline, x y z per point); t = the matching tolerance.
// A sub-slot goes to the member when the midpoint of its polyline (by length) lies within
// t of the stretch. THE COVER READS NO STORED ORDER: the assigned sub-slots are chained
// along the stretch by their geometry (by their midpoints' positions on it, each run in
// the stretch's sense). UNCOVERED = the stretch's length less the length of it that the
// sub-slots' spans cover (an interior gap counts); EXCESS at each end = the chain's length
// beyond the stretch's end. UNCOVERED or an EXCESS above kSubSlotEndBound x t, or no
// sub-slot assigned: the member goes to the fallback, reason SLOTS. `covered`: the union of
// the assigned sub-slots' spans along the stretch (closed intervals of arclength, merged,
// increasing; the intervals UNCOVERED reads): a point of the stretch outside them is the
// member's OWN-STRETCH (ruling P7-R72; the wiring's cells).
inline constexpr double kSubSlotEndBound = 2.0;
inline constexpr const char *kSubSlotRefusalReason = "SLOTS";
struct SubSlotAssignment
{
  std::vector<int> slots;  // the assigned sub-slots' ids, in their order along the stretch
  double uncovered = 0.0;
  double excess[2] = {0.0, 0.0};
  bool to_fallback = false;
  std::vector<std::array<double, 2>> covered;
  std::vector<std::array<double, 2>>
      spans;  // per assigned sub-slot (as `slots`): [from, to]
};
SubSlotAssignment AssignSubSlots(const StoredEntry &entry,
                                 std::span<const double> member_stretch, double t);

// THE PLACE OF A POINT ON A STRETCH (ruling P7-R72; the wiring's cells): the polyline of
// `stretch` (x y z per point, as AssignSubSlots reads it) nearest to p (the first of equal
// distance) and p's nearest point there (its arclength, as AssignSubSlots places the
// sub-slots' ends): true (IN) when an interval of that polyline's `covered` (closed) holds
// it, false (OWN-STRETCH) else. std::invalid_argument: the two lists' sizes differ.
bool CoveredOnStretch(const std::vector<std::vector<double>> &stretch,
                      const std::vector<std::vector<std::array<double, 2>>> &covered,
                      const double *p);
// THE SUB-SLOT OF A POINT ON A STRETCH (the wiring's per-entry rows; ruling WR-R9 Q12):
// p placed as CoveredOnStretch places it; {its polyline, the index in spans[polyline]
// (AssignSubSlots' `spans` of that polyline, in their order) of the first span (closed)
// holding it}; the index -1 where none holds it (then CoveredOnStretch is false on the
// covered intervals of the same assignments: they are the spans' union).
// std::invalid_argument: the two lists' sizes differ.
std::array<std::int64_t, 2>
SpanOnStretch(const std::vector<std::vector<double>> &stretch,
              const std::vector<std::vector<std::array<double, 2>>> &spans,
              const double *p);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_APPLICATION_HPP
