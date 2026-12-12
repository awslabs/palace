// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_CUT_CELL_RULE_HPP
#define PALACE_MODELS_CUT_CELL_RULE_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <span>
#include <utility>
#include <vector>
#include <mfem.hpp>

namespace palace::cutcell
{

// The cut-cell rule of the energy-consistent total (design note v2 (e2) (i) with its
// errata E1 and E6): the integral over a cell C (the points within R of the Signature
// segments whose foot belongs to one owned slot) of a field's density, by red sub-elements,
// the field's own order-q rule on every sub-element and the cell's indicator at the rule's
// points, at levels 2 and 3 (the value is level 3's, the bar |X(3) - X(2)|).

// The levels of the rule (ERRATA E1): the rule's value and its bar.
inline constexpr std::array<int, 2> kLevels = {2, 3};

// One segment of a cell's Signature: its slot and the segment from first to first +
// direction, in the mesh's nondimensional coordinates. A zero direction is a point site
// (a section's edge in 2D).
struct Segment
{
  int slot;
  std::array<double, 3> first, direction;
};

// The indicator of the cell of one owned slot: chi(x) = 1 iff the nearest segment is within
// radius and its slot, ties within tie_tolerance taken by the smaller slot, is the owned
// one: InterfaceOwnershipPartition::SelectSlot's distance and tie. Distances are taken in
// the mesh's dimension (2 or 3).
class CellIndicator
{
  std::vector<Segment> segments;
  std::vector<double> length_squared;
  double radius, tie_tolerance;
  int slot, dimension;
  // B2 (ruling WR-R58): above kTreeFrom segments, a tree of boxes over them (a node's box
  // holds its segments tree_order[begin, end) widened by tree_margin, a bound of the
  // round-off; a leaf at most kTreeLeaf of them): Nearest descends it nearest box first and
  // passes a box beyond its bound: the scan's best and foot, bit for bit (NearestByTree).
  struct TreeNode
  {
    std::array<double, 3> lo, hi;
    std::int32_t begin, end, left, right;
  };
  static constexpr std::size_t kTreeFrom = 64, kTreeLeaf = 8;
  std::vector<TreeNode> tree;
  std::vector<std::int32_t> tree_order;
  double tree_margin = 0.0;
  std::int32_t BuildTree(std::int32_t begin, std::int32_t end);
  void NearestByTree(const double *x, double &best, int &foot) const;

public:
  CellIndicator(std::vector<Segment> segments, double radius, double tie_tolerance,
                int slot, int dimension);

  double Radius() const { return radius; }
  int Slot() const { return slot; }
  int Dimension() const { return dimension; }
  bool Empty() const { return segments.empty(); }
  // The segments' count, a segment's slot and the tie tolerance (the multi-slot routine's
  // one-pass minima and its sub-elements' lists read them).
  std::size_t Size() const { return segments.size(); }
  int SegmentSlot(std::size_t k) const { return segments[k].slot; }
  double TieTolerance() const { return tie_tolerance; }

  // The indicator at a physical point.
  bool Contains(const double *x) const;

  // Contains' geometry, free of the owned slot: the nearest distance of a point and, when
  // it is within radius, its foot slot (the smallest slot within tie_tolerance of it; else
  // INT_MAX): Contains(x) = best <= radius and foot = Slot().
  void Nearest(const double *x, double &best, int &foot) const;

  // A ball (center c, radius r) proved wholly in the cell (+1), wholly out (-1), or
  // undecided (0), by the 1-Lipschitz distances to the owned and the other slots.
  int Classify(const double *c, double r) const;

  // Classify's minima at c for each of `slots` (the segments of slots[i] in owned[i], the
  // others in other[i]) and its decision from one slot's minima: Classify(c, r) =
  // Decide(owned, other, r) with this cell's own slot's minima.
  void SlotMinima(const double *c, const std::vector<int> &slots,
                  std::vector<double> &owned, std::vector<double> &other) const;
  int Decide(double owned, double other, double r) const;

  // The same cell with only the segments within radius + 2 r of c: exact for the
  // indicator and the classification inside the ball (c, r).
  CellIndicator Near(const double *c, double r) const;

  // The distance of a point to one segment (the ownership reader's formula).
  double Distance(const double *x, std::size_t k) const;
};

// The rules of one element at levels 2 and 3: points in the element's reference element,
// weights = the reference weight x the indicator (the caller multiplies by |J|).
struct ElementRules
{
  std::array<mfem::IntegrationRule, 2> level;
};

// PRUNED is the product's rule; UNIFORM samples every sub-element (a test's reference).
enum class Mode
{
  PRUNED,
  UNIFORM
};

// The field's rule order on a sub-element for a field of order p: 2p - 2 on an affine
// element, plus the order of |J| on a curved one (as Palace's own rule adds it).
int FieldRuleOrder(int field_order, const mfem::ElementTransformation &T);

// THE ROUTINE: the rules of one simplex element (tetrahedron or triangle) at levels 2 and 3
// for the cell. Returns false (and empty rules) when the element does not meet the cell.
// Nothing is cached: the rule is a function of the element's geometry and the cell only.
bool BuildElementRules(mfem::ElementTransformation &T, const CellIndicator &cell,
                       int rule_order, ElementRules &rules, Mode mode = Mode::PRUNED);

// The work of the routine for several slots on this process (ruling WR-R33's stage line):
// the elements with an owned slot, their (element, owned slot) pairs, the segments near
// them (summed over the elements), the sub-element balls classified, the rule points
// sampled (each once for all slots of its element) and kept (both levels), the elements
// whose rules a rebuild took from held rules (RebuildPartitionCellRules: nothing sampled
// for them), and the seconds of the element loop.
struct PartitionWork
{
  std::int64_t elements = 0, slot_elements = 0, near_segments = 0, balls = 0, points = 0,
               rule_points = 0, kept = 0;
  double seconds = 0.0;
};

// THE ROUTINE FOR SEVERAL OWNED SLOTS AT ONCE (PRUNED; ruling WR-R33): rules[i] and the
// return's [i] = BuildElementRules(T, the cell of `cell`'s segments owning slots[i], ...)
// BIT FOR BIT (`cell`'s own slot is not read), the geometry formed once for every slot: the
// root ball's near segments, each sub-element ball's minima per slot (SlotMinima's, in one
// pass over the segments within reach of the ball: the minimum a slot group, then the best
// and the second best over the groups), each sampled point's nearest distance and foot
// (Nearest's, over the sub-element's segments within reach); a sub-element is refined
// while a slot leaves it undecided and carries the slots it is undecided for and the
// segments within radius + 2 r + tie_tolerance of its ball (a segment beyond that reach
// decides nothing inside the ball). Slots distinct.
std::vector<bool> BuildSlotRules(mfem::ElementTransformation &T, const CellIndicator &cell,
                                 const std::vector<int> &slots, int rule_order,
                                 std::vector<ElementRules> &rules, PartitionWork &work);

// A density f(x) -> values (nc) at a physical point.
using Density = std::function<void(const mfem::Vector &x, mfem::Vector &values)>;

// The local (this process's elements) integrals of a density over the cell at levels 2 and
// 3: [level][component]. A caller sums them over the processes.
std::array<std::vector<double>, 2>
IntegrateDensity(mfem::Mesh &mesh, const CellIndicator &cell, int field_order, int nc,
                 const Density &density, Mode mode = Mode::PRUNED);

// A cell handed as arrays (the device side): the slot of each segment, its two end points
// (n x 6: x0, y0, z0, x1, y1, z1), the radius, the tie tolerance and the owned slot.
CellIndicator CellFromArrays(const std::vector<int> &slots,
                             const std::vector<double> &points, double radius,
                             double tie_tolerance, int slot, int dimension);

// The permittivity of an element by its attribute (a dim x dim matrix).
using Permittivity = std::function<void(int attribute, mfem::DenseMatrix &epsilon)>;

// CALLER 1, THE BUILDERS' LEGS: at levels 2 and 3, the cell matrix M_ij = 1/2 INTEGRAL over
// the cell of eps grad phi_i . grad phi_j over the fields phi_i (local vectors of the H1
// space, every source a leg holds), and the cell's volume and first moments [1, x, y, (z)]
// (density 1), summed over the processes of the space. In an axisymmetric (r, z) run
// (Mesh::IsAxisymmetric) every rule point carries the revolution measure 2 pi x, as
// Palace's domain integrals: the matrix, the volume and the moments are the revolved
// cell's.
struct CellMatrix
{
  std::array<mfem::DenseMatrix, 2> matrix;
  std::array<std::vector<double>, 2> moments;
};
CellMatrix AssembleCellMatrix(mfem::ParFiniteElementSpace &fespace,
                              const std::vector<const mfem::Vector *> &fields,
                              const Permittivity &epsilon, const CellIndicator &cell,
                              bool axisymmetric = false);

// CALLER 2, THE DEVICE SIDE: E_dev(C) = 1/2 INTEGRAL over each cell of eps |grad phi|^2 of
// a solved potential at levels 2 and 3, summed over the processes ([cell][level]); the same
// revolution measure as caller 1 in an axisymmetric run.
std::vector<std::array<double, 2>> CellEnergies(const mfem::ParGridFunction &phi,
                                                const Permittivity &epsilon,
                                                const std::vector<CellIndicator> &cells,
                                                bool axisymmetric = false);

// CALLER 2 FOR THE CELLS OF ONE PARTITION (the wiring's device side, W5; WR-R4 (4): one
// loop, one filter, one rule; the integrand a parameter): one segment set (every slot of
// the partition) and the owned slots wanted; per wanted slot (in `slots`' order) 1/2
// INTEGRAL over its cell of q, summed over the processes, at levels 2 and 3, the rule's
// order the space's element order's (FieldRuleOrder). With q = PotentialDensity(phi) and
// fespace phi's, the value CellEnergies gives for CellIndicator(segments, radius,
// tie_tolerance, slot, dim), BIT FOR BIT: each element is built only for the wanted slots
// among the segments a uniform grid finds near its ball (every segment CellIndicator::Near
// keeps, in their order); an element near none is skipped. std::invalid_argument: a slot
// wanted twice, a radius that is not positive and finite. q: the integrand at the current
// point of T (T.SetIntPoint done), given the element's permittivity: eps grad phi . grad
// phi for a potential (PotentialDensity). A vector-valued space (ND_p): the rule's order
// is that of its element order + 1 (eps |E|^2 of degree 2p exact on an affine element).
using CellIntegrand =
    std::function<double(mfem::ElementTransformation &T, const mfem::DenseMatrix &eps)>;
CellIntegrand PotentialDensity(const mfem::ParGridFunction &phi);
std::vector<std::array<double, 2>>
PartitionCellEnergies(const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                      const Permittivity &epsilon, const std::vector<Segment> &segments,
                      double radius, double tie_tolerance, const std::vector<int> &slots,
                      bool axisymmetric = false);

// THE CELLS' RULES OF ONE PARTITION, FORMED ONCE A GEOMETRY (ruling WR-R34): on this
// process's elements of a space, each element near a wanted slot with, per such slot that
// meets it (increasing; none may), its index in `slots` and its rules at levels 2 and 3
// (BuildSlotRules at the space's rule order), in element order; the build's work. Each such
// element also keeps its rule order and its near segments (indices in the build's segments,
// in their order): a rebuild's test (RebuildPartitionCellRules, ruling WR-R41 (2)).
struct PartitionCellRules
{
  struct Element
  {
    int element;
    std::vector<std::pair<std::size_t, ElementRules>> slots;
    int order = 0;
    std::vector<std::uint32_t> near;
  };
  const mfem::ParMesh *mesh = nullptr;
  std::size_t slots = 0, segments = 0;
  bool axisymmetric = false;
  double radius = 0.0, tie_tolerance = 0.0;
  std::vector<Element> elements;
  PartitionWork work;
};
// THE TWO HALVES OF PartitionCellEnergies (ruling WR-R34): the rules of the cells (its
// arguments' refusals), then for any field of the same space 1/2 INTEGRAL over each wanted
// slot's cell of q, summed over the processes ([slot][level]): Apply(Build(..), q) =
// PartitionCellEnergies(.., q, ..) BIT FOR BIT. Apply: collective; std::invalid_argument
// for a space on another mesh than the rules'.
PartitionCellRules BuildPartitionCellRules(const mfem::ParFiniteElementSpace &fespace,
                                           const std::vector<Segment> &segments,
                                           double radius, double tie_tolerance,
                                           const std::vector<int> &slots,
                                           bool axisymmetric = false,
                                           double whole_scale = 0.0);
// THE RULES OF NEW CELLS FROM HELD RULES (ruling WR-R41 (2)): BuildPartitionCellRules of
// the same arguments BIT FOR BIT (every element, slot index, point and weight), but an
// element whose rule order and near segments are those `held` keeps at it (end points bit
// for bit, in their order; held_segments: the segments `held` was built of), their slots
// paired one to one by an order-kept relabelling that keeps which are wanted (held_slots:
// `held`'s wanted), takes its rules from `held` instead of building them (the cut cell
// reads a slot only by == and min). Nothing is taken when the mesh, the radius, the tie
// tolerance, the axisymmetric flag or the segments' count differ. `held` is left empty.
PartitionCellRules RebuildPartitionCellRules(
    const mfem::ParFiniteElementSpace &fespace, const std::vector<Segment> &segments,
    double radius, double tie_tolerance, const std::vector<int> &slots,
    PartitionCellRules &&held, const std::vector<Segment> &held_segments,
    const std::vector<int> &held_slots, bool axisymmetric = false,
    double whole_scale = 0.0);
// A SEGMENT LIST CUT TO A RANK (the builder reads of its segments only those within reach
// of the rank's elements): `segments` may be any sub-list of a whole list, in the whole
// list's order, that holds every segment whose box lies within ElementsReachOf(..).reach
// of the box [lo, hi] in every coordinate, when whole_scale = SegmentsScale(the whole
// list): the rules are then the whole list's BIT FOR BIT (the same reach, the same taken
// segments, each element's near segments in the same order). whole_scale 0: `segments` is
// the whole list. SegmentsScale: the largest absolute end coordinate of the segments (the
// builder's own expressions; 0 for none). ElementsReachOf: the box of the local elements'
// ball centres (lo > hi: no element) and the builder's reach of its largest ball with the
// scale max(1, the centres', segments_scale): a segments_scale no smaller than the whole
// list's gives a reach no smaller than the builder's.
double SegmentsScale(const std::vector<Segment> &segments, int dim);
struct ElementsReach
{
  std::array<double, 3> lo, hi;
  double reach = 0.0;
  int dim = 3;
};
ElementsReach ElementsReachOf(const mfem::ParMesh &mesh, double radius,
                              double tie_tolerance, double segments_scale);
std::vector<std::array<double, 2>>
ApplyPartitionCellRules(const PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                        const Permittivity &epsilon);
// THE RULES AND THEIR ENERGIES TOGETHER, AN ELEMENT AT A TIME (no element's rules held: a
// memory law; no value depends on it): for every integrand q[i] this process's part of
// ApplyPartitionCellRules(BuildPartitionCellRules(fespace, segments, radius, tie_tolerance,
// slots, axisymmetric, whole_scale), fespace, q[i], epsilon), BIT FOR BIT: the build's one
// loop hands each element's rules to the integrands' compensated sums (the same element
// energies in the same element, slot and level order as the kept rules' apply, by its one
// body; one set of sums an integrand) and drops them. The sums are held for the slots
// this process's elements MEET (`met`: their indices in `slots`, in the order first met;
// local[i][j] = integrand i's two levels at met[j]); a slot never met is the apply's 0.
// Energies(i, slots, comm): integrand i's [slot][level] summed over the processes, the
// apply's own reduction on the same numbers (collective). StreamPartitionCellEnergies is
// NOT collective: a throw is the caller's to tell before any reduction. `work`: the
// build's counts and its seconds without the energies'; `energy_seconds`: the energies'.
struct StreamedCellEnergies
{
  std::vector<std::size_t> met;
  std::vector<std::vector<std::array<double, 2>>> local;
  PartitionWork work;
  double energy_seconds = 0.0;
  // The levelled form's: the elements this process gave to helping ranks, those it built
  // for giving ranks, and the rounds (0: nothing was given anywhere).
  std::int64_t given = 0, helped = 0;
  int rounds = 0;
  // Of `given`: the elements whose energies came back as values (the helper integrated).
  std::int64_t valued = 0;
  // The levelled form's: this process's load before the giving and the plan's target.
  std::int64_t load = 0, target = 0;
  std::vector<std::array<double, 2>> Energies(std::size_t i, std::size_t slots,
                                              MPI_Comm comm) const;
};
StreamedCellEnergies
StreamPartitionCellEnergies(const mfem::ParFiniteElementSpace &fespace,
                            std::span<const CellIntegrand> q, const Permittivity &epsilon,
                            const std::vector<Segment> &segments, double radius,
                            double tie_tolerance, const std::vector<int> &slots,
                            bool axisymmetric = false, double whole_scale = 0.0);
// THE PLAN OF A LEVELLING, the same on every rank from the ranks' loads: the target a rank
// (the mean, rounded up); a rank that may give and holds more than `above` targets, and
// at least `least` beyond the target, GIVES what it holds beyond the target; a rank below
// the target HELPS. TWO LAWS OF THE SHARES: EQUAL SHARES (`fill` false; the law of the
// stored models' line pieces): a giving rank's window of the helping ranks is in
// proportion to what it gives (one rank at least; windows may share a rank) and its
// helpers take alike, whatever they hold: a load that underweighs the given work is
// spread thin (the cut-cell rules' builds: their load, the near segments, does not follow
// a hot corner's seconds). THE FILL (`fill` true): the giving ranks' excess, in rank order,
// goes to the helping ranks in rank order, each taking what brings it to the target and
// no more (its `share`; a helper may take from two giving ranks; the helpers the excess
// does not reach take nothing): no helper ends above the target: for a load that follows
// the seconds (the ledgers' keys: identificationv2servingcells.cpp).
struct RuleLevelPlan
{
  std::int64_t target = 0;
  std::vector<int> giving, helping;              // ranks, increasing
  std::vector<int> first, count;                 // per giving rank: its window of `helping`
  std::vector<std::vector<std::int64_t>> share;  // per giving rank: its window's takes
};
// A giving rank's given load before its window's helper h (of `given` in all): in
// proportion to the shares before it; h = the window's size: all of it.
std::int64_t LevelShareBefore(std::span<const std::int64_t> share, std::size_t h,
                              std::int64_t given);
RuleLevelPlan PlanRuleLevelling(std::span<const std::int64_t> load,
                                std::span<const std::int64_t> may_give, double above,
                                std::int64_t least, bool fill = false);
// AN INTEGRAND A HELPING RANK CAN READ (the levelled form's energies: VALUES travel back,
// not rules): `pack` appends the doubles the integrand reads of this process's element
// beyond its transformation and permittivity (a field's local dofs; the same count for
// every element of one geometry); `given` returns the integrand on ONE element held by
// those doubles alone, for a transformation of that element on any process (valid until
// its next call): the same body as the integrand's own, so the same bits; `travels`:
// whether this process's elements may be read that way elsewhere.
struct GivenIntegrand
{
  std::function<void(int element, std::vector<double> &data)> pack;
  std::function<const CellIntegrand &(std::span<const double> data)> given;
  std::function<bool()> travels;
};
// THE SAME WITH THE BUILD LEVELLED OVER THE RANKS (collective): the rules sit where the
// cells' segments are, not where the elements are. A rank's LOAD: the near segments summed
// over its elements with an owned slot (the build's own grid search; no rule built); the
// target: the mean a rank. A rank whose every element is a simplex with the mesh's
// geometry element and whose load is above `above` targets (and `least` beyond the
// target) keeps its first elements while they hold the target and GIVES the rest (a
// suffix in element order), a slice of 2^21 near segments a round, dealt over its window
// by the plan's shares (equal shares): an element as its
// transformation's point matrix, its rule order and its near segments and owned slots by
// value. A helping rank builds the rules by the giving rank's own call (BuildSlotRules: one
// body) on a transformation of the same geometry element and point matrix and the same
// numbers, and sends the rules' points back; the giving rank reads them in its own element
// order: every sum has the bits StreamPartitionCellEnergies gives it; no value depends on
// which rank built a rule. The messages go point to point (the plan, the same on every rank
// from one gather of the loads, tells every rank whom it hears from). A throw of a
// rank's own work is raised AFTER the last message (every message of the plan is still
// sent and received): the caller tells it on every rank.
// `given` (none, or one a q): THE ENERGIES OF THE GIVEN ELEMENTS ON THE HELPING RANK: a
// giving rank whose integrands all travel packs each given element's permittivity and
// integrand doubles; the helping rank integrates the rules it built (ElementCellEnergy:
// the one never-inlined function of the giving rank's own elements, on the same numbers)
// and sends back ONE VALUE a (q, built slot, level); the giving rank adds each into the
// sum its own integration would have fed, in the element's place: the same bits. Else
// (no `given`, or a rank whose integrands do not travel) the rules' points travel back.
// `round_bytes`: a giving rank's packets of one round with their integrands' doubles (a
// memory law: more fields a group, more rounds; no value reads it).
inline constexpr double kRuleLevelAbove = 1.5;
inline constexpr std::int64_t kRuleLevelLeast = 4096;
inline constexpr std::int64_t kRuleLevelRoundBytes = std::int64_t{256} << 20;
StreamedCellEnergies StreamPartitionCellEnergiesLevelled(
    const mfem::ParFiniteElementSpace &fespace, std::span<const CellIntegrand> q,
    const Permittivity &epsilon, const std::vector<Segment> &segments, double radius,
    double tie_tolerance, const std::vector<int> &slots, bool axisymmetric = false,
    double whole_scale = 0.0, double above = kRuleLevelAbove,
    std::int64_t least = kRuleLevelLeast, std::span<const GivenIntegrand> given = {},
    std::int64_t round_bytes = kRuleLevelRoundBytes);
// [slot][level] summed over the processes in place (ApplyPartitionCellRules's reduction).
void SumPartitionCellEnergies(std::vector<std::array<double, 2>> &energies, MPI_Comm comm);

}  // namespace palace::cutcell

#endif  // PALACE_MODELS_CUT_CELL_RULE_HPP
