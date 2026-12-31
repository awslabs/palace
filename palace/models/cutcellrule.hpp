// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_CUT_CELL_RULE_HPP
#define PALACE_MODELS_CUT_CELL_RULE_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <unordered_map>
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
  static constexpr std::size_t kTreeLeaf = 8;
  std::vector<TreeNode> tree;
  std::vector<std::int32_t> tree_order;
  double tree_margin = 0.0;
  std::int32_t BuildTree(std::int32_t begin, std::int32_t end);
  void NearestByTree(const double *x, double &best, int &foot) const;

public:
  CellIndicator(std::vector<Segment> segments, double radius, double tie_tolerance,
                int slot, int dimension);

  double Radius() const { return radius; }
  double TieTolerance() const { return tie_tolerance; }
  int Slot() const { return slot; }
  int Dimension() const { return dimension; }
  bool Empty() const { return segments.empty(); }
  std::size_t Size() const { return segments.size(); }
  int SegmentSlot(std::size_t k) const { return segments[k].slot; }

  // Above this many segments the indicator keeps its tree of boxes (Nearest descends it).
  static constexpr std::size_t kTreeFrom = 64;

  // The indicator at a physical point.
  bool Contains(const double *x) const;

  // Contains' geometry, free of the owned slot: the nearest distance of a point and, when
  // it is within radius, its foot slot (the smallest slot within tie_tolerance of it; else
  // INT_MAX): Contains(x) = best <= radius and foot = Slot().
  void Nearest(const double *x, double &best, int &foot) const;

  // A ball (center c, radius r) proved wholly in the cell (+1), wholly out (-1), or
  // undecided (0), by the 1-Lipschitz distances to the owned and the other slots. The
  // compiler may hold a copy of Distance in it (its choice moves with the rest of the
  // file): such a copy's bits must be Distance's (the unit case "CutCellRule Classify
  // equals Decide over Distance out of line at the boundary r" compares both forms to the
  // bit).
  int Classify(const double *c, double r) const;

  // Classify's decision from the minimum distance at the ball's centre to the owned slot's
  // segments and to the others' (Classify(c, r) = Decide(owned, other, r)).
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

// ONE JACOBIAN AT EVERY POINT: true for a triangle or a tetrahedron in its own dimension
// whose isoparametric transformation is of order 1 on MFEM's Linear2DFiniteElement,
// Linear3DFiniteElement, H1_TriangleElement, H1_TetrahedronElement, L2_TriangleElement or
// L2_TetrahedronElement. Their reference gradients (CalcDShape) are constants, or Ti du
// with every entry of du 2, -2 or a zero whose sign alone depends on the point (the
// Chebyshev basis (1, 2x - 1), (0, 2) at order 1); a zero's sign cannot change a nonzero
// sum, difference or product, and nothing divides by such a zero. So the Jacobian, its
// inverse and its weight hold the same nonzero numbers at every point of the element, and
// a value formed from those of one point differs from the value formed from another's at
// most in the sign of a zero.
bool HasPointIndependentJacobian(const mfem::ElementTransformation &T);

// THE ROUTINE: the rules of one simplex element (tetrahedron or triangle) at levels 2 and 3
// for the cell. Returns false (and empty rules) when the element does not meet the cell.
// Nothing is cached: the rule is a function of the element's geometry and the cell only.
bool BuildElementRules(mfem::ElementTransformation &T, const CellIndicator &cell,
                       int rule_order, ElementRules &rules, Mode mode = Mode::PRUNED);

// BuildElementRules's first exit for an element (the same ball, the same tests; PRUNED):
// -1 when its rules hold no point (its ball misses the cell's neighbourhood or lies wholly
// outside the cell), 1 when it lies wholly inside (the element's own rule), 0 when it is
// cut. CALLER 1's candidates are the elements that are not -1.
int ElementCandidateClass(mfem::ElementTransformation &T, const CellIndicator &cell);

// The work of the routine for several slots on this process (ruling WR-R33's stage line):
// the elements with an owned slot, their (element, owned slot) pairs, the segments near
// them (summed over the elements), the sub-element balls classified, the rule points
// sampled (each once for all slots of its element) and kept (both levels), the elements
// whose rules were taken from held rules (none: the build forms every element's; its stage
// line prints the count), and the seconds of the element loop.
struct PartitionWork
{
  std::int64_t elements = 0, slot_elements = 0, near_segments = 0, balls = 0, points = 0,
               rule_points = 0, kept = 0;
  double seconds = 0.0;
};

// THE ROUTINE FOR SEVERAL OWNED SLOTS AT ONCE (PRUNED; ruling WR-R33): rules[i] and the
// return's [i] = BuildElementRules(T, the cell of `cell`'s segments owning slots[i], ...)
// BIT FOR BIT (`cell`'s own slot is not read), the geometry formed once for every slot: the
// root ball's near segments; at each sub-element ball, in one pass over the segments it
// reads, the minimum distance a slot, then the best and the second best over the slots (a
// slot's `other` is the best of the slots that are not its own); each sampled point's
// nearest distance and foot (Nearest's); a sub-element is refined while a slot leaves it
// undecided and carries the slots it is undecided for. A refined ball hands its children
// the segments within radius + 2 r + tie_tolerance of its centre, and a child whose ball
// lies inside that reach reads only those (a segment beyond the reach decides nothing and
// is nearest to no point inside the child's ball). Slots distinct.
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

// The bytes of reference values a cells' integrand keeps at most a process (one table: the
// integrands of a group of fields on one space may share it): every distinct rule point of
// an Order-2 run fits (about 24,600 points of 480 B of Nedelec shapes each on a
// tetrahedron; an H1 element's gradients at order p, (p + 1)(p + 2)(p + 3) / 2 doubles,
// never exceed the Nedelec element's shapes, 3 p (p + 2)(p + 3) / 2); a higher order keeps
// what fits and evaluates the rest as before.
inline constexpr std::size_t kCellIntegrandTableBytes = std::size_t{16} << 20;

// The basis values of an element at a reference point, kept by the element object and the
// bits of the point's coordinates: the cut rules' points repeat from element to element (a
// whole element's rule and its dyadic images on the sub-elements) and each evaluation of a
// nodal basis is an LU solve. A kept value holds the bits of the one evaluation
// (FiniteElement::CalcDShape, with CalcShape for a transformation's element): the objects
// that reach the cell matrix are simplices' (ElementMap verifies it first), owned by their
// collection for the whole pass, and their values depend on the point alone. A table of
// vector shapes keeps CalcVShape of a vector-valued element the same way (the Maxwell
// cells' integrand: Nedelec elements of simplices, owned by their space's collection), and
// a table of gradients CalcDShape of a scalar one (the potential's cells' integrand: H1
// elements of simplices, owned by their space's collection).
class ReferenceValueTable
{
public:
  struct Values
  {
    mfem::Vector shape;        // CalcShape (a table made with shapes only)
    mfem::DenseMatrix dshape;  // CalcDShape (CalcVShape in a table of vector shapes)
  };

  // The points kept at most: 120,000 points of the field's values take about 0.1 GB at 35
  // dofs in 3D (Order 4); a point past it is evaluated at each call (the same bits),
  // counted.
  static constexpr std::size_t kMaxPoints = 120000;

  explicit ReferenceValueTable(bool with_shape) : with_shape(with_shape) {}

  // A TABLE OF A VECTOR-VALUED ELEMENT'S REFERENCE SHAPES (CalcVShape at the point:
  // VectorShape) under a byte law: it keeps at most max_bytes of entries (each the
  // shapes' doubles and about the entry's own bytes); a point past it is evaluated at each
  // call (the same bits), counted.
  static ReferenceValueTable VectorShapes(std::size_t max_bytes);

  // A TABLE OF A SCALAR ELEMENT'S REFERENCE GRADIENTS (CalcDShape at the point: Gradient)
  // under the byte law of a table of vector shapes (each entry the gradients' doubles and
  // about the entry's own bytes); a point past it is evaluated at each call (the same
  // bits), counted.
  static ReferenceValueTable Gradients(std::size_t max_bytes);

  // The values of fe at ip (valid until the next call evaluated past the cap); a table of
  // vector shapes or of gradients refuses it (MFEM_VERIFY), as a table of basis values
  // refuses VectorShape and Gradient.
  const Values &Get(const mfem::FiniteElement &fe, const mfem::IntegrationPoint &ip);

  // The reference vector shapes of fe at ip in a table of vector shapes (valid until the
  // next call evaluated past the cap).
  const mfem::DenseMatrix &VectorShape(const mfem::FiniteElement &fe,
                                       const mfem::IntegrationPoint &ip);

  // The reference gradients of fe at ip in a table of gradients (valid until the next call
  // evaluated past the cap): the bits of fe.CalcDShape(ip, dshape) on a dshape of
  // fe.GetDof() x fe.GetDim(), as GridFunction::GetGradient evaluates them.
  const mfem::DenseMatrix &Gradient(const mfem::FiniteElement &fe,
                                    const mfem::IntegrationPoint &ip);

  // The element transformation's values at ip from the kept values of its element fe (a
  // table made with shapes) and its point matrix P: IsoparametricTransformation's own steps
  // EvalJacobian (J = P dN), EvalInverseJ, EvalWeight (|J|) and Transform (x = P N).
  void Transform(const mfem::FiniteElement &fe, const mfem::DenseMatrix &point_mat,
                 const mfem::IntegrationPoint &ip, mfem::DenseMatrix &jacobian,
                 mfem::DenseMatrix &inverse_jacobian, double &weight, mfem::Vector &x);

  std::size_t Kept() const { return table.size(); }
  std::size_t PastCap() const { return past_cap; }

private:
  struct Key
  {
    const mfem::FiniteElement *fe;
    std::array<std::uint64_t, 3> x;
    bool operator==(const Key &other) const { return fe == other.fe && x == other.x; }
  };
  struct KeyHash
  {
    std::size_t operator()(const Key &key) const noexcept;
  };
  std::unordered_map<Key, Values, KeyHash> table;
  Values scratch;
  bool with_shape;
  bool vector_shapes = false, gradients = false;
  std::size_t max_bytes = 0, kept_bytes = 0;
  std::size_t past_cap = 0;
  static Key KeyOf(const mfem::FiniteElement &fe, const mfem::IntegrationPoint &ip);
};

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
  // The pass's work, summed over the processes (the stage line): the rule points whose
  // basis values were kept (ReferenceValueTable, both elements) and those evaluated past
  // its cap; the elements handed out, by how many givers to how many takers.
  std::int64_t points_kept = 0, points_past_cap = 0, elements_handed_out = 0;
  int givers = 0, takers = 0;
  // This process's own totals before the sum over the processes, level by level: each
  // entry of the upper triangle (by columns), then each moment, as its running sum and its
  // compensation. Their bits follow the order of this process's additions (a unit case
  // compares them, handed out against computed in place); no output reads them.
  std::array<std::vector<double>, 2> process_totals;
};

// CALLER 1's spread over the processes: a process whose candidates (the elements the cell
// may meet) weigh more than kCellMatrixGiverFactor times the mean over the processes hands
// them all out to processes below the mean and adds their returned entries in its own
// element order (every value the same to the bit). Below 1.5 the busiest process gains less
// than the hand-out costs it: its receives and additions are about a fifth of an element's
// work on a library leg (162 sources); a process between the mean and 1.5 x keeps its own.
inline constexpr double kCellMatrixGiverFactor = 1.5;

// A giver sends its chunks in rounds of at most kCellMatrixRoundBytes of inputs a taker (64
// MiB: 23 chunks of a 3D Order-4 leg with 162 sources), so a taker's memory does not grow
// with its giver's candidates; a round holds at least one chunk a taker. A smaller
// round_bytes forces more rounds (the unit cases); no value depends on it.
inline constexpr std::size_t kCellMatrixRoundBytes = std::size_t(64) << 20;

CellMatrix AssembleCellMatrix(mfem::ParFiniteElementSpace &fespace,
                              const std::vector<const mfem::Vector *> &fields,
                              const Permittivity &epsilon, const CellIndicator &cell,
                              bool axisymmetric = false,
                              double giver_factor = kCellMatrixGiverFactor,
                              std::size_t round_bytes = kCellMatrixRoundBytes);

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
// The same integrand on a given table of reference gradients (ReferenceValueTable::
// Gradients; the one-argument form makes its own of kCellIntegrandTableBytes): the
// integrands of potentials on one space may share ONE table, the gradients depending on the
// point alone. At an own element of an H1 simplex on a scalar space the element's values
// are taken once, its reference gradients kept and an element of one Jacobian
// (HasPointIndependentJacobian) inverted once: GridFunction::GetGradient's calls in its
// order on the same bits, so the value is today's to the bit; any other transformation is
// evaluated by GetGradient itself. A null table: std::invalid_argument. phi is referenced.
CellIntegrand PotentialDensity(const mfem::ParGridFunction &phi,
                               std::shared_ptr<ReferenceValueTable> gradients);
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
// in their order; a streamed block's bytes count them).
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
// THE REACH OF A PROCESS'S RULES: the box [lo, hi] of its local elements' ball centres
// (each the whole element's ball; lo > hi: no element) widened by `reach`. A segment from u
// to v meets it in coordinate d unless it lies wholly below lo[d] - reach or wholly above
// hi[d] + reach. BuildPartitionCellRules takes exactly its segments that meet its own reach
// in every coordinate d < dim; RulesReachOf's is wider, so a list cut to it keeps them all.
struct RulesReach
{
  int dim = 0;
  std::array<double, 3> lo{}, hi{};
  double reach = 0.0;
  bool Meets(int d, double u, double v) const
  {
    return !(std::max(u, v) < lo[d] - reach || std::min(u, v) > hi[d] + reach);
  }
};
// THE TWO HALVES OF PartitionCellEnergies (ruling WR-R34): the rules of the cells (its
// arguments' refusals), then for any field of the same space 1/2 INTEGRAL over each wanted
// slot's cell of q, summed over the processes ([slot][level]): Apply(Build(..), q) =
// PartitionCellEnergies(.., q, ..) BIT FOR BIT. Apply: collective; std::invalid_argument
// for a space on another mesh than the rules'. A list cut from a whole list (the segments a
// process's rules can reach, in the whole list's order) builds the whole list's rules bit
// for bit when whole_scale is SegmentsScale of the whole list (the build's coordinate scale
// is then the whole list's: a maximum); zeros: the list is the whole.
PartitionCellRules BuildPartitionCellRules(const mfem::ParFiniteElementSpace &fespace,
                                           const std::vector<Segment> &segments,
                                           double radius, double tie_tolerance,
                                           const std::vector<int> &slots,
                                           bool axisymmetric = false,
                                           std::array<double, 3> whole_scale = {});
// The largest |end coordinate| of the segments, per coordinate (the build's own
// expressions: first and first + direction): the whole_scale of the lists cut from them.
std::array<double, 3> SegmentsScale(const std::vector<Segment> &segments);
// THE REACH A LIST IS CUT TO for the rules on the mesh's local elements: the build's box
// and reach (of its largest ball) at the coordinate scale max(scale, 1, |centre
// coordinates|), plus kCoordinateMargin times that scale: wider than the build's for every
// list whose end coordinates lie within round-off (far below 1e-12 of the scale) of points
// of segments or points with coordinates at most `scale` in absolute value.
RulesReach RulesReachOf(const mfem::ParMesh &mesh, double radius, double tie_tolerance,
                        double scale);
std::vector<std::array<double, 2>>
ApplyPartitionCellRules(const PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                        const Permittivity &epsilon);

// A BLOCK OF THE STREAMED RULES closes at the first element that brings its rules to
// kCellRulesBlockBytes (an element's bytes: its record, its lists' capacities and its
// rules' points, 40 B each; ElementRulesBytes). 4 MiB: at 192 processes a node (a full
// chip's 3,840 processes on 20 nodes) at most 0.75 GiB a node more than one element's
// rules, under 5 % of the 16 GiB a node its held rules took; a block holds about 600
// elements' rules of a driven window on 8 processes (166 rule points an element), so the
// build and the energies alternate that many times less often. No value depends on it.
inline constexpr std::size_t kCellRulesBlockBytes = std::size_t(4) << 20;

// THE RULES AND THEIR ENERGIES TOGETHER, A BLOCK OF ELEMENTS AT A TIME (no rules held
// beyond a block): for every integrand q[i], this process's part of
// ApplyPartitionCellRules( BuildPartitionCellRules(fespace, segments, radius,
// tie_tolerance, slots, axisymmetric, whole_scale), fespace, q[i], epsilon), BIT FOR BIT:
// the build's one loop moves each element's rules into a block; when the block's rules
// reach kCellRulesBlockBytes, and after the last element, every integrand's compensated
// sums take the block's element energies in turn (the apply's own per-element body; the
// elements in the build's order, each one's slots and levels in the apply's: each
// integrand's sums are its own, so no sum's terms change order) and the block is dropped.
// The sums are held for the slots this process's elements meet: met[j] the j-th slot met
// (its index in `slots`), local[i][j] integrand i's two levels there. Energies(i, comm):
// integrand i's [slot][level] summed over the processes, the apply's own reduction on the
// same numbers (collective). StreamPartitionCellEnergies itself is not collective: a throw
// (the build's or an integrand's) is the caller's to tell before any reduction. `work`:
// the build's counts, its seconds without the energies'; energy_seconds[i]: integrand i's;
// blocks, block_bytes and element_bytes: the blocks formed, the most bytes of rules one
// held and the most of one element (ElementRulesBytes' law). With a table of gradients
// named (the one its caller made for the integrands), past_cap[i]: the points that table
// evaluated past its bound while integrand i's sums took the blocks (its PastCap()'s rise
// across them; read by no value); without one, empty. Integrands that ask the same points
// in the same order (potentials on one space) on one table count each what a table of its
// own would: the first one's asks alone insert (each block's points are its, asked first),
// and a point not kept at its first ask is never kept (the kept bytes never fall).
struct StreamedCellEnergies
{
  std::size_t slots = 0;
  std::vector<std::size_t> met;
  std::vector<std::vector<std::array<double, 2>>> local;
  PartitionWork work;
  std::vector<double> energy_seconds;
  std::size_t blocks = 0, block_bytes = 0, element_bytes = 0;
  std::vector<std::size_t> past_cap;
  std::vector<std::array<double, 2>> Energies(std::size_t i, MPI_Comm comm) const;
};
StreamedCellEnergies StreamPartitionCellEnergies(
    const mfem::ParFiniteElementSpace &fespace, std::span<const CellIntegrand> q,
    const Permittivity &epsilon, const std::vector<Segment> &segments, double radius,
    double tie_tolerance, const std::vector<int> &slots, bool axisymmetric,
    std::array<double, 3> whole_scale, const ReferenceValueTable *gradients = nullptr);

namespace internal
{

// A total over elements, compensated for its roundoff (Neumaier): a partition changes only
// the order in which the elements' sums are added, and a plain running sum of millions of
// rule points carries that order's roundoff (measured 1.9e-11 relative at 2 processes in
// 3D) above the 1e-13 a partition may move a cell integral.
struct CompensatedSum
{
  double sum = 0.0, compensation = 0.0;
  void Add(double value)
  {
    const double t = sum + value;
    compensation +=
        (std::abs(sum) >= std::abs(value)) ? (sum - t) + value : (value - t) + sum;
    sum = t;
  }
  double Value() const { return sum + compensation; }
};

// THE RULES' BUILD (BuildPartitionCellRules' one loop, the streamed form's): each
// element's rules moved to `sink` in element order (the sink's to hold or drop); the rules
// returned hold no element and the build's work. The unit cases' held rules are this build
// with a sink that keeps every element.
using ElementSink = std::function<void(PartitionCellRules::Element &&)>;
PartitionCellRules BuildPartitionCellRulesInto(const mfem::ParFiniteElementSpace &fespace,
                                               const std::vector<Segment> &segments,
                                               double radius, double tie_tolerance,
                                               const std::vector<int> &slots,
                                               bool axisymmetric,
                                               std::array<double, 3> whole_scale,
                                               const ElementSink &sink);

// ONE ELEMENT'S ENERGIES ADDED TO THE SLOTS' SUMS (the streamed form's per-element body,
// never inlined): the element's transformation and permittivity, then per slot it holds
// (in its stored order) and level the rule's energy into sums[k] (`at` null: the slot's
// index k) or sums[at[k]].
void AddElementEnergies(const PartitionCellRules::Element &element, mfem::ParMesh &mesh,
                        bool axisymmetric, const CellIntegrand &q,
                        const Permittivity &epsilon, mfem::IsoparametricTransformation &T,
                        mfem::DenseMatrix &eps, mfem::Vector &x,
                        std::array<CompensatedSum, 2> *sums, const std::int64_t *at);

// For the unit cases only: StreamPartitionCellEnergies with its blocks closed at
// block_bytes of rules or at block_elements elements, whichever comes first (the product's
// own: kCellRulesBlockBytes and no element limit), by the same body.
StreamedCellEnergies StreamPartitionCellEnergiesInBlocks(
    const mfem::ParFiniteElementSpace &fespace, std::span<const CellIntegrand> q,
    const Permittivity &epsilon, const std::vector<Segment> &segments, double radius,
    double tie_tolerance, const std::vector<int> &slots, bool axisymmetric,
    std::array<double, 3> whole_scale, std::size_t block_bytes, std::size_t block_elements,
    const ReferenceValueTable *gradients = nullptr);

// For the unit cases only: each local element's ball (centre and radius) as the cut-cell
// rules' build forms it (`built`: ElementBalls, where the compiler holds a copy of the
// routine of an element's ball) and by that routine called out of line (`routine`): one a
// local element, the two bit for bit equal.
void ElementBallsTwoWays(const mfem::ParMesh &mesh,
                         std::vector<std::array<double, 4>> &built,
                         std::vector<std::array<double, 4>> &routine);

// For the unit cases only: CellIndicator::Classify with every call in it inlined (a copy
// holding Distance's and Decide's arithmetic), beside the product's Classify in whichever
// form the compiler gives it.
int ClassifyInlined(const CellIndicator &cell, const double *c, double r);

}  // namespace internal

}  // namespace palace::cutcell

#endif  // PALACE_MODELS_CUT_CELL_RULE_HPP
