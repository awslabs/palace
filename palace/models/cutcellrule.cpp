// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "cutcellrule.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <typeinfo>
#include <utility>
#include "utils/communication.hpp"

namespace palace::cutcell
{

CellIndicator::CellIndicator(std::vector<Segment> segments_, double radius_,
                             double tie_tolerance_, int slot_, int dimension_)
  : segments(std::move(segments_)), radius(radius_), tie_tolerance(tie_tolerance_),
    slot(slot_), dimension(dimension_)
{
  MFEM_VERIFY(dimension == 2 || dimension == 3, "A cut cell needs a 2D or 3D mesh!");
  MFEM_VERIFY(std::isfinite(radius) && radius > 0.0 && std::isfinite(tie_tolerance) &&
                  tie_tolerance >= 0.0,
              "A cut cell needs a positive radius and a finite tie tolerance!");
  length_squared.reserve(segments.size());
  for (const auto &segment : segments)
  {
    double l2 = 0.0;
    for (int d = 0; d < dimension; d++)
    {
      MFEM_VERIFY(std::isfinite(segment.first[d]) && std::isfinite(segment.direction[d]),
                  "A cut cell's segment must be finite!");
      l2 += segment.direction[d] * segment.direction[d];
    }
    length_squared.push_back(l2);
  }
  if (segments.size() > kTreeFrom)
  {
    double M = 0.0;  // the largest coordinate of an end: the round-off's scale
    for (const auto &s : segments)
    {
      for (int d = 0; d < dimension; d++)
      {
        M = std::max({M, std::abs(s.first[d]), std::abs(s.first[d] + s.direction[d])});
      }
    }
    tree_margin = 1.0e-12 * (1.0 + M);
    tree_order.resize(segments.size());
    std::iota(tree_order.begin(), tree_order.end(), 0);
    BuildTree(0, static_cast<std::int32_t>(segments.size()));
  }
}

std::int32_t CellIndicator::BuildTree(std::int32_t begin, std::int32_t end)
{
  const auto at = static_cast<std::int32_t>(tree.size());
  TreeNode node = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, begin, end, -1, -1};
  for (int d = 0; d < dimension; d++)
  {
    node.lo[d] = std::numeric_limits<double>::infinity(), node.hi[d] = -node.lo[d];
    for (auto q = begin; q < end; q++)
    {
      const auto &s = segments[static_cast<std::size_t>(tree_order[q])];
      const double u = s.first[d], v = u + s.direction[d];
      node.lo[d] = std::min({node.lo[d], u - tree_margin, v - tree_margin});
      node.hi[d] = std::max({node.hi[d], u + tree_margin, v + tree_margin});
    }
  }
  tree.push_back(node);
  if (static_cast<std::size_t>(end - begin) > kTreeLeaf)
  {
    int axis = 0;  // the box's longest side, split at the median of the segments' midpoints
    for (int d = 1; d < dimension; d++)
    {
      axis = (node.hi[d] - node.lo[d] > node.hi[axis] - node.lo[axis]) ? d : axis;
    }
    const auto key = [&](std::int32_t k)
    {
      const auto &s = segments[static_cast<std::size_t>(k)];
      return std::make_pair(2.0 * s.first[axis] + s.direction[axis], k);
    };
    const auto mid = begin + (end - begin) / 2;
    std::nth_element(tree_order.begin() + begin, tree_order.begin() + mid,
                     tree_order.begin() + end,
                     [&](std::int32_t a, std::int32_t b) { return key(a) < key(b); });
    const auto left = BuildTree(begin, mid), right = BuildTree(mid, end);
    tree[static_cast<std::size_t>(at)].left = left;
    tree[static_cast<std::size_t>(at)].right = right;
  }
  return at;
}

double CellIndicator::Distance(const double *x, std::size_t k) const
{
  // The formula of InterfaceOwnershipPartition::Distance (a point site: the projection 0).
  const auto &segment = segments[k];
  double projection = 0.0;
  if (length_squared[k] > 0.0)
  {
    for (int d = 0; d < dimension; d++)
    {
      projection += (x[d] - segment.first[d]) * segment.direction[d];
    }
    projection = std::clamp(projection / length_squared[k], 0.0, 1.0);
  }
  double squared = 0.0;
  for (int d = 0; d < dimension; d++)
  {
    const double delta = x[d] - segment.first[d] - projection * segment.direction[d];
    squared += delta * delta;
  }
  return std::sqrt(squared);
}

bool CellIndicator::Contains(const double *x) const
{
  double best = 0.0;
  int foot = 0;
  Nearest(x, best, foot);
  return best <= radius && foot == slot;
}

void CellIndicator::Nearest(const double *x, double &best, int &foot) const
{
  bool finite = true;
  for (int d = 0; d < dimension; d++)
  {
    finite = finite && std::isfinite(x[d]);
  }
  if (!tree.empty() && finite)
  {
    NearestByTree(x, best, foot);
    return;
  }
  best = std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    best = std::min(best, Distance(x, k));
  }
  foot = std::numeric_limits<int>::max();
  if (!(best <= radius))
  {
    return;
  }
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    if (Distance(x, k) <= best + tie_tolerance)
    {
      foot = std::min(foot, segments[k].slot);
    }
  }
}

void CellIndicator::NearestByTree(const double *x, double &best, int &foot) const
{
  // A node is passed over where its box lies beyond bound + margin of x (the margin also
  // covers x's share of the round-off): every distance of its segments is then above the
  // bound; bound is the best so far, then best + tie_tolerance for the foot. A segment met
  // changes the minima as in the scan: the scan's best and foot.
  double margin = tree_margin;
  for (int d = 0; d < dimension; d++)
  {
    margin += 1.0e-12 * std::abs(x[d]);
  }
  const auto apart = [&](std::int32_t n)
  {
    const auto &node = tree[static_cast<std::size_t>(n)];
    double squared = 0.0;
    for (int d = 0; d < dimension; d++)
    {
      const double gap = std::max({0.0, node.lo[d] - x[d], x[d] - node.hi[d]});
      squared += gap * gap;
    }
    return std::sqrt(squared);
  };
  const auto visit = [&](const double &bound, const auto &each)
  {
    std::array<std::int32_t, 128> stack = {0};  // a median tree: its depth ~ log2 of N
    int top = 1;
    while (top > 0)
    {
      const std::int32_t n = stack[--top];
      const auto &node = tree[static_cast<std::size_t>(n)];
      if (apart(n) > bound + margin)
      {
        continue;
      }
      for (auto q = node.begin; node.left < 0 && q < node.end; q++)
      {
        each(static_cast<std::size_t>(tree_order[static_cast<std::size_t>(q)]));
      }
      if (node.left >= 0)  // the nearer child on top
      {
        const bool left_first = apart(node.left) <= apart(node.right);
        stack[top++] = left_first ? node.right : node.left;
        stack[top++] = left_first ? node.left : node.right;
      }
    }
  };
  best = std::numeric_limits<double>::infinity();
  visit(best, [&](std::size_t k) { best = std::min(best, Distance(x, k)); });
  foot = std::numeric_limits<int>::max();
  if (!(best <= radius))
  {
    return;
  }
  const double bound = best + tie_tolerance;
  visit(bound,
        [&](std::size_t k)
        {
          if (Distance(x, k) <= best + tie_tolerance)
          {
            foot = std::min(foot, segments[k].slot);
          }
        });
}

int CellIndicator::Classify(const double *c, double r) const
{
  // d is 1-Lipschitz: inside the ball every distance lies within d(c) -/+ r.
  double owned = std::numeric_limits<double>::infinity(), other = owned;
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    const double d = Distance(c, k);
    double &nearest = (segments[k].slot == slot) ? owned : other;
    nearest = std::min(nearest, d);
  }
  return Decide(owned, other, r);
}

int CellIndicator::Decide(double owned, double other, double r) const
{
  if (owned + r <= radius && owned + r + tie_tolerance < other - r)
  {
    return 1;
  }
  if (owned - r > radius + tie_tolerance || other + r + tie_tolerance < owned - r)
  {
    return -1;
  }
  return 0;
}

CellIndicator CellIndicator::Near(const double *c, double r) const
{
  std::vector<Segment> near;
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    if (Distance(c, k) <= radius + 2.0 * r + tie_tolerance)
    {
      near.push_back(segments[k]);
    }
  }
  return {std::move(near), radius, tie_tolerance, slot, dimension};
}

namespace
{

// The relative and the coordinate-scaled margins for the round-off of distances: on the
// partition's reach (the segments it finds include every one CellIndicator::Near keeps) and
// on the test that a sub-element's ball lies inside its parent's reach (BuildSlotRules);
// the round-off they cover is far below either.
constexpr double kReachMargin = 1e-9, kCoordinateMargin = 1e-12;

using Point = std::array<double, 3>;

// A sub-element: its vertices in the parent's reference coordinates (3 in 2D, 4 in 3D).
using SubElement = std::array<Point, 4>;

// The parent element's map from reference to physical coordinates: on an affine element
// x0 + J xi from its mapped vertices, on a curved one the element transformation (both read
// the mesh's Nodes when it has them, never its vertex array), with a bound of |J| over the
// whole element for the radius of a curved sub-element (ERRATA E6 (4)).
class ElementMap
{
  mfem::ElementTransformation &T;
  int dim;
  bool affine;
  Point x0 = {};
  double J[3][3] = {};
  double jacobian_bound = 0.0;

  void Transform(const Point &xi, double *x)
  {
    mfem::IntegrationPoint ip;
    ip.Set(xi[0], xi[1], xi[2], 0.0);
    mfem::Vector X(x, dim);
    T.Transform(ip, X);
  }

  // max over the element of |J|_2 <= max over the Bernstein coefficients C_a of J
  // (J = sum_a B_a C_a with B_a >= 0, sum_a B_a = 1) of |C_a|_F.
  double JacobianBound()
  {
    const int m = T.Order() - 1;
    std::unique_ptr<mfem::FiniteElement> bernstein;
    if (dim == 3)
    {
      bernstein = std::make_unique<mfem::H1Pos_TetrahedronElement>(m);
    }
    else
    {
      bernstein = std::make_unique<mfem::H1Pos_TriangleElement>(m);
    }
    const int n = bernstein->GetDof();
    mfem::DenseMatrix B(n), values(n, dim * dim);
    mfem::Vector shape(n);
    int row = 0;
    for (int i = 0; i <= m; i++)
    {
      for (int j = 0; i + j <= m; j++)
      {
        for (int k = 0; i + j + k <= m && (dim == 3 || k == 0); k++)
        {
          mfem::IntegrationPoint ip;
          ip.Set(double(i) / m, double(j) / m, double(k) / m, 0.0);
          bernstein->CalcShape(ip, shape);
          B.SetRow(row, shape);
          T.SetIntPoint(&ip);
          const auto &jac = T.Jacobian();
          for (int a = 0; a < dim * dim; a++)
          {
            values(row, a) = jac(a % dim, a / dim);
          }
          row++;
        }
      }
    }
    MFEM_VERIFY(row == n, "Unexpected Bernstein lattice size!");
    mfem::DenseMatrixInverse inverse(B);
    mfem::DenseMatrix coefficients(n, dim * dim);
    inverse.Mult(values, coefficients);
    double bound = 0.0;
    for (int a = 0; a < n; a++)
    {
      double frobenius = 0.0;
      for (int b = 0; b < dim * dim; b++)
      {
        frobenius += coefficients(a, b) * coefficients(a, b);
      }
      bound = std::max(bound, std::sqrt(frobenius));
    }
    return bound * (1.0 + 1e-12);
  }

public:
  explicit ElementMap(mfem::ElementTransformation &T_) : T(T_), dim(T_.GetDimension())
  {
    const auto geom = T.GetGeometryType();
    MFEM_VERIFY((geom == mfem::Geometry::TETRAHEDRON || geom == mfem::Geometry::TRIANGLE) &&
                    T.GetSpaceDim() == dim,
                "The cut-cell rule needs tetrahedra or triangles in their own dimension!");
    const auto *iso = dynamic_cast<const mfem::IsoparametricTransformation *>(&T);
    MFEM_VERIFY(iso, "The cut-cell rule needs an isoparametric element transformation!");
    affine = T.Order() <= 1;
    if (affine)
    {
      // The vertices of the reference element: 0, e_1, ..., e_dim.
      std::array<Point, 4> X = {};
      for (int v = 0; v <= dim; v++)
      {
        Point xi = {};
        if (v > 0)
        {
          xi[v - 1] = 1.0;
        }
        Transform(xi, X[v].data());
      }
      x0 = X[0];
      for (int i = 0; i < dim; i++)
      {
        for (int j = 0; j < dim; j++)
        {
          J[i][j] = X[j + 1][i] - X[0][i];
        }
      }
    }
    else
    {
      jacobian_bound = JacobianBound();
    }
  }

  int Dimension() const { return dim; }

  void Map(const Point &xi, double *x)
  {
    if (!affine)
    {
      Transform(xi, x);
      return;
    }
    for (int i = 0; i < dim; i++)
    {
      x[i] = x0[i];
      for (int j = 0; j < dim; j++)
      {
        x[i] += J[i][j] * xi[j];
      }
    }
  }

  // The center (the image of the reference centroid) and a radius of a ball holding the
  // sub-element's image: on an affine element the largest distance from the center to a
  // mapped vertex (the image is their convex hull); on a curved one the Jacobian bound
  // times the largest reference distance from the centroid to a vertex.
  void Ball(const SubElement &s, double *c, double &r)
  {
    Point xi_c = {};
    for (int v = 0; v <= dim; v++)
    {
      for (int d = 0; d < dim; d++)
      {
        xi_c[d] += s[v][d] / (dim + 1);
      }
    }
    Map(xi_c, c);
    r = 0.0;
    for (int v = 0; v <= dim; v++)
    {
      double squared = 0.0;
      if (affine)
      {
        double x[3];
        Map(s[v], x);
        for (int d = 0; d < dim; d++)
        {
          squared += (x[d] - c[d]) * (x[d] - c[d]);
        }
      }
      else
      {
        for (int d = 0; d < dim; d++)
        {
          squared += (s[v][d] - xi_c[d]) * (s[v][d] - xi_c[d]);
        }
      }
      r = std::max(r, std::sqrt(squared));
    }
    if (!affine)
    {
      r *= jacobian_bound;
    }
  }
};

Point Midpoint(const Point &a, const Point &b)
{
  return {0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])};
}

// a < b lexicographically in (x, y, z), equal within tol.
bool LexLess(const double *a, const double *b, double tol)
{
  for (int d = 0; d < 3; d++)
  {
    if (a[d] < b[d] - tol)
    {
      return true;
    }
    if (std::abs(a[d] - b[d]) > tol)
    {
      return false;
    }
  }
  return false;
}

// The red refinement of a sub-element into 8 tetrahedra (4 triangles in 2D). In 3D the
// octahedron is split along the SHORTEST of its three diagonals measured between the mapped
// mid-points, ties (within 1e-9 of this sub-element's largest diagonal) broken by the
// lexicographically smaller lower end point: a choice made by the geometry alone, the same
// for every vertex order and every partition (design note (e2) (i), ERRATA E6 (3)).
void Refine(const SubElement &s, ElementMap &map, std::vector<SubElement> &children)
{
  if (map.Dimension() == 2)
  {
    const Point m01 = Midpoint(s[0], s[1]), m02 = Midpoint(s[0], s[2]),
                m12 = Midpoint(s[1], s[2]);
    children.push_back({s[0], m01, m02, {}});
    children.push_back({m01, s[1], m12, {}});
    children.push_back({m02, m12, s[2], {}});
    children.push_back({m01, m12, m02, {}});
    return;
  }
  // Mid-points m01 m02 m03 m12 m13 m23 = 0..5; the diagonals join opposite ones.
  const std::array<Point, 6> m = {Midpoint(s[0], s[1]), Midpoint(s[0], s[2]),
                                  Midpoint(s[0], s[3]), Midpoint(s[1], s[2]),
                                  Midpoint(s[1], s[3]), Midpoint(s[2], s[3])};
  constexpr int opposite[3][2] = {{0, 5}, {1, 4}, {2, 3}};
  double X[6][3] = {};
  for (int k = 0; k < 6; k++)
  {
    map.Map(m[k], X[k]);
  }
  double length_squared[3], longest = 0.0, shortest = mfem::infinity();
  const double *lower[3];
  for (int d = 0; d < 3; d++)
  {
    const double *a = X[opposite[d][0]], *b = X[opposite[d][1]];
    length_squared[d] = (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                        (a[2] - b[2]) * (a[2] - b[2]);
    longest = std::max(longest, length_squared[d]);
    shortest = std::min(shortest, length_squared[d]);
  }
  const double tol = 1e-9 * std::sqrt(longest);
  for (int d = 0; d < 3; d++)
  {
    const double *a = X[opposite[d][0]], *b = X[opposite[d][1]];
    lower[d] = LexLess(b, a, tol) ? b : a;
  }
  int best = -1;
  for (int d = 0; d < 3; d++)
  {
    if (std::sqrt(length_squared[d]) <= std::sqrt(shortest) + tol &&
        (best < 0 || LexLess(lower[d], lower[best], tol)))
    {
      best = d;
    }
  }
  children.push_back({s[0], m[0], m[1], m[2]});
  children.push_back({m[0], s[1], m[3], m[4]});
  children.push_back({m[1], m[3], s[2], m[5]});
  children.push_back({m[2], m[4], m[5], s[3]});
  // The 4 octahedron children around the diagonal (a, b): its equator p1, q1, p2, q2.
  const int a = opposite[best][0], b = opposite[best][1];
  const int p = (best + 1) % 3, q = (best + 2) % 3;
  const int cycle[4] = {opposite[p][0], opposite[q][0], opposite[p][1], opposite[q][1]};
  for (int k = 0; k < 4; k++)
  {
    children.push_back({m[a], m[b], m[cycle[k]], m[cycle[(k + 1) % 4]]});
  }
}

// The order-q rule mapped onto a sub-element of reference measure scale x the parent's,
// its points in the parent's reference coordinates; with a cell, only the points where the
// indicator is 1 (the sampled rule), without one every point (a sub-element wholly inside).
// The parent's reference coordinates of a sub-element's rule point (its barycentric map).
Point RulePoint(const SubElement &s, const mfem::IntegrationPoint &ip, int dim)
{
  const double lambda[3] = {ip.x, ip.y, ip.z};
  Point xi = s[0];
  for (int v = 1; v <= dim; v++)
  {
    for (int d = 0; d < dim; d++)
    {
      xi[d] += lambda[v - 1] * (s[v][d] - s[0][d]);
    }
  }
  return xi;
}

void AddRule(const SubElement &s, const mfem::IntegrationRule &ir, double scale,
             ElementMap &map, const CellIndicator *cell, mfem::IntegrationRule &rule)
{
  const int dim = map.Dimension();
  for (int i = 0; i < ir.GetNPoints(); i++)
  {
    const auto &ip = ir.IntPoint(i);
    const Point xi = RulePoint(s, ip, dim);
    if (cell)
    {
      double x[3] = {};
      map.Map(xi, x);
      if (!cell->Contains(x))
      {
        continue;
      }
    }
    mfem::IntegrationPoint point;
    point.Set(xi[0], xi[1], xi[2], ip.weight * scale);
    rule.Append(point);
  }
}

// AddRule's sampled form for the undecided slots `open` of one sub-element at once: each
// point's nearest distance and foot slot formed once, as
// CellIndicator::Nearest forms them but over `list`, the segments of `near` that the
// sub-element's ball reads (BuildSlotRules), or by Nearest itself (the indicator's tree)
// when the list is longer than CellIndicator::kTreeFrom: a segment not in it is farther
// than radius + tie_tolerance from every point of the ball, so neither a nearest distance
// within the radius nor its ties read it; the point enters, at each level l with k =
// kLevels[l], the rule of the one open slot that is its foot within the radius: what
// AddRule with that slot's cell adds there, point for point.
void AddSampledRules(const SubElement &s, const mfem::IntegrationRule &ir, double scale,
                     int k, ElementMap &map, const CellIndicator &near,
                     const std::vector<std::uint32_t> &list, std::vector<double> &distance,
                     const std::vector<int> &slots, const std::vector<std::size_t> &open,
                     std::vector<ElementRules> &rules, PartitionWork &work)
{
  const int dim = map.Dimension();
  distance.resize(list.size());
  for (int i = 0; i < ir.GetNPoints(); i++)
  {
    const auto &ip = ir.IntPoint(i);
    const Point xi = RulePoint(s, ip, dim);
    double x[3] = {};
    map.Map(xi, x);
    double best = std::numeric_limits<double>::infinity();
    int foot = std::numeric_limits<int>::max();
    if (list.size() > CellIndicator::kTreeFrom)
    {
      // A long list: the indicator's own search over all its segments (its tree): the
      // same nearest distance within the radius and the same foot.
      near.Nearest(x, best, foot);
    }
    else
    {
      for (std::size_t n = 0; n < list.size(); n++)
      {
        distance[n] = near.Distance(x, list[n]);
        best = std::min(best, distance[n]);
      }
      for (std::size_t n = 0; best <= near.Radius() && n < list.size(); n++)
      {
        if (distance[n] <= best + near.TieTolerance())
        {
          foot = std::min(foot, near.SegmentSlot(list[n]));
        }
      }
    }
    work.points++;
    for (const std::size_t j : open)
    {
      if (!(best <= near.Radius() && foot == slots[j]))
      {
        continue;
      }
      mfem::IntegrationPoint point;
      point.Set(xi[0], xi[1], xi[2], ip.weight * scale);
      for (int l = 0; l < 2; l++)
      {
        if (k == kLevels[l])
        {
          rules[j].level[l].Append(point);
        }
      }
    }
  }
}

// The totals over elements, compensated for their roundoff (Neumaier): a partition changes
// only the order in which the elements' sums are added, and a plain running sum of millions
// of rule points carries that order's roundoff (measured 1.9e-11 relative at 2 processes in
// 3D) above the 1e-13 a partition may move a cell integral (ERRATA E6 (6)).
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

}  // namespace

int FieldRuleOrder(int field_order, const mfem::ElementTransformation &T)
{
  const int order = std::max(2 * field_order - 2, 0);
  return (T.Order() <= 1) ? order : order + T.OrderW();
}

bool HasPointIndependentJacobian(const mfem::ElementTransformation &T)
{
  const auto geometry = T.GetGeometryType();
  const auto *iso = dynamic_cast<const mfem::IsoparametricTransformation *>(&T);
  if (iso == nullptr || iso->GetFE() == nullptr || T.Order() != 1 ||
      T.GetSpaceDim() != T.GetDimension() ||
      (geometry != mfem::Geometry::TETRAHEDRON && geometry != mfem::Geometry::TRIANGLE))
  {
    return false;
  }
  const std::type_info &fe = typeid(*iso->GetFE());
  return fe == typeid(mfem::Linear2DFiniteElement) ||
         fe == typeid(mfem::Linear3DFiniteElement) ||
         fe == typeid(mfem::H1_TriangleElement) ||
         fe == typeid(mfem::H1_TetrahedronElement) ||
         fe == typeid(mfem::L2_TriangleElement) ||
         fe == typeid(mfem::L2_TetrahedronElement);
}

namespace
{

// A caller's rule order: the field's, plus in an axisymmetric (r, z) run the degree of the
// revolution measure 2 pi x (T.Order(): 1 on an affine triangle), so that the weighted
// field integrand stays integrated exactly on an affine element.
int CallerRuleOrder(int field_order, const mfem::ElementTransformation &T,
                    bool axisymmetric)
{
  return FieldRuleOrder(field_order, T) + (axisymmetric ? T.Order() : 0);
}

// The revolution measure 2 pi x at a physical point of an axisymmetric (r, z) mesh (x = r),
// as Palace's libCEED geometry factors weight every domain integral
// (fem/qfunctions/22/geom_axisymmetric_22_qf.h).
double RevolutionMeasure(const mfem::Vector &x)
{
  return 2.0 * M_PI * x(0);
}

void VerifyAxisymmetric(const mfem::Mesh &mesh, bool axisymmetric)
{
  MFEM_VERIFY(!axisymmetric || (mesh.Dimension() == 2 && mesh.SpaceDimension() == 2),
              "The cut cell's axisymmetric (r, z) measure needs a two-dimensional mesh!");
}

// CALLER 2's integral on one element at one level (one definition for both of its forms):
// 1/2 SUM over the rule's points of w |J| q, with the revolution measure in an axisymmetric
// run.
double ElementCellEnergy(mfem::ElementTransformation &T, const mfem::IntegrationRule &rule,
                         const mfem::DenseMatrix &eps, bool axisymmetric, mfem::Vector &x,
                         const CellIntegrand &q)
{
  // One Jacobian at every point (HasPointIndependentJacobian): the element is weighed at
  // the rule's first point, the same weight to the bit; any other element at every point.
  const bool one_weight = HasPointIndependentJacobian(T);
  double element = 0.0, weight = 0.0;
  for (int i = 0; i < rule.GetNPoints(); i++)
  {
    const auto &ip = rule.IntPoint(i);
    T.SetIntPoint(&ip);
    const double value = q(T, eps);
    if (!one_weight || i == 0)
    {
      weight = T.Weight();
    }
    if (axisymmetric)
    {
      T.Transform(ip, x);
      element += 0.5 * ip.weight * weight * RevolutionMeasure(x) * value;
      continue;
    }
    element += 0.5 * ip.weight * weight * value;
  }
  return element;
}

}  // namespace

bool BuildElementRules(mfem::ElementTransformation &T, const CellIndicator &cell,
                       int rule_order, ElementRules &rules, Mode mode)
{
  for (auto &rule : rules.level)
  {
    rule.SetSize(0);
  }
  ElementMap map(T);
  const int dim = map.Dimension();
  MFEM_VERIFY(cell.Dimension() == dim, "The cut cell's dimension is not the mesh's!");
  const mfem::IntegrationRule &ir = mfem::IntRules.Get(T.GetGeometryType(), rule_order);
  SubElement root = {};
  for (int v = 1; v <= dim; v++)
  {
    root[v][v - 1] = 1.0;
  }
  double c[3] = {}, r = 0.0;
  map.Ball(root, c, r);
  const CellIndicator near = cell.Near(c, r);
  if (near.Empty())
  {
    return false;
  }
  // Levels 0..3 in one pass: a sub-element proved inside at level k enters the rules of the
  // levels >= k whole; an undecided one is sampled at levels 2 and 3 and refined below 3.
  std::vector<SubElement> live = {root}, next;
  for (int k = 0; k <= kLevels[1]; k++)
  {
    const double scale = std::ldexp(1.0, -k * dim);
    next.clear();
    for (const auto &s : live)
    {
      double cs[3] = {}, rs = 0.0;
      map.Ball(s, cs, rs);
      const int inside = (mode == Mode::PRUNED) ? near.Classify(cs, rs) : 0;
      for (int l = 0; l < 2; l++)
      {
        if ((inside > 0 && k <= kLevels[l]) || (inside == 0 && k == kLevels[l]))
        {
          AddRule(s, ir, scale, map, (inside > 0) ? nullptr : &near, rules.level[l]);
        }
      }
      if (inside == 0 && k < kLevels[1])
      {
        Refine(s, map, next);
      }
    }
    std::swap(live, next);
  }
  return rules.level[0].GetNPoints() > 0 || rules.level[1].GetNPoints() > 0;
}

std::vector<bool> BuildSlotRules(mfem::ElementTransformation &T, const CellIndicator &cell,
                                 const std::vector<int> &slots, int rule_order,
                                 std::vector<ElementRules> &rules, PartitionWork &work)
{
  rules.resize(slots.size());
  for (auto &slot_rules : rules)
  {
    for (auto &rule : slot_rules.level)
    {
      rule.SetSize(0);
    }
  }
  std::vector<bool> built(slots.size(), false);
  ElementMap map(T);
  const int dim = map.Dimension();
  MFEM_VERIFY(cell.Dimension() == dim, "The cut cell's dimension is not the mesh's!");
  const mfem::IntegrationRule &ir = mfem::IntRules.Get(T.GetGeometryType(), rule_order);
  SubElement root = {};
  for (int v = 1; v <= dim; v++)
  {
    root[v][v - 1] = 1.0;
  }
  double c[3] = {}, r = 0.0;
  map.Ball(root, c, r);
  const CellIndicator near = cell.Near(c, r);
  if (near.Empty())
  {
    return built;
  }
  const double inf = std::numeric_limits<double>::infinity();
  // THE SLOT GROUPS of the near segments: a segment's group is its slot's rank among the
  // distinct slots; a wanted slot's group (-1: no near segment of it).
  std::vector<int> distinct(near.Size());
  for (std::size_t k = 0; k < near.Size(); k++)
  {
    distinct[k] = near.SegmentSlot(k);
  }
  std::sort(distinct.begin(), distinct.end());
  distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
  const auto group_of = [&distinct](int slot) -> std::int64_t
  {
    const auto it = std::lower_bound(distinct.begin(), distinct.end(), slot);
    return (it != distinct.end() && *it == slot) ? it - distinct.begin() : -1;
  };
  std::vector<std::uint32_t> all(near.Size()), group(near.Size());
  for (std::size_t k = 0; k < near.Size(); k++)
  {
    all[k] = static_cast<std::uint32_t>(k);
    group[k] = static_cast<std::uint32_t>(group_of(near.SegmentSlot(k)));
  }
  std::vector<std::int64_t> slot_group(slots.size());
  for (std::size_t i = 0; i < slots.size(); i++)
  {
    slot_group[i] = group_of(slots[i]);
  }
  std::vector<double> group_min(distinct.size(), inf);
  std::vector<std::uint32_t> touched;
  // BuildElementRules' levels for every slot at once: a live sub-element with its open
  // slots (undecided at every coarser level), met in the order of each slot's own pass.
  // THE SEGMENTS A SUB-ELEMENT READS (`list`: -1 the element's near segments, else one of
  // the lists its parent's level formed): a refined ball (c, r) keeps those of its read
  // segments within radius + 2 r + tie_tolerance of c; a child ball (c_s, r_s) reads them
  // when |c_s - c| + 2 r_s + margin <= 2 r (the margin covers the coordinates' and the
  // distances' rounding), else the element's. A segment dropped is then farther than
  // radius + 2 r_s + tie_tolerance from c_s: with it as without it, Decide gives the same
  // answer (it lowers `owned` only above radius + 2 r_s + tie_tolerance, where the answer
  // is -1, and `other` only where neither test of `other` can change) and no point of the
  // child's ball has it nearest within the radius or tied (CellIndicator::Near's argument,
  // one level down). So the same balls are decided the same way, point for point.
  struct Live
  {
    SubElement s;
    std::vector<std::size_t> open;
    std::int64_t list = -1;
    std::array<double, 3> c = {};
    double r = 0.0;
  };
  const auto size_of = [dim](const double *x)
  {
    double m = 0.0;
    for (int d = 0; d < dim; d++)
    {
      m = std::max(m, std::abs(x[d]));
    }
    return m;
  };
  std::vector<Live> live(1), next;
  live[0].s = root;
  for (std::size_t i = 0; i < slots.size(); i++)
  {
    live[0].open.push_back(i);
  }
  std::vector<std::vector<std::uint32_t>> lists, next_lists;
  std::vector<std::uint32_t> kept;
  std::vector<double> distance, point_distance;
  std::vector<SubElement> children;
  for (int k = 0; k <= kLevels[1]; k++)
  {
    const double scale = std::ldexp(1.0, -k * dim);
    next.clear();
    next_lists.clear();
    for (const Live &at : live)
    {
      const SubElement &s = at.s;
      const std::vector<std::size_t> &open = at.open;
      double cs[3] = {}, rs = 0.0;
      map.Ball(s, cs, rs);
      const std::vector<std::uint32_t> *read = &all;
      if (at.list >= 0)
      {
        double gap = 0.0;
        for (int d = 0; d < dim; d++)
        {
          gap += (cs[d] - at.c[d]) * (cs[d] - at.c[d]);
        }
        const double margin = kReachMargin * (size_of(cs) + size_of(at.c.data()) +
                                              near.Radius() + near.TieTolerance() + at.r);
        if (std::sqrt(gap) + 2.0 * rs + margin <= 2.0 * at.r)
        {
          read = &lists[static_cast<std::size_t>(at.list)];
        }
      }
      // The minimum a slot group in one pass, then the best and the second best over the
      // groups (an open slot's `other` is the best of the groups that are not its own).
      distance.resize(read->size());
      touched.clear();
      for (std::size_t n = 0; n < read->size(); n++)
      {
        const double d = near.Distance(cs, (*read)[n]);
        distance[n] = d;
        double &nearest = group_min[group[(*read)[n]]];
        if (d < nearest)
        {
          if (nearest == inf)
          {
            touched.push_back(group[(*read)[n]]);
          }
          nearest = d;
        }
      }
      double best = inf, second = inf;
      std::int64_t best_group = -1;
      for (const std::uint32_t g : touched)
      {
        const double m = group_min[g];
        if (m < best)
        {
          second = best;
          best = m;
          best_group = g;
        }
        else if (m < second)
        {
          second = m;
        }
      }
      work.balls++;
      std::vector<std::size_t> undecided;
      for (std::size_t j = 0; j < open.size(); j++)
      {
        const std::int64_t g = slot_group[open[j]];
        const double owned = (g >= 0) ? group_min[static_cast<std::size_t>(g)] : inf;
        const double other = (g >= 0 && g == best_group) ? second : best;
        const int inside = near.Decide(owned, other, rs);
        for (int l = 0; l < 2 && inside > 0; l++)
        {
          if (k <= kLevels[l])
          {
            AddRule(s, ir, scale, map, nullptr, rules[open[j]].level[l]);
          }
        }
        if (inside == 0)
        {
          undecided.push_back(open[j]);
        }
      }
      for (const std::uint32_t g : touched)
      {
        group_min[g] = inf;
      }
      if (undecided.empty())
      {
        continue;
      }
      // The ball's own list (none for a ball below the coordinates' rounding).
      const bool cut =
          rs >= kReachMargin * (size_of(cs) + near.Radius() + near.TieTolerance());
      if (cut)
      {
        const double reach = near.Radius() + 2.0 * rs + near.TieTolerance();
        kept.clear();
        for (std::size_t n = 0; n < read->size(); n++)
        {
          if (distance[n] <= reach)
          {
            kept.push_back((*read)[n]);
          }
        }
      }
      if (k == kLevels[0] || k == kLevels[1])
      {
        AddSampledRules(s, ir, scale, k, map, near, cut ? kept : *read, point_distance,
                        slots, undecided, rules, work);
      }
      if (k < kLevels[1])
      {
        std::int64_t list = -1;
        if (cut && !(read == &all && kept.size() == all.size()))
        {
          next_lists.push_back(kept);
          list = static_cast<std::int64_t>(next_lists.size()) - 1;
        }
        children.clear();
        Refine(s, map, children);
        for (const auto &child : children)
        {
          next.push_back({child, undecided, list, {cs[0], cs[1], cs[2]}, rs});
        }
      }
    }
    std::swap(live, next);
    std::swap(lists, next_lists);
  }
  for (std::size_t i = 0; i < slots.size(); i++)
  {
    built[i] = rules[i].level[0].GetNPoints() > 0 || rules[i].level[1].GetNPoints() > 0;
  }
  return built;
}

std::array<std::vector<double>, 2> IntegrateDensity(mfem::Mesh &mesh,
                                                    const CellIndicator &cell,
                                                    int field_order, int nc,
                                                    const Density &density, Mode mode)
{
  std::array<std::vector<CompensatedSum>, 2> totals = {std::vector<CompensatedSum>(nc),
                                                       std::vector<CompensatedSum>(nc)};
  mfem::IsoparametricTransformation T;
  ElementRules rules;
  mfem::Vector x(mesh.SpaceDimension()), values(nc), element(nc);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementTransformation(e, &T);
    if (!BuildElementRules(T, cell, FieldRuleOrder(field_order, T), rules, mode))
    {
      continue;
    }
    for (int l = 0; l < 2; l++)
    {
      element = 0.0;
      for (int i = 0; i < rules.level[l].GetNPoints(); i++)
      {
        const auto &ip = rules.level[l].IntPoint(i);
        T.SetIntPoint(&ip);
        T.Transform(ip, x);
        density(x, values);
        element.Add(ip.weight * T.Weight(), values);
      }
      for (int c = 0; c < nc; c++)
      {
        totals[l][c].Add(element(c));
      }
    }
  }
  std::array<std::vector<double>, 2> sums;
  for (int l = 0; l < 2; l++)
  {
    for (const auto &total : totals[l])
    {
      sums[l].push_back(total.Value());
    }
  }
  return sums;
}

CellIndicator CellFromArrays(const std::vector<int> &slots,
                             const std::vector<double> &points, double radius,
                             double tie_tolerance, int slot, int dimension)
{
  MFEM_VERIFY(points.size() == 6 * slots.size(),
              "A cell handed as arrays needs two end points (6 numbers) a segment!");
  std::vector<Segment> segments(slots.size());
  for (std::size_t k = 0; k < slots.size(); k++)
  {
    segments[k].slot = slots[k];
    for (int d = 0; d < 3; d++)
    {
      segments[k].first[d] = points[6 * k + d];
      segments[k].direction[d] = points[6 * k + 3 + d] - points[6 * k + d];
    }
  }
  return {std::move(segments), radius, tie_tolerance, slot, dimension};
}

namespace
{

// The points every table of gradients of this process has evaluated past its cap.
std::size_t gradients_past_cap_of_process = 0;

}  // namespace

std::size_t ReferenceValueTable::KeyHash::operator()(const Key &key) const noexcept
{
  // The element's address and the three coordinates' bits, mixed word by word.
  std::uint64_t h = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(key.fe));
  for (const auto word : key.x)
  {
    h ^= word + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
  }
  return static_cast<std::size_t>(h);
}

ReferenceValueTable::Key ReferenceValueTable::KeyOf(const mfem::FiniteElement &fe,
                                                    const mfem::IntegrationPoint &ip)
{
  return {&fe,
          {std::bit_cast<std::uint64_t>(ip.x), std::bit_cast<std::uint64_t>(ip.y),
           std::bit_cast<std::uint64_t>(ip.z)}};
}

ReferenceValueTable ReferenceValueTable::VectorShapes(std::size_t max_bytes)
{
  ReferenceValueTable shapes(false);
  shapes.vector_shapes = true;
  shapes.max_bytes = max_bytes;
  return shapes;
}

ReferenceValueTable ReferenceValueTable::Gradients(std::size_t max_bytes)
{
  ReferenceValueTable gradients(false);
  gradients.gradients = true;
  gradients.max_bytes = max_bytes;
  return gradients;
}

const ReferenceValueTable::Values &
ReferenceValueTable::Get(const mfem::FiniteElement &fe, const mfem::IntegrationPoint &ip)
{
  MFEM_VERIFY(!vector_shapes, "A table of vector shapes holds no basis gradients!");
  MFEM_VERIFY(!gradients, "A table of gradients is read by Gradient alone!");
  const Key key = KeyOf(fe, ip);
  if (const auto it = table.find(key); it != table.end())
  {
    return it->second;
  }
  Values &values = (table.size() < kMaxPoints) ? table[key] : scratch;
  past_cap += (&values == &scratch) ? 1 : 0;
  values.dshape.SetSize(fe.GetDof(), fe.GetDim());
  fe.CalcDShape(ip, values.dshape);
  if (with_shape)
  {
    values.shape.SetSize(fe.GetDof());
    fe.CalcShape(ip, values.shape);
  }
  return values;
}

const mfem::DenseMatrix &ReferenceValueTable::VectorShape(const mfem::FiniteElement &fe,
                                                          const mfem::IntegrationPoint &ip)
{
  MFEM_VERIFY(vector_shapes, "A table of basis gradients holds no vector shapes!");
  const Key key = KeyOf(fe, ip);
  if (const auto it = table.find(key); it != table.end())
  {
    return it->second.dshape;
  }
  // An entry's bytes: its shapes, the map's node (the key, the values, a link and the
  // hash) and a bucket.
  const std::size_t bytes =
      sizeof(double) * static_cast<std::size_t>(fe.GetDof() * fe.GetDim()) +
      sizeof(std::pair<const Key, Values>) + 3 * sizeof(void *);
  const bool keep = kept_bytes + bytes <= max_bytes;
  Values &values = keep ? table[key] : scratch;
  kept_bytes += keep ? bytes : 0;
  past_cap += keep ? 0 : 1;
  values.dshape.SetSize(fe.GetDof(), fe.GetDim());
  fe.CalcVShape(ip, values.dshape);
  return values.dshape;
}

const mfem::DenseMatrix &ReferenceValueTable::Gradient(const mfem::FiniteElement &fe,
                                                       const mfem::IntegrationPoint &ip)
{
  MFEM_VERIFY(gradients, "A table of basis values or of shapes holds no gradients!");
  const Key key = KeyOf(fe, ip);
  if (const auto it = table.find(key); it != table.end())
  {
    return it->second.dshape;
  }
  // An entry's bytes as VectorShape counts them: the gradients, the map's node, a bucket.
  const std::size_t bytes =
      sizeof(double) * static_cast<std::size_t>(fe.GetDof() * fe.GetDim()) +
      sizeof(std::pair<const Key, Values>) + 3 * sizeof(void *);
  const bool keep = kept_bytes + bytes <= max_bytes;
  Values &values = keep ? table[key] : scratch;
  kept_bytes += keep ? bytes : 0;
  past_cap += keep ? 0 : 1;
  gradients_past_cap_of_process += keep ? 0 : 1;
  values.dshape.SetSize(fe.GetDof(), fe.GetDim());
  fe.CalcDShape(ip, values.dshape);
  return values.dshape;
}

std::size_t ReferenceValueTable::GradientsPastCapOfProcess()
{
  return gradients_past_cap_of_process;
}

void ReferenceValueTable::Transform(const mfem::FiniteElement &fe,
                                    const mfem::DenseMatrix &point_mat,
                                    const mfem::IntegrationPoint &ip,
                                    mfem::DenseMatrix &jacobian,
                                    mfem::DenseMatrix &inverse_jacobian, double &weight,
                                    mfem::Vector &x)
{
  // MFEM's steps (fem/eltrans.cpp) with the same functions on the same operands.
  const Values &values = Get(fe, ip);
  jacobian.SetSize(point_mat.Height(), values.dshape.Width());
  mfem::Mult(point_mat, values.dshape, jacobian);
  inverse_jacobian.SetSize(jacobian.Width(), jacobian.Height());
  mfem::CalcInverse(jacobian, inverse_jacobian);
  weight = jacobian.Weight();
  x.SetSize(point_mat.Height());
  point_mat.Mult(values.shape, x);
}

int ElementCandidateClass(mfem::ElementTransformation &T, const CellIndicator &cell)
{
  ElementMap map(T);
  SubElement root = {};
  for (int v = 1; v <= map.Dimension(); v++)
  {
    root[v][v - 1] = 1.0;
  }
  double c[3] = {}, r = 0.0;
  map.Ball(root, c, r);
  const CellIndicator near = cell.Near(c, r);
  if (near.Empty())
  {
    return -1;
  }
  const int inside = near.Classify(c, r);
  return (inside > 0) ? 1 : (inside < 0) ? -1 : 0;
}

namespace
{

// CALLER 1's work on one element (one routine for an element computed by its owner and for
// one handed to another process: its results are a function of its inputs alone): the cut
// rules, then at the two levels K = SUM over the rule's points of w |J| (grad N) eps
// (grad N)^T, the fields' block V^T K V (n x n) and the element's volume and first moments.
class CellMatrixKernel
{
public:
  std::array<mfem::DenseMatrix, 2> contribution;
  std::array<mfem::Vector, 2> element;
  ReferenceValueTable field_values{false}, geometry_values{true};

  // The element's cut rules; false when they hold no point.
  bool Rules(const mfem::FiniteElement &fe, mfem::ElementTransformation &T,
             const CellIndicator &cell, bool axisymmetric)
  {
    return BuildElementRules(T, cell, CallerRuleOrder(fe.GetOrder(), T, axisymmetric),
                             rules);
  }

  // The contributions of the element whose rules were built last (values: ndof x n).
  void Contributions(const mfem::FiniteElement &fe, mfem::IsoparametricTransformation &T,
                     const mfem::DenseMatrix &values, const mfem::DenseMatrix &eps,
                     bool axisymmetric);

  // The element's record: at each level the upper triangle (i <= j, column by column) of
  // its contribution, then its volume and first moments; what its owner adds
  // (CellMatrixTotals).
  void Pack(double *record) const
  {
    for (int l = 0; l < 2; l++)
    {
      const int n = contribution[l].Width();
      for (int j = 0; j < n; j++)
      {
        for (int i = 0; i <= j; i++)
        {
          *record++ = contribution[l](i, j);
        }
      }
      for (int d = 0; d < element[l].Size(); d++)
      {
        *record++ = element[l](d);
      }
    }
  }

private:
  ElementRules rules;
  mfem::DenseMatrix dshape, scaled, K, KV, jacobian, inverse_jacobian;
  mfem::Vector x;
};

void CellMatrixKernel::Contributions(const mfem::FiniteElement &fe,
                                     mfem::IsoparametricTransformation &T,
                                     const mfem::DenseMatrix &values,
                                     const mfem::DenseMatrix &eps, bool axisymmetric)
{
  const int ndof = fe.GetDof(), n = values.Width(), dim = eps.Height();
  dshape.SetSize(ndof, dim);
  scaled.SetSize(ndof, dim);
  x.SetSize(dim);
  for (int l = 0; l < 2; l++)
  {
    // K = sum over the rule's points of w |J| (grad N) eps (grad N)^T; then V^T K V.
    K.SetSize(ndof);
    K = 0.0;
    element[l].SetSize(dim + 1);
    element[l] = 0.0;
    for (int i = 0; i < rules.level[l].GetNPoints(); i++)
    {
      const auto &ip = rules.level[l].IntPoint(i);
      // CalcPhysDShape, T.Transform and T.Weight by MFEM's own steps, the elements' basis
      // values kept by the point: the same functions on the same bits.
      double weight = 0.0;
      geometry_values.Transform(*T.GetFE(), T.GetPointMat(), ip, jacobian, inverse_jacobian,
                                weight, x);
      mfem::Mult(field_values.Get(fe, ip).dshape, inverse_jacobian, dshape);
      double w = ip.weight * weight;
      if (axisymmetric)
      {
        w *= RevolutionMeasure(x);
      }
      mfem::Mult(dshape, eps, scaled);
      mfem::AddMult_a_ABt(w, scaled, dshape, K);
      element[l](0) += w;
      for (int d = 0; d < dim; d++)
      {
        element[l](d + 1) += w * x(d);
      }
    }
    KV.SetSize(ndof, n);
    mfem::Mult(K, values, KV);
    contribution[l].SetSize(n);
    mfem::MultAtB(values, KV, contribution[l]);
  }
}

// CALLER 1's compensated totals on one process (CompensatedSum): each element's record
// (CellMatrixKernel::Pack) enters them whole, in the order of the process's elements: the
// sequence of addends of each total is the element loop's, wherever the element was
// computed. The upper triangle is summed; the lower one is its mirror (the stored table
// reads j >= i).
class CellMatrixTotals
{
public:
  CellMatrixTotals(int n, int dim) : n(n), dim(dim)
  {
    for (int l = 0; l < 2; l++)
    {
      matrix[l].resize(static_cast<std::size_t>(n) * (n + 1) / 2);
      moments[l].resize(dim + 1);
    }
  }

  // The doubles of one element's record.
  int RecordSize() const { return 2 * (n * (n + 1) / 2 + dim + 1); }

  void Add(const double *record)
  {
    for (int l = 0; l < 2; l++)
    {
      for (auto &entry : matrix[l])
      {
        entry.Add(0.5 * *record++);
      }
      for (auto &moment : moments[l])
      {
        moment.Add(*record++);
      }
    }
  }

  // The totals summed over the processes, as the element loop summed them before: the full
  // n x n buffer (the upper triangle at its positions), then the lower triangle mirrored.
  // This process's words first (CellMatrix::process_totals).
  void Result(CellMatrix &result, MPI_Comm comm) const
  {
    for (int l = 0; l < 2; l++)
    {
      auto &words = result.process_totals[l];
      words.clear();
      for (const auto *totals : {&matrix[l], &moments[l]})
      {
        for (const auto &total : *totals)
        {
          words.push_back(total.sum);
          words.push_back(total.compensation);
        }
      }
      result.matrix[l].SetSize(n);
      result.matrix[l] = 0.0;
      for (int j = 0, p = 0; j < n; j++)
      {
        for (int i = 0; i <= j; i++, p++)
        {
          result.matrix[l](i, j) = matrix[l][p].Value();
        }
      }
      result.moments[l].assign(dim + 1, 0.0);
      for (int d = 0; d <= dim; d++)
      {
        result.moments[l][d] = moments[l][d].Value();
      }
      Mpi::GlobalSum(n * n, result.matrix[l].GetData(), comm);
      Mpi::GlobalSum(dim + 1, result.moments[l].data(), comm);
      for (int j = 0; j < n; j++)
      {
        for (int i = 0; i < j; i++)
        {
          result.matrix[l](j, i) = result.matrix[l](i, j);
        }
      }
    }
  }

private:
  int n, dim;
  std::array<std::vector<CompensatedSum>, 2> matrix, moments;
};

// A stop raised on any process told on every process: the text of the lowest process that
// has one is broadcast and every process stops with it (no process waits on one that left).
void StopOnAnyProcessText(MPI_Comm comm, const std::string &text)
{
  int first = text.empty() ? Mpi::Size(comm) : Mpi::Rank(comm);
  Mpi::GlobalMin(1, &first, comm);
  if (first == Mpi::Size(comm))
  {
    return;
  }
  std::string told = (Mpi::Rank(comm) == first) ? text : std::string();
  int length = static_cast<int>(told.size());
  Mpi::Broadcast(1, &length, first, comm);
  told.resize(static_cast<std::size_t>(length));
  Mpi::Broadcast(length, told.data(), first, comm);
  MFEM_ABORT(told);
}

// THE SPREAD OF CALLER 1: the elements a cell meets sit on few processes and the others
// wait. A process holding much more than the mean (a giver) hands all its candidates to
// processes below the mean (its takers), which compute them by the same kernel and return
// each element's record; the giver adds them in its own element order.
// The elements of a chunk: one message of inputs and one of records between the two.
constexpr int kHandOutChunk = 64;
// A cut element's weight against a whole element's 1 (its sub-elements' points at levels 2
// and 3, an estimate): it balances the plan only; no value depends on it.
constexpr std::int64_t kCutElementWeight = 10;
constexpr int kInputsTag = 1, kRecordsTag = 2;

// The plan, alike on every process (integer arithmetic on the gathered counts and weights).
struct HandOutPlan
{
  bool stop = false;                  // a process failed in its candidate walk
  std::vector<int> takers;            // this process's takers (chunk q -> taker q mod size)
  int giver = -1, taker_index = -1;   // the giver this process serves, its place there
  int giver_takers = 0;               // that giver's takers
  std::int64_t giver_candidates = 0;  // that giver's candidates
  int givers = 0, serving = 0;        // over the processes (the stage line)
  std::int64_t handed_out = 0;
  // The inputs a taker holds at most in one round (HandOutRounds): the caller's, alike.
  std::size_t round_bytes = kCellMatrixRoundBytes;
};

// Givers: at least one chunk of candidates and a weight above giver_factor times the mean;
// takers: below the mean, shared among the givers in proportion to the givers' weights, ONE
// giver a taker (a taker waits on one process only). None when a process stopped or cannot
// hand out (eligible: one order, simplices), at one process, or without a giver or a taker.
HandOutPlan MakeHandOutPlan(MPI_Comm comm, std::int64_t count, std::int64_t weight,
                            bool eligible, bool stop, double giver_factor)
{
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const std::int64_t mine[4] = {count, weight, eligible ? 1 : 0, stop ? 1 : 0};
  std::vector<std::int64_t> all(4 * static_cast<std::size_t>(size));
  MPI_Allgather(mine, 4, MPI_INT64_T, all.data(), 4, MPI_INT64_T, comm);
  HandOutPlan plan;
  std::int64_t total = 0;
  bool every_eligible = true;
  for (int p = 0; p < size; p++)
  {
    total += all[4 * p + 1];
    every_eligible = every_eligible && all[4 * p + 2] == 1;
    plan.stop = plan.stop || all[4 * p + 3] == 1;
  }
  if (plan.stop || !every_eligible || size < 2 || total == 0)
  {
    return plan;
  }
  // w / mean = w size / total, in doubles alike on every process (exact below 2^53).
  const auto above = [&](std::int64_t w)
  { return static_cast<double>(w) * size > giver_factor * static_cast<double>(total); };
  std::vector<int> givers, takers;
  std::int64_t given = 0;
  for (int p = 0; p < size; p++)
  {
    const std::int64_t c = all[4 * p], w = all[4 * p + 1];
    if (c >= kHandOutChunk && above(w))
    {
      givers.push_back(p);
      given += w;
    }
    else if (w * size < total)
    {
      takers.push_back(p);
    }
  }
  std::int64_t cumulative = 0;
  std::size_t begin = 0;
  for (const int g : givers)
  {
    cumulative += all[4 * g + 1];
    const auto end = static_cast<std::size_t>(static_cast<std::int64_t>(takers.size()) *
                                              cumulative / given);
    if (end == begin)
    {
      continue;  // no taker for this giver: it keeps its candidates
    }
    plan.givers++;
    plan.serving += static_cast<int>(end - begin);
    plan.handed_out += all[4 * g];
    for (std::size_t k = begin; k < end; k++)
    {
      if (takers[k] == rank)
      {
        plan.giver = g;
        plan.taker_index = static_cast<int>(k - begin);
        plan.giver_takers = static_cast<int>(end - begin);
        plan.giver_candidates = all[4 * g];
      }
    }
    if (g == rank)
    {
      plan.takers.assign(takers.begin() + begin, takers.begin() + end);
    }
    begin = end;
  }
  return plan;
}

// A giver's chunks by rounds, alike on the giver and its takers: chunk q (candidates q c to
// q c + c - 1, c = kHandOutChunk) goes to taker q mod takers; a round holds at most
// per_round chunks a taker (round_bytes of inputs, kCellMatrixRoundBytes in a leg).
struct HandOutRounds
{
  std::int64_t candidates, chunks, span;
  int takers;
  HandOutRounds(std::int64_t candidates, int takers, std::size_t chunk_doubles,
                std::size_t round_bytes)
    : candidates(candidates), chunks((candidates + kHandOutChunk - 1) / kHandOutChunk),
      takers(takers)
  {
    const auto per_round =
        std::max<std::size_t>(1, round_bytes / (sizeof(double) * chunk_doubles));
    span = static_cast<std::int64_t>(per_round) * takers;
  }
  std::int64_t Rounds() const { return (chunks + span - 1) / span; }
  std::int64_t First(std::int64_t round) const { return round * span; }
  std::int64_t End(std::int64_t round) const
  {
    return std::min(chunks, (round + 1) * span);
  }
  int Elements(std::int64_t q) const
  {
    return static_cast<int>(
        std::min<std::int64_t>(kHandOutChunk, candidates - q * kHandOutChunk));
  }
};

// One cell's pass on one process (CALLER 1): its candidates, then its elements computed in
// place or handed out, and its giver's elements served, into its compensated totals. A
// failure leaves its text in `stop` (StopOnAnyProcessText tells it on every process).
class CellMatrixPass
{
public:
  CellMatrixPass(mfem::ParFiniteElementSpace &fespace,
                 const std::vector<const mfem::Vector *> &fields,
                 const Permittivity &epsilon, const CellIndicator &cell, bool axisymmetric);

  void Candidates();
  void InPlace();
  void HandOut(const HandOutPlan &plan, MPI_Comm comm);
  void Serve(const HandOutPlan &plan, MPI_Comm comm);

  std::vector<int> candidates;  // this process's elements, in its order
  std::int64_t weight = 0;
  bool eligible = true;  // its elements are the collections' simplex elements, one order
  std::string stop;
  CellMatrixKernel kernel;
  CellMatrixTotals totals;

private:
  // A giver's inputs of element e: its transformation's point matrix (dim x gdof), its
  // permittivity (by its attribute, on this its owner), the fields' values on its dofs.
  void Pack(int e, double *inputs);
  // A taker's work on one handed-out element; false when its rules hold no point.
  bool Compute(const double *inputs, double *record);
  void Fail(const std::exception &error);
  // The inputs and the records of one chunk, each led by its status (0, or 1: failed).
  std::size_t ChunkInputs() const { return 1 + kHandOutChunk * input_doubles; }
  std::size_t ChunkRecords() const { return 1 + kHandOutChunk * (1 + record_doubles); }

  mfem::ParFiniteElementSpace &fespace;
  mfem::ParMesh &mesh;
  const std::vector<const mfem::Vector *> &fields;
  const Permittivity &epsilon;
  const CellIndicator &cell;
  const bool axisymmetric;
  const int n, dim;
  const mfem::FiniteElement *field_fe = nullptr, *geometry_fe = nullptr;
  int ndof = 0, gdof = 0;
  std::size_t input_doubles = 0, record_doubles = 0;
  mfem::IsoparametricTransformation T;
  mfem::Array<int> vdofs;
  mfem::DenseMatrix values, eps;
  mfem::Vector column;
  std::vector<double> record;
};

CellMatrixPass::CellMatrixPass(mfem::ParFiniteElementSpace &fespace,
                               const std::vector<const mfem::Vector *> &fields,
                               const Permittivity &epsilon, const CellIndicator &cell,
                               bool axisymmetric)
  : totals(static_cast<int>(fields.size()), fespace.GetParMesh()->SpaceDimension()),
    fespace(fespace), mesh(*fespace.GetParMesh()), fields(fields), epsilon(epsilon),
    cell(cell), axisymmetric(axisymmetric), n(static_cast<int>(fields.size())),
    dim(mesh.SpaceDimension())
{
  // The elements a taker builds from its giver's inputs: the collections' simplex elements
  // (Mesh::GetElementTransformation's choice for the geometry's element).
  const auto geom =
      (mesh.Dimension() == 3) ? mfem::Geometry::TETRAHEDRON : mfem::Geometry::TRIANGLE;
  const mfem::GridFunction *nodes = mesh.GetNodes();
  field_fe = fespace.FEColl()->FiniteElementForGeometry(geom);
  geometry_fe = nodes ? nodes->FESpace()->FEColl()->FiniteElementForGeometry(geom)
                      : mfem::Mesh::GetTransformationFEforElementType(
                            mfem::Element::TypeFromGeometry(geom));
  eligible = field_fe && geometry_fe && !fespace.IsVariableOrder() &&
             fespace.GetVDim() == 1 && !mesh.NURBSext &&
             (!nodes || !nodes->FESpace()->IsVariableOrder());
  ndof = field_fe ? field_fe->GetDof() : 0;
  gdof = geometry_fe ? geometry_fe->GetDof() : 0;
  input_doubles = static_cast<std::size_t>(dim * gdof + dim * dim + ndof * n);
  record_doubles = static_cast<std::size_t>(totals.RecordSize());
  record.resize(record_doubles);
  eps.SetSize(dim);  // a Permittivity reads its size (dim x dim) from the matrix it fills
}

void CellMatrixPass::Fail(const std::exception &error)
{
  stop = fmt::format("Electrostatic \"CellMatrix\", process {:d}: {}",
                     Mpi::Rank(mesh.GetComm()), error.what());
}

void CellMatrixPass::Candidates()
{
  try
  {
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      mesh.GetElementTransformation(e, &T);
      const int kind = ElementCandidateClass(T, cell);
      if (kind < 0)
      {
        continue;
      }
      candidates.push_back(e);
      weight += (kind > 0) ? 1 : kCutElementWeight;
      eligible = eligible && fespace.GetFE(e) == field_fe && T.GetFE() == geometry_fe;
    }
  }
  catch (const std::exception &error)
  {
    Fail(error);
  }
}

void CellMatrixPass::InPlace()
{
  for (std::size_t c = 0; c < candidates.size() && stop.empty(); c++)
  {
    try
    {
      const int e = candidates[c];
      const mfem::FiniteElement &fe = *fespace.GetFE(e);
      mesh.GetElementTransformation(e, &T);
      if (!kernel.Rules(fe, T, cell, axisymmetric))
      {
        continue;
      }
      // The fields' values on the element's dofs (ndof x n).
      fespace.GetElementVDofs(e, vdofs);
      values.SetSize(fe.GetDof(), n);
      for (int i = 0; i < n; i++)
      {
        fields[i]->GetSubVector(vdofs, column);
        values.SetCol(i, column);
      }
      epsilon(mesh.GetAttribute(e), eps);
      kernel.Contributions(fe, T, values, eps, axisymmetric);
      kernel.Pack(record.data());
      totals.Add(record.data());
    }
    catch (const std::exception &error)
    {
      Fail(error);
    }
  }
}

void CellMatrixPass::Pack(int e, double *inputs)
{
  mesh.GetElementTransformation(e, &T);
  const mfem::DenseMatrix &points = T.GetPointMat();
  inputs = std::copy(points.GetData(), points.GetData() + dim * gdof, inputs);
  epsilon(mesh.GetAttribute(e), eps);
  inputs = std::copy(eps.GetData(), eps.GetData() + dim * dim, inputs);
  fespace.GetElementVDofs(e, vdofs);
  for (int i = 0; i < n; i++)
  {
    fields[i]->GetSubVector(vdofs, column);
    inputs = std::copy(column.GetData(), column.GetData() + ndof, inputs);
  }
}

bool CellMatrixPass::Compute(const double *inputs, double *out)
{
  // The owner's transformation rebuilt from its element and point matrix (the same bits).
  T.SetFE(geometry_fe);
  T.GetPointMat().SetSize(dim, gdof);
  std::copy(inputs, inputs + dim * gdof, T.GetPointMat().GetData());
  T.Reset();
  if (!kernel.Rules(*field_fe, T, cell, axisymmetric))
  {
    return false;
  }
  inputs += dim * gdof;
  eps.SetSize(dim);
  std::copy(inputs, inputs + dim * dim, eps.GetData());
  inputs += dim * dim;
  values.SetSize(ndof, n);
  std::copy(inputs, inputs + ndof * n, values.GetData());
  kernel.Contributions(*field_fe, T, values, eps, axisymmetric);
  kernel.Pack(out);
  return true;
}

void CellMatrixPass::HandOut(const HandOutPlan &plan, MPI_Comm comm)
{
  const int takers = static_cast<int>(plan.takers.size());
  const HandOutRounds rounds(static_cast<std::int64_t>(candidates.size()), takers,
                             ChunkInputs(), plan.round_bytes);
  std::vector<double> inputs(ChunkInputs()), records(ChunkRecords());
  for (std::int64_t round = 0; round < rounds.Rounds(); round++)
  {
    // The round's inputs, taker by taker in its chunks' order (a failure: status 1 only).
    for (int h = 0; h < takers; h++)
    {
      for (auto q = rounds.First(round) + h; q < rounds.End(round); q += takers)
      {
        const int k = rounds.Elements(q);
        try
        {
          for (int i = 0; i < k && stop.empty(); i++)
          {
            Pack(candidates[q * kHandOutChunk + i], &inputs[1 + i * input_doubles]);
          }
        }
        catch (const std::exception &error)
        {
          Fail(error);
        }
        inputs[0] = stop.empty() ? 0.0 : 1.0;
        const std::size_t count = stop.empty() ? 1 + k * input_doubles : 1;
        MPI_Send(inputs.data(), static_cast<int>(count), MPI_DOUBLE, plan.takers[h],
                 kInputsTag, comm);
      }
    }
    // The round's records in chunk order: each element's enters the totals at its place.
    for (auto q = rounds.First(round); q < rounds.End(round); q++)
    {
      MPI_Recv(records.data(), static_cast<int>(records.size()), MPI_DOUBLE,
               plan.takers[q % takers], kRecordsTag, comm, MPI_STATUS_IGNORE);
      const int k = rounds.Elements(q);
      const double *r = &records[1 + k];
      for (int i = 0; i < k && records[0] == 0.0 && stop.empty(); i++)
      {
        if (records[1 + i] != 0.0)  // the element met the cell
        {
          totals.Add(r);
          r += record_doubles;
        }
      }
    }
  }
}

void CellMatrixPass::Serve(const HandOutPlan &plan, MPI_Comm comm)
{
  const HandOutRounds rounds(plan.giver_candidates, plan.giver_takers, ChunkInputs(),
                             plan.round_bytes);
  std::vector<double> job, records(ChunkRecords());
  std::vector<std::int64_t> chunks;
  for (std::int64_t round = 0; round < rounds.Rounds(); round++)
  {
    // This taker's chunks of the round, received whole before any is computed.
    chunks.clear();
    for (auto q = rounds.First(round) + plan.taker_index; q < rounds.End(round);
         q += plan.giver_takers)
    {
      chunks.push_back(q);
    }
    job.resize(chunks.size() * ChunkInputs());
    for (std::size_t j = 0; j < chunks.size(); j++)
    {
      MPI_Recv(&job[j * ChunkInputs()], static_cast<int>(ChunkInputs()), MPI_DOUBLE,
               plan.giver, kInputsTag, comm, MPI_STATUS_IGNORE);
    }
    // Each chunk's records (its status, a flag an element, the records of those that met
    // the cell), sent before the next chunk is computed.
    for (std::size_t j = 0; j < chunks.size(); j++)
    {
      const double *in = &job[j * ChunkInputs()];
      const int k = rounds.Elements(chunks[j]);
      double *r = &records[1 + k];
      records[0] = 1.0;
      try
      {
        for (int i = 0; i < k && in[0] == 0.0 && stop.empty(); i++)
        {
          const bool met = Compute(in + 1 + i * input_doubles, r);
          records[1 + i] = met ? 1.0 : 0.0;
          r += met ? record_doubles : 0;
        }
        records[0] = (in[0] == 0.0 && stop.empty()) ? 0.0 : 1.0;
      }
      catch (const std::exception &error)
      {
        Fail(error);
      }
      const std::size_t count =
          (records[0] == 0.0) ? static_cast<std::size_t>(r - records.data()) : 1;
      MPI_Send(records.data(), static_cast<int>(count), MPI_DOUBLE, plan.giver, kRecordsTag,
               comm);
    }
  }
}

}  // namespace

CellMatrix AssembleCellMatrix(mfem::ParFiniteElementSpace &fespace,
                              const std::vector<const mfem::Vector *> &fields,
                              const Permittivity &epsilon, const CellIndicator &cell,
                              bool axisymmetric, double giver_factor,
                              std::size_t round_bytes)
{
  auto &mesh = *fespace.GetParMesh();
  const MPI_Comm comm = mesh.GetComm();
  VerifyAxisymmetric(mesh, axisymmetric);
  // BuildElementRules's check, made on every process before any element.
  MFEM_VERIFY(cell.Dimension() == mesh.Dimension(),
              "The cut cell's dimension is not the mesh's!");
  CellMatrixPass pass(fespace, fields, epsilon, cell, axisymmetric);
  pass.Candidates();
  auto plan = MakeHandOutPlan(comm, static_cast<std::int64_t>(pass.candidates.size()),
                              pass.weight, pass.eligible, !pass.stop.empty(), giver_factor);
  plan.round_bytes = round_bytes;  // the same on every process (the caller's)
  if (plan.givers > 0)
  {
    // The hand-out's messages on a communicator of their own.
    MPI_Comm spread;
    MPI_Comm_dup(comm, &spread);
    if (!plan.takers.empty())
    {
      pass.HandOut(plan, spread);  // a giver keeps none of its candidates
    }
    else if (plan.giver >= 0)
    {
      pass.Serve(plan, spread);  // a taker serves its giver before its own candidates
    }
    MPI_Comm_free(&spread);
  }
  if (!plan.stop && plan.takers.empty())
  {
    pass.InPlace();
  }
  StopOnAnyProcessText(comm, pass.stop);
  CellMatrix result;
  pass.totals.Result(result, comm);
  const auto &kernel = pass.kernel;
  std::int64_t work[2] = {
      static_cast<std::int64_t>(kernel.field_values.Kept() + kernel.geometry_values.Kept()),
      static_cast<std::int64_t>(kernel.field_values.PastCap() +
                                kernel.geometry_values.PastCap())};
  Mpi::GlobalSum(2, work, comm);
  result.points_kept = work[0];
  result.points_past_cap = work[1];
  result.elements_handed_out = plan.handed_out;
  result.givers = plan.givers;
  result.takers = plan.serving;
  return result;
}

CellIntegrand PotentialDensity(const mfem::ParGridFunction &phi)
{
  return PotentialDensity(phi,
                          std::make_shared<ReferenceValueTable>(
                              ReferenceValueTable::Gradients(kCellIntegrandTableBytes)));
}

CellIntegrand PotentialDensity(const mfem::ParGridFunction &phi,
                               std::shared_ptr<ReferenceValueTable> gradients)
{
  if (!gradients)
  {
    throw std::invalid_argument("PotentialDensity: a table of reference gradients");
  }
  const mfem::ParFiniteElementSpace *fespace = phi.ParFESpace();
  const int dim = fespace->GetParMesh()->SpaceDimension();
  // GridFunction::GetGradient at an own element is its dof values (GetElementDofValues),
  // dshape = CalcDShape(ip) on dof x fe->GetDim(), gh = dshape^T values and grad =
  // InverseJacobian()^T gh (MultTranspose twice). The potential does not change while the
  // integrand is used: its values are taken once an element (at its first point); an H1
  // simplex's reference gradients depend on the point alone: kept (Gradient: the bits of
  // that evaluation); an element of one Jacobian (HasPointIndependentJacobian) holds the
  // same nonzero numbers in its inverse at every point: its first point's is used (a zero's
  // sign reaches no energy: every sum of them starts at +0). The products are those MFEM
  // calls themselves in GetGradient's order: the value is GetGradient's to the bit. Any
  // other transformation (not an own element of such a space) is GetGradient's own.
  struct Element
  {
    int number = -1;
    const mfem::FiniteElement *fe = nullptr;
    mfem::Vector values;
    bool kept = false, one_jacobian = false, inverse_set = false;
    mfem::DenseMatrix inverse;
  };
  return [&phi, fespace, at = Element(), gradients = std::move(gradients),
          gh = mfem::Vector(), grad = mfem::Vector(dim), flux = mfem::Vector(dim)](
             mfem::ElementTransformation &T, const mfem::DenseMatrix &eps) mutable
  {
    const bool own = T.ElementType == mfem::ElementTransformation::ELEMENT &&
                     T.ElementNo < fespace->GetNE();
    if (own && T.ElementNo != at.number)
    {
      at.number = T.ElementNo;
      at.fe = fespace->GetFE(at.number);
      at.kept = fespace->GetVDim() == 1 &&
                (typeid(*at.fe) == typeid(mfem::H1_TetrahedronElement) ||
                 typeid(*at.fe) == typeid(mfem::H1_TriangleElement));
      at.one_jacobian = at.kept && HasPointIndependentJacobian(T);
      at.inverse_set = false;
      if (at.kept)
      {
        phi.GetElementDofValues(at.number, at.values);
      }
    }
    if (!own || !at.kept)
    {
      phi.GetGradient(T, grad);
      eps.Mult(grad, flux);
      return grad * flux;
    }
    gh.SetSize(at.fe->GetDim());
    gradients->Gradient(*at.fe, T.GetIntPoint()).MultTranspose(at.values, gh);
    if (!at.one_jacobian)
    {
      T.InverseJacobian().MultTranspose(gh, grad);
    }
    else
    {
      if (!at.inverse_set)
      {
        at.inverse = T.InverseJacobian();
        at.inverse_set = true;
      }
      at.inverse.MultTranspose(gh, grad);
    }
    eps.Mult(grad, flux);
    return grad * flux;
  };
}

std::vector<std::array<double, 2>> CellEnergies(const mfem::ParGridFunction &phi,
                                                const Permittivity &epsilon,
                                                const std::vector<CellIndicator> &cells,
                                                bool axisymmetric)
{
  const auto &fespace = *phi.ParFESpace();
  auto &mesh = *fespace.GetParMesh();
  VerifyAxisymmetric(mesh, axisymmetric);
  const int dim = mesh.SpaceDimension();
  std::vector<std::array<CompensatedSum, 2>> totals(cells.size());
  mfem::IsoparametricTransformation T;
  ElementRules rules;
  mfem::DenseMatrix eps(dim);
  mfem::Vector x(dim);
  const CellIntegrand q = PotentialDensity(phi);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    const int order = fespace.GetFE(e)->GetOrder();
    bool have_eps = false;
    for (std::size_t k = 0; k < cells.size(); k++)
    {
      mesh.GetElementTransformation(e, &T);
      if (!BuildElementRules(T, cells[k], CallerRuleOrder(order, T, axisymmetric), rules))
      {
        continue;
      }
      if (!have_eps)
      {
        epsilon(mesh.GetAttribute(e), eps);
        have_eps = true;
      }
      for (int l = 0; l < 2; l++)
      {
        totals[k][l].Add(ElementCellEnergy(T, rules.level[l], eps, axisymmetric, x, q));
      }
    }
  }
  std::vector<std::array<double, 2>> energies(cells.size());
  for (std::size_t k = 0; k < cells.size(); k++)
  {
    energies[k] = {totals[k][0].Value(), totals[k][1].Value()};
  }
  Mpi::GlobalSum(static_cast<int>(2 * cells.size()), energies.data()->data(),
                 mesh.GetComm());
  return energies;
}

namespace
{

// THE SEGMENTS' CANDIDATE GRID (the partition's caller): a uniform grid of cell h; a
// segment is registered in the cell of each of its points sampled at most h / 2 apart (its
// ends among them). It only FINDS candidates: Near(c, reach) reads the cells within reach +
// h of c in each coordinate and keeps the segments whose box grown by reach holds c,
// increasing.
class SegmentBins
{
  using Key = std::array<std::int64_t, 3>;
  double h;
  int dim;
  std::vector<std::array<double, 6>> box;
  std::vector<std::pair<Key, std::size_t>> cells;

  Key KeyOf(const double *x) const
  {
    Key key{};
    for (int d = 0; d < dim; d++)
    {
      key[d] = static_cast<std::int64_t>(std::floor(x[d] / h));
    }
    return key;
  }

public:
  SegmentBins(const std::vector<Segment> &segments, const std::vector<std::size_t> &taken,
              int dim_, double h_);
  std::vector<std::size_t> Near(const double *c, double reach) const;
};

SegmentBins::SegmentBins(const std::vector<Segment> &segments,
                         const std::vector<std::size_t> &taken, int dim_, double h_)
  : h(h_), dim(dim_), box(segments.size())
{
  for (const std::size_t k : taken)
  {
    const Segment &s = segments[k];
    double length = 0.0;
    for (int d = 0; d < dim; d++)
    {
      const double u = s.first[d], v = u + s.direction[d];
      box[k][d] = std::min(u, v), box[k][3 + d] = std::max(u, v);
      length += s.direction[d] * s.direction[d];
    }
    const auto n = static_cast<std::int64_t>(std::ceil(2.0 * std::sqrt(length) / h));
    for (std::int64_t i = 0; i <= n; i++)
    {
      const double t = (n > 0) ? static_cast<double>(i) / static_cast<double>(n) : 0.0;
      double x[3] = {};
      for (int d = 0; d < dim; d++)
      {
        x[d] = s.first[d] + t * s.direction[d];
      }
      cells.emplace_back(KeyOf(x), k);
    }
  }
  std::sort(cells.begin(), cells.end());
  cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
}

std::vector<std::size_t> SegmentBins::Near(const double *c, double reach) const
{
  Key lo{}, hi{};
  for (int d = 0; d < dim; d++)
  {
    lo[d] = static_cast<std::int64_t>(std::floor((c[d] - reach - h) / h));
    hi[d] = static_cast<std::int64_t>(std::floor((c[d] + reach + h) / h));
  }
  // EVERY REGISTRATION WHOSE CELL LIES IN THE BOX [lo, hi] (the set a reading of the box
  // cell by cell finds), by one walk of the registrations, sorted by cell: a registration
  // outside the box in y or z jumps to the first cell after it that can lie in the box
  // again (the keys skipped all lie outside it; in 2D every key's z is 0 = lo = hi), so
  // the walk costs the cells that hold a segment near the box, not the box's volume.
  std::vector<std::size_t> found;
  const auto from = [&](auto at, const Key &key)
  { return std::lower_bound(at, cells.end(), std::make_pair(key, std::size_t{0})); };
  for (auto it = from(cells.begin(), lo); it != cells.end() && it->first[0] <= hi[0];)
  {
    const Key &key = it->first;
    if (key[1] < lo[1])
    {
      it = from(it, {key[0], lo[1], lo[2]});
    }
    else if (key[1] > hi[1])
    {
      it = from(it, {key[0] + 1, lo[1], lo[2]});
    }
    else if (key[2] < lo[2])
    {
      it = from(it, {key[0], key[1], lo[2]});
    }
    else if (key[2] > hi[2])
    {
      it = from(it, {key[0], key[1] + 1, lo[2]});
    }
    else
    {
      found.push_back(it->second);
      ++it;
    }
  }
  std::sort(found.begin(), found.end());
  found.erase(std::unique(found.begin(), found.end()), found.end());
  std::erase_if(found,
                [&](std::size_t k)
                {
                  bool out = false;
                  for (int d = 0; d < dim; d++)
                  {
                    out = out || c[d] < box[k][d] - reach || c[d] > box[k][3 + d] + reach;
                  }
                  return out;
                });
  return found;
}

// An integration rule's points and order taken from `from` into the empty rule `to`
// without a copy: the point arrays swapped, the order set (`from` is left empty). The same
// points in the same storage; the rule's weights array, formed on request from the points,
// is formed again from them (IntegrationRule::GetWeights).
void TakeRule(mfem::IntegrationRule &from, mfem::IntegrationRule &to)
{
  MFEM_ASSERT(to.GetNPoints() == 0, "A rule is taken into an empty rule!");
  mfem::Array<mfem::IntegrationPoint> &a = from, &b = to;
  a.Swap(b);
  to.SetOrder(from.GetOrder());
}

// A held element's rules for this build's element (ruling WR-R41 (2)): its rule order and
// near segments are this element's (end points bit for bit, in their order) and their slots
// pair one to one, order kept, wanted with wanted: each held (index, rules) then moves to
// (the paired slot's index in `wanted`, rules), in its order; else false, nothing moved.
bool KeepElementRules(PartitionCellRules::Element &held, int order,
                      const std::vector<Segment> &near,
                      const std::vector<Segment> &held_segments,
                      const std::vector<int> &held_slots, const std::set<int> &held_wanted,
                      const std::map<int, std::size_t> &wanted,
                      std::vector<std::pair<std::size_t, ElementRules>> &slots)
{
  const auto same = [](double x, double y)
  { return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y); };
  if (held.order != order || held.near.size() != near.size())
  {
    return false;
  }
  std::map<int, int> to;  // a held slot -> this build's
  for (std::size_t j = 0; j < near.size(); j++)
  {
    const Segment &a = held_segments[held.near[j]], &b = near[j];
    bool equal = (held_wanted.count(a.slot) > 0) == (wanted.count(b.slot) > 0);
    for (int d = 0; d < 3; d++)
    {
      equal = equal && same(a.first[d], b.first[d]) && same(a.direction[d], b.direction[d]);
    }
    if (!equal || to.emplace(a.slot, b.slot).first->second != b.slot)
    {
      return false;
    }
  }
  for (auto it = to.begin(); it != to.end() && std::next(it) != to.end(); ++it)
  {
    if (!(it->second < std::next(it)->second))
    {
      return false;
    }
  }
  // The held rules are taken, not copied (an IntegrationRule has no move: its declared
  // destructor suppresses it, so moving ElementRules copies every point), and the list is
  // reserved first (no rule copied again as it grows).
  slots.reserve(slots.size() + held.slots.size());
  for (auto &[k, rules] : held.slots)
  {
    auto &taken =
        slots.emplace_back(wanted.at(to.at(held_slots[k])), ElementRules{}).second;
    for (std::size_t l = 0; l < taken.level.size(); l++)
    {
      TakeRule(rules.level[l], taken.level[l]);
    }
  }
  return true;
}

}  // namespace

std::vector<std::array<double, 2>>
PartitionCellEnergies(const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                      const Permittivity &epsilon, const std::vector<Segment> &segments,
                      double radius, double tie_tolerance, const std::vector<int> &slots,
                      bool axisymmetric)
{
  const PartitionCellRules rules = BuildPartitionCellRules(
      fespace, segments, radius, tie_tolerance, slots, axisymmetric);
  return ApplyPartitionCellRules(rules, fespace, q, epsilon);
}

namespace
{

// Each local element's ball (ElementMap::Ball's, inlined here by the compiler: a copy whose
// bits must stay the routine's), the box of the centres (lo > hi: none), the largest radius
// and the largest of 1 and every |centre coordinate|: the build's own loop, RulesReachOf's.
void ElementBalls(const mfem::ParMesh &mesh, std::vector<std::array<double, 4>> &ball,
                  RulesReach &box, double &r_max, double &scale)
{
  const int dim = mesh.SpaceDimension();
  ball.assign(mesh.GetNE(), {});
  mfem::IsoparametricTransformation T;
  box.dim = dim;
  box.lo.fill(std::numeric_limits<double>::infinity()), box.hi.fill(-box.lo[0]);
  r_max = 0.0, scale = 1.0;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementTransformation(e, &T);
    ElementMap map(T);
    SubElement root = {};
    for (int v = 1; v <= map.Dimension(); v++)
    {
      root[v][v - 1] = 1.0;
    }
    map.Ball(root, ball[e].data(), ball[e][3]);
    r_max = std::max(r_max, ball[e][3]);
    for (int d = 0; d < dim; d++)
    {
      box.lo[d] = std::min(box.lo[d], ball[e][d]),
      box.hi[d] = std::max(box.hi[d], ball[e][d]);
      scale = std::max(scale, std::abs(ball[e][d]));
    }
  }
}

// The reach of the segments a ball of radius r can need (the partition's: radius + 2 r +
// the tie, with its margins at the coordinates' scale).
double CellRuleReach(double radius, double r, double tie_tolerance, double scale)
{
  return (radius + 2.0 * r + tie_tolerance) * (1.0 + kReachMargin) +
         kCoordinateMargin * scale;
}

// BuildPartitionCellRules, an element's rules taken from `held` (when not null) where
// KeepElementRules finds them this build's (ruling WR-R41 (2)).
// With a `sink`, each element's rules are moved to it in place of being kept (the rules
// returned hold no element; the work's counts are the build's): the same loop body, so an
// element's rules are the kept build's bit for bit.
using ElementSink = std::function<void(PartitionCellRules::Element &&)>;
PartitionCellRules BuildRulesFrom(const mfem::ParFiniteElementSpace &fespace,
                                  const std::vector<Segment> &segments, double radius,
                                  double tie_tolerance, const std::vector<int> &slots,
                                  bool axisymmetric, PartitionCellRules *held,
                                  const std::vector<Segment> &held_segments,
                                  const std::vector<int> &held_slots,
                                  std::array<double, 3> whole_scale,
                                  const ElementSink *sink)
{
  std::map<int, std::size_t> wanted;
  if (!(radius > 0.0) || !std::isfinite(radius))
  {
    throw std::invalid_argument("PartitionCellEnergies: a positive finite radius");
  }
  if (segments.size() > std::numeric_limits<std::uint32_t>::max())
  {
    throw std::invalid_argument(
        "PartitionCellEnergies: more segments than the rules index");
  }
  for (std::size_t k = 0; k < slots.size(); k++)
  {
    if (!wanted.emplace(slots[k], k).second)
    {
      throw std::invalid_argument("PartitionCellEnergies: a slot wanted twice");
    }
  }
  auto &mesh = *fespace.GetParMesh();
  VerifyAxisymmetric(mesh, axisymmetric);
  const int dim = mesh.SpaceDimension();
  // Each local element's ball (the routine's own: the whole element's), their box and the
  // coordinates' scale: the grid holds only the segments within reach of that box.
  std::vector<std::array<double, 4>> ball;
  RulesReach box;
  double r_max = 0.0, scale = 1.0;
  ElementBalls(mesh, ball, box, r_max, scale);
  mfem::IsoparametricTransformation T;  // the elements' loop below reads into it
  for (const auto &s : segments)
  {
    for (int d = 0; d < dim; d++)
    {
      scale =
          std::max({scale, std::abs(s.first[d]), std::abs(s.first[d] + s.direction[d])});
    }
  }
  // A list cut from a whole list (a process's share): the whole list's scale, so that the
  // reach is the whole list's to the bit (a maximum is exact); zeros: this list is whole.
  for (int d = 0; d < dim; d++)
  {
    scale = std::max(scale, whole_scale[d]);
  }
  const auto reach = [&](double r)
  { return CellRuleReach(radius, r, tie_tolerance, scale); };
  box.reach = reach(r_max);
  std::vector<std::size_t> taken;  // the segments within reach of the elements' box
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    bool out = false;
    for (int d = 0; d < dim; d++)
    {
      const double u = segments[k].first[d], v = u + segments[k].direction[d];
      out = out || !box.Meets(d, u, v);
    }
    if (!out)
    {
      taken.push_back(k);
    }
  }
  const SegmentBins bins(segments, taken, dim, 2.0 * radius);
  PartitionCellRules out;
  out.mesh = &mesh, out.slots = slots.size(), out.axisymmetric = axisymmetric;
  out.segments = segments.size(), out.radius = radius, out.tie_tolerance = tie_tolerance;
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  if (held != nullptr &&
      (held->mesh != &mesh || held->axisymmetric != axisymmetric ||
       bits(held->radius) != bits(radius) ||
       bits(held->tie_tolerance) != bits(tie_tolerance) ||
       held->segments != held_segments.size() || held->slots != held_slots.size()))
  {
    held = nullptr;  // nothing of it is this build's
  }
  const std::set<int> held_wanted(held_slots.begin(), held_slots.end());
  std::size_t next = 0;  // the first held element not before the current one
  PartitionWork &local = out.work;
  std::vector<ElementRules> rules;
  std::vector<int> owned_slots;
  const auto started = std::chrono::steady_clock::now();
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    std::vector<Segment> near;
    std::vector<std::uint32_t> index;
    std::set<int> owned;  // the wanted slots among them, increasing
    for (const std::size_t k : bins.Near(ball[e].data(), reach(ball[e][3])))
    {
      near.push_back(segments[k]);
      index.push_back(static_cast<std::uint32_t>(k));
      if (wanted.count(segments[k].slot) > 0)
      {
        owned.insert(segments[k].slot);
      }
    }
    // A vector-valued element's field (ND_p: degree p) has the degree of an H1_(p+1)
    // potential's gradient: its order + 1 integrates eps |E|^2 (degree 2p) exactly on an
    // affine element (ruling WM-R7 Q1); a scalar (H1) element's order is the potential's.
    const mfem::FiniteElement &fe = *fespace.GetFE(e);
    const int order =
        fe.GetOrder() + (fe.GetRangeType() == mfem::FiniteElement::VECTOR ? 1 : 0);
    if (owned.empty())
    {
      continue;
    }
    owned_slots.assign(owned.begin(), owned.end());
    local.elements++;
    local.slot_elements += static_cast<std::int64_t>(owned_slots.size());
    local.near_segments += static_cast<std::int64_t>(near.size());
    PartitionCellRules::Element stored{e, {}, order, std::move(index)};
    // A held element no later element reads is released at once (passed, its rules taken
    // by the element kept from it, or built again): the held rules never stand beside the
    // new ones.
    const auto release = [](PartitionCellRules::Element &passed)
    {
      std::vector<std::pair<std::size_t, ElementRules>>().swap(passed.slots);
      std::vector<std::uint32_t>().swap(passed.near);
    };
    while (held != nullptr && next < held->elements.size() &&
           held->elements[next].element < e)
    {
      release(held->elements[next]);
      next++;
    }
    if (held != nullptr && next < held->elements.size() &&
        held->elements[next].element == e &&
        KeepElementRules(held->elements[next], order, near, held_segments, held_slots,
                         held_wanted, wanted, stored.slots))
    {
      local.kept++;
    }
    else
    {
      mesh.GetElementTransformation(e, &T);
      const CellIndicator cell(std::move(near), radius, tie_tolerance, owned_slots[0], dim);
      const auto built = BuildSlotRules(
          T, cell, owned_slots, CallerRuleOrder(order, T, axisymmetric), rules, local);
      // Exactly the built rules (no rule copied again as the list grows, and no room for
      // the slots that met nothing: an element may own many more slots than it builds).
      stored.slots.reserve(
          static_cast<std::size_t>(std::count(built.begin(), built.end(), true)));
      for (std::size_t i = 0; i < owned_slots.size(); i++)
      {
        if (built[i])
        {
          stored.slots.emplace_back(wanted.at(owned_slots[i]), std::move(rules[i]));
        }
      }
    }
    if (held != nullptr && next < held->elements.size() &&
        held->elements[next].element == e)
    {
      release(held->elements[next]);
    }
    for (const auto &[k, slot_rules] : stored.slots)
    {
      local.rule_points +=
          slot_rules.level[0].GetNPoints() + slot_rules.level[1].GetNPoints();
    }
    if (sink != nullptr)
    {
      (*sink)(std::move(stored));  // the sink's to hold or drop: none kept here
      continue;
    }
    out.elements.push_back(std::move(stored));
  }
  local.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  return out;
}

}  // namespace

PartitionCellRules BuildPartitionCellRules(const mfem::ParFiniteElementSpace &fespace,
                                           const std::vector<Segment> &segments,
                                           double radius, double tie_tolerance,
                                           const std::vector<int> &slots, bool axisymmetric,
                                           std::array<double, 3> whole_scale)
{
  return BuildRulesFrom(fespace, segments, radius, tie_tolerance, slots, axisymmetric,
                        nullptr, {}, {}, whole_scale, nullptr);
}

PartitionCellRules RebuildPartitionCellRules(
    const mfem::ParFiniteElementSpace &fespace, const std::vector<Segment> &segments,
    double radius, double tie_tolerance, const std::vector<int> &slots,
    PartitionCellRules &&held, const std::vector<Segment> &held_segments,
    const std::vector<int> &held_slots, bool axisymmetric,
    std::array<double, 3> whole_scale)
{
  PartitionCellRules out =
      BuildRulesFrom(fespace, segments, radius, tie_tolerance, slots, axisymmetric, &held,
                     held_segments, held_slots, whole_scale, nullptr);
  held = PartitionCellRules{};
  return out;
}

std::array<double, 3> SegmentsScale(const std::vector<Segment> &segments)
{
  std::array<double, 3> scale{};
  for (const auto &s : segments)
  {
    for (int d = 0; d < 3; d++)
    {
      scale[d] =
          std::max({scale[d], std::abs(s.first[d]), std::abs(s.first[d] + s.direction[d])});
    }
  }
  return scale;
}

RulesReach RulesReachOf(const mfem::ParMesh &mesh, double radius, double tie_tolerance,
                        double scale)
{
  std::vector<std::array<double, 4>> ball;
  RulesReach box;
  double r_max = 0.0, balls_scale = 1.0;
  ElementBalls(mesh, ball, box, r_max, balls_scale);
  scale = std::max(scale, balls_scale);
  box.reach =
      CellRuleReach(radius, r_max, tie_tolerance, scale) + kCoordinateMargin * scale;
  return box;
}

namespace
{

// ONE ELEMENT'S ENERGIES ADDED TO THE SLOTS' SUMS (one body for the held rules' apply and
// the streamed form, never inlined: a sum's terms are the same machine's work in both): the
// element's transformation and permittivity, then per slot it holds (in its stored order)
// and level the rule's energy into sums[k] (`at` null: the slot's index k) or sums[at[k]].
[[gnu::noinline]] void
AddElementEnergies(const PartitionCellRules::Element &element, mfem::ParMesh &mesh,
                   bool axisymmetric, const CellIntegrand &q, const Permittivity &epsilon,
                   mfem::IsoparametricTransformation &T, mfem::DenseMatrix &eps,
                   mfem::Vector &x, std::array<CompensatedSum, 2> *sums,
                   const std::int64_t *at)
{
  if (element.slots.empty())
  {
    return;  // near a wanted slot, met by none
  }
  mesh.GetElementTransformation(element.element, &T);
  epsilon(mesh.GetAttribute(element.element), eps);
  for (const auto &[k, slot_rules] : element.slots)
  {
    std::array<CompensatedSum, 2> &to = sums[at ? static_cast<std::size_t>(at[k]) : k];
    for (int l = 0; l < 2; l++)
    {
      to[l].Add(ElementCellEnergy(T, slot_rules.level[l], eps, axisymmetric, x, q));
    }
  }
}

// AN ELEMENT'S RULES' BYTES (a streamed block's law): its record, its lists' capacities
// and its rules' points (a rule's weights are filled by GetWeights alone: never here).
std::size_t ElementRulesBytes(const PartitionCellRules::Element &element)
{
  std::size_t bytes =
      sizeof(element) + element.near.capacity() * sizeof(std::uint32_t) +
      element.slots.capacity() * sizeof(std::pair<std::size_t, ElementRules>);
  for (const auto &slot : element.slots)
  {
    for (const auto &rule : slot.second.level)
    {
      bytes += static_cast<std::size_t>(rule.Capacity()) * sizeof(mfem::IntegrationPoint);
    }
  }
  return bytes;
}

}  // namespace

std::vector<std::array<double, 2>>
ApplyPartitionCellRules(const PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                        const Permittivity &epsilon)
{
  auto &mesh = *fespace.GetParMesh();
  if (rules.mesh != &mesh)
  {
    throw std::invalid_argument("ApplyPartitionCellRules: a space on another mesh");
  }
  const int dim = mesh.SpaceDimension();
  std::vector<std::array<CompensatedSum, 2>> totals(rules.slots);
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix eps(dim);
  mfem::Vector x(dim);
  for (const auto &element : rules.elements)
  {
    AddElementEnergies(element, mesh, rules.axisymmetric, q, epsilon, T, eps, x,
                       totals.data(), nullptr);
  }
  std::vector<std::array<double, 2>> energies(rules.slots);
  for (std::size_t k = 0; k < rules.slots; k++)
  {
    energies[k] = {totals[k][0].Value(), totals[k][1].Value()};
  }
  Mpi::GlobalSum(static_cast<int>(2 * rules.slots), energies.data()->data(),
                 mesh.GetComm());
  return energies;
}

namespace
{

// StreamPartitionCellEnergies' body, its blocks closed at block_bytes of rules or at
// block_elements elements, whichever comes first; a named table of gradients' count read
// around each integrand's sums of each block.
StreamedCellEnergies StreamInBlocks(const mfem::ParFiniteElementSpace &fespace,
                                    std::span<const CellIntegrand> q,
                                    const Permittivity &epsilon,
                                    const std::vector<Segment> &segments, double radius,
                                    double tie_tolerance, const std::vector<int> &slots,
                                    bool axisymmetric, std::array<double, 3> whole_scale,
                                    std::size_t block_bytes, std::size_t block_elements,
                                    const ReferenceValueTable *gradients)
{
  auto &mesh = *fespace.GetParMesh();
  const int dim = mesh.SpaceDimension();
  StreamedCellEnergies out;
  out.slots = slots.size();
  out.energy_seconds.assign(q.size(), 0.0);
  out.past_cap.assign(gradients ? q.size() : 0, 0);
  // The sums of the slots this process's elements meet, in the order first met (a slot
  // never met keeps the apply's empty sum: 0).
  std::vector<std::int64_t> met_at(slots.size(), -1);
  std::vector<std::vector<std::array<CompensatedSum, 2>>> totals(q.size());
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix eps(dim);
  mfem::Vector x(dim);
  // The block: its elements in the build's order and their rules' bytes. Every integrand's
  // sums take the block's elements in turn, then the block is dropped.
  std::vector<PartitionCellRules::Element> block;
  std::size_t bytes = 0;
  const auto energies = [&]
  {
    for (std::size_t i = 0; i < q.size(); i++)
    {
      const auto started = std::chrono::steady_clock::now();
      const std::size_t past = gradients ? gradients->PastCap() : 0;
      for (const auto &element : block)
      {
        AddElementEnergies(element, mesh, axisymmetric, q[i], epsilon, T, eps, x,
                           totals[i].data(), met_at.data());
      }
      if (gradients)
      {
        out.past_cap[i] += gradients->PastCap() - past;
      }
      out.energy_seconds[i] +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    }
    out.blocks += block.empty() ? 0 : 1;
    out.block_bytes = std::max(out.block_bytes, bytes);
    block.clear();
    bytes = 0;
  };
  const ElementSink sink = [&](PartitionCellRules::Element &&element)
  {
    for (const auto &slot : element.slots)
    {
      if (met_at[slot.first] < 0)
      {
        met_at[slot.first] = static_cast<std::int64_t>(out.met.size());
        out.met.push_back(slot.first);
        for (auto &sums : totals)
        {
          sums.emplace_back();
        }
      }
    }
    const std::size_t own = ElementRulesBytes(element);
    out.element_bytes = std::max(out.element_bytes, own);
    bytes += own;
    block.push_back(std::move(element));
    if (bytes >= block_bytes || block.size() >= block_elements)
    {
      energies();
    }
  };
  out.work = BuildRulesFrom(fespace, segments, radius, tie_tolerance, slots, axisymmetric,
                            nullptr, {}, {}, whole_scale, &sink)
                 .work;
  for (const double s : out.energy_seconds)
  {
    out.work.seconds -= s;  // the build's own (the energies of the blocks closed in it)
  }
  energies();  // the last block
  out.local.resize(q.size());
  for (std::size_t i = 0; i < q.size(); i++)
  {
    out.local[i].reserve(totals[i].size());
    for (const auto &sums : totals[i])
    {
      out.local[i].push_back({sums[0].Value(), sums[1].Value()});
    }
    std::vector<std::array<CompensatedSum, 2>>().swap(totals[i]);
  }
  return out;
}

}  // namespace

StreamedCellEnergies StreamPartitionCellEnergies(
    const mfem::ParFiniteElementSpace &fespace, std::span<const CellIntegrand> q,
    const Permittivity &epsilon, const std::vector<Segment> &segments, double radius,
    double tie_tolerance, const std::vector<int> &slots, bool axisymmetric,
    std::array<double, 3> whole_scale, const ReferenceValueTable *gradients)
{
  return StreamInBlocks(fespace, q, epsilon, segments, radius, tie_tolerance, slots,
                        axisymmetric, whole_scale, kCellRulesBlockBytes,
                        std::numeric_limits<std::size_t>::max(), gradients);
}

std::vector<std::array<double, 2>> StreamedCellEnergies::Energies(std::size_t i,
                                                                  MPI_Comm comm) const
{
  std::vector<std::array<double, 2>> energies(slots);
  for (std::size_t j = 0; j < met.size(); j++)
  {
    energies[met[j]] = local.at(i)[j];
  }
  Mpi::GlobalSum(static_cast<int>(2 * slots), energies.data()->data(), comm);
  return energies;
}

namespace internal
{

StreamedCellEnergies StreamPartitionCellEnergiesInBlocks(
    const mfem::ParFiniteElementSpace &fespace, std::span<const CellIntegrand> q,
    const Permittivity &epsilon, const std::vector<Segment> &segments, double radius,
    double tie_tolerance, const std::vector<int> &slots, bool axisymmetric,
    std::array<double, 3> whole_scale, std::size_t block_bytes, std::size_t block_elements,
    const ReferenceValueTable *gradients)
{
  return StreamInBlocks(fespace, q, epsilon, segments, radius, tie_tolerance, slots,
                        axisymmetric, whole_scale, block_bytes, block_elements, gradients);
}

void ElementBallsTwoWays(const mfem::ParMesh &mesh,
                         std::vector<std::array<double, 4>> &built,
                         std::vector<std::array<double, 4>> &routine)
{
  // ElementBalls called as the build calls it; the routine through a volatile pointer: its
  // out-of-line body, never a copy inlined into this function.
  void (ElementMap::*volatile ball)(const SubElement &, double *, double &) =
      &ElementMap::Ball;
  RulesReach box;
  double r_max = 0.0, scale = 1.0;
  ElementBalls(mesh, built, box, r_max, scale);
  routine.assign(mesh.GetNE(), {});
  mfem::IsoparametricTransformation T;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementTransformation(e, &T);
    ElementMap map(T);
    SubElement root = {};
    for (int v = 1; v <= map.Dimension(); v++)
    {
      root[v][v - 1] = 1.0;
    }
    (map.*ball)(root, routine[e].data(), routine[e][3]);
  }
}

[[gnu::flatten]] int ClassifyInlined(const CellIndicator &cell, const double *c, double r)
{
  return cell.Classify(c, r);
}

}  // namespace internal

}  // namespace palace::cutcell
