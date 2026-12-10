// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "cutcellrule.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>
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
  double best = std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    best = std::min(best, Distance(x, k));
  }
  if (!(best <= radius))
  {
    return false;
  }
  int foot = std::numeric_limits<int>::max();
  for (std::size_t k = 0; k < segments.size(); k++)
  {
    if (Distance(x, k) <= best + tie_tolerance)
    {
      foot = std::min(foot, segments[k].slot);
    }
  }
  return foot == slot;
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
void AddRule(const SubElement &s, const mfem::IntegrationRule &ir, double scale,
             ElementMap &map, const CellIndicator *cell, mfem::IntegrationRule &rule)
{
  const int dim = map.Dimension();
  for (int i = 0; i < ir.GetNPoints(); i++)
  {
    const auto &ip = ir.IntPoint(i);
    const double lambda[3] = {ip.x, ip.y, ip.z};
    Point xi = s[0];
    for (int v = 1; v <= dim; v++)
    {
      for (int d = 0; d < dim; d++)
      {
        xi[d] += lambda[v - 1] * (s[v][d] - s[0][d]);
      }
    }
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

// A point of a reference element as a key: the element's geometry, order and number of
// dofs, and the bits of the point's three coordinates.
using PointKey = std::array<std::uint64_t, 6>;

struct PointKeyHash
{
  std::size_t operator()(const PointKey &key) const noexcept
  {
    std::uint64_t h = 0x9e3779b97f4a7c15ull;
    for (const auto word : key)
    {
      h ^= word + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    }
    return static_cast<std::size_t>(h);
  }
};

// What an element's basis gives at a reference point, remembered by the point: its reference
// gradients (FiniteElement::CalcDShape) and, when asked, its shape functions (CalcShape).
// The points of the cell rules repeat from element to element (the rule of a whole element;
// the dyadic images of it on the sub-elements).
class ReferenceValues
{
public:
  struct Values
  {
    mfem::Vector shape;
    mfem::DenseMatrix dshape;
  };

private:
  std::unordered_map<PointKey, Values, PointKeyHash> table;
  Values scratch;
  bool with_shape;
  // A bound on the table (about 0.1 GB at 35 dofs in 3D); beyond it nothing is remembered.
  static constexpr std::size_t max_entries = 120000;

  void Fill(const mfem::FiniteElement &fe, const mfem::IntegrationPoint &ip, Values &values)
  {
    values.dshape.SetSize(fe.GetDof(), fe.GetDim());
    fe.CalcDShape(ip, values.dshape);
    if (with_shape)
    {
      values.shape.SetSize(fe.GetDof());
      fe.CalcShape(ip, values.shape);
    }
  }

public:
  explicit ReferenceValues(bool with_shape) : with_shape(with_shape) {}

  const Values &Get(const mfem::FiniteElement &fe, const mfem::IntegrationPoint &ip)
  {
    PointKey key{static_cast<std::uint64_t>(fe.GetGeomType()),
                 static_cast<std::uint64_t>(fe.GetOrder()),
                 static_cast<std::uint64_t>(fe.GetDof()), 0, 0, 0};
    std::memcpy(&key[3], &ip.x, sizeof(double));
    std::memcpy(&key[4], &ip.y, sizeof(double));
    std::memcpy(&key[5], &ip.z, sizeof(double));
    if (auto it = table.find(key); it != table.end())
    {
      return it->second;
    }
    if (table.size() >= max_entries)
    {
      Fill(fe, ip, scratch);
      return scratch;
    }
    Values &values = table[key];
    Fill(fe, ip, values);
    return values;
  }
};

}  // namespace

namespace
{

// An element against the cell by its ball: -1 when the ball does not meet the cell's
// neighbourhood or lies wholly outside the cell (BuildElementRules then gives no point), 1
// when it lies wholly inside (the element's own rule), 0 when undecided (the element is cut:
// sub-elements down to level 3). The elements that are not -1 are the candidates.
int ClassifyElement(mfem::ElementTransformation &T, const CellIndicator &cell)
{
  ElementMap map(T);
  const int dim = map.Dimension();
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
    return -1;
  }
  const int inside = near.Classify(c, r);
  return (inside > 0) ? 1 : (inside < 0) ? -1 : 0;
}

// The element of a mesh's transformations for a geometry: the nodal space's element or,
// without nodes, the mesh's own linear element (Mesh::GetElementTransformation's choice).
const mfem::FiniteElement *GeometryElement(const mfem::Mesh &mesh,
                                           mfem::Geometry::Type geom)
{
  if (const auto *nodes = mesh.GetNodes())
  {
    return nodes->FESpace()->FEColl()->FiniteElementForGeometry(geom);
  }
  return mfem::Mesh::GetTransformationFEforElementType(
      (geom == mfem::Geometry::TETRAHEDRON) ? mfem::Element::TETRAHEDRON
                                            : mfem::Element::TRIANGLE);
}

// One element's work for the cell matrix: the cut rules, then at the two levels
// K = sum over the rule's points of w |J| (grad N) eps (grad N)^T, the fields' block
// V^T K V (n x n) and the element's volume and first moments. The same routine serves an
// element on its own process and an element handed to another one: its results are a
// function of the element's transformation (its element and point matrix), the field
// element, the fields' values, the permittivity and the cell only.
class CellElementKernel
{
private:
  ReferenceValues field_values{false}, geometry_values{true};
  ElementRules rules;
  mfem::DenseMatrix dshape, scaled, K, KV, jacobian, inverse_jacobian;
  mfem::Vector x;

public:
  std::array<mfem::DenseMatrix, 2> contribution;
  std::array<mfem::Vector, 2> element;

  // The cut rules of the element; false when the element does not meet the cell.
  bool Rules(const mfem::FiniteElement &fe, mfem::ElementTransformation &T,
             const CellIndicator &cell, bool axisymmetric)
  {
    return BuildElementRules(T, cell, CallerRuleOrder(fe.GetOrder(), T, axisymmetric),
                             rules);
  }

  // The contributions of the element whose rules were built last (values: ndof x n).
  void Contributions(const mfem::FiniteElement &fe, mfem::IsoparametricTransformation &T,
                     const mfem::DenseMatrix &values, const mfem::DenseMatrix &eps,
                     bool axisymmetric)
  {
    const int ndof = fe.GetDof(), n = values.Width(), dim = eps.Height();
    dshape.SetSize(ndof, dim);
    scaled.SetSize(ndof, dim);
    for (int l = 0; l < 2; l++)
    {
      K.SetSize(ndof);
      K = 0.0;
      element[l].SetSize(dim + 1);
      element[l] = 0.0;
      for (int i = 0; i < rules.level[l].GetNPoints(); i++)
      {
        const auto &ip = rules.level[l].IntPoint(i);
        T.SetIntPoint(&ip);
        // The element transformation's own steps at this point (IsoparametricTransformation's
        // EvalJacobian, EvalInverseJ, Transform and EvalWeight), with its element's shape
        // functions and reference gradients remembered by the point.
        const auto &geometry = geometry_values.Get(*T.GetFE(), ip);
        const mfem::DenseMatrix &point_mat = T.GetPointMat();
        jacobian.SetSize(point_mat.Height(), geometry.dshape.Width());
        mfem::Mult(point_mat, geometry.dshape, jacobian);
        inverse_jacobian.SetSize(jacobian.Width(), jacobian.Height());
        mfem::CalcInverse(jacobian, inverse_jacobian);
        // CalcPhysDShape's two steps, the first one remembered by the point.
        mfem::Mult(field_values.Get(fe, ip).dshape, inverse_jacobian, dshape);
        x.SetSize(point_mat.Height());
        point_mat.Mult(geometry.shape, x);
        double w = ip.weight * jacobian.Weight();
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
};

// THE SPREADING OF THE CELL MATRIX (prototype of lane build-speed3; DESIGN-CELL.md amendments 2 and 3). The cell's
// elements sit on few processes; the others wait. Elements are handed to waiting processes; the owner adds every
// element's entries into its compensated totals in ITS OWN ORDER: the same addends in the same order as before.
constexpr int kSpreadChunk = 64;         // elements a chunk (one message of results)
constexpr long long kSpreadMinimum = 64; // a process with fewer candidates hands nothing out
constexpr long long kSpreadCutWeight = 10;
constexpr int kSpreadTagJob = 7341, kSpreadTagResult = 7342;

// The plan, the same on every process: integer arithmetic on the gathered counts and weights.
struct SpreadPlan
{
  bool giver = false;      // this process hands every candidate out and keeps none
  int serves = -1;         // the giver this process serves, or -1 (a taker serves ONE giver)
  std::vector<int> takers; // a giver's takers, in the order of its chunks
  long long total = 0, weight = 0, largest = 0, largest_after = 0;
  int holders = 0, givers = 0, taking = 0;
};

SpreadPlan MakeSpreadPlan(MPI_Comm comm, long long count, long long weight)
{
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  long long mine[2] = {count, weight};
  std::vector<long long> all(2 * size, 0);
  MPI_Allgather(mine, 2, MPI_LONG_LONG, all.data(), 2, MPI_LONG_LONG, comm);
  SpreadPlan plan;
  for (int r = 0; r < size; r++)
  {
    plan.total += all[2 * r];
    plan.weight += all[2 * r + 1];
    plan.largest = std::max(plan.largest, all[2 * r + 1]);
    plan.holders += (all[2 * r] > 0) ? 1 : 0;
  }
  plan.largest_after = plan.largest;
  // The prototype's switches, read on the root and sent to all (environment): PALACE_CELL_SPREAD=0 the pass as it
  // was; PALACE_CELL_SPREAD_FACTOR the givers' threshold over the mean weight (default 1.5).
  double settings[2] = {1.0, 1.5};
  if (rank == 0)
  {
    const char *on = std::getenv("PALACE_CELL_SPREAD"), *factor = std::getenv("PALACE_CELL_SPREAD_FACTOR");
    settings[0] = on ? std::atof(on) : settings[0];
    settings[1] = factor ? std::atof(factor) : settings[1];
  }
  MPI_Bcast(settings, 2, MPI_DOUBLE, 0, comm);
  if (size < 2 || settings[0] == 0.0 || !(settings[1] > 0.0) || plan.weight == 0)
  {
    return plan;
  }
  // GIVERS hold more than the factor times the mean weight; TAKERS less than the mean; the others keep their own.
  const long long mean = (plan.weight + size - 1) / size;
  const auto threshold = static_cast<long long>(std::ceil(settings[1] * static_cast<double>(mean)));
  std::vector<int> givers, takers;
  long long given = 0;
  for (int r = 0; r < size; r++)
  {
    if (all[2 * r] >= kSpreadMinimum && all[2 * r + 1] > threshold)
    {
      givers.push_back(r);
      given += all[2 * r + 1];
    }
    else if (all[2 * r + 1] < mean)
    {
      takers.push_back(r);
    }
  }
  if (givers.empty() || takers.empty())
  {
    return plan;
  }
  // The takers are divided among the givers in proportion to the givers' weights.
  std::vector<long long> after(size);
  for (int r = 0; r < size; r++)
  {
    after[r] = all[2 * r + 1];
  }
  long long cumulative = 0;
  std::size_t begin = 0;
  for (const int g : givers)
  {
    cumulative += all[2 * g + 1];
    const auto end = static_cast<std::size_t>(static_cast<long long>(takers.size()) * cumulative / given);
    if (end == begin)
    {
      continue;  // no taker for this one: it keeps its own
    }
    plan.givers++;
    plan.taking += static_cast<int>(end - begin);
    for (std::size_t k = begin; k < end; k++)
    {
      after[takers[k]] += all[2 * g + 1] / static_cast<long long>(end - begin);
      plan.serves = (takers[k] == rank) ? g : plan.serves;
    }
    after[g] = 0;
    if (g == rank)
    {
      plan.giver = true;
      plan.takers.assign(takers.begin() + begin, takers.begin() + end);
    }
    begin = end;
  }
  plan.largest_after = *std::max_element(after.begin(), after.end());
  return plan;
}

}  // namespace

CellMatrix AssembleCellMatrix(mfem::ParFiniteElementSpace &fespace,
                              const std::vector<const mfem::Vector *> &fields,
                              const Permittivity &epsilon, const CellIndicator &cell,
                              bool axisymmetric)
{
  auto &mesh = *fespace.GetParMesh();
  VerifyAxisymmetric(mesh, axisymmetric);
  const int n = static_cast<int>(fields.size()), dim = mesh.SpaceDimension();
  const MPI_Comm comm = mesh.GetComm();
  CellMatrix result;
  for (int l = 0; l < 2; l++)
  {
    result.matrix[l].SetSize(n);
    result.matrix[l] = 0.0;
    result.moments[l].assign(dim + 1, 0.0);
  }
  // Each element's contribution is summed whole into compensated totals (CompensatedSum), in
  // the order of the process's elements. THE UPPER TRIANGLE (i <= j) is summed; the lower one
  // is its mirror (the stored table reads j >= i).
  std::array<std::vector<CompensatedSum>, 2> matrix, moments;
  for (int l = 0; l < 2; l++)
  {
    matrix[l].resize(n * n);
    moments[l].resize(dim + 1);
  }
  const auto start = std::chrono::steady_clock::now();
  // The candidates: this process's elements that the cell may meet, and their weight for the
  // plan (a cut element costs about ten whole ones: its sub-elements' points).
  mfem::IsoparametricTransformation T;
  std::vector<int> candidates;
  long long weight = 0;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementTransformation(e, &T);
    const int inside = ClassifyElement(T, cell);
    if (inside >= 0)
    {
      candidates.push_back(e);
      weight += (inside > 0) ? 1 : kSpreadCutWeight;
    }
  }
  const SpreadPlan plan =
      MakeSpreadPlan(comm, static_cast<long long>(candidates.size()), weight);
  const std::chrono::duration<double> scan = std::chrono::steady_clock::now() - start;

  CellElementKernel kernel;
  mfem::Array<int> vdofs;
  mfem::DenseMatrix values, eps(dim);
  mfem::Vector column;
  const int triangle = n * (n + 1) / 2, record = 2 * (triangle + dim + 1);
  // An element's entries into the totals, from the kernel's last results.
  auto AddKernel = [&]()
  {
    for (int l = 0; l < 2; l++)
    {
      const double *c = kernel.contribution[l].GetData();
      for (int j = 0; j < n; j++)
      {
        for (int i = 0; i <= j; i++)
        {
          matrix[l][i + j * n].Add(0.5 * c[i + j * n]);
        }
      }
      for (int d = 0; d <= dim; d++)
      {
        moments[l][d].Add(kernel.element[l](d));
      }
    }
  };
  // An element of this process, computed in place.
  auto Own = [&](int e)
  {
    const mfem::FiniteElement &fe = *fespace.GetFE(e);
    mesh.GetElementTransformation(e, &T);
    if (!kernel.Rules(fe, T, cell, axisymmetric))
    {
      return;
    }
    // The fields' values on the element's dofs (ndof x n).
    fespace.GetElementVDofs(e, vdofs);
    const int ndof = fe.GetDof();
    values.SetSize(ndof, n);
    for (int i = 0; i < n; i++)
    {
      fields[i]->GetSubVector(vdofs, column);
      values.SetCol(i, column);
    }
    epsilon(mesh.GetAttribute(e), eps);
    kernel.Contributions(fe, T, values, eps, axisymmetric);
    AddKernel();
  };
  if (plan.giver)
  {
    // THE GIVER: one message a taker (for each of its elements: the geometry type, the two
    // dof counts, the transformation's point matrix, the permittivity, the fields' values).
    const int takers = static_cast<int>(plan.takers.size());
    const std::size_t count = candidates.size();
    const std::size_t chunks = (count + kSpreadChunk - 1) / kSpreadChunk;
    std::vector<double> job;
    for (int h = 0; h < takers; h++)
    {
      job.assign(1, 0.0);
      std::size_t elements = 0;
      for (std::size_t q = h; q < chunks; q += takers)
      {
        const std::size_t last = std::min(count, (q + 1) * kSpreadChunk);
        for (std::size_t k = q * kSpreadChunk; k < last; k++, elements++)
        {
          const int e = candidates[k];
          const int ndof = fespace.GetFE(e)->GetDof();
          mesh.GetElementTransformation(e, &T);
          const mfem::DenseMatrix &point_mat = T.GetPointMat();
          fespace.GetElementVDofs(e, vdofs);
          epsilon(mesh.GetAttribute(e), eps);
          job.push_back(static_cast<double>(mesh.GetElementGeometry(e)));
          job.push_back(static_cast<double>(point_mat.Width()));
          job.push_back(static_cast<double>(ndof));
          job.insert(job.end(), point_mat.GetData(),
                     point_mat.GetData() + point_mat.Height() * point_mat.Width());
          job.insert(job.end(), eps.GetData(), eps.GetData() + dim * dim);
          for (int i = 0; i < n; i++)
          {
            fields[i]->GetSubVector(vdofs, column);
            job.insert(job.end(), column.GetData(), column.GetData() + ndof);
          }
        }
      }
      job[0] = static_cast<double>(elements);
      MFEM_VERIFY(job.size() < static_cast<std::size_t>(std::numeric_limits<int>::max()),
                  "The cell matrix's spreading: a taker's message is too large!");
      MPI_Send(job.data(), static_cast<int>(job.size()), MPI_DOUBLE, plan.takers[h],
               kSpreadTagJob, comm);
    }
    // THE WALK OF THE LIST IN ITS ORDER: chunk q comes from taker q mod takers; every
    // element's entries enter the totals at the element's own position.
    std::vector<double> results(static_cast<std::size_t>(kSpreadChunk) * (1 + record));
    for (std::size_t q = 0; q < chunks; q++)
    {
      const std::size_t in_chunk = std::min(count, (q + 1) * kSpreadChunk) - q * kSpreadChunk;
      MPI_Recv(results.data(), static_cast<int>(in_chunk * (1 + record)), MPI_DOUBLE,
               plan.takers[q % takers], kSpreadTagResult, comm, MPI_STATUS_IGNORE);
      const double *r = results.data() + in_chunk;
      for (std::size_t k = 0; k < in_chunk; k++)
      {
        if (results[k] == 0.0)
        {
          continue;  // the element did not meet the cell
        }
        for (int l = 0; l < 2; l++)
        {
          for (int j = 0; j < n; j++)
          {
            for (int i = 0; i <= j; i++)
            {
              matrix[l][i + j * n].Add(0.5 * *r++);
            }
          }
          for (int d = 0; d <= dim; d++)
          {
            moments[l][d].Add(*r++);
          }
        }
      }
    }
  }
  else
  {
    if (plan.serves >= 0)
    {
      // THE TAKER SERVES FIRST: its giver's elements by the same kernel, a chunk a message
      // (the flags of the chunk's elements, then for each one that met the cell the two
      // upper triangles and the moments).
      MPI_Status status;
      MPI_Probe(plan.serves, kSpreadTagJob, comm, &status);
      int length = 0;
      MPI_Get_count(&status, MPI_DOUBLE, &length);
      std::vector<double> job(length), results;
      MPI_Recv(job.data(), length, MPI_DOUBLE, plan.serves, kSpreadTagJob, comm,
               MPI_STATUS_IGNORE);
      const auto elements = static_cast<std::size_t>(job[0]);
      mfem::IsoparametricTransformation Th;
      Th.Attribute = 1;
      Th.ElementNo = -1;
      Th.ElementType = mfem::ElementTransformation::ELEMENT;
      Th.mesh = &mesh;
      const double *p = job.data() + 1;
      for (std::size_t first = 0; first < elements; first += kSpreadChunk)
      {
        const std::size_t in_chunk = std::min<std::size_t>(kSpreadChunk, elements - first);
        results.assign(in_chunk, 0.0);
        for (std::size_t k = 0; k < in_chunk; k++)
        {
          const auto geom = static_cast<mfem::Geometry::Type>(static_cast<int>(p[0]));
          const int ngeom = static_cast<int>(p[1]), ndof = static_cast<int>(p[2]);
          p += 3;
          const mfem::FiniteElement *geometry_fe = GeometryElement(mesh, geom);
          const mfem::FiniteElement *fe = fespace.FEColl()->FiniteElementForGeometry(geom);
          MFEM_VERIFY(geometry_fe && fe && geometry_fe->GetDof() == ngeom &&
                          fe->GetDof() == ndof,
                      "The cell matrix's spreading: a handed element is not of this space!");
          Th.SetFE(geometry_fe);
          Th.GetPointMat().SetSize(dim, ngeom);
          std::copy(p, p + dim * ngeom, Th.GetPointMat().GetData());
          Th.Reset();
          p += dim * ngeom;
          std::copy(p, p + dim * dim, eps.GetData());
          p += dim * dim;
          values.SetSize(ndof, n);
          std::copy(p, p + static_cast<std::size_t>(ndof) * n, values.GetData());
          p += static_cast<std::size_t>(ndof) * n;
          if (!kernel.Rules(*fe, Th, cell, axisymmetric))
          {
            continue;
          }
          kernel.Contributions(*fe, Th, values, eps, axisymmetric);
          results[k] = 1.0;
          for (int l = 0; l < 2; l++)
          {
            const double *c = kernel.contribution[l].GetData();
            for (int j = 0; j < n; j++)
            {
              results.insert(results.end(), c + j * n, c + j * n + j + 1);
            }
            results.insert(results.end(), kernel.element[l].GetData(),
                           kernel.element[l].GetData() + dim + 1);
          }
        }
        MPI_Send(results.data(), static_cast<int>(results.size()), MPI_DOUBLE, plan.serves,
                 kSpreadTagResult, comm);
      }
    }
    // This process's own candidates, in place, in their order.
    for (const int e : candidates)
    {
      Own(e);
    }
  }
  for (int l = 0; l < 2; l++)
  {
    for (int k = 0; k < n * n; k++)
    {
      result.matrix[l].GetData()[k] = matrix[l][k].Value();
    }
    for (int d = 0; d <= dim; d++)
    {
      result.moments[l][d] = moments[l][d].Value();
    }
    Mpi::GlobalSum(n * n, result.matrix[l].GetData(), mesh.GetComm());
    Mpi::GlobalSum(dim + 1, result.moments[l].data(), mesh.GetComm());
    for (int j = 0; j < n; j++)
    {
      for (int i = j + 1; i < n; i++)
      {
        result.matrix[l](i, j) = result.matrix[l](j, i);
      }
    }
  }
  const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
  Mpi::Print(comm,
             " Cut-cell matrix of slot {:d}: {:d} candidate elements on {:d} of {:d} processes, "
             "weight {:d}, the largest {:d}; spread: {:d} giver(s), {:d} taker(s), the largest "
             "weight after {:d}; scan {:.2f} s, pass {:.2f} s\n",
             cell.Slot(), plan.total, plan.holders, Mpi::Size(comm), plan.weight, plan.largest,
             plan.givers, plan.taking, plan.largest_after, scan.count(), elapsed.count());
  return result;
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
  mfem::Vector grad(dim), flux(dim), x(dim);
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
        double element = 0.0;
        for (int i = 0; i < rules.level[l].GetNPoints(); i++)
        {
          const auto &ip = rules.level[l].IntPoint(i);
          T.SetIntPoint(&ip);
          phi.GetGradient(T, grad);
          eps.Mult(grad, flux);
          if (axisymmetric)
          {
            T.Transform(ip, x);
            element += 0.5 * ip.weight * T.Weight() * RevolutionMeasure(x) * (grad * flux);
          }
          else
          {
            element += 0.5 * ip.weight * T.Weight() * (grad * flux);
          }
        }
        totals[k][l].Add(element);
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

}  // namespace palace::cutcell
