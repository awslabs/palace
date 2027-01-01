// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SURFACE_RESPONSE_LOCATOR_HPP
#define PALACE_MODELS_SURFACE_RESPONSE_LOCATOR_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "utils/communication.hpp"

// The device-mesh point location of the surface-response correction: ElementPointLocator (a
// rank-local box tree; the barycentric test on linear simplices; exact segment
// intersections), DistributedPointLocator (routing boxes; a point is owned by the lowest
// rank, then its lowest element; a rank-local gslib fallback) and the Maxwell line
// coverage. Identification v2's application of stored responses (package P7) locates its
// walls with them. The class bodies stay in the classes, as the operator's unit compiled
// them before the move: the compiler contracts a * b + c, so a change of inlining could
// move a located point by an ulp.

namespace palace
{

struct MaxwellLineUncovered;

struct ElementBox
{
  std::array<double, 3> min;
  std::array<double, 3> max;

  ElementBox()
  {
    min.fill(mfem::infinity());
    max.fill(-mfem::infinity());
  }

  void Add(const ElementBox &box)
  {
    for (int d = 0; d < 3; d++)
    {
      min[d] = std::min(min[d], box.min[d]);
      max[d] = std::max(max[d], box.max[d]);
    }
  }

  bool Contains(const std::array<double, 3> &point, int dimension, double tolerance) const
  {
    for (int d = 0; d < dimension; d++)
    {
      if (point[d] < min[d] - tolerance || point[d] > max[d] + tolerance)
      {
        return false;
      }
    }
    return true;
  }

  bool Contains(const ElementBox &other, int dimension) const
  {
    double scale = 1.0;
    for (int d = 0; d < dimension; d++)
    {
      scale = std::max({scale, std::abs(min[d]), std::abs(max[d]), std::abs(other.min[d]),
                        std::abs(other.max[d])});
    }
    const double tolerance = 1.0e-12 * scale;
    for (int d = 0; d < dimension; d++)
    {
      if (other.min[d] < min[d] - tolerance || other.max[d] > max[d] + tolerance)
      {
        return false;
      }
    }
    return true;
  }

  bool InteriorOverlaps(const ElementBox &other, int dimension) const
  {
    double scale = 1.0;
    for (int d = 0; d < dimension; d++)
    {
      scale = std::max({scale, std::abs(min[d]), std::abs(max[d]), std::abs(other.min[d]),
                        std::abs(other.max[d])});
    }
    const double tolerance = 1.0e-12 * scale;
    for (int d = 0; d < dimension; d++)
    {
      if (std::min(max[d], other.max[d]) - std::max(min[d], other.min[d]) <= tolerance)
      {
        return false;
      }
    }
    return true;
  }

  bool IntersectsSegment(const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                         int dimension, double tolerance) const
  {
    double begin = 0.0, end = 1.0;
    return SegmentParameterRange(p0, p1, dimension, tolerance, begin, end);
  }

  // The parameter range [begin, end] of the segment p0-p1 inside the box expanded by
  // `tolerance` (false when the segment misses it): the slab clip of IntersectsSegment.
  bool SegmentParameterRange(const std::array<double, 3> &p0,
                             const std::array<double, 3> &p1, int dimension,
                             double tolerance, double &begin, double &end) const
  {
    begin = 0.0;
    end = 1.0;
    for (int d = 0; d < dimension; d++)
    {
      const double delta = p1[d] - p0[d];
      if (delta == 0.0)
      {
        if (p0[d] < min[d] - tolerance || p0[d] > max[d] + tolerance)
        {
          return false;
        }
        continue;
      }
      double first = (min[d] - tolerance - p0[d]) / delta;
      double second = (max[d] + tolerance - p0[d]) / delta;
      if (first > second)
      {
        std::swap(first, second);
      }
      begin = std::max(begin, first);
      end = std::min(end, second);
      if (end < begin)
      {
        return false;
      }
    }
    return true;
  }
};

// Decision 2156: the nearest point of the segment a-b / of the triangle a-b-c to p (the
// Voronoi-region form of Ericson, Real-Time Collision Detection 5.1.2 / 5.1.5).
inline std::array<double, 3> ClosestPointOnSegment(const std::array<double, 3> &p,
                                                   const std::array<double, 3> &a,
                                                   const std::array<double, 3> &b)
{
  double ab2 = 0.0, t = 0.0;
  for (int d = 0; d < 3; d++)
  {
    ab2 += (b[d] - a[d]) * (b[d] - a[d]);
    t += (p[d] - a[d]) * (b[d] - a[d]);
  }
  t = ab2 > 0.0 ? std::clamp(t / ab2, 0.0, 1.0) : 0.0;
  return {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])};
}

inline std::array<double, 3> ClosestPointOnTriangle(const std::array<double, 3> &p,
                                                    const std::array<double, 3> &a,
                                                    const std::array<double, 3> &b,
                                                    const std::array<double, 3> &c)
{
  auto Sub = [](const std::array<double, 3> &x, const std::array<double, 3> &y)
  { return std::array<double, 3>{x[0] - y[0], x[1] - y[1], x[2] - y[2]}; };
  auto Dot = [](const std::array<double, 3> &x, const std::array<double, 3> &y)
  { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
  auto Along = [](const std::array<double, 3> &x, const std::array<double, 3> &e, double s)
  { return std::array<double, 3>{x[0] + s * e[0], x[1] + s * e[1], x[2] + s * e[2]}; };
  const auto ab = Sub(b, a), ac = Sub(c, a), ap = Sub(p, a);
  const double d1 = Dot(ab, ap), d2 = Dot(ac, ap);
  if (d1 <= 0.0 && d2 <= 0.0)
  {
    return a;
  }
  const auto bp = Sub(p, b);
  const double d3 = Dot(ab, bp), d4 = Dot(ac, bp);
  if (d3 >= 0.0 && d4 <= d3)
  {
    return b;
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
  {
    return Along(a, ab, d1 / (d1 - d3));
  }
  const auto cp = Sub(p, c);
  const double d5 = Dot(ab, cp), d6 = Dot(ac, cp);
  if (d6 >= 0.0 && d5 <= d6)
  {
    return c;
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
  {
    return Along(a, ac, d2 / (d2 - d6));
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0)
  {
    return Along(b, Sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6)));
  }
  const double denominator = 1.0 / (va + vb + vc);
  const auto on_ab = Along(a, ab, vb * denominator);
  return Along(on_ab, ac, vc * denominator);
}

// Lightweight local point locator for response-contour evaluation. Unlike
// FindPointsGSLIB, this stores no replicated global volume-search structure.
class ElementPointLocator
{
private:
  static constexpr std::size_t leaf_size = 8;

  struct Node
  {
    ElementBox box;
    std::size_t begin = 0;
    std::size_t end = 0;
    int left = -1;
    int right = -1;

    bool IsLeaf() const { return left < 0; }
  };

  mfem::ParMesh &mesh;
  int dimension;
  bool linear_mesh;
  // THE IMAGE DECIDES (the identification v2 route's option, ruling WR-R81): set, an
  // unconverged map's point is contained when AcceptedByImage holds, and counted here; null
  // (the old route's): the flag alone decides.
  std::int64_t *image_decides = nullptr;
  std::vector<ElementBox> element_boxes;
  std::vector<int> indices;
  std::vector<Node> nodes;

  ElementBox GetElementBox(int element)
  {
    ElementBox box;
    mfem::DenseMatrix points;
    if (mesh.GetNodes())
    {
      auto &transformation = *mesh.GetElementTransformation(element);
      const int order = std::max(1, transformation.Order());
      const auto *refined =
          mfem::GlobGeometryRefiner.Refine(transformation.GetGeometryType(), order);
      transformation.Transform(refined->RefPts, points);
    }
    else
    {
      const auto &mesh_element = *mesh.GetElement(element);
      const int *vertices = mesh_element.GetVertices();
      points.SetSize(dimension, mesh_element.GetNVertices());
      for (int j = 0; j < points.Width(); j++)
      {
        const double *coordinate = mesh.GetVertex(vertices[j]);
        for (int d = 0; d < dimension; d++)
        {
          points(d, j) = coordinate[d];
        }
      }
    }
    for (int j = 0; j < points.Width(); j++)
    {
      for (int d = 0; d < dimension; d++)
      {
        box.min[d] = std::min(box.min[d], points(d, j));
        box.max[d] = std::max(box.max[d], points(d, j));
      }
    }
    for (int d = dimension; d < 3; d++)
    {
      box.min[d] = box.max[d] = 0.0;
    }
    return box;
  }

  int Build(std::size_t begin, std::size_t end)
  {
    Node node;
    node.begin = begin;
    node.end = end;
    for (std::size_t i = begin; i < end; i++)
    {
      node.box.Add(element_boxes[indices[i]]);
    }

    const int node_index = static_cast<int>(nodes.size());
    nodes.push_back(node);
    if (end - begin <= leaf_size)
    {
      return node_index;
    }

    int axis = 0;
    for (int d = 1; d < dimension; d++)
    {
      if (node.box.max[d] - node.box.min[d] > node.box.max[axis] - node.box.min[axis])
      {
        axis = d;
      }
    }
    const std::size_t mid = begin + (end - begin) / 2;
    std::nth_element(indices.begin() + begin, indices.begin() + mid, indices.begin() + end,
                     [this, axis](int a, int b)
                     {
                       const double center_a =
                           element_boxes[a].min[axis] + element_boxes[a].max[axis];
                       const double center_b =
                           element_boxes[b].min[axis] + element_boxes[b].max[axis];
                       return center_a < center_b || (center_a == center_b && a < b);
                     });
    const int left = Build(begin, mid);
    const int right = Build(mid, end);
    nodes[node_index].left = left;
    nodes[node_index].right = right;
    return node_index;
  }

  void FindCandidates(int node_index, const std::array<double, 3> &point, double tolerance,
                      std::vector<int> &candidates) const
  {
    const auto &node = nodes[node_index];
    if (!node.box.Contains(point, dimension, tolerance))
    {
      return;
    }
    if (node.IsLeaf())
    {
      for (std::size_t i = node.begin; i < node.end; i++)
      {
        const int element = indices[i];
        if (element_boxes[element].Contains(point, dimension, tolerance))
        {
          candidates.push_back(element);
        }
      }
      return;
    }
    FindCandidates(node.left, point, tolerance, candidates);
    FindCandidates(node.right, point, tolerance, candidates);
  }

  void FindSegmentCandidates(int node_index, const std::array<double, 3> &p0,
                             const std::array<double, 3> &p1, double tolerance,
                             std::vector<int> &candidates) const
  {
    const auto &node = nodes[node_index];
    if (!node.box.IntersectsSegment(p0, p1, dimension, tolerance))
    {
      return;
    }
    if (node.IsLeaf())
    {
      for (std::size_t i = node.begin; i < node.end; i++)
      {
        const int element = indices[i];
        if (element_boxes[element].IntersectsSegment(p0, p1, dimension, tolerance))
        {
          candidates.push_back(element);
        }
      }
      return;
    }
    FindSegmentCandidates(node.left, p0, p1, tolerance, candidates);
    FindSegmentCandidates(node.right, p0, p1, tolerance, candidates);
  }

  bool GetLinearSimplexReference(int element, const std::array<double, 3> &point,
                                 mfem::IntegrationPoint &reference) const
  {
    const auto &mesh_element = *mesh.GetElement(element);
    const auto geometry = mesh_element.GetGeometryType();
    if ((dimension == 2 && geometry != mfem::Geometry::TRIANGLE) ||
        (dimension == 3 && geometry != mfem::Geometry::TETRAHEDRON))
    {
      return false;
    }
    const int *vertices = mesh_element.GetVertices();
    const double *v0 = mesh.GetVertex(vertices[0]);
    const double *v1 = mesh.GetVertex(vertices[1]);
    const double *v2 = mesh.GetVertex(vertices[2]);
    const std::array<double, 3> a = {v1[0] - v0[0], v1[1] - v0[1],
                                     dimension == 3 ? v1[2] - v0[2] : 0.0};
    const std::array<double, 3> b = {v2[0] - v0[0], v2[1] - v0[1],
                                     dimension == 3 ? v2[2] - v0[2] : 0.0};
    const std::array<double, 3> q = {point[0] - v0[0], point[1] - v0[1],
                                     dimension == 3 ? point[2] - v0[2] : 0.0};
    if (dimension == 2)
    {
      const double determinant = a[0] * b[1] - a[1] * b[0];
      if (determinant == 0.0)
      {
        return false;
      }
      reference.Set2((q[0] * b[1] - q[1] * b[0]) / determinant,
                     (a[0] * q[1] - a[1] * q[0]) / determinant);
    }
    else
    {
      const double *v3 = mesh.GetVertex(vertices[3]);
      const std::array<double, 3> c = {v3[0] - v0[0], v3[1] - v0[1], v3[2] - v0[2]};
      auto Determinant = [](const std::array<double, 3> &x, const std::array<double, 3> &y,
                            const std::array<double, 3> &z)
      {
        return x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) +
               x[2] * (y[0] * z[1] - y[1] * z[0]);
      };
      const double determinant = Determinant(a, b, c);
      if (determinant == 0.0)
      {
        return false;
      }
      reference.Set3(Determinant(q, b, c) / determinant, Determinant(a, q, c) / determinant,
                     Determinant(a, b, q) / determinant);
    }
    return true;
  }

  bool FindInLinearSimplex(int element, const std::array<double, 3> &point,
                           mfem::IntegrationPoint &reference) const
  {
    return GetLinearSimplexReference(element, point, reference) &&
           mfem::Geometry::CheckPoint(mesh.GetElement(element)->GetGeometryType(),
                                      reference, kLinearSimplexReferenceTolerance);
  }

  // Whether the candidate element contains the point (Find's test: the barycentric test on
  // a linear simplex, else the inverse transformation, retried from the closest reference
  // node on a curved element); `reference` = the point's reference coordinates.
  bool CandidateContains(int candidate, const std::array<double, 3> &point,
                         const mfem::Vector &physical,
                         mfem::InverseElementTransformation &inverse,
                         mfem::IntegrationPoint &reference)
  {
    const auto geometry = mesh.GetElement(candidate)->GetGeometryType();
    const bool linear_simplex =
        linear_mesh && ((dimension == 2 && geometry == mfem::Geometry::TRIANGLE) ||
                        (dimension == 3 && geometry == mfem::Geometry::TETRAHEDRON));
    if (linear_simplex)
    {
      return FindInLinearSimplex(candidate, point, reference);
    }
    auto &transformation = *mesh.GetElementTransformation(candidate);
    inverse.SetTransformation(transformation);
    inverse.SetInitialGuessType(transformation.Order() > 1
                                    ? mfem::InverseElementTransformation::ClosestPhysNode
                                    : mfem::InverseElementTransformation::Center);
    const auto contains = [&](int found)
    {
      if (found == mfem::InverseElementTransformation::Inside)
      {
        return true;
      }
      if (image_decides == nullptr ||
          found != mfem::InverseElementTransformation::Unknown ||
          !AcceptedByImage(geometry, transformation, reference, physical, dimension))
      {
        return false;
      }
      ++*image_decides;
      return true;
    };
    if (contains(inverse.Transform(physical, reference)))
    {
      return true;
    }
    if (transformation.Order() > 1)
    {
      inverse.SetInitialGuessType(mfem::InverseElementTransformation::ClosestRefNode);
      if (contains(inverse.Transform(physical, reference)))
      {
        return true;
      }
    }
    return false;
  }

public:
  // A point is inside a linear simplex when every barycentric coordinate is >= minus this
  // (Find); a segment is coplanar with a face when both its ends are within it of that
  // face's plane (FindSegmentIntersections).
  static constexpr double kLinearSimplexReferenceTolerance = 1.0e-9;

  // THE IMAGE BAR (the identification v2 route's image rule, its one form for every site):
  // `off`, the distance (max norm) of the image of `reference` under T from `physical`,
  // against `bar` = 1e-10 x the element's scale (|det J|^(1 / dimension); the square root
  // where the dimension is 2) + 64 ulps of `physical` (its coordinates' own rounding, which
  // a tiny element far from the origin would not hold); `scale` for a stop's text.
  struct ImageBar
  {
    double off, bar, scale;
  };
  static ImageBar ImageOffAndBar(mfem::ElementTransformation &T,
                                 const mfem::IntegrationPoint &reference,
                                 const mfem::Vector &physical, int dimension)
  {
    T.SetIntPoint(&reference);
    mfem::Vector image(physical.Size());
    T.Transform(reference, image);
    image -= physical;
    const double w = std::abs(T.Weight());
    const double scale = (dimension == 2) ? std::sqrt(w) : std::pow(w, 1.0 / dimension);
    return {image.Normlinf(),
            1.0e-10 * scale +
                64.0 * std::numeric_limits<double>::epsilon() * physical.Normlinf(),
            scale};
  }
  // The image of `reference` under T within the bar of `physical` (ImageOffAndBar).
  static bool ImageWithinBar(mfem::ElementTransformation &T,
                             const mfem::IntegrationPoint &reference,
                             const mfem::Vector &physical, int dimension)
  {
    const ImageBar r = ImageOffAndBar(T, reference, physical, dimension);
    return r.off <= r.bar;
  }
  // An unconverged map's point ACCEPTED BY ITS IMAGE: `reference` inside the element by its
  // geometry's own check (Find's tolerance) AND its image within the bar; either alone is
  // not enough (an unconverged reference point may be anything).
  static bool AcceptedByImage(mfem::Geometry::Type geometry, mfem::ElementTransformation &T,
                              const mfem::IntegrationPoint &reference,
                              const mfem::Vector &physical, int dimension)
  {
    return mfem::Geometry::CheckPoint(geometry, reference,
                                      kLinearSimplexReferenceTolerance) &&
           ImageWithinBar(T, reference, physical, dimension);
  }

  ElementPointLocator(mfem::ParMesh &mesh_, int dimension_,
                      std::int64_t *image_decides_ = nullptr)
    : mesh(mesh_), dimension(dimension_),
      linear_mesh(!mesh.GetNodes() ||
                  mesh.GetNodes()->FESpace()->GetMaxElementOrder() == 1),
      image_decides(image_decides_), element_boxes(mesh.GetNE()), indices(mesh.GetNE())
  {
    MFEM_VERIFY(mesh.SpaceDimension() == dimension,
                "Surface-response point coordinates do not match the mesh dimension!");
    // A process may hold no element (Palace main #1276): its locator is empty and finds no
    // element; its bounds are the empty box, and its CoordinateScale() is 0.
    for (int element = 0; element < mesh.GetNE(); element++)
    {
      element_boxes[element] = GetElementBox(element);
    }
    std::iota(indices.begin(), indices.end(), 0);
    nodes.reserve(2 * (indices.size() / leaf_size + 1));
    Build(0, indices.size());
  }

  const ElementBox &GetBounds() const { return nodes.front().box; }

  // The largest coordinate magnitude or extent of the local elements over the dimensions,
  // for the tolerances of the point location: 0 on a process without elements.
  double CoordinateScale() const
  {
    double scale = 0.0;
    if (element_boxes.empty())
    {
      return scale;
    }
    const auto &bounds = GetBounds();
    for (int d = 0; d < dimension; d++)
    {
      scale = std::max({scale, std::abs(bounds.min[d]), std::abs(bounds.max[d]),
                        bounds.max[d] - bounds.min[d]});
    }
    return scale;
  }

  // Decision 2204: the local mesh is first order (DistanceToElements is then 0 inside a
  // simplex, else a facet distance), not curved (element-box distances).
  bool FirstOrderElements() const { return linear_mesh; }

  // Decision 2180: every local element is a first-order simplex (DistanceToElements is then
  // 0 exactly for the points of the local elements).
  bool FirstOrderSimplexElements() const
  {
    if (!linear_mesh)
    {
      return false;
    }
    const auto simplex =
        (dimension == 2) ? mfem::Geometry::TRIANGLE : mfem::Geometry::TETRAHEDRON;
    for (int element = 0; element < mesh.GetNE(); element++)
    {
      if (mesh.GetElementGeometry(element) != simplex)
      {
        return false;
      }
    }
    return true;
  }

  // Decision 2156: the distance from a point to the nearest local element within
  // `search_radius` (infinity when none is that near) on a first-order mesh: 0 inside a
  // simplex, else the nearest point of the element's boundary facets (a quadrilateral facet
  // split into two triangles: exact for planar facets); the element-box distance (a lower
  // bound) on a curved mesh. On a non-simplex element the point is taken to lie outside it
  // (every caller's point is one that no search locates).
  double DistanceToElements(const std::array<double, 3> &point, double search_radius) const
  {
    std::vector<int> candidates;
    FindCandidates(0, point, search_radius, candidates);
    double best = mfem::infinity();
    for (const int element : candidates)
    {
      best = std::min(best, ElementDistance(element, point));
    }
    return best <= search_radius ? best : mfem::infinity();
  }

  double ElementDistance(int element, const std::array<double, 3> &point) const
  {
    if (!linear_mesh)
    {
      const auto &box = element_boxes[element];
      double distance2 = 0.0;
      for (int d = 0; d < dimension; d++)
      {
        const double excess = std::max({box.min[d] - point[d], point[d] - box.max[d], 0.0});
        distance2 += excess * excess;
      }
      return std::sqrt(distance2);
    }
    const auto &mesh_element = *mesh.GetElement(element);
    const auto geometry = mesh_element.GetGeometryType();
    mfem::IntegrationPoint reference;
    if (((dimension == 2 && geometry == mfem::Geometry::TRIANGLE) ||
         (dimension == 3 && geometry == mfem::Geometry::TETRAHEDRON)) &&
        GetLinearSimplexReference(element, point, reference))
    {
      const double lambda0 =
          1.0 - reference.x - reference.y - (dimension == 3 ? reference.z : 0.0);
      if (std::min({lambda0, reference.x, reference.y,
                    dimension == 3 ? reference.z : 1.0}) >= 0.0)
      {
        return 0.0;
      }
    }
    const int *vertex_indices = mesh_element.GetVertices();
    auto Vertex = [&](int local)
    {
      std::array<double, 3> vertex{};
      const double *coordinate = mesh.GetVertex(vertex_indices[local]);
      std::copy_n(coordinate, dimension, vertex.data());
      return vertex;
    };
    std::array<double, 3> p{};
    std::copy_n(point.data(), dimension, p.data());
    auto Distance = [&](const std::array<double, 3> &q)
    {
      return std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) +
                       (p[2] - q[2]) * (p[2] - q[2]));
    };
    double best = mfem::infinity();
    if (dimension == 2)
    {
      for (int e = 0; e < mesh_element.GetNEdges(); e++)
      {
        const int *edge = mesh_element.GetEdgeVertices(e);
        best = std::min(
            best, Distance(ClosestPointOnSegment(p, Vertex(edge[0]), Vertex(edge[1]))));
      }
      return best;
    }
    for (int f = 0; f < mesh_element.GetNFaces(); f++)
    {
      const int *face = mesh_element.GetFaceVertices(f);
      for (int k = 1; k + 1 < mesh_element.GetNFaceVertices(f); k++)
      {
        best =
            std::min(best, Distance(ClosestPointOnTriangle(
                               p, Vertex(face[0]), Vertex(face[k]), Vertex(face[k + 1]))));
      }
    }
    return best;
  }

  // Distance from a point to the nearest local element bounding box (0 inside one): a
  // lower bound of the distance to the local mesh, exact for an axis-aligned domain face.
  double BoxDistance(const std::array<double, 3> &point) const
  {
    auto Distance = [&](const ElementBox &box)
    {
      double distance2 = 0.0;
      for (int d = 0; d < dimension; d++)
      {
        const double excess = std::max({box.min[d] - point[d], point[d] - box.max[d], 0.0});
        distance2 += excess * excess;
      }
      return std::sqrt(distance2);
    };
    double best = mfem::infinity();
    std::vector<int> stack = {0};
    while (!stack.empty())
    {
      const auto &node = nodes[stack.back()];
      stack.pop_back();
      if (Distance(node.box) >= best)
      {
        continue;
      }
      if (node.IsLeaf())
      {
        for (std::size_t i = node.begin; i < node.end; i++)
        {
          best = std::min(best, Distance(element_boxes[indices[i]]));
        }
        continue;
      }
      // Nearer child last (visited first).
      const bool left_nearer =
          Distance(nodes[node.left].box) <= Distance(nodes[node.right].box);
      stack.push_back(left_nearer ? node.right : node.left);
      stack.push_back(left_nearer ? node.left : node.right);
    }
    return best;
  }

  bool SupportsExactSegmentIntersections() const
  {
    if (!linear_mesh)
    {
      return false;
    }
    for (int element = 0; element < mesh.GetNE(); element++)
    {
      const auto geometry = mesh.GetElement(element)->GetGeometryType();
      if ((dimension == 2 && geometry != mfem::Geometry::TRIANGLE) ||
          (dimension == 3 && geometry != mfem::Geometry::TETRAHEDRON))
      {
        return false;
      }
    }
    return true;
  }

  std::vector<ElementBox> GetRoutingBoxes(std::size_t count) const
  {
    std::vector<int> frontier = {0};
    while (frontier.size() < count)
    {
      auto split = std::max_element(frontier.begin(), frontier.end(),
                                    [this](int a, int b)
                                    {
                                      const auto &left = nodes[a];
                                      const auto &right = nodes[b];
                                      const std::size_t left_size =
                                          left.IsLeaf() ? 0 : left.end - left.begin;
                                      const std::size_t right_size =
                                          right.IsLeaf() ? 0 : right.end - right.begin;
                                      return left_size < right_size;
                                    });
      if (split == frontier.end() || nodes[*split].IsLeaf())
      {
        break;
      }
      const int node = *split;
      *split = nodes[node].left;
      frontier.push_back(nodes[node].right);
    }
    std::vector<ElementBox> boxes;
    boxes.reserve(frontier.size());
    for (const int node : frontier)
    {
      boxes.push_back(nodes[node].box);
    }
    return boxes;
  }

  bool Find(const std::array<double, 3> &point, double tolerance, int &element,
            mfem::IntegrationPoint &reference, std::vector<int> &candidates)
  {
    candidates.clear();
    FindCandidates(0, point, tolerance, candidates);
    std::sort(candidates.begin(), candidates.end());

    mfem::Vector physical(dimension);
    std::copy_n(point.data(), dimension, physical.HostWrite());
    mfem::InverseElementTransformation inverse;
    inverse.SetReferenceTol(1.0e-12);
    inverse.SetPhysicalRelTol(1.0e-12);
    for (const int candidate : candidates)
    {
      if (CandidateContains(candidate, point, physical, inverse, reference))
      {
        element = candidate;
        return true;
      }
    }
    return false;
  }

  // The resolution census's owner rule (decision 1863; OI-RESCENSUS-TIE-RULE): of EVERY
  // local element containing the point (the same candidates and containment test as Find),
  // the one of the LARGEST `element_value` (equal values: the lowest element); its value in
  // `value`. False when no local element contains the point.
  bool FindLargest(const std::array<double, 3> &point, double tolerance,
                   const std::function<double(int element)> &element_value, int &element,
                   double &value, mfem::IntegrationPoint &reference,
                   std::vector<int> &candidates)
  {
    candidates.clear();
    FindCandidates(0, point, tolerance, candidates);
    std::sort(candidates.begin(), candidates.end());

    mfem::Vector physical(dimension);
    std::copy_n(point.data(), dimension, physical.HostWrite());
    mfem::InverseElementTransformation inverse;
    inverse.SetReferenceTol(1.0e-12);
    inverse.SetPhysicalRelTol(1.0e-12);
    mfem::IntegrationPoint candidate_reference;
    bool found = false;
    for (const int candidate : candidates)
    {
      if (!CandidateContains(candidate, point, physical, inverse, candidate_reference))
      {
        continue;
      }
      const double candidate_value = element_value(candidate);
      if (!found || candidate_value > value)
      {
        found = true;
        element = candidate;
        value = candidate_value;
        reference = candidate_reference;
      }
    }
    return found;
  }

  // The exact intersections of the segment p0-p1 with the local linear simplices, as
  // parameter intervals in [0, 1] (`intervals`: the segment clipped to each candidate's
  // barycentric half-spaces lambda_i >= -64 eps), and the intersections with the faces the
  // segment is COPLANAR with taken as not clipping (`in_face_intervals`: a face is coplanar
  // when the segment lies within kLinearSimplexReferenceTolerance of its plane over the
  // whole portion of the segment inside the candidate's bounding box expanded by
  // `tolerance` (the barycentric coordinate is affine along the segment, so its two ends
  // are tested); the other faces clip as above; only candidates with such a face
  // contribute). The second list covers a segment lying in a cracked internal-boundary
  // face, which the exact clip rejects from both sides (decisions 829 / 831), and a segment
  // following a mesh edge, whose two faces through that edge are grazing (decision 862):
  // the coplanarity is a property of the segment NEAR the element, not of its far ends. A
  // whole-segment test (|lambda| at p0 and p1) misses a face the segment follows over the
  // element when the line is 2.4 um long and the element 20 nm: the identification's
  // rounding angle of ~1e-10 rad between the line and the mesh edge reads 1e-9 .. 1e-8 at
  // the far end, the face then CLIPS the in-face interval at a crossing (-64 eps -
  // lambda) / slope with a slope of that same 1e-9, i.e. an ill-conditioned cut anywhere
  // within the element's footprint, and with the fan of elements around the edge
  // nonconforming (coarse master faces / fine slave faces) every element's cut is
  // independent and a stretch no element covers remains (the C4 iteration-11 abort of the
  // Maxwell-at-scale pilot, OI-LOC-HANG). Tested over the element's own extent the grazing
  // faces are coplanar (|lambda| ~ 1e-11 there) and skipped, so the in-face interval is
  // the clip by the transversal faces only: the edge's extent, well conditioned. For a
  // segment shorter than the element the box portion is the whole segment and the rule is
  // the former one to the bit. ResolveMaxwellLineCoverage consults the in-face intervals
  // only where the exact intervals leave a true gap.
  // OI-MX-CONTOUR-COVERAGE-NC-REFINEMENT (idfix DESIGN section 7; decision 1072 Q2): when
  // `interval_diameters` / `in_face_diameters` are given they receive, parallel to the
  // intervals, the diameter of each interval's element (mfem GetElementSize(e, 2): the
  // largest singular value of the element Jacobian at its centre), the local length scale
  // the coverage resolution's crack tolerance reads.
  void FindSegmentIntersections(const std::array<double, 3> &p0,
                                const std::array<double, 3> &p1, double tolerance,
                                std::vector<std::pair<double, double>> &intervals,
                                std::vector<std::pair<double, double>> &in_face_intervals,
                                std::vector<int> &candidates,
                                std::vector<double> *interval_diameters = nullptr,
                                std::vector<double> *in_face_diameters = nullptr) const
  {
    MFEM_ASSERT(linear_mesh, "Exact segment intersections require a linear mesh!");
    candidates.clear();
    FindSegmentCandidates(0, p0, p1, tolerance, candidates);
    std::sort(candidates.begin(), candidates.end());
    intervals.clear();
    in_face_intervals.clear();
    if (interval_diameters)
    {
      interval_diameters->clear();
    }
    if (in_face_diameters)
    {
      in_face_diameters->clear();
    }
    auto ElementDiameter = [&](int element) { return mesh.GetElementSize(element, 2); };
    constexpr double reference_tolerance = 64.0 * std::numeric_limits<double>::epsilon();
    for (const int element : candidates)
    {
      mfem::IntegrationPoint first, second;
      if (!GetLinearSimplexReference(element, p0, first) ||
          !GetLinearSimplexReference(element, p1, second))
      {
        continue;
      }
      std::array<double, 4> lambda_first = {1.0 - first.x - first.y -
                                                (dimension == 3 ? first.z : 0.0),
                                            first.x, first.y, first.z};
      std::array<double, 4> lambda_second = {1.0 - second.x - second.y -
                                                 (dimension == 3 ? second.z : 0.0),
                                             second.x, second.y, second.z};
      // The segment clipped to the half-spaces of every face but the skipped ones.
      auto Clip = [&](const std::array<bool, 4> &skip)
      {
        double begin = 0.0, end = 1.0;
        for (int i = 0; i < dimension + 1; i++)
        {
          if (skip[i])
          {
            continue;
          }
          const double value = lambda_first[i];
          const double slope = lambda_second[i] - value;
          if (slope == 0.0)
          {
            if (value < -reference_tolerance)
            {
              begin = 1.0;
              end = 0.0;
              break;
            }
            continue;
          }
          const double crossing = (-reference_tolerance - value) / slope;
          if (slope > 0.0)
          {
            begin = std::max(begin, crossing);
          }
          else
          {
            end = std::min(end, crossing);
          }
        }
        begin = std::clamp(begin, 0.0, 1.0);
        end = std::clamp(end, 0.0, 1.0);
        return std::make_pair(begin, end);
      };
      const auto [begin, end] = Clip({false, false, false, false});
      if (end > begin)
      {
        intervals.emplace_back(begin, end);
        if (interval_diameters)
        {
          interval_diameters->push_back(ElementDiameter(element));
        }
      }
      // The segment's portion inside the element's box (a candidate: never empty; the
      // ends of the whole segment when the box contains it).
      double box_begin = 0.0, box_end = 1.0;
      if (!element_boxes[element].SegmentParameterRange(p0, p1, dimension, tolerance,
                                                        box_begin, box_end))
      {
        box_begin = 0.0;
        box_end = 1.0;
      }
      auto Lambda = [&](int i, double t)
      {
        return t <= 0.0   ? lambda_first[i]
               : t >= 1.0 ? lambda_second[i]
                          : lambda_first[i] + t * (lambda_second[i] - lambda_first[i]);
      };
      std::array<bool, 4> coplanar = {false, false, false, false};
      bool any_coplanar = false;
      for (int i = 0; i < dimension + 1; i++)
      {
        coplanar[i] = std::abs(Lambda(i, box_begin)) <= kLinearSimplexReferenceTolerance &&
                      std::abs(Lambda(i, box_end)) <= kLinearSimplexReferenceTolerance;
        any_coplanar = any_coplanar || coplanar[i];
      }
      if (!any_coplanar)
      {
        continue;
      }
      const auto [face_begin, face_end] = Clip(coplanar);
      if (face_end > face_begin)
      {
        in_face_intervals.emplace_back(face_begin, face_end);
        if (in_face_diameters)
        {
          in_face_diameters->push_back(ElementDiameter(element));
        }
      }
    }
  }

  // This rank's tables' bytes as their vectors' sizes (a memory count, log only).
  double HeldBytes() const
  {
    const auto b = [](const auto &v)
    { return static_cast<double>(v.size() * sizeof(v[0])); };
    return b(element_boxes) + b(indices) + b(nodes);
  }

  // The largest extent of a local element bounding box along any axis.
  double MaxElementExtent() const
  {
    double extent = 0.0;
    for (const auto &box : element_boxes)
    {
      for (int d = 0; d < dimension; d++)
      {
        extent = std::max(extent, box.max[d] - box.min[d]);
      }
    }
    return extent;
  }

  // The mean over the local elements of an element box's largest extent (+infinity with no
  // local element): the size of this rank's elements, from which DistributedPointLocator
  // takes the length of its cells.
  double MeanElementExtent() const
  {
    if (element_boxes.empty())
    {
      return mfem::infinity();
    }
    double sum = 0.0;
    for (const auto &box : element_boxes)
    {
      double extent = 0.0;
      for (int d = 0; d < dimension; d++)
      {
        extent = std::max(extent, box.max[d] - box.min[d]);
      }
      sum += extent;
    }
    return sum / static_cast<double>(element_boxes.size());
  }

  // floor(x / h): x's cell on a grid of cells of length h > 0, a double (an integer or an
  // infinity: any h serves); the cell tests need IEEE division and floor (this file's end).
  static double CellIndex(double x, double h) { return std::floor(x / h); }

  // Whether a box widened by `tolerance` meets the cell `cell` (CellIndex an axis), on
  // indices: a point p the box contains within the tolerance (ElementBox::Contains) has
  // fl(min - tolerance) <= p <= fl(max + tolerance), and the division by h > 0 with its
  // rounding and the floor are monotone: the box meets p's cell, in floating point.
  bool BoxMeetsCell(const ElementBox &box, const std::array<double, 3> &cell, double h,
                    double tolerance) const
  {
    for (int d = 0; d < dimension; d++)
    {
      if (cell[d] < CellIndex(box.min[d] - tolerance, h) ||
          cell[d] > CellIndex(box.max[d] + tolerance, h))
      {
        return false;
      }
    }
    return true;
  }

  // Whether one of the local element boxes, widened by `tolerance`, meets the cell: a rank
  // that answers no finds no point of the cell at that tolerance (Find and FindLargest test
  // only the elements whose boxes contain the point: FindCandidates). A descent of the
  // tree (its root always exists: Build makes it with no element too), true at the first
  // such element.
  bool BoxesMeetCell(const std::array<double, 3> &cell, double h, double tolerance,
                     int node_index = 0) const
  {
    const auto &node = nodes[node_index];
    if (!BoxMeetsCell(node.box, cell, h, tolerance))
    {
      return false;
    }
    if (node.IsLeaf())
    {
      for (std::size_t i = node.begin; i < node.end; i++)
      {
        if (BoxMeetsCell(element_boxes[indices[i]], cell, h, tolerance))
        {
          return true;
        }
      }
      return false;
    }
    return BoxesMeetCell(cell, h, tolerance, node.left) ||
           BoxesMeetCell(cell, h, tolerance, node.right);
  }
};

// The exchange helpers of the point locator and of the Maxwell line exchange (defined in
// surfaceresponselocator.cpp): whether this is the first all-pairs exchange under the
// memory census (once a run); the rounds of a blocked exchange (at least one, then the most
// any rank needs; collective); an MPI plan's int counts checked in 64 bit at its largest
// scale; whether the log-only summary of the candidate exchange is on (the root's value on
// every rank).
bool TakeFirstExchangeCensus(MPI_Comm comm);
long long int LocatorExchangeRounds(std::size_t local_count, int block_queries,
                                    MPI_Comm comm);
void VerifyIntCommunicationPlan(const std::vector<int> &counts, int scale,
                                const char *what);
bool ResponseExchangeSummaryEnabled(MPI_Comm comm);

// Lane fix-response-memory round 3 M1 (decision 1501): the local points (lines) a rank
// sends per round of the point locator's candidate / fallback exchanges and of the Maxwell
// line exchange: PALACE_RESPONSE_EXCHANGE_BLOCK_QUERIES (a test-only override), default
// 4,096. Results-neutral: every query of a point travels in one round and the per-point
// answers and selection rules are unchanged. Collective (C10): the ROOT's value on every
// rank, so that every rank walks the same rounds. No job of record sets it.
int LocatorExchangeBlockQueries(MPI_Comm comm);
// Decision 1469 (1) (i): the census's RSS read around the FIRST all-pairs exchange of the
// point locator (the per-peer MPI state); defined with ResponseMemoryCensus in
// surfaceresponseoperator.cpp.
void PrintResponseMemoryCensusOfRss(MPI_Comm comm, const std::string &instant);

// A stop raised on some ranks, told on every rank (collective): the lowest rank whose
// `local_words` are not empty and its words, the same on every rank; (the communicator's
// size, no words) where no rank has any.
inline std::pair<int, std::string> LowestFailingRankWords(const std::string &local_words,
                                                          MPI_Comm comm)
{
  const int size = Mpi::Size(comm);
  int failing = local_words.empty() ? size : Mpi::Rank(comm);
  Mpi::GlobalMin(1, &failing, comm);
  if (failing == size)
  {
    return {size, std::string()};
  }
  std::string words = local_words;
  int length = static_cast<int>(words.size());
  Mpi::Broadcast(1, &length, failing, comm);
  words.resize(static_cast<std::size_t>(length));
  Mpi::Broadcast(length, words.data(), failing, comm);
  return {failing, words};
}

// Point location in the distributed device mesh without a global search structure
// (decision 346 (b)): FindPointsGSLIB's Setup builds a uniform global hash of the mesh
// (hash_n = cbrt(32 N_tets)) whose crystal-router distribution overflows a 32-bit message
// at ~17-28 M tets of a graded AMR mesh. Here the ranks' routing boxes are gathered once
// per construction (one per AMR cycle, shared by the mortar-resolution probe and the
// response-point location); a query goes to the ranks whose boxes contain it, is searched
// in their rank-local meshes by the operator's ElementPointLocator, and is owned by the
// lowest rank / lowest element containing it. A point no candidate rank finds this way is
// searched by the candidate ranks with a rank-local FindPointsGSLIB (MPI_COMM_SELF: the
// hash of the local mesh only, no router across ranks) with gslib's border tolerance.
class DistributedPointLocator
{
public:
  struct Result
  {
    // Per query point: the owning rank (the communicator size when none was found), its
    // local element (-1 when none) and the reference coordinates (dimension per point).
    std::vector<int> owners;
    std::vector<int> elements;
    std::vector<double> references;
    // The owner's value of the optional per-element evaluation.
    std::vector<double> owner_values;
    // Per point (decision 2156, OI-TRACE-POINTS-BEYOND-BOUNDARY-CLAMPED): the distance from
    // the point to the element-boundary point the fallback's border rule placed it at
    // (gslib code 1: on no element), -1 for every other point.
    std::vector<double> border_distances;
    long long int candidate_queries = 0;
    long long int fallback_queries = 0;
  };

  // The candidates a caller asks for (the constructor's `cell_length`): kCellsOff, the
  // ranks whose routing boxes contain the point; kCellLengthFromMesh, THE CANDIDATES BY
  // CELL with the cell length taken from the mesh; a finite positive length, by cell at
  // that length. Every form finds the same owner, element and reference coordinates for
  // every point.
  static constexpr double kCellsOff = -1.0;
  static constexpr double kCellLengthFromMesh = 0.0;
  // This rank's tables' bytes as their vectors' sizes (a memory count, log only).
  double HeldBytes() const
  {
    return local.HeldBytes() +
           static_cast<double>((global_routing.size() + rank_cells.size()) *
                               sizeof(double));
  }

private:
  static constexpr int routing_box_count = 8;
  static constexpr int routing_box_values = 6;

  mfem::ParMesh &mesh;
  int dimension;
  MPI_Comm comm;
  int size;
  // Round 3 M1: the local points a rank sends per exchange round.
  int block_queries;
  ElementPointLocator local;
  std::vector<double> global_routing;
  double box_tolerance;
  // The margin by which a rank-local FindPointsGSLIB search may find a point outside the
  // rank's routing boxes: gslib expands every element bounding box by the relative slop
  // bb_t = 0.01 of its size and accepts a border point within sqrt(bdr_tol) = 1e-4 mesh
  // units (the maximum over the ranks).
  double fallback_margin;
  // THE CANDIDATES BY CELL, ASKED ONCE A CELL (cell_length > 0). The routing boxes cover a
  // rank's elements poorly (on a flat, graded mesh the coarse regions' boxes lie over the
  // whole fine layer): a point then goes to tens of ranks that hold no element near it. By
  // cell, the FIRST point of a cell in a Locate call goes to every rank one of whose
  // routing boxes meets the cell (RankMeetsCell), and each answers besides whether one of
  // its own element boxes meets the cell (BoxesMeetCell); the cell's later points go to the
  // ranks that said yes alone. A rank that finds a point has an element box that contains
  // it within box_tolerance; that box meets the point's cell and lies in one of the rank's
  // routing boxes: the rank is asked about the cell, says yes and is asked about the point,
  // so the owner, element and reference coordinates are the routing boxes' form's, at any
  // length. The length taken from the mesh: 4 x the least over the ranks of a rank's mean
  // element-box extent (ElementPointLocator::MeanElementExtent), a few of the finest
  // elements across, so that a cell holds many query points and meets few ranks' elements;
  // only the number of queries depends on it.
  double cell_length = kCellsOff;
  // Per rank the least and the largest cell index an axis over its routing boxes at
  // box_tolerance (BoxMeetsCell's expressions): RankMeetsCell tests a rank's boxes only for
  // a cell inside these bounds. Six values a rank, kept with the routing boxes.
  std::vector<double> rank_cells;
  struct CellHash
  {
    std::size_t operator()(const std::array<double, 3> &cell) const
    {
      std::size_t seed = 0;
      for (const double c : cell)
      {
        seed = seed * 1099511628211ULL + std::hash<double>{}(c);
      }
      return seed;
    }
  };

  bool RankContains(int candidate_rank, const std::array<double, 3> &point,
                    double tolerance) const
  {
    const int rank_offset = candidate_rank * routing_box_count * routing_box_values;
    for (int box = 0; box < routing_box_count; box++)
    {
      ElementBox bounds;
      for (int d = 0; d < 3; d++)
      {
        bounds.min[d] = global_routing[rank_offset + routing_box_values * box + d];
        bounds.max[d] = global_routing[rank_offset + routing_box_values * box + 3 + d];
      }
      if (bounds.Contains(point, dimension, tolerance))
      {
        return true;
      }
    }
    return false;
  }

  // A point's cell at cell_length (false: a coordinate is not finite: the point has none).
  bool CellOf(const std::array<double, 3> &point, std::array<double, 3> &cell) const
  {
    cell = {0.0, 0.0, 0.0};
    for (int d = 0; d < dimension; d++)
    {
      if (!std::isfinite(point[d]))
      {
        return false;
      }
      cell[d] = ElementPointLocator::CellIndex(point[d], cell_length);
    }
    return true;
  }

  // Whether one of a rank's routing boxes, widened by box_tolerance, meets a cell: the
  // ranks asked about a cell. Every element box of the rank lies in one of its routing
  // boxes, so a rank with an element box that meets the cell is among them.
  bool RankMeetsCell(int candidate_rank, const std::array<double, 3> &cell) const
  {
    const double *bounds = rank_cells.data() + 6 * static_cast<std::size_t>(candidate_rank);
    for (int d = 0; d < dimension; d++)
    {
      if (cell[d] < bounds[d] || cell[d] > bounds[3 + d])
      {
        return false;  // outside the bounds of every box of the rank on this axis
      }
    }
    const int rank_offset = candidate_rank * routing_box_count * routing_box_values;
    for (int box = 0; box < routing_box_count; box++)
    {
      ElementBox routing;
      for (int d = 0; d < 3; d++)
      {
        routing.min[d] = global_routing[rank_offset + routing_box_values * box + d];
        routing.max[d] = global_routing[rank_offset + routing_box_values * box + 3 + d];
      }
      if (local.BoxMeetsCell(routing, cell, cell_length, box_tolerance))
      {
        return true;
      }
    }
    return false;
  }

  // rank_cells from the gathered routing boxes (an empty box bounds nothing: +infinity and
  // -infinity stay; a rank with no element meets no cell).
  void SetRankCells()
  {
    rank_cells.assign(6 * static_cast<std::size_t>(size), 0.0);
    for (int rank = 0; rank < size; rank++)
    {
      double *bounds = rank_cells.data() + 6 * static_cast<std::size_t>(rank);
      std::fill(bounds, bounds + 3, mfem::infinity());
      std::fill(bounds + 3, bounds + 6, -mfem::infinity());
      for (int box = 0; box < routing_box_count; box++)
      {
        const double *values =
            global_routing.data() + (rank * routing_box_count + box) * routing_box_values;
        for (int d = 0; d < dimension; d++)
        {
          bounds[d] = std::min(bounds[d], ElementPointLocator::CellIndex(
                                              values[d] - box_tolerance, cell_length));
          bounds[3 + d] = std::max(
              bounds[3 + d],
              ElementPointLocator::CellIndex(values[3 + d] + box_tolerance, cell_length));
        }
      }
    }
  }

  // Round 3 M3 (decision 1501; PALACE_RESPONSE_EXCHANGE_SUMMARY, log only): per rank the
  // candidate queries received and sent over the rounds and the local points, gathered
  // once; the root prints the spread of the received count and the most-loaded ranks with
  // their routing boxes (the union extent and the largest box extent): the hot ranks.
  void PrintCandidateExchangeSummary(long long int rounds, long long int received,
                                     long long int sent, long long int local_points) const
  {
    const std::array<long long int, 3> local_counts = {received, sent, local_points};
    std::vector<long long int> counts(3 * static_cast<std::size_t>(size));
    Mpi::Allgather(3, local_counts.data(), counts.data(), comm);
    if (!Mpi::Root(comm))
    {
      return;
    }
    long long int total_received = 0, total_sent = 0, total_points = 0;
    long long int min_received = std::numeric_limits<long long int>::max();
    for (int rank = 0; rank < size; rank++)
    {
      total_received += counts[3 * rank];
      total_sent += counts[3 * rank + 1];
      total_points += counts[3 * rank + 2];
      min_received = std::min(min_received, counts[3 * rank]);
    }
    std::vector<int> order(size);
    std::iota(order.begin(), order.end(), 0);
    const int top = std::min(size, 8);
    std::partial_sort(
        order.begin(), order.begin() + top, order.end(), [&](int a, int b)
        { return counts[3 * a] != counts[3 * b] ? counts[3 * a] > counts[3 * b] : a < b; });
    Mpi::Print(comm,
               " Point-locator candidate exchange (round 3 M3): {:d} round(s) of <= {:d} "
               "local points; {:d} local points, {:d} queries sent; received per rank "
               "min / mean / max {:d} / {:.1f} / {:d}\n",
               rounds, block_queries, total_points, total_sent, min_received,
               static_cast<double>(total_received) / size, counts[3 * order.front()]);
    for (int k = 0; k < top; k++)
    {
      const int rank = order[k];
      std::array<double, 3> union_min, union_max;
      union_min.fill(mfem::infinity());
      union_max.fill(-mfem::infinity());
      double largest_box = 0.0;
      const int rank_offset = rank * routing_box_count * routing_box_values;
      for (int box = 0; box < routing_box_count; box++)
      {
        const double *values =
            global_routing.data() + rank_offset + routing_box_values * box;
        if (!(values[0] <= values[3]))
        {
          continue;
        }
        for (int d = 0; d < 3; d++)
        {
          union_min[d] = std::min(union_min[d], values[d]);
          union_max[d] = std::max(union_max[d], values[3 + d]);
          largest_box = std::max(largest_box, values[3 + d] - values[d]);
        }
      }
      Mpi::Print(comm,
                 "  rank {:d}: received {:d}, sent {:d}, local points {:d}; routing boxes "
                 "[{:.6e}, {:.6e}] x [{:.6e}, {:.6e}] x [{:.6e}, {:.6e}], the largest "
                 "box extent {:.6e}\n",
                 rank, counts[3 * rank], counts[3 * rank + 1], counts[3 * rank + 2],
                 union_min[0], union_max[0], union_min[1], union_max[1], union_min[2],
                 union_max[2], largest_box);
    }
  }

  static int SetOffsets(const std::vector<int> &counts, std::vector<int> &offsets)
  {
    offsets.resize(counts.size());
    int total = 0;
    for (std::size_t i = 0; i < counts.size(); i++)
    {
      offsets[i] = total;
      total += counts[i];
    }
    return total;
  }

  static std::vector<int> ScaleCommunicationPlan(const std::vector<int> &values, int scale)
  {
    std::vector<int> result(values);
    for (auto &value : result)
    {
      value *= scale;
    }
    return result;
  }

  // The candidate exchange: every query point of the local list `points` (3 coordinates
  // each) is sent to the ranks whose routing boxes contain it within `tolerance`; the
  // candidate ranks answer with `answer_size` values per query (filled by `Answer` from
  // the received coordinates), gathered here per (point, candidate rank). One call = one
  // round of the blocked exchange: `points` is the round's slice. By cell
  // (each null where unused): `first_cells`, a slice point's cell that it learns (null: the
  // point has none): it goes to every rank whose routing boxes meet the cell; `cell_ranks`,
  // a slice point's cell's ranks (increasing): it goes to those whose boxes contain it.
  struct CandidateExchange
  {
    std::vector<int> send_counts, send_offsets;
    std::vector<int> query_indices;  // the slice's point of each packed query
    std::vector<double> answers;     // answer_size values per packed query
    long long int received = 0;      // the queries this rank answered
  };
  template <typename Answer>
  CandidateExchange Exchange(const std::array<double, 3> *points, std::size_t point_count,
                             double tolerance, int answer_size, Answer &&answer,
                             const std::array<double, 3> *const *first_cells = nullptr,
                             const std::vector<int> *const *cell_ranks = nullptr) const
  {
    // A slice point's candidate ranks, increasing, each given to `visit`.
    const auto for_each_candidate = [&](std::size_t point, auto &&visit)
    {
      if (cell_ranks)
      {
        for (const int candidate_rank : *cell_ranks[point])
        {
          if (RankContains(candidate_rank, points[point], tolerance))
          {
            visit(candidate_rank);
          }
        }
        return;
      }
      const std::array<double, 3> *cell = first_cells ? first_cells[point] : nullptr;
      for (int candidate_rank = 0; candidate_rank < size; candidate_rank++)
      {
        if (cell ? RankMeetsCell(candidate_rank, *cell)
                 : RankContains(candidate_rank, points[point], tolerance))
        {
          visit(candidate_rank);
        }
      }
    };
    CandidateExchange exchange;
    exchange.send_counts.assign(size, 0);
    for (std::size_t point = 0; point < point_count; point++)
    {
      for_each_candidate(point, [&](int candidate_rank)
                         { exchange.send_counts[candidate_rank]++; });
    }
    std::vector<int> receive_counts(size);
    const bool census = TakeFirstExchangeCensus(comm);
    if (census)
    {
      PrintResponseMemoryCensusOfRss(comm, "before the first point-locator Alltoall");
    }
    Mpi::Alltoall(1, exchange.send_counts.data(), receive_counts.data(), comm);
    const int plan_scale = std::max(dimension, answer_size);
    VerifyIntCommunicationPlan(exchange.send_counts, plan_scale, "point-locator send");
    VerifyIntCommunicationPlan(receive_counts, plan_scale, "point-locator receive");
    std::vector<int> receive_offsets;
    const int send_total = SetOffsets(exchange.send_counts, exchange.send_offsets);
    const int receive_total = SetOffsets(receive_counts, receive_offsets);
    exchange.received = receive_total;

    exchange.query_indices.resize(send_total);
    std::vector<double> send_coordinates(dimension * send_total);
    std::vector<int> cursor(exchange.send_offsets);
    for (std::size_t point = 0; point < point_count; point++)
    {
      for_each_candidate(point,
                         [&](int candidate_rank)
                         {
                           const int packed = cursor[candidate_rank]++;
                           exchange.query_indices[packed] = static_cast<int>(point);
                           for (int d = 0; d < dimension; d++)
                           {
                             send_coordinates[dimension * packed + d] = points[point][d];
                           }
                         });
    }
    const auto send_coordinate_counts =
        ScaleCommunicationPlan(exchange.send_counts, dimension);
    const auto send_coordinate_offsets =
        ScaleCommunicationPlan(exchange.send_offsets, dimension);
    const auto receive_coordinate_counts =
        ScaleCommunicationPlan(receive_counts, dimension);
    const auto receive_coordinate_offsets =
        ScaleCommunicationPlan(receive_offsets, dimension);
    std::vector<double> receive_coordinates(dimension * receive_total);
    Mpi::Alltoallv(send_coordinates.data(), send_coordinate_counts.data(),
                   send_coordinate_offsets.data(), receive_coordinates.data(),
                   receive_coordinate_counts.data(), receive_coordinate_offsets.data(),
                   comm);

    std::vector<double> receive_answers(answer_size * receive_total);
    std::string failure;  // this rank's search threw: told on every rank below
    try
    {
      answer(receive_coordinates, receive_total, receive_answers);
    }
    catch (const std::exception &e)
    {
      failure = e.what();
      failure = failure.empty() ? "an exception with no words" : failure;
    }
    catch (...)
    {
      failure = "an exception that is not a std::exception";
    }

    const auto send_answer_counts =
        ScaleCommunicationPlan(exchange.send_counts, answer_size);
    const auto send_answer_offsets =
        ScaleCommunicationPlan(exchange.send_offsets, answer_size);
    const auto receive_answer_counts = ScaleCommunicationPlan(receive_counts, answer_size);
    const auto receive_answer_offsets =
        ScaleCommunicationPlan(receive_offsets, answer_size);
    exchange.answers.resize(answer_size * send_total);
    Mpi::Alltoallv(receive_answers.data(), receive_answer_counts.data(),
                   receive_answer_offsets.data(), exchange.answers.data(),
                   send_answer_counts.data(), send_answer_offsets.data(), comm);
    if (census)
    {
      PrintResponseMemoryCensusOfRss(comm, "after the first point-locator Alltoallv");
    }
    // EVERY STOP ON EVERY RANK: the lowest rank whose search threw and its words (every
    // rank ran the exchange above to its end: nobody waits for an answer).
    const auto [failing, words] = LowestFailingRankWords(failure, comm);
    if (failing < size)
    {
      throw std::runtime_error(
          "point locator: the search of the queries received failed on "
          "rank " +
          std::to_string(failing) + ": " + words);
    }
    return exchange;
  }

public:
  // `image_decides`: ElementPointLocator's option of the same name (the identification v2
  // route's; null: the old route's). `cell_length`: the candidates' form (kCellsOff,
  // kCellLengthFromMesh or a finite positive length).
  DistributedPointLocator(mfem::ParMesh &mesh_, int dimension_, int block_queries_ = 0,
                          std::int64_t *image_decides = nullptr,
                          double cell_length_ = kCellsOff)
    : mesh(mesh_), dimension(dimension_), comm(mesh.GetComm()), size(Mpi::Size(comm)),
      block_queries(block_queries_ > 0 ? block_queries_
                                       : LocatorExchangeBlockQueries(mesh_.GetComm())),
      local(mesh, dimension, image_decides)
  {
    std::array<double, routing_box_count * routing_box_values> local_routing;
    for (int box = 0; box < routing_box_count; box++)
    {
      for (int d = 0; d < 3; d++)
      {
        local_routing[routing_box_values * box + d] = mfem::infinity();
        local_routing[routing_box_values * box + 3 + d] = -mfem::infinity();
      }
    }
    const auto routing_boxes = local.GetRoutingBoxes(routing_box_count);
    for (std::size_t box = 0; box < routing_boxes.size(); box++)
    {
      for (int d = 0; d < 3; d++)
      {
        local_routing[routing_box_values * box + d] = routing_boxes[box].min[d];
        local_routing[routing_box_values * box + 3 + d] = routing_boxes[box].max[d];
      }
    }
    global_routing.resize(size * local_routing.size());
    Mpi::Allgather(static_cast<int>(local_routing.size()), local_routing.data(),
                   global_routing.data(), comm);

    double coordinate_scale = local.CoordinateScale();
    Mpi::GlobalMax(1, &coordinate_scale, comm);
    box_tolerance =
        1.0e-11 * coordinate_scale +
        64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, coordinate_scale);

    fallback_margin = 0.01 * local.MaxElementExtent() + 1.0e-4;
    Mpi::GlobalMax(1, &fallback_margin, comm);

    MFEM_VERIFY(std::isfinite(cell_length_),
                "The point locator's cell length must be finite!");
    cell_length = cell_length_;
    if (cell_length_ == kCellLengthFromMesh)
    {
      double mean = local.MeanElementExtent();
      Mpi::GlobalMin(1, &mean, comm);
      cell_length = 4.0 * mean;
      cell_length = (std::isfinite(cell_length) && cell_length > 0.0) ? cell_length : 1.0;
    }
    if (cell_length > 0.0)
    {
      SetRankCells();
    }
  }

  // Locates the local list of points (byNODES: every x, then every y, then every z). With
  // `element_value`, the owner evaluates it on the owning element. `fallback` false (the
  // resolution census, ruling 1819 F2): a point no candidate rank finds stays unresolved
  // (no rank-local gslib search); every rank passes the same value. `largest_value` true
  // (the resolution census's owner rule, decision 1863; requires `element_value` and no
  // fallback): every candidate rank answers with the LARGEST value over ALL its local
  // elements containing the point, and the point keeps the largest answer over the ranks
  // (equal values: the lowest rank, then the lowest element): the value is that of the
  // largest container in the whole mesh, whatever the partition. The exchange is the same
  // (the same queries to the same candidate ranks, the same answer size).
  Result Locate(const mfem::Vector &xyz,
                const std::function<double(int element)> *element_value = nullptr,
                bool fallback = true, bool largest_value = false)
  {
    MFEM_VERIFY(xyz.Size() % dimension == 0, "Invalid point-coordinate array!");
    MFEM_VERIFY(!largest_value || (element_value && !fallback),
                "The largest-value owner rule requires an element value and no fallback!");
    const int point_count = xyz.Size() / dimension;
    std::vector<std::array<double, 3>> points(point_count);
    for (int point = 0; point < point_count; point++)
    {
      points[point].fill(0.0);
      for (int d = 0; d < dimension; d++)
      {
        points[point][d] = xyz(d * point_count + point);
      }
    }

    Result result;
    result.owners.assign(point_count, size);
    result.elements.assign(point_count, -1);
    result.references.assign(dimension * point_count, 0.0);
    result.owner_values.assign(element_value ? point_count : 0, 0.0);
    result.border_distances.assign(point_count, -1.0);
    const int value_size = element_value ? 1 : 0;

    // The answer of a candidate rank: the local element (-1 when not found), the reference
    // coordinates and the optional element value; while a cell is learned (`learning`: the
    // first pass by cell, every rank in the same round) one more value: 1 where one of this
    // rank's element boxes meets the point's cell.
    const int answer_size = 1 + dimension + value_size;
    bool learning = false;
    int answer_stride = answer_size;
    auto candidate_answer =
        [&](const std::vector<double> &coordinates, int count, std::vector<double> &answers)
    {
      std::vector<int> candidates;
      for (int i = 0; i < count; i++)
      {
        std::array<double, 3> coordinate{};
        for (int d = 0; d < dimension; d++)
        {
          coordinate[d] = coordinates[dimension * i + d];
        }
        int element = -1;
        mfem::IntegrationPoint reference;
        double *answer = answers.data() + answer_stride * i;
        if (learning)
        {
          std::array<double, 3> cell;
          answer[answer_size] = (CellOf(coordinate, cell) &&
                                 local.BoxesMeetCell(cell, cell_length, box_tolerance))
                                    ? 1.0
                                    : 0.0;
        }
        if (largest_value)
        {
          double value = 0.0;
          if (local.FindLargest(coordinate, box_tolerance, *element_value, element, value,
                                reference, candidates))
          {
            reference.Get(answer + 1, dimension);
            answer[1 + dimension] = value;
          }
        }
        else if (local.Find(coordinate, box_tolerance, element, reference, candidates))
        {
          reference.Get(answer + 1, dimension);
          if (element_value)
          {
            answer[1 + dimension] = (*element_value)(element);
          }
        }
        answer[0] = element;
      }
    };
    // THE CANDIDATES BY CELL: the points in TWO PASSES of the rounds below: first the
    // points that learn a cell (its first point in this call; a point with no cell), then
    // every other point, to the ranks of its cell that said yes (cell_ranks: one entry a
    // distinct cell of this call's points, the ranks increasing). Without cells: one pass.
    const bool by_cell = cell_length > 0.0;
    std::unordered_map<std::array<double, 3>, std::vector<int>, CellHash> cell_ranks;
    std::array<std::vector<std::array<double, 3>>, 2> pass_points;
    std::array<std::vector<int>, 2> pass_place;              // each one's place in `points`
    std::vector<const std::array<double, 3> *> first_cells;  // the first pass's cells
    std::vector<std::vector<int> *> learns;                  // their entries
    std::vector<const std::vector<int> *> later_cells;       // the second pass's entries
    for (int point = 0; by_cell && point < point_count; point++)
    {
      std::array<double, 3> cell;
      const bool has_cell = CellOf(points[point], cell);
      const auto [entry, first] =
          has_cell ? cell_ranks.try_emplace(cell) : std::make_pair(cell_ranks.end(), true);
      const int pass = first ? 0 : 1;
      pass_points[pass].push_back(points[point]);
      pass_place[pass].push_back(point);
      if (first)
      {
        first_cells.push_back(has_cell ? &entry->first : nullptr);
        learns.push_back(has_cell ? &entry->second : nullptr);
      }
      else
      {
        later_cells.push_back(&entry->second);
      }
    }
    // Round 3 M1 (decision 1501): the local points in rounds of at most block_queries (the
    // round count collective); every query of a point travels in its round, so the
    // selection below sees the same answers in the same candidate-rank order. By cell the
    // first pass's rounds come first, then the second's (each count collective).
    const std::vector<std::array<double, 3>> &first_list =
        by_cell ? pass_points[0] : points;
    const long long int first_rounds =
        LocatorExchangeRounds(first_list.size(), block_queries, comm);
    const long long int rounds =
        first_rounds +
        (by_cell ? LocatorExchangeRounds(pass_points[1].size(), block_queries, comm) : 0);
    long long int received = 0;
    for (long long int round = 0; round < rounds; round++)
    {
      const int pass = (round < first_rounds) ? 0 : 1;
      const std::vector<std::array<double, 3>> &list = pass ? pass_points[1] : first_list;
      const long long int pass_round = round - (pass ? first_rounds : 0);
      learning = by_cell && pass == 0;
      answer_stride = answer_size + (learning ? 1 : 0);
      const std::size_t round_begin =
          std::min(list.size(), static_cast<std::size_t>(pass_round) *
                                    static_cast<std::size_t>(block_queries));
      const std::size_t round_end =
          std::min(list.size(), round_begin + static_cast<std::size_t>(block_queries));
      const auto exchange = Exchange(list.data() + round_begin, round_end - round_begin,
                                     box_tolerance, answer_stride, candidate_answer,
                                     learning ? first_cells.data() + round_begin : nullptr,
                                     pass ? later_cells.data() + round_begin : nullptr);
      result.candidate_queries += static_cast<long long int>(exchange.query_indices.size());
      received += exchange.received;
      for (int candidate_rank = 0; candidate_rank < size; candidate_rank++)
      {
        const int begin = exchange.send_offsets[candidate_rank];
        const int end = begin + exchange.send_counts[candidate_rank];
        for (int packed = begin; packed < end; packed++)
        {
          const double *answer = exchange.answers.data() + answer_stride * packed;
          const std::size_t slot = round_begin + exchange.query_indices[packed];
          if (learning && learns[slot] && answer[answer_size] != 0.0)
          {
            learns[slot]->push_back(candidate_rank);  // increasing: this loop's order
          }
          const int element = static_cast<int>(answer[0]);
          if (element < 0)
          {
            continue;
          }
          const int point = by_cell ? pass_place[pass][slot] : static_cast<int>(slot);
          // The lowest rank, then the lowest element; with `largest_value` the largest
          // answer first (equal answers: that same order).
          const bool earlier =
              candidate_rank < result.owners[point] ||
              (candidate_rank == result.owners[point] && element < result.elements[point]);
          const bool replace =
              largest_value
                  ? (result.owners[point] == size ||
                     answer[1 + dimension] > result.owner_values[point] ||
                     (answer[1 + dimension] == result.owner_values[point] && earlier))
                  : earlier;
          if (!replace)
          {
            continue;
          }
          result.owners[point] = candidate_rank;
          result.elements[point] = element;
          std::copy_n(answer + 1, dimension, result.references.data() + dimension * point);
          if (element_value)
          {
            result.owner_values[point] = answer[1 + dimension];
          }
        }
      }
    }
    if (ResponseExchangeSummaryEnabled(comm))
    {
      PrintCandidateExchangeSummary(rounds, received, result.candidate_queries,
                                    static_cast<long long int>(points.size()));
    }

    if (!fallback)
    {
      return result;
    }
    std::vector<int> fallback_indices;
    for (int point = 0; point < point_count; point++)
    {
      if (result.owners[point] == size)
      {
        fallback_indices.push_back(point);
      }
    }
    result.fallback_queries = static_cast<long long int>(fallback_indices.size());
    int fallback_count = static_cast<int>(fallback_indices.size());
    Mpi::GlobalSum(1, &fallback_count, comm);
    if (fallback_count == 0)
    {
      return result;
    }
    Mpi::Warning(comm,
                 "Distributed point location could not resolve {:d} points in the local "
                 "meshes of their candidate ranks; searching them with a rank-local "
                 "FindPointsGSLIB!\n",
                 fallback_count);

    // Every candidate rank (its routing boxes within its own fallback margin) searches the
    // unresolved points in its local mesh with gslib; the answer carries gslib's code
    // (0 inside, 1 on a border within the tolerance, 2 not found), the local element, the
    // squared distance, the reference coordinates and the optional element value. The
    // owner is chosen as gslib's global search does: an inside point before a border one,
    // then the smaller distance, then the lower rank.
    std::vector<std::array<double, 3>> fallback_points(fallback_indices.size());
    for (std::size_t i = 0; i < fallback_indices.size(); i++)
    {
      fallback_points[i] = points[fallback_indices[i]];
    }
    const int fallback_answer_size = 3 + dimension + value_size;
    auto fallback_answer =
        [&](const std::vector<double> &coordinates, int count, std::vector<double> &answers)
    {
      for (int i = 0; i < count; i++)
      {
        double *answer = answers.data() + fallback_answer_size * i;
        answer[0] = 2.0;
        answer[1] = -1.0;
        answer[2] = mfem::infinity();
      }
      if (count == 0)
      {
        return;
      }
#if defined(MFEM_USE_GSLIB)
      mfem::Vector fallback_xyz(dimension * count);
      for (int i = 0; i < count; i++)
      {
        for (int d = 0; d < dimension; d++)
        {
          fallback_xyz(d * count + i) = coordinates[dimension * i + d];
        }
      }
      mfem::FindPointsGSLIB finder(MPI_COMM_SELF);
      finder.Setup(mesh, 0.01, 1.0e-12, 256);
      finder.FindPoints(fallback_xyz, mfem::Ordering::byNODES);
      const auto &reference = finder.GetReferencePosition();
      for (int i = 0; i < count; i++)
      {
        if (finder.GetCode()[i] == 2)
        {
          continue;
        }
        double *answer = answers.data() + fallback_answer_size * i;
        const int element = static_cast<int>(finder.GetElem()[i]);
        answer[0] = finder.GetCode()[i];
        answer[1] = element;
        answer[2] = finder.GetDist()(i);
        for (int d = 0; d < dimension; d++)
        {
          answer[3 + d] = reference(dimension * i + d);
        }
        if (element_value)
        {
          answer[3 + dimension] = (*element_value)(element);
        }
      }
#else
      MFEM_ABORT("Rank-local point location fallback requires MFEM_USE_GSLIB!");
#endif
    };
    std::vector<double> best_code(fallback_indices.size(), 2.0);
    std::vector<double> best_distance(fallback_indices.size(), mfem::infinity());
    // Round 3 M1: the unresolved points in rounds as above (gslib locates each point of a
    // round independently with the same Setup, so every answer is the unblocked one).
    const long long int fallback_rounds =
        LocatorExchangeRounds(fallback_points.size(), block_queries, comm);
    for (long long int round = 0; round < fallback_rounds; round++)
    {
      const std::size_t round_begin =
          std::min(fallback_points.size(), static_cast<std::size_t>(round) *
                                               static_cast<std::size_t>(block_queries));
      const std::size_t round_end = std::min(
          fallback_points.size(), round_begin + static_cast<std::size_t>(block_queries));
      const auto fallback =
          Exchange(fallback_points.data() + round_begin, round_end - round_begin,
                   box_tolerance + fallback_margin, fallback_answer_size, fallback_answer);
      for (int candidate_rank = 0; candidate_rank < size; candidate_rank++)
      {
        const int begin = fallback.send_offsets[candidate_rank];
        const int end = begin + fallback.send_counts[candidate_rank];
        for (int packed = begin; packed < end; packed++)
        {
          const double *answer = fallback.answers.data() + fallback_answer_size * packed;
          if (answer[0] == 2.0)
          {
            continue;
          }
          const int i = static_cast<int>(round_begin) + fallback.query_indices[packed];
          if (answer[0] > best_code[i] ||
              (answer[0] == best_code[i] && answer[2] >= best_distance[i]))
          {
            continue;
          }
          best_code[i] = answer[0];
          best_distance[i] = answer[2];
          const int point = fallback_indices[i];
          result.owners[point] = candidate_rank;
          result.elements[point] = static_cast<int>(answer[1]);
          std::copy_n(answer + 3, dimension, result.references.data() + dimension * point);
          if (element_value)
          {
            result.owner_values[point] = answer[3 + dimension];
          }
        }
      }
    }
    // gslib's distance is the squared one (findpts' dist2).
    for (std::size_t i = 0; i < fallback_indices.size(); i++)
    {
      if (best_code[i] == 1.0)
      {
        result.border_distances[fallback_indices[i]] = std::sqrt(best_distance[i]);
      }
    }
    return result;
  }

  // Decision 2180: every element of the mesh is a first-order simplex. Collective.
  bool FirstOrderSimplexMesh() const
  {
    bool first_order_simplex = local.FirstOrderSimplexElements();
    Mpi::GlobalAnd(1, &first_order_simplex, comm);
    return first_order_simplex;
  }

  // Decision 2204: the mesh is first order (not curved). Collective.
  bool FirstOrderMesh() const
  {
    bool first_order = local.FirstOrderElements();
    Mpi::GlobalAnd(1, &first_order, comm);
    return first_order;
  }

  // Decision 2156: the distance from each point (the same list on every rank) to the meshed
  // domain within its search radius (infinity beyond): the minimum over the ranks of
  // ElementPointLocator::DistanceToElements. Collective.
  std::vector<double> DistancesToMesh(const std::vector<std::array<double, 3>> &points,
                                      const std::vector<double> &search_radii) const
  {
    MFEM_VERIFY(points.size() == search_radii.size(),
                "One search radius per point is required!");
    std::vector<double> distances(points.size(), mfem::infinity());
    for (std::size_t i = 0; i < points.size(); i++)
    {
      distances[i] = local.DistanceToElements(points[i], search_radii[i]);
    }
    if (!distances.empty())
    {
      Mpi::GlobalMin(static_cast<int>(distances.size()), distances.data(), comm);
    }
    return distances;
  }
};

struct MaxwellLineCoverage
{
  std::vector<std::pair<double, double>> intervals;
  int closed_crack_count = 0;
  double max_closed_crack = 0.0;  // Mesh units.
  // Pieces integrated from the in-face intervals (no exact interval covers them).
  int in_face_count = 0;
  double in_face_length = 0.0;  // Mesh units.
};
// `element_diameters` / `in_face_diameters` parallel the intervals (empty = no local
// element scale: the floating-point tolerance alone). H14a (hardening-2 DESIGN; idfix
// DESIGN section 7; decision 1074): with `uncovered` given, a piece no intersection covers
// beyond the crack tolerance is REPORTED there (MaxwellLineUncovered above: the former
// abort's text, the gap and the tolerance; the line's resolution stops at that piece)
// instead of aborting, so that the operator can exclude the patch (MaxwellPatchExcluded);
// without it the abort stands.
MaxwellLineCoverage ResolveMaxwellLineCoverage(
    std::vector<std::pair<double, double>> element_intervals,
    std::vector<std::pair<double, double>> in_face_intervals, double line_length,
    double coordinate_scale, int line_index, const std::array<double, 3> &begin,
    const std::array<double, 3> &end, const std::vector<double> &element_diameters = {},
    const std::vector<double> &in_face_diameters = {},
    MaxwellLineUncovered *uncovered = nullptr);

}  // namespace palace

// CellIndex and BoxMeetsCell need the division and the floor rounded as IEEE 754 says: a
// fast-math build (which may take x / h as x times 1 / h) is refused.
#if defined(__FAST_MATH__)
#error "The point locator's cells need IEEE division and floor: compile without -ffast-math"
#endif

#endif  // PALACE_MODELS_SURFACE_RESPONSE_LOCATOR_HPP
