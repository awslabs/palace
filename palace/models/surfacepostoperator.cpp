// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "surfacepostoperator.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/interfacegram.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "models/strattonchu.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/edgedistance.hpp"
#include "utils/geodata.hpp"
#include "utils/interfaceownership.hpp"
#include "utils/interfaceregion.hpp"
#include "utils/iodata.hpp"
#include "utils/metaledge.hpp"
#include "utils/ownershipquadrature.hpp"
#include "utils/prettyprint.hpp"
#include "utils/timer.hpp"

namespace palace
{

using namespace std::complex_literals;

namespace
{

bool IsSupportedSurfaceFunctionalDimension(const mfem::ParMesh &mesh)
{
  return (mesh.Dimension() == 2 && mesh.SpaceDimension() == 2) ||
         (mesh.Dimension() == 3 && mesh.SpaceDimension() == 3);
}

bool IsSupportedSurfaceFluxDimension(const mfem::ParMesh &mesh)
{
  // The libCEED surface-flux kernels currently implement 3D surface integrals. 2D line
  // flux semantics remain on the legacy path explicitly rather than by silent invalid
  // fallback.
  return mesh.Dimension() == 3 && mesh.SpaceDimension() == 3;
}

void RequireCeedSurfaceFunctional(const SurfaceFunctional *func, const std::string &what)
{
  MFEM_VERIFY(func && func->IsValid(), "libCEED postprocessing was expected for " + what +
                                           ", but SurfaceFunctional could not assemble!");
}

template <typename T>
mfem::Array<int> SetUpBoundaryProperties(const T &data,
                                         const mfem::Array<int> &bdr_attr_marker)
{
  mfem::Array<int> attr_list;
  attr_list.Reserve(static_cast<int>(data.attributes.size()));
  std::set<int> bdr_warn_list;
  for (auto attr : data.attributes)
  {
    // MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max,
    //             "Boundary postprocessing attribute tags must be non-negative and "
    //             "correspond to attributes in the mesh!");
    // MFEM_VERIFY(bdr_attr_marker[attr - 1],
    //             "Unknown boundary postprocessing attribute " << attr << "!");
    if (attr <= 0 || attr > bdr_attr_marker.Size() || !bdr_attr_marker[attr - 1])
    {
      bdr_warn_list.insert(attr);
    }
    else
    {
      attr_list.Append(attr);
    }
  }
  if (!bdr_warn_list.empty())
  {
    Mpi::Print("\n");
    Mpi::Warning(
        "Unknown boundary postprocessing attributes!\nSolver will just ignore them!");
    utils::PrettyPrint(bdr_warn_list, "Boundary attribute list:");
    Mpi::Print("\n");
  }
  return attr_list;
}

double EdgeDistanceWindowWeight(double distance, double distance_min, double distance_max,
                                double smoothing)
{
  return std::max(0.0, EdgeDistanceOutsideWeight(distance, distance_min, smoothing) -
                           EdgeDistanceOutsideWeight(distance, distance_max, smoothing));
}

// The cached path's weights, out of line: a call boundary that once rounded each weight
// before the filtered loops' sums; EdgeDistanceOutsideWeight's fixed form no longer needs
// it.
[[gnu::noinline]] double OwnedSampleOutsideWeight(double distance, double radius,
                                                  double smoothing)
{
  return EdgeDistanceOutsideWeight(distance, radius, smoothing);
}

// The cached local-edge products, out of line: the filtered loop rounds each product before
// adding it (no fused multiply-add there); a fused one changes the last bit.
[[gnu::noinline]] double OwnedSampleProduct(double a, double b)
{
  return a * b;
}

double OwnedSampleWindowWeight(double distance, double distance_min, double distance_max,
                               double smoothing)
{
  return std::max(0.0, OwnedSampleOutsideWeight(distance, distance_min, smoothing) -
                           OwnedSampleOutsideWeight(distance, distance_max, smoothing));
}

// Physical quadrature weight of a point, including the revolution measure 2 pi x of an
// axisymmetric (r, z) mesh (config::ModelData::axisymmetric).
double PhysicalQuadratureWeight(mfem::ElementTransformation &T,
                                const mfem::IntegrationPoint &ip, bool axisymmetric)
{
  double weight = ip.weight * T.Weight();
  if (axisymmetric)
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    weight *= 2.0 * M_PI * point[0];
  }
  return weight;
}

// Wraps a coefficient with the revolution measure 2 pi x for MFEM integrators on an
// axisymmetric (r, z) mesh.
class AxisymmetricMeasureCoefficient : public mfem::Coefficient
{
private:
  mfem::Coefficient &coefficient;

public:
  AxisymmetricMeasureCoefficient(mfem::Coefficient &coefficient) : coefficient(coefficient)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    return 2.0 * M_PI * point[0] * coefficient.Eval(T, ip);
  }
};

class OwnershipCoefficient : public mfem::Coefficient
{
private:
  std::unique_ptr<mfem::Coefficient> coefficient;
  std::shared_ptr<const InterfaceOwnershipPartition> ownership;
  int slot;

public:
  OwnershipCoefficient(std::unique_ptr<mfem::Coefficient> coefficient_,
                       std::shared_ptr<const InterfaceOwnershipPartition> ownership_,
                       int slot_)
    : coefficient(std::move(coefficient_)), ownership(std::move(ownership_)), slot(slot_)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    return ownership->SelectSlot(point) == slot ? coefficient->Eval(T, ip) : 0.0;
  }
};

// The quadrature-level spatial filter of an interface entry (decision 352 follow-up (2)):
// the coefficient inside the region, zero outside.
class RegionCoefficient : public mfem::Coefficient
{
private:
  std::unique_ptr<mfem::Coefficient> coefficient;
  std::shared_ptr<const InterfaceRegion> region;

public:
  RegionCoefficient(std::unique_ptr<mfem::Coefficient> coefficient_,
                    std::shared_ptr<const InterfaceRegion> region_)
    : coefficient(std::move(coefficient_)), region(std::move(region_))
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    return region->Contains(point) ? coefficient->Eval(T, ip) : 0.0;
  }
};

class EdgeDistanceCoefficient : public mfem::Coefficient
{
private:
  mfem::Coefficient &coefficient;
  const EdgeDistanceTree &edge_distance_tree;
  const double distance_min;
  const double distance_max;
  const double smoothing;

public:
  EdgeDistanceCoefficient(mfem::Coefficient &coefficient,
                          const EdgeDistanceTree &edge_distance_tree, double distance_min,
                          double distance_max, double smoothing)
    : coefficient(coefficient), edge_distance_tree(edge_distance_tree),
      distance_min(distance_min), distance_max(distance_max), smoothing(smoothing)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    const double distance = std::sqrt(edge_distance_tree.DistanceSquared(point));
    return EdgeDistanceWindowWeight(distance, distance_min, distance_max, smoothing) *
           coefficient.Eval(T, ip);
  }
};

// The uncovered intervals of one interface's edge-distance tree (decision 394 F2): per tree
// segment, the closed foot-parameter intervals [a, b] (from the segment's first end) of the
// uncovered portions lying on it, each with its type index into `types`.
// Rulings 1714 / 1715: the end census of one list (and, with `snap`, the served claims'
// round-off-short ends moved to exactly 0 / L). `ends` maps (segment, end 0 | 1) to a mask:
// 1 round-off short, 2 near, 4 (ruling 1731; set only where a round-off-short end of a
// list sharing this check lies) an UNSNAPPED portion of this list has its clamped foot at
// exactly that segment end (the list holds the vertex without the snap).
struct ClaimEndCheck
{
  double radius = 0.0;
  bool snap = false;
  std::map<std::pair<std::size_t, int>, int> ends;
  SurfacePostOperator::InterfaceCoveragePartition::EndCensus census;
};

// Where UncoveredEdgeIntervals locates its portions: the root's whole tree, broadcast over
// `comm` (the other ranks' trees are trimmed), counted in `tally`.
struct EdgeLocating
{
  MPI_Comm comm;
  SurfacePostOperator::EdgeLocateTally *tally;
};

struct UncoveredEdgeIntervals
{
  struct Interval
  {
    double a = 0.0, b = 0.0;
    int type = -1;
  };
  std::map<std::size_t, std::vector<Interval>> by_segment;
  std::vector<std::string> types;

  UncoveredEdgeIntervals(const EdgeLocating &locating, const EdgeDistanceTree &tree,
                         SurfacePostOperator::PerimeterPortionView portions,
                         double tolerance, ClaimEndCheck *check = nullptr)
  {
    // A portion on this interface's perimeter: its midpoint's tree segment, the segment's
    // length and the clamped foot parameters (from the segment's first end) of its two
    // ends with their distances off the segment.
    struct Located
    {
      bool on_tree = false;
      std::size_t segment = 0;
      double length = 0.0, a0 = 0.0, a1 = 0.0, off0 = 0.0, off1 = 0.0;
      mesh::BoundaryEdgeSegment ends{};
    };
    auto Locate = [&](std::size_t i)
    {
      Located located;
      const auto &portion_p0 = portions.P0(i), &portion_p1 = portions.P1(i);
      mfem::Vector midpoint(3), p0(3), p1(3);
      for (int d = 0; d < 3; d++)
      {
        p0(d) = portion_p0[d];
        p1(d) = portion_p1[d];
        midpoint(d) = 0.5 * (portion_p0[d] + portion_p1[d]);
      }
      const auto nearest = tree.Nearest(midpoint);
      if (std::sqrt(nearest.distance_squared) > tolerance)
      {
        return located;  // not on this interface's perimeter (another plane)
      }
      const auto &segment = tree.GetSegment(nearest.segment);
      mfem::Vector origin(3), chord(3);
      for (int d = 0; d < 3; d++)
      {
        origin(d) = segment.p0[d];
        chord(d) = segment.p1[d] - segment.p0[d];
      }
      const double length2 = chord * chord;
      MFEM_VERIFY(length2 > 0.0, "An edge-distance tree segment has zero length!");
      const double length = std::sqrt(length2);
      auto Foot = [&](const mfem::Vector &q)
      {
        mfem::Vector r(q);
        r -= origin;
        const double t = (r * chord) / length2;
        mfem::Vector residual(r);
        residual.Add(-t, chord);
        return std::make_pair(std::clamp(t, 0.0, 1.0) * length, residual.Norml2());
      };
      located.on_tree = true;
      located.segment = nearest.segment;
      located.length = length;
      located.ends = segment;
      std::tie(located.a0, located.off0) = Foot(p0);
      std::tie(located.a1, located.off1) = Foot(p1);
      return located;
    };
    // The root locates every portion on its whole tree (another rank's trimmed tree answers
    // the points of its own elements only) and broadcasts the records: every rank then
    // forms the same intervals, types and checks as when each located them itself.
    std::vector<Located> records(portions.Size());
    if (Mpi::Root(locating.comm))
    {
      for (std::size_t i = 0; i < records.size(); i++)
      {
        records[i] = Locate(i);
      }
    }
    const std::size_t bytes = records.size() * sizeof(Located);
    Mpi::BroadcastLarge(static_cast<std::int64_t>(bytes),
                        reinterpret_cast<char *>(records.data()), 0, locating.comm);
    locating.tally->lists++;
    locating.tally->portions += records.size();
    locating.tally->bytes += bytes;
    locating.tally->largest = std::max(locating.tally->largest, records.size());
    bool short_inside = false;
    std::unordered_map<std::string, int> type_index;
    for (std::size_t i = 0; i < portions.Size(); i++)
    {
      const auto &portion_p0 = portions.P0(i), &portion_p1 = portions.P1(i);
      const std::string &portion_type = portions.Label(i);
      const Located &located = records[i];
      if (!located.on_tree)
      {
        continue;
      }
      const auto &segment = located.ends;
      const double length = located.length, a0 = located.a0, a1 = located.a1;
      MFEM_VERIFY(located.off0 <= tolerance && located.off1 <= tolerance,
                  "An uncovered perimeter portion of feature "
                      << portions.Feature(i) << " (" << portion_type
                      << ") lies within the tolerance of a perimeter segment at its "
                         "midpoint but not at its ends (ends "
                      << located.off0 << " / " << located.off1
                      << " off the segment): the identification's perimeter differs from "
                         "the postprocessing perimeter!");
      // The first-seen order of the labels (a hash lookup: ruling 2251's per-claim labels
      // are one per portion).
      const auto [type, inserted] =
          type_index.emplace(portion_type, static_cast<int>(types.size()));
      if (inserted)
      {
        types.push_back(portion_type);
      }
      double e0 = a0, e1 = a1;
      if (check)
      {
        for (int k = 0; k < 2; k++)
        {
          for (int j = 0; j < 2; j++)
          {
            const auto [match, distance] = SurfacePostOperator::ClassifyClaimEnd(
                k == 0 ? portion_p0 : portion_p1, j == 0 ? segment.p0 : segment.p1,
                check->radius);
            auto &census = check->census;
            if (match == SurfacePostOperator::ClaimEndMatch::ROUNDOFF)
            {
              // Ruling 1731: the direction, on the clamped foot before any snap.
              if ((k == 0 ? a0 : a1) == (j == 0 ? 0.0 : length))
              {
                census.roundoff_beyond_count++;
                census.roundoff_beyond_distance =
                    std::max(census.roundoff_beyond_distance, distance);
                continue;
              }
              census.roundoff_count++;
              census.roundoff_distance = std::max(census.roundoff_distance, distance);
              check->ends[{located.segment, j}] |= 1;
              short_inside = true;
              if (check->snap)
              {
                (k == 0 ? e0 : e1) = j == 0 ? 0.0 : length;
              }
            }
            else if (match == SurfacePostOperator::ClaimEndMatch::NEAR)
            {
              census.near_count++;
              census.near_distance = std::max(census.near_distance, distance);
              check->ends[{located.segment, j}] |= 2;
            }
          }
        }
      }
      by_segment[located.segment].push_back(
          {std::min(e0, e1), std::max(e0, e1), type->second});
    }
    // Ruling 1731: bit 4 at the round-off-short ends this list also reaches unsnapped (a
    // second pass, so that the order of the portions does not matter; nothing is stored
    // for the other ends).
    if (check && (short_inside ||
                  std::any_of(check->ends.begin(), check->ends.end(),
                              [](const auto &end) { return (end.second & 1) != 0; })))
    {
      for (std::size_t i = 0; i < portions.Size(); i++)
      {
        const Located &located = records[i];
        if (!located.on_tree)
        {
          continue;
        }
        for (int j = 0; j < 2; j++)
        {
          const double segment_end = j == 0 ? 0.0 : located.length;
          const auto found = check->ends.find({located.segment, j});
          if (found != check->ends.end() && (found->second & 1) &&
              (located.a0 == segment_end || located.a1 == segment_end))
          {
            found->second |= 4;
          }
        }
      }
    }
  }
};

// The within-R energy density of the quadrature points whose nearest perimeter point lies
// on an uncovered portion of the given type (every type when `type` < 0): the complement
// of EdgeDistanceCoefficient's outside window times the coefficient, restricted by the
// foot test above.
class UncoveredEdgeCoefficient : public mfem::Coefficient
{
private:
  mfem::Coefficient &coefficient;
  const EdgeDistanceTree &edge_distance_tree;
  const UncoveredEdgeIntervals &intervals;
  const double radius;
  const double smoothing;
  const int type;

public:
  UncoveredEdgeCoefficient(mfem::Coefficient &coefficient,
                           const EdgeDistanceTree &edge_distance_tree,
                           const UncoveredEdgeIntervals &intervals, double radius,
                           double smoothing, int type)
    : coefficient(coefficient), edge_distance_tree(edge_distance_tree),
      intervals(intervals), radius(radius), smoothing(smoothing), type(type)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    const auto nearest = edge_distance_tree.Nearest(point);
    const double within = 1.0 - EdgeDistanceOutsideWeight(
                                    std::sqrt(nearest.distance_squared), radius, smoothing);
    if (within <= 0.0)
    {
      return 0.0;
    }
    const auto it = intervals.by_segment.find(nearest.segment);
    if (it == intervals.by_segment.end())
    {
      return 0.0;
    }
    const auto &segment = edge_distance_tree.GetSegment(nearest.segment);
    double length2 = 0.0, projection = 0.0;
    for (int d = 0; d < point.Size(); d++)
    {
      const double chord = segment.p1[d] - segment.p0[d];
      length2 += chord * chord;
      projection += (point(d) - segment.p0[d]) * chord;
    }
    const double foot = std::clamp(projection / length2, 0.0, 1.0) * std::sqrt(length2);
    for (const auto &interval : it->second)
    {
      if (foot >= interval.a && foot <= interval.b && (type < 0 || interval.type == type))
      {
        return within * coefficient.Eval(T, ip);
      }
    }
    return 0.0;
  }
};

}  // namespace

namespace
{

// PatchEnergy (decision 922 B-1; the 851 (C) export): the exact partition of one
// interface's perimeter into elementary pieces, each labelled by the UNION of the labels of
// the portions covering it (labels are '+'-joined "m<idx>" tokens; the union is the
// ascending token set). Pieces are the sub-intervals between consecutive distinct interval
// ends on a tree segment; a piece is labelled by the portions containing its midpoint
// (closed intervals), so overlapping portions of different labels yield a shared piece
// instead of a double count.
struct PartitionedEdgePieces
{
  struct Piece
  {
    double a = 0.0, b = 0.0;
    int group = -1;
  };
  std::map<std::size_t, std::vector<Piece>> by_segment;  // ascending, non-overlapping
  std::vector<std::string> groups;

  PartitionedEdgePieces(const UncoveredEdgeIntervals &intervals)
  {
    auto Tokens = [](const std::string &label)
    {
      std::set<std::string> tokens;
      std::size_t begin = 0;
      while (begin <= label.size())
      {
        const auto end = label.find('+', begin);
        tokens.insert(label.substr(begin, end == std::string::npos ? std::string::npos
                                                                   : end - begin));
        if (end == std::string::npos)
        {
          break;
        }
        begin = end + 1;
      }
      return tokens;
    };
    auto Model = [](const std::string &token)
    { return token.size() > 1 && token[0] == 'm' ? std::stoi(token.substr(1)) : -1; };
    for (const auto &[segment, list] : intervals.by_segment)
    {
      std::vector<double> ends;
      for (const auto &interval : list)
      {
        ends.push_back(interval.a);
        ends.push_back(interval.b);
      }
      std::sort(ends.begin(), ends.end());
      ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
      auto &pieces = by_segment[segment];
      for (std::size_t i = 0; i + 1 < ends.size(); i++)
      {
        const double midpoint = 0.5 * (ends[i] + ends[i + 1]);
        std::set<std::string> tokens;
        for (const auto &interval : list)
        {
          if (midpoint >= interval.a && midpoint <= interval.b)
          {
            const auto portion_tokens = Tokens(intervals.types[interval.type]);
            tokens.insert(portion_tokens.begin(), portion_tokens.end());
          }
        }
        if (tokens.empty())
        {
          continue;
        }
        std::vector<std::string> ordered(tokens.begin(), tokens.end());
        std::sort(ordered.begin(), ordered.end(),
                  [&](const auto &x, const auto &y) { return Model(x) < Model(y); });
        std::string label;
        for (const auto &token : ordered)
        {
          label += (label.empty() ? "" : "+") + token;
        }
        auto group = std::find(groups.begin(), groups.end(), label);
        if (group == groups.end())
        {
          groups.push_back(label);
          group = std::prev(groups.end());
        }
        pieces.push_back({ends[i], ends[i + 1], static_cast<int>(group - groups.begin())});
      }
    }
  }
};

// The within-R energy density of the quadrature points whose nearest perimeter foot lies
// on a piece of the requested group (`group` = the groups' size: on NO piece, the unclaimed
// within-R remainder). Pieces are half-open [a, b); the last piece of a segment is closed.
class PartitionedEdgeCoefficient : public mfem::Coefficient
{
private:
  mfem::Coefficient &coefficient;
  const EdgeDistanceTree &edge_distance_tree;
  const PartitionedEdgePieces &pieces;
  const double radius;
  const double smoothing;
  const int group;

public:
  PartitionedEdgeCoefficient(mfem::Coefficient &coefficient,
                             const EdgeDistanceTree &edge_distance_tree,
                             const PartitionedEdgePieces &pieces, double radius,
                             double smoothing, int group)
    : coefficient(coefficient), edge_distance_tree(edge_distance_tree), pieces(pieces),
      radius(radius), smoothing(smoothing), group(group)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    const auto nearest = edge_distance_tree.Nearest(point);
    const double within = 1.0 - EdgeDistanceOutsideWeight(
                                    std::sqrt(nearest.distance_squared), radius, smoothing);
    if (within <= 0.0)
    {
      return 0.0;
    }
    int found = static_cast<int>(pieces.groups.size());
    const auto it = pieces.by_segment.find(nearest.segment);
    if (it != pieces.by_segment.end() && !it->second.empty())
    {
      const auto &segment = edge_distance_tree.GetSegment(nearest.segment);
      double length2 = 0.0, projection = 0.0;
      for (int d = 0; d < point.Size(); d++)
      {
        const double chord = segment.p1[d] - segment.p0[d];
        length2 += chord * chord;
        projection += (point(d) - segment.p0[d]) * chord;
      }
      const double foot = std::clamp(projection / length2, 0.0, 1.0) * std::sqrt(length2);
      const auto &list = it->second;
      auto piece = std::upper_bound(list.begin(), list.end(), foot,
                                    [](double x, const auto &p) { return x < p.a; });
      if (piece != list.begin())
      {
        piece = std::prev(piece);
        const bool last = std::next(piece) == list.end();
        if (foot >= piece->a && (foot < piece->b || (last && foot == piece->b)))
        {
          found = piece->group;
        }
      }
    }
    return found == group ? within * coefficient.Eval(T, ip) : 0.0;
  }
};

// OI-MX-LOOPGATE (decision 955): the exact piece partition of one interface's perimeter by
// WEIGHTED portions. The intervals are built with one type per portion index so that each
// interval knows its portion; a piece takes the largest weight among the portions covering
// its midpoint and that portion's label.
struct WeightedEdgePieces
{
  struct Piece
  {
    double a = 0.0, b = 0.0;
    int group = -1;
    double weight = 0.0;
  };
  std::map<std::size_t, std::vector<Piece>> by_segment;  // ascending, non-overlapping
  std::vector<std::string> groups;

  WeightedEdgePieces(
      const EdgeLocating &locating, const EdgeDistanceTree &tree,
      const std::vector<SurfacePostOperator::UncoveredPerimeterPortion> &portions,
      const std::vector<double> &weights, double tolerance)
  {
    MFEM_VERIFY(portions.size() == weights.size(),
                "Weighted perimeter portions require one weight per portion!");
    std::vector<SurfacePostOperator::UncoveredPerimeterPortion> indexed(portions);
    for (std::size_t i = 0; i < indexed.size(); i++)
    {
      indexed[i].type = std::to_string(i);
    }
    const UncoveredEdgeIntervals intervals(locating, tree, indexed, tolerance);
    for (const auto &[segment, list] : intervals.by_segment)
    {
      std::vector<double> ends;
      for (const auto &interval : list)
      {
        ends.push_back(interval.a);
        ends.push_back(interval.b);
      }
      std::sort(ends.begin(), ends.end());
      ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
      auto &pieces = by_segment[segment];
      for (std::size_t i = 0; i + 1 < ends.size(); i++)
      {
        const double midpoint = 0.5 * (ends[i] + ends[i + 1]);
        int best = -1;
        for (const auto &interval : list)
        {
          if (midpoint >= interval.a && midpoint <= interval.b)
          {
            const int portion = std::stoi(intervals.types[interval.type]);
            if (best < 0 || weights[portion] > weights[best])
            {
              best = portion;
            }
          }
        }
        if (best < 0)
        {
          continue;
        }
        auto group = std::find(groups.begin(), groups.end(), portions[best].type);
        if (group == groups.end())
        {
          groups.push_back(portions[best].type);
          group = std::prev(groups.end());
        }
        pieces.push_back({ends[i], ends[i + 1], static_cast<int>(group - groups.begin()),
                          weights[best]});
      }
    }
  }
};

// rho x the within-R energy density of the quadrature points whose nearest perimeter foot
// lies on a weighted piece of the requested group. Pieces are half-open [a, b); the last
// piece of a segment is closed.
class WeightedEdgeCoefficient : public mfem::Coefficient
{
private:
  mfem::Coefficient &coefficient;
  const EdgeDistanceTree &edge_distance_tree;
  const WeightedEdgePieces &pieces;
  const double radius;
  const double smoothing;
  const int group;

public:
  WeightedEdgeCoefficient(mfem::Coefficient &coefficient,
                          const EdgeDistanceTree &edge_distance_tree,
                          const WeightedEdgePieces &pieces, double radius, double smoothing,
                          int group)
    : coefficient(coefficient), edge_distance_tree(edge_distance_tree), pieces(pieces),
      radius(radius), smoothing(smoothing), group(group)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    const auto nearest = edge_distance_tree.Nearest(point);
    const double within = 1.0 - EdgeDistanceOutsideWeight(
                                    std::sqrt(nearest.distance_squared), radius, smoothing);
    if (within <= 0.0)
    {
      return 0.0;
    }
    const auto it = pieces.by_segment.find(nearest.segment);
    if (it == pieces.by_segment.end() || it->second.empty())
    {
      return 0.0;
    }
    const auto &segment = edge_distance_tree.GetSegment(nearest.segment);
    double length2 = 0.0, projection = 0.0;
    for (int d = 0; d < point.Size(); d++)
    {
      const double chord = segment.p1[d] - segment.p0[d];
      length2 += chord * chord;
      projection += (point(d) - segment.p0[d]) * chord;
    }
    const double foot = std::clamp(projection / length2, 0.0, 1.0) * std::sqrt(length2);
    const auto &list = it->second;
    auto piece = std::upper_bound(list.begin(), list.end(), foot,
                                  [](double x, const auto &p) { return x < p.a; });
    if (piece == list.begin())
    {
      return 0.0;
    }
    piece = std::prev(piece);
    const bool last = std::next(piece) == list.end();
    if (piece->group != group ||
        !(foot >= piece->a && (foot < piece->b || (last && foot == piece->b))))
    {
      return 0.0;
    }
    return piece->weight * within * coefficient.Eval(T, ip);
  }
};

// The '+'-joined tokens of a label, in order.
std::vector<std::string> SplitPlusTokens(const std::string &label)
{
  std::vector<std::string> tokens;
  std::size_t begin = 0;
  while (begin <= label.size())
  {
    const std::size_t end = std::min(label.find('+', begin), label.size());
    tokens.push_back(label.substr(begin, end - begin));
    begin = end + 1;
  }
  return tokens;
}

// Ruling 2276: the piece group of `pieces` holding a clamped foot on `segment` by the
// coverage partition's rule (GetInterfaceCoveragePartition), or -1.
int FindPieceGroup(const PartitionedEdgePieces &pieces, std::size_t segment, double foot)
{
  const auto found = pieces.by_segment.find(segment);
  if (found == pieces.by_segment.end() || found->second.empty())
  {
    return -1;
  }
  auto piece = std::upper_bound(found->second.begin(), found->second.end(), foot,
                                [](double x, const auto &p) { return x < p.a; });
  if (piece == found->second.begin())
  {
    return -1;
  }
  piece = std::prev(piece);
  const bool last = std::next(piece) == found->second.end();
  return (foot >= piece->a && (foot < piece->b || (last && foot == piece->b)))
             ? piece->group
             : -1;
}

// The energies of a field E integrated from its quadratic form are time averages for a
// complex peak phasor (electromagnetics::TimeAverageWeight: 1/2 of the Hermitian form),
// instantaneous for a real field, as GetInterfaceElectricFieldEnergy reports them: the
// weight is applied once, at every site where an energy of ours is integrated (summed over
// the processes), and never again by a caller.
void ApplyTimeAverage(const GridFunction &E, std::vector<double> &energies)
{
  const double weight = electromagnetics::TimeAverageWeight(E.HasImag());
  for (auto &energy : energies)
  {
    energy *= weight;
  }
}

// Amplitudes of the interface energy per quadrature point and evaluated side (see
// SurfacePostOperator::GetInterfaceAmplitudeMaps).
int InterfaceAmplitudesPerPoint(InterfaceDielectric type, int sdim)
{
  switch (type)
  {
    case InterfaceDielectric::DEFAULT:
      return sdim;
    case InterfaceDielectric::SA:
      return sdim + 1;
    case InterfaceDielectric::MA:
    case InterfaceDielectric::MS:
      break;
  }
  return 1;
}

}  // namespace

SurfacePostOperator::SurfaceFluxData::SurfaceFluxData(
    const config::SurfaceFluxData &data, const mfem::ParMesh &mesh,
    const mfem::Array<int> &bdr_attr_marker)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);

  // Store the type of flux.
  switch (data.type)
  {
    case SurfaceFlux::ELECTRIC:
      type = SurfaceFlux::ELECTRIC;
      break;
    case SurfaceFlux::MAGNETIC:
      type = SurfaceFlux::MAGNETIC;
      break;
    case SurfaceFlux::POWER:
      type = SurfaceFlux::POWER;
      break;
  }

  // Store information about the global direction for orientation. Note the true boundary
  // normal is used in calculating the flux, this is just used to determine the sign.
  two_sided = data.two_sided;
  if (!two_sided)
  {
    center.SetSize(mesh.SpaceDimension());
    if (data.no_center)
    {
      // Compute the center as the bounding box centroid for all boundary elements making up
      // this postprocessing boundary.
      mfem::Vector bbmin, bbmax;
      mesh::GetAxisAlignedBoundingBox(
          mesh, mesh::AttrToMarker(bdr_attr_marker.Size(), attr_list), true, bbmin, bbmax);
      for (int d = 0; d < mesh.SpaceDimension(); d++)
      {
        center(d) = 0.5 * (bbmin(d) + bbmax(d));
      }
    }
    else
    {
      std::copy_n(data.center.begin(), mesh.SpaceDimension(), center.begin());
    }
  }
}

std::unique_ptr<mfem::Coefficient> SurfacePostOperator::SurfaceFluxData::GetCoefficient(
    const mfem::ParGridFunction *E, const mfem::ParGridFunction *B,
    const MaterialOperator &mat_op, const mfem::DenseTensor *epsilon) const
{
  switch (type)
  {
    case SurfaceFlux::ELECTRIC:
      return std::make_unique<
          RestrictedCoefficient<BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC>>>(
          attr_list, E, nullptr, mat_op, two_sided, center, 1.0, epsilon);
    case SurfaceFlux::MAGNETIC:
      return std::make_unique<
          RestrictedCoefficient<BdrSurfaceFluxCoefficient<SurfaceFlux::MAGNETIC>>>(
          attr_list, nullptr, B, mat_op, two_sided, center);
    case SurfaceFlux::POWER:
      return std::make_unique<
          RestrictedCoefficient<BdrSurfaceFluxCoefficient<SurfaceFlux::POWER>>>(
          attr_list, E, B, mat_op, two_sided, center);
  }
  return {};
}

SurfacePostOperator::InterfaceDielectricData::InterfaceDielectricData(
    const config::InterfaceDielectricData &data, const mfem::Array<int> &bdr_attr_marker)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);
  edge_distances = data.edge_distances;
  edge_distance_smoothing = data.edge_distance_smoothing;
  localize_edge_energy = data.localize_edge_energy;
  save_local_edge_energy = data.save_local_edge_energy;
  edge_frame_normal = data.edge_frame_normal.value_or(std::array<double, 3>{});
  ownership_slot = data.ownership_slot;
  if (!data.ownership_data_file.empty())
  {
    ownership = std::make_shared<InterfaceOwnershipPartition>(
        data.ownership_data_file, data.ownership_group, data.ownership_coordinate_scale);
    MFEM_VERIFY(ownership->Slots().count(ownership_slot),
                "Interface ownership group does not contain the selected slot!");
    ownership_rule = std::make_shared<OwnershipQuadrature>(data.ownership_quadrature_order);
  }
  ownership_quadrature_order = data.ownership_quadrature_order;
  if (data.region)
  {
    region = std::make_shared<InterfaceRegion>(data.region->box_min, data.region->box_max,
                                               data.region->segments, data.region->distance,
                                               data.region->normal);
  }
  flux_recovery = data.flux_recovery;

  // Calculate surface dielectric loss according to the formulas from J. Wenner et al.,
  // Surface loss simulations of superconducting coplanar waveguide resonators, Appl. Phys.
  // Lett. (2011). If only a general layer permittivity is specified and not any special
  // metal-air (MA), metal-substrate (MS), or substrate-air (SA) permittivity, compute the
  // numerator of the participation ratio according to the regular formula
  //                       p * E_elec = 1/2 t Re{∫ (ε E)ᴴ E_m dS} .
  switch (data.type)
  {
    case InterfaceDielectric::DEFAULT:
      type = InterfaceDielectric::DEFAULT;
      break;
    case InterfaceDielectric::MA:
      type = InterfaceDielectric::MA;
      break;
    case InterfaceDielectric::MS:
      type = InterfaceDielectric::MS;
      break;
    case InterfaceDielectric::SA:
      type = InterfaceDielectric::SA;
      break;
  }
  t = data.t;
  epsilon = data.epsilon_r;
  tandelta = data.tandelta;
}

std::unique_ptr<mfem::Coefficient>
SurfacePostOperator::InterfaceDielectricData::GetUnfilteredCoefficient(
    const GridFunction &E, const GridFunction *D, const MaterialOperator &mat_op,
    InterfaceDielectricComponent component, const mfem::DenseTensor *epsilon_s) const
{
  const GridFunction *recovered_flux = flux_recovery ? D : nullptr;
  MFEM_VERIFY(!flux_recovery || recovered_flux,
              "Interface dielectric flux recovery was requested but no recovered electric "
              "flux was supplied!");
  std::unique_ptr<mfem::Coefficient> coefficient;
  switch (type)
  {
    case InterfaceDielectric::DEFAULT:
      coefficient = std::make_unique<RestrictedCoefficient<
          InterfaceDielectricCoefficient<InterfaceDielectric::DEFAULT>>>(
          attr_list, E, mat_op, t, epsilon, &sum_sides_marker, recovered_flux, component);
      break;
    case InterfaceDielectric::MA:
      coefficient = std::make_unique<
          RestrictedCoefficient<InterfaceDielectricCoefficient<InterfaceDielectric::MA>>>(
          attr_list, E, mat_op, t, epsilon, &sum_sides_marker, recovered_flux, component);
      break;
    case InterfaceDielectric::MS:
      coefficient = std::make_unique<
          RestrictedCoefficient<InterfaceDielectricCoefficient<InterfaceDielectric::MS>>>(
          attr_list, E, mat_op, t, epsilon, &sum_sides_marker, recovered_flux, component,
          epsilon_s);
      break;
    case InterfaceDielectric::SA:
      coefficient = std::make_unique<
          RestrictedCoefficient<InterfaceDielectricCoefficient<InterfaceDielectric::SA>>>(
          attr_list, E, mat_op, t, epsilon, nullptr, recovered_flux, component);
      break;
  }
  return coefficient;
}

std::unique_ptr<mfem::Coefficient>
SurfacePostOperator::InterfaceDielectricData::GetCoefficient(
    const GridFunction &E, const GridFunction *D, const MaterialOperator &mat_op,
    InterfaceDielectricComponent component, bool apply_region,
    const mfem::DenseTensor *epsilon_s) const
{
  auto coefficient = GetUnfilteredCoefficient(E, D, mat_op, component, epsilon_s);
  if (ownership)
  {
    coefficient = std::make_unique<OwnershipCoefficient>(std::move(coefficient), ownership,
                                                         ownership_slot);
  }
  if (region && apply_region)
  {
    coefficient = std::make_unique<RegionCoefficient>(std::move(coefficient), region);
  }
  return coefficient;
}

bool SurfacePostOperator::InterfaceDielectricData::Includes(const mfem::Vector &point) const
{
  return (!ownership || ownership->SelectSlot(point) == ownership_slot) &&
         (!region || region->Contains(point));
}

SurfacePostOperator::FarFieldData::FarFieldData(const config::FarFieldPostData &data,
                                                const mfem::ParMesh &mesh,
                                                const mfem::Array<int> &bdr_attr_marker)
  : thetaphis(data.thetaphis)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);
  if (attr_list.Size() == 0)
  {
    return;
  }

  // An interior integration surface (for example around a radiator or scatterer inside a
  // PML) is traced from the side of each face facing the center of its bounding box (see
  // SurfaceFunctional), which only the libCEED path supports.
  const auto marker = mesh::AttrToMarker(bdr_attr_marker.Size(), attr_list);
  for (int i = 0; i < mesh.GetNBE() && !interior; i++)
  {
    if (!marker[mesh.GetBdrAttribute(i) - 1])
    {
      continue;
    }
    int f, o;
    mesh.GetBdrElementFace(i, &f, &o);
    interior = !mesh.GetFaceInformation(f).IsBoundary();
  }
  Mpi::GlobalOr(1, &interior, mesh.GetComm());
}

std::vector<int> GetVacuumMetalSheetSubstrateAirAttributes(
    mfem::ParMesh &mesh, const MaterialOperator &mat_op, InterfaceDielectric type,
    const std::vector<int> &entry_attributes,
    const std::vector<int> &metal_sheet_attributes)
{
  if (type != InterfaceDielectric::SA)
  {
    return {};
  }
  std::vector<int> candidates;
  for (const int attr : entry_attributes)
  {
    if (std::binary_search(metal_sheet_attributes.begin(), metal_sheet_attributes.end(),
                           attr))
    {
      candidates.push_back(attr);
    }
  }
  std::sort(candidates.begin(), candidates.end());
  candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
  if (candidates.empty())
  {
    return {};
  }
  // The vacuum test of InterfaceDielectricCoefficient (Qualifies / GetLocalVectorValue).
  constexpr double vacuum_threshold = 1.0 - 1.0e-6;
  mesh.ExchangeFaceNbrData();
  std::vector<int> found(candidates.size(), 0);
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const auto it =
        std::lower_bound(candidates.begin(), candidates.end(), mesh.GetBdrAttribute(be));
    if (it == candidates.end() || *it != mesh.GetBdrAttribute(be))
    {
      continue;
    }
    BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(be, mesh, FET, T1, T2);
    if (FET.Elem1 && FET.Elem2 &&
        mat_op.GetLightSpeedMax(FET.Elem1->Attribute) >= vacuum_threshold &&
        mat_op.GetLightSpeedMax(FET.Elem2->Attribute) >= vacuum_threshold)
    {
      found[it - candidates.begin()] = 1;
    }
  }
  Mpi::GlobalMax(static_cast<int>(found.size()), found.data(), mesh.GetComm());
  std::vector<int> attributes;
  for (std::size_t k = 0; k < candidates.size(); k++)
  {
    if (found[k])
    {
      attributes.push_back(candidates[k]);
    }
  }
  return attributes;
}

std::string VacuumMetalSheetSubstrateAirWarning(int index,
                                                const std::vector<int> &attributes,
                                                const config::BoundaryData &boundaries)
{
  // The listed attributes of the boundaries with a "Crack" setting.
  std::vector<int> crack_setting_attributes;
  auto Append = [&](const std::vector<int> &boundary_attributes)
  {
    for (const int attr : attributes)
    {
      if (std::ranges::find(boundary_attributes, attr) != boundary_attributes.end())
      {
        crack_setting_attributes.push_back(attr);
      }
    }
  };
  for (const auto &data : boundaries.impedance)
  {
    Append(data.attributes);
  }
  for (const auto &data : boundaries.rational_impedance)
  {
    Append(data.attributes);
  }
  for (const auto &data : boundaries.conductivity)
  {
    Append(data.attributes);
  }
  std::sort(crack_setting_attributes.begin(), crack_setting_attributes.end());
  crack_setting_attributes.erase(
      std::unique(crack_setting_attributes.begin(), crack_setting_attributes.end()),
      crack_setting_attributes.end());
  // Split them by whether the mesh read cracked them in this run
  // (boundaries.cracked_attributes: the boundary's "Crack" or the global
  // CrackInternalBoundaryElements key): only the uncracked ones can be separated by the
  // setting; a crack can leave faces of a cracked sheet joined.
  std::vector<int> uncracked_attributes, cracked_attributes;
  for (const int attr : crack_setting_attributes)
  {
    (boundaries.cracked_attributes.contains(attr) ? cracked_attributes
                                                  : uncracked_attributes)
        .push_back(attr);
  }
  std::string crack_text;
  if (!uncracked_attributes.empty())
  {
    crack_text += fmt::format(" (or separate the faces by the \"Crack\" setting of the "
                              "Impedance, RationalImpedance or Conductivity boundary of "
                              "attributes {})",
                              fmt::join(uncracked_attributes, ", "));
  }
  if (!cracked_attributes.empty())
  {
    crack_text += fmt::format(" (attributes {} are cracked, but the crack leaves these "
                              "faces joined, for example between a crack tip and a "
                              "junction with an uncracked sheet)",
                              fmt::join(cracked_attributes, ", "));
  }
  return fmt::format(
      "Interface dielectric postprocessing index {:d} (\"Type\": \"SA\") contains interior "
      "(unseparated) faces of a metal sheet with vacuum on both sides (boundary attributes "
      "{}): there a substrate-air entry averages the fields of the two sides and reads "
      "near-zero raw energy; a metal sheet in vacuum is a metal-air (\"MA\") entry{}!",
      index, fmt::join(attributes, ", "), crack_text);
}

bool ExclusionEnergyRequested(const config::SolverData &solver)
{
  return (solver.electrostatic.response_correction &&
          solver.electrostatic.response_correction->exclusion_energy) ||
         (solver.surface_response_correction &&
          solver.surface_response_correction->exclusion_energy);
}

SurfacePostOperator::SurfacePostOperator(
    const config::BoundaryPostData &postpro, ProblemType problem_type,
    const MaterialOperator &mat_op, mfem::ParFiniteElementSpace &h1_fespace,
    mfem::ParFiniteElementSpace &nd_fespace, const std::vector<int> &sheet_attributes,
    const config::BoundaryData *boundaries,
    std::shared_ptr<const SurfacePostGeometry> *automatic_geometry,
    bool classified_edge_trees)
  : mat_op(mat_op), h1_fespace(h1_fespace), nd_fespace(nd_fespace),
    axisymmetric(mat_op.GetMesh().IsAxisymmetric()),
    classified_edge_trees(classified_edge_trees)
{
  BlockTimer setup_timer(Timer::CONSTRUCT_SURFACE_POST);

  // Check that boundary attributes have been specified correctly.
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> bdr_attr_marker;
  if (!postpro.flux.empty() || !postpro.dielectric.empty() || !postpro.farfield.empty())
  {
    bdr_attr_marker.SetSize(bdr_attr_max);
    bdr_attr_marker = 0;
    for (auto attr : mesh.bdr_attributes)
    {
      bdr_attr_marker[attr - 1] = 1;
    }
  }

  // Surface flux postprocessing.
  for (const auto &[idx, data] : postpro.flux)
  {
    MFEM_VERIFY(problem_type != ProblemType::ELECTROSTATIC ||
                    data.type == SurfaceFlux::ELECTRIC,
                "Magnetic field or power surface flux postprocessing are not available "
                "for electrostatic problems!");
    MFEM_VERIFY(problem_type != ProblemType::MAGNETOSTATIC ||
                    data.type == SurfaceFlux::MAGNETIC,
                "Electric field or power surface flux postprocessing are not available "
                "for magnetostatic problems!");
    flux_surfs.try_emplace(idx, data, *h1_fespace.GetParMesh(), bdr_attr_marker);
  }

  // Interface dielectric postprocessing.
  MFEM_VERIFY(postpro.dielectric.empty() || problem_type != ProblemType::MAGNETOSTATIC,
              "Interface dielectric loss postprocessing is not available for "
              "magnetostatic problems!");
  using EdgeDistanceTreeKey =
      std::tuple<std::vector<int>, std::vector<int>, std::optional<std::array<double, 3>>,
                 std::vector<std::array<double, 6>>, std::vector<double>>;
  struct EdgeDistanceTreeEntry
  {
    std::shared_ptr<const EdgeDistanceTree> tree;
    std::optional<EdgeExclusionRecord> edge_exclusion;
  };
  std::map<EdgeDistanceTreeKey, EdgeDistanceTreeEntry> edge_distance_trees;
  // The leaf / root flag first (decision 904 A3.2): on a refined nonconforming mesh the
  // retained trees are built from the root-level perimeter and the localized ones from the
  // leaf perimeter, whose segment indices are different spaces.
  using AutomaticEdgeDistanceTreeKey =
      std::tuple<bool, std::vector<std::size_t>, std::optional<std::array<double, 3>>,
                 std::vector<std::array<double, 6>>, std::vector<double>>;
  std::map<AutomaticEdgeDistanceTreeKey, std::shared_ptr<const EdgeDistanceTree>>
      automatic_edge_distance_trees;
  std::map<AutomaticEdgeDistanceTreeKey, std::shared_ptr<const EdgeDistanceTree>>
      classified_edge_distance_trees;
  const SurfacePostGeometry *cached_automatic_geometry =
      automatic_geometry && *automatic_geometry ? automatic_geometry->get() : nullptr;
  std::shared_ptr<SurfacePostGeometry> new_automatic_geometry;
  if (automatic_geometry && !*automatic_geometry)
  {
    new_automatic_geometry = std::make_shared<SurfacePostGeometry>();
  }
  // The perimeter of the RETAINED trees (root-level, decision 904 A3.2) and, where it
  // differs, the LEAF perimeter of the LocalizeEdgeEnergy trees.
  MetalEdgeGeometry metal_edges;
  MetalEdgeGeometry leaf_metal_edges;
  bool leaf_extraction = false;
  bool perimeter_on_root = false;
  const bool use_automatic_edges = std::any_of(
      postpro.dielectric.begin(), postpro.dielectric.end(),
      [cached_automatic_geometry](const auto &entry)
      {
        const auto &[idx, data] = entry;
        if (!data.automatic_edges)
        {
          return false;
        }
        return data.localize_edge_energy || !cached_automatic_geometry ||
               cached_automatic_geometry->automatic_edge_distance_trees.find(idx) ==
                   cached_automatic_geometry->automatic_edge_distance_trees.end();
      });
  if (use_automatic_edges)
  {
    MFEM_VERIFY(boundaries,
                "Automatic metal edge extraction requires complete boundary data!");
    // The joint noise rule at the largest edge distance of the automatic-edge interfaces.
    // The retained (non-localized) trees are, under AMR, the producing run's INITIAL-mesh
    // trees (SurfacePostGeometry); a run on a SAVED nonconforming mesh builds the same
    // trees from the ROOT-LEVEL perimeter (decision 904 A3.2; the identification's rule of
    // decision 899: the refinement-generated vertices merged out, fail closed), so that the
    // uncovered / DomainBoundary / ConductorConsistency portions - root segments - are
    // credited over their whole segments exactly as the producer credits them (on the leaf
    // perimeter a root portion spanning refined sub-segments was credited on its midpoint's
    // sub-segment only). Without refinement-generated vertices the extraction is the leaf
    // perimeter's byte for byte.
    // The LocalizeEdgeEnergy trees are rebuilt on every mesh from the LEAF perimeter (the
    // producing run's own form on its last cycle; OI-LOCALEDGE, decision 854): a second
    // extraction only where the two perimeters differ.
    const bool localized = std::any_of(postpro.dielectric.begin(), postpro.dielectric.end(),
                                       [](const auto &entry)
                                       {
                                         const auto &[idx, data] = entry;
                                         (void)idx;
                                         return data.automatic_edges &&
                                                data.localize_edge_energy &&
                                                !data.edge_distances.empty();
                                       });
    // Without such an entry no rank but the root reads the perimeter: the trees are built
    // on the root and each rank receives its own part of them (TrimEdgeDistanceTrees).
    perimeter_on_root = !localized;
    MetalSurfaceExtraction retained_surface = JointNoiseExtractionFor(*boundaries);
    retained_surface.root_level_perimeter = true;
    retained_surface.perimeter_on_root = perimeter_on_root;
    metal_edges = ExtractMetalEdgeGeometry(mesh, *boundaries, retained_surface);
    if (localized && !metal_edges.refinement_points.empty())
    {
      leaf_metal_edges =
          ExtractMetalEdgeGeometry(mesh, *boundaries, JointNoiseExtractionFor(*boundaries));
      leaf_extraction = true;
    }
  }
  using OwnershipKey = std::tuple<std::string, int, InterfaceDielectric, std::vector<int>,
                                  double, double, bool>;
  struct OwnershipCoverage
  {
    std::set<int> expected, configured;
    int order;
  };
  std::map<OwnershipKey, OwnershipCoverage> ownership_coverage;
  // The automatic trees are built after the entries' loop, once it is known which of them a
  // LocalizeEdgeEnergy entry reads (whole on every rank, by the definition of its table);
  // every other one is built on the root alone and its parts reach the other ranks
  // (TrimEdgeDistanceTrees). In the order today's loop builds them (the same collectives).
  struct DeferredTree
  {
    AutomaticEdgeDistanceTreeKey key;
    bool classified, process_normals;
  };
  struct TreeReader
  {
    int idx;
    AutomaticEdgeDistanceTreeKey key;
    bool classified, localized;
  };
  std::vector<DeferredTree> deferred_trees;
  std::vector<TreeReader> tree_readers;
  const bool holds_perimeter = !perimeter_on_root || Mpi::Root(mesh.GetComm());
  // The attribute-keyed trees a LocalizeEdgeEnergy entry reads: built on every rank.
  std::set<EdgeDistanceTreeKey> whole_attribute_keys;
  for (const auto &[idx, data] : postpro.dielectric)
  {
    (void)idx;
    if (!data.automatic_edges && data.localize_edge_energy && !data.edge_distances.empty())
    {
      whole_attribute_keys.insert({data.edge_attributes, data.edge_exclude_attributes,
                                   data.edge_frame_normal, data.edge_exclude_segments,
                                   data.edge_exclude_segment_sagittas});
    }
  }
  for (const auto &[idx, data] : postpro.dielectric)
  {
    MFEM_VERIFY(data.ownership_data_file.empty() ||
                    problem_type == ProblemType::ELECTROSTATIC,
                "Quadrature ownership is currently implemented for electrostatic "
                "postprocessing only!");
    // FluxRecovery is refused on the cracked internal boundaries (the mesh crack set, as at
    // OURS) and on the INTERIOR faces of the sheet attributes (uncracked by default): the
    // volume L2 projection does not provide a controlled normal trace on a zero-thickness
    // PEC surface. An exterior sheet boundary keeps it, as at OURS.
    if (data.flux_recovery)
    {
      constexpr const char *refusal =
          "Interface dielectric \"FluxRecovery\" is not supported on internal boundary "
          "sheets, cracked or not: the volume L2 projection does not provide a controlled "
          "normal trace on a zero-thickness PEC surface!";
      std::vector<int> entry_sheet_attributes;
      for (const int attr : data.attributes)
      {
        MFEM_VERIFY(!(boundaries && boundaries->cracked_attributes.contains(attr)),
                    refusal);
        if (std::ranges::find(sheet_attributes, attr) != sheet_attributes.end())
        {
          entry_sheet_attributes.push_back(attr);
        }
      }
      int interior_sheet = !entry_sheet_attributes.empty() &&
                           mat_op.GetMesh().GetCrackSides(entry_sheet_attributes).Any();
      Mpi::GlobalMax(1, &interior_sheet, mesh.GetComm());
      MFEM_VERIFY(!interior_sheet, refusal);
    }
    if (boundaries && data.type == InterfaceDielectric::SA)
    {
      // The USER's warning (decisions 2197 (4) / 2204): log only, at every construction.
      const auto vacuum_sheet = GetVacuumMetalSheetSubstrateAirAttributes(
          *h1_fespace.GetParMesh(), mat_op, data.type, data.attributes,
          boundaries->GetMetalSheetAttributes());
      if (!vacuum_sheet.empty())
      {
        Mpi::Warning(mesh.GetComm(), "{}\n",
                     VacuumMetalSheetSubstrateAirWarning(idx, vacuum_sheet, *boundaries));
      }
    }
    auto it = eps_surfs.try_emplace(idx, data, bdr_attr_marker).first;
    it->second.sum_sides_marker = mesh::AttrToMarker(bdr_attr_max, sheet_attributes, true);
    if (it->second.ownership)
    {
      MFEM_VERIFY(!data.attributes.empty(),
                  "Ownership partition requires boundary attributes!");
      MFEM_VERIFY(
          std::all_of(
              data.attributes.begin(), data.attributes.end(), [&](int a)
              { return a > 0 && a <= bdr_attr_marker.Size() && bdr_attr_marker[a - 1]; }),
          "Ownership partition references an absent boundary attribute!");
      const OwnershipKey key{data.ownership_data_file,
                             data.ownership_group,
                             data.type,
                             data.attributes,
                             data.t,
                             data.epsilon_r,
                             data.flux_recovery};
      auto [coverage, inserted] = ownership_coverage.try_emplace(
          key, OwnershipCoverage{
                   it->second.ownership->Slots(), {}, data.ownership_quadrature_order});
      MFEM_VERIFY(
          coverage->second.order == data.ownership_quadrature_order,
          "All slots of one ownership partition must use the same quadrature order!");
      MFEM_VERIFY(coverage->second.configured.insert(data.ownership_slot).second,
                  "Duplicate slot in an interface ownership partition!");
    }
    if (data.edge_distances.empty())
    {
      continue;
    }

    if (data.automatic_edges)
    {
      if (!data.localize_edge_energy && cached_automatic_geometry)
      {
        const auto cached_tree =
            cached_automatic_geometry->automatic_edge_distance_trees.find(idx);
        if (cached_tree != cached_automatic_geometry->automatic_edge_distance_trees.end())
        {
          it->second.edge_distance_tree = cached_tree->second;
          const auto cached_classified =
              cached_automatic_geometry->classified_edge_distance_trees.find(idx);
          if (cached_classified !=
              cached_automatic_geometry->classified_edge_distance_trees.end())
          {
            it->second.classified_edge_distance_tree = cached_classified->second;
          }
          continue;
        }
      }

      const bool leaf = data.localize_edge_energy && leaf_extraction;
      const MetalEdgeGeometry &edges = leaf ? leaf_metal_edges : metal_edges;
      // The interface's segments of the perimeter and its exclusions, where the perimeter
      // is held: on the root alone a stop is told on every rank before the next collective
      // (the exclusion record is the root's: SaveMetadata writes it there).
      const std::string perimeter_step = "the metal perimeter of interface " + std::to_string(idx);
      auto HeldStep = [&](std::string &stop, const auto &step)
      {
        try
        {
          if (holds_perimeter)
          {
            step();
          }
        }
        catch (const std::exception &error)
        {
          if (!perimeter_on_root)
          {
            throw;  // every rank holds the perimeter: a stop is raised on every rank
          }
          stop = error.what();
        }
      };
      auto InterfaceSegments = [&](bool physical_only, EdgeExclusionRecord *record)
      {
        std::vector<std::size_t> indices;
        std::string stop;
        HeldStep(stop, [&]
                 {
                   indices = GetInterfaceMetalEdgeSegmentIndices(edges, idx, data.type,
                                                                 physical_only);
                 });
        if (perimeter_on_root)
        {
          StopEveryRankIfAny(mesh.GetComm(), perimeter_step, stop);
        }
        ExcludeMetalEdgeSegmentIndices(mesh, edges, data.edge_exclude_attributes, indices,
                                       perimeter_on_root);  // tells its own stop
        HeldStep(stop, [&]
                 {
                   ExcludeCoincidentMetalEdgeSegmentIndices(
                       edges, data.edge_exclude_segments, data.edge_exclude_segment_sagittas,
                       data.edge_exclude_segment_tolerance, mesh.SpaceDimension(), indices,
                       record);
                 });
        if (perimeter_on_root)
        {
          StopEveryRankIfAny(mesh.GetComm(), perimeter_step, stop);
        }
        return indices;
      };
      EdgeExclusionRecord exclusion_record;
      auto segment_indices = InterfaceSegments(true, &exclusion_record);
      if (!data.edge_exclude_segments.empty())
      {
        it->second.edge_exclusion = exclusion_record;
      }
      const AutomaticEdgeDistanceTreeKey tree_key{
          leaf, segment_indices, data.edge_frame_normal, data.edge_exclude_segments,
          data.edge_exclude_segment_sagittas};
      if (automatic_edge_distance_trees.try_emplace(tree_key, nullptr).second)
      {
        deferred_trees.push_back({tree_key, false, data.localize_edge_energy});
      }
      tree_readers.push_back({idx, tree_key, false, data.localize_edge_energy});
      // The exclusion-energy export's CLASSIFIED tree (decision 1076): every segment of the
      // interface, physical or not, under the same exclusion rules; cached alike. Built
      // only when the export is requested (d1073 MINOR-5): every other table reads the
      // physical tree above, so an unrequested run holds no second tree.
      if (!classified_edge_trees)
      {
        continue;
      }
      auto classified_indices = InterfaceSegments(false, nullptr);
      const AutomaticEdgeDistanceTreeKey classified_key{
          leaf, classified_indices, data.edge_frame_normal, data.edge_exclude_segments,
          data.edge_exclude_segment_sagittas};
      // No process normals (a truncation / fold segment has none to infer): the classified
      // tree reads the plain distance, under LocalizeEdgeEnergy too.
      if (classified_edge_distance_trees.try_emplace(classified_key, nullptr).second)
      {
        deferred_trees.push_back({classified_key, true, false});
      }
      tree_readers.push_back({idx, classified_key, true, data.localize_edge_energy});
    }
    else
    {
      const EdgeDistanceTreeKey tree_key{data.edge_attributes, data.edge_exclude_attributes,
                                         data.edge_frame_normal, data.edge_exclude_segments,
                                         data.edge_exclude_segment_sagittas};
      auto tree_it = edge_distance_trees.find(tree_key);
      if (tree_it == edge_distance_trees.end())
      {
        EdgeDistanceTreeEntry entry;
        EdgeExclusionRecord exclusion_record;
        entry.tree = BuildEdgeDistanceTree(
            mesh, data.edge_attributes, data.edge_exclude_attributes,
            data.edge_frame_normal, data.edge_exclude_segments,
            data.edge_exclude_segment_tolerance, data.edge_exclude_segment_sagittas,
            &exclusion_record, !whole_attribute_keys.contains(tree_key));
        if (!data.edge_exclude_segments.empty())
        {
          entry.edge_exclusion = exclusion_record;
        }
        tree_it = edge_distance_trees.try_emplace(tree_key, std::move(entry)).first;
      }
      it->second.edge_distance_tree = tree_it->second.tree;
      it->second.edge_exclusion = tree_it->second.edge_exclusion;
    }
  }
  // The deferred automatic trees, in the order of their first reader: whole on every rank
  // where a LocalizeEdgeEnergy entry reads one (its process normals are a collective), on
  // the root alone otherwise (a stop there told on every rank).
  auto BuildDeferredTree = [&](const DeferredTree &tree)
  {
    const MetalEdgeGeometry &edges = std::get<0>(tree.key) ? leaf_metal_edges : metal_edges;
    const auto &indices = std::get<1>(tree.key);
    auto &slot = (tree.classified ? classified_edge_distance_trees
                                  : automatic_edge_distance_trees)[tree.key];
    std::vector<std::array<double, 3>> process_normals;
    if (tree.process_normals)
    {
      process_normals = BuildMetalEdgeProcessNormals(
          mesh, edges, indices, [this](int attribute)
          { return this->mat_op.GetLightSpeedMax(attribute); }, std::get<2>(tree.key));
    }
    slot =
        BuildEdgeDistanceTree(edges, indices, std::move(process_normals), !tree.classified);
  };
  for (const auto &tree : deferred_trees)
  {
    const bool whole = std::any_of(tree_readers.begin(), tree_readers.end(),
                                   [&tree](const TreeReader &reader)
                                   {
                                     return reader.localized &&
                                            reader.classified == tree.classified &&
                                            reader.key == tree.key;
                                   });
    if (whole)
    {
      BuildDeferredTree(tree);  // on every rank: a stop is raised on every rank
      continue;
    }
    std::string stop;
    try
    {
      if (Mpi::Root(mesh.GetComm()))
      {
        BuildDeferredTree(tree);  // no collective
      }
    }
    catch (const std::exception &error)
    {
      stop = error.what();
    }
    StopEveryRankIfAny(mesh.GetComm(), "the edge-distance trees of the metal perimeter",
                       stop);
  }
  // Every reader holds its tree (on another rank, nullptr for a tree of the root alone
  // until TrimEdgeDistanceTrees gives it its part); the AMR cache likewise.
  for (const auto &reader : tree_readers)
  {
    const auto &tree =
        (reader.classified ? classified_edge_distance_trees : automatic_edge_distance_trees)
            .at(reader.key);
    auto &data = eps_surfs.at(reader.idx);
    (reader.classified ? data.classified_edge_distance_tree : data.edge_distance_tree) =
        tree;
    if (!reader.localized && new_automatic_geometry)
    {
      (reader.classified ? new_automatic_geometry->classified_edge_distance_trees
                         : new_automatic_geometry->automatic_edge_distance_trees)
          .emplace(reader.idx, tree);
    }
  }
  for (const auto &[key, coverage] : ownership_coverage)
  {
    MFEM_VERIFY(
        coverage.configured == coverage.expected,
        "Incomplete interface ownership partition: every file slot must be configured!");
  }
  TrimEdgeDistanceTrees(new_automatic_geometry.get());
  if (automatic_geometry && !*automatic_geometry && new_automatic_geometry &&
      !new_automatic_geometry->automatic_edge_distance_trees.empty())
  {
    *automatic_geometry = std::move(new_automatic_geometry);
  }

  // FarField postprocessing.
  MFEM_VERIFY(postpro.farfield.empty() || problem_type == ProblemType::DRIVEN ||
                  problem_type == ProblemType::EIGENMODE,
              "Far-field extraction is only available for driven and eigenmode problems!");

  // Check the materials on the far-field surface. The Stratton-Chu integrand assumes an
  // isotropic medium, and on an interior surface it uses the medium of the traced side for
  // both sides, which must then be the same (same speed of light, and the same material if
  // its permittivity depends on frequency). Both sides of each
  // boundary element are checked, including face neighbor elements on parallel interfaces,
  // and the result is combined across processes so that all of them fail consistently.
  if (!postpro.farfield.empty())
  {
    const auto &mesh = *nd_fespace.GetParMesh();
    const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    const int attr_max = mesh.attributes.Size() ? mesh.attributes.Max() : 0;
    mfem::Array<int> farfield_marker =
        mesh::AttrToMarker(bdr_attr_max, postpro.farfield.attributes);
    // A process only has the materials of its elements and face neighbor elements: check
    // them there, and reduce the result.
    mfem::Array<int> anisotropic(attr_max);
    anisotropic = 0;
    int mismatch[2] = {attr_max + 1, attr_max + 1};
    mfem::FaceElementTransformations FET;
    mfem::IsoparametricTransformation T1, T2;
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
      if (!farfield_marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1,
                                                                       T2);
      const int attr1 = FET.Elem1->Attribute;
      anisotropic[attr1 - 1] = !mat_op.IsIsotropic(attr1);
      if (FET.Elem2)
      {
        const int attr2 = FET.Elem2->Attribute;
        anisotropic[attr2 - 1] = !mat_op.IsIsotropic(attr2);
        // The speed of light is that at ε∞: frequency-dependent materials are the same
        // only as one material, since two models can share ε∞.
        const double c1 = mat_op.GetLightSpeedMax(attr1),
                     c2 = mat_op.GetLightSpeedMax(attr2);
        if (std::abs(c1 - c2) > 1.0e-12 * std::max(c1, c2) ||
            mat_op.GetFrequencyDependentPermittivityModelMaterial(attr1) !=
                mat_op.GetFrequencyDependentPermittivityModelMaterial(attr2))
        {
          // Keep the pair with the smallest attributes, for a deterministic message.
          const auto [a, b] = std::minmax(attr1, attr2);
          if (a < mismatch[0] || (a == mismatch[0] && b < mismatch[1]))
          {
            mismatch[0] = a;
            mismatch[1] = b;
          }
        }
      }
    }
    Mpi::GlobalMax(attr_max, anisotropic.HostReadWrite(), mesh.GetComm());
    {
      // Global pair with the smallest attributes: the smallest first attribute, then the
      // smallest second attribute among the processes which have it.
      const int a_loc = mismatch[0];
      Mpi::GlobalMin(1, &mismatch[0], mesh.GetComm());
      if (a_loc != mismatch[0])
      {
        mismatch[1] = attr_max + 1;
      }
      Mpi::GlobalMin(1, &mismatch[1], mesh.GetComm());
    }
    for (int attr = 1; attr <= attr_max; attr++)
    {
      MFEM_VERIFY(!anisotropic[attr - 1],
                  "FarField requires isotropic materials, but attribute " +
                      std::to_string(attr) + " is not.");
    }
    MFEM_VERIFY(mismatch[0] > attr_max,
                "FarField requires the same material on both sides of an interior surface, "
                "but attributes " +
                    std::to_string(mismatch[0]) + " and " + std::to_string(mismatch[1]) +
                    " have a different speed of light or frequency-dependent "
                    "permittivity.");
  }

  farfield = FarFieldData(postpro.farfield, *nd_fespace.GetParMesh(), bdr_attr_marker);
  if (!farfield.attr_list.IsEmpty())
  {
    for (const auto &[m, attrs] :
         mat_op.SplitCeedBdrAttributesByFrequencyDependentPermittivity(farfield.attr_list)
             .materials)
    {
      farfield_models.push_back(m);
    }
  }
}

SurfacePostOperator::SurfacePostOperator(
    const IoData &iodata, const MaterialOperator &mat_op,
    mfem::ParFiniteElementSpace &h1_fespace, mfem::ParFiniteElementSpace &nd_fespace,
    std::shared_ptr<const SurfacePostGeometry> *automatic_geometry)
  : SurfacePostOperator(iodata.boundaries.postpro, iodata.problem.type, mat_op, h1_fespace,
                        nd_fespace, iodata.boundaries.GetSheetAttributes(),
                        &iodata.boundaries, automatic_geometry,
                        ExclusionEnergyRequested(iodata.solver))
{
}

namespace
{

// The root's numbers on every rank (the numbering of the root's trees). Collective.
std::vector<int> BroadcastRootNumbers(std::vector<int> numbers, MPI_Comm comm)
{
  long long int count = static_cast<long long int>(numbers.size());
  Mpi::Broadcast(1, &count, 0, comm);
  numbers.resize(static_cast<std::size_t>(count));
  Mpi::Broadcast(static_cast<int>(count), numbers.data(), 0, comm);
  return numbers;
}

// FNV-1a 64 over a packed tree's bytes: the check that the tree received is the tree sent.
std::uint64_t PackedDigest(const std::vector<double> &reals,
                           const std::vector<long long int> &ints)
{
  std::uint64_t digest = 14695981039346656037ULL;
  auto Add = [&digest](const void *data, std::size_t bytes)
  {
    const auto *byte = static_cast<const unsigned char *>(data);
    for (std::size_t i = 0; i < bytes; i++)
    {
      digest = (digest ^ byte[i]) * 1099511628211ULL;
    }
  };
  Add(reals.data(), reals.size() * sizeof(double));
  Add(ints.data(), ints.size() * sizeof(long long int));
  return digest;
}

// A tree to rank `to`: its packed form, its digest and `whole_bytes` beside (a tree too
// large for one message: a stop before anything is sent).
void SendTree(const EdgeDistanceTree &tree, std::size_t whole_bytes, int to, MPI_Comm comm)
{
  std::vector<double> reals;
  std::vector<long long int> ints;
  tree.Pack(reals, ints);
  MFEM_VERIFY(reals.size() < static_cast<std::size_t>(std::numeric_limits<int>::max()) &&
                  ints.size() < static_cast<std::size_t>(std::numeric_limits<int>::max()),
              "An edge-distance tree's part is too large for one message!");
  const std::array<long long int, 4> head = {
      static_cast<long long int>(reals.size()), static_cast<long long int>(ints.size()),
      static_cast<long long int>(PackedDigest(reals, ints)),
      static_cast<long long int>(whole_bytes)};
  MPI_Send(head.data(), 4, mpi::DataType<long long int>(), to, 0, comm);
  MPI_Send(reals.data(), static_cast<int>(reals.size()), mpi::DataType<double>(), to, 0,
           comm);
  MPI_Send(ints.data(), static_cast<int>(ints.size()), mpi::DataType<long long int>(), to,
           0, comm);
}

// In place of a tree to rank `to`: its sender stopped (ReceiveTree throws there).
void SendStop(int to, MPI_Comm comm)
{
  const std::array<long long int, 4> head = {-1, 0, 0, 0};
  MPI_Send(head.data(), 4, mpi::DataType<long long int>(), to, 0, comm);
}

// The tree rank `from` sends this rank (SendTree), checked by its digest; `whole_bytes` set.
std::shared_ptr<const EdgeDistanceTree> ReceiveTree(MPI_Comm comm, int from,
                                                    const std::string &label,
                                                    std::size_t &whole_bytes)
{
  std::array<long long int, 4> head{};
  MPI_Recv(head.data(), 4, mpi::DataType<long long int>(), from, 0, comm,
           MPI_STATUS_IGNORE);
  if (head[0] < 0)
  {
    throw std::runtime_error("The edge-distance tree of " + label + " for rank " +
                             std::to_string(Mpi::Rank(comm)) + " was not sent: rank " +
                             std::to_string(from) + ", which cuts it, stopped.");
  }
  std::vector<double> reals(static_cast<std::size_t>(head[0]));
  std::vector<long long int> ints(static_cast<std::size_t>(head[1]));
  MPI_Recv(reals.data(), static_cast<int>(head[0]), mpi::DataType<double>(), from, 0, comm,
           MPI_STATUS_IGNORE);
  MPI_Recv(ints.data(), static_cast<int>(head[1]), mpi::DataType<long long int>(), from, 0,
           comm, MPI_STATUS_IGNORE);
  MFEM_VERIFY(PackedDigest(reals, ints) == static_cast<std::uint64_t>(head[2]),
              "The edge-distance tree of "
                  << label << " received on rank " << Mpi::Rank(comm) << " from rank "
                  << from
                  << " is not the root's (its digest): a defect of the surface post "
                     "set-up's transfer, not of the input: please report it!");
  whole_bytes = static_cast<std::size_t>(head[3]);
  return EdgeDistanceTree::Unpack(reals, ints);
}

// The 7 doubles of a rank's query boxes: a flag (any box), then their exact min and max.
std::array<double, 7> BoundingBoxOf(const std::vector<EdgeDistanceTree::QueryBox> &boxes)
{
  std::array<double, 7> mine{};
  for (const auto &box : boxes)
  {
    for (int d = 0; d < 3; d++)
    {
      mine[1 + d] = mine[0] ? std::min(mine[1 + d], box.min[d]) : box.min[d];
      mine[4 + d] = mine[0] ? std::max(mine[4 + d], box.max[d]) : box.max[d];
    }
    mine[0] = 1.0;
  }
  return mine;
}

// Rank `rank`'s part of the whole tree `whole` for its 7 doubles `b` (BoundingBoxOf): the
// tree cut at PartReachSquared of their box (Trimmed({}, {}) without one).
std::shared_ptr<const EdgeDistanceTree> CutPart(const EdgeDistanceTree &whole,
                                                const std::array<double, 7> &b, int rank,
                                                const std::string &label)
{
  const EdgeDistanceTree::QueryBox box{{b[1], b[2], b[3]}, {b[4], b[5], b[6]}};
  return (b[0] != 0.0) ? whole.Trimmed({box}, {whole.PartReachSquared(box)}, rank, label)
                       : whole.Trimmed({}, {}, rank, label);
}

// The root's whole tree on every helper: packed, broadcast over `helpers` and unpacked on
// each other helper, checked by its digest (an exact copy); `whole_bytes` its heap bytes on
// the root. A stop is kept in `stop` (the root's: its head says so and nothing else is
// sent). Collective over `helpers`; nullptr on the root.
std::shared_ptr<const EdgeDistanceTree> CopyToHelpers(const EdgeDistanceTree *whole,
                                                      const std::string &label,
                                                      MPI_Comm helpers,
                                                      std::size_t &whole_bytes,
                                                      std::string &stop)
{
  const bool root = Mpi::Root(helpers);
  std::vector<double> reals;
  std::vector<long long int> ints;
  std::array<long long int, 5> head = {0, 0, 0, 0, 0};  // sizes, digest, heap bytes, sent
  try
  {
    if (root)
    {
      whole->Pack(reals, ints);
      head = {static_cast<long long int>(reals.size()),
              static_cast<long long int>(ints.size()),
              static_cast<long long int>(PackedDigest(reals, ints)),
              static_cast<long long int>(whole->HeapBytes()), 1};
    }
  }
  catch (const std::exception &error)
  {
    stop = error.what();
  }
  Mpi::Broadcast(5, head.data(), 0, helpers);
  whole_bytes = static_cast<std::size_t>(head[3]);
  if (!head[4])
  {
    stop = root ? stop : "the root's whole tree of " + label + " was not sent";
    return nullptr;
  }
  reals.resize(static_cast<std::size_t>(head[0]));
  ints.resize(static_cast<std::size_t>(head[1]));
  Mpi::BroadcastLarge(head[0], reals.data(), 0, helpers);
  Mpi::BroadcastLarge(head[1], ints.data(), 0, helpers);
  if (root)
  {
    return nullptr;
  }
  try
  {
    MFEM_VERIFY(PackedDigest(reals, ints) == static_cast<std::uint64_t>(head[2]),
                "The edge-distance tree of "
                    << label
                    << " copied to a helper is not the root's (its digest): a defect of "
                       "the surface post set-up's transfer, not of the input: please "
                       "report it!");
    return EdgeDistanceTree::Unpack(reals, ints);
  }
  catch (const std::exception &error)
  {
    stop = error.what();
    return nullptr;
  }
}

// A helper's service to the ranks of its group after it (up to `last`), in rank order:
// each rank's 7 doubles received (BoundingBoxOf; with `wholes`, its wish in the first)
// and its part of the whole tree `whole` sent to it alone (with `wholes`: the whole tree,
// to each rank that wishes it). After a stop (kept in `stop`) a failure header goes in
// place of every tree not yet sent: no rank waits.
void ServeGroup(const EdgeDistanceTree *whole, bool wholes, int last,
                std::size_t whole_bytes, const std::string &label, MPI_Comm comm,
                std::string &stop)
{
  for (int rank = Mpi::Rank(comm) + 1; rank < last; rank++)
  {
    std::array<double, 7> b{};
    MPI_Recv(b.data(), 7, mpi::DataType<double>(), rank, 0, comm, MPI_STATUS_IGNORE);
    if (wholes && b[0] == 0.0)
    {
      continue;  // the rank keeps its trim
    }
    if (stop.empty())
    {
      try
      {
        SendTree(wholes ? *whole : *CutPart(*whole, b, rank, label), whole_bytes, rank,
                 comm);
        continue;
      }
      catch (const std::exception &error)
      {
        stop = error.what();
      }
    }
    SendStop(rank, comm);
  }
}

}  // namespace

// The whole tree's inputs (segments, normals, metadata, in its input order) from the root,
// rebuilt on every other rank (Build is deterministic: the root's tree, node for node) and
// checked against the root's segment count and input digest; the root, which passes its
// tree, gets nullptr. Collective.
std::shared_ptr<const EdgeDistanceTree>
BroadcastWholeEdgeDistanceTree(const EdgeDistanceTree *tree, MPI_Comm comm,
                               const std::string &label)
{
  std::vector<double> reals;
  std::vector<long long int> ints;
  for (std::size_t i = 0; tree && i < tree->Size(); i++)
  {
    const auto &segment = tree->GetSegment(i);
    reals.insert(reals.end(), segment.p0.begin(), segment.p0.end());
    reals.insert(reals.end(), segment.p1.begin(), segment.p1.end());
    if (tree->HasProcessNormals())
    {
      const auto &normal = tree->GetProcessNormal(i);
      reals.insert(reals.end(), normal.begin(), normal.end());
    }
    if (tree->HasMetadata())
    {
      const auto &metadata = tree->GetMetadata(i);
      ints.insert(ints.end(), {metadata.component, metadata.chain, metadata.vertex_types[0],
                               metadata.vertex_types[1]});
      reals.insert(reals.end(), metadata.vertex_distances.begin(),
                   metadata.vertex_distances.end());
    }
  }
  const std::uint64_t digest = tree ? tree->InputDigest() : 0;
  std::array<long long int, 6> sizes = {tree ? static_cast<long long int>(tree->Size()) : 0,
                                        tree && tree->HasProcessNormals(),
                                        tree && tree->HasMetadata(),
                                        static_cast<long long int>(reals.size()),
                                        static_cast<long long int>(ints.size()),
                                        static_cast<long long int>(digest)};
  Mpi::Broadcast(6, sizes.data(), 0, comm);
  reals.resize(static_cast<std::size_t>(sizes[3]));
  ints.resize(static_cast<std::size_t>(sizes[4]));
  Mpi::BroadcastLarge(sizes[3], reals.data(), 0, comm);
  Mpi::BroadcastLarge(sizes[4], ints.data(), 0, comm);
  if (tree)
  {
    return nullptr;
  }
  const auto count = static_cast<std::size_t>(sizes[0]);
  std::vector<mesh::BoundaryEdgeSegment> segments(count);
  std::vector<std::array<double, 3>> normals(sizes[1] ? count : 0);
  std::vector<EdgeDistanceTree::SegmentMetadata> metadata(sizes[2] ? count : 0);
  const double *real = reals.data();
  for (std::size_t i = 0; i < count; i++)
  {
    std::copy(real, real + 3, segments[i].p0.begin());
    std::copy(real + 3, real + 6, segments[i].p1.begin());
    real += 6;
    if (!normals.empty())
    {
      std::copy(real, real + 3, normals[i].begin());
      real += 3;
    }
    if (!metadata.empty())
    {
      const long long int *entry = ints.data() + 4 * i;
      metadata[i].component = static_cast<int>(entry[0]);
      metadata[i].chain = static_cast<int>(entry[1]);
      metadata[i].vertex_types = {static_cast<int>(entry[2]), static_cast<int>(entry[3])};
      std::copy(real, real + 2, metadata[i].vertex_distances.begin());
      real += 2;
    }
  }
  auto rebuilt = std::make_shared<EdgeDistanceTree>(std::move(segments), std::move(normals),
                                                    std::move(metadata));
  const auto root_digest = static_cast<std::uint64_t>(sizes[5]);
  const auto rebuilt_digest = rebuilt->InputDigest();
  MFEM_VERIFY(rebuilt->Size() == static_cast<std::size_t>(sizes[0]) &&
                  rebuilt_digest == root_digest,
              "The edge-distance tree of "
                  << label << " rebuilt on rank " << Mpi::Rank(comm)
                  << " is not the root's (" << rebuilt->Size() << " segments, input digest "
                  << rebuilt_digest << "; the root's " << sizes[0] << ", " << root_digest
                  << "): a defect of the broadcast of the surface post set-up, not of the "
                     "input: please report it!");
  return rebuilt;
}

int EdgeDistanceTreeGroupSize(int ranks)
{
  constexpr int fewest_ranks_with_helpers = 16;
  if (ranks < fewest_ranks_with_helpers)
  {
    return std::max(ranks, 1);
  }
  int k = 1;
  while (static_cast<long long int>(k) * k < ranks)
  {
    k++;
  }
  return (ranks + k - 1) / k;
}

EdgeDistanceTreeShare
ShareEdgeDistanceTree(const std::shared_ptr<const EdgeDistanceTree> &whole,
                      const std::vector<EdgeDistanceTree::QueryBox> &boxes,
                      const std::string &label, MPI_Comm comm, int group_size)
{
  MFEM_VERIFY(group_size >= 1, "An edge-distance tree's share needs a positive group!");
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  const bool root = Mpi::Root(comm);
  const int helper = group_size * (rank / group_size);
  const int last = std::min(helper + group_size, size);
  EdgeDistanceTreeShare share;
  share.whole_bytes = root ? whole->HeapBytes() : 0;
  std::string stop;
  // (a) An exact copy of the root's tree on every other helper (the root alone: none).
  std::shared_ptr<const EdgeDistanceTree> copy;
  if (group_size < size)
  {
    MPI_Comm helpers = MPI_COMM_NULL;
    MPI_Comm_split(comm, helper == rank ? 0 : MPI_UNDEFINED, rank, &helpers);
    if (helpers != MPI_COMM_NULL)
    {
      copy = CopyToHelpers(whole.get(), label, helpers, share.whole_bytes, stop);
      MPI_Comm_free(&helpers);
    }
  }
  const EdgeDistanceTree *source = root ? whole.get() : copy.get();
  // (b) The parts: a helper serves its group, every other rank receives its own; (c) the
  // trims: every rank but the root makes today's reaches and trim on its part.
  std::shared_ptr<const EdgeDistanceTree> trimmed;
  try
  {
    std::shared_ptr<const EdgeDistanceTree> part;
    const auto mine = BoundingBoxOf(boxes);
    if (helper == rank)
    {
      ServeGroup(source, false, last, share.whole_bytes, label, comm, stop);
      part = (root || !stop.empty()) ? nullptr : CutPart(*source, mine, rank, label);
    }
    else
    {
      MPI_Send(mine.data(), 7, mpi::DataType<double>(), helper, 0, comm);
      part = ReceiveTree(comm, helper, label, share.whole_bytes);
    }
    if (part)
    {
      std::vector<double> reaches_squared;
      reaches_squared.reserve(boxes.size());
      for (const auto &box : boxes)
      {
        reaches_squared.push_back(part->TrimReachSquared(box));
      }
      trimmed = part->Trimmed(boxes, reaches_squared, rank, label);
    }
  }
  catch (const std::exception &error)
  {
    if (stop.empty())
    {
      stop = error.what();
    }
  }
  StopEveryRankIfAny(comm, "the edge-distance tree of " + label, stop);
  // (d) A trim that is not smaller than the whole tree (nearly every node kept, its global
  // indices and stubs beside): the rank keeps the whole tree, from its helper (a helper
  // keeps its own copy); every copy is freed with the share.
  share.whole = !root && trimmed->HeapBytes() >= share.whole_bytes;
  share.tree = root ? whole : trimmed;
  try
  {
    if (helper == rank)
    {
      ServeGroup(source, true, last, share.whole_bytes, label, comm, stop);
      share.tree = share.whole ? copy : share.tree;
    }
    else
    {
      const std::array<double, 7> wish = {share.whole ? 1.0 : 0.0};
      MPI_Send(wish.data(), 7, mpi::DataType<double>(), helper, 0, comm);
      std::size_t bytes = 0;
      share.tree = share.whole ? ReceiveTree(comm, helper, label, bytes) : share.tree;
    }
  }
  catch (const std::exception &error)
  {
    stop = error.what();
  }
  StopEveryRankIfAny(comm, "the edge-distance tree of " + label, stop);
  return share;
}

void SurfacePostOperator::TrimEdgeDistanceTrees(SurfacePostGeometry *new_geometry)
{
  auto &mesh = *h1_fespace.GetParMesh();
  MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);
  const auto started = std::chrono::steady_clock::now();
  // The distinct trees in the entries' order (the same on every rank), with the attributes
  // and indices of the entries that query them; a LocalizeEdgeEnergy entry's stays whole.
  struct TreeUse
  {
    std::shared_ptr<const EdgeDistanceTree> tree;
    std::set<int> attributes;
    std::string label = "interfaces";
    bool whole = false;
  };
  std::vector<TreeUse> uses;
  // The use of each entry's two trees (physical, classified): the root's numbering by its
  // trees, sent to every rank (another rank holds no tree of the root alone yet).
  std::vector<int> numbers;
  for (const auto &[idx, data] : eps_surfs)
  {
    for (const auto *tree : {&data.edge_distance_tree, &data.classified_edge_distance_tree})
    {
      auto use = std::find_if(uses.begin(), uses.end(),
                              [tree](const TreeUse &u) { return u.tree == *tree; });
      numbers.push_back(!*tree ? -1 : static_cast<int>(use - uses.begin()));
      if (*tree && use == uses.end())
      {
        uses.push_back(TreeUse{*tree});
      }
    }
  }
  numbers = BroadcastRootNumbers(std::move(numbers), comm);
  uses.clear();
  std::size_t slot = 0;
  for (const auto &[idx, data] : eps_surfs)
  {
    for (const auto *tree : {&data.edge_distance_tree, &data.classified_edge_distance_tree})
    {
      const int number = numbers[slot++];
      if (number < 0)
      {
        continue;
      }
      if (static_cast<std::size_t>(number) >= uses.size())
      {
        uses.resize(number + 1);
      }
      auto use = uses.begin() + number;
      use->tree = use->tree ? use->tree : *tree;
      use->label += (use->label == "interfaces" ? " " : ", ") + std::to_string(idx);
      use->attributes.insert(data.attr_list.begin(), data.attr_list.end());
      use->whole = use->whole || data.localize_edge_energy;
    }
  }
  if (uses.empty())
  {
    return;  // no edge-distance tree (the same on every rank): nothing runs
  }
  // A query box of every own boundary element of the attributes: the box of its nodes,
  // widened by its own diagonal on every side (the points of a curved element).
  auto QueryBoxes = [&mesh](const std::set<int> &attributes)
  {
    std::vector<EdgeDistanceTree::QueryBox> boxes;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      if (!attributes.contains(mesh.GetBdrAttribute(be)))
      {
        continue;
      }
      mfem::IsoparametricTransformation T;
      mesh.GetBdrElementTransformation(be, &T);
      const mfem::DenseMatrix &nodes = T.GetPointMat();
      EdgeDistanceTree::QueryBox box{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
      for (int d = 0; d < nodes.Height(); d++)
      {
        box.min[d] = box.max[d] = nodes(d, 0);
        for (int j = 1; j < nodes.Width(); j++)
        {
          box.min[d] = std::min(box.min[d], nodes(d, j));
          box.max[d] = std::max(box.max[d], nodes(d, j));
        }
      }
      double diagonal_squared = 0.0;
      for (int d = 0; d < 3; d++)
      {
        diagonal_squared += (box.max[d] - box.min[d]) * (box.max[d] - box.min[d]);
      }
      const double widening = std::sqrt(diagonal_squared);
      for (int d = 0; d < nodes.Height(); d++)
      {
        box.min[d] -= widening;
        box.max[d] += widening;
      }
      boxes.push_back(box);
    }
    return boxes;
  };
  // Every holder of use `number` (its entries' slots, the new AMR cache by entry) holds
  // `to`.
  auto Replace = [this, new_geometry,
                  &numbers](int number, const std::shared_ptr<const EdgeDistanceTree> &to)
  {
    std::size_t slot = 0;
    for (auto &[idx, data] : eps_surfs)
    {
      for (const bool classified : {false, true})
      {
        if (numbers[slot++] != number)
        {
          continue;
        }
        (classified ? data.classified_edge_distance_tree : data.edge_distance_tree) = to;
        if (!new_geometry)
        {
          continue;
        }
        auto &cache = classified ? new_geometry->classified_edge_distance_trees
                                 : new_geometry->automatic_edge_distance_trees;
        if (auto found = cache.find(idx); found != cache.end())
        {
          found->second = to;
        }
      }
    }
  };
  std::size_t trees = 0, whole_trees = 0;
  double segments = 0.0, root_bytes = 0.0;
  std::array<double, 3> others{0.0, 0.0, 0.0};  // kept segments, bytes before, bytes after
  for (std::size_t number = 0; number < uses.size(); number++)
  {
    const auto &use = uses[number];
    if (use.whole)
    {
      whole_trees++;
      continue;
    }
    trees++;
    // The root keeps its whole tree; every other rank keeps of its part what its own
    // boundary elements can query: today's reaches and trim, made on the part (the parts
    // cut by the helpers, ShareEdgeDistanceTree; a stop told on every rank).
    const auto boxes =
        root ? std::vector<EdgeDistanceTree::QueryBox>{} : QueryBoxes(use.attributes);
    const auto share = ShareEdgeDistanceTree(root ? use.tree : nullptr, boxes, use.label,
                                             comm, EdgeDistanceTreeGroupSize(Mpi::Size(comm)));
    if (root)
    {
      segments += static_cast<double>(use.tree->Size());
      root_bytes += static_cast<double>(use.tree->HeapBytes());
      continue;
    }
    others[0] += static_cast<double>(share.tree->KeptSize());
    others[1] += static_cast<double>(share.whole_bytes);
    others[2] += static_cast<double>(share.whole ? share.whole_bytes : share.tree->HeapBytes());
    Replace(static_cast<int>(number), share.tree);
  }
  // The count line: trees and segments are global (the same at every rank count).
  Mpi::GlobalSum(3, others.data(), comm);
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  constexpr double mib = 1024.0 * 1024.0;
  const int ranks = Mpi::Size(comm);
  if (trees > 0 && ranks == 1)
  {
    Mpi::Print(comm,
               "  Edge-distance trees: {:d} trees of {:.0f} segments, whole ({:.1f} MiB)\n",
               trees, segments, root_bytes / mib);
  }
  else if (trees > 0)
  {
    const double all = segments * (ranks - 1);
    Mpi::Print(
        comm,
        "  Edge-distance trees: {:d} trees of {:.0f} segments; the other {:d} ranks keep "
        "{:.0f} of {:.0f} ({:.2f} %), {:.1f} of {:.1f} MiB; the root keeps them whole "
        "({:.1f} MiB) ({:.2f} s)\n",
        trees, segments, ranks - 1, others[0], all, 100.0 * others[0] / all,
        others[2] / mib, others[1] / mib, root_bytes / mib, seconds);
  }
  if (whole_trees > 0)
  {
    Mpi::Print(comm,
               "  Edge-distance trees: {:d} LocalizeEdgeEnergy trees whole on every rank\n",
               whole_trees);
  }
}

SurfacePostOperator::~SurfacePostOperator()
{
  // On the world communicator: the spaces may be gone; the tally is the same on every rank.
  if (edge_locate_tally.lists > 0)
  {
    Mpi::Print(
        "  Edge-distance trees: {:d} portion lists located on the root ({:d} portions, "
        "{:.2f} MiB broadcast; the largest {:d} portions)\n",
        edge_locate_tally.lists, edge_locate_tally.portions,
        static_cast<double>(edge_locate_tally.bytes) / (1024.0 * 1024.0),
        edge_locate_tally.largest);
  }
}

std::complex<double> SurfacePostOperator::GetSurfaceFlux(int idx, const GridFunction *E,
                                                         const GridFunction *B,
                                                         double omega) const
{
  // For complex-valued fields, output the separate real and imaginary parts for the time-
  // harmonic quantity. For power flux (Poynting vector), output only the stationary real
  // part, time-averaged for complex peak phasors. For the electric flux of a
  // complex field in a lossy dielectric, D = ε E with the complex permittivity
  // ε = Re{ε} + i Im{ε} (Im{ε} = -Re{ε} tan δ): the Im{ε}-weighted flux F'' of the same
  // field adds as Φ = F'(E) + i F''(E), i.e. Φ_r = F'(E_r) - F''(E_i), Φ_i = F'(E_i) +
  // F''(E_r). A frequency-dependent material uses its complete permittivity ε(iω) at the
  // frequency ω of the fields, including the loss of its model. A user conductivity is a
  // free current, not part of D.
  auto it = flux_surfs.find(idx);
  MFEM_VERIFY(it != flux_surfs.end(),
              "Unknown surface flux postprocessing index requested!");
  const bool has_imag = (E) ? E->HasImag() : B->HasImag();
  const bool complex_permittivity =
      (it->second.type == SurfaceFlux::ELECTRIC && has_imag &&
       (mat_op.HasLossTangent() || mat_op.HasFrequencyDependentPermittivity()));
  const bool frequency_dependent = (it->second.type == SurfaceFlux::ELECTRIC &&
                                    mat_op.HasFrequencyDependentPermittivity());
  const double power_weight = (it->second.type == SurfaceFlux::POWER)
                                  ? electromagnetics::TimeAverageWeight(has_imag)
                                  : 1.0;
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, it->second.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-call
  // boundary LinearForm assembly in the legacy coefficient path.
  auto &func = flux_funcs[idx];
  if (!func)
  {
    func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, E ? E->ParFESpace() : nullptr,
        B ? B->ParFESpace() : nullptr, mat_op, it->second.type, it->second.two_sided,
        it->second.center);
  }
  if (func && func->IsValid())
  {
    std::complex<double> flux = func->EvalFlux(E, B, omega);
    if (complex_permittivity)
    {
      auto &func_imag = flux_funcs_imag[idx];
      if (!func_imag)
      {
        func_imag = std::make_unique<SurfaceFunctional>(
            mat_op.GetMesh(), attr_marker, E->ParFESpace(), nullptr, mat_op,
            it->second.type, it->second.two_sided, it->second.center,
            /*imag_permittivity*/ true);
      }
      MFEM_VERIFY(func_imag && func_imag->IsValid(),
                  "libCEED postprocessing was expected for the lossy electric surface "
                  "flux, but SurfaceFunctional could not assemble!");
      flux += 1i * func_imag->EvalFlux(E, B, omega);
    }
    return power_weight * flux;
  }
  if (IsSupportedSurfaceFluxDimension(mesh))
  {
    RequireCeedSurfaceFunctional(func.get(), "3D surface flux");
  }

  // The legacy path evaluates the same permittivity tables as the libCEED functionals.
  mfem::DenseTensor eps_real, eps_imag;
  if (frequency_dependent)
  {
    MFEM_VERIFY(omega > 0.0, "The electric flux of a frequency-dependent material requires "
                             "a positive frequency!");
    eps_real = mat_op.EvaluatePermittivityReal(omega);
    eps_imag = mat_op.EvaluatePermittivityImag(omega);
  }
  else
  {
    eps_real = mat_op.GetPermittivityReal();
    eps_imag = mat_op.GetPermittivityImag();
  }
  auto Integrate = [&](const mfem::ParGridFunction *Ei, const mfem::ParGridFunction *Bi,
                       bool imag_permittivity)
  {
    auto f = it->second.GetCoefficient(Ei, Bi, mat_op,
                                       imag_permittivity ? &eps_imag : &eps_real);
    return GetLocalSurfaceIntegral(*f, attr_marker);
  };
  std::complex<double> dot(
      Integrate(E ? &E->Real() : nullptr, B ? &B->Real() : nullptr, false), 0.0);
  if (has_imag)
  {
    double doti = Integrate(E ? &E->Imag() : nullptr, B ? &B->Imag() : nullptr, false);
    if (it->second.type == SurfaceFlux::POWER)
    {
      dot += doti;
    }
    else
    {
      dot.imag(doti);
    }
    if (complex_permittivity)
    {
      dot += 1i * std::complex<double>(Integrate(&E->Real(), nullptr, true),
                                       Integrate(&E->Imag(), nullptr, true));
    }
  }
  Mpi::GlobalSum(1, &dot, (E) ? E->GetComm() : B->GetComm());
  return power_weight * dot;
}

double SurfacePostOperator::GetInterfaceLossTangent(int idx) const
{
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  return it->second.tandelta;
}

template <typename Visit>
void SurfacePostOperator::WalkOwnedInterfaceSamples(const OwnedInterfaceSamples &samples,
                                                    Visit &&visit) const
{
  auto &mesh = *h1_fespace.GetParMesh();
  mfem::ElementTransformation *T = nullptr;
  for (std::size_t k = 0; k < samples.Count(); k++)
  {
    if (k == 0 || samples.elements[k] != samples.elements[k - 1])
    {
      T = mesh.GetBdrElementTransformation(samples.elements[k]);
    }
    const auto &ip = samples.rules[k]->IntPoint(samples.points[k]);
    T->SetIntPoint(&ip);
    visit(k, *T, ip);
  }
}

bool SurfacePostOperator::UsesFrequencyDependentSubstrate(
    const InterfaceDielectricData &data) const
{
  return data.type == InterfaceDielectric::MS && mat_op.HasFrequencyDependentPermittivity();
}

double SurfacePostOperator::GetInterfaceElectricFieldEnergy(int idx, const GridFunction &E,
                                                            double omega,
                                                            const GridFunction *D) const
{
  // The interface energy integrands are 1/2 t ε |E|² (and variants); for complex peak
  // phasors the reported energy is the time average over one period.
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  const double weight = electromagnetics::TimeAverageWeight(E.HasImag());
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, it->second.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-call
  // boundary LinearForm assembly in the legacy coefficient path.
  // It evaluates the plain interface energy density with the same two-sided sheet rule
  // (sum_sides_marker) as the coefficient; an entry with recovered flux, an ownership
  // slot, a region, its own ownership quadrature order, or on an axisymmetric mesh (the
  // revolution measure) keeps the coefficient path, which the edge / partitioned /
  // response energies of the entry share. So does an entry with edge distances (the
  // entries the response correction and its coverage accounting act on): its within-R
  // energy W (this energy minus the edge energy outside R) and the coverage partition's
  // within-R total must come from the same quadrature, else their closure residual is
  // quadrature error instead of round-off (P4 FM3 merge interaction; ruling 2036 (2)).
  const bool coefficient_path = it->second.flux_recovery || it->second.ownership ||
                                it->second.region ||
                                it->second.ownership_quadrature_order > 0 ||
                                !it->second.edge_distances.empty() || axisymmetric;
  if (!coefficient_path)
  {
    auto &func = eps_funcs[idx];
    if (!func)
    {
      func = std::make_unique<SurfaceFunctional>(
          mat_op.GetMesh(), attr_marker, *E.ParFESpace(), mat_op, it->second.type,
          it->second.t, it->second.epsilon, &it->second.sum_sides_marker);
    }
    if (func && func->IsValid())
    {
      return weight * func->Eval(E, omega);
    }
    if (IsSupportedSurfaceFunctionalDimension(mesh))
    {
      RequireCeedSurfaceFunctional(func.get(), "interface dielectric postprocessing");
    }
  }

  // A frequency-dependent substrate of an MS interface uses |D_n| = |ε(iω)| |E_n|.
  std::optional<mfem::DenseTensor> epsilon_s;
  if (UsesFrequencyDependentSubstrate(it->second))
  {
    epsilon_s = MetalSubstratePermittivity(mat_op, omega);
  }
  const mfem::DenseTensor *substrate = epsilon_s ? &*epsilon_s : nullptr;
  double dot = 0.0;
  if (it->second.ownership)
  {
    // The owned-sample cache (P10d): the terms w x f of the filtered walk below at the
    // points it keeps, in its order (a dropped point adds exactly +-0).
    const auto &samples = GetOwnedInterfaceSamples(idx);
    auto f = it->second.GetUnfilteredCoefficient(
        E, D, mat_op, InterfaceDielectricComponent::TOTAL, substrate);
    WalkOwnedInterfaceSamples(
        samples,
        [&](std::size_t k, mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
        {
          const double value = samples.owned[k] ? f->Eval(T, ip) : 0.0;
          dot += samples.weights[k] * value;
        });
  }
  else
  {
    auto f = it->second.GetCoefficient(E, D, mat_op, InterfaceDielectricComponent::TOTAL,
                                       true, substrate);
    dot = GetLocalSurfaceIntegral(*f, attr_marker, it->second.ownership_quadrature_order);
  }
  Mpi::GlobalSum(1, &dot, E.GetComm());
  return weight * dot;
}

std::vector<SurfacePostOperator::InterfaceEdgeEnergy>
SurfacePostOperator::GetInterfaceEdgeElectricFieldEnergies(int idx, const GridFunction &E,
                                                           const GridFunction *D) const
{
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  const auto &data = it->second;
  if (data.edge_distances.empty())
  {
    return {};
  }

  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);

  std::vector<InterfaceEdgeEnergy> energies;
  energies.reserve(data.edge_distances.size());
  std::vector<double> local_energy(2 * data.edge_distances.size());
  if (data.ownership)
  {
    // The owned-sample cache (P10d): per kept point ONE value of the unfiltered coefficient
    // (pure: the 2n filtered walks below evaluate the same) and the terms w x (window x f)
    // of those walks, each integral in their order.
    const auto &samples = GetOwnedInterfaceSamples(idx);
    auto f = data.GetUnfilteredCoefficient(E, D, mat_op);
    const std::size_t window_count = local_energy.size();
    WalkOwnedInterfaceSamples(
        samples,
        [&](std::size_t k, mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
        {
          const double value = samples.owned[k] ? f->Eval(T, ip) : 0.0;
          const double weight = samples.weights[k];
          const double *windows = samples.windows.data() + window_count * k;
          for (std::size_t j = 0; j < window_count; j++)
          {
            local_energy[j] += OwnedEdgeEnergyTerm(weight, windows[j], value);
          }
        });
  }
  else
  {
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    for (std::size_t i = 0; i < data.edge_distances.size(); i++)
    {
      const double distance = data.edge_distances[i];
      EdgeDistanceCoefficient outside(*coefficient, *data.edge_distance_tree, distance,
                                      mfem::infinity(), data.edge_distance_smoothing);
      EdgeDistanceCoefficient annulus(*coefficient, *data.edge_distance_tree, distance,
                                      2.0 * distance, data.edge_distance_smoothing);
      local_energy[2 * i] =
          GetLocalSurfaceIntegral(outside, attr_marker, data.ownership_quadrature_order);
      local_energy[2 * i + 1] =
          GetLocalSurfaceIntegral(annulus, attr_marker, data.ownership_quadrature_order);
    }
  }
  Mpi::GlobalSum(static_cast<int>(local_energy.size()), local_energy.data(), E.GetComm());
  ApplyTimeAverage(E, local_energy);
  for (std::size_t i = 0; i < data.edge_distances.size(); i++)
  {
    energies.push_back(
        {data.edge_distances[i], local_energy[2 * i], local_energy[2 * i + 1]});
  }
  return energies;
}

std::pair<double, std::vector<SurfacePostOperator::InterfaceEdgeEnergy>>
SurfacePostOperator::GetInterfaceElectricFieldEnergyAndEdgeEnergies(
    int idx, const GridFunction &E, double omega, const GridFunction *D) const
{
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  const auto &data = it->second;
  // The energy's coefficient equals the edge energies' (TOTAL, no substrate table) unless
  // an MS substrate is frequency dependent: then, and off the cache, the two calls.
  if (!data.ownership || data.edge_distances.empty() ||
      UsesFrequencyDependentSubstrate(data))
  {
    const double energy = GetInterfaceElectricFieldEnergy(idx, E, omega, D);
    return {energy, GetInterfaceEdgeElectricFieldEnergies(idx, E, D)};
  }
  // ONE field evaluation per kept point for the energy and the 2n edge energies: each
  // integral's terms as in the two calls (w x f; w x (window x f)), in the cached order.
  const auto &samples = GetOwnedInterfaceSamples(idx);
  auto f = data.GetUnfilteredCoefficient(E, D, mat_op);
  double dot = 0.0;
  std::vector<double> local_energy(2 * data.edge_distances.size());
  const std::size_t window_count = local_energy.size();
  WalkOwnedInterfaceSamples(
      samples,
      [&](std::size_t k, mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
      {
        const double value = samples.owned[k] ? f->Eval(T, ip) : 0.0;
        const double weight = samples.weights[k];
        dot += weight * value;
        const double *windows = samples.windows.data() + window_count * k;
        for (std::size_t j = 0; j < window_count; j++)
        {
          local_energy[j] += OwnedEdgeEnergyTerm(weight, windows[j], value);
        }
      });
  Mpi::GlobalSum(1, &dot, E.GetComm());
  const double energy = electromagnetics::TimeAverageWeight(E.HasImag()) * dot;
  Mpi::GlobalSum(static_cast<int>(local_energy.size()), local_energy.data(), E.GetComm());
  ApplyTimeAverage(E, local_energy);
  std::vector<InterfaceEdgeEnergy> edges;
  edges.reserve(data.edge_distances.size());
  for (std::size_t i = 0; i < data.edge_distances.size(); i++)
  {
    edges.push_back({data.edge_distances[i], local_energy[2 * i], local_energy[2 * i + 1]});
  }
  return {energy, edges};
}

std::map<int, SurfacePostOperator::UncoveredEdgeEnergy>
SurfacePostOperator::GetInterfaceUncoveredEdgeEnergies(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    const std::vector<UncoveredPerimeterPortion> &portions) const
{
  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::map<int, UncoveredEdgeEnergy> energies;
  std::vector<double> local_energies;
  std::vector<std::pair<int, std::string>> entries;  // (interface, type) per local energy
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(!data.edge_distances.empty() && data.edge_distance_tree,
                "Uncovered-requirement energies require a matching edge distance!");
    energies.emplace(idx, UncoveredEdgeEnergy{});
    if (portions.empty())
    {
      continue;
    }
    const double radius = data.edge_distances.back();
    const UncoveredEdgeIntervals intervals(
        EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally}, *data.edge_distance_tree,
        portions, kSignatureParameterToleranceOverRadius * radius);
    if (intervals.types.empty())
    {
      continue;
    }
    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    for (std::size_t type = 0; type < intervals.types.size(); type++)
    {
      UncoveredEdgeCoefficient uncovered(*coefficient, *data.edge_distance_tree, intervals,
                                         radius, data.edge_distance_smoothing,
                                         static_cast<int>(type));
      local_energies.push_back(
          GetLocalSurfaceIntegral(uncovered, attr_marker, data.ownership_quadrature_order));
      entries.emplace_back(idx, intervals.types[type]);
    }
  }
  if (!local_energies.empty())
  {
    Mpi::GlobalSum(static_cast<int>(local_energies.size()), local_energies.data(),
                   E.GetComm());
  }
  ApplyTimeAverage(E, local_energies);
  for (std::size_t i = 0; i < entries.size(); i++)
  {
    auto &energy = energies.at(entries[i].first);
    energy.by_type[entries[i].second] += local_energies[i];
    energy.energy += local_energies[i];
  }
  return energies;
}

std::map<int, std::map<std::string, double>>
SurfacePostOperator::GetInterfacePartitionedEdgeEnergies(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    PerimeterPortionView portions) const
{
  // PatchEnergy (decision 922 B-1): the physical tree, the remainder "unclaimed".
  return PartitionInterfaceEdgeEnergies(indices, E, D, portions, false, "unclaimed");
}

std::map<int, std::map<std::string, double>>
SurfacePostOperator::GetInterfaceClassifiedEdgeEnergies(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    const std::vector<UncoveredPerimeterPortion> &portions) const
{
  // The exclusion-energy export (decision 1076): the classified tree, the remainder
  // "Claimed".
  return PartitionInterfaceEdgeEnergies(indices, E, D, portions, true, "Claimed");
}

std::map<int, std::map<std::string, double>>
SurfacePostOperator::PartitionInterfaceEdgeEnergies(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    PerimeterPortionView portions, bool classified,
    const std::string &remainder_label) const
{
  // One integral per (interface, group) and one for the remainder; the groups come from
  // the exact piece partition of the portions on the selected tree.
  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::map<int, std::map<std::string, double>> energies;
  std::vector<double> local_energies;
  std::vector<std::pair<int, std::string>> entries;
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(!data.edge_distances.empty() && data.edge_distance_tree,
                "Partitioned edge energies require a matching edge distance!");
    MFEM_VERIFY(!classified || data.classified_edge_distance_tree,
                "The exclusion-energy export requires the classified edge tree of an "
                "automatic-edge interface (interface "
                    << idx << " has none)!");
    const EdgeDistanceTree &tree =
        classified ? *data.classified_edge_distance_tree : *data.edge_distance_tree;
    energies.emplace(idx, std::map<std::string, double>{});
    const double radius = data.edge_distances.back();
    const UncoveredEdgeIntervals intervals(
        EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally}, tree, portions,
        kSignatureParameterToleranceOverRadius * radius);
    const PartitionedEdgePieces pieces(intervals);
    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    for (std::size_t group = 0; group <= pieces.groups.size(); group++)
    {
      PartitionedEdgeCoefficient partitioned(*coefficient, tree, pieces, radius,
                                             data.edge_distance_smoothing,
                                             static_cast<int>(group));
      local_energies.push_back(GetLocalSurfaceIntegral(partitioned, attr_marker,
                                                       data.ownership_quadrature_order));
      entries.emplace_back(idx, group < pieces.groups.size() ? pieces.groups[group]
                                                             : remainder_label);
    }
  }
  if (!local_energies.empty())
  {
    Mpi::GlobalSum(static_cast<int>(local_energies.size()), local_energies.data(),
                   E.GetComm());
  }
  ApplyTimeAverage(E, local_energies);
  for (std::size_t i = 0; i < entries.size(); i++)
  {
    energies.at(entries[i].first)[entries[i].second] += local_energies[i];
  }
  return energies;
}

std::map<int, std::map<std::pair<std::string, std::string>, double>>
SurfacePostOperator::GetInterfaceUncoveredFeatureEdgeEnergies(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    const std::vector<UncoveredPerimeterPortion> &portions) const
{
  // Per type (in the order of first appearance) the type's portions relabelled by feature:
  // the token "m<feature>" makes PartitionedEdgePieces order a union label by feature id.
  std::vector<std::string> types;
  std::vector<std::vector<UncoveredPerimeterPortion>> portions_by_type;
  for (const auto &portion : portions)
  {
    auto type = std::find(types.begin(), types.end(), portion.type);
    if (type == types.end())
    {
      types.push_back(portion.type);
      portions_by_type.emplace_back();
      type = std::prev(types.end());
    }
    auto relabelled = portion;
    relabelled.type = "m" + std::to_string(portion.feature);
    portions_by_type[type - types.begin()].push_back(std::move(relabelled));
  }
  auto FeatureLabel = [](const std::string &label)
  {
    // "m12+m40" -> "12+40".
    std::string features;
    for (std::size_t i = 0; i < label.size(); i++)
    {
      if (label[i] == 'm' && (i == 0 || label[i - 1] == '+'))
      {
        continue;
      }
      features += label[i];
    }
    return features;
  };
  auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::map<int, std::map<std::pair<std::string, std::string>, double>> energies;
  std::vector<double> local_energies;
  std::vector<std::tuple<int, std::size_t, std::string>>
      entries;  // (interface, type, label)
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(!data.edge_distances.empty() && data.edge_distance_tree,
                "Uncovered feature energies require a matching edge distance!");
    energies.emplace(idx, std::map<std::pair<std::string, std::string>, double>{});
    const EdgeDistanceTree &tree = *data.edge_distance_tree;
    const double radius = data.edge_distances.back();
    std::vector<PartitionedEdgePieces> pieces;
    std::vector<std::size_t> offsets;  // the type's first entry in local_energies
    for (std::size_t type = 0; type < types.size(); type++)
    {
      const UncoveredEdgeIntervals intervals(
          EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally}, tree,
          portions_by_type[type], kSignatureParameterToleranceOverRadius * radius);
      pieces.emplace_back(intervals);
      offsets.push_back(local_energies.size());
      for (const auto &label : pieces.back().groups)
      {
        local_energies.push_back(0.0);
        entries.emplace_back(idx, type, FeatureLabel(label));
      }
    }
    if (entries.empty() || std::get<0>(entries.back()) != idx)
    {
      continue;  // no portion on this interface's perimeter
    }
    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    const int quadrature_order = data.ownership_quadrature_order;
    const std::optional<OwnershipQuadrature> ownership_rules =
        quadrature_order > 0 ? std::optional<OwnershipQuadrature>(quadrature_order)
                             : std::nullopt;
    mfem::Vector point(mesh.SpaceDimension());
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
      {
        continue;
      }
      auto *T = mesh.GetBdrElementTransformation(be);
      const auto geometry = h1_fespace.GetBE(be)->GetGeomType();
      const mfem::IntegrationRule &rule =
          ownership_rules
              ? ownership_rules->Get(geometry)
              : mfem::IntRules.Get(geometry, fem::DefaultIntegrationOrder::Get(*T));
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
        const auto &ip = rule.IntPoint(q);
        T->SetIntPoint(&ip);
        T->Transform(ip, point);
        const auto nearest = tree.Nearest(point);
        const double within =
            1.0 - EdgeDistanceOutsideWeight(std::sqrt(nearest.distance_squared), radius,
                                            data.edge_distance_smoothing);
        if (within <= 0.0)
        {
          continue;
        }
        // PartitionedEdgeCoefficient's foot test, per type.
        const auto &segment = tree.GetSegment(nearest.segment);
        double length2 = 0.0, projection = 0.0;
        for (int d = 0; d < point.Size(); d++)
        {
          const double chord = segment.p1[d] - segment.p0[d];
          length2 += chord * chord;
          projection += (point(d) - segment.p0[d]) * chord;
        }
        const double foot = std::clamp(projection / length2, 0.0, 1.0) * std::sqrt(length2);
        std::optional<double> value;
        for (std::size_t type = 0; type < types.size(); type++)
        {
          const auto list = pieces[type].by_segment.find(nearest.segment);
          if (list == pieces[type].by_segment.end() || list->second.empty())
          {
            continue;
          }
          auto piece = std::upper_bound(list->second.begin(), list->second.end(), foot,
                                        [](double x, const auto &p) { return x < p.a; });
          if (piece == list->second.begin())
          {
            continue;
          }
          piece = std::prev(piece);
          const bool last = std::next(piece) == list->second.end();
          if (!(foot >= piece->a && (foot < piece->b || (last && foot == piece->b))))
          {
            continue;
          }
          if (!value)
          {
            value = PhysicalQuadratureWeight(*T, ip, axisymmetric) *
                    (within * coefficient->Eval(*T, ip));
          }
          local_energies[offsets[type] + piece->group] += *value;
        }
      }
    }
  }
  if (!local_energies.empty())
  {
    Mpi::GlobalSum(static_cast<int>(local_energies.size()), local_energies.data(),
                   E.GetComm());
  }
  ApplyTimeAverage(E, local_energies);
  for (std::size_t i = 0; i < entries.size(); i++)
  {
    const auto &[idx, type, label] = entries[i];
    energies.at(idx)[{types[type], label}] += local_energies[i];
  }
  return energies;
}

bool SurfacePostOperator::PointInsideContextBox(const mfem::Vector &point,
                                                const CoverageContextBox &box)
{
  // LineInsideBox's frame arithmetic at one point: strictly inside on every frame axis.
  for (int k = 0; k < 3; k++)
  {
    double o = 0.0;
    for (int d = 0; d < point.Size(); d++)
    {
      o += point(d) * box.axes[k][d];
    }
    if (!(o > box.frame_min[k] && o < box.frame_max[k]))
    {
      return false;
    }
  }
  return true;
}

std::pair<SurfacePostOperator::ClaimEndMatch, double>
SurfacePostOperator::ClassifyClaimEnd(const std::array<double, 3> &p,
                                      const std::array<double, 3> &v, double radius)
{
  bool exact = true, roundoff = true;
  double distance2 = 0.0;
  for (int d = 0; d < 3; d++)
  {
    const double difference = p[d] - v[d];
    exact = exact && difference == 0.0;
    roundoff =
        roundoff && std::abs(difference) <= kClaimEndRoundoffUlps *
                                                std::numeric_limits<double>::epsilon() *
                                                std::max(std::abs(v[d]), radius);
    distance2 += difference * difference;
  }
  const double distance = std::sqrt(distance2);
  const ClaimEndMatch match = exact      ? ClaimEndMatch::EXACT
                              : roundoff ? ClaimEndMatch::ROUNDOFF
                              : distance <= kSupportEndCoincidenceOverRadius * radius
                                  ? ClaimEndMatch::NEAR
                                  : ClaimEndMatch::BEYOND;
  return {match, distance};
}

std::map<int, SurfacePostOperator::InterfacePerimeterLengths>
SurfacePostOperator::GetInterfacePerimeterLengths(
    const std::set<int> &indices, const std::vector<PerimeterPortionView> &lists) const
{
  std::map<int, InterfacePerimeterLengths> lengths;
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    auto &entry = lengths[idx];
    entry.lists.assign(lists.size(), 0.0);
    if (data.edge_distances.empty() || !data.edge_distance_tree)
    {
      continue;
    }
    // The total over every segment: on the root's whole tree (another rank's is trimmed),
    // broadcast.
    const EdgeDistanceTree &tree = *data.edge_distance_tree;
    const bool root = Mpi::Root(h1_fespace.GetComm());
    for (std::size_t i = 0; root && i < tree.Size(); i++)
    {
      const auto &segment = tree.GetSegment(i);
      double length2 = 0.0;
      for (int d = 0; d < 3; d++)
      {
        length2 += (segment.p1[d] - segment.p0[d]) * (segment.p1[d] - segment.p0[d]);
      }
      entry.total += std::sqrt(length2);
    }
    Mpi::Broadcast(1, &entry.total, 0, h1_fespace.GetComm());
    const double radius = data.edge_distances.back();
    for (std::size_t k = 0; k < lists.size(); k++)
    {
      if (lists[k].Empty())
      {
        continue;
      }
      const UncoveredEdgeIntervals intervals(
          EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally}, tree, lists[k],
          kSignatureParameterToleranceOverRadius * radius);
      for (const auto &[segment, pieces] : intervals.by_segment)
      {
        std::vector<std::pair<double, double>> sorted;
        for (const auto &piece : pieces)
        {
          sorted.emplace_back(piece.a, piece.b);
        }
        std::sort(sorted.begin(), sorted.end());
        double a = sorted.front().first, b = sorted.front().second;
        for (const auto &[a1, b1] : sorted)
        {
          if (a1 > b)
          {
            entry.lists[k] += b - a;
            a = a1;
            b = b1;
          }
          else
          {
            b = std::max(b, b1);
          }
        }
        entry.lists[k] += b - a;
      }
    }
  }
  return lengths;
}

std::map<int, SurfacePostOperator::InterfaceCoveragePartition>
SurfacePostOperator::GetInterfaceCoveragePartition(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    const std::vector<CoveragePartitionClass> &kept_classes, PerimeterPortionView served,
    const std::vector<CoveragePartitionClass> &remainder_classes,
    const CoverageDroppedWindows *dropped_windows,
    const std::set<int> &excluded_patches) const
{
  // Per interface the local bins in a fixed order (identical on every rank: the portion
  // lists are): per kept class its piece groups, the served groups, the remainder and the
  // within-R total; ONE reduction for all of them. Rulings 2276 / 2277: the bins of the
  // dropped windows' context list and of the unclaimed kinds are a SECOND array with its
  // own reduction, so that the first array and its reduction are those of a run without
  // them.
  auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  struct InterfaceBins
  {
    int idx = 0;
    std::vector<PartitionedEdgePieces> pieces;  // the kept classes, then the served claims
    std::vector<std::size_t> offsets;           // each one's first bin
    std::size_t unclaimed = 0, within = 0;
    // Rulings 1714 / 1715: the served claims' and the kept classes' end census; `stake`
    // = the first of the 4 bins of the energy at those segment ends (served round-off /
    // near, kept round-off / near).
    ClaimEndCheck served_check, kept_check;
    std::size_t stake = 0;
    // Ruling 2276: the dropped windows' inside pieces, per piece group its candidate boxes
    // (ascending indices into CoverageDroppedWindows::boxes) and its first bin of the
    // second array: per candidate b, held by b alone and held by b first with others
    // (their holders OR-ed into overlap_masks from `masks`), then the beyond bin. `kinds` =
    // the 4 bins kept-inside-box, claim end, no claims, elsewhere; `kept_list` = the index
    // of the dropped windows' kept class (none: the largest size_t). Ruling 2295 (A): a
    // holder whose patch is excluded at this measurement is no candidate; per piece group
    // `excluded` lists such holders, and a group with any has one more bin after the beyond
    // bin (inside a box whose model is excluded).
    std::optional<PartitionedEdgePieces> context;
    std::vector<std::vector<std::size_t>> candidates, excluded;
    std::vector<std::size_t> context_bins, masks;
    std::size_t kinds = 0, kept_list = 0;
  };
  std::vector<InterfaceBins> bins;
  std::vector<double> local_energies, extra_energies;
  std::vector<std::uint64_t> overlap_masks;
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(!data.edge_distances.empty() && data.edge_distance_tree,
                "The coverage partition requires a matching edge distance!");
    const EdgeDistanceTree &tree = *data.edge_distance_tree;
    const double radius = data.edge_distances.back();
    const double tolerance = kSignatureParameterToleranceOverRadius * radius;
    auto &interface = bins.emplace_back();
    interface.idx = idx;
    interface.served_check.radius = interface.kept_check.radius = radius;
    interface.served_check.snap = true;  // ruling 1714 (B): the served claims only
    auto AddPieces = [&](PerimeterPortionView portions, ClaimEndCheck *check)
    {
      interface.pieces.emplace_back(
          UncoveredEdgeIntervals(EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally},
                                 tree, portions, tolerance, check));
      interface.offsets.push_back(local_energies.size());
      local_energies.resize(local_energies.size() + interface.pieces.back().groups.size(),
                            0.0);
    };
    for (const auto &kept : kept_classes)
    {
      MFEM_VERIFY(kept.portions, "A coverage-partition class requires its portions!");
      AddPieces(*kept.portions, &interface.kept_check);
    }
    AddPieces(served, &interface.served_check);
    for (const auto &remainder : remainder_classes)
    {
      MFEM_VERIFY(remainder.portions, "A coverage-partition class requires its portions!");
      AddPieces(*remainder.portions, nullptr);
    }
    interface.unclaimed = local_energies.size();
    local_energies.push_back(0.0);
    interface.within = local_energies.size();
    local_energies.push_back(0.0);
    interface.stake = local_energies.size();
    local_energies.resize(local_energies.size() + 4, 0.0);
    // Ruling 2276: the context list (after the served claims) and its candidate boxes.
    interface.kept_list = std::numeric_limits<std::size_t>::max();
    if (dropped_windows)
    {
      for (std::size_t list = 0; list < kept_classes.size(); list++)
      {
        interface.kept_list = kept_classes[list].name == dropped_windows->kept_class
                                  ? list
                                  : interface.kept_list;
      }
    }
    if (dropped_windows && !dropped_windows->inside.empty())
    {
      interface.context.emplace(
          UncoveredEdgeIntervals(EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally},
                                 tree, dropped_windows->inside, tolerance, nullptr));
      for (const auto &group : interface.context->groups)
      {
        std::set<std::size_t> candidates, excluded;
        for (const auto &window : SplitPlusTokens(group))
        {
          const auto holders = dropped_windows->holders.find(window);
          if (holders != dropped_windows->holders.end())
          {
            for (const std::size_t b : holders->second)
            {
              (excluded_patches.count(dropped_windows->boxes[b].patch) > 0 ? excluded
                                                                           : candidates)
                  .insert(b);
            }
          }
        }
        MFEM_VERIFY(candidates.size() <= 64,
                    "A dropped coupon's window piece meets more than 64 matched cluster "
                    "boxes; the coverage partition cannot tell its holders apart!");
        interface.candidates.emplace_back(candidates.begin(), candidates.end());
        interface.excluded.emplace_back(excluded.begin(), excluded.end());
        interface.context_bins.push_back(extra_energies.size());
        extra_energies.resize(extra_energies.size() + 2 * candidates.size() +
                                  (excluded.empty() ? 1 : 2),
                              0.0);
        interface.masks.push_back(overlap_masks.size());
        overlap_masks.resize(overlap_masks.size() + candidates.size(), 0);
      }
    }
    interface.kinds = extra_energies.size();
    extra_energies.resize(extra_energies.size() + 4, 0.0);

    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    const int quadrature_order = data.ownership_quadrature_order;
    const std::optional<OwnershipQuadrature> ownership_rules =
        quadrature_order > 0 ? std::optional<OwnershipQuadrature>(quadrature_order)
                             : std::nullopt;
    mfem::Vector point(mesh.SpaceDimension());
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
      {
        continue;
      }
      auto *T = mesh.GetBdrElementTransformation(be);
      const auto geometry = h1_fespace.GetBE(be)->GetGeomType();
      const mfem::IntegrationRule &rule =
          ownership_rules
              ? ownership_rules->Get(geometry)
              : mfem::IntRules.Get(geometry, fem::DefaultIntegrationOrder::Get(*T));
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
        const auto &ip = rule.IntPoint(q);
        T->SetIntPoint(&ip);
        T->Transform(ip, point);
        const auto nearest = tree.Nearest(point);
        const double within =
            1.0 - EdgeDistanceOutsideWeight(std::sqrt(nearest.distance_squared), radius,
                                            data.edge_distance_smoothing);
        if (within <= 0.0)
        {
          continue;
        }
        // PartitionedEdgeCoefficient's foot test; the first piece list holding the foot
        // takes the point.
        const auto &segment = tree.GetSegment(nearest.segment);
        double length2 = 0.0, projection = 0.0;
        for (int d = 0; d < point.Size(); d++)
        {
          const double chord = segment.p1[d] - segment.p0[d];
          length2 += chord * chord;
          projection += (point(d) - segment.p0[d]) * chord;
        }
        const double t = projection / length2;
        const double foot = std::clamp(t, 0.0, 1.0) * std::sqrt(length2);
        std::size_t bin = interface.unclaimed;
        std::size_t held = interface.pieces.size();  // the holding list (none: unclaimed)
        for (std::size_t list = 0; list < interface.pieces.size(); list++)
        {
          const auto found = interface.pieces[list].by_segment.find(nearest.segment);
          if (found == interface.pieces[list].by_segment.end() || found->second.empty())
          {
            continue;
          }
          auto piece = std::upper_bound(found->second.begin(), found->second.end(), foot,
                                        [](double x, const auto &p) { return x < p.a; });
          if (piece == found->second.begin())
          {
            continue;
          }
          piece = std::prev(piece);
          const bool last = std::next(piece) == found->second.end();
          if (foot >= piece->a && (foot < piece->b || (last && foot == piece->b)))
          {
            bin = interface.offsets[list] + piece->group;
            held = list;
            break;
          }
        }
        const double value = PhysicalQuadratureWeight(*T, ip, axisymmetric) *
                             (within * coefficient->Eval(*T, ip));
        // Ruling 2276: the context list takes a point no kept class and no served claim
        // holds whose foot lies on an inside piece of a dropped window; the candidate boxes
        // that contain the POINT hold it (the lowest first), none: beyond every box.
        const int context_group =
            (interface.context && held > kept_classes.size())
                ? FindPieceGroup(*interface.context, nearest.segment, foot)
                : -1;
        if (context_group >= 0)
        {
          const auto &candidates = interface.candidates[context_group];
          std::uint64_t holders = 0;
          for (std::size_t b = 0; b < candidates.size(); b++)
          {
            holders |= PointInsideContextBox(point, dropped_windows->boxes[candidates[b]])
                           ? (std::uint64_t(1) << b)
                           : std::uint64_t(0);
          }
          const std::size_t first = interface.context_bins[context_group];
          if (holders == 0)
          {
            // Ruling 2295 (A): a point that only a holder excluded at this measurement
            // contains is inside a box whose model is excluded; none: beyond every box.
            bool in_excluded = false;
            for (const std::size_t b : interface.excluded[context_group])
            {
              in_excluded =
                  in_excluded || PointInsideContextBox(point, dropped_windows->boxes[b]);
            }
            extra_energies[first + 2 * candidates.size() + (in_excluded ? 1 : 0)] += value;
          }
          else
          {
            std::size_t b = 0;
            while (!((holders >> b) & 1))
            {
              b++;
            }
            const bool overlap = (holders & (holders - 1)) != 0;
            extra_energies[first + 2 * b + (overlap ? 1 : 0)] += value;
            overlap_masks[interface.masks[context_group] + b] |= overlap ? holders : 0;
          }
        }
        else
        {
          local_energies[bin] += value;
        }
        local_energies[interface.within] += value;
        if (dropped_windows && held == interface.kept_list)
        {
          // Ruling 2276 R7 (a), the mirror: a point of the windows' kept part (outside
          // every box by its foot) that lies inside a matched box (the AABB a prefilter).
          for (const auto &box : dropped_windows->boxes)
          {
            bool in_aabb = true;
            for (int d = 0; d < point.Size(); d++)
            {
              in_aabb = in_aabb && point(d) >= box.min[d] && point(d) <= box.max[d];
            }
            if (in_aabb && PointInsideContextBox(point, box))
            {
              extra_energies[interface.kinds] += value;
              break;
            }
          }
        }
        else if (context_group < 0 && held == interface.pieces.size())
        {
          // Ruling 2277: the unclaimed point's kind by the pieces of every list on its
          // segment (the context list's pieces are windows, not claims).
          bool claimed_segment = false;
          double end_distance = std::numeric_limits<double>::infinity();
          for (const auto &list : interface.pieces)
          {
            const auto found = list.by_segment.find(nearest.segment);
            if (found == list.by_segment.end() || found->second.empty())
            {
              continue;
            }
            claimed_segment = true;
            for (const auto &piece : found->second)
            {
              end_distance = std::min(
                  {end_distance, std::abs(foot - piece.a), std::abs(foot - piece.b)});
            }
          }
          extra_energies[interface.kinds +
                         (!claimed_segment                                       ? 2
                          : end_distance <= kCoverageClaimEndOverRadius * radius ? 1
                                                                                 : 3)] +=
              value;
        }
        if (t <= 0.0 || t >= 1.0)
        {
          // The clamped foot at a segment end: the vertex quadrant (census only). Ruling
          // 1731: round-off short = EXACT energies: served, what the snap gives back (the
          // served list holds the point and no unsnapped served claim reaches the end);
          // kept, what no kept class holds. Near: every point there (an upper bound).
          const std::pair<std::size_t, int> end{nearest.segment, t <= 0.0 ? 0 : 1};
          const std::size_t served_list = kept_classes.size();
          for (const auto &[check, first, short_inside_held] :
               {std::make_tuple(&interface.served_check, interface.stake,
                                held == served_list),
                std::make_tuple(&interface.kept_check, interface.stake + 2,
                                held >= served_list)})
          {
            const auto found = check->ends.find(end);
            if (found != check->ends.end())
            {
              local_energies[first] +=
                  ((found->second & 1) && !(found->second & 4) && short_inside_held) ? value
                                                                                     : 0.0;
              local_energies[first + 1] += (found->second & 2) ? value : 0.0;
            }
          }
        }
      }
    }
  }
  if (!local_energies.empty())
  {
    Mpi::GlobalSum(static_cast<int>(local_energies.size()), local_energies.data(),
                   E.GetComm());
  }
  ApplyTimeAverage(E, local_energies);
  // Rulings 2276 / 2277: the second array (every rank holds the same layout).
  if (!extra_energies.empty())
  {
    Mpi::GlobalSum(static_cast<int>(extra_energies.size()), extra_energies.data(),
                   E.GetComm());
  }
  ApplyTimeAverage(E, extra_energies);
  if (!overlap_masks.empty())
  {
    MPI_Allreduce(MPI_IN_PLACE, overlap_masks.data(),
                  static_cast<int>(overlap_masks.size()), MPI_UINT64_T, MPI_BOR,
                  E.GetComm());
  }
  // The holders' label: the '+'-joined model tokens, ascending by model index.
  auto HolderLabel = [&](const std::vector<std::size_t> &candidates, std::uint64_t holders)
  {
    std::set<int> models;
    for (std::size_t b = 0; b < candidates.size(); b++)
    {
      if ((holders >> b) & 1)
      {
        models.insert(dropped_windows->boxes[candidates[b]].model);
      }
    }
    std::string label;
    for (const int model : models)
    {
      label += fmt::format("{}m{}", label.empty() ? "" : "+", model);
    }
    return label;
  };
  std::map<int, InterfaceCoveragePartition> partitions;
  for (const auto &interface : bins)
  {
    auto &partition = partitions[interface.idx];
    for (std::size_t list = 0; list < interface.pieces.size(); list++)
    {
      const auto &groups = interface.pieces[list].groups;
      for (std::size_t group = 0; group < groups.size(); group++)
      {
        const double energy = local_energies[interface.offsets[list] + group];
        if (list < kept_classes.size())
        {
          partition.classes[{kept_classes[list].name, groups[group]}] += energy;
        }
        else if (list == kept_classes.size())
        {
          partition.served[groups[group]] += energy;
        }
        else
        {
          partition.classes[{remainder_classes[list - kept_classes.size() - 1].name,
                             groups[group]}] += energy;
        }
      }
    }
    partition.unclaimed = local_energies[interface.unclaimed];
    partition.within = local_energies[interface.within];
    partition.served_ends = interface.served_check.census;
    partition.served_ends.roundoff_energy = local_energies[interface.stake];
    partition.served_ends.near_energy = local_energies[interface.stake + 1];
    partition.kept_ends = interface.kept_check.census;
    partition.kept_ends.roundoff_energy = local_energies[interface.stake + 2];
    partition.kept_ends.near_energy = local_energies[interface.stake + 3];
    // Rulings 2276 / 2277: the context bins by holders, the beyond bin, the mirror and the
    // unclaimed kinds.
    for (std::size_t group = 0; group < interface.candidates.size(); group++)
    {
      const auto &candidates = interface.candidates[group];
      const std::size_t first = interface.context_bins[group];
      for (std::size_t b = 0; b < candidates.size(); b++)
      {
        const double alone = extra_energies[first + 2 * b];
        const double shared = extra_energies[first + 2 * b + 1];
        if (alone != 0.0)
        {
          partition.context[HolderLabel(candidates, std::uint64_t(1) << b)] += alone;
        }
        if (shared != 0.0)
        {
          partition.context_overlap[HolderLabel(
              candidates, overlap_masks[interface.masks[group] + b])] += shared;
        }
      }
      partition.context_beyond += extra_energies[first + 2 * candidates.size()];
      if (!interface.excluded[group].empty())
      {
        partition.inside_excluded_box += extra_energies[first + 2 * candidates.size() + 1];
      }
    }
    partition.kept_inside_box = extra_energies[interface.kinds];
    partition.unclaimed_claim_end = extra_energies[interface.kinds + 1];
    partition.unclaimed_no_claims = extra_energies[interface.kinds + 2];
    partition.unclaimed_elsewhere = extra_energies[interface.kinds + 3];
  }
  return partitions;
}

std::set<int> SurfacePostOperator::GetRegionInterfaces(const std::set<int> &indices) const
{
  std::set<int> result;
  for (const int idx : indices)
  {
    const auto it = eps_surfs.find(idx);
    if (it != eps_surfs.end() && it->second.region)
    {
      result.insert(idx);
    }
  }
  return result;
}

std::map<int, std::vector<SurfacePostOperator::RegionPatchFootprint>>
SurfacePostOperator::GetInterfaceRegionPatchFootprints(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    const std::vector<CoveragePartitionClass> &kept_classes,
    const std::vector<UncoveredPerimeterPortion> &claims,
    const std::vector<std::vector<std::size_t>> &claim_patches,
    const std::vector<std::array<double, 3>> &reference_points) const
{
  MFEM_VERIFY(claims.size() == claim_patches.size(),
              "Region patch footprints require one patch list per claim portion!");
  auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  // One label per claim portion (its index): UncoveredEdgeIntervals keeps each apart.
  std::vector<UncoveredPerimeterPortion> labelled(claims);
  for (std::size_t i = 0; i < labelled.size(); i++)
  {
    labelled[i].type = std::to_string(i);
  }
  // The coverage partition's piece test: the group of the piece holding the foot, or -1.
  auto Holding = [](const auto &by_segment, std::size_t segment, double foot) -> int
  {
    const auto found = by_segment.find(segment);
    if (found == by_segment.end() || found->second.empty())
    {
      return -1;
    }
    auto piece = std::upper_bound(found->second.begin(), found->second.end(), foot,
                                  [](double x, const auto &p) { return x < p.a; });
    if (piece == found->second.begin())
    {
      return -1;
    }
    piece = std::prev(piece);
    const bool last = std::next(piece) == found->second.end();
    return (foot >= piece->a && (foot < piece->b || (last && foot == piece->b)))
               ? piece->group
               : -1;
  };
  std::map<int, std::vector<RegionPatchFootprint>> result;
  for (const int idx : indices)
  {
    const auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(data.region,
                "Region patch footprints are formed on entries with a Region!");
    MFEM_VERIFY(!data.edge_distances.empty() && data.edge_distance_tree,
                "The region patch footprints require a matching edge distance!");
    const EdgeDistanceTree &tree = *data.edge_distance_tree;
    const double radius = data.edge_distances.back();
    const double tolerance = kSignatureParameterToleranceOverRadius * radius;
    // The kept classes' pieces as the partition builds them, and the own claims' intervals
    // with the served claims' end snap (ruling 1714 (B)); the end census is not used here.
    ClaimEndCheck kept_check, own_check;
    kept_check.radius = own_check.radius = radius;
    own_check.snap = true;
    std::vector<PartitionedEdgePieces> kept;
    for (const auto &kept_class : kept_classes)
    {
      MFEM_VERIFY(kept_class.portions, "A coverage-partition class requires its portions!");
      kept.emplace_back(
          UncoveredEdgeIntervals(EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally},
                                 tree, *kept_class.portions, tolerance, &kept_check));
    }
    const UncoveredEdgeIntervals own(EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally},
                                     tree, labelled, tolerance, &own_check);
    std::vector<std::size_t> type_portion;
    type_portion.reserve(own.types.size());
    for (const auto &label : own.types)
    {
      type_portion.push_back(static_cast<std::size_t>(std::stoull(label)));
    }
    // The own claims' elementary pieces per tree segment (between the distinct interval
    // ends); a piece's group = the set of patches whose claims hold its midpoint.
    struct OwnPiece
    {
      double a = 0.0, b = 0.0;
      int group = -1;
    };
    std::map<std::size_t, std::vector<OwnPiece>> own_pieces;
    std::map<std::vector<std::size_t>, int> group_index;
    std::vector<const std::vector<std::size_t> *> groups;
    for (const auto &[segment, list] : own.by_segment)
    {
      std::vector<double> ends;
      for (const auto &interval : list)
      {
        ends.push_back(interval.a);
        ends.push_back(interval.b);
      }
      std::sort(ends.begin(), ends.end());
      ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
      auto &pieces = own_pieces[segment];
      for (std::size_t i = 0; i + 1 < ends.size(); i++)
      {
        const double midpoint = 0.5 * (ends[i] + ends[i + 1]);
        std::set<std::size_t> holders;
        for (const auto &interval : list)
        {
          if (midpoint >= interval.a && midpoint <= interval.b)
          {
            const auto &patches = claim_patches[type_portion[interval.type]];
            holders.insert(patches.begin(), patches.end());
          }
        }
        if (holders.empty())
        {
          continue;
        }
        const auto [group, inserted] =
            group_index.emplace(std::vector<std::size_t>(holders.begin(), holders.end()),
                                static_cast<int>(groups.size()));
        if (inserted)
        {
          groups.push_back(&group->first);
        }
        pieces.push_back({ends[i], ends[i + 1], group->second});
      }
    }
    // Per group: the not-kept energy and its in-region part, the energy of every point and
    // its in-region part, the area and its in-region part; ONE reduction per entry.
    std::vector<double> local(6 * groups.size(), 0.0);
    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient =
        data.GetCoefficient(E, D, mat_op, InterfaceDielectricComponent::TOTAL, false);
    const int quadrature_order = data.ownership_quadrature_order;
    const std::optional<OwnershipQuadrature> ownership_rules =
        quadrature_order > 0 ? std::optional<OwnershipQuadrature>(quadrature_order)
                             : std::nullopt;
    mfem::Vector point(mesh.SpaceDimension());
    for (int be = 0; be < mesh.GetNBE() && !groups.empty(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
      {
        continue;
      }
      auto *T = mesh.GetBdrElementTransformation(be);
      const auto geometry = h1_fespace.GetBE(be)->GetGeomType();
      const mfem::IntegrationRule &rule =
          ownership_rules
              ? ownership_rules->Get(geometry)
              : mfem::IntRules.Get(geometry, fem::DefaultIntegrationOrder::Get(*T));
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
        const auto &ip = rule.IntPoint(q);
        T->SetIntPoint(&ip);
        T->Transform(ip, point);
        const auto nearest = tree.Nearest(point);
        const double within =
            1.0 - EdgeDistanceOutsideWeight(std::sqrt(nearest.distance_squared), radius,
                                            data.edge_distance_smoothing);
        if (within <= 0.0)
        {
          continue;
        }
        const auto &segment = tree.GetSegment(nearest.segment);
        double length2 = 0.0, projection = 0.0;
        for (int d = 0; d < point.Size(); d++)
        {
          const double chord = segment.p1[d] - segment.p0[d];
          length2 += chord * chord;
          projection += (point(d) - segment.p0[d]) * chord;
        }
        const double t = projection / length2;
        const double foot = std::clamp(t, 0.0, 1.0) * std::sqrt(length2);
        const int group = Holding(own_pieces, nearest.segment, foot);
        if (group < 0)
        {
          continue;
        }
        bool kept_point = false;
        for (const auto &list : kept)
        {
          if (Holding(list.by_segment, nearest.segment, foot) >= 0)
          {
            kept_point = true;
            break;
          }
        }
        // The raw filter's value of the point (RegionCoefficient: the same test at the
        // same transformed point, the same product).
        const double weight = PhysicalQuadratureWeight(*T, ip, axisymmetric);
        const double value = weight * (within * coefficient->Eval(*T, ip));
        const double area = weight * within;
        const bool inside = data.region->Contains(point);
        double *sums = local.data() + 6 * static_cast<std::size_t>(group);
        if (!kept_point)
        {
          sums[0] += value;
          sums[1] += inside ? value : 0.0;
        }
        sums[2] += value;
        sums[3] += inside ? value : 0.0;
        sums[4] += area;
        sums[5] += inside ? area : 0.0;
      }
    }
    if (!local.empty())
    {
      Mpi::GlobalSum(static_cast<int>(local.size()), local.data(), E.GetComm());
    }
    // The energies carry the time average (ApplyTimeAverage), the areas do not.
    const double time_average = electromagnetics::TimeAverageWeight(E.HasImag());
    auto &footprints = result[idx];
    footprints.resize(reference_points.size());
    for (std::size_t p = 0; p < reference_points.size(); p++)
    {
      footprints[p].reference_in = data.region->Contains(reference_points[p].data());
    }
    for (std::size_t g = 0; g < groups.size(); g++)
    {
      const double *sums = local.data() + 6 * g;
      for (const std::size_t p : *groups[g])
      {
        MFEM_VERIFY(p < footprints.size(),
                    "A region patch footprint names a patch without a reference point!");
        auto &footprint = footprints[p];
        footprint.open_energy += time_average * sums[0];
        footprint.open_energy_in += time_average * sums[1];
        footprint.energy += time_average * sums[2];
        footprint.energy_in += time_average * sums[3];
        footprint.area += sums[4];
        footprint.area_in += sums[5];
      }
    }
  }
  return result;
}

std::vector<SurfacePostOperator::UncoveredPerimeterPortion>
SurfacePostOperator::CoverageMissingByFeature(
    const std::vector<UncoveredPerimeterPortion> &uncovered)
{
  std::vector<UncoveredPerimeterPortion> by_feature;
  by_feature.reserve(uncovered.size());
  for (const auto &portion : uncovered)
  {
    by_feature.push_back(
        {portion.p0, portion.p1, "m" + std::to_string(portion.feature), portion.feature});
  }
  return by_feature;
}

void SurfacePostOperator::MoveCoverageServedLabel(
    std::map<int, InterfaceCoveragePartition> &partitions, const std::string &label,
    const std::string &name)
{
  for (auto &[interface, partition] : partitions)
  {
    (void)interface;
    const auto served = partition.served.find(label);
    if (served != partition.served.end())
    {
      partition.classes[{name, label}] += served->second;
      partition.served.erase(served);
    }
  }
}

void SurfacePostOperator::MoveCoverageLoopRemainder(
    std::map<int, InterfaceCoveragePartition> &partitions,
    const std::map<int, std::map<std::string, double>> &remainder)
{
  // A served label holds a model token when one of its '+'-joined tokens equals it.
  auto HoldsToken = [](const std::string &label, const std::string &token)
  {
    std::size_t begin = 0;
    while (begin <= label.size())
    {
      const std::size_t end = std::min(label.find('+', begin), label.size());
      if (label.compare(begin, end - begin, token) == 0 && end - begin == token.size())
      {
        return true;
      }
      begin = end + 1;
    }
    return false;
  };
  for (const auto &[interface, rows] : remainder)
  {
    auto found = partitions.find(interface);
    if (found == partitions.end())
    {
      continue;
    }
    auto &partition = found->second;
    for (const auto &[row, energy] : rows)
    {
      partition.classes[{"LoopRemainder", row}] += energy;
      double holding = 0.0;
      for (const auto &[label, served] : partition.served)
      {
        if (served > 0.0 && HoldsToken(label, row))
        {
          holding += served;
        }
      }
      const double taken = std::min(energy, holding);
      if (holding > 0.0)
      {
        for (auto &[label, served] : partition.served)
        {
          if (served > 0.0 && HoldsToken(label, row))
          {
            served -= taken * (served / holding);
          }
        }
      }
      partition.loop_remainder_unserved += energy - taken;
    }
  }
}

namespace
{

// The three coordinates' bit patterns: the exact-point lookup's key (no tolerance; -0.0 and
// +0.0 differ).
std::array<std::uint64_t, 3> PointBits(const std::array<double, 3> &point)
{
  std::array<std::uint64_t, 3> bits;
  static_assert(sizeof(bits) == sizeof(point));
  std::memcpy(bits.data(), point.data(), sizeof(bits));
  return bits;
}

std::uint64_t PointHash(const std::array<std::uint64_t, 3> &bits)
{
  // splitmix64 finalizer over the combined patterns.
  std::uint64_t h = 0x9E3779B97F4A7C15ull;
  for (const std::uint64_t b : bits)
  {
    std::uint64_t z = h ^ (b + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2));
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    h = z ^ (z >> 31);
  }
  return h;
}

}  // namespace

std::uint32_t SurfacePostOperator::CompactPerimeterPortions::FindOrAddPoint(
    const std::array<double, 3> &point)
{
  MFEM_VERIFY(!std::isnan(point[0]) && !std::isnan(point[1]) && !std::isnan(point[2]),
              "A perimeter portion end point has a NaN coordinate!");
  const auto bits = PointBits(point);
  // Keep the table at most half full (power-of-two size); rebuilt after FinishAppending.
  if (2 * (points.size() + 1) > point_slots.size())
  {
    std::size_t size = 16;
    while (size < 4 * (points.size() + 1))
    {
      size *= 2;
    }
    point_slots.assign(size, kEmptySlot);
    for (std::size_t i = 0; i < points.size(); i++)
    {
      std::size_t slot = PointHash(PointBits(points[i])) & (size - 1);
      while (point_slots[slot] != kEmptySlot)
      {
        slot = (slot + 1) & (size - 1);
      }
      point_slots[slot] = static_cast<std::uint32_t>(i);
    }
  }
  const std::size_t mask = point_slots.size() - 1;
  std::size_t slot = PointHash(bits) & mask;
  while (point_slots[slot] != kEmptySlot)
  {
    if (PointBits(points[point_slots[slot]]) == bits)
    {
      return point_slots[slot];
    }
    slot = (slot + 1) & mask;
  }
  MFEM_VERIFY(points.size() < kEmptySlot, "Too many perimeter portion end points!");
  point_slots[slot] = static_cast<std::uint32_t>(points.size());
  points.push_back(point);
  return point_slots[slot];
}

void SurfacePostOperator::CompactPerimeterPortions::Append(const std::array<double, 3> &p0,
                                                           const std::array<double, 3> &p1,
                                                           const std::string &label,
                                                           int feature)
{
  if (label_lookup.empty() && !labels.empty())
  {
    for (std::size_t i = 0; i < labels.size(); i++)
    {
      label_lookup.emplace(labels[i], static_cast<std::int32_t>(i));
    }
  }
  const auto [entry, added] =
      label_lookup.emplace(label, static_cast<std::int32_t>(labels.size()));
  if (added)
  {
    labels.push_back(label);
  }
  Portion portion;
  portion.p0 = FindOrAddPoint(p0);
  portion.p1 = FindOrAddPoint(p1);
  portion.label = entry->second;
  portion.feature = feature;
  portions.push_back(portion);
}

void SurfacePostOperator::CompactPerimeterPortions::FinishAppending()
{
  std::vector<std::uint32_t>().swap(point_slots);
  std::unordered_map<std::string, std::int32_t>().swap(label_lookup);
  points.shrink_to_fit();
  labels.shrink_to_fit();
  portions.shrink_to_fit();
}

std::size_t SurfacePostOperator::CompactPerimeterPortions::HeapBytes() const
{
  std::size_t bytes = points.capacity() * sizeof(points[0]) +
                      labels.capacity() * sizeof(std::string) +
                      portions.capacity() * sizeof(Portion) +
                      point_slots.capacity() * sizeof(std::uint32_t);
  for (const auto &label : labels)
  {
    // A label beyond the small-string buffer holds its characters on the heap (the memory
    // census's rule).
    const char *data = label.data(), *self = reinterpret_cast<const char *>(&label);
    if (!(data >= self && data < self + sizeof(label)))
    {
      bytes += label.capacity() + 1;
    }
  }
  // The label lookup while appending: one node (key, value, link, cached hash) per label
  // and the buckets.
  if (!label_lookup.empty())
  {
    bytes += label_lookup.size() * (sizeof(std::string) + 4 * sizeof(void *)) +
             label_lookup.bucket_count() * sizeof(void *);
  }
  return bytes;
}

std::vector<SurfacePostOperator::UncoveredPerimeterPortion>
SurfacePostOperator::CompactPerimeterPortions::Expand() const
{
  std::vector<UncoveredPerimeterPortion> expanded;
  expanded.reserve(portions.size());
  for (std::size_t i = 0; i < portions.size(); i++)
  {
    expanded.push_back({P0(i), P1(i), Label(i), Feature(i)});
  }
  return expanded;
}

std::map<int, std::map<std::string, double>>
SurfacePostOperator::GetInterfaceWeightedPortionEdgeEnergies(
    const std::set<int> &indices, const GridFunction &E, const GridFunction *D,
    const std::vector<UncoveredPerimeterPortion> &portions,
    const std::vector<double> &weights) const
{
  // OI-MX-LOOPGATE (decision 955). One integral per (interface, label).
  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::map<int, std::map<std::string, double>> energies;
  std::vector<double> local_energies;
  std::vector<std::pair<int, std::string>> entries;
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(!data.edge_distances.empty() && data.edge_distance_tree,
                "Weighted portion edge energies require a matching edge distance!");
    energies.emplace(idx, std::map<std::string, double>{});
    if (portions.empty())
    {
      continue;
    }
    const double radius = data.edge_distances.back();
    const WeightedEdgePieces pieces(EdgeLocating{h1_fespace.GetComm(), &edge_locate_tally},
                                    *data.edge_distance_tree, portions, weights,
                                    kSignatureParameterToleranceOverRadius * radius);
    if (pieces.groups.empty())
    {
      continue;
    }
    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    for (std::size_t group = 0; group < pieces.groups.size(); group++)
    {
      WeightedEdgeCoefficient weighted(*coefficient, *data.edge_distance_tree, pieces,
                                       radius, data.edge_distance_smoothing,
                                       static_cast<int>(group));
      local_energies.push_back(
          GetLocalSurfaceIntegral(weighted, attr_marker, data.ownership_quadrature_order));
      entries.emplace_back(idx, pieces.groups[group]);
    }
  }
  if (!local_energies.empty())
  {
    Mpi::GlobalSum(static_cast<int>(local_energies.size()), local_energies.data(),
                   E.GetComm());
  }
  ApplyTimeAverage(E, local_energies);
  for (std::size_t i = 0; i < entries.size(); i++)
  {
    energies.at(entries[i].first)[entries[i].second] += local_energies[i];
  }
  return energies;
}

SurfacePostOperator::InterfaceEdgeEnergy
SurfacePostOperator::GetInterfaceOuterElectricFieldEnergy(int idx, const GridFunction &E,
                                                          const GridFunction *D) const
{
  auto energies = GetInterfaceOuterElectricFieldEnergies({idx}, E, D);
  MFEM_ASSERT(energies.size() == 1 && energies.find(idx) != energies.end(),
              "Missing response-corrected interface energy!");
  return energies.at(idx);
}

std::map<int, SurfacePostOperator::InterfaceEdgeEnergy>
SurfacePostOperator::GetInterfaceOuterElectricFieldEnergies(const std::set<int> &indices,
                                                            const GridFunction &E,
                                                            const GridFunction *D) const
{
  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::map<int, InterfaceEdgeEnergy> energies;
  std::vector<double> local_energies;
  local_energies.reserve(indices.size());
  for (const int idx : indices)
  {
    auto it = eps_surfs.find(idx);
    MFEM_VERIFY(it != eps_surfs.end(),
                "Unknown interface dielectric postprocessing index requested!");
    const auto &data = it->second;
    MFEM_VERIFY(!data.edge_distances.empty(),
                "Response-corrected interface requires a matching edge distance!");

    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    auto coefficient = data.GetCoefficient(E, D, mat_op);
    const double distance = data.edge_distances.back();
    EdgeDistanceCoefficient outside(*coefficient, *data.edge_distance_tree, distance,
                                    mfem::infinity(), data.edge_distance_smoothing);
    local_energies.push_back(
        GetLocalSurfaceIntegral(outside, attr_marker, data.ownership_quadrature_order));
    energies.emplace(idx, InterfaceEdgeEnergy{distance, 0.0, 0.0});
  }
  Mpi::GlobalSum(static_cast<int>(local_energies.size()), local_energies.data(),
                 E.GetComm());
  ApplyTimeAverage(E, local_energies);
  std::size_t i = 0;
  for (auto &[idx, energy] : energies)
  {
    (void)idx;
    energy.energy_outside = local_energies[i++];
  }
  return energies;
}

std::size_t SurfacePostOperator::GetNInterfaceEdgeEntries() const
{
  std::size_t size = 0;
  for (const auto &[idx, data] : eps_surfs)
  {
    size += data.edge_distances.size();
  }
  return size;
}

std::vector<SurfacePostOperator::InterfaceLocalEdgeEnergy>
SurfacePostOperator::GetInterfaceLocalEdgeElectricFieldEnergies(int idx,
                                                                const GridFunction &E,
                                                                const GridFunction *D,
                                                                bool include_volume) const
{
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  const auto &data = it->second;
  if (!data.localize_edge_energy)
  {
    return {};
  }
  MFEM_VERIFY(
      !data.ownership || !include_volume,
      "Quadrature ownership partitions surfaces, not localized volume diagnostics!");
  MFEM_VERIFY(!data.region || !include_volume,
              "An interface region filters surfaces, not localized volume diagnostics!");

  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
  const bool polarized = data.type != InterfaceDielectric::DEFAULT;
  const std::size_t edge_count = data.edge_distance_tree->Size();
  const std::size_t radius_count = data.edge_distances.size();
  std::vector<double> local_total_energy(edge_count, 0.0);
  std::vector<double> local_total_polarized_energy(2 * edge_count, 0.0);
  std::vector<double> local_energy(2 * radius_count * edge_count, 0.0);
  std::vector<double> local_vertex_energy(radius_count * edge_count, 0.0);
  std::vector<double> local_polarized_energy(4 * radius_count * edge_count, 0.0);
  const double max_distance =
      2.0 * data.edge_distances.back() * (1.0 + data.edge_distance_smoothing);

  if (data.ownership)
  {
    // The owned-sample cache (P10d): the statements of the filtered walk below at the
    // points the entry owns, in its order, with the cached weight, nearest segment and
    // distances, and the unfiltered coefficients.
    const auto &samples = GetOwnedInterfaceSamples(idx);
    using Component = InterfaceDielectricComponent;
    auto coefficient = polarized ? nullptr : data.GetUnfilteredCoefficient(E, D, mat_op);
    auto normal_coefficient =
        polarized ? data.GetUnfilteredCoefficient(E, D, mat_op, Component::NORMAL)
                  : nullptr;
    auto tangential_coefficient =
        polarized ? data.GetUnfilteredCoefficient(E, D, mat_op, Component::TANGENTIAL)
                  : nullptr;
    WalkOwnedInterfaceSamples(
        samples,
        [&](std::size_t k, mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
        {
          if (!samples.owned[k])
          {
            return;
          }
          const std::size_t segment = samples.segments[k];
          const double distance = samples.segment_distances[k];
          const double vertex_distance = samples.vertex_distances[k];
          const double integration_weight = samples.weights[k];
          const double normal_energy =
              polarized ? integration_weight * normal_coefficient->Eval(T, ip) : 0.0;
          const double tangential_energy =
              polarized ? integration_weight * tangential_coefficient->Eval(T, ip) : 0.0;
          const double energy = polarized ? normal_energy + tangential_energy
                                          : integration_weight * coefficient->Eval(T, ip);
          local_total_energy[segment] += energy;
          local_total_polarized_energy[2 * segment] += normal_energy;
          local_total_polarized_energy[2 * segment + 1] += tangential_energy;
          if (distance >= max_distance)
          {
            return;
          }
          for (std::size_t radius = 0; radius < radius_count; radius++)
          {
            const std::size_t entry = radius * edge_count + segment;
            const double matching_distance = data.edge_distances[radius];
            const double outside_weight = OwnedSampleOutsideWeight(
                distance, matching_distance, data.edge_distance_smoothing);
            const double annulus_weight = OwnedSampleWindowWeight(
                distance, matching_distance, 2.0 * matching_distance,
                data.edge_distance_smoothing);
            const double vertex_weight =
                1.0 - OwnedSampleOutsideWeight(vertex_distance, matching_distance,
                                               data.edge_distance_smoothing);
            const double inside_weight = 1.0 - outside_weight;
            local_energy[2 * entry] += OwnedSampleProduct(inside_weight, energy);
            local_energy[2 * entry + 1] += OwnedSampleProduct(annulus_weight, energy);
            local_vertex_energy[entry] +=
                OwnedSampleProduct(inside_weight * vertex_weight, energy);
            local_polarized_energy[4 * entry] +=
                OwnedSampleProduct(inside_weight, normal_energy);
            local_polarized_energy[4 * entry + 1] +=
                OwnedSampleProduct(annulus_weight, normal_energy);
            local_polarized_energy[4 * entry + 2] +=
                OwnedSampleProduct(inside_weight, tangential_energy);
            local_polarized_energy[4 * entry + 3] +=
                OwnedSampleProduct(annulus_weight, tangential_energy);
          }
        });
  }
  else
  {
    // Entries without ownership only: ownership entries take the owned-sample cache above,
    // so the ownership_rule choice and the slot test of Includes below are unreachable here
    // (their removal is P4's).
    MFEM_ASSERT(!data.ownership, "Ownership entries take the owned-sample cache!");
    auto coefficient = polarized ? nullptr : data.GetCoefficient(E, D, mat_op);
    auto normal_coefficient =
        polarized ? data.GetCoefficient(E, D, mat_op, InterfaceDielectricComponent::NORMAL)
                  : nullptr;
    auto tangential_coefficient =
        polarized
            ? data.GetCoefficient(E, D, mat_op, InterfaceDielectricComponent::TANGENTIAL)
            : nullptr;
    mfem::Vector point(mesh.SpaceDimension());
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
      {
        continue;
      }
      auto *T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(be);
      const auto *fe = h1_fespace.GetBE(be);
      const auto &ir = data.ownership_rule
                           ? data.ownership_rule->Get(fe->GetGeomType())
                           : mfem::IntRules.Get(fe->GetGeomType(),
                                                fem::DefaultIntegrationOrder::Get(*T));
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
        const auto &ip = ir.IntPoint(q);
        T->SetIntPoint(&ip);
        T->Transform(ip, point);
        if (!data.Includes(point))
        {
          continue;
        }
        const auto nearest = data.edge_distance_tree->Nearest(point);
        const double distance = std::sqrt(nearest.distance_squared);
        const double vertex_distance =
            data.edge_distance_tree->DistanceAlongEdgeToNonregularVertex(point,
                                                                         nearest.segment);
        const double integration_weight = PhysicalQuadratureWeight(*T, ip, axisymmetric);
        const double normal_energy =
            polarized ? integration_weight * normal_coefficient->Eval(*T, ip) : 0.0;
        const double tangential_energy =
            polarized ? integration_weight * tangential_coefficient->Eval(*T, ip) : 0.0;
        const double energy = polarized ? normal_energy + tangential_energy
                                        : integration_weight * coefficient->Eval(*T, ip);
        local_total_energy[nearest.segment] += energy;
        local_total_polarized_energy[2 * nearest.segment] += normal_energy;
        local_total_polarized_energy[2 * nearest.segment + 1] += tangential_energy;
        if (distance >= max_distance)
        {
          continue;
        }

        for (std::size_t radius = 0; radius < radius_count; radius++)
        {
          const std::size_t entry = radius * edge_count + nearest.segment;
          const double matching_distance = data.edge_distances[radius];
          const double outside_weight = EdgeDistanceOutsideWeight(
              distance, matching_distance, data.edge_distance_smoothing);
          const double annulus_weight =
              EdgeDistanceWindowWeight(distance, matching_distance, 2.0 * matching_distance,
                                       data.edge_distance_smoothing);
          const double vertex_weight =
              1.0 - EdgeDistanceOutsideWeight(vertex_distance, matching_distance,
                                              data.edge_distance_smoothing);
          local_energy[2 * entry] += (1.0 - outside_weight) * energy;
          local_energy[2 * entry + 1] += annulus_weight * energy;
          local_vertex_energy[entry] += (1.0 - outside_weight) * vertex_weight * energy;
          local_polarized_energy[4 * entry] += (1.0 - outside_weight) * normal_energy;
          local_polarized_energy[4 * entry + 1] += annulus_weight * normal_energy;
          local_polarized_energy[4 * entry + 2] +=
              (1.0 - outside_weight) * tangential_energy;
          local_polarized_energy[4 * entry + 3] += annulus_weight * tangential_energy;
        }
      }
    }
  }
  Mpi::GlobalSum(static_cast<int>(local_total_energy.size()), local_total_energy.data(),
                 E.GetComm());
  Mpi::GlobalSum(static_cast<int>(local_total_polarized_energy.size()),
                 local_total_polarized_energy.data(), E.GetComm());
  Mpi::GlobalSum(static_cast<int>(local_energy.size()), local_energy.data(), E.GetComm());
  Mpi::GlobalSum(static_cast<int>(local_vertex_energy.size()), local_vertex_energy.data(),
                 E.GetComm());
  Mpi::GlobalSum(static_cast<int>(local_polarized_energy.size()),
                 local_polarized_energy.data(), E.GetComm());
  for (auto *energy : {&local_total_energy, &local_total_polarized_energy, &local_energy,
                       &local_vertex_energy, &local_polarized_energy})
  {
    ApplyTimeAverage(E, *energy);
  }
  const LocalVolumeEdgeEnergyCache *local_volume_energy = nullptr;
  if (include_volume)
  {
    local_volume_energy = &GetLocalVolumeEdgeElectricFieldEnergies(data, E);
  }

  std::vector<InterfaceLocalEdgeEnergy> energies;
  energies.reserve(local_energy.size());
  for (std::size_t radius = 0; radius < radius_count; radius++)
  {
    for (std::size_t edge = 0; edge < edge_count; edge++)
    {
      const auto &segment = data.edge_distance_tree->GetSegment(edge);
      double length_squared = 0.0;
      for (int d = 0; d < mesh.SpaceDimension(); d++)
      {
        const double delta = segment.p1[d] - segment.p0[d];
        length_squared += delta * delta;
      }
      const std::size_t entry = radius * edge_count + edge;
      const auto frame =
          BuildEdgeFrame(segment,
                         data.edge_distance_tree->HasProcessNormals()
                             ? data.edge_distance_tree->GetProcessNormal(edge)
                             : data.edge_frame_normal,
                         mesh.SpaceDimension());
      int component = -1;
      int chain = -1;
      std::array<int, 2> vertex_types{-1, -1};
      if (data.edge_distance_tree->HasMetadata())
      {
        const auto &metadata = data.edge_distance_tree->GetMetadata(edge);
        component = metadata.component;
        chain = metadata.chain;
        vertex_types = metadata.vertex_types;
      }
      InterfaceLocalEdgeEnergy energy{
          static_cast<int>(edge + 1),
          data.edge_distance_tree->HasMetadata(),
          component,
          chain,
          vertex_types,
          frame.normal,
          segment.p0,
          segment.p1,
          std::sqrt(length_squared),
          data.edge_distances[radius],
          local_total_energy[edge],
          local_energy[2 * entry],
          local_energy[2 * entry + 1],
          local_vertex_energy[entry],
          {local_total_polarized_energy[2 * edge],
           local_total_polarized_energy[2 * edge + 1]},
          {local_polarized_energy[4 * entry], local_polarized_energy[4 * entry + 2]},
          {local_polarized_energy[4 * entry + 1], local_polarized_energy[4 * entry + 3]},
          local_volume_energy ? local_volume_energy->energies[entry] : 0.0,
          local_volume_energy ? local_volume_energy->vertex_energies[entry] : 0.0,
          {}};
      if (local_volume_energy)
      {
        for (std::size_t component = 0; component < 6; component++)
        {
          energy.energy_volume_annulus_polarized[component] =
              local_volume_energy->polarized_energies[component][entry];
        }
      }
      energies.push_back(std::move(energy));
    }
  }
  return energies;
}

template <InterfaceDielectric Type>
std::vector<SurfacePostOperator::InterfaceResponseMatrix>
SurfacePostOperator::GetInterfaceElectricFieldEnergyMatricesImpl(
    const InterfaceDielectricData &data, const std::vector<const GridFunction *> &E,
    const std::vector<const GridFunction *> &D, int interface_index, int quadrature_extra,
    std::vector<InterfaceQuadratureRule> *quadrature_rules,
    bool edge_window_diagonals) const
{
  MFEM_VERIFY(quadrature_extra >= 0 && quadrature_extra <= 12,
              "Surface quadrature extra order must be in [0,12]!");
  MFEM_VERIFY(quadrature_extra == 0 || !data.ownership_rule,
              "Surface quadrature override is unsupported with an ownership rule!");
  MFEM_VERIFY(!E.empty() && (D.empty() || D.size() == E.size()),
              "Invalid batched interface response fields!");
  MFEM_VERIFY(!data.flux_recovery || !D.empty(),
              "Batched interface response requires recovered electric flux!");
  const auto &mesh = *h1_fespace.GetParMesh();
  const int sdim = mesh.SpaceDimension();
  const int basis_size = static_cast<int>(E.size());
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);

  std::vector<std::unique_ptr<InterfaceDielectricCoefficient<Type>>> evaluators;
  evaluators.reserve(E.size());
  // The N coefficients evaluate at the same samples: they share the elements' shapes and
  // the fields' local data, and the first one's neighbour transformations and normal.
  ElementVectorShapeCache vector_shapes;
  for (std::size_t i = 0; i < E.size(); i++)
  {
    evaluators.push_back(std::make_unique<InterfaceDielectricCoefficient<Type>>(
        *E[i], mat_op, data.t, data.epsilon, &data.sum_sides_marker,
        data.flux_recovery ? D[i] : nullptr));
    evaluators.back()->SetVectorShapeCache(&vector_shapes);
    if (i > 0)
    {
      evaluators.back()->SetGeometrySource(evaluators.front().get());
    }
  }

  std::vector<double> weights, distances, amplitudes;
  mfem::Vector point(sdim), field;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
    {
      continue;
    }
    auto *T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(be);
    const auto *fe = h1_fespace.GetBE(be);
    const int requested =
        data.ownership_rule ? -1 : fem::DefaultIntegrationOrder::Get(*T) + quadrature_extra;
    const auto &ir = data.ownership_rule ? data.ownership_rule->Get(fe->GetGeomType())
                                         : mfem::IntRules.Get(fe->GetGeomType(), requested);
    if (quadrature_extra > 0 || quadrature_rules)
    {
      double minimum_weight = std::numeric_limits<double>::infinity();
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
        minimum_weight = std::min(minimum_weight, ir.IntPoint(q).weight);
        MFEM_VERIFY(std::isfinite(ir.IntPoint(q).weight) && ir.IntPoint(q).weight > 0.0,
                    "Nonpositive surface matrix quadrature weight for geometry "
                        << fe->GetGeomType() << ", requested order " << requested
                        << "; no rule substitution is permitted!");
      }
      if (quadrature_rules)
      {
        auto found = std::find_if(quadrature_rules->begin(), quadrature_rules->end(),
                                  [&](const auto &r)
                                  {
                                    return r.interface_index == interface_index &&
                                           r.geometry == fe->GetGeomType() &&
                                           r.requested_order == requested;
                                  });
        if (found == quadrature_rules->end())
        {
          quadrature_rules->push_back({interface_index, fe->GetGeomType(), requested,
                                       ir.GetOrder(), ir.GetNPoints(), 1, minimum_weight,
                                       bool(data.ownership_rule)});
        }
        else
        {
          found->local_faces++;
        }
      }
    }
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      const auto &ip = ir.IntPoint(q);
      T->SetIntPoint(&ip);
      T->Transform(ip, point);
      if (!data.Includes(point))
      {
        continue;
      }
      const auto nearest = data.edge_distance_tree->Nearest(point);
      distances.push_back(std::sqrt(nearest.distance_squared));
      MFEM_VERIFY(!data.ownership || ip.weight >= 0.0,
                  "Ownership matrix quadrature requires nonnegative weights!");
      const double weight = PhysicalQuadratureWeight(*T, ip, axisymmetric);
      MFEM_VERIFY(!(quadrature_extra > 0 || quadrature_rules) ||
                      (std::isfinite(weight) && weight > 0.0),
                  "Invalid physical surface quadrature weight!");
      weights.push_back(weight);
      for (const auto &evaluator : evaluators)
      {
        evaluator->EvalEnergyField(*T, ip, field);
        MFEM_ASSERT(field.Size() == sdim + 1,
                    "Invalid batched interface energy field size!");
        amplitudes.insert(amplitudes.end(), field.begin(), field.end());
      }
    }
  }

  const int sample_count = static_cast<int>(weights.size());
  auto Assemble = [&](const std::vector<double> *inside_weights, mfem::DenseMatrix &normal,
                      mfem::DenseMatrix &tangential)
  {
    normal.SetSize(basis_size);
    normal = 0.0;
    tangential.SetSize(basis_size);
    tangential = 0.0;
    if (sample_count == 0)
    {
      return;
    }
    mfem::DenseMatrix normal_samples(basis_size, sample_count);
    mfem::DenseMatrix tangential_samples(basis_size, sdim * sample_count);
    for (int sample = 0; sample < sample_count; sample++)
    {
      const double window = inside_weights ? (*inside_weights)[sample] : 1.0;
      const double scale = std::sqrt(0.5 * weights[sample] * window);
      for (int basis = 0; basis < basis_size; basis++)
      {
        const std::size_t offset =
            (static_cast<std::size_t>(sample) * basis_size + basis) * (sdim + 1);
        normal_samples(basis, sample) = scale * amplitudes[offset];
        for (int d = 0; d < sdim; d++)
        {
          tangential_samples(basis, sdim * sample + d) = scale * amplitudes[offset + d + 1];
        }
      }
    }
    // MFEM's AddMult_a_AAt(1.0, ...) bit for bit, reading the samples contiguously.
    AddMultAAtByColumns(normal_samples, normal);
    AddMultAAtByColumns(tangential_samples, tangential);
  };
  auto Reduce = [&](mfem::DenseMatrix &matrix)
  {
    Mpi::GlobalSum(matrix.Height() * matrix.Width(), matrix.GetData(),
                   E.front()->GetComm());
  };

  mfem::DenseMatrix total_normal, total_tangential;
  Assemble(nullptr, total_normal, total_tangential);
  Reduce(total_normal);
  Reduce(total_tangential);

  std::vector<InterfaceResponseMatrix> result;
  result.reserve(data.edge_distances.size());
  std::vector<double> inside_weights(sample_count);
  for (const double radius : data.edge_distances)
  {
    for (int sample = 0; sample < sample_count; sample++)
    {
      inside_weights[sample] =
          1.0 - EdgeDistanceOutsideWeight(distances[sample], radius,
                                          data.edge_distance_smoothing);
    }
    InterfaceResponseMatrix entry;
    entry.distance = radius;
    entry.energy_total_normal = total_normal;
    entry.energy_total_tangential = total_tangential;
    Assemble(&inside_weights, entry.energy_inside_normal, entry.energy_inside_tangential);
    Reduce(entry.energy_inside_normal);
    Reduce(entry.energy_inside_tangential);
    entry.energy_total = entry.energy_total_normal;
    entry.energy_total += entry.energy_total_tangential;
    entry.energy_inside = entry.energy_inside_normal;
    entry.energy_inside += entry.energy_inside_tangential;
    if (edge_window_diagonals)
    {
      // The loop's edge windows (GetOwnedInterfaceSamples') on the held amplitudes,
      // diagonal only (basis_size terms a sample): 0.5 x weight x window x |amplitude|^2.
      entry.energy_outside_diagonal.assign(basis_size, 0.0);
      entry.energy_annulus_diagonal.assign(basis_size, 0.0);
      for (int sample = 0; sample < sample_count; sample++)
      {
        const double smoothing = data.edge_distance_smoothing, d = distances[sample];
        const double outside =
            OwnedSampleWindowWeight(d, radius, mfem::infinity(), smoothing);
        const double annulus = OwnedSampleWindowWeight(d, radius, 2.0 * radius, smoothing);
        const double *a = amplitudes.data() + std::size_t(sample) * basis_size * (sdim + 1);
        for (int basis = 0; basis < basis_size; basis++, a += sdim + 1)
        {
          double square = 0.0;
          for (int k = 0; k <= sdim; k++)
          {
            square += a[k] * a[k];
          }
          entry.energy_outside_diagonal[basis] += outside * 0.5 * weights[sample] * square;
          entry.energy_annulus_diagonal[basis] += annulus * 0.5 * weights[sample] * square;
        }
      }
      Mpi::GlobalSum(basis_size, entry.energy_outside_diagonal.data(),
                     E.front()->GetComm());
      Mpi::GlobalSum(basis_size, entry.energy_annulus_diagonal.data(),
                     E.front()->GetComm());
    }
    result.push_back(std::move(entry));
  }
  return result;
}

std::map<int, std::vector<SurfacePostOperator::InterfaceResponseMatrix>>
SurfacePostOperator::GetInterfaceElectricFieldEnergyMatrices(
    const std::vector<const GridFunction *> &E, const std::vector<const GridFunction *> &D,
    int quadrature_extra, std::vector<InterfaceQuadratureRule> *quadrature_rules,
    bool edge_window_diagonals) const
{
  std::map<int, std::vector<InterfaceResponseMatrix>> result;
  for (const auto &[idx, data] : eps_surfs)
  {
    if (!data.localize_edge_energy)
    {
      continue;
    }
    switch (data.type)
    {
      case InterfaceDielectric::DEFAULT:
        result.emplace(
            idx, GetInterfaceElectricFieldEnergyMatricesImpl<InterfaceDielectric::DEFAULT>(
                     data, E, D, idx, quadrature_extra, quadrature_rules,
                     edge_window_diagonals));
        break;
      case InterfaceDielectric::MA:
        result.emplace(idx,
                       GetInterfaceElectricFieldEnergyMatricesImpl<InterfaceDielectric::MA>(
                           data, E, D, idx, quadrature_extra, quadrature_rules,
                           edge_window_diagonals));
        break;
      case InterfaceDielectric::MS:
        result.emplace(idx,
                       GetInterfaceElectricFieldEnergyMatricesImpl<InterfaceDielectric::MS>(
                           data, E, D, idx, quadrature_extra, quadrature_rules,
                           edge_window_diagonals));
        break;
      case InterfaceDielectric::SA:
        result.emplace(idx,
                       GetInterfaceElectricFieldEnergyMatricesImpl<InterfaceDielectric::SA>(
                           data, E, D, idx, quadrature_extra, quadrature_rules,
                           edge_window_diagonals));
        break;
    }
  }
  return result;
}

bool SurfacePostOperator::CanFillInterfaceTablesFromResponseMatrices() const
{
  // The loop's pass takes the owned-sample cache (the ownership rule, Includes) for the
  // energy and the edge energies together exactly when the matrices' traversal takes the
  // same rule and points; a saved local edge energy is the loop's alone.
  for (const auto &[idx, data] : eps_surfs)
  {
    if (!data.ownership || !data.ownership_rule || !data.localize_edge_energy ||
        data.edge_distances.empty() || data.save_local_edge_energy ||
        UsesFrequencyDependentSubstrate(data))
    {
      return false;
    }
  }
  return !eps_surfs.empty();
}

namespace
{

// Cache-blocked symmetric rank-k update of the response Gram: for basis rows i >= j,
// normal(i, j) += sum_s w_s a_i(s, 0) a_j(s, 0) and tangential(i, j) += sum_s w_s
// sum_{c >= 1} a_i(s, c) a_j(s, c), a_i = rows + i x row_size (sample-major, `components`
// amplitudes per sample), w_s = sample_weights[s] or 1. Rows are visited in blocks of
// basis fields over chunks of samples so every product streams contiguous memory.
void AccumulateInterfaceResponseGram(const double *rows, int basis_size,
                                     std::size_t sample_count, int components,
                                     const double *sample_weights,
                                     mfem::DenseMatrix &normal,
                                     mfem::DenseMatrix &tangential)
{
  constexpr int basis_block = 8;
  constexpr std::size_t sample_chunk = 2048;
  const std::size_t row_size = sample_count * static_cast<std::size_t>(components);
  for (int ib = 0; ib < basis_size; ib += basis_block)
  {
    const int ie = std::min(ib + basis_block, basis_size);
    for (int jb = 0; jb <= ib; jb += basis_block)
    {
      const int je = std::min(jb + basis_block, basis_size);
      for (std::size_t sb = 0; sb < sample_count; sb += sample_chunk)
      {
        const std::size_t se = std::min(sb + sample_chunk, sample_count);
        for (int i = ib; i < ie; i++)
        {
          const double *a = rows + static_cast<std::size_t>(i) * row_size;
          for (int j = jb; j < std::min(je, i + 1); j++)
          {
            const double *b = rows + static_cast<std::size_t>(j) * row_size;
            double n = 0.0, t = 0.0;
            for (std::size_t sample = sb; sample < se; sample++)
            {
              const double *as = a + sample * components;
              const double *bs = b + sample * components;
              double tangential_product = 0.0;
              for (int c = 1; c < components; c++)
              {
                tangential_product += as[c] * bs[c];
              }
              const double w = sample_weights ? sample_weights[sample] : 1.0;
              n += w * (as[0] * bs[0]);
              t += w * tangential_product;
            }
            normal(i, j) += n;
            tangential(i, j) += t;
          }
        }
      }
    }
  }
  for (int i = 0; i < basis_size; i++)
  {
    for (int j = 0; j < i; j++)
    {
      normal(j, i) = normal(i, j);
      tangential(j, i) = tangential(i, j);
    }
  }
}

}  // namespace

std::vector<SurfacePostOperator::InterfaceResponseSamples>
SurfacePostOperator::CacheInterfaceResponseSamples() const
{
  const auto &mesh = *h1_fespace.GetParMesh();
  const int sdim = mesh.SpaceDimension();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::vector<InterfaceResponseSamples> result;
  mfem::Vector point(sdim);
  for (const auto &[idx, data] : eps_surfs)
  {
    if (!data.localize_edge_energy)
    {
      continue;
    }
    InterfaceResponseSamples samples;
    samples.interface_index = idx;
    samples.data = &data;
    samples.components = sdim + 1;
    const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
      {
        continue;
      }
      auto *T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(be);
      const auto *fe = h1_fespace.GetBE(be);
      const auto &ir = data.ownership_rule
                           ? data.ownership_rule->Get(fe->GetGeomType())
                           : mfem::IntRules.Get(fe->GetGeomType(),
                                                fem::DefaultIntegrationOrder::Get(*T));
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
        const auto &ip = ir.IntPoint(q);
        T->SetIntPoint(&ip);
        T->Transform(ip, point);
        if (!data.Includes(point))
        {
          continue;
        }
        const auto nearest = data.edge_distance_tree->Nearest(point);
        MFEM_VERIFY(!data.ownership || ip.weight >= 0.0,
                    "Ownership matrix quadrature requires nonnegative weights!");
        samples.elements.push_back(be);
        samples.rules.push_back(&ir);
        samples.points.push_back(q);
        samples.weights.push_back(PhysicalQuadratureWeight(*T, ip, axisymmetric));
        samples.distances.push_back(std::sqrt(nearest.distance_squared));
      }
    }
    result.push_back(std::move(samples));
  }
  return result;
}

bool SurfacePostOperator::KeepsOwnedInterfaceSample(bool owned, double weight,
                                                    const std::vector<double> &windows)
{
  // A point the entry does not own enters its integrals as w x 0.0 and w x (window x 0.0)
  // (the filters return 0.0 without evaluating the field): exactly +-0 when w and every
  // window are finite, which leaves every partial sum unchanged; otherwise NaN, kept.
  return owned || !std::isfinite(weight) ||
         !std::all_of(windows.begin(), windows.end(),
                      [](double window) { return std::isfinite(window); });
}

const SurfacePostOperator::OwnedInterfaceSamples &
SurfacePostOperator::GetOwnedInterfaceSamples(int idx) const
{
  if (auto cached = owned_interface_samples.find(idx);
      cached != owned_interface_samples.end())
  {
    return cached->second;
  }
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  const auto &data = it->second;
  MFEM_VERIFY(data.ownership && data.ownership_rule,
              "The owned-sample cache serves interface ownership entries only!");
  auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const auto attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
  std::vector<double> windows(2 * data.edge_distances.size());
  OwnedInterfaceSamples samples;
  mfem::Vector point(mesh.SpaceDimension());
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
    {
      continue;
    }
    auto *T = mesh.GetBdrElementTransformation(be);
    const auto &rule = data.ownership_rule->Get(h1_fespace.GetBE(be)->GetGeomType());
    for (int q = 0; q < rule.GetNPoints(); q++)
    {
      const auto &ip = rule.IntPoint(q);
      MFEM_VERIFY(ip.weight >= 0.0, "Ownership quadrature requires nonnegative weights!");
      T->SetIntPoint(&ip);
      T->Transform(ip, point);
      const bool owned = data.Includes(point);
      const double weight = PhysicalQuadratureWeight(*T, ip, axisymmetric);
      if (!windows.empty())
      {
        // The windows of GetInterfaceEdgeElectricFieldEnergies at this point.
        const double distance = std::sqrt(data.edge_distance_tree->DistanceSquared(point));
        for (std::size_t i = 0; i < data.edge_distances.size(); i++)
        {
          const double radius = data.edge_distances[i];
          windows[2 * i] = OwnedSampleWindowWeight(distance, radius, mfem::infinity(),
                                                   data.edge_distance_smoothing);
          windows[2 * i + 1] = OwnedSampleWindowWeight(distance, radius, 2.0 * radius,
                                                       data.edge_distance_smoothing);
        }
      }
      if (!KeepsOwnedInterfaceSample(owned, weight, windows))
      {
        continue;
      }
      samples.elements.push_back(be);
      samples.rules.push_back(&rule);
      samples.points.push_back(q);
      samples.weights.push_back(weight);
      samples.owned.push_back(owned);
      samples.windows.insert(samples.windows.end(), windows.begin(), windows.end());
      if (data.localize_edge_energy)
      {
        // The local-edge loop reads these at the owned points only.
        std::size_t segment = 0;
        double segment_distance = 0.0, vertex_distance = 0.0;
        if (owned)
        {
          const auto nearest = data.edge_distance_tree->Nearest(point);
          segment = nearest.segment;
          segment_distance = std::sqrt(nearest.distance_squared);
          vertex_distance =
              data.edge_distance_tree->DistanceAlongEdgeToNonregularVertex(point, segment);
        }
        samples.segments.push_back(segment);
        samples.segment_distances.push_back(segment_distance);
        samples.vertex_distances.push_back(vertex_distance);
      }
    }
  }
  // The nine vectors grew by push_back (capacity up to twice their size): stored at size.
  samples.elements.shrink_to_fit();
  samples.rules.shrink_to_fit();
  samples.points.shrink_to_fit();
  samples.weights.shrink_to_fit();
  samples.owned.shrink_to_fit();
  samples.windows.shrink_to_fit();
  samples.segments.shrink_to_fit();
  samples.segment_distances.shrink_to_fit();
  samples.vertex_distances.shrink_to_fit();
  return owned_interface_samples.emplace(idx, std::move(samples)).first->second;
}

template <InterfaceDielectric Type>
void SurfacePostOperator::EvaluateInterfaceResponseRowImpl(
    const InterfaceResponseSamples &samples, const GridFunction &E, const GridFunction *D,
    double *row) const
{
  const auto &data = *samples.data;
  MFEM_VERIFY(!data.flux_recovery || D,
              "Streamed interface response requires recovered electric flux!");
  const auto &mesh = *h1_fespace.GetParMesh();
  InterfaceDielectricCoefficient<Type> evaluator(E, mat_op, data.t, data.epsilon,
                                                 &data.sum_sides_marker,
                                                 data.flux_recovery ? D : nullptr);
  mfem::Vector field;
  mfem::ElementTransformation *T = nullptr;
  int element = -1;
  for (std::size_t sample = 0; sample < samples.Count(); sample++)
  {
    if (samples.elements[sample] != element)
    {
      element = samples.elements[sample];
      T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(element);
    }
    const auto &ip = samples.rules[sample]->IntPoint(samples.points[sample]);
    T->SetIntPoint(&ip);
    evaluator.EvalEnergyField(*T, ip, field);
    MFEM_ASSERT(field.Size() == samples.components,
                "Invalid streamed interface energy field size!");
    const double scale = std::sqrt(0.5 * samples.weights[sample]);
    double *out = row + sample * static_cast<std::size_t>(samples.components);
    for (int c = 0; c < samples.components; c++)
    {
      out[c] = scale * field[c];
    }
  }
}

void SurfacePostOperator::EvaluateInterfaceResponseRow(
    const InterfaceResponseSamples &samples, const GridFunction &E, const GridFunction *D,
    double *row) const
{
  switch (samples.data->type)
  {
    case InterfaceDielectric::DEFAULT:
      EvaluateInterfaceResponseRowImpl<InterfaceDielectric::DEFAULT>(samples, E, D, row);
      break;
    case InterfaceDielectric::MA:
      EvaluateInterfaceResponseRowImpl<InterfaceDielectric::MA>(samples, E, D, row);
      break;
    case InterfaceDielectric::MS:
      EvaluateInterfaceResponseRowImpl<InterfaceDielectric::MS>(samples, E, D, row);
      break;
    case InterfaceDielectric::SA:
      EvaluateInterfaceResponseRowImpl<InterfaceDielectric::SA>(samples, E, D, row);
      break;
  }
}

template <InterfaceDielectric Type>
int SurfacePostOperator::CountSummedInterfaceResponseSamples(
    const InterfaceResponseSamples &samples, const GridFunction &E) const
{
  const auto &data = *samples.data;
  const auto &mesh = *h1_fespace.GetParMesh();
  InterfaceDielectricCoefficient<Type> probe(E, mat_op, data.t, data.epsilon,
                                             &data.sum_sides_marker);
  mfem::ElementTransformation *T = nullptr;
  int element = -1, count = 0;
  for (std::size_t sample = 0; sample < samples.Count(); sample++)
  {
    if (samples.elements[sample] != element)
    {
      element = samples.elements[sample];
      T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(element);
    }
    const auto &ip = samples.rules[sample]->IntPoint(samples.points[sample]);
    T->SetIntPoint(&ip);
    count += probe.IsSummedSample(*T, ip);
  }
  return count;
}

void SurfacePostOperator::VerifyBatchedInterfaceResponse(const GridFunction &E) const
{
  // The neighbouring elements of shared sheet faces (the other side on another process).
  auto &mesh = const_cast<mfem::ParMesh &>(*h1_fespace.GetParMesh());
  mesh.ExchangeFaceNbrData();
  for (const auto &samples : CacheInterfaceResponseSamples())
  {
    int summed = 0;
    switch (samples.data->type)
    {
      case InterfaceDielectric::DEFAULT:
        summed =
            CountSummedInterfaceResponseSamples<InterfaceDielectric::DEFAULT>(samples, E);
        break;
      case InterfaceDielectric::MA:
        summed = CountSummedInterfaceResponseSamples<InterfaceDielectric::MA>(samples, E);
        break;
      case InterfaceDielectric::MS:
        summed = CountSummedInterfaceResponseSamples<InterfaceDielectric::MS>(samples, E);
        break;
      case InterfaceDielectric::SA:
        break;
    }
    Mpi::GlobalSum(1, &summed, mesh.GetComm());
    MFEM_VERIFY(summed == 0,
                "Batched interface response fields (the aggregated response matrix, the "
                "response archive) cannot represent the summed energies of both sides of "
                "an interior sheet: interface dielectric "
                    << samples.interface_index << " has " << summed
                    << " quadrature samples on interior sheet faces whose two sides both "
                       "qualify (refused before the solve; SD-401 (d))!");
  }
}

std::vector<SurfacePostOperator::InterfaceResponseMatrix>
SurfacePostOperator::AssembleInterfaceResponseMatrices(
    const InterfaceResponseSamples &samples, const double *rows, int basis_size,
    MPI_Comm comm) const
{
  MFEM_VERIFY(basis_size > 0, "Streamed interface response requires basis fields!");
  const auto &data = *samples.data;
  auto Assemble = [&](const std::vector<double> *inside_weights, mfem::DenseMatrix &normal,
                      mfem::DenseMatrix &tangential)
  {
    normal.SetSize(basis_size);
    normal = 0.0;
    tangential.SetSize(basis_size);
    tangential = 0.0;
    if (samples.Count() > 0)
    {
      AccumulateInterfaceResponseGram(rows, basis_size, samples.Count(), samples.components,
                                      inside_weights ? inside_weights->data() : nullptr,
                                      normal, tangential);
    }
    Mpi::GlobalSum(normal.Height() * normal.Width(), normal.GetData(), comm);
    Mpi::GlobalSum(tangential.Height() * tangential.Width(), tangential.GetData(), comm);
  };

  mfem::DenseMatrix total_normal, total_tangential;
  Assemble(nullptr, total_normal, total_tangential);

  std::vector<InterfaceResponseMatrix> result;
  result.reserve(data.edge_distances.size());
  std::vector<double> inside_weights(samples.Count());
  for (const double radius : data.edge_distances)
  {
    for (std::size_t sample = 0; sample < samples.Count(); sample++)
    {
      inside_weights[sample] =
          1.0 - EdgeDistanceOutsideWeight(samples.distances[sample], radius,
                                          data.edge_distance_smoothing);
    }
    InterfaceResponseMatrix entry;
    entry.distance = radius;
    entry.energy_total_normal = total_normal;
    entry.energy_total_tangential = total_tangential;
    Assemble(&inside_weights, entry.energy_inside_normal, entry.energy_inside_tangential);
    entry.energy_total = entry.energy_total_normal;
    entry.energy_total += entry.energy_total_tangential;
    entry.energy_inside = entry.energy_inside_normal;
    entry.energy_inside += entry.energy_inside_tangential;
    result.push_back(std::move(entry));
  }
  return result;
}

const SurfacePostOperator::LocalVolumeEdgeEnergyCache &
SurfacePostOperator::GetLocalVolumeEdgeElectricFieldEnergies(
    const InterfaceDielectricData &data, const GridFunction &E) const
{
  for (const auto &entry : local_volume_edge_energy_cache)
  {
    if (entry.edge_distance_tree == data.edge_distance_tree.get() &&
        entry.edge_distances == data.edge_distances &&
        entry.edge_distance_smoothing == data.edge_distance_smoothing &&
        entry.edge_frame_normal == data.edge_frame_normal)
    {
      return entry;
    }
  }

  const auto &mesh = *E.ParFESpace()->GetParMesh();
  const std::size_t edge_count = data.edge_distance_tree->Size();
  const std::size_t radius_count = data.edge_distances.size();
  auto &entry = local_volume_edge_energy_cache.emplace_back(
      LocalVolumeEdgeEnergyCache{data.edge_distance_tree.get(),
                                 data.edge_distances,
                                 data.edge_distance_smoothing,
                                 data.edge_frame_normal,
                                 std::vector<double>(radius_count * edge_count, 0.0),
                                 std::vector<double>(radius_count * edge_count, 0.0),
                                 {}});
  for (auto &component : entry.polarized_energies)
  {
    component.assign(radius_count * edge_count, 0.0);
  }
  const double max_distance =
      2.0 * data.edge_distances.back() * (1.0 + data.edge_distance_smoothing);

  std::vector<EdgeFrame> frames;
  frames.reserve(edge_count);
  for (std::size_t edge = 0; edge < edge_count; edge++)
  {
    const auto &normal = data.edge_distance_tree->HasProcessNormals()
                             ? data.edge_distance_tree->GetProcessNormal(edge)
                             : data.edge_frame_normal;
    frames.push_back(BuildEdgeFrame(data.edge_distance_tree->GetSegment(edge), normal,
                                    mesh.SpaceDimension()));
  }

  mfem::Vector point(mesh.SpaceDimension());
  mfem::Vector field(mesh.SpaceDimension()), displacement(mesh.SpaceDimension());
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::IsoparametricTransformation T;
    mesh.GetElementTransformation(e, &T);
    const auto &ir =
        mfem::IntRules.Get(T.GetGeometryType(), fem::DefaultIntegrationOrder::Get(T));
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      const auto &ip = ir.IntPoint(q);
      T.SetIntPoint(&ip);
      T.Transform(ip, point);
      const auto nearest = data.edge_distance_tree->Nearest(point);
      const double distance = std::sqrt(nearest.distance_squared);
      if (distance >= max_distance)
      {
        continue;
      }

      const auto &frame = frames[nearest.segment];
      const auto &segment = data.edge_distance_tree->GetSegment(nearest.segment);
      const double vertex_distance =
          data.edge_distance_tree->DistanceAlongEdgeToNonregularVertex(point,
                                                                       nearest.segment);
      std::array<double, 6> component_energy{};
      auto AddFieldEnergy = [&](const mfem::ParGridFunction &grid_function)
      {
        grid_function.GetVectorValue(T, ip, field);
        mat_op.GetPermittivityReal(T.Attribute).Mult(field, displacement);
        const auto polarized =
            GetPolarizedEdgeEnergyDensity(point, segment, frame, field, displacement);
        for (std::size_t component = 0; component < 6; component++)
        {
          component_energy[component] += polarized[component];
        }
      };
      AddFieldEnergy(E.Real());
      if (E.HasImag())
      {
        AddFieldEnergy(E.Imag());
      }
      const double integration_weight = PhysicalQuadratureWeight(T, ip, axisymmetric);
      for (std::size_t radius = 0; radius < radius_count; radius++)
      {
        const double matching_distance = data.edge_distances[radius];
        const double annulus_weight =
            EdgeDistanceWindowWeight(distance, matching_distance, 2.0 * matching_distance,
                                     data.edge_distance_smoothing);
        const double vertex_weight =
            1.0 - EdgeDistanceOutsideWeight(vertex_distance, matching_distance,
                                            data.edge_distance_smoothing);
        const std::size_t result = radius * edge_count + nearest.segment;
        for (std::size_t component = 0; component < 6; component++)
        {
          const double energy =
              annulus_weight * integration_weight * component_energy[component];
          entry.polarized_energies[component][result] += energy;
          entry.energies[result] += energy;
          entry.vertex_energies[result] += vertex_weight * energy;
        }
      }
    }
  }
  Mpi::GlobalSum(static_cast<int>(entry.energies.size()), entry.energies.data(),
                 E.GetComm());
  Mpi::GlobalSum(static_cast<int>(entry.vertex_energies.size()),
                 entry.vertex_energies.data(), E.GetComm());
  for (auto &component : entry.polarized_energies)
  {
    Mpi::GlobalSum(static_cast<int>(component.size()), component.data(), E.GetComm());
    ApplyTimeAverage(E, component);
  }
  ApplyTimeAverage(E, entry.energies);
  ApplyTimeAverage(E, entry.vertex_energies);
  return entry;
}

std::size_t SurfacePostOperator::GetNInterfaceLocalEdgeEntries() const
{
  std::size_t size = 0;
  for (const auto &[idx, data] : eps_surfs)
  {
    if (data.localize_edge_energy && data.save_local_edge_energy)
    {
      size += data.edge_distances.size() * data.edge_distance_tree->Size();
    }
  }
  return size;
}

bool SurfacePostOperator::NeedsFluxRecovery() const
{
  return std::any_of(eps_surfs.begin(), eps_surfs.end(),
                     [](const auto &entry) { return entry.second.flux_recovery; });
}

void SurfacePostOperator::ResetInterfaceLocalEdgeEnergyCache() const
{
  local_volume_edge_energy_cache.clear();
}

InterfaceDielectricSides SurfacePostOperator::GetInterfaceBdrElementSides(
    const InterfaceDielectricData &data, int i, mfem::FaceElementTransformations &FET,
    mfem::IsoparametricTransformation &T1, mfem::IsoparametricTransformation &T2) const
{
  const auto &mesh = *nd_fespace.GetParMesh();
  BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2);
  const int attr = mesh.GetBdrAttribute(i);
  const bool has_elem2 = (FET.Elem2 != nullptr);
  return GetInterfaceDielectricSides(
      data.type, mat_op, FET.Elem1->Attribute, has_elem2 ? FET.Elem2->Attribute : 0,
      has_elem2 && attr <= data.sum_sides_marker.Size() && data.sum_sides_marker[attr - 1]);
}

std::vector<SurfacePostOperator::InterfaceAmplitudeMap>
SurfacePostOperator::GetInterfaceAmplitudeMaps(const InterfaceDielectricData &data,
                                               const std::vector<int> &bdr_elems,
                                               int &num_amplitudes) const
{
  // Linear amplitudes of the interface dielectric energy: at every quadrature point, the
  // energy density of the field E is a sum of squares of linear functions of E, so with the
  // quadrature weight folded in, U(E, E) = Σ_q |P_q E_q|² for small projections P_q. The
  // quadrature rule, the evaluation sides, and the integrands follow the interface energy
  // functional (see SurfaceFunctional and InterfaceDielectricCoefficient):
  //   DEFAULT: 1/2 t ε |E|²,   MA: 1/2 t/ε |n⋅E|²,   MS: 1/2 t/ε |n⋅(ε_S E)|²,
  //   SA:      1/2 t ε |E_t|² + 1/2 t/ε |n⋅E|²,
  // with E from one side of an interior boundary, or the average of both sides when both
  // qualify, or the energies of both sides summed on boundaries separating the fields on
  // their two sides (except SA). The MS substrate permittivity ε_S is that of the constant
  // material tables, with the high-frequency permittivity ε∞ of a frequency-dependent
  // substrate (as the mass matrix of the reduced model), where the interface energy at a
  // frequency ω uses |ε(iω)|. For each attached element, the map from its dofs to the
  // amplitudes is P_q (vshape_q)ᵀ T⁻¹ with vshape_q the physical H(curl) shape functions
  // and T the element dof transformation.
  auto &mesh = *nd_fespace.GetParMesh();
  const int sdim = mesh.SpaceDimension();
  double s0 = 0.0, s1 = 0.0;
  const int num_amp = InterfaceAmplitudesPerPoint(data.type, sdim);
  switch (data.type)
  {
    case InterfaceDielectric::DEFAULT:
      s0 = 0.5 * data.t * data.epsilon;
      break;
    case InterfaceDielectric::MA:
    case InterfaceDielectric::MS:
      s0 = 0.5 * data.t / data.epsilon;
      break;
    case InterfaceDielectric::SA:
      s0 = 0.5 * data.t * data.epsilon;
      s1 = 0.5 * data.t / data.epsilon;
      break;
  }
  MFEM_VERIFY(s0 >= 0.0 && s1 >= 0.0,
              "Interface dielectric energy matrices require a nonnegative thickness and "
              "permittivity!");

  // At most two maps per boundary element, reserved: the moves of mfem::Array and
  // mfem::DenseMatrix are not noexcept, so that a reallocation would copy the maps.
  std::vector<InterfaceAmplitudeMap> maps;
  maps.reserve(2 * bdr_elems.size());
  num_amplitudes = 0;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2, Tb;
  mfem::DenseMatrix vshape, P(num_amp, sdim), PV;
  mfem::Vector normal(sdim);
  for (int i : bdr_elems)
  {
    // Evaluation sides, selected once per boundary element from the attached element
    // attributes (GetInterfaceDielectricSides): side 0 = FET.Elem1 or FET.Elem2, and
    // optionally side 1 = FET.Elem2.
    const auto sides = GetInterfaceBdrElementSides(data, i, FET, T1, T2);
    if (!sides.first)
    {
      continue;  // Neither side qualifies: no contribution
    }
    const std::array<int, 2> side_elem = {sides.first, sides.second ? sides.second : -1};
    const bool two_sided = (sides.second > 0);
    const bool sum_sides = sides.sum;
    const int num_sides = two_sided ? 2 : 1;
    const int amp_per_point = sum_sides ? 2 * num_amp : num_amp;
    const double side_scale = (two_sided && !sum_sides) ? 0.5 : 1.0;  // Averaged sides

    const auto bdr_geom = mesh.GetBdrElementGeometry(i);
    const auto &ir =
        mfem::IntRules.Get(bdr_geom, fem::DefaultIntegrationOrder::Get(mesh, bdr_geom));
    const int nq = ir.GetNPoints();
    std::array<InterfaceAmplitudeMap *, 2> side_map = {nullptr, nullptr};
    std::array<const mfem::FiniteElement *, 2> side_fe = {nullptr, nullptr};
    std::array<mfem::DofTransformation, 2> side_doftrans;
    std::array<int, 2> side_attr = {0, 0};
    for (int s = 0; s < num_sides; s++)
    {
      // The maps of averaged sides add to the same amplitudes, and those of summed sides
      // to their own: the amplitudes of side 0 at all quadrature points, then those of side
      // 1.
      auto &map = maps.emplace_back();
      const int elem = (side_elem[s] == 1) ? FET.Elem1No : FET.Elem2No;
      map.ghost = (elem >= mesh.GetNE());
      map.offset = num_amplitudes + ((sum_sides && s == 1) ? nq * num_amp : 0);
      if (map.ghost)
      {
        nd_fespace.GetFaceNbrElementVDofs(elem - mesh.GetNE(), map.vdofs, side_doftrans[s]);
        side_fe[s] = nd_fespace.GetFaceNbrFE(elem - mesh.GetNE());
      }
      else
      {
        nd_fespace.GetElementVDofs(elem, map.vdofs, side_doftrans[s]);
        side_fe[s] = nd_fespace.GetFE(elem);
      }
      side_attr[s] = (side_elem[s] == 1) ? FET.Elem1->Attribute : FET.Elem2->Attribute;
      map.A.SetSize(nq * num_amp, side_fe[s]->GetDof());
      map.A = 0.0;
    }
    for (int s = 0; s < num_sides; s++)
    {
      side_map[s] = &maps[maps.size() - num_sides + s];
    }

    for (int q = 0; q < nq; q++)
    {
      const auto &ip = ir.IntPoint(q);
      mesh.GetBdrElementTransformation(i, &Tb);
      Tb.SetIntPoint(&ip);
      const double w = ip.weight * Tb.Weight();
      mfem::CalcOrtho(Tb.Jacobian(), normal);
      normal /= normal.Norml2();
      BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2,
                                                                       &ip);
      for (int s = 0; s < num_sides; s++)
      {
        // Amplitude projection P (num_amp × sdim) for this side, including the square root
        // of the weighted integrand scale and the averaging factor. MS uses the substrate
        // permittivity of the evaluated side when the side energies are summed, and that of
        // side 0 for the averaged field, as the energy functional.
        const double r0 = side_scale * std::sqrt(w * s0);
        P = 0.0;
        switch (data.type)
        {
          case InterfaceDielectric::DEFAULT:
            for (int d = 0; d < sdim; d++)
            {
              P(d, d) = r0;
            }
            break;
          case InterfaceDielectric::MA:
            for (int d = 0; d < sdim; d++)
            {
              P(0, d) = r0 * normal(d);
            }
            break;
          case InterfaceDielectric::MS:
            {
              const auto eps = mat_op.GetPermittivityReal(side_attr[sum_sides ? s : 0]);
              for (int d = 0; d < sdim; d++)
              {
                double c = 0.0;
                for (int k = 0; k < sdim; k++)
                {
                  c += normal(k) * eps(k, d);
                }
                P(0, d) = r0 * c;
              }
            }
            break;
          case InterfaceDielectric::SA:
            {
              const double r1 = side_scale * std::sqrt(w * s1);
              for (int d = 0; d < sdim; d++)
              {
                for (int k = 0; k < sdim; k++)
                {
                  P(d, k) = r0 * ((d == k ? 1.0 : 0.0) - normal(d) * normal(k));
                }
                P(sdim, d) = r1 * normal(d);
              }
            }
            break;
        }

        // Rows of this point in the map of this side: P vshapeᵀ.
        auto &T = (side_elem[s] == 1) ? *FET.Elem1 : *FET.Elem2;
        vshape.SetSize(side_fe[s]->GetDof(), sdim);
        side_fe[s]->CalcVShape(T, vshape);
        PV.SetSize(num_amp, side_fe[s]->GetDof());
        mfem::MultABt(P, vshape, PV);
        const int row0 = q * num_amp;
        for (int j = 0; j < PV.Width(); j++)
        {
          for (int r = 0; r < num_amp; r++)
          {
            side_map[s]->A(row0 + r, j) = PV(r, j);
          }
        }
      }
    }

    // Fold the element dof transformations into the maps, A ← A T⁻¹, so that they apply to
    // the element dofs gathered from the grid function (see GridFunction::GetVectorValue).
    for (int s = 0; s < num_sides; s++)
    {
      if (side_doftrans[s].IsIdentity())
      {
        continue;
      }
      auto &A = side_map[s]->A;
      const int ndof = A.Width();
      mfem::DenseMatrix Tinv(ndof);
      mfem::Vector col(ndof);
      for (int j = 0; j < ndof; j++)
      {
        col = 0.0;
        col(j) = 1.0;
        side_doftrans[s].InvTransformPrimal(col);
        Tinv.SetCol(j, col);
      }
      mfem::DenseMatrix ATinv(A.Height(), ndof);
      mfem::Mult(A, Tinv, ATinv);
      A = ATinv;
    }
    num_amplitudes += nq * amp_per_point;
  }
  return maps;
}

std::map<int, Eigen::MatrixXd> SurfacePostOperator::GetInterfaceElectricFieldEnergyMatrices(
    int num_fields, const std::function<mfem::ParGridFunction &(int)> &field,
    std::size_t memory_budget) const
{
  // Evaluate each field into its amplitudes at the quadrature points of the interfaces (one
  // column of A per field) and accumulate B = Aᵀ A, reduced over the processes. The
  // amplitudes of all fields, and the maps to them from the element dofs, are stored at
  // once, so to bound their memory the interface boundary elements are split into passes,
  // each of which evaluates all fields again (every process runs the same number of passes,
  // as evaluating a field is collective).
  std::map<int, Eigen::MatrixXd> energy;
  if (eps_surfs.empty() || num_fields <= 0)
  {
    return energy;
  }
  BlockTimer bt(Timer::POSTPRO);
  auto &mesh = *nd_fespace.GetParMesh();
  mesh.ExchangeFaceNbrData();
  nd_fespace.ExchangeFaceNbrData();
  const int sdim = mesh.SpaceDimension();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;

  // Split the boundary elements of the interfaces into passes of at most memory_budget
  // bytes, but for a single boundary element: a boundary element with r rows of amplitudes
  // per side (its quadrature points times the amplitudes per point), and d dofs of its
  // evaluated sides, stores r n values of A for n fields, or 2 r n when the energies of its
  // sides are summed, r d values of its maps, and d dof indices.
  std::vector<std::map<int, std::vector<int>>> passes(1);
  std::size_t pass_bytes = 0;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  for (const auto &[idx, data] : eps_surfs)
  {
    energy.emplace(idx, Eigen::MatrixXd::Zero(num_fields, num_fields));
    const mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    const int num_amp = InterfaceAmplitudesPerPoint(data.type, sdim);
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
      if (!attr_marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      const auto sides = GetInterfaceBdrElementSides(data, i, FET, T1, T2);
      if (!sides.first)
      {
        continue;  // Neither side qualifies: no contribution
      }
      std::size_t num_dofs = 0;
      for (int side : {sides.first, sides.second})
      {
        if (side > 0)
        {
          const int elem = (side == 1) ? FET.Elem1No : FET.Elem2No;
          num_dofs += (elem >= mesh.GetNE())
                          ? nd_fespace.GetFaceNbrFE(elem - mesh.GetNE())->GetDof()
                          : nd_fespace.GetFE(elem)->GetDof();
        }
      }
      const auto bdr_geom = mesh.GetBdrElementGeometry(i);
      const std::size_t rows =
          static_cast<std::size_t>(
              mfem::IntRules
                  .Get(bdr_geom, fem::DefaultIntegrationOrder::Get(mesh, bdr_geom))
                  .GetNPoints()) *
          num_amp;
      const std::size_t bytes =
          sizeof(double) * rows *
              ((sides.sum ? 2 : 1) * static_cast<std::size_t>(num_fields) + num_dofs) +
          sizeof(int) * num_dofs;
      if (pass_bytes > 0 && pass_bytes + bytes > memory_budget)
      {
        passes.emplace_back();
        pass_bytes = 0;
      }
      passes.back()[idx].push_back(i);
      pass_bytes += bytes;
    }
  }
  int num_passes = static_cast<int>(passes.size());
  Mpi::GlobalMax(1, &num_passes, nd_fespace.GetComm());
  passes.resize(num_passes);

  mfem::Vector x_e;
  for (const auto &pass : passes)
  {
    struct Interface
    {
      std::vector<InterfaceAmplitudeMap> maps;
      Eigen::MatrixXd A;
    };
    std::map<int, Interface> interfaces;
    for (const auto &[idx, bdr_elems] : pass)
    {
      auto &interface = interfaces[idx];
      int num_amplitudes = 0;
      interface.maps =
          GetInterfaceAmplitudeMaps(eps_surfs.at(idx), bdr_elems, num_amplitudes);
      interface.A = Eigen::MatrixXd::Zero(num_amplitudes, num_fields);
    }
    for (int k = 0; k < num_fields; k++)
    {
      auto &E = field(k);
      MFEM_VERIFY(E.ParFESpace() == &nd_fespace,
                  "Interface dielectric energy matrices require fields on the H(curl) "
                  "space of the surface postprocessing operator!");
      E.ExchangeFaceNbrData();
      const auto &E_nbr = E.FaceNbrData();
      for (auto &[idx, interface] : interfaces)
      {
        double *a = interface.A.col(k).data();
        for (const auto &map : interface.maps)
        {
          if (map.ghost)
          {
            E_nbr.GetSubVector(map.vdofs, x_e);
          }
          else
          {
            E.GetSubVector(map.vdofs, x_e);
          }
          mfem::Vector a_e(a + map.offset, map.A.Height());
          map.A.AddMult(x_e, a_e);
        }
      }
    }
    for (auto &[idx, interface] : interfaces)
    {
      energy.at(idx).selfadjointView<Eigen::Lower>().rankUpdate(interface.A.transpose());
    }
  }
  for (auto &[idx, B_lower] : energy)
  {
    Eigen::MatrixXd B = B_lower.selfadjointView<Eigen::Lower>();
    Mpi::GlobalSum(num_fields * num_fields, B.data(), nd_fespace.GetComm());
    B_lower = 0.5 * (B + B.transpose());
  }
  return energy;
}

double SurfacePostOperator::GetLocalSurfaceIntegral(mfem::Coefficient &f,
                                                    const mfem::Array<int> &attr_marker,
                                                    int quadrature_order) const
{
  // Integrate the coefficient over the boundary attributes making up this surface index.
  if (quadrature_order > 0)
  {
    const OwnershipQuadrature rules(quadrature_order);
    auto &mesh = *h1_fespace.GetParMesh();
    double integral = 0.0;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
      {
        continue;
      }
      auto *T = mesh.GetBdrElementTransformation(be);
      const auto &rule = rules.Get(h1_fespace.GetBE(be)->GetGeomType());
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
        const auto &point = rule.IntPoint(q);
        MFEM_VERIFY(point.weight >= 0.0,
                    "Ownership quadrature requires nonnegative weights!");
        T->SetIntPoint(&point);
        integral += PhysicalQuadratureWeight(*T, point, axisymmetric) * f.Eval(*T, point);
      }
    }
    return integral;
  }
  AxisymmetricMeasureCoefficient axisymmetric_f(f);
  mfem::LinearForm s(&h1_fespace);
  s.AddBoundaryIntegrator(
      new BoundaryLFIntegrator(
          axisymmetric ? static_cast<mfem::Coefficient &>(axisymmetric_f) : f),
      const_cast<mfem::Array<int> &>(attr_marker));
  s.UseFastAssembly(false);
  s.UseDevice(false);
  s.Assemble();
  s.UseDevice(true);
  return linalg::LocalSum(s);
}

std::vector<std::array<std::complex<double>, 3>> SurfacePostOperator::GetFarFieldrE(
    const std::vector<std::pair<double, double>> &theta_phi_pairs, const GridFunction &E,
    const GridFunction &B, std::complex<double> omega) const
{
  if (theta_phi_pairs.empty())
    return {};
  MFEM_VERIFY(nd_fespace.GetParMesh()->SpaceDimension() == 3,
              "Far-field computation is only available for 3D simulations!");
  BlockTimer bt0(Timer::POSTPRO_FARFIELD);

  // Compute target unit vectors from the given theta and phis.
  std::vector<std::array<double, 3>> r_naughts;
  r_naughts.reserve(theta_phi_pairs.size());
  for (const auto &[theta, phi] : theta_phi_pairs)
  {
    r_naughts.emplace_back(std::array<double, 3>{
        std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)});
  }

  const auto &mesh = *nd_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, farfield.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-point host
  // coefficient evaluation in the MFEM path. Observation directions are part of the
  // assembled operator and must therefore invalidate the cached functional when changed.
  const bool use_ceed = E.HasImag() && B.HasImag();
  if (use_ceed && (!farfield_func || farfield_func_dirs != r_naughts))
  {
    farfield_func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, *E.ParFESpace(), *B.ParFESpace(), mat_op, r_naughts);
    farfield_func_dirs = r_naughts;
  }
  if (use_ceed && farfield_func && farfield_func->IsValid())
  {
    return farfield_func->EvalFarField(E, B, omega);
  }
  if (use_ceed)
  {
    RequireCeedSurfaceFunctional(farfield_func.get(), "3D far-field postprocessing");
  }

  MFEM_VERIFY(!farfield.interior, "Far-field extraction on interior surfaces requires "
                                  "complex-valued fields (libCEED path)!");

  // The wave speed and impedance of the exterior medium: c₀ at Re ε(i Re{ω}) for a
  // frequency-dependent one, as in the libCEED functional.
  const mfem::DenseTensor c0 =
      farfield_models.empty() ? mat_op.GetLightSpeed()
                              : mat_op.EvaluateLightSpeed(omega.real(), farfield_models);

  // Integrate. Each MPI process computes its contribution and we will reduce
  // everything at the end. We make them std::vector<std::array<double, 3>>
  // because we want a very simple memory layout so that we can reduce
  // everything with two MPI calls.
  std::vector<std::array<double, 3>> integrals_r(theta_phi_pairs.size());
  std::vector<std::array<double, 3>> integrals_i(theta_phi_pairs.size());

  for (int i = 0; i < mesh.GetNBE(); i++)
  {
    if (!attr_marker[mesh.GetBdrAttribute(i) - 1])
      continue;

    auto *T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(i);
    const auto *fe = nd_fespace.GetBE(i);
    const auto *ir =
        &mfem::IntRules.Get(fe->GetGeomType(), fem::DefaultIntegrationOrder::Get(*T));

    AddStrattonChuIntegrandAtElement(E, B, mat_op, c0, omega.real(), omega.imag(),
                                     r_naughts, *T, *ir, integrals_r, integrals_i);
  }

  double *data_r_ptr = integrals_r.data()->data();
  double *data_i_ptr = integrals_i.data()->data();
  std::size_t total_elements = integrals_r.size() * 3;
  Mpi::GlobalSum(total_elements, data_i_ptr, E.GetComm());
  Mpi::GlobalSum(total_elements, data_r_ptr, E.GetComm());

  // Finally, we apply cross product to reduced integrals and package the result
  // in a neatly accessible vector of arrays of complex numbers.
  std::vector<std::array<std::complex<double>, 3>> result(theta_phi_pairs.size());
  StaticVector<3> tmp_r, tmp_i;
  for (std::size_t k = 0; k < theta_phi_pairs.size(); k++)
  {
    linalg::Cross3(r_naughts[k], integrals_r[k], tmp_r);
    linalg::Cross3(r_naughts[k], integrals_i[k], tmp_i);
    for (std::size_t d = 0; d < 3; d++)
    {
      result[k][d] = std::complex<double>{tmp_r[d], tmp_i[d]};
    }
  }
  return result;
}

}  // namespace palace
