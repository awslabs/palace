// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "surfaceresponselocator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include "models/surfaceresponseoperator.hpp"
#include "utils/collectiveenvironment.hpp"
#include "utils/communication.hpp"

namespace palace
{

bool TakeFirstExchangeCensus(MPI_Comm comm)
{
  static bool taken = false;
  if (taken || !ResponseMemoryCensusEnabled(comm))
  {
    return false;
  }
  taken = true;
  return true;
}

int LocatorExchangeBlockQueries(MPI_Comm comm)
{
  // Lane fix-response-memory round 3 M1 (decision 1501): the local points (lines) a rank
  // sends per round of the point locator's candidate / fallback exchanges and of the
  // Maxwell line exchange. With every rank sending at most 4,096 points to a destination
  // per round, one rank of 1,536 receives at most 6.3 M queries per round (0.35 GB of
  // coordinates + answers; 0.50 GB in the fallback form) however its routing boxes lie.
  // Results-neutral (every query of a point travels in one round; the per-point answers
  // and selection rules are unchanged). The test-only override is read collectively (C10).
  constexpr int default_block_queries = 4096;
  const auto environment = CollectiveGetenv(comm, "PALACE_RESPONSE_EXCHANGE_BLOCK_QUERIES");
  if (!environment || environment->empty())
  {
    return default_block_queries;
  }
  const long long value = std::atoll(environment->c_str());
  MFEM_VERIFY(value > 0 && value <= std::numeric_limits<int>::max(),
              "PALACE_RESPONSE_EXCHANGE_BLOCK_QUERIES must be a positive point count "
              "(default 4096)!");
  return static_cast<int>(value);
}

RoutingBoxGrid::RoutingBoxGrid(const std::vector<double> &routing, int ranks, int boxes,
                               int dimension_, double tolerance_)
  : dimension(dimension_), tolerance(tolerance_)
{
  all_ranks.resize(static_cast<std::size_t>(ranks));
  std::iota(all_ranks.begin(), all_ranks.end(), 0);
  // The used boxes, widened, rank after rank; their union.
  struct Wide
  {
    int rank;
    std::array<double, 3> min, max;
  };
  std::vector<Wide> wide;
  lo.fill(std::numeric_limits<double>::infinity());
  hi.fill(-std::numeric_limits<double>::infinity());
  for (int r = 0; r < ranks; r++)
  {
    for (int b = 0; b < boxes; b++)
    {
      const double *v = routing.data() + 6 * (static_cast<std::size_t>(r) * boxes + b);
      Wide w{r, {}, {}};
      bool used = true;
      for (int d = 0; d < dimension; d++)
      {
        w.min[d] = v[d] - tolerance, w.max[d] = v[3 + d] + tolerance;
        scan_all = scan_all || std::isnan(w.min[d]) || std::isnan(w.max[d]);
        used = used && w.min[d] <= w.max[d];
      }
      if (!used)
      {
        continue;  // it contains no point at any tolerance up to this one
      }
      for (int d = 0; d < dimension; d++)
      {
        lo[d] = std::min(lo[d], w.min[d]), hi[d] = std::max(hi[d], w.max[d]);
      }
      wide.push_back(w);
    }
  }
  if (scan_all || wide.empty())
  {
    offsets.assign(2, 0);  // one cell of no rank (scan_all: Candidates gives every rank)
    return;
  }
  // The cells a dimension: the cube root of the boxes' count (at most 64), halved while
  // the cells' lists would hold more than 64 ranks a box.
  const auto cells_of = [&](const Wide &w, int d)
  { return std::pair<int, int>{CellOf(w.min[d], d), CellOf(w.max[d], d)}; };
  int m = std::clamp(static_cast<int>(std::ceil(std::cbrt(double(wide.size())))), 1, 64);
  for (;; m /= 2)
  {
    for (int d = 0; d < 3; d++)
    {
      const bool flat = d >= dimension || !(hi[d] > lo[d]) || !std::isfinite(hi[d] - lo[d]);
      n[d] = flat ? 1 : m;
      inv[d] = flat ? 0.0 : n[d] / (hi[d] - lo[d]);
    }
    double entries = 0.0;
    for (const Wide &w : wide)
    {
      double cells = 1.0;
      for (int d = 0; d < dimension; d++)
      {
        const auto [c0, c1] = cells_of(w, d);
        cells *= double(c1 - c0 + 1);
      }
      entries += cells;
    }
    if (m <= 1 || entries <= 64.0 * double(wide.size()))
    {
      break;
    }
  }
  // Two passes (count, fill): the ranks come increasing; a rank once a cell.
  const std::size_t cells = static_cast<std::size_t>(n[0]) * n[1] * n[2];
  for (const bool fill : {false, true})
  {
    std::vector<int> last(cells, -1), cursor(fill ? offsets : std::vector<int>());
    if (!fill)
    {
      offsets.assign(cells + 1, 0);
    }
    for (const Wide &w : wide)
    {
      std::array<std::pair<int, int>, 3> c = {{{0, 0}, {0, 0}, {0, 0}}};
      for (int d = 0; d < dimension; d++)
      {
        c[d] = cells_of(w, d);
      }
      for (int i = c[0].first; i <= c[0].second; i++)
      {
        for (int j = c[1].first; j <= c[1].second; j++)
        {
          for (int k = c[2].first; k <= c[2].second; k++)
          {
            const std::size_t cell = (static_cast<std::size_t>(i) * n[1] + j) * n[2] + k;
            if (last[cell] == w.rank)
            {
              continue;
            }
            last[cell] = w.rank;
            fill ? void(cell_ranks[cursor[cell]++] = w.rank) : void(offsets[cell + 1]++);
          }
        }
      }
    }
    if (!fill)
    {
      std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
      cell_ranks.resize(static_cast<std::size_t>(offsets.back()));
    }
  }
}

int RoutingBoxGrid::CellOf(double x, int d) const
{
  // Monotone in x (a subtraction, a product by a positive number, a floor, a clamp): a
  // point between a box's widened bounds lies in a cell between the bounds' cells.
  const double c = std::floor((x - lo[d]) * inv[d]);
  return !(c > 0.0) ? 0 : (c >= double(n[d] - 1)) ? n[d] - 1 : static_cast<int>(c);
}

std::pair<const int *, const int *>
RoutingBoxGrid::Candidates(const std::array<double, 3> &point) const
{
  std::size_t cell = 0;
  bool outside = false;
  for (int d = 0; d < dimension; d++)
  {
    if (scan_all || std::isnan(point[d]))
    {
      return AllRanks();
    }
    outside = outside || point[d] < lo[d] || point[d] > hi[d];
    cell = cell * static_cast<std::size_t>(n[d]) +
           static_cast<std::size_t>(CellOf(point[d], d));
  }
  for (int d = dimension; d < 3; d++)
  {
    cell *= static_cast<std::size_t>(n[d]);
  }
  if (outside)
  {
    return {nullptr, nullptr};
  }
  return {cell_ranks.data() + offsets[cell], cell_ranks.data() + offsets[cell + 1]};
}

long long int LocatorExchangeRounds(std::size_t local_count, int block_queries,
                                    MPI_Comm comm)
{
  // At least one round (the unblocked form's one exchange), then the most any rank needs.
  long long int rounds = std::max<long long int>(
      1, static_cast<long long int>(
             (local_count + static_cast<std::size_t>(block_queries) - 1) /
             static_cast<std::size_t>(block_queries)));
  Mpi::GlobalMax(1, &rounds, comm);
  return rounds;
}

void VerifyIntCommunicationPlan(const std::vector<int> &counts, int scale, const char *what)
{
  // Round 3 M1: the int entry counts and prefix sums of an MPI plan, summed in 64 bit and
  // checked at the plan's largest scale before the int plan is formed (never a wrap).
  long long int total = 0;
  for (const int count : counts)
  {
    MFEM_VERIFY(count >= 0, "Negative count in the " << what << " communication plan!");
    total += count;
  }
  MFEM_VERIFY(total * scale <= std::numeric_limits<int>::max(),
              "The " << what << " communication plan exceeds 32-bit MPI counts (" << total
                     << " items x " << scale << ")!");
}

bool ResponseExchangeSummaryEnabled(MPI_Comm comm)
{
  // Round 3 M3 (decision 1501): the log-only receive-count summary of the point locator's
  // candidate exchange; the root's value on every rank (C10: the summary is collective).
  return CollectiveEnvironmentFlag(comm, "PALACE_RESPONSE_EXCHANGE_SUMMARY");
}

MaxwellLineCoverage ResolveMaxwellLineCoverage(
    std::vector<std::pair<double, double>> element_intervals,
    std::vector<std::pair<double, double>> in_face_intervals, double line_length,
    double coordinate_scale, int line_index, const std::array<double, 3> &begin_point,
    const std::array<double, 3> &end_point, const std::vector<double> &element_diameters,
    const std::vector<double> &in_face_diameters, MaxwellLineUncovered *uncovered)
{
  constexpr double parameter_tolerance = 1.0e-10;
  const double floating_point_crack_tolerance = kMaxwellLineCrackUlps *
                                                std::numeric_limits<double>::epsilon() *
                                                std::max(coordinate_scale, line_length);
  MFEM_VERIFY(element_diameters.empty() ||
                  element_diameters.size() == element_intervals.size(),
              "Maxwell line coverage: the element diameters must parallel the intervals!");
  MFEM_VERIFY(in_face_diameters.empty() ||
                  in_face_diameters.size() == in_face_intervals.size(),
              "Maxwell line coverage: the in-face element diameters must parallel the "
              "in-face intervals!");
  // OI-MX-CONTOUR-COVERAGE-NC-REFINEMENT (decision 1072 Q2): the local element diameter at
  // a crack [begin, end] = the MAX over the elements of the intervals BOUNDING it (an
  // interval ending at `begin` or starting at `end`, exact or in-face) of mfem
  // GetElementSize(e, 2); 0 when no diameters were supplied (the former rule).
  auto LocalElementDiameter = [&](double begin, double end)
  {
    double diameter = 0.0;
    auto Scan = [&](const std::vector<std::pair<double, double>> &intervals,
                    const std::vector<double> &diameters)
    {
      for (std::size_t k = 0; k < diameters.size(); k++)
      {
        if (std::abs(intervals[k].second - begin) <= parameter_tolerance ||
            std::abs(intervals[k].first - end) <= parameter_tolerance)
        {
          diameter = std::max(diameter, diameters[k]);
        }
      }
    };
    Scan(element_intervals, element_diameters);
    Scan(in_face_intervals, in_face_diameters);
    return diameter;
  };
  auto CrackTolerance = [&](double begin, double end)
  {
    return std::max(floating_point_crack_tolerance, kMaxwellLineCrackLocalDiameterFraction *
                                                        LocalElementDiameter(begin, end));
  };
  MaxwellLineCoverage coverage;
  auto SnapEnds = [&](std::vector<std::pair<double, double>> &intervals)
  {
    for (auto &[begin, end] : intervals)
    {
      if (begin <= parameter_tolerance)
      {
        begin = 0.0;
      }
      if (end >= 1.0 - parameter_tolerance)
      {
        end = 1.0;
      }
    }
  };
  SnapEnds(element_intervals);
  SnapEnds(in_face_intervals);
  // The breakpoints of `intervals` inside [lower, upper] (with the two ends), sorted and
  // uniqued at the parameter tolerance.
  auto Breakpoints = [&](const std::vector<std::pair<double, double>> &intervals,
                         double lower, double upper)
  {
    std::vector<double> breakpoints = {lower, upper};
    for (const auto &[begin, end] : intervals)
    {
      for (const double bound : {begin, end})
      {
        if (bound > lower && bound < upper)
        {
          breakpoints.push_back(bound);
        }
      }
    }
    std::sort(breakpoints.begin(), breakpoints.end());
    breakpoints.erase(std::unique(breakpoints.begin(), breakpoints.end(),
                                  [](double a, double b)
                                  { return std::abs(a - b) <= parameter_tolerance; }),
                      breakpoints.end());
    return breakpoints;
  };
  auto Covers =
      [&](const std::vector<std::pair<double, double>> &intervals, double begin, double end)
  {
    const double midpoint = 0.5 * (begin + end);
    return std::any_of(intervals.begin(), intervals.end(),
                       [&](const auto &interval)
                       {
                         return midpoint >= interval.first - parameter_tolerance &&
                                midpoint <= interval.second + parameter_tolerance;
                       });
  };
  auto CloseCrack = [&](double gap)
  {
    coverage.closed_crack_count++;
    coverage.max_closed_crack = std::max(coverage.max_closed_crack, gap);
  };
  const auto breakpoints = Breakpoints(element_intervals, 0.0, 1.0);
  bool previous_in_face = false;
  for (std::size_t i = 0; i + 1 < breakpoints.size(); i++)
  {
    const double begin = breakpoints[i];
    const double end = breakpoints[i + 1];
    if (end - begin <= parameter_tolerance)
    {
      continue;
    }
    const double gap = (end - begin) * line_length;
    if (Covers(element_intervals, begin, end))
    {
      coverage.intervals.emplace_back(begin, end);
      previous_in_face = false;
      continue;
    }
    if (gap <= CrackTolerance(begin, end))
    {
      CloseCrack(gap);
      previous_in_face = false;
      continue;
    }
    // A true gap for the exact intersections: a line lying in a face no element covers (a
    // cracked internal boundary or a mesh edge the line follows). The piece is integrated
    // from the in-face intervals, split at their breakpoints so every quadrature interval
    // lies in one element.
    double in_face_length = 0.0;
    const auto face_breakpoints = Breakpoints(in_face_intervals, begin, end);
    for (std::size_t j = 0; j + 1 < face_breakpoints.size(); j++)
    {
      const double face_begin = face_breakpoints[j];
      const double face_end = face_breakpoints[j + 1];
      if (face_end - face_begin <= parameter_tolerance)
      {
        continue;
      }
      const double face_gap = (face_end - face_begin) * line_length;
      const bool covered = Covers(in_face_intervals, face_begin, face_end);
      if (covered)
      {
        coverage.intervals.emplace_back(face_begin, face_end);
        in_face_length += face_gap;
        continue;
      }
      const double crack_tolerance = CrackTolerance(face_begin, face_end);
      if (face_gap <= crack_tolerance)
      {
        CloseCrack(face_gap);
        continue;
      }
      // The message of record (the former abort's text, in MFEM's message stream form:
      // scientific, precision 16), whether reported or thrown.
      std::ostringstream failure;
      failure << std::setprecision(16) << std::scientific
              << "Maxwell response contour line " << line_index
              << " leaves the finite-element mesh over parameter " << face_begin << " to "
              << face_end << " (begin = " << begin_point[0] << ", " << begin_point[1]
              << ", " << begin_point[2] << "; end = " << end_point[0] << ", "
              << end_point[1] << ", " << end_point[2] << ")! The gap is " << face_gap
              << " mesh units, above the floating-point crack tolerance " << crack_tolerance
              << " (max(" << kMaxwellLineCrackUlps << " ULP of the coordinate scale "
              << coordinate_scale << ", " << kMaxwellLineCrackLocalDiameterFraction
              << " x the local element diameter "
              << LocalElementDiameter(face_begin, face_end)
              << ")); no element intersection, exact or in a coplanar face, covers it.";
      if (uncovered)
      {
        // H14a (hardening-2 DESIGN; idfix DESIGN section 7; decision 1074): the caller
        // converts the failure (the patch excluded, MaxwellPatchExcluded); the first
        // uncovered piece of the line is reported with its gap, the rest of the line is
        // not resolved (the patch's lines are dropped from the quadrature).
        uncovered->message = failure.str();
        uncovered->gap = face_gap;
        uncovered->tolerance = crack_tolerance;
        return coverage;
      }
      MFEM_VERIFY(covered, failure.str());
    }
    // Consecutive uncovered pieces (split by an exact sliver) are one stretch.
    coverage.in_face_count += previous_in_face ? 0 : 1;
    coverage.in_face_length += in_face_length;
    previous_in_face = true;
  }
  return coverage;
}

}  // namespace palace
