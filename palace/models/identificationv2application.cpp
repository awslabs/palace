// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2application.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <utility>

namespace palace::identv2
{

namespace
{

// Vertices per cell and coordinates per vertex alike: 3 on a 3D entry's triangles, 2 on a
// section's segments.
std::size_t Width(const StoredEntry &entry)
{
  return static_cast<std::size_t>(entry.wall_dimension) + 1;
}

// The measure of cell c: a triangle's area |(b - a) x (c - a)| / 2, a segment's length.
double CellMeasure(const StoredEntry &entry, std::size_t c)
{
  const std::size_t w = Width(entry);
  const double *a = &entry.X[w * static_cast<std::size_t>(entry.cells[w * c])];
  const double *b = &entry.X[w * static_cast<std::size_t>(entry.cells[w * c + 1])];
  if (w == 2)
  {
    const double dx = b[0] - a[0], dy = b[1] - a[1];
    return std::sqrt(dx * dx + dy * dy);
  }
  const double *p = &entry.X[w * static_cast<std::size_t>(entry.cells[w * c + 2])];
  const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const double v[3] = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
  const double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                       u[0] * v[1] - u[1] * v[0]};
  return 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
}

std::string Number(double x)
{
  char text[32];
  std::snprintf(text, sizeof(text), "%.3e", x);
  return text;
}

// Polylines of G-R6 (x y z per point).
double Distance(const double *p, const double *q)
{
  const double d[3] = {q[0] - p[0], q[1] - p[1], q[2] - p[2]};
  return std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
}

double PolylineLength(std::span<const double> line)
{
  double length = 0.0;
  for (std::size_t k = 3; k < line.size(); k += 3)
  {
    length += Distance(&line[k - 3], &line[k]);
  }
  return length;
}

// The point of the polyline at the given length from its start.
std::vector<double> PointAtLength(std::span<const double> line, double s)
{
  for (std::size_t k = 3; k < line.size(); k += 3)
  {
    const double piece = Distance(&line[k - 3], &line[k]);
    if (s <= piece && piece > 0.0)
    {
      const double f = s / piece;
      return {line[k - 3] + f * (line[k] - line[k - 3]),
              line[k - 2] + f * (line[k + 1] - line[k - 2]),
              line[k - 1] + f * (line[k + 2] - line[k - 1])};
    }
    s -= piece;
  }
  return {line[line.size() - 3], line[line.size() - 2], line[line.size() - 1]};
}

// The nearest point of the polyline to p: its distance and its length from the start
// (the first of equally near points).
struct Nearest
{
  double distance;
  double along;
};
Nearest NearestOnPolyline(std::span<const double> line, const double *p)
{
  double best = Distance(p, line.data());
  double best_s = 0.0, start = 0.0;
  for (std::size_t k = 3; k < line.size(); k += 3)
  {
    const double *a = &line[k - 3], *b = &line[k];
    const double d[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    const double piece = std::sqrt(dd);
    double f = 0.0;
    if (dd > 0.0)
    {
      f = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1] + (p[2] - a[2]) * d[2]) / dd;
      f = std::clamp(f, 0.0, 1.0);
    }
    const double q[3] = {a[0] + f * d[0], a[1] + f * d[1], a[2] + f * d[2]};
    const double distance = Distance(p, q);
    if (distance < best)
    {
      best = distance;
      best_s = start + f * piece;
    }
    start += piece;
  }
  return {best, best_s};
}

}  // namespace

std::vector<double> WallMassProduct(const StoredEntry &entry, std::span<const double> v)
{
  const std::size_t w = Width(entry);
  if (v.size() != entry.X.size() / w)
  {
    throw std::invalid_argument("WallMassProduct: one value per wall vertex is needed");
  }
  const double scale = (w == 3) ? 1.0 / 12.0 : 1.0 / 6.0;
  std::vector<double> product(v.size(), 0.0);
  for (std::size_t c = 0; c < entry.cells.size() / w; c++)
  {
    const int *id = &entry.cells[w * c];
    double sum = 0.0;
    for (std::size_t k = 0; k < w; k++)
    {
      sum += v[id[k]];
    }
    const double weight = CellMeasure(entry, c) * scale;
    for (std::size_t k = 0; k < w; k++)
    {
      product[id[k]] += weight * (v[id[k]] + sum);
    }
  }
  return product;
}

namespace
{

bool AllFinite(std::span<const double> values)
{
  return std::all_of(values.begin(), values.end(),
                     [](double x) { return std::isfinite(x); });
}

// The sizes, the indices, finite values, one lift per group but the reference: empty when
// they hold, else the first that fails.
std::string StructureRefusal(const StoredEntry &entry)
{
  if (entry.wall_dimension != 1 && entry.wall_dimension != 2)
  {
    return "wall dimension " + std::to_string(entry.wall_dimension);
  }
  const std::size_t w = Width(entry), n = entry.X.size() / w, R = entry.row_kind.size();
  if (n == 0 || entry.X.size() % w || entry.cells.empty() || entry.cells.size() % w ||
      entry.group.size() != n || entry.groups < 1 || entry.row_group.size() != R ||
      entry.rows.size() != R * n)
  {
    return "the sizes of the wall, groups or rows do not agree";
  }
  for (const int id : entry.cells)
  {
    if (id < 0 || static_cast<std::size_t>(id) >= n)
    {
      return "a cell names vertex " + std::to_string(id);
    }
  }
  for (const int g : entry.group)
  {
    if (g < -1 || g >= entry.groups)
    {
      return "a vertex names group " + std::to_string(g);
    }
  }
  if (!AllFinite(entry.X) || !AllFinite(entry.rows))
  {
    return "a coordinate or basis value is not finite";
  }
  std::vector<int> lifts(entry.groups, 0);
  for (std::size_t r = 0; r < R; r++)
  {
    const int g = entry.row_group[r];
    if ((entry.row_kind[r] == StoredRowKind::kLift) ? (g < 1 || g >= entry.groups)
                                                    : (g != -1))
    {
      return "row " + std::to_string(r) + " names group " + std::to_string(g);
    }
    lifts[std::max(g, 0)] += (entry.row_kind[r] == StoredRowKind::kLift) ? 1 : 0;
  }
  for (int g = 1; g < entry.groups; g++)
  {
    if (lifts[g] != 1)
    {
      return "group " + std::to_string(g) + " has " + std::to_string(lifts[g]) + " lifts";
    }
  }
  if (!entry.check_combination.empty() && entry.check_combination.size() != R)
  {
    return "the CHECK combination is not over the rows";
  }
  for (const auto &response : entry.responses)
  {
    if (response.Q.size() != R * R || !AllFinite(response.Q) ||
        (response.check_energy &&
         (entry.check_combination.empty() || !std::isfinite(*response.check_energy))))
    {
      return "the response of slot " + std::to_string(response.slot) + " " + response.type +
             " is not a finite matrix over the rows with its CHECK source";
    }
  }
  for (const auto &sub_slot : entry.sub_slots)
  {
    if (sub_slot.polyline.size() < 6 || sub_slot.polyline.size() % 3 ||
        !AllFinite(sub_slot.polyline))
    {
      return "sub-slot " + std::to_string(sub_slot.slot) + " is not a finite polyline";
    }
  }
  return {};
}

// Every mode 0 on every contact vertex; every lift 1 on its group's contacts and 0 on the
// other contacts (SPEC S1.59), exactly.
std::string ContactRefusal(const StoredEntry &entry)
{
  const std::size_t n = entry.group.size();
  for (std::size_t r = 0; r < entry.row_kind.size(); r++)
  {
    const double *row = &entry.rows[r * n];
    for (std::size_t i = 0; i < n; i++)
    {
      const int g = entry.group[i];
      const double want = (g == entry.row_group[r]) ? 1.0 : 0.0;
      if (g >= 0 && row[i] != want)
      {
        return "row " + std::to_string(r) + " is " + Number(row[i]) +
               " on contact vertex " + std::to_string(i) + " (group " + std::to_string(g) +
               ")";
      }
    }
  }
  return {};
}

// The modes M-orthonormal on the wall's own P1 mass: |psi_m^T M psi_l - delta_ml| within
// the bar for every pair.
std::string OrthonormalityRefusal(const StoredEntry &entry,
                                  const std::vector<int> &mode_row)
{
  const std::size_t n = entry.group.size();
  for (std::size_t m = 0; m < mode_row.size(); m++)
  {
    const std::span<const double> psi(&entry.rows[mode_row[m] * n], n);
    const auto product = WallMassProduct(entry, psi);
    for (std::size_t l = 0; l <= m; l++)
    {
      const double *other = &entry.rows[mode_row[l] * n];
      double inner = 0.0;
      for (std::size_t i = 0; i < n; i++)
      {
        inner += other[i] * product[i];
      }
      const double departure = std::abs(inner - ((l == m) ? 1.0 : 0.0));
      if (!(departure <= kStoredModeOrthonormalityBar))
      {
        return "modes " + std::to_string(l) + " and " + std::to_string(m) +
               " depart from M-orthonormal by " + Number(departure);
      }
    }
  }
  return {};
}

// Each Q symmetric within the bar of its largest entry (SYMMETRY), then for each the CHECK
// source's c^T Q c against its stored energy within its bar (CHECK): `check` names the
// first that fails, every response being read for the one before the other (the page's R9).
std::string ResponseRefusal(const StoredEntry &entry, std::string &check)
{
  const std::size_t R = entry.row_kind.size();
  check = "SYMMETRY";
  for (const auto &response : entry.responses)
  {
    const auto &Q = response.Q;
    double largest = 0.0, asymmetry = 0.0;
    for (std::size_t i = 0; i < R; i++)
    {
      for (std::size_t j = 0; j < R; j++)
      {
        largest = std::max(largest, std::abs(Q[i * R + j]));
        asymmetry = std::max(asymmetry, std::abs(Q[i * R + j] - Q[j * R + i]));
      }
    }
    const std::string name =
        "the response of slot " + std::to_string(response.slot) + " " + response.type;
    if (asymmetry > kStoredResponseSymmetryBar * largest)
    {
      return name + " is not symmetric (" + Number(asymmetry) + " of " + Number(largest) +
             ")";
    }
  }
  check = "CHECK";
  for (const auto &response : entry.responses)
  {
    const auto &Q = response.Q;
    const std::string name =
        "the response of slot " + std::to_string(response.slot) + " " + response.type;
    if (response.check_energy)
    {
      const double stored = *response.check_energy;
      const double energy = ResponseEnergy(Q, entry.check_combination);
      if (!(std::abs(energy - stored) <= kStoredCheckEnergyBar * std::abs(stored)))
      {
        return name + ": the CHECK source reads " + Number(energy) + " against " +
               Number(stored);
      }
    }
  }
  return {};
}

}  // namespace

PreparedEntry PrepareStoredEntry(const StoredEntry &entry)
{
  PreparedEntry prepared;
  prepared.refusal = StructureRefusal(entry);
  prepared.check = "STRUCTURE";
  if (prepared.refusal.empty())
  {
    prepared.lift_row.assign(entry.groups, -1);
    for (std::size_t r = 0; r < entry.row_kind.size(); r++)
    {
      if (entry.row_kind[r] == StoredRowKind::kMode)
      {
        prepared.mode_row.push_back(static_cast<int>(r));
      }
      else
      {
        prepared.lift_row[entry.row_group[r]] = static_cast<int>(r);
      }
    }
    prepared.refusal = ContactRefusal(entry);
    prepared.check = "BASIS";
  }
  if (prepared.refusal.empty())
  {
    prepared.refusal = OrthonormalityRefusal(entry, prepared.mode_row);
    prepared.check = "ORTHONORMAL";
  }
  if (prepared.refusal.empty())
  {
    prepared.refusal = ResponseRefusal(entry, prepared.check);
  }
  if (!prepared.refusal.empty())
  {
    return PreparedEntry{
        false, std::move(prepared.refusal), std::move(prepared.check), {}, {}, {}, {}};
  }
  prepared.check.clear();
  // The mass products of the gauge (design note 4.1, the vertex form, ruling P7-R23): M 1
  // and, per group but the reference, M l_k, one value per vertex.
  const std::size_t n = entry.group.size();
  prepared.mass_reference = WallMassProduct(entry, std::vector<double>(n, 1.0));
  prepared.mass_lift.assign(n * static_cast<std::size_t>(entry.groups - 1), 0.0);
  for (int g = 1; g < entry.groups; g++)
  {
    const auto product = WallMassProduct(
        entry, std::span<const double>(&entry.rows[prepared.lift_row[g] * n], n));
    std::copy(product.begin(), product.end(), prepared.mass_lift.begin() + n * (g - 1));
  }
  prepared.accepted = true;
  return prepared;
}

std::vector<double> ProjectWallLoad(const StoredEntry &entry, const PreparedEntry &prepared,
                                    std::span<const double> b,
                                    std::span<const double> group_potentials)
{
  const std::size_t n = entry.group.size(), K = prepared.mode_row.size();
  if (!prepared.accepted || b.size() != n ||
      group_potentials.size() != static_cast<std::size_t>(entry.groups))
  {
    throw std::invalid_argument("ProjectWallLoad: a refused entry, or not one load per "
                                "vertex and one potential per "
                                "group");
  }
  std::vector<double> a(entry.row_kind.size(), 0.0);
  const double reference = group_potentials[0];
  for (int g = 1; g < entry.groups; g++)
  {
    a[prepared.lift_row[g]] = group_potentials[g] - reference;
  }
  // The reference and lift parts subtracted at each free vertex, then Z^T over them.
  std::vector<double> r(n, 0.0);
  for (std::size_t i = 0; i < n; i++)
  {
    if (entry.group[i] < 0)
    {
      double x = b[i] - reference * prepared.mass_reference[i];
      for (int g = 1; g < entry.groups; g++)
      {
        x -= a[prepared.lift_row[g]] * prepared.mass_lift[n * (g - 1) + i];
      }
      r[i] = x;
    }
  }
  for (std::size_t m = 0; m < K; m++)
  {
    const double *psi = &entry.rows[prepared.mode_row[m] * n];
    double beta = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      if (entry.group[i] < 0)
      {
        beta += psi[i] * r[i];
      }
    }
    a[prepared.mode_row[m]] = beta;
  }
  return a;
}

double ResponseEnergy(std::span<const double> Q, std::span<const double> a)
{
  const std::size_t R = a.size();
  if (Q.size() != R * R)
  {
    throw std::invalid_argument("ResponseEnergy: Q is not over the amplitudes' rows");
  }
  double energy = 0.0;
  for (std::size_t i = 0; i < R; i++)
  {
    double row = 0.0;
    for (std::size_t j = 0; j < R; j++)
    {
      row += Q[i * R + j] * a[j];
    }
    energy += a[i] * row;
  }
  return energy;
}

std::vector<TypeEnergy> OwnedSlotEnergies(const StoredEntry &entry,
                                          std::span<const double> a,
                                          std::span<const int> owned_slots)
{
  std::vector<TypeEnergy> energies;
  for (const auto &response : entry.responses)
  {
    auto it = std::find_if(energies.begin(), energies.end(),
                           [&](const TypeEnergy &e) { return e.type == response.type; });
    if (it == energies.end())
    {
      energies.push_back({response.type, 0.0});
      it = energies.end() - 1;
    }
    if (std::find(owned_slots.begin(), owned_slots.end(), response.slot) !=
        owned_slots.end())
    {
      it->energy += ResponseEnergy(response.Q, a);
    }
  }
  return energies;
}

SubSlotAssignment AssignSubSlots(const StoredEntry &entry,
                                 std::span<const double> member_stretch, double t)
{
  if (member_stretch.size() < 6 || member_stretch.size() % 3 || !(t > 0.0))
  {
    throw std::invalid_argument(
        "AssignSubSlots: a stretch of two or more points and t > 0");
  }
  SubSlotAssignment assignment;
  // Each assigned sub-slot's position along the stretch (its midpoint's), the span it
  // covers there (the positions of its two ends' nearest points) and its sense against the
  // stretch.
  struct Piece
  {
    double middle, from, to;
    bool reversed;
    const StoredSubSlot *sub_slot;
  };
  std::vector<Piece> pieces;
  for (const auto &sub_slot : entry.sub_slots)
  {
    const std::span<const double> line(sub_slot.polyline);
    const auto middle = PointAtLength(line, 0.5 * PolylineLength(line));
    const auto nearest = NearestOnPolyline(member_stretch, middle.data());
    if (nearest.distance <= t)
    {
      const double first = NearestOnPolyline(member_stretch, &line[0]).along;
      const double last = NearestOnPolyline(member_stretch, &line[line.size() - 3]).along;
      pieces.push_back({nearest.along, std::min(first, last), std::max(first, last),
                        first > last, &sub_slot});
    }
  }
  const double length = PolylineLength(member_stretch);
  if (pieces.empty())
  {
    assignment.uncovered = length;
    assignment.to_fallback = true;
    return assignment;
  }
  // UNCOVERED: the stretch less the union of the spans (merged in their order along it).
  std::vector<std::pair<double, double>> spans;
  for (const auto &piece : pieces)
  {
    spans.emplace_back(piece.from, piece.to);
  }
  std::sort(spans.begin(), spans.end());
  double covered = 0.0, from = spans[0].first, to = spans[0].second;
  for (std::size_t k = 1; k < spans.size(); k++)
  {
    if (spans[k].first > to)
    {
      covered += to - from;
      assignment.covered.push_back({from, to});
      from = spans[k].first;
    }
    to = std::max(to, spans[k].second);
  }
  assignment.covered.push_back({from, to});
  assignment.uncovered = std::max(0.0, length - (covered + (to - from)));
  // The chain: the pieces in their order along the stretch, each run in its sense; EXCESS =
  // the chain's length before the stretch's first point and after its last.
  std::sort(pieces.begin(), pieces.end(), [](const Piece &p, const Piece &q)
            { return (p.middle != q.middle) ? p.middle < q.middle : p.from < q.from; });
  std::vector<double> chain;
  for (const auto &piece : pieces)
  {
    assignment.slots.push_back(piece.sub_slot->slot);
    assignment.spans.push_back({piece.from, piece.to});
    const auto &line = piece.sub_slot->polyline;
    for (std::size_t k = 0, points = line.size() / 3; k < points; k++)
    {
      const double *p = &line[3 * (piece.reversed ? points - 1 - k : k)];
      chain.insert(chain.end(), p, p + 3);
    }
  }
  const std::span<const double> united(chain);
  assignment.excess[0] = NearestOnPolyline(united, &member_stretch[0]).along;
  assignment.excess[1] = std::max(
      0.0, PolylineLength(united) -
               NearestOnPolyline(united, &member_stretch[member_stretch.size() - 3]).along);
  assignment.to_fallback = assignment.uncovered > kSubSlotEndBound * t ||
                           assignment.excess[0] > kSubSlotEndBound * t ||
                           assignment.excess[1] > kSubSlotEndBound * t;
  return assignment;
}

namespace
{

// p's place on a stretch (CoveredOnStretch's and SpanOnStretch's one rule): its nearest
// polyline (the first of equal distance; none: stretch.size()) and its arclength there.
std::pair<std::size_t, double>
PlaceOnStretch(const std::vector<std::vector<double>> &stretch, const double *p)
{
  std::size_t line = stretch.size();
  Nearest best{std::numeric_limits<double>::infinity(), 0.0};
  for (std::size_t k = 0; k < stretch.size(); k++)
  {
    if (stretch[k].size() < 3)
    {
      continue;
    }
    const auto n = NearestOnPolyline(stretch[k], p);
    if (n.distance < best.distance)
    {
      best = n, line = k;
    }
  }
  return {line, best.along};
}

}  // namespace

bool CoveredOnStretch(const std::vector<std::vector<double>> &stretch,
                      const std::vector<std::vector<std::array<double, 2>>> &covered,
                      const double *p)
{
  if (stretch.size() != covered.size())
  {
    throw std::invalid_argument("CoveredOnStretch: one covered list a polyline");
  }
  const auto [line, along] = PlaceOnStretch(stretch, p);
  for (std::size_t k = 0; line < covered.size() && k < covered[line].size(); k++)
  {
    if (covered[line][k][0] <= along && along <= covered[line][k][1])
    {
      return true;
    }
  }
  return false;
}

std::array<std::int64_t, 2>
SpanOnStretch(const std::vector<std::vector<double>> &stretch,
              const std::vector<std::vector<std::array<double, 2>>> &spans, const double *p)
{
  if (stretch.size() != spans.size())
  {
    throw std::invalid_argument("SpanOnStretch: one list of spans a polyline");
  }
  const auto [line, along] = PlaceOnStretch(stretch, p);
  for (std::size_t k = 0; line < spans.size() && k < spans[line].size(); k++)
  {
    if (spans[line][k][0] <= along && along <= spans[line][k][1])
    {
      return {static_cast<std::int64_t>(line), static_cast<std::int64_t>(k)};
    }
  }
  return {static_cast<std::int64_t>(line), -1};
}

}  // namespace palace::identv2
