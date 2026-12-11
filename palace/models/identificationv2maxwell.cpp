// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2maxwell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace palace::identv2
{

namespace
{

// The local edges of a triangle, in the stored winding: v0 v1, v1 v2, v2 v0.
constexpr int kLocalEdge[3][2] = {{0, 1}, {1, 2}, {2, 0}};

// The edges (a < b, lexicographic), each edge's owner (the lowest triangle id holding it),
// and per triangle its three edges and their signs (+1 where v_k -> v_k+1 runs a -> b).
void BuildEdges(const StoredEntry &entry, MaxwellWall &wall)
{
  const std::size_t nt = entry.cells.size() / 3;
  std::vector<std::tuple<int, int, std::size_t>> key;
  key.reserve(3 * nt);
  for (std::size_t j = 0; j < 3 * nt; j++)
  {
    const int u = entry.cells[3 * (j / 3) + kLocalEdge[j % 3][0]];
    const int v = entry.cells[3 * (j / 3) + kLocalEdge[j % 3][1]];
    key.emplace_back(std::min(u, v), std::max(u, v), j);
    wall.triangle_signs.push_back(u < v ? 1.0 : -1.0);
  }
  std::sort(key.begin(), key.end());
  wall.triangle_edges.assign(3 * nt, -1);
  for (std::size_t i = 0; i < key.size(); i++)
  {
    const auto [a, b, j] = key[i];
    if (i == 0 || a != std::get<0>(key[i - 1]) || b != std::get<1>(key[i - 1]))
    {
      wall.edges.insert(wall.edges.end(), {a, b});
      wall.edge_owner.push_back(static_cast<int>(j / 3));
    }
    wall.triangle_edges[j] = static_cast<int>(wall.edge_owner.size()) - 1;
  }
}

// The local Whitney edge mass of a triangle (the offline wallrec.Wall._whitney's closed
// form): M_km = the integral of w_k . w_m, w_ab = l_a grad l_b - l_b grad l_a, from int l_a
// l_c = |T| (1 + delta_ac) / 12 and THE BARYCENTRIC GRADIENTS BY CROSS PRODUCTS (ruling
// P7M-R16): grad l_i = n x (p_i+2 - p_i+1) / |n|^2, n = (p1 - p0) x (p2 - p0), |T| = |n| /
// 2 (the metric's form G = J^T J loses eps / sin^2 of the smallest angle). False if |T| =
// 0.
bool TriangleWhitney(const double *p0, const double *p1, const double *p2, double M[9])
{
  const double *p[3] = {p0, p1, p2};
  const double u[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
  const double v[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
  const double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                       u[0] * v[1] - u[1] * v[0]};
  const double det = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
  if (!(det > 0.0) || !std::isfinite(det))
  {
    return false;
  }
  double grad[3][3];
  for (int i = 0; i < 3; i++)
  {
    double edge[3];
    for (int x = 0; x < 3; x++)
    {
      edge[x] = (p[(i + 2) % 3][x] - p[(i + 1) % 3][x]) / det;
    }
    grad[i][0] = n[1] * edge[2] - n[2] * edge[1];
    grad[i][1] = n[2] * edge[0] - n[0] * edge[2];
    grad[i][2] = n[0] * edge[1] - n[1] * edge[0];
  }
  double gg[3][3], Ml[3][3];
  const double area = 0.5 * std::sqrt(det);
  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      gg[i][j] =
          grad[i][0] * grad[j][0] + grad[i][1] * grad[j][1] + grad[i][2] * grad[j][2];
      Ml[i][j] = area * (i == j ? 2.0 : 1.0) / 12.0;
    }
  }
  for (int k = 0; k < 3; k++)
  {
    const int a = kLocalEdge[k][0], b = kLocalEdge[k][1];
    for (int m = 0; m < 3; m++)
    {
      const int c = kLocalEdge[m][0], d = kLocalEdge[m][1];
      M[3 * k + m] = Ml[a][c] * gg[b][d] - Ml[a][d] * gg[b][c] - Ml[b][c] * gg[a][d] +
                     Ml[b][d] * gg[a][c];
    }
  }
  return true;
}

// The components of the wall's vertex graph, numbered by their lowest vertex id (a breadth
// first sweep from it); adjacency = per vertex its neighbours, ascending.
void BuildComponents(std::size_t n, const std::vector<std::vector<int>> &adjacency,
                     std::vector<int> &component)
{
  component.assign(n, -1);
  int count = 0;
  for (std::size_t s = 0; s < n; s++)
  {
    if (component[s] >= 0)
    {
      continue;
    }
    std::deque<int> queue{static_cast<int>(s)};
    component[s] = count;
    while (!queue.empty())
    {
      const int v = queue.front();
      queue.pop_front();
      for (const int w : adjacency[v])
      {
        if (component[w] < 0)
        {
          component[w] = count;
          queue.push_back(w);
        }
      }
    }
    count++;
  }
}

// The level structure of the reduced graph (the vertices with keep) from s, breadth first
// with neighbours ascending: level L = sweep[level_start[L] .. level_start[L + 1]).
void Levels(int s, const std::vector<std::vector<int>> &adjacency,
            const std::vector<char> &keep, std::vector<int> &mark, int stamp,
            std::vector<int> &sweep, std::vector<std::size_t> &level_start)
{
  sweep.assign(1, s);
  level_start.assign(1, 0);
  mark[s] = stamp;
  for (std::size_t begin = 0; begin < sweep.size();)
  {
    const std::size_t end = sweep.size();
    level_start.push_back(end);
    for (std::size_t i = begin; i < end; i++)
    {
      for (const int w : adjacency[sweep[i]])
      {
        if (keep[w] && mark[w] != stamp)
        {
          mark[w] = stamp;
          sweep.push_back(w);
        }
      }
    }
    begin = end;
  }
}

// THE ORDER OF THE FACTOR (C-M3): per piece of the reduced graph (in the order of its
// lowest vertex id) a pseudo-peripheral start by George and Liu's rule (from the lowest
// vertex id; in the last level the least degree, ties by vertex id), the Cuthill-McKee
// sweep from it (each vertex's new neighbours by degree, ties by vertex id), reversed.
std::vector<int> ReverseCuthillMcKee(const std::vector<std::vector<int>> &adjacency,
                                     const std::vector<char> &keep)
{
  const std::size_t n = adjacency.size();
  std::vector<int> degree(n, 0), mark(n, -1), order, sweep;
  std::vector<std::size_t> level_start;
  for (std::size_t v = 0; v < n; v++)
  {
    for (const int w : adjacency[v])
    {
      degree[v] += keep[w] ? 1 : 0;
    }
  }
  std::vector<char> placed(n, 0);
  int stamp = 0;
  for (std::size_t s = 0; s < n; s++)
  {
    if (!keep[s] || placed[s])
    {
      continue;
    }
    int r = static_cast<int>(s);
    Levels(r, adjacency, keep, mark, stamp++, sweep, level_start);
    while (true)
    {
      const std::size_t depth = level_start.size();
      int x = -1;
      for (std::size_t i = level_start[depth - 2]; i < sweep.size(); i++)
      {
        const int w = sweep[i];
        x = (x < 0 || degree[w] < degree[x] || (degree[w] == degree[x] && w < x)) ? w : x;
      }
      std::vector<int> trial;
      std::vector<std::size_t> trial_start;
      Levels(x, adjacency, keep, mark, stamp++, trial, trial_start);
      if (trial_start.size() <= depth)
      {
        break;
      }
      r = x;
      sweep.swap(trial);
      level_start.swap(trial_start);
    }
    const std::size_t begin = order.size();
    order.push_back(r);
    placed[r] = 1;
    for (std::size_t i = begin; i < order.size(); i++)
    {
      std::vector<int> next;
      for (const int w : adjacency[order[i]])
      {
        if (keep[w] && !placed[w])
        {
          placed[w] = 1;
          next.push_back(w);
        }
      }
      std::sort(next.begin(), next.end(), [&degree](int p, int q)
                { return std::tie(degree[p], p) < std::tie(degree[q], q); });
      for (const int w : next)
      {
        order.push_back(w);
      }
    }
    std::reverse(order.begin() + static_cast<std::ptrdiff_t>(begin), order.end());
  }
  return order;
}

// The envelope of K in the factor's order: row i from its lowest neighbour's position on.
void FactorEnvelope(const std::vector<std::vector<int>> &adjacency,
                    const std::vector<char> &keep, WallFactor &factor)
{
  factor.order = ReverseCuthillMcKee(adjacency, keep);
  factor.position.assign(adjacency.size(), -1);
  for (std::size_t i = 0; i < factor.order.size(); i++)
  {
    factor.position[factor.order[i]] = static_cast<int>(i);
  }
  factor.first.assign(factor.order.size(), 0);
  factor.row_start.assign(1, 0);
  for (std::size_t i = 0; i < factor.order.size(); i++)
  {
    int first = static_cast<int>(i);
    for (const int w : adjacency[factor.order[i]])
    {
      first = (keep[w] && factor.position[w] < first) ? factor.position[w] : first;
    }
    factor.first[i] = first;
    factor.row_start.push_back(factor.row_start.back() +
                               (i - static_cast<std::size_t>(first) + 1));
  }
  factor.values.assign(factor.row_start.back(), 0.0);
}

// K's lower envelope from the triangles in the stored order: K_T = D_T^T M_T D_T, D_T's row
// k -1 at v_k and +1 at v_k+1 times the edge's sign (the signs of M_T cancel).
void AssembleStiffness(const StoredEntry &entry, const MaxwellWall &wall,
                       WallFactor &factor)
{
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    double D[3][3] = {}, K[3][3] = {};
    for (int k = 0; k < 3; k++)
    {
      D[k][kLocalEdge[k][0]] = -wall.triangle_signs[3 * t + k];
      D[k][kLocalEdge[k][1]] = wall.triangle_signs[3 * t + k];
    }
    for (int i = 0; i < 3; i++)
    {
      for (int j = 0; j < 3; j++)
      {
        for (int k = 0; k < 3; k++)
        {
          for (int m = 0; m < 3; m++)
          {
            K[i][j] += D[k][i] * wall.whitney[9 * t + 3 * k + m] * D[m][j];
          }
        }
      }
    }
    for (int i = 0; i < 3; i++)
    {
      const int p = factor.position[entry.cells[3 * t + i]];
      for (int j = 0; j < 3; j++)
      {
        const int q = factor.position[entry.cells[3 * t + j]];
        if (p >= 0 && q >= 0 && q <= p)
        {
          factor.values[factor.row_start[p] +
                        static_cast<std::size_t>(q - factor.first[p])] += K[i][j];
        }
      }
    }
  }
}

// THE ENVELOPE CHOLESKY (row by row: L_ij = (K_ij - sum_k L_ik L_jk) / L_jj over the common
// envelope, k ascending). Empty when K is positive definite, else the vertex that fails.
std::string FactorStiffness(WallFactor &factor)
{
  auto L = [&factor](std::size_t i, std::size_t j) -> double &
  {
    return factor
        .values[factor.row_start[i] + j - static_cast<std::size_t>(factor.first[i])];
  };
  for (std::size_t i = 0; i < factor.order.size(); i++)
  {
    const std::size_t fi = static_cast<std::size_t>(factor.first[i]);
    for (std::size_t j = fi; j < i; j++)
    {
      double s = L(i, j);
      for (std::size_t k = std::max(fi, static_cast<std::size_t>(factor.first[j])); k < j;
           k++)
      {
        s -= L(i, k) * L(j, k);
      }
      L(i, j) = s / L(j, j);
    }
    double d = L(i, i);
    for (std::size_t k = fi; k < i; k++)
    {
      d -= L(i, k) * L(i, k);
    }
    if (!(d > 0.0) || !std::isfinite(d))
    {
      return "the wall stiffness is not positive definite at vertex " +
             std::to_string(factor.order[i]);
    }
    L(i, i) = std::sqrt(d);
  }
  return {};
}

// The sizes and indices of a 3D wall, its sheet flag against the groups, finite coordinates
// and one or two finite sheet planes: empty when they hold, else the first that fails.
std::string WallRefusal(const StoredEntry &entry, std::span<const std::uint8_t> sheet,
                        std::span<const double> planes)
{
  const std::size_t n = entry.X.size() / 3;
  if (entry.wall_dimension != 2 || n == 0 || entry.X.size() % 3 || entry.cells.empty() ||
      entry.cells.size() % 3 || entry.group.size() != n || sheet.size() != n ||
      planes.empty() || planes.size() > 2 || entry.groups < 1)
  {
    return "the sizes of the wall, its groups, sheet flag or planes do not agree";
  }
  for (const int id : entry.cells)
  {
    if (id < 0 || static_cast<std::size_t>(id) >= n)
    {
      return "a triangle names vertex " + std::to_string(id);
    }
  }
  for (std::size_t v = 0; v < n; v++)
  {
    const int g = entry.group[v];
    if (g < -1 || g >= entry.groups || sheet[v] > kWallVertexFarFace ||
        (sheet[v] == kWallVertexFree) != (g < 0))
    {
      return "vertex " + std::to_string(v) + " has group " + std::to_string(g) +
             " and sheet flag " + std::to_string(sheet[v]);
    }
  }
  const auto finite = [](double x) { return std::isfinite(x); };
  if (!std::all_of(entry.X.begin(), entry.X.end(), finite) ||
      !std::all_of(planes.begin(), planes.end(), finite))
  {
    return "a coordinate or sheet plane is not finite";
  }
  return {};
}

// The wall as a surface (ruling P7M-R19: refusals no check of the reader or of the
// electrostatic load makes, each an exact condition): DUPLICATE-TRIANGLE, two triangles on
// the same three vertices; NON-MANIFOLD-EDGE, an edge held by three triangles or more;
// ORPHAN-VERTEX, a vertex in no triangle. Empty when none, else the first.
std::string SurfaceRefusal(const StoredEntry &entry)
{
  const std::size_t n = entry.group.size(), nt = entry.cells.size() / 3;
  std::vector<std::array<int, 3>> triples(nt);
  std::vector<std::pair<int, int>> edges;
  std::vector<char> held(n, 0);
  for (std::size_t t = 0; t < nt; t++)
  {
    const int *T = &entry.cells[3 * t];
    triples[t] = {T[0], T[1], T[2]};
    std::sort(triples[t].begin(), triples[t].end());
    for (int k = 0; k < 3; k++)
    {
      held[T[k]] = 1;
      edges.emplace_back(std::min(T[k], T[(k + 1) % 3]), std::max(T[k], T[(k + 1) % 3]));
    }
  }
  std::sort(triples.begin(), triples.end());
  std::sort(edges.begin(), edges.end());
  for (std::size_t t = 1; t < nt; t++)
  {
    if (triples[t] == triples[t - 1])
    {
      return "DUPLICATE-TRIANGLE: two triangles on vertices " +
             std::to_string(triples[t][0]) + ", " + std::to_string(triples[t][1]) + ", " +
             std::to_string(triples[t][2]);
    }
  }
  for (std::size_t i = 2; i < edges.size(); i++)
  {
    if (edges[i] == edges[i - 2])
    {
      return "NON-MANIFOLD-EDGE: edge " + std::to_string(edges[i].first) + " - " +
             std::to_string(edges[i].second) + " is held by three triangles or more";
    }
  }
  const auto orphan = std::find(held.begin(), held.end(), 0);
  return (orphan == held.end())
             ? std::string()
             : "ORPHAN-VERTEX: vertex " + std::to_string(orphan - held.begin()) +
                   " is in no triangle";
}

// The roots, every group's SHEET contacts and the anchored set (design note 2.5, 2.6;
// rulings P7M-R5, R14, R15, R21: MaxwellAnchor's sentence, one step, order-free): on_sheet
// / on_far per (component, group); per component the group fixing its offset (0 on a
// component of group 0, else its lowest anchoring group); the gauge component. Empty when
// every component holds a SHEET contact and is anchored, else the first failure.
std::string BuildAnchors(const StoredEntry &entry, std::span<const std::uint8_t> sheet,
                         MaxwellWall &wall, std::vector<char> &on_sheet,
                         std::vector<char> &on_far)
{
  const int C = 1 + *std::max_element(wall.component.begin(), wall.component.end());
  const int G = entry.groups;
  on_sheet.assign(static_cast<std::size_t>(C * G), 0);
  on_far.assign(static_cast<std::size_t>(C * G), 0);
  wall.root.assign(C, -1);
  wall.sheet_contacts.assign(G, {});
  for (std::size_t v = 0; v < entry.group.size(); v++)
  {
    const int c = wall.component[v], g = entry.group[v];
    if (sheet[v] == kWallVertexSheet)
    {
      on_sheet[c * G + g] = 1;
      wall.sheet_contacts[g].push_back(static_cast<int>(v));
      const int r = wall.root[c];
      wall.root[c] = (r < 0 || (g == 0 && entry.group[r] != 0)) ? static_cast<int>(v) : r;
    }
    if (sheet[v] == kWallVertexFarFace)
    {
      on_far[c * G + g] = 1;
    }
  }
  std::vector<char> anchoring(G, 0);
  for (int c = 0; c < C; c++)
  {
    if (wall.root[c] < 0)
    {
      return "NO-SHEET-CONTACT: wall component " + std::to_string(c) +
             " holds no SHEET contact";
    }
    for (int g = 0; g < G && on_sheet[c * G]; g++)
    {
      anchoring[g] = anchoring[g] || on_sheet[c * G + g] ||
                     (wall.anchor == MaxwellAnchor::kSheetOrFarFace && on_far[c * G + g]);
    }
  }
  wall.offset_group.assign(C, -1);
  for (int c = 0; c < C; c++)
  {
    for (int g = G - 1; g >= 0; g--)
    {
      wall.offset_group[c] =
          (anchoring[g] && on_sheet[c * G + g]) ? g : wall.offset_group[c];
    }
    if (wall.offset_group[c] < 0)
    {
      return "NO-SHARED-GROUP: wall component " + std::to_string(c) +
             " is not anchored (no SHEET contact of a group anchored by a component of "
             "group 0)";
    }
  }
  wall.gauge_component = wall.component[wall.sheet_contacts[0].front()];
  return {};
}

// R2.3's segments: per (component, group) with FAR-FACE but no SHEET contacts, its
// FAR-FACE vertices, each with its foot on the nearer sheet plane.
void BuildSegments(const StoredEntry &entry, std::span<const std::uint8_t> sheet,
                   std::span<const double> planes, MaxwellWall &wall,
                   const std::vector<char> &on_sheet)
{
  const int G = entry.groups;
  for (std::size_t v = 0; v < entry.group.size(); v++)
  {
    const int c = wall.component[v], g = entry.group[v];
    if (sheet[v] == kWallVertexFarFace && !on_sheet[c * G + g])
    {
      const double z = entry.X[3 * v + 2];
      const double foot =
          (planes.size() > 1 && std::abs(z - planes[1]) < std::abs(z - planes[0]))
              ? planes[1]
              : planes[0];
      wall.segment_vertex.push_back(static_cast<int>(v));
      wall.segment_foot.insert(wall.segment_foot.end(),
                               {entry.X[3 * v], entry.X[3 * v + 1], foot});
    }
  }
}

// M1 x, one value per edge, the triangles in the stored order.
std::vector<double> EdgeMassProduct(const MaxwellWall &wall, std::span<const double> x)
{
  std::vector<double> y(wall.edge_owner.size(), 0.0);
  for (std::size_t t = 0; t < wall.whitney.size() / 9; t++)
  {
    const int *te = &wall.triangle_edges[3 * t];
    for (int k = 0; k < 3; k++)
    {
      double s = 0.0;
      for (int m = 0; m < 3; m++)
      {
        s += wall.whitney[9 * t + 3 * k + m] * x[te[m]];
      }
      y[te[k]] += s;
    }
  }
  return y;
}

// x^T M1 y.
double EdgeMassForm(const MaxwellWall &wall, std::span<const double> x,
                    std::span<const double> y)
{
  const auto My = EdgeMassProduct(wall, y);
  double s = 0.0;
  for (std::size_t i = 0; i < My.size(); i++)
  {
    s += x[i] * My[i];
  }
  return s;
}

// THE OFFSETS AND THE CONDUCTOR POTENTIALS, one part (design note 2.6; rulings P7M-R14,
// R15, R21; MaxwellFieldRead's sentence): the components of group 0 aligned on group 0 to
// the gauge component; V from their SHEET contacts (kSheetOrFarFace: else their R2.3 feet);
// every other component offset by its lowest anchoring group; a group still open from the
// SHEET contacts on those components, else from R2.3's feet anywhere. Pooled means.
void ConductorPotentials(const StoredEntry &entry, const MaxwellWall &wall,
                         std::vector<double> &phi, std::span<const double> s,
                         std::vector<double> &V)
{
  const int G = entry.groups, C = static_cast<int>(wall.root.size());
  const auto ground = [&](int c) { return wall.offset_group[c] == 0; };
  // The pooled mean of phi over group g's SHEET contacts (feet: of phi - s over its R2.3
  // feet) on the components c where take(c) holds, and their count.
  const auto mean = [&](int g, bool feet, auto take) -> std::pair<double, int>
  {
    double sum = 0.0;
    int count = 0;
    const auto &list = feet ? wall.segment_vertex : wall.sheet_contacts[g];
    for (std::size_t j = 0; j < list.size(); j++)
    {
      const int v = list[j];
      if (entry.group[v] == g && take(wall.component[v]))
      {
        sum += feet ? phi[v] - s[j] : phi[v];
        count++;
      }
    }
    return {count ? sum / count : 0.0, count};
  };
  const auto shift = [&](int c, double by)
  {
    for (std::size_t v = 0; v < phi.size(); v++)
    {
      phi[v] += (wall.component[v] == c) ? by : 0.0;
    }
  };
  const int c0 = wall.gauge_component;
  const double V_ref = mean(0, false, [&](int c) { return c == c0; }).first;
  for (int c = 0; c < C; c++)
  {
    if (ground(c) && c != c0)
    {
      shift(c, V_ref - mean(0, false, [&](int d) { return d == c; }).first);
    }
  }
  V.assign(G, 0.0);
  std::vector<char> known(G, 0);
  const auto settle = [&](bool feet, auto take)
  {
    for (int g = 0; g < G; g++)
    {
      const auto [value, count] =
          known[g] ? std::pair<double, int>{0.0, 0} : mean(g, feet, take);
      V[g] = count ? value : V[g];
      known[g] = (known[g] || count) ? 1 : 0;
    }
  };
  settle(false, ground);
  if (wall.anchor == MaxwellAnchor::kSheetOrFarFace)
  {
    settle(true, ground);
  }
  for (int c = 0; c < C; c++)
  {
    const int g = wall.offset_group[c];
    if (!ground(c))
    {
      shift(c, V[g] - mean(g, false, [&](int d) { return d == c; }).first);
    }
  }
  settle(false, [&](int c) { return !ground(c); });
  settle(true, [](int) { return true; });
}

// r, its parts, the closure per part, the Gram and the Im share (design note 2.9; P7M-R4).
void ResidualRecords(const StoredEntry &entry, const MaxwellWall &wall,
                     const std::span<const double> e[2], MaxwellFieldRead &read)
{
  const std::size_t ne = wall.edge_owner.size();
  std::vector<double> res[2], em[2];
  for (int p = 0; p < 2; p++)
  {
    res[p].assign(ne, 0.0);
    em[p].assign(ne, 0.0);
    for (std::size_t i = 0; i < ne; i++)
    {
      const int a = wall.edges[2 * i], b = wall.edges[2 * i + 1];
      if (entry.group[a] < 0 && entry.group[b] < 0)
      {
        res[p][i] = read.phi[p][b] - read.phi[p][a] + e[p][i];
        em[p][i] = e[p][i];
      }
    }
  }
  const double rr[2] = {EdgeMassForm(wall, res[0], res[0]),
                        EdgeMassForm(wall, res[1], res[1])};
  read.gram[0] = EdgeMassForm(wall, em[0], em[0]);
  read.gram[1] = EdgeMassForm(wall, em[0], em[1]);
  read.gram[2] = EdgeMassForm(wall, em[1], em[1]);
  const double ee[2] = {read.gram[0], read.gram[2]};
  for (int p = 0; p < 2; p++)
  {
    read.r_part[p] = (ee[p] > 0.0) ? std::sqrt(std::abs(rr[p]) / ee[p]) : 0.0;
  }
  const double total = ee[0] + ee[1];
  read.r = (total > 0.0) ? std::sqrt((std::abs(rr[0]) + std::abs(rr[1])) / total) : 0.0;
  // The 2 x 2 Gram's eigenvalues: lambda_max = tr / 2 + hypot((a - c) / 2, b), lambda_min =
  // det / lambda_max (no cancellation on a field of one phase).
  const double a = read.gram[0], b = read.gram[1], c = read.gram[2];
  const double lambda_max = 0.5 * (a + c) + std::hypot(0.5 * (a - c), b);
  read.imaginary_share =
      (lambda_max > 0.0) ? std::max(a * c - b * b, 0.0) / lambda_max / (a + c) : 0.0;
  for (int p = 0; p < 2; p++)
  {
    double cc = 0.0, ss = 0.0;
    for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
    {
      const int *T = &entry.cells[3 * t];
      if (entry.group[T[0]] >= 0 || entry.group[T[1]] >= 0 || entry.group[T[2]] >= 0)
      {
        continue;
      }
      double circulation = 0.0, size = 0.0;
      for (int k = 0; k < 3; k++)
      {
        const double x = e[p][wall.triangle_edges[3 * t + k]];
        circulation += wall.triangle_signs[3 * t + k] * x;
        size += std::abs(x);
      }
      cc += circulation * circulation;
      ss += size * size;
    }
    read.closure[p] = (ss > 0.0) ? std::sqrt(cc) / std::sqrt(ss) : 0.0;
  }
}

// The spread of record per group, the consistency reading, A_e and the ratio over the
// field's A_max (design note 2.6, 7.1; ruling P7M-R6; the lane's W4): over each group's
// SHEET contacts in every component, after the offsets.
void ContactRecords(const StoredEntry &entry, const MaxwellWall &wall,
                    double field_amplitude, MaxwellFieldRead &read)
{
  const int G = entry.groups;
  for (int g = 0; g < G; g++)
  {
    read.entry_amplitude =
        std::max(read.entry_amplitude,
                 std::hypot(read.V[0][g] - read.V[0][0], read.V[1][g] - read.V[1][0]));
  }
  // Ruling P7M-R19: A_max normalises the spread of every entry; a field with A_max = 0 (all
  // its conductors at one potential) has no reading: the flag, the ratio and spreads at 0.
  read.has_reading = field_amplitude > 0.0;
  const double spread_scale = read.has_reading ? field_amplitude : 1.0;
  read.spread.assign(G, 0.0);
  for (int g = 0; g < G; g++)
  {
    double lo[2] = {0.0, 0.0}, hi[2] = {0.0, 0.0};
    const auto &contacts = wall.sheet_contacts[g];
    for (std::size_t j = 0; j < contacts.size(); j++)
    {
      const int v = contacts[j];
      for (int p = 0; p < 2; p++)
      {
        lo[p] = (j == 0) ? read.phi[p][v] : std::min(lo[p], read.phi[p][v]);
        hi[p] = (j == 0) ? read.phi[p][v] : std::max(hi[p], read.phi[p][v]);
      }
      read.reading = std::max(read.reading, std::hypot(read.phi[0][v] - read.V[0][g],
                                                       read.phi[1][v] - read.V[1][g]));
    }
    read.spread[g] = (contacts.size() > 1 && read.has_reading)
                         ? std::hypot(hi[0] - lo[0], hi[1] - lo[1]) / spread_scale
                         : 0.0;
  }
  read.ratio = read.has_reading ? read.reading / field_amplitude : 0.0;
}

}  // namespace

MaxwellWall PrepareMaxwellWall(const StoredEntry &entry,
                               std::span<const std::uint8_t> sheet,
                               std::span<const double> sheet_planes, MaxwellAnchor anchor,
                               std::span<const std::uint8_t> far_off)
{
  MaxwellWall wall;
  wall.anchor = anchor;
  if (!far_off.empty() && far_off.size() != entry.group.size())
  {
    throw std::invalid_argument("PrepareMaxwellWall: the far-face mask has " +
                                std::to_string(far_off.size()) + " flags for " +
                                std::to_string(entry.group.size()) + " vertices");
  }
  // THE GUARD'S MASK (WM-R5 Q2) AND THE CONTACT SLIVERS (WM-R13): the flags the anchors,
  // the pools and the segments read, a masked contact (a FAR-FACE vertex of the guard, a
  // SHEET vertex of a CONTACT-SLIVER piece) read as free there; the checks read `sheet`.
  std::vector<std::uint8_t> flags(sheet.begin(), sheet.end());
  for (std::size_t v = 0; v < far_off.size() && v < flags.size(); v++)
  {
    flags[v] = (far_off[v] && flags[v] != kWallVertexFree) ? kWallVertexFree : flags[v];
  }
  std::string refusal = WallRefusal(entry, sheet, sheet_planes);
  const std::size_t n = entry.group.size(), nt = entry.cells.size() / 3;
  if (refusal.empty())
  {
    // A group with no contact on the wall leaves its potential undetermined: the reader's
    // NO-CONTACT refuses such an entry first, so here it is a contract violation (P7M-R21).
    std::vector<char> held(entry.groups, 0);
    for (const int g : entry.group)
    {
      held[std::max(g, 0)] = held[std::max(g, 0)] || g >= 0;
    }
    const auto missing = std::find(held.begin(), held.end(), 0);
    if (missing != held.end())
    {
      throw std::invalid_argument(
          "PrepareMaxwellWall: group " + std::to_string(missing - held.begin()) +
          " holds no contact on the wall (the reader's NO-CONTACT)");
    }
    refusal = SurfaceRefusal(entry);
  }
  if (refusal.empty())
  {
    BuildEdges(entry, wall);
    wall.whitney.assign(9 * nt, 0.0);
    for (std::size_t t = 0; t < nt && refusal.empty(); t++)
    {
      const int *T = &entry.cells[3 * t];
      if (!TriangleWhitney(&entry.X[3 * T[0]], &entry.X[3 * T[1]], &entry.X[3 * T[2]],
                           &wall.whitney[9 * t]))
      {
        refusal = "triangle " + std::to_string(t) + " has no area";
      }
      for (int k = 0; k < 9; k++)
      {
        wall.whitney[9 * t + k] *=
            wall.triangle_signs[3 * t + k / 3] * wall.triangle_signs[3 * t + k % 3];
      }
    }
  }
  std::vector<std::vector<int>> adjacency(n);
  std::vector<char> on_sheet, on_far;
  if (refusal.empty())
  {
    for (std::size_t i = 0; i < wall.edge_owner.size(); i++)
    {
      adjacency[wall.edges[2 * i]].push_back(wall.edges[2 * i + 1]);
      adjacency[wall.edges[2 * i + 1]].push_back(wall.edges[2 * i]);
    }
    for (auto &neighbours : adjacency)
    {
      std::sort(neighbours.begin(), neighbours.end());
    }
    BuildComponents(n, adjacency, wall.component);
    refusal = BuildAnchors(entry, flags, wall, on_sheet, on_far);
  }
  if (refusal.empty())
  {
    BuildSegments(entry, flags, sheet_planes, wall, on_sheet);
  }
  if (refusal.empty())
  {
    std::vector<char> keep(n, 1);
    for (const int r : wall.root)
    {
      keep[r] = 0;
    }
    FactorEnvelope(adjacency, keep, wall.factor);
    AssembleStiffness(entry, wall, wall.factor);
    refusal = FactorStiffness(wall.factor);
  }
  if (!refusal.empty())
  {
    MaxwellWall refused;
    refused.refusal = std::move(refusal);
    return refused;
  }
  wall.accepted = true;
  wall.median_weights = MedianWeights(entry);
  return wall;
}

std::vector<double> WallStiffnessProduct(const MaxwellWall &wall, std::span<const double> x)
{
  const std::size_t ne = wall.edge_owner.size();
  std::vector<double> dx(ne), y(x.size(), 0.0);
  for (std::size_t i = 0; i < ne; i++)
  {
    dx[i] = x[wall.edges[2 * i + 1]] - x[wall.edges[2 * i]];
  }
  const auto z = EdgeMassProduct(wall, dx);
  for (std::size_t i = 0; i < ne; i++)
  {
    y[wall.edges[2 * i]] -= z[i];
    y[wall.edges[2 * i + 1]] += z[i];
  }
  return y;
}

std::vector<double> SolveWallFactor(const WallFactor &factor, std::span<const double> b)
{
  const std::size_t m = factor.order.size();
  auto L = [&factor](std::size_t i, std::size_t j)
  {
    return factor
        .values[factor.row_start[i] + j - static_cast<std::size_t>(factor.first[i])];
  };
  std::vector<double> y(m), x(factor.position.size(), 0.0);
  for (std::size_t i = 0; i < m; i++)
  {
    double s = b[factor.order[i]];
    for (std::size_t k = static_cast<std::size_t>(factor.first[i]); k < i; k++)
    {
      s -= L(i, k) * y[k];
    }
    y[i] = s / L(i, i);
  }
  for (std::size_t i = m; i-- > 0;)
  {
    y[i] /= L(i, i);
    for (std::size_t k = static_cast<std::size_t>(factor.first[i]); k < i; k++)
    {
      y[k] -= L(i, k) * y[i];
    }
    x[factor.order[i]] = y[i];
  }
  return x;
}

void AssembleSegmentIntegrals(std::size_t segments,
                              std::span<const SegmentPartial> partials,
                              std::vector<double> &re, std::vector<double> &im)
{
  std::vector<SegmentPartial> sorted(partials.begin(), partials.end());
  for (const auto &p : sorted)
  {
    if (p.segment < 0 || static_cast<std::size_t>(p.segment) >= segments ||
        !std::isfinite(p.t_low) || !std::isfinite(p.re) || !std::isfinite(p.im))
    {
      throw std::invalid_argument("a segment partial is out of range or not finite");
    }
  }
  std::sort(sorted.begin(), sorted.end(),
            [](const SegmentPartial &p, const SegmentPartial &q)
            {
              return std::tie(p.segment, p.t_low, p.re, p.im) <
                     std::tie(q.segment, q.t_low, q.re, q.im);
            });
  re.assign(segments, 0.0);
  im.assign(segments, 0.0);
  for (const auto &p : sorted)
  {
    re[p.segment] += p.re;
    im[p.segment] += p.im;
  }
}

MaxwellFieldRead ReadMaxwellField(const StoredEntry &entry, const MaxwellWall &wall,
                                  std::span<const double> e_re,
                                  std::span<const double> e_im,
                                  std::span<const double> s_re,
                                  std::span<const double> s_im, double field_amplitude)
{
  if (!wall.accepted)
  {
    throw std::invalid_argument("the wall was refused at load: " + wall.refusal);
  }
  const std::size_t ne = wall.edge_owner.size(), ns = wall.segment_vertex.size();
  if (e_re.size() != ne || e_im.size() != ne || s_re.size() != ns || s_im.size() != ns ||
      wall.component.size() != entry.group.size())
  {
    throw std::invalid_argument("the edge or segment integrals do not match the wall");
  }
  MaxwellFieldRead read;
  const std::span<const double> e[2] = {e_re, e_im}, s[2] = {s_re, s_im};
  for (int p = 0; p < 2; p++)
  {
    const auto z = EdgeMassProduct(wall, e[p]);
    std::vector<double> rhs(entry.group.size(), 0.0);
    for (std::size_t i = 0; i < ne; i++)
    {
      rhs[wall.edges[2 * i]] += z[i];
      rhs[wall.edges[2 * i + 1]] -= z[i];
    }
    read.phi[p] = SolveWallFactor(wall.factor, rhs);
    ConductorPotentials(entry, wall, read.phi[p], s[p], read.V[p]);
  }
  ResidualRecords(entry, wall, e, read);
  ContactRecords(entry, wall, field_amplitude, read);
  return read;
}

int MedianStretch(double s)
{
  return (s < kMedianStationB) ? 0 : ((s < kMedianStationCentroid) ? 1 : 2);
}

std::vector<double> MedianWeights(const StoredEntry &entry)
{
  const std::size_t nt = entry.cells.size() / 3;
  std::vector<double> W(27 * nt);
  for (std::size_t t = 0; t < nt; t++)
  {
    const double *p[3] = {&entry.X[3 * entry.cells[3 * t]],
                          &entry.X[3 * entry.cells[3 * t + 1]],
                          &entry.X[3 * entry.cells[3 * t + 2]]};
    const double u[3] = {p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]};
    const double v[3] = {p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]};
    const double area =
        0.5 * std::hypot(u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                         u[0] * v[1] - u[1] * v[0]);
    for (int k = 0; k < 3; k++)
    {
      for (int i = 0; i < 3; i++)
      {
        const double la = (i == k) ? kRuleOrbitA : 0.5 * (1.0 - kRuleOrbitA);
        const double lb = (i == k) ? kRuleOrbitB : 0.5 * (1.0 - kRuleOrbitB);
        const double beyond_centroid = kRuleWeightA * la;
        const double beyond_b = beyond_centroid + kRuleWeightCentroid / 9.0;
        double *w = &W[27 * t + 9 * k + i];
        w[0] = area * (beyond_b + kRuleWeightB * lb);
        w[3] = area * beyond_b;
        w[6] = area * beyond_centroid;
      }
    }
  }
  return W;
}

std::vector<double> TriangleMedianLoads(const MaxwellWall &wall, int triangle,
                                        std::span<const MedianPartial> partials)
{
  std::vector<MedianPartial> sorted(partials.begin(), partials.end());
  for (const auto &p : sorted)
  {
    if (p.triangle != triangle || triangle < 0 ||
        27 * static_cast<std::size_t>(triangle) >= wall.median_weights.size() ||
        p.median < 0 || p.median > 2 || p.stretch < 0 || p.stretch > 2 ||
        !std::isfinite(p.re) || !std::isfinite(p.im))
    {
      throw std::invalid_argument("a median partial is not of the triangle or not finite");
    }
  }
  std::sort(sorted.begin(), sorted.end(),
            [](const MedianPartial &p, const MedianPartial &q)
            {
              return std::tie(p.median, p.stretch, p.re, p.im) <
                     std::tie(q.median, q.stretch, q.re, q.im);
            });
  std::vector<double> load(6, 0.0);
  for (const auto &p : sorted)
  {
    const double *w = &wall.median_weights[27 * triangle + 9 * p.median + 3 * p.stretch];
    for (int i = 0; i < 3; i++)
    {
      load[i] -= p.re * w[i];
      load[3 + i] -= p.im * w[i];
    }
  }
  return load;
}

void MedianLoad(const StoredEntry &entry, const MaxwellWall &wall,
                const MaxwellFieldRead &read, std::span<const TriangleMedianLoad> loads,
                std::vector<double> b[2])
{
  const std::size_t n = entry.group.size(), nt = entry.cells.size() / 3;
  if (!wall.accepted || wall.median_weights.size() != 27 * nt || read.phi[0].size() != n ||
      read.phi[1].size() != n)
  {
    throw std::invalid_argument(
        "the median load's wall or field read does not match the entry");
  }
  std::vector<TriangleMedianLoad> sorted(loads.begin(), loads.end());
  for (const auto &l : sorted)
  {
    if (l.triangle < 0 || static_cast<std::size_t>(l.triangle) >= nt ||
        !std::all_of(l.load, l.load + 6, [](double x) { return std::isfinite(x); }))
    {
      throw std::invalid_argument("a triangle load is out of range or not finite");
    }
  }
  std::sort(sorted.begin(), sorted.end(),
            [](const TriangleMedianLoad &p, const TriangleMedianLoad &q)
            {
              return p.triangle < q.triangle ||
                     (p.triangle == q.triangle &&
                      std::lexicographical_compare(p.load, p.load + 6, q.load, q.load + 6));
            });
  std::size_t next = 0;
  for (int p = 0; p < 2; p++)
  {
    b[p].assign(n, 0.0);
  }
  for (std::size_t t = 0; t < nt; t++)
  {
    const int *T = &entry.cells[3 * t];
    const double *w = &wall.median_weights[27 * t];
    for (int p = 0; p < 2; p++)
    {
      for (int i = 0; i < 3; i++)
      {
        double s = 0.0;
        for (int k = 0; k < 3; k++)
        {
          s += w[9 * k + i] * read.phi[p][T[k]];
        }
        b[p][T[i]] += s;
      }
    }
    for (; next < sorted.size() && sorted[next].triangle == static_cast<int>(t); next++)
    {
      for (int i = 0; i < 6; i++)
      {
        b[i / 3][T[i % 3]] += sorted[next].load[i];
      }
    }
  }
}

std::vector<TypeEnergy> MaxwellSlotEnergies(const StoredEntry &entry,
                                            std::span<const double> a_re,
                                            std::span<const double> a_im,
                                            std::span<const int> owned_slots)
{
  auto energies = OwnedSlotEnergies(entry, a_re, owned_slots);
  const auto imaginary = OwnedSlotEnergies(entry, a_im, owned_slots);
  for (std::size_t i = 0; i < energies.size(); i++)
  {
    energies[i].energy += imaginary[i].energy;
  }
  return energies;
}

}  // namespace palace::identv2
