// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commits p7-8a and p7-8d: the array core of the Maxwell
// feed (the Maxwell part's design note 2.4-2.6, 2.9, 7.1, 9.2, 16; rulings P7M-R4..R6), on
// planted walls: the unit known answers K1, K2 (array part), K2b (phi and the Im share),
// K3, K8, K10 (array part), E-ORDER and FACTOR, each with the mutation that must fail it,
// and the at-load refusals; for p7-8d (the median form's array part, ruling P7M-R1) K6,
// K3-M2 (array part), K9, the energy parts of K2 and K2b and the station split; beside them
// the comparison with the offline reference on stored walls (a lane's export,
// PALACE_IDV2_P7M_REFERENCE).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2maxwell.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

// A planted wall: the entry's arrays (no rows, no responses: the Maxwell load reads the
// wall, its groups and its sheet flag) and the flag.
struct PlantedWall
{
  StoredEntry entry;
  std::vector<std::uint8_t> sheet;
};

// Appends an nx x nz cell grid in the plane y = y0 (x = x0 + i dx, z = z0 + j dz, the
// interior vertices moved by a fixed jitter), two triangles a cell with alternating
// diagonals, every vertex free; returns its first vertex id.
int AddGrid(PlantedWall &wall, int nx, int nz, double x0, double y0, double z0, double dx,
            double dz)
{
  StoredEntry &entry = wall.entry;
  const int base = static_cast<int>(entry.X.size() / 3);
  for (int j = 0; j <= nz; j++)
  {
    for (int i = 0; i <= nx; i++)
    {
      const bool inside = i > 0 && i < nx && j > 0 && j < nz;
      const double jx = inside ? 0.13 * dx * std::sin(1.7 * i + 2.3 * j) : 0.0;
      const double jz = inside ? 0.11 * dz * std::cos(0.9 * i + 1.9 * j) : 0.0;
      entry.X.insert(entry.X.end(), {x0 + i * dx + jx, y0, z0 + j * dz + jz});
      entry.group.push_back(-1);
      wall.sheet.push_back(kWallVertexFree);
    }
  }
  for (int j = 0; j < nz; j++)
  {
    for (int i = 0; i < nx; i++)
    {
      const int a = base + i + (nx + 1) * j, b = a + 1, c = a + nx + 1, d = c + 1;
      if ((i + j) % 2)
      {
        entry.cells.insert(entry.cells.end(), {a, b, d, a, d, c});
      }
      else
      {
        entry.cells.insert(entry.cells.end(), {a, b, c, b, d, c});
      }
    }
  }
  return base;
}

// Marks the vertices i0 <= i <= i1 of row j of the grid at `base` (nx cells wide) as
// contacts of group g with the sheet flag `flag`.
void MarkRow(PlantedWall &wall, int base, int nx, int j, int i0, int i1, int g,
             std::uint8_t flag)
{
  for (int i = i0; i <= i1; i++)
  {
    wall.entry.group[base + i + (nx + 1) * j] = g;
    wall.sheet[base + i + (nx + 1) * j] = flag;
  }
}

// A fixed pseudo-random sequence in [-1, 1).
double Uniform(std::uint64_t &state)
{
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return static_cast<double>(state >> 11) * 0x1.0p-52 - 1.0;
}

// THE STANDARD PLANTED WALL: a 10 x 5 cell grid standing on the sheet plane z0 = 0 (cells
// 0.5 x 0.4 um); its bottom row's vertices 0-3 are SHEET contacts of group 0 and, with two
// groups, 7-10 of group 1.
PlantedWall StandardWall(int groups)
{
  PlantedWall wall;
  wall.entry.groups = groups;
  const int base = AddGrid(wall, 10, 5, 0.0, 0.0, 0.0, 0.5, 0.4);
  MarkRow(wall, base, 10, 0, 0, (groups > 1) ? 3 : 10, 0, kWallVertexSheet);
  if (groups > 1)
  {
    MarkRow(wall, base, 10, 0, 7, 10, 1, kWallVertexSheet);
  }
  return wall;
}

const std::vector<double> kOnePlane = {0.0};

// The same wall with its vertex ids permuted (a fixed shuffle): new id = permutation[old].
void Relabel(PlantedWall &wall, std::uint64_t seed)
{
  const std::size_t n = wall.entry.group.size();
  std::vector<int> permutation(n);
  std::iota(permutation.begin(), permutation.end(), 0);
  for (std::size_t i = n - 1; i > 0; i--)
  {
    const auto j =
        static_cast<std::size_t>((0.5 + 0.5 * Uniform(seed)) * (i + 1)) % (i + 1);
    std::swap(permutation[i], permutation[j]);
  }
  PlantedWall out = wall;
  for (std::size_t v = 0; v < n; v++)
  {
    const std::size_t w = permutation[v];
    std::copy_n(&wall.entry.X[3 * v], 3, &out.entry.X[3 * w]);
    out.entry.group[w] = wall.entry.group[v];
    out.sheet[w] = wall.sheet[v];
  }
  for (auto &id : out.entry.cells)
  {
    id = permutation[id];
  }
  wall = std::move(out);
}

// Two independent cubic potentials on the wall's vertices (V).
std::vector<double> Cubic(const StoredEntry &entry, int which)
{
  std::vector<double> psi(entry.group.size());
  for (std::size_t v = 0; v < psi.size(); v++)
  {
    const double x = entry.X[3 * v], z = entry.X[3 * v + 2];
    psi[v] = (which == 0)
                 ? 0.4 + 0.3 * x - 0.2 * z + 0.15 * x * z + 0.05 * x * x - 0.07 * z * z * z
                 : -0.1 + 0.25 * z - 0.12 * x * x + 0.02 * x * x * x + 0.09 * x * z * z;
  }
  return psi;
}

// The edge integrals of E = -grad psi: e_ab = psi_a - psi_b.
std::vector<double> MinusGradient(const MaxwellWall &wall, const std::vector<double> &psi)
{
  std::vector<double> e(wall.edge_owner.size());
  for (std::size_t i = 0; i < e.size(); i++)
  {
    e[i] = psi[wall.edges[2 * i]] - psi[wall.edges[2 * i + 1]];
  }
  return e;
}

// The test's own barycentric gradients of triangle t: grad l_i = n x (p_i+2 - p_i+1) /
// |n|^2, n = (p1 - p0) x (p2 - p0); and its area |n| / 2.
double Gradients(const StoredEntry &entry, std::size_t t, double g[3][3])
{
  const double *p[3] = {&entry.X[3 * entry.cells[3 * t]],
                        &entry.X[3 * entry.cells[3 * t + 1]],
                        &entry.X[3 * entry.cells[3 * t + 2]]};
  const auto cross = [](const double *a, const double *b, double *c)
  {
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
  };
  double u[3], v[3], n[3];
  for (int x = 0; x < 3; x++)
  {
    u[x] = p[1][x] - p[0][x];
    v[x] = p[2][x] - p[0][x];
  }
  cross(u, v, n);
  const double nn = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
  for (int i = 0; i < 3; i++)
  {
    double edge[3];
    for (int x = 0; x < 3; x++)
    {
      edge[x] = (p[(i + 2) % 3][x] - p[(i + 1) % 3][x]) / nn;
    }
    cross(n, edge, g[i]);
  }
  return 0.5 * std::sqrt(nn);
}

// The P1 stiffness, dense (n x n): the sum over triangles of |T| grad l_i . grad l_j.
std::vector<double> DenseStiffness(const StoredEntry &entry)
{
  const std::size_t n = entry.group.size();
  std::vector<double> K(n * n, 0.0);
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    double g[3][3];
    const double area = Gradients(entry, t, g);
    for (int i = 0; i < 3; i++)
    {
      for (int j = 0; j < 3; j++)
      {
        K[entry.cells[3 * t + i] * n + entry.cells[3 * t + j]] +=
            area * (g[i][0] * g[j][0] + g[i][1] * g[j][1] + g[i][2] * g[j][2]);
      }
    }
  }
  return K;
}

// The index of edge {u, v} in the wall's edge list (-1 if absent).
int EdgeIndex(const MaxwellWall &wall, int u, int v)
{
  int lo = 0, hi = static_cast<int>(wall.edge_owner.size());
  const auto key = std::make_pair(std::min(u, v), std::max(u, v));
  while (lo < hi)
  {
    const int mid = (lo + hi) / 2;
    const auto at = std::make_pair(wall.edges[2 * mid], wall.edges[2 * mid + 1]);
    if (at == key)
    {
      return mid;
    }
    (at < key) ? (lo = mid + 1) : (hi = mid);
  }
  return -1;
}

// The Whitney edge mass, dense (ne x ne), by the edge-midpoint rule (exact for its
// quadratic integrand), w_ab = l_a grad l_b - l_b grad l_a for each wall edge a < b.
std::vector<double> DenseWhitney(const StoredEntry &entry, const MaxwellWall &wall)
{
  const std::size_t ne = wall.edge_owner.size();
  std::vector<double> M(ne * ne, 0.0);
  const double q[3][3] = {{0.5, 0.5, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}};
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    double g[3][3], w[3][3][3];  // w[edge][point][x]
    const double area = Gradients(entry, t, g);
    int id[3];
    for (int k = 0; k < 3; k++)
    {
      int a = k, b = (k + 1) % 3;
      if (entry.cells[3 * t + a] > entry.cells[3 * t + b])
      {
        std::swap(a, b);
      }
      id[k] = EdgeIndex(wall, entry.cells[3 * t + a], entry.cells[3 * t + b]);
      for (int p = 0; p < 3; p++)
      {
        for (int x = 0; x < 3; x++)
        {
          w[k][p][x] = q[p][a] * g[b][x] - q[p][b] * g[a][x];
        }
      }
    }
    for (int k = 0; k < 3; k++)
    {
      for (int m = 0; m < 3; m++)
      {
        double s = 0.0;
        for (int p = 0; p < 3; p++)
        {
          s += (area / 3.0) * (w[k][p][0] * w[m][p][0] + w[k][p][1] * w[m][p][1] +
                               w[k][p][2] * w[m][p][2]);
        }
        M[id[k] * ne + id[m]] += s;
      }
    }
  }
  return M;
}

// A dense solve of A x = b (row-major n x n) by Gaussian elimination with partial pivoting.
std::vector<double> DenseSolve(std::vector<double> A, std::vector<double> b)
{
  const std::size_t n = b.size();
  for (std::size_t k = 0; k < n; k++)
  {
    std::size_t p = k;
    for (std::size_t i = k + 1; i < n; i++)
    {
      p = (std::abs(A[i * n + k]) > std::abs(A[p * n + k])) ? i : p;
    }
    for (std::size_t j = 0; j < n; j++)
    {
      std::swap(A[k * n + j], A[p * n + j]);
    }
    std::swap(b[k], b[p]);
    for (std::size_t i = k + 1; i < n; i++)
    {
      const double f = A[i * n + k] / A[k * n + k];
      for (std::size_t j = k; j < n; j++)
      {
        A[i * n + j] -= f * A[k * n + j];
      }
      b[i] -= f * b[k];
    }
  }
  for (std::size_t k = n; k-- > 0;)
  {
    for (std::size_t j = k + 1; j < n; j++)
    {
      b[k] -= A[k * n + j] * b[j];
    }
    b[k] /= A[k * n + k];
  }
  return b;
}

// The test's own least-squares potential: phi = argmin (D phi + c)^T M (D phi + c) with phi
// = 0 at the roots (M dense over the wall's edges), by a dense solve of the free rows.
std::vector<double> DenseFit(const MaxwellWall &wall, const std::vector<double> &M,
                             const std::vector<double> &c, std::size_t n)
{
  const std::size_t ne = c.size();
  std::vector<double> Mc(ne, 0.0), K(n * n, 0.0), rhs(n, 0.0);
  for (std::size_t i = 0; i < ne; i++)
  {
    for (std::size_t j = 0; j < ne; j++)
    {
      Mc[i] += M[i * ne + j] * c[j];
      const int a[2] = {wall.edges[2 * i], wall.edges[2 * i + 1]};
      const int b[2] = {wall.edges[2 * j], wall.edges[2 * j + 1]};
      for (int s = 0; s < 2; s++)
      {
        for (int u = 0; u < 2; u++)
        {
          K[a[s] * n + b[u]] += (s == u ? 1.0 : -1.0) * M[i * ne + j];
        }
      }
    }
    rhs[wall.edges[2 * i]] += Mc[i];
    rhs[wall.edges[2 * i + 1]] -= Mc[i];
  }
  std::vector<std::size_t> kept;
  for (std::size_t v = 0; v < n; v++)
  {
    if (std::find(wall.root.begin(), wall.root.end(), static_cast<int>(v)) ==
        wall.root.end())
    {
      kept.push_back(v);
    }
  }
  std::vector<double> A(kept.size() * kept.size()), b(kept.size());
  for (std::size_t i = 0; i < kept.size(); i++)
  {
    b[i] = rhs[kept[i]];
    for (std::size_t j = 0; j < kept.size(); j++)
    {
      A[i * kept.size() + j] = K[kept[i] * n + kept[j]];
    }
  }
  const auto x = DenseSolve(A, b);
  std::vector<double> phi(n, 0.0);
  for (std::size_t i = 0; i < kept.size(); i++)
  {
    phi[kept[i]] = x[i];
  }
  return phi;
}

// How far phi is from psi + a constant, over the largest |psi|.
double OffConstant(const std::vector<double> &phi, const std::vector<double> &psi)
{
  double off = 0.0, scale = 0.0;
  for (std::size_t v = 0; v < phi.size(); v++)
  {
    off = std::max(off, std::abs((phi[v] - psi[v]) - (phi[0] - psi[0])));
    scale = std::max(scale, std::abs(psi[v]));
  }
  return off / scale;
}

const std::vector<double> kNoSegments;

// The largest |x| (a potential's scale for the forward bars).
double MaxAbs(const std::vector<double> &x)
{
  double size = 0.0;
  for (const double v : x)
  {
    size = std::max(size, std::abs(v));
  }
  return size;
}

// THE TWO-COMPONENT WALL of K8 (as B1P30-L1 w0006): component 0 = the standard grid, its
// bottom vertices 0-3 SHEET contacts of group 0 and 7-10 FAR-FACE contacts of group 1
// lifted to z = 0.1 (their foot on the sheet plane z0 = 0); component 1 = a 6 x 4 grid at y
// = 3 whose bottom row is of group `second_group` with the flag `second_flag`.
// A graded wall with slivers (ruling P7M-R16): 6 x 7 cells in the tilted plane y = 0.3 x,
// cell width 0.5, row heights 0.4, 5e-4, 5e-5, 5e-6, 5e-5, 5e-4, 0.4 (the smallest angles'
// sines 1e-3 down to 1e-5), the inner vertical lines jittered, two triangles a cell with
// alternating diagonals; the bottom row a SHEET contact of group 0.
PlantedWall SliverWall()
{
  PlantedWall wall;
  wall.entry.groups = 1;
  const double height[7] = {0.4, 5e-4, 5e-5, 5e-6, 5e-5, 5e-4, 0.4};
  double z = 0.0;
  for (int j = 0; j <= 7; j++)
  {
    for (int i = 0; i <= 6; i++)
    {
      const double x =
          0.5 * i + ((i > 0 && i < 6) ? 0.06 * std::sin(1.7 * i + 2.3 * j) : 0.0);
      wall.entry.X.insert(wall.entry.X.end(), {x, 0.3 * x, z});
      wall.entry.group.push_back((j == 0) ? 0 : -1);
      wall.sheet.push_back((j == 0) ? kWallVertexSheet : kWallVertexFree);
    }
    z += (j < 7) ? height[j] : 0.0;
  }
  for (int j = 0; j < 7; j++)
  {
    for (int i = 0; i < 6; i++)
    {
      const int a = i + 7 * j, b = a + 1, c = a + 7, d = c + 1;
      const std::vector<int> two = ((i + j) % 2) ? std::vector<int>{a, b, d, a, d, c}
                                                 : std::vector<int>{a, b, c, b, d, c};
      wall.entry.cells.insert(wall.entry.cells.end(), two.begin(), two.end());
    }
  }
  return wall;
}

// K1 on a wall of any size: max |D^T M1 D - the test's P1 stiffness| over their entries
// (sparse), over the largest |P1 entry|.
double SparseK1(const StoredEntry &entry, const MaxwellWall &wall)
{
  std::map<std::pair<int, int>, double> K, P;
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    for (int k = 0; k < 9; k++)
    {
      const int *a = &wall.edges[2 * wall.triangle_edges[3 * t + k / 3]];
      const int *b = &wall.edges[2 * wall.triangle_edges[3 * t + k % 3]];
      for (int x = 0; x < 4; x++)
      {
        K[{a[x / 2], b[x % 2]}] +=
            ((x / 2 == x % 2) ? 1.0 : -1.0) * wall.whitney[9 * t + k];
      }
    }
    double g[3][3];
    const double area = Gradients(entry, t, g);
    for (int k = 0; k < 9; k++)
    {
      const double *gi = g[k / 3], *gj = g[k % 3];
      P[{entry.cells[3 * t + k / 3], entry.cells[3 * t + k % 3]}] +=
          area * (gi[0] * gj[0] + gi[1] * gj[1] + gi[2] * gj[2]);
    }
  }
  double worst = 0.0, scale = 0.0;
  for (const auto &[key, value] : K)
  {
    const auto at = P.find(key);
    worst = std::max(worst, std::abs(value - ((at == P.end()) ? 0.0 : at->second)));
  }
  for (const auto &[key, value] : P)
  {
    scale = std::max(scale, std::abs(value));
  }
  return worst / scale;
}

// THE SOLVE'S SCALES (ruling P7M-R18 (3)): the wall stiffness with its roots removed, K, by
// the core's product and the factor's solves: ||K||_1 (= ||K||_inf) and cond1(K) = ||K||_1
// ||K^-1||_1, exact (one product and one solve a free vertex).
struct SolveScales
{
  double norm = 0.0, cond = 0.0;
};

SolveScales WallSolveScales(const MaxwellWall &wall)
{
  const std::size_t n = wall.component.size();
  SolveScales scales;
  double inverse = 0.0;
  for (std::size_t j = 0; j < n; j++)
  {
    if (wall.factor.position[j] < 0)
    {
      continue;
    }
    std::vector<double> unit(n, 0.0);
    unit[j] = 1.0;
    const auto column = WallStiffnessProduct(wall, unit),
               x = SolveWallFactor(wall.factor, unit);
    double sum = 0.0, inverse_sum = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      sum += (wall.factor.position[i] < 0) ? 0.0 : std::abs(column[i]);
      inverse_sum += std::abs(x[i]);
    }
    scales.norm = std::max(scales.norm, sum);
    inverse = std::max(inverse, inverse_sum);
  }
  scales.cond = scales.norm * inverse;
  return scales;
}

// The right-hand side b = -D^T M1 e of one part (the test's own assembly from the wall's
// local masses) and the normwise backward error of the factor's solution x of K x = b over
// the free rows: ||K x - b||_inf / (||K||_inf ||x||_inf + ||b||_inf) (ruling P7M-R18 (3)).
double SolveBackwardError(const MaxwellWall &wall, std::span<const double> e, double norm)
{
  const std::size_t n = wall.component.size();
  std::vector<double> z(wall.edge_owner.size(), 0.0), b(n, 0.0);
  for (std::size_t t = 0; t < wall.triangle_edges.size() / 3; t++)
  {
    for (int k = 0; k < 9; k++)
    {
      z[wall.triangle_edges[3 * t + k / 3]] +=
          wall.whitney[9 * t + k] * e[wall.triangle_edges[3 * t + k % 3]];
    }
  }
  for (std::size_t i = 0; i < z.size(); i++)
  {
    b[wall.edges[2 * i]] += z[i];
    b[wall.edges[2 * i + 1]] -= z[i];
  }
  const auto x = SolveWallFactor(wall.factor, b);
  const auto Kx = WallStiffnessProduct(wall, x);
  double residual = 0.0, size_x = 0.0, size_b = 0.0;
  for (std::size_t i = 0; i < n; i++)
  {
    const bool free = wall.factor.position[i] >= 0;
    residual = std::max(residual, free ? std::abs(Kx[i] - b[i]) : 0.0);
    size_x = std::max(size_x, std::abs(x[i]));
    size_b = std::max(size_b, free ? std::abs(b[i]) : 0.0);
  }
  return (norm * size_x + size_b > 0.0) ? residual / (norm * size_x + size_b) : 0.0;
}

// THE SOLVE'S BARS of a field read on a wall (ruling P7M-R18 (3)): the backward error of
// both parts' solves (CHECKed against 1e-14) and the forward bar 100 eps cond1(K) for phi
// relative to its largest value, both printed with cond1(K).
struct SolveBars
{
  double backward = 0.0, forward = 0.0, cond = 0.0;
};

SolveBars WallSolveBars(const MaxwellWall &wall, std::span<const double> e_re,
                        std::span<const double> e_im, const char *name)
{
  const auto scales = WallSolveScales(wall);
  SolveBars bars;
  bars.cond = scales.cond;
  bars.backward = std::max(SolveBackwardError(wall, e_re, scales.norm),
                           SolveBackwardError(wall, e_im, scales.norm));
  bars.forward = 100.0 * std::numeric_limits<double>::epsilon() * scales.cond;
  CHECK(bars.backward <= 1.0e-14);
  std::printf("IDV2 P7M SOLVE %s: backward error %.1e (bar 1e-14); cond1(K) %.2e, the "
              "forward bar 100 eps cond1(K) = %.1e\n",
              name, bars.backward, bars.cond, bars.forward);
  return bars;
}

PlantedWall TwoComponentWall(int groups, int second_group, std::uint8_t second_flag)
{
  PlantedWall wall;
  wall.entry.groups = groups;
  const int base = AddGrid(wall, 10, 5, 0.0, 0.0, 0.0, 0.5, 0.4);
  MarkRow(wall, base, 10, 0, 0, 3, 0, kWallVertexSheet);
  MarkRow(wall, base, 10, 0, 7, 10, 1, kWallVertexFarFace);
  for (int i = 7; i <= 10; i++)
  {
    wall.entry.X[3 * (base + i) + 2] = 0.1;
  }
  const int second = AddGrid(wall, 6, 4, 6.0, 3.0, 0.0, 0.5, 0.5);
  MarkRow(wall, second, 6, 0, 0, 6, second_group, second_flag);
  return wall;
}

// K8's wall under the order-free anchor rule (P7M-R14, R21): TwoComponentWall(3, 2, SHEET)
// with group 2 also on the sheet of the first component (row 0, i = 4..6), so that the
// second component is anchored by a SHEET group while group 1 touches the wall on the first
// component's far face only.
PlantedWall AnchoredTwoComponentWall()
{
  auto wall = TwoComponentWall(3, 2, kWallVertexSheet);
  MarkRow(wall, 0, 10, 0, 4, 6, 2, kWallVertexSheet);
  return wall;
}

// THE RENUMBERING TOYS (rulings P7M-R14, R15, R21; the supervisor's toys of SCH-R30): per
// component (a 4 x 3 grid of its own place) the groups of its SHEET contacts (bottom row,
// two vertices a group) and of its FAR-FACE contacts (top row); the word expected under
// kSheet and kSheetOrFarFace ("" = read, else the refusal's name).
struct AnchorToy
{
  const char *name;
  int groups;
  std::vector<std::vector<int>> sheet, far;
  std::string word[2];
};

// The toy's wall with its components built in `order` (order[0] holds the lowest vertex
// ids); first[k] = component k's first vertex id.
PlantedWall ToyWall(const AnchorToy &toy, const std::vector<int> &order,
                    std::vector<int> &first)
{
  PlantedWall wall;
  wall.entry.groups = toy.groups;
  first.assign(order.size(), 0);
  for (const int k : order)
  {
    first[k] = AddGrid(wall, 4, 3, 3.0 * k, 0.5 * k, 0.0, 0.5, 0.4);
    for (int row = 0; row < 2; row++)
    {
      const auto &groups = row ? toy.far[k] : toy.sheet[k];
      for (int j = 0; j < static_cast<int>(groups.size()); j++)
      {
        MarkRow(wall, first[k], 4, 3 * row, 2 * j, 2 * j + 1, groups[j],
                row ? kWallVertexFarFace : kWallVertexSheet);
      }
    }
  }
  return wall;
}

// THE MEDIAN FORM'S TEST SIDE (p7-8d). The four points of median k of triangle t: v_k, b_k,
// the centroid, a_k, by their barycentric weights (the test's own, from the rule's orbits).
void MedianPoints(const StoredEntry &entry, std::size_t t, int k, double P[4][3])
{
  const double *v[3] = {&entry.X[3 * entry.cells[3 * t]],
                        &entry.X[3 * entry.cells[3 * t + 1]],
                        &entry.X[3 * entry.cells[3 * t + 2]]};
  const double own[4] = {1.0, kRuleOrbitB, 1.0 / 3.0, kRuleOrbitA};
  for (int p = 0; p < 4; p++)
  {
    const double other = (p == 2) ? 1.0 / 3.0 : 0.5 * (1.0 - own[p]);
    for (int x = 0; x < 3; x++)
    {
      P[p][x] = own[p] * v[k][x] + other * (v[(k + 1) % 3][x] + v[(k + 2) % 3][x]);
    }
  }
}

// A planted polynomial potential of degree 5 (V) and its linear in-plane rotation's
// integral along a straight segment p -> q (exact by the midpoint rule: the field is
// linear): R = omega (-(z - 1), 0, x - 2.5) in the wall's plane y = 0.
double Quintic(const double *x)
{
  return 0.3 + 0.2 * x[0] - 0.1 * x[2] + 0.04 * x[0] * x[0] * x[2] -
         0.003 * std::pow(x[0], 5) + 0.02 * std::pow(x[2], 4) * x[0];
}

double Rotation(const double *p, const double *q, double omega)
{
  const double m[3] = {0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])};
  return omega * (-(m[2] - 1.0) * (q[0] - p[0]) + (m[0] - 2.5) * (q[2] - p[2]));
}

// The integral of E.dl along p -> q of a planted field (both parts).
using LineIntegral = std::function<double(const double *, const double *)>;

// The edge integrals of a planted field, in the wall's edge order.
std::vector<double> EdgeIntegrals(const StoredEntry &entry, const MaxwellWall &wall,
                                  const LineIntegral &field)
{
  std::vector<double> e(wall.edge_owner.size());
  for (std::size_t i = 0; i < e.size(); i++)
  {
    e[i] = field(&entry.X[3 * wall.edges[2 * i]], &entry.X[3 * wall.edges[2 * i + 1]]);
  }
  return e;
}

// The median form's received loads of a planted field (both parts): each stretch held in
// two halves, as by two cell ranks (one load a half a triangle), the halves' partials in
// reverse.
std::vector<TriangleMedianLoad> PlantedMedianLoads(const StoredEntry &entry,
                                                   const MaxwellWall &wall,
                                                   const LineIntegral &re,
                                                   const LineIntegral &im)
{
  std::vector<TriangleMedianLoad> loads;
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    std::vector<MedianPartial> half[2];
    for (int k = 0; k < 3; k++)
    {
      double P[4][3];
      MedianPoints(entry, t, k, P);
      for (int j = 0; j < 3; j++)
      {
        const double mid[3] = {0.5 * (P[j][0] + P[j + 1][0]), 0.5 * (P[j][1] + P[j + 1][1]),
                               0.5 * (P[j][2] + P[j + 1][2])};
        const int ti = static_cast<int>(t);
        half[0].push_back({ti, k, j, re(P[j], mid), im(P[j], mid)});
        half[1].insert(half[1].begin(), {ti, k, j, re(mid, P[j + 1]), im(mid, P[j + 1])});
      }
    }
    for (int h = 0; h < 2; h++)
    {
      TriangleMedianLoad load;
      load.triangle = static_cast<int>(t);
      const auto l = TriangleMedianLoads(wall, static_cast<int>(t), half[h]);
      std::copy(l.begin(), l.end(), load.load);
      loads.push_back(load);
    }
  }
  std::reverse(loads.begin(), loads.end());  // the owner reads no arrival order
  return loads;
}

// b_i = SUM_T |T| SUM_q w_q g_q l_i(x_q) by the 7-point rule (the test's own sum), g given
// per (triangle, median k, point p: 1 b_k, 2 the centroid (the mean over k is taken), 3
// a_k).
using RuleValue = std::function<double(std::size_t, int, int)>;
std::vector<double> RuleLoad(const StoredEntry &entry, const RuleValue &g)
{
  std::vector<double> b(entry.group.size(), 0.0);
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    double grad[3][3];
    const double area = Gradients(entry, t, grad);
    const double gc = (g(t, 0, 2) + g(t, 1, 2) + g(t, 2, 2)) / 3.0;
    for (int i = 0; i < 3; i++)
    {
      double s = kRuleWeightCentroid * gc / 3.0;
      for (int k = 0; k < 3; k++)
      {
        const double lb = (i == k) ? kRuleOrbitB : 0.5 * (1.0 - kRuleOrbitB);
        const double la = (i == k) ? kRuleOrbitA : 0.5 * (1.0 - kRuleOrbitA);
        s += kRuleWeightB * lb * g(t, k, 1) + kRuleWeightA * la * g(t, k, 3);
      }
      b[entry.cells[3 * t + i]] += area * s;
    }
  }
  return b;
}

// A drive basis and one response for a planted wall (the median form's tests): one lift a
// group but the reference (1 on its contacts, 0 on the others, x / 5 on the free wall),
// then K modes (0 on every contact; fixed polynomials M-orthonormalised twice on the wall's
// P1 mass) and one SPD response Q over the rows (slot 0, SA).
void AddBasis(PlantedWall &wall, std::size_t K)
{
  StoredEntry &entry = wall.entry;
  const std::size_t n = entry.group.size();
  for (int g = 1; g < entry.groups; g++)
  {
    entry.row_kind.push_back(StoredRowKind::kLift);
    entry.row_group.push_back(g);
    for (std::size_t v = 0; v < n; v++)
    {
      const int h = entry.group[v];
      entry.rows.push_back((h < 0) ? entry.X[3 * v] / 5.0 : (h == g ? 1.0 : 0.0));
    }
  }
  std::vector<std::vector<double>> modes;
  const auto dot = [&entry](const std::vector<double> &u, const std::vector<double> &v)
  {
    const auto Mv = WallMassProduct(entry, v);
    return std::inner_product(u.begin(), u.end(), Mv.begin(), 0.0);
  };
  for (std::size_t m = 0; m < K; m++)
  {
    std::vector<double> f(n, 0.0);
    for (std::size_t v = 0; v < n; v++)
    {
      f[v] = (entry.group[v] < 0)
                 ? std::pow(entry.X[3 * v], m % 3) * std::pow(entry.X[3 * v + 2], m / 3)
                 : 0.0;
    }
    for (int pass = 0; pass < 2; pass++)
    {
      for (const auto &q : modes)
      {
        const double c = dot(q, f);
        std::transform(f.begin(), f.end(), q.begin(), f.begin(),
                       [c](double x, double y) { return x - c * y; });
      }
    }
    const double norm = std::sqrt(dot(f, f));
    std::transform(f.begin(), f.end(), f.begin(), [norm](double x) { return x / norm; });
    modes.push_back(f);
  }
  for (const auto &f : modes)
  {
    entry.row_kind.push_back(StoredRowKind::kMode);
    entry.row_group.push_back(-1);
    entry.rows.insert(entry.rows.end(), f.begin(), f.end());
  }
  const std::size_t R = entry.row_kind.size();
  std::vector<double> B(R * R), Q(R * R, 0.0);
  std::uint64_t state = 21;
  for (auto &x : B)
  {
    x = Uniform(state);
  }
  for (std::size_t i = 0; i < R; i++)
  {
    for (std::size_t j = 0; j <= i; j++)
    {
      double s = (i == j) ? 0.1 : 0.0;
      for (std::size_t k = 0; k < R; k++)
      {
        s += B[k * R + i] * B[k * R + j];
      }
      Q[i * R + j] = Q[j * R + i] = s;
    }
  }
  entry.responses.push_back({0, "SA", Q, std::nullopt});
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell: the wall's edges and D^T M1 D = the P1 stiffness (K1)",
          "[identificationv2][Serial]")
{
  // Design note 2.2 (a), 2.5, 9.2 K1: the edges a < b in lexicographic order, each owned by
  // the lowest triangle holding it; K = D^T M1 D (the closed-form Whitney mass) equals the
  // test's own P1 stiffness to 1e-14 of its largest entry, on a wall and its relabelled
  // copy; and M1 = the test's own quadrature of the Whitney forms to 1e-14. Mutation: M1
  // lumped.
  for (const std::uint64_t seed : {0ULL, 7ULL})
  {
    CAPTURE(seed);
    auto planted = StandardWall(2);
    if (seed)
    {
      Relabel(planted, seed);
    }
    const auto &entry = planted.entry;
    const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
    REQUIRE(wall.accepted);
    const std::size_t n = entry.group.size(), ne = wall.edge_owner.size();
    for (std::size_t i = 0; i < ne; i++)
    {
      CHECK(wall.edges[2 * i] < wall.edges[2 * i + 1]);
      if (i > 0)
      {
        CHECK(std::make_pair(wall.edges[2 * i - 2], wall.edges[2 * i - 1]) <
              std::make_pair(wall.edges[2 * i], wall.edges[2 * i + 1]));
      }
    }
    std::vector<int> owner(ne, -1);
    for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
    {
      for (int k = 0; k < 3; k++)
      {
        const int id =
            EdgeIndex(wall, entry.cells[3 * t + k], entry.cells[3 * t + (k + 1) % 3]);
        REQUIRE(id >= 0);
        CHECK(wall.triangle_edges[3 * t + k] == id);
        owner[id] = (owner[id] < 0) ? static_cast<int>(t) : owner[id];
      }
    }
    CHECK(owner == wall.edge_owner);
    const auto K = DenseStiffness(entry);
    double worst = 0.0, scale = 0.0;
    for (std::size_t j = 0; j < n; j++)
    {
      std::vector<double> unit(n, 0.0);
      unit[j] = 1.0;
      const auto column = WallStiffnessProduct(wall, unit);
      for (std::size_t i = 0; i < n; i++)
      {
        worst = std::max(worst, std::abs(column[i] - K[i * n + j]));
        scale = std::max(scale, std::abs(K[i * n + j]));
      }
    }
    CHECK(worst <= 1.0e-14 * scale);
    const auto M = DenseWhitney(entry, wall);
    std::vector<double> core(ne * ne, 0.0);
    for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
    {
      for (int k = 0; k < 9; k++)
      {
        core[wall.triangle_edges[3 * t + k / 3] * ne +
             wall.triangle_edges[3 * t + k % 3]] += wall.whitney[9 * t + k];
      }
    }
    double worst_mass = 0.0, mass_scale = 0.0;
    for (std::size_t i = 0; i < ne * ne; i++)
    {
      worst_mass = std::max(worst_mass, std::abs(core[i] - M[i]));
      mass_scale = std::max(mass_scale, std::abs(M[i]));
    }
    CHECK(worst_mass <= 1.0e-14 * mass_scale);
    std::printf("IDV2 P7M K1 (seed %d): |K - P1 stiffness| / max %.2e (bar 1e-14), |M1 - "
                "quadrature| / max %.2e (bar 1e-14)\n",
                static_cast<int>(seed), worst / scale, worst_mass / mass_scale);
  }
}

TEST_CASE("IdentificationV2 Maxwell: the edge mass on slivers (K1, sin 1e-3 to 1e-5)",
          "[identificationv2][Serial]")
{
  // Ruling P7M-R16: on a graded wall whose smallest angles' sines run from 1e-3 down to
  // 1e-5, D^T M1 D = the test's P1 stiffness and M1 = the test's quadrature of the Whitney
  // forms, each to 1e-14 of its largest entry (K1's bars). Mutation: the gradients by the
  // metric G = J^T J (p7-8a's form, which loses eps / sin^2).
  const auto planted = SliverWall();
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  double sine = 1.0;
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    double g[3][3], len[3];
    const double area = Gradients(entry, t, g);
    for (int k = 0; k < 3; k++)
    {
      const double *a = &entry.X[3 * entry.cells[3 * t + k]];
      const double *b = &entry.X[3 * entry.cells[3 * t + (k + 1) % 3]];
      len[k] = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    }
    std::sort(len, len + 3);
    sine = std::min(sine, 2.0 * area / (len[1] * len[2]));
  }
  CHECK(sine <= 2.0e-5);
  const double stiffness = SparseK1(entry, wall);
  const auto M = DenseWhitney(entry, wall);
  const std::size_t ne = wall.edge_owner.size();
  std::vector<double> core(ne * ne, 0.0);
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    for (int k = 0; k < 9; k++)
    {
      core[wall.triangle_edges[3 * t + k / 3] * ne + wall.triangle_edges[3 * t + k % 3]] +=
          wall.whitney[9 * t + k];
    }
  }
  double worst = 0.0, scale = 0.0;
  for (std::size_t i = 0; i < ne * ne; i++)
  {
    worst = std::max(worst, std::abs(core[i] - M[i]));
    scale = std::max(scale, std::abs(M[i]));
  }
  CHECK(stiffness <= 1.0e-14);
  CHECK(worst <= 1.0e-14 * scale);
  std::printf(
      "IDV2 P7M K1 SLIVERS: the smallest angle's sine %.1e; |K - P1 stiffness| / max "
      "%.2e, |M1 - quadrature| / max %.2e (bars 1e-14)\n",
      sine, stiffness, worst / scale);
}

TEST_CASE("IdentificationV2 Maxwell: a gradient with a global phase (K2, array part)",
          "[identificationv2][Serial]")
{
  // Design note 9.2 K2: e = -D psi exp(0.7 i), psi cubic, on a two-group wall: r <= 1e-13
  // and phi = psi cos 0.7 (Re) and psi sin 0.7 (Im) + a constant to 100 eps cond1(K) (of
  // the largest |psi| part; the solve's backward error <= 1e-14, P7M-R18); the field has
  // one phase: Im share <= 1e-13. Mutation: the Im part dropped.
  const auto planted = StandardWall(2);
  const auto wall = PrepareMaxwellWall(planted.entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const auto psi = Cubic(planted.entry, 0);
  const auto g = MinusGradient(wall, psi);
  std::vector<double> e_re(g.size()), e_im(g.size()), psi_re(psi.size()),
      psi_im(psi.size());
  for (std::size_t i = 0; i < g.size(); i++)
  {
    e_re[i] = g[i] * std::cos(0.7);
    e_im[i] = g[i] * std::sin(0.7);
  }
  for (std::size_t v = 0; v < psi.size(); v++)
  {
    psi_re[v] = psi[v] * std::cos(0.7);
    psi_im[v] = psi[v] * std::sin(0.7);
  }
  const auto read =
      ReadMaxwellField(planted.entry, wall, e_re, e_im, kNoSegments, kNoSegments, 1.0);
  const double off_re = OffConstant(read.phi[0], psi_re),
               off_im = OffConstant(read.phi[1], psi_im);
  CHECK(read.r <= 1.0e-13);
  const auto bars = WallSolveBars(wall, e_re, e_im, "K2");
  CHECK(off_re <= bars.forward);
  CHECK(off_im <= bars.forward);
  CHECK(read.imaginary_share <= 1.0e-13);
  std::printf(
      "IDV2 P7M K2: r %.2e (bar 1e-13), phi - psi off a constant Re %.2e Im %.2e (bar "
      "100 eps cond1(K)), Im share %.2e\n",
      read.r, off_re, off_im, read.imaginary_share);
}

TEST_CASE("IdentificationV2 Maxwell: two independent gradients (K2b, phi and the Im share)",
          "[identificationv2][Serial]")
{
  // Design note 9.2 K2b (ruling P7M-R4, MINOR-6): e_r = -D psi_1, e_i = -D psi_2: phi_r and
  // phi_i each = their psi + a constant to 100 eps cond1(K) (backward <= 1e-14); the Im
  // share = the test's own (the Gram on its quadrature mass) to 1e-12 and invariant under
  // (Re, Im) -> exp(i theta) (Re, Im) to 1e-13. Mutation: the share read before the best
  // phase (|e_i|^2 / |e|^2).
  const auto planted = StandardWall(2);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const auto psi1 = Cubic(entry, 0), psi2 = Cubic(entry, 1);
  const auto e_re = MinusGradient(wall, psi1), e_im = MinusGradient(wall, psi2);
  const auto read =
      ReadMaxwellField(entry, wall, e_re, e_im, kNoSegments, kNoSegments, 1.0);
  const double off_re = OffConstant(read.phi[0], psi1),
               off_im = OffConstant(read.phi[1], psi2);
  const auto bars = WallSolveBars(wall, e_re, e_im, "K2b");
  CHECK(off_re <= bars.forward);
  CHECK(off_im <= bars.forward);
  const auto M = DenseWhitney(entry, wall);
  const std::size_t ne = e_re.size();
  double G[3] = {0.0, 0.0, 0.0};
  for (std::size_t i = 0; i < ne; i++)
  {
    for (std::size_t j = 0; j < ne; j++)
    {
      const bool free =
          entry.group[wall.edges[2 * i]] < 0 && entry.group[wall.edges[2 * i + 1]] < 0 &&
          entry.group[wall.edges[2 * j]] < 0 && entry.group[wall.edges[2 * j + 1]] < 0;
      const double m = free ? M[i * ne + j] : 0.0;
      G[0] += e_re[i] * m * e_re[j];
      G[1] += e_re[i] * m * e_im[j];
      G[2] += e_im[i] * m * e_im[j];
    }
  }
  const double half = 0.5 * (G[0] + G[2]),
               rad = std::sqrt(0.25 * (G[0] - G[2]) * (G[0] - G[2]) + G[1] * G[1]);
  const double share = (half - rad) / (2.0 * half);
  CHECK(std::abs(read.imaginary_share - share) <= 1.0e-12);
  double worst_rotation = 0.0;
  for (const double theta : {0.4, 1.3, 2.9})
  {
    std::vector<double> r_re(ne), r_im(ne);
    for (std::size_t i = 0; i < ne; i++)
    {
      r_re[i] = std::cos(theta) * e_re[i] - std::sin(theta) * e_im[i];
      r_im[i] = std::sin(theta) * e_re[i] + std::cos(theta) * e_im[i];
    }
    const auto rotated =
        ReadMaxwellField(entry, wall, r_re, r_im, kNoSegments, kNoSegments, 1.0);
    worst_rotation =
        std::max(worst_rotation, std::abs(rotated.imaginary_share - read.imaginary_share));
  }
  CHECK(worst_rotation <= 1.0e-13);
  CHECK(read.imaginary_share > 0.05);
  std::printf("IDV2 P7M K2b: phi off a constant Re %.2e Im %.2e (bar 100 eps cond1(K)); Im "
              "share %.4f, "
              "against the test's %.2e (bar 1e-12), under rotation %.2e (bar 1e-13)\n",
              off_re, off_im, read.imaginary_share, std::abs(read.imaginary_share - share),
              worst_rotation);
}

TEST_CASE("IdentificationV2 Maxwell: a pure curl (K3)", "[identificationv2][Serial]")
{
  // Design note 9.2 K3: e = c + D phi_c, c random and phi_c its fit in the test's own
  // quadrature mass (the M1 complement of the gradients), one c per part: r = 1 to 1e-12
  // and phi constant to 100 eps cond1(K) of the largest |phi_c|. Mutations: weights 1 /
  // length (the rule's candidate C); the root left free (a singular K).
  const auto planted = StandardWall(2);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const std::size_t n = entry.group.size(), ne = wall.edge_owner.size();
  const auto M = DenseWhitney(entry, wall);
  std::uint64_t state = 11;
  std::vector<double> e[2];
  double scale = 0.0;
  for (int p = 0; p < 2; p++)
  {
    std::vector<double> c(ne);
    for (auto &x : c)
    {
      x = Uniform(state);
    }
    const auto phi_c = DenseFit(wall, M, c, n);
    e[p] = c;
    for (std::size_t i = 0; i < ne; i++)
    {
      e[p][i] += phi_c[wall.edges[2 * i + 1]] - phi_c[wall.edges[2 * i]];
    }
    for (const double x : phi_c)
    {
      scale = std::max(scale, std::abs(x));
    }
  }
  const auto read =
      ReadMaxwellField(entry, wall, e[0], e[1], kNoSegments, kNoSegments, 1.0);
  double drift = 0.0;
  for (int p = 0; p < 2; p++)
  {
    for (std::size_t v = 0; v < n; v++)
    {
      drift = std::max(drift, std::abs(read.phi[p][v] - read.phi[p][wall.root[0]]));
    }
  }
  // The gauge (design note 2.5): phi = 0 at the root, exactly; a free root leaves K
  // singular, and its factor's null-space part would move phi there.
  CHECK(read.phi[0][wall.root[0]] == 0.0);
  CHECK(read.phi[1][wall.root[0]] == 0.0);
  CHECK(std::abs(read.r - 1.0) <= 1.0e-12);
  CHECK(std::abs(read.r_part[0] - 1.0) <= 1.0e-12);
  CHECK(std::abs(read.r_part[1] - 1.0) <= 1.0e-12);
  // Ruling P7M-R18 (3): the forward bar in the scale of phi_c (the exact phi is constant).
  const auto bars = WallSolveBars(wall, e[0], e[1], "K3");
  CHECK(drift <= bars.forward * scale);
  std::printf("IDV2 P7M K3: |r - 1| %.2e (parts %.2e, %.2e; bar 1e-12), phi off a constant "
              "%.2e of max |phi_c| (bar 100 eps cond1(K))\n",
              std::abs(read.r - 1.0), std::abs(read.r_part[0] - 1.0),
              std::abs(read.r_part[1] - 1.0), drift / scale);
}

TEST_CASE("IdentificationV2 Maxwell: R2.3's normal segments on a two-component wall (K8)",
          "[identificationv2][Serial]")
{
  // Design note 2.2 (b), 2.6, 9.2 K8 (rulings P7M-R5, R14, R21): group 1 touches the first
  // component on its far face only; a planted potential with the conductor at 0.9 V on the
  // sheet (the feet) and 0.1 V/V or more off it at the far-face vertices: V_1 from the
  // normal segments = the planted lift to 100 eps cond1(K); the second component, offset by
  // its anchoring group (2 by a SHEET group; 1 through the far face, kSheetOrFarFace only),
  // reads the planted potential + its offset to 100 eps cond1(K); the far-anchored wall is
  // refused NO-SHARED-GROUP under kSheet. Mutation: far-face phi used raw.
  for (const int anchored_by : {2, 1})
  {
    CAPTURE(anchored_by);
    const auto planted = (anchored_by == 2) ? AnchoredTwoComponentWall()
                                            : TwoComponentWall(2, 1, kWallVertexSheet);
    const auto &entry = planted.entry;
    const std::vector<double> planes = {0.0, 4.8};
    const auto sheet_only =
        PrepareMaxwellWall(entry, planted.sheet, planes, MaxwellAnchor::kSheet);
    const auto wall = (anchored_by == 2)
                          ? sheet_only
                          : PrepareMaxwellWall(entry, planted.sheet, planes,
                                               MaxwellAnchor::kSheetOrFarFace);
    CHECK(sheet_only.accepted == (anchored_by == 2));
    CHECK(sheet_only.refusal.rfind((anchored_by == 2) ? "" : "NO-SHARED-GROUP", 0) == 0);
    REQUIRE(wall.accepted);
    REQUIRE(wall.root.size() == 2);
    CHECK(wall.gauge_component == 0);
    CHECK(wall.offset_group == std::vector<int>{0, anchored_by});
    REQUIRE(wall.segment_vertex.size() == 4);
    for (std::size_t j = 0; j < 4; j++)
    {
      const int v = wall.segment_vertex[j];
      CHECK(planted.sheet[v] == kWallVertexFarFace);
      CHECK(wall.segment_foot[3 * j] == entry.X[3 * v]);
      CHECK(wall.segment_foot[3 * j + 1] == entry.X[3 * v + 1]);
      CHECK(wall.segment_foot[3 * j + 2] == 0.0);
    }
    std::vector<double> psi = Cubic(entry, 0);
    const auto psi1 = Cubic(entry, 1);
    for (std::size_t v = 0; v < psi.size(); v++)
    {
      psi[v] = (wall.component[v] == 1) ? psi1[v] + 3.0 : psi[v];
    }
    const auto e_re = MinusGradient(wall, psi);
    std::vector<double> e_im(e_re.size()), s_re(4), s_im(4);
    for (std::size_t i = 0; i < e_re.size(); i++)
    {
      e_im[i] = -0.5 * e_re[i];
    }
    double departure = 1.0e300;
    for (std::size_t j = 0; j < 4; j++)
    {
      s_re[j] = psi[wall.segment_vertex[j]] - 0.9;
      s_im[j] = -0.5 * s_re[j];
      departure = std::min(departure, std::abs(s_re[j]));
    }
    REQUIRE(departure >= 0.1);
    double reference = 0.0, second = 0.0;
    int count = 0, second_count = 0;
    for (std::size_t v = 0; v < psi.size(); v++)
    {
      const bool sheet = planted.sheet[v] == kWallVertexSheet;
      reference += (sheet && entry.group[v] == 0) ? psi[v] : 0.0;
      count += (sheet && entry.group[v] == 0) ? 1 : 0;
      second += (sheet && wall.component[v] == 1) ? psi[v] : 0.0;
      second_count += (sheet && wall.component[v] == 1) ? 1 : 0;
    }
    const double alpha = 0.9 - reference / count;
    const auto read = ReadMaxwellField(entry, wall, e_re, e_im, s_re, s_im, 1.0);
    const double lift_re = read.V[0][1] - read.V[0][0],
                 lift_im = read.V[1][1] - read.V[1][0];
    // Ruling P7M-R18 (3): the forward bar in the scale of the planted potential.
    const auto bars = WallSolveBars(wall, e_re, e_im, "K8");
    double size = 0.0;
    for (const double x : psi)
    {
      size = std::max(size, std::abs(x));
    }
    CHECK(std::abs(lift_re - alpha) <= bars.forward * size);
    CHECK(std::abs(lift_im + 0.5 * alpha) <= bars.forward * size);
    double offset = 0.0;
    for (std::size_t v = 0; v < psi.size(); v++)
    {
      if (wall.component[v] == 1)
      {
        const double want = psi[v] - second / second_count + read.V[0][anchored_by];
        offset = std::max(offset, std::abs(read.phi[0][v] - want));
      }
    }
    CHECK(offset <= bars.forward * size);
    std::printf(
        "IDV2 P7M K8 (anchored by group %d%s): V_1 - V_ref from the normal segments "
        "against "
        "the planted lift: Re %.2e, Im %.2e (bar 100 eps cond1(K) of max |psi|; the "
        "far-face departure >= %.2f V); "
        "the second component's offset %.2e (the same bar)\n",
        anchored_by, (anchored_by == 2) ? ", a SHEET group" : " through the far face",
        std::abs(lift_re - alpha), std::abs(lift_im + 0.5 * alpha), departure, offset);
  }
}

TEST_CASE("IdentificationV2 Maxwell: the root prefers group 0 (P7M-R17 (a))",
          "[identificationv2][Serial]")
{
  // Design note 2.5, ruling P7M-R17: the wall's lowest-id SHEET vertex is of group 1; the
  // root (and the gauge vertex, phi = 0 there exactly) is the lowest-id SHEET vertex of
  // group 0; the lift is the planted one to 100 eps cond1(K). Mutation: the root without
  // its group-0 preference (the lowest-id SHEET vertex of any group).
  PlantedWall planted;
  planted.entry.groups = 2;
  const int base = AddGrid(planted, 10, 5, 0.0, 0.0, 0.0, 0.5, 0.4);
  MarkRow(planted, base, 10, 0, 0, 3, 1, kWallVertexSheet);
  MarkRow(planted, base, 10, 0, 7, 10, 0, kWallVertexSheet);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  REQUIRE(wall.root.size() == 1);
  CHECK(wall.root[0] == base + 7);
  const auto psi = Cubic(entry, 0);
  const auto e_re = MinusGradient(wall, psi);
  const std::vector<double> e_im(e_re.size(), 0.0);
  const auto read = ReadMaxwellField(entry, wall, e_re, e_im, {}, {}, 1.0);
  CHECK(read.phi[0][base + 7] == 0.0);
  double mean[2] = {0.0, 0.0};
  for (int i = 0; i < 4; i++)
  {
    mean[1] += psi[base + i] / 4.0;
    mean[0] += psi[base + 7 + i] / 4.0;
  }
  const double lift = std::abs(read.V[0][1] - read.V[0][0] - (mean[1] - mean[0]));
  const auto bars = WallSolveBars(wall, e_re, e_im, "R17 (a)");
  CHECK(lift <= bars.forward * MaxAbs(psi));
  std::printf(
      "IDV2 P7M R17 (a): the root %d (the lowest-id SHEET vertex %d is of group 1), "
      "phi there %.1e; the lift against the planted %.2e (bar 100 eps cond1(K) of max "
      "|psi|)\n",
      wall.root[0], base, read.phi[0][base + 7], lift);
}

TEST_CASE("IdentificationV2 Maxwell: the offset by the lowest shared group (P7M-R17 (b))",
          "[identificationv2][Serial]")
{
  // Design note 2.6, rulings P7M-R15, R17: a second component shares groups 1 and 2 with
  // the component of group 0, its contacts departing unequally from V_1 and V_2 (by at
  // least 0.1 V apart); it is offset by group 1, the lowest (a canonical number, not a
  // component order), to 100 eps cond1(K). Mutation: offset by its highest shared group.
  PlantedWall planted;
  planted.entry.groups = 3;
  const int base = AddGrid(planted, 10, 5, 0.0, 0.0, 0.0, 0.5, 0.4);
  MarkRow(planted, base, 10, 0, 0, 2, 0, kWallVertexSheet);
  MarkRow(planted, base, 10, 0, 4, 6, 1, kWallVertexSheet);
  MarkRow(planted, base, 10, 0, 8, 10, 2, kWallVertexSheet);
  const int second = AddGrid(planted, 6, 4, 6.0, 3.0, 0.0, 0.5, 0.5);
  MarkRow(planted, second, 6, 0, 0, 2, 1, kWallVertexSheet);
  MarkRow(planted, second, 6, 0, 4, 6, 2, kWallVertexSheet);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  CHECK(wall.offset_group == std::vector<int>{0, 1});
  auto psi = Cubic(entry, 0);
  const auto chi = Cubic(entry, 1);
  for (std::size_t v = second; v < psi.size(); v++)
  {
    psi[v] = 4.0 * chi[v] + 3.0;
  }
  const auto e_re = MinusGradient(wall, psi);
  const std::vector<double> e_im(e_re.size(), 0.0);
  const auto read = ReadMaxwellField(entry, wall, e_re, e_im, {}, {}, 1.0);
  const auto mean = [&](int from, int g)
  {
    double sum = 0.0;
    for (int i = 0; i < 3; i++)
    {
      sum += psi[from + i + ((g == 2) ? 4 : 0) + ((from == base) ? 4 : 0)];
    }
    return sum / 3.0;
  };
  // Each offset makes the second component's mean over that group's contacts the group's
  // potential: phi_v = psi_v - mean_second(g) + V_g.
  double off[3] = {0.0, 0.0, 0.0};
  for (int g = 1; g <= 2; g++)
  {
    off[g] = read.V[0][g] - mean(second, g);
  }
  REQUIRE(std::abs(off[1] - off[2]) >= 0.1);
  double worst = 0.0;
  for (std::size_t v = second; v < psi.size(); v++)
  {
    worst = std::max(worst, std::abs(read.phi[0][v] - (psi[v] + off[1])));
  }
  const auto bars = WallSolveBars(wall, e_re, e_im, "R17 (b)");
  CHECK(worst <= bars.forward * MaxAbs(psi));
  std::printf("IDV2 P7M R17 (b): the second component offset by group 1 to %.2e (bar 100 "
              "eps cond1(K) of max |psi|); "
              "the two groups' offsets %.3f V apart\n",
              worst, std::abs(off[1] - off[2]));
}

TEST_CASE("IdentificationV2 Maxwell: the foot on the nearer sheet plane (P7M-R17 (c))",
          "[identificationv2][Serial]")
{
  // Design note 2.2 (b), rulings P7M-R5, R17: group 1 touches the wall on a far face at
  // z = 4.7, nearer the facing sheet zf = 4.8 than z0 = 0: each R2.3 segment runs to its
  // foot on zf; V_1 from the segments = the planted lift to 100 eps cond1(K). Mutation: the
  // foot always on z0.
  PlantedWall planted;
  planted.entry.groups = 2;
  const int base = AddGrid(planted, 10, 5, 0.0, 0.0, 0.0, 0.5, 0.94);
  MarkRow(planted, base, 10, 0, 0, 10, 0, kWallVertexSheet);
  MarkRow(planted, base, 10, 5, 3, 7, 1, kWallVertexFarFace);
  const auto &entry = planted.entry;
  const std::vector<double> planes = {0.0, 4.8};
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, planes);
  REQUIRE(wall.accepted);
  REQUIRE(wall.segment_vertex.size() == 5);
  for (std::size_t j = 0; j < 5; j++)
  {
    CHECK(std::abs(entry.X[3 * wall.segment_vertex[j] + 2] - 4.7) <= 1.0e-12);
    CHECK(wall.segment_foot[3 * j + 2] == 4.8);
  }
  const auto psi = Cubic(entry, 0);
  const auto e_re = MinusGradient(wall, psi);
  const std::vector<double> e_im(e_re.size(), 0.0), s_im(5, 0.0);
  std::vector<double> s_re(5);
  double reference = 0.0;
  for (std::size_t j = 0; j < 5; j++)
  {
    s_re[j] = psi[wall.segment_vertex[j]] - 0.9;
  }
  for (int i = 0; i <= 10; i++)
  {
    reference += psi[base + i] / 11.0;
  }
  const auto read = ReadMaxwellField(entry, wall, e_re, e_im, s_re, s_im, 1.0);
  const double lift = std::abs(read.V[0][1] - read.V[0][0] - (0.9 - reference));
  const auto bars = WallSolveBars(wall, e_re, e_im, "R17 (c)");
  CHECK(lift <= bars.forward * MaxAbs(psi));
  std::printf(
      "IDV2 P7M R17 (c): 5 feet on zf = 4.8 (the far face at 4.7); the lift against "
      "the planted %.2e (bar 100 eps cond1(K) of max |psi|)\n",
      lift);
}

TEST_CASE("IdentificationV2 Maxwell: the at-load refusals (P7M-R5)",
          "[identificationv2][Serial]")
{
  // Rulings P7M-R5, R14, R15, R19, R21: planted entries refused at load (reason STAMP, the
  // electrostatic core's), the failed condition named: (a) NO-SHEET-CONTACT, a component
  // with no SHEET contact; (b) NO-SHARED-GROUP, a component not anchored (its offset
  // undetermined); (c) no SHEET contact of group 0: no component anchored (the reader's
  // NO-SHEET-CONTACT refuses it first); (e) a flag that disagrees with the groups; (f) a
  // duplicated triangle; (g) an edge held by three triangles; (h) a SHEET vertex of group 0
  // in no triangle; (i) a triangle of zero area. (d) a group with no contact on the wall
  // (the reader's NO-CONTACT refuses it first) throws: a contract violation. Mutations: (b)
  // accepted; (f) - (h) accepted.
  struct Planted
  {
    PlantedWall wall;
    std::string reason;
  };
  std::vector<Planted> cases;
  cases.push_back({TwoComponentWall(2, 1, kWallVertexFarFace), "NO-SHEET-CONTACT"});
  cases.push_back({TwoComponentWall(3, 2, kWallVertexSheet), "NO-SHARED-GROUP"});
  cases.push_back({StandardWall(2), "NO-SHARED-GROUP"});
  for (int v = 0; v <= 3; v++)
  {
    cases.back().wall.sheet[v] = kWallVertexFarFace;
  }
  cases.push_back({StandardWall(2), "sheet flag"});
  cases.back().wall.sheet[20] = kWallVertexSheet;
  cases.push_back({StandardWall(2), "DUPLICATE-TRIANGLE"});
  auto &cells = cases.back().wall.entry.cells;
  cells.insert(cells.end(), {cells[3], cells[4], cells[5]});
  cases.push_back({StandardWall(2), "NON-MANIFOLD-EDGE"});
  cases.back().wall.entry.X.insert(cases.back().wall.entry.X.end(), {0.25, 1.0, 0.2});
  cases.back().wall.entry.group.push_back(-1);
  cases.back().wall.sheet.push_back(kWallVertexFree);
  cases.back().wall.entry.cells.insert(cases.back().wall.entry.cells.end(), {1, 11, 66});
  cases.push_back({StandardWall(2), "ORPHAN-VERTEX"});
  cases.back().wall.entry.X.insert(cases.back().wall.entry.X.end(), {-1.0, 0.0, 0.0});
  cases.back().wall.entry.group.push_back(0);
  cases.back().wall.sheet.push_back(kWallVertexSheet);
  cases.push_back({StandardWall(2), "triangle 0 has no area"});
  std::copy_n(std::vector<double>{0.25, 0.0, 0.0}.begin(), 3,
              &cases.back().wall.entry.X[33]);
  std::size_t refused = 0;
  for (const auto &item : cases)
  {
    const std::vector<double> planes = {0.0, 4.8};
    const auto wall = PrepareMaxwellWall(item.wall.entry, item.wall.sheet, planes);
    CAPTURE(item.reason, wall.refusal);
    CHECK_FALSE(wall.accepted);
    CHECK(wall.refusal.find(item.reason) != std::string::npos);
    CHECK(wall.edges.empty());
    CHECK(wall.factor.values.empty());
    CHECK_THROWS(ReadMaxwellField(item.wall.entry, wall, {}, {}, {}, {}, 1.0));
    refused +=
        (!wall.accepted && wall.refusal.find(item.reason) != std::string::npos) ? 1 : 0;
  }
  CHECK(refused == cases.size());
  auto unheld = StandardWall(2);
  unheld.entry.groups = 3;
  CHECK_THROWS_AS(PrepareMaxwellWall(unheld.entry, unheld.sheet, kOnePlane),
                  std::invalid_argument);
  CHECK(std::string(kStoredEntryRefusalReason) == "STAMP");
  const auto kept = AnchoredTwoComponentWall();
  CHECK(PrepareMaxwellWall(kept.entry, kept.sheet, kOnePlane).accepted);
  const auto far = TwoComponentWall(2, 1, kWallVertexSheet);
  CHECK(PrepareMaxwellWall(far.entry, far.sheet, kOnePlane, MaxwellAnchor::kSheetOrFarFace)
            .accepted);
  std::printf("IDV2 P7M REFUSALS: %zu of %zu planted entries refused at load with their "
              "reason named; a group with no contact throws (a contract violation)\n",
              refused, cases.size());
}

TEST_CASE("IdentificationV2 Maxwell: the anchor rule does not depend on the numbering",
          "[identificationv2][Serial]")
{
  // Rulings P7M-R14, R15, R21 (SCH-R29, the supervisor's toys of SCH-R30): every
  // permutation of each toy's components gives the same word under both settings of
  // MaxwellAnchor and, where read, the same lifts, phi - V_ref, spreads, reading, A_e and r
  // within 2 x 100 eps cond1(K) of the first numbering's (relative to their scales). The
  // toys: '|' between components, 'f' a FAR-FACE contact. Mutation: the anchoring groups
  // from the lowest-numbered component of group 0 only.
  const std::string read = "", apart = "NO-SHARED-GROUP";
  const std::vector<AnchorToy> toys = {
      {"0 | 0+1 | 1", 2, {{0}, {0, 1}, {1}}, {{}, {}, {}}, {read, read}},
      {"0 | 0 | 0+1 | 1", 2, {{0}, {0}, {0, 1}, {1}}, {{}, {}, {}, {}}, {read, read}},
      {"0+1 | 1+2 | 2", 3, {{0, 1}, {1, 2}, {2}}, {{}, {}, {}}, {apart, apart}},
      {"0 | 1", 2, {{0}, {1}}, {{}, {}}, {apart, apart}},
      {"0+1 | 2", 3, {{0, 1}, {2}}, {{}, {}}, {apart, apart}},
      {"0+1f | 1", 2, {{0}, {1}}, {{1}, {}}, {apart, read}},
      {"0+1f | 1+2 | 2", 3, {{0}, {1, 2}, {2}}, {{1}, {}, {}}, {apart, apart}},
      {"0+1f | 0+2 | 1", 3, {{0}, {0, 2}, {1}}, {{1}, {}, {}}, {apart, read}}};
  const MaxwellAnchor settings[2] = {MaxwellAnchor::kSheet, MaxwellAnchor::kSheetOrFarFace};
  const std::vector<double> planes = {0.0, 4.8};
  const double eps = std::numeric_limits<double>::epsilon();
  std::size_t numberings = 0, equal = 0;
  double worst = 0.0, worst_bar = 0.0;
  for (const auto &toy : toys)
  {
    for (int s = 0; s < 2; s++)
    {
      CAPTURE(toy.name, s);
      std::vector<int> order(toy.sheet.size());
      std::iota(order.begin(), order.end(), 0);
      std::vector<double> first_numbers;
      double bar = 0.0;
      do
      {
        std::vector<int> first;
        const auto planted = ToyWall(toy, order, first);
        const auto &entry = planted.entry;
        const auto wall = PrepareMaxwellWall(entry, planted.sheet, planes, settings[s]);
        const std::string word =
            wall.accepted ? read : wall.refusal.substr(0, wall.refusal.find(':'));
        CHECK(word == toy.word[s]);
        numberings++;
        equal += (word == toy.word[s]) ? 1 : 0;
        if (!wall.accepted || word != toy.word[s])
        {
          continue;
        }
        const auto psi = Cubic(entry, 0), chi = Cubic(entry, 1);
        const auto e_re = MinusGradient(wall, psi);
        auto e_im = MinusGradient(wall, chi);
        std::vector<double> s_re, s_im;
        for (const int v : wall.segment_vertex)
        {
          s_re.push_back(psi[v] - 0.9 - 0.1 * entry.group[v]);
          s_im.push_back(chi[v] - 0.2);
        }
        const auto got = ReadMaxwellField(entry, wall, e_re, e_im, s_re, s_im, 1.0);
        std::vector<double> numbers;
        for (int p = 0; p < 2; p++)
        {
          for (int g = 1; g < toy.groups; g++)
          {
            numbers.push_back(got.V[p][g] - got.V[p][0]);
          }
          for (std::size_t k = 0; k < order.size(); k++)
          {
            for (int i = 0; i < 20; i++)
            {
              numbers.push_back(got.phi[p][first[k] + i] - got.V[p][0]);
            }
          }
        }
        numbers.insert(numbers.end(), got.spread.begin(), got.spread.end());
        numbers.insert(numbers.end(), {got.reading, got.entry_amplitude, got.r});
        if (first_numbers.empty())
        {
          first_numbers = numbers;
          bar = 2.0 * 100.0 * eps * WallSolveScales(wall).cond;
          worst_bar = std::max(worst_bar, bar);
          continue;
        }
        double scale = 0.0, difference = 0.0;
        for (std::size_t i = 0; i < numbers.size(); i++)
        {
          scale = std::max(scale, std::abs(first_numbers[i]));
          difference = std::max(difference, std::abs(numbers[i] - first_numbers[i]));
        }
        CHECK(difference <= bar * scale);
        worst = std::max(worst, difference / scale);
      } while (std::next_permutation(order.begin(), order.end()));
    }
  }
  CHECK(equal == numberings);
  std::printf("IDV2 P7M RENUMBERING: %zu toys x 2 settings, %zu numberings: the word as "
              "expected on %zu; read: the largest difference %.1e of the numbers' scale "
              "(bar 2 x 100 eps cond1(K), at most %.1e)\n",
              toys.size(), numberings, equal, worst, worst_bar);
}

TEST_CASE(
    "IdentificationV2 Maxwell: the consistency reading over the field's A_max (K10, array "
    "part)",
    "[identificationv2][Serial]")
{
  // Design note 7.1, 9.2 K10 (ruling P7M-R6): (a) a planted 3 % departure at one SHEET
  // contact of group 1 -> ratio above 2 %, and a clean second field on the same wall below
  // 1e-12 (the core keeps nothing between fields); (b) a clean ONE-GROUP entry whose
  // contacts spread 5e-5 of the field's A_max: spread = 5e-5 to 1e-12 and ratio below 2 %.
  // The 2 % is the test's: no threshold acts in the core. Mutation: normalised per entry
  // (revision 1's max(A_e, 1e-3 A_max): trips (b)).
  const auto planted = StandardWall(2);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const std::vector<double> zero(wall.edge_owner.size(), 0.0);
  std::vector<double> psi(entry.group.size());
  for (std::size_t v = 0; v < psi.size(); v++)
  {
    psi[v] = (entry.group[v] < 0) ? 0.5 + 0.02 * entry.X[3 * v] : 1.0 * entry.group[v];
  }
  const auto clean = ReadMaxwellField(entry, wall, MinusGradient(wall, psi), zero,
                                      kNoSegments, kNoSegments, 1.0);
  psi[9] += 0.03;
  const double amplitude = 1.0 + 0.03 / 4.0;
  const auto departed = ReadMaxwellField(entry, wall, MinusGradient(wall, psi), zero,
                                         kNoSegments, kNoSegments, amplitude);
  CHECK(std::abs(departed.entry_amplitude - amplitude) <= 1.0e-12);
  CHECK(departed.ratio > 0.02);
  CHECK(std::abs(departed.ratio - 0.0225 / amplitude) <= 1.0e-12);
  CHECK(clean.ratio <= 1.0e-12);
  const auto one = StandardWall(1);
  const auto one_wall = PrepareMaxwellWall(one.entry, one.sheet, kOnePlane);
  REQUIRE(one_wall.accepted);
  std::vector<double> phi1(one.entry.group.size());
  for (std::size_t v = 0; v < phi1.size(); v++)
  {
    phi1[v] = (one.entry.group[v] < 0) ? 0.1 * std::sin(one.entry.X[3 * v]) : 0.3;
  }
  phi1[5] += 5.0e-5;
  const std::vector<double> one_zero(one_wall.edge_owner.size(), 0.0);
  const auto quiet = ReadMaxwellField(one.entry, one_wall, MinusGradient(one_wall, phi1),
                                      one_zero, kNoSegments, kNoSegments, 1.0);
  CHECK(quiet.entry_amplitude == 0.0);
  CHECK(std::abs(quiet.spread[0] - 5.0e-5) <= 1.0e-12);
  CHECK(quiet.ratio < 0.02);
  // Ruling P7M-R19: A_max normalises every entry's spread (the two-group entry's at twice
  // its A_e reads half); A_max = 0 (all conductors at one potential): no reading, the ratio
  // and the spreads 0, no throw. Mutation: the spread of a two-group entry over its A_e.
  const auto wide = ReadMaxwellField(entry, wall, MinusGradient(wall, psi), zero,
                                     kNoSegments, kNoSegments, 2.0 * amplitude);
  CHECK(departed.has_reading);
  CHECK(std::abs(departed.spread[1] * amplitude - 0.03) <= 1.0e-12);
  CHECK(std::abs(wide.spread[1] * 2.0 * amplitude - 0.03) <= 1.0e-12);
  const auto none =
      ReadMaxwellField(entry, wall, zero, zero, kNoSegments, kNoSegments, 0.0);
  CHECK_FALSE(none.has_reading);
  CHECK(none.ratio == 0.0);
  CHECK(none.spread == std::vector<double>(2, 0.0));
  std::printf(
      "IDV2 P7M K10: a 3 %% departure reads %.4f (above 0.02), the clean field %.2e; "
      "the one-group entry spread %.6e (planted 5e-5), ratio %.2e (below 0.02); the "
      "two-group spread x A_max %.6f, at twice A_max %.6f (planted 0.03 V); A_max = 0: "
      "%s\n",
      departed.ratio, clean.ratio, quiet.spread[0], quiet.ratio,
      departed.spread[1] * amplitude, wide.spread[1] * 2.0 * amplitude,
      none.has_reading ? "a reading" : "no reading");
}

TEST_CASE("IdentificationV2 Maxwell: e does not depend on the partials' arrival (E-ORDER)",
          "[identificationv2][Serial]")
{
  // Design note 2.4, 8.2, 16 E-ORDER: per segment 1-4 partials of mixed sizes and signs
  // (some with equal lowest t, as the two sides of a crack), shuffled six times: each e
  // bit-equal, and equal to the sum in the order of the lowest t. The test's power: the
  // same partials summed in their arrival order differ on some segment. Mutation: summed in
  // arrival order.
  const std::size_t segments = 300;
  std::uint64_t state = 5;
  std::vector<SegmentPartial> partials;
  for (std::size_t s = 0; s < segments; s++)
  {
    const int count = 1 + static_cast<int>(s % 4);
    for (int k = 0; k < count; k++)
    {
      const double t = (s % 7 == 0 && k == 1) ? 0.0 : static_cast<double>(k) / count;
      const double size = std::pow(10.0, 4.0 * Uniform(state));
      partials.push_back(
          {static_cast<int>(s), t, size * Uniform(state), size * Uniform(state)});
    }
  }
  std::vector<double> want_re(segments, 0.0), want_im(segments, 0.0);
  auto sorted = partials;
  std::sort(sorted.begin(), sorted.end(),
            [](const SegmentPartial &p, const SegmentPartial &q)
            {
              return std::tie(p.segment, p.t_low, p.re, p.im) <
                     std::tie(q.segment, q.t_low, q.re, q.im);
            });
  for (const auto &p : sorted)
  {
    want_re[p.segment] += p.re;
    want_im[p.segment] += p.im;
  }
  std::size_t equal = 0, arrival_differs = 0;
  for (int shuffle = 0; shuffle < 6; shuffle++)
  {
    for (std::size_t i = partials.size() - 1; i > 0; i--)
    {
      const auto j =
          static_cast<std::size_t>((0.5 + 0.5 * Uniform(state)) * (i + 1)) % (i + 1);
      std::swap(partials[i], partials[j]);
    }
    std::vector<double> re, im, arrival_re(segments, 0.0), arrival_im(segments, 0.0);
    AssembleSegmentIntegrals(segments, partials, re, im);
    for (const auto &p : partials)
    {
      arrival_re[p.segment] += p.re;
      arrival_im[p.segment] += p.im;
    }
    equal += (re == want_re && im == want_im) ? 1 : 0;
    for (std::size_t s = 0; s < segments; s++)
    {
      arrival_differs +=
          (arrival_re[s] != want_re[s] || arrival_im[s] != want_im[s]) ? 1 : 0;
    }
  }
  CHECK(equal == 6);
  CHECK(arrival_differs > 0);
  std::vector<double> re, im;
  const SegmentPartial outside[] = {{static_cast<int>(segments), 0.0, 1.0, 0.0}};
  CHECK_THROWS(AssembleSegmentIntegrals(segments, outside, re, im));
  std::printf(
      "IDV2 P7M E-ORDER: %zu of 6 shuffles bit-equal to the lowest-t order; arrival "
      "order differs on %zu segment sums\n",
      equal, arrival_differs);
}

TEST_CASE("IdentificationV2 Maxwell: the wall factor (FACTOR)",
          "[identificationv2][Serial]")
{
  // Design note 2.5, C-M3, 16 FACTOR: on a 20 x 8 cell wall with shuffled vertex ids, phi =
  // K^-1 b by the envelope Cholesky = a dense solve of the test's own P1 stiffness to 100
  // eps cond1(K) of its largest |phi|, 0 at the root; the factor's bandwidth within the
  // level-structure bound of its Cuthill-McKee start (2 W - 1, W the widest level), which
  // the stored order exceeds (the test's power). Mutation: natural order.
  PlantedWall planted;
  planted.entry.groups = 1;
  const int base = AddGrid(planted, 20, 8, 0.0, 0.0, 0.0, 0.3, 0.25);
  MarkRow(planted, base, 20, 0, 0, 20, 0, kWallVertexSheet);
  Relabel(planted, 3);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const std::size_t n = entry.group.size();
  REQUIRE(wall.root.size() == 1);
  const int root = wall.root[0];
  std::uint64_t state = 9;
  std::vector<double> b(n);
  for (auto &x : b)
  {
    x = Uniform(state);
  }
  const auto phi = SolveWallFactor(wall.factor, b);
  const auto K = DenseStiffness(entry);
  std::vector<double> A, rhs;
  for (std::size_t i = 0; i < n; i++)
  {
    for (std::size_t j = 0; j < n && static_cast<int>(i) != root; j++)
    {
      if (static_cast<int>(j) != root)
      {
        A.push_back(K[i * n + j]);
      }
    }
    if (static_cast<int>(i) != root)
    {
      rhs.push_back(b[i]);
    }
  }
  const auto x = DenseSolve(A, rhs);
  double worst = 0.0, scale = 0.0;
  for (std::size_t v = 0, k = 0; v < n; v++)
  {
    const double want = (static_cast<int>(v) == root) ? 0.0 : x[k++];
    worst = std::max(worst, std::abs(phi[v] - want));
    scale = std::max(scale, std::abs(want));
  }
  CHECK(phi[root] == 0.0);
  // Ruling P7M-R18 (3): the backward error ||K phi - b|| / (||K|| ||phi|| + ||b||) over the
  // free rows <= 1e-14; the forward error against the dense solve <= 100 eps cond1(K).
  const auto scales = WallSolveScales(wall);
  const auto Kphi = WallStiffnessProduct(wall, phi);
  double residual = 0.0, size_b = 0.0, size_phi = 0.0;
  for (std::size_t v = 0; v < n; v++)
  {
    const bool free = static_cast<int>(v) != root;
    residual = std::max(residual, free ? std::abs(Kphi[v] - b[v]) : 0.0);
    size_b = std::max(size_b, free ? std::abs(b[v]) : 0.0);
    size_phi = std::max(size_phi, std::abs(phi[v]));
  }
  const double backward = residual / (scales.norm * size_phi + size_b);
  const double forward = 100.0 * std::numeric_limits<double>::epsilon() * scales.cond;
  CHECK(backward <= 1.0e-14);
  CHECK(worst <= forward * scale);
  std::printf("IDV2 P7M SOLVE FACTOR: backward error %.1e (bar 1e-14); cond1(K) %.2e, the "
              "forward bar 100 eps cond1(K) = %.1e\n",
              backward, scales.cond, forward);
  std::vector<std::vector<int>> adjacency(n);
  int natural = 0;
  for (std::size_t i = 0; i < wall.edge_owner.size(); i++)
  {
    const int a = wall.edges[2 * i], c = wall.edges[2 * i + 1];
    if (a != root && c != root)
    {
      adjacency[a].push_back(c);
      adjacency[c].push_back(a);
      natural = std::max(natural, std::abs((a - (a > root)) - (c - (c > root))));
    }
  }
  std::vector<int> level(n, -1), width;
  std::vector<int> queue = {wall.factor.order.back()};
  level[queue[0]] = 0;
  for (std::size_t i = 0; i < queue.size(); i++)
  {
    const int v = queue[i];
    width.resize(std::max<std::size_t>(width.size(), level[v] + 1), 0);
    width[level[v]]++;
    for (const int w : adjacency[v])
    {
      if (level[w] < 0)
      {
        level[w] = level[v] + 1;
        queue.push_back(w);
      }
    }
  }
  REQUIRE(queue.size() == n - 1);
  const int W = *std::max_element(width.begin(), width.end());
  int bandwidth = 0;
  std::size_t envelope = 0;
  for (std::size_t i = 0; i < wall.factor.order.size(); i++)
  {
    bandwidth = std::max(bandwidth, static_cast<int>(i) - wall.factor.first[i]);
    envelope += i - static_cast<std::size_t>(wall.factor.first[i]);
  }
  CHECK(wall.factor.order.size() == n - 1);
  CHECK(bandwidth <= 2 * W - 1);
  CHECK(natural > 2 * W - 1);
  std::printf("IDV2 P7M FACTOR: |phi - dense| / max %.2e (bar 100 eps cond1(K)); bandwidth "
              "%d within the "
              "RCM bound 2 W - 1 = %d (natural order %d); envelope %zu entries for %zu "
              "unknowns\n",
              worst / scale, bandwidth, 2 * W - 1, natural, envelope, n - 1);
}

TEST_CASE("IdentificationV2 Maxwell against the offline reference on stored walls (MX-M)",
          "[identificationv2][Serial]")
{
  // The lane's export (idv2-p7m1 bin/p7m_reference_export.py): per stored wall and field
  // the wall, its groups and sheet flag, the offline edge and R2.3 segment integrals (the
  // eigenmode lane's marcher on its Float32 crop, x the record's scale: binary64 inputs)
  // and the offline numbers on them: phi (the record's, less V_ref), the lifts, the parts'
  // r and closure (the record), MX-M's reading and A_e, and the spread, r and Im share by
  // the lane's NumPy. The bars were set before the numbers were read (the lane's NOTES N3);
  // the closure's and the solve's are as ruled in P7M-R18.
  const char *dir = std::getenv("PALACE_IDV2_P7M_REFERENCE");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_P7M_REFERENCE to the lane's export directory to run it");
  }
  const auto values = [](const std::map<std::string, npy::NpyArray> &z, const char *name)
  { return npy::Float64Values(z.at(name)); };
  std::size_t files = 0;
  double worst[9] = {};
  std::vector<fs::path> paths;
  for (const auto &item : fs::directory_iterator(dir))
  {
    paths.push_back(item.path());
  }
  std::sort(paths.begin(), paths.end());
  for (const auto &path : paths)
  {
    CAPTURE(path.string());
    const auto z = npy::ReadNpz(path);
    StoredEntry entry;
    entry.X = values(z, "X");
    for (const double x : values(z, "T"))
    {
      entry.cells.push_back(static_cast<int>(x));
    }
    for (const double x : values(z, "group"))
    {
      entry.group.push_back(static_cast<int>(x));
    }
    entry.groups = static_cast<int>(values(z, "groups")[0]);
    std::vector<std::uint8_t> sheet;
    for (const double x : values(z, "sheet"))
    {
      sheet.push_back(static_cast<std::uint8_t>(x));
    }
    // Ruling P7M-R21: a wall the order-free rule refuses (B1P30-L1 w0006: its group-1
    // conductor touches the first component on its far face only) is refused
    // NO-SHARED-GROUP under kSheet; the offline numbers are its far-face reading, compared
    // under kSheetOrFarFace.
    const auto sheet_only =
        PrepareMaxwellWall(entry, sheet, values(z, "planes"), MaxwellAnchor::kSheet);
    CHECK(sheet_only.refusal.rfind(sheet_only.accepted ? "" : "NO-SHARED-GROUP", 0) == 0);
    const auto wall = sheet_only.accepted
                          ? sheet_only
                          : PrepareMaxwellWall(entry, sheet, values(z, "planes"),
                                               MaxwellAnchor::kSheetOrFarFace);
    CAPTURE(wall.refusal);
    REQUIRE(wall.accepted);
    // Ruling P7M-R16: K1 on the stored wall (the review read 3.4e-10 / 4.8e-12 / 5.9e-10 on
    // w0006 / w0000 / w0022 with p7-8a's metric form).
    const double k1 = SparseK1(entry, wall);
    CHECK(k1 <= 1.0e-14);
    std::printf("IDV2 P7M REFERENCE %s: K1 |K - P1 stiffness| / max %.2e (bar 1e-14)\n",
                path.filename().string().c_str(), k1);
    std::vector<double> edges(wall.edges.begin(), wall.edges.end());
    CHECK(edges == values(z, "edges"));
    const auto far = values(z, "far_vertex"), far_re = values(z, "far_re"),
               far_im = values(z, "far_im");
    std::vector<double> s_re, s_im;
    for (const int v : wall.segment_vertex)
    {
      const auto at = std::find(far.begin(), far.end(), static_cast<double>(v));
      REQUIRE(at != far.end());
      s_re.push_back(far_re[at - far.begin()]);
      s_im.push_back(far_im[at - far.begin()]);
    }
    const double A_max = values(z, "A_max")[0];
    const auto read = ReadMaxwellField(entry, wall, values(z, "e_re"), values(z, "e_im"),
                                       s_re, s_im, A_max);
    const auto relative = [](const std::vector<double> &a, const std::vector<double> &b)
    {
      double d = 0.0, s = 0.0;
      for (std::size_t i = 0; i < a.size(); i++)
      {
        d = std::max(d, std::abs(a[i] - b[i]));
        s = std::max(s, std::abs(b[i]));
      }
      return (s > 0.0) ? d / s : d;
    };
    double d[9] = {};
    const char *phi_name[2] = {"phi_re", "phi_im"};
    for (int p = 0; p < 2; p++)
    {
      std::vector<double> gauged(read.phi[p]);
      for (auto &x : gauged)
      {
        x -= read.V[p][0];
      }
      d[0] = std::max(d[0], relative(gauged, values(z, phi_name[p])));
    }
    const auto alpha = values(z, "alpha");
    for (int g = 1; g < entry.groups; g++)
    {
      d[1] =
          std::max(d[1], std::hypot(read.V[0][g] - read.V[0][0] - alpha[2 * (g - 1)],
                                    read.V[1][g] - read.V[1][0] - alpha[2 * (g - 1) + 1]) /
                             read.entry_amplitude);
    }
    // The export's spread is the lane's W4 form (over A_e when G > 1): taken to A_max, the
    // normaliser of every entry (ruling P7M-R19).
    const double to_max = (entry.groups > 1) ? values(z, "A_e")[0] / A_max : 1.0;
    for (int g = 0; g < entry.groups; g++)
    {
      d[2] = std::max(d[2], std::abs(read.spread[g] - values(z, "spread")[g] * to_max));
    }
    const auto r_part = values(z, "r_part"), closure = values(z, "closure");
    d[3] = std::abs(read.r - values(z, "r")[0]);
    // Ruling P7M-R18 (1): the closure is the ratio ||c|| / S against the cancelling sums'
    // absolute terms S, the same S on both sides: |d closure| <= ||dc|| / S, bar 1e-14.
    double closure_relative = 0.0;
    for (int p = 0; p < 2; p++)
    {
      d[8] = std::max(d[8], std::abs(read.r_part[p] - r_part[p]));
      d[4] = std::max(d[4], std::abs(read.closure[p] - closure[p]));
      closure_relative =
          std::max(closure_relative, (closure[p] > 0.0)
                                         ? std::abs(read.closure[p] / closure[p] - 1.0)
                                         : std::abs(read.closure[p]));
    }
    d[5] = std::abs(read.imaginary_share - values(z, "share")[0]);
    d[6] = std::abs(read.ratio - values(z, "reading")[0] / A_max);
    const double A_e = values(z, "A_e")[0];
    d[7] = (A_e > 0.0) ? std::abs(read.entry_amplitude / A_e - 1.0) : read.entry_amplitude;
    // Ruling P7M-R18 (3): the solve's backward error <= 1e-14 and its forward error (phi;
    // the lifts, over A_e) <= 100 eps cond1(K), against the record's SuperLU solution.
    const auto bars = WallSolveBars(wall, values(z, "e_re"), values(z, "e_im"),
                                    path.filename().string().c_str());
    const double bar[9] = {bars.forward, bars.forward, 1e-9, 1e-9, 1e-14,
                           1e-12,        1e-9,         1e-9, 1e-9};
    for (int k = 0; k < 9; k++)
    {
      CAPTURE(k, d[k]);
      CHECK(d[k] <= bar[k]);
      worst[k] = std::max(worst[k], d[k]);
    }
    std::printf(
        "IDV2 P7M REFERENCE %s%s: phi %.1e, alpha %.1e, spread %.1e, r %.1e (parts "
        "%.1e), closure %.1e (relative %.1e), Im share %.1e, ratio %.1e, A_e %.1e; r %.3e, "
        "ratio %.3e\n",
        path.filename().string().c_str(),
        sheet_only.accepted ? "" : " (NO-SHARED-GROUP under kSheet; kSheetOrFarFace)", d[0],
        d[1], d[2], d[3], d[8], d[4], closure_relative, d[5], d[6], d[7], read.r,
        read.ratio);
    files++;
  }
  CHECK(files > 0);
  std::printf(
      "IDV2 P7M REFERENCE: %zu walls x fields; largest differences: phi %.1e, alpha "
      "%.1e, spread %.1e, r %.1e (parts %.1e), closure %.1e, Im share %.1e, ratio "
      "%.1e, A_e %.1e\n",
      files, worst[0], worst[1], worst[2], worst[3], worst[8], worst[4], worst[5], worst[6],
      worst[7]);
}

TEST_CASE("IdentificationV2 Maxwell: the anchor rule on the stored walls (P7M-R15)",
          "[identificationv2][Serial]")
{
  // The lane's export (idv2-p7m1 bin/p7m1_anchor_walls.py): the Maxwell lane's 176 stored
  // walls and the schema lane's 133 round-6 entries, each with the reference tool's word
  // (idv2-schema tools/schema2.py check_wall, 'maxwell': the order-free rule of SCH-R29 =
  // kSheet) and the far-face clause's (kSheetOrFarFace, the lane's script): the load's word
  // equals both on every wall.
  const char *dir = std::getenv("PALACE_IDV2_P7M_WALLS");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_P7M_WALLS to the lane's wall export directory to run it");
  }
  const char *words[3] = {"READ", "NO-SHEET-CONTACT", "NO-SHARED-GROUP"};
  std::vector<fs::path> paths;
  for (const auto &item : fs::directory_iterator(dir))
  {
    paths.push_back(item.path());
  }
  std::sort(paths.begin(), paths.end());
  std::size_t equal[2] = {0, 0}, refused[2] = {0, 0};
  for (const auto &path : paths)
  {
    CAPTURE(path.string());
    const auto z = npy::ReadNpz(path);
    const auto values = [&](const char *name) { return npy::Float64Values(z.at(name)); };
    StoredEntry entry;
    entry.X = values("X");
    entry.groups = static_cast<int>(values("groups")[0]);
    for (const double x : values("T"))
    {
      entry.cells.push_back(static_cast<int>(x));
    }
    for (const double x : values("group"))
    {
      entry.group.push_back(static_cast<int>(x));
    }
    std::vector<std::uint8_t> sheet;
    for (const double x : values("sheet"))
    {
      sheet.push_back(static_cast<std::uint8_t>(x));
    }
    const MaxwellAnchor settings[2] = {MaxwellAnchor::kSheet,
                                       MaxwellAnchor::kSheetOrFarFace};
    const char *expected[2] = {"word", "word_far"};
    for (int s = 0; s < 2; s++)
    {
      const auto wall = PrepareMaxwellWall(entry, sheet, values("planes"), settings[s]);
      const std::string word =
          wall.accepted ? "READ" : wall.refusal.substr(0, wall.refusal.find(':'));
      const std::string want = words[static_cast<int>(values(expected[s])[0])];
      CAPTURE(s, wall.refusal);
      CHECK(word == want);
      equal[s] += (word == want) ? 1 : 0;
      refused[s] += wall.accepted ? 0 : 1;
    }
  }
  CHECK(paths.size() > 0);
  CHECK(equal[0] == paths.size());
  CHECK(equal[1] == paths.size());
  std::printf("IDV2 P7M ANCHOR WALLS: %zu stored walls; the load's word = the reference "
              "tool's on %zu (kSheet; %zu refused), = the far-face clause's on %zu "
              "(kSheetOrFarFace; %zu refused)\n",
              paths.size(), equal[0], refused[0], equal[1], refused[1]);
}

TEST_CASE("IdentificationV2 Maxwell: the median form = the electrostatic 7-point form on a "
          "gradient (K6)",
          "[identificationv2][Serial]")
{
  // Design note 3.3 (a), 9.2 K6 (ruling P7M-R1; commit p7-8d): a planted degree-5 V on a
  // two-group wall with a drive basis; its edge integrals and its stretches' (V(start) -
  // V(end), each stretch in two halves as by two cell ranks) through the Maxwell core and
  // the median form give a = the electrostatic form (ii) (the test's own 7-point load of V,
  // the contacts at the mean of V over each group's SHEET contacts) to 1e-12, both parts
  // (Im = -0.6 Re). Mutation: the stations' parameters swapped.
  auto planted = StandardWall(2);
  AddBasis(planted, 6);
  const auto &entry = planted.entry;
  const auto prepared = PrepareStoredEntry(entry);
  REQUIRE(prepared.accepted);
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const LineIntegral re = [](const double *p, const double *q)
  { return Quintic(p) - Quintic(q); };
  const LineIntegral im = [](const double *p, const double *q)
  { return -0.6 * (Quintic(p) - Quintic(q)); };
  const auto read =
      ReadMaxwellField(entry, wall, EdgeIntegrals(entry, wall, re),
                       EdgeIntegrals(entry, wall, im), kNoSegments, kNoSegments, 1.0);
  std::vector<double> b[2];
  MedianLoad(entry, wall, read, PlantedMedianLoads(entry, wall, re, im), b);
  const auto es = RuleLoad(entry,
                           [&entry](std::size_t t, int k, int p)
                           {
                             double P[4][3];
                             MedianPoints(entry, t, k, P);
                             return Quintic(P[p]);
                           });
  std::vector<double> c(2, 0.0);
  for (int g = 0; g < 2; g++)
  {
    for (const int v : wall.sheet_contacts[g])
    {
      c[g] += Quintic(&entry.X[3 * v]) / static_cast<double>(wall.sheet_contacts[g].size());
    }
  }
  double worst = 0.0;
  for (int p = 0; p < 2; p++)
  {
    const double scale = (p == 0) ? 1.0 : -0.6;
    std::vector<double> es_p(es), c_p(c);
    std::transform(es.begin(), es.end(), es_p.begin(),
                   [scale](double x) { return scale * x; });
    std::transform(c.begin(), c.end(), c_p.begin(),
                   [scale](double x) { return scale * x; });
    const auto a_m2 = ProjectWallLoad(entry, prepared, b[p], read.V[p]);
    const auto a_es = ProjectWallLoad(entry, prepared, es_p, c_p);
    double d = 0.0, s = 0.0;
    for (std::size_t r = 0; r < a_es.size(); r++)
    {
      d = std::max(d, std::abs(a_m2[r] - a_es[r]));
      s = std::max(s, std::abs(a_es[r]));
    }
    worst = std::max(worst, d / s);
  }
  CHECK(worst <= 1.0e-12);
  std::printf("IDV2 P7M K6: |a(median form) - a(ES 7-point form)| / max %.2e (bar 1e-12)\n",
              worst);
}

TEST_CASE("IdentificationV2 Maxwell: the median form off a gradient (K3-M2, array part)",
          "[identificationv2][Serial]")
{
  // Design note 3.3 (b), 9.2 K3-M2 (MINOR-5; p7-8d): E = -grad V + an O(1) in-plane
  // rotation (linear: every line integral exact by the midpoint rule). The median form's
  // load = the test's own 7-point load of g = phi(v_k) - the integral of E straight from
  // v_k to each rule point, to 1e-12; printed: r, and the rotation's move of a under the
  // median form and under the nodal form (b = M phi). Mutation: the median integrals not
  // read (the nodal load M phi).
  auto planted = StandardWall(2);
  AddBasis(planted, 6);
  const auto &entry = planted.entry;
  const auto prepared = PrepareStoredEntry(entry);
  REQUIRE(prepared.accepted);
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const double omega = 0.5;
  const LineIntegral field = [omega](const double *p, const double *q)
  { return Quintic(p) - Quintic(q) + Rotation(p, q, omega); };
  const LineIntegral none = [](const double *, const double *) { return 0.0; };
  const auto e = EdgeIntegrals(entry, wall, field);
  const std::vector<double> zero(e.size(), 0.0);
  const auto read = ReadMaxwellField(entry, wall, e, zero, kNoSegments, kNoSegments, 1.0);
  std::vector<double> b[2];
  MedianLoad(entry, wall, read, PlantedMedianLoads(entry, wall, field, none), b);
  const auto direct =
      RuleLoad(entry,
               [&](std::size_t t, int k, int p)
               {
                 double P[4][3];
                 MedianPoints(entry, t, k, P);
                 return read.phi[0][entry.cells[3 * t + k]] - field(P[0], P[p]);
               });
  double d = 0.0, s = 0.0;
  for (std::size_t v = 0; v < direct.size(); v++)
  {
    d = std::max(d, std::abs(b[0][v] - direct[v]));
    s = std::max(s, std::abs(direct[v]));
  }
  CHECK(d <= 1.0e-12 * s);
  const LineIntegral gradient = [](const double *p, const double *q)
  { return Quintic(p) - Quintic(q); };
  const auto plain = ReadMaxwellField(entry, wall, EdgeIntegrals(entry, wall, gradient),
                                      zero, kNoSegments, kNoSegments, 1.0);
  std::vector<double> c[2];
  MedianLoad(entry, wall, plain, PlantedMedianLoads(entry, wall, gradient, none), c);
  const auto move = [](const std::vector<double> &x, const std::vector<double> &y)
  {
    double dd = 0.0, ss = 0.0;
    for (std::size_t r = 0; r < x.size(); r++)
    {
      dd = std::max(dd, std::abs(x[r] - y[r]));
      ss = std::max(ss, std::abs(y[r]));
    }
    return dd / ss;
  };
  const auto a_m2 = ProjectWallLoad(entry, prepared, b[0], read.V[0]);
  const auto a_m2_plain = ProjectWallLoad(entry, prepared, c[0], plain.V[0]);
  const auto a_m1 =
      ProjectWallLoad(entry, prepared, WallMassProduct(entry, read.phi[0]), read.V[0]);
  const auto a_m1_plain =
      ProjectWallLoad(entry, prepared, WallMassProduct(entry, plain.phi[0]), plain.V[0]);
  std::printf(
      "IDV2 P7M K3-M2: the median load against the direct 7-point load of the planted "
      "field %.2e (bar 1e-12); r %.3e; the rotation moves a by %.3e (median form) and "
      "%.3e (nodal form) of the gradient's\n",
      d / s, read.r, move(a_m2, a_m2_plain), move(a_m1, a_m1_plain));
}

TEST_CASE("IdentificationV2 Maxwell: the contacts fixed at the SHEET potentials (K9)",
          "[identificationv2][Serial]")
{
  // Design note 2.7, 9.2 K9 (MAJOR-2; p7-8d): group 1's FAR-FACE contacts read 1.1 V, 0.1
  // V/V off its SHEET contacts' 1 V (group 0 at 0 V; a P1 potential): the lift = 1 V to
  // 1e-12 (the SHEET mean) and the median form's a = the planted projection (the test's own
  // 7-point load of the potential, the contacts fixed at 0 and 1 V) to 1e-12. Mutation: V_k
  // the mean over every contact of the group.
  auto planted = StandardWall(2);
  MarkRow(planted, 0, 10, 1, 8, 10, 1, kWallVertexFarFace);
  AddBasis(planted, 6);
  const auto &entry = planted.entry;
  const auto prepared = PrepareStoredEntry(entry);
  REQUIRE(prepared.accepted);
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  std::vector<double> V(entry.group.size());
  for (std::size_t v = 0; v < V.size(); v++)
  {
    const int g = entry.group[v];
    V[v] = (g < 0) ? 0.2 + 0.05 * entry.X[3 * v]
                   : (g == 0 ? 0.0 : (planted.sheet[v] == kWallVertexSheet ? 1.0 : 1.1));
  }
  const auto Vh = [&](std::size_t t, int k, int p)
  {
    const double own[4] = {1.0, kRuleOrbitB, 1.0 / 3.0, kRuleOrbitA};
    const double other = (p == 2) ? 1.0 / 3.0 : 0.5 * (1.0 - own[p]);
    const int *T = &entry.cells[3 * t];
    return own[p] * V[T[k]] + other * (V[T[(k + 1) % 3]] + V[T[(k + 2) % 3]]);
  };
  std::vector<double> e(wall.edge_owner.size()), zero(e.size(), 0.0);
  for (std::size_t i = 0; i < e.size(); i++)
  {
    e[i] = V[wall.edges[2 * i]] - V[wall.edges[2 * i + 1]];
  }
  const auto read = ReadMaxwellField(entry, wall, e, zero, kNoSegments, kNoSegments, 1.0);
  std::vector<TriangleMedianLoad> loads;
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    std::vector<MedianPartial> partials;
    for (int k = 0; k < 3; k++)
    {
      for (int j = 0; j < 3; j++)
      {
        partials.push_back({static_cast<int>(t), k, j, Vh(t, k, j) - Vh(t, k, j + 1), 0.0});
      }
    }
    TriangleMedianLoad load;
    load.triangle = static_cast<int>(t);
    const auto l = TriangleMedianLoads(wall, load.triangle, partials);
    std::copy(l.begin(), l.end(), load.load);
    loads.push_back(load);
  }
  std::vector<double> b[2];
  MedianLoad(entry, wall, read, loads, b);
  const auto planted_b = RuleLoad(entry, Vh);
  const std::vector<double> fixed = {0.0, 1.0};
  const auto a_planted = ProjectWallLoad(entry, prepared, planted_b, fixed);
  const auto a = ProjectWallLoad(entry, prepared, b[0], read.V[0]);
  double d = 0.0, s = 0.0;
  for (std::size_t r = 0; r < a.size(); r++)
  {
    d = std::max(d, std::abs(a[r] - a_planted[r]));
    s = std::max(s, std::abs(a_planted[r]));
  }
  const double lift = read.V[0][1] - read.V[0][0];
  CHECK(std::abs(lift - 1.0) <= 1.0e-12);
  CHECK(d <= 1.0e-12 * s);
  std::printf(
      "IDV2 P7M K9: the lift %.15f V (planted 1, the far face at 1.1); |a - the planted "
      "a| / max %.2e (bar 1e-12)\n",
      lift, d / s);
}

TEST_CASE("IdentificationV2 Maxwell: the energies of both parts (K2, K2b energy parts)",
          "[identificationv2][Serial]")
{
  // Design note 2.7, 9.2 K2, K2b (ruling P7M-R4; p7-8d): through the median form and the
  // electrostatic core, E = a_r^T Q a_r + a_i^T Q a_i: (K2) a gradient times exp(0.7 i) has
  // the real field's energy to 1e-13; (K2b) two independent gradients have the sum of their
  // energies to 1e-13, invariant under (Re, Im) -> exp(i theta) (Re, Im) to 1e-13.
  // Mutations: the Im part dropped (x cos^2 0.7 = 0.585); a cross term 2 a_r^T Q a_i added.
  auto planted = StandardWall(2);
  AddBasis(planted, 6);
  const auto &entry = planted.entry;
  const auto prepared = PrepareStoredEntry(entry);
  REQUIRE(prepared.accepted);
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  const std::vector<int> owned = {0};
  const auto energy = [&](const LineIntegral &re, const LineIntegral &im)
  {
    const auto read =
        ReadMaxwellField(entry, wall, EdgeIntegrals(entry, wall, re),
                         EdgeIntegrals(entry, wall, im), kNoSegments, kNoSegments, 1.0);
    std::vector<double> b[2];
    MedianLoad(entry, wall, read, PlantedMedianLoads(entry, wall, re, im), b);
    const auto a_re = ProjectWallLoad(entry, prepared, b[0], read.V[0]);
    const auto a_im = ProjectWallLoad(entry, prepared, b[1], read.V[1]);
    return MaxwellSlotEnergies(entry, a_re, a_im, owned).at(0).energy;
  };
  const auto second = [](const double *x)
  { return 0.1 - 0.2 * x[2] + 0.05 * x[0] * x[2] + 0.01 * x[0] * x[0] * x[0]; };
  const auto scaled = [](auto f, double c) -> LineIntegral
  { return [f, c](const double *p, const double *q) { return c * (f(p) - f(q)); }; };
  const auto mixed = [](auto f, auto g, double c, double s) -> LineIntegral
  {
    return [f, g, c, s](const double *p, const double *q)
    { return c * (f(p) - f(q)) + s * (g(p) - g(q)); };
  };
  const LineIntegral none = [](const double *, const double *) { return 0.0; };
  const double real = energy(scaled(Quintic, 1.0), none);
  const double phased =
      energy(scaled(Quintic, std::cos(0.7)), scaled(Quintic, std::sin(0.7)));
  const double e1 = real, e2 = energy(scaled(second, 1.0), none);
  const double both = energy(scaled(Quintic, 1.0), scaled(second, 1.0));
  double rotation = 0.0;
  for (const double theta : {0.4, 1.3, 2.9})
  {
    const double c = std::cos(theta), s = std::sin(theta);
    rotation = std::max(rotation, std::abs(energy(mixed(Quintic, second, c, -s),
                                                  mixed(Quintic, second, s, c)) /
                                               both -
                                           1.0));
  }
  CHECK(std::abs(phased / real - 1.0) <= 1.0e-13);
  CHECK(std::abs(both / (e1 + e2) - 1.0) <= 1.0e-13);
  CHECK(rotation <= 1.0e-13);
  std::printf("IDV2 P7M K2/K2b ENERGY: phased / real - 1 %.2e, both / (E1 + E2) - 1 %.2e, "
              "under rotation %.2e (bars 1e-13)\n",
              phased / real - 1.0, both / (e1 + e2) - 1.0, rotation);
}

TEST_CASE("IdentificationV2 Maxwell: the median form's station split and weights at load",
          "[identificationv2][Serial]")
{
  // Design note 2.2 (c), 3.3 (c) (p7-8d): on every triangle and median the stations lie at
  // b_k = v_k + s_b (a_k - v_k) and the centroid at s_c (s_b 0.2155, s_c 0.7090) to 1e-15
  // of the wall; each stretch's midpoint falls in its stretch; the weights at load sum to
  // |T| (the rule's weights sum to 1) and M~ 1 = the P1 mass row sums, to 1e-15 relative;
  // the rule's constants are their closed forms rounded to binary64 (ruling P7M-R18 (2)).
  const long double root15 = std::sqrt(15.0L);
  CHECK(kRuleOrbitA == static_cast<double>((9.0L - 2.0L * root15) / 21.0L));
  CHECK(kRuleOrbitB == static_cast<double>((9.0L + 2.0L * root15) / 21.0L));
  CHECK(kRuleWeightA == static_cast<double>((155.0L + root15) / 1200.0L));
  CHECK(kRuleWeightB == static_cast<double>((155.0L - root15) / 1200.0L));
  CHECK(kRuleWeightCentroid == static_cast<double>(9.0L / 40.0L));
  const auto planted = StandardWall(2);
  const auto &entry = planted.entry;
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, kOnePlane);
  REQUIRE(wall.accepted);
  REQUIRE(wall.median_weights.size() == 9 * entry.cells.size());
  double worst = 0.0, sum_error = 0.0;
  std::vector<double> ones(entry.group.size(), 1.0), row(entry.group.size(), 0.0);
  for (std::size_t t = 0; t < entry.cells.size() / 3; t++)
  {
    double g[3][3], total = 0.0;
    const double area = Gradients(entry, t, g);
    for (int k = 0; k < 3; k++)
    {
      double P[4][3];
      MedianPoints(entry, t, k, P);
      const double s[2] = {kMedianStationB, kMedianStationCentroid};
      for (int x = 0; x < 3; x++)
      {
        for (int j = 0; j < 2; j++)
        {
          worst =
              std::max(worst, std::abs(P[0][x] + s[j] * (P[3][x] - P[0][x]) - P[j + 1][x]));
        }
      }
      for (int i = 0; i < 3; i++)
      {
        total += wall.median_weights[27 * t + 9 * k + i];
        row[entry.cells[3 * t + i]] += wall.median_weights[27 * t + 9 * k + i];
      }
    }
    sum_error = std::max(sum_error, std::abs(total / area - 1.0));
  }
  const auto mass = WallMassProduct(entry, ones);
  double row_error = 0.0;
  for (std::size_t v = 0; v < row.size(); v++)
  {
    row_error = std::max(row_error, std::abs(row[v] / mass[v] - 1.0));
  }
  CHECK(worst <= 1.0e-15 * 5.0);
  CHECK(sum_error <= 1.0e-15);
  CHECK(row_error <= 1.0e-15);
  const double s_b = kMedianStationB, s_c = kMedianStationCentroid;
  CHECK(MedianStretch(0.5 * s_b) == 0);
  CHECK(MedianStretch(0.5 * (s_b + s_c)) == 1);
  CHECK(MedianStretch(0.5 * (s_c + 1.0)) == 2);
  std::printf(
      "IDV2 P7M STATIONS: s_b %.6f, s_c %.6f; the stations off the median %.2e um; the "
      "weights' sum / |T| - 1 %.2e; M~ 1 / M 1 - 1 %.2e\n",
      s_b, s_c, worst, sum_error, row_error);
}
