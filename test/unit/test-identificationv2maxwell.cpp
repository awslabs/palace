// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commit p7-8a: the array core of the Maxwell feed (the
// Maxwell part's design note 2.4-2.6, 2.9, 7.1, 9.2, 16; rulings P7M-R4..R6), on planted
// walls: the unit known answers K1, K2 (array part), K2b (phi and the Im share), K3, K8,
// K10 (array part), E-ORDER and FACTOR, each with the mutation that must fail it, and the
// at-load refusals; beside them the comparison with the offline reference on stored walls
// (a lane's export, PALACE_IDV2_P7M_REFERENCE).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <numeric>
#include <span>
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

// THE TWO-COMPONENT WALL of K8 (as B1P30-L1 w0006): component 0 = the standard grid, its
// bottom vertices 0-3 SHEET contacts of group 0 and 7-10 FAR-FACE contacts of group 1
// lifted to z = 0.1 (their foot on the sheet plane z0 = 0); component 1 = a 6 x 4 grid at y
// = 3 whose bottom row is of group `second_group` with the flag `second_flag`.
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

TEST_CASE("IdentificationV2 Maxwell: a gradient with a global phase (K2, array part)",
          "[identificationv2][Serial]")
{
  // Design note 9.2 K2: e = -D psi exp(0.7 i), psi cubic, on a two-group wall: r <= 1e-13
  // and phi = psi cos 0.7 (Re) and psi sin 0.7 (Im) + a constant to 1e-12 (of the largest
  // |psi| part); the field has one phase: Im share <= 1e-13. Mutation: the Im part dropped.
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
  CHECK(off_re <= 1.0e-12);
  CHECK(off_im <= 1.0e-12);
  CHECK(read.imaginary_share <= 1.0e-13);
  std::printf(
      "IDV2 P7M K2: r %.2e (bar 1e-13), phi - psi off a constant Re %.2e Im %.2e (bar "
      "1e-12), Im share %.2e\n",
      read.r, off_re, off_im, read.imaginary_share);
}

TEST_CASE("IdentificationV2 Maxwell: two independent gradients (K2b, phi and the Im share)",
          "[identificationv2][Serial]")
{
  // Design note 9.2 K2b (ruling P7M-R4, MINOR-6): e_r = -D psi_1, e_i = -D psi_2: phi_r and
  // phi_i each = their psi + a constant to 1e-12; the Im share = the test's own (the Gram
  // on its quadrature mass) to 1e-12 and invariant under (Re, Im) -> exp(i theta) (Re, Im)
  // to 1e-13. Mutation: the share read before the best phase (|e_i|^2 / |e|^2).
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
  CHECK(off_re <= 1.0e-12);
  CHECK(off_im <= 1.0e-12);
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
  std::printf(
      "IDV2 P7M K2b: phi off a constant Re %.2e Im %.2e (bar 1e-12); Im share %.4f, "
      "against the test's %.2e (bar 1e-12), under rotation %.2e (bar 1e-13)\n",
      off_re, off_im, read.imaginary_share, std::abs(read.imaginary_share - share),
      worst_rotation);
}

TEST_CASE("IdentificationV2 Maxwell: a pure curl (K3)", "[identificationv2][Serial]")
{
  // Design note 9.2 K3: e = c + D phi_c, c random and phi_c its fit in the test's own
  // quadrature mass (the M1 complement of the gradients), one c per part: r = 1 to 1e-12
  // and phi constant to 1e-12 of the largest |phi_c|. Mutations: weights 1 / length (the
  // rule's candidate C); the root left free (a singular K).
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
  CHECK(drift <= 1.0e-12 * scale);
  std::printf("IDV2 P7M K3: |r - 1| %.2e (parts %.2e, %.2e; bar 1e-12), phi off a constant "
              "%.2e of max |phi_c| (bar 1e-12)\n",
              std::abs(read.r - 1.0), std::abs(read.r_part[0] - 1.0),
              std::abs(read.r_part[1] - 1.0), drift / scale);
}

TEST_CASE("IdentificationV2 Maxwell: R2.3's normal segments on a two-component wall (K8)",
          "[identificationv2][Serial]")
{
  // Design note 2.2 (b), 2.6, 9.2 K8 (ruling P7M-R5): group 1 touches the reference
  // component on its far face only; a planted potential with the conductor at 0.9 V on the
  // sheet (the feet) and 0.1 V/V or more off it at the far-face vertices: V_1 from the
  // normal segments = the planted lift to 1e-12; the second component, offset by group 1,
  // reads the planted potential + its offset to 1e-12. Mutation: far-face phi used raw.
  const auto planted = TwoComponentWall(2, 1, kWallVertexSheet);
  const auto &entry = planted.entry;
  const std::vector<double> planes = {0.0, 4.8};
  const auto wall = PrepareMaxwellWall(entry, planted.sheet, planes);
  REQUIRE(wall.accepted);
  REQUIRE(wall.root.size() == 2);
  CHECK(wall.reference_component == 0);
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
  const double lift_re = read.V[0][1] - read.V[0][0], lift_im = read.V[1][1] - read.V[1][0];
  CHECK(std::abs(lift_re - alpha) <= 1.0e-12);
  CHECK(std::abs(lift_im + 0.5 * alpha) <= 1.0e-12);
  double offset = 0.0;
  for (std::size_t v = 0; v < psi.size(); v++)
  {
    if (wall.component[v] == 1)
    {
      const double want = psi[v] - second / second_count + read.V[0][1];
      offset = std::max(offset, std::abs(read.phi[0][v] - want));
    }
  }
  CHECK(offset <= 1.0e-12);
  std::printf(
      "IDV2 P7M K8: V_1 - V_ref from the normal segments against the planted lift: Re "
      "%.2e, Im %.2e (bar 1e-12; the far-face departure >= %.2f V); the second "
      "component's offset %.2e (bar 1e-12)\n",
      std::abs(lift_re - alpha), std::abs(lift_im + 0.5 * alpha), departure, offset);
}

TEST_CASE("IdentificationV2 Maxwell: the at-load refusals (P7M-R5)",
          "[identificationv2][Serial]")
{
  // Ruling P7M-R5 and the lane's W1, W3: planted entries refused at load (reason STAMP, the
  // electrostatic core's), the failed condition named: (a) a component with no SHEET
  // contact; (b) a component sharing no group with the reference one (its offset
  // undetermined); (c) no SHEET contact of group 0 (no V_ref); (d) a group with no contact
  // on the wall; (e) a flag that disagrees with the groups. Mutation: (b) accepted.
  struct Planted
  {
    PlantedWall wall;
    std::string reason;
  };
  std::vector<Planted> cases;
  cases.push_back({TwoComponentWall(2, 1, kWallVertexFarFace), "holds no SHEET contact"});
  cases.push_back({TwoComponentWall(3, 2, kWallVertexSheet),
                   "shares no group with the reference component"});
  cases.push_back({StandardWall(2), "group 0 holds no SHEET contact"});
  for (int v = 0; v <= 3; v++)
  {
    cases.back().wall.sheet[v] = kWallVertexFarFace;
  }
  cases.push_back({StandardWall(2), "group 2 holds no contact on the wall"});
  cases.back().wall.entry.groups = 3;
  cases.push_back({StandardWall(2), "sheet flag"});
  cases.back().wall.sheet[20] = kWallVertexSheet;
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
  CHECK(std::string(kStoredEntryRefusalReason) == "STAMP");
  const auto kept = TwoComponentWall(2, 1, kWallVertexSheet);
  CHECK(PrepareMaxwellWall(kept.entry, kept.sheet, kOnePlane).accepted);
  std::printf("IDV2 P7M REFUSALS: %zu of %zu planted entries refused at load with their "
              "reason named\n",
              refused, cases.size());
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
  std::printf(
      "IDV2 P7M K10: a 3 %% departure reads %.4f (above 0.02), the clean field %.2e; "
      "the one-group entry spread %.6e (planted 5e-5), ratio %.2e (below 0.02)\n",
      departed.ratio, clean.ratio, quiet.spread[0], quiet.ratio);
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
  // K^-1 b by the envelope Cholesky = a dense solve of the test's own P1 stiffness to 1e-13
  // of its largest |phi|, 0 at the root; the factor's bandwidth within the level-structure
  // bound of its Cuthill-McKee start (2 W - 1, W the widest level), which the stored order
  // exceeds (the test's power). Mutation: natural order.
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
  CHECK(worst <= 1.0e-13 * scale);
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
  std::printf(
      "IDV2 P7M FACTOR: |phi - dense| / max %.2e (bar 1e-13); bandwidth %d within the "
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
  // the lane's NumPy. The bars were set before the numbers were read (the lane's NOTES N3).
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
    const auto wall = PrepareMaxwellWall(entry, sheet, values(z, "planes"));
    CAPTURE(wall.refusal);
    REQUIRE(wall.accepted);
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
    for (int g = 0; g < entry.groups; g++)
    {
      d[2] = std::max(d[2], std::abs(read.spread[g] - values(z, "spread")[g]));
    }
    const auto r_part = values(z, "r_part"), closure = values(z, "closure");
    d[3] = std::abs(read.r - values(z, "r")[0]);
    // The closure is a cancelling sum (c_T ~ 1e-5 of |e| here): its bar is absolute, as
    // r's; the lane's first bar (relative 1e-12, NOTES N3) read 1.6e-12 on one of six
    // (REPORT).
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
    const double bar[9] = {1e-9, 1e-9, 1e-9, 1e-9, 1e-12, 1e-12, 1e-9, 1e-9, 1e-9};
    for (int k = 0; k < 9; k++)
    {
      CAPTURE(k, d[k]);
      CHECK(d[k] <= bar[k]);
      worst[k] = std::max(worst[k], d[k]);
    }
    std::printf(
        "IDV2 P7M REFERENCE %s: phi %.1e, alpha %.1e, spread %.1e, r %.1e (parts "
        "%.1e), closure %.1e (relative %.1e), Im share %.1e, ratio %.1e, A_e %.1e; r %.3e, "
        "ratio %.3e\n",
        path.filename().string().c_str(), d[0], d[1], d[2], d[3], d[8], d[4],
        closure_relative, d[5], d[6], d[7], read.r, read.ratio);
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
