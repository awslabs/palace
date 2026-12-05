// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2kept.hpp"
#include "models/identificationv2mesh.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

using Plan = std::array<double, 2>;

// THE BRUTE FORCE (independent of the product's separating-axis test; exact on the
// fixture's integer nodes and the eighth-grid boxes): the sign of the plan orientation.
int Orient(const Plan &a, const Plan &b, const Plan &c)
{
  const double v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
  return (v > 0.0) - (v < 0.0);
}

bool OnSegment(const Plan &a, const Plan &b, const Plan &p)
{
  return Orient(a, b, p) == 0 && std::min(a[0], b[0]) <= p[0] &&
         p[0] <= std::max(a[0], b[0]) && std::min(a[1], b[1]) <= p[1] &&
         p[1] <= std::max(a[1], b[1]);
}

// Whether the closed segments [a, b] and [c, d] meet.
bool SegmentsMeet(const Plan &a, const Plan &b, const Plan &c, const Plan &d)
{
  const int o1 = Orient(a, b, c), o2 = Orient(a, b, d), o3 = Orient(c, d, a),
            o4 = Orient(c, d, b);
  return (o1 * o2 < 0 && o3 * o4 < 0) || OnSegment(a, b, c) || OnSegment(a, b, d) ||
         OnSegment(c, d, a) || OnSegment(c, d, b);
}

// Whether the n plan points' hull (a triangle, flat or not, or a segment) meets the closed
// box: a point of the hull inside the box, a box corner inside a proper triangle, or an
// edge of the hull meeting an edge of the box.
bool BruteMeets(const std::vector<Plan> &p, const MetalInBoxQuery &q)
{
  const std::array<Plan, 4> c = {Plan{q.x0, q.y0}, Plan{q.x1, q.y0}, Plan{q.x1, q.y1},
                                 Plan{q.x0, q.y1}};
  for (const Plan &v : p)
  {
    if (q.x0 <= v[0] && v[0] <= q.x1 && q.y0 <= v[1] && v[1] <= q.y1)
    {
      return true;
    }
  }
  const int area = (p.size() == 3) ? Orient(p[0], p[1], p[2]) : 0;
  for (const Plan &v : c)
  {
    if (area != 0 && Orient(p[0], p[1], v) * area >= 0 &&
        Orient(p[1], p[2], v) * area >= 0 && Orient(p[2], p[0], v) * area >= 0)
    {
      return true;
    }
  }
  for (std::size_t i = 0; i < p.size(); i++)
  {
    for (int j = 0; j < 4; j++)
    {
      if (SegmentsMeet(p[i], p[(i + 1) % p.size()], c[j], c[(j + 1) % 4]))
      {
        return true;
      }
    }
  }
  return false;
}

// THE SHARED METAL FIXTURE (P3b design note 5.5; test/data/identificationv2/metal/).
fs::path FixtureDir(const std::string &name)
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

json ReadJson(const fs::path &path)
{
  std::ifstream in(path);
  REQUIRE(in.good());
  return json::parse(in);
}

// The layers' extents as P3's rule makes them (the test's input, P3-R1): the planes of the
// planar chains (z spread within tau), linked within link, in increasing height.
std::vector<std::array<double, 2>>
ChainLayers(const EdgeClassification &ec, const ChainSet &chains, double tau, double link)
{
  std::vector<double> plane;
  for (const auto &chain : chains.chains)
  {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (const std::int64_t v : chain.node)
    {
      lo = std::min(lo, ec.node[v][2]);
      hi = std::max(hi, ec.node[v][2]);
    }
    if (hi - lo <= tau)
    {
      plane.push_back(lo);
    }
  }
  std::sort(plane.begin(), plane.end());
  std::vector<std::array<double, 2>> extent;
  for (const double z : plane)
  {
    if (extent.empty() || z - extent.back()[1] > link)
    {
      extent.push_back({z, z});
    }
    extent.back()[1] = z;
  }
  return extent;
}

// The index's invariants: every kept triangle in exactly one leaf of at most 8, each cell's
// box holding its triangles' corners; the CSR the inverse of P1's edge_tri; every chain's
// raw piece in the kept segment whose kept nodes enclose it.
// Returns the chain pieces checked.
std::int64_t CheckIndex(const EdgeClassification &ec, const ChainSet &chains,
                        const KeptIndex &index)
{
  std::vector<int> seen(ec.triangle.size(), 0);
  std::int64_t outside = 0, large = 0;
  for (const auto &cell : index.cell)
  {
    for (std::size_t i = cell.begin; i < cell.end; i++)
    {
      seen[index.id[i]] += (cell.left == 0);
      for (const std::int64_t v : ec.triangle[index.id[i]])
      {
        for (int k = 0; k < 3; k++)
        {
          outside += !(cell.lo[k] <= ec.node[v][k] && ec.node[v][k] <= cell.hi[k]);
        }
      }
    }
    large += (cell.left == 0 && cell.end - cell.begin > 8);
  }
  CHECK(outside == 0);
  CHECK(large == 0);
  CHECK(std::all_of(seen.begin(), seen.end(), [](int n) { return n == 1; }));
  std::set<std::pair<std::int64_t, std::int64_t>> from_edges, from_rows;
  for (std::size_t e = 0; e + 1 < ec.edge_tri_offsets.size(); e++)
  {
    for (std::int64_t j = ec.edge_tri_offsets[e]; j < ec.edge_tri_offsets[e + 1]; j++)
    {
      from_edges.emplace(ec.edge_tri[j], static_cast<std::int64_t>(e));
    }
  }
  std::int64_t unsorted = 0;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    unsorted += !std::is_sorted(index.tri_sub.begin() + index.tri_sub_off[t],
                                index.tri_sub.begin() + index.tri_sub_off[t + 1]);
    for (std::int64_t j = index.tri_sub_off[t]; j < index.tri_sub_off[t + 1]; j++)
    {
      from_rows.emplace(static_cast<std::int64_t>(t), index.tri_sub[j]);
    }
  }
  CHECK(unsorted == 0);
  CHECK(from_rows == from_edges);
  CHECK(index.tri_sub.size() == ec.edge_tri.size());
  std::int64_t misplaced = 0, pieces = 0;
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const auto &chain = chains.chains[c];
    const std::size_t n = chain.kept.size();
    for (std::size_t p = 0; p < chain.piece.size(); p++, pieces++)
    {
      const std::int64_t e = chain.piece[p];
      const std::size_t k = static_cast<std::size_t>(index.sub_seg[e]);
      const bool wraps = chain.loop && k + 1 == n;
      const bool inside = (k < n) && chain.kept[k] <= p &&
                          (wraps ? true : (k + 1 < n && p < chain.kept[k + 1]));
      const bool before = wraps && p < chain.kept[0];
      misplaced +=
          !(index.sub_chain[e] == static_cast<std::int32_t>(c) && (inside || before));
    }
  }
  CHECK(misplaced == 0);
  return pieces;
}

// MetalInBox against the brute force on one query: the triangles (metal kind, on a queried
// layer, meeting the box), their metal sub-edges meeting the box (read through P1's
// edge_tri, not the index's CSR) and the kept segments holding those (read by a linear scan
// of each chain's kept nodes).
void CheckQuery(const EdgeClassification &ec, const ChainSet &chains,
                const DeviceMetal &metal, const std::vector<std::int32_t> &layer,
                const KeptIndex &index, const MetalInBoxQuery &q)
{
  const auto P = [&](std::int64_t v) { return Plan{ec.node[v][0], ec.node[v][1]}; };
  std::set<std::int64_t> tri, sub;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    const auto &v = ec.triangle[t];
    if (metal.metal_kind[t] &&
        std::find(q.layers.begin(), q.layers.end(), layer[t]) != q.layers.end() &&
        BruteMeets({P(v[0]), P(v[1]), P(v[2])}, q))
    {
      tri.insert(static_cast<std::int64_t>(t));
    }
  }
  for (std::size_t e = 0; e + 1 < ec.edge_tri_offsets.size(); e++)
  {
    for (std::int64_t j = ec.edge_tri_offsets[e]; j < ec.edge_tri_offsets[e + 1]; j++)
    {
      if (tri.contains(ec.edge_tri[j]) && metal.conductors.conductor_of_subedge[e] >= 0 &&
          BruteMeets({P(ec.edge[e][0]), P(ec.edge[e][1])}, q))
      {
        sub.insert(static_cast<std::int64_t>(e));
      }
    }
  }
  std::set<std::pair<std::int32_t, std::int32_t>> seg;
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const auto &chain = chains.chains[c];
    for (std::size_t p = 0; p < chain.piece.size(); p++)
    {
      std::int32_t k = static_cast<std::int32_t>(chain.kept.size()) - 1;
      for (std::size_t i = 0; i + 1 < chain.kept.size(); i++)
      {
        k = (chain.kept[i] <= p && p < chain.kept[i + 1]) ? static_cast<std::int32_t>(i)
                                                          : k;
      }
      if (sub.contains(chain.piece[p]))
      {
        seg.emplace(static_cast<std::int32_t>(c), k);
      }
    }
  }
  const MetalInBox out = QueryMetalInBox(index, q);
  CHECK(out.triangle == std::vector<std::int64_t>(tri.begin(), tri.end()));
  CHECK(out.subedge == std::vector<std::int64_t>(sub.begin(), sub.end()));
  std::vector<std::int32_t> conductor, subedge_conductor, kept_chain, kept_seg;
  for (const std::int64_t t : tri)
  {
    conductor.push_back(metal.conductors.conductor_of_triangle[t]);
  }
  for (const std::int64_t e : sub)
  {
    subedge_conductor.push_back(metal.conductors.conductor_of_subedge[e]);
  }
  for (const auto &[c, k] : seg)
  {
    kept_chain.push_back(c);
    kept_seg.push_back(k);
  }
  CHECK(out.conductor == conductor);
  CHECK(out.subedge_conductor == subedge_conductor);
  CHECK(out.kept_chain == kept_chain);
  CHECK(out.kept_seg == kept_seg);
}

const char *OuterName(std::uint8_t c)
{
  return (c == kOuterConductor) ? "CONDUCTOR"
         : (c == kOuterOpen)    ? "OPEN"
         : (c == kOuterOther)   ? "OTHER"
                                : "NONE";
}

// THE OUTER CLASS (note 6.1, 7.1; decision 2494): ReadOuterClasses against every
// attribute's hand class, and LIST KeptDevice per kept triangle: on each box plane the
// plane's hand classes, each met; off the box NONE but for a one-sided face of no metal
// kind (its word's class); the layers handed through.
void CheckOuter(const IoData &iodata, const EdgeClassification &ec,
                const DeviceMetal &metal, const json &expected,
                const std::array<double, 6> &box, const std::vector<std::int32_t> &layer)
{
  const auto outer = ReadOuterClasses(iodata);
  for (const auto &[attribute, row] : expected["materials"].items())
  {
    INFO("attribute " << attribute);
    const auto c = outer.find(std::stoi(attribute));
    CHECK(std::string(OuterName(c == outer.end() ? kOuterOpen : c->second)) ==
          row["outer"].get<std::string>());
  }
  const KeptDevice device = BuildKeptDevice(ec, metal, outer, layer);
  CHECK(device.layer == layer);
  std::map<std::string, std::set<std::string>> seen;
  std::int64_t off_box = 0;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    std::string plane;
    for (int a = 0; a < 3; a++)
    {
      for (int s = 0; s < 2; s++)
      {
        const bool on =
            std::all_of(ec.triangle[t].begin(), ec.triangle[t].end(),
                        [&](std::int64_t v) { return ec.node[v][a] == box[2 * a + s]; });
        plane = on ? std::string(1, "xyz"[a]) + "-+"[s] : plane;
      }
    }
    if (plane.empty())
    {
      // Off the box: an outer face only if one-sided and of no metal kind (chain metal is
      // NONE).
      const bool one_sided = (ec.triangle_kind[t] & kKindTruncation) != 0;
      const auto c = outer.find(ec.triangle_attribute[t]);
      const std::uint8_t want = (!one_sided || metal.metal_kind[t]) ? kOuterNone
                                : (c == outer.end())                ? kOuterOpen
                                                                    : c->second;
      off_box += (device.outer_class[t] != want);
      continue;
    }
    seen[plane].insert(OuterName(device.outer_class[t]));
  }
  CHECK(off_box == 0);
  for (const auto &[plane, classes] : expected["outer_class"].items())
  {
    INFO("plane " << plane);
    CHECK(seen[plane] == classes.get<std::set<std::string>>());
  }
}

// One case of the shared metal fixture on the product's path: its inputs as the stage reads
// them (the domains' attributes, the boundaries, L0 as configured), P1's edge stage on its
// mesh (one process, R = 0.1) and the block's bounding box.
struct FixtureCase
{
  json expected;
  std::unique_ptr<IoData> iodata;
  EdgeStageResult stage;
  std::array<double, 6> box;
  explicit FixtureCase(const std::string &name)
    : expected(ReadJson(FixtureDir(name) / "expected.json")),
      iodata(std::make_unique<IoData>(Units(1.0, 1.0)))
  {
    const json config = ReadJson(FixtureDir(name) / "config.json");
    iodata->model.L0 = config["Model"]["L0"].get<double>();
    for (const auto &material : config["Domains"]["Materials"])
    {
      iodata->domains.materials.emplace_back().attributes =
          material["Attributes"].get<std::vector<int>>();
    }
    iodata->boundaries = config::BoundaryData(config["Boundaries"]);
    mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    stage = RunEdgeStage(*iodata, mesh, 0.1);
    const auto &n = expected["block"];
    box = {0.0, n[0].get<double>(), 0.0, n[1].get<double>(), 0.0, n[2].get<double>()};
  }
};

// One case of the fixture on the product's path (P1's edge stage, one process; the
// device's metal; the layers) and a seeded sweep of plan boxes on the eighth grid over the
// block and a unit around it (degenerate boxes among them), each with a random set of
// layers (-1 among them); returns the queries that met a triangle and adds the chain
// pieces checked to pieces.
int SweepCase(const std::string &name, std::uint64_t seed, std::int64_t &pieces)
{
  INFO("case " << name);
  const FixtureCase fc(name);
  const json &expected = fc.expected;
  const IoData &iodata = *fc.iodata;
  const EdgeStageResult &stage = fc.stage;
  const std::array<double, 6> &box = fc.box;
  const auto &n = expected["block"];
  const auto &ec = stage.classification;
  const auto metal = BuildDeviceMetal(ec, stage.chains, ReadBoundaryMaterials(iodata), box);
  const double tau = FilterTolerance(stage.X, stage.R);
  const auto extent = ChainLayers(ec, stage.chains, tau, 0.5);
  const auto layers = KeptTriangleLayers(ec, extent, tau, 0.5);
  CHECK(layers.ties == 0);
  CheckOuter(iodata, ec, metal, expected, box, layers.layer);
  const KeptIndex index = BuildKeptIndex(ec, stage.chains, metal, layers.layer);
  pieces += CheckIndex(ec, stage.chains, index);
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<int> ix(-8, 8 * (n[0].get<int>() + 1)),
      iy(-8, 8 * (n[1].get<int>() + 1)), coin(0, 1);
  int hits = 0;
  for (int i = 0; i < 300; i++)
  {
    MetalInBoxQuery q;
    const int a = ix(rng), b = (i % 10 == 0) ? a : ix(rng), c = iy(rng), d = iy(rng);
    q.x0 = std::min(a, b) / 8.0, q.x1 = std::max(a, b) / 8.0;
    q.y0 = std::min(c, d) / 8.0, q.y1 = std::max(c, d) / 8.0;
    for (int l = -1; l < static_cast<int>(extent.size()); l++)
    {
      if (i % 3 == 0 || coin(rng))
      {
        q.layers.push_back(l);
      }
    }
    CheckQuery(ec, stage.chains, metal, layers.layer, index, q);
    hits += !QueryMetalInBox(index, q).triangle.empty();
  }
  return hits;
}

// A kept triangle at height z0, z1, z2 (corners (0, 0), (1, 0), (0, 1) in plan).
void AddTriangle(EdgeClassification &ec, double z0, double z1, double z2)
{
  const auto v = static_cast<std::int64_t>(ec.node.size());
  ec.node.push_back({0.0, 0.0, z0});
  ec.node.push_back({1.0, 0.0, z1});
  ec.node.push_back({0.0, 1.0, z2});
  ec.triangle.push_back({v, v + 1, v + 2});
}

}  // namespace

TEST_CASE("IdentificationV2 kept: the layer of a kept triangle",
          "[identificationv2][Serial]")
{
  // Two layers at 0 and 1 (link 0.5, tau_id 1e-12): on a layer, on both (the lower index,
  // a tie), within tau_id of flat, closed at the link, beyond it, tilted, off every layer.
  EdgeClassification ec;
  for (const auto &z :
       std::vector<std::array<double, 3>>{{0.0, 0.0, 0.0},
                                          {0.5, 0.5, 0.5},
                                          {1.0, 1.0, 1.0 + 1e-13},
                                          {1.5, 1.5, 1.5},
                                          {1.5 + 1e-6, 1.5 + 1e-6, 1.5 + 1e-6},
                                          {0.0, 0.0, 0.1},
                                          {5.0, 5.0, 5.0},
                                          {-0.5, -0.5, -0.5}})
  {
    AddTriangle(ec, z[0], z[1], z[2]);
  }
  const std::vector<std::array<double, 2>> extent = {{0.0, 0.0}, {1.0, 1.0}};
  const auto layers = KeptTriangleLayers(ec, extent, 1e-12, 0.5);
  CHECK(layers.layer == std::vector<std::int32_t>{0, 0, 1, 1, -1, -1, -1, 0});
  CHECK(layers.ties == 1);
  CHECK(KeptTriangleLayers(ec, {}, 1e-12, 0.5).layer == std::vector<std::int32_t>(8, -1));
}

TEST_CASE("IdentificationV2 kept: KeptIndex and MetalInBox against the brute force",
          "[identificationv2][Serial]")
{
  // Every case of the shared metal fixture that the device's metal accepts (a refused one
  // stops before the index), 300 seeded plan boxes each.
  int hits = 0, cases = 0;
  std::int64_t pieces = 0;
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    hits += SweepCase(name, 20261203 + cases++, pieces);
  }
  CHECK(cases >= 12);
  CHECK(hits > 1000);
  CHECK(pieces > 0);
}

TEST_CASE("IdentificationV2 kept: coincident copies of different materials (C15)",
          "[identificationv2][Serial]")
{
  // M15a: one film face carried as two kept triangles, PEC and ZeroCharge: a named stop.
  const FixtureCase a("M15a");
  CHECK_THROWS_WITH(
      CheckCoincidentCopies(a.stage.classification, ReadBoundaryMaterials(*a.iodata)),
      Catch::Matchers::ContainsSubstring(
          "carries attributes 10 (PEC) and 20 (no metal kind) of different"));
  // M15b: two PEC copies merged by P1: no stop, the note (P3B-R31 (1)); with the list P1's
  // merge will hand (each film triangle's dropped copy), a copy of another law is refused.
  const FixtureCase b("M15b");
  const auto &ec = b.stage.classification;
  const auto materials = ReadBoundaryMaterials(*b.iodata);
  CHECK(ec.merged_different_attribute == 2);
  CHECK(CheckCoincidentCopies(ec, materials) ==
        "identification v2: 2 coincident faces carry two attributes of one kind; their "
        "laws were not compared");
  std::vector<std::int64_t> offsets(ec.triangle.size() + 1, 0);
  std::vector<int> dropped;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    const bool film = ec.triangle_attribute[t] == 10;
    offsets[t + 1] = offsets[t] + film;
    dropped.insert(dropped.end(), film, 11);
  }
  CHECK(dropped.size() == 2);
  CHECK(CheckCoincidentCopies(ec, materials, offsets, dropped).empty());
  std::fill(dropped.begin(), dropped.end(), 99);
  CHECK_THROWS_WITH(CheckCoincidentCopies(ec, materials, offsets, dropped),
                    Catch::Matchers::ContainsSubstring(
                        "carries attributes 10 (PEC) and 99 (no metal kind) of different"));
  // Every other case of the fixture: no stop and no note.
  for (const char *name : {"M1",       "M2",   "M3",   "M4",  "M5a",  "M5b", "M6a", "M6b",
                           "M7a",      "M7b",  "M8",   "M9",  "M10",  "M11", "M12", "M12s",
                           "M12s-box", "M12t", "M12f", "M13", "M13p", "M14", "M16"})
  {
    INFO("case " << name);
    const FixtureCase c(name);
    CHECK(CheckCoincidentCopies(c.stage.classification, ReadBoundaryMaterials(*c.iodata))
              .empty());
  }
}

TEST_CASE("IdentificationV2 kept: MetalInBox refuses an inverted plan box",
          "[identificationv2][Serial]")
{
  const KeptIndex index;
  MetalInBoxQuery q;
  q.x0 = 1.0;
  CHECK_THROWS_AS(QueryMetalInBox(index, q), std::invalid_argument);
}
