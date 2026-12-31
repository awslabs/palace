// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE MESH SIDE OF THE APPLICATION OF STORED RESPONSES (package P7, commit p7-4a; design
// note 19.2-19.5, 19.7, 19.8 (6), 19.9; rulings P7-R33, P7-R35): the developer placement
// list, the owner blocks, the entries a rank holds, the placed walls located in a device
// mesh and the device field at their vertices (T-RANK (a), (c), (d): the same values and
// keys at every rank count, partition and numbering), the group potentials by position.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "identificationv2checkedentriestesting.hpp"
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2field.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

fs::path StoreDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
}

// The test library's 3D builds (store-MANIFEST.tsv): round 6's O4 window w0003 (2,178
// vertices, 4,266 triangles), O4 cut w0001 (3,898, 7,712) and S7 window w0017 (4,337,
// 8,528), each converted in the device frame (O = 0, M = I, z0 = 0).
const std::string kWindow =
    "3d/95b013290e4146c7b96c48e0a67f52d83a42963ccac2a7774c2cbb165a20ba7c/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";
const std::string kCut =
    "3d/c08d856368274104b509184ff86c126d2df56012d6aa14a65dc12913bb8cb979/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";
const std::string kS7 =
    "3d/130982106ee64d7606e4775b74b0d5be89dd7f6b6d4f62a9f417557fa38611e5/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";

// The device box [-30, 30]^3 um in 6 x 6 x 6 cubes of six tetrahedra (planes at every 10
// um, z = 0 among them); `renumbered`: the same cells with vertices, cells and boundary
// faces in reversed order, each cell's corners in their order (its reference coordinates
// and dofs the same).
// The device box's form (rulings P7-R48, P7-R50): `generic` moves every vertex along the
// box's faces by a smooth map (0.3 um) and the faces out by up to 1e-4 um (their edges stay
// at +-30 um): a vertex's coordinates are then not sums a rank's average over its local
// elements reproduces, nor is a distance to a face; `nodes` gives the mesh Nodes before it
// is partitioned (EnsureNodes, as Palace's LoadMesh): each rank's vertex array is then the
// average of the nodes over its local elements.
struct BoxForm
{
  bool generic = false, nodes = false;
};

mfem::Mesh DeviceBox(bool renumbered = false, BoxForm form = {})
{
  auto box =
      mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE());
  const auto Old = [&](int i, int n) { return renumbered ? n - 1 - i : i; };
  const auto Remap = [&](mfem::Element *element)
  {
    int *w = element->GetVertices();
    for (int k = 0; k < element->GetNVertices(); k++)
    {
      w[k] = Old(w[k], box.GetNV());
    }
    return element;
  };
  for (int i = 0; i < box.GetNV(); i++)
  {
    const double *x = box.GetVertex(Old(i, box.GetNV()));
    double u[3] = {x[0] - 30.0, x[1] - 30.0, x[2] - 30.0};
    if (form.generic)
    {
      const double a = 0.3, b = 1.0e-4, v[3] = {u[0], u[1], u[2]};
      u[0] += a * (1.0 - v[0] * v[0] / 900.0) * std::sin(0.071 * v[1] + 0.113 * v[2] + 0.3);
      u[1] += a * (1.0 - v[1] * v[1] / 900.0) * std::sin(0.097 * v[2] + 0.059 * v[0] + 1.1);
      u[2] += a * (1.0 - v[2] * v[2] / 900.0) * std::sin(0.083 * v[0] + 0.127 * v[1] + 2.0);
      for (int i = 0; i < 3; i++)  // the faces bulge out by up to b, their edges stay
      {
        const double s = v[(i + 1) % 3] / 30.0, t = v[(i + 2) % 3] / 30.0;
        u[i] += b * (v[i] / 30.0) * (1.0 - s * s) * (1.0 - t * t);
      }
    }
    mesh.AddVertex(u[0], u[1], u[2]);
  }
  for (int i = 0; i < box.GetNE(); i++)
  {
    mesh.AddElement(Remap(box.GetElement(Old(i, box.GetNE()))->Duplicate(&mesh)));
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    mesh.AddBdrElement(Remap(box.GetBdrElement(Old(i, box.GetNBE()))->Duplicate(&mesh)));
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, false);
  if (form.nodes)
  {
    mesh.EnsureNodes();
  }
  return mesh;
}

// A non-polynomial field, interpolated (not exactly) by H1 of order 1.
double Wavy(const mfem::Vector &x)
{
  return std::sin(0.3 * x(0)) * std::cos(0.2 * x(1)) + 0.1 * x(2);
}

// The planted device field: a quadratic, interpolated exactly by H1 of order 2.
double Quadratic(const mfem::Vector &x)
{
  return 0.3 + 0.1 * x(0) - 0.05 * x(1) + 0.02 * x(2) + 0.01 * x(0) * x(1) -
         0.004 * x(2) * x(2) + 0.002 * x(0) * x(0);
}

// A placement of `build` whose stored plan centre c lands at d: O = d - c M (page H2).
Placement Place(std::int64_t owner, const std::string &build, const HeldEntries &held,
                std::array<double, 4> M, std::array<double, 2> d, double z = 0.0)
{
  const auto &X = held.builds.at(build).stored.X;
  std::array<double, 2> lo = {X[0], X[1]}, hi = lo;
  for (std::size_t v = 0; v < X.size() / 3; v++)
  {
    for (int k = 0; k < 2; k++)
    {
      lo[k] = std::min(lo[k], X[3 * v + k]);
      hi[k] = std::max(hi[k], X[3 * v + k]);
    }
  }
  const std::array<double, 2> c = {0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])};
  Placement p;
  p.owner = owner;
  p.candidates = {{build, {0, 0}}};  // a converted entry: its one reading (gap W1)
  p.build = build;
  p.frame = M;
  p.origin = {d[0] - (c[0] * M[0] + c[1] * M[2]), d[1] - (c[0] * M[1] + c[1] * M[3])};
  p.z = z;
  p.substrate_side = held.builds.at(build).entry.at("substrate_side").get<int>();  // s_z 1
  p.owned_slots.assign(1, 0);
  return p;
}

// Page H2's placed point evaluated WITHOUT CONTRACTION (review MINOR-1): each product
// rounded alone (volatile: this unit contracts), then the sums in PlacedPoint's order,
// x_u = O_p + (x0 M_p00 + x1 M_p10), y_u = O_p1 + (x0 M_p01 + x1 M_p11),
// z_u = z_m + s_z (z - z0).
std::array<double, 3> UnfusedPlacedPoint(const std::array<double, 2> &O,
                                         const std::array<double, 4> &M, double z_m,
                                         int s_z, double z0, const double *x)
{
  volatile double a = x[0] * M[0], b = x[1] * M[2], c = x[0] * M[1], d = x[1] * M[3];
  volatile double s = a + b, t = c + d, w = s_z * (x[2] - z0);
  return {O[0] + s, O[1] + t, z_m + w};
}

// Page H2's composed frame without contraction: M_p = M_r^T M_m, then O_p = O_m - O_r M_p
// (ComposePlacedFrame's order).
std::pair<std::array<double, 2>, std::array<double, 4>>
UnfusedComposedFrame(const std::array<double, 2> &Or, const std::array<double, 4> &Mr,
                     const std::array<double, 2> &Om, const std::array<double, 4> &Mm)
{
  std::array<double, 4> Mp;
  std::array<double, 2> Op;
  for (int i = 0; i < 4; i++)
  {
    volatile double a = Mr[i / 2] * Mm[i % 2], b = Mr[2 + i / 2] * Mm[2 + i % 2];
    Mp[i] = a + b;
  }
  for (int k = 0; k < 2; k++)
  {
    volatile double a = Or[0] * Mp[k], b = Or[1] * Mp[2 + k];
    volatile double s = a + b;
    Op[k] = Om[k] - s;
  }
  return {Op, Mp};
}

// One run of the mesh side on `mesh` at its communicator: the work and the owner blocks,
// this rank's block held, located and evaluated; per placement three records gathered on
// the root: fields 0 and 1 = the batch's two device fields at its vertices (with the group
// potentials by position), field 2 = each vertex's outside distance (0 in a cell; the
// second pass's; +inf none) as the test's view of the location's keys. `drive` per
// placement.
struct MeshSideRun
{
  std::vector<OwnerDumpRecord> records;
  std::vector<std::int64_t> drive;
  std::vector<double> reference;  // the root's own located reference coordinates (1 rank)
  std::vector<double> points;     // this rank's placed points, its block's order (um x 1)
};
MeshSideRun RunMeshSide(mfem::ParMesh &mesh, const std::vector<Placement> &placements,
                        HeldEntries &held)
{
  MPI_Comm comm = mesh.GetComm();
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  const auto work = PlacementWork(StoreDir(), index, placements, comm);
  const auto blocks = OwnerBlocks(work, Mpi::Size(comm));
  std::vector<Placement> block;
  std::vector<std::string> names;
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    if (blocks[p] == Mpi::Rank(comm))
    {
      block.push_back(placements[p]);
      names.push_back(placements[p].candidates.at(0).build);
    }
  }
  HoldEntries(held, StoreDir(), index, names, options);
  ServeCandidates(block, held, StoreDir(), index, options);
  const double delta_out = kDeltaOutOverR * index.matching_radius;
  // A batch of two fields: the quadratic in H1 of order 2 (exact) and a piecewise-linear
  // interpolant of a non-polynomial field (two cells' extensions differ: which cell serves
  // a vertex beyond the wall shows in its value).
  mfem::H1_FECollection fec(2, 3), fec1(1, 3);
  mfem::ParFiniteElementSpace fes(&mesh, &fec), fes1(&mesh, &fec1);
  mfem::ParGridFunction field(&fes), rough(&fes1);
  mfem::FunctionCoefficient planted(Quadratic), wavy(Wavy);
  field.ProjectCoefficient(planted);
  rough.ProjectCoefficient(wavy);
  const auto walls = LocatePlacedWalls(mesh, block, held, 1.0, delta_out);
  const std::array<const mfem::ParGridFunction *, 2> fields = {&field, &rough};
  const auto values = EvaluatePlacedVertices(walls, fields, comm);
  MeshSideRun run;
  run.drive.assign(placements.size(), 0);
  std::vector<OwnerDumpRecord> records;
  for (std::size_t b = 0; b < block.size(); b++)
  {
    const auto begin = walls.offsets[b], end = walls.offsets[b + 1];
    for (int f = 0; f < 2; f++)
    {
      OwnerDumpRecord r{block[b].owner, f, block[b].build};
      r.vertex_values.assign(values[f].begin() + begin, values[f].begin() + end);
      const auto &build = held.builds.at(block[b].build);
      r.group_potentials = ReadGroupPotentials(build, r.vertex_values, 1.0).potential;
      records.push_back(r);
    }
    OwnerDumpRecord keys{block[b].owner, 2, block[b].build};
    keys.vertex_values.assign(walls.outside.begin() + begin, walls.outside.begin() + end);
    records.push_back(keys);
    const auto p = std::find_if(placements.begin(), placements.end(),
                                [&](const auto &q) { return q.owner == block[b].owner; }) -
                   placements.begin();
    run.drive[p] = static_cast<std::int64_t>(walls.drive[b]);
  }
  Mpi::GlobalSum(static_cast<int>(run.drive.size()), run.drive.data(), comm);
  run.records = GatherOwnerDumpRecords(records, comm);
  run.reference = walls.reference;
  run.points = walls.points;
  return run;
}

// A two-plane wall in memory (the case of ruling P7-R35): group 0's three SHEET contacts on
// the facing chip's film (z = 4.8 um) right above group 1's three on a terminal of the near
// chip (z = z0 = 0, the same x and y), a FAR-FACE contact of group 0 at z = 4.7 and a free
// vertex; frame z0 = 0. Only what the mesh side reads is set.
StoredBuild TwoPlaneBuild()
{
  StoredBuild b;
  b.row.name = "3d/two-plane";
  b.row.state = "BUILT";
  b.has_arrays = true;
  b.entry = {{"frame", {{"z0", 0.0}}}, {"problem", nullptr}, {"substrate_side", 1}};
  b.stored.wall_dimension = 2;
  b.stored.groups = 2;
  b.stored.X = {1, 1, 4.8, 2, 1, 4.8, 1, 2, 4.8, 1.5, 1.5, 4.7,
                1, 1, 0.0, 2, 1, 0.0, 1, 2, 0.0, 5.0, 5.0, 2.0};
  b.stored.group = {0, 0, 0, 0, 1, 1, 1, -1};
  b.sheet = {1, 1, 1, 2, 1, 1, 1, 0};
  return b;
}

// T-RANK's comparison on the root (design note 19.7, 19.8 (6)): the same records (owners,
// fields, entries, sizes); the outside distances (the location's keys, field 2) bit-equal;
// each field value BIT-EQUAL where the one-rank run held the vertex strictly inside one
// cell
// (`interior`, per placement) or served it by the second pass (a decision of the mesh, not
// of the partition), else (a vertex on a face: the locator's lowest rank, then element)
// within 1e-13 of the record's largest; the group potentials the same way. Returns the
// count of bit-equal values; `tally` (when given) counts the values, those bit-equal, those
// needed bit-equal and not, the potentials not bit-equal, the largest difference. Without
// `values_exact` (a mesh with Nodes: ruling P7-R50) only the keys (field 2) are needed
// bit-equal, every value within 1e-13 of its record's largest.
struct RunTally
{
  std::size_t values = 0, bit_equal = 0, exact_missed = 0, potentials_differ = 0;
  double largest = 0.0;
};
std::size_t CompareRuns(const std::vector<OwnerDumpRecord> &got,
                        const std::vector<OwnerDumpRecord> &want,
                        const std::vector<std::vector<bool>> &interior,
                        RunTally *tally = nullptr, bool values_exact = true)
{
  // CHECK, never REQUIRE: this runs on the root alone, between collective runs.
  CHECK(got.size() == want.size());
  if (got.size() != want.size())
  {
    return 0;
  }
  const auto same = [](double x, double y) { return std::memcmp(&x, &y, sizeof(x)) == 0; };
  std::size_t bit_equal = 0;
  for (std::size_t i = 0; i < got.size(); i++)
  {
    const auto &a = got[i], &b = want[i], &keys = want[3 * (i / 3) + 2];
    CAPTURE(i, b.owner, b.field);
    CHECK((a.owner == b.owner && a.field == b.field && a.entry == b.entry));
    CHECK(a.vertex_values.size() == b.vertex_values.size());
    CHECK(a.group_potentials.size() == b.group_potentials.size());
    if (a.vertex_values.size() != b.vertex_values.size() ||
        a.group_potentials.size() != b.group_potentials.size())
    {
      continue;
    }
    double largest = 0.0;
    for (const double x : b.vertex_values)
    {
      largest = std::isfinite(x) ? std::max(largest, std::abs(x)) : largest;
    }
    for (std::size_t v = 0; v < a.vertex_values.size(); v++)
    {
      const double x = a.vertex_values[v], y = b.vertex_values[v];
      const bool exact =
          b.field == 2 ||
          (values_exact && (interior[i / 3][v] || keys.vertex_values[v] > 0.0));
      bit_equal += same(x, y);
      CHECK((same(x, y) || (!exact && std::abs(x - y) <= 1.0e-13 * largest)));
      if (tally)
      {
        tally->values++;
        tally->bit_equal += same(x, y);
        tally->exact_missed += exact && !same(x, y);
        tally->largest = std::isfinite(x - y) ? std::max(tally->largest, std::abs(x - y))
                                              : tally->largest;
      }
    }
    for (std::size_t k = 0; k < a.group_potentials.size(); k++)
    {
      const double x = a.group_potentials[k], y = b.group_potentials[k];
      CHECK((same(x, y) || std::abs(x - y) <= 1.0e-13 * largest));
      if (tally)
      {
        tally->potentials_differ += !same(x, y);
      }
    }
  }
  return bit_equal;
}

// T-RANK's runs at this rank count against the one-rank `reference`: METIS's partition; a
// rank wall at z = 0; every cell on its own stride; an empty root; then the mesh
// renumbered, in METIS's partition of that numbering. At least 2 `inside` + `keys` values
// bit-equal (both fields' interior values and every outside distance); with Nodes `keys`.
// The device box of `form` (rulings P7-R48, P7-R50). PALACE_IDV2_P7D_TRANK_PRINT set: one
// line a run on the root (the form, the partition, the tally).
void CompareAtThisRankCount(const std::vector<Placement> &placements,
                            const MeshSideRun &reference,
                            const std::vector<std::vector<bool>> &interior,
                            std::size_t inside, std::size_t keys, BoxForm form = {})
{
  auto whole_serial = DeviceBox(false, form);
  const int np = Mpi::Size(MPI_COMM_WORLD);
  std::vector<int> wall, strided, empty_root;
  mfem::Array<int> v;
  for (int e = 0; e < whole_serial.GetNE(); e++)
  {
    whole_serial.GetElementVertices(e, v);
    double z = 0.0;
    for (int i = 0; i < v.Size(); i++)
    {
      z += whole_serial.GetVertex(v[i])[2] / v.Size();
    }
    wall.push_back((z < 0.0) ? 0 : 1 % np);
    strided.push_back(e % np);
    empty_root.push_back((np > 1) ? 1 + e % (np - 1) : 0);
  }
  for (const auto &[name, partition] :
       std::vector<std::pair<std::string, std::vector<int>>>{{"metis", {}},
                                                             {"wall", wall},
                                                             {"strided", strided},
                                                             {"empty root", empty_root},
                                                             {"renumbered", {}}})
  {
    CAPTURE(name, np, form.generic, form.nodes);
    auto serial = DeviceBox(name == "renumbered", form);
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial,
                       partition.empty() ? nullptr : partition.data());
    HeldEntries held;
    const auto run = RunMeshSide(mesh, placements, held);
    CHECK(run.drive == reference.drive);
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      RunTally tally;
      const auto bit_equal =
          CompareRuns(run.records, reference.records, interior, &tally, !form.nodes);
      CHECK(bit_equal >= (form.nodes ? 0 : 2 * inside) + keys);
      if (std::getenv("PALACE_IDV2_P7D_TRANK_PRINT"))
      {
        std::printf("T-RANK-TALLY np %d generic %d nodes %d %s: values %zu bit-equal %zu "
                    "exact-missed %zu potentials-differ %zu largest %.3e drive %s\n",
                    np, form.generic, form.nodes, name.c_str(), tally.values,
                    tally.bit_equal, tally.exact_missed, tally.potentials_differ,
                    tally.largest, run.drive == reference.drive ? "equal" : "DIFFERS");
      }
    }
    else
    {
      CHECK(run.records.empty());
    }
  }
}

}  // namespace

TEST_CASE("IdentificationV2 mesh side: the developer placement list",
          "[identificationv2][Serial]")
{
  const auto row = [](json owner)
  {
    const json candidates = {{{"Build", "3d/a"}, {"Reading", {1, 0}}},
                             {{"Build", "3d/b"}, {"Reading", {0, 2}}}};
    return json{{"Owner", owner},      {"Candidates", candidates},
                {"O", {1.5, -2.0}},    {"M", {{0.0, 1.0}, {-1.0, 0.0}}},
                {"z", 0.25},           {"SubstrateSide", -1},
                {"OwnedSlots", {0, 2}}};
  };
  const auto list = ParsePlacementList({{"Placements", {row(3), row(7)}}});
  REQUIRE(list.size() == 2);
  CHECK((list[0].owner == 3 && list[1].owner == 7 && list[0].build.empty()));
  REQUIRE(list[0].candidates.size() == 2);
  CHECK((list[0].candidates[0].build == "3d/a" && list[0].candidates[1].build == "3d/b"));
  CHECK((list[0].candidates[0].reading == std::array<std::int64_t, 2>{1, 0} &&
         list[0].candidates[1].reading == std::array<std::int64_t, 2>{0, 2}));
  CHECK((list[0].origin == std::array<double, 2>{1.5, -2.0} && list[0].z == 0.25));
  CHECK((list[0].frame == std::array<double, 4>{0.0, 1.0, -1.0, 0.0} &&
         list[0].substrate_side == -1));
  CHECK(list[0].owned_slots == std::vector<int>{0, 2});
  const std::vector<std::pair<std::string, std::function<void(json &)>>> faults = {
      {"owners not increasing", [](json &l) { l["Placements"][1]["Owner"] = 3; }},
      {"a field missing", [](json &l) { l["Placements"][0].erase("z"); }},
      {"a field more", [](json &l) { l["Placements"][0]["Group"] = 1; }},
      {"M not orthonormal", [](json &l) { l["Placements"][0]["M"][0][1] = 1.0 + 1e-9; }},
      {"O not finite", [](json &l) { l["Placements"][0]["O"][0] = "inf"; }},
      {"slots not increasing", [](json &l) { l["Placements"][0]["OwnedSlots"] = {2, 2}; }},
      {"a negative owner", [](json &l) { l["Placements"][0]["Owner"] = -1; }},
      {"no candidate", [](json &l) { l["Placements"][0]["Candidates"] = json::array(); }},
      {"a candidate without its reading",
       [](json &l) { l["Placements"][0]["Candidates"][0].erase("Reading"); }},
      {"a negative i_r",
       [](json &l) { l["Placements"][0]["Candidates"][0]["Reading"][0] = -1; }},
      {"a reading of one index",
       [](json &l) { l["Placements"][0]["Candidates"][1]["Reading"] = {0}; }},
      {"SubstrateSide 0", [](json &l) { l["Placements"][0]["SubstrateSide"] = 0; }},
      {"an i_m beyond 64 bits (2^63; review MINOR-5)", [](json &l)
       { l["Placements"][0]["Candidates"][0]["Reading"][1] = std::uint64_t(1) << 63; }},
      {"another top field", [](json &l) { l["Version"] = 1; }}};
  for (const auto &[what, plant] : faults)
  {
    CAPTURE(what);
    json l = {{"Placements", {row(3), row(7)}}};
    plant(l);
    CHECK_THROWS_AS(ParsePlacementList(l), std::runtime_error);
  }
  json wide = {{"Placements", {row(3)}}};  // 2^32 + 1: held as written, not narrowed
  wide["Placements"][0]["Candidates"][0]["Reading"] = json::parse("[4294967297, 0]");
  CHECK(ParsePlacementList(wide)[0].candidates[0].reading ==
        std::array<std::int64_t, 2>{4294967297, 0});
}

// Design note 19.2's interval, read against `blocks`: owner o at the rank r with r W <= P
// w_o < (r + 1) W, the last rank P - 1 when w_o = W > 0, rank 0 when W = 0 (sums of int64).
bool OwnerBlocksByInterval(const std::vector<std::int64_t> &work, int P,
                           const std::vector<int> &blocks, std::size_t &at_end)
{
  std::int64_t W = 0, before = 0;
  for (const auto w : work)
  {
    W += w;
  }
  bool ok = blocks.size() == work.size();
  for (std::size_t o = 0; ok && o < work.size(); before += work[o], o++)
  {
    const std::int64_t r = blocks[o];
    at_end += (W > 0 && before == W);
    ok = (r >= 0 && r <= P - 1) &&
         ((W == 0)        ? r == 0
          : (before == W) ? r == P - 1
                          : (r * W <= P * before && P * before < (r + 1) * W));
  }
  return ok;
}

TEST_CASE(
    "IdentificationV2 serving: the blocks by entry hold each entry on the consecutive "
    "ranks its work spans (ruling WR-R58)",
    "[identificationv2][Serial]")
{
  // Rows 7, 2, 7, 2, 9, 2 of work 1: ordered items 1, 3, 5 (row 2), 0, 2 (row 7), 4 (row
  // 9); OwnerBlocks of six ones at three ranks is 0 0 1 1 2 2.
  const std::vector<std::int64_t> work = {1, 1, 1, 1, 1, 1}, first = {7, 2, 7, 2, 9, 2};
  CHECK(EntryBlocks(work, first, 3) == std::vector<int>{1, 0, 2, 0, 2, 1});
  // First rows already in order: OwnerBlocks's blocks, bit for bit.
  const std::vector<std::int64_t> w2 = {3, 1, 4, 1, 5}, f2 = {0, 0, 1, 1, 2};
  for (const int P : {1, 2, 4, 14})
  {
    CHECK(EntryBlocks(w2, f2, P) == OwnerBlocks(w2, P));
  }
  // THE BOUND (the stage line's count): items of random rows 0 .. E - 1 and work 0 .. 9;
  // the (rank, row) pairs held are at most E + P - 1; owner blocks of the same items hold
  // far more.
  std::mt19937 gen(20261209);
  const int E = 50, P = 16;
  std::vector<std::int64_t> w(2000), f(2000);
  for (std::size_t i = 0; i < w.size(); i++)
  {
    w[i] = static_cast<std::int64_t>(gen() % 10),
    f[i] = static_cast<std::int64_t>(gen() % E);
  }
  const auto pairs = [&](const std::vector<int> &rank)
  {
    std::set<std::pair<int, std::int64_t>> held;
    for (std::size_t i = 0; i < f.size(); i++)
    {
      held.emplace(rank[i], f[i]);
    }
    return static_cast<double>(held.size());
  };
  const double by_entry = pairs(EntryBlocks(w, f, P)), by_owner = pairs(OwnerBlocks(w, P));
  CHECK(by_entry <= E + P - 1);
  CHECK(by_owner > 4.0 * (E + P - 1));
  CHECK_THROWS(EntryBlocks(w, std::vector<std::int64_t>(3, 0), P));
}

TEST_CASE("IdentificationV2 mesh side: the owner blocks are cut by work alone",
          "[identificationv2][Serial]")
{
  // Design note 19.2: owner o to the rank r with r W <= P w_o < (r + 1) W.
  const std::vector<std::int64_t> work = {3, 1, 4, 1, 5};  // W = 14; before: 0 3 4 8 9
  CHECK(OwnerBlocks(work, 1) == std::vector<int>{0, 0, 0, 0, 0});
  CHECK(OwnerBlocks(work, 2) == std::vector<int>{0, 0, 0, 1, 1});
  CHECK(OwnerBlocks(work, 4) == std::vector<int>{0, 0, 1, 2, 2});
  CHECK(OwnerBlocks(work, 14) == std::vector<int>{0, 3, 4, 8, 9});
  CHECK(OwnerBlocks(std::vector<std::int64_t>{0, 0, 0}, 8) == std::vector<int>{0, 0, 0});
  // An owner of no work sits at the rank of the work before it; a large count does not
  // overflow (P w_o is formed in 128 bits).
  CHECK(OwnerBlocks(std::vector<std::int64_t>{5, 0, 5}, 2) == std::vector<int>{0, 1, 1});
  // An owner of no work after all the work takes the last rank, never the rank P (review
  // MAJOR-1): the review's two cases, then every owner of no work and owners of no work
  // before, between and after working ones.
  CHECK(OwnerBlocks(std::vector<std::int64_t>{5, 0}, 2) == std::vector<int>{0, 1});
  CHECK(OwnerBlocks(std::vector<std::int64_t>{3, 4, 0, 0}, 4) ==
        std::vector<int>{0, 1, 3, 3});
  CHECK(OwnerBlocks(std::vector<std::int64_t>{0, 0, 0, 0}, 3) ==
        std::vector<int>{0, 0, 0, 0});
  CHECK(OwnerBlocks(std::vector<std::int64_t>{0, 6, 0, 6, 0}, 3) ==
        std::vector<int>{0, 0, 1, 1, 2});
  const std::int64_t big = std::int64_t(1) << 60;
  CHECK(OwnerBlocks(std::vector<std::int64_t>{big, big, big, big}, 1024) ==
        std::vector<int>{0, 256, 512, 768});
  // Contiguous and non-decreasing whatever the work.
  std::vector<std::int64_t> random_work;
  for (int i = 0; i < 200; i++)
  {
    random_work.push_back((i * 7919) % 97);
  }
  const auto blocks = OwnerBlocks(random_work, 8);
  CHECK(std::is_sorted(blocks.begin(), blocks.end()));
  CHECK((blocks.front() == 0 && blocks.back() <= 7));
  // 10,000 random work vectors at 1 to 192 ranks, an owner of no work one time in three
  // (some after all the work): every rank in [0, P - 1], by 19.2's interval,
  // non-decreasing.
  std::mt19937_64 random(20261203);
  std::size_t failed = 0, unsorted = 0, at_end = 0;
  for (int t = 0; t < 10000; t++)
  {
    const int P = 1 + static_cast<int>(random() % 192);
    std::vector<std::int64_t> w(1 + random() % 40);
    for (auto &x : w)
    {
      x = (random() % 3 == 0) ? 0 : 1 + static_cast<std::int64_t>(random() % 1000);
    }
    const auto r = OwnerBlocks(w, P);
    failed += !OwnerBlocksByInterval(w, P, r, at_end);
    unsorted += !std::is_sorted(r.begin(), r.end());
  }
  CHECK(failed == 0);
  CHECK(unsorted == 0);
  CHECK(at_end > 1000);  // the owners after all the work were met
}

TEST_CASE("IdentificationV2 mesh side: the entries a rank holds are read once",
          "[identificationv2][Serial][Parallel]")
{
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  HeldEntries held;
  HoldEntries(held, StoreDir(), index, {kWindow, kCut, kWindow}, options);
  CHECK((held.reads == 2 && held.builds.size() == 2));
  CHECK((held.builds.at(kWindow).has_arrays && !held.builds.at(kWindow).refusal));
  HoldEntries(held, StoreDir(), index, {kCut, kWindow}, options);  // the same block again
  CHECK(held.reads == 2);
  HoldEntries(held, StoreDir(), index, {kCut, kS7, "3d/none"}, options);  // a new block
  CHECK((held.reads == 3 && held.builds.size() == 3 && !held.builds.contains(kWindow)));
  CHECK(held.builds.at("3d/none").refusal->check == "LISTING");
  // The work: T's rows read on the root, the same on every rank; 0 for a build not listed.
  std::vector<Placement> placements(4);
  for (const auto &[p, name] : std::vector<std::pair<int, std::string>>{
           {0, kWindow}, {1, kCut}, {2, kS7}, {3, "3d/none"}})
  {
    placements[p].owner = p;
    placements[p].candidates = {{name, {0, 0}}};
  }
  const auto work = PlacementWork(StoreDir(), index, placements, MPI_COMM_WORLD);
  CHECK(work == std::vector<std::int64_t>{4266, 7712, 8528, 0});
  // The work is the first BUILT candidate's (gap W4): the window's row NOT-BUILT, the
  // cut's.
  auto unbuilt = index;
  for (auto &r : unbuilt.rows)
  {
    r.state = (r.name == kWindow) ? "NOT-BUILT" : r.state;
  }
  placements[0].candidates = {{kWindow, {0, 0}}, {kCut, {0, 0}}};
  CHECK(PlacementWork(StoreDir(), unbuilt, placements, MPI_COMM_WORLD)[0] == 7712);
}

TEST_CASE("IdentificationV2 mesh side: a rank's index rows are the whole index's for its "
          "names (M2)",
          "[identificationv2][Serial][Parallel]")
{
  // The whole index on the root alone (the others pass an empty one, ruling WR-R58's M2);
  // each rank asks for its own names (rank 1 none; a name twice; one not listed; the
  // section key's three builds on every third rank): its rows are the whole index's rows
  // of those names in the index's order, its header the index's fields without the two
  // lists, its key refusals those of its rows' keys, and its builds read as from the whole.
  StoreReadOptions options;
  options.developer = true;
  auto whole = ReadStoreIndex(StoreDir(), options);
  REQUIRE((!whole.refusal && whole.key_refusals.empty()));
  whole.key_refusals["no such key"] = {"RANK", "a key no row holds"};
  const auto cut = std::find_if(whole.rows.begin(), whole.rows.end(),
                                [](const StoreIndexRow &r) { return r.name == kCut; });
  REQUIRE(cut != whole.rows.end());
  whole.key_refusals[cut->key] = {"RANK", "the cut's key, planted"};
  const int rank = Mpi::Rank(MPI_COMM_WORLD);
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  std::vector<std::string> names;
  if (rank != 1)
  {
    names = (rank % 2 == 0) ? std::vector<std::string>{kCut, kWindow, kCut, "3d/none"}
                            : std::vector<std::string>{kS7};
    for (const auto &row : whole.rows)
    {
      if (row.family == "SECTION" && rank % 3 == 0)
      {
        names.push_back(row.name);
      }
    }
  }
  // The store read's checked entries (the root's) give each name's box parent and files.
  const CheckedEntries checked =
      root ? StoreReadCheckedEntries(StoreDir(), options) : CheckedEntries{};
  std::map<std::string, EntryFiles> files;
  const auto mine =
      IndexRowsOfNames(root ? whole : StoreIndex{}, checked, names, MPI_COMM_WORLD, &files);
  std::vector<std::string> want, got;  // the rows' names, in the whole index's order
  for (const auto &row : whole.rows)
  {
    if (std::count(names.begin(), names.end(), row.name) > 0)
    {
      want.push_back(row.name);
    }
  }
  for (const auto &row : mine.rows)
  {
    got.push_back(row.name);
  }
  CHECK(got == want);
  CHECK((!mine.refusal && mine.test == whole.test &&
         mine.matching_radius == whole.matching_radius));
  auto fields = whole.fields;
  fields.erase("Entries3D"), fields.erase("Sections");
  CHECK(mine.fields == fields);
  const bool asks_cut = std::count(names.begin(), names.end(), kCut) > 0;
  CHECK(mine.key_refusals.size() == (asks_cut ? 1U : 0U));
  CHECK((!asks_cut || mine.key_refusals.at(cut->key).what == "the cut's key, planted"));
  for (std::size_t r = 0; r < mine.rows.size(); r++)
  {
    const auto &w =
        *std::find_if(whole.rows.begin(), whole.rows.end(),
                      [&](const StoreIndexRow &x) { return x.name == mine.rows[r].name; });
    CHECK(std::tie(w.family, w.key, w.kind, w.entry_json_sha256, w.state, w.served,
                   w.rank) == std::tie(mine.rows[r].family, mine.rows[r].key,
                                       mine.rows[r].kind, mine.rows[r].entry_json_sha256,
                                       mine.rows[r].state, mine.rows[r].served,
                                       mine.rows[r].rank));
  }
  HeldEntries a, b;
  HoldEntries(a, StoreDir(), whole, names, options);
  HoldEntries(b, StoreDir(), mine, names, options, &files);  // no entry.json opened
  REQUIRE(a.builds.size() == b.builds.size());
  for (const auto &[name, x] : a.builds)
  {
    const auto &y = b.builds.at(name);
    CHECK((x.refusal.has_value() == y.refusal.has_value() && x.entry == y.entry &&
           x.has_arrays == y.has_arrays && x.sheet == y.sheet));
  }
  // A refused index: its refusal on every rank and no row.
  StoreIndex refused;
  refused.refusal = StoreRefusal{"STAMP", "a planted refusal"};
  const auto none =
      IndexRowsOfNames(root ? refused : StoreIndex{}, checked, names, MPI_COMM_WORLD);
  CHECK((none.rows.empty() && none.refusal && none.refusal->check == "STAMP" &&
         none.refusal->what == "a planted refusal" && none.fields.is_null()));
}

TEST_CASE("IdentificationV2 mesh side: the group potentials by position",
          "[identificationv2][Serial]")
{
  // Rulings P7-R33 on arrays, WR-R83: V_k the mean of k's SHEET reads, the spread their
  // range, CONDUCTORS above kRoundOffBar (the square root of the machine epsilon, 2^-26) of
  // the drive (the excitation's largest |phi|), no floor.
  const auto b = TwoPlaneBuild();
  const double far = 1.0e6;  // a FAR-FACE or free vertex's value is never read
  auto read =
      ReadGroupPotentials(b, std::vector<double>{0.25, 0.25, 0.25, far, 1, 1, 1, far}, 1);
  CHECK((read.potential == std::vector<double>{0.25, 1.0} && !read.conductors));
  CHECK(read.spread == std::vector<double>{0.0, 0.0});
  // A planted group on two conductors (0 and 1 V): spread 1, CONDUCTORS.
  read = ReadGroupPotentials(b, std::vector<double>{0, 1, 1, far, 1, 1, 1, far}, 1);
  CHECK((read.spread[0] == 1.0 && read.potential[0] == 2.0 / 3.0 && read.conductors));
  // The bar (WR-R83): a spread just under kRoundOffBar of the drive passes, just over it
  // fails, at 1 V and at 1e-5 V (no floor: the bar scales with the drive); the operations'
  // bound (about 4e6 units of round-off) passes; the margin read is the spread over D.
  CHECK(kRoundOffBar == std::sqrt(std::numeric_limits<double>::epsilon()));
  for (const double D : {1.0, 1.0e-5})
  {
    CAPTURE(D);
    const auto spread_of = [&](double s)
    { return ReadGroupPotentials(b, std::vector<double>{0, s, 0, far, 0, 0, 0, far}, -D); };
    const auto under = spread_of(kRoundOffBar * D * (1.0 - 1.0e-6));
    CHECK((!under.conductors && under.spread_over_drive < kRoundOffBar));
    const auto over = spread_of(kRoundOffBar * D * (1.0 + 1.0e-6));
    CHECK((over.conductors && over.spread_over_drive > kRoundOffBar));
    const auto bound = spread_of(4.0e6 * std::numeric_limits<double>::epsilon() * D);
    const double eps = std::numeric_limits<double>::epsilon();
    CHECK((!bound.conductors &&
           std::abs(bound.spread_over_drive / (4.0e6 * eps) - 1.0) < 1e-6));
  }
  CHECK(read.spread_over_drive == 1.0);  // the planted group on two conductors: D itself
  // A read held by none (NaN), a group with no SHEET contact: CONDUCTORS.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  read = ReadGroupPotentials(b, std::vector<double>{0, nan, 0, far, 1, 1, 1, far}, 1);
  CHECK((read.conductors && std::isnan(read.spread[0]) && read.potential[1] == 1.0));
  auto far_only = b;
  far_only.sheet = {2, 2, 2, 2, 1, 1, 1, 0};
  read = ReadGroupPotentials(far_only, std::vector<double>{0, 0, 0, 0, 1, 1, 1, 0}, 1);
  CHECK((read.conductors && std::isnan(read.potential[0])));
  // THE SLIVER MASK (rulings WR-R27, WR-R32): a masked SHEET contact is not read (out of
  // the mean and the spread); a mask of another size is refused.
  const std::vector<double> two = {0, 1, 0, far, 1, 1, 1, far};
  const std::vector<std::uint8_t> mask = {0, 1, 0, 0, 0, 0, 0, 0};
  read = ReadGroupPotentials(b, two, 1, mask);
  CHECK((read.potential == std::vector<double>{0.0, 1.0} && !read.conductors));
  CHECK(read.spread == std::vector<double>{0.0, 0.0});
  CHECK(ReadGroupPotentials(b, two, 1).conductors);  // unmasked: the planted two conductors
  CHECK_THROWS_AS(ReadGroupPotentials(b, two, 1, std::vector<std::uint8_t>(7, 0)),
                  std::invalid_argument);
}

TEST_CASE("IdentificationV2 mesh side: the points read on the metal are the map's (WR-R50)",
          "[identificationv2][Serial]")
{
  // Group 0's SHEET contact 1 lies off the device's metal (the lookup's map did not read
  // it: unread {1}); 0 and 2 read the conductor's 0.25 exactly. As the field near the edge
  // is resolved the off-metal read departs further (0.005, 0.03, 0.3): unmasked the spread
  // turns the group CONDUCTORS beyond the round-off bar (WR-R83: at each); masked by the
  // map's rows (ContactReadMask) it reads 0.25 with spread 0 at every resolution, never
  // CONDUCTORS. Two device conductors under group 0 on read points (0 at 0, 1 at 2) stay
  // refused. A group whose every contact is unread reads none: NaN, CONDUCTORS (the lookup
  // refuses such a candidate GROUP-UNMAPPED first). RunsReadAt takes unread knots out of a
  // run's reading; a run left with none is not read by ContactRunDeparture.
  const auto b = TwoPlaneBuild();
  const double far = 1.0e6;
  const std::vector<int> unread = {1};
  const auto mask = ContactReadMask(std::vector<ContactRun>{}, 8, unread);
  CHECK(mask == std::vector<std::uint8_t>{0, 1, 0, 0, 0, 0, 0, 0});
  for (const double d : {0.005, 0.03, 0.3})
  {
    CAPTURE(d);
    const std::vector<double> v = {0.25, 0.25 - d, 0.25, far, 1, 1, 1, far};
    CHECK(ReadGroupPotentials(b, v, 1).conductors == (d > kRoundOffBar));
    const auto read = ReadGroupPotentials(b, v, 1, mask);
    CHECK(read.potential == std::vector<double>{0.25, 1.0});
    CHECK(read.spread == std::vector<double>{0.0, 0.0});
    CHECK(!read.conductors);
  }
  CHECK(ReadGroupPotentials(b, std::vector<double>{0, 0.5, 1, far, 1, 1, 1, far}, 1, mask)
            .conductors);
  const auto all = ContactReadMask(std::vector<ContactRun>{}, 8, std::vector<int>{0, 1, 2});
  const auto none = ReadGroupPotentials(
      b, std::vector<double>{0.25, 0.25, 0.25, far, 1, 1, 1, far}, 1, all);
  CHECK((none.conductors && std::isnan(none.potential[0]) && none.potential[1] == 1.0));
  // With a sliver run: the union of both masks; an unread id beyond the wall: out_of_range.
  const std::vector<ContactRun> runs = {{0, {0, 1, 2}, 1.0, true, {0, 1, 2}},
                                        {1, {4}, 0.0, false, {4}}};
  CHECK(ContactReadMask(runs, 8, unread) ==
        std::vector<std::uint8_t>{0, 1, 0, 0, 1, 0, 0, 0});
  CHECK_THROWS_AS(ContactReadMask(runs, 8, std::vector<int>{8}), std::out_of_range);
  const auto read_at = RunsReadAt(runs, unread);
  CHECK(read_at[0].reading == std::vector<int>{0, 2});
  CHECK(read_at[0].knots == runs[0].knots);
  CHECK(read_at[1].reading == runs[1].reading);
  const std::vector<std::vector<double>> phi = {{0, 9, 0, 0, 0, 0, 0, 0}}, V = {{0.0, 0.0}};
  CHECK(ContactRunDeparture(runs, phi, V, 1.0) == 3.0);  // the off-metal knot read: departs
  CHECK(ContactRunDeparture(read_at, phi, V, 1.0) == 0.0);
  const auto gone = RunsReadAt(runs, std::vector<int>{0, 1, 2});
  CHECK(gone[0].reading.empty());
  CHECK(ContactRunDeparture(gone, phi, V, 1.0) == 0.0);
}

TEST_CASE("IdentificationV2 mesh side: a group on the facing film reads the film (P7-R35)",
          "[identificationv2][Serial]")
{
  // The case the offline route failed (round 6's S7 cut w0012, +39 % MS): a group whose
  // SHEET contacts lie on the facing chip's film above a terminal of the near chip takes
  // the film's potential, read at the placed contacts on the plane they lie on. The planted
  // field is 1 on the near chip's sheet (z = 0) and 0 on the film (z = 4.8 um).
  auto serial = DeviceBox();
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  mfem::H1_FECollection fec(1, 3);
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  mfem::ParGridFunction field(&fes);
  mfem::FunctionCoefficient planted([](const mfem::Vector &x) { return 1.0 - x(2) / 4.8; });
  field.ProjectCoefficient(planted);
  HeldEntries held;
  held.builds.emplace("3d/two-plane", TwoPlaneBuild());
  Placement p;
  p.owner = 0;
  p.build = "3d/two-plane";
  const auto walls = LocatePlacedWalls(mesh, {p}, held, 1.0, kDeltaOutOverR * 1.9);
  REQUIRE((walls.drive == std::vector<std::size_t>{0}));
  const std::array<const mfem::ParGridFunction *, 1> fields = {&field};
  const auto values = EvaluatePlacedVertices(walls, fields, MPI_COMM_SELF);
  const auto read = ReadGroupPotentials(held.builds.at("3d/two-plane"), values[0], 1.0);
  CHECK(std::abs(read.potential[0]) <= 1.0e-12);        // the film's, not the terminal's
  CHECK(std::abs(read.potential[1] - 1.0) <= 1.0e-12);  // the terminal's
  CHECK(!read.conductors);
  // The FAR-FACE contact (z = 4.7) reads the field there and is not among group 0's reads.
  CHECK(std::abs(values[0][3] - (1.0 - 4.7 / 4.8)) <= 1.0e-12);
}

TEST_CASE("IdentificationV2 mesh side: only a BUILT build is placed (review MINOR-5)",
          "[identificationv2][Serial]")
{
  // The page's R10 STATE: a NOT-BUILT and a WALL build (read without a response) are not
  // placed: none of their vertices is located and their placements are counted to the
  // fallback; the BUILT build between them is placed as when alone.
  auto serial = DeviceBox();
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  HeldEntries held;
  std::vector<Placement> block;
  for (const char *state : {"NOT-BUILT", "BUILT", "WALL"})
  {
    auto b = TwoPlaneBuild();
    b.row.state = state;
    held.builds.emplace(std::string("3d/") + state, b);
    Placement p;
    p.owner = static_cast<std::int64_t>(block.size());
    p.build = std::string("3d/") + state;
    block.push_back(p);
  }
  const auto walls = LocatePlacedWalls(mesh, block, held, 1.0, kDeltaOutOverR * 1.9);
  CHECK(walls.offsets == std::vector<std::size_t>{0, 0, 8, 8});
  CHECK(walls.unplaced == std::vector<bool>{true, false, true});
  CHECK(walls.drive == std::vector<std::size_t>{0, 0, 0});
  CHECK(std::count(walls.rank.begin(), walls.rank.end(), 0) == 8);
}

TEST_CASE(
    "IdentificationV2 mesh side: T-RANK (a), the same vertex values at every rank count",
    "[identificationv2][Serial][Parallel]")
{
  const int variant = GENERATE(0, 1, 2);  // P7-R48: the box; generic; generic with Nodes
  const BoxForm form{variant > 0, variant > 1};
  CAPTURE(variant);
  StoreReadOptions options;
  options.developer = true;
  HeldEntries all;
  HoldEntries(all, StoreDir(), ReadStoreIndex(StoreDir(), options), {kWindow, kCut, kS7},
              options);
  const std::array<double, 4> I = {1, 0, 0, 1}, turn = {0, 1, -1, 0},
                              mirror = {1, 0, 0, -1};
  const std::vector<Placement> placements = {Place(0, kWindow, all, I, {0.0, 0.0}),
                                             Place(3, kCut, all, I, {0.0, 0.0}),
                                             Place(5, kWindow, all, turn, {5.0, -3.0}),
                                             Place(8, kWindow, all, mirror, {-4, 6}, 1.5),
                                             Place(9, kS7, all, I, {1.0, 2.0}),
                                             Place(12, kCut, all, turn, {-1.0, 0.5})};
  // The reference: the whole mesh on one process.
  auto whole_serial = DeviceBox(false, form);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  HeldEntries held_whole;
  const auto reference = RunMeshSide(whole, placements, held_whole);
  REQUIRE(reference.records.size() == 3 * placements.size());
  CHECK(reference.drive == std::vector<std::int64_t>(placements.size(), 0));
  // Strictly inside one cell (every barycentric coordinate above 1e-6), and the values the
  // planted quadratic's at the placed points (page H2) within 1e-12 of the largest.
  std::vector<std::vector<bool>> interior;
  std::size_t at = 0, inside = 0;
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    const auto &X = all.builds.at(placements[p].build).stored.X;
    const auto &values = reference.records[3 * p].vertex_values;
    REQUIRE(values.size() == X.size() / 3);
    interior.emplace_back(values.size());
    for (std::size_t v = 0; v < values.size(); v++, at++)
    {
      const double *r = reference.reference.data() + 3 * at;
      interior[p][v] = std::min({1.0 - r[0] - r[1] - r[2], r[0], r[1], r[2]}) > 1.0e-6;
      inside += interior[p][v];
      const auto &[o, M, z] =
          std::tie(placements[p].origin, placements[p].frame, placements[p].z);
      mfem::Vector x(3);
      x(0) = o[0] + (X[3 * v] * M[0] + X[3 * v + 1] * M[2]);
      x(1) = o[1] + (X[3 * v] * M[1] + X[3 * v + 1] * M[3]);
      x(2) = X[3 * v + 2] + z;
      CHECK(std::abs(values[v] - Quadratic(x)) <= 1.0e-12 * 10.0);
    }
  }
  CHECK(inside > at / 2);
  CHECK(reference.records[0].group_potentials.size() == 1);
  CHECK(reference.records[12].group_potentials.size() == 3);  // S7's three groups

  CompareAtThisRankCount(placements, reference, interior, inside, at, form);
}

TEST_CASE("IdentificationV2 mesh side: T-RANK (c), a wall at the domain's wall",
          "[identificationv2][Serial][Parallel]")
{
  const int variant = GENERATE(0, 1, 2);  // P7-R48: the box; generic; generic with Nodes
  const BoxForm form{variant > 0, variant > 1};
  CAPTURE(variant);
  // Design note 19.9, 19.8 (6): the window's x-max face (331 vertices) placed on the
  // domain's wall x = 30 um, beyond it by DELTA_OUT / 2 (served by the nearest boundary
  // cell's polynomial extended) and by 2 DELTA_OUT (held by none: DRIVE); DELTA_OUT = 0.019
  // um.
  StoreReadOptions options;
  options.developer = true;
  HeldEntries all;
  HoldEntries(all, StoreDir(), ReadStoreIndex(StoreDir(), options), {kWindow}, options);
  const auto &X = all.builds.at(kWindow).stored.X;
  double lo = X[0], hi = X[0];
  std::size_t face = 0;
  for (std::size_t v = 0; v < X.size() / 3; v++)
  {
    lo = std::min(lo, X[3 * v]);
    hi = std::max(hi, X[3 * v]);
  }
  for (std::size_t v = 0; v < X.size() / 3; v++)
  {
    face += (X[3 * v] == hi);
  }
  REQUIRE(face == 331);
  const double delta_out = kDeltaOutOverR * 1.9, half = 0.5 * (hi - lo);
  const std::array<double, 4> I = {1, 0, 0, 1};
  const std::vector<Placement> placements = {
      Place(0, kWindow, all, I, {30.0 - half, 0.0}),
      Place(1, kWindow, all, I, {30.0 - half + 0.5 * delta_out, 1.0}),
      Place(2, kWindow, all, I, {30.0 - half + 2.0 * delta_out, -1.0})};
  auto whole_serial = DeviceBox(false, form);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  HeldEntries held_whole;
  const auto reference = RunMeshSide(whole, placements, held_whole);
  CHECK(reference.drive == std::vector<std::int64_t>{0, 0, 331});
  std::vector<std::vector<bool>> interior;
  std::array<std::size_t, 3> second_pass = {0, 0, 0};
  std::size_t at = 0;
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    const auto &values = reference.records[3 * p].vertex_values;
    const auto &outside = reference.records[3 * p + 2].vertex_values;
    interior.emplace_back(values.size(), false);
    for (std::size_t v = 0; v < values.size(); v++, at++)
    {
      const bool on_face = X[3 * v] == hi;
      mfem::Vector x(3);
      x(0) = placements[p].origin[0] + X[3 * v];
      x(1) = placements[p].origin[1] + X[3 * v + 1];
      x(2) = X[3 * v + 2];
      second_pass[p] += (outside[v] > 0.0);
      if (p == 2 && on_face)
      {
        CHECK((std::isnan(values[v]) && outside[v] > delta_out));
        continue;
      }
      CHECK(outside[v] <= ((p == 1 && on_face) ? 0.6 * delta_out : 1.0e-9));
      CHECK(std::abs(values[v] - Quadratic(x)) <= 1.0e-12 * 10.0);
    }
  }
  CHECK((second_pass[1] == 331 && second_pass[2] == 331));
  CompareAtThisRankCount(placements, reference, interior, 0, at, form);
}

TEST_CASE("IdentificationV2 mesh side: T-RANK (d), a generic frame placed by H2 unfused",
          "[identificationv2][Serial][Parallel]")
{
  const int variant = GENERATE(0, 1, 2);  // P7-R48: the box; generic; generic with Nodes
  const BoxForm form{variant > 0, variant > 1};
  CAPTURE(variant);
  // Review MINOR-1: frames that are not axis-aligned (37 and 71 degrees, one a mirror), z
  // offsets, s_z = -1 once: every placed point is page H2 evaluated without contraction,
  // bit for bit (PlacedPoint's unit is built with -ffp-contract=off; main's contracted form
  // moved the last digit); the values and keys at every rank count as T-RANK (a).
  StoreReadOptions options;
  options.developer = true;
  HeldEntries all;
  HoldEntries(all, StoreDir(), ReadStoreIndex(StoreDir(), options), {kWindow, kCut, kS7},
              options);
  const auto frame = [](double degrees, bool mirror) -> std::array<double, 4>
  {
    const double a = degrees * std::acos(-1.0) / 180.0, c = std::cos(a), s = std::sin(a);
    return {c, s, mirror ? s : -s, mirror ? -c : c};
  };
  std::vector<Placement> placements = {
      Place(1, kWindow, all, frame(37.0, false), {2.5, -1.25}, 1.75),
      Place(4, kCut, all, frame(37.0, true), {0.5, -0.5}, -0.6),
      Place(7, kS7, all, frame(71.0, false), {0.5, 1.5}, 2.25)};
  placements[1].substrate_side = -placements[1].substrate_side;  // s_z = -1
  auto whole_serial = DeviceBox(false, form);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  HeldEntries held_whole;
  const auto reference = RunMeshSide(whole, placements, held_whole);
  REQUIRE(reference.records.size() == 3 * placements.size());
  std::size_t total = 0;
  for (const auto &q : placements)
  {
    total += all.builds.at(q.build).stored.X.size();
  }
  REQUIRE((reference.points.size() == total && reference.reference.size() == total));
  std::vector<std::vector<bool>> interior;
  std::size_t at = 0, inside = 0, unfused = 0, contracted_differs = 0;
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    const auto &q = placements[p];
    const auto &b = all.builds.at(q.build);
    const double z0 = b.entry.at("frame").at("z0").get<double>();
    const int s_z = (q.substrate_side == b.entry.at("substrate_side").get<int>()) ? 1 : -1;
    interior.emplace_back(b.stored.X.size() / 3);
    for (std::size_t v = 0; v < b.stored.X.size() / 3; v++, at++)
    {
      const double *x = &b.stored.X[3 * v], *r = reference.reference.data() + 3 * at;
      const auto want = UnfusedPlacedPoint(q.origin, q.frame, q.z, s_z, z0, x);
      unfused += std::memcmp(reference.points.data() + 3 * at, want.data(), 24) == 0;
      contracted_differs +=
          q.origin[0] + std::fma(x[0], q.frame[0], x[1] * q.frame[2]) != want[0];
      interior[p][v] = std::min({1.0 - r[0] - r[1] - r[2], r[0], r[1], r[2]}) > 1.0e-6;
      inside += interior[p][v];
    }
  }
  CHECK(unfused == at);           // every placed point bit for bit
  CHECK(contracted_differs > 0);  // a contracted form moves some: the case sees it
  CHECK(inside > at / 2);
  CompareAtThisRankCount(placements, reference, interior, inside, at, form);
  // The composed frame at a generic angle (O_r off the origin, M_r a rotation; z0 0.37):
  // ComposePlacedFrame and PlacedPoint equal H2 unfused on S7's every vertex.
  StoredBuild toy;
  toy.entry = json::parse(R"({"frame": {"z0": 0.37}, "substrate_side": 1,
      "problem": {"frames": [{"O": [1.3, -0.7], "M": [[0.0, 1.0], [-1.0, 0.0]]}]}})");
  const auto Mr = frame(23.0, false);
  toy.entry["problem"]["frames"][0]["M"] = {{Mr[0], Mr[1]}, {Mr[2], Mr[3]}};
  auto q = placements[2];
  q.substrate_side = -1;  // s_z = -1
  const auto h = ComposePlacedFrame(q, {0, 0}, toy);
  REQUIRE(h);
  const auto [Op, Mp] = UnfusedComposedFrame({1.3, -0.7}, Mr, q.origin, q.frame);
  CHECK((h->origin == Op && h->frame == Mp && h->s_z == -1));
  const auto &X = all.builds.at(kS7).stored.X;
  std::size_t composed = 0;
  for (std::size_t v = 0; v < X.size() / 3; v++)
  {
    composed +=
        PlacedPoint(*h, &X[3 * v]) == UnfusedPlacedPoint(Op, Mp, q.z, -1, 0.37, &X[3 * v]);
  }
  CHECK(composed == X.size() / 3);
}

TEST_CASE("IdentificationV2 mesh side: the vertex values in the binary64 dump",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 14 (MAJOR-3): the owners' records gathered on the root and written as the
  // per-owner dump: vertex_values.npy holds every value bit for bit, by its offsets.
  StoreReadOptions options;
  options.developer = true;
  HeldEntries all;
  HoldEntries(all, StoreDir(), ReadStoreIndex(StoreDir(), options), {kWindow, kCut},
              options);
  const std::array<double, 4> I = {1, 0, 0, 1};
  const std::vector<Placement> placements = {Place(4, kCut, all, I, {0.0, 0.0}),
                                             Place(6, kWindow, all, I, {2.0, -1.0})};
  auto serial = DeviceBox();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  HeldEntries held;
  const auto run = RunMeshSide(mesh, placements, held);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(run.records.empty());
    return;
  }
  REQUIRE(run.records.size() == 6);
  const auto files = OwnerDumpFiles(run.records);
  const auto values = npy::Float64Values(npy::ParseNpy(files.at("vertex_values.npy")));
  const auto offsets = npy::ParseNpy(files.at("vertex_values_offsets.npy"));
  std::vector<std::int64_t> at(offsets.shape[0]);
  std::memcpy(at.data(), offsets.data.data(), at.size() * sizeof(std::int64_t));
  REQUIRE(at == std::vector<std::int64_t>{0, 3898, 7796, 11694, 13872, 16050, 18228});
  for (std::size_t r = 0; r < run.records.size(); r++)
  {
    const auto &v = run.records[r].vertex_values;
    CHECK(std::memcmp(values.data() + at[r], v.data(), v.size() * sizeof(double)) == 0);
  }
}

TEST_CASE("IdentificationV2 mesh side: the gather orders the owners' records",
          "[identificationv2][Serial][Parallel]")
{
  // Records handed out of order on every rank (owners and fields descending, the higher
  // ranks' owners first): the root holds them all by (owner, field), every value intact.
  const int rank = Mpi::Rank(MPI_COMM_WORLD), np = Mpi::Size(MPI_COMM_WORLD);
  std::vector<OwnerDumpRecord> mine;
  for (int k = 2; k >= 0; k--)
  {
    for (int field = 1; field >= 0; field--)
    {
      const std::int64_t owner = 10 * (np - rank) + k;
      mine.push_back({owner,
                      field,
                      "3d/e" + std::to_string(owner),
                      std::vector<double>(k + 1, 0.5 * owner + field),
                      {},
                      {double(field)}});
      mine.back().energies = {{"SA", 1.0 * owner}, {"MS", -0.0}};
    }
  }
  const auto all = GatherOwnerDumpRecords(mine, MPI_COMM_WORLD);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(all.empty());
    return;
  }
  REQUIRE(all.size() == 6 * static_cast<std::size_t>(np));
  for (std::size_t i = 0; i < all.size(); i++)
  {
    const auto &r = all[i];
    const std::int64_t owner = 10 * (1 + static_cast<std::int64_t>(i) / 6) + (i % 6) / 2;
    CHECK((r.owner == owner && r.field == static_cast<int>(i % 2)));
    CHECK((r.entry == "3d/e" + std::to_string(owner) && r.group_potentials.size() == 1));
    CHECK(r.vertex_values == std::vector<double>(owner % 10 + 1, 0.5 * owner + r.field));
    CHECK((r.energies.size() == 2 && std::signbit(r.energies[1].energy)));
  }
}

TEST_CASE("IdentificationV2 mesh side: the placement's frame from the reading pair (H2)",
          "[identificationv2][Serial]")
{
  // Page H2 on the product library's REP (a stand-in problem record of two readings, the
  // second a reflection): M_p = M_r^T M_m, O_p = O_m - O_r M_p, z_u = z_m + s_z (z - z0),
  // a normal by M_p and s_z; a pair outside the readings composes none (READING); a
  // converted entry is placed by O_r = 0, M_r = I and its one reading (gap W1).
  StoreReadOptions options;
  const fs::path product = StoreDir().parent_path() / "store-product";
  const auto index = ReadStoreIndex(product, options);
  REQUIRE(!index.refusal);
  const auto rep = *std::find_if(index.rows.begin(), index.rows.end(), [](const auto &r)
                                 { return r.family == "3D" && r.rank.has_value(); });
  HeldEntries held;
  HoldEntries(held, product, index, {rep.name}, options);
  const auto &b = held.builds.at(rep.name);
  REQUIRE((!b.refusal && b.has_arrays));
  const auto &f1 = b.entry.at("problem").at("frames")[1];
  const std::array<double, 2> Or = {f1.at("O")[0].get<double>(),
                                    f1.at("O")[1].get<double>()};
  REQUIRE(f1.at("M") == json({{0.0, 1.0}, {1.0, 0.0}}));
  Placement p;
  p.origin = {3.0, -2.0};
  p.frame = {0.0, 1.0, -1.0, 0.0};  // M_m: a rotation by 90 degrees
  p.z = 7.5;
  p.substrate_side = -b.entry.at("substrate_side").get<int>();  // the other side: s_z = -1
  const auto f = ComposePlacedFrame(p, {1, 0}, b);
  REQUIRE(f);
  CHECK(f->frame == std::array<double, 4>{-1.0, 0.0, 0.0, 1.0});  // M_r^T M_m: a mirror
  CHECK(f->s_z == -1);
  const double z0 = b.entry.at("frame").at("z0").get<double>();
  for (std::size_t v = 0; v < b.stored.X.size() / 3; v += 997)
  {
    const double *x = &b.stored.X[3 * v];
    const double y[2] = {x[1] - Or[1],
                         x[0] - Or[0]};  // (x - O_r) M_r^T, M_r = [[0,1],[1,0]]
    const auto u = PlacedPoint(*f, x);
    CHECK(std::abs(u[0] - (3.0 - y[1])) <= 1e-12 * (1.0 + std::abs(u[0])));
    CHECK(std::abs(u[1] - (-2.0 + y[0])) <= 1e-12 * (1.0 + std::abs(u[1])));
    CHECK(u[2] == 7.5 - (x[2] - z0));
  }
  const double e1[3] = {1.0, 0.0, 0.0}, ez[3] = {0.0, 0.0, 1.0};
  CHECK(PlacedNormal(*f, e1) == std::array<double, 3>{-1.0, 0.0, 0.0});
  CHECK(PlacedNormal(*f, ez) == std::array<double, 3>{0.0, 0.0, -1.0});
  CHECK(!ComposePlacedFrame(p, {2, 0}, b));   // REP holds two readings
  CHECK(!ComposePlacedFrame(p, {0, -1}, b));  // i_m below 0
  HeldEntries test_held;
  StoreReadOptions developer;
  developer.developer = true;
  const auto test_index = ReadStoreIndex(StoreDir(), developer);
  HoldEntries(test_held, StoreDir(), test_index, {kWindow}, developer);
  const auto &w = test_held.builds.at(kWindow);
  p.substrate_side = w.entry.at("substrate_side").get<int>();
  const auto g = ComposePlacedFrame(p, {0, 3}, w);
  REQUIRE(g);
  CHECK((g->frame == p.frame && g->origin == p.origin && g->s_z == 1));
  CHECK(!ComposePlacedFrame(p, {1, 0}, w));
  // A reading frame not symmetric (M_r a rotation, O_r off the origin): M_p = M_r^T M_m,
  // O_p = O_m - O_r M_p, by hand.
  StoredBuild toy;
  toy.entry = json::parse(R"({"frame": {"z0": 0.5}, "substrate_side": 1,
      "problem": {"frames": [{"O": [1.0, 2.0], "M": [[0.0, 1.0], [-1.0, 0.0]]}]}})");
  Placement q;
  q.origin = {10.0, 20.0};  // M_m = I, z_m = 0, the same substrate side
  const auto h = ComposePlacedFrame(q, {0, 0}, toy);
  REQUIRE(h);
  CHECK(h->frame == std::array<double, 4>{0.0, -1.0, 1.0, 0.0});  // M_r^T
  CHECK(h->origin == std::array<double, 2>{10.0 - 2.0, 20.0 + 1.0});
  const double x[3] = {1.0, 2.0, 0.75};  // O_r itself lands on O_m
  CHECK(PlacedPoint(*h, x) == std::array<double, 3>{10.0, 20.0, 0.25});
}

TEST_CASE("IdentificationV2 mesh side: a refused candidate is passed over (I3, P7-R36)",
          "[identificationv2][Serial]")
{
  // The first candidate in rank that is BUILT, read whole and not refused serves, its pair
  // composing a frame; one refused (here JSON-SHA, READING) is passed over, its word kept;
  // a NOT-BUILT row, a section, a row not served in a product library are never read; a box
  // entry (I4: never offered) is passed over (review MINOR-4); none serving: NOT-BUILT
  // where no candidate's row is BUILT, else STAMP.
  StoreReadOptions options;
  const fs::path product = StoreDir().parent_path() / "store-product";
  auto index = ReadStoreIndex(product, options);
  REQUIRE(!index.refusal);
  std::string rep, box, sec;
  for (const auto &r : index.rows)
  {
    if (r.family == "3D")
    {
      (r.rank ? rep : box) = r.name;  // BOX, built for a box, has no rank
    }
    sec = (r.family == "SECTION" && r.rank) ? r.name : sec;
  }
  REQUIRE((!rep.empty() && !box.empty() && !sec.empty()));
  const auto served = [&](const StoreIndex &idx, std::vector<PlacementCandidate> candidates)
  {
    std::vector<Placement> block(1);
    block[0].candidates = std::move(candidates);
    HeldEntries held;
    ServeCandidates(block, held, product, idx, options);
    return std::tuple{block[0].build, block[0].reading, block[0].fallback, held.reads};
  };
  using Words = std::vector<std::string>;
  const auto passed = [&](const StoreIndex &idx, const fs::path &store,
                          std::vector<PlacementCandidate> candidates,
                          bool developer = false)
  {
    std::vector<Placement> block(1);
    block[0].candidates = std::move(candidates);
    HeldEntries held;
    StoreReadOptions read;
    read.developer = developer;
    ServeCandidates(block, held, store, idx, read);
    return std::pair{block[0].build, block[0].passed_over};
  };
  CHECK(served(index, {{rep, {1, 0}}, {box, {0, 0}}}) ==
        std::tuple{rep, std::array<std::int64_t, 2>{1, 0}, std::string(), std::size_t(1)});
  CHECK(served(index, {{"3d/none", {0, 0}}, {rep, {2, 0}}, {box, {1, 4}}}) ==
        std::tuple{std::string(), std::array<std::int64_t, 2>{0, 0}, std::string("STAMP"),
                   std::size_t(2)});
  CHECK(passed(index, product, {{"3d/none", {0, 0}}, {rep, {2, 0}}, {box, {1, 4}}}) ==
        std::pair{std::string(), Words{"LISTING", "READING", "BOX"}});
  auto damaged = index;  // REP's entry.json against another sha256: JSON-SHA at its read
  for (auto &r : damaged.rows)
  {
    r.entry_json_sha256 = (r.name == rep) ? std::string(64, '0') : r.entry_json_sha256;
  }
  CHECK(passed(damaged, product, {{rep, {0, 0}}, {box, {0, 0}}}) ==
        std::pair{std::string(), Words{"JSON-SHA", "BOX"}});
  CHECK(std::get<2>(served(damaged, {{rep, {0, 0}}})) == "STAMP");
  auto unbuilt = index;  // BOX's row NOT-BUILT: never read, the answer NOT-BUILT
  for (auto &r : unbuilt.rows)
  {
    r.state = (r.name == box) ? "NOT-BUILT" : r.state;
  }
  CHECK(served(unbuilt, {{box, {0, 0}}}) ==
        std::tuple{std::string(), std::array<std::int64_t, 2>{0, 0},
                   std::string("NOT-BUILT"), std::size_t(0)});
  CHECK(served(unbuilt, {{box, {0, 0}}, {rep, {0, 0}}}) ==
        std::tuple{rep, std::array<std::int64_t, 2>{0, 0}, std::string(), std::size_t(1)});
  // [a NOT-BUILT, a refused BUILT]: STAMP (W3), not NOT-BUILT
  auto refused_after = unbuilt;
  for (auto &r : refused_after.rows)
  {
    r.entry_json_sha256 = (r.name == rep) ? std::string(64, '0') : r.entry_json_sha256;
  }
  CHECK(served(refused_after, {{box, {0, 0}}, {rep, {0, 0}}}) ==
        std::tuple{std::string(), std::array<std::int64_t, 2>{0, 0}, std::string("STAMP"),
                   std::size_t(1)});
  CHECK(passed(refused_after, product, {{box, {0, 0}}, {rep, {0, 0}}}).second ==
        Words{"NOT-BUILT", "JSON-SHA"});
  auto unserved = index;  // REP's row not served (a product library): never read
  for (auto &r : unserved.rows)
  {
    r.served = (r.name == rep) ? false : r.served;
  }
  CHECK(served(unserved, {{rep, {0, 0}}}) ==
        std::tuple{std::string(), std::array<std::int64_t, 2>{0, 0}, std::string("STAMP"),
                   std::size_t(0)});
  CHECK(passed(unserved, product, {{rep, {0, 0}}}).second == Words{"SERVED"});
  CHECK(passed(index, product, {{sec, {0, 0}}, {rep, {0, 0}}}) ==
        std::pair{rep, Words{"FAMILY"}});
  CHECK(served(index, {{sec, {0, 0}}, {rep, {0, 0}}}) ==  // the section never read
        std::tuple{rep, std::array<std::int64_t, 2>{0, 0}, std::string(), std::size_t(1)});
  // A test library (no row served): its first candidate composing no frame is passed over
  // to the next, which serves.
  StoreReadOptions developer;
  developer.developer = true;
  const auto test_index = ReadStoreIndex(StoreDir(), developer);
  CHECK(passed(test_index, StoreDir(), {{kWindow, {1, 0}}, {kCut, {0, 0}}}, true) ==
        std::pair{kCut, Words{"READING"}});
}

TEST_CASE("IdentificationV2 mesh side: the work read from T's headers alone (MINOR-7)",
          "[identificationv2][Serial]")
{
  // PALACE_IDV2_P7D_WORKSTORE: a store of many listed builds (lane idv2-p7d's
  // bin/p7d_work_store.py); PALACE_IDV2_P7D_WORKMODE "header" (PlacementWork: T's local
  // and NPY headers alone) or "whole" (the read before commit p7-4d (3): every used archive
  // whole by ReadNpzMembers). One placement a build; the seconds printed, the peak memory
  // the process's; both modes give the same work. Skipped without the store.
  const char *dir = std::getenv("PALACE_IDV2_P7D_WORKSTORE");
  const char *mode = std::getenv("PALACE_IDV2_P7D_WORKMODE");
  if (!dir || !mode)
  {
    SKIP("PALACE_IDV2_P7D_WORKSTORE or PALACE_IDV2_P7D_WORKMODE is not set");
  }
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(dir, options);
  REQUIRE(!index.refusal);
  std::vector<Placement> placements(index.rows.size());
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    placements[p].owner = static_cast<std::int64_t>(p);
    placements[p].candidates = {{index.rows[p].name, {0, 0}}};
  }
  const auto t0 = std::chrono::steady_clock::now();
  std::vector<std::int64_t> work(placements.size(), 0);
  if (std::string(mode) == "header")
  {
    work = PlacementWork(dir, index, placements, MPI_COMM_SELF);
  }
  else
  {
    for (std::size_t p = 0; p < placements.size(); p++)
    {
      for (const auto &m :
           npy::ReadNpzMembers(fs::path(dir) / index.rows[p].name / "entry.npz"))
      {
        work[p] = (m.name == "T.npy") ? npy::ParseNpyHeader(m.file).shape[0] : work[p];
      }
    }
  }
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::int64_t total = 0;
  for (const auto w : work)
  {
    CHECK(w > 0);
    total += w;
  }
  std::printf("IDV2 P7D WORK %s: %zu builds, %lld triangles, %.3f s\n", mode, work.size(),
              static_cast<long long>(total), seconds);
}
