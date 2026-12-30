// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2split.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
using namespace palace::identv2::owners;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

// PACKAGE P4, COMMIT 5 (design note version 7, 8.6, 11; rulings P4-R41, P4-R42; the lane's
// CONTRACT-56): the mesh unit and the owner cells' stage at the seam.

fs::path FixtureDir(const std::string &name)
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

json ReadJson(const fs::path &path)
{
  std::ifstream in(path);
  return json::parse(in);
}

// A shared metal fixture's configuration as the seam's tests read it (P5's form), the mesh
// unit 3.8 um (k = 3.8, R = 0.5 = 1.9 um).
IoData FixtureIoData(const std::string &name, const fs::path &output)
{
  const json config = ReadJson(FixtureDir(name) / "config.json");
  IoData iodata(Units(1.0, 1.0));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    auto &m = iodata.domains.materials.emplace_back();
    m.attributes = material["Attributes"].get<std::vector<int>>();
    m.epsilon_r.s.fill(material["Permittivity"].get<double>());
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.units = Units(1.0e-6, 3.8e-6);
  iodata.model.mesh = (FixtureDir(name) / "mesh.msh2").string();
  iodata.problem.output = output.string();
  iodata.problem.type = ProblemType::ELECTROSTATIC;  // C6's density degree 2 (p - 1) = 0
  return iodata;
}

// A typed Dielectric entry with EdgeDistances (ruling 1738's selection takes it) on the
// given attributes, with an optional Region box.
void AddTarget(IoData &iodata, int index, InterfaceDielectric type,
               std::vector<int> attributes,
               std::optional<std::array<double, 6>> box = std::nullopt)
{
  auto &d = iodata.boundaries.postpro.dielectric[index];
  d.type = type;
  d.attributes = std::move(attributes);
  d.edge_distances = {0.1};
  if (box)
  {
    config::InterfaceDielectricData::RegionData r;
    r.box_min = std::array<double, 3>{(*box)[0], (*box)[1], (*box)[2]};
    r.box_max = std::array<double, 3>{(*box)[3], (*box)[4], (*box)[5]};
    d.region = r;
  }
}

std::set<std::string> NamesIn(const fs::path &dir)
{
  std::set<std::string> names;
  for (const auto &e : fs::directory_iterator(dir))
  {
    names.insert(e.path().filename().string());
  }
  return names;
}

fs::path OnePass(const fs::path &output)
{
  const fs::path dumps = output / "diagnostics" / "identification-v2";
  const auto passes = NamesIn(dumps);
  REQUIRE(passes.size() == 1);
  return dumps / *passes.begin();
}

std::string BytesOf(const fs::path &p)
{
  std::ifstream in(p, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), {});
}

template <typename T>
std::vector<T> NpyValues(const fs::path &p)
{
  const auto a = npy::ParseNpy(BytesOf(p));
  std::vector<T> v(a.data.size() / sizeof(T));
  std::memcpy(v.data(), a.data.data(), a.data.size());
  return v;
}

// THE HAND GEOMETRY of the stored-input and rank cases: one open straight kept chain along
// x (nodes x = 0, 2, 4; the metal at +y), a T2 owner on [2, 4] (row 0) and a T1 owner on
// [0, 2] (row 1, claim 0: the canonical order reverses the rows); R = 0.5, delta = 1e-9;
// the face z = 0 over [-1, 5] x [-1, 1] as 24 triangles of unit squares and one far element
// left CURVED (x in [10, 11], area 0.5), all in entries 0, 1 and 2; entry 1 boxed by x in
// [1.5, 3) (both owners cross it), entry 2 by x in [-5, 2.25) (the T1 owner wholly inside).
OwnerCellsRootInput HandRoot()
{
  OwnerCellsRootInput in;
  KeptChain c;
  c.x = {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {4.0, 0.0, 0.0}};
  c.xi = {0.0, 2.0, 4.0};
  c.length = 4.0;
  c.n_metal = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
  in.chains.push_back(c);
  OwnerRecord t1, t2;
  t1.tier = Tier::kSectionHome;
  t1.spans = {{0, 0.0, 2.0}};
  t1.owner_id = 0;
  t1.prov = {0};
  t2.tier = Tier::kCornerMember;
  t2.spans = {{0, 2.0, 4.0}};
  t2.owner_id = 1;
  t2.prov = {7};
  in.owners = {t2, t1};
  in.raw = {0, 0};
  in.R = 0.5;
  in.delta = 1e-9;
  return in;
}

std::vector<TargetEntry> HandEntries()
{
  std::vector<TargetEntry> e(3);
  for (int i = 0; i < 3; i++)
  {
    e[i].index = i + 1;
    e[i].boxed = (i > 0);
    e[i].box.axis_box = (i > 0);
  }
  e[1].box.lo = {1.5, -10.0, -10.0};
  e[1].box.hi = {3.0, 10.0, 10.0};
  e[2].box.lo = {-5.0, -10.0, -10.0};
  e[2].box.hi = {2.25, 10.0, 10.0};
  return e;
}

std::vector<TargetElement> HandElements()
{
  std::vector<TargetElement> out;
  for (int i = -1; i < 5; i++)
  {
    for (int j = -1; j < 1; j++)
    {
      const Point3 a{double(i), double(j), 0.0}, b{i + 1.0, double(j), 0.0},
          c{i + 1.0, j + 1.0, 0.0}, d{double(i), j + 1.0, 0.0};
      out.push_back({{a, b, c}, {0, 1, 2}, true, false});
      out.push_back({{a, c, d}, {0, 1, 2}, true, false});
    }
  }
  out.push_back(
      {{{10.0, 0.0, 0.0}, {11.0, 0.0, 0.0}, {10.0, 1.0, 0.0}}, {0, 1, 2}, false, false});
  return out;
}

// The two stations of the T1 owner's stretch (cells [0, 1) and [1, 2]), P3b's columns.
StationList HandStations()
{
  StationList st;
  for (int k = 0; k < 2; k++)
  {
    st.claim_kind.push_back(0);
    st.stretch.push_back(0);
    st.claim.push_back(0);
    st.chain.push_back(0);
    st.s.push_back(k + 0.5);
    st.s_lo.push_back(double(k));
    st.s_hi.push_back(k + 1.0);
    st.sub_stretch.push_back(0);
    st.x.push_back({k + 0.5, 0.0, 0.0});
    st.u.push_back({1.0, 0.0, 0.0});
    st.n_m.push_back({0.0, 1.0, 0.0});
    st.n_z.push_back({0.0, 0.0, 1.0});
  }
  return st;
}

}  // namespace

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 owner cells at the seam: the same files at every rank count",
    "[identificationv2][Serial][Parallel]")
{
  // Commit 5 (note 8.4, 8.6; T-RANK's form): RouteIdentification on the shared metal
  // fixture M1 (two sheets and a post in a box) over the ranks of the run and over
  // MPI_COMM_SELF on every rank (the one-rank reference): two target entries on the sheets'
  // faces, one of them boxed by a Region cutting the lower sheet at x = 2.5. The stage's
  // files are byte-equal across the two; its ledger closes per entry; its counts and names
  // are as stated.
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  const auto seam = [&](MPI_Comm comm, const std::string &out)
  {
    IoData iodata = FixtureIoData("M1", temp_dir / out);
    AddTarget(iodata, 1, InterfaceDielectric::MA, {10, 11, 12});
    AddTarget(iodata, 2, InterfaceDielectric::MS, {10, 11},
              std::array{0.0, 0.0, 0.0, 2.5, 5.0, 5.0});
    mfem::Mesh serial(iodata.model.mesh);
    mfem::ParMesh mesh(comm, serial);
    RouteIdentification(request, iodata, mesh, {0.5});
  };
  seam(MPI_COMM_WORLD, "world");
  seam(MPI_COMM_SELF, "self");
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  const fs::path world = OnePass(temp_dir / "world"), self = OnePass(temp_dir / "self");
  const auto names = NamesIn(world);
  for (const auto name : kOwnerCellsDumpFileNames)
  {
    CAPTURE(name);
    REQUIRE(names.count(std::string(name)) == 1);
    CHECK(BytesOf(world / name) == BytesOf(self / name));
  }
  const json m = json::parse(BytesOf(world / "owner-cells.json"));
  REQUIRE(m["entries"].size() == 2);
  for (const auto &e : m["entries"])
  {
    CAPTURE(e.dump());
    CHECK(e["face"].get<double>() > 0.0);
    CHECK(e["closure_relative"].get<double>() <= 1e-12);
    // P4-R46 (F3): a box row books its copies' area and closes as the whole row does.
    CHECK(e["box_closure_relative"].get<double>() <= 1e-12);
    CHECK((e["boxed"].get<bool>()
               ? e["box_face"].get<double>() > 0.0 &&
                     e["box_face"].get<double>() < e["face"].get<double>()
               : e["box_face"].get<double>() == 0.0));
  }
  CHECK(m["counts"]["CURVED-TARGET-ELEMENT"].get<std::int64_t>() == 0);
  CHECK(m["counts"]["DEGENERATE-TARGET-ELEMENT"].get<std::int64_t>() == 0);
  CHECK(m["constants"]["density_degree"].get<int>() == 0);  // C6: 2 (p - 1), p = 1
  CHECK(m["counts"]["target_elements"].get<std::int64_t>() == 52);
  CHECK(m["counts"]["owners"].get<std::int64_t>() > 0);
  const json run = json::parse(BytesOf(world / "stage.json"));
  CHECK(run["owner_cells"]["seconds"].get<double>() >= 0.0);
  // The faces (mesh units^2, k = 3.8: x 14.44): entry 1 the 52 triangles of the two sheets
  // (8 each: a 3 x 3 square less the post's 1 x 1) and the post (10); entry 2 the sheets.
  CHECK(std::abs(m["entries"][0]["face"].get<double>() - 26.0 * 14.44) <= 1e-9);
  CHECK(std::abs(m["entries"][1]["face"].get<double>() - 16.0 * 14.44) <= 1e-9);
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 owner cells: a raw owner of the split stage is booked by cause",
    "[identificationv2][Serial][Parallel]")
{
  // P4-R41 (2), P4-R42 (2): fixture M8's flagged claims make P5's owner raw
  // (STATION-CHECK); it stays in the owner segments, its parts are booked under its cause
  // and not as its cell (its OwnerCells.area 0), and the ledger closes.
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  IoData iodata = FixtureIoData("M8", temp_dir / "m8");
  AddTarget(iodata, 1, InterfaceDielectric::MA, {10});
  mfem::Mesh serial(iodata.model.mesh);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  RouteIdentification(request, iodata, mesh, {0.5});
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  const fs::path pass = OnePass(temp_dir / "m8");
  const json m = json::parse(BytesOf(pass / "owner-cells.json"));
  const json split = json::parse(BytesOf(pass / "split.json"));
  const auto raw_owners = split["counts"]["raw_owners"].get<std::int64_t>();
  REQUIRE(raw_owners > 0);
  CHECK(m["counts"]["RAW-STATION-CHECK owners"].get<std::int64_t>() +
            m["counts"]["RAW-SIDE owners"].get<std::int64_t>() +
            m["counts"]["RAW-OPEN-FACE owners"].get<std::int64_t>() ==
        raw_owners);
  const auto raw = NpyValues<std::uint8_t>(pass / "OwnerTable.raw.npy");
  const auto area = NpyValues<double>(pass / "OwnerCells.area.npy");
  const auto face = NpyValues<double>(pass / "OwnerCells.face.npy");
  REQUIRE(area.size() == raw.size());
  double booked = 0.0;
  for (std::size_t k = 0; k < raw.size(); k++)
  {
    CAPTURE(k);
    if (raw[k] != 0)
    {
      CHECK(area[k] == 0.0);
    }
  }
  booked = face[3] + face[4];  // slot 0's RAW-STATION-CHECK and RAW-OPEN-FACE columns
  CHECK(booked > 0.0);
  CHECK(m["entries"][0]["closure_relative"].get<double>() <= 1e-12);
}

TEST_CASE("IdentificationV2 owner cells: the stored inputs, empty and filled by hand",
          "[identificationv2][Serial]")
{
  // P4-R41 (1): box 1 (x in [1.5, 3)) crosses both owners' cells, box 2 (x in [-5, 2.25))
  // holds the T1 owner's cell wholly and crosses the T2 owner's. TODAY (no stored input)
  // the T1 owner is counted NO-STATION-DOMAIN and the T2 owner BOX-ENTRY-UNREAD; filled by
  // hand (each station's D, the T2 owner's box entry) the T1 owner's two stations are
  // classed (ACROSS: the plane x = 1.5 is normal to the edge) and the T2 owner is
  // BOX-ENTRY, or RAW-UNDECLARED without its entry. The owner table follows the canonical
  // order (the T1 owner first), the ledger closes on every whole slot with the curved
  // element's area.
  const auto root = HandRoot();
  const auto geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &root, 1.0);
  REQUIRE(geometry.stop.ok);
  REQUIRE(geometry.row == std::vector<std::int32_t>{1, 0});
  for (std::size_t k = 0; k < 2; k++)
  {
    CHECK(geometry.g.keys[k].tier == geometry.tier[k]);
    CHECK(geometry.tier[k] ==
          static_cast<std::uint8_t>(
              root.owners[static_cast<std::size_t>(geometry.row[k])].tier));
  }
  const std::int32_t t1 = 0, t2 = 1;  // canonical indices
  IoData iodata(Units(1.0, 1.0));     // C6's degree: 2 (p - 1) electrostatic, 2 p otherwise
  iodata.solver.order = 3;
  iodata.problem.type = ProblemType::ELECTROSTATIC;
  CHECK(DensityDegree(iodata) == 4);
  iodata.problem.type = ProblemType::EIGENMODE;
  CHECK(DensityDegree(iodata) == 6);
  const auto entries = HandEntries();
  const auto elements = HandElements();
  const auto rules = MfemPieceRules(0);
  const StationList stations = HandStations();
  const auto run = [&](const StoredOwnerInputs &stored)
  {
    return RunOwnerCells(MPI_COMM_SELF, entries, elements, geometry, rules, stored,
                         &stations, &root);
  };
  {
    const auto r = run({});
    REQUIRE(r.stop.ok);
    CHECK(r.counts.curved == 1);
    REQUIRE(r.crossing.size() == 3);
    for (const auto &c : r.crossing)
    {
      CAPTURE(c.entry, c.owner);
      CHECK((c.entry == 1 || c.owner == t2));
      CHECK(c.cause == (c.owner == t1 ? CrossingCause::kNoStationDomain
                                      : CrossingCause::kBoxEntryUnread));
    }
    CHECK(r.counts.crossing[0] == 1);
    CHECK(r.counts.crossing[1] == 2);
    for (std::int32_t slot : {0, 1, 2})
    {
      CAPTURE(slot);
      std::vector<double> parts;
      for (const std::int32_t label : r.ledger.Labels(slot))
      {
        (label != kLabelFace) ? parts.push_back(r.ledger.Area(slot, label)) : void();
      }
      CHECK(std::abs(r.ledger.Area(slot, kLabelFace) - 12.5) <= 1e-12 * 12.5);
      CHECK(std::abs(ExactSum(parts) - 12.5) <= 1e-12 * 12.5);
      CHECK(r.ledger.Area(slot, kLabelCurved) == 0.5);
    }
    // The boxes' copies inside (slots 3 + 1, 3 + 2): 1.5 x 2 and 3.25 x 2 of the face,
    // booked as the box row's face (P4-R46 (F3)) and closed by the copies' labels.
    for (const auto &[slot, expected] : {std::pair{4, 3.0}, std::pair{5, 6.5}})
    {
      std::vector<double> inside;
      for (const std::int32_t label : r.ledger.Labels(slot))
      {
        (label != kLabelFace) ? inside.push_back(r.ledger.Area(slot, label)) : void();
      }
      CHECK(std::abs(ExactSum(inside) - expected) <= 1e-12 * expected);
      CHECK(std::abs(r.ledger.Area(slot, kLabelFace) - expected) <= 1e-12 * expected);
    }
    CHECK(r.ledger.Area(3, kLabelFace) == 0.0);  // entry 0 is not boxed
  }
  StoredOwnerInputs stored;
  stored.station_domain = {{-0.5, 0.5, -0.5, 0.5}, {-0.5, 0.5, -0.5, 0.5}};
  stored.box_entry = {{0, 0}, {0, 0}, {0, 0}};
  for (const std::uint8_t has_entry : {1, 0})
  {
    stored.box_entry[1][0] = stored.box_entry[2][0] = has_entry;  // the T2 owner is row 0
    const auto r = run(stored);
    REQUIRE(r.crossing.size() == 3);
    for (const auto &c : r.crossing)
    {
      CAPTURE(c.entry, c.owner, int(has_entry));
      if (c.owner == t1)
      {
        CHECK(c.cause == CrossingCause::kStationsClassed);
        CHECK(c.stations == std::array<std::int64_t, 4>{2, 0, 0, 0});
      }
      else
      {
        CHECK(c.cause ==
              (has_entry ? CrossingCause::kBoxEntry : CrossingCause::kRawUndeclared));
      }
    }
  }
}

TEST_CASE(
    "IdentificationV2 owner cells: the exact sums are the same bits at every rank count",
    "[identificationv2][Serial][Parallel]")
{
  // Note 8.4 (2), T-RANK's form on arrays: the hand face's 24 triangles dealt to the ranks
  // of the run (triangle i to rank i mod P) against all of them on every rank alone: every
  // area of the root's ledger and every energy of a polynomial density (1 + x + 2 y^2,
  // degree 2, rules of degree 2) bit for bit; the energies' sum over the labels of the
  // whole entry is the closed form 44 to 1e-12.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  const auto in = HandRoot();
  const auto g_world = BroadcastOwnerGeometry(world, root ? &in : nullptr, 1.0);
  const auto g_self = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  const auto entries = HandEntries();
  const auto all = HandElements();
  std::vector<TargetElement> mine;
  for (std::size_t i = 0; i < all.size(); i++)
  {
    (static_cast<int>(i) % Mpi::Size(world) == Mpi::Rank(world)) ? mine.push_back(all[i])
                                                                 : void();
  }
  const auto rules = MfemPieceRules(2);
  const auto r_world = RunOwnerCells(world, entries, mine, g_world, rules, {}, nullptr,
                                     root ? &in : nullptr);
  const auto r_self =
      RunOwnerCells(MPI_COMM_SELF, entries, all, g_self, rules, {}, nullptr, &in);
  const auto density = [](const Point3 &x) { return 1.0 + x[0] + 2.0 * x[1] * x[1]; };
  const auto e_world = SampleEnergies(world, r_world, density);
  const auto e_self = SampleEnergies(MPI_COMM_SELF, r_self, density);
  if (!root)
  {
    return;
  }
  REQUIRE(r_world.ledger.Rows().size() == r_self.ledger.Rows().size());
  for (std::int32_t slot = 0; slot < 6; slot++)
  {
    CHECK(r_world.ledger.Labels(slot) == r_self.ledger.Labels(slot));
    for (const std::int32_t label : r_self.ledger.Labels(slot))
    {
      CAPTURE(slot, label);
      CHECK(r_world.ledger.Area(slot, label) == r_self.ledger.Area(slot, label));
      CHECK(e_world.Energy(slot, label, 0) == e_self.Energy(slot, label, 0));
    }
  }
  CHECK(r_world.counts.samples == r_self.counts.samples);
  std::vector<double> parts;
  for (const std::int32_t label : e_self.Labels(0))
  {
    parts.push_back(e_self.Energy(0, label, 0));
  }
  CHECK(std::abs(ExactSum(parts) - 44.0) <= 1e-12 * 44.0);
}

TEST_CASE(
    "IdentificationV2 owner cells: a flat element of order 2 is cut, a curved one counted",
    "[identificationv2][Serial]")
{
  // P4-R42 (1): the test is on the geometry, not the order. A unit cube of tetrahedra with
  // second-order Nodes: its 12 boundary triangles are straight-sided (each node within
  // delta of the affine image of its reference node) and FLAT; a mid-edge node moved by
  // delta / 2 stays flat; moved by 1e-3 off its face, the faces holding it are CURVED (a
  // planar triangle with a curved edge is curved too: the node moves in the face's plane).
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON);
  serial.SetCurvature(2);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  std::vector<TargetEntry> entries(1);
  entries[0].index = 1;
  for (int a = 1; a <= 6; a++)
  {
    entries[0].attributes.push_back(a);
  }
  const double delta = 1e-9;
  const auto count_flat = [&]()
  {
    int flat = 0;
    for (const auto &t : LocalTargetElements(mesh, entries, delta))
    {
      flat += t.flat ? 1 : 0;
    }
    return flat;
  };
  REQUIRE(mesh.GetNBE() == 12);
  CHECK(count_flat() == 12);
  mfem::GridFunction &nodes = *mesh.GetNodes();
  mfem::Array<int> vdofs;
  nodes.FESpace()->GetBdrElementVDofs(0, vdofs);
  const int n = vdofs.Size() / 3, edge_dof = 3;  // the first mid-edge node of element 0
  const int z = vdofs[2 * n + edge_dof], x = vdofs[edge_dof];
  const double z0 = nodes(z), x0 = nodes(x);
  nodes(x) = x0 + 0.5 * delta;
  CHECK(count_flat() == 12);
  nodes(x) = x0 + 1e-3;  // in the face's plane or off it: a curved edge either way
  const int moved_in_x = count_flat();
  nodes(x) = x0;
  nodes(z) = z0 + 1e-3;
  const int moved_in_z = count_flat();
  CHECK(moved_in_x < 12);
  CHECK(moved_in_z < 12);
  CHECK(moved_in_x == moved_in_z);
}

TEST_CASE(
    "IdentificationV2 owner cells: a list defect is raw and counted, a root's stop told",
    "[identificationv2][Serial][Parallel]")
{
  // P4-R43 (3): a 1-ulp gap between the hand list's two spans fails the load check on chain
  // 0: both owners RAW (bit 5, OWNER-LIST-PARTITION), counted, no stop, on every rank
  // alike. A malformed chain on the root alone (a throw there) is the root's stop, told on
  // every rank.
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  auto in = HandRoot();
  in.owners[1].spans[0].t1 = std::nextafter(2.0, 1.0);  // the T1 owner [0, 2 - ulp]
  const auto g = BroadcastOwnerGeometry(MPI_COMM_WORLD, root ? &in : nullptr, 1.0);
  REQUIRE(g.stop.ok);
  CHECK(g.raw == std::vector<std::uint8_t>{kRawPartition, kRawPartition});
  CHECK(g.g.segments.size() == 2);
  if (root)
  {
    CHECK(g.partition_chains == 1);
    CHECK(g.partition_owners == 2);
    CHECK(g.partition_length_nm == 4.0);
  }
  auto bad = HandRoot();
  bad.chains[0].xi.pop_back();
  const auto s = BroadcastOwnerGeometry(MPI_COMM_WORLD, root ? &bad : nullptr, 1.0);
  CHECK_FALSE(s.stop.ok);
  CHECK(s.stop.stop == "OWNER-CELLS-DEFECT");
  CHECK(s.g.segments.empty());
}

namespace
{

// P5's list by hand (the fields P4 reads) and its chains as P5 holds them.
struct HandList
{
  split::OwnerList list;
  std::vector<split::SplitChain> chains;
  EdgeClassification c;
  void Add(std::uint8_t tier, std::uint8_t flags,
           const std::vector<std::tuple<std::int32_t, double, double>> &spans)
  {
    if (list.span_off.empty())
    {
      list.span_off = list.prov_off = {0};
    }
    list.tier.push_back(tier);
    list.flags.push_back(flags);
    list.owner_id.push_back(static_cast<std::int64_t>(list.owner_id.size()));
    for (const auto &[chain, xi0, xi1] : spans)
    {
      list.span_chain.push_back(chain);
      list.span_xi0.push_back(xi0);
      list.span_xi1.push_back(xi1);
    }
    list.span_off.push_back(static_cast<std::int64_t>(list.span_chain.size()));
    list.prov_off.push_back(0);
  }
  void Chain(bool loop, std::vector<Point3> x, std::vector<double> q)
  {
    split::SplitChain s;
    s.loop = loop;
    s.x = std::move(x);
    s.q = std::move(q);
    for (std::size_t k = 0; k + (loop ? 0 : 1) < s.x.size(); k++)
    {
      s.seg_subedge.push_back(static_cast<std::int64_t>(c.n_metal.size()));
      c.n_metal.push_back({0.0, 0.0, 1.0});
    }
    chains.push_back(std::move(s));
  }
};

}  // namespace

TEST_CASE("IdentificationV2 owner cells: P5's list as P4 reads it (P4-R43)",
          "[identificationv2][Serial]")
{
  // (1) CHAIN-END-ULP: an open chain's last span end 4 ulps beyond its last kept q takes
  // the chain's own number; (2) a window holding a piece of an open chain and a whole small
  // loop of another (the window twin's row 364 in kind): one WHOLE_LOOP row of two spans,
  // read whole by its equal ends; (3) the case the list cannot express (a WHOLE_LOOP row
  // with a zero-length span on an open chain) raw by its chain; a full key tie: both owners
  // raw.
  HandList h;
  h.Chain(false, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0.0, 1.0, 2.0});
  h.Chain(true, {{5, 0, 0}, {6, 0, 0}, {6, 1, 0}, {5, 1, 0}}, {0.0, 1.0, 2.0, 3.0, 4.0});
  double end = 2.0;
  for (int i = 0; i < 4; i++)
  {
    end = std::nextafter(end, 3.0);
  }
  h.Add(2, 0, {{0, 0.0, 1.0}});
  h.Add(3, 4, {{0, 1.0, end}, {1, 0.0, 0.0}});
  auto in = OwnerCellsRootInputOf(h.c, h.chains, h.list, 0.5, 1e-9);
  CHECK(in.chain_end_ulp == 1);
  CHECK(in.chain_end_gap == end - 2.0);
  CHECK(in.owners[1].spans[0].t1 == 2.0);
  CHECK(in.whole_loop_multi == 1);
  CHECK((in.owners[1].spans[1].whole && !in.owners[1].spans[0].whole));
  auto g = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  REQUIRE(g.stop.ok);
  CHECK(g.raw == std::vector<std::uint8_t>{0, 0});
  CHECK(g.chain_end_ulp == 1);
  CHECK(g.whole_loop_multi == 1);
  double loop = 0.0;
  for (const auto &seg : g.g.segments)
  {
    loop += (seg.chain == 1) ? seg.t1 - seg.t0 : 0.0;
  }
  CHECK(loop == 4.0);
  // (3) a zero-length span on the open chain in a WHOLE_LOOP row: its chain's owners raw.
  HandList z = h;
  z.list.span_xi1[1] =
      1.0;  // the window's first span now [1, 1]: read whole on an open chain
  z.list.span_xi0[1] = 1.0;
  z.Add(2, 0, {{0, 1.0, 2.0}});
  auto zin = OwnerCellsRootInputOf(z.c, z.chains, z.list, 0.5, 1e-9);
  auto zg = BroadcastOwnerGeometry(MPI_COMM_SELF, &zin, 1.0);
  REQUIRE(zg.stop.ok);
  CHECK(zg.partition_chains >= 1);
  CHECK((zg.raw[0] & kRawPartition) != 0);
  // A full key tie: two coincident open chains, one owner each.
  HandList t;
  t.Chain(false, {{0, 0, 0}, {1, 0, 0}}, {0.0, 1.0});
  t.Chain(false, {{0, 0, 0}, {1, 0, 0}}, {0.0, 1.0});
  t.Add(2, 0, {{0, 0.0, 1.0}});
  t.Add(2, 0, {{1, 0.0, 1.0}});
  auto tin = OwnerCellsRootInputOf(t.c, t.chains, t.list, 0.5, 1e-9);
  auto tg = BroadcastOwnerGeometry(MPI_COMM_SELF, &tin, 1.0);
  REQUIRE(tg.stop.ok);
  CHECK(tg.key_tie_owners == 2);
  CHECK(tg.raw == std::vector<std::uint8_t>{kRawKeyTie, kRawKeyTie});
  CHECK(tg.row == std::vector<std::int32_t>{0, 1});
}

TEST_CASE("IdentificationV2 owner cells: one scale for ranks whose areas differ in binade",
          "[identificationv2][Serial][Parallel]")
{
  // Note 8.4 (2): a ledger's scale is its largest term over EVERY rank (one MPI MAX). The
  // hand face's 25 elements of area 1 / 2 dealt to the ranks but the last, and to the last
  // rank alone one triangle of area 2^-11 (ten binades below): every area of the root's
  // ledger bit for bit against all of them on one rank (a rank's own scale would misread
  // its integer limbs by a power of two).
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  const int P = Mpi::Size(world), rank = Mpi::Rank(world);
  const auto in = HandRoot();
  const auto g_world = BroadcastOwnerGeometry(world, root ? &in : nullptr, 1.0);
  const auto g_self = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  const auto entries = HandEntries();
  auto all = HandElements();
  const double s = 1.0 / 32.0;
  const Point3 a{6.0, 0.0, 0.0}, b{6.0 + s, 0.0, 0.0}, c{6.0, s, 0.0};
  all.push_back({{a, b, c}, {0, 1, 2}, true, false});
  std::vector<TargetElement> mine;
  for (std::size_t i = 0; i < all.size(); i++)
  {
    const int to = (i + 1 == all.size() || P == 1) ? P - 1 : static_cast<int>(i) % (P - 1);
    (to == rank) ? mine.push_back(all[i]) : void();
  }
  const auto rules = MfemPieceRules(2);
  const auto r_world = RunOwnerCells(world, entries, mine, g_world, rules, {}, nullptr,
                                     root ? &in : nullptr);
  const auto r_self =
      RunOwnerCells(MPI_COMM_SELF, entries, all, g_self, rules, {}, nullptr, &in);
  if (!root)
  {
    return;
  }
  REQUIRE(r_world.ledger.Rows().size() == r_self.ledger.Rows().size());
  for (std::int32_t slot = 0; slot < 6; slot++)
  {
    CHECK(r_world.ledger.Labels(slot) == r_self.ledger.Labels(slot));
    for (const std::int32_t label : r_self.ledger.Labels(slot))
    {
      CAPTURE(slot, label);
      CHECK(r_world.ledger.Area(slot, label) == r_self.ledger.Area(slot, label));
    }
  }
  CHECK(r_world.counts.elements == 26);
}

namespace
{

// The hand face's elements dealt to the ranks but the last, and `planted` to the last rank
// alone (to the one rank at 1 rank).
std::vector<TargetElement> DealtWithPlanted(const std::vector<TargetElement> &planted)
{
  const int P = Mpi::Size(MPI_COMM_WORLD), rank = Mpi::Rank(MPI_COMM_WORLD);
  const auto hand = HandElements();
  std::vector<TargetElement> mine;
  for (std::size_t i = 0; i < hand.size(); i++)
  {
    const int to = (P == 1) ? 0 : static_cast<int>(i) % (P - 1);
    (to == rank) ? mine.push_back(hand[i]) : void();
  }
  if (rank == P - 1)
  {
    mine.insert(mine.end(), planted.begin(), planted.end());
  }
  return mine;
}

}  // namespace

TEST_CASE("IdentificationV2 owner cells: a degenerate element on the last rank is counted",
          "[identificationv2][Serial][Parallel]")
{
  // P4-R46 (F1): on the last rank alone a triangle with two corners at one point, one with
  // sides of 1e-300 (its side's length underflows) and a quadrilateral with a straight
  // angle (its half {a, b, c} collinear, its corners' area 1): DEGENERATE-TARGET-ELEMENT,
  // no cell work, raw by their corners' area; every rank returns (no hang) and the whole
  // rows close (the hand face 12 + the curved far element 0.5 + 1), bit for bit against one
  // rank.
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const auto in = HandRoot();
  const auto g_world = BroadcastOwnerGeometry(MPI_COMM_WORLD, root ? &in : nullptr, 1.0);
  const auto g_self = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  const auto entries = HandEntries();
  const std::vector<TargetElement> planted{
      {{{6.0, 0.0, 0.0}, {6.0, 0.0, 0.0}, {7.0, 0.0, 0.0}}, {0, 1, 2}, true, false},
      {{{0.0, 0.0, 0.0}, {1e-300, 0.0, 0.0}, {0.0, 1e-300, 0.0}}, {0, 1, 2}, true, false},
      {{{6.0, 0.0, 0.0}, {7.0, 0.0, 0.0}, {8.0, 0.0, 0.0}, {6.0, 1.0, 0.0}},
       {0, 1, 2},
       true,
       false}};
  auto all = HandElements();
  all.insert(all.end(), planted.begin(), planted.end());
  const auto rules = MfemPieceRules(2);
  const auto r_world = RunOwnerCells(MPI_COMM_WORLD, entries, DealtWithPlanted(planted),
                                     g_world, rules, {}, nullptr, root ? &in : nullptr);
  const auto r_self =
      RunOwnerCells(MPI_COMM_SELF, entries, all, g_self, rules, {}, nullptr, &in);
  REQUIRE(r_world.stop.ok);
  REQUIRE(r_self.stop.ok);
  CHECK(r_world.counts.degenerate == 3);
  CHECK(r_world.counts.curved == 1);
  if (!root)
  {
    return;
  }
  for (std::int32_t slot = 0; slot < 3; slot++)
  {
    CAPTURE(slot);
    CHECK(r_world.ledger.Area(slot, kLabelDegenerate) == 1.0);
    CHECK(r_world.ledger.Area(slot, kLabelCurved) == 0.5);
    std::vector<double> parts;
    for (const std::int32_t label : r_world.ledger.Labels(slot))
    {
      (label != kLabelFace) ? parts.push_back(r_world.ledger.Area(slot, label)) : void();
      CHECK(r_world.ledger.Area(slot, label) == r_self.ledger.Area(slot, label));
    }
    CHECK(std::abs(r_world.ledger.Area(slot, kLabelFace) - 13.5) <= 1e-12 * 13.5);
    CHECK(std::abs(ExactSum(parts) - 13.5) <= 1e-12 * 13.5);
  }
}

TEST_CASE("IdentificationV2 owner cells: a defect on the last rank stops every rank alike",
          "[identificationv2][Serial][Parallel]")
{
  // P4-R46 (F1 (b), F2): a triangle with a corner that is not a number, on the last rank
  // alone: degenerate, its corners' area not finite, so the local ledger's build fails
  // there; it is told on every rank before the ledger's reduction (no hang): every rank's
  // stop OWNER-CELLS-DEFECT, the root's text naming the term. A density that is not finite
  // at the last rank's samples alone: SampleEnergies throws on every rank alike.
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const auto in = HandRoot();
  const auto g = BroadcastOwnerGeometry(MPI_COMM_WORLD, root ? &in : nullptr, 1.0);
  const auto entries = HandEntries();
  const auto rules = MfemPieceRules(2);
  const std::vector<TargetElement> bad{
      {{{std::nan(""), 0.0, 0.0}, {7.0, 0.0, 0.0}, {6.0, 1.0, 0.0}}, {0}, true, false}};
  const auto r = RunOwnerCells(MPI_COMM_WORLD, entries, DealtWithPlanted(bad), g, rules, {},
                               nullptr, root ? &in : nullptr);
  CHECK_FALSE(r.stop.ok);
  CHECK(r.stop.stop == "OWNER-CELLS-DEFECT");
  if (root)
  {
    CHECK(r.stop.message.find("a term is not finite") != std::string::npos);
  }
  const std::vector<TargetElement> far{
      {{{6.0, 0.0, 0.0}, {7.0, 0.0, 0.0}, {6.0, 1.0, 0.0}}, {0}, true, false}};
  const auto ok = RunOwnerCells(MPI_COMM_WORLD, entries, DealtWithPlanted(far), g, rules,
                                {}, nullptr, root ? &in : nullptr);
  REQUIRE(ok.stop.ok);
  const auto density = [](const Point3 &x) { return (x[0] > 5.5) ? std::nan("") : 1.0; };
  std::string what;
  try
  {
    SampleEnergies(MPI_COMM_WORLD, ok, density);
  }
  catch (const std::exception &err)
  {
    what = err.what();
  }
  CHECK_FALSE(what.empty());
  if (root)
  {
    CHECK(what.find("a density term is not finite") != std::string::npos);
  }
}

TEST_CASE("IdentificationV2 owner cells: the two raw causes are told apart",
          "[identificationv2][Serial]")
{
  // P4-R46 (F2): the T2 owner flagged 8 (STATION-CHECK) and the T1 owner 24 (OPEN-FACE, a
  // cause within STATION-CHECK): in every row, whole and box, RAW-STATION-CHECK is the T2
  // owner's cell of the clean run and RAW-OPEN-FACE the T1 owner's, bit for bit, their own
  // columns 0; counted 1 and 1. Box 1's copies tell the two apart (1 x 1 of the T2 owner's
  // cell against 0.5 x 1 of the T1 owner's).
  const auto in_clean = HandRoot();
  auto in_raw = HandRoot();
  in_raw.raw = {8, 24};  // rows: 0 the T2 owner, 1 the T1 owner
  const auto g_clean = BroadcastOwnerGeometry(MPI_COMM_SELF, &in_clean, 1.0);
  const auto g_raw = BroadcastOwnerGeometry(MPI_COMM_SELF, &in_raw, 1.0);
  REQUIRE(g_raw.stop.ok);
  const auto entries = HandEntries();
  const auto elements = HandElements();
  const auto rules = MfemPieceRules(2);
  const auto clean = RunOwnerCells(MPI_COMM_SELF, entries, elements, g_clean, rules, {},
                                   nullptr, &in_clean);
  const auto raw =
      RunOwnerCells(MPI_COMM_SELF, entries, elements, g_raw, rules, {}, nullptr, &in_raw);
  REQUIRE(clean.stop.ok);
  REQUIRE(raw.stop.ok);
  CHECK(raw.counts.raw_station_check == 1);
  CHECK(raw.counts.raw_open_face == 1);
  const std::int32_t t1 = 0, t2 = 1;  // canonical indices (the T1 owner first)
  for (std::int32_t slot = 0; slot < 6; slot++)
  {
    CAPTURE(slot);
    CHECK(raw.ledger.Area(slot, kLabelRawStationCheck) == clean.ledger.Area(slot, t2));
    CHECK(raw.ledger.Area(slot, kLabelRawOpenFace) == clean.ledger.Area(slot, t1));
    CHECK(raw.ledger.Area(slot, t1) == 0.0);
    CHECK(raw.ledger.Area(slot, t2) == 0.0);
  }
  CHECK(std::abs(clean.ledger.Area(4, t2) - 1.0) <= 1e-12);
  CHECK(std::abs(clean.ledger.Area(4, t1) - 0.5) <= 1e-12);
}

TEST_CASE("IdentificationV2 owner cells: QUAD-BILINEAR tells a trapezoid from a "
          "parallelogram",
          "[identificationv2][Serial]")
{
  // P4-R42 (1), P4-R46 (F2): the top face (z = 1) of one hexahedron of order 1 (no Nodes):
  // sheared into a parallelogram (its corners at y = 1 moved by 0.5 in x): flat, not
  // counted; its corner (1, 1, 1) alone moved: a flat trapezoid, counted QUAD-BILINEAR.
  for (const bool trapezoid : {false, true})
  {
    CAPTURE(trapezoid);
    mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::HEXAHEDRON);
    for (int v = 0; v < serial.GetNV(); v++)
    {
      double *x = serial.GetVertex(v);
      x[0] += (x[1] == 1.0 && x[2] == 1.0 && (x[0] == 1.0 || !trapezoid)) ? 0.5 : 0.0;
    }
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    std::vector<TargetEntry> entries(1);
    entries[0].index = 1;
    mfem::Array<int> vertices;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      mesh.GetBdrElementVertices(be, vertices);
      bool top = true;
      for (const int v : vertices)
      {
        top = top && mesh.GetVertex(v)[2] == 1.0;
      }
      top ? entries[0].attributes.push_back(mesh.GetBdrAttribute(be)) : void();
    }
    REQUIRE(entries[0].attributes.size() == 1);
    const auto elements = LocalTargetElements(mesh, entries, 1e-9);
    REQUIRE(elements.size() == 1);
    CHECK(elements[0].flat);
    CHECK(elements[0].bilinear == trapezoid);
    CHECK(mesh.GetBdrAttribute(elements[0].boundary_element) == entries[0].attributes[0]);
  }
}

TEST_CASE("IdentificationV2 owner cells: the split stage's side words read as raw "
          "(P5-R41, R42)",
          "[identificationv2][Serial]")
{
  // OwnerList.flags bits 5 OFF_PLANE (32) and 6 METAL_SIDE_UNDECIDED (64): P4's reader
  // takes each as raw as a whole (its raw bit 3, kRawSide beside it; bits 3-4 as before);
  // the owners stay in the partition and their cells are booked RAW-SIDE, the ledger's word
  // of its own (MINORS 147), counted apart (raw_side) on the line and in the JSON.
  HandList h;
  h.Chain(false, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}}, {0.0, 1.0, 2.0, 3.0});
  h.Add(3, split::kOwnerOffPlane, {{0, 0.0, 1.0}});
  h.Add(2, split::kOwnerMetalSideUndecided, {{0, 1.0, 2.0}});
  h.Add(3, split::kOwnerStationCheck | split::kOwnerOpenFace, {{0, 2.0, 3.0}});
  const auto in = OwnerCellsRootInputOf(h.c, h.chains, h.list, 0.5, 1e-9);
  REQUIRE(in.owners.size() == 3);
  constexpr std::uint8_t side = split::kOwnerStationCheck | kRawSide;
  CHECK(in.raw == std::vector<std::uint8_t>{side, side, 24});
  // the ledger: HandRoot's two owners raw by a side word, against the clean run
  const auto in_clean = HandRoot();
  auto in_side = HandRoot();
  in_side.raw = {side, side};
  const auto g_clean = BroadcastOwnerGeometry(MPI_COMM_SELF, &in_clean, 1.0);
  const auto g_side = BroadcastOwnerGeometry(MPI_COMM_SELF, &in_side, 1.0);
  REQUIRE(g_side.stop.ok);
  const auto entries = HandEntries();
  const auto elements = HandElements();
  const auto rules = MfemPieceRules(2);
  const auto clean = RunOwnerCells(MPI_COMM_SELF, entries, elements, g_clean, rules, {},
                                   nullptr, &in_clean);
  const auto raw =
      RunOwnerCells(MPI_COMM_SELF, entries, elements, g_side, rules, {}, nullptr, &in_side);
  REQUIRE(raw.stop.ok);
  CHECK(raw.counts.owners == 2);
  CHECK(raw.counts.raw_station_check == 0);
  CHECK(raw.counts.raw_side == 2);
  CHECK(clean.counts.raw_side == 0);
  const std::int32_t t1 = 0, t2 = 1;
  for (std::int32_t slot = 0; slot < 6; slot++)
  {
    CAPTURE(slot);
    CHECK(raw.ledger.Area(slot, t1) == 0.0);
    CHECK(raw.ledger.Area(slot, t2) == 0.0);
    CHECK(raw.ledger.Area(slot, kLabelRawStationCheck) == 0.0);
    CHECK(std::abs(raw.ledger.Area(slot, kLabelRawSide) - clean.ledger.Area(slot, t1) -
                   clean.ledger.Area(slot, t2)) <= 1e-14);
  }
  CHECK(OwnerCellsLine(g_side, entries, raw)
            .find("raw owners 0 RAW-STATION-CHECK, 2 RAW-SIDE (") != std::string::npos);
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 owner cells at the seam: triangles many R across read the "
    "same files at every rank count",
    "[identificationv2][Serial][Parallel]")
{
  // The stage queries Near(cK, R + rK) at a flat triangle's centre cK, rK its largest
  // centre-to-corner distance. M1 magnified 5 times (R = 0.5 kept: the statement's radius)
  // holds face triangles of legs 5, rK above 6 R: a block of the stage's grid is
  // SideFor(R + delta, R) = 4 cells of R, so a reach of R + delta (held one cell more and
  // rounded up to a block a side) would not hold such a query along the face's normal. The
  // process's own blocks hold them by the reach R + max(rK, delta): the stage's files over
  // the ranks of the run equal the one-rank reference's, as in the case of M1 above.
  const double R = 0.5;
  constexpr double k = 5.0;  // read by the captureless map mfem::Mesh::Transform takes
  const auto magnify = [](const mfem::Vector &p, mfem::Vector &q)
  {
    q = p;
    q *= k;
  };
  double rK = 0.0;
  {
    mfem::Mesh serial((FixtureDir("M1") / "mesh.msh2").string());
    serial.Transform(magnify);
    for (int be = 0; be < serial.GetNBE(); be++)
    {
      const int a = serial.GetBdrAttribute(be);
      if (a < 10 || a > 12)
      {
        continue;
      }
      mfem::Array<int> v;
      serial.GetBdrElementVertices(be, v);
      std::array<double, 3> c{};
      for (const int i : v)
      {
        for (int d = 0; d < 3; d++)
        {
          c[d] += serial.GetVertex(i)[d] / v.Size();
        }
      }
      for (const int i : v)
      {
        const double *x = serial.GetVertex(i);
        rK = std::max(rK, std::hypot(x[0] - c[0], x[1] - c[1], x[2] - c[2]));
      }
    }
  }
  REQUIRE(rK > 6.0 * R);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  const auto seam = [&](MPI_Comm comm, const std::string &out)
  {
    IoData iodata = FixtureIoData("M1", temp_dir / out);
    AddTarget(iodata, 1, InterfaceDielectric::MA, {10, 11, 12});
    AddTarget(iodata, 2, InterfaceDielectric::MS, {10, 11},
              std::array{0.0, 0.0, 0.0, 2.5 * k, 5.0 * k, 5.0 * k});
    mfem::Mesh serial(iodata.model.mesh);
    serial.Transform(magnify);
    mfem::ParMesh mesh(comm, serial);
    RouteIdentification(request, iodata, mesh, {R});
  };
  seam(MPI_COMM_WORLD, "world");
  seam(MPI_COMM_SELF, "self");
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  const fs::path world = OnePass(temp_dir / "world"), self = OnePass(temp_dir / "self");
  const auto names = NamesIn(world);
  for (const auto name : kOwnerCellsDumpFileNames)
  {
    CAPTURE(name);
    REQUIRE(names.count(std::string(name)) == 1);
    CHECK(BytesOf(world / name) == BytesOf(self / name));
  }
  CHECK(json::parse(BytesOf(world / "owner-cells.json"))["counts"]["target_elements"]
            .get<std::int64_t>() > 0);
}

TEST_CASE("IdentificationV2 owner cells: coarse faces beside fine ones: the stage's blocks "
          "within their law, every answer the whole grid's",
          "[identificationv2][Serial][Parallel]")
{
  // A fault found at a chip's scale, kept at its scale: the hand chain (R = 0.5) and its
  // fine elements beside coarse flat faces at the chip's ratio S / R = 526 (1 mm at R = 1.9
  // um), a square in the chain's plane (two triangles) and an upright triangle. The stage's
  // own blocks (StageCellBlocks): at most ((3 D + 2 R) / b + 3)^2 runs a face of diameter D
  // (blocks of b = 4 R), the list at its peak at most twice the set's runs and one face's,
  // a square of twice the side at most 4.5 times as many runs, and at most
  // 1 % of what a list of every block would hold; every element's subdivision on them is
  // the whole grid's; every query of the coarse triangles (Near(cK, R + rK)) and of a
  // lattice of their points (Near(x, R + delta)) lists the whole grid's candidates; a set
  // one block short of a coarse triangle's query stops it by name.
  const auto in = HandRoot();
  const auto geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  const OwnerGeometry &g = geometry.g;
  const double S = 526.0 * g.R;
  const std::int64_t side = CellBlocks::SideFor(g.R + g.delta, g.R);
  const double b = static_cast<double>(side) * g.R;
  const auto floor_div = [](std::int64_t k, std::int64_t s)
  { return (k >= 0) ? k / s : -((-k + s - 1) / s); };
  const auto cell = [&](double v)
  { return static_cast<std::int64_t>(std::floor(v / g.R)); };
  const auto square = [](double s)
  {
    const Point3 a{6.0, -1.0, 0.0}, p{6.0 + s, -1.0, 0.0}, c{6.0 + s, s - 1.0, 0.0},
        d{6.0, s - 1.0, 0.0};
    return std::vector<TargetElement>{{{a, p, c}, {0}, true, false},
                                      {{a, c, d}, {0}, true, false}};
  };
  const TargetElement upright{
      {{6.0, 3.0, 0.0}, {6.0 + S, 3.0, 0.0}, {6.0, 3.0, S}}, {0}, true, false};
  // A face's triangles' centroids and radii (the stage's expressions).
  const auto centroids = [&](const TargetElement &t)
  {
    std::vector<std::pair<Point3, double>> out;
    const auto tt = FlatTriangles(t.corners, 1, g.delta);
    REQUIRE(tt.stop.ok);
    for (const auto &T : tt.triangles)
    {
      const Point3 cK{(T[0][0] + T[1][0] + T[2][0]) / 3.0,
                      (T[0][1] + T[1][1] + T[2][1]) / 3.0,
                      (T[0][2] + T[1][2] + T[2][2]) / 3.0};
      double rK = 0.0;
      for (const auto &v : T)
      {
        const double dx = v[0] - cK[0], dy = v[1] - cK[1], dz = v[2] - cK[2];
        rK = std::max(rK, std::sqrt(dx * dx + dy * dy + dz * dz));
      }
      out.push_back({cK, rK});
    }
    return out;
  };
  // The listed form's blocks and columns of a set of faces, the law's runs and the law's
  // runs of its largest face.
  const auto counts = [&](const std::vector<TargetElement> &faces)
  {
    std::array<double, 4> n{0.0, 0.0, 0.0, 0.0};  // blocks, columns, the law, a face's
    for (const auto &t : faces)
    {
      double rK = 0.0, D = 0.0, m[3];
      for (const auto &[cK, r] : centroids(t))
      {
        rK = std::max(rK, r);
      }
      const double reach = g.R + std::max(rK, g.delta);
      for (std::size_t d = 0; d < 3; d++)
      {
        double lo = t.corners[0][d], hi = lo;
        for (const auto &v : t.corners)
        {
          lo = std::min(lo, v[d]), hi = std::max(hi, v[d]);
        }
        m[d] = static_cast<double>(floor_div(cell(hi + reach) + 1, side) -
                                   floor_div(cell(lo - reach) - 1, side) + 1);
      }
      for (const auto &v : t.corners)
      {
        for (const auto &w : t.corners)
        {
          const double dx = v[0] - w[0], dy = v[1] - w[1], dz = v[2] - w[2];
          D = std::max(D, std::sqrt(dx * dx + dy * dy + dz * dz));
        }
      }
      const double law = std::pow((3.0 * D + 2.0 * g.R) / b + 3.0, 2);
      n[0] += m[0] * m[1] * m[2], n[1] += m[0] * m[1], n[2] += law;
      n[3] = std::max(n[3], law);
    }
    return n;
  };
  std::array<double, 2> runs{}, blocks{};
  for (int k = 0; k < 2; k++)
  {
    const auto faces = square((k + 1) * S);
    CellBlocks held = StageCellBlocks(faces, g);
    runs[k] = static_cast<double>(held.Runs());
    const auto n = counts(faces);
    blocks[k] = n[0];
    CAPTURE(k, runs[k], n[0], n[1], n[2]);
    CHECK(runs[k] <= n[1]);
    CHECK(runs[k] <= n[2]);
    CHECK(runs[k] >= std::pow((k + 1) * S / b, 2));  // the face itself is covered
    CHECK(100.0 * runs[k] <= n[0]);
    // The list's peak: an Add compacts once the list passes twice the set's runs at the
    // last compaction, so it holds at most twice those plus one face's runs (here a column
    // holds one run and the set's runs only grow: twice the set's runs at the end).
    CHECK(static_cast<double>(held.PeakRuns()) <= n[3] + 2.0 * runs[k]);
  }
  // The margins: along an axis a box of widened extent E (its extent plus twice its reach)
  // spans n blocks, E / b + 1/2 < n < E / b + 5/2 (its cells' count and their offset in a
  // block; b = 4 cells); at twice the side E' = 2 E - 2 R (rK doubles, R does not), so
  // n' < 2 n + 1 and n' > 2 E / b. The runs (one a column) grow at most (2 + 1 / n)^2 =
  // 4.02 times (n = 329 or 330 columns an axis): 4.5 is above it and far below a cube's 8;
  // the listed blocks at least (2 / (1 + 5 b / (2 E)))^3 = 7.70 times (E = 196 b along the
  // normal, the least of the axes): 7 is below it and far above a square's 4.
  CHECK(runs[1] <= 4.5 * runs[0]);      // of order (S / b)^2
  CHECK(blocks[1] >= 7.0 * blocks[0]);  // the listed form's (S / b)^3
  // Four copies of the square (eight Adds of one box): the list compacts on its way (at
  // most three faces' runs at a time); one never compacted would hold all eight faces'.
  std::vector<TargetElement> copies;
  for (int c = 0; c < 4; c++)
  {
    const auto faces = square(S);
    copies.insert(copies.end(), faces.begin(), faces.end());
  }
  CellBlocks again = StageCellBlocks(copies, g);
  const auto n_again = counts(copies);
  CHECK(static_cast<double>(again.PeakRuns()) <=
        n_again[3] + 2.0 * static_cast<double>(again.Runs()));
  CHECK(static_cast<double>(again.PeakRuns()) < n_again[1]);
  CHECK(static_cast<double>(StageCellBlocks({upright}, g).Runs()) <= counts({upright})[2]);
  auto elements = HandElements();
  for (const auto &t : square(S))
  {
    elements.push_back(t);
  }
  elements.push_back(upright);
  const SegmentGrid whole(g.segments, g.R),
      mine(g.segments, g.R, StageCellBlocks(elements, g));
  for (const auto &t : elements)
  {
    if (!t.flat)
    {
      continue;
    }
    const ElementCells w = SubdivideElement(t.corners, 1, g, whole),
                       m = SubdivideElement(t.corners, 1, g, mine);
    REQUIRE(m.stop.ok == w.stop.ok);
    CHECK(m.leaves == w.leaves);
    CHECK(m.cut_leaves == w.cut_leaves);
    CHECK(m.split_roots == w.split_roots);
    CHECK(m.area_check_splits == w.area_check_splits);
    CHECK(m.net_splits == w.net_splits);
    CHECK(m.premise_splits == w.premise_splits);
    REQUIRE(m.parts.size() == w.parts.size());
    for (std::size_t i = 0; i < m.parts.size(); i++)
    {
      const CutPart &p = m.parts[i].cut, &q = w.parts[i].cut;
      CHECK(m.parts[i].triangle == w.parts[i].triangle);
      CHECK((p.owner == q.owner && p.tie == q.tie && p.tie_other == q.tie_other));
      CHECK(std::bit_cast<std::uint64_t>(p.sign) == std::bit_cast<std::uint64_t>(q.sign));
      CHECK(p.region.chord == q.region.chord);
      CHECK(std::bit_cast<std::uint64_t>(RegionArea(p.region)) ==
            std::bit_cast<std::uint64_t>(RegionArea(q.region)));
    }
    REQUIRE(m.uncertified.size() == w.uncertified.size());
    for (std::size_t i = 0; i < m.uncertified.size(); i++)
    {
      CHECK(std::bit_cast<std::uint64_t>(m.uncertified[i].area) ==
            std::bit_cast<std::uint64_t>(w.uncertified[i].area));
      CHECK(m.uncertified[i].owners == w.uncertified[i].owners);
    }
  }
  std::int64_t queries = 0, unlike = 0;
  std::vector<TargetElement> coarse = square(S);
  coarse.push_back(upright);
  for (const auto &t : coarse)
  {
    const auto tt = FlatTriangles(t.corners, 1, g.delta);
    const auto c = centroids(t);
    for (std::size_t ti = 0; ti < tt.triangles.size(); ti++)
    {
      const auto &[cK, rK] = c[ti];
      const auto list = whole.Near(cK, g.R + rK);
      CHECK(!list.empty());  // the chain is within the triangle's query
      unlike += (mine.Near(cK, g.R + rK) == list) ? 0 : 1;
      const auto &T = tt.triangles[ti];
      for (int i = 0; i <= 24; i++)
      {
        for (int j = 0; i + j <= 24; j++, queries++)
        {
          Point3 x{};
          for (std::size_t d = 0; d < 3; d++)
          {
            x[d] = T[0][d] + (i / 24.0) * (T[1][d] - T[0][d]) +
                   (j / 24.0) * (T[2][d] - T[0][d]);
          }
          unlike += (mine.Near(x, g.R + g.delta) == whole.Near(x, g.R + g.delta)) ? 0 : 1;
        }
      }
    }
  }
  CHECK(queries == 3 * 325);
  CHECK(unlike == 0);
  // A set one block short of a coarse triangle's query at its far x side: a stop naming the
  // first block it lacks (never a shorter list); the whole box: the whole grid's list. Its
  // check searches one run a column of blocks: (2 r / b + 2)^2 at most, where a list of
  // every block would be searched (2 r / b + 2)^3 times.
  const auto [cK, rK] = centroids(square(S)[0])[0];
  const double r = g.R + rK;
  std::array<std::int64_t, 3> q0{}, q1{};
  for (std::size_t d = 0; d < 3; d++)
  {
    q0[d] = floor_div(cell(cK[d] - r), side), q1[d] = floor_div(cell(cK[d] + r), side);
  }
  const double columns = static_cast<double>((q1[0] - q0[0] + 1) * (q1[1] - q0[1] + 1));
  CHECK(columns <= std::pow(2.0 * r / b + 2.0, 2));
  CHECK(q1[2] - q0[2] + 1 >= 100);  // the blocks a column of the listed form held
  for (const bool short_x : {false, true})
  {
    CellBlocks set(g.R, side);
    Point3 lo{}, hi{};
    for (std::size_t d = 0; d < 3; d++)
    {
      lo[d] = (q0[d] * side + 1.5) * g.R;
      hi[d] = ((q1[d] + ((short_x && d == 0) ? 0 : 1)) * side - 1.5) * g.R;
    }
    set.Add(lo, hi, 0.0);
    const SegmentGrid held(g.segments, g.R, set);
    if (!short_x)
    {
      CHECK(held.Near(cK, r) == whole.Near(cK, r));
      continue;
    }
    char named[96];
    std::snprintf(named, sizeof(named), "reads the cell block (%lld, %lld, %lld), ",
                  static_cast<long long>(q1[0]), static_cast<long long>(q0[1]),
                  static_cast<long long>(q0[2]));
    try
    {
      (void)held.Near(cK, r);
      FAIL("a query one block beyond its set returned a list");
    }
    catch (const std::logic_error &e)
    {
      CHECK(std::string(e.what()).find(named) != std::string::npos);
    }
  }
}
