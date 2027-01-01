// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

// THE SHARED METAL FIXTURE (P3b design note 5.5; test/data/identificationv2/metal/).
fs::path FixtureDir(const std::string &name)
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

json ReadJson(const fs::path &path)
{
  std::ifstream in(path);
  return json::parse(in);
}

IoData FixtureIoData(const std::string &name)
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
  return iodata;
}

// The names in a directory, and the one pass directory the seam made under an output.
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

// A FILM WITH A ROUND OUTLINE (W44 and note 13.5's cases): the box [0, 1]^3 in n x n x 2
// cells of tetrahedra, material 1 below z = 1/2 and 2 above, a PEC film (attribute 10) on
// z = 1/2 over the cells of |x - 1/2|, |y - 1/2| < 1/4, the box's sides MakeCartesian3D's
// attributes 1 to 6. The plane's points move along their ray from the centre: a point at
// max-norm r <= 1/4 to the Euclidean radius r (the film's outline on the circle of radius
// 1/4, every outline node kept), blended to the identity at max-norm 7/16. ring: a second
// PEC film over the cells of max-norm 5/16 to 3/8 (before the warp), 2.5 to 4.3 R from the
// disc at R = 1/40: the disc's stations meet its metal within a = 3 R along a part of it.
std::array<double, 2> DiskWarp(double x, double y)
{
  const double dx = x - 0.5, dy = y - 0.5, r = std::max(std::abs(dx), std::abs(dy)),
               e = std::hypot(dx, dy);
  if (e == 0.0 || r >= 0.4375)
  {
    return {x, y};
  }
  const double w = (r <= 0.25) ? 1.0 : (0.4375 - r) / (0.4375 - 0.25);
  const double f = w * r / e + (1.0 - w);
  return {0.5 + f * dx, 0.5 + f * dy};
}
mfem::Mesh DiskFilmMesh(int n, bool ring = false)
{
  auto box = mfem::Mesh::MakeCartesian3D(n, n, 2, mfem::Element::TETRAHEDRON);
  mfem::Array<int> v;
  const auto Centroid = [&](int i)
  {
    std::array<double, 3> c{};
    for (int k = 0; k < v.Size(); k++)
    {
      for (int d = 0; d < 3; d++)
      {
        c[d] += box.GetVertex(v[k])[d] / v.Size();
      }
    }
    return c[i];
  };
  std::vector<std::array<int, 3>> film;
  for (int f = 0; f < box.GetNumFaces(); f++)
  {
    box.GetFaceVertices(f, v);
    const double r = std::max(std::abs(Centroid(0) - 0.5), std::abs(Centroid(1) - 0.5));
    if (std::abs(Centroid(2) - 0.5) < 1e-12 &&
        (r < 0.25 || (ring && r > 0.3125 && r < 0.375)))
    {
      film.push_back({v[0], v[1], v[2]});
    }
  }
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE() + int(film.size()));
  for (int i = 0; i < box.GetNV(); i++)
  {
    const double *x = box.GetVertex(i);
    const auto w = DiskWarp(x[0], x[1]);
    mesh.AddVertex(w[0], w[1], x[2]);
  }
  for (int e = 0; e < box.GetNE(); e++)
  {
    box.GetElementVertices(e, v);
    mfem::Element *element = box.GetElement(e)->Duplicate(&mesh);
    element->SetAttribute((Centroid(2) < 0.5) ? 1 : 2);
    mesh.AddElement(element);
  }
  for (int b = 0; b < box.GetNBE(); b++)
  {
    mesh.AddBdrElement(box.GetBdrElement(b)->Duplicate(&mesh));
  }
  for (const auto &t : film)
  {
    mesh.AddBdrElement(new mfem::Triangle(t.data(), 10));
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, true);
  return mesh;
}
IoData DiskFilmIoData()
{
  IoData iodata(Units(1.0, 1.0));
  iodata.domains.materials.resize(2);
  iodata.domains.materials[0].attributes = {1};
  iodata.domains.materials[1].attributes = {2};
  iodata.boundaries.pec.attributes = {10};
  return iodata;
}

// P2's statement, P3's layers and P3b's input from P1's stage on chains (P1's, or a walk of
// them from other starts), into the caller's storage (the input points into it).
void DeviceInputOn(const IoData &iodata, const EdgeStageResult &stage,
                   const ChainSet &chains, StatementStageResult &st, ProviderLayers &layers,
                   DeviceStageInput &in)
{
  st = ClassifyChains(stage.classification, chains, stage.X, stage.R);
  std::vector<std::vector<double>> raw;
  for (const EdgeChain &ch : chains.chains)
  {
    raw.push_back(RawRows(stage.classification, ch, st.scale));
  }
  layers = LayersOf(Guard(st.X), raw);
  in = DeviceStageInputOf(iodata, stage.classification, chains, st, stage.gathered,
                          layers.extent, stage.R, stage.X);
}

// The stations of b matched to those of a AS SETS (by x within tol in every coordinate);
// per field the largest difference of a matched pair (NaN against NaN 0, against a number
// infinite), the rows with no match and the matched rows whose integer fields or CSR row
// sizes differ.
struct StationSetDiff
{
  std::int64_t unmatched = 0, integers = 0;
  double x = 0.0, weight = 0.0, frame = 0.0, kap = 0.0, kR = 0.0, metal = 0.0, walls = 0.0,
         images = 0.0;
};
double Diff(double p, double q)
{
  return (std::isnan(p) && std::isnan(q))   ? 0.0
         : (std::isnan(p) || std::isnan(q)) ? std::numeric_limits<double>::infinity()
                                            : std::abs(p - q);
}
void DiffRows(const StationList &a, std::size_t i, const StationList &b, std::size_t j,
              StationSetDiff &d)
{
  const auto rows = [&](const auto &oa, const auto &ob, const auto &each)
  {
    if (oa[i + 1] - oa[i] != ob[j + 1] - ob[j])
    {
      d.integers++;
      return;
    }
    for (std::int64_t r = 0; r < oa[i + 1] - oa[i]; r++)
    {
      each(oa[i] + r, ob[j] + r);
    }
  };
  rows(a.m_off, b.m_off,
       [&](std::int64_t p, std::int64_t q)
       {
         d.metal = std::max(
             {d.metal, Diff(a.m_x_lo[p], b.m_x_lo[q]), Diff(a.m_x_hi[p], b.m_x_hi[q])});
         d.integers +=
             (a.m_sheet[p] != b.m_sheet[q] || a.m_conductor[p] != b.m_conductor[q] ||
              a.m_relation[p] != b.m_relation[q] || a.m_law[p] != b.m_law[q]);
       });
  rows(a.w_off, b.w_off,
       [&](std::int64_t p, std::int64_t q)
       {
         for (int k = 0; k < 4; k++)
         {
           d.walls = std::max(d.walls, Diff(a.w_seg[p][k], b.w_seg[q][k]));
         }
         d.integers += (a.w_flags[p] != b.w_flags[q] || a.w_side[p] != b.w_side[q]);
       });
  rows(a.i_off, b.i_off,
       [&](std::int64_t p, std::int64_t q)
       {
         d.images =
             std::max({d.images, Diff(a.i_x[p], b.i_x[q]), Diff(a.i_h[p], b.i_h[q])});
         d.integers += (a.i_parity[p] != b.i_parity[q]);
       });
  d.metal = std::max(d.metal, Diff(a.h_facing[i], b.h_facing[j]));
}
StationSetDiff CompareStationSets(const StationList &a, const StationList &b, double tol)
{
  StationSetDiff d;
  std::vector<std::size_t> o(a.x.size());
  std::iota(o.begin(), o.end(), std::size_t(0));
  std::sort(o.begin(), o.end(), [&](auto p, auto q) { return a.x[p][0] < a.x[q][0]; });
  std::vector<std::uint8_t> used(a.x.size(), 0);
  for (std::size_t j = 0; j < b.x.size(); j++)
  {
    auto it = std::lower_bound(o.begin(), o.end(), b.x[j][0] - tol,
                               [&](std::size_t p, double v) { return a.x[p][0] < v; });
    for (; it != o.end() && a.x[*it][0] <= b.x[j][0] + tol; ++it)
    {
      if (!used[*it] && std::abs(a.x[*it][1] - b.x[j][1]) <= tol &&
          std::abs(a.x[*it][2] - b.x[j][2]) <= tol)
      {
        break;
      }
    }
    if (it == o.end() || a.x[*it][0] > b.x[j][0] + tol)
    {
      d.unmatched++;
      continue;
    }
    const std::size_t i = *it;
    used[i] = 1;
    for (int k = 0; k < 3; k++)
    {
      d.x = std::max(d.x, std::abs(a.x[i][k] - b.x[j][k]));
      d.frame = std::max({d.frame, Diff(a.u[i][k], b.u[j][k]),
                          Diff(a.n_m[i][k], b.n_m[j][k]), Diff(a.n_z[i][k], b.n_z[j][k])});
    }
    d.weight = std::max(d.weight, Diff(a.s_hi[i] - a.s_lo[i], b.s_hi[j] - b.s_lo[j]));
    d.kap = std::max(d.kap, Diff(a.kap[i], b.kap[j]));
    d.kR = std::max(d.kR, Diff(a.kR[i], b.kR[j]));
    d.integers += (a.flags[i] != b.flags[j] || a.claim_kind[i] != b.claim_kind[j]);
    DiffRows(a, i, b, j, d);
  }
  d.unmatched += std::int64_t(a.x.size()) - std::int64_t(b.x.size() - d.unmatched);
  return d;
}

}  // namespace

TEST_CASE("IdentificationV2 device stage: the reading of a kept arclength inverts P2's map",
          "[identificationv2][Serial]")
{
  // The kept polyline (0,0) (3,0) (3,4) (0,4): open, then a loop; P2's reading arclength at
  // the scale 0.95 (its kept_s), T the open chain's last, the loop's with its closing
  // chord.
  const double k = 0.95;
  KeptPolyline open, loop;
  open.x = loop.x = {{0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}, {3.0, 4.0, 0.0}, {0.0, 4.0, 0.0}};
  open.s = {0.0, 3.0, 7.0, 10.0};
  open.length = {3.0, 4.0, 3.0};
  loop.loop = true;
  loop.s = {0.0, 3.0, 7.0, 10.0, 14.0};
  loop.length = {3.0, 4.0, 3.0, 4.0};
  const std::vector<double> ks = {0.0, 3.0 * k, 7.0 * k, 10.0 * k};
  // A kept node reads its own reading coordinate bit for bit (an open chain's last node:
  // the last segment at fraction 1, within round-off); the ends of an open chain.
  for (std::size_t j = 0; j < 4; j++)
  {
    CHECK((j == 3 || ReadingOfKept(open, ks, 10.0 * k, open.s[j]) == ks[j]));
    CHECK(ReadingOfKept(loop, ks, 14.0 * k, loop.s[j]) == ks[j]);
  }
  CHECK(ReadingOfKept(open, ks, 10.0 * k, -1.0) == 0.0);
  CHECK(std::abs(ReadingOfKept(open, ks, 10.0 * k, 10.0) - 10.0 * k) <= 1e-14 * 10.0);
  CHECK(std::abs(ReadingOfKept(open, ks, 10.0 * k, 11.0) - 10.0 * k) <= 1e-14 * 10.0);
  // Inside a segment: KeptPositionAt of the reading gives back the segment and fraction.
  for (const double t : {0.5, 3.25, 6.0, 9.9})
  {
    const double q = ReadingOfKept(open, ks, 10.0 * k, t);
    const KeptPosition at = KeptPositionAt(ks, false, 10.0 * k, q);
    const double back = open.s[at.segment] + at.fraction * open.length[at.segment];
    CHECK(std::abs(back - t) <= 1e-14 * 10.0);
  }
  // A loop: its last segment ends at T; a claim wrapping the start (t < 0) keeps the turn.
  CHECK(std::abs(ReadingOfKept(loop, ks, 14.0 * k, 12.0) - 12.0 * k) <= 1e-14 * 14.0);
  CHECK(std::abs(ReadingOfKept(loop, ks, 14.0 * k, -2.0) - (-2.0 * k)) <= 1e-14 * 14.0);
  CHECK(ReadingOfKept(loop, ks, 14.0 * k, 14.0) == 14.0 * k);
  CHECK(std::abs(ReadingOfKept(loop, ks, 14.0 * k, 17.0) - 17.0 * k) <= 1e-14 * 14.0);
}

TEST_CASE("IdentificationV2 device stage: the shared metal fixture through P1, P2 and P3",
          "[identificationv2][Serial]")
{
  // Design note 13 (commit 7): the stage on every fixture case not refused, from P1's edge
  // stage (its one gather, P3B-R38 (2)), P2's statement and P3's layers: the conductors as
  // the fixture's count (5.5); the box of the nodes as the fixture's block; every list
  // sized; the claims' reading ends (site 2) on their chain; every station's kap and kR NaN
  // together (E12) or kap = kR / R; the station check without a finding; and the three
  // helpers the code review found uncalled (MINOR-3) as the stage calls them.
  const double R = 0.5;
  std::int64_t cases = 0, claims = 0, stations = 0, sheets = 0, open_faces = 0;
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    const json expected = ReadJson(FixtureDir(name) / "expected.json");
    if (!expected["refusal"].is_null())
    {
      continue;
    }
    INFO("case " << name);
    const IoData iodata = FixtureIoData(name);
    mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
    const EdgeClassification &ec = stage.classification;
    REQUIRE(std::int64_t(stage.gathered.attribute.size()) == stage.triangles);
    const StatementStageResult st = ClassifyChains(ec, stage.chains, stage.X, stage.R);
    std::vector<std::vector<double>> raw;
    for (const EdgeChain &ch : stage.chains.chains)
    {
      raw.push_back(RawRows(ec, ch, st.scale));
    }
    const ProviderLayers layers = LayersOf(Guard(st.X), raw);
    const DeviceStageInput in = DeviceStageInputOf(
        iodata, ec, stage.chains, st, stage.gathered, layers.extent, stage.R, stage.X);
    const auto &n = expected["block"];
    CHECK(in.box == std::array<double, 6>{0.0, n[0].get<double>(), 0.0, n[1].get<double>(),
                                          0.0, n[2].get<double>()});
    DeviceStageResult out;
    if (std::string(name) == "M15a")
    {
      // C15 (P3B-R31 (1)): one face of two materials, a named stop of the stage.
      CHECK_THROWS_WITH(RunDeviceStage(in, out),
                        Catch::Matchers::ContainsSubstring(
                            "carries attributes 10 (PEC) and 20 (no metal kind)"));
      continue;
    }
    RunDeviceStage(in, out);
    cases++;
    // P3B-R44 (1): one timer a unit of the stage, in its order, within the stage's seconds,
    // and their line.
    REQUIRE(out.unit_seconds.size() == 15);
    double unit_sum = 0.0;
    for (const auto &[unit, seconds] : out.unit_seconds)
    {
      CHECK(seconds >= 0.0);
      unit_sum += seconds;
    }
    CHECK(unit_sum <= out.seconds);
    CHECK(out.unit_seconds.front().first == "metal and conductors");
    CHECK(out.unit_seconds[9].first == "section contents and homes");
    CHECK(out.unit_seconds.back().first == "station check");
    CHECK_THAT(DeviceStageLines(out, 1.0),
               Catch::Matchers::ContainsSubstring(
                   "device stage units (s): metal and conductors "));
    CHECK(out.metal.conductors.n_conductors == expected["n_conductors"].get<int>());
    // M8: P1 keeps a chain on a WavePortPEC face, no metal for P3b (P3B-R17) until P1's
    // port bit (round 19i's delta, not P3b's): no conductor, and the check names the
    // stations' missing own-sheet interval.
    const bool port_chain = std::string(name) == "M8";
    CHECK(out.device.outer_class.size() == ec.triangle.size());
    CHECK(out.device.layer.size() == ec.triangle.size());
    CHECK(out.kept.size() == stage.chains.chains.size());
    CHECK(out.check.findings.size() == (port_chain ? 1 : 0));
    CHECK((!port_chain ||
           (out.check.findings.size() == 1 &&
            out.check.findings[0].find("no own-sheet interval") != std::string::npos)));
    // P3B-R55 (2), R56: the claims a finding names are flagged STATION-CHECK (M8's), none
    // elsewhere; OPEN-FACE on flagged claims only; the findings' lines; an outer face's
    // centroid is near a face of its class, a point 1e3 away near none.
    std::vector<std::int32_t> flagged;
    for (std::size_t i = 0; i < out.claims.flags.size(); i++)
    {
      const std::uint8_t f = out.claims.flags[i];
      if (f & kClaimStationCheck)
      {
        flagged.push_back(static_cast<std::int32_t>(i));
      }
      CHECK((!(f & kClaimOpenFace) || (f & kClaimStationCheck)));
    }
    CHECK((flagged == out.check.claims && flagged.empty() == !port_chain));
    CHECK_THAT(DeviceStageLines(out, 1.0),
               Catch::Matchers::ContainsSubstring(
                   "station check: claims flagged STATION-CHECK " +
                   std::to_string(flagged.size()) + ", of which OPEN-FACE "));
    CHECK((!port_chain || DeviceStageLines(out, 1.0).find("station check finding 1: ") !=
                              std::string::npos));
    // MINORS-OWED 78 (the fix re-review's MINOR-1): the claims with bit 3 are the check's
    // claims; bit 4 exactly where one of a flagged claim's stations has an open outer face
    // within a = kStationAR R = 3 R of it (the stage's a).
    const StationList &listed = out.stations.stations;
    const double a = 3.0 * R;
    std::vector<std::uint8_t> open(out.claims.flags.size(), 0);
    for (std::size_t i = 0; i < listed.claim.size(); i++)
    {
      const std::int32_t c = listed.claim[i];
      if (c < 0 || c >= std::ssize(open))
      {
        continue;
      }
      open[c] =
          open[c] || ((out.claims.flags[c] & kClaimStationCheck) &&
                      OuterFaceNear(out.index, out.device, listed.x[i], a, kOuterOpen));
    }
    CHECK(flagged.size() == out.check.claims.size());
    for (std::size_t c = 0; c < open.size(); c++)
    {
      CHECK(((out.claims.flags[c] & kClaimOpenFace) != 0) == (open[c] != 0));
    }
    // A planted check on this fixture's index and device (MINORS-OWED 78, 81): one named
    // claim of one station 1e3 from every face (STATION-CHECK, no OPEN-FACE), then at an
    // open outer face's centroid (OPEN-FACE); a row-less finding flags every claim.
    const auto bits = [&](const StationCheck &check, const Point3 &x)
    {
      StationList one;
      one.claim = {0};
      one.x = {x};
      ClaimSet cs = out.claims;
      for (auto &f : cs.flags)
      {
        f &= static_cast<std::uint8_t>(~(kClaimStationCheck | kClaimOpenFace));
      }
      FlagCheckedClaims(check, one, out.index, out.device, a, cs);
      return std::pair{std::count_if(cs.flags.begin(), cs.flags.end(), [](std::uint8_t f)
                                     { return (f & kClaimStationCheck) != 0; }),
                       std::count_if(cs.flags.begin(), cs.flags.end(), [](std::uint8_t f)
                                     { return (f & kClaimOpenFace) != 0; })};
    };
    if (!out.claims.flags.empty())
    {
      StationCheck named;
      named.findings = {"a planted finding of station 0"};
      named.claims = {0};
      const Point3 far{in.box[1] + 1e3, in.box[3] + 1e3, in.box[5] + 1e3};
      CHECK(bits(named, far) == std::pair<std::ptrdiff_t, std::ptrdiff_t>{1, 0});
      for (std::size_t t = 0; t < out.device.outer_class.size(); t++)
      {
        if (out.device.outer_class[t] == kOuterOpen)
        {
          const auto &v = ec.triangle[t];
          Point3 X{};
          for (int d = 0; d < 3; d++)
          {
            X[d] = (ec.node[v[0]][d] + ec.node[v[1]][d] + ec.node[v[2]][d]) / 3.0;
          }
          CHECK(bits(named, X) == std::pair<std::ptrdiff_t, std::ptrdiff_t>{1, 1});
          open_faces++;
          break;
        }
      }
      StationCheck rowless;
      rowless.findings = {"a planted finding that names no row"};
      rowless.rowless_finding = true;
      CHECK(bits(rowless, far).first == std::ssize(out.claims.flags));
      const std::string line = "; EVERY claim, as a finding names no row";
      CHECK(DeviceStageLines(out, 1.0).find(line) == std::string::npos);
      out.check.rowless_finding = true;
      CHECK(DeviceStageLines(out, 1.0).find(line) != std::string::npos);
      out.check.rowless_finding = false;
    }
    for (std::size_t t = 0; t < out.device.outer_class.size(); t++)
    {
      if (out.device.outer_class[t] != kOuterNone)
      {
        const auto &v = ec.triangle[t];
        Point3 X{};
        for (int d = 0; d < 3; d++)
        {
          X[d] = (ec.node[v[0]][d] + ec.node[v[1]][d] + ec.node[v[2]][d]) / 3.0;
        }
        const std::uint8_t cls = out.device.outer_class[t];
        CHECK(OuterFaceNear(out.index, out.device, X, 1e-9, cls));
        CHECK(!OuterFaceNear(out.index, out.device, {X[0] + 1e3, X[1] + 1e3, X[2] + 1e3},
                             1e-9, cls));
        break;
      }
    }
    const ClaimSet &C = out.claims;
    REQUIRE(C.t0_r.size() == C.chain.size());
    REQUIRE(C.t1_r.size() == C.chain.size());
    for (std::size_t i = 0; i < C.chain.size(); i++)
    {
      const KeptPolyline &kp = out.kept[C.chain[i]];
      const double L = kp.s.back(), tol = 1e-9 * std::max(1.0, L);
      CHECK(C.t0_r[i] < C.t1_r[i]);
      // The reading and the kept arclength of these straight-sided chains agree.
      CHECK(std::abs(C.t0_r[i] - C.t0_k[i]) <= tol);
      CHECK(std::abs(C.t1_r[i] - C.t1_k[i]) <= tol);
    }
    claims += std::int64_t(C.chain.size());
    const StationList &S = out.stations.stations;
    for (std::size_t i = 0; i < S.kap.size(); i++)
    {
      CHECK(std::isnan(S.kap[i]) == std::isnan(S.kR[i]));
      CHECK((std::isnan(S.kap[i]) || S.kap[i] == S.kR[i] / R));
    }
    stations += std::int64_t(S.kap.size());
    // MINOR-3: KeptConductors, KeptMetalNormals and SheetMetalNear as the stage calls them.
    for (std::size_t c = 0; c < stage.chains.chains.size(); c++)
    {
      const EdgeChain &ch = stage.chains.chains[c];
      const KeptPolyline &kp = out.kept[c];
      const auto cond = KeptConductors(out.metal.conductors, ch);
      const auto nm = KeptMetalNormals(ec, ch);
      REQUIRE(cond.size() == kp.length.size());
      REQUIRE(nm.size() == kp.length.size());
      for (std::size_t k = 0; k < cond.size(); k++)
      {
        CHECK((port_chain ? cond[k] == kConductorNone
                          : cond[k] >= 0 && cond[k] < out.metal.conductors.n_conductors));
        CHECK(std::abs(std::sqrt(Dot(nm[k], nm[k])) - 1.0) <= 1e-12);
      }
      if (port_chain || layers.layer[c] < 0 || kp.length.empty() || !(kp.length[0] > 0.0))
      {
        continue;
      }
      const Point3 u = {(kp.x[1][0] - kp.x[0][0]) / kp.length[0],
                        (kp.x[1][1] - kp.x[0][1]) / kp.length[0],
                        (kp.x[1][2] - kp.x[0][2]) / kp.length[0]};
      const PieceFrame f{kp.x[0], u, nm[0], Cross(u, nm[0]), kp.length[0]};
      const SheetMetal own =
          SheetMetalNear(out.index, out.kept, in.materials, f, 3.0 * R, layers.layer[c]);
      const auto hit = std::find_if(own.edge.begin(), own.edge.end(), [&](const auto &e)
                                    { return e[0] == kp.x[0] && e[1] == kp.x[1]; });
      CHECK(hit != own.edge.end());
      CHECK(own.tri.size() == own.conductor.size());
      sheets++;
    }
  }
  CHECK(cases >= 17);
  CHECK(claims > 0);
  CHECK(stations > 0);
  CHECK(sheets > 0);
  CHECK(open_faces > 0);  // the planted OPEN-FACE read on at least one fixture
}

TEST_CASE("IdentificationV2 device stage: a section claim's band reaches its home (M17)",
          "[identificationv2][Serial]")
{
  // Package S-B (MINOR-3 of its review): the band contents are read once, by
  // RunSectionTest, and the homes take them from out.test.band. Fixture M17: two parallel
  // PEC films one cell apart; at R = 0.4 the section claims 3 and 5 each have the other
  // film's edge in their band (invariant, offset -2,500 tau quanta) beside a varying
  // entry; their homes carry it. The values as recorded at the package's tip.
  const IoData iodata = FixtureIoData("M17");
  mfem::Mesh serial((FixtureDir("M17") / "mesh.msh2").string());
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, 0.4);
  const EdgeClassification &ec = stage.classification;
  const StatementStageResult st = ClassifyChains(ec, stage.chains, stage.X, stage.R);
  std::vector<std::vector<double>> raw;
  for (const EdgeChain &ch : stage.chains.chains)
  {
    raw.push_back(RawRows(ec, ch, st.scale));
  }
  const ProviderLayers layers = LayersOf(Guard(st.X), raw);
  const DeviceStageInput in = DeviceStageInputOf(
      iodata, ec, stage.chains, st, stage.gathered, layers.extent, stage.R, stage.X);
  DeviceStageResult out;
  RunDeviceStage(in, out);
  CHECK(out.check.findings.empty());
  using Entry = std::array<std::int32_t, 3>;
  REQUIRE(out.test.band.size() == 8);
  for (std::size_t c = 0; c < out.test.band.size(); c++)
  {
    INFO("claim " << c);
    const bool reached = (c == 3 || c == 5);
    CHECK(out.test.band[c].invariant ==
          (reached ? std::vector<Entry>{{-2500, 0, 0}} : std::vector<Entry>{}));
    CHECK(out.test.band[c].varying == (reached ? 1 : 0));
  }
  CHECK(out.homes.claim_off == std::vector<std::int64_t>{0, 1, 2, 3, 4});
  CHECK(out.homes.claim == std::vector<std::int32_t>{1, 3, 5, 7});
  CHECK(out.homes.band_off == std::vector<std::int64_t>{0, 0, 1, 2, 2});
  CHECK(out.homes.band == std::vector<Entry>{{-2500, 0, 0}, {-2500, 0, 0}});
  CHECK(out.homes.varying == std::vector<std::uint8_t>{0, 1, 1, 0});
}

TEST_CASE("IdentificationV2 device stage: a bump surface's metal law beside an Ls sheet",
          "[identificationv2][Serial]")
{
  // The second chip's form (ruling P3B-R46 (1)): M1's mesh with its two films Ls sheets
  // (Impedance, Ls > 0) and the hole's walls, floor and ceiling (the bump surface) PEC.
  // Every metal interval of every station carries the law of the attribute of the flat
  // triangle under its midpoint on its sheet's plane, found here by a plan test of every
  // fixture triangle (not by the stage's index). R = 1 makes a = 3 R the film's width: the
  // midpoint of an interval from the film's outer edge then lies on the hole's floor or
  // ceiling beside the hole, on the film elsewhere, so both laws are read (an interval
  // takes its midpoint's law: the film-floor line is no metal edge and cuts no interval).
  const double R = 1.0;
  IoData iodata = FixtureIoData("M1");
  iodata.boundaries = config::BoundaryData(json::parse(
      R"({"PEC": {"Attributes": [12]}, "Impedance": [{"Attributes": [10, 11], "Ls": 4.5e-14}]})"));
  mfem::Mesh serial((FixtureDir("M1") / "mesh.msh2").string());
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
  const EdgeClassification &ec = stage.classification;
  const StatementStageResult st = ClassifyChains(ec, stage.chains, stage.X, stage.R);
  std::vector<std::vector<double>> raw;
  for (const EdgeChain &ch : stage.chains.chains)
  {
    raw.push_back(RawRows(ec, ch, st.scale));
  }
  const ProviderLayers layers = LayersOf(Guard(st.X), raw);
  const DeviceStageInput in = DeviceStageInputOf(
      iodata, ec, stage.chains, st, stage.gathered, layers.extent, stage.R, stage.X);
  REQUIRE(in.materials.at(12).law == kLawPec);
  REQUIRE(
      (in.materials.at(10).law == kLawLsSheet && in.materials.at(11).law == kLawLsSheet));
  DeviceStageResult out;
  RunDeviceStage(in, out);
  CHECK(out.metal.conductors.n_conductors == 1);
  CHECK(out.check.findings.empty());
  // The law of the flat metal triangles holding P in plan on P's plane: -1 none, -2 two.
  const auto law_at = [&](const Point3 &P)
  {
    int law = -1;
    for (std::size_t t = 0; t < ec.triangle.size(); t++)
    {
      const int att = ec.triangle_attribute[t];
      const Point3 &a = ec.node[ec.triangle[t][0]], &b = ec.node[ec.triangle[t][1]],
                   &c = ec.node[ec.triangle[t][2]];
      if ((att != 10 && att != 11 && att != 12) ||
          std::max({std::abs(a[2] - P[2]), std::abs(b[2] - P[2]), std::abs(c[2] - P[2])}) >
              1e-9)
      {
        continue;
      }
      const auto cross = [&](const Point3 &p, const Point3 &q)
      { return (p[0] - P[0]) * (q[1] - P[1]) - (q[0] - P[0]) * (p[1] - P[1]); };
      const double d = cross(a, b) + cross(b, c) + cross(c, a);
      if (std::min({cross(a, b) / d, cross(b, c) / d, cross(c, a) / d}) >= -1e-9)
      {
        const int l = (att == 12) ? kLawPec : kLawLsSheet;
        law = (law == -1 || law == l) ? l : -2;
      }
    }
    return law;
  };
  const StationList &S = out.stations.stations;
  std::int64_t n = 0, equal = 0, pec = 0, ls = 0;
  for (std::size_t i = 0; i < S.x.size(); i++)
  {
    for (std::int64_t p = S.m_off[i]; p < S.m_off[i + 1]; p++)
    {
      const double xm = 0.5 * (S.m_x_lo[p] + S.m_x_hi[p]);
      const double h = (S.m_sheet[p] == 1) ? S.h_facing[i] : 0.0;
      Point3 P;
      for (int k = 0; k < 3; k++)
      {
        P[k] = S.x[i][k] + xm * S.n_m[i][k] + h * S.n_z[i][k];
      }
      n++;
      equal += (law_at(P) == int(S.m_law[p]));
      pec += (S.m_law[p] == kLawPec);
      ls += (S.m_law[p] == kLawLsSheet);
    }
  }
  INFO("stations " << S.x.size() << ", intervals " << n << ": PEC " << pec << ", Ls "
                   << ls);
  CHECK(n > 0);
  CHECK(equal == n);
  CHECK(pec > 0);
  CHECK(ls > 0);
}

TEST_CASE("IdentificationV2 device stage: a stage's exception is the seam's named stop",
          "[identificationv2][Serial]")
{
  // MINORS-OWED 27: StageStopText runs the stage; an exception from it (the standard
  // library's or MFEM's) becomes the named text, nothing thrown; a stage that completes
  // gives no text.
  using Catch::Matchers::ContainsSubstring;
  int runs = 0;
  CHECK(StageStopText("stage A", [&]() { runs++; }).empty());
  CHECK(runs == 1);
  CHECK(StageStopText("stage B", []() { throw std::runtime_error("the root's reason"); }) ==
        "IDENTIFICATION v2 STOP in stage B: the root's reason");
  CHECK_THAT(StageStopText("stage C", []() { MFEM_VERIFY(false, "mfem's reason"); }),
             ContainsSubstring("IDENTIFICATION v2 STOP in stage C: ") &&
                 ContainsSubstring("mfem's reason"));
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 device stage at the seam: its files after P3's; its stop",
    "[identificationv2][Serial][Parallel]")
{
  // Commit 7 (note 13; MINORS-OWED 27), RouteIdentification at every rank count on the
  // shared metal fixture, R = 0.5 = 1.9 um: M1, the unit 3.8 mesh units (k = 3.8) and 1:
  // the pass's directory holds P1's, P2's, P3's and P3b's files, 'stations/' the station
  // files, R in mesh units and every length times k (W-78-9), the mesh file's sha256
  // (W-78-7); M15a: C15 inside P3b's stage stops every process by name, P1's, P2's and
  // P3's files written, none of P3b's.
  using Catch::Matchers::ContainsSubstring;
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  const auto seam = [&](const std::string &name, double L0, const std::string &out)
  {
    IoData iodata = FixtureIoData(name);
    iodata.units = Units(L0, 3.8e-6);
    iodata.model.mesh = (FixtureDir(name) / "mesh.msh2").string();
    iodata.problem.output = (temp_dir / out).string();
    mfem::Mesh serial(iodata.model.mesh);
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
    RouteIdentification(request, iodata, mesh, {0.5});
  };
  seam("M1", 1.0e-6, "k");
  seam("M1", 3.8e-6, "one");
  seam("M8", 1.0e-6, "m8");  // a station check finding (MINORS-OWED 78)
  CHECK_THROWS_WITH(seam("M15a", 1.0e-6, "stop"),
                    ContainsSubstring("IDENTIFICATION v2 STOP in the device stage (package "
                                      "P3b): ") &&
                        ContainsSubstring("carries attributes 10 (PEC) and 20"));
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  const fs::path pass = OnePass(temp_dir / "k");
  const auto names = NamesIn(pass), stopped = NamesIn(OnePass(temp_dir / "stop"));
  const auto in_both = [&](const auto &list)
  {
    for (const auto name : list)
    {
      CHECK(names.count(std::string(name)) == 1);
      CHECK(stopped.count(std::string(name)) == 1);
    }
  };
  in_both(kStatementDumpFileNames);
  in_both(kProviderDumpFileNames);
  for (const auto name : kDeviceDumpFileNames)
  {
    CHECK(names.count(std::string(name)) == 1);
    CHECK(stopped.count(std::string(name)) == 0);
  }
  CHECK((names.count("kept.npy") == 1 && stopped.count("kept.npy") == 1));  // P1's
  // The station files' header (note 11.8) and the mesh file's sha256 (W-78-7).
  const auto bytes_of = [](const fs::path &p)
  {
    std::ifstream in(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  const double k = Units(1.0e-6, 3.8e-6).GetMeshLengthRelativeScale();
  const json header = json::parse(bytes_of(pass / "stations" / "header.json"));
  CHECK(header["R"].get<double>() == 0.5 * k);
  // P3B-R44 (3): one mesh unit in metres beside R, and the recorder's words where it is a
  // micrometre (the builder's reader compares them, note 11.9); another unit named.
  CHECK(std::abs(header["unit_m"].get<double>() - 1.0e-6) <= 1.0e-21);
  CHECK(header["units"] == "mesh units (um); kap 1 / mesh unit");
  const json header_one =
      json::parse(bytes_of(OnePass(temp_dir / "one") / "stations" / "header.json"));
  CHECK(std::abs(header_one["unit_m"].get<double>() - 3.8e-6) <= 1.0e-20);
  CHECK(header_one["units"] == "mesh units (3.8e-06 m); kap 1 / mesh unit");
  CHECK(header_one["R"].get<double>() == 0.5);
  CHECK(header["n_conductors"] ==
        ReadJson(FixtureDir("M1") / "expected.json")["n_conductors"]);
  CHECK(header["mesh_sha256"] == Sha256Hex(bytes_of(FixtureDir("M1") / "mesh.msh2")));
  CHECK(header["identification_digest"].get<std::string>().size() == 64);
  CHECK(header["arrays"].size() == 47);
  CHECK(header["n_stations"].get<std::int64_t>() > 0);
  CHECK(header["n_sub"].get<std::int64_t>() > 0);
  CHECK(NamesIn(pass / "stations").size() == 48);
  // Every array's sha256 (StationSha256Hex: the CPU's where it serves) is the portable
  // routine's of the file's bytes (package S-B); the written check_findings are the
  // check's: none on M1, M8's one (MINORS-OWED 78).
  std::size_t portable = 0;
  for (const auto &a : header["arrays"])
  {
    const auto file =
        npy::ParseNpy(bytes_of(pass / "stations" / a["file"].get<std::string>()));
    portable += a["sha256"] == Sha256Hex(file.data);
  }
  CHECK(portable == 47);
  CHECK(header["check_findings"].empty());
  const json header_m8 =
      json::parse(bytes_of(OnePass(temp_dir / "m8") / "stations" / "header.json"));
  REQUIRE(header_m8["check_findings"].size() == 1);
  CHECK_THAT(header_m8["check_findings"][0].get<std::string>(),
             ContainsSubstring("no own-sheet interval"));
  // Every file of k equals the file of 1 with its lengths times k (1 / k for kap).
  const auto same_times = [&](const fs::path &rel, double f)
  {
    const auto a = npy::ParseNpy(bytes_of(pass / rel)),
               b = npy::ParseNpy(bytes_of(OnePass(temp_dir / "one") / rel));
    if (f == 1.0 || a.data.size() != b.data.size())
    {
      return a.data == b.data;
    }
    std::vector<double> x(a.data.size() / sizeof(double)), y(x.size());
    std::memcpy(x.data(), a.data.data(), a.data.size());
    std::memcpy(y.data(), b.data.data(), b.data.size());
    for (std::size_t i = 0; i < x.size(); i++)
    {
      if (!(std::isnan(x[i]) && std::isnan(y[i])) && x[i] != y[i] * f)
      {
        return false;
      }
    }
    return true;
  };
  const std::set<std::string> lengths = {"s",      "s_lo",     "s_hi",     "x",    "m_x_lo",
                                         "m_x_hi", "h_facing", "w_seg",    "i_x",  "i_h",
                                         "s_ev0",  "s_ev1",    "t0_k",     "t1_k", "t0_r",
                                         "t1_r",   "span_xi0", "span_xi1", "name"};
  std::int64_t scaled = 0;
  for (const auto &a : header["arrays"])
  {
    const std::string name = a["name"];
    INFO("station field " << a["file"]);
    CHECK(same_times(fs::path("stations") / a["file"].get<std::string>(),
                     name == "kap" ? 1.0 / k : (lengths.count(name) ? k : 1.0)));
    scaled += lengths.count(name);
  }
  for (const auto file : kDeviceDumpFileNames)
  {
    const std::string f(file),
        name = f.substr(f.find('.') + 1, f.rfind('.') - f.find('.') - 1);
    INFO("list file " << f);
    CHECK((f == "stations" || same_times(f, lengths.count(name) ? k : 1.0)));
    scaled += (f != "stations" && lengths.count(name)) ? 1 : 0;
  }
  CHECK(scaled == 19);
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 device stage at the seam: P3's layer extents reach it",
                 "[identificationv2][Serial][Parallel]")
{
  // MINORS-OWED 126 (MINOR-3 of the join check of round 19i): the seam hands P3's layer
  // extents to P3b's stage (ProviderStageOnRoot's extent_um). M1's two films lie on two
  // layers: the pass's KeptDevice.layer.npy is the stage's own on P3's extents from P2's
  // rows (on M1 the fold the seam reads first moves no layer extent), both
  // layers among the triangles, and no claim of the pass is flagged STATION-CHECK. Without
  // the extents every triangle reads -1 and every claim is flagged.
  const double R = 0.5;
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  IoData iodata = FixtureIoData("M1");
  iodata.units = Units(1.0e-6, 3.8e-6);
  iodata.model.mesh = (FixtureDir("M1") / "mesh.msh2").string();
  iodata.problem.output = (temp_dir / "layers").string();
  {
    mfem::Mesh serial(iodata.model.mesh);
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
    RouteIdentification(request, iodata, mesh, {R});
  }
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  mfem::Mesh serial(iodata.model.mesh);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
  StatementStageResult st;
  ProviderLayers layers;
  DeviceStageInput in;
  DeviceInputOn(iodata, stage, stage.chains, st, layers, in);
  REQUIRE(layers.extent.size() == 2);
  DeviceStageResult out;
  RunDeviceStage(in, out);
  const auto data_of = [&](const char *name)
  {
    std::ifstream f(OnePass(temp_dir / "layers") / name, std::ios::binary);
    return npy::ParseNpy(std::string(std::istreambuf_iterator<char>(f), {})).data;
  };
  const auto layer = data_of("KeptDevice.layer.npy");
  std::vector<std::int32_t> got(layer.size() / sizeof(std::int32_t));
  std::memcpy(got.data(), layer.data(), got.size() * sizeof(std::int32_t));
  CHECK(got == out.device.layer);
  CHECK(std::count(got.begin(), got.end(), 0) > 0);
  CHECK(std::count(got.begin(), got.end(), 1) > 0);
  const auto flags = data_of("ClaimSet.flags.npy");
  REQUIRE(!flags.empty());
  for (const char f : flags)
  {
    CHECK((static_cast<std::uint8_t>(f) & kClaimStationCheck) == 0);
  }
}

TEST_CASE("IdentificationV2 device stage: a loop walked from four starts (W44)",
          "[identificationv2][Serial]")
{
  // P5's review's question W44: does a served section value depend on where a loop's walk
  // starts when a home is split there? The round film and the ring beside it (three loops,
  // the disc's 32 outline nodes kept, a home around it), every loop walked from four kept
  // nodes (its raw arrays rotated, its kept indices re-based); P2's statement, P3's layers
  // and P3b's stage on each walk: the stations as sets (matched by x within tau_id) with
  // their weights, frames, kap, kR, flags and metal, wall and image rows, and the sum of
  // weight x kR over the homes.
  const double R = 0.025;
  const IoData iodata = DiskFilmIoData();
  mfem::Mesh serial = DiskFilmMesh(16, true);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
  REQUIRE(stage.chains.chains.size() == 3);
  for (const EdgeChain &loop : stage.chains.chains)
  {
    const std::size_t n = loop.node.size();
    REQUIRE((loop.loop && loop.kept.size() >= 32));
    REQUIRE(
        (loop.piece.size() == n && loop.fixed.size() == n && loop.nearband.size() == n));
  }
  const double tau_id = FilterTolerance(stage.X, stage.R);
  std::vector<StationList> walked;
  std::vector<double> served;
  for (std::size_t j = 0; j < 4; j++)
  {
    ChainSet chains = stage.chains;
    for (EdgeChain &ch : chains.chains)
    {
      // Starts at kept nodes 0, m / 4 + 1, m / 2 + 2, 3 m / 4 + 3 (not the symmetric
      // places).
      const std::size_t m = ch.kept.size(), n = ch.node.size(), o = ch.kept[j * m / 4 + j];
      std::rotate(ch.node.begin(), ch.node.begin() + o, ch.node.end());
      std::rotate(ch.piece.begin(), ch.piece.begin() + o, ch.piece.end());
      std::rotate(ch.fixed.begin(), ch.fixed.begin() + o, ch.fixed.end());
      std::rotate(ch.nearband.begin(), ch.nearband.begin() + o, ch.nearband.end());
      for (auto &k : ch.kept)
      {
        k = (k + n - o) % n;
      }
      std::sort(ch.kept.begin(), ch.kept.end());
    }
    StatementStageResult st;
    ProviderLayers layers;
    DeviceStageInput in;
    DeviceInputOn(iodata, stage, chains, st, layers, in);
    DeviceStageResult out;
    RunDeviceStage(in, out);
    INFO("start " << j);
    CHECK(out.check.findings.empty());
    CHECK(out.homes.span_off.size() >= 2);
    const StationList &S = out.stations.stations;
    double sum = 0.0;
    std::int64_t t1 = 0, near = 0;
    for (std::size_t i = 0; i < S.kR.size(); i++)
    {
      if (S.claim_kind[i] == kClaimKindT1 && !std::isnan(S.kR[i]))
      {
        sum += (S.s_hi[i] - S.s_lo[i]) * S.kR[i];
        t1++;
      }
      near += (S.m_off[i + 1] - S.m_off[i] > 1) ? 1 : 0;  // the other film met
    }
    // Measured: 3,128 stations in 256 sub-stretches, 2,392 of the homes with kR read, 2,176
    // meeting the ring's metal within a = 3 R at every start.
    CHECK(t1 > 2000);
    CHECK(near > 2000);
    CHECK(S.x.size() > 10 * out.stations.subs.s_ev0.size());
    served.push_back(sum);
    walked.push_back(S);
  }
  // THE ANSWER (W44): every kept node is a cut of the stations (StretchPieces) and the
  // start is a kept node, so a walk's start moves no cell: the four walks' stations are ONE
  // SET. Measured differences of a matched pair: 0 in the frame, the walls, the images,
  // every integer field and row size; at most 4.4e-16 in a weight and 1.5e-16 in a metal
  // interval (mesh units), 1.0e-15 in kR (4.1e-14 in kap = kR / R), about 2e-15 relative in
  // the sum of weight x kR: round-off.
  for (std::size_t j = 1; j < 4; j++)
  {
    INFO("start " << j);
    const StationSetDiff d = CompareStationSets(walked[0], walked[j], tau_id);
    CHECK(walked[j].x.size() == walked[0].x.size());
    CHECK(d.unmatched == 0);
    CHECK(d.integers == 0);
    CHECK(d.x <= tau_id);
    CHECK(d.frame == 0.0);
    CHECK(d.weight <= tau_id);
    CHECK(d.metal <= tau_id);
    CHECK(d.walls <= tau_id);
    CHECK(d.images <= tau_id);
    CHECK(d.kR <= 1e-14);
    CHECK(d.kap <= 1e-14 / R);
    CHECK(std::abs(served[j] - served[0]) <= 1e-14 * std::abs(served[0]));
  }
}

TEST_CASE("IdentificationV2 device stage: the check-restore after an adaptive round",
          "[identificationv2][Serial]")
{
  // Note 13.5 (spec ruling R17 (C)) through a developer path, as P1's T8 (an adaptive run
  // passes the seam once today, P0-R5): the round film's stage at the start; the mesh
  // refined uniformly (straight-sided: the kept nodes, conductors and items the same)
  // restores the start's lists byte for byte; refined with its new outline nodes moved
  // onto the circle (the kept nodes changed) the stage identifies again, named, as a
  // fresh stage on that mesh does.
  using Catch::Matchers::ContainsSubstring;
  const double R = 0.01;
  const IoData iodata = DiskFilmIoData();
  const auto Stage = [&](mfem::Mesh &serial)
  {
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    return RunEdgeStage(iodata, mesh, R);
  };
  mfem::Mesh serial = DiskFilmMesh(16);
  const EdgeStageResult stage0 = Stage(serial);
  StatementStageResult st0;
  ProviderLayers l0;
  DeviceStageInput in0;
  DeviceInputOn(iodata, stage0, stage0.chains, st0, l0, in0);
  DeviceStageResult start;
  RunDeviceStage(in0, start);
  REQUIRE(start.stations.stations.x.size() == 32);  // one cell a kept segment, nothing near
  // The straight-sided round: restored.
  mfem::Mesh refined(serial);
  refined.UniformRefinement();
  const EdgeStageResult stage1 = Stage(refined);
  REQUIRE(stage1.classification.node.size() > stage0.classification.node.size());
  StatementStageResult st1;
  ProviderLayers l1;
  DeviceStageInput in1;
  DeviceInputOn(iodata, stage1, stage1.chains, st1, l1, in1);
  DeviceStageResult round1;
  CHECK_THAT(CheckRestoreDeviceStage(in1, start, round1),
             ContainsSubstring("inputs equal the start's") &&
                 ContainsSubstring("RESTORED"));
  const StationList &S0 = start.stations.stations, &S1 = round1.stations.stations;
  CHECK((S1.x == S0.x && S1.s_lo == S0.s_lo && S1.s_hi == S0.s_hi && S1.flags == S0.flags));
  CHECK((std::memcmp(S1.kR.data(), S0.kR.data(), S0.kR.size() * sizeof(double)) == 0 &&
         S1.kR.size() == S0.kR.size()));
  CHECK((round1.claims.t0_k == start.claims.t0_k &&
         round1.claims.flags == start.claims.flags));
  CHECK(round1.homes.span_xi0 == start.homes.span_xi0);
  CHECK(round1.metal.conductors.n_conductors == 1);
  CHECK(round1.device.layer.size() == stage1.classification.triangle.size());
  CHECK(round1.unit_seconds.back().first == "restored from the start");
  // The curved round: the outline's new nodes (the chords' midpoints) moved onto the circle
  // (not the midpoints of two corner cells' inner diagonals, on the 45-degree rays).
  mfem::Mesh curved(serial);
  curved.UniformRefinement();
  int moved = 0;
  for (int i = 0; i < curved.GetNV(); i++)
  {
    double *x = curved.GetVertex(i);
    const double e = std::hypot(x[0] - 0.5, x[1] - 0.5);
    if (std::abs(x[2] - 0.5) < 1e-12 && e > 0.24 && e < 0.25 - 1e-9 &&
        std::abs(std::abs(x[0] - 0.5) - std::abs(x[1] - 0.5)) > 1e-9)
    {
      x[0] = 0.5 + (x[0] - 0.5) * 0.25 / e;
      x[1] = 0.5 + (x[1] - 0.5) * 0.25 / e;
      moved++;
    }
  }
  REQUIRE(moved == 32);
  const EdgeStageResult stage2 = Stage(curved);
  REQUIRE(stage2.chains.chains.size() == 1);
  CHECK(stage2.chains.chains[0].kept.size() == 64);
  StatementStageResult st2;
  ProviderLayers l2;
  DeviceStageInput in2;
  DeviceInputOn(iodata, stage2, stage2.chains, st2, l2, in2);
  DeviceStageResult round2, fresh;
  CHECK_THAT(CheckRestoreDeviceStage(in2, start, round2),
             ContainsSubstring("inputs changed (") &&
                 ContainsSubstring("IDENTIFIED AGAIN"));
  RunDeviceStage(in2, fresh);
  const StationList &S2 = round2.stations.stations, &F = fresh.stations.stations;
  CHECK((S2.x == F.x && S2.s_lo == F.s_lo && S2.s_hi == F.s_hi && S2.flags == F.flags));
  CHECK(S2.x.size() != S0.x.size());
  CHECK(round2.claims.t0_k == fresh.claims.t0_k);
  CHECK(round2.unit_seconds.size() == 15);
}

TEST_CASE("IdentificationV2 device stage: a chip's kept arclength read lane-side (MINOR-4)",
          "[identificationv2][Parallel]")
{
  // MINOR-4's count (wording W-78-6): a run's own configuration through P1's edge stage,
  // the fold decision and P2's statement as the seam runs them; the chains whose kept
  // polyline's arclength (KeptPolylineOf.s, mesh units) differs at a node from P2's kept_s
  // / scale, bit for bit, counted, P3's tilted chains (layer -1) and the unread ones apart;
  // printed.
  const char *config = std::getenv("PALACE_IDV2_P3B_CHIP_CONFIG");
  if (!config)
  {
    SKIP("Set PALACE_IDV2_P3B_CHIP_CONFIG (a run's configuration) to run it");
  }
  IoData iodata(config, false);
  const auto mesh = mesh::ReadMesh(iodata, MPI_COMM_WORLD);
  const double R = PassRadiusOf(iodata, {}).R;
  EdgeStageResult stage = RunEdgeStage(iodata, *mesh, R);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  EdgeClassification &ec = stage.classification;
  DecideFolds(ec, stage.X, stage.R);
  const ChainSet chains = RebuildChainsAfterFolds(ec, stage.X, stage.R);
  const StatementStageResult st =
      ClassifyStatementInput(StatementInputOf(ec, chains, stage.X, stage.R));
  std::vector<std::vector<double>> raw;
  for (const EdgeChain &ch : chains.chains)
  {
    raw.push_back(RawRows(ec, ch, st.scale));
  }
  const ProviderLayers layers = LayersOf(Guard(st.X), raw);
  REQUIRE(st.chains.size() == chains.chains.size());
  std::int64_t equal = 0, differ = 0, tilted = 0, unread = 0, nodes = 0;
  double largest = 0.0;
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const auto &ks = st.chains[c].kept_s;
    if (ks.empty() || layers.layer[c] < 0)
    {
      (ks.empty() ? unread : tilted)++;
      continue;
    }
    const KeptPolyline kp = KeptPolylineOf(ec, chains.chains[c]);
    bool same = ks.size() <= kp.s.size();
    for (std::size_t k = 0; k < std::min(ks.size(), kp.s.size()); k++, nodes++)
    {
      same = same && kp.s[k] == ks[k] / st.scale;
      largest = std::max(largest, std::abs(kp.s[k] - ks[k] / st.scale));
    }
    (same ? equal : differ)++;
  }
  std::printf("MINOR-4 kept arclength: chains %zu, bit for bit %lld, differ %lld (largest "
              "%.3e mesh units over %lld nodes), tilted %lld, unread %lld, scale %.17g\n",
              chains.chains.size(), (long long)equal, (long long)differ, largest,
              (long long)nodes, (long long)tilted, (long long)unread, st.scale);
  CHECK(equal + differ + tilted + unread == std::int64_t(chains.chains.size()));
}

TEST_CASE("IdentificationV2 device stage: a cell count beyond int32 stops every process",
          "[identificationv2][Serial][Parallel]")
{
  // P3B-R55 (1): a planted count beyond int32 (the narrow term's at d_min 1e-6 and a rate
  // of 1e3 over l = 1) thrown inside the stage on the root becomes the named stop of every
  // process through the route's two calls (StageStopText on the root, StopOnRootText at
  // every rank): never a conversion out of range, never a hang.
  using Catch::Matchers::ContainsSubstring;
  const StationParams q{5.7, 0.038, 1e-9};
  std::string text;
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    text = StageStopText("the device stage (package P3b)",
                         [&]()
                         {
                           static_cast<void>(
                               NarrowCells({true, 500.0 + 1e-6, 1e3}, kNarrowGapC, 1.0, q));
                         });
  }
  CHECK_THROWS_WITH(
      StopOnRootText(MPI_COMM_WORLD, text),
      ContainsSubstring("IDENTIFICATION v2 STOP in the device stage (package "
                        "P3b): identification v2: the narrow width's cell "
                        "count 7.04") &&
          ContainsSubstring("beyond int32 (rate 1.000000e+03, l 1.000000e+00"));
}

TEST_CASE("IdentificationV2 device stage: the station curvature over the ranks, and read "
          "again one by one after a call that does not complete",
          "[identificationv2][Serial][Parallel]")
{
  // M1 through the stage on the root three times: alone (the chains read one by one), with
  // the run's ranks (each chain in the rule's pieces under the fair share) and with a
  // spread that refuses every call (finished before the stage): the stations' kR and kap
  // are the same to the bit, and the stage's lines tell the chains cut, the items, the
  // calls and the one read again.
  const double R = 0.5;
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const IoData iodata = FixtureIoData("M1");
    mfem::Mesh serial((FixtureDir("M1") / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
    StatementStageResult st;
    ProviderLayers layers;
    DeviceStageInput in;
    DeviceInputOn(iodata, stage, stage.chains, st, layers, in);
    DeviceStageResult alone, over, fell;
    RunDeviceStage(in, alone);
    const StationList &S = alone.stations.stations;
    std::vector<std::size_t> n(st.chains.size(), 0);
    for (const std::int32_t ch : S.chain)
    {
      n.at(static_cast<std::size_t>(ch))++;
    }
    const std::size_t P = static_cast<std::size_t>(spread.Size());
    const std::size_t share = (S.chain.size() + P - 1) / P;
    std::int64_t cut = 0, items = 0;
    for (std::size_t ch = 0; ch < n.size(); ch++)
    {
      const std::size_t k =
          n[ch] ? StationCurvaturePieces(st.chains[ch].reading, n[ch], share) : 0;
      cut += (k > 1), items += static_cast<std::int64_t>(k);
    }
    INFO("M1: " << S.chain.size() << " stations on " << n.size() << " chains at " << P
                << " ranks: " << cut << " cut, " << items << " items");
    in.spread = &spread;
    RunDeviceStage(in, over);
    RootSpread refused(MPI_COMM_SELF);
    refused.Finish();
    in.spread = &refused;
    RunDeviceStage(in, fell);
    CHECK(alone.curvature_calls == 0);
    CHECK(over.curvature_cut == cut);
    CHECK(over.curvature_pieces == items);
    CHECK(over.curvature_calls >= 1);
    CHECK(S.chain.size() == 72);
    CHECK(std::count(n.begin(), n.end(), std::size_t(36)) == 2);
    CHECK(cut == (P >= 3 ? 2 : 0));  // M1's two chains of 36 stations: cut from 3 ranks on
    CHECK(over.curvature_falls == 0);
    CHECK(fell.curvature_falls == 1);
    CHECK(fell.curvature_calls == 0);
    const auto same = [](const std::vector<double> &a, const std::vector<double> &b)
    { return a.size() == b.size() && std::memcmp(a.data(), b.data(), 8 * a.size()) == 0; };
    for (const DeviceStageResult *r : {&over, &fell})
    {
      CHECK(same(r->stations.stations.kR, S.kR));
      CHECK(same(r->stations.stations.kap, S.kap));
    }
    CHECK_THAT(DeviceStageLines(over, 1.0),
               Catch::Matchers::ContainsSubstring("over the ranks: " + std::to_string(cut) +
                                                  " chains cut into pieces, " +
                                                  std::to_string(items) + " items"));
    CHECK_THAT(DeviceStageLines(fell, 1.0),
               Catch::Matchers::ContainsSubstring(
                   "read again one by one after a call that did not complete: 1 times"));
  }
  spread.Finish();
}
