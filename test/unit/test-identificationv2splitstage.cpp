// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

// THE SHARED METAL FIXTURE (P3b design note 5.5; test/data/identificationv2/metal/), read
// as P3b's stage test reads it.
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

// One mesh through the seam's stages before P5 on the root (P1's edge stage, P2's
// statement, P3's map and layers, P3b's device stage), held for P5's stage. fold: the
// fold decision and the chains after it as the seam runs them (a chip), else P1's chains.
struct ThroughDevice
{
  EdgeStageResult stage;
  ChainSet chains;
  StatementStageResult statement;
  ProviderStageResult provider;
  DeviceStageResult device;
};
void RunThroughDevice(const IoData &iodata, const mfem::ParMesh &mesh, double R, bool fold,
                      ThroughDevice &t)
{
  const auto started = std::chrono::steady_clock::now();
  const auto note = [&](const char *what)
  {
    if (fold)
    {
      std::fprintf(
          stderr, "P5 chip: %s at %.1f s, the root's memory %.3f GB (peak %.3f GB)\n", what,
          std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count(),
          double(memory_reporting::GetCurrentMemory()) / 1e9,
          double(memory_reporting::GetPeakMemory()) / 1e9);
    }
  };
  t.stage = RunEdgeStage(iodata, mesh, R);
  if (!Mpi::Root(mesh.GetComm()))
  {
    return;
  }
  note("P1's edge stage");
  if (fold)
  {
    std::fprintf(stderr, "P5 chip: X = %.17g, R = %.17g (nondimensional), %zu chains\n",
                 t.stage.X, t.stage.R, t.stage.chains.chains.size());
  }
  EdgeClassification &ec = t.stage.classification;
  if (fold)
  {
    DecideFolds(ec, t.stage.X, t.stage.R);
    t.chains = RebuildChainsAfterFolds(ec, t.stage.X, t.stage.R);
    t.statement =
        ClassifyStatementInput(StatementInputOf(ec, t.chains, t.stage.X, t.stage.R));
  }
  else
  {
    t.chains = t.stage.chains;
    t.statement = ClassifyChains(ec, t.chains, t.stage.X, t.stage.R);
  }
  std::vector<std::vector<double>> raw;
  for (const EdgeChain &ch : t.chains.chains)
  {
    raw.push_back(RawRows(ec, ch, t.statement.scale));
  }
  note("P2's statement");
  const auto points = StatementDumpPointsOf(t.statement, ec, t.chains, 1.0);
  t.provider = RunProviderStage(t.statement, raw, points, StatementArmTable());
  const DeviceStageInput in =
      DeviceStageInputOf(iodata, ec, t.chains, t.statement, t.stage.gathered,
                         t.provider.layers.extent, t.stage.R, t.stage.X);
  note("P3's map");
  RunDeviceStage(in, t.device);
  note("P3b's stage");
}

// THE SEAM ON THE STAGE'S LIST (note 7.1 (d), U15's form on a real mesh): per kept chain
// holding a claim the spans, sorted by start, meet end to start bit for bit, an open chain
// from 0 to P3b's kept length bit for bit, a loop closed on its first span, no span of no
// length but a whole loop's (xi0 == xi1, WHOLE_LOOP); a chain without a claim holds no
// span; every T1 row equals its home bit for bit; the lengths sum to the claimed chains'
// kept length within 1e-12 relative. Returns the first failure ('' none).
std::string StageSeam(const split::OwnerList &o, const ThroughDevice &t)
{
  const ClaimSet &cl = t.device.claims;
  const SectionHomes &h = t.device.homes;
  const std::size_t n_chains = t.device.kept.size();
  std::vector<std::uint8_t> claimed(n_chains, 0);
  for (const std::int32_t c : cl.chain)
  {
    claimed[c] = 1;
  }
  struct Span
  {
    double a, b;
    bool whole;
  };
  std::vector<std::vector<Span>> per(n_chains);
  for (std::size_t r = 0; r < o.tier.size(); r++)
  {
    for (auto s = o.span_off[r]; s < o.span_off[r + 1]; s++)
    {
      per[o.span_chain[s]].push_back(
          {o.span_xi0[s], o.span_xi1[s], (o.flags[r] & split::kOwnerWholeLoop) != 0});
    }
  }
  double total = 0.0, gamma = 0.0;
  for (std::size_t c = 0; c < n_chains; c++)
  {
    const std::string at = "chain " + std::to_string(c) + ": ";
    auto &v = per[c];
    if (!claimed[c])
    {
      if (!v.empty())
      {
        return at + "a span on a chain without a claim";
      }
      continue;
    }
    const bool loop = t.device.kept[c].loop;
    const double L = t.device.kept[c].s.back();
    gamma += L;
    std::sort(v.begin(), v.end(), [](const Span &u, const Span &w) { return u.a < w.a; });
    if (v.empty())
    {
      return at + "not covered";
    }
    if (v.size() == 1 && v[0].whole)
    {
      if (!loop || v[0].a != v[0].b)
      {
        return at + "a whole span off a loop or with xi0 != xi1";
      }
      total += L;
      continue;
    }
    for (std::size_t i = 0; i < v.size(); i++)
    {
      double len = v[i].b - v[i].a;
      len = (loop && len < 0.0) ? len + L : len;
      if (v[i].whole || !(len > 0.0))
      {
        return at + "a whole span beside others, or a span of no length";
      }
      total += len;
      if (i + 1 < v.size() && v[i].b != v[i + 1].a)
      {
        return at + "a gap or an overlap at " + std::to_string(v[i].b);
      }
    }
    if (loop ? v.back().b != v.front().a : (v.front().a != 0.0 || v.back().b != L))
    {
      return at + "the chain's ends are not its first and last span's";
    }
  }
  if (!(std::abs(total - gamma) <= 1e-12 * gamma))
  {
    return "the lengths sum to " + std::to_string(total) + ", the claimed chains' " +
           std::to_string(gamma);
  }
  std::size_t home = 0;
  for (std::size_t r = 0; r < o.tier.size(); r++)
  {
    if (o.tier[r] != split::kTierSectionHome)
    {
      continue;
    }
    for (home = 0; home + 1 < h.claim_off.size(); home++)
    {
      if (h.claim[h.claim_off[home]] == o.prov[o.prov_off[r]])
      {
        break;
      }
    }
    const auto s = static_cast<std::size_t>(o.span_off[r]);
    if (home + 1 >= h.claim_off.size() || o.span_off[r + 1] - o.span_off[r] != 1 ||
        o.span_chain[s] != h.span_chain[home] || o.span_xi0[s] != h.span_xi0[home] ||
        o.span_xi1[s] != h.span_xi1[home] || (o.flags[r] & 3) != h.flags[home])
    {
      return "a T1 row differs from its home " + std::to_string(home);
    }
  }
  return "";
}

// P5-R33 (C2): OwnerList.flags bits 3-4 of every row = the union of ClaimSet.flags bits 3-4
// over the claims it holds (T1 the home's, T3-T5 its provenance, T2 its stretch's).
// Returns the rows that differ.
std::int64_t FlagRowsOff(const SplitStageResult &r, const ClaimSet &cl)
{
  const split::OwnerList &o = r.owners.list;
  std::vector<std::vector<std::int32_t>> held(o.tier.size());
  for (std::size_t i = 0; i < o.tier.size(); i++)
  {
    if (o.tier[i] != split::kTierCornerMember)
    {
      held[i].assign(o.prov.begin() + o.prov_off[i], o.prov.begin() + o.prov_off[i + 1]);
    }
  }
  for (std::size_t i = 0; i < r.split.t2_region.size(); i++)
  {
    for (std::size_t s = 0; s < r.split.region.size(); s++)
    {
      if (r.split.region[s] == r.split.t2_region[i])
      {
        const auto &c = r.split.stretches.stretches[s].claims;
        held[r.owners.t2_row[i]].insert(held[r.owners.t2_row[i]].end(), c.begin(), c.end());
      }
    }
  }
  std::int64_t off = 0;
  for (std::size_t i = 0; i < o.tier.size(); i++)
  {
    std::uint8_t want = 0;
    for (const std::int32_t c : held[i])
    {
      want |= cl.flags[c] & (kClaimStationCheck | kClaimOpenFace);
    }
    off += ((o.flags[i] & (kClaimStationCheck | kClaimOpenFace)) != want) ? 1 : 0;
  }
  return off;
}

// P5-R33 (C1): the stage's box query against P3b's on boxes about every kept segment
// (dilated by d) on every layer and the tilted walls: its first six lists equal
// QueryMetalInBox's exactly; its outer triangles sorted and unique, each meeting the 3D
// box; and, with an unbounded z range, those of them P3b's query keeps (metal kind, a
// queried layer) are exactly P3b's triangles of an outer class. compared: the triangles in
// both.
std::string QueryAgrees(const ThroughDevice &t, double d, std::int64_t &compared)
{
  const DeviceStageResult &D = t.device;
  const auto &cl = t.stage.classification;
  std::vector<std::int32_t> layers = {-1};
  for (std::size_t l = 0; l < t.provider.layers.extent.size(); l++)
  {
    layers.push_back(static_cast<std::int32_t>(l));
  }
  const double inf = std::numeric_limits<double>::infinity();
  for (const KeptPolyline &kp : D.kept)
  {
    for (std::size_t k = 0; k + 1 < kp.x.size() + (kp.loop ? 1 : 0); k++)
    {
      const Point3 &a = kp.x[k], &b = kp.x[(k + 1) % kp.x.size()];
      split::MetalInBoxQuery q;
      q.x0 = std::min(a[0], b[0]) - d;
      q.x1 = std::max(a[0], b[0]) + d;
      q.y0 = std::min(a[1], b[1]) - d;
      q.y1 = std::max(a[1], b[1]) + d;
      q.layers = layers;
      const MetalInBox p3b = QueryMetalInBox(D.index, {q.x0, q.x1, q.y0, q.y1, layers});
      q.z_lo = std::min(a[2], b[2]) - d;
      q.z_hi = std::max(a[2], b[2]) + d;
      const split::MetalInBox box = SplitMetalInBox(D.index, D.device, q);
      if (box.triangle != p3b.triangle || box.conductor != p3b.conductor ||
          box.subedge != p3b.subedge || box.subedge_conductor != p3b.subedge_conductor ||
          box.kept_chain != p3b.kept_chain || box.kept_seg != p3b.kept_seg)
      {
        return "a list of P3b's answer differs";
      }
      const auto &o = box.outer_triangle;
      if (!std::is_sorted(o.begin(), o.end()) ||
          std::adjacent_find(o.begin(), o.end()) != o.end())
      {
        return "the outer triangles are not sorted and unique";
      }
      for (const std::int64_t tri : o)
      {
        double lo = inf, hi = -inf;
        for (const std::int64_t v : cl.triangle[tri])
        {
          lo = std::min(lo, cl.node[v][2]);
          hi = std::max(hi, cl.node[v][2]);
        }
        if (D.device.outer_class[tri] == kOuterNone || hi < q.z_lo || lo > q.z_hi)
        {
          return "an outer triangle off its class or the 3D box";
        }
      }
      q.z_lo = -inf;
      q.z_hi = inf;
      std::vector<std::int64_t> mine, theirs;
      for (const std::int64_t tri : SplitMetalInBox(D.index, D.device, q).outer_triangle)
      {
        if (D.metal.metal_kind[tri])
        {
          mine.push_back(tri);
        }
      }
      for (const std::int64_t tri : p3b.triangle)
      {
        if (D.device.outer_class[tri] != kOuterNone)
        {
          theirs.push_back(tri);
        }
      }
      if (mine != theirs)
      {
        return "the outer triangles P3b's query keeps differ from P3b's";
      }
      compared += static_cast<std::int64_t>(mine.size());
    }
  }
  return "";
}

// Q18 AT AN OUTER FACE'S OWN z (the review's M5): every outer triangle is in the answer of
// a query on its plan box whose z range is the one value of its lowest or its highest z
// (the z test is inclusive at both ends, as P3b's index is). Returns the first failure.
std::string OuterFaceQueries(const ThroughDevice &t, std::int64_t &found)
{
  const DeviceStageResult &D = t.device;
  const auto &cl = t.stage.classification;
  std::vector<std::int32_t> layers = {-1};
  for (std::size_t l = 0; l < t.provider.layers.extent.size(); l++)
  {
    layers.push_back(static_cast<std::int32_t>(l));
  }
  for (std::size_t tri = 0; tri < D.device.outer_class.size(); tri++)
  {
    if (D.device.outer_class[tri] == kOuterNone)
    {
      continue;
    }
    const double inf = std::numeric_limits<double>::infinity();
    std::array<double, 3> lo{inf, inf, inf}, hi{-inf, -inf, -inf};
    for (const std::int64_t v : cl.triangle[tri])
    {
      for (int i = 0; i < 3; i++)
      {
        lo[i] = std::min(lo[i], cl.node[v][i]);
        hi[i] = std::max(hi[i], cl.node[v][i]);
      }
    }
    for (const double z : {lo[2], hi[2]})
    {
      const split::MetalInBoxQuery q{lo[0], hi[0], lo[1], hi[1], layers, z, z};
      const auto o = SplitMetalInBox(D.index, D.device, q).outer_triangle;
      if (!std::binary_search(o.begin(), o.end(), static_cast<std::int64_t>(tri)))
      {
        return "an outer triangle missed by a query at its own z";
      }
      found++;
    }
  }
  return "";
}

}  // namespace

TEST_CASE("IdentificationV2 split stage: the shared metal fixture through P1 to P5",
          "[identificationv2][Serial]")
{
  // Commit 6 (note 2.1, 7.1, 7.4, 7.5; P5-R32, R33): every fixture case P3b's stage runs,
  // from P1's edge stage through P2, P3 and P3b, then P5's stage on their results: THE SEAM
  // on the stage's list (U15's form), the flagged claims' bits on their owners and the
  // counts by cause (M8: the station check's finding flags claims), the stage's box query
  // against P3b's, the counts against the lists, the dump's names and its manifest.
  const double R = 0.5;
  std::int64_t cases = 0, owners = 0, compared = 0, flagged = 0, raw = 0, off_tier = 0;
  std::int64_t loops = 0, members = 0, outer = 0;
  for (const char *name : {"M1",       "M2",   "M3",   "M4",  "M5a",  "M5b", "M6a",  "M6b",
                           "M7a",      "M7b",  "M8",   "M9",  "M10",  "M11", "M12",  "M12s",
                           "M12s-box", "M12t", "M12f", "M13", "M13p", "M14", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    INFO("case " << name);
    const IoData iodata = FixtureIoData(name);
    mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    auto t = std::make_unique<ThroughDevice>();
    RunThroughDevice(iodata, mesh, R, false, *t);
    const SplitStageInput in =
        SplitStageInputOf(t->stage.classification, t->chains, t->statement, t->provider,
                          t->device, t->stage.R, t->stage.X, 1.0);
    SplitStageResult r;
    RunSplitStage(in, r);
    cases++;
    const split::OwnerList &o = r.owners.list;
    owners += static_cast<std::int64_t>(o.tier.size());
    CHECK(StageSeam(o, *t) == "");
    // P5's kept arclength is P3b's, bit for bit (one formula).
    for (std::size_t c = 0; c < in.chains.size(); c++)
    {
      CHECK((in.chains[c].x.empty() ||
             split::KeptArclength(in.chains[c]) == t->device.kept[c].s));
    }
    CHECK(FlagRowsOff(r, t->device.claims) == 0);
    // ONE LOOP LENGTH (P5-R34; the review's M10): a loop's reading length is the device
    // stage's T (its ReadingLength: KeptPolylineLength of the chain) over the scale P3b
    // divides its readings by, bit for bit; P2's members are read at the same scale.
    const double scale = t->statement.scale;
    for (std::size_t c = 0; c < in.chains.size(); c++)
    {
      const StatementChainResult &res = t->statement.chains[c];
      if (in.chains[c].loop && !res.kept_s.empty())
      {
        CHECK(in.chains[c].q.back() == KeptPolylineLength(t->stage.classification,
                                                          t->chains.chains[c], res.frame,
                                                          res.kept_s, scale) /
                                           scale);
        loops++;
      }
      REQUIRE(in.members[c].a.size() == res.reading.clusters.size());
      for (std::size_t j = 0; j < res.reading.clusters.size(); j++)
      {
        const Member &m = res.reading.clusters[j];
        CHECK(in.members[c].a[j] == m.a / scale);
        CHECK(in.members[c].b[j] == m.b / scale);
        CHECK(in.members[c].turn[j] == (m.cls == MemberClass::kTurn ? 1 : 0));
        members++;
      }
    }
    CHECK(OuterFaceQueries(*t, outer) == "");
    const SplitStageCounts &n = r.counts;
    CHECK(n.t1 == static_cast<std::int64_t>(t->device.homes.span_off.size()) - 1);
    CHECK(n.t1 + n.t2 + n.t3 + n.t4 + n.t5 == static_cast<std::int64_t>(o.tier.size()));
    CHECK(r.problems.size() == static_cast<std::size_t>(n.t3) + in.corners.size());
    CHECK(n.collateral >= -1e-12 * std::max(1.0, n.flagged_length));
    // The raw owners' length, read here from the list: the flagged claims' length plus the
    // collateral (P5-R33's two lengths).
    double raw_length = 0.0;
    for (std::size_t i = 0; i < o.tier.size(); i++)
    {
      for (auto j = o.span_off[i];
           (o.flags[i] & split::kOwnerStationCheck) && j < o.span_off[i + 1]; j++)
      {
        const double L = t->device.kept[o.span_chain[j]].s.back();
        raw_length += o.span_xi1[j] > o.span_xi0[j] ? o.span_xi1[j] - o.span_xi0[j]
                                                    : L - o.span_xi0[j] + o.span_xi1[j];
      }
    }
    CHECK(std::abs(n.collateral + n.flagged_length - raw_length) <=
          1e-12 * std::max(1.0, raw_length));
    CHECK((n.flagged == 0) == (n.raw_owners == 0));
    CHECK(n.open_face <= n.flagged);
    CHECK(n.flagged == (std::string(name) == "M8" ? n.flagged : 0));
    flagged += n.flagged;
    raw += n.raw_owners;
    for (const split::CutProblem &p : r.problems)
    {
      CHECK(p.to_um == 1.0);
    }
    CHECK(QueryAgrees(*t, R, compared) == "");
    const auto files = SplitDumpFiles(r, R, 1.0, 1.0);
    // Written times k = 3.8: a length times k, the -1 of a row off its tier kept.
    {
      const auto a = npy::ParseNpy(SplitDumpFiles(r, R, 3.8, 1.0).at("OwnerList.e_in.npy"));
      std::vector<double> v(a.data.size() / sizeof(double));
      std::memcpy(v.data(), a.data.data(), a.data.size());
      REQUIRE(v.size() == o.e_in.size());
      for (std::size_t i = 0; i < v.size(); i++)
      {
        CHECK(v[i] == (o.e_in[i] == -1.0 ? -1.0 : o.e_in[i] * 3.8));
        off_tier += o.e_in[i] == -1.0 ? 1 : 0;
      }
    }
    CHECK(files.size() == kSplitDumpFileNames.size());
    for (const auto f : kSplitDumpFileNames)
    {
      CHECK(files.count(std::string(f)) == 1);
    }
    const json m = json::parse(files.at("split.json"));
    CHECK(m["counts"]["T3"].get<std::int64_t>() == n.t3);
    CHECK(m["counts"]["raw_owners"].get<std::int64_t>() == n.raw_owners);
    CHECK(m["constants"]["L_cap_win_R"].get<double>() == split::kWindowCapR);
    CHECK(npy::ParseNpy(files.at("OwnerList.tier.npy")).shape ==
          std::vector<std::size_t>{o.tier.size()});
  }
  std::printf(
      "P5 stage on the metal fixture: %lld cases, %lld owners, %lld outer triangles "
      "compared with P3b's query, %lld STATION-CHECK claims, %lld owners made raw; %lld "
      "loops' length pinned, %lld members read, %lld outer-face queries at their z\n",
      (long long)cases, (long long)owners, (long long)compared, (long long)flagged,
      (long long)raw, (long long)loops, (long long)members, (long long)outer);
  CHECK(cases == 17);  // the 17 cases P3b's stage runs (M15a stops it; refusals skipped)
  CHECK(flagged > 0);
  CHECK(raw > 0);
  CHECK(off_tier > 0);
  CHECK(loops > 0);
  CHECK(outer > 0);
}

TEST_CASE("IdentificationV2 split stage: hand arm records and one TURN member on the metal "
          "fixture's results (M9, M1)",
          "[identificationv2][Serial]")
{
  // The fixture's chains make no corner member and no T2 (the review's MINOR-1). On each
  // loop of each case, P3's map is replaced by a hand map of one member (id 7) with its arm
  // record, and the loop's last claim is flagged TRUNC_COND with P2's members replaced by
  // ONE TURN member over the other claims (their one stretch), the items left out of the
  // domain test: the corner CutProblem carries P3's ArmRecord over the scale bit for bit;
  // where that stretch is alone in its region, it is T2. The hand reading holds no loop
  // window either: under round 19i M1's loops are rings read whole (S-ALL, R19I-R8), which
  // one TURN member replaces.
  const double R = 0.5;
  std::int64_t tried = 0, corners = 0, t2 = 0;
  for (const char *name : {"M1", "M2", "M3", "M4", "M5a", "M5b", "M6a", "M6b", "M7a", "M7b",
                           "M9", "M10", "M11", "M12", "M13", "M14", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    INFO("case " << name);
    const IoData iodata = FixtureIoData(name);
    mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    auto t = std::make_unique<ThroughDevice>();
    RunThroughDevice(iodata, mesh, R, false, *t);
    const double scale = t->statement.scale;
    ClaimSet &cl = t->device.claims;
    for (std::size_t c = 0; c < t->chains.chains.size(); c++)
    {
      const auto ch = static_cast<std::int32_t>(c);
      const auto c0 = static_cast<std::size_t>(
          std::lower_bound(cl.chain.begin(), cl.chain.end(), ch) - cl.chain.begin());
      const auto c1 = static_cast<std::size_t>(
          std::upper_bound(cl.chain.begin(), cl.chain.end(), ch) - cl.chain.begin());
      if (!t->chains.chains[c].loop || c1 < c0 + 2 || cl.section[c1 - 1])
      {
        continue;
      }
      INFO("loop " << c);
      StatementChainResult &res = t->statement.chains[c];
      const double T = KeptPolylineLength(t->stage.classification, t->chains.chains[c],
                                          res.frame, res.kept_s, scale);
      ProviderMap hand;
      hand.members = {7};
      ArmRecord arm;
      arm.ga = 0.25 * T;
      arm.gb = 0.375 * T;
      arm.mL = 0.0625 * T;
      arm.mR = 0.09375 * T;
      arm.cls = "hand";
      hand.arms = {arm};
      const ProviderMap *own_map = t->provider.maps.map[c];
      const auto own_clusters = res.reading.clusters;
      const auto own_window = res.reading.loop_window;
      const auto own_flags = cl.flags[c1 - 1];
      const ItemSet own_items = t->device.build.items;
      t->provider.maps.map[c] = &hand;
      cl.flags[c1 - 1] |= kClaimTruncCond;
      Member turn;
      turn.a = cl.t0_r[c0] * scale;
      turn.b = cl.t1_r[c1 - 2] * scale;
      turn.cls = MemberClass::kTurn;
      res.reading.clusters = {turn};
      res.reading.loop_window.clear();
      t->device.build.items = ItemSet{};
      const SplitStageInput in =
          SplitStageInputOf(t->stage.classification, t->chains, t->statement, t->provider,
                            t->device, t->stage.R, t->stage.X, 1.0);
      SplitStageResult r;
      RunSplitStage(in, r);
      t->provider.maps.map[c] = own_map;
      res.reading.clusters = own_clusters;
      res.reading.loop_window = own_window;
      cl.flags[c1 - 1] = own_flags;
      t->device.build.items = own_items;
      tried++;
      for (const split::CutProblem &pb : r.problems)
      {
        if (pb.family == split::kFamilyCorner && pb.member == 7)
        {
          CHECK(pb.ga == arm.ga / scale);
          CHECK(pb.gb == arm.gb / scale);
          CHECK(pb.arm_l == arm.mL / scale);
          CHECK(pb.arm_r == arm.mR / scale);
          CHECK(pb.cls == "hand");
          corners++;
        }
      }
      const split::OwnerList &o = r.owners.list;
      for (std::size_t w = 0; w < o.tier.size(); w++)
      {
        t2 += o.tier[w] == split::kTierCornerMember && o.span_chain[o.span_off[w]] == ch &&
              o.prov[o.prov_off[w]] == 0;
      }
    }
  }
  std::printf("P5 stage, hand records: %lld loops, %lld corner cuts, %lld T2 owners\n",
              (long long)tried, (long long)corners, (long long)t2);
  CHECK(tried > 0);
  CHECK(corners == tried);
  CHECK(t2 > 0);
}

TEST_CASE("IdentificationV2 split stage: TWO-PIECES reads a loop's last kept segment "
          "through piece 0 (W36)",
          "[identificationv2][Serial]")
{
  // A loop of four raw pieces kept at nodes 1 and 3: kept segment 0 holds pieces 1 and 2,
  // the last pieces 3 and 0 (the wrap); an open chain kept at 0, 2 and 3.
  ChainSet chains;
  EdgeChain loop;
  loop.loop = true;
  loop.node = {0, 1, 2, 3};
  loop.piece = {0, 1, 2, 3};
  loop.kept = {1, 3};
  chains.chains = {loop};
  DeviceConductors d;
  d.conductor_of_subedge = {1, 0, 0, 0};  // piece 0 alone on conductor 1: the wrap
  CHECK(TwoPiecesSegments(chains, d) == 1);
  d.conductor_of_subedge = {0, 1, 0, 0};  // kept segment 0
  CHECK(TwoPiecesSegments(chains, d) == 1);
  d.conductor_of_subedge = {0, 0, 0, 0};
  CHECK(TwoPiecesSegments(chains, d) == 0);
  d.conductor_of_subedge = {kConductorNone, 0, 0, 0};  // no conductor is not a second one
  CHECK(TwoPiecesSegments(chains, d) == 0);
  EdgeChain open;
  open.node = {0, 1, 2, 3};
  open.piece = {0, 1, 2};
  open.kept = {0, 2, 3};
  chains.chains = {open};
  d.conductor_of_subedge = {0, 1, 1};
  CHECK(TwoPiecesSegments(chains, d) == 1);
  d.conductor_of_subedge = {1, 1, 0};  // the last segment is piece 2 alone
  CHECK(TwoPiecesSegments(chains, d) == 0);
}

namespace
{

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

}  // namespace

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 split stage at the seam: its files after P3b's",
                 "[identificationv2][Serial][Parallel]")
{
  // Commit 6 (note 2.1, 7.5): RouteIdentification at every rank count on the shared metal
  // fixture (R = 0.5 = 1.9 um; M1 and M8, the unit 3.8 mesh units, k = 3.8): the pass's
  // directory holds P1's, P2's, P3's, P3b's and P5's files; stage.json holds the split's
  // seconds and high-water marks; the owner list's spans in mesh units are the stage's
  // times k; M8's flagged claims make an owner raw, counted in the manifest.
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  const auto seam = [&](const std::string &name, const std::string &out)
  {
    IoData iodata = FixtureIoData(name);
    iodata.units = Units(1.0e-6, 3.8e-6);
    iodata.model.mesh = (FixtureDir(name) / "mesh.msh2").string();
    iodata.problem.output = (temp_dir / out).string();
    mfem::Mesh serial(iodata.model.mesh);
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
    RouteIdentification(request, iodata, mesh, 0.5);
  };
  seam("M1", "m1");
  seam("M8", "m8");
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  for (const char *out : {"m1", "m8"})
  {
    INFO("pass " << out);
    const fs::path pass = OnePass(temp_dir / out);
    const auto names = NamesIn(pass);
    for (const auto list : {std::span<const std::string_view>(kStatementDumpFileNames),
                            std::span<const std::string_view>(kProviderDumpFileNames),
                            std::span<const std::string_view>(kDeviceDumpFileNames),
                            std::span<const std::string_view>(kSplitDumpFileNames)})
    {
      for (const auto name : list)
      {
        CHECK(names.count(std::string(name)) == 1);
      }
    }
    const json run = json::parse(BytesOf(pass / "stage.json"));
    CHECK(run["split"]["seconds"].get<double>() >= 0.0);
    CHECK(run["split"]["high_water_after"].get<long>() >=
          run["split"]["high_water_before"].get<long>());
    const json m = json::parse(BytesOf(pass / "split.json"));
    // R in mesh units (one mesh unit = L0 = 1 um here) and the um of one mesh unit.
    CHECK(m["R"].get<double>() == 0.5 * Units(1.0e-6, 3.8e-6).GetMeshLengthRelativeScale());
    CHECK(std::abs(m["um_per_unit"].get<double>() - 1.0) <= 1e-12);
    const std::int64_t raw = m["counts"]["raw_owners"].get<std::int64_t>();
    CHECK((std::string(out) == "m8" ? raw > 0 : raw == 0));
    const auto flags = npy::ParseNpy(BytesOf(pass / "OwnerList.flags.npy"));
    std::int64_t bit3 = 0;
    for (const char f : flags.data)
    {
      bit3 += (static_cast<std::uint8_t>(f) & split::kOwnerStationCheck) ? 1 : 0;
    }
    CHECK(bit3 == raw);
    // The dump's lengths in mesh units: a -1 off its tier stays -1; the last span end of
    // the pass is the last claim end, both written times k from one value (bit for bit).
    const auto doubles = [&](const char *f)
    {
      const auto a = npy::ParseNpy(BytesOf(pass / f));
      std::vector<double> v(a.data.size() / sizeof(double));
      std::memcpy(v.data(), a.data.data(), a.data.size());
      return v;
    };
    const auto tiers = npy::ParseNpy(BytesOf(pass / "OwnerList.tier.npy")).data;
    const auto e_in = doubles("OwnerList.e_in.npy"),
               xi1 = doubles("OwnerList.span_xi1.npy"), t1 = doubles("ClaimSet.t1_k.npy");
    REQUIRE(tiers.size() == e_in.size());
    for (std::size_t i = 0; i < e_in.size(); i++)
    {
      const bool group = tiers[i] == split::kTierWindow || tiers[i] == split::kTierContent;
      CHECK((group ? e_in[i] >= 0.0 : e_in[i] == -1.0));
    }
    CHECK(*std::max_element(xi1.begin(), xi1.end()) ==
          *std::max_element(t1.begin(), t1.end()));
  }
}

TEST_CASE("IdentificationV2 split stage: a stop raised on the root is told on every rank",
          "[identificationv2][Serial][Parallel]")
{
  // P5-R32 (4): a count formed in double and beyond its type (X3's piece count of a planted
  // interval of 1e300 at a cap of 1e-300) thrown inside the stage on the root becomes the
  // named stop of every process through the seam's two calls (StageStopText on the root,
  // StopOnRootText at every rank): never a conversion out of range, never a hang.
  using Catch::Matchers::ContainsSubstring;
  std::string text;
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    text =
        StageStopText("the split stage (package P5)", []()
                      { static_cast<void>(split::CutInterval(0.0, 1e300, 1e-300, 0.0)); });
    CHECK_THAT(text, ContainsSubstring("IDENTIFICATION v2 STOP in the split stage (package "
                                       "P5): ") &&
                         ContainsSubstring("beyond its type"));
  }
  CHECK_THROWS_WITH(
      StopOnRootText(MPI_COMM_WORLD, text),
      ContainsSubstring("IDENTIFICATION v2 STOP in the split stage (package P5)"));
}

TEST_CASE("IdentificationV2 split stage: a chip with Lambda_cap at 6 / 8 / 12 R",
          "[identificationv2][Parallel]")
{
  // Commit 7 (note 13.4; P5-R17): a run's own configuration through the seam's stages as
  // the seam runs them (P1, the folds, P2, P3, P3b) at the run's rank count, then P5's
  // stage on the root: its line, seconds and the root's high water; then the split alone
  // again at Lambda_cap = 6 and 12 R (every other constant as the stage's): per cap the T3
  // windows and T4 pieces, their edge in R, the largest E_in, and the T3 windows whose
  // spans are not those of a window at 8 R (the windows that move). Printed, not judged.
  const char *config = std::getenv("PALACE_IDV2_P5_CHIP_CONFIG");
  if (!config)
  {
    SKIP("Set PALACE_IDV2_P5_CHIP_CONFIG (a run's configuration) to run it");
  }
  // The mesh as the driver loads it (driver.cpp's LoadMesh): read, the reference length and
  // the inputs nondimensionalized (BaseSolver::Preprocess), partitioned, refined as asked.
  IoData iodata(config, false);
  auto smesh = mesh::Load(iodata, MPI_COMM_WORLD);
  if (!(iodata.model.Lc > 0.0))
  {
    iodata.model.Lc = mesh::ComputeReferenceLength(smesh, MPI_COMM_WORLD);
  }
  iodata.NondimensionalizeInputs(smesh);
  std::vector<std::unique_ptr<mfem::ParMesh>> meshes;
  meshes.push_back(mesh::Partition(iodata, std::move(smesh), MPI_COMM_WORLD));
  mesh::RefineMesh(iodata, meshes);
  const auto &mesh = meshes.back();
  const double R = iodata.units.Nondimensionalize<Units::ValueType::LENGTH>(
      kMatchingRadiusWithoutLibraryMeters);
  auto t = std::make_unique<ThroughDevice>();
  RunThroughDevice(iodata, *mesh, R, true, *t);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  const double um = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e6;
  const SplitStageInput in =
      SplitStageInputOf(t->stage.classification, t->chains, t->statement, t->provider,
                        t->device, t->stage.R, t->stage.X, um);
  // Notes before the stage (stderr): the corner members' S, then the split, the owner list
  // and the windows' cuts alone, each with the root's memory.
  double longest = 0.0;
  std::int64_t nonfinite = 0;
  for (const split::CornerMember &c : in.corners)
  {
    const double l = c.gb - c.ga + c.arm_l + c.arm_r;
    nonfinite += std::isfinite(l) ? 0 : 1;
    longest = std::isfinite(l) ? std::max(longest, l) : longest;
  }
  std::fprintf(stderr,
               "P5 chip: %zu corner members, the longest S %.3f R, %lld not finite\n",
               in.corners.size(), longest / in.params.R, (long long)nonfinite);
  {
    const DeviceStageResult &d = t->device;
    const split::MetalInBoxFunction metal = [&d](const split::MetalInBoxQuery &q)
    { return SplitMetalInBox(d.index, d.device, q); };
    const auto at = [&](const char *what)
    {
      std::fprintf(stderr, "P5 chip: %s, the root's memory %.3f GB (peak %.3f GB)\n", what,
                   double(memory_reporting::GetCurrentMemory()) / 1e9,
                   double(memory_reporting::GetPeakMemory()) / 1e9);
    };
    const split::SplitOutcome s =
        split::Split(d.claims, in.chains, in.members, d.build.items,
                     t->stage.classification, in.layer_z, metal, in.params);
    at("the split");
    split::SplitOwners o =
        split::MakeOwnerList(s, d.claims, d.homes, in.chains, in.params.tau_id);
    at("the owner list");
    const split::CutContext cut{
        in.chains, t->stage.classification, d.metal.conductors, d.device, in.layer_z, metal,
        in.params};
    const auto windows = split::CutProblems(o, s, {}, d.claims, cut);
    at("the windows' cuts");
  }
  SplitStageResult r;
  r.high_water_before = memory_reporting::GetPeakMemory();
  RunSplitStage(in, r);
  r.high_water_after = memory_reporting::GetPeakMemory();
  std::printf("%s", SplitStageLine(r, t->stage.R).c_str());
  CHECK(StageSeam(r.owners.list, *t) == "");
  {
    // 13.4: the causes with base 13's form of the conductors (the metal ATTRIBUTE of each
    // sub-edge and metal triangle, P1's field, in place of P3b's connected metal) beside
    // the product's: W1 and JGAP windows by each, so that every difference is located.
    const EdgeClassification &ec = t->stage.classification;
    DeviceConductors label = t->device.metal.conductors;
    for (std::size_t e = 0; e < label.conductor_of_subedge.size(); e++)
    {
      label.conductor_of_subedge[e] = ec.metal_attribute[e];
    }
    for (std::size_t k = 0; k < label.conductor_of_triangle.size(); k++)
    {
      label.conductor_of_triangle[k] =
          t->device.metal.metal_kind[k] ? ec.triangle_attribute[k] : kConductorNone;
    }
    const DeviceStageResult &d = t->device;
    const split::MetalInBoxFunction metal = [&d](const split::MetalInBoxQuery &q)
    { return SplitMetalInBox(d.index, d.device, q); };
    const split::CutContext cut{in.chains,  ec,    label,    d.device,
                                in.layer_z, metal, in.params};
    const std::vector<split::CutProblem> by_label =
        split::CutProblems(r.owners, r.split, {}, d.claims, cut);
    // [metal, attribute] x (W1 by edge, W1 by area, JGAP, OWN-COUNT), windows only
    std::array<std::array<std::int64_t, 4>, 2> n{};
    for (std::size_t k = 0; k < 2; k++)
    {
      for (const split::CutProblem &pb : k == 0 ? r.problems : by_label)
      {
        if (pb.family == split::kFamilyWindow)
        {
          n[k][0] += pb.w1 == split::kW1ByEdge ? 1 : 0;
          n[k][1] += pb.w1 == split::kW1ByArea ? 1 : 0;
          n[k][2] += pb.jgap ? 1 : 0;
          n[k][3] += pb.refused_own_count ? 1 : 0;
        }
      }
    }
    std::printf(
        "P5 windows' causes, conductors BY THE METAL | BY THE ATTRIBUTE: W1 by edge %lld | "
        "%lld, by area %lld | %lld, JGAP %lld | %lld, OWN-COUNT %lld | %lld\n",
        (long long)n[0][0], (long long)n[1][0], (long long)n[0][1], (long long)n[1][1],
        (long long)n[0][2], (long long)n[1][2], (long long)n[0][3], (long long)n[1][3]);
  }
  using Spans = std::vector<std::array<double, 3>>;
  const auto spans_of = [](const split::CappedGroup &g)
  {
    Spans s;
    for (const split::SplitPiece &p : g.spans)
    {
      s.push_back({double(p.chain), p.lo.t, p.hi.t});
    }
    return s;
  };
  std::set<Spans> at8;
  for (const split::CappedGroup &g : r.split.groups)
  {
    at8.insert(spans_of(g));
  }
  for (const double cap : {6.0, 8.0, 12.0})
  {
    split::SplitParams p = in.params;
    p.lambda_cap = cap * p.R;
    const DeviceStageResult &d = t->device;
    const split::MetalInBoxFunction metal = [&d](const split::MetalInBoxQuery &q)
    { return SplitMetalInBox(d.index, d.device, q); };
    const auto started = std::chrono::steady_clock::now();
    const split::SplitOutcome s =
        split::Split(d.claims, in.chains, in.members, d.build.items,
                     t->stage.classification, in.layer_z, metal, p);
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::int64_t n3 = 0, n4 = 0, moved = 0;
    double e3 = 0.0, e4 = 0.0, emax = 0.0, moved_edge = 0.0;
    for (const split::CappedGroup &g : s.groups)
    {
      const bool w = g.tier == split::kTierWindow;
      (w ? n3 : n4)++;
      (w ? e3 : e4) += g.arclength;
      emax = std::max(emax, g.e_in);
      const bool same = at8.count(spans_of(g)) > 0;
      moved += (w && !same) ? 1 : 0;
      moved_edge += (w && !same) ? g.arclength : 0.0;
    }
    std::printf(
        "P5 Lambda_cap %.0f R: T3 %lld (%.3f R of edge), T4 %lld (%.3f R), the "
        "largest E_in %.3f R, T3 not a window at 8 R %lld (%.3f R of edge), %.3f s\n",
        cap, (long long)n3, e3 / p.R, (long long)n4, e4 / p.R, emax / p.R, (long long)moved,
        moved_edge / p.R, seconds);
    CHECK((cap != 8.0 || moved == 0));
  }
}

TEST_CASE(
    "IdentificationV2 split stage: the list's unit as P4 reads it, a window touching a "
    "claim at a loop's start, and the plan side handed to the cut (P5-R38, R40, R41)",
    "[identificationv2][Serial]")
{
  // P5-R40 (MINORS-OWED 131): an open chain's last span end IS the copy of its kept
  // arclength (split::KeptArclength's last value = its last claim's t1_k, bit for bit);
  // P4's input takes that arclength and that period (a loop's: its closing value, the
  // list's), never SplitChain.q (P2's reading arclength), so CHAIN-END-ULP reads 0.
  // MINORS-OWED 128: every loop's reading length one ulp short (P3b's start claim and the
  // claim before it apart by round-off, as on the window twin): a window ending at a loop's
  // start touches the next claim and the stage's held lists stay as they were. P5-R38, R41:
  // a chain whose plan side is metal-right has its problems' rows stored end to start and
  // counted, the owner list unchanged; one with pieces of both sides is UNDECIDED.
  const double R = 0.5;
  std::int64_t open = 0, q_differs = 0, wrapping = 0, touching = 0, flipped = 0,
               both_sides = 0;
  for (const char *name : {"M1",       "M2",   "M3",   "M4",  "M5a",  "M5b", "M6a",  "M6b",
                           "M7a",      "M7b",  "M8",   "M9",  "M10",  "M11", "M12",  "M12s",
                           "M12s-box", "M12t", "M12f", "M13", "M13p", "M14", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    INFO("case " << name);
    const IoData iodata = FixtureIoData(name);
    mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    auto t = std::make_unique<ThroughDevice>();
    RunThroughDevice(iodata, mesh, R, false, *t);
    const SplitStageInput in =
        SplitStageInputOf(t->stage.classification, t->chains, t->statement, t->provider,
                          t->device, t->stage.R, t->stage.X, 1.0);
    SplitStageResult r;
    RunSplitStage(in, r);
    const split::OwnerList &o = r.owners.list;
    const ClaimSet &cl = t->device.claims;
    const owners::OwnerCellsRootInput p4 = owners::OwnerCellsRootInputOf(
        t->stage.classification, in.chains, o, t->stage.R, in.params.tau_id);
    CHECK(p4.chain_end_ulp == 0);
    CHECK(r.counts.metal_side_reversed == 0);
    for (std::size_t c = 0; c < in.chains.size(); c++)
    {
      const split::SplitChain &ch = in.chains[c];
      // the split's plan side (P5-R41) agrees with P2's flag on every decided fixture chain
      CHECK(ch.side != split::PlanSide::kOffPlane);
      CHECK(!split::Undecided(ch.side));
      CHECK((ch.side == split::PlanSide::kMetalLeft) ==
            t->statement.chains[c].reading.metal_left);
      if (ch.x.empty())
      {
        continue;
      }
      const std::vector<double> xi = split::KeptArclength(ch);
      CHECK(p4.chains[c].xi == std::vector<double>(xi.begin(), xi.begin() + ch.x.size()));
      CHECK(p4.chains[c].length == t->device.kept[c].s.back());
      q_differs += (ch.q.back() != xi.back()) ? 1 : 0;
      double end = -1.0, last = -1.0;
      for (std::size_t j = 0; j < o.span_chain.size(); j++)
      {
        const bool on = o.span_chain[j] == static_cast<std::int32_t>(c);
        end = on ? std::max(end, o.span_xi1[j]) : end;
        wrapping += (on && ch.loop && o.span_xi0[j] > o.span_xi1[j]) ? 1 : 0;
      }
      for (std::size_t i = 0; i < cl.chain.size(); i++)
      {
        last = (cl.chain[i] == static_cast<std::int32_t>(c)) ? std::max(last, cl.t1_k[i])
                                                             : last;
      }
      if (!ch.loop)
      {
        open++;
        CHECK(end == xi.back());
        CHECK(last == xi.back());
      }
    }
    SplitStageInput shifted = in;
    for (split::SplitChain &ch : shifted.chains)
    {
      if (ch.loop && !ch.q.empty())
      {
        ch.q.back() = std::nextafter(ch.q.back(), 0.0);
      }
    }
    SplitStageResult rs;
    RunSplitStage(shifted, rs);
    CHECK(rs.owners.list.prov == o.prov);
    CHECK(rs.owners.list.prov_off == o.prov_off);
    const split::OwnerList z =
        split::MakeOwnerList(rs.split, cl, t->device.homes, shifted.chains, 0.0).list;
    touching += (z.prov != o.prov) ? 1 : 0;
    const auto served =
        std::find_if(r.problems.begin(), r.problems.end(),
                     [](const split::CutProblem &p) { return p.owner >= 0; });
    if (served == r.problems.end())
    {
      continue;
    }
    const std::int32_t flip = o.span_chain[o.span_off[served->owner]];
    SplitStageInput right = in;  // one chain's plan side planted metal-right (P5-R41)
    right.chains[flip].side = split::PlanSide::kMetalRight;
    SplitStageResult rf;
    RunSplitStage(right, rf);
    const auto files = SplitDumpFiles(r, t->stage.R, 1.0, 1.0),
               files_f = SplitDumpFiles(rf, t->stage.R, 1.0, 1.0);
    std::int64_t rows = 0;
    for (const split::CutProblem &p : rf.problems)
    {
      rows += p.metal_side_reversed;
    }
    CHECK(rows > 0);
    CHECK(rf.counts.metal_side_reversed == rows);
    CHECK_THAT(SplitStageLine(rf, t->stage.R),
               Catch::Matchers::ContainsSubstring(
                   "pieces reversed by the metal-side flag " + std::to_string(rows) + ";"));
    for (const auto &[file, bytes] : files)
    {
      CHECK((!file.starts_with("OwnerList.") || files_f.at(file) == bytes));
    }
    flipped++;
    // PIECES OF BOTH SIDES (P5-R41 (1), (3)): the chain's last raw piece read with its
    // n_metal turned (not its first kept segment's: n_metal0 and the split stay): the chain
    // UNDECIDED; every owner with a span on it raw by METAL-SIDE-UNDECIDED (own), none of
    // those in a problem; P4 reads them raw (its bit 3 with kRawSide) and keeps them.
    EdgeClassification turned = t->stage.classification;
    Point3 &m = turned.n_metal[t->chains.chains[flip].piece.back()];
    m = {-m[0], -m[1], -m[2]};
    const SplitStageInput both =
        SplitStageInputOf(turned, t->chains, t->statement, t->provider, t->device,
                          t->stage.R, t->stage.X, 1.0);
    REQUIRE(both.chains[flip].side == split::PlanSide::kUndecidedBothSides);
    SplitStageResult rb;
    RunSplitStage(both, rb);
    const split::OwnerList &ob = rb.owners.list;
    const owners::OwnerCellsRootInput p4b = owners::OwnerCellsRootInputOf(
        turned, both.chains, ob, t->stage.R, both.params.tau_id);
    CHECK(p4b.owners.size() == ob.tier.size());
    std::int64_t own = 0, flagged_b = 0;
    for (std::size_t w = 0; w < ob.tier.size(); w++)
    {
      bool holds = false;
      for (auto j = ob.span_off[w]; j < ob.span_off[w + 1]; j++)
      {
        holds = holds || ob.span_chain[j] == flip;
      }
      const bool raw = ob.flags[w] & split::kOwnerMetalSideUndecided;
      CHECK((!holds || raw));
      own += holds ? 1 : 0;
      flagged_b += raw ? 1 : 0;
      CHECK(bool(p4b.raw[w] & owners::kRawSide) == raw);
      CHECK((!raw || (p4b.raw[w] & split::kOwnerStationCheck)));
    }
    for (const split::CutProblem &p : rb.problems)
    {
      CHECK((p.owner < 0 || !(ob.flags[p.owner] & split::kOwnerMetalSideUndecided)));
    }
    CHECK(own > 0);
    CHECK(rb.counts.undecided_chains == 1);
    CHECK(rb.counts.both_sides_chains == 1);
    CHECK(rb.counts.undecided_owners[0] == own);
    CHECK(rb.counts.undecided_owners[0] + rb.counts.undecided_owners[1] == flagged_b);
    CHECK(rb.counts.undecided_length[0] > 0.0);
    CHECK(rb.problems.size() < r.problems.size());
    both_sides++;
  }
  std::printf(
      "P5 the list's unit: %lld open chains, q.back() != the kept length on %lld "
      "chains, %lld loop spans across the start, %lld cases touching, %lld flipped, %lld "
      "of both sides\n",
      (long long)open, (long long)q_differs, (long long)wrapping, (long long)touching,
      (long long)flipped, (long long)both_sides);
  CHECK(open == 4);
  CHECK(wrapping > 0);
  CHECK(touching > 0);
  CHECK(flipped > 0);
  CHECK(both_sides == flipped);
}

namespace
{

// THE REVIEW'S SYNTHETIC FIXTURES (lane idv2-p5c's review battery, make_fixtures.py, here
// in C++; ruling P5-R41 (4)): a block of n unit cubes, each cut into its six Kuhn
// tetrahedra (attribute 1 below n_z / 2, else 2); boundary triangles: every face whose
// three nodes pass `metal` (attribute 10, PEC), else the block's outer faces (100); mirror:
// x -> n_x - x once the faces are chosen. The script's msh2 text, read by MFEM as its files
// are.
using Node3 = std::array<int, 3>;
std::string KuhnBlockMsh(const Node3 &n,
                         const std::function<bool(const std::array<Node3, 3> &)> &metal,
                         bool mirror)
{
  std::vector<Node3> v;
  for (int x = 0; x <= n[0]; x++)
  {
    for (int y = 0; y <= n[1]; y++)
    {
      for (int z = 0; z <= n[2]; z++)
      {
        v.push_back({x, y, z});
      }
    }
  }
  const auto id = [&n](const Node3 &p)
  { return (p[0] * (n[1] + 1) + p[1]) * (n[2] + 1) + p[2]; };
  std::vector<std::pair<std::array<int, 4>, int>> tets;
  std::map<std::array<int, 3>, int> count;  // faces by their sorted node ids, in order
  for (int cx = 0; cx < n[0]; cx++)
  {
    for (int cy = 0; cy < n[1]; cy++)
    {
      for (int cz = 0; cz < n[2]; cz++)
      {
        std::array<int, 3> axes = {0, 1, 2};
        do
        {
          Node3 q = {cx, cy, cz};
          std::array<int, 4> t = {id(q), 0, 0, 0};
          for (int k = 0; k < 3; k++)
          {
            q[axes[k]]++;
            t[k + 1] = id(q);
          }
          tets.push_back({t, cz < n[2] / 2 ? 1 : 2});
          std::array<int, 4> s = t;
          std::sort(s.begin(), s.end());
          for (int skip = 0; skip < 4; skip++)
          {
            std::array<int, 3> f;
            for (int k = 0, j = 0; k < 4; k++)
            {
              if (k != skip)
              {
                f[j++] = s[k];
              }
            }
            count[f]++;
          }
        } while (std::next_permutation(axes.begin(), axes.end()));
      }
    }
  }
  std::vector<std::pair<std::array<int, 3>, int>> tris;
  for (const auto &[f, c] : count)
  {
    if (metal({v[f[0]], v[f[1]], v[f[2]]}) || c == 1)
    {
      tris.push_back({f, metal({v[f[0]], v[f[1]], v[f[2]]}) ? 10 : 100});
    }
  }
  for (Node3 &p : v)
  {
    p[0] = mirror ? n[0] - p[0] : p[0];
  }
  std::ostringstream o;
  o << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << v.size() << "\n";
  for (std::size_t i = 0; i < v.size(); i++)
  {
    o << i + 1 << " " << v[i][0] << " " << v[i][1] << " " << v[i][2] << "\n";
  }
  o << "$EndNodes\n$Elements\n" << tris.size() + tets.size() << "\n";
  std::size_t e = 0;
  for (const auto &[f, a] : tris)
  {
    o << ++e << " 2 2 " << a << " " << a << " " << f[0] + 1 << " " << f[1] + 1 << " "
      << f[2] + 1 << "\n";
  }
  for (auto [t, a] : tets)
  {
    const auto d = [&](int m, int k) { return v[t[m]][k] - v[t[0]][k]; };
    const int det = d(1, 0) * (d(2, 1) * d(3, 2) - d(2, 2) * d(3, 1)) -
                    d(1, 1) * (d(2, 0) * d(3, 2) - d(2, 2) * d(3, 0)) +
                    d(1, 2) * (d(2, 0) * d(3, 1) - d(2, 1) * d(3, 0));
    t = det < 0 ? std::array<int, 4>{t[0], t[1], t[3], t[2]} : t;
    o << ++e << " 4 2 " << a << " " << a << " " << t[0] + 1 << " " << t[1] + 1 << " "
      << t[2] + 1 << " " << t[3] + 1 << "\n";
  }
  o << "$EndElements\n";
  return o.str();
}

}  // namespace

namespace
{

// One synthetic block through P1 to P5 as a chip runs them (the folds; R = 0.5 mesh units,
// as the review's case ran them).
struct SyntheticRun
{
  std::unique_ptr<ThroughDevice> t = std::make_unique<ThroughDevice>();
  SplitStageInput in;
  SplitStageResult r;
};
std::unique_ptr<SyntheticRun> RunSynthetic(const std::string &msh)
{
  IoData iodata(Units(1.0, 1.0));
  iodata.model.L0 = 1e-6;
  for (const auto &[attribute, eps] : {std::pair{1, 11.45}, std::pair{2, 1.0}})
  {
    auto &m = iodata.domains.materials.emplace_back();
    m.attributes = {attribute};
    m.epsilon_r.s.fill(eps);
  }
  iodata.boundaries = config::BoundaryData(json::parse(R"({"PEC": {"Attributes": [10]}})"));
  std::istringstream text(msh);
  mfem::Mesh serial(text);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  auto run = std::make_unique<SyntheticRun>();
  RunThroughDevice(iodata, mesh, 0.5, true, *run->t);
  const ThroughDevice &t = *run->t;
  run->in = SplitStageInputOf(t.stage.classification, t.chains, t.statement, t.provider,
                              t.device, t.stage.R, t.stage.X, 1.0);
  RunSplitStage(run->in, run->r);
  return run;
}

// True when owner row w of o holds a span on a chain c with on(c).
bool HoldsChain(const split::OwnerList &o, std::size_t w,
                const std::function<bool(std::int32_t)> &on)
{
  for (auto j = o.span_off[w]; j < o.span_off[w + 1]; j++)
  {
    if (on(o.span_chain[j]))
    {
      return true;
    }
  }
  return false;
}

// The dump files but split.json (its seconds and memory).
std::map<std::string, std::string> ProblemAndListFiles(const SplitStageResult &r, double R)
{
  auto f = SplitDumpFiles(r, R, 1.0, 1.0);
  f.erase("split.json");
  return f;
}

// The review's metal rules on a block's node triples (make_fixtures.py metal_rule).
bool AllOf(const std::array<Node3, 3> &P, const std::function<bool(const Node3 &)> &f)
{
  return f(P[0]) && f(P[1]) && f(P[2]);
}
bool In(const Node3 &p, const Node3 &lo, const Node3 &hi)
{
  return lo[0] <= p[0] && p[0] <= hi[0] && lo[1] <= p[1] && p[1] <= hi[1] &&
         lo[2] <= p[2] && p[2] <= hi[2];
}

// One line of a synthetic run's plan-side counts.
void TellSides(const char *name, const SyntheticRun &run)
{
  const SplitStageCounts &n = run.r.counts;
  std::printf("P5 plan side, %s: %zu chains (OFF-PLANE %lld, UNDECIDED %lld, both sides "
              "%lld); %zu owners, raw OFF-PLANE %lld | %lld, METAL-SIDE-UNDECIDED %lld | "
              "%lld (own | by the cut); %zu problems\n",
              name, run.in.chains.size(), (long long)n.off_plane_chains,
              (long long)n.undecided_chains, (long long)n.both_sides_chains,
              run.r.owners.list.tier.size(), (long long)n.off_plane_owners[0],
              (long long)n.off_plane_owners[1], (long long)n.undecided_owners[0],
              (long long)n.undecided_owners[1], run.r.problems.size());
}

}  // namespace

TEST_CASE("IdentificationV2 split stage: the review's films, horizontal, tilted both ways "
          "and vertical, by their plan side (P5-R41)",
          "[identificationv2][Serial]")
{
  // The review's fixtures FH, FTm, FTp, FV on a 10 x 10 x 6 block: FH a film z = 3 (the
  // control, metal-left, its files as the cut by P2's flag gives them); FTm a film on x = z
  // (P2 reads it metal-left in its own frame, metal-right in plan), FTp its mirror:
  // OFF-PLANE, their T2 / T3 owners raw, nothing handed on; FV three vertical walls: their
  // edges in z = const UNDECIDED (no deciding piece), their vertical-plane chains
  // OFF-PLANE.
  using split::PlanSide;
  const Node3 block = {10, 10, 6};
  const auto film_h = [](const std::array<Node3, 3> &P)
  {
    return AllOf(P,
                 [](const Node3 &p) { return p[2] == 3 && In(p, {1, 1, 3}, {7, 7, 3}); });
  };
  const auto film_t = [](const std::array<Node3, 3> &P)
  {
    return AllOf(P, [](const Node3 &p)
                 { return p[0] == p[2] && In(p, {1, 1, 1}, {5, 7, 5}); });
  };
  const auto walls = [](const std::array<Node3, 3> &P)
  {
    return AllOf(P,
                 [](const Node3 &p) { return p[1] == 2 && In(p, {2, 2, 3}, {7, 2, 4}); }) ||
           AllOf(P,
                 [](const Node3 &p) { return p[0] == 2 && In(p, {2, 2, 3}, {2, 6, 4}); }) ||
           AllOf(P,
                 [](const Node3 &p) { return p[0] == 7 && In(p, {7, 2, 3}, {7, 6, 4}); });
  };
  {
    INFO("FH");
    const auto run = RunSynthetic(KuhnBlockMsh(block, film_h, false));
    TellSides("FH", *run);
    const SplitStageResult &r = run->r;
    REQUIRE(!run->in.chains.empty());
    for (const split::SplitChain &c : run->in.chains)
    {
      CHECK(c.side == PlanSide::kMetalLeft);
    }
    CHECK(r.counts.off_plane_chains + r.counts.undecided_chains == 0);
    CHECK(r.counts.off_plane_owners[0] + r.counts.undecided_owners[0] == 0);
    CHECK(!r.problems.empty());
    SplitStageInput by_flag = run->in;  // the cut's rule before P5-R41
    for (std::size_t c = 0; c < by_flag.chains.size(); c++)
    {
      by_flag.chains[c].side = run->t->statement.chains[c].reading.metal_left
                                   ? PlanSide::kMetalLeft
                                   : PlanSide::kMetalRight;
    }
    SplitStageResult rf;
    RunSplitStage(by_flag, rf);
    CHECK(ProblemAndListFiles(rf, run->t->stage.R) ==
          ProblemAndListFiles(r, run->t->stage.R));
  }
  for (const bool mirror : {false, true})
  {
    INFO((mirror ? "FTp" : "FTm"));
    const auto run = RunSynthetic(KuhnBlockMsh(block, film_t, mirror));
    TellSides(mirror ? "FTp" : "FTm", *run);
    const split::OwnerList &o = run->r.owners.list;
    REQUIRE(!run->in.chains.empty());
    for (std::size_t c = 0; c < run->in.chains.size(); c++)
    {
      CHECK(run->in.chains[c].side == PlanSide::kOffPlane);
      CHECK(run->t->statement.chains[c].reading.metal_left == !mirror);
    }
    std::int64_t cut_owners = 0;
    for (std::size_t w = 0; w < o.tier.size(); w++)
    {
      const bool cut_family =
          o.tier[w] == split::kTierCornerMember || o.tier[w] == split::kTierWindow;
      CHECK(bool(o.flags[w] & split::kOwnerOffPlane) == cut_family);
      CHECK(!(o.flags[w] & split::kOwnerMetalSideUndecided));
      cut_owners += cut_family ? 1 : 0;
    }
    CHECK(cut_owners > 0);
    CHECK(run->r.problems.empty());
    CHECK(run->r.counts.off_plane_owners == std::array<std::int64_t, 2>{cut_owners, 0});
    CHECK(run->r.counts.off_plane_length[0] > 0.0);
  }
  {
    INFO("FV");
    const auto run = RunSynthetic(KuhnBlockMsh(block, walls, false));
    TellSides("FV", *run);
    const auto &chains = run->in.chains;
    const split::OwnerList &o = run->r.owners.list;
    std::int64_t undecided = 0, off_plane = 0, t1_raw = 0;
    for (std::size_t c = 0; c < chains.size(); c++)
    {
      const bool z_plane = run->t->statement.chains[c].frame.z_plane;
      CHECK(chains[c].side ==
            (z_plane ? PlanSide::kUndecidedNoDecider : PlanSide::kOffPlane));
      undecided += z_plane ? 1 : 0;
      off_plane += z_plane ? 0 : 1;
    }
    CHECK(undecided > 0);
    CHECK(off_plane > 0);
    for (std::size_t w = 0; w < o.tier.size(); w++)
    {
      const bool cut_family =
          o.tier[w] == split::kTierCornerMember || o.tier[w] == split::kTierWindow;
      const bool on_undecided = HoldsChain(o, w, [&](std::int32_t c)
                                           { return split::Undecided(chains[c].side); });
      const bool on_off_plane = HoldsChain(
          o, w, [&](std::int32_t c) { return chains[c].side == PlanSide::kOffPlane; });
      CHECK(bool(o.flags[w] & split::kOwnerMetalSideUndecided) == on_undecided);
      CHECK(bool(o.flags[w] & split::kOwnerOffPlane) == (cut_family && on_off_plane));
      t1_raw += (o.tier[w] == split::kTierSectionHome && on_undecided) ? 1 : 0;
    }
    CHECK(t1_raw > 0);
    CHECK(run->r.problems.empty());
    CHECK(run->r.counts.undecided_chains == undecided);
    CHECK(run->r.counts.both_sides_chains == 0);
    CHECK(run->r.counts.undecided_owners[1] + run->r.counts.off_plane_owners[1] == 0);
    CHECK_THAT(SplitStageLine(run->r, run->t->stage.R),
               Catch::Matchers::ContainsSubstring("of an undecided metal side " +
                                                  std::to_string(undecided) + " (0 with"));
  }
}

TEST_CASE("IdentificationV2 split stage: a vertical film standing inside a film's corner "
          "cut leaves that owner raw OFF-PLANE and its neighbours as they were (P5-R42)",
          "[identificationv2][Serial]")
{
  // A film z = 5 (x, y in [3, 9]) on a 12 x 12 x 10 block, alone (A) and with a vertical
  // film on the plane x = y over (1, 1)-(2, 2) at z 8..9 (B): 1.41 mesh units (2.8 R) from
  // the film's corner (3, 3) in plan, 3 above it (no facing layer). In B every owner of the
  // film's chain whose cut in A holds S within r_g of the vertical film in plan is raw by
  // OFF-PLANE by its cut and has no problem; every other owner's problem is A's.
  using split::PlanSide;
  const Node3 block = {12, 12, 10};
  const auto film = [](const std::array<Node3, 3> &P)
  {
    return AllOf(P,
                 [](const Node3 &p) { return p[2] == 5 && In(p, {3, 3, 5}, {9, 9, 5}); });
  };
  const auto with_wall = [&film](const std::array<Node3, 3> &P)
  {
    return film(P) || AllOf(P, [](const Node3 &p)
                            { return p[0] == p[1] && In(p, {1, 1, 8}, {2, 2, 9}); });
  };
  const auto a = RunSynthetic(KuhnBlockMsh(block, film, false));
  const auto b = RunSynthetic(KuhnBlockMsh(block, with_wall, false));
  TellSides("corner A (the film alone)", *a);
  TellSides("corner B (with the vertical film)", *b);
  const auto film_chain = [](const SyntheticRun &run)
  {
    std::int32_t f = -1;
    for (std::size_t c = 0; c < run.in.chains.size(); c++)
    {
      f = (run.in.chains[c].side == PlanSide::kMetalLeft) ? std::int32_t(c) : f;
    }
    return f;
  };
  const std::int32_t fa = film_chain(*a), fb = film_chain(*b);
  REQUIRE(fa >= 0);
  REQUIRE(fb >= 0);
  CHECK(b->r.counts.off_plane_chains > 0);
  const double r_g = (split::kModelCutR + split::kKeyMarginR) * b->in.params.R;
  const auto near_wall = [r_g](const split::CutProblem &p)
  {
    double d = std::numeric_limits<double>::infinity();
    for (const auto &P : p.S)
    {
      for (std::size_t i = 0; i + 1 < P.size(); i++)
      {
        d = std::min(d, split::SegmentSegmentDistance({1, 1, 0}, {2, 2, 0},
                                                      {P[i][0], P[i][1], 0},
                                                      {P[i + 1][0], P[i + 1][1], 0}));
      }
    }
    return d <= r_g;
  };
  // the film's owners by their first span, with their problem (nullptr: none)
  const auto owners_of = [](const SyntheticRun &run, std::int32_t f)
  {
    const split::OwnerList &o = run.r.owners.list;
    std::map<std::pair<double, double>, std::pair<std::size_t, const split::CutProblem *>>
        m;
    for (std::size_t w = 0; w < o.tier.size(); w++)
    {
      if (o.span_chain[o.span_off[w]] == f)
      {
        const auto pb = std::find_if(run.r.problems.begin(), run.r.problems.end(),
                                     [w](const split::CutProblem &p)
                                     { return p.owner == std::int64_t(w); });
        m[{o.span_xi0[o.span_off[w]], o.span_xi1[o.span_off[w]]}] = {
            w, pb == run.r.problems.end() ? nullptr : &*pb};
      }
    }
    return m;
  };
  const auto oa = owners_of(*a, fa), ob = owners_of(*b, fb);
  REQUIRE(oa.size() == ob.size());
  std::int64_t raw = 0, unaffected = 0;
  for (const auto &[key, wa] : oa)
  {
    const auto &[w, pb] = ob.at(key);
    const std::uint8_t flags = b->r.owners.list.flags[w];
    CHECK(!(flags & split::kOwnerMetalSideUndecided));
    if (wa.second == nullptr)
    {
      continue;  // no cut in A (T1, T4, T5)
    }
    CHECK(bool(flags & split::kOwnerOffPlane) == near_wall(*wa.second));
    CHECK((pb == nullptr) == near_wall(*wa.second));
    if (pb != nullptr)
    {
      CHECK(pb->S == wa.second->S);
      CHECK(pb->A == wa.second->A);
      CHECK(pb->B == wa.second->B);
      CHECK(pb->lab == wa.second->lab);
      CHECK(pb->own.size() == wa.second->own.size());  // ids: B's partition has one more
    }
    raw += (pb == nullptr) ? 1 : 0;
    unaffected += (pb != nullptr) ? 1 : 0;
  }
  std::printf("P5 plan side, corner cut: %lld owners raw OFF-PLANE by their cut, %lld "
              "problems as without the vertical film\n",
              (long long)raw, (long long)unaffected);
  CHECK(raw > 0);
  CHECK(unaffected > 0);
  CHECK(b->r.counts.off_plane_owners[1] == raw);
  CHECK(b->r.counts.off_plane_length[1] > 0.0);
}
