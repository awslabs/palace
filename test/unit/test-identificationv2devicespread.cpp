// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the device stage's claim sweep read over the ranks of the root's
// spread (identificationv2devicestage.hpp): K2's own rows' cuts (SpreadOwnChainCuts) the
// same bits as OwnChainCuts; the kernel refuses an item short or long, and the spread's
// call then fails as SpreadFailure; a chip's count of own rows under the law in bytes
// ([Long]). Hand-made inputs, and the shared metal fixture M4 through the stage for a call
// that does not complete. Run at 1, 2, 4 and 8 ranks: every rank opens the spread; the root
// alone calls.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpi.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2devicekernels.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2guard.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statement.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

template <class T>
bool SameBits(const std::vector<T> &a, const std::vector<T> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

// K2's inputs by hand: chains of n kept nodes each, even ones open hairpins (two legs
// `gap` apart, so that each sees the other within D), odd ones thin loops; a piece a kept
// segment; a part every kept segment of every chain (its chain's item), some parts not own
// (a non-finite u0); rows of random [lo, hi] (past the piece's ends too) on every piece
// against parts of its own chain and of the next one.
struct OwnProblem
{
  std::vector<KeptPolyline> kept;
  std::vector<GammaPiece> pieces;
  ItemBuild build;
  PartIntervals segment;
  double D = 1.0, tau_id = 1e-9;
};

OwnProblem MakeOwnProblem(int chains, int n, int rows_per_piece, double gap, unsigned seed)
{
  OwnProblem P;
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> jitter(-1e-3, 1e-3), unit(0.0, 1.0);
  std::vector<std::vector<std::int64_t>> parts(chains);
  for (int c = 0; c < chains; c++)
  {
    KeptPolyline kp;
    kp.loop = (c % 2) == 1;
    const double y0 = 10.0 * c;
    for (int k = 0; k < n; k++)
    {
      const double f = static_cast<double>(k) / static_cast<double>(n);
      Point3 x = kp.loop ? Point3{8.0 * std::cos(6.283185307179586 * f),
                                  y0 + gap * std::sin(6.283185307179586 * f), 0.0}
                         : (k < n / 2 ? Point3{8.0 * 2.0 * f, y0, 0.0}
                                      : Point3{8.0 * 2.0 * (1.0 - f), y0 + gap, 0.0});
      x[0] += jitter(rng), x[1] += jitter(rng);
      kp.x.push_back(x);
    }
    kp.s = {0.0};
    const int m = kp.loop ? n : n - 1;
    for (int k = 0; k < m; k++)
    {
      const Point3 &a = kp.x[k], &b = kp.x[(k + 1) % n];
      kp.length.push_back(std::sqrt(Dot(Minus(b, a), Minus(b, a))));
      if (k + 1 < n)
      {
        kp.s.push_back(kp.s.back() + kp.length.back());
      }
    }
    for (int k = 0; k < m; k++)
    {
      const Point3 &a = kp.x[k], &b = kp.x[(k + 1) % n];
      const double L = kp.length[k];
      P.pieces.push_back({c,
                          k,
                          kp.s[k],
                          L,
                          a,
                          b,
                          {(b[0] - a[0]) / L, (b[1] - a[1]) / L, (b[2] - a[2]) / L},
                          {0.0, 0.0, 1.0}});
      parts[c].push_back(static_cast<std::int64_t>(P.build.items.seg_a.size()));
      P.build.items.seg_a.push_back(a), P.build.items.seg_b.push_back(b);
      P.build.items.seg_item.push_back(c);
      P.build.seg_u0.push_back((k % 7 == 3) ? std::numeric_limits<double>::quiet_NaN()
                                            : kp.s[k]);
      P.build.seg_u1.push_back(kp.s[k] + L);
    }
    P.build.item_chain.push_back(c);
    P.kept.push_back(std::move(kp));
  }
  for (std::size_t g = 0; g < P.pieces.size(); g++)
  {
    const GammaPiece &pc = P.pieces[g];
    for (int i = 0; i < rows_per_piece; i++)
    {
      const auto &own = parts[(pc.chain + (i % 4 == 3 ? 1 : 0)) % chains];
      const double a = (unit(rng) * 1.4 - 0.2) * pc.L, b = (unit(rng) * 1.4 - 0.2) * pc.L;
      P.segment.piece.push_back(static_cast<std::int64_t>(g));
      P.segment.part.push_back(own[rng() % own.size()]);
      P.segment.lo.push_back(std::min(a, b)), P.segment.hi.push_back(std::max(a, b));
    }
  }
  return P;
}

// The rows in `order` (each row once).
void Reorder(OwnProblem &P, const std::vector<std::size_t> &order)
{
  PartIntervals out;
  for (const std::size_t r : order)
  {
    out.piece.push_back(P.segment.piece[r]), out.part.push_back(P.segment.part[r]);
    out.lo.push_back(P.segment.lo[r]), out.hi.push_back(P.segment.hi[r]);
  }
  P.segment = std::move(out);
}

// The rows reordered so that the rows whose cuts are not empty come last (each chain's last
// own row then has cuts where the chain has any): a row lost at a piece's end shows.
void ChangingRowsLast(OwnProblem &P)
{
  std::vector<std::size_t> quiet, changing;
  for (std::size_t r = 0; r < P.segment.piece.size(); r++)
  {
    const GammaPiece &pc = P.pieces[static_cast<std::size_t>(P.segment.piece[r])];
    const auto part = static_cast<std::size_t>(P.segment.part[r]);
    const bool cuts = IsOwnPart(pc, P.build, P.segment.part[r]) &&
                      !OwnRowCutsOf(pc, P.kept[static_cast<std::size_t>(pc.chain)],
                                    {P.build.items.seg_a[part], P.build.items.seg_b[part],
                                     P.build.seg_u0[part], P.build.seg_u1[part]},
                                    P.segment.lo[r], P.segment.hi[r], P.D, P.tau_id)
                           .s.empty();
    (cuts ? changing : quiet).push_back(r);
  }
  quiet.insert(quiet.end(), changing.begin(), changing.end());
  Reorder(P, quiet);
}

// The rows sorted by lo across the chains (a stable sort): the rows with cuts of two chains
// interleave, so that an assembly in the chains' order, not the rows', shows.
void RowsByLo(OwnProblem &P)
{
  std::vector<std::size_t> order(P.segment.piece.size());
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::stable_sort(order.begin(), order.end(), [&P](std::size_t a, std::size_t b)
                   { return P.segment.lo[a] < P.segment.lo[b]; });
  Reorder(P, order);
}

bool SameCuts(const OwnCuts &a, const OwnCuts &b)
{
  return SameBits(a.piece, b.piece) && SameBits(a.s, b.s) && a.own_rows == b.own_rows &&
         a.changing_rows == b.changing_rows;
}

// One item of the own rows' kernel as SpreadOwnChainCuts packs it: D, tau_id, chain 0's
// kept polyline, then each row's piece, its part's a, b, u0, u1 and its lo, hi.
std::string OwnRowsItem(const OwnProblem &P, const std::vector<std::size_t> &rows)
{
  const KeptPolyline &kp = P.kept[0];
  SpreadWriter w;
  w.Put(P.D), w.Put(P.tau_id);
  w.Put<std::uint8_t>(kp.loop ? 1 : 0), w.PutVector(kp.x), w.PutVector(kp.s),
      w.PutVector(kp.length);
  w.Put<std::uint64_t>(rows.size());
  for (const std::size_t r : rows)
  {
    const GammaPiece &g = P.pieces[static_cast<std::size_t>(P.segment.piece[r])];
    const auto part = static_cast<std::size_t>(P.segment.part[r]);
    w.Put(g.chain), w.Put(g.k), w.Put(g.t0), w.Put(g.L), w.Put(g.p), w.Put(g.q), w.Put(g.u),
        w.Put(g.nz);
    w.Put(P.build.items.seg_a[part]), w.Put(P.build.items.seg_b[part]);
    w.Put(P.build.seg_u0[part]), w.Put(P.build.seg_u1[part]);
    w.Put(P.segment.lo[r]), w.Put(P.segment.hi[r]);
  }
  return std::move(w.out);
}

bool SameClaims(const ClaimSet &a, const ClaimSet &b)
{
  return SameBits(a.chain, b.chain) && SameBits(a.t0_k, b.t0_k) &&
         SameBits(a.t1_k, b.t1_k) && SameBits(a.t0_r, b.t0_r) && SameBits(a.t1_r, b.t1_r) &&
         SameBits(a.section, b.section) && SameBits(a.reasons, b.reasons) &&
         SameBits(a.first, b.first) && SameBits(a.flags, b.flags);
}

// THE SHARED METAL FIXTURE (test/data/identificationv2/metal/), read as
// test-identificationv2devicestage.cpp reads it: its configuration, and P3b's input from
// P1's stage on its chains (P2's statement and P3's layers into the caller's storage).
std::filesystem::path FixtureDir(const std::string &name)
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

IoData FixtureIoData(const std::string &name)
{
  std::ifstream file(FixtureDir(name) / "config.json");
  const nlohmann::json config = nlohmann::json::parse(file);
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

void DeviceInputOn(const IoData &iodata, const EdgeStageResult &stage,
                   StatementStageResult &st, ProviderLayers &layers, DeviceStageInput &in)
{
  st = ClassifyChains(stage.classification, stage.chains, stage.X, stage.R);
  std::vector<std::vector<double>> raw;
  for (const EdgeChain &ch : stage.chains.chains)
  {
    raw.push_back(RawRows(stage.classification, ch, st.scale));
  }
  layers = LayersOf(Guard(st.X), raw);
  in = DeviceStageInputOf(iodata, stage.classification, stage.chains, st, stage.gathered,
                          layers.extent, stage.R, stage.X);
}

}  // namespace

TEST_CASE("IdentificationV2 device spread: the own rows' cuts over the ranks are "
          "OwnChainCuts' to the bit",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    for (const auto &[chains, n, rows, gap] :
         {std::array<double, 4>{1, 40, 3, 0.5}, std::array<double, 4>{5, 64, 4, 0.7},
          std::array<double, 4>{4, 9, 4, 2.5}})
    {
      OwnProblem P = MakeOwnProblem(static_cast<int>(chains), static_cast<int>(n),
                                    static_cast<int>(rows), gap, 7);
      if (gap < 1.0 && chains > 1)
      {
        ChangingRowsLast(P);
      }
      const OwnCuts serial =
          OwnChainCuts(P.pieces, P.kept, P.build, P.segment, P.D, P.tau_id);
      std::int64_t read = -1;
      const OwnCuts dealt = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                               P.D, P.tau_id, read);
      INFO("chains " << chains << ", own rows " << serial.own_rows << ", cuts "
                     << serial.s.size() << ", changing " << serial.changing_rows);
      CHECK(SameCuts(dealt, serial));
      CHECK(read == (spread.Size() > 1 ? serial.own_rows : 0));
      CHECK(serial.own_rows > 0);
      CHECK(serial.own_rows < static_cast<std::int64_t>(P.segment.piece.size()));
      if (gap < 1.0)
      {
        CHECK(serial.changing_rows > 0);  // the bisection reached
      }
    }
    // Two chains' rows sorted by lo across the chains: their rows with cuts interleave, and
    // the cuts come in the rows' order (OwnChainCuts'), not the chains'.
    {
      OwnProblem P = MakeOwnProblem(2, 64, 12, 0.5, 11);
      RowsByLo(P);
      const OwnCuts serial =
          OwnChainCuts(P.pieces, P.kept, P.build, P.segment, P.D, P.tau_id);
      std::vector<std::int32_t> chain_of_cut;
      for (const std::int64_t g : serial.piece)
      {
        chain_of_cut.push_back(P.pieces[static_cast<std::size_t>(g)].chain);
      }
      std::int64_t read = -1;
      const OwnCuts dealt = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                               P.D, P.tau_id, read);
      INFO("rows by lo: own rows " << serial.own_rows << ", cuts " << serial.s.size());
      CHECK(!std::is_sorted(chain_of_cut.begin(), chain_of_cut.end()));  // interleaved
      CHECK(SameCuts(dealt, serial));
      CHECK(read == (spread.Size() > 1 ? serial.own_rows : 0));
    }
    // No own row: no call, nothing read.
    OwnProblem P = MakeOwnProblem(2, 8, 2, 0.5, 3);
    std::fill(P.build.seg_u0.begin(), P.build.seg_u0.end(),
              std::numeric_limits<double>::infinity());
    std::int64_t read = -1;
    const OwnCuts none = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                            P.D, P.tau_id, read);
    CHECK(none.own_rows == 0);
    CHECK(none.s.empty());
    CHECK(read == 0);
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 device spread: the own rows' kernel is OwnRowCutsOf's and "
          "refuses an item short or long",
          "[identificationv2][Serial]")
{
  const OwnProblem P = MakeOwnProblem(1, 40, 1, 0.5, 5);
  const KeptPolyline &kp = P.kept[0];
  const std::string item = OwnRowsItem(P, {0, 17});
  std::vector<OwnRowCuts> want;
  for (std::size_t r : {std::size_t(0), std::size_t(17)})
  {
    const GammaPiece &g = P.pieces[static_cast<std::size_t>(P.segment.piece[r])];
    const auto part = static_cast<std::size_t>(P.segment.part[r]);
    const OwnRowPart own{P.build.items.seg_a[part], P.build.items.seg_b[part],
                         P.build.seg_u0[part], P.build.seg_u1[part]};
    want.push_back(
        OwnRowCutsOf(g, kp, own, P.segment.lo[r], P.segment.hi[r], P.D, P.tau_id));
  }
  const std::string reply = OwnRowCutsKernel(item);
  SpreadReader in{reply};
  const auto changed = in.Vector<std::uint8_t>();
  const auto count = in.Vector<std::uint64_t>();
  const auto s = in.Vector<double>();
  REQUIRE(changed.size() == 2);
  CHECK(changed[0] == want[0].changed);
  CHECK(changed[1] == want[1].changed);
  REQUIRE(count == std::vector<std::uint64_t>{want[0].s.size(), want[1].s.size()});
  std::vector<double> all = want[0].s;
  all.insert(all.end(), want[1].s.begin(), want[1].s.end());
  CHECK(SameBits(s, all));
  CHECK_THROWS_AS(OwnRowCutsKernel(std::string_view(item).substr(0, item.size() - 1)),
                  std::runtime_error);
  CHECK_THROWS_AS(OwnRowCutsKernel(item + "x"), std::runtime_error);
}

TEST_CASE("IdentificationV2 device spread: an own rows' item short or long fails the "
          "spread's call as SpreadFailure, and the next call completes",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const OwnProblem P = MakeOwnProblem(1, 40, 1, 0.5, 5);
    const std::string item = OwnRowsItem(P, {0, 17});
    const std::string want = OwnRowCutsKernel(item);
    // One item: the root answers it alone; its kernel's refusal is the call's failure.
    CHECK_THROWS_AS(spread.Run(SpreadKind::kOwnRowCuts, {item + "x"}), SpreadFailure);
    CHECK_THROWS_AS(spread.Run(SpreadKind::kOwnRowCuts, {item.substr(0, item.size() - 1)}),
                    SpreadFailure);
    // Two items a rank, the first long: the first block goes to rank 1 where there are
    // several; the call fails once every reply is in, and the next call completes.
    std::vector<std::string> items(2 * static_cast<std::size_t>(spread.Size()), item);
    items.front() += "x";
    CHECK_THROWS_AS(spread.Run(SpreadKind::kOwnRowCuts, items), SpreadFailure);
    items.front() = item;
    CHECK(spread.Run(SpreadKind::kOwnRowCuts, items) ==
          std::vector<std::string>(items.size(), want));
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 device spread: after a call of the own rows that does not "
          "complete the stage keeps none of its cuts",
          "[identificationv2][Serial][Parallel]")
{
  // M4 (two films on one node: own rows whose cuts reach the claims) through the stage on
  // the root three times: alone, with the run's ranks and with a spread on the same ranks
  // that refuses every call (finished before the stage): the own rows and the claims are
  // the same to the bit, and after the refusal none is counted as read on other ranks.
  const double R = 0.5;
  MPI_Comm comm = Mpi::World();
  RootSpread refused(comm);
  refused.Finish();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const IoData iodata = FixtureIoData("M4");
    mfem::Mesh serial((FixtureDir("M4") / "mesh.msh2").string());
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
    StatementStageResult st;
    ProviderLayers layers;
    DeviceStageInput in;
    DeviceInputOn(iodata, stage, st, layers, in);
    DeviceStageResult alone, over, fell;
    RunDeviceStage(in, alone);
    in.spread = &spread;
    RunDeviceStage(in, over);
    in.spread = &refused;
    RunDeviceStage(in, fell);
    INFO("M4 at " << spread.Size() << " ranks: " << alone.own_rows << " own rows");
    CHECK(alone.own_rows > 0);
    CHECK(alone.own_rows_read == 0);
    CHECK(over.own_rows_read == (spread.Size() > 1 ? alone.own_rows : 0));
    CHECK(fell.own_rows_read == 0);
    for (const DeviceStageResult *r : {&over, &fell})
    {
      CHECK(r->own_rows == alone.own_rows);
      CHECK(SameClaims(r->claims, alone.claims));
    }
  }
  spread.Finish();
}

TEST_CASE(
    "IdentificationV2 device spread: a chip's count of own rows read over the ranks in "
    "calls under the law in bytes",
    "[identificationv2][Serial][Parallel][Long]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    // The second chip's counts: 584 chains of 239 kept nodes (its 139,591 kept nodes),
    // seven rows a piece (about its 707,368 own rows).
    const OwnProblem P = MakeOwnProblem(584, 239, 7, 0.6, 29);
    const OwnCuts serial =
        OwnChainCuts(P.pieces, P.kept, P.build, P.segment, P.D, P.tau_id);
    std::int64_t read = -1;
    const OwnCuts dealt = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                             P.D, P.tau_id, read);
    INFO("own rows " << serial.own_rows << ", cuts " << serial.s.size());
    CHECK(serial.own_rows > 600000);
    CHECK(SameCuts(dealt, serial));
    CHECK(read == (spread.Size() > 1 ? serial.own_rows : 0));
  }
  spread.Finish();
}
