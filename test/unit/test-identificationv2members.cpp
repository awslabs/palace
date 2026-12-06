// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's plateau, in_span and owned against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <span>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2stageb.hpp"
#include "models/identificationv2statement.hpp"

using namespace palace;

namespace
{

std::vector<double> Hexes(const nlohmann::json &j)
{
  std::vector<double> v;
  for (const auto &x : j)
  {
    v.push_back(std::strtod(x.at("hex").get<std::string>().c_str(), nullptr));
  }
  return v;
}

// LA of the pinned file (Python 3.13.12, NumPy 2.5.5), hexadecimal binary64.
const char *const kLA[] = {"0x0.0p+0",
                           "0x1.374bc6a7ef9dbp-6",
                           "0x1.5f0b92f522b09p-6",
                           "0x1.8bdeb6cb0b6a8p-6",
                           "0x1.be6b1bb23c22ap-6",
                           "0x1.f76bda9f352f4p-6",
                           "0x1.1bd9f83af1d89p-5",
                           "0x1.4018a57d2d9b9p-5",
                           "0x1.68f81cbca998fp-5",
                           "0x1.970fa6f2043d3p-5",
                           "0x1.cb09de5dadb64p-5",
                           "0x1.02d392fed83d9p-4",
                           "0x1.23e038d27a716p-4",
                           "0x1.4925347fd95c0p-4",
                           "0x1.732c7890a86b8p-4",
                           "0x1.a29194d9bc929p-4",
                           "0x1.d803f64511e55p-4",
                           "0x1.0a24b810bfcfdp-3",
                           "0x1.2c208c2db780bp-3",
                           "0x1.5273409a65600p-3",
                           "0x1.7daaae3636ae3p-3",
                           "0x1.ae66caa5cae8dp-3",
                           "0x1.e55bf863ffea7p-3",
                           "0x1.11aad136611efp-2",
                           "0x1.349c969473941p-2",
                           "0x1.5c04a3bef20afp-2",
                           "0x1.8874d424081f8p-2",
                           "0x1.ba91a30bb358dp-2",
                           "0x1.f3148c65a2d8cp-2",
                           "0x1.19675da9fde39p-1",
                           "0x1.3d560830125f1p-1",
                           "0x1.65db45459a2cdp-1",
                           "0x1.938d0fecc3befp-1",
                           "0x1.c71489cad2b58p-1",
                           "0x1.00983695fa59cp+0",
                           "0x1.215be77b4986ep+0",
                           "0x1.464e9d618cfd7p+0",
                           "0x1.6ff91a4d69fe3p+0",
                           "0x1.9ef596ac5c6adp+0",
                           "0x1.d3f1fc27ad879p+0",
                           "0x1.07d934ad66160p+1",
                           "0x1.298a03ddd0bcfp+1",
                           "0x1.4f881f19dc7b8p+1",
                           "0x1.7a60262013db9p+1",
                           "0x1.aab0ad7880d8cp+1",
                           "0x1.e12c896abb6d1p+1",
                           "0x1.0f4eb1f36c5e5p+2",
                           "0x1.31f35379988bap+2",
                           "0x1.59046334e440ep+2",
                           "0x1.85127a9876924p+2",
                           "0x1.b6c0a9d43943ap+2",
                           "0x1.eec6d362c8175p+2",
                           "0x1.16fa2a5454c39p+3",
                           "0x1.3a9982be04c75p+3",
                           "0x1.62c54cd6ee6dap+3",
                           "0x1.9012388c09abap+3",
                           "0x1.c327f226c9d25p+3",
                           "0x1.fcc38eeb03db9p+3",
                           "0x1.1edd2479ee226p+4",
                           "0x1.437e4a3716822p+4",
                           "0x1.6ccccccccccccp+4"};
// LR of the pinned file of round 19i (classify_r10a_i: its sums by the one sum rule;
// Python 3.13.12, NumPy 2.5.5), hexadecimal binary64.
const char *const kLR[] = {
    "0x1.523d6975d3af0p-2", "0x1.52df98d584b20p-2", "0x1.530b52590bd48p-2",
    "0x1.533c2ba9443a0p-2", "0x1.53722315e53a0p-2", "0x1.53ed64a420410p-2",
    "0x1.5432aa86ce498p-2", "0x1.54cc749c96720p-2", "0x1.557a7fef815f0p-2",
    "0x1.563cb4be27130p-2", "0x1.5712f8a5ee110p-2", "0x1.5879bac5ab1c8p-2",
    "0x1.5a0cf0d025300p-2", "0x1.5c6ae2397c478p-2", "0x1.5f15c50231500p-2",
    "0x1.620c38ae8c730p-2", "0x1.662840a566da0p-2", "0x1.6baaf1b032398p-2",
    "0x1.71c9bc349e950p-2", "0x1.79aa759711358p-2", "0x1.839738a2d9cb8p-2",
    "0x1.8fdab9d5c85f0p-2", "0x1.9ebc4cc25a0d8p-2", "0x1.b22a0ea6354a8p-2",
    "0x1.c8eaaf039b470p-2", "0x1.e50eff085cc28p-2", "0x1.0279100c8464cp-1",
    "0x1.166d12504dc38p-1", "0x1.2d80c72b43508p-1", "0x1.47bc211312898p-1",
    "0x1.67805c58e3280p-1", "0x1.8bb8e6ae96c40p-1", "0x1.b5a4949100720p-1",
    "0x1.e68fdf69ab8a8p-1", "0x1.0e9fdb3642350p+0", "0x1.2e212cda6874cp+0",
    "0x1.51cf0cb7dac5cp+0", "0x1.7a50f423262d8p+0", "0x1.a84fc7ed7d2a8p+0",
    "0x1.dc75225f1f630p+0", "0x1.0bb57656cb108p+1", "0x1.2ced95d5d2520p+1",
    "0x1.528d473704328p+1", "0x1.7d3f71c91c1a8p+1", "0x1.ad0423ad2e65cp+1",
    "0x1.e3871fa399628p+1", "0x1.106451e33c098p+2", "0x1.32e4dd6248a80p+2",
    "0x1.59c5d6767cfbcp+2", "0x1.85ddcd4fda4f4p+2", "0x1.b782a3ed117b0p+2",
    "0x1.ef6015919e584p+2", "0x1.173be9c00b062p+3", "0x1.3ae5d13eebc94p+3",
    "0x1.6303afcb4c444p+3", "0x1.9056e36d4507cp+3", "0x1.c360598f160c8p+3",
    "0x1.fcf6f6cd07590p+3", "0x1.1ef8d20cc41ecp+4", "0x1.4393a65dc54f8p+4",
    "0x1.6ce26b6932704p+4"};
// LIN of the pinned file (Python 3.13.12, NumPy 2.5.5), hexadecimal binary64.
const char *const kLin[] = {
    "-0x1.3333333333333p-2", "-0x1.a666666666666p-3", "-0x1.cccccccccccccp-4",
    "-0x1.3333333333330p-6", "0x1.3333333333334p-4",  "0x1.599999999999ap-3",
    "0x1.0cccccccccccdp-2",  "0x1.6cccccccccccdp-2",  "0x1.ccccccccccccdp-2",
    "0x1.1666666666666p-1",  "0x1.4666666666666p-1",  "0x1.7666666666666p-1",
    "0x1.a666666666666p-1",  "0x1.d666666666666p-1",  "0x1.0333333333333p+0",
    "0x1.1b33333333333p+0",  "0x1.3333333333333p+0",  "0x1.4b33333333333p+0",
    "0x1.6333333333333p+0",  "0x1.7b33333333333p+0",  "0x1.9333333333333p+0",
    "0x1.ab33333333333p+0",  "0x1.c333333333333p+0",  "0x1.db33333333333p+0",
    "0x1.f333333333333p+0",  "0x1.059999999999ap+1",  "0x1.119999999999ap+1",
    "0x1.1d9999999999ap+1",  "0x1.299999999999ap+1",  "0x1.359999999999ap+1",
    "0x1.419999999999ap+1",  "0x1.4d9999999999ap+1",  "0x1.599999999999ap+1"};
// ARA of the pinned file (Python 3.13.12, NumPy 2.5.5), hexadecimal binary64.
const char *const kArange[] = {
    "-0x1.e147ae147ae14p-2", "-0x1.c6594af4f0d84p-2", "-0x1.ab6ae7d566cf4p-2",
    "-0x1.907c84b5dcc64p-2", "-0x1.758e219652bd4p-2", "-0x1.5a9fbe76c8b44p-2",
    "-0x1.3fb15b573eab4p-2", "-0x1.24c2f837b4a24p-2", "-0x1.09d495182a994p-2",
    "-0x1.ddcc63f141208p-3", "-0x1.a7ef9db22d0e8p-3", "-0x1.7212d77318fc8p-3",
    "-0x1.3c36113404ea8p-3", "-0x1.06594af4f0d88p-3", "-0x1.a0f9096bb98d0p-4",
    "-0x1.353f7ced91690p-4", "-0x1.930be0ded28a0p-5", "-0x1.77318fc504840p-6",
    "0x1.bda5119ce0600p-9",  "0x1.e69ad42c3c9c0p-6",  "0x1.cac083126e960p-5",
    "0x1.5119ce075f6f0p-4",  "0x1.bcd35a8587930p-4",  "0x1.14467381d7db8p-3",
    "0x1.4a2339c0ebed8p-3",  "0x1.7fffffffffff8p-3",  "0x1.b5dcc63f14118p-3",
    "0x1.ebb98c7e28238p-3",  "0x1.10cb295e9e1acp-2",  "0x1.2bb98c7e2823cp-2",
    "0x1.46a7ef9db22ccp-2",  "0x1.619652bd3c35cp-2",  "0x1.7c84b5dcc63ecp-2",
    "0x1.977318fc5047cp-2",  "0x1.b2617c1bda50cp-2",  "0x1.cd4fdf3b6459cp-2",
    "0x1.e83e425aee62cp-2",  "0x1.019652bd3c35ep-1",  "0x1.0f0d844d013a6p-1",
    "0x1.1c84b5dcc63eep-1",  "0x1.29fbe76c8b436p-1",  "0x1.377318fc5047ep-1",
    "0x1.44ea4a8c154c6p-1",  "0x1.52617c1bda50ep-1",  "0x1.5fd8adab9f556p-1",
    "0x1.6d4fdf3b6459ep-1",  "0x1.7ac710cb295e6p-1",  "0x1.883e425aee62ep-1",
    "0x1.95b573eab3676p-1",  "0x1.a32ca57a786bep-1",  "0x1.b0a3d70a3d706p-1",
    "0x1.be1b089a0274ep-1",  "0x1.cb923a29c7796p-1",  "0x1.d9096bb98c7dep-1",
    "0x1.e6809d4951826p-1",  "0x1.f3f7ced91686ep-1",  "0x1.00b780346dc5bp+0",
    "0x1.077318fc5047fp+0",  "0x1.0e2eb1c432ca3p+0",  "0x1.14ea4a8c154c7p+0",
    "0x1.1ba5e353f7cebp+0",  "0x1.22617c1bda50fp+0",  "0x1.291d14e3bcd33p+0",
    "0x1.2fd8adab9f557p+0",  "0x1.3694467381d7bp+0",  "0x1.3d4fdf3b6459fp+0",
    "0x1.440b780346dc3p+0",  "0x1.4ac710cb295e7p+0",  "0x1.5182a9930be0bp+0",
    "0x1.583e425aee62fp+0",  "0x1.5ef9db22d0e53p+0",  "0x1.65b573eab3677p+0",
    "0x1.6c710cb295e9bp+0",  "0x1.732ca57a786bfp+0",  "0x1.79e83e425aee3p+0",
    "0x1.80a3d70a3d707p+0",  "0x1.875f6fd21ff2bp+0",  "0x1.8e1b089a0274fp+0",
    "0x1.94d6a161e4f73p+0",  "0x1.9b923a29c7797p+0",  "0x1.a24dd2f1a9fbbp+0",
    "0x1.a9096bb98c7dfp+0",  "0x1.afc504816f003p+0",  "0x1.b6809d4951827p+0",
    "0x1.bd3c36113404bp+0",  "0x1.c3f7ced91686fp+0",  "0x1.cab367a0f9093p+0",
    "0x1.d16f0068db8b7p+0",  "0x1.d82a9930be0dbp+0",  "0x1.dee631f8a08ffp+0",
    "0x1.e5a1cac083123p+0",  "0x1.ec5d638865947p+0",  "0x1.f318fc504816bp+0",
    "0x1.f9d495182a98fp+0",  "0x1.004816f0068dap+1",  "0x1.03a5e353f7cecp+1",
    "0x1.0703afb7e90fep+1",  "0x1.0a617c1bda510p+1",  "0x1.0dbf487fcb922p+1",
    "0x1.111d14e3bcd34p+1",  "0x1.147ae147ae146p+1",  "0x1.17d8adab9f558p+1",
    "0x1.1b367a0f9096ap+1",  "0x1.1e94467381d7cp+1",  "0x1.21f212d77318ep+1",
    "0x1.254fdf3b645a0p+1",  "0x1.28adab9f559b2p+1",  "0x1.2c0b780346dc4p+1",
    "0x1.2f694467381d6p+1",  "0x1.32c710cb295e8p+1",  "0x1.3624dd2f1a9fap+1",
    "0x1.3982a9930be0cp+1",  "0x1.3ce075f6fd21ep+1",  "0x1.403e425aee630p+1",
    "0x1.439c0ebedfa42p+1",  "0x1.46f9db22d0e54p+1",  "0x1.4a57a786c2266p+1",
    "0x1.4db573eab3678p+1",  "0x1.5113404ea4a8ap+1",  "0x1.54710cb295e9cp+1",
    "0x1.57ced916872aep+1",  "0x1.5b2ca57a786c0p+1",  "0x1.5e8a71de69ad2p+1",
    "0x1.61e83e425aee4p+1",  "0x1.65460aa64c2f6p+1",  "0x1.68a3d70a3d708p+1",
    "0x1.6c01a36e2eb1ap+1",  "0x1.6f5f6fd21ff2cp+1",  "0x1.72bd3c361133ep+1",
    "0x1.761b089a02750p+1",  "0x1.7978d4fdf3b62p+1",  "0x1.7cd6a161e4f74p+1",
    "0x1.80346dc5d6386p+1",  "0x1.83923a29c7798p+1",  "0x1.86f0068db8baap+1",
    "0x1.8a4dd2f1a9fbcp+1"};
// INT of the pinned file (Python 3.13.12, NumPy 2.5.5), hexadecimal binary64.
const char *const kInterp[] = {"0x1.0000000000000p+0",  "0x1.0000000000000p+0",
                               "-0x1.6666666666668p-1", "-0x1.0000000000000p+1",
                               "0x1.8000000000000p-3",  "0x1.0000000000000p+2",
                               "0x1.0000000000000p+2"};

// The values of a table of hexadecimal binary64 strings.
std::vector<double> Bits(std::span<const char *const> hex)
{
  std::vector<double> v;
  for (const char *h : hex)
  {
    v.push_back(std::strtod(h, nullptr));
  }
  return v;
}

}  // namespace

TEST_CASE("IdentificationV2 statement spans are plateau, in_span and owned's",
          "[identificationv2][Serial]")
{
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  for (const std::string name : {"loop", "open"})
  {
    INFO(name);
    const auto &c = doc.at("cases").at(name);
    const bool closed = (name == "loop");
    const identv2::Guard guard(
        std::strtod(c.at("X").at("hex").get<std::string>().c_str(), nullptr));
    const double T = std::strtod(c.at("T").at("hex").get<std::string>().c_str(), nullptr);
    const auto s = Hexes(c.at("s")), ab = Hexes(c.at("span_ab"));
    CHECK(identv2::Plateau(s, T, closed, 1.0, 3.0, 2 * 1.9) == Hexes(c.at("plateau")));
    const auto span = identv2::InSpan(guard, s, T, closed, ab[0], ab[1]);
    const auto own = identv2::Owned(guard, s, T, closed, ab[0], ab[1], true);
    const auto m = Hexes(c.at("span")), o = Hexes(c.at("own"));
    for (std::size_t i = 0; i < s.size(); i++)
    {
      CHECK(span.mask[i] == (m[i] != 0.0));
      CHECK(own.mask[i] == (o[i] != 0.0));
    }
    CHECK(span.pos == Hexes(c.at("span_pos")));
  }
}

TEST_CASE("IdentificationV2 statement arc-length table is the pinned file's bit for bit",
          "[identificationv2][Serial]")
{
  // _LA, _LR [10ah:421-422] (numpy's geomspace, arange; the sums by the one sum rule of
  // round 19i: 50 of 61 _LR values move from 19h's) and arc_length_of(1.3 um)
  // [10ah:426-431].
  const auto &t = identv2::stageb::ArcLengths();
  CHECK(std::vector<double>(t.LA.begin(), t.LA.end()) == Bits(kLA));
  CHECK(std::vector<double>(t.LR.begin(), t.LR.end()) == Bits(kLR));
  CHECK(identv2::ArcLengthOf(1.3) == std::strtod("0x1.411ec36821e07p+0", nullptr));
  CHECK(identv2::ArcLengthOf(t.LR[0]) == 0.0);
}

TEST_CASE("IdentificationV2 statement array builders are numpy's bit for bit",
          "[identificationv2][Serial]")
{
  // np.linspace(-0.3, 2.7, 33), np.arange(-0.47, 3.1, 0.0263), np.interp on four nodes at
  // points outside, on and between them.
  CHECK(identv2::stageb::Linspace(-0.3, 2.7, 33) == Bits(kLin));
  CHECK(identv2::stageb::NumpyArange(-0.47, 3.1, 0.0263) == Bits(kArange));
  const std::vector<double> xp{0.0, 0.3, 1.1, 2.5}, fp{1.0, -2.0, 0.5, 4.0};
  std::vector<double> got;
  for (const double x : {-1.0, 0.0, 0.17, 0.3, 1.0, 2.5, 3.0})
  {
    got.push_back(identv2::stageb::Interp(x, xp, fp));
  }
  CHECK(got == Bits(kInterp));
}

TEST_CASE("IdentificationV2 statement public key is the pinned file's conversion",
          "[identificationv2][Serial]")
{
  // [10ah:878-880]: theta = np.degrees(Th) (here of 0.7853981633974483 x 1.0000001 rad), L
  // in R; the other fields as the working sub-cluster holds them.
  identv2::stageb::WorkSub sb;
  sb.a = 1.5;
  sb.b = 2.5;
  sb.kind = 'V';
  sb.Th = 0.7853981633974483 * 1.0000001;
  sb.L = 0.95;
  sb.F_Th = 3.0;
  const auto k = identv2::stageb::PublicKey(sb);
  CHECK(k.theta == std::strtod("0x1.6800025bfad2ap+5", nullptr));
  CHECK(k.L == 0.95 / 1.9);
  CHECK((k.a == 1.5 && k.b == 2.5 && k.kind == 'V' && k.n_hull == 1));
  CHECK((k.F_theta && *k.F_theta == 3.0 && k.F_cmax == 0.0));
}

TEST_CASE("IdentificationV2 statement clip is numpy's with its signed zero",
          "[identificationv2][Serial]")
{
  // np.clip [10ah:490, 1259] keeps a negative zero inside the range and a NaN (measured
  // with numpy 2.5.5: np.clip(-0.0, 0, 1) = -0.0, np.clip(0.0, -0.0, 1) = 0.0, np.clip(0.0,
  // -1, -0.0) = 0.0); the ends otherwise.
  using identv2::stageb::NumpyClip;
  CHECK((NumpyClip(-0.0, 0.0, 1.0) == 0.0 && std::signbit(NumpyClip(-0.0, 0.0, 1.0))));
  CHECK(!std::signbit(NumpyClip(0.0, -0.0, 1.0)));
  CHECK(!std::signbit(NumpyClip(0.0, -1.0, -0.0)));
  CHECK(std::isnan(NumpyClip(std::nan(""), 0.0, 1.0)));
  CHECK((NumpyClip(-1.0, 0.0, 1.0) == 0.0 && NumpyClip(2.0, 0.0, 1.0) == 1.0));
  CHECK(NumpyClip(0.25, 0.0, 1.0) == 0.25);
}

TEST_CASE("IdentificationV2 statement the grid count at an integer does not jump",
          "[identificationv2][Serial]")
{
  // Proof case 11, test_classify_r10a_i.py test_the_grid_count_at_an_integer_does_not_jump
  // (10a:382:55's guarded count): two hull ends b, b2 one apart across the integer 140 of
  // the grid count read the same sub length to 1e-12 R.
  const double R = identv2::kRStatementUm;
  const identv2::Guard guard(5123.4567);
  const auto &p = identv2::kStatementDefaults;
  const double ell = p.ell * R, a = 17.3;
  std::vector<double> s, phi, w;
  for (std::size_t i = 0; static_cast<double>(i) * (0.25 * R) < 40.0; i++)
  {
    s.push_back(static_cast<double>(i) * (0.25 * R));
    phi.push_back(std::abs(s.back() - 20.0) < 1.0 ? 0.05 : 0.0);
    w.push_back(1.0);
  }
  std::vector<double> c(s.size() - 1);
  for (std::size_t i = 0; i + 1 < s.size(); i++)
  {
    c[i] = s[i + 1] - s[i];
  }
  const auto F = identv2::FIo(c, false, s.size());
  const auto arg = [&](double x)
  { return static_cast<long>((x - a + ell / 2) / (ell / 64)); };
  double b = a + (140 * (ell / 64) - ell / 2);
  while (arg(b) != 139)
  {
    b = std::nextafter(b, -1e300);
  }
  double b2 = b;
  while (arg(b2) != 140)
  {
    b2 = std::nextafter(b2, 1e300);
  }
  const auto k1 =
      identv2::stageb::SubKeys(guard, s, 40.0, false, w, phi, p, a, b, F.in, F.out);
  const auto k2 =
      identv2::stageb::SubKeys(guard, s, 40.0, false, w, phi, p, a, b2, F.in, F.out);
  CHECK(std::abs(k1.L - k2.L) < 1e-12 * R);
}

namespace
{

// test_classify_r10a_i.py _focus208() (rvp_grad's FOCUS j = 208; the delta's gate shape):
// an arm of 13.994 R along +x, a left fillet of radius 6.098 R turning 97.99 deg in 8
// chords (y stretched by 1.990, chord angles graded by 1.487), an arm; one open chain of 15
// nodes at (35, 22) um.
std::vector<double> Focus208()
{
  const double R = identv2::kRStatementUm, pi = std::numbers::pi;
  const double ph = 97.9916780709637 * (pi / 180.0), rr = 6.098274752517286 * R;
  const double ex = 1.99000417014062, gr = 1.487355954743983, L = 13.99422257738088 * R;
  std::vector<double> cw = {0.0};
  for (int k = 0; k < 8; k++)
  {
    cw.push_back(cw.back() + std::pow(gr, k));
  }
  std::vector<std::array<double, 2>> f;
  for (const double x : cw)
  {
    const double t = -pi / 2 + ph * x / cw.back();
    f.push_back({rr * std::cos(t), rr + ex * rr * std::sin(t)});
  }
  for (auto it = f.rbegin(); it != f.rend(); ++it)
  {
    (*it)[0] -= f[0][0];
    (*it)[1] -= f[0][1];
  }
  std::vector<double> P;
  P.reserve(30);
  for (int k = 0; k < 4; k++)
  {
    P.push_back(-L + L * k / 3 + 35.0);
    P.push_back(22.0);
  }
  for (std::size_t k = 1; k < f.size(); k++)
  {
    P.push_back(f[k][0] + 35.0);
    P.push_back(f[k][1] + 22.0);
  }
  for (int k = 1; k < 4; k++)
  {
    P.push_back(f.back()[0] + L * k / 3 * std::cos(ph) + 35.0);
    P.push_back(f.back()[1] + L * k / 3 * std::sin(ph) + 22.0);
  }
  return P;
}

}  // namespace

TEST_CASE("IdentificationV2 statement the focus 208 fillet's factor of L",
          "[identificationv2][Serial]")
{
  // Round 19i's F_L (R19I-R10; FIX ROUND, ERRATA-19I E8; the port's cross-check R19I-R40
  // (1)): the three subs of the focus-208 fillet carry the pinned file's F_L (um per um)
  // to relative 1e-6 (classify_r10a_i.py's classify_chain on test_classify_r10a_i.py's
  // _focus208(), computed in the lane); the grid's placement term 2 (|A_a| + |A_b|) in it.
  const auto P = Focus208();
  REQUIRE(P.size() == 30);
  const auto readings = identv2::Classify({{{P, false, true}}, {}, 0.0});
  REQUIRE(readings.front().clusters.size() == 1);
  const auto &subs = readings.front().clusters.front().subs;
  REQUIRE(subs.size() == 3);
  const std::array<double, 3> want = {93.03310355299267, 42.15681985362788,
                                      2.3399944662646037};
  for (std::size_t k = 0; k < 3; k++)
  {
    INFO("sub " << k);
    REQUIRE(subs[k].F_L.has_value());
    CHECK(std::abs(*subs[k].F_L - want[k]) <= 1e-6 * want[k]);
  }
}
