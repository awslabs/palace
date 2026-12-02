// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's plateau, in_span and owned against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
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
// LR of the pinned file (Python 3.13.12, NumPy 2.5.5), hexadecimal binary64.
const char *const kLR[] = {
    "0x1.523d6975d3af0p-2", "0x1.52df98d584b28p-2", "0x1.530b52590bd40p-2",
    "0x1.533c2ba944398p-2", "0x1.53722315e5398p-2", "0x1.53ed64a420410p-2",
    "0x1.5432aa86ce498p-2", "0x1.54cc749c96720p-2", "0x1.557a7fef815e8p-2",
    "0x1.563cb4be27138p-2", "0x1.5712f8a5ee118p-2", "0x1.5879bac5ab1d8p-2",
    "0x1.5a0cf0d025300p-2", "0x1.5c6ae2397c478p-2", "0x1.5f15c50231500p-2",
    "0x1.620c38ae8c750p-2", "0x1.662840a566da0p-2", "0x1.6baaf1b032380p-2",
    "0x1.71c9bc349e948p-2", "0x1.79aa759711360p-2", "0x1.839738a2d9cb0p-2",
    "0x1.8fdab9d5c85f0p-2", "0x1.9ebc4cc25a0e0p-2", "0x1.b22a0ea6354b0p-2",
    "0x1.c8eaaf039b468p-2", "0x1.e50eff085cc00p-2", "0x1.0279100c8464cp-1",
    "0x1.166d12504dc40p-1", "0x1.2d80c72b43500p-1", "0x1.47bc211312880p-1",
    "0x1.67805c58e3280p-1", "0x1.8bb8e6ae96c48p-1", "0x1.b5a4949100740p-1",
    "0x1.e68fdf69ab8a0p-1", "0x1.0e9fdb36423a0p+0", "0x1.2e212cda68738p+0",
    "0x1.51cf0cb7dabd8p+0", "0x1.7a50f4232636cp+0", "0x1.a84fc7ed7d220p+0",
    "0x1.dc75225f1f66cp+0", "0x1.0bb57656cb190p+1", "0x1.2ced95d5d244cp+1",
    "0x1.528d47370439cp+1", "0x1.7d3f71c91c0c0p+1", "0x1.ad0423ad2e4e0p+1",
    "0x1.e3871fa3996e8p+1", "0x1.106451e33c20cp+2", "0x1.32e4dd62489e0p+2",
    "0x1.59c5d6767cd1cp+2", "0x1.85ddcd4fda6d8p+2", "0x1.b782a3ed11630p+2",
    "0x1.ef6015919e9d4p+2", "0x1.173be9c00affep+3", "0x1.3ae5d13eec016p+3",
    "0x1.6303afcb4c008p+3", "0x1.9056e36d44ef8p+3", "0x1.c360598f160bcp+3",
    "0x1.fcf6f6cd07038p+3", "0x1.1ef8d20cc3db0p+4", "0x1.4393a65dc5268p+4",
    "0x1.6ce26b6931c94p+4"};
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

// THE CASES OF PYTHON'S BUILT-IN sum() [10ah:933, 1141]: per case its size n, the spread of
// its exponents and the sum Python printed
// (test/identificationv2/statement/gate_wrappers.py pysum).
struct PythonSumCase
{
  int n, spread;
  const char *sum;
};
// Python 3.13.12's built-in sum() (gate_wrappers.py pysum); a plain sum differs on 120 of
// 207.
const PythonSumCase kPythonSum[] = {
    {1, 0, "-0x1.af62ce37827eep-1"},     {2, 0, "-0x1.f243c9a63f23cp-2"},
    {3, 0, "0x1.24689ef4dfb1cp-2"},      {4, 0, "-0x1.e9971f73c50a0p-3"},
    {5, 0, "-0x1.94b0ddcb1e9b0p+0"},     {6, 0, "-0x1.4335b8d95f94cp+1"},
    {7, 0, "-0x1.51901ce0bde20p-1"},     {8, 0, "0x1.1d84d3e172babp+0"},
    {9, 0, "0x1.0bdb02d240d14p+1"},      {10, 0, "0x1.45de2a45682a0p-3"},
    {11, 0, "0x1.20cabd9a75410p-4"},     {12, 0, "-0x1.9d46a77d28006p+1"},
    {13, 0, "0x1.4d77b21aec9a4p-1"},     {14, 0, "0x1.8753138243017p+0"},
    {15, 0, "-0x1.a3290ee982052p+1"},    {16, 0, "-0x1.de84386bfb7aap+0"},
    {17, 0, "-0x1.0c08847783f2cp+0"},    {18, 0, "0x1.f0fc4369c8640p-4"},
    {19, 0, "-0x1.8f43043fad6c7p+0"},    {20, 0, "0x1.62b60b7451920p-3"},
    {21, 0, "-0x1.0b166132551fcp+2"},    {22, 0, "0x1.e4b803de4af5bp+1"},
    {23, 0, "-0x1.fe687cf887abap+2"},    {24, 0, "0x1.8dbd92bf8130ep-1"},
    {25, 0, "-0x1.ad0726d82e528p+1"},    {26, 0, "-0x1.c41705d5a6ba3p+0"},
    {27, 0, "-0x1.9870248cd5839p+1"},    {28, 0, "-0x1.303e6172537a2p+2"},
    {29, 0, "-0x1.9627bd8bccbe7p+1"},    {30, 0, "-0x1.fbca2afa13be0p-3"},
    {31, 0, "0x1.b13987812e462p+2"},     {32, 0, "-0x1.96bdc838a607ep-1"},
    {33, 0, "0x1.a0301a6edc6c6p-1"},     {34, 0, "-0x1.cb93c88d432f8p+1"},
    {35, 0, "0x1.9508377fea116p+1"},     {36, 0, "0x1.e1a7a833084fdp+1"},
    {37, 0, "0x1.f70d54d4e04b6p-1"},     {38, 0, "-0x1.1975641daa31cp+1"},
    {39, 0, "-0x1.7a2b726a21be0p-2"},    {40, 0, "-0x1.50f1e3d451777p+0"},
    {41, 0, "-0x1.e868f18da7676p+0"},    {42, 0, "-0x1.e65a54fb98798p-1"},
    {43, 0, "0x1.f2cbd4ce21ff8p+1"},     {44, 0, "0x1.2c3898a91fc52p+1"},
    {45, 0, "0x1.7fff5179f88abp+0"},     {46, 0, "0x1.b9662439b1ddfp+1"},
    {47, 0, "-0x1.16de3a28f3d5fp+3"},    {48, 0, "-0x1.e463967a498d1p+1"},
    {49, 0, "-0x1.e166007d060cdp+2"},    {50, 0, "-0x1.22a029d59f95ap+2"},
    {51, 0, "-0x1.0aee8c602a99ep+1"},    {52, 0, "0x1.6c1718cfb5a20p-2"},
    {53, 0, "-0x1.08bd89187c9b7p+3"},    {54, 0, "0x1.b51381967d2c8p-2"},
    {55, 0, "-0x1.e6b343e630c1dp+0"},    {56, 0, "0x1.713fd5fe368d2p+0"},
    {57, 0, "-0x1.6aa7ad619464cp+2"},    {58, 0, "0x1.b1c8df79147ccp-2"},
    {59, 0, "0x1.649aba8e39460p+2"},     {60, 0, "0x1.748cadd850669p+2"},
    {61, 0, "-0x1.f0f443c0a7529p+2"},    {62, 0, "-0x1.28ba45284740bp+1"},
    {63, 0, "-0x1.6636da2521adfp+3"},    {64, 0, "0x1.ff6b65e5f2629p+1"},
    {100, 0, "0x1.edc4e444090fep+3"},    {128, 0, "0x1.c0e409ffe9401p+2"},
    {200, 0, "0x1.3e3447e0fea46p+2"},    {333, 0, "0x1.913294534288ap+2"},
    {400, 0, "0x1.29a4ada95eb98p+3"},    {1, 20, "0x1.ea397ff06c38ep-18"},
    {2, 20, "0x1.eac0c62eb5c83p+3"},     {3, 20, "0x1.303b698d57588p-5"},
    {4, 20, "0x1.cb9f43dfe55efp+11"},    {5, 20, "0x1.51de4a227c9b9p+14"},
    {6, 20, "0x1.0ae750f26e214p+5"},     {7, 20, "-0x1.583a3fdb1591dp+19"},
    {8, 20, "-0x1.1bf88fa8124fbp+16"},   {9, 20, "0x1.976bc028fa813p+9"},
    {10, 20, "0x1.6277e7a819c41p+20"},   {11, 20, "0x1.fbe4c33e2c2bep+19"},
    {12, 20, "-0x1.1e1ab820923c1p+19"},  {13, 20, "0x1.5bd82dae9b427p+18"},
    {14, 20, "-0x1.945bd2990feb4p+17"},  {15, 20, "-0x1.d48216860b11bp+17"},
    {16, 20, "0x1.4e208c10546d3p+15"},   {17, 20, "0x1.769472177da6fp+17"},
    {18, 20, "0x1.b5ae465350677p+18"},   {19, 20, "0x1.530488bf9e666p+18"},
    {20, 20, "-0x1.1bd88ef5d102ap+19"},  {21, 20, "-0x1.393d02ec91a33p+18"},
    {22, 20, "0x1.f81a80b963ef0p+18"},   {23, 20, "-0x1.df68c9067605fp+13"},
    {24, 20, "-0x1.fe0693dd05580p+19"},  {25, 20, "-0x1.0b732c9dbe979p+17"},
    {26, 20, "-0x1.89072fbf215a2p+17"},  {27, 20, "-0x1.127069c1a1a9dp+18"},
    {28, 20, "0x1.abca6500df743p+19"},   {29, 20, "-0x1.f5874dfff2b0ep+18"},
    {30, 20, "-0x1.b4aa5985cce16p+13"},  {31, 20, "0x1.6e6f48ba0ae7dp+16"},
    {32, 20, "-0x1.042ce6b2b81c9p+19"},  {33, 20, "0x1.3177107837cd7p+17"},
    {34, 20, "0x1.d118a325f59f6p+18"},   {35, 20, "-0x1.1924dd7f89e47p+18"},
    {36, 20, "-0x1.aa7a61521b7fdp+19"},  {37, 20, "0x1.d258815c8ce7ap+18"},
    {38, 20, "-0x1.6449139990b89p+19"},  {39, 20, "0x1.fc34621cad882p+17"},
    {40, 20, "0x1.e847515785c59p+16"},   {41, 20, "0x1.4a8bffc10eb1ap+19"},
    {42, 20, "0x1.0a8d6e0ef4217p+15"},   {43, 20, "0x1.05df105aa0818p+19"},
    {44, 20, "-0x1.2153e747fd5e4p+15"},  {45, 20, "-0x1.a867fb263d232p+19"},
    {46, 20, "0x1.37d2efc751ed8p+17"},   {47, 20, "-0x1.beb37208e4295p+18"},
    {48, 20, "0x1.399cbd9f949b7p+19"},   {49, 20, "-0x1.15c1536ca5c85p+20"},
    {50, 20, "-0x1.da6d9957ebe23p+17"},  {51, 20, "0x1.8a37a6f7b5887p+19"},
    {52, 20, "0x1.44654b21091c1p+20"},   {53, 20, "0x1.fb07902ac5f0ap+18"},
    {54, 20, "0x1.b8d5ad1c5cf88p+20"},   {55, 20, "-0x1.2d27e86569df0p+17"},
    {56, 20, "0x1.09e453bb8df8ep+19"},   {57, 20, "-0x1.c5333b0099669p+17"},
    {58, 20, "0x1.1b0511d6f1136p+17"},   {59, 20, "-0x1.a550c857ec207p+16"},
    {60, 20, "0x1.ce4c701b0abffp+18"},   {61, 20, "0x1.e3562c0e7ddd1p+14"},
    {62, 20, "-0x1.a12978ed2b7e8p+15"},  {63, 20, "-0x1.c13aca0a555fep+18"},
    {64, 20, "-0x1.b43a986cf2e73p+20"},  {100, 20, "-0x1.3dc02c8b6e1dfp+20"},
    {128, 20, "-0x1.26ff62aaaa0f5p+19"}, {200, 20, "-0x1.0218be3660973p+22"},
    {333, 20, "-0x1.f0e87134c0630p+19"}, {400, 20, "0x1.d47eb57e45effp+20"},
    {1, 60, "0x1.1d721c4049a84p-45"},    {2, 60, "-0x1.ec46f5ca743f8p+53"},
    {3, 60, "-0x1.a26730ba4c7eep+1"},    {4, 60, "-0x1.67cae3e66c4d6p+38"},
    {5, 60, "0x1.228e32cbdd328p+13"},    {6, 60, "-0x1.8ae9fd58da03ep+52"},
    {7, 60, "0x1.f64b336f9ee41p+57"},    {8, 60, "0x1.211ed5a352b64p+48"},
    {9, 60, "0x1.07e4608078bfdp+57"},    {10, 60, "-0x1.1a532918e16dap+49"},
    {11, 60, "0x1.60b81c9d86687p+51"},   {12, 60, "0x1.de7a5f396ceb9p+56"},
    {13, 60, "-0x1.9522eae3e492ap+50"},  {14, 60, "0x1.7dafdc29641d1p+20"},
    {15, 60, "0x1.893a1c1c667b0p+53"},   {16, 60, "-0x1.e8a42b8e11fc8p+52"},
    {17, 60, "0x1.3ad830d78eac1p+52"},   {18, 60, "0x1.cbc0251337052p+54"},
    {19, 60, "0x1.c84d317161568p+57"},   {20, 60, "-0x1.f9cbdf13502c0p+56"},
    {21, 60, "0x1.2bf15d8884a96p+57"},   {22, 60, "0x1.511d8b033f80fp+56"},
    {23, 60, "-0x1.71132fd9ac831p+57"},  {24, 60, "-0x1.f20ee0d349510p+45"},
    {25, 60, "-0x1.63cd3223e1895p+50"},  {26, 60, "-0x1.9bff5ec8a76d5p+50"},
    {27, 60, "-0x1.adf0166e5146cp+55"},  {28, 60, "0x1.41caf54b2ed7bp+59"},
    {29, 60, "0x1.7ae2df34ba8f4p+49"},   {30, 60, "-0x1.b49d65317aa80p+58"},
    {31, 60, "-0x1.c0acd3931d0d1p+59"},  {32, 60, "0x1.833ccc5486d66p+58"},
    {33, 60, "-0x1.3200be885fa4ep+38"},  {34, 60, "0x1.20e1538f78bbdp+59"},
    {35, 60, "-0x1.2699e6d36c694p+52"},  {36, 60, "0x1.2de9170328012p+54"},
    {37, 60, "0x1.f3ef62065387ap+45"},   {38, 60, "-0x1.75d04b2b092c1p+59"},
    {39, 60, "0x1.a1ea145d7d297p+56"},   {40, 60, "0x1.3da8b08eef248p+56"},
    {41, 60, "-0x1.4d3eccd912f2ap+58"},  {42, 60, "-0x1.755db770f0c4ap+51"},
    {43, 60, "-0x1.b126b7325c6ffp+56"},  {44, 60, "0x1.ace96bdd34401p+53"},
    {45, 60, "-0x1.d95fd1c3aabffp+55"},  {46, 60, "0x1.17c32d6310d2dp+53"},
    {47, 60, "0x1.ab2cc5febaac5p+55"},   {48, 60, "0x1.07abe1bf4f68bp+58"},
    {49, 60, "0x1.cdc6e4ccdf447p+58"},   {50, 60, "-0x1.5e82c87234171p+58"},
    {51, 60, "0x1.6834974574e40p+59"},   {52, 60, "0x1.8fa5bb956f76ep+58"},
    {53, 60, "0x1.18358ec3f7b0bp+59"},   {54, 60, "0x1.e85a6ae6e5bb7p+49"},
    {55, 60, "0x1.5b81ba63f282bp+54"},   {56, 60, "0x1.302716eb784c3p+56"},
    {57, 60, "0x1.7f937740c3c2ep+58"},   {58, 60, "-0x1.d31e0556031f3p+53"},
    {59, 60, "0x1.7ed76208cc439p+59"},   {60, 60, "0x1.9f7b3a05ff507p+58"},
    {61, 60, "0x1.2129c1651b1bcp+59"},   {62, 60, "-0x1.4efe4718c314bp+60"},
    {63, 60, "0x1.b78aa8fc44844p+57"},   {64, 60, "-0x1.4be65005e6837p+59"},
    {100, 60, "-0x1.ad60e6f5bf7d2p+57"}, {128, 60, "0x1.322ada40d3365p+55"},
    {200, 60, "-0x1.9362355a3a43ep+58"}, {333, 60, "0x1.50740c5e487dap+58"},
    {400, 60, "0x1.ad5e1e56eb665p+58"},
};

// gate_wrappers.py lcg_values: the case's binary64 values, exactly as Python draws them.
std::vector<double> LcgValues(int n, int spread)
{
  std::uint64_t s =
      static_cast<std::uint64_t>(n) * 1000 + static_cast<std::uint64_t>(spread);
  std::vector<double> v;
  for (int k = 0; k < n; k++)
  {
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    const auto m = static_cast<std::int64_t>((s >> 11) & ((1ULL << 53) - 1)) - (1LL << 52);
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    const int e =
        static_cast<int>((s >> 33) % static_cast<std::uint64_t>(2 * spread + 1)) - spread;
    v.push_back(std::ldexp(static_cast<double>(m), e - 52));
  }
  return v;
}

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
  // _LA, _LR [10ah:421-422] (numpy's geomspace, arange and pairwise sums) and
  // arc_length_of(1.3 um) [10ah:426-431].
  const auto &t = identv2::stageb::ArcLengths();
  CHECK(std::vector<double>(t.LA.begin(), t.LA.end()) == Bits(kLA));
  CHECK(std::vector<double>(t.LR.begin(), t.LR.end()) == Bits(kLR));
  CHECK(identv2::ArcLengthOf(1.3) == std::strtod("0x1.411ec36821e7fp+0", nullptr));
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

TEST_CASE(
    "IdentificationV2 statement Python sums are CPython's compensated sum bit for bit",
    "[identificationv2][Serial]")
{
  // Python's built-in sum() of floats [10ah:933, 1141] is Neumaier's compensated sum in
  // CPython 3.12 and later: 207 cases equal bit for bit; a plain sum misses 120 of them.
  int plain_differs = 0;
  for (const auto &c : kPythonSum)
  {
    INFO("n " << c.n << ", spread " << c.spread);
    const auto v = LcgValues(c.n, c.spread);
    const double want = std::strtod(c.sum, nullptr);
    CHECK(identv2::stageb::PythonSum(v) == want);
    double plain = 0.0;
    for (const double x : v)
    {
      plain += x;
    }
    plain_differs += (plain != want) ? 1 : 0;
  }
  CHECK(plain_differs == 120);
  CHECK(identv2::stageb::PythonSum({}) == 0.0);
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
