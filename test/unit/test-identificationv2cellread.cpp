// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commit p7-8b (rulings P7-R63, P7-R64): the store reader's
// read of a version-2 entry's cell arrays (page F8, draft 7e of record: the members, their
// shapes, the check R12 in its fixed order and the states D-READ, D-ABSENT, D-REFUSED), the
// flag JUNCTION-GAP and draft 7d's ruled version-1 change (X1's empty form holding a
// level). The function cases make their cell forms here (synthetic, not physics); the store
// cases plant on the test store of test-identificationv2field.cpp in a temporary directory.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2application.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2field.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputfile.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

constexpr std::size_t kRows = 4;  // G 2 (one lift) + K 3

// A synthetic version-2 entry of two owned sub-slots (3D) or one (a section) and its F8
// members: per sub-slot D = W W^T + n I (scaled to J), DC and DX made from C by the
// reader's own sums (so IDENTITY holds exactly), EC twice the sum of the DC, DB a tenth of
// LEVEL's bar, VC 1e-4 above VR, VM 0.05 um from MR.
struct Synthetic
{
  json e;
  std::vector<double> c0 = {1.0, 0.75, -0.5, 0.25}, c1 = {0.0, -0.25, 0.5, 0.75};
  std::map<std::string, npy::NpyArray> members;
};

std::vector<double> Values(const Synthetic &s, const std::string &name)
{
  return npy::Float64Values(s.members.at(name));
}

void SetValues(Synthetic &s, const std::string &name, const std::vector<double> &values)
{
  s.members[name] = npy::Float64Array(s.members.at(name).shape, values);
}

// Sub-slot i's D with DC, DX made from it (the reader's sums: IDENTITY holds exactly).
void SetCellForm(Synthetic &s, int i, const std::vector<double> &D)
{
  const std::string slot = "_s" + std::to_string(i);
  std::vector<double> DC(2), DX(2 * kRows);
  for (std::size_t k = 0; k < 2; k++)
  {
    const auto &c = k ? s.c1 : s.c0;
    DC[k] = ResponseEnergy(D, c);
    for (std::size_t j = 0; j < kRows; j++)
    {
      for (std::size_t m = 0; m < kRows; m++)
      {
        DX[k * kRows + j] += c[m] * D[m * kRows + j];
      }
    }
  }
  s.members["D" + slot] = npy::Float64Array({kRows, kRows}, D);
  s.members["DC" + slot] = npy::Float64Array({2}, DC);
  s.members["DX" + slot] = npy::Float64Array({2, kRows}, DX);
}

// EC twice the sum of the sub-slots' DC; DB a tenth of LEVEL's bar of it.
void SetEnergies(Synthetic &s)
{
  const int owned = s.e.at("owned_slots");
  std::vector<double> EC(2, 0.0);
  for (int i = 0; i < owned; i++)
  {
    const auto DC = Values(s, "DC_s" + std::to_string(i));
    EC[0] += 2.0 * DC[0];
    EC[1] += 2.0 * DC[1];
  }
  s.members["EC"] = npy::Float64Array({2}, EC);
  for (int i = 0; i < owned; i++)
  {
    s.members["DB_s" + std::to_string(i)] =
        npy::Float64Array({2}, {1.0e-4 * EC[0], 1.0e-4 * EC[1]});
  }
}

// The entry (the fields the cell read uses) and its members: a 3D entry of two owned
// sub-slots, or a section entry built for a box (one owned sub-slot, the moments DM0, DM1).
Synthetic MakeSynthetic(bool section = false)
{
  Synthetic s;
  s.e = {{"entry_version", 2},
         {"family", section ? "SECTION" : "3D"},
         {"state", "BUILT"},
         {"owned_slots", section ? 1 : 2},
         {"K", kRows - 1},
         {"groups", json::array({json::object(), json::object()})},
         {"stamps", {{"R_um", 1.9}}},
         {"cell",
          {{"rule", "I7-O1"},
           {"R_um", 1.9},
           {"levels", {2, 3}},
           {"quadrature", "mfem-tet-order6-24pt"},
           {"subdivision", "red, shortest-diagonal, ties lexicographic"},
           {"routine_version", "synthetic"},
           {"gate", "PASS"}}}};
  const std::size_t dim = section ? 2 : 3;
  for (int i = 0; i < s.e.at("owned_slots").get<int>(); i++)
  {
    std::vector<double> D(kRows * kRows);
    for (std::size_t a = 0; a < kRows; a++)
    {
      for (std::size_t b = 0; b < kRows; b++)
      {
        for (std::size_t m = 0; m < kRows; m++)
        {
          D[a * kRows + b] +=
              1e-17 * (1 + (3 * a + 5 * m + i) % 7) * (1 + (3 * b + 5 * m + i) % 7);
        }
        D[a * kRows + b] += (a == b) ? 4e-17 : 0.0;
      }
    }
    SetCellForm(s, i, D);
    const std::string slot = "_s" + std::to_string(i);
    s.members["VR" + slot] = npy::Float64Array({1}, {10.0});
    s.members["VC" + slot] = npy::Float64Array({1}, {10.001});
    std::vector<double> VM(dim, 1.0), MR(dim, 1.0);
    MR[0] += 0.05;
    s.members["VM" + slot] = npy::Float64Array({dim}, VM);
    s.members["MR" + slot] = npy::Float64Array({dim}, MR);
  }
  SetEnergies(s);
  if (section)
  {
    s.members["DM0_s0"] = s.members.at("D_s0");
    s.members["DM1_s0"] = s.members.at("D_s0");
  }
  return s;
}

// What the reader makes of it: the arrays taken (after R3), then R12.
StoredCell Judge(const Synthetic &s)
{
  auto cell = TakeCellArrays(s.e, s.members);
  JudgeStoredCell(s.e, s.c0, s.c1, cell);
  return cell;
}

}  // namespace

TEST_CASE("IdentificationV2 cell read: the states and each cause of R12 by its plant",
          "[identificationv2][Serial]")
{
  const auto word = [](const Synthetic &s) { return CellStateWord(Judge(s)); };
  const auto times = [](Synthetic &s, const std::string &name, std::size_t at, double f)
  {
    auto v = Values(s, name);
    v[at] *= f;
    SetValues(s, name, v);
  };
  for (const bool section : {false, true})
  {
    auto s = MakeSynthetic(section);
    const auto read = Judge(s);
    CHECK(CellStateWord(read) == "D-READ");
    REQUIRE(read.sub_slots.size() == (section ? 1u : 2u));
    CHECK(read.sub_slots[0].D == Values(s, "D_s0"));
    CHECK(read.EC[1] == Values(s, "EC")[1]);
    CHECK(read.DM0.size() == (section ? kRows * kRows : 0u));
  }
  auto s = MakeSynthetic();
  auto v1 = s.e;  // a version-1 entry: no cell, D-ABSENT
  v1["entry_version"] = 1;
  v1.erase("cell");
  auto cell = TakeCellArrays(v1, {});
  JudgeStoredCell(v1, s.c0, s.c1, cell);
  CHECK(CellStateWord(cell) == "D-ABSENT");
  CHECK(cell.detail == "entry_version 1");
  SECTION("cell null: D-ABSENT; gate G-CELL: D-REFUSED G-CELL, nothing held")
  {
    s.e["cell"] = nullptr;
    CHECK(word(s) == "D-ABSENT");
    s = MakeSynthetic();
    s.e["cell"]["gate"] = "G-CELL";
    auto taken = TakeCellArrays(s.e, s.members);
    CHECK(taken.sub_slots.empty());
    JudgeStoredCell(s.e, s.c0, s.c1, taken);
    CHECK(CellStateWord(taken) == "D-REFUSED G-CELL");
  }
  SECTION("IDENTITY: D's symmetry, a cross term, a check energy, the moments' symmetry")
  {
    times(s, "D_s1", 1, 1.0 + 1e-6);  // D[0, 1] alone
    CHECK(word(s) == "D-REFUSED IDENTITY");
    s = MakeSynthetic();
    times(s, "DX_s0", kRows + 2, 1.0 + 1e-6);
    CHECK(word(s) == "D-REFUSED IDENTITY");
    s = MakeSynthetic();
    times(s, "DC_s1", 0, 1.0 + 1e-6);
    const auto refused = Judge(s);
    CHECK(CellStateWord(refused) == "D-REFUSED IDENTITY");
    CHECK(refused.detail == "owned sub-slot 1");
    CHECK(refused.sub_slots.empty());  // handed on only in D-READ
    s = MakeSynthetic(true);
    times(s, "DM1_s0", 2, 1.0 + 1e-6);
    CHECK(word(s) == "D-REFUSED IDENTITY");
    CHECK(Judge(s).detail == "the stamp or the moments");
  }
  SECTION("PSD: an indefinite D with its checks made from it")
  {
    auto D = Values(s, "D_s0");
    for (std::size_t a = 0; a < kRows; a++)
    {
      D[a * kRows + a] -= (a == 3) ? 1e-13 : 0.0;  // a negative diagonal entry
    }
    SetCellForm(s, 0, D);
    SetEnergies(s);
    CHECK(word(s) == "D-REFUSED PSD");
  }
}

TEST_CASE("IdentificationV2 cell read: SHARE, LEVEL and CELL by their plants and bars",
          "[identificationv2][Serial]")
{
  auto s = MakeSynthetic();
  const auto word = [](const Synthetic &t) { return CellStateWord(Judge(t)); };
  const auto set = [](Synthetic &t, const std::string &name, std::size_t at, double x)
  {
    auto v = Values(t, name);
    v[at] = x;
    SetValues(t, name, v);
  };
  const double DC0 = Values(s, "DC_s0")[0], DC1 = Values(s, "DC_s1")[0];
  SECTION("SHARE: a cell's share above 1; THE EXACT SUM above EC; at EC exactly it holds")
  {
    set(s, "EC", 0, std::max(DC0, DC1));  // each share at most 1: only the sum fails
    CHECK(word(s) == "D-REFUSED SHARE");
    CHECK(Judge(s).detail == "the sum over the owned sub-slots");
    set(s, "EC", 0, DC0 + DC1);  // the sum exactly EC (summed as the reader sums)
    set(s, "DB_s0", 0, 0.0);
    set(s, "DB_s1", 0, 0.0);
    CHECK(word(s) == "D-READ");
    set(s, "EC", 0, 0.5 * std::min(DC0, DC1));  // both shares above 1: the first named
    CHECK(Judge(s).detail == "owned sub-slot 0");
  }
  SECTION("LEVEL: DB above 1e-3 EC by one unit in the last place, DB negative, levels")
  {
    const double EC0 = Values(s, "EC")[0], bar = 1e-3 * EC0;
    set(s, "DB_s1", 0, bar);
    CHECK(word(s) == "D-READ");
    set(s, "DB_s1", 0, std::nextafter(bar, 1.0));
    CHECK(word(s) == "D-REFUSED LEVEL");
    s = MakeSynthetic();
    set(s, "DB_s0", 1, -1e-30);
    CHECK(word(s) == "D-REFUSED LEVEL");
    s = MakeSynthetic();
    s.e["cell"]["levels"] = {2, 4};
    CHECK(word(s) == "D-REFUSED LEVEL");
    CHECK(Judge(s).detail == "the stamp or the moments");
  }
  SECTION("CELL: the volume, the reference, the centroid, the stamp's words and R_um")
  {
    set(s, "VC_s1", 0, 10.1);  // 1 percent
    CHECK(word(s) == "D-REFUSED CELL");
    s = MakeSynthetic();
    set(s, "VR_s0", 0, 0.0);
    CHECK(word(s) == "D-REFUSED CELL");
    s = MakeSynthetic();
    set(s, "VM_s0", 0, 1.5);  // 0.45 um from MR
    CHECK(word(s) == "D-REFUSED CELL");
    for (const char *key : {"rule", "subdivision"})
    {
      s = MakeSynthetic();
      s.e["cell"][key] = "another";
      CHECK(word(s) == "D-REFUSED CELL");
    }
    s = MakeSynthetic();
    s.e["cell"]["R_um"] = std::nextafter(1.9, 2.0);  // bit for bit
    CHECK(word(s) == "D-REFUSED CELL");
  }
  SECTION("THE FIXED ORDER: the first failing cause, over every sub-slot, names the state")
  {
    set(s, "VC_s0", 0, 10.1);  // CELL in sub-slot 0
    set(s, "DB_s0", 0, -1.0);  // LEVEL in sub-slot 0
    CHECK(word(s) == "D-REFUSED LEVEL");
    set(s, "EC", 1, 0.0);  // SHARE (every sub-slot)
    CHECK(word(s) == "D-REFUSED SHARE");
    auto D = Values(s, "D_s0");
    D[kRows * kRows - 1] = -1e-13;
    SetCellForm(s, 0, D);  // PSD in sub-slot 0
    CHECK(word(s) == "D-REFUSED PSD");
    auto D1 = Values(s, "D_s1");
    D1[1] *= 1.0 + 1e-6;
    SetValues(s, "D_s1", D1);  // IDENTITY in sub-slot 1
    CHECK(word(s) == "D-REFUSED IDENTITY");
    s.e["cell"]["gate"] = "G-CELL";  // the gate before every check
    CHECK(word(s) == "D-REFUSED G-CELL");
  }
}

TEST_CASE("IdentificationV2 cell read: the F8 member set and its shapes",
          "[identificationv2][Serial]")
{
  auto s = MakeSynthetic();
  std::vector<std::string> names = {"X", "T", "group", "sheet", "V"};
  AppendCellMemberNames(s.e, names);
  const std::vector<std::string> want = {
      "X",     "T",     "group", "sheet", "V",     "D_s0", "DC_s0", "DX_s0",
      "DB_s0", "VC_s0", "VM_s0", "VR_s0", "MR_s0", "D_s1", "DC_s1", "DX_s1",
      "DB_s1", "VC_s1", "VM_s1", "VR_s1", "MR_s1", "EC"};
  CHECK(names == want);
  for (const auto &[key, value] : {std::pair<std::string, json>{"gate", "G-CELL"},
                                   {"state", "NOT-BUILT"},
                                   {"cell", nullptr}})
  {  // with gate G-CELL, cell null or no response held: none (MEMBER-EXTRA)
    auto e = s.e;
    (key == "gate" ? e["cell"][key] : e[key]) = value;
    std::vector<std::string> none;
    AppendCellMemberNames(e, none);
    CHECK(none.empty());
  }
  std::vector<std::string> moments = {"M0_s0_SA"};  // a section entry built for a box
  AppendCellMemberNames(MakeSynthetic(true).e, moments);
  CHECK(moments.size() == 1 + 8 + 1 + 2);
  CHECK(moments.back() == "DM1_s0");
  using Shape = std::vector<std::int64_t>;
  CHECK(CellMemberShape("D_s3", 7, 3) == Shape{7, 7});
  CHECK(CellMemberShape("DM0_s0", 7, 2) == Shape{7, 7});
  CHECK(CellMemberShape("DX_s0", 7, 3) == Shape{2, 7});
  CHECK(CellMemberShape("DC_s1", 7, 3) == Shape{2});
  CHECK(CellMemberShape("EC", 7, 3) == Shape{2});
  CHECK(CellMemberShape("VR_s0", 7, 3) == Shape{1});
  CHECK(CellMemberShape("MR_s0", 7, 2) == Shape{2});
  CHECK(CellMemberShape("VM_s0", 7, 3) == Shape{3});
  for (const char *other : {"Q_s0_SA", "QC_s0_MA", "seg_s0", "sheet", "s", "C", "M0_s0_SA"})
  {
    CHECK(!CellMemberShape(other, 7, 3));
  }
}

namespace
{

std::string FileText(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  REQUIRE(in);
  return std::string((std::istreambuf_iterator<char>(in)),
                     std::istreambuf_iterator<char>());
}

void WriteText(const fs::path &path, const std::string &text)
{
  WriteOutputFile(path, [&](std::ostream &out) { out.write(text.data(), text.size()); });
}

// A copy in `dir` of the store reader's test store (test-identificationv2field.cpp's: a
// test library, all builds version 1) with the entry.json of its first build of kind `kind`
// edited, the index row's sha256 re-made (a plant, not the writer's). Returns its name.
std::string PlantEntry(const fs::path &dir, const std::string &kind,
                       const std::function<void(json &, const fs::path &)> &edit)
{
  const fs::path from =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
  fs::copy(from, dir, fs::copy_options::recursive);
  auto index = json::parse(FileText(dir / "process-library.json"));
  for (const char *list : {"Entries3D", "Sections"})
  {
    for (auto &row : index.at(list))
    {
      const fs::path build = dir / row.at("name").get<std::string>();
      auto e = json::parse(FileText(build / "entry.json"));
      if (e.at("kind") != kind && e.at("state") != kind)
      {
        continue;
      }
      edit(e, build);
      WriteText(build / "entry.json", e.dump(1));
      row["entry_json_sha256"] = Sha256Hex(e.dump(1));
      WriteText(dir / "process-library.json", index.dump(1));
      return row.at("name");
    }
  }
  FAIL("no build of kind " << kind);
  return "";
}

StoreReadOptions DeveloperRead()
{
  StoreReadOptions options;
  options.developer = true;  // a test library (TEST-LIBRARY)
  options.check_npz_sha256 = true;
  return options;
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 cell read: JUNCTION-GAP and X1's empty form, version 1",
                 "[identificationv2][Serial]")
{
  const auto options = DeveloperRead();
  const auto store = temp_dir / "store";
  const auto flags = [](const json &f)
  { return [f](json &e, const fs::path &) { e["flags"] = f; }; };
  SECTION("every version-1 build read is D-ABSENT, its responses held, no flag")
  {
    fs::copy(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store", store,
             fs::copy_options::recursive);
    const auto index = ReadStoreIndex(store, options);
    const auto words = ReadCellStateWords(store, options);
    CHECK(words.size() == index.rows.size());
    for (const auto &row : index.rows)
    {
      const auto build = ReadStoredBuild(store, index, row, false, options);
      REQUIRE(!build.refusal);
      CHECK(words.at(row.name) == "D-ABSENT");
      CHECK(build.cell.detail == "entry_version 1");
      CHECK(!build.junction_gap);
      CHECK(build.stored.responses.size() ==
            (row.state == "BUILT" ? 3 * build.entry.at("slots").get<std::size_t>() : 0u));
    }
  }
  SECTION("a 3D entry flagged JUNCTION-GAP is read (SCH-R53) and the flag handed on")
  {
    const auto name =
        PlantEntry(store, "window-plain", flags(json::array({"JUNCTION-GAP"})));
    const auto index = ReadStoreIndex(store, options);
    for (const auto &row : index.rows)
    {
      const auto build = ReadStoredBuild(store, index, row, false, options);
      REQUIRE(!build.refusal);
      CHECK(build.junction_gap == (row.name == name));
    }
    CHECK(ReadCellStateWords(store, options).at(name) == "D-ABSENT");
    auto json_only = options;  // the JSON-only read hands the flag on and judges no cell
    json_only.json_only = true;
    for (const auto &row : index.rows)
    {
      const auto build = ReadStoredBuild(store, index, row, false, json_only);
      CHECK(build.junction_gap == (row.name == name));
      CHECK(build.cell.state == CellState::kNotJudged);
    }
  }
  for (const auto &[kind, f] :
       {std::pair<std::string, json>{"section", json::array({"JUNCTION-GAP"})},
        {"window-plain", json::array({"NARROW-GAP"})},
        {"window-plain", json::array({"JUNCTION-GAP", "JUNCTION-GAP"})},
        {"window-plain", json::array({"CLIPPED-BOX"})}})
  {
    DYNAMIC_SECTION("flags " << f.dump() << " on a " << kind << ": FIELD-TYPE")
    {
      const auto name = PlantEntry(store, kind, flags(f));
      CHECK(ReadStoreWords(store, options).at(name) == "REFUSED FIELD-TYPE");
    }
  }
  SECTION("X1's empty form (no box, no archive, slots 0 / 0): read; holding a level LEVELS")
  {
    for (const auto &[levels, word] : {std::pair<json, std::string>{json::array(), "READ"},
                                       {json::array({0.5}), "REFUSED LEVELS"}})
    {
      fs::remove_all(store);
      const auto name =
          PlantEntry(store, "NOT-BUILT",
                     [levels](json &e, const fs::path &build)
                     {
                       fs::remove(build / "entry.npz");
                       e["npz_sha256"] = nullptr;
                       e["box"] = {{"lo", json::array()}, {"hi", json::array()}};
                       e["slots"] = 0;
                       e["owned_slots"] = 0;
                       e["limit"]["levels_um"] = levels;
                     });
      CHECK(ReadStoreWords(store, options).at(name) == word);
    }
  }
}

// A version-2 section entry through the whole read (draft 7e; its JSON level, the version,
// ModeCount and ONE-COUNT, is lane idv2-p6b's): the test store's first section made version
// 2 (K_cause ONE-COUNT, the index's ModeCount its K 80): cell null is D-ABSENT and the
// builders' gate G-CELL D-REFUSED G-CELL, each with the entry READ and its surface
// responses equal to the unplanted read's (F8 (6): a D state never refuses an entry); a
// stamp of gate PASS names F8's members, which this archive lacks (R3: MEMBER-MISSING).
TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 cell read: a version-2 entry's D states through the store",
    "[identificationv2][Serial]")
{
  const auto options = DeveloperRead();
  const auto store = temp_dir / "store";
  const auto plant = [&store](const std::string &kind, const json &cell)
  {
    fs::remove_all(store);
    const auto name = PlantEntry(store, kind,
                                 [&cell](json &e, const fs::path &)
                                 {
                                   e["entry_version"] = 2;
                                   e["K_cause"] = "ONE-COUNT";
                                   e["cell"] = cell;
                                 });
    auto index = json::parse(FileText(store / "process-library.json"));
    index["ModeCount"] = 80;
    WriteText(store / "process-library.json", index.dump(1));
    return name;
  };
  const auto read = [&options](const fs::path &dir, const std::string &name)
  {
    const auto index = ReadStoreIndex(dir, options);
    REQUIRE(!index.refusal);
    const auto row = std::find_if(index.rows.begin(), index.rows.end(),
                                  [&name](const auto &r) { return r.name == name; });
    REQUIRE(row != index.rows.end());
    return ReadStoredBuild(dir, index, *row, false, options);
  };
  const auto same_responses = [](const StoredBuild &a, const StoredBuild &b)
  {
    const auto &x = a.stored.responses, &y = b.stored.responses;
    bool same = !x.empty() && x.size() == y.size();
    for (std::size_t i = 0; same && i < x.size(); i++)
    {
      same = x[i].slot == y[i].slot && x[i].type == y[i].type && x[i].Q == y[i].Q &&
             x[i].check_energy == y[i].check_energy;
    }
    return same;
  };
  json stamp = {{"rule", "I7-O1"},
                {"R_um", 1.9},
                {"levels", {2, 3}},
                {"quadrature", "mfem-tet-order6-24pt"},
                {"subdivision", "red, shortest-diagonal, ties lexicographic"},
                {"routine_version", "synthetic"},
                {"gate", "G-CELL"}};
  const auto fixture = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
  SECTION("cell null: READ, D-ABSENT, the responses as before")
  {
    const auto name = plant("section", nullptr);
    const auto build = read(store, name);
    REQUIRE(!build.refusal);
    CHECK(CellStateWord(build.cell) == "D-ABSENT");
    CHECK(build.cell.detail == "entry_version 2, cell null");
    CHECK(same_responses(build, read(fixture, name)));
    CHECK(ReadStoreWords(store, options).at(name) == "READ");
  }
  SECTION("the builders' gate G-CELL: READ, D-REFUSED G-CELL, no array, the responses kept")
  {
    const auto name = plant("section", stamp);
    const auto build = read(store, name);
    REQUIRE(!build.refusal);
    CHECK(CellStateWord(build.cell) == "D-REFUSED G-CELL");
    CHECK(build.cell.sub_slots.empty());
    CHECK(same_responses(build, read(fixture, name)));
    CHECK(ReadStoreWords(store, options).at(name) == "READ");
    CHECK(ReadCellStateWords(store, options).at(name) == "D-REFUSED G-CELL");
  }
  SECTION("gate PASS without F8's members: MEMBER-MISSING (R3, an entry refusal)")
  {
    stamp["gate"] = "PASS";
    const auto name = plant("section", stamp);
    CHECK(ReadStoreWords(store, options).at(name) == "REFUSED MEMBER-MISSING");
  }
  SECTION("a stamp in a NOT-BUILT entry: FIELD-TYPE (F8 (3): an object only when BUILT)")
  {
    const auto name = plant("NOT-BUILT", stamp);
    CHECK(ReadStoreWords(store, options).at(name) == "REFUSED FIELD-TYPE");
  }
}

namespace
{

std::string RawBytes(const std::vector<double> &v)
{
  return std::string(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(double));
}

// The F8 arrays a D-READ build hands on, by member name, as their bytes (numpy's tobytes).
std::map<std::string, std::string> CellArrayBytes(const StoredCell &cell)
{
  std::map<std::string, std::string> out;
  for (std::size_t i = 0; i < cell.sub_slots.size(); i++)
  {
    const std::string slot = "_s" + std::to_string(i);
    const auto &s = cell.sub_slots[i];
    out["D" + slot] = RawBytes(s.D);
    out["DX" + slot] = RawBytes(s.DX);
    out["VM" + slot] = RawBytes(s.VM);
    out["MR" + slot] = RawBytes(s.MR);
    out["DC" + slot] = RawBytes({s.DC[0], s.DC[1]});
    out["DB" + slot] = RawBytes({s.DB[0], s.DB[1]});
    out["VC" + slot] = RawBytes({s.VC});
    out["VR" + slot] = RawBytes({s.VR});
  }
  out["EC"] = RawBytes({cell.EC[0], cell.EC[1]});
  if (!cell.DM0.empty())
  {
    out["DM0_s0"] = RawBytes(cell.DM0);
    out["DM1_s0"] = RawBytes(cell.DM1);
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 cell read: the lane's battery against the tool of record",
          "[identificationv2][Serial][Parallel]")
{
  // PALACE_IDV2_P7R_BATTERY = lane idv2-p7r's batteries, one directory or several joined by
  // ':' (its bin/p7r_battery.py and p7r_damage.py: stores made by the tool of record
  // through the schema lane's round cases, the version-1 stores of the tree and the lanes,
  // and damaged files of seeds), a directory a case: store/; reference.json, the tool's
  // words and EXPECT, them with the rulings applied (listed in it: the Python tools' own
  // checks, the far-face anchor of P7M-R22); cells.json, the tool's R12 state of each build
  // it reads and the sha256 of its F8 arrays. Every rank reads every case; the words must
  // equal EXPECT, the states and arrays the tool's, and every rank's words the root's.
  // Skipped without it.
  const char *dir = std::getenv("PALACE_IDV2_P7R_BATTERY");
  if (!dir)
  {
    SKIP("PALACE_IDV2_P7R_BATTERY is not set");
  }
  StoreReadOptions options = DeveloperRead();
  std::vector<fs::path> cases;
  for (std::string dirs = dir; !dirs.empty();)  // one directory, or several joined by ':'
  {
    const auto colon = dirs.find(':');
    for (const auto &item : fs::directory_iterator(dirs.substr(0, colon)))
    {
      if (fs::exists(item.path() / "reference.json"))
      {
        cases.push_back(item.path());
      }
    }
    dirs = (colon == std::string::npos) ? "" : dirs.substr(colon + 1);
  }
  std::sort(cases.begin(), cases.end());
  std::size_t equal = 0, states = 0, states_equal = 0, arrays = 0, arrays_equal = 0,
              excepted = 0;
  std::string all_words;
  for (const auto &c : cases)
  {
    const auto reference = json::parse(FileText(c / "reference.json"));
    const auto tool_cells = json::parse(FileText(c / "cells.json"));
    bool same = true;
    for (const auto &[run, key] : {std::pair{StoreRunKind::kElectrostatic, ""},
                                   {StoreRunKind::kMaxwell, "_maxwell"}})
    {
      options.run = run;
      json mine(ReadStoreWords(c / "store", options));
      const json mine_cells(ReadCellStateWords(c / "store", options));
      auto expect = reference.at(std::string("expect") + key);
      CAPTURE(c.string(), key, reference.at("fault").get<std::string>());
      for (const auto &item : reference.at(std::string("expect") + key).items())
      {  // a build EXPECT leaves null: excepted by ruling P7-R65 (listed), both words
         // printed
        if (item.value().is_null())
        {
          std::printf(
              "P7R-BATTERY EXCEPTED %s%s %s | tool %s | product %s\n",
              c.filename().string().c_str(), key, item.key().c_str(),
              reference.at(std::string("words") + key).at(item.key()).dump().c_str(),
              mine.value(item.key(), json()).dump().c_str());
          excepted++;
          for (auto *words : {&mine, &expect})
          {
            words->erase(item.key());
            words->erase("fact " + item.key());
          }
        }
      }
      CHECK(mine == expect);
      same = same && mine == expect;
      json names = mine;
      names.update(expect);
      for (const auto &item : names.items())
      {  // each word that differs, named
        const std::string name = item.key();
        if (mine.value(name, json()) != expect.value(name, json()))
        {
          std::printf("P7R-BATTERY WORD %s%s %s | tool %s | product %s\n",
                      c.filename().string().c_str(), key, name.c_str(),
                      expect.value(name, json()).dump().c_str(),
                      mine.value(name, json()).dump().c_str());
        }
      }
      for (const auto &[name, tool] : tool_cells.at(std::string("cells") + key).items())
      {
        if (expect.value(name, "") != "READ")
        {
          continue;  // a build the product reads otherwise by a ruling (listed)
        }
        states++;
        const bool state_same =
            mine_cells.value(name, "") == tool.at("state").get<std::string>();
        CAPTURE(name, tool.at("state").get<std::string>(), mine_cells.value(name, ""));
        CHECK(state_same);
        states_equal += state_same;
        same = same && state_same;
      }
      all_words += mine.dump() + mine_cells.dump();
    }
    if (!same)
    {
      std::printf("P7R-BATTERY DIFFERS %s | %s\n", c.filename().string().c_str(),
                  reference.at("fault").get<std::string>().substr(0, 200).c_str());
    }
    equal += same;
    options.run = StoreRunKind::kElectrostatic;
    const auto index = ReadStoreIndex(c / "store", options);
    for (const auto &row : index.refusal ? std::vector<StoreIndexRow>{} : index.rows)
    {  // every F8 array of every build D-READ, bit for bit
      const auto build = ReadStoredBuild(c / "store", index, row, false, options);
      if (build.refusal || build.cell.state != CellState::kRead ||
          !tool_cells.at("cells").contains(row.name))
      {
        continue;
      }
      const auto got = CellArrayBytes(build.cell);
      const auto &want = tool_cells.at("cells").at(row.name).at("arrays");
      arrays += want.size();
      CHECK(got.size() == want.size());
      for (const auto &[name, digest] : want.items())
      {
        const bool bits =
            got.count(name) && Sha256Hex(got.at(name)) == digest.get<std::string>();
        CHECK(bits);
        arrays_equal += bits;
      }
    }
  }
  std::printf(
      "P7R-BATTERY-SUMMARY rank %d: %zu of %zu cases equal; cell states %zu of %zu; "
      "F8 arrays %zu of %zu bit for bit; %zu readings excepted by P7-R65\n",
      Mpi::Rank(Mpi::World()), equal, cases.size(), states_equal, states, arrays_equal,
      arrays, excepted);
  CHECK(!cases.empty());
  std::string digest = Sha256Hex(all_words),
              root = digest;  // every rank's words the root's
  MPI_Bcast(root.data(), static_cast<int>(root.size()), MPI_CHAR, 0, Mpi::World());
  CHECK(digest == root);
}
