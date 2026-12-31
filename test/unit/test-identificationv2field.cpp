// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commits p7-3 and p7-4d: the store reader of the
// application of stored responses (design note 2.3, 2.4; ruling P7-R3; the shared schema
// page of record, SCHEMA.md draft 7c2, decision 2509) and the binary64 developer dump
// (MAJOR-3). The test stores test/data/identificationv2/p7/store/ and store-product/ were
// written by the schema lane's reference tool of record of page 7c2 with the rule version
// moved (tools/schema2-r9b-19i.py.txt, sha256 4dd4aed6...; ruling RV-R2) through
// test/identificationv2/p7store/make_store.py (store-MANIFEST.tsv): a
// TEST library of round 6's O4 window w0003, O4 cut w0001 (two owned sub-slots), S7 window
// w0017 (three groups) and the section rep002-F as BUILT, WALL and NOT-BUILT; a PRODUCT
// library of a 3D representative REP (a stand-in problem record), an entry BOX built for a
// box under it, a section SEC and an OBLIQUE section entry SBOX built for a box under SEC.
// Every planted fault is a copy of one build written again here, its archive STORED with
// its CRC-32 made and both sha256 made again, so that only the planted check can refuse it.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "identificationv2checkedentriestesting.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "surfaceresponse-fixtures.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputfile.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

using Arrays = std::map<std::string, npy::NpyArray>;

// Whether a read of this kind refuses a wall with an unanchored component (the reader's one
// constant, rulings P7-R31, BR-R15): every expectation below follows it.
bool Refuses(StoreRunKind run)
{
  return std::find(kUnanchoredRefusedRuns.begin(), kUnanchoredRefusedRuns.end(), run) !=
         kUnanchoredRefusedRuns.end();
}

fs::path StoreDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
}

// The product library of the fixture (make_store.py): REP, BOX, SEC, SBOX.
fs::path ProductStoreDir()
{
  return StoreDir().parent_path() / "store-product";
}

std::string Bytes(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  REQUIRE(in);
  return std::string((std::istreambuf_iterator<char>(in)),
                     std::istreambuf_iterator<char>());
}

void WriteBytes(const fs::path &path, const std::string &bytes)
{
  fs::create_directories(path.parent_path());
  WriteOutputFile(path, [&](std::ostream &out) { out.write(bytes.data(), bytes.size()); });
}

// ZIP's CRC-32 (the reflected polynomial 0xEDB88320), bit by bit.
std::uint32_t Crc32(const std::string &bytes)
{
  std::uint32_t crc = 0xFFFFFFFFu;
  for (const unsigned char b : bytes)
  {
    crc ^= b;
    for (int k = 0; k < 8; k++)
    {
      crc = (crc >> 1) ^ (0xEDB88320u & (0u - (crc & 1u)));
    }
  }
  return crc ^ 0xFFFFFFFFu;
}

// One archive member as the test writes it: its name ('.npy' kept), its bytes and its ZIP
// method (0 stored; 8: one raw deflate stream of stored blocks, a member any inflater
// reads).
struct Member
{
  std::string name, file;
  int method = 0;
};

void Little(std::string &out, std::uint64_t value, int bytes)
{
  for (int i = 0; i < bytes; i++)
  {
    out.push_back(static_cast<char>((value >> (8 * i)) & 0xFF));
  }
}

std::string DeflateStoredBlocks(const std::string &data)
{
  std::string out;
  std::size_t at = 0;
  do
  {
    const std::size_t n = std::min<std::size_t>(65535, data.size() - at);
    out.push_back((at + n == data.size()) ? 1 : 0);  // BFINAL, BTYPE 00
    Little(out, n, 2);
    Little(out, 0xFFFF ^ n, 2);
    out.append(data, at, n);
    at += n;
  } while (at < data.size());
  return out;
}

// A ZIP archive of the members in their order: local headers and data, the central
// directory, the end record (no ZIP64), every CRC-32 made.
std::string ZipArchive(const std::vector<Member> &members)
{
  std::string out, directory;
  for (const auto &m : members)
  {
    const std::string packed = (m.method == 8) ? DeflateStoredBlocks(m.file) : m.file;
    std::string common;  // version, flags, method, time, date, CRC, sizes, name, extra
    for (const std::uint64_t v : {20, 0})
    {
      Little(common, v, 2);
    }
    Little(common, m.method, 2);
    Little(common, 0, 2);
    Little(common, 0x21, 2);
    Little(common, Crc32(m.file), 4);
    Little(common, packed.size(), 4);
    Little(common, m.file.size(), 4);
    Little(common, m.name.size(), 2);
    Little(common, 0, 2);
    Little(directory, 0x02014b50, 4);
    Little(directory, 20, 2);
    directory += common;
    Little(directory, 0, 6);  // comment, disk, internal attributes
    Little(directory, 0, 4);  // external attributes
    Little(directory, out.size(), 4);
    directory += m.name;
    Little(out, 0x04034b50, 4);
    out += common + m.name + packed;
  }
  const std::size_t start = out.size();
  out += directory;
  Little(out, 0x06054b50, 4);
  Little(out, 0, 4);
  Little(out, members.size(), 2);
  Little(out, members.size(), 2);
  Little(out, directory.size(), 4);
  Little(out, start, 4);
  Little(out, 0, 2);
  return out;
}

// A build of the test library copied alone into a new store: the index (its lists holding
// the build's row alone), entry.json and the archive's members in their stored order. The
// store is written by WritePlanted, after the plant.
struct Planted
{
  fs::path store;
  json index, row, entry;
  std::vector<Member> members;
  bool section = false;
  std::string archive;         // written as the archive as it is, when not empty
  bool keep_json_sha = false;  // the index keeps the unplanted entry.json's sha256
  bool keep_npz_sha = false;   // entry.json keeps the unplanted archive's sha256
  bool list_twice = false;  // the index lists the build twice (its row made, then copied)
  std::function<void(std::string &)> text;  // an edit of entry.json's text (a NaN)
};

// The fixture's builds by role: of the test library "window" (O4 w0003), "cut" (O4 cut
// w0001: two owned sub-slots), "win3" (S7 win w0017: three groups), "section", "wall",
// "not-built"; of the product library "rep" (REP), "box" (BOX, its parent REP copied and
// listed beside it), "sec" (SEC), "sbox" (SBOX, its parent SEC likewise).
Planted CopyBuild(const fs::path &root, const std::string &role)
{
  const bool product = role == "rep" || role == "box" || role == "sec" || role == "sbox";
  const fs::path dir = product ? ProductStoreDir() : StoreDir();
  const auto index = json::parse(Bytes(dir / "process-library.json"));
  for (const char *list : {"Entries3D", "Sections"})
  {
    for (const auto &row : index.at(list))
    {
      const auto entry =
          json::parse(Bytes(dir / row.at("name").get<std::string>() / "entry.json"));
      const std::string kind = entry.at("kind"), state = entry.at("state");
      const bool box = !entry.at("box_of").is_null();
      const bool match =
          (role == "window" && kind == "window-plain" && entry.at("groups").size() == 1) ||
          (role == "cut" && kind == "corner-unrecorded" && entry.at("owned_slots") == 2) ||
          (role == "win3" && kind == "window-plain" && entry.at("groups").size() == 3) ||
          (role == "section" && kind == "section" && state == "BUILT") ||
          (role == "wall" && state == "WALL") ||
          (role == "not-built" && state == "NOT-BUILT") ||
          (product && (role == "rep" || role == "sec") == !box &&
           (role == "rep" || role == "box") == (kind != "section"));
      if (!match)
      {
        continue;
      }
      Planted p{root / role, index, row, entry, {}, std::string(list) == "Sections"};
      p.index["Entries3D"] = p.section ? json::array() : json::array({row});
      p.index["Sections"] = p.section ? json::array({row}) : json::array();
      if (box)  // the parent listed and stored beside it (I4)
      {
        const std::string parent = entry.at("box_of").at("parent");
        for (const auto &r : index.at(list))
        {
          if (r.at("name") == parent)
          {
            p.index[list].push_back(r);
          }
        }
        fs::create_directories(p.store / parent);
        fs::copy(dir / parent, p.store / parent, fs::copy_options::recursive);
      }
      for (const auto &m :
           npy::ReadNpzMembers(dir / row.at("name").get<std::string>() / "entry.npz"))
      {
        p.members.push_back({m.name, m.file, 0});
      }
      return p;
    }
  }
  FAIL("no build of role " << role);
  return {};
}

Member &Find(Planted &p, const std::string &array)
{
  const auto it = std::find_if(p.members.begin(), p.members.end(),
                               [&](const Member &m) { return m.name == array + ".npy"; });
  REQUIRE(it != p.members.end());
  return *it;
}

npy::NpyArray Get(Planted &p, const std::string &array)
{
  return npy::ParseNpy(Find(p, array).file);
}

void Put(Planted &p, const std::string &array, const npy::NpyArray &a)
{
  Find(p, array).file = npy::FormatNpy(a);
}

// A typed array of the given values and shape ('<f8', '<i4' or '|u1').
template <typename T>
npy::NpyArray Typed(const char *descr, std::vector<std::size_t> shape,
                    const std::vector<T> &values)
{
  npy::NpyArray a{descr, false, std::move(shape),
                  std::string(values.size() * sizeof(T), 0)};
  if (!values.empty())
  {
    std::memcpy(a.data.data(), values.data(), a.data.size());
  }
  return a;
}

// Write the planted store: the archive from the members (or p.archive as it is), entry.json
// with the archive's sha256, the index with the entry's sha256 (or, p.keep_json_sha, the
// unplanted one's).
void WritePlanted(Planted &p)
{
  const fs::path dir = p.store / p.row.at("name").get<std::string>();
  const std::string npz = p.archive.empty() ? ZipArchive(p.members) : p.archive;
  if (!p.entry.at("npz_sha256").is_null())
  {
    WriteBytes(dir / "entry.npz", npz);
    p.entry["npz_sha256"] =
        p.keep_npz_sha ? p.entry.at("npz_sha256").get<std::string>() : Sha256Hex(npz);
  }
  std::string text = p.entry.dump(1);
  if (p.text)
  {
    p.text(text);
  }
  WriteBytes(dir / "entry.json", text);
  auto &row = p.index.at(p.section ? "Sections" : "Entries3D")[0];  // the planted row first
  row["entry_json_sha256"] =
      p.keep_json_sha ? p.row.at("entry_json_sha256").get<std::string>() : Sha256Hex(text);
  if (p.list_twice)
  {
    p.index.at(p.section ? "Sections" : "Entries3D").push_back(row);
  }
  WriteBytes(p.store / "process-library.json", p.index.dump(1));
}

// The words of a store as the review battery reads them (rv_faults.py): "READ", the
// refusals of its builds and keys joined, or the index's refusal.
std::string Word(const fs::path &store, const StoreReadOptions &options)
{
  const auto words = ReadStoreWords(store, options);
  if (words.count("index"))
  {
    return words.at("index") + " (index)";
  }
  std::string refused;
  for (const auto &[name, word] : words)
  {
    refused += (word == "READ") ? "" : (refused.empty() ? "" : "; ") + word;
  }
  return refused.empty() ? "READ" : refused;
}

}  // namespace

TEST_CASE("IdentificationV2 store: the test library is read by every check of the page",
          "[identificationv2][Serial]")
{
  // The six builds READ with "Developer": true, as the reference reader reads them
  // (MANIFEST.tsv); the Test flag refuses the library without it, by name (SCH-R16).
  StoreReadOptions options;
  CHECK(Word(StoreDir(), options) == "REFUSED TEST-LIBRARY (index)");
  options.developer = true;
  const auto words = ReadStoreWords(StoreDir(), options);
  CHECK(words.size() == 6);
  for (const auto &[name, word] : words)
  {
    CAPTURE(name);
    CHECK(word == "READ");
  }
  options.check_npz_sha256 = true;
  CHECK(Word(StoreDir(), options) == "READ");
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  CHECK(index.test);
  CHECK(index.matching_radius == 1.9);
  CHECK(index.rows.size() == 6);
  CHECK(index.key_refusals.empty());
  std::map<std::string, int> states;
  for (const auto &row : index.rows)
  {
    CAPTURE(row.name);
    const auto build = ReadStoredBuild(StoreDir(), index, row, false, options);
    REQUIRE(!build.refusal);
    REQUIRE(build.has_arrays);
    CHECK(build.prepared.accepted);
    CHECK(build.prepared.check.empty());
    const bool built = row.state == "BUILT";
    const std::size_t slots = built ? build.entry.at("slots").get<std::size_t>() : 0;
    CHECK(build.stored.responses.size() == 3 * slots);
    CHECK(build.stored.wall_dimension == (row.family == "3D" ? 2 : 1));
    CHECK(build.prepared.mode_row.size() == 80);
    states[row.family + " " + row.state]++;
  }
  CHECK(states == std::map<std::string, int>{{"3D BUILT", 3},
                                             {"SECTION BUILT", 1},
                                             {"SECTION NOT-BUILT", 1},
                                             {"SECTION WALL", 1}});
}

namespace
{

template <typename T>
std::string RawBytes(const std::vector<T> &values)
{
  std::string bytes(values.size() * sizeof(T), '\0');
  if (!values.empty())
  {
    std::memcpy(bytes.data(), values.data(), bytes.size());
  }
  return bytes;
}

// Each array of a read build as the reader holds it, by the page's name (F2), in the bytes
// of its stored dtype: what the reference reader's arrays are compared with. A section's s
// and w are not held (records of the build, never read by P7: F2's reader column).
std::map<std::string, std::string> HeldArrays(const StoredBuild &b)
{
  const auto &s = b.stored;
  std::map<std::string, std::string> held;
  const std::vector<std::int32_t> group(s.group.begin(), s.group.end());
  held["group"] = RawBytes(group);
  const std::size_t n = s.group.size(), lifts = (s.groups - 1) * n;
  if (s.wall_dimension == 1)
  {
    held["xy"] = RawBytes(s.X);
    held["L"] = RawBytes(std::vector<double>(s.rows.begin(), s.rows.begin() + lifts));
    held["Z"] = RawBytes(std::vector<double>(s.rows.begin() + lifts, s.rows.end()));
  }
  else
  {
    held["X"] = RawBytes(s.X);
    held["T"] = RawBytes(std::vector<std::int32_t>(s.cells.begin(), s.cells.end()));
    held["sheet"] = RawBytes(b.sheet);
    held["V"] = RawBytes(s.rows);
  }
  for (std::size_t r = 0; r < s.responses.size(); r++)
  {
    const std::string cell =
        "s" + std::to_string(s.responses[r].slot) + "_" + s.responses[r].type;
    held["Q_" + cell] = RawBytes(s.responses[r].Q);
    if (r < b.check_energies.size())
    {
      held["QC_" + cell] = RawBytes(
          std::vector<double>(b.check_energies[r].begin(), b.check_energies[r].end()));
    }
  }
  if (!s.check_combination.empty())
  {
    auto C = s.check_combination;
    C.insert(C.end(), b.check2_combination.begin(), b.check2_combination.end());
    held["C"] = RawBytes(C);
  }
  for (std::size_t i = 0; i < b.segments.size(); i++)
  {
    held["seg_s" + std::to_string(i)] = RawBytes(b.segments[i]);
  }
  return held;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 store: the arrays read equal the reference reader's bit for bit",
    "[identificationv2][Serial]")
{
  // store-arrays.json: per store and build, the sha256 of each array the reference reader
  // (tools/schema2.py read_build) returns, its C-order bytes (make_store.py). Every array
  // the reader holds equals it; the ones it reads and does not hold (QX: R3 only, page F2;
  // the moments of a box entry: R9's SYMMETRY; a section's s and w: records) equal it as
  // palace::npy reads them from the archive.
  const auto digests = json::parse(Bytes(StoreDir().parent_path() / "store-arrays.json"));
  StoreReadOptions options;
  options.developer = true;
  std::size_t compared = 0, unheld = 0;
  for (const auto &dir : {StoreDir(), ProductStoreDir()})
  {
    const auto index = ReadStoreIndex(dir, options);
    REQUIRE(!index.refusal);
    for (const auto &row : index.rows)
    {
      CAPTURE(row.name);
      const auto build = ReadStoredBuild(dir, index, row, false, options);
      REQUIRE(!build.refusal);
      const auto held = HeldArrays(build);
      const auto &want = digests.at(dir.filename().string()).at(row.name);
      std::map<std::string, std::string> stored;  // the archive's arrays by palace::npy
      for (const auto &m : npy::ReadNpzMembers(dir / row.name / "entry.npz"))
      {
        stored[m.name.substr(0, m.name.size() - 4)] = npy::ParseNpy(m.file).data;
      }
      CHECK(stored.size() == want.size());
      for (const auto &[name, digest] : want.items())
      {
        CAPTURE(name);
        CHECK(Sha256Hex(stored.at(name)) == digest.get<std::string>());
        const bool read_only = name.starts_with("QX_s") || name.starts_with("M0_s") ||
                               name.starts_with("M1_s") ||
                               (row.family == "SECTION" && (name == "s" || name == "w"));
        CHECK(held.count(name) == !read_only);
        if (held.count(name))
        {
          CHECK(Sha256Hex(held.at(name)) == digest.get<std::string>());
        }
        (read_only ? unheld : compared)++;
      }
    }
  }
  CHECK(compared == 19 + 19 + 26 + 11 + 4 + 4 + 19 + 19 + 11 + 11);
  CHECK(unheld == 6 + 6 + 9 + 5 + 2 + 2 + 6 + 6 + 5 + 11);
}

namespace
{

// One planted fault: what it is, the build it is planted on, the word wanted (the page's
// name of the first check that must refuse it, as the reference reader names it; or READ
// for a control), the plant.
struct Plant
{
  std::string what, role, want;
  std::function<void(Planted &)> plant;
};

// A float array of the planted build, edited in place by `edit` (flat, C order).
void EditF(Planted &p, const std::string &array,
           const std::function<void(std::vector<double> &)> &edit)
{
  auto a = Get(p, array);
  auto values = npy::Float64Values(a);
  edit(values);
  Put(p, array, Typed("<f8", a.shape, values));
}

void EditI(Planted &p, const std::string &array,
           const std::function<void(std::vector<std::int32_t> &)> &edit)
{
  auto a = Get(p, array);
  auto values = npy::Int32Values(a);
  edit(values);
  Put(p, array, Typed("<i4", a.shape, values));
}

// The first vertex of the planted build whose group is g (or the first free one, g = -1).
std::size_t VertexOfGroup(Planted &p, int g)
{
  const auto group = npy::Int32Values(Get(p, "group"));
  const auto it = std::find(group.begin(), group.end(), g);
  REQUIRE(it != group.end());
  return it - group.begin();
}

// Drafts 7 to 7c2 (page B, I4, X1): the rank, the substrate side, a port field, the
// problem record and its frames, the K record's domain, a BUILT section's convergence
// record.
std::vector<Plant> RecordPlants()
{
  const auto frame0 = [](Planted &p) -> json & { return p.entry["problem"]["frames"][0]; };
  return {{"rank a boolean", "window", "FIELD-TYPE",
           [](Planted &p) { p.entry["rank"] = true; }},
          {"rank 1.5", "window", "FIELD-TYPE", [](Planted &p) { p.entry["rank"] = 1.5; }},
          {"rank missing", "section", "FIELD-MISSING",
           [](Planted &p) { p.entry.erase("rank"); }},
          {"substrate_side 0", "window", "FIELD-TYPE",
           [](Planted &p) { p.entry["substrate_side"] = 0; }},
          {"a port field (decision 2493)", "rep", "FIELD-EXTRA",
           [](Planted &p) { p.entry["junction_ports"] = json::array(); }},
          {"a 3D entry without its problem field", "rep", "FIELD-MISSING",
           [](Planted &p) { p.entry.erase("problem"); }},
          {"the problem with members", "rep", "FIELD-EXTRA",
           [](Planted &p) { p.entry["problem"]["members"] = json::array(); }},
          {"problem.K_grow an integer", "rep", "FIELD-TYPE",
           [](Planted &p) { p.entry["problem"]["K_grow"] = 0; }},
          {"a reading that is not an object", "rep", "FIELD-TYPE",
           [](Planted &p) { p.entry["problem"]["readings"][0] = 1.0; }},
          {"a frame with a field z", "rep", "FIELD-EXTRA",
           [frame0](Planted &p) { frame0(p)["z"] = 0.0; }},
          {"a frame's M of an integer entry", "rep", "FIELD-TYPE",
           [frame0](Planted &p) { frame0(p)["M"] = {{1, 0.0}, {0.0, 1.0}}; }},
          {"a frame's M not orthonormal (1 + 1e-9)", "rep", "FIELD-TYPE",
           [frame0](Planted &p) { frame0(p)["M"] = {{1.0 + 1e-9, 0.0}, {0.0, 1.0}}; }},
          {"a frame's M not canonical (1e-13)", "rep", "FIELD-TYPE",
           [frame0](Planted &p) { frame0(p)["M"] = {{1.0, 1e-13}, {0.0, 1.0}}; }},
          {"a frame's O -0.0", "rep", "FIELD-TYPE",
           [frame0](Planted &p) { frame0(p)["O"] = {-0.0, 0.0}; }},
          {"one frame fewer than the readings", "rep", "FIELD-TYPE",
           [](Planted &p) { p.entry["problem"]["frames"].erase(1); }},
          {"the K record 160 with NONE", "rep", "FIELD-TYPE",
           [](Planted &p) { p.entry["problem"]["K"] = 160; }},
          {"a BUILT section not converted without its convergence", "sec", "FIELD-TYPE",
           [](Planted &p) { p.entry["convergence"] = nullptr; }},
          {"control: a BUILT 3D entry without its convergence (its reason in records/)",
           "rep", "READ",
           [](Planted &p) { REQUIRE(p.entry.at("convergence").is_null()); }}};
}

// R10 (B, T1, T2; P6-R28): the stored K's domain, K-RECORD, T2's metal_definition, the rank
// against its row.
std::vector<Plant> KRecordPlants()
{
  return {{"K 80 with K_cause UNDECIDED", "window", "STAMP",
           [](Planted &p) { p.entry["K_cause"] = "UNDECIDED"; }},
          {"the record's K 160, UNDECIDED, above the stored 80", "rep", "K-RECORD",
           [](Planted &p)
           {
             p.entry["problem"]["K"] = 160;
             p.entry["problem"]["K_cause"] = "UNDECIDED";
           }},
          {"a product entry without its problem record", "rep", "K-RECORD",
           [](Planted &p) { p.entry["problem"] = nullptr; }},
          {"a product section whose record holds no K", "sec", "K-RECORD",
           [](Planted &p) { p.entry["smp"].erase("K"); }},
          {"a product section whose record's K_grow is an integer", "sec", "K-RECORD",
           [](Planted &p) { p.entry["smp"]["K_grow"] = 0; }},
          {"recorded without metal_definition (T2)", "window", "STAMP-CLASS",
           [](Planted &p) { p.entry["recorded"].erase("metal_definition"); }},
          {"the row's rank not the entry's (3D)", "window", "LISTING",
           [](Planted &p) { p.index["Entries3D"][0]["rank"] = 99; }},
          {"the row's rank not the entry's (a section)", "section", "LISTING",
           [](Planted &p) { p.index["Sections"][0]["rank"] = nullptr; }}};
}

// X1, X2, B (SCH-R45, R46): the NOT-BUILT forms, their levels, box and slots from
// entry.json alone, with or without entry.npz; OWNERSHIP.
std::vector<Plant> NotBuiltPlants()
{
  const auto bare = [](Planted &p) { p.entry["npz_sha256"] = nullptr; };  // no entry.npz
  const auto empty = [bare](Planted &p)
  {  // X1's empty form: no box, no archive, 0 / 0
    bare(p);
    p.entry["box"] = {{"lo", json::array()}, {"hi", json::array()}};
    p.entry["limit"]["levels_um"] = json::array();
    p.entry["groups"] = p.entry["rep_conductors"] = json::array();
    p.entry["slots"] = p.entry["owned_slots"] = 0;
    p.entry["not_built"]["end_words"] = json::object();
  };
  const auto slots = [](Planted &p, int n, int o)
  {
    p.entry["slots"] = n;
    p.entry["owned_slots"] = o;
  };
  const auto nb3d = [bare](Planted &p)
  {  // the window as a 3D NOT-BUILT (cause LEG), no archive
    bare(p);
    p.entry["state"] = p.index["Entries3D"][0]["state"] = "NOT-BUILT";
    p.entry["not_built"] = {{"cause", "LEG"},
                            {"chain", {"r:LIMIT"}},
                            {"end_words", {{"r", "LIMIT"}}},
                            {"node_h", 0.0}};
  };
  return {{"an empty box on a BUILT build", "window", "FIELD-TYPE", [](Planted &p)
           { p.entry["box"] = {{"lo", json::array()}, {"hi", json::array()}}; }},
          {"an empty box on a NOT-BUILT holding its basis", "not-built", "FIELD-TYPE",
           [](Planted &p)
           { p.entry["box"] = {{"lo", json::array()}, {"hi", json::array()}}; }},
          {"lo [] with hi of two, no archive", "not-built", "FIELD-TYPE",
           [bare](Planted &p) { bare(p), p.entry["box"]["lo"] = json::array(); }},
          {"control: the empty form", "not-built", "READ", empty},
          {"the empty form at slots 1 / 1", "not-built", "SLOTS",
           [empty, slots](Planted &p) { empty(p), slots(p, 1, 1); }},
          {"control: the mesher-refusal form (a box, no archive, no level)", "not-built",
           "READ",
           [bare](Planted &p) { bare(p), p.entry["limit"]["levels_um"] = json::array(); }},
          {"control: OWNERSHIP at 0 / 0, no archive", "not-built", "READ",
           [bare, slots](Planted &p)
           { bare(p), slots(p, 0, 0), p.entry["not_built"]["cause"] = "OWNERSHIP"; }},
          {"OWNERSHIP at S1's 1 / 1", "not-built", "SLOTS",
           [bare](Planted &p) { bare(p), p.entry["not_built"]["cause"] = "OWNERSHIP"; }},
          {"a NOT-BUILT at 2 / 1", "not-built", "SLOTS",
           [slots](Planted &p) { slots(p, 2, 1); }},
          {"a NOT-BUILT at 2 / 1, no archive", "not-built", "SLOTS",
           [bare, slots](Planted &p) { bare(p), slots(p, 2, 1); }},
          {"control: a NOT-BUILT at 0 / 0 holding its basis", "not-built", "READ",
           [slots](Planted &p) { slots(p, 0, 0); }},
          {"control: a NOT-BUILT with no level", "not-built", "READ",
           [](Planted &p) { p.entry["limit"]["levels_um"] = json::array(); }},
          {"control: a product NOT-BUILT of the empty form (no level, not converted)",
           "sec", "READ",
           [empty](Planted &p)
           {
             p.entry["state"] = p.index["Sections"][0]["state"] = "NOT-BUILT";
             p.entry["not_built"] = {{"cause", "LEG"},
                                     {"chain", {"r:LIMIT"}},
                                     {"end_words", {{"r", "LIMIT"}}},
                                     {"node_h", 0.0}};
             p.entry["convergence"] = nullptr;
             empty(p);
           }},
          {"a BUILT product section with no level", "sec", "LEVELS",
           [](Planted &p) { p.entry["limit"]["levels_um"] = json::array(); }},
          {"not_built.cause GAP-BAND (a chain word)", "not-built", "FIELD-TYPE",
           [](Planted &p) { p.entry["not_built"]["cause"] = "GAP-BAND"; }},
          {"control: a 3D NOT-BUILT at S1's 2 / 1, no archive", "window", "READ", nb3d},
          {"a 3D NOT-BUILT at 1 / 0, no archive (S1: an owned slot)", "window", "SLOTS",
           [nb3d, slots](Planted &p) { nb3d(p), slots(p, 1, 0); }}};
}

// F2, R3, N6, G6, R9 (drafts 7 to 7c2): QX (R3 only), a section's C and QC, the moments of
// an OBLIQUE section entry built for a box, TOPOLOGY, a group with FAR-FACE contacts only.
std::vector<Plant> MemberPlants()
{
  const auto drop = [](Planted &p, const std::string &array)
  { std::erase_if(p.members, [&](const Member &m) { return m.name == array + ".npy"; }); };
  return {
      {"QX_s0_SA missing", "window", "MEMBER-MISSING",
       [drop](Planted &p) { drop(p, "QX_s0_SA"); }},
      {"QX_s0_MS of three rows", "window", "SHAPE",
       [](Planted &p)
       {
         auto a = Get(p, "QX_s0_MS");
         auto v = npy::Float64Values(a);
         v.insert(v.end(), v.begin(), v.begin() + a.shape[1]);
         Put(p, "QX_s0_MS", Typed("<f8", {3, a.shape[1]}, v));
       }},
      {"a NaN in QX_s0_MA", "window", "NONFINITE",
       [](Planted &p) { EditF(p, "QX_s0_MA", [](auto &v) { v[1] = std::nan(""); }); }},
      {"a section without C", "section", "MEMBER-MISSING",
       [drop](Planted &p) { drop(p, "C"); }},
      {"a section's CHECK energy off by 1e-6 (QC_s0_MS[0])", "section", "CHECK",
       [](Planted &p) { EditF(p, "QC_s0_MS", [](auto &v) { v[0] *= 1.0 + 1e-6; }); }},
      {"a section's CHECK2 energy off by 1e-6 (QC_s0_SA[1])", "section", "CHECK",
       [](Planted &p) { EditF(p, "QC_s0_SA", [](auto &v) { v[1] *= 1.0 + 1e-6; }); }},
      {"M0_s0_SA missing in an OBLIQUE box entry", "sbox", "MEMBER-MISSING",
       [drop](Planted &p) { drop(p, "M0_s0_SA"); }},
      {"a moment in a section not built for a box", "sec", "MEMBER-EXTRA", [](Planted &p)
       { p.members.push_back({"M0_s0_SA.npy", Find(p, "Q_s0_SA").file, 0}); }},
      {"M1_s0_MS asymmetric by 1e-9 of its largest", "sbox", "SYMMETRY",
       [](Planted &p)
       {
         EditF(p, "M1_s0_MS",
               [](auto &q)
               {
                 const double big =
                     std::abs(*std::max_element(q.begin(), q.end(), [](double a, double b)
                                                { return std::abs(a) < std::abs(b); }));
                 q[1] += 1e-9 * big;
               });
       }},
      {"a triangle repeated (N6)", "window", "TOPOLOGY",
       [](Planted &p)
       {
         auto a = Get(p, "T");
         auto t = npy::Int32Values(a);
         t.insert(t.end(), t.begin(), t.begin() + 3);
         Put(p, "T", Typed("<i4", {a.shape[0] + 1, 3}, t));
       }},
      {"a group with FAR-FACE contacts only (G6)", "win3", "NO-SHEET-CONTACT",
       [](Planted &p)
       {
         const auto group = npy::Int32Values(Get(p, "group"));
         auto a = Get(p, "sheet");
         auto sheet = npy::UInt8Values(a);
         for (std::size_t v = 0; v < group.size(); v++)
         {
           sheet[v] = (group[v] == 2) ? 2 : sheet[v];
         }
         Put(p, "sheet", Typed("|u1", a.shape, sheet));
       }}};
}

// I4, R11 (SCH-R33, R36, R37): an entry built for a box (its parent, its region against the
// model box) and the rank; KEY is the Python tools' alone (SCH-R31): never refused here.
std::vector<Plant> BoxPlants()
{
  const auto region = [](Planted &p) -> json & { return p.entry["box_of"]["region"]; };
  const auto box = [](Planted &p, const char *side, int i)
  { return p.entry["box"][side][i].get<double>(); };
  const auto ranked = [](Planted &p, const json &rank)
  {
    p.entry["rank"] = rank;
    for (auto &row : p.index[p.section ? "Sections" : "Entries3D"])
    {
      row["rank"] = (row["name"] == p.row["name"]) ? rank : row["rank"];
    }
  };
  return {{"a 3D region without M", "box", "FIELD-MISSING",
           [region](Planted &p) { region(p).erase("M"); }},
          {"box_of without declared", "box", "FIELD-MISSING",
           [](Planted &p) { p.entry["box_of"].erase("declared"); }},
          {"a section region inside 0", "sbox", "FIELD-TYPE",
           [region](Planted &p) { region(p)["inside"] = 0; }},
          {"a section region cut ACROSS", "sbox", "FIELD-TYPE",
           [region](Planted &p) { region(p)["cut"] = "ACROSS"; }},
          {"a parent not listed", "box", "BOX",
           [](Planted &p) { p.entry["box_of"]["parent"] = "3d/none/b0001"; }},
          {"a parent not served (a product library)", "box", "REFUSED BOX; REFUSED SERVED",
           [](Planted &p) { p.index["Entries3D"][1]["served"] = false; }},
          {"a 3D region beside the model box in x", "box", "BOX",
           [region, box](Planted &p)
           {
             region(p)["lo"][0] = box(p, "hi", 0) + 1.0;
             region(p)["hi"][0] = box(p, "hi", 0) + 2.0;
           }},
          {"a 3D region above the model box", "box", "BOX",
           [region, box](Planted &p)
           {
             region(p)["lo"][2] = box(p, "hi", 2) + 1.0;
             region(p)["hi"][2] = box(p, "hi", 2) + 2.0;
           }},
          {"a 3D region touching the model box in z (half-open)", "box", "BOX",
           [region, box](Planted &p)
           {
             region(p)["lo"][2] = box(p, "hi", 2);
             region(p)["hi"][2] = box(p, "hi", 2) + 1.0;
           }},
          {"a 3D region holding the whole model box", "box", "BOX",
           [region, box](Planted &p)
           {
             for (int i = 0; i < 3; i++)
             {
               region(p)["lo"][i] = box(p, "lo", i) - 1.0;
               region(p)["hi"][i] = box(p, "hi", i) + 1.0;
             }
           }},
          {"a 3D region of M not orthonormal (1 + 1e-9)", "box", "BOX",
           [region](Planted &p) { region(p)["M"] = {{1.0 + 1e-9, 0.0}, {0.0, 1.0}}; }},
          {"a section interval beyond the 2D box", "sbox", "BOX",
           [region, box](Planted &p) { region(p)["interval"][1] = box(p, "hi", 0) + 1.0; }},
          {"an OBLIQUE interval of one point", "sbox", "BOX",
           [region](Planted &p) { region(p)["interval"][1] = region(p)["interval"][0]; }},
          {"control: an OBLIQUE interval from the 2D box's lo x (closed)", "sbox", "READ",
           [region, box](Planted &p) { region(p)["interval"][0] = box(p, "lo", 0); }},
          {"a z range beside the 2D box's y range", "sbox", "BOX", [region, box](Planted &p)
           { region(p)["z"] = {box(p, "hi", 1) + 1.0, box(p, "hi", 1) + 2.0}; }},
          {"control: a z range meeting the y range", "sbox", "READ",
           [region, box](Planted &p)
           { region(p)["z"] = {box(p, "lo", 1), box(p, "hi", 1)}; }},
          {"an entry built for a box with a rank", "box", "RANK",
           [ranked](Planted &p) { ranked(p, 5); }},
          {"a product entry not built for a box without a rank", "rep", "RANK",
           [ranked](Planted &p) { ranked(p, nullptr); }},
          {"control: a key not its problem's digest (KEY: the Python tools)", "rep", "READ",
           [](Planted &p)
           { p.entry["key"] = p.index["Entries3D"][0]["key"] = std::string(64, '0'); }}};
}

// Review MINOR-5 (ruling P7-R45): the rank (entry and index row) and the substrate side are
// held as 64-bit integers, compared as written; an integer beyond FIELD-TYPE.
std::vector<Plant> WideIntegerPlants()
{
  const auto ranked = [](Planted &p, const char *entry, const char *row)
  {
    p.entry["rank"] = json::parse(entry);
    p.index["Entries3D"][0]["rank"] = json::parse(row);
  };
  return {{"control: a rank 2^32 + 1 in the entry and its row", "rep", "READ",
           [ranked](Planted &p) { ranked(p, "4294967297", "4294967297"); }},
          {"a rank 2^63 in the entry and its row", "rep", "REFUSED FIELD-TYPE (index)",
           [ranked](Planted &p)
           { ranked(p, "9223372036854775808", "9223372036854775808"); }},
          {"an entry's rank 2^63, its row 11", "rep", "FIELD-TYPE",
           [ranked](Planted &p) { ranked(p, "9223372036854775808", "11"); }},
          {"substrate_side 2^64 - 1 (no wrap to -1)", "window", "FIELD-TYPE", [](Planted &p)
           { p.entry["substrate_side"] = json::parse("18446744073709551615"); }}};
}

// R1: entry.json's fields, their nested objects and enumerations, the levels, the pairing.
std::vector<Plant> EntryJsonPlants()
{
  const json leg = {{"cause", "LEG"},
                    {"chain", {"r:LIMIT"}},
                    {"end_words", {{"r", "LIMIT"}}},
                    {"node_h", 0.0}};
  return {
      {"entry_version 3", "window", "VERSION",
       [](Planted &p) { p.entry["entry_version"] = 3; }},
      {"K_cause missing", "window", "FIELD-MISSING",
       [](Planted &p) { p.entry.erase("K_cause"); }},
      {"a field the page does not name", "window", "FIELD-EXTRA",
       [](Planted &p) { p.entry["model"] = "w0003"; }},
      {"K as a string", "window", "FIELD-TYPE", [](Planted &p) { p.entry["K"] = "80"; }},
      {"frame.z0 an integer", "window", "FIELD-TYPE",
       [](Planted &p) { p.entry["frame"]["z0"] = 0; }},
      {"a NaN in entry.json (frame.z0)", "window", "FIELD-TYPE",
       [](Planted &p)
       {
         p.entry["frame"]["z0"] = "nan-here";
         p.text = [](std::string &t) { t.replace(t.find("\"nan-here\""), 10, "NaN"); };
       }},
      {"a group kind LEAD", "section", "FIELD-TYPE",
       [](Planted &p) { p.entry["groups"][0]["kind"] = "LEAD"; }},
      {"a WALL entry with not_built filled", "wall", "FIELD-TYPE",
       [leg](Planted &p) { p.entry["not_built"] = leg; }},
      {"a NOT-BUILT entry with not_built null", "not-built", "FIELD-TYPE",
       [](Planted &p) { p.entry["not_built"] = nullptr; }},
      {"not_built.cause MESHER", "not-built", "FIELD-TYPE",
       [](Planted &p) { p.entry["not_built"]["cause"] = "MESHER"; }},
      {"a level of zero", "section", "LEVELS",
       [](Planted &p) { p.entry["limit"]["levels_um"] = {0.002, 0.0}; }},
      {"levels increasing", "section", "LEVELS",
       [](Planted &p) { p.entry["limit"]["levels_um"] = {0.001, 0.002}; }},
      {"levels equal", "section", "LEVELS",
       [](Planted &p) { p.entry["limit"]["levels_um"] = {0.002, 0.002}; }},
      {"levels [] in an entry not converted", "window", "LEVELS",
       [](Planted &p) { p.entry["converted_from"] = nullptr; }},
      {"a level as a string", "section", "FIELD-TYPE",
       [](Planted &p) { p.entry["limit"]["levels_um"] = {"0.002", 0.001}; }},
      {"npz_sha256 null on a BUILT build", "window", "FIELD-TYPE",
       [](Planted &p) { p.entry["npz_sha256"] = nullptr; }},
      {"a 3D box of two corners", "window", "FIELD-TYPE",
       [](Planted &p) { p.entry["box"]["lo"].erase(2); }},
      {"family 3d", "window", "FIELD-TYPE", [](Planted &p) { p.entry["family"] = "3d"; }}};
}

// R2, R3: the two sha256, the archive's form, its members, their headers.
std::vector<Plant> ArchivePlants()
{
  const auto npy2 = [](const std::string &file)
  {  // the same array as NPY format 2.0: a 4-byte header length
    const std::size_t length = static_cast<unsigned char>(file[8]) +
                               256 * static_cast<unsigned char>(file[9]);
    std::string out = "\x93NUMPY\x02";
    out.push_back('\0');
    Little(out, length, 4);
    return out + file.substr(10);
  };
  return {
      {"entry.json changed after the index", "window", "JSON-SHA",
       [](Planted &p)
       {
         p.entry["created_utc"] = "2026-12-02T00:00:00Z";
         p.keep_json_sha = true;
       }},
      {"the archive changed after entry.json", "window", "NPZ-SHA",
       [](Planted &p) { p.keep_npz_sha = true; }},
      {"a truncated archive (half)", "window", "ZIP",
       [](Planted &p)
       {
         p.archive = ZipArchive(p.members);
         p.archive.resize(p.archive.size() / 2);
       }},
      {"a ZIP64 end record", "window", "ZIP",
       [](Planted &p)
       {
         p.archive = ZipArchive(p.members);
         p.archive.insert(p.archive.size() - 22, std::string("PK\x06\x07", 4) + std::string(16, '\0'));
       }},
      {"a member's byte changed (its CRC-32)", "window", "CRC",
       [](Planted &p)
       {  // a byte inside V's data: past every member before it and V's own headers
         std::size_t at = 0;
         for (std::size_t m = 0; p.members[m].name != "V.npy"; m++)
         {
           at += 30 + p.members[m].name.size() + p.members[m].file.size();
         }
         p.archive = ZipArchive(p.members);
         p.archive[at + 30 + 5 + 1000] ^= 0x01;
       }},
      {"a deflated member (V)", "window", "DEFLATED", [](Planted &p) { Find(p, "V").method = 8; }},
      {"a member missing (seg_s0)", "cut", "MEMBER-MISSING",
       [](Planted &p) { std::erase_if(p.members, [](const Member &m) { return m.name == "seg_s0.npy"; }); }},
      {"an offline member (kind)", "window", "MEMBER-EXTRA",
       [](Planted &p) { p.members.push_back({"kind.npy", p.members[0].file, 0}); }},
      {"a repeated member (two X.npy)", "window", "MEMBER-EXTRA",
       [](Planted &p) { p.members.push_back(Find(p, "X")); }},
      {"X stored as 'X' (no .npy)", "window", "MEMBER-MISSING",
       [](Planted &p) { Find(p, "X").name = "X"; }},
      {"a stray member 'V' beside V.npy", "window", "MEMBER-EXTRA",
       [](Planted &p) { p.members.push_back({"V", Find(p, "V").file, 0}); }},
      {"NPY format 2.0 (X)", "window", "NPY-FORMAT",
       [npy2](Planted &p) { Find(p, "X").file = npy2(Find(p, "X").file); }},
      {"T as <i8", "window", "DTYPE",
       [](Planted &p)
       {
         const auto T = npy::Int32Values(Get(p, "T"));
         Put(p, "T", Typed("<i8", Get(p, "T").shape, std::vector<std::int64_t>(T.begin(), T.end())));
       }},
      {"V big-endian (>f8)", "window", "DTYPE",
       [](Planted &p)
       {
         auto a = Get(p, "V");
         a.descr = ">f8";
         Put(p, "V", a);
       }},
      {"X in Fortran order", "window", "ORDER",
       [](Planted &p)
       {
         auto a = Get(p, "X");
         a.fortran_order = true;
         Put(p, "X", a);
       }}};
}

// The offsets of a member's local header and of its central-directory entry in
// ZipArchive(p.members) (no extra field; every member stored, as the fixture's).
std::pair<std::size_t, std::size_t> ZipOffsets(const Planted &p, const std::string &member)
{
  std::size_t local = 0, central = 0, at_local = 0, at_central = 0, found = 0;
  for (const auto &m : p.members)
  {
    found += (m.name == member);
    at_local = (m.name == member) ? local : at_local;
    at_central = (m.name == member) ? central : at_central;
    local += 30 + m.name.size() + m.file.size();
    central += 46 + m.name.size();
  }
  REQUIRE(found == 1);
  return {at_local, local + at_central};
}

// MINOR-2 / 3 of the review (rulings P7-R45, P7-R46): a local header not its central
// entry's (H1 its name, H2 T's entry pointing at X's local header, H3 its extra length, H4
// its signature) is CRC, as the reference tool (zipfile's local checks); the local METHOD
// is not compared (the central one is read, as the tool reads it): READ.
std::vector<Plant> LocalHeaderPlants()
{
  using Patch = std::function<void(Planted &, std::string &)>;
  const auto patched = [](Patch patch)
  {
    return [patch](Planted &p)
    {
      p.archive = ZipArchive(p.members);
      patch(p, p.archive);
    };
  };
  const auto t = [](Planted &p) { return ZipOffsets(p, "T.npy"); };
  return {{"H1 T's local name not its central entry's", "window", "CRC",
           patched([t](Planted &p, std::string &a) { a[t(p).first + 30] = 'U'; })},
          {"H2 T's central entry at X's local header", "window", "CRC",
           patched(
               [t](Planted &p, std::string &a)
               {
                 const std::size_t at = t(p).second + 42, x = ZipOffsets(p, "X.npy").first;
                 for (int i = 0; i < 4; i++)
                 {
                   a[at + i] = static_cast<char>((x >> (8 * i)) & 0xFF);
                 }
               })},
          {"H3 T's local extra length 4", "window", "CRC",
           patched([t](Planted &p, std::string &a) { a[t(p).first + 28] = 4; })},
          {"H4 T's local signature broken", "window", "CRC",
           patched([t](Planted &p, std::string &a) { a[t(p).first] ^= 0x01; })},
          {"control: T's local method 8, its central 0 (stored)", "window", "READ",
           patched([t](Planted &p, std::string &a) { a[t(p).first + 8] = 8; })}};
}

// R3's shapes and values, R4, R5.
std::vector<Plant> ArrayPlants()
{
  return {
      {"Z transposed (n, K)", "section", "SHAPE",
       [](Planted &p)
       {
         const auto a = Get(p, "Z");
         const std::size_t K = a.shape[0], n = a.shape[1];
         const auto Z = npy::Float64Values(a);
         std::vector<double> t(Z.size());
         for (std::size_t i = 0; i < K * n; i++)
         {
           t[(i % n) * K + i / n] = Z[i];
         }
         Put(p, "Z", Typed("<f8", {n, K}, t));
       }},
      {"w a 0-d array", "section", "SHAPE",
       [](Planted &p) { Put(p, "w", Typed("<f8", {}, std::vector<double>{1.0})); }},
      {"a check array inside Q (rows + 2)", "window", "CHECK-IN-Q",
       [](Planted &p)
       {
         const auto Q = npy::Float64Values(Get(p, "Q_s0_SA"));
         const std::size_t R = Get(p, "Q_s0_SA").shape[0], B = R + 2;
         std::vector<double> big(B * B, 0.0);
         for (std::size_t i = 0; i < R * R; i++)
         {
           big[(i / R + 2) * B + i % R + 2] = Q[i];
         }
         Put(p, "Q_s0_SA", Typed("<f8", {B, B}, big));
       }},
      {"a NaN in Q_s0_MA", "window", "NONFINITE",
       [](Planted &p) { EditF(p, "Q_s0_MA", [](auto &q) { q[0] = std::nan(""); }); }},
      {"-0.0 in X", "window", "ZERO", [](Planted &p)
       { EditF(p, "X", [](auto &x) { *std::find(x.begin() + 2, x.end(), 0.0) = -0.0; }); }},
      {"-0.0 in seg_s0", "window", "ZERO",
       [](Planted &p)
       {
         EditF(p, "seg_s0", [](auto &s) { *std::find(s.begin(), s.end(), 0.0) = -0.0; });
       }},
      {"-0.0 in a box corner (lo z)", "window", "ZERO",
       [](Planted &p) { p.entry["box"]["lo"][2] = -0.0; }},
      {"a frame entry 6.1e-17 (not canonical)", "window", "ZERO",
       [](Planted &p) { p.entry["frame"]["M"][0][1] = 6.123233995736766e-17; }},
      {"det M = -1 with mirror false", "window", "FRAME",
       [](Planted &p) { p.entry["frame"]["M"] = {{0.0, 1.0}, {1.0, 0.0}}; }},
      {"M of one row", "window", "FRAME",
       [](Planted &p) { p.entry["frame"]["M"] = {{1.0, 0.0}}; }},
      {"a contact of group 5 (G 1)", "window", "INDEX",
       [](Planted &p) { EditI(p, "group", [&](auto &g) { g[VertexOfGroup(p, 0)] = 5; }); }},
      {"a triangle naming vertex n", "window", "INDEX",
       [](Planted &p)
       {
         const auto n = static_cast<std::int32_t>(Get(p, "X").shape[0]);
         EditI(p, "T", [n](auto &t) { t[0] = n; });
       }},
      {"a free vertex flagged SHEET", "window", "SHEET",
       [](Planted &p)
       {
         auto a = Get(p, "sheet");
         a.data[VertexOfGroup(p, -1)] = 1;
         Put(p, "sheet", a);
       }},
      {"a contact's sheet flag 3", "window", "SHEET",
       [](Planted &p)
       {
         auto a = Get(p, "sheet");
         a.data[VertexOfGroup(p, 0)] = 3;
         Put(p, "sheet", a);
       }},
      {"a triangle of zero area", "window", "DEGENERATE",
       [](Planted &p) { EditI(p, "T", [](auto &t) { t[2] = t[0]; }); }},
      {"GROUND numbered 1 (section)", "section", "GROUPS",
       [](Planted &p)
       {
         p.entry["groups"][0]["kind"] = "OWN";
         p.entry["groups"][1]["kind"] = "GROUND";
       }},
      {"groups numbered 0, 2", "section", "GROUPS",
       [](Planted &p) { p.entry["groups"][1]["group"] = 2; }}};
}

// A second group on the one-group window (the reference's pad_group): groups[1] OTHER, its
// lift the first basis row (0 on every vertex, to be set by the caller), every Q and C
// padded with a zero row and column first: the responses and CHECK unchanged.
void AddSecondGroup(Planted &p)
{
  REQUIRE(p.entry.at("groups").size() == 1);
  p.entry["groups"].push_back(
      {{"group", 1}, {"kind", "OTHER"}, {"served", false}, {"sheets", {0}}});
  p.entry["rep_conductors"].push_back(json::array());
  const auto pad = [&](const std::string &name, bool rows)
  {
    const auto a = Get(p, name);
    const auto v = npy::Float64Values(a);
    const std::size_t m = a.shape[0], n = a.shape[1], M = rows ? m + 1 : m;
    std::vector<double> out(M * (n + 1), 0.0);
    for (std::size_t i = 0; i < m; i++)
    {
      for (std::size_t j = 0; j < n; j++)
      {
        out[(i + (rows ? 1 : 0)) * (n + 1) + j + 1] = v[i * n + j];
      }
    }
    Put(p, name, Typed("<f8", {M, n + 1}, out));
  };
  for (auto &m : p.members)
  {
    const std::string name = m.name.substr(0, m.name.size() - 4);
    if (name.starts_with("Q_s") || name == "C" || name.starts_with("QX_s"))
    {
      pad(name, name.starts_with("Q_s"));
    }
  }
  const auto V = Get(p, "V");
  auto values = npy::Float64Values(V);
  values.insert(values.begin(), V.shape[1], 0.0);
  Put(p, "V", Typed("<f8", {V.shape[0] + 1, V.shape[1]}, values));
}

// R6 to R9.
std::vector<Plant> BasisPlants()
{
  return {{"a triangle wound inward", "window", "NORMAL-INWARD",
           [](Planted &p) { EditI(p, "T", [](auto &t) { std::swap(t[1], t[2]); }); }},
          {"a section wound clockwise (knots reversed)", "section", "NORMAL-INWARD",
           [](Planted &p)
           {
             const std::size_t n = Get(p, "xy").shape[0];
             const auto turn = [n](std::size_t k) { return (k == 0) ? 0 : n - k; };
             EditF(p, "xy",
                   [&](auto &xy)
                   {
                     const auto old = xy;
                     for (std::size_t k = 0; k < n; k++)
                     {
                       xy[2 * k] = old[2 * turn(k)];
                       xy[2 * k + 1] = old[2 * turn(k) + 1];
                     }
                   });
             EditI(p, "group",
                   [&](auto &g)
                   {
                     const auto old = g;
                     for (std::size_t k = 0; k < n; k++)
                     {
                       g[k] = old[turn(k)];
                     }
                   });
             for (const char *rows : {"L", "Z"})
             {
               EditF(p, rows,
                     [&](auto &r)
                     {
                       const auto old = r;
                       for (std::size_t i = 0; i < r.size(); i++)
                       {
                         r[i] = old[(i / n) * n + turn(i % n)];
                       }
                     });
             }
           }},
          {"a group with no contact", "window", "NO-CONTACT", AddSecondGroup},
          {"a lift not exactly 1 on its contact (1 - 2^-52)", "section", "BASIS",
           [](Planted &p)
           {
             const auto v = VertexOfGroup(p, 1);
             EditF(p, "L", [v](auto &l) { l[v] = 1.0 - std::ldexp(1.0, -52); });
           }},
          {"a mode not 0 on a contact", "window", "BASIS",
           [](Planted &p)
           {
             const auto v = VertexOfGroup(p, 0);
             EditF(p, "V", [v](auto &V) { V[v] = 1e-300; });
           }},
          {"a mode scaled by 1 + 1e-6", "window", "ORTHONORMAL", [](Planted &p)
           {
             const std::size_t n = Get(p, "X").shape[0];
             EditF(p, "V",
                   [n](auto &V)
                   {
                     std::for_each(V.begin(), V.begin() + n,
                                   [](double &x) { x *= 1 + 1e-6; });
                   });
           }}};
}

// R9 and R10.
std::vector<Plant> ResponseAndStampPlants()
{
  const auto product = [](Planted &p, bool served)
  {  // REP, a product build of the product library, served or not
    p.index["Entries3D"][0]["served"] = served;
  };
  return {{"Q_s0_SA asymmetric by 1e-9 of its largest", "window", "SYMMETRY",
           [](Planted &p)
           {
             EditF(p, "Q_s0_SA",
                   [](auto &q)
                   {
                     q[1] += 1e-9 * std::abs(*std::max_element(
                                        q.begin(), q.end(), [](double a, double b)
                                        { return std::abs(a) < std::abs(b); }));
                   });
           }},
          {"CHECK's energy off by 1e-6 (QC_s1_SA[0], the cut)", "cut", "CHECK",
           [](Planted &p) { EditF(p, "QC_s1_SA", [](auto &qc) { qc[0] *= 1 + 1e-6; }); }},
          {"CHECK2's energy off by 1e-6 (QC_s0_MS[1], three groups)", "win3", "CHECK",
           [](Planted &p)
           {
             EditF(p, "QC_s0_MS",
                   [](auto &qc)
                   {
                     REQUIRE(qc[1] != 0.0);
                     qc[1] *= 1 + 1e-6;
                   });
           }},
          {"a segment twice (seg_s0's first repeated)", "cut", "SLOTS",
           [](Planted &p)
           {
             auto a = Get(p, "seg_s0");
             auto s = npy::Float64Values(a);
             s.insert(s.end(), s.begin(), s.begin() + 6);
             Put(p, "seg_s0", Typed("<f8", {a.shape[0] + 1, 2, 3}, s));
           }},
          {"a segment of slot 1 also in slot 0", "cut", "SLOTS",
           [](Planted &p)
           {
             auto a = Get(p, "seg_s0");
             auto s = npy::Float64Values(a);
             const auto s1 = npy::Float64Values(Get(p, "seg_s1"));
             s.insert(s.end(), s1.begin(), s1.begin() + 6);
             Put(p, "seg_s0", Typed("<f8", {a.shape[0] + 1, 2, 3}, s));
           }},
          {"t_R 0.03 against the index's 0.02", "window", "STAMP",
           [](Planted &p) { p.entry["stamps"]["t_R"] = 0.03; }},
          {"the limit form THEORY", "window", "STAMP",
           [](Planted &p) { p.entry["limit"]["form"] = "THEORY"; }},
          {"K 80 with K_cause JUNCTION-GAP", "window", "STAMP",
           [](Planted &p) { p.entry["K_cause"] = "JUNCTION-GAP"; }},
          {"a recorded stamp among the compared (image)", "window", "STAMP-CLASS",
           [](Planted &p)
           {
             p.entry["stamps"]["image"] = p.entry["recorded"]["image"];
             p.entry["recorded"].erase("image");
           }},
          {"a compared stamp among the recorded (rule_version)", "window", "STAMP",
           [](Planted &p)
           {
             p.entry["recorded"]["rule_version"] = p.entry["stamps"]["rule_version"];
             p.entry["stamps"].erase("rule_version");
           }},
          {"a product library listing a converted build", "window", "CONVERTED",
           [](Planted &p)
           {
             p.index["Test"] = false;
             p.index["Entries3D"][0]["served"] = true;
           }},
          {"a product build in a test library", "rep", "CONVERTED",
           [](Planted &p)
           {
             p.index["Test"] = true;
             p.index["Entries3D"][0]["served"] = false;
           }},
          {"a served build in a test library", "window", "SERVED",
           [](Planted &p) { p.index["Entries3D"][0]["served"] = true; }},
          {"a product library whose key has no served build", "rep", "SERVED",
           [product](Planted &p) { product(p, false); }},
          {"control: that build served in a product library", "rep", "READ",
           [product](Planted &p) { product(p, true); }}};
}

// R10's LISTING, the index (R1 on it; a refused index: main's 'library file' STOP),
// records/ (never opened) and the states read without a response.
std::vector<Plant> ListingAndIndexPlants()
{
  return {{"the entry's name not its row's", "window", "LISTING",
           [](Planted &p) { p.entry["name"] = p.entry["name"].get<std::string>() + "x"; }},
          {"build_serial 2 in b0001", "window", "LISTING",
           [](Planted &p) { p.entry["build_serial"] = 2; }},
          {"the row's state WALL for a BUILT section", "section", "LISTING",
           [](Planted &p) { p.index["Sections"][0]["state"] = "WALL"; }},
          {"one build listed twice", "window", "LISTING",
           [](Planted &p) { p.list_twice = true; }},
          {"a listed build without its entry.json", "window", "LISTING",
           [](Planted &p) { p.index["Entries3D"][0]["name"] = "3d/none/b0001"; }},
          {"the index Version 3", "window", "REFUSED VERSION (index)",
           [](Planted &p) { p.index["Version"] = 3; }},
          {"the index's Fabrication without LengthUnit", "window",
           "REFUSED FIELD-MISSING (index)",
           [](Planted &p) { p.index["Fabrication"].erase("LengthUnit"); }},
          {"the index's MatchingRadius an integer", "window", "REFUSED FIELD-TYPE (index)",
           [](Planted &p) { p.index["MatchingRadius"] = 2; }},
          {"an index row without its state", "window", "REFUSED FIELD-MISSING (index)",
           [](Planted &p) { p.index["Entries3D"][0].erase("state"); }},
          {"a WALL entry carrying a response (Q_s0_SA)", "wall", "MEMBER-EXTRA",
           [](Planted &p)
           { p.members.push_back({"Q_s0_SA.npy", p.members.back().file, 0}); }},
          {"control: records/ absent", "window", "READ", [](Planted &) {}},
          {"control: a NOT-BUILT build without an archive", "not-built", "READ",
           [](Planted &p) { p.entry["npz_sha256"] = nullptr; }}};
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: each planted fault is refused by the page's name",
                 "[identificationv2][Serial]")
{
  // Every check of the page's section R planted once (and the controls read): a copy of one
  // build of the test library alone in a store, written again with every CRC-32 and both
  // sha256 made, so that only the plant can refuse it; read with "Developer": true and the
  // archive's sha256 checked (the reference reader's checks; records/ is never copied).
  StoreReadOptions options;
  options.developer = true;
  options.check_npz_sha256 = true;
  std::vector<Plant> plants;
  for (auto part : {EntryJsonPlants(), ArchivePlants(), ArrayPlants(), BasisPlants(),
                    ResponseAndStampPlants(), ListingAndIndexPlants(), RecordPlants(),
                    KRecordPlants(), NotBuiltPlants(), MemberPlants(), BoxPlants(),
                    LocalHeaderPlants(), WideIntegerPlants()})
  {
    plants.insert(plants.end(), part.begin(), part.end());
  }
  std::set<std::string> names;
  for (std::size_t k = 0; k < plants.size(); k++)
  {
    const auto &plant = plants[k];
    CAPTURE(plant.what);
    auto p = CopyBuild(temp_dir / ("case" + std::to_string(k)), plant.role);
    plant.plant(p);
    WritePlanted(p);
    const std::string want = (plant.want == "READ" || plant.want.starts_with("REFUSED "))
                                 ? plant.want
                                 : "REFUSED " + plant.want;
    CHECK(Word(p.store, options) == want);
    names.insert(want);
    if (const char *keep = std::getenv("PALACE_IDV2_P7D_PLANTS"))
    {  // each plant kept for the reference tool's own reading (lane idv2-p7d's G2 table)
      const fs::path to = fs::path(keep) / ("plant" + std::to_string(1000 + k));
      fs::create_directories(to / "store");
      fs::copy(p.store, to / "store", fs::copy_options::recursive);
      WriteBytes(to / "plant.json", json({{"what", plant.what}, {"want", want}}).dump(1));
    }
    fs::remove_all(p.store.parent_path());
  }
  CHECK(plants.size() == 165);
  CHECK(names.size() == 46);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 store: a rank's index rows read each planted build as the "
    "whole index does (M2)",
    "[identificationv2][Serial]")
{
  // Every planted store of the battery above, each build held alone (a rank whose block
  // holds that one name) by the rows and files IndexRowsOfNames gives for it from the
  // store read's checked entries (M2: a box entry's parent rows by the parent its checked
  // entry.json names) and by the whole index:
  // the same refusal by check and text, the same entry, arrays and row; the header and the
  // key refusals of its rows' keys the whole index's.
  StoreReadOptions options;
  options.developer = true;
  options.check_npz_sha256 = true;
  std::vector<Plant> plants;
  for (auto part : {EntryJsonPlants(), ArchivePlants(), ArrayPlants(), BasisPlants(),
                    ResponseAndStampPlants(), ListingAndIndexPlants(), RecordPlants(),
                    KRecordPlants(), NotBuiltPlants(), MemberPlants(), BoxPlants(),
                    LocalHeaderPlants(), WideIntegerPlants()})
  {
    plants.insert(plants.end(), part.begin(), part.end());
  }
  std::size_t held = 0, with_parent = 0, stopped = 0;
  std::set<std::string> checks;
  for (std::size_t k = 0; k < plants.size(); k++)
  {
    const auto &plant = plants[k];
    CAPTURE(plant.what);
    auto p = CopyBuild(temp_dir / ("m2case" + std::to_string(k)), plant.role);
    plant.plant(p);
    WritePlanted(p);
    // The store read before the solve (each listed build read JSON-only): the checked
    // entries of those it accepts (their box parents, their files), the others' checks.
    const auto checked = StoreReadCheckedEntries(p.store, options);
    std::map<std::string, std::string> refused;  // by name, the store read's check
    {
      auto json_only = options;
      json_only.json_only = true;
      const auto first = ReadStoreIndex(p.store, json_only);
      for (const auto &row : first.rows)
      {
        const auto twice =
            std::count_if(first.rows.begin(), first.rows.end(),
                          [&](const StoreIndexRow &r) { return r.name == row.name; }) > 1;
        const auto build = ReadStoredBuild(p.store, first, row, twice, json_only);
        CHECK(build.refusal.has_value() != checked.contains(row.name));
        if (build.refusal)
        {
          refused.emplace(row.name, build.refusal->check);
        }
      }
    }
    const auto whole = ReadStoreIndex(p.store, options);
    std::vector<std::string> names = {"3d/none", p.row.at("name").get<std::string>()};
    for (const auto &row : whole.rows)
    {
      names.push_back(row.name);
    }
    for (const auto &name : names)
    {
      CAPTURE(name);
      const bool listed =
          std::any_of(whole.rows.begin(), whole.rows.end(),
                      [&](const StoreIndexRow &r) { return r.name == name; });
      std::map<std::string, EntryFiles> files;
      if (listed && !checked.contains(name))
      {
        // Refused at the store read (the run stops there): asked here, a stop by name.
        std::string stop;
        try
        {
          IndexRowsOfNames(whole, checked, {name}, MPI_COMM_WORLD, &files);
        }
        catch (const std::runtime_error &e)
        {
          stop = e.what();
        }
        CHECK(stop.find("lists build " + name + ",") != std::string::npos);
        REQUIRE(refused.contains(name));  // a stop only where the store read refused
        checks.insert(refused.at(name));
        stopped++;
        continue;
      }
      const auto mine = IndexRowsOfNames(whole, checked, {name}, MPI_COMM_WORLD, &files);
      CHECK((mine.refusal.has_value() == whole.refusal.has_value() &&
             mine.test == whole.test && mine.matching_radius == whole.matching_radius));
      HeldEntries a, b;
      HoldEntries(a, p.store, whole, {name}, options);
      HoldEntries(b, p.store, mine, {name}, options, &files);  // no entry.json opened
      const auto &x = a.builds.at(name), &y = b.builds.at(name);
      REQUIRE(x.refusal.has_value() == y.refusal.has_value());
      if (x.refusal)
      {
        CHECK((x.refusal->check == y.refusal->check && x.refusal->what == y.refusal->what));
        checks.insert(x.refusal->check);
      }
      CHECK((x.entry == y.entry && x.has_arrays == y.has_arrays && x.sheet == y.sheet &&
             x.junction_gap == y.junction_gap));
      CHECK(std::tie(x.row.family, x.row.key, x.row.kind, x.row.name, x.row.state,
                     x.row.served, x.row.rank) ==
            std::tie(y.row.family, y.row.key, y.row.kind, y.row.name, y.row.state,
                     y.row.served, y.row.rank));
      for (const auto &row : mine.rows)
      {
        const auto w = whole.key_refusals.find(row.key);
        const auto m = mine.key_refusals.find(row.key);
        REQUIRE((w == whole.key_refusals.end()) == (m == mine.key_refusals.end()));
        CHECK((w == whole.key_refusals.end() ||
               (w->second.check == m->second.check && w->second.what == m->second.what)));
        with_parent += (row.name != name) ? 1 : 0;
      }
      held++;
    }
    fs::remove_all(p.store.parent_path());
  }
  CHECK((held > plants.size() && stopped > 0));
  CHECK(with_parent > 0);  // the box entries' parent rows came by their checked parents
  CHECK((checks.contains("BOX") && checks.contains("RANK") && checks.contains("LISTING")));
}

TEST_CASE(
    "IdentificationV2 store: a rank's index rows and files come from the store read's "
    "checked entries by name and sha256; a name it did not check stops every rank",
    "[identificationv2][Serial][Parallel]")
{
  // An index made by hand: two parents, two box builds, a section and a box build the store
  // read did not check (box/d). A rank's rows are those of its names and of their checked
  // parents, in the index's order; asked with files, each listed name's checked files.
  const auto row =
      [](const std::string &family, const std::string &key, const std::string &name)
  {
    return StoreIndexRow{family,
                         key,
                         family == "3D" ? "window-plain" : "",
                         name,
                         "sha256:" + name,
                         "BUILT",
                         true,
                         std::nullopt};
  };
  StoreIndex whole;
  whole.rows = {row("3D", "k1", "rep/p1"),     row("3D", "k2", "rep/p2"),
                row("3D", "k3", "box/a"),      row("3D", "k4", "box/b"),
                row("SECTION", "s1", "sec/c"), row("3D", "k5", "box/d")};
  CheckedEntries checked;
  for (const auto &[name, parent] : std::map<std::string, std::string>{{"rep/p1", ""},
                                                                       {"rep/p2", ""},
                                                                       {"box/a", "rep/p1"},
                                                                       {"box/b", "rep/p2"},
                                                                       {"sec/c", ""}})
  {
    EntryFiles f;
    f.json = "the bytes of " + name, f.npz = (name != "sec/c");
    checked.emplace(name, CheckedEntry{"sha256:" + name, parent, f});
  }
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const int rank = Mpi::Rank(MPI_COMM_WORLD), last = Mpi::Size(MPI_COMM_WORLD) - 1;
  using Names = std::vector<std::string>;
  const auto rows_of = [&](const Names &names, const CheckedEntries &c, bool with_files)
  {
    std::map<std::string, EntryFiles> files;
    const auto mine =
        IndexRowsOfNames(root ? whole : StoreIndex{}, root ? c : CheckedEntries{}, names,
                         MPI_COMM_WORLD, with_files ? &files : nullptr);
    Names got;
    for (const auto &r : mine.rows)
    {
      got.push_back(r.name);
    }
    for (const auto &[name, f] : files)  // each asked listed name's checked files, by name
    {
      CHECK(std::count(names.begin(), names.end(), name) > 0);
      CHECK((f.json == checked.at(name).files->json &&
             f.npz == checked.at(name).files->npz && !f.npz_unknown));
      got.push_back("files of " + name);
    }
    return got;
  };
  CHECK(rows_of({"box/a"}, checked, false) == Names{"rep/p1", "box/a"});  // every rank
  CHECK(rows_of({"box/b"}, checked, true) == Names{"rep/p2", "box/b", "files of box/b"});
  CHECK(rows_of({"sec/c"}, checked, true) == Names{"sec/c", "files of sec/c"});
  CHECK(rows_of({"rep/p2"}, checked, false) == Names{"rep/p2"});
  CHECK(rows_of({"3d/none"}, checked, true).empty());
  // A list a rank (rank 0's: every row but box/d's), with files.
  const std::vector<Names> lists = {
      {"sec/c", "box/a", "3d/none", "box/b"}, {"box/b"}, {"sec/c", "rep/p1", "box/a"}};
  const std::vector<Names> want = {
      {"rep/p1", "rep/p2", "box/a", "box/b", "sec/c", "files of box/a", "files of box/b",
       "files of sec/c"},
      {"rep/p2", "box/b", "files of box/b"},
      {"rep/p1", "box/a", "sec/c", "files of box/a", "files of rep/p1", "files of sec/c"}};
  CHECK(rows_of(lists[rank % 3], checked, true) == want[rank % 3]);
  // Every rank stops, told the build's name (StopOnAnyRank, as each caller tells it): a
  // name the store read did not check (box/d), asked by the last rank alone; one checked
  // without files, asked with them (without them: its rows). One checked with other bytes
  // than its row pins comes alone, without files (held refused by its rank: below).
  const auto told = [&](const Names &names, const CheckedEntries &c, bool with_files)
  {
    std::string local, text;
    try
    {
      rows_of(names, c, with_files);
    }
    catch (const std::exception &e)
    {
      local = e.what();
    }
    CHECK(local.empty() == !root);  // the root's failure: no other rank parses an answer
    try
    {
      StopOnAnyRank(MPI_COMM_WORLD, local);
    }
    catch (const std::runtime_error &e)
    {
      text = e.what();
    }
    CHECK(text.find("end early") == std::string::npos);
    return text;
  };
  const auto npos = std::string::npos;
  CHECK(told(rank == last ? Names{"box/a", "box/d"} : Names{"box/a"}, checked, false)
            .find("the index lists build box/d,") != npos);
  auto other = checked;
  other.at("box/a").sha256 = "sha256:other bytes";
  CHECK(rows_of({"box/a"}, other, true) == Names{"box/a"});
  auto bare = checked;
  bare.at("sec/c").files.reset();
  CHECK(told(rank == last ? Names{"sec/c"} : Names{"box/b"}, bare, true)
            .find("kept no files of build sec/c") != npos);
  CHECK(rows_of({"sec/c"}, bare, false) == Names{"sec/c"});
}

// The hand-made index of three builds: rep/p1, its box build box/a, a section sec/c. The
// store read checked box/a and sec/c with other bytes than their rows pin now (the library
// changed during the run). No store on the disk: a read would refuse them LISTING.
namespace
{
StoreIndex RepinnedIndex(CheckedEntries &checked)
{
  StoreIndex whole;
  for (const auto &[family, key, name, parent] :
       std::vector<std::array<std::string, 4>>{{"3D", "k1", "rep/p1", ""},
                                               {"3D", "k3", "box/a", "rep/p1"},
                                               {"SECTION", "s1", "sec/c", ""}})
  {
    whole.rows.push_back({family, key, family == "3D" ? "window-plain" : "", name,
                          "sha256:" + name, "BUILT", true, std::nullopt});
    EntryFiles f;
    f.json = "the bytes of " + name, f.npz = true;
    checked.emplace(
        name,
        CheckedEntry{(name == "rep/p1" ? "sha256:" : "sha256:other ") + name, parent, f});
  }
  return whole;
}
}  // namespace

TEST_CASE(
    "IdentificationV2 store: a listed build whose row pins other bytes than the store "
    "read checked: the pass holds it refused (JSON-SHA) on every rank, the records "
    "read its checked files",
    "[identificationv2][Serial][Parallel]")
{
  CheckedEntries checked;
  const StoreIndex whole = RepinnedIndex(checked);
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const std::vector<std::string> asked = {"box/a", "sec/c", "rep/p1"};  // every rank
  const auto rows_asked =
      [&](std::map<std::string, EntryFiles> &files, CheckedFilesSent sent)
  {
    return IndexRowsOfNames(root ? whole : StoreIndex{}, root ? checked : CheckedEntries{},
                            asked, MPI_COMM_WORLD, &files, sent);
  };
  // THE PASS: box/a and sec/c come without files, their rows pinning no bytes; rep/p1 with
  // its files; held from them, the two refused JSON-SHA and never read.
  std::map<std::string, EntryFiles> files;
  const StoreIndex rows = rows_asked(files, CheckedFilesSent::kHeld);
  REQUIRE(rows.rows.size() == 3);
  for (const auto &r : rows.rows)
  {
    CHECK(r.entry_json_sha256 == (r.name == "rep/p1" ? "sha256:rep/p1" : ""));
  }
  REQUIRE(files.size() == 1);
  CHECK(files.at("rep/p1").json == checked.at("rep/p1").files->json);
  HeldEntries held;
  HoldEntries(held, "/nonexistent-store", rows, asked, StoreReadOptions{}, &files);
  int refused = 0;
  for (const auto &name : {"box/a", "sec/c"})
  {
    const auto &b = held.builds.at(name);
    refused += (b.refusal && b.refusal->check == "JSON-SHA") ? 1 : 0;
  }
  CHECK(held.reads == 1);  // rep/p1 alone (refused by its own checks: the bytes by hand)
  Mpi::GlobalSum(1, &refused, MPI_COMM_WORLD);
  CHECK(refused == 2 * Mpi::Size(MPI_COMM_WORLD));
  // THE RECORDS: every kept build's files, its rows pinning the checked sha256.
  std::map<std::string, EntryFiles> kept;
  const StoreIndex described = rows_asked(kept, CheckedFilesSent::kServed);
  REQUIRE(described.rows.size() == 3);
  REQUIRE(kept.size() == 3);
  for (const auto &r : described.rows)
  {
    CHECK(r.entry_json_sha256 == checked.at(r.name).sha256);
    CHECK(kept.at(r.name).json == checked.at(r.name).files->json);
  }
}

TEST_CASE(
    "IdentificationV2 store: a listed build whose row pins other bytes than the store "
    "read checked, asked without files (the blocks), is passed over JSON-SHA on every "
    "rank, never read",
    "[identificationv2][Serial][Parallel]")
{
  CheckedEntries checked;
  const StoreIndex whole = RepinnedIndex(checked);
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  // A block's names, every rank: box/a's rows come alone (no parent), pinning no bytes.
  const StoreIndex rows =
      IndexRowsOfNames(root ? whole : StoreIndex{}, root ? checked : CheckedEntries{},
                       {"box/a", "box/a", "rep/p1"}, MPI_COMM_WORLD);
  REQUIRE(rows.rows.size() == 2);
  for (const auto &r : rows.rows)
  {
    CHECK(r.entry_json_sha256 == (r.name == "rep/p1" ? "sha256:rep/p1" : ""));
  }
  // Its placement: box/a passed over by its refusal (a read would find no entry.json:
  // LISTING), none serves: STAMP, raw; rep/p1 not offered.
  std::vector<Placement> block(1);
  block[0].owner = 7;
  block[0].candidates.push_back({"box/a", {0, 0}});
  HeldEntries held;
  ServeCandidates(block, held, "/nonexistent-store", rows, StoreReadOptions{});
  CHECK(block[0].build.empty());
  CHECK(block[0].fallback == "STAMP");
  CHECK(block[0].passed_over == std::vector<std::string>{"JSON-SHA"});
  CHECK(held.reads == 0);
  int refused = (held.builds.at("box/a").refusal->check == "JSON-SHA") ? 1 : 0;
  Mpi::GlobalSum(1, &refused, MPI_COMM_WORLD);
  CHECK(refused == Mpi::Size(MPI_COMM_WORLD));
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 store: the product library's box builds are held from the store "
    "read's checked files with no entry.json on the disk, as the whole index holds them",
    "[identificationv2][Serial][Parallel]")
{
  // The product library: REP with its box build BOX (3D), SEC with its OBLIQUE box build
  // SBOX. The store read's checked entries (the root's) name each box build's parent. Each
  // rank asks one box build (the root every build); its rows hold the parent's (R11 runs on
  // them), its files the asked builds'. Held from those files in a copy of the store with
  // no entry.json at all, each build is the one the whole index holds from the intact store
  // (refusal, entry, arrays, wall); held from that copy without them, refused LISTING.
  StoreReadOptions options;
  options.developer = true;
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const int rank = Mpi::Rank(MPI_COMM_WORLD);
  const auto whole = ReadStoreIndex(ProductStoreDir(), options);
  const auto read = StoreReadCheckedEntries(ProductStoreDir(), options);  // every rank's
  std::vector<std::string> all, boxes;
  for (const auto &row : whole.rows)
  {
    all.push_back(row.name);
    if (read.contains(row.name) && !read.at(row.name).parent.empty())
    {
      boxes.push_back(row.name);
    }
  }
  REQUIRE(all.size() == 4);
  REQUIRE(boxes.size() == 2);  // BOX and SBOX
  const auto family = [&](const std::string &name)
  {
    return std::find_if(whole.rows.begin(), whole.rows.end(),
                        [&](const StoreIndexRow &r) { return r.name == name; })
        ->family;
  };
  CHECK(family(boxes[0]) != family(boxes[1]));  // a 3D box build and a section one
  const fs::path bare = temp_dir / "bare";
  fs::copy(ProductStoreDir(), bare, fs::copy_options::recursive);
  for (const auto &name : all)
  {
    REQUIRE(fs::remove(bare / name / "entry.json"));
  }
  const std::vector<std::string> names = root ? all : std::vector{boxes[rank % 2]};
  std::map<std::string, EntryFiles> files;
  const auto mine =
      IndexRowsOfNames(root ? whole : StoreIndex{}, root ? read : CheckedEntries{}, names,
                       MPI_COMM_WORLD, &files);
  std::set<std::string> want(names.begin(), names.end()), got;
  for (const auto &name : names)
  {
    if (!read.at(name).parent.empty())
    {
      want.insert(read.at(name).parent);
    }
  }
  for (const auto &r : mine.rows)
  {
    got.insert(r.name);
  }
  CHECK(got == want);
  CHECK(mine.rows.size() == want.size());
  CHECK(files.size() == names.size());
  HeldEntries a, b, c;
  HoldEntries(a, ProductStoreDir(), whole, names, options);
  HoldEntries(b, bare, mine, names, options, &files);
  HoldEntries(c, bare, mine, names, options);
  for (const auto &name : names)
  {
    CAPTURE(name);
    const auto &x = a.builds.at(name), &y = b.builds.at(name), &z = c.builds.at(name);
    CHECK(!x.refusal);
    CHECK(!y.refusal);
    CHECK((x.entry == y.entry && x.has_arrays && y.has_arrays && x.sheet == y.sheet &&
           x.junction_gap == y.junction_gap && x.segments == y.segments &&
           x.check2_combination == y.check2_combination &&
           x.prepared.accepted == y.prepared.accepted &&
           x.stored.wall_dimension == y.stored.wall_dimension));
    REQUIRE(z.refusal);
    CHECK(z.refusal->check == "LISTING");
  }
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 store: an entry of the rule version 10a is refused STAMP "
    "(RV-R1)",
    "[identificationv2][Serial]")
{
  // Ruling RV-R1: the test library is of "10a-19i" (its index and every entry, made by
  // their generator); a copy of its window build stamped "10a", the rules before round
  // 19i's, is refused by the stamp check (the entry against its index's RuleVersion).
  StoreReadOptions options;
  options.developer = true;
  options.check_npz_sha256 = true;
  auto same = CopyBuild(temp_dir / "same", "window");
  CHECK(same.index.at("RuleVersion") == "10a-19i");
  CHECK(same.entry.at("stamps").at("rule_version") == "10a-19i");
  WritePlanted(same);
  CHECK(Word(same.store, options) == "READ");
  auto old = CopyBuild(temp_dir / "old", "window");
  old.entry["stamps"]["rule_version"] = "10a";
  WritePlanted(old);
  CHECK(Word(old.store, options) == "REFUSED STAMP");
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: the sections fixture with one entry of the rule "
                 "version 10a (RV-R3)",
                 "[identificationv2][Serial]")
{
  // Ruling RV-R3: the sections fixture p7s (its two entries and its index) carries
  // "10a-19i" (moved by a scripted step: its README); a copy with the flip entry stamped
  // "10a" (its index row's entry_json_sha256 made again, so only the stamp check can refuse
  // it) reads that entry REFUSED STAMP and the strip entry READ.
  const fs::path p7s =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7s" / "store";
  StoreReadOptions options;
  CHECK(Word(p7s, options) == "READ");
  const fs::path store = temp_dir / "p7s";
  fs::copy(p7s, store, fs::copy_options::recursive);
  json index;
  std::ifstream(store / "process-library.json") >> index;
  CHECK(index.at("RuleVersion") == "10a-19i");
  std::string flip, strip;
  for (auto &row : index.at("Sections"))
  {
    const auto name = row.at("name").get<std::string>();
    if (!name.starts_with("sections/c7a6bdad"))
    {
      strip = name;
      continue;
    }
    flip = name;
    json entry;
    std::ifstream(store / name / "entry.json") >> entry;
    CHECK(entry.at("stamps").at("rule_version") == "10a-19i");
    entry["stamps"]["rule_version"] = "10a";
    const std::string text = entry.dump(1);
    WriteBytes(store / name / "entry.json", text);
    row["entry_json_sha256"] = Sha256Hex(text);
  }
  WriteBytes(store / "process-library.json", index.dump(1));
  const auto words = ReadStoreWords(store, options);
  REQUIRE((!flip.empty() && !strip.empty()));
  CHECK(words.at(flip) == "REFUSED STAMP");
  CHECK(words.at(strip) == "READ");
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: the index's ranks by key and its order (I3, R11)",
                 "[identificationv2][Serial]")
{
  // R11's RANK, the index's half (T15-R26): per list, a key whose builds carry two ranks,
  // or a rank two keys carry, is refused by key; the one order is the index writer's
  // contract (INDEX-ORDER, SCH-R38, never a reader's refusal): a reversed index is READ.
  StoreReadOptions options;
  options.developer = true;
  const auto copy = [&](const std::string &tag)
  {
    fs::copy(StoreDir(), temp_dir / tag, fs::copy_options::recursive);
    return std::pair{temp_dir / tag,
                     json::parse(Bytes(temp_dir / tag / "process-library.json"))};
  };
  const auto rerank = [](const fs::path &d, json &row, const json &rank)
  {
    auto e = json::parse(Bytes(d / row.at("name").get<std::string>() / "entry.json"));
    row["rank"] = e["rank"] = rank;
    const auto text = e.dump(1);
    WriteBytes(d / row.at("name").get<std::string>() / "entry.json", text);
    row["entry_json_sha256"] = Sha256Hex(text);
  };
  auto [reversed, a] = copy("reversed");
  std::reverse(a["Entries3D"].begin(), a["Entries3D"].end());
  std::reverse(a["Sections"].begin(), a["Sections"].end());
  WriteBytes(reversed / "process-library.json", a.dump(1));
  CHECK(Word(reversed, options) == "READ");
  auto [shared, b] = copy("shared");  // two 3D keys of one rank
  rerank(shared, b["Entries3D"][1], b["Entries3D"][0]["rank"]);
  WriteBytes(shared / "process-library.json", b.dump(1));
  CHECK(Word(shared, options) == "REFUSED RANK; REFUSED RANK");
  CHECK(ReadStoreWords(shared, options)
            .at("key " + b["Entries3D"][1]["key"].get<std::string>()) == "REFUSED RANK");
  auto [two, c] = copy("two");  // one section key, its WALL build of another rank
  auto &wall = *std::find_if(c["Sections"].begin(), c["Sections"].end(),
                             [](const json &r) { return r["state"] == "WALL"; });
  rerank(two, wall, wall["rank"].get<int>() + 7);
  WriteBytes(two / "process-library.json", c.dump(1));
  CHECK(Word(two, options) == "REFUSED RANK");
}

namespace
{

// A separate wall component added to a 3D build: one triangle of side 0.3 um on the box's
// top face, wound out of the box, its three new vertices of group g (-1: free) with sheet
// flag `sheet`; every mode 0 there, each lift 1 on its own group's new contacts, else 0.
void AddComponent(Planted &p, int g, std::uint8_t sheet)
{
  const auto lo = p.entry["box"]["lo"].get<std::vector<double>>(),
             hi = p.entry["box"]["hi"].get<std::vector<double>>();
  const double cx = 0.5 * (lo[0] + hi[0]), cy = 0.5 * (lo[1] + hi[1]), z = hi[2];
  const auto n = static_cast<std::int32_t>(Get(p, "X").shape[0]);
  auto X = npy::Float64Values(Get(p, "X"));
  X.insert(X.end(), {cx, cy, z, cx + 0.3, cy, z, cx, cy + 0.3, z});
  Put(p, "X", Typed("<f8", {std::size_t(n) + 3, 3}, X));
  const auto T = npy::Int32Values(Get(p, "T"));
  auto t = T;
  t.insert(t.end(), {n, n + 1, n + 2});
  Put(p, "T", Typed("<i4", {t.size() / 3, 3}, t));
  auto group = npy::Int32Values(Get(p, "group"));
  group.insert(group.end(), 3, g);
  Put(p, "group", Typed("<i4", {group.size()}, group));
  auto flags = Get(p, "sheet");
  flags.data.append(3, static_cast<char>(sheet));
  flags.shape = {flags.data.size()};
  Put(p, "sheet", flags);
  const auto V = Get(p, "V");
  const auto v = npy::Float64Values(V);
  const std::size_t rows = V.shape[0], lifts = p.entry["groups"].size() - 1;
  std::vector<double> out;
  for (std::size_t r = 0; r < rows; r++)
  {
    out.insert(out.end(), v.begin() + r * n, v.begin() + (r + 1) * n);
    out.insert(out.end(), 3, (r < lifts && g == static_cast<int>(r) + 1) ? 1.0 : 0.0);
  }
  Put(p, "V", Typed("<f8", {rows, std::size_t(n) + 3}, out));
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: a wall's components and their sheet contacts",
                 "[identificationv2][Serial]")
{
  // Rulings P7-R30, R31 (P7M-R5), read on X, T, group and sheet alone: a component with no
  // sheet contact, or the reference group with none: NO-SHEET-CONTACT in an electrostatic
  // and a Maxwell run alike; a component sharing no group with the reference one: served in
  // an electrostatic run (its components recorded), NO-SHARED-GROUP in a Maxwell run; a
  // sound two-component wall: READ in both.
  struct Case  // es / maxwell: the word of a kind that serves / refuses an unanchored wall
  {
    std::string what, role, es, maxwell, message;
    std::function<void(Planted &)> plant;
  };
  const std::string
      none = "a wall component of 3 vertices holds no sheet contact",
      shared = "a wall component of 3 vertices is not anchored (no sheet contact of "
               "a group with a sheet contact on a component holding one of group 0)";
  const std::vector<Case> cases = {
      {"a free triangle apart", "window", "NO-SHEET-CONTACT", "NO-SHEET-CONTACT", none,
       [](Planted &p) { AddComponent(p, -1, 0); }},
      {"group 0's contacts all FAR-FACE", "win3", "NO-SHEET-CONTACT", "NO-SHEET-CONTACT",
       "the reference group holds no sheet contact",
       [](Planted &p)
       {
         const auto group = npy::Int32Values(Get(p, "group"));
         auto flags = Get(p, "sheet");
         for (std::size_t v = 0; v < group.size(); v++)
         {
           flags.data[v] = (group[v] == 0) ? 2 : flags.data[v];
         }
         Put(p, "sheet", flags);
       }},
      {"a triangle apart of a second group's sheet contacts", "window", "READ",
       "NO-SHARED-GROUP", shared,
       [](Planted &p)
       {
         AddSecondGroup(p);
         AddComponent(p, 1, 1);
       }},
      {"a triangle apart of group 0's sheet contacts", "window", "READ", "READ", "",
       [](Planted &p) { AddComponent(p, 0, 1); }}};
  for (std::size_t k = 0; k < cases.size(); k++)
  {
    CAPTURE(cases[k].what);
    auto p = CopyBuild(temp_dir / ("case" + std::to_string(k)), cases[k].role);
    cases[k].plant(p);
    WritePlanted(p);
    for (const auto run : {StoreRunKind::kElectrostatic, StoreRunKind::kMaxwell})
    {
      const bool maxwell = run == StoreRunKind::kMaxwell;
      CAPTURE(maxwell);
      StoreReadOptions options;
      options.developer = true;
      options.run = run;
      const auto index = ReadStoreIndex(p.store, options);
      REQUIRE(!index.refusal);
      const auto build = ReadStoredBuild(p.store, index, index.rows.at(0), false, options);
      const auto &want = Refuses(run) ? cases[k].maxwell : cases[k].es;
      CHECK((build.refusal ? build.refusal->check : "READ") == want);
      CHECK((build.refusal ? build.refusal->what : "") ==
            (want == "READ" ? "" : cases[k].message));
      CHECK(build.has_arrays == !build.refusal);
      CHECK(build.components.size() == (build.refusal ? 0u : 2u));
    }
    // The fact word of an electrostatic read that serves an unanchored wall (the
    // reference's 'fact <name>', SCH-R30; read here as well as by the lane battery).
    StoreReadOptions es;
    es.developer = true;
    const auto words = ReadStoreWords(p.store, es);
    const auto fact = "fact " + ReadStoreIndex(p.store, es).rows.at(0).name;
    const bool served_apart = cases[k].es == "READ" &&
                              cases[k].maxwell == "NO-SHARED-GROUP" &&
                              !Refuses(StoreRunKind::kElectrostatic);
    CHECK(words.contains(fact) == served_apart);
    CHECK(
        (!served_apart ||
         words.at(fact) == "NO-SHARED-GROUP served (electrostatic): components [1] of 2"));
  }
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: the binary64 developer dump per owner",
                 "[identificationv2][Serial]")
{
  // Two owners of the O4 window's entry, a planted load each (b = M g of a smooth g), their
  // amplitudes and energies from the core: every number is written in binary64 unchanged
  // and read back to the bit, each record's values between its offsets.
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  const auto &row =
      *std::find_if(index.rows.begin(), index.rows.end(),
                    [](const StoreIndexRow &r) { return r.kind == "window-plain"; });
  const auto build = ReadStoredBuild(StoreDir(), index, row, false, options);
  REQUIRE(build.has_arrays);
  const auto &s = build.stored;
  std::vector<OwnerDumpRecord> records;
  for (int owner = 0; owner < 2; owner++)
  {
    std::vector<double> g(s.group.size());
    for (std::size_t v = 0; v < g.size(); v++)
    {
      g[v] = std::sin(0.01 * s.X[3 * v] + owner) + 1e-3 * s.X[3 * v + 2];
    }
    std::vector<double> potentials(s.groups, 0.0);
    for (int k = 1; k < s.groups; k++)
    {
      potentials[k] = 0.25 * k;
    }
    OwnerDumpRecord r{10 + owner, owner, row.name, g, WallMassProduct(s, g),
                      potentials, {},    {}};
    r.amplitudes = ProjectWallLoad(s, build.prepared, r.load, r.group_potentials);
    r.energies = OwnedSlotEnergies(s, r.amplitudes, std::vector<int>{0});
    records.push_back(std::move(r));
  }
  const auto files = OwnerDumpFiles(records);
  CHECK(files.size() == 11);
  WriteOwnerDump(temp_dir, files);
  const auto owners = json::parse(Bytes(temp_dir / "owners.json"));
  REQUIRE(owners.size() == 2);
  using Field = std::vector<double> OwnerDumpRecord::*;
  for (const auto &[name, field] : std::vector<std::pair<std::string, Field>>{
           {"vertex_values", &OwnerDumpRecord::vertex_values},
           {"load", &OwnerDumpRecord::load},
           {"group_potentials", &OwnerDumpRecord::group_potentials},
           {"amplitudes", &OwnerDumpRecord::amplitudes}})
  {
    CAPTURE(name);
    const auto values = npy::ParseNpy(Bytes(temp_dir / (name + ".npy")));
    const auto offsets = npy::ParseNpy(Bytes(temp_dir / (name + "_offsets.npy")));
    CHECK(values.descr == "<f8");
    CHECK(offsets.descr == "<i8");
    std::vector<std::int64_t> at(3);
    std::memcpy(at.data(), offsets.data.data(), 3 * sizeof(std::int64_t));
    for (std::size_t r = 0; r < 2; r++)
    {
      const auto &want = records[r].*field;
      CHECK(at[r + 1] - at[r] == static_cast<std::int64_t>(want.size()));
      CHECK(values.data.substr(at[r] * 8, want.size() * 8) == RawBytes(want));
      CHECK(owners[r].at("owner") == 10 + static_cast<int>(r));
      CHECK(owners[r].at("entry") == row.name);
    }
  }
  const auto energies = npy::Float64Values(npy::ParseNpy(Bytes(temp_dir / "energies.npy")));
  REQUIRE(energies.size() == 6);
  CHECK(owners[1].at("energy_types") == json({"SA", "MS", "MA"}));
  CHECK(std::memcmp(&energies[3], &records[1].energies[0].energy, 8) == 0);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 store: the index's ranks are 64-bit, compared as written",
    "[identificationv2][Serial]")
{
  // Review MINOR-5 (ruling P7-R45): a rank of 2^32 + 1 beside a key of rank 1 in one list
  // is two ranks (no RANK; it was narrowed to 1); a second key at 2^32 + 1 is RANK.
  auto idx = json::parse(Bytes(ProductStoreDir() / "process-library.json"));
  auto &rows = idx.at("Entries3D");
  const auto rep = std::find_if(rows.begin(), rows.end(),
                                [](const json &r) { return !r.at("rank").is_null(); });
  REQUIRE(rep != rows.end());
  json other = *rep;
  other["key"] = std::string(64, '1');
  other["name"] = "3d/" + std::string(64, '1') + "/b0001";
  other["rank"] = 1;
  (*rep)["rank"] = json::parse("4294967297");
  rows.push_back(other);
  StoreReadOptions options;
  const auto read = [&](const json &index)
  {
    fs::create_directories(temp_dir / "store");
    WriteBytes(temp_dir / "store" / "process-library.json", index.dump(1));
    return ReadStoreIndex(temp_dir / "store", options);
  };
  const auto two = read(idx);
  REQUIRE(!two.refusal);
  CHECK(two.key_refusals.empty());
  CHECK(std::any_of(two.rows.begin(), two.rows.end(), [](const StoreIndexRow &r)
                    { return r.rank == std::int64_t(4294967297); }));
  rows.back()["rank"] = json::parse("4294967297");
  const auto one = read(idx);
  CHECK((one.key_refusals.size() == 2 && one.key_refusals.begin()->second.check == "RANK"));
}

TEST_CASE("IdentificationV2 store: the index is judged by the load check on main",
          "[identificationv2][Serial]")
{
  // T1: THE CHECK OWNS THE TEST. The index's R, layers, substrate, length unit and profile
  // reach main's rule (FindLibraryLoadRows, JudgeLibraryRows) as its own reader's library
  // does: the island's SA and MS targets at the index's R give no row; an MS permittivity
  // 0.1 % off gives main's EFFECT row, the same as for the library written by hand.
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  const auto scaled = StoreCheckLibrary(index, StoreDir(), 1.0e-3);  // um to mm
  CHECK(scaled.matching_radius == 1.9e-3);
  CHECK(scaled.interface_layers.at(InterfaceDielectric::SA).thickness == 0.002 * 1.0e-3);
  CHECK(scaled.interface_layers.at(InterfaceDielectric::SA).permittivity == 4.0);
  CHECK(scaled.profile.front() ==
        std::make_pair(std::string("MetalThickness"), std::optional<double>(0.1)));
  const auto library = StoreCheckLibrary(index, StoreDir(), 1.0);  // the island's L0: um
  CHECK(library.refusal.empty());
  CHECK(library.matching_radius == 1.9);
  CHECK(library.substrate_permittivity == 11.45);
  CHECK(library.length_unit == "um");
  CHECK(library.interface_layers.at(InterfaceDielectric::MS).permittivity == 11.45);
  CHECK(library.interface_layers.at(InterfaceDielectric::MA).thickness == 0.002);
  CHECK(library.profile.size() == 5);
  LibraryCheckLibrary hand = library;
  hand.name = "by hand";
  test::SurfaceResponseFiles files;
  json config = files.ConvexIslandConfig(test::CrackPolicy::Default);
  auto &dielectric = config["Boundaries"]["Postprocessing"]["Dielectric"];
  json ms = dielectric[0];
  ms["Index"] = 5;
  ms["Type"] = "MS";
  ms["Permittivity"] = 11.45;
  dielectric.push_back(ms);
  for (auto &d : dielectric)
  {
    d["EdgeDistances"] = {1.9};
  }
  config["Solver"]["Electrostatic"]["ResponseCorrection"]["TargetInterfaces"] = {4, 5};
  config["Domains"]["Materials"] = {{{"Attributes", {1}}},
                                    {{"Attributes", {2}}, {"Permittivity", 11.45}}};
  const auto judge = [](const json &c, const LibraryCheckLibrary &l)
  {
    IoData iodata(c, false);
    const auto &request = *iodata.solver.electrostatic.response_correction;
    const auto targets = LibraryCheckTargets(iodata, request);
    return JudgeLibraryRows(FindLibraryLoadRows(iodata, request, targets, l), targets);
  };
  CHECK(judge(config, library).Empty());
  config["Boundaries"]["Postprocessing"]["Dielectric"][1]["Permittivity"] = 11.45 * 1.001;
  const auto report = judge(config, library), by_hand = judge(config, hand);
  REQUIRE(report.rows.size() == 1);
  CHECK(report.rows[0].kind == LibraryCheckRow::Kind::EFFECT);
  CHECK(report.rows[0].mismatch == by_hand.rows[0].mismatch);
  CHECK(report.target_effect == by_hand.target_effect);
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: what a read build holds for the core",
                 "[identificationv2][Serial]")
{
  // The core's StoredEntry as the page's rows give it (F2): the lifts of groups 1 .. G - 1
  // first; every slot's three responses with CHECK's energy; a sub-slot's distinct segments
  // as chains joined at equal ends (O4 cut w0001's sub-slot 0 is two separate pieces, its
  // sub-slot 1 one chain of four); a WALL and a NOT-BUILT section with the basis alone; the
  // archive's sha256 read only under the developer option.
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  const auto read = [&](const std::function<bool(const StoredBuild &)> &pick)
  {
    for (const auto &row : index.rows)
    {
      auto build = ReadStoredBuild(StoreDir(), index, row, false, options);
      if (pick(build))
      {
        return build;
      }
    }
    FAIL("no such build");
    return StoredBuild{};
  };
  const auto cut = read([](const auto &b) { return b.entry.value("owned_slots", 0) == 2; });
  REQUIRE(cut.segments.size() == 2);
  CHECK(cut.segments[0].size() == 2 * 6);
  CHECK(cut.segments[1].size() == 4 * 6);
  REQUIRE(cut.stored.sub_slots.size() == 3);
  CHECK(cut.stored.sub_slots[0].slot == 0);
  CHECK(cut.stored.sub_slots[0].polyline.size() == 6);
  CHECK(cut.stored.sub_slots[1].slot == 0);
  CHECK(cut.stored.sub_slots[2].slot == 1);
  CHECK(cut.stored.sub_slots[2].polyline.size() == 5 * 3);
  CHECK(cut.stored.responses.size() == 9);
  CHECK(cut.check_energies.size() == 9);
  const auto three = read([](const auto &b) { return b.stored.groups == 3; });
  CHECK(three.stored.row_kind[0] == StoredRowKind::kLift);
  CHECK(three.stored.row_group[1] == 2);
  CHECK(three.stored.row_kind[2] == StoredRowKind::kMode);
  CHECK(three.prepared.lift_row == std::vector<int>{-1, 0, 1});
  for (const std::string state : {"WALL", "NOT-BUILT"})
  {
    CAPTURE(state);
    const auto b = read([&](const auto &x) { return x.row.state == state; });
    CHECK(b.has_arrays);
    CHECK(b.stored.responses.empty());
    CHECK(b.prepared.accepted);
  }
  auto p = CopyBuild(temp_dir / "npz-sha", "window");
  p.keep_npz_sha = true;
  WritePlanted(p);
  CHECK(Word(p.store, options) == "READ");
  options.check_npz_sha256 = true;
  CHECK(Word(p.store, options) == "REFUSED NPZ-SHA");
}

namespace
{

// The battery's differences BY RULING between the reference tool's words `want` (its
// refusals' messages `why`) and this reader's `mine`: a build the tool refuses KEY or by
// R9's checks of the Python tools alone (C = F4's sequences, a cross term beyond F4's bar,
// a BUILT entry above 256 rows: SCH-R31, Z5 (ccc), (hhh)) that this reader reads (its fact
// beside it); for a Maxwell field, a wall the tool anchors through a far face (its fact
// 'FAR-FACE ANCHOR (Maxwell)') that this reader refuses NO-SHARED-GROUP (P7M-R22: lane
// p7-8b's).
bool DiffersByRuling(const json &want, const json &mine, const json &why, bool maxwell)
{
  const auto python_only = [&](const std::string &name)
  {
    const std::string message = why.value(name, "");
    return mine.value(name, json()) == "READ" &&
           (want.value(name, json()) == "REFUSED KEY" ||
            (want.value(name, json()) == "REFUSED CHECK" &&
             (message.find("C is not F4") != std::string::npos ||
              message.find("cross term") != std::string::npos ||
              message.find("above F4") != std::string::npos)));
  };
  const auto far_face = [&](const std::string &name)
  {
    return maxwell && want.contains("fact " + name) &&
           want.at("fact " + name).get<std::string>().starts_with("FAR-FACE ANCHOR") &&
           want.value(name, json()) == "READ" &&
           mine.value(name, json()) == "REFUSED NO-SHARED-GROUP";
  };
  const auto ruled = [&](const std::string &key)
  {
    const std::string name = key.starts_with("fact ") ? key.substr(5) : key;
    return want.value(key, json()) == mine.value(key, json()) || python_only(name) ||
           far_face(name);
  };
  bool all = want != mine;
  for (const auto *words : {&want, &mine})
  {
    for (const auto &[key, word] : words->items())
    {
      all = all && ruled(key);
    }
  }
  return all;
}

}  // namespace

TEST_CASE("IdentificationV2 store: the lane's battery against the reference reader's words",
          "[identificationv2][Serial]")
{
  // PALACE_IDV2_P7C2_BATTERY = a directory of cases made by a lane (idv2-p7c2's
  // bin/p7c2_faults.py; re-pointed to the tool of record of page 7c2 by idv2-p7d's
  // bin/p7d_faults.py, with every store the page's own cases_r7c2.py reads): per case a
  // store and reference.json, the reference reader's words on it (tools/schema2.py
  // read_library, with the case's Developer flag); this reader's must be the same (a
  // Maxwell reading of a wall anchored through a far face alone excepted, by ruling
  // P7M-R22: lane p7-8b's). base/ holds the five entries the review battery plants on and
  // its arrays.json the reference's sha256 of every array it reads. Skipped without the
  // variable.
  const char *dir = std::getenv("PALACE_IDV2_P7C2_BATTERY");
  if (!dir)
  {
    SKIP("PALACE_IDV2_P7C2_BATTERY is not set");
  }
  StoreReadOptions options;
  options.developer = true;
  options.check_npz_sha256 = true;
  std::size_t cases = 0, equal = 0, by_ruling = 0;
  for (const auto &item : fs::directory_iterator(dir))
  {
    if (!fs::exists(item.path() / "reference.json"))
    {
      continue;
    }
    const auto reference = json::parse(Bytes(item.path() / "reference.json"));
    options.developer = reference.at("developer").get<bool>();
    bool same = true;
    for (const auto &[run, field] : {std::pair{StoreRunKind::kElectrostatic, "words"},
                                     {StoreRunKind::kMaxwell, "words_maxwell"}})
    {
      options.run = run;
      const json mine(ReadStoreWords(item.path() / "store", options));
      std::printf("BATTERY %s %s | %s | reference %s | this reader %s\n",
                  item.path().filename().string().c_str(), field,
                  reference.at("fault").get<std::string>().c_str(),
                  reference.at(field).dump().substr(0, 400).c_str(),
                  mine.dump().substr(0, 400).c_str());
      CAPTURE(item.path().string(), field);
      const auto &want = reference.at(field);
      const bool ruled = DiffersByRuling(
          want, mine,
          reference.value(run == StoreRunKind::kMaxwell ? "why_maxwell" : "why",
                          json::object()),
          run == StoreRunKind::kMaxwell);
      by_ruling += ruled;
      if (ruled)
      {
        std::printf("BATTERY-RULED %s %s\n", item.path().filename().string().c_str(),
                    field);
      }
      CHECK((mine == want || ruled));
      same = same && (mine == want || ruled);
    }
    options.run = StoreRunKind::kElectrostatic;
    cases++;
    equal += same;
    if (fs::exists(item.path() / "arrays.json"))
    {  // every array of every build both read, bit for bit (sha256 of its bytes)
      const auto digests = json::parse(Bytes(item.path() / "arrays.json"));
      const auto index = ReadStoreIndex(item.path() / "store", options);
      std::size_t arrays = 0, arrays_equal = 0;
      for (const auto &row : index.rows)
      {
        const auto build =
            ReadStoredBuild(item.path() / "store", index, row, false, options);
        if (build.refusal)
        {  // no array held (a refusal is already a difference of the words above)
          continue;
        }
        const auto held = HeldArrays(build);
        for (const auto &[name, digest] : digests.at(row.name).items())
        {
          const bool skip = (row.family == "SECTION" && (name == "s" || name == "w")) ||
                            name.starts_with("QX_s") || name.starts_with("M0_s") ||
                            name.starts_with("M1_s");  // read, not held (F2)
          arrays += skip ? 0 : 1;
          arrays_equal += (!skip && held.count(name) &&
                           Sha256Hex(held.at(name)) == digest.get<std::string>())
                              ? 1
                              : 0;
        }
      }
      std::printf("BATTERY-ARRAYS %s %zu of %zu arrays equal\n",
                  item.path().filename().string().c_str(), arrays_equal, arrays);
      CHECK(arrays_equal == arrays);
    }
  }
  std::printf("BATTERY-SUMMARY %zu of %zu cases equal (%zu readings differ by ruling)\n",
              equal, cases, by_ruling);
  CHECK(cases > 0);
}

TEST_CASE(
    "IdentificationV2 store: a wall cut in two by a facing chip's film (lane battery)",
    "[identificationv2][Serial]")
{
  // Ruling P7-R31 on one of round 6's 7 such walls (the lane battery's r31-* case: S7
  // window w0004 as the reference tool of record converts it, SCH-R30). A TEST OF THE
  // ARITHMETIC: where an electrostatic read serves it (kUnanchoredRefusedRuns), the reader
  // and the core give the offline reference drive3.py's form (ii) on round 6's bm field
  // (its load, potentials, amplitudes and energies: the note's 1e-12 of the largest
  // amplitude, 1e-12 relative a type). THE OFFLINE VALUE ITSELF IS UNDER QUESTION (BR-R15:
  // the same kind of wall, S7 cut w0012, serves MS +39 % against thick; the offline route
  // drove its group 0 at 1 V where the device reads 0, lane REPORT step 27). A refusing
  // kind refuses it, NO-SHARED-GROUP. Skipped without PALACE_IDV2_P7C2_BATTERY.
  const char *dir = std::getenv("PALACE_IDV2_P7C2_BATTERY");
  if (!dir)
  {
    SKIP("PALACE_IDV2_P7C2_BATTERY is not set");
  }
  std::size_t members = 0;
  for (const auto &item : fs::directory_iterator(dir))
  {
    if (!fs::exists(item.path() / "drive3.npz"))
    {
      continue;
    }
    CAPTURE(item.path().string());
    const auto d3 = npy::ReadNpz(item.path() / "drive3.npz");
    const auto values = [&](const std::string &k) { return npy::Float64Values(d3.at(k)); };
    StoreReadOptions options;
    options.developer = true;
    const auto index = ReadStoreIndex(item.path() / "store", options);
    REQUIRE(index.rows.size() == 1);
    const auto build =
        ReadStoredBuild(item.path() / "store", index, index.rows[0], false, options);
    if (Refuses(StoreRunKind::kElectrostatic))
    {
      CHECK((build.refusal ? build.refusal->check : "READ") == "NO-SHARED-GROUP");
      continue;
    }
    REQUIRE(!build.refusal);
    CHECK(build.components.size() == 2);
    const auto &s = build.stored;
    CHECK(std::vector<double>(s.group.begin(), s.group.end()) == values("group"));
    CHECK(std::vector<double>(s.row_group.begin(), s.row_group.end()) ==
          values("row_group"));
    const double vinc = values("vinc").front();
    for (const auto &[key, array] : d3)
    {
      if (!key.ends_with("_a_drive3"))
      {
        continue;
      }
      const std::string m = key.substr(0, key.size() - 8);
      const auto a =
          ProjectWallLoad(s, build.prepared, values(m + "b"), values(m + "potential"));
      const auto a_d3 = values(key);
      double largest = 0.0, departure = 0.0;
      for (std::size_t i = 0; i < a.size(); i++)
      {
        largest = std::max(largest, std::abs(a_d3[i]));
        departure = std::max(departure, std::abs(a[i] - a_d3[i]));
      }
      CHECK(departure <= 1.0e-12 * largest);
      const auto slots = values(m + "slots");
      const auto E = OwnedSlotEnergies(s, a, std::vector<int>(slots.begin(), slots.end()));
      const auto E_d3 = values(m + "E_drive3");
      for (std::size_t t = 0; t < 3; t++)
      {
        CHECK(std::abs(E[t].energy * vinc * vinc / E_d3[t] - 1.0) <= 1.0e-12);
      }
      std::printf("R31 %s %s: amplitudes %.3e of the largest, energies %s\n",
                  item.path().filename().string().c_str(), m.c_str(), departure / largest,
                  "compared");
      members++;
    }
    options.run = StoreRunKind::kMaxwell;
    const auto maxwell =
        ReadStoredBuild(item.path() / "store", index, index.rows[0], false, options);
    CHECK((maxwell.refusal ? maxwell.refusal->check : "READ") ==
          (Refuses(StoreRunKind::kMaxwell) ? "NO-SHARED-GROUP" : "READ"));
  }
  CHECK((members > 0 || Refuses(StoreRunKind::kElectrostatic)));
}

TEST_CASE("IdentificationV2 store: palace::npy's typed readers and its archive members",
          "[identificationv2][Serial]")
{
  // Page F7: Int32Values ('<i4') and UInt8Values ('|u1') beside Float64Values, each
  // refusing any other dtype or order by name (std::runtime_error); ReadNpzMembers lists
  // every member in its directory's order with its method (a STORED member: 0), a repeated
  // name listed again.
  const std::vector<std::int32_t> ints = {1, -2, 3};
  const std::vector<std::uint8_t> bytes = {0, 1, 2};
  CHECK(npy::Int32Values(Typed("<i4", {3}, ints)) == ints);
  CHECK(npy::UInt8Values(Typed("|u1", {3}, bytes)) == bytes);
  auto fortran = Typed("<i4", {3}, ints);
  fortran.fortran_order = true;
  for (const auto &[array, what] : std::vector<std::pair<npy::NpyArray, std::string>>{
           {Typed("<i8", {3}, std::vector<std::int64_t>{1, 2, 3}), "'<i8' C-order data"},
           {fortran, "'<i4' Fortran-order data"}})
  {
    CHECK_THROWS_AS(npy::Int32Values(array), std::runtime_error);
    try
    {
      npy::Int32Values(array);
    }
    catch (const std::runtime_error &e)
    {
      CHECK(std::string(e.what()).find(what) != std::string::npos);
    }
  }
  CHECK_THROWS_AS(npy::UInt8Values(Typed("<i4", {3}, ints)), std::runtime_error);
  CHECK_THROWS_AS(npy::Float64Values(Typed("<i4", {3}, ints)), std::runtime_error);
  const auto file = npy::FormatNpy(Typed("<i4", {3}, ints));
  const std::string archive =
      ZipArchive({{"a.npy", file, 0}, {"b.npy", file, 8}, {"a.npy", file, 0}});
  palace::test::PerRankTempDir dir;
  WriteBytes(dir.temp_dir / "m.npz", archive);
  const auto members = npy::ReadNpzMembers(dir.temp_dir / "m.npz");
  REQUIRE(members.size() == 3);
  CHECK(members[0].name == "a.npy");
  CHECK(members[0].method == 0);
  CHECK(members[1].method == 8);
  CHECK(members[2].name == "a.npy");
  CHECK((members[0].unpacked && members[0].intact && members[0].file == file));
  WriteBytes(dir.temp_dir / "cut.npz", archive.substr(0, archive.size() - 10));
  CHECK_THROWS_AS(npy::ReadNpzMembers(dir.temp_dir / "cut.npz"), std::runtime_error);
  // ReadNpzMemberHeader (review MINOR-7): one STORED member's NPY header from the end
  // record, the directory and its local header alone; equal to the whole read's on every
  // member of the fixture's archives; a member deflated, missing, or a cut archive throws.
  CHECK(npy::ReadNpzMemberHeader(dir.temp_dir / "m.npz", "a.npy").shape ==
        std::vector<std::size_t>{3});
  CHECK_THROWS_AS(npy::ReadNpzMemberHeader(dir.temp_dir / "m.npz", "b.npy"),
                  std::runtime_error);
  CHECK_THROWS_AS(npy::ReadNpzMemberHeader(dir.temp_dir / "m.npz", "c.npy"),
                  std::runtime_error);
  CHECK_THROWS_AS(npy::ReadNpzMemberHeader(dir.temp_dir / "cut.npz", "a.npy"),
                  std::runtime_error);
  std::size_t headers = 0;
  for (const auto &store : {StoreDir(), ProductStoreDir()})
  {
    for (const auto &e : fs::recursive_directory_iterator(store))
    {
      if (e.path().filename() != "entry.npz")
      {
        continue;
      }
      for (const auto &m : npy::ReadNpzMembers(e.path()))
      {
        const auto whole = npy::ParseNpyHeader(m.file),
                   alone = npy::ReadNpzMemberHeader(e.path(), m.name);
        CHECK((alone.descr == whole.descr && alone.fortran_order == whole.fortran_order &&
               alone.shape == whole.shape && alone.data.empty()));
        headers++;
      }
    }
  }
  CHECK(headers == 25 + 25 + 35 + 16 + 6 + 6 + 25 + 25 + 16 + 22);
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: a local header not its own is CRC in both reads",
                 "[identificationv2][Serial]")
{
  // Rulings P7-R45, P7-R46 (review MINOR-2, MINOR-3): the full member read and the
  // header-only read (ReadNpzMemberHeader: the owner blocks' work) both judge T's local
  // header by its signature and name against its central entry: H1-H4 are CRC at the full
  // read and throw at the header-only one (the work 0: the build is refused at its read);
  // the local method is not compared: READ, and T's rows.
  StoreReadOptions options;
  options.developer = true;
  options.check_npz_sha256 = true;
  const auto plants = LocalHeaderPlants();
  for (std::size_t k = 0; k < plants.size(); k++)
  {
    CAPTURE(plants[k].what);
    auto p = CopyBuild(temp_dir / ("local" + std::to_string(k)), plants[k].role);
    const auto rows = static_cast<std::int64_t>(Get(p, "T").shape.at(0));
    plants[k].plant(p);
    WritePlanted(p);
    const bool crc = plants[k].want == "CRC";
    CHECK(Word(p.store, options) == (crc ? "REFUSED CRC" : "READ"));
    const std::string name = p.row.at("name");
    const fs::path npz = p.store / name / "entry.npz";
    if (crc)
    {
      CHECK_THROWS_AS(npy::ReadNpzMemberHeader(npz, "T.npy"), std::runtime_error);
    }
    else
    {
      CHECK(npy::ReadNpzMemberHeader(npz, "T.npy").shape.at(0) == std::size_t(rows));
    }
    Placement placement;
    placement.candidates = {{name, {0, 0}}};
    const auto index = ReadStoreIndex(p.store, options);
    REQUIRE(!index.refusal);
    CHECK(PlacementWork(p.store, index, {placement}, MPI_COMM_SELF) ==
          std::vector<std::int64_t>{crc ? 0 : rows});
    fs::remove_all(p.store.parent_path());
  }
  CHECK(plants.size() == 5);
}

TEST_CASE("IdentificationV2 store: the anchor rule is order-free (SCH-R29)",
          "[identificationv2][Serial]")
{
  // Toy walls, one triangle a component, each vertex (group, sheet flag: 0 free, 1 SHEET, 2
  // FAR-FACE): every order of the components and a random renumbering of the vertices and
  // triangles give the same word, for an electrostatic and a Maxwell run. A component is
  // anchored by a SHEET contact of group 0 or of a group with a SHEET contact on a
  // component holding one of group 0: one step, not transitive; far-face contacts anchor
  // nothing.
  using Vertex = std::pair<int, std::uint8_t>;
  using Component = std::array<Vertex, 3>;
  const Vertex free{-1, 0};
  const auto sheet = [](int g) { return Vertex{g, 1}; };
  struct Toy
  {
    std::string what, es, maxwell;
    std::vector<Component> components;
  };
  const std::vector<Toy> toys = {
      {"0 | 0+1 | 1",
       "READ",
       "READ",
       {{sheet(0), free, free}, {sheet(0), sheet(1), free}, {sheet(1), free, free}}},
      {"0+1 | 1+2 | 2 (one step)",
       "READ",
       "NO-SHARED-GROUP",
       {{sheet(0), sheet(1), free}, {sheet(1), sheet(2), free}, {sheet(2), free, free}}},
      {"0 | 1",
       "READ",
       "NO-SHARED-GROUP",
       {{sheet(0), free, free}, {sheet(1), free, free}}},
      {"0 | 1 with a far-face contact of group 0",
       "READ",
       "NO-SHARED-GROUP",
       {{sheet(0), free, free}, {sheet(1), Vertex{0, 2}, free}}},
      {"0 | f1",
       "NO-SHEET-CONTACT",
       "NO-SHEET-CONTACT",
       {{sheet(0), free, free}, {Vertex{1, 2}, free, free}}},
      {"1 | 1",
       "NO-SHEET-CONTACT",
       "NO-SHEET-CONTACT",
       {{sheet(1), free, free}, {sheet(1), free, free}}},
      {"0+1 | 1", "READ", "READ", {{sheet(0), sheet(1), free}, {sheet(1), free, free}}},
      {"0 | free",
       "NO-SHEET-CONTACT",
       "NO-SHEET-CONTACT",
       {{sheet(0), free, free}, {free, free, free}}},
      {"1 | 1+2 (no SHEET contact of group 0)",
       "NO-SHEET-CONTACT",
       "NO-SHEET-CONTACT",
       {{sheet(1), Vertex{0, 2}, free}, {sheet(1), sheet(2), free}}}};
  std::mt19937 random(20261202);
  for (const auto &toy : toys)
  {
    CAPTURE(toy.what);
    std::vector<std::size_t> order(toy.components.size());
    std::iota(order.begin(), order.end(), 0);
    do
    {
      std::vector<std::int32_t> T, group;
      std::vector<std::uint8_t> flags;
      for (const auto c : order)
      {
        for (const auto &[g, f] : toy.components[c])
        {
          T.push_back(static_cast<std::int32_t>(group.size()));
          group.push_back(g);
          flags.push_back(f);
        }
      }
      for (const bool renumbered : {false, true})
      {
        auto t = T;
        auto g = group;
        auto fl = flags;
        if (renumbered)
        {  // vertices renumbered, triangles shuffled and each turned
          std::vector<std::int32_t> perm(g.size());
          std::iota(perm.begin(), perm.end(), 0);
          std::shuffle(perm.begin(), perm.end(), random);
          for (std::size_t v = 0; v < g.size(); v++)
          {
            g[perm[v]] = group[v];
            fl[perm[v]] = flags[v];
          }
          std::vector<std::array<std::int32_t, 3>> tri;
          for (std::size_t i = 0; i < T.size(); i += 3)
          {
            tri.push_back({perm[T[i + 1]], perm[T[i + 2]], perm[T[i]]});
          }
          std::shuffle(tri.begin(), tri.end(), random);
          t.clear();
          for (const auto &x : tri)
          {
            t.insert(t.end(), x.begin(), x.end());
          }
        }
        const auto components = FindWallComponents(t, g, fl);
        CHECK(components.size() == toy.components.size());
        for (const auto run : {StoreRunKind::kElectrostatic, StoreRunKind::kMaxwell})
        {
          const auto refusal = WallComponentRefusal(components, run);
          CHECK((refusal ? refusal->check : "READ") ==
                (Refuses(run) ? toy.maxwell : toy.es));
          if (toy.es != "NO-SHEET-CONTACT")
          {  // unanchored: listed (served, a fact) where a Maxwell field refuses the wall
            CHECK(UnanchoredComponents(components).empty() ==
                  (toy.maxwell != "NO-SHARED-GROUP"));
          }
        }
      }
    } while (std::next_permutation(order.begin(), order.end()));
  }
}

TEST_CASE("IdentificationV2 store: the scope of NO-SHARED-GROUP is one constant (BR-R15)",
          "[identificationv2][Serial]")
{
  // kUnanchoredRefusedRuns today: the Maxwell kind alone (rulings P7-R31, BR-R15). Both
  // settings on the toy wall 0 | 1 (its second component not anchored): Maxwell only (an
  // electrostatic read serves it and lists it) and every run (both refuse it).
  CHECK(kUnanchoredRefusedRuns.size() == 1);
  CHECK(kUnanchoredRefusedRuns[0] == StoreRunKind::kMaxwell);
  const std::vector<std::int32_t> T = {0, 1, 2, 3, 4, 5}, group = {0, -1, -1, 1, -1, -1};
  const std::vector<std::uint8_t> sheet = {1, 0, 0, 1, 0, 0};
  const auto components = FindWallComponents(T, group, sheet);
  REQUIRE(components.size() == 2);
  CHECK(UnanchoredComponents(components) == std::vector<std::size_t>{1});
  const auto word = [&](StoreRunKind run, std::span<const StoreRunKind> scope)
  {
    const auto refusal = WallComponentRefusal(components, run, scope);
    return refusal ? refusal->check : std::string("READ");
  };
  const std::array<StoreRunKind, 2> every = {StoreRunKind::kElectrostatic,
                                             StoreRunKind::kMaxwell};
  CHECK(word(StoreRunKind::kElectrostatic, kUnanchoredRefusedRuns) == "READ");
  CHECK(word(StoreRunKind::kMaxwell, kUnanchoredRefusedRuns) == "NO-SHARED-GROUP");
  CHECK(word(StoreRunKind::kElectrostatic, every) == "NO-SHARED-GROUP");
  CHECK(word(StoreRunKind::kMaxwell, every) == "NO-SHARED-GROUP");
  CHECK(WallComponentRefusal(components, StoreRunKind::kElectrostatic) ==
        std::nullopt);  // the reader's default is the constant
}

namespace
{

// The page's checks by the stage that runs them (ruling P6-R24): the archive's R3 to R5
// (what a candidate's contact rows pass) and R6 to R9 (the full read's alone); every other
// name is a check of entry.json or the index (R1, R2, R10).
const std::set<std::string> kArchiveChecksR3R5 = {
    "ZIP",   "CRC",   "DEFLATED", "MEMBER-MISSING", "MEMBER-EXTRA", "NPY-FORMAT",
    "DTYPE", "ORDER", "SHAPE",    "CHECK-IN-Q",     "NONFINITE",    "ZERO",
    "FRAME", "INDEX", "SHEET",    "DEGENERATE",     "TOPOLOGY",     "GROUPS"};
const std::set<std::string> kArchiveChecksR6R9 = {
    "NORMAL-INWARD", "NO-CONTACT",  "NO-SHEET-CONTACT", "NO-SHARED-GROUP",
    "BASIS",         "ORTHONORMAL", "SYMMETRY",         "CHECK",
    "SLOTS",         "STRUCTURE"};

// The check of a word "REFUSED <check>" (READ: "READ").
std::string CheckOf(const std::string &word)
{
  return word.starts_with("REFUSED ") ? word.substr(8, word.find(' ', 8) - 8) : word;
}

bool ArchiveStage(const std::string &check)
{
  return check == "NPZ-SHA" || kArchiveChecksR3R5.contains(check) ||
         kArchiveChecksR6R9.contains(check);
}

// Every plant of the page's checks (the planted-fault case's list).
std::vector<Plant> AllPlants()
{
  std::vector<Plant> plants;
  for (auto part : {EntryJsonPlants(), ArchivePlants(), ArrayPlants(), BasisPlants(),
                    ResponseAndStampPlants(), ListingAndIndexPlants(), RecordPlants(),
                    KRecordPlants(), NotBuiltPlants(), MemberPlants(), BoxPlants(),
                    LocalHeaderPlants(), WideIntegerPlants()})
  {
    plants.insert(plants.end(), part.begin(), part.end());
  }
  return plants;
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: the JSON-only read opens no archive (P6-R24 (a))",
                 "[identificationv2][Serial]")
{
  // Ruling P6-R24 (a): R1, R2 and R10 alone. Every build of the test library reads with its
  // entry.json and no arrays; each plant the full read refuses at R1, R2 or R10 is refused
  // by the same name; no archive check ever refuses a JSON-only read; an archive that is
  // not one at all: READ, against the full read's ZIP.
  StoreReadOptions full, json_only;
  full.developer = json_only.developer = true;
  json_only.json_only = true;
  const auto index = ReadStoreIndex(StoreDir(), full);
  REQUIRE(!index.refusal);
  for (const auto &row : index.rows)
  {
    CAPTURE(row.name);
    const auto a = ReadStoredBuild(StoreDir(), index, row, false, json_only);
    const auto b = ReadStoredBuild(StoreDir(), index, row, false, full);
    CHECK((!a.refusal && !b.refusal && !a.has_arrays && a.stored.X.empty()));
    CHECK((a.entry == b.entry && a.row.name == b.row.name));
  }
  full.check_npz_sha256 = true;  // as the planted-fault case reads
  std::size_t same = 0, read = 0;
  const auto plants = AllPlants();
  for (std::size_t k = 0; k < plants.size(); k++)
  {
    CAPTURE(plants[k].what);
    auto p = CopyBuild(temp_dir / ("case" + std::to_string(k)), plants[k].role);
    plants[k].plant(p);
    WritePlanted(p);
    const auto word = Word(p.store, full), json_word = Word(p.store, json_only);
    if (!ArchiveStage(CheckOf(word)))
    {
      CHECK(json_word == word);
      same++;
    }
    else
    {
      CHECK(json_word == "READ");
      read += json_word == "READ";
    }
    fs::remove_all(p.store.parent_path());
  }
  CHECK(plants.size() == 165);
  CHECK(same == 102);  // the plants of R1, R2, R10, R11 and the index
  CHECK(read == 63);   // the archive's plants, which a JSON-only read does not see
  auto p = CopyBuild(temp_dir / "not-an-archive", "window");
  p.archive = "not an archive";
  WritePlanted(p);
  full.check_npz_sha256 = false;
  CHECK(Word(p.store, full) == "REFUSED ZIP");
  CHECK(Word(p.store, json_only) == "READ");
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 store: a candidate's sheet-contact rows (P6-R24 (c))",
                 "[identificationv2][Serial]")
{
  // Ruling P6-R24 (c): per SHEET contact its index, x y z and group, bit for bit the full
  // read's, from a JSON-only read; a section or a build without an archive: FIELD-TYPE.
  StoreReadOptions full, json_only;
  full.developer = json_only.developer = true;
  json_only.json_only = true;
  const auto index = ReadStoreIndex(StoreDir(), full);
  std::vector<std::size_t> counts;
  for (const auto &row : index.rows)
  {
    CAPTURE(row.name);
    const auto contacts = ReadSheetContacts(
        StoreDir(), ReadStoredBuild(StoreDir(), index, row, false, json_only));
    if (row.family != "3D")
    {
      CHECK((contacts.refusal && contacts.refusal->check == "FIELD-TYPE"));
      continue;
    }
    REQUIRE(!contacts.refusal);
    const auto b = ReadStoredBuild(StoreDir(), index, row, false, full);
    std::size_t k = 0;
    for (std::size_t v = 0; v < b.sheet.size(); v++)
    {
      if (b.sheet[v] == 1 && k < contacts.rows.size())
      {
        const auto &r = contacts.rows[k++];
        CHECK((r.vertex == static_cast<std::int32_t>(v) && r.group == b.stored.group[v]));
        CHECK(std::memcmp(r.x.data(), b.stored.X.data() + 3 * v, 3 * sizeof(double)) == 0);
      }
    }
    CHECK(k == contacts.rows.size());
    counts.push_back(k);
  }
  std::sort(counts.begin(), counts.end());
  CHECK(counts == std::vector<std::size_t>{32, 35, 47});  // O4 cut, O4 window, S7 window
  // Every plant: refused by the full read's name at R1 to R5 (the same order of the same
  // checks), read at R6 to R9 (the full read's: the lookup's next candidate in rank) and
  // where only the archive's sha256 is planted; FIELD-TYPE for a section's, or a build's
  // without its archive.
  full.check_npz_sha256 = true;
  std::size_t refused = 0, read = 0, skipped = 0;
  const auto plants = AllPlants();
  for (std::size_t k = 0; k < plants.size(); k++)
  {
    CAPTURE(plants[k].what);
    auto p = CopyBuild(temp_dir / ("case" + std::to_string(k)), plants[k].role);
    plants[k].plant(p);
    WritePlanted(p);
    const auto word = Word(p.store, full), check = CheckOf(word);
    const auto planted = ReadStoreIndex(p.store, json_only);
    if (planted.refusal || word.find("SERVED") != std::string::npos || planted.rows.empty())
    {
      skipped++;  // the index's refusals: no build is read
      fs::remove_all(p.store.parent_path());
      continue;
    }
    const auto twice =
        std::count_if(planted.rows.begin(), planted.rows.end(),
                      [&](const auto &r) { return r.name == planted.rows.at(0).name; }) > 1;
    const auto contacts = ReadSheetContacts(
        p.store, ReadStoredBuild(p.store, planted, planted.rows.at(0), twice, json_only));
    const auto got = contacts.refusal ? contacts.refusal->check : std::string("READ");
    const bool json_stage = !ArchiveStage(check) && check != "READ";
    const bool no_archive = p.section || p.entry.at("npz_sha256").is_null();
    const std::string want = json_stage                           ? check
                             : no_archive                         ? "FIELD-TYPE"
                             : kArchiveChecksR3R5.contains(check) ? check
                                                                  : "READ";
    CHECK((got == want || (check == "NPZ-SHA" && kArchiveChecksR3R5.contains(got))));
    refused += got != "READ";
    read += got == "READ";
    fs::remove_all(p.store.parent_path());
  }
  CHECK(refused == 140);  // R1 to R5, R10, R11 and the FIELD-TYPE of no 3D archive
  CHECK(read == 17);      // R6 to R9 and NPZ-SHA: placed, then refused by the full read
  CHECK(skipped == 8);    // the index refused: no build read
}

TEST_CASE(
    "IdentificationV2 field A PLACEMENT LIST'S WORK READ OVER THE RANKS: each "
    "placement's first BUILT candidate's stored triangles, the same on every rank and "
    "as each rank's own read",
    "[identificationv2][Serial][Parallel]")
{
  // The test library's three 3D builds (4,266, 7,712 and 8,528 stored triangles).
  const std::string hash = "/converted-e2e-r6/7cddf6691501a692/NONE/b0001";
  const std::string
      w = "3d/95b013290e4146c7b96c48e0a67f52d83a42963ccac2a7774c2cbb165a20ba7c" + hash,
      c = "3d/c08d856368274104b509184ff86c126d2df56012d6aa14a65dc12913bb8cb979" + hash,
      s = "3d/130982106ee64d7606e4775b74b0d5be89dd7f6b6d4f62a9f417557fa38611e5" + hash;
  StoreReadOptions options;
  options.developer = true;
  auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  // Builds met in an order unlike the index's, repeated, unlisted, with no candidate.
  const std::vector<std::vector<std::string>> lists = {
      {s}, {w}, {"3d/none"}, {c, w}, {w}, {"3d/none", s}, {}, {c}, {s}};
  std::vector<Placement> placements(lists.size());
  for (std::size_t p = 0; p < lists.size(); p++)
  {
    for (const auto &name : lists[p])
    {
      placements[p].candidates.push_back({name, {0, 0}});
    }
  }
  const std::vector<std::int64_t> want = {8528, 4266, 0, 7712, 4266, 8528, 0, 7712, 8528};
  CHECK(PlacementWork(StoreDir(), index, placements, MPI_COMM_WORLD) == want);
  CHECK(PlacementWork(StoreDir(), index, placements, MPI_COMM_SELF) == want);
  for (auto &r : index.rows)  // the cut NOT-BUILT: the next BUILT candidate, else 0
  {
    r.state = (r.name == c) ? "NOT-BUILT" : r.state;
  }
  CHECK(PlacementWork(StoreDir(), index, placements, MPI_COMM_WORLD) ==
        std::vector<std::int64_t>{8528, 4266, 0, 4266, 4266, 8528, 0, 0, 8528});
}
