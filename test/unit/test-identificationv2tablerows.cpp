// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpi.h>
#include <unistd.h>
#include <fmt/format.h>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2maxwellruncheck.hpp"
#include "models/identificationv2sha256.hpp"
#include "tablecsv-reference.hpp"
#include "utils/tablecsv.hpp"

namespace palace::identv2
{

namespace
{

namespace fs = std::filesystem;

// A SCRATCH FOLDER OF ONE PROCESS: under the temporary directory, named by its stem, a
// process id and a rank, made empty at the start and removed when the case ends (also when
// a check throws), so that two runs of this file at once on one host never share a folder.
// make: this process makes and removes it (a case whose ranks write into the root's folder
// names it on every rank by the root's id and makes it on the root alone).
class ScratchFolder
{
public:
  ScratchFolder(const std::string &stem, long pid, int rank, bool make = true)
    : path_(fs::temp_directory_path() / fmt::format("{}-{}-{}", stem, pid, rank)),
      make_(make)
  {
    if (make_)
    {
      fs::remove_all(path_);
      fs::create_directories(path_);
    }
  }
  ~ScratchFolder()
  {
    if (make_)
    {
      std::error_code error;
      fs::remove_all(path_, error);
    }
  }
  ScratchFolder(const ScratchFolder &) = delete;
  ScratchFolder &operator=(const ScratchFolder &) = delete;
  const fs::path &Path() const { return path_; }

private:
  fs::path path_;
  bool make_;
};

// This process's own scratch folder (its id and its rank in MPI_COMM_WORLD).
ScratchFolder OwnScratchFolder(const std::string &stem)
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return ScratchFolder(stem, static_cast<long>(getpid()), rank);
}

// THE REFERENCE WRITERS (this file's only): the per-owner and the per-run tables as they
// were written before their rows were written one at a time: every cell given by its
// column's name to a table holding every row, written whole by the reference formatter.
void ReferenceOwnersTable(const std::string &path, const ServedSolve &solve,
                          std::span<const SourceRawEnergies> raw,
                          std::span<const std::array<double, 2>> source_points)
{
  Table table;
  table.insert(Column::Integer("source", "source"));
  table.insert(Column::Integer("owner_h", "owner h (hand-over index)"));
  table.insert(Column::Integer("owner_c", "owner c (canonical index)"));
  table.insert(Column::Integer("row", "OwnerList row"));
  table.insert(Column::Integer("run", "run"));
  table.insert(Column::Text("by", "served by"));
  table.insert(Column::Text("word", "word"));
  table.insert(Column::Text("entry_list", "stored list"));
  table.insert(Column::Text("entry_key", "stored key"));
  table.insert(Column::Text("entry_build", "stored build"));
  for (const char *kind : {"served", "thin"})
  {
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      table.insert(fmt::format("{}_{}", kind, kServedTypeNames[T]),
                   fmt::format("{} {} (J)", kind, kServedTypeNames[T]));
    }
  }
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    table.insert(Column::Integer(fmt::format("holds_{}", kServedTypeNames[T]),
                                 fmt::format("holds target {}", kServedTypeNames[T])));
  }
  if (!source_points.empty())
  {
    table.insert("frequency", "frequency (GHz)");
    table.insert(Column::Integer("excitation", "excitation"));
    table.insert("residual", "residual");
    table.insert("departure", "departure");
  }
  table.insert("cell_device", "device cells (J)");
  table.insert("cell_device_d", "device cells with D (J)");
  table.insert("cell_stored", "stored cell energy (J)");
  table.insert(Column::Integer("pieces_without_d", "pieces without D"));
  table.insert(Column::Text("cell_word", "cell form"));
  for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)
  {
    table.insert(fmt::format("box_{}", solve.boxed_entries[j]),
                 fmt::format("thin in box {} (J)", solve.boxed_entries[j]));
    table.insert(fmt::format("box_served_{}", solve.boxed_entries[j]),
                 fmt::format("served in box {} (J)", solve.boxed_entries[j]));
  }
  for (std::size_t k = 0; k < solve.records.size(); k++)
  {
    const ServedRecord &served = solve.records[k];
    const OwnerRecord &r = served.record;
    const auto f = static_cast<std::size_t>(r.field.field);
    table["source"] << static_cast<double>(raw[f].source);
    table["owner_h"] << static_cast<double>(r.owner);
    table["owner_c"] << static_cast<double>(solve.owner_c[k]);
    table["row"] << static_cast<double>(r.row);
    table["run"] << static_cast<double>(served.run);
    table["by"] << std::string(kServedByNames.at(static_cast<std::size_t>(r.by)));
    table["word"] << (r.word.empty() ? std::string("-") : r.word);
    const StoredEntryName &entry = solve.stored_entry[k];
    for (const auto &[name, text] :
         {std::pair{"entry_list", &entry.list}, std::pair{"entry_key", &entry.key},
          std::pair{"entry_build", &entry.build}})
    {
      table[name] << (text->empty() ? std::string("-") : CsvKey(*text));
    }
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      table[fmt::format("served_{}", kServedTypeNames[T])] << r.served[T];
      table[fmt::format("thin_{}", kServedTypeNames[T])] << r.thin[T];
    }
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      table[fmt::format("holds_{}", kServedTypeNames[T])] << (served.holds[T] ? 1.0 : 0.0);
    }
    if (!source_points.empty())
    {
      table["frequency"] << source_points[f][0];
      table["excitation"] << source_points[f][1];
      table["residual"] << r.residual;
      table["departure"] << r.departure;
    }
    table["cell_device"] << r.cell_device;
    table["cell_device_d"] << r.cell_device_d;
    table["cell_stored"] << r.cell_stored;
    table["pieces_without_d"] << static_cast<double>(r.pieces_without_d);
    table["cell_word"] << (served.cell_word.empty() ? std::string("-") : served.cell_word);
    for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)
    {
      table[fmt::format("box_{}", solve.boxed_entries[j])] << solve.box_thin[j].at(k);
      table[fmt::format("box_served_{}", solve.boxed_entries[j])]
          << solve.box_served[j].at(k);
    }
  }
  test::ReferenceWriteTable(path, table);
}

void ReferenceRunChecks(const std::string &path, std::span<const MaxwellRunCheck> rows,
                        std::span<const SourceRawEnergies> raw)
{
  Table table;
  table.insert(Column::Integer("source", "source"));
  table.insert(Column::Integer("run", "run"));
  table.insert(Column::Integer("claim", "claim kind"));
  table.insert(Column::Integer("stretch", "stretch"));
  table.insert("s_lo", "s_lo (mesh units)");
  table.insert("s_hi", "s_hi (mesh units)");
  for (const char *name : {"list", "key", "build", "cause", "defect"})
  {
    table.insert(Column::Text(name, name));
  }
  table.insert("reading", "reading / scale");
  table.insert("contact", "contact departure");
  table.insert("wall_scale_V", "wall scale (V)");
  table.insert("misclosure_V", "misclosure (V)");
  table.insert("misclosure_rel", "misclosure / scale");
  table.insert("reading_own", "reading / own wall scale");
  table.insert("misclosure_own", "misclosure / own wall scale");
  table.insert("uncovered_um", "uncovered wall (um)");
  table.insert("foot", "foot paths' difference / wall scale");
  table.insert(Column::Integer("foot_group", "foot group"));
  table.insert("foot_x_um", "foot x (um)");
  table.insert("foot_y_um", "foot y (um)");
  for (const char *name :
       {"foot_path1_re_V", "foot_path1_im_V", "foot_path2_re_V", "foot_path2_im_V"})
  {
    table.insert(name, name);
  }
  table.insert(Column::Text("groups", "groups"));
  table.insert(Column::Text("tied", "tied"));
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    table.insert(fmt::format("thin_{}", kServedTypeNames[T]),
                 fmt::format("thin {} (J)", kServedTypeNames[T]));
  }
  for (const auto &r : rows)
  {
    const auto f = static_cast<std::size_t>(r.field);
    std::map<std::string, std::string> text = {{"list", r.list},     {"key", CsvKey(r.key)},
                                               {"build", r.build},   {"cause", r.cause},
                                               {"defect", r.defect}, {"groups", r.groups},
                                               {"tied", r.tied}};
    for (auto &[name, cell] : text)
    {
      cell = cell.empty() ? std::string("-") : cell;
      std::replace(cell.begin(), cell.end(), ',', ';');
      table[name] << cell;
    }
    table["source"] << static_cast<double>(raw[f].source);
    table["run"] << static_cast<double>(r.run);
    table["claim"] << static_cast<double>(r.claim);
    table["stretch"] << static_cast<double>(r.stretch);
    table["s_lo"] << r.s_lo;
    table["s_hi"] << r.s_hi;
    table["reading"] << r.reading;
    table["contact"] << r.contact;
    table["wall_scale_V"] << r.wall_scale;
    table["misclosure_V"] << r.misclosure;
    table["misclosure_rel"] << r.misclosure_rel;
    table["reading_own"] << r.reading_own;
    table["misclosure_own"] << r.misclosure_own;
    table["uncovered_um"] << r.uncovered;
    table["foot"] << r.foot;
    table["foot_group"] << static_cast<double>(r.foot_group);
    table["foot_x_um"] << r.foot_point[0];
    table["foot_y_um"] << r.foot_point[1];
    table["foot_path1_re_V"] << r.foot_paths[0];
    table["foot_path1_im_V"] << r.foot_paths[1];
    table["foot_path2_re_V"] << r.foot_paths[2];
    table["foot_path2_im_V"] << r.foot_paths[3];
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      table[fmt::format("thin_{}", kServedTypeNames[T])] << r.thin[T];
    }
  }
  test::ReferenceWriteTable(path, table);
}

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// The cells' values: zeros of both signs, a denormal, the largest double, one that rounds
// up to the next power of ten at 12 digits, NaN and both infinities.
constexpr std::array<double, 10> kValues = {
    0.0,  -0.0, 4.9e-324, 1.7976931348623157e308, -2.5e-7, 1.25e-30,
    kNaN, kInf, -kInf,    0.99999999999995};

std::string Digest(std::size_t k)  // 64 hexadecimal digits: written "sha256:<digits>"
{
  return fmt::format("{:016x}{:016x}{:016x}{:016x}", 0x0123456789abcdefULL * (k + 1),
                     0xfedcba9876543210ULL ^ k, k, 0x314e1592ULL + k);
}

std::string Slurp(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

std::vector<SourceRawEnergies> MakeRaw(std::size_t sources)
{
  std::vector<SourceRawEnergies> raw(sources);
  for (std::size_t s = 0; s < sources; s++)
  {
    raw[s].source = static_cast<int>(s + 1);
  }
  return raw;
}

std::vector<std::array<double, 2>> MakePoints(std::size_t sources)
{
  std::vector<std::array<double, 2>> points;
  for (std::size_t s = 0; s < sources; s++)
  {
    points.push_back({4.5 + 0.25 * static_cast<double>(s), static_cast<double>(s % 2 + 1)});
  }
  return points;
}

// Hand-made records: every cause; words, cell forms and stored entries empty and not; every
// kind of value in the float cells; boxed entries' columns where `boxes`.
ServedSolve MakeSolve(std::size_t n, std::size_t sources, std::size_t boxes)
{
  ServedSolve solve;
  for (std::size_t j = 0; j < boxes; j++)
  {
    solve.boxed_entries.push_back(static_cast<int>(5 + 3 * j));
    solve.box_thin.emplace_back();
    solve.box_served.emplace_back();
  }
  for (std::size_t k = 0; k < n; k++)
  {
    ServedRecord s;
    OwnerRecord &r = s.record;
    r.owner = static_cast<std::int64_t>(3 * k);
    r.row = static_cast<std::int64_t>(k % 11) - 1;
    r.field.field = static_cast<std::int32_t>(k % sources);
    r.by = static_cast<ServedBy>(k % kServedByCount);
    r.word = (k % 4 == 0) ? std::string() : "WORD-" + std::to_string(k % 3);
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      r.served[T] = kValues[(k + T) % kValues.size()];
      r.thin[T] = kValues[(3 * k + T + 1) % kValues.size()];
      s.holds[T] = ((k >> T) & 1) != 0;
    }
    r.cell_device = kValues[(k + 2) % kValues.size()];
    r.cell_device_d = kValues[(k + 3) % kValues.size()];
    r.cell_stored = kValues[(k + 4) % kValues.size()];
    r.residual = kValues[(k + 5) % kValues.size()];
    r.departure = kValues[(k + 6) % kValues.size()];
    r.pieces_without_d = static_cast<std::int64_t>(k % 5);
    s.run = (k % 7 == 0) ? -1 : static_cast<std::int64_t>(k / 2);
    s.cell_word = (k % 3 == 0) ? std::string() : std::string("DEVICE");
    solve.records.push_back(std::move(s));
    solve.owner_c.push_back((k % 5 == 0) ? -1 : static_cast<std::int64_t>(2 * k));
    StoredEntryName entry;
    if (k % 3 != 0)
    {
      entry.list = "library-" + std::to_string(k % 4);
      entry.key = (k % 3 == 1) ? Digest(k % 6) : Digest(k % 6) + "+MIXED";
      entry.build = (k % 2) ? Digest(k + 100) : std::string("MIXED");
    }
    solve.stored_entry.push_back(std::move(entry));
    for (std::size_t j = 0; j < boxes; j++)
    {
      solve.box_thin[j].push_back(kValues[(k + j) % kValues.size()]);
      solve.box_served[j].push_back(kValues[(k + j + 4) % kValues.size()]);
    }
  }
  return solve;
}

// Hand-made run checks: text cells empty, with commas and with keys of one digest, two or
// none.
std::vector<MaxwellRunCheck> MakeRunChecks(std::size_t n, std::size_t sources)
{
  std::vector<MaxwellRunCheck> rows(n);
  for (std::size_t k = 0; k < n; k++)
  {
    MaxwellRunCheck &r = rows[k];
    auto value = [k](std::size_t i) { return kValues[(k + i) % kValues.size()]; };
    r.field = static_cast<std::int32_t>(k % sources);
    r.run = static_cast<std::int64_t>(k);
    r.claim = static_cast<std::uint8_t>(k % 4);
    r.stretch = static_cast<std::int32_t>(k % 3) - 1;
    r.s_lo = value(0);
    r.s_hi = value(1);
    r.list = (k % 3) ? std::string("library-1") : std::string();
    r.key = (k % 4 == 0)   ? std::string()
            : (k % 4 == 1) ? Digest(k)
                           : Digest(k) + "+" + Digest(k + 1);
    r.build = (k % 2) ? std::string("built,twice") : std::string();
    r.cause = (k % 5) ? std::string("-") : std::string("NOT-USED");
    r.defect = (k % 2) ? std::string() : std::string("short, wall");
    r.groups = "1+2,3";
    r.tied = (k % 2) ? "yes" : "no";
    r.reading = value(2);
    r.contact = value(3);
    r.wall_scale = value(4);
    r.misclosure = value(5);
    r.misclosure_rel = value(6);
    r.reading_own = value(7);
    r.misclosure_own = value(8);
    r.uncovered = value(9);
    r.foot = value(10);
    r.foot_group = static_cast<std::int32_t>(k % 3) - 1;
    r.foot_point = {value(11), value(12)};
    r.foot_paths = {value(13), value(14), value(15), value(16)};
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      r.thin[T] = value(17 + T);
    }
  }
  return rows;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 served tables written by rows: the per-owner tables (an "
    "electrostatic run's, with and without boxes; a Maxwell run's with its points) and "
    "the run checks have the whole table's bytes",
    "[identificationv2tablerows][Serial]")
{
  const auto scratch = OwnScratchFolder("idv2-table-rows");
  const auto &dir = scratch.Path();
  const auto raw = MakeRaw(3);
  const auto points = MakePoints(3);
  const std::string rows = (dir / "rows.csv").string(),
                    whole = (dir / "whole.csv").string();
  std::size_t compared = 0;
  for (std::size_t boxes : {0, 2})
  {
    for (std::size_t n : {0, 1, 37})
    {
      const auto solve = MakeSolve(n, 3, boxes);
      WriteServedOwnersTable(rows, solve, raw);
      ReferenceOwnersTable(whole, solve, raw, {});
      CHECK(Slurp(rows) == Slurp(whole));
      WriteServedOwnersTable(rows, solve, raw, points);
      ReferenceOwnersTable(whole, solve, raw, points);
      CHECK(Slurp(rows) == Slurp(whole));
      compared += 2;
    }
  }
  const auto text = Slurp(rows);
  CHECK((text.find("sha256:") != std::string::npos &&
         text.find("+MIXED") != std::string::npos &&
         text.find("nan") != std::string::npos && text.find("-inf") != std::string::npos));
  for (std::size_t n : {0, 1, 41})
  {
    const auto checks = MakeRunChecks(n, 3);
    WriteMaxwellRunChecks(rows, checks, raw);
    ReferenceRunChecks(whole, checks, raw);
    CHECK(Slurp(rows) == Slurp(whole));
    compared++;
  }
  CHECK(Slurp(rows).find("short; wall") != std::string::npos);
  CHECK(compared == 15);
}

TEST_CASE(
    "IdentificationV2 served tables written by rows: a refused table touches no file, "
    "and a failed write leaves no file, no temporary file, and the old file",
    "[identificationv2tablerows][Serial]")
{
  const auto scratch = OwnScratchFolder("idv2-table-rows-refused");
  const auto &dir = scratch.Path();
  const auto path = dir / "owners.csv";
  {
    std::ofstream(path) << "the old file\n";
  }
  const auto solve = MakeSolve(9, 3, 1);
  const auto two = MakeRaw(2);  // a record of the third source: refused before any write
  CHECK_THROWS_AS(WriteServedOwnersTable(path.string(), solve, two), std::logic_error);
  CHECK_THROWS_AS(WriteServedOwnersTable(path.string(), solve, two, MakePoints(2)),
                  std::logic_error);
  CHECK_THROWS_AS(WriteMaxwellRunChecks(path.string(), MakeRunChecks(9, 3), two),
                  std::logic_error);
  auto short_box = solve;
  short_box.box_served[0].pop_back();  // a box's column shorter than the records
  CHECK_THROWS_AS(WriteServedOwnersTable(path.string(), short_box, MakeRaw(3)),
                  std::out_of_range);
  CHECK(Slurp(path) == "the old file\n");
  // A file that cannot be written: its folder is a file; it is a non-empty folder.
  {
    std::ofstream(dir / "a-file") << "x";
  }
  fs::create_directories(dir / "a-folder");
  {
    std::ofstream(dir / "a-folder" / "inside") << "y";
  }
  for (const auto &bad : {dir / "a-file" / "owners.csv", dir / "a-folder"})
  {
    bool named = false;
    try
    {
      WriteServedOwnersTable(bad.string(), solve, MakeRaw(3));
    }
    catch (const std::exception &e)
    {
      named = std::string(e.what()).find(bad.string()) != std::string::npos;
    }
    CHECK(named);
    named = false;
    try
    {
      WriteMaxwellRunChecks(bad.string(), MakeRunChecks(5, 3), MakeRaw(3));
    }
    catch (const std::exception &e)
    {
      named = std::string(e.what()).find(bad.string()) != std::string::npos;
    }
    CHECK(named);
  }
  CHECK(fs::is_directory(dir / "a-folder"));
  CHECK(Slurp(dir / "a-folder" / "inside") == "y");
  std::size_t files = 0;
  for (const auto &entry : fs::directory_iterator(dir))
  {
    files++;
    CHECK(entry.path().extension() != ".tmp");
  }
  CHECK(files == 3);  // owners.csv, a-file, a-folder: no temporary file left
}

TEST_CASE("IdentificationV2 served tables written by rows: the row stream writes the whole "
          "table's bytes and refuses a column without its one cell",
          "[identificationv2tablerows][Serial]")
{
  auto declare = [](Table &table)
  {
    table.insert(Column::Integer("i", "index"));
    table.insert("x", "x (J)");
    table.insert(Column::Text("w", "word"));
  };
  Table whole;
  declare(whole);
  Table table;
  declare(table);
  std::ostringstream os;
  {
    TableRowStream rows(table, os);
    for (std::size_t k = 0; k < kValues.size(); k++)
    {
      for (Table *t : {&whole, &table})
      {
        (*t)["i"] << static_cast<double>(k) - 3.0;
        (*t)["x"] << kValues[k];
        (*t)["w"] << ((k % 2) ? std::string("w,") + std::to_string(k) : std::string("-"));
      }
      rows.EndRow();
      CHECK(table["x"].n_rows() == 0);
    }
  }
  CHECK(os.str() == whole.format_table());
  auto refused = [&](const std::function<void(Table &)> &cells)
  {
    Table t;
    declare(t);
    std::ostringstream out;
    TableRowStream rows(t, out);
    cells(t);
    CHECK_THROWS_AS(rows.EndRow(), std::logic_error);
  };
  refused(
      [](Table &t)  // x without its cell
      {
        t["i"] << 1.0;
        t["w"] << std::string("a");
      });
  refused(
      [](Table &t)  // i with two
      {
        t["i"] << 1.0;
        t["i"] << 2.0;
        t["x"] << 1.0;
        t["w"] << std::string("a");
      });
  refused(
      [](Table &t)  // a number in the text column
      {
        t["i"] << 1.0;
        t["x"] << 1.0;
        t["w"] << 2.0;
      });
}

namespace
{

// The root's refusal of one row of an index, a number and a text column (empty: none); the
// serving's callers tell it on every process by StopOnRootText.
std::string RootRowRefusal(const std::function<void(Table &)> &cells)
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  std::string text;
  if (rank == 0)
  {
    Table t;
    t.insert(Column::Integer("i", "index"));
    t.insert("x", "x (J)");
    t.insert(Column::Text("w", "word"));
    std::ostringstream out;
    TableRowStream rows(t, out);
    cells(t);
    try
    {
      rows.EndRow();
    }
    catch (const std::logic_error &e)
    {
      text = e.what();
    }
  }
  return text;
}

}  // namespace

TEST_CASE("IdentificationV2 served tables written by rows: the row stream's refusal names "
          "a text cell in a number column, one text on every rank",
          "[identificationv2tablerows][Serial][Parallel]")
{
  using Catch::Matchers::ContainsSubstring;
  const std::string text = RootRowRefusal(
      [](Table &t)
      {
        t["i"] << 1.0;
        t["x"] << std::string("a");
        t["w"] << std::string("b");
      });
  const std::string count = RootRowRefusal(
      [](Table &t)  // x without its cell: its count
      {
        t["i"] << 1.0;
        t["w"] << std::string("b");
      });
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0)
  {
    CHECK(text == "identification v2 serving: a table's row with a text cell in number "
                  "column x");
    CHECK(count == "identification v2 serving: a table's row with 0 cells in column x");
  }
  CHECK_THROWS_WITH(StopOnRootText(MPI_COMM_WORLD, text),
                    ContainsSubstring("a table's row with a text cell in number column x"));
}

TEST_CASE("IdentificationV2 served tables written by rows: the row stream's refusal names "
          "a number in a text column, one text on every rank",
          "[identificationv2tablerows][Serial][Parallel]")
{
  using Catch::Matchers::ContainsSubstring;
  const std::string text = RootRowRefusal(
      [](Table &t)
      {
        t["i"] << 1.0;
        t["x"] << 1.0;
        t["w"] << 2.0;
      });
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0)
  {
    CHECK(text ==
          "identification v2 serving: a table's row with a number in text column w");
  }
  CHECK_THROWS_WITH(StopOnRootText(MPI_COMM_WORLD, text),
                    ContainsSubstring("a table's row with a number in text column w"));
}

TEST_CASE(
    "IdentificationV2 served tables written by rows: a NaN cell is written by the row "
    "stream as the format string built for each cell wrote it",
    "[identificationv2tablerows][Serial]")
{
  // The corrected cells of a driven point the corrected frequencies do not name: NaN in an
  // integer column, a float column of the defaults, of the driven index column's form and
  // of a space sign, beside a text column: the stream's bytes = the header and the
  // reference's rows.
  using limits = std::numeric_limits<double>;
  auto declare = [](Table &table)
  {
    table.insert(Column::Integer("i", "index"));
    table.insert("e", "energy (J)");
    table.insert(Column("f", "f (GHz)", 0, 0, 8, ""));
    table.insert(Column("s", "s", 0, 3, 16, " "));
    table.insert(Column::Text("w", "word"));
  };
  Table whole, table;
  declare(whole);
  declare(table);
  std::ostringstream os;
  {
    TableRowStream rows(table, os);
    for (double value : {limits::quiet_NaN(), -limits::quiet_NaN(), 1.5})
    {
      for (Table *t : {&whole, &table})
      {
        for (const char *name : {"i", "e", "f", "s"})
        {
          (*t)[name] << value;
        }
        (*t)["w"] << std::string("-");
      }
      rows.EndRow();
    }
  }
  std::string reference = whole.format_header();
  for (std::size_t j = 0; j < whole.n_rows(); j++)
  {
    reference += test::ReferenceRow(whole, j);
  }
  CHECK(os.str() == reference);
  CHECK(os.str().find("nan,nan,nan,nan,") != std::string::npos);
}

TEST_CASE("IdentificationV2 served tables written by rows: a failed write of the per-owner "
          "file is told on every rank by name",
          "[identificationv2tablerows][Serial][Parallel]")
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  long pid = static_cast<long>(getpid());  // the root's folder, named alike on every rank
  MPI_Bcast(&pid, 1, MPI_LONG, 0, MPI_COMM_WORLD);
  const ScratchFolder scratch("idv2-table-rows-ranks", pid, 0, rank == 0);
  const auto &dir = scratch.Path();
  if (rank == 0)
  {
    std::ofstream(dir / "a-file") << "x";
  }
  MPI_Barrier(MPI_COMM_WORLD);
  const auto solve = MakeSolve(rank == 0 ? 17 : 0, 3, 1);
  bool named = false;
  try
  {
    WriteServedOwnersFile(MPI_COMM_WORLD, true, (dir / "a-file" / "owners.csv").string(),
                          solve, MakeRaw(3));
  }
  catch (const std::exception &e)
  {
    named = std::string(e.what()).find("the per-owner file: ") != std::string::npos;
  }
  CHECK(named);
  MPI_Barrier(MPI_COMM_WORLD);
  if (rank == 0)
  {
    CHECK(!fs::exists(dir / "a-file" / "owners.csv"));
  }
}

namespace
{

long StatusKb(const char *field)  // a line of /proc/self/status in kB; -1 unread
{
  std::ifstream status("/proc/self/status");
  std::string line;
  while (std::getline(status, line))
  {
    if (line.rfind(field, 0) == 0)
    {
      return std::stol(line.substr(std::string(field).size()));
    }
  }
  return -1;
}

// A writer's seconds and the growth of the process's high-water mark it caused (the mark
// reset to the resident set first, where Linux allows: /proc/self/clear_refs).
std::pair<double, long> Measured(const std::function<void()> &write)
{
  bool reset = false;
  {
    std::ofstream clear("/proc/self/clear_refs");
    reset = static_cast<bool>(clear << "5");
  }
  const long before = reset ? StatusKb("VmRSS:") : StatusKb("VmHWM:");
  const auto start = std::chrono::steady_clock::now();
  write();
  const std::chrono::duration<double> seconds = std::chrono::steady_clock::now() - start;
  return {seconds.count(), StatusKb("VmHWM:") - before};
}

}  // namespace

TEST_CASE(
    "IdentificationV2 served tables at a chip's size: rows written one at a time have "
    "the whole table's bytes; seconds and held memory of both writers",
    "[identificationv2tablerows][Serial][Parallel][Long]")
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0)  // the writers' process
  {
    const auto scratch = OwnScratchFolder("idv2-table-rows-scale");
    const auto &dir = scratch.Path();
    const std::string rows = (dir / "rows.csv").string(),
                      whole = (dir / "whole.csv").string();
    auto compare = [&](const char *table, std::size_t n,
                       const std::pair<double, long> &by_rows,
                       const std::pair<double, long> &by_whole)
    {
      const std::string a = Slurp(rows);
      const std::string a_digest = StationSha256Hex(a);
      const std::size_t bytes = a.size();
      const bool equal = (a == Slurp(whole));
      fmt::print(
          "{}: {} rows, {} B, sha256 {} ({}); rows one at a time {:.2f} s, held {} kB; "
          "the whole table {:.2f} s, held {} kB\n",
          table, n, bytes, a_digest, equal ? "the same bytes" : "DIFFERENT BYTES",
          by_rows.first, by_rows.second, by_whole.first, by_whole.second);
      CHECK(equal);
      fs::remove(rows);
      fs::remove(whole);
    };
    constexpr std::size_t kOwners = 3000000, kRuns = 2000000, kFields = 12;
    {
      const auto raw = MakeRaw(kFields);
      const auto solve = MakeSolve(kOwners, kFields, 0);
      const auto r = Measured([&] { WriteServedOwnersTable(rows, solve, raw); });
      const auto w = Measured([&] { ReferenceOwnersTable(whole, solve, raw, {}); });
      compare("the per-owner table of an electrostatic run", kOwners, r, w);
      const auto points = MakePoints(kFields);
      const auto rm = Measured([&] { WriteServedOwnersTable(rows, solve, raw, points); });
      const auto wm = Measured([&] { ReferenceOwnersTable(whole, solve, raw, points); });
      compare("the per-owner table of a twelve-field Maxwell run", kOwners, rm, wm);
    }
    {
      const auto raw = MakeRaw(kFields);
      const auto checks = MakeRunChecks(kRuns, kFields);
      const auto r = Measured([&] { WriteMaxwellRunChecks(rows, checks, raw); });
      const auto w = Measured([&] { ReferenceRunChecks(whole, checks, raw); });
      compare("the run checks of a twelve-field Maxwell run", kRuns, r, w);
    }
  }
  MPI_Barrier(MPI_COMM_WORLD);
}

}  // namespace palace::identv2
