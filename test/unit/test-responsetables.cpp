// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/responsetables.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/tablecsv.hpp"

using namespace palace;

namespace
{

// Doubles that 13 or 16 significant digits do not all return: neighbours by nextafter,
// 0.1 + 0.2 beside 0.3, the largest and the smallest normal, subnormals, negative zero.
std::vector<double> HardDoubles()
{
  constexpr double max = std::numeric_limits<double>::max();
  constexpr double min = std::numeric_limits<double>::min();
  constexpr double tiny = std::numeric_limits<double>::denorm_min();
  const double energy = 3.035013853660e-20;
  return {1.0,
          std::nextafter(1.0, 2.0),
          std::nextafter(1.0, 0.0),
          0.1 + 0.2,
          0.3,
          energy,
          -std::nextafter(energy, 1.0),
          max,
          -max,
          min,
          std::nextafter(min, 0.0),
          std::nextafter(min, 1.0),
          tiny,
          3.0 * tiny,
          -tiny,
          -0.0,
          0.0};
}

bool SameBits(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// The cells of a table's text after its header row, each split at the separator.
std::vector<std::vector<std::string>> Cells(const Table &table)
{
  std::vector<std::vector<std::string>> rows;
  std::istringstream text(table.format_table());
  std::string line;
  std::getline(text, line);
  while (std::getline(text, line))
  {
    std::vector<std::string> row;
    std::istringstream fields(line);
    for (std::string cell; std::getline(fields, cell, ',');)
    {
      row.push_back(cell);
    }
    rows.push_back(row);
  }
  return rows;
}

// The values written in one float column at `precision` that std::strtod returns bit-equal.
std::size_t Returned(std::size_t precision, const std::vector<double> &values)
{
  Table table;
  table.col_options.float_precision = precision;
  table.insert("v", "v");
  for (double v : values)
  {
    table["v"] << v;
  }
  std::size_t returned = 0;
  const auto rows = Cells(table);
  for (std::size_t i = 0; i < values.size(); i++)
  {
    returned += SameBits(std::strtod(rows.at(i).at(0).c_str(), nullptr), values[i]);
  }
  return returned;
}

// The significant digits of a cell in the "e" form ("+3.0350138536600000e-20": 17).
std::size_t SignificantDigits(const std::string &cell)
{
  std::size_t digits = 0;
  for (char c : cell.substr(0, cell.find('e')))
  {
    digits += (c >= '0' && c <= '9');
  }
  return digits;
}

}  // namespace

TEST_CASE("ResponseTables kRoundTripFloatPrecision returns every double",
          "[ResponseTables][Serial]")
{
  const auto values = HardDoubles();
  CHECK(Returned(kRoundTripFloatPrecision, values) == values.size());
  // One digit fewer, and Palace's default precision, do not return them all.
  CHECK(Returned(kRoundTripFloatPrecision - 1, values) < values.size());
  CHECK(Returned(ColumnOptions{}.float_precision, values) < values.size());

  // The product's reader of the library's response tables reads the same doubles back.
  Table table;
  table.col_options.float_precision = kRoundTripFloatPrecision;
  table.insert("v", "v");
  for (double v : values)
  {
    table["v"] << v;
  }
  Table parsed;
  REQUIRE(TryParseTable(table.format_table(), parsed).empty());
  REQUIRE(parsed[0].data.size() == values.size());
  for (std::size_t i = 0; i < values.size(); i++)
  {
    INFO("value " << i << ": " << Cells(table).at(i).at(0));
    CHECK(SameBits(parsed[0].data[i], values[i]));
  }
}

TEST_CASE(
    "ResponseTables the library builders' tables are set up at kRoundTripFloatPrecision",
    "[ResponseTables][Serial]")
{
  // Each set-up: its file, its columns in file order (the integer ones marked), one row
  // written and read back by the product's reader: an integer column prints its index
  // exactly, a float column the double bit-equal with 17 significant digits.
  struct Expected
  {
    TableWithCSVFile output;
    std::string file;
    std::vector<std::string> headers;
    std::set<std::string> integers;
  };
  const std::filesystem::path post_dir = "postpro-of-the-test";
  const std::set<std::string> indices = {"interface", "edge", "basis_i",
                                         "basis_j",   "Slot", "Level"};
  std::vector<Expected> tables;
  tables.push_back({SurfaceResponseMatrixTable(post_dir),
                    "surface-response-matrix.csv",
                    {"interface", "edge", "R (m)", "basis_i", "basis_j", "Q_ij (J)",
                     "Q_ij normal (J)", "Q_ij tangential (J)", "Q_total_ij (J)",
                     "Q_total_ij normal (J)", "Q_total_ij tangential (J)"},
                    indices});
  tables.push_back({DomainResponseMatrixTable(post_dir),
                    "domain-response-matrix.csv",
                    {"basis_i", "basis_j", "Q_ij (J)"},
                    indices});
  tables.push_back({CellResponseMatrixTable(post_dir),
                    "cell-response-matrix.csv",
                    {"Slot", "Level", "basis_i", "basis_j", "D_ij (J)"},
                    indices});
  tables.push_back({CellVolumeTable(post_dir, 3, false),
                    "cell-volume.csv",
                    {"Slot", "Level", "V (m^3)", "x (m)", "y (m)", "z (m)"},
                    indices});
  tables.push_back({CellVolumeTable(post_dir, 2, false),
                    "cell-volume.csv",
                    {"Slot", "Level", "A (m^2)", "x (m)", "y (m)"},
                    indices});
  tables.push_back({CellVolumeTable(post_dir, 2, true),
                    "cell-volume.csv",
                    {"Slot", "Level", "V (m^3)", "x (m)", "y (m)"},
                    indices});
  const auto values = HardDoubles();
  for (auto &[output, file, headers, integers] : tables)
  {
    INFO(file << " with " << headers.size() << " columns");
    CHECK(std::string(output.get_csv_filepath()) == (post_dir / file).string());
    CHECK(output.table.col_options.float_precision == kRoundTripFloatPrecision);
    std::vector<std::string> got;
    std::vector<double> written;
    for (auto it = output.table.begin(); it != output.table.end(); ++it)
    {
      got.push_back(it->header_text);
      CHECK(it->print_as_int == (integers.count(it->header_text) == 1));
      written.push_back(it->print_as_int ? 123457.0 : values[got.size() % values.size()]);
      *it << written.back();
    }
    REQUIRE(got == headers);
    Table parsed;
    REQUIRE(TryParseTable(output.table.format_table(), parsed).empty());
    const auto cells = Cells(output.table).at(0);
    REQUIRE(cells.size() == headers.size());
    for (std::size_t c = 0; c < headers.size(); c++)
    {
      INFO(headers[c] << ": " << cells[c]);
      CHECK(SameBits(parsed[c].data.at(0), written[c]));
      const bool integer = integers.count(headers[c]) == 1;
      CHECK((cells[c].find_first_of(".e") == std::string::npos) == integer);
      CHECK((integer || SignificantDigits(cells[c]) == kRoundTripFloatPrecision + 1));
    }
  }
}
