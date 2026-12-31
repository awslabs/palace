// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <catch2/catch_test_macros.hpp>
#include "tablecsv-reference.hpp"
#include "utils/tablecsv.hpp"

namespace palace
{

namespace
{

using test::ReferenceRow;

// Values of a float column: zeros of both signs, the extremes of double, denormals, values
// that round up to the next power of ten at some precision, and the non-finite ones.
std::vector<double> FloatValues()
{
  using limits = std::numeric_limits<double>;
  return {0.0,
          -0.0,
          limits::min(),
          -limits::min(),
          limits::max(),
          -limits::max(),
          limits::denorm_min(),
          -limits::denorm_min(),
          1e-310,
          -4.9e-320,
          1e-300,
          1e300,
          -1e300,
          9.5,
          0.95,
          9.9999999999999995,
          99999.99,
          0.99999999999995,
          -9.999999999999999e99,
          1.0,
          -1.0,
          123.456,
          -2.5e-7,
          6.02214076e23,
          limits::quiet_NaN(),
          -limits::quiet_NaN(),
          limits::infinity(),
          -limits::infinity()};
}

// Values of an integer column (Column::Integer: int(value), so within int's range).
std::vector<double> IntegerValues()
{
  using limits = std::numeric_limits<double>;
  return {0.0,
          -0.0,
          1.0,
          -1.0,
          42.0,
          123456789.0,
          2147483647.0,
          -2147483648.0,
          7.9,
          -7.9,
          limits::quiet_NaN(),
          limits::infinity(),
          -limits::infinity()};
}

// A float column at precision 17 (an 18-digit mantissa): the form whose last digit fmt
// rounded by the memory it found when it was built at another C++ standard than Palace's;
// the cells' case checks it byte for byte with a control of the old path against itself.
bool AtPrecision17(const Column &col, const ColumnOptions &defaults)
{
  return !col.print_as_int && !col.print_as_text &&
         col.float_precision.value_or(defaults.float_precision) == 17;
}

// Bytes on the stack that depend on k, laid between two calls of the old path in the
// control.
[[gnu::noinline]] void DirtyStack(int k)
{
  volatile unsigned char junk[8192];
  for (int i = 0; i < 8192; i++)
  {
    junk[i] = static_cast<unsigned char>((i * 37 + k * 11) & 0xff);
  }
}

}  // namespace

TEST_CASE("Table cells: a width and precision given to fmt as arguments write the bytes of "
          "the format string built for each cell",
          "[tablecsv][Serial]")
{
  const std::vector<std::string> headers = {"", "h", std::string(40, 'x')};
  const std::vector<std::optional<std::string>> signs = {std::nullopt, "+", "", " ", "-"};
  // differing: cells not the reference's bytes; old_varied: the control, the old path
  // against itself with the stack dirtied between, at precision 17.
  std::size_t cells = 0, differing = 0, controls = 0, old_varied = 0;
  auto compare = [&](Table &table)
  {
    for (std::size_t j = 0; j < table.n_rows(); j++)
    {
      cells++;
      const std::string row = table.format_row(j), reference = ReferenceRow(table, j);
      differing += (row != reference);
      if (AtPrecision17(*table.cbegin(), table.col_options))
      {
        DirtyStack(static_cast<int>(2 * j));
        const std::string first = ReferenceRow(table, j);
        DirtyStack(static_cast<int>(2 * j + 1));
        controls++;
        old_varied += (first != ReferenceRow(table, j));
      }
    }
  };
  for (const auto &header : headers)
  {
    for (std::size_t pad = 0; pad <= 9; pad++)
    {
      for (std::size_t prec = 0; prec <= 17; prec++)
      {
        for (const auto &sign : signs)
        {
          Table own;  // the options the column's own
          own.insert(Column("v", header, 0, pad, prec, sign));
          Table defaults;  // the options the table's defaults
          defaults.col_options.min_left_padding = pad;
          defaults.col_options.float_precision = prec;
          defaults.col_options.fmt_sign = sign.value_or("+");
          defaults.insert(Column("v", header));
          for (double value : FloatValues())
          {
            own["v"] << value;
            defaults["v"] << value;
          }
          compare(own);
          compare(defaults);
        }
      }
      Table integers;
      integers.col_options.min_left_padding = pad;
      integers.insert(Column::Integer("i", header));
      for (double value : IntegerValues())
      {
        integers["i"] << value;
      }
      compare(integers);
    }
    Table words;
    words.insert(Column::Text("w", header));
    for (const char *word :
         {"", "-", "MODEL", "a text cell longer than its column's width",
          "sha256:0123456789abcdef0123456789abcdef0123456789abcdef0123456789"
          "abcdef"})
    {
      words["w"] << std::string(word);
    }
    compare(words);
  }
  CHECK(cells ==
        3 * (10 * 18 * 5 * 2 * FloatValues().size() + 10 * IntegerValues().size() + 5));
  CHECK(differing == 0);
  CHECK(controls > 0);
  CHECK(old_varied == 0);
}

TEST_CASE("Table cells: a NaN cell is the bare token the format string built for each cell "
          "wrote, at every width and sign form the tables use",
          "[tablecsv][Serial]")
{
  // A driven point the corrected frequencies do not name reads NaN in its corrected cells:
  // "nan", never padded, in a float column of any padding (so any width), precision and
  // sign (its own or the table's defaults) and in an integer column; as the cell, the row
  // and the whole table.
  using limits = std::numeric_limits<double>;
  const std::vector<double> nans = {limits::quiet_NaN(), -limits::quiet_NaN(),
                                    limits::signaling_NaN()};
  const std::vector<std::optional<std::string>> signs = {std::nullopt, "+", "", " ", "-"};
  std::size_t rows = 0, bare = 0;
  auto check = [&](Table &table)
  {
    for (double nan : nans)
    {
      table["i"] << nan;
      table["v"] << nan;
      table["w"] << std::string("-");
    }
    std::string whole = table.format_header();
    for (std::size_t j = 0; j < table.n_rows(); j++)
    {
      const std::string row = table.format_row(j);
      rows += (row == ReferenceRow(table, j));
      bare += (row.rfind("nan,nan,", 0) == 0);
      whole += ReferenceRow(table, j);
    }
    CHECK(table.format_table() == whole);
  };
  for (std::size_t pad = 0; pad <= 9; pad++)
  {
    for (std::size_t prec = 0; prec <= 17; prec++)
    {
      for (const auto &sign : signs)
      {
        Table own;
        own.insert(Column::Integer("i", "index"));
        own.insert(Column("v", "a corrected value", 0, pad, prec, sign));
        own.insert(Column::Text("w", "word"));
        check(own);
        Table defaults;
        defaults.col_options.min_left_padding = pad;
        defaults.col_options.float_precision = prec;
        defaults.col_options.fmt_sign = sign.value_or("+");
        defaults.insert(Column::Integer("i", "index"));
        defaults.insert("v", "a corrected value");
        defaults.insert(Column::Text("w", "word"));
        check(defaults);
      }
    }
  }
  const std::size_t n = 10 * 18 * 5 * 2 * nans.size();
  CHECK(rows == n);
  CHECK(bare == n);
}

TEST_CASE("Table rows: every row and the whole table, with separators, padding and the "
          "empty cell, as the format string built for each cell wrote them",
          "[tablecsv][Serial]")
{
  Table table;
  table.insert(Column::Integer("i", "index"));
  table.insert(Column("f", "f (GHz)", 0, 0, 8, ""));  // the driven index column's form
  table.insert("e", "energy (J)");                    // the defaults: 8, 12, '+'
  table.insert(Column("p", "p", 0, 1, 2, ""));
  table.insert(Column("r", "a round-trip value", 0, {}, 17, {}));
  table.insert(Column::Text("w", "word"));
  table.insert(Column("s", "s", 0, 3, 16, " "));
  const auto floats = FloatValues();
  const auto integers = IntegerValues();
  for (std::size_t j = 0; j < floats.size(); j++)
  {
    table["i"] << integers[j % integers.size()];
    for (const auto &[name, offset] :
         {std::pair{"f", 1}, std::pair{"e", 2}, std::pair{"p", 3}, std::pair{"r", 4},
          std::pair{"s", 5}})
    {
      table[name] << floats[(j * 7 + offset) % floats.size()];
    }
    table["w"] << ((j % 3) ? std::string("-") : std::string("CELLS"));
  }
  table["e"] << 1.0;  // one more cell in one column: the others' last row is empty
  for (std::size_t j = 0; j < table.n_rows(); j++)
  {
    CHECK(table.format_row(j) == ReferenceRow(table, j));
  }
  CHECK(table.format_row(floats.size()).find("NULL") != std::string::npos);
  // The whole table: the header's bytes, then each row as the reference's.
  const std::string whole = table.format_table(), header = table.format_header();
  REQUIRE(whole.substr(0, header.size()) == header);
  std::size_t at = header.size(), rows = 0;
  for (std::size_t j = 0; j < table.n_rows(); j++)
  {
    const auto end = whole.find(table.print_row_separator, at);
    REQUIRE(end != std::string::npos);
    const std::string row = whole.substr(at, end + 1 - at);
    rows += (row == ReferenceRow(table, j));
    at = end + 1;
  }
  CHECK((rows == table.n_rows() && at == whole.size()));
  table.print_col_separator = ";";
  CHECK(table.format_row(3) == ReferenceRow(table, 3));
}

}  // namespace palace
