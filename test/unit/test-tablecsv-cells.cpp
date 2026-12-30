// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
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

}  // namespace

TEST_CASE("Table cells: a width and precision given to fmt as arguments write the bytes of "
          "the format string built for each cell",
          "[tablecsv][Serial]")
{
  const std::vector<std::string> headers = {"", "h", std::string(40, 'x')};
  const std::vector<std::optional<std::string>> signs = {std::nullopt, "+", "", " ", "-"};
  std::size_t cells = 0, differing = 0;
  auto compare = [&](Table &table)
  {
    for (std::size_t j = 0; j < table.n_rows(); j++)
    {
      cells++;
      differing += (table.format_row(j) != ReferenceRow(table, j));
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
    for (const char *name : {"f", "e", "p", "r", "s"})
    {
      table[name] << floats[(j * 7 + std::string(name).size()) % floats.size()];
    }
    table["w"] << ((j % 3) ? std::string("-") : std::string("CELLS"));
  }
  table["e"] << 1.0;  // one more cell in one column: the others' last row is empty
  std::string reference = table.format_header();
  for (std::size_t j = 0; j < table.n_rows(); j++)
  {
    CHECK(table.format_row(j) == ReferenceRow(table, j));
    reference += ReferenceRow(table, j);
  }
  CHECK(table.format_row(floats.size()).find("NULL") != std::string::npos);
  CHECK(table.format_table() == reference);
  table.print_col_separator = ";";
  CHECK(table.format_row(3) == ReferenceRow(table, 3));
}

}  // namespace palace
