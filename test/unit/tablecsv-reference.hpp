// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_TABLECSV_REFERENCE_HPP
#define PALACE_TEST_TABLECSV_REFERENCE_HPP

#include <cmath>
#include <cstddef>
#include <iterator>
#include <ostream>
#include <string>
#include <fmt/format.h>
#include "utils/outputfile.hpp"
#include "utils/tablecsv.hpp"

// THE TABLE WRITER AS IT WAS BEFORE A CELL'S WIDTH AND PRECISION WERE GIVEN TO fmt AS
// ARGUMENTS (the reference of the tests of tablecsv.cpp's cells and of the tables written
// row by row; kept in the tests only).

namespace palace::test
{

// A cell as tablecsv.cpp formatted it before its width and precision were given to fmt as
// arguments (this case's reference, kept here only): a format string built for the cell
// and parsed at run time.
inline std::string ReferenceCell(const Column &col, std::size_t i,
                                 const ColumnOptions &defaults)
{
  const auto width_ = col.col_width(defaults);
  if (col.print_as_text && i < col.text.size())
  {
    return fmt::format("{:>{}}", col.text[i], width_);
  }
  if (i < col.data.size())
  {
    const auto val = col.data[i];
    if (std::isnan(val))
    {
      return std::string("nan");
    }
    if (col.print_as_int && std::isinf(val))
    {
      return std::string(std::signbit(val) ? "-inf" : "inf");
    }
    if (col.print_as_int)
    {
      auto fmt_str = fmt::format("{{:>{width}d}}", fmt::arg("width", width_));
      return fmt::format(fmt::runtime(fmt_str), int(val));
    }
    auto sign = col.fmt_sign.value_or(defaults.fmt_sign);
    auto prec = col.float_precision.value_or(defaults.float_precision);
    auto fmt_str = fmt::format("{{:>{sign:s}{width}.{prec}e}}", fmt::arg("sign", sign),
                               fmt::arg("width", width_), fmt::arg("prec", prec));
    auto cell = fmt::format(fmt::runtime(fmt_str), val);
    if (std::isinf(val))
    {
      cell.erase(0, cell.find_first_not_of(' '));
    }
    return cell;
  }
  return fmt::format("{0:>{1}s}", defaults.empty_cell_val, width_);
}

// A row as the reference wrote it: the cells joined by the table's separators.
inline std::string ReferenceRow(const Table &table, std::size_t j)
{
  std::string row;
  for (auto col = table.cbegin(); col != table.cend(); ++col)
  {
    if (col != table.cbegin())
    {
      row += table.print_col_separator;
    }
    row += ReferenceCell(*col, j, table.col_options);
  }
  row += table.print_row_separator;
  return row;
}

// A whole table as TableWithCSVFile::WriteFullTableTrunc wrote it: the header and every
// row formatted into one buffer, copied into a string, written through WriteOutputFile.
inline void ReferenceWriteTable(const std::string &path, const Table &table)
{
  fmt::memory_buffer buf;
  table.append_header(buf);
  for (std::size_t j = 0; j < table.n_rows(); j++)
  {
    for (auto col = table.cbegin(); col != table.cend(); ++col)
    {
      if (col != table.cbegin())
      {
        fmt::format_to(std::back_inserter(buf), "{:s}", table.print_col_separator);
      }
      fmt::format_to(std::back_inserter(buf), "{:s}",
                     ReferenceCell(*col, j, table.col_options));
    }
    fmt::format_to(std::back_inserter(buf), "{:s}", table.print_row_separator);
  }
  const std::string text(buf.data(), buf.size());
  WriteOutputFile(path, [&](std::ostream &os) { os << text; });
}

}  // namespace palace::test

#endif  // PALACE_TEST_TABLECSV_REFERENCE_HPP
