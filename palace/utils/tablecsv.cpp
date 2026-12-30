// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "tablecsv.hpp"
#include "utils/filesystem.hpp"
#include "utils/outputfile.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <utility>
#include <fmt/format.h>
#include <scn/scan.h>
#include <mfem/general/error.hpp>

namespace palace
{

std::string CsvNumber(double value)
{
  return std::isnan(value) ? std::string("nan") : fmt::format("{:+.12e}", value);
}

std::string CsvKey(std::string_view cell)
{
  auto IsDigest = [](std::string_view part)
  {
    return part.size() == 64 &&
           std::all_of(part.begin(), part.end(), [](char c)
                       { return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'); });
  };
  std::string out;
  for (std::size_t start = 0;;)
  {
    const std::size_t end = std::min(cell.find('+', start), cell.size());
    const std::string_view part = cell.substr(start, end - start);
    out += IsDigest(part) ? "sha256:" : "";
    out += part;
    if (end == cell.size())
    {
      return out;
    }
    out += '+';
    start = end + 1;
  }
}

[[nodiscard]] std::size_t Column::col_width(const ColumnOptions &defaults) const
{
  // Quickfix to specify full column width in integer case to match current formatting.
  if (print_as_int)
  {
    return std::max(min_left_padding.value_or(defaults.min_left_padding),
                    header_text.size());
  }
  std::size_t pad = min_left_padding.value_or(defaults.min_left_padding);
  std::size_t prec = float_precision.value_or(defaults.float_precision);

  // Normal float in our exponent format needs float_precision + 7 ("+" , leading digit,
  // ".", "e", "+", +2 exponent. Sometimes exponent maybe +3 if very small or large; see
  // std::numeric_limits<double>::max_exponent. We pick +7 for consistency, but
  // min_left_padding should be at least 1, which is not currently enforced.
  return std::max(pad + prec + 7, header_text.size());
}

[[nodiscard]] auto Column::format_header(const ColumnOptions &defaults,
                                         const std::optional<std::size_t> &width) const
{
  auto w = width.value_or(col_width(defaults));
  return fmt::format("{0:>{1}s}", header_text, w);
}

namespace
{

// Cell `i` of `col` appended to `buf`: THE FORMATTER OF A TABLE'S CELLS (Column::format_row
// returns its text, Table::append_row appends it). A width and a precision are given to fmt
// as arguments of a fixed specification, which writes what the specification with them
// written in writes; a float column whose sign is neither '+' nor none, and an infinite
// float cell, are formatted by the specification built as text.
template <typename Buffer>
void AppendCell(Buffer &buf, const Column &col, std::size_t i,
                const ColumnOptions &defaults, const std::optional<std::size_t> &width)
{
  const auto out = std::back_inserter(buf);
  const auto width_ = width.value_or(col.col_width(defaults));
  // If data available format double.
  if (col.print_as_text && i < col.text.size())
  {
    fmt::format_to(out, "{:>{}}", col.text[i], width_);
    return;
  }
  if (i < col.data.size())
  {
    const auto val = col.data[i];
    // A non-finite cell is written as a BARE token ("nan", "+inf" / "-inf"; "inf" / "-inf"
    // in an integer column), never padded to the column width: a reader that takes only a
    // bare token as missing (pandas' default read_csv, which paladin's upload uses) would
    // keep a padded "nan" as text and a column mixing text and numbers fails its upload
    // (lane L4, decision 1829 C1). The trimmed token is the one printed before.
    if (std::isnan(val))
    {
      fmt::format_to(out, "nan");
      return;
    }
    if (col.print_as_int && std::isinf(val))
    {
      fmt::format_to(out, "{}", std::signbit(val) ? "-inf" : "inf");
      return;
    }
    if (col.print_as_int)
    {  // Quick-fix to force int printing
      fmt::format_to(out, "{:>{}d}", int(val), width_);
      return;
    }
    const std::string &sign = col.fmt_sign ? *col.fmt_sign : defaults.fmt_sign;
    const auto prec = col.float_precision.value_or(defaults.float_precision);
    if (std::isfinite(val) && sign == "+")
    {
      fmt::format_to(out, "{:>+{}.{}e}", val, width_, prec);
      return;
    }
    if (std::isfinite(val) && sign.empty())
    {
      fmt::format_to(out, "{:>{}.{}e}", val, width_, prec);
      return;
    }
    auto fmt_str = fmt::format("{{:>{sign:s}{width}.{prec}e}}", fmt::arg("sign", sign),
                               fmt::arg("width", width_), fmt::arg("prec", prec));
    auto cell = fmt::format(fmt::runtime(fmt_str), val);
    if (std::isinf(val))
    {
      cell.erase(0, cell.find_first_not_of(' '));
    }
    fmt::format_to(out, "{}", cell);
    return;
  }
  fmt::format_to(out, "{0:>{1}s}", defaults.empty_cell_val, width_);
}

}  // namespace

[[nodiscard]] auto Column::format_row(std::size_t i, const ColumnOptions &defaults,
                                      const std::optional<std::size_t> &width) const
{
  fmt::memory_buffer buf;
  AppendCell(buf, *this, i, defaults, width);
  return std::string(buf.data(), buf.size());
}

Column::Column(std::string name_, std::string header_text_, long column_group_idx_,
               std::optional<std::size_t> min_left_padding_,
               std::optional<std::size_t> float_precision_,
               std::optional<std::string> fmt_sign_)
  : name(std::move(name_)), header_text(std::move(header_text_)),
    column_group_idx(column_group_idx_), min_left_padding(min_left_padding_),
    float_precision(float_precision_), fmt_sign(std::move(fmt_sign_))
{
}

[[nodiscard]] std::size_t Table::n_rows() const
{
  if (n_cols() == 0)
  {
    return 0;
  }
  return std::ranges::max_element(cols, {}, &Column::n_rows)->n_rows();
}

[[nodiscard]] std::size_t Table::n_complete_rows() const
{
  if (n_cols() == 0)
  {
    return 0;
  }
  return std::ranges::min_element(cols, {}, &Column::n_rows)->n_rows();
}

void Table::reserve(std::size_t n_rows, std::size_t n_cols)
{
  reserve_n_rows = n_rows;
  cols.reserve(n_cols);
  for (auto &col : cols)
  {
    col.data.reserve(n_rows);
  }
}

// Insert columns: map like interface.
bool Table::insert(Column &&column)
{
  if (name_to_index.contains(column.name))
  {
    return false;
  }
  name_to_index[column.name] = cols.size();
  auto &col = cols.emplace_back(std::move(column));
  if (reserve_n_rows > 0)
  {
    col.data.reserve(reserve_n_rows);
  }
  return true;
}

void Table::RebuildNameIndex()
{
  name_to_index.clear();
  for (std::size_t i = 0; i < cols.size(); i++)
  {
    const bool inserted = name_to_index.emplace(cols[i].name, i).second;
    MFEM_VERIFY(inserted, "Duplicate column name \"" << cols[i].name << "\" in table!");
  }
}

Column &Table::operator[](std::string_view name)
{
  auto it = name_to_index.find(name);
  if (it == name_to_index.end())
  {
    throw std::out_of_range(fmt::format("Column {} not found in table", name).c_str());
  }
  return cols[it->second];
}

template <typename T>
void Table::append_header(T &buf) const
{
  for (std::size_t i = 0; i < n_cols(); i++)
  {
    if (i > 0)
    {
      fmt::format_to(std::back_inserter(buf), "{:s}", print_col_separator);
    }
    fmt::format_to(std::back_inserter(buf), "{:s}", cols[i].format_header(col_options));
  }
  fmt::format_to(std::back_inserter(buf), "{:s}", print_row_separator);
}

template <typename T>
void Table::append_row(T &buf, std::size_t row_j) const
{
  for (std::size_t i = 0; i < n_cols(); i++)
  {
    if (i > 0)
    {
      fmt::format_to(std::back_inserter(buf), "{:s}", print_col_separator);
    }
    AppendCell(buf, cols[i], row_j, col_options, {});
  }
  fmt::format_to(std::back_inserter(buf), "{:s}", print_row_separator);
}

[[nodiscard]] std::string Table::format_header() const
{
  fmt::memory_buffer buf{};
  append_header(buf);
  return {buf.data(), buf.size()};
}

[[nodiscard]] std::string Table::format_row(std::size_t j) const
{
  fmt::memory_buffer buf{};
  append_row(buf, j);
  return {buf.data(), buf.size()};
}

[[nodiscard]] std::string Table::format_table() const
{
  fmt::memory_buffer buf{};
  append_header(buf);
  for (std::size_t j = 0; j < n_rows(); j++)
  {
    append_row(buf, j);
  }
  return {buf.data(), buf.size()};
}

// Helper class to parse split view between delimiters. Not a proper view, but same idea.
class sv_split_r
{
  std::string_view full_view;
  std::string_view delimiters;
  std::size_t row_cursor_start = 0;
  std::size_t row_cursor_end = 0;

public:
  sv_split_r(std::string_view full_view_, std::string_view delimiters_)
    : full_view(full_view_), delimiters(delimiters_)
  {
  }

  std::string_view next()
  {
    row_cursor_end = full_view.find_first_of(delimiters, row_cursor_start);
    auto out = full_view.substr(row_cursor_start, row_cursor_end - row_cursor_start);
    row_cursor_start =
        (row_cursor_end == std::string_view::npos) ? row_cursor_end : row_cursor_end + 1;
    return out;
  }

  bool at_end() const
  {
    return (row_cursor_start == full_view.size()) ||
           (row_cursor_start == std::string_view::npos);
  }
};

std::string_view trim_space(std::string_view str_v)
{
  auto prefix = str_v.find_first_not_of(" \t\f\v");
  str_v.remove_prefix(std::min(prefix, str_v.size()));
  auto suffix = str_v.find_last_not_of(" \t\f\v");  // suffix also counts from 0
  str_v.remove_suffix(std::min(str_v.size() - 1 - suffix, str_v.size()));
  return str_v;
}

Table::Table(std::string_view table_str,
             std::optional<std::string_view> print_col_separator_,
             std::optional<std::string_view> print_row_separator_, bool text_columns)
{
  using namespace std::literals;
  if (table_str.empty())
  {
    return;
  }
  try
  {
    print_col_separator = print_col_separator_.value_or(print_col_separator);
    print_row_separator = print_row_separator_.value_or(print_row_separator);

    std::string_view table_full_view{table_str};
    sv_split_r row_split(table_full_view, print_row_separator);
    // Handle first row separately since it defines header & cols.
    {
      sv_split_r entries(row_split.next(), print_col_separator);
      std::size_t col_i = 0;
      while (!entries.at_end())
      {
        std::string entry_trim_str{trim_space(entries.next())};
        this->insert(fmt::format("col_{}", col_i), entry_trim_str);
        col_i++;
      }
    }
    // Loop over other rows
    while (!row_split.at_end())
    {
      sv_split_r entries(row_split.next(), print_col_separator);
      std::size_t col_i = 0;
      while (!entries.at_end())
      {
        auto entry_trim = trim_space(entries.next());
        if ((entry_trim == col_options.empty_cell_val) || (entry_trim.empty()))
        {
        }
        else
        {
          auto result = scn::scan<double>(entry_trim, "{}");
          auto &column = (*this)[col_i];
          // With text_columns, a column whose FIRST cell is not a number is a text column
          // (Column::Text: lane L1's Type and status columns); a text cell below a number
          // is refused. Without it every cell must be a number.
          MFEM_VERIFY(
              result || (text_columns && (column.print_as_text || column.data.empty())),
              fmt::format("Could not parse CSV entry \"{}\" as double", entry_trim));
          if (!result || column.print_as_text)
          {
            column.print_as_text = true;
            column << std::string(entry_trim);
          }
          else
          {
            column << result->value();
          }
        }
        col_i++;
      }
    }
  }
  catch (const std::exception &e)
  {
    MFEM_ABORT("Could not parse CSV table from string!\n  " << e.what());
  }
}

// explicit instantiation to avoid fmt inclusion.
template void Table::append_header(fmt::memory_buffer &) const;
template void Table::append_row(fmt::memory_buffer &, std::size_t) const;

TableWithCSVFile::TableWithCSVFile(std::string csv_file_fullpath, bool load_existing_file,
                                   bool text_columns)
  : csv_file_fullpath_{std::move(csv_file_fullpath)}
{
  if (!load_existing_file)
  {
    return;
  }
  if (!fs::exists(csv_file_fullpath_))
  {
    return;
  }

  std::ifstream file_buffer(csv_file_fullpath_, std::ios_base::in);
  if (!file_buffer.good())
  {
    return;
  }
  std::stringstream file_buffer_str;
  file_buffer_str << file_buffer.rdbuf();
  file_buffer.close();
  const std::string contents = file_buffer_str.str();
  table = Table(contents, std::nullopt, std::nullopt, text_columns);
  // A file cut off after its last value but before the row separator still parses as a
  // complete row, but appending to it would join two rows on one line. Rewrite it whole
  // on the next write instead.
  rows_on_disk_ = contents.ends_with(table.print_row_separator) ? table.n_rows() : 0;
}

void TableWithCSVFile::WriteFullTableTrunc()
{
  MFEM_VERIFY(!append_started_,
              "Table " << csv_file_fullpath_ << " is written by AppendRowsAndClear only!");
  WriteOutputFile(csv_file_fullpath_,
                  [&](std::ostream &os) { os << table.format_table(); });
  rows_on_disk_ = table.n_rows();
}

void TableWithCSVFile::WriteTableIncremental()
{
  MFEM_VERIFY(!append_started_,
              "Table " << csv_file_fullpath_ << " is written by AppendRowsAndClear only!");
  const std::size_t n_complete = table.n_complete_rows();
  const bool complete = (n_complete == table.n_rows());
  if (!complete)
  {
    wrote_partial_rows_ = true;
  }
  // A partially filled table, or one that has ever been partially filled, keeps the
  // whole-file write. It is what produces the NULL-padded rows that restart validation
  // reads the excitation fill state back from, and appends cannot revise a row already on
  // disk.
  if (!complete || wrote_partial_rows_)
  {
    WriteFullTableTrunc();
    return;
  }
  // A file that vanished or has become a symlink cannot be appended to.
  if (rows_on_disk_ > 0 &&
      (fs::is_symlink(csv_file_fullpath_) || !fs::exists(csv_file_fullpath_)))
  {
    rows_on_disk_ = 0;
  }
  if (rows_on_disk_ == 0)
  {
    // Start a fresh file, so a previous run's output is never read as this run's. The
    // header goes in even with no rows yet, matching a whole-file write of an empty table.
    WriteOutputFile(csv_file_fullpath_,
                    [&](std::ostream &os)
                    {
                      os << table.format_header();
                      for (std::size_t j = 0; j < n_complete; j++)
                      {
                        os << table.format_row(j);
                      }
                    });
    rows_on_disk_ = n_complete;
    return;
  }
  if (n_complete <= rows_on_disk_)
  {
    return;
  }
  WriteOutputFile(
      csv_file_fullpath_,
      [&](std::ostream &os)
      {
        for (std::size_t j = rows_on_disk_; j < n_complete; j++)
        {
          os << table.format_row(j);
        }
      },
      std::ios::app);
  rows_on_disk_ = n_complete;
}

void TableWithCSVFile::AppendRowsAndClear()
{
  MFEM_VERIFY(append_started_ || rows_on_disk_ == 0,
              "Table " << csv_file_fullpath_
                       << " is written by WriteFullTableTrunc / WriteTableIncremental!");
  fmt::memory_buffer buf{};
  if (!append_started_)
  {
    table.append_header(buf);
  }
  const std::size_t rows = table.n_rows();
  for (std::size_t j = 0; j < rows; j++)
  {
    table.append_row(buf, j);
  }
  // The first piece replaces the file like WriteFullTableTrunc (a previous file or symlink
  // is replaced, not followed), the others are appended; both checked.
  WriteOutputFile(
      csv_file_fullpath_, [&](std::ostream &os)
      { os.write(buf.data(), static_cast<std::streamsize>(buf.size())); },
      append_started_ ? std::ios::app : std::ios::trunc);
  append_started_ = true;
  appended_rows_ += rows;
  for (auto &col : table)
  {
    col.data.clear();
    col.text.clear();
  }
}

}  // namespace palace
