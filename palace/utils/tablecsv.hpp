// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_TABLECSV_HPP
#define PALACE_UTILS_TABLECSV_HPP

#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace palace
{

// A number of a CSV output table written directly (not through Table): "{:+.12e}" for a
// finite value and for +inf / -inf ("+inf" / "-inf"), the BARE token "nan" for any NaN
// (fmt prints a NaN under the "+" flag as "+nan", which pandas' default read_csv, paladin's
// upload, keeps as text: OI-CSV-SIGNED-NAN-DIRECT-WRITERS, decisions 1829 / 1835).
std::string CsvNumber(double value);

// A cell of a key or hash column of a CSV output table: each '+'-separated part that is a
// full SHA-256 digest (64 lowercase hexadecimal digits) is written "sha256:<digits>", any
// other part ("-", "MIXED", ...) as it is. A bare digest can read as a number: pandas'
// read_csv crashes on one such as "314e1592..." (digits, e, digits: its exponent overflows)
// and reads some others as wrong numbers; a quoted digest fails the same way.
std::string CsvKey(std::string_view cell);

struct ColumnOptions
{
  // Options that individual cols can overwrite.
  std::size_t min_left_padding = 8;
  std::size_t float_precision = 12;
  std::string fmt_sign = {"+"};

  // Common options
  std::string empty_cell_val = {"NULL"};
};

class Column
{
  friend class Table;

public:
  // Map-like index, to interface via Table class.
  std::string name;

  [[nodiscard]] std::size_t col_width(const ColumnOptions &defaults = {}) const;

  [[nodiscard]] auto format_header(const ColumnOptions &defaults = {},
                                   const std::optional<std::size_t> &width = {}) const;

  [[nodiscard]] auto format_row(std::size_t i, const ColumnOptions &defaults = {},
                                const std::optional<std::size_t> &width = {}) const;

  explicit Column(std::string name, std::string header_text = "", long column_group_idx = 0,
                  std::optional<std::size_t> min_left_padding = {},
                  std::optional<std::size_t> float_precision = {},
                  std::optional<std::string> fmt_sign = {});

  // Actual Data in Column.
  std::vector<double> data;

  // Pretty text to print in file for column header.
  std::string header_text;

  // Index to group column into blocks, to verify common cursor.
  // We assume that column groups are contiguous in table.
  long column_group_idx = 0;

  // Column-wise printing options that overwrite default.
  std::optional<std::size_t> min_left_padding;
  std::optional<std::size_t> float_precision;
  std::optional<std::string> fmt_sign;

  // Quick-fix since leading column of eig is int stored as double (rather then implementing
  // a templated & type erased solution).
  bool print_as_int = false;

  // A text column (lane L1: the coverage and regime status columns; a value holds no
  // comma): the cells are `text`; `data` holds a NaN per row, so that the row count is
  // the numeric columns'.
  bool print_as_text = false;
  std::vector<std::string> text;

  static Column Text(std::string name, std::string header_text = "",
                     long column_group_idx = 0)
  {
    Column column(std::move(name), std::move(header_text), column_group_idx);
    column.print_as_text = true;
    return column;
  }

  // An INTEGER index / count column (OI-PATCH-ENERGY-CSV-INDEX-PRECISION, fix round P2,
  // decision 1265): printed as an integer, exactly, whatever its size. The former idiom
  // Column(name, header, 0, 0, 2, "") printed an index through the 3-significant-digit
  // float form ("1.24e+02" for 124), so indices beyond 999 collapsed on a join.
  static Column Integer(std::string name, std::string header_text = "",
                        long column_group_idx = 0)
  {
    Column column(std::move(name), std::move(header_text), column_group_idx, 0);
    column.print_as_int = true;
    return column;
  }

  [[nodiscard]] inline std::size_t n_rows() const { return data.size(); }

  // Convenience operator at higher level.
  inline auto &operator<<(double val)
  {
    data.emplace_back(val);
    return *this;
  }

  inline auto &operator<<(std::string val)
  {
    text.emplace_back(std::move(val));
    data.emplace_back(std::numeric_limits<double>::quiet_NaN());
    return *this;
  }
};

class Table
{
  // Column-wise mini-table for storing data and and printing to csv file for doubles.
  // Future: allow int and other output, allow non-owning memory via span.
  std::vector<Column> cols;

  // Map of column name to column index to avoid duplicate column names and allow
  // fast retrieval by name. The transparent std::less<> lets lookups take a
  // std::string_view without building a std::string (an unordered_map needs C++20 for
  // that).
  std::map<std::string, std::size_t, std::less<>> name_to_index;

  // Cache value to reserve vector space by default.
  std::size_t reserve_n_rows = 0;

public:
  Table() = default;
  // `text_columns` (lane L1, review m-2): a column whose FIRST cell is not a number is read
  // as a text column (the coverage Type / status columns of the output tables); off by
  // default, so that every product reader (library matrices, restart reloads) refuses a
  // non-numeric cell as before.
  explicit Table(std::string_view table_str,
                 std::optional<std::string_view> print_col_separator_ = std::nullopt,
                 std::optional<std::string_view> print_row_separator_ = std::nullopt,
                 bool text_columns = false);

  // Default column options; can be overwritten column-wise.
  ColumnOptions col_options = {};

  // Global printing options.
  std::string_view print_col_separator{",", 1};
  std::string_view print_row_separator{"\n", 1};

  // Table properties.

  [[nodiscard]] bool empty() const { return cols.empty(); }
  [[nodiscard]] std::size_t n_cols() const { return cols.size(); }
  [[nodiscard]] std::size_t n_rows() const;

  // Rows that every column has data for. These will never be revised by a later excitation
  // pass, so they can be written to disk and forgotten.
  [[nodiscard]] std::size_t n_complete_rows() const;

  void reserve(std::size_t n_rows, std::size_t n_cols);

  // Insert columns: map like interface.
  bool insert(Column &&column);
  template <typename... Args>
  bool insert(Args &&...args)
  {
    return insert(Column(std::forward<Args>(args)...));
  }

  // Check if a column with the given name exists.
  [[nodiscard]] bool has(std::string_view name) const
  {
    return name_to_index.contains(name);
  }

  // Rebuild the name index from the columns, for callers that reassign Column::name
  // directly rather than going through insert.
  void RebuildNameIndex();

  // Access columns via vector position or column name.
  inline Column &operator[](std::size_t idx) { return cols.at(idx); }
  Column &operator[](std::string_view name);

  inline auto begin() { return cols.begin(); }
  inline auto end() { return cols.end(); }
  inline auto cbegin() const { return cols.begin(); }
  inline auto cend() const { return cols.end(); }

  // Formatting and Printing Options.
  template <typename T>
  void append_header(T &buf) const;

  template <typename T>
  void append_row(T &buf, std::size_t row_j) const;

  [[nodiscard]] std::string format_header() const;

  [[nodiscard]] std::string format_row(std::size_t j) const;

  [[nodiscard]] std::string format_table() const;
};

// Wrapper for storing Table to csv file.

class TableWithCSVFile
{
  std::string csv_file_fullpath_;
  // AppendRowsAndClear's state: whether its first call (the truncating one, with the
  // header) happened, and the rows written so far.
  bool append_started_ = false;
  std::size_t appended_rows_ = 0;

  // Number of rows already written to the file, so appends never rewrite or duplicate.
  std::size_t rows_on_disk_ = 0;

  // Set once the table has held a partially filled row. A whole-file write of such a table
  // leaves NULL cells on disk, and restart validation reads the fill state back from them,
  // so from then on only whole-file writes are safe.
  bool wrote_partial_rows_ = false;

public:
  Table table = {};

  TableWithCSVFile() = default;
  explicit TableWithCSVFile(std::string csv_file_fullpath, bool load_existing_file = false,
                            bool text_columns = false);

  std::string_view get_csv_filepath() const { return {csv_file_fullpath_}; }

  void WriteFullTableTrunc();

  // Append the rows that no later excitation pass will revise. Falls back to
  // WriteFullTableTrunc whenever the rows already on disk could still be revised.
  void WriteTableIncremental();

  // Write the table's rows to the file and clear them (the columns kept): the FIRST call
  // truncates the file and writes the header, every later call appends. After n calls the
  // file holds header + the rows of every call in order = WriteFullTableTrunc()'s bytes
  // for the whole table (a column's width is data-independent: Column::col_width), so a
  // table too large to hold is written in pieces. Not to be mixed with WriteFullTableTrunc
  // on the same object.
  // Nor with WriteTableIncremental: each table uses ONE of the two incremental writers
  // (checked at run time).
  void AppendRowsAndClear();

  [[nodiscard]] std::size_t appended_rows() const { return appended_rows_; }
};

}  // namespace palace

#endif  // PALACE_UTILS_TABLECSV_HPP
