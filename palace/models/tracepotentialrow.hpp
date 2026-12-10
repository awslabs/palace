// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_TRACE_POTENTIAL_ROW_HPP
#define PALACE_MODELS_TRACE_POTENTIAL_ROW_HPP

#include <charconv>
#include <cstddef>
#include <system_error>
#include <vector>

namespace palace
{

// The numbers of one row of a prescribed potential trace file whose characters are all
// those of plain decimal numbers (digits, a sign, a point, an exponent) and separators
// (commas, blanks, tabs, a carriage return), each converted by std::from_chars: appended to
// data, and true. Any other row (a header, a comment after the data, inf or nan, a token
// std::from_chars does not take whole, a number out of range): false, data as it was, and
// the caller parses the row by the stream (commas made blanks, operator>> to the first
// failure). For a row taken here that stream parse gives the same doubles to the bit: the
// tokens are the same (the same separators; a token std::from_chars takes whole is one
// number for the stream too) and both conversions round correctly to the nearest double
// (std::from_chars by the standard, the stream's num_get by strtod). It is about five times
// faster than the stream on a library leg's trace files, which every process parses.
inline bool ParsePlainTraceRow(const char *first, const char *last,
                               std::vector<double> &data)
{
  const auto separator = [](char c)
  { return c == ',' || c == ' ' || c == '\t' || c == '\r'; };
  const auto digit = [](char c) { return c >= '0' && c <= '9'; };
  for (const char *c = first; c < last; c++)
  {
    if (!separator(*c) && !digit(*c) && *c != '+' && *c != '-' && *c != '.' && *c != 'e' &&
        *c != 'E')
    {
      return false;
    }
  }
  const std::size_t size = data.size();
  while (first < last)
  {
    if (separator(*first))
    {
      first++;
      continue;
    }
    const char *end = first;
    while (end < last && !separator(*end))
    {
      end++;
    }
    // std::from_chars takes no plus sign; the stream takes one before a digit or a point.
    const char *number = first;
    if (*number == '+' && end - number > 1 && (digit(number[1]) || number[1] == '.'))
    {
      number++;
    }
    double value;
    const auto [ptr, ec] = std::from_chars(number, end, value);
    if (ec != std::errc() || ptr != end)
    {
      data.resize(size);
      return false;
    }
    data.push_back(value);
    first = end;
  }
  return true;
}

}  // namespace palace

#endif  // PALACE_MODELS_TRACE_POTENTIAL_ROW_HPP
