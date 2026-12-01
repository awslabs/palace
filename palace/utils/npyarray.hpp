// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_NPY_ARRAY_HPP
#define PALACE_UTILS_NPY_ARRAY_HPP

#include <cstddef>
#include <map>
#include <string>
#include <string_view>
#include <vector>
#include "utils/filesystem.hpp"

namespace palace::npy
{

//
// NumPy's own array files, read and written bit for bit: the test bridge of identification
// v2 (developer only, no configuration option). Unit tests feed the curve suite's stored
// binary64 arrays to product code through it unchanged (no text, no scaling), and a stage
// of identification v2 dumps its arrays through it for NumPy to read back exactly.
//

// One array as a .npy file holds it: the dtype string ('<f8' = little-endian binary64), the
// memory order, the shape and the raw bytes of the elements, never converted.
struct NpyArray
{
  std::string descr;
  bool fortran_order = false;
  std::vector<std::size_t> shape;
  std::string data;
};

// A .npy file (format 1.0, 2.0 or 3.0) <-> NpyArray. FormatNpy writes NumPy's own header
// (format 1.0, the keys in sorted order, numpy/lib/format.py's spare space after the shape,
// padded to 64 bytes), so a file NumPy wrote formats back to the same bytes.
NpyArray ParseNpy(std::string_view file);
std::string FormatNpy(const NpyArray &array);

// Every member of a .npz file (a ZIP archive of .npy files, stored or deflated, as
// numpy.savez and numpy.savez_compressed write it), by name without '.npy': ReadNpzFiles
// gives each member's .npy file as stored, ReadNpz its array. Each member's size and CRC-32
// are checked; a deflated member needs a build with zlib.
std::map<std::string, std::string> ReadNpzFiles(const fs::path &path);
std::map<std::string, NpyArray> ReadNpz(const fs::path &path);

// Write one .npy file through the checked writer (utils/outputfile.hpp): not collective.
void WriteNpy(const fs::path &path, const NpyArray &array);

// The two ends where product code takes and gives binary64 arrays: a copy of the bits of a
// '<f8' C-order array (anything else is refused by name), and the array of given values.
std::vector<double> Float64Values(const NpyArray &array);
NpyArray Float64Array(const std::vector<std::size_t> &shape,
                      const std::vector<double> &values);

}  // namespace palace::npy

#endif  // PALACE_UTILS_NPY_ARRAY_HPP
