// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_NPY_ARRAY_HPP
#define PALACE_UTILS_NPY_ARRAY_HPP

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <map>
#include <stdexcept>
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
// padded to 64 bytes), so a file NumPy wrote formats back to the same bytes. A file that
// cannot be read throws std::runtime_error, in every build (MFEM_VERIFY would end a build
// whose MFEM does not throw, as the product image's: the store reader refuses by name).
// ParseNpyHeader reads the header alone (descr, order and shape; no data).
NpyArray ParseNpy(std::string_view file);
NpyArray ParseNpyHeader(std::string_view file);
std::string FormatNpy(const NpyArray &array);

// Every member of a .npz file (a ZIP archive of .npy files, stored or deflated, as
// numpy.savez and numpy.savez_compressed write it), by name without '.npy': ReadNpzFiles
// gives each member's .npy file as stored, ReadNpz its array. Each member's size and CRC-32
// are checked; a deflated member needs a build with zlib.
std::map<std::string, std::string> ReadNpzFiles(const fs::path &path);
std::map<std::string, NpyArray> ReadNpz(const fs::path &path);

// ReadNpzFiles' inverse, numpy.savez's form (numpy.load reads it): each .npy file as the
// STORED member '<name>.npy', in name order, with its CRC-32; version 2.0, no flag, every
// date the first of 1980, no extra field: the same files give the same bytes. NO ZIP64 IS
// WRITTEN: 65,535 members or more, a member, an offset or the archive at 4 GiB or more
// throws NpzLimitError naming it (a limit, never a partial archive).
struct NpzLimitError : std::length_error
{
  using std::length_error::length_error;
};
std::string FormatNpzFiles(const std::map<std::string, std::string> &files);

// THE HARDENED READ of the stored library (schema page F1, F7): every member of a .npz in
// its central directory's order, a repeated name listed again: its name ('.npy' kept), its
// ZIP method (0 stored, 8 deflated), whether its bytes were unpacked (a stored member; a
// deflated one in a build with zlib) and, if so, whether their size and CRC-32 match its
// entry; a member whose local header is not its own (its signature or name not the central
// entry's: the reference tool's CRC; ruling P7-R46) is listed unpacked and not intact. A
// damaged archive (no end record, a ZIP64 end record, an entry, a local header or a member
// past the file's end, an encrypted member) throws std::runtime_error.
struct NpzMember
{
  std::string name;
  std::uint64_t method = 0;
  bool unpacked = false, intact = false;
  std::string file;
};
std::vector<NpzMember> ReadNpzMembers(const fs::path &path);
// ReadNpzMembers in its two steps, for a caller that checks the file's bytes before they
// are parsed (the store read's sha256 of an archive: one read of the file): ReadNpzBytes,
// the file's bytes by one read (std::runtime_error where it cannot be opened), and
// NpzMembersOfBytes, ReadNpzMembers' parse of those bytes (`path` names them in its
// errors).
std::string ReadNpzBytes(const fs::path &path);
std::vector<NpzMember> NpzMembersOfBytes(const std::string &file, const fs::path &path);
// The NPY header (descr, order, shape; no data) of one STORED member of a .npz, by its full
// name ('T.npy'), reading the end record, the central directory, the member's local header
// and its NPY header alone: never the archive whole (review MINOR-7 of lane idv2-p7c2: the
// work of an owner block from T's rows). A damaged archive, a member missing or not
// stored, or its local header not its own (signature or name) throws std::runtime_error.
NpyArray ReadNpzMemberHeader(const fs::path &path, const std::string &member);

// The bytes of the binary file `in` opened on `path` (at its start), by one read of the
// file system's size of `path`: that size is the read's hint only, and what a wrong hint
// leaves is read to the stream's end as a character-by-character read would, so the bytes
// are that read's in every case (a hint too large ends at the file's end).
std::string StreamBytes(std::ifstream &in, const fs::path &path);

// Write one .npy file through the checked writer (utils/outputfile.hpp): not collective.
void WriteNpy(const fs::path &path, const NpyArray &array);

// The ends where product code takes and gives arrays: a copy of the bits of a '<f8', '<i4'
// or '|u1' C-order array (anything else is refused by name: std::runtime_error), and the
// array of given binary64 values.
std::vector<double> Float64Values(const NpyArray &array);
std::vector<std::int32_t> Int32Values(const NpyArray &array);
std::vector<std::uint8_t> UInt8Values(const NpyArray &array);
NpyArray Float64Array(const std::vector<std::size_t> &shape,
                      const std::vector<double> &values);

}  // namespace palace::npy

#endif  // PALACE_UTILS_NPY_ARRAY_HPP
