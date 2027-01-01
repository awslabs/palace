// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "npyarray.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <climits>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <mfem.hpp>
#if defined(MFEM_USE_ZLIB)
#include <zlib.h>
#endif
#include "utils/outputfile.hpp"

// A file that cannot be read throws std::runtime_error with the message, in every build
// (MFEM_VERIFY ends a build whose MFEM does not throw: the store reader refuses by name).
#define NPY_VERIFY(condition, message)              \
  do                                                \
  {                                                 \
    if (!(condition))                               \
    {                                               \
      std::ostringstream npy_message_;              \
      npy_message_ << message;                      \
      throw std::runtime_error(npy_message_.str()); \
    }                                               \
  } while (false)

namespace palace::npy
{

namespace
{

// The unsigned little-endian integer of `bytes` bytes at `at`, inside `text` (checked).
std::uint64_t ReadLittle(std::string_view text, std::size_t at, int bytes, const char *what)
{
  NPY_VERIFY(at <= text.size() && static_cast<std::size_t>(bytes) <= text.size() - at,
             "NumPy file: " << what << " lies past its end!");
  std::uint64_t value = 0;
  for (int i = bytes - 1; i >= 0; i--)
  {
    value = (value << 8) | static_cast<unsigned char>(text[at + i]);
  }
  return value;
}

// The number of elements of a shape (1 for a 0-d array).
std::size_t ElementCount(const std::vector<std::size_t> &shape)
{
  std::size_t count = 1;
  for (const auto n : shape)
  {
    NPY_VERIFY(n == 0 || count <= SIZE_MAX / n, "NumPy file: the shape's count overflows!");
    count *= n;
  }
  return count;
}

// The bytes of one element of a simple dtype string: a byte order ('<', '>', '|' or '='), a
// kind letter and a size ('<f8', '|b1', '<U596': a unicode string of 596 four-byte code
// points). Structured dtypes are refused by name.
std::size_t ItemSize(const std::string &descr)
{
  const bool simple = descr.size() >= 3 && std::strchr("<>|=", descr[0]) &&
                      std::isalpha(static_cast<unsigned char>(descr[1])) &&
                      descr.find_first_not_of("0123456789", 2) == std::string::npos;
  NPY_VERIFY(simple, "NumPy file: dtype '" << descr << "' is not a simple dtype!");
  const std::size_t n = std::stoull(descr.substr(2));
  return descr[1] == 'U' ? 4 * n : n;
}

// The text of the value of `key` in a .npy header dictionary, from its first character to
// the character before `end` (NumPy writes "{'descr': '<f8', 'fortran_order': False,
// 'shape': (48, 2), }").
std::string_view HeaderValue(std::string_view dict, std::string_view key, char end)
{
  const auto at = dict.find("'" + std::string(key) + "':");
  NPY_VERIFY(at != std::string_view::npos, "NumPy file: header without '" << key << "'!");
  auto from = dict.find_first_not_of(' ', at + key.size() + 3);
  NPY_VERIFY(from != std::string_view::npos, "NumPy file: header ends at '" << key << "'!");
  if (end != ',')
  {
    from++;  // past the opening quote or parenthesis
  }
  const auto to = dict.find(end, from);
  NPY_VERIFY(to != std::string_view::npos, "NumPy file: '" << key << "' is not closed!");
  return dict.substr(from, to - from);
}

// The shape as Python writes a tuple: "()", "(48,)", "(48, 2)".
std::string ShapeText(const std::vector<std::size_t> &shape)
{
  std::string text = "(";
  for (std::size_t i = 0; i < shape.size(); i++)
  {
    text += (i > 0 ? ", " : "") + std::to_string(shape[i]);
  }
  return text + (shape.size() == 1 ? ",)" : ")");
}

// The data hold exactly the elements of the shape.
void CheckDataSize(const NpyArray &array)
{
  const std::size_t count = ElementCount(array.shape), item = ItemSize(array.descr);
  NPY_VERIFY((item == 0 || count <= SIZE_MAX / item) && array.data.size() == count * item,
             "NumPy file: " << array.data.size() << " data bytes for shape "
                            << ShapeText(array.shape) << " of '" << array.descr << "'!");
}

// The shape from the text between the tuple's parentheses.
std::vector<std::size_t> ParseShape(std::string_view text)
{
  std::vector<std::size_t> shape;
  std::size_t from = 0;
  while ((from = text.find_first_of("0123456789", from)) != std::string_view::npos)
  {
    const auto to = std::min(text.find_first_not_of("0123456789", from), text.size());
    shape.push_back(std::stoull(std::string(text.substr(from, to - from))));
    from = to;
  }
  return shape;
}

// NumPy's header of format 1.0 (numpy/lib/format.py _write_array_header and _wrap_header):
// the dictionary, spare space for the first (C order) axis to grow to 21 digits, then
// spaces and a newline so that magic, version, length and header fill a multiple of 64.
std::string FormatNpyHeader(const NpyArray &array)
{
  std::string dict = "{'descr': '" + array.descr +
                     "', 'fortran_order': " + (array.fortran_order ? "True" : "False") +
                     ", 'shape': " + ShapeText(array.shape) + ", }";
  if (!array.shape.empty())
  {
    const auto axis = array.fortran_order ? array.shape.back() : array.shape.front();
    dict.append(21 - std::min<std::size_t>(21, std::to_string(axis).size()), ' ');
  }
  const std::size_t length = dict.size() + 1;
  const std::size_t pad = 64 - (8 + 2 + length) % 64;
  MFEM_VERIFY(length + pad <= 65535, "NumPy file: header too long for format 1.0!");
  std::string header = "\x93NUMPY\x01";
  header += '\0';
  header += static_cast<char>((length + pad) & 0xff);
  header += static_cast<char>((length + pad) >> 8);
  return header + dict + std::string(pad, ' ') + "\n";
}

// The CRC-32 of ZIP (IEEE 802.3, reflected, polynomial 0xEDB88320).
std::uint32_t Crc32(std::string_view bytes)
{
  static const auto table = []()
  {
    std::array<std::uint32_t, 256> t{};
    for (std::uint32_t i = 0; i < 256; i++)
    {
      std::uint32_t c = i;
      for (int k = 0; k < 8; k++)
      {
        c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
      }
      t[i] = c;
    }
    return t;
  }();
  std::uint32_t crc = 0xFFFFFFFFu;
  for (const char b : bytes)
  {
    crc = table[(crc ^ static_cast<unsigned char>(b)) & 0xff] ^ (crc >> 8);
  }
  return crc ^ 0xFFFFFFFFu;
}

// The raw deflate stream of a ZIP member, inflated to its stated size (zlib).
std::string Inflate(std::string_view packed, std::size_t size, const std::string &where)
{
  std::string out(size, '\0');
#if defined(MFEM_USE_ZLIB)
  NPY_VERIFY(packed.size() <= UINT_MAX && size <= UINT_MAX,
             where << ": a member above 4 GiB is not read!");
  z_stream z{};
  NPY_VERIFY(inflateInit2(&z, -MAX_WBITS) == Z_OK, where << ": inflateInit2 failed!");
  z.next_in = reinterpret_cast<Bytef *>(const_cast<char *>(packed.data()));
  z.avail_in = static_cast<uInt>(packed.size());
  z.next_out = reinterpret_cast<Bytef *>(out.data());
  z.avail_out = static_cast<uInt>(out.size());
  const int status = inflate(&z, Z_FINISH);
  const auto written = z.total_out;
  inflateEnd(&z);
  NPY_VERIFY(status == Z_STREAM_END && written == size,
             where << ": the deflated data do not inflate to their stated size!");
#else
  static_cast<void>(packed);
  MFEM_ABORT(where << ": a deflated member needs a build with zlib!");
#endif
  return out;
}

// One entry of a ZIP central directory: what is needed to read its member.
struct ZipEntry
{
  std::string name;
  std::uint64_t method, flags, crc, packed_size, size, offset;
};

// The central-directory entry at `at` (ZIP64 sizes and offset from its extra field 0x0001).
ZipEntry ParseZipEntry(std::string_view file, std::size_t at, std::size_t &next)
{
  NPY_VERIFY(ReadLittle(file, at, 4, "a ZIP entry") == 0x02014b50,
             "NumPy .npz: bad ZIP central-directory entry!");
  const auto rd = [&](std::size_t o, int n)
  { return ReadLittle(file, at + o, n, "a ZIP entry"); };
  const std::size_t n_name = rd(28, 2), n_extra = rd(30, 2), n_comment = rd(32, 2);
  NPY_VERIFY(at + 46 + n_name <= file.size(), "NumPy .npz: a ZIP entry lies past its end!");
  ZipEntry e{std::string(file.substr(at + 46, n_name)),
             rd(10, 2),
             rd(8, 2),
             rd(16, 4),
             rd(20, 4),
             rd(24, 4),
             rd(42, 4)};
  for (std::size_t x = at + 46 + n_name; x + 4 <= at + 46 + n_name + n_extra;)
  {
    const auto id = ReadLittle(file, x, 2, "a ZIP extra"),
               len = ReadLittle(file, x + 2, 2, "a ZIP extra");
    std::size_t v = x + 4;
    for (auto *field : {&e.size, &e.packed_size, &e.offset})
    {
      if (id == 0x0001 && *field == 0xFFFFFFFFu)
      {
        *field = ReadLittle(file, v, 8, "a ZIP64 extra");
        v += 8;
      }
    }
    x += 4 + len;
  }
  next = at + 46 + n_name + n_extra + n_comment;
  return e;
}

// Whether the local header at a central entry's offset is that member's own: its ZIP
// signature and its name's bytes are the central entry's (the reference tool's local
// checks; the method read is the central entry's, as the tool reads it: ruling P7-R46).
bool LocalHeaderIsMember(std::string_view file, const ZipEntry &e)
{
  const std::size_t n_name = ReadLittle(file, e.offset + 26, 2, "a ZIP name");
  return ReadLittle(file, e.offset, 4, "a ZIP local header") == 0x04034b50 &&
         n_name == e.name.size() && e.offset + 30 + n_name <= file.size() &&
         file.substr(e.offset + 30, n_name) == e.name;
}

// The packed bytes of a member: its local header read (its own: LocalHeaderIsMember), an
// encrypted member refused, the data inside the file.
std::string_view PackedMember(std::string_view file, const ZipEntry &e,
                              const std::string &where)
{
  NPY_VERIFY(LocalHeaderIsMember(file, e),
             where << ": bad ZIP local header (not its central entry's)!");
  NPY_VERIFY((e.flags & 1) == 0, where << ": an encrypted ZIP member!");
  const std::size_t data = e.offset + 30 +
                           ReadLittle(file, e.offset + 26, 2, "a ZIP name") +
                           ReadLittle(file, e.offset + 28, 2, "a ZIP extra");
  NPY_VERIFY(data <= file.size() && e.packed_size <= file.size() - data,
             where << ": the member lies past the end!");
  return file.substr(data, e.packed_size);
}

// The bytes of a member (stored or deflated), its size and CRC-32 checked.
std::string MemberBytes(std::string_view file, const ZipEntry &e, const std::string &where)
{
  const auto packed = PackedMember(file, e, where);
  NPY_VERIFY(e.method == 0 || e.method == 8,
             where << ": ZIP method " << e.method
                   << " (only stored and deflated are read)!");
  std::string bytes =
      (e.method == 0) ? std::string(packed) : Inflate(packed, e.size, where);
  NPY_VERIFY(bytes.size() == e.size && Crc32(bytes) == e.crc,
             where << ": the member's size or CRC-32 does not match its ZIP entry!");
  return bytes;
}

// A .npy file's header: its array without data, and where the data start.
NpyArray ParseHeader(std::string_view file, std::size_t &start)
{
  NPY_VERIFY(file.size() >= 10 && file.substr(0, 6) == "\x93NUMPY",
             "NumPy file: no NumPy magic string!");
  const auto major = static_cast<unsigned char>(file[6]);
  NPY_VERIFY(major >= 1 && major <= 3, "NumPy file: format " << int(major) << " unknown!");
  const int n_length = (major == 1) ? 2 : 4;
  const std::size_t length = ReadLittle(file, 8, n_length, "the header length");
  start = 8 + n_length + length;
  NPY_VERIFY(start <= file.size(), "NumPy file: the header lies past the end!");
  const auto dict = file.substr(8 + n_length, length);
  NpyArray array;
  array.descr = std::string(HeaderValue(dict, "descr", '\''));
  const auto order = HeaderValue(dict, "fortran_order", ',');
  NPY_VERIFY(order == "False" || order == "True",
             "NumPy file: fortran_order '" << order << "'!");
  array.fortran_order = (order == "True");
  array.shape = ParseShape(HeaderValue(dict, "shape", ')'));
  return array;
}

// Appends v as ZIP's little-endian integer of `bytes` bytes (at most 8).
void PutLittle(std::string &out, std::uint64_t v, int bytes)
{
  for (int i = 0; i < bytes; i++)
  {
    out.push_back(static_cast<char>((v >> (8 * i)) & 0xffu));
  }
}

}  // namespace

NpyArray ParseNpyHeader(std::string_view file)
{
  std::size_t start = 0;
  return ParseHeader(file, start);
}

NpyArray ParseNpy(std::string_view file)
{
  std::size_t start = 0;
  auto array = ParseHeader(file, start);
  array.data = std::string(file.substr(start));
  CheckDataSize(array);
  return array;
}

std::string FormatNpy(const NpyArray &array)
{
  CheckDataSize(array);
  return FormatNpyHeader(array) + array.data;
}

std::string StreamBytes(std::ifstream &in, const fs::path &path)
{
  std::error_code ec;
  const std::uintmax_t hint = fs::file_size(path, ec);
  std::string bytes;
  if (!ec && hint > 0 && hint <= bytes.max_size())
  {
    bytes.resize(static_cast<std::size_t>(hint));
    in.read(bytes.data(), static_cast<std::streamsize>(hint));
    bytes.resize(static_cast<std::size_t>(in.gcount()));
  }
  if (in)  // the hint right or too small: the rest (nothing, as a rule) read as before
  {
    bytes.append(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  }
  return bytes;
}

std::map<std::string, std::string> ReadNpzFiles(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  NPY_VERIFY(in, "NumPy .npz: cannot open " << path << "!");
  const std::string file = StreamBytes(in, path);
  const auto end = file.rfind("PK\x05\x06");
  NPY_VERIFY(end != std::string::npos && end + 22 <= file.size(),
             "NumPy .npz: " << path << " has no ZIP end record!");
  const auto count = ReadLittle(file, end + 10, 2, "the ZIP end record");
  std::size_t at = ReadLittle(file, end + 16, 4, "the ZIP end record");
  NPY_VERIFY(count != 0xFFFF && at != 0xFFFFFFFFu,
             "NumPy .npz: " << path << " needs a ZIP64 end record (not read)!");
  std::map<std::string, std::string> members;
  for (std::uint64_t i = 0; i < count; i++)
  {
    std::size_t next = 0;
    const auto entry = ParseZipEntry(file, at, next);
    at = next;
    const std::string where = path.string() + " member " + entry.name;
    NPY_VERIFY(entry.name.ends_with(".npy"), where << " is not a .npy file!");
    members[entry.name.substr(0, entry.name.size() - 4)] = MemberBytes(file, entry, where);
  }
  return members;
}

std::string FormatNpzFiles(const std::map<std::string, std::string> &files)
{
  constexpr std::uint64_t limit = 0xFFFFFFFFu;  // a 4-byte field at its top means ZIP64
  const auto check = [](bool ok, const std::string &what)
  {
    if (!ok)
    {
      throw NpzLimitError("NumPy .npz: " + what + " needs ZIP64, which is not written");
    }
  };
  check(files.size() < 0xFFFFu, std::to_string(files.size()) + " members");
  std::string out, directory;
  for (const auto &[stem, bytes] : files)
  {
    const std::string name = stem + ".npy";
    check(bytes.size() < limit && out.size() < limit, "the member " + name);
    const std::uint64_t at = out.size(), crc = Crc32(bytes);
    // The local header, then the central entry: version 2.0, no flag, STORED, DOS time 0
    // and date 1980-01-01 (0x21), the CRC-32, both sizes, the name's length, no extra
    // field.
    for (std::string *h : {&out, &directory})
    {
      const bool central = (h == &directory);
      PutLittle(*h, central ? 0x02014b50u : 0x04034b50u, 4);
      PutLittle(*h, central ? 0x00140014u : 0x0014u, central ? 4 : 2);  // made by, needed
      PutLittle(*h, 0, 4);                                              // flags, method
      PutLittle(*h, 0x00210000u, 4);                                    // time, date
      PutLittle(*h, crc, 4);
      PutLittle(*h, bytes.size(), 4);
      PutLittle(*h, bytes.size(), 4);
      PutLittle(*h, name.size(), 4);  // the name's length, no extra field
      if (central)
      {
        h->append(10, '\0');  // comment, disk, internal and external attributes
        PutLittle(*h, at, 4);
      }
      *h += name;
    }
    out += bytes;
  }
  check(out.size() + directory.size() < limit, "the archive");
  const std::uint64_t n = files.size(), at = out.size(), size = directory.size();
  out += directory;
  PutLittle(out, 0x06054b50u, 4);
  PutLittle(out, 0, 4);              // this disk, the directory's disk
  PutLittle(out, n | (n << 16), 4);  // the entries on this disk, and in all
  PutLittle(out, size, 4);
  PutLittle(out, at, 4);
  PutLittle(out, 0, 2);  // no comment
  return out;
}
std::map<std::string, NpyArray> ReadNpz(const fs::path &path)
{
  std::map<std::string, NpyArray> arrays;
  for (const auto &[name, bytes] : ReadNpzFiles(path))
  {
    arrays[name] = ParseNpy(bytes);
  }
  return arrays;
}

std::vector<NpzMember> ReadNpzMembers(const fs::path &path)
{
  return NpzMembersOfBytes(ReadNpzBytes(path), path);
}

std::string ReadNpzBytes(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  NPY_VERIFY(in, "NumPy .npz: cannot open " << path << "!");
  return StreamBytes(in, path);
}

std::vector<NpzMember> NpzMembersOfBytes(const std::string &file, const fs::path &path)
{
  const auto end = file.rfind("PK\x05\x06");
  NPY_VERIFY(end != std::string::npos && end + 22 <= file.size(),
             "NumPy .npz: " << path << " has no ZIP end record!");
  NPY_VERIFY(end < 20 || file.compare(end - 20, 4, "PK\x06\x07") != 0,
             "NumPy .npz: " << path << " holds a ZIP64 end record (not read)!");
  const auto count = ReadLittle(file, end + 10, 2, "the ZIP end record");
  std::size_t at = ReadLittle(file, end + 16, 4, "the ZIP end record");
  NPY_VERIFY(count != 0xFFFF && at != 0xFFFFFFFFu,
             "NumPy .npz: " << path << " needs a ZIP64 end record (not read)!");
  std::vector<NpzMember> members;
  for (std::uint64_t i = 0; i < count; i++)
  {
    std::size_t next = 0;
    const auto entry = ParseZipEntry(file, at, next);
    at = next;
    const std::string where = path.string() + " member " + entry.name;
    if (!LocalHeaderIsMember(file, entry))
    {  // a local header not its own: the member is not intact (the reference tool's CRC)
      members.push_back({entry.name, entry.method, true, false, {}});
      continue;
    }
    const auto packed = PackedMember(file, entry, where);
    NpzMember member{entry.name, entry.method, false, false, {}};
    if (entry.method == 0)
    {
      member.file = std::string(packed);
      member.unpacked = true;
    }
#if defined(MFEM_USE_ZLIB)
    else if (entry.method == 8)
    {
      member.unpacked = true;  // a stream that does not inflate to its size: not intact
      try
      {
        member.file = (entry.size <= 1032 * (packed.size() + 1))
                          ? Inflate(packed, entry.size, where)
                          : "";
      }
      catch (const std::runtime_error &)
      {
        member.file.clear();
      }
    }
#endif
    member.intact = member.unpacked && member.file.size() == entry.size &&
                    Crc32(member.file) == entry.crc;
    members.push_back(std::move(member));
  }
  return members;
}

NpyArray ReadNpzMemberHeader(const fs::path &path, const std::string &member)
{
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  NPY_VERIFY(in, "NumPy .npz: cannot open " << path << "!");
  const std::uint64_t size = static_cast<std::uint64_t>(in.tellg());
  const auto bytes = [&](std::uint64_t at, std::uint64_t n, const char *what)
  {
    NPY_VERIFY(at <= size && n <= size - at,
               "NumPy .npz: " << path << ": " << what << " lies past the end!");
    std::string out(n, '\0');
    in.seekg(static_cast<std::streamoff>(at));
    NPY_VERIFY(in.read(out.data(), static_cast<std::streamsize>(n)),
               "NumPy .npz: " << path << ": " << what << " cannot be read!");
    return out;
  };
  // The end record (22 bytes) and the 20 before it (a ZIP64 locator's place); where the
  // archive holds a comment, the end record's whole reach.
  std::uint64_t tail_at = (size > 42) ? size - 42 : 0;
  auto tail = bytes(tail_at, size - tail_at, "the ZIP end record");
  if (tail.size() < 42 || tail.rfind("PK\x05\x06") != 20)
  {
    tail_at = (size > 65557) ? size - 65557 : 0;
    tail = bytes(tail_at, size - tail_at, "the ZIP end record");
  }
  const auto end = tail.rfind("PK\x05\x06");
  NPY_VERIFY(end != std::string::npos && end + 22 <= tail.size(),
             "NumPy .npz: " << path << " has no ZIP end record!");
  NPY_VERIFY(end < 20 || tail.compare(end - 20, 4, "PK\x06\x07") != 0,
             "NumPy .npz: " << path << " holds a ZIP64 end record (not read)!");
  const auto count = ReadLittle(tail, end + 10, 2, "the ZIP end record"),
             directory_size = ReadLittle(tail, end + 12, 4, "the ZIP end record"),
             directory_at = ReadLittle(tail, end + 16, 4, "the ZIP end record");
  NPY_VERIFY(count != 0xFFFF && directory_at != 0xFFFFFFFFu,
             "NumPy .npz: " << path << " needs a ZIP64 end record (not read)!");
  const auto directory = bytes(directory_at, directory_size, "the ZIP central directory");
  std::size_t at = 0;
  for (std::uint64_t i = 0; i < count; i++)
  {
    std::size_t next = 0;
    const auto e = ParseZipEntry(directory, at, next);
    at = next;
    if (e.name != member)
    {
      continue;
    }
    const std::string where = path.string() + " member " + member;
    NPY_VERIFY(e.method == 0, where << ": a member not stored (its header is not read)!");
    const auto local = bytes(e.offset, 30, "a ZIP local header");
    const std::uint64_t n_name = ReadLittle(local, 26, 2, "a ZIP name");
    NPY_VERIFY(ReadLittle(local, 0, 4, "a ZIP local header") == 0x04034b50 &&
                   n_name == member.size() &&
                   bytes(e.offset + 30, n_name, "a ZIP name") == member,
               where << ": bad ZIP local header (not its central entry's)!");
    const std::uint64_t data =
        e.offset + 30 + n_name + ReadLittle(local, 28, 2, "a ZIP extra");
    const auto lead = bytes(data, std::min<std::uint64_t>(12, e.packed_size), "a header");
    NPY_VERIFY(lead.size() >= 10 && lead.substr(0, 6) == "\x93NUMPY",
               where << ": no NumPy magic string!");
    const int n_length = (static_cast<unsigned char>(lead[6]) == 1) ? 2 : 4;
    NPY_VERIFY(lead.size() >= std::size_t(8 + n_length), where << ": a header cut short!");
    const std::uint64_t length = 8 + n_length + ReadLittle(lead, 8, n_length, "a length");
    NPY_VERIFY(length <= e.packed_size, where << ": the header lies past the member!");
    return ParseNpyHeader(bytes(data, length, "a NumPy header"));
  }
  NPY_VERIFY(false, "NumPy .npz: " << path << " holds no member " << member << "!");
  return {};
}

void WriteNpy(const fs::path &path, const NpyArray &array)
{
  CheckDataSize(array);
  const std::string header = FormatNpyHeader(array);
  WriteOutputFile(path,
                  [&](std::ostream &out)
                  {
                    out.write(header.data(), header.size());
                    out.write(array.data.data(), array.data.size());
                  });
}

namespace
{

// A copy of the bits of a C-order array of dtype `descr` (`what`: its words in the
// message); anything else is refused by name.
template <typename T>
std::vector<T> TypedValues(const NpyArray &array, const char *descr, const char *what)
{
  NPY_VERIFY(array.descr == descr && !array.fortran_order,
             "NumPy file: '" << array.descr << "' "
                             << (array.fortran_order ? "Fortran" : "C")
                             << "-order data are not " << what << " in C order!");
  NPY_VERIFY(sizeof(T) == 1 || std::endian::native == std::endian::little,
             "NumPy file: '" << descr << "' data are read only on a little-endian host!");
  CheckDataSize(array);
  std::vector<T> values(array.data.size() / sizeof(T));
  if (!values.empty())
  {
    std::memcpy(values.data(), array.data.data(), array.data.size());
  }
  return values;
}

}  // namespace

std::vector<double> Float64Values(const NpyArray &array)
{
  return TypedValues<double>(array, "<f8", "little-endian binary64");
}

std::vector<std::int32_t> Int32Values(const NpyArray &array)
{
  return TypedValues<std::int32_t>(array, "<i4", "little-endian 32-bit integers");
}

std::vector<std::uint8_t> UInt8Values(const NpyArray &array)
{
  return TypedValues<std::uint8_t>(array, "|u1", "unsigned bytes");
}

NpyArray Float64Array(const std::vector<std::size_t> &shape,
                      const std::vector<double> &values)
{
  MFEM_VERIFY(std::endian::native == std::endian::little,
              "NumPy file: '<f8' data are written only on a little-endian host!");
  MFEM_VERIFY(ElementCount(shape) == values.size(),
              "NumPy file: " << values.size() << " values for shape " << ShapeText(shape)
                             << "!");
  NpyArray array{"<f8", false, shape, std::string(values.size() * sizeof(double), '\0')};
  if (!values.empty())
  {
    std::memcpy(array.data.data(), values.data(), array.data.size());
  }
  return array;
}

}  // namespace palace::npy
