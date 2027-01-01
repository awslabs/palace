// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// npy::StreamBytes, the library's files read by one sized read: the bytes of a
// character-by- character read of the file for every size and every hint (the size of the
// file named, right, too small, too large, empty, or none), so a stale or wrong size never
// changes them.

#include <cstdint>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "utils/npyarray.hpp"

namespace palace
{

namespace
{

// size pseudo-random bytes (every byte value among them, NUL and 0x1A included).
std::string Bytes(std::size_t size, std::uint32_t seed)
{
  std::string bytes(size, '\0');
  for (std::size_t i = 0; i < size; i++)
  {
    seed = seed * 1664525u + 1013904223u;
    bytes[i] = static_cast<char>(seed >> 24);
  }
  return bytes;
}

void Write(const fs::path &path, const std::string &bytes)
{
  std::ofstream out(path, std::ios::binary);
  out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "NpyArray StreamBytes equals a character read for every size and hint",
                 "[npyarray][Serial]")
{
  const std::vector<std::size_t> sizes = {0,    1,    2,         7,
                                          4096, 4097, 65536 + 3, (1u << 20) + 1};
  std::size_t cases = 0, different = 0;
  for (std::size_t n = 0; n < sizes.size(); n++)
  {
    const std::size_t size = sizes[n];
    const fs::path file = temp_dir / ("file-" + std::to_string(n) + ".bin");
    Write(file, Bytes(size, 17u + static_cast<std::uint32_t>(n)));
    std::string expected;
    {
      std::ifstream in(file, std::ios::binary);
      expected.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    }
    REQUIRE(expected.size() == size);
    // Ten hints: the file itself, files one byte shorter and longer, half and twice its
    // size, empty, one byte, a page, much larger, and a path that does not exist.
    const std::vector<std::size_t> hint_sizes = {
        size,    (size > 0) ? size - 1 : 0, size + 1, size / 2, 2 * size + 5, 0, 1, 4096,
        3u << 20};
    std::vector<fs::path> hints;
    for (std::size_t h = 0; h < hint_sizes.size(); h++)
    {
      const fs::path hint = temp_dir / ("hint-" + std::to_string(h) + ".bin");
      Write(hint, std::string(hint_sizes[h], 'h'));
      hints.push_back((h == 0) ? file : hint);
    }
    hints.push_back(temp_dir / "none.bin");
    for (const fs::path &hint : hints)
    {
      std::ifstream in(file, std::ios::binary);
      REQUIRE(in);
      different += (npy::StreamBytes(in, hint) == expected) ? 0 : 1;
      cases++;
    }
  }
  CHECK(cases == 80);
  CHECK(different == 0);
}

// ReadNpzMembers in its two steps (the store read's archive hashed from the bytes it
// parses): ReadNpzBytes gives the file's bytes, NpzMembersOfBytes of them ReadNpzMembers'
// members; a path that cannot be opened is told as ReadNpzMembers tells it.
TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "NpyArray ReadNpzMembers in two steps: the file's bytes, then their members",
    "[npyarray][Serial]")
{
  const fs::path file = temp_dir / "two.npz";
  const std::string archive =
      npy::FormatNpzFiles({{"a", Bytes(7, 3u)}, {"b", Bytes(70000, 5u)}});
  Write(file, archive);
  const std::string bytes = npy::ReadNpzBytes(file);
  CHECK(bytes == archive);
  const auto whole = npy::ReadNpzMembers(file);
  const auto steps = npy::NpzMembersOfBytes(bytes, file);
  REQUIRE(whole.size() == 2);
  REQUIRE(steps.size() == whole.size());
  for (std::size_t i = 0; i < whole.size(); i++)
  {
    CHECK(steps[i].name == whole[i].name);
    CHECK(steps[i].method == whole[i].method);
    CHECK((steps[i].unpacked && steps[i].intact) == (whole[i].unpacked && whole[i].intact));
    CHECK(steps[i].file == whole[i].file);
  }
  CHECK(whole[1].file == Bytes(70000, 5u));
  std::string told[2];
  const fs::path none = temp_dir / "none.npz";
  try
  {
    npy::ReadNpzMembers(none);
  }
  catch (const std::runtime_error &e)
  {
    told[0] = e.what();
  }
  try
  {
    npy::ReadNpzBytes(none);
  }
  catch (const std::runtime_error &e)
  {
    told[1] = e.what();
  }
  CHECK(!told[0].empty());
  CHECK(told[1] == told[0]);
}

}  // namespace palace
