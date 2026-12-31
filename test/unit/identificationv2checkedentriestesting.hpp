// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The store read's checked entries of a test store (CheckedEntries), for a route or a
// rank's index rows made by hand in a unit file: what the index rows of a rank's builds and
// the section pass's files come from.

#ifndef PALACE_TEST_UNIT_IDENTIFICATION_V2_CHECKED_ENTRIES_TESTING_HPP
#define PALACE_TEST_UNIT_IDENTIFICATION_V2_CHECKED_ENTRIES_TESTING_HPP

#include <filesystem>
#include <map>
#include <set>
#include <string>
#include "models/identificationv2field.hpp"

namespace palace::identv2
{

// A JSON-only read of every build `store`'s index lists (WireLookup's root reads the served
// ones alone; a unit file may ask any): each one it accepts as its checked entry, with its
// files read now.
inline CheckedEntries StoreReadCheckedEntries(const std::filesystem::path &store,
                                              StoreReadOptions options)
{
  options.json_only = true;
  const StoreIndex index = ReadStoreIndex(store, options);
  std::map<std::string, int> listed;
  for (const auto &row : index.rows)
  {
    listed[row.name]++;
  }
  CheckedEntries checked;
  std::set<std::string> names;
  for (const auto &row : index.rows)
  {
    const auto build = ReadStoredBuild(store, index, row, listed[row.name] > 1, options);
    if (!build.refusal)
    {
      checked.emplace(row.name, CheckedEntryOf(build));
      names.insert(row.name);
    }
  }
  std::map<std::string, EntryFiles> none;
  KeepEntryFiles(checked, store, names, none);
  return checked;
}

}  // namespace palace::identv2

#endif  // PALACE_TEST_UNIT_IDENTIFICATION_V2_CHECKED_ENTRIES_TESTING_HPP
