// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_UNIT_IDENTIFICATION_V2_SERVED_BITS_TESTING_HPP
#define PALACE_TEST_UNIT_IDENTIFICATION_V2_SERVED_BITS_TESTING_HPP

#include <cstring>
#include <map>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include "models/identificationv2servingenergies.hpp"

namespace palace::identv2
{

// A served pass's records and runs as one string of their members' bits (a double by its
// bits: two passes are equal to the bit where their strings are), every vector led by its
// size. The unit cases of the section pass's groups compare a pass in groups with one call,
// in double parentheses (CHECK((x == y))): a failure prints no bytes.
class ServedBits
{
public:
  template <typename T>
  ServedBits &Put(const T &x)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    out.append(reinterpret_cast<const char *>(&x), sizeof(T));
    return *this;
  }
  ServedBits &Put(const std::string &x)
  {
    Put(x.size());
    out += x;
    return *this;
  }
  template <typename T>
  ServedBits &Put(const std::vector<T> &v)
  {
    Put(v.size());
    for (const auto &x : v)
    {
      Put(x);
    }
    return *this;
  }
  template <typename K, typename V>
  ServedBits &Put(const std::pair<K, V> &p)
  {
    Put(p.first);
    return Put(p.second);
  }
  template <typename K, typename V>
  ServedBits &Put(const std::map<K, V> &m)
  {
    Put(m.size());
    for (const auto &[k, v] : m)
    {
      Put(k), Put(v);
    }
    return *this;
  }
  ServedBits &Put(const ServedEnergies &s)
  {
    Put(s.records.size());
    for (const auto &g : s.records)
    {
      const auto &r = g.record;
      Put(r.owner), Put(r.row), Put(r.field.field), Put(r.field.part), Put(r.by),
          Put(r.word);
      Put(r.served), Put(r.thin), Put(r.cell_device), Put(r.cell_device_d), Put(r.cell_bar);
      Put(r.cell_stored), Put(r.pieces_without_d), Put(r.residual), Put(r.departure);
      Put(g.run), Put(g.units), Put(g.cell_word), Put(g.cell_device_evaluated),
          Put(g.holds);
      Put(g.pieces);
    }
    Put(s.runs.size());
    for (const auto &r : s.runs)
    {
      Put(r.run), Put(r.owner), Put(r.by), Put(r.build), Put(r.word), Put(r.clipped);
      Put(r.clipped_weight), Put(r.raw_intervals), Put(r.raw_length), Put(r.ends);
      Put(r.contact), Put(r.spread), Put(r.sliver), Put(r.unread_runs);
      Put(r.unread_places), Put(r.blind_groups);
    }
    return *this;
  }
  std::string out;
};

}  // namespace palace::identv2

#endif  // PALACE_TEST_UNIT_IDENTIFICATION_V2_SERVED_BITS_TESTING_HPP
