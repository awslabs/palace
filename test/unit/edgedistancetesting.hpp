// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The answers of a copy of an edge-distance tree (Unpack of Pack, a rank's part or trim,
// a share's tree) against those of a whole tree made without Pack and Unpack: a field that
// Pack writes wrong and Unpack reads back as written leaves the packed forms equal, not
// the answers.

#ifndef PALACE_TEST_UNIT_EDGE_DISTANCE_TESTING_HPP
#define PALACE_TEST_UNIT_EDGE_DISTANCE_TESTING_HPP

#include <array>
#include <cstddef>
#include <cstring>
#include <exception>
#include <random>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "utils/edgedistance.hpp"
#include "utils/geodata.hpp"

namespace palace::edgedistance::testing
{

inline bool SameBits(double a, double b)
{
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

inline bool SameBits(const std::array<double, 3> &a, const std::array<double, 3> &b)
{
  return SameBits(a[0], b[0]) && SameBits(a[1], b[1]) && SameBits(a[2], b[2]);
}

// Segment `index` of `tree`, or nullptr where a trimmed tree did not keep it (that read is
// a named stop, whose text is not printed here).
inline const mesh::BoundaryEdgeSegment *KeptSegment(const EdgeDistanceTree &tree,
                                                    std::size_t index)
{
  mfem::err.Disable();
  const mesh::BoundaryEdgeSegment *segment = nullptr;
  try
  {
    segment = &tree.GetSegment(index);
  }
  catch (const std::exception &)
  {
    segment = nullptr;
  }
  mfem::err.Enable();
  return segment;
}

// The number of answers of `copy` that differ from those of `whole` (a whole tree made
// without Pack and Unpack), bit for bit: the nearest segment and its squared distance at
// `per_region` random points of each of `regions` (where a trim answers as the whole
// tree), and every segment `copy` keeps with its process normal and metadata.
inline std::size_t AnswerDifferences(const EdgeDistanceTree &whole,
                                     const EdgeDistanceTree &copy,
                                     const std::vector<EdgeDistanceTree::QueryBox> &regions,
                                     unsigned seed, int per_region = 25)
{
  if (whole.IsTrimmed() || copy.Size() != whole.Size() ||
      copy.HasProcessNormals() != whole.HasProcessNormals() ||
      copy.HasMetadata() != whole.HasMetadata())
  {
    return 1;
  }
  std::size_t differences = 0;
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  mfem::Vector point(3);
  for (const auto &region : regions)
  {
    for (int k = 0; k < per_region; k++)
    {
      for (int d = 0; d < 3; d++)
      {
        point(d) = region.min[d] + (region.max[d] - region.min[d]) * unit(rng);
      }
      const auto expected = whole.Nearest(point), found = copy.Nearest(point);
      differences += !SameBits(expected.distance_squared, found.distance_squared) ||
                     expected.segment != found.segment ||
                     !SameBits(whole.DistanceSquared(point), copy.DistanceSquared(point));
    }
  }
  std::size_t kept = 0;
  for (std::size_t i = 0; i < whole.Size(); i++)
  {
    const auto *segment = KeptSegment(copy, i);
    if (!segment)
    {
      continue;
    }
    kept++;
    differences += !SameBits(segment->p0, whole.GetSegment(i).p0) ||
                   !SameBits(segment->p1, whole.GetSegment(i).p1);
    if (whole.HasProcessNormals())
    {
      differences += !SameBits(copy.GetProcessNormal(i), whole.GetProcessNormal(i));
    }
    if (whole.HasMetadata())
    {
      const auto &a = copy.GetMetadata(i), &b = whole.GetMetadata(i);
      differences += a.component != b.component || a.chain != b.chain ||
                     a.vertex_types != b.vertex_types ||
                     !SameBits(a.vertex_distances[0], b.vertex_distances[0]) ||
                     !SameBits(a.vertex_distances[1], b.vertex_distances[1]);
    }
  }
  return differences + (kept != copy.KeptSize());
}

// A box with its y and z swapped: a wall's (thin in y) from a flat perimeter's (thin in z).
inline EdgeDistanceTree::QueryBox SwappedYZ(EdgeDistanceTree::QueryBox box)
{
  std::swap(box.min[1], box.min[2]);
  std::swap(box.max[1], box.max[2]);
  return box;
}

}  // namespace palace::edgedistance::testing

#endif  // PALACE_TEST_UNIT_EDGE_DISTANCE_TESTING_HPP
