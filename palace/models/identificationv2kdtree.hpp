// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_KDTREE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_KDTREE_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include "models/identificationv2geometry.hpp"

namespace palace::identv2
{

//
// THE k-d TREE of identification v2, moved unchanged from P1's identificationv2edges.cpp
// (package P2, ruling P2-R1; design note 2.3): the edge stage's candidate search and the
// statement's context prefilter (a ball query is Visit(q, q, reach + gL), the guarded
// distance deciding). Its arithmetic holds no product-sum (comparisons, differences, the
// slab test's quotients), so floating-point contraction cannot move it; it is included by
// the contraction-off units only.
//

// Whether the segment [A, B] meets the box [lo - pad, hi + pad] (the slab test).
inline bool SegmentMeetsBox(const Point3 &A, const Point3 &B, const Point3 &lo,
                            const Point3 &hi, double pad)
{
  double s0 = 0.0, s1 = 1.0;
  for (int k = 0; k < 3; k++)
  {
    const double a = A[k], d = B[k] - A[k], l = lo[k] - pad, h = hi[k] + pad;
    if (d == 0.0)
    {
      if (a < l || a > h)
      {
        return false;
      }
      continue;
    }
    const double t0 = (l - a) / d, t1 = (h - a) / d;
    s0 = std::max(s0, std::min(t0, t1));
    s1 = std::min(s1, std::max(t0, t1));
    if (s0 > s1)
    {
      return false;
    }
  }
  return true;
}

// A static k-d tree over the candidate nodes of the subdivision (design note 1.3 (d),
// MINOR-5): median splits on the widest axis, leaves of at most 8 nodes, so that a long
// edge of the air box visits the few cells along its own face and not the chip's.
class KdTree
{
public:
  KdTree(const std::vector<Point3> &point, std::vector<std::int64_t> ids)
    : point(point), id(std::move(ids))
  {
    if (!id.empty())
    {
      Build(0, id.size());
    }
  }

  // Calls f(node id) for every node in a cell whose box, widened by pad, meets [A, B].
  template <typename F>
  void Visit(const Point3 &A, const Point3 &B, double pad, F &&f) const;

private:
  struct Cell
  {
    Point3 lo, hi;
    std::size_t begin, end, left = 0, right = 0;  // children: 0 = a leaf
  };
  const std::vector<Point3> &point;
  std::vector<std::int64_t> id;
  std::vector<Cell> cell;
  std::size_t Build(std::size_t begin, std::size_t end);
};

inline std::size_t KdTree::Build(std::size_t begin, std::size_t end)
{
  const std::size_t c = cell.size();
  cell.push_back({point[id[begin]], point[id[begin]], begin, end});
  for (std::size_t i = begin; i < end; i++)
  {
    for (int k = 0; k < 3; k++)
    {
      cell[c].lo[k] = std::min(cell[c].lo[k], point[id[i]][k]);
      cell[c].hi[k] = std::max(cell[c].hi[k], point[id[i]][k]);
    }
  }
  if (end - begin > 8)
  {
    const Point3 span = {cell[c].hi[0] - cell[c].lo[0], cell[c].hi[1] - cell[c].lo[1],
                         cell[c].hi[2] - cell[c].lo[2]};
    const int axis =
        (span[0] >= span[1] && span[0] >= span[2]) ? 0 : (span[1] >= span[2] ? 1 : 2);
    const std::size_t mid = begin + (end - begin) / 2;
    std::nth_element(
        id.begin() + begin, id.begin() + mid, id.begin() + end,
        [&](std::int64_t a, std::int64_t b)
        { return std::make_pair(point[a][axis], a) < std::make_pair(point[b][axis], b); });
    const std::size_t left = Build(begin, mid), right = Build(mid, end);
    cell[c].left = left;
    cell[c].right = right;
  }
  return c;
}

template <typename F>
void KdTree::Visit(const Point3 &A, const Point3 &B, double pad, F &&f) const
{
  std::array<std::size_t, 256> stack;
  std::size_t depth = 0;
  if (!cell.empty())
  {
    stack[depth++] = 0;
  }
  while (depth > 0)
  {
    const Cell &c = cell[stack[--depth]];
    if (!SegmentMeetsBox(A, B, c.lo, c.hi, pad))
    {
      continue;
    }
    if (c.left == 0)
    {
      for (std::size_t i = c.begin; i < c.end; i++)
      {
        f(id[i]);
      }
    }
    else
    {
      stack[depth++] = c.left;
      stack[depth++] = c.right;
    }
  }
}

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_KDTREE_HPP
