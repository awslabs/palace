// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_BLR_SYMMETRIC_HPP
#define PALACE_LINALG_BLR_SYMMETRIC_HPP

#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <memory>
#include <utility>
#include <vector>
#include <mpi.h>

namespace palace
{

//
// Clusters of points that lie together: a permutation of the points, the points of each
// cluster consecutive in it from offset[i] (offset ends with the number of points), and the
// cluster of each point and its place there.
//
struct PointClusters
{
  std::vector<int> perm, offset, cluster, place;

  PointClusters() = default;
  PointClusters(std::vector<int> &&perm, std::vector<int> &&offset);

  // Whether offset (ascending, from 0 to the number of points) and perm (each point once)
  // are those of clusters.
  static bool Valid(const std::vector<int> &perm, const std::vector<int> &offset);

  int Size() const { return offset.empty() ? 0 : static_cast<int>(offset.size()) - 1; }
  int Length(int i) const { return offset[i + 1] - offset[i]; }
};

// Clusters of at most leaf points: each set split at the median of its longest extent until
// it holds no more.
PointClusters BisectPoints(const std::vector<std::array<double, 3>> &points, int leaf);

//
// The blocks (i, j), i >= j, of a symmetric matrix on clusters of its rows and columns (the
// rows of cluster i and the columns of cluster j), in order by j, then i, and the processes
// of comm holding them: the order cut into ranges of about equal entries, the same for
// every matrix on those clusters and processes, so that such matrices combine block by
// block.
//
class BlrLayout
{
public:
  BlrLayout(MPI_Comm comm, PointClusters &&clusters);

  MPI_Comm GetComm() const { return comm; }
  const PointClusters &Clusters() const { return clusters; }

  // The number of blocks and the clusters (i, j) of block b of the order.
  long long NumBlocks() const { return first.back(); }
  std::array<int, 2> Block(long long b) const;

  // The first block of process q (q up to the number of processes, the last one
  // NumBlocks()); those of this process are from LocalFirst() to LocalEnd().
  long long First(int q) const { return first[q]; }
  long long LocalFirst() const { return first[rank]; }
  long long LocalEnd() const { return first[rank + 1]; }

  // The blocks of this process, dense(b, D) setting D to block b of the order (m x n,
  // column-major), added onto a target through a map of the DOFs: each entry S_ab adds
  // c_ga c_hb S_ab to the entries (g, h) and, off the diagonal blocks, (h, g) of the
  // target, for the (g, c_ga) of to[a] and the (h, c_hb) of to[b] (to empty: g = a and h =
  // b with coefficients 1). The process owner(g, h) holds the target entry (g, h), at
  // index(g, h) of its local part y, real or complex. Collective.
  template <typename V>
  void ToTarget(const std::function<void(long long, std::vector<V> &)> &dense,
                const std::vector<std::vector<std::pair<int, double>>> &to,
                const std::function<int(int, int)> &owner,
                const std::function<std::size_t(int, int)> &index, std::vector<V> &y) const;

private:
  template <typename T>
  friend class BlrSymmetric;

  MPI_Comm comm;
  int rank;
  PointClusters clusters;
  std::vector<long long> first;
  std::vector<std::size_t> local_start;

  // The order of block (i, j), and the process holding it.
  long long Order(int i, int j) const;
  int Owner(int i, int j) const;

  // The dense blocks of this process (m x n, column-major, concatenated in order, block b
  // from LocalStart(b)) of a matrix of which each process holds the share of its lower
  // triangle (see TriangleShare). Collective.
  std::size_t LocalStart(long long b) const { return local_start[b - LocalFirst()]; }
  template <typename T>
  std::vector<T> DenseBlocks(const std::vector<T> &share) const;
};

//
// A symmetric matrix in block low-rank form on a BlrLayout, the blocks of this process: an
// off-diagonal one U S within a threshold in the spectral norm (U of r orthonormal columns,
// see CompressTile), or dense where its rank would exceed half its size; a diagonal one
// dense.
//
template <typename T>
class BlrSymmetric
{
public:
  // A block of m x n: its rank r and U (m x r) then S (r x n), column-major, or r = -1 and
  // the dense block (m x n, column-major).
  struct Block
  {
    int rank = -1;
    std::vector<T> data;
  };
  // The entries of the data of a block of m x n of rank r.
  static std::size_t BlockEntries(int m, int n, int r)
  {
    return static_cast<std::size_t>((r < 0) ? m * static_cast<long long>(n)
                                            : r * static_cast<long long>(m + n));
  }

  BlrSymmetric() = default;

  // From the share of this process of the lower triangle of the matrix (see
  // TriangleShare), its off-diagonal blocks compressed within thr. Collective.
  BlrSymmetric(std::shared_ptr<const BlrLayout> layout, const std::vector<T> &share,
               double thr);

  // The blocks of this process, in order.
  BlrSymmetric(std::shared_ptr<const BlrLayout> layout, std::vector<Block> &&blocks);

  const BlrLayout &Layout() const { return *layout; }
  const std::vector<Block> &Blocks() const { return blocks; }

  // The entries of the blocks of this process as held.
  std::size_t Entries() const;

  // D += a times block b of the order (of this process), dense (m x n, column-major): V is
  // T or, for a real matrix, complex.
  template <typename V>
  void AddBlock(long long b, V a, std::vector<V> &D) const;

  // y += S x for x on all the rows (in the order of the matrix, not of the clusters), from
  // the blocks of this process: summed over the processes, the product. V is T or, for a
  // real matrix, complex.
  template <typename V>
  void AddMult(const std::vector<V> &x, std::vector<V> &y) const;

private:
  std::shared_ptr<const BlrLayout> layout;
  std::vector<Block> blocks;
};

}  // namespace palace

#endif  // PALACE_LINALG_BLR_SYMMETRIC_HPP
