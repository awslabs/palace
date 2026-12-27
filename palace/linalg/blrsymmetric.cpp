// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "blrsymmetric.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <type_traits>
#include "linalg/denseldlt.hpp"
#include "linalg/lowertriangle.hpp"
#include "utils/communication.hpp"

extern "C"
{
  void dgemm_(const char *, const char *, const int *, const int *, const int *,
              const double *, const double *, const int *, const double *, const int *,
              const double *, double *, const int *);
  void zgemm_(const char *, const char *, const int *, const int *, const int *,
              const std::complex<double> *, const std::complex<double> *, const int *,
              const std::complex<double> *, const int *, const std::complex<double> *,
              std::complex<double> *, const int *);
}

namespace palace
{

PointClusters::PointClusters(std::vector<int> &&p, std::vector<int> &&off)
  : perm(std::move(p)), offset(std::move(off))
{
  MFEM_VERIFY(Valid(perm, offset), "Invalid clusters of points!");
  const int n = static_cast<int>(perm.size());
  cluster.assign(n, -1);
  place.assign(n, -1);
  for (int i = 0; i < Size(); i++)
  {
    for (int k = offset[i]; k < offset[i + 1]; k++)
    {
      cluster[perm[k]] = i;
      place[perm[k]] = k - offset[i];
    }
  }
}

bool PointClusters::Valid(const std::vector<int> &perm, const std::vector<int> &offset)
{
  const int n = static_cast<int>(perm.size());
  if (offset.empty() || offset.front() != 0 || offset.back() != n ||
      !std::ranges::is_sorted(offset))
  {
    return false;
  }
  std::vector<char> seen(n, 0);
  for (int g : perm)
  {
    if (g < 0 || g >= n || seen[g])
    {
      return false;
    }
    seen[g] = 1;
  }
  return true;
}

PointClusters BisectPoints(const std::vector<std::array<double, 3>> &points, int leaf)
{
  MFEM_VERIFY(leaf > 0, "Clusters of points need at least one point each!");
  const int n = static_cast<int>(points.size());
  std::vector<int> perm(n), offset = {0};
  std::iota(perm.begin(), perm.end(), 0);
  // Depth first, so that the clusters of a set follow one another; a stable sort, so that
  // the clusters are the same at every run.
  std::function<void(int, int)> split = [&](int lo, int hi)
  {
    if (hi - lo <= leaf)
    {
      offset.push_back(hi);
      return;
    }
    std::array<double, 3> pmin, pmax;
    pmin.fill(std::numeric_limits<double>::max());
    pmax.fill(std::numeric_limits<double>::lowest());
    for (int k = lo; k < hi; k++)
    {
      for (int d = 0; d < 3; d++)
      {
        pmin[d] = std::min(pmin[d], points[perm[k]][d]);
        pmax[d] = std::max(pmax[d], points[perm[k]][d]);
      }
    }
    int axis = 0;
    for (int d = 1; d < 3; d++)
    {
      axis = (pmax[d] - pmin[d] > pmax[axis] - pmin[axis]) ? d : axis;
    }
    std::stable_sort(perm.begin() + lo, perm.begin() + hi,
                     [&](int a, int b) { return points[a][axis] < points[b][axis]; });
    const int mid = lo + (hi - lo) / 2;
    split(lo, mid);
    split(mid, hi);
  };
  if (n > 0)
  {
    split(0, n);
  }
  return PointClusters(std::move(perm), std::move(offset));
}

BlrLayout::BlrLayout(MPI_Comm c, PointClusters &&cl)
  : comm(c), rank(Mpi::Rank(c)), clusters(std::move(cl))
{
  // The blocks in order cut into ranges of about equal entries.
  const int nc = clusters.Size(), nprocs = Mpi::Size(comm);
  const long long nb = TriangleSize(nc);
  std::vector<long long> cum(static_cast<std::size_t>(nb) + 1, 0);
  long long b = 0;
  for (int j = 0; j < nc; j++)
  {
    for (int i = j; i < nc; i++, b++)
    {
      cum[b + 1] = cum[b] + static_cast<long long>(clusters.Length(i)) * clusters.Length(j);
    }
  }
  first.assign(nprocs + 1, nb);
  first[0] = 0;
  for (int q = 1; q < nprocs; q++)
  {
    first[q] =
        std::lower_bound(cum.begin(), cum.end(), (cum[nb] * q) / nprocs) - cum.begin();
  }
  local_start.assign(LocalEnd() - LocalFirst() + 1, 0);
  for (long long k = LocalFirst(); k < LocalEnd(); k++)
  {
    const auto [i, j] = Block(k);
    local_start[k - LocalFirst() + 1] =
        local_start[k - LocalFirst()] +
        static_cast<std::size_t>(clusters.Length(i)) * clusters.Length(j);
  }
}

std::array<int, 2> BlrLayout::Block(long long b) const
{
  const auto e = TriangleEntry(clusters.Size(), b);
  return {static_cast<int>(e[0]), static_cast<int>(e[1])};
}

long long BlrLayout::Order(int i, int j) const
{
  return TriangleColumnStart(clusters.Size(), j) + (i - j);
}

int BlrLayout::Owner(int i, int j) const
{
  return static_cast<int>(std::upper_bound(first.begin(), first.end(), Order(i, j)) -
                          first.begin() - 1);
}

template <typename T>
std::vector<T> BlrLayout::DenseBlocks(const std::vector<T> &share) const
{
  // Each entry of the share, (a, c) with a >= c, to the block of the larger cluster's rows,
  // both (a, c) and (c, a) to a diagonal block.
  const auto &cl = clusters;
  const long long n = static_cast<long long>(cl.perm.size());
  const auto range = TriangleShare(n, comm);
  const long long e0 = range[0], e1 = range[1];
  MFEM_VERIFY(static_cast<long long>(share.size()) == e1 - e0,
              "The share of a lower triangle is not that of this process!");
  const auto e = TriangleEntry(n, e0);
  long long a = e[0], c = e[1];
  std::vector<T> y(local_start.back(), T(0.0));
  SendEntries<T>(
      comm, (e1 - e0 + kTriangleChunk - 1) / kTriangleChunk,
      [&](long long round, auto &add)
      {
        const long long q0 = e0 + round * kTriangleChunk,
                        q1 = std::min(e1, q0 + kTriangleChunk);
        for (long long q = q0; q < q1; q++)
        {
          const T v = share[q - e0];
          const int ga = static_cast<int>(a), gc = static_cast<int>(c);
          if (cl.cluster[ga] >= cl.cluster[gc])
          {
            add(ga, gc, v);
          }
          if (cl.cluster[ga] <= cl.cluster[gc] && ga != gc)
          {
            add(gc, ga, v);
          }
          if (++a == n)
          {
            a = ++c;
          }
        }
      },
      [&](int g, int h) { return Owner(cl.cluster[g], cl.cluster[h]); },
      [&](int g, int h)
      {
        const int i = cl.cluster[g], j = cl.cluster[h];
        return local_start[Order(i, j) - LocalFirst()] + cl.place[g] +
               static_cast<std::size_t>(cl.Length(i)) * cl.place[h];
      },
      y);
  return y;
}

template <typename V>
void BlrLayout::ToTarget(const std::function<void(long long, std::vector<V> &)> &dense,
                         const std::vector<std::vector<std::pair<int, double>>> &to,
                         const std::function<int(int, int)> &owner,
                         const std::function<std::size_t(int, int)> &index,
                         std::vector<V> &y) const
{
  // A block a round.
  const auto &cl = clusters;
  std::vector<V> D;
  SendEntries<V>(
      comm, LocalEnd() - LocalFirst(),
      [&](long long round, auto &add)
      {
        const long long b = LocalFirst() + round;
        if (b >= LocalEnd())
        {
          return;
        }
        const auto [i, j] = Block(b);
        const int m = cl.Length(i), n = cl.Length(j);
        D.assign(static_cast<std::size_t>(m) * n, 0.0);
        dense(b, D);
        const int *rows = cl.perm.data() + cl.offset[i],
                  *cols = cl.perm.data() + cl.offset[j];
        for (int s = 0; s < n; s++)
        {
          for (int r = 0; r < m; r++)
          {
            const V v = D[r + static_cast<std::size_t>(m) * s];
            const int ga = rows[r], gb = cols[s];
            if (to.empty())
            {
              add(ga, gb, v);
              if (i != j)
              {
                add(gb, ga, v);
              }
              continue;
            }
            for (const auto &[g, cg] : to[ga])
            {
              for (const auto &[h, ch] : to[gb])
              {
                add(g, h, (cg * ch) * v);
                if (i != j)
                {
                  add(h, g, (cg * ch) * v);
                }
              }
            }
          }
        }
      },
      owner, index, y);
}

template std::vector<double> BlrLayout::DenseBlocks(const std::vector<double> &) const;
template std::vector<std::complex<double>>
BlrLayout::DenseBlocks(const std::vector<std::complex<double>> &) const;
template void
BlrLayout::ToTarget(const std::function<void(long long, std::vector<double> &)> &,
                    const std::vector<std::vector<std::pair<int, double>>> &,
                    const std::function<int(int, int)> &,
                    const std::function<std::size_t(int, int)> &,
                    std::vector<double> &) const;
template void BlrLayout::ToTarget(
    const std::function<void(long long, std::vector<std::complex<double>> &)> &,
    const std::vector<std::vector<std::pair<int, double>>> &,
    const std::function<int(int, int)> &, const std::function<std::size_t(int, int)> &,
    std::vector<std::complex<double>> &) const;

template <typename T>
BlrSymmetric<T>::BlrSymmetric(std::shared_ptr<const BlrLayout> l,
                              const std::vector<T> &share, double thr)
  : layout(std::move(l))
{
  const auto &cl = layout->Clusters();
  const std::vector<T> y = layout->DenseBlocks(share);
  const long long b0 = layout->LocalFirst();
  blocks.resize(layout->LocalEnd() - b0);
  std::vector<T> U, S;
  for (long long b = b0; b < layout->LocalEnd(); b++)
  {
    const auto [i, j] = layout->Block(b);
    const int m = cl.Length(i), n = cl.Length(j);
    const T *A = y.data() + layout->LocalStart(b);
    auto &blk = blocks[b - b0];
    // Seeded by its order, so that a matrix compresses alike on any processes.
    const int r =
        (i == j || thr <= 0.0)
            ? -1
            : CompressTile<T>(A, m, m, n, thr, static_cast<std::uint64_t>(b), U, S);
    blk.rank = r;
    if (r < 0)
    {
      blk.data.assign(A, A + static_cast<std::size_t>(m) * n);
      continue;
    }
    blk.data.reserve(BlockEntries(m, n, r));
    blk.data.assign(U.begin(), U.end());
    blk.data.insert(blk.data.end(), S.begin(), S.end());
  }
}

template <typename T>
BlrSymmetric<T>::BlrSymmetric(std::shared_ptr<const BlrLayout> l, std::vector<Block> &&b)
  : layout(std::move(l)), blocks(std::move(b))
{
  const auto &cl = layout->Clusters();
  MFEM_VERIFY(static_cast<long long>(blocks.size()) ==
                  layout->LocalEnd() - layout->LocalFirst(),
              "The blocks of a block low-rank matrix are not those of this process!");
  for (long long k = 0; k < static_cast<long long>(blocks.size()); k++)
  {
    const auto [i, j] = layout->Block(layout->LocalFirst() + k);
    MFEM_VERIFY(blocks[k].data.size() ==
                    BlockEntries(cl.Length(i), cl.Length(j), blocks[k].rank),
                "A block of a block low-rank matrix is not of its size!");
  }
}

template <typename T>
std::size_t BlrSymmetric<T>::Entries() const
{
  std::size_t n = 0;
  for (const auto &blk : blocks)
  {
    n += blk.data.size();
  }
  return n;
}

template <typename T>
template <typename V>
void BlrSymmetric<T>::AddBlock(long long b, V a, std::vector<V> &D) const
{
  const auto &cl = layout->Clusters();
  const auto [i, j] = layout->Block(b);
  const int m = cl.Length(i), n = cl.Length(j);
  const auto &blk = blocks[b - layout->LocalFirst()];
  if (blk.rank < 0)
  {
    for (std::size_t q = 0; q < D.size(); q++)
    {
      D[q] += a * blk.data[q];
    }
    return;
  }
  if (blk.rank == 0)
  {
    return;
  }
  // U S into D by one product in the scalar of the matrix, a real one into a complex D by
  // way of a real block.
  const int r = blk.rank;
  const T *U = blk.data.data(), *S = U + static_cast<std::size_t>(m) * r;
  if constexpr (std::is_same_v<T, V>)
  {
    const T one = 1.0;
    if constexpr (std::is_same_v<T, double>)
    {
      dgemm_("N", "N", &m, &n, &r, &a, U, &m, S, &r, &one, D.data(), &m);
    }
    else
    {
      zgemm_("N", "N", &m, &n, &r, &a, U, &m, S, &r, &one, D.data(), &m);
    }
  }
  else
  {
    std::vector<double> W(static_cast<std::size_t>(m) * n);
    const double one = 1.0, zero = 0.0;
    dgemm_("N", "N", &m, &n, &r, &one, U, &m, S, &r, &zero, W.data(), &m);
    for (std::size_t q = 0; q < D.size(); q++)
    {
      D[q] += a * W[q];
    }
  }
}

template <typename T>
template <typename V>
void BlrSymmetric<T>::AddMult(const std::vector<V> &x, std::vector<V> &y) const
{
  // Block (i, j) adds B x_j to y_i and, off the diagonal, B^T x_i to y_j.
  const auto &cl = layout->Clusters();
  std::vector<V> xi, xj, yi, yj, t;
  for (long long b = layout->LocalFirst(); b < layout->LocalEnd(); b++)
  {
    const auto [i, j] = layout->Block(b);
    const int m = cl.Length(i), n = cl.Length(j);
    const int *rows = cl.perm.data() + cl.offset[i], *cols = cl.perm.data() + cl.offset[j];
    const auto &blk = blocks[b - layout->LocalFirst()];
    if (blk.rank == 0)
    {
      continue;
    }
    xi.resize(m);
    xj.resize(n);
    yi.assign(m, V(0.0));
    yj.assign(n, V(0.0));
    for (int r = 0; r < m; r++)
    {
      xi[r] = x[rows[r]];
    }
    for (int s = 0; s < n; s++)
    {
      xj[s] = x[cols[s]];
    }
    if (blk.rank < 0)
    {
      const T *A = blk.data.data();
      for (int s = 0; s < n; s++)
      {
        const T *col = A + static_cast<std::size_t>(m) * s;
        for (int r = 0; r < m; r++)
        {
          yi[r] += col[r] * xj[s];
        }
        if (i != j)
        {
          V dot(0.0);
          for (int r = 0; r < m; r++)
          {
            dot += col[r] * xi[r];
          }
          yj[s] += dot;
        }
      }
    }
    else
    {
      // U (S x_j), and S^T (U^T x_i).
      const int k = blk.rank;
      const T *U = blk.data.data(), *S = U + static_cast<std::size_t>(m) * k;
      t.assign(k, V(0.0));
      for (int s = 0; s < n; s++)
      {
        for (int c = 0; c < k; c++)
        {
          t[c] += S[c + static_cast<std::size_t>(k) * s] * xj[s];
        }
      }
      for (int c = 0; c < k; c++)
      {
        for (int r = 0; r < m; r++)
        {
          yi[r] += U[r + static_cast<std::size_t>(m) * c] * t[c];
        }
      }
      t.assign(k, V(0.0));
      for (int c = 0; c < k; c++)
      {
        for (int r = 0; r < m; r++)
        {
          t[c] += U[r + static_cast<std::size_t>(m) * c] * xi[r];
        }
      }
      for (int s = 0; s < n; s++)
      {
        for (int c = 0; c < k; c++)
        {
          yj[s] += S[c + static_cast<std::size_t>(k) * s] * t[c];
        }
      }
    }
    for (int r = 0; r < m; r++)
    {
      y[rows[r]] += yi[r];
    }
    if (i != j)
    {
      for (int s = 0; s < n; s++)
      {
        y[cols[s]] += yj[s];
      }
    }
  }
}

template class BlrSymmetric<double>;
template class BlrSymmetric<std::complex<double>>;
template void BlrSymmetric<double>::AddBlock(long long, double,
                                             std::vector<double> &) const;
template void BlrSymmetric<double>::AddBlock(long long, std::complex<double>,
                                             std::vector<std::complex<double>> &) const;
template void
BlrSymmetric<std::complex<double>>::AddBlock(long long, std::complex<double>,
                                             std::vector<std::complex<double>> &) const;
template void BlrSymmetric<double>::AddMult(const std::vector<double> &,
                                            std::vector<double> &) const;
template void BlrSymmetric<double>::AddMult(const std::vector<std::complex<double>> &,
                                            std::vector<std::complex<double>> &) const;
template void
BlrSymmetric<std::complex<double>>::AddMult(const std::vector<std::complex<double>> &,
                                            std::vector<std::complex<double>> &) const;

}  // namespace palace
