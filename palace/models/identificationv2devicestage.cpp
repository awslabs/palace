// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2devicestage.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <fmt/format.h>
#include "models/identificationv2devicekernels.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sha256.hpp"
#include "models/identificationv2statementconstants.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/iodata.hpp"

namespace palace::identv2
{

namespace
{

// A PLAN GRID OF BOXES (the seam's structure behind StationSources' walls_near and
// diel_near, wording W-c6-12): each box [x0, x1] x [y0, y1] listed in every cell it meets;
// Query returns the ids of the boxes meeting a plan box (exact), sorted, once each. At most
// kGridCells cells a side (the cell grows to fit); the order is the boxes', not the grid's.
constexpr std::int64_t kGridCells = 2048;
struct PlanGrid
{
  double x0 = 0.0, y0 = 0.0, h = 1.0;
  std::int64_t nx = 1, ny = 1;
  std::vector<std::array<double, 4>> box;
  std::vector<std::int64_t> off;
  std::vector<std::int32_t> id;
  std::int64_t Cell(double v, double v0, std::int64_t n) const
  {
    return std::clamp<std::int64_t>(static_cast<std::int64_t>(std::floor((v - v0) / h)), 0,
                                    n - 1);
  }
  template <typename F>
  void Cells(const std::array<double, 4> &b, F &&f) const
  {
    for (std::int64_t i = Cell(b[0], x0, nx); i <= Cell(b[1], x0, nx); i++)
    {
      for (std::int64_t j = Cell(b[2], y0, ny); j <= Cell(b[3], y0, ny); j++)
      {
        f(i * ny + j);
      }
    }
  }
  PlanGrid(std::vector<std::array<double, 4>> boxes, double cell) : box(std::move(boxes))
  {
    double x1 = 0.0, y1 = 0.0;
    for (std::size_t k = 0; k < box.size(); k++)
    {
      x0 = k ? std::min(x0, box[k][0]) : box[k][0];
      x1 = k ? std::max(x1, box[k][1]) : box[k][1];
      y0 = k ? std::min(y0, box[k][2]) : box[k][2];
      y1 = k ? std::max(y1, box[k][3]) : box[k][3];
    }
    h = std::max({cell, (x1 - x0) / kGridCells, (y1 - y0) / kGridCells,
                  std::numeric_limits<double>::min()});
    nx = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::ceil((x1 - x0) / h)));
    ny = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::ceil((y1 - y0) / h)));
    off.assign(nx * ny + 1, 0);
    for (const auto &b : box)
    {
      Cells(b, [&](std::int64_t c) { off[c + 1]++; });
    }
    for (std::int64_t c = 0; c < nx * ny; c++)
    {
      off[c + 1] += off[c];
    }
    id.resize(off.back());
    std::vector<std::int64_t> at(off.begin(), off.end() - 1);
    for (std::size_t k = 0; k < box.size(); k++)
    {
      Cells(box[k], [&](std::int64_t c) { id[at[c]++] = static_cast<std::int32_t>(k); });
    }
  }
  std::vector<std::int32_t> Query(const std::array<double, 4> &q) const
  {
    std::vector<std::int32_t> out;
    if (box.empty())
    {
      return out;
    }
    Cells(q,
          [&](std::int64_t c)
          {
            for (std::int64_t k = off[c]; k < off[c + 1]; k++)
            {
              const auto &b = box[id[k]];
              if (b[0] <= q[1] && q[0] <= b[1] && b[2] <= q[3] && q[2] <= b[3])
              {
                out.push_back(id[k]);
              }
            }
          });
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
  }
};

// The plan box of a piece (as SheetMetalNear's) grown by g.
std::array<double, 4> PiecePlanBox(const PieceFrame &f, double g)
{
  const double bx = f.A[0] + f.L * f.u[0], by = f.A[1] + f.L * f.u[1];
  return {std::min(f.A[0], bx) - g, std::max(f.A[0], bx) + g, std::min(f.A[1], by) - g,
          std::max(f.A[1], by) + g};
}

template <std::size_t N>
std::array<double, 4> PlanBoxOf(const std::array<Point3, N> &p)
{
  std::array<double, 4> b{p[0][0], p[0][0], p[0][1], p[0][1]};
  for (const Point3 &v : p)
  {
    b = {std::min(b[0], v[0]), std::max(b[1], v[0]), std::min(b[2], v[1]),
         std::max(b[3], v[1])};
  }
  return b;
}

}  // namespace

double ReadingOfKept(const KeptPolyline &kept, std::span<const double> kept_s, double T,
                     double t)
{
  const std::size_t m = kept.length.size();
  if (m == 0 || kept_s.empty())
  {
    return 0.0;
  }
  const double length = kept.s[m];
  double turn = 0.0;
  if (kept.loop)
  {
    for (; t < 0.0; t += length)
    {
      turn -= T;
    }
    for (; t >= length; t -= length)
    {
      turn += T;
    }
  }
  else
  {
    t = std::clamp(t, 0.0, length);
  }
  std::size_t j = std::upper_bound(kept.s.begin(), kept.s.begin() + m, t) - kept.s.begin();
  j = (j == 0) ? 0 : j - 1;
  const double lo = kept_s[j], hi = (j + 1 < kept_s.size()) ? kept_s[j + 1] : T;
  const double f = (kept.length[j] > 0.0) ? (t - kept.s[j]) / kept.length[j] : 0.0;
  return lo + f * (hi - lo) + turn;
}

std::array<double, 6> NodeBox(const EdgeClassification &c)
{
  std::array<double, 6> box{};
  for (std::size_t k = 0; k < c.node.size(); k++)
  {
    for (int d = 0; d < 3; d++)
    {
      box[2 * d] = k ? std::min(box[2 * d], c.node[k][d]) : c.node[k][d];
      box[2 * d + 1] = k ? std::max(box[2 * d + 1], c.node[k][d]) : c.node[k][d];
    }
  }
  return box;
}

DeviceStageInput DeviceStageInputOf(const IoData &iodata, const EdgeClassification &c,
                                    const ChainSet &chains,
                                    const StatementStageResult &statement,
                                    const BoundaryTriangles &gathered,
                                    std::span<const std::array<double, 2>> extent_um,
                                    double R, double X)
{
  DeviceStageInput in;
  in.classification = &c;
  in.chains = &chains;
  in.statement = &statement;
  in.gathered = &gathered;
  for (const auto &e : extent_um)
  {
    in.layer_extent.push_back({e[0] / statement.scale, e[1] / statement.scale});
  }
  in.materials = ReadBoundaryMaterials(iodata);
  in.outer_class = ReadOuterClasses(iodata);
  const auto &materials = iodata.domains.materials;
  in.permittivity = [&materials](int m)
  {
    return (m >= 0 && static_cast<std::size_t>(m) < materials.size())
               ? materials[m].epsilon_r.s
               : std::array<double, 3>{0.0, 0.0, 0.0};
  };
  in.box = NodeBox(c);
  in.R = R;
  in.X = X;
  return in;
}

namespace
{

// A Gamma piece and a kept polyline packed member by member (by structured bindings, so
// that a member added does not compile until it is packed).
void PutGammaPiece(SpreadWriter &w, const GammaPiece &g)
{
  const auto &[chain, k, t0, L, p, q, u, nz] = g;
  w.Put(chain), w.Put(k), w.Put(t0), w.Put(L), w.Put(p), w.Put(q), w.Put(u), w.Put(nz);
}
GammaPiece GetGammaPiece(SpreadReader &in)
{
  GammaPiece g;
  auto &[chain, k, t0, L, p, q, u, nz] = g;
  chain = in.Get<std::int32_t>(), k = in.Get<std::int32_t>();
  t0 = in.Get<double>(), L = in.Get<double>();
  p = in.Get<Point3>(), q = in.Get<Point3>(), u = in.Get<Point3>(), nz = in.Get<Point3>();
  return g;
}
void PutKept(SpreadWriter &w, const KeptPolyline &kp)
{
  const auto &[loop, x, s, length] = kp;
  w.Put<std::uint8_t>(loop ? 1 : 0), w.PutVector(x), w.PutVector(s), w.PutVector(length);
}
KeptPolyline GetKept(SpreadReader &in)
{
  KeptPolyline kp;
  auto &[loop, x, s, length] = kp;
  loop = in.Get<std::uint8_t>() != 0;
  x = in.Vector<Point3>(), s = in.Vector<double>(), length = in.Vector<double>();
  return kp;
}
// A reply or an item read to its end.
void ReadToEnd(const SpreadReader &in, const char *what)
{
  if (in.at != in.in.size())
  {
    throw std::runtime_error(
        fmt::format("identification v2 device stage: {} has bytes after "
                    "its end",
                    what));
  }
}

}  // namespace

std::string OwnRowCutsKernel(std::string_view item)
{
  SpreadReader in{item};
  const double D = in.Get<double>(), tau_id = in.Get<double>();
  const KeptPolyline kp = GetKept(in);
  const auto n = in.Get<std::uint64_t>();
  std::vector<std::uint8_t> changed;
  std::vector<std::uint64_t> count;
  std::vector<double> s;
  for (std::uint64_t i = 0; i < n; i++)
  {
    const GammaPiece pc = GetGammaPiece(in);
    OwnRowPart own;
    auto &[a, b, u0, u1] = own;
    a = in.Get<Point3>(), b = in.Get<Point3>(), u0 = in.Get<double>(),
    u1 = in.Get<double>();
    const double lo = in.Get<double>(), hi = in.Get<double>();
    const OwnRowCuts row = OwnRowCutsOf(pc, kp, own, lo, hi, D, tau_id);
    changed.push_back(row.changed ? 1 : 0);
    count.push_back(row.s.size());
    s.insert(s.end(), row.s.begin(), row.s.end());
  }
  ReadToEnd(in, "an own rows' item");
  SpreadWriter out;
  out.PutVector(changed), out.PutVector(count), out.PutVector(s);
  return std::move(out.out);
}

OwnCuts SpreadOwnChainCuts(const RootSpread &spread, const std::vector<GammaPiece> &pieces,
                           const std::vector<KeptPolyline> &kept, const ItemBuild &build,
                           const PartIntervals &segment, double D, double tau_id,
                           std::int64_t &read)
{
  read = 0;
  std::vector<std::size_t> own;  // the own rows, in row order
  std::vector<std::vector<std::size_t>> of_chain(kept.size());  // their ordinals by chain
  for (std::size_t r = 0; r < segment.piece.size(); r++)
  {
    const GammaPiece &pc = pieces.at(static_cast<std::size_t>(segment.piece[r]));
    if (IsOwnPart(pc, build, segment.part[r]))
    {
      of_chain.at(static_cast<std::size_t>(pc.chain)).push_back(own.size());
      own.push_back(r);
    }
  }
  const auto ranks = static_cast<std::size_t>(std::max(1, spread.Size() - 1));
  const std::size_t share = std::max<std::size_t>((own.size() + ranks - 1) / ranks, 1);
  std::vector<std::uint8_t> changed(own.size(), 0);
  std::vector<std::vector<double>> cuts(own.size());
  struct Piece
  {
    std::size_t chain, first, count;  // the rows of_chain[chain][first, first + count)
  };
  std::vector<Piece> at;
  std::vector<std::string> items;
  std::size_t bytes = 0;
  const auto call = [&]()
  {
    if (items.empty())
    {
      return;
    }
    SpreadCall c(spread, SpreadKind::kOwnRowCuts, items);
    const std::vector<std::string> replies = c.Results();
    for (std::size_t j = 0; j < at.size(); j++)
    {
      SpreadReader in{replies.at(j)};
      const auto ch = in.Vector<std::uint8_t>();
      const auto count = in.Vector<std::uint64_t>();
      const auto s = in.Vector<double>();
      ReadToEnd(in, "an own rows' reply");
      const auto short_reply = []()
      {
        return std::runtime_error(
            "identification v2 device stage: an own rows' reply is not one a row");
      };
      if (ch.size() != at[j].count || count.size() != at[j].count)
      {
        throw short_reply();
      }
      std::size_t x = 0;
      for (std::size_t i = 0; i < at[j].count; i++)
      {
        if (count[i] > s.size() - x || ch[i] > 1)
        {
          throw short_reply();
        }
        const std::size_t o = of_chain[at[j].chain][at[j].first + i];
        changed[o] = ch[i];
        cuts[o].assign(s.begin() + x, s.begin() + x + count[i]);
        x += count[i];
      }
      if (x != s.size())
      {
        throw short_reply();
      }
    }
    items.clear(), at.clear(), bytes = 0;
  };
  for (std::size_t c = 0; c < of_chain.size(); c++)
  {
    for (std::size_t first = 0; first < of_chain[c].size(); first += share)
    {
      const std::size_t count = std::min(share, of_chain[c].size() - first);
      SpreadWriter w;
      w.Put(D), w.Put(tau_id);
      PutKept(w, kept[c]);
      w.Put<std::uint64_t>(count);
      for (std::size_t i = first; i < first + count; i++)
      {
        const std::size_t r = own[of_chain[c][i]];
        const auto part = static_cast<std::size_t>(segment.part[r]);
        PutGammaPiece(w, pieces[static_cast<std::size_t>(segment.piece[r])]);
        w.Put(build.items.seg_a[part]), w.Put(build.items.seg_b[part]);
        w.Put(build.seg_u0[part]), w.Put(build.seg_u1[part]);
        w.Put(segment.lo[r]), w.Put(segment.hi[r]);
      }
      bytes += w.out.size();
      items.push_back(std::move(w.out));
      at.push_back({c, first, count});
      if (bytes >= kSpreadCallBytes)
      {
        call();
      }
    }
  }
  call();
  // OwnChainCuts' assembly: each own row's cuts in row order, its piece beside each.
  OwnCuts out;
  out.own_rows = static_cast<std::int64_t>(own.size());
  for (std::size_t o = 0; o < own.size(); o++)
  {
    for (const double s : cuts[o])
    {
      out.piece.push_back(segment.piece[own[o]]);
      out.s.push_back(s);
    }
    out.changing_rows += changed[o];
  }
  read = (spread.Size() > 1) ? out.own_rows : 0;  // one rank: the root answered
  return out;
}

std::string NearTrianglesKernel(std::string_view item)
{
  SpreadReader in{item};
  const auto kind = in.Get<NearKind>();
  if (kind != NearKind::kNonCoplanar && kind != NearKind::kParallel)
  {
    throw std::runtime_error("identification v2 device stage: a near test of no kind");
  }
  const double tau = in.Get<double>(), r = in.Get<double>();
  const auto tri = in.Vector<std::array<Point3, 3>>();
  const auto box = in.Vector<std::array<Point3, 2>>();
  const auto link = in.Vector<std::array<std::uint64_t, 4>>();  // begin, end, left, right
  const auto pqn = in.Vector<std::array<Point3, 3>>();          // each piece's p, q, nz
  ReadToEnd(in, "a near triangles' item");
  // The part of the tree: a child after its cell (so that no walk returns), a cell's pieces
  // within the item's.
  PieceTree tree;
  bool held = box.size() == link.size();
  for (std::size_t c = 0; held && c < box.size(); c++)
  {
    const auto [begin, end, left, right] = link[c];
    held = begin <= end && end <= pqn.size() &&
           ((left == 0 && right == 0) ||
            (left > c && right > c && left < box.size() && right < box.size()));
    tree.cell.push_back({box[c][0], box[c][1], begin, end, left, right});
  }
  if (!held)
  {
    throw std::runtime_error("identification v2 device stage: a near triangles' item's "
                             "tree does not hold together");
  }
  std::vector<GammaPiece> pieces(pqn.size());
  for (std::size_t k = 0; k < pqn.size(); k++)
  {
    pieces[k].p = pqn[k][0], pieces[k].q = pqn[k][1], pieces[k].nz = pqn[k][2];
    tree.id.push_back(k);
  }
  std::vector<std::uint8_t> near(tri.size(), 0);
  for (std::size_t i = 0; i < tri.size(); i++)
  {
    near[i] = NearInTree(tri[i], kind, tau, r, tree, pieces) ? 1 : 0;
  }
  SpreadWriter out;
  out.PutVector(near);
  return std::move(out.out);
}

namespace
{

// A point's key in the Z order of the box [lo, hi]: each coordinate scaled to 21 bits
// (three axes in a 64-bit key), a flat or non-finite one to 0, the bits interleaved from
// the top.
std::uint64_t ZOrderKey(const Point3 &x, const Point3 &lo, const Point3 &hi)
{
  constexpr double kTop = static_cast<double>((std::uint64_t(1) << 21) - 1);
  std::array<std::uint64_t, 3> q{};
  for (int a = 0; a < 3; a++)
  {
    const double f = (hi[a] > lo[a]) ? (x[a] - lo[a]) / (hi[a] - lo[a]) : 0.0;
    q[a] =
        std::isfinite(f) ? static_cast<std::uint64_t>(std::clamp(f, 0.0, 1.0) * kTop) : 0;
  }
  std::uint64_t key = 0;
  for (int bit = 20; bit >= 0; bit--)
  {
    for (int a = 0; a < 3; a++)
    {
      key = (key << 1) | ((q[a] >> bit) & 1);
    }
  }
  return key;
}

// The part of the tree that a group's walks can reach: every cell whose box meets `box`
// (the union of the group's NearBox), with its box and its children, a child that does not
// meet it standing as a leaf without pieces (no walk of the group enters it); the cells in
// the order they are copied (a child after its cell), the pieces in their leaves' order.
void PartOfTree(const PieceTree &tree, const std::vector<GammaPiece> &pieces,
                const std::array<Point3, 2> &box,
                std::vector<std::array<Point3, 2>> &cell_box,
                std::vector<std::array<std::uint64_t, 4>> &link,
                std::vector<std::array<Point3, 3>> &pqn)
{
  if (tree.cell.empty())
  {
    return;
  }
  const auto &[lo, hi] = box;
  std::vector<std::array<std::size_t, 2>> todo = {{0, 0}};  // (the tree's cell, the part's)
  cell_box.push_back({tree.cell[0].lo, tree.cell[0].hi}), link.push_back({0, 0, 0, 0});
  while (!todo.empty())
  {
    const auto [c, at] = todo.back();
    todo.pop_back();
    const PieceTree::Cell &cell = tree.cell[c];
    if (cell.lo[0] > hi[0] || cell.hi[0] < lo[0] || cell.lo[1] > hi[1] ||
        cell.hi[1] < lo[1] || cell.lo[2] > hi[2] || cell.hi[2] < lo[2])
    {
      continue;
    }
    if (cell.left != 0)
    {
      const std::size_t l = cell_box.size();
      for (const std::size_t child : {cell.left, cell.right})
      {
        cell_box.push_back({tree.cell[child].lo, tree.cell[child].hi}),
            link.push_back({0, 0, 0, 0});
      }
      link[at][2] = l, link[at][3] = l + 1;
      todo.push_back({cell.right, l + 1}), todo.push_back({cell.left, l});
      continue;
    }
    link[at][0] = pqn.size();
    for (std::size_t k = cell.begin; k < cell.end; k++)
    {
      const GammaPiece &g = pieces[tree.id[k]];
      pqn.push_back({g.p, g.q, g.nz});
    }
    link[at][1] = pqn.size();
  }
}

// The member triangles' flags of one list over the ranks (SpreadNearTester's form).
std::vector<std::uint8_t> NearFlagsOverRanks(const RootSpread &spread, const NearQuery &q)
{
  const auto &node = *q.node;
  const auto &tri = *q.tri;
  if (q.member->size() != tri.size())
  {
    throw std::logic_error("identification v2 device stage: the members are not one a "
                           "triangle");
  }
  std::vector<std::size_t> m;  // the members, grouped in place below
  for (std::size_t s = 0; s < tri.size(); s++)
  {
    if ((*q.member)[s] >= 0)
    {
      m.push_back(s);
    }
  }
  const auto ranks = static_cast<std::size_t>(std::max(1, spread.Size() - 1));
  const std::size_t share = std::max<std::size_t>((m.size() + ranks - 1) / ranks, 1);
  const auto first = [&](std::size_t s) -> const Point3 & { return node[tri[s][0]]; };
  const auto triangle = [&](std::size_t s)
  { return std::array<Point3, 3>{node[tri[s][0]], node[tri[s][1]], node[tri[s][2]]}; };
  // The groups [b, e) of m: runs of a share in the Z order of the members' first vertices
  // in their box (ZOrderKey), ties by triangle; one sort, no answer depends on the order.
  if (!m.empty())
  {
    Point3 lo = first(m[0]), hi = lo;
    for (const std::size_t s : m)
    {
      for (int a = 0; a < 3; a++)
      {
        lo[a] = std::min(lo[a], first(s)[a]), hi[a] = std::max(hi[a], first(s)[a]);
      }
    }
    std::vector<std::pair<std::uint64_t, std::size_t>> key;
    key.reserve(m.size());
    for (const std::size_t s : m)
    {
      key.push_back({ZOrderKey(first(s), lo, hi), s});
    }
    std::sort(key.begin(), key.end());
    for (std::size_t i = 0; i < m.size(); i++)
    {
      m[i] = key[i].second;
    }
  }
  std::vector<std::array<std::size_t, 2>> groups;
  for (std::size_t b = 0; b < m.size(); b += share)
  {
    groups.push_back({b, std::min(b + share, m.size())});
  }
  std::vector<std::uint8_t> flags(tri.size(), 0);
  std::vector<std::string> items;
  std::vector<std::size_t> at;  // the groups of `items`
  std::size_t bytes = 0;
  const auto call = [&]()
  {
    if (items.empty())
    {
      return;
    }
    SpreadCall c(spread, SpreadKind::kNearTriangles, items);
    const std::vector<std::string> replies = c.Results();
    for (std::size_t j = 0; j < at.size(); j++)
    {
      SpreadReader in{replies.at(j)};
      const auto near = in.Vector<std::uint8_t>();
      ReadToEnd(in, "a near triangles' reply");
      const auto [b, e] = groups[at[j]];
      if (near.size() != e - b)
      {
        throw std::runtime_error("identification v2 device stage: a near triangles' reply "
                                 "is not one a triangle");
      }
      for (std::size_t i = b; i < e; i++)
      {
        if (near[i - b] > 1)
        {
          throw std::runtime_error(
              "identification v2 device stage: a near flag not 0 or 1");
        }
        flags[m[i]] = near[i - b];
      }
    }
    items.clear(), at.clear(), bytes = 0;
  };
  for (std::size_t g = 0; g < groups.size(); g++)
  {
    // The group's triangles and the union of their NearBox (each one's box inside it).
    const auto [b, e] = groups[g];
    std::vector<std::array<Point3, 3>> t;
    std::array<Point3, 2> box = NearBox(triangle(m[b]), q.r);
    for (std::size_t i = b; i < e; i++)
    {
      t.push_back(triangle(m[i]));
      const auto [lo, hi] = NearBox(t.back(), q.r);
      for (int a = 0; a < 3; a++)
      {
        box[0][a] = std::min(box[0][a], lo[a]), box[1][a] = std::max(box[1][a], hi[a]);
      }
    }
    // The part of the tree that the walks of its triangles reach.
    std::vector<std::array<Point3, 2>> cell_box;
    std::vector<std::array<std::uint64_t, 4>> link;
    std::vector<std::array<Point3, 3>> pqn;
    PartOfTree(*q.tree, *q.pieces, box, cell_box, link, pqn);
    SpreadWriter w;
    w.Put(q.kind), w.Put(q.tau), w.Put(q.r);
    w.PutVector(t), w.PutVector(cell_box), w.PutVector(link), w.PutVector(pqn);
    bytes += w.out.size();
    items.push_back(std::move(w.out));
    at.push_back(g);
    if (bytes >= kSpreadCallBytes)
    {
      call();
    }
  }
  call();
  return flags;
}

}  // namespace

NearTester SpreadNearTester(const RootSpread &spread, NearSpreadCount &count)
{
  return [&spread, &count](const NearQuery &q) -> std::optional<std::vector<std::uint8_t>>
  {
    const auto members =
        std::count_if(q.member->begin(), q.member->end(), [](int m) { return m >= 0; });
    count.members += members;
    try
    {
      std::vector<std::uint8_t> flags = NearFlagsOverRanks(spread, q);
      count.read += (spread.Size() > 1) ? members : 0;  // one rank: the root answered
      return flags;
    }
    catch (const std::exception &)
    {
      return std::nullopt;  // the list's own loop reads it on the root
    }
  };
}

namespace
{

// The constants of the stage (note 16): K6 gamma_max = sqrt(5e-3) (0.0707), K12 a_drive =
// 3 R, K17 a = 3 R, the cover's t = 0.02 R at the operating point (11.2; the recorder's
// T_R); K2 r_o = sqrt 2 R, K3 D = R + r_o, K4 tau = 1e-3 R.
constexpr double kGammaMaxSquared = 5e-3, kADriveR = 3.0, kStationAR = 3.0,
                 kStationTR = 0.02, kTauR = 1e-3;

// P2's chain length T of chain ch (KeptPolylineLength, statement um).
double ReadingLength(const DeviceStageInput &in, std::size_t ch)
{
  const StatementChainResult &res = in.statement->chains[ch];
  return KeptPolylineLength(*in.classification, in.chains->chains[ch], res.frame,
                            res.kept_s, in.statement->scale);
}

// t0_r, t1_r of every claim (note 12.3, site (2)): P2's map read once from t0_k, t1_k
// (ReadingOfKept), in the classification's units.
void FillClaimReadings(ClaimSet &claims, const std::vector<KeptPolyline> &kept,
                       const DeviceStageInput &in)
{
  const double scale = in.statement->scale;
  claims.t0_r.clear();
  claims.t1_r.clear();
  for (std::size_t i = 0; i < claims.chain.size(); i++)
  {
    const std::size_t ch = static_cast<std::size_t>(claims.chain[i]);
    const auto &ks = in.statement->chains[ch].kept_s;
    const double T = ReadingLength(in, ch);
    claims.t0_r.push_back(ReadingOfKept(kept[ch], ks, T, claims.t0_k[i]) / scale);
    claims.t1_r.push_back(ReadingOfKept(kept[ch], ks, T, claims.t1_k[i]) / scale);
  }
}

// kR and kap at every station (erratum E12, P3B-R37 (b), site (3)): P2's Read of the
// station's chain at its reading coordinate (ReadingOfKept of its kept s), ONE call a chain
// for all its stations (wording W-78-5: BuildStationLists' per-station hook left unset), or
// over the ranks one a piece of a long chain's stations, whose answers are the chain's;
// kR where P2 reads SECTION times the chain's metal side (+1 metal_left: kap > 0 where the
// metal is convex, as the recorder's statement_kR), NaN elsewhere; kap = kR / R.
void ReadStationCurvature(StationList &S, const std::vector<KeptPolyline> &kept,
                          const DeviceStageInput &in)
{
  const Guard guard(in.statement->X);
  std::vector<std::vector<std::size_t>> at(kept.size());
  for (std::size_t i = 0; i < S.chain.size(); i++)
  {
    at[static_cast<std::size_t>(S.chain[i])].push_back(i);
  }
  // A chain's reading placed at its stations from its first (code, kR of Read, in the
  // stations' order): the whole chain's from station 0, or a piece's.
  const auto place = [&](std::size_t ch, std::size_t first, const PointReading &r)
  {
    const double side = in.statement->chains[ch].reading.metal_left ? 1.0 : -1.0;
    for (std::size_t k = 0; k < r.code.size(); k++)
    {
      const std::size_t i = at[ch][first + k];
      S.kR[i] =
          (r.code[k] == 0) ? r.kR[k] * side : std::numeric_limits<double>::quiet_NaN();
      S.kap[i] = S.kR[i] / in.R;
    }
  };
  // The reading coordinates of chain ch's stations, in the stations' order.
  const auto coordinates = [&](std::size_t ch)
  {
    const StatementChainResult &res = in.statement->chains[ch];
    const double T = ReadingLength(in, ch);
    std::vector<double> q;
    for (const std::size_t i : at[ch])
    {
      q.push_back(ReadingOfKept(kept[ch], res.kept_s, T, S.s[i]));
    }
    return q;
  };
  if (in.spread)
  {
    // The chains' stations read over the ranks, a chain longer than a fair share of them in
    // pieces (SpreadStationCurvatures). Where a call does not complete, every chain is read
    // again below, one by one, so that a stop is raised where the loop raises it.
    try
    {
      std::vector<const ChainReading *> readings;
      std::vector<std::size_t> stations;
      for (std::size_t ch = 0; ch < at.size(); ch++)
      {
        readings.push_back(at[ch].empty() ? nullptr : &in.statement->chains[ch].reading);
        stations.push_back(at[ch].size());
      }
      SpreadStationCurvatures(*in.spread, in.statement->X, readings, stations, coordinates,
                              place);
      return;
    }
    catch (const std::exception &)
    {
      // read below, chain by chain
    }
  }
  for (std::size_t ch = 0; ch < at.size(); ch++)
  {
    if (!at[ch].empty())
    {
      place(ch, 0, Read(guard, in.statement->chains[ch].reading, coordinates(ch)));
    }
  }
}

// The front of the stage (note 5, 6, 8.1: its units up to the items): what the
// check-restore of 13.5 compares, and the per-chain arrays the rest reads; lap: the end of
// the last timed unit (P3B-R44 (1)).
struct DeviceFront
{
  std::vector<std::vector<ChainRun>> runs;
  std::vector<std::vector<Point3>> n_metal;
  std::vector<std::vector<std::int32_t>> conductor;
  std::chrono::steady_clock::time_point lap = std::chrono::steady_clock::now();
};

// One timed unit of the stage: its seconds since the last lap, under its name.
void Lap(DeviceFront &f, DeviceStageResult &out, const char *unit)
{
  const auto now = std::chrono::steady_clock::now();
  out.unit_seconds.emplace_back(unit, std::chrono::duration<double>(now - f.lap).count());
  f.lap = now;
}

DeviceFront RunDeviceFront(const DeviceStageInput &in, DeviceStageResult &out)
{
  DeviceFront f;
  const EdgeClassification &ec = *in.classification;
  const ChainSet &chains = *in.chains;
  const double R = in.R, tau = kTauR * R, tau_id = FilterTolerance(in.X, R);
  const double r_o = std::sqrt(2.0) * R;
  // MINOR-7: the layer rule's link (P2's 0.5 statement um) in the classification's units.
  const double link = kLayerLinkUm / in.statement->scale;
  // The device's metal, what the root keeps of it and the one index (notes 5, 6, 12.5).
  out.coincident_note = CheckCoincidentCopies(ec, in.materials);
  out.metal = BuildDeviceMetal(ec, chains, in.materials, in.box);
  Lap(f, out, "metal and conductors");
  KeptLayers layers = KeptTriangleLayers(ec, in.layer_extent, tau_id, link);
  out.layer_ties = layers.ties;
  out.device = BuildKeptDevice(ec, out.metal, in.outer_class, std::move(layers.layer));
  out.index = BuildKeptIndex(ec, chains, out.metal, out.device.layer);
  Lap(f, out, "kept device and index");
  // The items (note 8.1), on the statement's runs (4.3).
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    out.kept.push_back(KeptPolylineOf(ec, chains.chains[c]));
    f.runs.push_back(
        ChainRuns(in.statement->chains[c], out.kept.back(), tau_id * in.statement->scale));
    f.n_metal.push_back(KeptMetalNormals(ec, chains.chains[c]));
    f.conductor.push_back(KeptConductors(out.metal.conductors, chains.chains[c]));
  }
  Lap(f, out, "kept polylines");
  out.build = BuildEdgeItems(ec, chains, f.runs, out.metal);
  // The member triangles' near tests over the ranks where there are several.
  NearSpreadCount near;
  const NearTester tester = (in.spread != nullptr && in.spread->Size() > 1)
                                ? SpreadNearTester(*in.spread, near)
                                : NearTester{};
  AddFaceItems(out.build, ec, chains, out.metal, out.device, in.box, tau, r_o,
               tester ? &tester : nullptr);
  out.near_members += near.members, out.near_members_read += near.read;
  Lap(f, out, "items");
  return f;
}

}  // namespace

// THE FINDINGS' CLAIMS FLAGGED (the header's words; P3B-R55 (2), R56; erratum E17;
// MINORS-OWED 81).
void FlagCheckedClaims(const StationCheck &check, const StationList &S,
                       const KeptIndex &index, const KeptDevice &device, double a,
                       ClaimSet &claims)
{
  const auto n = std::ssize(claims.flags);
  for (std::int64_t c = 0; c < n && check.rowless_finding; c++)
  {
    claims.flags[c] |= kClaimStationCheck;
  }
  for (const std::int32_t c : check.claims)
  {
    if (c >= 0 && c < n)
    {
      claims.flags[c] |= kClaimStationCheck;
    }
  }
  // The stations both lists hold (a row-less finding may be of their sizes).
  const auto n_s = std::min(std::ssize(S.claim), std::ssize(S.x));
  for (std::int64_t i = 0; i < n_s; i++)
  {
    const std::int32_t c = S.claim[i];
    if (c >= 0 && c < n && (claims.flags[c] & kClaimStationCheck) &&
        !(claims.flags[c] & kClaimOpenFace) &&
        OuterFaceNear(index, device, S.x[i], a, kOuterOpen))
    {
      claims.flags[c] |= kClaimOpenFace;
    }
  }
}

namespace
{

// The rest of the stage: the images, the claims, the section test, the homes, the walls
// and the stations (notes 8 to 11), from the front's arrays.
void RunDeviceRest(const DeviceStageInput &in, DeviceStageResult &out, DeviceFront &front)
{
  const EdgeClassification &ec = *in.classification;
  const ChainSet &chains = *in.chains;
  const double R = in.R, tau = kTauR * R, tau_id = FilterTolerance(in.X, R);
  const double r_o = std::sqrt(2.0) * R, D = R + r_o, a = kStationAR * R;
  const double link = kLayerLinkUm / in.statement->scale;
  const auto &runs = front.runs;
  const auto &n_metal = front.n_metal;
  const auto &conductor = front.conductor;
  const std::vector<GammaPiece> pieces = GammaPieces(ec, chains);
  const ContextIntervals intervals =
      BuildContextIntervals(pieces, out.build.items, tau_id, tau, D, r_o);
  Lap(front, out, "pieces and context intervals");
  const auto group = TruncPlaneGroups(out.build.items, tau);
  const auto ends = RightAngleEnds(out.build, ec, chains, tau, D);
  out.images = BuildImages(pieces, out.build, intervals, group, ends, tau, D);
  const ImageFilter filter = BuildImageFilter(out.build, out.images, group, ends, tau);
  out.census = CountOuterFaces(out.build.items, intervals);
  Lap(front, out, "images and outer faces");
  // K2's own rows over the ranks where there are several; where a call does not complete
  // the sweep makes them on the root, as with one rank.
  OwnCuts own;
  const OwnCuts *own_cuts = nullptr;
  if (in.spread != nullptr && in.spread->Size() > 1)
  {
    try
    {
      own = SpreadOwnChainCuts(*in.spread, pieces, out.kept, out.build, intervals.segment,
                               D, tau_id, out.own_rows_read);
      own_cuts = &own;
    }
    catch (const std::exception &)
    {
      out.own_rows_read = 0;
    }
  }
  const ClaimSweep w = SweepClaims(pieces, out.kept, runs, out.build, intervals, out.images,
                                   filter, D, tau_id, own_cuts);
  out.own_rows = w.own_rows;
  Lap(front, out, "claim sweep");
  // The section test, the claims and the homes (notes 9, 10). RunSectionTest reads the band
  // contents and flags the taper neighbours once, on its own claims (package S-B).
  const S2Params p{R, D, tau_id, std::sqrt(kGammaMaxSquared), r_o, tau, kADriveR * R};
  const S2Sources src = BuildS2Sources(out.build, out.images);
  out.test = RunSectionTest(w, pieces, out.kept, n_metal, runs, src, out.build.items, p,
                            in.spread);
  Lap(front, out, "section test");
  out.claims = ClaimSetOf(out.test);
  FillClaimReadings(out.claims, out.kept, in);
  Lap(front, out, "band, taper and claims");
  NearSpreadCount near;
  const NearTester tester = (in.spread != nullptr && in.spread->Size() > 1)
                                ? SpreadNearTester(*in.spread, near)
                                : NearTester{};
  const FacingTriangles facing =
      FacingFaces(ec, out.metal, pieces, tau, p.a_drive, tester ? &tester : nullptr);
  out.near_members += near.members, out.near_members_read += near.read;
  const SectionContents contents = ReadSectionContents(
      out.test, pieces, out.kept, n_metal, conductor, src, out.images, facing, p);
  out.homes = BuildSectionHomes(out.test, contents, out.kept, tau_id);
  Lap(front, out, "section contents and homes");
  // The walls (from P1's one gather, P3B-R38 (2)) and the stations (note 11).
  out.walls = BuildWallFaces(*in.gathered, ec, in.layer_extent, a, tau_id, link, tau,
                             in.permittivity);
  Lap(front, out, "wall faces");
  StationSources ss;
  ss.kept = &out.kept;
  ss.n_metal = &n_metal;
  ss.sheet_metal = [&](const PieceFrame &f, std::int32_t layer)
  { return SheetMetalNear(out.index, out.kept, in.materials, f, a, layer); };
  ss.extent = in.layer_extent;
  ss.link = link;
  ss.R = R;
  ss.images = &out.images;
  ss.n_items = static_cast<std::int32_t>(out.build.items.kind.size());
  ss.walls = out.walls.face;
  std::vector<std::array<double, 4>> wall_box, diel_box;
  std::vector<std::array<Point3, 2>> diel;
  for (const WallFace &f : out.walls.face)
  {
    wall_box.push_back(PlanBoxOf(f.corner));
  }
  for (std::size_t e = 0; e < ec.diel_edge.size(); e++)
  {
    if (ec.diel_class[e] == kClassDiel)
    {
      diel.push_back({ec.node[ec.diel_edge[e][0]], ec.node[ec.diel_edge[e][1]]});
      diel_box.push_back(PlanBoxOf(diel.back()));
    }
  }
  const PlanGrid wall_grid(std::move(wall_box), 2.0 * a),
      diel_grid(std::move(diel_box), 2.0 * a);
  ss.walls_near = [&](const PieceFrame &f)
  { return wall_grid.Query(PiecePlanBox(f, 2.0 * a)); };
  ss.diel_near = [&](const PieceFrame &f)
  {
    std::vector<std::array<Point3, 2>> near;
    for (const std::int32_t e : diel_grid.Query(PiecePlanBox(f, 2.0 * a)))
    {
      near.push_back(diel[e]);
    }
    return near;
  };
  const StationParams sp{a, kStationTR * R, tau_id};
  Lap(front, out, "wall and dielectric grids");
  out.stations = BuildStationLists(out.homes, out.claims, ss, sp);
  Lap(front, out, "station lists");
  ReadStationCurvature(out.stations.stations, out.kept, in);
  Lap(front, out, "station curvature");
  out.check = CheckStationLists(out.stations, out.claims, out.kept, sp,
                                out.metal.conductors.n_conductors);
  FlagCheckedClaims(out.check, out.stations.stations, out.index, out.device, a, out.claims);
  Lap(front, out, "station check");
}

// The check-restore's comparisons (note 13.5). The kept nodes that differ bit for bit (a
// chain's node missing on one side counts).
std::int64_t ChangedKeptNodes(const std::vector<KeptPolyline> &a,
                              const std::vector<KeptPolyline> &b)
{
  std::int64_t n = 0;
  for (std::size_t c = 0; c < std::max(a.size(), b.size()); c++)
  {
    const std::size_t na = (c < a.size()) ? a[c].x.size() : 0,
                      nb = (c < b.size()) ? b[c].x.size() : 0;
    for (std::size_t k = 0; k < std::max(na, nb); k++)
    {
      n += (k >= na || k >= nb ||
            std::memcmp(a[c].x[k].data(), b[c].x[k].data(), sizeof(Point3)) != 0)
               ? 1
               : 0;
    }
  }
  return n;
}

// Two numbers equal within tol, NaN equal to NaN.
bool Near(double x, double y, double tol)
{
  return (std::isnan(x) && std::isnan(y)) || std::abs(x - y) <= tol;
}

// The conductors whose names (their smallest welded node) differ by more than tol; a
// count change counts the difference.
std::int64_t ChangedConductors(const DeviceConductors &a, const DeviceConductors &b,
                               double tol)
{
  const std::size_t n = std::min(a.name.size(), b.name.size());
  std::int64_t changed = std::max(a.name.size(), b.name.size()) - n;
  for (std::size_t i = 0; i < n; i++)
  {
    changed +=
        (Near(a.name[i][0], b.name[i][0], tol) && Near(a.name[i][1], b.name[i][1], tol) &&
         Near(a.name[i][2], b.name[i][2], tol))
            ? 0
            : 1;
  }
  return changed;
}

// The items whose kind, plane (p0, n) or extent (the box of their segments and triangles)
// differ within tol; a count change counts the difference.
std::int64_t ChangedItems(const ItemSet &a, const ItemSet &b, double tol)
{
  const auto Extents = [](const ItemSet &s)
  {
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<std::array<double, 6>> e(s.kind.size(), {inf, inf, inf, -inf, -inf, -inf});
    const auto add = [&](std::int32_t i, const double *p)
    {
      for (int d = 0; d < 3; d++)
      {
        e[i][d] = std::min(e[i][d], p[d]);
        e[i][d + 3] = std::max(e[i][d + 3], p[d]);
      }
    };
    for (std::size_t j = 0; j < s.seg_item.size(); j++)
    {
      add(s.seg_item[j], s.seg_a[j].data());
      add(s.seg_item[j], s.seg_b[j].data());
    }
    for (std::size_t j = 0; j < s.tri_item.size(); j++)
    {
      for (int k = 0; k < 3; k++)
      {
        add(s.tri_item[j], s.tri[j].data() + 3 * k);
      }
    }
    return e;
  };
  const auto ea = Extents(a), eb = Extents(b);
  // As sets: each side in the order of (kind, extent) (an item's id is a name, a rank that
  // a refinement may change; a near tie within tol that orders apart counts as changed).
  const auto Order = [](const ItemSet &s, const std::vector<std::array<double, 6>> &e)
  {
    std::vector<std::size_t> o(s.kind.size());
    std::iota(o.begin(), o.end(), std::size_t(0));
    std::sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j)
              { return std::tie(s.kind[i], e[i]) < std::tie(s.kind[j], e[j]); });
    return o;
  };
  const auto oa = Order(a, ea), ob = Order(b, eb);
  const std::size_t n = std::min(a.kind.size(), b.kind.size());
  std::int64_t changed = std::max(a.kind.size(), b.kind.size()) - n;
  for (std::size_t r = 0; r < n; r++)
  {
    const std::size_t i = oa[r], j = ob[r];
    bool same = a.kind[i] == b.kind[j];
    for (int d = 0; d < 6; d++)
    {
      same = same && Near(ea[i][d], eb[j][d], tol) &&
             (d >= 3 || (Near(a.plane_p0[i][d], b.plane_p0[j][d], tol) &&
                         Near(a.plane_n[i][d], b.plane_n[j][d], tol)));
    }
    changed += same ? 0 : 1;
  }
  return changed;
}

}  // namespace

void RunDeviceStage(const DeviceStageInput &in, DeviceStageResult &out)
{
  const auto started = std::chrono::steady_clock::now();
  DeviceFront front = RunDeviceFront(in, out);
  RunDeviceRest(in, out, front);
  out.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
}

std::string CheckRestoreDeviceStage(const DeviceStageInput &in,
                                    const DeviceStageResult &start, DeviceStageResult &out)
{
  const auto started = std::chrono::steady_clock::now();
  DeviceFront front = RunDeviceFront(in, out);
  const double tau_id = FilterTolerance(in.X, in.R);
  const std::int64_t nodes = ChangedKeptNodes(out.kept, start.kept),
                     conductors = ChangedConductors(out.metal.conductors,
                                                    start.metal.conductors, tau_id),
                     items = ChangedItems(out.build.items, start.build.items, tau_id);
  std::string line;
  if (nodes == 0 && conductors == 0 && items == 0)
  {
    out.build = start.build;
    out.images = start.images;
    out.census = start.census;
    out.test = start.test;
    out.claims = start.claims;
    out.homes = start.homes;
    out.walls = start.walls;
    out.stations = start.stations;
    out.check = start.check;
    Lap(front, out, "restored from the start");
    line =
        "identification v2: after the round the device stage's inputs equal the start's "
        "(kept nodes bit for bit, conductors and items within tau_id): its claims, homes "
        "and stations RESTORED";
  }
  else
  {
    RunDeviceRest(in, out, front);
    line = fmt::format("identification v2: after the round the device stage's inputs "
                       "changed ({} kept nodes, {} conductors, {} items differ from the "
                       "start's): IDENTIFIED AGAIN",
                       nodes, conductors, items);
  }
  out.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  return line;
}

std::string DeviceStageLines(const DeviceStageResult &r, double um_per_unit)
{
  double trunc_cond_length = 0.0, section_length = 0.0;
  std::int64_t trunc_cond = 0, sections = 0;
  for (std::size_t i = 0; i < r.claims.chain.size(); i++)
  {
    const double l = r.claims.t1_k[i] - r.claims.t0_k[i];
    trunc_cond += (r.claims.flags[i] & kClaimTruncCond) ? 1 : 0;
    trunc_cond_length += (r.claims.flags[i] & kClaimTruncCond) ? l : 0.0;
    sections += r.claims.section[i];
    section_length += r.claims.section[i] ? l : 0.0;
  }
  const StationList &S = r.stations.stations;
  std::int64_t t1 = 0;
  for (const auto k : S.claim_kind)
  {
    t1 += (k == kClaimKindT1) ? 1 : 0;
  }
  std::string out =
      OuterFaceLine(r.census, um_per_unit, trunc_cond_length, trunc_cond) + "\n";
  if (!r.coincident_note.empty())
  {
    out += r.coincident_note + "\n";
  }
  const auto &m = r.metal;
  out += fmt::format(
      "identification v2: conductors {}; TWO-PIECES nodes {}; JOINED through "
      "the exterior {}; ALONE {}; junction sub-edges {}; EXTERIOR-EDGE {:.3f} "
      "um in {} pieces\n",
      m.conductors.n_conductors, m.two_pieces_nodes, m.joined.size(),
      std::count(m.conductors.alone.begin(), m.conductors.alone.end(), 1),
      m.junction_subedges, m.exterior_edge_length * um_per_unit, m.exterior_edge_pieces);
  out += fmt::format("identification v2: claims {} ({} section, {:.3f} um); homes {}; "
                     "stations {} ({} of homes, {} of 3D claims), sub-stretches {}; check "
                     "findings {}; layer ties {}; device stage {:.3f} s\n",
                     r.claims.chain.size(), sections, section_length * um_per_unit,
                     r.homes.span_off.empty() ? 0 : r.homes.span_off.size() - 1,
                     S.claim_kind.size(), t1, S.claim_kind.size() - t1,
                     r.stations.subs.stretch.size(), r.check.findings.size(), r.layer_ties,
                     r.seconds);
  // P3B-R55 (2), R56: every finding's text, and the claims flagged by cause.
  for (std::size_t i = 0; i < r.check.findings.size(); i++)
  {
    out += fmt::format("identification v2: station check finding {}: {}\n", i + 1,
                       r.check.findings[i]);
  }
  const auto flagged = [&](std::uint8_t bit)
  {
    return std::count_if(r.claims.flags.begin(), r.claims.flags.end(),
                         [bit](std::uint8_t f) { return (f & bit) != 0; });
  };
  out += fmt::format(
      "identification v2: station check: claims flagged STATION-CHECK {}, of "
      "which OPEN-FACE {} (served raw, counted by cause){}\n",
      flagged(kClaimStationCheck), flagged(kClaimOpenFace),
      r.check.rowless_finding ? "; EVERY claim, as a finding names no row" : "");
  out += "identification v2: device stage units (s):";
  for (std::size_t i = 0; i < r.unit_seconds.size(); i++)
  {
    out += fmt::format("{} {} {:.3f}", (i == 0) ? "" : ";", r.unit_seconds[i].first,
                       r.unit_seconds[i].second);
  }
  out += fmt::format("; own rows {} ({} read on other ranks); near members {} ({} read on "
                     "other ranks)\n",
                     r.own_rows, r.own_rows_read, r.near_members, r.near_members_read);
  return out;
}

// W-78-7: the sha256 of the configuration's mesh file (Model.Mesh) as read; empty for a
// mesh made in memory (no file).
std::string MeshFileSha256(const std::string &path)
{
  if (path.empty())
  {
    return {};
  }
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  std::string bytes(in ? static_cast<std::size_t>(in.tellg()) : 0, '\0');
  in.seekg(0);
  in.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  if (!in)
  {
    throw std::runtime_error("identification v2: the mesh file " + path +
                             " cannot be read for the station files' mesh_sha256");
  }
  return StationSha256Hex(bytes);
}

namespace
{

// W-78-8: the identification's dump digest, the sha256 of the lines '<name> <sha256>' of
// every .npy file of the pass's earlier stages in name order (the same bytes at every rank
// count; the .json files hold the run's seconds and ranks).
std::string NpyDigest(const std::map<std::string, std::string> &files)
{
  std::string lines;
  for (const auto &[name, bytes] : files)
  {
    lines += name.ends_with(".npy") ? name + " " + StationSha256Hex(bytes) + "\n" : "";
  }
  return StationSha256Hex(lines);
}

}  // namespace

std::string StageStopText(std::string_view name, const std::function<void()> &stage)
{
  try
  {
    stage();
  }
  catch (const std::exception &err)
  {
    return fmt::format("IDENTIFICATION v2 STOP in {}: {}", name, err.what());
  }
  return {};
}

std::string DeviceStageOnRoot(const IoData &iodata, const EdgeStageResult &stage,
                              const ChainSet &chains, const StatementStageResult &statement,
                              std::span<const std::array<double, 2>> extent_um,
                              DeviceStageResult &r,
                              std::map<std::string, std::string> &files,
                              std::map<std::string, std::string> &station_files,
                              std::string &lines, const RootSpread *spread)
{
  return StageStopText(
      "the device stage (package P3b)",
      [&]()
      {
        const double k = iodata.units.GetMeshLengthRelativeScale();
        StationFileFacts facts{
            stage.R * k,      kStationTR, kStationAR, MeshFileSha256(iodata.model.mesh),
            NpyDigest(files), 0,          k};
        facts.unit_m = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) / k;
        DeviceStageInput in =
            DeviceStageInputOf(iodata, stage.classification, chains, statement,
                               stage.gathered, extent_um, stage.R, stage.X);
        in.spread = spread;
        RunDeviceStage(in, r);
        facts.n_conductors = r.metal.conductors.n_conductors;
        facts.check_findings = r.check.findings;
        auto list = DeviceListFiles(r.claims, r.homes, r.metal.conductors, r.device, k);
        auto st = StationFiles(r.stations, facts);
        std::string text = DeviceStageLines(
            r, iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e6);
        files.merge(list);
        station_files = std::move(st);
        lines = std::move(text);
      });
}

}  // namespace palace::identv2
