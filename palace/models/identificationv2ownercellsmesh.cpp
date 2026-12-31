// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2ownercellsmesh.hpp"
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <fmt/format.h>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2split.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/interfaceregion.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2::owners
{

namespace
{

Point3 P3(const std::array<double, 3> &a)
{
  return {a[0], a[1], a[2]};
}

// The Region of a Dielectric entry as a Box (commit 4's plain form), from InterfaceRegion's
// own canonical arrays.
Box BoxOfRegion(const InterfaceRegion &region)
{
  Box box;
  box.axis_box = region.HasBox();
  if (box.axis_box)
  {
    box.lo = P3(*region.BoxMin());
    box.hi = P3(*region.BoxMax());
  }
  for (std::size_t i = 0; i < region.SegmentCount(); i++)
  {
    const auto s = region.SegmentArrays(i);
    box.cells.push_back({P3(s[0]), P3(s[1]), P3(s[2])});
  }
  box.distance = region.Distance();
  box.normal = P3(region.Normal());
  return box;
}

}  // namespace

std::vector<TargetEntry> OwnerCellsTargetsOf(const IoData &iodata,
                                             const std::vector<int> &target_interfaces)
{
  std::vector<TargetEntry> entries;
  for (const int index : ConfiguredTargetInterfaces(iodata, true, target_interfaces))
  {
    const auto &d = iodata.boundaries.postpro.dielectric.at(index);
    TargetEntry e;
    e.index = index;
    e.type = static_cast<int>(d.type);
    e.attributes = d.attributes;
    std::sort(e.attributes.begin(), e.attributes.end());
    if (d.region)
    {
      e.boxed = true;
      e.box = BoxOfRegion(InterfaceRegion(d.region->box_min, d.region->box_max,
                                          d.region->segments, d.region->distance,
                                          d.region->normal));
    }
    entries.push_back(std::move(e));
  }
  return entries;
}

OwnerCellsRootInput OwnerCellsRootInputOf(const EdgeClassification &classification,
                                          const std::vector<split::SplitChain> &chains,
                                          const split::OwnerList &list, double R,
                                          double tau_id)
{
  OwnerCellsRootInput in;
  in.R = R;
  in.delta = tau_id;
  for (const auto &s : chains)
  {
    KeptChain c;
    c.x = s.x;
    c.closed = s.loop;
    // The list's unit (ruling P5-R40): P5's kept arclength, split::KeptArclength (one
    // definition, called); a loop's length its last value, the closing piece's end.
    const std::vector<double> xi = split::KeptArclength(s);
    c.xi.assign(xi.begin(), xi.begin() + static_cast<std::ptrdiff_t>(s.x.size()));
    c.length = xi.empty() ? 0.0 : xi.back();
    for (const std::int64_t e : s.seg_subedge)
    {
      c.n_metal.push_back(classification.n_metal.at(static_cast<std::size_t>(e)));
    }
    in.chains.push_back(std::move(c));
  }
  OwnerListColumns cols{list.tier,     list.flags,    list.owner_id,
                        list.span_off, list.prov_off, list.span_chain,
                        list.prov,     list.span_xi0, list.span_xi1};
  in.owners = ReadOwnerList(cols);
  for (const std::uint8_t f : list.flags)
  {
    const bool side = f & (split::kOwnerOffPlane | split::kOwnerMetalSideUndecided);
    in.raw.push_back(static_cast<std::uint8_t>(
        (f & (split::kOwnerStationCheck | split::kOwnerOpenFace)) |
        (side ? (split::kOwnerStationCheck | kRawSide) : 0)));
  }
  // P4-R43 (1), CHAIN-END-ULP: an open chain's first or last span end within tau_id of its
  // end node's xi IS that end: the chain's own number replaces the list's (no two paths are
  // compared for equality). Counted with the largest gap.
  for (auto &o : in.owners)
  {
    in.whole_loop_multi += (o.spans.size() > 1 && o.whole_loop) ? 1 : 0;
    for (auto &sp : o.spans)
    {
      const auto c = static_cast<std::size_t>(sp.chain);
      if (sp.chain < 0 || c >= in.chains.size() || in.chains[c].closed)
      {
        continue;
      }
      for (const auto [end, xi] : {std::pair{&sp.t0, in.chains[c].xi.front()},
                                   std::pair{&sp.t1, in.chains[c].xi.back()}})
      {
        const double gap = std::abs(*end - xi);
        if (gap > 0.0 && gap <= tau_id)
        {
          *end = xi;
          in.chain_end_ulp++;
          in.chain_end_gap = std::max(in.chain_end_gap, gap);
        }
      }
    }
  }
  return in;
}

PieceRules MfemPieceRules(int D)
{
  const auto gauss = [](int n)
  {
    std::vector<std::array<double, 2>> out;
    const mfem::IntegrationRule &g = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2 * n - 1);
    for (int i = 0; i < g.GetNPoints(); i++)
    {
      out.push_back({g.IntPoint(i).x, g.IntPoint(i).weight});
    }
    return out;
  };
  PieceRules r;
  const mfem::IntegrationRule &t = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, D);
  for (int i = 0; i < t.GetNPoints(); i++)
  {
    r.triangle.push_back({t.IntPoint(i).x, t.IntPoint(i).y, t.IntPoint(i).weight});
  }
  r.radial = gauss(RadialPoints(D));
  r.arc = gauss(ArcPoints(D));
  r.parabola = gauss(ParabolaPoints(D));
  return r;
}

int DensityDegree(const IoData &iodata)
{
  const int p = iodata.solver.order;
  return (iodata.problem.type == ProblemType::ELECTROSTATIC) ? 2 * (p - 1) : 2 * p;
}

namespace
{

// P4-R42 (1): the boundary element's map (the mesh's Nodes, any order and basis) at the
// reference points of its nodal element against the straight-sided image of those points
// through its corners (affine on a triangle, bilinear on a quadrilateral, MFEM's reference
// vertices (0, 0), (1, 0), (0, 1) | (1, 1), (0, 1)), within delta per coordinate: a map of
// degree p equal to that image on its degree-p points is that image. Without Nodes the
// element is its corners: flat.
bool StraightSided(const mfem::ParMesh &mesh, int be, const std::vector<Point3> &v,
                   double delta)
{
  const mfem::GridFunction *nodes = mesh.GetNodes();
  if (!nodes)
  {
    return true;
  }
  const mfem::IntegrationRule &ref = nodes->FESpace()->GetBE(be)->GetNodes();
  mfem::IsoparametricTransformation T;
  mesh.GetBdrElementTransformation(be, &T);
  mfem::Vector x(3);
  for (int i = 0; i < ref.GetNPoints(); i++)
  {
    const mfem::IntegrationPoint &ip = ref.IntPoint(i);
    T.Transform(ip, x);
    const double s = ip.x, t = ip.y;
    for (int c = 0; c < 3; c++)
    {
      const double image = (v.size() == 3)
                               ? v[0][c] + s * (v[1][c] - v[0][c]) + t * (v[2][c] - v[0][c])
                               : (1.0 - s) * (1.0 - t) * v[0][c] + s * (1.0 - t) * v[1][c] +
                                     s * t * v[2][c] + (1.0 - s) * t * v[3][c];
      if (!(std::abs(x(c) - image) <= delta))
      {
        return false;
      }
    }
  }
  return true;
}

}  // namespace

std::vector<TargetElement> LocalTargetElements(const mfem::ParMesh &mesh,
                                               const std::vector<TargetEntry> &entries,
                                               double delta)
{
  std::map<int, std::vector<std::int32_t>> holding;  // attribute -> the entries holding it
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    for (const int a : entries[e].attributes)
    {
      holding[a].push_back(static_cast<std::int32_t>(e));
    }
  }
  std::vector<TargetElement> out;
  mfem::Array<int> vertices;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const auto it = holding.find(mesh.GetBdrAttribute(be));
    if (it == holding.end())
    {
      continue;
    }
    TargetElement t;
    t.entries = it->second;
    t.boundary_element = be;
    mesh.GetBdrElementVertices(be, vertices);
    for (const int v : vertices)
    {
      t.corners.push_back(P3(mesh::GetVertexCoordinates(mesh, v)));
    }
    t.flat = (t.corners.size() == 3 || t.corners.size() == 4) &&
             StraightSided(mesh, be, t.corners, delta);
    if (t.flat && t.corners.size() == 4)
    {
      const auto &v = t.corners;
      for (int c = 0; c < 3; c++)
      {
        t.bilinear =
            t.bilinear || !(std::abs(v[0][c] - v[1][c] + v[2][c] - v[3][c]) <= delta);
      }
    }
    out.push_back(std::move(t));
  }
  return out;
}

namespace
{

// One array from the root to every rank, its length first (bit for bit).
template <typename T>
void BroadcastVector(std::vector<T> &v, MPI_Comm comm)
{
  std::int64_t n = static_cast<std::int64_t>(v.size());
  Mpi::Broadcast(1, &n, 0, comm);
  v.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, v.data(), 0, comm);
}

void BroadcastText(std::string &s, MPI_Comm comm)
{
  std::vector<char> c(s.begin(), s.end());
  BroadcastVector(c, comm);
  s.assign(c.begin(), c.end());
}

}  // namespace

namespace
{

// P4-R43 (3): the chains whose own spans fail the load check alone (every owner's spans on
// the chain, renumbered to chain 0); every owner holding a span on one is RAW (bit 5), as
// an owner with a span on no chain (the span dropped) or a WHOLE_LOOP row without a
// whole-loop span. Counted with the failing chains' length in nm.
void MarkPartitionRaw(std::vector<OwnerRecord> &owners,
                      const std::vector<KeptChain> &chains, double nm_per_unit,
                      std::vector<std::uint8_t> &raw, BroadcastGeometry &out)
{
  std::vector<std::vector<std::size_t>> on(chains.size());
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    auto &sp = owners[o].spans;
    const auto off =
        std::remove_if(sp.begin(), sp.end(), [&](const Span &s)
                       { return s.chain < 0 || std::size_t(s.chain) >= chains.size(); });
    const bool whole = std::any_of(sp.begin(), off, [](const Span &s) { return s.whole; });
    raw[o] |= (off != sp.end() || (owners[o].whole_loop && !whole)) ? kRawPartition : 0;
    sp.erase(off, sp.end());
    for (const auto &s : sp)
    {
      on[static_cast<std::size_t>(s.chain)].push_back(o);
    }
  }
  for (std::size_t c = 0; c < chains.size(); c++)
  {
    std::sort(on[c].begin(), on[c].end());
    on[c].erase(std::unique(on[c].begin(), on[c].end()), on[c].end());
    std::vector<OwnerRecord> sub;
    for (const std::size_t o : on[c])
    {
      OwnerRecord r = owners[o];
      r.spans.clear();
      r.whole_loop = false;
      for (Span s : owners[o].spans)
      {
        if (std::size_t(s.chain) == c)
        {
          r.whole_loop = r.whole_loop || s.whole;
          s.chain = 0;
          r.spans.push_back(s);
        }
      }
      sub.push_back(std::move(r));
    }
    if (!CheckOwnerListPartition(sub, std::span(&chains[c], 1), nm_per_unit).ok)
    {
      out.partition_chains++;
      out.partition_length_nm += chains[c].length * nm_per_unit;
      for (const std::size_t o : on[c])
      {
        raw[o] |= kRawPartition;
      }
    }
  }
  out.partition_owners = std::count_if(raw.begin(), raw.end(), [](std::uint8_t r)
                                       { return (r & kRawPartition) != 0; });
}

// P4-R43 (3): THE CANONICAL ORDER WITH A FULL KEY TIE: the rows in KeyLess order, a full
// tie broken by P5's row (a stable sort); every tied owner RAW (bit 6, CANONICAL-KEY-TIE).
CanonicalOrder OrderWithTies(const std::vector<OwnerKey> &keys,
                             std::vector<std::uint8_t> &raw, BroadcastGeometry &out)
{
  CanonicalOrder order;
  order.row.resize(keys.size());
  std::iota(order.row.begin(), order.row.end(), 0);
  std::stable_sort(order.row.begin(), order.row.end(), [&](std::int32_t a, std::int32_t b)
                   { return KeyLess(keys[std::size_t(a)], keys[std::size_t(b)]); });
  order.index.assign(keys.size(), -1);
  for (std::size_t k = 0; k < keys.size(); k++)
  {
    order.index[std::size_t(order.row[k])] = static_cast<std::int32_t>(k);
    if (k > 0 &&
        !KeyLess(keys[std::size_t(order.row[k - 1])], keys[std::size_t(order.row[k])]))
    {
      raw[std::size_t(order.row[k - 1])] |= kRawKeyTie;
      raw[std::size_t(order.row[k])] |= kRawKeyTie;
    }
  }
  out.key_tie_owners = std::count_if(raw.begin(), raw.end(),
                                     [](std::uint8_t r) { return (r & kRawKeyTie) != 0; });
  return order;
}

}  // namespace

namespace
{

// THE ROOT'S ONE COMPUTATION (8.1; P4-R43 (3)): the load check, the keys, the canonical
// order and the owner segments, packed for the broadcast. A load-check failure makes the
// owners holding a span on a failing chain RAW (bit 5, OWNER-LIST-PARTITION), a full key
// tie the tied owners (bit 6, CANONICAL-KEY-TIE; the order then breaks the tie by P5's
// row): counted, never a stop.
void RootGeometry(const OwnerCellsRootInput &root, double nm_per_unit,
                  BroadcastGeometry &out, std::vector<std::int64_t> &ints,
                  std::vector<double> &reals)
{
  std::vector<OwnerRecord> owners = root.owners;
  std::vector<std::uint8_t> raw = root.raw;
  out.chain_end_ulp = root.chain_end_ulp;
  out.whole_loop_multi = root.whole_loop_multi;
  out.chain_end_gap_nm = root.chain_end_gap * nm_per_unit;
  if (!CheckOwnerListPartition(owners, root.chains, nm_per_unit).ok)
  {
    MarkPartitionRaw(owners, root.chains, nm_per_unit, raw, out);
  }
  std::vector<OwnerKey> keys;
  for (const auto &o : owners)
  {
    keys.push_back(CanonicalKey(o, root.chains));
  }
  CanonicalOrder order = OrderOwners(keys);
  if (!order.stop.ok)
  {
    order = OrderWithTies(keys, raw, out);
  }
  const auto segments = BuildOwnerSegments(owners, root.chains, order);
  ints = {static_cast<std::int64_t>(root.chains.size()),
          static_cast<std::int64_t>(segments.size()),
          static_cast<std::int64_t>(order.row.size())};
  reals = {root.R, root.delta};
  for (const auto &c : root.chains)
  {
    ints.insert(ints.end(), {static_cast<std::int64_t>(c.x.size()), c.closed ? 1 : 0,
                             static_cast<std::int64_t>(c.n_metal.size())});
    for (const auto &x : c.x)
    {
      reals.insert(reals.end(), x.begin(), x.end());
    }
    reals.insert(reals.end(), c.xi.begin(), c.xi.end());
    reals.push_back(c.length);
    for (const auto &n : c.n_metal)
    {
      reals.insert(reals.end(), n.begin(), n.end());
    }
  }
  for (const auto &s : segments)
  {
    ints.insert(ints.end(), {s.chain, s.piece, s.owner});
    reals.insert(reals.end(), {s.a[0], s.a[1], s.a[2], s.b[0], s.b[1], s.b[2], s.t0, s.t1});
  }
  for (const std::int32_t r : order.row)
  {
    const OwnerKey &k = keys[static_cast<std::size_t>(r)];
    ints.insert(ints.end(), {r, static_cast<std::int64_t>(owners[r].tier), raw[r], k.tier});
    for (const auto &p : {k.p_min, k.direction, k.metal_side})
    {
      reals.insert(reals.end(), p.begin(), p.end());
    }
    reals.push_back(k.length);
  }
}

}  // namespace

BroadcastGeometry BroadcastOwnerGeometry(MPI_Comm comm, const OwnerCellsRootInput *root,
                                         double nm_per_unit)
{
  BroadcastGeometry out;
  OwnerGeometry &g = out.g;
  std::vector<std::int64_t> ints;  // the root's arrays, then every rank's
  std::vector<double> reals;
  if (root)
  {
    try
    {
      RootGeometry(*root, nm_per_unit, out, ints, reals);
    }
    catch (const std::exception &err)
    {
      out.stop = {false, "OWNER-CELLS-DEFECT", err.what()};
    }
  }
  int ok = out.stop.ok ? 1 : 0;
  Mpi::Broadcast(1, &ok, 0, comm);
  out.stop.ok = (ok == 1);
  if (!out.stop.ok)
  {
    BroadcastText(out.stop.stop, comm);
    BroadcastText(out.stop.message, comm);
    return out;
  }
  BroadcastVector(ints, comm);
  BroadcastVector(reals, comm);
  // Every rank (the root too) unpacks the same arrays: one geometry, bit for bit.
  std::size_t i = 0, r = 0;
  const auto take3 = [&]() { return Point3{reals[r], reals[r + 1], reals[r + 2]}; };
  const std::int64_t n_chains = ints[i++], n_segments = ints[i++], n_owners = ints[i++];
  g.R = reals[r++];
  g.delta = reals[r++];
  for (std::int64_t c = 0; c < n_chains; c++)
  {
    KeptChain kc;
    const std::int64_t n = ints[i++];
    kc.closed = (ints[i++] == 1);
    const std::int64_t pieces = ints[i++];
    for (std::int64_t k = 0; k < n; k++, r += 3)
    {
      kc.x.push_back(take3());
    }
    kc.xi.assign(reals.begin() + static_cast<std::ptrdiff_t>(r),
                 reals.begin() + static_cast<std::ptrdiff_t>(r + n));
    r += static_cast<std::size_t>(n);
    kc.length = reals[r++];
    for (std::int64_t k = 0; k < pieces; k++, r += 3)
    {
      kc.n_metal.push_back(take3());
    }
    g.chains.push_back(std::move(kc));
  }
  for (std::int64_t s = 0; s < n_segments; s++)
  {
    OwnerSegment seg;
    seg.chain = static_cast<std::int32_t>(ints[i++]);
    seg.piece = static_cast<std::int32_t>(ints[i++]);
    seg.owner = static_cast<std::int32_t>(ints[i++]);
    seg.a = take3();
    seg.b = Point3{reals[r + 3], reals[r + 4], reals[r + 5]};
    seg.t0 = reals[r + 6];
    seg.t1 = reals[r + 7];
    r += 8;
    g.segments.push_back(seg);
  }
  for (std::int64_t k = 0; k < n_owners; k++)
  {
    out.row.push_back(static_cast<std::int32_t>(ints[i++]));
    out.tier.push_back(static_cast<std::uint8_t>(ints[i++]));
    out.raw.push_back(static_cast<std::uint8_t>(ints[i++]));
    OwnerKey key;
    key.tier = static_cast<std::uint8_t>(ints[i++]);
    key.p_min = take3();
    key.direction = Point3{reals[r + 3], reals[r + 4], reals[r + 5]};
    key.metal_side = Point3{reals[r + 6], reals[r + 7], reals[r + 8]};
    key.length = reals[r + 9];
    r += 10;
    g.keys.push_back(key);
  }
  return out;
}

namespace
{

// The area of a root triangle in its face frame, and of an element by its corners (a
// quadrilateral as the two triangles at its lexicographically smallest corner, C16).
double RootArea(const std::array<Point2, 3> &t)
{
  return 0.5 * std::abs((t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) -
                        (t[1][1] - t[0][1]) * (t[2][0] - t[0][0]));
}

double TriangleArea(const Point3 &a, const Point3 &b, const Point3 &c)
{
  const Point3 u{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const Point3 v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
  const double x = u[1] * v[2] - u[2] * v[1], y = u[2] * v[0] - u[0] * v[2],
               z = u[0] * v[1] - u[1] * v[0];
  return 0.5 * std::sqrt(x * x + y * y + z * z);
}

double CornerArea(const std::vector<Point3> &v)
{
  if (v.size() == 3)
  {
    return TriangleArea(v[0], v[1], v[2]);
  }
  const std::size_t m =
      static_cast<std::size_t>(std::min_element(v.begin(), v.end()) - v.begin());
  const auto &a = v[m], &b = v[(m + 1) % 4], &c = v[(m + 2) % 4], &d = v[(m + 3) % 4];
  return TriangleArea(a, b, c) + TriangleArea(a, c, d);
}

// A raw owner's samples booked under its cause (P4-R42 (2)): OPEN-FACE where bit 4 is set
// (a cause within STATION-CHECK), else STATION-CHECK.
void BookRaw(std::vector<OwnedSample> &samples, const BroadcastGeometry &geometry,
             std::size_t from)
{
  for (std::size_t i = from; i < samples.size(); i++)
  {
    OwnedSample &q = samples[i];
    q.owner = SampleLabelOf(geometry, q.owner);
  }
}

}  // namespace

std::int32_t SampleLabelOf(const BroadcastGeometry &geometry, std::int32_t owner)
{
  const std::uint8_t raw = (owner >= 0) ? geometry.raw[static_cast<std::size_t>(owner)] : 0;
  return (raw & split::kOwnerOpenFace)       ? kLabelRawOpenFace
         : (raw & kRawSide)                  ? kLabelRawSide
         : (raw & split::kOwnerStationCheck) ? kLabelRawStationCheck
         : (raw & kRawPartition)             ? kLabelRawPartition
         : (raw & kRawKeyTie)                ? kLabelRawKeyTie
                                             : owner;
}

namespace
{

// A defect raised on some ranks (an exception's text), told on every rank: true on every
// rank when any failed; the texts gathered to the root into text.
bool AnyRankFailed(MPI_Comm comm, const std::string &local_error, std::string &text)
{
  bool failed = !local_error.empty();
  Mpi::GlobalOr(1, &failed, comm);
  if (failed)
  {
    const std::vector<char> mine(local_error.begin(), local_error.end());
    const auto all = Mpi::GatherLarge(mine, 0, comm);
    text = "IDENTIFICATION v2 STOP in the owner cells (package P4): " +
           std::string(all.begin(), all.end());
  }
  return failed;
}

}  // namespace

// THE CELLS THE OWNER CELLS' QUERIES READ ON THIS PROCESS: SubdivideElement queries
// Near(cK, R + rK) at each flat triangle's centre and Near(c, R + delta) at a leaf's centre
// (a point of that triangle): both points lie in the box of the element's corners within a
// few ulp and both radii are at most R + max(rK_e, delta), rK_e the largest rK of its
// triangles (the subdivision's own expressions): the blocks of that box and reach (their
// one cell more a side holds a point's or a radius's round-off). An element that is not
// flat, or whose triangles stop, makes no query.
CellBlocks StageCellBlocks(const std::vector<TargetElement> &elements,
                           const OwnerGeometry &g)
{
  CellBlocks blocks(g.R, CellBlocks::SideFor(g.R + g.delta, g.R));
  for (const TargetElement &t : elements)
  {
    const TargetTriangles tt =
        t.flat ? FlatTriangles(t.corners, 1, g.delta) : TargetTriangles{};
    if (!t.flat || !tt.stop.ok || t.corners.empty())
    {
      continue;
    }
    double rK = 0.0;
    for (const auto &T : tt.triangles)
    {
      const Point3 cK{(T[0][0] + T[1][0] + T[2][0]) / 3.0,
                      (T[0][1] + T[1][1] + T[2][1]) / 3.0,
                      (T[0][2] + T[1][2] + T[2][2]) / 3.0};
      for (const auto &v : T)
      {
        const double dx = v[0] - cK[0], dy = v[1] - cK[1], dz = v[2] - cK[2];
        rK = std::max(rK, std::sqrt(dx * dx + dy * dy + dz * dz));
      }
    }
    Point3 lo = t.corners[0], hi = lo;
    bool finite = true;
    for (const Point3 &v : t.corners)
    {
      for (std::size_t d = 0; d < 3; d++)
      {
        lo[d] = std::min(lo[d], v[d]), hi[d] = std::max(hi[d], v[d]);
        finite = finite && std::isfinite(v[d]);
      }
    }
    if (finite && std::isfinite(rK))  // else no block: its query, if any, stops by name
    {
      blocks.Add(lo, hi, g.R + std::max(rK, g.delta));
    }
  }
  return blocks;
}

OwnerCellsResult RunOwnerCells(MPI_Comm comm, const std::vector<TargetEntry> &entries,
                               const std::vector<TargetElement> &elements,
                               const BroadcastGeometry &geometry, const PieceRules &rules,
                               const StoredOwnerInputs &stored, const StationList *stations,
                               const OwnerCellsRootInput *root)
{
  OwnerCellsResult res;
  OwnerCellsCounts &cn = res.counts;
  const OwnerGeometry &g = geometry.g;
  const SegmentGrid grid(g.segments, g.R, StageCellBlocks(elements, g));  // its own cells
  const auto n = static_cast<std::int32_t>(entries.size());
  std::vector<BoxCrossing> crossing(entries.size());
  std::vector<std::tuple<std::int32_t, std::int32_t, double>> booked;  // slot, label, area
  res.sample_off.push_back(0);
  res.frame_off.push_back(0);
  std::string local_error;  // a defect on this rank, told on every rank before a collective
  try
  {
    for (const TargetElement &t : elements)
    {
      cn.elements++;
      ElementCells cells;
      if (t.flat)
      {
        cells = SubdivideElement(t.corners, 1, g, grid);
      }
      if (!t.flat || !cells.stop.ok)
      {
        // CURVED-TARGET-ELEMENT (P4-R42 (1)) or DEGENERATE-TARGET-ELEMENT (P4-R46: a face
        // frame that is not finite): no cell work; its corners' area booked by its cause.
        const bool degenerate = t.flat && cells.stop.stop == kStopDegenerateTargetElement;
        (degenerate ? cn.degenerate : cn.curved)++;
        const double area = CornerArea(t.corners);
        for (const std::int32_t e : t.entries)
        {
          booked.emplace_back(e, degenerate ? kLabelDegenerate : kLabelCurved, area);
          booked.emplace_back(e, kLabelFace, area);
        }
        res.sample_off.push_back(static_cast<std::int64_t>(res.samples.size()));
        res.frame_off.push_back(static_cast<std::int64_t>(res.frames.size()));
        continue;
      }
      cn.bilinear += t.bilinear ? 1 : 0;
      cn.leaves += cells.leaves;
      cn.cut_leaves += cells.cut_leaves;
      cn.split_roots += cells.split_roots;
      cn.area_check_splits += cells.area_check_splits;
      cn.uncertified_leaves += static_cast<std::int64_t>(cells.uncertified.size());
      cn.net_splits += cells.net_splits;
      cn.premise_splits += cells.premise_splits;
      for (const auto &u : cells.uncertified)
      {
        cn.uncertified_net += (u.cause == UncertifiedCause::kAreaNet) ? 1 : 0;
        cn.uncertified_premise += (u.cause == UncertifiedCause::kSitePremise) ? 1 : 0;
      }
      std::vector<OwnedSample> whole;
      AppendElementSamples(cells, rules, whole);
      BookRaw(whole, geometry, 0);
      for (const std::int32_t e : t.entries)
      {
        for (const auto &root_triangle : cells.roots)
        {
          booked.emplace_back(e, kLabelFace, RootArea(root_triangle));
        }
        for (OwnedSample q : whole)
        {
          q.box = e;
          res.samples.push_back(q);
        }
        if (entries[static_cast<std::size_t>(e)].boxed)
        {
          const auto copies = ClipToBox(cells.frames, cells.parts,
                                        entries[static_cast<std::size_t>(e)].box);
          NoteCopies(copies, crossing[static_cast<std::size_t>(e)]);
          // P4-R46 (F3): the box row's face is its copies' closed-form area (the outside
          // label's included), read against their samples as the whole's face is.
          for (const ElementPart &p : copies.inside)
          {
            booked.emplace_back(n + e, kLabelFace, p.cut.sign * RegionArea(p.cut.region));
          }
          const std::size_t from = res.samples.size();
          AppendPartSamples(copies.inside, n + e, rules, res.samples);
          BookRaw(res.samples, geometry, from);
        }
      }
      res.frames.insert(res.frames.end(), cells.frames.begin(), cells.frames.end());
      res.roots.insert(res.roots.end(), cells.roots.begin(), cells.roots.end());
      res.sample_off.push_back(static_cast<std::int64_t>(res.samples.size()));
      res.frame_off.push_back(static_cast<std::int64_t>(res.frames.size()));
    }
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  std::string text;
  if (AnyRankFailed(comm, local_error, text))
  {
    res.stop = {false, "OWNER-CELLS-DEFECT", text};
    return res;
  }
  cn.samples = static_cast<std::int64_t>(res.samples.size());
  // ONE AREA SCALE over every rank (8.4 (2); C15): the largest |term| by one MAX reduction.
  double largest = 0.0;
  for (const auto &q : res.samples)
  {
    largest = std::max(largest, std::abs(q.weight));
  }
  for (const auto &b : booked)
  {
    largest = std::max(largest, std::abs(std::get<2>(b)));
  }
  Mpi::GlobalMax(1, &largest, comm);
  const int e_area = ScaleExponent(largest);  // one value on every rank: so is a throw
  CellLedger local(e_area, e_area);
  try  // P4-R46 (F1): a term that is not finite on one rank is told before the reduction
  {
    for (std::size_t k = 0; k + 1 < res.sample_off.size(); k++)
    {
      const auto s0 = static_cast<std::size_t>(res.sample_off[k]),
                 s1 = static_cast<std::size_t>(res.sample_off[k + 1]),
                 f0 = static_cast<std::size_t>(res.frame_off[k]),
                 f1 = static_cast<std::size_t>(res.frame_off[k + 1]);
      const std::vector<std::vector<BernsteinDensity>> none(f1 - f0);
      local.Add(std::span<const OwnedSample>(res.samples).subspan(s0, s1 - s0),
                std::span<const std::array<Point2, 3>>(res.roots).subspan(f0, f1 - f0),
                none);
    }
    for (const auto &[slot, label, area] : booked)
    {
      local.AddTerm(slot, label, -1, area);
    }
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  if (AnyRankFailed(comm, local_error, text))
  {
    res.stop = {false, "OWNER-CELLS-DEFECT", text};
    return res;
  }
  try
  {
    res.ledger = ReduceLedger(comm, local);
  }
  catch (const std::exception &err)  // the root's merge failure, thrown on every rank alike
  {
    res.stop = {false, "OWNER-CELLS-DEFECT", err.what()};
    return res;
  }
  std::array<std::int64_t, 14> sums{cn.elements,
                                    cn.curved,
                                    cn.bilinear,
                                    cn.leaves,
                                    cn.cut_leaves,
                                    cn.split_roots,
                                    cn.area_check_splits,
                                    cn.uncertified_leaves,
                                    cn.samples,
                                    cn.net_splits,
                                    cn.premise_splits,
                                    cn.uncertified_net,
                                    cn.uncertified_premise,
                                    cn.degenerate};
  Mpi::GlobalSum(static_cast<int>(sums.size()), sums.data(), comm);
  std::tie(cn.elements, cn.curved, cn.bilinear, cn.leaves, cn.cut_leaves, cn.split_roots,
           cn.area_check_splits, cn.uncertified_leaves, cn.samples, cn.net_splits,
           cn.premise_splits, cn.uncertified_net, cn.uncertified_premise, cn.degenerate) =
      std::tie(sums[0], sums[1], sums[2], sums[3], sums[4], sums[5], sums[6], sums[7],
               sums[8], sums[9], sums[10], sums[11], sums[12], sums[13]);
  cn.owners = static_cast<std::int64_t>(g.keys.size());
  cn.segments = static_cast<std::int64_t>(g.segments.size());
  for (const std::uint8_t r : geometry.raw)
  {
    cn.raw_open_face += (r & split::kOwnerOpenFace) ? 1 : 0;
    cn.raw_station_check +=
        ((r & split::kOwnerStationCheck) && !(r & (split::kOwnerOpenFace | kRawSide))) ? 1
                                                                                       : 0;
    cn.raw_side += ((r & kRawSide) && !(r & split::kOwnerOpenFace)) ? 1 : 0;
  }
  // THE CROSSING OWNERS (6.4, 6.5): every rank's marks gathered to the root and joined.
  std::vector<std::int64_t> marks;
  for (std::size_t e = 0; e < crossing.size(); e++)
  {
    for (const auto &[owner, side] : crossing[e].marks)
    {
      marks.insert(marks.end(),
                   {static_cast<std::int64_t>(e), owner, side[0] ? 1 : 0, side[1] ? 1 : 0});
    }
  }
  const auto all = Mpi::GatherLarge(marks, 0, comm);
  if (!root)
  {
    return res;
  }
  std::map<std::pair<std::int64_t, std::int64_t>, std::array<bool, 2>> joined;
  for (std::size_t k = 0; k + 3 < all.size(); k += 4)
  {
    auto &side = joined[{all[k], all[k + 1]}];
    side[0] = side[0] || all[k + 2] == 1;
    side[1] = side[1] || all[k + 3] == 1;
  }
  StationOwners station_owner;
  if (!stored.station_domain.empty() && stations)
  {
    const StationListColumns cols{stations->claim_kind, stations->stretch, stations->claim,
                                  stations->chain,      stations->s_lo,    stations->s_hi};
    station_owner = ReadStations(cols, root->owners, root->chains, 1.0);
    if (!station_owner.stop.ok)
    {
      throw std::runtime_error(station_owner.stop.stop + ": " + station_owner.stop.message);
    }
  }
  for (const auto &[key, side] : joined)
  {
    if (!(side[0] && side[1]) || key.second < 0)
    {
      continue;  // wholly inside or outside its box, or no owner's copy
    }
    CrossingOwner c;
    c.entry = static_cast<std::int32_t>(key.first);
    c.owner = static_cast<std::int32_t>(key.second);
    const auto k = static_cast<std::size_t>(c.owner);
    const std::int32_t row = geometry.row[k];
    if (geometry.raw[k] != 0)
    {
      const std::uint8_t r = geometry.raw[k];
      c.cause = (r & split::kOwnerOpenFace)       ? CrossingCause::kRawOpenFace
                : (r & kRawSide)                  ? CrossingCause::kRawSide
                : (r & split::kOwnerStationCheck) ? CrossingCause::kRawStationCheck
                : (r & kRawPartition)             ? CrossingCause::kRawPartition
                                                  : CrossingCause::kRawKeyTie;
    }
    else if (geometry.tier[k] == static_cast<std::uint8_t>(Tier::kSectionHome))
    {
      c.cause = station_owner.owner.empty() ? CrossingCause::kNoStationDomain
                                            : CrossingCause::kStationsClassed;
      for (std::size_t s = 0; s < station_owner.owner.size(); s++)
      {
        if (station_owner.owner[s] != row)
        {
          continue;
        }
        const StationDomain &d = stored.station_domain.at(s);
        const SectionStation st{P3(stations->x[s]),
                                P3(stations->u[s]),
                                P3(stations->n_m[s]),
                                P3(stations->n_z[s]),
                                stations->s_hi[s] - stations->s_lo[s],
                                d.a,
                                d.b,
                                d.z0,
                                d.z1};
        const auto part = StationBoxPart(st, entries[key.first].box, g.delta);
        c.stations[part.off_axes ? 3 : static_cast<int>(part.station_class)]++;
      }
    }
    else if (stored.box_entry.empty())
    {
      c.cause = CrossingCause::kBoxEntryUnread;
    }
    else
    {
      c.cause = stored.box_entry.at(key.first).at(static_cast<std::size_t>(row))
                    ? CrossingCause::kBoxEntry
                    : CrossingCause::kRawUndeclared;
    }
    cn.crossing[static_cast<std::size_t>(c.cause)]++;
    res.crossing.push_back(c);
  }
  return res;
}

CellLedger ReduceLedger(MPI_Comm comm, const CellLedger &local)
{
  std::vector<std::int64_t> flat;
  for (const auto &row : local.Rows())
  {
    flat.insert(flat.end(), row.begin(), row.end());
  }
  const auto all = Mpi::GatherLarge(flat, 0, comm);
  CellLedger sum(0, 0);  // every merged accumulator keeps its row's scale
  std::string local_error, text;
  try  // the root's merge alone can fail (two scales, the carry headroom): told on every
       // rank
  {
    std::vector<std::array<std::int64_t, 9>> rows(all.size() / 9);
    for (std::size_t i = 0; i < rows.size(); i++)
    {
      std::copy_n(all.begin() + static_cast<std::ptrdiff_t>(9 * i), 9, rows[i].begin());
    }
    sum.MergeRows(rows);
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  if (AnyRankFailed(comm, local_error, text))
  {
    throw std::runtime_error(text);  // on every rank alike
  }
  return sum;
}

CellLedger SampleEnergies(MPI_Comm comm, const OwnerCellsResult &result,
                          const std::function<double(const Point3 &)> &density)
{
  std::vector<double> term(result.samples.size());
  double largest = 0.0;
  std::string local_error, text;
  try  // P4-R46 (F1): a density that throws or is not finite on one rank is told on all
  {
    for (std::size_t k = 0; k + 1 < result.sample_off.size(); k++)
    {
      const auto f0 = static_cast<std::size_t>(result.frame_off[k]);
      for (auto i = static_cast<std::size_t>(result.sample_off[k]);
           i < static_cast<std::size_t>(result.sample_off[k + 1]); i++)
      {
        const OwnedSample &q = result.samples[i];
        const FaceFrame &f = result.frames[f0 + static_cast<std::size_t>(q.triangle)];
        term[i] = q.weight * density(FromFace(f, q.x));
        largest = std::max(largest, std::abs(term[i]));
        if (!std::isfinite(term[i]))
        {
          local_error = "a density term is not finite";
        }
      }
    }
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  if (AnyRankFailed(comm, local_error, text))
  {
    throw std::runtime_error(text);  // on every rank alike
  }
  Mpi::GlobalMax(1, &largest, comm);
  CellLedger local(0, ScaleExponent(largest));
  for (std::size_t i = 0; i < term.size(); i++)
  {
    local.AddTerm(result.samples[i].box, result.samples[i].owner, 0, term[i]);
  }
  return ReduceLedger(comm, local);
}

namespace
{

// An array as its C-order little-endian .npy file of the given shape (P0's npy writer).
template <typename T>
std::string Npy(const std::vector<T> &v, std::vector<std::size_t> shape)
{
  static_assert(std::endian::native == std::endian::little);
  npy::NpyArray a;
  a.descr = std::is_same_v<T, std::uint8_t>   ? "|u1"
            : std::is_same_v<T, std::int32_t> ? "<i4"
            : std::is_same_v<T, std::int64_t> ? "<i8"
                                              : "<f8";
  static_assert(std::is_same_v<T, std::uint8_t> || std::is_same_v<T, std::int32_t> ||
                std::is_same_v<T, std::int64_t> || std::is_same_v<T, double>);
  a.shape = std::move(shape);
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
  return npy::FormatNpy(a);
}

std::vector<double> Scaled(const std::vector<double> &v, double k)
{
  std::vector<double> w(v);
  for (double &x : w)
  {
    x *= k;
  }
  return w;
}

// The ledger's labels of a slot that are not owners, in the dump's column order.
constexpr std::array<std::int32_t, 10> kFaceColumns = {
    kLabelFace,        kPartOutside, kPartUncertified,   kLabelRawStationCheck,
    kLabelRawOpenFace, kLabelCurved, kLabelRawPartition, kLabelRawKeyTie,
    kLabelDegenerate,  kLabelRawSide};

}  // namespace

namespace
{

// A slot's columns (kFaceColumns, then the owners' sum) and its closure |face - the rest|.
struct SlotSums
{
  std::array<double, kFaceColumns.size() + 1> col{};
  double closure = 0.0;
};
SlotSums SlotOf(const CellLedger &ledger, std::int32_t slot)
{
  SlotSums out;
  for (std::size_t i = 0; i < kFaceColumns.size(); i++)
  {
    out.col[i] = ledger.Area(slot, kFaceColumns[i]);
  }
  std::vector<double> owners;
  for (const std::int32_t label : ledger.Labels(slot))
  {
    (label >= 0) ? owners.push_back(ledger.Area(slot, label)) : void();
  }
  out.col.back() = ExactSum(owners);
  const std::vector<double> rest(out.col.begin() + 1, out.col.end());
  out.closure = std::abs(out.col[0] - ExactSum(rest));
  return out;
}

}  // namespace

std::map<std::string, std::string>
OwnerCellsDumpFiles(const BroadcastGeometry &geometry,
                    const std::vector<TargetEntry> &entries, const OwnerCellsResult &result,
                    double k, int D)
{
  const OwnerGeometry &g = geometry.g;
  const std::size_t n = entries.size(), m = g.keys.size();
  std::map<std::string, std::string> f;
  std::vector<double> length, p_min, direction, metal_side;
  for (const auto &key : g.keys)
  {
    length.push_back(key.length * k);
    for (int c = 0; c < 3; c++)
    {
      p_min.push_back(key.p_min[c] * k);
      direction.push_back(key.direction[c]);
      metal_side.push_back(key.metal_side[c]);
    }
  }
  f["OwnerTable.row.npy"] = Npy(geometry.row, {m});
  f["OwnerTable.tier.npy"] = Npy(geometry.tier, {m});
  f["OwnerTable.raw.npy"] = Npy(geometry.raw, {m});
  f["OwnerTable.length.npy"] = Npy(length, {m});
  f["OwnerTable.p_min.npy"] = Npy(p_min, {m, 3});
  f["OwnerTable.direction.npy"] = Npy(direction, {m, 3});
  f["OwnerTable.metal_side.npy"] = Npy(metal_side, {m, 3});
  std::vector<std::int32_t> chain, piece, owner;
  std::vector<double> t0, t1, a, b;
  for (const auto &s : g.segments)
  {
    chain.push_back(s.chain);
    piece.push_back(s.piece);
    owner.push_back(s.owner);
    t0.push_back(s.t0 * k);
    t1.push_back(s.t1 * k);
    for (int c = 0; c < 3; c++)
    {
      a.push_back(s.a[c] * k);
      b.push_back(s.b[c] * k);
    }
  }
  const std::size_t ns = g.segments.size();
  f["OwnerSegments.chain.npy"] = Npy(chain, {ns});
  f["OwnerSegments.piece.npy"] = Npy(piece, {ns});
  f["OwnerSegments.owner.npy"] = Npy(owner, {ns});
  f["OwnerSegments.t0.npy"] = Npy(t0, {ns});
  f["OwnerSegments.t1.npy"] = Npy(t1, {ns});
  f["OwnerSegments.a.npy"] = Npy(a, {ns, 3});
  f["OwnerSegments.b.npy"] = Npy(b, {ns, 3});
  const CellLedger &l = result.ledger;
  const double k2 = k * k;
  std::vector<std::int32_t> index;
  std::vector<double> area(n * m, 0.0), tie(n * m, 0.0), box(n * m, 0.0), face;
  std::vector<std::int32_t> tie_slot, tie_owner, tie_other;
  std::vector<double> tie_area;
  for (const auto &row : l.Rows())
  {
    if (row[0] != 1)
    {
      continue;
    }
    const auto slot = static_cast<std::int32_t>(row[1]),
               o = static_cast<std::int32_t>(row[2]),
               other = static_cast<std::int32_t>(row[3]);
    const double t = l.TieArea(slot, o, other);
    tie_slot.push_back(slot);
    tie_owner.push_back(o);
    tie_other.push_back(other);
    tie_area.push_back(t * k2);
  }
  for (std::size_t e = 0; e < n; e++)
  {
    index.push_back(entries[e].index);
    for (std::size_t o = 0; o < m; o++)
    {
      const auto oi = static_cast<std::int32_t>(o), ei = static_cast<std::int32_t>(e);
      area[e * m + o] = l.Area(ei, oi) * k2;
      box[e * m + o] = l.Area(static_cast<std::int32_t>(n + e), oi) * k2;
    }
  }
  for (std::size_t i = 0; i < tie_slot.size(); i++)
  {
    const auto s = static_cast<std::size_t>(tie_slot[i]);
    (s < n && tie_owner[i] >= 0)
        ? void(tie[s * m + static_cast<std::size_t>(tie_owner[i])] += tie_area[i])
        : void();
  }
  for (std::size_t s = 0; s < 2 * n; s++)
  {
    const auto sums = SlotOf(l, static_cast<std::int32_t>(s));
    for (const double c : sums.col)
    {
      face.push_back(c * k2);
    }
  }
  f["OwnerCells.entry.npy"] = Npy(index, {n});
  f["OwnerCells.area.npy"] = Npy(area, {n, m});
  f["OwnerCells.tie.npy"] = Npy(tie, {n, m});
  f["OwnerCells.box.npy"] = Npy(box, {n, m});
  f["OwnerCells.face.npy"] = Npy(face, {2 * n, kFaceColumns.size() + 1});
  f["TiePairs.slot.npy"] = Npy(tie_slot, {tie_slot.size()});
  f["TiePairs.owner.npy"] = Npy(tie_owner, {tie_owner.size()});
  f["TiePairs.other.npy"] = Npy(tie_other, {tie_other.size()});
  f["TiePairs.area.npy"] = Npy(tie_area, {tie_area.size()});
  std::vector<std::int32_t> c_entry, c_owner;
  std::vector<std::uint8_t> c_cause;
  std::vector<std::int64_t> c_stations;
  for (const auto &c : result.crossing)
  {
    c_entry.push_back(c.entry);
    c_owner.push_back(c.owner);
    c_cause.push_back(static_cast<std::uint8_t>(c.cause));
    c_stations.insert(c_stations.end(), c.stations.begin(), c.stations.end());
  }
  const std::size_t nc = result.crossing.size();
  f["Crossing.entry.npy"] = Npy(c_entry, {nc});
  f["Crossing.owner.npy"] = Npy(c_owner, {nc});
  f["Crossing.cause.npy"] = Npy(c_cause, {nc});
  f["Crossing.stations.npy"] = Npy(c_stations, {nc, 4});
  const OwnerCellsCounts &cn = result.counts;
  nlohmann::json j;
  j["rule"] = {{"package", "P4"},
               {"design_note", "version 7"},
               {"design_note_sha256_16", "95567ca0e1b0d27a"},
               {"rulings", "P4-R1..R46"}};
  j["constants"] = {{"R", g.R * k},
                    {"delta", g.delta * k},
                    {"tau_int_over_R", kLeafFloorOverR},
                    {"density_degree", D},
                    {"radial_points", RadialPoints(D)},
                    {"arc_points", ArcPoints(D)},
                    {"parabola_points", ParabolaPoints(D)},
                    {"mesh_length_scale", k}};
  j["slots"] =
      "slot e < n: entry e's faces whole; slot n + e: its box's copies inside (its "
      "face: the copies' closed-form area)";
  j["face_columns"] = {"face",
                       "outside",
                       "uncertified",
                       "RAW-STATION-CHECK",
                       "RAW-OPEN-FACE",
                       "CURVED-TARGET-ELEMENT",
                       "RAW-OWNER-LIST-PARTITION",
                       "RAW-CANONICAL-KEY-TIE",
                       "DEGENERATE-TARGET-ELEMENT",
                       "RAW-SIDE",
                       "owners"};
  j["crossing_causes"] = {"NO-STATION-DOMAIN",     "BOX-ENTRY-UNREAD",
                          "RAW-STATION-CHECK",     "RAW-OPEN-FACE",
                          "STATIONS-CLASSED",      "BOX-ENTRY",
                          "RAW-UNDECLARED",        "RAW-OWNER-LIST-PARTITION",
                          "RAW-CANONICAL-KEY-TIE", "RAW-SIDE"};
  j["counts"] = {{"owners", cn.owners},
                 {"segments", cn.segments},
                 {"target_elements", cn.elements},
                 {"CURVED-TARGET-ELEMENT", cn.curved},
                 {"DEGENERATE-TARGET-ELEMENT", cn.degenerate},
                 {"QUAD-BILINEAR", cn.bilinear},
                 {"leaves", cn.leaves},
                 {"cut_leaves", cn.cut_leaves},
                 {"split_roots", cn.split_roots},
                 {"area_check_splits", cn.area_check_splits},
                 {"uncertified_leaves", cn.uncertified_leaves},
                 {"area net refusals", cn.net_splits},
                 {"site premise refusals", cn.premise_splits},
                 {"uncertified_leaves by the area net", cn.uncertified_net},
                 {"uncertified_leaves by the site premise", cn.uncertified_premise},
                 {"samples", cn.samples},
                 {"RAW-STATION-CHECK owners", cn.raw_station_check},
                 {"RAW-SIDE owners", cn.raw_side},
                 {"RAW-OPEN-FACE owners", cn.raw_open_face},
                 {"crossing", cn.crossing},
                 {"CHAIN-END-ULP", geometry.chain_end_ulp},
                 {"CHAIN-END-ULP largest gap nm", geometry.chain_end_gap_nm},
                 {"WHOLE_LOOP rows of several spans", geometry.whole_loop_multi},
                 {"OWNER-LIST-PARTITION chains", geometry.partition_chains},
                 {"OWNER-LIST-PARTITION owners", geometry.partition_owners},
                 {"OWNER-LIST-PARTITION length nm", geometry.partition_length_nm},
                 {"CANONICAL-KEY-TIE owners", geometry.key_tie_owners}};
  j["entries"] = nlohmann::json::array();
  for (std::size_t e = 0; e < n; e++)
  {
    const auto sums = SlotOf(l, static_cast<std::int32_t>(e));
    const auto in_box = SlotOf(l, static_cast<std::int32_t>(n + e));  // P4-R46 (F3)
    j["entries"].push_back(
        {{"index", entries[e].index},
         {"type", entries[e].type},
         {"boxed", entries[e].boxed},
         {"face", sums.col[0] * k2},
         {"closure", sums.closure * k2},
         {"closure_relative", (sums.col[0] > 0.0) ? sums.closure / sums.col[0] : 0.0},
         {"box_face", in_box.col[0] * k2},
         {"box_closure", in_box.closure * k2},
         {"box_closure_relative",
          (in_box.col[0] > 0.0) ? in_box.closure / in_box.col[0] : 0.0}});
  }
  f["owner-cells.json"] = j.dump(2) + "\n";
  return f;
}

std::string OwnerCellsLine(const BroadcastGeometry &geometry,
                           const std::vector<TargetEntry> &entries,
                           const OwnerCellsResult &result)
{
  const OwnerCellsCounts &c = result.counts;
  double worst = 0.0;  // over the whole rows and the box rows (P4-R46 (F3))
  for (std::size_t s = 0; s < 2 * entries.size(); s++)
  {
    const auto sums = SlotOf(result.ledger, static_cast<std::int32_t>(s));
    worst = std::max(worst, (sums.col[0] > 0.0) ? sums.closure / sums.col[0] : 0.0);
  }
  return fmt::format(
             "IDENTIFICATION v2 owner cells (package P4; nothing served): {:d} owners, "
             "{:d} "
             "segments; {:d} target elements over {:d} target entries ({:d} "
             "CURVED-TARGET-ELEMENT, {:d} DEGENERATE-TARGET-ELEMENT, {:d} QUAD-BILINEAR); "
             "{:d} leaves, {:d} cut, {:d} "
             "uncertified (area net {:d} refusals / {:d} uncertified; site premise {:d} / "
             "{:d}); raw owners {:d} RAW-STATION-CHECK, {:d} RAW-SIDE (the split stage's "
             "side words OFF-PLANE and METAL-SIDE-UNDECIDED), {:d} RAW-OPEN-FACE; crossing "
             "owners "
             "{:d} NO-STATION-DOMAIN, {:d} BOX-ENTRY-UNREAD; the ledger's largest closure "
             "{:.3e} "
             "of a face\n",
             c.owners, c.segments, c.elements, entries.size(), c.curved, c.degenerate,
             c.bilinear, c.leaves, c.cut_leaves, c.uncertified_leaves, c.net_splits,
             c.uncertified_net, c.premise_splits, c.uncertified_premise,
             c.raw_station_check, c.raw_side, c.raw_open_face, c.crossing[0], c.crossing[1],
             worst) +
         fmt::format(
             "IDENTIFICATION v2 owner cells: P5's list read (P4-R43): {:d} CHAIN-END-ULP "
             "(largest gap {:.3e} nm; 0: P4 reads the list in its kept arclength "
             "(P5-R40)), "
             "{:d} "
             "WHOLE_LOOP rows of several spans, OWNER-LIST-PARTITION {:d} chains / {:d} "
             "owners "
             "({:.6e} nm), CANONICAL-KEY-TIE {:d} owners (raw and counted)\n",
             geometry.chain_end_ulp, geometry.chain_end_gap_nm, geometry.whole_loop_multi,
             geometry.partition_chains, geometry.partition_owners,
             geometry.partition_length_nm, geometry.key_tie_owners);
}

namespace
{

// THE OWNER CELLS' STAGE LINE: the root's high-water mark before and after the stage and
// its seconds (the values of stage.json's owner_cells keys).
std::string OwnerCellsStageLine(long before, long after,
                                std::chrono::duration<double> seconds)
{
  return fmt::format("IDENTIFICATION v2: owner cells' stage: process high-water mark {:d} "
                     "B before, {:d} B after; {:.2f} s\n",
                     before, after, seconds.count());
}

}  // namespace

std::string OwnerCellsStage(MPI_Comm comm, const IoData &iodata,
                            const std::vector<int> &target_interfaces,
                            const mfem::ParMesh &mesh, bool go,
                            const OwnerCellsRootInput &root_input,
                            std::map<std::string, std::string> &files, std::string &lines)
{
  const bool root = Mpi::Root(comm);
  int run = (root && go) ? 1 : 0;
  Mpi::Broadcast(1, &run, 0, comm);
  if (run == 0)
  {
    return {};  // the root's earlier stop is told by the seam
  }
  const auto started = std::chrono::steady_clock::now();
  const long high_water_before = root ? memory_reporting::GetPeakMemory() : 0;
  const double k = iodata.units.GetMeshLengthRelativeScale();
  const double nm_per_unit =
      iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e9;
  std::string text, local_error;
  BroadcastGeometry geometry;
  try
  {
    geometry = BroadcastOwnerGeometry(comm, root ? &root_input : nullptr, nm_per_unit);
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  if (AnyRankFailed(comm, local_error, text))
  {
    return text;
  }
  if (!geometry.stop.ok)
  {
    return root ? "IDENTIFICATION v2 STOP " + geometry.stop.stop + ": " +
                      geometry.stop.message
                : std::string();
  }
  std::vector<TargetEntry> entries;
  std::vector<TargetElement> elements;
  try
  {
    entries = OwnerCellsTargetsOf(iodata, target_interfaces);
    elements = LocalTargetElements(mesh, entries, geometry.g.delta);
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  if (AnyRankFailed(comm, local_error, text))
  {
    return text;
  }
  const int D = DensityDegree(iodata);
  const StoredOwnerInputs stored;  // TODAY EMPTY (P4-R41 (1)): nothing of it is guessed
  OwnerCellsResult result;
  try
  {
    // A throw on the root after the stage's last collective is the root's text alone.
    result = RunOwnerCells(comm, entries, elements, geometry, MfemPieceRules(D), stored,
                           nullptr, root ? &root_input : nullptr);
  }
  catch (const std::exception &err)
  {
    return "IDENTIFICATION v2 STOP in the owner cells (package P4): " +
           std::string(err.what());
  }
  if (!result.stop.ok || !root)
  {
    return root ? result.stop.message : std::string();
  }
  return StageStopText("the owner cells (package P4)",
                       [&]()
                       {
                         auto dump = OwnerCellsDumpFiles(geometry, entries, result, k, D);
                         for (const auto &[name, bytes] : dump)
                         {
                           if (files.count(name))
                           {
                             throw std::logic_error("the owner cells' file " + name +
                                                    " is already in the pass");
                           }
                         }
                         auto run_json = nlohmann::json::parse(files.at("stage.json"));
                         const std::chrono::duration<double> spent =
                             std::chrono::steady_clock::now() - started;
                         const long after = memory_reporting::GetPeakMemory();
                         run_json["owner_cells"] = {
                             {"seconds", spent.count()},
                             {"high_water_before", high_water_before},
                             {"high_water_after", after}};
                         lines = OwnerCellsLine(geometry, entries, result);
                         lines += OwnerCellsStageLine(high_water_before, after, spent);
                         files.merge(dump);
                         files["stage.json"] = run_json.dump(2) + "\n";
                       });
}

}  // namespace palace::identv2::owners
