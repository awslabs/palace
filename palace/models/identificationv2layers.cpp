// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE MAP'S LAYERS (package P3 of identification v2; rulings P3-R1, P3-R13; design
// note 10.1, 10.4): the map is read per layer; the plane, layer and meets rules are P2's
// (kernels: PlanarChain, PlaneLayers, LayersMet; P2-R27 (1)). An array unit: the standard
// library only.

#include "models/identificationv2provider.hpp"

#include <algorithm>
#include <cstdio>
#include <stdexcept>
#include "models/identificationv2kernels.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statementconstants.hpp"

namespace palace::identv2
{

namespace
{

// classify's offsets after every map, over the layer's corner rows (the uncertain rows not
// read), then every chain's uncertain corners [PRh:955-958].
void OffsetsAndUncertain(std::span<const MapChain> chains,
                         const std::vector<CornerRows> &ctx, const ArmTable &table,
                         CtxPrune prune, LayerMaps &out, std::vector<CornerRows> &unc,
                         const RootSpread *spread)
{
  const LayerCorners rows = LayerCornersOf(ctx, {});
  for (std::size_t i = 0; i < chains.size(); i++)
  {
    const ChainContext cx{&rows, i, prune, &table};
    out.maps[i].offsets = OffsetIntervals(*chains[i].guard, *chains[i].reading, cx);
  }
  // the kernel reads with a guard without a sink and with ProviderStageCalls: the spread
  // only where every chain's guard and calls are those (else the one-by-one loop below)
  const bool alike =
      std::all_of(chains.begin(), chains.end(), [](const MapChain &c)
                  { return c.guard->Sink() == nullptr && IsProviderStageCalls(*c.calls); });
  if (spread && alike)  // over the ranks: the same rows (UncertainCornersSpread)
  {
    try
    {
      unc = UncertainCornersSpread(*spread, chains, out.maps, ctx);
      return;
    }
    catch (const SpreadFailure &)  // the one-by-one loop below raises a stop where it does
    {
      unc.clear();
    }
  }
  for (std::size_t i = 0; i < chains.size(); i++)
  {
    const MapChain &c = chains[i];
    unc.push_back(UncertainCorners(*c.guard, *c.reading, out.maps[i], ctx[i], *c.calls));
  }
}

// The layers a non-planar chain i meets, in increasing z: P2's one meets rule (LayersMet,
// sites p2:meets-lo / p2:meets-hi; rulings P2-R27 (1), P3-R13) over the layers' extents.
std::vector<int> MetLayers(const Guard &guard, const ProviderLayers &L, std::size_t i)
{
  std::vector<double> lo, hi;
  for (const auto &e : L.extent)
  {
    lo.push_back(e[0]), hi.push_back(e[1]);
  }
  return LayersMet(guard, lo, hi, L.zlo[i], L.zhi[i], kLayerLinkUm);
}

// The rows of a met layer placed in the frame of the non-planar chain index: each row's
// point (x, y, z) by place, its chain renumbered after the rows already held (base).
void PlacedAppend(CornerRows &dst, const CornerRows &src, std::size_t base, double z,
                  std::size_t index, const FramePlace &place)
{
  CornerRows r = src;
  for (std::size_t i = 0; i < r.Size(); i++)
  {
    const auto uv = place(index, src.x[i], src.y[i], z);
    r.x[i] = uv[0], r.y[i] = uv[1], r.chain[i] = base + src.chain[i];
  }
  const std::vector<std::size_t> chain = r.chain;
  dst.Append(r, 0);
  std::copy(chain.begin(), chain.end(), dst.chain.end() - chain.size());
}

// Every non-planar chain's map over the layers it reads (the layers' maps made first), in
// chain order; non_planar reserved whole, so that the pointers into it stay valid.
void NonPlanarMaps(std::span<const MapChain> chains, const ProviderLayers &L,
                   const FramePlace &place, const ArmTable &table, CtxPrune prune,
                   ProviderMaps &out)
{
  out.non_planar.reserve(std::count(L.planar.begin(), L.planar.end(), 0));
  for (std::size_t i = 0; i < chains.size(); i++)
  {
    if (L.planar[i])
    {
      continue;
    }
    std::vector<const LayerMaps *> met;
    std::vector<double> z;
    for (int k : L.reads[i])
    {
      met.push_back(&out.layers[k]), z.push_back(L.extent[k][0]);
    }
    const auto &np = out.non_planar.emplace_back(
        MapNonPlanar(chains[i], i, met, z, place, table, prune));
    out.map[i] = &np.map, out.context[i] = {&np.corners, np.own, prune, &table};
  }
}

// The planar chains' layers (P2's PlaneLayers over their planes, in chain order), each
// layer's extent and chains, then what each chain reads (Python's order: every layer, then
// the meets of every non-planar chain).
void LayerChains(const Guard &guard, const std::vector<double> &planes, ProviderLayers &L)
{
  const std::vector<int> lay = PlaneLayers(guard, planes, kLayerLinkUm);
  L.layer.assign(L.planar.size(), -1);
  for (std::size_t i = 0, j = 0; i < L.planar.size(); i++)
  {
    if (L.planar[i])
    {
      const int k = L.layer[i] = lay[j++];
      L.extent.resize(std::max<std::size_t>(L.extent.size(), k + 1), {planes[j - 1], 0.0});
      L.chains.resize(L.extent.size());
      L.extent[k] = L.chains[k].empty()
                        ? std::array{L.zlo[i], L.zlo[i]}
                        : std::array{NumpyMinimum(L.extent[k][0], L.zlo[i]),
                                     NumpyMaximum(L.extent[k][1], L.zlo[i])};
      L.chains[k].push_back(i);
    }
  }
  for (std::size_t i = 0; i < L.planar.size(); i++)
  {
    L.reads.push_back(L.planar[i] ? std::vector<int>{L.layer[i]} : MetLayers(guard, L, i));
  }
}

}  // namespace

ProviderLayers LayersOf(const Guard &guard, std::span<const std::vector<double>> xyz)
{
  ProviderLayers L;
  std::vector<double> planes;
  for (std::size_t i = 0; i < xyz.size(); i++)
  {
    if (xyz[i].size() < 3)
    {
      throw std::invalid_argument("identification v2: layers: chain " + std::to_string(i) +
                                  " has no node");
    }
    double lo = xyz[i][2], hi = lo;
    for (std::size_t k = 5; k < xyz[i].size(); k += 3)
    {
      lo = NumpyMinimum(lo, xyz[i][k]), hi = NumpyMaximum(hi, xyz[i][k]);
    }
    L.planar.push_back(PlanarChain(guard, xyz[i]));
    L.zlo.push_back(lo), L.zhi.push_back(hi);
    planes.insert(planes.end(), L.planar.back() ? 1 : 0, lo);
  }
  LayerChains(guard, planes, L);
  return L;
}

std::string LayerLine(const ProviderLayers &L)
{
  auto g = [](double v)
  {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%g", v);
    return std::string(buf);
  };
  const std::size_t n = L.extent.size(),
                    a = std::count(L.planar.begin(), L.planar.end(), 1);
  return "identification v2: layers: " + std::to_string(n) +
         (n ? " (z " + g(L.extent.front()[0]) + " .. " + g(L.extent.back()[0]) + ")" : "") +
         ", planar chains " + std::to_string(a) + ", non-planar chains " +
         std::to_string(L.planar.size() - a) +
         " (they read the layers they meet and link none)";
}

LayerMaps MapLayer(std::span<const MapChain> chains, const ArmTable &table, CtxPrune prune,
                   const RootSpread *spread)
{
  std::vector<CornerRows> ctx, unc;
  LayerMaps out;
  for (const MapChain &c : chains)
  {
    ctx.push_back(CtxCorners(*c.guard, *c.reading, {}, *c.calls));
  }
  for (const MapChain &c : chains)
  {
    out.maps.push_back(BuildProviderMap(*c.guard, *c.reading, table, *c.calls));
  }
  OffsetsAndUncertain(chains, ctx, table, prune, out, unc, spread);
  out.corners = LayerCornersOf(ctx, unc);
  return out;
}

NonPlanarMap MapNonPlanar(const MapChain &c, std::size_t index,
                          std::span<const LayerMaps *const> met,
                          std::span<const double> met_z, const FramePlace &place,
                          const ArmTable &table, CtxPrune prune)
{
  CornerRows ctx, unc;
  NonPlanarMap out;
  for (std::size_t k = 0; k < met.size(); k++)
  {
    PlacedAppend(ctx, met[k]->corners.ctx, out.own, met_z[k], index, place);
    PlacedAppend(unc, met[k]->corners.unc, out.own, met_z[k], index, place);
    out.own += met[k]->maps.size();
  }
  const CornerRows own = CtxCorners(*c.guard, *c.reading, {}, *c.calls);
  out.map = BuildProviderMap(*c.guard, *c.reading, table, *c.calls);
  ctx.Append(own, out.own);
  ctx.has_F = true;
  {
    const LayerCorners rows{ctx, {}};
    const ChainContext cx{&rows, out.own, prune, &table};
    out.map.offsets = OffsetIntervals(*c.guard, *c.reading, cx);
  }
  unc.Append(UncertainCorners(*c.guard, *c.reading, out.map, own, *c.calls), out.own);
  unc.has_F = false;
  out.corners = LayerCorners{std::move(ctx), std::move(unc)};
  return out;
}

ProviderMaps MapByLayer(std::span<const MapChain> chains, const ProviderLayers &L,
                        const FramePlace &place, const ArmTable &table, CtxPrune prune,
                        const RootSpread *spread)
{
  ProviderMaps out;
  out.map.assign(chains.size(), nullptr), out.context.resize(chains.size());
  for (std::size_t k = 0; k < L.chains.size(); k++)
  {
    std::vector<MapChain> lc;
    for (std::size_t i : L.chains[k])
    {
      lc.push_back(chains[i]);
    }
    out.layers.push_back(MapLayer(lc, table, prune, spread));
  }
  for (std::size_t k = 0; k < L.chains.size(); k++)
  {
    for (std::size_t j = 0; j < L.chains[k].size(); j++)
    {
      out.map[L.chains[k][j]] = &out.layers[k].maps[j];
      out.context[L.chains[k][j]] = {&out.layers[k].corners, j, prune, &table};
    }
  }
  NonPlanarMaps(chains, L, place, table, prune, out);
  return out;
}

FramePlace FramePlaceOf(std::span<const StatementChainResult> chains)
{
  return [chains](std::size_t chain, double x, double y, double z)
  {
    // P2's own projection of a node (FrameAlong; MINORS-OWED 30): one arithmetic form
    const ChainFrame &f = chains[chain].frame;
    const std::array<double, 3> p{x, y, z};
    return std::array{FrameAlong(p, f.e1), FrameAlong(p, f.e2)};
  };
}

}  // namespace palace::identv2
