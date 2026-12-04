// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE BRIDGE'S P4 MODE (identification v2, package P4; design note version 7, 8.6, 10.1
// (a)):
//   palace-idv2-bridge ownercells <in .npz or directory of .npy> <out dir>
// puts planted arrays through P4's array core as the mesh unit will (the load check, the
// canonical order, the owner segments and grid, the certified subdivision of each target
// triangle, the piece rules from MFEM's IntRules) and writes its samples and counts, so
// that NumPy reads the core on the same arrays as the reference. IN: chain_x ('<f8' rows x,
// y, z: every chain's kept nodes, chain after chain), chain_off
// ('<i4', CSR over chain_x), chain_xi ('<f8', the stored xi per node), chain_length
// ('<f8'), chain_closed ('|u1'), chain_n_metal ('<f8' rows: per kept piece), owner_tier and
// owner_flags ('|u1', LIST OwnerList's tier and flags: WHOLE_LOOP = bit 2), owner_span_off
// ('<i4', CSR), span_chain ('<i4'), span_xi0 and span_xi1 ('<f8'), scalars R, X,
// nm_per_unit
// ('<f8') and degree ('<i4', D), triangles ('<f8', 3 vertices x 3 a triangle), optional
// density ('<f8', the Bernstein coefficients of degree D per triangle).
// OUT ('<f8' each): owner_index (each row's canonical index); per sample s_element, s_x
// (rows x, y, z), s_weight (signed), s_owner (an index, -1 OUTSIDE, -2 UNCERTIFIED), s_tie;
// per triangle e_leaves, e_cut, e_split_roots, e_U (the uncertified area), e_b_int (with a
// density). A named stop (the load check, a curved element) is written to stderr: rc 3.

#include <array>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "identificationv2statementio.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellssubdivision.hpp"

namespace palace::identv2::owners
{

namespace
{

std::vector<std::array<double, 2>> GaussOnUnit(int n)
{
  std::vector<std::array<double, 2>> out;
  const auto &g = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2 * n - 1);
  for (int i = 0; i < g.GetNPoints(); i++)
  {
    out.push_back({g.IntPoint(i).x, g.IntPoint(i).weight});
  }
  return out;
}

// The piece rules of degree D from MFEM's IntRules (NOTES W10).
PieceRules RulesOfDegree(int D)
{
  PieceRules r;
  const auto &t = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, D);
  for (int i = 0; i < t.GetNPoints(); i++)
  {
    r.triangle.push_back({t.IntPoint(i).x, t.IntPoint(i).y, t.IntPoint(i).weight});
  }
  r.radial = GaussOnUnit(RadialPoints(D));
  r.arc = GaussOnUnit(ArcPoints(D));
  r.parabola = GaussOnUnit(ParabolaPoints(D));
  return r;
}

const npy::NpyArray &Need(const io::Columns &c, const std::string &name)
{
  const auto it = c.find(name);
  if (it == c.end())
  {
    throw std::runtime_error("ownercells: no column '" + name + "'");
  }
  return it->second;
}

std::vector<KeptChain> ChainsOf(const io::Columns &in)
{
  const auto x = npy::Float64Values(Need(in, "chain_x")),
             xi = npy::Float64Values(Need(in, "chain_xi")),
             length = npy::Float64Values(Need(in, "chain_length")),
             nm = npy::Float64Values(Need(in, "chain_n_metal"));
  const auto off = npy::Int32Values(Need(in, "chain_off"));
  const auto closed = npy::UInt8Values(Need(in, "chain_closed"));
  std::vector<KeptChain> chains;
  std::size_t piece = 0;
  for (std::size_t c = 0; c + 1 < off.size(); c++)
  {
    KeptChain k;
    k.closed = closed.at(c) != 0;
    k.length = length.at(c);
    for (auto i = static_cast<std::size_t>(off[c]);
         i < static_cast<std::size_t>(off[c + 1]); i++)
    {
      k.x.push_back({x.at(3 * i), x.at(3 * i + 1), x.at(3 * i + 2)});
      k.xi.push_back(xi.at(i));
    }
    for (std::size_t p = 0; p < PieceCount(k); p++, piece++)
    {
      k.n_metal.push_back({nm.at(3 * piece), nm.at(3 * piece + 1), nm.at(3 * piece + 2)});
    }
    chains.push_back(std::move(k));
  }
  return chains;
}

double Scalar(const io::Columns &in, const std::string &name)
{
  return npy::Float64Values(Need(in, name)).at(0);
}

int Stop(const NamedStop &stop)
{
  std::cerr << "ownercells: " << stop.stop << ": " << stop.message << "\n";
  return 3;
}

}  // namespace

int OwnerCellsMode(const std::filesystem::path &in_path, const std::filesystem::path &out)
{
  const auto in = io::ReadColumns(in_path);
  const auto chains = ChainsOf(in);
  const auto tier = npy::UInt8Values(Need(in, "owner_tier")),
             flags = npy::UInt8Values(Need(in, "owner_flags"));
  const auto span_off32 = npy::Int32Values(Need(in, "owner_span_off")),
             span_chain = npy::Int32Values(Need(in, "span_chain"));
  const auto t0 = npy::Float64Values(Need(in, "span_xi0")),
             t1 = npy::Float64Values(Need(in, "span_xi1"));
  std::vector<std::int64_t> id(tier.size()), span_off(span_off32.begin(), span_off32.end()),
      prov_off(tier.size() + 1, 0);
  for (std::size_t i = 0; i < id.size(); i++)
  {
    id[i] = static_cast<std::int64_t>(i);
  }
  const std::vector<std::int32_t> prov;
  const auto owners =
      ReadOwnerList({tier, flags, id, span_off, prov_off, span_chain, prov, t0, t1});
  const double R = Scalar(in, "R"), X = Scalar(in, "X");
  const int D = npy::Int32Values(Need(in, "degree")).at(0);
  if (const auto stop = CheckOwnerListPartition(owners, chains, Scalar(in, "nm_per_unit"));
      !stop.ok)
  {
    return Stop(stop);
  }
  std::vector<OwnerKey> keys;
  for (const auto &o : owners)
  {
    keys.push_back(CanonicalKey(o, chains));
  }
  const auto order = OrderOwners(keys);
  if (!order.stop.ok)
  {
    return Stop(order.stop);
  }
  OwnerGeometry g{
      chains, BuildOwnerSegments(owners, chains, order), {}, R, FilterTolerance(X, R)};
  g.keys.resize(keys.size());
  for (std::size_t r = 0; r < keys.size(); r++)
  {
    g.keys[static_cast<std::size_t>(order.index[r])] = keys[r];
  }
  const SegmentGrid grid(g.segments, R);
  const PieceRules rules = RulesOfDegree(D);
  const auto tri = npy::Float64Values(Need(in, "triangles"));
  const auto rho_it = in.find("density");
  const auto rho =
      (rho_it == in.end()) ? std::vector<double>{} : npy::Float64Values(rho_it->second);
  const std::size_t nb = static_cast<std::size_t>((D + 1) * (D + 2) / 2),
                    ne = tri.size() / 9;
  std::vector<double> s_element, s_x, s_weight, s_owner, s_tie, e_leaves, e_cut, e_split,
      e_U, e_bint, owner_index(order.index.begin(), order.index.end());
  std::vector<OwnedSample> samples;
  for (std::size_t e = 0; e < ne; e++)
  {
    const std::array<Point3, 3> T{Point3{tri[9 * e], tri[9 * e + 1], tri[9 * e + 2]},
                                  Point3{tri[9 * e + 3], tri[9 * e + 4], tri[9 * e + 5]},
                                  Point3{tri[9 * e + 6], tri[9 * e + 7], tri[9 * e + 8]}};
    const auto cells = SubdivideElement(T, 1, g, grid);
    if (!cells.stop.ok)
    {
      return Stop(cells.stop);
    }
    samples.clear();
    AppendElementSamples(cells, rules, samples);
    for (const auto &q : samples)
    {
      const auto x = FromFace(cells.frames[static_cast<std::size_t>(q.triangle)], q.x);
      s_element.push_back(static_cast<double>(e));
      s_x.insert(s_x.end(), x.begin(), x.end());
      s_weight.push_back(q.weight);
      s_owner.push_back(q.owner);
      s_tie.push_back(q.tie ? 1.0 : 0.0);
    }
    double U = 0.0;
    for (const auto &u : cells.uncertified)
    {
      U += u.area;
    }
    e_leaves.push_back(static_cast<double>(cells.leaves));
    e_cut.push_back(static_cast<double>(cells.cut_leaves));
    e_split.push_back(static_cast<double>(cells.split_roots));
    e_U.push_back(U);
    const BernsteinDensity d{
        D, rho.empty()
               ? std::vector<double>(nb, 0.0)
               : std::vector<double>(rho.begin() + e * nb, rho.begin() + (e + 1) * nb)};
    e_bint.push_back(IntegrationBound(cells, std::span<const BernsteinDensity>(&d, 1)));
  }
  const std::size_t ns = s_weight.size();
  io::WriteColumns(out,
                   {{"owner_index", npy::Float64Array({owner_index.size()}, owner_index)},
                    {"s_element", npy::Float64Array({ns}, s_element)},
                    {"s_x", npy::Float64Array({ns, 3}, s_x)},
                    {"s_weight", npy::Float64Array({ns}, s_weight)},
                    {"s_owner", npy::Float64Array({ns}, s_owner)},
                    {"s_tie", npy::Float64Array({ns}, s_tie)},
                    {"e_leaves", npy::Float64Array({ne}, e_leaves)},
                    {"e_cut", npy::Float64Array({ne}, e_cut)},
                    {"e_split_roots", npy::Float64Array({ne}, e_split)},
                    {"e_U", npy::Float64Array({ne}, e_U)},
                    {"e_b_int", npy::Float64Array({ne}, e_bint)}});
  std::cout << "bridge ownercells: " << owners.size() << " owners, " << ne << " triangles, "
            << ns << " samples -> " << out.string() << "\n";
  return 0;
}

}  // namespace palace::identv2::owners
