// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The planted layouts of package P4's unit files (identification v2, design note version 7,
// 10.2): kept chains, owners and their geometry, and the piece rules from MFEM's IntRules
// (NOTES W10), for test-identificationv2ownercellssubdivision.cpp (commit 2a's unit file
// keeps its own committed copies: P4-R35 (2), NOTES W24).

#ifndef PALACE_TEST_UNIT_IDENTIFICATION_V2_OWNER_CELLS_TESTING_HPP
#define PALACE_TEST_UNIT_IDENTIFICATION_V2_OWNER_CELLS_TESTING_HPP

#include <array>
#include <cmath>
#include <cstdint>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"

namespace palace::identv2::owners::testing
{

// A kept chain through 3D points, its xi summed piece by piece (the producer's numbers),
// metal on the left of each piece in its plane z = const.
inline KeptChain Chain(const std::vector<Point3> &p, bool closed)
{
  KeptChain c;
  c.closed = closed;
  c.x = p;
  c.xi.push_back(0.0);
  const std::size_t n = p.size(), m = closed ? n : n - 1;
  for (std::size_t k = 0; k < m; k++)
  {
    const auto &a = p[k], &b = p[(k + 1) % n];
    const double dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
    const double L = std::sqrt(dx * dx + dy * dy + dz * dz), h = std::hypot(dx, dy);
    (k + 1 < n) ? c.xi.push_back(c.xi.back() + L) : void(c.length = c.xi.back() + L);
    c.n_metal.push_back({-dy / h, dx / h, 0.0});
  }
  c.length = closed ? c.length : c.xi.back();
  return c;
}

// The owners' geometry of planted chains and owners (owner k = the k-th record's canonical
// index is read through Index): R and delta = tau_id at X (C3).
struct Layout
{
  OwnerGeometry g;
  CanonicalOrder order;
  std::int32_t Index(std::size_t row) const { return order.index[row]; }
};

inline Layout Build(const std::vector<KeptChain> &chains,
                    const std::vector<OwnerRecord> &owners, double R, double X)
{
  Layout b;
  std::vector<OwnerKey> keys;
  for (const auto &o : owners)
  {
    keys.push_back(CanonicalKey(o, chains));
  }
  b.order = OrderOwners(keys);
  b.g.chains = chains;
  b.g.segments = BuildOwnerSegments(owners, chains, b.order);
  b.g.keys.resize(keys.size());
  for (std::size_t r = 0; r < keys.size(); r++)
  {
    b.g.keys[b.order.index[r]] = keys[r];
  }
  b.g.R = R;
  b.g.delta = FilterTolerance(X, R);
  return b;
}

inline OwnerRecord Owner(std::int64_t id, std::vector<Span> spans)
{
  return {Tier::kCornerMember, std::move(spans), false, id, {}};
}

inline std::vector<std::int32_t> AllSegments(const OwnerGeometry &g)
{
  std::vector<std::int32_t> s(g.segments.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    s[i] = static_cast<std::int32_t>(i);
  }
  return s;
}

// A Gauss-Legendre rule of n points on [0, 1], weights summing to 1 (MFEM's).
inline std::vector<std::array<double, 2>> Gauss(int n)
{
  std::vector<std::array<double, 2>> out;
  const mfem::IntegrationRule &g = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2 * n - 1);
  for (int i = 0; i < g.GetNPoints(); i++)
  {
    out.push_back({g.IntPoint(i).x, g.IntPoint(i).weight});
  }
  return out;
}

// The piece rules of degree D as the mesh unit fills them (NOTES W10): MFEM's triangle rule
// of order D and its Gauss-Legendre rules of RadialPoints(D) and ArcPoints(D) points.
inline PieceRules MfemRules(int D)
{
  PieceRules r;
  const mfem::IntegrationRule &t = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, D);
  for (int i = 0; i < t.GetNPoints(); i++)
  {
    r.triangle.push_back({t.IntPoint(i).x, t.IntPoint(i).y, t.IntPoint(i).weight});
  }
  r.radial = Gauss(RadialPoints(D));
  r.arc = Gauss(ArcPoints(D));
  r.parabola = Gauss(ParabolaPoints(D));
  return r;
}

}  // namespace palace::identv2::owners::testing

#endif  // PALACE_TEST_UNIT_IDENTIFICATION_V2_OWNER_CELLS_TESTING_HPP
