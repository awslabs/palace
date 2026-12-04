// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_IDENTIFICATION_V2_KEYS_IO_HPP
#define PALACE_TEST_IDENTIFICATION_V2_KEYS_IO_HPP

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include "models/identificationv2problems.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2::keysio
{

//
// THE SHARED PAIR SET'S ARRAYS (design note 4b, 5.4; written by
// examples/surface_response_library/keys/pairset.py, pairs.py's pack3d / pack2d) read into
// the array core's problems, bit for bit. Header only: the unit case and the lane's driver
// of the full chip population read the same arrays the same way.
//
using Arrays = std::map<std::string, npy::NpyArray>;

// The values of one C-order array of the dtype given ('<f8', '<i8', '<i4', '|u1', '|i1'),
// copied bit for bit; a missing array or another dtype throws.
template <typename T>
std::vector<T> Values(const Arrays &z, const std::string &name, const std::string &descr)
{
  const auto it = z.find(name);
  if (it == z.end() || it->second.descr != descr || it->second.fortran_order ||
      it->second.data.size() % sizeof(T) != 0)
  {
    throw std::runtime_error("pair set: array '" + name + "' missing or not " + descr);
  }
  std::vector<T> v(it->second.data.size() / sizeof(T));
  if (!v.empty())
  {
    std::memcpy(v.data(), it->second.data.data(), it->second.data.size());
  }
  return v;
}

// pack3d's readings: per reading its frame, its pieces (rows x_a, y_a, x_b, y_b of r_ab),
// its stretch's polylines (CSR over s_node_off) and its probes.
inline std::vector<Reading3D> Readings3D(const Arrays &z)
{
  const auto O = Values<double>(z, "r_O", "<f8"), M = Values<double>(z, "r_M", "<f8"),
             ab = Values<double>(z, "r_ab", "<f8"),
             nodes = Values<double>(z, "s_nodes", "<f8"),
             dn = Values<double>(z, "r_dn", "<f8");
  const auto po = Values<std::int64_t>(z, "r_piece_off", "<i8"),
             pl = Values<std::int64_t>(z, "r_poly_off", "<i8"),
             sn = Values<std::int64_t>(z, "s_node_off", "<i8");
  const auto occ = Values<std::int8_t>(z, "r_occ", "|i1");
  const auto oc = Values<std::int32_t>(z, "r_oc", "<i4");
  std::vector<Reading3D> out(po.size() - 1);
  for (std::size_t i = 0; i < out.size(); i++)
  {
    auto &r = out[i];
    r.O = {O[2 * i], O[2 * i + 1]};
    r.M = {M[4 * i], M[4 * i + 1], M[4 * i + 2], M[4 * i + 3]};
    for (auto k = po[i]; k < po[i + 1]; k++)
    {
      r.a.insert(r.a.end(), {ab[4 * k], ab[4 * k + 1]});
      r.b.insert(r.b.end(), {ab[4 * k + 2], ab[4 * k + 3]});
    }
    r.s_off = {0};
    for (auto j = pl[i]; j < pl[i + 1]; j++)
    {
      r.s.insert(r.s.end(), nodes.begin() + 2 * sn[j], nodes.begin() + 2 * sn[j + 1]);
      r.s_off.push_back(r.s_off.back() + (sn[j + 1] - sn[j]));
    }
    for (int k = 0; k < 2 * kProbeCount; k++)
    {
      r.occ[k] = occ[2 * kProbeCount * i + k];
      r.dn[k] = dn[2 * kProbeCount * i + k];
      r.oc[k] = oc[2 * kProbeCount * i + k];
    }
  }
  return out;
}

// pack3d's problems (the K record is not part of the pair set: its default).
inline std::vector<Problem3D> Problems3D(const Arrays &z)
{
  const auto kind = Values<std::uint8_t>(z, "p_kind", "|u1"),
             lab = Values<std::uint8_t>(z, "k_lab", "|u1");
  const auto prof = Values<double>(z, "p_profile", "<f8"),
             dz = Values<double>(z, "p_dz", "<f8"), cut = Values<double>(z, "p_cut", "<f8"),
             md = Values<double>(z, "k_maxdepth", "<f8");
  const auto po = Values<std::int64_t>(z, "p_piece_off", "<i8"),
             oo = Values<std::int64_t>(z, "p_own_off", "<i8"),
             go = Values<std::int64_t>(z, "p_ground_off", "<i8"),
             ro = Values<std::int64_t>(z, "p_read_off", "<i8");
  const auto own = Values<std::int32_t>(z, "p_own", "<i4"),
             gr = Values<std::int32_t>(z, "p_ground", "<i4"),
             cond = Values<std::int32_t>(z, "k_cond", "<i4");
  const auto reads = Readings3D(z);
  std::vector<Problem3D> out(kind.size());
  for (std::size_t p = 0; p < out.size(); p++)
  {
    auto &P = out[p];
    P.kind = kind[p];
    std::copy(prof.begin() + 5 * p, prof.begin() + 5 * p + 5, P.profile.begin());
    P.dz = dz[p], P.cut_R = cut[p];
    P.lab.assign(lab.begin() + po[p], lab.begin() + po[p + 1]);
    P.cond.assign(cond.begin() + po[p], cond.begin() + po[p + 1]);
    P.maxdepth.assign(md.begin() + po[p], md.begin() + po[p + 1]);
    P.own.assign(own.begin() + oo[p], own.begin() + oo[p + 1]);
    P.ground.assign(gr.begin() + go[p], gr.begin() + go[p + 1]);
    P.readings.assign(reads.begin() + ro[p], reads.begin() + ro[p + 1]);
  }
  return out;
}

// pack2d's problems (walls as rows sheet, x_w, side, depth; images as rows x, h, parity).
inline std::vector<SectionProblem> Problems2D(const Arrays &z)
{
  const auto disc = Values<std::uint8_t>(z, "q_disc", "|u1"),
             fac = Values<std::uint8_t>(z, "q_facing", "|u1"),
             kind = Values<std::uint8_t>(z, "iv_kind", "|u1");
  const auto R = Values<double>(z, "q_R", "<f8"), a = Values<double>(z, "q_a", "<f8"),
             g = Values<double>(z, "q_g", "<f8"), kap = Values<double>(z, "q_kappa", "<f8"),
             x0 = Values<double>(z, "iv_x0", "<f8"), x1 = Values<double>(z, "iv_x1", "<f8"),
             wall = Values<double>(z, "wall", "<f8"),
             img = Values<double>(z, "image", "<f8");
  const auto dof = Values<std::int64_t>(z, "q_disc_off", "<i8"),
             io = Values<std::int64_t>(z, "q_iv_off", "<i8"),
             wo = Values<std::int64_t>(z, "q_wall_off", "<i8"),
             mo = Values<std::int64_t>(z, "q_image_off", "<i8");
  const auto og = Values<std::int32_t>(z, "q_own_group", "<i4"),
             grp = Values<std::int32_t>(z, "iv_group", "<i4");
  std::vector<SectionProblem> out(R.size());
  for (std::size_t p = 0; p < out.size(); p++)
  {
    auto &S = out[p];
    S.disc.assign(disc.begin() + dof[p], disc.begin() + dof[p + 1]);
    S.R = R[p], S.a = a[p], S.facing = fac[p] != 0, S.g = g[p], S.own_group = og[p],
    S.kappa = kap[p];
    for (int j = 0; j < 2; j++)
    {
      const auto i0 = io[2 * p + j], i1 = io[2 * p + j + 1];
      S.x0[j].assign(x0.begin() + i0, x0.begin() + i1),
          S.x1[j].assign(x1.begin() + i0, x1.begin() + i1);
      S.kind[j].assign(kind.begin() + i0, kind.begin() + i1),
          S.group[j].assign(grp.begin() + i0, grp.begin() + i1);
    }
    for (auto w = wo[p]; w < wo[p + 1]; w++)
    {
      S.wall_sheet.push_back(static_cast<std::uint8_t>(wall[4 * w]));
      S.wall_x.push_back(wall[4 * w + 1]);
      S.wall_side.push_back(static_cast<std::int8_t>(wall[4 * w + 2]));
      S.wall_depth.push_back(wall[4 * w + 3]);
    }
    for (auto m = mo[p]; m < mo[p + 1]; m++)
    {
      S.image_x.push_back(img[3 * m]), S.image_h.push_back(img[3 * m + 1]);
      S.image_parity.push_back(static_cast<std::int8_t>(img[3 * m + 2]));
    }
  }
  return out;
}

// The pairs: problems a and b, the source, pairs.py's first failing clause per (role, t)
// (index 10 p + 5 role + k; 0 = within; role 0 merged, 1 the reference's GROUND), the
// reference's decision per t (1, 0; -1 = none) and the name.
struct PairRows
{
  std::vector<std::int32_t> a, b;
  std::vector<std::uint8_t> source, cause;
  std::vector<std::int8_t> ref;
  std::vector<double> tolerances_R;
  std::vector<std::string> name;
};
inline PairRows Pairs(const Arrays &z)
{
  PairRows P{Values<std::int32_t>(z, "pair_a", "<i4"),
             Values<std::int32_t>(z, "pair_b", "<i4"),
             Values<std::uint8_t>(z, "pair_source", "|u1"),
             Values<std::uint8_t>(z, "pair_cause", "|u1"),
             Values<std::int8_t>(z, "pair_ref", "|i1"),
             Values<double>(z, "tolerances_R", "<f8"),
             {}};
  const auto off = Values<std::int64_t>(z, "name_off", "<i8");
  const auto bytes = Values<std::uint8_t>(z, "name", "|u1");
  for (std::size_t i = 0; i + 1 < off.size(); i++)
  {
    P.name.emplace_back(bytes.begin() + off[i], bytes.begin() + off[i + 1]);
  }
  return P;
}

}  // namespace palace::identv2::keysio

#endif  // PALACE_TEST_IDENTIFICATION_V2_KEYS_IO_HPP
