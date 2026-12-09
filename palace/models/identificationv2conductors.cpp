// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2conductors.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <fmt/format.h>
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/units.hpp"

namespace palace::identv2
{

namespace
{

// One row of THE ONE TABLE: a condition's attributes, their class, law and word. A refused
// law is never overwritten (W-c1-3); a metal word replaces NONE only.
void Mark(std::map<int, BoundaryMaterial> &out, const std::vector<int> &attributes,
          std::uint8_t material, std::uint8_t law, const char *word)
{
  for (const int a : attributes)
  {
    auto &m = out[a];
    if (m.material != kMaterialRefused &&
        (material == kMaterialRefused || m.material == kMaterialNone))
    {
      m.material = material;
      m.law = law;
      m.word = word;
    }
  }
}

// K26: the three vertices of a kept triangle within 1e-9 max(1, extent) of one box plane.
bool OnBoxPlane(const EdgeClassification &ec, std::size_t t,
                const std::array<double, 6> &box)
{
  for (int axis = 0; axis < 3; axis++)
  {
    const double tol = 1e-9 * std::max(1.0, box[2 * axis + 1] - box[2 * axis]);
    for (int side = 0; side < 2; side++)
    {
      const double plane = box[2 * axis + side];
      if (std::all_of(ec.triangle[t].begin(), ec.triangle[t].end(), [&](std::int64_t v)
                      { return std::abs(ec.node[v][axis] - plane) <= tol; }))
      {
        return true;
      }
    }
  }
  return false;
}

// Union-find over kept triangles; the smaller root is kept (order-free, note 5.2).
struct Pieces
{
  std::vector<std::int64_t> root;
  explicit Pieces(std::size_t n) : root(n) { std::iota(root.begin(), root.end(), 0); }
  std::int64_t Find(std::int64_t i)
  {
    while (root[i] != i)
    {
      root[i] = root[root[i]];
      i = root[i];
    }
    return i;
  }
  void Join(std::int64_t a, std::int64_t b)
  {
    a = Find(a);
    b = Find(b);
    root[std::max(a, b)] = std::min(a, b);
  }
};

// A Superconductor's equivalent sheet inductance IN SI (H / square), for the words of
// P3B-R26 only (never a metal sheet's Ls): its given Ls, else mu0 lambda coth(d / lambda)
// with lambda in metres; 0 when neither is given.
double SuperconductorEquivalentLs(const config::SuperconductorData &s, const IoData &iodata)
{
  const bool scaled = iodata.InputsNondimensionalized();
  if (s.Ls > 0.0)
  {
    return scaled ? iodata.units.Dimensionalize<Units::ValueType::INDUCTANCE>(s.Ls) : s.Ls;
  }
  if (s.lambda_L <= 0.0 || s.thickness <= 0.0)
  {
    return 0.0;
  }
  const double lambda =
      scaled ? iodata.units.Dimensionalize<Units::ValueType::LENGTH>(s.lambda_L)
             : s.lambda_L * iodata.model.L0;
  return electromagnetics::mu0_ * lambda / std::tanh(s.thickness / s.lambda_L);
}

// P3B-R28: per attribute every word the solve applies that the table does not read as
// metal (a port, PMC, an absorbing or periodic boundary, a surface current), each once, in
// this fixed order of kinds (the first names the class in the note; note 7.1 reads all).
std::map<int, std::vector<std::string>> AppliedOtherWords(const config::BoundaryData &b)
{
  std::map<int, std::vector<std::string>> out;
  const auto add = [&out](const std::vector<int> &attributes, const char *word)
  {
    for (const int a : attributes)
    {
      auto &words = out[a];
      if (std::find(words.begin(), words.end(), word) == words.end())
      {
        words.emplace_back(word);
      }
    }
  };
  add(b.pmc.attributes, "PMC");
  add(b.auxpec.attributes, "WavePortPEC");
  add(b.farfield.attributes, "Absorbing");
  for (const auto &[index, port] : b.lumpedport)
  {
    for (const auto &e : port.elements)
    {
      add(e.attributes, "LumpedPort");
    }
  }
  for (const auto &[index, port] : b.waveport)
  {
    add(port.attributes, "WavePort");
  }
  for (const auto &[index, port] : b.floquetport)
  {
    add(port.attributes, "FloquetPort");
  }
  for (const auto &[index, current] : b.current)
  {
    for (const auto &e : current.elements)
    {
      add(e.attributes, "SurfaceCurrent");
    }
  }
  for (const auto &pair : b.periodic.boundary_pairs)
  {
    add(pair.donor_attributes, "Periodic");
    add(pair.receiver_attributes, "Periodic");
  }
  return out;
}

// P3B-R26 (a)-(c), R28: an attribute listed ONLY under a boundary Palace applies in
// magnetostatic runs only is REFUSED (off the box); listed beside a word of the table, it
// reads as that word, and the note names the listing ignored (and both Ls where they differ
// by more than 1 %); listed beside a word the solve applies that the table does not read as
// metal, it has that word's class (not metal) and the note. The two-sided form changes
// nothing.
void MarkMagnetostaticOnly(std::map<int, BoundaryMaterial> &out,
                           const std::vector<int> &attributes, const std::string &word,
                           double equivalent_ls,
                           const std::map<int, std::vector<std::string>> &applied_other)
{
  for (const int a : attributes)
  {
    const auto [it, alone] = out.try_emplace(a);
    BoundaryMaterial &m = it->second;
    const std::string ls = (equivalent_ls > 0.0) ? fmt::format("{:.6e}", equivalent_ls)
                                                 : std::string("<its sheet inductance>");
    const auto other = applied_other.find(a);
    if (alone && other == applied_other.end())
    {
      m.material = kMaterialRefused;
      m.word = word;
      m.refusal = "identification v2: a " + word + " boundary on attribute " +
                  std::to_string(a) +
                  " is outside v1: Palace applies this boundary in magnetostatic runs "
                  "only: declare an Impedance with Ls = " +
                  ls + " H/sq or a perfect conductor";
      continue;
    }
    if (alone)
    {
      m.word = other->second.front();  // P3B-R28: that word's class (none: not metal)
    }
    else if (m.word == "Superconductor" || m.word == "FluxLoop")
    {
      continue;  // listed twice among these kinds only: its refusal stands
    }
    m.note += (m.note.empty() ? "identification v2: attribute " + std::to_string(a) +
                                    " reads as " + m.word
                              : std::string()) +
              "; its " + word +
              " listing is ignored in this problem type (Palace applies it in "
              "magnetostatic runs only)";
    // Relative to the Impedance's Ls, the one the solve uses.
    if (m.law == kLawLsSheet && equivalent_ls > 0.0 &&
        std::abs(m.ls - equivalent_ls) > 0.01 * m.ls)
    {
      m.note += ": the Impedance's Ls " + fmt::format("{:.6e}", m.ls) +
                " H/sq and the Superconductor's equivalent Ls " + ls +
                " H/sq differ by more than 1 % (the solve uses the Impedance's)";
    }
  }
}

}  // namespace

double MetalSheetLs(const IoData &iodata, int attribute)
{
  for (const auto &z : iodata.boundaries.impedance)
  {
    if (std::find(z.attributes.begin(), z.attributes.end(), attribute) !=
        z.attributes.end())
    {
      // Nondimensionalize keeps the configured value (H / square) beside the scaled one.
      return iodata.InputsNondimensionalized() ? z.configured_Ls : z.Ls;
    }
  }
  return 0.0;
}

std::map<int, BoundaryMaterial> ReadBoundaryMaterials(const IoData &iodata)
{
  const config::BoundaryData &b = iodata.boundaries;
  std::map<int, BoundaryMaterial> out;
  Mark(out, b.pec.attributes, kMaterialMetal, kLawPec, "PEC");
  for (const auto &[index, terminal] : b.terminal)
  {
    Mark(out, terminal.attributes, kMaterialMetal, kLawPec, "Terminal");
  }
  for (const auto &[index, potential] : b.prescribed_potential)
  {
    Mark(out, potential.attributes, kMaterialMetal, kLawPec, "PrescribedPotential");
    Mark(out, potential.terminal_attributes, kMaterialMetal, kLawPec,
         "PrescribedPotential");
  }
  for (const auto &z : b.impedance)
  {
    const bool ls_sheet = z.Ls > 0.0 && z.Rs == 0.0 && z.Cs == 0.0;  // W2: else refused
    Mark(out, z.attributes, ls_sheet ? kMaterialMetal : kMaterialRefused,
         ls_sheet ? kLawLsSheet : kLawPec, "Impedance");
  }
  for (const auto &c : b.conductivity)
  {
    Mark(out, c.attributes, kMaterialRefused, kLawPec, "Conductivity");
  }
  for (const auto &r : b.rational_impedance)
  {
    Mark(out, r.attributes, kMaterialRefused, kLawPec, "RationalImpedance");
  }
  for (auto &[attribute, m] : out)
  {
    const bool sheet = m.material == kMaterialMetal && m.law == kLawLsSheet;
    m.ls = sheet ? MetalSheetLs(iodata, attribute) : 0.0;
    if (m.material == kMaterialRefused)
    {
      m.refusal = "identification v2: a " + m.word + " boundary on attribute " +
                  std::to_string(attribute) +
                  " is outside v1 (perfect conductors and Ls sheets)";
    }
  }
  // P3B-R26 (decision 2506): the boundaries Palace applies in magnetostatic runs only.
  const auto applied_other = AppliedOtherWords(b);
  for (const auto &s : b.superconductor)
  {
    MarkMagnetostaticOnly(out, s.attributes, "Superconductor",
                          SuperconductorEquivalentLs(s, iodata), applied_other);
  }
  for (const auto &[index, loop] : b.fluxloop)
  {
    MarkMagnetostaticOnly(out, loop.film_attributes, "FluxLoop", 0.0, applied_other);
    MarkMagnetostaticOnly(out, loop.hole_attributes, "FluxLoop", 0.0, applied_other);
  }
  return out;
}

std::map<int, std::uint8_t> ReadOuterClasses(const IoData &iodata)
{
  const auto materials = ReadBoundaryMaterials(iodata);
  std::map<int, std::uint8_t> out;
  for (const auto &[attribute, m] : materials)
  {
    out[attribute] = (m.material == kMaterialMetal) ? kOuterConductor : kOuterOther;
  }
  for (const auto &[attribute, words] : AppliedOtherWords(iodata.boundaries))
  {
    const auto m = materials.find(attribute);
    if (m != materials.end() && m->second.material != kMaterialNone)
    {
      continue;  // a metal or refused attribute: its class above
    }
    const bool open = std::all_of(words.begin(), words.end(),
                                  [](const std::string &w) { return w == "PMC"; });
    out[attribute] = open ? kOuterOpen : kOuterOther;
  }
  return out;
}

std::string CheckCoincidentCopies(const EdgeClassification &classification,
                                  const std::map<int, BoundaryMaterial> &materials,
                                  std::span<const std::int64_t> dropped_offsets,
                                  std::span<const int> dropped_attribute)
{
  const auto Of = [&materials](int attribute)
  {
    const auto m = materials.find(attribute);
    return (m == materials.end()) ? std::pair(kMaterialNone, kLawPec)
                                  : std::pair(m->second.material, m->second.law);
  };
  const auto Refuse = [&](std::size_t t, int a, int b)
  {
    const auto Word = [&materials](int x)
    {
      const auto m = materials.find(x);
      return (m == materials.end() || m->second.word.empty()) ? std::string("no metal kind")
                                                              : m->second.word;
    };
    const Point3 &x = classification.node[classification.triangle[t][0]];
    throw std::invalid_argument(fmt::format(
        "identification v2: one face carries attributes {} ({}) and {} ({}) of different "
        "materials (its first node at ({:.17g}, {:.17g}, {:.17g})); one face has one "
        "material",
        std::min(a, b), Word(std::min(a, b)), std::max(a, b), Word(std::max(a, b)), x[0],
        x[1], x[2]));
  };
  // THE VISIBLE HALF: copies of different kind bits stay two kept triangles on one welded
  // node triple; in the order of their triples (positions), each against the run's first.
  const auto &tri = classification.triangle;
  const auto &attribute = classification.triangle_attribute;
  std::vector<std::size_t> order(tri.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::stable_sort(order.begin(), order.end(),
                   [&tri](std::size_t a, std::size_t b) { return tri[a] < tri[b]; });
  for (std::size_t i = 1, first = 0; i < order.size(); i++)
  {
    first = (tri[order[i]] == tri[order[first]]) ? first : i;
    if (first != i && Of(attribute[order[i]]) != Of(attribute[order[first]]))
    {
      Refuse(order[first], attribute[order[first]], attribute[order[i]]);
    }
  }
  // THE SAME-KIND HALF (P3B-R31 (1)): every copy P1's merge dropped, against its kept one,
  // once the merge keeps their attributes (P1's owed small commit, item 6); until then a
  // note.
  for (std::size_t t = 0; t + 1 < dropped_offsets.size(); t++)
  {
    for (auto j = dropped_offsets[t]; j < dropped_offsets[t + 1]; j++)
    {
      if (Of(dropped_attribute[j]) != Of(attribute[t]))
      {
        Refuse(t, attribute[t], dropped_attribute[j]);
      }
    }
  }
  return (dropped_offsets.empty() && classification.merged_different_attribute > 0)
             ? fmt::format("identification v2: {} coincident faces carry two attributes of "
                           "one kind; their laws were not compared",
                           classification.merged_different_attribute)
             : std::string();
}

namespace
{

// The metal kinds and the exterior per kept triangle (note 5.1 (ii)-(iv)); a refused
// attribute's face off the box is the named stop.
void MarkMetal(const EdgeClassification &ec,
               const std::map<int, BoundaryMaterial> &materials,
               const std::array<double, 6> &box, DeviceMetal &out)
{
  out.metal_kind.assign(ec.triangle.size(), 0);
  out.exterior.assign(ec.triangle.size(), 0);
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    const auto m = materials.find(ec.triangle_attribute[t]);
    if (m == materials.end() || m->second.material == kMaterialNone)
    {
      continue;
    }
    const bool on_box = OnBoxPlane(ec, t, box);
    if (m->second.material == kMaterialRefused && !on_box)
    {
      throw std::invalid_argument(m->second.refusal);
    }
    out.metal_kind[t] = m->second.material == kMaterialMetal;
    out.exterior[t] = out.metal_kind[t] && on_box;
  }
}

// C2 (P3B-R15): the metal-kind triangles on one sub-edge are joined, the exterior included
// (all); the chain metal alone beside it (chain: the pieces a JOINED conductor holds). Per
// sub-edge whether an exterior face and a chain-metal face bound it.
void JoinPieces(const EdgeClassification &ec, const DeviceMetal &out, Pieces &all,
                Pieces &chain, std::vector<std::uint8_t> &on_exterior,
                std::vector<std::uint8_t> &on_chain_metal)
{
  on_exterior.assign(ec.edge.size(), 0);
  on_chain_metal.assign(ec.edge.size(), 0);
  for (std::size_t e = 0; e < ec.edge.size(); e++)
  {
    std::int64_t first = -1, first_chain = -1;
    for (auto k = ec.edge_tri_offsets[e]; k < ec.edge_tri_offsets[e + 1]; k++)
    {
      const std::int64_t t = ec.edge_tri[k];
      if (!out.metal_kind[t])
      {
        continue;
      }
      (first < 0) ? void(first = t) : all.Join(first, t);
      if (out.exterior[t])
      {
        on_exterior[e] = 1;
        continue;
      }
      on_chain_metal[e] = 1;
      (first_chain < 0) ? void(first_chain = t) : chain.Join(first_chain, t);
    }
  }
}

// A piece is NAMED by its smallest welded node (the lexicographically smallest position);
// ids 0..n-1 in name order. The order is that of each piece's smallest triangle as a sorted
// triple of welded nodes: its first node is the name, and two pieces named by one
// TWO-PIECES node are ordered by the rest of the triple (W-c1-4: an order of positions).
void NameConductors(const EdgeClassification &ec, DeviceMetal &out, Pieces &all)
{
  const std::int64_t big = std::numeric_limits<std::int64_t>::max();
  std::vector<std::array<std::int64_t, 3>> key(ec.triangle.size(), {big, big, big});
  std::vector<std::int64_t> roots;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    if (out.metal_kind[t])
    {
      auto v = ec.triangle[t];
      std::sort(v.begin(), v.end());
      auto &k = key[all.Find(t)];
      k = std::min(k, v);
      if (all.Find(t) == static_cast<std::int64_t>(t))
      {
        roots.push_back(t);
      }
    }
  }
  std::sort(roots.begin(), roots.end(),
            [&](std::int64_t a, std::int64_t b) { return key[a] < key[b]; });
  DeviceConductors &c = out.conductors;
  c.n_conductors = static_cast<std::int32_t>(roots.size());
  std::vector<std::int32_t> id_of_root(ec.triangle.size(), kConductorNone);
  for (std::size_t i = 0; i < roots.size(); i++)
  {
    id_of_root[roots[i]] = static_cast<std::int32_t>(i);
    c.name.push_back(ec.node[key[roots[i]][0]]);
  }
  c.alone.assign(roots.size(), 1);
  c.conductor_of_triangle.assign(ec.triangle.size(), kConductorNone);
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    if (out.metal_kind[t])
    {
      const std::int32_t id = id_of_root[all.Find(t)];
      c.conductor_of_triangle[t] = id;
      c.alone[id] = c.alone[id] && out.exterior[t];
    }
  }
}

// Per welded node, sub-edge and raw chain piece its conductor (note 12.4).
void MapConductors(const EdgeClassification &ec, const ChainSet &chains, DeviceMetal &out)
{
  DeviceConductors &c = out.conductors;
  c.conductor_of_node.assign(ec.node.size(), kConductorNone);
  c.conductor_of_subedge.assign(ec.edge.size(), kConductorNone);
  for (std::size_t e = 0; e < ec.edge.size(); e++)
  {
    for (auto k = ec.edge_tri_offsets[e]; k < ec.edge_tri_offsets[e + 1]; k++)
    {
      const std::int32_t id = c.conductor_of_triangle[ec.edge_tri[k]];
      c.conductor_of_subedge[e] = (id != kConductorNone) ? id : c.conductor_of_subedge[e];
    }
  }
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    const std::int32_t id = c.conductor_of_triangle[t];
    for (const std::int64_t v : ec.triangle[t])
    {
      std::int32_t &n = c.conductor_of_node[v];
      n = (id == kConductorNone || n == id)
              ? n
              : (n == kConductorNone ? id : kConductorTwoPieces);
    }
  }
  out.two_pieces_nodes = std::count(c.conductor_of_node.begin(), c.conductor_of_node.end(),
                                    kConductorTwoPieces);
  for (const EdgeChain &chain : chains.chains)
  {
    for (const std::int64_t piece : chain.piece)
    {
      c.conductor_of_piece.push_back(c.conductor_of_subedge[piece]);
    }
  }
}

}  // namespace

DeviceMetal BuildDeviceMetal(const EdgeClassification &ec, const ChainSet &chains,
                             const std::map<int, BoundaryMaterial> &materials,
                             const std::array<double, 6> &box)
{
  DeviceMetal out;
  MarkMetal(ec, materials, box, out);
  Pieces all(ec.triangle.size()), chain_metal(ec.triangle.size());
  std::vector<std::uint8_t> on_exterior, on_chain_metal;
  JoinPieces(ec, out, all, chain_metal, on_exterior, on_chain_metal);
  NameConductors(ec, out, all);
  MapConductors(ec, chains, out);
  // JOINED THROUGH THE EXTERIOR: a conductor holding two or more pieces of the chain metal.
  std::vector<std::array<std::int64_t, 2>> held;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    if (out.metal_kind[t] && !out.exterior[t])
    {
      held.push_back({out.conductors.conductor_of_triangle[t], chain_metal.Find(t)});
    }
  }
  std::sort(held.begin(), held.end());
  held.erase(std::unique(held.begin(), held.end()), held.end());
  for (std::size_t i = 1; i < held.size(); i++)
  {
    const auto id = static_cast<std::int32_t>(held[i][0]);
    if (held[i - 1][0] == id && (out.joined.empty() || out.joined.back() != id))
    {
      out.joined.push_back(id);
    }
  }
  // THE JUNCTION and EXTERIOR-EDGE (note 5.2; W14, D19): counted, nothing dropped.
  for (std::size_t e = 0; e < ec.edge.size(); e++)
  {
    out.junction_subedges += on_exterior[e] && on_chain_metal[e];
  }
  for (const EdgeChain &chain : chains.chains)
  {
    for (const std::int64_t piece : chain.piece)
    {
      if (on_exterior[piece])
      {
        const auto &a = ec.node[ec.edge[piece][0]], &b = ec.node[ec.edge[piece][1]];
        out.exterior_edge_pieces++;
        out.exterior_edge_length += std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
      }
    }
  }
  return out;
}

std::vector<std::vector<int>> ConductorAttributesOf(const DeviceConductors &conductors,
                                                    const EdgeClassification &ec)
{
  std::vector<std::set<int>> held(static_cast<std::size_t>(conductors.n_conductors));
  const bool merged = !ec.merged_attribute_offsets.empty();
  for (std::size_t t = 0; t < conductors.conductor_of_triangle.size(); t++)
  {
    const std::int32_t c = conductors.conductor_of_triangle[t];
    if (c < 0)
    {
      continue;
    }
    auto &s = held.at(static_cast<std::size_t>(c));
    s.insert(ec.triangle_attribute.at(t));
    for (auto j = merged ? ec.merged_attribute_offsets.at(t) : 0,
              end = merged ? ec.merged_attribute_offsets.at(t + 1) : 0;
         j < end; j++)
    {
      s.insert(ec.merged_attributes.at(static_cast<std::size_t>(j)));
    }
  }
  std::vector<std::vector<int>> out;
  for (const auto &s : held)
  {
    out.emplace_back(s.begin(), s.end());
  }
  return out;
}

std::map<int, std::vector<std::string>>
PrescribedPotentialWords(const config::BoundaryData &b)
{
  std::map<int, std::vector<std::string>> out;
  const auto put = [&out](const std::vector<int> &attributes, const std::string &word)
  {
    for (const int a : attributes)
    {
      out[a].push_back(word);
    }
  };
  put(b.pec.attributes, "PEC / Ground");
  for (const auto &[index, terminal] : b.terminal)
  {
    put(terminal.attributes, fmt::format("Terminal {}", index));
  }
  for (const auto &[index, potential] : b.prescribed_potential)
  {
    put(potential.attributes, fmt::format("PrescribedPotential {}", index));
    put(potential.terminal_attributes,
        fmt::format("PrescribedPotential {} terminal", index));
  }
  return out;
}

std::vector<TwoPotentialConductor>
TwoPotentialConductorsOf(const std::vector<std::vector<int>> &conductor_attributes,
                         const std::map<int, std::vector<std::string>> &words)
{
  std::vector<TwoPotentialConductor> out;
  for (std::size_t c = 0; c < conductor_attributes.size(); c++)
  {
    std::set<std::string> held;
    for (const int a : conductor_attributes[c])
    {
      if (const auto it = words.find(a); it != words.end())
      {
        held.insert(it->second.begin(), it->second.end());
      }
    }
    if (held.size() > 1)
    {
      out.push_back({static_cast<std::int32_t>(c), {held.begin(), held.end()}});
    }
  }
  return out;
}

}  // namespace palace::identv2
