// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_CONDUCTORS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_CONDUCTORS_HPP

#include <array>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2p3btypes.hpp"

namespace palace
{
class IoData;
namespace config
{
struct BoundaryData;
}  // namespace config
}  // namespace palace

namespace palace::identv2
{

//
// THE DEVICE'S METAL, ITS EXTERIOR AND ITS CONDUCTORS (package P3b, design note sec. 5;
// rulings P3B-R2, R15, R17, R24): one definition, shared with the builders by the fixture
// test/data/identificationv2/metal/ (M1-M12).
//

// The metal class of a boundary attribute and the law of a metal one (StationList.m_law).
inline constexpr std::uint8_t kMaterialNone = 0, kMaterialMetal = 1, kMaterialRefused = 2;
inline constexpr std::uint8_t kLawPec = 0, kLawLsSheet = 1;

struct BoundaryMaterial
{
  std::uint8_t material = kMaterialNone, law = kLawPec;
  double ls = 0.0;      // a metal sheet's Ls (H / square, SI: MetalSheetLs); 0 for kLawPec
  std::string word;     // the configuration's word that decided it (named in a refusal)
  std::string refusal;  // REFUSED: the named stop's message (off the box)
  std::string note;     // the line the stage prints (P3B-R26 (b)); empty when none
};

// THE ONE PLACE a metal sheet's Ls is read (P3B-R25, R26): an Impedance's Ls on the
// attribute, IN SI (H / square) whether or not the inputs are nondimensionalized; 0 when
// no Impedance lists it. It reads an Impedance only.
double MetalSheetLs(const IoData &iodata, int attribute);

// THE ONE TABLE of note 5.1 (i), (iv): per boundary attribute its metal class from its
// condition's word and law. METAL: PEC (and Ground), Terminal, PrescribedPotential (its
// attributes and terminal attributes), an Ls sheet (Impedance with Ls > 0, Rs = Cs = 0).
// REFUSED (off the box; class OTHER on it): Conductivity, any other Impedance,
// RationalImpedance; a refused law beside a metal word reads REFUSED (W-c1-3). NONE: every
// other word, WavePortPEC among them (P3B-R17). P3B-R26 (decision 2506): Palace applies a
// Superconductor boundary and a FluxLoop film in magnetostatic runs only, so an attribute
// listed ONLY there is REFUSED, and one listed there AND under a word of this table reads
// as that word, with a note naming the listing ignored (and both Ls where an Impedance's
// and the Superconductor's equivalent differ by more than 1 %). P3B-R28: one listed there
// AND under a word the solve applies that this table does not read as metal (a port, PMC,
// an absorbing or periodic boundary, a surface current) has that word's class, NONE, and
// the note; never a stop.
std::map<int, BoundaryMaterial> ReadBoundaryMaterials(const IoData &iodata);

// THE OUTER CLASS BY ITS WORD (note 7.1, C5, C18; decision 2494; P3B-R19 Q24, Q27; W-c2-3):
// per boundary attribute the configuration lists, the class of an outer face of it: a
// metal attribute CONDUCTOR (its outer faces are the exterior); a refused one OTHER; one
// whose applied words are PMC (ZeroCharge) only OPEN; any other applied word OTHER (a
// Superconductor or FluxLoop listing beside an applied word is ignored, P3B-R28). An
// attribute the map does not hold carries no word: OPEN (natural).
std::map<int, std::uint8_t> ReadOuterClasses(const IoData &iodata);

// C15 (note 14.2 P8; P3B-R31 (1), erratum E8): two kept triangles on one welded node triple
// whose material class or law differ by the one table are a named stop (std::invalid_
// argument naming both attributes); so is a copy P1's merge dropped, once dropped_offsets /
// dropped_attribute (a CSR per kept triangle: the attributes of its dropped copies) exist
// (P1's owed small commit, item 6; empty today). Without them, the returned NOTE counts the
// coincident faces of one kind whose attributes differ (P1's merged_different_attribute),
// empty when none: the stage prints it.
std::string CheckCoincidentCopies(const EdgeClassification &classification,
                                  const std::map<int, BoundaryMaterial> &materials,
                                  std::span<const std::int64_t> dropped_offsets = {},
                                  std::span<const int> dropped_attribute = {});

// The device's metal on the root (note 5.1-5.2): the conductors (LIST DeviceConductors)
// and, per kept triangle (P1's EdgeClassification.triangle, S2's order), whether it is of a
// metal kind and whether it is EXTERIOR (a metal-kind face whose three vertices lie within
// 1e-9 max(1, the axis's extent) of one plane of the mesh's bounding box, K26), with the
// counts the stage prints: TWO-PIECES nodes, the conductors JOINED through the exterior
// (holding two or more pieces of the chain metal) and ALONE (exterior faces only), the
// junction (sub-edges an exterior face and a chain-metal face both bound) and
// EXTERIOR-EDGE (the chain length on sub-edges an exterior face bounds; 0 expected).
struct DeviceMetal
{
  DeviceConductors conductors;
  std::vector<std::uint8_t> metal_kind, exterior;
  std::int64_t two_pieces_nodes = 0, junction_subedges = 0, exterior_edge_pieces = 0;
  double exterior_edge_length = 0.0;
  std::vector<std::int32_t> joined;
};

// box = (x-, x+, y-, y+, z-, z+) of the mesh, in the classification's units. A face of a
// REFUSED attribute off the box is a named stop (std::invalid_argument with its
// BoundaryMaterial::refusal); on the box it is an outer face (its class is KeptDevice's,
// not this one's).
DeviceMetal BuildDeviceMetal(const EdgeClassification &classification,
                             const ChainSet &chains,
                             const std::map<int, BoundaryMaterial> &materials,
                             const std::array<double, 6> &box);

// WR-R66 (4): the boundary attributes each device conductor holds (its kept triangles' and
// their merged copies', increasing), by conductor id.
std::vector<std::vector<int>>
ConductorAttributesOf(const DeviceConductors &conductors,
                      const EdgeClassification &classification);

// The prescribed potentials of a boundary attribute by the configuration's words: "PEC /
// Ground", "Terminal i", "PrescribedPotential i" and "PrescribedPotential i terminal"
// (its 1-V terminal attributes).
std::map<int, std::vector<std::string>>
PrescribedPotentialWords(const config::BoundaryData &boundaries);

// A CONDUCTOR AT TWO PRESCRIBED POTENTIALS (WR-R66 (4)): its attributes hold two or more
// words. Named for the designer, never a stop: a terminal configuration made by attribute
// must hold one potential a connected conductor.
struct TwoPotentialConductor
{
  std::int32_t conductor = 0;
  std::vector<std::string> potentials;  // the words, sorted
};
std::vector<TwoPotentialConductor>
TwoPotentialConductorsOf(const std::vector<std::vector<int>> &conductor_attributes,
                         const std::map<int, std::vector<std::string>> &words);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_CONDUCTORS_HPP
