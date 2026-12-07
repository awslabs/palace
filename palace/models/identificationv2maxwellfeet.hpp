// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_FEET_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_FEET_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2maxwellserving.hpp"
#include "models/identificationv2walk.hpp"

namespace palace::identv2
{

class WalkMesh;

//
// R2.3'S FEET IN A RUN (lane idv2-wire-mx, commit MX2b; rulings P7M-R22, WM-R5): a wall
// component that meets a conductor only on its far face reads that conductor's potential
// as the potential at the contact less the field's line integral from the contact to its
// FOOT (the contact moved along z to the nearer sheet plane), for a Maxwell field. Here:
// the planes, the segments walked in the device (the general flood), the GUARD (the foot
// on the device's metal), THE THICKNESS PROTECTION, and the integrals. Not part of Palace's
// interface.
//

// THE SHEET PLANES OF A 3D ENTRY (WM-R5 Q3): the stored entry and its problem record carry
// z0 alone; the stored flag puts a SHEET vertex within 1e-6 um of z0 or of the facing
// sheet's zf (SCH l.96). So: z0 (the frame's), and where SHEET vertices lie farther than
// kSheetPlaneTolerance from z0, zf = the middle of their z range. Their range wider than
// kSheetPlaneTolerance (SHEET vertices on three planes or more: outside the page's two)
// refuses the wall: `refusal` (a STAMP word, SHEET-PLANES), `z` empty. The tolerance is ten
// times the flag's band (two vertices within 1e-6 um of one plane lie up to 2e-6 um apart,
// and round-off adds to it); a third sheet plane lies microns away.
inline constexpr double kSheetPlaneTolerance = 1.0e-5;  // um
struct SheetPlanes
{
  std::vector<double> z;
  std::string refusal;
};
SheetPlanes EntrySheetPlanes(const StoredEntry &entry, std::span<const std::uint8_t> sheet,
                             double z0);

// THE DEVICE'S METAL FACES BY CELL (the guard's, WM-R5 Q2; collective: a face that is not
// a triangle stops every rank): per local element the faces of it that a boundary element
// of a metal attribute lies on (both local sides of an interior face), each as its three
// vertices (WalkVertex, mesh units), in the boundary elements' order: element e's in
// [offsets[e], offsets[e + 1]).
struct MetalFaces
{
  std::vector<std::size_t> offsets;
  std::vector<std::array<Point3, 3>> faces;
};
MetalFaces DeviceMetalFaces(mfem::ParMesh &mesh, std::span<const int> metal_attributes);

// THE FEET OF A RUN: the device's metal boundary attributes (sorted; those whose class is
// METAL: ReadBoundaryMaterials' kMaterialMetal), their faces by cell (DeviceMetalFaces,
// made once a run: collective), the reader's locate tolerance delta_out (mesh units:
// kDeltaOutOverR R), the length scale (um to the mesh's unit) and the library's metal
// thickness (um, its index's Fabrication.MetalThickness).
struct MaxwellFeet
{
  std::vector<int> metal_attributes;
  MetalFaces metal;
  double delta_out = 0.0, length_scale = 1.0, metal_thickness = 0.0;
};

// ONE PLACEMENT'S FEET (on its owner), per segment j of its wall (MaxwellWall's
// segment_vertex order): `off` 1 = NO ANCHOR (its foot farther than the metal thickness +
// kSheetPlaneTolerance from the contact, `beyond_thickness`; or no metal face of a cell its
// walk visited within delta_out of the placed foot, `off_metal`); an anchoring foot whose
// pieces do not tile its segment (TileSegment) counts to `untiled` (DRIVE); `s[part]`, per
// field f and segment j at f ns + j, the integral of E.dl from the contact to its foot (0
// where off).
struct MaxwellFootRead
{
  std::vector<std::uint8_t> off;
  std::size_t beyond_thickness = 0, off_metal = 0, untiled = 0;
  std::vector<double> s[2];
};

// THE FEET OF A WALKED CHUNK (collective): per placement p of the chunk with a wall
// (walls[p] non-null and accepted) its segments placed (PlacedPoint by the placement's
// composed frame, scaled: the contact's point is the located one, the foot's by the same
// map), each within the thickness flooded (FloodSegments, delta_out) from the cell its
// contact was located in (located's rank and element; none: untiled), with m the placed x
// axis of the entry's frame; on each cell rank the guard and the pieces' integrals of every
// field (IntegrateSegmentPieces), sent to the owner; there the pieces sorted by (t0, t1,
// values), tiled, summed (AssembleSegmentIntegrals). A defect on any rank stops every rank.
std::vector<MaxwellFootRead>
ReadMaxwellFeet(WalkMesh &walk, const std::vector<Placement> &placements,
                const LocatedWalls &located, const HeldEntries &held,
                std::span<const MaxwellWall *const> walls,
                std::span<const MaxwellFieldParts> fields, const MaxwellFeet &feet);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_FEET_HPP
