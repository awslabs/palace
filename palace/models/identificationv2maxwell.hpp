// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2application.hpp"

namespace palace::identv2
{

//
// THE ARRAY CORE OF THE MAXWELL FEED (package P7, commit p7-8a; the Maxwell part's design
// note 2.2, 2.4-2.6, 2.9, 7.1, 16; rulings P7M-R4..R6): a stored P1 wall's edge integrals
// of an eigenmode or driven field (both parts) fitted by the least-squares vertex potential
// in the Whitney edge mass, and the records read from it. Arrays in and out: no mesh, no
// file, no load into the electrostatic core. Compiled with contraction off.
//

// The stored sheet flag of a wall vertex (the schema page's 'sheet', one byte a vertex):
// free, a SHEET contact (within 1e-6 um of a sheet plane, z0 or zf) or a FAR-FACE contact.
inline constexpr std::uint8_t kWallVertexFree = 0;
inline constexpr std::uint8_t kWallVertexSheet = 1;
inline constexpr std::uint8_t kWallVertexFarFace = 2;

// THE WALL FACTOR (C-M3): the Cholesky factor L of the wall stiffness K = D^T M1 D with one
// root a component removed, in a reverse Cuthill-McKee order (ties by vertex id), stored by
// its envelope: row i of L holds the columns first[i] .. i, at values[row_start[i] ..].
// order[i] = the vertex at position i; position[v] = its position, -1 on a root.
struct WallFactor
{
  std::vector<int> order;
  std::vector<int> position;
  std::vector<int> first;
  std::vector<std::size_t> row_start;
  std::vector<double> values;
};

// What the Maxwell load makes of a 3D entry (design note 2.2 (a), 2.5, 2.10's first row),
// once per entry: its edges (a < b, in lexicographic order: the stored edge order), each
// edge's owner triangle (the lowest stored triangle id holding it, C-M1), per triangle its
// three edges (v0 v1, v1 v2, v2 v0), their signs (+1 where the local sense is a -> b) and
// the local Whitney edge mass (9 values, signs applied), the components (numbered by their
// lowest vertex id) with one root each, the reference component, every group's SHEET
// contacts (vertex ids ascending), R2.3's normal segments in vertex order (a FAR-FACE
// vertex of a (component, group) with no SHEET contact, and its foot on the nearer sheet
// plane) and the factor. Refused (reason STAMP, ruling P7M-R5): a component with no SHEET
// contact; a component sharing no group with the reference one; no SHEET contact of group 0
// (no V_ref); a group with no contact on the wall.
struct MaxwellWall
{
  bool accepted = false;
  std::string refusal;
  std::vector<int> edges;
  std::vector<int> edge_owner;
  std::vector<int> triangle_edges;
  std::vector<double> triangle_signs;
  std::vector<double> whitney;
  std::vector<int> component, root;
  int reference_component = -1;
  std::vector<std::vector<int>> sheet_contacts;
  std::vector<int> segment_vertex;
  std::vector<double> segment_foot;
  WallFactor factor;
};

// THE MAXWELL LOAD of a 3D entry: `sheet` = the stored flag per vertex, `sheet_planes` =
// the entry's sheet planes (z0, and zf where it has a facing sheet) for R2.3's feet. The
// wall's sizes, indices and coordinates are checked here as far as this load reads them
// (its rows and responses are the electrostatic load's, PrepareStoredEntry); a wall that
// fails them, a degenerate triangle or a flag that disagrees with the groups is refused
// too.
MaxwellWall PrepareMaxwellWall(const StoredEntry &entry,
                               std::span<const std::uint8_t> sheet,
                               std::span<const double> sheet_planes);

// K x = D^T (M1 (D x)), one value per vertex (every vertex, roots included).
std::vector<double> WallStiffnessProduct(const MaxwellWall &wall,
                                         std::span<const double> x);

// x = K^-1 b by the factor: one forward and one back substitution; 0 on every root.
std::vector<double> SolveWallFactor(const WallFactor &factor, std::span<const double> b);

// One partial of a segment's line integral (design note 2.4): the sum a holder made of the
// intervals it holds, from its lowest parameter t on, both field parts.
struct SegmentPartial
{
  int segment = 0;
  double t_low = 0.0;
  double re = 0.0, im = 0.0;
};

// Each segment's integral, both parts: its partials added in the order of their lowest t
// (ties by value), so the sum does not depend on their arrival (design note 2.4, 8.2).
void AssembleSegmentIntegrals(std::size_t segments,
                              std::span<const SegmentPartial> partials,
                              std::vector<double> &re, std::vector<double> &im);

// What one field (both parts) reads on a prepared wall (design note 2.5, 2.6, 2.9, 7.1).
// phi: per part, every vertex; the reference component's root at 0, every other component
// offset by a group it shares. V: per part and group, the mean of phi over the group's
// SHEET contacts in the reference component (else R2.3's feet; group 0's = V_ref). spread:
// per group, hypot(ptp Re, ptp Im) of phi over its SHEET contacts over A_e (G > 1) or the
// field's A_max (one group). r: ||D phi + e||_M1 / ||e||_M1 over the edges with both ends
// free, the parts by their energy weights (W-M10), each part's beside. closure: per part
// ||D1 e|| / || |D1| |e| || over the triangles with three free vertices. gram: e_r^T M1
// e_r, e_r^T M1 e_i, e_i^T M1 e_i on r's edges; imaginary_share = lambda_min / (lambda_min
// + lambda_max) of it (P7M-R4). reading: max over groups and their SHEET contacts of |phi_c
// - V_k|; A_e = max_k |V_k - V_ref|; ratio = reading / A_max (P7M-R6; nothing acts on it
// here).
struct MaxwellFieldRead
{
  std::vector<double> phi[2];
  std::vector<double> V[2];
  std::vector<double> spread;
  double r = 0.0, r_part[2] = {0.0, 0.0}, closure[2] = {0.0, 0.0};
  double gram[3] = {0.0, 0.0, 0.0}, imaginary_share = 0.0;
  double reading = 0.0, entry_amplitude = 0.0, ratio = 0.0;
};

// THE FIELD READ: e = the edge integrals in the stored edge order and s = R2.3's segment
// integrals (vertex -> foot), both in the sense of the line (E.dl), both parts; A_max = the
// field's largest conductor potential difference (an input: its maximum over ranks is the
// caller's; IEEE's quotient when it is 0). phi solves K phi = -D^T M1 e by the factor, one
// part after the other. Throws
// on a refused wall or a size mismatch.
MaxwellFieldRead ReadMaxwellField(const StoredEntry &entry, const MaxwellWall &wall,
                                  std::span<const double> e_re,
                                  std::span<const double> e_im,
                                  std::span<const double> s_re,
                                  std::span<const double> s_im, double field_amplitude);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_HPP
