// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2application.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2maxwellfeet.hpp"
#include "models/identificationv2segmentflood.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;

//
// R2.3'S FEET IN A RUN (lane idv2-wire-mx, commit MX2b; rulings P7M-R22, WM-R5): the sheet
// planes of an entry, the core's mask, and ReadMaxwellFeet on a hand-made wall placed in a
// box whose plane z = 0 is a metal sheet (attribute 7), cracked and not.
//
namespace
{

// The box [-L/2, L/2]^3 in n^3 cubes of six tetrahedra, its plane z = 0 a sheet of
// attribute 7: cracked (every vertex at z = 0 twinned for the cells above, both sides
// boundary triangles: test-identificationv2maxwelllines.cpp's CrackedLinesBox) or not (the
// interior faces at z = 0 boundary triangles, one each).
mfem::Mesh FeetBox(int n, double L, bool cracked)
{
  auto box = mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON, L, L, L);
  for (int v = 0; v < box.GetNV(); v++)
  {
    for (int d = 0; d < 3; d++)
    {
      box.GetVertex(v)[d] -= 0.5 * L;
    }
  }
  std::vector<int> twin(box.GetNV(), -1);
  int nv = box.GetNV();
  for (int v = 0; v < box.GetNV(); v++)
  {
    twin[v] = (box.GetVertex(v)[2] == 0.0) ? (cracked ? nv++ : v) : -1;
  }
  mfem::Mesh mesh(3, nv, box.GetNE(), box.GetNBE() + (cracked ? 4 : 2) * n * n);
  for (int v = 0; v < box.GetNV(); v++)
  {
    mesh.AddVertex(box.GetVertex(v));
  }
  for (int v = 0; cracked && v < box.GetNV(); v++)
  {
    if (twin[v] >= 0)
    {
      mesh.AddVertex(box.GetVertex(v));
    }
  }
  const auto Above = [&](const mfem::Element *element)
  {
    double z = 0.0;
    for (int k = 0; k < element->GetNVertices(); k++)
    {
      z += box.GetVertex(element->GetVertices()[k])[2];
    }
    return z > 0.0;
  };
  const auto Copy = [&](const mfem::Element *element, bool above)
  {
    auto *copy = element->Duplicate(&mesh);
    int *w = copy->GetVertices();
    for (int k = 0; above && k < copy->GetNVertices(); k++)
    {
      w[k] = (twin[w[k]] >= 0) ? twin[w[k]] : w[k];
    }
    return copy;
  };
  const auto &fv = mfem::Geometry::Constants<mfem::Geometry::TETRAHEDRON>::FaceVert;
  std::vector<std::array<int, 3>> sheet;
  for (int e = 0; e < box.GetNE(); e++)
  {
    const bool above = Above(box.GetElement(e));
    auto *copy = Copy(box.GetElement(e), above);
    mesh.AddElement(copy);
    const int *w = box.GetElement(e)->GetVertices();
    for (int k = 0; k < 4 && (cracked || above); k++)
    {
      if (twin[w[fv[k][0]]] >= 0 && twin[w[fv[k][1]]] >= 0 && twin[w[fv[k][2]]] >= 0)
      {
        const int *c = copy->GetVertices();
        sheet.push_back({c[fv[k][0]], c[fv[k][1]], c[fv[k][2]]});
      }
    }
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    mesh.AddBdrElement(Copy(box.GetBdrElement(i), Above(box.GetBdrElement(i))));
  }
  for (const auto &f : sheet)
  {
    mesh.AddBdrTriangle(f[0], f[1], f[2], 7);
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, false);
  return mesh;
}

// A hand-made 3D wall (the core test's planted walls, test-identificationv2maxwell.cpp's
// AddGrid and K8's TwoComponentWall): grids of nx x nz cells in a plane y = y0, split by
// diagonals, interior vertices jittered; every vertex free until marked.
struct FeetWall
{
  StoredEntry entry;
  std::vector<std::uint8_t> sheet;
};
int FeetGrid(FeetWall &wall, int nx, int nz, double x0, double y0, double dx, double dz)
{
  StoredEntry &entry = wall.entry;
  const int base = static_cast<int>(entry.X.size() / 3);
  for (int j = 0; j <= nz; j++)
  {
    for (int i = 0; i <= nx; i++)
    {
      const bool inside = i > 0 && i < nx && j > 0 && j < nz;
      const double jx = inside ? 0.13 * dx * std::sin(1.7 * i + 2.3 * j) : 0.0;
      const double jz = inside ? 0.11 * dz * std::cos(0.9 * i + 1.9 * j) : 0.0;
      entry.X.insert(entry.X.end(), {x0 + i * dx + jx, y0, j * dz + jz});
      entry.group.push_back(-1);
      wall.sheet.push_back(kWallVertexFree);
    }
  }
  for (int j = 0; j < nz; j++)
  {
    for (int i = 0; i < nx; i++)
    {
      const int a = base + i + (nx + 1) * j, b = a + 1, c = a + nx + 1, d = c + 1;
      if ((i + j) % 2)
      {
        entry.cells.insert(entry.cells.end(), {a, b, d, a, d, c});
      }
      else
      {
        entry.cells.insert(entry.cells.end(), {a, b, c, b, d, c});
      }
    }
  }
  return base;
}
void FeetMark(FeetWall &wall, int base, int nx, int j, int i0, int i1, int g,
              std::uint8_t flag, double z)
{
  for (int i = i0; i <= i1; i++)
  {
    const int v = base + i + (nx + 1) * j;
    wall.entry.group[v] = g;
    wall.sheet[v] = flag;
    wall.entry.X[3 * v + 2] = (flag == kWallVertexFarFace) ? z : wall.entry.X[3 * v + 2];
  }
}

// K8'S WALL ANCHORED ONLY THROUGH A FAR FACE: the first grid (10 x 5 cells, x in [0, 5])
// standing on z0 = 0 with group-0 SHEET contacts at its bottom vertices 0-3 and group-1
// FAR-FACE contacts at vertices 7-10 of row `far_row`, moved to z = far_z; a second grid in
// y = 3 (x in [6, 9]) whose bottom row is group 1's SHEET contacts: that component is
// anchored only by group 1's far-face contacts on the first.
FeetWall FarFaceWall(int far_row, double dz, double far_z)
{
  FeetWall wall;
  wall.entry.groups = 2;
  const int base = FeetGrid(wall, 10, 5, 0.0, 0.0, 0.5, dz);
  FeetMark(wall, base, 10, 0, 0, 3, 0, kWallVertexSheet, 0.0);
  FeetMark(wall, base, 10, far_row, 7, 10, 1, kWallVertexFarFace, far_z);
  const int second = FeetGrid(wall, 6, 4, 6.0, 3.0, 0.5, 0.5);
  FeetMark(wall, second, 6, 0, 0, 6, 1, kWallVertexSheet, 0.0);
  return wall;
}

// The build of a wall in memory, as the feet read it: no problem record, the frame's z0 =
// 0, substrate side 1; the stored wall and its flags.
StoredBuild FeetBuild(const FeetWall &wall)
{
  StoredBuild b;
  b.row.name = "far";
  b.row.state = "BUILT";
  b.has_arrays = true;
  b.entry = {{"problem", nullptr}, {"frame", {{"z0", 0.0}}}, {"substrate_side", 1}};
  b.stored = wall.entry;
  b.sheet = wall.sheet;
  return b;
}

// A potential of degree 2 (um) and its field E = -grad V: written into Nedelec of order 2,
// its line integrals are exact (E . d linear on a segment).
double FeetPotential(const mfem::Vector &x)
{
  return 0.3 + 0.02 * x(0) - 0.01 * x(1) + 0.05 * x(2) + 0.001 * x(0) * x(2) +
         0.002 * x(1) * x(2) - 0.0015 * x(2) * x(2);
}
void FeetField(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = -(0.02 + 0.001 * x(2));
  E(1) = -(-0.01 + 0.002 * x(2));
  E(2) = -(0.05 + 0.001 * x(0) + 0.002 * x(1) - 0.003 * x(2));
}

// One placement of the build "far" on the root (owner 0) at the plan offset (0.37, 1.3) um,
// its wall's vertices placed and located (LocateFloodSeeds: the located cell of each).
struct FeetPlaced
{
  std::vector<Placement> placements;
  LocatedWalls located;
};
FeetPlaced PlaceFeetWall(mfem::ParMesh &mesh, const HeldEntries &held)
{
  FeetPlaced out;
  out.located.offsets = {0};
  std::vector<double> points;
  std::vector<std::size_t> vertex;
  if (Mpi::Root(mesh.GetComm()))
  {
    Placement p;
    p.owner = 0, p.build = "far", p.reading = {0, 0}, p.origin = {0.37, 1.3}, p.z = 0.0;
    out.placements.push_back(p);
    const auto &b = held.builds.at("far");
    const auto frame = ComposePlacedFrame(p, p.reading, b).value();
    const std::size_t nv = b.stored.X.size() / 3;
    for (std::size_t v = 0; v < nv; v++)
    {
      const auto u = PlacedPoint(frame, &b.stored.X[3 * v]);
      points.insert(points.end(), u.begin(), u.end());
      vertex.push_back(v);
    }
    out.located.offsets.push_back(nv);
    out.located.points = points;
    out.located.rank.assign(nv, -1);
    out.located.element.assign(nv, -1);
  }
  for (const auto &s : LocateFloodSeeds(mesh, points, vertex))
  {
    out.located.rank[s.segment] = s.rank;
    out.located.element[s.segment] = s.element;
  }
  return out;
}

// The run's feet: metal `attributes` (their faces), R = 1 um, the mesh in um.
MaxwellFeet FeetOf(mfem::ParMesh &mesh, std::vector<int> attributes, double thickness)
{
  MaxwellFeet feet;
  feet.metal_attributes = std::move(attributes);
  feet.metal = DeviceMetalFaces(mesh, feet.metal_attributes);
  feet.delta_out = kDeltaOutOverR * 1.0;
  feet.length_scale = 1.0;
  feet.metal_thickness = thickness;
  return feet;
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell feet: the sheet planes of an entry (MX2b, WM-R5 Q3)",
          "[identificationv2][Serial]")
{
  // One plane: z0. SHEET vertices on the facing sheet (4.8 um, within 1e-6 um): zf = the
  // middle of their z. On two planes off z0 (4.8 and 2.0 um): SHEET-PLANES, no plane.
  // Would fail (not planted): the range bar dropped: the third plane's wall gets a zf.
  auto wall = FarFaceWall(0, 0.4, 0.1);
  auto planes = EntrySheetPlanes(wall.entry, wall.sheet, 0.0);
  CHECK(planes.refusal.empty());
  CHECK(planes.z == std::vector<double>{0.0});
  const int second = 66;  // the second grid's first vertex (11 x 6 vertices before it)
  for (int i = 0; i <= 6; i++)
  {
    wall.entry.X[3 * (second + i) + 2] = 4.8 + ((i % 2) ? 1.0e-6 : -1.0e-6);
  }
  planes = EntrySheetPlanes(wall.entry, wall.sheet, 0.0);
  CHECK(planes.refusal.empty());
  REQUIRE(planes.z.size() == 2);
  CHECK(planes.z[0] == 0.0);
  CHECK(std::abs(planes.z[1] - 4.8) <= 1.0e-14);
  wall.entry.X[3 * second + 2] = 2.0;
  planes = EntrySheetPlanes(wall.entry, wall.sheet, 0.0);
  CHECK(planes.refusal.rfind("SHEET-PLANES", 0) == 0);
  CHECK(planes.z.empty());
}

TEST_CASE("IdentificationV2 Maxwell feet: the core's mask of the feet that are no anchor "
          "(MX2b, WM-R5 Q2)",
          "[identificationv2][Serial]")
{
  // K8's wall anchored only through the far face: accepted under kSheetOrFarFace with four
  // R2.3 segments (vertices 7-10); the mask of vertex 7 leaves three, the rest of the load
  // bit-equal (edges, factor, roots, offsets); the mask of all four leaves the second
  // component unanchored: NO-SHARED-GROUP. An empty mask = no mask. A mask of another size
  // is a contract violation. Would fail (not planted): the mask applied to the SHEET flags
  // too.
  const auto wall = FarFaceWall(0, 0.4, 0.1);
  const std::vector<double> planes = {0.0};
  const auto full = PrepareMaxwellWall(wall.entry, wall.sheet, planes);
  REQUIRE(full.accepted);
  CHECK(full.segment_vertex == std::vector<int>{7, 8, 9, 10});
  const auto none = PrepareMaxwellWall(wall.entry, wall.sheet, planes, kMaxwellAnchor, {});
  CHECK(none.segment_vertex == full.segment_vertex);
  CHECK(none.segment_foot == full.segment_foot);
  std::vector<std::uint8_t> mask(wall.entry.group.size(), 0);
  mask[7] = 1;
  const auto one = PrepareMaxwellWall(wall.entry, wall.sheet, planes, kMaxwellAnchor, mask);
  REQUIRE(one.accepted);
  CHECK(one.segment_vertex == std::vector<int>{8, 9, 10});
  CHECK(one.edges == full.edges);
  CHECK(one.root == full.root);
  CHECK(one.offset_group == full.offset_group);
  CHECK(one.factor.values == full.factor.values);
  CHECK(one.sheet_contacts == full.sheet_contacts);
  for (const int v : {8, 9, 10})
  {
    mask[v] = 1;
  }
  const auto all = PrepareMaxwellWall(wall.entry, wall.sheet, planes, kMaxwellAnchor, mask);
  CHECK_FALSE(all.accepted);
  CHECK(all.refusal.rfind("NO-SHARED-GROUP", 0) == 0);
  mask.pop_back();
  CHECK_THROWS_AS(PrepareMaxwellWall(wall.entry, wall.sheet, planes, kMaxwellAnchor, mask),
                  std::invalid_argument);
  // The reader's refusal for a Maxwell run takes the far-face clause (kMaxwellAnchor).
  CHECK(kMaxwellAnchor == MaxwellAnchor::kSheetOrFarFace);
}

TEST_CASE("IdentificationV2 Maxwell feet: a potential read from the contact to its foot, "
          "the guard, the thickness (MX2b)",
          "[identificationv2][Serial][Parallel]")
{
  // K8's wall placed in the box [-20, 20]^3 um (cubes of 10 um) whose plane z = 0 is a
  // metal sheet (attribute 7), cracked and not; E = -grad V of a quadratic V in Nedelec of
  // order 2, as the Re of field 0 (Im null) and as (1 + 2i) E in field 1. Each foot's
  // integral from the contact (z = 0.1 um) to its foot (z = 0) = V(contact) - V(foot) to
  // 1e-14 V, field 1's Im twice its Re; every foot on the metal, none off. With no metal
  // attribute: every foot off the metal (no anchor, counted, its integral 0). With a metal
  // thickness of 0.05 um: every foot beyond it (no anchor, counted, not walked). The same
  // on every rank count. Would fail (not planted): the foot's sense reversed (foot ->
  // contact); the guard's distance bar on the contact instead of the foot.
  for (const bool cracked : {true, false})
  {
    CAPTURE(cracked);
    auto serial = FeetBox(4, 40.0, cracked);
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
    mfem::ND_FECollection nd(2, 3);
    mfem::ParFiniteElementSpace fes(&mesh, &nd);
    mfem::ParGridFunction E(&fes), E2(&fes);
    mfem::VectorFunctionCoefficient field(3, FeetField);
    E.ProjectCoefficient(field);
    E2 = E;
    E2 *= 2.0;
    const MaxwellFieldParts parts[2] = {{&E, nullptr}, {&E, &E2}};
    HeldEntries held;
    held.builds.emplace("far", FeetBuild(FarFaceWall(0, 0.4, 0.1)));
    const auto &b = held.builds.at("far");
    const auto wall = PrepareMaxwellWall(b.stored, b.sheet, std::vector<double>{0.0});
    REQUIRE(wall.accepted);
    const auto placed = PlaceFeetWall(mesh, held);
    const std::vector<const MaxwellWall *> walls(placed.placements.size(), &wall);
    WalkMesh walk(mesh);
    const auto on = ReadMaxwellFeet(walk, placed.placements, placed.located, held, walls,
                                    parts, FeetOf(mesh, {7}, 0.1));
    const auto off = ReadMaxwellFeet(walk, placed.placements, placed.located, held, walls,
                                     parts, FeetOf(mesh, {}, 0.1));
    const auto thin = ReadMaxwellFeet(walk, placed.placements, placed.located, held, walls,
                                      parts, FeetOf(mesh, {7}, 0.05));
    REQUIRE(on.size() == placed.placements.size());
    double worst = 0.0;
    for (std::size_t p = 0; p < on.size(); p++)
    {
      const auto frame = ComposePlacedFrame(placed.placements[p], {0, 0}, b).value();
      const std::size_t ns = wall.segment_vertex.size();
      REQUIRE(ns == 4);
      CHECK(on[p].off == std::vector<std::uint8_t>(ns, 0));
      CHECK(on[p].off_metal + on[p].beyond_thickness + on[p].untiled == 0);
      CHECK(off[p].off == std::vector<std::uint8_t>(ns, 1));
      CHECK(off[p].off_metal == ns);
      CHECK(thin[p].off == std::vector<std::uint8_t>(ns, 1));
      CHECK(thin[p].beyond_thickness == ns);
      CHECK(thin[p].off_metal == 0);
      for (std::size_t j = 0; j < ns; j++)
      {
        const auto P = PlacedPoint(frame, &b.stored.X[3 * wall.segment_vertex[j]]);
        const auto F = PlacedPoint(frame, &wall.segment_foot[3 * j]);
        const mfem::Vector xp(const_cast<double *>(P.data()), 3),
            xf(const_cast<double *>(F.data()), 3);
        const double want = FeetPotential(xp) - FeetPotential(xf);
        worst = std::max(worst, std::abs(on[p].s[0][j] - want));
        CHECK(on[p].s[1][j] == 0.0);
        CHECK(on[p].s[0][ns + j] == on[p].s[0][j]);
        CHECK(std::abs(on[p].s[1][ns + j] - 2.0 * on[p].s[0][j]) <= 1.0e-15);
        CHECK(off[p].s[0][j] == 0.0);
        CHECK(std::abs(want) > 1.0e-3);
      }
    }
    CHECK(worst <= 1.0e-14);
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      std::printf("IDV2 MX2B FEET (%s sheet, %d ranks): 4 feet read V(contact) - V(foot) "
                  "within %.2e V; off the metal 4 of 4 with no metal; beyond 0.05 um 4 of "
                  "4\n",
                  cracked ? "cracked" : "uncracked", Mpi::Size(MPI_COMM_WORLD), worst);
    }
  }
}

TEST_CASE("IdentificationV2 Maxwell feet: THE SILENT FAULT the thickness protection guards "
          "(MX2b, WM-R5 Q3)",
          "[identificationv2][Serial][Parallel]")
{
  // A facing chip's contact whose foot would land on the near chip's metal across the gap
  // (decision 2492's fault): the wall's group-1 contacts lie on a facing chip's far face at
  // z = 4.7 um, and the wall holds no SHEET vertex of that chip's sheet, so its planes are
  // z0 alone and the core puts their feet on z = 0, 4.7 um down, on the near chip's metal
  // (attribute 7). The guard alone passes them (on metal): the fault, read. With the
  // library's metal thickness (0.1 um) they are no anchor, counted (beyond_thickness 4),
  // not walked; the masked load then refuses the wall NO-SHARED-GROUP (its own runs).
  // Would fail (not planted): the protection's bar on |z| instead of |z - foot|.
  auto serial = FeetBox(4, 40.0, true);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  mfem::ND_FECollection nd(2, 3);
  mfem::ParFiniteElementSpace fes(&mesh, &nd);
  mfem::ParGridFunction E(&fes);
  mfem::VectorFunctionCoefficient field(3, FeetField);
  E.ProjectCoefficient(field);
  const MaxwellFieldParts parts[1] = {{&E, nullptr}};
  HeldEntries held;
  held.builds.emplace("far", FeetBuild(FarFaceWall(4, 1.2, 4.7)));
  const auto &b = held.builds.at("far");
  const auto planes = EntrySheetPlanes(b.stored, b.sheet, 0.0);
  REQUIRE(planes.z == std::vector<double>{0.0});
  const auto wall = PrepareMaxwellWall(b.stored, b.sheet, planes.z);
  REQUIRE(wall.accepted);
  REQUIRE(wall.segment_vertex.size() == 4);
  for (std::size_t j = 0; j < 4; j++)
  {
    CHECK(wall.segment_foot[3 * j + 2] == 0.0);
  }
  const auto placed = PlaceFeetWall(mesh, held);
  const std::vector<const MaxwellWall *> walls(placed.placements.size(), &wall);
  WalkMesh walk(mesh);
  const auto fault = ReadMaxwellFeet(walk, placed.placements, placed.located, held, walls,
                                     parts, FeetOf(mesh, {7}, 10.0));
  const auto kept = ReadMaxwellFeet(walk, placed.placements, placed.located, held, walls,
                                    parts, FeetOf(mesh, {7}, 0.1));
  for (std::size_t p = 0; p < placed.placements.size(); p++)
  {
    CHECK(fault[p].off == std::vector<std::uint8_t>(4, 0));  // read on the near chip
    CHECK(fault[p].off_metal + fault[p].beyond_thickness + fault[p].untiled == 0);
    CHECK(kept[p].off == std::vector<std::uint8_t>(4, 1));
    CHECK(kept[p].beyond_thickness == 4);
    CHECK(kept[p].off_metal + kept[p].untiled == 0);
    std::vector<std::uint8_t> mask(b.stored.group.size(), 0);
    for (std::size_t j = 0; j < 4; j++)
    {
      mask[wall.segment_vertex[j]] = kept[p].off[j];
    }
    const auto masked =
        PrepareMaxwellWall(b.stored, b.sheet, planes.z, kMaxwellAnchor, mask);
    CHECK(masked.refusal.rfind("NO-SHARED-GROUP", 0) == 0);
  }
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    std::printf("IDV2 MX2B THICKNESS PROTECTION (%d ranks): 4 facing-chip contacts with "
                "their feet 4.7 um down on the near chip's metal: read without the "
                "protection, 4 of 4 no anchor with it (NO-SHARED-GROUP)\n",
                Mpi::Size(MPI_COMM_WORLD));
  }
}
