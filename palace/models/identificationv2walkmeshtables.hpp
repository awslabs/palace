// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_WALK_MESH_TABLES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_WALK_MESH_TABLES_HPP

#include <array>
#include <cstdint>
#include <map>
#include <vector>
#include <mpi.h>
#include "models/identificationv2walk.hpp"

namespace mfem
{

class ParMesh;

}  // namespace mfem

namespace palace::identv2
{

//
// THE WALK'S MESH TABLES AND ITS EXCHANGE (identificationv2walkmesh.cpp), shared by the
// ruled projection form's walk of placed triangles (commit p7-4b) and the 1D walk of the
// sections' placed walls (commit p7-5, identificationv2stationwalk.cpp). Moved unchanged
// out of the walk unit's anonymous namespace; not part of Palace's interface.
//

// One all-to-all of double records: `to[r]` goes to rank r (each freed once packed);
// returns what each rank sent here.
std::vector<std::vector<double>> Exchange(std::vector<std::vector<double>> to,
                                          MPI_Comm comm);

// A face neighbour of a local cell: a local cell or a ghost cell (MFEM's face-neighbour
// numbering).
struct Neighbour
{
  bool ghost = false;
  int index = -1;
};

// THE MESH'S TABLES FOR THE WALK (per mesh; design note 19.4 (2), 19.8 (2), (7)): the
// lattice of the domain's box over every rank; per local cell its box, its face neighbours
// (conforming local or shared, nonconforming slave -> master and master -> slaves), its
// boundary faces (the domain's wall or a crack side: no neighbour) and, for a slave face,
// its master face on the lattice; per ghost cell its box, rank and position in that rank's
// face-neighbour list for this one.
class WalkMesh
{
public:
  explicit WalkMesh(mfem::ParMesh &mesh);
  mfem::ParMesh &mesh;
  Lattice lattice;
  std::vector<Point3> low, high, ghost_low, ghost_high;
  std::vector<std::array<Point3, 4>> ghost_corners;  // FaceNeighbourCorners
  std::vector<int> ghost_rank, ghost_slot, offsets;
  std::vector<Neighbour> neighbours;   // cell e's: [offsets[e], offsets[e + 1])
  std::vector<std::uint8_t> boundary;  // per cell, bit k: face k (opposite corner k)

  // The cell of the exact test (made on first use), the cell's key (its corners' sum on the
  // lattice), a boundary face's vertices in canonical order, the local cell of a ghost
  // position another rank names.
  const LatticeCell &Cell(int e);
  Lattice3 CellKey(int e) const;
  std::array<Point3, 3> CanonicalVertices(int e, int k) const;
  int LocalCellOf(int rank, int slot) const;
  // This rank's tables' bytes as their vectors' sizes (a memory count, log only).
  double HeldBytes() const
  {
    const auto b = [](const auto &v)
    { return static_cast<double>(v.size() * sizeof(v[0])); };
    return b(low) + b(high) + b(ghost_low) + b(ghost_high) + b(ghost_corners) +
           b(ghost_rank) + b(ghost_slot) + b(offsets) + b(neighbours) + b(boundary) +
           b(cells) + static_cast<double>(made.size() / 8) + b(master_of) + b(masters);
  }

private:
  std::vector<LatticeCell> cells;
  std::vector<bool> made;
  std::vector<std::array<int, 4>> master_of;  // per cell and face: its master's index, -1
  std::vector<LatticeFace> masters;
  std::map<int, int> group_of_rank;
  Lattice3 Corner(int v) const { return lattice.Quantise(Vertex(v)); }
  Point3 Vertex(int v) const;
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_WALK_MESH_TABLES_HPP
