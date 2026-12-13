// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The root-only form of the boundary edge extraction (mesh::GetBoundaryElementEdgeSegments
// and mesh::GetBoundaryEdgeSegments with root_only): the root's list is the replicated
// list element for element (the same bits, the same order); every other rank holds none.

#include <cstring>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "utils/communication.hpp"
#include "utils/geodata.hpp"

namespace palace
{

namespace
{

bool SameBits(const std::vector<mesh::BoundaryEdgeSegment> &a,
              const std::vector<mesh::BoundaryEdgeSegment> &b)
{
  if (a.size() != b.size())
  {
    return false;
  }
  for (std::size_t i = 0; i < a.size(); i++)
  {
    if (std::memcmp(a[i].p0.data(), b[i].p0.data(), sizeof(a[i].p0)) != 0 ||
        std::memcmp(a[i].p1.data(), b[i].p1.data(), sizeof(a[i].p1)) != 0)
    {
      return false;
    }
  }
  return true;
}

// The root's list against the replicated one (an empty one too: a closed surface has no
// perimeter); on another rank nothing is held (a count).
void CheckRootOnly(const mfem::ParMesh &mesh,
                   const std::vector<mesh::BoundaryEdgeSegment> &replicated,
                   const std::vector<mesh::BoundaryEdgeSegment> &root_only)
{
  if (Mpi::Root(mesh.GetComm()))
  {
    CHECK(SameBits(replicated, root_only));
  }
  else
  {
    CHECK(root_only.size() == 0);
    CHECK(root_only.capacity() == 0);
  }
}

}  // namespace

TEST_CASE("RootOnlyBoundaryEdgeSegmentsAreTheReplicatedLists", "[geodata][Parallel]")
{
  // A straight-sided tetrahedral box (six exterior attributes), sheared so that its face
  // edges are not aligned with the axes.
  auto serial =
      mfem::Mesh::MakeCartesian3D(4, 3, 2, mfem::Element::TETRAHEDRON, 2.0, 1.5, 0.7);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    x[0] += 0.05 * x[1] * x[2];
  }
  mfem::ParMesh mesh(Mpi::World(), serial);
  const int max_attr = mesh.bdr_attributes.Max();
  for (const std::vector<int> &attributes :
       {std::vector<int>{1}, std::vector<int>{2, 5}, std::vector<int>{1, 2, 3, 4, 5, 6}})
  {
    const auto marker = mesh::AttrToMarker(max_attr, attributes);
    for (const bool exterior_only : {false, true})
    {
      CheckRootOnly(
          mesh, mesh::GetBoundaryElementEdgeSegments(mesh, marker, exterior_only),
          mesh::GetBoundaryElementEdgeSegments(mesh, marker, exterior_only, true));
    }
    CheckRootOnly(mesh, mesh::GetBoundaryEdgeSegments(mesh, marker),
                  mesh::GetBoundaryEdgeSegments(mesh, marker, true));
  }
}

TEST_CASE("RootOnlyBoundaryEdgeSegmentsInTwoDimensions", "[geodata][Parallel]")
{
  auto serial = mfem::Mesh::MakeCartesian2D(5, 3, mfem::Element::TRIANGLE, false, 2.0, 1.0);
  mfem::ParMesh mesh(Mpi::World(), serial);
  const auto marker = mesh::AttrToMarker(mesh.bdr_attributes.Max(), std::vector<int>{1, 3});
  CheckRootOnly(mesh, mesh::GetBoundaryElementEdgeSegments(mesh, marker),
                mesh::GetBoundaryElementEdgeSegments(mesh, marker, false, true));
  CheckRootOnly(mesh, mesh::GetBoundaryEdgeSegments(mesh, marker),
                mesh::GetBoundaryEdgeSegments(mesh, marker, true));
}

}  // namespace palace
