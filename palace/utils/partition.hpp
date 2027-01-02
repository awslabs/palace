// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_PARTITION_HPP
#define PALACE_UTILS_PARTITION_HPP

#include <mfem.hpp>

namespace palace::mesh
{

// The process of each element of a mesh, with few faces between processes, and fewer
// between nodes, where messages take longer: PT-Scotch partitions the mesh into the nodes,
// then the elements of each node into its processes. If it fails, each process gets
// consecutive elements. The mesh is a parallel mesh, or a serial mesh on the root (nullptr
// on the other processes). Collective.
mfem::Array<int> GetMeshPartitioning(MPI_Comm comm, mfem::Mesh *mesh);

// The PT-Scotch partition for given nodes: node_comm has the processes of a node. A serial
// mesh is empty on the other processes. The target for the largest number of elements on a
// process is about 1% above the average, or a few elements; the smallest number has no
// bound. Collective. Returns false on every process if PT-Scotch fails, the mesh has too
// many elements for its integers, or a process would have none.
bool PartitionOnNodes(MPI_Comm comm, MPI_Comm node_comm, mfem::Mesh &mesh,
                      mfem::Array<int> &partitioning);

}  // namespace palace::mesh

#endif  // PALACE_UTILS_PARTITION_HPP
