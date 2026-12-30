// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_PARTITION_HPP
#define PALACE_UTILS_PARTITION_HPP

#include <mfem.hpp>

namespace palace::mesh
{

// Find a partition of the elements of a nonconforming mesh over its processes, with few
// faces between processes, and fewer between nodes, where messages take longer: first into
// the nodes, then, on each node, into its processes. node_comm has the processes of a node.
// The target for the largest number of elements on a process is about 1% above the average,
// or a few elements; the smallest number has no bound. Collective. Returns false on every
// process if the mesh has too many elements for the integers of PT-Scotch, or a process
// would have none.
bool PartitionOnNodes(mfem::ParMesh &mesh, MPI_Comm node_comm,
                      mfem::Array<int> &partitioning);

// Rebalance a nonconforming mesh with this partition, or, if there is none, with
// consecutive elements on each process. Collective.
void RebalanceNonconformingMesh(mfem::ParMesh &mesh);

}  // namespace palace::mesh

#endif  // PALACE_UTILS_PARTITION_HPP
