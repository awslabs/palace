// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MESH_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MESH_HPP

#include <cstdint>
#include <map>
#include <string>
#include <mfem.hpp>
#include "models/identificationv2geometry.hpp"
#include "utils/filesystem.hpp"

namespace palace
{

class IoData;

namespace identv2
{

//
// The mesh side of identification v2's edge stage (package P1): it reads the ParMesh and
// the configuration and hands plain arrays to the array core; default compiler flags and
// no tolerance arithmetic of its own (every geometric decision is the array core's).
//

// What one rank sends to the root (design note 1.1): every LOCAL boundary triangle (its
// corners partition-free, in Palace's nondimensional coordinates; its attribute; its kind
// bits: metal, port, and truncation = a face with one adjacent element that is no crack
// face; the Domains.Materials index of its two adjacent elements, -1 for none) and every
// local face between elements of two different materials that holds no local boundary
// element (untagged, attribute 0). Quadrilateral faces are not sent: they are counted, as
// metal, port or truncation faces or as other faces. Collective (neighbour data).
struct LocalTrianglePack
{
  BoundaryTriangles triangles;
  std::int64_t quadrilateral_boundary = 0, quadrilateral_other = 0;
};
LocalTrianglePack PackLocalTriangles(const IoData &iodata, const mfem::ParMesh &mesh);

// X of tol_G1 and of the exact filter (SPEC S1.7; ruling P1-R2): the largest absolute
// coordinate over every vertex and every high-order node of the whole mesh, every
// component, by one reduction (0 on a rank without a vertex). Read partition-free.
double GlobalCoordinateExtent(const mfem::ParMesh &mesh);

// THE EDGE STAGE ASSEMBLED ON THE ROOT (design note 3.1; ruling P1-R3): X, the pack, the
// gather of every rank's triangles to the root and there the array core and the chain
// builder at R. Callable on any mesh (a refined one too). Every rank
// calls every collective in one order, whatever its own size; the root alone holds the
// classification, the other ranks keep only the global counts.
struct EdgeStageResult
{
  double X = 0.0, R = 0.0;
  // Global counts: the triangles gathered and their bytes (summed over the ranks), and the
  // quadrilateral faces left out.
  std::int64_t triangles = 0, gathered_bytes = 0, quadrilateral_boundary = 0,
               quadrilateral_other = 0;
  // The root's current resident memory before the stage, and THE PROCESS HIGH-WATER MARK of
  // its resident memory (ru_maxrss) before and after the stage (bytes; 0 on the other
  // ranks). The mark is the process's, not the stage's: where it rises during the stage
  // (after > before) the stage set it, and the stage's own peak is the after value. It is
  // not reset for the stage, since the run's peak-memory reports read the same mark.
  long root_memory_before = 0, root_high_water_before = 0, root_high_water_after = 0;
  EdgeClassification classification;
  ChainSet chains;
  // THE ONE GATHER of the boundary triangles, kept on the root for package P3b's wall faces
  // (ruling P3B-R38 (2): the one output P3b adds to this stage); the seam releases it after
  // them. Empty on the other ranks.
  BoundaryTriangles gathered;
  // The mesh file's coordinate digits and largest absolute coordinate (mesh::Load's two
  // numbers), by MAX over the processes: the load line's input (SPEC S1.10 (1)).
  int file_digits = 0;
  double file_max_abs = 0.0;
};
EdgeStageResult RunEdgeStage(const IoData &iodata, const mfem::ParMesh &mesh, double R);

// The coordinate-quantum line (SPEC S1.10 (1); design note 5.1): q = 10^(floor(log10 vmax)
// - d + 1) of the file's digits d and largest coordinate vmax (0 without one) against the
// filter's tolerance in the file's units.
std::string CoordinateQuantumLine(int digits, double max_abs, double tolerance);

// THE NAMED STOPS of version 2 with the switch on (design note 1.1, 1.6, 2.3), each on
// every process alike (its argument is a global quantity): P1-R15 refuses a periodic mesh
// (its nodes a discontinuous space: the corner positions of its boundary faces are those of
// the identified copies); P1-R7 refuses a mesh whose metal, port or truncation boundary
// holds quadrilateral faces (the identification of record stays for both); P1-R8 stops
// where the crack displacement bound reaches tol_G1 / 4 (the faces of a cracked sheet would
// not weld); P1-R1 stops on a raw chain node where the metal's side flips (a choice that
// would follow the numbering).
void StopOnPeriodicMesh(bool discontinuous_nodes);
void StopOnQuadrilateralFaces(std::int64_t faces);
void StopOnCrackDisplacement(double displacement, double tolerance);
void StopOnMetalSideNodes(std::int64_t nodes);

// THE DUMP FOR THE BRIDGE (design note 7; the root's stage): every file of one pass's dump
// by name with its bytes: DumpArrays's arrays as NumPy .npy files; perimeter.json, the
// perimeter table (lengths in mesh units, x length_scale) and its rows that do not depend
// on the partition; lines.json, the numbers of the two load-time lines; stage.json, what
// depends on the rank count and partition (the triangles and bytes gathered, the copies
// dropped, the ranks, the root's memory, the seconds). Every file but stage.json has the
// same bytes at every rank count, partition and numbering.
std::map<std::string, std::string> EdgeStageDumpFiles(const EdgeStageResult &stage,
                                                      double length_scale, int ranks,
                                                      double seconds);
// Write the files into dir on this process (not collective).
void WriteEdgeStageDump(const fs::path &dir,
                        const std::map<std::string, std::string> &files);

}  // namespace identv2

}  // namespace palace

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MESH_HPP
