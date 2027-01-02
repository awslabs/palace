// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "geodata.hpp"
#include "geodata_impl.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <Eigen/Dense>
#include <fmt/ranges.h>
#include "fem/coefficient.hpp"
#include "fem/interpolator.hpp"
#include "utils/communication.hpp"
#include "utils/diagnostic.hpp"
#include "utils/filesystem.hpp"
#include "utils/meshio.hpp"
#include "utils/ncmeshio.hpp"
#include "utils/nodalfields.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/partition.hpp"
#include "utils/prettyprint.hpp"
#include "utils/timer.hpp"
#include "utils/units.hpp"

namespace palace
{

namespace
{

// Floating point precision for mesh IO. This precision is important, make sure nothing is
// lost!
constexpr auto MSH_FLT_PRECISION = std::numeric_limits<double>::max_digits10;

// Meshes saved to the output directory are gzip-compressed when MFEM is built with zlib,
// and written uncompressed otherwise. MFEM detects gzip from the file's magic bytes on
// read, so a saved mesh reads back as an input mesh regardless of its name.
#if defined(MFEM_USE_ZLIB)
constexpr bool COMPRESS_SAVED_MESH = true;
#else
constexpr bool COMPRESS_SAVED_MESH = false;
#endif

// The path of a mesh saved to the output directory: the input mesh name with the given
// suffix, and the ".meshgz" extension when compressed, or ".mesh" otherwise.
fs::path SavedMeshPath(const IoData &, std::string_view = {});

// Write the mesh of the root process of the communicator to a file as a serial mesh: a
// parallel mesh must have all of its elements on the root. Collective.
void WriteSerialMesh(const fs::path &, MPI_Comm, const mfem::Mesh &);

// Load the serial mesh from disk.
std::unique_ptr<mfem::Mesh> LoadMesh(const std::string &, bool,
                                     const config::BoundaryData &);

// Read a serial mesh from a stream like the mfem::Mesh stream constructor, but removing the
// boundary elements which are not faces of any element of the mesh.
std::unique_ptr<mfem::Mesh> ReadMeshStream(std::istream &, bool, bool, bool);

// Clean the provided serial mesh by removing unused domain and boundary elements.
void CleanMesh(std::unique_ptr<mfem::Mesh> &, const std::vector<int> &,
               mesh::NodalFields * = nullptr);

// Add the elements extruded by mesh::ExtrudePML to the materials of the elements below
// them, and the back of the layer to the PEC boundaries unless it has another boundary
// condition. Optionally broadcasts the results of the extrusion from the root process
// first.
void ApplyPMLExtrusion(IoData &, MPI_Comm = MPI_COMM_NULL);

// Create a new mesh by splitting all elements of the mesh into simplices or hexes
// (using tet-to-hex). Optionally preserves curvature of the original mesh by interpolating
// the high-order nodes with GSLIB.
void SplitMeshElements(std::unique_ptr<mfem::Mesh> &, bool, bool,
                       mesh::NodalFields * = nullptr);

// Optionally reorder mesh elements based on MFEM's internal reordering tools for improved
// cache usage.
void ReorderMeshElements(mfem::Mesh &, bool = true, mesh::NodalFields * = nullptr);

// Check that mesh boundary conditions are given for external boundaries.
std::unordered_map<int, int> CheckMesh(const mfem::Mesh &, const config::BoundaryData &);

// Adding boundary elements for material interfaces and exterior boundaries, and "crack"
// desired internal boundary elements to disconnect the elements on either side.
int AddInterfaceBdrElements(IoData &, std::unique_ptr<mfem::Mesh> &,
                            std::unordered_map<int, int> &, MPI_Comm comm,
                            mesh::NodalFields * = nullptr);

// Read an element-based mesh partitioning from a file. An invalid file sets the error.
mfem::Array<int> ReadMeshPartitioning(const mfem::Mesh &, int, const std::string &,
                                      std::string &);

// Given a serial mesh on the root processor and element partitioning, create a parallel
// mesh over the given communicator. The serial mesh is destroyed when no longer needed.
std::unique_ptr<mfem::ParMesh> DistributeMesh(MPI_Comm, std::unique_ptr<mfem::Mesh> &,
                                              const int *, const std::string & = "",
                                              mesh::NodalFields * = nullptr);

// The design velocities of the part of each process of a node, sent from the root of the
// node, which holds the serial mesh and its partitioning. Collective on the node.
std::vector<double> ScatterNodeParts(MPI_Comm, MPI_Comm, const mfem::Mesh *, const int *,
                                     mesh::NodalFields &);

// Rebalance a conformal mesh across processor ranks, using the MeshPartitioner. Gathers the
// mesh onto the root rank before scattering the partitioned mesh.
void RebalanceConformalMesh(std::unique_ptr<mfem::ParMesh> &,
                            mesh::NodalFields * = nullptr);

// Apply box/sphere region-based refinement to a serial mesh in-place. For tensor-element
// meshes the refinement is non-conforming and the mesh must already be nonconforming.
// Refinement levels are applied one at a time; at each level every element whose geometry
// intersects at least one active (level-appropriate) refinement region is refined.
void RegionRefine(const config::RefinementData &refinement, mfem::Mesh &mesh,
                  mesh::NodalFields *fields = nullptr);

}  // namespace

namespace mesh
{

namespace
{

// True if the input file requests any h-refinement.
bool UseAmr(const IoData &iodata)
{
  const auto &refinement = iodata.model.refinement;
  if (refinement.max_it > 0)
  {
    return true;
  }
  for (const auto &box : refinement.GetBoxes())
  {
    if (box.ref_levels > 0)
    {
      return true;
    }
  }
  for (const auto &sphere : refinement.GetSpheres())
  {
    if (sphere.ref_levels > 0)
    {
      return true;
    }
  }
  for (const auto &[index, dielectric] : iodata.boundaries.postpro.dielectric)
  {
    (void)index;
    if (dielectric.edge_refinement)
    {
      return true;
    }
  }
  return false;
}

// True if a nonconforming mesh which Palace wrote in parallel is read in parallel (see
// ReadNCMeshCoarse), as its coarse mesh which Partition refines: unless the preprocessing,
// or the partition, would change the mesh otherwise than its coarse mesh.
bool UseNCMeshFile(const IoData &iodata)
{
  const auto &model = iodata.model;
  return !model.remove_curvature && !model.make_simplex && !model.make_hex &&
         model.refinement.ser_uniform_ref_levels == 0 &&
         model.refinement.GetBoxes().empty() && model.refinement.GetSpheres().empty() &&
         iodata.boundaries.periodic.boundary_pairs.empty() && model.partitioning.empty() &&
         iodata.problem.type != ProblemType::BOUNDARYMODE;
}

}  // namespace

std::unique_ptr<mfem::Mesh> Load(IoData &iodata, MPI_Comm comm, bool parallel_nc,
                                 NodalFields *fields)
{
  BlockTimer bt0(Timer::MESH_PREPROCESS);

  // The mesh as read from its file, with the design velocities read onto it before its
  // curvature is removed.
  auto Read = [&]()
  {
    auto mesh = LoadMesh(iodata.model.mesh, iodata.model.remove_curvature && !fields,
                         iodata.boundaries);
    if (fields)
    {
      fields->Read(iodata.sensitivity.velocities, iodata.model.mesh, *mesh);
      if (iodata.model.remove_curvature)
      {
        fields->RemoveCurvature(*mesh);
        mesh->SetCurvature(-1);
      }
    }
    return mesh;
  };

  const auto &refinement = iodata.model.refinement;
  const bool use_amr = UseAmr(iodata);

  // Root loads first so conformality of the input mesh can be factored into the
  // distribution-path decision. Non-conformal AMR on an already-nonconforming mesh
  // forces the byte-string broadcast path, since MFEM's MeshPartitioner doesn't accept
  // nonconforming meshes.
  std::unique_ptr<mfem::Mesh> smesh;
  bool use_mesh_partitioner = !use_amr || !refinement.nonconformal;
  {
    // The coarse mesh of a mesh read in parallel, on every process, without nodes until
    // Partition refines it.
    BlockTimer bt(Timer::IO);
    std::string coarse;
    iodata.nc_mesh_file = ReadNCMeshCoarse(
        comm, iodata.model.mesh, parallel_nc && UseNCMeshFile(iodata) && !fields, coarse);
    if (iodata.nc_mesh_file)
    {
      constexpr bool generate_edges = false, refine = false, fix_orientation = true;
      std::istringstream fi(coarse);
      smesh = ReadMeshStream(fi, generate_edges, refine, fix_orientation);
      std::tie(iodata.mesh_file_digits, iodata.mesh_file_max_abs) =
          CoordinateDigits(*smesh);
      use_mesh_partitioner = false;
    }
  }
  const bool nc_file = static_cast<bool>(iodata.nc_mesh_file);
  {
    BlockTimer bt(Timer::IO);
    if (Mpi::Root(comm) && !nc_file)
    {
      smesh = Read();
      std::tie(iodata.mesh_file_digits, iodata.mesh_file_max_abs) =
          CoordinateDigits(*smesh);
      use_mesh_partitioner &= smesh->Conforming();
    }
    Mpi::Broadcast(1, &use_mesh_partitioner, 0, comm);
  }

  MPI_Comm node_comm = MPI_COMM_NULL;
  if (!use_mesh_partitioner)
  {
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, Mpi::Rank(comm), MPI_INFO_NULL,
                        &node_comm);
  }
  {
    BlockTimer bt1(Timer::IO);
    if (!use_mesh_partitioner && Mpi::Root(node_comm) && !Mpi::Root(comm) && !nc_file)
    {
      // Only one process per node reads the serial mesh when not using the partitioner.
      smesh = Read();
      std::tie(iodata.mesh_file_digits, iodata.mesh_file_max_abs) =
          CoordinateDigits(*smesh);
      MFEM_VERIFY(!(smesh->Nonconforming() && use_mesh_partitioner),
                  "Cannot use mesh partitioner on a nonconforming mesh!");
    }
    Mpi::Barrier(comm);
  }
  if (node_comm != MPI_COMM_NULL)
  {
    MPI_Comm_free(&node_comm);
  }

  if (!smesh)
  {
    return smesh;
  }

  // AMR / element compatibility.
  const auto element_types = CheckElements(*smesh);
  MFEM_VERIFY(!use_amr || iodata.model.make_simplex || !element_types.has_hexahedra ||
                  refinement.nonconformal,
              "If there are tensor elements, AMR must be nonconformal!");
  MFEM_VERIFY(!use_amr || iodata.model.make_simplex || !element_types.has_prisms ||
                  refinement.nonconformal,
              "If there are wedge elements, AMR must be nonconformal!");
  MFEM_VERIFY(!use_amr || iodata.model.make_simplex || !element_types.has_pyramids ||
                  refinement.nonconformal,
              "If there are pyramid elements, AMR must be nonconformal!");
  MFEM_VERIFY(smesh->Conforming() || !use_amr || refinement.nonconformal,
              "The provided mesh is nonconformal, only nonconformal AMR can be performed!");
  MFEM_VERIFY(iodata.boundaries.periodic.boundary_pairs.empty() || !use_amr ||
                  refinement.nonconformal,
              "Conformal mesh refinement is not supported on periodic meshes; set "
              "\"Refinement\"/\"Nonconformal\": true to refine a periodic mesh!");

  // Clean up unused domain elements from the mesh.
  if (iodata.model.clean_unused_elements)
  {
    std::vector<int> attr_list;
    std::merge(iodata.domains.attributes.begin(), iodata.domains.attributes.end(),
               iodata.domains.postpro.attributes.begin(),
               iodata.domains.postpro.attributes.end(), std::back_inserter(attr_list));
    attr_list.erase(std::ranges::unique(attr_list).begin(), attr_list.end());
    CleanMesh(smesh, attr_list, fields);
  }

  // Optionally convert mesh elements to simplices or hexes.
  if (iodata.model.make_simplex || iodata.model.make_hex)
  {
    SplitMeshElements(smesh, iodata.model.make_simplex, iodata.model.make_hex, fields);
  }

  // Optionally reorder elements/vertices by spatial location for cache locality.
  if (iodata.model.reorder_elements)
  {
    ReorderMeshElements(*smesh, true, fields);
  }

  // Serial uniform refinement (seldom used; prefer parallel uniform refinement in
  // RefineMesh).
  {
    int ne = smesh->GetNE();
    for (int l = 0; l < refinement.ser_uniform_ref_levels; l++)
    {
      smesh->UniformRefinement();
      if (fields)
      {
        fields->Update();
      }
    }
    if (refinement.ser_uniform_ref_levels > 0)
    {
      Mpi::Print("Serial uniform mesh refinement levels added {:d} elements (initial = "
                 "{:d}, final = {:d})\n",
                 smesh->GetNE() - ne, ne, smesh->GetNE());
    }
  }

  // Finalize before any further refinement: GeneralRefinement (used by RegionRefine)
  // needs tet refinement flags set, which Finalize(refine=true) provides. Initial
  // orientation was already fixed at load.
  {
    // The marking of a conforming simplex mesh reorders the vertices of its elements.
    constexpr bool refine = true, fix_orientation = false;
    const bool reorder = fields && smesh->Conforming() && (smesh->MeshGenerator() & 1);
    const auto record = reorder ? fields->TakeRecord() : NodalFields::Record{};
    smesh->Finalize(refine, fix_orientation);
    if (reorder)
    {
      fields->Reassign(*smesh, record);
    }
  }

  // Box / sphere region refinement on the serial mesh, before partitioning. Done here
  // (rather than in parallel RefineMesh) so the user-facing 3D box / sphere geometry
  // stays in sync with the mesh the problem actually solves on — BoundaryMode's
  // Preprocess may extract a 2D submesh from this refined 3D mesh. A nonconformal mesh
  // cannot be cracked along interior boundaries: a nonconformal input mesh, for example
  // from a previous adaptive simulation, must already be cracked along the interior
  // boundaries which are to be cracked, and region refinement makes a mesh with
  // hexahedra, prisms, or pyramids nonconformal. Both are an error when interior boundaries
  // are to be cracked, since the cracking is part of the model.
  const bool conforming = smesh->Conforming();
  std::set<int> interior_crack_attrs;
  if (iodata.model.crack_bdr_elements.value_or(true))
  {
    const auto crack_attrs =
        iodata.boundaries.GetMeshCrackAttributes(iodata.model.crack_bdr_elements);
    const int bdr_attr_max = smesh->bdr_attributes.Size() ? smesh->bdr_attributes.Max() : 0;
    const auto crack_marker = mesh::AttrToMarker(bdr_attr_max, crack_attrs, true);
    for (int be = 0; be < smesh->GetNBE(); be++)
    {
      const int attr = smesh->GetBdrAttribute(be);
      int e1, e2;
      smesh->GetFaceElements(smesh->GetBdrElementFaceIndex(be), &e1, &e2);
      if (attr > 0 && attr <= bdr_attr_max && crack_marker[attr - 1] && e1 >= 0 && e2 >= 0)
      {
        interior_crack_attrs.insert(attr);
      }
    }
  }
  // The deprecated global crack key in a surface-response correction run (decision 2379
  // (3); CUT-PLAN step 5a): accepted where the interior metal it cracks is impedance (Ls)
  // sheets (the same mesh as "Crack": true on each of them; its legacy split of the sheet
  // impedance over the two faces is unchanged), refused where it would crack an interior
  // perfect conductor (PEC / Ground, Terminal, PrescribedPotential), which the correction
  // never cracks, unless the developer switch is on.
  if (iodata.model.crack_bdr_elements.value_or(false))
  {
    auto *correction = iodata.solver.electrostatic.response_correction
                           ? &*iodata.solver.electrostatic.response_correction
                           : (iodata.solver.surface_response_correction
                                  ? &*iodata.solver.surface_response_correction
                                  : nullptr);
    std::set<int> conductors;
    if (correction)
    {
      std::set<int> perfect(iodata.boundaries.pec.attributes.begin(),
                            iodata.boundaries.pec.attributes.end());
      for (const auto &[idx, data] : iodata.boundaries.terminal)
      {
        perfect.insert(data.attributes.begin(), data.attributes.end());
      }
      for (const auto &[idx, data] : iodata.boundaries.prescribed_potential)
      {
        perfect.insert(data.attributes.begin(), data.attributes.end());
        perfect.insert(data.terminal_attributes.begin(), data.terminal_attributes.end());
      }
      std::set_intersection(interior_crack_attrs.begin(), interior_crack_attrs.end(),
                            perfect.begin(), perfect.end(),
                            std::inserter(conductors, conductors.begin()));
    }
    MFEM_VERIFY(
        conductors.empty() || correction->developer,
        "config[\"Model\"][\"CrackInternalBoundaryElements\"] = true would crack the "
        "interior perfect-conductor boundaries with attributes "
            << fmt::format("{}", fmt::join(conductors, ", "))
            << " (PEC, Ground, Terminal or PrescribedPotential) in a surface-response "
               "correction run, and the correction does not crack perfect conductors! "
               "Remove the key: an interior Ls sheet is cracked with \"Crack\": true on "
               "its config[\"Boundaries\"][\"Impedance\"] entry (the key stays accepted "
               "where the interior metal it cracks is such sheets); or set "
               "\"Developer\": true in the response-correction block to crack them.");
    if (!conductors.empty())
    {
      const std::string option =
          fmt::format("\"CrackInternalBoundaryElements\": true on the perfect "
                      "conductors {}",
                      fmt::join(conductors, ", "));
      correction->developer_options.push_back(option);
      Mpi::Print("\nDEVELOPER OPTIONS (mesh): {}\n", option);
    }
  }
  MFEM_VERIFY(interior_crack_attrs.empty() || conforming,
              "The nonconformal mesh "
                  << iodata.model.mesh
                  << " is not cracked along the interior boundaries with "
                     "attributes "
                  << fmt::format("{}", fmt::join(interior_crack_attrs, ", "))
                  << " (with \"Crack\": true, or with boundary conditions "
                     "applying to each side separately), and cannot be "
                     "cracked! Use a mesh which is cracked along them, for "
                     "example from a previous adaptive simulation with the "
                     "same boundary conditions.");

  // Warn about interior conductivity boundaries which are uncracked sheets by default, on
  // the conformal input mesh. Only the root rank holds the mesh of the whole run for sure
  // and prints, there is no communication here.
  if (Mpi::Root(comm) && conforming && !iodata.boundaries.conductivity.empty() &&
      !iodata.model.crack_bdr_elements.has_value() &&
      (iodata.problem.type == ProblemType::DRIVEN ||
       iodata.problem.type == ProblemType::EIGENMODE ||
       iodata.problem.type == ProblemType::BOUNDARYMODE))
  {
    const auto attrs =
        GetDefaultConductivitySheetAttributes(*smesh, iodata.boundaries.conductivity);
    if (!attrs.empty())
    {
      Mpi::Print(comm, "\n");
      Mpi::Warning(
          comm,
          "Interior \"Conductivity\" boundaries without \"Crack\" are a single sheet "
          "with the admittance of both conductor faces (\"Crack\": false, the default "
          "since Palace 0.19.0)!\n"
          "A conductor meshed as a dielectric volume enclosed by these boundaries, or "
          "much thicker than the skin depth with current on one face, has a lower "
          "loss than with the cracked mesh of previous versions. Set \"Crack\": true "
          "to model independent conductor faces (previous results), or \"Crack\": "
          "false to keep the sheet model and silence this warning.");
      utils::PrettyPrint(attrs, "Boundary attribute list:", comm);
      Mpi::Print(comm, "\n");
    }
  }

  RegionRefine(refinement, *smesh, fields);
  MFEM_VERIFY(
      interior_crack_attrs.empty() || smesh->Conforming(),
      "Refinement boxes and spheres make a mesh with hexahedra, prisms, or pyramids "
      "nonconformal, which cannot be cracked along the interior boundaries with "
      "attributes "
          << fmt::format("{}", fmt::join(interior_crack_attrs, ", "))
          << " (with \"Crack\": true, or with boundary conditions applying to "
             "each side separately)! Remove the refinement regions, or use a "
             "simplex mesh.");

  // Extrude the PML regions from the refined surface of the mesh, so that they are not
  // refined.
  if (std::ranges::any_of(iodata.domains.pml,
                          [](const auto &pml) { return pml.IsExtruded(); }))
  {
    ExtrudePML(smesh, iodata.domains, iodata.boundaries);
    ApplyPMLExtrusion(iodata);
  }

  // Exterior-boundary check and optional material-interface / crack boundary element
  // insertion. Only meaningful on an initial conformal mesh.
  if (smesh->Conforming())
  {
    auto face_to_be = CheckMesh(*smesh, iodata.boundaries);
    if (iodata.model.crack_bdr_elements.value_or(true) || iodata.model.add_bdr_elements)
    {
      while (AddInterfaceBdrElements(iodata, smesh, face_to_be, comm, fields) != 1)
      {
        // May require multiple calls due to early exit/retry approach.
      }
    }
  }
  else if (conforming)
  {
    Mpi::Warning("Refinement boxes and spheres make the mesh nonconformal, skipping mesh "
                 "modification preprocessing steps!\n\n");
  }
  else
  {
    Mpi::Warning("{} is a nonconformal mesh, assumed from previous AMR iteration.\n"
                 "Skipping mesh modification preprocessing steps!\n\n",
                 iodata.model.mesh);
  }

  return smesh;
}

std::vector<int> GetDefaultConductivitySheetAttributes(
    const mfem::Mesh &mesh, const std::vector<config::ConductivityData> &conductivity)
{
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  if (bdr_attr_max == 0)
  {
    return {};
  }

  // Unmark the attributes of which all boundary elements are interior, as for the interior
  // sheets of SurfaceConductivityOperator.
  mfem::Array<int> marker(bdr_attr_max);
  marker = 1;
  mesh.UnmarkInternalBoundaries(marker, true);
  std::set<int> attrs;
  for (const auto &data : conductivity)
  {
    if (data.crack_given)
    {
      continue;
    }
    for (const int attr : data.attributes)
    {
      if (attr > 0 && attr <= bdr_attr_max && !marker[attr - 1])
      {
        attrs.insert(attr);
      }
    }
  }
  return {attrs.begin(), attrs.end()};
}

std::unique_ptr<mfem::ParMesh> Partition(IoData &iodata, std::unique_ptr<mfem::Mesh> smesh,
                                         MPI_Comm comm, bool try_single_rank_direct,
                                         NodalFields *fields)
{
  BlockTimer bt0(Timer::MESH_PREPROCESS);
  const auto &refinement = iodata.model.refinement;
  const bool use_amr = UseAmr(iodata);

  // Re-derive the distribution-path decision that Load already used. Both halves of the
  // pipeline run on the same iodata + the same initial mesh, so the result is identical.
  bool use_mesh_partitioner = !use_amr || !refinement.nonconformal;
  if (Mpi::Root(comm) && smesh)
  {
    use_mesh_partitioner &= smesh->Conforming();
  }
  Mpi::Broadcast(1, &use_mesh_partitioner, 0, comm);

  // For nonconformal AMR, each loading rank converts its own serial copy to NC here
  // (after Load has done all preprocessing and EnsureNodes), before partitioning. The
  // resulting ParMesh inherits the NC structure with Nodes intact.
  if (use_amr && refinement.nonconformal && smesh)
  {
    // The design velocities are kept: the mesh keeps its numbering, which
    // NCMesh::OnMeshUpdated takes from it.
    smesh->EnsureNCMesh(true);
  }

  // Broadcast cracked boundary attributes from root to all ranks.
  if (iodata.model.crack_bdr_elements.value_or(true) || iodata.model.add_bdr_elements)
  {
    int size = iodata.boundaries.cracked_attributes.size();
    Mpi::Broadcast(1, &size, 0, comm);
    std::vector<int> data;
    if (Mpi::Root(comm))
    {
      data.assign(iodata.boundaries.cracked_attributes.begin(),
                  iodata.boundaries.cracked_attributes.end());
    }
    else
    {
      data.resize(size);
    }
    Mpi::Broadcast(size, data.data(), 0, comm);
    if (!Mpi::Root(comm))
    {
      iodata.boundaries.cracked_attributes.clear();
      iodata.boundaries.cracked_attributes.insert(data.begin(), data.end());
    }
  }
  if (iodata.model.crack_bdr_elements.value_or(false))
  {
    iodata.boundaries.split_impedance_attributes = iodata.boundaries.cracked_attributes;
  }
  ApplyPMLExtrusion(iodata, comm);

  // A mesh read in parallel, from its coarse mesh on every process, with nodes as for a
  // mesh read whole (see LoadMesh); or, if the file does not match, the whole mesh, read as
  // without the parallel read and nondimensionalized as the coarse mesh was.
  const bool read_parallel_nc = static_cast<bool>(iodata.nc_mesh_file);
  std::unique_ptr<mfem::ParMesh> pmesh;
  if (auto nc_file = std::move(iodata.nc_mesh_file))
  {
    pmesh = PartitionNCMeshFile(comm, *nc_file, std::move(smesh),
                                iodata.units.GetMeshLengthRelativeScale());
    nc_file.reset();
    if (pmesh)
    {
      pmesh->EnsureNodes();
    }
    else
    {
      Mpi::Warning(comm,
                   "The mesh \"{}\" cannot be read in parallel, so it is read whole!\n",
                   iodata.model.mesh);
      smesh = Load(iodata, comm, false);
      if (smesh)
      {
        NondimensionalizeMesh(*smesh, iodata.units.GetMeshLengthRelativeScale());
      }
    }
  }

  // The design velocities are distributed with the mesh, read whole for them (see Load).
  if (fields)
  {
    MFEM_VERIFY(!pmesh, "Design velocities need the mesh to be read whole!");
    fields->Broadcast(comm);
  }

  // Partition the serial mesh of the root (other nodes can have copies), or read its
  // partitioning. An invalid partitioning file fails on all processes, since the others
  // wait for their part of the mesh.
  const int size = Mpi::Size(comm);
  mfem::Array<int> partitioning;
  std::string part_error;
  if (!pmesh && iodata.model.partitioning.empty())
  {
    partitioning = GetMeshPartitioning(comm, Mpi::Root(comm) ? smesh.get() : nullptr);
    Mpi::Print("Finished partitioning mesh into {:d} subdomain{}\n", size,
               (size > 1) ? "s" : "");
  }
  else if (!pmesh)
  {
    if (Mpi::Root(comm))
    {
      partitioning =
          ReadMeshPartitioning(*smesh, size, iodata.model.partitioning, part_error);
    }
    bool valid = part_error.empty();
    Mpi::GlobalAnd(1, &valid, comm);
    MFEM_VERIFY(valid, "Invalid mesh partitioning file \""
                           << iodata.model.partitioning << "\""
                           << (part_error.empty() ? "" : " (" + part_error + ")") << "!");
  }

  if (!pmesh && use_mesh_partitioner && try_single_rank_direct && size == 1 &&
      !read_parallel_nc && !use_amr && iodata.model.partitioning.empty() && smesh &&
      smesh->Conforming() && !smesh->NURBSext)
  {
    // The design velocities are taken off the serial mesh, and reassigned at their
    // positions on the nodal space of the parallel mesh.
    const auto record = fields ? fields->TakeRecord() : NodalFields::Record{};
    pmesh = std::make_unique<mfem::ParMesh>(comm, *smesh, partitioning.GetData());
    smesh.reset();
    // Match the stream constructor's refinement marking and attribute lists.
    pmesh->Finalize(/*refine=*/true, /*fix_orientation=*/false);
    pmesh->SetAttributes();
    if (fields)
    {
      fields->Reassign(*pmesh, record);
    }
    if (iodata.problem.verbose > 1)
    {
      Mpi::Print(comm, "Constructed parallel mesh directly on one rank\n");
    }
  }
  else if (!pmesh && use_mesh_partitioner)
  {
    pmesh =
        DistributeMesh(comm, smesh, partitioning.GetData(), iodata.problem.output, fields);
  }
  else if (!pmesh)
  {
    // Send the preprocessed serial mesh and partitioning as a byte string. The
    // serialized mesh can exceed INT_MAX bytes for large meshes, so use a 64-bit
    // length and a chunked broadcast.
    MPI_Comm node_comm;
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, Mpi::Rank(comm), MPI_INFO_NULL,
                        &node_comm);
    constexpr bool generate_edges = false, refine = true, fix_orientation = false;
    int ne = partitioning.Size();  // Only the root has the partitioning
    Mpi::Broadcast(1, &ne, 0, comm);
    partitioning.SetSize(ne);
    Mpi::Broadcast(ne, partitioning.GetData(), 0, comm);
    std::vector<double> part_fields;
    if (fields)
    {
      part_fields =
          ScatterNodeParts(comm, node_comm, smesh.get(), partitioning.GetData(), *fields);
    }
    std::string so;
    std::int64_t slen = 0;
    if (smesh)
    {
      std::ostringstream fo(std::stringstream::out);
      fo << std::scientific;
      fo.precision(MSH_FLT_PRECISION);
      smesh->Print(fo);
      smesh.reset();  // Root process needs to rebuild the mesh to ensure consistency
                      // with the saved serial mesh (refinement marking, for example)
      so = fo.str();
      slen = static_cast<std::int64_t>(so.size());
    }
    Mpi::Broadcast(1, &slen, 0, node_comm);
    if (so.empty())
    {
      so.resize(slen);
    }
    Mpi::BroadcastLarge(slen, so.data(), 0, node_comm);
    {
      std::istringstream fi(so);
      smesh = std::make_unique<mfem::Mesh>(fi, generate_edges, refine, fix_orientation);
      so.clear();
    }
    // !use_mesh_partitioner implies use_amr && nonconformal. EnsureNCMesh has already
    // been called on each loading rank's serial copy above; the rebuilt mesh below
    // needs the same treatment.
    if (refinement.nonconformal && use_amr)
    {
      smesh->EnsureNCMesh(true);
    }
    MPI_Comm_free(&node_comm);
    pmesh = std::make_unique<mfem::ParMesh>(comm, *smesh, partitioning.GetData());
    if (fields)
    {
      fields->SetPart(*pmesh, part_fields);
    }
    smesh.reset();
  }

  return pmesh;
}

std::unique_ptr<mfem::ParMesh> ReadMesh(IoData &iodata, MPI_Comm comm, NodalFields *fields)
{
  return Partition(iodata, Load(iodata, comm, true, fields), comm, false, fields);
}

double ComputeReferenceLength(const std::unique_ptr<mfem::Mesh> &mesh, MPI_Comm comm)
{
  double Lc_local = 0.0;
  if (mesh)
  {
    mfem::Vector bbmin, bbmax;
    mesh->GetBoundingBox(bbmin, bbmax);
    bbmax -= bbmin;
    Lc_local = *std::ranges::max_element(bbmax);
  }
  Mpi::GlobalMax(1, &Lc_local, comm);
  return Lc_local;
}

void RefineMesh(const IoData &iodata, std::vector<std::unique_ptr<mfem::ParMesh>> &mesh,
                NodalFields *fields)
{
  // The design velocities follow the finest mesh, reassigned where its vertices are
  // reordered.
  auto Reorder = [fields](mfem::ParMesh &pmesh, const auto &change)
  {
    const auto record = fields ? fields->TakeRecord() : NodalFields::Record{};
    change(pmesh);
    if (fields)
    {
      fields->Reassign(pmesh, record);
    }
  };

  // Parallel uniform refinement only. Box / sphere region refinement happens in Load.
  MFEM_VERIFY(mesh.size() == 1,
              "Input mesh vector before refinement has more than a single mesh!");
  int uniform_ref_levels = iodata.model.refinement.uniform_ref_levels;
  if (iodata.solver.linear.mg_use_mesh && iodata.solver.linear.mg_max_levels > 1)
  {
    mesh.reserve(1 + uniform_ref_levels);
  }

  // Prior to MFEM's PR #1046, the tetrahedral mesh required reorientation after all mesh
  // refinement in order to define higher-order Nedelec spaces on it. This is technically
  // not required after MFEM's PR #1046, but in case you want to be absolutely sure, we
  // reorient only the coarse mesh so that the refinements are still true refinements of
  // the original mesh (required for geometric multigrid). Otherwise, it happens after
  // refinement.
  if (iodata.model.reorient_tet_mesh && mesh.capacity() > 1)
  {
    PalacePragmaDiagnosticPush
    PalacePragmaDiagnosticDisableDeprecated
    Reorder(*mesh[0], [](mfem::ParMesh &pmesh) { pmesh.ReorientTetMesh(); });
    PalacePragmaDiagnosticPop
  }

  // Uniformly refine the mesh further in parallel, saving the level meshes for geometric
  // coarsening later on if desired.
  for (int l = 0; l < uniform_ref_levels; l++)
  {
    if (mesh.capacity() > 1)
    {
      mesh.emplace_back(std::make_unique<mfem::ParMesh>(*mesh.back()));
      if (fields)
      {
        fields->Copy(*mesh.back());
      }
    }
    mesh.back()->UniformRefinement();
    if (fields)
    {
      fields->Update();
    }
  }

  // Simplex meshes need to be re-finalized in order to use local refinement (see
  // the docstring for mfem::Mesh::UniformRefinement).
  const auto element_types = mesh::CheckElements(*mesh.back());
  if (element_types.has_simplices && uniform_ref_levels > 0 && UseAmr(iodata))
  {
    constexpr bool refine = true, fix_orientation = false;
    Mpi::Print("\nFlattening mesh sequence:\n Local mesh refinement will start from the "
               "final uniformly-refined mesh\n");
    mesh.erase(mesh.begin(), mesh.end() - 1);
    Reorder(*mesh.back(),
            [&](mfem::ParMesh &pmesh) { pmesh.Finalize(refine, fix_orientation); });
  }

  // Prior to MFEM's PR #1046, the tetrahedral mesh required reorientation after all mesh
  // refinement in order to define higher-order Nedelec spaces on it. This is technically
  // not required after MFEM's PR #1046, but in case you want to be absolutely sure, we
  // reorient only the mesh after refinement if there is a single mesh (doesn't work with
  // h-refinement geometric multigrid).
  if (iodata.model.reorient_tet_mesh && mesh.capacity() == 1)
  {
    PalacePragmaDiagnosticPush
    PalacePragmaDiagnosticDisableDeprecated
    Reorder(*mesh[0], [](mfem::ParMesh &pmesh) { pmesh.ReorientTetMesh(); });
    PalacePragmaDiagnosticPop
  }

  // Print some mesh information.
  PrintMeshInfo(*mesh[0], iodata, /*full=*/true, (mesh.size() > 1) ? "Coarse " : "");
  if (mesh.size() > 1)
  {
    PrintMeshInfo(*mesh.back(), iodata, /*full=*/false, "Refined ");
  }
}

void PrintMeshInfo(mfem::ParMesh &mesh, const IoData &iodata, bool full,
                   const std::string &prefix)
{
  if (full)
  {
    mfem::Vector bbmin, bbmax;
    GetAxisAlignedBoundingBox(mesh, bbmin, bbmax);
    const double Lc = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    Mpi::Print(mesh.GetComm(), "\nMesh curvature order: {}\nMesh bounding box:\n",
               mesh.GetNodes()
                   ? std::to_string(mesh.GetNodes()->FESpace()->GetMaxElementOrder())
                   : "None");
    if (mesh.SpaceDimension() == 3)
    {
      Mpi::Print(mesh.GetComm(),
                 " (Xmin, Ymin, Zmin) = ({:+.3e}, {:+.3e}, {:+.3e}) m\n"
                 " (Xmax, Ymax, Zmax) = ({:+.3e}, {:+.3e}, {:+.3e}) m\n",
                 bbmin[0] * Lc, bbmin[1] * Lc, bbmin[2] * Lc, bbmax[0] * Lc, bbmax[1] * Lc,
                 bbmax[2] * Lc);
    }
    else
    {
      Mpi::Print(mesh.GetComm(),
                 " (Xmin, Ymin) = ({:+.3e}, {:+.3e}) m\n"
                 " (Xmax, Ymax) = ({:+.3e}, {:+.3e}) m\n",
                 bbmin[0] * Lc, bbmin[1] * Lc, bbmax[0] * Lc, bbmax[1] * Lc);
    }
  }
  if (iodata.problem.verbose <= 0)
  {
    Mpi::Print(mesh.GetComm(), "\n{}Mesh elements: {}\n", prefix, mesh.GetGlobalNE());
    return;
  }
  Mpi::Print(mesh.GetComm(), "\n{}", prefix);
  mesh.PrintInfo();
}

mfem::Mesh MeshTetToHex(const mfem::Mesh &orig_mesh)
{
  // Courtesy of https://gist.github.com/pazner/e9376f77055c0918d7c43e034e9e5888, only
  // supports tetrahedral elements for now. Eventually should be expanded to support prism
  // and pyramid elements but this mixed mesh support requires a bit more work.
  MFEM_VERIFY(orig_mesh.Dimension() == 3, "Tet-to-hex conversion only supports 3D meshes!");
  {
    // This checks the local mesh on each process, but the assertion failing on any single
    // process will terminate the program.
    mfem::Array<mfem::Geometry::Type> geoms;
    orig_mesh.GetGeometries(3, geoms);
    MFEM_VERIFY(geoms.Size() == 1 && geoms[0] == mfem::Geometry::TETRAHEDRON,
                "Tet-to-hex conversion only works for pure tetrahedral meshes!");
  }

  // Add new vertices in every edge, face, and volume. Each tet is subdivided into 4 hexes,
  // and each triangular face subdivided into 3 quads.
  const int nv_tet = orig_mesh.GetNV();
  const int nedge_tet = orig_mesh.GetNEdges();
  const int nface_tet = orig_mesh.GetNFaces();
  const int ne_tet = orig_mesh.GetNE();
  const int nbe_tet = orig_mesh.GetNBE();
  const int nv = nv_tet + nedge_tet + nface_tet + ne_tet;
  const int ne = 4 * ne_tet;    // 4 hex per tet
  const int nbe = 3 * nbe_tet;  // 3 square per tri
  mfem::Mesh hex_mesh(orig_mesh.Dimension(), nv, ne, nbe, orig_mesh.SpaceDimension());

  // Add original vertices.
  for (int v = 0; v < nv_tet; v++)
  {
    hex_mesh.AddVertex(orig_mesh.GetVertex(v));
  }

  // Add midpoints of edges, faces, and elements.
  auto AddCentroid = [&orig_mesh, &hex_mesh](const int *verts, int nv)
  {
    double coord[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < nv; i++)
    {
      for (int d = 0; d < orig_mesh.SpaceDimension(); d++)
      {
        coord[d] += orig_mesh.GetVertex(verts[i])[d] / nv;
      }
    }
    hex_mesh.AddVertex(coord);
  };
  {
    mfem::Array<int> verts;
    for (int e = 0; e < nedge_tet; ++e)
    {
      orig_mesh.GetEdgeVertices(e, verts);
      AddCentroid(verts.GetData(), verts.Size());
    }
  }
  for (int f = 0; f < nface_tet; ++f)
  {
    AddCentroid(orig_mesh.GetFace(f)->GetVertices(), orig_mesh.GetFace(f)->GetNVertices());
  }
  for (int e = 0; e < ne_tet; ++e)
  {
    AddCentroid(orig_mesh.GetElement(e)->GetVertices(),
                orig_mesh.GetElement(e)->GetNVertices());
  }

  // Connectivity of tetrahedron vertices to the edges. The vertices of the new mesh are
  // ordered so that the original tet vertices are first, then the vertices splitting each
  // edge, then the vertices at the center of each triangle face, then the center of the
  // tet. Thus the edge/face/element numbers can be used to index into the new array of
  // vertices, and the element local edge/face can be used to extract the global edge/face
  // index, and thus the corresponding vertex.
  constexpr int tet_vertex_edge_map[4 * 3] = {0, 1, 2, 3, 0, 4, 1, 3, 5, 5, 4, 2};
  constexpr int tet_vertex_face_map[4 * 3] = {3, 2, 1, 3, 0, 2, 3, 1, 0, 0, 1, 2};
  constexpr int tri_vertex_edge_map[3 * 2] = {0, 2, 1, 0, 2, 1};

  // Add four hexahedra for each tetrahedron.
  {
    mfem::Array<int> edges, faces, orients;
    for (int e = 0; e < ne_tet; ++e)
    {
      const int *verts = orig_mesh.GetElement(e)->GetVertices();
      orig_mesh.GetElementEdges(e, edges, orients);
      orig_mesh.GetElementFaces(e, faces, orients);

      // One hex for each vertex of the tet.
      for (int i = 0; i < 4; ++i)
      {
        int hex_v[8];
        hex_v[0] = verts[i];
        hex_v[1] = nv_tet + edges[tet_vertex_edge_map[3 * i + 0]];
        hex_v[2] = nv_tet + nedge_tet + faces[tet_vertex_face_map[3 * i + 0]];
        hex_v[3] = nv_tet + edges[tet_vertex_edge_map[3 * i + 1]];
        hex_v[4] = nv_tet + edges[tet_vertex_edge_map[3 * i + 2]];
        hex_v[5] = nv_tet + nedge_tet + faces[tet_vertex_face_map[3 * i + 1]];
        hex_v[6] = nv_tet + nedge_tet + nface_tet + e;
        hex_v[7] = nv_tet + nedge_tet + faces[tet_vertex_face_map[3 * i + 2]];
        hex_mesh.AddHex(hex_v, orig_mesh.GetAttribute(e));
      }
    }
  }

  // Add the boundary elements.
  {
    mfem::Array<int> edges, orients;
    for (int be = 0; be < nbe_tet; ++be)
    {
      int f, o;
      const int *verts = orig_mesh.GetBdrElement(be)->GetVertices();
      orig_mesh.GetBdrElementEdges(be, edges, orients);
      orig_mesh.GetBdrElementFace(be, &f, &o);

      // One quad for each vertex of the tri.
      for (int i = 0; i < 3; ++i)
      {
        int quad_v[4];
        quad_v[0] = verts[i];
        quad_v[1] = nv_tet + edges[tri_vertex_edge_map[2 * i + 0]];
        quad_v[2] = nv_tet + nedge_tet + f;
        quad_v[3] = nv_tet + edges[tri_vertex_edge_map[2 * i + 1]];
        hex_mesh.AddBdrQuad(quad_v, orig_mesh.GetBdrAttribute(be));
      }
    }
  }

  // Finalize the hex mesh topology. The mesh will be marked for refinement later on.
  constexpr bool generate_bdr = false;
  hex_mesh.FinalizeTopology(generate_bdr);

  // All elements have now been added, can construct the higher order field.
  if (orig_mesh.GetNodes())
  {
    hex_mesh.EnsureNodes();
    // Higher order associated to vertices are unchanged, and those for
    // previously existing edges. DOFs associated to new elements need to be set.
    const int sdim = orig_mesh.SpaceDimension();
    auto *orig_fespace = orig_mesh.GetNodes()->FESpace();
    hex_mesh.SetCurvature(orig_fespace->GetMaxElementOrder(), orig_fespace->IsDGSpace(),
                          orig_mesh.SpaceDimension(), orig_fespace->GetOrdering());

    // Need to convert the hexahedra local coordinate system into the parent tetrahedra
    // system. Each hexahedra spans a different set of the tet's reference coordinates. To
    // convert between, define the reference coordinate locations of each of the vertices
    // the hexahedra will use, then perform trilinear interpolation in the reference space.

    auto [vert_loc, edge_loc, face_loc] = []()
    {
      std::array<std::array<double, 3>, 4> vert_loc{};
      vert_loc[0] = {0.0, 0.0, 0.0};
      vert_loc[1] = {1.0, 0.0, 0.0};
      vert_loc[2] = {0.0, 1.0, 0.0};
      vert_loc[3] = {0.0, 0.0, 1.0};
      std::array<std::array<double, 3>, 6> edge_loc{};
      edge_loc[0] = {0.5, 0.0, 0.0};
      edge_loc[1] = {0.0, 0.5, 0.0};
      edge_loc[2] = {0.0, 0.0, 0.5};
      edge_loc[3] = {0.5, 0.5, 0.0};
      edge_loc[4] = {0.5, 0.0, 0.5};
      edge_loc[5] = {0.0, 0.5, 0.5};
      std::array<std::array<double, 3>, 6> face_loc{};
      face_loc[0] = {1.0 / 3, 1.0 / 3, 1.0 / 3};
      face_loc[1] = {0.0, 1.0 / 3, 1.0 / 3};
      face_loc[2] = {1.0 / 3, 0.0, 1.0 / 3};
      face_loc[3] = {1.0 / 3, 1.0 / 3, 0.0};
      return std::make_tuple(vert_loc, edge_loc, face_loc);
    }();
    std::array<double, 3> centroid{{0.25, 0.25, 0.25}};

    // We assume the Nodes field is of a single order, and there is a single tet originally.
    // The nodes within the reference hex and parent tet are always the same, so we use the
    // typical FE. We then exploit the fact the map between reference spaces is always
    // linear, and construct the transformation explicitly.
    const auto *orig_FE = orig_mesh.GetNodes()->FESpace()->GetTypicalFE();
    const auto *child_FE = hex_mesh.GetNodes()->FESpace()->GetTypicalFE();
    // Original shape function (i), at new element nodes (j), for each new element (k).
    mfem::DenseTensor shape(orig_FE->GetDof(), child_FE->GetDof(), 4);
    mfem::Vector col;  // For slicing into matrices within shape
    for (int i = 0; i < 4; i++)
    {
      // Collect the vertices of the new hex within the tet.
      std::array<std::array<double, 3>, 8> hex_verts;
      hex_verts[0] = vert_loc[i];
      hex_verts[1] = edge_loc[tet_vertex_edge_map[3 * i + 0]];
      hex_verts[2] = face_loc[tet_vertex_face_map[3 * i + 0]];
      hex_verts[3] = edge_loc[tet_vertex_edge_map[3 * i + 1]];
      hex_verts[4] = edge_loc[tet_vertex_edge_map[3 * i + 2]];
      hex_verts[5] = face_loc[tet_vertex_face_map[3 * i + 1]];
      hex_verts[6] = centroid;
      hex_verts[7] = face_loc[tet_vertex_face_map[3 * i + 2]];
      for (int j = 0; j < child_FE->GetNodes().Size(); j++)
      {
        const auto &cn = child_FE->GetNodes()[j];
        mfem::IntegrationPoint cn_in_orig;

        // Perform trilinear interpolation from (u,v,w) the unit ref coords in the new hex,
        // and the corresponding nodes in the containing tet.
        // clang-format off
        // x component
        cn_in_orig.x =
          hex_verts[0][0] * (1-cn.x) * (1-cn.y) * (1-cn.z) +
          hex_verts[1][0] * cn.x     * (1-cn.y) * (1-cn.z) +
          hex_verts[2][0] * cn.x     * cn.y     * (1-cn.z) +
          hex_verts[3][0] * (1-cn.x) * cn.y     * (1-cn.z) +
          hex_verts[4][0] * (1-cn.x) * (1-cn.y) * cn.z     +
          hex_verts[5][0] * cn.x     * (1-cn.y) * cn.z     +
          hex_verts[6][0] * cn.x     * cn.y     * cn.z     +
          hex_verts[7][0] * (1-cn.x) * cn.y     * cn.z;

        // y component
        cn_in_orig.y =
          hex_verts[0][1] * (1-cn.x) * (1-cn.y) * (1-cn.z) +
          hex_verts[1][1] * cn.x     * (1-cn.y) * (1-cn.z) +
          hex_verts[2][1] * cn.x     * cn.y     * (1-cn.z) +
          hex_verts[3][1] * (1-cn.x) * cn.y     * (1-cn.z) +
          hex_verts[4][1] * (1-cn.x) * (1-cn.y) * cn.z     +
          hex_verts[5][1] * cn.x     * (1-cn.y) * cn.z     +
          hex_verts[6][1] * cn.x     * cn.y     * cn.z     +
          hex_verts[7][1] * (1-cn.x) * cn.y     * cn.z;

        // z component
        cn_in_orig.z =
          hex_verts[0][2] * (1-cn.x) * (1-cn.y) * (1-cn.z) +
          hex_verts[1][2] * cn.x     * (1-cn.y) * (1-cn.z) +
          hex_verts[2][2] * cn.x     * cn.y     * (1-cn.z) +
          hex_verts[3][2] * (1-cn.x) * cn.y     * (1-cn.z) +
          hex_verts[4][2] * (1-cn.x) * (1-cn.y) * cn.z     +
          hex_verts[5][2] * cn.x     * (1-cn.y) * cn.z     +
          hex_verts[6][2] * cn.x     * cn.y     * cn.z     +
          hex_verts[7][2] * (1-cn.x) * cn.y     * cn.z;
        // clang-format on
        shape(i).GetColumnReference(j, col);
        orig_FE->CalcShape(cn_in_orig, col);
      }
    }

    // Each submatrix of shape tensor now encodes the reference coordinates of each hex
    // within the containing tet. Extracting the specific element dof values, and applying
    // to the correct shape slice will now give the requisite higher order dofs evaluated at
    // the refined elements nodes.
    mfem::Array<int> hex_dofs;
    mfem::DenseMatrix point_matrix(child_FE->GetDof(), sdim);  // nnode_child x sdim
    mfem::Vector dof_vals(orig_FE->GetDof() * sdim);
    mfem::DenseMatrix dof_vals_mat(dof_vals.GetData(), orig_FE->GetDof(), sdim);
    for (int e = 0; e < ne_tet; ++e)
    {
      // Returns byNODES no matter what, because FiniteElementSpace::GetElementVDofs does.
      // Matches the GetElementVDofs call below, which similarly always uses byNODES.
      orig_mesh.GetNodes()->GetElementDofValues(e, dof_vals);
      for (int i = 0; i < 4; i++)
      {
        // shape(i) : orig_FE->GetDof() x hex_FE->GetDof()
        // dof_vals_mat : orig_FE->GetDof() x sdim
        // point_matrix : child_FE->GetDof() x sdim
        MultAtB(shape(i), dof_vals_mat, point_matrix);
        hex_mesh.GetNodes()->FESpace()->GetElementVDofs(4 * e + i, hex_dofs);
        hex_mesh.GetNodes()->SetSubVector(hex_dofs, point_matrix.GetData());
      }
    }
  }

  return hex_mesh;
}

namespace
{

void ScaleMesh(mfem::Mesh &mesh, double L)
{
  PalacePragmaOmp(parallel for schedule(static))
  for (int i = 0; i < mesh.GetNV(); i++)
  {
    double *v = mesh.GetVertex(i);
    std::transform(v, v + mesh.SpaceDimension(), v, [L](double val) { return val * L; });
  }
  if (auto *pmesh = dynamic_cast<mfem::ParMesh *>(&mesh))
  {
    PalacePragmaOmp(parallel for schedule(static))
    for (int i = 0; i < pmesh->face_nbr_vertices.Size(); i++)
    {
      double *v = pmesh->face_nbr_vertices[i]();
      std::transform(v, v + mesh.SpaceDimension(), v, [L](double val) { return val * L; });
    }
  }
  ScaleNCMeshCoordinates(mesh, L);
  if (mesh.GetNodes())
  {
    *mesh.GetNodes() *= L;
    if (auto *pnodes = dynamic_cast<mfem::ParGridFunction *>(mesh.GetNodes()))
    {
      pnodes->FaceNbrData() *= L;
    }
  }
}

}  // namespace

void DimensionalizeMesh(mfem::Mesh &mesh, double L)
{
  ScaleMesh(mesh, L);
}

void NondimensionalizeMesh(mfem::Mesh &mesh, double L)
{
  ScaleMesh(mesh, 1.0 / L);
}

ScopedDimensionalizeMesh::ScopedDimensionalizeMesh(mfem::Mesh &mesh, double L) : mesh(&mesh)
{
  // Copy everything that ScaleMesh scales, to put it back exactly.
  vertices.SetSize(mesh.GetNV());
  for (int i = 0; i < mesh.GetNV(); i++)
  {
    vertices[i].SetCoords(mesh.SpaceDimension(), mesh.GetVertex(i));
  }
  if (auto *pmesh = dynamic_cast<mfem::ParMesh *>(&mesh))
  {
    pmesh->face_nbr_vertices.Copy(face_nbr_vertices);
  }
  if (const auto *coordinates = GetNCMeshCoordinates(mesh))
  {
    coordinates->Copy(nc_coordinates);
  }
  if (mesh.GetNodes())
  {
    nodes = *mesh.GetNodes();
    if (auto *pnodes = dynamic_cast<mfem::ParGridFunction *>(mesh.GetNodes()))
    {
      face_nbr_nodes = pnodes->FaceNbrData();
    }
  }
  ScaleMesh(mesh, L);
}

void ScopedDimensionalizeMesh::Restore()
{
  if (!mesh)
  {
    return;
  }
  MFEM_VERIFY(vertices.Size() == mesh->GetNV(),
              "The mesh changed while ScopedDimensionalizeMesh scaled it!");
  for (int i = 0; i < mesh->GetNV(); i++)
  {
    std::copy_n(vertices[i](), mesh->SpaceDimension(), mesh->GetVertex(i));
  }
  if (auto *pmesh = dynamic_cast<mfem::ParMesh *>(mesh))
  {
    MFEM_VERIFY(face_nbr_vertices.Size() == pmesh->face_nbr_vertices.Size(),
                "The mesh changed while ScopedDimensionalizeMesh scaled it!");
    face_nbr_vertices.Copy(pmesh->face_nbr_vertices);
  }
  if (auto *coordinates = GetNCMeshCoordinates(*mesh))
  {
    MFEM_VERIFY(nc_coordinates.Size() == coordinates->Size(),
                "The mesh changed while ScopedDimensionalizeMesh scaled it!");
    nc_coordinates.Copy(*coordinates);
  }
  if (mesh->GetNodes())
  {
    MFEM_VERIFY(nodes.Size() == mesh->GetNodes()->Size(),
                "The mesh changed while ScopedDimensionalizeMesh scaled it!");
    *mesh->GetNodes() = nodes;
    if (auto *pnodes = dynamic_cast<mfem::ParGridFunction *>(mesh->GetNodes()))
    {
      pnodes->FaceNbrData() = face_nbr_nodes;
    }
  }
  mesh = nullptr;
}

void Nondimensionalize(const Units &units, mfem::Mesh &mesh)
{
  NondimensionalizeMesh(mesh, units.GetMeshLengthRelativeScale());
}

std::vector<mfem::Geometry::Type> ElementTypeInfo::GetGeomTypes(int dim) const
{
  std::vector<mfem::Geometry::Type> geom_types;
  if (dim == 2)
  {
    if (has_simplices)
    {
      geom_types.push_back(mfem::Geometry::TRIANGLE);
    }
    if (has_hexahedra)
    {
      geom_types.push_back(mfem::Geometry::SQUARE);
    }
  }
  else
  {
    if (has_simplices)
    {
      geom_types.push_back(mfem::Geometry::TETRAHEDRON);
    }
    if (has_hexahedra)
    {
      geom_types.push_back(mfem::Geometry::CUBE);
    }
    if (has_prisms)
    {
      geom_types.push_back(mfem::Geometry::PRISM);
    }
    if (has_pyramids)
    {
      geom_types.push_back(mfem::Geometry::PYRAMID);
    }
  }
  return geom_types;
}

ElementTypeInfo CheckElements(const mfem::Mesh &mesh)
{
  // MeshGenerator is reduced over the communicator. This checks for geometries on any
  // processor.
  auto meshgen = mesh.MeshGenerator();
  return {bool(meshgen & 1), bool(meshgen & 2), bool(meshgen & 4), bool(meshgen & 8)};
}

bool CheckRefinementFlags(const mfem::Mesh &mesh)
{
  bool marked = true;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    const mfem::Element *el = mesh.GetElement(e);
    const int geom = el->GetGeometryType();
    if (geom == mfem::Geometry::TETRAHEDRON)
    {
      const mfem::Tetrahedron *tet = static_cast<const mfem::Tetrahedron *>(el);
      if (tet->GetRefinementFlag() == 0)
      {
        marked = false;
        break;
      }
    }
  }
  if (const auto *pmesh = dynamic_cast<const mfem::ParMesh *>(&mesh))
  {
    Mpi::GlobalAnd(1, &marked, pmesh->GetComm());
  }
  return marked;
}

int GetMaxBdrAttribute(const mfem::ParMesh &mesh)
{
  int bdr_attr_max = 0;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    bdr_attr_max = std::max(bdr_attr_max, mesh.GetBdrAttribute(be));
  }
  Mpi::GlobalMax(1, &bdr_attr_max, mesh.GetComm());
  return bdr_attr_max;
}

void AttrToMarker(int max_attr, const int *attr_list, int attr_list_size,
                  mfem::Array<int> &marker, bool skip_invalid)
{
  MFEM_VERIFY(skip_invalid || attr_list_size == 0 ||
                  *std::max_element(attr_list, attr_list + attr_list_size) <= max_attr,
              "Invalid attribute number present ("
                  << *std::max_element(attr_list, attr_list + attr_list_size) << ")!");
  marker.SetSize(max_attr);
  if (attr_list_size == 1 && attr_list[0] == -1)
  {
    marker = 1;
  }
  else
  {
    marker = 0;
    for (int i = 0; i < attr_list_size; i++)
    {
      int attr = attr_list[i];
      if ((attr <= 0 || attr > max_attr) && skip_invalid)
      {
        continue;
      }
      MFEM_VERIFY(attr > 0, "Attribute number less than one!");
      MFEM_VERIFY(marker[attr - 1] == 0, "Repeated attribute in attribute list!");
      marker[attr - 1] = 1;
    }
  }
}

void GetAxisAlignedBoundingBox(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                               bool bdr, mfem::Vector &min, mfem::Vector &max)
{
  int dim = mesh.SpaceDimension();
  min.SetSize(dim);
  max.SetSize(dim);
  for (int d = 0; d < dim; d++)
  {
    min(d) = mfem::infinity();
    max(d) = -mfem::infinity();
  }
  if (!mesh.GetNodes())
  {
    auto BBUpdate =
        [&mesh, &dim](const int *v, int nv, mfem::Vector &min, mfem::Vector &max)
    {
      for (int j = 0; j < nv; j++)
      {
        const double *coord = mesh.GetVertex(v[j]);
        for (int d = 0; d < dim; d++)
        {
          if (coord[d] < min(d))
          {
            min(d) = coord[d];
          }
          if (coord[d] > max(d))
          {
            max(d) = coord[d];
          }
        }
      }
    };
    PalacePragmaOmp(parallel)
    {
      mfem::Vector loc_min(dim), loc_max(dim);
      for (int d = 0; d < dim; d++)
      {
        loc_min(d) = mfem::infinity();
        loc_max(d) = -mfem::infinity();
      }
      if (bdr)
      {
        PalacePragmaOmp(for schedule(static))
        for (int i = 0; i < mesh.GetNBE(); i++)
        {
          if (!marker[mesh.GetBdrAttribute(i) - 1])
          {
            continue;
          }
          const int *verts = mesh.GetBdrElement(i)->GetVertices();
          BBUpdate(verts, mesh.GetBdrElement(i)->GetNVertices(), loc_min, loc_max);
        }
      }
      else
      {
        PalacePragmaOmp(for schedule(static))
        for (int i = 0; i < mesh.GetNE(); i++)
        {
          if (!marker[mesh.GetAttribute(i) - 1])
          {
            continue;
          }
          const int *verts = mesh.GetElement(i)->GetVertices();
          BBUpdate(verts, mesh.GetElement(i)->GetNVertices(), loc_min, loc_max);
        }
      }
      PalacePragmaOmp(critical(BBUpdate))
      {
        for (int d = 0; d < dim; d++)
        {
          min(d) = std::min(min(d), loc_min(d));
          max(d) = std::max(max(d), loc_max(d));
        }
      }
    }
  }
  else
  {
    mesh.GetNodes()->HostRead();
    const int ref = mesh.GetNodes()->FESpace()->GetMaxElementOrder();
    auto BBUpdate = [&ref](mfem::GeometryRefiner &refiner, mfem::ElementTransformation &T,
                           mfem::DenseMatrix &pointmat, mfem::Vector &min,
                           mfem::Vector &max)
    {
      mfem::RefinedGeometry *RefG = refiner.Refine(T.GetGeometryType(), ref);
      T.Transform(RefG->RefPts, pointmat);
      for (int j = 0; j < pointmat.Width(); j++)
      {
        for (int d = 0; d < pointmat.Height(); d++)
        {
          if (pointmat(d, j) < min(d))
          {
            min(d) = pointmat(d, j);
          }
          if (pointmat(d, j) > max(d))
          {
            max(d) = pointmat(d, j);
          }
        }
      }
    };
    PalacePragmaOmp(parallel)
    {
      mfem::Vector loc_min(dim), loc_max(dim);
      for (int d = 0; d < dim; d++)
      {
        loc_min(d) = mfem::infinity();
        loc_max(d) = -mfem::infinity();
      }
      mfem::GeometryRefiner refiner;
      mfem::IsoparametricTransformation T;
      mfem::DenseMatrix pointmat;
      if (bdr)
      {
        PalacePragmaOmp(for schedule(static))
        for (int i = 0; i < mesh.GetNBE(); i++)
        {
          if (!marker[mesh.GetBdrAttribute(i) - 1])
          {
            continue;
          }
          mesh.GetBdrElementTransformation(i, &T);
          BBUpdate(refiner, T, pointmat, loc_min, loc_max);
        }
      }
      else
      {
        PalacePragmaOmp(for schedule(static))
        for (int i = 0; i < mesh.GetNE(); i++)
        {
          if (!marker[mesh.GetAttribute(i) - 1])
          {
            continue;
          }
          mesh.GetElementTransformation(i, &T);
          BBUpdate(refiner, T, pointmat, loc_min, loc_max);
        }
      }
      PalacePragmaOmp(critical(BBUpdate))
      {
        for (int d = 0; d < dim; d++)
        {
          min(d) = std::min(min(d), loc_min(d));
          max(d) = std::max(max(d), loc_max(d));
        }
      }
    }
  }
  Mpi::GlobalMin(dim, min.HostReadWrite(), mesh.GetComm());
  Mpi::GlobalMax(dim, max.HostReadWrite(), mesh.GetComm());
}

mfem::Vector BoundingBox::Lengths() const
{
  const int dim = Dim();
  const int h = axes.Height();
  mfem::Vector lengths(dim);
  for (int i = 0; i < dim; i++)
  {
    const double *col = axes.GetColumn(i);
    double nrm = 0.0;
    for (int j = 0; j < h; j++)
    {
      nrm += col[j] * col[j];
    }
    lengths(i) = 2.0 * std::sqrt(nrm);
  }
  return lengths;
}

namespace
{

// Trim a 3D BoundingBox to the given spatial dimension by extracting the leading
// dim x dim submatrix from axes and first dim entries of center.
void TrimBoundingBox(BoundingBox &box, int sdim)
{
  if (sdim < 3 && box.Dim() == 3)
  {
    mfem::Vector c(sdim);
    for (int i = 0; i < sdim; i++)
    {
      c(i) = box.center(i);
    }
    box.center = c;

    mfem::DenseMatrix a(sdim, sdim);
    for (int j = 0; j < sdim; j++)
    {
      for (int i = 0; i < sdim; i++)
      {
        a(i, j) = box.axes(i, j);
      }
    }
    box.axes = a;
  }
}

}  // namespace

BoundingBox GetBoundingBall(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                            bool bdr)
{
  std::vector<Eigen::Vector3d> vertices;
  int dominant_rank = CollectPointCloudOnRoot(mesh, marker, bdr, vertices);
  auto ball = BoundingBallFromPointCloud(mesh.GetComm(), vertices, dominant_rank);
  TrimBoundingBox(ball, mesh.SpaceDimension());
  return ball;
}

namespace
{

// Call f(pointmat, RefG, geom) for each marked boundary element, with pointmat the points
// of the element refined by RefG: its vertices, or on a curved mesh the points of 4 * order
// subdivisions of each edge. The loop is serial, so that sums over the elements are
// reproducible.
template <typename Function>
void ForEachMarkedBdrElement(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                             Function &&f)
{
  int ref = 1;
  if (mesh.GetNodes())
  {
    mesh.GetNodes()->HostRead();
    const int order = mesh.GetNodes()->FESpace()->GetMaxElementOrder();
    ref = (order > 1) ? 4 * order : 1;
  }
  mfem::GeometryRefiner refiner;
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix pointmat;
  for (int i = 0; i < mesh.GetNBE(); i++)
  {
    if (!marker[mesh.GetBdrAttribute(i) - 1])
    {
      continue;
    }
    mesh.GetBdrElementTransformation(i, &T);
    const auto geom = T.GetGeometryType();
    const mfem::RefinedGeometry &RefG = *refiner.Refine(geom, ref);
    T.Transform(RefG.RefPts, pointmat);
    f(pointmat, RefG, geom);
  }
}

}  // namespace

std::pair<double, double> GetProjectedInterval(const mfem::ParMesh &mesh,
                                               const mfem::Array<int> &marker,
                                               const mfem::Vector &dir)
{
  mfem::Vector unit_dir(dir);
  unit_dir /= unit_dir.Norml2();
  double x_min = mfem::infinity(), x_max = -mfem::infinity();
  ForEachMarkedBdrElement(mesh, marker,
                          [&](const mfem::DenseMatrix &pointmat, const auto &, auto)
                          {
                            for (int j = 0; j < pointmat.Width(); j++)
                            {
                              double x = 0.0;
                              for (int d = 0; d < pointmat.Height(); d++)
                              {
                                x += pointmat(d, j) * unit_dir(d);
                              }
                              x_min = std::min(x_min, x);
                              x_max = std::max(x_max, x);
                            }
                          });
  Mpi::GlobalMin(1, &x_min, mesh.GetComm());
  Mpi::GlobalMax(1, &x_max, mesh.GetComm());
  MFEM_VERIFY(x_min <= x_max, "No marked boundary elements to project onto a direction!");
  return {x_min, x_max};
}

double GetCrossSection(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                       const mfem::Vector &dir, double offset, mfem::Vector &centroid)
{
  // Cut each refined element, with quadrilaterals split into triangles, along the line (in
  // 2D, at the point) joining the crossings of its edges. Points within round-off of the
  // plane, relative to the coordinates of the element, are moved onto it, so that all
  // elements sharing a point agree on its side.
  const int sdim = mesh.SpaceDimension();
  mfem::Vector unit_dir(dir);
  unit_dir /= unit_dir.Norml2();
  constexpr double snap_tol = 1.0e-12;
  std::array<double, 4> sum = {};  // Measure, then its first moments
  std::vector<double> s;
  ForEachMarkedBdrElement(
      mesh, marker,
      [&](const mfem::DenseMatrix &pointmat, const mfem::RefinedGeometry &RefG,
          mfem::Geometry::Type geom)
      {
        double scale = std::abs(offset);
        s.resize(pointmat.Width());
        for (int j = 0; j < pointmat.Width(); j++)
        {
          s[j] = -offset;
          for (int d = 0; d < sdim; d++)
          {
            s[j] += pointmat(d, j) * unit_dir(d);
            scale = std::max(scale, std::abs(pointmat(d, j)));
          }
        }
        for (auto &s_j : s)
        {
          if (std::abs(s_j) <= snap_tol * scale)
          {
            s_j = 0.0;
          }
        }
        auto Cut = [&](const int *v, int nv)
        {
          // Crossings of the edges of a segment (nv = 2) or triangle (nv = 3).
          std::array<std::array<double, 3>, 2> x;
          int n = 0;
          for (int k = 0; k < ((nv == 2) ? 1 : nv); k++)
          {
            const int a = v[k], b = v[(k + 1) % nv];
            if ((s[a] >= 0.0) != (s[b] >= 0.0))
            {
              const double t = s[a] / (s[a] - s[b]);
              for (int d = 0; d < sdim; d++)
              {
                x[n][d] = pointmat(d, a) + t * (pointmat(d, b) - pointmat(d, a));
              }
              n++;
            }
          }
          if (nv == 2 && n == 1)
          {
            sum[0] += 1.0;
            for (int d = 0; d < sdim; d++)
            {
              sum[1 + d] += x[0][d];
            }
          }
          else if (nv == 3 && n == 2)
          {
            double len = 0.0;
            for (int d = 0; d < sdim; d++)
            {
              len += (x[1][d] - x[0][d]) * (x[1][d] - x[0][d]);
            }
            len = std::sqrt(len);
            sum[0] += len;
            for (int d = 0; d < sdim; d++)
            {
              sum[1 + d] += 0.5 * len * (x[0][d] + x[1][d]);
            }
          }
        };
        const int nv = mfem::Geometry::NumVerts[geom];
        for (int k = 0; k < RefG.RefGeoms.Size(); k += nv)
        {
          const int *v = RefG.RefGeoms.GetData() + k;
          if (nv == 4)
          {
            const std::array<int, 3> t1 = {v[0], v[1], v[2]}, t2 = {v[0], v[2], v[3]};
            Cut(t1.data(), 3);
            Cut(t2.data(), 3);
          }
          else
          {
            Cut(v, nv);
          }
        }
      });
  Mpi::GlobalSum(1 + sdim, sum.data(), mesh.GetComm());
  centroid.SetSize(sdim);
  for (int d = 0; d < sdim; d++)
  {
    centroid(d) = (sum[0] > 0.0) ? sum[1 + d] / sum[0] : 0.0;
  }
  return sum[0];
}

double GetSurfaceMoments(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                         mfem::Vector &centroid, mfem::DenseMatrix &covariance)
{
  // Integrate the area and first moments, then the second moments about the centroid, to
  // avoid the cancellation of moments about a distant origin. The loops are serial, so that
  // the sums are reproducible.
  const int sdim = mesh.SpaceDimension();
  mfem::IsoparametricTransformation T;
  mfem::Vector x(sdim);
  auto Integrate = [&](auto &&f)
  {
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
      if (!marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      mesh.GetBdrElementTransformation(i, &T);
      const mfem::IntegrationRule &ir =
          mfem::IntRules.Get(T.GetGeometryType(), 2 * T.Order() + T.OrderJ());
      for (int j = 0; j < ir.GetNPoints(); j++)
      {
        const mfem::IntegrationPoint &ip = ir.IntPoint(j);
        T.SetIntPoint(&ip);
        T.Transform(ip, x);
        f(ip.weight * T.Weight(), x);
      }
    }
  };
  std::vector<double> first(1 + sdim, 0.0);  // Area, then the first moments
  Integrate(
      [&](double w, const mfem::Vector &x)
      {
        first[0] += w;
        for (int d = 0; d < sdim; d++)
        {
          first[1 + d] += w * x(d);
        }
      });
  Mpi::GlobalSum(1 + sdim, first.data(), mesh.GetComm());
  const double area = first[0];
  centroid.SetSize(sdim);
  for (int d = 0; d < sdim; d++)
  {
    centroid(d) = (area > 0.0) ? first[1 + d] / area : 0.0;
  }
  covariance.SetSize(sdim);
  covariance = 0.0;
  Integrate(
      [&](double w, const mfem::Vector &x)
      {
        for (int d1 = 0; d1 < sdim; d1++)
        {
          for (int d2 = 0; d2 < sdim; d2++)
          {
            covariance(d1, d2) += w * (x(d1) - centroid(d1)) * (x(d2) - centroid(d2));
          }
        }
      });
  Mpi::GlobalSum(sdim * sdim, covariance.Data(), mesh.GetComm());
  if (area > 0.0)
  {
    covariance *= 1.0 / area;
  }
  return area;
}

double GetDistanceFromPoint(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                            bool bdr, const mfem::Vector &origin, bool max)
{
  std::vector<Eigen::Vector3d> vertices;
  int dominant_rank = CollectPointCloudOnRoot(mesh, marker, bdr, vertices);
  double dist;
  if (dominant_rank == Mpi::Rank(mesh.GetComm()))
  {
    Eigen::Vector3d x0 = Eigen::Vector3d::Zero();
    for (int i = 0; i < origin.Size(); i++)
    {
      x0(i) = origin(i);
    }
    auto p = max ? std::ranges::max_element(
                       vertices, [&x0](const Eigen::Vector3d &x, const Eigen::Vector3d &y)
                       { return (x - x0).norm() < (y - x0).norm(); })
                 : std::ranges::min_element(
                       vertices, [&x0](const Eigen::Vector3d &x, const Eigen::Vector3d &y)
                       { return (x - x0).norm() < (y - x0).norm(); });
    dist = (*p - x0).norm();
  }
  Mpi::Broadcast(1, &dist, dominant_rank, mesh.GetComm());
  return dist;
}

// Given a mesh and boundary attribute marker array, compute a normal for the surface. If
// not averaging, use the first entry.
mfem::Vector GetSurfaceNormal(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                              bool average)
{
  int dim = mesh.SpaceDimension();
  mfem::IsoparametricTransformation T;
  mfem::Vector loc_normal(dim), normal(dim);
  normal = 0.0;
  if (mesh.Dimension() == mesh.SpaceDimension())
  {
    // Loop over boundary elements. Exit early if not averaging and non-zero normal.
    for (int i = 0; i < mesh.GetNBE() && !(!average && normal.Norml2() > 0.0); i++)
    {
      if (!marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      mesh.GetBdrElementTransformation(i, &T);
      mesh::Normal(T, loc_normal, &normal);
      normal += loc_normal;
    }
  }
  else
  {
    // Loop over domain elements. Exit early if not averaging and non-zero normal.
    for (int i = 0; i < mesh.GetNE() && !(!average && normal.Norml2() > 0.0); i++)
    {
      if (!marker[mesh.GetAttribute(i) - 1])
      {
        continue;
      }
      mesh.GetElementTransformation(i, &T);
      mesh::Normal(T, loc_normal, &normal);
      normal += loc_normal;
    }
  }

  // If different processors have different normal orientations, take that from the lowest
  // rank processor.
  MPI_Comm comm = mesh.GetComm();
  int rank = Mpi::Size(comm);
  mfem::Vector glob_normal(dim);
  if (normal.Norml2() > 0.0)
  {
    rank = Mpi::Rank(comm);
  }
  Mpi::GlobalMin(1, &rank, comm);
  if (rank == Mpi::Size(comm))
  {
    // No boundary elements are marked.
    normal = 0.0;
    return normal;
  }
  if (rank == Mpi::Rank(comm))
  {
    glob_normal = normal;
  }
  Mpi::Broadcast(dim, glob_normal.HostReadWrite(), rank, comm);
  if (average)
  {
    if (normal * glob_normal < 0.0)
    {
      normal.Neg();
    }
    Mpi::GlobalSum(dim, normal.HostReadWrite(), comm);
  }
  else
  {
    normal = glob_normal;
  }
  normal /= normal.Norml2();

  if constexpr (false)
  {
    Mpi::Print(comm, " Surface normal = ({:+.3e})", fmt::join(normal, ", "));
  }
  return normal;
}

mfem::Vector GetSurfaceNormal(const mfem::Mesh &mesh, const mfem::Array<int> &marker,
                              bool average)
{
  // Serial counterpart of the ParMesh overload; no MPI. Used by ProjectSubmeshTo2D on
  // the pre-partition serial mesh.
  const int dim = mesh.SpaceDimension();
  mfem::IsoparametricTransformation T;
  mfem::Vector loc_normal(dim), normal(dim);
  normal = 0.0;
  if (mesh.Dimension() == mesh.SpaceDimension())
  {
    for (int i = 0; i < mesh.GetNBE() && !(!average && normal.Norml2() > 0.0); i++)
    {
      if (!marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      mesh.GetBdrElementTransformation(i, &T);
      mesh::Normal(T, loc_normal, &normal);
      normal += loc_normal;
    }
  }
  else
  {
    for (int i = 0; i < mesh.GetNE() && !(!average && normal.Norml2() > 0.0); i++)
    {
      if (!marker[mesh.GetAttribute(i) - 1])
      {
        continue;
      }
      mesh.GetElementTransformation(i, &T);
      mesh::Normal(T, loc_normal, &normal);
      normal += loc_normal;
    }
  }
  const double norm = normal.Norml2();
  if (norm > 0.0)
  {
    normal /= norm;
  }
  return normal;
}

namespace
{

// Trait helpers dispatching between serial (mfem::SubMesh / mfem::Mesh) and parallel
// (mfem::ParSubMesh / mfem::ParMesh) submesh primitives so a single templated body
// serves both. The serial versions return MPI_COMM_SELF; collectives over MPI_COMM_SELF
// degenerate to no-ops.
inline MPI_Comm GetSubMeshComm(const mfem::SubMesh &)
{
  return MPI_COMM_SELF;
}
inline MPI_Comm GetSubMeshComm(const mfem::ParSubMesh &s)
{
  return s.GetComm();
}

inline void GetParentGlobalVertexIndices(const mfem::ParMesh &parent,
                                         mfem::Array<HYPRE_BigInt> &gi)
{
  // ParMesh::GetGlobalVertexIndices does not support NC meshes because a hanging vertex
  // is not necessarily a true H1 DoF. Instead, use the same shared-vertex identification
  // as ParMesh::ReorientTetMesh: the group master broadcasts its local vertex index.
  // Combining that index with disjoint per-rank vertex offsets gives every local copy of
  // a shared vertex the same global identifier.
  gi.SetSize(parent.GetNV());
  if (!parent.Nonconforming())
  {
    parent.GetGlobalVertexIndices(gi);
    return;
  }

  const int nranks = Mpi::Size(parent.GetComm());
  HYPRE_BigInt local_nv = parent.GetNV();
  std::vector<HYPRE_BigInt> rank_offsets(nranks + 1);
  Mpi::Allgather(1, &local_nv, rank_offsets.data(), parent.GetComm());
  for (int rank = 0; rank < nranks; rank++)
  {
    rank_offsets[rank + 1] += rank_offsets[rank];
  }

  mfem::GroupCommunicator shared_vertex_comm(parent.gtopo);
  parent.GetSharedVertexCommunicator(shared_vertex_comm);
  const int nshared = shared_vertex_comm.GroupLDofTable().Size_of_connections();
  mfem::Array<int> shared_master_rank(nshared), shared_master_index(nshared);
  mfem::Array<int> vertex_shared_index(parent.GetNV());
  vertex_shared_index = -1;
  const mfem::Table &group_shared_vertices = shared_vertex_comm.GroupLDofTable();
  for (int group = 1; group < parent.GetNGroups(); group++)
  {
    const int master_rank = parent.gtopo.GetGroupMasterRank(group);
    MFEM_ASSERT(group_shared_vertices.RowSize(group) == parent.GroupNVertices(group),
                "Invalid shared vertex group!");
    for (int j = 0; j < parent.GroupNVertices(group); j++)
    {
      const int shared = group_shared_vertices.GetRow(group)[j];
      const int vertex = parent.GroupVertex(group, j);
      shared_master_rank[shared] = master_rank;
      shared_master_index[shared] = vertex;
      vertex_shared_index[vertex] = shared;
    }
  }
  shared_vertex_comm.Bcast(shared_master_index);

  const int rank = Mpi::Rank(parent.GetComm());
  for (int vertex = 0; vertex < parent.GetNV(); vertex++)
  {
    const int shared = vertex_shared_index[vertex];
    const int master_rank = shared >= 0 ? shared_master_rank[shared] : rank;
    const int master_index = shared >= 0 ? shared_master_index[shared] : vertex;
    gi[vertex] = rank_offsets[master_rank] + master_index;
  }
}

// Parent neighbor-transformation lookup. ParMesh delegates to the Palace helper that
// handles cross-rank shared faces; serial Mesh uses MFEM's face-transformation API
// directly (no cross-rank neighbors).
inline void GetBdrElementNeighborTransforms(int i, const mfem::Mesh &mesh,
                                            mfem::FaceElementTransformations &FET,
                                            mfem::IsoparametricTransformation &T1,
                                            mfem::IsoparametricTransformation &T2)
{
  int f, o;
  mesh.GetBdrElementFace(i, &f, &o);
  mesh.GetFaceElementTransformations(f, FET, T1, T2);
}
inline void GetBdrElementNeighborTransforms(int i, const mfem::ParMesh &mesh,
                                            mfem::FaceElementTransformations &FET,
                                            mfem::IsoparametricTransformation &T1,
                                            mfem::IsoparametricTransformation &T2)
{
  BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2);
}

class PointBoxTree
{
private:
  static constexpr std::size_t leaf_size = 16;
  using Point = std::array<double, 3>;

  struct Node
  {
    Point min = {mfem::infinity(), mfem::infinity(), mfem::infinity()};
    Point max = {-mfem::infinity(), -mfem::infinity(), -mfem::infinity()};
    std::size_t begin = 0;
    std::size_t end = 0;
    int left = -1;
    int right = -1;

    bool IsLeaf() const { return left < 0; }
  };

  const std::vector<Point> &points;
  std::vector<std::size_t> indices;
  std::vector<Node> nodes;

  int Build(std::size_t begin, std::size_t end)
  {
    Node node;
    node.begin = begin;
    node.end = end;
    for (std::size_t i = begin; i < end; i++)
    {
      for (int d = 0; d < 3; d++)
      {
        node.min[d] = std::min(node.min[d], points[indices[i]][d]);
        node.max[d] = std::max(node.max[d], points[indices[i]][d]);
      }
    }

    const int node_index = static_cast<int>(nodes.size());
    nodes.push_back(node);
    if (end - begin <= leaf_size)
    {
      return node_index;
    }

    int axis = 0;
    for (int d = 1; d < 3; d++)
    {
      if (node.max[d] - node.min[d] > node.max[axis] - node.min[axis])
      {
        axis = d;
      }
    }
    const std::size_t mid = begin + (end - begin) / 2;
    std::nth_element(indices.begin() + begin, indices.begin() + mid, indices.begin() + end,
                     [&](std::size_t a, std::size_t b)
                     {
                       return points[a][axis] < points[b][axis] ||
                              (points[a][axis] == points[b][axis] && a < b);
                     });
    const int left = Build(begin, mid);
    const int right = Build(mid, end);
    nodes[node_index].left = left;
    nodes[node_index].right = right;
    return node_index;
  }

  void Query(int node_index, const Point &min, const Point &max,
             std::vector<std::size_t> &matches) const
  {
    const auto &node = nodes[node_index];
    for (int d = 0; d < 3; d++)
    {
      if (node.max[d] < min[d] || node.min[d] > max[d])
      {
        return;
      }
    }
    if (node.IsLeaf())
    {
      for (std::size_t i = node.begin; i < node.end; i++)
      {
        const std::size_t point = indices[i];
        bool inside = true;
        for (int d = 0; d < 3; d++)
        {
          inside &= points[point][d] >= min[d] && points[point][d] <= max[d];
        }
        if (inside)
        {
          matches.push_back(point);
        }
      }
      return;
    }
    Query(node.left, min, max, matches);
    Query(node.right, min, max, matches);
  }

public:
  explicit PointBoxTree(const std::vector<Point> &points_)
    : points(points_), indices(points.size())
  {
    MFEM_VERIFY(!points.empty(), "Cannot build an empty point search tree!");
    std::iota(indices.begin(), indices.end(), 0);
    nodes.reserve(2 * (indices.size() / leaf_size + 1));
    Build(0, indices.size());
  }

  void QuerySegment(const Point &p0, const Point &p1, double tolerance,
                    std::vector<std::size_t> &matches) const
  {
    Point min, max;
    for (int d = 0; d < 3; d++)
    {
      min[d] = std::min(p0[d], p1[d]) - tolerance;
      max[d] = std::max(p0[d], p1[d]) + tolerance;
    }
    matches.clear();
    Query(0, min, max, matches);
  }
};

using EdgePoint = std::array<double, 3>;

// Canonical coordinate of every gathered vertex key: the mean of the distinct coordinate
// copies which share the key, summed in their sorted order. The set of distinct copies is
// a property of the global mesh, so the result does not depend on the MPI partition or on
// the order in which ranks contributed them.
std::map<std::array<std::int64_t, 3>, EdgePoint> CanonicalPointCoordinates(
    const std::map<std::array<std::int64_t, 3>, std::set<EdgePoint>> &distinct_points)
{
  std::map<std::array<std::int64_t, 3>, EdgePoint> points;
  for (const auto &[key, copies] : distinct_points)
  {
    MFEM_ASSERT(!copies.empty(), "Vertex key without a coordinate!");
    EdgePoint coordinate{};
    for (const auto &copy : copies)
    {
      for (int d = 0; d < 3; d++)
      {
        coordinate[d] += copy[d];
      }
    }
    for (double &x : coordinate)
    {
      x /= static_cast<double>(copies.size());
    }
    points.emplace(key, coordinate);
  }
  return points;
}

std::vector<BoundaryEdgeSegment>
SampleEdgeTransformation(mfem::ElementTransformation &transformation,
                         const EdgePoint &endpoint0, const EdgePoint &endpoint1)
{
  if (transformation.Order() <= 1)
  {
    return {{endpoint0, endpoint1}};
  }

  struct Sample
  {
    double parameter;
    EdgePoint point{};
    EdgePoint tangent{};
    bool has_tangent = false;
  };
  auto Evaluate = [&](double parameter)
  {
    Sample sample;
    sample.parameter = parameter;
    mfem::IntegrationPoint ip;
    ip.x = parameter;
    ip.y = ip.z = 0.0;
    transformation.SetIntPoint(&ip);
    mfem::Vector point;
    transformation.Transform(ip, point);
    for (int d = 0; d < 3; d++)
    {
      sample.point[d] = d < point.Size() ? point[d] : 0.0;
    }

    const auto &jacobian = transformation.Jacobian();
    double tangent_norm_squared = 0.0;
    for (int d = 0; d < 3; d++)
    {
      sample.tangent[d] = d < jacobian.Height() ? jacobian(d, 0) : 0.0;
      tangent_norm_squared += sample.tangent[d] * sample.tangent[d];
    }
    if (tangent_norm_squared > 1.0e-28)
    {
      const double inverse_norm = 1.0 / std::sqrt(tangent_norm_squared);
      for (double &value : sample.tangent)
      {
        value *= inverse_norm;
      }
      sample.has_tangent = true;
    }
    return sample;
  };
  auto DistanceSquared = [](const EdgePoint &a, const EdgePoint &b)
  {
    double distance_squared = 0.0;
    for (int d = 0; d < 3; d++)
    {
      distance_squared += (a[d] - b[d]) * (a[d] - b[d]);
    }
    return distance_squared;
  };
  auto TangentAngle = [](const Sample &a, const Sample &b)
  {
    if (!a.has_tangent || !b.has_tangent)
    {
      return 0.0;
    }
    double dot = 0.0;
    for (int d = 0; d < 3; d++)
    {
      dot += a.tangent[d] * b.tangent[d];
    }
    return std::acos(std::clamp(dot, -1.0, 1.0));
  };
  auto ChordDistanceSquared =
      [&](const EdgePoint &point, const EdgePoint &p0, const EdgePoint &p1)
  {
    EdgePoint direction{};
    double length_squared = 0.0, projection = 0.0;
    for (int d = 0; d < 3; d++)
    {
      direction[d] = p1[d] - p0[d];
      length_squared += direction[d] * direction[d];
      projection += (point[d] - p0[d]) * direction[d];
    }
    if (length_squared <= 1.0e-28)
    {
      return DistanceSquared(point, p0);
    }
    const double parameter = std::clamp(projection / length_squared, 0.0, 1.0);
    EdgePoint projected{};
    for (int d = 0; d < 3; d++)
    {
      projected[d] = p0[d] + parameter * direction[d];
    }
    return DistanceSquared(point, projected);
  };

  Sample first = Evaluate(0.0);
  Sample last = Evaluate(1.0);
  const double direct_endpoint_error =
      DistanceSquared(first.point, endpoint0) + DistanceSquared(last.point, endpoint1);
  const double reverse_endpoint_error =
      DistanceSquared(first.point, endpoint1) + DistanceSquared(last.point, endpoint0);
  const bool reverse = reverse_endpoint_error < direct_endpoint_error;

  const double edge_scale =
      std::sqrt(std::max(DistanceSquared(endpoint0, endpoint1), 1.0e-28));
  const double maximum_turn = 7.5 * std::acos(-1.0) / 180.0;
  constexpr double relative_chord_tolerance = 1.0e-3;
  constexpr int maximum_depth = 12;
  const double chord_tolerance_squared =
      relative_chord_tolerance * relative_chord_tolerance * edge_scale * edge_scale;

  std::vector<EdgePoint> points;
  points.reserve(16);
  points.push_back(first.point);
  auto Refine = [&](auto &&self, const Sample &left, const Sample &right, int depth) -> void
  {
    Sample middle = Evaluate(0.5 * (left.parameter + right.parameter));
    const bool excessive_turn = TangentAngle(left, middle) > maximum_turn ||
                                TangentAngle(middle, right) > maximum_turn;
    const bool excessive_deviation =
        ChordDistanceSquared(middle.point, left.point, right.point) >
        chord_tolerance_squared;
    if (depth < maximum_depth && (excessive_turn || excessive_deviation))
    {
      self(self, left, middle, depth + 1);
      self(self, middle, right, depth + 1);
    }
    else
    {
      points.push_back(right.point);
    }
  };
  Refine(Refine, first, last, 0);

  if (reverse)
  {
    std::reverse(points.begin(), points.end());
  }
  points.front() = endpoint0;
  points.back() = endpoint1;

  std::vector<BoundaryEdgeSegment> segments;
  segments.reserve(points.size() - 1);
  for (std::size_t i = 1; i < points.size(); i++)
  {
    if (DistanceSquared(points[i - 1], points[i]) > 1.0e-28)
    {
      segments.push_back({points[i - 1], points[i]});
    }
  }
  MFEM_VERIFY(!segments.empty(), "Degenerate high-order mesh edge geometry!");
  return segments;
}

}  // namespace

std::array<double, 3> GetVertexCoordinates(const mfem::Mesh &mesh, int vertex)
{
  std::array<double, 3> coordinates{};
  const auto *nodes = mesh.GetNodes();
  if (nodes && !nodes->FESpace()->IsDGSpace())
  {
    const auto *fespace = nodes->FESpace();
    mfem::Array<int> dofs;
    fespace->GetVertexDofs(vertex, dofs);
    MFEM_ASSERT(dofs.Size() == 1, "Unexpected vertex node count for mesh coordinates!");
    for (int d = 0; d < mesh.SpaceDimension(); d++)
    {
      coordinates[d] = (*nodes)(fespace->DofToVDof(dofs[0], d));
    }
    return coordinates;
  }
  const double *x = mesh.GetVertex(vertex);
  for (int d = 0; d < mesh.SpaceDimension(); d++)
  {
    coordinates[d] = x[d];
  }
  return coordinates;
}

std::pair<int, double> CoordinateDigits(const mfem::Mesh &mesh)
{
  int digits = 0;
  double max_abs = 0.0;
  auto Scan = [&](double x)
  {
    x = std::abs(x);
    if (!(x > 0.0))
    {
      return;
    }
    max_abs = std::max(max_abs, x);
    // The scan stops at 17 digits (a full-precision file reaches them at its first
    // mesher-made value); the largest value is read on.
    for (int d = std::max(digits, 1); digits < 17 && d <= 17; d++)
    {
      char text[40];
      std::snprintf(text, sizeof(text), "%.*e", d - 1, x);
      if (std::strtod(text, nullptr) == x || d == 17)
      {
        digits = d;
        break;
      }
    }
  };
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    for (int d = 0; d < mesh.SpaceDimension(); d++)
    {
      Scan(mesh.GetVertex(v)[d]);
    }
  }
  if (const mfem::GridFunction *nodes = mesh.GetNodes())
  {
    for (int i = 0; i < nodes->Size(); i++)
    {
      Scan((*nodes)(i));
    }
  }
  return {digits, max_abs};
}

std::vector<BoundaryEdgeSegment> GetMeshEdgeSegments(const mfem::Mesh &mesh, int edge)
{
  mfem::Array<int> vertices;
  mesh.GetEdgeVertices(edge, vertices);
  MFEM_VERIFY(vertices.Size() == 2, "Unexpected mesh edge geometry!");

  const EdgePoint endpoint0 = GetVertexCoordinates(mesh, vertices[0]);
  const EdgePoint endpoint1 = GetVertexCoordinates(mesh, vertices[1]);
  mfem::IsoparametricTransformation transformation;
  mesh.GetEdgeTransformation(edge, &transformation);
  return SampleEdgeTransformation(transformation, endpoint0, endpoint1);
}

MeshEdgeSegmentCache::MeshEdgeSegmentCache(const mfem::Mesh &mesh_)
  : mesh(mesh_), segments(mesh.GetNEdges())
{
}

const std::vector<BoundaryEdgeSegment> &MeshEdgeSegmentCache::Get(int edge)
{
  MFEM_VERIFY(edge >= 0 && edge < static_cast<int>(segments.size()),
              "Invalid topological edge index for geometry sampling cache!");
  auto &entry = segments[edge];
  if (!entry)
  {
    entry = GetMeshEdgeSegments(mesh, edge);
  }
  return *entry;
}

std::vector<BoundaryEdgeSegment>
GetBoundaryElementEdgeSegments(const mfem::ParMesh &mesh, const mfem::Array<int> &marker,
                               bool exterior_only, bool root_only)
{
  MFEM_VERIFY(mesh.Dimension() == 2 || mesh.Dimension() == 3,
              "Boundary element edge extraction is only supported for 2D and 3D meshes!");
  MFEM_VERIFY(marker.Size() >= (mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0),
              "Invalid boundary attribute marker for boundary element edge extraction!");

  std::vector<double> local_coordinates;
  MeshEdgeSegmentCache edge_segment_cache(mesh);
  mfem::Array<int> edges, orientations, vertices;
  auto AddSegment = [&](const BoundaryEdgeSegment &segment)
  {
    for (const auto &point : {segment.p0, segment.p1})
    {
      for (int d = 0; d < 3; d++)
      {
        local_coordinates.push_back(point[d]);
      }
    }
  };
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr <= 0 || attr > marker.Size() || !marker[attr - 1])
    {
      continue;
    }
    if (exterior_only)
    {
      const int face = mesh.GetBdrElementFaceIndex(be);
      if (!mesh.GetFaceInformation(face).IsBoundary())
      {
        continue;
      }
    }
    if (mesh.Dimension() == 2)
    {
      mesh.GetBdrElementVertices(be, vertices);
      MFEM_ASSERT(vertices.Size() == 2,
                  "Unexpected boundary element geometry in 2D edge extraction!");
      const EdgePoint endpoint0 = GetVertexCoordinates(mesh, vertices[0]);
      const EdgePoint endpoint1 = GetVertexCoordinates(mesh, vertices[1]);
      auto &mutable_mesh = const_cast<mfem::ParMesh &>(mesh);
      auto *transformation = mutable_mesh.GetBdrElementTransformation(be);
      for (const auto &segment :
           SampleEdgeTransformation(*transformation, endpoint0, endpoint1))
      {
        AddSegment(segment);
      }
    }
    else
    {
      mesh.GetBdrElementEdges(be, edges, orientations);
      for (int edge : edges)
      {
        for (const auto &segment : edge_segment_cache.Get(edge))
        {
          AddSegment(segment);
        }
      }
    }
  }

  const int local_count = static_cast<int>(local_coordinates.size() / 6);
  std::vector<int> entity_counts(Mpi::Size(mesh.GetComm()));
  Mpi::Allgather(1, &local_count, entity_counts.data(), mesh.GetComm());

  std::vector<int> coordinate_counts(entity_counts.size()),
      coordinate_displacements(entity_counts.size());
  int total_entities = 0;
  for (std::size_t rank = 0; rank < entity_counts.size(); rank++)
  {
    coordinate_counts[rank] = 6 * entity_counts[rank];
    coordinate_displacements[rank] = 6 * total_entities;
    total_entities += entity_counts[rank];
  }

  std::vector<double> global_coordinates;
  if (root_only)
  {
    // The ranks' segments in rank order on the root alone (the replicated layout below).
    global_coordinates = Mpi::GatherLarge(local_coordinates, 0, mesh.GetComm());
    if (!Mpi::Root(mesh.GetComm()))
    {
      return {};
    }
  }
  else
  {
    global_coordinates.resize(6 * total_entities);
    Mpi::Allgatherv(static_cast<int>(local_coordinates.size()), local_coordinates.data(),
                    global_coordinates.data(), coordinate_counts.data(),
                    coordinate_displacements.data(), mesh.GetComm());
  }

  using Point = std::array<double, 3>;
  using SegmentKey = std::pair<Point, Point>;
  std::map<SegmentKey, BoundaryEdgeSegment> unique_segments;
  for (int i = 0; i < total_entities; i++)
  {
    BoundaryEdgeSegment segment;
    std::copy_n(global_coordinates.data() + 6 * i, 3, segment.p0.begin());
    std::copy_n(global_coordinates.data() + 6 * i + 3, 3, segment.p1.begin());
    if (segment.p1 < segment.p0)
    {
      std::swap(segment.p0, segment.p1);
    }
    unique_segments.try_emplace(SegmentKey{segment.p0, segment.p1}, segment);
  }

  std::vector<BoundaryEdgeSegment> segments;
  segments.reserve(unique_segments.size());
  for (const auto &[key, segment] : unique_segments)
  {
    segments.push_back(segment);
  }
  return segments;
}

std::vector<BoundaryEdgeSegment> GetBoundaryEdgeSegments(const mfem::ParMesh &mesh,
                                                         const mfem::Array<int> &marker,
                                                         bool root_only)
{
  MFEM_VERIFY(mesh.Dimension() == 2 || mesh.Dimension() == 3,
              "Boundary edge extraction is only supported for 2D and 3D meshes!");
  MFEM_VERIFY(marker.Size() >= (mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0),
              "Invalid boundary attribute marker for edge extraction!");

  mfem::Array<int> attributes;
  for (int i = 0; i < marker.Size(); i++)
  {
    if (marker[i])
    {
      attributes.Append(i + 1);
    }
  }
  if (attributes.IsEmpty())
  {
    return {};
  }

  std::vector<HYPRE_BigInt> local_keys;
  std::vector<int> local_side_attributes;
  std::vector<double> local_coordinates;
  MeshEdgeSegmentCache edge_segment_cache(mesh);
  if (mesh.Dimension() == 2)
  {
    // MFEM does not generate point boundary elements for every cracked internal 1D
    // boundary submesh. Gather the selected segments instead and form their geometric
    // union below. Geometric deduplication is required because cracking an internal metal
    // sheet creates coincident boundary elements with distinct vertex identifiers.
    mfem::Array<int> vertices;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > marker.Size() || !marker[attr - 1])
      {
        continue;
      }
      mesh.GetBdrElementVertices(be, vertices);
      MFEM_ASSERT(vertices.Size() == 2,
                  "Unexpected boundary element geometry in 2D edge extraction!");
      local_keys.push_back(0);
      local_keys.push_back(0);
      local_side_attributes.push_back(0);
      for (const int vertex : vertices)
      {
        const auto x = GetVertexCoordinates(mesh, vertex);
        local_coordinates.insert(local_coordinates.end(), x.begin(), x.end());
      }
    }
  }
  else
  {
    // Work directly with parent boundary faces. A boundary submesh cannot represent the
    // coincident crack copies of an internal metal sheet because their combined topology
    // is nonmanifold.
    auto &par_mesh = const_cast<mfem::ParMesh &>(mesh);
    par_mesh.ExchangeFaceNbrData();
    mfem::L2_FECollection material_fec(0, mesh.Dimension());
    mfem::ParFiniteElementSpace material_fespace(&par_mesh, &material_fec);
    mfem::ParGridFunction material_attribute(&material_fespace);
    mfem::Array<int> dofs;
    for (int element = 0; element < mesh.GetNE(); element++)
    {
      material_fespace.GetElementDofs(element, dofs);
      MFEM_ASSERT(dofs.Size() == 1, "Unexpected material attribute space!");
      material_attribute[dofs[0]] = mesh.GetAttribute(element);
    }
    material_attribute.ExchangeFaceNbrData();

    mfem::Array<HYPRE_BigInt> vertex_gi;
    GetParentGlobalVertexIndices(mesh, vertex_gi);
    mfem::Array<int> edges, orientations, vertices;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      const int attr = mesh.GetBdrAttribute(be);
      if (attr <= 0 || attr > marker.Size() || !marker[attr - 1])
      {
        continue;
      }
      const int face = mesh.GetBdrElementFaceIndex(be);
      const auto face_info = mesh.GetFaceInformation(face);
      int side_attribute = mesh.GetAttribute(face_info.element[0].index);
      int side_attribute_2 = -1;
      if (face_info.element[1].location == mfem::Mesh::ElementLocation::Local)
      {
        side_attribute_2 = mesh.GetAttribute(face_info.element[1].index);
      }
      else if (face_info.element[1].location == mfem::Mesh::ElementLocation::FaceNbr)
      {
        material_fespace.GetFaceNbrElementVDofs(face_info.element[1].index, dofs);
        MFEM_ASSERT(dofs.Size() == 1, "Unexpected face-neighbor material attribute!");
        side_attribute_2 = static_cast<int>(material_attribute.FaceNbrData()[dofs[0]]);
      }
      if (side_attribute_2 > 0)
      {
        // A crack face whose vertices all lie on the crack seam is represented by one
        // topological face in MFEM's NC mesh. Its owner can be either adjacent material
        // depending on the partitioning, so use a canonical material-side label.
        side_attribute = std::min(side_attribute, side_attribute_2);
      }
      mesh.GetBdrElementEdges(be, edges, orientations);
      for (int edge : edges)
      {
        mesh.GetEdgeVertices(edge, vertices);
        MFEM_ASSERT(vertices.Size() == 2, "Unexpected boundary face edge geometry!");
        HYPRE_BigInt gv0 = vertex_gi[vertices[0]];
        HYPRE_BigInt gv1 = vertex_gi[vertices[1]];
        if (gv1 < gv0)
        {
          std::swap(gv0, gv1);
          std::swap(vertices[0], vertices[1]);
        }
        for (const auto &segment : edge_segment_cache.Get(edge))
        {
          local_keys.push_back(gv0);
          local_keys.push_back(gv1);
          local_side_attributes.push_back(side_attribute);
          for (const auto &point : {segment.p0, segment.p1})
          {
            local_coordinates.insert(local_coordinates.end(), point.begin(), point.end());
          }
        }
      }
    }
  }

  const int local_count = static_cast<int>(local_keys.size() / 2);
  std::vector<int> entity_counts(Mpi::Size(mesh.GetComm()));
  Mpi::Allgather(1, &local_count, entity_counts.data(), mesh.GetComm());

  std::vector<int> entity_displacements(entity_counts.size()),
      key_counts(entity_counts.size()), key_displacements(entity_counts.size());
  std::vector<int> coordinate_counts(entity_counts.size()),
      coordinate_displacements(entity_counts.size());
  int total_entities = 0;
  for (std::size_t rank = 0; rank < entity_counts.size(); rank++)
  {
    entity_displacements[rank] = total_entities;
    key_counts[rank] = 2 * entity_counts[rank];
    key_displacements[rank] = 2 * total_entities;
    coordinate_counts[rank] = 6 * entity_counts[rank];
    coordinate_displacements[rank] = 6 * total_entities;
    total_entities += entity_counts[rank];
  }

  std::vector<HYPRE_BigInt> global_keys;
  std::vector<int> global_side_attributes;
  std::vector<double> global_coordinates;
  if (root_only)
  {
    // The ranks' entities in rank order on the root alone (the replicated layout below).
    global_keys = Mpi::GatherLarge(local_keys, 0, mesh.GetComm());
    global_side_attributes = Mpi::GatherLarge(local_side_attributes, 0, mesh.GetComm());
    global_coordinates = Mpi::GatherLarge(local_coordinates, 0, mesh.GetComm());
    if (!Mpi::Root(mesh.GetComm()))
    {
      return {};
    }
  }
  else
  {
    global_keys.resize(2 * total_entities);
    global_side_attributes.resize(total_entities);
    global_coordinates.resize(6 * total_entities);
    Mpi::Allgatherv(static_cast<int>(local_keys.size()), local_keys.data(),
                    global_keys.data(), key_counts.data(), key_displacements.data(),
                    mesh.GetComm());
    Mpi::Allgatherv(local_count, local_side_attributes.data(),
                    global_side_attributes.data(), entity_counts.data(),
                    entity_displacements.data(), mesh.GetComm());
    Mpi::Allgatherv(static_cast<int>(local_coordinates.size()), local_coordinates.data(),
                    global_coordinates.data(), coordinate_counts.data(),
                    coordinate_displacements.data(), mesh.GetComm());
  }

  if (mesh.Dimension() == 2)
  {
    using Point = std::array<double, 3>;
    using PointKey = std::array<std::int64_t, 3>;
    using SegmentKey = std::pair<PointKey, PointKey>;

    Point xyz_min = {mfem::infinity(), mfem::infinity(), mfem::infinity()};
    Point xyz_max = {-mfem::infinity(), -mfem::infinity(), -mfem::infinity()};
    for (int i = 0; i < total_entities; i++)
    {
      for (int endpoint = 0; endpoint < 2; endpoint++)
      {
        for (int d = 0; d < 3; d++)
        {
          const double x = global_coordinates[6 * i + 3 * endpoint + d];
          xyz_min[d] = std::min(xyz_min[d], x);
          xyz_max[d] = std::max(xyz_max[d], x);
        }
      }
    }
    double extent = 0.0;
    for (int d = 0; d < 3; d++)
    {
      extent = std::max(extent, xyz_max[d] - xyz_min[d]);
    }
    MFEM_VERIFY(extent > 0.0, "Degenerate geometry in 2D edge extraction!");
    const double coordinate_tolerance = 1.0e-10 * extent;
    auto GetPointKey = [&](const Point &point)
    {
      PointKey key;
      for (int d = 0; d < 3; d++)
      {
        key[d] = std::llround((point[d] - xyz_min[d]) / coordinate_tolerance);
      }
      return key;
    };

    // Coincident copies of a vertex (crack duplicates displaced by the crack
    // perturbation) carry different coordinates and arrive in rank order. The canonical
    // coordinate is the mean of the distinct copies summed in sorted order, so it is a
    // function of the global mesh only and not of the partition.
    std::map<PointKey, std::set<Point>> distinct_points;
    std::set<SegmentKey> unique_segments;
    for (int i = 0; i < total_entities; i++)
    {
      Point p0, p1;
      std::copy_n(global_coordinates.data() + 6 * i, 3, p0.begin());
      std::copy_n(global_coordinates.data() + 6 * i + 3, 3, p1.begin());
      PointKey k0 = GetPointKey(p0);
      PointKey k1 = GetPointKey(p1);
      distinct_points[k0].insert(p0);
      distinct_points[k1].insert(p1);
      if (k1 < k0)
      {
        std::swap(k0, k1);
      }
      unique_segments.emplace(k0, k1);
    }
    const auto points = CanonicalPointCoordinates(distinct_points);

    // Cracked sides can acquire different nonconforming subdivisions. Split every
    // gathered segment at all canonical vertices which lie on it, then deduplicate the
    // resulting atomic segments. This turns a coarse segment on one side and matching
    // fine segments on the other into the same geometric chain.
    std::vector<std::pair<PointKey, Point>> search_points;
    std::vector<Point> search_coordinates;
    search_points.reserve(points.size());
    search_coordinates.reserve(points.size());
    for (const auto &[key, coordinate] : points)
    {
      search_points.emplace_back(key, coordinate);
      search_coordinates.push_back(coordinate);
    }
    const PointBoxTree point_tree(search_coordinates);
    std::vector<std::size_t> point_candidates;
    std::set<SegmentKey> atomic_segments;
    for (const auto &[k0, k1] : unique_segments)
    {
      const auto &p0 = points.at(k0);
      const auto &p1 = points.at(k1);
      Point direction;
      double length_squared = 0.0;
      for (int d = 0; d < 3; d++)
      {
        direction[d] = p1[d] - p0[d];
        length_squared += direction[d] * direction[d];
      }
      MFEM_VERIFY(length_squared > 0.0, "Degenerate segment in 2D edge extraction!");

      std::vector<std::pair<double, PointKey>> segment_points;
      point_tree.QuerySegment(p0, p1, coordinate_tolerance, point_candidates);
      segment_points.reserve(point_candidates.size());
      for (const std::size_t candidate : point_candidates)
      {
        const auto &[key, point] = search_points[candidate];
        double projection = 0.0;
        for (int d = 0; d < 3; d++)
        {
          projection += (point[d] - p0[d]) * direction[d];
        }
        const double t = projection / length_squared;
        if (t < 0.0 || t > 1.0)
        {
          continue;
        }
        double distance_squared = 0.0;
        for (int d = 0; d < 3; d++)
        {
          const double delta = point[d] - p0[d] - t * direction[d];
          distance_squared += delta * delta;
        }
        if (distance_squared <= coordinate_tolerance * coordinate_tolerance)
        {
          segment_points.emplace_back(t, key);
        }
      }
      std::sort(segment_points.begin(), segment_points.end(),
                [](const auto &a, const auto &b) { return a.first < b.first; });
      for (std::size_t i = 1; i < segment_points.size(); i++)
      {
        PointKey ka = segment_points[i - 1].second;
        PointKey kb = segment_points[i].second;
        if (ka == kb)
        {
          continue;
        }
        if (kb < ka)
        {
          std::swap(ka, kb);
        }
        atomic_segments.emplace(ka, kb);
      }
    }

    std::map<PointKey, int> vertex_incidence;
    for (const auto &[k0, k1] : atomic_segments)
    {
      vertex_incidence[k0]++;
      vertex_incidence[k1]++;
    }

    std::vector<BoundaryEdgeSegment> perimeter;
    perimeter.reserve(vertex_incidence.size());
    for (const auto &[key, incidence] : vertex_incidence)
    {
      if (incidence == 1)
      {
        const Point &point = points.at(key);
        perimeter.push_back({point, point});
      }
    }
    return perimeter;
  }

  using Point = std::array<double, 3>;
  using PointKey = std::array<std::int64_t, 3>;
  using SegmentKey = std::pair<PointKey, PointKey>;

  Point xyz_min = {mfem::infinity(), mfem::infinity(), mfem::infinity()};
  Point xyz_max = {-mfem::infinity(), -mfem::infinity(), -mfem::infinity()};
  for (int i = 0; i < total_entities; i++)
  {
    for (int endpoint = 0; endpoint < 2; endpoint++)
    {
      for (int d = 0; d < 3; d++)
      {
        const double x = global_coordinates[6 * i + 3 * endpoint + d];
        xyz_min[d] = std::min(xyz_min[d], x);
        xyz_max[d] = std::max(xyz_max[d], x);
      }
    }
  }
  double extent = 0.0;
  for (int d = 0; d < 3; d++)
  {
    extent = std::max(extent, xyz_max[d] - xyz_min[d]);
  }
  MFEM_VERIFY(extent > 0.0, "Degenerate geometry in 3D edge extraction!");
  const double coordinate_tolerance = 1.0e-10 * extent;
  auto GetPointKey = [&](const Point &point)
  {
    PointKey key;
    for (int d = 0; d < 3; d++)
    {
      key[d] = std::llround((point[d] - xyz_min[d]) / coordinate_tolerance);
    }
    return key;
  };

  // The adjacent material attribute separates coincident crack sides that retain shared
  // perimeter vertices. Parent vertex ids then connect all conforming and hanging-edge
  // pieces on each side.
  using VertexKey = std::pair<int, HYPRE_BigInt>;
  std::map<VertexKey, int> vertex_indices;
  std::vector<int> parents, ranks;
  auto GetVertexIndex = [&](int side_attribute, HYPRE_BigInt vertex)
  {
    auto [it, inserted] = vertex_indices.try_emplace(VertexKey{side_attribute, vertex},
                                                     static_cast<int>(parents.size()));
    if (inserted)
    {
      parents.push_back(it->second);
      ranks.push_back(0);
    }
    return it->second;
  };
  auto Find = [&](int vertex)
  {
    int root = vertex;
    while (parents[root] != root)
    {
      root = parents[root];
    }
    while (parents[vertex] != vertex)
    {
      const int next = parents[vertex];
      parents[vertex] = root;
      vertex = next;
    }
    return root;
  };
  for (int i = 0; i < total_entities; i++)
  {
    int v0 = GetVertexIndex(global_side_attributes[i], global_keys[2 * i]);
    int v1 = GetVertexIndex(global_side_attributes[i], global_keys[2 * i + 1]);
    int r0 = Find(v0);
    int r1 = Find(v1);
    if (r0 == r1)
    {
      continue;
    }
    if (ranks[r0] < ranks[r1])
    {
      std::swap(r0, r1);
    }
    parents[r1] = r0;
    if (ranks[r0] == ranks[r1])
    {
      ranks[r0]++;
    }
  }

  // Coincident copies of a vertex (crack duplicates displaced by the crack perturbation)
  // carry different coordinates and arrive in rank order. The canonical coordinate of a
  // vertex key is the mean of its distinct copies summed in sorted order, shared by all
  // components, so the perimeter geometry is a function of the global mesh only and not of
  // the partition or of the component numbering.
  struct ComponentData
  {
    std::set<PointKey> points;
    std::vector<SegmentKey> segments;
  };
  std::map<PointKey, std::set<Point>> distinct_points;
  std::map<int, ComponentData> components;
  for (int i = 0; i < total_entities; i++)
  {
    const int component =
        Find(GetVertexIndex(global_side_attributes[i], global_keys[2 * i]));
    auto &data = components[component];
    Point p0, p1;
    std::copy_n(global_coordinates.data() + 6 * i, 3, p0.begin());
    std::copy_n(global_coordinates.data() + 6 * i + 3, 3, p1.begin());
    PointKey k0 = GetPointKey(p0);
    PointKey k1 = GetPointKey(p1);
    distinct_points[k0].insert(p0);
    distinct_points[k1].insert(p1);
    data.points.insert(k0);
    data.points.insert(k1);
    if (k1 < k0)
    {
      std::swap(k0, k1);
    }
    if (k0 != k1)
    {
      data.segments.emplace_back(k0, k1);
    }
  }
  const auto points = CanonicalPointCoordinates(distinct_points);

  std::map<SegmentKey, BoundaryEdgeSegment> unique_perimeter;
  for (auto &[component, data] : components)
  {
    std::vector<std::pair<PointKey, Point>> search_points;
    std::vector<Point> search_coordinates;
    search_points.reserve(data.points.size());
    search_coordinates.reserve(data.points.size());
    for (const auto &key : data.points)
    {
      const auto &coordinate = points.at(key);
      search_points.emplace_back(key, coordinate);
      search_coordinates.push_back(coordinate);
    }
    const PointBoxTree point_tree(search_coordinates);
    std::vector<std::size_t> point_candidates;
    std::map<SegmentKey, int> incidence;
    for (const auto &[k0, k1] : data.segments)
    {
      if (!mesh.Nonconforming())
      {
        incidence[{k0, k1}]++;
        continue;
      }

      const auto &p0 = points.at(k0);
      const auto &p1 = points.at(k1);
      Point direction;
      double length_squared = 0.0;
      for (int d = 0; d < 3; d++)
      {
        direction[d] = p1[d] - p0[d];
        length_squared += direction[d] * direction[d];
      }
      MFEM_VERIFY(length_squared > 0.0, "Degenerate segment in 3D edge extraction!");

      std::vector<std::pair<double, PointKey>> segment_points;
      point_tree.QuerySegment(p0, p1, coordinate_tolerance, point_candidates);
      segment_points.reserve(point_candidates.size());
      for (const std::size_t candidate : point_candidates)
      {
        const auto &[key, point] = search_points[candidate];
        double projection = 0.0;
        for (int d = 0; d < 3; d++)
        {
          projection += (point[d] - p0[d]) * direction[d];
        }
        const double t = projection / length_squared;
        if (t < 0.0 || t > 1.0)
        {
          continue;
        }
        double distance_squared = 0.0;
        for (int d = 0; d < 3; d++)
        {
          const double delta = point[d] - p0[d] - t * direction[d];
          distance_squared += delta * delta;
        }
        if (distance_squared <= coordinate_tolerance * coordinate_tolerance)
        {
          segment_points.emplace_back(t, key);
        }
      }
      std::sort(segment_points.begin(), segment_points.end(),
                [](const auto &a, const auto &b) { return a.first < b.first; });
      for (std::size_t i = 1; i < segment_points.size(); i++)
      {
        PointKey ka = segment_points[i - 1].second;
        PointKey kb = segment_points[i].second;
        if (ka == kb)
        {
          continue;
        }
        if (kb < ka)
        {
          std::swap(ka, kb);
        }
        incidence[{ka, kb}]++;
      }
    }

    for (const auto &[key, count] : incidence)
    {
      if (count % 2 == 0)
      {
        continue;
      }
      unique_perimeter.try_emplace(
          key, BoundaryEdgeSegment{points.at(key.first), points.at(key.second)});
    }
  }

  std::vector<BoundaryEdgeSegment> perimeter;
  perimeter.reserve(unique_perimeter.size());
  for (const auto &[key, segment] : unique_perimeter)
  {
    perimeter.push_back(segment);
  }
  return perimeter;
}

template <class SubMeshT>
void RemapSubMeshAttributes(SubMeshT &submesh)
{
  MFEM_VERIFY(submesh.GetFrom() == mfem::SubMesh::From::Boundary,
              "RemapSubMeshAttributes requires a boundary ParSubMesh!");

  const auto &parent = *submesh.GetParent();
  const mfem::Array<int> &parent_elem_map = submesh.GetParentElementIDMap();

  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  for (int i = 0; i < submesh.GetNE(); i++)
  {
    int parent_bdr_elem = parent_elem_map[i];
    GetBdrElementNeighborTransforms(parent_bdr_elem, parent, FET, T1, T2);
    // Use the neighboring domain element's attribute. For internal boundaries, use the
    // element with the lower attribute (same convention as Palace's mesh.cpp).
    int nbr_attr = FET.Elem1->Attribute;
    if (FET.Elem2 && FET.Elem2->Attribute < nbr_attr)
    {
      nbr_attr = FET.Elem2->Attribute;
    }
    submesh.SetAttribute(i, nbr_attr);
  }
  // Refresh the cached distinct-attribute array to match the rewritten per-element
  // attributes.
  submesh.SetAttributes();
}

namespace
{

// The submesh boundary edges and parent boundary face edges matched below can be owned by
// different processes, and on a nonconforming mesh one can contain the other rather than
// equal it. Neither the ParMesh vertex or edge numbering, nor the NCMesh node ids, nor the
// slave/master classification of edges (which only reflects the elements a process sees)
// identify an edge consistently across processes after parallel refinement and
// rebalancing, so edges are matched geometrically: an edge contains another if the
// endpoints of the other lie on it. This is tested on the process which owns the
// containing edge, where its exact (possibly curved) geometry is available, against the
// endpoints of the edges of all processes. Each matching is done in both directions, once
// with each set of edges gathered.

// Tolerance of the containment test, relative to the edge lengths. The two sides of a
// cracked internal boundary are only separated by CrackDisplacementFactor (by default
// 1.0e-12) times the mesh size, so they match as one.
constexpr double EDGE_REL_TOL = 1.0e-6;

// The exact geometry of a mesh edge, for testing whether points lie on it.
class EdgeCurve
{
private:
  int sdim, order;
  mutable mfem::IsoparametricTransformation T;
  mutable mfem::IntegrationPoint ip;
  // Points at the parameters k / (2 order), k = 0, ..., 2 order.
  std::vector<double> samples;

  void Eval(double t, double *x) const
  {
    ip.x = t;
    mfem::Vector xv(x, sdim);
    T.Transform(ip, xv);
  }

public:
  std::array<double, 3> bb_min = {0.0, 0.0, 0.0}, bb_max = {0.0, 0.0, 0.0};
  double length = 0.0;  // Distance between the endpoints

  EdgeCurve(const mfem::Mesh &mesh, int edge) : sdim(mesh.SpaceDimension())
  {
    // Use the edge transformation rather than the vertex coordinates, which are not kept
    // up to date with the nodes of a mesh with a nodal grid function.
    mesh.GetEdgeTransformation(edge, &T);
    order = std::max(T.GetFE()->GetOrder(), 1);
    const int n = 2 * order + 1;
    samples.resize(static_cast<std::size_t>(n) * sdim);
    for (int k = 0; k < n; k++)
    {
      Eval(static_cast<double>(k) / (n - 1), samples.data() + k * sdim);
    }
    double l2 = 0.0;
    for (int d = 0; d < sdim; d++)
    {
      const double c = samples[(n - 1) * sdim + d] - samples[d];
      l2 += c * c;
    }
    length = std::sqrt(l2);
    // The bounding box of the samples, enlarged to contain the curve between them.
    const double margin = (order > 1 ? 0.25 : EDGE_REL_TOL) * length;
    for (int d = 0; d < sdim; d++)
    {
      bb_min[d] = mfem::infinity();
      bb_max[d] = -mfem::infinity();
      for (int k = 0; k < n; k++)
      {
        bb_min[d] = std::min(bb_min[d], samples[k * sdim + d]);
        bb_max[d] = std::max(bb_max[d], samples[k * sdim + d]);
      }
      bb_min[d] -= margin;
      bb_max[d] += margin;
    }
  }

  const double *Point(int k) const { return samples.data() + k * sdim; }
  const double *Endpoint(int k) const { return Point(k == 0 ? 0 : 2 * order); }

  // Distance from a point to the curve: closest sample, then Gauss-Newton on the edge
  // parameter, which converges in one step for straight edges.
  double Distance(const double *p) const
  {
    const int n = 2 * order + 1;
    auto Dist2 = [this, p](const double *x)
    {
      double d2 = 0.0;
      for (int d = 0; d < sdim; d++)
      {
        d2 += (x[d] - p[d]) * (x[d] - p[d]);
      }
      return d2;
    };
    int k0 = 0;
    for (int k = 1; k < n; k++)
    {
      if (Dist2(Point(k)) < Dist2(Point(k0)))
      {
        k0 = k;
      }
    }
    double t = static_cast<double>(k0) / (n - 1);
    std::array<double, 3> x;
    for (int it = 0; it < 20; it++)
    {
      Eval(t, x.data());
      T.SetIntPoint(&ip);
      const auto &J = T.Jacobian();
      double g = 0.0, h = 0.0;
      for (int d = 0; d < sdim; d++)
      {
        g += J(d, 0) * (x[d] - p[d]);
        h += J(d, 0) * J(d, 0);
      }
      if (h <= 0.0)
      {
        break;
      }
      const double t_new = std::clamp(t - g / h, 0.0, 1.0);
      const bool converged = std::abs(t_new - t) < 1.0e-14;
      t = t_new;
      if (converged)
      {
        break;
      }
    }
    Eval(t, x.data());
    return std::sqrt(Dist2(x.data()));
  }

  // Whether the edge with the given endpoints and length lies on this edge.
  bool Contains(const double *p0, const double *p1, double other_length) const
  {
    const double tol = EDGE_REL_TOL * std::max(length, other_length);
    return Distance(p0) <= tol && Distance(p1) <= tol;
  }
};

// A set of edges given by their endpoints (two points of the space dimension each), with
// a search for the edges whose bounding box overlaps a given box. The bounding boxes are
// those of the endpoints, unless given (min and max corners of each edge in turn).
class EdgeSearch
{
private:
  int sdim, axis = 0;
  std::vector<double> pts, bb_min, bb_max, length, sorted_min;
  std::vector<int> order;
  double max_extent = 0.0;

public:
  // Global bounding box of the endpoints, and a tolerance for box tests relative to its
  // size.
  std::vector<double> glob_min, glob_max;
  double bb_tol = 0.0;

  EdgeSearch(std::vector<double> &&points, int sdim, const std::vector<double> &boxes = {})
    : sdim(sdim), pts(std::move(points)), glob_min(sdim, mfem::infinity()),
      glob_max(sdim, -mfem::infinity())
  {
    const int n = Size();
    MFEM_VERIFY(boxes.empty() || boxes.size() == static_cast<std::size_t>(n) * 2 * sdim,
                "Invalid edge bounding boxes!");
    bb_min.resize(static_cast<std::size_t>(n) * sdim);
    bb_max.resize(static_cast<std::size_t>(n) * sdim);
    length.resize(n);
    for (int i = 0; i < n; i++)
    {
      const double *p = Endpoint(i, 0), *q = Endpoint(i, 1);
      double l2 = 0.0;
      for (int d = 0; d < sdim; d++)
      {
        bb_min[i * sdim + d] =
            boxes.empty() ? std::min(p[d], q[d]) : boxes[2 * i * sdim + d];
        bb_max[i * sdim + d] =
            boxes.empty() ? std::max(p[d], q[d]) : boxes[(2 * i + 1) * sdim + d];
        glob_min[d] = std::min(glob_min[d], bb_min[i * sdim + d]);
        glob_max[d] = std::max(glob_max[d], bb_max[i * sdim + d]);
        l2 += (q[d] - p[d]) * (q[d] - p[d]);
      }
      length[i] = std::sqrt(l2);
    }
    double extent = 0.0;
    for (int d = 0; d < sdim && n > 0; d++)
    {
      if (glob_max[d] - glob_min[d] > extent)
      {
        extent = glob_max[d] - glob_min[d];
        axis = d;
      }
    }
    bb_tol = 1.0e-8 * extent;
    order.resize(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [this](int a, int b)
              { return bb_min[a * this->sdim + axis] < bb_min[b * this->sdim + axis]; });
    sorted_min.resize(n);
    for (int j = 0; j < n; j++)
    {
      sorted_min[j] = bb_min[order[j] * sdim + axis];
      max_extent = std::max(max_extent, bb_max[order[j] * sdim + axis] - sorted_min[j]);
    }
  }

  int Size() const { return static_cast<int>(pts.size()) / (2 * sdim); }
  const double *Endpoint(int i, int k) const
  {
    return pts.data() + (static_cast<std::size_t>(i) * 2 + k) * sdim;
  }
  double Length(int i) const { return length[i]; }

  // Whether a box overlaps the global bounding box.
  bool Overlaps(const double *q_min, const double *q_max) const
  {
    for (int d = 0; d < sdim; d++)
    {
      if (q_max[d] < glob_min[d] - bb_tol || q_min[d] > glob_max[d] + bb_tol)
      {
        return false;
      }
    }
    return Size() > 0;
  }

  // Call f(i) for the edges whose endpoints' bounding box overlaps the given box.
  template <typename F>
  void ForEachCandidate(const double *q_min, const double *q_max, F &&f) const
  {
    auto it = std::lower_bound(sorted_min.begin(), sorted_min.end(),
                               q_min[axis] - max_extent - bb_tol);
    for (auto j = static_cast<int>(it - sorted_min.begin());
         j < Size() && sorted_min[j] <= q_max[axis] + bb_tol; j++)
    {
      const int i = order[j];
      bool overlap = true;
      for (int d = 0; d < sdim && overlap; d++)
      {
        overlap = bb_max[i * sdim + d] >= q_min[d] - bb_tol &&
                  bb_min[i * sdim + d] <= q_max[d] + bb_tol;
      }
      if (overlap)
      {
        f(i);
      }
    }
  }
};

// Gather the given values from all processes, returning them concatenated in order of rank
// and the offsets of the values of each rank.
template <typename T>
std::vector<T> GatherAll(const std::vector<T> &local, MPI_Comm comm,
                         std::vector<int> *offsets = nullptr)
{
  const int size = Mpi::Size(comm);
  const int count = static_cast<int>(local.size());
  std::vector<int> counts(size), displs(size);
  Mpi::Allgather(1, &count, counts.data(), comm);
  int total = 0;
  for (int r = 0; r < size; r++)
  {
    displs[r] = total;
    total += counts[r];
  }
  std::vector<T> all(total);
  Mpi::Allgatherv(count, local.data(), all.data(), counts.data(), displs.data(), comm);
  if (offsets)
  {
    offsets->assign(displs.begin(), displs.end());
    offsets->push_back(total);
  }
  return all;
}

// The curve (in parent coordinates) of a submesh edge: the submesh coordinates may already
// have been projected to 2D.
template <class SubMeshT>
EdgeCurve GetSubMeshEdgeCurve(const SubMeshT &submesh, int submesh_edge)
{
  const mfem::Array<int> &parent_edge_map = submesh.GetParentEdgeIDMap();
  MFEM_VERIFY(submesh_edge >= 0 && submesh_edge < parent_edge_map.Size() &&
                  parent_edge_map[submesh_edge] >= 0,
              "Submesh edge has no parent edge!");
  return EdgeCurve(*submesh.GetParent(), parent_edge_map[submesh_edge]);
}

void AppendEndpoints(const EdgeCurve &curve, int sdim, std::vector<double> &pts)
{
  for (int k = 0; k < 2; k++)
  {
    pts.insert(pts.end(), curve.Endpoint(k), curve.Endpoint(k) + sdim);
  }
}

void AppendBoundingBox(const EdgeCurve &curve, int sdim, std::vector<double> &boxes)
{
  boxes.insert(boxes.end(), curve.bb_min.begin(), curve.bb_min.begin() + sdim);
  boxes.insert(boxes.end(), curve.bb_max.begin(), curve.bb_max.begin() + sdim);
}

// Whether both endpoints of an edge lie in a box, within a tolerance.
bool EndpointsInside(const EdgeCurve &curve, int sdim, const std::vector<double> &q_min,
                     const std::vector<double> &q_max, double tol)
{
  for (int k = 0; k < 2; k++)
  {
    for (int d = 0; d < sdim; d++)
    {
      const double x = curve.Endpoint(k)[d];
      if (x < q_min[d] - tol || x > q_max[d] + tol)
      {
        return false;
      }
    }
  }
  return true;
}

// The local edges of the parent boundary faces with the given attributes, as (edge,
// attribute) pairs with each pair listed once.
template <typename AttrFilter>
std::vector<std::pair<int, int>> GetParentBoundaryEdges(const mfem::Mesh &parent,
                                                        AttrFilter &&keep)
{
  std::set<std::pair<int, int>> edge_attrs;
  mfem::Array<int> edges, orientations;
  for (int be = 0; be < parent.GetNBE(); be++)
  {
    const int attr = parent.GetBdrAttribute(be);
    if (!keep(attr))
    {
      continue;
    }
    parent.GetBdrElementEdges(be, edges, orientations);
    for (int edge : edges)
    {
      edge_attrs.insert({edge, attr});
    }
  }
  return {edge_attrs.begin(), edge_attrs.end()};
}

}  // namespace

template <class SubMeshT>
void RemapSubMeshBdrAttributes(SubMeshT &submesh, const mfem::Array<int> &surface_attrs)
{
  MFEM_VERIFY(submesh.GetFrom() == mfem::SubMesh::From::Boundary,
              "RemapSubMeshBdrAttributes requires a boundary submesh!");

  // Give each submesh boundary (perimeter) edge the attribute of the parent boundary face
  // it lies on, other than the selected surface itself. If several physical boundaries
  // meet at the same edge, choose the smallest attribute deterministically; an edge with
  // no adjacent non-surface parent boundary keeps MFEM's generated attribute (it can be an
  // artificial NC submesh boundary). The edges are matched geometrically, see above.
  const auto &parent = *submesh.GetParent();
  MPI_Comm comm = GetSubMeshComm(submesh);
  const int sdim = parent.SpaceDimension();
  std::unordered_set<int> surface_attr_set(surface_attrs.begin(), surface_attrs.end());

  // Gather the endpoints and bounding boxes of the submesh boundary edges.
  const int nbe = submesh.GetNBE();
  std::vector<double> local_sub_pts, local_sub_boxes;
  local_sub_pts.reserve(static_cast<std::size_t>(nbe) * 2 * sdim);
  local_sub_boxes.reserve(static_cast<std::size_t>(nbe) * 2 * sdim);
  for (int sbe = 0; sbe < nbe; sbe++)
  {
    const EdgeCurve sub = GetSubMeshEdgeCurve(submesh, submesh.GetBdrElementFaceIndex(sbe));
    AppendEndpoints(sub, sdim, local_sub_pts);
    AppendBoundingBox(sub, sdim, local_sub_boxes);
  }
  std::vector<int> sub_offsets;
  const EdgeSearch sub_edges(GatherAll(local_sub_pts, comm, &sub_offsets), sdim,
                             GatherAll(local_sub_boxes, comm));
  const int nedges = sub_edges.Size();
  if (nedges == 0)
  {
    return;
  }
  const int offset = sub_offsets[Mpi::Rank(comm)] / (2 * sdim);
  std::vector<int> attr(nedges, std::numeric_limits<int>::max());

  // Submesh edges lying on local parent boundary face edges, and gather the endpoints of
  // the parent boundary face edges lying on the surface for the converse.
  std::vector<double> local_wall_pts;
  std::vector<int> local_wall_attrs;
  for (const auto &edge_attr :
       GetParentBoundaryEdges(parent, [&](int a) { return !surface_attr_set.contains(a); }))
  {
    // Not a structured binding, which OpenMP does not support capturing in the lambda.
    const int be_attr = edge_attr.second;
    const EdgeCurve wall(parent, edge_attr.first);
    if (!sub_edges.Overlaps(wall.bb_min.data(), wall.bb_max.data()))
    {
      continue;
    }
    sub_edges.ForEachCandidate(wall.bb_min.data(), wall.bb_max.data(),
                               [&](int i)
                               {
                                 if (be_attr < attr[i] &&
                                     wall.Contains(sub_edges.Endpoint(i, 0),
                                                   sub_edges.Endpoint(i, 1),
                                                   sub_edges.Length(i)))
                                 {
                                   attr[i] = be_attr;
                                 }
                               });
    if (EndpointsInside(wall, sdim, sub_edges.glob_min, sub_edges.glob_max,
                        sub_edges.bb_tol))
    {
      AppendEndpoints(wall, sdim, local_wall_pts);
      local_wall_attrs.push_back(be_attr);
    }
  }

  // Parent boundary face edges lying on local submesh boundary edges.
  const std::vector<int> wall_attrs = GatherAll(local_wall_attrs, comm);
  const EdgeSearch walls(GatherAll(local_wall_pts, comm), sdim);
  for (int sbe = 0; sbe < nbe && walls.Size() > 0; sbe++)
  {
    const EdgeCurve sub = GetSubMeshEdgeCurve(submesh, submesh.GetBdrElementFaceIndex(sbe));
    int &a = attr[offset + sbe];
    walls.ForEachCandidate(
        sub.bb_min.data(), sub.bb_max.data(),
        [&](int i)
        {
          if (wall_attrs[i] < a &&
              sub.Contains(walls.Endpoint(i, 0), walls.Endpoint(i, 1), walls.Length(i)))
          {
            a = wall_attrs[i];
          }
        });
  }
  Mpi::GlobalMin(nedges, attr.data(), comm);

  for (int sbe = 0; sbe < nbe; sbe++)
  {
    if (attr[offset + sbe] != std::numeric_limits<int>::max())
    {
      submesh.SetBdrAttribute(sbe, attr[offset + sbe]);
    }
  }

  // Do not touch submesh.bdr_attributes directly: modifying it on a ParSubMesh can
  // corrupt internal MFEM state. RebuildCeedAttributes reads per-element attributes.
}

template <class SubMeshT>
void AddSubMeshInternalBoundaryElements(SubMeshT &submesh,
                                        const mfem::Array<int> &surface_attrs,
                                        const std::vector<int> &internal_bdr_attrs)
{
  MFEM_VERIFY(submesh.GetFrom() == mfem::SubMesh::From::Boundary,
              "AddSubMeshInternalBoundaryElements requires a boundary submesh!");
  if (internal_bdr_attrs.empty())
  {
    return;
  }

  // Add a submesh boundary element on each interior submesh edge lying on a parent
  // boundary face with one of the given attributes (for example an uncracked PEC sheet
  // crossing the surface), with the smallest such attribute. The edges are matched
  // geometrically, see above. On a nonconforming submesh, boundary elements are only
  // added on conforming and slave edges, not on master edges (whose essential degrees of
  // freedom follow from their slaves). An edge shared by several processes is added by
  // the lowest of them, so that it is only integrated over once.
  const auto &parent = *submesh.GetParent();
  MPI_Comm comm = GetSubMeshComm(submesh);
  const int rank = Mpi::Rank(comm);
  const int sdim = parent.SpaceDimension();
  std::unordered_set<int> surface_attr_set(surface_attrs.begin(), surface_attrs.end());
  std::unordered_set<int> internal_attr_set;
  for (int a : internal_bdr_attrs)
  {
    if (!surface_attr_set.contains(a))
    {
      internal_attr_set.insert(a);
    }
  }

  // Candidate submesh edges: interior (not already boundary), non-master edges.
  std::unordered_set<int> bdr_edges;
  for (int sbe = 0; sbe < submesh.GetNBE(); sbe++)
  {
    bdr_edges.insert(submesh.GetBdrElementFaceIndex(sbe));
  }
  std::vector<int> cand_edges;
  std::vector<double> glob_min(sdim, mfem::infinity()), glob_max(sdim, -mfem::infinity());
  for (int e = 0; e < submesh.GetNEdges(); e++)
  {
    const EdgeCurve curve = GetSubMeshEdgeCurve(submesh, e);
    for (int d = 0; d < sdim; d++)
    {
      glob_min[d] = std::min(glob_min[d], curve.bb_min[d]);
      glob_max[d] = std::max(glob_max[d], curve.bb_max[d]);
    }
    if (bdr_edges.contains(e) ||
        (submesh.Nonconforming() && submesh.GetFaceInformation(e).IsNonconformingCoarse()))
    {
      continue;
    }
    cand_edges.push_back(e);
  }
  Mpi::GlobalMin(sdim, glob_min.data(), comm);
  Mpi::GlobalMax(sdim, glob_max.data(), comm);
  double extent = 0.0;
  for (int d = 0; d < sdim; d++)
  {
    extent = std::max(extent, glob_max[d] - glob_min[d]);
  }
  const double bb_tol = 1.0e-8 * extent;

  // Gather the endpoints of the internal boundary face edges lying on the surface.
  const auto internal_edges =
      GetParentBoundaryEdges(parent, [&](int a) { return internal_attr_set.contains(a); });
  std::vector<double> local_wall_pts, local_wall_boxes;
  std::vector<int> local_wall_attrs;
  for (const auto &[edge, be_attr] : internal_edges)
  {
    const EdgeCurve wall(parent, edge);
    if (EndpointsInside(wall, sdim, glob_min, glob_max, bb_tol))
    {
      AppendEndpoints(wall, sdim, local_wall_pts);
      AppendBoundingBox(wall, sdim, local_wall_boxes);
      local_wall_attrs.push_back(be_attr);
    }
  }
  const std::vector<int> wall_attrs = GatherAll(local_wall_attrs, comm);
  const EdgeSearch walls(GatherAll(local_wall_pts, comm), sdim,
                         GatherAll(local_wall_boxes, comm));
  if (walls.Size() == 0)
  {
    return;
  }

  // Internal boundary edges lying on local candidate edges, and gather the endpoints of the
  // candidate edges near internal boundary edges (whose bounding boxes overlap) for the
  // converse.
  std::vector<int> match_attr(cand_edges.size(), std::numeric_limits<int>::max());
  std::vector<double> local_near_pts;
  std::vector<int> local_near;
  std::vector<double> q_min(sdim), q_max(sdim);
  for (std::size_t j = 0; j < cand_edges.size(); j++)
  {
    const EdgeCurve cand = GetSubMeshEdgeCurve(submesh, cand_edges[j]);
    bool near = false;
    walls.ForEachCandidate(
        cand.bb_min.data(), cand.bb_max.data(),
        [&](int i)
        {
          near = true;
          if (wall_attrs[i] < match_attr[j] &&
              cand.Contains(walls.Endpoint(i, 0), walls.Endpoint(i, 1), walls.Length(i)))
          {
            match_attr[j] = wall_attrs[i];
          }
        });
    if (near)
    {
      AppendEndpoints(cand, sdim, local_near_pts);
      local_near.push_back(static_cast<int>(j));
    }
  }

  // Candidate edges lying on local internal boundary edges.
  std::vector<int> near_offsets;
  const EdgeSearch near_edges(GatherAll(local_near_pts, comm, &near_offsets), sdim);
  std::vector<int> near_attr(near_edges.Size(), std::numeric_limits<int>::max());
  for (const auto &edge_attr : internal_edges)
  {
    // Not a structured binding, which OpenMP does not support capturing in the lambda.
    const int be_attr = edge_attr.second;
    const EdgeCurve wall(parent, edge_attr.first);
    if (!near_edges.Overlaps(wall.bb_min.data(), wall.bb_max.data()))
    {
      continue;
    }
    near_edges.ForEachCandidate(wall.bb_min.data(), wall.bb_max.data(),
                                [&](int i)
                                {
                                  if (be_attr < near_attr[i] &&
                                      wall.Contains(near_edges.Endpoint(i, 0),
                                                    near_edges.Endpoint(i, 1),
                                                    near_edges.Length(i)))
                                  {
                                    near_attr[i] = be_attr;
                                  }
                                });
  }
  Mpi::GlobalMin(static_cast<int>(near_attr.size()), near_attr.data(), comm);
  const int near_offset = near_offsets[rank] / (2 * sdim);
  for (std::size_t k = 0; k < local_near.size(); k++)
  {
    match_attr[local_near[k]] =
        std::min(match_attr[local_near[k]], near_attr[near_offset + k]);
  }

  // Each edge is added by the lowest process on which it matched.
  std::vector<double> local_match_pts;
  std::vector<int> local_matches;
  for (std::size_t j = 0; j < cand_edges.size(); j++)
  {
    if (match_attr[j] != std::numeric_limits<int>::max())
    {
      local_matches.push_back(static_cast<int>(j));
      AppendEndpoints(GetSubMeshEdgeCurve(submesh, cand_edges[j]), sdim, local_match_pts);
    }
  }
  std::vector<int> match_offsets;
  const EdgeSearch all_matches(GatherAll(local_match_pts, comm, &match_offsets), sdim);
  std::vector<int> match_rank(all_matches.Size());
  for (int r = 0; r < Mpi::Size(comm); r++)
  {
    for (int i = match_offsets[r] / (2 * sdim); i < match_offsets[r + 1] / (2 * sdim); i++)
    {
      match_rank[i] = r;
    }
  }
  mfem::Array<mfem::Element *> new_bdr_elems;
  mfem::Array<int> new_be_to_face;
  mfem::Array<int> edge_verts;
  const int match_offset = match_offsets[rank] / (2 * sdim);
  for (std::size_t k = 0; k < local_matches.size(); k++)
  {
    const int j = local_matches[k];
    const int self = match_offset + static_cast<int>(k);
    const double *p0 = all_matches.Endpoint(self, 0), *p1 = all_matches.Endpoint(self, 1);
    const double tol = EDGE_REL_TOL * all_matches.Length(self);
    for (int d = 0; d < sdim; d++)
    {
      q_min[d] = std::min(p0[d], p1[d]);
      q_max[d] = std::max(p0[d], p1[d]);
    }
    bool owner = true;
    all_matches.ForEachCandidate(
        q_min.data(), q_max.data(),
        [&](int i)
        {
          if (match_rank[i] >= rank || !owner)
          {
            return;
          }
          // The same edge, with its endpoints in either order.
          auto Close = [&](const double *a, const double *b)
          {
            double d2 = 0.0;
            for (int d = 0; d < sdim; d++)
            {
              d2 += (a[d] - b[d]) * (a[d] - b[d]);
            }
            return std::sqrt(d2) <= tol;
          };
          const double *q0 = all_matches.Endpoint(i, 0), *q1 = all_matches.Endpoint(i, 1);
          owner = !((Close(p0, q0) && Close(p1, q1)) || (Close(p0, q1) && Close(p1, q0)));
        });
    if (!owner)
    {
      continue;
    }
    submesh.GetEdgeVertices(cand_edges[j], edge_verts);
    new_bdr_elems.Append(new mfem::Segment(edge_verts[0], edge_verts[1], match_attr[j]));
    new_be_to_face.Append(cand_edges[j]);
  }
  if (new_bdr_elems.Size() > 0)
  {
    // AddBdrElements adds the elements with their topology mapping, avoiding
    // FinalizeTopology (which deadlocks on a ParSubMesh).
    submesh.AddBdrElements(new_bdr_elems, new_be_to_face);
  }
}

mfem::Vector ProjectSubmeshTo2D(mfem::Mesh &submesh, mfem::Vector &centroid,
                                mfem::Vector &e1, mfem::Vector &e2)
{
  MFEM_VERIFY(submesh.Dimension() == 2 && submesh.SpaceDimension() == 3,
              "ProjectSubmeshTo2D requires a 2D submesh with 3D ambient coordinates!");

  // Serial operation on the pre-partitioned mesh: compute the normal locally (no MPI
  // reductions), build the tangent frame into the caller-owned outputs (centroid, e1,
  // e2), then rewrite node coordinates in place.
  mfem::Vector normal = GetSurfaceNormal(submesh);

  // Build an orthonormal tangent frame (e1, e2) perpendicular to the normal.
  // Choose e1 as the cross product of normal with the axis most perpendicular to it.
  e1.SetSize(3);
  e2.SetSize(3);
  {
    // Pick the coordinate axis least aligned with the normal.
    int min_idx = 0;
    double min_val = std::abs(normal(0));
    for (int d = 1; d < 3; d++)
    {
      if (std::abs(normal(d)) < min_val)
      {
        min_val = std::abs(normal(d));
        min_idx = d;
      }
    }
    mfem::Vector axis(3);
    axis = 0.0;
    axis(min_idx) = 1.0;

    // e1 = normalize(axis x normal)
    e1(0) = axis(1) * normal(2) - axis(2) * normal(1);
    e1(1) = axis(2) * normal(0) - axis(0) * normal(2);
    e1(2) = axis(0) * normal(1) - axis(1) * normal(0);
    e1 /= e1.Norml2();

    // e2 = normal x e1
    e2(0) = normal(1) * e1(2) - normal(2) * e1(1);
    e2(1) = normal(2) * e1(0) - normal(0) * e1(2);
    e2(2) = normal(0) * e1(1) - normal(1) * e1(0);
    e2 /= e2.Norml2();
  }

  // Compute the centroid of all submesh vertices. Serial — no MPI reduction needed.
  centroid.SetSize(3);
  centroid = 0.0;
  const int nv = submesh.GetNV();
  for (int i = 0; i < nv; i++)
  {
    const double *v = submesh.GetVertex(i);
    for (int d = 0; d < 3; d++)
    {
      centroid(d) += v[d];
    }
  }
  if (nv > 0)
  {
    centroid /= nv;
  }

  // Read the 3D node coordinates, project to 2D, then rebuild the mesh with 2D nodes.
  // We read all coordinates first, then use SetCurvature to rebuild with SpaceDim=2.
  {
    // Determine the mesh curvature order from the existing nodes.
    int mesh_order = 1;
    if (submesh.GetNodes() && submesh.GetNE() > 0)
    {
      mesh_order = submesh.GetNodes()->FESpace()->GetMaxElementOrder();
    }

    // Read all 3D node coordinates. For high-order meshes, nodes includes interior DOFs;
    // for linear meshes with nodes, it's just vertices.
    mfem::GridFunction *nodes3d = submesh.GetNodes();
    const int sdim = submesh.SpaceDimension();
    std::vector<std::array<double, 2>> projected;

    if (nodes3d)
    {
      const int npts = nodes3d->Size() / sdim;
      projected.resize(npts);
      for (int i = 0; i < npts; i++)
      {
        double coords[3] = {0.0, 0.0, 0.0};
        for (int d = 0; d < sdim; d++)
        {
          // Handle both byNODES and byVDIM ordering.
          int idx = (nodes3d->FESpace()->GetOrdering() == mfem::Ordering::byNODES)
                        ? d * npts + i
                        : i * sdim + d;
          coords[d] = (*nodes3d)(idx);
        }
        double dx = coords[0] - centroid(0);
        double dy = coords[1] - centroid(1);
        double dz = coords[2] - centroid(2);
        projected[i][0] = dx * e1(0) + dy * e1(1) + dz * e1(2);
        projected[i][1] = dx * e2(0) + dy * e2(1) + dz * e2(2);
      }
    }
    else
    {
      projected.resize(nv);
      for (int i = 0; i < nv; i++)
      {
        const double *v = submesh.GetVertex(i);
        double dx = v[0] - centroid(0);
        double dy = v[1] - centroid(1);
        double dz = v[2] - centroid(2);
        projected[i][0] = dx * e1(0) + dy * e1(1) + dz * e1(2);
        projected[i][1] = dx * e2(0) + dy * e2(1) + dz * e2(2);
      }
    }

    // Rebuild the mesh with 2D coordinates. SetCurvature creates a new Nodes
    // GridFunction with the specified vdim (SpaceDim). Extraction runs on a rank that
    // holds the serial mesh, so submesh.GetNE() > 0 is required.
    MFEM_VERIFY(submesh.GetNE() > 0,
                "ProjectSubmeshTo2D called on an empty mesh — extraction must run on a "
                "rank that holds the serial mesh!");
    submesh.SetCurvature(mesh_order, false, 2, mfem::Ordering::byNODES);
    mfem::GridFunction *nodes2d = submesh.GetNodes();
    const int npts = static_cast<int>(projected.size());
    MFEM_VERIFY(nodes2d->Size() == 2 * npts,
                "ProjectSubmeshTo2D: mismatch between projected points ("
                    << npts << ") and new nodes size (" << nodes2d->Size() << ")!");
    for (int i = 0; i < npts; i++)
    {
      (*nodes2d)(0 * npts + i) = projected[i][0];
      (*nodes2d)(1 * npts + i) = projected[i][1];
    }
  }

  MFEM_VERIFY(submesh.SpaceDimension() == 2,
              "ProjectSubmeshTo2D: SpaceDimension should be 2 after projection!");
  return normal;
}

std::unique_ptr<mfem::Mesh> RebuildNonconformingMesh(const mfem::Mesh &orig)
{
  MFEM_VERIFY(orig.Nonconforming() && orig.Dimension() == 2 &&
                  !dynamic_cast<const mfem::ParMesh *>(&orig),
              "RebuildNonconformingMesh requires a serial 2D nonconforming mesh!");
  const int sdim = orig.SpaceDimension();
  auto mesh =
      std::make_unique<mfem::Mesh>(2, orig.GetNV(), orig.GetNE(), orig.GetNBE(), sdim);

  // Vertex coordinates from the nodes: the vertex coordinates of a nonconforming SubMesh
  // do not follow its vertex numbering.
  for (int i = 0; i < orig.GetNV(); i++)
  {
    double x[3] = {0.0, 0.0, 0.0};
    orig.GetNode(i, x);
    mesh->AddVertex(x);
  }
  for (int i = 0; i < orig.GetNE(); i++)
  {
    mesh->AddElement(orig.GetElement(i)->Duplicate(mesh.get()));
  }
  for (int i = 0; i < orig.GetNBE(); i++)
  {
    mesh->AddBdrElement(orig.GetBdrElement(i)->Duplicate(mesh.get()));
  }

  // MFEM keeps the attribute of a boundary edge refined on one side on its master edge
  // (which has no boundary element), and passes it on to the children of the master when
  // the elements on its unrefined side are refined. Add the missing boundary elements of
  // the master and slave edges of a master with a boundary element on any of them: the
  // nonconforming mesh keeps their attributes, but only the boundary elements of the
  // slaves.
  auto &edge_list = orig.ncmesh->GetEdgeList();
  mfem::Array<int> v;
  {
    std::unordered_map<int, int> edge_attr;
    for (int i = 0; i < orig.GetNBE(); i++)
    {
      edge_attr[orig.GetBdrElementFaceIndex(i)] = orig.GetBdrAttribute(i);
    }
    for (const auto &master : edge_list.masters)
    {
      int attr = 0;
      auto Visit = [&](int edge)
      {
        auto it = edge_attr.find(edge);
        if (it != edge_attr.end())
        {
          MFEM_VERIFY(attr == 0 || attr == it->second,
                      "Different boundary attributes on the edges of a nonconforming "
                      "master edge!");
          attr = it->second;
        }
      };
      Visit(master.index);
      for (int s = master.slaves_begin; s < master.slaves_end; s++)
      {
        Visit(edge_list.slaves[s].index);
      }
      if (attr == 0)
      {
        continue;
      }
      auto Add = [&](int edge)
      {
        if (edge_attr.count(edge) == 0)
        {
          orig.GetEdgeVertices(edge, v);
          mesh->AddBdrSegment(v[0], v[1], attr);
        }
      };
      Add(master.index);
      for (int s = master.slaves_begin; s < master.slaves_end; s++)
      {
        Add(edge_list.slaves[s].index);
      }
    }
  }

  // The hanging vertices are the vertices of the slaves of a master edge in its interior.
  // Their positions along the master edge follow from the reference coordinates of the
  // slaves (exact dyadic numbers), starting from the endpoints of the master in the
  // orientation for which they are consistent. A vertex at k / 2^l (k odd) bisects the
  // edge between the vertices at (k - 1) / 2^l and (k + 1) / 2^l.
  constexpr int max_level = 30;
  constexpr double tol = 1.0e-12;
  const auto &point_matrices = edge_list.point_matrices[mfem::Geometry::SEGMENT];
  std::vector<std::array<int, 4>> parents;  // Level, vertex, parent vertices
  for (const auto &master : edge_list.masters)
  {
    orig.GetEdgeVertices(master.index, v);
    const int a = v[0], b = v[1];
    std::unordered_map<int, double> pos;
    bool consistent = false;
    for (int orientation = 0; orientation < 2 && !consistent; orientation++)
    {
      pos = {{a, orientation ? 1.0 : 0.0}, {b, orientation ? 0.0 : 1.0}};
      consistent = true;
      for (bool changed = true; changed && consistent;)
      {
        changed = false;
        for (int s = master.slaves_begin; s < master.slaves_end && consistent; s++)
        {
          const auto &slave = edge_list.slaves[s];
          const auto &pm = *point_matrices[slave.matrix];
          orig.GetEdgeVertices(slave.index, v);
          auto it0 = pos.find(v[0]), it1 = pos.find(v[1]);
          if (it0 == pos.end() && it1 == pos.end())
          {
            continue;
          }
          const int known = (it0 != pos.end()) ? 0 : 1;
          const double t = (known == 0) ? it0->second : it1->second;
          const double t_other = (std::abs(t - pm(0, 0)) < tol)   ? pm(0, 1)
                                 : (std::abs(t - pm(0, 1)) < tol) ? pm(0, 0)
                                                                  : -1.0;
          if (t_other < 0.0)
          {
            consistent = false;
          }
          else if (it0 == pos.end() || it1 == pos.end())
          {
            pos[v[1 - known]] = t_other;
            changed = true;
          }
          else if (std::abs(pos[v[1 - known]] - t_other) >= tol)
          {
            consistent = false;
          }
        }
      }
    }
    MFEM_VERIFY(consistent, "Inconsistent slave edges of a nonconforming master edge!");

    std::unordered_map<long long, int> vertex_at;
    for (const auto &[i, t] : pos)
    {
      vertex_at[std::llround(t * (1 << max_level))] = i;
    }
    for (const auto &[i, t] : pos)
    {
      if (i == a || i == b)
      {
        continue;
      }
      const long long k = std::llround(t * (1 << max_level));
      MFEM_VERIFY(std::abs(t * (1 << max_level) - k) < 1.0e-6 && k > 0,
                  "Nonconforming master edge is not bisected!");
      int level = max_level;
      for (long long j = k; j % 2 == 0; j /= 2)
      {
        level--;
      }
      const long long dk = 1LL << (max_level - level);
      auto p1 = vertex_at.find(k - dk), p2 = vertex_at.find(k + dk);
      MFEM_VERIFY(p1 != vertex_at.end() && p2 != vertex_at.end(),
                  "Missing parent vertex for a hanging vertex of a nonconforming mesh!");
      parents.push_back({level, i, p1->second, p2->second});
    }
  }
  std::sort(parents.begin(), parents.end());
  for (const auto &[level, i, p1, p2] : parents)
  {
    mesh->AddVertexParents(i, p1, p2);
  }

  // The nonconforming mesh is built from the elements, boundary elements and hanging
  // vertices. It keeps the order of the elements and of their vertices, so the nodes can be
  // copied element by element.
  mesh->FinalizeTopology();
  mesh->Finalize();
  if (const auto *nodes = orig.GetNodes())
  {
    const auto &fes = *nodes->FESpace();
    mesh->SetCurvature(fes.GetMaxElementOrder(), fes.IsDGSpace(), sdim, fes.GetOrdering());
    auto &new_nodes = *mesh->GetNodes();
    mfem::Array<int> vdofs, new_vdofs;
    mfem::Vector vals;
    for (int i = 0; i < orig.GetNE(); i++)
    {
      fes.GetElementVDofs(i, vdofs);
      new_nodes.FESpace()->GetElementVDofs(i, new_vdofs);
      nodes->GetSubVector(vdofs, vals);
      new_nodes.SetSubVector(new_vdofs, vals);
    }
  }
  MFEM_VERIFY(mesh->GetNE() == orig.GetNE(),
              "Unexpected number of elements after rebuilding a nonconforming mesh!");
  for (int i = 0; i < orig.GetNE(); i++)
  {
    mfem::Array<int> ov, nv;
    orig.GetElementVertices(i, ov);
    mesh->GetElementVertices(i, nv);
    MFEM_VERIFY(ov.Size() == nv.Size(),
                "Unexpected element after rebuilding a nonconforming mesh!");
    for (int j = 0; j < ov.Size(); j++)
    {
      double xo[3] = {0.0, 0.0, 0.0}, xn[3] = {0.0, 0.0, 0.0};
      orig.GetNode(ov[j], xo);
      mesh->GetNode(nv[j], xn);
      MFEM_VERIFY(std::abs(xo[0] - xn[0]) + std::abs(xo[1] - xn[1]) +
                          std::abs(xo[2] - xn[2]) <=
                      1.0e-12 * (1.0 + std::abs(xo[0]) + std::abs(xo[1]) + std::abs(xo[2])),
                  "Unexpected element vertices after rebuilding a nonconforming mesh!");
    }
  }
  return mesh;
}

// Explicit instantiations for the submesh helpers. Serial (mfem::SubMesh) is used by
// BoundaryModeSolver on the pre-partition mesh; parallel (mfem::ParSubMesh) by WavePort
// after partitioning.
template void RemapSubMeshAttributes<mfem::SubMesh>(mfem::SubMesh &);
template void RemapSubMeshAttributes<mfem::ParSubMesh>(mfem::ParSubMesh &);
template void RemapSubMeshBdrAttributes<mfem::SubMesh>(mfem::SubMesh &,
                                                       const mfem::Array<int> &);
template void RemapSubMeshBdrAttributes<mfem::ParSubMesh>(mfem::ParSubMesh &,
                                                          const mfem::Array<int> &);
template void AddSubMeshInternalBoundaryElements<mfem::SubMesh>(mfem::SubMesh &,
                                                                const mfem::Array<int> &,
                                                                const std::vector<int> &);
template void AddSubMeshInternalBoundaryElements<mfem::ParSubMesh>(
    mfem::ParSubMesh &, const mfem::Array<int> &, const std::vector<int> &);

namespace
{

// Surface area (bdr == true) or volume of the mesh regions selected by marker.
double GetMeasure(const mfem::ParMesh &mesh, const mfem::Array<int> &marker, bool bdr)
{
  double measure = 0.0;
  PalacePragmaOmp(parallel reduction(+ : measure))
  {
    mfem::IsoparametricTransformation T;
    const int ne = bdr ? mesh.GetNBE() : mesh.GetNE();
    PalacePragmaOmp(for schedule(static))
    for (int i = 0; i < ne; i++)
    {
      if (bdr)
      {
        if (!marker[mesh.GetBdrAttribute(i) - 1])
        {
          continue;
        }
        mesh.GetBdrElementTransformation(i, &T);
      }
      else
      {
        if (!marker[mesh.GetAttribute(i) - 1])
        {
          continue;
        }
        mesh.GetElementTransformation(i, &T);
      }
      const mfem::IntegrationRule &ir = mfem::IntRules.Get(T.GetGeometryType(), T.OrderJ());
      for (int j = 0; j < ir.GetNPoints(); j++)
      {
        const mfem::IntegrationPoint &ip = ir.IntPoint(j);
        T.SetIntPoint(&ip);
        measure += ip.weight * T.Weight();
      }
    }
  }
  Mpi::GlobalSum(1, &measure, mesh.GetComm());
  return measure;
}

}  // namespace

double GetSurfaceArea(const mfem::ParMesh &mesh, const mfem::Array<int> &marker)
{
  return GetMeasure(mesh, marker, true);
}

double GetVolume(const mfem::ParMesh &mesh, const mfem::Array<int> &marker)
{
  return GetMeasure(mesh, marker, false);
}

namespace
{

// Fill geometry-resolved topological entity counts from a gathered serial mesh. `counts` is
// reset on entry, so this is safe to call repeatedly with the same struct.
//
// Cells are a raw per-geometry count (interior DOFs are never constrained, so raw == true).
// On a conforming mesh, raw vertex, edge, and face counts are also true counts. On a
// nonconforming mesh, CompleteMeshEntityCounts supplies true vertices and edges
// collectively from distributed H1(1) and ND(1) spaces. True faces are counted here by
// dropping hanging SLAVE faces from the NC face list; this list construction is
// non-collective in MFEM.
void FillMeshEntityCounts(mfem::Mesh &smesh, MeshEntityCounts &counts)
{
  // Reset first so the accumulating members (cells, true_faces) never sum across AMR
  // iterations that reuse the same struct.
  counts = MeshEntityCounts{};

  const int dim = smesh.Dimension();
  counts.dim = dim;

  for (int i = 0; i < smesh.GetNE(); i++)
  {
    counts.cells[smesh.GetElementBaseGeometry(i)]++;
  }

  const bool nonconforming = smesh.Nonconforming();
  if (!nonconforming)
  {
    counts.true_vertices = smesh.GetNV();
    counts.true_edges = (dim >= 2) ? smesh.GetNEdges() : 0;
  }

  if (dim == 3)
  {
    // Per-geometry TRUE-face count (GetNFaces() == 0 in 2D). Conforming: every leaf face is
    // true. Nonconforming: count non-SLAVE leaf faces from the NC face list (== RT(0) true
    // size; see the block comment above). Bucketed by GetFaceGeometry either way.
    const mfem::NCMesh::NCList *face_list =
        nonconforming ? &smesh.ncmesh->GetFaceList() : nullptr;
    for (int f = 0; f < smesh.GetNFaces(); f++)
    {
      if (face_list == nullptr ||
          face_list->GetMeshIdType(f) != mfem::NCMesh::NCList::MeshIdType::SLAVE)
      {
        counts.true_faces[smesh.GetFaceGeometry(f)]++;
      }
    }
  }

  counts.domain_attributes =
      std::vector<int>(smesh.attributes.begin(), smesh.attributes.end());
  counts.boundary_attributes =
      std::vector<int>(smesh.bdr_attributes.begin(), smesh.bdr_attributes.end());
  counts.valid = !nonconforming;
}

}  // namespace

void CompleteMeshEntityCounts(mfem::ParMesh &mesh, MeshEntityCounts &counts)
{
  if (!mesh.Nonconforming())
  {
    return;
  }

  const int dim = mesh.Dimension();
  HYPRE_BigInt true_vertices;
  {
    mfem::H1_FECollection h1_fec(1, dim);
    mfem::ParFiniteElementSpace h1_fespace(&mesh, &h1_fec);
    true_vertices = h1_fespace.GlobalTrueVSize();
  }
  HYPRE_BigInt true_edges;
  {
    mfem::ND_FECollection nd_fec(1, dim);
    mfem::ParFiniteElementSpace nd_fespace(&mesh, &nd_fec);
    true_edges = nd_fespace.GlobalTrueVSize();
  }

  if (Mpi::Root(mesh.GetComm()))
  {
    MFEM_VERIFY(counts.dim == dim && !counts.cells.empty(),
                "Missing gathered mesh entity counts!");
    counts.true_vertices = static_cast<long long>(true_vertices);
    counts.true_edges = static_cast<long long>(true_edges);
    counts.valid = true;
  }
}

double GetImbalanceRatio(const mfem::ParMesh &mesh)
{
  int min_elem, max_elem;
  min_elem = max_elem = mesh.GetNE();
  Mpi::GlobalMin(1, &min_elem, mesh.GetComm());
  Mpi::GlobalMax(1, &max_elem, mesh.GetComm());
  return (max_elem > 1) ? double(max_elem) / min_elem : 1.0;
}

double RebalanceMesh(const IoData &iodata, std::unique_ptr<mfem::ParMesh> &mesh,
                     MeshEntityCounts *out_counts, NodalFields *fields)
{
  BlockTimer bt0(Timer::REBALANCE);
  MPI_Comm comm = mesh->GetComm();

  // If there is more than one processor, may perform rebalancing: a nonconforming mesh
  // before it is saved, so that each process prints about as many elements.
  const double ratio = GetImbalanceRatio(*mesh);
  const double tol = iodata.model.refinement.maximum_imbalance;
  if (ratio > tol && mesh->Nonconforming())
  {
    const auto partitioning = GetMeshPartitioning(comm, mesh.get());
    BlockTimer bt1(Timer::REDISTRIBUTION);
    mesh->Rebalance(partitioning);
    if (fields)
    {
      fields->Update();
    }
  }

  if (iodata.model.refinement.save_adapt_mesh)
  {
    // Write the mesh to disk as one file, in parallel for a nonconforming mesh if possible.
    const auto sfile = SavedMeshPath(iodata);
    auto PrintSerial = [&](mfem::Mesh &smesh)
    {
      // The gathered serial mesh holds all elements on the root rank, so the counts are
      // exact global topological counts. Compute before writing (the counts are
      // scale-invariant, so the dimensionalization is irrelevant).
      if (out_counts != nullptr && Mpi::Root(comm))
      {
        FillMeshEntityCounts(smesh, *out_counts);
      }
      // Do not need to nondimensionalize the temporary mesh.
      mesh::DimensionalizeMesh(smesh, iodata.units.GetMeshLengthRelativeScale());
      WriteSerialMesh(sfile, comm, smesh);
    };

    std::string reason;
    if (mesh->Nonconforming() &&
        !PrintParallelNCMesh(*mesh, iodata.units.GetMeshLengthRelativeScale(),
                             sfile.string(), COMPRESS_SAVED_MESH, out_counts, &reason))
    {
      static bool warned = false;
      if (!warned)
      {
        Mpi::Warning(comm,
                     "The adapted mesh cannot be saved in parallel ({}), so it is gathered "
                     "on the root, with time and memory proportional to its size!\n",
                     reason);
        warned = true;
      }
      mfem::ParMesh smesh(*mesh);
      mfem::Array<int> serial_partition(mesh->GetNE());
      serial_partition = 0;
      smesh.Rebalance(serial_partition);
      PrintSerial(smesh);
    }
    else if (!mesh->Nonconforming())
    {
      mfem::Mesh smesh = mesh->GetSerialMesh(0);
      PrintSerial(smesh);
    }
  }

  if (ratio > tol && !mesh->Nonconforming())
  {
    // Without access to a refinement tree, partitioning must be done on the root processor
    // and then redistributed.
    RebalanceConformalMesh(mesh, fields);
  }
  return ratio;
}

bool RemoveSymlinkBeforeWrite(const fs::path &path)
{
  if (!fs::is_symlink(fs::symlink_status(path)))
  {
    return false;
  }
  fs::remove(path);
  return true;
}

fs::path PreprocessedMeshPath(const IoData &iodata)
{
  return SavedMeshPath(iodata, "_preprocessed");
}

}  // namespace mesh

namespace
{

fs::path SavedMeshPath(const IoData &iodata, std::string_view suffix)
{
  auto path = fs::path(iodata.problem.output) / fs::path(iodata.model.mesh).stem();
  path += suffix;
  path += COMPRESS_SAVED_MESH ? ".meshgz" : ".mesh";
  return path;
}

void WriteSerialMesh(const fs::path &path, MPI_Comm comm, const mfem::Mesh &mesh)
{
  BlockTimer bt(Timer::IO);
  WriteRootOutputFile(
      path, comm,
      [&](std::ostream &stream)
      {
        stream << std::scientific;
        stream.precision(MSH_FLT_PRECISION);
        mesh.Mesh::Print(stream);
      },
      COMPRESS_SAVED_MESH);
}

std::unique_ptr<mfem::Mesh> LoadMesh(const std::string &mesh_file, bool remove_curvature,
                                     const config::BoundaryData &boundaries)
{
  // Read the (serial) mesh from the given mesh file. Handle preparation for refinement and
  // orientations here to avoid possible reorientations and reordering later on. MFEM
  // supports a native mesh format (.mesh), VTK/VTU, Gmsh, as well as some others. We use
  // built-in converters for the types we know, otherwise rely on MFEM to do the conversion
  // or error out if not supported.
  constexpr bool generate_edges = false, refine = false, fix_orientation = true;
  std::unique_ptr<mfem::Mesh> mesh;
  fs::path mesh_path(mesh_file);
  if (mesh_path.extension() == ".mphtxt" || mesh_path.extension() == ".mphbin" ||
      mesh_path.extension() == ".nas" || mesh_path.extension() == ".bdf")
  {
    // Put translated mesh in temporary string buffer.
    std::stringstream fi(std::stringstream::in | std::stringstream::out);
    // fi << std::fixed;
    fi << std::scientific;
    fi.precision(MSH_FLT_PRECISION);
    if (mesh_path.extension() == ".mphtxt" || mesh_path.extension() == ".mphbin")
    {
      mesh::ConvertMeshComsol(mesh_file, fi, remove_curvature);
      // mesh::ConvertMeshComsol(mesh_file, fo, remove_curvature);
    }
    else
    {
      mesh::ConvertMeshNastran(mesh_file, fi, remove_curvature);
      // mesh::ConvertMeshNastran(mesh_file, fo, remove_curvature);
    }
    mesh = ReadMeshStream(fi, generate_edges, refine, fix_orientation);
  }
  else
  {
    // Otherwise, just rely on MFEM to load the mesh. Use named_ifgzstream (as MFEM's own
    // Mesh::LoadFromFile does) so a gzip-compressed mesh, such as a ".meshgz" saved-adapt
    // mesh, is transparently decompressed when MFEM is built with zlib; it detects gzip
    // from the file's magic bytes, so a plain-text mesh reads through unchanged.
    mfem::named_ifgzstream fi(mesh_file);
    if (!fi.good())
    {
      MFEM_ABORT("Unable to open mesh file \"" << mesh_file << "\"!");
    }
    mesh = ReadMeshStream(fi, generate_edges, refine, fix_orientation);
  }
  if (remove_curvature)
  {
    // A periodic mesh's seam lives in its discontinuous nodes (its vertices are identified
    // across the seam, so the vertices alone do not give the elements' geometry): a
    // discontinuous node space is kept, straight (order 1); any other mesh loses its nodes.
    const mfem::GridFunction *nodes = mesh->GetNodes();
    if (nodes && nodes->FESpace()->IsDGSpace())
    {
      mesh->SetCurvature(1, true);
    }
    else
    {
      mesh->SetCurvature(-1);
    }
  }
  else
  {
    mesh->EnsureNodes();
  }
  if (!boundaries.periodic.boundary_pairs.empty())
  {
    auto periodic_mesh = std::move(mesh);

    for (const auto &data : boundaries.periodic.boundary_pairs)
    {
      auto periodic_mapping = mesh::DeterminePeriodicVertexMapping(periodic_mesh, data);
      if (!periodic_mapping.empty())
      {
        auto p_mesh = std::make_unique<mfem::Mesh>(
            mfem::Mesh::MakePeriodic(*periodic_mesh, periodic_mapping));
        periodic_mesh = std::move(p_mesh);
      }
    }
    mesh = std::move(periodic_mesh);
  }

  return mesh;
}

template <typename T = std::vector<int>>
void TransferHighOrderNodes(const mfem::Mesh &orig_mesh, mfem::Mesh &new_mesh,
                            const T *elem_delete_map = nullptr)
{
  // This accounts for new boundary elements too since no new dofs are added. See the MFEM
  // trimmer miniapp for reference.
  MFEM_VERIFY(orig_mesh.GetNodes(), "No high-order nodes information to transfer!");
  const mfem::GridFunction *nodes = orig_mesh.GetNodes();
  const mfem::FiniteElementSpace *fespace = nodes->FESpace();
  mfem::Ordering::Type ordering = fespace->GetOrdering();
  int order = fespace->GetMaxElementOrder();
  int sdim = orig_mesh.SpaceDimension();
  bool discont =
      (dynamic_cast<const mfem::L2_FECollection *>(fespace->FEColl()) != nullptr);
  new_mesh.SetCurvature(order, discont, sdim, ordering);
  mfem::GridFunction *new_nodes = new_mesh.GetNodes();
  const mfem::FiniteElementSpace *new_fespace = new_nodes->FESpace();

  // Transfer dofs from the old mesh to the new ones. Either consider all elements (works
  // for orientation or numbering changes), or use the prescribed old to new element index
  // map.
  mfem::Array<int> vdofs;
  mfem::Vector loc_vec;
  for (int e = 0; e < orig_mesh.GetNE(); e++)
  {
    if (!elem_delete_map || (*elem_delete_map)[e] >= 0)
    {
      // No need for DofTransformation here since spaces are H1 or L2.
      fespace->GetElementVDofs(e, vdofs);
      nodes->GetSubVector(vdofs, loc_vec);
      new_fespace->GetElementVDofs(!elem_delete_map ? e : (*elem_delete_map)[e], vdofs);
      new_nodes->SetSubVector(vdofs, loc_vec);
    }
  }
}

// Replace the mesh by a new mesh with the domain and boundary elements which are not
// deleted, where the maps give the index in the new mesh of each element, or -1 if deleted.
void DeleteMeshElements(std::unique_ptr<mfem::Mesh> &orig_mesh,
                        const std::vector<int> &elem_delete_map, int new_ne,
                        const std::vector<int> &bdr_elem_delete_map, int new_nbe,
                        mesh::NodalFields *fields = nullptr)
{
  MFEM_VERIFY(!orig_mesh->Nonconforming(),
              "Mesh element cleaning is not supported for nonconforming meshes!");
  auto new_mesh =
      std::make_unique<mfem::Mesh>(orig_mesh->Dimension(), orig_mesh->GetNV(), new_ne,
                                   new_nbe, orig_mesh->SpaceDimension());

  // Copy vertices and non-deleted domain and boundary elements.
  for (int v = 0; v < orig_mesh->GetNV(); v++)
  {
    new_mesh->AddVertex(orig_mesh->GetVertex(v));
  }
  for (int e = 0; e < orig_mesh->GetNE(); e++)
  {
    if (elem_delete_map[e] >= 0)
    {
      mfem::Element *el = orig_mesh->GetElement(e)->Duplicate(new_mesh.get());
      new_mesh->AddElement(el);
    }
  }
  for (int be = 0; be < orig_mesh->GetNBE(); be++)
  {
    if (bdr_elem_delete_map[be] >= 0)
    {
      mfem::Element *bdr_el = orig_mesh->GetBdrElement(be)->Duplicate(new_mesh.get());
      new_mesh->AddBdrElement(bdr_el);
    }
  }

  // Finalize the new mesh topology and replace the old mesh. If a curved mesh, set up the
  // new mesh by projecting nodes onto the new mesh for the non-trimmed vdofs. No need to
  // mark for refinement or fix orientations, since everything is copied from the previous
  // mesh.
  constexpr bool generate_bdr = false;
  new_mesh->FinalizeTopology(generate_bdr);
  new_mesh->RemoveUnusedVertices();  // Remove vertices from the deleted elements
  if (orig_mesh->GetNodes())
  {
    TransferHighOrderNodes(*orig_mesh, *new_mesh, &elem_delete_map);
  }
  if (fields)
  {
    fields->TransferElements(*new_mesh, &elem_delete_map);
  }
  orig_mesh = std::move(new_mesh);
}

std::unique_ptr<mfem::Mesh> ReadMeshStream(std::istream &input, bool generate_edges,
                                           bool refine, bool fix_orientation)
{
  // Read the mesh without finalizing it (see mfem::Mesh::Load), to first remove the
  // boundary elements which are not a face (an edge in 2D) of any element of the mesh:
  // finalizing the mesh, like most operations on it, accesses memory out of bounds for
  // them. No domain element is attached to these boundary elements, which can come for
  // example from a mesher tagging all of an outer boundary when part of it is also the
  // boundary of a region which is not meshed, like a conductor modeled as a hole in the
  // mesh. In 3D, mfem::Mesh::Loader itself aborts on such boundary elements (MFEM 4.10).
  struct UnfinalizedMesh : public mfem::Mesh
  {
    UnfinalizedMesh(std::istream &input, bool generate_edges)
    {
      Loader(input, generate_edges);
    }
  };
  auto mesh = std::make_unique<mfem::Mesh>(UnfinalizedMesh(input, generate_edges));

  // The boundary elements of nonconforming and NURBS meshes are faces of the mesh by
  // construction, and those of 1D meshes are vertices.
  if (mesh->Conforming() && !mesh->NURBSext && mesh->Dimension() > 1)
  {
    std::vector<int> elem_delete_map(mesh->GetNE()),
        bdr_elem_delete_map(mesh->GetNBE(), -1);
    std::iota(elem_delete_map.begin(), elem_delete_map.end(), 0);
    int new_nbe = 0;
    std::set<int> bdr_warn_list;
    std::vector<std::string> warn_vertices;
    for (int be = 0; be < mesh->GetNBE(); be++)
    {
      if (mesh->GetBdrElementFaceIndex(be) >= 0)
      {
        bdr_elem_delete_map[be] = new_nbe++;
        continue;
      }
      if (bdr_warn_list.empty())
      {
        mfem::Array<int> verts;
        mesh->GetBdrElementVertices(be, verts);
        for (auto v : verts)
        {
          const auto *coord = mesh->GetVertex(v);
          warn_vertices.push_back(fmt::format(
              "({:.6g})", fmt::join(coord, coord + mesh->SpaceDimension(), ", ")));
        }
      }
      bdr_warn_list.insert(mesh->GetBdrAttribute(be));
    }
    if (new_nbe < mesh->GetNBE())
    {
      Mpi::Warning(
          "Removed {:d} boundary elements which are not faces of any element of the "
          "mesh, the first one with vertices {}!\nNo domain element is attached to "
          "them, so the boundary conditions on them have no effect.\n",
          mesh->GetNBE() - new_nbe, fmt::join(warn_vertices, ", "));
      utils::PrettyPrint(bdr_warn_list, "Boundary attribute list:");
      Mpi::Print("\n");
      DeleteMeshElements(mesh, elem_delete_map, mesh->GetNE(), bdr_elem_delete_map,
                         new_nbe);
    }
  }
  mesh->Finalize(refine, fix_orientation);
  return mesh;
}

void CleanMesh(std::unique_ptr<mfem::Mesh> &orig_mesh,
               const std::vector<int> &mat_attr_list, mesh::NodalFields *fields)
{
  auto mat_marker = mesh::AttrToMarker(
      orig_mesh->attributes.Size() ? orig_mesh->attributes.Max() : 0, mat_attr_list, true);
  std::vector<int> elem_delete_map(orig_mesh->GetNE(), -1),
      bdr_elem_delete_map(orig_mesh->GetNBE(), -1);

  // Delete domain and boundary elements which have no associated material or BC attribute
  // from the mesh.
  int new_ne = 0;
  for (int e = 0; e < orig_mesh->GetNE(); e++)
  {
    if (mat_marker[orig_mesh->GetAttribute(e) - 1])
    {
      elem_delete_map[e] = new_ne++;
    }
  }

  // Make sure to remove any boundary elements which are no longer attached to elements in
  // the domain.
  int new_nbe = 0;
  for (int be = 0; be < orig_mesh->GetNBE(); be++)
  {
    int f, o, e1, e2;
    orig_mesh->GetBdrElementFace(be, &f, &o);
    orig_mesh->GetFaceElements(f, &e1, &e2);
    bool no_e1 = (e1 < 0 || elem_delete_map[e1] < 0);
    bool no_e2 = (e2 < 0 || elem_delete_map[e2] < 0);
    if (!no_e1 || !no_e2)
    {
      bdr_elem_delete_map[be] = new_nbe++;
    }
    else if constexpr (false)
    {
      Mpi::Print("Deleting an unattached boundary element!\n");
    }
  }
  if (new_ne < orig_mesh->GetNE())
  {
    Mpi::Print("Removed {:d} unmarked domain elements from the mesh\n",
               orig_mesh->GetNE() - new_ne);
  }
  if (new_nbe < orig_mesh->GetNBE())
  {
    Mpi::Print("Removed {:d} unattached boundary elements from the mesh\n",
               orig_mesh->GetNBE() - new_nbe);
  }

  // Create the new mesh.
  if (new_ne == orig_mesh->GetNE() && new_nbe == orig_mesh->GetNBE())
  {
    return;
  }
  DeleteMeshElements(orig_mesh, elem_delete_map, new_ne, bdr_elem_delete_map, new_nbe,
                     fields);
}

void SplitMeshElements(std::unique_ptr<mfem::Mesh> &orig_mesh, bool make_simplex,
                       bool make_hex, mesh::NodalFields *fields)
{
  if (!make_simplex && !make_hex)
  {
    return;
  }
  mfem::Mesh *mesh = orig_mesh.get();
  mfem::Mesh new_mesh;

  // The element of the original mesh which each new element lies in, as
  // mfem::Mesh::MakeSimplicial splits them.
  mfem::Array<int> parents;
  struct SimplicialMesh : public mfem::Mesh
  {
    mfem::Array<int> parents;
    explicit SimplicialMesh(const mfem::Mesh &orig)
    {
      parents = MakeSimplicial_(orig, nullptr);
      if (orig.GetNodes())
      {
        MakeHigherOrderSimplicial_(orig, parents);
      }
    }
  };

  // Convert all element types to simplices.
  if (make_simplex)
  {
    const auto element_types = mesh::CheckElements(*mesh);
    if (element_types.has_hexahedra || element_types.has_prisms ||
        element_types.has_pyramids)
    {
      MFEM_VERIFY(!mesh->Nonconforming(),
                  "Mesh element splitting is not supported for nonconforming meshes!");
      MFEM_VERIFY(
          !element_types.has_pyramids,
          "Splitting mesh elements to simplices does not support pyramid elements yet!");
      int ne = mesh->GetNE();
      SimplicialMesh simplicial(*mesh);
      parents = simplicial.parents;
      new_mesh = std::move(static_cast<mfem::Mesh &>(simplicial));
      Mpi::Print("Added {:d} elements to the mesh during conversion to simplices\n",
                 new_mesh.GetNE() - ne);
      mesh = &new_mesh;
    }
  }

  // Convert all element types to hexahedra (currently only tet-to-hex).
  if (make_hex)
  {
    const auto element_types = mesh::CheckElements(*mesh);
    if (element_types.has_simplices || element_types.has_prisms ||
        element_types.has_pyramids)
    {
      MFEM_VERIFY(!mesh->Nonconforming(),
                  "Mesh element splitting is not supported for nonconforming meshes!");
      MFEM_VERIFY(!element_types.has_prisms && !element_types.has_pyramids,
                  "Splitting mesh elements to hexahedra only supports simplex elements "
                  "(tetrahedra) for now!");
      int ne = mesh->GetNE();
      new_mesh = mesh::MeshTetToHex(*mesh);
      mfem::Array<int> hex_parents(new_mesh.GetNE());
      for (int k = 0; k < hex_parents.Size(); k++)
      {
        hex_parents[k] = parents.Size() ? parents[k / 4] : k / 4;  // 4 hexahedra per tet
      }
      parents = std::move(hex_parents);
      Mpi::Print("Added {:d} elements to the mesh during conversion to hexahedra\n",
                 new_mesh.GetNE() - ne);
      mesh = &new_mesh;
    }
  }

  // Return if no modifications were made.
  if (mesh == orig_mesh.get())
  {
    return;
  }
  auto split_mesh = std::make_unique<mfem::Mesh>(std::move(new_mesh));  // Move constructor
  split_mesh->FinalizeTopology();
  if (fields)
  {
    fields->TransferToChildren(*split_mesh, parents);
  }
  orig_mesh = std::move(split_mesh);
}

void ApplyPMLExtrusion(IoData &iodata, MPI_Comm comm)
{
  // With comm, the extruded blocks of the root, one for each part of each entry of
  // config["Boundaries"]["PML"], replace those of the other processes, which may still be
  // the entries. The extruded blocks are the last ones.
  auto &blocks = iodata.domains.pml;
  if (comm != MPI_COMM_NULL)
  {
    std::map<int, config::PMLData> entries;
    std::vector<config::PMLData> extruded;
    for (const auto &pml : blocks)
    {
      if (pml.IsExtruded())
      {
        entries.try_emplace(pml.extrusion.entry, pml);
        extruded.push_back(pml);
      }
    }
    std::erase_if(blocks, [](const auto &pml) { return pml.IsExtruded(); });
    const bool root = Mpi::Root(comm);
    int num_blocks = static_cast<int>(extruded.size());
    Mpi::Broadcast(1, &num_blocks, 0, comm);
    if (!root)
    {
      extruded.clear();
    }
    for (int b = 0; b < num_blocks; b++)
    {
      int entry = root ? extruded[b].extrusion.entry : 0;
      Mpi::Broadcast(1, &entry, 0, comm);
      if (!root)
      {
        extruded.push_back(entries.at(entry));
      }
      auto &pml = extruded[b];
      auto &ex = pml.extrusion;
      int n = static_cast<int>(pml.attributes.size());
      Mpi::Broadcast(1, &n, 0, comm);
      pml.attributes.resize(n);
      ex.base_attributes.resize(n);
      Mpi::Broadcast(n, pml.attributes.data(), 0, comm);
      Mpi::Broadcast(n, ex.base_attributes.data(), 0, comm);
      Mpi::Broadcast(1, &ex.back_attribute, 0, comm);
      Mpi::Broadcast(6, ex.center[0].data(), 0, comm);
      int depth = static_cast<int>(ex.depth);
      std::array<int, 6> sides;
      std::ranges::copy(ex.box_sides, sides.begin());
      Mpi::Broadcast(1, &depth, 0, comm);
      Mpi::Broadcast(6, sides.data(), 0, comm);
      ex.depth = static_cast<config::PMLData::Extrusion::Depth>(depth);
      std::ranges::copy(sides, ex.box_sides.begin());
      Mpi::Broadcast(1, &ex.distance, 0, comm);
      Mpi::Broadcast(4, ex.plane.data(), 0, comm);
      Mpi::Broadcast(6, ex.box[0].data(), 0, comm);
    }
    blocks.insert(blocks.end(), extruded.begin(), extruded.end());
  }
  for (auto &pml : blocks)
  {
    if (!pml.IsExtruded())
    {
      continue;
    }
    auto &ex = pml.extrusion;
    for (std::size_t i = 0; i < pml.attributes.size(); i++)
    {
      auto &attributes = iodata.domains.attributes;
      if (std::ranges::binary_search(attributes, pml.attributes[i]))
      {
        continue;  // Already added
      }
      auto it = std::ranges::find_if(
          iodata.domains.materials, [&](const auto &material)
          { return std::ranges::count(material.attributes, ex.base_attributes[i]) > 0; });
      MFEM_VERIFY(it != iodata.domains.materials.end(), "No material for domain attribute "
                                                            << ex.base_attributes[i]
                                                            << " below the extruded PML!");
      it->attributes.push_back(pml.attributes[i]);
      attributes.insert(std::ranges::upper_bound(attributes, pml.attributes[i]),
                        pml.attributes[i]);
    }
    auto &bdr_attributes = iodata.boundaries.attributes;
    if (!std::ranges::binary_search(bdr_attributes, ex.back_attribute))
    {
      iodata.boundaries.pec.attributes.push_back(ex.back_attribute);
      bdr_attributes.insert(std::ranges::upper_bound(bdr_attributes, ex.back_attribute),
                            ex.back_attribute);
    }
  }
}

// Closest point of x on the core of an extruded PML, the axis-aligned box with the lower
// and upper corners core[0] and core[1].
std::array<double, 3> ClosestPointOnCore(const std::array<std::array<double, 3>, 2> &core,
                                         const double *x)
{
  std::array<double, 3> p;
  for (int c = 0; c < 3; c++)
  {
    p[c] = std::clamp(x[c], core[0][c], core[1][c]);
  }
  return p;
}

// Largest deviation of the distance of a surface from the core of its radial extrusion from
// its mean, relative to the thickness of the layer, for the depth of the layer at a
// constant distance from the core. On the antenna example (a sphere of radius 6 with a
// layer of thickness 1 in 4 elements), a core 0.05 off the centre changes S11 by 2e-4 dB
// and 0.007°, a tenth of the change from 4 to 8 layers, 0.1 by 4e-4 dB and 0.02°, and 0.3
// by 0.013 dB and 0.5°.
constexpr double PML_DISTANCE_TOL = 0.05;

// Distance of x from the core of an extruded PML, and the unit direction r of the ray of x
// from its closest point on the core (if r is given).
double GetRay(const std::array<std::array<double, 3>, 2> &core, const double *x, double *r)
{
  const auto p = ClosestPointOnCore(core, x);
  const double d = std::sqrt((x[0] - p[0]) * (x[0] - p[0]) + (x[1] - p[1]) * (x[1] - p[1]) +
                             (x[2] - p[2]) * (x[2] - p[2]));
  for (int c = 0; r && c < 3; c++)
  {
    r[c] = (d > 0.0) ? (x[c] - p[c]) / d : 0.0;
  }
  return d;
}

// Whether the point x with the unit normal n is on the plane (n_p, h), n_p · x = h, with
// the same normal, and whether two planes are the same.
bool SamePlane(const std::array<double, 4> &plane, const mfem::Vector &n,
               const mfem::Vector &x, double tol)
{
  return plane[0] * n(0) + plane[1] * n(1) + plane[2] * n(2) > 1.0 - 1.0e-10 &&
         std::abs(plane[0] * x(0) + plane[1] * x(1) + plane[2] * x(2) - plane[3]) <= tol;
}

bool SamePlane(const std::array<double, 4> &a, const std::array<double, 4> &b, double tol)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] > 1.0 - 1.0e-10 &&
         std::abs(a[3] - b[3]) <= tol;
}

}  // namespace

namespace mesh
{

void ExtrudePML(std::unique_ptr<mfem::Mesh> &orig_mesh, config::DomainData &domains,
                const config::BoundaryData &boundaries)
{
  // Each extruded block of pml is an entry of config["Boundaries"]["PML"], whose surface is
  // split into parts, each of which becomes one block. Each geometry node of a face of a
  // part moves along its direction d to the depths ξ_k = k t / N, k = 1, ..., N: each
  // triangle becomes N prisms and each quadrilateral N hexahedra. Two parts do not touch. A
  // flat part is extruded along its outward normal (an error for the radial extrusion), and
  // any other part along the ray of each node from its closest point on the core. With the
  // face vertices ordered so that their normal points out of the element below (as for the
  // faces of MFEM meshes on the exterior boundary), the bottom face of each new element is
  // its face 0, with its outward normal pointing along d (the reference coordinate z of the
  // prism or hexahedron is the depth into its layer).
  using Extrusion = config::PMLData::Extrusion;
  const mfem::Mesh &mesh = *orig_mesh;
  auto &pml = domains.pml;
  MFEM_VERIFY(mesh.Dimension() == 3 && mesh.SpaceDimension() == 3,
              "config[\"Boundaries\"][\"PML\"] requires a 3D mesh!");
  MFEM_VERIFY(mesh.Conforming(),
              "config[\"Boundaries\"][\"PML\"] requires a conforming mesh (the refinement "
              "boxes and spheres make meshes with hexahedra, prisms, or pyramids "
              "nonconforming)!");
  const int nv = mesh.GetNV(), ne = mesh.GetNE(), nbe = mesh.GetNBE();

  // Sample points of the faces: the uniform points of the geometry order, which include the
  // vertices, with the outward unit normal at each.
  const mfem::GridFunction *nodes = mesh.GetNodes();
  const int order = nodes ? nodes->FESpace()->GetMaxElementOrder() : 1;
  mfem::IsoparametricTransformation T;
  mfem::Vector x(3), normal(3);
  auto ForEachSample = [&](int f, auto &&func)
  {
    mesh.GetFaceTransformation(f, &T);
    const auto &ir =
        mfem::GlobGeometryRefiner.Refine(T.GetGeometryType(), std::max(order, 2))->RefPts;
    for (int j = 0; j < ir.GetNPoints(); j++)
    {
      T.SetIntPoint(&ir.IntPoint(j));
      T.Transform(ir.IntPoint(j), x);
      mfem::CalcOrtho(T.Jacobian(), normal);
      normal /= normal.Norml2();
      func(x, normal);
    }
  };
  mfem::Vector bbmin, bbmax;
  orig_mesh->GetBoundingBox(bbmin, bbmax, 0);  // Of the corners of the elements
  bbmax -= bbmin;
  const double tol = 1.0e-10 * bbmax.Normlinf();

  // Faces of the surface of each entry, on the exterior boundary, with their plane (n, h),
  // n · x = h, or a zero normal for a curved face.
  std::vector<int> entries;
  for (std::size_t i = 0; i < pml.size(); i++)
  {
    if (pml[i].IsExtruded())
    {
      entries.push_back(static_cast<int>(i));
    }
  }
  const int num_entries = static_cast<int>(entries.size());
  auto Surface = [&](int k)
  {
    return fmt::format("the PML boundary with attributes {}",
                       fmt::join(pml[entries[k]].extrusion.attributes, ", "));
  };
  std::vector<std::vector<int>> entry_faces(num_entries);
  std::unordered_map<int, std::array<double, 4>> face_plane;
  for (int be = 0; be < nbe; be++)
  {
    const int attr = mesh.GetBdrAttribute(be), f = mesh.GetBdrElementFaceIndex(be);
    const auto it = std::ranges::find_if(
        entries, [&](int i)
        { return std::ranges::binary_search(pml[i].extrusion.attributes, attr); });
    if (it == entries.end() || face_plane.contains(f))
    {
      continue;
    }
    const int k = static_cast<int>(it - entries.begin());
    int e1, e2;
    mesh.GetFaceElements(f, &e1, &e2);
    MFEM_VERIFY(e2 < 0, "Boundary attribute " << attr << " of " << Surface(k)
                                              << " is not on the exterior boundary of "
                                                 "the mesh!");
    // The offsets of the planes are relative to the corner bbmin of the bounding box of the
    // mesh, so that comparing them does not depend on its distance from the origin (n · x
    // multiplies the rounding of n by |x|).
    std::array<double, 4> plane{};
    bool flat = true;
    mfem::Vector xs(3);
    ForEachSample(f,
                  [&](const mfem::Vector &x, const mfem::Vector &normal)
                  {
                    subtract(x, bbmin, xs);
                    if (plane == std::array<double, 4>{})
                    {
                      plane = {normal(0), normal(1), normal(2), normal * xs};
                    }
                    flat = flat && SamePlane(plane, normal, xs, tol);
                  });
    face_plane[f] = flat ? plane : std::array<double, 4>{};
    entry_faces[k].push_back(f);
  }
  auto IsFlat = [&](int f) { return face_plane.at(f) != std::array<double, 4>{}; };
  auto Absolute = [&](std::array<double, 4> plane)
  {
    plane[3] += plane[0] * bbmin(0) + plane[1] * bbmin(1) + plane[2] * bbmin(2);
    return plane;
  };

  // Parts: the faces of an entry connected through their edges, and only the coplanar ones
  // for normal extrusion.
  struct Part
  {
    int entry;
    std::vector<int> faces;
    std::array<double, 3> lo, hi, center;  // Of the bounding box
    std::string name;
    bool normal;
    config::PMLData block;
  };
  std::vector<Part> parts;
  mfem::Array<int> verts;
  auto FaceEdges = [&](int f)
  {
    mesh.GetFaceVertices(f, verts);
    std::vector<std::pair<int, int>> edges;
    for (int j = 0; j < verts.Size(); j++)
    {
      edges.push_back(std::minmax(verts[j], verts[(j + 1) % verts.Size()]));
    }
    return edges;
  };
  for (int k = 0; k < num_entries; k++)
  {
    const auto &data = pml[entries[k]];
    const auto type = data.extrusion.type;
    const auto &faces = entry_faces[k];
    MFEM_VERIFY(!faces.empty(), "No boundary elements found for " << Surface(k) << "!");
    std::map<std::pair<int, int>, std::vector<int>> edge_faces;
    for (std::size_t i = 0; i < faces.size(); i++)
    {
      for (const auto &e : FaceEdges(faces[i]))
      {
        edge_faces[e].push_back(static_cast<int>(i));
      }
      if (type == Extrusion::Type::NORMAL && !IsFlat(faces[i]))
      {
        mesh.GetFaceTransformation(faces[i], &T);
        T.Transform(mfem::Geometries.GetCenter(T.GetGeometryType()), x);
        MFEM_ABORT("The face of " << Surface(k) << " at (" << x(0) << ", " << x(1) << ", "
                                  << x(2)
                                  << ") is curved, which \"Extrusion\": \"Normal\" cannot "
                                     "extrude! Use the radial extrusion for a curved "
                                     "surface.");
      }
    }
    std::vector<int> part(faces.size(), -1);
    const int first_part = static_cast<int>(parts.size());
    for (std::size_t i = 0; i < faces.size(); i++)
    {
      if (part[i] >= 0)
      {
        continue;
      }
      parts.emplace_back().entry = k;
      std::vector<int> stack = {static_cast<int>(i)};
      part[i] = static_cast<int>(parts.size()) - 1;
      while (!stack.empty())
      {
        const int j = stack.back();
        stack.pop_back();
        for (const auto &e : FaceEdges(faces[j]))
        {
          for (const int l : edge_faces.at(e))
          {
            if (part[l] < 0 &&
                (type != Extrusion::Type::NORMAL ||
                 SamePlane(face_plane.at(faces[j]), face_plane.at(faces[l]), tol)))
            {
              part[l] = part[i];
              stack.push_back(l);
            }
          }
        }
      }
    }
    // The faces of each part in the order of their boundary elements, which keeps the order
    // of the extruded elements of a surface of one part.
    for (std::size_t i = 0; i < faces.size(); i++)
    {
      parts[part[i]].faces.push_back(faces[i]);
    }
    for (int p = first_part; p < static_cast<int>(parts.size()); p++)
    {
      std::array<double, 3> lo, hi;
      lo.fill(mfem::infinity());
      hi.fill(-mfem::infinity());
      for (const int f : parts[p].faces)
      {
        ForEachSample(f,
                      [&](const mfem::Vector &x, const mfem::Vector &)
                      {
                        for (int c = 0; c < 3; c++)
                        {
                          lo[c] = std::min(lo[c], x(c));
                          hi[c] = std::max(hi[c], x(c));
                        }
                      });
      }
      parts[p].lo = lo;
      parts[p].hi = hi;
      for (int c = 0; c < 3; c++)
      {
        parts[p].center[c] = 0.5 * (lo[c] + hi[c]);
      }
      const auto &c = parts[p].center;
      parts[p].name = (parts.size() == static_cast<std::size_t>(first_part + 1))
                          ? Surface(k)
                          : fmt::format("the part around ({:.6g}, {:.6g}, {:.6g}) of {}",
                                        c[0], c[1], c[2], Surface(k));
    }
  }

  // Two parts must not share an edge: a closed surface is one part, with one layer around
  // it, and the normal extrusion is for separate flat faces. Two layers which met along an
  // edge would overlap at a re-entrant edge, or be separated by their sides.
  std::map<std::pair<int, int>, int> edge_part;  // edge → part
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    for (const int f : parts[p].faces)
    {
      for (const auto &e : FaceEdges(f))
      {
        const auto [it, inserted] = edge_part.try_emplace(e, static_cast<int>(p));
        if (inserted || it->second == static_cast<int>(p))
        {
          continue;
        }
        const auto &a = parts[it->second], &b = parts[p];
        const bool normal =
            pml[entries[a.entry]].extrusion.type == Extrusion::Type::NORMAL ||
            pml[entries[b.entry]].extrusion.type == Extrusion::Type::NORMAL;
        const double *x1 = mesh.GetVertex(e.first), *x2 = mesh.GetVertex(e.second);
        MFEM_ABORT(
            "The PML is extruded from "
            << a.name << " and from " << b.name << ", which share the edge at "
            << fmt::format("({:.6g}, {:.6g}, {:.6g})", 0.5 * (x1[0] + x2[0]),
                           0.5 * (x1[1] + x2[1]), 0.5 * (x1[2] + x2[2]))
            << "! Two extruded parts must not share an edge: "
            << ((a.entry == b.entry)
                    ? "\"Extrusion\": \"Normal\" is for separate flat faces, such as "
                      "the two ends of a pipe, and without it a connected surface is "
                      "extruded as one layer."
                    : (normal ? "list their attributes in one entry without "
                                "\"Extrusion\": \"Normal\", which is for separate flat "
                                "faces, so that they are extruded as one layer."
                              : "list their attributes in one entry, so that they are "
                                "extruded as one layer.")));
      }
    }
  }
  // Nor meet at a vertex, so that each vertex of the surface moves along one direction.
  std::unordered_map<int, int> vertex_part;  // vertex → part
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    for (const int f : parts[p].faces)
    {
      mesh.GetFaceVertices(f, verts);
      for (const int v : verts)
      {
        const auto [it, inserted] = vertex_part.try_emplace(v, static_cast<int>(p));
        const double *x0 = mesh.GetVertex(v);
        MFEM_VERIFY(inserted || it->second == static_cast<int>(p),
                    "The PML is extruded from "
                        << parts[it->second].name << " and from " << parts[p].name
                        << ", which meet at the vertex "
                        << fmt::format("({:.6g}, {:.6g}, {:.6g})", x0[0], x0[1], x0[2])
                        << "! Two extruded parts must not touch: extrude the PML from "
                           "surfaces apart from each other, or from one surface around "
                           "them, which is extruded as one layer.");
      }
    }
  }

  // The direction and the depth of each part. Normal extrusion moves the nodes of a flat
  // part by the thickness along its normal, with the depth n · x - h. A box, whose faces
  // are all flat, normal to the axes, and on the sides of its bounding box, moves each node
  // x by t (x_i - p_i) / g_i along each axis i, for the closest point p of x on the core
  // and the distance g_i along the axis from p_i to the side beyond x_i: the outside of its
  // layer is the bounding box grown by t on its sides with a face (its PML sides), and the
  // layer is the Cartesian PML with the bounding box as its inner faces. The core must lie
  // on the other (open) sides, from which nothing moves, so that the layer ends flush with
  // them; by default, it is the centre of the bounding box moved onto the open sides. Any
  // other part moves along the rays d = (x - p) / |x - p| from the core, by default the
  // centre of its bounding box, and must be at a constant distance r₀ from it within the
  // tolerance, with the depth |x - p| - r₀. Every face must face its direction (rays from
  // the closest points on a convex set never cross, so the layer is then valid for any
  // thickness).
  auto Direction = [&](const Part &p, const double *x, double *d)
  {
    const auto &ex = p.block.extrusion;
    if (p.normal)
    {
      std::copy_n(ex.plane.begin(), 3, d);
    }
    else if (ex.depth == Extrusion::Depth::BOX)
    {
      const auto q = ClosestPointOnCore(ex.center, x);
      for (int c = 0; c < 3; c++)
      {
        d[c] = (x[c] > q[c])   ? (x[c] - q[c]) / (ex.box[1][c] - q[c])
               : (x[c] < q[c]) ? (x[c] - q[c]) / (q[c] - ex.box[0][c])
                               : 0.0;
      }
    }
    else
    {
      GetRay(ex.center, x, d);
    }
  };
  std::vector<std::string> depth_text;
  for (auto &p : parts)
  {
    p.block = pml[entries[p.entry]];
    auto &ex = p.block.extrusion;
    const auto &plane0 = face_plane.at(p.faces[0]);
    const bool flat = std::ranges::all_of(
        p.faces, [&](int f) { return SamePlane(plane0, face_plane.at(f), tol); });
    MFEM_VERIFY(!flat || ex.type != Extrusion::Type::RADIAL,
                "\"Extrusion\": \"Radial\" cannot extrude "
                    << p.name
                    << ", which is flat! A flat face is extruded along its normal: remove "
                       "\"Extrusion\": \"Radial\".");
    p.normal = (ex.type == Extrusion::Type::NORMAL) || flat;
    if (p.normal)
    {
      ex.depth = Extrusion::Depth::NORMAL;
      ex.plane = Absolute(plane0);
      depth_text.push_back(fmt::format("along its normal ({:.6g}, {:.6g}, {:.6g})",
                                       plane0[0], plane0[1], plane0[2]));
      continue;
    }
    // A surface of flat and curved faces, such as a closed cylinder, fits no shape.
    MFEM_VERIFY(
        std::ranges::all_of(p.faces, IsFlat) || std::ranges::none_of(p.faces, IsFlat),
        "The extruded PML does not fit "
            << p.name
            << ", which has flat and curved faces! Such a surface, for example a closed "
               "cylinder, cannot be extruded: extrude the PML from its ends alone, from "
               "its wall alone between other boundaries, or from a box or a sphere around "
               "the object.");

    // A box has its faces on its PML sides, and its core on its open sides.
    auto Axis = [](const std::array<double, 4> &plane)
    {
      for (int a = 0; a < 3; a++)
      {
        if (std::abs(plane[a]) > 1.0 - 1.0e-10)
        {
          return a;
        }
      }
      return -1;
    };
    const bool box = std::ranges::all_of(
        p.faces, [&](int f) { return IsFlat(f) && Axis(face_plane.at(f)) >= 0; });
    if (box)
    {
      ex.depth = Extrusion::Depth::BOX;
      ex.box = {p.lo, p.hi};
      ex.box_sides.fill(false);
      for (const int f : p.faces)
      {
        const auto plane = Absolute(face_plane.at(f));
        const int a = Axis(plane);
        const bool upper = plane[a] > 0.0;
        if (std::abs(plane[3] - (upper ? p.hi[a] : -p.lo[a])) > tol)
        {
          mesh.GetFaceTransformation(f, &T);
          T.Transform(mfem::Geometries.GetCenter(T.GetGeometryType()), x);
          MFEM_ABORT("The face of "
                     << p.name << " at (" << x(0) << ", " << x(1) << ", " << x(2)
                     << ") is not on the bounding box of the part, which is not a box (it "
                        "is L-shaped or stepped)! A layer cannot be extruded around a "
                        "re-entrant edge, where it would fold: extrude the PML from a box "
                        "around the domain instead.");
        }
        ex.box_sides[2 * a + upper] = true;
      }
      if (!ex.has_center)
      {
        ex.center[0] = ex.center[1] = p.center;
        for (int a = 0; a < 3; a++)
        {
          ex.center[0][a] = ex.box_sides[2 * a] ? ex.center[0][a] : p.lo[a];
          ex.center[1][a] = ex.box_sides[2 * a + 1] ? ex.center[1][a] : p.hi[a];
        }
      }
    }
    else if (!ex.has_center)
    {
      ex.center[0] = ex.center[1] = p.center;
    }
    // The core is printed exactly, in the form of "Center".
    const std::string core =
        (ex.center[0] == ex.center[1])
            ? fmt::format("point [{}, {}, {}]", ex.center[0][0], ex.center[0][1],
                          ex.center[0][2])
            : fmt::format("box [[{}, {}, {}], [{}, {}, {}]]", ex.center[0][0],
                          ex.center[0][1], ex.center[0][2], ex.center[1][0],
                          ex.center[1][1], ex.center[1][2]);
    if (box)
    {
      // The core is on the open sides, and inside of the PML sides.
      for (int f = 0; f < 6; f++)
      {
        const int a = f / 2;
        const double gap = (f % 2) ? p.hi[a] - ex.center[1][a] : ex.center[0][a] - p.lo[a];
        MFEM_VERIFY(ex.box_sides[f] ? gap > tol : std::abs(gap) <= tol,
                    "The " << core << " of the extrusion from " << p.name
                           << (ex.box_sides[f] ? " is not inside of its side "
                                               : " is not on its open side ")
                           << "{-x, +x, -y, +y, -z, +z}[" << f << "], at "
                           << ((f % 2) ? p.hi[a] : p.lo[a])
                           << "! The core of a box must lie on every side of its bounding "
                              "box without a face of the surface, so that the layer ends "
                              "flush with it, and inside of the others: set \"Center\" "
                              "accordingly.");
      }
      depth_text.push_back(fmt::format("per component from the {}, a box with the PML "
                                       "sides {{-x, +x, -y, +y, -z, +z}} {}",
                                       core, ex.box_sides));
    }
    for (const int f : p.faces)
    {
      ForEachSample(f,
                    [&](const mfem::Vector &x, const mfem::Vector &normal)
                    {
                      double d[3];
                      Direction(p, x.GetData(), d);
                      MFEM_VERIFY(
                          normal(0) * d[0] + normal(1) * d[1] + normal(2) * d[2] > 0.0,
                          "The face of "
                              << p.name << " at (" << x(0) << ", " << x(1) << ", " << x(2)
                              << ") does not face its closest point on the " << core
                              << ", from which the extrusion starts! Every face must face "
                                 "the core, or the layer would fold: set \"Center\".");
                    });
    }
    if (box)
    {
      continue;
    }
    double sum = 0.0, lo = mfem::infinity(), hi = -mfem::infinity();
    int count = 0;
    for (const int f : p.faces)
    {
      ForEachSample(f,
                    [&](const mfem::Vector &x, const mfem::Vector &)
                    {
                      const double dist = GetRay(ex.center, x.GetData(), nullptr);
                      sum += dist;
                      lo = std::min(lo, dist);
                      hi = std::max(hi, dist);
                      count++;
                    });
    }
    ex.distance = sum / count;
    const double deviation = std::max(hi - ex.distance, ex.distance - lo);
    MFEM_VERIFY(
        deviation <= PML_DISTANCE_TOL * ex.thickness,
        "The extruded PML does not fit "
            << p.name << ", whose distance from the " << core << " is " << lo << " to "
            << hi << " (the deviation from the mean " << ex.distance << " is "
            << 100.0 * deviation / ex.thickness << "% of the thickness, above "
            << 100.0 * PML_DISTANCE_TOL
            << "%)! The surface must be flat (extruded along its normal), at a constant "
               "distance from the core (a sphere around its centre, or the wall of a "
               "cylinder around its axis), or a box with its faces normal to the "
               "coordinate axes. Set \"Center\" to the centre of a sphere or the axis of a "
               "cylinder.");
    ex.depth = Extrusion::Depth::DISTANCE;
    depth_text.push_back(fmt::format("along the rays from the {}, at the distance {:.6g} "
                                     "(within {:.2g}% of the thickness)",
                                     core, ex.distance, 100.0 * deviation / ex.thickness));
  }

  // "Center" shapes only the parts which are not flat, and an entry must use it.
  for (int k = 0; k < num_entries; k++)
  {
    MFEM_VERIFY(!pml[entries[k]].extrusion.has_center ||
                    std::ranges::any_of(parts, [&](const Part &p)
                                        { return p.entry == k && !p.normal; }),
                "\"Center\" is not used by "
                    << Surface(k)
                    << ", whose parts are flat and extruded along their normals! Remove "
                       "\"Center\", which only shapes the parts which are not flat.");
  }

  // Position of the vertex v of the face f.
  auto FaceVertex = [&](int f, int v)
  {
    mesh.GetFaceVertices(f, verts);
    mesh.GetFaceTransformation(f, &T);
    const int j = static_cast<int>(std::ranges::find(verts, v) - verts.begin());
    T.Transform(mfem::Geometries.GetVertices(T.GetGeometryType())->IntPoint(j), x);
    return std::array<double, 3>{x(0), x(1), x(2)};
  };

  // In a box, an interface between two materials or a boundary with a boundary condition
  // (such as a trace) across a face must stay flat in the layer: the nodes on it must not
  // move across it, and where the trace of a boundary on the box ends, they must not move
  // along the trace, or the boundary would widen in the layer. The error gives the core
  // grown to span them, which keeps them flat.
  std::map<std::pair<int, int>, std::vector<int>> bdr_edges;  // edge → attributes
  const bool box =
      std::ranges::any_of(parts, [](const auto &p)
                          { return p.block.extrusion.depth == Extrusion::Depth::BOX; });
  for (int be = 0; box && be < nbe; be++)
  {
    if (!face_plane.contains(mesh.GetBdrElementFaceIndex(be)) &&
        std::ranges::binary_search(boundaries.attributes, mesh.GetBdrAttribute(be)))
    {
      mesh.GetBdrElementVertices(be, verts);
      for (int j = 0; j < verts.Size(); j++)
      {
        bdr_edges[std::minmax(verts[j], verts[(j + 1) % verts.Size()])].push_back(
            mesh.GetBdrAttribute(be));
      }
    }
  }
  for (const auto &p : parts)
  {
    if (p.block.extrusion.depth != Extrusion::Depth::BOX)
    {
      continue;
    }
    std::map<std::pair<int, int>, std::vector<int>> edge_faces;
    for (const int f : p.faces)
    {
      for (const auto &e : FaceEdges(f))
      {
        edge_faces[e].push_back(f);
      }
    }
    // The nodes at y on the face of normal n must not move along v, the normal of the
    // interface (or the direction of the end of a trace) on the face.
    auto core = p.block.extrusion.center;
    std::string crossing;
    auto Keep = [&](const std::array<double, 3> &y, const double *v, const double *n,
                    const std::string &what)
    {
      double d[3];
      Direction(p, y.data(), d);
      const double v_norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
      if (std::abs(d[0] * v[0] + d[1] * v[1] + d[2] * v[2]) <= 1.0e-8 * v_norm)
      {
        return;
      }
      for (int c = 0; c < 3; c++)
      {
        if (std::abs(n[c]) < 0.5 && std::abs(v[c]) > 1.0e-8 * v_norm)
        {
          core[0][c] = std::min(core[0][c], y[c]);
          core[1][c] = std::max(core[1][c], y[c]);
        }
      }
      if (crossing.empty())
      {
        crossing = fmt::format("{} crosses {} at ({:.6g}, {:.6g}, {:.6g})", what, p.name,
                               y[0], y[1], y[2]);
      }
    };
    struct TraceEnd
    {
      int edges = 0;
      std::array<double, 3> y, u, n;
    };
    std::map<std::pair<int, int>, TraceEnd> ends;  // (attribute, vertex) → trace end
    for (const auto &[e, f] : edge_faces)
    {
      int e1, e2, e3, e4;
      // Along an edge of the box, between two of its faces or a face and an open side,
      // there is no face to cross, but a boundary along it continues there: its edges count
      // for the ends of its trace.
      const bool across =
          f.size() == 2 && SamePlane(face_plane.at(f[0]), face_plane.at(f[1]), tol);
      mesh.GetFaceElements(f[0], &e1, &e2);
      mesh.GetFaceElements(f.back(), &e3, &e4);
      const int a1 = mesh.GetAttribute(e1), a2 = mesh.GetAttribute(e3);
      const auto it = bdr_edges.find(e);
      if ((a1 == a2 || !across) && it == bdr_edges.end())
      {
        continue;
      }
      const auto x1 = FaceVertex(f[0], e.first), x2 = FaceVertex(f[0], e.second);
      const auto &n = face_plane.at(f[0]);
      // The normal m = (x2 - x1) × n of the interface, through the edge and normal to the
      // face.
      const double u[3] = {x2[0] - x1[0], x2[1] - x1[1], x2[2] - x1[2]};
      double m[3] = {u[1] * n[2] - u[2] * n[1], u[2] * n[0] - u[0] * n[2],
                     u[0] * n[1] - u[1] * n[0]};
      const auto what =
          (a1 != a2) ? fmt::format("The interface between the materials of the domain "
                                   "attributes {} and {}",
                                   a1, a2)
                     : fmt::format("Boundary attribute {}", it->second[0]);
      if (across)
      {
        for (const auto &y : {x1, x2})
        {
          Keep(y, m, n.data(), what);
        }
      }
      for (const int attr : (it == bdr_edges.end()) ? std::vector<int>{} : it->second)
      {
        for (const auto &[v, y] : {std::pair{e.first, x1}, std::pair{e.second, x2}})
        {
          auto &end = ends[{attr, v}];
          end.edges++;
          end.y = y;
          end.u = {u[0], u[1], u[2]};
          end.n = {n[0], n[1], n[2]};
        }
      }
    }
    for (const auto &[key, end] : ends)
    {
      if (end.edges == 1)
      {
        Keep(end.y, end.u.data(), end.n.data(),
             fmt::format("Boundary attribute {}", key.first));
      }
    }
    MFEM_VERIFY(crossing.empty(),
                crossing << ", where the extrusion would not keep it flat: make the core "
                            "span it, as \"Center\": "
                         << fmt::format("[[{}, {}, {}], [{}, {}, {}]]", core[0][0],
                                        core[0][1], core[0][2], core[1][0], core[1][1],
                                        core[1][2])
                         << ", so that it stays flat through the PML.");
  }

  // Columns of vertices along the directions of the vertices of the parts, and the edges of
  // each part with their number of faces in it.
  struct Column
  {
    double x[3], d[3], h;
    int layers;
  };
  std::unordered_map<int, int> column;  // vertex → first new vertex
  std::vector<Column> column_base;
  std::vector<std::map<std::pair<int, int>, int>> part_edges(parts.size());
  int num_new_vertices = 0;
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    const int N = parts[p].block.extrusion.layers;
    for (const int f : parts[p].faces)
    {
      mesh.GetFaceVertices(f, verts);
      mesh.GetFaceTransformation(f, &T);
      for (int j = 0; j < verts.Size(); j++)
      {
        if (column.try_emplace(verts[j], nv + num_new_vertices).second)
        {
          num_new_vertices += N;
          T.Transform(mfem::Geometries.GetVertices(T.GetGeometryType())->IntPoint(j), x);
          auto &c = column_base.emplace_back();
          std::copy_n(x.GetData(), 3, c.x);
          Direction(parts[p], x.GetData(), c.d);
          c.layers = N;
          c.h = parts[p].block.extrusion.thickness / N;
        }
        part_edges[p][std::minmax(verts[j], verts[(j + 1) % verts.Size()])]++;
      }
    }
  }
  auto LayerVertex = [&](int v, int k) { return (k == 0) ? v : column.at(v) + k - 1; };

  // Ports and Floquet boundaries must not touch the surface, and periodic boundaries only
  // parts extruded along their normal, the same direction on the two sides of the periodic
  // boundary. The other boundaries through the edges of a part are extruded into
  // quadrilaterals with their attribute, with the two boundary elements of a face of a
  // periodic boundary (merged by mfem::Mesh::MakePeriodic) into two on the same face, so
  // that the layer is periodic too.
  std::vector<int> rejected, periodic;
  for (const auto &[idx, data] : boundaries.lumpedport)
  {
    for (const auto &elem : data.elements)
    {
      rejected.insert(rejected.end(), elem.attributes.begin(), elem.attributes.end());
    }
  }
  for (const auto &[idx, data] : boundaries.waveport)
  {
    rejected.insert(rejected.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &[idx, data] : boundaries.floquetport)
  {
    rejected.insert(rejected.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &data : boundaries.periodic.boundary_pairs)
  {
    periodic.insert(periodic.end(), data.donor_attributes.begin(),
                    data.donor_attributes.end());
    periodic.insert(periodic.end(), data.receiver_attributes.begin(),
                    data.receiver_attributes.end());
  }
  std::ranges::sort(rejected);
  std::ranges::sort(periodic);
  std::map<std::pair<int, std::pair<int, int>>, std::vector<std::pair<int, int>>>
      sides;  // (part, edge) → (attr, face)
  int num_sides = 0;
  auto AddSide = [&](int p, const std::pair<int, int> &edge, int attr, int face)
  {
    auto &side = sides[{p, edge}];
    if (std::ranges::none_of(side, [&](const auto &s) { return s.first == attr; }))
    {
      MFEM_VERIFY(side.empty() || side[0].second == face,
                  "Boundary attributes " << side[0].first << " and " << attr
                                         << " share an edge of " << parts[p].name
                                         << ", which cannot be extruded!");
      side.emplace_back(attr, face);
      num_sides += parts[p].block.extrusion.layers;
    }
  };
  for (int be = 0; be < nbe; be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (face_plane.contains(mesh.GetBdrElementFaceIndex(be)))
    {
      continue;
    }
    mesh.GetBdrElementVertices(be, verts);
    std::set<int> touched;
    for (const int v : verts)
    {
      const auto it = vertex_part.find(v);
      if (it != vertex_part.end())
      {
        touched.insert(it->second);
      }
    }
    for (const int p : touched)
    {
      MFEM_VERIFY(!std::ranges::binary_search(rejected, attr),
                  "Boundary attribute " << attr << " of a port or Floquet boundary touches "
                                        << parts[p].name << ", which is not supported!");
      MFEM_VERIFY(
          parts[p].normal || !std::ranges::binary_search(periodic, attr),
          "Periodic boundary attribute "
              << attr << " touches " << parts[p].name
              << ", which is extruded along rays: the rays would flare the two sides of "
                 "the periodic boundary differently! Only a flat part extruded along its "
                 "normal may have periodic boundaries along its edges.");
    }
    // A layer extruded along rays which ends on the boundary must end flush with it: the
    // nodes on the edge move along the boundary.
    const int face = mesh.GetBdrElementFaceIndex(be);
    mesh.GetBdrElementTransformation(be, &T);
    const auto &corners = *mfem::Geometries.GetVertices(T.GetGeometryType());
    for (int j = 0; j < verts.Size(); j++)
    {
      const auto it = edge_part.find(std::minmax(verts[j], verts[(j + 1) % verts.Size()]));
      if (it != edge_part.end())
      {
        const int p = it->second;
        AddSide(p, it->first, attr, face);
        for (const int k : {j, (j + 1) % verts.Size()})
        {
          if (parts[p].normal || part_edges[p].at(it->first) != 1)
          {
            continue;
          }
          T.SetIntPoint(&corners.IntPoint(k));
          T.Transform(corners.IntPoint(k), x);
          mfem::CalcOrtho(T.Jacobian(), normal);
          double d[3];
          Direction(parts[p], x.GetData(), d);
          MFEM_VERIFY(std::abs(d[0] * normal(0) + d[1] * normal(1) + d[2] * normal(2)) <=
                          1.0e-8 * normal.Norml2(),
                      "The layer extruded from "
                          << parts[p].name << " does not end flush with the boundary "
                          << "attribute " << attr << " at (" << x(0) << ", " << x(1) << ", "
                          << x(2)
                          << "): the core must lie on that boundary, as the centre of a "
                             "half sphere on its ground plane, or on the open sides of a "
                             "box (set \"Center\").");
        }
      }
    }
  }

  // Attributes of the extruded elements, one per part and attribute of the elements below,
  // and of the back of each layer: by default, one larger than the largest boundary
  // attribute of the mesh, of the configuration, and of the configured back attributes.
  // Both are above the attributes of the configuration, which need not be in the mesh, so
  // that no entry for another attribute applies to the layer.
  int attr_max = mesh.attributes.Max(), back_max = mesh.bdr_attributes.Max();
  for (const int attr : domains.attributes)
  {
    attr_max = std::max(attr_max, attr);
  }
  for (const auto *attributes : {&boundaries.attributes, &boundaries.postpro.attributes})
  {
    for (const int attr : *attributes)
    {
      back_max = std::max(back_max, attr);
    }
  }
  for (const int i : entries)
  {
    const int back = pml[i].extrusion.back_attribute;
    MFEM_VERIFY(back == 0 || mesh.bdr_attributes.Find(back) < 0,
                "\"BackAttribute\" " << back
                                     << " is already a boundary attribute of the mesh!");
    back_max = std::max(back_max, back);
  }
  std::vector<std::vector<int>> face_attr(parts.size());
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    auto &block = parts[p].block;
    auto &ex = block.extrusion;
    if (ex.back_attribute == 0)
    {
      ex.back_attribute = back_max + 1;
    }
    ex.base_attributes.clear();
    for (const int f : parts[p].faces)
    {
      int e1, e2;
      mesh.GetFaceElements(f, &e1, &e2);
      ex.base_attributes.push_back(mesh.GetAttribute(e1));
    }
    std::ranges::sort(ex.base_attributes);
    ex.base_attributes.erase(std::ranges::unique(ex.base_attributes).begin(),
                             ex.base_attributes.end());
    block.attributes.resize(ex.base_attributes.size());
    std::iota(block.attributes.begin(), block.attributes.end(), attr_max + 1);
    for (const int f : parts[p].faces)
    {
      int e1, e2;
      mesh.GetFaceElements(f, &e1, &e2);
      face_attr[p].push_back(
          attr_max + 1 +
          static_cast<int>(
              std::ranges::lower_bound(ex.base_attributes, mesh.GetAttribute(e1)) -
              ex.base_attributes.begin()));
    }
    attr_max += static_cast<int>(block.attributes.size());
  }

  // Build the new mesh: the original elements and boundary elements, followed by the
  // extruded ones.
  int num_new_elements = 0;
  for (const auto &p : parts)
  {
    num_new_elements += static_cast<int>(p.faces.size()) * p.block.extrusion.layers;
  }
  auto new_mesh = std::make_unique<mfem::Mesh>(
      3, nv + num_new_vertices, ne + num_new_elements,
      nbe + static_cast<int>(face_plane.size()) + num_sides, 3);
  for (int v = 0; v < nv; v++)
  {
    new_mesh->AddVertex(mesh.GetVertex(v));
  }
  for (const auto &c : column_base)
  {
    for (int k = 1; k <= c.layers; k++)
    {
      new_mesh->AddVertex(c.x[0] + k * c.h * c.d[0], c.x[1] + k * c.h * c.d[1],
                          c.x[2] + k * c.h * c.d[2]);
    }
  }
  for (int e = 0; e < ne; e++)
  {
    new_mesh->AddElement(mesh.GetElement(e)->Duplicate(new_mesh.get()));
  }
  struct NewElement
  {
    int part, face, layer;
  };
  std::vector<NewElement> new_elements;
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    for (std::size_t i = 0; i < parts[p].faces.size(); i++)
    {
      mesh.GetFaceVertices(parts[p].faces[i], verts);
      const int m = verts.Size();
      for (int k = 0; k < parts[p].block.extrusion.layers; k++)
      {
        int v[8];
        for (int j = 0; j < m; j++)
        {
          v[j] = LayerVertex(verts[j], k);
          v[m + j] = LayerVertex(verts[j], k + 1);
        }
        (m == 3) ? new_mesh->AddWedge(v, face_attr[p][i])
                 : new_mesh->AddHex(v, face_attr[p][i]);
        new_elements.push_back({static_cast<int>(p), parts[p].faces[i], k});
      }
    }
  }
  for (int be = 0; be < nbe; be++)
  {
    new_mesh->AddBdrElement(mesh.GetBdrElement(be)->Duplicate(new_mesh.get()));
  }
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    const auto &ex = parts[p].block.extrusion;
    for (const int f : parts[p].faces)
    {
      mesh.GetFaceVertices(f, verts);
      int v[4];
      for (int j = 0; j < verts.Size(); j++)
      {
        v[j] = LayerVertex(verts[j], ex.layers);
      }
      (verts.Size() == 3) ? new_mesh->AddBdrTriangle(v, ex.back_attribute)
                          : new_mesh->AddBdrQuad(v, ex.back_attribute);
    }
  }
  for (const auto &[key, side] : sides)
  {
    const auto &[p, edge] = key;
    for (const auto &[attr, face] : side)
    {
      for (int k = 0; k < parts[p].block.extrusion.layers; k++)
      {
        new_mesh->AddBdrQuad(LayerVertex(edge.first, k), LayerVertex(edge.second, k),
                             LayerVertex(edge.second, k + 1),
                             LayerVertex(edge.first, k + 1), attr);
      }
    }
  }
  constexpr bool generate_bdr = false;
  new_mesh->FinalizeTopology(generate_bdr);
  new_mesh->CheckBdrElementOrientation(true);

  // High-order nodes: the original elements keep theirs, and each node of an extruded
  // element is the point of the face below at its reference coordinates (x, y), moved along
  // its own direction to its depth.
  if (nodes)
  {
    TransferHighOrderNodes(mesh, *new_mesh);
    mfem::GridFunction &new_nodes = *new_mesh->GetNodes();
    mfem::Array<int> vdofs;
    mfem::Vector loc;
    for (int e = ne; e < new_mesh->GetNE(); e++)
    {
      const auto &[p, f, k] = new_elements[e - ne];
      const auto &ex = parts[p].block.extrusion;
      const mfem::IntegrationRule &ir = new_nodes.FESpace()->GetFE(e)->GetNodes();
      mesh.GetFaceTransformation(f, &T);
      // For a box, the displacements of the vertices of the face, interpolated bilinearly:
      // the displacement has kinks at the sides of the core, which would fold elements of
      // higher order across them.
      const bool box = (ex.depth == Extrusion::Depth::BOX);
      double d_vertex[4][3];
      if (box)
      {
        const auto &corners = *mfem::Geometries.GetVertices(T.GetGeometryType());
        for (int j = 0; j < corners.GetNPoints(); j++)
        {
          T.Transform(corners.IntPoint(j), x);
          Direction(parts[p], x.GetData(), d_vertex[j]);
        }
      }
      new_nodes.FESpace()->GetElementVDofs(e, vdofs);
      loc.SetSize(vdofs.Size());
      for (int j = 0; j < ir.GetNPoints(); j++)
      {
        const mfem::IntegrationPoint &ip = ir.IntPoint(j);
        mfem::IntegrationPoint ip_face;
        ip_face.Set2(ip.x, ip.y);
        T.Transform(ip_face, x);
        double d[3];
        if (box)
        {
          const bool triangle = (T.GetGeometryType() == mfem::Geometry::TRIANGLE);
          const double w[4] = {triangle ? 1.0 - ip.x - ip.y : (1.0 - ip.x) * (1.0 - ip.y),
                               triangle ? ip.x : ip.x * (1.0 - ip.y),
                               triangle ? ip.y : ip.x * ip.y,
                               triangle ? 0.0 : (1.0 - ip.x) * ip.y};
          for (int c = 0; c < 3; c++)
          {
            d[c] = w[0] * d_vertex[0][c] + w[1] * d_vertex[1][c] + w[2] * d_vertex[2][c] +
                   (triangle ? 0.0 : w[3] * d_vertex[3][c]);
          }
        }
        else
        {
          Direction(parts[p], x.GetData(), d);
        }
        for (int c = 0; c < 3; c++)
        {
          x(c) += (k + ip.z) * ex.thickness / ex.layers * d[c];
        }
        for (int c = 0; c < 3; c++)
        {
          loc(j + c * ir.GetNPoints()) = x(c);
        }
      }
      new_nodes.SetSubVector(vdofs, loc);
    }
  }

  // Every extruded element must have a positive Jacobian.
  for (int e = ne; e < new_mesh->GetNE(); e++)
  {
    new_mesh->GetElementTransformation(e, &T);
    const auto geom = T.GetGeometryType();
    for (const auto *ir :
         {mfem::Geometries.GetVertices(geom), &mfem::IntRules.Get(geom, 2 * order + 1)})
    {
      for (int j = 0; j < ir->GetNPoints(); j++)
      {
        T.SetIntPoint(&ir->IntPoint(j));
        if (T.Jacobian().Det() <= 0.0)
        {
          const auto &[p, f, k] = new_elements[e - ne];
          T.Transform(ir->IntPoint(j), x);
          MFEM_ABORT("The element of layer "
                     << k + 1 << " extruded from " << parts[p].name
                     << " has a non-positive Jacobian at (" << x(0) << ", " << x(1) << ", "
                     << x(2) << "): the faces of the surface must face their direction ("
                     << depth_text[p] << ")!");
        }
      }
    }
  }

  // Each entry is replaced by the blocks of its parts.
  std::vector<config::PMLData> blocks;
  for (std::size_t i = 0, k = 0; i < pml.size(); i++)
  {
    if (!pml[i].IsExtruded())
    {
      blocks.push_back(std::move(pml[i]));
      continue;
    }
    for (std::size_t p = 0; p < parts.size(); p++)
    {
      if (parts[p].entry != static_cast<int>(k))
      {
        continue;
      }
      const auto &ex = parts[p].block.extrusion;
      const int N = ex.layers, nf = static_cast<int>(parts[p].faces.size());
      Mpi::Print("Extruded {:d} layer{} of {:d} element{} from {} (thickness {:.3e}, {}), "
                 "with attributes {} and back boundary attribute {:d}\n",
                 N, (N > 1) ? "s" : "", nf, (nf > 1) ? "s" : "", parts[p].name,
                 ex.thickness, depth_text[p], fmt::join(parts[p].block.attributes, ", "),
                 ex.back_attribute);
      blocks.push_back(std::move(parts[p].block));
    }
    k++;
  }
  pml = std::move(blocks);
  orig_mesh = std::move(new_mesh);
}

// Conformally bisect a set of mesh edges by inserting a midpoint on each and splitting
// every tetrahedron and boundary element incident on a split edge into two. Unlike
// mfem::Mesh::GeneralRefinement, this performs a purely local edge-fan split with no
// marked-edge/longest-edge selection and no global conformity-closure propagation. This is
// essential for periodic meshes: MFEM's conforming bisection keys the new midpoint on the
// collapsed vertex pair and cannot keep the two periodic copies of a seam edge consistent,
// which corrupts the seam (aborting later in STable3D). A local edge-fan split touches only
// the ring of elements around each edge, leaving the rest of the mesh (and the periodic
// identification) untouched. The inserted midpoints are later duplicated by the regular
// interior-boundary cracking pass, which decouples the two sides of the crack.
int LocalEdgeSplit(std::unique_ptr<mfem::Mesh> &orig_mesh,
                   const std::vector<std::pair<int, int>> &edges)
{
  // Only pure tetrahedral meshes are supported.
  MFEM_VERIFY(orig_mesh->Dimension() == 3, "LocalEdgeSplit only supports 3D meshes!");
  {
    const auto element_types = mesh::CheckElements(*orig_mesh);
    MFEM_VERIFY(element_types.has_simplices && !element_types.has_hexahedra &&
                    !element_types.has_prisms && !element_types.has_pyramids,
                "LocalEdgeSplit only supports pure tetrahedral meshes!");
  }
  if (edges.empty())
  {
    return 0;
  }

  std::unique_ptr<mfem::Table> vert_to_elem(orig_mesh->GetVertexToElementTable());
  auto edge_ring = [&](int v0, int v1)
  {
    const int *e0 = vert_to_elem->GetRow(v0);
    std::unordered_set<int> at_v0(e0, e0 + vert_to_elem->RowSize(v0));
    std::vector<int> ring;
    const int *e1 = vert_to_elem->GetRow(v1);
    for (int i = 0; i < vert_to_elem->RowSize(v1); i++)
    {
      if (at_v0.find(e1[i]) != at_v0.end())
      {
        ring.push_back(e1[i]);
      }
    }
    return ring;
  };

  // Select a maximal independent set of candidate edges: greedily accept an edge only if
  // none of the tetrahedra in its ring already belong to an accepted edge. Each accepted
  // edge is assigned a unique midpoint vertex id (appended after the original vertices).
  // Map from a sorted vertex pair to the midpoint vertex id. The ids are assigned in a
  // second pass over the (sorted) map so that they increase in the same order the midpoint
  // vertices are subsequently added via AddVertex below; assigning during the (input-order)
  // selection loop would mismatch the id with the AddVertex order whenever the input edge
  // order differs from the sorted-key order, corrupting midpoint coordinates.
  std::map<std::pair<int, int>, int> edge_midpoint;
  std::unordered_set<int> claimed_elem;
  for (const auto &e : edges)
  {
    int v0 = e.first, v1 = e.second;
    auto ring = edge_ring(v0, v1);
    MFEM_VERIFY(!ring.empty(), "Edge to split has no incident elements!");
    bool conflict = false;
    for (int el : ring)
    {
      if (claimed_elem.contains(el))
      {
        conflict = true;
        break;
      }
    }
    if (conflict)
    {
      continue;  // Defer to a subsequent pass
    }
    for (int el : ring)
    {
      claimed_elem.insert(el);
    }
    edge_midpoint[{std::min(v0, v1), std::max(v0, v1)}] = -1;  // id assigned below
  }
  const int num_split = static_cast<int>(edge_midpoint.size());
  MFEM_VERIFY(num_split > 0, "Failed to select any edge to split!");
  {
    int v_mid = orig_mesh->GetNV();
    for (auto &[edge, mid] : edge_midpoint)
    {
      mid = v_mid++;
    }
  }

  // For each element / boundary element, find the (at most one, by independence) split edge
  // it contains, returning the matching midpoint id and the local endpoint vertices, or -1.
  auto find_split_edge = [&edge_midpoint](const int *v, int nv, const int(*edge_vert)[2],
                                          int nedge, int &lv0, int &lv1)
  {
    for (int le = 0; le < nedge; le++)
    {
      int a = v[edge_vert[le][0]], b = v[edge_vert[le][1]];
      auto it = edge_midpoint.find({std::min(a, b), std::max(a, b)});
      if (it != edge_midpoint.end())
      {
        lv0 = edge_vert[le][0];
        lv1 = edge_vert[le][1];
        return it->second;
      }
    }
    return -1;
  };
  static constexpr int tet_edge_vert[6][2] = {{0, 1}, {1, 2}, {2, 0},
                                              {0, 3}, {1, 3}, {2, 3}};
  static constexpr int tri_edge_vert[3][2] = {{0, 1}, {1, 2}, {2, 0}};

  // Count split elements / boundary elements to size the new mesh.
  int n_split_elem = 0, n_split_bdr = 0;
  for (int e = 0; e < orig_mesh->GetNE(); e++)
  {
    int lv0, lv1;
    if (find_split_edge(orig_mesh->GetElement(e)->GetVertices(), 4, tet_edge_vert, 6, lv0,
                        lv1) >= 0)
    {
      n_split_elem++;
    }
  }
  for (int be = 0; be < orig_mesh->GetNBE(); be++)
  {
    int lv0, lv1;
    if (find_split_edge(orig_mesh->GetBdrElement(be)->GetVertices(), 3, tri_edge_vert, 3,
                        lv0, lv1) >= 0)
    {
      n_split_bdr++;
    }
  }

  const int new_nv = orig_mesh->GetNV() + num_split;
  const int new_ne = orig_mesh->GetNE() + n_split_elem;
  const int new_nbe = orig_mesh->GetNBE() + n_split_bdr;
  auto new_mesh = std::make_unique<mfem::Mesh>(orig_mesh->Dimension(), new_nv, new_ne,
                                               new_nbe, orig_mesh->SpaceDimension());
  for (int v = 0; v < orig_mesh->GetNV(); v++)
  {
    new_mesh->AddVertex(orig_mesh->GetVertex(v));
  }
  // Midpoint coordinates (arithmetic average; curved geometry is fixed up below for
  // high-order meshes via per-parent node synthesis). The map iteration order (sorted keys)
  // matches the id assignment above, so the vertex AddVertex returns equals the stored id.
  for (const auto &[edge, mid] : edge_midpoint)
  {
    double coord[3] = {0.0, 0.0, 0.0};
    const double *c0 = orig_mesh->GetVertex(edge.first);
    const double *c1 = orig_mesh->GetVertex(edge.second);
    for (int d = 0; d < orig_mesh->SpaceDimension(); d++)
    {
      coord[d] = 0.5 * (c0[d] + c1[d]);
    }
    int added = new_mesh->AddVertex(coord);
    MFEM_VERIFY(added == mid, "Midpoint vertex id mismatch: AddVertex returned "
                                  << added << " but edge midpoint id is " << mid
                                  << "; vertex add order must match id assignment order!");
  }

  // Add elements: a tet containing a split edge bisects into two children (one per endpoint
  // replaced by the midpoint); all others are copied unchanged.
  for (int e = 0; e < orig_mesh->GetNE(); e++)
  {
    const int *v = orig_mesh->GetElement(e)->GetVertices();
    int lv0, lv1;
    int mid = find_split_edge(v, 4, tet_edge_vert, 6, lv0, lv1);
    if (mid < 0)
    {
      new_mesh->AddElement(orig_mesh->GetElement(e)->Duplicate(new_mesh.get()));
      continue;
    }
    int attr = orig_mesh->GetAttribute(e);
    for (int child = 0; child < 2; child++)
    {
      int cv[4];
      for (int i = 0; i < 4; i++)
      {
        cv[i] = (i == ((child == 0) ? lv0 : lv1)) ? mid : v[i];
      }
      new_mesh->AddTet(cv, attr);
    }
  }
  for (int be = 0; be < orig_mesh->GetNBE(); be++)
  {
    const mfem::Element *bel = orig_mesh->GetBdrElement(be);
    const int *bv = bel->GetVertices();
    int lv0, lv1;
    int mid = find_split_edge(bv, 3, tri_edge_vert, 3, lv0, lv1);
    if (mid < 0)
    {
      new_mesh->AddBdrElement(bel->Duplicate(new_mesh.get()));
      continue;
    }
    int attr = bel->GetAttribute();
    for (int child = 0; child < 2; child++)
    {
      int cv[3];
      for (int i = 0; i < 3; i++)
      {
        cv[i] = (i == ((child == 0) ? lv0 : lv1)) ? mid : bv[i];
      }
      new_mesh->AddBdrTriangle(cv, attr);
    }
  }

  constexpr bool generate_bdr = false;
  new_mesh->FinalizeTopology(generate_bdr);

  // Synthesize high-order node coordinates for the split (child) elements, accounting for
  // the change in element count. Unsplit elements transfer their nodes 1:1; each child of a
  // split tet evaluates the parent's nodal field at the child's nodes mapped into the
  // parent reference frame (same idiom as MeshTetToHex). For linear meshes (no Nodes) the
  // geometric midpoint above is exact and nothing more is needed.
  if (orig_mesh->GetNodes())
  {
    new_mesh->EnsureNodes();
    auto *orig_fespace = orig_mesh->GetNodes()->FESpace();
    new_mesh->SetCurvature(orig_fespace->GetMaxElementOrder(), orig_fespace->IsDGSpace(),
                           orig_mesh->SpaceDimension(), orig_fespace->GetOrdering());
    const int sdim = orig_mesh->SpaceDimension();
    const auto *orig_FE = orig_fespace->GetTypicalFE();
    const auto *child_FE = new_mesh->GetNodes()->FESpace()->GetTypicalFE();

    // Reference-space vertex locations of a tetrahedron.
    static constexpr double ref_vert[4][3] = {
        {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

    mfem::Array<int> orig_dofs, child_dofs;
    mfem::Vector dof_vals(orig_FE->GetDof() * sdim);
    mfem::DenseMatrix dof_vals_mat(dof_vals.GetData(), orig_FE->GetDof(), sdim);
    mfem::DenseMatrix shape(orig_FE->GetDof(), child_FE->GetDof());
    mfem::DenseMatrix point_matrix(child_FE->GetDof(), sdim);
    mfem::Vector col;

    int new_e = 0;
    for (int e = 0; e < orig_mesh->GetNE(); e++)
    {
      const int *v = orig_mesh->GetElement(e)->GetVertices();
      int lv0, lv1;
      int mid = find_split_edge(v, 4, tet_edge_vert, 6, lv0, lv1);
      if (mid < 0)
      {
        // Unsplit: copy nodes directly.
        orig_fespace->GetElementVDofs(e, orig_dofs);
        orig_mesh->GetNodes()->GetSubVector(orig_dofs, dof_vals);
        new_mesh->GetNodes()->FESpace()->GetElementVDofs(new_e, child_dofs);
        new_mesh->GetNodes()->SetSubVector(child_dofs, dof_vals);
        new_e++;
        continue;
      }
      // Split tet: the child replaces one endpoint of the split edge with the edge midpoint
      // (reference midpoint of the two endpoint reference coordinates).
      double ref_mid[3];
      for (int d = 0; d < 3; d++)
      {
        ref_mid[d] = 0.5 * (ref_vert[lv0][d] + ref_vert[lv1][d]);
      }
      orig_mesh->GetNodes()->GetElementDofValues(e, dof_vals);
      for (int child = 0; child < 2; child++)
      {
        double child_ref[4][3];
        for (int i = 0; i < 4; i++)
        {
          for (int d = 0; d < 3; d++)
          {
            child_ref[i][d] = ref_vert[i][d];
          }
        }
        int replace = (child == 0) ? lv0 : lv1;
        for (int d = 0; d < 3; d++)
        {
          child_ref[replace][d] = ref_mid[d];
        }
        for (int j = 0; j < child_FE->GetNodes().Size(); j++)
        {
          const auto &cn = child_FE->GetNodes()[j];
          mfem::IntegrationPoint ip;
          double L0 = 1.0 - cn.x - cn.y - cn.z, L1 = cn.x, L2 = cn.y, L3 = cn.z;
          double p[3];
          for (int d = 0; d < 3; d++)
          {
            p[d] = L0 * child_ref[0][d] + L1 * child_ref[1][d] + L2 * child_ref[2][d] +
                   L3 * child_ref[3][d];
          }
          ip.x = p[0];
          ip.y = p[1];
          ip.z = p[2];
          shape.GetColumnReference(j, col);
          orig_FE->CalcShape(ip, col);
        }
        MultAtB(shape, dof_vals_mat, point_matrix);
        new_mesh->GetNodes()->FESpace()->GetElementVDofs(new_e, child_dofs);
        new_mesh->GetNodes()->SetSubVector(child_dofs, point_matrix.GetData());
        new_e++;
      }
    }
  }

  orig_mesh = std::move(new_mesh);
  return num_split;
}

}  // namespace mesh

namespace
{

void ReorderMeshElements(mfem::Mesh &mesh, bool print, mesh::NodalFields *fields)
{
  mfem::Array<int> ordering;
  if constexpr (false)
  {
    // Gecko reordering.
    mfem::Array<int> tentative;
    int outer = 3, inner = 3, window = 4, period = 2;
    double best_cost = mfem::infinity();
    for (int i = 0; i < outer; i++)
    {
      int seed = i + 1;
      double cost =
          mesh.GetGeckoElementOrdering(tentative, inner, window, period, seed, true);
      if (cost < best_cost)
      {
        ordering = tentative;
        best_cost = cost;
      }
    }
    if (print)
    {
      Mpi::Print("Final cost: {:e}\n", best_cost);
    }
  }
  else
  {
    // (Faster) Hilbert reordering.
    mesh.GetHilbertElementOrdering(ordering);
    const auto record = fields ? fields->TakeRecord() : mesh::NodalFields::Record{};
    mesh.ReorderElements(ordering);
    if (fields)
    {
      fields->Reassign(mesh, record);
    }
  }
}

std::unordered_map<int, int> GetFaceToBdrElementMap(const mfem::Mesh &mesh,
                                                    const config::BoundaryData &boundaries)
{
  std::unordered_map<int, int> face_to_be;
  face_to_be.reserve(mesh.GetNBE());
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    int f, o, e1 = -1, e2 = -1;
    mesh.GetBdrElementFace(be, &f, &o);
    int attr = mesh.GetBdrAttribute(be);
    if (!boundaries.periodic.boundary_pairs.empty())
    {
      for (const auto &data : boundaries.periodic.boundary_pairs)
      {
        const auto &da = data.donor_attributes, &ra = data.receiver_attributes;
        auto donor = std::ranges::find(da, attr) != da.end();
        auto receiver = std::ranges::find(ra, attr) != ra.end();
        if (donor || receiver)
        {
          mesh.GetFaceElements(f, &e1, &e2);
          MFEM_VERIFY(e1 >= 0 && e2 >= 0,
                      "Mesh is not periodic on attribute " << attr << "!");
        }
      }
    }
    MFEM_VERIFY((e1 >= 0 && e2 >= 0) || !face_to_be.contains(f),
                "A non-periodic face ("
                    << f << ") cannot have multiple boundary elements! Attributes: " << attr
                    << ' ' << mesh.GetBdrAttribute(face_to_be[f]));
    face_to_be[f] = be;
  }
  return face_to_be;
}

std::unordered_map<int, int> CheckMesh(const mfem::Mesh &mesh,
                                       const config::BoundaryData &boundaries)
{
  // Check for:
  //   (1) Boundary elements with no prescribed boundary condition, and
  //   (2) Boundary faces which have no boundary element.
  auto bdr_marker =
      mesh::AttrToMarker(mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0,
                         boundaries.attributes, true);
  std::unordered_map<int, int> face_to_be = GetFaceToBdrElementMap(mesh, boundaries);
  std::unordered_set<int> bdr_warn_list;
  int bdr_face_warn = 0;
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    int e1, e2;
    mesh.GetFaceElements(f, &e1, &e2);
    if (e1 >= 0 && e2 >= 0)
    {
      continue;  // Only consider true exterior faces
    }
    auto it = face_to_be.find(f);
    if (it != face_to_be.end())
    {
      int attr = mesh.GetBdrAttribute(it->second);
      if (!bdr_marker[attr - 1])
      {
        // Boundary element with no prescribed boundary condition.
        bdr_warn_list.insert(attr);
      }
    }
    else
    {
      // Boundary face with no attached boundary element.
      bdr_face_warn++;
    }
  }
  if (!bdr_warn_list.empty())
  {
    Mpi::Warning("One or more external boundary attributes has no associated boundary "
                 "condition!\n\"PMC\"/\"ZeroCharge\" condition is assumed!\n");
    utils::PrettyPrint(bdr_warn_list, "Boundary attribute list:");
    Mpi::Print("\n");
  }
  if (bdr_face_warn)
  {
    Mpi::Warning("{:d} mesh faces with no associated boundary element exist on the domain "
                 "boundary!\n",
                 bdr_face_warn);
  }
  return face_to_be;
}

template <typename T>
class EdgeRefinementMesh : public mfem::Mesh
{
private:
  // Container with keys being pairs of vertex indices (match row/column indices of v_to_v)
  // of edges which we desire to be refined.
  const T &refinement_edges;

  void MarkTetMeshForRefinement(const mfem::DSTable &v_to_v) override
  {
    // The standard tetrahedral refinement in MFEM is to mark the longest edge of each tet
    // for the first refinement. We hack this marking here in order to prioritize refinement
    // of edges which are part of internal boundary faces being marked for refinement. This
    // should hopefully limit the amount of extra refinement required to ensure conformity
    // after the marked elements are refined. Marking will then discover only the longest
    // edges, which are those within the boundary to be cracked.
    mfem::Array<mfem::real_t> lengths;
    mfem::Array<std::array<mfem::real_t, 6>> keys;
    GetEdgeLengths2(v_to_v, lengths, keys);
    const auto min_length = 0.01 * lengths.Min();
    for (int i = 0; i < v_to_v.NumberOfRows(); i++)
    {
      for (mfem::DSTable::RowIterator it(v_to_v, i); !it; ++it)
      {
        int j = it.Column();
        if (!refinement_edges.contains({i, j}))
        {
          // "Zero" the edge lengths which do not connect vertices on the interface. Avoid
          // zero-length edges just in case.
          lengths[it.Index()] = min_length;
        }
      }
    }

    // Finish marking (see mfem::Mesh::MarkTetMeshForRefinement): edges of equal length are
    // ordered by their keys (vector, then smaller vertex).
    for (int i = 0; i < NumOfElements; i++)
    {
      if (elements[i]->GetType() == mfem::Element::TETRAHEDRON)
      {
        MFEM_ASSERT(dynamic_cast<mfem::Tetrahedron *>(elements[i]),
                    "Unexpected non-Tetrahedron element type!");
        static_cast<mfem::Tetrahedron *>(elements[i])->MarkEdge(v_to_v, lengths, keys);
      }
    }
    for (int i = 0; i < NumOfBdrElements; i++)
    {
      if (boundary[i]->GetType() == mfem::Element::TRIANGLE)
      {
        MFEM_ASSERT(dynamic_cast<mfem::Triangle *>(boundary[i]),
                    "Unexpected non-Triangle element type!");
        static_cast<mfem::Triangle *>(boundary[i])->MarkEdge(v_to_v, lengths, keys);
      }
    }
  }

public:
  EdgeRefinementMesh(mfem::Mesh &&mesh, const T &refinement_edges)
    : mfem::Mesh(std::move(mesh)), refinement_edges(refinement_edges)
  {
  }
};

template <typename T>
struct UnorderedPair
{
  T first, second;
  UnorderedPair(T first, T second) : first(first), second(second) {}
  bool operator==(const UnorderedPair &v) const
  {
    return ((v.first == first && v.second == second) ||
            (v.first == second && v.second == first));
  }
};

template <typename T>
struct UnorderedPairHasher
{
  std::size_t operator()(const UnorderedPair<T> &v) const
  {
    // Simple hash function for a pair, see https://tinyurl.com/2k4phapb.
    return std::hash<T>()(std::min(v.first, v.second)) ^
           std::hash<T>()(std::max(v.first, v.second)) << 1;
  }
};

int AddInterfaceBdrElements(IoData &iodata, std::unique_ptr<mfem::Mesh> &orig_mesh,
                            std::unordered_map<int, int> &face_to_be, MPI_Comm comm,
                            mesh::NodalFields *fields)
{
  // By default, interior boundaries with boundary conditions applying to each side
  // separately are cracked, as well as impedance and conductivity sheets modeled as two
  // independent surfaces ("Crack"). Lumped ports are never cracked, which would give
  // invalid results.
  const auto crack_boundary_attributes =
      iodata.boundaries.GetMeshCrackAttributes(iodata.model.crack_bdr_elements);

  // Return if nothing to do. Otherwise, count vertices and boundary elements to add.
  if (crack_boundary_attributes.empty() && !iodata.model.add_bdr_elements)
  {
    return 1;  // Success
  }

  if (face_to_be.size() != static_cast<std::size_t>(orig_mesh->GetNBE()))
  {
    face_to_be = GetFaceToBdrElementMap(*orig_mesh, iodata.boundaries);
  }
  int new_nv = orig_mesh->GetNV();
  int new_nbe = orig_mesh->GetNBE();

  // Duplicate internal boundary elements from the given boundary attribute list, cracking
  // the mesh such that domain elements on either side are no longer coupled. Correctly
  // handles cracks where more than two domains intersect as well as seams where a crack
  // ends and the vertices are not duplicated.
  std::unordered_set<int> crack_bdr_elem;
  std::unordered_map<int, std::vector<std::pair<int, std::unordered_set<int>>>>
      crack_vert_duplicates;
  std::unique_ptr<mfem::Table> vert_to_elem;
  if (!crack_boundary_attributes.empty() && iodata.model.crack_bdr_elements.value_or(true))
  {
    auto crack_bdr_marker = mesh::AttrToMarker(
        orig_mesh->bdr_attributes.Size() ? orig_mesh->bdr_attributes.Max() : 0,
        crack_boundary_attributes, true);
    std::unordered_set<int> external_attributes;
    for (int be = 0; be < orig_mesh->GetNBE(); be++)
    {
      if (crack_bdr_marker[orig_mesh->GetBdrAttribute(be) - 1])
      {
        int f, o, e1, e2;
        orig_mesh->GetBdrElementFace(be, &f, &o);
        orig_mesh->GetFaceElements(f, &e1, &e2);
        if (e1 >= 0 && e2 >= 0)
        {
          crack_bdr_elem.insert(be);
          iodata.boundaries.cracked_attributes.insert(orig_mesh->GetBdrAttribute(be));
        }
        else
        {
          external_attributes.insert(orig_mesh->GetBdrAttribute(be));
        }
      }
    }
    MFEM_VERIFY(crack_bdr_elem.empty() || !orig_mesh->Nonconforming(),
                "Duplicating internal boundary elements for interior boundaries is not "
                "supported for nonconforming meshes!");
    std::vector<int> mixed_attributes;
    std::set_intersection(iodata.boundaries.cracked_attributes.begin(),
                          iodata.boundaries.cracked_attributes.end(),
                          external_attributes.begin(), external_attributes.end(),
                          std::back_inserter(mixed_attributes));
    if (!mixed_attributes.empty())
    {
      MFEM_WARNING("Found boundary attribute with internal and external boundary elements: "
                   << fmt::format("{}", fmt::join(mixed_attributes, " "))
                   << ". Impedance boundary conditions for these attributes will give "
                      "erroneous results, consider separating into different attributes!");
    }
    vert_to_elem.reset(orig_mesh->GetVertexToElementTable());  // Owned by caller
    const mfem::Table &elem_to_face =
        (orig_mesh->Dimension() == 2 ? orig_mesh->ElementToEdgeTable()
                                     : orig_mesh->ElementToFaceTable());
    int new_nv_dups = 0;
    for (auto be : crack_bdr_elem)
    {
      const mfem::Element *bdr_el = orig_mesh->GetBdrElement(be);
      const int *verts = bdr_el->GetVertices();
      for (int i = 0; i < bdr_el->GetNVertices(); i++)
      {
        // Skip vertices we have already processed.
        const auto v = verts[i];
        if (crack_vert_duplicates.contains(v))
        {
          continue;
        }

        // Collect connected components of elements connected to the vertex. Perform BFS
        // on graph of all elements connected to this vertex, where adjacencies are
        // determined by face connectivity excluding the crack faces.
        std::vector<std::unordered_set<int>> components;
        const int *elems = vert_to_elem->GetRow(v);
        std::unordered_set<int> unvisited(elems, elems + vert_to_elem->RowSize(v));
        while (!unvisited.empty())
        {
          auto &component = components.emplace_back();
          component.reserve(unvisited.size());
          std::queue<int> que;
          que.push(*unvisited.begin());
          unvisited.erase(unvisited.begin());
          while (!que.empty())
          {
            // Process the current node.
            int e = que.front();
            que.pop();
            component.insert(e);

            // Add neighbors.
            const int *faces = elem_to_face.GetRow(e);
            for (int j = 0; j < elem_to_face.RowSize(e); j++)
            {
              const auto f = faces[j];
              {
                auto it = face_to_be.find(f);
                if (it != face_to_be.end() && crack_bdr_elem.contains(it->second))
                {
                  // Skip element-element connectivities which cross the crack.
                  continue;
                }
              }
              int e1, e2;
              orig_mesh->GetFaceElements(f, &e1, &e2);
              MFEM_VERIFY(
                  e == e1 || e == e2,
                  "Unexpected face-element connectivity in internal boundary cracking!");
              int nbr = (e == e1) ? e2 : e1;
              if (nbr >= 0)
              {
                auto it = unvisited.find(nbr);
                if (it != unvisited.end())
                {
                  que.push(nbr);
                  unvisited.erase(it);
                }
              }
            }
          }
        }
        MFEM_VERIFY(
            !components.empty(),
            "No connected components found for elements adjacent to a crack vertex!");
#if defined(MFEM_DEBUG)
        {
          std::size_t visited_size = 0;
          for (const auto &component : components)
          {
            visited_size += component.size();
          }
          MFEM_VERIFY(visited_size == static_cast<std::size_t>(vert_to_elem->RowSize(v)),
                      "Failed to visit all elements in neighborhood of vertex when "
                      "counting connected components!");
        }
#endif

        // Save mapping from original vertex to duplicate vertices, and the corresponding
        // element groupings requiring renumbering. The first group doesn't need
        // renumbering so is not saved. We still keep entries for non-duplicated crack
        // vertices in the set to track them as processed, however.
        auto &vert_components = crack_vert_duplicates.try_emplace(v).first->second;
        for (auto it = components.begin() + 1; it != components.end(); ++it)
        {
          vert_components.emplace_back(-1, std::move(*it));
          new_nv_dups++;
        }
      }
    }

    // After processing all boundary elements, check if there are any elements which need
    // refinement in order to successfully decouple both sides. This happens if we have an
    // edge interior to the crack which connects to seam vertices (non-duplicated vertices
    // attached to crack boundary elements). A previous implementation of refinement
    // considered for refinement just all boundary elements with all attached vertices
    // lying on the seam, but this doesn't catch all required cases.
    if (iodata.model.refine_crack_elements)
    {
      std::unordered_map<UnorderedPair<int>, std::vector<int>, UnorderedPairHasher<int>>
          coarse_crack_edge_to_be;
      for (auto be : crack_bdr_elem)
      {
        const mfem::Element *bdr_el = orig_mesh->GetBdrElement(be);
        const int *verts = bdr_el->GetVertices();
        for (int i = 0; i < bdr_el->GetNEdges(); i++)
        {
          auto v0 = verts[bdr_el->GetEdgeVertices(i)[0]],
               v1 = verts[bdr_el->GetEdgeVertices(i)[1]];
          MFEM_ASSERT(crack_vert_duplicates.contains(v0) &&
                          crack_vert_duplicates.contains(v1),
                      "Unable to locate crack vertices for an interior boundary element!");
          if (crack_vert_duplicates[v0].empty() && crack_vert_duplicates[v1].empty())
          {
            // This is a seam edge, so add the attached boundary element to a list. The
            // check for the edge being interior to the crack is indicated by visiting more
            // than once.
            auto it = coarse_crack_edge_to_be.find({v0, v1});
            auto &adjacent_be =
                (it == coarse_crack_edge_to_be.end())
                    ? coarse_crack_edge_to_be.try_emplace({v0, v1}).first->second
                    : it->second;
            adjacent_be.push_back(be);
          }
        }
      }
      // Remove all seam edges which are on the "outside" of the crack (visited only
      // once).
      std::erase_if(coarse_crack_edge_to_be,
                    [](const auto &kv) { return kv.second.size() == 1; });
      // Static reporting variables so can persist across retries.
      static int new_ne_ref = 0;
      static int new_ref_its = 0;
      if (!coarse_crack_edge_to_be.empty())
      {
        // Locally refine the mesh using conformal refinement. If necessary, convert the
        // mesh to simplices first to enable conforming refinement (this will do nothing
        // if the mesh is already a simplex mesh).
        // Note: Eventually we can implement manual conforming face refinement of pairs of
        // elements sharing a face for all element types (insert a vertex at the boundary
        // element center and connect it to all other element vertices). For now, this adds
        // complexity and making use of conformal simplex refinement seems good enough for
        // most use cases.
        int ne = orig_mesh->GetNE();
        SplitMeshElements(orig_mesh, true, false, fields);
        if (ne != orig_mesh->GetNE())
        {
          face_to_be.clear();
          return 0;  // Mesh was converted to simplices, start over
        }
        const bool periodic = !iodata.boundaries.periodic.boundary_pairs.empty();
        if (!periodic)
        {
          // Non-periodic mesh: use MFEM's marked-edge conforming refinement.
          std::unordered_map<int, int> elem_to_refine;
          for (const auto &[edge, adjacent_be] : coarse_crack_edge_to_be)
          {
            for (auto be : adjacent_be)
            {
              int f, o, e1, e2;
              orig_mesh->GetBdrElementFace(be, &f, &o);
              orig_mesh->GetFaceElements(f, &e1, &e2);
              MFEM_ASSERT(e1 >= 0 && e2 >= 0,
                          "Invalid internal boundary element connectivity!");
              elem_to_refine[e1]++;  // Value-initialized to 0 at first access
              elem_to_refine[e2]++;
            }
          }
          mfem::Array<mfem::Refinement> refinements;
          refinements.Reserve(elem_to_refine.size());
          for (const auto &[e, count] : elem_to_refine)
          {
            // Tetrahedral bisection (vs. default octasection) will result in fewer added
            // elements at the cost of a potential minor mesh quality degradation.
            refinements.Append(mfem::Refinement(e, mfem::Refinement::X));
          }
          if (mesh::CheckElements(*orig_mesh).has_simplices)
          {
            // Mark tetrahedral mesh for refinement before doing local refinement. This is a
            // bit of a strange pattern to override the standard conforming refinement of
            // the mfem::Mesh class. We want to implement our own edge marking of the
            // tetrahedra, so we move the mesh to a constructed derived class object, mark
            // it, and then move assign it to the original base class object before
            // refining. All of these moves should be cheap without any extra memory
            // allocation. Also, we mark the mesh every time to ensure multiple rounds of
            // refinement target the interior boundary (we don't care about preserving the
            // refinement hierarchy).
            constexpr bool refine = true, fix_orientation = false;
            const auto record = fields ? fields->TakeRecord() : mesh::NodalFields::Record{};
            EdgeRefinementMesh ref_mesh(std::move(*orig_mesh), coarse_crack_edge_to_be);
            ref_mesh.Finalize(refine, fix_orientation);
            *orig_mesh = std::move(ref_mesh);
            if (fields)
            {
              fields->Reassign(*orig_mesh, record);
            }
          }
          orig_mesh->GeneralRefinement(refinements, 0);
          if (fields)
          {
            fields->Update();
          }
        }
        else
        {
          // Periodic mesh: MFEM's GeneralRefinement keys new midpoints on the collapsed
          // vertex pairs and cannot keep the two periodic copies of an identified seam edge
          // consistent, corrupting the seam and aborting later in STable3D. Use a manual,
          // purely local edge-fan bisection (LocalEdgeSplit) that touches only the ring of
          // elements around each flagged edge with no global conformity closure, so the
          // periodic seam is never disturbed. The inserted midpoints are decoupled by the
          // regular cracking pass on the subsequent retry.
          std::vector<std::pair<int, int>> split_edges;
          split_edges.reserve(coarse_crack_edge_to_be.size());
          for (const auto &[edge, adjacent_be] : coarse_crack_edge_to_be)
          {
            split_edges.emplace_back(edge.first, edge.second);
          }
          MFEM_VERIFY(!fields, "Design velocities are not available on periodic meshes!");
          mesh::LocalEdgeSplit(orig_mesh, split_edges);
        }
        new_ne_ref += orig_mesh->GetNE() - ne;
        new_ref_its++;
        face_to_be.clear();
        return 0;  // Mesh was refined, start over
      }
      else if (new_ne_ref > 0)
      {
        Mpi::Print(
            "Added {:d} elements in {:d} iterations of local bisection for under-resolved "
            "interior boundaries\n",
            new_ne_ref, new_ref_its);
      }
    }

    new_nv += new_nv_dups;
    new_nbe += crack_bdr_elem.size();
    if (!crack_bdr_elem.empty())
    {
      Mpi::Print("Added {:d} duplicate vertices for interior boundaries in the mesh\n",
                 new_nv_dups);
      Mpi::Print(
          "Added {:d} duplicate boundary elements for interior boundaries in the mesh\n",
          crack_bdr_elem.size());
    }
  }

  // Add new boundary elements at material interfaces or on the exterior boundary of the
  // simulation domain, if there is not already a boundary element present.
  std::unordered_map<int, int> new_face_bdr_elem;
  if (iodata.model.add_bdr_elements)
  {
    int new_nbe_ext = 0, new_nbe_int = 0;
    for (int f = 0; f < orig_mesh->GetNumFaces(); f++)
    {
      // Skip all faces which already have an associated boundary element (this includes
      // any boundary elements which were duplicated during cracking in the previous step).
      if (face_to_be.contains(f))
      {
        continue;
      }
      int e1, e2;
      orig_mesh->GetFaceElements(f, &e1, &e2);
      if (e1 < 0 || e2 < 0)
      {
        if constexpr (false)
        {
          Mpi::Print("Adding exterior boundary element!\n");
        }
        new_face_bdr_elem[f] = 1;
        new_nbe_ext++;
      }
      else if (orig_mesh->GetAttribute(e1) != orig_mesh->GetAttribute(e2))
      {
        if constexpr (false)
        {
          Mpi::Print("Adding material interface boundary element!\n");
        }
        new_face_bdr_elem[f] = 1;
        new_nbe_int++;
      }
    }
    MFEM_VERIFY(new_nbe_ext + new_nbe_int == 0 || !orig_mesh->Nonconforming(),
                "Adding material interface boundary elements is not supported for "
                "nonconforming meshes!");

    new_nbe += (new_nbe_ext + new_nbe_int);
    if (new_nbe_ext > 0)
    {
      Mpi::Print("Added {:d} boundary elements for exterior boundaries to the mesh\n",
                 new_nbe_ext);
    }
    if (new_nbe_int > 0)
    {
      Mpi::Print("Added {:d} boundary elements for material interfaces to the mesh\n",
                 new_nbe_int);
    }
  }

  // Export the mesh before cracking, as SaveAdaptMesh saves an adapted mesh. Not every
  // process holds the serial mesh here, so the root writes it alone.
  if (iodata.model.export_prerefined_mesh && Mpi::Root(comm))
  {
    WriteSerialMesh(mesh::PreprocessedMeshPath(iodata), MPI_COMM_SELF, *orig_mesh);
  }

  // Create the new mesh. We can't just add the new vertices and boundary elements to the
  // original mesh, because we need to keep it around in order to transfer the high-order
  // nodes information to the new mesh.
  if (new_nv == orig_mesh->GetNV() && new_nbe == orig_mesh->GetNBE())
  {
    return 1;  // Success
  }
  auto new_mesh =
      std::make_unique<mfem::Mesh>(orig_mesh->Dimension(), new_nv, orig_mesh->GetNE(),
                                   new_nbe, orig_mesh->SpaceDimension());

  // Copy vertices and domain and boundary elements.
  for (int v = 0; v < orig_mesh->GetNV(); v++)
  {
    new_mesh->AddVertex(orig_mesh->GetVertex(v));
  }
  for (int e = 0; e < orig_mesh->GetNE(); e++)
  {
    mfem::Element *el = orig_mesh->GetElement(e)->Duplicate(new_mesh.get());
    new_mesh->AddElement(el);
  }
  for (int be = 0; be < orig_mesh->GetNBE(); be++)
  {
    mfem::Element *bdr_el = orig_mesh->GetBdrElement(be)->Duplicate(new_mesh.get());
    new_mesh->AddBdrElement(bdr_el);
  }

  // Add duplicated vertices from interior boundary cracking, renumber the vertices of
  // domain and boundary elements to tear the mesh, and add new crack boundary elements.
  if (!crack_boundary_attributes.empty() && !crack_bdr_elem.empty())
  {
    // Add duplicate vertices. We assign the vertex number of the duplicated vertex in order
    // to update the element connectivities in the next step.
    for (auto &[orig_v, vert_components] : crack_vert_duplicates)
    {
      for (auto &[dup_v, component] : vert_components)
      {
        dup_v = new_mesh->AddVertex(orig_mesh->GetVertex(orig_v));
      }
    }

    // Renumber the duplicated vertex in the domain elements.
    for (const auto &[orig_v, vert_components] : crack_vert_duplicates)
    {
      if (vert_components.empty())
      {
        continue;  // Can skip vertices which were not duplicated
      }
      const int *elems = vert_to_elem->GetRow(orig_v);
      for (int i = 0; i < vert_to_elem->RowSize(orig_v); i++)
      {
        // Find vertex in the element.
        const auto e = elems[i];
        mfem::Element *el = new_mesh->GetElement(e);
        int *verts = el->GetVertices(), j;
        for (j = 0; j < el->GetNVertices(); j++)
        {
          if (verts[j] == orig_v)
          {
            break;
          }
        }
        MFEM_VERIFY(j < el->GetNVertices(), "Unable to locate vertex in element!");

        // Find the correct duplicate for this vertex. It's OK if the element is not in
        // any of the connected components, this indicates that it keeps the original
        // vertex and its connectivity is unmodified.
        for (const auto &[dup_v, component] : vert_components)
        {
          if (component.contains(e))
          {
            verts[j] = dup_v;
            break;
          }
        }
      }
    }

    // Finally, we insert the new duplicate boundary elements for the crack interface and
    // also renumber the original boundary elements. To renumber the original boundary
    // elements in the mesh, we use the updated vertex connectivity from the torn elements
    // in the new mesh (done above).
    const mfem::Table &elem_to_face =
        (orig_mesh->Dimension() == 2 ? orig_mesh->ElementToEdgeTable()
                                     : orig_mesh->ElementToFaceTable());
    for (int be = 0; be < orig_mesh->GetNBE(); be++)
    {
      // Whether on the crack or not, we renumber the boundary element vertices as needed
      // based on the neighboring element. For non-crack boundary elements, both
      // neighboring elements must be part of the same connected component. First we find
      // the index of the face in the old element, which should match the new element.
      int f, o, e1, e2;
      orig_mesh->GetBdrElementFace(be, &f, &o);
      orig_mesh->GetFaceElements(f, &e1, &e2);
      MFEM_VERIFY(e1 >= 0, "Boundary element with no attached elements!");
      const int *faces = elem_to_face.GetRow(e1);
      int i;
      for (i = 0; i < elem_to_face.RowSize(e1); i++)
      {
        if (faces[i] == f)
        {
          break;
        }
      }
      MFEM_VERIFY(i < elem_to_face.RowSize(e1), "Unable to locate face in element!");

      // Update the boundary element vertices.
      mfem::Element *bdr_el = new_mesh->GetBdrElement(be);
      const mfem::Element *el = new_mesh->GetElement(e1);
      for (int j = 0; j < bdr_el->GetNVertices(); j++)
      {
        bdr_el->GetVertices()[j] =
            el->GetVertices()[(orig_mesh->Dimension() == 2 ? el->GetEdgeVertices(i)
                                                           : el->GetFaceVertices(i))[j]];
      }

      // Add the duplicate boundary element for boundary elements on the crack.
      if (crack_bdr_elem.contains(be))
      {
        faces = elem_to_face.GetRow(e2);
        for (i = 0; i < elem_to_face.RowSize(e2); i++)
        {
          if (faces[i] == f)
          {
            break;
          }
        }
        MFEM_VERIFY(i < elem_to_face.RowSize(e2), "Unable to locate face in element!");

        // Add the interface boundary element attached to element 2 (the other part of the
        // pair has been attached to element 1 in the previous step).
        bdr_el = bdr_el->Duplicate(new_mesh.get());
        el = new_mesh->GetElement(e2);
        for (int j = 0; j < bdr_el->GetNVertices(); j++)
        {
          bdr_el->GetVertices()[j] =
              el->GetVertices()[(orig_mesh->Dimension() == 2 ? el->GetEdgeVertices(i)
                                                             : el->GetFaceVertices(i))[j]];
        }
        new_mesh->AddBdrElement(bdr_el);
      }
    }
  }

  // Add new boundary elements.
  if (iodata.model.add_bdr_elements && !new_face_bdr_elem.empty())
  {
    // Some (1-based) boundary attributes may be empty since they were removed from the
    // original mesh, but to keep attributes the same as config file we don't compress the
    // list.
    const mfem::Table &elem_to_face =
        (orig_mesh->Dimension() == 2 ? orig_mesh->ElementToEdgeTable()
                                     : orig_mesh->ElementToFaceTable());
    int bdr_attr_max =
        orig_mesh->bdr_attributes.Size() ? orig_mesh->bdr_attributes.Max() : 0;
    for (int f = 0; f < orig_mesh->GetNumFaces(); f++)
    {
      if (new_face_bdr_elem[f] > 0)
      {
        // Assign new unique attribute based on attached elements. Save so that the
        // attributes of e1 and e2 can be easily referenced using the new attribute. Since
        // attributes are in 1-based indexing, a, b > 0. See also
        // https://en.wikipedia.org/wiki/Pairing_function.
        int e1, e2, a = 0, b = 0;
        orig_mesh->GetFaceElements(f, &e1, &e2);
        if (e1 >= 0 && e2 >= 0)
        {
          a = std::max(orig_mesh->GetAttribute(e1), orig_mesh->GetAttribute(e2));
          b = (a == orig_mesh->GetAttribute(e1)) ? orig_mesh->GetAttribute(e2)
                                                 : orig_mesh->GetAttribute(e1);
        }
        else  // e1 >= 0
        {
          a = orig_mesh->GetAttribute(e1);
          b = 0;
        }
        MFEM_VERIFY(a + b > 0, "Invalid new boundary element attribute!");
        long long int l_new_attr =
            bdr_attr_max + (((a + b) * (long long int)(a + b + 1)) / 2) + a;
        int new_attr = mfem::internal::to_int(l_new_attr);  // At least bdr_attr_max + 1

        // Add the boundary elements with the new boundary attribute. The element vertices
        // may have been renumbered in the new mesh, so the new face is not necessarily
        // just a duplicate of the old one. First we find the index of the face in the old
        // element, which should match the new element.
        const int *faces = elem_to_face.GetRow(e1);
        int i;
        for (i = 0; i < elem_to_face.RowSize(e1); i++)
        {
          if (faces[i] == f)
          {
            break;
          }
        }
        MFEM_VERIFY(i < elem_to_face.RowSize(e1), "Unable to locate face in element!");

        // Now add the boundary element(s).
        mfem::Element *bdr_el = orig_mesh->GetFace(f)->Duplicate(new_mesh.get());
        bdr_el->SetAttribute(new_attr);
        const mfem::Element *el = new_mesh->GetElement(e1);
        for (int j = 0; j < bdr_el->GetNVertices(); j++)
        {
          bdr_el->GetVertices()[j] =
              el->GetVertices()[(orig_mesh->Dimension() == 2 ? el->GetEdgeVertices(i)
                                                             : el->GetFaceVertices(i))[j]];
        }
        new_mesh->AddBdrElement(bdr_el);
        if constexpr (false)
        {
          Mpi::Print(
              "Adding boundary element with attribute {:d} from elements {:d} and {:d}\n",
              new_attr, a, b);
        }
        if (new_face_bdr_elem[f] > 1)
        {
          // Flip order of vertices to reverse normal direction of the second added element.
          bdr_el = bdr_el->Duplicate(new_mesh.get());
          std::reverse(bdr_el->GetVertices(),
                       bdr_el->GetVertices() + bdr_el->GetNVertices());
          new_mesh->AddBdrElement(bdr_el);
          if constexpr (false)
          {
            Mpi::Print("Adding second boundary element with attribute {:d} from elements "
                       "{:d} and {:d}\n",
                       new_attr, a, b);
          }
        }
      }
    }
  }

  // MFEM identifies a face by its three smallest vertex numbers, so the two faces of a
  // cracked quadrilateral with three vertices on the crack front (at a corner of the crack)
  // would merge. Numbering the crack front vertices last puts each face's own vertex among
  // its three.
  if (std::any_of(crack_bdr_elem.begin(), crack_bdr_elem.end(), [&orig_mesh](int be)
                  { return orig_mesh->GetBdrElement(be)->GetNVertices() == 4; }))
  {
    const int nv = new_mesh->GetNV(), sdim = new_mesh->SpaceDimension();
    std::vector<bool> front(nv, false);
    for (const auto &[v, vert_components] : crack_vert_duplicates)
    {
      front[v] = vert_components.empty();
    }
    std::vector<int> perm(nv);
    int next = 0;
    for (bool last : {false, true})
    {
      for (int v = 0; v < nv; v++)
      {
        if (front[v] == last)
        {
          perm[v] = next++;
        }
      }
    }
    std::vector<double> x(static_cast<std::size_t>(nv) * sdim);
    for (int v = 0; v < nv; v++)
    {
      std::copy(new_mesh->GetVertex(v), new_mesh->GetVertex(v) + sdim,
                x.begin() + v * sdim);
    }
    for (int v = 0; v < nv; v++)
    {
      std::copy(x.begin() + v * sdim, x.begin() + (v + 1) * sdim,
                new_mesh->GetVertex(perm[v]));
    }
    auto renumber = [&perm](mfem::Element &el)
    {
      for (int j = 0; j < el.GetNVertices(); j++)
      {
        el.GetVertices()[j] = perm[el.GetVertices()[j]];
      }
    };
    for (int e = 0; e < new_mesh->GetNE(); e++)
    {
      renumber(*new_mesh->GetElement(e));
    }
    for (int be = 0; be < new_mesh->GetNBE(); be++)
    {
      renumber(*new_mesh->GetBdrElement(be));
    }
  }

  // Finalize the new mesh topology, and copy mesh curvature information if needed. This
  // copies the nodes over correctly accounting for the element topology changes (the number
  // of elements in the mesh has not changed, just their connectivity has).
  constexpr bool generate_bdr = false;
  new_mesh->FinalizeTopology(generate_bdr);
  if (orig_mesh->GetNodes())
  {
    TransferHighOrderNodes(*orig_mesh, *new_mesh);
  }
  if (fields)
  {
    fields->TransferElements(*new_mesh);
  }

  // If we have added cracks for interior boundary elements, apply a very very small
  // perturbation to separate the duplicated boundary elements on either side and prevent
  // them from lying exactly on top of each other. This is mostly just for visualization
  // and can be increased in magnitude for debugging.
  if (!crack_boundary_attributes.empty() && !crack_bdr_elem.empty() &&
      iodata.model.crack_displ_factor > 0.0)
  {
    // mfem::Mesh::MoveNodes expects byNODES ordering when using vertices.
    mfem::GridFunction *nodes = new_mesh->GetNodes();
    mfem::Ordering::Type ordering =
        nodes ? nodes->FESpace()->GetOrdering() : mfem::Ordering::byNODES;
    int sdim = new_mesh->SpaceDimension();
    int nv = nodes ? nodes->Size() / sdim : new_mesh->GetNV();
    auto Index = [ordering, sdim, nv](int v, int d)
    { return (ordering == mfem::Ordering::byVDIM) ? sdim * v + d : d * nv + v; };
    mfem::Vector normal(sdim);
    mfem::IsoparametricTransformation T;
    mfem::Array<int> dofs;

    // Compute the displacement as the average normal of the attached boundary elements.
    mfem::Vector displacements(nv * sdim);
    displacements = 0.0;
    double h_min = mfem::infinity();
    const mfem::Table &elem_to_face =
        (orig_mesh->Dimension() == 2 ? orig_mesh->ElementToEdgeTable()
                                     : orig_mesh->ElementToFaceTable());
    const mfem::Table &new_elem_to_face =
        (new_mesh->Dimension() == 2 ? new_mesh->ElementToEdgeTable()
                                    : new_mesh->ElementToFaceTable());
    for (auto be : crack_bdr_elem)
    {
      // Get the neighboring elements (same indices in the old and new mesh).
      int f, o, e1, e2;
      orig_mesh->GetBdrElementFace(be, &f, &o);
      orig_mesh->GetFaceElements(f, &e1, &e2);

      // Perturb both new boundary elements in opposite directions.
      for (auto e : {e1, e2})
      {
        // Find the index of the face in the old element, which matches the new element, so
        // we can get the list of all vertices or nodes to perturb.
        const int *faces = elem_to_face.GetRow(e);
        int i;
        for (i = 0; i < elem_to_face.RowSize(e); i++)
        {
          if (faces[i] == f)
          {
            break;
          }
        }
        MFEM_VERIFY(i < elem_to_face.RowSize(e), "Unable to locate face in element!");

        // Compute the element normal, oriented to point outward from element 1 initially.
        int new_f = new_elem_to_face.GetRow(e)[i];
        if (e == e1)
        {
          new_mesh->GetFaceTransformation(new_f, &T);
          const mfem::IntegrationPoint &ip =
              mfem::Geometries.GetCenter(T.GetGeometryType());
          T.SetIntPoint(&ip);
          mfem::CalcOrtho(T.Jacobian(), normal);
          double s = normal.Norml2();
          h_min = std::min(h_min, std::sqrt(s));
          normal /= -s;  // We could also area-weight the average normal
        }
        else  // e == e2
        {
          normal *= -1.0;
        }

        // For all "nodes" associated with this crack face, update the direction of their
        // displacements.
        auto NodeUpdate = [&](int v)
        {
          for (int d = 0; d < sdim; d++)
          {
            const int idx = Index(v, d);
            displacements(idx) += normal(d);
          }
        };
        if (nodes)
        {
          nodes->FESpace()->GetFaceDofs(new_f, dofs);
          for (int j = 0; j < dofs.Size(); j++)
          {
            NodeUpdate(dofs[j]);
          }
        }
        else
        {
          const mfem::Element *el = new_mesh->GetElement(e);
          for (int j = 0; j < el->GetNFaceVertices(i); j++)
          {
            NodeUpdate(el->GetVertices()[(orig_mesh->Dimension() == 2
                                              ? el->GetEdgeVertices(i)
                                              : el->GetFaceVertices(i))[j]]);
          }
        }
      }
    }
    for (int v = 0; v < nv; v++)
    {
      double s = 0.0;
      for (int d = 0; d < sdim; d++)
      {
        const int idx = Index(v, d);
        s += displacements(idx) * displacements(idx);
      }
      if (s > 0.0)
      {
        s = std::sqrt(s);
        for (int d = 0; d < sdim; d++)
        {
          const int idx = Index(v, d);
          displacements(idx) /= s;
        }
      }
    }

    // Scale and apply the displacements. We don't need to do anything special to constrain
    // the displacements at seam vertices (and associated high-order nodes on seam edges) to
    // to zero, because the normals from both sides will average out to zero.
    iodata.crack_displacement = iodata.model.crack_displ_factor * h_min /
                                (nodes ? nodes->FESpace()->GetMaxElementOrder() : 1);
    displacements *= iodata.crack_displacement;
    new_mesh->MoveNodes(displacements);
  }

  orig_mesh = std::move(new_mesh);
  return 1;  // Success
}

mfem::Array<int> ReadMeshPartitioning(const mfem::Mesh &mesh, int size,
                                      const std::string &part_file, std::string &error)
{
  // User can optionally specify a mesh partitioning file as generated from the MFEM
  // mesh-explorer miniapp, for example. It has the format:
  //
  //   number_of_elements <NE>
  //   number_of_processors <NPART>
  //   <part[0]>
  //     ...
  //   <part[NE-1]>
  //
  auto Invalid = [&](const std::string &why)
  {
    error = why;
    return mfem::Array<int>();
  };
  std::ifstream part_ifs(part_file);
  if (!part_ifs.is_open())
  {
    return Invalid("cannot be opened");
  }
  int ne = -1, np = -1;
  part_ifs.ignore(std::numeric_limits<std::streamsize>::max(), ' ');
  part_ifs >> ne;
  if (ne != mesh.GetNE())
  {
    return Invalid(fmt::format("{:d} elements, not {:d}", ne, mesh.GetNE()));
  }
  part_ifs.ignore(std::numeric_limits<std::streamsize>::max(), ' ');
  part_ifs >> np;
  if (np != size)
  {
    return Invalid(fmt::format("{:d} processors, not {:d}", np, size));
  }
  mfem::Array<int> partitioning(mesh.GetNE());
  for (int i = 0; i < mesh.GetNE(); i++)
  {
    if (!(part_ifs >> partitioning[i]) || partitioning[i] < 0 || partitioning[i] >= size)
    {
      return Invalid(fmt::format("element {:d} has no part in [0, {:d})", i, size));
    }
  }
  Mpi::Print("Read mesh partitioning into {:d} subdomain{} from disk\n", size,
             (size > 1) ? "s" : "");
  return partitioning;
}

std::unique_ptr<mfem::ParMesh>
DistributeMesh(MPI_Comm comm, std::unique_ptr<mfem::Mesh> &smesh, const int *partitioning,
               const std::string &output_dir, mesh::NodalFields *fields)
{
  // Take a serial mesh and partitioning on the root process and construct the global
  // parallel mesh. For now, prefer the MPI-based version to the file IO one. When
  // constructing the ParMesh, we mark for refinement since refinement flags are not copied
  // from the serial mesh. Beware that mfem::ParMesh constructor argument order is not the
  // same as mfem::Mesh! Each processor's component gets sent as a byte string.
  constexpr bool generate_edges = false, refine = true, fix_orientation = false;
  std::unique_ptr<mfem::ParMesh> pmesh;
  if (Mpi::Root(comm))
  {
    mfem::MeshPartitioner partitioner(*smesh, Mpi::Size(comm),
                                      const_cast<int *>(partitioning));
    // The design velocities of each part follow its mesh, with the same tag. Each process
    // receives them before it builds its mesh, so that they are sent one part at a time.
    std::vector<MPI_Request> send_requests(Mpi::Size(comm) - 1, MPI_REQUEST_NULL);
    std::vector<std::string> so;
    std::vector<double> root_fields;
    std::vector<std::vector<int>> part_elements(fields ? Mpi::Size(comm) : 0);
    if (fields)
    {
      for (int e = 0; e < smesh->GetNE(); e++)
      {
        part_elements[partitioning ? partitioning[e] : 0].push_back(e);
      }
    }
    so.reserve(Mpi::Size(comm));
    for (int i = 0; i < Mpi::Size(comm); i++)
    {
      mfem::MeshPart part;
      partitioner.ExtractPart(i, part);
      std::ostringstream fo(std::stringstream::out);
      // fo << std::fixed;
      fo << std::scientific;
      fo.precision(MSH_FLT_PRECISION);
      part.Print(fo);
      so.push_back(fo.str());
      if (i > 0)
      {
        int slen = static_cast<int>(so[i].length());
        MFEM_VERIFY(so[i].length() == static_cast<std::size_t>(slen),
                    "Overflow error distributing parallel mesh!");
        MPI_Isend(so[i].data(), slen, MPI_CHAR, i, i, comm, &send_requests[i - 1]);
      }
      if (fields)
      {
        auto part_fields = fields->ExtractPart(part_elements[i]);
        std::vector<int>().swap(part_elements[i]);
        if (i == 0)
        {
          root_fields = std::move(part_fields);
        }
        else
        {
          int flen = static_cast<int>(part_fields.size());
          MFEM_VERIFY(part_fields.size() == static_cast<std::size_t>(flen),
                      "Overflow error distributing the design velocities!");
          MPI_Send(part_fields.data(), flen, MPI_DOUBLE, i, i, comm);
        }
      }
    }
    if (fields)
    {
      fields->Release();
    }
    smesh.reset();
    std::istringstream fi(so[0]);
    pmesh =
        std::make_unique<mfem::ParMesh>(comm, fi, refine, generate_edges, fix_orientation);
    if (fields)
    {
      fields->SetPart(*pmesh, root_fields);
    }
    MPI_Waitall(static_cast<int>(send_requests.size()), send_requests.data(),
                MPI_STATUSES_IGNORE);
  }
  else
  {
    MPI_Status status;
    int rlen;
    std::string si;
    MPI_Probe(0, Mpi::Rank(comm), comm, &status);
    MPI_Get_count(&status, MPI_CHAR, &rlen);
    si.resize(rlen);
    MPI_Recv(si.data(), rlen, MPI_CHAR, 0, Mpi::Rank(comm), comm, MPI_STATUS_IGNORE);
    std::vector<double> part_fields;
    if (fields)
    {
      MPI_Probe(0, Mpi::Rank(comm), comm, &status);
      MPI_Get_count(&status, MPI_DOUBLE, &rlen);
      part_fields.resize(rlen);
      MPI_Recv(part_fields.data(), rlen, MPI_DOUBLE, 0, Mpi::Rank(comm), comm,
               MPI_STATUS_IGNORE);
    }
    std::istringstream fi(si);
    pmesh =
        std::make_unique<mfem::ParMesh>(comm, fi, refine, generate_edges, fix_orientation);
    if (fields)
    {
      fields->SetPart(*pmesh, part_fields);
    }
  }
  return pmesh;
}

std::vector<double> ScatterNodeParts(MPI_Comm comm, MPI_Comm node_comm,
                                     const mfem::Mesh *smesh, const int *partitioning,
                                     mesh::NodalFields &fields)
{
  const int rank = Mpi::Rank(comm), node_rank = Mpi::Rank(node_comm);
  std::vector<int> ranks(Mpi::Root(node_comm) ? Mpi::Size(node_comm) : 0);
  MPI_Gather(&rank, 1, MPI_INT, ranks.data(), 1, MPI_INT, 0, node_comm);
  std::vector<double> part;
  if (Mpi::Root(node_comm))
  {
    // The elements of the part of each process of the node, sent one part at a time.
    std::vector<int> node_ranks(Mpi::Size(comm), -1);
    for (int r = 0; r < Mpi::Size(node_comm); r++)
    {
      node_ranks[ranks[r]] = r;
    }
    std::vector<std::vector<int>> elements(Mpi::Size(node_comm));
    for (int e = 0; e < smesh->GetNE(); e++)
    {
      if (const int r = node_ranks[partitioning ? partitioning[e] : 0]; r >= 0)
      {
        elements[r].push_back(e);
      }
    }
    for (int r = 0; r < Mpi::Size(node_comm); r++)
    {
      auto data = fields.ExtractPart(elements[r]);
      std::vector<int>().swap(elements[r]);
      if (r == 0)
      {
        part = std::move(data);
        continue;
      }
      const int len = static_cast<int>(data.size());
      MFEM_VERIFY(data.size() == static_cast<std::size_t>(len),
                  "Overflow error distributing the design velocities!");
      MPI_Send(data.data(), len, MPI_DOUBLE, r, r, node_comm);
    }
    fields.Release();
  }
  else
  {
    MPI_Status status;
    int len;
    MPI_Probe(0, node_rank, node_comm, &status);
    MPI_Get_count(&status, MPI_DOUBLE, &len);
    part.resize(len);
    MPI_Recv(part.data(), len, MPI_DOUBLE, 0, node_rank, node_comm, MPI_STATUS_IGNORE);
  }
  return part;
}

void RebalanceConformalMesh(std::unique_ptr<mfem::ParMesh> &pmesh,
                            mesh::NodalFields *fields)
{
  // Write the parallel mesh to a stream as a serial mesh, then read back in and partition.
  MPI_Comm comm = pmesh->GetComm();
  constexpr bool generate_edges = false, generate_bdr = false, refine = true,
                 fix_orientation = false;
  std::unique_ptr<mfem::Mesh> smesh;
  if constexpr (false)
  {
    // Write the serial mesh to a stream and read that through the Mesh constructor.
    std::ostringstream fo(std::stringstream::out);
    // fo << std::fixed;
    fo << std::scientific;
    fo.precision(MSH_FLT_PRECISION);
    pmesh->PrintAsSerial(fo);
    if (Mpi::Root(comm))
    {
      smesh = std::make_unique<mfem::Mesh>(fo, generate_edges, refine, fix_orientation);
    }
  }
  else
  {
    // Directly ingest the generated Mesh and release the no longer needed memory. The
    // design velocities are gathered at their positions, to be reassigned once the serial
    // mesh is finalized.
    const auto record = fields ? fields->GatherRecord() : mesh::NodalFields::Record{};
    smesh = std::make_unique<mfem::Mesh>(pmesh->GetSerialMesh(0));
    if (Mpi::Root(comm))
    {
      smesh->FinalizeTopology(generate_bdr);
      smesh->Finalize(refine, fix_orientation);
      if (fields)
      {
        fields->Reassign(*smesh, record);
      }
    }
    else
    {
      smesh.reset();
    }
  }

  // (Re)-construct the parallel mesh.
  const auto partitioning = mesh::GetMeshPartitioning(comm, smesh.get());
  pmesh = DistributeMesh(comm, smesh, partitioning.GetData(), "", fields);
}

void RegionRefine(const config::RefinementData &refinement, mfem::Mesh &mesh,
                  mesh::NodalFields *fields)
{
  int max_region_ref_levels = 0;
  for (const auto &box : refinement.GetBoxes())
  {
    max_region_ref_levels = std::max(max_region_ref_levels, box.ref_levels);
  }
  for (const auto &sphere : refinement.GetSpheres())
  {
    max_region_ref_levels = std::max(max_region_ref_levels, sphere.ref_levels);
  }
  if (max_region_ref_levels == 0)
  {
    return;
  }

  const auto element_types = mesh::CheckElements(mesh);
  if ((element_types.has_hexahedra || element_types.has_prisms ||
       element_types.has_pyramids) &&
      !mesh.Nonconforming())
  {
    // Region refinement of tensor meshes hangs hanging nodes; convert to NC. Simplex
    // meshes don't need NC for GeneralRefinement and stay conforming.
    mesh.EnsureNCMesh(true);
  }

  const bool use_nodes = (mesh.GetNodes() != nullptr);
  const int ref = use_nodes ? mesh.GetNodes()->FESpace()->GetMaxElementOrder() : 1;
  const int dim = mesh.SpaceDimension();
  for (int region_ref_level = 0; region_ref_level < max_region_ref_levels;
       region_ref_level++)
  {
    // Mark elements for refinement: any vertex inside any active refinement region.
    mfem::Array<mfem::Refinement> refinements;
    for (int i = 0; i < mesh.GetNE(); i++)
    {
      bool refine_elem = false;
      mfem::DenseMatrix pointmat;
      if (use_nodes)
      {
        mfem::ElementTransformation &T = *mesh.GetElementTransformation(i);
        mfem::RefinedGeometry *RefG =
            mfem::GlobGeometryRefiner.Refine(T.GetGeometryType(), ref);
        T.Transform(RefG->RefPts, pointmat);
      }
      else
      {
        const int *verts = mesh.GetElement(i)->GetVertices();
        const int nv = mesh.GetElement(i)->GetNVertices();
        pointmat.SetSize(dim, nv);
        for (int j = 0; j < nv; j++)
        {
          const double *coord = mesh.GetVertex(verts[j]);
          for (int d = 0; d < dim; d++)
          {
            pointmat(d, j) = coord[d];
          }
        }
      }
      for (const auto &box : refinement.GetBoxes())
      {
        if (region_ref_level >= box.ref_levels)
        {
          continue;
        }
        for (int j = 0; j < pointmat.Width(); j++)
        {
          int d = 0;
          for (; d < pointmat.Height(); d++)
          {
            if (pointmat(d, j) < box.bbmin[d] || pointmat(d, j) > box.bbmax[d])
            {
              break;
            }
          }
          if (d == dim)
          {
            refine_elem = true;
            break;
          }
        }
        if (refine_elem)
        {
          break;
        }
      }
      if (!refine_elem)
      {
        for (const auto &sphere : refinement.GetSpheres())
        {
          if (region_ref_level >= sphere.ref_levels)
          {
            continue;
          }
          for (int j = 0; j < pointmat.Width(); j++)
          {
            double dist = 0.0;
            for (int d = 0; d < pointmat.Height(); d++)
            {
              double s = pointmat(d, j) - sphere.center[d];
              dist += s * s;
            }
            if (dist <= sphere.r * sphere.r)
            {
              refine_elem = true;
              break;
            }
          }
          if (refine_elem)
          {
            break;
          }
        }
      }
      if (refine_elem)
      {
        refinements.Append(mfem::Refinement(i));
      }
    }
    // For tensor element meshes the refinement may make the mesh nonconforming (adds
    // hanging nodes).
    mesh.GeneralRefinement(refinements, -1);
    if (fields)
    {
      fields->Update();
    }
  }
}

}  // namespace

}  // namespace palace
