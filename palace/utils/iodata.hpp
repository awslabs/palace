// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_IODATA_HPP
#define PALACE_UTILS_IODATA_HPP

#include <array>
#include <memory>
#include <sstream>
#include <vector>
#include <nlohmann/json_fwd.hpp>
#include "utils/configfile.hpp"
#include "utils/units.hpp"

namespace mfem
{

class ParMesh;

}  // namespace mfem

namespace palace
{

namespace mesh
{

struct NCMeshFile;

}  // namespace mesh

std::stringstream PreprocessFile(const char *filename);

//
// A parser class for processing the configuration file which controls runtime options.
//
class IoData
{
public:
  // Configuration file objects.
  config::ProblemData problem;
  config::ModelData model;
  config::DomainData domains;
  config::BoundaryData boundaries;
  config::SolverData solver;

  // Class that holds mesh scale and converts between SI quantities and normalized values.
  Units units;

  // What mesh::Load keeps of a mesh file read in parallel, for mesh::Partition.
  std::shared_ptr<mesh::NCMeshFile> nc_mesh_file;

  // Boundary-mode permittivity and permeability in serial vertex order before
  // partitioning, then in rank-local vertex order for the solve.
  // Entries 2*i and 2*i+1 hold the two properties of material i.
  std::vector<std::vector<double>> material_field_vertices;

private:
  bool init;

public:
  // Check configuration file options and compatibility with requested problem type.
  // Exposed for testing; not intended for general use.
  void CheckConfiguration();

  // Warn about frequencies where a material with PoleResidue permittivity terms has gain,
  // and that PoleResidue terms specify no stored energy.
  void WarnPermittivityModelDefects() const;

  explicit IoData(const Units &units);

  // Construct from a pre-parsed and validated JSON config object.
  IoData(const nlohmann::json &config, bool print);

  // Parse configuration file, validate, and construct IoData.
  IoData(const char *filename, bool print);

  // Parse a configuration file, returning the JSON object. Does not use MPI.
  static nlohmann::json Parse(const char *filename);

  // Validate a parsed configuration file against the JSON schema, aborting on errors.
  // Collective on the world communicator.
  static void Validate(const nlohmann::json &config);

  // Parse and validate a configuration file, returning the JSON object.
  static nlohmann::json ParseAndValidate(const char *filename);

  // Return the user's config with any entries that were absent filled in from the
  // resolved IoData. User-provided values pass through untouched; only missing keys
  // are added. Call after CheckConfiguration() so the filled values are concrete.
  static nlohmann::json ConcretizeDefaults(const IoData &iodata, nlohmann::json config);

  // Concretize defaults from `raw_config` and write the result to
  // `<problem.output>/<input_stem>_resolved.json` so users have a self-contained record
  // of every Palace decision. The `_resolved` suffix (derived from `input_config_path`)
  // ensures the sidecar never overwrites the user's input config, even when `"Output"`
  // resolves to the input's own directory. The caller is responsible for ensuring this is
  // invoked on a single process (e.g. MPI rank 0). Aborts on filesystem failure.
  void WriteResolvedConfig(const nlohmann::json &raw_config,
                           const std::string &input_config_path) const;

  // Nondimensionalize input values and mesh coordinates. Requires model.Lc > 0 (caller
  // populates it from the config or via mesh::ComputeReferenceLength). `mesh` may be
  // null on ranks that don't hold the serial mesh; iodata is scaled on every rank. No
  // MPI.
  void NondimensionalizeInputs(std::unique_ptr<mfem::Mesh> &mesh);
};

}  // namespace palace

#endif  // PALACE_UTILS_IODATA_HPP
