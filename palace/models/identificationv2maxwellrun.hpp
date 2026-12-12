// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_HPP

#include <array>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <string>
#include <vector>
#include "linalg/vector.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2maxwellfeet.hpp"
#include "models/identificationv2maxwellsolve.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/surfaceparticipationtable.hpp"

namespace mfem
{
class ParFiniteElementSpace;
class ParGridFunction;
class ParMesh;
}  // namespace mfem

namespace palace
{
class IoData;
class MaterialOperator;
class SurfacePostOperator;
namespace config
{
struct BoundaryData;
}  // namespace config
}  // namespace palace

namespace palace::identv2
{

//
// THE INPUTS OF AN EIGENMODE OR DRIVEN RUN ON THE NEW ROUTE (lane idv2-wire-mx, commit
// MX5b; contract 1 M8-M11, 3.4; rulings WM-R2, WM-R5, WM-R7): the electrostatic run's
// inputs (ElectrostaticSolvedRun, W6b) in the form of a complex Maxwell field, and the
// feet of the run's walls. Not part of Palace's interface.
//

// THE MAXWELL RUN'S INPUTS (for ServeMaxwellSolvedRun of `fields`), the same on every
// rank, from ONE read of the Version-4 index (Version4Process):
// - run: ElectrostaticSolvedRun's settings (the target entries, P4's density degree, um and
//   nm of one Palace length unit, R by PassRadiusOf and from it t, tau, delta_out and the
//   cracked attributes, no mirror planes, Solver.Order, volt and joule, the request's
//   developer flag, the real part of the permittivity) with the run kind kMaxwell; THE
//   DENSITY at part f = 2 F + p (p = 0 the real part, 1 the imaginary): Palace's interface
//   coefficient of the entry (GetUnfilteredCoefficient, the TOTAL component; called, never
//   copied) at that part of field F read as a real field, at the sample mapped back into
//   its boundary element (InterfaceDensityAt), in the peak form and in Palace's units: the
//   fields are the caller's, in volts (MaxwellSolvedField), so the coefficient's value is
//   divided by volt^2. density_part(f), on every rank before part f's first density,
//   copies the part into a real field on its Nedelec space and exchanges its face
//   neighbours' values; both parts of one field are held at once (MaxwellFieldDensity
//   reads parts 2 F and 2 F + 1 at every sample). A target entry asking for flux recovery,
//   a sample that does not map into its boundary element, a part beyond the fields:
//   std::runtime_error; a density read before its part was formed: std::logic_error.
// - feet (WM-R5; contract 3.1): the boundary attributes whose class is METAL
//   (ReadBoundaryMaterials' kMaterialMetal, sorted), their faces (DeviceMetalFaces of
//   `mesh`: collective), the run's delta_out and length scale, and the index's
//   Fabrication.MetalThickness as read (um); a process without its profile:
//   std::runtime_error (the load reads a Version-4 index's Fabrication whole).
// `mat_op`, `surf` and the fields outlive every use of the density. Collective.
struct MaxwellRunInputs
{
  SolvedRun run;
  MaxwellFeet feet;
  std::vector<Point3> port_points;  // PortFacePointsOf(PortFaceAttributesOf)
  double refractive_max = 1.0;      // the materials' largest sqrt(eps_r mu_r) (kR's): over
                                    // each rank's own elements, one collective maximum
};
// THE MAXWELL ROUTE'S REFUSALS AT LOAD (M2 m6, m7; rulings WM-R58, WM-R60): "" unless
// an eigenmode or driven run holds the new route (`route_held`: the library check's own
// reading of the library's seam, a Version-4 library with the switch on); else the named
// refusal of the first that holds: the old route's keys given (by name), CorrectionMode
// "SelfConsistent" or "Both" or TranslationalDomainCorrection "FixedFlux" (parked),
// Model.Refinement.MaxIts above 0 (adaptive rounds not served), FluxRecovery on a target
// interface (the route's density reads E alone). The library check at load stops the run
// with it on every rank, before the mesh; the later stops stay as backstops.
std::string MaxwellRouteRefusalAtLoad(const IoData &iodata,
                                      const ResponseCorrection &request, bool route_held);

MaxwellRunInputs MaxwellRunInputsOf(const IoData &iodata, const ResponseCorrection &request,
                                    const MaterialOperator &mat_op,
                                    const SurfacePostOperator &surf, mfem::ParMesh &mesh,
                                    std::span<const MaxwellSolvedField> fields);

// THE FACES OF PORT-IN-CELL (QM9 (A); contract 5): the boundary attributes of the lumped
// ports (every element's), the wave ports, the Floquet ports, the absorbing (Farfield)
// faces and the impedance faces with Rs or Cs (an Ls-only sheet is metal), sorted, once.
std::vector<int> PortFaceAttributesOf(const config::BoundaryData &boundaries);

// Their points on this rank: per local boundary element of `mesh` with one of `attributes`
// (sorted), its vertices and its centroid (the vertices' mean), in mesh units.
std::vector<Point3> PortFacePointsOf(const mfem::ParMesh &mesh,
                                     std::span<const int> attributes);

// ONE FIELD'S RAW ENERGIES AS PALACE MEASURED THEM (Palace's units; after its
// MeasureAndPrintAll), kept for the serving after the field loop: `energies` in the
// electrostatic form (source: the table's point, a mode's index from 1 or a driven step's;
// domain: the field's ElectricEnergyNormalization, E_elec + E_cap, the participations'
// denominator; per postprocessing interface its energy and loss tangent), the field's
// frequency (Re f, GHz) and its excitation index (0 for a mode).
struct MaxwellFieldRaw
{
  SourceRawEnergies energies;
  double frequency = 0.0;
  int excitation = 0;
};

// THE MAXWELL RUN'S SERVING ON THE NEW ROUTE AFTER ITS FIELD LOOP (MX5b; contract 4, 5; the
// form of ServeElectrostaticRun, W6b): every field at once (an eigenmode run's converged
// modes; a driven run's solutions at its post-processed frequencies): the fields' raw
// energies from `raw` (raw_total its domain, raw_entry by the target entries:
// SolvedPartOf's rule; the caller's raw_total and raw_entry are not read), the inputs
// (MaxwellRunInputsOf), ServeMaxwellSolvedRun on a walk of `mesh`; on the root per field
// the lines (its totals and owners read DRIVE, its ledgers', its rows', per Type its
// coverage line, THE READING: the sections' A_max, the scale and its count (WM-R6), the 3D
// pass's A_max, PORT-IN-CELL (QM9; palace.json's PortInCell a field, PortFacePoints once)),
// once the feet that are no anchor and the words; the rows
// (V2ParticipationRows, each with the field's frequency and excitation) and palace.json's
// block. `raw`: one a field in `fields`' order (std::logic_error otherwise). Collective;
// the results on the root (empty elsewhere); a stop of the root's part is told on every
// rank (std::runtime_error, ruling WM-R66).
struct MaxwellServing
{
  MaxwellServedSolve solve;
  std::vector<SurfaceParticipationRow> rows;
  nlohmann::json metadata;
};
MaxwellServing ServeMaxwellRun(
    const IoData &iodata, const ResponseCorrection &request, const MaterialOperator &mat_op,
    const SurfacePostOperator &surf, mfem::ParMesh &mesh, const ServingRoute &route,
    std::span<const MaxwellSolvedField> fields, std::span<const MaxwellFieldRaw> raw,
    const std::map<int, std::string> &types, const std::set<int> &regions,
    const ServingPlan *kept_plan = nullptr);

// THE ROWS OF A BATCH (ruling WM-R58 m2): per whole field F in order
// V2ParticipationRows of raw[F]'s energies and parts[F], each row carrying field F's
// frequency (GHz) and excitation. std::logic_error where raw and parts differ in size.
std::vector<SurfaceParticipationRow> MaxwellBatchRows(
    std::span<const MaxwellFieldRaw> raw, std::span<const ServedPartResult> parts,
    const std::map<int, std::string> &types, const std::set<int> &regions,
    std::span<const owners::TargetEntry> entries, const CoverageThresholds &bars);

// A FIELD'S PARTS IN VOLTS (MaxwellSolvedField's form; the walls' potentials then in
// volts): the real and imaginary parts of the true-dof field E (Palace's units) on `nd`,
// times volt.
std::array<std::unique_ptr<mfem::ParGridFunction>, 2>
MaxwellPartsInVolts(const ComplexVector &E, mfem::ParFiniteElementSpace &nd, double volt);

// THE RUN'S SERVED RESULT OVER ITS BATCHES (QM5 (A): an eigenmode run's modes one batch, a
// driven run's fields one batch each), kept on the root for the run's end: palace.json's
// block (every batch's Fields in the run's order; the words, the bar, the feet's counts and
// the port-face points (the walls' and faces': every batch's) once; the records summed) and
// the per-owner file's records
// (each batch's whole fields numbered on in the run's order) and sources
// (WriteServedOwnersTable's). AddMaxwellBatch, on the root only: `raw` the batch's, one a
// whole field of `served` (std::logic_error otherwise).
struct MaxwellRunRecord
{
  nlohmann::json metadata;
  ServedSolve owners;
  std::vector<SourceRawEnergies> sources;
  std::vector<std::array<double, 2>> source_points;  // per source: f (GHz), excitation
  std::vector<MaxwellRunCheck> run_checks;  // every batch's, its fields numbered on
};
void AddMaxwellBatch(MaxwellRunRecord &record, const MaxwellServing &served,
                     std::span<const MaxwellFieldRaw> raw);

// ONE FIELD'S RAW ENERGIES FROM POSTOPERATOR'S CACHED RECORD (GetCachedMaxwellEnergies:
// its domain, the interfaces' energies and loss tangents) at the table's point, the
// field's frequency (Re f, GHz) and its excitation.
template <typename CachedEnergies>
MaxwellFieldRaw MaxwellFieldRawOf(const CachedEnergies &cached, int point, double frequency,
                                  int excitation)
{
  MaxwellFieldRaw raw;
  raw.energies.source = point;
  raw.energies.domain = cached.domain;
  for (const auto &[interface, energy] : cached.interfaces)
  {
    raw.energies.interfaces[interface] = {energy.energy, energy.loss_tangent};
  }
  raw.frequency = frequency;
  raw.excitation = excitation;
  return raw;
}

// ONE BATCH OF A MAXWELL RUN ON THE NEW ROUTE (MX5b; QM5 (A)): ServeMaxwellRun over
// `fields` with `raw` (the types of `surf`'s interfaces and the regions among those `raw`
// measured: PostOperator::GetInterfaceTypes' and GetRegionInterfaces' rules), its rows into
// `table` (the root's) and, on the root, the batch into `record` (AddMaxwellBatch).
// Collective.
void ServeMaxwellBatch(const IoData &iodata, const ResponseCorrection &request,
                       const MaterialOperator &mat_op, const SurfacePostOperator &surf,
                       mfem::ParMesh &mesh, const ServingRoute &route,
                       std::span<const MaxwellSolvedField> fields,
                       std::span<const MaxwellFieldRaw> raw,
                       SurfaceParticipationTable &table, MaxwellRunRecord &record,
                       const ServingPlan *kept_plan = nullptr);

// THE HELD FIELDS OF A MAXWELL RUN (M2 MAJOR-2, m3; rulings WM-R58, WM-R60): an eigenmode
// run's converged modes and a driven run's post-processed fields (a uniform sweep's solved
// field a step; an adaptive sweep's field expanded at an output frequency, a copy) are held
// in volts and served as one batch (ServeMaxwellBatch) when the batch is full and at
// Finish: K fields cost ceil(K / the batch's size) batches. THE BATCH'S SIZE IS A BYTE LAW
// (a memory cap, not physics; no value depends on it), decided once, when the run's first
// field is added (MaxwellBatchFields): the held fields AND ONE CHUNK OF THE STORED MODELS
// IN FLIGHT may take kHeadroomShare of THE HEADROOM at that moment (GetNodeHeadroom: the
// node with the least of it: its total memory less its ranks' resident memory, the
// solver's and the route's objects then alive; a run that holds less may hold more
// fields):
// - once a batch: a round's stored triangles on a node (the mean placement's, read once
//   over the ranks under its own stage line: MeanPlacementTriangles of the kept plan, on
//   each rank of the node with the most ranks) at the chunk's bytes a triangle
//   (kChunkBytesLines.once);
// - a field: its two vectors on the node with the most (8 B a local dof a vector) and
//   its two parts' values of that round's line pieces (kChunkBytesLines.a_part a stored
//   triangle and part: a value once on its cell's rank and once on its owner);
// at least one field, at most kMaxwellFieldsPerBatchMost; printed once with its numbers.
// The section pass's values travel in rounds under the chunk's law (StationWalkSettings::
// round_bytes) and the cells' stages take a field at a time: neither grows with the batch.
// What belongs to the mesh (the walk, the plan, the stored models' read, the section pass,
// P4's cut, the class table's geometry, the device pieces) is formed once a batch: a
// larger batch shares it among more fields. Finish with no field ever added: the word 'no
// field to serve' (no converged mode), no serving. Collective: every rank adds the same
// fields in the same order.
inline constexpr std::size_t kMaxwellFieldsPerBatchMost = 16;
// The law's number: floor((share x headroom_bytes - once_bytes) / field_bytes) within [1,
// kMaxwellFieldsPerBatchMost]; 1 when headroom_bytes or field_bytes is not a positive
// number (nothing read, or nothing left) or when once_bytes alone is beyond the share.
std::size_t MaxwellBatchFields(double headroom_bytes, double field_bytes,
                               double once_bytes = 0.0, double share = kHeadroomShare);
class MaxwellFieldBatch
{
public:
  MaxwellFieldBatch(const IoData &iodata, const ResponseCorrection &request,
                    const MaterialOperator &mat_op, const SurfacePostOperator &surf,
                    mfem::ParMesh &mesh, const ServingRoute &route,
                    SurfaceParticipationTable &table, MaxwellRunRecord &record);
  void Add(std::array<std::unique_ptr<mfem::ParGridFunction>, 2> parts,
           const MaxwellFieldRaw &raw);
  void Finish();
  std::size_t Served() const { return served; }

private:
  const IoData &iodata;
  const ResponseCorrection &request;
  const MaterialOperator &mat_op;
  const SurfacePostOperator &surf;
  mfem::ParMesh &mesh;
  const ServingRoute &route;
  SurfaceParticipationTable &table;
  MaxwellRunRecord &record;
  std::vector<std::array<std::unique_ptr<mfem::ParGridFunction>, 2>> held;
  std::vector<MaxwellFieldRaw> raw_held;
  std::size_t served = 0;
  std::size_t cap = 0;  // the law's fields a batch; 0 until the run's first field
  // The run's serving plan, formed ONCE on the root at the first field and kept for every
  // batch (PlanServing reads the held route alone); none on the other ranks, or where it
  // could not be formed (a batch then forms it and tells its stop).
  std::unique_ptr<ServingPlan> plan;
  void Serve();
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_HPP
