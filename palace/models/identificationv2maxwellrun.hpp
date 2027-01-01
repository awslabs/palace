// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_HPP

#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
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
#include "models/identificationv2servingsolve.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "utils/units.hpp"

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
// rank, from the process the load read (Version4Process: the root's one read, broadcast):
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
  // L5's term count (MINOR-9): the boundary elements of the unboxed target entries over
  // the ranks, in double; the bar's basis 2 n 2^-53 is printed with it.
  double l5_terms = 0.0;
};
// THE MAXWELL ROUTE'S REFUSALS AT LOAD: first, a request with "CorrectedFrequencies"
// where the run holds no new route (`route_held` false: the switch off, or a library that
// is not Version-4): refused by name; else "" unless
// an eigenmode or driven run holds the new route (`route_held`: the library check's own
// reading of the library's seam, a Version-4 library with the switch on); else the named
// refusal of the first that holds: the old route's keys given (by name), CorrectionMode
// "SelfConsistent" or "Both" or TranslationalDomainCorrection "FixedFlux" (parked),
// FluxRecovery on a target interface (the route's density reads E alone); adaptive rounds
// go on (each level makes its route again). The library check at load stops the run
// with it on every rank, before the mesh; the later stops stay as backstops.
std::string MaxwellRouteRefusalAtLoad(const IoData &iodata,
                                      const ResponseCorrection &request, bool route_held);

MaxwellRunInputs MaxwellRunInputsOf(const IoData &iodata, const ResponseCorrection &request,
                                    const MaterialOperator &mat_op,
                                    const SurfacePostOperator &surf, mfem::ParMesh &mesh,
                                    std::span<const MaxwellSolvedField> fields,
                                    const LibraryProcess &process);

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
  std::map<int, double> ports;  // an eigenmode's lumped ports' |EPR| (E-14)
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
    ServedBuildRecords *held = nullptr,
    double kept_terms_bytes = std::numeric_limits<double>::infinity());

// THE ROWS OF A BATCH (ruling WM-R58 m2): per whole field F in order
// V2ParticipationRows of raw[F]'s energies and parts[F], each row carrying field F's
// frequency (GHz) and excitation. std::logic_error where raw and parts differ in size.
std::vector<SurfaceParticipationRow> MaxwellBatchRows(
    std::span<const MaxwellFieldRaw> raw, std::span<const ServedPartResult> parts,
    const std::map<int, std::string> &types, const std::set<int> &regions,
    std::span<const owners::TargetEntry> entries, const CoverageThresholds &bars);

// THE ROWS OF A DRIVEN POINT NOT CORRECTED ("CorrectedFrequencies" does not name it): one
// per interface Palace measured, in its order, p raw and q raw as the served rows'; an
// interface outside the target entries NOT-TARGET; a target entry on the route with the
// reason kFrequencyNotCorrected (its resolution is not read: the summary reads DO-NOT-USE
// by the table's rule) and its corrected cells in kNotCorrectedCells' form: RAW, the raw
// values; NOT_A_NUMBER, NaN (the louder form: no sum over the points mixes the two). The
// texts that state the form follow it by hand: docs/src/reference.md (THE DRIVEN POINTS
// CORRECTED) and the CHANGELOG's entry; the unit case THE POINTS NOT CORRECTED reads it.
enum class NotCorrectedCells : char
{
  RAW,
  NOT_A_NUMBER
};
inline constexpr NotCorrectedCells kNotCorrectedCells = NotCorrectedCells::NOT_A_NUMBER;
inline constexpr const char *kFrequencyNotCorrected = kParticipationFrequencyNotCorrected;
std::vector<SurfaceParticipationRow>
NotCorrectedRows(const MaxwellFieldRaw &raw, const std::map<int, std::string> &types,
                 const std::set<int> &regions, std::span<const owners::TargetEntry> entries,
                 NotCorrectedCells cells = kNotCorrectedCells);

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
// (each batch's whole fields numbered on in the run's order; a batch's records stable by
// field, the gather's order within one: no row depends on its batch-mates) and sources
// (WriteServedOwnersTable's). AddMaxwellBatch, on the root only: `raw` the batch's, one a
// whole field of `served` (std::logic_error otherwise); with `corrected` (one flag a field
// of `raw`; empty: every one), a field flagged 0 is a point not corrected: its Fields
// entry (Source, Frequency, Excitation, RawTotal in J by `joule`, Palace's energy unit,
// which such a batch must give: std::logic_error otherwise; Corrected false) in its place,
// counted in NotCorrected, and neither a source nor a record; the others are `served`'s.
struct MaxwellRunRecord
{
  nlohmann::json metadata;
  ServedSolve owners;
  std::vector<SourceRawEnergies> sources;
  std::vector<std::array<double, 2>> source_points;  // per source: f (GHz), excitation
  std::vector<MaxwellRunCheck> run_checks;  // every batch's, its fields numbered on
};
void AddMaxwellBatch(MaxwellRunRecord &record, const MaxwellServing &served,
                     std::span<const MaxwellFieldRaw> raw,
                     std::span<const char> corrected = {}, double joule = 0.0);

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

// THE DRIVEN SWEEPS' CHOICE (the uniform and the adaptive sweep both call it): the point
// post-processed at the sweep's sample `sample` (an index into Driven "Samples"' angular
// frequencies `samples`, nondimensional in `units`; the point and source sample + 1) into
// `batch`: its raw energies of `cached` alone (AddNotCorrected) when `request`'s
// "CorrectedFrequencies" does not name that sample, else with its parts (`parts()`, made
// then only). True when the point is corrected. Stops by name (on every rank: each calls
// it alike) when the point's `frequency` (GHz) is not the sample of its index in GHz,
// compared as the names are matched: the choice reads the index alone. `last_field`: the
// run's last field (MaxwellFieldBatch::Add; the adaptive sweep's default: false).
template <typename Batch, typename CachedEnergies, typename MakeParts>
bool AddDrivenSweepPoint(Batch &batch, const ResponseCorrection &request,
                         const std::vector<double> &samples, const Units &units,
                         std::size_t sample, const CachedEnergies &cached, double frequency,
                         int excitation, MakeParts &&parts, bool last_field = false)
{
  MFEM_VERIFY(
      sample < samples.size() &&
          std::abs(units.Dimensionalize<Units::ValueType::FREQUENCY>(samples[sample]) /
                       (2 * M_PI) -
                   frequency) <= ResponseCorrection::kCorrectedFrequencyTolerance,
      "identification v2: the driven point at "
          << std::setprecision(12) << frequency
          << " GHz is not the sweep's sample of the index it was handed (" << sample
          << " of " << samples.size()
          << "): \"CorrectedFrequencies\" would choose by another point");
  const auto raw =
      MaxwellFieldRawOf(cached, static_cast<int>(sample) + 1, frequency, excitation);
  if (!request.CorrectsSample(sample))
  {
    batch.AddNotCorrected(raw);
    return false;
  }
  batch.Add(parts(), raw, last_field);
  return true;
}

// ONE BATCH OF A MAXWELL RUN ON THE NEW ROUTE (MX5b; QM5 (A)): ServeMaxwellRun over
// `fields` with `raw` (the types of `surf`'s interfaces and the regions among those `raw`
// measured: PostOperator::GetInterfaceTypes' and GetRegionInterfaces' rules), its rows into
// `table` (the root's) and, on the root, the batch into `record` (AddMaxwellBatch); `held`
// (null: the batch's own) the run's served builds' records (ServeMaxwellSolvedRun's);
// `kept_terms_bytes` the batch law's slack for its key's pass's terms (SolvedRun's; the law
// counts corrected fields only). `corrected` (one flag a field of `raw`; empty: every one):
// `fields` are the flagged ones in order, the others points not corrected (their rows
// NotCorrectedRows', in their place; no key's pass, no kept terms and no serving for them:
// none runs for a batch of those alone). Collective.
void ServeMaxwellBatch(const IoData &iodata, const ResponseCorrection &request,
                       const MaterialOperator &mat_op, const SurfacePostOperator &surf,
                       mfem::ParMesh &mesh, const ServingRoute &route,
                       std::span<const MaxwellSolvedField> fields,
                       std::span<const MaxwellFieldRaw> raw,
                       SurfaceParticipationTable &table, MaxwellRunRecord &record,
                       ServedBuildRecords *held = nullptr,
                       double kept_terms_bytes = std::numeric_limits<double>::infinity(),
                       std::span<const char> corrected = {});

// THE HELD FIELDS OF A MAXWELL RUN (M2 MAJOR-2, m3; rulings WM-R58, WM-R60): an eigenmode
// run's converged modes and a driven run's post-processed fields (a uniform sweep's solved
// field a step; an adaptive sweep's field expanded at an output frequency, a copy) are held
// in volts and served as one batch (ServeMaxwellBatch) when the batch is full and at
// Finish. THE BATCH'S SIZE IS A BYTE LAW (a memory cap, not physics), decided once at the
// run's first field (MaxwellBatchFields): the held fields' two vectors (8 B a local dof,
// the node with the most) and one round of the stored models in flight may take
// kHeadroomShare of the node's headroom then (GetNodeHeadroom). What belongs to the mesh
// (the walk, the plan, the stored models' read, the section pass, P4's cut, the class
// table's geometry, the device pieces) is formed once a batch; the served builds' records
// (MA's and the stored entries') once for the run's batches. Finish with no field ever
// added: the word 'no field to serve' (no converged mode), no serving. Collective: every
// rank adds the same fields in the same order. `cap` (kMaxwellFieldsByLaw: the law's; a
// test's entry point, MAJOR-2 of the re-check: 1 serves each field alone): every output of
// a run is the same at any cap.
inline constexpr std::size_t kMaxwellFieldsPerBatch = 16;  // the law's ceiling
inline constexpr std::size_t kMaxwellFieldsByLaw = 0;
// The law's number: the largest k in [1, kMaxwellFieldsPerBatch] with k x field_bytes +
// ranks x max(chunk_bytes, triangles x (once + 2 k x a_part)) <= share x headroom_bytes
// (a round on a node: each rank's chunk, or its mean placement at the batch's parts when
// that is larger: a placement is never cut); 1 when headroom_bytes is not a positive
// number (nothing read, or nothing left) or when no k fits.
std::size_t MaxwellBatchFields(double headroom_bytes, double field_bytes,
                               double chunk_bytes, double triangles, long ranks,
                               const ChunkBytes &bytes = kChunkBytesLines,
                               double share = kHeadroomShare);
// The law's slack at its k: share x headroom_bytes less k x field_bytes and the round at k
// (MaxwellBatchFields' sum; below 0 where no k fits); infinity where headroom_bytes is
// below 0 (not read). What the key's pass may keep of the batch's terms (KeptTermsFields).
double MaxwellBatchSlack(double headroom_bytes, double field_bytes, double chunk_bytes,
                         double triangles, long ranks, std::size_t k,
                         const ChunkBytes &bytes = kChunkBytesLines,
                         double share = kHeadroomShare);
class MaxwellFieldBatch
{
public:
  MaxwellFieldBatch(const IoData &iodata, const ResponseCorrection &request,
                    const MaterialOperator &mat_op, const SurfacePostOperator &surf,
                    mfem::ParMesh &mesh, const ServingRoute &route,
                    SurfaceParticipationTable &table, MaxwellRunRecord &record,
                    std::size_t cap = kMaxwellFieldsByLaw);
  // `last_field`: the run's last field (no solve follows): a batch it fills waits for
  // Finish, which the driver calls after it released what the solves left (the error
  // estimator); a batch that fills earlier is served at its field.
  void Add(std::array<std::unique_ptr<mfem::ParGridFunction>, 2> parts,
           const MaxwellFieldRaw &raw, bool last_field = false);
  // A driven point "CorrectedFrequencies" does not name: its raw energies alone, in its
  // place among the fields (no parts; the law and the cap count corrected fields only).
  void AddNotCorrected(const MaxwellFieldRaw &raw);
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
  std::vector<char> raw_corrected;    // one a held raw: 1 when its parts are held
  std::vector<double> not_corrected;  // the run's points not corrected (GHz), for its line
  // The served builds' records of the route's store, read once for every batch of the run.
  ServedBuildRecords records_held;
  std::size_t served = 0;
  std::size_t cap;
  double kept_terms_bytes = std::numeric_limits<double>::infinity();  // the law's slack
  void Serve();
  // The batch law at the run's first field (its two parts): its line, its number.
  std::size_t FieldsByLaw(const mfem::ParGridFunction &re, const mfem::ParGridFunction &im);
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_HPP
