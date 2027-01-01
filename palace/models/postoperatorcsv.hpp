// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_POST_OPERATOR_CSV_HPP
#define PALACE_MODELS_POST_OPERATOR_CSV_HPP

#include <chrono>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <string_view>
#include <tuple>
#include "fem/errorindicator.hpp"
#include "models/boundarymodeoperator.hpp"
#include "models/curlcurloperator.hpp"
#include "models/laplaceoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/configfile.hpp"
#include "utils/filesystem.hpp"
#include "utils/tablecsv.hpp"
#include "utils/units.hpp"

namespace palace
{
class IoData;
class DomainPostOperator;
class SurfacePostOperator;
class InterpolationOperator;
class SurfaceCurrentOperator;
class LumpedPortOperator;

namespace config
{

struct BoundaryData;
struct ProblemData;
struct SolverData;

}  // namespace config

// Precision of the index column of the CSV files (frequency, time, mode, ...).
int PrecIndexCol(const ProblemType solver_t);

// Advance declaration.
template <ProblemType solver_t>
class PostOperator;

// Statically map solver (ProblemType) to finite element operator.

template <ProblemType solver_t>
struct fem_op_map_type
{
  using type = SpaceOperator;
};
template <>
struct fem_op_map_type<ProblemType::ELECTROSTATIC>
{
  using type = LaplaceOperator;
};
template <>
struct fem_op_map_type<ProblemType::MAGNETOSTATIC>
{
  using type = CurlCurlOperator;
};
template <>
struct fem_op_map_type<ProblemType::BOUNDARYMODE>
{
  using type = BoundaryModeOperator;
};

template <ProblemType solver_t>
using fem_op_t = typename fem_op_map_type<solver_t>::type;

// Results of measurements on fields. Not all measurements are sensible to define for all
// solvers.
struct Measurement
{
  // Mini storage structs for data measurements.
  // An electric energy, and its participation ratio, is empty where the stored electric
  // energy is not available (DomainPostOperator::HasStoredDomainElectricFieldEnergy);
  // magnetic energies are always present.
  struct DomainData
  {
    int idx;
    std::optional<double> energy;
    std::optional<double> participation_ratio;
  };

  struct FluxData
  {
    int idx;                   // Surface index
    std::complex<double> Phi;  // Integrated flux
    SurfaceFlux type;
  };

  struct InterfaceData
  {
    int idx;                      // Interface index
    double energy;                // Surface Electric Field Energy
    double tandelta;              // Dissipation tangent tan(δ)
    double energy_participation;  // ratio of interface energy / total_energy
    double quality_factor;        // 1 / (energy_participation * tan δ)
  };

  struct InterfaceEdgeData
  {
    int idx;                       // Interface index
    double distance;               // Matching radius
    double energy_outside;         // Interface energy for d >= distance
    double participation_outside;  // energy_outside / total_energy
    double energy_annulus;         // Interface energy for distance <= d < 2 distance
    double participation_annulus;  // energy_annulus / total_energy
  };

  struct InterfaceLocalEdgeData
  {
    int idx;  // Interface index
    int edge;
    bool automatic;
    int component;
    int chain;
    std::array<int, 2> vertex_types;
    std::array<double, 3> process_normal;
    std::array<double, 3> p0;
    std::array<double, 3> p1;
    double length;
    double distance;
    double energy_total;
    double participation_total;
    std::array<double, 2> energy_total_polarized;
    std::array<double, 2> participation_total_polarized;
    double energy_inside;
    double participation_inside;
    std::array<double, 2> energy_inside_polarized;
    std::array<double, 2> participation_inside_polarized;
    double energy_annulus;
    double participation_annulus;
    std::array<double, 2> energy_annulus_polarized;
    std::array<double, 2> participation_annulus_polarized;
    double energy_vertex_inside;
    double participation_vertex_inside;
    double energy_volume_annulus;
    double participation_volume_annulus;
    double energy_volume_vertex_annulus;
    double participation_volume_vertex_annulus;
    std::array<double, 6> energy_volume_annulus_polarized;
    std::array<double, 6> participation_volume_annulus_polarized;
  };

  struct FarFieldData
  {
    // Theta: polar angle (0 to pi radians).
    // Phi: azimuthal angle (0 to 2pi radians).
    std::vector<std::pair<double, double>> thetaphis;

    // Components of the electric field.
    std::vector<std::array<std::complex<double>, 3>> E_field;

    // Amplitude of the incident plane wave of the excitation (0 if the excitation has no
    // plane wave), and far field in its backscattering direction, for the radar cross
    // section.
    double E0 = 0.0;
    std::pair<double, double> thetaphi_back = {0.0, 0.0};
    std::array<std::complex<double>, 3> E_back = {};
  };

  // Data for both lumped and wave port.
  struct PortPostData
  {
    std::complex<double> P = 0.0;
    std::complex<double> V = 0.0;
    std::complex<double> I = 0.0;
    // Separate R, L, and C branches for current via Z.
    std::array<std::complex<double>, 3> I_RLC = {0.0, 0.0, 0.0};

    // S-Parameter.
    std::complex<double> S = 0.0;

    // Wave port mode characteristic impedance Z_PV = |V_exc|² / (2 P_exc) computed from
    // the boundary-mode-solved E-field along the user-specified VoltagePath. Independent
    // of which port is excited (property of the mode, not the simulation result). Only
    // populated for wave ports with VoltagePath configured; left as 0 otherwise.
    std::complex<double> Z_PV = 0.0;

    // Stored energies (currently only for lumped port): time averages in the frequency
    // domain, E_ind = ∑_j 1/4 L_j |I_mj|² and E_cap = ∑_j 1/4 C_j |V_mj|², and
    // instantaneous in transient simulations, E_ind = ∑_j Φ_j² / (2 L_j) with the flux
    // linkage Φ_j = ∫ V_j dt and E_cap = ∑_j 1/2 C_j V_j².
    double inductor_energy = 0.0;
    double capacitor_energy = 0.0;

    // Resistive lumped port (only eigenmode), normalized by the total stored energy 2 U, so
    // empty without U (Measurement::ElectricEnergyNormalization).
    std::optional<double> mode_port_kappa;
    std::optional<double> quality_factor;

    // Inductive lumped port (only eigenmode), normalized by U, so empty without it.
    std::optional<double> inductive_energy_participation;
  };

  // Mode analysis impedance result for a single configuration entry.
  // Stored nondimensional; dimensionalized in Measurement::Dimensionalize.
  struct ModeImpedanceResult
  {
    // Nondimensional complex characteristic impedances: power-voltage Z_PV = |V|² / 2P*
    // and voltage-current Z_VI = V / I (oriented with the mode power).
    std::complex<double> Z0 = 0.0;
    std::complex<double> Z_VI = 0.0;
    bool has_impedance = false;
    bool has_vi_impedance = false;
  };

  // Mode analysis voltage result for a single configuration entry.
  struct ModeVoltageResult
  {
    std::complex<double> V = {0.0, 0.0};  // Nondimensional voltage
  };

  // Mode analysis data. Stored nondimensional; dimensionalized in
  // Measurement::Dimensionalize.
  struct ModeData
  {
    std::complex<double> kn = {0.0, 0.0};     // Nondimensional propagation constant
    std::complex<double> n_eff = {0.0, 0.0};  // Effective refractive index (dimensionless)
    std::map<int, ModeImpedanceResult> impedance = {};  // Keyed by config index
    std::map<int, ModeVoltageResult> voltage = {};      // Keyed by config index
  };

  ModeData mode_data;

  // "Pseudo-measurements": input required during measurement or data which is stored here
  // in order to pass it along to the printers.

  int ex_idx = 0;  // driven

  std::complex<double> freq = {0.0, 0.0};  // driven || eigenvalue.

  // Modulation factor for input excitation:
  // - I_inc(t) = J(t) I_in, for transient
  // - I_inc(omega) = I_in, for driven so that Jcoeff_excitation = 1.0
  double Jcoeff_excitation = 1.0;  // transient || driven

  // Eigenmode data including error from solver, and the fraction of the field energy in the
  // PML regions (see DomainPostOperator).
  double eigenmode_Q = 0.0;
  double error_bkwd = 0.0;
  double error_abs = 0.0;
  double pml_energy_fraction = 0.0;

  // "Actual measurements".

  // The stored electric field energy, empty without the stored electric energy of every
  // frequency-dependent material (DomainPostOperator::HasStoredElectricFieldEnergy).
  std::optional<double> domain_E_field_energy_all;
  double domain_H_field_energy_all = 0.0;
  // The electric field energy at the permittivity ε(ω) of frequency-dependent materials,
  // without their polarization energy, which equals the magnetic energy of a lossless mode.
  // Equal to domain_E_field_energy_all without such materials.
  double domain_E_field_energy_material = 0.0;

  // The time-averaged electric-side energy U a mode's participation ratios are normalized
  // by, and its coupling rates by the total stored energy 2 U, from electric-side
  // quantities only (they converge faster than the magnetic ones):
  // (E_elec + E_elec_material)/2 + E_cap, which is E_elec + E_cap for constant materials
  // and the mean of the electric and magnetic energies for a lossless mode in general.
  // Empty without the stored electric field energy.
  std::optional<double> ElectricEnergyNormalization() const
  {
    if (!domain_E_field_energy_all)
    {
      return std::nullopt;
    }
    return 0.5 * (*domain_E_field_energy_all + domain_E_field_energy_material) +
           lumped_port_capacitor_energy;
  }

  // The total field energy E_elec + E_mag which normalizes the error indicators, empty
  // without the stored electric field energy.
  std::optional<double> TotalFieldEnergy() const
  {
    if (!domain_E_field_energy_all)
    {
      return std::nullopt;
    }
    return *domain_E_field_energy_all + domain_H_field_energy_all;
  }

  std::vector<DomainData> domain_E_field_energy_i;
  std::vector<DomainData> domain_H_field_energy_i;

  double lumped_port_capacitor_energy = 0.0;
  double lumped_port_inductor_energy = 0.0;

  std::map<int, PortPostData> lumped_port_vi;
  std::map<int, PortPostData> wave_port_vi;

  // Probe data is ordered as [Fx1, Fy1, Fz1, Fx2, Fy2, Fz2, ...].
  // For scalar fields (En, Bz in 2D), entries are [F1, F2, F3, ...].
  // TODO: Replace with proper matrix: mdspan (C++23) / Eigen.
  std::vector<std::complex<double>> probe_E_field;
  std::vector<std::complex<double>> probe_En_field;
  std::vector<std::complex<double>> probe_Bt_field;
  std::vector<std::complex<double>> probe_B_field;

  std::vector<FluxData> surface_flux_i;
  // Interface participations, normalized by U, so empty without it.
  std::vector<InterfaceData> interface_eps_i;
  std::vector<InterfaceEdgeData> interface_edge_i;
  std::vector<InterfaceLocalEdgeData> interface_local_edge_i;
  FarFieldData farfield;

  // Floquet port S-parameters: port_idx -> {(m, n, is_te/is_rhc) -> S}.
  std::map<int, std::map<std::tuple<int, int, bool>, std::complex<double>>> floquet_port_s;
  bool floquet_circular_output = false;

  // Dimensionalize and nondimensionalize a set of measurements
  static Measurement Dimensionalize(const Units &units,
                                    const Measurement &nondim_measurement_cache);
  static Measurement Nondimensionalize(const Units &units,
                                       const Measurement &dim_measurement_cache);
  // Helpers for converting complex variable to magnitude in dB and phase.
  static double Magnitude(std::complex<double> x) { return 20.0 * std::log10(std::abs(x)); }
  static double Phase(std::complex<double> x)
  {
    return std::arg(x) * 180.0 / std::numbers::pi;
  }
};

namespace _impl
{
// Filling pattern of rows of column groups — needed to validate reload position of
// previous data. Make it public in an _impl namespace for testing.
std::vector<std::size_t> table_expected_filling(std::size_t m_idx_row, std::size_t ex_idx_i,
                                                std::size_t nr_col_blocks);

}  // namespace _impl

// Helper class to PostOperator to collect csv tables and printers for measurement that will
// be saved to file. This class contains a pointer to the corresponding PostOperator class
// and is a friend to a PostOperator class; this is equivalent to having these members
// and methods in PostOperator. It exists for code clarity.
template <ProblemType solver_t>
class PostOperatorCSV
{
protected:
  // Copy savepath from PostOperator for simpler dependencies.
  fs::path post_dir;
  bool reload_table = false;  // Driven simulation with non-default restart.
  // Adaptive driven output is buffered and written at most once per flush interval (and
  // at finalization), so an interrupted sweep still leaves usable tables.
  bool defer_table_writes = false;
  std::chrono::steady_clock::time_point last_deferred_flush;
  void FlushDeferredTables();

  // Remove the file of a configured table which this run omits (it is normalized by an
  // energy which is not available, or its excitations define no S-parameters), so that a
  // fresh run does not leave the file of an earlier run beside its other outputs. A restart
  // (reload_table) keeps existing files. Called on the root process, like the table writes.
  void RemoveOmittedTable(const fs::path &file_name) const;

  // Flush deferred tables if the flush interval has elapsed. Call only at a step boundary,
  // once every table holds this step's row.
  void MaybeFlushDeferredTables();

  // Dimensionalized measurement cache. Converted from the PostOperator member variable.
  Measurement measurement_cache;

  // Cursor location & cursor value.

  std::size_t row_i = 0;     // Plain count of current row  (measurement index)
  std::size_t ex_idx_i = 0;  // Plain count of current column group (excitation)

  double row_idx_v;          // Value of row index (time, freq..); must be dimensionful
  std::size_t m_ex_idx = 0;  // ex_idx_v: Excitation index value (= ex_idx_v_all[ex_idx_i])

  // Used to reserve space. Transient (adaptive time-stepping) or eigenvalue (converged
  // eigenvalues) solver output may differ from expectation.
  std::size_t nr_expected_measurement_rows = 1;

  // Stored column groups (excitations). Default single "0" for solvers without excitations.
  std::vector<std::size_t> ex_idx_v_all = {std::size_t(0)};
  bool HasSingleExIdx() const { return ex_idx_v_all.size() == 1; }

  // Validate a table reloaded from disk against a freshly built reference table for
  // the current restart position, then move the reference in. Most tables append one row
  // per measurement to the current excitation's column group; a table with a block of
  // rows per measurement (the far-field table writes one row per far-field direction,
  // and records the excitation in a column of its own instead) passes the block size as
  // rows_per_measurement.
  void
  MoveTableValidateReload(TableWithCSVFile &t_csv_base, Table &&t_ref,
                          std::optional<std::size_t> rows_per_measurement = std::nullopt);
  void WriteTable(TableWithCSVFile &table);
  void WriteTable(std::optional<TableWithCSVFile> &table);

  // Data tables.
  //
  // These are all std::optional since: (a) should only be instantiated on the root mpi
  // process, (b) they should only be written if the data is non-empty.

  // Initialize and print methods for various output quantities: The initialize methods
  // prepare the tables for data insertion, whilst the print methods insert data
  // appropriately. Methods are only enabled when valid given the problem type.

  // Base (all solvers).
  std::optional<TableWithCSVFile> domain_E;
  void InitializeDomainE(const DomainPostOperator &dom_post_op);
  void PrintDomainE();

  std::optional<TableWithCSVFile> surface_F;
  void InitializeSurfaceF(const SurfacePostOperator &surf_post_op);
  void PrintSurfaceF();

  std::optional<TableWithCSVFile> surface_Q;
  void InitializeSurfaceQ(const SurfacePostOperator &surf_post_op, bool total_energy);
  void PrintSurfaceQ();

  std::optional<TableWithCSVFile> surface_Q_edge;
  std::size_t nr_interface_edge_entries = 0;
  void InitializeSurfaceQEdge(const SurfacePostOperator &surf_post_op);
  void InitializeSurfaceQEdge(std::size_t nr_entries);
  void PrintSurfaceQEdge();

  std::optional<TableWithCSVFile> surface_Q_edge_local;
  std::size_t nr_interface_local_edge_entries = 0;
  void InitializeSurfaceQEdgeLocal(const SurfacePostOperator &surf_post_op);
  void InitializeSurfaceQEdgeLocal(std::size_t nr_entries);
  void PrintSurfaceQEdgeLocal();

  std::optional<TableWithCSVFile> probe_E;
  std::optional<TableWithCSVFile> probe_En;
  std::optional<TableWithCSVFile> probe_Bt;
  std::optional<TableWithCSVFile> probe_B;

  // Shared table init/print for interpolated probe fields. `col_prefix` is the CSV
  // column-key prefix (e.g. "E"); `label_base` is the base symbol in headers (e.g.
  // "E" -> "E_x[idx]"). v_dim == 1 drops the dim index from keys and labels, which
  // is used for scalar probes like En.
  void InitializeProbeField(std::optional<TableWithCSVFile> &probe_tbl,
                            const InterpolationOperator &interp_op,
                            std::string_view file_name, std::string_view col_prefix,
                            std::string_view label_base, std::string_view unit, int v_dim);
  void PrintProbeField(std::optional<TableWithCSVFile> &probe_tbl,
                       const InterpolationOperator &interp_op,
                       const std::vector<std::complex<double>> &field,
                       std::string_view col_prefix, int v_dim);

  void InitializeProbeE(const InterpolationOperator &interp_op, int v_dim);
  void PrintProbeE(const InterpolationOperator &interp_op, int v_dim);
  void InitializeProbeEn(const InterpolationOperator &interp_op);
  void PrintProbeEn(const InterpolationOperator &interp_op);
  void InitializeProbeBt(const InterpolationOperator &interp_op, int v_dim);
  void PrintProbeBt(const InterpolationOperator &interp_op, int v_dim);
  void InitializeProbeB(const InterpolationOperator &interp_op, int v_dim);
  void PrintProbeB(const InterpolationOperator &interp_op, int v_dim);

  // Driven + Transient
  std::optional<TableWithCSVFile> surface_I;

  void InitializeSurfaceI(const SurfaceCurrentOperator &surf_j_op)
    requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT);

  void PrintSurfaceI(const SurfaceCurrentOperator &surf_j_op, const Units &units)
    requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT);

  // Eigenmode + Driven + Transient.
  std::optional<TableWithCSVFile> port_V;
  std::optional<TableWithCSVFile> port_I;

  // Whether the incident lumped-port voltages and currents are written as real and
  // imaginary parts (columns Re{V_inc[...]} and Im{V_inc[...]}, and likewise for I_inc)
  // instead of as single real values. Decided in InitializePortVI, once for all
  // excitations: true when any excited lumped port has a weight that is not real
  // (HasComplexExcitationWeight, "ExcitationPhase" not a multiple of 180 degrees).
  bool complex_incident_port_VI = false;

  void InitializePortVI(const SpaceOperator &fem_op)
    requires(solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN ||
             solver_t == ProblemType::TRANSIENT);

  void PrintPortVI(const LumpedPortOperator &lumped_port_op, const Units &units)
    requires(solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN ||
             solver_t == ProblemType::TRANSIENT);

  // Driven.
  std::optional<TableWithCSVFile> port_S;

  void InitializePortS(const SpaceOperator &fem_op)
    requires(solver_t == ProblemType::DRIVEN);
  void PrintPortS()
    requires(solver_t == ProblemType::DRIVEN);

  // Driven: wave port impedance.
  std::optional<TableWithCSVFile> port_Z;
  void InitializePortZ(const SpaceOperator &fem_op)
    requires(solver_t == ProblemType::DRIVEN);
  void PrintPortZ()
    requires(solver_t == ProblemType::DRIVEN);

  // Driven: Floquet port S-parameters.
  std::optional<TableWithCSVFile> floquet_port_S;
  void InitializeFloquetPortS(const SpaceOperator &fem_op)
    requires(solver_t == ProblemType::DRIVEN);
  void PrintFloquetPortS()
    requires(solver_t == ProblemType::DRIVEN);

  // Driven + Eigenmode.
  std::optional<TableWithCSVFile> farfield_E;

  void InitializeFarFieldE(const SurfacePostOperator &surf_post_op)
    requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE);
  void PrintFarFieldE(const SurfacePostOperator &surf_post_op)
    requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE);

  // Driven: radar cross section for plane wave excitations, in the far-field directions
  // and in the backscattering direction of each plane wave.
  std::optional<TableWithCSVFile> farfield_rcs, rcs_monostatic;

  void InitializeFarFieldRCS(const SpaceOperator &fem_op,
                             const SurfacePostOperator &surf_post_op)
    requires(solver_t == ProblemType::DRIVEN);
  void PrintFarFieldRCS(const SpaceOperator &fem_op)
    requires(solver_t == ProblemType::DRIVEN);

  // Eigenmode.
  std::optional<TableWithCSVFile> eig;
  bool eig_pml = false;

  void InitializeEig(bool has_pml)
    requires(solver_t == ProblemType::EIGENMODE);
  void PrintEig()
    requires(solver_t == ProblemType::EIGENMODE);

  // Mode Analysis.
  std::optional<TableWithCSVFile> mode_kn;
  void InitializeModeKn()
    requires(solver_t == ProblemType::BOUNDARYMODE);
  void PrintModeKn()
    requires(solver_t == ProblemType::BOUNDARYMODE);

  std::optional<TableWithCSVFile> mode_Z;
  void InitializeModeZ(const std::vector<int> &indices, bool has_current)
    requires(solver_t == ProblemType::BOUNDARYMODE);
  void PrintModeZ()
    requires(solver_t == ProblemType::BOUNDARYMODE);

  std::optional<TableWithCSVFile> mode_V;
  void InitializeModeV(const std::vector<int> &indices)
    requires(solver_t == ProblemType::BOUNDARYMODE);
  void PrintModeV()
    requires(solver_t == ProblemType::BOUNDARYMODE);

  std::vector<int> ports_with_L;
  std::vector<int> ports_with_R;
  std::optional<TableWithCSVFile> port_EPR;

  void InitializeEigPortEPR(const LumpedPortOperator &lumped_port_op, bool total_energy)
    requires(solver_t == ProblemType::EIGENMODE);
  void PrintEigPortEPR()
    requires(solver_t == ProblemType::EIGENMODE);

  std::optional<TableWithCSVFile> port_Q;

  void InitializeEigPortQ(const LumpedPortOperator &lumped_port_op, bool total_energy)
    requires(solver_t == ProblemType::EIGENMODE);
  void PrintEigPortQ()
    requires(solver_t == ProblemType::EIGENMODE);

public:
  // Flush tables buffered during an adaptive driven sweep. Other solver modes write eagerly
  // and this is a no-op for them.
  void FinalizeCSVData();

  // Print all data from nondim_measurement_cache.
  void PrintAllCSVData(const PostOperator<solver_t> &post_op,
                       const Measurement &nondim_measurement_cache,
                       double idx_value_dimensionful, int step);

  // One source's rows of surface-Q.csv and surface-Q-edge.csv only, in a run whose loop
  // left them to the response matrices' diagonal (PostOperator::
  // PrintInterfaceTablesFromResponseMatrices; PrintAllCSVData skipped them).
  void PrintInterfaceTables(const PostOperator<solver_t> &post_op,
                            const Measurement &nondim_measurement_cache,
                            double idx_value_dimensionful, int step);

  // Driven specific overload for specifying excitation index.
  void PrintAllCSVData(const PostOperator<solver_t> &post_op,
                       const Measurement &nondim_measurement_cache,
                       double idx_value_dimensionful, int step, int ex_idx)
    requires(solver_t == ProblemType::DRIVEN)
  {
    m_ex_idx = ex_idx;
    PrintAllCSVData(post_op, nondim_measurement_cache, idx_value_dimensionful, step);
  }

  // Special case of global indicator — init and print all at once.
  void PrintErrorIndicator(bool is_root,
                           const ErrorIndicator::SummaryStatistics &indicator_stats);

  // "Delayed ctor" so that PostOperator can call it once it is fully constructed.
  // Set-up all files to be called from post_op.
  void InitializeCSVDataCollection(const PostOperator<solver_t> &post_op);

  PostOperatorCSV(const config::ProblemData &problem, const config::SolverData &solver,
                  const config::BoundaryData &boundaries, const Units &units,
                  const fem_op_t<solver_t> &fem_op);
  explicit PostOperatorCSV(const IoData &iodata, const fem_op_t<solver_t> &fem_op);
};

}  // namespace palace

#endif  // PALACE_MODELS_POST_OPERATOR_CSV_HPP
