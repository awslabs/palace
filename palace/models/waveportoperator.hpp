// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_WAVE_PORT_OPERATOR_HPP
#define PALACE_MODELS_WAVE_PORT_OPERATOR_HPP

#include <array>
#include <complex>
#include <map>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/lineintegrator.hpp"
#include "fem/mesh.hpp"
#include "linalg/eps.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/floquetphase.hpp"
#include "models/modeeigensolver.hpp"
#include "utils/configfile.hpp"
#include "utils/labels.hpp"

namespace palace
{

class IoData;
class MaterialOperator;
class MaterialPropertyCoefficient;
class SumVectorCoefficient;
class SurfaceFunctional;
class SurfaceTerms;
class Units;

namespace config
{

struct BoundaryData;
struct DomainData;
struct LinearSolverData;
struct SolverData;
struct WavePortData;

}  // namespace config

enum class ProblemType : char;

class FiniteElementSpace;

//
// Wave port data for a single port boundary.
//
class WavePortData
{
public:
  // Reference to material property data (not owned).
  const MaterialOperator &mat_op;

  // Wave port properties.
  int mode_idx;
  double d_offset;
  int excitation;
  bool active;
  bool include_in_synthesis;
  std::complex<double> kn0;
  double omega0;
  mfem::Vector port_normal;

  // Whether the cross-section has edges on a second-order absorbing boundary (on any
  // process). The mode solve has the term of the second-order condition on these edges,
  // and the port boundary condition its term along them (GetModeEdgeIntegrator).
  bool second_order_farfield_edges = false;

  // The Floquet phase of the mode as a source and projection of the solution, if it has one
  // (set by SetUpFloquetPhase).
  FloquetPhase floquet_phase;

  // The edges of the cross-section on second-order absorbing boundaries, for each element
  // of the port submesh: its local edges there, the coefficient μ⁻¹c of the absorbing
  // boundary for the material of the element (with its high-frequency permittivity), and
  // its frequency-dependent permittivity model, if any (see GetModeEdgeIntegrator).
  struct FarfieldEdges
  {
    std::vector<int> edges;
    double coeff = 0.0;
    int material = -1;
  };
  std::unordered_map<int, FarfieldEdges> farfield_edges;

  // Unconjugated modal reactions R = ∫_Γ (n×H_mode)·E_mode = sᵀe, recomputed each
  // Initialize(). Scale the rank-1 terms of the modal correction W_full − W_scalar added to
  // the local boundary mass: W = (−iω/R) s sᵀ. `modal_reaction` uses the full modal n×H
  // (incl. ∇ₜEₙ); `modal_reaction_scalar` uses the scalar-admittance n×H (i·k_n·E_t only),
  // matching the local mass. Both zero until the first Initialize().
  std::complex<double> modal_reaction = 0.0;
  std::complex<double> modal_reaction_scalar = 0.0;

  // The failure of the linear solves of the last mode solve (BaseKspSolver::TakeFailure).
  std::array<double, 2> failure{};

  // Finite element spaces on the port submesh, and the Dirichlet true DoFs of the port mode
  // problem (those of the ND space, then those of the H1 space offset by the number of ND
  // true DoFs).
  const FiniteElementSpace &GetNDSpace() const { return *port_nd_fespace; }
  const FiniteElementSpace &GetH1Space() const { return *port_h1_fespace; }
  const mfem::Array<int> &GetDbcTDofList() const { return port_dbc_tdof_list; }

  // A cross-section mode at complex ω (SolveComplexMode). If the eigensolver returned with
  // fewer than mode_idx modes (num_converged), converged is false and kn and e are not set.
  // The same on every rank, except e (the eigenvector, on the port ranks only).
  struct ModeSolve
  {
    bool converged = false;
    int num_converged = 0;
    std::complex<double> omega = 0.0, kn = 0.0;
    ComplexVector e;
  };

private:
  // Complex power overlap P = ∫_Γ (E_mode x H_mode⋆)·n of the normalized mode (|P| = 1),
  // twice its complex time-averaged power, recomputed each Initialize(): unity for a
  // lossless propagating mode, complex for a lossy one. Zero until the first Initialize().
  std::complex<double> modal_power = 0.0;

  // List of all boundary attributes making up this port boundary, and the corresponding
  // marker array on the parent mesh boundary attributes (used to restrict linear form
  // assembly of port mode vectors to the port boundary elements only).
  mfem::Array<int> attr_list, attr_marker;

  // SubMesh data structures to define finite element spaces and grid functions on the
  // SubMesh corresponding to this port boundary.
  std::unique_ptr<Mesh> port_mesh;
  std::unique_ptr<mfem::FiniteElementCollection> port_nd_fec, port_h1_fec;
  std::unique_ptr<FiniteElementSpace> port_nd_fespace, port_h1_fespace;
  std::unique_ptr<mfem::ParTransferMap> port_nd_transfer;
  std::unordered_map<int, int> submesh_parent_elems;
  mfem::Array<int> port_dbc_tdof_list;

  // Squared effective index of the eigenvalue shift, σ = -(n ω)², given by the Target of
  // the port or else by the bulk materials of the port.
  double n_target_sq;
  bool has_target;

  // Shift-and-invert target of the mode solve at ω: the given Target, or below −k_n² of
  // every mode. Real also at a complex ω.
  double ModeShift(std::complex<double> omega) const;

  // Submesh-specific material operator and boundary condition operators. Constructed on
  // the remapped submesh with rebuilt CEED data for correct attribute mapping.
  std::unique_ptr<MaterialOperator> port_mat_op;
  std::unique_ptr<SurfaceTerms> port_surface_terms;

  // Port-local linear solver configuration and boundary mode eigenvalue problem solver.
  // The local copy allows per-port overrides without changing the full 3D linear solver.
  config::LinearSolverData port_linear;
  const double port_eig_tol;
  std::unique_ptr<ModeEigenSolver> mode_solver;
  ComplexVector e0;

  // The last converged complex-ω solve, for reuse (SolveComplexMode).
  ModeSolve mode_cache;

  void UpdateFailure();

  // Warn once if the selected mode is evanescent (Re kₙ² < 0).
  bool warned_evanescent = false;
  void WarnEvanescent(std::complex<double> kn, std::complex<double> omega);

  // Warn once if roundoff may perturb the propagation constant of the selected mode at a
  // real frequency, with its raw eigenvector in e0
  // (ModeEigenSolver::EstimateRoundoffError).
  bool warned_roundoff = false;
  void WarnRoundoff(std::complex<double> kn, double omega);

  // Warn once if the selected mode has field, at a real frequency, on edges of second-order
  // absorbing boundaries which are not passive for it, with its raw eigenvector in e0
  // (ModeEigenSolver::IsAffectedByNonPassiveFarfield).
  bool warned_non_passive_farfield = false;
  void WarnNonPassiveFarfield(std::complex<double> kn, double omega);

  // Warn once if the unconjugated reaction of the normalized mode is small.
  bool warned_reaction = false;
  void WarnReaction();

  // Communicator for the processes which own true dofs of this port (null elsewhere), and
  // the lowest of their ranks in the FE space communicator.
  MPI_Comm port_comm = MPI_COMM_NULL;
  int port_root = 0;

  // Grid functions storing the last computed electric field mode on the port, and stored
  // objects for computing functions of the port modes for use as an excitation or in
  // postprocessing.
  std::unique_ptr<GridFunction> port_E0t, port_E0n, port_S0t, port_E;
  std::unique_ptr<mfem::LinearForm> port_sr, port_si;
  std::unique_ptr<mfem::LinearForm> port_sr_scalar, port_si_scalar;

  // With a Floquet phase, the forms above have that of a projection, and these the opposite
  // one of a source. Only the reduced model uses them: they are assembled by the first
  // LocalModePairing after each Initialize.
  mutable std::unique_ptr<mfem::LinearForm> port_ur, port_ui, port_ur_scalar,
      port_ui_scalar;

  // libCEED surface functional for port power computation, replacing per-call boundary
  // LinearForm assembly in the legacy path when supported.
  mutable std::unique_ptr<SurfaceFunctional> power_func;

  // Whether a voltage path is given (optional, for impedance postprocessing).
  bool has_voltage_coords = false;

  // Element-aware quadrature for the voltage path on the embedded port submesh (the path
  // projected onto the port plane). Both the modal and the driven-field voltages are
  // integrated with it, the latter after restricting the field to the port, avoiding any
  // point search on the full parent mesh.
  std::unique_ptr<fem::LineIntegrator> voltage_integrator;

  void SetUpExcitationVoltagePath(const std::vector<mfem::Vector> &voltage_path);

  // Optional polarity attributes (parent-mesh boundary attrs [high, low], signal
  // first, ground second). When non-zero (i.e. set by the user) the mode is flipped
  // so that E points from high to low, matching the lumped-port `+R Direction`
  // convention. Computed by evaluating the mode at port-submesh boundary element
  // centroids adjacent to each attribute.
  std::array<int, 2> polarity_attributes = {0, 0};

public:
  // 3D submesh constructor: extracts submesh from parent mesh.
  WavePortData(const config::WavePortData &data, const config::BoundaryData &boundaries,
               const config::DomainData &domains, ProblemType problem_type,
               const config::LinearSolverData &linear, const Units &units,
               const MaterialOperator &mat_op, mfem::ParFiniteElementSpace &nd_fespace,
               mfem::ParFiniteElementSpace &h1_fespace, const mfem::Array<int> &dbc_attr);

  ~WavePortData();

  [[nodiscard]] constexpr bool HasExcitation() const { return excitation != 0; }
  [[nodiscard]] bool HasVoltageCoords() const { return has_voltage_coords; }

  const ModeEigenSolver &GetModeSolver() const { return *mode_solver; }
  const auto &GetAttrList() const { return attr_list; }
  const auto &GetAttrMarker() const { return attr_marker; }

  // Give the port the phase of the Floquet wave vector of the materials, for its boundary
  // on the parent mesh.
  void SetUpFloquetPhase(UnfoldedBoundary boundary);

  void Initialize(double omega);

  // Restrict a real-valued field on the parent ND space (given as a grid function on the
  // local dofs) to the port submesh dofs. The result is stored on the host.
  void RestrictToPort(const mfem::ParGridFunction &E, mfem::Vector &e_port) const;

  // Unconjugated pairings sᵀe = ∫_Γ (n×H_mode)·e of the current normalized modal n×H (the
  // full n×H including ∇ₜEₙ, and the scalar-admittance n×H without it) with a real field
  // restricted to the port by RestrictToPort. Only the local contribution of this process
  // is returned (no communication), so a sum over the mesh communicator is required. With
  // e the restriction of a parent-space field E, this equals the pairing of E with the
  // parent-space assembled mode vectors of AssembleNxHVector (same integrals and
  // quadrature), so the PROM can project the modal shape vectors and excitation without
  // any per-frequency assembly on the parent mesh.
  struct ModePairing
  {
    std::complex<double> full, scalar;
  };
  // With a Floquet phase, the mode is taken as a projection, or as a source if requested.
  ModePairing LocalModePairing(const mfem::Vector &e_port, bool source = false) const;

  // Tighten the cross-section EVP tolerances for wave-port circuit synthesis, so kₙ(ω) and
  // M(ω) are not sampled below the port-mode accuracy floor (which would make the synthesis
  // fit—and the eigenvalues derived from it—depend on the MPI partition). Invalidates the
  // cached real-ω solve so the next Initialize re-solves at the new tolerance.
  void SetSynthesisEigTol(double eig_tol, double ksp_tol);
  void RestoreEigTol() { SetSynthesisEigTol(port_eig_tol, port_linear.tol); }

  // Configure exact offline snapshot collection before any adaptive HDM or synthesis
  // reference solve, then enable guarded reduced evaluation after offline training.
  void ConfigureReducedModelTraining(std::size_t max_samples, std::size_t num_excitations,
                                     bool synthesis_seed);
  void EnableReducedModel(double adaptive_tol);
  ModeEigenSolver::ReducedModelStats GetReducedModelStats() const;
  std::size_t GetReducedBasisSize() const;
  double GetReducedTolerance() const;

  // Compute the sign of the modal E-field projected on the (high → low) direction
  // implied by the given pair of parent-mesh boundary attributes (signal terminal
  // first, ground terminal second). Returns +1, -1, or 0 if attributes were not
  // resolvable on this mesh partition. Used by Initialize() to flip the mode polarity
  // without a VoltagePath.
  [[nodiscard]] int GetModePolaritySign(int high_attr, int low_attr) const;

  // Solve the cross-section modal EVP at a COMPLEX frequency and return the complex
  // propagation constant k_n(ω), WITHOUT reconstructing the mode field or disturbing the
  // cached real-ω state (omega0 / kn0 / port_E0t). This evaluates the wave-port BC as an
  // analytic continuation onto the complex-λ plane (λ = i·ω) by re-solving the EVP at the
  // genuinely complex ω, used by the eigenmode nonlinear eigensolver to evaluate the
  // wave-port BC at the complex eigenvalue. MPI-collective on the FE space communicator
  // (matrix assembly), with the eigenvalue broadcast from the port root. For real ω this
  // returns the same k_n as Initialize(ω) (full complex value, including any cross-section
  // loss). An error on every rank if the mode did not converge (SolveComplexMode).
  std::complex<double> SolveKnComplex(std::complex<double> omega);

  // The cross-section mode at complex ω, from one EVP solve, with the same shift and mode
  // selection as SolveKnComplex (ModeSolve). Collective. The last converged solve is kept
  // for reuse at the same ω; the result does not depend on it.
  ModeSolve SolveComplexMode(std::complex<double> omega);

  // For a converged complex-ω mode: the raw unconjugated reactions R_full, R_scalar of its
  // field and, if both are nonzero, its full and scalar-admittance n×H vectors on the
  // parent ND space (W = (−iω/R) s sᵀ does not depend on the EVP scale/phase of the mode).
  // With a Floquet phase, also the vectors w of W = (−iω/R) s wᵀ (ModalCorrectionTerm).
  // The field exists only within the call. Collective.
  struct ModalShape
  {
    std::complex<double> R_full = 0.0, R_scalar = 0.0;
    std::unique_ptr<ComplexVector> s_full, s_scalar, w_full, w_scalar;
  };
  ModalShape AssembleModalShape(const ModeSolve &mode, FiniteElementSpace &nd_fespace,
                                const mfem::Array<int> &nd_dbc_tdof_list);

  HYPRE_BigInt GlobalTrueNDSize() const { return port_nd_fespace->GlobalTrueVSize(); }
  HYPRE_BigInt GlobalTrueH1Size() const { return port_h1_fespace->GlobalTrueVSize(); }

  // Modal n×H coefficient used to inject the excitation and to assemble the wave-port LHS
  // operator. With include_gradient=false the ∇ₜEₙ longitudinal-gradient term is dropped
  // (scalar-admittance n×H), matching the sparse local boundary mass; used to build
  // W_scalar. With floquet_phase, phase_sign is 1 for a source and -1 for a projection.
  std::unique_ptr<mfem::VectorCoefficient>
  GetModeExcitationCoefficientReal(bool include_gradient = true, int phase_sign = 1) const;
  std::unique_ptr<mfem::VectorCoefficient>
  GetModeExcitationCoefficientImag(bool include_gradient = true, int phase_sign = 1) const;

  // The term of the second-order absorbing boundary condition along the edges of the port
  // on such boundaries, which the absorbing faces beyond the port give the port boundary
  // condition, in the full n×H form s of the mode: scale/(2ω² r) ∫ μ⁻¹c (t·w)(v·t) dl,
  // with w = ∇ₜEₙ + ikₙEₜ, t = n_p × n_a for the outward normals n_p of the port and n_a of
  // the absorbing face, and the scale r(ω) = (ε(ω)/ε∞)^½ of the second-order condition next
  // to a frequency-dependent material (1 otherwise). Null where the port has no such edges.
  // For the parent ND space (a boundary integrator over the port faces), of the real or
  // imaginary part, for the mode of the most recent Initialize, or for a given mode.
  std::unique_ptr<mfem::LinearFormIntegrator> GetModeEdgeIntegrator(bool imag,
                                                                    double scale) const;
  std::unique_ptr<mfem::LinearFormIntegrator>
  GetModeEdgeIntegrator(const GridFunction &Et, const GridFunction &En,
                        std::complex<double> kn, std::complex<double> omega,
                        bool imag) const;

  // Add the term of GetModeEdgeIntegrator to the full n×H forms of a mode on the port ND
  // space, sr + i si.
  void AddModeEdgeForms(const GridFunction &Et, const GridFunction &En,
                        std::complex<double> kn, std::complex<double> omega,
                        mfem::Vector &sr, mfem::Vector &si) const;

  std::unique_ptr<mfem::VectorCoefficient>
  GetModeFieldCoefficientReal(double scaling = 1.0) const;
  std::unique_ptr<mfem::VectorCoefficient>
  GetModeFieldCoefficientImag(double scaling = 1.0) const;

  // Characteristic impedance Z_PV = |V|² / (2 P_avg*) from the port mode voltage and the
  // mode's complex time-averaged power P_avg (1/2 for the unit-overlap mode of a lossless
  // propagating port). Requires voltage coordinates to be configured.
  std::complex<double> GetCharacteristicImpedance() const;

  // The port mode is normalized to unit power overlap, |∫ (E_mode x H_mode⋆) ⋅ n dS| = 1
  // (see Normalize). The physical incident wave is sqrt(2) times this mode and carries unit
  // time-averaged power, GetExcitationPower() = 1.
  double GetExcitationPower() const;

  // Voltage of the normalized (unit-overlap) port mode field.
  std::complex<double> GetExcitationVoltage() const;

  // Complex time-averaged port power 1/2 ∫ (E x H⋆) ⋅ n dS for the (complex) solution
  // fields, and the S-parameter (Kurokawa b-amplitude) from the unconjugated reaction with
  // the unit-overlap port mode, relative to that of the incident wave.
  std::complex<double> GetPower(GridFunction &E, GridFunction &B) const;
  std::complex<double> GetSParameter(GridFunction &E) const;

  // Voltage line integral V = integral of E . dl on the port, using the 3D E field.
  // Requires voltage coordinates to be configured.
  std::complex<double> GetVoltage(GridFunction &E) const;
};

//
// A class handling wave port boundaries and their postprocessing.
//
class WavePortOperator
{
private:
  // Mapping from port index to data structure containing port information.
  std::map<int, WavePortData> ports;

  // Flag which forces no printing during WavePortData::Print().
  bool suppress_output;
  double fc, kc;

  void SetUpBoundaryProperties(const config::BoundaryData &boundaries,
                               const config::DomainData &domains,
                               const config::SolverData &solver, ProblemType problem_type,
                               const Units &units, const MaterialOperator &mat_op,
                               mfem::ParFiniteElementSpace &nd_fespace,
                               mfem::ParFiniteElementSpace &h1_fespace);
  void PrintBoundaryInfo(const Units &units, const mfem::ParMesh &mesh);

protected:
  // Compute boundary modes for all wave port boundaries at the specified frequency.
  // Protected so test fixtures can drive this directly via a thin subclass.
  void Initialize(double omega);

public:
  WavePortOperator(const config::BoundaryData &boundaries,
                   const config::DomainData &domains, const config::SolverData &solver,
                   ProblemType problem_type, const Units &units,
                   const MaterialOperator &mat_op, mfem::ParFiniteElementSpace &nd_fespace,
                   mfem::ParFiniteElementSpace &h1_fespace);
  WavePortOperator(const IoData &iodata, const MaterialOperator &mat_op,
                   mfem::ParFiniteElementSpace &nd_fespace,
                   mfem::ParFiniteElementSpace &h1_fespace);

  // Access data structures for the wave port with the given index.
  const WavePortData &GetPort(int idx) const;
  auto begin() const { return ports.begin(); }
  auto end() const { return ports.end(); }
  auto rbegin() const { return ports.rbegin(); }
  auto rend() const { return ports.rend(); }
  auto Size() const { return ports.size(); }

  // Enable or suppress all outputs (log printing and fields to disk).
  void SetSuppressOutput(bool suppress) { suppress_output = suppress; }

  // Tighten every port's cross-section EVP tolerances for wave-port circuit synthesis. See
  // WavePortData::SetSynthesisEigTol. A no-op when there are no wave ports.
  void SetSynthesisEigTol(double eig_tol, double ksp_tol)
  {
    for (auto &[idx, data] : ports)
    {
      data.SetSynthesisEigTol(eig_tol, ksp_tol);
    }
  }
  void RestoreEigTol()
  {
    for (auto &[idx, data] : ports)
    {
      data.RestoreEigTol();
    }
  }

  // Compute the modes of all ports at a real frequency, cached: the modal state for the
  // excitations and postprocessing. A no-op when there are no wave ports.
  void PrepareFrequency(double omega) { Initialize(omega); }

  // Configure training before any adaptive HDM or synthesis-reference solve. The capacity
  // is a checked upper bound on possible exact mode snapshots and storage remains lazy.
  void ConfigureReducedModelTraining(std::size_t max_samples, std::size_t num_excitations,
                                     bool synthesis_seed);

  // Switch all trained port models to guarded reduced evaluation. Called only after the
  // adaptive 3D offline phase so HDM snapshots always use exact port modes.
  void EnableReducedModel(double adaptive_tol);
  void PrintReducedModelStats() const;

  // Returns array of wave port attributes.
  mfem::Array<int> GetAttrList() const;

  // Add contributions to system matrix from wave ports.
  void AddExtraSystemBdrCoefficients(double omega, MaterialPropertyCoefficient &fbr,
                                     MaterialPropertyCoefficient &fbi);

  // Add the ω-independent boundary mass contribution from a single wave port to a material
  // property coefficient. The full system contribution from this port is
  // i·k_n(ω)·(this) — see AddExtraSystemBdrCoefficients. Used to factor out the
  // ω-independent operator for reuse by the reduced-order model. This unit operator is
  // available for active and inactive ports; callers that stamp the physical boundary
  // condition are responsible for applying the port's Active flag.
  void AddBoundaryMassBdrCoefficients(int port_idx, MaterialPropertyCoefficient &fb) const;

  // As above, with an explicit scale factor on the contribution. Used internally by
  // AddExtraSystemBdrCoefficients after its Active check to share the per-port coefficient
  // setup without duplicating the mfem::MaterialPropertyCoefficient construction.
  void AddBoundaryMassBdrCoefficients(int port_idx, MaterialPropertyCoefficient &fb,
                                      double scale) const;

  // Complex-frequency wave-port BC overload for the eigenmode nonlinear solve. Stamps the
  // full complex wave-port term i·k_n(ω)·M_p with k_n(ω) from the exact cross-section EVP
  // solved at the genuinely complex frequency ω = -i·λ (WavePortData::SolveKnComplex): the
  // line-attenuation −Im(k_n)·M goes on fbr and the propagating Re(k_n)·M on fbi. Does not
  // disturb the cached real-ω modal state. For real ω this matches the double overload.
  void AddExtraSystemBdrCoefficients(std::complex<double> omega,
                                     MaterialPropertyCoefficient &fbr,
                                     MaterialPropertyCoefficient &fbi);

  // As above, with the given k_n(ω) of each port (WavePortOperator::EvaluateComplex), for
  // the full complex-ω operator.
  void AddExtraSystemBdrCoefficients(
      const std::vector<std::pair<int, std::complex<double>>> &port_kn,
      MaterialPropertyCoefficient &fbr, MaterialPropertyCoefficient &fbi) const;

  // Compute and return the (complex) modal propagation constant k_n for the specified port
  // at the given operating frequency. Triggers the per-port cross-section EVP via
  // WavePortData::Initialize; result is cached per port (per ω). Used by the reduced-order
  // model to assemble the wave-port contribution online without touching any HDM-size
  // object.
  std::complex<double> GetWavePortKn(int port_idx, double omega);

  // Complex-frequency propagation constant k_n(ω) for the eigenmode nonlinear solve's
  // complex-λ wave-port BC (λ = i·ω). Runs the cross-section modal EVP at a genuinely
  // complex ω and returns the recovered complex k_n without disturbing the cached real-ω
  // modal field. The complex-ω counterpart of GetWavePortKn (which solves at real ω). See
  // WavePortData::SolveKnComplex.
  std::complex<double> GetWavePortKnComplex(int port_idx, std::complex<double> omega);

  // Add contributions to the right-hand side source term vector for an incident field at
  // excited port boundaries.
  void AddExcitationBdrCoefficients(int excitation_idx, double omega,
                                    SumVectorCoefficient &fbr, SumVectorCoefficient &fbi);

  // Add the integrators of the term of the excited wave ports along their edges on
  // second-order absorbing boundaries (WavePortData::GetModeEdgeIntegrator) to the real and
  // imaginary parts of the right-hand side, with the marker of GetExcitationBdrMarker.
  void AddExcitationEdgeIntegrators(int excitation_idx, double omega,
                                    mfem::LinearForm &rhs_r, mfem::LinearForm &rhs_i,
                                    mfem::Array<int> &marker);

  // Marker array over the parent mesh boundary attributes for all wave ports excited by
  // the given excitation index (empty if none), to restrict the right-hand side boundary
  // assembly to the excited port boundary elements.
  mfem::Array<int> GetExcitationBdrMarker(int excitation_idx) const;

  // A single rank-1 term g·s·sᵀ of the modal correction W = Σ_k g_k s_k s_kᵀ. Exposed so
  // the PROM / adaptive sweep can build the Galerkin projection Wᵣ = Σ_k g_k
  // (Vᵀs_k)(Vᵀs_k)ᵀ directly instead of applying the matrix-free operator. `s` lives on the
  // parent ND true-dof space with essential dofs eliminated; `g = ±iω/R`; `port` is the
  // index of the wave port the term belongs to. With a Floquet phase, the term is
  // g·s·wᵀ, where s has the phase of a source and w that of a projection, and otherwise w
  // is null.
  struct ModalCorrectionTerm
  {
    std::unique_ptr<ComplexVector> s;
    std::complex<double> g;
    int port;
    std::unique_ptr<ComplexVector> w = nullptr;
  };

  // Assemble the rank-1 terms of the modal correction W = Σ_ports (W_full − W_scalar) over
  // the active wave ports (see GetModalCorrectionOperator for the physics). Triggers
  // Initialize(ω). Returns an empty vector if no active wave port contributes.
  std::vector<ModalCorrectionTerm>
  GetModalCorrectionTerms(double omega, FiniteElementSpace &nd_fespace,
                          const mfem::Array<int> &nd_dbc_tdof_list);

  // Assemble the normalized full n×H mode vector used by both driven excitation and
  // S-parameter observation for one active port at a real frequency.
  std::unique_ptr<ComplexVector>
  GetModeExcitationVector(int port_idx, double omega, FiniteElementSpace &nd_fespace,
                          const mfem::Array<int> &nd_dbc_tdof_list);

  // Build the modal-correction wave-port operator W = Σ_ports (W_full − W_scalar) added to
  // the sparse local boundary mass i·k_n·M in the applied driven/HDM system operator. Per
  // active port W_full = (−iω/R) s_full s_fullᵀ uses the full modal n×H (incl. ∇ₜEₙ) and
  // W_scalar the scalar-admittance n×H that reproduces the local mass's modal action; their
  // difference supplies only the ∇ₜEₙ term the sparse mass drops, restoring S-parameter
  // unitarity/reciprocity for reactive-impedance and TM (E_z≠0) modes while leaving TEM
  // modes (E_n≈0, where s_full=s_scalar) exactly at baseline. Complex-symmetric
  // (unconjugated s sᵀ). Triggers Initialize(ω). s is assembled on nd_fespace true-dofs
  // with the essential dofs in nd_dbc_tdof_list eliminated; returns nullptr if no active
  // wave port contributes.
  std::unique_ptr<ComplexOperator>
  GetModalCorrectionOperator(double omega, FiniteElementSpace &nd_fespace,
                             const mfem::Array<int> &nd_dbc_tdof_list);

  // The complex-ω contribution of the active ports for the eigenmode / ROM path, from one
  // cross-section solve each (WavePortData::SolveComplexMode): k_n of every port for the
  // sparse term, and with modal, the built modal correction W (as the real-ω operator
  // above, with the mode recomputed at ω so W tracks its shape; null if no port
  // contributes). If the mode of a port did not converge, the contribution is unavailable:
  // that port and its counts, no k_n, no W. The same on every rank; collective. Does not
  // call Initialize (ω is complex).
  struct ComplexPortContribution
  {
    bool available = true;
    int port_idx = -1, num_converged = 0, requested = 0;  // The port, if unavailable
    std::vector<std::pair<int, std::complex<double>>> kn;
    std::unique_ptr<ComplexOperator> W;
  };
  ComplexPortContribution EvaluateComplex(std::complex<double> omega, bool modal,
                                          FiniteElementSpace &nd_fespace,
                                          const mfem::Array<int> &nd_dbc_tdof_list);

  // Circuit-synthesis form of W. Rather than freeze the mode shape at ω_ref (a fixed rank-2
  // span cannot track the mode-shape rotation across the band), synthesis samples the
  // recomputed n×H vectors at several ω, builds an orthonormal modal subspace Q, and fits
  // the small complex-symmetric matrix M(ω) with Wᵣ(ω)=Q·M(ω)·Qᵀ.
  // GetModalCorrectionSynthesis Ports enumerates the active ports (skipping TE/TEM modes
  // where Eₙ≈0), and SampleModalCorrectionVectors returns, at a complex ω, the two
  // recomputed rank-1 vectors and scalars of one port — the identical W(ω) = g_full·s_full
  // s_fullᵀ + g_scalar·s_scalar s_scalarᵀ as the complex-ω EvaluateComplex (so synthesis
  // and eigenmode agree). An error on every rank if the mode did not converge.
  struct ModalCorrectionSample
  {
    bool active = false;
    std::unique_ptr<ComplexVector> s_full, s_scalar, w_full, w_scalar;
    std::complex<double> g_full = 0.0, g_scalar = 0.0;
  };
  std::vector<int>
  GetModalCorrectionSynthesisPorts(double omega_ref, FiniteElementSpace &nd_fespace,
                                   const mfem::Array<int> &nd_dbc_tdof_list);
  ModalCorrectionSample
  SampleModalCorrectionVectors(int port_idx, std::complex<double> omega,
                               FiniteElementSpace &nd_fespace,
                               const mfem::Array<int> &nd_dbc_tdof_list);

private:
  // The two modal-correction rank-1 vectors + scalars of one port's converged complex-ω
  // mode. Shared by EvaluateComplex (eigenmode path) and SampleModalCorrectionVectors
  // (synthesis path) so both use an identical W(ω). Returns an inactive sample if the port
  // has a vanishing reaction.
  ModalCorrectionSample SamplePortModalCorrection(WavePortData &data,
                                                  const WavePortData::ModeSolve &mode,
                                                  FiniteElementSpace &nd_fespace,
                                                  const mfem::Array<int> &nd_dbc_tdof_list);
};

}  // namespace palace

#endif  // PALACE_MODELS_WAVE_PORT_OPERATOR_HPP
