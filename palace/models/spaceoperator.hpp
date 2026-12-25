// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SPACE_OPERATOR_HPP
#define PALACE_MODELS_SPACE_OPERATOR_HPP

#include <array>
#include <complex>
#include <functional>
#include <initializer_list>
#include <memory>
#include <optional>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "fem/bilinearform.hpp"
#include "fem/fespace.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/vector.hpp"
#include "models/currentdipoleoperator.hpp"
#include "models/floquetportoperator.hpp"
#include "models/lumpedportoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/planewaveoperator.hpp"
#include "models/portexcitations.hpp"
#include "models/surfacecurrentoperator.hpp"
#include "models/surfaceterms.hpp"
#include "models/waveportoperator.hpp"

namespace palace
{

class EnvironmentOperator;
class IoData;
class Mesh;

namespace config
{

struct BoundaryData;
struct DomainData;
struct PecBoundaryData;
struct SolverData;

}  // namespace config

enum class ProblemType : char;

//
// The preconditioner matrix of the region of a driven substructuring at a frequency ω,
// which leaves the environment's S_E(ω) out (see SpaceOperator::GetPreconditionerMatrix):
// the region solver adds S_E at the frequency the matrix carries (see DrivenRegionSolver).
//
class RegionPreconditionerMatrix : public ComplexOperator
{
private:
  std::unique_ptr<ComplexOperator> B;
  const double omega;

public:
  RegionPreconditionerMatrix(std::unique_ptr<ComplexOperator> &&matrix, double frequency)
    : ComplexOperator(matrix->Height(), matrix->Width()), B(std::move(matrix)),
      omega(frequency)
  {
  }

  double Frequency() const { return omega; }

  const Operator *Real() const override { return B->Real(); }
  const Operator *Imag() const override { return B->Imag(); }
  void AssembleDiagonal(ComplexVector &diag) const override { B->AssembleDiagonal(diag); }
  void Mult(const ComplexVector &x, ComplexVector &y) const override { B->Mult(x, y); }
  void MultTranspose(const ComplexVector &x, ComplexVector &y) const override
  {
    B->MultTranspose(x, y);
  }
  void MultHermitianTranspose(const ComplexVector &x, ComplexVector &y) const override
  {
    B->MultHermitianTranspose(x, y);
  }
  void AddMult(const ComplexVector &x, ComplexVector &y,
               const std::complex<double> a = 1.0) const override
  {
    B->AddMult(x, y, a);
  }
  void AddMultTranspose(const ComplexVector &x, ComplexVector &y,
                        const std::complex<double> a = 1.0) const override
  {
    B->AddMultTranspose(x, y, a);
  }
  void AddMultHermitianTranspose(const ComplexVector &x, ComplexVector &y,
                                 const std::complex<double> a = 1.0) const override
  {
    B->AddMultHermitianTranspose(x, y, a);
  }
};

//
// A class handling spatial discretization of the governing equations.
//
class SpaceOperator
{
public:
  // Tag selecting the quasistatic (ω → 0) limit of the frequency-dependent terms A2(ω), as
  // an alternative to a real or complex frequency in GetExtraSystemMatrix and
  // GetPreconditionerMatrix. Used by the screened quasistatic anchor solves of circuit
  // synthesis; see AddExtraSystemBdrCoefficients(QuasistaticLimit, ...) for which boundary
  // terms survive the limit (the volume terms of frequency-dependent materials do not).
  struct QuasistaticLimit
  {
    // Square of the screening frequency s = ν of the anchor solves, at which the capacitive
    // (s²) terms of the rational surface impedances, which circuit synthesis puts in the
    // capacitance matrix, and the finite conductivity terms are evaluated.
    double nu2 = 0.0;
  };

private:
  const bool pc_mat_real;     // Use real-valued matrix for preconditioner
  const bool pc_mat_shifted;  // Use shifted mass matrix for preconditioner
  const bool pc_coarse_real;  // Coarse-level solver is applied to the real-valued Br + Bi
  const bool pml_subdomain;   // Provide the PML true DOFs for the PML subdomain correction

  // Threshold of the PML stretch magnitude for the multigrid smoother masks (see
  // GetPreconditionerMatrix).
  const double pml_smoother_threshold;

  // PML subdomain true DOFs and smoother masks (true DOFs of the primary and auxiliary
  // spaces at each multigrid level), selected at the first construction of the
  // preconditioner: a frequency-dependent stretch is evaluated at the first frequency, so
  // that the sizes of the factored PML subdomain matrices do not change.
  bool pml_dofs_selected = false;
  std::vector<int> pml_subdomain_tdofs;
  std::vector<std::vector<int>> pml_smoother_masks, pml_aux_smoother_masks;
  void SelectPMLTrueDofs(std::complex<double> omega);

  // Helper variables for log file printing.
  bool print_hdr, print_prec_hdr;

  // Perfect electrical conductor essential boundary condition attributes.
  mfem::Array<int> dbc_attr, aux_bdr_attr;
  std::vector<mfem::Array<int>> nd_dbc_tdof_lists, h1_dbc_tdof_lists, aux_bdr_tdof_lists;

  // Objects defining the finite element spaces for the electric field (Nedelec) and
  // magnetic flux density (Raviart-Thomas) on the given mesh. The H1 spaces are used for
  // various purposes throughout the code including postprocessing.
  std::vector<std::unique_ptr<mfem::ND_FECollection>> nd_fecs;
  std::vector<std::unique_ptr<mfem::H1_FECollection>> h1_fecs;
  std::vector<std::unique_ptr<mfem::RT_FECollection>> rt_fecs;
  std::vector<std::unique_ptr<mfem::L2_FECollection>> l2_curl_fecs;
  FiniteElementSpaceHierarchy nd_fespaces, h1_fespaces, rt_fespaces;
  std::unique_ptr<FiniteElementSpaceHierarchy> l2_curl_fespaces;

  // Operator for domain material properties.
  MaterialOperator mat_op;

  // One unit vector mass B_m per globally indexed material support with a nonlinear
  // permittivity term. These have no essential-DOF policy; returned A2 wrappers apply it
  // after factorization.
  std::vector<std::unique_ptr<ParOperator>> frequency_dependent_permittivity_mass;

  // Operators for boundary conditions and source excitations.
  CurrentDipoleOperator current_dipole_op;
  PlaneWaveOperator plane_wave_op;
  SurfaceTerms surface_terms;
  LumpedPortOperator lumped_port_op;
  WavePortOperator wave_port_op;
  FloquetPortOperator floquet_port_op;
  SurfaceCurrentOperator surf_j_op;

  PortExcitations port_excitation_helper;

  // Optional restriction of the assembled operators to a set of domains: only their
  // elements are assembled, and the coefficients restricted to them tell which terms
  // vanish.
  AssemblyDomains assembly_domains;
  void RestrictToAssemblyDomains(std::initializer_list<MaterialPropertyCoefficient *> f,
                                 std::initializer_list<MaterialPropertyCoefficient *> fb);

  // The environment of the region of a driven substructuring, the restriction of the
  // assembly to the region, and the true DOFs its operators eliminate (see the
  // constructor).
  EnvironmentOperator *environment = nullptr;
  std::optional<AssemblyDomains::Restriction> region_restriction;
  mfem::Array<int> region_eliminated;

  mfem::Array<int> SetUpBoundaryProperties(const config::PecBoundaryData &pec,
                                           const mfem::ParMesh &mesh);
  void CheckBoundaryProperties();
  void CheckExcitations(ProblemType problem_type) const;
  void SetUpCeedElementSets(const std::vector<std::unique_ptr<Mesh>> &mesh);

  // Helper functions for building the bilinear forms corresponding to the discretized
  // operators in Maxwell's equations.
  void AddStiffnessCoefficients(double coeff, MaterialPropertyCoefficient &df,
                                MaterialPropertyCoefficient &f);
  void AddStiffnessBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb);
  void AddDampingCoefficients(double coeff, MaterialPropertyCoefficient &f);
  void AddDampingBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb);
  void AddRealMassCoefficients(double coeff, MaterialPropertyCoefficient &f);
  void AddRealMassBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb);
  void AddImagMassCoefficients(double coeff, MaterialPropertyCoefficient &f);
  void AddAbsMassCoefficients(double coeff, MaterialPropertyCoefficient &f);
  // The frequency-dependent boundary terms: boundary curl-curl (dfb), boundary mass (fb),
  // and, for second-order farfield boundaries with Floquet periodicity, rotated boundary
  // mass (frb) and mixed boundary curl (fpb, dropped when null) coefficients.
  void AddExtraSystemBdrCoefficients(
      double omega, MaterialPropertyCoefficient &dfbr, MaterialPropertyCoefficient &dfbi,
      MaterialPropertyCoefficient &fbr, MaterialPropertyCoefficient &fbi,
      MaterialPropertyCoefficient &frbr, MaterialPropertyCoefficient &frbi,
      MaterialPropertyCoefficient *fpbr, MaterialPropertyCoefficient *fpbi,
      bool include_wave_ports = true);
  // Complex-ω overload: dispatches to the complex AddExtraSystemBdrCoefficients overloads
  // of SurfaceTerms and the wave ports for the eigenmode nonlinear solve, the wave ports
  // with the given k_n of each port. Reduces to the double overload for real ω.
  void AddExtraSystemBdrCoefficients(
      std::complex<double> omega,
      const std::vector<std::pair<int, std::complex<double>>> &port_kn,
      MaterialPropertyCoefficient &dfbr, MaterialPropertyCoefficient &dfbi,
      MaterialPropertyCoefficient &fbr, MaterialPropertyCoefficient &fbi,
      MaterialPropertyCoefficient &frbr, MaterialPropertyCoefficient &frbi,
      MaterialPropertyCoefficient *fpbr, MaterialPropertyCoefficient *fpbi);
  // As above, with each wave port's k_n from its own query, for the preconditioner.
  void AddExtraSystemBdrCoefficients(
      std::complex<double> omega, MaterialPropertyCoefficient &dfbr,
      MaterialPropertyCoefficient &dfbi, MaterialPropertyCoefficient &fbr,
      MaterialPropertyCoefficient &fbi, MaterialPropertyCoefficient &frbr,
      MaterialPropertyCoefficient &frbi, MaterialPropertyCoefficient *fpbr,
      MaterialPropertyCoefficient *fpbi);
  // The complex-ω sparse operator of GetExtraSystemMatrix, with the given wave-port k_n,
  // and the full operator of GetExtraSystemOperator from a computed port contribution.
  std::unique_ptr<ComplexOperator>
  BuildExtraSystemMatrix(std::complex<double> omega,
                         const std::vector<std::pair<int, std::complex<double>>> &port_kn,
                         Operator::DiagonalPolicy diag_policy,
                         bool include_permittivity_poles = true, bool include_pml = true);
  std::unique_ptr<ComplexOperator>
  BuildExtraSystemOperator(std::complex<double> omega,
                           WavePortOperator::ComplexPortContribution &&ports,
                           Operator::DiagonalPolicy diag_policy);
  // The same for a real-valued preconditioner, in one coefficient each: the sum of the
  // real and imaginary parts of each term, except next to frequency-dependent materials at
  // absorbing boundaries, which use the magnitudes of their terms (see
  // SurfaceTerms::AddRealPreconditionerExtraSystemBdrCoefficients).
  void AddRealPreconditionerExtraSystemBdrCoefficients(double omega,
                                                       MaterialPropertyCoefficient &dfb,
                                                       MaterialPropertyCoefficient &fb,
                                                       MaterialPropertyCoefficient &frb);
  void AddRealPreconditionerExtraSystemBdrCoefficients(std::complex<double> omega,
                                                       MaterialPropertyCoefficient &dfb,
                                                       MaterialPropertyCoefficient &fb,
                                                       MaterialPropertyCoefficient &frb);
  // Quasistatic overloads: stamp the ω → 0 limit of A2(ω), keeping only the boundary terms
  // with a finite, nonzero DC limit
  // (SurfaceTerms::AddStaticExtraSystemBdrMassCoefficients). Boundaries that are singular
  // (second-order farfield) or have no mode (wave ports) at ω = 0 are never evaluated
  // there, so the second-order farfield terms (dfb, frb, fpb) stay empty.
  void AddExtraSystemBdrCoefficients(QuasistaticLimit, MaterialPropertyCoefficient &dfbr,
                                     MaterialPropertyCoefficient &dfbi,
                                     MaterialPropertyCoefficient &fbr,
                                     MaterialPropertyCoefficient &fbi,
                                     MaterialPropertyCoefficient &frbr,
                                     MaterialPropertyCoefficient &frbi,
                                     MaterialPropertyCoefficient *fpbr,
                                     MaterialPropertyCoefficient *fpbi);
  void AddRealPreconditionerExtraSystemBdrCoefficients(QuasistaticLimit,
                                                       MaterialPropertyCoefficient &dfb,
                                                       MaterialPropertyCoefficient &fb,
                                                       MaterialPropertyCoefficient &frb);
  void AddRealPeriodicCoefficients(double coeff, MaterialPropertyCoefficient &f);
  void AddImagPeriodicCoefficients(double coeff, MaterialPropertyCoefficient &f);
  // Floquet terms of second-order farfield boundaries, with a frequency dependent Floquet
  // wave vector: rotated boundary mass (frb) and mixed boundary curl (fpb) coefficients.
  void AddDampingPeriodicBdrCoefficients(double coeff, MaterialPropertyCoefficient &frb);
  void AddStiffnessPeriodicBdrCoefficients(double coeff, MaterialPropertyCoefficient &fpb);

  void SetUpFrequencyDependentPermittivityMassOperators();
  std::unique_ptr<Operator>
  BuildFrequencyDependentPermittivityA2Operator(std::unique_ptr<Operator> &&base,
                                                const std::vector<double> &coeff) const;
  void AddFrequencyDependentPermittivityA2Coefficient(std::size_t material_idx,
                                                      double coeff,
                                                      MaterialPropertyCoefficient &f) const;
  void GetFrequencyDependentPermittivityA2Coefficients(std::complex<double> omega,
                                                       std::vector<double> &real,
                                                       std::vector<double> &imag,
                                                       bool include_poles = true) const;
  void AssembleFrequencyDependentPermittivityA2Operators(
      std::complex<double> omega, const MaterialPropertyCoefficient &dfbr,
      const MaterialPropertyCoefficient &dfbi, const MaterialPropertyCoefficient &fbr,
      const MaterialPropertyCoefficient &fbi, const MaterialPropertyCoefficient &frbr,
      const MaterialPropertyCoefficient &frbi, const MaterialPropertyCoefficient &fpbr,
      const MaterialPropertyCoefficient &fpbi, std::unique_ptr<Operator> &ar,
      std::unique_ptr<Operator> &ai, bool include_poles = true);
  // Preconditioner coefficients for the volume A2 terms. With pc_mat_shifted, the
  // mass-like real part is shifted like the ε∞ mass.
  void
  AddFrequencyDependentPermittivityA2Coefficients(std::complex<double> omega,
                                                  MaterialPropertyCoefficient &fr,
                                                  MaterialPropertyCoefficient &fi) const;
  void
  AddFrequencyDependentPermittivityA2Coefficients(std::complex<double> omega,
                                                  MaterialPropertyCoefficient &f) const;
  // The volume A2 terms vanish in the quasistatic limit: the pole terms r s²/(s − p) of
  // the nonzero poles and the Djordjevic-Sarkar terms tend to zero as s → 0, and the exact
  // zero poles are conductivity, which vanishes with the damping term. No coefficients.
  void AddFrequencyDependentPermittivityA2Coefficients(QuasistaticLimit,
                                                       MaterialPropertyCoefficient &,
                                                       MaterialPropertyCoefficient &) const
  {
  }
  void AddFrequencyDependentPermittivityA2Coefficients(QuasistaticLimit,
                                                       MaterialPropertyCoefficient &) const
  {
  }

  // Helper functions for excitation vector assembly. The first adds the real part of the
  // frequency independent excitation to RHS1r, and its imaginary part (nonzero for a
  // lumped port with a complex excitation weight) to RHS1i, which must be provided unless
  // the excitation is real. Lumped port excitations carry unit time-averaged incident
  // power in the time-harmonic RHS and unit instantaneous power in the time domain one,
  // times the squared amplitude of the excitation weight (see LumpedPortOperator::
  // AddExcitationBdrCoefficients). Impressed current sources carry unit current.
  bool AddExcitationVector1Internal(int excitation_idx, Vector &RHS1r, Vector *RHS1i,
                                    bool time_harmonic);
  bool AddExcitationVector2Internal(int excitation_idx, double omega, ComplexVector &RHS);

  // Print a summary of the PML regions.
  void PrintPML(const Units &units) const;

  // Helper functions to build the preconditioner matrix. The type of a3 selects the
  // frequency-dependent (A2) stamping path: double dispatches to the real-ω overload of
  // AddExtraSystemBdrCoefficients (driven/boundary-mode: Floquet term included, cached
  // wave-port Initialize), std::complex to the complex-ω overload (eigenmode nonlinear
  // solve: exact analytic continuation, uncached wave-port EVP), and QuasistaticLimit to
  // the ω → 0 limit (quasistatic anchor solves, without PML regions). Frequency-dependent
  // PML terms are analytic in ω and evaluated at a3 for a real or complex ω.
  // For the complex-valued preconditioner, pml_block optionally returns the operator of the
  // PML subdomain correction at the finest level: the PML and boundary terms only, which
  // are the terms of the rows and columns of the PML true DOFs not shared with elements
  // outside of the PML regions (see GetPMLTrueDofs).
  template <typename A3Type>
  void AssemblePreconditioner(std::complex<double> a0, std::complex<double> a1,
                              std::complex<double> a2, A3Type a3,
                              std::vector<std::unique_ptr<Operator>> &br_vec,
                              std::vector<std::unique_ptr<Operator>> &br_aux_vec,
                              std::vector<std::unique_ptr<Operator>> &bi_vec,
                              std::vector<std::unique_ptr<Operator>> &bi_aux_vec,
                              std::unique_ptr<ComplexOperator> *pml_block = nullptr);
  template <typename A3Type>
  void AssemblePreconditioner(std::complex<double> a0, std::complex<double> a1,
                              std::complex<double> a2, A3Type a3,
                              std::vector<std::unique_ptr<Operator>> &br_vec,
                              std::vector<std::unique_ptr<Operator>> &br_aux_vec);
  void AssemblePreconditioner(double a0, double a1, double a2, double a3,
                              std::vector<std::unique_ptr<Operator>> &br_vec,
                              std::vector<std::unique_ptr<Operator>> &br_aux_vec);

public:
  SpaceOperator(const config::SolverData &solver, const config::DomainData &domains,
                const config::BoundaryData &boundaries, ProblemType problem_type,
                const Units &units, const std::vector<std::unique_ptr<Mesh>> &mesh);
  // With an environment, the operators are those of the region of a driven substructuring
  // against it: assembled on the region's elements, with the DOFs of the environment that
  // the region pins (EnvironmentOperator::PinnedTrueDofs) eliminated alongside the PEC ones
  // (see GetEliminatedTrueDofs), and with its terms on Γ in the extra system operator, the
  // preconditioner matrix (its single level, for a sparse direct solver) and the
  // excitations. The environment must outlive the operators.
  SpaceOperator(const IoData &iodata, const std::vector<std::unique_ptr<Mesh>> &mesh,
                EnvironmentOperator *env = nullptr);

  // The domains to which the stiffness, damping, mass, extra system and preconditioner
  // matrices are restricted while an AssemblyDomains::Restriction is in scope. The
  // matrix-free wave-port and Floquet terms of GetExtraSystemOperator are not restricted.
  AssemblyDomains &GetAssemblyDomains() { return assembly_domains; }

  EnvironmentOperator *GetEnvironment() const { return environment; }

  // Return list of all PEC boundary true dofs for all finite element space levels.
  const std::vector<mfem::Array<int>> &GetNDDbcTDofLists() const
  {
    return nd_dbc_tdof_lists;
  }
  const std::vector<mfem::Array<int>> &GetH1DbcTDofLists() const
  {
    return h1_dbc_tdof_lists;
  }

  // The true DOFs the operators eliminate as essential: the PEC ones (on the finest level)
  // and, for the region of a driven substructuring, the DOFs of its environment that it
  // pins.
  const mfem::Array<int> &GetEliminatedTrueDofs() const
  {
    return environment ? region_eliminated : nd_dbc_tdof_lists.back();
  }

  // Returns lists of all boundary condition true dofs, PEC included, for the auxiliary
  // H1 space hierarchy. These are all boundaries with terms in the stiffness, damping or
  // frequency-dependent matrices, used for nullspace corrections: these terms vanish on the
  // gradients of potentials which are zero on them. The boundary terms of the mass matrix
  // are those of GetMassBdrCoefficient.
  const std::vector<mfem::Array<int>> &GetAuxBdrTDofLists() const
  {
    return aux_bdr_tdof_lists;
  }

  // The coefficient of the boundary terms of the mass matrix: the capacitances of lumped
  // ports and impedance boundaries.
  MaterialPropertyCoefficient GetMassBdrCoefficient();

  // Return material operator for postprocessing.
  const MaterialOperator &GetMaterialOp() const { return mat_op; }

  // Whether the stiffness matrix K is complex symmetric. It is not with a Floquet wave
  // vector which does not depend on frequency, which adds the Hermitian domain Floquet
  // terms, nor with one which does and a second-order absorbing boundary, which adds its
  // antisymmetric mixed boundary curl terms.
  bool HasSymmetricStiffnessMatrix() const;

  // Access to underlying BC operator objects for postprocessing.
  auto &GetLumpedPortOp() { return lumped_port_op; }
  auto &GetWavePortOp() { return wave_port_op; }
  auto &GetFloquetPortOp() { return floquet_port_op; }
  auto &GetSurfaceCurrentOp() { return surf_j_op; }
  const auto &GetLumpedPortOp() const { return lumped_port_op; }
  const auto &GetWavePortOp() const { return wave_port_op; }
  const auto &GetFloquetPortOp() const { return floquet_port_op; }
  const auto &GetSurfaceCurrentOp() const { return surf_j_op; }
  const auto &GetSurfaceTerms() const { return surface_terms; }

  // Get the full frequency-dependent operator A2(ω) + F(ω), where A2 is the assembled
  // sparse domain/boundary operator and F is the low-rank Floquet DtN correction. The
  // returned operator can be passed directly to GetSystemMatrix as the A2 argument. If no
  // frequency-dependent terms exist, returns nullptr.
  std::unique_ptr<ComplexOperator>
  GetExtraSystemOperator(double omega, Operator::DiagonalPolicy diag_policy);

  // Complex-ω overload for the eigenmode nonlinear solve: the sparse local wave-port mass
  // i·k_n(ω)·M plus the matrix-free modal correction W, both from the port modes solved at
  // ω (WavePortOperator::EvaluateComplex). An error on every rank if a port mode did not
  // converge. No Floquet DtN term.
  std::unique_ptr<ComplexOperator>
  GetExtraSystemOperator(std::complex<double> omega, Operator::DiagonalPolicy diag_policy);

  // As above, for an optional evaluation where a wave port mode may not converge at ω: then
  // available is false, with the port and its counts, and there is no operator. Otherwise
  // A2 is the operator above (null if there are no terms).
  struct ExtraSystemOperatorResult
  {
    bool available = true;
    int port_idx = -1, num_converged = 0, requested = 0;
    std::unique_ptr<ComplexOperator> A2;
  };
  ExtraSystemOperatorResult TryGetExtraSystemOperator(std::complex<double> omega,
                                                      Operator::DiagonalPolicy diag_policy);

  // Get the full modal n×H vector of a wave port at ω on the finest ND space.
  std::unique_ptr<ComplexVector> GetWavePortModeVector(int port_idx, double omega);

  // Circuit-synthesis form of the wave-port modal correction W (see
  // WavePortOperator::GetModalCorrectionSynthesisPorts / SampleModalCorrectionVectors),
  // forwarded on the finest ND space.
  std::vector<int> GetModalCorrectionSynthesisPorts(double omega_ref);
  WavePortOperator::ModalCorrectionSample
  SampleModalCorrectionVectors(int port_idx, std::complex<double> omega);

  const auto &GetPortExcitations() const { return port_excitation_helper; }

  // Return the parallel finite element space objects.
  auto &GetNDSpaces() { return nd_fespaces; }
  const auto &GetNDSpaces() const { return nd_fespaces; }
  auto &GetNDSpace() { return nd_fespaces.GetFinestFESpace(); }
  const auto &GetNDSpace() const { return nd_fespaces.GetFinestFESpace(); }
  auto &GetH1Spaces() { return h1_fespaces; }
  const auto &GetH1Spaces() const { return h1_fespaces; }
  auto &GetH1Space() { return h1_fespaces.GetFinestFESpace(); }
  const auto &GetH1Space() const { return h1_fespaces.GetFinestFESpace(); }
  auto &GetRTSpaces() { return rt_fespaces; }
  const auto &GetRTSpaces() const { return rt_fespaces; }
  auto &GetRTSpace() { return rt_fespaces.GetFinestFESpace(); }
  const auto &GetRTSpace() const { return rt_fespaces.GetFinestFESpace(); }

  // Access the underlying mesh object.
  const auto &GetMesh() const { return GetNDSpace().GetMesh(); }

  // Return the number of true (conforming) dofs on the finest ND space.
  auto GlobalTrueVSize() const { return GetNDSpace().GlobalTrueVSize(); }

  // Construct any part of the frequency-dependent complex linear system matrix:
  //                     A = K + iω C - ω² (Mr + i Mi) + A2(ω).
  // For time domain problems, any one of K, C, or M = Mr can be constructed. The argument
  // ω is required only for the constructing the "extra" matrix A2(ω).
  template <OperatorType OperType>
  std::unique_ptr<OperType> GetStiffnessMatrix(Operator::DiagonalPolicy diag_policy);
  template <OperatorType OperType>
  std::unique_ptr<OperType> GetDampingMatrix(Operator::DiagonalPolicy diag_policy);
  template <OperatorType OperType>
  std::unique_ptr<OperType> GetMassMatrix(Operator::DiagonalPolicy diag_policy);
  // The frequency-dependent part A2(ω) of the system matrix, or null when there is none.
  // With frequency-dependent material permittivity the result is never null, even at a
  // frequency where that contribution cancels, so callers can select the nonlinear or
  // per-frequency path from the returned operator alone.
  template <OperatorType OperType>
  std::unique_ptr<OperType> GetExtraSystemMatrix(double omega,
                                                 Operator::DiagonalPolicy diag_policy);

  // As GetExtraSystemMatrix, but optionally excluding the wave-port or frequency-dependent
  // PML contributions. Used by the reduced-order model to apply the wave-port term
  // separately via per-port factored operators while keeping the slow path for any
  // remaining ω-dependent BCs (e.g. second-order farfield, surface conductivity), and to
  // project the PML terms separately (see GetExtraSystemPMLMatrix).
  template <OperatorType OperType>
  std::unique_ptr<OperType>
  GetExtraSystemMatrix(double omega, Operator::DiagonalPolicy diag_policy,
                       bool include_wave_ports, bool include_pml = true);

  // Complex-ω overload for the eigenmode nonlinear solve: assembles A2(λ) with all
  // frequency-dependent domain and boundary terms (including material permittivity models,
  // frequency-dependent PML regions, 2nd-order ABC, surface conductivity, rational
  // impedance, and numeric wave ports) evaluated at the genuinely complex frequency
  // (ω = -i·λ). Always a ComplexOperator (these terms acquire a real-slot contribution
  // at complex ω). For real ω this matches GetExtraSystemMatrix<ComplexOperator>(double)
  // up to the Floquet port term. Without the permittivity poles, the pole terms of the
  // materials (MaterialOperator::GetPermittivityPoleTerms, which the linearized
  // eigensolvers take exactly, EigenvalueSolver::AddPoleTerms) are left out; the
  // Djordjevic-Sarkar and boundary terms are kept. Without the PML, the
  // frequency-dependent PML terms are left out (see GetExtraSystemPMLMatrix and
  // GetFrozenPMLMatrices).
  std::unique_ptr<ComplexOperator>
  GetExtraSystemMatrix(std::complex<double> omega, Operator::DiagonalPolicy diag_policy,
                       bool include_permittivity_poles = true, bool include_pml = true);

  // Construct the matrices {K_pml, C_pml, M_pml} of the frequency-dependent PML terms of
  // A2(λ) ≈ K_pml + λ C_pml + λ² M_pml with the PML stretch frozen at the real frequency
  // omega: the corresponding terms of the system matrix for a static PML with reference
  // frequency omega, exact at λ = iω. This is the approximation of the PML terms used for
  // the polynomial seed eigenvalue problem of the hybrid nonlinear eigensolver. Absent
  // terms are returned as null.
  std::array<std::unique_ptr<ComplexOperator>, 3>
  GetFrozenPMLMatrices(double omega, Operator::DiagonalPolicy diag_policy);

  // Construct the frequency-dependent PML terms of A2(ω) only, at the (possibly complex)
  // frequency ω. Returns null if there are no frequency-dependent PML regions.
  std::unique_ptr<ComplexOperator>
  GetExtraSystemPMLMatrix(std::complex<double> omega, Operator::DiagonalPolicy diag_policy);

  // Whether the complex-ω A2(ω) has frequency-dependent boundary terms, without assembling
  // them.
  bool HasExtraSystemBdrTerms() const;

  // Quasistatic overload: the ω → 0 limit of A2(ω), for the screened quasistatic
  // (inductive-limit) anchor solves of circuit synthesis. The static system stiffness is
  // then K + A2(QuasistaticLimit). Only boundaries with a finite, nonzero DC term
  // contribute (an inductive rational surface impedance, Zs(s) ~ s·L as s → 0), with the
  // capacitive terms of the rational surface impedances and the finite conductivity terms
  // at the screening frequency; returns null when there are none. See
  // AddExtraSystemBdrCoefficients(QuasistaticLimit, ...).
  std::unique_ptr<ComplexOperator>
  GetExtraSystemMatrix(QuasistaticLimit, Operator::DiagonalPolicy diag_policy);

  // Construct the ω-independent boundary mass matrix M_{μ⁻¹,p} for a single wave port,
  // returned with PEC essential DoF rows handled by `diag_policy`. The full wave-port
  // contribution to the system matrix at frequency ω is `i·k_{n,p}(ω)·M_{μ⁻¹,p}` with
  // `k_{n,p}` from `GetWavePortOp().GetWavePortKn(port_idx, ω)`. The unit mass is returned
  // for active and inactive ports so synthesis can normalize an unloaded port node; callers
  // decide whether to stamp the physical termination. Returns a null pointer if the port
  // boundary contributes no DoFs on any rank (the check is collective, so the null contract
  // is rank-uniform).
  template <OperatorType OperType>
  std::unique_ptr<OperType>
  GetWavePortBoundaryMassMatrix(int port_idx, Operator::DiagonalPolicy diag_policy);

  // Construct the ω-independent boundary curl-curl matrix M_ff for the 2nd-order farfield
  // (absorbing) BC, with unit scale; M_ff includes the negative sign of β (the term is
  // β·B = i·(0.5/ω)·M_ff with β = 1/(2iω) and the boundary curl-curl form B of
  // FarfieldBoundaryOperator::AddCurlCurlBdrCoefficients, so M_ff = -B). With a Floquet
  // wave vector which does not depend on frequency, M_ff is complex (Hermitian). By default
  // stored as is, with the curl-curl term on the real slot (so a caller scales it by an
  // arbitrary complex coefficient): the full A2 contribution at frequency ω is
  // `i·(0.5/ω)·M_ff` (real-ω stamping) or `-0.5/λ·M_ff` (complex-λ analytic continuation).
  // Used by the NLEPS HYBRID frozen-ABC seed strategy. Set `imag_slot=true` to instead
  // store i·M_ff, with the curl-curl term on the imaginary slot, matching the wave-port
  // boundary-mass convention (i·f(ω)·M with the i baked in) so it can be folded into
  // circuit synthesis uniformly with wave ports. Returns null if the farfield BC order < 2
  // or contributes no DoFs on any rank (the check is collective, so the null contract is
  // rank-uniform).
  template <OperatorType OperType>
  std::unique_ptr<OperType>
  GetFarfieldBoundaryCurlCurlMatrix(Operator::DiagonalPolicy diag_policy,
                                    bool imag_slot = false);

  // Construct the ω-independent boundary mass matrix M_i of the frequency-dependent
  // boundary mass term i of SurfaceTerms (finite conductivity groups, then rational
  // impedance boundaries, then absorbing boundaries next to frequency-dependent materials;
  // see SurfaceTerms::GetNumExtraSystemBdrMassTerms), with unit coefficient, stored on the
  // real slot: the contribution of the term to A2 at ω is
  // `GetSurfaceTerms().GetExtraSystemBdrMassTermScale(i, ω)·M_i`, and a caller scales this
  // matrix by the appropriate complex coefficient. Set `imag_slot=true` to instead store
  // i·M_i, matching the wave-port boundary-mass convention (i·f(ω)·M with the i baked in,
  // f(ω) = scale(ω)/i) so it can be folded into circuit synthesis uniformly with wave
  // ports. Returns a null pointer if the term contributes no DoFs on any rank (the check
  // is collective, so the null contract is rank-uniform). Used by the adaptive sweep, its
  // circuit synthesis, and the NLEPS HYBRID fit-or-freeze seed strategy.
  template <OperatorType OperType>
  std::unique_ptr<OperType>
  GetExtraSystemBdrMassTermMatrix(int i, Operator::DiagonalPolicy diag_policy,
                                  bool imag_slot = false);

  // The ω-independent second-order curl-curl matrix of the absorbing boundaries next to
  // frequency-dependent material k of the farfield operator, with the high-frequency
  // permittivity, as i times the signed second-order form (Hermitian with an unscaled
  // Floquet wave vector). Its A2 scalar at ω is (0.5/ω)/r_k(ω). (The first-order damping
  // mass of these boundaries is a frequency-dependent boundary mass term of SurfaceTerms,
  // see GetExtraSystemBdrMassTermMatrix.) The two additional getters below return the
  // scaled Floquet trace forms. Null if they contribute no DoFs on any rank, or if
  // order < 2.
  std::unique_ptr<ComplexOperator>
  GetFarfieldDispersiveCurlCurlMatrix(std::size_t k, Operator::DiagonalPolicy diag_policy);
  // Additional ω-independent forms when k = ω k₀: i times the rotated trace and the
  // real antisymmetric mixed curl. Their A2 scalars are ω/r_k(ω) and 1/r_k(ω). Null
  // without frequency-scaled Floquet periodicity, second-order ABC, or global support.
  std::unique_ptr<ComplexOperator>
  GetFarfieldDispersiveDampingFloquetMatrix(std::size_t k,
                                            Operator::DiagonalPolicy diag_policy);
  std::unique_ptr<ComplexOperator>
  GetFarfieldDispersiveStiffnessFloquetMatrix(std::size_t k,
                                              Operator::DiagonalPolicy diag_policy);

  // The terms g(λ)·M of A2(λ), λ = iω, of the second-order absorbing boundaries, which have
  // a pole at λ = 0: g(λ) = -0.5/λ on the real slot for the boundaries next to no
  // frequency-dependent material, and g(λ) = 0.5i/(λ r_k(-iλ)) on the imaginary slot for
  // those next to frequency-dependent material k (see GetFarfieldDispersiveCurlCurlMatrix).
  // With a frequency-scaled Floquet wave vector, the dispersive rotated trace and mixed
  // curl are separate terms with scalars ω/r_k(ω) and 1/r_k(ω). Together these are the
  // whole second-order A2 contribution, and none for a first-order boundary condition.
  // Used by the NLEPS HYBRID seed, whose polynomial pencil cannot represent the pole.
  struct FarfieldPoleTerm
  {
    std::unique_ptr<ComplexOperator> M;
    std::function<std::complex<double>(std::complex<double>)> g;
  };
  std::vector<FarfieldPoleTerm> GetFarfieldPoleTerms(Operator::DiagonalPolicy diag_policy);

  // Construct the ω-independent µ⁻¹ boundary mass for a single Floquet port's Robin BC,
  // placed on the imaginary slot. The full online term is i·γ₀,p(ω)·M_floquet_p with
  // γ₀ the (0,0) specular propagation constant. Returns null if the port contributes no
  // DoFs on any rank (the check is collective, so the null contract is rank-uniform).
  template <OperatorType OperType>
  std::unique_ptr<OperType>
  GetFloquetRobinBoundaryMassMatrix(int port_idx, Operator::DiagonalPolicy diag_policy);

  // Return the ω-independent unit-coefficient volume mass B_m of frequency-dependent
  // permittivity material `material_idx`, placed on the IMAGINARY slot (matching the
  // wave-port convention). The full A2 contribution at frequency ω is g_m(iω)·B_m =
  // f_m(ω)·(i·B_m) with g_m(s) from
  // GetMaterialOp().EvaluateFrequencyDependentPermittivityA2(material_idx, s) and
  // f_m(ω) = g_m(iω)/i. The returned operator borrows the B_m cached by this SpaceOperator
  // (no assembly), so it must not outlive it. Returns null if the material has no nonlinear
  // term or no support on any rank (rank-uniform). Used by the PROM factored online phase.
  std::unique_ptr<ComplexOperator>
  GetFrequencyDependentPermittivityMassMatrix(std::size_t material_idx,
                                              Operator::DiagonalPolicy diag_policy) const;

  // The same cached unit mass B_m on the local (L-vector) space, without essential boundary
  // conditions, for the domain energy postprocessing. Null as above, and owned by this
  // SpaceOperator.
  const Operator *
  GetFrequencyDependentPermittivityLocalMassMatrix(std::size_t material_idx) const
  {
    const auto &B = frequency_dependent_permittivity_mass.at(material_idx);
    return B ? &B->LocalOperator() : nullptr;
  }

  // Construct the complete frequency or time domain system matrix using the provided
  // stiffness, damping, mass, and extra matrices:
  //                     A = a0 K + a1 C + a2 (Mr + i Mi) + A2.
  // A2 may be a sparse ComplexParOperator or an abstract ComplexOperator (e.g., a sum of
  // sparse and low-rank terms from GetExtraSystemOperator). The returned operator does not
  // inherit ownership of any of the inputs.
  template <typename OperType, typename ScalarType>
  std::unique_ptr<OperType>
  GetSystemMatrix(ScalarType a0, ScalarType a1, ScalarType a2, const OperType *K,
                  const OperType *C, const OperType *M, const OperType *A2 = nullptr);

  // Construct the real, SPD matrix for weighted L2 or H(curl) inner products:
  //                           B = a0 Kr + a2 Mr .
  // It is assumed that the inputs have been constructed using previous calls to
  // GetSystemMatrix() and the returned operator does not inherit ownership of any of them.
  // If K or M have eliminated boundary conditions, they are not eliminated from the
  // returned operator. With PML regions, the matrix is instead assembled using the PML
  // material tensors of the magnitudes of the stretch factors (with a frequency-dependent
  // stretch evaluated at omega, if positive).
  std::unique_ptr<Operator> GetInnerProductMatrix(double a0, double a2,
                                                  const ComplexOperator *K,
                                                  const ComplexOperator *M,
                                                  double omega = 0.0);

  // Construct the matrix for frequency or time domain linear system preconditioning. If it
  // is real-valued (Mr > 0, Mi < 0, |Mr + Mi| is done on the material property coefficient,
  // not the matrix entries themselves):
  //             B = a0 K + a1 C -/+ a2 |Mr + Mi| + A2r(a3) + A2i(a3).
  // The a3 type is an explicit caller choice of the A2 stamping path, independent of the
  // a3 value: double selects the real-ω path (driven/boundary-mode: Floquet term
  // included, cached wave-port EVP), std::complex<double> the complex-ω analytic
  // continuation (eigenmode nonlinear solve: no Floquet term, uncached wave-port EVP), and
  // QuasistaticLimit the ω → 0 limit (quasistatic anchor solves). The choice cannot be
  // inferred from Im(a3) == 0 because the HYBRID eigenmode seed needs the complex stamping
  // at real frequencies. For the region of a driven substructuring, at a real ω = a3, its
  // single level is a RegionPreconditionerMatrix.
  template <typename OperType, typename ScalarType, typename A3Type>
  std::unique_ptr<OperType> GetPreconditionerMatrix(ScalarType a0, ScalarType a1,
                                                    ScalarType a2, A3Type a3);

  // The driven system operator A = K + iω C - ω² (Mr + i Mi) + A2(ω), with
  // A2(ω) = GetExtraSystemOperator(ω), applied through the finest level of
  // P = GetPreconditionerMatrix<ComplexOperator>(1, iω, -ω², ω), which assembles the same
  // terms, plus the matrix-free terms of A2. It refers to P, which must outlive it. Returns
  // nullptr, at every ω, when the finest level can be a different matrix (real-valued or
  // shifted) or is the assembled coarse matrix (a single level). Then use GetSystemMatrix.
  std::unique_ptr<ComplexOperator> GetSystemOperator(double omega,
                                                     const ComplexOperator &P);

  // Construct and return the discrete curl or gradient matrices.
  const Operator &GetGradMatrix() const
  {
    return GetNDSpace().GetDiscreteInterpolator(GetH1Space());
  }
  const Operator &GetCurlMatrix() const
  {
    // In 2D, curl maps H(curl) → L2 (scalar), not H(curl) → H(div).
    if (l2_curl_fespaces)
    {
      return l2_curl_fespaces->GetFinestFESpace().GetDiscreteInterpolator(GetNDSpace());
    }
    return GetRTSpace().GetDiscreteInterpolator(GetNDSpace());
  }
  // Return the FE space used for B = curl E (RT for 3D, L2 for 2D).
  auto &GetCurlSpace()
  {
    return l2_curl_fespaces ? l2_curl_fespaces->GetFinestFESpace() : GetRTSpace();
  }
  const auto &GetCurlSpace() const
  {
    return l2_curl_fespaces ? l2_curl_fespaces->GetFinestFESpace() : GetRTSpace();
  }
  FiniteElementSpaceHierarchy &GetCurlSpaces()
  {
    return l2_curl_fespaces ? *l2_curl_fespaces : GetRTSpaces();
  }
  const FiniteElementSpaceHierarchy &GetCurlSpaces() const
  {
    return l2_curl_fespaces ? *l2_curl_fespaces : GetRTSpaces();
  }

  // Assemble the right-hand side source term vector for an incident field or current source
  // applied on specified excited boundaries. The return value indicates whether or not the
  // excitation is nonzero (and thus is true most of the time). The lumped port incident
  // fields include the complex excitation weight of each port; the real (time domain)
  // version requires the weights to be real.
  bool GetExcitationVector(int excitation_idx, Vector &RHS);
  bool GetExcitationVector(int excitation_idx, double omega, ComplexVector &RHS);

  // Add the total-field/scattered-field right-hand side of an incident plane wave with the
  // given excitation index, if any, for the system operator A at the frequency omega.
  bool AddPlaneWaveExcitationVector(int excitation_idx, double omega,
                                    const ComplexOperator &A, ComplexVector &RHS);
  const auto &GetPlaneWaveOp() const { return plane_wave_op; }

  // Separate out RHS vector as RHS = iω RHS1 + RHS2(ω). RHS1 does not depend on frequency,
  // and is complex when a lumped port has a complex excitation weight. The return value
  // indicates whether or not the excitation is nonzero (and thus is true most of the time).
  bool GetExcitationVector1(int excitation_idx, ComplexVector &RHS1);
  bool GetExcitationVector2(int excitation_idx, double omega, ComplexVector &RHS2);

  // Fill vector corresponding to the tangential electric field E_t on a lumped port, with
  // overall normalization such that the reference impedance \vert Z_R \vert = 1 in internal
  // units.
  void GetLumpedPortExcitationVectorPrimaryEt(int port_idx, ComplexVector &Et_primary);

  // Fill vector corresponding to the tangential field H_t x n on a lumped port, with
  // overall normalization such that the reference impedance \vert Z_R \vert = 1 in internal
  // units. This is locally in the same direction as E_t, but because of lumped ports can
  // have multiple attributes ports with different surface impedances, they are not just
  // proportional to each other.
  void GetLumpedPortExcitationVectorPrimaryHtcn(int port_idx, ComplexVector &Htcn_primary);

  // Fill vector corresponding to the tangential modal electric field E_t at a wave port,
  // evaluated at the reference frequency `omega_ref`. Used by the synthesis code path to
  // seed the basis with a port mode (analogous to GetLumpedPortExcitationVectorPrimaryEt
  // for lumped ports). Triggers the cross-section EVP for this port if it has not
  // already been initialised at the requested frequency.
  void GetWavePortFieldVectorPrimaryEt(int port_idx, double omega_ref,
                                       ComplexVector &Et_primary);

  // Construct a constant or randomly initialized vector which satisfies the PEC essential
  // boundary conditions.
  void GetRandomInitialVector(ComplexVector &v, int seed = 0);
  void GetConstantInitialVector(ComplexVector &v);

  // Get the associated MPI communicator.
  MPI_Comm GetComm() const { return GetNDSpace().GetComm(); }
};

}  // namespace palace

#endif  // PALACE_MODELS_SPACE_OPERATOR_HPP
