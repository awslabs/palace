// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_ROM_OPERATOR_HPP
#define PALACE_MODELS_ROM_OPERATOR_HPP

#include <array>
#include <complex>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include <Eigen/Dense>
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/vector.hpp"
#include "models/surfaceterms.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/filesystem.hpp"
#include "utils/units.hpp"

namespace palace
{

class IoData;
class SpaceOperator;
struct FloquetOrder;

// Helper classs to define inner product used in the PROM when doing circuit synthesis. The
// weight matrix is the simple domain mass matrix of the space with the tdof of the port
// zeroed out (using the diag policy materials) and replaced by the boundary port matrix.
//
// This 'hybrid' approach is different from the conventional mass matrix $M_{ab} = (v,
// w)_{\Omega} + \sum_i (v, w)_{\Gamma_i}$ where the tdof of the port contributed both to
// the domain $\Omega$ overlap and the port overlap $\Gamma_i$. Our method basically the
// tdof on the ports fully with $\Gamma_i$. This ensures correct orthogonality of PROM basis
// with the boundary form used when calculating the system response matrix (S-Matrix).
//
// The ParSumOperator defined in linalg/rap.hpp can only have a single diag policy so we
// can't use that approach here.
struct HybridBulkBoundaryOperator
{
  // Need this since SetEssentialTrueDofs makes pointer to these values, even though it
  // looks like it is passing by references.
  mfem::Array<int> port_tdof_list;

  std::unique_ptr<ParOperator> W_inner_product_weight_bulk = {};
  std::unique_ptr<ParOperator> W_inner_product_weight_port = {};

  void validate_operators_zero_bulk_tdof()
  {
    // We don't need to zero of PEC in the actual model, since vectors entering inner
    // product should already have the PEC contribution removed.
    MFEM_VERIFY(W_inner_product_weight_port,
                "Port weight operator must be constructed before validation!");
    if (W_inner_product_weight_bulk)
    {
      W_inner_product_weight_bulk->SetEssentialTrueDofs(port_tdof_list,
                                                        Operator::DIAG_ZERO);
      MFEM_VERIFY((W_inner_product_weight_bulk->NumCols() ==
                   W_inner_product_weight_port->NumCols()) &&
                      (W_inner_product_weight_bulk->NumRows() ==
                       W_inner_product_weight_port->NumRows()),
                  "Mismatch sizes of inner product matrices!");
    }
  }

  HybridBulkBoundaryOperator(const SpaceOperator &space_op,
                             DomainOrthogonalizationWeight domain_orthog_type);

  HybridBulkBoundaryOperator(mfem::Array<int> &&port_tdof_list_,
                             std::unique_ptr<ParOperator> &&W_inner_product_weight_bulk_,
                             std::unique_ptr<ParOperator> &&W_inner_product_weight_port_)
    : port_tdof_list{std::move(port_tdof_list_)},
      W_inner_product_weight_bulk{std::move(W_inner_product_weight_bulk_)},
      W_inner_product_weight_port{std::move(W_inner_product_weight_port_)}
  {
    validate_operators_zero_bulk_tdof();
  }

  auto NumCols() const { return W_inner_product_weight_port->NumCols(); }

  auto NumRows() const { return W_inner_product_weight_port->NumRows(); }

  void Mult(const Vector &x, Vector &y) const
  {
    if (W_inner_product_weight_bulk)
    {
      W_inner_product_weight_bulk->Mult(x, y);
      W_inner_product_weight_port->AddMult(x, y);
    }
    else
    {
      // Identify bulk matrix with port tdof removed
      y.Set(1.0, x);
      linalg::SetSubVector(y, port_tdof_list, 0.0);
      W_inner_product_weight_port->AddMult(x, y);
    }
  }

  double InnerProduct(const Vector &x, const Vector &y, Vector &v_workspace) const
  {
    // TODO(future): Optimize to not use mult if InnerProduct is wrapped using our ceed
    // operator machinery.
    v_workspace.SetSize(x.Size());
    v_workspace.UseDevice(x.UseDevice());
    Mult(x, v_workspace);
    return linalg::LocalDot(y, v_workspace);
  }

  double InnerProduct(MPI_Comm comm, const Vector &x, const Vector &y,
                      Vector &v_workspace) const
  {
    auto dot = InnerProduct(x, y, v_workspace);
    Mpi::GlobalSum(1, &dot, comm);
    return dot;
  }
};

// Class for handling minimal-rational interpolation of solutions in frequency space. Used
// as an error indicator and for selecting the next frequency sample points in PROM
// construction. Each excitation gets a separate MRI, so sample frequencies are not shared.
// The samples are given by their coefficients in an orthonormal basis, which may grow
// between samples (the coefficients of the later basis vectors are zero for the earlier
// samples), and are replicated on every process.
class MinimalRationalInterpolation
{
private:
  // QR decomposition of the snapshot matrix with columns [c; iω c] for the coefficients c
  // of each sample, with rows interleaved so that a new basis vector only adds rows.
  // Minimal rational interpolant (MRI) defined by the vector q of interpolation weights and
  // support points z is used as an error indicator.
  Eigen::MatrixXcd Q, R;
  Eigen::VectorXcd q;
  std::vector<double> z;

public:
  // Add the sample with coefficients c at a frequency which is not a support point yet. A
  // sample whose snapshot is in the span of the previous ones adds the support point, but
  // no direction to the snapshot matrix.
  void AddSolutionSample(double omega, const Eigen::VectorXcd &c);
  // Location of the maximum error in the range of the samples. With a communicator, the
  // search is split over its processes (same result).
  double FindMaxError(MPI_Comm comm = MPI_COMM_NULL) const;

  // As above, without the points in the sorted, disjoint intervals of exclude. The points
  // in candidates are also searched, whether excluded or not.
  double FindMaxError(MPI_Comm comm, const std::vector<std::pair<double, double>> &exclude,
                      const std::vector<double> &candidates) const;

  const auto &GetSamplePoints() const { return z; }
};

// Dense solver for the PROM system A X = B, which is solved redundantly on every process,
// overwriting B with X. LU with partial pivoting is blocked, so it stays cheap at large n
// when all processes factor concurrently, and backward stable unless the pivots grow. It is
// also more accurate than full-pivoting QR near a lossless resonance, where the QR
// truncates the numerical rank and drops the resonant mode. The QR is used, on all
// processes together, when an LU solution is not finite (an exactly singular matrix) or a
// column has a normwise backward error above max(n, 16) ε (pivot growth) or not finite. The
// componentwise backward error, while invariant to scaling, exceeds n ε for LU solutions of
// badly scaled systems without pivot growth. Returns true if the QR was used.
bool SolveReducedSystem(MPI_Comm comm, const Eigen::MatrixXcd &A, Eigen::MatrixXcd &B);

// Projections Vᵀ A V of symmetric operators A onto the real vectors V, replicated on every
// process.
std::vector<Eigen::MatrixXd> ProjectSymmetricOperators(MPI_Comm comm,
                                                       const std::vector<Vector> &V,
                                                       std::span<const Operator *const> A);

// Eigenvalues ω of the quadratic pencil K + iω C - ω² M (no C if C is nullptr), from the
// companion linearization in s = iω.
std::vector<std::complex<double>> QuadraticEigenvalues(const Eigen::MatrixXcd &K,
                                                       const Eigen::MatrixXcd *C,
                                                       const Eigen::MatrixXcd &M);

// Intervals of relative half-width w around the real parts of the poles in [ω_min, ω_max]
// which are narrower than the intervals (half linewidth |Im p| < w |p|) and converged: a
// pole of prev_poles is within tol w |p|. Sorted, with overlapping intervals merged.
std::vector<std::pair<double, double>>
NarrowPoleIntervals(const std::vector<std::complex<double>> &poles,
                    const std::vector<std::complex<double>> &prev_poles, double omega_min,
                    double omega_max, double w, double tol);

// Eigenvalues ω of the quadratic pencil K + iωC − ω²M, as QuadraticEigenvalues, and the
// corresponding right eigenvectors (columns).
std::pair<std::vector<std::complex<double>>, Eigen::MatrixXcd>
QuadraticEigenpairs(const Eigen::MatrixXcd &K, const Eigen::MatrixXcd *C,
                    const Eigen::MatrixXcd &M);

// Indices of the poles in [ω_min, ω_max] with quality factor Q = |p| / (2 |Im p|) below
// max_Q.
std::vector<std::size_t> ResonanceIndices(const std::vector<std::complex<double>> &poles,
                                          double omega_min, double omega_max, double max_Q);

//
// A class handling projection-based reduced order model (PROM) construction and use for
// adaptive fast frequency sweeps.
//
class RomOperator
{
protected:
  // Reference to HDM discretization (not owned).
  SpaceOperator &space_op;

  // HDM system matrices and excitation:
  // - System matrix is: A(ω) = K + iω C - ω² M + A2(ω) + F(ω).
  // - Excitation / drive: = iω RHS1 + RHS2(ω).
  // - Vector r is internal vector workspace of size RHS
  // - The non-quadratic in ω operators A2(ω), F(ω), and RHS2(ω) are built on the fly.
  // - RHS1 is assembled once per excitation (empty if zero on every process), in the
  //   order of the port excitations, and projected onto the basis as it grows. It is
  //   complex for lumped ports with a complex excitation weight.
  std::unique_ptr<ComplexOperator> K, M, C;
  std::vector<ComplexVector> RHS1;
  std::vector<bool> has_RHS1;  // The same on every process
  ComplexVector r;

  // The sparse frequency-dependent terms of A(ω), each a scalar f(ω) times an
  // ω-independent operator i·M stored with the boundary or volume form M on the imaginary
  // slot, so that the PROM gets f(ω)·Vᵀ(i·M)V without any HDM-size work online and circuit
  // synthesis can fit f(ω) on the sweep band:
  //   - Wave port p: f = kₙ,ₚ(ω) and the µ⁻¹ boundary mass. Inactive ports included in
  //     synthesis are unloaded nodes: kept for their node scaling and reference data, they
  //     do not contribute to A(ω).
  //   - Second-order farfield ABC: f = 0.5/ω, with the negative sign of β inside M (see
  //     SpaceOperator::GetFarfieldBoundaryCurlCurlMatrix).
  //   - The frequency-dependent boundary mass terms of SurfaceTerms, per term i (one per
  //     finite conductivity group, then one per rational impedance boundary, then one for
  //     the absorbing boundaries next to each frequency-dependent material, with
  //     f = ω r_k(ω)): f = scale_i(ω)/i (SurfaceTerms::GetExtraSystemBdrMassTermScale).
  //   - Floquet port Robin BC, per port: f = γ₀,ₚ(ω), the specular (0,0) propagation
  //     constant, complex in a lossy frequency-dependent port medium.
  //   - Frequency-dependent permittivity, per material m: f = g_m(iω)/i with
  //     g_m(s) = s²χ_m(s) for the nonlinear part of its susceptibility, and the unit
  //     volume mass B_m of the material (SpaceOperator::
  //     GetFrequencyDependentPermittivityMassMatrix).
  //   - The second-order terms of the absorbing boundaries next to frequency-dependent
  //     material k of the farfield operator, with r_k(ω) its wave permittivity scale
  //     (FarfieldBoundaryOperator::GetDispersiveScale): the curl-curl form with
  //     f = 0.5/(ω r_k), and with a frequency-scaled Floquet wave vector the rotated trace
  //     with f = ω/r_k and the nonsymmetric mixed curl with f = 1/r_k. The signs and
  //     factors of i are in the forms.
  enum class BoundaryTermKind
  {
    WavePort,
    Farfield,
    SurfaceTerm,
    FloquetPort,
    FarfieldPermittivityCurlCurl,
    FarfieldPermittivityRotatedTrace,
    FarfieldPermittivityMixedCurl,
    Permittivity
  };
  struct BoundaryTerm
  {
    BoundaryTermKind kind;
    int idx;  // Port, term, or material index
    std::unique_ptr<ComplexOperator> op;
    bool symmetric;
    Eigen::MatrixXcd Ar;  // Vᵀ op V
  };
  std::vector<BoundaryTerm> bdr_terms;

  // Return f(ω) of a factored term, zero if it does not contribute to A(ω).
  std::complex<double> GetBoundaryTermCoefficient(const BoundaryTerm &term,
                                                  double omega) const;

  // True iff there are frequency-dependent PML regions. Their terms of A(ω) are not of the
  // factored form of the terms above: they are assembled and projected at each frequency,
  // or evaluated from a rational fit (see ProjectPMLExtraSystem and FitPMLExtraSystem).
  bool has_pml_A2 = false;

  // Port-space evaluation of the wave-port terms of the PROM. The modal correction
  // Wᵣ(ω) = Σ_k g_k(ω) (Vᵀs_k)(Vᵀs_k)ᵀ, the excitation RHS2ᵣ(ω) = −2iω Vᵀs_full, and the
  // S-parameters only need the pairings Vᵀs of the basis with the per-port modal n×H shape
  // vectors. Since s is supported on the port only, Vᵀs is computed from the basis
  // restricted to the port submesh (V_wp, kept on the host and extended as the basis
  // grows) and the port-space mode forms refreshed by WavePortData::Initialize, without
  // any per-frequency assembly and projection of HDM-size vectors. sV_wp_full caches
  // Vᵀs_full of every port at the frequency of the last SolvePROM.
  std::map<int, std::vector<Vector>> V_wp;
  std::size_t V_wp_dim = 0;
  std::map<int, Eigen::VectorXcd> sV_wp_full;

  // Add the wave-port modal correction Wᵣ(ω) to Ar and cache the pairings of the basis
  // with the mode of every wave port at ω.
  void AddWavePortModalCorrection(double omega);

  // Compare Wᵣ(ω) and the pairings with the projections of the assembled n×H vectors of
  // the active ports, which the HDM uses, and warn if they disagree. Run once, at the first
  // frequency where they are not all zero, setting their relative difference.
  void CheckWavePortModePairings(double omega, const Eigen::MatrixXcd &Wr);
  double wp_pairing_error = -1.0;  // Negative until checked

  // Sweep band [ω_min, ω_max] (nondimensional, rad) captured from iodata at construction
  // time. Used to (a) sample kₙ,p(ω) for the synthesis polynomial fit, and (b) define the
  // dense grid over which the fit residual is evaluated.
  std::vector<double> sweep_omega_samples;
  double sweep_omega_min = 0.0;
  double sweep_omega_max = 0.0;
  // The conductor terms of the model, for the errors of the eigenvalue estimates.
  std::vector<config::PermittivityTermData> conductor_terms;
  // Synthesis-side fit configuration derived from AdaptiveTol. The AAA order and SVD rank
  // cutoff are internal guards so users only configure the adaptive sweep tolerance.
  double waveport_synthesis_tol = 0.0;
  // The tolerance of the mode solve of each wave port ("EigenTol"), by port index.
  std::map<int, double> waveport_mode_tol;
  std::size_t waveport_synthesis_order_max = 12;
  double waveport_synthesis_rank_tol = 1.0e-6;

  // HDM linear system solver and preconditioner.
  std::unique_ptr<ComplexKspSolver> ksp;

  // Reuse of the coarse factorization of the preconditioner across HDM solves.
  CoarseReuse coarse_reuse;

  // HDM operators and right-hand side of the most recent SolveHDM, kept so that a second
  // solve at the same frequency (a sample solved again from zero after its certification
  // failed) reuses the assembled operators and the preconditioner setup, and for the
  // refinement of the solution until the sample is added to the PROM (see AddSamplePROM).
  // hdm_A refers to hdm_P and hdm_A2_full, so it is declared last (destroyed first).
  std::unique_ptr<ComplexOperator> hdm_P, hdm_A2_full, hdm_A;
  double hdm_omega = std::numeric_limits<double>::quiet_NaN();
  ComplexVector hdm_b;

  // One step of iterative refinement of the solution u of the last HDM solve: the
  // correction for the true residual b - A u, solved from zero with the same solver to a
  // relative tolerance of 1e-2 (or the linear solver tolerance, if looser), is added to u.
  void RefineHDM(ComplexVector &u);

  // PROM matrices and vectors. Projected matrices are Mr = Vᴴ M V where V is the reduced
  // order basis defined below.
  Eigen::MatrixXcd Kr, Mr, Cr;  // Extend during UpdatePROM as modes are added
  Eigen::MatrixXcd RHS1r;       // Vᴴ RHS1, one column per excitation

  // Projections onto the basis of the Floquet port modes, for the DtN correction
  // F(ω) = Σ_k g_k(ω) v_k v_kᴴ and the excitation of the (0,0) modes (see FloquetPortData).
  // A mode v = Σ_d e_d v_d combines the Cartesian component projections v_d with the
  // polarization e, which rotates with frequency when k_F scales with it, so Vᵀv_d is
  // projected once as the basis grows: three columns per order.
  std::vector<std::pair<int, const FloquetOrder *>> floquet_orders;  // Port, order
  Eigen::MatrixXcd floquet_comp_V;

  // Return Vᵀv of the TE or TM mode of order k at the current frequency.
  Eigen::VectorXcd GetFloquetModeProjection(std::size_t k, bool is_te) const;

  // Incident plane waves (total-field/scattered-field): the excitation is
  // b(ω) = Σ_X c_X(ω) D_X g(ω) for X = K, C, M with c_X = 1, iω, -ω², where
  // D_X = P_O X P_T - P_T X P_O couples the dofs of the closure of the total-field region
  // (P_T) and the others (P_O), and g(ω) is the incident field (see PlaneWaveOperator). The
  // frequency-dependent terms of A(ω) must not couple them. Only the dofs of the layer of
  // elements around the region enter, so Vᵀ D_X g = U_Xᵀ g is evaluated from the rows of
  // U_X = D_Xᵀ V of the local layer true dofs, extended as the basis grows, and the
  // incident field interpolated on the layer only. These depend only on the total-field
  // region, so the plane waves with the same one share them.
  struct PlaneWaveTerm
  {
    std::vector<int> excitations;       // Plane waves (excitation indices) of the term
    const Vector *tf_marker;            // True-dof marker of P_T (not owned)
    mfem::Array<int> tdofs, elements;   // Local layer true dofs and elements
    std::array<Eigen::MatrixXcd, 3> U;  // Rows of U_X on tdofs, for X = K, C, M
  };
  std::vector<PlaneWaveTerm> plane_wave_terms;

  // y = D_Xᵀ x = P_T Xᵀ P_O x - P_O Xᵀ P_T x, or D_X x with transpose false.
  void ApplyPlaneWaveCoupling(const ComplexOperator &X, const Vector &tf_marker,
                              const ComplexVector &x, ComplexVector &y,
                              bool transpose) const;

  // PROM matrix Ar at the frequency of the last SolvePROM, and the reduced solutions of all
  // excitations, one column per excitation.
  Eigen::MatrixXcd Ar, Y;
  bool warned_qr = false;
  std::set<int> warned_modal_reaction;  // Ports

  // Column of an excitation in RHS1, RHS1r, and Y.
  Eigen::Index GetExcitationColumn(int excitation_idx) const;

  // Remove all but the first n basis vectors. UpdatePROM only appends to the basis and to
  // the projections onto it, so the PROM is then that of the first n basis vectors, as if
  // the later ones had never been added. The PROM system is reassembled at the next
  // SolvePROM.
  void TruncatePROM(std::size_t n);

  // PROM reduced-order basis (real-valued).
  std::vector<Vector> V;
  Orthogonalization orthog_type;

  // Weight operator for PROM basis if doing synthesis, in order to have correct
  // orthogonality to port vectors and converge with mesh / order. Default empty, which
  // means the identity weight in the finite element basis.
  std::optional<HybridBulkBoundaryOperator> weight_op_W = {};

  // Label to distinguish port modes from solution projection and to print PROM matrices.
  std::vector<std::string> v_node_label;

  // Upper-triangular matrix R from orthogonalization procedure U = VR. Here U the HDM
  // fields added by `UpdatePROM`.
  Eigen::MatrixXd orth_R;

  // With a weight operator, the Cholesky factor L of the Euclidean Gram matrix of the
  // basis, VᵀV = L Lᵀ, so that ||V c|| = ||Lᵀ c|| for the error estimates. Empty otherwise
  // (V is orthonormal).
  Eigen::MatrixXd gram_L;

  // MRIs: one for each excitation index. Only used to pick new frequency sample point.
  std::map<int, MinimalRationalInterpolation> mri;

  // Number of leading PROM basis rows occupied by lumped port modes. Each lumped port
  // flagged with IncludeInSynthesis contributes exactly one real basis vector, added
  // port-first and in order by AddLumpedPortModesForSynthesis. Ports excluded via
  // IncludeInSynthesis = false contribute nothing. This count is the invariant that the
  // port-port block scaling in CalculateNormalizedPROMMatrices and the basis reservation
  // in the constructor both rely on; iterating to the total port count instead would
  // over-run the per-port scaling vector whenever a port is excluded.
  std::size_t NumSynthesisPortModes() const;

  // Number of wave ports included in synthesis (IncludeInSynthesis = true). Each
  // contributes one port mode at the reference frequency; that mode is generally complex,
  // so AddWavePortModesForSynthesis adds up to two real basis vectors (real + imaginary
  // parts) per included port. Excluded ports add nothing. Used to size the basis
  // reservation so it never exceeds the count actually added.
  std::size_t NumSynthesisWavePortModes() const;

  // Wave-port dispersion synthesis helpers used by CalculateNormalizedPROMMatrices.
  //
  // The chosen regime determines whether k_n,p(omega) is approximated by an order-2
  // polynomial (clean absorption into Kr/Cr/Mr), or by that polynomial plus AAA-fit
  // residual poles.
  enum class WavePortRegime
  {
    Polynomial,
    Augmented
  };

  // Per-pole singular-vector aux block for a single wave port in regime 2. One aux
  // state per (pole, kept singular direction); the augmented pencil stores them as
  // appended rows/columns to Kr/Cr/Mr.
  struct WavePortAuxBlock
  {
    int port_idx = 0;
    // Aux-state label prefix. Empty -> "waveport_<port_idx>" (the wave-port default). Set
    // to e.g. "farfield" or "surfsigma_<g>" for the other frequency-dependent BCs so their
    // aux rows are distinguishable in the emitted matrices.
    std::string label;
    // Signed weights and matching real directions in the symmetric factorization
    // M_proj = Σ_j weights[j] u_j u_jᵀ. The weights are eigenvalues, not unsigned
    // singular values: modal-correction residue matrices are generally indefinite.
    std::vector<double> weights;
    std::vector<Eigen::VectorXd> u_dirs;
    // Complex directions used instead of u_dirs if nonempty, for the Takagi factorization
    // M_proj = Σ_j weights[j] u_j u_jᵀ of a complex symmetric residue matrix (frequency-
    // dependent PML).
    std::vector<Eigen::VectorXcd> u_dirs_c;
    std::vector<std::complex<double>> poles;
    std::vector<std::complex<double>> residues;
    // If true, poles and residues are p_k, r_k in s = iω of r_k s²/(s - p_k) M_proj,
    // realized with frequency-linear couplings (see BuildAugmentedPencil); otherwise they
    // are in ω, as for the fitted boundary terms.
    bool frequency_coupled = false;
  };

  // Result of fitting k_n,p(omega) (or the scalar dispersion f(ω) of another frequency-
  // dependent BC) on the sweep band. Polynomial regime populates {alpha0c, alpha1c,
  // alpha2c}; Augmented regime additionally populates `aux` and folds the AAA constant `d`
  // into `alpha0c`.
  struct WavePortDispersionFit
  {
    int port_idx = 0;
    WavePortRegime regime = WavePortRegime::Polynomial;
    // Complex polynomial coefficients. For a wave port, k_n,p(ω) is complex for a lossy
    // port mode (its imaginary part is the attenuation of the mode), and real up to
    // roundoff for a lossless one.
    std::complex<double> alpha0c = 0.0;
    std::complex<double> alpha1c = 0.0;
    std::complex<double> alpha2c = 0.0;
    std::optional<WavePortAuxBlock> aux;
    double rel_err_polynomial = 0.0;  // residual of α-only fit on dense grid
    double rel_err_augmented = 0.0;   // residual after AAA augmentation (Augmented only)
  };
  // Port-row scaling D of the synthesized matrices over the basis nodes (orth_R(j, j) on
  // the port rows, one elsewhere), as applied by CalculateNormalizedPROMMatrices.
  Eigen::VectorXd GetSynthesisPortScaling() const;

  // Helper function that normalizes PROM matrices so that they correspond to proper
  // admittance matrices on the ports. Also does unit conversion to physical (input) units.
  // Define so that 1.0 on port i corresponds to full (un-normalized solution), so you can
  // use Linv, Rinv, C directly.
  //
  // For wave ports whose order-2 polynomial fit residual exceeds AdaptiveTol, the
  // synthesised matrices are enlarged by auxiliary rows/columns for the AAA residual
  // realization. The returned `aux_labels` is the (possibly empty) list of those
  // new labels in the same order as the rows/columns appended to the matrices (i.e. each
  // matrix has size (V.size() + aux_labels.size())). `wave_port_fits` captures the exact
  // per-port fit used in the emitted matrices so the port-reference table can be evaluated
  // consistently with the L/R/C realization.
  struct NormalizedMatrices
  {
    struct PortLoad
    {
      std::string label;
      std::unique_ptr<Eigen::MatrixXcd> L_inv;
      std::unique_ptr<Eigen::MatrixXcd> R_inv;  // null if no dissipative contribution
      std::unique_ptr<Eigen::MatrixXcd> C;
    };

    std::unique_ptr<Eigen::MatrixXcd> L_inv;
    std::unique_ptr<Eigen::MatrixXcd> R_inv;  // null if no dissipative contribution
    std::unique_ptr<Eigen::MatrixXcd> C;
    std::vector<std::string> aux_labels;
    std::vector<PortLoad> port_loads;
    std::vector<WavePortDispersionFit> wave_port_fits;
  };
  NormalizedMatrices CalculateNormalizedPROMMatrices(const Units &units) const;

  // Print the matched reference admittance used to convert synthesized port admittances to
  // Palace/Kurokawa S-parameters. The L/R/C matrices remain loaded; downstream cascade
  // tools should use the per-port rom-portload-* matrices for matrix-level port-load
  // removal and this table for frequency-domain S-parameter normalization.
  void PrintPortReferenceData(const Units &units, const fs::path &post_dir,
                              const NormalizedMatrices &matrices) const;

  // Rows of the reference admittance of wave port `port_idx` in its load, on the total
  // labels of which the first `num_basis` are those of the basis vectors: its terminal
  // waveport_<index>_re, then its auxiliary states, whose labels start with
  // waveport_<index>_.
  static std::vector<long> WavePortLoadRows(const std::vector<std::string> &labels,
                                            std::size_t num_basis, int port_idx);

  // Reference admittance of a wave port from its load Y(s) = L⁻¹/s + R⁻¹ + s·C: the
  // admittance at the terminal rows[0] with the other basis vectors held at zero, after the
  // elimination of the auxiliary states rows[1:].
  static std::complex<double>
  WavePortReferenceAdmittance(const NormalizedMatrices::PortLoad &load,
                              const std::vector<long> &rows, std::complex<double> s);

  // Sample kₙ,ₚ(ω) on the sweep band, fit a quadratic, run AAA on the residual when
  // augmenting, and pack the result. The dense-grid residual is captured for both
  // regimes for diagnostic logging.
  WavePortDispersionFit FitWavePortDispersion(int port_idx,
                                              const Eigen::MatrixXcd &Mp_r) const;

  // Evaluate the fitted wave-port dispersion model at frequency ω:
  //   kₙ(ω) ≈ α₀ + α₁ω + α₂ω² + Σₖ rₖ / (ω − pₖ)
  // (the AAA pole–residue residual term is present only in the Augmented regime), the same
  // expression the synthesized pencil realizes. This is the single source of truth for
  // evaluating a wave-port WavePortDispersionFit.
  static std::complex<double> EvaluateWavePortKnFit(const WavePortDispersionFit &fit,
                                                    std::complex<double> omega);

  // Generalized scalar-dispersion fit for the other frequency-dependent BCs (the
  // frequency-dependent boundary mass terms of SurfaceTerms). Like FitWavePortDispersion
  // but driven by an arbitrary scalar function f(ω) (for example ω/Z_g(ω) of a surface
  // conductivity group, generally COMPLEX) instead of the wave-port kₙ(ω). The projected
  // boundary mass `Mp_r` is purely imaginary (= i·M_proj) so the assembled contribution is
  // i·f(ω)·M_proj·v. Produces complex α₀/α₁/α₂ and, when augmenting, an aux block with
  // complex residues. `label` is used in the diagnostic print and aux-state labels.
  WavePortDispersionFit
  FitScalarDispersion(const std::string &label, const Eigen::MatrixXcd &Mp_r,
                      const std::function<std::complex<double>(std::complex<double>)> &f,
                      bool allow_augment) const;

  // Exact-split fit for a frequency-dependent boundary mass term with an exact split of
  // its scale (SurfaceTerms::ExactSplit), such as a rational surface impedance boundary:
  // the Robin coefficient g(s) = s·D(s)/N(s) = P(s) + R(s)/N(s) (long division) has a
  // polynomial part P that is exactly representable in the pencil when deg(P) <= 2 (for
  // any passive input; the caller checks), so only the strictly proper remainder R/N is
  // AAA-fit — directly.
  WavePortDispersionFit
  FitExactSplitDispersion(const std::string &label, const Eigen::MatrixXcd &Mp_r,
                          const SurfaceTerms::ExactSplit &split) const;

  // Synthesis of frequency-dependent permittivity material `material_idx`, with `Mp_r` its
  // projected volume mass on the imaginary slot: adds polynomial corrections to the pencil
  // and appends aux blocks. Pole terms are realized exactly, without sampling; a
  // Djordjevic-Sarkar term is fit by poly+AAA (see the definition).
  void AddFrequencyDependentPermittivitySynthesis(
      const std::string &label, const Eigen::MatrixXcd &Mp_r, std::size_t material_idx,
      Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr, Eigen::MatrixXcd &Mr_corr,
      std::vector<WavePortAuxBlock> &aux) const;

  // Synthesis of a frequency-dependent term i·f(ω)·M fit by poly+AAA (FitScalarDispersion),
  // with `Mp_r` its projection on the imaginary slot: adds the polynomial corrections to
  // the pencil, with the polynomial part of a fit with poles on the directions of its poles
  // (KeptDirectionsMass), and appends the aux block. For a frequency-dependent boundary
  // mass term of SurfaceTerms without an exact split (a finite conductivity group, or the
  // absorbing boundaries next to a frequency-dependent material, f = ω r_k(ω)) and for the
  // curl-curl term next to frequency-dependent material k (f = (0.5/ω)/r_k(ω)), whose
  // scalars involve √ε(iω).
  void AddScalarDispersionSynthesis(
      const std::string &label, const Eigen::MatrixXcd &Mp_r,
      const std::function<std::complex<double>(std::complex<double>)> &f,
      Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr, Eigen::MatrixXcd &Mr_corr,
      std::vector<WavePortAuxBlock> &aux) const;

  // Accumulate the polynomial-fit corrections of one frequency-dependent BC (a wave port,
  // or another BC) into the running Kr_corr, Cr_corr, Mr_corr buffers: folds α₀·Mp_r into
  // Kr, -i·α₁·Mp_r into Cr, -α₂·Mp_r into Mr with complex α. With Mp_r = i·M_proj this
  // reproduces i·(α₀+α₁ω+α₂ω²)·M_proj·v in K + iωC - ω²M. Real α (a lossless wave port)
  // fold into Im(Kr), Re(Cr), and Im(Mr).
  static void ApplyComplexPolynomialFitCorrections(
      std::complex<double> alpha0, std::complex<double> alpha1, std::complex<double> alpha2,
      const Eigen::MatrixXcd &Mp_r, Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr,
      Eigen::MatrixXcd &Mr_corr);

  // Build an aux block for one (matrix, pole-residue list) contribution, used by the ABC
  // (analytic single pole at ω=0, residue 0.5), surf-σ, and rational impedance (fitted
  // poles). `label` (required, nonempty) prefixes the aux-state row names in the
  // synthesized matrices. `Mp_r` is the projected purely-imaginary boundary mass; a signed
  // symmetric eigendecomposition of its imaginary part gives the coupling directions
  // exactly, including indefinite modal-correction residue matrices.
  static std::optional<WavePortAuxBlock>
  MakeAuxBlock(std::string label, const Eigen::MatrixXcd &Mp_r,
               const std::vector<std::complex<double>> &poles,
               const std::vector<std::complex<double>> &residues, double rank_tol);
  static Eigen::MatrixXcd KeptDirectionsMass(const WavePortAuxBlock &blk, long n);
  static bool AddAuxBlockDirections(WavePortAuxBlock &blk, const Eigen::MatrixXcd &Mp_r,
                                    double rank_tol);

  // Frequency-dependent PML terms of the PROM, A2ᵣ(ω) = Vᵀ A2_pml(ω) V. They are sampled on
  // the sweep band for the current basis and approximated by
  //               A2ᵣ(ω) ≈ P₀ + ω P₁ + ω² P₂ + Σₖ Rₖ / (ω - pₖ) ,
  // with poles pₖ on the positive imaginary axis (see AddPMLSynthesis), for circuit
  // synthesis and the online phase of the sweep.
  struct PMLSamples
  {
    std::vector<double> w_fit, w_check;
    Eigen::MatrixXcd Y_fit, Y_check;  // Vectorized samples, one row per frequency
    double scale = 0.0;               // Maximum Frobenius norm of the samples
  };
  struct PMLRationalFit
  {
    Eigen::MatrixXcd P0, P1, P2;
    std::vector<std::complex<double>> poles;
    std::vector<Eigen::MatrixXcd> residues;
    double rel_err = 0.0;  // Relative error on the check grid
    Eigen::MatrixXcd Evaluate(double omega) const;
  };
  mutable std::optional<PMLSamples> pml_samples;  // For the current basis
  std::optional<PMLRationalFit> pml_online_fit;
  Eigen::MatrixXcd ProjectPMLExtraSystem(double omega) const;
  const PMLSamples &GetPMLSamples() const;
  std::vector<std::complex<double>> GetPMLPoles(int num_poles) const;
  PMLRationalFit FitPMLExtraSystem(const std::vector<std::complex<double>> &poles) const;

  // Fold the frequency-dependent PML terms into the synthesized pencil: corrections to the
  // reduced K, C, M and auxiliary states for their rational part.
  void AddPMLSynthesis(Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr,
                       Eigen::MatrixXcd &Mr_corr,
                       std::vector<WavePortAuxBlock> &aux_blocks) const;

  // Append aux-state rows/columns for regime-2 wave ports onto an n×n base pencil
  // (Kr_total, Cr_total, Mr_total). Returns the (n+aux)×(n+aux) augmented matrices and
  // appends labels to `aux_labels`. The base matrices are left at size n×n if no aux
  // states are present (no copy).
  struct AugmentedPencil
  {
    Eigen::MatrixXcd Kr;
    Eigen::MatrixXcd Cr;
    Eigen::MatrixXcd Mr;
  };
  static AugmentedPencil
  BuildAugmentedPencil(const Eigen::MatrixXcd &Kr_total, const Eigen::MatrixXcd &Cr_total,
                       const Eigen::MatrixXcd &Mr_total,
                       const std::vector<WavePortAuxBlock> &aux_blocks,
                       std::vector<std::string> &aux_labels);

public:
  RomOperator(const IoData &iodata, SpaceOperator &space_op,
              std::size_t max_size_per_excitation);

  // Return the HDM linear solver.
  const ComplexKspSolver &GetLinearSolver() const { return *ksp; }

  // Return PROM dimension and the reduced solution of an excitation at the frequency of the
  // last SolvePROM.
  auto GetReducedDimension() const { return V.size(); }
  const auto &GetBasis() const { return V; }
  Eigen::VectorXcd GetReducedSolution(int excitation_idx) const
  {
    return Y.col(GetExcitationColumn(excitation_idx));
  }

  // Return the pairing Vᵀs_full of the basis with the mode of a wave port (every port,
  // active or not) at the frequency of the last PROM assembly, or nullptr before the first
  // one.
  const Eigen::VectorXcd *GetWavePortModePairing(int port_idx) const
  {
    const auto it = sV_wp_full.find(port_idx);
    return (it != sV_wp_full.end()) ? &it->second : nullptr;
  }

  // Return set of sampled parameter points for basis construction.
  const auto &GetSamplePoints(int excitation_idx) const
  {
    return mri.at(excitation_idx).GetSamplePoints();
  }

  // Assemble and solve the HDM at the specified frequency. The solve starts from zero, or,
  // with initial_guess, from u. A positive max_rel_correction stops a solve started from u
  // as soon as the correction to u exceeds this fraction of the solution norm (see
  // GmresSolver::SetMaxRelativeCorrection), and is solved to the tighter of the linear
  // solver tolerance and max_rel_correction. Returns whether the solve converged to its
  // tolerance without being stopped. The assembled operators and the preconditioner are
  // reused by the next solve at the same frequency, and are kept, with the right-hand
  // side, for the refinement of the solution until it is added to the PROM with
  // AddSamplePROM.
  bool SolveHDM(int excitation_idx, double omega, ComplexVector &u,
                bool initial_guess = false, double max_rel_correction = 0.0);

  // Release the HDM operators, preconditioner and right-hand side kept by SolveHDM.
  void ReleaseHDMOperators();

  // Add port fields to PROM for circuit synthesis to connect to the outside world. Requires
  // fields that are orthogonal to boundary overlap and primary fields, which requires
  // custom weight matrix in orthogonality — see weight_op_W.
  void AddLumpedPortModesForSynthesis();

  // As above for wave ports. Adds one basis vector per (port, mode) seeded from the
  // cross-section EVP at `omega_ref`. The reference frequency should be inside the
  // sweep band (typically the band centre); the choice rescales the basis vector but
  // does not change correctness. Mode field is generally complex, so up to two basis
  // vectors are added per wave port (real + imaginary parts that survive the
  // orthogonalisation tolerance).
  void AddWavePortModesForSynthesis(double omega_ref);

  // Solve the screened quasistatic system (K₀ + ν²M) x = b_p for each anchor-flagged
  // lumped port p, with the drive b_p = W v_p of the port node (the inner-product weight
  // applied to the basis vector v_p of the port, whose projection onto the basis is e_p),
  // and add the solution to the PROM basis (labels "anchor_<idx>"). K₀ is the static
  // system stiffness, K plus the DC limit of the frequency-dependent terms
  // (SpaceOperator::GetExtraSystemMatrix(QuasistaticLimit, ...)): the Robin term of an
  // inductive rational surface impedance, with the capacitive terms of the rational surface
  // impedances and the surface conductivity terms at the screening frequency s = ν, while
  // the frequency-dependent permittivity terms vanish at DC like the damping matrix, and
  // the wave-port terms and the second-order farfield pole at ω = 0 are omitted. When no
  // port inductance is negative, the positive screening term makes the system symmetric
  // positive definite, so the solve cannot resonate with band or near-degenerate basis
  // modes; a negative port inductance makes it indefinite, and singular when ν² = −ω_m² for
  // a mode of the linearized model with ω_m² < 0. With ν well below the sweep band the
  // solution is the quasistatic (inductive-limit) response of the port. Must be called
  // after AddLumpedPortModesForSynthesis and before the offline sampling loop, so the
  // leading port-mode block and the RHS1r projection bookkeeping stay consistent.
  //
  // On the rows and columns of the basis, the exported column satisfies the screened
  // identity (Re L⁻¹ + ν² Re C) v = s e_p when the anchor system projects onto these rows
  // and columns of Re L⁻¹ + ν² Re C (not exactly with surface conductivity, which the
  // synthesized matrices have as a fit over the sweep band), and the unscreened L-column
  // identity Re L⁻¹ v = s e_p up to O((ν/ω)²). The static response of the port in the
  // reduced model is accurate to O(ν⁴) all the same: the Galerkin error of its quadratic
  // form is the square of the O(ν²) field error.
  //
  // With several screening frequencies, in ascending order, the lowest gives the
  // quasistatic anchor above ("anchor_<idx>") and each other frequency ν_k adds the
  // screened response x(ν_k) of every anchored port as its own basis vector
  // ("anchor_<idx>_nu<k>", k = 1, 2, ...).
  void AddLumpedPortAnchorModesForSynthesis(const std::vector<double> &nu);

  // Number of lumped ports with an anchor solve ("SynthesisAnchor").
  std::size_t NumSynthesisAnchorPorts() const;
  void AddLumpedPortAnchorModesForSynthesis(double nu)
  {
    AddLumpedPortAnchorModesForSynthesis(std::vector<double>{nu});
  }

  // Add field configuration to the reduced-order basis and update the PROM. Requires a name
  // "node_label". This will be printed in the header of the csv files when printing PROM
  // matrices. It is needed to distinguish port and solution field configuration as well as
  // to reconstruct if field configuration are pure real, imaginary or complex. Returns the
  // coefficients c of u in the updated basis, u = V c. If the real or imaginary part of u
  // is in the span of the basis to the orthogonalization tolerance, aborts and leaves the
  // PROM unchanged, or, with abort_if_dependent = false, does not add this part, whose
  // coefficients are then its projections onto the basis: the PROM is updated with the
  // other part only, or is unchanged if neither part is added (compare
  // GetReducedDimension() before and after).
  Eigen::VectorXcd UpdatePROM(const ComplexVector &u, std::string_view node_label,
                              bool abort_if_dependent = true);

  // Add the solution u of the last HDM solve, at the frequency ω, to the reduced-order
  // basis, as UpdatePROM does, and return the relative error of the PROM solution of the
  // excitation at ω before the update, ||u - PROM(ω)|| / ||u||, with the coefficients of u
  // for UpdateMRI. A part of u in the span of the basis adds no basis vector. With an
  // accurate sample in its basis, the Galerkin PROM reproduces it: if the PROM with u does
  // not reproduce it to the relative tolerance tol, u is not accurate enough, and it is
  // removed, refined in place (see RefineHDM) and added again, up to max_refine times.
  // Releases the HDM operators (see ReleaseHDMOperators).
  struct SampleUpdate
  {
    // Relative PROM error at ω before the update (the same on every process).
    double error = 0.0;

    // Coefficients of u in the updated basis.
    Eigen::VectorXcd c;

    // Number of refinements of u, and whether the PROM with u reproduces it to tol.
    int num_refined = 0;
    bool reproduced = true;
  };
  static constexpr int max_refine = 4;
  SampleUpdate AddSamplePROM(int excitation_idx, double omega, ComplexVector &u,
                             std::string_view node_label, double tol);

  // Add the solution with basis coefficients c to the minimal-rational interpolation for
  // error estimation. MRI are separated by excitation index.
  void UpdateMRI(int excitation_idx, double omega, const Eigen::VectorXcd &c);

  // Return ||V c|| for the coefficients c of a vector in the basis (zero-padded to the
  // basis dimension).
  double BasisNorm(const Eigen::VectorXcd &c) const;

  // Prepare the online phase of the sweep, with the final basis: fit the
  // frequency-dependent PML terms of the PROM, which replaces their assembly and projection
  // at each frequency in SolvePROM if the fit is accurate to near machine precision and the
  // sweep has more frequencies than the fit samples.
  void PrepareOnlinePhase();

  // Assemble and solve the PROM at the specified frequency, for every excitation, or only
  // for the given one (the solutions of the others are then zero). The reduced solutions
  // are available from GetReducedSolution(excitation_idx).
  void SolvePROM(double omega, std::optional<int> only_excitation = std::nullopt);

  // Expand the reduced solution of an excitation into the high-dimensional space.
  void ExpandPROMSolution(int excitation_idx, ComplexVector &u) const;

  // Compute the location of the maximum error in the range of the previously sampled
  // parameter points, optionally without the points in the sorted, disjoint intervals of
  // exclude, but with the points of candidates (see MinimalRationalInterpolation).
  double FindMaxError(int excitation_idx) const;
  double FindMaxError(int excitation_idx,
                      const std::vector<std::pair<double, double>> &exclude,
                      const std::vector<double> &candidates) const;

  // Return the poles ω of the PROM, the eigenvalues of Kᵣ + iω Cᵣ - ω² Mᵣ, or nothing when
  // the PROM has frequency-dependent terms (boundary terms, PML, wave or Floquet ports),
  // or no basis.
  std::vector<std::complex<double>> ComputePoles() const;

  // The poles of the PROM in [ω_min, ω_max] with a quality factor below max_Q, sorted, with
  // the residual of their eigenvectors u = V y in the HDM equations relative to the size of
  // their terms: ‖(K + iωC − ω²M) u‖ / (‖K u‖ + |ω| ‖C u‖ + |ω|² ‖M u‖). Nothing (nullopt)
  // when ComputePoles cannot compute the poles.
  std::optional<std::vector<std::pair<std::complex<double>, double>>>
  ComputePoleResiduals(double omega_min, double omega_max, double max_Q) const;

  // Print PROM matrices to file include in input (SI) units, with the interface
  // capacitance matrices rom-interface-<index>-C.csv of the given interface dielectric
  // energy forms projected onto the PROM basis: for each interface index, the n × n matrix
  // Vᵀ B V of the interface energy bilinear form B (B(e, e) the interface energy of the
  // real field e, see PostOperator::GetInterfaceElectricFieldEnergyMatrices).
  void PrintPROMMatrices(const Units &units, const fs::path &post_dir,
                         const std::map<int, Eigen::MatrixXd> &interface_forms = {}) const;

  // Compute eigenvalue estimates of the synthesized L⁻¹/R⁻¹/C system via the companion
  // linearization (in s = iω) of the quadratic pencil (L⁻¹ + iωR⁻¹ − ω²C)v = 0. Returns
  // every finite root whose Re(f) lies inside [fmin_GHz, fmax_GHz]; spurious roots are left
  // in and flagged by their reported HDM residuals rather than a fixed cutoff. The
  // complex-symmetric pencil yields decaying modes with positive Im{f}, the same sign
  // convention as the eigenmode solver's eig.csv.
  struct EigenvalueEstimate
  {
    double freq_re_GHz;  // Re(f): resonant frequency
    double freq_im_GHz;  // Im(f): half-linewidth (positive = decaying)
    double Q;            // quality factor = |Re(ω)| / (2|Im(ω)|)
    // Eigenvector of the synthesized pencil (basis + aux rows), used to evaluate the
    // eigenpair residual on the HDM below.
    Eigen::VectorXcd eigvec;
    // HDM eigenpair errors, following the eigenmode solver conventions: prolongate the
    // eigenvector to the finite element space and evaluate the full frequency-dependent
    // operator at the complex eigenfrequency.
    double error_abs = -1.0;   // ‖(K + iωC − ω²M + A2(ω)) u‖₂ / ‖u‖₂
    double error_bkwd = -1.0;  // error_abs / (‖K‖₂ + |ω|‖C‖₂ + |ω|²‖M‖₂)
    // False when the errors are not evaluated, NaN: a wave port mode did not converge at
    // ω, or the conductor terms are not accurate there.
    bool errors_available = true;
  };
  static std::vector<EigenvalueEstimate>
  ComputeEigenvalueEstimates(const Eigen::MatrixXcd &L_inv, const Eigen::MatrixXcd *R_inv,
                             const Eigen::MatrixXcd &C, double fmin_GHz, double fmax_GHz);

  // Fill error_abs / error_bkwd for each estimate by prolongating the eigenvector's
  // basis block to the HDM space.
  void ComputeEigenvalueEstimateErrors(const Units &units,
                                       std::vector<EigenvalueEstimate> &estimates) const;

  // Warn when any estimate has Im{f} < 0, a root of the synthesized circuit which grows in
  // time: Q, from |Im{f}|, does not show it. The estimates are replicated, so the warning
  // is the same on every process.
  static void
  WarnGrowingEigenvalueEstimates(MPI_Comm comm,
                                 const std::vector<EigenvalueEstimate> &estimates);
};

}  // namespace palace

#endif  // PALACE_MODELS_ROM_OPERATOR_HPP
