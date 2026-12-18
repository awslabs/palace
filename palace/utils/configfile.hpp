// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_CONFIG_FILE_HPP
#define PALACE_UTILS_CONFIG_FILE_HPP

#include <array>
#include <complex>
#include <map>
#include <optional>
#include <string>
#include <unordered_set>
#include <variant>
#include <vector>
#include <nlohmann/json_fwd.hpp>
#include "labels.hpp"

namespace palace::config
{

using json = nlohmann::json;

//
// Data structures for storing configuration file data.
//
namespace internal
{

// An ElementData consists of a list of attributes making up a single element of a
// potentially multielement boundary, and a direction and/or a normal defining the incident
// field. These are used for lumped ports, terminals, surface currents, and other boundary
// postprocessing objects.
struct ElementData
{
  // Vector defining the direction for this port. In a Cartesian system, "X", "Y", and "Z"
  // map to (1,0,0), (0,1,0), and (0,0,1), respectively.
  std::array<double, 3> direction{{0.0, 0.0, 0.0}};

  CoordinateSystem coordinate_system = CoordinateSystem::CARTESIAN;

  // List of boundary attributes for this element.
  std::vector<int> attributes = {};
};

}  // namespace internal

// Problem & Model Config.

struct OutputFormatsData
{
public:
  // Enable Paraview output format.
  bool paraview = true;

  // Enable MFEM GLVis grid function output format.
  bool gridfunction = false;

  // Representation of interior boundary faces in the ParaView boundary output: the average
  // of the traces of the two sides, or one copy of the face for each side.
  InteriorBoundaryOutput interior_boundaries = InteriorBoundaryOutput::AVERAGE;
};

struct ProblemData
{
public:
  // Simulation type.
  ProblemType type = ProblemType::DRIVEN;

  // Level of printing.
  int verbose = 1;

  // Output path for storing results. Defaults to "postpro" (relative to the working
  // directory) when omitted, matching the convention used by the in-tree examples.
  std::string output = "postpro";

  // Output formats configuration.
  OutputFormatsData output_formats = {};

  ProblemData() = default;
  ProblemData(const json &problem);
};

struct BoxRefinementData
{
  // Refinement levels.
  int ref_levels = 0;

  // Region bounding box limits [m].
  std::array<double, 3> bbmin{{0.0, 0.0, 0.0}}, bbmax{{0.0, 0.0, 0.0}};
};

struct SphereRefinementData
{
  // Refinement levels.
  int ref_levels = 0;

  // Sphere radius [m].
  double r = 0.0;

  // Sphere center [m].
  std::array<double, 3> center{{0.0, 0.0, 0.0}};
};

struct RefinementData
{
public:
  // Non-dimensional tolerance used to specify convergence of adaptive mesh refinement.
  double tol = 1.0e-2;

  // Maximum number of iterations to perform during adaptive mesh refinement.
  int max_it = 0;

  // If a refinement results in a greater number of DOFs than this value, no future
  // refinement will be allowed.
  int max_size = 0;

  // Whether or not to perform nonconformal adaptation.
  bool nonconformal = true;

  // Maximum difference in nonconformal refinements between two adjacent elements. Zero
  // implies there is no constraint on local nonconformity.
  int max_nc_levels = 1;

  // Dörfler update fraction. The set of marked elements is the minimum set that contains
  // update_fraction of the total error.
  double update_fraction = 0.7;

  // Maximum allowable ratio of number of elements across processors before rebalancing is
  // performed.
  double maximum_imbalance = 1.1;

  // Whether to save off results of each adaptation iteration as a subfolder within the post
  // processing directory.
  bool save_adapt_iterations = true;

  // Whether to write a (serial) mesh to file after mesh modification during AMR.
  bool save_adapt_mesh = false;

  // Parallel uniform mesh refinement levels.
  int uniform_ref_levels = 0;

  // Serial uniform mesh refinement levels.
  int ser_uniform_ref_levels = 0;

private:
  // Refinement data for mesh regions.
  std::vector<BoxRefinementData> box_list = {};
  std::vector<SphereRefinementData> sphere_list = {};

public:
  auto &GetBox(int i) { return box_list[i]; }
  const auto &GetBoxes() const { return box_list; }
  auto &GetBoxes() { return box_list; }

  auto &GetSphere(int i) { return sphere_list[i]; }
  const auto &GetSpheres() const { return sphere_list; }
  auto &GetSpheres() { return sphere_list; }

  RefinementData() = default;
  RefinementData(const json &refinement);
};

struct ModelData
{
public:
  // Mesh file.
  std::string mesh = "";

  // Mesh length unit and optional characteristic length scale for nondimensionalization
  // [m].
  double L0 = 1.0e-6;
  double Lc = -1.0;

  // Remove high-order curvature information from the mesh.
  bool remove_curvature = false;

  // Convert mesh to simplex elements.
  bool make_simplex = false;

  // Convert mesh to hexahedral elements (using tet-to-hex algorithm).
  bool make_hex = false;

  // Reorder elements based on spatial location after loading the serial mesh, which can
  // potentially increase memory coherency.
  bool reorder_elements = false;

  // Number the local elements of each process along a Hilbert curve through their centroids
  // after partitioning, for the locality of the degrees of freedom (which follow the
  // element order), keeping the partition and the elements.
  bool local_reorder = true;

  // Remove elements (along with any associated unattached boundary elements) from the mesh
  // which do not have any material properties specified.
  bool clean_unused_elements = true;

  // Split, or "crack", boundary elements lying on internal boundaries to decouple the
  // elements on either side. If unset, interior boundaries with boundary conditions which
  // apply to each side separately (PMC and absorbing) are cracked, as well as impedance,
  // rational impedance, and conductivity boundaries with "Crack" enabled. If true, all
  // interior boundaries with boundary conditions except lumped ports are cracked (legacy
  // behavior, deprecated). If false, no boundaries are cracked.
  std::optional<bool> crack_bdr_elements = std::nullopt;

  // When required, refine elements neighboring a split or crack in order to enable the
  // decoupling.
  bool refine_crack_elements = true;

  // Factor for displacing duplicated interior boundary elements, usually added just for
  // visualization.
  double crack_displ_factor = 1.0e-12;

  // Add new boundary elements for faces are on the computational domain boundary or which
  // have attached elements on either side with different domain attributes.
  bool add_bdr_elements = true;

  // Export mesh after pre-processing but before cracking.
  bool export_prerefined_mesh = false;

  // Call MFEM's ReorientTetMesh as a check of mesh orientation after partitioning.
  bool reorient_tet_mesh = false;

  // Partitioning file (if specified, does not compute a new partitioning).
  std::string partitioning = "";

  // Object controlling mesh refinement.
  RefinementData refinement = {};

  ModelData() = default;
  ModelData(const json &model);
};

// Domain Config.

// Store symmetric matrix data as set of outer products: Σᵢ sᵢ * vᵢ *  vᵢᵀ.
template <std::size_t N>
struct SymmetricMatrixData
{
public:
  std::array<double, N> s;
  std::array<std::array<double, N>, N> v;

  SymmetricMatrixData(double diag)
  {
    s.fill(diag);
    std::size_t i = 0;
    for (auto &x : v)
    {
      x.fill(0.0);
      x[i++] = 1.0;
    }
  }
};

// PML configuration (the "PML" object of config["Domains"]): the domain attributes of the
// PML regions, whose materials define the background material properties, and the
// coordinate stretch, the same in all PML regions. For an entry of
// config["Boundaries"]["PML"] (extruded), the PML regions are extruded from boundaries of
// the mesh instead (see mesh::ExtrudePML), and the extrusion replaces the entry with one
// more block for each part of its surface.
struct PMLData
{
public:
  // Domain attributes of the PML regions. For an extruded PML, these are the attributes of
  // the extruded elements, assigned by the extrusion.
  std::vector<int> attributes = {};

  // Extrusion of the PML regions from boundaries of the mesh, if its attributes are
  // nonempty.
  struct Extrusion
  {
    // Boundary attributes of the surface to extrude from, and the index of the entry in
    // config["Boundaries"]["PML"].
    std::vector<int> attributes = {};
    int entry = 0;

    // Thickness of the layer in mesh length units (nondimensionalized at load time), and
    // number of layers of elements.
    double thickness = 0.0;
    int layers = 4;

    // By default, the parts of the surface are its connected parts, and a flat part is
    // extruded along its normal. For NORMAL, the parts are the flat patches (connected,
    // coplanar faces), each extruded along its normal. RADIAL is the default, and a flat
    // part is an error. Any other part is extruded away from the closest point of each
    // surface point on the core, the axis-aligned box with the lower and upper corners
    // center[0] and center[1] (a point, a segment, or a rectangle where they share
    // coordinates), in mesh length units (nondimensionalized at load time). Unless
    // configured (has_center), this is the centre of the bounding box of the part, moved
    // onto the open sides of a box, set by the extrusion.
    enum class Type
    {
      DEFAULT,
      NORMAL,
      RADIAL
    } type = Type::DEFAULT;
    bool has_center = false;
    std::array<std::array<double, 3>, 2> center{};

    // Boundary attribute of the outer (back) surface of the layer, PEC unless it has
    // another boundary condition. By default (0), the extrusion assigns one larger than the
    // largest boundary attribute of the mesh, of the configuration, and of the configured
    // back attributes.
    int back_attribute = 0;

    // Domain attribute of the elements below the extruded elements of each attribute of
    // the block, whose material they share. Set by the extrusion.
    std::vector<int> base_attributes = {};

    // Form of the depth into the layer, set by the extrusion (see
    // fem/qfunctions/coeff/pml_qf.h): a flat surface extruded along its normal, on the
    // plane n · x = h of plane = (n, h), or a surface extruded along the rays from the core
    // at the distance r₀ (distance) from it, or a box extruded per component, whose layer
    // is the Cartesian PML with the inner faces box (its lower and upper corners) on the
    // sides with a face of the surface (box_sides, ordered {-x, +x, -y, +y, -z, +z}).
    enum class Depth : int
    {
      NORMAL = 1,
      DISTANCE = 2,
      BOX = 3
    } depth = Depth::NORMAL;
    std::array<double, 4> plane{};
    double distance = 0.0;
    std::array<std::array<double, 3>, 2> box{};
    std::array<bool, 6> box_sides{};
  } extrusion;

  bool IsExtruded() const { return !extrusion.attributes.empty(); }

  // Active absorption directions, per face of the physical domain. Layout: [x_neg, x_pos,
  // y_neg, y_pos, z_neg, z_pos].
  std::array<bool, 6> directions{{false, false, false, false, false, false}};

  // PML layer thickness per face, in mesh length units (nondimensionalized at load time).
  // Same layout as directions.
  std::array<double, 6> thickness{{0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};

  // True when neither Direction nor Thickness is specified: the layer geometry is then
  // detected by comparing the bounding boxes of the physical (non-PML) region and of the
  // whole mesh.
  bool autodetect_geometry = true;

  // Polynomial grading order n of the profiles (·)(r) = (·)_max rⁿ, with r ∈ [0, 1] the
  // normalized depth into the layer. Must be ≥ 2.
  int order = 3;

  // Compute σ_max (for the axes without a configured value) per face from the size h of the
  // PML elements normal to the face, as σ_max = C (n + 1) p / (n_r h) for the finite
  // element order p (see pml::BuildStretch), unless a reflection target is specified.
  bool sigma_auto = true;

  // Peak conductivity σ_max per axis, in S/m (nondimensionalized at load time). The stretch
  // factor along each axis is s = κ + σ / (ε₀ (2π α + iω)). Negative entries are computed
  // per face from the element size (sigma_auto), or from reflection_target as σ_max =
  // −(n + 1) ln(R) / (2 Z₀ n_r d), with d the face thickness and n_r the smallest
  // refractive index of the materials of the PML regions.
  std::array<double, 3> sigma_max{{-1.0, -1.0, -1.0}};

  // Peak real coordinate scaling κ_max per axis (dimensionless, ≥ 1).
  std::array<double, 3> kappa_max{{1.0, 1.0, 1.0}};

  // Peak complex frequency shift α_max per axis for CFS-PML, as a frequency in GHz
  // (nondimensionalized to the angular frequency 2π α_max at load time). Only for a
  // frequency-dependent stretch.
  std::array<double, 3> alpha_max{{0.0, 0.0, 0.0}};

  // Target normal-incidence reflection coefficient for the computed σ_max, if specified
  // (!sigma_auto).
  double reflection_target = 1.0e-6;

  // If true, the stretch factors are evaluated at the solve frequency: the real frequency
  // of each driven solve, or the complex eigenfrequency of the eigenmode nonlinear solve
  // (making the eigenvalue problem nonlinear). If false, they are evaluated at the
  // reference frequency below, which keeps the system matrices frequency-independent.
  bool frequency_dependent = false;

  // Reference frequency f₀ in GHz for a static stretch (nondimensionalized to the angular
  // frequency ω₀ = 2π f₀ at load time). Negative means use the solver default (the lowest
  // driven frequency or the eigenmode target, so that the absorption, which grows with
  // frequency, meets the target at all frequencies). Ignored when frequency_dependent.
  double reference_frequency = -1.0;

  // If false, adaptive mesh refinement is disabled inside of the PML regions (the error
  // indicators of their elements are ignored for marking and the refinement tolerance).
  bool allow_refinement = false;

  PMLData() = default;
  PMLData(const json &pml, bool extruded = false);
};

// Terms of a frequency-dependent relative permittivity ε(s) = ε∞ + Σₖ χₖ(s), s = iω.
// Angular rates are in rad/s and times in s until inputs are nondimensionalized. The typed
// terms are passive polarization models whose parameters are positive by construction;
// PoleResidue is a general rational term, whose passivity is checked with a warning (see
// utils/permittivitymodel.hpp).
struct DrudeData
{
public:
  // Free carriers: χ(s) = ω_p²/(s(s + γ)).
  double omega_p = 0.0;
  double gamma = 0.0;
};

struct DebyeData
{
public:
  // Relaxation: χ(s) = Δε/(1 + sτ).
  double delta = 0.0;
  double tau = 0.0;
};

struct LorentzData
{
public:
  // Bound oscillator: χ(s) = Δε ω₀²/(s² + γs + ω₀²).
  double delta = 0.0;
  double omega_0 = 0.0;
  double gamma = 0.0;
};

struct PermittivityPoleData
{
public:
  // General term r/(s - p), with its conjugate for an upper-half-plane pole.
  std::complex<double> pole = 0.0;
  std::complex<double> residue = 0.0;
};

struct DjordjevicSarkarData
{
public:
  // Continuum of Debye relaxations: χ(s) = Strength log((s + ω_hi)/(s + ω_lo)).
  double strength = 0.0;
  double omega_lower = 0.0;
  double omega_upper = 0.0;
};

struct MattisBardeenData
{
public:
  // Superconductor in the dirty limit: χ(s) = σ(ω)/(ε₀s), with σ(ω) = σₙ r(ħω/Δ, kB T/Δ)
  // of Mattis and Bardeen. Normal-state conductivity σₙ/ε₀, gap Δ/ħ, and temperature
  // kB T/ħ, as angular rates.
  double sigma_n = 0.0;
  double omega_gap = 0.0;
  double omega_T = 0.0;
};

struct TabulatedConductivityData
{
public:
  // Conductor with tabulated σ(ω) = σ₁ - iσ₂: χ(s) = σ(ω)/(ε₀s). Strictly increasing
  // angular frequencies ω, and σ₁/ε₀ and σ₂/ε₀ as angular rates.
  std::vector<double> omega = {}, sigma1 = {}, sigma2 = {};
};

using PermittivityTermData =
    std::variant<DrudeData, DebyeData, LorentzData, PermittivityPoleData,
                 DjordjevicSarkarData, MattisBardeenData, TabulatedConductivityData>;

// The object form of a frequency-dependent relative permittivity, ε(s) = ε∞ + Σₖ χₖ(s).
struct PermittivityModelData
{
public:
  double eps_inf = 1.0;
  std::vector<PermittivityTermData> terms = {};
};

struct MaterialData
{
public:
  // Relative permeability.
  SymmetricMatrixData<3> mu_r = 1.0;

  // Relative permittivity.
  SymmetricMatrixData<3> epsilon_r = 1.0;

  // Loss tangent.
  SymmetricMatrixData<3> tandelta = 0.0;

  // Conductivity [S/m].
  SymmetricMatrixData<3> sigma = 0.0;

  // London penetration depth [m].
  double lambda_L = 0.0;

  // Additive terms of a frequency-dependent relative permittivity, with ε∞ the scalar
  // epsilon_r.
  std::vector<PermittivityTermData> permittivity_terms = {};

  bool HasFrequencyDependentPermittivity() const { return !permittivity_terms.empty(); }

  // The scalar relative permittivity at zero frequency, ε∞ + χ(0), for a
  // frequency-dependent permittivity. Infinite for a pole at zero (Drude).
  double StaticPermittivity() const;

  // List of domain attributes for this material.
  std::vector<int> attributes = {};

  MaterialData() = default;
  MaterialData(const json &domain);
};

struct DomainEnergyData
{
public:
  // List of domain attributes for this domain postprocessing index.
  std::vector<int> attributes = {};

  DomainEnergyData() = default;
  DomainEnergyData(const json &domain);
};

struct ProbeData
{
public:
  // Physical space coordinates for the probe location [m].
  std::array<double, 3> center{{0.0, 0.0, 0.0}};

  ProbeData() = default;
  ProbeData(const json &probe);
};

struct DomainPostData
{
public:
  // List of all postprocessing domain attributes.
  std::vector<int> attributes = {};

  // Domain postprocessing objects.
  std::map<int, DomainEnergyData> energy = {};
  std::map<int, ProbeData> probe = {};

  DomainPostData() = default;
  DomainPostData(const json &postpro);
};

struct CurrentDipoleData
{
public:
  // Current dipole direction (normalized unit vector).
  std::array<double, 3> direction{{0.0, 0.0, 0.0}};

  // Current dipole moment magnitude [A·m].
  double moment = 0.0;

  // Current dipole center position.
  std::array<double, 3> center{{0.0, 0.0, 0.0}};

  CurrentDipoleData() = default;
  CurrentDipoleData(const json &source);
};

struct PlaneWaveData
{
public:
  // Volume attributes of the total-field region, inside the Huygens surface. The plane wave
  // is injected on the boundary of this region, which must be surrounded by vacuum.
  std::vector<int> attributes = {};

  // Propagation direction and polarization of the electric field (normalized; the
  // polarization is made orthogonal to the propagation direction).
  std::array<double, 3> direction{{0.0, 0.0, 0.0}};
  std::array<double, 3> polarization{{0.0, 0.0, 0.0}};

  // Electric field amplitude [V/m] and phase reference point (zero phase at this point).
  double amplitude = 1.0;
  std::array<double, 3> origin{{0.0, 0.0, 0.0}};

  PlaneWaveData() = default;
  PlaneWaveData(const json &source);
};

struct DomainData
{
public:
  // List of all domain attributes (excluding postprocessing).
  std::vector<int> attributes = {};

  // Domain objects.
  std::vector<MaterialData> materials = {};
  std::map<int, CurrentDipoleData> current_dipole = {};
  std::map<int, PlaneWaveData> plane_wave = {};
  DomainPostData postpro = {};

  // Optional PML regions, in blocks with their own stretch (with disjoint attributes).
  std::vector<PMLData> pml = {};

  DomainData() = default;
  DomainData(const json &domains);
};

// Boundary Configuration.

struct PecBoundaryData
{
public:
  // List of boundary attributes with PEC boundary conditions.
  std::vector<int> attributes = {};

  [[nodiscard]] auto empty() const { return attributes.empty(); }

  PecBoundaryData() = default;
  PecBoundaryData(const json &pec);
};

struct PmcBoundaryData
{
public:
  // List of boundary attributes with PMC boundary conditions.
  std::vector<int> attributes = {};

  [[nodiscard]] auto empty() const { return attributes.empty(); }

  PmcBoundaryData() = default;
  PmcBoundaryData(const json &pmc);
};

struct WavePortPecBoundaryData
{
public:
  // List of boundary attributes with PEC boundary conditions for wave ports.
  std::vector<int> attributes = {};

  [[nodiscard]] auto empty() const { return attributes.empty(); }

  WavePortPecBoundaryData() = default;
  WavePortPecBoundaryData(const json &auxpec);
};

struct FarfieldBoundaryData
{
public:
  // Approximation order for farfield ABC.
  int order = 1;

  // List of boundary attributes with farfield absorbing boundary conditions.
  std::vector<int> attributes = {};

  [[nodiscard]] auto empty() const { return attributes.empty(); }

  FarfieldBoundaryData() = default;
  FarfieldBoundaryData(const json &absorbing);
};

struct ConductivityData
{
public:
  // Electrical conductivity of the conductor [S/m].
  double sigma = 0.0;

  // Optional relative permittivity of the conductor, for the displacement and polarization
  // currents in its surface impedance (a number is ε∞ without terms).
  std::optional<PermittivityModelData> permittivity;

  // Conductor relative permeability.
  double mu_r = 1.0;

  // Optional conductor thickness [m].
  double h = 0.0;

  // Optional flag for an external boundary surface, relevant for the thickness correction.
  bool external = false;

  // Crack the mesh along this boundary where it lies in the interior of the domain. If
  // true, the two faces of the sheet are independent surfaces, each with its own current
  // and no coupling through the sheet (a conductor much thicker than the skin depth), with
  // the surface impedance of the conductor on each face. If false, the boundary is a thin
  // sheet with a single tangential electric field on it and the admittance of both faces
  // (a film thinner than the skin depth).
  bool crack = false;

  // Whether "Crack" is given in the configuration, to warn about the default sheet model
  // of interior boundaries (see mesh::Load).
  bool crack_given = false;

  // List of boundary attributes for this surface conductivity boundary condition.
  std::vector<int> attributes = {};

  ConductivityData() = default;
  ConductivityData(const json &boundary);
};

struct ImpedanceData
{
public:
  // Boundary surface resistance, inductance, and capacitance [Ω/sq, H/sq, F/sq].
  double Rs = 0.0;
  double Ls = 0.0;
  double Cs = 0.0;

  // List of boundary attributes for this impedance boundary condition.
  std::vector<int> attributes = {};

  // Crack the mesh along this boundary where it lies in the interior of the domain. If
  // true, the two faces of the sheet are independent surfaces, each with its own current
  // and no coupling through the sheet (a conductor much thicker than the penetration
  // depth), each with the given surface impedance. If false, the boundary is a thin sheet
  // with a single tangential electric field on it (a film much thinner than the
  // penetration depth).
  bool crack = false;

  ImpedanceData() = default;
  ImpedanceData(const json &boundary);
};

struct RationalImpedanceData
{
public:
  // Rational surface impedance Zs(s) = N(s)/D(s), s = iω, as polynomial coefficient lists
  // in highest-degree-first order. Roots of N are zeros, roots of D are poles.
  // SI units: s in [rad/s], Zs in [Ω/sq]; only the ratio N/D is physical.
  std::vector<double> num = {};  // "Numerator"
  std::vector<double> den = {};  // "Denominator"

  // List of boundary attributes for this rational impedance boundary condition.
  std::vector<int> attributes = {};

  // Crack the mesh along this boundary where it lies in the interior of the domain. If
  // true, the two faces of the sheet are independent surfaces, each with its own current
  // and no coupling through the sheet (a conductor much thicker than the penetration
  // depth), each with the given surface impedance. If false, the boundary is a thin sheet
  // with a single tangential electric field on it (a film much thinner than the
  // penetration depth).
  bool crack = false;

  RationalImpedanceData() = default;
  RationalImpedanceData(const json &boundary);
};

struct SuperconductorData
{
public:
  // London penetration depth λ and film thickness d, in mesh length units. These define the
  // one-sided finite-thickness kinetic sheet inductance of a superconductor modeled as a 2D
  // sheet:
  //     L_ksq = mu0 * lambda * coth(d/lambda)   [H/square]
  // (reducing to the thin-film limit mu0 * lambda^2 / d for d << lambda).
  double lambda_L = 0.0;
  double thickness = 0.0;

  // Kinetic sheet inductance L_ksq [H/sq], specified directly as an alternative to (λ, d).
  // Exactly one of {(λ, d), Ls} must be provided.
  double Ls = 0.0;

  // List of boundary attributes for this superconductor sheet.
  std::vector<int> attributes = {};

  // Two-port (transfer-matrix) sheet: model the film as two coupled coincident faces so the
  // tangential field can jump across it, capturing two-sided screening for d ≳ λ. When
  // false the film is a single shared-A_t sheet. Requires (λ, d). The film is not cracked:
  // the magnetostatic solution space is broken across it.
  bool two_sided = false;

  SuperconductorData() = default;
  SuperconductorData(const json &boundary);
};

struct LumpedPortData
{
public:
  // Port circuit resistance, inductance, and capacitance [Ω/sq, H/sq, F/sq].
  double R = 0.0;
  double L = 0.0;
  double C = 0.0;

  // Port surface resistance, inductance, and capacitance [Ω/sq, H/sq, F/sq].
  double Rs = 0.0;
  double Ls = 0.0;
  double Cs = 0.0;

  // Input excitation for driven & transient solver:
  // - Wave/Lumped ports with same index are excited together.
  // - 1-based index if excited; 0 if not excited.
  int excitation = 0;

  // Complex weight a = A exp(i phi) on the unit-power incident wave of this port,
  // A = "ExcitationAmplitude" (> 0), phi = "ExcitationPhase" in degrees. Dimensionless,
  // frequency independent. Only valid for excited ports.
  double excitation_amplitude = 1.0;
  double excitation_phase = 0.0;  // [deg]

  // Flag for boundary damping term in driven and transient simulations.
  bool active = true;

  // Whether this port contributes a port-mode basis vector when adaptive driven circuit
  // synthesis is enabled (config["Solver"]["Driven"]["AdaptiveCircuitSynthesis"]).
  // Defaults to true so that, by default, every lumped port appears as a row/column of the
  // synthesized circuit matrices. Set to false on passive 50 Ohm terminations whose
  // boundary condition you still want enforced but whose port-port block you do not need
  // in the output. Excited ports must always be included; the parser will reject
  // configurations where an excited port has IncludeInSynthesis = false.
  bool include_in_synthesis = true;

  // Whether this port receives a screened quasistatic anchor solve, (K₀ + ν²M) x = b_p with
  // K₀ the static (DC) system stiffness, whose solution is added to the PROM basis during
  // adaptive driven circuit synthesis. Anchor vectors provide the junction-anchored
  // (unit-current) field configuration used by downstream bare-basis netlist extraction,
  // without requiring a pseudo-inverse of the exported inverse-inductance matrix. Default
  // false (opt-in, preserving existing behavior); requires an active port with a nonzero
  // inductance, which may be negative (the linearized inductance of a Josephson junction
  // biased at a phase beyond π/2, for example), included in synthesis. Of the k ports with
  // an inductance under an excitation index, k - 1 need an anchor (the samples of the index
  // span the quasistatic response to their combined drive), and so does a port with an
  // inductance which is not excited. The responses of the two arms of a SQUID differ by its
  // loop mode, which the basis then has too.
  bool synthesis_anchor = false;

  // For each lumped port index, each element contains a list of attributes making up a
  // single element of a potentially multielement lumped port.
  std::vector<internal::ElementData> elements = {};

  LumpedPortData() = default;
  LumpedPortData(const json &port);
};

struct TerminalData
{
public:
  // List of boundary attributes for this terminal.
  std::vector<int> attributes = {};

  TerminalData() = default;
  TerminalData(const json &terminal);
};

struct PeriodicData
{
public:
  // Vector defining the affine transformation matrix for this periodic boundary condition.
  std::array<double, 16> affine_transform = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                             0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  // List of boundary donor attributes for this periodic boundary condition.
  std::vector<int> donor_attributes = {};

  // List of boundary receiver attributes for this periodic boundary condition.
  std::vector<int> receiver_attributes = {};
};

struct PeriodicBoundaryData
{
public:
  // Vector of periodic boundary pairs.
  std::vector<PeriodicData> boundary_pairs = {};

  // Floquet/Bloch wavevector specifying the phase delay in the X/Y/Z directions.
  std::array<double, 3> wave_vector = {0.0, 0.0, 0.0};

  // Reference frequency (GHz) at which wave_vector is defined. When nonzero, k_F scales
  // linearly with frequency: k_F(f) = wave_vector * (f / reference_freq). When zero
  // (default), k_F is held constant across all frequencies.
  double floquet_reference_freq = 0.0;

  PeriodicBoundaryData() = default;
  PeriodicBoundaryData(const json &periodic);
};

struct WavePortData
{
public:
  // Mode index for the numeric wave port.
  int mode_idx = 1;

  // Port offset for de-embedding [m].
  double d_offset = 0.0;

  // Target effective index for the boundary mode eigenvalue solver. When zero, the target
  // lies just above the bulk propagation constants of the port materials.
  double target = 0.0;

  // Eigenvalue solver type for boundary mode calculation.
  EigenSolverBackend eigen_solver = EigenSolverBackend::DEFAULT;

  // Input excitation for driven & transient solver:
  // - Wave/Lumped ports with same index are excited together.
  // - 1-based index if excited; 0 if not excited.
  int excitation = 0;

  // Flag for boundary damping term in driven and transient simulations.
  bool active = true;

  // Whether this port contributes a port-mode basis vector when adaptive driven circuit
  // synthesis is enabled (config["Solver"]["Driven"]["AdaptiveCircuitSynthesis"]).
  // Defaults to true so that, by default, every wave port appears as a row/column of the
  // synthesized circuit matrices. Set to false on passive terminations whose boundary
  // condition you still want enforced but whose port-port block you do not need in the
  // output. Excited ports must always be included; the parser will reject configurations
  // where an excited port has IncludeInSynthesis = false.
  bool include_in_synthesis = true;

  // List of boundary attributes for this wave port.
  std::vector<int> attributes = {};

  // Maximum number of iterations in linear solver.
  int ksp_max_its = 45;

  // Tolerance for linear solver.
  double ksp_tol = 1e-8;

  // Optional override for exact doubled-real factorization in the wave-port mode solve.
  // When unset, inherit Solver.Linear.ComplexCoarseSolve and Solver.Linear.PCMatReal. An
  // explicit value takes precedence over both for this port.
  std::optional<bool> complex_coarse_solve = std::nullopt;

  // Tolerance for eigenvalue solver.
  double eig_tol = 1e-6;

  // Eigenvalue solver subspace dimension or maximum dimension before restart.
  int max_size = -1;

  // Print level for linear and eigenvalue solvers.
  int verbose = 0;

  // Optional coordinate path for voltage line integral on the port face.
  // When non-empty, enables GetVoltage(). List of points [x, y, z].
  std::vector<std::vector<double>> voltage_path = {};

  // Optional pair of parent-mesh boundary attributes [high, low] (signal terminal first,
  // ground terminal second) used solely to fix the mode polarity (no Z_PV).
  // The mode is flipped if needed so that the modal E-field on the port face points from
  // the high-attribute (signal) terminal toward the low-attribute (ground) terminal,
  // matching the lumped-port `Direction` convention and the VoltagePath ordering. A
  // lightweight alternative to VoltagePath when only polarity is needed.
  std::array<int, 2> polarity_attributes = {0, 0};

  WavePortData() = default;
  WavePortData(const json &port);
};

struct FloquetPortData
{
public:
  // Input excitation for driven solver:
  // - 1-based index if excited; 0 if not excited.
  int excitation = 0;

  // List of boundary attributes for this Floquet port.
  std::vector<int> attributes = {};

  // Incident mode polarization: "TE", "TM", "RHC" (right-hand circular),
  // or "LHC" (left-hand circular).
  std::string inc_polarization = "TE";

  // Maximum diffraction order index to include. -1 = auto from geometry + frequency.
  int max_order = -1;

  FloquetPortData() = default;
  FloquetPortData(const json &port);
};

struct SurfaceCurrentApertureData
{
public:
  // List of boundary attributes tiling the surface spanning this current element's loop.
  std::vector<int> attributes = {};

  // Cartesian reference direction defining the aperture's positive oriented normal.
  std::array<double, 3> direction{{0.0, 0.0, 0.0}};

  SurfaceCurrentApertureData() = default;
  SurfaceCurrentApertureData(const json &aperture);
};

struct SurfaceCurrentElementData : internal::ElementData
{
public:
  // The aperture is omitted for pure surface-current simulations and required for every
  // element when surface-current and flux-loop excitations are combined.
  std::optional<SurfaceCurrentApertureData> aperture = std::nullopt;
};

struct SurfaceCurrentData
{
public:
  // For each surface current source index, each element contains its source geometry and,
  // when needed, the oriented aperture conjugate to that element's share of the port
  // current.
  std::vector<SurfaceCurrentElementData> elements = {};

  // Per-port override for how this port is treated when inactive during a magnetostatic
  // inductance sweep. If unset, the global `/Solver/Magnetostatic/InactivePorts` value is
  // used.
  std::optional<InactivePortMode> inactive_port_mode = std::nullopt;

  SurfaceCurrentData() = default;
  SurfaceCurrentData(const json &source);
};

struct SurfaceFluxData
{
public:
  // Surface flux type.
  SurfaceFlux type = SurfaceFlux::ELECTRIC;

  // Flag for whether or not to consider the boundary as an infinitely thin two-sided
  // boundary for postprocessing.
  bool two_sided = false;

  // Coordinates of a point away from which to compute the outward flux (for orienting the
  // surface normal) [m].
  std::array<double, 3> center{{0.0, 0.0, 0.0}};

  // Flag which indicates whether or not the center point was specified.
  bool no_center = true;

  // List of boundary attributes for this surface flux postprocessing index.
  std::vector<int> attributes = {};

  SurfaceFluxData() = default;
  SurfaceFluxData(const json &flux);
};

struct InterfaceDielectricData
{
public:
  // Type of interface dielectric for computing electric field energy participation ratios.
  InterfaceDielectric type = InterfaceDielectric::DEFAULT;

  // Dielectric interface thickness [m].
  double t = 0.0;

  // Relative permittivity.
  double epsilon_r = 0.0;

  // Loss tangent.
  double tandelta = 0.0;

  // List of boundary attributes for this interface dielectric postprocessing index.
  std::vector<int> attributes = {};

  InterfaceDielectricData() = default;
  InterfaceDielectricData(const json &dielectric);
};

struct ModeImpedanceData
{
public:
  // Boundary attributes for the voltage integration path (gap between ground and trace).
  std::vector<int> voltage_attributes = {};

  // Boundary attributes for the current integration loop (around the trace).
  std::vector<int> current_attributes = {};

  // Optional coordinate paths for voltage and current line integrals (alternative to
  // boundary attributes). Each is a list of points [x, y(, z)]. The voltage is integrated
  // along the open path V = ∫ E · dl from first to last point. The current is integrated
  // along a closed loop I = ∮ Bt · dl (last point connects back to first).
  std::vector<std::vector<double>> voltage_path = {};
  std::vector<std::vector<double>> current_path = {};

  ModeImpedanceData() = default;
  ModeImpedanceData(const json &imp);
};

struct ModeVoltageData
{
public:
  // Boundary attributes for the voltage integration path.
  std::vector<int> voltage_attributes = {};

  // Optional coordinate path for the voltage line integral (alternative to boundary
  // attributes). A list of points [x, y(, z)]. The voltage is integrated along the open
  // path V = integral of E . dl from first to last point.
  std::vector<std::vector<double>> voltage_path = {};

  ModeVoltageData() = default;
  ModeVoltageData(const json &volt);
};

struct FarFieldPostData
{
public:
  // List of boundary attributes to use for the surface integral.
  std::vector<int> attributes = {};

  // List of (theta, phi) where the wave-zone fields should be evaluated.
  // Units are radians.
  std::vector<std::pair<double, double>> thetaphis = {};

  FarFieldPostData() = default;
  FarFieldPostData(const json &farfield);

  bool empty() const { return thetaphis.empty(); };
};

struct BoundaryPostData
{
public:
  // List of all postprocessing boundary attributes.
  std::vector<int> attributes = {};

  // Boundary postprocessing objects.
  std::map<int, SurfaceFluxData> flux = {};
  std::map<int, InterfaceDielectricData> dielectric = {};
  std::map<int, ModeImpedanceData> impedance = {};
  std::map<int, ModeVoltageData> voltage = {};
  FarFieldPostData farfield = {};

  BoundaryPostData() = default;
  BoundaryPostData(const json &postpro);
};

struct FluxLoopData
{
public:
  // List of boundary attributes for the metal surface.
  std::vector<int> film_attributes = {};

  // List of boundary attributes for holes (one per hole).
  std::vector<int> hole_attributes = {};

  // Flux amounts for each hole (same size as hole_attributes).
  std::vector<double> flux_amounts = {};

  // Direction vector for flux orientation.
  std::array<double, 3> direction = {0.0, 0.0, 1.0};

  // Effective λ⊥ [mesh units] for a film listed in FilmAttributes but not declared a
  // Superconductor: models it as the λ→0 London limit (auto-registered SC sheet).
  double pec_lperp = 1.0e-4;

  // Excitation index, as for ports: loops sharing a positive index are driven together
  // (each at its own flux_amounts) in one magnetostatic solve, 0 holds the loop at zero
  // fluxoid in every excitation. Defaults to the loop index, so each loop is its own
  // excitation and the inductance matrix is extracted.
  int excitation = 0;

  FluxLoopData() = default;
  FluxLoopData(const json &fluxloop);
};

struct BoundaryData
{
public:
  // List of all boundary attributes (excluding postprocessing).
  std::vector<int> attributes = {};

  // List of all boundary attributes affected by mesh cracking.
  std::unordered_set<int> cracked_attributes = {};

  // Cracked boundary attributes whose surface impedance is split between the two faces of
  // the crack (twice the impedance on each face). This is only the case with the deprecated
  // config["Model"]["CrackInternalBoundaryElements"] = true, to keep the results of
  // previous versions: otherwise, each face of a cracked boundary has the given surface
  // impedance.
  std::unordered_set<int> split_impedance_attributes = {};

  // Boundary objects.
  PecBoundaryData pec = {};
  PmcBoundaryData pmc = {};
  WavePortPecBoundaryData auxpec = {};
  FarfieldBoundaryData farfield = {};
  std::vector<ConductivityData> conductivity = {};
  std::vector<ImpedanceData> impedance = {};
  std::vector<RationalImpedanceData> rational_impedance = {};
  std::vector<SuperconductorData> superconductor = {};
  std::map<int, LumpedPortData> lumpedport = {};
  std::map<int, TerminalData> terminal = {};
  std::map<int, WavePortData> waveport = {};
  std::map<int, FloquetPortData> floquetport = {};
  std::map<int, SurfaceCurrentData> current = {};
  PeriodicBoundaryData periodic = {};
  std::map<int, FluxLoopData> fluxloop = {};
  BoundaryPostData postpro = {};

  // Return the boundary attributes of boundary conditions which model sheets carrying a
  // surface current or charge (conductors, impedance and superconductor sheets, flux loop
  // films, lumped ports, and surface current sources), across which the fields are
  // discontinuous when interior. For these, the error estimator allows discontinuous
  // recovered fluxes, and interface dielectric energies sum the contributions of both faces
  // (when cracked, the faces are exterior boundaries anyway).
  std::vector<int> GetSheetAttributes() const;

  // Return the boundary attributes of boundary conditions whose faces, where they meet a 2D
  // cross-section of the mesh (the face of a wave port, or the cross-section of a boundary
  // mode problem), become boundary edges of the 2D mesh with their boundary condition (PEC,
  // wave port PEC, impedance, conductivity, rational impedance, and absorbing boundaries).
  std::vector<int> GetCrossSectionEdgeAttributes() const;

  // Return the boundary attributes for which the mesh is cracked when interior, given the
  // value of config::ModelData::crack_bdr_elements.
  std::vector<int> GetMeshCrackAttributes(std::optional<bool> crack_bdr_elements) const;

  BoundaryData() = default;
  BoundaryData(const json &boundaries);
};

// Solver Configuration.

struct DrivenSolverData
{
public:
  // Explicit frequency samples [GHz].
  std::vector<double> sample_f = {};

  // Indices of frequency samples to explicitly add to the PROM.
  std::vector<std::size_t> prom_indices;

  // Indices of frequency samples on which to save fields to disk.
  std::vector<std::size_t> save_indices;

  // Indices of the frequency samples at which an adaptive sweep computes the error
  // indicator for adaptive mesh refinement from the PROM (empty: from its HDM samples).
  std::vector<std::size_t> indicator_indices;

  // Restart iteration for a partial sweep. 1-based indexing. So 1 <= restart <= nr_freq *
  // nr_excitations.
  std::size_t restart = 1;

  // Error tolerance for enabling adaptive frequency sweep.
  double adaptive_tol = 0.0;

  // Maximum number of frequency samples for adaptive frequency sweep.
  std::size_t adaptive_max_size = 20;

  // Memory required for adaptive sampling convergence.
  std::size_t adaptive_memory = 2;

  // Relative half-width of the frequency intervals around the poles of the PROM narrower
  // than it, which adaptive sampling excludes from the search for the maximum error once
  // the pole has converged to AdaptiveTol times the half-width (0, the default, disables
  // it).
  double adaptive_pole_exclusion = 0.0;

  // Number of frequencies of the sweep, uniformly spaced, at which an adaptive sweep
  // computes the error indicator for adaptive mesh refinement from the PROM, instead of
  // from its HDM samples (0, the default).
  std::size_t adaptive_indicator_samples = 0;

  // With adaptive_indicator_samples > 0, the error indicator is also computed at the
  // resonances of the PROM in the band of the sweep with a quality factor below this value
  // (0, the default: none).
  double adaptive_indicator_max_q = 0.0;

  // Relative frequency distance within which a frequency sweep reuses the coarse-level
  // factorization of the preconditioner computed at an earlier frequency (0 disables it;
  // negative: 0.05 for uniform sweeps and 0 for adaptive ones).
  double coarse_reuse_tol = -1.0;

  // Gram-Schmidt orthogonalization used in PROM construction, separate from linear solver
  // orthogonalization option. Default to CGS2 for higher quality.
  Orthogonalization adaptive_solver_gs_orthog_type = Orthogonalization::CGS2;

  // Return circuit matrices from port with port excitation vectors.
  bool adaptive_circuit_synthesis = false;

  // Domain orthogonalization type for circuit synthesis weight matrix.
  DomainOrthogonalizationWeight adaptive_circuit_synthesis_domain_orthog =
      DomainOrthogonalizationWeight::ENERGY;

  // Write the PROM basis Eₖ, its curl, and the reduced solution coefficients yₖ(ω) at every
  // output frequency, so the fields can be reconstructed offline as E(ω) = Σₖ yₖ(ω) Eₖ and
  // B(ω) = (i / ω) Σₖ yₖ(ω) ∇×Eₖ.
  bool adaptive_save_basis = false;

  // Screening frequencies ν of the anchor solves during circuit synthesis [GHz]
  // (nondimensionalized on input like the sweep frequencies), in ascending order. Each
  // anchor system (K₀ + ν²M) x = b_p is symmetric, and positive definite for any ν > 0 when
  // no port inductance is negative, so that the solve cannot resonate with band or
  // near-degenerate basis modes. The lowest frequency should sit well below the sweep band,
  // so that its anchor is the quasistatic (inductive-limit) response of the port; each
  // other frequency adds the screened response of the port at that imaginary frequency, of
  // the lossless DC-limit model, to the basis. A 0 (default) is replaced on input by one
  // tenth of the lowest sweep frequency.
  std::vector<double> adaptive_circuit_synthesis_anchor_freq = {0.0};

  DrivenSolverData() = default;
  DrivenSolverData(const json &driven);
};

struct EigenSolverData
{
public:
  // Target for shift-and-invert spectral transformation [GHz].
  double target = 0.0;

  // Eigenvalue solver relative tolerance.
  double tol = 1.0e-6;

  // Maximum iterations for eigenvalue solver (for nonlinear problems, the linear or
  // quadratic eigenvalue solver of the hybrid approach, or the SLP solver).
  int max_it = -1;

  // Eigenvalue solver subspace dimension or maximum dimension before restart.
  int max_size = -1;

  // Desired number of eigenmodes.
  int n = 1;

  // Number of modes to write to disk.
  int n_post = 0;

  // Use operator scaling in order to increase numerical robustness.
  bool scale = true;

  // Compute and set a starting vector for the eigenvalue solver.
  bool init_v0 = true;
  bool init_v0_const = false;

  // Minimum quality factor of the eigenmodes searched for in problems with damping (SLEPc
  // only, values <= 0.5 disable the restriction).
  double min_q = 0.54;

  // For adaptive mesh refinement, shift the shift-and-invert spectral transformation of
  // each adaptation iteration from the target into the band of the requested eigenvalues of
  // the previous one (SLEPc Krylov-Schur solver for linear or linearized problems only).
  bool adaptive_shift = true;

  // Constant c for relaxing the linear solver tolerance as the wanted eigenpairs converge
  // (SLEPc Krylov-Schur solver only, 0 disables).
  double linear_relaxation = 0.0;

  // Number of harmonic Ritz vectors of the preconditioned operator, from the first linear
  // solve of each eigenvalue solve, with which the later linear solves are deflated (0
  // disables).
  int linear_deflation = 0;

  // Eigenvalue and linear solver tolerances for the adaptation iterations before the last
  // one, whose eigenvectors only drive the mesh refinement. A value < 0 will use the
  // default (the eigenvalue and linear solver tolerances of the last iteration).
  double intermediate_tol = -1.0;
  double intermediate_linear_tol = -1.0;

  // Orthogonalize basis vectors using a mass matrix inner product, instead of generating
  // using a standard ℓ² (Euclidean) norm.
  bool mass_orthog = false;

  // Eigenvalue solver type.
  EigenSolverBackend type = EigenSolverBackend::DEFAULT;

  // For SLEPc eigenvalue solver, use linearized formulation for quadratic eigenvalue
  // problems.
  bool pep_linear = true;

  // Nonlinear eigenvalue solver type.
  NonlinearEigenSolver nonlinear_type = NonlinearEigenSolver::HYBRID;

  // For nonlinear problems, refine the linearized solution with a nonlinear eigensolver.
  bool refine_nonlinear = true;

  // For nonlinear problems using the hybrid approach, relative tolerance of the linear
  // eigenvalue solver used to generate the initial guess.
  double linear_tol = 1e-3;

  // Upper end of the target range for nonlinear eigenvalue solver [GHz]. A value <0
  // will use the default (3 * target).
  double target_upper = -1;

  // Update frequency of the preconditioner in the quasi-Newton nonlinear eigenvalue solver.
  int preconditioner_lag = 10;

  // Relative tolerance below which the preconditioner is not updated, regardless of the
  // lag.
  double preconditioner_lag_tol = 1e-4;

  // Maximum number of failed attempts with a given initial guess in the quasi-Newton
  // nonlinear eigenvalue solver.
  int max_restart = 2;

  // Maximum number of iterations of each attempt to converge an eigenpair in the
  // quasi-Newton nonlinear eigenvalue solver.
  int nonlinear_max_it = 100;

  EigenSolverData() = default;
  EigenSolverData(const json &eigenmode);
};

struct ElectrostaticSolverData
{
public:
  // Number of fields to write to disk.
  int n_post = 0;

  ElectrostaticSolverData() = default;
  ElectrostaticSolverData(const json &electrostatic);
};

struct MagnetostaticSolverData
{
public:
  // Number of fields to write to disk.
  int n_post = 0;

  // Boundary condition applied to inactive surface current ports during sweeps.
  InactivePortMode inactive_port_mode = InactivePortMode::DEFAULT;

  MagnetostaticSolverData() = default;
  MagnetostaticSolverData(const json &magnetostatic);
};

struct TransientSolverData
{
public:
  // Time integration scheme type.
  TimeSteppingScheme type = TimeSteppingScheme::DEFAULT;

  // Excitation type for port excitation.
  Excitation excitation = Excitation::SINUSOIDAL;

  // Excitation parameters: frequency [GHz] and pulse width [ns].
  double pulse_f = 0.0;
  double pulse_tau = 0.0;

  // Upper bound of time interval [ns].
  double max_t = 1.0;

  // Step size for time stepping [ns].
  double delta_t = 1.0e-2;

  // Step increment for saving fields to disk.
  int delta_post = 0;

  // RK scheme order for SUNDIALS ARKODE integrators.
  // Max order for SUNDIALS CVODE integrator.
  // Not used for generalized α and Runge-Kutta integrators.
  int order = 2;

  // Adaptive time-stepping tolerances for CVODE and ARKODE.
  double rel_tol = 1e-4;
  double abs_tol = 1e-9;

  TransientSolverData() = default;
  TransientSolverData(const json &transient);
};

struct BoundaryModeSolverData
{
public:
  // Operating frequency for mode analysis [GHz].
  double freq = 1.0;

  // Desired number of modes.
  int n = 1;

  // Number of modes to write to disk.
  int n_post = 0;

  // Target effective index for the eigenvalue solver shift-and-invert spectral
  // transformation. When nonzero, the solver searches for modes with effective index near
  // this value. When zero (default), the shift is computed automatically from material
  // properties.
  double target = 0.0;

  // Eigenvalue solver relative tolerance.
  double tol = 1.0e-6;

  // Eigenvalue solver subspace dimension or maximum dimension before restart.
  int max_size = -1;

  // Eigenvalue solver type.
  EigenSolverBackend type = EigenSolverBackend::DEFAULT;

  // Boundary attributes for extracting a 2D cross-section from a 3D mesh. When specified,
  // the mesh must be 3D and a 2D submesh is extracted from these boundary faces. When
  // empty, the mesh must be 2D (current behavior).
  std::vector<int> attributes = {};

  BoundaryModeSolverData() = default;
  BoundaryModeSolverData(const json &bm);
};

struct LinearSolverData
{
public:
  // Solver type.
  LinearSolver type = LinearSolver::DEFAULT;

  // Krylov solver type.
  KrylovSolver krylov_solver = KrylovSolver::DEFAULT;

  // Iterative solver relative tolerance.
  double tol = 1.0e-6;

  // Absolute tolerance (0.0 = disabled).
  double abs_tol = 0.0;

  // Maximum iterations for iterative solver.
  int max_it = 100;

  // Maximum Krylov space dimension for GMRES/FGMRES iterative solvers.
  int max_size = -1;

  // GMRES/FGMRES stop when the residual norm decreased by less than the relative fraction
  // stagnation_tol over the last stagnation_it iterations (0 disables the test).
  int stagnation_it = 100;
  double stagnation_tol = 1.0e-3;

  // Reuse previous solution as initial guess for Krylov solvers.
  int initial_guess = -1;

  // Maximum number of levels for geometric multigrid (set to 1 to disable multigrid).
  // Default is -1 (resolved per problem type in IoData).
  int mg_max_levels = -1;

  // Type of coarsening for p-multigrid.
  MultigridCoarsening mg_coarsening = MultigridCoarsening::LOGARITHMIC;

  // Controls whether or not to include in the geometric multigrid hierarchy the mesh levels
  // from uniform refinement.
  bool mg_use_mesh = true;

  // Number of iterations for preconditioners which support it. For multigrid, this is the
  // number of V-cycles per Krylov solver iteration.
  int mg_cycle_it = -1;

  // Use auxiliary space smoothers on geometric multigrid levels.
  int mg_smooth_aux = -1;

  // Number of pre-/post-smoothing iterations at each geometric or algebraic multigrid
  // level.
  int mg_smooth_it = 1;

  // Order of polynomial smoothing for geometric multigrid, of the pre- and post-smoothers
  // of symmetric V-cycles. One-sided V-cycles smooth once per level at twice this order,
  // scaled by the default order of the level relative to the finest one (see
  // GetOneSidedSmoothOrders).
  int mg_smooth_order = -1;

  // Maximum order of polynomial smoothing for geometric multigrid. If larger than
  // mg_smooth_order, it is used on levels whose operator is nearly positive semi-definite.
  int mg_smooth_order_max = -1;

  // Order of polynomial smoothing in the auxiliary (gradient) space of the distributive
  // relaxation smoother for geometric multigrid. If not positive, the order chosen for the
  // primary space is used.
  int mg_smooth_order_aux = -1;

  // Safety factors for eigenvalue estimates associated with Chebyshev smoothing for
  // geometric multigrid.
  double mg_smooth_sf_max = 1.0;
  double mg_smooth_sf_min = 0.0;

  // Smooth based on 4th-kind Chebyshev polynomials for geometric multigrid, otherwise
  // use standard 1st-kind polynomials.
  bool mg_smooth_cheby_4th = true;

  // Symmetric or one-sided V-cycles for geometric multigrid, which pre-smooth but do not
  // post-smooth (for the GMRES and FGMRES Krylov solvers), or a choice between them on the
  // first two linear solves (see BaseKspSolver::SetAutoMultigridCycle), the default for
  // eigenmode problems.
  MultigridCycle mg_cycle = MultigridCycle::DEFAULT;

  // Use single-precision element matrices for the operator applications to the Chebyshev
  // search directions on the geometric multigrid levels and for the auxiliary space
  // operators (frequency domain and transient simulations, CPU only).
  bool mg_smooth_single = true;

  // Residuals between the primary and auxiliary space smoothers of the distributive
  // relaxation smoother: computed with the operator, updated through the smoother
  // applications, or lagged by one step of the Chebyshev smoother (see
  // DistRelaxationSmoother).
  MultigridAuxiliaryResidual mg_aux_residual = MultigridAuxiliaryResidual::DEFAULT;

  // Exact solves on the patches of the tetrahedra with a minimum dihedral angle below this
  // value (degrees) at the levels of geometric multigrid above the coarsest, together with
  // the coarse-grid correction (0 disables them; negative: 2 degrees for complex-valued
  // operators and 0 for real-valued ones), and the extent of the patches (1: the mesh
  // entities incident to the vertices of the sliver, 0: its own entities, -1: the former
  // unless they are expensive compared with the smoothing of the level, else none).
  double mg_sliver_angle = -1.0;
  int mg_sliver_layers = -1;

  // For frequency domain applications, precondition linear systems with a real-valued
  // approximation to the system matrix.
  bool pc_mat_real = false;

  // For frequency domain applications, precondition linear systems with a shifted matrix
  // (makes the preconditioner matrix SPD).
  int pc_mat_shifted = -1;

  // For frequency domain applications, use the complex-valued system matrix in the sparse
  // direct solver.
  bool complex_coarse_solve = false;

  // Without an explicit ComplexCoarseSolve, the multigrid preconditioner of eigenmode
  // simulations checks the real-valued coarse approximation at setup and switches to the
  // complex-valued system matrix if it is poor (see GeometricMultigridSolver), with the
  // reordering reuse of an explicit complex-valued coarse solve.
  bool complex_coarse_check = true;
  bool complex_coarse_reorder_reuse = true;

  // Drop small entries (< numerical ε) in the system matrix used in the sparse direct
  // solver.
  bool drop_small_entries = false;

  // For problems with PML regions, solver for the subdomain correction on the true DOFs of
  // the PML elements, applied at the finest level of the geometric multigrid
  // preconditioner. The default is resolved in IoData (direct for frequency domain
  // problems with PML regions and multigrid enabled).
  PMLSubdomainSolver pml_subdomain_solver = PMLSubdomainSolver::DEFAULT;

  // Threshold of the PML stretch magnitude max_a |s_a| of an element above which the
  // geometric multigrid smoothers do not update its true DOFs (not shared with other
  // elements), when the PML subdomain correction is used (≤ 0 to disable, all of the PML
  // elements for a threshold in (0, 1]).
  double pml_smoother_threshold = 2.0;

  // Reuse the sparsity pattern (reordering) for repeated factorizations.
  bool reorder_reuse = true;

  // Choose left or right preconditioning.
  PreconditionerSide pc_side = PreconditionerSide::DEFAULT;

  // Specify details for the column ordering method in the symbolic factorization for sparse
  // direct solvers.
  SymbolicFactorization sym_factorization = SymbolicFactorization::DEFAULT;

  // Low-rank and butterfly compression parameters for sparse direct solvers which support
  // it (mainly STRUMPACK).
  SparseCompression strumpack_compression_type = SparseCompression::NONE;

  double strumpack_lr_tol = 1.0e-3;
  int strumpack_lossy_precision = 16;
  int strumpack_butterfly_l = 1;

  // Selective inversion of the distributed fronts of the STRUMPACK coarse solvers: faster
  // solves with a factorization, slower factorizations. Not a configuration key: set from
  // the problem type in IoData::CheckConfiguration.
  bool strumpack_selective_inversion = false;

  // Option to enable 3D process grid for SuperLU_DIST solver.
  bool superlu_3d = false;

  // Option to use vector or scalar Pi-space corrections for the AMS preconditioner.
  bool ams_vector_interp = false;

  // Option to tell the AMS solver that the operator is singular, like for magnetostatic
  // problems.
  int ams_singular_op = -1;

  // Preconditioner-only gauge shift for the London magnetostatic operator: adds
  // london_pc_shift · (1/µ) ∫|A|² outside the London domains to the preconditioner matrix
  // only (operator, solution and extracted inductance unchanged) to lift the residual
  // gradient null space so AMS is SPD-solvable in parallel. Ignored without superconductor
  // sheets, London domains, or the auxiliary smoother.
  double london_pc_shift = 1.0e-1;

  // Option to use aggressive coarsening for Hypre AMG solves (with BoomerAMG or AMS).
  // Typically use this when the operator is positive definite.
  int amg_agg_coarsen = -1;

  // Maximum number of iterations of the AMS solver.
  int ams_max_it = -1;

  // Target number of rows per process for the agglomeration of the coarse levels of the
  // auxiliary space AMG hierarchies of the AMS solver during the solve (0: disabled).
  int ams_agglomeration_target = 2048;

  // Relative tolerance for solving linear systems in divergence-free projector.
  double divfree_tol = 1.0e-12;

  // Maximum number of iterations for solving linear systems in divergence-free projector.
  int divfree_max_it = 1000;

  // Relative tolerance for solving linear systems in the error estimator (negative:
  // max(1e-10, min(1e-4, 1e-2 Model.Refinement.Tol))).
  double estimator_tol = -1.0;

  // Maximum number of iterations for solving linear systems in the error estimator.
  int estimator_max_it = 10000;

  // Use geometric multigrid + AMG for error estimator linear solver preconditioner (instead
  // of entity-block Jacobi or Jacobi).
  bool estimator_mg = false;

  // Compute the error indicator after each solve even without adaptive mesh refinement,
  // which always computes it.
  bool always_error_estimation = false;

  // Enable different variants of Gram-Schmidt orthogonalization for GMRES/FGMRES iterative
  // solvers and SLEPc eigenvalue solver. DEFAULT is MGS for SLEPc and device-dependent for
  // GMRES/FGMRES (see GmresSolver::SetOrthogonalization).
  Orthogonalization gs_orthog = Orthogonalization::DEFAULT;

  LinearSolverData() = default;
  LinearSolverData(const json &linear);
};

struct SolverData
{
public:
  // Approximation order.
  int order = 1;

  // Order above which to use partial assembly instead of full assembly.
  int pa_order_threshold = 1;

  // Include the order of det(J) in the order of accuracy for quadrature rule selection.
  bool q_order_jac = false;

  // Additional quadrature order of accuracy (in addition to 2p or 2p + order(|J|)) for
  // quadrature rule selection.
  int q_order_extra = 0;

  // Device used to configure MFEM.
  Device device = Device::CPU;

  // Backend for libCEED (https://libceed.org/en/latest/gettingstarted/#backends).
  std::string ceed_backend = "";

  // Solver objects.
  DrivenSolverData driven = {};
  EigenSolverData eigenmode = {};
  ElectrostaticSolverData electrostatic = {};
  MagnetostaticSolverData magnetostatic = {};
  TransientSolverData transient = {};
  BoundaryModeSolverData boundary_mode = {};
  LinearSolverData linear = {};

  SolverData() = default;
  SolverData(const json &solver);
};

// Calculate the number of steps from [start, end) in increments of delta > 0, for end >=
// start. Will only include end if it is a multiple of delta beyond start.
int GetNumSteps(double start, double end, double delta);

// Parse a string as a direction vector, returning the direction and coordinate system.
std::pair<std::array<double, 3>, CoordinateSystem>
ParseStringAsDirection(std::string str, bool required = true);

// Validation functions for cross-field checks. Return empty string if valid, otherwise
// return all error messages concatenated.
std::optional<std::string> Validate(const BoundaryData &boundaries);

}  // namespace palace::config

// Forward declare Units for Nondimensionalize functions.
namespace palace
{
class Units;
}  // namespace palace

namespace palace::config
{

// Nondimensionalization functions. Each function nondimensionalizes the fields of the
// given struct using the provided Units.
void Nondimensionalize(const Units &units, RefinementData &data);
void Nondimensionalize(const Units &units, MaterialData &data);
void Nondimensionalize(const Units &units, PMLData &data);
void Nondimensionalize(const Units &units, ProbeData &data);
void Nondimensionalize(const Units &units, CurrentDipoleData &data);
void Nondimensionalize(const Units &units, PlaneWaveData &data);
void Nondimensionalize(const Units &units, ConductivityData &data);
void Nondimensionalize(const Units &units, ImpedanceData &data);
void Nondimensionalize(const Units &units, SuperconductorData &data);
void Nondimensionalize(const Units &units, LumpedPortData &data);
void Nondimensionalize(const Units &units, PeriodicBoundaryData &data);
void Nondimensionalize(const Units &units, WavePortData &data);
void Nondimensionalize(const Units &units, SurfaceFluxData &data);
void Nondimensionalize(const Units &units, InterfaceDielectricData &data);
void Nondimensionalize(const Units &units, EigenSolverData &data);
void Nondimensionalize(const Units &units, DrivenSolverData &data);
void Nondimensionalize(const Units &units, TransientSolverData &data);
void Nondimensionalize(const Units &units, RationalImpedanceData &data);

}  // namespace palace::config

#endif  // PALACE_UTILS_CONFIG_FILE_HPP
