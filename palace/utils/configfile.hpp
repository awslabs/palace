// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_CONFIG_FILE_HPP
#define PALACE_UTILS_CONFIG_FILE_HPP

#include <algorithm>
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

  // Decision 929: an OPTIONAL length of a uniform lumped-port element, measured along its
  // Direction (mesh units at parse, nondimensionalized with the mesh), used instead of the
  // computed mean length; 0 = absent (the computed pair and its mean-length check apply). A
  // LumpedPort key only (no surface current reads it).
  double length = 0.0;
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

struct EdgeRefinementData
{
  // Matching radius used by the edge correction [m].
  double radius = 0.0;

  // Required number of element diameters across the matching radius.
  int elements_per_radius = 0;

  // Extent of the refined tube as a multiple of the matching radius.
  double outer_radius_factor = 2.0;

  // Relative AMR indicator weight for elements entirely inside the replaced core.
  double core_indicator_weight = 0.0;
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

  // Check max_size against the predicted size of the refined mesh (the last solved size
  // scaled by the element growth of the refinement step) and stop before the solve, instead
  // of only against the last solved size (which lets the final solve exceed max_size by the
  // growth of one refinement step). Off by default: upstream's rule, MaxSize checked only
  // against the last solved size (USER decision 1636 (4)); the configuration writers of the
  // fabrication-response workflow set it explicitly.
  bool max_size_predicted = false;

  // Whether or not to perform nonconformal adaptation.
  bool nonconformal = true;

  // Maximum difference in nonconformal refinements between two adjacent elements. Zero
  // implies there is no constraint on local nonconformity.
  int max_nc_levels = 1;

  // Dörfler update fraction. The set of marked elements is the minimum set that contains
  // update_fraction of the total error.
  double update_fraction = 0.7;

  // Element-size floor for AMR marking [m]. An element is eligible for marking only when
  // its size h (the volume-based element size reported as h in the mesh statistics) is at
  // least twice this value, so one refinement of a marked element stays at or above the
  // floor; the Dörfler threshold is computed over the eligible elements only, while the
  // error estimate and the convergence test keep every element. Zero disables the floor.
  double min_element_size = 0.0;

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

  // Interpret a two-dimensional mesh as the (r, z) half-plane of an axisymmetric geometry
  // (x = r >= 0, the axis at x = 0): the electrostatic solve's domain and boundary
  // integrals carry the full-revolution measure 2 pi r, so energies and capacitances are
  // the three-dimensional quantities of the body of revolution. The axis boundary is
  // natural (no boundary condition is required there). Electrostatic problems only
  // (IoData::CheckConfiguration).
  bool axisymmetric = false;

  // Remove high-order curvature information from the mesh.
  bool remove_curvature = false;

  // Convert mesh to simplex elements.
  bool make_simplex = false;

  // Convert mesh to hexahedral elements (using tet-to-hex algorithm).
  bool make_hex = false;

  // Reorder elements based on spatial location after loading the serial mesh, which can
  // potentially increase memory coherency.
  bool reorder_elements = false;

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
  // Excitation index (positive), shared with the ports. An excitation has at most one
  // plane wave.
  int excitation = 0;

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

  // The surface inductance as configured [H/sq], recorded by Nondimensionalize before it
  // scales Ls (0 until then). The impedance-metal rule compares it with its bound
  // ImpedanceMetalMaxInductance: the scaled Ls times its scale can land one unit in the
  // last place above the number the designer wrote. No solve reads it.
  double configured_Ls = 0.0;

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

struct PrescribedPotentialData
{
public:
  // List of boundary attributes on which to impose the spatially varying potential.
  std::vector<int> attributes = {};

  // CSV file containing either an ordered closed polyline as x,y,z,V rows or a
  // triangulated surface as x,y,z,V,triangle rows. Coordinates are in mesh units and
  // potential is in volts.
  std::string data_file = {};

  // Optional boundary attributes held at one volt in the same excitation. This
  // allows one response-matrix basis field to combine a contour trace with an
  // independent conductor voltage.
  std::vector<int> terminal_attributes = {};

  PrescribedPotentialData() = default;
  PrescribedPotentialData(const json &potential);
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

  // Boundary attributes whose geometric perimeter defines the metal edges used for
  // edge-distance postprocessing.
  std::vector<int> edge_attributes = {};

  // Whether to automatically extract the physical metal perimeter associated with this
  // interface from the configured metal boundary conditions.
  bool automatic_edges = false;

  // Boundary attributes whose geometric edge segments are excluded from the metal
  // perimeter used for edge-distance postprocessing.
  std::vector<int> edge_exclude_attributes = {};

  // Explicit 3D segments [x0, y0, z0, x1, y1, z1] (mesh length units) whose coincident
  // perimeter segments are excluded from the metal perimeter used for edge-distance
  // postprocessing (a spatial coupon's FOREIGN edges: present in the geometry, owned by
  // another coupon; decision 282 rule B5). A perimeter segment is dropped when both its
  // ends lie within EdgeExcludeSegmentTolerance of one listed segment.
  std::vector<std::array<double, 6>> edge_exclude_segments = {};

  // Coincidence tolerance of EdgeExcludeSegments [mesh length units]; by default 1e-3 of
  // the smallest matching radius.
  double edge_exclude_segment_tolerance = 0.0;

  // Chord sagittas of EdgeExcludeSegments [mesh length units], parallel to the list (empty:
  // every listed segment straight, sagitta 0). A listed segment that is a CHORD of an arc
  // the coupon mesh builds as the true arc (a Chain: false context arc; decision 656 (3))
  // carries its chord's sagitta: a perimeter point on the arc lies up to the sagitta off
  // the chord, so the coincidence test of a perimeter segment against that listed segment
  // uses EdgeExcludeSegmentTolerance + its sagitta (the decision-611 rule, one tolerance
  // form for straight and curved foreign edges; decision 657 (a)).
  std::vector<double> edge_exclude_segment_sagittas = {};

  // Matching radii for edge-distance postprocessing [m].
  std::vector<double> edge_distances = {};

  // Relative half-width of the smooth transition at each matching radius.
  double edge_distance_smoothing = 0.0;

  // Whether to resolve annular interface energies by physical edge segment.
  bool localize_edge_energy = false;

  // Whether to write per-segment localized energies to surface-Q-edge-local.csv.
  bool save_local_edge_energy = true;

  // Unit normal defining the positive and negative sides and polarization frame for local
  // edge diagnostics. The positive side points from the substrate/process side toward
  // air or vacuum.
  std::optional<std::array<double, 3>> edge_frame_normal = std::nullopt;

  // Optional quadrature-point ownership partition for this interface. Coordinates in the
  // CSV file are in mesh units; Group and Slot select one exhaustive nearest-segment cell.
  std::string ownership_data_file = {};
  int ownership_group = -1;
  int ownership_slot = -1;
  int ownership_quadrature_order = 0;
  // Internal conversion from CSV mesh coordinates to nondimensional coordinates.
  double ownership_coordinate_scale = 1.0;

  // Optional quadrature-level spatial filter (decision 352 follow-up (2)): the energies of
  // this entry are integrated over the quadrature points inside an axis-aligned box and /
  // or the translational cells of segments [x0, y0, z0, x1, y1, z1] (along-range between
  // the segment's perpendicular end cuts, in-plane transverse distance <= region_distance,
  // the plane normal region_normal), mesh length units.
  struct RegionData
  {
    std::optional<std::array<double, 3>> box_min = std::nullopt;
    std::optional<std::array<double, 3>> box_max = std::nullopt;
    std::vector<std::array<double, 6>> segments = {};
    double distance = 0.0;
    std::array<double, 3> normal = {0.0, 0.0, 1.0};
  };
  std::optional<RegionData> region = std::nullopt;

  // Whether to evaluate normal electric flux using a recovered H(div) field. This is not
  // supported for cracked internal boundaries.
  bool flux_recovery = false;

  // Optional geometry-driven refinement around the physical metal perimeter.
  std::optional<EdgeRefinementData> edge_refinement = std::nullopt;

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
  std::map<int, PrescribedPotentialData> prescribed_potential = {};
  std::map<int, WavePortData> waveport = {};
  std::map<int, FloquetPortData> floquetport = {};
  std::map<int, SurfaceCurrentData> current = {};
  PeriodicBoundaryData periodic = {};
  std::map<int, FluxLoopData> fluxloop = {};
  BoundaryPostData postpro = {};

  // Return the boundary attributes of boundary conditions which model a metal sheet: PEC
  // (and Ground), Terminal, PrescribedPotential (with its terminal attributes), Impedance,
  // RationalImpedance, Conductivity and Superconductor boundaries, and the flux loop films.
  // Sorted, unique. The one list of metal sheets: GetSheetAttributes adds the lumped ports
  // and surface current sources to it.
  std::vector<int> GetMetalSheetAttributes() const;

  // Return the boundary attributes of boundary conditions which model sheets carrying a
  // surface current or charge (the metal sheets of GetMetalSheetAttributes, lumped ports,
  // and surface current sources), across which the fields are discontinuous when interior.
  // For these, the error estimator allows discontinuous recovered fluxes, and interface
  // dielectric energies sum the contributions of both faces (when cracked, the faces are
  // exterior boundaries anyway).
  std::vector<int> GetSheetAttributes() const;
  // Donor and receiver attributes of all the periodic boundary pairs.
  std::vector<int> GetPeriodicAttributes() const;

  // Return the boundary attributes of boundary conditions whose faces, where they meet a 2D
  // cross-section of the mesh (the face of a wave port, or the cross-section of a boundary
  // mode problem), become boundary edges of the 2D mesh with their boundary condition (PEC,
  // wave port PEC, impedance, conductivity, rational impedance, and absorbing boundaries).
  std::vector<int> GetCrossSectionEdgeAttributes() const;

  // Return the boundary attributes for which the mesh is cracked when interior, given the
  // value of config::ModelData::crack_bdr_elements.
  std::vector<int> GetMeshCrackAttributes(std::optional<bool> crack_bdr_elements) const;

  BoundaryData() = default;
  // With the plane waves of config["Domains"], there are no S-parameters, and the
  // excitation indices of the ports are kept as given.
  BoundaryData(const json &boundaries, const std::map<int, PlaneWaveData> &plane_wave = {});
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

  // Restart iteration for a partial sweep. 1-based indexing. So 1 <= restart <= nr_freq *
  // nr_excitations.
  std::size_t restart = 1;

  // Error tolerance for enabling adaptive frequency sweep.
  double adaptive_tol = 0.0;

  // Maximum number of frequency samples for adaptive frequency sweep.
  std::size_t adaptive_max_size = 20;

  // Memory required for adaptive sampling convergence.
  std::size_t adaptive_memory = 2;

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
  // the quasistatic model, to the basis. A 0 (default) is replaced on input by one tenth of
  // the lowest sweep frequency.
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
  struct ResponseCorrectionPatchData
  {
    // Coupon-model index and origin of its local frame, in mesh length units.
    int model = 0;
    std::array<double, 3> origin = {};

    // Local coupon coordinate directions in the global frame. AxisU points from the metal
    // into the gap, while AxisV points from the substrate/process side toward vacuum in
    // the canonical straight-edge coupon. AxisW is used by three-dimensional vertex
    // coupons; automatic matching supplies a complete orthonormal frame.
    std::array<double, 3> axis_u = {};
    std::array<double, 3> axis_v = {};
    std::array<double, 3> axis_w = {};

    // Locations of the coupon conductor references in its local frame, in mesh length
    // units. The first fixes the common trace gauge; every additional reference appends
    // one independent V_i - V_1 conductor state.
    std::vector<std::array<double, 3>> conductor_references = {{{0.0, 0.0, 0.0}}};

    // Conductor-consistency probes of an automatically generated translational patch
    // (idfix DESIGN A.1 (c) / C.3, R0-a). conductor_probe_edges: the model's Edges in
    // increasing Offset, each with its lateral offset in the patch frame (mesh length
    // units; the device foot at the origin cross-section), its GapDirection (+1: the gap on
    // the +u side), its canonical conductor label and its LOCAL PIECE
    // (LocalPiecesOfParallelEdges: the metal pieces the GapDirections bound, 1..P in
    // increasing u). conductor_probes: for every edge and both end faces of the
    // longitudinal cell the DEVICE metal point of that edge at the end face (the foot on
    // the edge's claimed segments: the snap onto the device perimeter, arcs included), mesh
    // length units. Both empty for a spatial / vertex patch (its probes are its trace
    // mesh's conductor vertices) and for an explicit patch.
    struct ConductorProbeEdge
    {
      double offset = 0.0;
      int gap_direction = 1;
      int conductor = 1;
      int piece = 1;
    };
    struct ConductorProbe
    {
      std::array<double, 3> point{};
      int edge = 0;      // index into conductor_probe_edges
      int end_face = 0;  // 0 = the cell's begin face, 1 = its end face (along AxisW)
    };
    std::vector<ConductorProbeEdge> conductor_probe_edges;
    std::vector<ConductorProbe> conductor_probes;

    // Internal longitudinal quadrature weight for automatically generated 3D patches.
    // Explicit configuration syntax always uses the default unit weight.
    double weight = 1.0;

    // Internal factor on the patch's DOMAIN correction only (the domain defect in the ft
    // correction, the ff transform and the self-consistent operator): 1 by default; 0 for
    // the cells of a translational stretch lying on a B5-excluded ForeignEdge of the Box +
    // Context coupon whose box contains it (decision 553 sub-class (i)): the coupon's
    // domain matrices integrate the whole box, context metal included, so the cells'
    // domain defect would be counted twice, while rule B5 leaves that edge's within-R
    // SURFACES to the cells (their surface matrices keep `weight`).
    double domain_weight = 1.0;

    // Internal longitudinal cell of an automatically generated 3D translational patch: the
    // interval of its feature portion that this quadrature point integrates, as offsets
    // along AxisW (mesh length units) from the patch origin, so that the cells of one
    // portion tile it exactly (cell boundaries at the cumulative quadrature weights). The
    // surface mortar projects the device trace over the strip of this length (not the
    // dimensionless weight); {0, 0} is a point-in-z patch (2D, spatial models, explicit
    // configuration syntax), whose trace is the projection in the origin's cross-section.
    std::array<double, 2> longitudinal_cell = {0.0, 0.0};

    // Internal identifier for weighted alternatives that interpolate one automatic 2D
    // placement. Their contours intentionally overlap; unrelated placements remain
    // subject to the overlap check.
    int interpolation_group = 0;

    // Internal global metal anchor used to fix the gauge of Maxwell contour voltages.
    // PEC matching may place this inside the conductor. Finite-impedance matching uses
    // the local metal surface because the tangential electric field is not constrained
    // to vanish.
    std::vector<std::array<double, 3>> maxwell_conductor_anchors;
    bool maxwell_reference_is_pec = true;

    // Internal provenance of an automatically generated 3D patch built from the geometry
    // identification: the feature it corrects, the segment portion [s0, s1) (mesh units,
    // from the segment's canonical key origin) its longitudinal quadrature point
    // integrates (vertex and cluster patches carry no portion: segment < 0), the
    // quadrature fraction of that portion and the library-model interpolation weight, so
    // that the patch dry run can be audited against the manifest.
    struct Provenance
    {
      int feature = -1;
      int segment = -1;
      double s0 = 0.0;
      double s1 = 0.0;
      // The maximal contiguous stretch of the feature side along its chain that the
      // portion belongs to (IdentifiedPortion::stretch; -1 for vertex / cluster patches):
      // the unit of the placement's translational-vs-spatial ownership record (decisions
      // 224 / 236), which judges whole stretches, never single cells.
      int stretch = -1;
      // The lateral offset (along the patch AxisU, patch length units) of the side's OWN
      // edge from the patch origin: 0 for a single edge whose cells lie on it, -/+ half
      // the separation for the two sides of a pair (whose cells sit on the midline), the
      // side's offset from the first side for a parallel stack (whose cells sit on the
      // first side). The edge identity of the placement's continuation ownership
      // (decision 252): a side's stretch continues a claim only through its own edge.
      double edge_offset = 0.0;
      // The longitudinal cell's pre-image on the side's OWN segment (decision 537, DESIGN
      // ERRATA-8): the two segment points at the cell's arc-length ends, global
      // coordinates in patch length units. The F-DB-a raw claim of a DomainBoundary
      // translational cell is exactly this interval - the frame reconstruction origin +
      // EdgeOffset AxisU + cell AxisW leaves a pair's / stack's member edge by cell x
      // sin(angle) wherever the sides are not exactly parallel (AxisW follows the partner
      // side's chord, LongitudinalCellOffsets), 8-75 nm on the rerun-2 stack windows
      // against the postprocessor's 1e-3 R tolerance. Set by the features-path placement
      // (has_own_cell); the legacy construction keeps the frame reconstruction.
      std::array<std::array<double, 3>, 2> own_cell{};
      bool has_own_cell = false;
      double quadrature_weight = 1.0;
      double model_weight = 1.0;
      // Longitudinal patches: weight = model_weight x quadrature_weight x (s1 - s0) x
      // side_factor / coupon_depth (side_factor = 1 / sides of a pair or parallel cluster,
      // whose longitudinal measure is the mean of its sides); vertex and cluster patches
      // carry coupon_depth = 0 and weight = model_weight.
      double side_factor = 1.0;
      double coupon_depth = 0.0;
      // The claimed portions of a spatial cluster patch (every other patch carries none):
      // the mesh segment each lies on and its ends as global points (patch length units).
      // The placement's ownership record classifies a translational stretch inside the
      // cluster's box as the continuation of one of these claims (the same segment cut by
      // the claim boundary, or parallel, abutting its end along the chain and extending
      // beyond that end) or as foreign (decision 236).
      struct Claim
      {
        int segment = -1;
        std::array<double, 3> p0{}, p1{};
      };
      std::vector<Claim> claims;
      // A spatial cluster patch of a contract-3 (device-plan) model: the model's support
      // box [x0, y0, x1, y1] and its continuation CHAIN pieces (the Signature's Context
      // entries flagged Chain, arcs chorded), both in the patch's local frame in units of
      // the matching radius (M = identity for a Signature-keyed model). The placement's
      // vertex ownership (decision 282 rule B4): a vertex feature whose vertex lies on a
      // chain piece end inside the box is owned by this coupon. Empty for a legacy
      // (claims-only) model.
      std::array<double, 4> support_box{};
      bool has_support_box = false;
      std::vector<std::array<double, 4>> chain;
      // The model's Chain: false context pieces (the library's ForeignEdges = the coupon
      // qualification's EdgeExcludeSegments, rule B5), same frame and units as `chain`.
      // The placement's foreign-context ownership (decision 553): a translational stretch
      // inside the box on one of these pieces drops its domain correction only; on a chain
      // piece it is owned by the coupon (weight 0).
      std::vector<std::array<double, 4>> foreign;
      // The within-R raw footprint of a VERTEX coupon (corner / junction / endpoint:
      // coupon_depth 0, no claims, no support box) as perimeter sub-segments: the feature's
      // claimed portions (R along each arm) and, for a corner whose second arm was trimmed
      // (decision 394 F1), that arm's [R, s) — the stretch the arm cells lost to the
      // coupon. Empty for every other patch. The F-DB-a accounting (decisions 442 / 454,
      // DESIGN 2.1) keeps the raw within-R energy of these portions when the coupon is a
      // DomainBoundary exclusion (closing the decision-399 MINOR-7 known limit).
      std::vector<Claim> raw_claims;
      // A spatial cluster patch placed on an unmerged mirror-formed configuration by its
      // REQUIREMENT CONTRACT (decision 557 (4); impl-B5 CONTRACT.md section 4): the index
      // of the configuration in the geometry's unmerged-portion topologies
      // (ResponseCorrectionData::mirror_unmerged_portions[].topology; -1 for every other
      // patch), the coupon's reach beyond its planes for the even-extension evaluation of
      // its image half (mesh length units; 0 = the global band) and the per-Edge weights
      // of the model (1.0 a real edge placed on the real portions, 0.0 an image edge never
      // applied to a cell), parallel to the model's Edges. The patch `weight` is the real
      // length fraction RealLengthOverR / (RealLengthOverR + ImageLengthOverR) (the library
      // counts the real half) and `claims` lists the real portions only.
      int mirror_formed_topology = -1;
      double mirror_reach = 0.0;
      std::vector<double> mirror_edge_weights;
      // The conductor-consistency probe snaps of a spatial cluster patch (decision 611 (2),
      // the R1 conductor diagnosis section 6): a conductor vertex of the model's trace mesh
      // whose placed position lies, in the plane of a fitted device arc, within that arc's
      // recorded chord sagitta (MaxChordSagittaOverR x R, plus the arc-fit tolerance
      // kArcFitToleranceOverRadius x R the device vertices sit on the circle within) of
      // the nearest device perimeter segment, that segment being a chord of the arc. The
      // probe is read at its position plus `displacement` (patch length units; the
      // in-plane foot on the chord, the out-of-plane offset unchanged): the gate then
      // tests the knot against the device the solve actually has (the chord polyline),
      // not against the fitted circle the coupon was built on. A probe nearest to a
      // straight segment is never moved. Empty for every other patch.
      struct ProbeSnap
      {
        int vertex = -1;   // trace-mesh vertex (0-based)
        int segment = -1;  // the device segment (chord) snapped onto
        int arc = -1;      // its fitted arc (IdentificationResult::arcs)
        std::array<double, 3> displacement{};
        double distance = 0.0;  // |displacement|
      };
      std::vector<ProbeSnap> probe_snaps;
      // Whether the snaps above were computed: true when the model's trace data (its
      // TraceMesh files, BasisPoints file or constructed basis) was readable at the
      // placement; false for a placed spatial model without it - a discovery PLACEHOLDER
      // (its BasisPoints name a file that does not exist; the geometry-only preflight
      // places it and never solves it). A solve refuses a spatial patch with false: the
      // gate never runs on un-snapped probes silently. True for every other patch.
      bool probe_snaps_computed = true;
    };
    Provenance provenance;
  };

  struct ResponseCorrectionInterfaceData
  {
    int target = 0;
    int coupon = 0;
  };

  struct ResponseCorrectionModelData
  {
    struct OpenContourPathData
    {
      // Zero-based BasisPoints indices ordered from the starting conductor to the ending
      // conductor. Conductor indices are also zero-based internally.
      std::vector<int> indices;
      int start_conductor = 0;
      int end_conductor = 0;
    };

    int idx = 0;

    // Internal automatic-library identity retained for diagnostics and contribution
    // attribution. Explicit models may leave these empty.
    std::string name;
    std::string topology;

    // Matched fabricated- and thin-coupon domain response matrices and optional surface
    // response matrices. Surface matrices are required to emit corrected participations.
    std::string fabricated_matrix;
    std::string thin_matrix;
    std::string fabricated_surface_matrix;
    std::string thin_surface_matrix;

    // Local coupon contour knot coordinates, in mesh length units.
    std::string basis_points;

    // Optional complete spatial matching-surface mesh. Vertices map to a free basis
    // coefficient or a constrained conductor; triangles use one-based vertex indices.
    std::string trace_vertices;
    std::string trace_triangles;

    // Internal (automatic matching, corner family): the basis and trace mesh of an
    // angle-interpolated corner model, CONSTRUCTED at the device's corner angle by the
    // family's trace basis rule (the nodes' knot semantics do not depend on the angle; the
    // knot positions do). When nonempty they replace the BasisPoints / TraceMesh files.
    // Vertices: a basis knot (basis = 1-based BasisPoints index) or a slave vertex (basis
    // 0, parents parent_a / parent_b 1-based, weight_a on parent_a).
    struct ConstructedTraceVertex
    {
      std::array<double, 3> point{};
      int basis = 0;
      int conductor = 0;
      int parent_a = 0;
      int parent_b = 0;
      double weight_a = 0.0;
    };
    std::vector<std::array<double, 3>> constructed_basis_points;
    std::vector<ConstructedTraceVertex> constructed_trace_vertices;
    std::vector<std::array<int, 3>> constructed_trace_triangles;

    // Internal metadata for a three-dimensional vertex coupon. ContourGroups partitions
    // the basis points into independent closed Maxwell voltage contours.
    bool spatial_basis = false;
    std::vector<int> contour_groups;

    // Zero-based BasisPoints indices whose voltage relative to the reference conductor is
    // fixed to zero by PEC. A closed Maxwell contour can start at one of these points
    // without integrating an anchor line through the conductor.
    std::vector<int> zero_trace_indices;

    // Internal (library load, decision 404 D1: the consistent mortar): the constrained
    // metal-band knots of a translational closed-contour coupon whose BasisPoints list only
    // its free knots. The coupon's trace vanishes on the band between them, so they are
    // vertices of the surface-mortar hat basis without a basis coefficient (the adjacent
    // free hats ramp to zero there). Canonical coupon frame, in the units of the
    // BasisPoints file. Empty when the coupon lists them as ZeroTraceIndices, has no band
    // (a strip), or the rule does not apply; consistent_mortar_rule records which.
    std::vector<std::array<double, 3>> consistent_mortar_vertices;
    std::string consistent_mortar_rule;

    // Internal metadata for a three-dimensional coupon whose matching-surface trace mesh
    // carries hats in the interior of the box caps (above / below claimed features much
    // smaller than the box): the number of trailing BasisPoints on no closed contour and
    // no open path. They are trace coefficients like the ring knots (collocated or
    // surface-mortar projection on the explicit TraceMesh); on the Maxwell path each gets
    // its own line from a contour knot of its cap plane (decision 818 R2).
    int interior_trace_count = 0;

    // Internal metadata for contour traces interrupted by independent conductors. Each
    // open path orders a subset of BasisPoints between its two conductor anchors.
    std::vector<OpenContourPathData> open_contour_paths;

    // Number of independent conductor-voltage coefficients appended after the contour
    // coefficients.
    int conductor_state_count = 0;

    // R0-b (idfix DESIGN A.3 (b); decision 1064 (4)): the model's conductor references are
    // ONE PER LOCAL METAL PIECE (Edges[].LocalPiece / PlanViewBoundary[].LocalPiece, or the
    // top-level LocalPieces count of a gap model), not one per canonical conductor label:
    // the conductor-consistency gate then compares a probe with ITS PIECE's reference.
    // False for every model without the leaf (one reference per label, as today).
    bool local_piece_references = false;

    // Mapping from global target interface index to coupon interface index.
    std::vector<ResponseCorrectionInterfaceData> interfaces;

    // Internal (automatic matching): a runtime model interpolated between library coupons
    // that share one basis. When nonempty, each of the four response matrices is the sum
    // over the sources of weight x (that source's matrix) and the paths above are unused.
    // Used for the curvature families (CurvedEdge coupons at several kappa = R / rho plus
    // the straight anchor) whose response is interpolated in kappa.
    struct BlendSourceData
    {
      double weight = 1.0;
      std::string fabricated_matrix;
      std::string thin_matrix;
      std::string fabricated_surface_matrix;
      std::string thin_surface_matrix;
      // The source's magnetic leaves (empty = none): a blend carries the magnetic term only
      // when EVERY source carries them (else electric-only, named MagneticBlendIncomplete).
      std::string magnetic_fabricated_matrix;
      std::string magnetic_thin_matrix;
    };
    std::vector<BlendSourceData> blend;

    // The magnetic (inductive) defect of finite-thickness metal (mx-sc-magnetic DESIGN-v2
    // section 3; USER 1221 D3): OPTIONAL per-model leaves on a Version-3 library. The
    // vacuum twin of the model's electrostatic coupon pair (the same meshes, hats and piece
    // states at eps = 1) gives, by the 2D magnetostatic / electrostatic duality, the
    // magnetic energy within R as a quadratic form of the flux trace: S_m = Q_dom,vac in
    // solver units (no scale leaf). Absent = electric-only = the operator of record,
    // bitwise. The leaf is REFUSED by name when (r1) its basis / piece counts differ from
    // the electric model's, (r2) the twin's recorded Fabrication differs from the
    // library's, (r3) the regenerated electric matrices deviate from the model of record by
    // more than MagneticRules.SameMeshTolerance, (r4) -lambda_min(sym dS_m) / ||dS_m||_2
    // exceeds MagneticRules.PsdRefusalRatio (a value in (PsdFindingRatio, PsdRefusalRatio]
    // is a named FINDING: the leaf is applied; SUPERVISOR ERRATUM 1227).
    struct MagneticLeafData
    {
      std::string fabricated_matrix;
      std::string thin_matrix;
      // MagneticSource: the vacuum twin's provenance as the generator recorded it.
      // The ELECTRIC pair's process parameters the twin was regenerated at (r2).
      double metal_thickness = 0.0;
      double overetch_depth = 0.0;
      double sidewall_angle = 0.0;
      double top_rounding_radius = 0.0;
      double bottom_rounding_radius = 0.0;
      double substrate_permittivity = 0.0;
      // The twin's own domain permittivity (must be 1).
      double vacuum_permittivity = 0.0;
      // The regenerated electric matrices' maximum relative deviation from the model of
      // record (the same-mesh proof, r3); negative = not recorded (refused).
      double electric_regeneration_max_relative_deviation = -1.0;
      // Whether MagneticSource.MeshOfRecordSha256Match records both coupon meshes of the
      // twin as sha256-IDENTICAL to the electric model's meshes of record (decision 1242:
      // the second r3 tier applies only with this proof).
      bool mesh_of_record_identity = false;
      // The twin's BasisPoints count and conductor-state count (r1), and whether its basis
      // file was byte-identical to the model's (r1).
      int basis_point_count = 0;
      int conductor_state_count = 0;
      bool basis_points_identical = false;
      // The catalog reader's refusal (r2 against the library's Fabrication block; a
      // malformed record): empty = none so far.
      std::string catalog_refusal;
    };
    std::optional<MagneticLeafData> magnetic;
  };

  struct ResponseCorrectionData
  {
    enum class UnmatchedPolicy : char
    {
      WARN,
      ERROR
    };

    enum class CorrectionMode : char
    {
      POSTPROCESS_ONLY,
      SELF_CONSISTENT,
      BOTH
    };

    enum class TranslationalDomainCorrection : char
    {
      DISABLED,
      FIXED_TRACE,
      FIXED_FLUX
    };

    enum class TraceCoupling : char
    {
      COLLOCATED,
      SURFACE_MORTAR
    };

    // Three-dimensional patch construction: from the geometry identification's feature
    // list (every matched feature becomes its patches, an unmatched feature is omitted
    // alone) or the legacy per-interface-group classification, kept for comparison only.
    enum class PatchConstruction : char
    {
      FEATURES,
      LEGACY
    };

    // Optional fabrication-process response library. When specified, Palace extracts and
    // classifies the target edges and constructs models and patches automatically.
    std::string library;

    // Optional interface filter for automatic library matching. An empty list selects all
    // typed dielectric interfaces with edge-distance postprocessing enabled.
    std::vector<int> target_interfaces;

    // Behavior when the process library does not contain a model for a detected local
    // edge topology.
    UnmatchedPolicy unmatched_policy = UnmatchedPolicy::WARN;

    // Automatic three-dimensional patch construction (Features by default).
    PatchConstruction patch_construction = PatchConstruction::FEATURES;

    // The developer switch of the v1 default path ("Developer", default false): a parked
    // option of the correction (the self-consistent path and the other options set aside
    // for v1, which corrects by post-processing only) is refused by name without it.
    bool developer = false;

    // The one developer switch of identification v2 ("IdentificationV2", default false;
    // needs "Developer": true): set by the parser, read only by identv2::SwitchOn
    // (palace/models/identificationv2.hpp). Not a parked option: not in developer_options.
    bool identification_v2 = false;

    // Where identification v2 places its stored 3D models after the solve
    // ("StoredModelPlacing"): BY_ENERGY, where the run's own solved field says they matter
    // (palace/models/identificationv2servingplacing.hpp), or ALL. The default is the one
    // named constant kStoredModelPlacingDefault; the texts that state it follow it by hand:
    // scripts/schema/config-schema.json (the key's "default" and its description),
    // docs/src/reference.md (the key's paragraph) and the key's CHANGELOG entry; one unit
    // check pins it (test-identificationv2servingplacingpass.cpp, "the run's setting").
    enum class StoredModelPlacing : char
    {
      BY_ENERGY,
      ALL
    };
    static constexpr StoredModelPlacing kStoredModelPlacingDefault =
        StoredModelPlacing::BY_ENERGY;
    StoredModelPlacing stored_model_placing = kStoredModelPlacingDefault;

    // The driven sweep's corrected points on identification v2's route
    // ("CorrectedFrequencies", GHz): empty (the key absent), every post-processed point;
    // else the named sample frequencies, matched and snapped to the sweep's samples as
    // "Save" is, and their sample indices in corrected_indices (sorted; SolverData). The
    // other points are not served: their corrected cells read NaN, named and counted
    // (palace/models/identificationv2maxwellrun.hpp). A driven run only (IoData).
    std::vector<double> corrected_frequencies;
    std::vector<std::size_t> corrected_indices;
    // The tolerance (GHz) of a named frequency's match to a sweep's sample, as the sweep's
    // own frequency comparisons: the match at load (SolverData) and the check that a
    // post-processed point is the sample of its index (identv2::AddDrivenSweepPoint).
    static constexpr double kCorrectedFrequencyTolerance = 1.0e-9;
    // True when the key is absent or names the sweep's sample `index`.
    bool CorrectsSample(std::size_t index) const
    {
      return corrected_frequencies.empty() ||
             std::binary_search(corrected_indices.begin(), corrected_indices.end(), index);
    }

    // The old route's keys this block gives ("Magnetic", "ConductorConsistency",
    // "TraceCoupling", "MortarOversampling", "SolveTol", "AllowElectricOnlyFallback"),
    // in that order: an eigenmode or driven run holding identification v2's route refuses
    // them by name at load (identv2::MaxwellRouteRefusalAtLoad); presence, not value.
    std::vector<std::string> old_route_keys;

    // The parked options this block selects, in the order the parser met them (with the
    // switch on): printed in one log line and recorded in palace.json as
    // SurfaceResponse.Developer. Mutable: the mesh load and the library read append the
    // options they meet (DEVELOPER OPTIONS (mesh) / (library)).
    mutable std::vector<std::string> developer_options;

    // The mismatches between this block's configuration and its library that the run
    // TOLERATES (palace/models/surfaceresponselibrarycheck.hpp: inside the rule on the
    // estimated effect; beyond it the run stops, with no override), written by the check at
    // load and by the substrate check after the mesh, read by the per-iteration table (one
    // flags word on every affected row) and palace.json (SurfaceResponse.LibraryMismatch).
    // Empty without a tolerated mismatch: then no output names it. Mutable as
    // developer_options.
    struct LibraryMismatchRecord
    {
      struct Entry
      {
        std::string quantity, entry;
        double config_value = 0.0, library_value = 0.0, mismatch = 0.0;
        // The estimated effect on a corrected value, per affected Type (MA, MS, SA).
        std::map<std::string, double> effect;
      };
      std::vector<Entry> entries;
      // Per Type: the largest summed effect over that Type's target interfaces.
      std::map<std::string, double> effect_per_type;
      // The target interface indices with a nonzero summed effect.
      std::vector<int> interfaces;
      bool Empty() const { return entries.empty(); }
    };
    mutable LibraryMismatchRecord library_mismatch;

    // The keys of a parked option the block states without selecting the option (SolveTol
    // or TranslationalDomainCorrection without a self-consistent solve, MortarOversampling
    // without the surface-mortar coupling): not read; IoData names them in one warning.
    std::vector<std::string> ignored_keys;

    // Select postprocessing-only fixed-trace/fixed-flux evaluation (the default), a
    // self-consistent corrected solve, or both. SelfConsistent and Both (the historical
    // default) need the developer switch.
    CorrectionMode correction_mode = CorrectionMode::POSTPROCESS_ONLY;

    // Relative tolerance for an optional self-consistent corrected-field solve. The raw
    // field solve continues to use Solver.Linear.Tol.
    double solve_tol = 1.0e-6;

    // Coupling used by translational coupon families in the self-consistent domain
    // operator. Disabling this coupling leaves their fabricated surface response active
    // while avoiding subtraction of an independently discretized thin coupon operator.
    TranslationalDomainCorrection translational_domain_correction =
        TranslationalDomainCorrection::FIXED_TRACE;

    // Map the global field into coupon trace coefficients either by the historical point
    // collocation or by an L2 projection on a matching-surface mortar. The latter is
    // uniformly bounded under mesh refinement and is intended for self-consistent use.
    TraceCoupling trace_coupling = TraceCoupling::COLLOCATED;

    // Integer quadrature refinement factor for experimental surface-mortar traces.
    int mortar_oversampling = 2;

    // Write the energies of every applied patch (surface-response-patch-energy.csv, the
    // per-patch rows of surface-response-model-energy.csv). Electrostatic only; off by
    // default so that every existing output is unchanged.
    bool patch_energy = false;

    // ConductorConsistency (the identification fix round, idfix DESIGN A.1 (c) / B.3 /
    // SUPERVISOR AMENDMENT 3; decisions 1062 / 1064): the conductor-consistency gate runs
    // on BOTH paths (electrostatic and Maxwell) for every placed patch of every model
    // class. RecordOnly (default false) is the DIAGNOSTIC opt-out: the gate records every
    // reading and verdict but EXCLUDES nothing (every patch keeps its weight) and the run
    // prints a DIAGNOSTIC banner; the frozen rule admits it only for the ITEM-0 test's T2
    // leg and the hardening fixtures (B.4 (F)): a run of record with it set is refused by
    // the comparator, never by this reader.
    bool conductor_consistency_record_only = false;
    // Exclusion (lane ccpx; decisions 2226 / 2229): where a conductor-consistency exclusion
    // acts. PerExcitation (the default): at the excitation whose own test fails, and there
    // only (every patch is tested again at every excitation). Sticky: the legacy rule of
    // the records (weight 0 from the excluding excitation on; a weight-0 patch is not
    // tested again), with which every output is the former one.
    enum class ConductorConsistencyExclusion
    {
      PER_EXCITATION,
      STICKY
    };
    ConductorConsistencyExclusion conductor_consistency_exclusion =
        ConductorConsistencyExclusion::PER_EXCITATION;
    // ControlFlipProbePiece (mx-sc-magnetic Phase 3 (a), DESIGN-v2 a.3; supervisor decision
    // 1292 (B)): a DIAGNOSTIC CONTROL, not a modelling option. Every entry flips the LOCAL
    // PIECE label of one model edge's conductor-consistency probes at the probe
    // construction (the level both gates read), so that the dual gate's discrimination of a
    // one-label mis-mapping is measured on a device (decision 1256). Admitted ONLY with
    // RecordOnly true (refused by name otherwise); a Model / Edge that does not exist is
    // refused (no silent no-op); printed on the gate line and recorded as a CONTROL. Absent
    // = bitwise.
    struct ControlFlipProbePieceData
    {
      std::string model;
      int edge = -1;
      int piece = -1;
    };
    std::vector<ControlFlipProbePieceData> control_flip_probe_pieces;
    // ControlStateAnchorSetbackOverR (mx-sc-magnetic Phase 3 (a); supervisor decision
    // 1302): a DIAGNOSTIC CONTROL, not a modelling option. The MAGNETIC chain trace's
    // conductor-path anchor lines (the STATE operand of the dual gate) start from the
    // patch's conductor anchors SET BACK into their piece by this fraction of R (the probe
    // form's generic setback + sheet nudge) instead of the edge anchors; the electric lines
    // are untouched. Admitted ONLY with RecordOnly true and CorrectionMode PostprocessOnly
    // (the term is NOT of record under it; refused by name otherwise); in (0, 1]; negative
    // = absent = bitwise.
    double control_state_anchor_setback_over_r = -1.0;

    // The magnetic (inductive) defect (mx-sc-magnetic DESIGN-v2 section 3; USER 1221 D3):
    // AllowElectricOnlyFallback (default false): a model whose magnetic leaf is REFUSED by
    // rule r1 / r2 / r3 continues ELECTRIC-ONLY (named in the records) instead of aborting.
    // An r4 refusal (SUPERVISOR ERRATUM 1227: -lambda_min / ||dS_m|| above the library's
    // PsdRefusalRatio) always continues electric-only by name; a library without magnetic
    // leaves never reads this key.
    bool allow_electric_only_fallback = false;
    // Magnetic (decision 1229 Q1 (i)): false = the library's magnetic leaves are NOT read
    // for this run, so the electric-only self-consistent result of the SAME library can be
    // reproduced (bitwise with the leaf-less library: no new column / file). The parser's
    // default is the developer switch (CUT-PLAN step 5c: without it the leaves are never
    // read); "Magnetic": true needs the switch.
    bool magnetic_leaves = true;
    // MagneticRules of the library (Version 3, top level; written by
    // attach_magnetic_leaves.py from the Phase-0 calibration, SUPERVISOR AMENDMENT 1202 /
    // ERRATUM 1227): the r3 same-mesh tolerance (the regenerated electric matrices' maximum
    // relative deviation; R3_TOL = 1e-12 measured), the r4 FINDING ratio (R4_TOL = 1e-2)
    // and the r4 REFUSAL ratio (R4_REFUSE, provisionally 0.1; fixed by the Phase-2 mismatch
    // control). Library-level, never compiled constants.
    struct MagneticRulesData
    {
      double same_mesh_tolerance = 1.0e-12;
      // Decision 1242 (the r3 TWO-TIER): the same-mesh tolerance applied to a twin whose
      // MagneticSource.MeshOfRecordSha256Match proves both meshes identical to the model's
      // meshes of record (a cross-binary / cross-rank electric regeneration deviates at the
      // rounding level, 1e-13..1e-11 measured in Phase 0, never at the different-mesh
      // level 8e-5). Negative = absent: SameMeshTolerance applies everywhere.
      double same_mesh_tolerance_with_mesh_identity = -1.0;
      double psd_finding_ratio = 1.0e-2;
      double psd_refusal_ratio = 0.1;
      // Decision 1251 (mx-sc-magnetic Phase 2, INTERIM): the tolerance of the MAGNETIC
      // conductor-consistency gate (the dual R0-a gate) as a library parameter. Negative =
      // absent: the electric gate's kConductorConsistencyTolerance (0.02) applies, bitwise
      // as before. The dual gate's probe line integrals read the discretisation error of
      // the singular edge field on a device (ratio medians 7.1e-2 / 3.7e-2 / 2.3e-2 at
      // p = 2 / 3 / 4 on the (ii) stub), so a library sets the tolerance it has calibrated;
      // the probe form itself is OI-MAGNETIC-DUAL-GATE-PROBE-DISCRETISATION (Phase 3).
      double conductor_consistency_tolerance = -1.0;
      // The PER-ORDER form of the same leaf (USER 1308 U-1, decision 1309 Q3;
      // OI-MAGNETIC-DUAL-GATE-3D-ENCLOSED-FLUX): ConductorConsistencyTolerance may be an
      // object {"3": t3, "4": t4, ...} keyed by the solve's Order; the value of the run's
      // order applies, an order ABSENT from the object is REFUSED by name (the dual gate's
      // deviation is the 3D driven field's enclosed flux between two flux paths, ~3 % at
      // p3 / 1.5 % at p4 on the (ii) stub, so the tolerance is calibrated per order: 1.25 x
      // the measured LIFTED mode-1 maximum). Empty = the scalar form above.
      std::map<int, double> conductor_consistency_tolerance_by_order;
      // The PROBE FORM of the dual gate (mx-sc-magnetic Phase 3 (a); decisions 1256 / 1284
      // Q-1 / 1292; OI-MAGNETIC-DUAL-GATE-PROBE-DISCRETISATION): the magnetic probe legs
      // are LIFTED off the sheet and SET BACK from the singular edges (A_z is constant on a
      // PEC piece, so the flux path from the anchor's piece to the probe's piece reads the
      // same continuum value along any current-free path). Library leaves, never compiled
      // constants (ERRATUM 1227): ProbeLiftOverR = h_m / R (the horizontal leg's height),
      // ProbeSetbackOverR = s / R (both the probe end and the anchor end are set back INTO
      // their piece), ProbeSetbackWidthFraction = the per-piece cap s <= fraction x the
      // piece's local metal width, ProbeSheetNudgeOverR = eps / R (the sheet points nudged
      // to the vacuum side so the locator resolves the vacuum-side element),
      // ProbeBandHeights = the Gauss-height count (1 = LIFTED at h_m; >= 2 = BAND: the
      // reading averaged over that many Gauss heights in [h_m / 2, 3 h_m / 2]). FLAT =
      // ProbeLiftOverR 0 AND ProbeSetbackOverR 0 = the electric legs verbatim (the Phase-2
      // form, kept as the comparison form of record, R-MAG-11).
      double probe_lift_over_r = 0.5;
      double probe_setback_over_r = 0.5;
      double probe_setback_width_fraction = 0.45;
      double probe_sheet_nudge_over_r = 1.0e-6;
      int probe_band_heights = 1;
      // The STATE-ANCHOR SETBACK of the magnetic TERM (R-MAG-17; USER 1308 U-2, decision
      // 1309): the magnetic chain's conductor-path anchor / end / return lines start from
      // the patch's conductor anchors SET BACK s_a = StateAnchorSetbackOverR x R into their
      // piece (the probe form's generic rule, ProbeSetbackWidthFraction and
      // ProbeSheetNudgeOverR apply) on every translational magnetic patch: the chain's
      // flux states, the dual gate, the D6 shift and the self-consistent dK all read the
      // set-back lines. Measured on the (ii) stub: the edge-anchored states carry a
      // state-side edge error of +0.06..+0.08 pt of the D6 shift (prereg/iii-addendum-1,
      // decision 1305). 0 = the LEGACY edge anchors (every library of record without the
      // leaf: bitwise); the form of record going forward is 0.5, written explicitly.
      double state_anchor_setback_over_r = 0.0;
      // Decision 1323 (the (b) W06 line): a conductor anchor of a translational patch is
      // the DEVICE's edge point (a DCG pair's {e1, e2}, a cluster's edge-0 point) while the
      // patch's conductor_probe_edges carry the feet of the device sides at the origin
      // cross-section; the two differ by roundoff or by the local geometry (a tapered or
      // curved pair), and an anchor a hair inside the gap has no metal piece. An anchor
      // within StateAnchorEdgeToleranceOverR x R of an edge offset is ON that edge (the
      // nearest one): its piece = the edge's piece and the setback is measured from the
      // EDGE offset; beyond the tolerance the anchor must lie in a metal piece (refused
      // by name otherwise). Applies to the magnetic term's state anchors when
      // StateAnchorSetbackOverR > 0 and to the LIFTED probe form's anchor end when
      // ProbeSetbackOverR > 0 (decision 1334; a library with both setbacks 0 is bitwise).
      // CONDITION 1 of 1323: tolerance x R < half the narrowest model gap / width
      // (asserted at load when either setback is in effect) so that no anchor snaps across
      // a gap.
      double state_anchor_edge_tolerance_over_r = 0.1;
      // COMPUTED at load (not a leaf): the narrowest Separation / cluster gap over the
      // library's magnetic models in units of R (-1 when the library has none); recorded.
      double state_anchor_min_gap_over_r = -1.0;
    };
    MagneticRulesData magnetic_rules;

    // Diagnostics.ExclusionEnergy (OI-COVERAGE-EXCLUSION-ENERGY, idfix DESIGN section 8;
    // decisions 1064 (2) / 1072 Q3 / 1074 / 1076): write
    // surface-response-exclusion-energy.csv = the raw field's within-R energy per exclusion
    // class (the identification's classes by name, CornerArmTrim, Unclaimed-other,
    // UnprobedModels, MaxwellPatchExcluded, + Claimed and Total) x interface type x source
    // / cycle, on both paths, partitioned against the CLASSIFIED edge tree (every metal
    // edge segment, physical or not: the field near a fold / non-manifold / truncation /
    // port edge is attributed to that edge; every OTHER energy table reads the PHYSICAL
    // tree and attributes it to the nearest physical edge). OFF by default: the partition
    // costs one surface integral per class and interface (+ the Total row), measured at
    // +0.066 s per Maxwell measurement on the S1 stage-1 window = +45 % of its postprocess
    // categories, above decision 1076's 10 % bar, so the stage E / F configurations turn
    // it on.
    bool exclusion_energy = false;

    // Diagnostics.WithinRVolumeEnergy (mx-sc-magnetic Phase 3 (b) COL-3, R-MAG-15; the
    // census of the spatial families' magnetic energy for the (A)-3D decision): per placed
    // patch the DEVICE FIELD's energies by a VOLUME integral over the patch's own box (a
    // translational patch: the model's edge span +- R laterally, +- R normally, its cell
    // longitudinally; a spatial patch: its support box x [-R, R]) at quadrature-point
    // resolution (a quadrature point is in or out: the box faces are resolved to ~h, an
    // ESTIMATE for a share census, not a trace form), written per patch into
    // surface-response-patch-energy.csv (`within-R magnetic energy (J)`, `within-R electric
    // energy (J)`, `within-R volume (m^3)`). Requires PatchEnergy. OFF by default: bitwise
    // off (one pass over the mesh per measurement when on).
    bool within_r_volume_energy = false;

    // Diagnostics.UncoveredFeatureEnergy (diagnostic-only lane designc-miss, decision 1567
    // (b); the Maxwell drivers only): the raw field's within-R energy of the uncovered
    // requirements (the rows of surface-response-uncovered-energy.csv) split per type by
    // the FEATURE whose portion holds the nearest perimeter foot, written to
    // surface-response-uncovered-feature-energy.csv; per (type, interface) the rows sum to
    // the uncovered-energy row of the raw field. OFF by default: bitwise off (one
    // quadrature pass per interface and measurement when on).
    bool uncovered_feature_energy = false;

    // Coverage (lane L1, decision 1634 (4); DESIGN-v2 s4.5): the coverage outputs' config
    // block. The two bars are INTERIM placeholders (the coverage gate in force's
    // BuildTarget and MaxUncoveredShare; validation track, PREREG-L1B). Policy (lane L4,
    // decision 1829; USER 1636 (2)): WARN prints every corrected value with the banner;
    // MARK_NOT_APPLIED prints a corrected value built from a cell whose coverage status is
    // marked (IsCoverageStatusMarked) as nan and moves the value to an appended "partial
    // (uncovered part raw)" column; the writers read the per-cell status, the accumulators
    // never read the policy, and no computed number changes. ValidatedRegime = the optional
    // sidecar file of the validated correction-factor ranges per Type and excitation class
    // (absent: every cell reads regime NO-RANGE).
    struct CoverageData
    {
      enum class Policy : char
      {
        WARN,
        MARK_NOT_APPLIED
      };
      // THE default policy (one constant: the member initializer and the absent-key parse
      // read it). WARN until the USER closes stage F (decision 1637 (b)); the flip to
      // MARK_NOT_APPLIED is this line, the schema default, the docs sentence and the
      // baselines whose corrected columns change by design.
      static constexpr Policy kDefaultCoveragePolicy = Policy::WARN;
      Policy policy = kDefaultCoveragePolicy;
      double max_uncovered_share = 0.05;
      double build_target = 0.02;
      std::string validated_regime;
    };
    CoverageData coverage;

    // Resolution (lane rescensus-product, decision 1817; ruling 1819): the edge-resolution
    // census of the correction's trace contour (surface-response-resolution.csv, the
    // palace.json block SurfaceResponse.Resolution, the PREFLIGHT line and the banner). ON
    // by default whenever the correction is on (a check that is off prevents nothing);
    // outputs only. BarsFile = an optional bars file for the run's matching radius (absent:
    // the built-in INTERIM bars, valid at R = 1.9 um only; any other radius reads NO-BARS);
    // a file of another radius than the run's is a config error.
    struct ResolutionData
    {
      bool enabled = true;
      std::string bars_file;
    };
    ResolutionData resolution;

    // Diagnostics.Directory (decision 1685; lane diagdir DESIGN section 2): the directory,
    // relative to Problem.Output, of the heavy per-patch tables whose rows scale with the
    // applied patch count (surface-response-patches.csv, surface-response-patch-energy.csv,
    // surface-response-traces.csv, surface-response-patch-loops.csv): written there with
    // the same names and bytes, so that a tool which collects the top-level CSV / JSON
    // files of the output directory leaves them out. Empty (the key absent, the default) =
    // every file at the top level, as before. A single directory name; under AMR each
    // iterationNN/ folder gets its own copy of the directory (SaveIteration moves it like a
    // file).
    std::string diagnostics_directory = "";

    // Diagnostics.ConductorConsistencyRecords (decision 1685): where the Records array of
    // SurfaceResponse.Diagnostics.ConductorConsistency (one entry per tested patch and
    // excitation) goes. DIRECTORY (the default since the v1 cut, CUT-PLAN step 6: a chip's
    // records would make palace.json GBs): the file
    // surface-response-conductor-consistency-records.json in Diagnostics.Directory, else in
    // the directory conductor-consistency/ of the output, with the array at the same key
    // path and in the same text; palace.json then lacks only that member (TestedPatches,
    // the record count, and the gate's summary stay). METADATA: palace.json, as before.
    enum class ConductorConsistencyRecordsOutput
    {
      METADATA,
      DIRECTORY
    };
    ConductorConsistencyRecordsOutput conductor_consistency_records =
        ConductorConsistencyRecordsOutput::DIRECTORY;

    // GeometryFailurePolicy (readiness hardening, USER decision 1000 (b), supervisor 1001):
    // what a run does when the DEVICE GEOMETRY reaches a converted former-abort site of the
    // identification / placement (a valid config and library). RecordRaw: the affected
    // feature / patch / segment is excluded, its raw within-R energy stays in the raw term
    // and the run continues with a named GeometryFallbacks record + a LOW-confidence banner
    // (never silent). FailClosed: the same records are collected and the run aborts at the
    // end of the configuration with their summary (the preflight writes its manifest
    // first). Absent = the run-mode default: RecordRaw on a solve, FailClosed on the
    // preflight.
    enum class GeometryFailurePolicy : char
    {
      RECORD_RAW,
      FAIL_CLOSED
    };
    std::optional<GeometryFailurePolicy> geometry_failure_policy = std::nullopt;
    // The identification's knife-edge census (three extra identification passes at the band
    // radii; Diagnostics.KnifeEdgeCensus): absent = on for --surface-response-preflight,
    // off for a solve run (the solve reads the preflight's); set = as given (DESIGN section
    // 9 (i) of the identification fix round). Diagnostic only.
    std::optional<bool> knife_edge_census = std::nullopt;
    // PreflightOnly: the run is the surface-response preflight, exactly what the
    // command-line option --surface-response-preflight selects, for front ends that start
    // Palace without options. Read from the block of the configured problem type; default
    // false.
    bool preflight_only = false;

    // ImpedanceMetalRule (decisions 2006 / 2012 / 2206; CUT-PLAN step 3): OFF = no new
    // object, file, column or line; RECORD (a developer option) = the measuring-only mode:
    // the operator of record is built and evaluated as under OFF, and a CANDIDATE (what the
    // rule would give: the library's film metals served as perfect conductors) is written
    // to separate files marked "CANDIDATE: NOT OF RECORD". APPLY (decision 2206 (a);
    // DESIGN-APPLY) = the serving route: the operator of record itself serves perfect
    // conductors and purely inductive Impedance sheets (Rs = 0, Cs = 0, configured Ls
    // within impedance_metal_max_inductance) by the perfect-conductor models; no candidate
    // is built and no law reading is taken; inert on a run without an Impedance boundary.
    // The default is the configuration's: APPLY in Solver.SurfaceResponseCorrection, OFF in
    // Solver.Electrostatic.ResponseCorrection (ResponseCorrectionBlock); OFF in code.
    enum class ImpedanceMetalRule : char
    {
      OFF,
      RECORD,
      APPLY
    };
    ImpedanceMetalRule impedance_metal_rule = ImpedanceMetalRule::OFF;
    // ImpedanceMetalMaxInductance (APPLY only; H/sq, SI, never nondimensionalized): the
    // upper end of the configured Ls that APPLY serves (inclusive); an inductive sheet
    // above it is not served (raw) and the run says so. The default is the validated bound
    // (lane bench-driven-ls part 3: twice the designers' value of record 4.5e-14 H/sq); a
    // larger value is a developer option.
    static constexpr double kDefaultImpedanceMetalMaxInductance = 9.0e-14;
    double impedance_metal_max_inductance = kDefaultImpedanceMetalMaxInductance;
    bool impedance_metal_max_inductance_given = false;
    // ImpedanceMetalFilmOverrides (a developer option): per metal boundary attribute, serve
    // (true) or do not serve (false) it as the library's film (ruling 2012): RECORD in
    // either direction, whatever its law; APPLY un-serves any metal, and serves only what
    // the rule serves by default (any other Serve true is refused at set-up). Every
    // override is printed.
    struct ImpedanceMetalFilmOverrideData
    {
      std::vector<int> attributes;
      bool serve = true;
    };
    std::vector<ImpedanceMetalFilmOverrideData> impedance_metal_film_overrides;
    // Filled by the automatic 3D construction of an impedance-metal-rule CANDIDATE operator
    // only (empty on every operator of record): the law status of every identified feature
    // (index = feature id; palace::ImpedanceLawStatus codes, every rank) and the rows of
    // the candidate features table (the root's).
    std::vector<signed char> impedance_law_feature_status;
    struct ImpedanceLawFeatureData
    {
      int feature = -1;
      // `model`: the model that corrects the feature (matched and placed); empty when the
      // feature has none (Missing).
      std::string type, device_law, status, override_status, device_hash, served_hash,
          model;
      double length = 0.0;
      // The device law named by `device_law` includes an Impedance sheet (served or not).
      bool impedance_sheet = false;
    };
    std::vector<ImpedanceLawFeatureData> impedance_law_features;
    // DomainBoundary rule (decisions 442 / 454 / 455; boundary-cut DESIGN 2.2): the
    // mirror-extended identification across the planar NATURAL vertical truncation planes
    // (window cuts, symmetry planes, natural outlines). Mirror = "Natural" (default): the
    // metal perimeter within BandOverR x R of every such plane is reflected into the
    // identification input, the features formed with the images (a 2 theta corner at an
    // oblique meeting, a 2 d strip / gap at a parallel edge, nothing at a straight
    // perpendicular meeting) are modelled with the trace taken by even extension
    // (mirror-point evaluation) and the real half integrated; "Off": no mirror (every
    // cut-crossing patch is a DomainBoundary exclusion). F-DB-a (the raw claim of an
    // excluded patch is never dropped) has no switch.
    enum class DomainBoundaryMirror
    {
      NATURAL,
      OFF
    };
    DomainBoundaryMirror domain_boundary_mirror = DomainBoundaryMirror::NATURAL;
    double domain_boundary_band_over_radius = 3.0;

    // Legacy-contract aliases resolved by the matching pass (USER decision 283): a
    // library model used for a contract-3 key the library lists explicitly as its alias
    // (the feature ids, the aliased key, the verified context digest, the recorded
    // reason); carried into the operator record (SurfaceResponse.Diagnostics) and the
    // geometry cache.
    struct LegacyContractAliasData
    {
      std::string model;
      std::string key;
      std::string context_digest;
      std::string reason;
      std::vector<int> features;
    };
    std::vector<LegacyContractAliasData> legacy_contract;

    // Per-case span-cap allowances (block (b) DESIGN section 3 (a) / A4, decision 303):
    // SpatialSupport.SpanCapAllowances[] of the response correction — the plan span cap of
    // one approved closed feature keyed by its embedded claims-only signature (verbatim
    // from the preflight inventory's SpatialSupport.ClaimsSignature), resolved by the
    // identification's quantum near-match before any box. Validated by the identification
    // (SpanCapOverR >= the default cap; no two allowances within 8 quanta).
    struct SpanCapAllowanceData
    {
      std::string claims_signature;  // the serialised signature object (parsed downstream)
      double span_cap_over_R = 0.0;
      std::string label;
      std::string reason;
      std::string approval;
    };
    std::vector<SpanCapAllowanceData> span_cap_allowances;

    // Quantum near-matches resolved by the matching pass (block (b) DESIGN section 4,
    // decision 303): a SpatialEdgeCluster model applied for a feature key within
    // kClusterQuantumNearMatchMaxQuanta signature quanta of the model's key (the feature
    // ids, both keys, the number of differing numbers); carried into the operator record
    // (SurfaceResponse.Diagnostics) and the geometry cache.
    struct QuantumNearMatchData
    {
      std::string model;
      std::string model_key;
      std::string feature_key;
      double max_delta_quanta = 0.0;
      int differing_numbers = 0;
      std::vector<int> features;
    };
    std::vector<QuantumNearMatchData> quantum_near_match;

    // Mirror band (boundary-cut DESIGN 2.2; decisions 442 / 454): the truncation planes of
    // the device (n . x = c, n outward; Status Natural mirrors, Unsupported / NonPlanar do
    // not) and the Identification.Diagnostics.MirrorBand record (JSON text); carried into
    // the operator record and the geometry cache. The classification of the placed
    // patches (Applied / Mirrored / DomainBoundary) and the mirror-point evaluation of the
    // trace samples read the planes.
    struct MirrorPlaneData
    {
      int attribute = 0;
      std::array<double, 3> normal{};
      double offset = 0.0;
      std::string status;
      std::array<double, 3> box_min{}, box_max{};  // the plane's faces' bounding box
    };
    std::vector<MirrorPlaneData> mirror_planes;
    std::string mirror_band;
    double mirror_band_over_radius = 0.0;
    // The portions, real and image, of every unmerged mirror-formed configuration (a bent
    // stack, a two-vertex cluster, a curved pair with its image: no mirror placement),
    // mesh units: a patch whose own footprint overlaps a REAL one is DomainBoundary (raw
    // kept), never applied with its own single-sided model - the configuration is read
    // exactly as a real Missing feature (decision 481).
    struct UnmergedPortionData
    {
      int topology = 0;  // index into MirrorBand.UnmergedFeatures
      std::array<double, 3> p0{}, p1{};
      bool image = false;
      // A real portion the unextended run identifies exactly as the extended run does
      // (decision 512 (c)): its cells keep their models, they are not the configuration's
      // own cells.
      bool identical = false;
      std::size_t segment = 0;    // identification segment (image segments after the real)
      double s0 = 0.0, s1 = 0.0;  // arc length along it, mesh units
    };
    std::vector<UnmergedPortionData> mirror_unmerged_portions;
    // The virtual (mirror-formed) corners placed with weight 1 / 2 (HalfByMirror) and the
    // start s_half of their real arm's cells (MirrorArmTrim), patch units; one record per
    // corner (DESIGN 2.2.3).
    struct MirrorArmTrimData
    {
      int feature = -1;
      std::string topology;
      double angle_degrees = 0.0;
      double exit_distance_over_radius = 1.0;
      double half_start_over_radius = 1.0;
      double trimmed_length = 0.0;
      std::size_t vertex_patch = 0;
      std::array<double, 3> arm{};  // the real arm's unit direction from the vertex
      std::vector<std::pair<std::size_t, double>> cells;  // (patch, removed length)
    };
    std::vector<MirrorArmTrimData> mirror_arm_trims;

    // Corner-arm trim (decision 394, F1): at a matched corner whose arms are not
    // perpendicular, the coupon's matching square |u|, |v| <= R (u = the first arm)
    // contains the second arm up to s = R / max(|cos theta|, |sin theta|) from the vertex,
    // so the second arm's straight cells begin at s (their part before s is removed); at
    // 90 deg s = R and nothing changes. One record per matched corner, lengths in patch
    // units: the exit distance, the geometric trim s - R, the cell length actually
    // removed (each patch weighted by its model weight: a first-order split's co-located
    // patches share one cell; a cell beginning before R loses that part too) with the
    // patches clipped (the full removed length per patch), and the uncovered-portion
    // length removed (an unmatched feature on the second arm).
    struct CornerArmTrimData
    {
      int feature = -1;
      std::string topology;
      double angle_degrees = 0.0;
      double exit_distance_over_radius = 1.0;
      double trimmed_length = 0.0;
      double removed_cell_length = 0.0;
      double removed_uncovered_length = 0.0;
      std::vector<std::pair<std::size_t, double>> cells;  // (patch, removed length)
    };
    std::vector<CornerArmTrimData> corner_arm_trims;

    // The geometry fallbacks recorded by the automatic configuration (GeometryFailurePolicy
    // above; DESIGN readiness-20261029/hardening section 2): one record per converted site
    // that fired, lengths in mesh units. Empty on every run that reaches no converted site
    // (then nothing is written). Carried with the configuration across the AMR cycles; a
    // configuration with fallbacks writes no geometry cache (decision 1001 Q5).
    struct GeometryFallbackData
    {
      std::string cls;     // the record class (OverlapExcluded, PlacementRejected, ...)
      std::string site;    // the converted site's label (H4a/24149 ...)
      std::string reason;  // the former abort's text
      std::string what;    // feature / patch / segment / chain / run
      std::vector<int> features;
      std::vector<int> patches;
      std::vector<std::string> models;
      double length = 0.0;
      std::array<double, 3> example_origin{};
      std::vector<int> interfaces;
      std::string topology;
    };
    std::vector<GeometryFallbackData> geometry_fallbacks;
    // The selected perimeter length per target interface (mesh units) and the interface
    // type per target interface: the denominators of the record's RawShareByLength.
    std::map<int, double> geometry_fallback_interface_lengths;
    std::map<int, InterfaceDielectric> geometry_fallback_interface_types;

    // Corner-arm extension (decision 511 O2 (i); fillet-basis design 2026-10-07 section
    // 7.1): the F1 rule completed in the other direction. A matched corner's own-arm
    // straight cells begin where the arm exits the coupon's matching square, s_arm = R on
    // the first arm (u) and R / max(|cos theta|, |sin theta|) on the second, whether the
    // identification's claim ends before s_arm (non-90 sharp: the F1 trim) or after it: a
    // ROUNDED corner claims R along each arm from the TANGENT point, i.e. up to t_d + R
    // from the virtual corner (t_d = r / tan(theta / 2)), while the coupon's square ends at
    // s_arm, so the stretch [s_arm, t_d + R) was claimed (no straight cell, not uncovered)
    // and outside the coupon: its within-R energy was dropped. The straight cell (or the
    // unmatched neighbour's uncovered portion) that begins at the claim end is extended
    // back to s_arm; a stretch with no such host (the arm ends in the next feature's claim
    // at the claim end: the short-arm case, decision 310's "short edges vs corner
    // clearances" generality item) is recorded as unhosted, with a warning; a virtual
    // (mirror-formed, HalfByMirror) corner's real arm exits at s_half = (R + s) / 2, the
    // mirror arm trim's start (decision 520 MAJOR-1). One record per
    // corner with at least one extended arm, lengths in patch units; sharp corners (claim
    // end = R <= s_arm) are never listed, so every identification record and every sharp
    // placement stays byte-identical.
    struct CornerArmExtensionData
    {
      int feature = -1;
      std::string topology;
      double angle_degrees = 0.0;
      double corner_radius_over_radius = 0.0;
      // A virtual (mirror-formed) corner placed at weight 1 / 2: its real arm's exit is
      // s_half = (R + s) / 2 (decision 520 MAJOR-1); the image arm has no claim end.
      bool half_by_mirror = false;
      struct Arm
      {
        int arm = 0;                        // 0 = the first arm (u), 1 = the second (theta)
        std::array<double, 3> direction{};  // unit, away from the (virtual) corner
        double exit_over_radius = 1.0;      // s_arm / R
        double claim_end_over_radius = 1.0;      // the identification's claim end / R
        double stretch_length = 0.0;             // claim end - s_arm
        double extended_cell_length = 0.0;       // cell length added, model-weighted
        double extended_uncovered_length = 0.0;  // uncovered-portion length added
        bool hosted = false;  // a cell or an uncovered portion began at the claim end
      };
      std::vector<Arm> arms;
      std::vector<std::pair<std::size_t, double>> cells;  // (patch, extended length)
    };
    std::vector<CornerArmExtensionData> corner_arm_extensions;

    // Uncovered requirements (decision 394, F2): the portions of every feature the
    // library has no model for (Status Missing), as global sub-segments of the metal
    // perimeter (patch units, after the corner-arm trim) with the feature's id and type.
    // The electrostatic driver keeps the device's RAW within-R surface energy whose
    // nearest perimeter point lies on one of them in the corrected interface energies
    // (fixed trace, fixed flux: the raw field; self-consistent: the corrected field) and
    // reports that share per type; carried into the operator record and the geometry
    // cache. Empty when every feature is matched (every output then unchanged).
    struct UncoveredPortionData
    {
      int feature = -1;
      std::string topology;
      int segment = -1;
      std::array<double, 3> p0{}, p1{};
    };
    std::vector<UncoveredPortionData> uncovered_portions;
    // Lane L1 (decision 1634 (1), ruling 1649 Q1 / Q2): one record per feature listed in
    // `uncovered_portions`, read from the identification's result (nothing recomputed):
    // the feature's id and type, its key Hash, whether the identification matched it (a
    // matched feature in the uncovered list is one whose placement was rejected, with the
    // rejection's class as text), and its signature's Unboxable flag. The coverage
    // partition bins the uncovered energy per key with it. Carried by the geometry cache
    // (version 25, a required leaf).
    struct UncoveredKeyData
    {
      int feature = -1;
      std::string type;
      std::string hash;
      bool matched = false;
      std::string placement_rejection;
      bool unboxable = false;
    };
    std::vector<UncoveredKeyData> uncovered_keys;
    // Lane L1 (ruling 1688; the stage-0 Missing LENGTH line, a log line only): the
    // identification's matched and unmatched feature lengths (mesh units) of THIS process's
    // feature pass; negative when no feature pass ran here (a response-geometry cache load,
    // explicit models). Not carried by the geometry cache.
    double identification_matched_length = -1.0, identification_unmatched_length = -1.0;
    // The excluded / unclaimed perimeter portions of the identification (idfix DESIGN
    // section 8; the exclusion-energy export): `topology` = the exclusion Class by name (a
    // whole-segment exclusion's class, an analytic CrossLayer zone's, CornerArmTrim for the
    // stretch a corner's exit trims off an arm cell, Unclaimed-other for the remainder of a
    // non-excluded segment no feature portion claims), `feature` = -1 (the trimmed
    // stretch: the corner), `segment` = the perimeter segment. Carried by the geometry
    // cache (version 22, a required leaf).
    std::vector<UncoveredPortionData> exclusion_portions;
    // 2B (fix round P2; OI-COVERAGE-UNPATCHEDPAIRS-NO-ENERGY-ROW): the perimeter cells of
    // the UnpatchedPair features the placement left unpatched (a refused pair's cells with
    // no library model at their local separation, R-9; a refused curved pair whole),
    // `topology` = "unpatched", `feature` = the feature's id: the PatchEnergy raw partition
    // carries their within-R raw energy under that label (carved out of `unclaimed`).
    // Carried by the geometry cache (version 23, a required leaf).
    std::vector<UncoveredPortionData> unpatched_pair_portions;
    // LongitudinalAxisOutOfTolerance (decision 1419; the readiness-hardening form): the
    // quadrature cells of a matched translational feature the placement EXCLUDED because
    // the sample frame's AxisW lies beyond kLongitudinalAxisCosineTolerance of the sample's
    // own segment (the partner side's chord turns > ~18 deg from it: a steep launcher flare
    // admitted as a pair / cluster), `topology` = the class name, `feature` = the feature's
    // id: kept RAW in every corrected interface energy (F-DB-a, with the DomainBoundary
    // portions) and measured for the record's RawShareByEnergy (the geometry-fallback
    // portions). Never cached: a configuration with geometry fallbacks writes no cache.
    std::vector<UncoveredPortionData> geometry_fallback_cell_portions;

    // Reusable local coupon models and their nonoverlapping global placements. A placement
    // may represent one isolated edge or a coupled cluster of nearby edges.
    std::vector<ResponseCorrectionModelData> models;
    std::vector<ResponseCorrectionPatchData> patches;

    // Internal (automatic matching): the library's matching radius R in patch length units,
    // the scale of the ownership record's continuation tolerance; 0 for explicit models.
    double matching_radius = 0.0;

    bool IsAutomatic() const { return !library.empty(); }
    bool IncludesPostprocessing() const
    {
      return correction_mode != CorrectionMode::SELF_CONSISTENT;
    }
    bool IncludesSelfConsistent() const
    {
      return correction_mode != CorrectionMode::POSTPROCESS_ONLY;
    }
  };

  // Number of fields to write to disk.
  int n_post = 0;

  // Whether to assemble localized interface core-energy response matrices from
  // prescribed-potential basis excitations.
  bool response_matrix = false;

  // Whether to sum response-matrix entries over physical edges before writing them.
  bool aggregate_response_matrix = false;
  // Right-hand sides a call of the sparse direct solver after the first source
  // (Solver.Electrostatic.BlockSolveSize; 0, the default, solves each source alone):
  // drivers/electrostaticblocksolve.hpp.
  int block_solve_size = 0;

  // The cut-cell matrix of the energy-consistent total (Solver.Electrostatic.CellMatrix,
  // absent by default): the cells of the owned slots, from the Signature rows of an
  // ownership file's group (3D) or from inline point sites with their radius (2D), written
  // beside domain-response-matrix.csv (palace/models/cutcellrule.hpp).
  struct CellMatrixData
  {
    struct Site
    {
      double x, y;
      int slot;
    };
    std::string ownership_data_file;
    int ownership_group = -1;
    double radius = 0.0;
    std::vector<Site> sites;
    std::vector<int> owned_slots;
  };
  std::optional<CellMatrixData> cell_matrix;

  // The response-archive run mode of coupon generation (Solver.Electrostatic.
  // ResponseArchive). Every field is optional: an absent key leaves its PALACE_RESPONSE_*
  // alias variable in charge (ResolveResponseArchive, drivers/electrostaticsolver.hpp).
  struct ResponseArchiveData
  {
    enum class Mode
    {
      NONE,
      ARCHIVE,
      REDUCE,
      ESTIMATE
    };
    std::optional<Mode> mode = std::nullopt;
    std::optional<std::string> directory = std::nullopt;
    std::optional<int> block_size = std::nullopt;
    std::optional<bool> source_timing = std::nullopt;
    std::optional<bool> recycle_initial_guess = std::nullopt;
    std::optional<std::string> estimate_request = std::nullopt;
  };
  std::optional<ResponseArchiveData> response_archive = std::nullopt;

  // Optional global Schur-complement correction assembled from a matched pair of local
  // fabricated- and thin-metal coupon response matrices.
  std::optional<ResponseCorrectionData> response_correction = std::nullopt;

  ElectrostaticSolverData() = default;
  // `block`: the response-correction block the parse reads (the Maxwell block
  // Solver.SurfaceResponseCorrection is parsed through this constructor): the defaults that
  // differ between the two blocks (ImpedanceMetalRule) follow it.
  enum class ResponseCorrectionBlock : char
  {
    ELECTROSTATIC,
    MAXWELL
  };
  ElectrostaticSolverData(
      const json &electrostatic,
      ResponseCorrectionBlock block = ResponseCorrectionBlock::ELECTROSTATIC);
};

// The impedance-metal rule's measuring mode (ImpedanceMetalRule "Record") prints candidate
// values beside the values of record, so it runs only where the coverage policy prints
// every corrected value: "Record" with the RESOLVED Coverage.Policy "MarkNotApplied" (the
// key, or the default when the key is absent) is refused (ruling 2065). Called at load.
// "Apply" writes no candidate value, so it runs under either policy (DESIGN-APPLY s7).
void VerifyImpedanceMetalRuleCoveragePolicy(
    const ElectrostaticSolverData::ResponseCorrectionData &data);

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

  // For frequency domain applications, precondition linear systems with a real-valued
  // approximation to the system matrix.
  bool pc_mat_real = false;

  // For frequency domain applications, precondition linear systems with a shifted matrix
  // (makes the preconditioner matrix SPD).
  int pc_mat_shifted = -1;

  // For frequency domain applications, use the complex-valued system matrix in the sparse
  // direct solver.
  bool complex_coarse_solve = false;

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

  // Cholesky factorization of the dense fronts of STRUMPACK, for a symmetric positive
  // definite matrix (a front that is not positive definite is factored by LU). Not a
  // configuration key: set from the problem type in IoData::CheckConfiguration.
  bool strumpack_cholesky = false;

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

  // Relative tolerance for solving linear systems in the error estimator.
  double estimator_tol = 1.0e-6;

  // Maximum number of iterations for solving linear systems in the error estimator.
  int estimator_max_it = 10000;

  // Use geometric multigrid + AMG for error estimator linear solver preconditioner (instead
  // of just Jacobi).
  bool estimator_mg = false;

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

  // Optional postprocessing-only surface response correction for driven and eigenmode
  // Maxwell simulations. The first Maxwell implementation requires automatic
  // fabrication-process library matching.
  std::optional<ElectrostaticSolverData::ResponseCorrectionData>
      surface_response_correction = std::nullopt;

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

struct SensitivityData
{
public:
  // Compute the derivatives with respect to the material properties, the lumped ports, and
  // the design parameters of the table of their velocities at the input mesh's nodes.
  bool enabled = false;
  std::string velocities = "";

  // Write the gradients of the outputs with respect to the positions of the mesh nodes.
  bool gradient = false;

  bool empty() const { return !enabled; }

  SensitivityData() = default;
  SensitivityData(const json &sensitivity);
};

// Calculate the number of steps from [start, end) in increments of delta > 0, for end >=
// start. Will only include end if it is a multiple of delta beyond start.
int GetNumSteps(double start, double end, double delta);

// Parse a string as a direction vector, returning the direction and coordinate system.
std::pair<std::array<double, 3>, CoordinateSystem>
ParseStringAsDirection(std::string str, bool required = true);

// Validation functions for cross-field checks. Return empty string if valid, otherwise
// return all error messages concatenated.
std::optional<std::string> Validate(const BoundaryData &boundaries,
                                    const std::map<int, PlaneWaveData> &plane_wave = {});

// The v1 default path (the correction by post-processing only): a parked option of a
// correction run (`option`, as the configuration spells it) needs "Developer": true in its
// response-correction block. Refused by name without the switch; recorded in
// data.developer_options with it.
void RequireDeveloperOption(ElectrostaticSolverData::ResponseCorrectionData &data,
                            const std::string &option);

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
