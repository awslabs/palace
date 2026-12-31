// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_POST_OPERATOR_HPP
#define PALACE_MODELS_POST_OPERATOR_HPP

#include <algorithm>
#include <complex>
#include <initializer_list>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <type_traits>
#include <vector>
#include <Eigen/Dense>
#include <mfem.hpp>
#include "fem/boundary_derived_field_bundle.hpp"
#include "fem/boundary_physical_trace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/interpolator.hpp"
#include "fem/lineintegrator.hpp"
#include "fem/point_field_evaluator.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/domainpostoperator.hpp"
#include "models/lumpedportoperator.hpp"
#include "models/postoperatorcsv.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/ceedparaviewdatacollection.hpp"
#include "utils/configfile.hpp"
#include "utils/filesystem.hpp"
#include "utils/units.hpp"

namespace palace
{

class CurlCurlOperator;
class RomOperator;
class ErrorIndicator;
class FaceSamplingPlan;
class IoData;
class LaplaceOperator;
class MaterialOperator;
class SpaceOperator;
class SurfaceCurrentOperator;
class WavePortOperator;

namespace config
{

struct BoundaryData;
struct DomainData;
struct ProblemData;
struct SolverData;

}  // namespace config

// Statically specify if solver uses real or complex fields.

template <ProblemType solver_t>
consteval bool HasComplexGridFunction()
{
  return solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE ||
         solver_t == ProblemType::BOUNDARYMODE;
}

// Statically specify what fields a solver uses

template <ProblemType solver_t>
consteval bool HasVGridFunction()
{
  return solver_t == ProblemType::ELECTROSTATIC;
}

template <ProblemType solver_t>
consteval bool HasAGridFunction()
{
  return solver_t == ProblemType::MAGNETOSTATIC;
}

template <ProblemType solver_t>
consteval bool HasEGridFunction()
{
  return solver_t != ProblemType::MAGNETOSTATIC;
}

template <ProblemType solver_t>
consteval bool HasBGridFunction()
{
  return solver_t != ProblemType::ELECTROSTATIC;
}

// Scale a grid function after redimensionalizing its mesh by L, undoing the effect of the
// mesh scaling on the field values mapped from the reference element through the element
// Jacobians. The scaling is L^p, where p depends on the map type of the finite element
// space: 0 for H1, 1 for H(curl), dim - 1 for H(div), and dim for L2 with INTEGRAL map
// type, with dim the dimension of the mesh. Boundary output evaluates fields in the
// neighboring domain elements, so the same scaling applies to the domain and boundary data
// collections. Wave port fields need no rescaling, since their submesh remains
// nondimensionalized.
void ScaleGridFunction(double L, GridFunction &u);

// Apply ScaleGridFunction to each of the given grid functions which is not null.
void ScaleGridFunctions(double L, std::initializer_list<GridFunction *> fields);

// Scale gridfunctions from non-dimensional to SI units.
void DimensionalizeGridFunctions(Units &units, std::unique_ptr<GridFunction> &E,
                                 std::unique_ptr<GridFunction> &B,
                                 std::unique_ptr<GridFunction> &V,
                                 std::unique_ptr<GridFunction> &A);

// Scale gridfunctions from SI units to non-dimensional.
void NondimensionalizeGridFunctions(Units &units, std::unique_ptr<GridFunction> &E,
                                    std::unique_ptr<GridFunction> &B,
                                    std::unique_ptr<GridFunction> &V,
                                    std::unique_ptr<GridFunction> &A);

//
// A class to handle solution postprocessing for all solvers.
//
template <ProblemType solver_t>
class PostOperator
{
protected:
  // Pointer to operator handling discretization and FEM space appropriate to solver. It
  // also contains the reference to all domains, boundary conditions, etc. needed for
  // measurement and printing.
  fem_op_t<solver_t> *fem_op;

  // Unit converter from IOData to scale mesh and measurements. Lightweight class so it is
  // cheap to copy, rather than keep another reference to IOData.
  Units units;

  // Base post-op output directory.
  fs::path post_dir;

  // Fields: Electric, Magnetic, Scalar Potential, Vector Potential.
  std::unique_ptr<GridFunction> E, B, V, A;

  // Mode analysis: normal (out-of-plane) E component on H1 space, and in-plane B field
  // on ND space for visualization. The in-plane B is the dominant component:
  //   Bt = -(kn/omega)(z_hat x Et) + (1/(i*omega))(grad_t(Ez) x z_hat)
  std::unique_ptr<GridFunction> En, Bt_inplane;

  // Mode analysis: z_hat x Bt = (kn Et - i grad_t(Ez))/omega, which, unlike Bt, lies in the
  // ND space, for the magnetic energy, with the discrete gradient from the H1 space. With
  // the B = curl(E)/(i omega) of the mode postprocessing (MeasureAndPrintAll), of the
  // opposite sign to Faraday's law for exp(i omega t), it is -z_hat x Bt of the physical
  // field, which has the same energy.
  std::unique_ptr<GridFunction> zxBt;
  std::unique_ptr<Operator> Grad;

  // Driven problems with plane wave excitations: the scattered fields E_s = E - E_inc and
  // B_s, used for the far field and written for visualization. E and B are the total
  // field.
  std::unique_ptr<GridFunction> Es, Bs;

  // Field output format control flags.
  bool enable_paraview_output = false;
  bool enable_gridfunction_output = false;
  bool field_coefficients_initialized = false;

  // Whether the ParaView boundary output has one copy of each interior boundary element for
  // each of its sides (InteriorBoundaryOutput::TWO_SIDED).
  bool two_sided_bdr_output = false;

  // How many / which fields to output.
  int output_delta_post = 0;                          // printing rate (TRANSIENT)
  int output_n_post = 0;                              // max printing (OTHER SOLVERS)
  std::vector<std::size_t> output_save_indices = {};  // explicit saves

  // Whether any output formats were specified.
  bool AnyOutputFormats() const
  {
    return enable_paraview_output || enable_gridfunction_output;
  }
  bool AnythingToSave() const
  {
    return (output_delta_post > 0) || (output_n_post > 0) || !output_save_indices.empty();
  }

  // Whether any fields should be written at all.
  bool ShouldWriteFields() const { return AnyOutputFormats() && AnythingToSave(); }

  // Whether any fields should be written for this step.
  bool ShouldWriteFields(int step) const
  {
    return AnyOutputFormats() &&
           ((output_delta_post > 0 && step % output_delta_post == 0) ||
            (output_n_post > 0 && step < output_n_post) ||
            std::binary_search(output_save_indices.cbegin(), output_save_indices.cend(),
                               step));
  }

  // Whether fields should be written for a particular output format (at a given step).
  bool ShouldWriteParaviewFields() const
  {
    return enable_paraview_output && AnythingToSave();
  }
  bool ShouldWriteParaviewFields(int step) const
  {
    return enable_paraview_output && ShouldWriteFields(step);
  }
  bool ShouldWriteGridFunctionFields() const
  {
    return enable_gridfunction_output && AnythingToSave();
  }
  bool ShouldWriteGridFunctionFields(int step) const
  {
    return enable_gridfunction_output && ShouldWriteFields(step);
  }

  // ParaView data collections: writing fields to disk for visualization. There is one pair
  // for each output subfolder (one for each excitation of a driven simulation), created on
  // first use if ShouldWriteParaviewFields() returns true, and fields are written to the
  // current pair. A collection holds the list of its data sets and the mesh in VTU format,
  // but no fields.
  struct ParaviewCollections
  {
    CeedParaViewDataCollection domain, boundary;

    // Largest cycle written, so the final save never overwrites a step written out of
    // order.
    int max_cycle = -1;

    ParaviewCollections(const fs::path &domain_dir, const fs::path &boundary_dir,
                        mfem::ParMesh &mesh)
      : domain(domain_dir, &mesh), boundary(boundary_dir, &mesh)
    {
    }
  };
  std::map<std::string, ParaviewCollections> paraview_collections;
  CeedParaViewDataCollection *paraview = nullptr, *paraview_bdr = nullptr;
  int *paraview_max_cycle = nullptr;

  // MFEM grid function output details.
  std::string gridfunction_output_dir;
  static constexpr std::size_t pad_digits_default = 6;

  // Measurements of field solution for ParaView files (full domain or surfaces).

  // Poynting Coefficient (vector for 3D), Electric Boundary Field (re+im), Magnetic
  // Boundary Field (re+im), Surface Current (re+im).
  std::unique_ptr<mfem::VectorCoefficient> S, E_sr, E_si, B_sr, B_si, J_sr, J_si;

  // Electric Energy Density, Magnetic Energy Density, Surface Charge (re+im).
  std::unique_ptr<mfem::Coefficient> U_e, U_m, Q_sr, Q_si;

  // libCEED evaluators and optional output grid functions for the domain coefficient
  // fields (U_e, U_m, S), replacing per-point host coefficient evaluation at ParaView
  // save time when supported. ParaView output uses lazy component-major point buffers;
  // gridfunction output still uses the GridFunction path when requested.
  std::unique_ptr<mfem::L2_FECollection> viz_fec;
  std::unique_ptr<mfem::ParFiniteElementSpace> viz_scalar_fespace, viz_vector_fespace;
  std::unique_ptr<mfem::ParGridFunction> U_e_gf, U_m_gf, S_gf, Sn_gf;
  std::unique_ptr<PointFieldEvaluator> E_domain_eval, B_domain_eval, En_domain_eval,
      Bt_domain_eval, V_domain_eval, A_domain_eval, U_e_eval, U_m_eval, S_eval, Sn_eval;

  // libCEED evaluators for boundary collection fields (E_s, B_s, Q_s, J_s, U_e, U_m,
  // S). CeedParaViewDataCollection evaluates these lazily into one temporary buffer per
  // field in the same integer boundary-element/refined-point order used for writing,
  // avoiding coefficient adapters or floating-point point lookup at save time.
  std::unique_ptr<PointFieldEvaluator> E_bdr_eval, B_bdr_eval, V_bdr_eval, A_bdr_eval,
      Q_bdr_eval, J_bdr_eval, Ue_bdr_eval, Um_bdr_eval, S_bdr_eval;
  // Im{ε}-weighted surface charge evaluator for complex fields in lossy dielectrics
  // (Q_s = (Re{ε} + i Im{ε}) E ⋅ n), used when the fused boundary bundle is unavailable.
  std::unique_ptr<PointFieldEvaluator> Q_bdr_eval_imag;
  // One immutable boundary lattice/trace plan is shared by every compatible ParaView
  // evaluator built for this PostOperator setup.
  std::shared_ptr<const FaceSamplingPlan> bdr_sampling_plan;
  // Unit normals of the two-sided boundary output, into the side of each cell.
  Vector bdr_output_normals;
  // Save-generation-scoped physical ND/RT/scalar traces shared by every compatible
  // boundary point evaluator. The cache keeps canonical side traces device-resident;
  // individual fields retain their legacy output routing.
  std::shared_ptr<BoundaryPhysicalTraceCache> bdr_trace_cache;
  // 3D E/B boundary family bundle. Compatible direct-VTU fields register non-owning
  // packed slices from this result; unrelated fields retain individual evaluators.
  std::shared_ptr<BoundaryDerivedFieldBundle> bdr_derived_bundle;

  // Wave port boundary mode field postprocessing.
  struct WavePortFieldData
  {
    std::unique_ptr<mfem::VectorCoefficient> E0r, E0i;
  };
  std::map<int, WavePortFieldData> port_E0;

  // Setup coefficients/evaluators for field output after the first solution is ready.
  // Construction-only FE staging is detached and freed immediately; assembled libCEED
  // operators remain cached for later writes in a frequency or mode sweep.
  void SetupFieldCoefficients();
  void EnsureFieldCoefficientsSetup();

  // Initialize Paraview, register all fields to write.
  void InitializeParaviewDataCollection(const fs::path &sub_folder_name = "");
  void EnsureParaviewDataCollection();

  // Subfolder for the field output of a driven excitation, the same for ParaView and grid
  // function output: none for a single excitation.
  fs::path ExcitationSubFolder(int ex_idx) const
    requires(solver_t == ProblemType::DRIVEN);

public:
  // Public overload for the driven solver only, that takes in an excitation index and
  // sets the correct sub_folder_name path for the primary function above. The collections
  // of the previous excitations are kept, so a sweep can switch between excitations.
  void InitializeParaviewDataCollection(int ex_idx)
    requires(solver_t == ProblemType::DRIVEN);

  // Whether this solve requests any field output. Drivers use this to release solver
  // memory before constructing the field-output evaluators only when necessary, and the
  // adaptive online sweep uses it to choose an ordering that keeps frequency-dependent port
  // state hot across excitations.
  bool WillWriteFields() const { return ShouldWriteFields(); }
  bool WillWriteFields(int step) const { return ShouldWriteFields(step); }

  // Write the PROM basis vectors Eₖ of the adaptive frequency sweep and their curls ∇×Eₖ as
  // MFEM grid functions in SI units (V/m and V/m²) at full precision, with the mesh in the
  // input length unit. Together with the reduced coefficients yₖ(ω) of
  // WriteBasisCoefficients these reconstruct the fields at any frequency of the sweep:
  // E(ω) = Σₖ yₖ(ω) Eₖ and B(ω) = (i / ω) Σₖ yₖ(ω) ∇×Eₖ. Collective.
  void WriteBasisGridFunctions(const std::vector<Vector> &basis)
    requires(solver_t == ProblemType::DRIVEN);

  // Keep the reduced solution coefficients yₖ(ω) of an excitation at the output frequency
  // of index step out of num_steps, on the root only, for WriteBasisCoefficients.
  void RecordBasisCoefficients(int excitation_idx, std::size_t step, std::size_t num_steps,
                               const Eigen::VectorXcd &y)
    requires(solver_t == ProblemType::DRIVEN);

  // Write the recorded coefficients of all excitations at the given (nondimensional) output
  // frequencies to rom-basis-coefficients.csv, one row per frequency, at full precision.
  // Only the root writes.
  void WriteBasisCoefficients(const std::vector<double> &omega) const
    requires(solver_t == ProblemType::DRIVEN);

protected:
  // Write to disk the E- and B-fields extracted from the solution vectors. Note that
  // fields are not redimensionalized, to do so one needs to compute: B <= B * (μ₀ H₀), E
  // <= E * (Z₀ H₀), V <= V * (Z₀ H₀ L₀), etc.
  void WriteParaviewFields(double time, int step);
  void WriteParaviewFieldsFinal(const ErrorIndicator *indicator = nullptr);
  void WriteMFEMGridFunctions(double time, int step, const fs::path &sub_folder_name = "");
  void WriteMFEMGridFunctionsFinal(const ErrorIndicator *indicator = nullptr);

  // CSV Measure & Print.

  // PostOperatorCSV<solver_t> is a class that contains csv tables and printers of
  // measurements. Conceptually, its members could be a part of this class, like the
  // ParaView fields and functions above. It has been separated out for code readability. To
  // achieve this, it is has a pointer back to its "parent" PostOperator class and is a
  // friend class so it can access the private measurement_cache and references of the
  // system from fem_op.
  friend PostOperatorCSV<solver_t>;

  PostOperatorCSV<solver_t> post_op_csv;

  // Helper classes that actually do some measurements that will be saved to csv files.

  DomainPostOperator dom_post_op;  // Energy in bulk

  // L-vector of a magnetostatic solution on a broken space (empty otherwise), for the
  // domain energies.
  Vector a_l;
  SurfacePostOperator surf_post_op;  // Dielectric Interface Energy, Flux, and FarField

  // Backscattering directions (theta, phi) of the incident plane waves by excitation index,
  // in which the far field is also evaluated for the monostatic radar cross section.
  std::map<int, std::pair<double, double>> farfield_back;
  mutable InterpolationOperator interp_op;  // E & B fields: mutates during measure

  mutable Measurement measurement_cache;

  // Flux linkage of each inductive lumped port at the current time step (transient only).
  std::map<int, double> lumped_port_flux_linkage;

  // Reduced-coordinate outputs for adaptive online postprocessing: the electric energy
  // form, the factor R of the curls of the basis vectors (the time-averaged magnetic energy
  // is 1/4 |R y|² / ω²), the domain energy forms (electric in the basis, magnetic in the
  // coordinates R y), and the lumped-port voltages of the basis vectors (one row per port).
  bool reduced_postprocessing_ready = false;
  std::set<int> reduced_postprocessing_checked;  // Excitations checked
  double reduced_postprocessing_tol = 0.0;
  Eigen::MatrixXd reduced_energy_E, reduced_curl_R, reduced_port_V;
  std::map<int, std::pair<Eigen::MatrixXd, Eigen::MatrixXd>> reduced_domain_energy;
  // Projections of the unit mass forms of the frequency-dependent materials, weighted at
  // each frequency by their stored-energy susceptibility.
  using ReducedFrequencyDependentForms =
      std::vector<std::pair<std::size_t, Eigen::MatrixXd>>;
  ReducedFrequencyDependentForms reduced_energy_E_fd;
  std::map<int, ReducedFrequencyDependentForms> reduced_domain_energy_E_fd;

  // Reduced solution coefficients of the adaptive sweep by excitation and output frequency,
  // kept on the root for WriteBasisCoefficients.
  std::map<int, std::vector<Eigen::VectorXcd>> basis_coefficients;

  // Per-entry impedance postprocessing configuration (keyed by config index).
  struct ImpedancePostproConfig
  {
    mfem::Array<int> voltage_marker;
    mfem::Array<int> current_marker;
    std::vector<mfem::Vector> voltage_path;
    std::vector<mfem::Vector> current_path;
    bool has_voltage_coordinates = false;
    bool has_current_path = false;
    bool has_current = false;
    std::shared_ptr<fem::LineIntegrator> voltage_integrator, current_integrator;
  };
  std::map<int, ImpedancePostproConfig> impedance_postpro;

  // Per-entry voltage-only postprocessing configuration (keyed by config index).
  struct VoltagePostproConfig
  {
    mfem::Array<int> voltage_marker;
    std::vector<mfem::Vector> voltage_path;
    bool has_coordinates = false;
    std::shared_ptr<fem::LineIntegrator> voltage_integrator;
  };
  std::map<int, VoltagePostproConfig> voltage_postpro;

  // Individual measurements to fill the cache/workspace. Measurements functions are not
  // constrained by solver type in the signature since they are private member functions.
  // They dispatch on solver type within the function itself using `if constexpr`, and do
  // nothing if the measurement is not solver appropriate.
  void MeasureDomainFieldEnergy() const;
  void MeasureLumpedPorts() const;
  void MeasureLumpedPorts(const std::map<int, std::complex<double>> &port_voltages) const;
  void MeasureWavePorts() const;
  void MeasureFloquetPorts() const;
  void MeasureFloquetPortsPlaneWave() const;
  void MeasureLumpedPortsEig() const;  // Depends: DomainFieldEnergy, LumpedPorts
  void MeasureSParameter() const;      // Depends: LumpedPorts, WavePorts, FloquetPorts
  void MeasureSurfaceFlux() const;
  void MeasureFarField() const;
  void MeasureInterfaceEFieldEnergy() const;  // Depends: LumpedPorts
  void MeasureProbes() const;

  // Helper function called by all solvers. Has to ensure correct call order to deal with
  // dependent measurements.
  void MeasureAllImpl() const
  {
    MeasureDomainFieldEnergy();
    MeasureLumpedPorts();
    MeasureWavePorts();
    MeasureFloquetPorts();
    MeasureLumpedPortsEig();
    MeasureSParameter();
    MeasureSurfaceFlux();
    MeasureInterfaceEFieldEnergy();
    MeasureProbes();
    MeasureFarField();
  }

  // Setting grid functions.
  //
  // Populate the grid function solutions for the E- and B-field using the solution vectors
  // on the true dofs. For the real-valued overload, the electric scalar potential can be
  // specified too for electrostatic simulations. The output mesh and fields are
  // non-dimensionalized consistently (B ~ E (L₀ ω₀ E₀⁻¹)).
  //
  // These functions are private helper functions. We want to enforce that a caller passes
  // the appropriate ones as part of the MeasureAndPrintAll interface, rather than do a
  // runtime check to see that they have been set.

  void SetEGridFunction(const ComplexVector &e, bool exchange_face_nbr_data = true)
    requires(HasEGridFunction<solver_t>() && HasComplexGridFunction<solver_t>())
  {
    E->Real().SetFromTrueDofs(e.Real());  // Parallel distribute
    E->Imag().SetFromTrueDofs(e.Imag());
    if (exchange_face_nbr_data)
    {
      E->Real().ExchangeFaceNbrData();  // Ready for parallel comm on shared faces
      E->Imag().ExchangeFaceNbrData();
    }
  }

  void SetEGridFunction(const Vector &e, bool exchange_face_nbr_data = true)
    requires(HasEGridFunction<solver_t>() && !HasComplexGridFunction<solver_t>())
  {
    E->Real().SetFromTrueDofs(e);
    if (exchange_face_nbr_data)
    {
      E->Real().ExchangeFaceNbrData();
    }
  }

  void SetBGridFunction(const ComplexVector &b, bool exchange_face_nbr_data = true)
    requires(HasBGridFunction<solver_t>() && HasComplexGridFunction<solver_t>())
  {
    B->Real().SetFromTrueDofs(b.Real());  // Parallel distribute
    B->Imag().SetFromTrueDofs(b.Imag());
    if (exchange_face_nbr_data)
    {
      B->Real().ExchangeFaceNbrData();  // Ready for parallel comm on shared faces
      B->Imag().ExchangeFaceNbrData();
    }
  }

  void SetBGridFunction(const Vector &b, bool exchange_face_nbr_data = true)
    requires(HasBGridFunction<solver_t>() && !HasComplexGridFunction<solver_t>())
  {
    B->Real().SetFromTrueDofs(b);
    if (exchange_face_nbr_data)
    {
      B->Real().ExchangeFaceNbrData();
    }
  }

  void SetVGridFunction(const Vector &v, bool exchange_face_nbr_data = true)
    requires(HasVGridFunction<solver_t>() && !HasComplexGridFunction<solver_t>())
  {
    V->Real().SetFromTrueDofs(v);
    if (exchange_face_nbr_data)
    {
      V->Real().ExchangeFaceNbrData();
    }
  }

  void SetAGridFunction(const Vector &a, bool exchange_face_nbr_data = true)
    requires(HasAGridFunction<solver_t>() && !HasComplexGridFunction<solver_t>())
  {
    A->Real().SetFromTrueDofs(a);
    if (exchange_face_nbr_data)
    {
      A->Real().ExchangeFaceNbrData();
    }
  }

public:
  PostOperator(const config::ProblemData &problem, const config::SolverData &solver,
               const config::DomainData &domains, const config::BoundaryData &boundaries,
               const Units &units, fem_op_t<solver_t> &fem_op);
  explicit PostOperator(const IoData &iodata, fem_op_t<solver_t> &fem_op);

  // MeasureAndPrintAll is the primary public interface of this class. It is specialized by
  // solver type, since each solver has different fields and extra data required. These
  // functions all:
  // 1) Set the GridFunctions which have to be passed as part of the call.
  // 2) Perform all measurements and populate measurement_cache with temporary results. This
  //    cache structure exists since measurements have dependencies; we may use some
  //    measurement results in later measurements.
  // 3) Pass the measurement cache to the csv printer which will add the appropriate
  //    rows/cols to the csv tables and print to file.
  // 4) Trigger ParaView field computation and save.
  //
  // The functions return the total domain energy which is the only thing needed in the
  // solver to normalize the error indicator, empty for the frequency-domain solvers without
  // a stored electric energy (Measurement::TotalFieldEnergy). If more measurements were
  // needed by the solver loop, we could imagine passing a small struct (like Measurement
  // above or some sub-set therefore).
  //
  // The measure functions will also do logging of (some) measurements to stdout.
  //
  // For driven problems, e and b are the total field. With a plane wave excitation, e_s and
  // b_s are the scattered field, for the far field: without them, it is taken to be the
  // total field.
  std::optional<double>
  MeasureAndPrintAll(int ex_idx, int step, const ComplexVector &e, const ComplexVector &b,
                     std::complex<double> omega, const ComplexVector *e_s = nullptr,
                     const ComplexVector *b_s = nullptr)
    requires(solver_t == ProblemType::DRIVEN);

  // Configure and evaluate the exact reduced-coordinate default output path (domain
  // energies plus port S-parameters). Unsupported configured measurements leave the path
  // disabled and use full postprocessing. The wave port S-parameters use the mode pairings
  // of the last RomOperator::SolvePROM, which must be at omega. The expanded solution e is
  // needed only when ReducedPostprocessingNeedsField is true, otherwise e may be nullptr.
  // tol is the PROM tolerance.
  void ConfigureReducedPostprocessing(const RomOperator &rom_op, double tol)
    requires(solver_t == ProblemType::DRIVEN);
  bool ReducedPostprocessingNeedsField(int ex_idx) const
    requires(solver_t == ProblemType::DRIVEN);
  void MeasureAndPrintReduced(int ex_idx, int step, const ComplexVector *e,
                              std::complex<double> omega, const Eigen::VectorXcd &y,
                              const RomOperator &rom_op)
    requires(solver_t == ProblemType::DRIVEN);
  bool HasReducedPostprocessing() const { return reduced_postprocessing_ready; }

  // Interface dielectric energy forms of the Boundaries.Postprocessing.Dielectric
  // boundaries projected onto a basis of real fields given by their true dofs: the n × n
  // matrices B_kl = U(v_k, v_l) of
  // SurfacePostOperator::GetInterfaceElectricFieldEnergyMatrices, keyed by interface index
  // (empty without interface dielectric postprocessing). Overwrites the electric field
  // grid function. Collective.
  std::map<int, Eigen::MatrixXd>
  GetInterfaceElectricFieldEnergyMatrices(const std::vector<Vector> &basis)
    requires(solver_t == ProblemType::DRIVEN);

  std::optional<double> MeasureAndPrintAll(int step, const ComplexVector &e,
                                           const ComplexVector &b,
                                           std::complex<double> omega, double error_abs,
                                           double error_bkwd, int num_conv)
    requires(solver_t == ProblemType::EIGENMODE);

  double MeasureAndPrintAll(int step, const Vector &v, const Vector &e, int idx)
    requires(solver_t == ProblemType::ELECTROSTATIC);

  // Bilinear forms of the electric field energy in each domain energy postprocessing region
  // and of the interface dielectric energy of each interface dielectric postprocessing
  // surface, over a set of potentials Vᵢ given by their true dofs (the terminal
  // excitations). They are normalized like the Maxwell capacitance matrix: the energy of
  // V = ∑ᵢ aᵢ Vᵢ is ½ aᵀ C a. The domain matrices use the operators of the domain energies,
  // and the interface matrices the quadrature, evaluation sides, and integrands of the
  // interface energies (SurfacePostOperator::GetInterfaceElectricFieldEnergyMatrices), so
  // that their diagonal entries are twice the energies measured for each potential. The
  // nondimensional matrices are keyed by postprocessing index. Overwrites the potential and
  // electric field grid functions. Collective.
  struct ParticipationCapacitances
  {
    std::map<int, mfem::DenseMatrix> domain, surface;
  };
  ParticipationCapacitances
  MeasureParticipationCapacitances(const std::vector<Vector> &potentials)
    requires(solver_t == ProblemType::ELECTROSTATIC);

  double MeasureAndPrintAll(int step, const Vector &a, const Vector &b, int idx)
    requires(solver_t == ProblemType::MAGNETOSTATIC);

  // The flux linkage Φ = ∫ V dt of each inductive lumped port, from the time integrator,
  // gives the inductor energy Φ² / (2 L).
  double MeasureAndPrintAll(int step, const Vector &e, const Vector &b, double time,
                            double J_coef,
                            const std::map<int, double> &lumped_port_flux_linkage)
    requires(solver_t == ProblemType::TRANSIENT);

  // Mode analysis: complex E-field tangential (ND) and normal (H1) eigenvectors,
  // propagation constant kn, and eigensolver error estimates. The Poynting power is
  // computed internally via fem_op->ComputePoyntingPower.
  std::optional<double> MeasureAndPrintAll(int step, const ComplexVector &et,
                                           const ComplexVector &en, std::complex<double> kn,
                                           double omega, double error_abs,
                                           double error_bkwd, int num_conv)
    requires(solver_t == ProblemType::BOUNDARYMODE);

  // Write error indicator into ParaView file and print summary statistics to csv. Should be
  // called once at the end of the solver loop.
  void MeasureFinalize(const ErrorIndicator &indicator);

  // Measurement of the domain energy without printing. This is needed during the driven
  // simulation with PROM. There samples are taken and we need the total domain energy for
  // the error indicator, but no other measurement / printing should be done.

  std::optional<double> MeasureDomainFieldEnergyOnly(const ComplexVector &e,
                                                     const ComplexVector &b, double omega)
    requires(solver_t == ProblemType::DRIVEN);

  // Access grid functions for field solutions. Note that these are NOT const functions. The
  // electrostatics / magnetostatics solver do measurements of the capacitance/ inductance
  // matrix globally at the end of all solves. This is done in the solver class, but uses
  // the GridFunctions in this (PostOp) class as already allocated scratch workspace.
  //
  // Future: Consider moving those cap/ind measurements into this class and MeasureFinalize?
  // Would need to store vector of V,A.

  GridFunction &GetEGridFunction()
    requires(HasEGridFunction<solver_t>())
  {
    return *E;
  }

  GridFunction &GetBGridFunction()
    requires(HasBGridFunction<solver_t>())
  {
    return *B;
  }

  GridFunction &GetVGridFunction()
    requires(HasVGridFunction<solver_t>())
  {
    return *V;
  }

  GridFunction &GetAGridFunction()
    requires(HasAGridFunction<solver_t>())
  {
    return *A;
  }

  // Whether impedance/voltage postprocessing is configured (mode analysis).
  bool HasImpedancePostprocessing() const { return !impedance_postpro.empty(); }
  bool HasCurrent() const
  {
    return std::any_of(impedance_postpro.begin(), impedance_postpro.end(),
                       [](const auto &p) { return p.second.has_current; });
  }
  bool HasVoltagePostprocessing() const { return !voltage_postpro.empty(); }

  // Access to number of padding digits.
  static constexpr auto GetPadDigitsDefault() { return pad_digits_default; }

  // Access to domain postprocessing objects. Use in electrostatic & magnetostatic matrix
  // measurement (see above).
  const auto &GetDomainPostOp() const { return dom_post_op; }

  // The electric and magnetic field energies of the last measurement, nondimensional: the
  // electric field energy with the high-frequency permittivity ε∞ of the
  // frequency-dependent materials
  // (DomainPostOperator::GetHighFrequencyElectricFieldEnergy), which, unlike the stored and
  // the material electric energies, is available for every material and does not vanish at
  // a zero of the permittivity, and the magnetic energy.
  std::pair<double, double> GetDomainFieldEnergies() const
    requires(HasEGridFunction<solver_t>())
  {
    return {dom_post_op.GetHighFrequencyElectricFieldEnergy(*E),
            measurement_cache.domain_H_field_energy_all};
  }

  // The L-vector of a magnetostatic solution, on the space of the domain energy operators
  // (broken across two-sided superconductor films, if any).
  void GetSolutionLVector(const Vector &a, Vector &a_l_out) const
    requires(solver_t == ProblemType::MAGNETOSTATIC)
  {
    const auto &nd_fespace = fem_op->GetSolutionNDSpace();
    a_l_out.SetSize(nd_fespace.GetVSize());
    a_l_out.UseDevice(true);
    nd_fespace.GetProlongationMatrix()->Mult(a, a_l_out);
  }

  // Expose MPI communicator from fem_op for electrostatic & magnetostatic matrix processing
  // (see above).
  auto GetComm() const { return fem_op->GetComm(); }
};

}  // namespace palace

#endif  // PALACE_MODELS_POST_OPERATOR_HPP
