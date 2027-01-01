// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "configfile.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <set>
#include <sstream>
#include <string_view>
#include <type_traits>
#include <variant>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include <mfem.hpp>
#include <nlohmann/json.hpp>

#include "communication.hpp"
#include "permittivitymodel.hpp"
#include "units.hpp"
#include "utils/conductivitymodel.hpp"
#include "utils/constants.hpp"
#include "utils/enum_string.hpp"

// This is similar to NLOHMANN_JSON_SERIALIZE_ENUM, but delegates to the single
// ToString/FromString mapping defined in enum_string.cpp (which also raises a descriptive
// error if the value/string cannot be found), so the enum<->string table lives in exactly
// one place.
#define PALACE_JSON_SERIALIZE_ENUM(ENUM_TYPE)                 \
  template <typename BasicJsonType>                           \
  inline void to_json(BasicJsonType &j, const ENUM_TYPE &e)   \
  {                                                           \
    j = ToString(e);                                          \
  }                                                           \
  template <typename BasicJsonType>                           \
  inline void from_json(const BasicJsonType &j, ENUM_TYPE &e) \
  {                                                           \
    FromString(j.template get<std::string>(), e);             \
  }

using json = nlohmann::json;
namespace palace
{
// to_json/from_json shims for the labels.hpp enums. These must live in palace scope (not
// palace::config) so argument-dependent lookup succeeds in nlohmann::json, and they
// delegate to the single ToString/FromString mapping in enum_string.cpp.
PALACE_JSON_SERIALIZE_ENUM(CoordinateSystem)
PALACE_JSON_SERIALIZE_ENUM(ProblemType)
PALACE_JSON_SERIALIZE_ENUM(EigenSolverBackend)
PALACE_JSON_SERIALIZE_ENUM(NonlinearEigenSolver)
PALACE_JSON_SERIALIZE_ENUM(SurfaceFlux)
PALACE_JSON_SERIALIZE_ENUM(InterfaceDielectric)
PALACE_JSON_SERIALIZE_ENUM(FrequencySampling)
PALACE_JSON_SERIALIZE_ENUM(TimeSteppingScheme)
PALACE_JSON_SERIALIZE_ENUM(Excitation)
PALACE_JSON_SERIALIZE_ENUM(LinearSolver)
PALACE_JSON_SERIALIZE_ENUM(KrylovSolver)
PALACE_JSON_SERIALIZE_ENUM(MultigridCycle)
PALACE_JSON_SERIALIZE_ENUM(MultigridCoarsening)
PALACE_JSON_SERIALIZE_ENUM(PreconditionerSide)
PALACE_JSON_SERIALIZE_ENUM(PMLSubdomainSolver)
PALACE_JSON_SERIALIZE_ENUM(SymbolicFactorization)
PALACE_JSON_SERIALIZE_ENUM(SparseCompression)
PALACE_JSON_SERIALIZE_ENUM(Orthogonalization)
PALACE_JSON_SERIALIZE_ENUM(DomainOrthogonalizationWeight)
PALACE_JSON_SERIALIZE_ENUM(Device)
PALACE_JSON_SERIALIZE_ENUM(InactivePortMode)
PALACE_JSON_SERIALIZE_ENUM(InteriorBoundaryOutput)
}  // namespace palace

namespace palace::config
{

namespace
{

// Standardize the subspace default on SLEPc's max(2*nev, nev+15) (resolved at parse time);
// previously ARPACK and SLEPc resolved an unset MaxSize differently.
inline int DefaultEigenSubspaceSize(int num_modes)
{
  return std::max(2 * num_modes, num_modes + 15);
}

int AtIndex(json::const_iterator port_it, std::string_view errmsg_parent)
{
  return port_it->at("Index").get<int>();
}

template <std::size_t N>
void ParseSymmetricMatrixData(const json &mat, const std::string &name,
                              SymmetricMatrixData<N> &data)
{
  auto it = mat.find(name);
  if (it != mat.end() && it->is_array())
  {
    // Attempt to parse as an array.
    data.s = it->get<std::array<double, N>>();
  }
  else
  {
    // Fall back to scalar parsing with default.
    double s = mat.value(name, data.s[0]);
    data.s.fill(s);
  }
  data.v = mat.value("MaterialAxes", data.v);
}

std::complex<double> ParseComplexNumber(const json &data, const char *name)
{
  double real = 0.0, imag = 0.0;
  if (data.is_number())
  {
    real = data.get<double>();
  }
  else
  {
    MFEM_VERIFY(
        data.is_array() && data.size() == 2 && data[0].is_number() && data[1].is_number(),
        "Material PoleResidue \"" << name << "\" must be a number or [real, imag]!");
    real = data[0].get<double>();
    imag = data[1].get<double>();
  }
  MFEM_VERIFY(std::isfinite(real) && std::isfinite(imag),
              "Material PoleResidue \"" << name << "\" must be finite!");
  return {real, imag};
}

double ParseFiniteNumber(const json &data, const char *name)
{
  const double value = data.at(name).get<double>();
  MFEM_VERIFY(std::isfinite(value),
              "Material permittivity parameter \"" << name << "\" must be finite!");
  return value;
}

// Helper function for extracting element data from the configuration file, either from a
// provided keyword argument of from a specified vector. In extracting the direction various
// checks are performed for validity of the input combinations.
void ParseElementData(const json &elem, bool required, internal::ElementData &data)
{
  data.attributes = elem.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(data.attributes);
  auto it = elem.find("Direction");
  if (it != elem.end() && it->is_array())
  {
    data.direction = it->get<std::array<double, 3>>();
    data.coordinate_system = elem.value("CoordinateSystem", data.coordinate_system);
  }
  else
  {
    // String direction - CoordinateSystem is implicit in the string value.
    MFEM_VERIFY(!elem.contains("CoordinateSystem"),
                "Cannot specify \"CoordinateSystem\" with string \"Direction\"!");
    std::tie(data.direction, data.coordinate_system) =
        ParseStringAsDirection(elem.value("Direction", ""), required);
  }
}

void ParseSurfaceCurrentElementData(const json &elem, SurfaceCurrentElementData &data)
{
  ParseElementData(elem, true, data);
  if (auto aperture = elem.find("Aperture"); aperture != elem.end())
  {
    data.aperture.emplace(*aperture);
  }
}

template <typename T>
std::ostream &operator<<(std::ostream &os, const std::vector<T> &data)
{
  os << fmt::format("{}", fmt::join(data, " "));
  return os;
}

template <typename T, std::size_t N>
std::ostream &operator<<(std::ostream &os, const std::array<T, N> &data)
{
  os << fmt::format("{}", fmt::join(data, " "));
  return os;
}

template <std::size_t N>
std::ostream &operator<<(std::ostream &os, const SymmetricMatrixData<N> &data)
{
  os << "s: " << data.s;
  int j = 0;
  for (const auto &x : data.v)
  {
    os << ", v" << j++ << ": " << x;
  }
  return os;
}

}  // namespace

// Parse optional JSON field into type T, returns default-constructed T if missing.
template <typename T>
T ParseOptional(const json &j, const std::string &key)
{
  if (auto it = j.find(key); it != j.end())
  {
    return T(*it);
  }
  return T{};
}

// Parse optional JSON array field into std::vector<T>, returns empty vector if missing.
template <typename T>
std::vector<T> ParseOptionalVector(const json &j, const std::string &key)
{
  std::vector<T> result;
  if (auto it = j.find(key); it != j.end())
  {
    for (const auto &elem : *it)
    {
      result.emplace_back(elem);
    }
  }
  return result;
}

// Parse optional JSON array into std::map<int, T> keyed by "Index", checking for
// duplicates.
template <typename T>
std::map<int, T> ParseOptionalMap(const json &j, const std::string &key,
                                  const std::string &type_name)
{
  std::map<int, T> result;
  if (auto it = j.find(key); it != j.end())
  {
    for (auto elem = it->begin(); elem != it->end(); ++elem)
    {
      auto index = AtIndex(elem, type_name);
      auto [iter, inserted] = result.try_emplace(index, *elem);
      MFEM_VERIFY(inserted, "Repeated \"Index\" found when processing "
                                << type_name << " in the configuration file!");
    }
  }
  return result;
}

ProblemData::ProblemData(const json &problem)
{
  type = problem.at("Type");  // Required
  verbose = problem.value("Verbose", verbose);
  output = problem.value("Output", output);

  // Parse output formats.
  auto output_formats_it = problem.find("OutputFormats");
  if (output_formats_it != problem.end())
  {
    output_formats.paraview = output_formats_it->value("Paraview", output_formats.paraview);
    output_formats.gridfunction =
        output_formats_it->value("GridFunction", output_formats.gridfunction);
    output_formats.interior_boundaries =
        output_formats_it->value("InteriorBoundaries", output_formats.interior_boundaries);
    if (output_formats.interior_boundaries == InteriorBoundaryOutput::TWO_SIDED &&
        !output_formats.paraview)
    {
      Mpi::Warning("config[\"Problem\"][\"OutputFormats\"][\"InteriorBoundaries\"] has no "
                   "effect without ParaView output, as it only applies to the ParaView "
                   "boundary data collection!\n");
    }
  }
}

RefinementData::RefinementData(const json &refinement)
{
  // Options for AMR.
  tol = refinement.value("Tol", tol);
  max_it = refinement.value("MaxIts", max_it);
  max_size = refinement.value("MaxSize", max_size);
  max_size_predicted = refinement.value("MaxSizePredicted", max_size_predicted);
  nonconformal = refinement.value("Nonconformal", nonconformal);
  max_nc_levels = refinement.value("MaxNCLevels", max_nc_levels);
  update_fraction = refinement.value("UpdateFraction", update_fraction);
  min_element_size = refinement.value("MinElementSize", min_element_size);
  MFEM_VERIFY(
      min_element_size >= 0.0,
      "config[\"Model\"][\"Refinement\"][\"MinElementSize\"] must be non-negative!");
  maximum_imbalance = refinement.value("MaximumImbalance", maximum_imbalance);
  save_adapt_iterations = refinement.value("SaveAdaptIterations", save_adapt_iterations);
  save_adapt_mesh = refinement.value("SaveAdaptMesh", save_adapt_mesh);

  // Options for a priori refinement.
  uniform_ref_levels = refinement.value("UniformLevels", uniform_ref_levels);
  ser_uniform_ref_levels = refinement.value("SerialUniformLevels", ser_uniform_ref_levels);
  auto boxes = refinement.find("Boxes");
  if (boxes != refinement.end())
  {
    for (auto it = boxes->begin(); it != boxes->end(); ++it)
    {
      auto bbmin = it->find("BoundingBoxMin");
      auto bbmax = it->find("BoundingBoxMax");
      BoxRefinementData &data = box_list.emplace_back();
      data.ref_levels = it->at("Levels");                // Required
      data.bbmin = bbmin->get<std::array<double, 3>>();  // Required
      data.bbmax = bbmax->get<std::array<double, 3>>();  // Required
    }
  }
  auto spheres = refinement.find("Spheres");
  if (spheres != refinement.end())
  {
    for (auto it = spheres->begin(); it != spheres->end(); ++it)
    {
      auto ctr = it->find("Center");
      SphereRefinementData &data = sphere_list.emplace_back();
      data.ref_levels = it->at("Levels");               // Required
      data.r = it->at("Radius");                        // Required
      data.center = ctr->get<std::array<double, 3>>();  // Required
    }
  }
}

ModelData::ModelData(const json &model)
{
  mesh = model.at("Mesh");  // Required
  L0 = model.value("L0", L0);
  Lc = model.value("Lc", Lc);
  axisymmetric = model.value("Axisymmetric", axisymmetric);
  remove_curvature = model.value("RemoveCurvature", remove_curvature);
  make_simplex = model.value("MakeSimplex", make_simplex);
  make_hex = model.value("MakeHexahedral", make_hex);
  reorder_elements = model.value("ReorderElements", reorder_elements);
  clean_unused_elements = model.value("CleanUnusedElements", clean_unused_elements);
  if (auto it = model.find("CrackInternalBoundaryElements"); it != model.end())
  {
    crack_bdr_elements = it->get<bool>();
  }
  refine_crack_elements = model.value("RefineCrackElements", refine_crack_elements);
  crack_displ_factor = model.value("CrackDisplacementFactor", crack_displ_factor);
  add_bdr_elements = model.value("AddInterfaceBoundaryElements", add_bdr_elements);
  export_prerefined_mesh = model.value("ExportPrerefinedMesh", export_prerefined_mesh);
  reorient_tet_mesh = model.value("ReorientTetMesh", reorient_tet_mesh);
  partitioning = model.value("Partitioning", partitioning);
  refinement = ParseOptional<RefinementData>(model, "Refinement");
}

namespace
{

// Parse the object form {"HighFrequencyLimit", "Terms"} of a frequency-dependent relative
// permittivity, with angular rates in rad/s.
PermittivityModelData ParsePermittivityModel(const json &permittivity)
{
  PermittivityModelData model;
  model.eps_inf = ParseFiniteNumber(permittivity, "HighFrequencyLimit");
  const auto &terms = permittivity.at("Terms");
  MFEM_VERIFY(terms.is_array() && !terms.empty(),
              "Permittivity \"Terms\" must be a nonempty array!");
  constexpr double ghz_to_angular_si = 2.0 * std::numbers::pi * 1.0e9;
  for (const auto &term : terms)
  {
    const std::string type = term.at("Type").get<std::string>();
    if (type == "Drude")
    {
      model.terms.push_back(
          DrudeData{ghz_to_angular_si * ParseFiniteNumber(term, "PlasmaFrequency"),
                    ghz_to_angular_si * ParseFiniteNumber(term, "CollisionFrequency")});
    }
    else if (type == "Debye")
    {
      model.terms.push_back(DebyeData{ParseFiniteNumber(term, "DeltaPermittivity"),
                                      ParseFiniteNumber(term, "RelaxationTime") * 1.0e-9});
    }
    else if (type == "Lorentz")
    {
      model.terms.push_back(
          LorentzData{ParseFiniteNumber(term, "DeltaPermittivity"),
                      ghz_to_angular_si * ParseFiniteNumber(term, "ResonanceFrequency"),
                      ghz_to_angular_si * ParseFiniteNumber(term, "DampingFrequency")});
    }
    else if (type == "PoleResidue")
    {
      model.terms.push_back(
          PermittivityPoleData{ParseComplexNumber(term.at("Pole"), "Pole"),
                               ParseComplexNumber(term.at("Residue"), "Residue")});
    }
    else if (type == "DjordjevicSarkar")
    {
      model.terms.push_back(DjordjevicSarkarData{
          ParseFiniteNumber(term, "Strength"),
          ghz_to_angular_si * ParseFiniteNumber(term, "LowerFrequency"),
          ghz_to_angular_si * ParseFiniteNumber(term, "UpperFrequency")});
    }
    else if (type == "MattisBardeen")
    {
      // The gap Δ(T) [eV], or that of the weak-coupling BCS theory at the critical
      // temperature [K].
      constexpr double ev_to_angular = electromagnetics::e_ / electromagnetics::hbar_;
      constexpr double kelvin_to_angular = electromagnetics::kB_ / electromagnetics::hbar_;
      const double T = ParseFiniteNumber(term, "Temperature");
      MFEM_VERIFY(term.contains("Gap") != term.contains("CriticalTemperature"),
                  "MattisBardeen permittivity term requires one of \"Gap\" and "
                  "\"CriticalTemperature\"!");
      double omega_gap;
      if (term.contains("Gap"))
      {
        omega_gap = ev_to_angular * ParseFiniteNumber(term, "Gap");
      }
      else
      {
        const double Tc = ParseFiniteNumber(term, "CriticalTemperature");
        MFEM_VERIFY(Tc > 0.0 && T >= 0.0 && T < Tc,
                    "MattisBardeen Temperature must be below the CriticalTemperature!");
        omega_gap = kelvin_to_angular * conductivity::BCS_GAP_RATIO * Tc *
                    conductivity::BCSGapRatio(T / Tc);
      }
      model.terms.push_back(MattisBardeenData{
          ParseFiniteNumber(term, "NormalConductivity") / electromagnetics::epsilon0_,
          omega_gap, kelvin_to_angular * T});
    }
    else if (type == "TabulatedConductivity")
    {
      TabulatedConductivityData data;
      data.omega = term.at("Frequency").get<std::vector<double>>();
      data.sigma1 = term.at("Sigma1").get<std::vector<double>>();
      data.sigma2 = term.at("Sigma2").get<std::vector<double>>();
      std::ranges::transform(data.omega, data.omega.begin(),
                             [](double f) { return ghz_to_angular_si * f; });
      for (auto *sigma : {&data.sigma1, &data.sigma2})
      {
        std::ranges::transform(*sigma, sigma->begin(),
                               [](double x) { return x / electromagnetics::epsilon0_; });
      }
      model.terms.push_back(std::move(data));
    }
    else
    {
      MFEM_ABORT("Unknown permittivity term Type \"" << type << "\"!");
    }
  }
  permittivity::CheckTerms(model.eps_inf, model.terms);
  return model;
}

}  // namespace

MaterialData::MaterialData(const json &domain)
{
  attributes = domain.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  ParseSymmetricMatrixData(domain, "Permeability", mu_r);
  ParseSymmetricMatrixData(domain, "LossTan", tandelta);
  ParseSymmetricMatrixData(domain, "Conductivity", sigma);
  lambda_L = domain.value("LondonDepth", lambda_L);

  const auto permittivity = domain.find("Permittivity");
  if (permittivity == domain.end() || !permittivity->is_object())
  {
    ParseSymmetricMatrixData(domain, "Permittivity", epsilon_r);
    return;
  }

  auto model = ParsePermittivityModel(*permittivity);
  epsilon_r = SymmetricMatrixData<3>(model.eps_inf);
  permittivity_terms = std::move(model.terms);
}

namespace
{

// Helper: parse an array of direction strings like "+X", "-y", "+z" (case-insensitive) into
// per-face flags. Empty strings are ignored.
std::array<bool, 6> ParsePMLDirections(const json &pml)
{
  std::array<bool, 6> directions{{false, false, false, false, false, false}};
  auto it = pml.find("Direction");
  if (it == pml.end())
  {
    return directions;
  }
  MFEM_VERIFY(it->is_array(),
              "\"PML.Direction\" must be an array of strings like \"+X\", \"-Y\"!");
  for (const auto &entry : *it)
  {
    auto s = entry.get<std::string>();
    if (s.empty())
    {
      continue;
    }
    const char axis = (s.size() == 2) ? std::tolower(s[1]) : '\0';
    MFEM_VERIFY((s[0] == '+' || s[0] == '-') && (axis == 'x' || axis == 'y' || axis == 'z'),
                "\"PML.Direction\" entries must be \"+X\", \"-X\", \"+Y\", \"-Y\", "
                "\"+Z\", or \"-Z\" (got: \""
                    << s << "\")!");
    const int face = (s[0] == '-') ? 0 : 1;  // 0 = negative face, 1 = positive face
    directions[2 * (axis - 'x') + face] = true;
  }
  return directions;
}

// Helper: parse a JSON field that may be a scalar or a 3-element array, writing into
// `out` in either case. Leaves `out` untouched if the field is missing or null.
void ParseScalarOrArray3(const json &pml, const std::string &key,
                         std::array<double, 3> &out)
{
  auto it = pml.find(key);
  if (it == pml.end() || it->is_null())
  {
    return;
  }
  if (it->is_array())
  {
    out = it->get<std::array<double, 3>>();
  }
  else
  {
    out.fill(it->get<double>());
  }
}

}  // namespace

PMLData::PMLData(const json &pml, bool extruded)
{
  if (extruded)
  {
    // The boundary to extrude the PML regions from, and their geometry.
    auto &ex = extrusion;
    ex.attributes = pml.at("Attributes").get<std::vector<int>>();  // Required
    std::ranges::sort(ex.attributes);
    ex.attributes.erase(std::ranges::unique(ex.attributes).begin(), ex.attributes.end());
    MFEM_VERIFY(!ex.attributes.empty(), "\"PML.Attributes\" must not be empty!");
    ex.thickness = pml.at("Thickness").get<double>();  // Required
    MFEM_VERIFY(ex.thickness > 0.0, "\"PML.Thickness\" must be positive!");
    ex.layers = pml.value("Layers", ex.layers);
    MFEM_VERIFY(ex.layers > 0, "\"PML.Layers\" must be positive!");
    if (auto it = pml.find("Center"); it != pml.end())
    {
      // A point [x, y, z], or the two corners [[x1, y1, z1], [x2, y2, z2]] of an
      // axis-aligned box, kept as its lower and upper corners.
      auto IsPoint = [](const json &x)
      {
        return x.is_array() && x.size() == 3 &&
               std::ranges::all_of(x, [](const json &c) { return c.is_number(); });
      };
      const bool point = IsPoint(*it);
      MFEM_VERIFY(point || (it->is_array() && it->size() == 2 && IsPoint((*it)[0]) &&
                            IsPoint((*it)[1])),
                  "\"PML.Center\" must be a point [x, y, z] or the two corners [[x1, y1, "
                  "z1], [x2, y2, z2]] of a box!");
      if (point)
      {
        ex.center[0] = ex.center[1] = it->get<std::array<double, 3>>();
      }
      else
      {
        const auto corners = it->get<std::array<std::array<double, 3>, 2>>();
        MFEM_VERIFY(corners[0] != corners[1],
                    "\"PML.Center\" is a box with two equal corners, give the point [x, y, "
                    "z] instead!");
        for (int c = 0; c < 3; c++)
        {
          ex.center[0][c] = std::min(corners[0][c], corners[1][c]);
          ex.center[1][c] = std::max(corners[0][c], corners[1][c]);
        }
      }
      ex.has_center = true;
    }
    if (auto it = pml.find("Extrusion"); it != pml.end())
    {
      MFEM_VERIFY(it->is_string() && (*it == "Normal" || *it == "Radial"),
                  "\"PML.Extrusion\" must be \"Normal\" or \"Radial\"!");
      ex.type = (*it == "Normal") ? Extrusion::Type::NORMAL : Extrusion::Type::RADIAL;
      MFEM_VERIFY(ex.type != Extrusion::Type::NORMAL || !ex.has_center,
                  "\"PML.Center\" is only used for the radial extrusion, not with "
                  "\"Extrusion\": \"Normal\"!");
    }
    ex.back_attribute = pml.value("BackAttribute", ex.back_attribute);
    MFEM_VERIFY(!pml.contains("BackAttribute") || ex.back_attribute > 0,
                "\"PML.BackAttribute\" must be positive!");
  }
  else
  {
    attributes = pml.at("Attributes").get<std::vector<int>>();  // Required
  }
  std::ranges::sort(attributes);
  attributes.erase(std::ranges::unique(attributes).begin(), attributes.end());

  const bool has_direction = !extruded && pml.find("Direction") != pml.end();
  const bool has_thickness = !extruded && pml.find("Thickness") != pml.end();
  autodetect_geometry = !has_direction && !has_thickness;
  MFEM_VERIFY(has_direction == has_thickness,
              "\"PML.Direction\" and \"PML.Thickness\" must be specified together (or "
              "both omitted, to detect the layer geometry from the mesh)!");

  directions = ParsePMLDirections(pml);

  if (has_thickness)
  {
    auto it = pml.find("Thickness");
    if (it->is_array())
    {
      thickness = it->get<std::array<double, 6>>();
    }
    else
    {
      // Scalar: apply to every face of the directions.
      const double d = it->get<double>();
      for (std::size_t i = 0; i < thickness.size(); i++)
      {
        thickness[i] = directions[i] ? d : 0.0;
      }
    }
  }

  order = pml.value("Order", order);
  MFEM_VERIFY(order >= 2,
              "\"PML.Order\" must be ≥ 2 to preserve continuity of the material tensor "
              "and its first derivative across the PML/physical interface (got "
                  << order << ")!");

  // Peak conductivity: given per axis, or, for the axes without a nonnegative value (null,
  // negative, or "Auto"), computed from the size of the PML elements, or from the
  // reflection target if one is specified.
  const bool has_reflection_target = pml.find("ReflectionTarget") != pml.end();
  if (auto it = pml.find("SigmaMax"); it != pml.end() && it->is_string())
  {
    MFEM_VERIFY(it->get<std::string>() == "Auto",
                "\"PML.SigmaMax\" must be a number, an array of 3 numbers, or \"Auto\"!");
    MFEM_VERIFY(!has_reflection_target,
                "\"PML.ReflectionTarget\" is not used with \"PML.SigmaMax\": \"Auto\", "
                "which computes the conductivity from the size of the PML elements!");
  }
  else
  {
    ParseScalarOrArray3(pml, "SigmaMax", sigma_max);
  }
  sigma_auto = !has_reflection_target;
  ParseScalarOrArray3(pml, "KappaMax", kappa_max);
  ParseScalarOrArray3(pml, "AlphaMax", alpha_max);
  MFEM_VERIFY(std::ranges::all_of(kappa_max, [](double k) { return k >= 1.0; }),
              "\"PML.KappaMax\" entries must be ≥ 1!");
  MFEM_VERIFY(std::ranges::all_of(alpha_max, [](double a) { return a >= 0.0; }),
              "\"PML.AlphaMax\" entries must be nonnegative!");
  // The extruded PML stretches the single direction of the rays of the extrusion.
  auto IsScalar = [](const std::array<double, 3> &v)
  { return v[0] == v[1] && v[1] == v[2]; };
  MFEM_VERIFY(!extruded ||
                  (IsScalar(sigma_max) && IsScalar(kappa_max) && IsScalar(alpha_max)),
              "\"PML.SigmaMax\", \"PML.KappaMax\", and \"PML.AlphaMax\" must be scalars "
              "for config[\"Boundaries\"][\"PML\"]!");

  reflection_target = pml.value("ReflectionTarget", reflection_target);
  MFEM_VERIFY(reflection_target > 0.0 && reflection_target < 1.0,
              "\"PML.ReflectionTarget\" must be in (0, 1) (got " << reflection_target
                                                                 << ")!");

  frequency_dependent = pml.value("FrequencyDependent", frequency_dependent);
  reference_frequency = pml.value("ReferenceFrequency", reference_frequency);

  // For a static stretch, the complex frequency shift only changes the constant stretch
  // factor κ + σ / (α + iω₀), which is the same as the one of different κ and σ.
  MFEM_VERIFY(frequency_dependent ||
                  std::ranges::all_of(alpha_max, [](double a) { return a == 0.0; }),
              "\"PML.AlphaMax\" requires \"PML.FrequencyDependent\": for a static PML, the "
              "complex frequency shift is equivalent to a different \"KappaMax\" and "
              "\"SigmaMax\"!");

  if (frequency_dependent && pml.find("ReferenceFrequency") != pml.end())
  {
    Mpi::Warning("\"PML.ReferenceFrequency\" is ignored when "
                 "\"PML.FrequencyDependent\" is true.\n");
  }

  allow_refinement = pml.value("AllowRefinement", allow_refinement);
}

DomainEnergyData::DomainEnergyData(const json &domain)
{
  attributes = domain.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
}

ProbeData::ProbeData(const json &probe)
{
  center = probe.at("Center").get<std::array<double, 3>>();  // Required
}

DomainPostData::DomainPostData(const json &postpro)
{
  energy = ParseOptionalMap<DomainEnergyData>(postpro, "Energy", "\"Energy\" domain");
  probe = ParseOptionalMap<ProbeData>(postpro, "Probe", "\"Probe\" point");

  // Store all unique postprocessing domain attributes.
  for (const auto &[idx, data] : energy)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  std::ranges::sort(attributes);
  attributes.erase(std::ranges::unique(attributes).begin(), attributes.end());
  attributes.shrink_to_fit();
}

CurrentDipoleData::CurrentDipoleData(const json &source)
{
  const auto &dir = source.at("Direction");  // Required
  if (dir.is_array())
  {
    direction = dir.get<std::array<double, 3>>();
    double norm = direction[0] * direction[0] + direction[1] * direction[1] +
                  direction[2] * direction[2];
    for (auto &x : direction)
    {
      x /= norm;
    }
  }
  else
  {
    auto direction_and_coord = ParseStringAsDirection(dir.get<std::string>());
    direction = direction_and_coord.first;
  }
  center = source.at("Center").get<std::array<double, 3>>();  // Required
  moment = source.at("Moment");                               // Required
}

PlaneWaveData::PlaneWaveData(const json &source)
{
  excitation = source.at("Excitation");  // Required
  MFEM_VERIFY(excitation > 0, "\"Excitation\" of a plane wave must be positive!");
  attributes = source.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  auto ParseDirection = [](const json &dir)
  {
    if (dir.is_array())
    {
      return dir.get<std::array<double, 3>>();
    }
    return ParseStringAsDirection(dir.get<std::string>()).first;
  };
  direction = ParseDirection(source.at("Direction"));        // Required
  polarization = ParseDirection(source.at("Polarization"));  // Required
  amplitude = source.value("Amplitude", amplitude);
  MFEM_VERIFY(amplitude > 0.0 && std::isfinite(amplitude),
              "\"Amplitude\" of a plane wave must be positive and finite!");
  origin = source.value("Origin", origin);
}

DomainData::DomainData(const json &domains)
{
  for (const auto &d : domains.at("Materials"))
  {
    materials.emplace_back(d);
  }
  current_dipole = ParseOptionalMap<CurrentDipoleData>(domains, "CurrentDipole",
                                                       "\"CurrentDipole\" source");
  plane_wave =
      ParseOptionalMap<PlaneWaveData>(domains, "PlaneWave", "\"PlaneWave\" source");
  std::map<int, int> plane_wave_excitations;
  for (const auto &[idx, data] : plane_wave)
  {
    auto [it, inserted] = plane_wave_excitations.try_emplace(data.excitation, idx);
    MFEM_VERIFY(inserted, "Plane waves "
                              << it->second << " and " << idx
                              << " have the same \"Excitation\" " << data.excitation
                              << ": an excitation can have only one plane wave!");
  }
  postpro = ParseOptional<DomainPostData>(domains, "Postprocessing");
  if (auto it = domains.find("PML"); it != domains.end())
  {
    MFEM_VERIFY(it->is_array(),
                "config[\"Domains\"][\"PML\"] should specify an array of PML blocks in "
                "the configuration file!");
    for (const auto &p : *it)
    {
      pml.emplace_back(p);
    }
  }

  // Store all unique domain attributes.
  for (const auto &data : materials)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  std::ranges::sort(attributes);
  attributes.erase(std::ranges::unique(attributes).begin(), attributes.end());
  attributes.shrink_to_fit();
  for (const auto &attr : postpro.attributes)
  {
    MFEM_VERIFY(
        std::ranges::binary_search(attributes, attr),
        fmt::format("Domain postprocessing attribute {:d} has no corresponding entry in "
                    "config[\"Domains\"][\"Materials\"]!",
                    attr));
  }
  std::vector<int> pml_attributes;
  for (const auto &data : pml)
  {
    for (const auto &attr : data.attributes)
    {
      MFEM_VERIFY(std::ranges::binary_search(attributes, attr),
                  fmt::format("PML attribute {:d} has no corresponding entry in "
                              "config[\"Domains\"][\"Materials\"]!",
                              attr));
    }
    pml_attributes.insert(pml_attributes.end(), data.attributes.begin(),
                          data.attributes.end());
  }
  std::ranges::sort(pml_attributes);
  const auto dup = std::ranges::adjacent_find(pml_attributes);
  MFEM_VERIFY(dup == pml_attributes.end(),
              fmt::format("PML attribute {:d} is specified in more than one PML block!",
                          (dup != pml_attributes.end()) ? *dup : 0));
}

PecBoundaryData::PecBoundaryData(const json &pec)
{
  attributes = pec.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
}

PmcBoundaryData::PmcBoundaryData(const json &pmc)
{
  attributes = pmc.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
}

WavePortPecBoundaryData::WavePortPecBoundaryData(const json &auxpec)
{
  attributes = auxpec.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
}

FarfieldBoundaryData::FarfieldBoundaryData(const json &absorbing)
{
  attributes = absorbing.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  order = absorbing.value("Order", order);
}

ConductivityData::ConductivityData(const json &boundary)
{
  attributes = boundary.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  MFEM_VERIFY(boundary.contains("Conductivity") || boundary.contains("Permittivity"),
              "Conductivity boundary requires \"Conductivity\" or \"Permittivity\"!");
  sigma = boundary.value("Conductivity", sigma);
  if (const auto it = boundary.find("Permittivity"); it != boundary.end())
  {
    if (it->is_object())
    {
      permittivity = ParsePermittivityModel(*it);
    }
    else
    {
      permittivity = PermittivityModelData{it->get<double>()};
      MFEM_VERIFY(std::isfinite(permittivity->eps_inf) && permittivity->eps_inf > 0.0,
                  "Conductivity boundary \"Permittivity\" must be positive!");
    }
  }
  mu_r = boundary.value("Permeability", mu_r);
  h = boundary.value("Thickness", h);
  external = boundary.value("External", external);
  crack = boundary.value("Crack", crack);
  crack_given = boundary.contains("Crack");
}

ImpedanceData::ImpedanceData(const json &boundary)
{
  attributes = boundary.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  Rs = boundary.value("Rs", Rs);
  Ls = boundary.value("Ls", Ls);
  Cs = boundary.value("Cs", Cs);
  crack = boundary.value("Crack", crack);
}

int ParsePortExcitation(const json &port, int index)
{
  auto it = port.find("Excitation");
  if (it == port.end())
  {
    return 0;  // Not excited
  }
  else if (it->is_boolean())
  {
    return int(it->get<bool>());  // 0 false; 1 true
  }
  else if (it->is_number_integer())
  {
    int val = it->get<int>();
    MFEM_VERIFY(
        val >= 0,
        fmt::format("\"Excitation\" on port index {:d} must be non-negative; got {:d}",
                    index, val));
    return val;
  }
  else
  {
    MFEM_ABORT(fmt::format("\"Excitation\" on port index {:d} could not be parsed "
                           "as a bool or non-negative integer; got {}",
                           index, it->dump(2)));
  }
}

// Group the excited sources (excitation != 0) of the given index-keyed source maps by
// excitation index.
template <typename... Sources>
std::map<int, std::vector<int>> GroupByExcitation(const Sources &...sources)
{
  std::map<int, std::vector<int>> groups;
  auto add = [&groups](const auto &map)
  {
    for (const auto &[idx, data] : map)
    {
      if (data.excitation != 0)
      {
        groups[data.excitation].emplace_back(idx);
      }
    }
  };
  (add(sources), ...);
  return groups;
}

// Whether every excitation drives a single source (the S-parameter or inductance-matrix
// case).
bool SingleSourceExcitations(const std::map<int, std::vector<int>> &groups)
{
  return !groups.empty() &&
         std::ranges::all_of(groups, [](const auto &x) { return x.second.size() == 1; });
}

// For single-source excitations the excitation index must equal the source index so a
// matrix column is unambiguous; a lone "Excitation": true (1) is also accepted and upgraded
// to the source index.
bool SingleSourceExcitationsMatchIndices(const std::map<int, std::vector<int>> &groups)
{
  const auto &ext1 = *groups.begin();
  return (groups.size() == 1 && (ext1.first == 1 || ext1.second[0] == ext1.first)) ||
         std::ranges::all_of(groups, [](const auto &x) { return x.first == x.second[0]; });
}

// Upgrade excitation = 1 to the source index, once the excitations are known to be single
// and consistent.
template <typename... Sources>
void UpgradeUnitExcitation(Sources &...sources)
{
  auto upgrade = [](auto &map)
  {
    for (auto &[idx, data] : map)
    {
      if (data.excitation == 1)
      {
        data.excitation = idx;
      }
    }
  };
  (upgrade(sources), ...);
}

RationalImpedanceData::RationalImpedanceData(const json &boundary)
{
  attributes = boundary.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  num = boundary.at("Numerator").get<std::vector<double>>();    // Required
  den = boundary.at("Denominator").get<std::vector<double>>();  // Required
  MFEM_VERIFY(!num.empty() && !den.empty(),
              "Rational impedance \"Numerator\" and \"Denominator\" must be nonempty!");
  MFEM_VERIFY(std::ranges::any_of(den, [](double c) { return c != 0.0; }),
              "Rational impedance \"Denominator\" must have a nonzero coefficient!");
  MFEM_VERIFY(std::ranges::any_of(num, [](double c) { return c != 0.0; }),
              "Rational impedance \"Numerator\" must have a nonzero coefficient!");
  crack = boundary.value("Crack", crack);
}

SuperconductorData::SuperconductorData(const json &boundary)
{
  attributes = boundary.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  lambda_L = boundary.value("PenetrationDepth", lambda_L);
  thickness = boundary.value("Thickness", thickness);
  Ls = boundary.value("KineticInductance", Ls);
  two_sided = boundary.value("TwoSided", two_sided);

  // Require exactly one of {(PenetrationDepth, Thickness), KineticInductance}. The (λ, d)
  // form defines the kinetic sheet inductance as L_ksq = mu0 * lambda * coth(d/lambda); the
  // direct form supplies L_ksq itself.
  const bool has_lambda_d = (lambda_L != 0.0 || thickness != 0.0);
  const bool has_Ls = (Ls != 0.0);
  MFEM_VERIFY(has_lambda_d != has_Ls,
              "Superconductor boundary requires exactly one of {(\"PenetrationDepth\", "
              "\"Thickness\"), \"KineticInductance\"}!");
  if (has_lambda_d)
  {
    MFEM_VERIFY(
        lambda_L > 0.0 && thickness > 0.0,
        "Superconductor boundary \"PenetrationDepth\" and \"Thickness\" must both be "
        "positive!");
  }
  else
  {
    MFEM_VERIFY(Ls > 0.0,
                "Superconductor boundary \"KineticInductance\" must be positive!");
  }
  MFEM_VERIFY(!two_sided || has_lambda_d,
              "Superconductor boundary \"TwoSided\" requires the (\"PenetrationDepth\", "
              "\"Thickness\") form!");
}

LumpedPortData::LumpedPortData(const json &port)
{
  int index = port.at("Index");  // Required
  R = port.value("R", R);
  L = port.value("L", L);
  C = port.value("C", C);
  Rs = port.value("Rs", Rs);
  Ls = port.value("Ls", Ls);
  Cs = port.value("Cs", Cs);

  excitation = ParsePortExcitation(port, index);
  excitation_amplitude = port.value("ExcitationAmplitude", excitation_amplitude);
  excitation_phase = port.value("ExcitationPhase", excitation_phase);
  MFEM_VERIFY(excitation != 0 || (!port.contains("ExcitationAmplitude") &&
                                  !port.contains("ExcitationPhase")),
              fmt::format("\"ExcitationAmplitude\" and \"ExcitationPhase\" on lumped port "
                          "index {:d} require a nonzero \"Excitation\"",
                          index));
  MFEM_VERIFY(excitation_amplitude > 0.0 && std::isfinite(excitation_amplitude),
              fmt::format("\"ExcitationAmplitude\" on lumped port index {:d} must be "
                          "positive and finite; got {:.6e}",
                          index, excitation_amplitude));
  MFEM_VERIFY(std::isfinite(excitation_phase),
              fmt::format("\"ExcitationPhase\" on lumped port index {:d} must be finite; "
                          "got {:.6e}",
                          index, excitation_phase));
  active = port.value("Active", active);
  include_in_synthesis = port.value("IncludeInSynthesis", include_in_synthesis);
  MFEM_VERIFY(!(excitation != 0 && !include_in_synthesis),
              fmt::format("\"IncludeInSynthesis\" cannot be false on lumped port index "
                          "{:d} because it is excited; the excitation vector is always "
                          "added to the synthesis basis.",
                          index));
  synthesis_anchor = port.value("SynthesisAnchor", synthesis_anchor);
  MFEM_VERIFY(!(synthesis_anchor && L == 0.0 && Ls == 0.0),
              fmt::format("\"SynthesisAnchor\" cannot be true on lumped port index {:d} "
                          "because it has no inductance (a nonzero \"L\" or \"Ls\" is "
                          "required); the anchor solve computes the quasistatic response "
                          "of an inductive (junction) port.",
                          index));
  MFEM_VERIFY(!(synthesis_anchor && !include_in_synthesis),
              fmt::format("\"SynthesisAnchor\" cannot be true on lumped port index {:d} "
                          "because it has \"IncludeInSynthesis\" false; anchor vectors "
                          "are part of the synthesis basis.",
                          index));
  MFEM_VERIFY(!(synthesis_anchor && !active),
              fmt::format("\"SynthesisAnchor\" cannot be true on lumped port index {:d} "
                          "because it has \"Active\" false, which leaves its inductance "
                          "out of the model.",
                          index));
  // Decision 929: the optional "Length" geometry override of a ragged planar element
  // (mesh units, along the element's Direction): > 0 when present, Cartesian only.
  auto ParseLengthOverride = [&](const json &e, internal::ElementData &elem)
  {
    elem.length = e.value("Length", 0.0);
    MFEM_VERIFY(e.find("Length") == e.end() || elem.length > 0.0,
                fmt::format("Lumped port index {:d}: \"Length\" must be positive (mesh "
                            "units, measured along the element's \"Direction\")!",
                            index));
    MFEM_VERIFY(elem.length == 0.0 || elem.coordinate_system == CoordinateSystem::CARTESIAN,
                fmt::format("Lumped port index {:d}: \"Length\" applies to a Cartesian "
                            "(uniform) element only!",
                            index));
  };
  if (port.contains("Attributes"))
  {
    auto &elem = elements.emplace_back();
    ParseElementData(port, true, elem);
    ParseLengthOverride(port, elem);
  }
  else
  {
    for (const auto &e : port.at("Elements"))
    {
      auto &elem = elements.emplace_back();
      ParseElementData(e, true, elem);
      ParseLengthOverride(e, elem);
    }
  }
}

TerminalData::TerminalData(const json &terminal)
{
  attributes = terminal.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
}

PrescribedPotentialData::PrescribedPotentialData(const json &potential)
{
  attributes = potential.at("Attributes").get<std::vector<int>>();  // Required
  std::sort(attributes.begin(), attributes.end());
  data_file = potential.at("DataFile").get<std::string>();  // Required
  terminal_attributes = potential.value("TerminalAttributes", std::vector<int>{});
  std::sort(terminal_attributes.begin(), terminal_attributes.end());
  MFEM_VERIFY(std::adjacent_find(terminal_attributes.begin(), terminal_attributes.end()) ==
                      terminal_attributes.end() &&
                  std::none_of(terminal_attributes.begin(), terminal_attributes.end(),
                               [&](int attribute)
                               {
                                 return std::binary_search(attributes.begin(),
                                                           attributes.end(), attribute);
                               }),
              "PrescribedPotential TerminalAttributes must be unique and disjoint from "
              "Attributes!");
}

PeriodicBoundaryData::PeriodicBoundaryData(const json &periodic)
{
  auto floquet = periodic.find("FloquetWaveVector");
  if (floquet != periodic.end())
  {
    wave_vector = floquet->get<std::array<double, 3>>();
  }

  auto fref = periodic.find("FloquetReferenceFrequency");
  if (fref != periodic.end())
  {
    floquet_reference_freq = fref->get<double>();
  }

  const auto &pairs = periodic.at("BoundaryPairs");
  for (const auto &pair : pairs)
  {
    PeriodicData &data = boundary_pairs.emplace_back();
    data.donor_attributes = pair.at("DonorAttributes").get<std::vector<int>>();  // Required
    data.receiver_attributes =
        pair.at("ReceiverAttributes").get<std::vector<int>>();  // Required
    auto translation = pair.find("Translation");
    if (translation != pair.end())
    {
      std::array<double, 3> translation_array = translation->get<std::array<double, 3>>();
      for (int i = 0; i < 3; i++)
      {
        data.affine_transform[i * 4 + i] = 1.0;
        data.affine_transform[i * 4 + 3] = translation_array[i];
      }
      data.affine_transform[3 * 4 + 3] = 1.0;
    }
    auto transformation = pair.find("AffineTransformation");
    if (transformation != pair.end())
    {
      data.affine_transform = transformation->get<std::array<double, 16>>();
    }
  }
}

WavePortData::WavePortData(const json &port)
{
  int index = port.at("Index");                                // Required
  attributes = port.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  mode_idx = port.value("Mode", mode_idx);
  d_offset = port.value("Offset", d_offset);
  target = port.value("Target", target);
  eigen_solver = port.value("SolverType", eigen_solver);
  excitation = ParsePortExcitation(port, index);
  active = port.value("Active", active);
  include_in_synthesis = port.value("IncludeInSynthesis", include_in_synthesis);
  MFEM_VERIFY(!(excitation != 0 && !include_in_synthesis),
              fmt::format("\"IncludeInSynthesis\" cannot be false on wave port index "
                          "{:d} because it is excited; the excitation vector is always "
                          "added to the synthesis basis.",
                          index));
  ksp_max_its = port.value("MaxIts", ksp_max_its);
  ksp_tol = port.value("KSPTol", ksp_tol);
  if (auto it = port.find("ComplexCoarseSolve"); it != port.end())
  {
    complex_coarse_solve = it->get<bool>();
  }
  eig_tol = port.value("EigenTol", eig_tol);
  max_size = port.value("MaxSize", max_size);
  verbose = port.value("Verbose", verbose);
  if (auto it = port.find("VoltagePath"); it != port.end())
  {
    for (const auto &pt : *it)
    {
      voltage_path.push_back(pt.get<std::vector<double>>());
    }
  }
  if (auto it = port.find("PolarityAttributes"); it != port.end())
  {
    auto pa = it->get<std::vector<int>>();
    MFEM_VERIFY(pa.size() == 2,
                "WavePort \"PolarityAttributes\" must be exactly two attributes "
                "[high, low] (signal terminal first, ground terminal second)!");
    MFEM_VERIFY(voltage_path.empty(),
                "WavePort \"VoltagePath\" and \"PolarityAttributes\" are mutually "
                "exclusive — \"VoltagePath\" already pins polarity!");
    polarity_attributes = {pa[0], pa[1]};
  }

  // Resolve subspace sentinel: fed directly into ModeEigenSolver → SLEPc/ARPACK.
  if (max_size <= 0)
  {
    max_size = DefaultEigenSubspaceSize(mode_idx);
  }
}

FloquetPortData::FloquetPortData(const json &port)
{
  int index = port.at("Index");                                // Required
  attributes = port.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  excitation = ParsePortExcitation(port, index);
  inc_polarization = port.value("IncidentPolarization", inc_polarization);
  max_order = port.value("MaxOrder", max_order);
}

SurfaceCurrentApertureData::SurfaceCurrentApertureData(const json &aperture)
{
  attributes = aperture.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);

  const auto &input_direction = aperture.at("Direction");  // Required
  if (input_direction.is_array())
  {
    direction = input_direction.get<std::array<double, 3>>();
  }
  else
  {
    CoordinateSystem coordinate_system;
    std::tie(direction, coordinate_system) =
        ParseStringAsDirection(input_direction.get<std::string>(), true);
    MFEM_VERIFY(coordinate_system == CoordinateSystem::CARTESIAN,
                "SurfaceCurrent Aperture \"Direction\" must be Cartesian!");
  }

  double norm2 = 0.0;
  for (double x : direction)
  {
    MFEM_VERIFY(std::isfinite(x),
                "SurfaceCurrent Aperture \"Direction\" must contain finite values!");
    norm2 += x * x;
  }
  MFEM_VERIFY(norm2 > 0.0, "SurfaceCurrent Aperture \"Direction\" must be nonzero!");
  const double inv_norm = 1.0 / std::sqrt(norm2);
  for (double &x : direction)
  {
    x *= inv_norm;
  }
}

SurfaceCurrentData::SurfaceCurrentData(const json &source)
{
  if (source.contains("Attributes"))
  {
    auto &elem = elements.emplace_back();
    ParseSurfaceCurrentElementData(source, elem);
  }
  else
  {
    for (const auto &e : source.at("Elements"))
    {
      auto &elem = elements.emplace_back();
      ParseSurfaceCurrentElementData(e, elem);
    }
  }
  if (source.contains("InactiveMode"))
  {
    inactive_port_mode = source.at("InactiveMode").get<InactivePortMode>();
  }
}

SurfaceFluxData::SurfaceFluxData(const json &flux)
{
  attributes = flux.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  type = flux.at("Type");  // Required
  two_sided = flux.value("TwoSided", two_sided);
  auto ctr = flux.find("Center");
  if (ctr != flux.end())
  {
    center = ctr->get<std::array<double, 3>>();
    no_center = false;
  }
}

InterfaceDielectricData::InterfaceDielectricData(const json &dielectric)
{
  attributes = dielectric.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);
  edge_attributes = dielectric.value("EdgeAttributes", std::vector<int>{});
  std::sort(edge_attributes.begin(), edge_attributes.end());
  automatic_edges = dielectric.value("AutomaticEdges", automatic_edges);
  edge_exclude_attributes = dielectric.value("EdgeExcludeAttributes", std::vector<int>{});
  std::sort(edge_exclude_attributes.begin(), edge_exclude_attributes.end());
  edge_exclude_segments =
      dielectric.value("EdgeExcludeSegments", std::vector<std::array<double, 6>>{});
  edge_exclude_segment_tolerance =
      dielectric.value("EdgeExcludeSegmentTolerance", edge_exclude_segment_tolerance);
  edge_exclude_segment_sagittas =
      dielectric.value("EdgeExcludeSegmentSagittas", std::vector<double>{});
  edge_distances = dielectric.value("EdgeDistances", std::vector<double>{});
  std::sort(edge_distances.begin(), edge_distances.end());
  edge_distance_smoothing =
      dielectric.value("EdgeDistanceSmoothing", edge_distance_smoothing);
  localize_edge_energy = dielectric.value("LocalizeEdgeEnergy", localize_edge_energy);
  save_local_edge_energy = dielectric.value("SaveLocalEdgeEnergy", save_local_edge_energy);
  ownership_data_file = dielectric.value("OwnershipDataFile", ownership_data_file);
  ownership_group = dielectric.value("OwnershipGroup", ownership_group);
  ownership_slot = dielectric.value("OwnershipSlot", ownership_slot);
  ownership_quadrature_order =
      dielectric.value("OwnershipQuadratureOrder", ownership_quadrature_order);
  if (auto it = dielectric.find("EdgeFrameNormal"); it != dielectric.end())
  {
    edge_frame_normal = it->get<std::array<double, 3>>();
  }
  flux_recovery = dielectric.value("FluxRecovery", flux_recovery);
  if (auto it = dielectric.find("Region"); it != dielectric.end())
  {
    region.emplace();
    MFEM_VERIFY(it->contains("BoxMin") == it->contains("BoxMax"),
                "Interface dielectric \"Region\" requires \"BoxMin\" and \"BoxMax\" "
                "together!");
    if (it->contains("BoxMin"))
    {
      region->box_min = it->at("BoxMin").get<std::array<double, 3>>();
      region->box_max = it->at("BoxMax").get<std::array<double, 3>>();
    }
    region->segments = it->value("Segments", std::vector<std::array<double, 6>>{});
    region->distance = it->value("Distance", region->distance);
    region->normal = it->value("Normal", region->normal);
    MFEM_VERIFY(region->box_min || !region->segments.empty(),
                "Interface dielectric \"Region\" requires a box (\"BoxMin\", "
                "\"BoxMax\") or \"Segments\"!");
    MFEM_VERIFY(region->segments.empty() == !it->contains("Distance"),
                "Interface dielectric \"Region\" \"Segments\" and \"Distance\" are "
                "required together!");
    MFEM_VERIFY(region->segments.empty() ||
                    (std::isfinite(region->distance) && region->distance > 0.0),
                "Interface dielectric \"Region\" \"Distance\" must be finite and "
                "positive!");
    MFEM_VERIFY(!region->box_min ||
                    std::all_of(region->box_min->begin(), region->box_min->end(),
                                [](double v) { return std::isfinite(v); }) &&
                        std::all_of(region->box_max->begin(), region->box_max->end(),
                                    [](double v) { return std::isfinite(v); }) &&
                        (*region->box_min)[0] <= (*region->box_max)[0] &&
                        (*region->box_min)[1] <= (*region->box_max)[1] &&
                        (*region->box_min)[2] <= (*region->box_max)[2],
                "Interface dielectric \"Region\" box bounds must be finite and "
                "ordered!");
    MFEM_VERIFY(std::all_of(region->segments.begin(), region->segments.end(),
                            [](const std::array<double, 6> &segment)
                            {
                              return std::all_of(segment.begin(), segment.end(),
                                                 [](double v)
                                                 { return std::isfinite(v); }) &&
                                     (segment[0] != segment[3] ||
                                      segment[1] != segment[4] || segment[2] != segment[5]);
                            }),
                "Interface dielectric \"Region\" \"Segments\" must be finite segments "
                "of nonzero length!");
    MFEM_VERIFY(std::all_of(region->normal.begin(), region->normal.end(),
                            [](double v) { return std::isfinite(v); }) &&
                    (region->normal[0] != 0.0 || region->normal[1] != 0.0 ||
                     region->normal[2] != 0.0),
                "Interface dielectric \"Region\" \"Normal\" must be finite and nonzero!");
  }
  if (auto it = dielectric.find("EdgeRefinement"); it != dielectric.end())
  {
    edge_refinement.emplace();
    edge_refinement->radius = it->at("Radius");
    edge_refinement->elements_per_radius = it->at("ElementsPerRadius");
    edge_refinement->outer_radius_factor =
        it->value("OuterRadiusFactor", edge_refinement->outer_radius_factor);
    edge_refinement->core_indicator_weight =
        it->value("CoreIndicatorWeight", edge_refinement->core_indicator_weight);
  }
  type = dielectric.value("Type", type);
  const bool ownership_enabled = !ownership_data_file.empty();
  const bool ownership_requested = dielectric.contains("OwnershipDataFile") ||
                                   dielectric.contains("OwnershipGroup") ||
                                   dielectric.contains("OwnershipSlot") ||
                                   dielectric.contains("OwnershipQuadratureOrder");
  MFEM_VERIFY(!ownership_requested ||
                  (ownership_enabled && dielectric.contains("OwnershipDataFile") &&
                   dielectric.contains("OwnershipGroup") &&
                   dielectric.contains("OwnershipSlot") &&
                   dielectric.contains("OwnershipQuadratureOrder")),
              "All interface ownership fields must be present and the data file nonempty!");
  MFEM_VERIFY(ownership_enabled == (ownership_group >= 0) &&
                  ownership_enabled == (ownership_slot >= 0) &&
                  ownership_enabled == (ownership_quadrature_order > 0),
              "Interface dielectric quadrature ownership requires \"OwnershipDataFile\", "
              "\"OwnershipGroup\", \"OwnershipSlot\", and "
              "\"OwnershipQuadratureOrder\" together!");
  MFEM_VERIFY(!ownership_enabled || ownership_quadrature_order <= 100,
              "Interface dielectric \"OwnershipQuadratureOrder\" must lie in [1, 100]!");
  MFEM_VERIFY(!ownership_enabled || type != InterfaceDielectric::DEFAULT,
              "Interface dielectric quadrature ownership requires an explicit MA, MS, or "
              "SA interface type!");
  MFEM_VERIFY(!automatic_edges || edge_attributes.empty(),
              "Interface dielectric \"AutomaticEdges\" cannot be combined with "
              "\"EdgeAttributes\"!");
  MFEM_VERIFY(edge_distances.empty() == (!automatic_edges && edge_attributes.empty()),
              "Interface dielectric \"EdgeDistances\" requires exactly one of "
              "\"EdgeAttributes\" or \"AutomaticEdges\"!");
  MFEM_VERIFY(!automatic_edges || type != InterfaceDielectric::DEFAULT,
              "Interface dielectric \"AutomaticEdges\" requires \"Type\" to be "
              "\"MA\", \"MS\", or \"SA\"!");
  MFEM_VERIFY(edge_exclude_attributes.empty() || automatic_edges ||
                  !edge_attributes.empty(),
              "\"EdgeExcludeAttributes\" requires \"EdgeDistances\" and exactly one of "
              "\"EdgeAttributes\" or \"AutomaticEdges\" for interface dielectric "
              "postprocessing!");
  MFEM_VERIFY(std::all_of(edge_distances.begin(), edge_distances.end(), [](double distance)
                          { return std::isfinite(distance) && distance > 0.0; }),
              "Interface dielectric \"EdgeDistances\" must be finite and positive!");
  MFEM_VERIFY(
      edge_exclude_segments.empty() ||
          (!edge_distances.empty() && (automatic_edges || !edge_attributes.empty())),
      "\"EdgeExcludeSegments\" requires \"EdgeDistances\" and exactly one of "
      "\"EdgeAttributes\" or \"AutomaticEdges\" for interface dielectric "
      "postprocessing!");
  MFEM_VERIFY(std::all_of(edge_exclude_segments.begin(), edge_exclude_segments.end(),
                          [](const std::array<double, 6> &segment)
                          {
                            return std::all_of(segment.begin(), segment.end(),
                                               [](double v) { return std::isfinite(v); }) &&
                                   (segment[0] != segment[3] || segment[1] != segment[4] ||
                                    segment[2] != segment[5]);
                          }),
              "Interface dielectric \"EdgeExcludeSegments\" must be finite segments of "
              "nonzero length!");
  MFEM_VERIFY(std::isfinite(edge_exclude_segment_tolerance) &&
                  edge_exclude_segment_tolerance >= 0.0,
              "Interface dielectric \"EdgeExcludeSegmentTolerance\" must be finite and "
              "nonnegative!");
  MFEM_VERIFY(edge_exclude_segment_tolerance == 0.0 || !edge_exclude_segments.empty(),
              "\"EdgeExcludeSegmentTolerance\" requires \"EdgeExcludeSegments\"!");
  if (!edge_exclude_segments.empty() && edge_exclude_segment_tolerance == 0.0)
  {
    edge_exclude_segment_tolerance = 1.0e-3 * edge_distances.front();
  }
  MFEM_VERIFY(
      edge_exclude_segment_sagittas.empty() ||
          edge_exclude_segment_sagittas.size() == edge_exclude_segments.size(),
      "Interface dielectric \"EdgeExcludeSegmentSagittas\" must list one sagitta per "
      "\"EdgeExcludeSegments\" entry!");
  MFEM_VERIFY(std::all_of(edge_exclude_segment_sagittas.begin(),
                          edge_exclude_segment_sagittas.end(),
                          [](double s) { return std::isfinite(s) && s >= 0.0; }),
              "Interface dielectric \"EdgeExcludeSegmentSagittas\" must be finite and "
              "nonnegative!");
  MFEM_VERIFY(std::adjacent_find(edge_distances.begin(), edge_distances.end()) ==
                  edge_distances.end(),
              "Interface dielectric \"EdgeDistances\" must be unique!");
  MFEM_VERIFY(std::isfinite(edge_distance_smoothing) && edge_distance_smoothing >= 0.0 &&
                  edge_distance_smoothing < 1.0,
              "Interface dielectric \"EdgeDistanceSmoothing\" must be finite and in "
              "the interval [0, 1)!");
  MFEM_VERIFY(edge_distance_smoothing == 0.0 || !edge_distances.empty(),
              "Interface dielectric \"EdgeDistanceSmoothing\" requires "
              "\"EdgeDistances\"!");
  MFEM_VERIFY(!localize_edge_energy || !edge_distances.empty(),
              "Interface dielectric \"LocalizeEdgeEnergy\" requires "
              "\"EdgeDistances\"!");
  MFEM_VERIFY(!localize_edge_energy || automatic_edges || edge_frame_normal,
              "Interface dielectric \"LocalizeEdgeEnergy\" requires "
              "\"EdgeFrameNormal\" unless \"AutomaticEdges\" is enabled!");
  MFEM_VERIFY(!edge_frame_normal || !edge_distances.empty(),
              "Interface dielectric \"EdgeFrameNormal\" requires "
              "\"EdgeDistances\"!");
  if (edge_frame_normal)
  {
    double norm_squared = 0.0;
    for (double value : *edge_frame_normal)
    {
      MFEM_VERIFY(std::isfinite(value),
                  "Interface dielectric \"EdgeFrameNormal\" entries must be finite!");
      norm_squared += value * value;
    }
    MFEM_VERIFY(norm_squared > 0.0,
                "Interface dielectric \"EdgeFrameNormal\" must be nonzero!");
    const double inverse_norm = 1.0 / std::sqrt(norm_squared);
    for (double &value : *edge_frame_normal)
    {
      value *= inverse_norm;
    }
  }
  MFEM_VERIFY(!edge_refinement || !edge_distances.empty(),
              "Interface dielectric \"EdgeRefinement\" requires \"EdgeDistances\"!");
  MFEM_VERIFY(!edge_refinement ||
                  (std::isfinite(edge_refinement->radius) && edge_refinement->radius > 0.0),
              "Interface dielectric \"EdgeRefinement\" radius must be finite and "
              "positive!");
  MFEM_VERIFY(!edge_refinement ||
                  std::any_of(edge_distances.begin(), edge_distances.end(),
                              [&](double distance)
                              {
                                return std::abs(distance - edge_refinement->radius) <=
                                       1.0e-12 *
                                           std::max(std::abs(distance),
                                                    std::abs(edge_refinement->radius));
                              }),
              "Interface dielectric \"EdgeRefinement\" radius must match one of the "
              "\"EdgeDistances\"!");
  MFEM_VERIFY(!edge_refinement || edge_refinement->elements_per_radius > 0,
              "Interface dielectric \"EdgeRefinement\" elements per radius must be "
              "positive!");
  MFEM_VERIFY(!edge_refinement || (std::isfinite(edge_refinement->outer_radius_factor) &&
                                   edge_refinement->outer_radius_factor >= 1.0),
              "Interface dielectric \"EdgeRefinement\" outer radius factor must be finite "
              "and at least one!");
  MFEM_VERIFY(!edge_refinement || (std::isfinite(edge_refinement->core_indicator_weight) &&
                                   edge_refinement->core_indicator_weight >= 0.0 &&
                                   edge_refinement->core_indicator_weight <= 1.0),
              "Interface dielectric \"EdgeRefinement\" core indicator weight must be "
              "finite and in the interval [0, 1]!");
  MFEM_VERIFY(!flux_recovery || type != InterfaceDielectric::DEFAULT,
              "Interface dielectric \"FluxRecovery\" requires \"Type\" to be "
              "\"MA\", \"MS\", or \"SA\"!");
  t = dielectric.at("Thickness");             // Required
  epsilon_r = dielectric.at("Permittivity");  // Required
  tandelta = dielectric.value("LossTan", tandelta);
}

ModeImpedanceData::ModeImpedanceData(const json &imp)
{
  if (auto it = imp.find("VoltageAttributes"); it != imp.end())
  {
    voltage_attributes = it->get<std::vector<int>>();
    std::ranges::sort(voltage_attributes);
  }
  if (auto it = imp.find("CurrentAttributes"); it != imp.end())
  {
    current_attributes = it->get<std::vector<int>>();
    std::ranges::sort(current_attributes);
  }
  if (auto it = imp.find("VoltagePath"); it != imp.end())
  {
    for (const auto &pt : *it)
    {
      voltage_path.push_back(pt.get<std::vector<double>>());
    }
  }
  if (auto it = imp.find("CurrentPath"); it != imp.end())
  {
    for (const auto &pt : *it)
    {
      current_path.push_back(pt.get<std::vector<double>>());
    }
  }
  MFEM_VERIFY(voltage_attributes.empty() || voltage_path.empty(),
              "Impedance boundary should specify either \"VoltageAttributes\" or "
              "\"VoltagePath\", not both!");
  MFEM_VERIFY(current_attributes.empty() || current_path.empty(),
              "Impedance boundary should specify either \"CurrentAttributes\" or "
              "\"CurrentPath\", not both!");
  MFEM_VERIFY(!voltage_attributes.empty() || voltage_path.size() >= 2,
              "Impedance boundary requires either \"VoltageAttributes\" or "
              "\"VoltagePath\" in the configuration file!");
}

ModeVoltageData::ModeVoltageData(const json &volt)
{
  if (auto it = volt.find("VoltageAttributes"); it != volt.end())
  {
    voltage_attributes = it->get<std::vector<int>>();
    std::ranges::sort(voltage_attributes);
  }
  if (auto it = volt.find("VoltagePath"); it != volt.end())
  {
    for (const auto &pt : *it)
    {
      voltage_path.push_back(pt.get<std::vector<double>>());
    }
  }
  MFEM_VERIFY(voltage_attributes.empty() || voltage_path.empty(),
              "Voltage boundary should specify either \"VoltageAttributes\" or "
              "\"VoltagePath\", not both!");
  MFEM_VERIFY(!voltage_attributes.empty() || voltage_path.size() >= 2,
              "Voltage boundary requires either \"VoltageAttributes\" or "
              "\"VoltagePath\" in the configuration file!");
}

FarFieldPostData::FarFieldPostData(const json &farfield)
{
  attributes = farfield.at("Attributes").get<std::vector<int>>();  // Required
  std::ranges::sort(attributes);

  // Generate NSample points with the following properties:
  // - If NSample >= 2, the generated points are precisely NSample, otherwise NSample = 2.
  // - The poles, the equator, and the XZ plane are always included.
  // - The points are almost uniformly on a sphere, with a small bias due to satisfying the
  //   previous condition.
  // - The points are on rings of constant theta.

  auto nsample_json = farfield.find("NSample");
  int nsample = 0;
  if (nsample_json != farfield.end())
  {
    nsample = nsample_json->get<int>();
    if (nsample > 0)
    {
      // Always include poles.
      thetaphis.emplace_back(0.0, 0.0);               // North pole.
      thetaphis.emplace_back(std::numbers::pi, 0.0);  // South pole.

      if (nsample > 2)
      {
        int remaining = nsample - 2;

        // Distribute all remaining points across rings with number weighted by the
        // local circumference.
        int n_theta = std::max(1, static_cast<int>(std::sqrt(remaining)));
        n_theta = std::min(n_theta, remaining);  // Can't have more rings than points.

        std::vector<int> points_per_level(n_theta);
        std::vector<double> sin_theta_values(n_theta);
        double total_sin_theta = 0.0;

        // Calculate sin(theta) for each ring and total (sin(theta) is proportional to the
        // circumference).
        for (int i = 0; i < n_theta; ++i)
        {
          double theta = std::acos(1.0 - 2.0 * (i + 1) / (n_theta + 1.0));
          sin_theta_values[i] = std::sin(theta);
          total_sin_theta += sin_theta_values[i];
        }

        // Distribute points proportional to sin(theta).
        int assigned_points = 0;
        for (int i = 0; i < n_theta - 1; ++i)
        {
          points_per_level[i] =
              static_cast<int>(remaining * sin_theta_values[i] / total_sin_theta + 0.5);
          assigned_points += points_per_level[i];
        }
        // Assign remaining points to last ring to ensure exact total.
        points_per_level[n_theta - 1] = remaining - assigned_points;

        for (int i = 1; i <= n_theta; ++i)
        {
          // Ensure equator and XZ plane inclusion.
          bool is_equator = (i == (n_theta + 1) / 2);
          double theta = is_equator ? std::numbers::pi / 2
                                    : std::acos(1.0 - 2.0 * i / (n_theta + 1.0));
          int points_in_level = points_per_level[i - 1];

          for (int j = 0; j < points_in_level; ++j)
          {
            double phi = 2.0 * std::numbers::pi * j / points_in_level;

            // Force XZ plane points (phi = 0 or π).
            if (j == 0)
            {
              phi = 0.0;
            }
            else if (j == points_in_level / 2)
            {
              phi = std::numbers::pi;
            }

            thetaphis.emplace_back(theta, phi);
          }
        }
      }

      if (nsample > 2)
        // Cast to avoid compiler warnings about types.
        MFEM_ASSERT(static_cast<int>(thetaphis.size()) == nsample,
                    "Sampled number of points is not NSample!");
    }
  }

  auto thetaphis_json = farfield.find("ThetaPhis");
  if (thetaphis_json != farfield.end())
  {
    // JSON does not support the notion of pair, so we read the theta and phis as vectors
    // of vectors, and then cast them to vectors of pairs.
    //
    // Convert to radians in the process.
    auto vec_of_vec = thetaphis_json->get<std::vector<std::vector<double>>>();
    for (const auto &vec : vec_of_vec)
    {
      thetaphis.emplace_back(vec[0] * std::numbers::pi / 180,
                             vec[1] * std::numbers::pi / 180);
    }
  }

  // Remove duplicate entries with numerical tolerance.
  constexpr double tol = 1e-6;
  std::ranges::sort(thetaphis);
  auto it =
      std::ranges::unique(
          thetaphis,
          [tol](const auto &a, const auto &b)
          {
            // At poles (theta ≈ 0 or π), phi is irrelevant.
            if ((std::abs(a.first) < tol || std::abs(a.first - std::numbers::pi) < tol) &&
                (std::abs(b.first) < tol || std::abs(b.first - std::numbers::pi) < tol))
            {
              return std::abs(a.first - b.first) < tol;
            }

            // Check direct match.
            if (std::abs(a.first - b.first) < tol)
            {
              double phi_diff = std::abs(a.second - b.second);
              return phi_diff < tol || std::abs(phi_diff - 2.0 * std::numbers::pi) < tol;
            }

            // Check theta periodicity: (θ, φ) ≡ (π-θ, φ+π).
            if (std::abs(a.first - (std::numbers::pi - b.first)) < tol)
            {
              double phi_diff = std::abs(a.second - (b.second + std::numbers::pi));
              if (phi_diff > std::numbers::pi)
                phi_diff = 2.0 * std::numbers::pi - phi_diff;
              return phi_diff < tol;
            }

            return false;
          })
          .begin();
  thetaphis.erase(it, thetaphis.end());

  if (thetaphis.empty())
  {
    MFEM_WARNING("No target points specified under farfield \"FarField\"!\n");
  }
}
FluxLoopData::FluxLoopData(const json &fluxloop)
{
  int index = fluxloop.at("Index");  // Required
  MFEM_VERIFY(fluxloop.contains("FilmAttributes"),
              "Missing \"FilmAttributes\" for \"FluxLoop\" boundary!");
  film_attributes = fluxloop.at("FilmAttributes").get<std::vector<int>>();
  std::ranges::sort(film_attributes);

  MFEM_VERIFY(fluxloop.contains("HoleAttributes"),
              "Missing \"HoleAttributes\" for \"FluxLoop\" boundary!");
  hole_attributes = fluxloop.at("HoleAttributes").get<std::vector<int>>();

  MFEM_VERIFY(fluxloop.contains("FluxAmounts"),
              "Missing \"FluxAmounts\" for \"FluxLoop\" boundary!");
  flux_amounts = fluxloop.at("FluxAmounts").get<std::vector<double>>();

  MFEM_VERIFY(hole_attributes.size() == flux_amounts.size(),
              "\"HoleAttributes\" and \"FluxAmounts\" arrays must have the same size!");

  pec_lperp = fluxloop.value("PecPenetrationDepth", pec_lperp);
  MFEM_VERIFY(pec_lperp > 0.0,
              "\"PecPenetrationDepth\" for \"FluxLoop\" boundary must be positive!");

  // Each loop is its own excitation unless told otherwise. The drive is normalized to the
  // loop's fluxoid, so an excited loop with a zero fluxoid would be a zero right-hand side.
  excitation =
      fluxloop.contains("Excitation") ? ParsePortExcitation(fluxloop, index) : index;
  MFEM_VERIFY(excitation == 0 ||
                  std::ranges::any_of(flux_amounts, [](double phi) { return phi != 0.0; }),
              "\"FluxLoop\" boundary " << index
                                       << " is excited but has zero \"FluxAmounts\"!");

  auto direction_it = fluxloop.find("Direction");
  if (direction_it != fluxloop.end())
  {
    if (direction_it->is_array())
    {
      direction = direction_it->get<std::array<double, 3>>();
    }
    else
    {
      auto [dir, coord] = ParseStringAsDirection(direction_it->get<std::string>());
      direction = dir;
    }
  }
}

BoundaryPostData::BoundaryPostData(const json &postpro)
{
  flux =
      ParseOptionalMap<SurfaceFluxData>(postpro, "SurfaceFlux", "\"SurfaceFlux\" boundary");
  dielectric = ParseOptionalMap<InterfaceDielectricData>(postpro, "Dielectric",
                                                         "\"Dielectric\" boundary");
  impedance =
      ParseOptionalMap<ModeImpedanceData>(postpro, "Impedance", "\"Impedance\" boundary");
  voltage = ParseOptionalMap<ModeVoltageData>(postpro, "Voltage", "\"Voltage\" boundary");
  farfield = ParseOptional<FarFieldPostData>(postpro, "FarField");

  // Store all unique postprocessing boundary attributes.
  for (const auto &[idx, data] : flux)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &[idx, data] : dielectric)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
    attributes.insert(attributes.end(), data.edge_attributes.begin(),
                      data.edge_attributes.end());
  }
  for (const auto &[idx, data] : impedance)
  {
    attributes.insert(attributes.end(), data.voltage_attributes.begin(),
                      data.voltage_attributes.end());
    attributes.insert(attributes.end(), data.current_attributes.begin(),
                      data.current_attributes.end());
  }
  for (const auto &[idx, data] : voltage)
  {
    attributes.insert(attributes.end(), data.voltage_attributes.begin(),
                      data.voltage_attributes.end());
  }

  attributes.insert(attributes.end(), farfield.attributes.begin(),
                    farfield.attributes.end());

  std::ranges::sort(attributes);
  attributes.erase(std::ranges::unique(attributes).begin(), attributes.end());
  attributes.shrink_to_fit();
}

BoundaryData::BoundaryData(const json &boundaries,
                           const std::map<int, PlaneWaveData> &plane_wave)
{
  // PEC can be specified as "PEC" or "Ground".
  auto pec_it = boundaries.find("PEC");
  auto ground_it = boundaries.find("Ground");
  if (pec_it != boundaries.end())
  {
    pec = PecBoundaryData(*pec_it);
  }
  else if (ground_it != boundaries.end())
  {
    pec = PecBoundaryData(*ground_it);
  }

  // PMC can be specified as "PMC" or "ZeroCharge".
  auto pmc_it = boundaries.find("PMC");
  auto zeroq_it = boundaries.find("ZeroCharge");
  if (pmc_it != boundaries.end())
  {
    pmc = PmcBoundaryData(*pmc_it);
  }
  else if (zeroq_it != boundaries.end())
  {
    pmc = PmcBoundaryData(*zeroq_it);
  }

  auxpec = ParseOptional<WavePortPecBoundaryData>(boundaries, "WavePortPEC");
  farfield = ParseOptional<FarfieldBoundaryData>(boundaries, "Absorbing");
  conductivity = ParseOptionalVector<ConductivityData>(boundaries, "Conductivity");
  impedance = ParseOptionalVector<ImpedanceData>(boundaries, "Impedance");
  rational_impedance =
      ParseOptionalVector<RationalImpedanceData>(boundaries, "RationalImpedance");
  superconductor = ParseOptionalVector<SuperconductorData>(boundaries, "Superconductor");
  lumpedport = ParseOptionalMap<LumpedPortData>(boundaries, "LumpedPort", "\"LumpedPort\"");
  terminal = ParseOptionalMap<TerminalData>(boundaries, "Terminal", "\"Terminal\"");
  prescribed_potential = ParseOptionalMap<PrescribedPotentialData>(
      boundaries, "PrescribedPotential", "\"PrescribedPotential\"");
  periodic = ParseOptional<PeriodicBoundaryData>(boundaries, "Periodic");
  waveport = ParseOptionalMap<WavePortData>(boundaries, "WavePort", "\"WavePort\"");
  floquetport =
      ParseOptionalMap<FloquetPortData>(boundaries, "FloquetPort", "\"FloquetPort\"");
  current = ParseOptionalMap<SurfaceCurrentData>(boundaries, "SurfaceCurrent",
                                                 "\"SurfaceCurrent\"");
  fluxloop = ParseOptionalMap<FluxLoopData>(boundaries, "FluxLoop", "\"FluxLoop\"");
  postpro = ParseOptional<BoundaryPostData>(boundaries, "Postprocessing");

  // Normalize excitation indices: upgrade excitation=1 to excitation=port_idx when
  // calculating S-parameters (each port has a single excitation, and there are no plane
  // waves) and indices are valid. Flux loops (magnetostatic) form their own excitation
  // space, normalized the same way for the inductance matrix.
  if (auto groups = GroupByExcitation(lumpedport, waveport, floquetport);
      plane_wave.empty() && SingleSourceExcitations(groups) &&
      SingleSourceExcitationsMatchIndices(groups))
  {
    UpgradeUnitExcitation(lumpedport, waveport, floquetport);
  }
  if (auto groups = GroupByExcitation(fluxloop);
      SingleSourceExcitations(groups) && SingleSourceExcitationsMatchIndices(groups))
  {
    UpgradeUnitExcitation(fluxloop);
  }

  // Store all unique boundary attributes.
  attributes.insert(attributes.end(), pec.attributes.begin(), pec.attributes.end());
  attributes.insert(attributes.end(), pmc.attributes.begin(), pmc.attributes.end());
  attributes.insert(attributes.end(), auxpec.attributes.begin(), auxpec.attributes.end());
  attributes.insert(attributes.end(), farfield.attributes.begin(),
                    farfield.attributes.end());
  for (const auto &data : conductivity)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &data : impedance)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &data : rational_impedance)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &[idx, data] : lumpedport)
  {
    for (const auto &elem : data.elements)
    {
      attributes.insert(attributes.end(), elem.attributes.begin(), elem.attributes.end());
    }
  }
  for (const auto &[idx, data] : waveport)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &[idx, data] : prescribed_potential)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
    attributes.insert(attributes.end(), data.terminal_attributes.begin(),
                      data.terminal_attributes.end());
  }
  for (const auto &[idx, data] : floquetport)
  {
    attributes.insert(attributes.end(), data.attributes.begin(), data.attributes.end());
  }
  for (const auto &[idx, data] : current)
  {
    for (const auto &elem : data.elements)
    {
      attributes.insert(attributes.end(), elem.attributes.begin(), elem.attributes.end());
    }
  }
  std::ranges::sort(attributes);
  attributes.erase(std::ranges::unique(attributes).begin(), attributes.end());
  attributes.shrink_to_fit();
}

std::vector<int> BoundaryData::GetPeriodicAttributes() const
{
  std::vector<int> attr_list;
  for (const auto &data : periodic.boundary_pairs)
  {
    attr_list.insert(attr_list.end(), data.donor_attributes.begin(),
                     data.donor_attributes.end());
    attr_list.insert(attr_list.end(), data.receiver_attributes.begin(),
                     data.receiver_attributes.end());
  }
  std::ranges::sort(attr_list);
  attr_list.erase(std::ranges::unique(attr_list).begin(), attr_list.end());
  return attr_list;
}

std::vector<int> BoundaryData::GetMetalSheetAttributes() const
{
  std::vector<int> attr_list;
  auto Append = [&attr_list](const std::vector<int> &attrs)
  { attr_list.insert(attr_list.end(), attrs.begin(), attrs.end()); };
  Append(pec.attributes);
  for (const auto &data : conductivity)
  {
    Append(data.attributes);
  }
  for (const auto &data : impedance)
  {
    Append(data.attributes);
  }
  for (const auto &data : rational_impedance)
  {
    Append(data.attributes);
  }
  for (const auto &data : superconductor)
  {
    Append(data.attributes);
  }
  for (const auto &[idx, data] : terminal)
  {
    Append(data.attributes);
  }
  // A prescribed-potential trace and its terminal attributes are Dirichlet conductor
  // sheets like a terminal: not cracked by default, the fields are discontinuous across
  // them when interior.
  for (const auto &[idx, data] : prescribed_potential)
  {
    Append(data.attributes);
    Append(data.terminal_attributes);
  }
  for (const auto &[idx, data] : fluxloop)
  {
    Append(data.film_attributes);
  }
  std::sort(attr_list.begin(), attr_list.end());
  attr_list.erase(std::unique(attr_list.begin(), attr_list.end()), attr_list.end());
  return attr_list;
}

std::vector<int> BoundaryData::GetSheetAttributes() const
{
  std::vector<int> attr_list = GetMetalSheetAttributes();
  auto Append = [&attr_list](const std::vector<int> &attrs)
  { attr_list.insert(attr_list.end(), attrs.begin(), attrs.end()); };
  for (const auto &[idx, data] : lumpedport)
  {
    for (const auto &elem : data.elements)
    {
      Append(elem.attributes);
    }
  }
  for (const auto &[idx, data] : current)
  {
    for (const auto &elem : data.elements)
    {
      Append(elem.attributes);
    }
  }
  std::sort(attr_list.begin(), attr_list.end());
  attr_list.erase(std::unique(attr_list.begin(), attr_list.end()), attr_list.end());
  return attr_list;
}

std::vector<int> BoundaryData::GetCrossSectionEdgeAttributes() const
{
  std::vector<int> attr_list;
  auto Append = [&attr_list](const std::vector<int> &attrs)
  { attr_list.insert(attr_list.end(), attrs.begin(), attrs.end()); };
  Append(pec.attributes);
  Append(auxpec.attributes);
  for (const auto &data : impedance)
  {
    Append(data.attributes);
  }
  for (const auto &data : conductivity)
  {
    Append(data.attributes);
  }
  for (const auto &data : rational_impedance)
  {
    Append(data.attributes);
  }
  Append(farfield.attributes);
  return attr_list;
}

std::vector<int>
BoundaryData::GetMeshCrackAttributes(std::optional<bool> crack_bdr_elements) const
{
  std::vector<int> attr_list;
  if (crack_bdr_elements.has_value() && !*crack_bdr_elements)
  {
    return attr_list;
  }
  if (crack_bdr_elements.has_value())
  {
    // Legacy behavior: all boundary condition attributes except for lumped ports.
    attr_list = attributes;
    for (const auto &[idx, data] : lumpedport)
    {
      for (const auto &elem : data.elements)
      {
        for (auto attr : elem.attributes)
        {
          attr_list.erase(std::remove(attr_list.begin(), attr_list.end(), attr),
                          attr_list.end());
        }
      }
    }
    return attr_list;
  }

  // Default: boundary conditions which apply to each side of an interior boundary
  // separately, and would otherwise have no effect there (wave and Floquet ports are
  // always exterior boundaries), and sheets with a surface impedance which are modeled as
  // two independent surfaces (a conductor much thicker than the penetration depth).
  auto Append = [&attr_list](const std::vector<int> &attrs)
  { attr_list.insert(attr_list.end(), attrs.begin(), attrs.end()); };
  Append(pmc.attributes);
  Append(farfield.attributes);
  for (const auto &data : conductivity)
  {
    if (data.crack)
    {
      Append(data.attributes);
    }
  }
  for (const auto &data : impedance)
  {
    if (data.crack)
    {
      Append(data.attributes);
    }
  }
  for (const auto &data : rational_impedance)
  {
    if (data.crack)
    {
      Append(data.attributes);
    }
  }
  std::sort(attr_list.begin(), attr_list.end());
  attr_list.erase(std::unique(attr_list.begin(), attr_list.end()), attr_list.end());
  return attr_list;
}

std::vector<double> ConstructLinearRange(double start, double end, double delta)
{
  auto n_step = GetNumSteps(start, end, delta);
  std::vector<double> f(n_step);
  std::iota(f.begin(), f.end(), 0);
  std::ranges::for_each(f, [=](double &x) { x = start + x * delta; });
  return f;
}
std::vector<double> ConstructLinearRange(double start, double end, int n_sample)
{
  // A single sample is the interval start (as in numpy.linspace).
  std::vector<double> f(n_sample);
  for (int i = 0; i < n_sample; i++)
  {
    f[i] = start + (n_sample > 1 ? double(i) / (n_sample - 1) : 0.0) * (end - start);
  }
  return f;
}
std::vector<double> ConstructLogRange(double start, double end, int n_sample)
{
  MFEM_VERIFY(n_sample > 0, "Invalid number of samples for log frequency range!");
  if (n_sample == 1)
  {
    return {start};
  }
  std::vector<double> f(n_sample);
  double log_start = std::log10(start);
  double log_end = std::log10(end);
  for (int i = 0; i < n_sample; i++)
  {
    double log_val = log_start + (double(i) / (n_sample - 1)) * (log_end - log_start);
    f[i] = std::pow(10.0, log_val);
  }
  return f;
}

// Helper to find entry closest to x in vec, up to tol. If no match, returns end.
auto FindNearestValue(const std::vector<double> &vec, double x, double tol)
{
  // Find the first element not less than x.
  auto it = std::ranges::lower_bound(vec, x);
  // Check if we found an exact match or a close enough value.
  if (it != vec.end() && std::abs(*it - x) <= tol)
  {
    return it;
  }
  // If we're not at the beginning, check the previous element too.
  if (it != vec.begin())
  {
    auto prev = std::prev(it);
    if (std::abs(*prev - x) <= tol)
    {
      return prev;
    }
  }
  // No value within tol found
  return vec.end();
}

DrivenSolverData::DrivenSolverData(const json &driven)
{
  restart = driven.value("Restart", restart);
  adaptive_tol = driven.value("AdaptiveTol", adaptive_tol);
  adaptive_max_size = driven.value("AdaptiveMaxSamples", adaptive_max_size);
  adaptive_memory = driven.value("AdaptiveConvergenceMemory", adaptive_memory);
  adaptive_solver_gs_orthog_type =
      driven.value("AdaptiveGSOrthogonalization", adaptive_solver_gs_orthog_type);
  adaptive_circuit_synthesis =
      driven.value("AdaptiveCircuitSynthesis", adaptive_circuit_synthesis);
  adaptive_circuit_synthesis_domain_orthog =
      driven.value("AdaptiveCircuitSynthesisDomainOrthogonalization",
                   adaptive_circuit_synthesis_domain_orthog);
  adaptive_save_basis = driven.value("AdaptiveSaveBasis", adaptive_save_basis);
  if (auto it = driven.find("AdaptiveCircuitSynthesisAnchorFreq"); it != driven.end())
  {
    // A single screening frequency or a list of them.
    adaptive_circuit_synthesis_anchor_freq = it->is_array()
                                                 ? it->get<std::vector<double>>()
                                                 : std::vector<double>{it->get<double>()};
    if (!adaptive_circuit_synthesis)
    {
      Mpi::Warning("\"AdaptiveCircuitSynthesisAnchorFreq\" has no effect without "
                   "\"AdaptiveCircuitSynthesis\"!\n");
    }
  }
  {
    auto &anchor_freq = adaptive_circuit_synthesis_anchor_freq;
    MFEM_VERIFY(!anchor_freq.empty(),
                "\"AdaptiveCircuitSynthesisAnchorFreq\" must not be an empty list!");
    MFEM_VERIFY(std::ranges::all_of(anchor_freq, [](double f) { return f >= 0.0; }),
                "\"AdaptiveCircuitSynthesisAnchorFreq\" must be non-negative!");
    std::ranges::sort(anchor_freq);
    MFEM_VERIFY(std::ranges::adjacent_find(anchor_freq) == anchor_freq.end(),
                "\"AdaptiveCircuitSynthesisAnchorFreq\" must not list a frequency twice!");
  }

  MFEM_VERIFY(!(restart != 1 && adaptive_tol > 0.0),
              "\"Restart\" is incompatible with adaptive frequency sweep!");
  MFEM_VERIFY(!adaptive_save_basis || adaptive_tol > 0.0,
              "\"AdaptiveSaveBasis\" requires an adaptive frequency sweep "
              "(\"AdaptiveTol\" > 0)!");

  std::vector<double> save_f, prom_f;  // samples to be saved to paraview and added to prom
  // Backwards compatible top level interface.
  if (driven.contains("MinFreq") && driven.contains("MaxFreq") &&
      driven.contains("FreqStep"))
  {
    double min_f = driven.at("MinFreq");     // Required
    double max_f = driven.at("MaxFreq");     // Required
    double delta_f = driven.at("FreqStep");  // Required
    sample_f = ConstructLinearRange(min_f, max_f, delta_f);
    if (int save_step = driven.value("SaveStep", 0); save_step > 0)
    {
      for (std::size_t n = 0; n < sample_f.size(); n += save_step)
      {
        save_f.emplace_back(sample_f[n]);
      }
    }
  }
  if (auto freq_samples = driven.find("Samples"); freq_samples != driven.end())
  {
    for (auto &r : *freq_samples)
    {
      auto type = r.value("Type", r.contains("Freq") ? FrequencySampling::POINT
                                                     : FrequencySampling::DEFAULT);
      auto f = [&]()
      {
        switch (type)
        {
          case FrequencySampling::LINEAR:
            {
              auto min_f = r.at("MinFreq");
              auto max_f = r.at("MaxFreq");
              auto delta_f = r.value("FreqStep", 0.0);
              auto n_sample = r.value("NSample", 0);
              MFEM_VERIFY((delta_f > 0) ^ (n_sample > 0),
                          "Only one of \"FreqStep\" or \"NSample\" can be specified for "
                          "\"Type\": \"Linear\"!");
              if (delta_f > 0)
              {
                return ConstructLinearRange(min_f, max_f, delta_f);
              }
              if (n_sample > 0)
              {
                return ConstructLinearRange(min_f, max_f, n_sample);
              }
            }
          case FrequencySampling::LOG:
            {
              auto min_f = r.at("MinFreq");
              auto max_f = r.at("MaxFreq");
              auto n_sample = r.at("NSample");
              return ConstructLogRange(min_f, max_f, n_sample);
            }
          case FrequencySampling::POINT:
            return r.at("Freq").get<std::vector<double>>();
        }
        return std::vector<double>{};
      }();
      sample_f.insert(sample_f.end(), f.begin(), f.end());

      if (auto save_step = r.value("SaveStep", 0); save_step > 0)
      {
        for (std::size_t n = 0; n < f.size(); n += save_step)
        {
          save_f.emplace_back(f[n]);
        }
      }
      if (auto prom_sample = r.value("AddToPROM", false); prom_sample)
      {
        if (adaptive_tol == 0)
        {
          MFEM_WARNING("Ignoring \"AddToPROM\" for non-adaptive simulation!");
        }
        prom_f.insert(prom_f.end(), f.begin(), f.end());
      }
    }
  }

  // Deduplicate all samples, and find indices of save and prom samples.
  constexpr double delta_eps = 1.0e-9;  // Precision in frequency comparisons (Hz)
  auto equal_f = [=](auto x, auto y) { return std::abs(x - y) < delta_eps; };
  auto deduplicate = [&equal_f](auto &f)
  {
    std::ranges::sort(f);
    f.erase(std::ranges::unique(f, equal_f).begin(), f.end());
  };

  // Enforce explicit saves exactly match the sample frequencies.
  deduplicate(sample_f);
  auto explicit_save_f = driven.value("Save", std::vector<double>());
  for (auto &f : explicit_save_f)
  {
    auto it = FindNearestValue(sample_f, f, delta_eps);
    MFEM_VERIFY(it != sample_f.end(),
                "Entry " << f << " in \"Save\" must be an explicitly sampled frequency!");
    f = *it;
  }
  save_f.insert(save_f.end(), explicit_save_f.begin(), explicit_save_f.end());

  // Snap save and PROM frequencies to the sample frequencies, which they can differ from by
  // rounding: the index scans below compare exactly.
  auto match_samples = [&](std::vector<double> &f)
  {
    for (auto &x : f)
    {
      auto it = FindNearestValue(sample_f, x, delta_eps);
      MFEM_VERIFY(it != sample_f.end(), "Frequency " << x << " is not a sample frequency!");
      x = *it;
    }
  };
  match_samples(save_f);
  match_samples(prom_f);
  deduplicate(save_f);
  deduplicate(prom_f);

  // Given the matched ordering, and values are assigned by copying, can do a
  // paired-iterator scan.
  for (auto it_sample = sample_f.begin(), it_save = save_f.begin(); it_save != save_f.end();
       ++it_save)
  {
    while (*it_sample != *it_save)  // safe because save samples is a subset of samples
    {
      ++it_sample;
      MFEM_VERIFY(it_sample != sample_f.end(),
                  "Save frequency " << *it_save << " not found in sample frequencies!");
    }
    save_indices.emplace_back(std::distance(sample_f.begin(), it_sample));
  }
  // PROM sampling always begins with the minimum and maximum frequencies. Exclude them from
  // extra samples. Can use equality comparison given no floating point operations have been
  // done.
  prom_indices = {0, sample_f.size() - 1};
  if (!prom_f.empty() && prom_f.back() == sample_f.back())
  {
    prom_f.pop_back();
  }
  if (!prom_f.empty() && prom_f.front() == sample_f.front())
  {
    prom_f.erase(prom_f.begin(), std::next(prom_f.begin()));
  }
  for (auto it_sample = sample_f.begin(), it_prom = prom_f.begin(); it_prom != prom_f.end();
       ++it_prom)
  {
    while (*it_sample != *it_prom)  // safe because prom samples is a subset of samples
    {
      ++it_sample;
      MFEM_VERIFY(it_sample != sample_f.end(), "PROM sample frequency "
                                                   << *it_prom
                                                   << " not found in sample frequencies!");
    }
    prom_indices.emplace_back(std::distance(sample_f.begin(), it_sample));
  }

  MFEM_VERIFY(!sample_f.empty(), "No sample frequency samples specified in \"Driven\"!");

  // The default screening frequency of the anchor solves, 0, is one tenth of the lowest
  // sweep frequency, which may repeat a listed one.
  for (auto &f : adaptive_circuit_synthesis_anchor_freq)
  {
    f = (f == 0.0) ? sample_f.front() / 10.0 : f;
  }
  deduplicate(adaptive_circuit_synthesis_anchor_freq);

  // Far below the sweep band, the screened system of the anchor solves is nearly singular
  // (on the gradients, which the stiffness does not see), while the static error of the
  // anchors, O(ν⁴), is already negligible.
  MFEM_VERIFY(!adaptive_circuit_synthesis ||
                  adaptive_circuit_synthesis_anchor_freq.front() >=
                      1.0e-3 * sample_f.front(),
              "The lowest \"AdaptiveCircuitSynthesisAnchorFreq\" must be at least a "
              "thousandth of the lowest sweep frequency!");
}

EigenSolverData::EigenSolverData(const json &eigenmode)
{
  target = eigenmode.value("Target", target);
  tol = eigenmode.value("Tol", tol);
  max_it = eigenmode.value("MaxIts", max_it);
  max_size = eigenmode.value("MaxSize", max_size);
  n = eigenmode.value("N", n);
  n_post = eigenmode.value("Save", n_post);
  type = eigenmode.value("Type", type);
  pep_linear = eigenmode.value("PEPLinear", pep_linear);
  scale = eigenmode.value("Scaling", scale);
  init_v0 = eigenmode.value("StartVector", init_v0);
  init_v0_const = eigenmode.value("StartVectorConstant", init_v0_const);
  min_q = eigenmode.value("MinQ", min_q);
  mass_orthog = eigenmode.value("MassOrthogonal", mass_orthog);
  nonlinear_type = eigenmode.value("NonlinearType", nonlinear_type);
  refine_nonlinear = eigenmode.value("RefineNonlinear", refine_nonlinear);
  linear_tol = eigenmode.value("LinearTol", linear_tol);
  target_upper = eigenmode.value("TargetUpper", target_upper);
  preconditioner_lag = eigenmode.value("PreconditionerLag", preconditioner_lag);
  preconditioner_lag_tol = eigenmode.value("PreconditionerLagTol", preconditioner_lag_tol);
  max_restart = eigenmode.value("MaxRestart", max_restart);
  nonlinear_max_it = eigenmode.value("NonlinearMaxIts", nonlinear_max_it);

  // Resolve iteration / subspace sentinels to concrete values at parse time so nothing
  // downstream sees -1. max_it is a single large cap because it only bounds iteration
  // count, with no buffers scaling with it. It does not apply to the quasi-Newton
  // iterations (nonlinear_max_it), for which it would let a stagnating Newton iteration
  // run indefinitely.
  if (max_it <= 0)
  {
    max_it = 1'000'000;
  }
  if (max_size <= 0)
  {
    max_size = DefaultEigenSubspaceSize(n);
  }
  n_post = std::clamp(n_post, 0, n);

  target_upper = (target_upper < 0) ? 3 * target : target_upper;  // default = 3 * target
  MFEM_VERIFY(target_upper > target, "config[\"Eigenmode\"][\"TargetUpper\"] must be "
                                     "greater than config[\"Eigenmode\"][\"Target\"]!");
}

void VerifyImpedanceMetalRuleCoveragePolicy(
    const ElectrostaticSolverData::ResponseCorrectionData &data)
{
  using ResponseCorrectionData = ElectrostaticSolverData::ResponseCorrectionData;
  MFEM_VERIFY(
      data.impedance_metal_rule != ResponseCorrectionData::ImpedanceMetalRule::RECORD ||
          data.coverage.policy !=
              ResponseCorrectionData::CoverageData::Policy::MARK_NOT_APPLIED,
      "Response-correction \"ImpedanceMetalRule\": \"Record\" runs only with "
      "\"Coverage\": {\"Policy\": \"Warn\"}: the measuring mode prints candidate "
      "values beside the values of record, and the coverage policy in force "
      "(\"MarkNotApplied\", set by the key or by default) withholds corrected values "
      "of poorly covered cells; set \"Coverage\": {\"Policy\": \"Warn\"} in "
      "Solver.SurfaceResponseCorrection, or remove \"ImpedanceMetalRule\"!");
}

void RequireDeveloperOption(ElectrostaticSolverData::ResponseCorrectionData &data,
                            const std::string &option)
{
  MFEM_VERIFY(
      data.developer,
      "Response-correction "
          << option
          << " is a parked developer option (the correction is post-processing "
             "only by default, with the fabrication-process library); set "
             "\"Developer\": true in the same response-correction block to use it!");
  data.developer_options.push_back(option);
}

ElectrostaticSolverData::ElectrostaticSolverData(const json &electrostatic,
                                                 ResponseCorrectionBlock block)
{
  n_post = electrostatic.value("Save", n_post);
  response_matrix = electrostatic.value("ResponseMatrix", response_matrix);
  aggregate_response_matrix =
      electrostatic.value("AggregateResponseMatrix", aggregate_response_matrix);
  block_solve_size = electrostatic.value("BlockSolveSize", block_solve_size);
  MFEM_VERIFY(block_solve_size >= 0,
              "Electrostatic \"BlockSolveSize\" must be non-negative!");
  if (auto it = electrostatic.find("CellMatrix"); it != electrostatic.end())
  {
    MFEM_VERIFY(it->is_object(), "Electrostatic \"CellMatrix\" must be an object!");
    CellMatrixData data;
    data.ownership_data_file = it->value("OwnershipDataFile", data.ownership_data_file);
    data.ownership_group = it->value("OwnershipGroup", data.ownership_group);
    data.radius = it->value("Radius", data.radius);
    for (const auto &site : it->value("Sites", json::array()))
    {
      MFEM_VERIFY(site.is_array() && site.size() == 3 && site[2].is_number_integer(),
                  "Electrostatic \"CellMatrix\" sites must be [x, y, slot]!");
      data.sites.push_back(
          {site[0].get<double>(), site[1].get<double>(), site[2].get<int>()});
    }
    data.owned_slots = it->value("OwnedSlots", data.owned_slots);
    MFEM_VERIFY(!data.owned_slots.empty() &&
                    data.ownership_data_file.empty() != data.sites.empty(),
                "Electrostatic \"CellMatrix\" needs \"OwnedSlots\" and either an "
                "\"OwnershipDataFile\" (3D) or \"Sites\" (2D)!");
    cell_matrix = std::move(data);
  }
  if (auto it = electrostatic.find("ResponseArchive"); it != electrostatic.end())
  {
    const auto &archive = *it;
    MFEM_VERIFY(archive.is_object(),
                "Electrostatic \"ResponseArchive\" must be an object!");
    ResponseArchiveData data;
    if (auto mode = archive.find("Mode"); mode != archive.end())
    {
      const auto name = mode->get<std::string>();
      if (name == "None")
      {
        data.mode = ResponseArchiveData::Mode::NONE;
      }
      else if (name == "Archive")
      {
        data.mode = ResponseArchiveData::Mode::ARCHIVE;
      }
      else if (name == "Reduce")
      {
        data.mode = ResponseArchiveData::Mode::REDUCE;
      }
      else if (name == "Estimate")
      {
        data.mode = ResponseArchiveData::Mode::ESTIMATE;
      }
      else
      {
        MFEM_ABORT("Electrostatic response-archive \"Mode\" must be \"None\", "
                   "\"Archive\", \"Reduce\", or \"Estimate\"!");
      }
    }
    if (auto directory = archive.find("Directory"); directory != archive.end())
    {
      data.directory = directory->get<std::string>();
      MFEM_VERIFY(!data.directory->empty(),
                  "Electrostatic response-archive \"Directory\" must not be empty!");
    }
    if (auto block_size = archive.find("BlockSize"); block_size != archive.end())
    {
      data.block_size = block_size->get<int>();
      MFEM_VERIFY(*data.block_size > 0,
                  "Electrostatic response-archive \"BlockSize\" must be positive!");
    }
    if (auto timing = archive.find("SourceTiming"); timing != archive.end())
    {
      data.source_timing = timing->get<bool>();
    }
    if (auto recycle = archive.find("RecycleInitialGuess"); recycle != archive.end())
    {
      data.recycle_initial_guess = recycle->get<bool>();
    }
    if (auto request = archive.find("EstimateRequest"); request != archive.end())
    {
      data.estimate_request = request->get<std::string>();
      MFEM_VERIFY(!data.estimate_request->empty(),
                  "Electrostatic response-archive \"EstimateRequest\" must not be empty!");
    }
    response_archive = std::move(data);
  }
  if (auto it = electrostatic.find("ResponseCorrection"); it != electrostatic.end())
  {
    const auto &correction = *it;
    ResponseCorrectionData data;
    // The developer switch first: every parked option below is checked against it.
    if (auto developer = correction.find("Developer"); developer != correction.end())
    {
      MFEM_VERIFY(developer->is_boolean(),
                  "Response-correction \"Developer\" must be a boolean!");
      data.developer = developer->get<bool>();
    }
    // Identification v2's one developer switch (decisions 2435, 2440): refused by name
    // without "Developer": true, and not recorded among the parked options. With it on,
    // version 2's lines, its dump and its named stops (which end the run) are its only
    // effects; the identification of record runs unchanged (package P1).
    if (auto v2 = correction.find("IdentificationV2"); v2 != correction.end())
    {
      MFEM_VERIFY(v2->is_boolean(),
                  "Response-correction \"IdentificationV2\" must be a boolean!");
      data.identification_v2 = v2->get<bool>();
      MFEM_VERIFY(
          !data.identification_v2 || data.developer,
          "Response-correction \"IdentificationV2\": true is the developer switch of "
          "identification v2, a development path; set \"Developer\": true in the same "
          "response-correction block to use it!");
    }
    // Where identification v2 places its stored 3D models (read on its route alone).
    if (auto placing = correction.find("StoredModelPlacing"); placing != correction.end())
    {
      MFEM_VERIFY(placing->is_string() && (*placing == "ByEnergy" || *placing == "All"),
                  "Response-correction \"StoredModelPlacing\" must be \"ByEnergy\" or "
                  "\"All\"!");
      data.stored_model_placing =
          (*placing == "All") ? ResponseCorrectionData::StoredModelPlacing::ALL
                              : ResponseCorrectionData::StoredModelPlacing::BY_ENERGY;
    }
    // The driven sweep's corrected points (identification v2's route; a driven run only:
    // IoData refuses the other problem types; a run without the route is refused at load,
    // identv2::MaxwellRouteRefusalAtLoad): matched to the samples by SolverData.
    if (auto freqs = correction.find("CorrectedFrequencies"); freqs != correction.end())
    {
      MFEM_VERIFY(block == ResponseCorrectionBlock::MAXWELL,
                  "Response-correction \"CorrectedFrequencies\" names a driven sweep's "
                  "frequencies: it is refused in the electrostatic block!");
      MFEM_VERIFY(freqs->is_array() && !freqs->empty(),
                  "Response-correction \"CorrectedFrequencies\" must be a non-empty list "
                  "of sample frequencies (GHz)!");
      data.corrected_frequencies = freqs->get<std::vector<double>>();
    }
    // The old route's keys given (presence, not value): refused by name at load where an
    // eigenmode or driven run holds identification v2's route (ruling WM-R58 m6).
    for (const char *key : {"Magnetic", "ConductorConsistency", "TraceCoupling",
                            "MortarOversampling", "SolveTol", "AllowElectricOnlyFallback"})
    {
      if (correction.contains(key))
      {
        data.old_route_keys.emplace_back(key);
      }
    }
    const std::string correction_mode =
        correction.value("CorrectionMode", "PostprocessOnly");
    if (correction_mode == "PostprocessOnly")
    {
      data.correction_mode = ResponseCorrectionData::CorrectionMode::POSTPROCESS_ONLY;
    }
    else if (correction_mode == "SelfConsistent")
    {
      RequireDeveloperOption(data, "\"CorrectionMode\": \"SelfConsistent\"");
      data.correction_mode = ResponseCorrectionData::CorrectionMode::SELF_CONSISTENT;
    }
    else if (correction_mode == "Both")
    {
      RequireDeveloperOption(data, "\"CorrectionMode\": \"Both\"");
      data.correction_mode = ResponseCorrectionData::CorrectionMode::BOTH;
    }
    else
    {
      MFEM_ABORT("Electrostatic response-correction \"CorrectionMode\" must be "
                 "\"PostprocessOnly\", \"SelfConsistent\", or \"Both\"!");
    }
    // The two keys of the self-consistent solve alone (its tolerance; its domain coupling)
    // follow the parked option they belong to: read with it, ignored (IoData warns once)
    // without it, so that un-parking the solve un-parks them.
    if (data.correction_mode == ResponseCorrectionData::CorrectionMode::POSTPROCESS_ONLY)
    {
      for (const char *key : {"SolveTol", "TranslationalDomainCorrection"})
      {
        if (correction.contains(key))
        {
          data.ignored_keys.push_back(
              fmt::format("\"{}\" (no self-consistent solve)", key));
        }
      }
    }
    else
    {
      data.solve_tol = correction.value("SolveTol", data.solve_tol);
      MFEM_VERIFY(std::isfinite(data.solve_tol) && data.solve_tol > 0.0,
                  "Electrostatic response-correction \"SolveTol\" must be positive!");
      const std::string translational_domain_correction =
          correction.value("TranslationalDomainCorrection", "FixedTrace");
      if (translational_domain_correction == "Disabled")
      {
        data.translational_domain_correction =
            ResponseCorrectionData::TranslationalDomainCorrection::DISABLED;
      }
      else if (translational_domain_correction == "FixedTrace")
      {
        data.translational_domain_correction =
            ResponseCorrectionData::TranslationalDomainCorrection::FIXED_TRACE;
      }
      else if (translational_domain_correction == "FixedFlux")
      {
        data.translational_domain_correction =
            ResponseCorrectionData::TranslationalDomainCorrection::FIXED_FLUX;
      }
      else
      {
        MFEM_ABORT("Electrostatic response-correction \"TranslationalDomainCorrection\" "
                   "must be \"Disabled\", \"FixedTrace\", or \"FixedFlux\"!");
      }
    }
    const std::string trace_coupling = correction.value("TraceCoupling", "Collocated");
    if (trace_coupling == "Collocated")
    {
      data.trace_coupling = ResponseCorrectionData::TraceCoupling::COLLOCATED;
    }
    else if (trace_coupling == "SurfaceMortar")
    {
      // The mortar trace coupling: a parked alternative (CUT-PLAN step 5b); its quadrature
      // key MortarOversampling follows it.
      RequireDeveloperOption(data, "\"TraceCoupling\": \"SurfaceMortar\"");
      data.trace_coupling = ResponseCorrectionData::TraceCoupling::SURFACE_MORTAR;
    }
    else
    {
      MFEM_ABORT("Response-correction \"TraceCoupling\" must be \"Collocated\" or "
                 "\"SurfaceMortar\"!");
    }
    // The quadrature of the mortar coupling alone: read with it; without it not read
    // (IoData names the key in one warning).
    if (data.trace_coupling == ResponseCorrectionData::TraceCoupling::SURFACE_MORTAR)
    {
      data.mortar_oversampling =
          correction.value("MortarOversampling", data.mortar_oversampling);
      MFEM_VERIFY(data.mortar_oversampling > 0 && data.mortar_oversampling <= 8,
                  "Response-correction \"MortarOversampling\" must be between 1 and 8!");
    }
    else if (correction.contains("MortarOversampling"))
    {
      data.ignored_keys.push_back("\"MortarOversampling\" (no surface-mortar coupling)");
    }
    data.patch_energy = correction.value("PatchEnergy", data.patch_energy);
    // The magnetic (kinetic) leaves of the library are a parked candidate (CUT-PLAN step
    // 5c): read only with the developer switch (by default with it, as before), never
    // without it (the run of a library without leaves, byte for byte).
    data.allow_electric_only_fallback =
        correction.value("AllowElectricOnlyFallback", data.allow_electric_only_fallback);
    if (data.allow_electric_only_fallback)
    {
      RequireDeveloperOption(data, "\"AllowElectricOnlyFallback\": true");
    }
    data.magnetic_leaves = correction.value("Magnetic", data.developer);
    if (correction.contains("Magnetic") && data.magnetic_leaves)
    {
      RequireDeveloperOption(data, "\"Magnetic\": true");
    }
    if (auto gate = correction.find("ConductorConsistency"); gate != correction.end())
    {
      MFEM_VERIFY(gate->is_object(),
                  "Response-correction \"ConductorConsistency\" must be an object!");
      data.conductor_consistency_record_only =
          gate->value("RecordOnly", data.conductor_consistency_record_only);
      if (auto exclusion = gate->find("Exclusion"); exclusion != gate->end())
      {
        MFEM_VERIFY(exclusion->is_string() &&
                        (*exclusion == "PerExcitation" || *exclusion == "Sticky"),
                    "Response-correction \"ConductorConsistency.Exclusion\" must be "
                    "\"PerExcitation\" or \"Sticky\"!");
        if (*exclusion == "Sticky")
        {
          // The former sticky exclusion rule: a parked legacy option.
          RequireDeveloperOption(data,
                                 "\"ConductorConsistency\": {\"Exclusion\": \"Sticky\"}");
        }
        data.conductor_consistency_exclusion =
            *exclusion == "Sticky"
                ? ResponseCorrectionData::ConductorConsistencyExclusion::STICKY
                : ResponseCorrectionData::ConductorConsistencyExclusion::PER_EXCITATION;
      }
      if (auto flips = gate->find("ControlFlipProbePiece"); flips != gate->end())
      {
        // A falsification control of the gate: parked (CUT-PLAN step 5d).
        RequireDeveloperOption(data,
                               "\"ConductorConsistency\": {\"ControlFlipProbePiece\"}");
        // Decision 1292 (B): a diagnostic CONTROL admitted only with RecordOnly true.
        MFEM_VERIFY(
            flips->is_array() && !flips->empty(),
            "Response-correction \"ConductorConsistency.ControlFlipProbePiece\" must "
            "be a non-empty array of {Model, Edge, Piece} objects!");
        MFEM_VERIFY(
            data.conductor_consistency_record_only,
            "Response-correction \"ConductorConsistency.ControlFlipProbePiece\" is a "
            "diagnostic CONTROL admitted only with \"RecordOnly\": true!");
        for (const auto &flip : *flips)
        {
          MFEM_VERIFY(flip.is_object() && flip.contains("Model") && flip.contains("Edge") &&
                          flip.contains("Piece") && flip.at("Model").is_string() &&
                          flip.at("Edge").is_number_integer() &&
                          flip.at("Piece").is_number_integer(),
                      "Every \"ControlFlipProbePiece\" entry must carry a string \"Model\" "
                      "and integer \"Edge\" / \"Piece\"!");
          for (const auto &[key, value] : flip.items())
          {
            (void)value;
            MFEM_VERIFY(key == "Model" || key == "Edge" || key == "Piece",
                        "\"ControlFlipProbePiece\" entry has an unknown key \"" << key
                                                                                << "\"!");
          }
          ResponseCorrectionData::ControlFlipProbePieceData entry;
          entry.model = flip.at("Model").get<std::string>();
          entry.edge = flip.at("Edge").get<int>();
          entry.piece = flip.at("Piece").get<int>();
          MFEM_VERIFY(!entry.model.empty() && entry.edge >= 0 && entry.piece >= 1,
                      "\"ControlFlipProbePiece\" requires a model name, Edge >= 0 and "
                      "Piece >= 1!");
          data.control_flip_probe_pieces.push_back(std::move(entry));
        }
      }
      if (gate->contains("ControlStateAnchorSetbackOverR"))
      {
        // A control of the magnetic chain trace alone: parked with the leaves.
        RequireDeveloperOption(
            data, "\"ConductorConsistency\": {\"ControlStateAnchorSetbackOverR\"}");
        // Decision 1302: a diagnostic CONTROL admitted only with RecordOnly true on a
        // PostprocessOnly run.
        data.control_state_anchor_setback_over_r =
            gate->at("ControlStateAnchorSetbackOverR").get<double>();
        MFEM_VERIFY(
            data.control_state_anchor_setback_over_r > 0.0 &&
                data.control_state_anchor_setback_over_r <= 1.0,
            "Response-correction \"ConductorConsistency.ControlStateAnchorSetbackOverR\" "
            "must be in (0, 1]!");
        MFEM_VERIFY(
            data.conductor_consistency_record_only,
            "Response-correction \"ConductorConsistency.ControlStateAnchorSetbackOverR\" "
            "is a diagnostic CONTROL admitted only with \"RecordOnly\": true!");
        MFEM_VERIFY(
            data.correction_mode ==
                ResponseCorrectionData::CorrectionMode::POSTPROCESS_ONLY,
            "Response-correction \"ConductorConsistency.ControlStateAnchorSetbackOverR\" "
            "is admitted only with \"CorrectionMode\": \"PostprocessOnly\" (the term "
            "is not of record under the control)!");
      }
      for (const auto &[key, value] : gate->items())
      {
        (void)value;
        MFEM_VERIFY(key == "RecordOnly" || key == "Exclusion" ||
                        key == "ControlFlipProbePiece" ||
                        key == "ControlStateAnchorSetbackOverR",
                    "Response-correction \"ConductorConsistency\" has an unknown key \""
                        << key
                        << "\" (RecordOnly, Exclusion, ControlFlipProbePiece and "
                           "ControlStateAnchorSetbackOverR are the only keys)!");
      }
    }
    if (auto diagnostics = correction.find("Diagnostics"); diagnostics != correction.end())
    {
      MFEM_VERIFY(diagnostics->is_object(),
                  "Response-correction \"Diagnostics\" must be an object!");
      data.exclusion_energy = diagnostics->value("ExclusionEnergy", data.exclusion_energy);
      data.within_r_volume_energy =
          diagnostics->value("WithinRVolumeEnergy", data.within_r_volume_energy);
      MFEM_VERIFY(
          !data.within_r_volume_energy || data.patch_energy,
          "Response-correction \"Diagnostics.WithinRVolumeEnergy\" writes per-patch "
          "columns of surface-response-patch-energy.csv and requires "
          "\"PatchEnergy\": true!");
      data.uncovered_feature_energy =
          diagnostics->value("UncoveredFeatureEnergy", data.uncovered_feature_energy);
      if (auto directory = diagnostics->find("Directory"); directory != diagnostics->end())
      {
        // Decision 1685: one directory name inside Problem.Output. A name starting with
        // "iteration" is refused: SaveIteration leaves such entries in place.
        MFEM_VERIFY(directory->is_string(),
                    "Response-correction \"Diagnostics.Directory\" must be a string!");
        const std::string name = directory->get<std::string>();
        const bool valid_characters =
            !name.empty() &&
            std::all_of(name.begin(), name.end(),
                        [](char c)
                        {
                          return std::isalnum(static_cast<unsigned char>(c)) || c == '_' ||
                                 c == '-' || c == '.';
                        });
        MFEM_VERIFY(valid_characters && name.front() != '.' && name.front() != '-' &&
                        name.rfind("iteration", 0) != 0,
                    "Response-correction \"Diagnostics.Directory\" must be one directory "
                    "name of letters, digits, '_', '-' and '.' that does not start with "
                    "'.', '-' or \"iteration\" (got \""
                        << name << "\")!");
        data.diagnostics_directory = name;
      }
      if (auto records = diagnostics->find("ConductorConsistencyRecords");
          records != diagnostics->end())
      {
        MFEM_VERIFY(
            records->is_string() && (*records == "Metadata" || *records == "Directory"),
            "Response-correction \"Diagnostics.ConductorConsistencyRecords\" must be "
            "\"Metadata\" or \"Directory\"!");
        // "Directory" without Diagnostics.Directory: the default directory
        // conductor-consistency/ of the output (CUT-PLAN step 6).
        data.conductor_consistency_records =
            *records == "Directory"
                ? ResponseCorrectionData::ConductorConsistencyRecordsOutput::DIRECTORY
                : ResponseCorrectionData::ConductorConsistencyRecordsOutput::METADATA;
      }
      for (const auto &[key, value] : diagnostics->items())
      {
        (void)value;
        MFEM_VERIFY(key == "ExclusionEnergy" || key == "WithinRVolumeEnergy" ||
                        key == "UncoveredFeatureEnergy" || key == "Directory" ||
                        key == "ConductorConsistencyRecords",
                    "Response-correction \"Diagnostics\" has an unknown key \""
                        << key
                        << "\" (ExclusionEnergy, WithinRVolumeEnergy, "
                           "UncoveredFeatureEnergy, Directory and "
                           "ConductorConsistencyRecords are the only keys)!");
      }
    }
    if (auto coverage = correction.find("Coverage"); coverage != correction.end())
    {
      // Lane L1 (decision 1634 (4)): the coverage outputs' block (interim bars).
      MFEM_VERIFY(coverage->is_object(),
                  "Response-correction \"Coverage\" must be an object!");
      // Lane L4 (decision 1829): "Warn" | "MarkNotApplied"; "Abort" is refused by name (not
      // in this version); the key absent = CoverageData::kDefaultCoveragePolicy.
      if (auto policy = coverage->find("Policy"); policy != coverage->end())
      {
        MFEM_VERIFY(policy->is_string(),
                    "Response-correction \"Coverage\": \"Policy\" must be a string!");
        const std::string value = policy->get<std::string>();
        MFEM_VERIFY(value != "Abort",
                    "Response-correction \"Coverage\": \"Policy\" \"Abort\" is not in this "
                    "version (\"Warn\" or \"MarkNotApplied\")!");
        MFEM_VERIFY(value == "Warn" || value == "MarkNotApplied",
                    "Response-correction \"Coverage\": \"Policy\" must be \"Warn\" or "
                    "\"MarkNotApplied\" (got \""
                        << value << "\")!");
        data.coverage.policy =
            value == "Warn"
                ? ResponseCorrectionData::CoverageData::Policy::WARN
                : ResponseCorrectionData::CoverageData::Policy::MARK_NOT_APPLIED;
      }
      data.coverage.max_uncovered_share =
          coverage->value("MaxUncoveredShare", data.coverage.max_uncovered_share);
      data.coverage.build_target =
          coverage->value("BuildTarget", data.coverage.build_target);
      // Ruling 1689 M-5: the interim bars are FIXED until the status validation rules
      // otherwise (an OK must not be printable at any coverage by a config value).
      MFEM_VERIFY(data.coverage.max_uncovered_share == 0.05 &&
                      data.coverage.build_target == 0.02,
                  "Response-correction \"Coverage\": the interim bars are fixed "
                  "(\"MaxUncoveredShare\" 0.05, \"BuildTarget\" 0.02) until the status "
                  "validation rules otherwise!");
      data.coverage.validated_regime = coverage->value("ValidatedRegime", std::string{});
      if (coverage->contains("ValidatedRegime"))
      {
        // Lane v1wordscode (SUPERVISOR-RULINGS R3): a factor range is no validity statement
        // for a new design; no range file is shipped: a parked developer option.
        RequireDeveloperOption(data, "\"Coverage\": {\"ValidatedRegime\"}");
      }
      for (const auto &[key, value] : coverage->items())
      {
        (void)value;
        MFEM_VERIFY(key == "Policy" || key == "MaxUncoveredShare" || key == "BuildTarget" ||
                        key == "ValidatedRegime",
                    "Response-correction \"Coverage\" has an unknown key \""
                        << key
                        << "\" (Policy, MaxUncoveredShare, BuildTarget and ValidatedRegime "
                           "are the only keys)!");
      }
    }
    if (auto resolution = correction.find("Resolution"); resolution != correction.end())
    {
      // Lane rescensus-product (decision 1817; ruling 1819): the edge-resolution census.
      MFEM_VERIFY(resolution->is_object(),
                  "Response-correction \"Resolution\" must be an object!");
      data.resolution.enabled = resolution->value("Enabled", data.resolution.enabled);
      data.resolution.bars_file = resolution->value("BarsFile", std::string{});
      for (const auto &[key, value] : resolution->items())
      {
        (void)value;
        MFEM_VERIFY(key == "Enabled" || key == "BarsFile",
                    "Response-correction \"Resolution\" has an unknown key \""
                        << key << "\" (Enabled and BarsFile are the only keys)!");
      }
    }
    if (auto domain_boundary = correction.find("DomainBoundary");
        domain_boundary != correction.end())
    {
      MFEM_VERIFY(domain_boundary->is_object(),
                  "Response-correction \"DomainBoundary\" must be an object!");
      const std::string mirror = domain_boundary->value("Mirror", "Natural");
      if (mirror == "Natural")
      {
        data.domain_boundary_mirror = ResponseCorrectionData::DomainBoundaryMirror::NATURAL;
      }
      else if (mirror == "Off")
      {
        data.domain_boundary_mirror = ResponseCorrectionData::DomainBoundaryMirror::OFF;
      }
      else
      {
        MFEM_ABORT("Response-correction \"DomainBoundary\": \"Mirror\" must be "
                   "\"Natural\" or \"Off\"!");
      }
      data.domain_boundary_band_over_radius =
          domain_boundary->value("BandOverR", data.domain_boundary_band_over_radius);
      MFEM_VERIFY(data.domain_boundary_band_over_radius >= 2.0 &&
                      data.domain_boundary_band_over_radius <= 10.0,
                  "Response-correction \"DomainBoundary\": \"BandOverR\" must be between "
                  "2 (the interaction reach) and 10!");
    }
    if (auto library = correction.find("Library"); library != correction.end())
    {
      data.library = library->get<std::string>();
      data.target_interfaces = correction.value("TargetInterfaces", std::vector<int>{});
      std::sort(data.target_interfaces.begin(), data.target_interfaces.end());
      MFEM_VERIFY(std::adjacent_find(data.target_interfaces.begin(),
                                     data.target_interfaces.end()) ==
                      data.target_interfaces.end(),
                  "Electrostatic response-correction target interfaces must be unique!");
      const std::string policy = correction.value("UnmatchedPolicy", "Warn");
      if (policy == "Warn")
      {
        data.unmatched_policy = ResponseCorrectionData::UnmatchedPolicy::WARN;
      }
      else if (policy == "Error")
      {
        data.unmatched_policy = ResponseCorrectionData::UnmatchedPolicy::ERROR;
      }
      else
      {
        MFEM_ABORT("Electrostatic response-correction \"UnmatchedPolicy\" must be "
                   "\"Warn\" or \"Error\"!");
      }
      if (auto census = correction.find("KnifeEdgeCensus"); census != correction.end())
      {
        MFEM_VERIFY(census->is_boolean(),
                    "Response-correction \"KnifeEdgeCensus\" must be a boolean!");
        data.knife_edge_census = census->get<bool>();
      }
      if (auto preflight = correction.find("PreflightOnly"); preflight != correction.end())
      {
        MFEM_VERIFY(preflight->is_boolean(),
                    "Response-correction \"PreflightOnly\" must be a boolean!");
        data.preflight_only = preflight->get<bool>();
      }
      // CUT-PLAN step 3 (lane v1lsdefault): "Apply" by default in the Maxwell block (purely
      // inductive sheets within the validated bound are served by the perfect-conductor
      // models); "Off" in the electrostatic block, which solves no impedance boundary.
      data.impedance_metal_rule = block == ResponseCorrectionBlock::MAXWELL
                                      ? ResponseCorrectionData::ImpedanceMetalRule::APPLY
                                      : ResponseCorrectionData::ImpedanceMetalRule::OFF;
      if (auto rule = correction.find("ImpedanceMetalRule"); rule != correction.end())
      {
        MFEM_VERIFY(rule->is_string(),
                    "Response-correction \"ImpedanceMetalRule\" must be \"Off\", "
                    "\"Record\" or \"Apply\"!");
        const std::string value = rule->get<std::string>();
        if (value == "Off")
        {
          data.impedance_metal_rule = ResponseCorrectionData::ImpedanceMetalRule::OFF;
        }
        else if (value == "Record")
        {
          // The measuring-only mode of stage A (candidate files beside the record).
          RequireDeveloperOption(data, "\"ImpedanceMetalRule\": \"Record\"");
          data.impedance_metal_rule = ResponseCorrectionData::ImpedanceMetalRule::RECORD;
        }
        else if (value == "Apply")
        {
          data.impedance_metal_rule = ResponseCorrectionData::ImpedanceMetalRule::APPLY;
        }
        else
        {
          MFEM_ABORT("Response-correction \"ImpedanceMetalRule\" must be \"Off\", "
                     "\"Record\" or \"Apply\"!");
        }
      }
      if (auto bound = correction.find("ImpedanceMetalMaxInductance");
          bound != correction.end())
      {
        MFEM_VERIFY(data.impedance_metal_rule ==
                        ResponseCorrectionData::ImpedanceMetalRule::APPLY,
                    "Response-correction \"ImpedanceMetalMaxInductance\" requires "
                    "\"ImpedanceMetalRule\": \"Apply\" (the bound has no effect "
                    "otherwise and is refused rather than ignored)!");
        MFEM_VERIFY(bound->is_number() && std::isfinite(bound->get<double>()) &&
                        bound->get<double>() > 0.0,
                    "Response-correction \"ImpedanceMetalMaxInductance\" must be a "
                    "finite positive surface inductance (H/sq)!");
        data.impedance_metal_max_inductance = bound->get<double>();
        data.impedance_metal_max_inductance_given = true;
        // The supervisor's ruling on lane bench-driven-ls part 3: no larger bound than the
        // validated one for designers; a stricter (smaller) bound is accepted.
        if (data.impedance_metal_max_inductance >
            ResponseCorrectionData::kDefaultImpedanceMetalMaxInductance)
        {
          RequireDeveloperOption(
              data,
              fmt::format("\"ImpedanceMetalMaxInductance\": {} H/sq (above the "
                          "validated bound {} H/sq)",
                          data.impedance_metal_max_inductance,
                          ResponseCorrectionData::kDefaultImpedanceMetalMaxInductance));
        }
      }
      if (auto overrides = correction.find("ImpedanceMetalFilmOverrides");
          overrides != correction.end())
      {
        MFEM_VERIFY(data.impedance_metal_rule !=
                        ResponseCorrectionData::ImpedanceMetalRule::OFF,
                    "Response-correction \"ImpedanceMetalFilmOverrides\" requires "
                    "\"ImpedanceMetalRule\": \"Record\" or \"Apply\" (an override "
                    "has no effect otherwise and is refused rather than ignored)!");
        RequireDeveloperOption(data, "\"ImpedanceMetalFilmOverrides\"");
        MFEM_VERIFY(overrides->is_array(),
                    "Response-correction \"ImpedanceMetalFilmOverrides\" must be an "
                    "array!");
        std::set<int> seen;
        for (const auto &entry : *overrides)
        {
          MFEM_VERIFY(entry.is_object() && entry.contains("Attributes") &&
                          entry["Attributes"].is_array() && !entry["Attributes"].empty() &&
                          entry.contains("Serve") && entry["Serve"].is_boolean(),
                      "Response-correction \"ImpedanceMetalFilmOverrides\" entries need "
                      "a non-empty Attributes array and a boolean Serve!");
          for (const auto &item : entry.items())
          {
            MFEM_VERIFY(item.key() == "Attributes" || item.key() == "Serve",
                        "Response-correction \"ImpedanceMetalFilmOverrides\" entry has "
                        "an unknown key \""
                            << item.key() << "\"!");
          }
          ResponseCorrectionData::ImpedanceMetalFilmOverrideData override_data;
          override_data.attributes = entry["Attributes"].get<std::vector<int>>();
          override_data.serve = entry["Serve"].get<bool>();
          for (const int attribute : override_data.attributes)
          {
            MFEM_VERIFY(attribute > 0 && seen.insert(attribute).second,
                        "Response-correction \"ImpedanceMetalFilmOverrides\": attribute "
                            << attribute
                            << " is not positive or is listed more than once!");
          }
          data.impedance_metal_film_overrides.push_back(std::move(override_data));
        }
      }
      if (auto geometry_policy = correction.find("GeometryFailurePolicy");
          geometry_policy != correction.end())
      {
        const std::string value = geometry_policy->get<std::string>();
        if (value == "RecordRaw")
        {
          data.geometry_failure_policy =
              ResponseCorrectionData::GeometryFailurePolicy::RECORD_RAW;
        }
        else if (value == "FailClosed")
        {
          data.geometry_failure_policy =
              ResponseCorrectionData::GeometryFailurePolicy::FAIL_CLOSED;
        }
        else
        {
          MFEM_ABORT("Response-correction \"GeometryFailurePolicy\" must be \"RecordRaw\" "
                     "or \"FailClosed\"!");
        }
      }
      const std::string patch_construction =
          correction.value("PatchConstruction", "Features");
      if (patch_construction == "Features")
      {
        data.patch_construction = ResponseCorrectionData::PatchConstruction::FEATURES;
      }
      else if (patch_construction == "Legacy")
      {
        // The legacy per-interface-group patch builder: a parked legacy option.
        RequireDeveloperOption(data, "\"PatchConstruction\": \"Legacy\"");
        data.patch_construction = ResponseCorrectionData::PatchConstruction::LEGACY;
      }
      else
      {
        MFEM_ABORT("Electrostatic response-correction \"PatchConstruction\" must be "
                   "\"Features\" or \"Legacy\"!");
      }
      if (auto spatial = correction.find("SpatialSupport"); spatial != correction.end())
      {
        // Per-case span-cap allowances (block (b) DESIGN section 3 (a) / A4).
        MFEM_VERIFY(spatial->is_object(),
                    "Response-correction \"SpatialSupport\" must be an object!");
        for (const auto &entry : spatial->value("SpanCapAllowances", json::array()))
        {
          MFEM_VERIFY(entry.is_object() && entry.contains("ClaimsSignature") &&
                          entry["ClaimsSignature"].is_object() &&
                          entry.contains("SpanCapOverR") &&
                          entry["SpanCapOverR"].is_number(),
                      "Response-correction \"SpatialSupport\".\"SpanCapAllowances\" "
                      "entries need a ClaimsSignature object and a numeric SpanCapOverR!");
          ResponseCorrectionData::SpanCapAllowanceData allowance;
          allowance.claims_signature = entry["ClaimsSignature"].dump();
          allowance.span_cap_over_R = entry["SpanCapOverR"].get<double>();
          allowance.label = entry.value("Label", std::string{});
          allowance.reason = entry.value("Reason", std::string{});
          allowance.approval = entry.value("Approval", std::string{});
          MFEM_VERIFY(!allowance.label.empty() && !allowance.reason.empty() &&
                          !allowance.approval.empty(),
                      "Response-correction \"SpatialSupport\".\"SpanCapAllowances\" "
                      "entries need a Label (the approved key prefix), a Reason and an "
                      "Approval (the decision)!");
          data.span_cap_allowances.push_back(std::move(allowance));
        }
      }
      VerifyImpedanceMetalRuleCoveragePolicy(data);
      response_correction = std::move(data);
      return;
    }

    // The hand-placed form (explicit models and patches instead of the library): a parked
    // alternative (CUT-PLAN step 5b).
    RequireDeveloperOption(data,
                           "without \"Library\" (the hand-placed models and patches)");

    auto ParseModel = [](const json &model, int default_idx)
    {
      ResponseCorrectionModelData model_data;
      model_data.idx = model.value("Index", default_idx);
      model_data.fabricated_matrix = model.at("FabricatedMatrix");
      model_data.thin_matrix = model.at("ThinMatrix");
      model_data.fabricated_surface_matrix =
          model.value("FabricatedSurfaceMatrix", std::string{});
      model_data.thin_surface_matrix = model.value("ThinSurfaceMatrix", std::string{});
      model_data.basis_points = model.at("BasisPoints");
      if (auto trace_mesh = model.find("TraceMesh"); trace_mesh != model.end())
      {
        model_data.trace_vertices = trace_mesh->at("Vertices");
        model_data.trace_triangles = trace_mesh->at("Triangles");
      }
      if (auto interfaces = model.find("Interfaces"); interfaces != model.end())
      {
        for (const auto &interface : *interfaces)
        {
          model_data.interfaces.push_back(ResponseCorrectionInterfaceData{
              interface.at("Target"), interface.at("Coupon")});
        }
      }
      return model_data;
    };
    auto ParsePatch = [](const json &patch, int default_model)
    {
      ResponseCorrectionPatchData patch_data;
      patch_data.model = patch.value("Model", default_model);
      patch_data.origin = patch.at("Origin");
      patch_data.axis_u = patch.at("AxisU");
      patch_data.axis_v = patch.at("AxisV");
      patch_data.conductor_references = {
          patch.value("Reference", std::array<double, 3>{0.0, 0.0, 0.0})};
      return patch_data;
    };

    if (auto models = correction.find("Models"); models != correction.end())
    {
      for (const auto &model : *models)
      {
        data.models.push_back(ParseModel(model, 0));
      }
      for (const auto &patch : correction.at("Patches"))
      {
        data.patches.push_back(ParsePatch(patch, 0));
      }
    }
    else
    {
      // Backward-compatible one-model syntax used by the initial prototype.
      data.models.push_back(ParseModel(correction, 1));
      for (const auto &edge : correction.at("Edges"))
      {
        data.patches.push_back(ParsePatch(edge, 1));
      }
    }
    response_correction = std::move(data);
  }
}

MagnetostaticSolverData::MagnetostaticSolverData(const json &magnetostatic)
{
  n_post = magnetostatic.value("Save", n_post);
  inactive_port_mode = magnetostatic.value("InactivePorts", inactive_port_mode);
}

TransientSolverData::TransientSolverData(const json &transient)
{
  type = transient.value("Type", type);
  excitation = transient.at("Excitation");  // Required
  pulse_f = transient.value("ExcitationFreq", pulse_f);
  pulse_tau = transient.value("ExcitationWidth", pulse_tau);
  max_t = transient.at("MaxTime");     // Required
  delta_t = transient.at("TimeStep");  // Required
  delta_post = transient.value("SaveStep", delta_post);
  order = transient.value("Order", order);
  rel_tol = transient.value("RelTol", rel_tol);
  abs_tol = transient.value("AbsTol", abs_tol);

  if (type == TimeSteppingScheme::GEN_ALPHA || type == TimeSteppingScheme::RUNGE_KUTTA)
  {
    if (transient.contains("Order"))
    {
      MFEM_WARNING("GeneralizedAlpha and RungeKutta transient solvers do not use "
                   "config[\"Transient\"][\"Order\"]!");
    }
    if (transient.contains("RelTol") || transient.contains("AbsTol"))
    {
      MFEM_WARNING(
          "GeneralizedAlpha and RungeKutta transient solvers do not use\n"
          "config[\"Transient\"][\"RelTol\"] and config[\"Transient\"][\"AbsTol\"]!");
    }
  }
}

BoundaryModeSolverData::BoundaryModeSolverData(const json &ma)
{
  freq = ma.at("Freq");  // Required
  n = ma.value("N", n);
  n_post = ma.value("Save", n_post);
  target = ma.value("Target", target);
  tol = ma.value("Tol", tol);
  max_size = ma.value("MaxSize", max_size);
  type = ma.value("Type", type);
  if (auto it = ma.find("Attributes"); it != ma.end())
  {
    attributes = it->get<std::vector<int>>();
    std::ranges::sort(attributes);
  }

  // Resolve subspace sentinel: ModeEigenSolver forwards this to SLEPc/ARPACK, which
  // treat negative sizes as memory corruption, not as "use default".
  if (max_size <= 0)
  {
    max_size = DefaultEigenSubspaceSize(n);
  }
}

LinearSolverData::LinearSolverData(const json &linear)
{
  type = linear.value("Type", type);
  krylov_solver = linear.value("KSPType", krylov_solver);
  tol = linear.value("Tol", tol);
  abs_tol = linear.value("AbsTol", abs_tol);
  max_it = linear.value("MaxIts", max_it);
  max_size = linear.value("MaxSize", max_size);
  initial_guess = linear.value("InitialGuess", initial_guess);

  // Options related to multigrid.
  mg_max_levels = linear.value("MGMaxLevels", mg_max_levels);
  mg_coarsening = linear.value("MGCoarsenType", mg_coarsening);
  mg_use_mesh = linear.value("MGUseMesh", mg_use_mesh);
  mg_cycle_it = linear.value("MGCycleIts", mg_cycle_it);
  mg_smooth_aux = linear.value("MGAuxiliarySmoother", mg_smooth_aux);
  mg_smooth_it = linear.value("MGSmoothIts", mg_smooth_it);
  mg_smooth_order = linear.value("MGSmoothOrder", mg_smooth_order);
  mg_smooth_sf_max = linear.value("MGSmoothEigScaleMax", mg_smooth_sf_max);
  mg_smooth_sf_min = linear.value("MGSmoothEigScaleMin", mg_smooth_sf_min);
  mg_smooth_cheby_4th = linear.value("MGSmoothChebyshev4th", mg_smooth_cheby_4th);
  mg_cycle = linear.value("MGCycleType", mg_cycle);

  // Preconditioner-specific options.
  pc_mat_real = linear.value("PCMatReal", pc_mat_real);
  pc_mat_shifted = linear.value("PCMatShifted", pc_mat_shifted);
  complex_coarse_solve = linear.value("ComplexCoarseSolve", complex_coarse_solve);
  drop_small_entries = linear.value("DropSmallEntries", drop_small_entries);
  pml_subdomain_solver = linear.value("PMLSubdomainSolver", pml_subdomain_solver);
  pml_smoother_threshold = linear.value("PMLSmootherThreshold", pml_smoother_threshold);
  reorder_reuse = linear.value("ReorderingReuse", reorder_reuse);
  pc_side = linear.value("PCSide", pc_side);
  sym_factorization = linear.value("ColumnOrdering", sym_factorization);
  strumpack_compression_type =
      linear.value("STRUMPACKCompressionType", strumpack_compression_type);
  strumpack_lr_tol = linear.value("STRUMPACKCompressionTol", strumpack_lr_tol);
  strumpack_lossy_precision =
      linear.value("STRUMPACKLossyPrecision", strumpack_lossy_precision);
  strumpack_butterfly_l = linear.value("STRUMPACKButterflyLevels", strumpack_butterfly_l);
  superlu_3d = linear.value("SuperLU3DCommunicator", superlu_3d);
  ams_vector_interp = linear.value("AMSVectorInterpolation", ams_vector_interp);
  ams_singular_op = linear.value("AMSSingularOperator", ams_singular_op);
  london_pc_shift = linear.value("LondonPCShift", london_pc_shift);
  amg_agg_coarsen = linear.value("AMGAggressiveCoarsening", amg_agg_coarsen);
  ams_max_it = linear.value("AMSMaxIts", ams_max_it);
  ams_agglomeration_target =
      linear.value("AMSAgglomerationTarget", ams_agglomeration_target);

  // Other linear solver options.
  divfree_tol = linear.value("DivFreeTol", divfree_tol);
  divfree_max_it = linear.value("DivFreeMaxIts", divfree_max_it);
  estimator_tol = linear.value("EstimatorTol", estimator_tol);
  estimator_max_it = linear.value("EstimatorMaxIts", estimator_max_it);
  estimator_mg = linear.value("EstimatorMG", estimator_mg);
  gs_orthog = linear.value("GSOrthogonalization", gs_orthog);
}

SolverData::SolverData(const json &solver)
{
  order = solver.value("Order", order);
  pa_order_threshold = solver.value("PartialAssemblyOrder", pa_order_threshold);
  q_order_jac = solver.value("QuadratureOrderJacobian", q_order_jac);
  q_order_extra = solver.value("QuadratureOrderExtra", q_order_extra);
  device = solver.value("Device", device);
  ceed_backend = solver.value("Backend", ceed_backend);

  if (auto it = solver.find("SurfaceResponseCorrection"); it != solver.end())
  {
    ElectrostaticSolverData response_parser(
        json{{"ResponseCorrection", *it}},
        ElectrostaticSolverData::ResponseCorrectionBlock::MAXWELL);
    surface_response_correction = std::move(response_parser.response_correction);
    // "PatchEnergy" (decisions 913 / 920 / 922 B): the per-patch export of the driven and
    // eigenmode paths (per frequency / per mode); the boundary-mode refusal is IoData's.
  }

  driven = ParseOptional<DrivenSolverData>(solver, "Driven");
  // Identification v2's corrected driven points, matched and snapped to the sweep's
  // samples as "Save" is, sorted, once; without a sweep, IoData refuses the key by name.
  if (surface_response_correction &&
      !surface_response_correction->corrected_frequencies.empty() &&
      !driven.sample_f.empty())
  {
    constexpr double delta_eps =
        ElectrostaticSolverData::ResponseCorrectionData::kCorrectedFrequencyTolerance;
    auto &data = *surface_response_correction;
    for (double f : data.corrected_frequencies)
    {
      auto it = FindNearestValue(driven.sample_f, f, delta_eps);
      MFEM_VERIFY(it != driven.sample_f.end(),
                  "Entry " << f
                           << " in \"CorrectedFrequencies\" must be an explicitly "
                              "sampled frequency!");
      data.corrected_indices.push_back(std::distance(driven.sample_f.cbegin(), it));
    }
    std::ranges::sort(data.corrected_indices);
    const auto repeated = std::ranges::unique(data.corrected_indices);
    data.corrected_indices.erase(repeated.begin(), repeated.end());
    data.corrected_frequencies.clear();
    for (std::size_t index : data.corrected_indices)
    {
      data.corrected_frequencies.push_back(driven.sample_f[index]);
    }
  }
  eigenmode = ParseOptional<EigenSolverData>(solver, "Eigenmode");
  electrostatic = ParseOptional<ElectrostaticSolverData>(solver, "Electrostatic");
  // Diagnostics.UncoveredFeatureEnergy (decision 1567 (b)) is written by the Maxwell
  // PostOperator only: refused on the electrostatic path rather than silently ignored.
  MFEM_VERIFY(!electrostatic.response_correction ||
                  !electrostatic.response_correction->uncovered_feature_energy,
              "Response-correction \"Diagnostics.UncoveredFeatureEnergy\" is a Maxwell "
              "diagnostic (surface-response-uncovered-feature-energy.csv); the "
              "electrostatic driver does not write it!");
  magnetostatic = ParseOptional<MagnetostaticSolverData>(solver, "Magnetostatic");
  transient = ParseOptional<TransientSolverData>(solver, "Transient");
  boundary_mode = ParseOptional<BoundaryModeSolverData>(solver, "BoundaryMode");
  linear = ParseOptional<LinearSolverData>(solver, "Linear");
}

SensitivityData::SensitivityData(const json &sensitivity)
{
  enabled = true;
  velocities = sensitivity.value("Velocities", velocities);
  gradient = sensitivity.value("Gradient", gradient);
}

int GetNumSteps(double start, double end, double delta)
{
  MFEM_VERIFY(delta > 0.0 && end >= start,
              "Invalid range from " << start << " to " << end << " in steps of " << delta
                                    << ": the step must be positive and the end must not "
                                       "be less than the start!");
  constexpr double delta_eps = 1.0e-9;  // 9 digits of precision comparing endpoint
  double dn = (end - start) / delta;
  MFEM_VERIFY(dn < std::numeric_limits<int>::max() - 2,
              "Step " << delta << " is too small for the range [" << start << ", " << end
                      << "]: " << dn << " steps!");
  int n_step = 1 + static_cast<int>(dn);
  double dfinal = start + n_step * delta;
  return n_step + (dfinal - end < delta_eps * end);
}

std::pair<std::array<double, 3>, CoordinateSystem> ParseStringAsDirection(std::string str,
                                                                          bool required)
{
  if (str.empty())
  {
    MFEM_VERIFY(!required, "Missing required \"Direction\" in the configuration file!");
    return {std::array{0.0, 0.0, 0.0}, CoordinateSystem::CARTESIAN};
  }
  const bool is_positive = str.length() == 1 || str[0] == '+';
  const char axis = std::tolower(str.back());
  switch (axis)
  {
    case 'x':
      return {std::array{is_positive ? 1.0 : -1.0, 0.0, 0.0}, CoordinateSystem::CARTESIAN};
    case 'y':
      return {std::array{0.0, is_positive ? 1.0 : -1.0, 0.0}, CoordinateSystem::CARTESIAN};
    case 'z':
      return {std::array{0.0, 0.0, is_positive ? 1.0 : -1.0}, CoordinateSystem::CARTESIAN};
    case 'r':
      return {std::array{is_positive ? 1.0 : -1.0, 0.0, 0.0},
              CoordinateSystem::CYLINDRICAL};
    default:
      return {std::array{0.0, 0.0, 0.0}, CoordinateSystem::CARTESIAN};
  }
}

std::optional<std::string> Validate(const BoundaryData &boundaries,
                                    const std::map<int, PlaneWaveData> &plane_wave)
{
  std::ostringstream errors;

  // Check for unsupported boundary combinations.
  if (!boundaries.terminal.empty() && !boundaries.prescribed_potential.empty())
  {
    errors << "\"Terminal\" and \"PrescribedPotential\" cannot both be specified\n";
  }

  // Check for duplicate indices across LumpedPort, WavePort, FloquetPort,
  // SurfaceCurrent, FluxLoop, Terminal, PrescribedPotential: the "x-palace-index-pool" of
  // $defs/SourceIndex.
  std::map<int, std::string> index_map;
  auto CheckIndices = [&](const auto &sources, const std::string &name)
  {
    for (const auto &[idx, data] : sources)
    {
      auto [it, inserted] = index_map.try_emplace(idx, name);
      if (!inserted)
      {
        errors << "Duplicate \"Index\": " << idx << " in " << it->second << " and " << name
               << "\n";
      }
    }
  };
  CheckIndices(boundaries.lumpedport, "LumpedPort");
  CheckIndices(boundaries.waveport, "WavePort");
  CheckIndices(boundaries.current, "SurfaceCurrent");
  CheckIndices(boundaries.fluxloop, "FluxLoop");
  CheckIndices(boundaries.floquetport, "FloquetPort");
  CheckIndices(boundaries.terminal, "Terminal");
  CheckIndices(boundaries.prescribed_potential, "PrescribedPotential");

  // Check excitation indices match port indices for S-parameter calculation, and flux loop
  // indices for the inductance matrix. With plane waves, the excitation indices of the
  // ports are kept as given (see BoundaryData), and only Floquet ports have S-parameters:
  // those of the excitations of single plane waves, next to those of single ports, which
  // must then give their "Index", unless a port shares the excitation of a plane wave.
  if (auto groups = GroupByExcitation(boundaries.lumpedport, boundaries.waveport,
                                      boundaries.floquetport);
      plane_wave.empty() && SingleSourceExcitations(groups) &&
      !SingleSourceExcitationsMatchIndices(groups))
  {
    errors << "\"Excitation\" must match \"Index\" for single ports to avoid ambiguity\n";
  }
  else if (!plane_wave.empty() && !boundaries.floquetport.empty() &&
           SingleSourceExcitations(groups) &&
           std::ranges::none_of(plane_wave, [&groups](const auto &pw)
                                { return groups.contains(pw.second.excitation); }) &&
           !std::ranges::all_of(groups,
                                [](const auto &x) { return x.first == x.second[0]; }))
  {
    errors << "\"Excitation\" must match \"Index\" for single ports next to plane waves "
              "with Floquet ports, to avoid ambiguity in the Floquet port S-parameters "
              "(\"Excitation\": true is excitation 1 with plane waves)\n";
  }
  if (auto groups = GroupByExcitation(boundaries.fluxloop);
      SingleSourceExcitations(groups) && !SingleSourceExcitationsMatchIndices(groups))
  {
    errors << "\"Excitation\" must match \"Index\" for single flux loops to avoid "
              "ambiguity\n";
  }
  else
  {
    // A flux loop excitation is a magnetostatic source under its own index, next to the
    // surface current sources, so the two must not collide in the outputs.
    for (const auto &[excitation, loops] : groups)
    {
      if (boundaries.current.contains(excitation))
      {
        errors << "FluxLoop \"Excitation\" " << excitation
               << " collides with SurfaceCurrent \"Index\" " << excitation << "\n";
      }
    }
  }

  auto result = errors.str();
  if (result.empty())
  {
    return std::nullopt;
  }
  return result;
}

}  // namespace palace::config

namespace palace::config
{

namespace
{

template <std::size_t N>
constexpr SymmetricMatrixData<N> &operator/=(SymmetricMatrixData<N> &data, double s)
{
  for (auto &x : data.s)
  {
    x /= s;
  }
  return data;
}

// Helper to create a lambda that divides by the mesh length scale
inline auto LengthScaler(const Units &units)
{
  return [Lc0 = units.GetMeshLengthRelativeScale()](double val) { return val / Lc0; };
}

// Angular rates and times of permittivity terms to the nondimensional time unit.
void NondimensionalizePermittivityTerms(const Units &units,
                                        std::vector<PermittivityTermData> &terms)
{
  const double tc_seconds = 1.0e-9 * units.GetScaleFactor<Units::ValueType::TIME>();
  for (auto &term : terms)
  {
    std::visit(
        [tc_seconds](auto &t)
        {
          using T = std::decay_t<decltype(t)>;
          if constexpr (std::is_same_v<T, DrudeData>)
          {
            t.omega_p *= tc_seconds;
            t.gamma *= tc_seconds;
          }
          else if constexpr (std::is_same_v<T, DebyeData>)
          {
            t.tau /= tc_seconds;
          }
          else if constexpr (std::is_same_v<T, LorentzData>)
          {
            t.omega_0 *= tc_seconds;
            t.gamma *= tc_seconds;
          }
          else if constexpr (std::is_same_v<T, PermittivityPoleData>)
          {
            t.pole *= tc_seconds;
            t.residue *= tc_seconds;
          }
          else if constexpr (std::is_same_v<T, DjordjevicSarkarData>)
          {
            t.omega_lower *= tc_seconds;
            t.omega_upper *= tc_seconds;
          }
          else if constexpr (std::is_same_v<T, MattisBardeenData>)
          {
            t.sigma_n *= tc_seconds;
            t.omega_gap *= tc_seconds;
            t.omega_T *= tc_seconds;
          }
          else
          {
            static_assert(std::is_same_v<T, TabulatedConductivityData>);
            for (auto *v : {&t.omega, &t.sigma1, &t.sigma2})
            {
              std::ranges::transform(*v, v->begin(),
                                     [tc_seconds](double x) { return x * tc_seconds; });
            }
          }
        },
        term);
  }
}

}  // namespace

void Nondimensionalize(const Units &units, RefinementData &data)
{
  auto scale = LengthScaler(units);
  for (auto &box : data.GetBoxes())
  {
    std::ranges::transform(box.bbmin, box.bbmin.begin(), scale);
    std::ranges::transform(box.bbmax, box.bbmax.begin(), scale);
  }
  for (auto &sphere : data.GetSpheres())
  {
    sphere.r /= units.GetMeshLengthRelativeScale();
    std::ranges::transform(sphere.center, sphere.center.begin(), scale);
  }
  data.min_element_size /= units.GetMeshLengthRelativeScale();
}

void Nondimensionalize(const Units &units, PMLData &data)
{
  // Thickness per face [m] → nondimensional.
  for (auto &t : data.thickness)
  {
    t /= units.GetMeshLengthRelativeScale();
  }
  data.extrusion.thickness /= units.GetMeshLengthRelativeScale();
  for (auto &x : data.extrusion.center)
  {
    for (auto &c : x)
    {
      c /= units.GetMeshLengthRelativeScale();
    }
  }
  data.extrusion.distance /= units.GetMeshLengthRelativeScale();
  data.extrusion.plane[3] /= units.GetMeshLengthRelativeScale();
  for (auto &x : data.extrusion.box)
  {
    for (auto &c : x)
    {
      c /= units.GetMeshLengthRelativeScale();
    }
  }
  // ω₀ [GHz] → angular nondimensional frequency. Palace's solver uses ω = 2πf
  // (angular) when passing "omega" into GetExtraSystemMatrix and the stretch
  // formulas, so reference_frequency must match that convention — multiply by 2π
  // in addition to the unit conversion.
  if (data.reference_frequency > 0.0)
  {
    data.reference_frequency = 2.0 * std::numbers::pi * data.reference_frequency /
                               units.GetScaleFactor<Units::ValueType::FREQUENCY>();
  }
  // σ_max [S/m]-like (same units as conductivity) when explicitly specified by the user.
  // Negative sentinels mean "auto-compute from reflection target" — leave them alone.
  for (auto &s : data.sigma_max)
  {
    if (s > 0.0)
    {
      s /= units.GetScaleFactor<Units::ValueType::CONDUCTIVITY>();
    }
  }
  // α is an angular-frequency-like quantity in the CFS denominator (α + iω); apply
  // the same 2π factor as reference_frequency so α and ω share units.
  for (auto &a : data.alpha_max)
  {
    if (a > 0.0)
    {
      a = 2.0 * std::numbers::pi * a / units.GetScaleFactor<Units::ValueType::FREQUENCY>();
    }
  }
  // κ is dimensionless; nothing to scale.
}

double MaterialData::StaticPermittivity() const
{
  return epsilon_r.s[0] + permittivity::StaticSusceptibility(permittivity_terms);
}

void Nondimensionalize(const Units &units, MaterialData &data)
{
  data.sigma /= units.GetScaleFactor<Units::ValueType::CONDUCTIVITY>();
  data.lambda_L /= units.GetMeshLengthRelativeScale();
  NondimensionalizePermittivityTerms(units, data.permittivity_terms);
}

void Nondimensionalize(const Units &units, ProbeData &data)
{
  std::ranges::transform(data.center, data.center.begin(), LengthScaler(units));
}

void Nondimensionalize(const Units &units, CurrentDipoleData &data)
{
  std::ranges::transform(data.center, data.center.begin(), LengthScaler(units));
}

void Nondimensionalize(const Units &units, PlaneWaveData &data)
{
  std::ranges::transform(data.origin, data.origin.begin(), LengthScaler(units));
}

void Nondimensionalize(const Units &units, ConductivityData &data)
{
  data.sigma /= units.GetScaleFactor<Units::ValueType::CONDUCTIVITY>();
  data.h /= units.GetMeshLengthRelativeScale();
  if (data.permittivity)
  {
    NondimensionalizePermittivityTerms(units, data.permittivity->terms);
  }
}

void Nondimensionalize(const Units &units, ImpedanceData &data)
{
  data.Rs /= units.GetScaleFactor<Units::ValueType::IMPEDANCE>();
  data.configured_Ls = data.Ls;
  data.Ls /= units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
  data.Cs /= units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
}

void Nondimensionalize(const Units &units, SuperconductorData &data)
{
  // PenetrationDepth (λ) and Thickness (d) are entered in mesh length units (L0), like all
  // geometric lengths, so they use the mesh-relative scale (consistent with MaterialData's
  // LondonDepth and ConductivityData's Thickness). KineticInductance (Ls) is in Henries.
  data.lambda_L /= units.GetMeshLengthRelativeScale();
  data.thickness /= units.GetMeshLengthRelativeScale();
  data.Ls /= units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
}

void Nondimensionalize(const Units &units, LumpedPortData &data)
{
  // The excitation amplitude and phase are dimensionless and need no scaling.
  data.R /= units.GetScaleFactor<Units::ValueType::IMPEDANCE>();
  data.L /= units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
  data.C /= units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
  data.Rs /= units.GetScaleFactor<Units::ValueType::IMPEDANCE>();
  data.Ls /= units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
  data.Cs /= units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
  // The decision-929 length override is a mesh-unit length like the mesh coordinates.
  for (auto &elem : data.elements)
  {
    elem.length /= units.GetMeshLengthRelativeScale();
  }
}

void Nondimensionalize(const Units &units, PeriodicBoundaryData &data)
{
  for (auto &k : data.wave_vector)
  {
    k *= units.GetMeshLengthRelativeScale();
  }
}

void Nondimensionalize(const Units &units, WavePortData &data)
{
  data.d_offset /= units.GetMeshLengthRelativeScale();
  for (auto &pt : data.voltage_path)
  {
    for (auto &v : pt)
    {
      v /= units.GetMeshLengthRelativeScale();
    }
  }
}

void Nondimensionalize(const Units &units, SurfaceFluxData &data)
{
  std::ranges::transform(data.center, data.center.begin(), LengthScaler(units));
}

void Nondimensionalize(const Units &units, InterfaceDielectricData &data)
{
  data.ownership_coordinate_scale = units.GetMeshLengthRelativeScale();
  data.t /= units.GetMeshLengthRelativeScale();
  std::transform(data.edge_distances.begin(), data.edge_distances.end(),
                 data.edge_distances.begin(), LengthScaler(units));
  for (auto &segment : data.edge_exclude_segments)
  {
    for (auto &x : segment)
    {
      x /= units.GetMeshLengthRelativeScale();
    }
  }
  data.edge_exclude_segment_tolerance /= units.GetMeshLengthRelativeScale();
  for (auto &s : data.edge_exclude_segment_sagittas)
  {
    s /= units.GetMeshLengthRelativeScale();
  }
  if (data.region)
  {
    for (auto *bound : {&data.region->box_min, &data.region->box_max})
    {
      if (*bound)
      {
        for (auto &x : **bound)
        {
          x /= units.GetMeshLengthRelativeScale();
        }
      }
    }
    for (auto &segment : data.region->segments)
    {
      for (auto &x : segment)
      {
        x /= units.GetMeshLengthRelativeScale();
      }
    }
    data.region->distance /= units.GetMeshLengthRelativeScale();
  }
  if (data.edge_refinement)
  {
    data.edge_refinement->radius /= units.GetMeshLengthRelativeScale();
  }
}

void Nondimensionalize(const Units &units, EigenSolverData &data)
{
  data.target = 2 * std::numbers::pi *
                units.Nondimensionalize<Units::ValueType::FREQUENCY>(data.target);
  data.target_upper =
      2 * std::numbers::pi *
      units.Nondimensionalize<Units::ValueType::FREQUENCY>(data.target_upper);
}

void Nondimensionalize(const Units &units, DrivenSolverData &data)
{
  for (auto &f : data.sample_f)
  {
    f = 2 * std::numbers::pi * units.Nondimensionalize<Units::ValueType::FREQUENCY>(f);
  }
  for (auto &f : data.adaptive_circuit_synthesis_anchor_freq)
  {
    f = 2 * std::numbers::pi * units.Nondimensionalize<Units::ValueType::FREQUENCY>(f);
  }
}

void Nondimensionalize(const Units &units, TransientSolverData &data)
{
  data.pulse_f = 2 * std::numbers::pi *
                 units.Nondimensionalize<Units::ValueType::FREQUENCY>(data.pulse_f);
  data.pulse_tau = units.Nondimensionalize<Units::ValueType::TIME>(data.pulse_tau);
  data.max_t = units.Nondimensionalize<Units::ValueType::TIME>(data.max_t);
  data.delta_t = units.Nondimensionalize<Units::ValueType::TIME>(data.delta_t);
}

void Nondimensionalize(const Units &units, RationalImpedanceData &data)
{
  // Zs(s) = N(s)/D(s), s = iω. Internally ω̃ = ω·tc, Z̃ = Z/Z0; with s̃ = s·tc the
  // numerator coefficient of sᵏ scales by 1/(Z0 tcᵏ) and the denominator by 1/tcᵏ. tc in
  // SI seconds, coefficients highest-degree-first.
  const double Z0 = units.GetScaleFactor<Units::ValueType::IMPEDANCE>();
  const double tc = 1.0e-9 * units.GetScaleFactor<Units::ValueType::TIME>();  // [ns]->[s]
  const auto rescale = [](std::vector<double> &c, double lead, double tc_s)
  {
    const int n = static_cast<int>(c.size());
    for (int i = 0; i < n; i++)
    {
      const int deg = (n - 1) - i;  // highest-degree-first
      c[i] /= (lead * std::pow(tc_s, deg));
    }
  };
  rescale(data.num, Z0, tc);
  rescale(data.den, 1.0, tc);
}

}  // namespace palace::config
