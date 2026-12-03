// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "fixtures.hpp"
#include "surfaceresponse-fixtures.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string_view>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/gridfunction.hpp"
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "models/boundarymodeoperator.hpp"
#include "models/cornertracebasis.hpp"
#include "models/laplaceoperator.hpp"
#include "models/postoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/edgedistance.hpp"
#include "utils/enum_string.hpp"
#include "utils/iodata.hpp"
#include "utils/metaledge.hpp"

namespace palace
{

namespace fs = std::filesystem;

using json = nlohmann::json;
using namespace Catch::Matchers;

namespace
{

// Corner-coupon basis files of a unit-test corner family. The rule layout (the corner
// family's trace basis rule, MakeCornerBoxSeed + BuildCornerTraceBasis; with a segment
// connectivity angle in degrees the band merge is keyed by the rule's layout at that angle
// and the TraceBasis record carries ConnectivityAngleDegrees, corner-qualification block
// 2026-09-29; without one a legacy node, exact matches only) or the lane-2
// angle-independent 8-knot layout (every ring the fixed knots; the zero set = the knots on
// the metal footprint, the corner-family review's defective basis) at one angle; written by
// the calling rank. Returns {basis-points, trace-vertices, trace-triangles, zero set
// (1-based), contour groups}.
struct CornerBasisFiles
{
  fs::path points, vertices, triangles;
  std::vector<int> zero_trace_indices;
  std::vector<int> contour_groups;
  json trace_basis;
};

CornerBasisFiles
WriteCornerBasisFiles(const fs::path &directory, const std::string &tag,
                      double angle_degrees, bool convex, double radius,
                      double metal_thickness, double overetch_depth, bool rule_layout,
                      std::optional<double> connectivity_degrees = std::nullopt)
{
  const CornerTraceBasisRule rule;
  const auto seed =
      MakeCornerBoxSeed(radius, metal_thickness, overetch_depth, convex, rule);
  const double angle = angle_degrees * M_PI / 180.0;
  MFEM_VERIFY(rule_layout || !connectivity_degrees,
              "A segment connectivity angle needs the rule layout!");
  std::optional<double> connectivity;
  if (connectivity_degrees)
  {
    connectivity = *connectivity_degrees * M_PI / 180.0;
  }
  CornerBasisFiles files;
  files.points = directory / ("corner-basis-" + tag + "-points.csv");
  files.vertices = directory / ("corner-basis-" + tag + "-vertices.csv");
  files.triangles = directory / ("corner-basis-" + tag + "-triangles.csv");
  files.contour_groups = seed.contour_groups;
  std::vector<std::array<double, 3>> knots;
  std::vector<int> zero;
  std::vector<ConstructedCornerTraceBasis::Vertex> vertices;
  std::vector<std::array<int, 3>> triangles;
  if (rule_layout)
  {
    const auto basis =
        BuildCornerTraceBasis(seed.points, seed.contour_groups, seed.zero_trace_indices,
                              angle, convex, rule, connectivity);
    knots = basis.knots;
    for (int k = 0; k < static_cast<int>(knots.size()); k++)
    {
      if (basis.zero[k])
      {
        zero.push_back(k);
      }
    }
    vertices = basis.vertices;
    triangles = basis.triangles;
    files.trace_basis = {{"RingSize", rule.ring_size},
                         {"MetalInteriorKnots", rule.metal_interior_knots},
                         {"FreeKnots", rule.free_knots},
                         {"Fractions", rule.fractions}};
    if (connectivity_degrees)
    {
      files.trace_basis["ConnectivityAngleDegrees"] = *connectivity_degrees;
    }
  }
  else
  {
    // The lane-2 layout: the seed's fixed rings at every level; PEC = the knots on the
    // closed metal footprint (the sector 0 .. angle for a convex corner) at z = 0 and
    // z = metal_thickness.
    knots = seed.points;
    int offset = 0;
    for (const int size : seed.contour_groups)
    {
      const double z = knots[offset][2];
      if (std::abs(z) <= 1.0e-12 || std::abs(z - metal_thickness) <= 1.0e-12)
      {
        for (int i = 0; i < size; i++)
        {
          const auto &point = knots[offset + i];
          const double first = point[1];
          const double second = point[0] * std::sin(angle) - point[1] * std::cos(angle);
          const bool in_wedge = first >= -1.0e-12 && second >= -1.0e-12;
          if (convex ? in_wedge : !in_wedge)
          {
            zero.push_back(offset + i);
          }
        }
      }
      offset += size;
    }
    for (int k = 0; k < static_cast<int>(knots.size()); k++)
    {
      ConstructedCornerTraceBasis::Vertex vertex;
      vertex.point = knots[k];
      vertex.basis = k;
      vertices.push_back(vertex);
    }
    // The lane-2 connect_rings / cap fans (equal rings).
    const int ring_size = seed.contour_groups.front();
    const int ring_count = static_cast<int>(seed.contour_groups.size());
    const int outer = ring_count - 2;
    auto Connect = [&](int first, int second)
    {
      for (int i = 0; i < ring_size; i++)
      {
        const int next = (i + 1) % ring_size;
        triangles.push_back({first + i, first + next, second + next});
        triangles.push_back({first + i, second + next, second + i});
      }
    };
    for (int r = 0; r + 1 < outer; r++)
    {
      Connect(r * ring_size, (r + 1) * ring_size);
    }
    Connect((outer - 1) * ring_size, outer * ring_size);
    Connect((outer + 1) * ring_size, 0);
    for (int i = 1; i + 1 < ring_size; i++)
    {
      triangles.push_back(
          {outer * ring_size, outer * ring_size + i, outer * ring_size + i + 1});
      triangles.push_back({(outer + 1) * ring_size + i + 1, (outer + 1) * ring_size + i,
                           (outer + 1) * ring_size});
    }
  }
  const std::set<int> zero_set(zero.begin(), zero.end());
  for (const int index : zero)
  {
    files.zero_trace_indices.push_back(index + 1);
  }
  {
    std::ofstream output(files.points);
    output << std::setprecision(17) << "x,y,z\n";
    for (const auto &knot : knots)
    {
      output << knot[0] << "," << knot[1] << "," << knot[2] << "\n";
    }
  }
  {
    std::ofstream output(files.vertices);
    output << std::setprecision(17)
           << "vertex,x,y,z,basis,conductor,parent_a,parent_b,weight_a\n";
    for (std::size_t v = 0; v < vertices.size(); v++)
    {
      const auto &vertex = vertices[v];
      output << v + 1 << "," << vertex.point[0] << "," << vertex.point[1] << ","
             << vertex.point[2] << ",";
      if (vertex.basis >= 0)
      {
        output << vertex.basis + 1 << "," << (zero_set.count(vertex.basis) ? 1 : 0)
               << ",0,0,0\n";
      }
      else
      {
        output << "0,0," << vertex.parent_a + 1 << "," << vertex.parent_b + 1 << ","
               << vertex.weight_a << "\n";
      }
    }
  }
  {
    std::ofstream output(files.triangles);
    output << "triangle,vertex_i,vertex_j,vertex_k\n";
    for (std::size_t t = 0; t < triangles.size(); t++)
    {
      output << t + 1 << "," << triangles[t][0] + 1 << "," << triangles[t][1] + 1 << ","
             << triangles[t][2] + 1 << "\n";
    }
  }
  return files;
}

// Synthetic N x N response matrices (domain and one-interface surface, with the within-R
// column) of a unit-test corner coupon: diagonal `diagonal`, off-diagonal couplings
// decaying with the index distance; `bump` is added to the diagonal entry of basis index
// `bump_index` (0-based; none when negative).
void WriteCornerMatrices(const fs::path &domain_path, const fs::path &surface_path,
                         int size, double diagonal, double coupling_scale, double radius_m,
                         int bump_index = -1, double bump = 0.0)
{
  std::ofstream domain(domain_path);
  domain << "basis_i,basis_j,Q_ij (J)\n";
  std::ofstream surface(surface_path);
  surface << "interface,edge,R (m),basis_i,basis_j,Q_ij (J),Q_total_ij (J)\n";
  for (int i = 0; i < size; i++)
  {
    for (int j = 0; j < size; j++)
    {
      const double coupling = 1.0 / (1.0 + std::abs(i - j));
      const double value =
          (i == j ? diagonal + (i == bump_index ? bump : 0.0) : coupling_scale * coupling) *
          1.0e-12;
      if (j >= i)
      {
        domain << i + 1 << "," << j + 1 << "," << value << "\n";
        surface << "1,1," << radius_m << "," << i + 1 << "," << j + 1 << "," << value << ","
                << value << "\n";
      }
    }
  }
}

// A hexahedral box mesh whose metal island (cracked boundary attribute 9 on the plane
// y = 0.5) is an exact star-shaped polygon: the radial map of every concentric square of
// the (x, z) grid onto the polygon (its vertices must lie on grid rays so the outline is
// the exact polygon at every level), blended to the identity between the levels 2 and 3 so
// the PEC box walls stay on the bounding box.
std::unique_ptr<mfem::ParMesh>
MakePolygonIslandMesh(const std::vector<std::array<double, 2>> &polygon, double extent,
                      double h)
{
  const int n = static_cast<int>(std::lround(extent / h));
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(n, 4, n, mfem::Element::HEXAHEDRON, extent, 1.0, extent);
  const double c = 0.5 * extent;
  auto Level = [&](const double *point)
  { return std::max(std::abs(point[0] - c), std::abs(point[2] - c)); };
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_plane = true;
    double level_max = 0.0;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
      level_max = std::max(level_max, Level(point));
    }
    if (on_plane && level_max <= 1.0 + 1.0e-9)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
  }
  auto PolygonRadius = [&](double ux, double uz)
  {
    double r = mfem::infinity();
    for (std::size_t k = 0; k < polygon.size(); k++)
    {
      const auto &a = polygon[k], &b = polygon[(k + 1) % polygon.size()];
      const double nx = b[1] - a[1], nz = a[0] - b[0];  // outward normal of side a -> b
      const double denominator = nx * ux + nz * uz;
      if (denominator > 1.0e-14)
      {
        r = std::min(r, (nx * a[0] + nz * a[1]) / denominator);
      }
    }
    return r;
  };
  for (int vertex = 0; vertex < serial.GetNV(); vertex++)
  {
    double *point = serial.GetVertex(vertex);
    const double lx = point[0] - c, lz = point[2] - c;
    const double norm = std::hypot(lx, lz);
    const double level = std::max(std::abs(lx), std::abs(lz));
    if (norm > 1.0e-12 && level < 3.0 - 1.0e-9)
    {
      const double ux = lx / norm, uz = lz / norm;
      const double square = 1.0 / std::max(std::abs(ux), std::abs(uz));
      const double polygon_scale = PolygonRadius(ux, uz) / square;
      const double blend = level <= 2.0 ? 1.0 : (3.0 - level);
      const double scale = 1.0 + blend * (polygon_scale - 1.0);
      point[0] = c + scale * lx;
      point[2] = c + scale * lz;
    }
  }
  serial.FinalizeTopology();
  serial.Finalize();
  return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
}

}  // namespace

// The SurfaceResponseOperator cases (TEST_CASE_METHOD on test::SurfaceResponseFiles; every
// case writes the fixture files it reads and builds its own meshes and operators). The 2D
// cases run on 4 x 4 .. 10 x 4 triangle meshes, the 3D CPW cases on the cpw3d-surface-nc
// test mesh (one mesh read per boundary configuration), the island cases on synthetic
// hexahedral boxes. The quadratic (high-order) spatial cluster round trips are [Long].

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator explicit patches 2D",
                 "[surfaceresponseoperator][2d][patch][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json config = {
      {"Problem", {{"Type", "Electrostatic"}, {"Output", temp.temp_dir.string()}}},
      {"Model", {{"Mesh", "unused.msh"}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries",
       {{"Ground", {{"Attributes", {1, 3, 4}}}},
        {"Terminal", {{{"Index", 1}, {"Attributes", {2}}}}}}},
      {"Solver",
       {{"Order", 1},
        {"Electrostatic",
         {{"ResponseCorrection",
           {// The hand-placed form, a developer fixture (as before: CorrectionMode Both).
            {"Developer", true},
            {"CorrectionMode", "Both"},
            {"Models",
             {{{"Index", 1},
               {"FabricatedMatrix", fabricated_path.string()},
               {"ThinMatrix", thin_path.string()},
               {"FabricatedSurfaceMatrix", fabricated_surface_path.string()},
               {"ThinSurfaceMatrix", thin_surface_path.string()},
               {"BasisPoints", points_path.string()},
               {"Interfaces", {{{"Target", 4}, {"Coupon", 1}}}}}}},
            {"Patches",
             {{{"Model", 1},
               {"Origin", {0.87, 0.35, 0.0}},
               {"AxisU", {1.0, 0.0, 0.0}},
               {"AxisV", {0.0, 1.0, 0.0}},
               {"Reference", {0.0, 0.0, 0.0}}}}}}}}}}}};
  IoData iodata(config, false);

  mfem::Mesh serial_mesh =
      mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::TRIANGLE, false, 1.0, 1.0);
  while (serial_mesh.GetNE() < Mpi::Size(Mpi::World()))
  {
    serial_mesh.UniformRefinement();
  }

  auto parallel_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), serial_mesh);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(std::move(parallel_mesh)));

  LaplaceOperator laplace_op(iodata, meshes);
  auto prescribed_config = config;
  prescribed_config["Boundaries"] = {{"Ground", {{"Attributes", {1, 4}}}},
                                     {"PrescribedPotential",
                                      {{{"Index", 1},
                                        {"Attributes", {2}},
                                        {"TerminalAttributes", {3}},
                                        {"DataFile", zero_trace_path.string()}}}}};
  prescribed_config["Solver"]["Electrostatic"] = json::object();
  IoData prescribed_iodata(prescribed_config, false);
  LaplaceOperator prescribed_laplace(prescribed_iodata, meshes);
  auto prescribed_stiffness = prescribed_laplace.GetStiffnessMatrix();
  Vector prescribed_excitation, prescribed_rhs;
  prescribed_laplace.GetExcitationVector(1, *prescribed_stiffness, prescribed_excitation,
                                         prescribed_rhs);
  double prescribed_max = prescribed_excitation.Normlinf();
  Mpi::GlobalMax(1, &prescribed_max, Mpi::World());
  CHECK_THAT(
      prescribed_max,
      WithinRel(1.0 / prescribed_iodata.units.GetScaleFactor<Units::ValueType::VOLTAGE>(),
                1.0e-12));

  // A trace surface and conductor surface can share boundary dofs. The lift for one
  // combined prescribed-potential source must equal the sum of independently generated
  // trace and conductor-state lifts; response matrices rely on this exact superposition.
  auto split_source_config = prescribed_config;
  split_source_config["Boundaries"] = {
      {"Ground", {{"Attributes", {1, 4}}}},
      {"PrescribedPotential",
       {{{"Index", 1},
         {"Attributes", {2}},
         {"DataFile", shared_boundary_trace_path.string()}},
        {{"Index", 2},
         {"Attributes", {2}},
         {"TerminalAttributes", {3}},
         {"DataFile", zero_trace_path.string()}}}}};
  IoData split_source_iodata(split_source_config, false);
  LaplaceOperator split_source_laplace(split_source_iodata, meshes);
  auto split_source_stiffness = split_source_laplace.GetStiffnessMatrix();
  Vector trace_excitation, trace_rhs, conductor_excitation, conductor_rhs;
  split_source_laplace.GetExcitationVector(1, *split_source_stiffness, trace_excitation,
                                           trace_rhs);
  split_source_laplace.GetExcitationVector(2, *split_source_stiffness, conductor_excitation,
                                           conductor_rhs);

  auto combined_source_config = prescribed_config;
  combined_source_config["Boundaries"] = {
      {"Ground", {{"Attributes", {1, 4}}}},
      {"PrescribedPotential",
       {{{"Index", 1},
         {"Attributes", {2}},
         {"TerminalAttributes", {3}},
         {"DataFile", shared_boundary_trace_path.string()}}}}};
  IoData combined_source_iodata(combined_source_config, false);
  LaplaceOperator combined_source_laplace(combined_source_iodata, meshes);
  auto combined_source_stiffness = combined_source_laplace.GetStiffnessMatrix();
  Vector combined_excitation, combined_rhs;
  combined_source_laplace.GetExcitationVector(1, *combined_source_stiffness,
                                              combined_excitation, combined_rhs);
  trace_excitation += conductor_excitation;
  trace_excitation -= combined_excitation;
  trace_rhs += conductor_rhs;
  trace_rhs -= combined_rhs;
  CHECK(linalg::Norml2(Mpi::World(), trace_excitation) == 0.0);
  CHECK(linalg::Norml2(Mpi::World(), trace_rhs) == 0.0);

  SurfaceResponseOperator response(iodata, laplace_op);
  REQUIRE(response.GetBasisSize() == 4);
  REQUIRE(response.GetPatchCount() == 1);
  REQUIRE(response.HasSurfaceResponse());
  auto compact_config = config;
  auto &compact_model =
      compact_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Models"][0];
  compact_model["FabricatedSurfaceMatrix"] = compact_fabricated_surface_path.string();
  compact_model["ThinSurfaceMatrix"] = compact_thin_surface_path.string();
  IoData compact_iodata(compact_config, false);
  LaplaceOperator compact_laplace_op(compact_iodata, meshes);
  SurfaceResponseOperator compact_response(compact_iodata, compact_laplace_op);

  const int size = laplace_op.GetH1Space().GetTrueVSize();
  Vector x(size), y(size), Cx, Cy, Ctx, compact_Cx;
  for (int i = 0; i < size; i++)
  {
    x(i) = 0.17 + 0.03 * (i + 1) * (Mpi::Rank(Mpi::World()) + 1);
    y(i) = -0.11 + 0.02 * (i + 2) * (Mpi::Rank(Mpi::World()) + 2);
  }
  response.Mult(x, Cx);
  response.Mult(y, Cy);
  response.MultTranspose(x, Ctx);
  compact_response.Mult(x, compact_Cx);

  double lhs = x * Cy;
  double rhs = Cx * y;
  double norm = Cx * Cx;
  Mpi::GlobalSum(1, &lhs, Mpi::World());
  Mpi::GlobalSum(1, &rhs, Mpi::World());
  Mpi::GlobalSum(1, &norm, Mpi::World());
  CHECK_THAT(lhs, WithinRel(rhs, 1.0e-12));
  CHECK(norm > 0.0);

  Ctx -= Cx;
  double transpose_error = Ctx * Ctx;
  Mpi::GlobalSum(1, &transpose_error, Mpi::World());
  CHECK(transpose_error == 0.0);
  compact_Cx -= Cx;
  double compact_error = compact_Cx * compact_Cx;
  Mpi::GlobalSum(1, &compact_error, Mpi::World());
  CHECK(compact_error == 0.0);

  Vector essential_values;
  Cx.GetSubVector(laplace_op.GetDbcTDofList(), essential_values);
  CHECK(essential_values.Normlinf() == 0.0);

  Vector prescribed(size), eliminated_rhs(size);
  prescribed = 0.0;
  const auto &essential = laplace_op.GetDbcTDofList();
  for (int i = 0; i < essential.Size(); i++)
  {
    prescribed(essential[i]) = 0.2 + 0.01 * (i + 1);
  }
  eliminated_rhs = 0.0;
  response.EliminateRHS(prescribed, eliminated_rhs);
  eliminated_rhs.GetSubVector(essential, essential_values);
  CHECK(essential_values.Normlinf() == 0.0);
  double rhs_norm = eliminated_rhs * eliminated_rhs;
  Mpi::GlobalSum(1, &rhs_norm, Mpi::World());
  CHECK(rhs_norm > 0.0);

  const auto energy = response.GetEnergyCorrection(x);
  REQUIRE(energy.interfaces.size() == 1);
  CHECK_THAT(energy.interfaces.at(4), WithinRel(energy.domain, 1.0e-12));
  const auto fabricated_energy = response.GetFabricatedSurfaceEnergy(x);
  REQUIRE(fabricated_energy.size() == 1);
  CHECK(fabricated_energy.at(4) > energy.interfaces.at(4));
  const auto compact_fabricated_energy = compact_response.GetFabricatedSurfaceEnergy(x);
  CHECK_THAT(compact_fabricated_energy.at(4), WithinRel(fabricated_energy.at(4), 1.0e-12));
  const auto local_electrostatic_response = response.GetElectrostaticResponse(x);
  CHECK_THAT(local_electrostatic_response.domain_correction,
             WithinRel(energy.domain, 1.0e-12));

  // The patch's domain weight (decision 553: a ForeignExcludedEdge cell keeps its surface
  // matrices and drops its domain correction): with domain_weight 0 the operator, the
  // domain correction and the fixed-trace defect vanish while every surface energy equals
  // the unit-weight patch's. Fails on the code before decision 553 (no such field).
  {
    IoData domain_weight_iodata(config, false);
    domain_weight_iodata.solver.electrostatic.response_correction->patches[0]
        .domain_weight = 0.0;
    SurfaceResponseOperator domain_weight_response(domain_weight_iodata, laplace_op);
    REQUIRE(domain_weight_response.GetPatchCount() == 1);
    Vector dropped_Cx;
    domain_weight_response.Mult(x, dropped_Cx);
    double dropped_norm = dropped_Cx * dropped_Cx;
    Mpi::GlobalSum(1, &dropped_norm, Mpi::World());
    CHECK(dropped_norm == 0.0);
    const auto dropped_energy = domain_weight_response.GetEnergyCorrection(x);
    CHECK(dropped_energy.domain == 0.0);
    CHECK_THAT(dropped_energy.interfaces.at(4),
               WithinRel(energy.interfaces.at(4), 1.0e-12));
    CHECK_THAT(domain_weight_response.GetFabricatedSurfaceEnergy(x).at(4),
               WithinRel(fabricated_energy.at(4), 1.0e-12));
    const auto dropped_response = domain_weight_response.GetElectrostaticResponse(x, true);
    CHECK(dropped_response.domain_correction == 0.0);
    CHECK(dropped_response.domain_correction_fixed_flux == 0.0);
    CHECK_THAT(
        dropped_response.fabricated_surface_energy.at(4),
        WithinRel(local_electrostatic_response.fabricated_surface_energy.at(4), 1.0e-12));
    Vector dropped_Dx;
    domain_weight_response.FixedTraceDomainDefectMult(x, dropped_Dx);
    double dropped_defect = dropped_Dx * dropped_Dx;
    Mpi::GlobalSum(1, &dropped_defect, Mpi::World());
    CHECK(dropped_defect == 0.0);
  }

  // The fixed-trace domain defect as a bilinear form (the corrected capacitance,
  // PostprocessCorrectedTerminals): on full vectors (x carries essential values), its
  // quadratic form is twice the fixed-trace domain correction, it is symmetric, its
  // off-diagonal value is the polarization of the quadratic form, and with the essential
  // rows zeroed it is the correction EliminateRHS subtracts (the same apply path).
  {
    Vector Dx, Dy;
    response.FixedTraceDomainDefectMult(x, Dx);
    response.FixedTraceDomainDefectMult(y, Dy);
    const double xDx = linalg::Dot<Vector>(Mpi::World(), x, Dx);
    const double yDy = linalg::Dot<Vector>(Mpi::World(), y, Dy);
    const double xDy = linalg::Dot<Vector>(Mpi::World(), x, Dy);
    const double yDx = linalg::Dot<Vector>(Mpi::World(), y, Dx);
    const auto response_y = response.GetElectrostaticResponse(y);
    CHECK(xDx != 0.0);
    CHECK_THAT(0.5 * xDx,
               WithinRel(local_electrostatic_response.domain_correction, 1.0e-12));
    CHECK_THAT(0.5 * yDy, WithinRel(response_y.domain_correction, 1.0e-12));
    CHECK(xDy != 0.0);
    CHECK_THAT(xDy, WithinRel(yDx, 1.0e-12));
    Vector sum(x);
    sum += y;
    const double polarization = response.GetElectrostaticResponse(sum).domain_correction -
                                local_electrostatic_response.domain_correction -
                                response_y.domain_correction;
    CHECK_THAT(xDy, WithinRel(polarization, 1.0e-9));
    Vector eliminated(size);
    eliminated = 0.0;
    response.EliminateRHS(x, eliminated);
    eliminated += Dx;
    eliminated.SetSubVector(laplace_op.GetDbcTDofList(), 0.0);
    double eliminated_error = eliminated * eliminated;
    Mpi::GlobalSum(1, &eliminated_error, Mpi::World());
    CHECK(eliminated_error == 0.0);
    // The masked operator drops the essential part of the trace: it is not the form.
    Dx.GetSubVector(laplace_op.GetDbcTDofList(), essential_values);
    double essential_norm = essential_values.Size() > 0 ? essential_values.Normlinf() : 0.0;
    Mpi::GlobalMax(1, &essential_norm, Mpi::World());
    CHECK(essential_norm > 0.0);
  }
  CHECK_THAT(local_electrostatic_response.fabricated_surface_energy.at(4),
             WithinRel(fabricated_energy.at(4), 1.0e-12));
  CHECK(std::isfinite(local_electrostatic_response.domain_correction_fixed_flux));
  CHECK(local_electrostatic_response.fabricated_surface_energy_fixed_flux.at(4) > 0.0);
  CHECK(local_electrostatic_response.maximum_trace_closure_spread > 0.0);
  // One patch and one mapped interface have no averaging: the response-weighted local
  // spread is exactly the interface aggregate, and all response weight either passes or
  // fails the local 5% limit.
  CHECK_THAT(local_electrostatic_response.response_weighted_trace_closure_spread,
             WithinRel(local_electrostatic_response.maximum_trace_closure_spread, 1.0e-12));
  CHECK_THAT(local_electrostatic_response.trace_closure_response_failure_fraction,
             WithinAbs(local_electrostatic_response.maximum_trace_closure_spread > 0.05
                           ? 1.0
                           : 0.0,
                       1.0e-12));
  CHECK(local_electrostatic_response.confident ==
        (local_electrostatic_response.maximum_trace_closure_spread <= 0.05));
  REQUIRE(local_electrostatic_response.model_contributions.size() == 1);
  const auto &model_contribution = local_electrostatic_response.model_contributions.front();
  CHECK(model_contribution.model == 1);
  CHECK_THAT(model_contribution.patch_count, WithinAbs(1.0, 1.0e-12));
  CHECK_THAT(model_contribution.domain_correction,
             WithinRel(local_electrostatic_response.domain_correction, 1.0e-12));
  CHECK_THAT(
      model_contribution.fabricated_surface_energy.at(4),
      WithinRel(local_electrostatic_response.fabricated_surface_energy.at(4), 1.0e-12));
  const auto statistics = response.GetStatistics();
  REQUIRE(statistics["ModelCatalog"].size() == 1);
  CHECK(statistics["ModelCatalog"][0]["Name"] == "model-1");
  CHECK(statistics["ModelCatalog"][0]["Topology"] == "Explicit");
  CHECK(statistics["ModelCatalog"][0]["PatchCount"] == 1);

  auto separated_config = config;
  separated_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Patches"].push_back(
      {{"Model", 1},
       {"Origin", {0.35, 0.70, 0.0}},
       {"AxisU", {1.0, 0.0, 0.0}},
       {"AxisV", {0.0, 1.0, 0.0}},
       {"Reference", {0.0, 0.0, 0.0}}});
  IoData separated_iodata(separated_config, false);
  SurfaceResponseOperator separated_response(separated_iodata, laplace_op);
  CHECK(separated_response.GetPatchCount() == 2);
  CHECK(separated_response.GetBasisSize() == 8);

  auto overlapping_config = config;
  overlapping_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Patches"].push_back(
      {{"Model", 1},
       {"Origin", {0.90, 0.35, 0.0}},
       {"AxisU", {1.0, 0.0, 0.0}},
       {"AxisV", {0.0, 1.0, 0.0}},
       {"Reference", {0.0, 0.0, 0.0}}});
  IoData overlapping_iodata(overlapping_config, false);
  CHECK_THROWS_WITH(SurfaceResponseOperator(overlapping_iodata, laplace_op),
                    Catch::Matchers::ContainsSubstring("coupled multi-edge coupon model"));

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator automatic 2D library",
                 "[surfaceresponseoperator][2d][automatic][cache][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json automatic_config = AutomaticConfig2D();
  IoData automatic_iodata(automatic_config, false);
  automatic_iodata.boundaries.cracked_attributes.insert(9);
  automatic_iodata.boundaries.cracked_attributes.insert(10);

  mfem::Mesh automatic_serial = MakeAutomatic2DMesh();
  auto automatic_parallel = std::make_unique<mfem::ParMesh>(Mpi::World(), automatic_serial);
  std::vector<std::unique_ptr<Mesh>> automatic_meshes;
  automatic_meshes.push_back(std::make_unique<Mesh>(std::move(automatic_parallel)));
  LaplaceOperator automatic_laplace(automatic_iodata, automatic_meshes);
  std::shared_ptr<const SurfaceResponseGeometry> automatic_geometry;
  SurfaceResponseOperator automatic_response(automatic_iodata, automatic_laplace,
                                             &automatic_geometry);
  REQUIRE(automatic_geometry);
  CHECK(automatic_response.GetPatchCount() == 2);
  CHECK(automatic_response.GetBasisSize() == 8);
  CHECK(automatic_response.HasSurfaceResponse());
  SurfaceResponseOperator cached_automatic_response(automatic_iodata, automatic_laplace,
                                                    &automatic_geometry);
  CHECK(cached_automatic_response.GetPatchCount() == automatic_response.GetPatchCount());
  CHECK(cached_automatic_response.GetBasisSize() == automatic_response.GetBasisSize());
  CHECK(cached_automatic_response.HasSurfaceResponse());
  const auto response_statistics = automatic_response.GetStatistics();
  const auto cached_response_statistics = cached_automatic_response.GetStatistics();
  CHECK(response_statistics["Version"] == 1);
  CHECK(response_statistics["Correction"]["Models"] == 1);
  CHECK(response_statistics["Correction"]["Patches"] == 2);
  CHECK(response_statistics["Correction"]["TraceCoefficients"] == 8);
  CHECK(response_statistics["Interpolation"]["PointQueries"]["Total"] ==
        response_statistics["Interpolation"]["StencilRows"]["Total"]);
  CHECK(response_statistics["Interpolation"]["StencilNonzeros"]["Total"] > 0);
  CHECK(response_statistics["Communication"]["PointSendItems"]["Total"] ==
        response_statistics["Communication"]["PointReceiveItems"]["Total"]);
  CHECK(cached_response_statistics["Geometry"] == response_statistics["Geometry"]);
  CHECK(cached_response_statistics["Matching"] == response_statistics["Matching"]);

  const auto requirements_path = temp.temp_dir / "surface-response-requirements.json";
  WriteSurfaceResponseRequirements(automatic_iodata, *automatic_meshes.back(),
                                   requirements_path.string());
  std::ifstream requirements_input(requirements_path);
  REQUIRE(requirements_input);
  const json requirements = json::parse(requirements_input);
  CHECK(requirements["Version"] == 1);
  CHECK(requirements["Complete"]);
  CHECK(requirements["MeshDimension"] == 2);
  CHECK_FALSE(requirements["Maxwell"]);
  CHECK(requirements["Summary"]["Counts"]["Exact"] == 2);
  CHECK(requirements["Summary"]["Counts"]["Missing"] == 0);
  REQUIRE(requirements.contains("Statistics"));
  CHECK(requirements["Statistics"]["Version"] == 1);
  CHECK(requirements["Statistics"]["Geometry"]["TargetGroups"] == 1);
  CHECK(requirements["Statistics"]["Geometry"]["EdgeSites2D"] == 2);
  REQUIRE(requirements["Requirements"].size() == 1);
  CHECK(requirements["Requirements"][0]["Topology"] == "IsolatedEdge");
  CHECK(requirements["Requirements"][0]["Status"] == "Exact");
  CHECK(requirements["Requirements"][0]["Count"] == 2);
  CHECK(requirements["Requirements"][0]["Interfaces"][0]["Target"] == 4);
  CHECK(requirements["Requirements"][0]["BoundaryCondition"] == json({{"Type", "PEC"}}));

  std::ifstream empty_library_input(library_path);
  REQUIRE(empty_library_input);
  auto empty_library = json::parse(empty_library_input);
  empty_library["Name"] = "unit-test-empty-process";
  empty_library["Models"] = json::array();
  const auto empty_library_path = temp.temp_dir / "surface-process-empty.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream empty_library_output(empty_library_path);
    empty_library_output << empty_library.dump(2) << "\n";
    empty_library_output.close();
  }
  Mpi::Barrier(Mpi::World());
  auto empty_library_config = automatic_config;
  empty_library_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      empty_library_path.string();
  IoData empty_library_iodata(empty_library_config, false);
  empty_library_iodata.boundaries.cracked_attributes.insert(9);
  empty_library_iodata.boundaries.cracked_attributes.insert(10);
  const auto empty_requirements_path =
      temp.temp_dir / "surface-response-requirements-empty.json";
  WriteSurfaceResponseRequirements(empty_library_iodata, *automatic_meshes.back(),
                                   empty_requirements_path.string());
  std::ifstream empty_requirements_input(empty_requirements_path);
  REQUIRE(empty_requirements_input);
  const json empty_requirements = json::parse(empty_requirements_input);
  CHECK_FALSE(empty_requirements["Complete"]);
  CHECK(empty_requirements["Summary"]["Counts"]["Exact"] == 0);
  CHECK(empty_requirements["Summary"]["Counts"]["Missing"] == 2);
  REQUIRE(empty_requirements["Requirements"].size() == 1);
  CHECK(empty_requirements["Requirements"][0]["Topology"] == "IsolatedEdge");
  CHECK(empty_requirements["Requirements"][0]["Status"] == "Missing");
  CHECK(empty_requirements["Requirements"][0]["Count"] == 2);
  CHECK_THROWS(SurfaceResponseOperator(empty_library_iodata, automatic_laplace));

  auto thickness_mismatch_config = automatic_config;
  thickness_mismatch_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Thickness"] =
      0.003;
  IoData thickness_mismatch_iodata(thickness_mismatch_config, false);
  thickness_mismatch_iodata.boundaries.cracked_attributes.insert(9);
  thickness_mismatch_iodata.boundaries.cracked_attributes.insert(10);
  // The layer rows are checked at load, before the mesh (CheckResponseLibraryAtLoad; lane
  // v1loadcheck): +50 % in the thickness is beyond the rule, so the run stops there.
  CHECK_THROWS_WITH(
      CheckResponseLibraryAtLoad(thickness_mismatch_iodata, Mpi::World(), false),
      Catch::Matchers::ContainsSubstring("library check at load stops the run"));

  auto permittivity_mismatch_config = automatic_config;
  permittivity_mismatch_config["Boundaries"]["Postprocessing"]["Dielectric"][0]
                              ["Permittivity"] = 4.1;
  IoData permittivity_mismatch_iodata(permittivity_mismatch_config, false);
  permittivity_mismatch_iodata.boundaries.cracked_attributes.insert(9);
  permittivity_mismatch_iodata.boundaries.cracked_attributes.insert(10);
  CHECK_THROWS_WITH(
      CheckResponseLibraryAtLoad(permittivity_mismatch_iodata, Mpi::World(), false),
      Catch::Matchers::ContainsSubstring("library check at load stops the run"));
  // Built directly (no check at load), the operator no longer refuses a layer mismatch:
  // the check runs once, before the mesh.
  CHECK_NOTHROW(SurfaceResponseOperator(permittivity_mismatch_iodata, automatic_laplace));

  auto missing_layer_config = automatic_config;
  missing_layer_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      missing_layer_library_path.string();
  IoData missing_layer_iodata(missing_layer_config, false);
  missing_layer_iodata.boundaries.cracked_attributes.insert(9);
  missing_layer_iodata.boundaries.cracked_attributes.insert(10);
  CHECK_THROWS_WITH(
      SurfaceResponseOperator(missing_layer_iodata, automatic_laplace),
      Catch::Matchers::ContainsSubstring(
          "has a SA surface response but no matching Fabrication.InterfaceLayers entry"));

  auto legacy_config = automatic_config;
  legacy_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      legacy_library_path.string();
  IoData legacy_iodata(legacy_config, false);
  legacy_iodata.boundaries.cracked_attributes.insert(9);
  legacy_iodata.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator legacy_response(legacy_iodata, automatic_laplace);
  CHECK(legacy_response.GetPatchCount() == automatic_response.GetPatchCount());

  json exact_pair_config_2d = ExactPairConfig2D();
  IoData exact_pair_iodata_2d(exact_pair_config_2d, false);
  exact_pair_iodata_2d.boundaries.cracked_attributes.insert(9);
  exact_pair_iodata_2d.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator exact_pair_response_2d(exact_pair_iodata_2d, automatic_laplace);
  CHECK(exact_pair_response_2d.GetPatchCount() == 1);
  CHECK(exact_pair_response_2d.GetBasisSize() == 4);

  auto interpolated_pair_config_2d = exact_pair_config_2d;
  interpolated_pair_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      interpolated_pair_library_2d_path.string();
  IoData interpolated_pair_iodata_2d(interpolated_pair_config_2d, false);
  interpolated_pair_iodata_2d.boundaries.cracked_attributes.insert(9);
  interpolated_pair_iodata_2d.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator interpolated_pair_response_2d(interpolated_pair_iodata_2d,
                                                        automatic_laplace);
  CHECK(interpolated_pair_response_2d.GetPatchCount() == 2);
  CHECK(interpolated_pair_response_2d.GetBasisSize() == 8);
  CHECK_THAT(interpolated_pair_response_2d.GetPatchWeight(),
             WithinRel(exact_pair_response_2d.GetPatchWeight(), 1.0e-12));

  Vector pair_probe(automatic_laplace.GetH1Space().GetTrueVSize());
  for (int i = 0; i < pair_probe.Size(); i++)
  {
    pair_probe(i) = std::sin(0.11 * (i + 1 + Mpi::Rank(Mpi::World())));
  }
  Vector exact_pair_correction, interpolated_pair_correction;
  exact_pair_response_2d.Mult(pair_probe, exact_pair_correction);
  interpolated_pair_response_2d.Mult(pair_probe, interpolated_pair_correction);
  interpolated_pair_correction.Add(-1.0, exact_pair_correction);
  CHECK(linalg::Norml2(Mpi::World(), interpolated_pair_correction) <=
        1.0e-12 * std::max(linalg::Norml2(Mpi::World(), exact_pair_correction), 1.0e-300));

  auto invalid_depth_config = automatic_config;
  invalid_depth_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      invalid_library_path.string();
  IoData invalid_depth_iodata(invalid_depth_config, false);
  invalid_depth_iodata.boundaries.cracked_attributes.insert(9);
  invalid_depth_iodata.boundaries.cracked_attributes.insert(10);
  CHECK_THROWS_WITH(SurfaceResponseOperator(invalid_depth_iodata, automatic_laplace),
                    Catch::Matchers::ContainsSubstring(
                        "Fabrication-process response-model CouponDepth must be positive"));

  auto disconnected_cluster_config = automatic_config;
  disconnected_cluster_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      disconnected_cluster_library_3d_path.string();
  IoData disconnected_cluster_iodata(disconnected_cluster_config, false);
  disconnected_cluster_iodata.boundaries.cracked_attributes.insert(9);
  disconnected_cluster_iodata.boundaries.cracked_attributes.insert(10);
  CHECK_THROWS_WITH(SurfaceResponseOperator(disconnected_cluster_iodata, automatic_laplace),
                    Catch::Matchers::ContainsSubstring(
                        "OpenContourPaths must connect every conductor reference"));

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator boundary-mode 2D",
                 "[surfaceresponseoperator][2d][boundarymode][impedance][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json automatic_config = AutomaticConfig2D();
  IoData automatic_iodata(automatic_config, false);
  automatic_iodata.boundaries.cracked_attributes.insert(9);
  automatic_iodata.boundaries.cracked_attributes.insert(10);
  mfem::Mesh automatic_serial = MakeAutomatic2DMesh();
  auto automatic_parallel = std::make_unique<mfem::ParMesh>(Mpi::World(), automatic_serial);
  std::vector<std::unique_ptr<Mesh>> automatic_meshes;
  automatic_meshes.push_back(std::make_unique<Mesh>(std::move(automatic_parallel)));
  LaplaceOperator automatic_laplace(automatic_iodata, automatic_meshes);
  SurfaceResponseOperator automatic_response(automatic_iodata, automatic_laplace);

  json boundary_mode_config = BoundaryModeConfig2D();
  IoData boundary_mode_iodata(boundary_mode_config, false);
  boundary_mode_iodata.boundaries.cracked_attributes.insert(9);
  boundary_mode_iodata.boundaries.cracked_attributes.insert(10);
  MaterialOperator boundary_mode_material(boundary_mode_iodata, *automatic_meshes.back());
  BoundaryModeOperator boundary_mode_op(boundary_mode_iodata, automatic_meshes,
                                        boundary_mode_material);
  SurfaceResponseOperator boundary_mode_response(boundary_mode_iodata, boundary_mode_op);
  CHECK(boundary_mode_response.GetPatchCount() == automatic_response.GetPatchCount());
  CHECK(boundary_mode_response.GetBasisSize() == automatic_response.GetBasisSize());
  CHECK(boundary_mode_response.HasSurfaceResponse());
  CHECK(boundary_mode_response.GetTargetInterfaces() == std::set<int>{4});

  GridFunction boundary_mode_field(boundary_mode_op.GetNDSpace(), true);
  mfem::Vector boundary_mode_field_value(2);
  boundary_mode_field_value[0] = 0.7;
  boundary_mode_field_value[1] = -0.4;
  mfem::VectorConstantCoefficient boundary_mode_field_coefficient(
      boundary_mode_field_value);
  boundary_mode_field.Real().ProjectCoefficient(boundary_mode_field_coefficient);
  boundary_mode_field.Imag() = 0.0;
  const auto boundary_mode_result =
      boundary_mode_response.GetMaxwellResponse(boundary_mode_field, 0.0);
  CHECK(boundary_mode_result.fabricated_surface_energy.at(4) > 0.0);
  CHECK(boundary_mode_result.fabricated_surface_energy_fixed_flux.at(4) > 0.0);
  CHECK(boundary_mode_result.loop_residual < 1.0e-10);
  CHECK_THAT(boundary_mode_result.matched_length_fraction, WithinAbs(1.0, 1.0e-12));
  // PatchEnergy is a three-dimensional export (decision 934; DESIGN B.2 "the 2D paths keep
  // the refusal"): the configuration refuses it under BoundaryMode (IoData), and the
  // Maxwell operator itself refuses it on a two-dimensional mesh, tested here with the flag
  // set on the built IoData (past the configuration check).
  {
    auto patch_energy_iodata = boundary_mode_iodata;
    patch_energy_iodata.solver.surface_response_correction->patch_energy = true;
    CHECK_THROWS_WITH(SurfaceResponseOperator(patch_energy_iodata, boundary_mode_op),
                      ContainsSubstring("three-dimensional export"));
  }
  // OI-MX-LOOPGATE on a two-dimensional mesh (decision 962): a circulating field (a
  // rotation about the sheet's left end (0.25, 0.5): every closed ring carries a loop EMF
  // and the ring around that end is almost purely circulating) gets the least-squares lift
  // and reports its circulating share, but there are no raw claims to put a remainder back
  // with, so rho_p = 0 for every patch: no remainder record, no fallback (the share is
  // above the fallback bound), the fabricated energies added, and the diagnostics say so.
  {
    GridFunction circulating_field(boundary_mode_op.GetNDSpace(), true);
    mfem::VectorFunctionCoefficient circulating_coefficient(
        2,
        [](const mfem::Vector &x, mfem::Vector &E)
        {
          E.SetSize(2);
          E[0] = -0.5 * (x[1] - 0.5);
          E[1] = 0.5 * (x[0] - 0.25);
        });
    circulating_field.Real().ProjectCoefficient(circulating_coefficient);
    circulating_field.Imag() = 0.0;
    const auto circulating_result =
        boundary_mode_response.GetMaxwellResponse(circulating_field, 0.0);
    CHECK(circulating_result.loop_residual > 0.05);
    CHECK(circulating_result.maximum_loop_fit_share >
          SurfaceResponseOperator::kLoopFitFallbackShare);
    CHECK(circulating_result.loop_remainders.empty());
    CHECK(circulating_result.loop_remainder_patch_count == 0);
    CHECK(circulating_result.loop_fallback_patch_count == 0);
    CHECK(circulating_result.loop_fallback_domain_correction == 0.0);
    CHECK(circulating_result.fabricated_surface_energy.at(4) > 0.0);
    CHECK(
        boundary_mode_response.GetLoopRemainderPortions(circulating_result.loop_remainders)
            .rows.empty());
    const auto loop_fit_diagnostics =
        boundary_mode_response.GetStatistics()["Diagnostics"]["LoopFit"];
    CHECK(loop_fit_diagnostics["RemainderMeasured"] == false);
    CHECK(loop_fit_diagnostics["Cycles"].get<long long int>() > 0);
  }

  // Finite-impedance boundary-mode edges use the local metal surface as their voltage
  // reference. For a conservative field normal to the sheet this is gauge-equivalent to
  // the PEC reference displaced into the metal.
  auto impedance_boundary_mode_config = boundary_mode_config;
  impedance_boundary_mode_config["Boundaries"].erase("PEC");
  impedance_boundary_mode_config["Boundaries"]["Impedance"] = {
      {{"Attributes", {9, 10}}, {"Ls", 1.0e-13}}};
  impedance_boundary_mode_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      impedance_library_path.string();
  IoData impedance_boundary_mode_iodata(impedance_boundary_mode_config, false);
  impedance_boundary_mode_iodata.boundaries.cracked_attributes.insert(9);
  impedance_boundary_mode_iodata.boundaries.cracked_attributes.insert(10);
  MaterialOperator impedance_boundary_mode_material(impedance_boundary_mode_iodata,
                                                    *automatic_meshes.back());
  BoundaryModeOperator impedance_boundary_mode_op(
      impedance_boundary_mode_iodata, automatic_meshes, impedance_boundary_mode_material);
  SurfaceResponseOperator impedance_boundary_mode_response(impedance_boundary_mode_iodata,
                                                           impedance_boundary_mode_op);
  CHECK(impedance_boundary_mode_response.GetPatchCount() ==
        boundary_mode_response.GetPatchCount());
  GridFunction boundary_mode_normal_field(boundary_mode_op.GetNDSpace(), true);
  mfem::Vector boundary_mode_normal_value(2);
  boundary_mode_normal_value[0] = 0.0;
  boundary_mode_normal_value[1] = -1.0;
  mfem::VectorConstantCoefficient boundary_mode_normal_coefficient(
      boundary_mode_normal_value);
  boundary_mode_normal_field.Real().ProjectCoefficient(boundary_mode_normal_coefficient);
  boundary_mode_normal_field.Imag() = 0.0;
  GridFunction impedance_boundary_mode_normal_field(impedance_boundary_mode_op.GetNDSpace(),
                                                    true);
  impedance_boundary_mode_normal_field.Real().ProjectCoefficient(
      boundary_mode_normal_coefficient);
  impedance_boundary_mode_normal_field.Imag() = 0.0;
  const auto boundary_mode_normal_result =
      boundary_mode_response.GetMaxwellResponse(boundary_mode_normal_field, 0.0);
  const auto impedance_boundary_mode_result =
      impedance_boundary_mode_response.GetMaxwellResponse(
          impedance_boundary_mode_normal_field, 0.0);
  CHECK_THAT(impedance_boundary_mode_result.domain_correction,
             WithinRel(boundary_mode_normal_result.domain_correction, 1.0e-10));
  CHECK_THAT(
      impedance_boundary_mode_result.fabricated_surface_energy.at(4),
      WithinRel(boundary_mode_normal_result.fabricated_surface_energy.at(4), 1.0e-10));
  CHECK(impedance_boundary_mode_result.loop_residual < 1.0e-10);
  CHECK(impedance_boundary_mode_result.boundary_law_verified);

  auto nondimensionalized_impedance_config = impedance_boundary_mode_config;
  nondimensionalized_impedance_config["Model"]["L0"] = 1.0e-6;
  nondimensionalized_impedance_config["Model"]["Lc"] = 1.0;
  IoData nondimensionalized_impedance_iodata(nondimensionalized_impedance_config, false);
  nondimensionalized_impedance_iodata.boundaries.cracked_attributes.insert(9);
  nondimensionalized_impedance_iodata.boundaries.cracked_attributes.insert(10);
  auto nondimensionalized_serial = std::make_unique<mfem::Mesh>(automatic_serial);
  nondimensionalized_impedance_iodata.NondimensionalizeInputs(nondimensionalized_serial);
  auto nondimensionalized_parallel =
      std::make_unique<mfem::ParMesh>(Mpi::World(), *nondimensionalized_serial);
  std::vector<std::unique_ptr<Mesh>> nondimensionalized_meshes;
  nondimensionalized_meshes.push_back(
      std::make_unique<Mesh>(std::move(nondimensionalized_parallel)));
  MaterialOperator nondimensionalized_impedance_material(
      nondimensionalized_impedance_iodata, *nondimensionalized_meshes.back());
  BoundaryModeOperator nondimensionalized_impedance_op(
      nondimensionalized_impedance_iodata, nondimensionalized_meshes,
      nondimensionalized_impedance_material);
  SurfaceResponseOperator nondimensionalized_impedance_response(
      nondimensionalized_impedance_iodata, nondimensionalized_impedance_op);
  GridFunction nondimensionalized_impedance_field(
      nondimensionalized_impedance_op.GetNDSpace(), true);
  nondimensionalized_impedance_field.Real().ProjectCoefficient(
      boundary_mode_normal_coefficient);
  nondimensionalized_impedance_field.Imag() = 0.0;
  const auto nondimensionalized_impedance_result =
      nondimensionalized_impedance_response.GetMaxwellResponse(
          nondimensionalized_impedance_field, 0.0);
  CHECK(nondimensionalized_impedance_result.boundary_law_verified);
  CHECK(nondimensionalized_impedance_result.loop_residual < 1.0e-10);

  const auto impedance_requirements_path =
      temp.temp_dir / "surface-response-requirements-impedance.json";
  WriteSurfaceResponseRequirements(nondimensionalized_impedance_iodata,
                                   *nondimensionalized_meshes.back(),
                                   impedance_requirements_path.string());
  std::ifstream impedance_requirements_input(impedance_requirements_path);
  REQUIRE(impedance_requirements_input);
  const json impedance_requirements = json::parse(impedance_requirements_input);
  REQUIRE(impedance_requirements["Requirements"].size() == 1);
  const auto impedance_requirement_law =
      impedance_requirements["Requirements"][0]["BoundaryCondition"];
  CHECK(impedance_requirement_law["Type"] == "Impedance");
  CHECK(impedance_requirement_law["Rs"] == 0.0);
  CHECK_THAT(impedance_requirement_law["Ls"].get<double>(), WithinRel(1.0e-13, 1.0e-12));
  CHECK(impedance_requirement_law["Cs"] == 0.0);
  CHECK_FALSE(impedance_requirement_law.contains("Parameters"));
  CHECK_FALSE(impedance_requirement_law.contains("ParametersVerified"));

  const auto preflight_impedance_library_path =
      temp.temp_dir / "fabrication-process-impedance-preflight.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(library_path);
    REQUIRE(input);
    auto preflight_library = json::parse(input);
    for (auto &model : preflight_library["Models"])
    {
      model["BoundaryCondition"] = impedance_requirement_law;
      model["BoundaryLawQualification"] = {{"Version", 1},
                                           {"Status", "Unqualified"},
                                           {"Calibration", "QuasiElectrostatic"},
                                           {"FrequencyUniversal", false}};
    }
    std::ofstream output(preflight_impedance_library_path);
    output << preflight_library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  auto preflight_impedance_config = nondimensionalized_impedance_config;
  preflight_impedance_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      preflight_impedance_library_path.string();
  IoData preflight_impedance_iodata(preflight_impedance_config, false);
  preflight_impedance_iodata.boundaries.cracked_attributes.insert(9);
  preflight_impedance_iodata.boundaries.cracked_attributes.insert(10);
  std::unique_ptr<mfem::Mesh> no_impedance_mesh;
  preflight_impedance_iodata.NondimensionalizeInputs(no_impedance_mesh);
  SurfaceResponseOperator preflight_impedance_response(preflight_impedance_iodata,
                                                       nondimensionalized_impedance_op);
  CHECK(preflight_impedance_response.GetPatchCount() ==
        nondimensionalized_impedance_response.GetPatchCount());
  const auto preflight_impedance_result = preflight_impedance_response.GetMaxwellResponse(
      nondimensionalized_impedance_field, 0.0);
  CHECK_FALSE(preflight_impedance_result.boundary_law_verified);
  CHECK_FALSE(preflight_impedance_result.confident);

  auto impedance_mismatch_config = impedance_boundary_mode_config;
  impedance_mismatch_config["Boundaries"]["Impedance"][0]["Ls"] = 2.0e-13;
  IoData impedance_mismatch_iodata(impedance_mismatch_config, false);
  impedance_mismatch_iodata.boundaries.cracked_attributes.insert(9);
  impedance_mismatch_iodata.boundaries.cracked_attributes.insert(10);
  MaterialOperator impedance_mismatch_material(impedance_mismatch_iodata,
                                               *automatic_meshes.back());
  BoundaryModeOperator impedance_mismatch_op(impedance_mismatch_iodata, automatic_meshes,
                                             impedance_mismatch_material);
  CHECK_THROWS_WITH(
      SurfaceResponseOperator(impedance_mismatch_iodata, impedance_mismatch_op),
      Catch::Matchers::ContainsSubstring(
          "Automatic fabrication-process response matching failed"));

  auto invalid_boundary_law_config = impedance_boundary_mode_config;
  invalid_boundary_law_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      invalid_boundary_law_library_path.string();
  IoData invalid_boundary_law_iodata(invalid_boundary_law_config, false);
  CHECK_THROWS_WITH(
      SurfaceResponseOperator(invalid_boundary_law_iodata, impedance_boundary_mode_op),
      Catch::Matchers::ContainsSubstring(
          "Unknown fabrication-process response BoundaryCondition key \"Inductance\""));

  auto legacy_impedance_config = impedance_boundary_mode_config;
  legacy_impedance_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      legacy_impedance_library_path.string();
  IoData legacy_impedance_iodata(legacy_impedance_config, false);
  legacy_impedance_iodata.boundaries.cracked_attributes.insert(9);
  legacy_impedance_iodata.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator legacy_impedance_response(legacy_impedance_iodata,
                                                    impedance_boundary_mode_op);
  const auto legacy_impedance_result = legacy_impedance_response.GetMaxwellResponse(
      impedance_boundary_mode_normal_field, 0.0);
  CHECK_FALSE(legacy_impedance_result.boundary_law_verified);
  CHECK_FALSE(legacy_impedance_result.closure_independent_confident);
  CHECK_FALSE(legacy_impedance_result.confident);

  auto conductivity_boundary_mode_config = boundary_mode_config;
  conductivity_boundary_mode_config["Boundaries"].erase("PEC");
  conductivity_boundary_mode_config["Boundaries"]["Conductivity"] = {
      {{"Attributes", {9, 10}},
       {"Conductivity", 5.8e7},
       {"Permeability", 1.2},
       {"Thickness", 1.0e-7},
       {"External", true}}};
  conductivity_boundary_mode_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      conductivity_library_path.string();
  IoData conductivity_boundary_mode_iodata(conductivity_boundary_mode_config, false);
  conductivity_boundary_mode_iodata.boundaries.cracked_attributes.insert(9);
  conductivity_boundary_mode_iodata.boundaries.cracked_attributes.insert(10);
  MaterialOperator conductivity_boundary_mode_material(conductivity_boundary_mode_iodata,
                                                       *automatic_meshes.back());
  BoundaryModeOperator conductivity_boundary_mode_op(conductivity_boundary_mode_iodata,
                                                     automatic_meshes,
                                                     conductivity_boundary_mode_material);
  SurfaceResponseOperator conductivity_boundary_mode_response(
      conductivity_boundary_mode_iodata, conductivity_boundary_mode_op);
  GridFunction conductivity_boundary_mode_field(conductivity_boundary_mode_op.GetNDSpace(),
                                                true);
  conductivity_boundary_mode_field.Real().ProjectCoefficient(
      boundary_mode_normal_coefficient);
  conductivity_boundary_mode_field.Imag() = 0.0;
  const auto conductivity_boundary_mode_result =
      conductivity_boundary_mode_response.GetMaxwellResponse(
          conductivity_boundary_mode_field, 0.0);
  CHECK(conductivity_boundary_mode_result.boundary_law_verified);
  CHECK(conductivity_boundary_mode_result.loop_residual < 1.0e-10);

  const auto conductivity_requirements_path =
      temp.temp_dir / "surface-response-requirements-conductivity.json";
  WriteSurfaceResponseRequirements(conductivity_boundary_mode_iodata,
                                   *automatic_meshes.back(),
                                   conductivity_requirements_path.string());
  std::ifstream conductivity_requirements_input(conductivity_requirements_path);
  REQUIRE(conductivity_requirements_input);
  const json conductivity_requirements = json::parse(conductivity_requirements_input);
  REQUIRE(conductivity_requirements["Requirements"].size() == 1);
  const auto conductivity_requirement_law =
      conductivity_requirements["Requirements"][0]["BoundaryCondition"];
  CHECK(conductivity_requirement_law["Type"] == "Conductivity");
  CHECK_THAT(conductivity_requirement_law["Conductivity"].get<double>(),
             WithinRel(5.8e7, 1.0e-12));
  CHECK_THAT(conductivity_requirement_law["Permeability"].get<double>(),
             WithinRel(1.2, 1.0e-12));
  CHECK_THAT(conductivity_requirement_law["Thickness"].get<double>(),
             WithinRel(2.0e-7, 1.0e-12));
  CHECK_FALSE(conductivity_requirement_law["External"].get<bool>());

  const auto preflight_conductivity_library_path =
      temp.temp_dir / "fabrication-process-conductivity-preflight.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(library_path);
    REQUIRE(input);
    auto preflight_library = json::parse(input);
    for (auto &model : preflight_library["Models"])
    {
      model["BoundaryCondition"] = conductivity_requirement_law;
    }
    std::ofstream output(preflight_conductivity_library_path);
    output << preflight_library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  auto preflight_conductivity_config = conductivity_boundary_mode_config;
  preflight_conductivity_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      preflight_conductivity_library_path.string();
  IoData preflight_conductivity_iodata(preflight_conductivity_config, false);
  preflight_conductivity_iodata.boundaries.cracked_attributes.insert(9);
  preflight_conductivity_iodata.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator preflight_conductivity_response(preflight_conductivity_iodata,
                                                          conductivity_boundary_mode_op);
  CHECK(preflight_conductivity_response.GetPatchCount() ==
        conductivity_boundary_mode_response.GetPatchCount());
  {
    // A conductivity coupon is a parked developer option (CUT-PLAN step 5d): without the
    // switch the automatic builder refuses the library by name. (The configuration's own
    // refusal of the boundary-mode correction is bypassed to reach the builder's.)
    IoData no_switch(preflight_conductivity_config, false);
    no_switch.boundaries.cracked_attributes.insert(9);
    no_switch.boundaries.cracked_attributes.insert(10);
    no_switch.solver.surface_response_correction->developer = false;
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(no_switch, conductivity_boundary_mode_op),
        Catch::Matchers::ContainsSubstring(
            "is a conductivity or rational-impedance coupon, a parked developer option"));
  }
  {
    // With the switch the coupons of a law the device carries are listed once (CUT-PLAN
    // step 5d): the DEVELOPER OPTIONS (library) entry of SurfaceResponse.Developer.
    const auto &options =
        preflight_conductivity_iodata.solver.surface_response_correction->developer_options;
    CHECK(std::count_if(options.begin(), options.end(),
                        [](const std::string &option)
                        {
                          return option.rfind(
                                     "the conductivity or rational-impedance coupons ",
                                     0) == 0;
                        }) == 1);
  }
  {
    // A coupon of a law the device does not carry is never matched (a coupon matches only
    // a boundary of its own law): on the perfect-conductor device a library that also
    // carries a conductivity coupon runs without the switch, as the library without it.
    const auto mixed_library_path = temp.temp_dir / "fabrication-process-mixed-laws.json";
    if (Mpi::Root(Mpi::World()))
    {
      std::ifstream input(library_path);
      REQUIRE(input);
      auto mixed_library = json::parse(input);
      auto conductivity_model = mixed_library["Models"][0];
      conductivity_model["Name"] =
          conductivity_model["Name"].get<std::string>() + "-conductivity";
      conductivity_model["BoundaryCondition"] = conductivity_requirement_law;
      mixed_library["Models"].push_back(conductivity_model);
      std::ofstream output(mixed_library_path);
      output << mixed_library.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    auto mixed_config = automatic_config;
    mixed_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        mixed_library_path.string();
    IoData mixed_iodata(mixed_config, false);
    mixed_iodata.boundaries.cracked_attributes.insert(9);
    mixed_iodata.boundaries.cracked_attributes.insert(10);
    REQUIRE_FALSE(mixed_iodata.solver.electrostatic.response_correction->developer);
    SurfaceResponseOperator mixed_response(mixed_iodata, automatic_laplace);
    CHECK(mixed_response.GetPatchCount() == automatic_response.GetPatchCount());
    CHECK(mixed_iodata.solver.electrostatic.response_correction->developer_options.empty());
  }

  auto rational_boundary_mode_config = boundary_mode_config;
  rational_boundary_mode_config["Boundaries"].erase("PEC");
  rational_boundary_mode_config["Boundaries"]["RationalImpedance"] = {
      {{"Attributes", {9, 10}},
       {"Numerator", rational_impedance_law["Numerator"]},
       {"Denominator", rational_impedance_law["Denominator"]}}};
  rational_boundary_mode_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      rational_impedance_library_path.string();
  IoData rational_boundary_mode_iodata(rational_boundary_mode_config, false);
  rational_boundary_mode_iodata.boundaries.cracked_attributes.insert(9);
  rational_boundary_mode_iodata.boundaries.cracked_attributes.insert(10);
  MaterialOperator rational_boundary_mode_material(rational_boundary_mode_iodata,
                                                   *automatic_meshes.back());
  BoundaryModeOperator rational_boundary_mode_op(
      rational_boundary_mode_iodata, automatic_meshes, rational_boundary_mode_material);
  SurfaceResponseOperator rational_boundary_mode_response(rational_boundary_mode_iodata,
                                                          rational_boundary_mode_op);
  {
    // A rational-impedance coupon: the same refusal without the switch (CUT-PLAN step 5d).
    IoData no_switch(rational_boundary_mode_config, false);
    no_switch.boundaries.cracked_attributes.insert(9);
    no_switch.boundaries.cracked_attributes.insert(10);
    no_switch.solver.surface_response_correction->developer = false;
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(no_switch, rational_boundary_mode_op),
        Catch::Matchers::ContainsSubstring(
            "is a conductivity or rational-impedance coupon, a parked developer option"));
  }
  GridFunction rational_boundary_mode_field(rational_boundary_mode_op.GetNDSpace(), true);
  rational_boundary_mode_field.Real().ProjectCoefficient(boundary_mode_normal_coefficient);
  rational_boundary_mode_field.Imag() = 0.0;
  const auto rational_boundary_mode_result =
      rational_boundary_mode_response.GetMaxwellResponse(rational_boundary_mode_field, 0.0);
  CHECK(rational_boundary_mode_result.boundary_law_verified);
  CHECK(rational_boundary_mode_result.loop_residual < 1.0e-10);

  auto nondimensionalized_rational_config = rational_boundary_mode_config;
  nondimensionalized_rational_config["Model"]["L0"] = 1.0e-6;
  nondimensionalized_rational_config["Model"]["Lc"] = 1.0;
  IoData nondimensionalized_rational_iodata(nondimensionalized_rational_config, false);
  nondimensionalized_rational_iodata.boundaries.cracked_attributes.insert(9);
  nondimensionalized_rational_iodata.boundaries.cracked_attributes.insert(10);
  auto nondimensionalized_rational_serial = std::make_unique<mfem::Mesh>(automatic_serial);
  nondimensionalized_rational_iodata.NondimensionalizeInputs(
      nondimensionalized_rational_serial);
  auto nondimensionalized_rational_parallel =
      std::make_unique<mfem::ParMesh>(Mpi::World(), *nondimensionalized_rational_serial);
  std::vector<std::unique_ptr<Mesh>> nondimensionalized_rational_meshes;
  nondimensionalized_rational_meshes.push_back(
      std::make_unique<Mesh>(std::move(nondimensionalized_rational_parallel)));
  MaterialOperator nondimensionalized_rational_material(
      nondimensionalized_rational_iodata, *nondimensionalized_rational_meshes.back());
  BoundaryModeOperator nondimensionalized_rational_op(nondimensionalized_rational_iodata,
                                                      nondimensionalized_rational_meshes,
                                                      nondimensionalized_rational_material);
  SurfaceResponseOperator nondimensionalized_rational_response(
      nondimensionalized_rational_iodata, nondimensionalized_rational_op);

  const auto rational_requirements_path =
      temp.temp_dir / "surface-response-requirements-rational-impedance.json";
  WriteSurfaceResponseRequirements(nondimensionalized_rational_iodata,
                                   *nondimensionalized_rational_meshes.back(),
                                   rational_requirements_path.string());
  std::ifstream rational_requirements_input(rational_requirements_path);
  REQUIRE(rational_requirements_input);
  const json rational_requirements = json::parse(rational_requirements_input);
  REQUIRE(rational_requirements["Requirements"].size() == 1);
  const auto rational_requirement_law =
      rational_requirements["Requirements"][0]["BoundaryCondition"];
  CHECK(rational_requirement_law["Type"] == "RationalImpedance");
  REQUIRE(rational_requirement_law["Numerator"].size() == 2);
  REQUIRE(rational_requirement_law["Denominator"].size() == 3);
  CHECK_FALSE(rational_requirement_law.contains("ParametersVerified"));

  const auto preflight_rational_library_path =
      temp.temp_dir / "fabrication-process-rational-impedance-preflight.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(library_path);
    REQUIRE(input);
    auto preflight_library = json::parse(input);
    for (auto &model : preflight_library["Models"])
    {
      model["BoundaryCondition"] = rational_requirement_law;
    }
    std::ofstream output(preflight_rational_library_path);
    output << preflight_library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  auto preflight_rational_config = nondimensionalized_rational_config;
  preflight_rational_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      preflight_rational_library_path.string();
  IoData preflight_rational_iodata(preflight_rational_config, false);
  preflight_rational_iodata.boundaries.cracked_attributes.insert(9);
  preflight_rational_iodata.boundaries.cracked_attributes.insert(10);
  std::unique_ptr<mfem::Mesh> no_rational_mesh;
  preflight_rational_iodata.NondimensionalizeInputs(no_rational_mesh);
  SurfaceResponseOperator preflight_rational_response(preflight_rational_iodata,
                                                      nondimensionalized_rational_op);
  CHECK(preflight_rational_response.GetPatchCount() ==
        nondimensionalized_rational_response.GetPatchCount());

#endif
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles, "SurfaceResponseOperator 2D pairs and clusters",
    "[surfaceresponseoperator][2d][cluster][boundarymode][cache][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json automatic_config = AutomaticConfig2D();
  IoData automatic_iodata(automatic_config, false);
  automatic_iodata.boundaries.cracked_attributes.insert(9);
  automatic_iodata.boundaries.cracked_attributes.insert(10);
  mfem::Mesh automatic_serial = MakeAutomatic2DMesh();
  auto automatic_parallel = std::make_unique<mfem::ParMesh>(Mpi::World(), automatic_serial);
  std::vector<std::unique_ptr<Mesh>> automatic_meshes;
  automatic_meshes.push_back(std::make_unique<Mesh>(std::move(automatic_parallel)));
  LaplaceOperator automatic_laplace(automatic_iodata, automatic_meshes);

  json boundary_mode_config = BoundaryModeConfig2D();
  auto different_pair_config = boundary_mode_config;
  different_pair_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeAttributes"] =
      {9, 10};
  different_pair_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeDistances"] =
      {0.25};
  different_pair_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      different_pair_library_2d_path.string();
  IoData different_pair_iodata(different_pair_config, false);
  different_pair_iodata.boundaries.cracked_attributes.insert(9);
  different_pair_iodata.boundaries.cracked_attributes.insert(10);

  mfem::Mesh different_pair_serial =
      mfem::Mesh::MakeCartesian2D(10, 4, mfem::Element::TRIANGLE, false, 1.0, 1.0);
  for (int face = 0; face < different_pair_serial.GetNumFaces(); face++)
  {
    int element1, element2;
    different_pair_serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    different_pair_serial.GetFaceVertices(face, vertices);
    if (vertices.Size() != 2)
    {
      continue;
    }
    const double *p0 = different_pair_serial.GetVertex(vertices[0]);
    const double *p1 = different_pair_serial.GetVertex(vertices[1]);
    const double xmin = std::min(p0[0], p1[0]);
    const double xmax = std::max(p0[0], p1[0]);
    if (std::abs(p0[1] - 0.5) < 1.0e-12 && std::abs(p1[1] - 0.5) < 1.0e-12 &&
        (xmax <= 0.3 + 1.0e-12 || xmin >= 0.7 - 1.0e-12))
    {
      different_pair_serial.AddBdrElement(
          different_pair_serial.GetFace(face)->Duplicate(&different_pair_serial));
      different_pair_serial.SetBdrAttribute(different_pair_serial.GetNBE() - 1,
                                            xmax <= 0.3 + 1.0e-12 ? 9 : 10);
    }
  }
  different_pair_serial.FinalizeTopology();
  different_pair_serial.Finalize();
  while (different_pair_serial.GetNE() < Mpi::Size(Mpi::World()))
  {
    different_pair_serial.UniformRefinement();
  }
  auto different_pair_parallel =
      std::make_unique<mfem::ParMesh>(Mpi::World(), different_pair_serial);
  std::vector<std::unique_ptr<Mesh>> different_pair_meshes;
  different_pair_meshes.push_back(
      std::make_unique<Mesh>(std::move(different_pair_parallel)));
  MaterialOperator different_pair_material(different_pair_iodata,
                                           *different_pair_meshes.back());
  BoundaryModeOperator different_pair_mode(different_pair_iodata, different_pair_meshes,
                                           different_pair_material);
  SurfaceResponseOperator different_pair_response(different_pair_iodata,
                                                  different_pair_mode);
  CHECK(different_pair_response.GetPatchCount() == 1);
  CHECK(different_pair_response.GetBasisSize() == 4);

  auto parallel_cluster_config_2d = automatic_config;
  parallel_cluster_config_2d["Boundaries"]["Ground"]["Attributes"] = {1, 3, 4, 9};
  parallel_cluster_config_2d["Boundaries"]["Terminal"][0]["Attributes"] = {2, 10};
  parallel_cluster_config_2d["Boundaries"]["Postprocessing"]["Dielectric"][0]
                            ["EdgeAttributes"] = {9, 10};
  parallel_cluster_config_2d["Boundaries"]["Postprocessing"]["Dielectric"][0]
                            ["EdgeDistances"] = {0.25};
  parallel_cluster_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      parallel_cluster_library_2d_path.string();
  IoData parallel_cluster_iodata_2d(parallel_cluster_config_2d, false);
  parallel_cluster_iodata_2d.boundaries.cracked_attributes.insert(9);
  parallel_cluster_iodata_2d.boundaries.cracked_attributes.insert(10);

  mfem::Mesh parallel_cluster_serial_2d =
      mfem::Mesh::MakeCartesian2D(10, 4, mfem::Element::TRIANGLE, false, 1.0, 1.0);
  for (int face = 0; face < parallel_cluster_serial_2d.GetNumFaces(); face++)
  {
    int element1, element2;
    parallel_cluster_serial_2d.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    parallel_cluster_serial_2d.GetFaceVertices(face, vertices);
    if (vertices.Size() != 2)
    {
      continue;
    }
    const double *p0 = parallel_cluster_serial_2d.GetVertex(vertices[0]);
    const double *p1 = parallel_cluster_serial_2d.GetVertex(vertices[1]);
    const double xmin = std::min(p0[0], p1[0]);
    const double xmax = std::max(p0[0], p1[0]);
    const bool left_ground = xmax <= 0.2 + 1.0e-12;
    const bool trace = xmin >= 0.4 - 1.0e-12 && xmax <= 0.6 + 1.0e-12;
    const bool right_ground = xmin >= 0.8 - 1.0e-12;
    if (std::abs(p0[1] - 0.5) < 1.0e-12 && std::abs(p1[1] - 0.5) < 1.0e-12 &&
        (left_ground || trace || right_ground))
    {
      parallel_cluster_serial_2d.AddBdrElement(
          parallel_cluster_serial_2d.GetFace(face)->Duplicate(&parallel_cluster_serial_2d));
      parallel_cluster_serial_2d.SetBdrAttribute(parallel_cluster_serial_2d.GetNBE() - 1,
                                                 trace ? 10 : 9);
    }
  }
  parallel_cluster_serial_2d.FinalizeTopology();
  parallel_cluster_serial_2d.Finalize();
  while (parallel_cluster_serial_2d.GetNE() < Mpi::Size(Mpi::World()))
  {
    parallel_cluster_serial_2d.UniformRefinement();
  }
  auto parallel_cluster_parallel_2d =
      std::make_unique<mfem::ParMesh>(Mpi::World(), parallel_cluster_serial_2d);
  std::vector<std::unique_ptr<Mesh>> parallel_cluster_meshes_2d;
  parallel_cluster_meshes_2d.push_back(
      std::make_unique<Mesh>(std::move(parallel_cluster_parallel_2d)));
  LaplaceOperator parallel_cluster_laplace_2d(parallel_cluster_iodata_2d,
                                              parallel_cluster_meshes_2d);
  SurfaceResponseOperator parallel_cluster_response_2d(parallel_cluster_iodata_2d,
                                                       parallel_cluster_laplace_2d);
  CHECK(parallel_cluster_response_2d.GetPatchCount() == 1);
  CHECK(parallel_cluster_response_2d.GetBasisSize() == 5);

  auto mortar_cluster_config_2d = parallel_cluster_config_2d;
  mortar_cluster_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]["Developer"] =
      true;
  mortar_cluster_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                          ["TraceCoupling"] = "SurfaceMortar";
  IoData mortar_cluster_iodata_2d(mortar_cluster_config_2d, false);
  mortar_cluster_iodata_2d.boundaries.cracked_attributes.insert(9);
  mortar_cluster_iodata_2d.boundaries.cracked_attributes.insert(10);
  LaplaceOperator mortar_cluster_laplace_2d(mortar_cluster_iodata_2d,
                                            parallel_cluster_meshes_2d);
  SurfaceResponseOperator mortar_cluster_response_2d(mortar_cluster_iodata_2d,
                                                     mortar_cluster_laplace_2d);
  mfem::FunctionCoefficient linear_trace_coefficient([](const mfem::Vector &x)
                                                     { return x[0] + 2.0 * x[1]; });
  mfem::ParGridFunction linear_trace_field(&parallel_cluster_laplace_2d.GetH1Space().Get());
  linear_trace_field.ProjectCoefficient(linear_trace_coefficient);
  Vector linear_trace_true;
  linear_trace_field.GetTrueDofs(linear_trace_true);
  const auto collocated_linear_response =
      parallel_cluster_response_2d.GetElectrostaticResponse(linear_trace_true);
  const auto mortar_linear_response =
      mortar_cluster_response_2d.GetElectrostaticResponse(linear_trace_true);
  CHECK_THAT(mortar_linear_response.domain_correction,
             WithinAbs(collocated_linear_response.domain_correction, 1.0e-12));
  CHECK_THAT(mortar_linear_response.domain_correction_fixed_flux,
             WithinAbs(collocated_linear_response.domain_correction_fixed_flux, 1.0e-12));
  CHECK_THAT(
      mortar_linear_response.fabricated_surface_energy.at(4),
      WithinAbs(collocated_linear_response.fabricated_surface_energy.at(4), 1.0e-12));

  auto parallel_cluster_boundary_config_2d = parallel_cluster_config_2d;
  parallel_cluster_boundary_config_2d["Problem"]["Type"] = "BoundaryMode";
  parallel_cluster_boundary_config_2d["Boundaries"].erase("Ground");
  parallel_cluster_boundary_config_2d["Boundaries"].erase("Terminal");
  parallel_cluster_boundary_config_2d["Boundaries"]["PEC"] = {{"Attributes", {9, 10}}};
  parallel_cluster_boundary_config_2d["Solver"] = {
      {"Order", 1},
      {"BoundaryMode", {{"Freq", 5.0}}},
      {"SurfaceResponseCorrection",
       {{"Library", parallel_cluster_library_2d_path.string()},
        {"UnmatchedPolicy", "Error"},
        {"Developer", true}}}};
  IoData parallel_cluster_boundary_iodata_2d(parallel_cluster_boundary_config_2d, false);
  parallel_cluster_boundary_iodata_2d.boundaries.cracked_attributes.insert(9);
  parallel_cluster_boundary_iodata_2d.boundaries.cracked_attributes.insert(10);
  MaterialOperator parallel_cluster_boundary_material_2d(
      parallel_cluster_boundary_iodata_2d, *parallel_cluster_meshes_2d.back());
  BoundaryModeOperator parallel_cluster_boundary_op_2d(
      parallel_cluster_boundary_iodata_2d, parallel_cluster_meshes_2d,
      parallel_cluster_boundary_material_2d);
  SurfaceResponseOperator parallel_cluster_boundary_response_2d(
      parallel_cluster_boundary_iodata_2d, parallel_cluster_boundary_op_2d);
  CHECK(parallel_cluster_boundary_response_2d.GetPatchCount() == 1);
  CHECK(parallel_cluster_boundary_response_2d.GetBasisSize() == 6);

  // Finite-impedance conductors use the same connected-component ownership as PEC.
  // In particular, the two disconnected ground strips share attribute 9 but remain
  // distinct conductors, selecting the three-conductor cluster response.
  auto impedance_cluster_boundary_config_2d = parallel_cluster_boundary_config_2d;
  impedance_cluster_boundary_config_2d["Boundaries"].erase("PEC");
  impedance_cluster_boundary_config_2d["Boundaries"]["Impedance"] = {
      {{"Attributes", {9, 10}}, {"Ls", 1.0e-13}}};
  impedance_cluster_boundary_config_2d["Solver"]["SurfaceResponseCorrection"]["Library"] =
      impedance_parallel_cluster_library_2d_path.string();
  IoData impedance_cluster_boundary_iodata_2d(impedance_cluster_boundary_config_2d, false);
  impedance_cluster_boundary_iodata_2d.boundaries.cracked_attributes.insert(9);
  impedance_cluster_boundary_iodata_2d.boundaries.cracked_attributes.insert(10);
  MaterialOperator impedance_cluster_boundary_material_2d(
      impedance_cluster_boundary_iodata_2d, *parallel_cluster_meshes_2d.back());
  BoundaryModeOperator impedance_cluster_boundary_op_2d(
      impedance_cluster_boundary_iodata_2d, parallel_cluster_meshes_2d,
      impedance_cluster_boundary_material_2d);
  SurfaceResponseOperator impedance_cluster_boundary_response_2d(
      impedance_cluster_boundary_iodata_2d, impedance_cluster_boundary_op_2d);
  CHECK(impedance_cluster_boundary_response_2d.GetPatchCount() == 1);
  CHECK(impedance_cluster_boundary_response_2d.GetBasisSize() == 6);

  mfem::FunctionCoefficient cluster_potential_coefficient(
      [](const mfem::Vector &x)
      {
        const double distance = std::abs(x[0] - 0.5);
        if (distance <= 0.1)
        {
          return 1.0;
        }
        if (distance >= 0.3)
        {
          return 0.0;
        }
        const double t = (distance - 0.1) / 0.2;
        return 1.0 - 3.0 * t * t + 2.0 * t * t * t;
      });
  mfem::ParGridFunction parallel_cluster_potential_2d(
      &parallel_cluster_laplace_2d.GetH1Space().Get());
  parallel_cluster_potential_2d.ProjectCoefficient(cluster_potential_coefficient);
  Vector parallel_cluster_potential_true_2d;
  parallel_cluster_potential_2d.GetTrueDofs(parallel_cluster_potential_true_2d);
  const auto parallel_cluster_electrostatic_result_2d =
      parallel_cluster_response_2d.GetElectrostaticResponse(
          parallel_cluster_potential_true_2d);

  // A disabled translational domain correction must remove the cluster from both the
  // self-consistent operator and corrected-domain accounting without disabling its
  // fabricated surface-energy evaluation.
  auto disabled_translational_config_2d = parallel_cluster_config_2d;
  disabled_translational_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                  ["Developer"] = true;
  // TranslationalDomainCorrection is a key of the self-consistent solve: read with it.
  disabled_translational_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                  ["CorrectionMode"] = "Both";
  disabled_translational_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                  ["TranslationalDomainCorrection"] = "Disabled";
  IoData disabled_translational_iodata_2d(disabled_translational_config_2d, false);
  disabled_translational_iodata_2d.boundaries.cracked_attributes.insert(9);
  disabled_translational_iodata_2d.boundaries.cracked_attributes.insert(10);
  LaplaceOperator disabled_translational_laplace_2d(disabled_translational_iodata_2d,
                                                    parallel_cluster_meshes_2d);
  SurfaceResponseOperator disabled_translational_response_2d(
      disabled_translational_iodata_2d, disabled_translational_laplace_2d);
  Vector disabled_translational_action(parallel_cluster_potential_true_2d.Size());
  disabled_translational_response_2d.Mult(parallel_cluster_potential_true_2d,
                                          disabled_translational_action);
  CHECK(disabled_translational_action.Norml2() == 0.0);
  const auto disabled_translational_result_2d =
      disabled_translational_response_2d.GetElectrostaticResponse(
          parallel_cluster_potential_true_2d, false);
  CHECK(disabled_translational_result_2d.domain_correction == 0.0);
  CHECK_THAT(
      disabled_translational_result_2d.fabricated_surface_energy.at(4),
      WithinRel(parallel_cluster_electrostatic_result_2d.fabricated_surface_energy.at(4),
                1.0e-12));

  auto fixed_flux_translational_config_2d = parallel_cluster_config_2d;
  fixed_flux_translational_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                    ["Developer"] = true;
  // TranslationalDomainCorrection is a key of the self-consistent solve: read with it.
  fixed_flux_translational_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                    ["CorrectionMode"] = "Both";
  fixed_flux_translational_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                    ["TranslationalDomainCorrection"] = "FixedFlux";
  IoData fixed_flux_translational_iodata_2d(fixed_flux_translational_config_2d, false);
  fixed_flux_translational_iodata_2d.boundaries.cracked_attributes.insert(9);
  fixed_flux_translational_iodata_2d.boundaries.cracked_attributes.insert(10);
  LaplaceOperator fixed_flux_translational_laplace_2d(fixed_flux_translational_iodata_2d,
                                                      parallel_cluster_meshes_2d);
  SurfaceResponseOperator fixed_flux_translational_response_2d(
      fixed_flux_translational_iodata_2d, fixed_flux_translational_laplace_2d);
  Vector fixed_flux_translational_action(parallel_cluster_potential_true_2d.Size());
  fixed_flux_translational_response_2d.Mult(parallel_cluster_potential_true_2d,
                                            fixed_flux_translational_action);
  const auto fixed_flux_translational_result_2d =
      fixed_flux_translational_response_2d.GetElectrostaticResponse(
          parallel_cluster_potential_true_2d, false);
  CHECK_THAT(
      fixed_flux_translational_result_2d.domain_correction,
      WithinRel(parallel_cluster_electrostatic_result_2d.domain_correction_fixed_flux,
                1.0e-12));
  const auto fixed_flux_translational_energy_2d =
      fixed_flux_translational_response_2d.GetEnergyCorrection(
          parallel_cluster_potential_true_2d);
  CHECK_THAT(fixed_flux_translational_energy_2d.domain,
             WithinRel(fixed_flux_translational_result_2d.domain_correction, 1.0e-12));
  // The corrected capacitance's bilinear defect is the FIXED-TRACE form irrespective of
  // the model's domain-coupling mode: half its quadratic form is the fixed-trace domain
  // correction (and not the fixed-flux one the operator applies).
  {
    Vector fixed_trace_action;
    fixed_flux_translational_response_2d.FixedTraceDomainDefectMult(
        parallel_cluster_potential_true_2d, fixed_trace_action);
    const double quadratic_form = linalg::Dot<Vector>(
        Mpi::World(), parallel_cluster_potential_true_2d, fixed_trace_action);
    CHECK_THAT(
        0.5 * quadratic_form,
        WithinRel(parallel_cluster_electrostatic_result_2d.domain_correction, 1.0e-12));
    CHECK_THAT(0.5 * quadratic_form,
               !WithinRel(fixed_flux_translational_result_2d.domain_correction, 1.0e-6));
  }

  GridFunction parallel_cluster_boundary_field_2d(
      parallel_cluster_boundary_op_2d.GetNDSpace(), true);
  mfem::ParGridFunction parallel_cluster_boundary_potential_2d(
      &parallel_cluster_boundary_op_2d.GetH1Space().Get());
  parallel_cluster_boundary_potential_2d.ProjectCoefficient(cluster_potential_coefficient);
  mfem::ParDiscreteLinearOperator parallel_cluster_gradient_2d(
      &parallel_cluster_boundary_op_2d.GetH1Space().Get(),
      &parallel_cluster_boundary_op_2d.GetNDSpace().Get());
  parallel_cluster_gradient_2d.AddDomainInterpolator(new mfem::GradientInterpolator());
  parallel_cluster_gradient_2d.Assemble();
  parallel_cluster_gradient_2d.Mult(parallel_cluster_boundary_potential_2d,
                                    parallel_cluster_boundary_field_2d.Real());
  parallel_cluster_boundary_field_2d.Real() *= -1.0;
  parallel_cluster_boundary_field_2d.Imag() = 0.0;
  const auto parallel_cluster_boundary_result_2d =
      parallel_cluster_boundary_response_2d.GetMaxwellResponse(
          parallel_cluster_boundary_field_2d, 0.0);
  CHECK(parallel_cluster_boundary_result_2d.loop_residual < 1.0e-10);
  CHECK_THAT(parallel_cluster_boundary_result_2d.domain_correction,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           parallel_cluster_electrostatic_result_2d.domain_correction,
                       1.0e-10));
  CHECK_THAT(
      parallel_cluster_boundary_result_2d.domain_correction_fixed_flux,
      WithinRel(electromagnetics::TimeAverageWeight(true) *
                    parallel_cluster_electrostatic_result_2d.domain_correction_fixed_flux,
                1.0e-10));
  CHECK_THAT(
      parallel_cluster_boundary_result_2d.fabricated_surface_energy.at(4),
      WithinRel(
          electromagnetics::TimeAverageWeight(true) *
              parallel_cluster_electrostatic_result_2d.fabricated_surface_energy.at(4),
          1.0e-10));

  json exact_pair_config_2d = ExactPairConfig2D();
  // Regression (2D pair conductor references, 2026-09-26): the 1- / 2-site patches of
  // BuildAutomaticResponseData2D carry the selected model's conductor references — the
  // former "if empty" guard never fired because a ResponsePatchData starts with the
  // configuration default {{0, 0, 0}} (a same-conductor gap pair read its reference in the
  // gap, a different-conductor gap pair aborted on the reference count). Checked through
  // the response-geometry cache, which serialises every patch.
  {
    const auto cache_path = temp.temp_dir / "reference-pairs-2d-cache.json";
    auto PatchReferences = [&](const fs::path &path)
    {
      std::vector<std::vector<std::array<double, 3>>> references;
      if (Mpi::Root(Mpi::World()))
      {
        std::ifstream input(path);
        REQUIRE(input);
        const json cache = json::parse(input);
        for (const auto &patch : cache["Patches"])
        {
          references.push_back(
              patch["ConductorReferences"].get<std::vector<std::array<double, 3>>>());
        }
      }
      return references;
    };
    auto CheckReferences = [&](const std::vector<std::vector<std::array<double, 3>>> &found,
                               const std::vector<std::array<double, 3>> &expected)
    {
      if (Mpi::Root(Mpi::World()))
      {
        REQUIRE(!found.empty());
        for (const auto &references : found)
        {
          REQUIRE(references.size() == expected.size());
          for (std::size_t i = 0; i < expected.size(); i++)
          {
            for (int d = 0; d < 3; d++)
            {
              CHECK_THAT(references[i][d], WithinAbs(expected[i][d], 1.0e-12));
            }
          }
        }
      }
    };
    test::GeometryCacheEnvGuard cache_env(cache_path.string(), true);
    // Same-conductor strip pair (two sites) with an explicit model reference.
    auto reference_strip_config_2d = exact_pair_config_2d;
    reference_strip_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        reference_strip_library_2d_path.string();
    IoData reference_strip_iodata_2d(reference_strip_config_2d, false);
    reference_strip_iodata_2d.boundaries.cracked_attributes.insert(9);
    reference_strip_iodata_2d.boundaries.cracked_attributes.insert(10);
    SurfaceResponseOperator reference_strip_response_2d(reference_strip_iodata_2d,
                                                        automatic_laplace);
    CHECK(reference_strip_response_2d.GetPatchCount() == 1);
    Mpi::Barrier(Mpi::World());
    CheckReferences(PatchReferences(cache_path), {{0.05, -0.1, 0.0}});
    // Different-conductor gap pair (two sites of different conductors) with two references.
    auto reference_gap_config_2d = automatic_config;
    reference_gap_config_2d["Boundaries"]["Ground"]["Attributes"] = {1, 3, 4, 9};
    reference_gap_config_2d["Boundaries"]["Terminal"][0]["Attributes"] = {2, 10};
    reference_gap_config_2d["Boundaries"]["Postprocessing"]["Dielectric"][0]
                           ["EdgeAttributes"] = {9, 10};
    reference_gap_config_2d["Boundaries"]["Postprocessing"]["Dielectric"][0]
                           ["EdgeDistances"] = {0.25};
    reference_gap_config_2d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        reference_gap_library_2d_path.string();
    IoData reference_gap_iodata_2d(reference_gap_config_2d, false);
    reference_gap_iodata_2d.boundaries.cracked_attributes.insert(9);
    reference_gap_iodata_2d.boundaries.cracked_attributes.insert(10);
    mfem::Mesh reference_gap_serial =
        mfem::Mesh::MakeCartesian2D(10, 4, mfem::Element::TRIANGLE, false, 1.0, 1.0);
    for (int face = 0; face < reference_gap_serial.GetNumFaces(); face++)
    {
      int element1, element2;
      reference_gap_serial.GetFaceElements(face, &element1, &element2);
      if (element1 < 0 || element2 < 0)
      {
        continue;
      }
      mfem::Array<int> vertices;
      reference_gap_serial.GetFaceVertices(face, vertices);
      if (vertices.Size() != 2)
      {
        continue;
      }
      const double *p0 = reference_gap_serial.GetVertex(vertices[0]);
      const double *p1 = reference_gap_serial.GetVertex(vertices[1]);
      const double xmin = std::min(p0[0], p1[0]);
      const double xmax = std::max(p0[0], p1[0]);
      if (std::abs(p0[1] - 0.5) < 1.0e-12 && std::abs(p1[1] - 0.5) < 1.0e-12 &&
          (xmax <= 0.3 + 1.0e-12 || xmin >= 0.7 - 1.0e-12))
      {
        reference_gap_serial.AddBdrElement(
            reference_gap_serial.GetFace(face)->Duplicate(&reference_gap_serial));
        reference_gap_serial.SetBdrAttribute(reference_gap_serial.GetNBE() - 1,
                                             xmax <= 0.3 + 1.0e-12 ? 9 : 10);
      }
    }
    reference_gap_serial.FinalizeTopology();
    reference_gap_serial.Finalize();
    while (reference_gap_serial.GetNE() < Mpi::Size(Mpi::World()))
    {
      reference_gap_serial.UniformRefinement();
    }
    auto reference_gap_parallel =
        std::make_unique<mfem::ParMesh>(Mpi::World(), reference_gap_serial);
    std::vector<std::unique_ptr<Mesh>> reference_gap_meshes;
    reference_gap_meshes.push_back(
        std::make_unique<Mesh>(std::move(reference_gap_parallel)));
    LaplaceOperator reference_gap_laplace(reference_gap_iodata_2d, reference_gap_meshes);
    SurfaceResponseOperator reference_gap_response_2d(reference_gap_iodata_2d,
                                                      reference_gap_laplace);
    CHECK(reference_gap_response_2d.GetPatchCount() == 1);
    Mpi::Barrier(Mpi::World());
    CheckReferences(PatchReferences(cache_path), {{-0.2, 0.0, 0.0}, {0.2, 0.0, 0.0}});
  }

#endif
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles, "SurfaceResponseOperator axisymmetric curvature family",
    "[surfaceresponseoperator][2d][axisymmetric][curvature][cache][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json automatic_config = AutomaticConfig2D();
  IoData automatic_iodata(automatic_config, false);
  automatic_iodata.boundaries.cracked_attributes.insert(9);
  automatic_iodata.boundaries.cracked_attributes.insert(10);
  mfem::Mesh automatic_serial = MakeAutomatic2DMesh();
  auto automatic_parallel = std::make_unique<mfem::ParMesh>(Mpi::World(), automatic_serial);
  std::vector<std::unique_ptr<Mesh>> automatic_meshes;
  automatic_meshes.push_back(std::make_unique<Mesh>(std::move(automatic_parallel)));
  LaplaceOperator automatic_laplace(automatic_iodata, automatic_meshes);

  // Curvature family on an axisymmetric (r, z) mesh (decision 92): the metal line from
  // r = 0.25 to 0.75 at R = 0.1 has a concave edge (gap toward -r) at kappa = 0.4 and a
  // convex one at kappa = 0.1333; each is corrected by a runtime model interpolated in
  // kappa between the straight anchor and the family's coupons (cubic Lagrange on the four
  // nearest nodes) with patch weight 2 pi r / CouponDepth; a missing convexity is never
  // straight.
  {
    const auto curved_library_path = temp.temp_dir / "fabrication-process-curved-2d.json";
    const auto convex_only_library_path =
        temp.temp_dir / "fabrication-process-curved-convex-only-2d.json";
    if (Mpi::Root(Mpi::World()))
    {
      std::ifstream input(library_path);
      json curved_library = json::parse(input);
      curved_library["Name"] = "unit-test-curved-2d";
      auto anchor = curved_library["Models"][0];
      anchor["CouponDepth"] = 1055.0;
      curved_library["Models"] = {anchor};
      // Every kappa node carries its own matrices (the anchor's scaled by 1 + kappa), so
      // a blend differs from the anchor and the cache round trip below is discriminating.
      auto ScaledMatrixFile =
          [&](const std::string &source, const std::string &name, double factor)
      {
        std::ifstream input(source);
        const auto target = temp.temp_dir / name;
        std::ofstream output(target);
        std::string line;
        std::getline(input, line);
        output << line << "\n";
        while (std::getline(input, line))
        {
          const auto comma = line.rfind(',');
          output << line.substr(0, comma + 1) << std::setprecision(17)
                 << factor * std::stod(line.substr(comma + 1)) << "\n";
        }
        return target.string();
      };
      for (const char *convexity : {"Convex", "Concave"})
      {
        for (const double kappa : {0.1, 0.25, 0.5, 0.8})
        {
          auto model = anchor;
          model["Name"] = std::string("curved-") + convexity + "-" + std::to_string(kappa);
          model["Topology"] = "CurvedEdge";
          model["Kappa"] = kappa;
          model["Convexity"] = convexity;
          model["CouponDepth"] = 2.0 * M_PI * 0.1 / kappa;
          const std::string suffix = model["Name"].get<std::string>();
          for (const char *key : {"FabricatedMatrix", "ThinMatrix",
                                  "FabricatedSurfaceMatrix", "ThinSurfaceMatrix"})
          {
            if (model.contains(key))
            {
              model[key] = ScaledMatrixFile(model[key].get<std::string>(),
                                            suffix + "-" + key + ".csv", 1.0 + kappa);
            }
          }
          curved_library["Models"].push_back(model);
        }
      }
      std::ofstream output(curved_library_path);
      output << curved_library.dump(2) << "\n";
      auto convex_only = curved_library;
      convex_only["Models"].erase(convex_only["Models"].begin() + 5,
                                  convex_only["Models"].end());
      std::ofstream convex_only_output(convex_only_library_path);
      convex_only_output << convex_only.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    auto curved_config = automatic_config;
    curved_config["Model"]["Axisymmetric"] = true;
    curved_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        curved_library_path.string();
    IoData curved_iodata(curved_config, false);
    curved_iodata.boundaries.cracked_attributes.insert(9);
    curved_iodata.boundaries.cracked_attributes.insert(10);
    automatic_meshes.back()->SetAxisymmetric(true);
    SurfaceResponseOperator curved_response(curved_iodata, automatic_laplace);
    CHECK(curved_response.GetPatchCount() == 2);
    CHECK(curved_response.GetBasisSize() == 8);
    const auto curved_statistics = curved_response.GetStatistics();
    REQUIRE(curved_statistics["ModelCatalog"].size() == 2);
    std::set<std::string> catalog;
    for (const auto &entry : curved_statistics["ModelCatalog"])
    {
      catalog.insert(entry["Name"].get<std::string>());
      CHECK(entry["Topology"] == "curved edge");
    }
    CHECK(catalog.count("isolated@concave-kappa0.4-cubic") == 1);
    CHECK(catalog.count("isolated@convex-kappa0.133333333-cubic") == 1);

    // The response-geometry cache carries the blend of every runtime model (version 2):
    // a run reloading the cache reproduces the blended response exactly, and a cache
    // without the Blend entries is refused (never the anchor's straight matrices).
    {
      const auto cache_path = temp.temp_dir / "response-geometry-curved.json";
      test::GeometryCacheEnvGuard cache_env(cache_path.string(), true);
      SurfaceResponseOperator written_response(curved_iodata, automatic_laplace);
      Mpi::Barrier(Mpi::World());
      cache_env.DisableWrite();
      SurfaceResponseOperator loaded_response(curved_iodata, automatic_laplace);
      CHECK(loaded_response.GetPatchCount() == curved_response.GetPatchCount());
      CHECK(loaded_response.GetBasisSize() == curved_response.GetBasisSize());
      mfem::FunctionCoefficient curved_trace_coefficient(
          [](const mfem::Vector &x) { return x[0] + 0.5 * x[1] * x[1]; });
      mfem::ParGridFunction curved_trace_field(&automatic_laplace.GetH1Space().Get());
      curved_trace_field.ProjectCoefficient(curved_trace_coefficient);
      Vector curved_trace_true;
      curved_trace_field.GetTrueDofs(curved_trace_true);
      const auto fresh = curved_response.GetElectrostaticResponse(curved_trace_true);
      const auto reloaded = loaded_response.GetElectrostaticResponse(curved_trace_true);
      CHECK(fresh.domain_correction != 0.0);
      CHECK_THAT(reloaded.domain_correction, WithinRel(fresh.domain_correction, 1.0e-12));
      for (const auto &[interface, energy] : fresh.fabricated_surface_energy)
      {
        CHECK_THAT(reloaded.fabricated_surface_energy.at(interface),
                   WithinRel(energy, 1.0e-12));
      }
      std::ifstream cache_input(cache_path);
      REQUIRE(cache_input);
      json cache = json::parse(cache_input);
      CHECK(cache["Version"] == 25);
      REQUIRE(cache["Models"].size() == 2);
      for (auto &model : cache["Models"])
      {
        // Four sources per cubic blend; the weights carry the coupon-depth rescaling
        // (Lagrange weight x D_anchor / D_node), so they do not sum to one.
        REQUIRE(model["Blend"].size() == 4);
        for (const auto &source : model["Blend"])
        {
          CHECK(std::isfinite(source["Weight"].get<double>()));
          CHECK(!source["FabricatedMatrix"].get<std::string>().empty());
        }
        model.erase("Blend");
      }
      const auto stripped_path = temp.temp_dir / "response-geometry-curved-stripped.json";
      if (Mpi::Root(Mpi::World()))
      {
        std::ofstream stripped(stripped_path);
        stripped << cache.dump(2) << "\n";
      }
      Mpi::Barrier(Mpi::World());
      test::GeometryCacheEnvGuard stripped_cache_env(stripped_path.string(), false);
      CHECK_THROWS(SurfaceResponseOperator(curved_iodata, automatic_laplace));
    }

    const auto curved_requirements_path =
        temp.temp_dir / "surface-response-requirements-curved.json";
    WriteSurfaceResponseRequirements(curved_iodata, *automatic_meshes.back(),
                                     curved_requirements_path.string());
    std::ifstream curved_input(curved_requirements_path);
    REQUIRE(curved_input);
    const json curved_requirements = json::parse(curved_input);
    auto Lagrange = [](const std::vector<double> &nodes, double x)
    {
      std::vector<double> weights;
      for (std::size_t i = 0; i < nodes.size(); i++)
      {
        double w = 1.0;
        for (std::size_t j = 0; j < nodes.size(); j++)
        {
          if (j != i)
          {
            w *= (x - nodes[j]) / (nodes[i] - nodes[j]);
          }
        }
        weights.push_back(w);
      }
      return weights;
    };
    int curved_records = 0;
    for (const auto &record : curved_requirements["Requirements"])
    {
      if (record["Topology"] != "CurvedEdge")
      {
        continue;
      }
      curved_records++;
      CHECK(record["Status"] == "Interpolated");
      CHECK(record["Geometry"]["InterpolationRule"] == "cubic");
      CHECK_THAT(record["Geometry"]["KappaMax"].get<double>(), WithinAbs(0.8, 1.0e-12));
      const double kappa = record["Geometry"]["Kappa"].get<double>();
      const bool convex = record["Geometry"]["Convexity"] == "Convex";
      CHECK_THAT(kappa, WithinRel(convex ? 0.1 / 0.75 : 0.1 / 0.25, 1.0e-9));
      const std::vector<double> nodes = convex ? std::vector<double>{0.0, 0.1, 0.25, 0.5}
                                               : std::vector<double>{0.1, 0.25, 0.5, 0.8};
      const auto weights = Lagrange(nodes, kappa);
      REQUIRE(record["SelectedModels"].size() == 4);
      double sum = 0.0;
      for (std::size_t i = 0; i < 4; i++)
      {
        const auto &model = record["SelectedModels"][i];
        CHECK_THAT(model["Weight"].get<double>(), WithinAbs(weights[i], 1.0e-6));
        sum += model["Weight"].get<double>();
        if (nodes[i] == 0.0)
        {
          CHECK(model["Name"] == "isolated");
        }
        else
        {
          CHECK(model["Topology"] == "CurvedEdge");
        }
      }
      CHECK_THAT(sum, WithinAbs(1.0, 1.0e-6));
    }
    CHECK(curved_records == 2);

    // Exact-node and first-order rules (the same metal line at other matching radii; the
    // rule is keyed to 1 / StraightBendRadiusOverR = 0.1, not to the library's smallest
    // node). R = 0.075: the convex edge at r = 0.75 sits on the kappa = 0.1 node (exact),
    // the concave one at r = 0.25 is cubic at kappa 0.3. R = 0.025: the convex edge at
    // kappa = 1/30 is linear between the anchor and the 0.1 node (weights 2/3, 1/3), the
    // concave one exact at 0.1; without the 0.1 node the convex edge is refused (never a
    // linear rule on the next node).
    auto RescaledCurvedRun =
        [&](double R, const std::vector<std::string> &drop_models, const std::string &tag)
    {
      const auto path = temp.temp_dir / ("fabrication-process-curved-" + tag + ".json");
      if (Mpi::Root(Mpi::World()))
      {
        std::ifstream input(curved_library_path);
        json library = json::parse(input);
        library["MatchingRadius"] = R;
        json models = json::array();
        for (const auto &model : library["Models"])
        {
          if (std::find(drop_models.begin(), drop_models.end(),
                        model["Name"].get<std::string>()) == drop_models.end())
          {
            models.push_back(model);
          }
        }
        library["Models"] = models;
        std::ofstream output(path);
        output << library.dump(2) << "\n";
      }
      Mpi::Barrier(Mpi::World());
      auto config = curved_config;
      config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeDistances"] = {R};
      config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = path.string();
      return config;
    };
    auto CurvedRecords = [&](const json &config, const std::string &tag)
    {
      IoData iodata(config, false);
      iodata.boundaries.cracked_attributes.insert(9);
      iodata.boundaries.cracked_attributes.insert(10);
      const auto path =
          temp.temp_dir / ("surface-response-requirements-curved-" + tag + ".json");
      WriteSurfaceResponseRequirements(iodata, *automatic_meshes.back(), path.string());
      std::ifstream input(path);
      REQUIRE(input);
      const json requirements = json::parse(input);
      std::map<std::string, json> records;  // by convexity
      for (const auto &record : requirements["Requirements"])
      {
        if (record["Topology"] == "CurvedEdge")
        {
          records[record["Geometry"]["Convexity"].get<std::string>()] = record;
        }
      }
      REQUIRE(records.size() == 2);
      return records;
    };
    {
      const auto records = CurvedRecords(RescaledCurvedRun(0.075, {}, "exact"), "exact");
      const auto &convex = records.at("Convex");
      CHECK(convex["Status"] == "Exact");
      CHECK(convex["Geometry"]["InterpolationRule"] == "exact");
      CHECK_THAT(convex["Geometry"]["Kappa"].get<double>(), WithinAbs(0.1, 1.0e-12));
      CHECK_THAT(convex["Geometry"]["FirstOrderKappa"].get<double>(),
                 WithinAbs(0.1, 1.0e-12));
      REQUIRE(convex["SelectedModels"].size() == 1);
      CHECK(convex["SelectedModels"][0]["Name"] == "curved-Convex-0.100000");
      CHECK_THAT(convex["SelectedModels"][0]["Weight"].get<double>(),
                 WithinAbs(1.0, 1.0e-12));
      const auto &concave = records.at("Concave");
      CHECK(concave["Geometry"]["InterpolationRule"] == "cubic");
      CHECK_THAT(concave["Geometry"]["Kappa"].get<double>(), WithinAbs(0.3, 1.0e-12));
      CHECK(concave["SelectedModels"].size() == 4);
    }
    {
      const auto records = CurvedRecords(RescaledCurvedRun(0.025, {}, "linear"), "linear");
      const auto &convex = records.at("Convex");
      CHECK(convex["Status"] == "Interpolated");
      CHECK(convex["Geometry"]["InterpolationRule"] == "linear");
      CHECK_THAT(convex["Geometry"]["Kappa"].get<double>(), WithinAbs(1.0 / 30.0, 1.0e-12));
      REQUIRE(convex["SelectedModels"].size() == 2);
      CHECK(convex["SelectedModels"][0]["Name"] == "isolated");
      CHECK_THAT(convex["SelectedModels"][0]["Weight"].get<double>(),
                 WithinAbs(2.0 / 3.0, 1.0e-9));
      CHECK(convex["SelectedModels"][1]["Name"] == "curved-Convex-0.100000");
      CHECK_THAT(convex["SelectedModels"][1]["Weight"].get<double>(),
                 WithinAbs(1.0 / 3.0, 1.0e-9));
      const auto &concave = records.at("Concave");
      CHECK(concave["Geometry"]["InterpolationRule"] == "exact");
      CHECK(concave["SelectedModels"][0]["Name"] == "curved-Concave-0.100000");
    }
    {
      // No convex 0.1 node: kappa = 1/30 is in the first-order regime and is refused
      // (the 0.25 node is not used for a linear rule).
      const auto config =
          RescaledCurvedRun(0.025, {"curved-Convex-0.100000"}, "no-first-order-node");
      IoData iodata(config, false);
      iodata.boundaries.cracked_attributes.insert(9);
      iodata.boundaries.cracked_attributes.insert(10);
      CHECK_THROWS_WITH(SurfaceResponseOperator(iodata, automatic_laplace),
                        Catch::Matchers::ContainsSubstring("response matching failed"));
    }

    // Without concave coupons the concave edge is unmatched (reported, not straight).
    auto convex_only_config = curved_config;
    convex_only_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        convex_only_library_path.string();
    IoData convex_only_iodata(convex_only_config, false);
    convex_only_iodata.boundaries.cracked_attributes.insert(9);
    convex_only_iodata.boundaries.cracked_attributes.insert(10);
    CHECK_THROWS_WITH(SurfaceResponseOperator(convex_only_iodata, automatic_laplace),
                      Catch::Matchers::ContainsSubstring("response matching failed"));
    automatic_meshes.back()->SetAxisymmetric(false);
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator 3D CPW legacy electrostatic",
                 "[surfaceresponseoperator][3d][legacy][cpw][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  json config_3d = Cpw3dLegacyConfig(crack_policy);
  IoData iodata_3d(config_3d, false);
  auto mesh_3d = mesh::ReadMesh(iodata_3d, Mpi::World());
  const auto geometry_3d = ExtractMetalEdgeGeometry(
      *mesh_3d, iodata_3d.boundaries, JointNoiseExtractionFor(iodata_3d.boundaries));
  const auto segment_indices =
      GetInterfaceMetalEdgeSegmentIndices(geometry_3d, 1, InterfaceDielectric::SA);
  double physical_edge_length = 0.0;
  std::set<std::size_t> physical_edge_vertices;
  for (const std::size_t segment_index : segment_indices)
  {
    const auto &segment = geometry_3d.segments[segment_index];
    physical_edge_vertices.insert(segment.vertices.begin(), segment.vertices.end());
    const auto &p0 = geometry_3d.vertices[segment.vertices[0]].coordinate;
    const auto &p1 = geometry_3d.vertices[segment.vertices[1]].coordinate;
    double length_squared = 0.0;
    for (int d = 0; d < 3; d++)
    {
      length_squared += (p1[d] - p0[d]) * (p1[d] - p0[d]);
    }
    physical_edge_length += std::sqrt(length_squared);
  }
  const int physical_endpoint_count = static_cast<int>(std::count_if(
      physical_edge_vertices.begin(), physical_edge_vertices.end(),
      [&](std::size_t vertex)
      {
        return geometry_3d.vertices[vertex].physical_type == MetalEdgeVertexType::ENDPOINT;
      }));
  REQUIRE(physical_endpoint_count > 0);
  CHECK(static_cast<int>(
            std::count_if(physical_edge_vertices.begin(), physical_edge_vertices.end(),
                          [&](std::size_t vertex)
                          {
                            return geometry_3d.vertices[vertex].physical_type ==
                                       MetalEdgeVertexType::ENDPOINT &&
                                   geometry_3d.vertices[vertex].on_truncation_boundary;
                          })) == physical_endpoint_count);
  std::vector<std::unique_ptr<Mesh>> meshes_3d;
  meshes_3d.push_back(std::make_unique<Mesh>(std::move(mesh_3d)));
  LaplaceOperator laplace_3d(iodata_3d, meshes_3d);
  SurfaceResponseOperator response_3d(iodata_3d, laplace_3d);
  const auto &line_rule =
      mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2 * iodata_3d.solver.order);
  CHECK(response_3d.GetPatchCount() ==
        static_cast<int>(segment_indices.size()) * line_rule.GetNPoints());
  CHECK(response_3d.GetBasisSize() == 4 * response_3d.GetPatchCount());
  CHECK_THAT(response_3d.GetPatchWeight(), WithinRel(0.5 * physical_edge_length, 1.0e-12));
  CHECK(response_3d.HasSurfaceResponse());

  const auto endpoint_requirements_path =
      temp.temp_dir / "surface-response-requirements-endpoint.json";
  WriteSurfaceResponseRequirements(iodata_3d, *meshes_3d.back(),
                                   endpoint_requirements_path.string());
  std::ifstream endpoint_requirements_input(endpoint_requirements_path);
  REQUIRE(endpoint_requirements_input);
  const json endpoint_requirements = json::parse(endpoint_requirements_input);
  const auto endpoint_requirement = std::find_if(
      endpoint_requirements["Requirements"].begin(),
      endpoint_requirements["Requirements"].end(),
      [](const auto &requirement)
      {
        return requirement["Topology"] == "Endpoint" && requirement["Status"] == "Missing";
      });
  CHECK(endpoint_requirement == endpoint_requirements["Requirements"].end());

  auto endpoint_config_3d = config_3d;
  endpoint_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      endpoint_library_3d_path.string();
  IoData endpoint_iodata_3d(endpoint_config_3d, false);
  ShareCrackedAttributes(endpoint_iodata_3d, iodata_3d);
  LaplaceOperator endpoint_laplace_3d(endpoint_iodata_3d, meshes_3d);
  SurfaceResponseOperator endpoint_response_3d(endpoint_iodata_3d, endpoint_laplace_3d);
  CHECK(endpoint_response_3d.GetPatchCount() == response_3d.GetPatchCount());
  CHECK(endpoint_response_3d.GetBasisSize() == response_3d.GetBasisSize());
  CHECK_THAT(endpoint_response_3d.GetPatchWeight(),
             WithinRel(response_3d.GetPatchWeight(), 1.0e-12));

  auto coupled_config_3d = config_3d;
  for (auto &interface : coupled_config_3d["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 7.0};
  }
  coupled_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      coupled_library_3d_path.string();
  IoData coupled_iodata_3d(coupled_config_3d, false);
  coupled_iodata_3d.boundaries.cracked_attributes.insert(1);
  coupled_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(coupled_iodata_3d, iodata_3d);
  LaplaceOperator coupled_laplace_3d(coupled_iodata_3d, meshes_3d);
  SurfaceResponseOperator coupled_response_3d(coupled_iodata_3d, coupled_laplace_3d);
  CHECK(coupled_response_3d.GetPatchCount() ==
        static_cast<int>(segment_indices.size() / 2) * line_rule.GetNPoints());
  CHECK(coupled_response_3d.GetBasisSize() == 5 * coupled_response_3d.GetPatchCount());
  CHECK_THAT(coupled_response_3d.GetPatchWeight(),
             WithinRel(0.25 * physical_edge_length, 1.0e-12));
  CHECK(coupled_response_3d.HasSurfaceResponse());

  auto missing_pair_config_3d = coupled_config_3d;
  missing_pair_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      missing_pair_library_3d_path.string();
  missing_pair_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]
                        ["UnmatchedPolicy"] = "Warn";
  IoData missing_pair_iodata_3d(missing_pair_config_3d, false);
  missing_pair_iodata_3d.boundaries.cracked_attributes.insert(1);
  missing_pair_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(missing_pair_iodata_3d, iodata_3d);
  const auto missing_pair_requirements_path =
      temp.temp_dir / "surface-response-requirements-missing-pair.json";
  WriteSurfaceResponseRequirements(missing_pair_iodata_3d, *meshes_3d.back(),
                                   missing_pair_requirements_path.string());
  std::ifstream missing_pair_requirements_input(missing_pair_requirements_path);
  REQUIRE(missing_pair_requirements_input);
  const json missing_pair_requirements = json::parse(missing_pair_requirements_input);
  CHECK_FALSE(missing_pair_requirements["Complete"]);
  CHECK(missing_pair_requirements["Summary"]["Counts"]["Missing"].get<int>() > 0);
  const auto missing_pair_requirement =
      std::find_if(missing_pair_requirements["Requirements"].begin(),
                   missing_pair_requirements["Requirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "DifferentConductorGap" &&
                            requirement["Status"] == "Missing";
                   });
  REQUIRE(missing_pair_requirement != missing_pair_requirements["Requirements"].end());
  CHECK((*missing_pair_requirement)["Geometry"]["EdgeCount"] == 2);
  // The version-1 Separation is derived from the signature's SeparationOverR on the
  // recorded 1e-6 R signature grid (R = 7), hence the 7e-6 tolerance.
  CHECK_THAT((*missing_pair_requirement)["Geometry"]["Separation"].get<double>(),
             WithinAbs(12.0, 7.0e-6));

  auto interpolated_coupled_config_3d = coupled_config_3d;
  interpolated_coupled_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                ["Library"] = interpolated_coupled_library_3d_path.string();
  IoData interpolated_coupled_iodata_3d(interpolated_coupled_config_3d, false);
  interpolated_coupled_iodata_3d.boundaries.cracked_attributes.insert(1);
  interpolated_coupled_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(interpolated_coupled_iodata_3d, iodata_3d);
  LaplaceOperator interpolated_coupled_laplace_3d(interpolated_coupled_iodata_3d,
                                                  meshes_3d);
  SurfaceResponseOperator interpolated_coupled_response_3d(interpolated_coupled_iodata_3d,
                                                           interpolated_coupled_laplace_3d);
  CHECK(interpolated_coupled_response_3d.GetPatchCount() ==
        2 * coupled_response_3d.GetPatchCount());
  CHECK(interpolated_coupled_response_3d.GetBasisSize() ==
        2 * coupled_response_3d.GetBasisSize());
  CHECK_THAT(interpolated_coupled_response_3d.GetPatchWeight(),
             WithinRel(coupled_response_3d.GetPatchWeight(), 1.0e-12));
  {
    // The length-weighted census (lane v1loadcheck): each of an interpolated feature's two
    // members weighs its model weight, so the feature's edge counts once (the census of
    // the same geometry served by one model per feature).
    std::map<int, std::string> types;
    for (const int interface : coupled_response_3d.GetCoverageInterfaces())
    {
      types[interface] =
          ToString(coupled_iodata_3d.boundaries.postpro.dielectric.at(interface).type);
    }
    coupled_response_3d.ConfigureResolutionTypes(types);
    interpolated_coupled_response_3d.ConfigureResolutionTypes(types);
    const auto &single = coupled_response_3d.GetResolutionRunRecord().preflight;
    const auto &blended =
        interpolated_coupled_response_3d.GetResolutionRunRecord().preflight;
    REQUIRE(!single.empty());
    REQUIRE(single.size() == blended.size());
    for (std::size_t k = 0; k < single.size(); k++)
    {
      CHECK(single[k].edge_length > 0.0);
      CHECK(blended[k].edge_patches == 2 * single[k].edge_patches);
      CHECK_THAT(blended[k].edge_length, WithinRel(single[k].edge_length, 1.0e-12));
    }
  }

  auto parallel_cluster_config_3d = coupled_config_3d;
  for (auto &interface :
       parallel_cluster_config_3d["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 11.0};
  }
  parallel_cluster_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      parallel_cluster_library_3d_path.string();
  IoData parallel_cluster_iodata_3d(parallel_cluster_config_3d, false);
  parallel_cluster_iodata_3d.boundaries.cracked_attributes.insert(1);
  parallel_cluster_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(parallel_cluster_iodata_3d, iodata_3d);
  LaplaceOperator parallel_cluster_laplace_3d(parallel_cluster_iodata_3d, meshes_3d);
  SurfaceResponseOperator parallel_cluster_response_3d(parallel_cluster_iodata_3d,
                                                       parallel_cluster_laplace_3d);
  CHECK(parallel_cluster_response_3d.GetPatchCount() ==
        static_cast<int>(segment_indices.size() / 4) * line_rule.GetNPoints());
  // Conductor identity is the edge-connected metal component (phase 3): the two ground
  // planes cut by the simulation box are distinct conductors, so the CPW cross-section is
  // the three-conductor four-edge cluster (6 basis functions per patch, not 5).
  CHECK(parallel_cluster_response_3d.GetBasisSize() ==
        6 * parallel_cluster_response_3d.GetPatchCount());
  CHECK_THAT(parallel_cluster_response_3d.GetPatchWeight(),
             WithinRel(0.125 * physical_edge_length, 1.0e-12));

  const auto parallel_cluster_requirements_path =
      temp.temp_dir / "surface-response-requirements-parallel-cluster.json";
  WriteSurfaceResponseRequirements(parallel_cluster_iodata_3d, *meshes_3d.back(),
                                   parallel_cluster_requirements_path.string());
  std::ifstream parallel_cluster_requirements_input(parallel_cluster_requirements_path);
  REQUIRE(parallel_cluster_requirements_input);
  const json parallel_cluster_requirements =
      json::parse(parallel_cluster_requirements_input);
  const auto parallel_cluster_requirement =
      std::find_if(parallel_cluster_requirements["Requirements"].begin(),
                   parallel_cluster_requirements["Requirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "ParallelEdgeCluster" &&
                            requirement["Status"] == "Exact";
                   });
  REQUIRE(parallel_cluster_requirement !=
          parallel_cluster_requirements["Requirements"].end());
  CHECK((*parallel_cluster_requirement)["Geometry"]["EdgeCount"] == 4);
  CHECK((*parallel_cluster_requirement)["Geometry"]["Edges"].size() == 4);
  std::set<int> parallel_cluster_conductors;
  for (const auto &edge : (*parallel_cluster_requirement)["Geometry"]["Edges"])
  {
    const int conductor = edge["Conductor"];
    CHECK(conductor > 0);
    parallel_cluster_conductors.insert(conductor);
  }
  // Three geometric conductors (left ground, centre strip, right ground), see above.
  CHECK(parallel_cluster_conductors == std::set<int>{1, 2, 3});
  CHECK((*parallel_cluster_requirement)["TotalEdgeLength"].get<double>() > 0.0);
  // Version-1 record semantics (review fix-4 m-F): Count is the number of mesh segments
  // carrying the coupon (per_segment classes), Instances the number of FEATURE instances
  // grouped into the coupon and DistinctSignatures the number of distinct signatures among
  // them (the library builder's coupon Instances). One 4-edge stack along the CPW: one
  // instance with one signature over several segments.
  CHECK((*parallel_cluster_requirement)["Instances"] == 1);
  CHECK((*parallel_cluster_requirement)["DistinctSignatures"] == 1);
  CHECK((*parallel_cluster_requirement)["Count"].get<int>() >
        (*parallel_cluster_requirement)["Instances"].get<int>());
  CHECK((*parallel_cluster_requirement)["ParameterSpread"] == 0.0);

  // An exact multi-edge coupon is self-contained. It must not require redundant
  // two-edge models for every pair in the active cluster.
  auto parallel_cluster_only_config_3d = parallel_cluster_config_3d;
  parallel_cluster_only_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                 ["Library"] =
                                     parallel_cluster_only_library_3d_path.string();
  IoData parallel_cluster_only_iodata_3d(parallel_cluster_only_config_3d, false);
  parallel_cluster_only_iodata_3d.boundaries.cracked_attributes.insert(1);
  parallel_cluster_only_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(parallel_cluster_only_iodata_3d, iodata_3d);
  LaplaceOperator parallel_cluster_only_laplace_3d(parallel_cluster_only_iodata_3d,
                                                   meshes_3d);
  SurfaceResponseOperator parallel_cluster_only_response_3d(
      parallel_cluster_only_iodata_3d, parallel_cluster_only_laplace_3d);
  CHECK(parallel_cluster_only_response_3d.GetPatchCount() ==
        parallel_cluster_response_3d.GetPatchCount());
  CHECK(parallel_cluster_only_response_3d.GetBasisSize() ==
        parallel_cluster_response_3d.GetBasisSize());

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator 3D CPW Maxwell",
                 "[surfaceresponseoperator][3d][maxwell][cpw][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  // The electrostatic (Laplace, order 3) counterparts of the Maxwell operators below, built
  // on one mesh read (their own checks are the legacy electrostatic case's).
  json config_3d = Cpw3dLegacyConfig(crack_policy);
  IoData iodata_3d(config_3d, false);
  auto mesh_3d = mesh::ReadMesh(iodata_3d, Mpi::World());
  const auto geometry_3d = ExtractMetalEdgeGeometry(
      *mesh_3d, iodata_3d.boundaries, JointNoiseExtractionFor(iodata_3d.boundaries));
  const auto segment_indices =
      GetInterfaceMetalEdgeSegmentIndices(geometry_3d, 1, InterfaceDielectric::SA);
  std::vector<std::unique_ptr<Mesh>> meshes_3d;
  meshes_3d.push_back(std::make_unique<Mesh>(std::move(mesh_3d)));
  LaplaceOperator laplace_3d(iodata_3d, meshes_3d);
  SurfaceResponseOperator response_3d(iodata_3d, laplace_3d);

  auto coupled_config_3d = config_3d;
  for (auto &interface : coupled_config_3d["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 7.0};
  }
  coupled_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      coupled_library_3d_path.string();
  IoData coupled_iodata_3d(coupled_config_3d, false);
  coupled_iodata_3d.boundaries.cracked_attributes.insert(1);
  coupled_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(coupled_iodata_3d, iodata_3d);
  LaplaceOperator coupled_laplace_3d(coupled_iodata_3d, meshes_3d);
  SurfaceResponseOperator coupled_response_3d(coupled_iodata_3d, coupled_laplace_3d);

  auto interpolated_coupled_config_3d = coupled_config_3d;
  interpolated_coupled_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]
                                ["Library"] = interpolated_coupled_library_3d_path.string();
  IoData interpolated_coupled_iodata_3d(interpolated_coupled_config_3d, false);
  interpolated_coupled_iodata_3d.boundaries.cracked_attributes.insert(1);
  interpolated_coupled_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(interpolated_coupled_iodata_3d, iodata_3d);
  LaplaceOperator interpolated_coupled_laplace_3d(interpolated_coupled_iodata_3d,
                                                  meshes_3d);
  SurfaceResponseOperator interpolated_coupled_response_3d(interpolated_coupled_iodata_3d,
                                                           interpolated_coupled_laplace_3d);

  auto parallel_cluster_config_3d = coupled_config_3d;
  for (auto &interface :
       parallel_cluster_config_3d["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 11.0};
  }
  parallel_cluster_config_3d["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      parallel_cluster_library_3d_path.string();
  IoData parallel_cluster_iodata_3d(parallel_cluster_config_3d, false);
  parallel_cluster_iodata_3d.boundaries.cracked_attributes.insert(1);
  parallel_cluster_iodata_3d.boundaries.cracked_attributes.insert(2);
  ShareCrackedAttributes(parallel_cluster_iodata_3d, iodata_3d);
  LaplaceOperator parallel_cluster_laplace_3d(parallel_cluster_iodata_3d, meshes_3d);
  SurfaceResponseOperator parallel_cluster_response_3d(parallel_cluster_iodata_3d,
                                                       parallel_cluster_laplace_3d);

  // The Maxwell (SpaceOperator, order 1) problems: one mesh read for the PEC metal
  // configurations, one for the finite-impedance metal.
  auto maxwell_config_3d = config_3d;
  maxwell_config_3d["Problem"]["Type"] = "Eigenmode";
  maxwell_config_3d["Boundaries"]["Ground"]["Attributes"] = {1, 2};
  maxwell_config_3d["Boundaries"].erase("Terminal");
  maxwell_config_3d["Solver"] = {{"Order", 1},
                                 {"Eigenmode", {{"Target", 1.0}}},
                                 {"SurfaceResponseCorrection",
                                  {{"Library", library_3d_path.string()},
                                   {"TargetInterfaces", {1, 2, 3}},
                                   {"UnmatchedPolicy", "Error"},
                                   {"Developer", true},
                                   {"PatchConstruction", "Legacy"}}}};
  IoData maxwell_iodata_3d(maxwell_config_3d, false);
  auto maxwell_mesh_3d = mesh::ReadMesh(maxwell_iodata_3d, Mpi::World());
  std::vector<std::unique_ptr<Mesh>> maxwell_meshes_3d;
  maxwell_meshes_3d.push_back(std::make_unique<Mesh>(std::move(maxwell_mesh_3d)));
  SpaceOperator maxwell_space_3d(maxwell_iodata_3d, maxwell_meshes_3d);
  SurfaceResponseOperator maxwell_response_3d(maxwell_iodata_3d, maxwell_space_3d);
  CHECK(maxwell_response_3d.GetPatchCount() > 0);
  CHECK(maxwell_response_3d.HasSurfaceResponse());
  CHECK(maxwell_response_3d.GetTargetInterfaces() == std::set<int>{1, 2, 3});

  auto endpoint_maxwell_config_3d = maxwell_config_3d;
  endpoint_maxwell_config_3d["Solver"]["SurfaceResponseCorrection"]["Library"] =
      endpoint_library_3d_path.string();
  IoData endpoint_maxwell_iodata_3d(endpoint_maxwell_config_3d, false);
  ShareCrackedAttributes(endpoint_maxwell_iodata_3d, maxwell_iodata_3d);
  SpaceOperator endpoint_maxwell_space_3d(endpoint_maxwell_iodata_3d, maxwell_meshes_3d);
  SurfaceResponseOperator endpoint_maxwell_response_3d(endpoint_maxwell_iodata_3d,
                                                       endpoint_maxwell_space_3d);
  CHECK(endpoint_maxwell_response_3d.GetPatchCount() ==
        maxwell_response_3d.GetPatchCount());

  // A finite-impedance metal does not provide an interior equipotential anchor. The
  // automatic Maxwell trace instead references the local metal edge point and must still
  // reproduce a conservative quasi-electrostatic field.
  auto impedance_maxwell_config_3d = maxwell_config_3d;
  impedance_maxwell_config_3d["Boundaries"].erase("Ground");
  impedance_maxwell_config_3d["Boundaries"]["Impedance"] = {
      {{"Attributes", {1, 2}}, {"Ls", 1.0e-13}}};
  impedance_maxwell_config_3d["Solver"]["SurfaceResponseCorrection"]["Library"] =
      impedance_library_3d_path.string();
  IoData impedance_maxwell_iodata_3d(impedance_maxwell_config_3d, false);
  auto impedance_maxwell_mesh_3d =
      mesh::ReadMesh(impedance_maxwell_iodata_3d, Mpi::World());
  std::vector<std::unique_ptr<Mesh>> impedance_maxwell_meshes_3d;
  impedance_maxwell_meshes_3d.push_back(
      std::make_unique<Mesh>(std::move(impedance_maxwell_mesh_3d)));
  SpaceOperator impedance_maxwell_space_3d(impedance_maxwell_iodata_3d,
                                           impedance_maxwell_meshes_3d);
  SurfaceResponseOperator impedance_maxwell_response_3d(impedance_maxwell_iodata_3d,
                                                        impedance_maxwell_space_3d);
  CHECK(impedance_maxwell_response_3d.GetPatchCount() ==
        maxwell_response_3d.GetPatchCount());
  GridFunction impedance_maxwell_field(impedance_maxwell_space_3d.GetNDSpace(), true);
  mfem::Vector impedance_gradient(3);
  impedance_gradient = 0.0;
  impedance_gradient[1] = -1.0;
  mfem::VectorConstantCoefficient impedance_gradient_coefficient(impedance_gradient);
  impedance_maxwell_field.Real().ProjectCoefficient(impedance_gradient_coefficient);
  impedance_maxwell_field.Imag() = 0.0;
  const auto impedance_gradient_response =
      impedance_maxwell_response_3d.GetMaxwellResponse(impedance_maxwell_field, 0.0);
  CHECK(std::abs(impedance_gradient_response.domain_correction) > 0.0);
  CHECK(impedance_gradient_response.loop_residual < 1.0e-10);
  CHECK(impedance_gradient_response.boundary_law_verified);

  GridFunction maxwell_field(maxwell_space_3d.GetNDSpace(), true);
  mfem::Vector constant_field(3);
  constant_field[0] = 0.7;
  constant_field[1] = -0.4;
  constant_field[2] = 0.2;
  mfem::VectorConstantCoefficient field_coefficient(constant_field);
  maxwell_field.Real().ProjectCoefficient(field_coefficient);
  maxwell_field.Imag() = 0.0;
  GridFunction endpoint_maxwell_field(endpoint_maxwell_space_3d.GetNDSpace(), true);
  endpoint_maxwell_field.Real().ProjectCoefficient(field_coefficient);
  endpoint_maxwell_field.Imag() = 0.0;
  const auto endpoint_maxwell_result =
      endpoint_maxwell_response_3d.GetMaxwellResponse(endpoint_maxwell_field, 0.0);
  CHECK(endpoint_maxwell_result.loop_residual < 1.0e-10);
  const auto real_response = maxwell_response_3d.GetMaxwellResponse(maxwell_field, 0.0);
  CHECK(std::abs(real_response.domain_correction) > 0.0);
  CHECK(std::abs(real_response.domain_correction_fixed_flux) > 0.0);
  REQUIRE(real_response.fabricated_surface_energy.size() == 3);
  REQUIRE(real_response.fabricated_surface_energy_fixed_flux.size() == 3);
  for (const auto &[interface, energy] : real_response.fabricated_surface_energy_fixed_flux)
  {
    (void)interface;
    CHECK(energy > 0.0);
  }
  CHECK(real_response.loop_residual < 1.0e-10);
  CHECK(real_response.response_weighted_loop_residual < 1.0e-10);
  CHECK(real_response.loop_response_failure_fraction == 0.0);
  CHECK(real_response.kR == 0.0);
  CHECK(real_response.maximum_trace_closure_spread > 0.0);
  CHECK(real_response.response_weighted_trace_closure_spread > 0.0);
  CHECK(real_response.trace_closure_response_failure_fraction >= 0.0);
  CHECK(real_response.trace_closure_response_failure_fraction <= 1.0);
  CHECK_THAT(real_response.matched_length_fraction, WithinAbs(1.0, 1.0e-12));
  REQUIRE(real_response.matched_length_fraction_by_interface.size() == 3);
  for (const auto &[interface, fraction] :
       real_response.matched_length_fraction_by_interface)
  {
    (void)interface;
    CHECK_THAT(fraction, WithinAbs(1.0, 1.0e-12));
  }

  // The contour reconstruction is also the trace operator used by the self-consistent
  // Maxwell mass correction. Verify its energy identity and transpose symmetry.
  Vector field_true, correction_true;
  maxwell_field.Real().GetTrueDofs(field_true);
  field_true.SetSubVector(maxwell_space_3d.GetNDDbcTDofLists().back(), 0.0);
  maxwell_field.Real().SetFromTrueDofs(field_true);
  const auto operator_response = maxwell_response_3d.GetMaxwellResponse(maxwell_field, 0.0);
  maxwell_response_3d.Mult(field_true, correction_true);
  // The response's energy of the complex peak phasor is the time average (decision 2383).
  CHECK_THAT(0.5 * electromagnetics::TimeAverageWeight(true) *
                 linalg::Dot(Mpi::World(), field_true, correction_true),
             WithinRel(operator_response.domain_correction, 1.0e-10));

  Vector probe(field_true.Size()), correction_probe;
  auto *probe_data = probe.HostWrite();
  for (int i = 0; i < probe.Size(); i++)
  {
    probe_data[i] = std::sin(0.37 * (i + 1 + 11 * Mpi::Rank(Mpi::World())));
  }
  probe.SetSubVector(maxwell_space_3d.GetNDDbcTDofLists().back(), 0.0);
  maxwell_response_3d.Mult(probe, correction_probe);
  CHECK_THAT(linalg::Dot(Mpi::World(), probe, correction_true),
             WithinRel(linalg::Dot(Mpi::World(), field_true, correction_probe), 1.0e-10));

  // A Maxwell trace reconstructed from E = -grad(V) must reproduce the H1 coupon trace
  // relative to the PEC. This catches a missing contour-voltage gauge even when the
  // contour-loop residual and complex-field scaling tests pass.
  mfem::ParGridFunction potential(&laplace_3d.GetH1Space().Get());
  mfem::FunctionCoefficient potential_coefficient([](const mfem::Vector &x)
                                                  { return x[1]; });
  potential.ProjectCoefficient(potential_coefficient);
  Vector potential_true;
  potential.GetTrueDofs(potential_true);
  mfem::Vector normal_field(3);
  normal_field = 0.0;
  normal_field[1] = -1.0;
  mfem::VectorConstantCoefficient normal_field_coefficient(normal_field);
  maxwell_field.Real().ProjectCoefficient(normal_field_coefficient);
  maxwell_field.Imag() = 0.0;

  const auto electrostatic_correction = response_3d.GetEnergyCorrection(potential_true);
  const auto electrostatic_surfaces =
      response_3d.GetFabricatedSurfaceEnergy(potential_true);
  const auto electrostatic_response = response_3d.GetElectrostaticResponse(potential_true);
  const auto gradient_response = maxwell_response_3d.GetMaxwellResponse(maxwell_field, 0.0);
  CHECK_THAT(
      gradient_response.domain_correction,
      WithinRel(electromagnetics::TimeAverageWeight(true) * electrostatic_correction.domain,
                1.0e-10));
  REQUIRE(gradient_response.fabricated_surface_energy.size() ==
          electrostatic_surfaces.size());
  for (const auto &[interface, energy] : electrostatic_surfaces)
  {
    CHECK_THAT(gradient_response.fabricated_surface_energy.at(interface),
               WithinRel(electromagnetics::TimeAverageWeight(true) * energy, 1.0e-10));
    CHECK_THAT(gradient_response.fabricated_surface_energy_fixed_flux.at(interface),
               WithinRel(electromagnetics::TimeAverageWeight(true) *
                             electrostatic_response.fabricated_surface_energy_fixed_flux.at(
                                 interface),
                         1.0e-10));
  }
  CHECK_THAT(gradient_response.domain_correction_fixed_flux,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           electrostatic_response.domain_correction_fixed_flux,
                       1.0e-10));
  CHECK_THAT(
      gradient_response.response_weighted_trace_closure_spread,
      WithinRel(electrostatic_response.response_weighted_trace_closure_spread, 1.0e-10));
  CHECK_THAT(
      gradient_response.trace_closure_response_failure_fraction,
      WithinAbs(electrostatic_response.trace_closure_response_failure_fraction, 1.0e-12));
  CHECK(gradient_response.loop_residual < 1.0e-10);

  maxwell_field.Real().ProjectCoefficient(field_coefficient);
  maxwell_field.Imag() = maxwell_field.Real();
  const auto complex_response = maxwell_response_3d.GetMaxwellResponse(maxwell_field, 0.0);
  CHECK_THAT(complex_response.domain_correction,
             WithinRel(2.0 * real_response.domain_correction, 1.0e-10));
  CHECK_THAT(complex_response.domain_correction_fixed_flux,
             WithinRel(2.0 * real_response.domain_correction_fixed_flux, 1.0e-10));
  for (const auto &[interface, energy] : real_response.fabricated_surface_energy)
  {
    CHECK_THAT(complex_response.fabricated_surface_energy.at(interface),
               WithinRel(2.0 * energy, 1.0e-10));
  }
  for (const auto &[interface, energy] : real_response.fabricated_surface_energy_fixed_flux)
  {
    CHECK_THAT(complex_response.fabricated_surface_energy_fixed_flux.at(interface),
               WithinRel(2.0 * energy, 1.0e-10));
  }
  CHECK_THAT(complex_response.response_weighted_trace_closure_spread,
             WithinRel(real_response.response_weighted_trace_closure_spread, 1.0e-10));
  CHECK_THAT(complex_response.trace_closure_response_failure_fraction,
             WithinAbs(real_response.trace_closure_response_failure_fraction, 1.0e-12));

  mfem::VectorFunctionCoefficient rotational_field_coefficient(
      3,
      [](const mfem::Vector &x, mfem::Vector &field)
      {
        field[0] = -x[1];
        field[1] = 0.0;
        field[2] = 0.0;
      });
  maxwell_field.Real().ProjectCoefficient(rotational_field_coefficient);
  maxwell_field.Imag() = 0.0;
  const auto rotational_response =
      maxwell_response_3d.GetMaxwellResponse(maxwell_field, 0.0);
  CHECK(rotational_response.loop_residual > 0.05);
  CHECK(rotational_response.response_weighted_loop_residual > 0.0);
  CHECK(rotational_response.response_weighted_loop_residual <=
        rotational_response.loop_residual);
  CHECK(rotational_response.loop_response_failure_fraction > 0.0);
  CHECK(rotational_response.loop_response_failure_fraction <= 1.0);

  auto coupled_maxwell_config_3d = maxwell_config_3d;
  for (auto &interface :
       coupled_maxwell_config_3d["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 7.0};
  }
  coupled_maxwell_config_3d["Solver"]["SurfaceResponseCorrection"]["Library"] =
      coupled_library_3d_path.string();
  IoData coupled_maxwell_iodata_3d(coupled_maxwell_config_3d, false);
  ShareCrackedAttributes(coupled_maxwell_iodata_3d, maxwell_iodata_3d);
  SpaceOperator coupled_maxwell_space_3d(coupled_maxwell_iodata_3d, maxwell_meshes_3d);
  SurfaceResponseOperator coupled_maxwell_response_3d(coupled_maxwell_iodata_3d,
                                                      coupled_maxwell_space_3d);
  const auto &maxwell_line_rule = mfem::IntRules.Get(
      mfem::Geometry::SEGMENT, 2 * coupled_maxwell_iodata_3d.solver.order);
  CHECK(coupled_maxwell_response_3d.GetPatchCount() ==
        static_cast<int>(segment_indices.size() / 2) * maxwell_line_rule.GetNPoints());

  auto interpolated_coupled_maxwell_config_3d = coupled_maxwell_config_3d;
  interpolated_coupled_maxwell_config_3d["Solver"]["SurfaceResponseCorrection"]["Library"] =
      interpolated_coupled_library_3d_path.string();
  IoData interpolated_coupled_maxwell_iodata_3d(interpolated_coupled_maxwell_config_3d,
                                                false);
  ShareCrackedAttributes(interpolated_coupled_maxwell_iodata_3d, maxwell_iodata_3d);
  SpaceOperator interpolated_coupled_maxwell_space_3d(
      interpolated_coupled_maxwell_iodata_3d, maxwell_meshes_3d);
  SurfaceResponseOperator interpolated_coupled_maxwell_response_3d(
      interpolated_coupled_maxwell_iodata_3d, interpolated_coupled_maxwell_space_3d);
  CHECK(interpolated_coupled_maxwell_response_3d.GetPatchCount() ==
        2 * coupled_maxwell_response_3d.GetPatchCount());
  CHECK(interpolated_coupled_maxwell_response_3d.GetBasisSize() ==
        2 * coupled_maxwell_response_3d.GetBasisSize());

  GridFunction coupled_maxwell_field(coupled_maxwell_space_3d.GetNDSpace(), true);
  auto cpw_potential = [](const mfem::Vector &x)
  {
    const double distance = std::abs(x[0] - 62.0);
    if (distance <= 10.0)
    {
      return 1.0;
    }
    if (distance >= 22.0)
    {
      return 0.0;
    }
    const double t = (distance - 10.0) / 12.0;
    return 1.0 - 3.0 * t * t + 2.0 * t * t * t;
  };
  mfem::FunctionCoefficient transverse_potential_coefficient(cpw_potential);
  mfem::ParGridFunction maxwell_potential(&coupled_maxwell_space_3d.GetH1Space().Get());
  maxwell_potential.ProjectCoefficient(transverse_potential_coefficient);
  mfem::ParDiscreteLinearOperator gradient(&coupled_maxwell_space_3d.GetH1Space().Get(),
                                           &coupled_maxwell_space_3d.GetNDSpace().Get());
  gradient.AddDomainInterpolator(new mfem::GradientInterpolator());
  gradient.Assemble();
  gradient.Mult(maxwell_potential, coupled_maxwell_field.Real());
  coupled_maxwell_field.Real() *= -1.0;
  coupled_maxwell_field.Imag() = 0.0;
  const auto coupled_maxwell_result =
      coupled_maxwell_response_3d.GetMaxwellResponse(coupled_maxwell_field, 0.0);
  // These matrices differ only in the appended V_B - V_A coefficient, so a nonzero
  // domain correction proves that the independent conductor state is active.
  CHECK(std::abs(coupled_maxwell_result.domain_correction) > 0.0);
  CHECK(coupled_maxwell_result.fabricated_surface_energy.size() == 3);
  CHECK(coupled_maxwell_result.loop_residual < 1.0e-10);

  GridFunction interpolated_coupled_maxwell_field(
      interpolated_coupled_maxwell_space_3d.GetNDSpace(), true);
  mfem::ParGridFunction interpolated_maxwell_potential(
      &interpolated_coupled_maxwell_space_3d.GetH1Space().Get());
  interpolated_maxwell_potential.ProjectCoefficient(transverse_potential_coefficient);
  mfem::ParDiscreteLinearOperator interpolated_gradient(
      &interpolated_coupled_maxwell_space_3d.GetH1Space().Get(),
      &interpolated_coupled_maxwell_space_3d.GetNDSpace().Get());
  interpolated_gradient.AddDomainInterpolator(new mfem::GradientInterpolator());
  interpolated_gradient.Assemble();
  interpolated_gradient.Mult(interpolated_maxwell_potential,
                             interpolated_coupled_maxwell_field.Real());
  interpolated_coupled_maxwell_field.Real() *= -1.0;
  interpolated_coupled_maxwell_field.Imag() = 0.0;
  const auto interpolated_coupled_maxwell_result =
      interpolated_coupled_maxwell_response_3d.GetMaxwellResponse(
          interpolated_coupled_maxwell_field, 0.0);
  CHECK_THAT(interpolated_coupled_maxwell_result.maximum_library_distance,
             WithinRel(4.0 / 7.0, 1.0e-12));
  CHECK(interpolated_coupled_maxwell_result.loop_residual < 1.0e-10);

  mfem::ParGridFunction transverse_potential(&coupled_laplace_3d.GetH1Space().Get());
  transverse_potential.ProjectCoefficient(transverse_potential_coefficient);
  Vector transverse_potential_true;
  transverse_potential.GetTrueDofs(transverse_potential_true);
  const auto coupled_electrostatic_result =
      coupled_response_3d.GetElectrostaticResponse(transverse_potential_true);
  mfem::ParGridFunction interpolated_transverse_potential(
      &interpolated_coupled_laplace_3d.GetH1Space().Get());
  interpolated_transverse_potential.ProjectCoefficient(transverse_potential_coefficient);
  Vector interpolated_transverse_potential_true;
  interpolated_transverse_potential.GetTrueDofs(interpolated_transverse_potential_true);
  const auto interpolated_coupled_electrostatic_result =
      interpolated_coupled_response_3d.GetElectrostaticResponse(
          interpolated_transverse_potential_true);
  CHECK_THAT(interpolated_coupled_electrostatic_result.domain_correction,
             WithinRel(coupled_electrostatic_result.domain_correction, 1.0e-12));
  CHECK_THAT(interpolated_coupled_electrostatic_result.domain_correction_fixed_flux,
             WithinRel(coupled_electrostatic_result.domain_correction_fixed_flux, 1.0e-12));
  CHECK_THAT(interpolated_coupled_maxwell_result.domain_correction,
             WithinRel(coupled_maxwell_result.domain_correction, 1.0e-12));
  CHECK_THAT(interpolated_coupled_maxwell_result.domain_correction_fixed_flux,
             WithinRel(coupled_maxwell_result.domain_correction_fixed_flux, 1.0e-12));
  for (const auto &[interface, energy] :
       coupled_electrostatic_result.fabricated_surface_energy)
  {
    CHECK_THAT(
        interpolated_coupled_electrostatic_result.fabricated_surface_energy.at(interface),
        WithinRel(energy, 1.0e-12));
    CHECK_THAT(
        interpolated_coupled_electrostatic_result.fabricated_surface_energy_fixed_flux.at(
            interface),
        WithinRel(
            coupled_electrostatic_result.fabricated_surface_energy_fixed_flux.at(interface),
            1.0e-12));
    CHECK_THAT(
        interpolated_coupled_maxwell_result.fabricated_surface_energy.at(interface),
        WithinRel(coupled_maxwell_result.fabricated_surface_energy.at(interface), 1.0e-12));
    CHECK_THAT(
        interpolated_coupled_maxwell_result.fabricated_surface_energy_fixed_flux.at(
            interface),
        WithinRel(coupled_maxwell_result.fabricated_surface_energy_fixed_flux.at(interface),
                  1.0e-12));
  }
  CHECK_THAT(coupled_maxwell_result.domain_correction,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           coupled_electrostatic_result.domain_correction,
                       1.0e-10));
  CHECK_THAT(coupled_maxwell_result.domain_correction_fixed_flux,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           coupled_electrostatic_result.domain_correction_fixed_flux,
                       1.0e-10));
  for (const auto &[interface, energy] :
       coupled_electrostatic_result.fabricated_surface_energy)
  {
    CHECK_THAT(coupled_maxwell_result.fabricated_surface_energy.at(interface),
               WithinRel(electromagnetics::TimeAverageWeight(true) * energy, 1.0e-5));
    CHECK_THAT(
        coupled_maxwell_result.fabricated_surface_energy_fixed_flux.at(interface),
        WithinRel(electromagnetics::TimeAverageWeight(true) *
                      coupled_electrostatic_result.fabricated_surface_energy_fixed_flux.at(
                          interface),
                  1.0e-5));
  }

  auto parallel_cluster_maxwell_config_3d = coupled_maxwell_config_3d;
  for (auto &interface :
       parallel_cluster_maxwell_config_3d["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 11.0};
  }
  parallel_cluster_maxwell_config_3d["Solver"]["SurfaceResponseCorrection"]["Library"] =
      parallel_cluster_library_3d_path.string();
  IoData parallel_cluster_maxwell_iodata_3d(parallel_cluster_maxwell_config_3d, false);
  ShareCrackedAttributes(parallel_cluster_maxwell_iodata_3d, maxwell_iodata_3d);
  SpaceOperator parallel_cluster_maxwell_space_3d(parallel_cluster_maxwell_iodata_3d,
                                                  maxwell_meshes_3d);
  SurfaceResponseOperator parallel_cluster_maxwell_response_3d(
      parallel_cluster_maxwell_iodata_3d, parallel_cluster_maxwell_space_3d);
  CHECK(parallel_cluster_maxwell_response_3d.GetPatchCount() ==
        static_cast<int>(segment_indices.size() / 4) * maxwell_line_rule.GetNPoints());
  CHECK(parallel_cluster_maxwell_response_3d.GetBasisSize() ==
        6 * parallel_cluster_maxwell_response_3d.GetPatchCount());

  auto parallel_cluster_only_maxwell_config_3d = parallel_cluster_maxwell_config_3d;
  parallel_cluster_only_maxwell_config_3d["Solver"]["SurfaceResponseCorrection"]
                                         ["Library"] =
                                             parallel_cluster_only_library_3d_path.string();
  IoData parallel_cluster_only_maxwell_iodata_3d(parallel_cluster_only_maxwell_config_3d,
                                                 false);
  ShareCrackedAttributes(parallel_cluster_only_maxwell_iodata_3d, maxwell_iodata_3d);
  SpaceOperator parallel_cluster_only_maxwell_space_3d(
      parallel_cluster_only_maxwell_iodata_3d, maxwell_meshes_3d);
  SurfaceResponseOperator parallel_cluster_only_maxwell_response_3d(
      parallel_cluster_only_maxwell_iodata_3d, parallel_cluster_only_maxwell_space_3d);
  CHECK(parallel_cluster_only_maxwell_response_3d.GetPatchCount() ==
        parallel_cluster_maxwell_response_3d.GetPatchCount());
  CHECK(parallel_cluster_only_maxwell_response_3d.GetBasisSize() ==
        parallel_cluster_maxwell_response_3d.GetBasisSize());

  GridFunction parallel_cluster_maxwell_field(
      parallel_cluster_maxwell_space_3d.GetNDSpace(), true);
  mfem::ParGridFunction parallel_cluster_maxwell_potential(
      &parallel_cluster_maxwell_space_3d.GetH1Space().Get());
  parallel_cluster_maxwell_potential.ProjectCoefficient(transverse_potential_coefficient);
  mfem::ParDiscreteLinearOperator parallel_cluster_gradient(
      &parallel_cluster_maxwell_space_3d.GetH1Space().Get(),
      &parallel_cluster_maxwell_space_3d.GetNDSpace().Get());
  parallel_cluster_gradient.AddDomainInterpolator(new mfem::GradientInterpolator());
  parallel_cluster_gradient.Assemble();
  parallel_cluster_gradient.Mult(parallel_cluster_maxwell_potential,
                                 parallel_cluster_maxwell_field.Real());
  parallel_cluster_maxwell_field.Real() *= -1.0;
  parallel_cluster_maxwell_field.Imag() = 0.0;
  const auto parallel_cluster_maxwell_result =
      parallel_cluster_maxwell_response_3d.GetMaxwellResponse(
          parallel_cluster_maxwell_field, 0.0);

  mfem::ParGridFunction parallel_cluster_electrostatic_potential(
      &parallel_cluster_laplace_3d.GetH1Space().Get());
  parallel_cluster_electrostatic_potential.ProjectCoefficient(
      transverse_potential_coefficient);
  Vector parallel_cluster_electrostatic_true;
  parallel_cluster_electrostatic_potential.GetTrueDofs(parallel_cluster_electrostatic_true);
  const auto parallel_cluster_electrostatic_result =
      parallel_cluster_response_3d.GetElectrostaticResponse(
          parallel_cluster_electrostatic_true);
  CHECK(std::abs(parallel_cluster_maxwell_result.domain_correction) > 0.0);
  CHECK(parallel_cluster_maxwell_result.loop_residual < 1.0e-10);
  CHECK_THAT(parallel_cluster_maxwell_result.domain_correction,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           parallel_cluster_electrostatic_result.domain_correction,
                       1.0e-10));
  CHECK_THAT(
      parallel_cluster_maxwell_result.domain_correction_fixed_flux,
      WithinRel(electromagnetics::TimeAverageWeight(true) *
                    parallel_cluster_electrostatic_result.domain_correction_fixed_flux,
                1.0e-10));
  for (const auto &[interface, energy] :
       parallel_cluster_electrostatic_result.fabricated_surface_energy)
  {
    CHECK_THAT(parallel_cluster_maxwell_result.fabricated_surface_energy.at(interface),
               WithinRel(electromagnetics::TimeAverageWeight(true) * energy, 1.0e-5));
    CHECK_THAT(
        parallel_cluster_maxwell_result.fabricated_surface_energy_fixed_flux.at(interface),
        WithinRel(electromagnetics::TimeAverageWeight(true) *
                      parallel_cluster_electrostatic_result
                          .fabricated_surface_energy_fixed_flux.at(interface),
                  1.0e-4));
  }

  Vector cluster_state(parallel_cluster_maxwell_space_3d.GetNDSpace().GetTrueVSize());
  Vector cluster_probe(cluster_state.Size());
  auto *cluster_state_data = cluster_state.HostWrite();
  auto *cluster_probe_data = cluster_probe.HostWrite();
  for (int i = 0; i < cluster_state.Size(); i++)
  {
    cluster_state_data[i] = std::cos(0.19 * (i + 1 + 5 * Mpi::Rank(Mpi::World())));
    cluster_probe_data[i] = std::sin(0.27 * (i + 1 + 7 * Mpi::Rank(Mpi::World())));
  }
  cluster_state.SetSubVector(parallel_cluster_maxwell_space_3d.GetNDDbcTDofLists().back(),
                             0.0);
  cluster_probe.SetSubVector(parallel_cluster_maxwell_space_3d.GetNDDbcTDofLists().back(),
                             0.0);
  Vector cluster_correction, cluster_probe_correction;
  parallel_cluster_maxwell_response_3d.Mult(cluster_state, cluster_correction);
  parallel_cluster_maxwell_response_3d.Mult(cluster_probe, cluster_probe_correction);
  CHECK_THAT(linalg::Dot(Mpi::World(), cluster_probe, cluster_correction),
             WithinRel(linalg::Dot(Mpi::World(), cluster_state, cluster_probe_correction),
                       1.0e-10));

  // Exercise line reconstruction with a nontrivial discrete gradient. A globally
  // constant field does not detect integration errors when contour lines cross elements.
  mfem::FunctionCoefficient curved_potential_coefficient(
      [cpw_potential](const mfem::Vector &x)
      { return cpw_potential(x) + x[1] * (1.0 + 0.02 * x[0] + 0.03 * x[2]); });
  maxwell_potential.ProjectCoefficient(curved_potential_coefficient);
  gradient.Mult(maxwell_potential, coupled_maxwell_field.Real());
  coupled_maxwell_field.Real() *= -1.0;
  const auto curved_maxwell_result =
      coupled_maxwell_response_3d.GetMaxwellResponse(coupled_maxwell_field, 0.0);

  mfem::ParGridFunction electrostatic_potential(&coupled_laplace_3d.GetH1Space().Get());
  electrostatic_potential.ProjectCoefficient(curved_potential_coefficient);
  Vector electrostatic_potential_true;
  electrostatic_potential.GetTrueDofs(electrostatic_potential_true);
  const auto curved_electrostatic_result =
      coupled_response_3d.GetElectrostaticResponse(electrostatic_potential_true);
  CHECK_THAT(curved_maxwell_result.domain_correction,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           curved_electrostatic_result.domain_correction,
                       1.0e-10));
  CHECK_THAT(curved_maxwell_result.domain_correction_fixed_flux,
             WithinRel(electromagnetics::TimeAverageWeight(true) *
                           curved_electrostatic_result.domain_correction_fixed_flux,
                       1.0e-10));
  for (const auto &[interface, energy] :
       curved_electrostatic_result.fabricated_surface_energy)
  {
    CHECK_THAT(curved_maxwell_result.fabricated_surface_energy.at(interface),
               WithinRel(electromagnetics::TimeAverageWeight(true) * energy, 1.0e-2));
    CHECK_THAT(
        curved_maxwell_result.fabricated_surface_energy_fixed_flux.at(interface),
        WithinRel(electromagnetics::TimeAverageWeight(true) *
                      curved_electrostatic_result.fabricated_surface_energy_fixed_flux.at(
                          interface),
                  1.0e-2));
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator island corners",
                 "[surfaceresponseoperator][3d][corner][legacy][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  IoData concave_island_iodata(island_config, false);
  concave_island_iodata.boundaries.cracked_attributes.insert(9);
  auto island_geometry_mesh = MakeIslandMesh();
  const auto island_geometry =
      ExtractMetalEdgeGeometry(*island_geometry_mesh, concave_island_iodata.boundaries,
                               JointNoiseExtractionFor(concave_island_iodata.boundaries));
  const auto island_segments =
      GetInterfaceMetalEdgeSegmentIndices(island_geometry, 4, InterfaceDielectric::SA);
  std::set<std::size_t> island_vertices;
  double island_perimeter = 0.0;
  for (const std::size_t segment_index : island_segments)
  {
    const auto &segment = island_geometry.segments[segment_index];
    island_vertices.insert(segment.vertices.begin(), segment.vertices.end());
    const auto &p0 = island_geometry.vertices[segment.vertices[0]].coordinate;
    const auto &p1 = island_geometry.vertices[segment.vertices[1]].coordinate;
    double length_squared = 0.0;
    for (int d = 0; d < 3; d++)
    {
      length_squared += (p1[d] - p0[d]) * (p1[d] - p0[d]);
    }
    island_perimeter += std::sqrt(length_squared);
  }
  const int island_corners = static_cast<int>(
      std::count_if(island_vertices.begin(), island_vertices.end(),
                    [&](std::size_t vertex)
                    {
                      return island_geometry.vertices[vertex].physical_type ==
                             MetalEdgeVertexType::CORNER;
                    }));
  REQUIRE(island_corners == 4);
  CHECK_THAT(island_perimeter, WithinAbs(2.0, 1.0e-12));

  std::vector<std::unique_ptr<Mesh>> concave_island_meshes;
  concave_island_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
  LaplaceOperator concave_island_laplace(concave_island_iodata, concave_island_meshes);
  SurfaceResponseOperator concave_island_response(concave_island_iodata,
                                                  concave_island_laplace);
  const auto &island_line_rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2);
  CHECK(concave_island_response.GetPatchCount() ==
        static_cast<int>(island_segments.size()) * island_line_rule.GetNPoints());
  CHECK(concave_island_response.GetBasisSize() ==
        4 * concave_island_response.GetPatchCount());
  CHECK_THAT(concave_island_response.GetPatchWeight(),
             WithinRel(island_perimeter / 0.2, 1.0e-12));

  auto convex_island_config = island_config;
  convex_island_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      convex_library_3d_path.string();
  IoData convex_island_iodata(convex_island_config, false);
  convex_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> convex_island_meshes;
  convex_island_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
  LaplaceOperator convex_island_laplace(convex_island_iodata, convex_island_meshes);
  SurfaceResponseOperator convex_island_response(convex_island_iodata,
                                                 convex_island_laplace);
  const int removed_straight_patches = 2 * island_corners * island_line_rule.GetNPoints();
  CHECK(convex_island_response.GetPatchCount() == concave_island_response.GetPatchCount() -
                                                      removed_straight_patches +
                                                      island_corners);
  CHECK(convex_island_response.GetBasisSize() ==
        4 * (convex_island_response.GetPatchCount() - island_corners) +
            12 * island_corners);
  const double expected_convex_weight =
      (island_perimeter - 2.0 * island_corners * 0.2) / 0.2 + island_corners;
  CHECK_THAT(convex_island_response.GetPatchWeight(),
             WithinRel(expected_convex_weight, 1.0e-12));

  // Regression (lane J double count, decision 112(a)): a spatial (3D box) coupon adds the
  // energy within R of its edges (`Q_ij (J)` at the matching radius), not the whole-box
  // `Q_total_ij (J)` — the device keeps its own raw energy beyond R inside the box. The
  // island's convex corners are 3D box coupons: inflating their Q_total 3x with Q_ij
  // unchanged must leave the fabricated surface energy unchanged (the old assembly read
  // Q_total and grew), scaling Q_ij as well must change it (the corners contribute), and a
  // corner file without the within-R column or with its rows at another radius is refused.
  {
    mfem::ParGridFunction island_potential(&convex_island_laplace.GetH1Space().Get());
    mfem::FunctionCoefficient island_potential_coefficient(
        [](const mfem::Vector &x) { return x[1] * (1.0 + 0.3 * x[0] - 0.2 * x[2]); });
    island_potential.ProjectCoefficient(island_potential_coefficient);
    Vector island_potential_true;
    island_potential.GetTrueDofs(island_potential_true);
    const auto convex_island_result =
        convex_island_response.GetElectrostaticResponse(island_potential_true);
    REQUIRE(convex_island_result.fabricated_surface_energy.at(4) > 0.0);
    auto VariantConfig = [&](const auto &library_path)
    {
      auto config = convex_island_config;
      config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
          library_path.string();
      return config;
    };
    {
      IoData inflated_iodata(VariantConfig(inflated_box_convex_library_3d_path), false);
      inflated_iodata.boundaries.cracked_attributes.insert(9);
      SurfaceResponseOperator inflated_response(inflated_iodata, convex_island_laplace);
      const auto inflated_result =
          inflated_response.GetElectrostaticResponse(island_potential_true);
      CHECK_THAT(inflated_result.fabricated_surface_energy.at(4),
                 WithinRel(convex_island_result.fabricated_surface_energy.at(4), 1.0e-12));
      CHECK_THAT(inflated_result.fabricated_surface_energy_fixed_flux.at(4),
                 WithinRel(convex_island_result.fabricated_surface_energy_fixed_flux.at(4),
                           1.0e-12));
    }
    {
      IoData scaled_iodata(VariantConfig(scaled_convex_library_3d_path), false);
      scaled_iodata.boundaries.cracked_attributes.insert(9);
      SurfaceResponseOperator scaled_response(scaled_iodata, convex_island_laplace);
      const auto scaled_result =
          scaled_response.GetElectrostaticResponse(island_potential_true);
      CHECK(scaled_result.fabricated_surface_energy.at(4) >
            1.01 * convex_island_result.fabricated_surface_energy.at(4));
    }
    {
      IoData legacy_iodata(VariantConfig(legacy_compact_convex_library_3d_path), false);
      legacy_iodata.boundaries.cracked_attributes.insert(9);
      CHECK_THROWS(SurfaceResponseOperator(legacy_iodata, convex_island_laplace));
    }
    {
      IoData other_radius_iodata(VariantConfig(other_radius_convex_library_3d_path), false);
      other_radius_iodata.boundaries.cracked_attributes.insert(9);
      CHECK_THROWS(SurfaceResponseOperator(other_radius_iodata, convex_island_laplace));
    }
  }

  auto touching_geometry_mesh = MakeTouchingIslandMesh();
  const auto touching_geometry =
      ExtractMetalEdgeGeometry(*touching_geometry_mesh, convex_island_iodata.boundaries,
                               JointNoiseExtractionFor(convex_island_iodata.boundaries));
  const auto touching_segments =
      GetInterfaceMetalEdgeSegmentIndices(touching_geometry, 4, InterfaceDielectric::SA);
  std::set<std::size_t> touching_vertices;
  for (const std::size_t segment_index : touching_segments)
  {
    const auto &segment = touching_geometry.segments[segment_index];
    touching_vertices.insert(segment.vertices.begin(), segment.vertices.end());
  }
  const int touching_junctions = static_cast<int>(
      std::count_if(touching_vertices.begin(), touching_vertices.end(),
                    [&](std::size_t vertex)
                    {
                      return touching_geometry.vertices[vertex].physical_type ==
                             MetalEdgeVertexType::JUNCTION;
                    }));
  REQUIRE(touching_junctions == 1);

  std::vector<std::unique_ptr<Mesh>> touching_island_meshes;
  touching_island_meshes.push_back(std::make_unique<Mesh>(MakeTouchingIslandMesh()));
  LaplaceOperator touching_island_laplace(convex_island_iodata, touching_island_meshes);
  SurfaceResponseOperator touching_island_response(convex_island_iodata,
                                                   touching_island_laplace);
  auto junction_island_config = convex_island_config;
  junction_island_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      junction_library_3d_path.string();
  IoData junction_island_iodata(junction_island_config, false);
  junction_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> junction_island_meshes;
  junction_island_meshes.push_back(std::make_unique<Mesh>(MakeTouchingIslandMesh()));
  LaplaceOperator junction_island_laplace(junction_island_iodata, junction_island_meshes);
  SurfaceResponseOperator junction_island_response(junction_island_iodata,
                                                   junction_island_laplace);
  // Phase 3 of the identification fix: conductor identity is the edge-connected metal
  // component, so the two squares touching at one vertex are two conductors (a point
  // contact carries no galvanic connection); the legacy junction patch requires one
  // conductor on every arm and is not built. The vertex is reported as a PointContact.
  CHECK(junction_island_response.GetPatchCount() ==
        touching_island_response.GetPatchCount());
  CHECK(junction_island_response.GetBasisSize() == touching_island_response.GetBasisSize());
  CHECK_THAT(junction_island_response.GetPatchWeight(),
             WithinRel(touching_island_response.GetPatchWeight(), 1.0e-12));

#endif
}

// Lane setupmem-impl (decision 1553): with S1 a model's matrix files are read on the root
// and on the ranks that reference the model only, so a corrupt file fails on a subset of
// the ranks; the status exchange after the model loop and after the referenced build makes
// EVERY rank throw (exception mode) instead of leaving the others in the next collective.
// The island's convex-corner model with a truncated FabricatedMatrix (upper-triangular
// entries missing): the root throws the file's error, every other rank the exchange's, and
// the ranks stay in step (a construction after it succeeds as before it).
TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "SurfaceResponseOperator a corrupt model file fails on every rank (setupmem)",
    "[surfaceresponseoperator][setupmem][3d][corner][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const auto corrupt_matrix_path = temp.temp_dir / "setupmem-corrupt-corner-fabricated.csv";
  const auto corrupt_library_path =
      temp.temp_dir / "fabrication-process-setupmem-corrupt-corner-3d.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(convex_library_3d_path);
    REQUIRE(input);
    json library = json::parse(input);
    REQUIRE(library["Models"].size() == 2);
    auto &corner = library["Models"][1];
    REQUIRE(corner["Topology"] == "ConvexCorner");
    std::ifstream matrix_input(corner["FabricatedMatrix"].get<std::string>());
    REQUIRE(matrix_input);
    std::vector<std::string> lines;
    for (std::string line; std::getline(matrix_input, line);)
    {
      lines.push_back(line);
    }
    REQUIRE(lines.size() > 2);
    std::ofstream matrix_output(corrupt_matrix_path);
    for (std::size_t i = 0; i < 1 + (lines.size() - 1) / 2; i++)
    {
      matrix_output << lines[i] << "\n";
    }
    corner["FabricatedMatrix"] = corrupt_matrix_path.string();
    library["Name"] = "unit-test-process-convex-3d-corrupt-corner";
    std::ofstream output(corrupt_library_path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  json config = IslandConfig();
  config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      convex_library_3d_path.string();
  IoData iodata(config, false);
  iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
  LaplaceOperator laplace(iodata, meshes);
  const bool root = Mpi::Root(Mpi::World());
  const int size = Mpi::Size(Mpi::World());
  int clean_patch_count = 0;
  {
    SurfaceResponseOperator clean(iodata, laplace);
    clean_patch_count = clean.GetPatchCount();
    REQUIRE(clean.GetModelCount() == 2);
    // The ranks that read the corner model's files (the root reads every model's).
    int reading = (root || clean.ReferencesModelLocally(1)) ? 1 : 0;
    Mpi::GlobalSum(1, &reading, Mpi::World());
    WARN("setupmem: the corner model's files are read on " << reading << " of " << size
                                                           << " rank(s)");
  }
  auto corrupt_config = config;
  corrupt_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      corrupt_library_path.string();
  IoData corrupt_iodata(corrupt_config, false);
  corrupt_iodata.boundaries.cracked_attributes.insert(9);
  CHECK_THROWS_WITH(SurfaceResponseOperator(corrupt_iodata, laplace),
                    Catch::Matchers::ContainsSubstring(
                        root ? "is missing an upper-triangular entry"
                             : "The response-model matrices failed on another rank in "
                               "the model loop"));
  // The ranks are in step after the failure: the next construction's collectives match.
  SurfaceResponseOperator after(iodata, laplace);
  CHECK(after.GetPatchCount() == clean_patch_count);
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator cap-interior hats",
                 "[surfaceresponseoperator][3d][spatial][cache][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // Cap-interior hats (decision 112(b), library key InteriorTraceCount): the trailing basis
  // points of a spatial model lie on no contour and are ordinary trace coefficients. On the
  // offset corner pair (electrostatic, Collocated): the cap-hat library whose open paths
  // partition BasisPoints - InteriorTraceCount loads and, with zero hat rows, reproduces
  // the ring-only model's response exactly; a hat energy enters the fabricated surface
  // energy (and not the domain defect, equal in both coupons); the geometry cache carries
  // the key (round trip exact) and a cache without it fails the partition check; refused:
  // open paths summing to BasisPoints, the key without a TraceMesh, the key on a
  // translational model.
  {
    auto cap_hat_config = island_config;
    cap_hat_config["Boundaries"]["Terminal"] = {{{"Index", 1}, {"Attributes", {9}}},
                                                {{"Index", 2}, {"Attributes", {10}}}};
    cap_hat_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {9, 10};
    auto CapHatIoData = [&](const auto &library_path)
    {
      auto config = cap_hat_config;
      config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
          library_path.string();
      IoData iodata(config, false);
      iodata.boundaries.cracked_attributes.insert(9);
      iodata.boundaries.cracked_attributes.insert(10);
      return iodata;
    };
    std::vector<std::unique_ptr<Mesh>> cap_hat_meshes;
    cap_hat_meshes.push_back(std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
    IoData ring_only_iodata = CapHatIoData(spatial_cluster_library_3d_path);
    LaplaceOperator cap_hat_laplace(ring_only_iodata, cap_hat_meshes);
    SurfaceResponseOperator ring_only_response(ring_only_iodata, cap_hat_laplace);
    // One spatial edge-cluster patch (the two facing corners) among the isolated-edge and
    // convex-corner patches of the two islands: the hats add two coefficients.
    const int ring_only_patches = ring_only_response.GetPatchCount();
    const int ring_only_basis = ring_only_response.GetBasisSize();
    REQUIRE(ring_only_patches > 0);
    mfem::ParGridFunction cap_hat_potential(&cap_hat_laplace.GetH1Space().Get());
    mfem::FunctionCoefficient cap_hat_potential_coefficient(
        [](const mfem::Vector &x) { return x[1] * (1.0 + 0.3 * x[0] - 0.2 * x[2]); });
    cap_hat_potential.ProjectCoefficient(cap_hat_potential_coefficient);
    Vector cap_hat_potential_true;
    cap_hat_potential.GetTrueDofs(cap_hat_potential_true);
    const auto ring_only_result =
        ring_only_response.GetElectrostaticResponse(cap_hat_potential_true);
    REQUIRE(ring_only_result.fabricated_surface_energy.at(4) > 0.0);
    REQUIRE(ring_only_result.domain_correction != 0.0);

    IoData cap_hat_iodata = CapHatIoData(cap_hat_spatial_cluster_library_3d_path);
    SurfaceResponseOperator cap_hat_response(cap_hat_iodata, cap_hat_laplace);
    CHECK(cap_hat_response.GetPatchCount() == ring_only_patches);
    CHECK(cap_hat_response.GetBasisSize() == ring_only_basis + 2);
    const auto cap_hat_result =
        cap_hat_response.GetElectrostaticResponse(cap_hat_potential_true);
    CHECK_THAT(cap_hat_result.domain_correction,
               WithinRel(ring_only_result.domain_correction, 1.0e-12));
    CHECK_THAT(cap_hat_result.domain_correction_fixed_flux,
               WithinRel(ring_only_result.domain_correction_fixed_flux, 1.0e-9));
    CHECK_THAT(cap_hat_result.fabricated_surface_energy.at(4),
               WithinRel(ring_only_result.fabricated_surface_energy.at(4), 1.0e-12));
    CHECK_THAT(
        cap_hat_result.fabricated_surface_energy_fixed_flux.at(4),
        WithinRel(ring_only_result.fabricated_surface_energy_fixed_flux.at(4), 1.0e-9));

    IoData cap_hat_loaded_iodata =
        CapHatIoData(cap_hat_loaded_spatial_cluster_library_3d_path);
    SurfaceResponseOperator cap_hat_loaded_response(cap_hat_loaded_iodata, cap_hat_laplace);
    CHECK(cap_hat_loaded_response.GetBasisSize() == ring_only_basis + 2);
    const auto cap_hat_loaded_result =
        cap_hat_loaded_response.GetElectrostaticResponse(cap_hat_potential_true);
    CHECK_THAT(cap_hat_loaded_result.domain_correction,
               WithinRel(ring_only_result.domain_correction, 1.0e-12));
    // The one cluster patch among ~60 patches of the two islands: its two hats at a
    // 1e-12 J diagonal raise the interface's fabricated surface energy by ~0.26 %.
    CHECK(cap_hat_loaded_result.fabricated_surface_energy.at(4) >
          1.001 * ring_only_result.fabricated_surface_energy.at(4));

    {
      const auto cache_path = temp.temp_dir / "response-geometry-cap-hats.json";
      test::GeometryCacheEnvGuard cache_env(cache_path.string(), true);
      SurfaceResponseOperator written_response(cap_hat_loaded_iodata, cap_hat_laplace);
      Mpi::Barrier(Mpi::World());
      cache_env.DisableWrite();
      SurfaceResponseOperator reloaded_response(cap_hat_loaded_iodata, cap_hat_laplace);
      CHECK(reloaded_response.GetPatchCount() == ring_only_patches);
      CHECK(reloaded_response.GetBasisSize() == ring_only_basis + 2);
      const auto reloaded_result =
          reloaded_response.GetElectrostaticResponse(cap_hat_potential_true);
      CHECK_THAT(reloaded_result.domain_correction,
                 WithinRel(cap_hat_loaded_result.domain_correction, 1.0e-12));
      CHECK_THAT(reloaded_result.fabricated_surface_energy.at(4),
                 WithinRel(cap_hat_loaded_result.fabricated_surface_energy.at(4), 1.0e-12));
      std::ifstream cache_input(cache_path);
      REQUIRE(cache_input);
      json cache = json::parse(cache_input);
      cache_input.close();
      CHECK(cache["Version"] == 25);
      int cap_hat_models = 0;
      for (auto &model : cache["Models"])
      {
        if (model["Name"] == "offset-corner-pair-cap-hats")
        {
          cap_hat_models++;
          CHECK(model["InteriorTraceCount"] == 2);
          CHECK(model["SpatialBasis"] == true);
          model["InteriorTraceCount"] = 0;
        }
      }
      CHECK(cap_hat_models == 1);
      // Without the key the open paths partition four of six BasisPoints: refused.
      const auto stale_path = temp.temp_dir / "response-geometry-cap-hats-stale.json";
      if (Mpi::Root(Mpi::World()))
      {
        std::ofstream stale(stale_path);
        stale << cache.dump(2) << "\n";
      }
      Mpi::Barrier(Mpi::World());
      test::GeometryCacheEnvGuard stale_cache_env(stale_path.string(), false);
      CHECK_THROWS_WITH(SurfaceResponseOperator(cap_hat_loaded_iodata, cap_hat_laplace),
                        Catch::Matchers::ContainsSubstring("do not partition the contour"));
    }

    IoData cap_hat_full_partition_iodata =
        CapHatIoData(cap_hat_full_partition_library_3d_path);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(cap_hat_full_partition_iodata, cap_hat_laplace),
        Catch::Matchers::ContainsSubstring("OpenContourPaths contain an invalid"));
    IoData cap_hat_without_trace_mesh_iodata =
        CapHatIoData(cap_hat_without_trace_mesh_library_3d_path);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(cap_hat_without_trace_mesh_iodata, cap_hat_laplace),
        Catch::Matchers::ContainsSubstring("InteriorTraceCount requires"));
    IoData cap_hat_translational_iodata =
        CapHatIoData(cap_hat_translational_library_3d_path);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(cap_hat_translational_iodata, cap_hat_laplace),
        Catch::Matchers::ContainsSubstring("InteriorTraceCount requires"));
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator features patch construction",
                 "[surfaceresponseoperator][3d][features][placement][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // The island's perimeter and corner count (asserted by the island corners case).
  IoData concave_island_iodata(island_config, false);
  concave_island_iodata.boundaries.cracked_attributes.insert(9);
  const auto island_edges =
      SummarizeInterfaceEdges(*MakeIslandMesh(), concave_island_iodata.boundaries, 4);
  const int island_corners = island_edges.corners;
  const double island_perimeter = island_edges.length;
  // Features-driven patch construction (the default; SURFACE-RESPONSE-IDENTIFICATION.md
  // (e)): the preflight is the patch dry run. With the legacy convex library every feature
  // is Missing (its models map three interface types, the island's features carry SA only:
  // key-based matching, no parametric tolerance), so nothing is patched and the solve path
  // aborts under UnmatchedPolicy = Error. A signature-keyed library built from the
  // manifest's own features patches every feature exactly once: the corner windows as one
  // patch each in the feature frame, the isolated edges as one quadrature per portion.
  {
    auto features_island_config = island_config;
    auto &features_correction =
        features_island_config["Solver"]["Electrostatic"]["ResponseCorrection"];
    features_correction.erase("PatchConstruction");
    features_correction["Library"] = convex_library_3d_path.string();
    IoData features_island_iodata(features_island_config, false);
    features_island_iodata.boundaries.cracked_attributes.insert(9);
    REQUIRE(features_island_iodata.solver.electrostatic.response_correction
                ->patch_construction ==
            config::ElectrostaticSolverData::ResponseCorrectionData::PatchConstruction::
                FEATURES);
    auto features_mesh = MakeIslandMesh();
    Mesh features_island_mesh(std::move(features_mesh));
    const auto features_manifest_path =
        temp.temp_dir / "surface-response-requirements-features-island.json";
    const auto features_patches_path = temp.temp_dir / "surface-response-patches.csv";
    fs::remove(features_patches_path);
    WriteSurfaceResponseRequirements(features_island_iodata, features_island_mesh,
                                     features_manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream features_manifest_input(features_manifest_path);
    REQUIRE(features_manifest_input);
    const json features_manifest = json::parse(features_manifest_input);
    const auto &features = features_manifest["Identification"]["Features"];
    REQUIRE(features.size() == 8);  // 4 convex corners + 4 isolated edges
    for (const auto &feature : features)
    {
      CHECK(feature["Match"]["Status"] == "Missing");
      if (feature["Type"] == "ConvexCorner")
      {
        // The corner frame: x = the first arm, y = the second (counterclockwise about the
        // process normal), z = the process normal (design (b) 4).
        const auto axes =
            feature["Frame"]["Axes"].get<std::array<std::array<double, 3>, 3>>();
        CHECK_THAT(std::hypot(axes[0][0], axes[0][1], axes[0][2]), WithinAbs(1.0, 1.0e-12));
        CHECK_THAT(std::hypot(axes[1][0], axes[1][1], axes[1][2]), WithinAbs(1.0, 1.0e-12));
        CHECK_THAT(axes[2][1], WithinAbs(1.0, 1.0e-12));
        CHECK_THAT(axes[0][0] * axes[1][0] + axes[0][1] * axes[1][1] +
                       axes[0][2] * axes[1][2],
                   WithinAbs(0.0, 1.0e-12));
        // Right-handed: x cross y = z.
        CHECK_THAT(axes[0][2] * axes[1][0] - axes[0][0] * axes[1][2],
                   WithinAbs(1.0, 1.0e-12));
      }
    }
    auto ReadPatches = [](const fs::path &path)
    {
      std::ifstream input(path);
      REQUIRE(input);
      std::string line;
      std::getline(input, line);  // header
      std::vector<std::vector<std::string>> rows;
      while (std::getline(input, line))
      {
        std::vector<std::string> fields;
        std::stringstream stream(line);
        std::string field;
        while (std::getline(stream, field, ','))
        {
          fields.push_back(field);
        }
        rows.push_back(std::move(fields));
      }
      return rows;
    };
    CHECK(ReadPatches(features_patches_path).empty());
    {
      std::vector<std::unique_ptr<Mesh>> meshes;
      meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
      LaplaceOperator laplace(features_island_iodata, meshes);
      CHECK_THROWS_WITH(SurfaceResponseOperator(features_island_iodata, laplace),
                        ContainsSubstring("8 identified feature(s) have no library model"));
    }

    // Signature-keyed library from the manifest: the legacy corner matrices (12 knots, 3
    // contour groups) for the corners, the straight-edge matrices for the isolated edges.
    const auto signature_library_path =
        temp.temp_dir / "fabrication-process-signature-3d.json";
    if (Mpi::Root(Mpi::World()))
    {
      json signature_library = {{"Version", 2},
                                {"Name", "unit-test-signature-3d"},
                                {"MatchingRadius", 0.2},
                                {"CouponDepth", 0.2},
                                {"Models", json::array()}};
      std::set<std::string> hashes;
      for (const auto &feature : features)
      {
        if (!hashes.insert(feature["Hash"].get<std::string>()).second)
        {
          continue;
        }
        json model = {{"Name", feature["Type"].get<std::string>() + "-" +
                                   feature["Hash"].get<std::string>().substr(0, 12)},
                      {"Topology", feature["Type"]},
                      {"Signature", feature["Signature"]}};
        if (feature["Type"] == "ConvexCorner")
        {
          model["Angle"] = feature["Signature"]["AngleDegrees"];
          model["FabricatedMatrix"] = corner_fabricated_path.string();
          model["ThinMatrix"] = corner_thin_path.string();
          model["BasisPoints"] = corner_points_path.string();
          model["ContourGroups"] = {4, 4, 4};
        }
        else
        {
          model["FabricatedMatrix"] = fabricated_path.string();
          model["ThinMatrix"] = thin_path.string();
          model["BasisPoints"] = points_path.string();
        }
        signature_library["Models"].push_back(model);
      }
      std::ofstream output(signature_library_path);
      output << signature_library.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    features_correction["Library"] = signature_library_path.string();
    IoData signature_island_iodata(features_island_config, false);
    signature_island_iodata.boundaries.cracked_attributes.insert(9);
    const auto signature_manifest_path =
        temp.temp_dir / "surface-response-requirements-signature-island.json";
    WriteSurfaceResponseRequirements(signature_island_iodata, features_island_mesh,
                                     signature_manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream signature_manifest_input(signature_manifest_path);
    REQUIRE(signature_manifest_input);
    const json signature_manifest = json::parse(signature_manifest_input);
    const auto &signature_identification = signature_manifest["Identification"];
    std::map<int, json> features_by_id;
    for (const auto &feature : signature_identification["Features"])
    {
      CHECK(feature["Match"]["Status"] == "Matched");
      features_by_id.emplace(feature["Id"].get<int>(), feature);
    }
    const auto rows = ReadPatches(features_patches_path);
    // Columns: Patch, Feature, Topology, Model, ModelIndex, Weight, ModelWeight,
    // QuadratureWeight, SideFactor, CouponDepth, Segment, S0, S1, Origin(3), AxisU(3),
    // AxisV(3), AxisW(3), StripBegin, StripEnd.
    std::set<int> patched_features;
    std::map<int, std::set<std::tuple<int, double, double>>> intervals_by_feature;
    std::map<std::tuple<int, int, double, double>, double> quadrature_sums;
    int corner_patches = 0;
    double total_weight = 0.0, isolated_length = 0.0;
    std::set<std::array<double, 3>> corner_origins;
    for (const auto &row : rows)
    {
      REQUIRE(row.size() == 28);  // ..., StripBegin, StripEnd, DomainWeight (O-14)
      CHECK(row[27] == "1");
      const int feature = std::stoi(row[1]);
      patched_features.insert(feature);
      const double weight = std::stod(row[5]);
      total_weight += weight;
      const int segment = std::stoi(row[10]);
      const double s0 = std::stod(row[11]), s1 = std::stod(row[12]);
      if (features_by_id.at(feature)["Type"] == "ConvexCorner")
      {
        CHECK(segment == -1);
        CHECK_THAT(weight, WithinAbs(1.0, 1.0e-12));
        corner_patches++;
        corner_origins.insert({std::stod(row[13]), std::stod(row[14]), std::stod(row[15])});
        // The patch frame is the feature frame: a right-handed frame with z = the process
        // normal (0, 1, 0), x and y along the island edges.
        CHECK_THAT(std::stod(row[23]), WithinAbs(1.0, 1.0e-12));
        CHECK_THAT(std::abs(std::stod(row[16])) + std::abs(std::stod(row[18])),
                   WithinAbs(1.0, 1.0e-12));
        CHECK_THAT(std::stod(row[16]) * std::stod(row[21]) -
                       std::stod(row[18]) * std::stod(row[19]),
                   WithinAbs(-1.0, 1.0e-12));
      }
      else
      {
        CHECK(segment >= 0);
        CHECK(std::stod(row[8]) == 1.0);  // side factor of a single edge
        CHECK_THAT(std::stod(row[9]), WithinRel(0.2, 1.0e-12));  // coupon depth
        CHECK_THAT(weight, WithinRel(std::stod(row[7]) * (s1 - s0) / 0.2, 1.0e-12));
        if (intervals_by_feature[feature].insert({segment, s0, s1}).second)
        {
          isolated_length += s1 - s0;
        }
        quadrature_sums[{feature, segment, s0, s1}] += std::stod(row[7]);
      }
    }
    CHECK(patched_features.size() == features_by_id.size());
    CHECK(corner_patches == island_corners);
    CHECK(corner_origins.size() == static_cast<std::size_t>(island_corners));
    for (const auto &[key, sum] : quadrature_sums)
    {
      CHECK_THAT(sum, WithinAbs(1.0, 1.0e-12));
    }
    // Every portion of every isolated-edge feature is exactly one quadrature interval.
    for (const auto &[id, feature] : features_by_id)
    {
      if (feature["Type"] != "IsolatedEdge")
      {
        continue;
      }
      std::set<std::tuple<int, double, double>> portions;
      for (const auto &portion : feature["Portions"])
      {
        portions.insert(
            {portion[0].get<int>(), portion[1].get<double>(), portion[2].get<double>()});
      }
      CHECK(portions == intervals_by_feature.at(id));
    }
    // The whole perimeter minus the corner windows (R along each of the 8 arms) is
    // isolated.
    CHECK_THAT(isolated_length,
               WithinAbs(island_perimeter - 2.0 * island_corners * 0.2, 1.0e-9));
    CHECK_THAT(
        isolated_length,
        WithinAbs(signature_identification["Totals"]["AssignedLength"].get<double>() -
                      2.0 * island_corners * 0.2,
                  1.0e-9));
    CHECK_THAT(total_weight, WithinRel(isolated_length / 0.2 + island_corners, 1.0e-12));
    // The solve path builds the same patches (no field solve: the operator only assembles
    // the local coupon responses).
    std::vector<std::unique_ptr<Mesh>> signature_meshes;
    signature_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
    LaplaceOperator signature_laplace(signature_island_iodata, signature_meshes);
    SurfaceResponseOperator signature_response(signature_island_iodata, signature_laplace);
    CHECK(signature_response.GetPatchCount() == static_cast<int>(rows.size()));
    CHECK_THAT(signature_response.GetPatchWeight(), WithinRel(total_weight, 1.0e-12));
    CHECK(signature_response.GetBasisSize() ==
          4 * (static_cast<int>(rows.size()) - island_corners) + 12 * island_corners);
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator rounded islands",
                 "[surfaceresponseoperator][3d][curvature][rounded][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  const auto &island_line_rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2);
  json rounded_island_config = RoundedIslandConfig();
  IoData rounded_island_iodata(rounded_island_config, false);
  rounded_island_iodata.boundaries.cracked_attributes.insert(9);
  auto rounded_geometry_mesh = MakeIslandMesh(true);
  const auto rounded_geometry =
      ExtractMetalEdgeGeometry(*rounded_geometry_mesh, rounded_island_iodata.boundaries,
                               JointNoiseExtractionFor(rounded_island_iodata.boundaries));
  const auto rounded_segments =
      GetInterfaceMetalEdgeSegmentIndices(rounded_geometry, 4, InterfaceDielectric::SA);
  std::set<std::size_t> rounded_vertices;
  for (const std::size_t segment_index : rounded_segments)
  {
    const auto &segment = rounded_geometry.segments[segment_index];
    rounded_vertices.insert(segment.vertices.begin(), segment.vertices.end());
  }
  // Under the geometric joint noise rule (kJointNoiseSagittaOverRadius = 0.05, USER
  // decision 121 (B)) the sampled fillet joints (8-45 deg per chord on chords far below R:
  // implied sagitta (c / 2) tan(t / 4) below 0.05 R) are REGULAR joints of the perimeter
  // extraction (the 1 deg angular threshold of 117(4) made them corners); the
  // identification reads the non-collinear joints regardless and its arc rule fits the
  // fillets. The legacy per-group classifier below (PatchConstruction "Legacy", comparison
  // only) re-extracts the perimeter at its own 30 deg corner class
  // (kLegacyCornerTurnToleranceDegrees) so that its rounded-run rule reads the fillets as
  // REGULAR runs.
  CHECK(std::count_if(rounded_vertices.begin(), rounded_vertices.end(),
                      [&](std::size_t vertex)
                      {
                        return rounded_geometry.vertices[vertex].physical_type ==
                               MetalEdgeVertexType::CORNER;
                      }) == 0);

  std::vector<std::unique_ptr<Mesh>> rounded_island_meshes;
  rounded_island_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh(true)));
  LaplaceOperator rounded_island_laplace(rounded_island_iodata, rounded_island_meshes);
  SurfaceResponseOperator rounded_island_response(rounded_island_iodata,
                                                  rounded_island_laplace);
  constexpr int rounded_corner_count = 4;
  constexpr int remaining_straight_intervals = 8;
  CHECK(rounded_island_response.GetPatchCount() ==
        remaining_straight_intervals * island_line_rule.GetNPoints() +
            rounded_corner_count);
  CHECK(rounded_island_response.GetBasisSize() ==
        4 * remaining_straight_intervals * island_line_rule.GetNPoints() +
            12 * rounded_corner_count);
  CHECK_THAT(rounded_island_response.GetPatchWeight(), WithinRel(6.0, 1.0e-12));

  auto rounded_concave_island_config = island_config;
  rounded_concave_island_config["Solver"]["Electrostatic"]["ResponseCorrection"]
                               ["Library"] = rounded_concave_library_3d_path.string();
  rounded_concave_island_config["Boundaries"]["Ground"]["Attributes"].push_back(9);
  rounded_concave_island_config["Boundaries"].erase("Terminal");
  rounded_concave_island_config["Boundaries"]["Postprocessing"]["Dielectric"][0]
                               ["EdgeExcludeAttributes"] = {1, 2, 3, 4, 5, 6};
  IoData rounded_concave_island_iodata(rounded_concave_island_config, false);
  rounded_concave_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> rounded_concave_island_meshes;
  rounded_concave_island_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true, false, true)));
  LaplaceOperator rounded_concave_island_laplace(rounded_concave_island_iodata,
                                                 rounded_concave_island_meshes);
  SurfaceResponseOperator rounded_concave_island_response(rounded_concave_island_iodata,
                                                          rounded_concave_island_laplace);
  CHECK(rounded_concave_island_response.GetPatchCount() ==
        remaining_straight_intervals * island_line_rule.GetNPoints() +
            rounded_corner_count);
  CHECK(rounded_concave_island_response.GetBasisSize() ==
        4 * remaining_straight_intervals * island_line_rule.GetNPoints() +
            12 * rounded_corner_count);
  CHECK_THAT(rounded_concave_island_response.GetPatchWeight(), WithinRel(6.0, 1.0e-12));

  auto interpolated_rounded_island_config = rounded_island_config;
  interpolated_rounded_island_config["Solver"]["Electrostatic"]["ResponseCorrection"]
                                    ["Library"] =
                                        interpolated_rounded_library_3d_path.string();
  IoData interpolated_rounded_island_iodata(interpolated_rounded_island_config, false);
  interpolated_rounded_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> interpolated_rounded_island_meshes;
  interpolated_rounded_island_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true)));
  LaplaceOperator interpolated_rounded_island_laplace(interpolated_rounded_island_iodata,
                                                      interpolated_rounded_island_meshes);
  SurfaceResponseOperator interpolated_rounded_island_response(
      interpolated_rounded_island_iodata, interpolated_rounded_island_laplace);
  CHECK(interpolated_rounded_island_response.GetPatchCount() ==
        remaining_straight_intervals * island_line_rule.GetNPoints() +
            2 * rounded_corner_count);
  CHECK(interpolated_rounded_island_response.GetBasisSize() ==
        4 * remaining_straight_intervals * island_line_rule.GetNPoints() +
            2 * 12 * rounded_corner_count);
  CHECK_THAT(interpolated_rounded_island_response.GetPatchWeight(),
             WithinRel(6.0, 1.0e-12));
  auto unqualified_interpolated_rounded_island_config = rounded_island_config;
  unqualified_interpolated_rounded_island_config
      ["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
          unqualified_interpolated_rounded_library_3d_path.string();
  IoData unqualified_interpolated_rounded_island_iodata(
      unqualified_interpolated_rounded_island_config, false);
  unqualified_interpolated_rounded_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> unqualified_interpolated_rounded_island_meshes;
  unqualified_interpolated_rounded_island_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true)));
  LaplaceOperator unqualified_interpolated_rounded_island_laplace(
      unqualified_interpolated_rounded_island_iodata,
      unqualified_interpolated_rounded_island_meshes);
  CHECK_THROWS_WITH(
      SurfaceResponseOperator(unqualified_interpolated_rounded_island_iodata,
                              unqualified_interpolated_rounded_island_laplace),
      Catch::Matchers::ContainsSubstring(
          "Automatic fabrication-process response matching failed"));
  Vector interpolation_probe(rounded_island_response.Height());
  auto *interpolation_probe_data = interpolation_probe.HostWrite();
  for (int i = 0; i < interpolation_probe.Size(); i++)
  {
    interpolation_probe_data[i] = std::cos(0.17 * (i + 1 + 3 * Mpi::Rank(Mpi::World())));
  }
  Vector rounded_correction, interpolated_rounded_correction;
  rounded_island_response.Mult(interpolation_probe, rounded_correction);
  interpolated_rounded_island_response.Mult(interpolation_probe,
                                            interpolated_rounded_correction);
  interpolated_rounded_correction.Add(-1.0, rounded_correction);
  CHECK(linalg::Norml2(Mpi::World(), interpolated_rounded_correction) <=
        1.0e-12 * std::max(linalg::Norml2(Mpi::World(), rounded_correction), 1.0e-300));

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator high-order rounded island",
                 "[surfaceresponseoperator][3d][curvature][highorder][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  json rounded_island_config = RoundedIslandConfig();
  IoData rounded_island_iodata(rounded_island_config, false);
  rounded_island_iodata.boundaries.cracked_attributes.insert(9);
  // The linear rounded island (the rounded islands case asserts its patches).
  std::vector<std::unique_ptr<Mesh>> rounded_island_meshes;
  rounded_island_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh(true)));
  LaplaceOperator rounded_island_laplace(rounded_island_iodata, rounded_island_meshes);
  SurfaceResponseOperator rounded_island_response(rounded_island_iodata,
                                                  rounded_island_laplace);

  // The same fillet represented by coarse quadratic edges must select the same four
  // rounded-corner coupons and leave the same straight response intervals.
  std::vector<std::unique_ptr<Mesh>> high_order_rounded_island_meshes;
  high_order_rounded_island_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true, false, false, false, false, true)));
  LaplaceOperator high_order_rounded_island_laplace(rounded_island_iodata,
                                                    high_order_rounded_island_meshes);
  SurfaceResponseOperator high_order_rounded_island_response(
      rounded_island_iodata, high_order_rounded_island_laplace);
  CHECK(high_order_rounded_island_response.GetPatchCount() ==
        rounded_island_response.GetPatchCount());
  CHECK(high_order_rounded_island_response.GetBasisSize() ==
        rounded_island_response.GetBasisSize());
  CHECK_THAT(high_order_rounded_island_response.GetPatchWeight(),
             WithinRel(rounded_island_response.GetPatchWeight(), 1.0e-12));

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator high-order spatial cluster round trips",
                 "[surfaceresponseoperator][3d][highorder][placement][signature][Long]["
                 "Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // Nearby curved conductors require a spatial cluster rather than independent corner
  // responses. Preflight must retain sampled face loops without an eight-vertex cap, and
  // its exact mask must round-trip through the process library on the same geometry.
  json high_order_spatial_config = HighOrderSpatialConfig();
  IoData high_order_spatial_iodata(high_order_spatial_config, false);
  high_order_spatial_iodata.boundaries.cracked_attributes.insert(9);
  high_order_spatial_iodata.boundaries.cracked_attributes.insert(10);
  auto high_order_spatial_mesh = MakeIslandMesh(true, false, false, true, false, true);
  const auto high_order_spatial_requirements_path =
      temp.temp_dir / "surface-response-requirements-high-order-spatial.json";
  WriteSurfaceResponseRequirements(high_order_spatial_iodata, *high_order_spatial_mesh,
                                   high_order_spatial_requirements_path.string());
  std::ifstream high_order_spatial_requirements_input(high_order_spatial_requirements_path);
  REQUIRE(high_order_spatial_requirements_input);
  const auto high_order_spatial_requirements =
      json::parse(high_order_spatial_requirements_input);
  // The plan-view mask round trip is a legacy-classifier contract: the version-2
  // Requirements are derived from the identification features (matched by signature), so
  // the mask lives in the LegacyRequirements comparison table.
  const auto high_order_spatial_requirement =
      std::find_if(high_order_spatial_requirements["LegacyRequirements"].begin(),
                   high_order_spatial_requirements["LegacyRequirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "SpatialEdgeCluster" &&
                            requirement["Geometry"].contains("PlanViewFacets") &&
                            requirement["Geometry"].contains("PlanViewBoundary");
                   });
  REQUIRE(high_order_spatial_requirement !=
          high_order_spatial_requirements["LegacyRequirements"].end());
  const auto &high_order_spatial_facets =
      (*high_order_spatial_requirement)["Geometry"]["PlanViewFacets"];
  CHECK(std::any_of(high_order_spatial_facets.begin(), high_order_spatial_facets.end(),
                    [](const auto &facet) { return facet["Points"].size() > 8; }));

  std::ifstream exact_high_order_spatial_library_input(spatial_cluster_library_3d_path);
  REQUIRE(exact_high_order_spatial_library_input);
  auto exact_high_order_spatial_library =
      json::parse(exact_high_order_spatial_library_input);
  auto &exact_high_order_spatial_model = exact_high_order_spatial_library["Models"].back();
  exact_high_order_spatial_model["Name"] = "high-order-curved-spatial-exact-mask";
  exact_high_order_spatial_model["Edges"] =
      (*high_order_spatial_requirement)["Geometry"]["Edges"];
  for (auto &edge : exact_high_order_spatial_model["Edges"])
  {
    edge["BoundaryCondition"] = "PEC";
  }
  exact_high_order_spatial_model["PlanViewBoundary"] =
      (*high_order_spatial_requirement)["Geometry"]["PlanViewBoundary"];
  const auto exact_high_order_spatial_library_path =
      temp.temp_dir / "fabrication-process-high-order-spatial-exact-mask-3d.json";
  std::ofstream exact_high_order_spatial_library_output(
      exact_high_order_spatial_library_path);
  exact_high_order_spatial_library_output << exact_high_order_spatial_library.dump(2)
                                          << "\n";
  exact_high_order_spatial_library_output.close();

  high_order_spatial_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      exact_high_order_spatial_library_path.string();
  IoData exact_high_order_spatial_iodata(high_order_spatial_config, false);
  exact_high_order_spatial_iodata.boundaries.cracked_attributes.insert(9);
  exact_high_order_spatial_iodata.boundaries.cracked_attributes.insert(10);
  const auto exact_high_order_spatial_requirements_path =
      temp.temp_dir / "surface-response-requirements-high-order-spatial-exact.json";
  WriteSurfaceResponseRequirements(exact_high_order_spatial_iodata,
                                   *high_order_spatial_mesh,
                                   exact_high_order_spatial_requirements_path.string());
  std::ifstream exact_high_order_spatial_requirements_input(
      exact_high_order_spatial_requirements_path);
  REQUIRE(exact_high_order_spatial_requirements_input);
  const auto exact_high_order_spatial_requirements =
      json::parse(exact_high_order_spatial_requirements_input);
  // Legacy Edges/PlanViewBoundary model round trip (comparison table only; a version-2
  // model matches through its Signature, tested below).
  const auto matched_high_order_spatial =
      std::find_if(exact_high_order_spatial_requirements["LegacyRequirements"].begin(),
                   exact_high_order_spatial_requirements["LegacyRequirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "SpatialEdgeCluster" &&
                            requirement["Status"] == "Exact" &&
                            requirement["SelectedModels"][0]["Name"] ==
                                "high-order-curved-spatial-exact-mask";
                   });
  CHECK(matched_high_order_spatial !=
        exact_high_order_spatial_requirements["LegacyRequirements"].end());

  // Version-2 round trip: a model carrying a feature's canonical Signature matches that
  // feature by key (and only that feature), independent of the mesh ordering.
  {
    const auto &identification = high_order_spatial_requirements["Identification"];
    REQUIRE(identification["Version"] == 2);
    const auto cluster_feature = std::find_if(
        identification["Features"].begin(), identification["Features"].end(),
        [](const auto &feature) { return feature["Type"] == "SpatialEdgeCluster"; });
    REQUIRE(cluster_feature != identification["Features"].end());
    CHECK((*cluster_feature)["Match"]["Status"] == "Missing");
    auto signature_library = exact_high_order_spatial_library;
    auto &signature_model = signature_library["Models"].back();
    signature_model["Name"] = "v2-signature-cluster";
    signature_model["Signature"] = (*cluster_feature)["Signature"];
    const auto signature_library_path =
        temp.temp_dir / "fabrication-process-v2-signature-3d.json";
    high_order_spatial_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        signature_library_path.string();
    signature_model.erase("Edges");  // keyed and built by the Signature alone
    std::ofstream signature_library_output(signature_library_path);
    signature_library_output << signature_library.dump(2) << "\n";
    signature_library_output.close();
    IoData signature_iodata(high_order_spatial_config, false);
    signature_iodata.boundaries.cracked_attributes.insert(9);
    signature_iodata.boundaries.cracked_attributes.insert(10);
    const auto signature_requirements_path =
        temp.temp_dir / "surface-response-requirements-v2-signature.json";
    WriteSurfaceResponseRequirements(signature_iodata, *high_order_spatial_mesh,
                                     signature_requirements_path.string());
    std::ifstream signature_requirements_input(signature_requirements_path);
    REQUIRE(signature_requirements_input);
    const auto signature_requirements = json::parse(signature_requirements_input);
    const auto &signature_identification = signature_requirements["Identification"];
    CHECK(signature_identification["GeometryDigest"] == identification["GeometryDigest"]);
    int matched_clusters = 0;
    for (const auto &feature : signature_identification["Features"])
    {
      if (feature["Match"]["Status"] == "Matched")
      {
        CHECK(feature["Type"] == "SpatialEdgeCluster");
        CHECK(feature["Hash"] == (*cluster_feature)["Hash"]);
        CHECK(feature["Match"]["Model"] == "v2-signature-cluster");
        matched_clusters++;
      }
    }
    CHECK(matched_clusters >= 1);
    CHECK(std::any_of(signature_requirements["Requirements"].begin(),
                      signature_requirements["Requirements"].end(),
                      [](const auto &requirement)
                      {
                        return requirement["Topology"] == "SpatialEdgeCluster" &&
                               requirement["Status"] == "Exact";
                      }));

    // A version-2 model that also stores its Edges in the canonical frame (the library
    // builder's contract: Point = P x R, Interval along gap x normal, the Signature's own
    // portions, an arc portion chorded at 5 deg / 0.25 R as signature_library
    // .cluster_plan_view_edges does) is placed with the identity map, so the patch dry run
    // maps every model edge endpoint onto the feature's portions in the mesh: a straight
    // edge endpoint onto a portion endpoint, a chord endpoint onto the fitted arc within
    // the claimed angular range. (A re-canonicalisation of the stored Edges read the arc
    // chords / the tangent of the opposite sign in another frame and placed the coupon
    // elsewhere on the device: the 2394fdb0c failure class.)
    {
      auto edges_library = signature_library;
      auto &edges_model = edges_library["Models"].back();
      edges_model["Name"] = "v2-signature-cluster-edges";
      const double radius = edges_library["MatchingRadius"].get<double>();
      edges_model["Interfaces"] = SignatureInterfaces((*cluster_feature)["Signature"]);
      edges_model["Edges"] = ChordedSignatureEdges((*cluster_feature)["Signature"], radius);
      CHECK(edges_model["Edges"].size() >
            (*cluster_feature)["Signature"]["Portions"].size());
      const auto edges_library_path =
          temp.temp_dir / "fabrication-process-v2-signature-edges-3d.json";
      std::ofstream edges_library_output(edges_library_path);
      edges_library_output << edges_library.dump(2) << "\n";
      edges_library_output.close();
      auto edges_config = high_order_spatial_config;
      auto &edges_correction =
          edges_config["Solver"]["Electrostatic"]["ResponseCorrection"];
      edges_correction["Library"] = edges_library_path.string();
      edges_correction.erase("PatchConstruction");  // Features (the default)
      IoData edges_iodata(edges_config, false);
      edges_iodata.boundaries.cracked_attributes.insert(9);
      edges_iodata.boundaries.cracked_attributes.insert(10);
      const auto edges_requirements_path =
          temp.temp_dir / "surface-response-requirements-v2-signature-edges.json";
      const auto edges_patches_path = temp.temp_dir / "surface-response-patches.csv";
      WriteSurfaceResponseRequirements(edges_iodata, *high_order_spatial_mesh,
                                       edges_requirements_path.string());
      std::ifstream edges_requirements_input(edges_requirements_path);
      REQUIRE(edges_requirements_input);
      const auto edges_requirements = json::parse(edges_requirements_input);
      const auto &edges_identification = edges_requirements["Identification"];
      const auto patch_rows = ReadPatchRows(edges_patches_path);
      int checked_clusters = 0;
      for (const auto &feature : edges_identification["Features"])
      {
        if (feature["Type"] != "SpatialEdgeCluster")
        {
          continue;
        }
        REQUIRE(feature["Match"]["Status"] == "Matched");
        REQUIRE(feature["Match"]["Model"] == "v2-signature-cluster-edges");
        CheckPlacedModelEdges(feature, edges_identification, patch_rows,
                              edges_model["Edges"], 1.0e-6 * radius);
        checked_clusters++;
      }
      CHECK(checked_clusters >= 1);
    }
  }

#endif
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "SurfaceResponseOperator spatial cluster contracts on a linear rounded mesh",
    "[surfaceresponseoperator][3d][placement][signature][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // The version-2 library contracts of the high-order spatial cluster case on the same two
  // rounded islands with linear fillets (the arcs are the fitted linear fillets): the
  // identification costs 1e-2 of the quadratic mesh's.
  json linear_spatial_config = HighOrderSpatialConfig();
  IoData linear_spatial_iodata(linear_spatial_config, false);
  linear_spatial_iodata.boundaries.cracked_attributes.insert(9);
  linear_spatial_iodata.boundaries.cracked_attributes.insert(10);
  auto linear_spatial_mesh = MakeIslandMesh(true, false, false, true);
  const auto linear_spatial_requirements_path =
      temp.temp_dir / "surface-response-requirements-linear-spatial.json";
  WriteSurfaceResponseRequirements(linear_spatial_iodata, *linear_spatial_mesh,
                                   linear_spatial_requirements_path.string());
  std::ifstream linear_spatial_requirements_input(linear_spatial_requirements_path);
  REQUIRE(linear_spatial_requirements_input);
  const auto linear_spatial_requirements = json::parse(linear_spatial_requirements_input);
  // The plan-view mask round trip is a legacy-classifier contract: the version-2
  // Requirements are derived from the identification features (matched by signature), so
  // the mask lives in the LegacyRequirements comparison table.
  const auto linear_spatial_requirement =
      std::find_if(linear_spatial_requirements["LegacyRequirements"].begin(),
                   linear_spatial_requirements["LegacyRequirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "SpatialEdgeCluster" &&
                            requirement["Geometry"].contains("PlanViewFacets") &&
                            requirement["Geometry"].contains("PlanViewBoundary");
                   });
  REQUIRE(linear_spatial_requirement !=
          linear_spatial_requirements["LegacyRequirements"].end());
  std::ifstream exact_linear_spatial_library_input(spatial_cluster_library_3d_path);
  REQUIRE(exact_linear_spatial_library_input);
  auto exact_linear_spatial_library = json::parse(exact_linear_spatial_library_input);
  auto &exact_linear_spatial_model = exact_linear_spatial_library["Models"].back();
  exact_linear_spatial_model["Name"] = "linear-curved-spatial-exact-mask";
  exact_linear_spatial_model["Edges"] = (*linear_spatial_requirement)["Geometry"]["Edges"];
  for (auto &edge : exact_linear_spatial_model["Edges"])
  {
    edge["BoundaryCondition"] = "PEC";
  }
  exact_linear_spatial_model["PlanViewBoundary"] =
      (*linear_spatial_requirement)["Geometry"]["PlanViewBoundary"];
  const auto exact_linear_spatial_library_path =
      temp.temp_dir / "fabrication-process-linear-spatial-exact-mask-3d.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream exact_linear_spatial_library_output(exact_linear_spatial_library_path);
    exact_linear_spatial_library_output << exact_linear_spatial_library.dump(2) << "\n";
    exact_linear_spatial_library_output.close();
  }
  Mpi::Barrier(Mpi::World());

  // Version-2 round trip: a model carrying a feature's canonical Signature matches that
  // feature by key (and only that feature), independent of the mesh ordering.
  {
    const auto &identification = linear_spatial_requirements["Identification"];
    REQUIRE(identification["Version"] == 2);
    const auto cluster_feature = std::find_if(
        identification["Features"].begin(), identification["Features"].end(),
        [](const auto &feature) { return feature["Type"] == "SpatialEdgeCluster"; });
    REQUIRE(cluster_feature != identification["Features"].end());
    CHECK((*cluster_feature)["Match"]["Status"] == "Missing");
    auto signature_library = exact_linear_spatial_library;
    auto &signature_model = signature_library["Models"].back();
    signature_model["Name"] = "v2-signature-cluster";
    signature_model["Signature"] = (*cluster_feature)["Signature"];
    const auto signature_library_path =
        temp.temp_dir / "fabrication-process-v2-signature-3d.json";
    linear_spatial_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        signature_library_path.string();
    // A Signature model's Edges must be the Signature's portions in its canonical frame:
    // the legacy Edges inherited here (the classifier's mesh-frame description, process
    // normal +y) are refused at library load (fail closed), never re-canonicalised.
    if (Mpi::Root(Mpi::World()))
    {
      std::ofstream output(signature_library_path);
      output << signature_library.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    {
      IoData legacy_edges_iodata(linear_spatial_config, false);
      legacy_edges_iodata.boundaries.cracked_attributes.insert(9);
      legacy_edges_iodata.boundaries.cracked_attributes.insert(10);
      CHECK_THROWS_WITH(
          WriteSurfaceResponseRequirements(
              legacy_edges_iodata, *linear_spatial_mesh,
              (temp.temp_dir / "surface-response-requirements-v2-legacy-edges.json")
                  .string()),
          Catch::Matchers::ContainsSubstring("canonical frame"));
    }
    // The load-time contract is not geometric only: a cluster whose geometry is symmetric
    // under x -> -x but whose labels are not (two facing edges of different conductors, the
    // left one with the full interface set, the right one with SA alone) has mirrored
    // Edges that land on the portions exactly, with every Conductor / InterfaceSlot
    // attached to the wrong portion; the correct Edges load, the mirrored Edges and the
    // Edges with the interface slots exchanged are refused.
    {
      auto labelled_library = signature_library;
      auto &labelled_model = labelled_library["Models"].back();
      labelled_model["Name"] = "v2-signature-cluster-asymmetric-labels";
      labelled_model["Signature"] = {{"Type", "SpatialEdgeCluster"},
                                     {"EdgeCount", 2},
                                     {"Portions",
                                      {{{"Conductor", 1},
                                        {"Gap", {1.0, 0.0}},
                                        {"Interfaces", {"MA", "MS", "SA"}},
                                        {"Law", "{\"Type\":\"PEC\"}"},
                                        {"P", {-1.0, -1.0, -1.0, 1.0}}},
                                       {{"Conductor", 2},
                                        {"Gap", {-1.0, 0.0}},
                                        {"Interfaces", {"SA"}},
                                        {"Law", "{\"Type\":\"PEC\"}"},
                                        {"P", {1.0, -1.0, 1.0, 1.0}}}}},
                                     {"Vertices", json::array()}};
      const double radius = labelled_library["MatchingRadius"].get<double>();
      labelled_model["Interfaces"] = SignatureInterfaces(labelled_model["Signature"]);
      labelled_model["Edges"] = ChordedSignatureEdges(labelled_model["Signature"], radius);
      REQUIRE(labelled_model["Edges"].size() == 2);
      REQUIRE(labelled_model["Edges"][0]["InterfaceSlot"] == 0);  // [MA, MS, SA]
      REQUIRE(labelled_model["Edges"][1]["InterfaceSlot"] == 1);  // [SA]
      const auto labelled_library_path =
          temp.temp_dir / "fabrication-process-v2-signature-asymmetric-labels-3d.json";
      auto labelled_config = linear_spatial_config;
      labelled_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
          labelled_library_path.string();
      auto WriteAndIdentify = [&](const json &library, const std::string &suffix)
      {
        if (Mpi::Root(Mpi::World()))
        {
          std::ofstream output(labelled_library_path);
          output << library.dump(2) << "\n";
        }
        Mpi::Barrier(Mpi::World());
        IoData iodata(labelled_config, false);
        iodata.boundaries.cracked_attributes.insert(9);
        iodata.boundaries.cracked_attributes.insert(10);
        WriteSurfaceResponseRequirements(
            iodata, *linear_spatial_mesh,
            (temp.temp_dir /
             ("surface-response-requirements-v2-labels-" + suffix + ".json"))
                .string());
      };
      CHECK_NOTHROW(WriteAndIdentify(labelled_library, "correct"));
      // Mirror x -> -x: Point.x and GapDirection.x change sign, the Interval (along
      // gap x normal, which flips) is reversed; every endpoint lands on the other portion.
      auto mirrored_library = labelled_library;
      for (auto &edge : mirrored_library["Models"].back()["Edges"])
      {
        edge["Point"][0] = -edge["Point"][0].get<double>();
        edge["GapDirection"][0] = -edge["GapDirection"][0].get<double>();
        const auto interval = edge["Interval"].get<std::array<double, 2>>();
        edge["Interval"] = {-interval[1], -interval[0]};
      }
      CHECK_THROWS_WITH(WriteAndIdentify(mirrored_library, "mirrored"),
                        Catch::Matchers::ContainsSubstring("relabelled Conductor") &&
                            Catch::Matchers::ContainsSubstring(
                                "(Conductor 1, InterfaceSlot 0 = [MA, MS, SA]) lies on "
                                "Signature portion 1 (Conductor 2, Interfaces [SA])"));
      // The right geometry and conductors with the interface slots exchanged.
      auto swapped_slots_library = labelled_library;
      swapped_slots_library["Models"].back()["Edges"][0]["InterfaceSlot"] = 1;
      swapped_slots_library["Models"].back()["Edges"][1]["InterfaceSlot"] = 0;
      CHECK_THROWS_WITH(WriteAndIdentify(swapped_slots_library, "swapped-slots"),
                        Catch::Matchers::ContainsSubstring("relabelled Conductor") &&
                            Catch::Matchers::ContainsSubstring(
                                "(Conductor 1, InterfaceSlot 1 = [SA]) lies on Signature "
                                "portion 0 (Conductor 1, Interfaces [MA, MS, SA])"));
    }
    signature_model.erase("Edges");  // keyed and built by the Signature alone
    if (Mpi::Root(Mpi::World()))
    {
      std::ofstream signature_library_output(signature_library_path);
      signature_library_output << signature_library.dump(2) << "\n";
      signature_library_output.close();
    }
    Mpi::Barrier(Mpi::World());
    IoData signature_iodata(linear_spatial_config, false);
    signature_iodata.boundaries.cracked_attributes.insert(9);
    signature_iodata.boundaries.cracked_attributes.insert(10);
    const auto signature_requirements_path =
        temp.temp_dir / "surface-response-requirements-v2-signature.json";
    WriteSurfaceResponseRequirements(signature_iodata, *linear_spatial_mesh,
                                     signature_requirements_path.string());
    std::ifstream signature_requirements_input(signature_requirements_path);
    REQUIRE(signature_requirements_input);
    const auto signature_requirements = json::parse(signature_requirements_input);
    const auto &signature_identification = signature_requirements["Identification"];
    CHECK(signature_identification["GeometryDigest"] == identification["GeometryDigest"]);
    int matched_clusters = 0;
    for (const auto &feature : signature_identification["Features"])
    {
      if (feature["Match"]["Status"] == "Matched")
      {
        CHECK(feature["Type"] == "SpatialEdgeCluster");
        CHECK(feature["Hash"] == (*cluster_feature)["Hash"]);
        CHECK(feature["Match"]["Model"] == "v2-signature-cluster");
        matched_clusters++;
      }
    }
    CHECK(matched_clusters >= 1);
    CHECK(std::any_of(signature_requirements["Requirements"].begin(),
                      signature_requirements["Requirements"].end(),
                      [](const auto &requirement)
                      {
                        return requirement["Topology"] == "SpatialEdgeCluster" &&
                               requirement["Status"] == "Exact";
                      }));
    CHECK(signature_requirements["Summary"]["Counts"]["QuantumNearMatched"] == 0);

    // Quantum near-match (block (b) DESIGN section 4, decision 303): a model whose
    // Signature differs from the feature's by ONE signature quantum in one number (a 1e-6 R
    // shift of a portion end: the same geometry at the grid) matches the feature, Status
    // Matched / Exact, with Match.QuantumNearMatch naming both keys and the differing
    // number, counted in Summary.QuantumNearMatched; exactly 4 on-grid quanta still match
    // (the half-quantum inclusive rule, decision 317 MINOR-1); a 5-quantum shift stays
    // Missing; two library models within 8 quanta of each other (8 on-grid included) are
    // refused, 9 apart are admitted.
    {
      auto Perturbed = [&](int quanta, const std::string &name)
      {
        auto library = signature_library;
        auto &model = library["Models"].back();
        model["Name"] = name;
        model["Signature"]["Portions"][0]["P"][0] =
            model["Signature"]["Portions"][0]["P"][0].get<double>() + quanta * 1.0e-6;
        return library;
      };
      auto Preflight = [&](const json &library, const std::string &tag)
      {
        const auto library_path =
            temp.temp_dir / ("fabrication-process-near-match-" + tag + "-3d.json");
        if (Mpi::Root(Mpi::World()))
        {
          std::ofstream output(library_path);
          output << library.dump(2) << "\n";
          output.close();
        }
        Mpi::Barrier(Mpi::World());
        auto config = linear_spatial_config;
        config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
            library_path.string();
        IoData iodata(config, false);
        iodata.boundaries.cracked_attributes.insert(9);
        iodata.boundaries.cracked_attributes.insert(10);
        const auto requirements_path =
            temp.temp_dir / ("surface-response-requirements-near-match-" + tag + ".json");
        WriteSurfaceResponseRequirements(iodata, *linear_spatial_mesh,
                                         requirements_path.string());
        std::ifstream requirements_input(requirements_path);
        REQUIRE(requirements_input);
        return json::parse(requirements_input);
      };
      const json near = Preflight(Perturbed(1, "near-one-quantum"), "one");
      const auto [model_key, model_hash] = SignatureKeyAndHash(
          Perturbed(1, "near-one-quantum")["Models"].back()["Signature"],
          "SpatialEdgeCluster");
      (void)model_key;
      int near_matched = 0;
      for (const auto &feature : near["Identification"]["Features"])
      {
        if (feature["Type"] != "SpatialEdgeCluster" ||
            feature["Hash"] != (*cluster_feature)["Hash"])
        {
          continue;
        }
        REQUIRE(feature["Match"]["Status"] == "Matched");
        CHECK(feature["Match"]["Model"] == "near-one-quantum");
        CHECK_THAT(feature["Match"]["Deviation"].get<double>(),
                   WithinAbs(1.0 / 4.5, 1.0e-6));
        REQUIRE(feature["Match"].contains("QuantumNearMatch"));
        const auto &record = feature["Match"]["QuantumNearMatch"];
        CHECK(record["ModelKey"] == model_hash);
        CHECK(record["FeatureKey"] == feature["Hash"]);
        CHECK_THAT(record["MaxDeltaQuanta"].get<double>(), WithinAbs(1.0, 1.0e-6));
        CHECK(record["DifferingNumbers"]["Count"] == 1);
        CHECK(record["DifferingNumbers"]["Paths"] == json({"Portions[0].P[0]"}));
        near_matched++;
      }
      CHECK(near_matched >= 1);
      CHECK(near["Summary"]["Counts"]["QuantumNearMatched"] == near_matched);
      CHECK(near["Summary"]["QuantumNearMatch"]["Keys"].size() == 1);
      CHECK(near["Summary"]["QuantumNearMatch"]["Keys"][0]["ModelKey"] == model_hash);
      CHECK(near["Summary"]["QuantumNearMatch"]["Keys"][0]["FeatureKey"] ==
            (*cluster_feature)["Hash"]);
      CHECK(std::any_of(near["Requirements"].begin(), near["Requirements"].end(),
                        [](const auto &requirement)
                        {
                          return requirement["Topology"] == "SpatialEdgeCluster" &&
                                 requirement["Status"] == "Exact" &&
                                 requirement["SelectedModels"][0]["Name"] ==
                                     "near-one-quantum";
                        }));
      const json four = Preflight(Perturbed(4, "near-four-quanta"), "four");
      int four_matched = 0;
      for (const auto &feature : four["Identification"]["Features"])
      {
        if (feature["Type"] == "SpatialEdgeCluster" &&
            feature["Hash"] == (*cluster_feature)["Hash"])
        {
          REQUIRE(feature["Match"]["Status"] == "Matched");
          CHECK(feature["Match"]["Model"] == "near-four-quanta");
          CHECK(feature["Match"]["Deviation"].get<double>() <= 1.0);
          CHECK_THAT(feature["Match"]["QuantumNearMatch"]["MaxDeltaQuanta"].get<double>(),
                     WithinAbs(4.0, 1.0e-6));
          four_matched++;
        }
      }
      CHECK(four_matched >= 1);
      CHECK(four["Summary"]["Counts"]["QuantumNearMatched"] == four_matched);
      // Five quanta: beyond the quantum near-match, inside the geometric band (F-B2, DESIGN
      // section 5 / decision 1079: the quantum near-match stays the float-noise absorber
      // underneath the geometric near-match) -> GeometricNearMatched, not Missing; at
      // 2e-2 R (20,000 quanta) the key is Missing.
      const json five = Preflight(Perturbed(5, "far-five-quanta"), "five");
      int five_geometric = 0;
      for (const auto &feature : five["Identification"]["Features"])
      {
        if (feature["Type"] == "SpatialEdgeCluster" &&
            feature["Hash"] == (*cluster_feature)["Hash"])
        {
          CHECK(feature["Match"]["Status"] == "GeometricNearMatched");
          CHECK(!feature["Match"].contains("QuantumNearMatch"));
          CHECK(feature["Match"]["Model"] == "far-five-quanta");
          // Five quanta on a portion end read through the arc's radial deviation (~5.4e-6).
          CHECK_THAT(
              feature["Match"]["GeometricNearMatch"]["ClaimsDeviationOverR"].get<double>(),
              WithinAbs(5.0e-6, 1.0e-6));
          five_geometric++;
        }
      }
      CHECK(five["Summary"]["Counts"]["QuantumNearMatched"] == 0);
      CHECK(five["Summary"]["GeometricNearMatched"]["Count"].get<int>() >= five_geometric);
      CHECK(five_geometric >= 1);
      const json far = Preflight(Perturbed(20000, "far-two-percent-R"), "far");
      for (const auto &feature : far["Identification"]["Features"])
      {
        if (feature["Type"] == "SpatialEdgeCluster" &&
            feature["Hash"] == (*cluster_feature)["Hash"])
        {
          CHECK(feature["Match"]["Status"] == "Missing");
          CHECK(!feature["Match"].contains("QuantumNearMatch"));
          CHECK(!feature["Match"].contains("GeometricNearMatch"));
        }
      }
      CHECK(far["Summary"]["Counts"]["QuantumNearMatched"] == 0);
      CHECK(far["Summary"]["GeometricNearMatched"]["Count"] == 0);
      // Two models one geometry: the exact model and the one-quantum model together.
      auto duplicate = signature_library;
      duplicate["Models"].push_back(Perturbed(1, "near-one-quantum")["Models"].back());
      CHECK_THROWS_WITH(Preflight(duplicate, "duplicate"),
                        Catch::Matchers::ContainsSubstring("two models, one geometry"));
      auto duplicate_eight = signature_library;
      duplicate_eight["Models"].push_back(
          Perturbed(8, "near-eight-quanta")["Models"].back());
      CHECK_THROWS_WITH(Preflight(duplicate_eight, "duplicate-eight"),
                        Catch::Matchers::ContainsSubstring("two models, one geometry"));
      auto distinct_nine = signature_library;
      distinct_nine["Models"].push_back(Perturbed(9, "far-nine-quanta")["Models"].back());
      const json nine = Preflight(distinct_nine, "distinct-nine");
      CHECK(nine["Summary"]["Counts"]["QuantumNearMatched"] == 0);  // the exact model wins
    }

    // A version-2 model that also stores its Edges in the canonical frame (the library
    // builder's contract: Point = P x R, Interval along gap x normal, the Signature's own
    // portions, an arc portion chorded at 5 deg / 0.25 R as signature_library
    // .cluster_plan_view_edges does) is placed with the identity map, so the patch dry run
    // maps every model edge endpoint onto the feature's portions in the mesh: a straight
    // edge endpoint onto a portion endpoint, a chord endpoint onto the fitted arc within
    // the claimed angular range. (A re-canonicalisation of the stored Edges read the arc
    // chords / the tangent of the opposite sign in another frame and placed the coupon
    // elsewhere on the device: the 2394fdb0c failure class.)
    {
      auto edges_library = signature_library;
      auto &edges_model = edges_library["Models"].back();
      edges_model["Name"] = "v2-signature-cluster-edges";
      const double radius = edges_library["MatchingRadius"].get<double>();
      edges_model["Interfaces"] = SignatureInterfaces((*cluster_feature)["Signature"]);
      edges_model["Edges"] = ChordedSignatureEdges((*cluster_feature)["Signature"], radius);
      CHECK(edges_model["Edges"].size() >
            (*cluster_feature)["Signature"]["Portions"].size());
      const auto edges_library_path =
          temp.temp_dir / "fabrication-process-v2-signature-edges-3d.json";
      if (Mpi::Root(Mpi::World()))
      {
        std::ofstream edges_library_output(edges_library_path);
        edges_library_output << edges_library.dump(2) << "\n";
        edges_library_output.close();
      }
      Mpi::Barrier(Mpi::World());
      auto edges_config = linear_spatial_config;
      auto &edges_correction =
          edges_config["Solver"]["Electrostatic"]["ResponseCorrection"];
      edges_correction["Library"] = edges_library_path.string();
      edges_correction.erase("PatchConstruction");  // Features (the default)
      IoData edges_iodata(edges_config, false);
      edges_iodata.boundaries.cracked_attributes.insert(9);
      edges_iodata.boundaries.cracked_attributes.insert(10);
      const auto edges_requirements_path =
          temp.temp_dir / "surface-response-requirements-v2-signature-edges.json";
      const auto edges_patches_path = temp.temp_dir / "surface-response-patches.csv";
      WriteSurfaceResponseRequirements(edges_iodata, *linear_spatial_mesh,
                                       edges_requirements_path.string());
      std::ifstream edges_requirements_input(edges_requirements_path);
      REQUIRE(edges_requirements_input);
      const auto edges_requirements = json::parse(edges_requirements_input);
      const auto &edges_identification = edges_requirements["Identification"];
      const auto patch_rows = ReadPatchRows(edges_patches_path);
      int checked_clusters = 0;
      for (const auto &feature : edges_identification["Features"])
      {
        if (feature["Type"] != "SpatialEdgeCluster")
        {
          continue;
        }
        REQUIRE(feature["Match"]["Status"] == "Matched");
        REQUIRE(feature["Match"]["Model"] == "v2-signature-cluster-edges");
        CheckPlacedModelEdges(feature, edges_identification, patch_rows,
                              edges_model["Edges"], 1.0e-6 * radius);
        checked_clusters++;
      }
      CHECK(checked_clusters >= 1);
    }
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator filleted finger arc portions",
                 "[surfaceresponseoperator][3d][curvature][placement][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // Version-2 round trip with ARC portions (option A): a 1.5 R x 6 R finger with 0.5 R
  // fillets is one SpatialEdgeCluster per end (two fillet arcs, the end edge, R along both
  // sides). The library builder chords each arc portion of the Signature at 5 deg / 0.25 R
  // and stores the chords as the model's Edges in the canonical frame
  // (signature_library.cluster_plan_view_edges); the patch construction must place such a
  // model with the identity (its chords cannot be re-canonicalised into arc portions), so
  // every chord endpoint lands on the feature's arc in the mesh and every straight edge
  // endpoint on a portion endpoint, for both finger ends (rotated frames) and independent
  // of the mesh's chord count (4 / 8 chords per fillet).
  {
    constexpr double finger_R = 0.2;  // the spatial library's MatchingRadius
    constexpr double fillet_radius = 0.5 * finger_R;
    constexpr double finger_x0 = 0.4, finger_x1 = 1.6, finger_z0 = 0.35, finger_z1 = 0.65;
    auto MakeFilletedFingerMesh = [&](int elements_per_fillet)
    {
      const double h = fillet_radius / elements_per_fillet;
      const int nx = static_cast<int>(std::lround(2.0 / h)),
                nz = static_cast<int>(std::lround(1.0 / h));
      mfem::Mesh serial =
          mfem::Mesh::MakeCartesian3D(nx, 4, nz, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0);
      for (int face = 0; face < serial.GetNumFaces(); face++)
      {
        int element1, element2;
        serial.GetFaceElements(face, &element1, &element2);
        if (element1 < 0 || element2 < 0)
        {
          continue;
        }
        mfem::Array<int> vertices;
        serial.GetFaceVertices(face, vertices);
        bool on_plane = true, inside = true;
        for (const int vertex : vertices)
        {
          const double *point = serial.GetVertex(vertex);
          on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
          inside = inside && point[0] >= finger_x0 - 1.0e-12 &&
                   point[0] <= finger_x1 + 1.0e-12 && point[2] >= finger_z0 - 1.0e-12 &&
                   point[2] <= finger_z1 + 1.0e-12;
        }
        if (on_plane && inside)
        {
          serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
          serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
        }
      }
      // Each corner square [0, r]^2 of the finger (local coordinates from the fillet
      // centre outward) is mapped square-by-square onto concentric quarter circles: the
      // level-m square boundary onto the arc of radius m, so the outline becomes a
      // polyline of 2 elements_per_fillet chords on the design circle and no element is
      // inverted.
      for (int vertex = 0; vertex < serial.GetNV(); vertex++)
      {
        double *point = serial.GetVertex(vertex);
        if (std::abs(point[1] - 0.5) > 1.0e-12)
        {
          continue;
        }
        for (const double sign_x : {-1.0, 1.0})
        {
          for (const double sign_z : {-1.0, 1.0})
          {
            const double corner_x = sign_x > 0 ? finger_x1 : finger_x0;
            const double corner_z = sign_z > 0 ? finger_z1 : finger_z0;
            const double center_x = corner_x - sign_x * fillet_radius;
            const double center_z = corner_z - sign_z * fillet_radius;
            const double local_x = sign_x * (point[0] - center_x);
            const double local_z = sign_z * (point[2] - center_z);
            if (local_x < -1.0e-12 || local_x > fillet_radius + 1.0e-12 ||
                local_z < -1.0e-12 || local_z > fillet_radius + 1.0e-12)
            {
              continue;
            }
            const double m = std::max(local_x, local_z);
            if (m <= 1.0e-12)
            {
              break;
            }
            const double angle =
                std::abs(local_z - m) <= 1.0e-12
                    ? 0.5 * std::acos(-1.0) - 0.25 * std::acos(-1.0) * local_x / m
                    : 0.25 * std::acos(-1.0) * local_z / m;
            point[0] = center_x + sign_x * m * std::cos(angle);
            point[2] = center_z + sign_z * m * std::sin(angle);
            break;
          }
        }
      }
      serial.FinalizeTopology();
      serial.Finalize();
      return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
    };
    auto finger_config = island_config;
    finger_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        spatial_cluster_library_3d_path.string();
    finger_config["Solver"]["Electrostatic"]["ResponseCorrection"]["UnmatchedPolicy"] =
        "Warn";
    finger_config["Solver"]["Electrostatic"]["ResponseCorrection"].erase(
        "PatchConstruction");
    // The feature's Signature from the coarse mesh (4 chords per fillet).
    std::optional<json> finger_signature;
    std::optional<std::string> finger_hash;
    const auto finger_library_path =
        temp.temp_dir / "fabrication-process-v2-arc-cluster.json";
    for (const int elements_per_fillet : {2, 4})
    {
      auto finger_mesh = MakeFilletedFingerMesh(elements_per_fillet);
      const auto finger_requirements_path =
          temp.temp_dir / "surface-response-requirements-arc-finger.json";
      const auto finger_patches_path = temp.temp_dir / "surface-response-patches.csv";
      if (!finger_signature)
      {
        IoData finger_iodata(finger_config, false);
        finger_iodata.boundaries.cracked_attributes.insert(9);
        WriteSurfaceResponseRequirements(finger_iodata, *finger_mesh,
                                         finger_requirements_path.string());
        std::ifstream input(finger_requirements_path);
        REQUIRE(input);
        const auto requirements = json::parse(input);
        for (const auto &feature : requirements["Identification"]["Features"])
        {
          if (feature["Type"] != "SpatialEdgeCluster")
          {
            continue;
          }
          int arcs = 0;
          for (const auto &portion : feature["Signature"]["Portions"])
          {
            arcs += portion.contains("Arc") ? 1 : 0;
          }
          REQUIRE(arcs == 2);
          REQUIRE(feature["Signature"]["EdgeCount"].get<int>() == 5);
          if (!finger_signature)
          {
            finger_signature = feature["Signature"];
            finger_hash = feature["Hash"].get<std::string>();
          }
          else
          {
            CHECK(feature["Hash"].get<std::string>() == *finger_hash);  // congruent ends
          }
        }
        REQUIRE(finger_signature);
        // The builder's model: verbatim Signature, Edges = straight portions and the
        // chorded arcs (5 deg / 0.25 R) in the canonical frame, gap x normal intervals.
        // The spatial cluster library's last model (BasisPoints, tolerances and the
        // coupled matrices) carries the finger's Signature and Edges.
        std::ifstream finger_library_input(spatial_cluster_library_3d_path);
        auto finger_library = json::parse(finger_library_input);
        auto &finger_model = finger_library["Models"].back();
        finger_model["Name"] = "v2-signature-arc-cluster-edges";
        finger_model["Signature"] = *finger_signature;
        for (const char *key : {"ConductorReferences", "OpenContourPaths", "SupportPoints",
                                "PlanViewBoundary"})
        {
          finger_model.erase(key);
        }
        finger_model["Interfaces"] = SignatureInterfaces(*finger_signature);
        finger_model["Edges"] = ChordedSignatureEdges(*finger_signature, finger_R);
        CHECK(finger_model["Edges"].size() >= 3 + 2 * 18);  // 18 chords per quarter circle
        if (Mpi::Root(Mpi::World()))
        {
          std::ofstream output(finger_library_path);
          output << finger_library.dump(2) << "\n";
          output.close();
        }
        Mpi::Barrier(Mpi::World());
        finger_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
            finger_library_path.string();
      }
      IoData finger_iodata(finger_config, false);
      finger_iodata.boundaries.cracked_attributes.insert(9);
      WriteSurfaceResponseRequirements(finger_iodata, *finger_mesh,
                                       finger_requirements_path.string());
      std::ifstream input(finger_requirements_path);
      REQUIRE(input);
      const auto requirements = json::parse(input);
      const auto &identification = requirements["Identification"];
      const auto patch_rows = ReadPatchRows(finger_patches_path);
      std::ifstream library_input(finger_library_path);
      const json model_edges = json::parse(library_input)["Models"].back()["Edges"];
      int checked_clusters = 0;
      for (const auto &feature : identification["Features"])
      {
        if (feature["Type"] != "SpatialEdgeCluster")
        {
          continue;
        }
        INFO("elements per fillet " << elements_per_fillet << ", feature "
                                    << feature["Id"]);
        CHECK(feature["Hash"].get<std::string>() == *finger_hash);  // chord-count free
        REQUIRE(feature["Match"]["Status"] == "Matched");
        REQUIRE(feature["Match"]["Model"] == "v2-signature-arc-cluster-edges");
        CHECK(CheckPlacedModelEdges(feature, identification, patch_rows, model_edges,
                                    1.0e-6 * finger_R) == 2);  // both fillets claimed
        checked_clusters++;
      }
      CHECK(checked_clusters == 2);  // both finger ends
    }
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator C4 curvature family rings",
                 "[surfaceresponseoperator][3d][curvature][features][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // Curvature family on the three-dimensional FEATURES path (C4, decision 108): two thin
  // annuli of width 3 R on one plane. Annulus A (3 R .. 6 R) has two CurvedEdge features
  // (inner edge concave at kappa 1/3, outer convex at 1/6), matched to the family's cubic
  // blend at their kappa (a runtime model named <anchor>@<convexity>-kappa<k>-cubic with
  // Lagrange weights on the four nodes); annulus B (20 R .. 23 R) has two straight-like
  // isolated edges whose bend annotation and per-portion turns evaluate the first-order
  // term: every quadrature point splits between the anchor (model weight 1 - a) and the
  // family node at kappa 0.1 of the turn's convexity (a = kappa / 0.1 = 0.5 inner, 20 / 23
  // x 0.5 outer). A library without the concave nodes leaves the concave CurvedEdge
  // unmatched with the reason (never straight) and the concave first-order term at the
  // anchor alone (recorded).
  {
    constexpr double ring_R = 0.2;
    auto MakeRingMesh =
        [&](double extent, double h, const std::vector<std::array<double, 2>> &rings)
    {
      const int n = static_cast<int>(std::lround(extent / h));
      mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(n, 4, n, mfem::Element::HEXAHEDRON,
                                                      extent, 1.0, extent);
      const double c = 0.5 * extent;
      auto Level = [&](const double *point)
      { return std::max(std::abs(point[0] - c), std::abs(point[2] - c)); };
      for (int face = 0; face < serial.GetNumFaces(); face++)
      {
        int element1, element2;
        serial.GetFaceElements(face, &element1, &element2);
        if (element1 < 0 || element2 < 0)
        {
          continue;
        }
        mfem::Array<int> vertices;
        serial.GetFaceVertices(face, vertices);
        bool on_plane = true;
        double level_min = mfem::infinity(), level_max = 0.0;
        for (const int vertex : vertices)
        {
          const double *point = serial.GetVertex(vertex);
          on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
          level_min = std::min(level_min, Level(point));
          level_max = std::max(level_max, Level(point));
        }
        if (!on_plane)
        {
          continue;
        }
        for (const auto &[r_in, r_out] : rings)
        {
          if (level_min >= r_in - 1.0e-9 && level_max <= r_out + 1.0e-9)
          {
            serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
            serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
          }
        }
      }
      // Concentric squares of the (x, z) grid onto concentric circles (radial projection
      // of every vertex onto the circle of its square's half-side): the ring outlines
      // become inscribed polylines on the design circles at the grid's chord count.
      for (int vertex = 0; vertex < serial.GetNV(); vertex++)
      {
        double *point = serial.GetVertex(vertex);
        const double lx = point[0] - c, lz = point[2] - c;
        const double m = std::max(std::abs(lx), std::abs(lz));
        const double norm = std::hypot(lx, lz);
        if (norm > 1.0e-12)
        {
          point[0] = c + m * lx / norm;
          point[2] = c + m * lz / norm;
        }
      }
      serial.FinalizeTopology();
      serial.Finalize();
      return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
    };
    // Extent 12: the outer ring (radius 4.6) stays more than 2 R from the PEC box walls (a
    // planar edge within 2 R of a wall is a CrossLayer exclusion).
    auto ring_mesh = MakeRingMesh(
        12.0, 0.1, {{3.0 * ring_R, 6.0 * ring_R}, {20.0 * ring_R, 23.0 * ring_R}});
    // Library: the SA-only isolated anchor at R 0.2 (matched by key) and the CurvedEdge
    // nodes of both convexities at kappa 0.1 / 0.25 / 0.5 / 0.8 (the anchor's matrices; the
    // weights are checked, not the values).
    const auto ring_library_path = temp.temp_dir / "fabrication-process-curved-3d.json";
    const auto ring_convex_only_path =
        temp.temp_dir / "fabrication-process-curved-convex-only-3d.json";
    if (Mpi::Root(Mpi::World()))
    {
      json ring_library = {
          {"Version", 3},
          {"TraceLiftVersion", 2},
          {"Name", "unit-test-curved-3d"},
          {"MatchingRadius", ring_R},
          {"CouponDepth", 0.2},
          {"Fabrication",
           {{"InterfaceLayers", {{"SA", {{"Thickness", 0.002}, {"Permittivity", 4.0}}}}}}},
          {"Models", json::array()}};
      json anchor = {{"Name", "isolated"},
                     {"Topology", "IsolatedEdge"},
                     {"CouponDepth", 0.2},
                     {"FabricatedMatrix", fabricated_path.string()},
                     {"ThinMatrix", thin_path.string()},
                     {"FabricatedSurfaceMatrix", fabricated_surface_path.string()},
                     {"ThinSurfaceMatrix", thin_surface_path.string()},
                     {"BasisPoints", points_path.string()},
                     {"Interfaces", {{{"Type", "SA"}, {"Coupon", 1}}}}};
      ring_library["Models"].push_back(anchor);
      for (const char *convexity : {"Convex", "Concave"})
      {
        for (const double kappa : {0.1, 0.25, 0.5, 0.8})
        {
          auto model = anchor;
          model["Name"] = std::string("curved-") + convexity + "-" + std::to_string(kappa);
          model["Topology"] = "CurvedEdge";
          model["Kappa"] = kappa;
          model["Convexity"] = convexity;
          model["CouponDepth"] = 2.0 * M_PI * ring_R / kappa;
          ring_library["Models"].push_back(model);
        }
      }
      std::ofstream output(ring_library_path);
      output << ring_library.dump(2) << "\n";
      auto convex_only = ring_library;
      convex_only["Models"].erase(convex_only["Models"].begin() + 5,
                                  convex_only["Models"].end());
      std::ofstream convex_only_output(ring_convex_only_path);
      convex_only_output << convex_only.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    auto ring_config = island_config;
    auto &ring_correction = ring_config["Solver"]["Electrostatic"]["ResponseCorrection"];
    ring_correction.erase("PatchConstruction");
    ring_correction["UnmatchedPolicy"] = "Warn";
    const auto ring_manifest_path =
        temp.temp_dir / "surface-response-requirements-rings.json";
    const auto ring_patches_path = temp.temp_dir / "surface-response-patches.csv";
    SurfaceResponsePreflightOutcome ring_outcome;
    const std::string ring_refusal =
        "Fabricated response matrix has a negative-energy mode beyond roundoff!";
    // The census line of the last manifest pass's models
    // (SurfaceResponsePreflightModelRefusal).
    auto RingModelRefusal = [&]
    {
      const IoData iodata(ring_config, false);
      return SurfaceResponsePreflightModelRefusal(ring_outcome, iodata, Mpi::World());
    };
    auto RunRings = [&](const fs::path &library)
    {
      ring_correction["Library"] = library.string();
      IoData ring_iodata(ring_config, false);
      ring_iodata.boundaries.cracked_attributes.insert(9);
      // The shared patches CSV of the previous run is read by every rank (PatchSummary)
      // with no collective after the reads, so only the root (the writer) removes it, and
      // only once every rank has finished reading it.
      Mpi::Barrier(Mpi::World());
      if (Mpi::Root(Mpi::World()))
      {
        fs::remove(ring_patches_path);
      }
      ring_outcome = WriteSurfaceResponseRequirements(ring_iodata, *ring_mesh,
                                                      ring_manifest_path.string());
      Mpi::Barrier(Mpi::World());
      std::ifstream input(ring_manifest_path);
      REQUIRE(input);
      return json::parse(input);
    };
    // Per feature: the sum over its patch rows of ModelWeight x QuadratureWeight per
    // (Segment, S0, S1) interval and the set of models with their ModelWeight range.
    auto PatchSummary = [&](int feature_id)
    {
      std::map<std::tuple<int, double, double>, double> interval_sums;
      std::map<std::string, std::pair<double, double>> model_weights;  // min, max
      for (const auto &row : ReadPatchRows(ring_patches_path))
      {
        if (std::stoi(row[1]) != feature_id)
        {
          continue;
        }
        const double model_weight = std::stod(row[6]), quadrature = std::stod(row[7]);
        interval_sums[{std::stoi(row[10]), std::stod(row[11]), std::stod(row[12])}] +=
            model_weight * quadrature;
        auto [it, inserted] =
            model_weights.emplace(row[3], std::make_pair(model_weight, model_weight));
        if (!inserted)
        {
          it->second.first = std::min(it->second.first, model_weight);
          it->second.second = std::max(it->second.second, model_weight);
        }
      }
      return std::make_pair(interval_sums, model_weights);
    };
    {
      const json manifest = RunRings(ring_library_path);
      // CUT-PLAN step 4b (the supervisor's ruling (B)): a model of this library has a
      // fabricated domain matrix with a negative-energy mode beyond roundoff; the preflight
      // predicts the refusal of the operator's matrix step by its own test (the operator
      // built from this configuration below refuses with the same message).
      CHECK(ring_outcome.census_refusals.empty());
      CHECK_THAT(RingModelRefusal(),
                 StartsWith("Resolution census: not evaluated: response model \"") &&
                     EndsWith("\": " + ring_refusal + " (a solve-form run stops there)"));
      const auto &features = manifest["Identification"]["Features"];
      int curved = 0, straight_like = 0;
      for (const auto &feature : features)
      {
        const std::string type = feature["Type"].get<std::string>();
        if (type != "CurvedEdge" && type != "IsolatedEdge")
        {
          continue;
        }
        REQUIRE(feature["Match"]["Status"] == "Matched");
        const auto [interval_sums, model_weights] = PatchSummary(feature["Id"].get<int>());
        REQUIRE(!interval_sums.empty());
        for (const auto &[interval, sum] : interval_sums)
        {
          (void)interval;
          CHECK_THAT(sum, WithinAbs(1.0, 1.0e-9));
        }
        if (type == "CurvedEdge")
        {
          curved++;
          const double radius = feature["Signature"]["RadiusOverR"].get<double>();
          const std::string convexity =
              feature["Signature"]["Convexity"].get<std::string>();
          const bool inner = radius < 4.5;
          CHECK_THAT(radius, WithinAbs(inner ? 3.0 : 6.0, 1.0e-3));
          CHECK(convexity == (inner ? "Concave" : "Convex"));
          const std::string model = feature["Match"]["Model"].get<std::string>();
          CHECK(model.rfind("isolated@" + std::string(inner ? "concave" : "convex") +
                                "-kappa",
                            0) == 0);
          CHECK(model.find("-cubic") != std::string::npos);
          CHECK(feature["Match"]["Note"].get<std::string>().find("cubic") !=
                std::string::npos);
          REQUIRE(model_weights.size() == 1);
          CHECK(model_weights.begin()->first == model);
          CHECK_THAT(model_weights.begin()->second.second, WithinAbs(1.0, 1.0e-12));
          CHECK_THAT(feature["TurnTowardMetal"].get<double>(),
                     WithinRel((inner ? -1.0 : 1.0) * 2.0 * M_PI, 0.02));
        }
        else
        {
          REQUIRE(!feature["BendRadiusOverR"].is_null());
          const double bend = feature["BendRadiusOverR"].get<double>();
          if (bend > 100.0)
          {
            continue;  // no bend of note
          }
          straight_like++;
          const bool inner = bend < 21.5;
          CHECK_THAT(bend, WithinAbs(inner ? 20.0 : 23.0, 1.0e-3));
          CHECK(feature["Match"]["Model"] == "isolated");
          CHECK_THAT(feature["TurnTowardMetal"].get<double>(),
                     WithinRel((inner ? -1.0 : 1.0) * 2.0 * M_PI, 0.02));
          // Anchor + the node of the turn's convexity at a = (R / rho) / 0.1.
          const double a = (inner ? 1.0 / 20.0 : 1.0 / 23.0) / 0.1;
          REQUIRE(model_weights.size() == 2);
          const std::string node = std::string("curved-") + (inner ? "Concave" : "Convex") +
                                   "-" + std::to_string(0.1);
          REQUIRE(model_weights.count("isolated") == 1);
          REQUIRE(model_weights.count(node) == 1);
          CHECK_THAT(model_weights.at(node).first, WithinAbs(a, 0.02));
          CHECK_THAT(model_weights.at(node).second, WithinAbs(a, 0.02));
          CHECK_THAT(model_weights.at("isolated").first, WithinAbs(1.0 - a, 0.02));
        }
      }
      CHECK(curved == 2);
      CHECK(straight_like == 2);
      // The version-1 records: the curved groups Interpolated with their family.
      int interpolated = 0;
      for (const auto &record : manifest["Requirements"])
      {
        if (record["Topology"] != "CurvedEdge")
        {
          continue;
        }
        CHECK(record["Status"] == "Interpolated");
        REQUIRE(record.contains("CurvatureFamily"));
        CHECK(record["CurvatureFamily"]["InterpolationRule"] == "cubic");
        double weights = 0.0;
        for (const auto &node : record["CurvatureFamily"]["Nodes"])
        {
          weights += node["Weight"].get<double>();
        }
        CHECK_THAT(weights, WithinAbs(1.0, 1.0e-9));
        interpolated++;
      }
      CHECK(interpolated == 2);
    }
    {
      // Without concave coupons: the inner CurvedEdge is unmatched with the reason and the
      // inner straight-like edge keeps the anchor alone.
      const json manifest = RunRings(ring_convex_only_path);
      int unmatched = 0, anchor_only = 0;
      for (const auto &feature : manifest["Identification"]["Features"])
      {
        if (feature["Type"] == "CurvedEdge" &&
            feature["Signature"]["Convexity"] == "Concave")
        {
          CHECK(feature["Match"]["Status"] == "Missing");
          CHECK(feature["Match"]["Note"].get<std::string>().find("no concave") !=
                std::string::npos);
          unmatched++;
        }
        if (feature["Type"] == "IsolatedEdge" && !feature["BendRadiusOverR"].is_null() &&
            feature["BendRadiusOverR"].get<double>() < 21.5)
        {
          const auto [interval_sums, model_weights] =
              PatchSummary(feature["Id"].get<int>());
          REQUIRE(model_weights.size() == 1);
          CHECK(model_weights.begin()->first == "isolated");
          CHECK_THAT(model_weights.begin()->second.first, WithinAbs(1.0, 1.0e-12));
          anchor_only++;
        }
      }
      CHECK(unmatched == 1);
      CHECK(anchor_only == 1);
      CHECK_THAT(RingModelRefusal(),
                 EndsWith("\": " + ring_refusal + " (a solve-form run stops there)"));
    }
    {
      // The operator's matrix step on the full library's configuration: the refusal the
      // preflight predicted (ruling (B)).
      ring_correction["Library"] = ring_library_path.string();
      IoData iodata(ring_config, false);
      iodata.boundaries.cracked_attributes.insert(9);
      std::vector<std::unique_ptr<Mesh>> meshes;
      meshes.push_back(std::make_unique<Mesh>(*ring_mesh));
      LaplaceOperator laplace(iodata, meshes);
      if (Mpi::Root(Mpi::World()))
      {
        CHECK_THROWS_WITH(SurfaceResponseOperator(iodata, laplace),
                          ContainsSubstring(ring_refusal));
      }
      else
      {
        CHECK_THROWS(SurfaceResponseOperator(iodata, laplace));
      }
    }
  }

#endif
}

TEST_CASE("SurfaceResponseOperator first-order split floor",
          "[surfaceresponseoperator][curvature][Serial]")
{
  // Decision 2268: the first-order split fraction a = (R / rho_inner) / 0.1 of a portion
  // (FirstOrderSplitFraction, the operations SplitOf uses) against the noise floor
  // kFirstOrderSplitFloor = 1e-12. Above it the fraction carries the bits of the
  // expression it replaced (a placed split keeps its weight and, by the turn's sign, its
  // class); at or below it nullopt with the fraction reported (the anchor alone, counted),
  // on both sides of the boundary turn; no turn, no length or an outer edge tighter than
  // the separation: nullopt without a report.
  const double R = 2.0, length = 3.0;
  // SplitOf's expression before the floor (main f3cc6964ba).
  auto OldFraction = [&](double turn, double separation, bool inner)
  {
    const double rho_side = length / std::abs(turn);
    const double rho_inner = inner ? rho_side : rho_side - separation;
    const double first_order_kappa = 1.0 / kStraightBendRadiusOverRadius;
    const double kappa = R / rho_inner;
    return kappa / first_order_kappa;
  };
  auto TurnOf = [&](double a) { return a * length / (kStraightBendRadiusOverRadius * R); };
  for (const double sign : {1.0, -1.0})
  {
    for (const double target : {1.0001e-12, 1.0e-9, 1.4e-7, 6.0e-4, 0.5, 1.5})
    {
      const double turn = sign * TurnOf(target);
      for (const auto &[separation, inner] :
           std::vector<std::pair<double, bool>>{{0.0, true}, {0.2, false}})
      {
        double suppressed = -1.0;
        const auto a =
            FirstOrderSplitFraction(turn, length, R, separation, inner, &suppressed);
        REQUIRE(a.has_value());
        CHECK(*a == OldFraction(turn, separation, inner));
        CHECK(*a > kFirstOrderSplitFloor);
        CHECK(suppressed == -1.0);
      }
    }
    for (const double target : {0.9999e-12, 2.2e-15, 3.5e-17, 1.0e-300})
    {
      double suppressed = -1.0;
      const auto a =
          FirstOrderSplitFraction(sign * TurnOf(target), length, R, 0.0, true, &suppressed);
      CHECK_FALSE(a.has_value());
      CHECK_THAT(suppressed, WithinRel(target, 1.0e-9));
    }
    // The boundary: the largest turn whose fraction is at or below the floor is suppressed,
    // the next double above it is placed.
    double t = TurnOf(kFirstOrderSplitFloor);
    while (OldFraction(t, 0.0, true) > kFirstOrderSplitFloor)
    {
      t = std::nextafter(t, 0.0);
    }
    while (OldFraction(std::nextafter(t, 1.0), 0.0, true) <= kFirstOrderSplitFloor)
    {
      t = std::nextafter(t, 1.0);
    }
    const double t_above = std::nextafter(t, 1.0);
    double suppressed = -1.0;
    CHECK_FALSE(
        FirstOrderSplitFraction(sign * t, length, R, 0.0, true, &suppressed).has_value());
    CHECK(suppressed == OldFraction(t, 0.0, true));
    CHECK(suppressed <= kFirstOrderSplitFloor);
    suppressed = -1.0;
    const auto above =
        FirstOrderSplitFraction(sign * t_above, length, R, 0.0, true, &suppressed);
    REQUIRE(above.has_value());
    CHECK(*above == OldFraction(t_above, 0.0, true));
    CHECK(suppressed == -1.0);
  }
  // No turn, no length, an outer edge tighter than the separation: no split, no report.
  double suppressed = -1.0;
  CHECK_FALSE(FirstOrderSplitFraction(0.0, length, R, 0.0, true, &suppressed).has_value());
  CHECK_FALSE(FirstOrderSplitFraction(0.1, 0.0, R, 0.0, true, &suppressed).has_value());
  CHECK_FALSE(
      FirstOrderSplitFraction(0.1, length, R, 2.0 * length / 0.1, false, &suppressed)
          .has_value());
  CHECK(suppressed == -1.0);
  CHECK_FALSE(FirstOrderSplitFraction(1.0e-20, length, R, 0.0, true, nullptr).has_value());
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator first-order split floor at placement",
                 "[surfaceresponseoperator][3d][curvature][features][Serial]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // Decision 2286 (review MINOR-1): the placement honours the split floor. The library of
  // the curvature family rings case (the SA-only isolated anchor at R 0.2 and the
  // CurvedEdge nodes of both convexities at kappa 0.1 / 0.25 / 0.5 / 0.8) on a bar 6.2 x
  // 0.6 (3 R wide) on the plane y = 0.5 whose right half turns by 0.02 rad at x = 6: a
  // noise joint of each long edge, so both are straight-like isolated edges with a
  // first-order term, a = 10 R x 0.02 / window where the windowed curvature (the mean
  // density over a window of length R) lies wholly in the joint's window (half of each
  // lead). On the left lead the window starts at its midpoint 4.45, so the windowed
  // curvature ramps up from 0 at 4.35. On the top edge the mesh vertex at x = 4.4 moves
  // to 4.35 + 8.9e-7: the portion of the segment [4.3, 4.35 + 8.9e-7] meets the ramp
  // over 8.9e-7, its turn is the density x (8.9e-7)^2 / (2 R) and its fraction about 5e-13,
  // at or below kFirstOrderSplitFloor. It keeps the anchor alone with weight exactly 1 (no
  // curved node), Summary.FirstOrderBelowFloor counts exactly it, and a portion inside the
  // window keeps its split.
  constexpr double bar_R = 0.2, kink = 0.02, x_joint = 6.0, tail = 8.9e-7;
  const double h = 0.1, extent = 12.0;
  const int n = static_cast<int>(std::lround(extent / h));
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(n, 4, n, mfem::Element::HEXAHEDRON, extent, 1.0, extent);
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_bar = true;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_bar = on_bar && std::abs(point[1] - 0.5) < 1.0e-12 && point[0] > 2.9 - 1.0e-9 &&
               point[0] < 9.1 + 1.0e-9 && point[2] > 5.7 - 1.0e-9 &&
               point[2] < 6.3 + 1.0e-9;
    }
    if (on_bar)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
  }
  // The tail vertex, then the kink (z raised by (x - 6) tan 0.02 beyond x = 6 in the band
  // |z - 6| <= 1, tapered to 0 at |z - 6| = 2: the bar's edges stay straight on each side).
  int moved = 0;
  for (int vertex = 0; vertex < serial.GetNV(); vertex++)
  {
    double *point = serial.GetVertex(vertex);
    if (std::abs(point[1] - 0.5) < 1.0e-12 && std::abs(point[0] - 4.4) < 1.0e-9 &&
        std::abs(point[2] - 6.3) < 1.0e-9)
    {
      point[0] = 4.35 + tail;
      moved++;
    }
    const double band = std::clamp(2.0 - std::abs(point[2] - 6.0), 0.0, 1.0);
    if (point[0] > x_joint)
    {
      point[2] += (point[0] - x_joint) * std::tan(kink) * band;
    }
  }
  REQUIRE(moved == 1);
  serial.FinalizeTopology();
  serial.Finalize();
  auto bar_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
  const auto library_path = temp.temp_dir / "fabrication-process-curved-floor-3d.json";
  if (Mpi::Root(Mpi::World()))
  {
    json library = {
        {"Version", 3},
        {"TraceLiftVersion", 2},
        {"Name", "unit-test-curved-floor-3d"},
        {"MatchingRadius", bar_R},
        {"CouponDepth", 0.2},
        {"Fabrication",
         {{"InterfaceLayers", {{"SA", {{"Thickness", 0.002}, {"Permittivity", 4.0}}}}}}},
        {"Models", json::array()}};
    json anchor = {{"Name", "isolated"},
                   {"Topology", "IsolatedEdge"},
                   {"CouponDepth", 0.2},
                   {"FabricatedMatrix", fabricated_path.string()},
                   {"ThinMatrix", thin_path.string()},
                   {"FabricatedSurfaceMatrix", fabricated_surface_path.string()},
                   {"ThinSurfaceMatrix", thin_surface_path.string()},
                   {"BasisPoints", points_path.string()},
                   {"Interfaces", {{{"Type", "SA"}, {"Coupon", 1}}}}};
    library["Models"].push_back(anchor);
    for (const char *convexity : {"Convex", "Concave"})
    {
      for (const double kappa : {0.1, 0.25, 0.5, 0.8})
      {
        auto model = anchor;
        model["Name"] = std::string("curved-") + convexity + "-" + std::to_string(kappa);
        model["Topology"] = "CurvedEdge";
        model["Kappa"] = kappa;
        model["Convexity"] = convexity;
        model["CouponDepth"] = 2.0 * M_PI * bar_R / kappa;
        library["Models"].push_back(model);
      }
    }
    std::ofstream output(library_path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  json config = IslandConfig();
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction.erase("PatchConstruction");
  correction["UnmatchedPolicy"] = "Warn";
  correction["Library"] = library_path.string();
  const auto manifest_path = temp.temp_dir / "surface-response-requirements-floor.json";
  const auto patches_path = temp.temp_dir / "surface-response-patches.csv";
  IoData iodata(config, false);
  iodata.boundaries.cracked_attributes.insert(9);
  if (Mpi::Root(Mpi::World()))
  {
    fs::remove(patches_path);
  }
  Mpi::Barrier(Mpi::World());
  WriteSurfaceResponseRequirements(iodata, *bar_mesh, manifest_path.string());
  Mpi::Barrier(Mpi::World());
  std::ifstream input(manifest_path);
  REQUIRE(input);
  const json manifest = json::parse(input);
  REQUIRE(manifest["Summary"].contains("FirstOrderBelowFloor"));
  const auto &below = manifest["Summary"]["FirstOrderBelowFloor"];
  CHECK(below["Count"].get<int>() == 1);
  CHECK(below["LargestFraction"].get<double>() > 1.0e-13);
  CHECK(below["LargestFraction"].get<double>() <= kFirstOrderSplitFloor);
  // Rows by their origin on the top edge's left lead (z = 6.3): the tail portion x in (4.3,
  // 4.35), a portion on the plateau x in (4.6, 4.7).
  const double window = 0.5 * (3.1 + 3.1 / std::cos(kink));
  const double a_full = kStraightBendRadiusOverRadius * bar_R * kink / window;
  int tail_rows = 0, next_split_rows = 0;
  for (const auto &row : ReadPatchRows(patches_path))
  {
    const double x = std::stod(row[13]), z = std::stod(row[15]);
    if (std::abs(z - 6.3) > 1.0e-6)
    {
      continue;
    }
    if (x > 4.3 && x < 4.35)
    {
      tail_rows++;
      CHECK(row[3] == "isolated");
      CHECK(std::stod(row[6]) == 1.0);
    }
    else if (x > 4.6 && x < 4.7 && row[3].rfind("curved-", 0) == 0)
    {
      next_split_rows++;
      CHECK_THAT(std::stod(row[6]), WithinRel(a_full, 1.0e-6));
    }
  }
  CHECK(tail_rows > 0);
  CHECK(next_split_rows > 0);
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator corner angle family",
                 "[surfaceresponseoperator][3d][corner][features][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  // Angle-interpolated corner family on the FEATURES path (USER decision 121 (C), the
  // kink-aware stencils of the corner-qualification block 2026-09-29, decisions 136 / 137):
  // a hexagonal island with vertices (+-L, 0), (+-0.8 L, +-L) on one plane (L = 1 = 5 R)
  // has two convex corners of 157.38 deg (turn 22.62 deg, at (+-L, 0)) and four of
  // 101.31 deg (turn 78.69 deg). The synthetic family is built on one box basis with
  // SEGMENT connectivity records (TraceBasis ConnectivityAngleDegrees): the segment
  // [90, 135] keyed 112.5 (nodes 90 / 105 / 120 / 135) and the segment [153.435, 180] keyed
  // 166.7 (nodes 153.434948822922 = the knot-corner passage / 160 / 165 / the straight
  // anchor 180), so both corner classes are cubic Lagrange on the four nodes of their
  // segment (weights summing to one, never across a knot-corner passage of the trace
  // basis); the runtime models are named <base>@corner-angle<deg>-cubic on the nearest
  // node of the stencil (105 for 101.31, 160 for 157.38); every corner is patched once
  // (weight one) in its frame.
  // Without the 90 deg coupon the 101 deg corners are sharper than the sharpest coupon:
  // unmatched with the reason (never the nearest node); without the anchor the 157 deg
  // corners are quadratic on the three remaining nodes of their segment (the highest order
  // the segment supports, never across the passage); without the 160 / 165 / 180 nodes they
  // are wider than the widest coupon: unmatched with the reason (no extrapolation) while
  // the 101 deg corners keep their segment.
  {
    constexpr double hex_R = 0.2;
    constexpr double hex_L = 1.0;
    constexpr double hex_g = 0.8;
    constexpr double hex_passage = 153.434948822922;  // convex knot-corner passage (free 2)
    auto MakeHexagonMesh = [&](double extent, double h)
    {
      const int n = static_cast<int>(std::lround(extent / h));
      mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(n, 4, n, mfem::Element::HEXAHEDRON,
                                                      extent, 1.0, extent);
      const double c = 0.5 * extent;
      auto Level = [&](const double *point)
      { return std::max(std::abs(point[0] - c), std::abs(point[2] - c)); };
      for (int face = 0; face < serial.GetNumFaces(); face++)
      {
        int element1, element2;
        serial.GetFaceElements(face, &element1, &element2);
        if (element1 < 0 || element2 < 0)
        {
          continue;
        }
        mfem::Array<int> vertices;
        serial.GetFaceVertices(face, vertices);
        bool on_plane = true;
        double level_max = 0.0;
        for (const int vertex : vertices)
        {
          const double *point = serial.GetVertex(vertex);
          on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
          level_max = std::max(level_max, Level(point));
        }
        if (on_plane && level_max <= hex_L + 1.0e-9)
        {
          serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
          serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
        }
      }
      // Radial map of every concentric square of the (x, z) grid onto the hexagon with
      // vertices (+-1, 0), (+-g, +-1) at the same level: the square's boundary points land
      // on the hexagon's sides (collinear between its vertices, which are grid points), so
      // the island outline is the exact hexagon at every level.
      const std::vector<std::array<double, 2>> hexagon = {{1.0, 0.0},     {hex_g, 1.0},
                                                          {-hex_g, 1.0},  {-1.0, 0.0},
                                                          {-hex_g, -1.0}, {hex_g, -1.0}};
      auto PolygonRadius = [&](double ux, double uz)
      {
        double r = mfem::infinity();
        for (std::size_t k = 0; k < hexagon.size(); k++)
        {
          const auto &a = hexagon[k], &b = hexagon[(k + 1) % hexagon.size()];
          const double nx = b[1] - a[1], nz = a[0] - b[0];  // outward normal of side a -> b
          const double denominator = nx * ux + nz * uz;
          if (denominator > 1.0e-14)
          {
            r = std::min(r, (nx * a[0] + nz * a[1]) / denominator);
          }
        }
        return r;
      };
      // The map is the hexagon map up to level 2 L, blends linearly to the identity at
      // level 3 L and leaves the outer grid (the PEC box walls stay on the bounding box, so
      // that the island's plane remains the process plane) unchanged.
      for (int vertex = 0; vertex < serial.GetNV(); vertex++)
      {
        double *point = serial.GetVertex(vertex);
        const double lx = point[0] - c, lz = point[2] - c;
        const double norm = std::hypot(lx, lz);
        const double level = std::max(std::abs(lx), std::abs(lz));
        if (norm > 1.0e-12 && level < 3.0 * hex_L - 1.0e-9)
        {
          const double ux = lx / norm, uz = lz / norm;
          const double square = 1.0 / std::max(std::abs(ux), std::abs(uz));
          const double hexagon_scale = PolygonRadius(ux, uz) / square;
          const double blend = level <= 2.0 * hex_L ? 1.0 : (3.0 * hex_L - level) / hex_L;
          const double scale = 1.0 + blend * (hexagon_scale - 1.0);
          point[0] = c + scale * lx;
          point[2] = c + scale * lz;
        }
      }
      serial.FinalizeTopology();
      serial.Finalize();
      return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
    };
    // Extent 8: the hexagon (level 1) stays more than 2 R from the PEC box walls.
    auto hexagon_mesh = MakeHexagonMesh(8.0, 0.1);
    const auto corner_family_path =
        temp.temp_dir / "fabrication-process-corner-family.json";
    const auto corner_family_no90_path =
        temp.temp_dir / "fabrication-process-corner-family-no90.json";
    const auto corner_family_no_anchor_path =
        temp.temp_dir / "fabrication-process-corner-family-no-anchor.json";
    const auto corner_family_no_wide_path =
        temp.temp_dir / "fabrication-process-corner-family-no-wide.json";
    if (Mpi::Root(Mpi::World()))
    {
      json family_library = {
          {"Version", 3},
          {"TraceLiftVersion", 2},
          {"Name", "unit-test-corner-family-3d"},
          {"MatchingRadius", hex_R},
          {"Fabrication",
           {{"InterfaceLayers", {{"SA", {{"Thickness", 0.002}, {"Permittivity", 4.0}}}}}}},
          {"Models", json::array()}};
      json isolated = {{"Name", "isolated"},
                       {"Topology", "IsolatedEdge"},
                       {"CouponDepth", 0.2},
                       {"FabricatedMatrix", fabricated_path.string()},
                       {"ThinMatrix", thin_path.string()},
                       {"FabricatedSurfaceMatrix", fabricated_surface_path.string()},
                       {"ThinSurfaceMatrix", thin_surface_path.string()},
                       {"BasisPoints", points_path.string()},
                       {"Interfaces", {{{"Type", "SA"}, {"Coupon", 1}}}}};
      family_library["Models"].push_back(isolated);
      // The family's coupons are built on the trace basis rule (corner-family review
      // 2026-09-29): one knot semantics for every node, 72 knots, the same zero set; each
      // with its segment's connectivity (one triangulation per segment).
      const auto family_fabricated_path = temp.temp_dir / "corner-family-fabricated.csv";
      const auto family_thin_path = temp.temp_dir / "corner-family-thin.csv";
      const auto family_fabricated_surface_path =
          temp.temp_dir / "corner-family-fabricated-surface.csv";
      const auto family_thin_surface_path =
          temp.temp_dir / "corner-family-thin-surface.csv";
      WriteCornerMatrices(family_fabricated_path, family_fabricated_surface_path, 72, 3.0,
                          0.05, hex_R);
      WriteCornerMatrices(family_thin_path, family_thin_surface_path, 72, 1.0, 0.01, hex_R);
      const std::vector<std::pair<double, double>> family_nodes = {
          {90.0, 112.5},        {105.0, 112.5}, {120.0, 112.5}, {135.0, 112.5},
          {hex_passage, 166.7}, {160.0, 166.7}, {165.0, 166.7}, {180.0, 166.7}};
      for (const auto &[angle, connectivity] : family_nodes)
      {
        std::ostringstream tag;
        tag << std::setprecision(12) << angle;
        const auto files =
            WriteCornerBasisFiles(temp.temp_dir, "family-" + tag.str(), angle, true, hex_R,
                                  0.05 * hex_R, 0.025 * hex_R, true, connectivity);
        json model = {{"Name", "convex-corner-" + tag.str()},
                      {"Topology", "ConvexCorner"},
                      {"Angle", angle},
                      {"AngleDegrees", angle},
                      {"Convexity", "Convex"},
                      {"AngleTolerance", 1.0e-6},
                      {"CornerRadius", 0.0},
                      {"CornerRadiusTolerance", 0.0},
                      {"FabricatedMatrix", family_fabricated_path.string()},
                      {"ThinMatrix", family_thin_path.string()},
                      {"FabricatedSurfaceMatrix", family_fabricated_surface_path.string()},
                      {"ThinSurfaceMatrix", family_thin_surface_path.string()},
                      {"BasisPoints", files.points.string()},
                      {"TraceMesh",
                       {{"Vertices", files.vertices.string()},
                        {"Triangles", files.triangles.string()}}},
                      {"ContourGroups", files.contour_groups},
                      {"ZeroTraceIndices", files.zero_trace_indices},
                      {"TraceBasis", files.trace_basis},
                      {"Interfaces", {{{"Type", "SA"}, {"Coupon", 1}}}}};
        family_library["Models"].push_back(model);
      }
      std::ofstream output(corner_family_path);
      output << family_library.dump(2) << "\n";
      auto no90 = family_library;
      no90["Name"] = "unit-test-corner-family-no90-3d";
      no90["Models"].erase(no90["Models"].begin() + 1);
      std::ofstream no90_output(corner_family_no90_path);
      no90_output << no90.dump(2) << "\n";
      auto no_anchor = family_library;
      no_anchor["Name"] = "unit-test-corner-family-no-anchor-3d";
      no_anchor["Models"].erase(no_anchor["Models"].end() - 1);
      std::ofstream no_anchor_output(corner_family_no_anchor_path);
      no_anchor_output << no_anchor.dump(2) << "\n";
      // Without the 160 / 165 / 180 nodes the wide segment is the passage node alone.
      auto no_wide = family_library;
      no_wide["Name"] = "unit-test-corner-family-no-wide-3d";
      no_wide["Models"].erase(no_wide["Models"].end() - 3, no_wide["Models"].end());
      std::ofstream no_wide_output(corner_family_no_wide_path);
      no_wide_output << no_wide.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    auto hexagon_config = island_config;
    auto &hexagon_correction =
        hexagon_config["Solver"]["Electrostatic"]["ResponseCorrection"];
    hexagon_correction.erase("PatchConstruction");
    hexagon_correction["UnmatchedPolicy"] = "Warn";
    const auto hexagon_manifest_path =
        temp.temp_dir / "surface-response-requirements-hexagon.json";
    const auto hexagon_patches_path = temp.temp_dir / "surface-response-patches.csv";
    auto RunHexagon = [&](const fs::path &library)
    {
      hexagon_correction["Library"] = library.string();
      IoData hexagon_iodata(hexagon_config, false);
      hexagon_iodata.boundaries.cracked_attributes.insert(9);
      // The shared patches CSV of the previous run is read by every rank (ReadPatchRows)
      // with no collective after the reads, so only the root (the writer) removes it, and
      // only once every rank has finished reading it.
      Mpi::Barrier(Mpi::World());
      if (Mpi::Root(Mpi::World()))
      {
        fs::remove(hexagon_patches_path);
      }
      WriteSurfaceResponseRequirements(hexagon_iodata, *hexagon_mesh,
                                       hexagon_manifest_path.string());
      Mpi::Barrier(Mpi::World());
      std::ifstream input(hexagon_manifest_path);
      REQUIRE(input);
      return json::parse(input);
    };
    const double wide_angle =
        180.0 - 2.0 * std::atan(1.0 - hex_g) * 180.0 / M_PI;                   // 157.38
    const double narrow_angle = 90.0 + std::atan(1.0 - hex_g) * 180.0 / M_PI;  // 101.31
    {
      const json manifest = RunHexagon(corner_family_path);
      int wide = 0, narrow = 0;
      for (const auto &feature : manifest["Identification"]["Features"])
      {
        if (feature["Type"] != "ConvexCorner")
        {
          continue;
        }
        const double angle = feature["Signature"]["AngleDegrees"].get<double>();
        CHECK(feature["Signature"]["CornerRadiusOverR"].get<double>() == 0.0);
        CHECK(feature["Match"]["Status"] == "Matched");
        const std::string model = feature["Match"]["Model"].get<std::string>();
        if (std::abs(angle - wide_angle) < 1.0e-6)
        {
          // Cubic on the segment [153.435, 180] keyed 166.7; the base is the nearest node
          // (160: 2.62 deg away, the passage node 3.95).
          CHECK(model.find("convex-corner-160@corner-angle") != std::string::npos);
          CHECK(model.find("-cubic") != std::string::npos);
          wide++;
        }
        else
        {
          // Cubic on the segment [90, 135] keyed 112.5; the base is the nearest node (105).
          CHECK_THAT(angle, WithinAbs(narrow_angle, 1.0e-6));
          CHECK(model.find("convex-corner-105@corner-angle") != std::string::npos);
          CHECK(model.find("-cubic") != std::string::npos);
          narrow++;
        }
        // One patch of weight one per corner.
        int patches = 0;
        for (const auto &row : ReadPatchRows(hexagon_patches_path))
        {
          if (std::stoi(row[1]) == feature["Id"].get<int>())
          {
            CHECK(row[3] == model);
            CHECK_THAT(std::stod(row[6]), WithinAbs(1.0, 1.0e-12));
            patches++;
          }
        }
        CHECK(patches == 1);
      }
      CHECK(wide == 2);
      CHECK(narrow == 4);
      // The version-1 records: Interpolated with the family selection and its weights.
      int records = 0;
      for (const auto &record : manifest["Requirements"])
      {
        if (record["Topology"] != "ConvexCorner")
        {
          continue;
        }
        CHECK(record["Status"] == "Interpolated");
        REQUIRE(record.contains("CornerFamily"));
        const auto &family = record["CornerFamily"];
        const double angle = family["AngleDegrees"].get<double>();
        CHECK(family["Convexity"] == "Convex");
        CHECK_THAT(family["MaxTurnDegrees"].get<double>(), WithinAbs(90.0, 1.0e-9));
        // The smallest node turn is the 165 deg node's (the first-order record field; the
        // stencil itself is the segment's cubic).
        CHECK_THAT(family["FirstOrderTurnDegrees"].get<double>(), WithinAbs(15.0, 1.0e-9));
        // (The node angles are the models' Angle in radians back in degrees, the group's
        // AngleDegrees the representative on the 1e-6 deg signature grid: keys rounded,
        // weights compared at 1e-6.)
        std::map<double, double> weights;
        for (const auto &node : family["Nodes"])
        {
          weights[std::round(node["AngleDegrees"].get<double>() * 1.0e6) * 1.0e-6] =
              node["Weight"].get<double>();
        }
        double sum = 0.0;
        for (const auto &[node_angle, weight] : weights)
        {
          (void)node_angle;
          sum += weight;
        }
        CHECK_THAT(sum, WithinAbs(1.0, 1.0e-9));
        // Both classes: cubic Lagrange on the four nodes of the angle's segment (the
        // segment's connectivity angle recorded), weights the Lagrange polynomials in the
        // turn.
        CHECK(family["InterpolationRule"] == "cubic");
        REQUIRE(weights.size() == 4);
        const bool wide_record = std::abs(angle - wide_angle) < 1.0e-6;
        CHECK_THAT(family["ConnectivityAngleDegrees"].get<double>(),
                   WithinAbs(wide_record ? 166.7 : 112.5, 1.0e-9));
        const std::vector<double> expected_nodes =
            wide_record ? std::vector<double>{hex_passage, 160.0, 165.0, 180.0}
                        : std::vector<double>{90.0, 105.0, 120.0, 135.0};
        for (const double node_angle : expected_nodes)
        {
          CHECK(weights.count(std::round(node_angle * 1.0e6) * 1.0e-6) == 1);
        }
        {
          const double t = 180.0 - (wide_record ? wide_angle : narrow_angle);
          for (const auto &[node_angle, weight] : weights)
          {
            double expected = 1.0;
            const double ti = 180.0 - node_angle;
            for (const auto &[other_angle, other_weight] : weights)
            {
              (void)other_weight;
              const double tj = 180.0 - other_angle;
              if (other_angle != node_angle)
              {
                expected *= (t - tj) / (ti - tj);
              }
            }
            CHECK_THAT(weight, WithinAbs(expected, 1.0e-6));
          }
        }
        records++;
      }
      CHECK(records == 2);
    }
    {
      // Without the 90 deg coupon the 101 deg corners are sharper than the sharpest coupon
      // (105 deg): unmatched with the reason; the 157 deg corners keep their cubic segment.
      const json manifest = RunHexagon(corner_family_no90_path);
      int refused = 0, cubic = 0;
      for (const auto &feature : manifest["Identification"]["Features"])
      {
        if (feature["Type"] != "ConvexCorner")
        {
          continue;
        }
        if (feature["Match"]["Status"] == "Missing")
        {
          CHECK(feature["Match"]["Note"].get<std::string>().find("sharper than") !=
                std::string::npos);
          refused++;
        }
        else
        {
          CHECK(feature["Match"]["Model"].get<std::string>().find(
                    "convex-corner-160@corner-angle") != std::string::npos);
          CHECK(feature["Match"]["Model"].get<std::string>().find("-cubic") !=
                std::string::npos);
          cubic++;
        }
      }
      CHECK(refused == 4);
      CHECK(cubic == 2);
    }
    {
      // Without the straight anchor the 157 deg corners are quadratic on the three
      // remaining nodes of their segment (153.435 / 160 / 165 keyed 166.7, base 160: the
      // highest order the segment supports); the 101 deg corners keep their cubic segment
      // [90, 135].
      const json manifest = RunHexagon(corner_family_no_anchor_path);
      int quadratic = 0, cubic = 0;
      for (const auto &feature : manifest["Identification"]["Features"])
      {
        if (feature["Type"] != "ConvexCorner")
        {
          continue;
        }
        REQUIRE(feature["Match"]["Status"] == "Matched");
        const std::string model = feature["Match"]["Model"].get<std::string>();
        if (model.find("-quadratic") != std::string::npos)
        {
          CHECK(model.find("convex-corner-160@corner-angle") != std::string::npos);
          quadratic++;
        }
        else
        {
          CHECK(model.find("convex-corner-105@corner-angle") != std::string::npos);
          CHECK(model.find("-cubic") != std::string::npos);
          cubic++;
        }
      }
      CHECK(quadratic == 2);
      CHECK(cubic == 4);
    }
    {
      // Without the 160 / 165 / 180 nodes the 157 deg corners are wider than the widest
      // coupon (the passage node 153.435): unmatched with the reason (no extrapolation);
      // the 101 deg corners keep their cubic segment [90, 135].
      const json manifest = RunHexagon(corner_family_no_wide_path);
      int refused = 0, cubic = 0;
      for (const auto &feature : manifest["Identification"]["Features"])
      {
        if (feature["Type"] != "ConvexCorner")
        {
          continue;
        }
        if (feature["Match"]["Status"] == "Missing")
        {
          CHECK(feature["Match"]["Note"].get<std::string>().find("wider than") !=
                std::string::npos);
          refused++;
        }
        else
        {
          CHECK(feature["Match"]["Model"].get<std::string>().find(
                    "convex-corner-105@corner-angle") != std::string::npos);
          CHECK(feature["Match"]["Model"].get<std::string>().find("-cubic") !=
                std::string::npos);
          cubic++;
        }
      }
      CHECK(refused == 2);
      CHECK(cubic == 4);
    }
  }

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator Maxwell islands",
                 "[surfaceresponseoperator][3d][maxwell][corner][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json island_config = IslandConfig();
  json convex_island_config = ConvexIslandConfig();
  IoData convex_island_iodata(convex_island_config, false);
  convex_island_iodata.boundaries.cracked_attributes.insert(9);
  const auto &island_line_rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2);
  // The island's straight segments and corners (asserted by the island corners case) and
  // the electrostatic patch counts the Maxwell operators reproduce.
  const auto island_edges =
      SummarizeInterfaceEdges(*MakeIslandMesh(), convex_island_iodata.boundaries, 4);
  const auto &island_segments = island_edges.segments;
  const int island_corners = island_edges.corners;
  const int removed_straight_patches = 2 * island_corners * island_line_rule.GetNPoints();
  const auto touching_segments =
      SummarizeInterfaceEdges(*MakeTouchingIslandMesh(), convex_island_iodata.boundaries, 4)
          .segments;
  auto junction_island_config = convex_island_config;
  junction_island_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      junction_library_3d_path.string();
  IoData junction_island_iodata(junction_island_config, false);
  junction_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> junction_island_meshes;
  junction_island_meshes.push_back(std::make_unique<Mesh>(MakeTouchingIslandMesh()));
  LaplaceOperator junction_island_laplace(junction_island_iodata, junction_island_meshes);
  SurfaceResponseOperator junction_island_response(junction_island_iodata,
                                                   junction_island_laplace);
  json rounded_island_config = RoundedIslandConfig();
  constexpr int rounded_corner_count = 4;
  mfem::VectorConstantCoefficient field_coefficient = ConstantFieldCoefficient();

  json convex_maxwell_island_config = ConvexMaxwellIslandConfig();
  IoData convex_maxwell_island_iodata(convex_maxwell_island_config, false);
  convex_maxwell_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> convex_maxwell_island_meshes;
  convex_maxwell_island_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
  SpaceOperator convex_maxwell_island_space(convex_maxwell_island_iodata,
                                            convex_maxwell_island_meshes);
  SurfaceResponseOperator convex_maxwell_island_response(convex_maxwell_island_iodata,
                                                         convex_maxwell_island_space);
  CHECK(convex_maxwell_island_response.GetPatchCount() ==
        static_cast<int>(island_segments.size()) * island_line_rule.GetNPoints() -
            removed_straight_patches + island_corners);

  GridFunction island_field(convex_maxwell_island_space.GetNDSpace(), true);
  island_field.Real().ProjectCoefficient(field_coefficient);
  island_field.Imag() = 0.0;
  const auto constant_island_response =
      convex_maxwell_island_response.GetMaxwellResponse(island_field, 0.0);
  CHECK(constant_island_response.loop_residual < 1.0e-10);
  CHECK(constant_island_response.corner_neighborhood_fraction == 0.0);
  CHECK(constant_island_response.closure_independent_confident);
  CHECK(constant_island_response.maximum_trace_closure_spread > 0.05);
  CHECK(constant_island_response.response_weighted_trace_closure_spread > 0.0);
  CHECK(constant_island_response.trace_closure_response_failure_fraction > 0.0);
  CHECK_FALSE(constant_island_response.confident);

  auto impedance_convex_maxwell_config = convex_maxwell_island_config;
  impedance_convex_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3,
                                                                           4, 5, 6};
  impedance_convex_maxwell_config["Boundaries"]["Impedance"] = {
      {{"Attributes", {9}}, {"Ls", 1.0e-13}}};
  impedance_convex_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      finite_impedance_convex_library_3d_path.string();
  IoData impedance_convex_maxwell_iodata(impedance_convex_maxwell_config, false);
  impedance_convex_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> impedance_convex_maxwell_meshes;
  impedance_convex_maxwell_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
  SpaceOperator impedance_convex_maxwell_space(impedance_convex_maxwell_iodata,
                                               impedance_convex_maxwell_meshes);
  SurfaceResponseOperator impedance_convex_maxwell_response(impedance_convex_maxwell_iodata,
                                                            impedance_convex_maxwell_space);
  CHECK(impedance_convex_maxwell_response.GetPatchCount() ==
        convex_maxwell_island_response.GetPatchCount());
  GridFunction impedance_convex_maxwell_field(impedance_convex_maxwell_space.GetNDSpace(),
                                              true);
  impedance_convex_maxwell_field.Real().ProjectCoefficient(field_coefficient);
  impedance_convex_maxwell_field.Imag() = 0.0;
  const auto impedance_convex_maxwell_result =
      impedance_convex_maxwell_response.GetMaxwellResponse(impedance_convex_maxwell_field,
                                                           0.0);
  CHECK(impedance_convex_maxwell_result.loop_residual < 1.0e-10);
  CHECK_THAT(impedance_convex_maxwell_result.matched_length_fraction,
             WithinAbs(1.0, 1.0e-12));
  CHECK(impedance_convex_maxwell_result.corner_neighborhood_fraction == 0.0);
  CHECK(impedance_convex_maxwell_result.boundary_law_verified);

  auto junction_maxwell_config = convex_maxwell_island_config;
  junction_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      junction_library_3d_path.string();
  IoData junction_maxwell_iodata(junction_maxwell_config, false);
  junction_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> junction_maxwell_meshes;
  junction_maxwell_meshes.push_back(std::make_unique<Mesh>(MakeTouchingIslandMesh()));
  SpaceOperator junction_maxwell_space(junction_maxwell_iodata, junction_maxwell_meshes);
  SurfaceResponseOperator junction_maxwell_response(junction_maxwell_iodata,
                                                    junction_maxwell_space);
  CHECK(junction_maxwell_response.GetPatchCount() ==
        junction_island_response.GetPatchCount());
  GridFunction junction_maxwell_field(junction_maxwell_space.GetNDSpace(), true);
  junction_maxwell_field.Real().ProjectCoefficient(field_coefficient);
  junction_maxwell_field.Imag() = 0.0;
  const auto junction_maxwell_result =
      junction_maxwell_response.GetMaxwellResponse(junction_maxwell_field, 0.0);
  CHECK(junction_maxwell_result.loop_residual < 1.0e-10);
  CHECK(junction_maxwell_result.corner_neighborhood_fraction == 0.0);

  const auto junction_requirements_path =
      temp.temp_dir / "surface-response-requirements-junction.json";
  WriteSurfaceResponseRequirements(junction_maxwell_iodata, *junction_maxwell_meshes.back(),
                                   junction_requirements_path.string());
  std::ifstream junction_requirements_input(junction_requirements_path);
  REQUIRE(junction_requirements_input);
  const json junction_requirements = json::parse(junction_requirements_input);
  // Phase 3 of the identification fix: the two squares touch at one vertex, a point
  // contact between two edge-connected metal components. The legacy classifier builds no
  // junction there (its arms must share one conductor); the version-2 identification
  // reports a Junction feature whose signature carries the arm conductors (two labels) and
  // flags the vertex as a PointContact, so the degenerate geometry is never silent.
  CHECK(std::none_of(junction_requirements["LegacyRequirements"].begin(),
                     junction_requirements["LegacyRequirements"].end(),
                     [](const auto &requirement)
                     { return requirement["Topology"] == "Junction"; }));
  const auto &junction_identification = junction_requirements["Identification"];
  const auto junction_feature =
      std::find_if(junction_identification["Features"].begin(),
                   junction_identification["Features"].end(),
                   [](const auto &feature) { return feature["Type"] == "Junction"; });
  REQUIRE(junction_feature != junction_identification["Features"].end());
  CHECK((*junction_feature)["Match"]["Status"] == "Missing");
  const auto &arm_conductors = (*junction_feature)["Signature"]["ArmConductors"];
  REQUIRE(arm_conductors.size() == 4);
  CHECK(std::set<int>(arm_conductors.begin(), arm_conductors.end()) == std::set<int>{1, 2});
  CHECK((*junction_feature)["Signature"]["ArmAnglesDegrees"].size() == 4);
  CHECK(std::count_if(junction_identification["Vertices"].begin(),
                      junction_identification["Vertices"].end(), [](const auto &vertex)
                      { return vertex.value("PointContact", false); }) == 1);

  auto impedance_junction_config = junction_maxwell_config;
  impedance_junction_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6};
  impedance_junction_config["Boundaries"]["Impedance"] = {
      {{"Attributes", {9}}, {"Ls", 1.0e-13}}};
  IoData impedance_junction_iodata(impedance_junction_config, false);
  impedance_junction_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> impedance_junction_meshes;
  impedance_junction_meshes.push_back(std::make_unique<Mesh>(MakeTouchingIslandMesh()));
  SpaceOperator impedance_junction_space(impedance_junction_iodata,
                                         impedance_junction_meshes);
  SurfaceResponseOperator impedance_junction_response(impedance_junction_iodata,
                                                      impedance_junction_space);
  // No legacy junction patch at the two-conductor point contact (see above).
  CHECK(impedance_junction_response.GetPatchCount() ==
        static_cast<int>(touching_segments.size()) * island_line_rule.GetNPoints());
  CHECK(impedance_junction_response.GetBasisSize() ==
        4 * static_cast<int>(touching_segments.size()) * island_line_rule.GetNPoints());
  GridFunction impedance_junction_field(impedance_junction_space.GetNDSpace(), true);
  impedance_junction_field.Real().ProjectCoefficient(field_coefficient);
  impedance_junction_field.Imag() = 0.0;
  const auto impedance_junction_result =
      impedance_junction_response.GetMaxwellResponse(impedance_junction_field, 0.0);
  CHECK(impedance_junction_result.loop_residual < 1.0e-10);

  // Separated fabrication planes are independent placements of the same local process.
  // They should both match unless their radius-R neighborhoods actually interact.
  auto multilayer_maxwell_config = convex_maxwell_island_config;
  multilayer_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4,
                                                                     5, 6, 9, 10};
  auto second_interface =
      multilayer_maxwell_config["Boundaries"]["Postprocessing"]["Dielectric"][0];
  second_interface["Index"] = 5;
  second_interface["Attributes"] = {10};
  multilayer_maxwell_config["Boundaries"]["Postprocessing"]["Dielectric"].push_back(
      second_interface);
  multilayer_maxwell_config["Solver"]["SurfaceResponseCorrection"]["TargetInterfaces"] = {
      4, 5};
  IoData multilayer_maxwell_iodata(multilayer_maxwell_config, false);
  multilayer_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  multilayer_maxwell_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> multilayer_maxwell_meshes;
  multilayer_maxwell_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(false, false, false, false, true)));
  SpaceOperator multilayer_maxwell_space(multilayer_maxwell_iodata,
                                         multilayer_maxwell_meshes);
  SurfaceResponseOperator multilayer_maxwell_response(multilayer_maxwell_iodata,
                                                      multilayer_maxwell_space);
  CHECK(multilayer_maxwell_response.GetPatchCount() ==
        2 * convex_maxwell_island_response.GetPatchCount());
  CHECK(multilayer_maxwell_response.GetTargetInterfaces() == std::set<int>{4, 5});
  GridFunction multilayer_field(multilayer_maxwell_space.GetNDSpace(), true);
  multilayer_field.Real().ProjectCoefficient(field_coefficient);
  multilayer_field.Imag() = 0.0;
  const auto multilayer_result =
      multilayer_maxwell_response.GetMaxwellResponse(multilayer_field, 0.0);
  CHECK_THAT(multilayer_result.matched_length_fraction, WithinAbs(1.0, 1.0e-12));
  CHECK(multilayer_result.fabricated_surface_energy.count(4) == 1);
  CHECK(multilayer_result.fabricated_surface_energy.count(5) == 1);

  Vector island_true, island_correction, island_probe, island_probe_correction;
  island_field.Real().GetTrueDofs(island_true);
  auto *island_data = island_true.HostWrite();
  for (int i = 0; i < island_true.Size(); i++)
  {
    island_data[i] = std::cos(0.23 * (i + 1 + 7 * Mpi::Rank(Mpi::World())));
  }
  island_true.SetSubVector(convex_maxwell_island_space.GetNDDbcTDofLists().back(), 0.0);
  island_field.Real().SetFromTrueDofs(island_true);
  const auto random_island_response =
      convex_maxwell_island_response.GetMaxwellResponse(island_field, 0.0);
  convex_maxwell_island_response.Mult(island_true, island_correction);
  // The operator applies the least-squares lift without the fallback (decision 955 D6): on
  // this random (circulating) field the postprocessed domain correction withholds the
  // fallback patches' defects (if any: the rank-dependent probe decides), which the
  // response reports beside it.
  CHECK_THAT(0.5 * electromagnetics::TimeAverageWeight(true) *
                 linalg::Dot(Mpi::World(), island_true, island_correction),
             WithinRel(random_island_response.domain_correction +
                           random_island_response.loop_fallback_domain_correction,
                       1.0e-10));
  island_probe.SetSize(island_true.Size());
  auto *island_probe_data = island_probe.HostWrite();
  for (int i = 0; i < island_probe.Size(); i++)
  {
    island_probe_data[i] = std::sin(0.31 * (i + 1 + 5 * Mpi::Rank(Mpi::World())));
  }
  island_probe.SetSubVector(convex_maxwell_island_space.GetNDDbcTDofLists().back(), 0.0);
  convex_maxwell_island_response.Mult(island_probe, island_probe_correction);
  CHECK_THAT(
      linalg::Dot(Mpi::World(), island_probe, island_correction),
      WithinRel(linalg::Dot(Mpi::World(), island_true, island_probe_correction), 1.0e-10));

  // A rounded-corner reference lies inside the PEC footprint. On a tetrahedral mesh,
  // exact line integration rejects an anchor path through that internal boundary. The
  // process-plane contour instead starts at a library-declared zero-trace knot.
  auto rounded_maxwell_island_config = rounded_island_config;
  rounded_maxwell_island_config["Problem"]["Type"] = "Eigenmode";
  rounded_maxwell_island_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4,
                                                                         5, 6, 9};
  rounded_maxwell_island_config["Boundaries"].erase("Terminal");
  rounded_maxwell_island_config["Solver"] = {
      {"Order", 1},
      {"Eigenmode", {{"Target", 1.0}}},
      {"SurfaceResponseCorrection",
       {{"Library", rounded_library_3d_path.string()},
        {"TargetInterfaces", {4}},
        {"UnmatchedPolicy", "Error"},
        {"Developer", true},
        {"PatchConstruction", "Legacy"}}}};
  IoData rounded_maxwell_island_iodata(rounded_maxwell_island_config, false);
  rounded_maxwell_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> rounded_maxwell_island_meshes;
  rounded_maxwell_island_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true, true)));
  SpaceOperator rounded_maxwell_island_space(rounded_maxwell_island_iodata,
                                             rounded_maxwell_island_meshes);
  SurfaceResponseOperator rounded_maxwell_island_response(rounded_maxwell_island_iodata,
                                                          rounded_maxwell_island_space);
  CHECK(rounded_maxwell_island_response.GetPatchCount() > rounded_corner_count);

  GridFunction rounded_island_field(rounded_maxwell_island_space.GetNDSpace(), true);
  rounded_island_field.Real().ProjectCoefficient(field_coefficient);
  rounded_island_field.Imag() = 0.0;
  const auto rounded_island_result =
      rounded_maxwell_island_response.GetMaxwellResponse(rounded_island_field, 0.0);
  CHECK(rounded_island_result.loop_residual < 1.0e-10);

  // Fixed-flux closure acts only on the free trace subspace. Matrix rows associated
  // with exact PEC trace knots are calibration artifacts and must not change either
  // closure when their free-free blocks are unchanged.
  auto constrained_perturbed_rounded_config = rounded_maxwell_island_config;
  constrained_perturbed_rounded_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      constrained_perturbed_rounded_library_3d_path.string();
  IoData constrained_perturbed_rounded_iodata(constrained_perturbed_rounded_config, false);
  constrained_perturbed_rounded_iodata.boundaries.cracked_attributes.insert(9);
  SurfaceResponseOperator constrained_perturbed_rounded_response(
      constrained_perturbed_rounded_iodata, rounded_maxwell_island_space);
  const auto constrained_perturbed_rounded_result =
      constrained_perturbed_rounded_response.GetMaxwellResponse(rounded_island_field, 0.0);
  CHECK_THAT(constrained_perturbed_rounded_result.domain_correction,
             WithinRel(rounded_island_result.domain_correction, 1.0e-12));
  CHECK_THAT(constrained_perturbed_rounded_result.domain_correction_fixed_flux,
             WithinRel(rounded_island_result.domain_correction_fixed_flux, 1.0e-12));
  CHECK_THAT(constrained_perturbed_rounded_result.fabricated_surface_energy.at(4),
             WithinRel(rounded_island_result.fabricated_surface_energy.at(4), 1.0e-12));
  CHECK_THAT(
      constrained_perturbed_rounded_result.fabricated_surface_energy_fixed_flux.at(4),
      WithinRel(rounded_island_result.fabricated_surface_energy_fixed_flux.at(4), 1.0e-12));
  CHECK_THAT(
      constrained_perturbed_rounded_result.response_weighted_trace_closure_spread,
      WithinRel(rounded_island_result.response_weighted_trace_closure_spread, 1.0e-12));
  CHECK_THAT(
      constrained_perturbed_rounded_result.trace_closure_response_failure_fraction,
      WithinAbs(rounded_island_result.trace_closure_response_failure_fraction, 1.0e-12));

  auto impedance_rounded_maxwell_config = rounded_maxwell_island_config;
  impedance_rounded_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3,
                                                                            4, 5, 6};
  impedance_rounded_maxwell_config["Boundaries"]["Impedance"] = {
      {{"Attributes", {9}}, {"Ls", 1.0e-13}}};
  impedance_rounded_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      finite_impedance_rounded_library_3d_path.string();
  IoData impedance_rounded_maxwell_iodata(impedance_rounded_maxwell_config, false);
  impedance_rounded_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> impedance_rounded_maxwell_meshes;
  impedance_rounded_maxwell_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true, true)));
  SpaceOperator impedance_rounded_maxwell_space(impedance_rounded_maxwell_iodata,
                                                impedance_rounded_maxwell_meshes);
  SurfaceResponseOperator impedance_rounded_maxwell_response(
      impedance_rounded_maxwell_iodata, impedance_rounded_maxwell_space);
  CHECK(impedance_rounded_maxwell_response.GetPatchCount() ==
        rounded_maxwell_island_response.GetPatchCount());
  GridFunction impedance_rounded_maxwell_field(impedance_rounded_maxwell_space.GetNDSpace(),
                                               true);
  impedance_rounded_maxwell_field.Real().ProjectCoefficient(field_coefficient);
  impedance_rounded_maxwell_field.Imag() = 0.0;
  const auto impedance_rounded_maxwell_result =
      impedance_rounded_maxwell_response.GetMaxwellResponse(impedance_rounded_maxwell_field,
                                                            0.0);
  CHECK(impedance_rounded_maxwell_result.loop_residual < 1.0e-10);
  CHECK_THAT(impedance_rounded_maxwell_result.matched_length_fraction,
             WithinAbs(1.0, 1.0e-12));
  CHECK(impedance_rounded_maxwell_result.corner_neighborhood_fraction == 0.0);
  CHECK_FALSE(impedance_rounded_maxwell_result.boundary_law_verified);
  CHECK_FALSE(impedance_rounded_maxwell_result.closure_independent_confident);

  auto rounded_concave_maxwell_config = rounded_maxwell_island_config;
  rounded_concave_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      rounded_concave_library_3d_path.string();
  rounded_concave_maxwell_config["Boundaries"]["Postprocessing"]["Dielectric"][0]
                                ["EdgeExcludeAttributes"] = {1, 2, 3, 4, 5, 6};
  IoData rounded_concave_maxwell_iodata(rounded_concave_maxwell_config, false);
  rounded_concave_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> rounded_concave_maxwell_meshes;
  rounded_concave_maxwell_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true, true, true)));
  SpaceOperator rounded_concave_maxwell_space(rounded_concave_maxwell_iodata,
                                              rounded_concave_maxwell_meshes);
  SurfaceResponseOperator rounded_concave_maxwell_response(rounded_concave_maxwell_iodata,
                                                           rounded_concave_maxwell_space);
  CHECK(rounded_concave_maxwell_response.GetPatchCount() ==
        rounded_maxwell_island_response.GetPatchCount());

  GridFunction rounded_concave_maxwell_field(rounded_concave_maxwell_space.GetNDSpace(),
                                             true);
  rounded_concave_maxwell_field.Real().ProjectCoefficient(field_coefficient);
  rounded_concave_maxwell_field.Imag() = 0.0;
  const auto rounded_concave_maxwell_result =
      rounded_concave_maxwell_response.GetMaxwellResponse(rounded_concave_maxwell_field,
                                                          0.0);
  CHECK(rounded_concave_maxwell_result.loop_residual < 1.0e-10);
  CHECK(rounded_concave_maxwell_result.corner_neighborhood_fraction == 0.0);

  auto interpolated_rounded_maxwell_island_config = rounded_maxwell_island_config;
  interpolated_rounded_maxwell_island_config["Solver"]["SurfaceResponseCorrection"]
                                            ["Library"] =
                                                interpolated_rounded_library_3d_path
                                                    .string();
  IoData interpolated_rounded_maxwell_island_iodata(
      interpolated_rounded_maxwell_island_config, false);
  interpolated_rounded_maxwell_island_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> interpolated_rounded_maxwell_island_meshes;
  interpolated_rounded_maxwell_island_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(true, true)));
  SpaceOperator interpolated_rounded_maxwell_island_space(
      interpolated_rounded_maxwell_island_iodata,
      interpolated_rounded_maxwell_island_meshes);
  SurfaceResponseOperator interpolated_rounded_maxwell_island_response(
      interpolated_rounded_maxwell_island_iodata,
      interpolated_rounded_maxwell_island_space);
  GridFunction interpolated_rounded_island_field(
      interpolated_rounded_maxwell_island_space.GetNDSpace(), true);
  interpolated_rounded_island_field.Real().ProjectCoefficient(field_coefficient);
  interpolated_rounded_island_field.Imag() = 0.0;
  const auto interpolated_rounded_island_result =
      interpolated_rounded_maxwell_island_response.GetMaxwellResponse(
          interpolated_rounded_island_field, 0.0);
  CHECK(interpolated_rounded_island_result.loop_residual < 1.0e-10);
  CHECK_THAT(interpolated_rounded_island_result.maximum_library_distance,
             WithinRel(0.25, 1.0e-12));
  CHECK_THAT(interpolated_rounded_island_result.domain_correction,
             WithinRel(rounded_island_result.domain_correction, 1.0e-12));
  for (const auto &[interface, energy] : rounded_island_result.fabricated_surface_energy)
  {
    CHECK_THAT(interpolated_rounded_island_result.fabricated_surface_energy.at(interface),
               WithinRel(energy, 1.0e-12));
    CHECK_THAT(
        interpolated_rounded_island_result.fabricated_surface_energy_fixed_flux.at(
            interface),
        WithinRel(rounded_island_result.fabricated_surface_energy_fixed_flux.at(interface),
                  1.0e-12));
  }

  // A local interface-signature conflict must not invalidate every segment carrying that
  // signature. The two islands are separated by less than 2R only along their facing
  // sides, so Warn omits those local segments while Error remains strict.
  auto mixed_signature_config = convex_maxwell_island_config;
  mixed_signature_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9, 10};
  mixed_signature_config["Boundaries"]["Postprocessing"]["Dielectric"] = {
      {{"Index", 4},
       {"Attributes", {9}},
       {"Type", "SA"},
       {"Thickness", 0.002},
       {"Permittivity", 4.0},
       {"AutomaticEdges", true},
       {"EdgeDistances", {0.2}},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}},
      {{"Index", 5},
       {"Attributes", {10}},
       {"Type", "MS"},
       {"Thickness", 0.002},
       {"Permittivity", 11.47},
       {"AutomaticEdges", true},
       {"EdgeDistances", {0.2}},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}}};
  mixed_signature_config["Solver"]["SurfaceResponseCorrection"]["TargetInterfaces"] = {4,
                                                                                       5};
  mixed_signature_config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] = "Warn";
  IoData mixed_signature_iodata(mixed_signature_config, false);
  mixed_signature_iodata.boundaries.cracked_attributes.insert(9);
  mixed_signature_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> mixed_signature_meshes;
  mixed_signature_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(false, false, false, true)));
  SpaceOperator mixed_signature_space(mixed_signature_iodata, mixed_signature_meshes);
  SurfaceResponseOperator mixed_signature_response(mixed_signature_iodata,
                                                   mixed_signature_space);
  CHECK(mixed_signature_response.GetPatchCount() > 0);

  GridFunction mixed_signature_field(mixed_signature_space.GetNDSpace(), true);
  mixed_signature_field.Real().ProjectCoefficient(field_coefficient);
  mixed_signature_field.Imag() = 0.0;
  const auto mixed_signature_result =
      mixed_signature_response.GetMaxwellResponse(mixed_signature_field, 0.0);
  CHECK(mixed_signature_result.matched_length_fraction > 0.0);
  CHECK(mixed_signature_result.matched_length_fraction < 1.0);
  CHECK(mixed_signature_result.fabricated_surface_energy.count(4) == 1);
  CHECK(mixed_signature_result.fabricated_surface_energy.count(5) == 1);

  auto local_interaction_config = mixed_signature_config;
  local_interaction_config["Boundaries"]["Postprocessing"]["Dielectric"] = {
      {{"Index", 4},
       {"Attributes", {9, 10}},
       {"Type", "SA"},
       {"Thickness", 0.002},
       {"Permittivity", 4.0},
       {"AutomaticEdges", true},
       {"EdgeDistances", {0.2}},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}}};
  local_interaction_config["Solver"]["SurfaceResponseCorrection"]["TargetInterfaces"] = {4};
  IoData local_interaction_iodata(local_interaction_config, false);
  local_interaction_iodata.boundaries.cracked_attributes.insert(9);
  local_interaction_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> local_interaction_meshes;
  local_interaction_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(false, false, false, true)));
  SpaceOperator local_interaction_space(local_interaction_iodata, local_interaction_meshes);
  SurfaceResponseOperator local_interaction_response(local_interaction_iodata,
                                                     local_interaction_space);
  CHECK(local_interaction_response.GetPatchCount() > 0);

  GridFunction local_interaction_field(local_interaction_space.GetNDSpace(), true);
  local_interaction_field.Real().ProjectCoefficient(field_coefficient);
  local_interaction_field.Imag() = 0.0;
  const auto local_interaction_result =
      local_interaction_response.GetMaxwellResponse(local_interaction_field, 0.0);
  CHECK(local_interaction_result.matched_length_fraction > 0.0);
  CHECK(local_interaction_result.matched_length_fraction < 1.0);
  CHECK(local_interaction_result.fabricated_surface_energy.count(4) == 1);

  auto strict_mixed_signature_config = mixed_signature_config;
  strict_mixed_signature_config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] =
      "Error";
  IoData strict_mixed_signature_iodata(strict_mixed_signature_config, false);
  strict_mixed_signature_iodata.boundaries.cracked_attributes.insert(9);
  strict_mixed_signature_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> strict_mixed_signature_meshes;
  strict_mixed_signature_meshes.push_back(
      std::make_unique<Mesh>(MakeIslandMesh(false, false, false, true)));
  SpaceOperator strict_mixed_signature_space(strict_mixed_signature_iodata,
                                             strict_mixed_signature_meshes);
  CHECK_THROWS_WITH(
      SurfaceResponseOperator(strict_mixed_signature_iodata, strict_mixed_signature_space),
      Catch::Matchers::ContainsSubstring("different interface mapping"));
#endif
}

namespace
{

// U6 (decision 818 / 821 (3)): M = Pᵀ W D P (SurfaceResponseOperator::Mult on the Maxwell
// path: ApplyDomainDefect in the fixed-trace mode) with W the diagonal patch weights and D
// the block-diagonal model domain defects S_fabricated - S_thin, each a symmetric response
// matrix, so W D is symmetric and <x, M y> = <y, M x> on random vectors holds iff
// ApplyTraceTranspose is the adjoint of ApplyTrace (hats, free arcs and open paths
// included).
void CheckMaxwellTraceAdjoint(const SurfaceResponseOperator &response, unsigned seed)
{
  auto SeededVector = [](Vector &x, unsigned vector_seed)
  {
    std::mt19937 generator(vector_seed + 1000 * Mpi::Rank(Mpi::World()));
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    for (int i = 0; i < x.Size(); i++)
    {
      x[i] = uniform(generator);
    }
  };
  Vector x(response.Height()), y(response.Height()), Mx(response.Height()),
      My(response.Height());
  SeededVector(x, seed);
  SeededVector(y, seed + 7);
  response.Mult(x, Mx);
  response.Mult(y, My);
  const double xMy = linalg::Dot(Mpi::World(), x, My);
  const double yMx = linalg::Dot(Mpi::World(), y, Mx);
  REQUIRE(std::abs(xMy) > 0.0);
  CHECK_THAT(yMx, WithinRel(xMy, 1.0e-12));
}

}  // namespace

TEST_CASE_METHOD(
    test::SurfaceResponseFiles, "SurfaceResponseOperator spatial cluster Maxwell",
    "[surfaceresponseoperator][3d][maxwell][spatial][placement][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json convex_maxwell_island_config = ConvexMaxwellIslandConfig();
  mfem::VectorConstantCoefficient field_coefficient = ConstantFieldCoefficient();

  // Two disconnected island corners separated diagonally by less than 2R form one
  // localized four-edge neighborhood. It contains perpendicular and endpoint-adjacent
  // interactions, so no longitudinal pair or parallel-cluster coupon can represent it.
  auto spatial_cluster_config = convex_maxwell_island_config;
  spatial_cluster_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9, 10};
  spatial_cluster_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {
      9, 10};
  spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      spatial_cluster_library_3d_path.string();
  IoData spatial_cluster_iodata(spatial_cluster_config, false);
  spatial_cluster_iodata.boundaries.cracked_attributes.insert(9);
  spatial_cluster_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> spatial_cluster_meshes;
  spatial_cluster_meshes.push_back(std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  SpaceOperator spatial_cluster_space(spatial_cluster_iodata, spatial_cluster_meshes);
  SurfaceResponseOperator spatial_cluster_response(spatial_cluster_iodata,
                                                   spatial_cluster_space);
  CHECK(spatial_cluster_response.GetPatchCount() > 0);
  CHECK(spatial_cluster_response.GetTargetInterfaces() == std::set<int>{4});
  CHECK_THAT(spatial_cluster_response.GetPatchWeight(), WithinRel(17.25, 1.0e-12));

  GridFunction spatial_cluster_field(spatial_cluster_space.GetNDSpace(), true);
  spatial_cluster_field.Real().ProjectCoefficient(field_coefficient);
  spatial_cluster_field.Imag() = 0.0;
  const auto spatial_cluster_result =
      spatial_cluster_response.GetMaxwellResponse(spatial_cluster_field, 0.0);
  CHECK(std::abs(spatial_cluster_result.domain_correction) > 0.0);
  CHECK(spatial_cluster_result.loop_residual < 1.0e-10);
  CHECK_THAT(spatial_cluster_result.matched_length_fraction, WithinAbs(1.0, 1.0e-12));
  CHECK(spatial_cluster_result.corner_neighborhood_fraction == 0.0);

  // PatchEnergy on the Maxwell path (decision 922 B; d919 review MAJOR-3): the records of
  // include_patches on a complex field. The totals are the include_patches = false result's
  // bitwise (the records read values the loop computes anyway); the spatial traces are the
  // spatial patches' (count, patch, model, contour size) with the real and imaginary
  // coefficients equal to GetSpatialPatchTraces of the field's real and imaginary parts
  // (the same line-integral trace of each part); the per-patch records sum to the model
  // rows and the per-path contour-loop maximum is the gate quantity.
  {
    GridFunction complex_field(spatial_cluster_space.GetNDSpace(), true);
    complex_field.Real().ProjectCoefficient(field_coefficient);
    mfem::Vector imaginary_value(3);
    imaginary_value[0] = -0.3;
    imaginary_value[1] = 0.5;
    imaginary_value[2] = 0.2;
    mfem::VectorConstantCoefficient imaginary_coefficient(imaginary_value);
    complex_field.Imag().ProjectCoefficient(imaginary_coefficient);
    const auto without = spatial_cluster_response.GetMaxwellResponse(complex_field, 0.0);
    const auto with = spatial_cluster_response.GetMaxwellResponse(complex_field, 0.0, true);
    CHECK(without.patch_contributions.empty());
    CHECK(without.spatial_traces.empty());
    CHECK(without.path_loop_residuals.empty());
    CHECK(with.domain_correction == without.domain_correction);
    CHECK(with.domain_correction_fixed_flux == without.domain_correction_fixed_flux);
    CHECK(with.fabricated_surface_energy == without.fabricated_surface_energy);
    CHECK(with.fabricated_surface_energy_fixed_flux ==
          without.fabricated_surface_energy_fixed_flux);
    CHECK(with.loop_residual == without.loop_residual);
    CHECK(with.response_weighted_loop_residual == without.response_weighted_loop_residual);
    CHECK(with.maximum_trace_closure_spread == without.maximum_trace_closure_spread);
    REQUIRE(with.model_contributions.size() == without.model_contributions.size());
    for (std::size_t m = 0; m < with.model_contributions.size(); m++)
    {
      CHECK(with.model_contributions[m].domain_correction ==
            without.model_contributions[m].domain_correction);
      CHECK(with.model_contributions[m].fabricated_surface_energy ==
            without.model_contributions[m].fabricated_surface_energy);
    }
    // The spatial traces (B-3: the spatial patches only) against GetSpatialPatchTraces.
    Vector real_true, imaginary_true;
    complex_field.Real().GetTrueDofs(real_true);
    complex_field.Imag().GetTrueDofs(imaginary_true);
    const auto real_traces = spatial_cluster_response.GetSpatialPatchTraces(real_true);
    const auto imaginary_traces =
        spatial_cluster_response.GetSpatialPatchTraces(imaginary_true);
    REQUIRE(!with.spatial_traces.empty());
    REQUIRE(with.spatial_traces.size() == real_traces.size());
    REQUIRE(with.spatial_traces.size() == imaginary_traces.size());
    CHECK(with.spatial_traces.size() <
          static_cast<std::size_t>(spatial_cluster_response.GetPatchCount()));
    for (std::size_t i = 0; i < with.spatial_traces.size(); i++)
    {
      const auto &trace = with.spatial_traces[i];
      CHECK(trace.patch == real_traces[i].patch);
      CHECK(trace.model == real_traces[i].model);
      CHECK(trace.contour_size == real_traces[i].contour_size);
      CHECK(trace.patch == imaginary_traces[i].patch);
      REQUIRE(trace.coefficients.size() == real_traces[i].coefficients.size());
      REQUIRE(trace.coefficients.size() == imaginary_traces[i].coefficients.size());
      CHECK(trace.coefficients.size() >= static_cast<std::size_t>(trace.contour_size));
      for (std::size_t k = 0; k < trace.coefficients.size(); k++)
      {
        CHECK_THAT(trace.coefficients[k].real(),
                   WithinAbs(real_traces[i].coefficients[k], 1.0e-12));
        CHECK_THAT(trace.coefficients[k].imag(),
                   WithinAbs(imaginary_traces[i].coefficients[k], 1.0e-12));
      }
    }
    // The per-patch records: every applied patch once, the sums the model rows.
    CHECK(with.patch_contributions.size() ==
          static_cast<std::size_t>(spatial_cluster_response.GetPatchCount()));
    std::map<int, SurfaceResponseOperator::ModelContribution> sums;
    for (const auto &contribution : with.patch_contributions)
    {
      auto &sum = sums[contribution.model];
      sum.patch_count += 1.0;
      sum.patch_weight += contribution.weight;
      sum.domain_correction += contribution.domain_correction;
      sum.domain_correction_fixed_flux += contribution.domain_correction_fixed_flux;
      for (const auto &[interface, energy] : contribution.fabricated_surface_energy)
      {
        sum.fabricated_surface_energy[interface] += energy;
      }
    }
    for (const auto &model : with.model_contributions)
    {
      if (model.patch_count == 0.0)
      {
        CHECK(sums.count(model.model) == 0);
        continue;
      }
      const auto &sum = sums.at(model.model);
      CHECK(sum.patch_count == model.patch_count);
      CHECK_THAT(sum.patch_weight, WithinRel(model.patch_weight, 1.0e-12));
      CHECK_THAT(sum.domain_correction, WithinRel(model.domain_correction, 1.0e-10));
      CHECK_THAT(sum.domain_correction_fixed_flux,
                 WithinRel(model.domain_correction_fixed_flux, 1.0e-10));
      for (const auto &[interface, energy] : model.fabricated_surface_energy)
      {
        CHECK_THAT(sum.fabricated_surface_energy.at(interface), WithinRel(energy, 1.0e-10));
      }
    }
    // The per-path loop residuals (decision 920): the contour-loop maximum is the gate.
    REQUIRE(!with.path_loop_residuals.empty());
    double maximum_contour_loop = 0.0;
    for (const auto &record : with.path_loop_residuals)
    {
      CHECK((record.kind == 0 || record.kind == 1));
      CHECK(record.scale > 0.0);
      CHECK(record.residual >= 0.0);
      if (record.kind == 0)
      {
        maximum_contour_loop = std::max(maximum_contour_loop, record.residual);
      }
    }
    CHECK_THAT(maximum_contour_loop, WithinAbs(with.loop_residual, 1.0e-12));
  }

  // U1 (decision 818 R2; DESIGN 5.1): the cap-interior hats (InteriorTraceCount) are
  // Maxwell trace coefficients too: each hat hangs from the nearest contour knot of its own
  // cap plane. On the constant field E0 every coefficient is exact: a knot's trace is
  // -E0 . (p - a0) from the reference conductor's anchor a0 (the open paths start there),
  // the conductor state is -E0 . (a1 - a0), the loop and hat residuals vanish.
  {
    auto cap_hat_maxwell_config = spatial_cluster_config;
    cap_hat_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
        cap_hat_spatial_cluster_library_3d_path.string();
    IoData cap_hat_maxwell_iodata(cap_hat_maxwell_config, false);
    cap_hat_maxwell_iodata.boundaries.cracked_attributes.insert(9);
    cap_hat_maxwell_iodata.boundaries.cracked_attributes.insert(10);
    SurfaceResponseOperator cap_hat_maxwell_response(cap_hat_maxwell_iodata,
                                                     spatial_cluster_space);
    CHECK(cap_hat_maxwell_response.GetPatchCount() ==
          spatial_cluster_response.GetPatchCount());
    CHECK(cap_hat_maxwell_response.GetBasisSize() ==
          spatial_cluster_response.GetBasisSize() + 2);
    const auto cap_hat_maxwell_result =
        cap_hat_maxwell_response.GetMaxwellResponse(spatial_cluster_field, 0.0);
    CHECK(cap_hat_maxwell_result.loop_residual < 1.0e-10);
    CHECK(cap_hat_maxwell_result.hat_residual < 1.0e-10);
    CHECK(cap_hat_maxwell_result.response_weighted_hat_residual < 1.0e-10);
    CHECK_THAT(cap_hat_maxwell_result.domain_correction,
               WithinRel(spatial_cluster_result.domain_correction, 1.0e-12));
    const double coordinate_scale =
        cap_hat_maxwell_iodata.units.GetMeshLengthRelativeScale();
    REQUIRE(coordinate_scale == 1.0);
    const std::array<std::array<double, 3>, 6> cap_hat_points = {{{0.025, -0.025, 0.02},
                                                                  {0.050, -0.050, 0.02},
                                                                  {0.075, -0.075, -0.02},
                                                                  {0.100, -0.100, -0.02},
                                                                  {0.060, -0.030, 0.02},
                                                                  {0.030, -0.060, -0.02}}};
    const std::array<std::array<double, 3>, 2> cap_hat_references = {
        {{0.0, 0.0, 0.0}, {0.125, -0.125, 0.0}}};
    const mfem::Vector &constant_field = field_coefficient.GetVec();
    Vector spatial_cluster_true;
    spatial_cluster_field.Real().GetTrueDofs(spatial_cluster_true);
    const auto cap_hat_traces =
        cap_hat_maxwell_response.GetPatchTraces(spatial_cluster_true);
    const auto cap_hat_names = cap_hat_maxwell_response.GetModelNames();
    int cap_hat_patches = 0;
    if (Mpi::Root(Mpi::World()))
    {
      for (const auto &entry : cap_hat_traces)
      {
        if (cap_hat_names.at(entry.model) != "offset-corner-pair-cap-hats")
        {
          continue;
        }
        cap_hat_patches++;
        const auto &assignments = cap_hat_maxwell_response.GetPatchAssignments();
        const auto assignment =
            std::find_if(assignments.begin(), assignments.end(),
                         [&](const auto &a) { return a.global_index == entry.patch; });
        // CHECKs only on the root-only branch: a rank-0 early exit would leave rank 1 in
        // the next collective.
        CHECK(entry.coefficients.size() == 7);
        CHECK(assignment != assignments.end());
        if (entry.coefficients.size() != 7 || assignment == assignments.end())
        {
          continue;
        }
        auto Device = [&](const std::array<double, 3> &local)
        {
          std::array<double, 3> p{};
          for (int d = 0; d < 3; d++)
          {
            p[d] = assignment->origin[d] +
                   (local[0] * assignment->axis_u[d] + local[1] * assignment->axis_v[d] +
                    local[2] * assignment->axis_w[d]) /
                       coordinate_scale;
          }
          return p;
        };
        auto Trace = [&](const std::array<double, 3> &p, const std::array<double, 3> &a)
        {
          double value = 0.0;
          for (int d = 0; d < 3; d++)
          {
            value -= constant_field[d] * (p[d] - a[d]);
          }
          return value;
        };
        const auto a0 = Device(cap_hat_references[0]);
        const auto a1 = Device(cap_hat_references[1]);
        for (std::size_t i = 0; i < cap_hat_points.size(); i++)
        {
          CHECK_THAT(entry.coefficients[i],
                     WithinAbs(Trace(Device(cap_hat_points[i]), a0), 1.0e-10));
        }
        CHECK_THAT(entry.coefficients[6], WithinAbs(Trace(a1, a0), 1.0e-10));
      }
      CHECK(cap_hat_patches == 1);
    }
    // U6 on hats + open paths.
    CheckMaxwellTraceAdjoint(cap_hat_maxwell_response, 29);
  }

  auto missing_spatial_cluster_config = spatial_cluster_config;
  missing_spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      convex_library_3d_path.string();
  missing_spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] =
      "Warn";
  IoData missing_spatial_cluster_iodata(missing_spatial_cluster_config, false);
  missing_spatial_cluster_iodata.boundaries.cracked_attributes.insert(9);
  missing_spatial_cluster_iodata.boundaries.cracked_attributes.insert(10);
  const auto spatial_requirements_path =
      temp.temp_dir / "surface-response-requirements-spatial.json";
  WriteSurfaceResponseRequirements(missing_spatial_cluster_iodata,
                                   *spatial_cluster_meshes.back(),
                                   spatial_requirements_path.string());
  std::ifstream spatial_requirements_input(spatial_requirements_path);
  REQUIRE(spatial_requirements_input);
  const json spatial_requirements = json::parse(spatial_requirements_input);
  const auto spatial_requirement =
      std::find_if(spatial_requirements["LegacyRequirements"].begin(),
                   spatial_requirements["LegacyRequirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "SpatialEdgeCluster" &&
                            requirement["Status"] == "Missing" &&
                            requirement["Geometry"].contains("Edges");
                   });
  REQUIRE(spatial_requirement != spatial_requirements["LegacyRequirements"].end());
  const auto &spatial_edges = (*spatial_requirement)["Geometry"]["Edges"];
  REQUIRE(spatial_edges.size() >= 2);
  std::set<int> spatial_conductors;
  for (const auto &edge : spatial_edges)
  {
    const int conductor = edge["Conductor"];
    CHECK(conductor > 0);
    spatial_conductors.insert(conductor);
    CHECK(edge["Point"].size() == 3);
    CHECK(edge["GapDirection"].size() == 3);
    CHECK(edge["ProcessNormal"].size() == 3);
    REQUIRE(edge["Interval"].size() == 2);
    CHECK(std::isfinite(edge["Interval"][0].get<double>()));
    CHECK(std::isfinite(edge["Interval"][1].get<double>()));
    CHECK(edge["Interval"][0].get<double>() <= 0.0);
    CHECK(edge["Interval"][1].get<double>() >= 0.0);
    CHECK(edge["Interval"][1].get<double>() > edge["Interval"][0].get<double>());
    CHECK(edge["InterfaceSlot"].get<int>() >= 0);
    CHECK(edge["BoundaryCondition"]["Type"] == "PEC");
  }
  CHECK(*spatial_conductors.begin() == 1);
  REQUIRE((*spatial_requirement)["Geometry"].contains("PlanViewFacets"));
  const auto &spatial_facets = (*spatial_requirement)["Geometry"]["PlanViewFacets"];
  REQUIRE(!spatial_facets.empty());
  std::set<int> facet_conductors;
  for (const auto &facet : spatial_facets)
  {
    facet_conductors.insert(facet["Conductor"].get<int>());
    REQUIRE(facet["Points"].size() >= 3);
    for (const auto &point : facet["Points"])
    {
      REQUIRE(point.size() == 3);
      CHECK(std::isfinite(point[0].get<double>()));
      CHECK(std::isfinite(point[1].get<double>()));
      CHECK(std::isfinite(point[2].get<double>()));
    }
  }
  CHECK(facet_conductors == spatial_conductors);
  REQUIRE((*spatial_requirement)["Geometry"].contains("PlanViewBoundary"));
  const auto &plan_view_boundary = (*spatial_requirement)["Geometry"]["PlanViewBoundary"];
  REQUIRE(plan_view_boundary.is_array());
  REQUIRE(!plan_view_boundary.empty());

  std::ifstream empty_spatial_library_input(convex_library_3d_path);
  REQUIRE(empty_spatial_library_input);
  auto empty_spatial_library = json::parse(empty_spatial_library_input);
  empty_spatial_library["Name"] = "unit-test-empty-spatial-process";
  empty_spatial_library["Models"] = json::array();
  const auto empty_spatial_library_path =
      temp.temp_dir / "surface-process-empty-spatial-3d.json";
  // Every rank reads a library file itself (ReadProcessLibrary): the root writes each
  // shared file and no rank reads it before the write is complete. An every-rank write
  // truncates the file under a rank that is already reading it (a rank-local parse error
  // that deadlocks the other ranks in their next collective).
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream empty_spatial_library_output(empty_spatial_library_path);
    empty_spatial_library_output << empty_spatial_library.dump(2) << "\n";
    empty_spatial_library_output.close();
  }
  Mpi::Barrier(Mpi::World());
  auto empty_spatial_config = missing_spatial_cluster_config;
  empty_spatial_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      empty_spatial_library_path.string();
  IoData empty_spatial_iodata(empty_spatial_config, false);
  empty_spatial_iodata.boundaries.cracked_attributes.insert(9);
  empty_spatial_iodata.boundaries.cracked_attributes.insert(10);
  const auto empty_spatial_requirements_path =
      temp.temp_dir / "surface-response-requirements-empty-spatial.json";
  WriteSurfaceResponseRequirements(empty_spatial_iodata, *spatial_cluster_meshes.back(),
                                   empty_spatial_requirements_path.string());
  std::ifstream empty_spatial_requirements_input(empty_spatial_requirements_path);
  REQUIRE(empty_spatial_requirements_input);
  const json empty_spatial_requirements = json::parse(empty_spatial_requirements_input);
  CHECK_FALSE(empty_spatial_requirements["Complete"]);
  CHECK(empty_spatial_requirements["Summary"]["Counts"]["Exact"] == 0);
  const auto empty_spatial_requirement =
      std::find_if(empty_spatial_requirements["LegacyRequirements"].begin(),
                   empty_spatial_requirements["LegacyRequirements"].end(),
                   [](const auto &requirement)
                   {
                     return requirement["Topology"] == "SpatialEdgeCluster" &&
                            requirement["Status"] == "Missing" &&
                            requirement["Geometry"].contains("PlanViewBoundary");
                   });
  REQUIRE(empty_spatial_requirement !=
          empty_spatial_requirements["LegacyRequirements"].end());
  CHECK((*empty_spatial_requirement)["Geometry"].contains("PlanViewFacets"));

  std::ifstream spatial_cluster_library_input(spatial_cluster_library_3d_path);
  REQUIRE(spatial_cluster_library_input);
  auto exact_mask_library = json::parse(spatial_cluster_library_input);
  exact_mask_library["Name"] = "unit-test-process-spatial-cluster-exact-mask-3d";
  auto &exact_mask_model = exact_mask_library["Models"].back();
  exact_mask_model["Name"] = "offset-corner-pair-exact-mask";
  exact_mask_model["Edges"] = spatial_edges;
  std::map<int, json> spatial_references;
  for (auto &edge : exact_mask_model["Edges"])
  {
    edge["BoundaryCondition"] = "PEC";
    spatial_references.try_emplace(edge["Conductor"].get<int>(), edge["Point"]);
  }
  if (spatial_references.size() == 1)
  {
    exact_mask_model.erase("ConductorReferences");
    exact_mask_model.erase("OpenContourPaths");
    exact_mask_model["ContourGroups"] = {4};
    exact_mask_model["Reference"] = spatial_references.begin()->second;
  }
  else
  {
    exact_mask_model.erase("Reference");
    exact_mask_model["ConductorReferences"] = json::array();
    for (const auto &[conductor, reference] : spatial_references)
    {
      (void)conductor;
      exact_mask_model["ConductorReferences"].push_back(reference);
    }
  }
  exact_mask_model["PlanViewBoundary"] = plan_view_boundary;
  const auto exact_mask_library_path =
      temp.temp_dir / "surface-process-spatial-cluster-exact-mask-3d.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream exact_mask_output(exact_mask_library_path);
    exact_mask_output << exact_mask_library.dump(2) << "\n";
    exact_mask_output.close();
  }
  Mpi::Barrier(Mpi::World());

  auto exact_mask_config = spatial_cluster_config;
  exact_mask_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      exact_mask_library_path.string();
  IoData exact_mask_iodata(exact_mask_config, false);
  exact_mask_iodata.boundaries.cracked_attributes.insert(9);
  exact_mask_iodata.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator exact_mask_response(exact_mask_iodata, spatial_cluster_space);
  CHECK(exact_mask_response.GetPatchCount() == spatial_cluster_response.GetPatchCount());
  CHECK_THAT(exact_mask_response.GetPatchWeight(),
             WithinRel(spatial_cluster_response.GetPatchWeight(), 1.0e-12));

  auto CheckPlanViewMaskStatus = [&](const fs::path &library_path,
                                     std::string_view expected_status,
                                     std::string_view suffix)
  {
    auto config = spatial_cluster_config;
    config["Solver"]["SurfaceResponseCorrection"]["Library"] = library_path.string();
    config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] = "Warn";
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    iodata.boundaries.cracked_attributes.insert(10);
    const auto path = temp.temp_dir / ("surface-response-requirements-mask-" +
                                       std::string(suffix) + ".json");
    WriteSurfaceResponseRequirements(iodata, *spatial_cluster_meshes.back(), path.string());
    std::ifstream input(path);
    REQUIRE(input);
    const json manifest = json::parse(input);
    const auto requirement = std::find_if(
        manifest["LegacyRequirements"].begin(), manifest["LegacyRequirements"].end(),
        [&](const auto &entry)
        {
          return entry["Topology"] == "SpatialEdgeCluster" &&
                 entry["Geometry"].contains("Edges") &&
                 entry["Geometry"]["Edges"].size() == spatial_edges.size();
        });
    REQUIRE(requirement != manifest["LegacyRequirements"].end());
    CHECK((*requirement)["Status"] == expected_status);
  };
  CheckPlanViewMaskStatus(exact_mask_library_path, "Exact", "exact");

  auto mismatched_mask_library = exact_mask_library;
  mismatched_mask_library["Name"] = "unit-test-process-spatial-cluster-mismatched-mask-3d";
  auto &mismatched_coordinate =
      mismatched_mask_library["Models"].back()["PlanViewBoundary"][0]["Segments"][0][0][0];
  mismatched_coordinate = mismatched_coordinate.get<long long int>() + 1;
  const auto mismatched_mask_library_path =
      temp.temp_dir / "surface-process-spatial-cluster-mismatched-mask-3d.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream mismatched_mask_output(mismatched_mask_library_path);
    mismatched_mask_output << mismatched_mask_library.dump(2) << "\n";
    mismatched_mask_output.close();
  }
  Mpi::Barrier(Mpi::World());
  CheckPlanViewMaskStatus(mismatched_mask_library_path, "Missing", "mismatched");

  // Spatial clusters match each physical edge's complete boundary law. The second
  // island is finite impedance while the first remains PEC; its straight edges,
  // corners, and coupled four-edge neighborhood all have exact object-form models.
  auto mixed_impedance_spatial_cluster_config = spatial_cluster_config;
  mixed_impedance_spatial_cluster_config["Boundaries"]["Ground"]["Attributes"] = {
      1, 2, 3, 4, 5, 6, 9};
  mixed_impedance_spatial_cluster_config["Boundaries"]["Impedance"] = {
      {{"Attributes", {10}}, {"Ls", 2.0e-13}}};
  mixed_impedance_spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      spatial_cluster_mixed_impedance_library_3d_path.string();
  IoData mixed_impedance_spatial_cluster_iodata(mixed_impedance_spatial_cluster_config,
                                                false);
  mixed_impedance_spatial_cluster_iodata.boundaries.cracked_attributes.insert(9);
  mixed_impedance_spatial_cluster_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> mixed_impedance_spatial_cluster_meshes;
  mixed_impedance_spatial_cluster_meshes.push_back(
      std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  SpaceOperator mixed_impedance_spatial_cluster_space(
      mixed_impedance_spatial_cluster_iodata, mixed_impedance_spatial_cluster_meshes);
  SurfaceResponseOperator mixed_impedance_spatial_cluster_response(
      mixed_impedance_spatial_cluster_iodata, mixed_impedance_spatial_cluster_space);
  GridFunction mixed_impedance_spatial_cluster_field(
      mixed_impedance_spatial_cluster_space.GetNDSpace(), true);
  mixed_impedance_spatial_cluster_field.Real().ProjectCoefficient(field_coefficient);
  mixed_impedance_spatial_cluster_field.Imag() = 0.0;
  const auto mixed_impedance_spatial_cluster_result =
      mixed_impedance_spatial_cluster_response.GetMaxwellResponse(
          mixed_impedance_spatial_cluster_field, 0.0);
  CHECK_THAT(mixed_impedance_spatial_cluster_result.matched_length_fraction,
             WithinAbs(1.0, 1.0e-12));
  CHECK(mixed_impedance_spatial_cluster_result.corner_neighborhood_fraction == 0.0);
  CHECK(mixed_impedance_spatial_cluster_result.boundary_law_verified);

  auto parameter_mismatch_spatial_cluster_config = mixed_impedance_spatial_cluster_config;
  parameter_mismatch_spatial_cluster_config
      ["Solver"]["SurfaceResponseCorrection"]["Library"] =
          spatial_cluster_parameter_mismatch_library_3d_path.string();
  parameter_mismatch_spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]
                                           ["UnmatchedPolicy"] = "Warn";
  IoData parameter_mismatch_spatial_cluster_iodata(
      parameter_mismatch_spatial_cluster_config, false);
  parameter_mismatch_spatial_cluster_iodata.boundaries.cracked_attributes.insert(9);
  parameter_mismatch_spatial_cluster_iodata.boundaries.cracked_attributes.insert(10);
  SurfaceResponseOperator parameter_mismatch_spatial_cluster_response(
      parameter_mismatch_spatial_cluster_iodata, mixed_impedance_spatial_cluster_space);
  CHECK(parameter_mismatch_spatial_cluster_response.GetPatchCount() > 0);
  CHECK(parameter_mismatch_spatial_cluster_response.GetPatchCount() <
        mixed_impedance_spatial_cluster_response.GetPatchCount());
  const auto parameter_mismatch_spatial_cluster_result =
      parameter_mismatch_spatial_cluster_response.GetMaxwellResponse(
          mixed_impedance_spatial_cluster_field, 0.0);
  CHECK(parameter_mismatch_spatial_cluster_result.matched_length_fraction > 0.0);
  CHECK(parameter_mismatch_spatial_cluster_result.matched_length_fraction < 1.0);

  auto cross_layer_spatial_cluster_config = spatial_cluster_config;
  cross_layer_spatial_cluster_config["Boundaries"]["Postprocessing"]["Dielectric"] = {
      {{"Index", 4},
       {"Attributes", {9}},
       {"Type", "SA"},
       {"Thickness", 0.002},
       {"Permittivity", 4.0},
       {"AutomaticEdges", true},
       {"EdgeDistances", {0.2}},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}},
      {{"Index", 5},
       {"Attributes", {10}},
       {"Type", "SA"},
       {"Thickness", 0.002},
       {"Permittivity", 4.0},
       {"AutomaticEdges", true},
       {"EdgeDistances", {0.2}},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}}};
  cross_layer_spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      cross_layer_spatial_cluster_library_3d_path.string();
  cross_layer_spatial_cluster_config["Solver"]["SurfaceResponseCorrection"]
                                    ["TargetInterfaces"] = {4, 5};
  IoData cross_layer_spatial_cluster_iodata(cross_layer_spatial_cluster_config, false);
  cross_layer_spatial_cluster_iodata.boundaries.cracked_attributes.insert(9);
  cross_layer_spatial_cluster_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> cross_layer_spatial_cluster_meshes;
  cross_layer_spatial_cluster_meshes.push_back(
      std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  SpaceOperator cross_layer_spatial_cluster_space(cross_layer_spatial_cluster_iodata,
                                                  cross_layer_spatial_cluster_meshes);
  SurfaceResponseOperator cross_layer_spatial_cluster_response(
      cross_layer_spatial_cluster_iodata, cross_layer_spatial_cluster_space);
  CHECK(cross_layer_spatial_cluster_response.GetPatchCount() > 0);
  CHECK(cross_layer_spatial_cluster_response.GetTargetInterfaces() == std::set<int>{4, 5});

  GridFunction cross_layer_spatial_cluster_field(
      cross_layer_spatial_cluster_space.GetNDSpace(), true);
  cross_layer_spatial_cluster_field.Real().ProjectCoefficient(field_coefficient);
  cross_layer_spatial_cluster_field.Imag() = 0.0;
  const auto cross_layer_spatial_cluster_result =
      cross_layer_spatial_cluster_response.GetMaxwellResponse(
          cross_layer_spatial_cluster_field, 0.0);
  CHECK(cross_layer_spatial_cluster_result.loop_residual < 1.0e-10);
  CHECK_THAT(cross_layer_spatial_cluster_result.matched_length_fraction,
             WithinAbs(1.0, 1.0e-12));
  CHECK(cross_layer_spatial_cluster_result.corner_neighborhood_fraction == 0.0);
  CHECK(cross_layer_spatial_cluster_result.fabricated_surface_energy.count(4) == 1);
  CHECK(cross_layer_spatial_cluster_result.fabricated_surface_energy.count(5) == 1);

  const auto cross_layer_requirements_path =
      temp.temp_dir / "surface-response-requirements-cross-layer.json";
  WriteSurfaceResponseRequirements(cross_layer_spatial_cluster_iodata,
                                   *cross_layer_spatial_cluster_meshes.back(),
                                   cross_layer_requirements_path.string());
  std::ifstream cross_layer_requirements_input(cross_layer_requirements_path);
  REQUIRE(cross_layer_requirements_input);
  const json cross_layer_requirements = json::parse(cross_layer_requirements_input);
  const auto cross_layer_requirement =
      std::find_if(cross_layer_requirements["LegacyRequirements"].begin(),
                   cross_layer_requirements["LegacyRequirements"].end(),
                   [](const auto &requirement)
                   {
                     if (requirement["Topology"] != "SpatialEdgeCluster" ||
                         !requirement["Geometry"].contains("Edges"))
                     {
                       return false;
                     }
                     std::set<int> slots;
                     for (const auto &edge : requirement["Geometry"]["Edges"])
                     {
                       slots.insert(edge["InterfaceSlot"].template get<int>());
                     }
                     return slots.size() == 2;
                   });
  REQUIRE(cross_layer_requirement != cross_layer_requirements["LegacyRequirements"].end());
  std::set<int> cross_layer_slots;
  for (const auto &edge : (*cross_layer_requirement)["Geometry"]["Edges"])
  {
    cross_layer_slots.insert(edge["InterfaceSlot"].get<int>());
    CHECK(edge["Conductor"].get<int>() > 0);
    CHECK(edge["BoundaryCondition"]["Type"] == "PEC");
  }
  CHECK(cross_layer_slots.size() == 2);

  // Cross-layer replacement is all-or-nothing. A library with no multi-slot model, or
  // with a multi-slot model that omits one physical target type, must leave the
  // interaction neighborhood unmatched instead of applying independent local coupons.
  auto CheckCrossLayerSpatialClusterMismatch = [&](const fs::path &library)
  {
    CAPTURE(library.string());
    auto mismatch_config = cross_layer_spatial_cluster_config;
    mismatch_config["Solver"]["SurfaceResponseCorrection"]["Library"] = library.string();
    mismatch_config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] = "Warn";
    IoData mismatch_iodata(mismatch_config, false);
    mismatch_iodata.boundaries.cracked_attributes.insert(9);
    mismatch_iodata.boundaries.cracked_attributes.insert(10);
    SurfaceResponseOperator mismatch_response(mismatch_iodata,
                                              cross_layer_spatial_cluster_space);
    CHECK(mismatch_response.GetPatchCount() > 0);
    CHECK(mismatch_response.GetPatchCount() <
          cross_layer_spatial_cluster_response.GetPatchCount());
    const auto result =
        mismatch_response.GetMaxwellResponse(cross_layer_spatial_cluster_field, 0.0);
    CHECK(result.matched_length_fraction > 0.0);
    CHECK(result.matched_length_fraction < 1.0);
  };
  CheckCrossLayerSpatialClusterMismatch(spatial_cluster_library_3d_path);
  CheckCrossLayerSpatialClusterMismatch(
      incomplete_cross_layer_spatial_cluster_library_3d_path);

  // A spatial cluster is an exact local topology signature. Perturbing one edge's
  // position or orientation, changing its metal boundary condition, or presenting one
  // more physical edge than the coupon describes must omit the interaction neighborhood.
  auto CheckSpatialClusterMismatch = [&](const fs::path &library)
  {
    CAPTURE(library.string());
    auto mismatch_config = spatial_cluster_config;
    mismatch_config["Solver"]["SurfaceResponseCorrection"]["Library"] = library.string();
    mismatch_config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] = "Warn";
    IoData mismatch_iodata(mismatch_config, false);
    mismatch_iodata.boundaries.cracked_attributes.insert(9);
    mismatch_iodata.boundaries.cracked_attributes.insert(10);
    SurfaceResponseOperator mismatch_response(mismatch_iodata, spatial_cluster_space);
    CHECK(mismatch_response.GetPatchCount() > 0);
    CHECK(mismatch_response.GetPatchCount() < spatial_cluster_response.GetPatchCount());
    const auto result = mismatch_response.GetMaxwellResponse(spatial_cluster_field, 0.0);
    CHECK(result.matched_length_fraction > 0.0);
    CHECK(result.matched_length_fraction < 1.0);
  };
  CheckSpatialClusterMismatch(spatial_cluster_position_mismatch_library_3d_path);
  CheckSpatialClusterMismatch(spatial_cluster_orientation_mismatch_library_3d_path);
  CheckSpatialClusterMismatch(spatial_cluster_interval_mismatch_library_3d_path);
  CheckSpatialClusterMismatch(spatial_cluster_extra_edge_library_3d_path);
  CheckSpatialClusterMismatch(spatial_cluster_impedance_mismatch_library_3d_path);

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator Maxwell free arc anchor start",
                 "[surfaceresponseoperator][3d][maxwell][corner][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  mfem::VectorConstantCoefficient field_coefficient = ConstantFieldCoefficient();
  const mfem::Vector &constant_field = field_coefficient.GetVec();
  // U3 (R1, the E1 semantics): the rounded corner whose top metal ring (z = 0.02, the slab
  // top in the thin device's air) carries three PEC knots and one free knot. The free
  // knot's trace is -E0 . (p - a) from the conductor anchor a = the Reference inside the
  // footprint, not -E0 . (p - p_PEC) from the arc's PEC knot (main ad2b39fd52: off by
  // -E0 . (p_PEC - a), E0_z t included); the PEC knots are exactly 0; the arc closes a true
  // loop (R4: loop residual < 1e-10 with the return line).
  json rounded_island_config = RoundedIslandConfig();
  auto slab_top_maxwell_config = rounded_island_config;
  slab_top_maxwell_config["Problem"]["Type"] = "Eigenmode";
  slab_top_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9};
  slab_top_maxwell_config["Boundaries"].erase("Terminal");
  slab_top_maxwell_config["Solver"] = {
      {"Order", 1},
      {"Eigenmode", {{"Target", 1.0}}},
      {"SurfaceResponseCorrection",
       {{"Library", slab_top_rounded_library_3d_path.string()},
        {"TargetInterfaces", {4}},
        {"UnmatchedPolicy", "Error"},
        {"Developer", true},
        {"PatchConstruction", "Legacy"}}}};
  IoData slab_top_maxwell_iodata(slab_top_maxwell_config, false);
  slab_top_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> slab_top_maxwell_meshes;
  slab_top_maxwell_meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh(true, true)));
  SpaceOperator slab_top_maxwell_space(slab_top_maxwell_iodata, slab_top_maxwell_meshes);
  SurfaceResponseOperator slab_top_maxwell_response(slab_top_maxwell_iodata,
                                                    slab_top_maxwell_space);
  constexpr int rounded_corner_count = 4;
  CHECK(slab_top_maxwell_response.GetPatchCount() > rounded_corner_count);
  const double coordinate_scale =
      slab_top_maxwell_iodata.units.GetMeshLengthRelativeScale();
  REQUIRE(coordinate_scale == 1.0);
  GridFunction slab_top_field(slab_top_maxwell_space.GetNDSpace(), true);
  slab_top_field.Real().ProjectCoefficient(field_coefficient);
  slab_top_field.Imag() = 0.0;
  const auto slab_top_result =
      slab_top_maxwell_response.GetMaxwellResponse(slab_top_field, 0.0);
  CHECK(slab_top_result.loop_residual < 1.0e-10);
  CHECK(slab_top_result.hat_residual == 0.0);
  Vector slab_top_true;
  slab_top_field.Real().GetTrueDofs(slab_top_true);
  const auto slab_top_traces = slab_top_maxwell_response.GetPatchTraces(slab_top_true);
  const auto slab_top_names = slab_top_maxwell_response.GetModelNames();
  if (Mpi::Root(Mpi::World()))
  {
    std::vector<std::array<double, 3>> corner_points;
    for (const double z : {-0.02, 0.0, 0.02})
    {
      corner_points.push_back({0.02, 0.02, z});
      corner_points.push_back({0.08, 0.02, z});
      corner_points.push_back({0.08, 0.08, z});
      corner_points.push_back({0.02, 0.08, z});
    }
    const std::set<int> slab_top_zero_knots = {4, 5, 6, 7, 9, 10, 11};
    const std::array<double, 3> rounded_reference = {0.125, 0.125, 0.0};
    int slab_top_corners = 0;
    for (const auto &entry : slab_top_traces)
    {
      if (slab_top_names.at(entry.model) != "convex-corner-90-r0.125-slab-top")
      {
        continue;
      }
      slab_top_corners++;
      const auto &assignments = slab_top_maxwell_response.GetPatchAssignments();
      const auto assignment =
          std::find_if(assignments.begin(), assignments.end(),
                       [&](const auto &a) { return a.global_index == entry.patch; });
      CHECK(entry.coefficients.size() == corner_points.size());
      CHECK(assignment != assignments.end());
      if (entry.coefficients.size() != corner_points.size() ||
          assignment == assignments.end())
      {
        continue;
      }
      auto Device = [&](const std::array<double, 3> &local)
      {
        std::array<double, 3> p{};
        for (int d = 0; d < 3; d++)
        {
          p[d] = assignment->origin[d] +
                 (local[0] * assignment->axis_u[d] + local[1] * assignment->axis_v[d] +
                  local[2] * assignment->axis_w[d]) /
                     coordinate_scale;
        }
        return p;
      };
      const auto anchor = Device(rounded_reference);
      for (std::size_t i = 0; i < corner_points.size(); i++)
      {
        double expected = 0.0;
        if (!slab_top_zero_knots.count(static_cast<int>(i)))
        {
          const auto p = Device(corner_points[i]);
          for (int d = 0; d < 3; d++)
          {
            expected -= constant_field[d] * (p[d] - anchor[d]);
          }
        }
        CHECK_THAT(entry.coefficients[i], WithinAbs(expected, 1.0e-10));
      }
    }
    CHECK(slab_top_corners == rounded_corner_count);
  }
  CheckMaxwellTraceAdjoint(slab_top_maxwell_response, 11);

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator Maxwell rounded corner slave routing",
                 "[surfaceresponseoperator][3d][maxwell][corner][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // U2, the rounded half (decision 818, stage 2: M-3 lifted; R1 / R3 / R4 on a
  // ZeroTraceIndices corner whose Reference lies inside the PEC footprint): the slab-top
  // rounded corner with an explicit TraceMesh carrying slave vertices on its ring edges
  // loads on the Maxwell path (refused on main by the slave-vertex rule) and reproduces the
  // slave-free model's traces on the constant field (the free bottom ring routed through
  // two slaves, the top ring's step from its free knot to the PEC knot through one; the
  // slave on the PEC-to-free edge that the anchor line replaces is on no line), with
  // exactly three more line functionals per corner patch; the arcs close true loops; Mult
  // stays symmetric with slave routing (U6).
  mfem::VectorConstantCoefficient field_coefficient = ConstantFieldCoefficient();
  auto MaxwellConfig = [&](const fs::path &library)
  {
    auto config = RoundedIslandConfig();
    config["Problem"]["Type"] = "Eigenmode";
    config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9};
    config["Boundaries"].erase("Terminal");
    config["Solver"] = {{"Order", 1},
                        {"Eigenmode", {{"Target", 1.0}}},
                        {"SurfaceResponseCorrection",
                         {{"Library", library.string()},
                          {"TargetInterfaces", {4}},
                          {"UnmatchedPolicy", "Error"},
                          {"Developer", true},
                          {"PatchConstruction", "Legacy"}}}};
    return config;
  };
  struct Island
  {
    std::unique_ptr<IoData> iodata;
    std::vector<std::unique_ptr<Mesh>> meshes;
    std::unique_ptr<SpaceOperator> space_op;
    std::unique_ptr<SurfaceResponseOperator> response;
  };
  auto Build = [&](const fs::path &library)
  {
    Island island;
    island.iodata = std::make_unique<IoData>(MaxwellConfig(library), false);
    island.iodata->boundaries.cracked_attributes.insert(9);
    island.meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh(true, true)));
    island.space_op = std::make_unique<SpaceOperator>(*island.iodata, island.meshes);
    island.response =
        std::make_unique<SurfaceResponseOperator>(*island.iodata, *island.space_op);
    return island;
  };
  const auto with_slaves = Build(slab_top_rounded_slave_library_3d_path);
  const auto without_slaves = Build(slab_top_rounded_library_3d_path);
  constexpr int rounded_corner_count = 4;
  REQUIRE(with_slaves.response->GetPatchCount() ==
          without_slaves.response->GetPatchCount());
  CHECK(with_slaves.response->GetPatchCount() > rounded_corner_count);

  auto Traces = [&](const Island &island)
  {
    GridFunction field(island.space_op->GetNDSpace(), true);
    field.Real().ProjectCoefficient(field_coefficient);
    field.Imag() = 0.0;
    const auto result = island.response->GetMaxwellResponse(field, 0.0);
    CHECK(result.loop_residual < 1.0e-10);
    Vector field_true;
    field.Real().GetTrueDofs(field_true);
    return island.response->GetPatchTraces(field_true);
  };
  const auto slave_traces = Traces(with_slaves);
  const auto plain_traces = Traces(without_slaves);
  REQUIRE(slave_traces.size() == plain_traces.size());
  const auto slave_names = with_slaves.response->GetModelNames();
  int corner_patches = 0;
  for (std::size_t i = 0; i < slave_traces.size(); i++)
  {
    REQUIRE(slave_traces[i].patch == plain_traces[i].patch);
    REQUIRE(slave_traces[i].coefficients.size() == plain_traces[i].coefficients.size());
    const bool corner =
        slave_names.at(slave_traces[i].model) == "convex-corner-90-r0.125-slab-top-slaves";
    corner_patches += corner ? 1 : 0;
    for (std::size_t k = 0; k < slave_traces[i].coefficients.size(); k++)
    {
      CHECK_THAT(slave_traces[i].coefficients[k],
                 WithinAbs(plain_traces[i].coefficients[k], 1.0e-10));
    }
  }
  CHECK(corner_patches == rounded_corner_count);
  const auto slave_lines =
      with_slaves.response->GetStatistics()["Correction"]["ContourLines"]["Total"]
          .get<long long>();
  const auto plain_lines =
      without_slaves.response->GetStatistics()["Correction"]["ContourLines"]["Total"]
          .get<long long>();
  CHECK(slave_lines == plain_lines + 3 * rounded_corner_count);
  CheckMaxwellTraceAdjoint(*with_slaves.response, 13);
#endif
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles, "SurfaceResponseOperator Maxwell placement ownership",
    "[surfaceresponseoperator][3d][maxwell][spatial][placement][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // U4 (R5): the electrostatic and the Maxwell constructor place the SAME patches on the
  // same geometry and library (the offset corner pair with the hat-free cluster library,
  // loadable on main: the cluster, the corners and the isolated-edge continuations clipped
  // at its support box): the rank-0 assignment lists agree entry by entry (model, frame,
  // weight, placed index), as do the counts and the total weight. Main ad2b39fd52 runs no
  // ownership stage on Maxwell.
  json island_config = IslandConfig();
  auto cluster_electrostatic_config = island_config;
  cluster_electrostatic_config["Boundaries"]["Terminal"] = {
      {{"Index", 1}, {"Attributes", {9}}}, {{"Index", 2}, {"Attributes", {10}}}};
  cluster_electrostatic_config["Boundaries"]["Postprocessing"]["Dielectric"][0]
                              ["Attributes"] = {9, 10};
  cluster_electrostatic_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      spatial_cluster_library_3d_path.string();
  IoData cluster_electrostatic_iodata(cluster_electrostatic_config, false);
  cluster_electrostatic_iodata.boundaries.cracked_attributes.insert(9);
  cluster_electrostatic_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> cluster_electrostatic_meshes;
  cluster_electrostatic_meshes.push_back(
      std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  LaplaceOperator cluster_laplace(cluster_electrostatic_iodata,
                                  cluster_electrostatic_meshes);
  SurfaceResponseOperator cluster_electrostatic_response(cluster_electrostatic_iodata,
                                                         cluster_laplace);

  json convex_maxwell_island_config = ConvexMaxwellIslandConfig();
  auto cluster_maxwell_config = convex_maxwell_island_config;
  cluster_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9, 10};
  cluster_maxwell_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {
      9, 10};
  cluster_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      spatial_cluster_library_3d_path.string();
  IoData cluster_maxwell_iodata(cluster_maxwell_config, false);
  cluster_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  cluster_maxwell_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> cluster_maxwell_meshes;
  cluster_maxwell_meshes.push_back(std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  SpaceOperator cluster_maxwell_space(cluster_maxwell_iodata, cluster_maxwell_meshes);
  SurfaceResponseOperator cluster_maxwell_response(cluster_maxwell_iodata,
                                                   cluster_maxwell_space);
  CHECK(cluster_maxwell_response.GetPatchCount() ==
        cluster_electrostatic_response.GetPatchCount());
  CHECK(cluster_maxwell_response.GetBasisSize() ==
        cluster_electrostatic_response.GetBasisSize());
  CHECK_THAT(cluster_maxwell_response.GetPatchWeight(),
             WithinRel(cluster_electrostatic_response.GetPatchWeight(), 1.0e-12));
  if (Mpi::Root(Mpi::World()))
  {
    const auto &electrostatic = cluster_electrostatic_response.GetPatchAssignments();
    const auto &maxwell = cluster_maxwell_response.GetPatchAssignments();
    CHECK(maxwell.size() == electrostatic.size());
    for (std::size_t i = 0; i < std::min(electrostatic.size(), maxwell.size()); i++)
    {
      CHECK(maxwell[i].model == electrostatic[i].model);
      CHECK(maxwell[i].global_index == electrostatic[i].global_index);
      CHECK_THAT(maxwell[i].weight, WithinRel(electrostatic[i].weight, 1.0e-12));
      for (int d = 0; d < 3; d++)
      {
        CHECK_THAT(maxwell[i].origin[d], WithinAbs(electrostatic[i].origin[d], 1.0e-12));
        CHECK_THAT(maxwell[i].axis_u[d], WithinAbs(electrostatic[i].axis_u[d], 1.0e-12));
        CHECK_THAT(maxwell[i].axis_v[d], WithinAbs(electrostatic[i].axis_v[d], 1.0e-12));
        CHECK_THAT(maxwell[i].axis_w[d], WithinAbs(electrostatic[i].axis_w[d], 1.0e-12));
      }
    }
  }
  // The ownership stage's own record: the ES Diagnostics keys it writes (the
  // domain-boundary classification is always among them in 3D) are present on Maxwell and
  // equal mod the wall times and the mirror band (the identification sets MirrorBandOverR 0
  // on Maxwell: no DomainBoundary mirror there, M-4). Main ad2b39fd52 writes only
  // "Uncovered" on Maxwell.
  {
    const auto electrostatic_statistics = cluster_electrostatic_response.GetStatistics();
    const auto maxwell_statistics = cluster_maxwell_response.GetStatistics();
    REQUIRE(electrostatic_statistics.contains("Diagnostics"));
    REQUIRE(maxwell_statistics.contains("Diagnostics"));
    const auto &electrostatic_diagnostics = electrostatic_statistics["Diagnostics"];
    const auto &maxwell_diagnostics = maxwell_statistics["Diagnostics"];
    std::function<void(json &)> StripWallTime = [&](json &value)
    {
      if (value.is_object())
      {
        value.erase("WallTime");
        value.erase("MirrorBandOverR");
        for (auto &[key, child] : value.items())
        {
          (void)key;
          StripWallTime(child);
        }
      }
      else if (value.is_array())
      {
        for (auto &child : value)
        {
          StripWallTime(child);
        }
      }
    };
    REQUIRE(electrostatic_diagnostics.contains("DomainBoundaryExclusions"));
    for (const char *key : {"DomainBoundaryExclusions", "ContinuationOwnership",
                            "TranslationalStretchesInsideSpatialSupport", "Uncovered",
                            "CornerArmTrim", "CornerArmExtension", "MirrorArmTrim"})
    {
      if (!electrostatic_diagnostics.contains(key))
      {
        continue;
      }
      INFO("Diagnostics key " << key);
      REQUIRE(maxwell_diagnostics.contains(key));
      json electrostatic_value = electrostatic_diagnostics[key];
      json maxwell_value = maxwell_diagnostics[key];
      StripWallTime(electrostatic_value);
      StripWallTime(maxwell_value);
      CHECK(maxwell_value == electrostatic_value);
    }
  }
  CheckMaxwellTraceAdjoint(cluster_maxwell_response, 23);

#endif
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles, "SurfaceResponseOperator Maxwell model contributions",
    "[surfaceresponseoperator][3d][maxwell][spatial][placement][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // M-5 (decisions 845 O-C / 846): the Maxwell response's per-model entries are the
  // electrostatic driver's aggregation (a model's row = the sum over its applied patches
  // of the same per-patch terms). On the U4 pair (the offset corner pair with the
  // hat-free cluster library: the cluster, the corners and the isolated-edge continuations
  // placed identically by both constructors) a constant field E0 and the potential
  // V = -E0 . x have the same traces, so every per-model value agrees to roundoff, and the
  // per-model sums are the totals. Both operators run under MPI-2 too: the per-model
  // entries ride the one batched reduction (the model list is replicated), and the result
  // is replicated on every rank.
  json island_config = IslandConfig();
  auto cluster_electrostatic_config = island_config;
  cluster_electrostatic_config["Boundaries"]["Terminal"] = {
      {{"Index", 1}, {"Attributes", {9}}}, {{"Index", 2}, {"Attributes", {10}}}};
  cluster_electrostatic_config["Boundaries"]["Postprocessing"]["Dielectric"][0]
                              ["Attributes"] = {9, 10};
  cluster_electrostatic_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      spatial_cluster_library_3d_path.string();
  IoData cluster_electrostatic_iodata(cluster_electrostatic_config, false);
  cluster_electrostatic_iodata.boundaries.cracked_attributes.insert(9);
  cluster_electrostatic_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> cluster_electrostatic_meshes;
  cluster_electrostatic_meshes.push_back(
      std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  LaplaceOperator cluster_laplace(cluster_electrostatic_iodata,
                                  cluster_electrostatic_meshes);
  SurfaceResponseOperator cluster_electrostatic_response(cluster_electrostatic_iodata,
                                                         cluster_laplace);

  json convex_maxwell_island_config = ConvexMaxwellIslandConfig();
  auto cluster_maxwell_config = convex_maxwell_island_config;
  cluster_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9, 10};
  cluster_maxwell_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {
      9, 10};
  cluster_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      spatial_cluster_library_3d_path.string();
  IoData cluster_maxwell_iodata(cluster_maxwell_config, false);
  cluster_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  cluster_maxwell_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> cluster_maxwell_meshes;
  cluster_maxwell_meshes.push_back(std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  SpaceOperator cluster_maxwell_space(cluster_maxwell_iodata, cluster_maxwell_meshes);
  SurfaceResponseOperator cluster_maxwell_response(cluster_maxwell_iodata,
                                                   cluster_maxwell_space);
  REQUIRE(cluster_maxwell_response.GetPatchCount() ==
          cluster_electrostatic_response.GetPatchCount());

  // The field is NORMAL to the islands' plane y = 0.5 (a PEC island carries no tangential
  // field; the Maxwell trace gauges every conductor at its own anchor, the electrostatic
  // trace samples the potential on it) and the potential vanishes on the islands, so the
  // two traces agree coefficient by coefficient: knot -E0 . (p - a), conductor 0.
  mfem::Vector normal_field(3);
  normal_field = 0.0;
  normal_field[1] = -0.4;
  mfem::VectorConstantCoefficient field_coefficient(normal_field);
  mfem::FunctionCoefficient potential_coefficient([](const mfem::Vector &x)
                                                  { return 0.4 * (x[1] - 0.5); });
  mfem::ParGridFunction potential(&cluster_laplace.GetH1Space().Get());
  potential.ProjectCoefficient(potential_coefficient);
  Vector potential_true;
  potential.GetTrueDofs(potential_true);
  GridFunction field(cluster_maxwell_space.GetNDSpace(), true);
  field.Real().ProjectCoefficient(field_coefficient);
  field.Imag() = 0.0;

  const auto electrostatic =
      cluster_electrostatic_response.GetElectrostaticResponse(potential_true, true, false);
  const auto maxwell = cluster_maxwell_response.GetMaxwellResponse(field, 0.0);
  // No loop-residual clause here: under a normal field every in-plane closed ring (the
  // corner model's) carries roundoff only, so its residual is a 0 / 0 ratio by construction
  // (the inplane review MINOR-4 class); the coefficient identity below is the exactness
  // check of this field.
  REQUIRE(electrostatic.model_contributions.size() > 1);
  REQUIRE(maxwell.model_contributions.size() == electrostatic.model_contributions.size());
  const auto maxwell_names = cluster_maxwell_response.GetModelNames();
  const auto electrostatic_names = cluster_electrostatic_response.GetModelNames();
  CHECK(maxwell_names == electrostatic_names);

  // The Maxwell value of the complex peak phasor is the time average of the electrostatic
  // reference of the same (real) field: 1/2 of it (decision 2383).
  auto CheckEnergy = [](double value, double reference)
  {
    if (std::abs(reference) > 0.0)
    {
      CHECK_THAT(value,
                 WithinRel(electromagnetics::TimeAverageWeight(true) * reference, 1.0e-10));
    }
    else
    {
      CHECK(value == 0.0);
    }
  };
  SurfaceResponseOperator::ModelContribution maxwell_sum, electrostatic_sum;
  double applied_models = 0.0;
  std::vector<double> replicated;
  for (std::size_t i = 0; i < maxwell.model_contributions.size(); i++)
  {
    const auto &m = maxwell.model_contributions[i];
    const auto &e = electrostatic.model_contributions[i];
    INFO("model " << m.model << " " << maxwell_names.at(m.model));
    CHECK(m.model == e.model);
    CHECK(m.patch_count == e.patch_count);
    CHECK_THAT(m.patch_weight, WithinRel(e.patch_weight, 1.0e-12));
    CheckEnergy(m.domain_correction, e.domain_correction);
    CheckEnergy(m.domain_correction_fixed_flux, e.domain_correction_fixed_flux);
    REQUIRE(m.fabricated_surface_energy.size() == e.fabricated_surface_energy.size());
    REQUIRE(m.fabricated_surface_energy_fixed_flux.size() ==
            e.fabricated_surface_energy_fixed_flux.size());
    for (const auto &[interface, energy] : e.fabricated_surface_energy)
    {
      REQUIRE(m.fabricated_surface_energy.count(interface) == 1);
      CheckEnergy(m.fabricated_surface_energy.at(interface), energy);
      CheckEnergy(m.fabricated_surface_energy_fixed_flux.at(interface),
                  e.fabricated_surface_energy_fixed_flux.at(interface));
      maxwell_sum.fabricated_surface_energy[interface] +=
          m.fabricated_surface_energy.at(interface);
      maxwell_sum.fabricated_surface_energy_fixed_flux[interface] +=
          m.fabricated_surface_energy_fixed_flux.at(interface);
      electrostatic_sum.fabricated_surface_energy[interface] += energy;
      replicated.insert(replicated.end(),
                        {m.fabricated_surface_energy.at(interface),
                         m.fabricated_surface_energy_fixed_flux.at(interface)});
    }
    applied_models += m.patch_count > 0.0 ? 1.0 : 0.0;
    maxwell_sum.patch_count += m.patch_count;
    maxwell_sum.patch_weight += m.patch_weight;
    maxwell_sum.domain_correction += m.domain_correction;
    maxwell_sum.domain_correction_fixed_flux += m.domain_correction_fixed_flux;
    replicated.insert(replicated.end(), {m.patch_count, m.patch_weight, m.domain_correction,
                                         m.domain_correction_fixed_flux});
  }
  // Several models carry patches (the cluster, the corners, the isolated edges).
  CHECK(applied_models > 1.0);
  // The per-model sums are the totals (the count, the weight, the domain defects, the
  // surface energies of every interface).
  CHECK(maxwell_sum.patch_count ==
        static_cast<double>(cluster_maxwell_response.GetPatchCount()));
  CHECK_THAT(maxwell_sum.patch_weight,
             WithinRel(cluster_maxwell_response.GetPatchWeight(), 1.0e-12));
  CHECK_THAT(maxwell_sum.domain_correction, WithinRel(maxwell.domain_correction, 1.0e-12));
  CHECK_THAT(maxwell_sum.domain_correction_fixed_flux,
             WithinRel(maxwell.domain_correction_fixed_flux, 1.0e-12));
  for (const auto &[interface, energy] : maxwell.fabricated_surface_energy)
  {
    CHECK_THAT(maxwell_sum.fabricated_surface_energy.at(interface),
               WithinRel(energy, 1.0e-12));
    CHECK_THAT(
        maxwell_sum.fabricated_surface_energy_fixed_flux.at(interface),
        WithinRel(maxwell.fabricated_surface_energy_fixed_flux.at(interface), 1.0e-12));
    CHECK_THAT(electrostatic_sum.fabricated_surface_energy.at(interface),
               WithinRel(electrostatic.fabricated_surface_energy.at(interface), 1.0e-12));
  }
  // Replicated on every rank (decision 822: no rank-dependent collective, no rank-local
  // value): the whole entry, the per-interface energies included.
  std::vector<double> minimum = replicated, maximum = replicated;
  Mpi::GlobalMin(static_cast<int>(minimum.size()), minimum.data(), Mpi::World());
  Mpi::GlobalMax(static_cast<int>(maximum.size()), maximum.data(), Mpi::World());
  CHECK(minimum == replicated);
  CHECK(maximum == replicated);
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator Maxwell stage 1 refusals",
                 "[surfaceresponseoperator][3d][maxwell][spatial][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json convex_maxwell_island_config = ConvexMaxwellIslandConfig();
  auto cluster_maxwell_config = convex_maxwell_island_config;
  cluster_maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9, 10};
  cluster_maxwell_config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {
      9, 10};
  cluster_maxwell_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      cap_hat_spatial_cluster_library_3d_path.string();
  IoData cluster_maxwell_iodata(cluster_maxwell_config, false);
  cluster_maxwell_iodata.boundaries.cracked_attributes.insert(9);
  cluster_maxwell_iodata.boundaries.cracked_attributes.insert(10);
  std::vector<std::unique_ptr<Mesh>> cluster_maxwell_meshes;
  cluster_maxwell_meshes.push_back(std::make_unique<Mesh>(MakeOffsetCornerPairMesh()));
  SpaceOperator cluster_maxwell_space(cluster_maxwell_iodata, cluster_maxwell_meshes);
  // U5: what stays refused on the Maxwell path. A hat whose cap plane holds no contour knot
  // (decision 821 (2)); a closed-contour key (ZeroTraceIndices, ContourGroups) on the
  // open-path cluster, refused at the library load before the constructor's own
  // combination check; the corner family's trace basis (M-3: stage 2); SurfaceMortar.
  {
    auto off_plane_config = cluster_maxwell_config;
    off_plane_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
        cap_hat_off_plane_spatial_cluster_library_3d_path.string();
    IoData off_plane_iodata(off_plane_config, false);
    off_plane_iodata.boundaries.cracked_attributes.insert(9);
    off_plane_iodata.boundaries.cracked_attributes.insert(10);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(off_plane_iodata, cluster_maxwell_space),
        Catch::Matchers::ContainsSubstring("has no contour knot in its own cap plane"));
    auto zero_trace_open_paths_config = cluster_maxwell_config;
    zero_trace_open_paths_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
        cap_hat_zero_trace_open_paths_library_3d_path.string();
    IoData zero_trace_open_paths_iodata(zero_trace_open_paths_config, false);
    zero_trace_open_paths_iodata.boundaries.cracked_attributes.insert(9);
    zero_trace_open_paths_iodata.boundaries.cracked_attributes.insert(10);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(zero_trace_open_paths_iodata, cluster_maxwell_space),
        Catch::Matchers::ContainsSubstring(
            "ZeroTraceIndices requires closed response-model contours"));
    auto contour_groups_open_paths_config = cluster_maxwell_config;
    contour_groups_open_paths_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
        cap_hat_contour_groups_open_paths_library_3d_path.string();
    IoData contour_groups_open_paths_iodata(contour_groups_open_paths_config, false);
    contour_groups_open_paths_iodata.boundaries.cracked_attributes.insert(9);
    contour_groups_open_paths_iodata.boundaries.cracked_attributes.insert(10);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(contour_groups_open_paths_iodata, cluster_maxwell_space),
        Catch::Matchers::ContainsSubstring(
            "OpenContourPaths requires a version-2 DifferentConductorGap or edge-cluster "
            "model with ConductorReferences and no ContourGroups"));
    auto mortar_config = cluster_maxwell_config;
    mortar_config["Solver"]["SurfaceResponseCorrection"]["Developer"] = true;
    mortar_config["Solver"]["SurfaceResponseCorrection"]["TraceCoupling"] = "SurfaceMortar";
    IoData mortar_iodata(mortar_config, false);
    mortar_iodata.boundaries.cracked_attributes.insert(9);
    mortar_iodata.boundaries.cracked_attributes.insert(10);
    CHECK_THROWS_WITH(
        SurfaceResponseOperator(mortar_iodata, cluster_maxwell_space),
        Catch::Matchers::ContainsSubstring(
            "Maxwell SurfaceMortar response trace coupling is not implemented"));
  }
#endif
}

namespace
{

// Two aperture perimeters are disconnected edge-graph components even though the metal
// bridge between them is one physical PEC strip (x in [1.25, 1.5] on the plane y = 0.5 of
// a 3 x 1 x 3 box, attribute 9: a 0.25 = 1.25 R SameConductorStrip at R = 0.2). Its
// outward-facing edges must select a strip coupon from local geometry instead of being
// rejected as different conductors (the paired aperture case); the GDS scatter near-match
// case reads the strip against libraries whose strip separation is offset from 0.25.
std::unique_ptr<mfem::ParMesh> MakePairedApertureMesh()
{
  constexpr double extent = 3.0;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(24, 4, 24, mfem::Element::HEXAHEDRON,
                                                  extent, 1.0, extent);
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_plane = true;
    double xmin = extent, xmax = 0.0;
    double zmin = extent, zmax = 0.0;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
      xmin = std::min(xmin, point[0]);
      xmax = std::max(xmax, point[0]);
      zmin = std::min(zmin, point[2]);
      zmax = std::max(zmax, point[2]);
    }
    const bool left_aperture = xmin >= 0.75 - 1.0e-12 && xmax <= 1.25 + 1.0e-12 &&
                               zmin >= 0.5 - 1.0e-12 && zmax <= 2.5 + 1.0e-12;
    const bool right_aperture = xmin >= 1.5 - 1.0e-12 && xmax <= 2.0 + 1.0e-12 &&
                                zmin >= 0.5 - 1.0e-12 && zmax <= 2.5 + 1.0e-12;
    if (on_plane && !left_aperture && !right_aperture)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
  }
  serial.FinalizeTopology();
  serial.Finalize();
  return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
}

// The UnpatchedPair reproducer (OI-PAIR-SEPARATION-MISMATCH; DESIGN-C t6_2 feature 18): the
// paired-aperture sheet on a 48 x 4 x 48 grid (cells 0.0625) with the apertures over z in
// [0.25, 2.75], the left one x in [0.75, 1.25], the right one x in [1.5, 1.9375], and the
// strip's right edge (the x = 1.5 vertex column) sheared by `taper` x (z - 0.25) / 2.5: the
// strip's width grows linearly from 0.25 to 0.25 + taper (R = 0.2; taper 0.08 = 32 mrad: a
// bent pair, consecutive chord pieces stepping ~1 %). The right aperture's far edge (x =
// 1.9375) comes within 2R of the taper edge once the shear exceeds 0.0375 (z > ~1.42): the
// cross-section is the 2-edge strip over the narrow part and a 3-edge ParallelEdgeCluster
// over the wide part, while the pair link carries ONE mean separation (~0.29) into both.
std::unique_ptr<mfem::ParMesh> MakeTaperStripMesh(double taper)
{
  constexpr double extent = 3.0;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(48, 4, 48, mfem::Element::HEXAHEDRON,
                                                  extent, 1.0, extent);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *point = serial.GetVertex(v);
    if (std::abs(point[0] - 1.5) < 1.0e-12)
    {
      point[0] += taper * std::clamp((point[2] - 0.25) / 2.5, 0.0, 1.0);
    }
  }
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_plane = true;
    double xmin = extent, xmax = 0.0;
    double zmin = extent, zmax = 0.0;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
      xmin = std::min(xmin, point[0]);
      xmax = std::max(xmax, point[0]);
      zmin = std::min(zmin, point[2]);
      zmax = std::max(zmax, point[2]);
    }
    const bool left_aperture = xmin >= 0.75 - 1.0e-12 && xmax <= 1.25 + 1.0e-12 &&
                               zmin >= 0.25 - 1.0e-12 && zmax <= 2.75 + 1.0e-12;
    const bool right_aperture = xmin >= 1.5 - 1.0e-12 && xmax <= 1.9375 + 1.0e-12 &&
                                zmin >= 0.25 - 1.0e-12 && zmax <= 2.75 + 1.0e-12;
    if (on_plane && !left_aperture && !right_aperture)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
  }
  serial.FinalizeTopology();
  serial.Finalize();
  return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
}

// A Signature-keyed SameConductorStrip library (the features patch construction case's
// form) written by the root rank: one model per (name, signature) with the isolated
// fixture's matrices (the test is the match, not the coupon physics); Separation follows
// the signature's SeparationOverR.
void WriteSignatureStripLibrary(const fs::path &path, const std::string &name, double R,
                                const std::vector<std::pair<std::string, json>> &models,
                                const fs::path &fabricated_path, const fs::path &thin_path,
                                const fs::path &points_path)
{
  if (Mpi::Root(Mpi::World()))
  {
    json library = {{"Version", 2},
                    {"Name", name},
                    {"MatchingRadius", R},
                    {"CouponDepth", R},
                    {"Models", json::array()}};
    for (const auto &[model_name, signature] : models)
    {
      library["Models"].push_back(
          {{"Name", model_name},
           {"Topology", "SameConductorStrip"},
           {"Signature", signature},
           {"Separation", signature.at("SeparationOverR").get<double>() * R},
           {"SeparationTolerance", 1.0e-8},
           {"Reference", {0.0, 0.0, 0.0}},
           {"FabricatedMatrix", fabricated_path.string()},
           {"ThinMatrix", thin_path.string()},
           {"BasisPoints", points_path.string()}});
    }
    std::ofstream output(path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
}

}  // namespace

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator paired aperture",
                 "[surfaceresponseoperator][3d][maxwell][aperture][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  json convex_maxwell_island_config = ConvexMaxwellIslandConfig();
  mfem::VectorConstantCoefficient field_coefficient = ConstantFieldCoefficient();

  auto strip_aperture_config = convex_maxwell_island_config;
  strip_aperture_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      strip_library_3d_path.string();
  strip_aperture_config["Solver"]["SurfaceResponseCorrection"]["UnmatchedPolicy"] = "Warn";
  strip_aperture_config["Boundaries"]["Postprocessing"]["Dielectric"][0]
                       ["EdgeExcludeAttributes"] = {1, 2, 3, 4, 5, 6};
  IoData strip_aperture_iodata(strip_aperture_config, false);
  strip_aperture_iodata.boundaries.cracked_attributes.insert(9);
  auto strip_geometry_mesh = MakePairedApertureMesh();
  const auto strip_geometry =
      ExtractMetalEdgeGeometry(*strip_geometry_mesh, strip_aperture_iodata.boundaries,
                               JointNoiseExtractionFor(strip_aperture_iodata.boundaries));
  auto strip_segments =
      GetInterfaceMetalEdgeSegmentIndices(strip_geometry, 4, InterfaceDielectric::SA);
  ExcludeMetalEdgeSegmentIndices(*strip_geometry_mesh, strip_geometry, {1, 2, 3, 4, 5, 6},
                                 strip_segments);
  std::set<int> strip_perimeter_components;
  for (const std::size_t segment : strip_segments)
  {
    strip_perimeter_components.insert(strip_geometry.segments[segment].component);
  }
  CHECK(strip_perimeter_components.size() == 2);

  std::vector<std::unique_ptr<Mesh>> strip_aperture_meshes;
  strip_aperture_meshes.push_back(std::make_unique<Mesh>(MakePairedApertureMesh()));
  SpaceOperator strip_aperture_space(strip_aperture_iodata, strip_aperture_meshes);
  SurfaceResponseOperator strip_aperture_response(strip_aperture_iodata,
                                                  strip_aperture_space);
  CHECK(strip_aperture_response.GetPatchCount() > 0);

  auto no_strip_aperture_config = strip_aperture_config;
  no_strip_aperture_config["Solver"]["SurfaceResponseCorrection"]["Library"] =
      concave_library_3d_path.string();
  IoData no_strip_aperture_iodata(no_strip_aperture_config, false);
  no_strip_aperture_iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> no_strip_aperture_meshes;
  no_strip_aperture_meshes.push_back(std::make_unique<Mesh>(MakePairedApertureMesh()));
  SpaceOperator no_strip_aperture_space(no_strip_aperture_iodata, no_strip_aperture_meshes);
  SurfaceResponseOperator no_strip_aperture_response(no_strip_aperture_iodata,
                                                     no_strip_aperture_space);

  GridFunction strip_aperture_field(strip_aperture_space.GetNDSpace(), true);
  strip_aperture_field.Real().ProjectCoefficient(field_coefficient);
  strip_aperture_field.Imag() = 0.0;
  const auto strip_aperture_result =
      strip_aperture_response.GetMaxwellResponse(strip_aperture_field, 0.0);
  GridFunction no_strip_aperture_field(no_strip_aperture_space.GetNDSpace(), true);
  no_strip_aperture_field.Real().ProjectCoefficient(field_coefficient);
  no_strip_aperture_field.Imag() = 0.0;
  const auto no_strip_aperture_result =
      no_strip_aperture_response.GetMaxwellResponse(no_strip_aperture_field, 0.0);
  CHECK(strip_aperture_result.matched_length_fraction >
        no_strip_aperture_result.matched_length_fraction);

#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator GDS scatter near-match",
                 "[surfaceresponseoperator][3d][features][nearmatch][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  // The identification fix round DESIGN section 4 (b) (decision 1075 Q1): a translational
  // pair feature with no model within the signature tolerance (1e-3 R) matches the nearest
  // model of its topology within max(SeparationTolerance, 5e-3 R) of its separation, Status
  // NearMatched with the deviation recorded, placed like an exact match; beyond the band it
  // stays Missing; Exact keeps precedence; Summary.NearMatched is always written. The
  // paired-aperture strip (0.25 = 1.25 R at R = 0.2) against the strip library with the
  // model's separation offset: 3e-3 R (0.0006) inside the band, 7e-3 R (0.0014) outside.
  constexpr double R = 0.2;
  const double tolerance_over_R = kSignatureParameterToleranceOverRadius;
  REQUIRE(kGdsScatterOverRadius == 5.0e-3);
  auto StripModelName = [](double offset_over_R)
  {
    return std::string("same-conductor-strip") + (offset_over_R >= 0.0 ? "+" : "") +
           std::to_string(offset_over_R) + "R";
  };
  // A Signature-keyed strip library from the dry run's own strip feature: one model per
  // offset, its Signature's SeparationOverR / Edges[1].OffsetOverR offset from the
  // feature's.
  auto WriteStripLibrary = [&](const std::string &tag, const json &strip_signature,
                               const std::vector<double> &offsets_over_R)
  {
    const fs::path path = temp.temp_dir / ("fabrication-process-strip-" + tag + ".json");
    const double s0 = strip_signature["SeparationOverR"].get<double>();
    std::vector<std::pair<std::string, json>> models;
    for (const double offset : offsets_over_R)
    {
      json signature = strip_signature;
      signature["SeparationOverR"] = s0 + offset;
      signature["Edges"][1]["OffsetOverR"] = s0 + offset;
      models.emplace_back(StripModelName(offset), signature);
    }
    WriteSignatureStripLibrary(path, "unit-test-process-strip-" + tag, R, models,
                               fabricated_path, thin_path, points_path);
    return path;
  };
  struct Reading
  {
    std::string status;  // the strip features' Match.Status (one value, checked equal)
    std::string model;
    double deviation_over_R = -1.0;
    double band_over_R = -1.0;
    int near_matched_count = -1;
    double near_matched_length = -1.0;
    bool counts_has_near_matched = false;
    std::string requirement_status;
    int strip_patch_rows = 0;
    json strip_signature;
    bool has_taper_mean_keys = false;         // decision 1078 records: absent on a
    bool has_placed_local_deviation = false;  // parallel strip
  };
  auto Read = [&](const std::string &tag, const fs::path &library_path)
  {
    json config = IslandConfig(crack_policy);
    auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction.erase("PatchConstruction");
    correction["Library"] = library_path.string();
    correction["UnmatchedPolicy"] = "Warn";
    config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeExcludeAttributes"] = {
        1, 2, 3, 4, 5, 6};
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    Mesh mesh(MakePairedApertureMesh());
    const fs::path manifest_path =
        temp.temp_dir / ("surface-response-requirements-nearmatch-" + tag + ".json");
    const fs::path patches_path = temp.temp_dir / "surface-response-patches.csv";
    if (Mpi::Root(Mpi::World()))
    {
      fs::remove(patches_path);
    }
    Mpi::Barrier(Mpi::World());
    WriteSurfaceResponseRequirements(iodata, mesh, manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream input(manifest_path);
    REQUIRE(input);
    const json manifest = json::parse(input);
    Reading reading;
    int strips = 0;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] != "SameConductorStrip")
      {
        continue;
      }
      strips++;
      reading.strip_signature = feature["Signature"];
      const std::string status = feature["Match"]["Status"].get<std::string>();
      if (reading.status.empty())
      {
        reading.status = status;
      }
      CHECK(status == reading.status);
      if (feature["Match"].contains("Model"))
      {
        reading.model = feature["Match"]["Model"].get<std::string>();
      }
      if (feature["Match"].contains("NearMatch"))
      {
        CHECK(feature["Match"]["NearMatch"]["Model"] == feature["Match"]["Model"]);
        reading.deviation_over_R =
            feature["Match"]["NearMatch"]["SeparationDeviationOverR"].get<double>();
        reading.band_over_R = feature["Match"]["NearMatch"]["BandOverR"].get<double>();
      }
    }
    REQUIRE(strips > 0);
    REQUIRE(manifest["Summary"].contains("NearMatched"));
    reading.near_matched_count = manifest["Summary"]["NearMatched"]["Count"].get<int>();
    reading.near_matched_length =
        manifest["Summary"]["NearMatched"]["Length"].get<double>();
    reading.counts_has_near_matched = manifest["Summary"]["Counts"].contains("NearMatched");
    reading.has_taper_mean_keys = manifest["Summary"].contains("TaperMeanKeys");
    reading.has_placed_local_deviation =
        manifest["Summary"].contains("PlacedLocalDeviation");
    for (const auto &requirement : manifest["Requirements"])
    {
      if (requirement["Topology"] == "SameConductorStrip")
      {
        reading.requirement_status = requirement["Status"].get<std::string>();
      }
    }
    std::ifstream patches(patches_path);
    REQUIRE(patches);
    std::string line;
    std::getline(patches, line);  // header
    while (std::getline(patches, line))
    {
      reading.strip_patch_rows += line.find("same-conductor-strip") != std::string::npos;
    }
    return reading;
  };

  // The dry run against the parametric strip library reads the strip's own signature (its
  // models map three interface types, the sheet's features carry SA only: Missing).
  const auto base = Read("base", strip_library_3d_path);
  REQUIRE(base.strip_signature.is_object());
  REQUIRE(base.near_matched_count == 0);
  const json strip_signature = base.strip_signature;
  const auto exact = Read("exact", WriteStripLibrary("exact", strip_signature, {0.0}));
  CHECK(exact.status == "Matched");
  CHECK_FALSE(exact.has_taper_mean_keys);
  CHECK_FALSE(exact.has_placed_local_deviation);
  CHECK(exact.requirement_status == "Exact");
  CHECK(exact.near_matched_count == 0);
  CHECK(exact.near_matched_length == 0.0);
  CHECK_FALSE(exact.counts_has_near_matched);
  CHECK(exact.strip_patch_rows > 0);

  SECTION("3e-3 R inside the band: NearMatched, placed, the deviation recorded")
  {
    const auto near = Read("near", WriteStripLibrary("near", strip_signature, {3.0e-3}));
    CHECK(near.status == "NearMatched");
    CHECK(near.requirement_status == "NearMatched");
    CHECK(near.model == StripModelName(3.0e-3));
    // The deviation is read on the signature grid (1e-6 R quanta of SeparationOverR).
    CHECK_THAT(near.deviation_over_R, WithinAbs(3.0e-3, 5.0e-6));
    CHECK(near.deviation_over_R > tolerance_over_R);
    CHECK_THAT(near.band_over_R, WithinAbs(kGdsScatterOverRadius, 1.0e-12));
    CHECK(near.near_matched_count > 0);
    CHECK(near.near_matched_length > 0.0);
    CHECK(near.counts_has_near_matched);
    CHECK(near.strip_patch_rows == exact.strip_patch_rows);
  }
  SECTION("7e-3 R outside the band: Missing, the empty Summary leaf")
  {
    const auto far = Read("far", WriteStripLibrary("far", strip_signature, {7.0e-3}));
    CHECK(far.status == "Missing");
    CHECK(far.requirement_status == "Missing");
    CHECK(far.near_matched_count == 0);
    CHECK_FALSE(far.counts_has_near_matched);
    CHECK(far.strip_patch_rows == 0);
  }
  SECTION("two models in the band: the nearer one")
  {
    const auto nearer =
        Read("nearer", WriteStripLibrary("nearer", strip_signature, {3.0e-3, -2.0e-3}));
    CHECK(nearer.status == "NearMatched");
    CHECK(nearer.model == StripModelName(-2.0e-3));
    CHECK_THAT(nearer.deviation_over_R, WithinAbs(2.0e-3, 5.0e-6));
  }
  SECTION("Exact keeps precedence over a model in the band")
  {
    const auto both =
        Read("both", WriteStripLibrary("both", strip_signature, {3.0e-3, 0.0}));
    CHECK(both.status == "Matched");
    CHECK(both.requirement_status == "Exact");
    CHECK(both.model == StripModelName(0.0));
    CHECK(both.near_matched_count == 0);
  }
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator geometric near-match PEC",
                 "[surfaceresponseoperator][3d][features][nearmatch][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  // U-NEARMATCH-PEC (DESIGN A.10 G-3; A.5 (b) / decision 1079 Q4): a Missing
  // ParallelEdgeCluster key matches a library model with the same EdgeCount / GapSide
  // pattern / Conductor labels / Interfaces / Law whose every OffsetOverR lies within
  // kGeometricNearMatchClaimsOverRadius (1e-2 R); at 1.1e-2 R (the design's named point,
  // A.10 G-3) it stays Missing; Exact keeps
  // precedence; Summary.GeometricNearMatched counts it; Library.GeometricNearPairs lists
  // the library's in-band pairs. The CPW of cpw3d-surface-nc (edges at 0 / 12 / 32 / 44 um,
  // R = 11) against the parallel-cluster library with the 4-edge model's offsets shifted.
  constexpr double R = 11.0;
  json config = Cpw3dLegacyConfig(crack_policy);
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction.erase("PatchConstruction");
  correction["UnmatchedPolicy"] = "Warn";
  for (auto &interface : config["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    interface["EdgeDistances"] = {0.2, 2.0, 11.0};
  }
  auto WriteShiftedLibrary = [&](const std::string &tag, const json &cluster_signature,
                                 const std::vector<double> &shifts)
  {
    // shifts: one Signature-keyed 4-edge model per entry (the dry run's own cluster
    // signature, as the features patch construction case keys its library; the parametric
    // fixture model maps interfaces the sheet's features do not carry), its non-zero
    // OffsetOverR and Edges offsets shifted by shift (R).
    const fs::path path = temp.temp_dir / ("fabrication-process-pec-" + tag + ".json");
    if (Mpi::Root(Mpi::World()))
    {
      std::ifstream input(parallel_cluster_library_3d_path);
      REQUIRE(input);
      json library = json::parse(input);
      library["Name"] = "unit-test-process-pec-" + tag;
      json cluster;
      for (const auto &model : library["Models"])
      {
        if (model["Name"] == "cpw-four-edge-cluster")
        {
          cluster = model;
        }
      }
      REQUIRE(!cluster.is_null());
      library["Models"].erase(
          std::remove_if(library["Models"].begin(), library["Models"].end(),
                         [](const json &model)
                         { return model["Topology"] == "ParallelEdgeCluster"; }),
          library["Models"].end());
      for (const double shift : shifts)
      {
        json model = cluster;
        model["Name"] = std::string("cpw-four-edge-cluster") + (shift >= 0.0 ? "+" : "") +
                        std::to_string(shift) + "R";
        for (auto &edge : model["Edges"])
        {
          if (edge["Offset"].get<double>() > 0.0)
          {
            edge["Offset"] = edge["Offset"].get<double>() + shift * R;
          }
        }
        json signature = cluster_signature;
        for (auto &edge : signature["Edges"])
        {
          if (edge["OffsetOverR"].get<double>() > 0.0)
          {
            edge["OffsetOverR"] = edge["OffsetOverR"].get<double>() + shift;
          }
        }
        model["Signature"] = signature;
        // One conductor reference per canonical conductor of the feature's own signature
        // (the first edge of each), the fixture's Edges relabelled accordingly. The
        // reference sits at the MODEL's own exact Edges[k].Offset (decision 1093): the
        // signature's OffsetOverR is quantised to 1e-6 R, and a reference built from it
        // (12 / 11 -> 1.090909 x 11 = 11.999999) lands 1e-6 R inside the gap of the exact
        // cross-section, which the ReferenceInGap rule (idfix R0-a, decision 1082 Q1:
        // inclusive on an edge, no tolerance) rejects as a library defect - as the
        // generators write the references from the same exact numbers as the Edges.
        json references = json::array();
        std::vector<int> conductors;
        for (std::size_t k = 0; k < signature["Edges"].size(); k++)
        {
          const int conductor = signature["Edges"][k]["Conductor"].get<int>();
          if (std::find(conductors.begin(), conductors.end(), conductor) ==
              conductors.end())
          {
            conductors.push_back(conductor);
            references.push_back({model["Edges"][k]["Offset"].get<double>(), 0.0, 0.0});
          }
          model["Edges"][k]["Conductor"] = conductor;
        }
        model["ConductorReferences"] = references;
        if (conductors.size() != 2)
        {
          model.erase("OpenContourPaths");
        }
        library["Models"].push_back(model);
      }
      std::ofstream output(path);
      output << library.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
    return path;
  };
  struct Reading
  {
    std::string status, model;
    double deviation_over_R = -1.0;
    int geometric_count = -1;
    json near_pairs;
    int cluster_patch_rows = 0;
    json cluster_signature;
  };
  auto Read = [&](const std::string &tag, const fs::path &library_path)
  {
    json run_config = config;
    run_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        library_path.string();
    IoData iodata(run_config, false);
    auto mesh = mesh::ReadMesh(iodata, Mpi::World());
    Mesh device(std::move(mesh));
    const fs::path manifest_path =
        temp.temp_dir / ("surface-response-requirements-pec-" + tag + ".json");
    const fs::path patches_path = temp.temp_dir / "surface-response-patches.csv";
    if (Mpi::Root(Mpi::World()))
    {
      fs::remove(patches_path);
    }
    Mpi::Barrier(Mpi::World());
    WriteSurfaceResponseRequirements(iodata, device, manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream input(manifest_path);
    REQUIRE(input);
    const json manifest = json::parse(input);
    Reading reading;
    int clusters = 0;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] != "ParallelEdgeCluster")
      {
        continue;
      }
      clusters++;
      reading.status = feature["Match"]["Status"].get<std::string>();
      reading.model = feature["Match"].value("Model", std::string());
      reading.cluster_signature = feature["Signature"];
      if (feature["Match"].contains("GeometricNearMatch"))
      {
        reading.deviation_over_R =
            feature["Match"]["GeometricNearMatch"]["MaxOffsetDeviationOverR"].get<double>();
      }
    }
    REQUIRE(clusters > 0);
    REQUIRE(manifest["Summary"].contains("GeometricNearMatched"));
    reading.geometric_count =
        manifest["Summary"]["GeometricNearMatched"]["Count"].get<int>();
    reading.near_pairs = manifest["Library"]["GeometricNearPairs"];
    std::ifstream patches(patches_path);
    REQUIRE(patches);
    std::string line;
    std::getline(patches, line);
    while (std::getline(patches, line))
    {
      reading.cluster_patch_rows += line.find("cpw-four-edge-cluster") != std::string::npos;
    }
    return reading;
  };
  // The dry run against the parametric library reads the CPW cluster's own signature.
  const auto base = Read("base", parallel_cluster_library_3d_path);
  REQUIRE(base.cluster_signature.is_object());
  const json cluster_signature = base.cluster_signature;
  const auto exact = Read("exact", WriteShiftedLibrary("exact", cluster_signature, {0.0}));
  CHECK(exact.status == "Matched");
  CHECK(exact.geometric_count == 0);
  CHECK(exact.near_pairs.empty());
  CHECK(exact.cluster_patch_rows > 0);
  SECTION("5e-3 R on every offset: GeometricNearMatched, placed")
  {
    const auto near =
        Read("near", WriteShiftedLibrary("near", cluster_signature, {5.0e-3}));
    CHECK(near.status == "GeometricNearMatched");
    CHECK(near.model == "cpw-four-edge-cluster+" + std::to_string(5.0e-3) + "R");
    CHECK_THAT(near.deviation_over_R, WithinAbs(5.0e-3, 5.0e-6));
    CHECK(near.geometric_count > 0);
    CHECK(near.cluster_patch_rows == exact.cluster_patch_rows);
  }
  SECTION("1.1e-2 R: Missing")
  {
    const auto far = Read("far", WriteShiftedLibrary("far", cluster_signature, {1.1e-2}));
    CHECK(far.status == "Missing");
    CHECK(far.geometric_count == 0);
    CHECK(far.cluster_patch_rows == 0);
  }
  SECTION("Exact precedence and the library's in-band pair listed")
  {
    const auto both =
        Read("both", WriteShiftedLibrary("both", cluster_signature, {5.0e-3, 0.0}));
    CHECK(both.status == "Matched");
    CHECK(both.model == "cpw-four-edge-cluster+" + std::to_string(0.0) + "R");
    CHECK(both.geometric_count == 0);
    REQUIRE(both.near_pairs.size() == 1);
    CHECK(both.near_pairs[0]["Class"] == "ParallelEdgeCluster");
    CHECK_THAT(both.near_pairs[0]["MaxOffsetDeviationOverR"].get<double>(),
               WithinAbs(5.0e-3, 5.0e-6));
  }
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator knife-edge census flag",
                 "[surfaceresponseoperator][3d][features][census][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  // 9 (i) (DESIGN section 9 (b) (i); decision 1081): the preflight writes the knife-edge
  // census by default (Identification.KnifeEdgeCensus an object); the config's
  // ResponseCorrection.KnifeEdgeCensus overrides it (false: null; true: the object). A
  // solve run (no requirements manifest) reads OFF by default: the census is a preflight
  // diagnostic, verified byte-identical on the chain's Maxwell / transmon records.
  auto Census = [&](const std::string &tag, std::optional<bool> flag)
  {
    json config = Cpw3dLegacyConfig(crack_policy);
    auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction.erase("PatchConstruction");
    correction["UnmatchedPolicy"] = "Warn";
    correction["Library"] = parallel_cluster_library_3d_path.string();
    if (flag)
    {
      correction["KnifeEdgeCensus"] = *flag;
    }
    for (auto &interface : config["Boundaries"]["Postprocessing"]["Dielectric"])
    {
      interface["EdgeDistances"] = {0.2, 2.0, 11.0};
    }
    IoData iodata(config, false);
    auto mesh = mesh::ReadMesh(iodata, Mpi::World());
    Mesh device(std::move(mesh));
    const fs::path manifest_path =
        temp.temp_dir / ("surface-response-requirements-census-" + tag + ".json");
    WriteSurfaceResponseRequirements(iodata, device, manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream input(manifest_path);
    REQUIRE(input);
    const json manifest = json::parse(input);
    REQUIRE(manifest["Identification"].contains("KnifeEdgeCensus"));
    return manifest["Identification"]["KnifeEdgeCensus"];
  };
  const json by_default = Census("default", std::nullopt);
  CHECK(by_default.is_object());
  CHECK(by_default.contains("ClusterComposition"));
  CHECK(Census("off", false).is_null());
  CHECK(Census("on", true).is_object());
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator knife-edge census on helper ranks",
                 "[surfaceresponseoperator][3d][features][census][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // Lane v1prefast C2: the preflight's cluster-composition band of the rounded islands'
  // spatial cluster is the same on every rank count (one rank computes its two passes
  // itself; on two ranks rank 1 computes both; on more, ranks 1 and 2 one each).
  json config = HighOrderSpatialConfig(test::CrackPolicy::Legacy);
  auto spatial_mesh = MakeIslandMesh(true, false, false, true);
  const auto path = temp.temp_dir / "surface-response-requirements-census-helpers.json";
  {
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    iodata.boundaries.cracked_attributes.insert(10);
    WriteSurfaceResponseRequirements(iodata, *spatial_mesh, path.string());
  }
  std::ifstream input(path);
  REQUIRE(input);
  const json band =
      json::parse(input)["Identification"]["KnifeEdgeCensus"]["ClusterComposition"];
  // The one cluster keeps its composition at both radii: a pass read wrongly (no records,
  // or another cluster's) would count it changed.
  CHECK(band["Clusters"].get<int>() == 1);
  CHECK(band["ClustersBelow"].get<int>() == 0);
  CHECK(band["ClustersAbove"].get<int>() == 0);
  CHECK(band["Below"].get<double>() == 0.0);
  CHECK(band["Above"].get<double>() == 0.0);
  // Its review MINOR-3 (done by lane v1verdict1): a helper's failure stops the root with
  // the helper's own text verbatim, the text a one-rank run stops with.
  const std::string text = "Verification failed: (x) is false:\n --> a helper's own text\n";
  CHECK_THROWS_WITH(RaiseKnifeEdgeCensusFailure(text), Catch::Matchers::Equals(text));
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles, "SurfaceResponseOperator unpatched pair",
                 "[surfaceresponseoperator][3d][features][unpatchedpair][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // UnpatchedPair (identification fix round DESIGN section 4 I-5 as ruled by decision 1075
  // Q3): a matched translational pair whose two sides do not face each other at the
  // signature's separation (the placement's PairPatchSeparationTolerance test) is recorded
  // (Features[].Match.Status Unpatched + Reason; Diagnostics.UnpatchedPairs;
  // Summary.UnpatchedPairs), never patched, never dropped silently. The reproducer of the
  // mechanism (OI-PAIR-SEPARATION-MISMATCH; DESIGN-C t6_2 feature 18): MakeTaperStripMesh —
  // the pair link's single mean separation keys the narrow 2-edge part of the taper, whose
  // sides lie > 10 % below it. Pass 1 (the 0.25 strip library): the taper pair is Missing
  // and its key is read; pass 2 (a Signature-keyed model at that key): matched, then
  // refused by the placement and recorded.
  constexpr double R = 0.2;
  constexpr double taper = 0.08;
  auto Preflight = [&](const std::string &tag, const fs::path &library_path)
  {
    json config = IslandConfig();
    auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction.erase("PatchConstruction");
    correction["Library"] = library_path.string();
    correction["UnmatchedPolicy"] = "Warn";
    config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeExcludeAttributes"] = {
        1, 2, 3, 4, 5, 6};
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    Mesh mesh(MakeTaperStripMesh(taper));
    const fs::path manifest_path =
        temp.temp_dir / ("surface-response-requirements-unpatched-" + tag + ".json");
    const fs::path patches_path = temp.temp_dir / "surface-response-patches.csv";
    if (Mpi::Root(Mpi::World()))
    {
      fs::remove(patches_path);
    }
    Mpi::Barrier(Mpi::World());
    WriteSurfaceResponseRequirements(iodata, mesh, manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream input(manifest_path);
    REQUIRE(input);
    json manifest = json::parse(input);
    int strip_patch_rows = 0;
    {
      std::ifstream patches(patches_path);
      REQUIRE(patches);
      std::string line;
      std::getline(patches, line);
      while (std::getline(patches, line))
      {
        strip_patch_rows += line.find("same-conductor-strip") != std::string::npos;
      }
    }
    manifest["_StripPatchRows"] = strip_patch_rows;
    return manifest;
  };
  // Pass 1: the taper strip against the 0.25 strip library.
  const json first = Preflight("missing", strip_library_3d_path);
  std::optional<double> separation_over_R;
  json taper_signature;
  int taper_strips = 0;
  for (const auto &feature : first["Identification"]["Features"])
  {
    if (feature["Type"] != "SameConductorStrip")
    {
      continue;
    }
    const double s = feature["Signature"]["SeparationOverR"].get<double>();
    if (s > 1.3)  // the taper's mean key (an exact 1.25 R strip would read 1.25)
    {
      taper_strips++;
      separation_over_R = s;
      taper_signature = feature["Signature"];
      CHECK(feature["Match"]["Status"] == "Missing");
    }
  }
  for (const auto &feature : first["Identification"]["Features"])
  {
    UNSCOPED_INFO("feature " << feature["Id"] << " " << feature["Type"] << " length "
                             << feature["Length"] << " separation "
                             << feature["Signature"].value("SeparationOverR", -1.0)
                             << " edges "
                             << (feature["Signature"].contains("Edges")
                                     ? feature["Signature"]["Edges"].size()
                                     : 0));
  }
  REQUIRE(separation_over_R.has_value());
  INFO("taper strip key SeparationOverR " << *separation_over_R);
  // The link's mean over the whole taper (1.25 -> 1.65 R: ~1.45 R), not the 2-edge part's.
  CHECK(*separation_over_R > 1.35);
  CHECK(*separation_over_R < 1.55);
  CHECK_FALSE(first["Identification"]["Diagnostics"].contains("UnpatchedPairs"));
  CHECK_FALSE(first["Summary"].contains("UnpatchedPairs"));
  // Pass 2: a Signature-keyed strip model at the taper's key (its own signature).
  const fs::path taper_library_path =
      temp.temp_dir / "fabrication-process-strip-taper.json";
  WriteSignatureStripLibrary(taper_library_path, "unit-test-process-strip-taper", R,
                             {{"same-conductor-strip-taper-mean", taper_signature}},
                             fabricated_path, thin_path, points_path);
  const json second = Preflight("recorded", taper_library_path);
  int unpatched_features = 0;
  for (const auto &feature : second["Identification"]["Features"])
  {
    if (feature["Type"] != "SameConductorStrip" ||
        feature["Signature"]["SeparationOverR"].get<double>() <= 1.3)
    {
      continue;
    }
    CHECK(feature["Match"]["Status"] == "Unpatched");
    CHECK(feature["Match"]["Model"] == "same-conductor-strip-taper-mean");
    CHECK_THAT(feature["Match"]["Reason"].get<std::string>(),
               Catch::Matchers::ContainsSubstring("UnpatchedPair"));
    unpatched_features++;
  }
  CHECK(unpatched_features == taper_strips);
  REQUIRE(second["Identification"]["Diagnostics"].contains("UnpatchedPairs"));
  const auto &record = second["Identification"]["Diagnostics"]["UnpatchedPairs"];
  CHECK(record["Count"].get<int>() == taper_strips);
  CHECK(record["Length"].get<double>() > 0.0);
  for (const auto &entry : record["Features"])
  {
    CHECK(entry["Type"] == "SameConductorStrip");
    CHECK_THAT(entry["SeparationOverR"].get<double>(),
               WithinAbs(*separation_over_R, 1.0e-9));
    // The sampled side-to-side mean reads the 2-edge part's own geometry (1.25 -> ~1.44
    // R), below the key; the narrow end deviates from the key by > the 10 % tolerance.
    CHECK(entry["GeometricSeparationOverR"].get<double>() < *separation_over_R);
    CHECK(entry["GeometricSeparationOverR"].get<double>() > 1.2);
    CHECK(entry["MaxDeviationRelative"].get<double>() > 0.10);
  }
  CHECK(second["Summary"]["UnpatchedPairs"]["Count"].get<int>() == taper_strips);
  CHECK_THAT(second["Summary"]["UnpatchedPairs"]["Length"].get<double>(),
             WithinAbs(record["Length"].get<double>(), 1.0e-12));
  CHECK(second["_StripPatchRows"].get<int>() == 0);
  // OI-TAPER-MEAN-KEY (decision 1078, record-only): the taper pair and the 3-edge cluster
  // composed from the taper link are recorded as keyed at the mean, in both passes.
  for (const json *manifest : {&first, &second})
  {
    REQUIRE((*manifest)["Identification"]["Diagnostics"].contains("TaperMeanKeys"));
    const auto &keys = (*manifest)["Identification"]["Diagnostics"]["TaperMeanKeys"];
    CHECK(keys["Count"].get<int>() >= 1);
    CHECK(keys["Length"].get<double>() > 0.0);
    CHECK((*manifest)["Summary"]["TaperMeanKeys"]["Count"] == keys["Count"]);
    bool strip_keyed = false;
    for (const auto &feature : (*manifest)["Identification"]["Features"])
    {
      if (feature["Type"] == "SameConductorStrip" &&
          feature["Signature"]["SeparationOverR"].get<double>() > 1.3)
      {
        strip_keyed = feature.contains("TaperMeanKey");
        if (strip_keyed)
        {
          const auto &link = feature["TaperMeanKey"]["Links"][0];
          CHECK(link["MinOverR"].get<double>() < 1.3);
          CHECK(link["MaxOverR"].get<double>() > 1.55);
          CHECK_THAT(link["MeanOverR"].get<double>(),
                     WithinAbs(*separation_over_R, 2.0e-3));
        }
      }
    }
    CHECK(strip_keyed);
  }
#endif
}

// R-9 (fix round P2; USER decision 1230 Q3 / supervisor 1260; DESIGN-v3 s2 2C (a)) + 2B:
// the refused straight pair of the UnpatchedPair reproducer above is placed CELL BY CELL at
// its local separation. With the taper-mean model alone (SeparationTolerance 1e-8; the GDS
// scatter band 0.005 R) no cell of the 2-edge part (1.25 -> ~1.44 R) finds a model at its
// local separation: every cell stays unpatched, the UnpatchedPairs record is the whole pair
// flagged as the remainder of the local placement, the Status stays Unpatched. With strip
// nodes at 1.2 / 1.4 / 1.6 R beside it every cell is placed by the bracket interpolation
// (two weighted patches of one interpolation group), the pair leaves UnpatchedPairs, its
// Status is the key's (Matched) and the record names the nodes with the side length each
// covers. 2B: the operator exports the unplaced cells as `unpatched` raw-partition portions
// (by feature Id) whose length is the UnpatchedPairs remainder; the geometry cache (version
// 24) carries them as a required leaf.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator R-9 refused pair placed at the local separation "
                 "and the 2B unpatched portions",
                 "[surfaceresponseoperator][3d][features][unpatchedpair][r9][Serial]"
                 "[Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  constexpr double R = 0.2;
  constexpr double taper = 0.08;
  auto Config = [&](const fs::path &library_path)
  {
    json config = IslandConfig();
    auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction.erase("PatchConstruction");
    correction["Library"] = library_path.string();
    correction["UnmatchedPolicy"] = "Warn";
    correction["PatchEnergy"] = true;
    config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeExcludeAttributes"] = {
        1, 2, 3, 4, 5, 6};
    return config;
  };
  auto Preflight = [&](const std::string &tag, const fs::path &library_path)
  {
    IoData iodata(Config(library_path), false);
    iodata.boundaries.cracked_attributes.insert(9);
    Mesh mesh(MakeTaperStripMesh(taper));
    const fs::path manifest_path =
        temp.temp_dir / ("surface-response-requirements-r9-" + tag + ".json");
    const fs::path patches_path = temp.temp_dir / "surface-response-patches.csv";
    if (Mpi::Root(Mpi::World()))
    {
      fs::remove(patches_path);
    }
    Mpi::Barrier(Mpi::World());
    WriteSurfaceResponseRequirements(iodata, mesh, manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream input(manifest_path);
    REQUIRE(input);
    json manifest = json::parse(input);
    std::map<std::string, int> rows_by_model = {{"same-conductor-strip-taper-mean", 0},
                                                {"same-conductor-strip-node-1.2", 0},
                                                {"same-conductor-strip-node-1.4", 0},
                                                {"same-conductor-strip-node-1.6", 0}};
    {
      std::ifstream patches(patches_path);
      REQUIRE(patches);
      std::string line;
      std::getline(patches, line);
      while (std::getline(patches, line))
      {
        for (auto &[name, rows] : rows_by_model)
        {
          rows += line.find(name + ",") != std::string::npos;
        }
      }
    }
    return std::make_pair(manifest, rows_by_model);
  };
  // Pass 1: the taper strip's key (as in the UnpatchedPair reproducer) and an isolated
  // edge's key (a model for it is kept in every library below so that the run places
  // something beside the refused pair and is no raw fallback).
  const auto [first, first_rows] = Preflight("missing", strip_library_3d_path);
  json taper_signature, edge_signature;
  int taper_strips = 0;
  for (const auto &feature : first["Identification"]["Features"])
  {
    if (feature["Type"] == "SameConductorStrip" &&
        feature["Signature"]["SeparationOverR"].get<double>() > 1.3)
    {
      taper_strips++;
      taper_signature = feature["Signature"];
    }
    else if (feature["Type"] == "IsolatedEdge" && edge_signature.is_null())
    {
      edge_signature = feature["Signature"];
    }
  }
  REQUIRE(taper_strips >= 1);
  REQUIRE_FALSE(edge_signature.is_null());
  // A Signature-keyed library of strip models (WriteSignatureStripLibrary's form) plus the
  // isolated-edge model.
  auto WriteLibrary = [&](const fs::path &path, const std::string &name,
                          const std::vector<std::pair<std::string, json>> &strips)
  {
    if (Mpi::Root(Mpi::World()))
    {
      json library = {{"Version", 2},
                      {"Name", name},
                      {"MatchingRadius", R},
                      {"CouponDepth", R},
                      {"Models", json::array()}};
      for (const auto &[model_name, signature] : strips)
      {
        library["Models"].push_back(
            {{"Name", model_name},
             {"Topology", "SameConductorStrip"},
             {"Signature", signature},
             {"Separation", signature.at("SeparationOverR").get<double>() * R},
             {"SeparationTolerance", 1.0e-8},
             {"Reference", {0.0, 0.0, 0.0}},
             {"FabricatedMatrix", fabricated_path.string()},
             {"ThinMatrix", thin_path.string()},
             {"BasisPoints", points_path.string()}});
      }
      library["Models"].push_back({{"Name", "isolated-edge-keyed"},
                                   {"Topology", "IsolatedEdge"},
                                   {"Signature", edge_signature},
                                   {"Reference", {0.0, 0.0, 0.0}},
                                   {"FabricatedMatrix", fabricated_path.string()},
                                   {"ThinMatrix", thin_path.string()},
                                   {"BasisPoints", points_path.string()}});
      std::ofstream output(path);
      output << library.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
  };
  auto IsTaperStrip = [](const json &feature)
  {
    return feature["Type"] == "SameConductorStrip" &&
           feature["Signature"]["SeparationOverR"].get<double>() > 1.3;
  };
  auto Node = [&](double separation_over_R)
  {
    json signature = taper_signature;
    signature["SeparationOverR"] = separation_over_R;
    return signature;
  };

  // Pass A: the taper-mean model (and the isolated-edge model): no cell of the taper finds
  // a model at its local separation (the 2-edge part's cells lie below the mean key).
  const fs::path mean_library = temp.temp_dir / "fabrication-process-strip-r9-mean.json";
  WriteLibrary(mean_library, "unit-test-process-strip-r9-mean",
               {{"same-conductor-strip-taper-mean", taper_signature}});
  const auto [alone, alone_rows] = Preflight("alone", mean_library);
  REQUIRE(alone["Identification"]["Diagnostics"].contains("PlacedByLocalSeparation"));
  const auto &alone_record =
      alone["Identification"]["Diagnostics"]["PlacedByLocalSeparation"];
  CHECK(alone_record["Count"].get<int>() == taper_strips);
  CHECK(alone_record["PlacedLength"].get<double>() == 0.0);
  CHECK(alone_record["UnplacedLength"].get<double>() > 0.0);
  CHECK(alone_record["ToleranceRelative"].get<double>() == 0.10);
  for (const auto &entry : alone_record["Features"])
  {
    CHECK(entry["Type"] == "SameConductorStrip");
    CHECK(entry["KeyedModel"] == "same-conductor-strip-taper-mean");
    CHECK(entry["Cells"].get<int>() > 0);
    CHECK(entry["PlacedCells"].get<int>() == 0);
    CHECK(entry["InterpolatedCells"].get<int>() == 0);
    CHECK(entry["Models"].empty());
    // The 2-edge part's local separations (1.25 -> ~1.44 R), below the key.
    CHECK(entry["MinSeparationOverR"].get<double>() > 1.2);
    CHECK(entry["MaxSeparationOverR"].get<double>() < 1.5);
    CHECK(entry["UnsplitTurn"].get<double>() >= 0.0);
  }
  REQUIRE(alone["Identification"]["Diagnostics"].contains("UnpatchedPairs"));
  const auto &alone_unpatched = alone["Identification"]["Diagnostics"]["UnpatchedPairs"];
  CHECK(alone_unpatched["Count"].get<int>() == taper_strips);
  CHECK_THAT(alone_unpatched["Length"].get<double>(),
             WithinRel(alone_record["UnplacedLength"].get<double>(), 1.0e-9));
  for (const auto &entry : alone_unpatched["Features"])
  {
    CHECK(entry.value("PlacedByLocalSeparation", false));
  }
  CHECK(alone["Summary"]["PlacedByLocalSeparation"]["Count"].get<int>() == taper_strips);
  CHECK(alone["Summary"]["UnpatchedPairs"]["Count"].get<int>() == taper_strips);
  for (const auto &feature : alone["Identification"]["Features"])
  {
    if (!IsTaperStrip(feature))
    {
      continue;
    }
    CHECK(feature["Match"]["Status"] == "Unpatched");
    CHECK_THAT(feature["Match"]["Reason"].get<std::string>(),
               ContainsSubstring("PlacedByLocalSeparation"));
    REQUIRE(feature["Match"].contains("PlacedByLocalSeparation"));
    CHECK(feature["Match"]["PlacedByLocalSeparation"]["PlacedCells"].get<int>() == 0);
  }
  CHECK(alone_rows.at("same-conductor-strip-taper-mean") == 0);

  // Pass B: strip nodes at 1.2 / 1.4 / 1.6 R beside the keyed model: every cell is placed
  // by the bracket interpolation.
  const fs::path nodes_library = temp.temp_dir / "fabrication-process-strip-r9-nodes.json";
  WriteLibrary(nodes_library, "unit-test-process-strip-r9-nodes",
               {{"same-conductor-strip-taper-mean", taper_signature},
                {"same-conductor-strip-node-1.2", Node(1.2)},
                {"same-conductor-strip-node-1.4", Node(1.4)},
                {"same-conductor-strip-node-1.6", Node(1.6)}});
  const auto [nodes, nodes_rows] = Preflight("nodes", nodes_library);
  REQUIRE(nodes["Identification"]["Diagnostics"].contains("PlacedByLocalSeparation"));
  const auto &nodes_record =
      nodes["Identification"]["Diagnostics"]["PlacedByLocalSeparation"];
  CHECK(nodes_record["Count"].get<int>() == taper_strips);
  CHECK(nodes_record["UnplacedLength"].get<double>() == 0.0);
  CHECK(nodes_record["PlacedLength"].get<double>() > 0.0);
  CHECK_THAT(nodes_record["PlacedLength"].get<double>(),
             WithinRel(alone_record["UnplacedLength"].get<double>(), 1.0e-9));
  for (const auto &entry : nodes_record["Features"])
  {
    CHECK(entry["PlacedCells"] == entry["Cells"]);
    CHECK(entry["InterpolatedCells"] == entry["Cells"]);
    CHECK(entry["NearMatchedCells"].get<int>() == 0);
    CHECK(entry["UnusableModels"].get<int>() == 0);
    double covered = 0.0;
    std::set<std::string> names;
    for (const auto &model : entry["Models"])
    {
      names.insert(model["Name"].get<std::string>());
      covered += model["Length"].get<double>();
    }
    // The interpolation weights sum to one per cell: the models' lengths sum to the placed
    // side length; the brackets are the nearest nodes by span (1.2 / 1.4 for the cells
    // below 1.4 R, 1.4 / the ~1.45 mean key above), never the 1.6 node (beyond every cell
    // of the 2-edge part).
    CHECK_THAT(covered, WithinRel(entry["PlacedLength"].get<double>(), 1.0e-9));
    CHECK(names.count("same-conductor-strip-node-1.2") == 1);
    CHECK(names.count("same-conductor-strip-node-1.4") == 1);
    CHECK(names.count("same-conductor-strip-node-1.6") == 0);
  }
  CHECK_FALSE(nodes["Identification"]["Diagnostics"].contains("UnpatchedPairs"));
  CHECK_FALSE(nodes["Summary"].contains("UnpatchedPairs"));
  for (const auto &feature : nodes["Identification"]["Features"])
  {
    if (!IsTaperStrip(feature))
    {
      continue;
    }
    CHECK(feature["Match"]["Status"] == "Matched");
    CHECK(feature["Match"]["Model"] == "same-conductor-strip-taper-mean");
    CHECK_FALSE(feature["Match"].contains("Reason"));
    REQUIRE(feature["Match"].contains("PlacedByLocalSeparation"));
    CHECK(feature["Match"]["PlacedByLocalSeparation"]["PlacedCells"].get<int>() > 0);
  }
  CHECK(nodes_rows.at("same-conductor-strip-node-1.2") > 0);
  CHECK(nodes_rows.at("same-conductor-strip-node-1.4") > 0);
  CHECK(nodes_rows.at("same-conductor-strip-node-1.6") == 0);
  // Two co-located patches per interpolated cell: the strip rows come in pairs.
  CHECK((nodes_rows.at("same-conductor-strip-node-1.2") +
         nodes_rows.at("same-conductor-strip-node-1.4") +
         nodes_rows.at("same-conductor-strip-taper-mean")) %
            2 ==
        0);

  // 2B on the operator: the unplaced cells are `unpatched` raw-partition portions (pass A:
  // the run is a recorded NoMatchedFeature raw fallback, which writes no cache), none when
  // every cell is placed (pass B, whose cache carries the required empty leaf; version 25).
  auto Operator = [&](const fs::path &library_path, const fs::path &cache_path)
  {
    IoData iodata(Config(library_path), false);
    iodata.boundaries.cracked_attributes.insert(9);
    std::vector<std::unique_ptr<Mesh>> meshes;
    meshes.push_back(std::make_unique<Mesh>(MakeTaperStripMesh(taper)));
    LaplaceOperator laplace(iodata, meshes);
    std::optional<test::GeometryCacheEnvGuard> cache_env;
    if (!cache_path.empty())
    {
      cache_env.emplace(cache_path.string(), true);
    }
    SurfaceResponseOperator response(iodata, laplace);
    double unpatched_length = 0.0;
    int unpatched_portions = 0;
    std::set<int> unpatched_features;
    for (const auto &portion : response.GetModelRawClaimPortions().portions.Expand())
    {
      if (portion.type == "unpatched")
      {
        unpatched_portions++;
        unpatched_features.insert(portion.feature);
        double d2 = 0.0;
        for (int k = 0; k < 3; k++)
        {
          d2 += (portion.p1[k] - portion.p0[k]) * (portion.p1[k] - portion.p0[k]);
        }
        unpatched_length += std::sqrt(d2);
      }
    }
    return std::make_tuple(unpatched_portions, unpatched_length, unpatched_features);
  };
  {
    const auto [portions, length, features] = Operator(mean_library, fs::path());
    CHECK(portions > 0);
    CHECK(static_cast<int>(features.size()) == taper_strips);
    CHECK_THAT(length, WithinRel(alone_unpatched["Length"].get<double>(), 1.0e-6));
  }
  {
    const fs::path cache_path = temp.temp_dir / "r9-nodes-geometry-cache.json";
    const auto [portions, length, features] = Operator(nodes_library, cache_path);
    CHECK(portions == 0);
    CHECK(length == 0.0);
    CHECK(features.empty());
    Mpi::Barrier(Mpi::World());
    REQUIRE(fs::exists(cache_path));
    IoData request_iodata(Config(nodes_library), false);
    const auto &request = *request_iodata.solver.electrostatic.response_correction;
    const auto reread = ReadResponseGeometryCache(cache_path, request);
    CHECK(reread.unpatched_pair_portions.empty());
    // The leaf round-trips with content, and a cache without it is refused by name.
    auto with_portions = reread;
    with_portions.unpatched_pair_portions.push_back(
        {7, "unpatched", 3, {0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}});
    const fs::path copy_path = temp.temp_dir / "r9-nodes-geometry-cache-copy.json";
    const fs::path stale_path = temp.temp_dir / "r9-nodes-geometry-cache-stale.json";
    // The root writes and reads the copy; its observations are broadcast and asserted on
    // every rank AFTER the barrier (a root-only REQUIRE before a barrier leaves the other
    // ranks waiting when it fails: the race class of decision 1616).
    int cache_observed[2] = {0, 0};  // {Version, UnpatchedPairPortions size}
    if (Mpi::Root(Mpi::World()))
    {
      WriteResponseGeometryCache(copy_path, with_portions);
      std::ifstream input(copy_path);
      json cache = json::parse(input);
      cache_observed[0] = cache.value("Version", 0);
      cache_observed[1] = cache.contains("UnpatchedPairPortions")
                              ? static_cast<int>(cache.at("UnpatchedPairPortions").size())
                              : -1;
      cache.erase("UnpatchedPairPortions");
      std::ofstream output(stale_path);
      output << cache.dump() << "\n";
    }
    Mpi::Barrier(Mpi::World());
    Mpi::Broadcast(2, cache_observed, 0, Mpi::World());
    REQUIRE(cache_observed[0] == 25);
    REQUIRE(cache_observed[1] == 1);
    const auto copied = ReadResponseGeometryCache(copy_path, request);
    REQUIRE(copied.unpatched_pair_portions.size() == 1);
    CHECK(copied.unpatched_pair_portions[0].feature == 7);
    CHECK(copied.unpatched_pair_portions[0].topology == "unpatched");
    CHECK(copied.unpatched_pair_portions[0].segment == 3);
    CHECK(copied.unpatched_pair_portions[0].p1[2] == 0.6);
    CHECK_THROWS_WITH(ReadResponseGeometryCache(stale_path, request),
                      ContainsSubstring("without UnpatchedPairPortions"));
  }
#endif
}

// R-9b (fix round P3; decisions 1265 / 1269 / 1284 (2) / 1286 / 1291; OI-TAPER-MEAN-KEY): a
// ParallelEdgeCluster KEYED AT THE MEAN of its taper links is placed CELL BY CELL at its
// local cross-section from its FAMILY (the models of its topology key by their scale). The
// fixture MakeTaperClusterMesh: a sheet with a strip [1.25, 1.25 + 0.25 s] and a slot [1.25
// + 0.25 s, 1.25 + 0.5625 s] whose cross-section scales UNIFORMLY with s(z) from 1.0 to 1.2
// along the taper (R = 0.2: edges at 0 / 1.25 s / 2.8125 s R; both links below 2R; the
// links are taper links, keyed at the mean s ~1.1). Pass A: the mean key alone -> the
// cluster is placed as today (every cell MeanKeyFallback, the record names the one key;
// 1291). Pass B: family members at s 0.9 / 1.1 of the mean -> every cell Interpolated (two
// weighted patches of one interpolation group) or Exact, NonUniform 0, MeanKeyFallback 0,
// the mean key's ModelIndex unchanged (registered in place). Pass C: a NON-uniform member
// (its middle edge scaled 1.3 where its span is scaled 1.1) -> the bracket's interpolant
// misses the local section by more than the near band: the cells above the mean are
// NonUniform and fall through to the mean key; the cells below have no bracket: every cell
// MeanKeyFallback, the member has 0 rows.
namespace
{
std::unique_ptr<mfem::ParMesh> MakeTaperClusterMesh(double scale_end)
{
  constexpr double extent = 3.0;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(48, 4, 48, mfem::Element::HEXAHEDRON,
                                                  extent, 1.0, extent);
  // The apertures on the UNSHEARED grid: the left [0.75, 1.25] and the slot [1.5, 1.8125]
  // over z in [0.25, 2.75]; the sheet y = 0.5 elsewhere is metal (attribute 9).
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_plane = true;
    double xmin = extent, xmax = 0.0;
    double zmin = extent, zmax = 0.0;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
      xmin = std::min(xmin, point[0]);
      xmax = std::max(xmax, point[0]);
      zmin = std::min(zmin, point[2]);
      zmax = std::max(zmax, point[2]);
    }
    const bool left_aperture = xmin >= 0.75 - 1.0e-12 && xmax <= 1.25 + 1.0e-12 &&
                               zmin >= 0.25 - 1.0e-12 && zmax <= 2.75 + 1.0e-12;
    const bool slot = xmin >= 1.5 - 1.0e-12 && xmax <= 1.8125 + 1.0e-12 &&
                      zmin >= 0.25 - 1.0e-12 && zmax <= 2.75 + 1.0e-12;
    if (on_plane && !left_aperture && !slot)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
  }
  // The uniform scaling about x = 1.25: x -> 1.25 + (x - 1.25) s(z) for x in [1.25, 1.8125]
  // (s from 1 at z <= 0.25 to scale_end at z >= 2.75), the shift tapering to 0 at x = 3.
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *point = serial.GetVertex(v);
    const double s =
        1.0 + (scale_end - 1.0) * std::clamp((point[2] - 0.25) / 2.5, 0.0, 1.0);
    if (point[0] > 1.25 + 1.0e-12 && point[0] <= 1.8125 + 1.0e-12)
    {
      point[0] += (point[0] - 1.25) * (s - 1.0);
    }
    else if (point[0] > 1.8125 + 1.0e-12)
    {
      point[0] += 0.5625 * (s - 1.0) * (extent - point[0]) / (extent - 1.8125);
    }
  }
  serial.FinalizeTopology();
  serial.Finalize();
  return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
}
}  // namespace

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator R-9b mean-keyed cluster placed cell-wise from "
                 "its family",
                 "[surfaceresponseoperator][3d][features][tapermeankey][r9b][Serial]"
                 "[Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  constexpr double R = 0.2;
  constexpr double scale_end = 1.2;
  auto Config = [&](const fs::path &library_path)
  {
    json config = IslandConfig();
    auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction.erase("PatchConstruction");
    correction["Library"] = library_path.string();
    correction["UnmatchedPolicy"] = "Warn";
    correction["PatchEnergy"] = true;
    config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeExcludeAttributes"] = {
        1, 2, 3, 4, 5, 6};
    return config;
  };
  struct Rows
  {
    std::map<std::string, int> by_model;
    std::map<std::string, std::set<int>> model_indices;
    int cluster_rows = 0;
  };
  auto Preflight = [&](const std::string &tag, const fs::path &library_path)
  {
    IoData iodata(Config(library_path), false);
    iodata.boundaries.cracked_attributes.insert(9);
    Mesh mesh(MakeTaperClusterMesh(scale_end));
    const fs::path manifest_path =
        temp.temp_dir / ("surface-response-requirements-r9b-" + tag + ".json");
    const fs::path patches_path = temp.temp_dir / "surface-response-patches.csv";
    if (Mpi::Root(Mpi::World()))
    {
      fs::remove(patches_path);
    }
    Mpi::Barrier(Mpi::World());
    WriteSurfaceResponseRequirements(iodata, mesh, manifest_path.string());
    Mpi::Barrier(Mpi::World());
    std::ifstream input(manifest_path);
    REQUIRE(input);
    json manifest = json::parse(input);
    Rows rows;
    std::ifstream patches(patches_path);
    REQUIRE(patches);
    std::string line;
    std::getline(patches, line);
    while (std::getline(patches, line))
    {
      std::vector<std::string> fields;
      std::stringstream stream(line);
      std::string field;
      while (std::getline(stream, field, ','))
      {
        fields.push_back(field);
      }
      REQUIRE(fields.size() > 5);
      if (fields[2] == "parallel-edge cluster")
      {
        rows.cluster_rows++;
        rows.by_model[fields[3]]++;
        rows.model_indices[fields[3]].insert(std::stoi(fields[4]));
      }
    }
    return std::make_pair(manifest, rows);
  };
  // Pass 1: the cluster's own key (a strip library: the cluster is Missing) and the
  // isolated edge's key (kept in every library below so that the run is no raw fallback).
  const auto [first, first_rows] = Preflight("missing", strip_library_3d_path);
  json cluster_signature, edge_signature;
  int clusters = 0;
  std::vector<double> keyed_offsets_over_R;
  for (const auto &feature : first["Identification"]["Features"])
  {
    if (feature["Type"] == "ParallelEdgeCluster" &&
        feature["Signature"]["Edges"].size() == 3)
    {
      clusters++;
      cluster_signature = feature["Signature"];
      REQUIRE(feature.contains("TaperMeanKey"));
      keyed_offsets_over_R.clear();
      for (const auto &edge : feature["Signature"]["Edges"])
      {
        keyed_offsets_over_R.push_back(edge["OffsetOverR"].get<double>());
      }
    }
    else if (feature["Type"] == "IsolatedEdge" && edge_signature.is_null())
    {
      edge_signature = feature["Signature"];
    }
  }
  REQUIRE(clusters == 1);
  REQUIRE_FALSE(edge_signature.is_null());
  REQUIRE(keyed_offsets_over_R.size() == 3);
  // The mean section: 0 / 1.25 s / 2.8125 s R at s ~1.1 (the taper's length-weighted mean).
  CHECK_THAT(keyed_offsets_over_R[1], WithinAbs(1.25 * 1.1, 0.05));
  CHECK_THAT(keyed_offsets_over_R[2], WithinAbs(2.8125 * 1.1, 0.1));
  // A Signature-keyed ParallelEdgeCluster library: one model per (name, edge scales), its
  // Edges / Signature offsets = the keyed offsets x the scales (one conductor: the one
  // Reference on edge 0), plus the isolated-edge model.
  struct Member
  {
    std::string name;
    std::vector<double> scales;  // per edge (edge 0 at 0)
  };
  auto WriteLibrary =
      [&](const fs::path &path, const std::string &name, const std::vector<Member> &members)
  {
    if (Mpi::Root(Mpi::World()))
    {
      json library = {{"Version", 2},
                      {"Name", name},
                      {"MatchingRadius", R},
                      {"CouponDepth", R},
                      {"Models", json::array()}};
      for (const auto &member : members)
      {
        json signature = cluster_signature;
        json edges = json::array();
        for (std::size_t k = 0; k < 3; k++)
        {
          const double offset_over_R =
              std::round(keyed_offsets_over_R[k] * member.scales[k] * 1.0e6) / 1.0e6;
          signature["Edges"][k]["OffsetOverR"] = offset_over_R;
          edges.push_back(
              {{"Offset", offset_over_R * R},
               {"GapDirection", cluster_signature["Edges"][k]["GapSide"].get<int>()},
               {"Conductor", cluster_signature["Edges"][k]["Conductor"].get<int>()}});
        }
        library["Models"].push_back({{"Name", member.name},
                                     {"Topology", "ParallelEdgeCluster"},
                                     {"Signature", signature},
                                     {"Edges", edges},
                                     {"EdgeOffsetTolerance", 1.0e-8},
                                     {"Reference", {0.0, 0.0, 0.0}},
                                     {"FabricatedMatrix", fabricated_path.string()},
                                     {"ThinMatrix", thin_path.string()},
                                     {"BasisPoints", points_path.string()}});
      }
      library["Models"].push_back({{"Name", "isolated-edge-keyed"},
                                   {"Topology", "IsolatedEdge"},
                                   {"Signature", edge_signature},
                                   {"Reference", {0.0, 0.0, 0.0}},
                                   {"FabricatedMatrix", fabricated_path.string()},
                                   {"ThinMatrix", thin_path.string()},
                                   {"BasisPoints", points_path.string()}});
      std::ofstream output(path);
      output << library.dump(2) << "\n";
    }
    Mpi::Barrier(Mpi::World());
  };
  auto ClusterFeature = [](const json &manifest) -> const json &
  {
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] == "ParallelEdgeCluster" &&
          feature["Signature"]["Edges"].size() == 3)
      {
        return feature;
      }
    }
    FAIL("no 3-edge cluster feature");
    return manifest;
  };
  auto Record = [&](const json &manifest)
  {
    const auto &feature = ClusterFeature(manifest);
    REQUIRE(feature["Match"].contains("PlacedByLocalSeparation"));
    const auto &record = feature["Match"]["PlacedByLocalSeparation"];
    REQUIRE(record.contains("Family"));
    CHECK(record["Family"]["Parameter"] == "scale");
    CHECK(record["Cells"].get<int>() > 0);
    CHECK(record["PlacedCells"] == record["Cells"]);
    CHECK(record["UnplacedLength"].get<double>() == 0.0);
    CHECK(record["Family"]["Cells"]["Unpatched"].get<int>() == 0);
    const auto &cells = record["Family"]["Cells"];
    CHECK(cells["Exact"].get<int>() + cells["Interpolated"].get<int>() +
              cells["NearMatched"].get<int>() + cells["MeanKeyFallback"].get<int>() ==
          record["Cells"].get<int>());
    double covered = 0.0;
    for (const auto &model : record["Models"])
    {
      covered += model["Length"].get<double>();
    }
    CHECK_THAT(covered, WithinRel(record["PlacedLength"].get<double>(), 1.0e-9));
    return record;
  };

  // Pass A: the mean key alone -> today's placement, recorded (1291: every cell
  // MeanKeyFallback; the one key named; no deferral).
  const fs::path mean_library = temp.temp_dir / "fabrication-process-cluster-r9b-mean.json";
  WriteLibrary(mean_library, "unit-test-process-cluster-r9b-mean",
               {{"parallel-edge-cluster-mean", {1.0, 1.0, 1.0}}});
  const auto [alone, alone_rows] = Preflight("alone", mean_library);
  {
    const auto &feature = ClusterFeature(alone);
    CHECK(feature["Match"]["Status"] == "Matched");
    CHECK(feature["Match"]["Model"] == "parallel-edge-cluster-mean");
    const auto record = Record(alone);
    CHECK(record["KeyedModel"] == "parallel-edge-cluster-mean");
    CHECK(record["Family"]["Keys"] == json::array({"parallel-edge-cluster-mean"}));
    CHECK(record["Family"]["Cells"]["MeanKeyFallback"] == record["Cells"]);
    CHECK(record["Family"]["Cells"]["Interpolated"].get<int>() == 0);
    CHECK(record["Family"]["Cells"]["NonUniform"].get<int>() == 0);
    CHECK(alone_rows.by_model.at("parallel-edge-cluster-mean") == alone_rows.cluster_rows);
    CHECK(alone_rows.cluster_rows == record["Cells"].get<int>());
    const auto &diagnostics =
        alone["Identification"]["Diagnostics"]["PlacedByLocalSeparation"];
    CHECK(diagnostics["Families"]["ParallelEdgeCluster"]["Count"].get<int>() == 1);
    CHECK(diagnostics["UnpatchedCells"]["Count"].get<int>() == 0);
    CHECK(diagnostics["NotEligible"].empty());
    CHECK(alone["Summary"]["PlacedByLocalSeparation"]["Families"]["ParallelEdgeCluster"]
               ["Cells"]["MeanKeyFallback"] == record["Cells"]);
    CHECK_FALSE(alone["Identification"]["Diagnostics"].contains("UnpatchedPairs"));
  }
  const int mean_model_index =
      *alone_rows.model_indices.at("parallel-edge-cluster-mean").begin();
  REQUIRE(alone_rows.model_indices.at("parallel-edge-cluster-mean").size() == 1);

  // Pass B: uniformly scaled family members at s 0.9 / 1.1 of the mean -> every cell
  // Interpolated (or Exact at the mean section), two co-located patches per cell.
  const fs::path family_library =
      temp.temp_dir / "fabrication-process-cluster-r9b-family.json";
  WriteLibrary(family_library, "unit-test-process-cluster-r9b-family",
               {{"parallel-edge-cluster-mean", {1.0, 1.0, 1.0}},
                {"parallel-edge-cluster-s0.9", {1.0, 0.9, 0.9}},
                {"parallel-edge-cluster-s1.1", {1.0, 1.1, 1.1}}});
  const auto [family, family_rows] = Preflight("family", family_library);
  {
    const auto &feature = ClusterFeature(family);
    CHECK(feature["Match"]["Status"] == "Matched");
    CHECK(feature["Match"]["Model"] == "parallel-edge-cluster-mean");
    const auto record = Record(family);
    CHECK(record["Family"]["Keys"].size() == 3);
    const auto &cells = record["Family"]["Cells"];
    CHECK(cells["Interpolated"].get<int>() > 0);
    CHECK(cells["Interpolated"].get<int>() + cells["Exact"].get<int>() ==
          record["Cells"].get<int>());
    CHECK(cells["NonUniform"].get<int>() == 0);
    CHECK(cells["MeanKeyFallback"].get<int>() == 0);
    CHECK(cells["NearMatched"].get<int>() == 0);
    CHECK(record["InterpolatedCells"] == cells["Interpolated"]);
    CHECK(record["UnusableModels"].get<int>() == 0);
    // The cells of the record are pass A's (the same quadrature cells), each interpolated
    // cell two rows; both members used, the mean key between them.
    CHECK(record["Cells"] ==
          ClusterFeature(alone)["Match"]["PlacedByLocalSeparation"]["Cells"]);
    CHECK(family_rows.cluster_rows ==
          2 * cells["Interpolated"].get<int>() + cells["Exact"].get<int>());
    CHECK(family_rows.by_model.at("parallel-edge-cluster-s0.9") > 0);
    CHECK(family_rows.by_model.at("parallel-edge-cluster-s1.1") > 0);
    CHECK(family_rows.by_model.at("parallel-edge-cluster-mean") > 0);
    // The keyed model's runtime is registered in place (1286 Q-3): its ModelIndex is pass
    // A's; the members' runtimes append after it.
    REQUIRE(family_rows.model_indices.at("parallel-edge-cluster-mean").size() == 1);
    CHECK(*family_rows.model_indices.at("parallel-edge-cluster-mean").begin() ==
          mean_model_index);
    CHECK(*family_rows.model_indices.at("parallel-edge-cluster-s0.9").begin() >
          mean_model_index);
    CHECK(*family_rows.model_indices.at("parallel-edge-cluster-s1.1").begin() >
          mean_model_index);
    CHECK(family["Summary"]["PlacedByLocalSeparation"]["Families"]["ParallelEdgeCluster"]
                ["Cells"]["Interpolated"] == cells["Interpolated"]);
  }

  // Pass C (decision 1303): a NON-uniform member (span 1.1, middle edge 1.3) is NOT
  // eligible for the bracket (its section is not a uniform scaling of the keyed section
  // within the near band): the family keys name it (IneligibleKeys 1) but no cell
  // interpolates with it; with the mean key alone eligible there is no bracket -> every
  // cell keeps the mean key (MeanKeyFallback, or NearMatched / Exact within the mean
  // section's own band); the skew member places 0 rows; NonUniform 0 (no bracket was ever
  // tried against it).
  const fs::path skew_library = temp.temp_dir / "fabrication-process-cluster-r9b-skew.json";
  WriteLibrary(skew_library, "unit-test-process-cluster-r9b-skew",
               {{"parallel-edge-cluster-mean", {1.0, 1.0, 1.0}},
                {"parallel-edge-cluster-skew", {1.0, 1.3, 1.1}}});
  const auto [skew, skew_rows] = Preflight("skew", skew_library);
  {
    const auto record = Record(skew);
    const auto &cells = record["Family"]["Cells"];
    CHECK(record["Family"]["IneligibleKeys"].get<int>() == 1);
    CHECK(record["Family"]["Keys"].size() == 2);
    CHECK(cells["Interpolated"].get<int>() == 0);
    CHECK(cells["NonUniform"].get<int>() == 0);
    CHECK(cells["MeanKeyFallback"].get<int>() + cells["NearMatched"].get<int>() +
              cells["Exact"].get<int>() ==
          record["Cells"].get<int>());
    CHECK(cells["MeanKeyFallback"].get<int>() > record["Cells"].get<int>() / 2);
    CHECK(skew_rows.by_model.count("parallel-edge-cluster-skew") == 0);
    CHECK(skew_rows.by_model.at("parallel-edge-cluster-mean") == skew_rows.cluster_rows);
    CHECK(skew_rows.cluster_rows == alone_rows.cluster_rows);
    CHECK(*skew_rows.model_indices.at("parallel-edge-cluster-mean").begin() ==
          mean_model_index);
  }

  // Pass D (decision 1303): an eligible member FARTHER from the cells (s 1.3) is chosen
  // over a NEARER skew one (span 1.1, middle edge 1.3): every cell above the mean
  // interpolates between the mean key and the s 1.3 member (never the skew), the cells
  // below between the mean key and the s 0.9 member; NonUniform 0; the skew member places 0
  // rows.
  const fs::path farther_library =
      temp.temp_dir / "fabrication-process-cluster-r9b-farther.json";
  WriteLibrary(farther_library, "unit-test-process-cluster-r9b-farther",
               {{"parallel-edge-cluster-mean", {1.0, 1.0, 1.0}},
                {"parallel-edge-cluster-s0.9", {1.0, 0.9, 0.9}},
                {"parallel-edge-cluster-skew", {1.0, 1.3, 1.1}},
                {"parallel-edge-cluster-s1.3", {1.0, 1.3, 1.3}}});
  const auto [farther, farther_rows] = Preflight("farther", farther_library);
  {
    const auto record = Record(farther);
    const auto &cells = record["Family"]["Cells"];
    CHECK(record["Family"]["IneligibleKeys"].get<int>() == 1);
    CHECK(cells["Interpolated"].get<int>() + cells["Exact"].get<int>() ==
          record["Cells"].get<int>());
    CHECK(cells["NonUniform"].get<int>() == 0);
    CHECK(cells["MeanKeyFallback"].get<int>() == 0);
    CHECK(farther_rows.by_model.count("parallel-edge-cluster-skew") == 0);
    CHECK(farther_rows.by_model.at("parallel-edge-cluster-s1.3") > 0);
    CHECK(farther_rows.by_model.at("parallel-edge-cluster-s0.9") > 0);
    CHECK(farther_rows.by_model.at("parallel-edge-cluster-mean") > 0);
  }
#endif
}

namespace
{

// Shared setup of the SurfaceResponseOperatorCornerTraceBasis cases (the corner family's
// trace basis rule, corner-family review 2026-09-29): the libraries (the isolated edge plus
// one convex corner coupon at 90 / 120 / 135 / 165 / 180 degrees on the lane-2 layout or
// the rule's layout, and the family library with the rule's nodes: the legacy tie coupons
// 90 / 135 / 150 / 165 / 180 (exact matches only) and the segment [90, 135] keyed 112.5
// with the per-side 90+ / 135- coupons and the 105 / 120 nodes carrying TraceBasis
// ConnectivityAngleDegrees, corner-qualification block 2026-09-29), the device islands (a
// house (90, 90, 120, 120, 120 degrees), a gable (90, 90, 165, 105, 105, 165) and a steep
// house with two 112.5-degree corners and a 135-degree apex, vertices on grid rays) and
// the runtime helpers: the family IoData with the default Collocated lift or the protocol's
// SurfaceMortar lift (MortarOversampling 2) and the fabricated surface energy per corner
// patch of every runtime model.
struct CornerTraceBasisFixture
{
  test::SharedTempDir temp;
  static constexpr double R = 0.2, t = 0.01, oe = 0.005;
  const CornerTraceBasisRule rule;
  const fs::path points_path = temp.temp_dir / "isolated-points.csv";
  const fs::path isolated_domain_path = temp.temp_dir / "isolated-domain.csv";
  const fs::path isolated_surface_path = temp.temp_dir / "isolated-surface.csv";
  const fs::path corner_fabricated_path = temp.temp_dir / "corner-fabricated.csv";
  const fs::path corner_thin_path = temp.temp_dir / "corner-thin.csv";
  const fs::path corner_fabricated_surface_path =
      temp.temp_dir / "corner-fabricated-surface.csv";
  const fs::path corner_thin_surface_path = temp.temp_dir / "corner-thin-surface.csv";
  json base_library;
  std::map<std::string, fs::path> libraries;
  // The family's nodes: angle, segment connectivity (legacy when absent) and model name
  // (the per-side coupons beside a legacy tie coupon carry the -c<connectivity> suffix).
  struct FamilyNode
  {
    double angle;
    std::optional<double> connectivity;
    std::string name;
  };
  const std::vector<FamilyNode> family_nodes = {{90.0, std::nullopt, "convex-corner-90"},
                                                {90.0, 112.5, "convex-corner-90-c112.5"},
                                                {105.0, 112.5, "convex-corner-105"},
                                                {120.0, 112.5, "convex-corner-120"},
                                                {135.0, 112.5, "convex-corner-135-c112.5"},
                                                {135.0, std::nullopt, "convex-corner-135"},
                                                {150.0, std::nullopt, "convex-corner-150"},
                                                {165.0, std::nullopt, "convex-corner-165"},
                                                {180.0, std::nullopt, "convex-corner-180"}};
  const std::vector<std::array<double, 2>> house = {
      {-1.0, -1.0},
      {1.0, -1.0},
      {1.0, 0.2},
      {0.0, 0.2 + std::tan(30.0 * M_PI / 180.0)},
      {-1.0, 0.2}};
  const double s15 = std::sin(15.0 * M_PI / 180.0), c15 = std::cos(15.0 * M_PI / 180.0);
  const double gable_s = (1.25 - 0.2) / (c15 + s15 / 0.8);
  const double gable_r = (1.0 - gable_s * s15) / 0.8;
  const std::vector<std::array<double, 2>> gable = {{-1.0, -1.0},
                                                    {1.0, -1.0},
                                                    {1.0, 0.2},
                                                    {0.8 * gable_r, gable_r},
                                                    {-0.8 * gable_r, gable_r},
                                                    {-1.0, 0.2}};
  json config;
  std::unique_ptr<mfem::ParMesh> house_mesh, gable_mesh, steep_mesh;
  const std::vector<std::array<double, 2>> steep_house = {
      {-1.0, -1.0},
      {1.0, -1.0},
      {1.0, 0.2},
      {0.0, 0.2 + std::tan(22.5 * M_PI / 180.0)},
      {-1.0, 0.2}};

  CornerTraceBasisFixture();
  json CornerModel(double angle, const CornerBasisFiles &files, bool with_rule) const;
  json ConfigFor(const fs::path &library) const;
  json Requirements(const fs::path &library, mfem::ParMesh &mesh,
                    const std::string &tag) const;
  IoData FamilyIoData(bool mortar) const;
  static Vector ProjectedPotential(LaplaceOperator &laplace);
  // Per runtime model: fabricated surface energy per patch (every corner is one patch of
  // weight one).
  static std::map<std::string, double>
  PerPatchEnergies(const SurfaceResponseOperator &response,
                   const SurfaceResponseOperator::ElectrostaticResponse &result);
  std::pair<std::map<std::string, int>, std::map<std::string, double>>
  CornerEnergies(mfem::ParMesh &mesh, const std::string &tag, bool mortar) const;
};

CornerTraceBasisFixture::CornerTraceBasisFixture()
{
  base_library = {
      {"Version", 3},
      {"TraceLiftVersion", 2},
      {"Name", "unit-test-corner-trace-basis"},
      {"MatchingRadius", R},
      {"Fabrication",
       {{"InterfaceLayers", {{"SA", {{"Thickness", 0.002}, {"Permittivity", 4.0}}}}}}},
      {"Models",
       {{{"Name", "isolated"},
         {"Topology", "IsolatedEdge"},
         {"CouponDepth", R},
         {"FabricatedMatrix", isolated_domain_path.string()},
         {"ThinMatrix", isolated_domain_path.string()},
         {"FabricatedSurfaceMatrix", isolated_surface_path.string()},
         {"ThinSurfaceMatrix", isolated_surface_path.string()},
         {"BasisPoints", points_path.string()},
         {"Interfaces", {{{"Type", "SA"}, {"Coupon", 1}}}}}}}};
  if (Mpi::Root(Mpi::World()))
  {
    {
      std::ofstream output(points_path);
      output << "x,y,z\n-0.16,-0.12,0.0\n0.16,-0.12,0.0\n0.16,0.12,0.0\n-0.16,0.12,0.0\n";
      std::ofstream domain(isolated_domain_path);
      domain << "basis_i,basis_j,Q_ij (J)\n";
      std::ofstream surface(isolated_surface_path);
      surface << "interface,edge,basis_i,basis_j,Q_total_ij (J)\n";
      for (int i = 1; i <= 4; i++)
      {
        for (int j = 1; j <= 4; j++)
        {
          const double value = (i == j ? 2.0 : 0.2) * 1.0e-12;
          if (j >= i)
          {
            domain << i << "," << j << "," << value << "\n";
            surface << "1,1," << i << "," << j << "," << value << "\n";
          }
        }
      }
    }
    WriteCornerMatrices(corner_fabricated_path, corner_fabricated_surface_path, 72, 3.0,
                        0.05, R);
    WriteCornerMatrices(corner_thin_path, corner_thin_surface_path, 72, 1.0, 0.01, R);
    for (const bool rule_layout : {false, true})
    {
      for (const double angle : {90.0, 120.0, 135.0, 165.0, 180.0})
      {
        const std::string tag =
            (rule_layout ? "rule-" : "lane2-") + std::to_string(static_cast<int>(angle));
        const auto files =
            WriteCornerBasisFiles(temp.temp_dir, tag, angle, true, R, t, oe, rule_layout);
        auto library = base_library;
        library["Name"] = "unit-test-corner-trace-basis-" + tag;
        library["Models"].push_back(CornerModel(angle, files, rule_layout));
        libraries[tag] = temp.temp_dir / ("library-" + tag + ".json");
        std::ofstream output(libraries[tag]);
        output << library.dump(2) << "\n";
      }
    }
    auto family = base_library;
    family["Name"] = "unit-test-corner-trace-basis-family";
    for (const auto &node : family_nodes)
    {
      const auto files =
          WriteCornerBasisFiles(temp.temp_dir, "family-" + node.name, node.angle, true, R,
                                t, oe, true, node.connectivity);
      json model = CornerModel(node.angle, files, true);
      model["Name"] = node.name;
      family["Models"].push_back(model);
    }
    libraries["family"] = temp.temp_dir / "library-family.json";
    std::ofstream output(libraries["family"]);
    output << family.dump(2) << "\n";
    // The concave 90-degree coupon in the rule's layout (slave box-corner vertices on every
    // ring; the zero set on the metal side of a reentrant corner), for the aperture mesh
    // of the Maxwell case.
    auto concave = base_library;
    concave["Name"] = "unit-test-corner-trace-basis-concave";
    const auto concave_files =
        WriteCornerBasisFiles(temp.temp_dir, "concave-90", 90.0, false, R, t, oe, true);
    json concave_model = CornerModel(90.0, concave_files, true);
    concave_model["Name"] = "concave-corner-90";
    concave_model["Topology"] = "ConcaveCorner";
    concave_model["Convexity"] = "Concave";
    concave["Models"].push_back(concave_model);
    libraries["concave"] = temp.temp_dir / "library-concave.json";
    std::ofstream concave_output(libraries["concave"]);
    concave_output << concave.dump(2) << "\n";
  }
  else
  {
    for (const bool rule_layout : {false, true})
    {
      for (const double angle : {90.0, 120.0, 135.0, 165.0, 180.0})
      {
        const std::string tag =
            (rule_layout ? "rule-" : "lane2-") + std::to_string(static_cast<int>(angle));
        libraries[tag] = temp.temp_dir / ("library-" + tag + ".json");
      }
    }
    libraries["family"] = temp.temp_dir / "library-family.json";
    libraries["concave"] = temp.temp_dir / "library-concave.json";
  }
  Mpi::Barrier(Mpi::World());

  config = {
      {"Problem", {{"Type", "Electrostatic"}, {"Output", temp.temp_dir.string()}}},
      {"Model", {{"Mesh", "unused.msh"}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries",
       {{"Ground", {{"Attributes", {1, 2, 3, 4, 5, 6}}}},
        {"Terminal", {{{"Index", 1}, {"Attributes", {9}}}}},
        {"Postprocessing",
         {{"Dielectric",
           {{{"Index", 4},
             {"Attributes", {9}},
             {"Type", "SA"},
             {"Thickness", 0.002},
             {"Permittivity", 4.0},
             {"AutomaticEdges", true},
             {"EdgeDistances", {R}},
             {"EdgeFrameNormal", {0.0, 1.0, 0.0}}}}}}}}},
      {"Solver",
       {{"Order", 1},
        {"Electrostatic",
         {{"ResponseCorrection",
           {{"Library", ""}, {"TargetInterfaces", {4}}, {"UnmatchedPolicy", "Error"}}}}}}}};
  house_mesh = MakePolygonIslandMesh(house, 8.0, 0.1);
  gable_mesh = MakePolygonIslandMesh(gable, 8.0, 0.1);
  steep_mesh = MakePolygonIslandMesh(steep_house, 8.0, 0.1);
}

json CornerTraceBasisFixture::CornerModel(double angle, const CornerBasisFiles &files,
                                          bool with_rule) const
{
  json model = {
      {"Name", "convex-corner-" + std::to_string(static_cast<int>(angle))},
      {"Topology", "ConvexCorner"},
      {"Angle", angle},
      {"AngleDegrees", angle},
      {"Convexity", "Convex"},
      {"AngleTolerance", 1.0e-6},
      {"CornerRadius", 0.0},
      {"CornerRadiusTolerance", 0.0},
      {"FabricatedMatrix", corner_fabricated_path.string()},
      {"ThinMatrix", corner_thin_path.string()},
      {"FabricatedSurfaceMatrix", corner_fabricated_surface_path.string()},
      {"ThinSurfaceMatrix", corner_thin_surface_path.string()},
      {"BasisPoints", files.points.string()},
      {"TraceMesh",
       {{"Vertices", files.vertices.string()}, {"Triangles", files.triangles.string()}}},
      {"ContourGroups", files.contour_groups},
      {"ZeroTraceIndices", files.zero_trace_indices},
      {"Interfaces", {{{"Type", "SA"}, {"Coupon", 1}}}}};
  if (with_rule)
  {
    model["TraceBasis"] = files.trace_basis;
  }
  return model;
}

json CornerTraceBasisFixture::ConfigFor(const fs::path &library) const
{
  auto result = config;
  result["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = library.string();
  return result;
}

json CornerTraceBasisFixture::Requirements(const fs::path &library, mfem::ParMesh &mesh,
                                           const std::string &tag) const
{
  IoData iodata(ConfigFor(library), false);
  iodata.boundaries.cracked_attributes.insert(9);
  const auto manifest_path = temp.temp_dir / ("requirements-" + tag + ".json");
  WriteSurfaceResponseRequirements(iodata, mesh, manifest_path.string());
  Mpi::Barrier(Mpi::World());
  std::ifstream input(manifest_path);
  REQUIRE(input);
  return json::parse(input);
}

IoData CornerTraceBasisFixture::FamilyIoData(bool mortar) const
{
  auto family_config = ConfigFor(libraries.at("family"));
  if (mortar)
  {
    auto &correction = family_config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction["Developer"] = true;
    correction["TraceCoupling"] = "SurfaceMortar";
    correction["MortarOversampling"] = 2;
  }
  IoData iodata(family_config, false);
  iodata.boundaries.cracked_attributes.insert(9);
  return iodata;
}

Vector CornerTraceBasisFixture::ProjectedPotential(LaplaceOperator &laplace)
{
  mfem::ParGridFunction potential(&laplace.GetH1Space().Get());
  mfem::FunctionCoefficient potential_coefficient(
      [](const mfem::Vector &x)
      { return (x[1] - 0.5) * (1.0 + 0.1 * (x[0] - 4.0) - 0.05 * (x[2] - 4.0)); });
  potential.ProjectCoefficient(potential_coefficient);
  Vector potential_true;
  potential.GetTrueDofs(potential_true);
  return potential_true;
}

std::map<std::string, double> CornerTraceBasisFixture::PerPatchEnergies(
    const SurfaceResponseOperator &response,
    const SurfaceResponseOperator::ElectrostaticResponse &result)
{
  std::map<std::string, double> per_patch;
  const auto &names = response.GetModelNames();
  for (const auto &contribution : result.model_contributions)
  {
    const auto &name = names.at(contribution.model);
    if (name.find("corner") != std::string::npos)
    {
      REQUIRE(contribution.patch_count > 0.0);
      per_patch[name] =
          contribution.fabricated_surface_energy.at(4) / contribution.patch_count;
      CHECK(std::isfinite(per_patch[name]));
      CHECK(per_patch[name] > 0.0);
    }
  }
  return per_patch;
}

std::pair<std::map<std::string, int>, std::map<std::string, double>>
CornerTraceBasisFixture::CornerEnergies(mfem::ParMesh &mesh, const std::string &tag,
                                        bool mortar) const
{
  const json manifest = Requirements(libraries.at("family"), mesh, tag);
  std::map<std::string, int> matched;  // model name -> corners
  for (const auto &feature : manifest["Identification"]["Features"])
  {
    if (feature["Type"] == "ConvexCorner")
    {
      REQUIRE(feature["Match"]["Status"] == "Matched");
      matched[feature["Match"]["Model"].get<std::string>()]++;
    }
  }
  IoData iodata = FamilyIoData(mortar);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(mesh)));
  LaplaceOperator laplace(iodata, meshes);
  SurfaceResponseOperator response(iodata, laplace);
  const auto result = response.GetElectrostaticResponse(ProjectedPotential(laplace));
  return std::make_pair(matched, PerPatchEnergies(response, result));
}

}  // namespace

// The corner family's trace basis (corner-family review 2026-09-29, root cause of the
// non-90-degree MS / MA over-correction, and the supervisor's rule): (1) the rule's layout
// — the 90-degree convex node is the lane-2 fixed layout, every node has the same zero set
// and 72 knots, the second arm's crossing is a PEC knot, the box corners are slave vertices
// with a partition of unity; (2) the fail-closed library gate — a corner coupon whose metal
// arm crosses a box ring between a free knot and a PEC knot (the lane-2 angle-independent
// layout at 120 / 165 degrees) is refused at library load, the lane-2 layout at 90 / 135 /
// 180 degrees (arms on knot rays) and the rule's layout at every angle load; (3) the
// runtime — an island with exact 120-degree (house) and exact 165 / 105-degree corners
// matched to exact nodes of a rule-built family (the legacy tie coupons ahead of the
// per-side 90+ / 135- coupons) and an interpolated angle (112.5 degrees: cubic on the
// segment [90, 135] keyed 112.5, corner-qualification block 2026-09-29) whose runtime
// basis is constructed by the rule at the device angle with the segment's connectivity,
// run with the default
// Collocated lift (the trace sampled at the knots; the trace mesh is not read) and with the
// protocol's SurfaceMortar lift (MortarOversampling 2: the angle-specific trace meshes with
// their slave box-corner vertices enter the mortar mass and the lifts through
// MortarVertex::ForEachBasis) — under both lifts every 105 / 120 / 165 / 112.5 corner patch
// has a fabricated surface energy within a factor two of the 90-degree patches on the same
// synthetic matrices (the physics of the fix — the fabricated MS of a corner patch within
// 50 % of the isolated 2R scale — is the library gate and the device check on the rebuilt
// coupons); (4) the constructed basis of the interpolated corner (points, slave vertices,
// triangles) round-trips through the response-geometry cache: a mortar run reloading the
// cache written by the previous run reproduces every model contribution.
TEST_CASE_METHOD(CornerTraceBasisFixture, "SurfaceResponseOperatorCornerTraceBasis",
                 "[surfaceresponseoperator][corner][tracebasis][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // (1) The rule's layout.
  {
    const auto seed = MakeCornerBoxSeed(R, t, oe, true, rule);
    REQUIRE(seed.points.size() == 72);
    REQUIRE(seed.contour_groups == std::vector<int>(9, 8));
    CHECK(seed.zero_trace_indices == std::vector<int>{28, 29, 30, 36, 37, 38});
    const auto ninety = BuildCornerTraceBasis(
        seed.points, seed.contour_groups, seed.zero_trace_indices, M_PI / 2.0, true, rule);
    for (std::size_t k = 0; k < seed.points.size(); k++)
    {
      for (int d = 0; d < 3; d++)
      {
        CHECK_THAT(ninety.knots[k][d], WithinAbs(seed.points[k][d], 1.0e-14));
      }
    }
    CHECK(ninety.vertices.size() == 72);  // no slave: every corner is a knot
    CHECK(ninety.triangles.size() == 140);
    for (const double angle : {75.0, 105.0, 120.0, 135.0, 150.0, 165.0, 180.0})
    {
      const auto basis =
          BuildCornerTraceBasis(seed.points, seed.contour_groups, seed.zero_trace_indices,
                                angle * M_PI / 180.0, true, rule);
      std::vector<int> zero;
      for (int k = 0; k < 72; k++)
      {
        if (basis.zero[k])
        {
          zero.push_back(k);
        }
      }
      CHECK(zero == seed.zero_trace_indices);
      // The second arm's crossing of the z = 0 ring is the PEC knot at slot 6 (1-based 31).
      const auto crossing = SquarePerimeterPoint(
          R, 0.0, ArmCrossingFractions(R, angle * M_PI / 180.0).second);
      CHECK_THAT(basis.knots[30][0], WithinAbs(crossing[0], 1.0e-12));
      CHECK_THAT(basis.knots[30][1], WithinAbs(crossing[1], 1.0e-12));
      if (angle == 165.0)
      {
        CHECK_THAT(crossing[0], WithinAbs(-R, 1.0e-12));
        CHECK_THAT(crossing[1], WithinAbs(R * std::tan(15.0 * M_PI / 180.0), 1.0e-12));
      }
      // Slave vertices: the box corners that are no knot, with a partition of unity.
      int slaves = 0;
      for (const auto &vertex : basis.vertices)
      {
        if (vertex.basis < 0)
        {
          slaves++;
          CHECK(std::abs(std::abs(vertex.point[0]) - R) < 1.0e-12);
          CHECK(std::abs(std::abs(vertex.point[1]) - R) < 1.0e-12);
          CHECK(vertex.weight_a >= 0.0);
          CHECK(vertex.weight_a <= 1.0);
        }
      }
      CHECK(slaves == (angle == 135.0 ? 6 : 8));
      CHECK(basis.triangles.size() == 140 + 2 * slaves);
      // Every free knot is outside the metal footprint and every ring of the fixed
      // layout is untouched.
      for (int r : {0, 1, 2, 5, 6, 7, 8})
      {
        for (int i = 0; i < 8; i++)
        {
          CHECK_THAT(basis.knots[8 * r + i][0],
                     WithinAbs(seed.points[8 * r + i][0], 1.0e-14));
          CHECK_THAT(basis.knots[8 * r + i][1],
                     WithinAbs(seed.points[8 * r + i][1], 1.0e-14));
        }
      }
      CHECK(CheckCornerBasisCrossings(basis.knots, basis.contour_groups, zero,
                                      angle * M_PI / 180.0, true, 1.0e-9 * R)
                .empty());
    }
    // The concave family: crossings and metal interior at the slots 0 / 6 / 7.
    const auto concave_seed = MakeCornerBoxSeed(R, t, oe, false, rule);
    CHECK(concave_seed.zero_trace_indices == std::vector<int>{24, 30, 31, 32, 38, 39});
    const auto concave = BuildCornerTraceBasis(
        concave_seed.points, concave_seed.contour_groups, concave_seed.zero_trace_indices,
        120.0 * M_PI / 180.0, false, rule);
    CHECK(CheckCornerBasisCrossings(concave.knots, concave.contour_groups,
                                    concave_seed.zero_trace_indices, 120.0 * M_PI / 180.0,
                                    false, 1.0e-9 * R)
              .empty());
    // The fixed layout's eight points by fraction (SquarePerimeterPoint) are the
    // generator's square_ring coordinates (review m6: the C++ places every knot by its
    // fraction, the generator reuses square_ring's coordinates at the fixed fractions; the
    // Python test_ring_points_agree_with_square_perimeter_point pins the same table).
    const std::vector<std::array<double, 3>> fixed = {
        {-R, 0.0, t}, {-R, -R, t}, {0.0, -R, t}, {R, -R, t},
        {R, 0.0, t},  {R, R, t},   {0.0, R, t},  {-R, R, t}};
    for (int k = 0; k < 8; k++)
    {
      const auto point = SquarePerimeterPoint(R, t, k / 8.0);
      for (int d = 0; d < 3; d++)
      {
        CHECK_THAT(point[d], WithinAbs(fixed[k][d], 1.0e-14 * R));  // rounding residues
      }
    }
    // Knot coincidence (review m3): a free knot within 1e-6 of a box corner's fraction
    // snaps onto the corner (no slave there, the knot exactly at the corner); one outside
    // the band keeps its position and the corner its slave, at least 8e-6 R away. Convex
    // free 2 (slot 0) sits at the corner (-R, -R) (fraction 1/8) when the second arm
    // crosses the left side at fraction 15/16, i.e. at (-R, R / 2): 153.435 degrees; the
    // arm's crossing moves by 8 R per unit fraction, free 2 by two thirds of that.
    for (const double offset : {7.5e-7, 3.0e-6})
    {
      const double crossing_y = 0.5 * R - 8.0 * R * offset;
      const double angle = std::atan2(crossing_y, -R);
      const auto basis = BuildCornerTraceBasis(seed.points, seed.contour_groups,
                                               seed.zero_trace_indices, angle, true, rule);
      const bool snapped = offset * 2.0 / 3.0 <= 1.0e-6;
      int slaves = 0;
      double nearest_slave = std::numeric_limits<double>::infinity();
      for (const auto &vertex : basis.vertices)
      {
        if (vertex.basis < 0)
        {
          slaves++;
          nearest_slave =
              std::min(nearest_slave, std::hypot(vertex.point[0] - basis.knots[24][0],
                                                 vertex.point[1] - basis.knots[24][1]));
        }
      }
      CHECK(slaves == (snapped ? 6 : 8));  // both metal rings
      for (const int knot : {24, 32})      // free 2 of the z = 0 and z = t rings
      {
        // The box radius is read off the seed's points (rounding residues of 1e-16 R).
        CHECK_THAT(basis.knots[knot][1], WithinAbs(-R, 1.0e-14));
        if (snapped)
        {
          CHECK_THAT(basis.knots[knot][0], WithinAbs(-R, 1.0e-14));
        }
        else
        {
          // Past the corner on the bottom side, by two thirds of the arm's 8 R offset.
          CHECK_THAT(basis.knots[knot][0],
                     WithinAbs(-R + 8.0 * R * offset * 2.0 / 3.0, 1.0e-12));
        }
      }
      if (!snapped)
      {
        CHECK(nearest_slave >= 8.0e-6 * R);
      }
      CHECK(CheckCornerBasisCrossings(basis.knots, basis.contour_groups,
                                      seed.zero_trace_indices, angle, true, 1.0e-9 * R)
                .empty());
    }
    // The footprint test of the gate is tolerant on the arms (review m4): a FREE knot of a
    // concave straight anchor at (R, -4.4e-16) lies on the first arm (the metal boundary),
    // hence on the closed footprint, and is refused; the same ring with that knot at
    // (R, R / 2) passes.
    {
      const double z = 0.0;
      for (const double y : {-4.4e-16, 0.5 * R})
      {
        const std::vector<std::array<double, 3>> ring = {
            {R, 0.0, z}, {R, y, z},    {R, R, z},    {0.0, R, z},
            {-R, R, z},  {-R, 0.0, z}, {0.0, -R, z}, {-R, -R, z}};
        // PEC: both crossings of the arms with the ring ((R, 0) and (-R, 0)) and the knots
        // on the lower half-plane (the concave anchor's metal).
        const std::vector<int> zero = {0, 5, 6, 7};
        const std::string reason =
            CheckCornerBasisCrossings(ring, {8}, zero, M_PI, false, 1.0e-9 * R);
        if (y < 0.0)
        {
          CHECK(reason.find("free trace knot 2") != std::string::npos);
          CHECK(reason.find("metal footprint") != std::string::npos);
        }
        else
        {
          CHECK(reason.empty());
        }
      }
    }
  }

  // (2) The library gate, fail closed: the lane-2 layout at 120 / 165 degrees is refused
  // (the second arm crosses the ring between a free knot and a PEC knot), at 90 / 135 / 180
  // it loads (arms on knot rays); the rule's layout loads at every angle.
  for (const double angle : {120.0, 165.0})
  {
    IoData iodata(
        ConfigFor(libraries.at("lane2-" + std::to_string(static_cast<int>(angle)))), false);
    iodata.boundaries.cracked_attributes.insert(9);
    const auto manifest_path = temp.temp_dir / "requirements-refused.json";
    CHECK_THROWS_WITH(
        WriteSurfaceResponseRequirements(iodata, *house_mesh, manifest_path.string()),
        ContainsSubstring("trace basis gate") &&
            ContainsSubstring("no PEC (ZeroTraceIndices) knot"));
  }
  // A single-coupon library leaves the house's other corners unmatched (Warn): a lane-2
  // coupon forms no family (its free hats would cross the metal at another angle: the
  // reason names the missing TraceBasis rule), a rule-built 120-degree coupon is an exact
  // node of the house's 120-degree corners and refuses the sharper 90-degree ones.
  config["Solver"]["Electrostatic"]["ResponseCorrection"]["UnmatchedPolicy"] = "Warn";
  for (const double angle : {90.0, 135.0, 180.0})
  {
    const json manifest =
        Requirements(libraries.at("lane2-" + std::to_string(static_cast<int>(angle))),
                     *house_mesh, "lane2-" + std::to_string(static_cast<int>(angle)));
    int matched = 0, missing = 0;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] != "ConvexCorner")
      {
        continue;
      }
      if (feature["Match"]["Status"] == "Matched")
      {
        matched++;
      }
      else
      {
        CHECK(feature["Match"]["Note"].get<std::string>().find("TraceBasis") !=
              std::string::npos);
        missing++;
      }
    }
    CHECK(matched == (angle == 90.0 ? 2 : 0));
    CHECK(missing == (angle == 90.0 ? 3 : 5));
  }
  for (const double angle : {90.0, 120.0, 135.0, 165.0, 180.0})
  {
    const json manifest =
        Requirements(libraries.at("rule-" + std::to_string(static_cast<int>(angle))),
                     *house_mesh, "rule-" + std::to_string(static_cast<int>(angle)));
    int matched = 0;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] == "ConvexCorner" && feature["Match"]["Status"] == "Matched")
      {
        matched++;
      }
    }
    CHECK(matched == (angle == 90.0 ? 2 : (angle == 120.0 ? 3 : 0)));
  }
  config["Solver"]["Electrostatic"]["ResponseCorrection"]["UnmatchedPolicy"] = "Error";

  // (3) The runtime on the rule-built family with the default Collocated lift (the
  // trace sampled at the knots; the trace mesh is not read): exact nodes on the house
  // (120) and the gable (165 / 105), the interpolated 112.5-degree angle of the steep
  // house (cubic on the segment [90, 135] keyed 112.5, the runtime basis constructed by the
  // rule with the segment's connectivity).
  {
    const bool mortar = false;
    const std::string lift = "-collocated";
    // Exact nodes are the library models themselves (the signature match within the
    // AngleTolerance; the family is consulted only for angles without a coupon).
    {
      const auto [matched, per_patch] = CornerEnergies(*house_mesh, "house" + lift, mortar);
      REQUIRE(matched.size() == 2);
      CHECK(matched.at("convex-corner-90") == 2);
      CHECK(matched.at("convex-corner-120") == 3);
      const double ninety = per_patch.at("convex-corner-90");
      const double one_twenty = per_patch.at("convex-corner-120");
      CHECK(one_twenty > 0.5 * ninety);
      CHECK(one_twenty < 2.0 * ninety);
    }
    {
      const auto [matched, per_patch] = CornerEnergies(*gable_mesh, "gable" + lift, mortar);
      REQUIRE(matched.size() == 3);
      CHECK(matched.at("convex-corner-90") == 2);
      CHECK(matched.at("convex-corner-165") == 2);
      CHECK(matched.at("convex-corner-105") == 2);
      const double ninety = per_patch.at("convex-corner-90");
      for (const auto &name : {"convex-corner-165", "convex-corner-105"})
      {
        CHECK(per_patch.at(name) > 0.5 * ninety);
        CHECK(per_patch.at(name) < 2.0 * ninety);
      }
    }
    {
      const auto [matched, per_patch] =
          CornerEnergies(*steep_mesh, "steep-house" + lift, mortar);
      REQUIRE(matched.size() == 3);
      CHECK(matched.at("convex-corner-90") == 2);
      CHECK(matched.at("convex-corner-135") == 1);
      std::string interpolated;
      for (const auto &[name, count] : matched)
      {
        if (name.find("@corner-angle112.5-cubic") != std::string::npos)
        {
          interpolated = name;
          CHECK(count == 2);
        }
      }
      REQUIRE(!interpolated.empty());
      // The base is the nearest node of the segment's stencil; 112.5 is equidistant from
      // 105 and 120, so either base is a correct pick (the recorded runs take 120: the
      // models' Angle round trip through radians leaves 120 nearer by a rounding residue;
      // the assertion does not depend on that residue). The exact 90 / 135 corners take
      // the legacy tie coupons.
      CHECK((interpolated.rfind("convex-corner-120@", 0) == 0 ||
             interpolated.rfind("convex-corner-105@", 0) == 0));
      const double ninety = per_patch.at("convex-corner-90");
      CHECK(per_patch.at(interpolated) > 0.5 * ninety);
      CHECK(per_patch.at(interpolated) < 2.0 * ninety);
    }
  }
#endif
}

namespace
{

// The number of Maxwell contour line functionals one patch of a corner-family trace basis
// builds (decision 818 R1 / R3 / R4): a ring without PEC knots = the anchor line + one step
// per ring edge; a ring with PEC knots = per free arc the anchor line, one step per edge
// that leaves a free knot (the steps between its free knots and the step to the next PEC
// knot) and the return line; every step is one line per leg through the edge's slave
// vertices (the box corners). The anchors of these fixtures (the corner vertex) coincide
// with no knot.
int ExpectedCornerPatchLineCount(const ConstructedCornerTraceBasis &basis)
{
  int lines = 0;
  int offset = 0;
  for (const int size : basis.contour_groups)
  {
    auto Zero = [&](int i) { return basis.zero[offset + i]; };
    auto StepLines = [&](int i)
    {
      const int from = offset + i, to = offset + (i + 1) % size;
      int legs = 1;
      for (const auto &vertex : basis.vertices)
      {
        if (vertex.basis < 0 && ((vertex.parent_a == from && vertex.parent_b == to) ||
                                 (vertex.parent_a == to && vertex.parent_b == from)))
        {
          legs++;
        }
      }
      return legs;
    };
    bool any_pec = false;
    for (int i = 0; i < size; i++)
    {
      any_pec = any_pec || Zero(i);
    }
    if (!any_pec)
    {
      lines += 1;
      for (int i = 0; i < size; i++)
      {
        lines += StepLines(i);
      }
    }
    else
    {
      for (int i = 0; i < size; i++)
      {
        if (Zero(i))
        {
          continue;
        }
        lines += StepLines(i) + (Zero((i + size - 1) % size) ? 1 : 0) +
                 (Zero((i + 1) % size) ? 1 : 0);
      }
    }
    offset += size;
  }
  return lines;
}

// The line integral of the curl field E = c x r (curl E = 2 c) along the straight leg
// p -> q: (c x r) . dl = c . (r x dl) and the integral of r x dl over the leg is p x q, so
// the value is c . (p x q) exactly (the integrand is constant along the leg). It depends on
// the leg's end points, not only on the step's chord.
double CurlFieldLegIntegral(const std::array<double, 3> &c, const std::array<double, 3> &p,
                            const std::array<double, 3> &q)
{
  return c[0] * (p[1] * q[2] - p[2] * q[1]) + c[1] * (p[2] * q[0] - p[0] * q[2]) +
         c[2] * (p[0] * q[1] - p[1] * q[0]);
}

// The curl-field reading of one corner patch's Maxwell traces (code review d836 MINOR-2:
// on a curl-free field the trace identity holds for ANY slave position, so it cannot see a
// misplaced slave). On E = c x r the line integral of every step along the ring polyline
// (knot -> the edge's slave box corners in their order along the edge -> knot, mapped into
// the device frame by `device`) is the sum of CurlFieldLegIntegral over its legs, which a
// chord across the corner or a slave off its box corner does not give. The least-squares
// lift (decision 955) distributes every loop's circulation over the loop's steps in
// proportion to their lengths: for every step of a PEC-free ring the residual
// coefficient[to] - coefficient[from] + step equals (step length / ring length) x the ring
// circulation (2 c . A of the routed polygon); for every step between the free knots of a
// free arc of a ring with PEC knots the residual equals (step length / loop length) x the
// circulation of the arc's loop (the anchor line from the patch's conductor anchor = the
// corner vertex to the first free knot, the steps, the step onto the next PEC knot and the
// return line to the anchor), and so does the first free knot's value plus the anchor
// line's integral. `coefficients` are the patch's traces in basis order.
void CheckCornerPatchCurlFieldTraces(
    const ConstructedCornerTraceBasis &basis,
    const std::function<std::array<double, 3>(const std::array<double, 3> &)> &device,
    const std::array<double, 3> &c, const std::vector<double> &coefficients,
    double tolerance)
{
  REQUIRE(coefficients.size() >= basis.knots.size());
  REQUIRE(basis.zero.size() == basis.knots.size());
  const auto anchor = device({0.0, 0.0, 0.0});
  auto Length = [](const std::array<double, 3> &p, const std::array<double, 3> &q)
  {
    return std::sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) +
                     (q[2] - p[2]) * (q[2] - p[2]));
  };
  int offset = 0;
  for (const int size : basis.contour_groups)
  {
    // The step from knot `from` to knot `to` along the ring polyline: (integral, length).
    auto Step = [&](int from, int to)
    {
      std::vector<std::pair<double, std::array<double, 3>>> via;
      for (const auto &vertex : basis.vertices)
      {
        if (vertex.basis >= 0)
        {
          continue;
        }
        if (vertex.parent_a == from && vertex.parent_b == to)
        {
          via.emplace_back(1.0 - vertex.weight_a, vertex.point);
        }
        else if (vertex.parent_a == to && vertex.parent_b == from)
        {
          via.emplace_back(vertex.weight_a, vertex.point);
        }
      }
      std::sort(via.begin(), via.end(),
                [](const auto &a, const auto &b) { return a.first < b.first; });
      double integral = 0.0, length = 0.0;
      auto previous = device(basis.knots[from]);
      for (const auto &[fraction, point] : via)
      {
        const auto slave = device(point);
        integral += CurlFieldLegIntegral(c, previous, slave);
        length += Length(previous, slave);
        previous = slave;
      }
      const auto last = device(basis.knots[to]);
      return std::make_pair(integral + CurlFieldLegIntegral(c, previous, last),
                            length + Length(previous, last));
    };
    auto Next = [&](int i) { return offset + (i - offset + 1) % size; };
    bool any_pec = false;
    for (int i = 0; i < size; i++)
    {
      any_pec = any_pec || basis.zero[offset + i];
    }
    if (!any_pec)
    {
      double circulation = 0.0, ring_length = 0.0;
      std::vector<std::pair<double, double>> steps;  // (residual, length) per step
      for (int i = 0; i < size; i++)
      {
        const int from = offset + i, to = Next(from);
        const auto [integral, length] = Step(from, to);
        circulation += integral;
        ring_length += length;
        steps.emplace_back(coefficients[to] - coefficients[from] + integral, length);
      }
      REQUIRE(ring_length > 0.0);
      for (const auto &[residual, length] : steps)
      {
        CHECK_THAT(residual, WithinAbs(length / ring_length * circulation, tolerance));
      }
      offset += size;
      continue;
    }
    // Every free arc: from the PEC knot before its first free knot to the PEC knot after
    // its last one.
    for (int i = 0; i < size; i++)
    {
      const int before = offset + i;
      if (!basis.zero[before] || !(!basis.zero[Next(before)]))
      {
        continue;
      }
      std::vector<int> arc;
      int knot = Next(before);
      while (!basis.zero[knot])
      {
        arc.push_back(knot);
        knot = Next(knot);
      }
      const int after = knot;
      const auto first = device(basis.knots[arc.front()]);
      const auto pec = device(basis.knots[after]);
      double circulation = CurlFieldLegIntegral(c, anchor, first);
      double loop_length = Length(anchor, first);
      const double anchor_integral = circulation, anchor_length = loop_length;
      std::vector<std::pair<double, double>> steps;
      for (std::size_t k = 0; k + 1 < arc.size(); k++)
      {
        const auto [integral, length] = Step(arc[k], arc[k + 1]);
        circulation += integral;
        loop_length += length;
        steps.emplace_back(coefficients[arc[k + 1]] - coefficients[arc[k]] + integral,
                           length);
      }
      {
        const auto [integral, length] = Step(arc.back(), after);
        circulation += integral;
        loop_length += length;
      }
      circulation += CurlFieldLegIntegral(c, pec, anchor);
      loop_length += Length(pec, anchor);
      REQUIRE(loop_length > 0.0);
      CHECK_THAT(coefficients[arc.front()] + anchor_integral,
                 WithinAbs(anchor_length / loop_length * circulation, tolerance));
      for (const auto &[residual, length] : steps)
      {
        CHECK_THAT(residual, WithinAbs(length / loop_length * circulation, tolerance));
      }
    }
    offset += size;
  }
}

// A box mesh whose metal sheet (cracked boundary attribute 9 on the plane y = 0.5) has one
// rectangular aperture [x0, x1] x [z0, z1]: the sheet's four aperture corners are concave
// (reentrant) metal corners.
std::unique_ptr<mfem::ParMesh> MakeSingleApertureMesh(double extent, double h, double x0,
                                                      double x1, double z0, double z1)
{
  const int n = static_cast<int>(std::lround(extent / h));
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(n, 4, n, mfem::Element::HEXAHEDRON, extent, 1.0, extent);
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_plane = true;
    double xmin = extent, xmax = 0.0, zmin = extent, zmax = 0.0;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
      xmin = std::min(xmin, point[0]);
      xmax = std::max(xmax, point[0]);
      zmin = std::min(zmin, point[2]);
      zmax = std::max(zmax, point[2]);
    }
    const bool in_aperture = xmin >= x0 - 1.0e-12 && xmax <= x1 + 1.0e-12 &&
                             zmin >= z0 - 1.0e-12 && zmax <= z1 + 1.0e-12;
    if (on_plane && !in_aperture)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
  }
  serial.FinalizeTopology();
  serial.Finalize();
  return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
}

}  // namespace

TEST_CASE_METHOD(CornerTraceBasisFixture, "SurfaceResponseOperatorCornerTraceBasisMaxwell",
                 "[surfaceresponseoperator][corner][tracebasis][maxwell][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // U2 (decision 818, stage 2: M-3 lifted). The corner family's trace basis (slave
  // box-corner vertices on every ring; the basis constructed at an interpolated angle)
  // loads on the Maxwell Collocated path: the house (exact 90 / 120 nodes), the gable (90 /
  // 165 / 105), the steep house (the constructed 112.5-degree basis + 135) and a single
  // aperture (four concave 90-degree corners). On the constant field E0 every corner
  // patch's Maxwell trace equals the electrostatic collocated trace of V = -E0 . x on the
  // same mesh and library (every knot -E0 . (p - anchor) with the anchor = the Reference,
  // the vertex; PEC knots exactly 0): the slave-routed lines sum to the chord value (path
  // independence), the free arcs close true loops (loop residual < 1e-10), the line count
  // is the ring polyline's (one leg per slave vertex on a traversed edge, no chord), and
  // Mult is symmetric (the transpose is the adjoint with slave routing, U6). On the curl
  // field E = c x r (in the lowest-order Nedelec space exactly, so its line integrals are
  // exact to roundoff) every corner patch's trace steps read the routed legs through the
  // slave box corners at their positions, CheckCornerPatchCurlFieldTraces (code review
  // d836 MINOR-2; the constant field cannot see a misplaced slave).
  mfem::VectorConstantCoefficient field_coefficient =
      test::SurfaceResponseFiles::ConstantFieldCoefficient();
  const std::array<double, 3> curl_axis = {0.3, -0.5, 0.8};
  mfem::VectorFunctionCoefficient curl_field_coefficient(
      3,
      [&](const mfem::Vector &x, mfem::Vector &E)
      {
        E.SetSize(3);
        E[0] = curl_axis[1] * x[2] - curl_axis[2] * x[1];
        E[1] = curl_axis[2] * x[0] - curl_axis[0] * x[2];
        E[2] = curl_axis[0] * x[1] - curl_axis[1] * x[0];
      });
  const mfem::Vector &constant_field = field_coefficient.GetVec();
  mfem::FunctionCoefficient potential_coefficient(
      [&](const mfem::Vector &x)
      {
        return -(constant_field[0] * x[0] + constant_field[1] * x[1] +
                 constant_field[2] * x[2]);
      });
  const auto seed_convex = MakeCornerBoxSeed(R, t, oe, true, rule);
  const auto seed_concave = MakeCornerBoxSeed(R, t, oe, false, rule);
  // Lines per patch of every model of the two libraries: the exact nodes at their own
  // angle and connectivity, the interpolated 112.5-degree basis with the segment's
  // connectivity (the runtime's BuildCornerTraceBasis call), the concave coupon, and the
  // isolated edge (a four-knot ring: the anchor line + four lines).
  // The rule's basis of a corner runtime model (the knots, slaves and zero set the runtime
  // serves: the files of an exact node, the constructed basis of the interpolated one).
  auto CornerBasisFor = [&](const std::string &name)
  {
    if (name == "concave-corner-90")
    {
      return BuildCornerTraceBasis(seed_concave.points, seed_concave.contour_groups,
                                   seed_concave.zero_trace_indices, 0.5 * M_PI, false,
                                   rule);
    }
    if (name.find("@corner-angle112.5") != std::string::npos)
    {
      return BuildCornerTraceBasis(seed_convex.points, seed_convex.contour_groups,
                                   seed_convex.zero_trace_indices, 112.5 * M_PI / 180.0,
                                   true, rule, 112.5 * M_PI / 180.0);
    }
    for (const auto &node : family_nodes)
    {
      if (node.name == name)
      {
        std::optional<double> connectivity;
        if (node.connectivity)
        {
          connectivity = *node.connectivity * M_PI / 180.0;
        }
        return BuildCornerTraceBasis(seed_convex.points, seed_convex.contour_groups,
                                     seed_convex.zero_trace_indices,
                                     node.angle * M_PI / 180.0, true, rule, connectivity);
      }
    }
    FAIL("Unexpected runtime model \"" << name << "\"");
    return ConstructedCornerTraceBasis{};
  };
  auto ExpectedLines = [&](const std::string &name)
  {
    if (name == "isolated")
    {
      return 5;
    }
    return ExpectedCornerPatchLineCount(CornerBasisFor(name));
  };
  auto RunIsland = [&](mfem::ParMesh &mesh, const fs::path &library, unsigned seed,
                       int expected_corner_patches)
  {
    auto maxwell_config = ConfigFor(library);
    maxwell_config["Problem"]["Type"] = "Eigenmode";
    maxwell_config["Boundaries"]["Ground"]["Attributes"] = {1, 2, 3, 4, 5, 6, 9};
    maxwell_config["Boundaries"].erase("Terminal");
    const auto correction = maxwell_config["Solver"]["Electrostatic"]["ResponseCorrection"];
    maxwell_config["Solver"] = {{"Order", 1},
                                {"Eigenmode", {{"Target", 1.0}}},
                                {"SurfaceResponseCorrection", correction}};
    IoData maxwell_iodata(maxwell_config, false);
    maxwell_iodata.boundaries.cracked_attributes.insert(9);
    std::vector<std::unique_ptr<Mesh>> maxwell_meshes;
    maxwell_meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(mesh)));
    SpaceOperator space_op(maxwell_iodata, maxwell_meshes);
    SurfaceResponseOperator maxwell_response(maxwell_iodata, space_op);
    REQUIRE(maxwell_response.GetPatchCount() > 0);

    // The comparator: the electrostatic COLLOCATED trace (the Maxwell coupling of record,
    // decisions 743 / 745; stated explicitly).
    auto electrostatic_config = ConfigFor(library);
    electrostatic_config["Solver"]["Electrostatic"]["ResponseCorrection"]["TraceCoupling"] =
        "Collocated";
    IoData electrostatic_iodata(electrostatic_config, false);
    electrostatic_iodata.boundaries.cracked_attributes.insert(9);
    std::vector<std::unique_ptr<Mesh>> electrostatic_meshes;
    electrostatic_meshes.push_back(
        std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(mesh)));
    LaplaceOperator laplace(electrostatic_iodata, electrostatic_meshes);
    SurfaceResponseOperator electrostatic_response(electrostatic_iodata, laplace);
    CHECK(electrostatic_response.GetPatchCount() == maxwell_response.GetPatchCount());

    GridFunction field(space_op.GetNDSpace(), true);
    field.Real().ProjectCoefficient(field_coefficient);
    field.Imag() = 0.0;
    const auto result = maxwell_response.GetMaxwellResponse(field, 0.0);
    CHECK(result.loop_residual < 1.0e-10);
    CHECK(result.hat_residual == 0.0);
    Vector field_true;
    field.Real().GetTrueDofs(field_true);
    const auto maxwell_traces = maxwell_response.GetPatchTraces(field_true);
    mfem::ParGridFunction potential(&laplace.GetH1Space().Get());
    potential.ProjectCoefficient(potential_coefficient);
    Vector potential_true;
    potential.GetTrueDofs(potential_true);
    const auto electrostatic_traces = electrostatic_response.GetPatchTraces(potential_true);
    const auto names = maxwell_response.GetModelNames();
    const auto basis_sizes = maxwell_response.GetModelBasisSizes();
    std::map<int, const SurfaceResponseOperator::PatchTrace *> electrostatic_by_patch;
    for (const auto &entry : electrostatic_traces)
    {
      electrostatic_by_patch[entry.patch] = &entry;
    }
    int corner_patches = 0;
    for (const auto &entry : maxwell_traces)
    {
      const auto &name = names.at(entry.model);
      if (name.find("corner") == std::string::npos)
      {
        continue;
      }
      corner_patches++;
      const auto electrostatic = electrostatic_by_patch.find(entry.patch);
      REQUIRE(electrostatic != electrostatic_by_patch.end());
      REQUIRE(electrostatic->second->model == entry.model);
      REQUIRE(electrostatic->second->coefficients.size() == entry.coefficients.size());
      REQUIRE(static_cast<int>(entry.coefficients.size()) ==
              basis_sizes.at(entry.model).first);
      int zero_knots = 0;
      for (std::size_t i = 0; i < entry.coefficients.size(); i++)
      {
        CHECK_THAT(entry.coefficients[i],
                   WithinAbs(electrostatic->second->coefficients[i], 1.0e-10));
        zero_knots += entry.coefficients[i] == 0.0 ? 1 : 0;
      }
      CHECK(zero_knots == basis_sizes.at(entry.model).second);
    }
    CHECK(corner_patches == expected_corner_patches);
    // The line count of the ring polylines, model by model.
    const auto statistics = maxwell_response.GetStatistics();
    long long expected_lines = 0;
    for (const auto &model : statistics["ModelCatalog"])
    {
      expected_lines += model["PatchCount"].get<long long>() *
                        ExpectedLines(model["Name"].get<std::string>());
    }
    CHECK(statistics["Correction"]["ContourLines"]["Total"].get<long long>() ==
          expected_lines);
    // The curl field: the routed legs at the slaves' positions, corner patch by corner
    // patch, in the device frame of its placement (the assignments are gathered on the
    // root rank; the traces are replicated). Read at Order 2: on the radially mapped
    // (trilinear, non-affine) hexes of these island meshes the lowest-order Nedelec space
    // carries constants and gradients exactly but not c x r (a 1e-4 interpolation error in
    // its line integrals), while ND(2) carries every linear field on a trilinear hex (the
    // reference field J^T E(x(xi)) lies in Q_{1,2,2} x Q_{2,1,2} x Q_{2,2,1}), so the
    // reading is exact to roundoff. The order changes the isolated-edge cell count, not
    // the corner patches (one per corner), hence a second operator beside the p1 one of
    // the electrostatic comparison.
    auto curl_config = maxwell_config;
    curl_config["Solver"]["Order"] = 2;
    IoData curl_iodata(curl_config, false);
    curl_iodata.boundaries.cracked_attributes.insert(9);
    const double coordinate_scale = curl_iodata.units.GetMeshLengthRelativeScale();
    REQUIRE(coordinate_scale == 1.0);
    std::vector<std::unique_ptr<Mesh>> curl_meshes;
    curl_meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(mesh)));
    SpaceOperator curl_space_op(curl_iodata, curl_meshes);
    SurfaceResponseOperator curl_response(curl_iodata, curl_space_op);
    GridFunction curl_field(curl_space_op.GetNDSpace(), true);
    curl_field.Real().ProjectCoefficient(curl_field_coefficient);
    curl_field.Imag() = 0.0;
    Vector curl_field_true;
    curl_field.Real().GetTrueDofs(curl_field_true);
    const auto curl_traces = curl_response.GetPatchTraces(curl_field_true);
    const auto curl_names = curl_response.GetModelNames();
    if (Mpi::Root(Mpi::World()))
    {
      const auto &assignments = curl_response.GetPatchAssignments();
      int curl_corner_patches = 0;
      for (const auto &entry : curl_traces)
      {
        const auto &name = curl_names.at(entry.model);
        if (name.find("corner") == std::string::npos)
        {
          continue;
        }
        curl_corner_patches++;
        const auto assignment =
            std::find_if(assignments.begin(), assignments.end(),
                         [&](const auto &a) { return a.global_index == entry.patch; });
        REQUIRE(assignment != assignments.end());
        auto Device = [&](const std::array<double, 3> &local)
        {
          std::array<double, 3> p{};
          for (int d = 0; d < 3; d++)
          {
            p[d] = assignment->origin[d] +
                   (local[0] * assignment->axis_u[d] + local[1] * assignment->axis_v[d] +
                    local[2] * assignment->axis_w[d]) /
                       coordinate_scale;
          }
          return p;
        };
        CheckCornerPatchCurlFieldTraces(CornerBasisFor(name), Device, curl_axis,
                                        entry.coefficients, 1.0e-10);
      }
      CHECK(curl_corner_patches == expected_corner_patches);
    }
    CheckMaxwellTraceAdjoint(maxwell_response, seed);
  };
  RunIsland(*house_mesh, libraries.at("family"), 31, 5);
  RunIsland(*gable_mesh, libraries.at("family"), 37, 6);
  RunIsland(*steep_mesh, libraries.at("family"), 41, 5);
  const auto aperture_mesh = MakeSingleApertureMesh(8.0, 0.1, 3.0, 5.0, 3.0, 5.0);
  RunIsland(*aperture_mesh, libraries.at("concave"), 43, 4);
#endif
}

TEST_CASE_METHOD(
    CornerTraceBasisFixture, "SurfaceResponseOperatorCornerTraceBasisMortar",
    "[surfaceresponseoperator][corner][tracebasis][mortar][cache][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // (3) The runtime on the rule-built family with the protocol's SurfaceMortar lift
  // (MortarOversampling 2), which reads the trace meshes (slave box-corner vertices).
  {
    const bool mortar = true;
    const std::string lift = "-mortar";
    // Exact nodes are the library models themselves (the signature match within the
    // AngleTolerance; the family is consulted only for angles without a coupon).
    {
      const auto [matched, per_patch] = CornerEnergies(*house_mesh, "house" + lift, mortar);
      REQUIRE(matched.size() == 2);
      CHECK(matched.at("convex-corner-90") == 2);
      CHECK(matched.at("convex-corner-120") == 3);
      const double ninety = per_patch.at("convex-corner-90");
      const double one_twenty = per_patch.at("convex-corner-120");
      CHECK(one_twenty > 0.5 * ninety);
      CHECK(one_twenty < 2.0 * ninety);
    }
    {
      const auto [matched, per_patch] = CornerEnergies(*gable_mesh, "gable" + lift, mortar);
      REQUIRE(matched.size() == 3);
      CHECK(matched.at("convex-corner-90") == 2);
      CHECK(matched.at("convex-corner-165") == 2);
      CHECK(matched.at("convex-corner-105") == 2);
      const double ninety = per_patch.at("convex-corner-90");
      for (const auto &name : {"convex-corner-165", "convex-corner-105"})
      {
        CHECK(per_patch.at(name) > 0.5 * ninety);
        CHECK(per_patch.at(name) < 2.0 * ninety);
      }
    }
    {
      const auto [matched, per_patch] =
          CornerEnergies(*steep_mesh, "steep-house" + lift, mortar);
      REQUIRE(matched.size() == 3);
      CHECK(matched.at("convex-corner-90") == 2);
      CHECK(matched.at("convex-corner-135") == 1);
      std::string interpolated;
      for (const auto &[name, count] : matched)
      {
        if (name.find("@corner-angle112.5-cubic") != std::string::npos)
        {
          interpolated = name;
          CHECK(count == 2);
        }
      }
      REQUIRE(!interpolated.empty());
      // The base is the nearest node of the segment's stencil; 112.5 is equidistant from
      // 105 and 120, so either base is a correct pick (the recorded runs take 120: the
      // models' Angle round trip through radians leaves 120 nearer by a rounding residue;
      // the assertion does not depend on that residue). The exact 90 / 135 corners take
      // the legacy tie coupons.
      CHECK((interpolated.rfind("convex-corner-120@", 0) == 0 ||
             interpolated.rfind("convex-corner-105@", 0) == 0));
      const double ninety = per_patch.at("convex-corner-90");
      CHECK(per_patch.at(interpolated) > 0.5 * ninety);
      CHECK(per_patch.at(interpolated) < 2.0 * ninety);
    }
  }

  // (4) The response-geometry cache carries the constructed basis of the interpolated
  // 112.5-degree corner (points, slave vertices, triangles): a SurfaceMortar run reloading
  // the cache written by the previous run has identical model contributions.
  {
    IoData iodata = FamilyIoData(true);
    std::vector<std::unique_ptr<Mesh>> meshes;
    meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(*steep_mesh)));
    LaplaceOperator laplace(iodata, meshes);
    const auto cache_path = temp.temp_dir / "response-geometry-steep-house.json";
    test::GeometryCacheEnvGuard cache_env(cache_path.string(), true);
    SurfaceResponseOperator written(iodata, laplace);
    Mpi::Barrier(Mpi::World());
    cache_env.DisableWrite();
    SurfaceResponseOperator loaded(iodata, laplace);
    const Vector potential_true = ProjectedPotential(laplace);
    const auto fresh = written.GetElectrostaticResponse(potential_true);
    const auto reloaded = loaded.GetElectrostaticResponse(potential_true);
    CHECK(loaded.GetModelNames() == written.GetModelNames());
    REQUIRE(reloaded.model_contributions.size() == fresh.model_contributions.size());
    REQUIRE(fresh.model_contributions.size() >= 3);  // 90, 135 and the constructed 112.5
    for (std::size_t m = 0; m < fresh.model_contributions.size(); m++)
    {
      const auto &a = fresh.model_contributions[m];
      const auto &b = reloaded.model_contributions[m];
      CHECK(b.model == a.model);
      CHECK(b.patch_count == a.patch_count);
      CHECK(b.patch_weight == a.patch_weight);
      CHECK(b.domain_correction == a.domain_correction);
      CHECK(b.domain_correction_fixed_flux == a.domain_correction_fixed_flux);
      CHECK(b.fabricated_surface_energy == a.fabricated_surface_energy);
      CHECK(b.fabricated_surface_energy_fixed_flux ==
            a.fabricated_surface_energy_fixed_flux);
    }
    const auto per_patch = PerPatchEnergies(loaded, reloaded);
    bool constructed = false;
    for (const auto &[name, energy] : per_patch)
    {
      constructed =
          constructed || name.find("@corner-angle112.5-cubic") != std::string::npos;
    }
    CHECK(constructed);

    // (5) Decision 352 follow-up (1): the per-patch contributions of every model kind on
    // this island (isolated edges, exact and interpolated corners) sum per model to the
    // ModelContribution (energies, patch count, weight) to roundoff, are ordered by patch
    // index without repetition, and leave the model contributions themselves unchanged.
    const auto with_patches = loaded.GetElectrostaticResponse(potential_true, true, true);
    REQUIRE(with_patches.model_contributions.size() == reloaded.model_contributions.size());
    REQUIRE(!with_patches.patch_contributions.empty());
    CHECK(reloaded.patch_contributions.empty());
    for (std::size_t m = 0; m < reloaded.model_contributions.size(); m++)
    {
      const auto &expected = reloaded.model_contributions[m];
      const auto &a = with_patches.model_contributions[m];
      CHECK(a.domain_correction == expected.domain_correction);
      CHECK(a.fabricated_surface_energy == expected.fabricated_surface_energy);
      double count = 0.0, weight = 0.0, domain = 0.0, domain_fixed_flux = 0.0;
      std::map<int, double> surface, surface_fixed_flux;
      for (const auto &patch : with_patches.patch_contributions)
      {
        if (patch.model != expected.model)
        {
          continue;
        }
        count += 1.0;
        weight += patch.weight;
        domain += patch.domain_correction;
        domain_fixed_flux += patch.domain_correction_fixed_flux;
        for (const auto &[interface, energy] : patch.fabricated_surface_energy)
        {
          surface[interface] += energy;
          surface_fixed_flux[interface] +=
              patch.fabricated_surface_energy_fixed_flux.at(interface);
        }
      }
      CHECK(count == expected.patch_count);
      CHECK_THAT(weight, WithinRel(expected.patch_weight, 1.0e-12));
      CHECK_THAT(domain, WithinRel(expected.domain_correction, 1.0e-10));
      CHECK_THAT(domain_fixed_flux,
                 WithinRel(expected.domain_correction_fixed_flux, 1.0e-10));
      REQUIRE(surface.size() == expected.fabricated_surface_energy.size());
      for (const auto &[interface, energy] : expected.fabricated_surface_energy)
      {
        CHECK_THAT(surface.at(interface), WithinRel(energy, 1.0e-10));
        CHECK_THAT(surface_fixed_flux.at(interface),
                   WithinRel(expected.fabricated_surface_energy_fixed_flux.at(interface),
                             1.0e-10));
      }
    }
    for (std::size_t p = 1; p < with_patches.patch_contributions.size(); p++)
    {
      CHECK(with_patches.patch_contributions[p - 1].patch <
            with_patches.patch_contributions[p].patch);
    }
    // The corrected-field form (no fixed flux) carries the mode's domain correction only.
    const auto corrected_form =
        loaded.GetElectrostaticResponse(potential_true, false, true);
    REQUIRE(corrected_form.patch_contributions.size() ==
            with_patches.patch_contributions.size());
    for (const auto &patch : corrected_form.patch_contributions)
    {
      CHECK(patch.domain_correction_fixed_flux == 0.0);
      CHECK(patch.fabricated_surface_energy_fixed_flux.at(4) == 0.0);
    }
  }
#endif
}

// The PSD fallback of an angle-interpolated corner (decision 374 (B), scope decision 376):
// the stencil's blended fabricated and thin DOMAIN matrices on the free knots must be PSD
// beyond roundoff by the operator's own criterion (min eigenvalue >= -1e-9 x max |eig|,
// PositiveSemidefiniteInverseProduct); otherwise the convex LINEAR blend of the two
// bracketing nodes replaces the stencil for every matrix of the feature, recorded per
// feature (Match.InterpolationFallback: stencil, Lagrange weights, min eigenvalues, linear
// nodes and weights) and in the requirement record (CornerFamily), the base node and the
// constructed basis unchanged; every PSD blend is left untouched (recorded under
// Match.BlendEigenvalues only). Synthetic family on the NON-UNIFORM nodes 90 / 105 / 110 /
// 135 (one segment keyed 112.5): the house's 120-degree corners are cubic on all four with
// the Lagrange weights 1/6, -2, 2.7, 2/15 (sum one). (a) Node 105 carries a diagonal bump
// on the free knot 0 in its fabricated and thin matrices (3 -> 5 and 1 -> 2, x 1e-12): the
// cubic blend's entry is 3 - 2 x 2 = -1 (thin 1 - 2 x 1 = -1), not PSD -> the fallback to
// 110 / 135 with weights 0.6 / 0.4 (base 110), the operator constructs (without the
// fallback PositiveSemidefiniteInverseProduct aborts on the fabricated matrix). (b) The
// same bump on the thin matrix only: the fallback is taken (the operator never tested the
// thin matrix). (c) The bump on a PEC knot (zero-trace index 28) of both matrices: the free
// block is untouched, the cubic stays. (d) The uniform family (identical matrices on every
// node, the fixture's `family` library) on the steep house: the 112.5-degree cubic stays
// with its Lagrange weights, no fallback recorded.
TEST_CASE_METHOD(CornerTraceBasisFixture, "SurfaceResponseOperatorCornerBlendPositivity",
                 "[surfaceresponseoperator][corner][tracebasis][psd][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  constexpr double connectivity = 112.5;
  const std::vector<double> node_angles = {90.0, 105.0, 110.0, 135.0};
  struct Variant
  {
    std::string tag;
    int bump_index;
    bool bump_fabricated, bump_thin;
  };
  const std::vector<Variant> variants = {{"bump-both", 0, true, true},
                                         {"bump-thin", 0, false, true},
                                         {"bump-pec", 28, true, true}};
  std::map<std::string, fs::path> variant_libraries;
  for (const auto &variant : variants)
  {
    variant_libraries[variant.tag] =
        temp.temp_dir / ("library-psd-" + variant.tag + ".json");
  }
  if (Mpi::Root(Mpi::World()))
  {
    for (const auto &variant : variants)
    {
      const auto fabricated_path =
          temp.temp_dir / ("psd-" + variant.tag + "-fabricated.csv");
      const auto thin_path = temp.temp_dir / ("psd-" + variant.tag + "-thin.csv");
      const auto fabricated_surface_path =
          temp.temp_dir / ("psd-" + variant.tag + "-fabricated-surface.csv");
      const auto thin_surface_path =
          temp.temp_dir / ("psd-" + variant.tag + "-thin-surface.csv");
      WriteCornerMatrices(fabricated_path, fabricated_surface_path, 72, 3.0, 0.05, R,
                          variant.bump_fabricated ? variant.bump_index : -1, 2.0);
      WriteCornerMatrices(thin_path, thin_surface_path, 72, 1.0, 0.01, R,
                          variant.bump_thin ? variant.bump_index : -1, 1.0);
      auto library = base_library;
      library["Name"] = "unit-test-corner-blend-positivity-" + variant.tag;
      for (const double angle : node_angles)
      {
        const auto files = WriteCornerBasisFiles(
            temp.temp_dir,
            "psd-" + variant.tag + "-" + std::to_string(static_cast<int>(angle)), angle,
            true, R, t, oe, true, connectivity);
        json model = CornerModel(angle, files, true);
        if (angle == 105.0)
        {
          model["FabricatedMatrix"] = fabricated_path.string();
          model["ThinMatrix"] = thin_path.string();
          model["FabricatedSurfaceMatrix"] = fabricated_surface_path.string();
          model["ThinSurfaceMatrix"] = thin_surface_path.string();
        }
        library["Models"].push_back(model);
      }
      std::ofstream output(variant_libraries.at(variant.tag));
      output << library.dump(2) << "\n";
    }
  }
  Mpi::Barrier(Mpi::World());

  // The cubic Lagrange weights of 120 on the nodes (sum one; -2 on 105).
  std::vector<double> cubic_weights;
  for (const double node : node_angles)
  {
    double weight = 1.0;
    for (const double other : node_angles)
    {
      if (other != node)
      {
        weight *= (120.0 - other) / (node - other);
      }
    }
    cubic_weights.push_back(weight);
  }
  CHECK_THAT(cubic_weights[1], WithinAbs(-2.0, 1.0e-12));
  CHECK_THAT(cubic_weights[2], WithinAbs(2.7, 1.0e-12));

  auto CornerFeatures = [](const json &manifest, double angle)
  {
    std::vector<json> features;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] == "ConvexCorner" &&
          std::abs(feature["Signature"]["AngleDegrees"].get<double>() - angle) < 1.0e-6)
      {
        features.push_back(feature);
      }
    }
    return features;
  };
  auto CornerRecord = [](const json &manifest, double angle)
  {
    for (const auto &record : manifest["Requirements"])
    {
      if (record["Topology"] == "ConvexCorner" &&
          std::abs(record["Geometry"]["AngleDegrees"].get<double>() - angle) < 1.0e-6)
      {
        return record;
      }
    }
    FAIL("no ConvexCorner requirement record at " << angle << " deg");
    return json();
  };
  const double tolerance = 1.0e-9;

  // (a) + (b): the fallback is taken, recorded and applied; the operator constructs.
  for (const std::string tag : {"bump-both", "bump-thin"})
  {
    const bool fabricated_bumped = tag == "bump-both";
    const json manifest =
        Requirements(variant_libraries.at(tag), *house_mesh, "psd-" + tag);
    const auto corners = CornerFeatures(manifest, 120.0);
    REQUIRE(corners.size() == 3);
    for (const auto &feature : corners)
    {
      REQUIRE(feature["Match"]["Status"] == "Matched");
      REQUIRE(feature["Match"]["Model"] == "convex-corner-110@corner-angle120-linear");
      CHECK(feature["Match"]["Note"].get<std::string>().find("PSD fallback") !=
            std::string::npos);
      REQUIRE(feature["Match"].contains("InterpolationFallback"));
      const auto &fallback = feature["Match"]["InterpolationFallback"];
      CHECK(fallback["StencilRule"] == "cubic");
      REQUIRE(fallback["Stencil"].size() == 4);
      REQUIRE(fallback["StencilWeights"].size() == 4);
      for (std::size_t k = 0; k < node_angles.size(); k++)
      {
        CHECK(fallback["Stencil"][k]["Name"] ==
              "convex-corner-" + std::to_string(static_cast<int>(node_angles[k])));
        CHECK_THAT(fallback["Stencil"][k]["AngleDegrees"].get<double>(),
                   WithinAbs(node_angles[k], 1.0e-9));
        CHECK_THAT(fallback["StencilWeights"][k].get<double>(),
                   WithinAbs(cubic_weights[k], 1.0e-9));
      }
      const auto &cubic = fallback["MinEigenvalueRelative"];
      CHECK(cubic["DomainPositiveSemidefinite"] == false);
      // The bumped matrix reads a negative mode far beyond roundoff (the free block's
      // entry -1 x 1e-12 against a largest eigenvalue of a few 1e-12); the unbumped
      // fabricated matrix of (b) is the nodes' common matrix (the weights sum to one): PSD.
      CHECK(cubic["ThinMatrix"].get<double>() < -1.0e-2);
      if (fabricated_bumped)
      {
        CHECK(cubic["FabricatedMatrix"].get<double>() < -1.0e-2);
      }
      else
      {
        CHECK(cubic["FabricatedMatrix"].get<double>() >= -tolerance);
      }
      CHECK(cubic["FabricatedSurfaceMatrix"].contains("1"));
      CHECK(cubic["ThinSurfaceMatrix"].contains("1"));
      CHECK_THAT(fallback["NegativeToleranceRelative"].get<double>(),
                 WithinAbs(tolerance, 0.0));
      REQUIRE(fallback["LinearNodes"].size() == 2);
      CHECK(fallback["LinearNodes"][0] == "convex-corner-110");
      CHECK(fallback["LinearNodes"][1] == "convex-corner-135");
      REQUIRE(fallback["LinearWeights"].size() == 2);
      CHECK_THAT(fallback["LinearWeights"][0].get<double>(), WithinAbs(0.6, 1.0e-12));
      CHECK_THAT(fallback["LinearWeights"][1].get<double>(), WithinAbs(0.4, 1.0e-12));
      const auto &linear = fallback["LinearMinEigenvalueRelative"];
      CHECK(linear["DomainPositiveSemidefinite"] == true);
      CHECK(linear["FabricatedMatrix"].get<double>() >= -tolerance);
      CHECK(linear["ThinMatrix"].get<double>() >= -tolerance);
      // The applied blend's record is the linear one.
      REQUIRE(feature["Match"].contains("BlendEigenvalues"));
      CHECK(feature["Match"]["BlendEigenvalues"] == linear);
    }
    // The exact 90-degree corners carry no blend record.
    const auto exact = CornerFeatures(manifest, 90.0);
    REQUIRE(exact.size() == 2);
    for (const auto &feature : exact)
    {
      CHECK(feature["Match"]["Model"] == "convex-corner-90");
      CHECK(!feature["Match"].contains("BlendEigenvalues"));
      CHECK(!feature["Match"].contains("InterpolationFallback"));
    }
    // The requirement record: Interpolated, the LINEAR selection with the fallback record.
    const json record = CornerRecord(manifest, 120.0);
    CHECK(record["Status"] == "Interpolated");
    const auto &family = record["CornerFamily"];
    CHECK(family["InterpolationRule"] == "linear");
    CHECK(family["Base"] == "convex-corner-110");
    REQUIRE(family["Nodes"].size() == 2);
    CHECK(family["Nodes"][0]["Name"] == "convex-corner-110");
    CHECK_THAT(family["Nodes"][0]["Weight"].get<double>(), WithinAbs(0.6, 1.0e-12));
    CHECK(family["Nodes"][1]["Name"] == "convex-corner-135");
    CHECK_THAT(family["Nodes"][1]["Weight"].get<double>(), WithinAbs(0.4, 1.0e-12));
    CHECK_THAT(family["ConnectivityAngleDegrees"].get<double>(),
               WithinAbs(connectivity, 1.0e-9));
    REQUIRE(family.contains("InterpolationFallback"));
    CHECK(family["InterpolationFallback"] ==
          corners.front()["Match"]["InterpolationFallback"]);
    REQUIRE(family.contains("BlendEigenvalues"));
    CHECK(family["BlendEigenvalues"]["DomainPositiveSemidefinite"] == true);

    // The operator on the fallback library: the linear runtime model (0.6 x the 110 node +
    // 0.4 x the 135 node = the nodes' common matrices) constructs and its three patches
    // read a fabricated surface energy within a factor two of the exact 90-degree patches.
    {
      IoData iodata(ConfigFor(variant_libraries.at(tag)), false);
      iodata.boundaries.cracked_attributes.insert(9);
      std::vector<std::unique_ptr<Mesh>> meshes;
      meshes.push_back(
          std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(*house_mesh)));
      LaplaceOperator laplace(iodata, meshes);
      SurfaceResponseOperator response(iodata, laplace);
      const auto result = response.GetElectrostaticResponse(ProjectedPotential(laplace));
      const auto per_patch = PerPatchEnergies(response, result);
      REQUIRE(per_patch.count("convex-corner-110@corner-angle120-linear") == 1);
      REQUIRE(per_patch.count("convex-corner-90") == 1);
      const double ninety = per_patch.at("convex-corner-90");
      const double interpolated = per_patch.at("convex-corner-110@corner-angle120-linear");
      CHECK(interpolated > 0.5 * ninety);
      CHECK(interpolated < 2.0 * ninety);
      for (const auto &contribution : result.model_contributions)
      {
        if (response.GetModelNames().at(contribution.model) ==
            "convex-corner-110@corner-angle120-linear")
        {
          CHECK_THAT(contribution.patch_count, WithinAbs(3.0, 1.0e-12));
        }
      }
    }
  }

  // (c) The bump on a PEC knot leaves the free block untouched: the cubic stays, recorded
  // PSD, no fallback.
  {
    const json manifest =
        Requirements(variant_libraries.at("bump-pec"), *house_mesh, "psd-bump-pec");
    const auto corners = CornerFeatures(manifest, 120.0);
    REQUIRE(corners.size() == 3);
    for (const auto &feature : corners)
    {
      REQUIRE(feature["Match"]["Status"] == "Matched");
      CHECK(feature["Match"]["Model"] == "convex-corner-110@corner-angle120-cubic");
      CHECK(!feature["Match"].contains("InterpolationFallback"));
      REQUIRE(feature["Match"].contains("BlendEigenvalues"));
      const auto &eigenvalues = feature["Match"]["BlendEigenvalues"];
      CHECK(eigenvalues["DomainPositiveSemidefinite"] == true);
      CHECK(eigenvalues["FabricatedMatrix"].get<double>() >= -tolerance);
      CHECK(eigenvalues["ThinMatrix"].get<double>() >= -tolerance);
    }
    const json record = CornerRecord(manifest, 120.0);
    const auto &family = record["CornerFamily"];
    CHECK(family["InterpolationRule"] == "cubic");
    CHECK(!family.contains("InterpolationFallback"));
    REQUIRE(family["Nodes"].size() == 4);
    for (std::size_t k = 0; k < node_angles.size(); k++)
    {
      CHECK_THAT(family["Nodes"][k]["Weight"].get<double>(),
                 WithinAbs(cubic_weights[k], 1.0e-12));
    }
  }

  // (d) The uniform family (the fixture's: identical matrices on every node) on the steep
  // house: the 112.5-degree cubic on 90 / 105 / 120 / 135 is unchanged (its Lagrange
  // weights to 1e-12), recorded PSD, no fallback.
  {
    const json manifest = Requirements(libraries.at("family"), *steep_mesh, "psd-uniform");
    const auto corners = CornerFeatures(manifest, 112.5);
    REQUIRE(corners.size() == 2);
    for (const auto &feature : corners)
    {
      REQUIRE(feature["Match"]["Status"] == "Matched");
      const std::string model = feature["Match"]["Model"].get<std::string>();
      CHECK(model.find("@corner-angle112.5-cubic") != std::string::npos);
      CHECK(!feature["Match"].contains("InterpolationFallback"));
      REQUIRE(feature["Match"].contains("BlendEigenvalues"));
      CHECK(feature["Match"]["BlendEigenvalues"]["DomainPositiveSemidefinite"] == true);
      CHECK(feature["Match"]["Note"].get<std::string>().find("PSD fallback") ==
            std::string::npos);
    }
    const json record = CornerRecord(manifest, 112.5);
    const auto &family = record["CornerFamily"];
    CHECK(family["InterpolationRule"] == "cubic");
    CHECK(!family.contains("InterpolationFallback"));
    REQUIRE(family["Nodes"].size() == 4);
    const std::vector<double> uniform_nodes = {90.0, 105.0, 120.0, 135.0};
    for (const auto &node : family["Nodes"])
    {
      const double node_angle = node["AngleDegrees"].get<double>();
      double expected = 1.0;
      for (const double other : uniform_nodes)
      {
        if (std::abs(other - node_angle) > 1.0e-6)
        {
          expected *= (112.5 - other) / (node_angle - other);
        }
      }
      CHECK_THAT(node["Weight"].get<double>(), WithinAbs(expected, 1.0e-12));
    }
  }
#endif
}

TEST_CASE("SurfaceResponseOperatorTranslationalStretchOwnership",
          "[surfaceresponseoperator][Serial]")
{
  // Decisions 224 / 236 / 242 / 252: a translational STRETCH (every longitudinal cell of
  // one feature stretch) strictly inside one spatial support's box is RECORDED with its
  // class — a Continuation (it continues a claim of the cluster through the claim cut by
  // the side's OWN edge: a cell on the claim's mesh segment, or parallel, a cell end on the
  // side's own edge (the cell end shifted by the provenance edge offset along AxisU)
  // abutting a claim end along the chain and transversely within the tolerance, AND
  // extending beyond that claim end; the double count of the coupon's straight
  // continuation) or Foreign (a model mismatch, not a double count) — never an
  // abort; a stack end adjacent to a cluster, whose first cells lie inside the box while
  // the stretch continues outside, is the ordinary stack-end configuration and records
  // nothing. Cells of a 3-cell portion along +x from the origin x = 0: [0, 1], [1, 2.5],
  // [2.5, 4] (mesh units); a pair's cells sit on its midline y with its own edge at
  // y + edge_offset (AxisU = +y).
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  auto Cell = [](int feature, int stretch, double begin, double end, double y = 0.0,
                 double edge_offset = 0.0)
  {
    Patch patch;
    patch.origin = {0.5 * (begin + end), y, 0.0};
    patch.axis_u = {0.0, 1.0, 0.0};
    patch.axis_v = {0.0, 0.0, 1.0};
    patch.axis_w = {1.0, 0.0, 0.0};
    patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
    patch.provenance.feature = feature;
    patch.provenance.stretch = stretch;
    patch.provenance.segment = 7;
    patch.provenance.edge_offset = edge_offset;
    return patch;
  };
  // A spatial support over x in [-3, 1.5] (its claims end at x = 0, the box reaches R = 1.5
  // beyond them), |y| <= 3, |z| <= 2; the cluster claims the edge y = 0 from x = -2.5 to 0
  // (on mesh segment 3) and the edge x = -2.5 from y = 0 to 1 (segment 5); the cells above
  // lie on mesh segment 7.
  const double R = 1.5;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  using Claim = Patch::Provenance::Claim;
  SpatialSupportBounds box;
  box.patch = 0;
  box.SetMeshAlignedBox({-3.0, -3.0, -2.0}, {1.5, 3.0, 2.0});
  box.claims = {Claim{3, {-2.5, 0.0, 0.0}, {0.0, 0.0, 0.0}},
                Claim{5, {-2.5, 0.0, 0.0}, {-2.5, 1.0, 0.0}}};
  SECTION("a stack end adjacent to the cluster records nothing")
  {
    const std::vector<Patch> patches = {Cell(4, 0, 0.0, 1.0), Cell(4, 0, 1.0, 2.5),
                                        Cell(4, 0, 2.5, 4.0)};
    CHECK(
        FindTranslationalStretchInsideSpatialSupport(patches, {box}, 3, tolerance).empty());
    // Two sides of a pair on one stretch index are judged by their own cells: the far side
    // outside the box keeps its stretch outside too.
    std::vector<Patch> sides = patches;
    sides.push_back(Cell(4, 0, 0.0, 1.0, 2.0));
    CHECK(FindTranslationalStretchInsideSpatialSupport(sides, {box}, 3, tolerance).empty());
  }
  SECTION("a stretch wholly inside the box on a claim's segment is its continuation")
  {
    // The claim boundary cut mesh segment 7 (a claim on it from x = -2.5 to 0): the stretch
    // beyond the cut is recorded as a Continuation whatever its lateral offset (the cells
    // of a pair sit on the pair's midline, here y = 0.5).
    std::vector<Patch> patches = {Cell(4, 0, 0.0, 1.0), Cell(4, 0, 1.0, 2.5),
                                  Cell(4, 0, 2.5, 4.0), Cell(4, 1, 0.3, 0.8, 0.5),
                                  Cell(4, 1, 0.8, 1.2, 0.5)};
    SpatialSupportBounds cut = box;
    cut.claims.push_back(Claim{7, {-2.5, 0.0, 0.0}, {0.0, 0.0, 0.0}});
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(patches, {cut}, 3, tolerance);
    REQUIRE(records.size() == 1);
    const auto &record = records.front();
    CHECK(record.feature == 4);
    CHECK(record.stretch == 1);
    CHECK(record.first_patch == 3);
    CHECK(record.patch_count == 2);
    CHECK(record.spatial_patch == 0);
    CHECK_THAT(record.length, WithinAbs(0.9, 1.0e-12));
    CHECK_THAT(record.lo[0], WithinAbs(0.3, 1.0e-12));
    CHECK_THAT(record.hi[0], WithinAbs(1.2, 1.0e-12));
    CHECK(record.continuation);
    // Without the cut segment among the claims the same stretch (0.3 past the claim end,
    // beyond the tolerance) is foreign.
    const auto foreign =
        FindTranslationalStretchInsideSpatialSupport(patches, {box}, 3, tolerance);
    REQUIRE(foreign.size() == 1);
    CHECK(!foreign.front().continuation);
  }
  SECTION("a stretch abutting a claim end along the chain is its continuation")
  {
    // The claim boundary snapped onto the mesh vertex at x = 0 (segment 3 ends there, the
    // stretch starts on segment 7): parallel, the side's own edge (a pair midline at
    // y = 0.5 whose own edge is y = 0: edge offset -0.5) abutting within 1e-3 R along and
    // across, every cell beyond the claim end -> Continuation; the pair's OTHER side (the
    // same midline cells, own edge y = 1, segment 8) is foreign (decision 252: never on
    // midline proximity alone), as is a perpendicular stretch starting there, a parallel
    // one 0.3 away along the chain, or one abutting the claim x = -2.5 along y but 3.4 away
    // from it transversely. A parallel stretch whose own edge is the claim x = -2.5 (cells
    // at x = -1.8, edge offset -0.7) lying BESIDE it over the claim's own range y in [0, 1]
    // (one end aligned with each claim end) is foreign: it does not extend through the
    // claim cut; the same stretch beyond the claim end (y in [1, 2]) is its continuation.
    const std::vector<Patch> abutting = {Cell(4, 1, 1.0e-4 * R, 0.5, 0.5, -0.5),
                                         Cell(4, 1, 0.5, 1.2, 0.5, -0.5)};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(abutting, {box}, 3, tolerance);
    REQUIRE(records.size() == 1);
    CHECK(records.front().continuation);
    CHECK_THAT(records.front().length, WithinAbs(1.2 - 1.0e-4 * R, 1.0e-12));
    std::vector<Patch> far_side = {Cell(4, 2, 1.0e-4 * R, 0.5, 0.5, 0.5),
                                   Cell(4, 2, 0.5, 1.2, 0.5, 0.5)};
    for (auto &patch : far_side)
    {
      patch.provenance.segment = 8;
    }
    const auto unclaimed =
        FindTranslationalStretchInsideSpatialSupport(far_side, {box}, 3, tolerance);
    REQUIRE(unclaimed.size() == 1);
    CHECK(!unclaimed.front().continuation);
    // The pre-252 criterion (the midline cells within R of the claim end, no edge identity)
    // would have called the far side a continuation too: with no edge offset the midline
    // itself is the own edge, 0.5 off the claim's line, foreign.
    const auto midline = FindTranslationalStretchInsideSpatialSupport(
        {Cell(4, 1, 1.0e-4 * R, 0.5, 0.5), Cell(4, 1, 0.5, 1.2, 0.5)}, {box}, 3, tolerance);
    REQUIRE(midline.size() == 1);
    CHECK(!midline.front().continuation);
    Patch perpendicular = Cell(4, 1, 0.0, 1.0);
    perpendicular.origin = {0.9, 0.5, 0.0};
    perpendicular.axis_w = {0.0, 1.0, 0.0};
    perpendicular.axis_u = {1.0, 0.0, 0.0};
    const auto turned =
        FindTranslationalStretchInsideSpatialSupport({perpendicular}, {box}, 3, tolerance);
    REQUIRE(turned.size() == 1);
    CHECK(!turned.front().continuation);
    perpendicular.origin = {-1.8, 0.5,
                            0.0};  // y in [0, 1] at x = -1.8: alongside the claim
    perpendicular.provenance.edge_offset = -0.7;  // the own edge is the claim x = -2.5
    const auto beside =
        FindTranslationalStretchInsideSpatialSupport({perpendicular}, {box}, 3, tolerance);
    REQUIRE(beside.size() == 1);
    CHECK(!beside.front().continuation);
    Patch beyond_cell = perpendicular;  // y in [1, 2] at x = -1.8: past the claim end y = 1
    beyond_cell.origin = {-1.8, 1.5, 0.0};
    const auto beyond =
        FindTranslationalStretchInsideSpatialSupport({beyond_cell}, {box}, 3, tolerance);
    REQUIRE(beyond.size() == 1);
    CHECK(beyond.front().continuation);
    CHECK_THAT(beyond.front().length, WithinAbs(1.0, 1.0e-12));
    // The same cells as the pair's other side (own edge x = -1.1, unclaimed) are foreign.
    Patch beyond_far_side = beyond_cell;
    beyond_far_side.provenance.edge_offset = 0.7;
    beyond_far_side.provenance.segment = 8;
    CHECK(!FindTranslationalStretchInsideSpatialSupport({beyond_far_side}, {box}, 3,
                                                        tolerance)
               .front()
               .continuation);
    // Starting within the tolerance before the claim end still counts as beyond it; a
    // stretch straddling the claim end (cells y in [0.7, 1] and [1, 1.7], one cell end
    // exactly on the claim end) reaches back alongside the claim and does not.
    beyond_cell.origin = {-1.8, 1.5 - 0.5e-3 * R, 0.0};
    CHECK(FindTranslationalStretchInsideSpatialSupport({beyond_cell}, {box}, 3, tolerance)
              .front()
              .continuation);
    Patch straddle_before = perpendicular, straddle_after = perpendicular;
    straddle_before.origin = {-1.8, 0.85, 0.0};
    straddle_before.longitudinal_cell = {-0.15, 0.15};
    straddle_after.origin = {-1.8, 1.35, 0.0};
    straddle_after.longitudinal_cell = {-0.35, 0.35};
    const auto straddle = FindTranslationalStretchInsideSpatialSupport(
        {straddle_before, straddle_after}, {box}, 3, tolerance);
    REQUIRE(straddle.size() == 1);
    CHECK_THAT(straddle.front().length, WithinAbs(1.0, 1.0e-12));
    CHECK(!straddle.front().continuation);
    // The direction test also applies to the x = 0 claim end: cells over x in [-1, 0] at
    // y = 0.5 (own edge y = 0) abut it but lie alongside the claim.
    const auto back = FindTranslationalStretchInsideSpatialSupport(
        {Cell(4, 1, -1.0, -0.4, 0.5, -0.5), Cell(4, 1, -0.4, 0.0, 0.5, -0.5)}, {box}, 3,
        tolerance);
    REQUIRE(back.size() == 1);
    CHECK(!back.front().continuation);
    const auto apart = FindTranslationalStretchInsideSpatialSupport(
        {Cell(4, 1, 0.3, 0.8, 0.5, -0.5), Cell(4, 1, 0.8, 1.2, 0.5, -0.5)}, {box}, 3,
        tolerance);
    REQUIRE(apart.size() == 1);
    CHECK(!apart.front().continuation);
  }
  SECTION("a stretch wholly inside the box off every claim is foreign")
  {
    const std::vector<Patch> patches = {Cell(4, 1, -2.0, -1.5, 0.5),
                                        Cell(4, 1, -1.5, -0.8, 0.5)};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(patches, {box}, 3, tolerance);
    REQUIRE(records.size() == 1);
    CHECK(records.front().feature == 4);
    CHECK(records.front().stretch == 1);
    CHECK_THAT(records.front().length, WithinAbs(1.2, 1.0e-12));
    CHECK(!records.front().continuation);
  }
  SECTION("every stretch inside is recorded, in (feature, stretch) order")
  {
    const std::vector<Patch> patches = {Cell(9, 0, -2.0, -1.0, 0.5), Cell(4, 2, 0.0, 1.2),
                                        Cell(4, 1, -1.0, -0.5, 1.5)};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(patches, {box}, 3, tolerance);
    REQUIRE(records.size() == 3);
    CHECK(records[0].feature == 4);
    CHECK(records[0].stretch == 1);
    CHECK(!records[0].continuation);
    CHECK(records[1].feature == 4);
    CHECK(records[1].stretch == 2);
    CHECK(records[1].continuation);
    CHECK(records[2].feature == 9);
    CHECK(records[2].stretch == 0);
    CHECK(!records[2].continuation);
  }
  SECTION("touching the box face is not inside")
  {
    const std::vector<Patch> patches = {Cell(4, 1, -2.0, -1.5), Cell(4, 1, -1.5, 1.5)};
    CHECK(
        FindTranslationalStretchInsideSpatialSupport(patches, {box}, 3, tolerance).empty());
  }
  SECTION("point-in-z and unattributed patches are never judged")
  {
    Patch spatial = Cell(5, 0, -1.0, -1.0);  // {0, 0} cell
    Patch explicit_patch = Cell(-1, -1, -2.0, -1.0);
    CHECK(FindTranslationalStretchInsideSpatialSupport({spatial, explicit_patch}, {box}, 3,
                                                       tolerance)
              .empty());
  }
}

TEST_CASE("SurfaceResponseOperatorContinuationOwnership",
          "[surfaceresponseoperator][Serial]")
{
  // Decisions 236 (2) / 244: the cells of a translational stretch that continues a
  // cluster's claim are owned by that coupon inside its box and clipped exactly at the box
  // face; foreign cells, cells outside the box and the stack-end cells of a stretch that
  // continues no claim are untouched; a cell on the continuations of two coupons is removed
  // once and attributed by the midpoint between the two continued claim ends. A pair's or
  // stack's side is owned only where its OWN edge continues the claim (decision 252). Cells
  // along +x on mesh segment 7 at y = 0 carry weight 0.1 x length (the weight is linear in
  // the cell length) and a Maxwell anchor at the origin; a pair's cells sit on its midline
  // y with the side's own edge at y + edge_offset (AxisU = +y).
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  auto Cell = [](int feature, int stretch, double begin, double end, double y = 0.0,
                 double edge_offset = 0.0)
  {
    Patch patch;
    patch.origin = {0.5 * (begin + end), y, 0.0};
    patch.axis_u = {0.0, 1.0, 0.0};
    patch.axis_v = {0.0, 0.0, 1.0};
    patch.axis_w = {1.0, 0.0, 0.0};
    patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
    patch.weight = 0.1 * (end - begin);
    patch.provenance.feature = feature;
    patch.provenance.stretch = stretch;
    patch.provenance.segment = 7;
    patch.provenance.edge_offset = edge_offset;
    patch.provenance.s0 = 0.0;
    patch.provenance.s1 = 4.0;
    patch.provenance.quadrature_weight = (end - begin) / 4.0;
    patch.maxwell_conductor_anchors = {patch.origin};
    return patch;
  };
  auto Same = [](const Patch &a, const Patch &b)
  {
    for (int d = 0; d < 3; d++)
    {
      CHECK_THAT(a.origin[d], WithinAbs(b.origin[d], 1.0e-12));
      CHECK_THAT(a.maxwell_conductor_anchors.front()[d],
                 WithinAbs(b.maxwell_conductor_anchors.front()[d], 1.0e-12));
    }
    CHECK_THAT(a.longitudinal_cell[0], WithinAbs(b.longitudinal_cell[0], 1.0e-12));
    CHECK_THAT(a.longitudinal_cell[1], WithinAbs(b.longitudinal_cell[1], 1.0e-12));
    CHECK_THAT(a.weight, WithinAbs(b.weight, 1.0e-12));
    CHECK_THAT(a.provenance.quadrature_weight,
               WithinAbs(b.provenance.quadrature_weight, 1.0e-12));
  };
  // The spatial support of the stretch-record case: box x in [-3, 1.5], |y| <= 3, |z| <= 2;
  // the cluster claims the edge y = 0 from x = -2.5 to 0 (segment 3) and the edge x = -2.5
  // from y = 0 to 1 (segment 5); its claim cut at x = 0 continues along +x to the face
  // x = 1.5 (R = 1.5).
  const double R = 1.5;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  using Claim = Patch::Provenance::Claim;
  SpatialSupportBounds box;
  box.patch = 0;
  box.SetMeshAlignedBox({-3.0, -3.0, -2.0}, {1.5, 3.0, 2.0});
  box.claims = {Claim{3, {-2.5, 0.0, 0.0}, {0.0, 0.0, 0.0}},
                Claim{5, {-2.5, 0.0, 0.0}, {-2.5, 1.0, 0.0}}};
  SECTION("a continuation cell wholly inside the box keeps weight 0")
  {
    std::vector<Patch> patches = {Cell(4, 0, 0.0, 1.0), Cell(4, 0, 1.0, 1.4)};
    const auto ownership = ApplyContinuationOwnership(patches, {box}, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 2);
    CHECK(ownership.wholly_owned_cells == 2);
    CHECK(ownership.clipped_cells == 0);
    CHECK(ownership.shared_cells == 0);
    CHECK_THAT(ownership.owned_length, WithinAbs(1.4, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(1.4, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(4, 0, std::size_t{0})),
               WithinAbs(1.4, 1.0e-12));
    for (const auto &patch : patches)
    {
      CHECK(patch.weight == 0.0);
      CHECK(patch.provenance.quadrature_weight == 0.0);
      CHECK(patch.longitudinal_cell == std::array<double, 2>{0.0, 0.0});
    }
    CHECK(ownership.cells[0].owners == std::vector<std::size_t>{0});
    CHECK_THAT(ownership.cells[0].attributed.front(), WithinAbs(1.0, 1.0e-12));
    CHECK_THAT(ownership.cells[1].owned_length, WithinAbs(0.4, 1.0e-12));
  }
  SECTION("a straddling cell keeps exactly its fraction outside, as a cell of the kept "
          "interval")
  {
    std::vector<Patch> patches = {Cell(4, 0, 0.0, 1.0), Cell(4, 0, 1.0, 2.5),
                                  Cell(4, 0, 2.5, 4.0)};
    const auto before = patches;
    const auto ownership = ApplyContinuationOwnership(patches, {box}, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 2);
    CHECK(ownership.wholly_owned_cells == 1);
    CHECK(ownership.clipped_cells == 1);
    CHECK_THAT(ownership.owned_length, WithinAbs(1.5, 1.0e-12));
    CHECK(ownership.cells[1].patch == 1);
    CHECK_THAT(ownership.cells[1].owned_length, WithinAbs(0.5, 1.0e-12));
    CHECK_THAT(ownership.cells[1].cell_length, WithinAbs(1.5, 1.0e-12));
    // The clipped cell [1, 2.5] keeps [1.5, 2.5]: weight x 1 / 1.5, origin at x = 2, the
    // cell symmetric about it, the quadrature weight scaled alike, the anchor moved with
    // the origin — identical to a cell built directly on [1.5, 2.5].
    Same(patches[1], Cell(4, 0, 1.5, 2.5));
    CHECK_THAT(patches[1].weight, WithinAbs(before[1].weight / 1.5, 1.0e-12));
    CHECK_THAT(patches[1].provenance.quadrature_weight,
               WithinAbs(before[1].provenance.quadrature_weight / 1.5, 1.0e-12));
    CHECK(patches[1].provenance.s0 == before[1].provenance.s0);
    CHECK(patches[1].provenance.s1 == before[1].provenance.s1);
    // (iv) The cell beyond the box is untouched.
    Same(patches[2], before[2]);
    // Idempotent: the placed cells are owned no further.
    auto again = patches;
    const auto repeat = ApplyContinuationOwnership(again, {box}, 3, tolerance, R);
    CHECK(repeat.owned_length == 0.0);
    Same(again[1], patches[1]);
    // (v) Energy consistency: the correction is additive in the weights, so the removed
    // weight is exactly the owned fraction of every owned cell, once.
    double removed = 0.0, expected = 0.0;
    for (std::size_t i = 0; i < patches.size(); i++)
    {
      removed += before[i].weight - patches[i].weight;
    }
    for (const auto &cell : ownership.cells)
    {
      expected += before[cell.patch].weight * cell.owned_length / cell.cell_length;
    }
    CHECK_THAT(removed, WithinAbs(expected, 1.0e-12));
    CHECK_THAT(removed, WithinAbs(0.1 * 1.5, 1.0e-12));
  }
  SECTION("a foreign cell inside the box is unchanged")
  {
    // Off every claim (y = 2, x in [-2, -0.8]) and alongside the claim x = -2.5 over its
    // own range (x = -1.8, y in [0, 1]): foreign, untouched.
    Patch beside = Cell(4, 2, 0.0, 1.0);
    beside.origin = {-1.8, 0.5, 0.0};
    beside.axis_w = {0.0, 1.0, 0.0};
    beside.axis_u = {1.0, 0.0, 0.0};
    beside.maxwell_conductor_anchors = {beside.origin};
    std::vector<Patch> patches = {Cell(4, 1, -2.0, -1.5, 2.0), Cell(4, 1, -1.5, -0.8, 2.0),
                                  beside};
    const auto before = patches;
    const auto ownership = ApplyContinuationOwnership(patches, {box}, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    CHECK(ownership.owned_length == 0.0);
    for (std::size_t i = 0; i < patches.size(); i++)
    {
      Same(patches[i], before[i]);
    }
  }
  SECTION("a stack end adjacent to the cluster is owned up to the face, unchanged beyond")
  {
    // The stack's cells sit on its first side y = 0.5; the side whose own edge is the
    // claimed edge y = 0 (edge offset -0.5) continues the claim through its cut (abutting
    // x = 0): owned inside the box; the cells past the face keep their patches. A
    // perpendicular stretch starting at the claim end continues nothing and keeps its
    // first cell inside the box.
    Patch perpendicular = Cell(5, 0, 0.0, 1.0);
    perpendicular.origin = {0.0, 0.5, 0.0};
    perpendicular.axis_w = {0.0, 1.0, 0.0};
    perpendicular.axis_u = {1.0, 0.0, 0.0};
    perpendicular.maxwell_conductor_anchors = {perpendicular.origin};
    std::vector<Patch> patches = {
        Cell(4, 0, 0.0, 1.0, 0.5, -0.5), Cell(4, 0, 1.0, 2.5, 0.5, -0.5),
        Cell(4, 0, 2.5, 4.0, 0.5, -0.5), Cell(4, 0, 4.0, 5.0, 0.5, -0.5), perpendicular};
    const auto before = patches;
    const auto ownership = ApplyContinuationOwnership(patches, {box}, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 2);
    CHECK_THAT(ownership.owned_length, WithinAbs(1.5, 1.0e-12));
    CHECK(patches[0].weight == 0.0);
    Same(patches[1], Cell(4, 0, 1.5, 2.5, 0.5, -0.5));
    Same(patches[2], before[2]);
    Same(patches[3], before[3]);
    Same(patches[4], before[4]);
  }
  SECTION("a pair with one edge claimed: the claimed side owned, the other side untouched")
  {
    // A pair of separation 1 whose both sides' cells sit on the midline y = 0.5 beyond the
    // claim end x = 0: side 0's own edge is the claimed edge y = 0 (segment 7 continues
    // segment 3 at the mesh vertex x = 0; edge offset -0.5), side 1's own edge y = 1
    // (segment 8, edge offset +0.5) is not claimed. Decision 252: side 0 is owned inside
    // the box (its first cell wholly, its second clipped at the face x = 1.5), side 1's
    // cells stay whole although they abut the same claim end within R — the coupon's
    // twins do not carry that edge. The removed weight is side 0's owned fraction only.
    std::vector<Patch> patches = {
        Cell(4, 0, 0.0, 1.0, 0.5, -0.5), Cell(4, 0, 1.0, 2.5, 0.5, -0.5),
        Cell(4, 1, 0.0, 1.0, 0.5, 0.5), Cell(4, 1, 1.0, 2.5, 0.5, 0.5)};
    patches[2].provenance.segment = patches[3].provenance.segment = 8;
    const auto before = patches;
    const auto ownership = ApplyContinuationOwnership(patches, {box}, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 2);
    CHECK(ownership.cells[0].patch == 0);
    CHECK(ownership.cells[1].patch == 1);
    CHECK(ownership.wholly_owned_cells == 1);
    CHECK(ownership.clipped_cells == 1);
    CHECK_THAT(ownership.owned_length, WithinAbs(1.5, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(4, 0, std::size_t{0})),
               WithinAbs(1.5, 1.0e-12));
    CHECK(ownership.owned_by_stretch.count(std::make_tuple(4, 1, std::size_t{0})) == 0);
    CHECK(patches[0].weight == 0.0);
    Same(patches[1], Cell(4, 0, 1.5, 2.5, 0.5, -0.5));
    Same(patches[2], before[2]);
    Same(patches[3], before[3]);
    double removed = 0.0;
    for (std::size_t i = 0; i < patches.size(); i++)
    {
      removed += before[i].weight - patches[i].weight;
    }
    CHECK_THAT(removed, WithinAbs(0.1 * 1.5, 1.0e-12));
    // The record agrees (one classifier): side 0 wholly inside is a Continuation, side 1
    // Foreign.
    const std::vector<Patch> inside = {Cell(4, 0, 0.0, 1.0, 0.5, -0.5),
                                       Cell(4, 1, 0.0, 1.0, 0.5, 0.5)};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(inside, {box}, 3, tolerance);
    REQUIRE(records.size() == 2);
    CHECK(records[0].stretch == 0);
    CHECK(records[0].continuation);
    CHECK(records[1].stretch == 1);
    CHECK(!records[1].continuation);
    // The segment branch is the own edge too: side 1 on the claimed segment 3 (a claim cut
    // mid-segment) is owned whatever its offset.
    std::vector<Patch> on_claimed_segment = {Cell(4, 1, 0.0, 1.0, 0.5, 0.5)};
    on_claimed_segment[0].provenance.segment = 3;
    CHECK_THAT(
        ApplyContinuationOwnership(on_claimed_segment, {box}, 3, tolerance, R).owned_length,
        WithinAbs(1.0, 1.0e-12));
  }
  SECTION("fresh and cache-round-tripped patches classify identically")
  {
    // The geometry cache (version 10) carries the mesh segment and the own-edge offset of
    // every patch with the cluster patch's claims, support box and chain: the ownership on
    // the cached patches is
    // the ownership on the fresh ones (a cache without the segment would send every
    // stretch through the abutment branch; without the offset every pair side would be
    // judged on its midline).
    test::SharedTempDir temp;
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.matching_radius = R;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "gap";
    data.models.back().fabricated_matrix = "fabricated.csv";
    data.models.back().thin_matrix = "thin.csv";
    data.models.back().basis_points = "points.csv";
    data.models.emplace_back().idx = 2;
    data.models.back().name = "cluster";
    data.models.back().fabricated_matrix = "fabricated.csv";
    data.models.back().thin_matrix = "thin.csv";
    data.models.back().basis_points = "points.csv";
    data.models.back().spatial_basis = true;
    data.patches = {Cell(4, 0, 0.0, 1.0, 0.5, -0.5), Cell(4, 0, 1.0, 2.5, 0.5, -0.5),
                    Cell(4, 1, 0.0, 1.0, 0.5, 0.5),  Cell(4, 1, 1.0, 2.5, 0.5, 0.5),
                    Cell(4, 2, 0.3, 0.8, 0.5, 0.5),  Patch{}};
    for (auto &patch : data.patches)
    {
      patch.model = 1;
    }
    data.patches[2].provenance.segment = data.patches[3].provenance.segment = 8;
    data.patches[4].provenance.segment = 3;
    data.patches.back().model = 2;
    data.patches.back().provenance.feature = 8;
    data.patches.back().provenance.claims = box.claims;
    // A contract-3 model's support box and chain (rule B4) ride along in the cache (v7).
    data.patches.back().provenance.has_support_box = true;
    data.patches.back().provenance.support_box = {-2.0, -2.0, 1.0, 2.0};
    data.patches.back().provenance.chain = {{0.0, 0.0, 1.0, 0.0}, {-1.5, 0.0, -1.5, 1.0}};
    // The Chain: false context pieces (ForeignEdges, decision 553) ride along (v15).
    data.patches.back().provenance.foreign = {{0.4, 1.2, 0.9, 1.2}};
    // A legacy-contract alias record (USER decision 283) rides along in the cache.
    data.legacy_contract = {{"legacy-model",
                             std::string(64, 'a'),
                             std::string(64, 'b'),
                             "unit test: USER decision 283",
                             {8, 12}}};
    const auto cache_path = temp.temp_dir / "response-geometry-ownership.json";
    WriteResponseGeometryCache(cache_path, data);
    const auto cached = ReadResponseGeometryCache(cache_path, data);
    REQUIRE(cached.patches.size() == data.patches.size());
    REQUIRE(cached.legacy_contract.size() == 1);
    CHECK(cached.legacy_contract.front().model == "legacy-model");
    CHECK(cached.legacy_contract.front().key == std::string(64, 'a'));
    CHECK(cached.legacy_contract.front().context_digest == std::string(64, 'b'));
    CHECK(cached.legacy_contract.front().reason == "unit test: USER decision 283");
    CHECK(cached.legacy_contract.front().features == std::vector<int>{8, 12});
    for (std::size_t i = 0; i < data.patches.size(); i++)
    {
      CHECK(cached.patches[i].provenance.feature == data.patches[i].provenance.feature);
      CHECK(cached.patches[i].provenance.segment == data.patches[i].provenance.segment);
      CHECK(cached.patches[i].provenance.stretch == data.patches[i].provenance.stretch);
      CHECK(cached.patches[i].provenance.edge_offset ==
            data.patches[i].provenance.edge_offset);
      CHECK(cached.patches[i].provenance.claims.size() ==
            data.patches[i].provenance.claims.size());
      CHECK(cached.patches[i].provenance.has_support_box ==
            data.patches[i].provenance.has_support_box);
      CHECK(cached.patches[i].provenance.support_box ==
            data.patches[i].provenance.support_box);
      CHECK(cached.patches[i].provenance.chain == data.patches[i].provenance.chain);
      CHECK(cached.patches[i].provenance.foreign == data.patches[i].provenance.foreign);
    }
    const auto fresh_records =
        FindTranslationalStretchInsideSpatialSupport(data.patches, {box}, 3, tolerance);
    const auto cached_records =
        FindTranslationalStretchInsideSpatialSupport(cached.patches, {box}, 3, tolerance);
    REQUIRE(fresh_records.size() == 1);  // stretch 2 wholly inside, on the claimed segment
    CHECK(fresh_records.front().continuation);
    REQUIRE(cached_records.size() == fresh_records.size());
    CHECK(cached_records.front().continuation == fresh_records.front().continuation);
    auto fresh = data.patches, reloaded = cached.patches;
    const auto fresh_ownership = ApplyContinuationOwnership(fresh, {box}, 3, tolerance, R);
    const auto cached_ownership =
        ApplyContinuationOwnership(reloaded, {box}, 3, tolerance, R);
    CHECK_THAT(fresh_ownership.owned_length, WithinAbs(1.5 + 0.5, 1.0e-12));
    CHECK_THAT(cached_ownership.owned_length,
               WithinAbs(fresh_ownership.owned_length, 1.0e-12));
    REQUIRE(cached_ownership.cells.size() == fresh_ownership.cells.size());
    for (std::size_t i = 0; i < fresh_ownership.cells.size(); i++)
    {
      CHECK(cached_ownership.cells[i].patch == fresh_ownership.cells[i].patch);
      CHECK_THAT(cached_ownership.cells[i].owned_length,
                 WithinAbs(fresh_ownership.cells[i].owned_length, 1.0e-12));
    }
    for (std::size_t i = 0; i < fresh.size(); i++)
    {
      CHECK_THAT(reloaded[i].weight, WithinAbs(fresh[i].weight, 1.0e-12));
    }
    // A version-6 cache (no support box, no chain) is refused.
    std::ifstream input(cache_path);
    nlohmann::json stale = nlohmann::json::parse(input);
    input.close();
    CHECK(stale["Version"] == 25);
    stale["Version"] = 6;
    const auto stale_path = temp.temp_dir / "response-geometry-ownership-stale.json";
    {
      std::ofstream output(stale_path);
      output << stale.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(stale_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 6"));
    // A version-13 cache — main's schema before the fillet merge (decision 512's Identical
    // flags WITHOUT decision 511's corner-arm extension records; decision 527) — is refused
    // by the version message, never misread for its missing records.
    nlohmann::json thirteen = stale;
    thirteen["Version"] = 13;
    thirteen.erase("CornerArmExtensions");
    const auto thirteen_path = temp.temp_dir / "response-geometry-ownership-v13.json";
    {
      std::ofstream output(thirteen_path);
      output << thirteen.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(thirteen_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 13") &&
                          Catch::Matchers::ContainsSubstring("version 22"));
    // Two version-14 caches existed before the fillet merge (decision 552 (3), the 527
    // rule): main's (the decision-537 own-cell pre-image WITHOUT the corner-arm extension
    // records) and the fillet lane's (the extension records WITHOUT the own-cell
    // pre-image). Both are refused by the version message, never misread for their
    // missing records.
    nlohmann::json main_fourteen = stale;
    main_fourteen["Version"] = 14;
    main_fourteen.erase("CornerArmExtensions");
    nlohmann::json fillet_fourteen = stale;
    fillet_fourteen["Version"] = 14;
    for (auto &patch : fillet_fourteen["Patches"])
    {
      patch.erase("OwnCell");
    }
    for (const auto &[name, fourteen] :
         {std::pair<const char *, const nlohmann::json &>{"main", main_fourteen},
          std::pair<const char *, const nlohmann::json &>{"fillet", fillet_fourteen}})
    {
      const auto fourteen_path = temp.temp_dir / ("response-geometry-ownership-v14-" +
                                                  std::string(name) + ".json");
      {
        std::ofstream output(fourteen_path);
        output << fourteen.dump(2) << "\n";
      }
      CHECK_THROWS_WITH(ReadResponseGeometryCache(fourteen_path, data),
                        Catch::Matchers::ContainsSubstring("cache version 14") &&
                            Catch::Matchers::ContainsSubstring("version 22"));
    }
    // Two version-15 caches existed before the foreign-context merge (decision 559 (3), the
    // 527 rule): main's (the stacks + fillet additions of decision 552 (3) WITHOUT the
    // Chain: false `Foreign` pieces of every spatial patch) and the foreign-context lane's
    // (the `Foreign` pieces WITHOUT the corner-arm extension records). Both are refused by
    // the version message, never misread for their missing records.
    nlohmann::json main_fifteen = stale;
    main_fifteen["Version"] = 15;
    for (auto &patch : main_fifteen["Patches"])
    {
      patch.erase("Foreign");
    }
    nlohmann::json foreign_fifteen = stale;
    foreign_fifteen["Version"] = 15;
    foreign_fifteen.erase("CornerArmExtensions");
    for (const auto &[name, fifteen] :
         {std::pair<const char *, const nlohmann::json &>{"main", main_fifteen},
          std::pair<const char *, const nlohmann::json &>{"foreign", foreign_fifteen}})
    {
      const auto fifteen_path = temp.temp_dir / ("response-geometry-ownership-v15-" +
                                                 std::string(name) + ".json");
      {
        std::ofstream output(fifteen_path);
        output << fifteen.dump(2) << "\n";
      }
      CHECK_THROWS_WITH(ReadResponseGeometryCache(fifteen_path, data),
                        Catch::Matchers::ContainsSubstring("cache version 15") &&
                            Catch::Matchers::ContainsSubstring("version 22"));
    }
    // A version-16 cache (main before the mirror-formed contract merge: no
    // MirrorFormedTopology / MirrorReach / MirrorEdgeWeights on the patches, decision 557
    // (4)) is refused by the version message, never misread for its missing records.
    nlohmann::json sixteen = stale;
    sixteen["Version"] = 16;
    for (auto &patch : sixteen["Patches"])
    {
      patch.erase("MirrorFormedTopology");
      patch.erase("MirrorReach");
      patch.erase("MirrorEdgeWeights");
    }
    const auto sixteen_path = temp.temp_dir / "response-geometry-ownership-v16.json";
    {
      std::ofstream output(sixteen_path);
      output << sixteen.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(sixteen_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 16") &&
                          Catch::Matchers::ContainsSubstring("version 22"));
    // A version-17 cache (main before the probe-snap lane: no ProbeSnaps on the patches,
    // decision 611 (2)) is refused by the version message, never misread for its missing
    // records.
    nlohmann::json seventeen = stale;
    seventeen["Version"] = 17;
    for (auto &patch : seventeen["Patches"])
    {
      patch.erase("ProbeSnaps");
    }
    const auto seventeen_path = temp.temp_dir / "response-geometry-ownership-v17.json";
    {
      std::ofstream output(seventeen_path);
      output << seventeen.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(seventeen_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 17") &&
                          Catch::Matchers::ContainsSubstring("version 22"));
    // A version-18 cache (main before decision 774: the same schema as version 19, but a
    // mirror-formed coupon's image-side probes recorded un-snapped) is refused by the
    // version message (decision 781; the 527 rule), never read for its stale ProbeSnaps.
    nlohmann::json eighteen = stale;
    eighteen["Version"] = 18;
    const auto eighteen_path = temp.temp_dir / "response-geometry-ownership-v18.json";
    {
      std::ofstream output(eighteen_path);
      output << eighteen.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(eighteen_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 18") &&
                          Catch::Matchers::ContainsSubstring("version 22"));
    // A version-19 cache (main before the T5 excluded-corner containment rule: the same
    // schema, but written by a binary that places the UNGROWN model of a cluster the T5
    // binary grows once a library carries the grown model) is refused by the version
    // message (decision 972; the 527 / 781 merge-order rule), never read for its stale
    // placement.
    nlohmann::json nineteen = stale;
    nineteen["Version"] = 19;
    const auto nineteen_path = temp.temp_dir / "response-geometry-ownership-v19.json";
    {
      std::ofstream output(nineteen_path);
      output << nineteen.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(nineteen_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 19") &&
                          Catch::Matchers::ContainsSubstring("version 22"));
    // A version-20 cache (main before the idfix identification round: the same schema, but
    // written by a binary that places two corner patches where the oriented SAT
    // vertex-vertex rule forms one RAW cluster, and no patch where a near-matched model is
    // placed) is refused by the version message (decision 1087; the 527 / 781 merge-order
    // rule), never read for its stale placement.
    nlohmann::json twenty = stale;
    twenty["Version"] = 20;
    const auto twenty_path = temp.temp_dir / "response-geometry-ownership-v20.json";
    {
      std::ofstream output(twenty_path);
      output << twenty.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(
        ReadResponseGeometryCache(twenty_path, data),
        Catch::Matchers::ContainsSubstring("cache version 20") &&
            Catch::Matchers::ContainsSubstring("version 22") &&
            Catch::Matchers::ContainsSubstring("separating-axis") &&
            Catch::Matchers::ContainsSubstring("conductor-consistency probes"));
    // A version-21 cache (EITHER idfix lane's pre-merge binary) is refused by the version
    // message (the 527 / 1064 (3) / 1087 merge-order rule): the merged binary writes 22.
    nlohmann::json twenty_one = stale;
    twenty_one["Version"] = 21;
    const auto twenty_one_path = temp.temp_dir / "response-geometry-ownership-v21.json";
    {
      std::ofstream output(twenty_one_path);
      output << twenty_one.dump(2) << "\n";
    }
    CHECK_THROWS_WITH(ReadResponseGeometryCache(twenty_one_path, data),
                      Catch::Matchers::ContainsSubstring("cache version 21") &&
                          Catch::Matchers::ContainsSubstring("version 22") &&
                          Catch::Matchers::ContainsSubstring("BOTH idfix lanes"));
  }
  SECTION("vertex ownership (rule B4): a corner patch on a chain piece end inside a "
          "contract-3 box is owned once; interior chain points, other planes, other boxes "
          "and legacy models are not")
  {
    // The contract-3 support in its local frame (units of R = 1.5): box x in [-2, 1],
    // y in [-2, 2]; the chain runs from the claim cut (0, 0) along +x to the device corner
    // (0.6, 0) and up to the face (0.6, 2). The spatial patch frame is the identity about
    // the origin; a second support (patch 1) has its frame origin 0.9 R further along x
    // and its own chain reaching the SAME device corner (local (-0.3, 0)), so the corner
    // lies on a chain end inside both boxes.
    auto Spatial = [&](double shift_x, std::vector<std::array<double, 4>> chain)
    {
      Patch patch;
      patch.origin = {shift_x * R, 0.0, 0.0};
      patch.axis_u = {1.0, 0.0, 0.0};
      patch.axis_v = {0.0, 1.0, 0.0};
      patch.axis_w = {0.0, 0.0, 1.0};
      patch.weight = 1.0;
      patch.provenance.feature = 8;
      patch.provenance.claims = box.claims;
      patch.provenance.has_support_box = true;
      patch.provenance.support_box = {-2.0, -2.0, 1.0, 2.0};
      patch.provenance.chain = std::move(chain);
      return patch;
    };
    const std::vector<std::array<double, 4>> chain_a = {{0.0, 0.0, 0.6, 0.0},
                                                        {0.6, 0.0, 0.6, 2.0}};
    const std::vector<std::array<double, 4>> chain_b = {{-0.9, 0.0, -0.3, 0.0},
                                                        {-0.3, 0.0, -0.3, 2.0}};
    auto Corner = [&](int feature, double x, double y, double z = 0.0)
    {
      Patch patch;
      patch.origin = {x * R, y * R, z * R};
      patch.axis_u = {1.0, 0.0, 0.0};
      patch.axis_v = {0.0, 1.0, 0.0};
      patch.axis_w = {0.0, 0.0, 1.0};
      patch.weight = 1.0;
      patch.provenance.feature = feature;
      return patch;
    };
    std::vector<Patch> patches = {Spatial(0.0, chain_a),     Spatial(0.9, chain_b),
                                  Corner(20, 0.6, 0.0),       // the chain corner (both)
                                  Corner(21, 0.3, 0.0),       // on a chain piece interior
                                  Corner(22, 0.6, 0.0, 0.5),  // another plane
                                  Corner(23, 0.6, 2.4),       // outside both boxes
                                  Corner(24, 1.5, 0.0)};      // inside box B, off its chain
    std::vector<SpatialSupportBounds> supports;
    for (std::size_t i = 0; i < 2; i++)
    {
      SpatialSupportBounds support = box;
      support.patch = i;
      support.has_support_box = true;
      support.support_box = patches[i].provenance.support_box;
      support.chain = patches[i].provenance.chain;
      supports.push_back(support);
    }
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    REQUIRE(ownership.vertices.size() == 1);
    CHECK(ownership.shared_vertices == 1);
    const auto &shared = ownership.vertices[0];
    CHECK(shared.patch == 2);
    CHECK(shared.feature == 20);
    CHECK(shared.owners == std::vector<std::size_t>{0, 1});
    CHECK_THAT(shared.face_distance_over_r, WithinAbs(0.4, 1.0e-12));  // to x = 1
    CHECK(shared.arm_outside_box);
    CHECK_THAT(shared.lost_arm_length_over_r, WithinAbs(0.6, 1.0e-12));  // R - 0.4 R
    CHECK_THAT(patches[2].weight, WithinAbs(0.0, 1.0e-15));
    for (const std::size_t untouched : {3, 4, 5, 6})
    {
      CHECK_THAT(patches[untouched].weight, WithinAbs(1.0, 1.0e-15));
    }
    // Idempotent: a second pass owns nothing more (weight-0 patches are skipped).
    const auto repeat = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    CHECK(repeat.vertices.empty());
    // A legacy (claims-only) support owns no vertex.
    std::vector<Patch> legacy = {Spatial(0.0, chain_a), Corner(20, 0.6, 0.0)};
    legacy[0].provenance.has_support_box = false;
    legacy[0].provenance.chain.clear();
    std::vector<SpatialSupportBounds> legacy_supports = {box};
    CHECK(ApplyContinuationOwnership(legacy, legacy_supports, 3, tolerance, R)
              .vertices.empty());
    CHECK_THAT(legacy[1].weight, WithinAbs(1.0, 1.0e-15));
    // The Diagnostics entry lists the records with Kind Vertex.
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.matching_radius = R;
    data.models.emplace_back().idx = 0;
    data.models.back().name = "cluster";
    data.models.back().spatial_basis = true;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "corner";
    for (auto &patch : patches)
    {
      patch.model = patch.provenance.has_support_box ? 0 : 1;
    }
    data.patches = patches;
    const auto record = DescribeContinuationOwnership(ownership, supports, data, 1.0);
    CHECK(record["Vertices"]["Count"] == 1);
    CHECK(record["Vertices"]["Shared"] == 1);
    CHECK(record["Vertices"]["Records"][0]["Kind"] == "Vertex");
    CHECK(record["Vertices"]["Records"][0]["Owners"].size() == 2);
    CHECK(record["Vertices"]["Records"][0]["ArmOutsideBox"] == true);
    CHECK_THAT(record["Vertices"]["Records"][0]["LostArmLengthOverR"].get<double>(),
               WithinAbs(0.6, 1.0e-12));
  }
  SECTION("a cell on the continuations of two coupons is removed once, attributed by the "
          "midpoint between the claim ends")
  {
    // A second cluster whose box spans x in [0.5, 6] claims the edge y = 0 from x = 2 to 4
    // (segment 9): the bridge x in [0, 2] continues both claims (A's end x = 0 and B's end
    // x = 2); the cell [1, 2] lies inside both boxes, the cell [0, 1] inside A wholly and
    // inside B over [0.5, 1]. Both are removed wholly (the complement of every owning box),
    // once; the attribution splits at the midpoint x = 1 between the claim ends: A owns
    // [0, 1], B owns [1, 2]. The cell [4, 5] beyond B's claim is B's continuation on the
    // far side, inside B's box only.
    SpatialSupportBounds other;
    other.patch = 9;
    other.SetMeshAlignedBox({0.5, -3.0, -2.0}, {6.0, 3.0, 2.0});
    other.claims = {Claim{9, {2.0, 0.0, 0.0}, {4.0, 0.0, 0.0}},
                    Claim{11, {4.0, 0.0, 0.0}, {4.0, 1.0, 0.0}}};
    std::vector<Patch> patches = {Cell(4, 0, 0.0, 1.0), Cell(4, 0, 1.0, 2.0),
                                  Cell(6, 0, 4.0, 5.0), Cell(6, 0, 5.0, 7.0)};
    const auto before = patches;
    const auto ownership =
        ApplyContinuationOwnership(patches, {box, other}, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 4);
    CHECK(ownership.shared_cells == 2);
    CHECK_THAT(ownership.shared_length, WithinAbs(2.0, 1.0e-12));
    CHECK_THAT(ownership.owned_length, WithinAbs(2.0 + 1.0 + 1.0, 1.0e-12));
    CHECK(patches[0].weight == 0.0);
    CHECK(patches[1].weight == 0.0);
    CHECK(patches[2].weight == 0.0);
    Same(patches[3], Cell(6, 0, 6.0, 7.0));
    CHECK(ownership.cells[0].owners == std::vector<std::size_t>{0, 9});
    CHECK_THAT(ownership.cells[0].attributed[0], WithinAbs(1.0, 1.0e-12));
    CHECK_THAT(ownership.cells[0].attributed[1], WithinAbs(0.0, 1.0e-12));
    CHECK(ownership.cells[1].owners == std::vector<std::size_t>{0, 9});
    CHECK_THAT(ownership.cells[1].attributed[0], WithinAbs(0.0, 1.0e-12));
    CHECK_THAT(ownership.cells[1].attributed[1], WithinAbs(1.0, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(1.0, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(9), WithinAbs(1.0 + 2.0, 1.0e-12));
    // The removed weight equals the owned fraction of every owned cell, once.
    double removed = 0.0, expected = 0.0;
    for (std::size_t i = 0; i < patches.size(); i++)
    {
      removed += before[i].weight - patches[i].weight;
    }
    for (const auto &cell : ownership.cells)
    {
      expected += before[cell.patch].weight * cell.owned_length / cell.cell_length;
    }
    CHECK_THAT(removed, WithinAbs(expected, 1.0e-12));
    CHECK_THAT(removed, WithinAbs(0.1 * 4.0, 1.0e-12));
  }
  SECTION("the stretch record carries the owned length per record and in total")
  {
    // The 0.9-long stretch 1 lies wholly inside the box on the claim's own segment 3 (a
    // claim cut mid-segment); stretch 0 straddles the face. The spatial patch is patch 4.
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "isolated-edge";
    data.models.emplace_back().idx = 2;
    data.models.back().name = "cluster";
    data.models.back().spatial_basis = true;
    data.patches = {Cell(4, 0, 0.0, 1.0), Cell(4, 0, 1.0, 2.5), Cell(4, 1, 0.3, 0.8, 0.5),
                    Cell(4, 1, 0.8, 1.2, 0.5), Patch{}};
    for (auto &patch : data.patches)
    {
      patch.model = 1;
    }
    data.patches[2].provenance.segment = data.patches[3].provenance.segment = 3;
    data.patches.back().model = 2;
    data.patches.back().provenance.feature = 8;
    SpatialSupportBounds spatial = box;
    spatial.patch = 4;
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(data.patches, {spatial}, 3, tolerance);
    REQUIRE(records.size() == 1);
    CHECK(records.front().continuation);
    const auto ownership =
        ApplyContinuationOwnership(data.patches, {spatial}, 3, tolerance, R);
    const auto description = DescribeTranslationalOwnershipRecords(records, {spatial}, data,
                                                                   2.0, {}, &ownership);
    CHECK_THAT(description["OwnedLength"].get<double>(), WithinAbs(2.0 * 0.9, 1.0e-12));
    CHECK_THAT(description["OwnedLengthTotal"].get<double>(),
               WithinAbs(2.0 * (0.9 + 1.5), 1.0e-12));
    CHECK_THAT(description["Records"][0]["OwnedLength"].get<double>(),
               WithinAbs(2.0 * 0.9, 1.0e-12));
    const auto summary = DescribeContinuationOwnership(ownership, {spatial}, data, 2.0);
    CHECK(summary["Cells"] == 4);
    CHECK(summary["WhollyOwnedCells"] == 3);
    CHECK(summary["ClippedCells"] == 1);
    CHECK_THAT(summary["OwnedLength"].get<double>(), WithinAbs(2.0 * 2.4, 1.0e-12));
    CHECK(summary["BySupport"][0]["SpatialPatch"] == 4);
    CHECK(summary["BySupport"][0]["SpatialModel"] == "cluster");
    CHECK_THAT(summary["BySupport"][0]["OwnedLength"].get<double>(),
               WithinAbs(2.0 * 2.4, 1.0e-12));
    CHECK(summary["OwnedCells"][1]["Owners"][0]["SpatialFeature"] == 8);
    CHECK(DescribeContinuationOwnershipSummary(summary).find("4 translational cell(s)") !=
          std::string::npos);
  }
}

TEST_CASE("SurfaceResponseOperatorSignatureBoxSupport",
          "[surfaceresponseoperator][seamscale][Serial]")
{
  // Decision 627 (2) (the rerun-3b seam gap): a contract-3 placeholder without basis
  // points (the discovery / dry-run preflight of a Missing key) gets its support from the
  // Signature's box placed by the patch frame. CollectSpatialSupports divides every local
  // point by coordinate_scale = Lc / L0 (its basis-points contract: the file is in mesh
  // units), and `config.matching_radius` is already nondimensional, so the box corners must
  // be built in mesh units too — otherwise the placeholder's support is 1 / Lc too small
  // (1 / 1055 on the designd-C3 window) and a claimed cell through the frame origin reads as
  // strictly containing the box (the pass-02 abort of record). The fixture is the C3
  // record in patch units: R = 1.9, Lc = 1055 um, the 02db9a314b1b Signature Box, a cell of
  // 0.256 R on a claimed segment whose line passes 0.0018 R from the frame origin.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.9;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  const double theta = 30.0 * M_PI / 180.0;
  const std::array<double, 3> origin = {-3900.2866, -541.4623, 0.0};
  const std::array<double, 3> axis_u = {std::cos(theta), std::sin(theta), 0.0};
  const std::array<double, 3> axis_v = {-std::sin(theta), std::cos(theta), 0.0};
  const std::array<double, 3> axis_w = {0.0, 0.0, 1.0};
  const std::array<double, 4> signature_box = {-4.273, -7.094, 8.548, 7.600};
  // The expected bounds: the 8 corners (box x R, +-R normal) placed by the frame, in the
  // patch units of the origin — independent of the coordinate scale.
  std::array<double, 3> expected_min{}, expected_max{};
  {
    bool first = true;
    for (const double x : {signature_box[0], signature_box[2]})
    {
      for (const double y : {signature_box[1], signature_box[3]})
      {
        for (const double z : {-1.0, 1.0})
        {
          for (int d = 0; d < 3; d++)
          {
            const double c =
                origin[d] + R * (x * axis_u[d] + y * axis_v[d] + z * axis_w[d]);
            expected_min[d] = first ? c : std::min(expected_min[d], c);
            expected_max[d] = first ? c : std::max(expected_max[d], c);
          }
          first = false;
        }
      }
    }
  }
  // The cell of the placeholder's own real feature (patch 952 of the record): a claimed
  // segment through the frame origin, the cell [-0.128 R, 0.128 R] about a point 0.0018 R
  // off the origin, perpendicular to the cell's direction.
  const double cell_half = 0.128 * R;
  const std::array<double, 3> cell_direction = {0.8562, 0.5167, 0.0};
  const double cell_norm = std::hypot(cell_direction[0], cell_direction[1]);
  const std::array<double, 3> cell_axis_w = {cell_direction[0] / cell_norm,
                                             cell_direction[1] / cell_norm, 0.0};
  const std::array<double, 3> cell_axis_u = {-cell_axis_w[1], cell_axis_w[0], 0.0};
  std::array<double, 3> cell_origin{};
  Claim claim;
  claim.segment = 4611;
  for (int d = 0; d < 3; d++)
  {
    cell_origin[d] = origin[d] + 0.0018 * R * cell_axis_u[d];
    claim.p0[d] = cell_origin[d] - 0.3 * R * cell_axis_w[d];
    claim.p1[d] = cell_origin[d] + 0.3 * R * cell_axis_w[d];
  }
  auto Fixture = [&]()
  {
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.matching_radius = R;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "gap";
    data.models.emplace_back().idx = 2;
    data.models.back().name = "__preflight_placeholder_02db9a314b1b09d5";
    data.models.back().spatial_basis = true;
    Patch cell;
    cell.model = 1;
    cell.origin = cell_origin;
    cell.axis_u = cell_axis_u;
    cell.axis_v = {0.0, 0.0, 1.0};
    cell.axis_w = cell_axis_w;
    cell.longitudinal_cell = {-cell_half, cell_half};
    cell.weight = 0.1 * 2.0 * cell_half;
    cell.provenance.feature = 1;
    cell.provenance.stretch = 0;
    cell.provenance.segment = claim.segment;
    cell.provenance.s0 = 0.0;
    cell.provenance.s1 = 2.0 * cell_half;
    cell.provenance.quadrature_weight = 1.0;
    cell.maxwell_conductor_anchors = {cell.origin};
    data.patches.push_back(cell);
    Patch placeholder;
    placeholder.model = 2;
    placeholder.origin = origin;
    placeholder.axis_u = axis_u;
    placeholder.axis_v = axis_v;
    placeholder.axis_w = axis_w;
    placeholder.provenance.feature = 85;
    placeholder.provenance.claims = {claim};
    placeholder.provenance.has_support_box = true;
    placeholder.provenance.support_box = signature_box;
    data.patches.push_back(placeholder);
    return data;
  };
  auto NoBasisPoints = [](int) -> const std::vector<std::array<double, 3>> *
  { return nullptr; };
  SECTION("the from-signature-box support is the Signature Box through the Frame, "
          "independent of the coordinate scale")
  {
    const auto data = Fixture();
    for (const double coordinate_scale : {1055.0, 1.0})
    {
      std::vector<std::string> skipped;
      const auto supports =
          CollectSpatialSupports(data, NoBasisPoints, coordinate_scale, 3, &skipped);
      REQUIRE(supports.size() == 1);
      CHECK(skipped.empty());
      const auto &support = supports.front();
      CHECK(support.patch == 1);
      CHECK(support.from_signature_box);
      CHECK(support.has_support_box);
      CHECK(support.support_box == signature_box);
      CHECK_THAT(support.matching_radius, WithinAbs(R, 1.0e-12));
      REQUIRE(support.claims.size() == 1);
      for (int d = 0; d < 3; d++)
      {
        CHECK_THAT(support.min[d], WithinAbs(expected_min[d], 1.0e-9));
        CHECK_THAT(support.max[d], WithinAbs(expected_max[d], 1.0e-9));
      }
      // The box extent is the Signature's (12.821 R x 14.694 R x 2 R), not 1 / Lc of it.
      CHECK_THAT(support.max[2] - support.min[2], WithinAbs(2.0 * R, 1.0e-9));
    }
  }
  SECTION("a basis-points model in mesh units gives the same bounds (the shared "
          "division is the basis-points contract)")
  {
    const double coordinate_scale = 1055.0;
    const auto data = Fixture();
    std::vector<std::array<double, 3>> points;
    for (const double x : {signature_box[0], signature_box[2]})
    {
      for (const double y : {signature_box[1], signature_box[3]})
      {
        for (const double z : {-1.0, 1.0})
        {
          points.push_back({x * R * coordinate_scale, y * R * coordinate_scale,
                            z * R * coordinate_scale});
        }
      }
    }
    const auto supports = CollectSpatialSupports(
        data, [&](int) -> const std::vector<std::array<double, 3>> * { return &points; },
        coordinate_scale, 3);
    REQUIRE(supports.size() == 1);
    CHECK_FALSE(supports.front().from_signature_box);
    for (int d = 0; d < 3; d++)
    {
      CHECK_THAT(supports.front().min[d], WithinAbs(expected_min[d], 1.0e-9));
      CHECK_THAT(supports.front().max[d], WithinAbs(expected_max[d], 1.0e-9));
    }
  }
  SECTION("the claimed cell through the frame origin is wholly owned by the placeholder")
  {
    auto data = Fixture();
    const auto supports = CollectSpatialSupports(data, NoBasisPoints, 1055.0, 3);
    REQUIRE(supports.size() == 1);
    const auto ownership =
        ApplyContinuationOwnership(data.patches, supports, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 1);
    CHECK(ownership.wholly_owned_cells == 1);
    CHECK(ownership.clipped_cells == 0);
    CHECK(ownership.cells.front().patch == 0);
    CHECK(ownership.cells.front().feature == 1);
    CHECK_THAT(ownership.owned_length, WithinAbs(2.0 * cell_half, 1.0e-12));
    // owned_by_support is keyed by the owning SPATIAL PATCH index (the placeholder's, 1).
    CHECK(ownership.cells.front().owners == std::vector<std::size_t>{1});
    CHECK_THAT(ownership.owned_by_support.at(1), WithinAbs(2.0 * cell_half, 1.0e-12));
    CHECK(data.patches.front().weight == 0.0);
    CHECK(data.patches.front().longitudinal_cell == std::array<double, 2>{0.0, 0.0});
  }
}

TEST_CASE("SurfaceResponseOperatorRotatedSupportBoxOwnership",
          "[surfaceresponseoperator][rotatedbox][Serial]")
{
  // Decision 715 (lane RB, T-RB1): the continuation ownership tests a cell against the
  // cluster's support box in the cluster's PATCH FRAME, not against the mesh-axis-aligned
  // bounding box of the placed basis points (which circumscribes a rotated frame's box: the
  // S5 448693 cluster at -52.8 deg lost 21.6 um of other models' cells that no coupon
  // covered). The fixture is the ContinuationOwnership case rotated by 52.8 deg about the
  // plane normal and moved off the origin: a cluster whose local box is x in [-3, 1.5],
  // |y| <= 3, |z| <= 2 (R = 1.5), claims along local y = 0 from x = -2.5 to 0 (segment 3)
  // and x = -2.5 from y = 0 to 1 (segment 5), and a stretch on segment 7 continuing the
  // claim cut at local (0, 0) along local +x with cells wholly inside the box, straddling
  // the rotated face x = 1.5, wholly outside the box but inside its mesh AABB, straddling
  // the AABB, and beyond the AABB. Cells carry weight 0.1 x length and a Maxwell anchor at
  // the origin. The test needs only the public API of CollectSpatialSupports /
  // ApplyContinuationOwnership, so it compiles against the pre-715 sources and FAILS there
  // (the two cells outside the rotated box were owned / clipped by the AABB).
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.5;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  const double theta = 52.8 * M_PI / 180.0;
  const std::array<double, 3> origin = {37.25, -12.5, 0.0};
  const std::array<double, 3> axis_u = {std::cos(theta), std::sin(theta), 0.0};
  const std::array<double, 3> axis_v = {-std::sin(theta), std::cos(theta), 0.0};
  const std::array<double, 3> axis_w = {0.0, 0.0, 1.0};
  auto Placed = [&](double x, double y, double z = 0.0)
  {
    std::array<double, 3> p{};
    for (int d = 0; d < 3; d++)
    {
      p[d] = origin[d] + x * axis_u[d] + y * axis_v[d] + z * axis_w[d];
    }
    return p;
  };
  // A translational cell along local +x at local y = 0 (AxisW = the frame's u, AxisU = the
  // frame's v, AxisV = the plane normal), on mesh segment 7.
  auto Cell = [&](int feature, int stretch, double begin, double end)
  {
    Patch patch;
    patch.model = 1;
    patch.origin = Placed(0.5 * (begin + end), 0.0);
    patch.axis_u = axis_v;
    patch.axis_v = axis_w;
    patch.axis_w = axis_u;
    patch.longitudinal_cell = {-0.5 * (end - begin), 0.5 * (end - begin)};
    patch.weight = 0.1 * (end - begin);
    patch.provenance.feature = feature;
    patch.provenance.stretch = stretch;
    patch.provenance.segment = 7;
    patch.provenance.s0 = 0.0;
    patch.provenance.s1 = 5.0;
    patch.provenance.quadrature_weight = (end - begin) / 5.0;
    patch.maxwell_conductor_anchors = {patch.origin};
    return patch;
  };
  auto Same = [](const Patch &a, const Patch &b)
  {
    for (int d = 0; d < 3; d++)
    {
      CHECK_THAT(a.origin[d], WithinAbs(b.origin[d], 1.0e-12));
      CHECK_THAT(a.maxwell_conductor_anchors.front()[d],
                 WithinAbs(b.maxwell_conductor_anchors.front()[d], 1.0e-12));
    }
    CHECK_THAT(a.longitudinal_cell[0], WithinAbs(b.longitudinal_cell[0], 1.0e-12));
    CHECK_THAT(a.longitudinal_cell[1], WithinAbs(b.longitudinal_cell[1], 1.0e-12));
    CHECK_THAT(a.weight, WithinAbs(b.weight, 1.0e-12));
    CHECK_THAT(a.provenance.quadrature_weight,
               WithinAbs(b.provenance.quadrature_weight, 1.0e-12));
  };
  auto Untouched = [](const Patch &a, const Patch &b)
  {
    CHECK(a.origin == b.origin);
    CHECK(a.maxwell_conductor_anchors == b.maxwell_conductor_anchors);
    CHECK(a.longitudinal_cell == b.longitudinal_cell);
    CHECK(a.weight == b.weight);
    CHECK(a.provenance.quadrature_weight == b.provenance.quadrature_weight);
  };
  // The spatial patch (index 0) and its basis points: the 8 corners of the local box.
  config::ElectrostaticSolverData::ResponseCorrectionData data;
  data.matching_radius = R;
  data.models.emplace_back().idx = 1;
  data.models.back().name = "isolated-edge";
  data.models.emplace_back().idx = 2;
  data.models.back().name = "spatialedgecluster_rotated";
  data.models.back().spatial_basis = true;
  Patch spatial;
  spatial.model = 2;
  spatial.origin = origin;
  spatial.axis_u = axis_u;
  spatial.axis_v = axis_v;
  spatial.axis_w = axis_w;
  spatial.provenance.feature = 9;
  spatial.provenance.claims = {Claim{3, Placed(-2.5, 0.0), Placed(0.0, 0.0)},
                               Claim{5, Placed(-2.5, 0.0), Placed(-2.5, 1.0)}};
  data.patches.push_back(spatial);
  std::vector<std::array<double, 3>> corners;
  for (const double x : {-3.0, 1.5})
  {
    for (const double y : {-3.0, 3.0})
    {
      for (const double z : {-2.0, 2.0})
      {
        corners.push_back({x, y, z});
      }
    }
  }
  const std::vector<SpatialSupportBounds> supports = CollectSpatialSupports(
      data, [&](int) -> const std::vector<std::array<double, 3>> * { return &corners; },
      1.0, 3);
  REQUIRE(supports.size() == 1);
  CHECK(supports.front().patch == 0);
  // The mesh AABB of the rotated box reaches local x = 3.78 along the stretch (its face
  // mesh y = max over the corners), beyond the rotated face x = 1.5: the cells [2.5, 3.5]
  // and [3.5, 4] lie outside the box but inside / across its AABB.
  {
    const auto far = Placed(3.5, 0.0);
    const auto beyond = Placed(4.0, 0.0);
    bool far_inside_aabb = true, beyond_inside_aabb = true;
    for (int d = 0; d < 3; d++)
    {
      far_inside_aabb &=
          far[d] > supports.front().min[d] && far[d] < supports.front().max[d];
      beyond_inside_aabb &=
          beyond[d] > supports.front().min[d] && beyond[d] < supports.front().max[d];
    }
    REQUIRE(far_inside_aabb);
    REQUIRE(!beyond_inside_aabb);
  }
  // Patches 1-5: the continuation cells [0, 1], [1, 2.5], [2.5, 3.5], [3.5, 4], [4, 5].
  data.patches.push_back(Cell(4, 0, 0.0, 1.0));
  data.patches.push_back(Cell(4, 0, 1.0, 2.5));
  data.patches.push_back(Cell(4, 0, 2.5, 3.5));
  data.patches.push_back(Cell(4, 0, 3.5, 4.0));
  data.patches.push_back(Cell(4, 0, 4.0, 5.0));
  const auto before = data.patches;
  const auto ownership =
      ApplyContinuationOwnership(data.patches, supports, 3, tolerance, R);
  // (i) wholly inside: owned, weight 0; (ii) straddling the rotated face: clipped EXACTLY
  // at local x = 1.5 (the kept [1.5, 2.5] is a cell built on that interval).
  REQUIRE(ownership.cells.size() == 2);
  CHECK(ownership.wholly_owned_cells == 1);
  CHECK(ownership.clipped_cells == 1);
  CHECK(ownership.shared_cells == 0);
  CHECK_THAT(ownership.owned_length, WithinAbs(1.5, 1.0e-12));
  CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(1.5, 1.0e-12));
  CHECK(ownership.cells[0].patch == 1);
  CHECK_THAT(ownership.cells[0].owned_length, WithinAbs(1.0, 1.0e-12));
  CHECK(data.patches[1].weight == 0.0);
  CHECK(data.patches[1].longitudinal_cell == std::array<double, 2>{0.0, 0.0});
  CHECK(ownership.cells[1].patch == 2);
  CHECK_THAT(ownership.cells[1].owned_length, WithinAbs(0.5, 1.0e-12));
  CHECK_THAT(ownership.cells[1].cell_length, WithinAbs(1.5, 1.0e-12));
  Same(data.patches[2], Cell(4, 0, 1.5, 2.5));
  CHECK_THAT(data.patches[2].weight, WithinAbs(before[2].weight / 1.5, 1.0e-12));
  // (iii) outside the rotated box but inside its mesh AABB, (iv) across the AABB face and
  // (v) beyond it: UNTOUCHED, bitwise.
  Untouched(data.patches[3], before[3]);
  Untouched(data.patches[4], before[4]);
  Untouched(data.patches[5], before[5]);
  // The stretch record's containment reads the same box: the stretch [2.5, 3.5] alone
  // (outside the rotated box, inside its AABB) is not inside the support.
  {
    std::vector<Patch> outside = {spatial, Cell(6, 0, 2.5, 3.0), Cell(6, 0, 3.0, 3.5)};
    CHECK(FindTranslationalStretchInsideSpatialSupport(outside, supports, 3, tolerance)
              .empty());
    std::vector<Patch> inside = {spatial, Cell(6, 0, -1.0, -0.5), Cell(6, 0, -0.5, 0.0)};
    inside[1].provenance.segment = inside[2].provenance.segment = 8;
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(inside, supports, 3, tolerance);
    REQUIRE(records.size() == 1);
    CHECK(records.front().feature == 6);
  }
  // Idempotent: the placed cells are owned no further.
  auto again = data.patches;
  const auto repeat = ApplyContinuationOwnership(again, supports, 3, tolerance, R);
  CHECK(repeat.owned_length == 0.0);
}

TEST_CASE("SurfaceResponseOperatorMeshAlignedSupportBoxIdentity",
          "[surfaceresponseoperator][rotatedbox][Serial]")
{
  // Decision 715 (lane RB, T-RB2): for a MESH-ALIGNED patch frame (every axis a signed unit
  // vector) the box in the patch frame is the mesh AABB up to axis permutation and sign,
  // BITWISE, and the continuation ownership on the collected support equals, bitwise, the
  // ownership on a hand-built support with identity axes and the same mesh bounds (the
  // pre-715 arithmetic). The frame is a permuted, sign-flipped one (u = -y, v = +z,
  // w = -x, right-handed) at an off-origin position with non-terminating coordinates; the
  // claims and cells have non-terminating ends and straddle both faces along x.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.9;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  const std::array<double, 3> origin = {12.345678901234567, -7.890123456789012, 0.1234567};
  const std::array<double, 3> axis_u = {0.0, -1.0, 0.0};
  const std::array<double, 3> axis_v = {0.0, 0.0, 1.0};
  const std::array<double, 3> axis_w = {-1.0, 0.0, 0.0};
  config::ElectrostaticSolverData::ResponseCorrectionData data;
  data.matching_radius = R;
  data.models.emplace_back().idx = 1;
  data.models.back().name = "isolated-edge";
  data.models.emplace_back().idx = 2;
  data.models.back().name = "spatialedgecluster_aligned";
  data.models.back().spatial_basis = true;
  Patch spatial;
  spatial.model = 2;
  spatial.origin = origin;
  spatial.axis_u = axis_u;
  spatial.axis_v = axis_v;
  spatial.axis_w = axis_w;
  spatial.provenance.feature = 9;
  // Claims on the cells' own segment 7 along mesh x at the cells' y / z (the segment
  // branch of the Continuation criterion), ending inside the box.
  const double y = origin[1] + 0.3333333333333333, z = origin[2];
  spatial.provenance.claims = {
      Claim{7, {origin[0] - 2.123456789, y, z}, {origin[0] - 0.7777777777777778, y, z}}};
  data.patches.push_back(spatial);
  // Local corners with non-terminating offsets: the placed box spans mesh x in
  // [origin_x - 1.9, origin_x + 2.7], y in [origin_y - 2.3, origin_y + 1.1],
  // z in [origin_z - 1.7, origin_z + 1.3] (u = -y: local x -> -mesh y; w = -x).
  std::vector<std::array<double, 3>> corners;
  for (const double lu : {-1.1, 2.3})
  {
    for (const double lv : {-1.7, 1.3})
    {
      for (const double lw : {-2.7, 1.9})
      {
        corners.push_back({lu * 1.0000000001, lv * 0.9999999997, lw * 1.0000000003});
      }
    }
  }
  const std::vector<SpatialSupportBounds> collected = CollectSpatialSupports(
      data, [&](int) -> const std::vector<std::array<double, 3>> * { return &corners; },
      1.0, 3);
  REQUIRE(collected.size() == 1);
  const auto &support = collected.front();
  SECTION("the frame box is the mesh AABB up to permutation and sign, bitwise")
  {
    CHECK(support.axes[0] == axis_u);
    CHECK(support.axes[1] == axis_v);
    CHECK(support.axes[2] == axis_w);
    CHECK(support.frame_min[0] == -support.max[1]);
    CHECK(support.frame_max[0] == -support.min[1]);
    CHECK(support.frame_min[1] == support.min[2]);
    CHECK(support.frame_max[1] == support.max[2]);
    CHECK(support.frame_min[2] == -support.max[0]);
    CHECK(support.frame_max[2] == -support.min[0]);
  }
  // Cells along mesh +x on segment 7 at (y, z), continuing the claim end origin_x - 0.78
  // toward the face origin_x + 2.7: wholly inside, straddling the face, outside.
  auto Cell = [&](double begin, double end)
  {
    Patch patch;
    patch.model = 1;
    patch.origin = {0.5 * (begin + end), y, z};
    patch.axis_u = {0.0, 1.0, 0.0};
    patch.axis_v = {0.0, 0.0, 1.0};
    patch.axis_w = {1.0, 0.0, 0.0};
    patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
    patch.weight = 0.1 * (end - begin);
    patch.provenance.feature = 4;
    patch.provenance.stretch = 0;
    patch.provenance.segment = 7;
    patch.provenance.s0 = 0.0;
    patch.provenance.s1 = 7.0;
    patch.provenance.quadrature_weight = (end - begin) / 7.0;
    patch.maxwell_conductor_anchors = {patch.origin};
    return patch;
  };
  const double x0 = origin[0] - 0.7777777777777778;
  std::vector<Patch> cells = {
      Cell(x0, x0 + 1.0101010101), Cell(x0 + 1.0101010101, x0 + 2.37),
      Cell(x0 + 2.37, x0 + 3.9191919191), Cell(x0 + 3.9191919191, x0 + 5.0)};
  SECTION("the ownership on the collected support is bitwise the ownership on the "
          "hand-built mesh box (the pre-715 arithmetic)")
  {
    SpatialSupportBounds hand_built;
    hand_built.patch = support.patch;
    hand_built.claims = support.claims;
    hand_built.SetMeshAlignedBox(support.min, support.max);
    auto with_frame = cells, with_mesh = cells;
    with_frame.insert(with_frame.begin(), spatial);
    with_mesh.insert(with_mesh.begin(), spatial);
    const auto frame_ownership =
        ApplyContinuationOwnership(with_frame, collected, 3, tolerance, R);
    const auto mesh_ownership =
        ApplyContinuationOwnership(with_mesh, {hand_built}, 3, tolerance, R);
    // The fixture exercises a wholly owned cell AND a clipped one (not vacuous).
    REQUIRE(frame_ownership.cells.size() == 3);
    CHECK(frame_ownership.wholly_owned_cells == 2);
    CHECK(frame_ownership.clipped_cells == 1);
    CHECK(frame_ownership.owned_length == mesh_ownership.owned_length);
    REQUIRE(mesh_ownership.cells.size() == frame_ownership.cells.size());
    for (std::size_t i = 0; i < frame_ownership.cells.size(); i++)
    {
      CHECK(frame_ownership.cells[i].patch == mesh_ownership.cells[i].patch);
      CHECK(frame_ownership.cells[i].owned_length == mesh_ownership.cells[i].owned_length);
      CHECK(frame_ownership.cells[i].attributed == mesh_ownership.cells[i].attributed);
      CHECK(frame_ownership.cells[i].attributed_intervals ==
            mesh_ownership.cells[i].attributed_intervals);
    }
    for (std::size_t i = 0; i < with_frame.size(); i++)
    {
      CHECK(with_frame[i].origin == with_mesh[i].origin);
      CHECK(with_frame[i].longitudinal_cell == with_mesh[i].longitudinal_cell);
      CHECK(with_frame[i].weight == with_mesh[i].weight);
      CHECK(with_frame[i].provenance.quadrature_weight ==
            with_mesh[i].provenance.quadrature_weight);
      CHECK(with_frame[i].maxwell_conductor_anchors ==
            with_mesh[i].maxwell_conductor_anchors);
    }
    // The stretch records (StretchStrictlyInside) read the same box: a stretch wholly
    // inside is recorded by both, a stretch across the face by neither.
    std::vector<Patch> inside = {spatial, Cell(x0, x0 + 1.0101010101),
                                 Cell(x0 + 1.0101010101, x0 + 2.37)};
    CHECK(FindTranslationalStretchInsideSpatialSupport(inside, collected, 3, tolerance)
              .size() == 1);
    CHECK(FindTranslationalStretchInsideSpatialSupport(inside, {hand_built}, 3, tolerance)
              .size() == 1);
    CHECK(FindTranslationalStretchInsideSpatialSupport(with_mesh, collected, 3, tolerance)
              .empty());
  }
  SECTION("a frame tilted by 1e-3 rad is not the mesh AABB (the identity is not vacuous)")
  {
    const double phi = 1.0e-3;
    data.patches.front().axis_u = {-std::sin(phi), -std::cos(phi), 0.0};
    data.patches.front().axis_w = {-std::cos(phi), std::sin(phi), 0.0};
    const auto tilted = CollectSpatialSupports(
        data, [&](int) -> const std::vector<std::array<double, 3>> * { return &corners; },
        1.0, 3);
    REQUIRE(tilted.size() == 1);
    CHECK(tilted.front().frame_max[2] - tilted.front().frame_min[2] !=
          tilted.front().max[0] - tilted.front().min[0]);
    CHECK(tilted.front().frame_max[0] - tilted.front().frame_min[0] !=
          tilted.front().max[1] - tilted.front().min[1]);
  }
}

TEST_CASE("SurfaceResponseOperatorForeignContextOwnership",
          "[surfaceresponseoperator][foreignctx][Serial]")
{
  // Decisions 553 / 559 (the rerun-2 diagnosis review MAJOR-1; the fresh review's MAJOR-1):
  // the cells of a Foreign stretch wholly inside a Box + Context coupon's box are judged
  // against the coupon's context pieces by the rule-B5 test (own-edge cell ends and
  // midpoint within 1e-3 R of a piece, in the spatial patch's frame in units of R), PER
  // CELL. A cell on a Chain: false piece (ForeignEdges = EdgeExcludeSegments; the coupon's
  // within-R surfaces leave that edge to the cell, its domain matrices integrate it) keeps
  // its weight and drops its domain correction (domain_weight 0); a cell on a Chain: true
  // piece (the coupon carries the edge WITH its surfaces) is owned by the coupon (weight 0,
  // both matrices, as a wholly owned continuation cell); a cell on no piece, or inside a
  // legacy (claims-only) coupon, stays untouched (the decision-236 treatment). The stretch
  // Class summarises its cells: ForeignExcludedEdge / ForeignContextEdge /
  // ForeignMixedEdges / Foreign. The classification is read ONCE on the intact cells,
  // before the continuation pass (decision 559 MINOR-1), by the records and the treatment
  // alike. The fixture FAILS on the code before decision 553 (every record "Foreign", every
  // cell untouched) and its mixed sections on the 553 code before 559 (a mixed stretch was
  // treated as a whole). Geometry: R = 1.5; the spatial patch 0 at the origin with the
  // identity frame (AxisU = x, AxisV = y, AxisW = z), support box x in [-2, 1] R, y in [-2,
  // 2] R (= the stretch-record fixture's box x in [-3, 1.5], |y| <= 3), claims y = 0 from x
  // = -2.5 to 0 (segment 3) and x = -2.5 from y = 0 to 1 (segment 5); Chain: true pieces
  // along y = 1.5 (x from -1.5 to 0.75: P = [-1, 1, 0.5, 1] R) and along y = -1.5 from x =
  // 0.75 to 1.2 (P = [0.5, -1, 0.8, -1] R, the continuation of the Chain: false piece
  // beyond its end); one Chain: false piece along y = -1.5 (x from -2.25 to 0.75: P =
  // [-1.5, -1, 0.5, -1] R). Translational cells run along +x (AxisU = +y, AxisW = +x) with
  // weight 0.1 x length; a pair side's cells sit on the midline y with its own edge at y +
  // edge_offset.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.5;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  auto Cell = [](int feature, int stretch, double begin, double end, double y,
                 double edge_offset = 0.0)
  {
    Patch patch;
    patch.model = 1;
    patch.origin = {0.5 * (begin + end), y, 0.0};
    patch.axis_u = {0.0, 1.0, 0.0};
    patch.axis_v = {0.0, 0.0, 1.0};
    patch.axis_w = {1.0, 0.0, 0.0};
    patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
    patch.weight = 0.1 * (end - begin);
    patch.provenance.feature = feature;
    patch.provenance.stretch = stretch;
    patch.provenance.segment = 7;
    patch.provenance.edge_offset = edge_offset;
    patch.provenance.s0 = 0.0;
    patch.provenance.s1 = 4.0;
    patch.provenance.quadrature_weight = (end - begin) / 4.0;
    patch.maxwell_conductor_anchors = {patch.origin};
    return patch;
  };
  auto Spatial = [&]()
  {
    Patch patch;
    patch.model = 2;
    patch.origin = {0.0, 0.0, 0.0};
    patch.axis_u = {1.0, 0.0, 0.0};
    patch.axis_v = {0.0, 1.0, 0.0};
    patch.axis_w = {0.0, 0.0, 1.0};
    patch.weight = 1.0;
    patch.provenance.feature = 8;
    patch.provenance.claims = {Claim{3, {-2.5, 0.0, 0.0}, {0.0, 0.0, 0.0}},
                               Claim{5, {-2.5, 0.0, 0.0}, {-2.5, 1.0, 0.0}}};
    patch.provenance.has_support_box = true;
    patch.provenance.support_box = {-2.0, -2.0, 1.0, 2.0};
    patch.provenance.chain = {{-1.0, 1.0, 0.5, 1.0}, {0.5, -1.0, 0.8, -1.0}};
    patch.provenance.foreign = {{-1.5, -1.0, 0.5, -1.0}};
    return patch;
  };
  auto Support = [&](const Patch &spatial)
  {
    SpatialSupportBounds support;
    support.patch = 0;
    support.SetMeshAlignedBox({-3.0, -3.0, -2.0}, {1.5, 3.0, 2.0});
    support.claims = spatial.provenance.claims;
    support.has_support_box = spatial.provenance.has_support_box;
    support.support_box = spatial.provenance.support_box;
    support.chain = spatial.provenance.chain;
    support.foreign = spatial.provenance.foreign;
    support.matching_radius = spatial.provenance.has_support_box ? R : 0.0;
    return support;
  };
  auto Untouched = [](const Patch &a, const Patch &b)
  {
    CHECK_THAT(a.weight, WithinAbs(b.weight, 1.0e-15));
    CHECK_THAT(a.domain_weight, WithinAbs(1.0, 1.0e-15));
    CHECK_THAT(a.provenance.quadrature_weight,
               WithinAbs(b.provenance.quadrature_weight, 1.0e-15));
    CHECK(a.longitudinal_cell == b.longitudinal_cell);
    CHECK(a.origin == b.origin);
  };
  // Patch 0 the spatial coupon; 1-2 stretch (4, 0) on the Chain: true piece y = 1.5; 3-4
  // stretch (6, 0) on the Chain: false piece; 5-6 stretch (7, 0) at y = 2.4 on no piece;
  // 7-8 a pair's two sides on the midline y = 1.0 whose own edges are y = 1.5 (edge offset
  // +0.5, stretch (9, 0): the Chain: true piece) and y = 0.5 (edge offset -0.5, stretch
  // (9, 1): no piece); 9-10 stretch (11, 0) with one cell on the Chain: true piece y = 1.5
  // and one beyond its end x = 0.75 (mixed: chain + none); 11-12 stretch (13, 0) along
  // y = -1.5 with one cell on the Chain: false piece and the next on the Chain: true piece
  // beyond x = 0.75 (mixed: excluded + chain, the review's case).
  std::vector<Patch> patches = {Spatial(),
                                Cell(4, 0, -1.2, -0.2, 1.5),
                                Cell(4, 0, -0.2, 0.6, 1.5),
                                Cell(6, 0, -2.0, -1.0, -1.5),
                                Cell(6, 0, -1.0, 0.0, -1.5),
                                Cell(7, 0, -1.2, -0.2, 2.4),
                                Cell(7, 0, -0.2, 0.6, 2.4),
                                Cell(9, 0, -1.2, 0.0, 1.0, 0.5),
                                Cell(9, 1, -1.2, 0.0, 1.0, -0.5),
                                Cell(11, 0, -1.2, -0.2, 1.5),
                                Cell(11, 0, 0.9, 1.4, 1.5),
                                Cell(13, 0, -0.5, 0.5, -1.5),
                                Cell(13, 0, 0.75, 1.2, -1.5)};
  patches[8].provenance.segment = 8;
  const auto before = patches;
  const std::vector<SpatialSupportBounds> supports = {Support(patches[0])};
  SECTION("the records carry the sub-class of every Foreign stretch (never silent)")
  {
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(patches, supports, 3, tolerance);
    REQUIRE(records.size() == 7);
    auto Record = [&](int feature, int stretch) -> const TranslationalOwnershipRecord &
    {
      const auto it = std::find_if(
          records.begin(), records.end(), [&](const TranslationalOwnershipRecord &record)
          { return record.feature == feature && record.stretch == stretch; });
      REQUIRE(it != records.end());
      return *it;
    };
    CHECK(!Record(4, 0).continuation);
    CHECK(Record(4, 0).foreign_context == ForeignContextClass::CONTEXT_EDGE);
    CHECK(Record(4, 0).cells_on_chain_edges == 2);
    CHECK(Record(4, 0).cells_on_excluded_edges == 0);
    CHECK(std::string(TranslationalOwnershipClassName(Record(4, 0))) ==
          "ForeignContextEdge");
    CHECK(Record(6, 0).foreign_context == ForeignContextClass::EXCLUDED_EDGE);
    CHECK(Record(6, 0).cells_on_excluded_edges == 2);
    CHECK(std::string(TranslationalOwnershipClassName(Record(6, 0))) ==
          "ForeignExcludedEdge");
    CHECK(Record(7, 0).foreign_context == ForeignContextClass::NONE);
    CHECK(std::string(TranslationalOwnershipClassName(Record(7, 0))) == "Foreign");
    // The own edge decides for a pair side (decision 252 carried over): the side whose own
    // edge is the context piece is ForeignContextEdge, the other side Foreign.
    CHECK(Record(9, 0).foreign_context == ForeignContextClass::CONTEXT_EDGE);
    CHECK(Record(9, 1).foreign_context == ForeignContextClass::NONE);
    // Mixed stretches (decision 559): the class summarises, the counts carry the cells.
    CHECK(Record(11, 0).foreign_context == ForeignContextClass::MIXED_EDGES);
    CHECK(Record(11, 0).cells_on_chain_edges == 1);
    CHECK(Record(11, 0).cells_on_excluded_edges == 0);
    CHECK(std::string(TranslationalOwnershipClassName(Record(11, 0))) ==
          "ForeignMixedEdges");
    CHECK(Record(13, 0).foreign_context == ForeignContextClass::MIXED_EDGES);
    CHECK(Record(13, 0).cells_on_excluded_edges == 1);
    CHECK(Record(13, 0).cells_on_chain_edges == 1);
    // The Diagnostics entry: classes, treatments, the per-class sums and the rule.
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.matching_radius = R;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "isolated-edge";
    data.models.emplace_back().idx = 2;
    data.models.back().name = "cluster";
    data.models.back().spatial_basis = true;
    data.patches = patches;
    const auto description =
        DescribeTranslationalOwnershipRecords(records, supports, data, 1.0, {});
    CHECK(description["Count"] == 7);
    CHECK(description["Continuation"]["Count"] == 0);
    CHECK(description["Foreign"]["Count"] == 2);
    CHECK(description["ForeignExcludedEdge"]["Count"] == 1);
    CHECK_THAT(description["ForeignExcludedEdge"]["Length"].get<double>(),
               WithinAbs(2.0, 1.0e-12));
    CHECK(description["ForeignContextEdge"]["Count"] == 2);
    CHECK_THAT(description["ForeignContextEdge"]["Length"].get<double>(),
               WithinAbs(1.8 + 1.2, 1.0e-12));
    CHECK(description["ForeignMixedEdges"]["Count"] == 2);
    CHECK_THAT(description["ForeignMixedEdges"]["Length"].get<double>(),
               WithinAbs(1.5 + 1.45, 1.0e-12));
    CHECK_THAT(description["Length"].get<double>(),
               WithinAbs(1.8 + 2.0 + 1.8 + 1.2 + 1.2 + 1.5 + 1.45, 1.0e-12));
    int owned_by_coupon = 0, keep_surface_drop_domain = 0, per_cell = 0, untouched = 0;
    for (const auto &entry : description["Records"])
    {
      const std::string treatment = entry["Treatment"].get<std::string>();
      const std::string cls = entry["Class"].get<std::string>();
      const int feature = entry["Feature"].get<int>();
      if (treatment == "OwnedByCoupon")
      {
        owned_by_coupon++;
        CHECK(cls == "ForeignContextEdge");
        CHECK(entry["CellsOnNoPiece"] == 0);
      }
      else if (treatment == "KeepSurfaceDropDomain")
      {
        keep_surface_drop_domain++;
        CHECK(cls == "ForeignExcludedEdge");
        CHECK(entry["CellsOnExcludedEdges"] == 2);
      }
      else if (treatment == "PerCell")
      {
        per_cell++;
        CHECK(cls == "ForeignMixedEdges");
        CHECK(entry["CellsOnChainEdges"] == 1);
        CHECK(entry["CellsOnExcludedEdges"] == (feature == 13 ? 1 : 0));
        CHECK(entry["CellsOnNoPiece"] == (feature == 11 ? 1 : 0));
      }
      else
      {
        untouched++;
        CHECK(treatment == "Untouched");
        CHECK(cls == "Foreign");
        CHECK(entry["CellsOnNoPiece"] == entry["Patches"]);
      }
    }
    CHECK(owned_by_coupon == 2);
    CHECK(keep_surface_drop_domain == 1);
    CHECK(per_cell == 2);
    CHECK(untouched == 2);
    CHECK(description["Rule"].get<std::string>().find("decision 559") != std::string::npos);
    const std::string warning = DescribeTranslationalOwnershipWarning(description);
    CHECK(warning.find(
              "ForeignExcludedEdge 1 / ForeignContextEdge 2 / ForeignMixedEdges 2") !=
          std::string::npos);
    CHECK(warning.find("ForeignContextEdge (OwnedByCoupon)") != std::string::npos);
    CHECK(warning.find("ForeignExcludedEdge (KeepSurfaceDropDomain)") != std::string::npos);
    CHECK(warning.find("ForeignMixedEdges (PerCell)") != std::string::npos);
  }
  SECTION("per cell (decision 559): a cell on a Chain: true piece is owned by the coupon, "
          "weight 0 for both matrices; a cell on a ForeignEdge keeps its weight and drops "
          "its domain correction; a cell on no piece is untouched - whatever its stretch "
          "mates")
  {
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    // Owned: stretches (4, 0) and (9, 0) (1.8 + 1.2) and the Chain: true cells of the mixed
    // stretches (11, 0) (patch 9, 1.0) and (13, 0) (patch 12, 0.45): 5 cells, 4.45, listed
    // with the continuation cells (none here) for the portion audit, flagged
    // ForeignContextEdge.
    REQUIRE(ownership.cells.size() == 5);
    CHECK(ownership.foreign_context_cells == 5);
    CHECK(ownership.wholly_owned_cells == 5);
    CHECK(ownership.clipped_cells == 0);
    CHECK(ownership.shared_cells == 0);
    CHECK_THAT(ownership.foreign_context_length, WithinAbs(4.45, 1.0e-12));
    CHECK_THAT(ownership.owned_length, WithinAbs(4.45, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(4.45, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(4, 0, std::size_t{0})),
               WithinAbs(1.8, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(9, 0, std::size_t{0})),
               WithinAbs(1.2, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(11, 0, std::size_t{0})),
               WithinAbs(1.0, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(13, 0, std::size_t{0})),
               WithinAbs(0.45, 1.0e-12));
    for (const auto &cell : ownership.cells)
    {
      CHECK(cell.foreign_context);
      CHECK(cell.owners == std::vector<std::size_t>{0});
      CHECK_THAT(cell.attributed.front(), WithinAbs(cell.cell_length, 1.0e-12));
      CHECK_THAT(cell.owned_length, WithinAbs(cell.cell_length, 1.0e-12));
      REQUIRE(cell.attributed_intervals.size() == 1);
      // The attributed own-edge interval lies on the piece (y = 1.5, or y = -1.5 for the
      // (13, 0) cell).
      const double y = cell.feature == 13 ? -1.5 : 1.5;
      CHECK_THAT(cell.attributed_intervals.front()[0][1], WithinAbs(y, 1.0e-12));
      CHECK_THAT(cell.attributed_intervals.front()[1][1], WithinAbs(y, 1.0e-12));
    }
    CHECK(ownership.cells[0].patch == 1);
    CHECK(ownership.cells[1].patch == 2);
    CHECK(ownership.cells[2].patch == 7);
    CHECK(ownership.cells[3].patch == 9);
    CHECK(ownership.cells[4].patch == 12);
    for (const std::size_t owned : {1, 2, 7, 9, 12})
    {
      CHECK(patches[owned].weight == 0.0);
      CHECK(patches[owned].provenance.quadrature_weight == 0.0);
      CHECK(patches[owned].longitudinal_cell == std::array<double, 2>{0.0, 0.0});
      CHECK(patches[owned].origin == before[owned].origin);  // no shift: wholly owned
      CHECK_THAT(patches[owned].domain_weight, WithinAbs(1.0, 1.0e-15));
    }
    // Domain dropped: stretch (6, 0) (2 cells, 2.0) and the Chain: false cell of the mixed
    // stretch (13, 0) (patch 11, 1.0): weight kept, domain weight 0. The mixed stretch's
    // excluded cell keeps its SURFACE (the coupon does not carry it: rule B5) - the
    // whole-stretch sub-rule of 553 would have zeroed it (the decision-559 correction).
    REQUIRE(ownership.foreign_excluded_cells.size() == 3);
    CHECK_THAT(ownership.foreign_excluded_length, WithinAbs(3.0, 1.0e-12));
    CHECK(ownership.foreign_excluded_cells[0].patch == 3);
    CHECK(ownership.foreign_excluded_cells[1].patch == 4);
    CHECK(ownership.foreign_excluded_cells[2].patch == 11);
    for (const auto &cell : ownership.foreign_excluded_cells)
    {
      CHECK(cell.feature == (cell.patch == 11 ? 13 : 6));
      CHECK(cell.stretch == 0);
      CHECK(cell.owners == std::vector<std::size_t>{0});
      CHECK_THAT(cell.cell_length, WithinAbs(1.0, 1.0e-12));
      CHECK_THAT(patches[cell.patch].weight, WithinAbs(before[cell.patch].weight, 1.0e-15));
      CHECK(patches[cell.patch].weight > 0.0);
      CHECK(patches[cell.patch].domain_weight == 0.0);
      CHECK(patches[cell.patch].longitudinal_cell == before[cell.patch].longitudinal_cell);
      CHECK_THAT(patches[cell.patch].provenance.quadrature_weight,
                 WithinAbs(before[cell.patch].provenance.quadrature_weight, 1.0e-15));
    }
    // Untouched: stretches (7, 0), (9, 1) and the off-piece cell of (11, 0).
    for (const std::size_t foreign : {5, 6, 8, 10})
    {
      Untouched(patches[foreign], before[foreign]);
    }
    // Idempotent: a second pass owns nothing more and drops nothing more.
    auto again = patches;
    const auto repeat = ApplyContinuationOwnership(again, supports, 3, tolerance, R);
    CHECK(repeat.cells.empty());
    CHECK(repeat.foreign_excluded_cells.empty());
    CHECK(repeat.owned_length == 0.0);
    // The Diagnostics entry: the owned cells carry their Class, the excluded cells their
    // own list, the summary line names both.
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.matching_radius = R;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "isolated-edge";
    data.models.emplace_back().idx = 2;
    data.models.back().name = "cluster";
    data.models.back().spatial_basis = true;
    data.patches = patches;
    const auto summary = DescribeContinuationOwnership(ownership, supports, data, 2.0);
    CHECK(summary["Cells"] == 5);
    CHECK(summary["WhollyOwnedCells"] == 5);
    CHECK_THAT(summary["OwnedLength"].get<double>(), WithinAbs(2.0 * 4.45, 1.0e-12));
    for (const auto &cell : summary["OwnedCells"])
    {
      CHECK(cell["Class"] == "ForeignContextEdge");
      CHECK(cell["Owners"][0]["SpatialFeature"] == 8);
    }
    CHECK(summary["ForeignContext"]["ContextEdgeCells"] == 5);
    CHECK_THAT(summary["ForeignContext"]["ContextEdgeLength"].get<double>(),
               WithinAbs(2.0 * 4.45, 1.0e-12));
    CHECK(summary["ForeignContext"]["ExcludedEdgeCells"] == 3);
    CHECK_THAT(summary["ForeignContext"]["ExcludedEdgeLength"].get<double>(),
               WithinAbs(2.0 * 3.0, 1.0e-12));
    REQUIRE(summary["ForeignContext"]["ExcludedEdgeCellRecords"].size() == 3);
    CHECK(summary["ForeignContext"]["ExcludedEdgeCellRecords"][0]["Patch"] == 3);
    CHECK(summary["ForeignContext"]["ExcludedEdgeCellRecords"][0]["Feature"] == 6);
    CHECK(summary["ForeignContext"]["ExcludedEdgeCellRecords"][0]["Owners"][0]
                 ["SpatialModel"] == "cluster");
    CHECK(summary["ForeignContext"]["ExcludedEdgeCellRecords"][2]["Patch"] == 11);
    CHECK(summary["ForeignContext"]["ExcludedEdgeCellRecords"][2]["Feature"] == 13);
    CHECK_THAT(
        summary["ForeignContext"]["ExcludedEdgeCellRecords"][0]["CellLength"].get<double>(),
        WithinAbs(2.0, 1.0e-12));
    CHECK(summary["ForeignContext"]["Rule"].get<std::string>().find(
              "decisions 553 / 559") != std::string::npos);
    const std::string line = DescribeContinuationOwnershipSummary(summary);
    CHECK(line.find("5 ForeignContextEdge cell(s) owned") != std::string::npos);
    CHECK(line.find("3 ForeignExcludedEdge cell(s)") != std::string::npos);
    // The owned-cell records reconcile the portion audit: OwnedLength = CellLength.
    for (const auto &cell : summary["OwnedCells"])
    {
      CHECK_THAT(cell["OwnedLength"].get<double>(),
                 WithinAbs(cell["CellLength"].get<double>(), 1.0e-12));
    }
  }
  SECTION("the B5 tolerance: a stretch beyond 1e-3 R of the piece is Foreign, within it "
          "ForeignContextEdge")
  {
    std::vector<Patch> near = {Spatial(), Cell(4, 0, -1.2, -0.2, 1.5 + 0.4 * tolerance),
                               Cell(4, 0, -0.2, 0.6, 1.5 + 0.4 * tolerance)};
    const auto near_records =
        FindTranslationalStretchInsideSpatialSupport(near, supports, 3, tolerance);
    REQUIRE(near_records.size() == 1);
    CHECK(near_records.front().foreign_context == ForeignContextClass::CONTEXT_EDGE);
    std::vector<Patch> off = {Spatial(), Cell(4, 0, -1.2, -0.2, 1.5 + 2.0 * tolerance),
                              Cell(4, 0, -0.2, 0.6, 1.5 + 2.0 * tolerance)};
    const auto off_records =
        FindTranslationalStretchInsideSpatialSupport(off, supports, 3, tolerance);
    REQUIRE(off_records.size() == 1);
    CHECK(off_records.front().foreign_context == ForeignContextClass::NONE);
    const auto before_off = off;
    ApplyContinuationOwnership(off, supports, 3, tolerance, R);
    Untouched(off[1], before_off[1]);
    Untouched(off[2], before_off[2]);
  }
  SECTION("a legacy (claims-only) coupon keeps decision 236: every stretch Foreign, every "
          "cell untouched")
  {
    auto legacy = patches;
    legacy[0].provenance.has_support_box = false;
    legacy[0].provenance.chain.clear();
    legacy[0].provenance.foreign.clear();
    const std::vector<SpatialSupportBounds> legacy_supports = {Support(legacy[0])};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(legacy, legacy_supports, 3, tolerance);
    REQUIRE(records.size() == 7);
    for (const auto &record : records)
    {
      CHECK(!record.continuation);
      CHECK(record.foreign_context == ForeignContextClass::NONE);
      CHECK(std::string(TranslationalOwnershipClassName(record)) == "Foreign");
    }
    const auto ownership =
        ApplyContinuationOwnership(legacy, legacy_supports, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    CHECK(ownership.foreign_excluded_cells.empty());
    for (std::size_t i = 1; i < legacy.size(); i++)
    {
      Untouched(legacy[i], before[i]);
    }
  }
  SECTION("a cell inside two coupons' boxes takes the stronger class and lists every "
          "owner, ascending, whatever the support order (decision 559 MINOR-6)")
  {
    // Coupon B (patch 13; the same frame, a box 0.5 wider on every side so that the
    // boxes overlap) carries the y = 1.5 piece as a chain piece too and the y = -1.5 line
    // x in [-2.25, 0.75] as a CHAIN piece where A excludes it. Supports passed as {B, A}.
    auto two = patches;
    Patch coupon_b = Spatial();
    coupon_b.provenance.feature = 14;
    coupon_b.provenance.claims = {Claim{5, {-2.5, 0.0, 0.0}, {-2.5, 1.0, 0.0}}};
    coupon_b.provenance.chain = {{-1.0, 1.0, 0.5, 1.0}, {-1.5, -1.0, 0.5, -1.0}};
    coupon_b.provenance.foreign.clear();
    two.push_back(coupon_b);
    SpatialSupportBounds support_b = Support(coupon_b);
    support_b.patch = 13;
    support_b.SetMeshAlignedBox({-3.5, -3.5, -2.5}, {2.0, 3.5, 2.5});
    const std::vector<SpatialSupportBounds> both = {support_b, supports[0]};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(two, both, 3, tolerance);
    // Stretch (6, 0): ForeignExcludedEdge in A's record, ForeignContextEdge in B's.
    int excluded_in_a = 0, context_in_b = 0;
    for (const auto &record : records)
    {
      if (record.feature == 6 && record.spatial_patch == 0)
      {
        excluded_in_a += record.foreign_context == ForeignContextClass::EXCLUDED_EDGE;
      }
      if (record.feature == 6 && record.spatial_patch == 13)
      {
        context_in_b += record.foreign_context == ForeignContextClass::CONTEXT_EDGE;
      }
    }
    CHECK(excluded_in_a == 1);
    CHECK(context_in_b == 1);
    const auto ownership = ApplyContinuationOwnership(two, both, 3, tolerance, R);
    // (6, 0): owned (B's class wins), owner B only; not in the excluded list.
    // (4, 0) and the y = 1.5 cells of (9, 0) / (11, 0): owned by BOTH, owners {0, 13}
    // ascending, the length split equally, counted as shared cells.
    for (const auto &cell : ownership.cells)
    {
      if (cell.feature == 6)
      {
        CHECK(cell.owners == std::vector<std::size_t>{13});
      }
      else if (cell.feature == 4 || cell.feature == 9 || cell.feature == 11)
      {
        CHECK(cell.owners == std::vector<std::size_t>{0, 13});
        REQUIRE(cell.attributed.size() == 2);
        CHECK_THAT(cell.attributed[0], WithinAbs(0.5 * cell.cell_length, 1.0e-12));
        CHECK_THAT(cell.attributed[1], WithinAbs(0.5 * cell.cell_length, 1.0e-12));
        REQUIRE(cell.attributed_intervals.size() == 2);
        CHECK_THAT(cell.attributed_intervals[0][1][0],
                   WithinAbs(cell.attributed_intervals[1][0][0], 1.0e-12));
      }
    }
    CHECK(ownership.shared_cells == 4);  // (4, 0) x 2, (9, 0), (11, 0)'s first cell
    CHECK(two[3].weight == 0.0);
    CHECK(two[4].weight == 0.0);
    // The mixed stretch (13, 0): its first cell is on A's ForeignEdge AND on B's chain
    // piece
    // -> owned by B (the stronger class), nothing left in the excluded list; its second
    // cell is on A's chain piece only -> owned by A.
    CHECK(ownership.foreign_excluded_cells.empty());
    CHECK(two[11].weight == 0.0);
    CHECK(two[12].weight == 0.0);
    CHECK_THAT(ownership.owned_by_support.at(13),
               WithinAbs(0.5 + 0.4 + 0.6 + 2.0 + 0.5 + 1.0, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(0),
               WithinAbs(0.5 + 0.4 + 0.6 + 0.5 + 0.45, 1.0e-12));
    // The same with the supports in the other order: identical owners and shares.
    auto two_again = patches;
    two_again.push_back(coupon_b);
    const auto reversed =
        ApplyContinuationOwnership(two_again, {supports[0], support_b}, 3, tolerance, R);
    REQUIRE(reversed.cells.size() == ownership.cells.size());
    for (std::size_t i = 0; i < reversed.cells.size(); i++)
    {
      CHECK(reversed.cells[i].patch == ownership.cells[i].patch);
      CHECK(reversed.cells[i].owners == ownership.cells[i].owners);
      CHECK(reversed.cells[i].attributed == ownership.cells[i].attributed);
    }
  }
  SECTION("the records and the treatment read one classification of the intact cells "
          "(decision 559 MINOR-1): a stretch continuation-owned by one coupon inside "
          "another's box is recorded ForeignContextEdge with its cell counts, and the "
          "foreign-context pass adds nothing to it")
  {
    // Coupon B (patch 13) with a chain piece along y = 0 for x in [0, 1.5] (B's claims
    // are the x = -2.5 edge only, so the stretch continues none of them); the stretch
    // (15, 0) continues A's claim y = 0 through its cut x = 0 (segment 3) and is owned by A
    // (both cells wholly: [0, 1] and [1, 1.4] lie inside A's box, x <= 1.5, so B's
    // foreign-context pass finds no remainder to own).
    std::vector<Patch> owned_elsewhere = {Spatial(), Cell(15, 0, 0.0, 1.0, 0.0),
                                          Cell(15, 0, 1.0, 1.4, 0.0)};
    owned_elsewhere[1].provenance.segment = owned_elsewhere[2].provenance.segment = 3;
    Patch coupon_b = Spatial();
    coupon_b.provenance.feature = 14;
    coupon_b.provenance.claims = {Claim{5, {-2.5, 0.0, 0.0}, {-2.5, 1.0, 0.0}}};
    coupon_b.provenance.chain = {{0.0, 0.0, 1.0, 0.0}};
    coupon_b.provenance.foreign.clear();
    owned_elsewhere.push_back(coupon_b);
    SpatialSupportBounds support_b = Support(coupon_b);
    support_b.patch = 3;
    support_b.SetMeshAlignedBox({-3.5, -3.5, -2.5}, {2.0, 3.5, 2.5});
    const std::vector<SpatialSupportBounds> both = {supports[0], support_b};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(owned_elsewhere, both, 3, tolerance);
    REQUIRE(records.size() == 2);
    for (const auto &record : records)
    {
      if (record.spatial_patch == 0)
      {
        CHECK(record.continuation);
      }
      else
      {
        CHECK(!record.continuation);
        CHECK(record.foreign_context == ForeignContextClass::CONTEXT_EDGE);
        CHECK(record.cells_on_chain_edges == 2);
      }
    }
    const auto ownership =
        ApplyContinuationOwnership(owned_elsewhere, both, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 2);
    for (const auto &cell : ownership.cells)
    {
      CHECK(!cell.foreign_context);
      CHECK(cell.owners == std::vector<std::size_t>{0});
    }
    CHECK(ownership.foreign_context_cells == 0);
    CHECK(ownership.foreign_excluded_cells.empty());
    CHECK(ownership.owned_by_stretch.count(std::make_tuple(15, 0, std::size_t{3})) == 0);
    CHECK(owned_elsewhere[1].weight == 0.0);
    CHECK(owned_elsewhere[2].weight == 0.0);
    // The record Treatment (OwnedByCoupon) equals the applied state (weight 0).
  }
  SECTION("a contract-3 coupon without ForeignEdges (the exact coupons): every context "
          "piece is a chain piece, so a stretch on it is owned")
  {
    auto exact = patches;
    exact[0].provenance.foreign.clear();
    exact[0].provenance.chain = {
        {-1.0, 1.0, 0.5, 1.0}, {-1.5, -1.0, 0.5, -1.0}, {0.5, -1.0, 0.8, -1.0}};
    const std::vector<SpatialSupportBounds> exact_supports = {Support(exact[0])};
    const auto records =
        FindTranslationalStretchInsideSpatialSupport(exact, exact_supports, 3, tolerance);
    REQUIRE(records.size() == 7);
    for (const auto &record : records)
    {
      if ((record.feature == 4 || record.feature == 6 || record.feature == 13) ||
          (record.feature == 9 && record.stretch == 0))
      {
        CHECK(record.foreign_context == ForeignContextClass::CONTEXT_EDGE);
      }
      else if (record.feature == 11)
      {
        CHECK(record.foreign_context == ForeignContextClass::MIXED_EDGES);
      }
      else
      {
        CHECK(record.foreign_context == ForeignContextClass::NONE);
      }
    }
    const auto ownership =
        ApplyContinuationOwnership(exact, exact_supports, 3, tolerance, R);
    CHECK(ownership.cells.size() == 8);
    CHECK(ownership.foreign_excluded_cells.empty());
    CHECK_THAT(ownership.owned_length, WithinAbs(1.8 + 2.0 + 1.2 + 1.0 + 1.45, 1.0e-12));
    for (const std::size_t owned : {1, 2, 3, 4, 7, 9, 11, 12})
    {
      CHECK(exact[owned].weight == 0.0);
    }
    Untouched(exact[10], before[10]);
  }
}

// BEGIN decision-984 new-API case (the failing-first script cuts this block: the case reads
// the records and fields decision 984 added, which do not compile against main's headers).
TEST_CASE("SurfaceResponseOperatorPartialStretchContextOwnership",
          "[surfaceresponseoperator][partialstretch][Serial]")
{
  // Decision 983 (1) / 984 (OI-T5-PARTIAL-STRETCH-CONTEXT; the boxgrow V7 diagnosis (A),
  // decision 982): a translational stretch that ENTERS a Box + Context coupon's box without
  // lying wholly inside it and without continuing a claim is judged PER CELL on the cell's
  // inside interval against the coupon's context pieces. A Chain: true cell inside the box
  // is owned (weight 0); a Chain: true cell STRADDLING a box face is RE-CUT at the face
  // exactly as the continuation pass clips a continuing cell (the inside part owned, the
  // outside part kept at weight x kept / cell, the origin at the kept midpoint); a cell
  // outside the box stays. Recorded, never treated: a straddling cell whose inside interval
  // touches neither cell end (the box strictly inside one cell, OI-T5-PARTIAL-STRETCH-
  // SUBCELL) and a Chain: false cell straddling a face
  // (OI-T5-PARTIAL-STRETCH-FOREIGN-EDGE). FAILS on the code before decision 984: the
  // partially inside stretch's cells stay at full weight (the containment was judged per
  // stretch, wholly inside only), no record exists. Geometry: the decision-553 / 559
  // fixture's coupon (R = 1.5; the spatial patch 0 at the origin with the identity frame;
  // box x in [-2, 1] R = [-3, 1.5], |y| <= 3; claims y = 0 from x = -2.5 to 0 and x = -2.5
  // from y = 0 to 1) with a Chain: true piece along y = 1.5 from x = -1.5 to the +x box
  // face (P = [-1, 1, 1, 1] R) and a Chain: false piece along y = -1.5 from x = -2.25 to
  // the +x face (P = [-1.5, -1, 1, -1] R). Translational cells run along +x (AxisU = +y,
  // AxisW = +x) with weight 0.1 x length.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.5;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  auto Cell = [](int feature, int stretch, double begin, double end, double y)
  {
    Patch patch;
    patch.model = 1;
    patch.origin = {0.5 * (begin + end), y, 0.0};
    patch.axis_u = {0.0, 1.0, 0.0};
    patch.axis_v = {0.0, 0.0, 1.0};
    patch.axis_w = {1.0, 0.0, 0.0};
    patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
    patch.weight = 0.1 * (end - begin);
    patch.provenance.feature = feature;
    patch.provenance.stretch = stretch;
    patch.provenance.segment = 7;
    patch.provenance.s0 = 0.0;
    patch.provenance.s1 = 8.0;
    patch.provenance.quadrature_weight = (end - begin) / 8.0;
    patch.maxwell_conductor_anchors = {patch.origin};
    return patch;
  };
  auto Spatial = [&](double origin_x)
  {
    Patch patch;
    patch.model = 2;
    patch.origin = {origin_x, 0.0, 0.0};
    patch.axis_u = {1.0, 0.0, 0.0};
    patch.axis_v = {0.0, 1.0, 0.0};
    patch.axis_w = {0.0, 0.0, 1.0};
    patch.weight = 1.0;
    patch.provenance.feature = 8;
    patch.provenance.claims = {
        Claim{3, {origin_x - 2.5, 0.0, 0.0}, {origin_x, 0.0, 0.0}},
        Claim{5, {origin_x - 2.5, 0.0, 0.0}, {origin_x - 2.5, 1.0, 0.0}}};
    patch.provenance.has_support_box = true;
    patch.provenance.support_box = {-2.0, -2.0, 1.0, 2.0};
    patch.provenance.chain = {{-1.0, 1.0, 1.0, 1.0}};
    patch.provenance.foreign = {{-1.5, -1.0, 1.0, -1.0}};
    return patch;
  };
  auto Support = [&](const Patch &spatial, std::size_t index)
  {
    SpatialSupportBounds support;
    support.patch = index;
    const double x = spatial.origin[0];
    support.SetMeshAlignedBox({x - 3.0, -3.0, -2.0}, {x + 1.5, 3.0, 2.0});
    support.claims = spatial.provenance.claims;
    support.has_support_box = spatial.provenance.has_support_box;
    support.support_box = spatial.provenance.support_box;
    support.chain = spatial.provenance.chain;
    support.foreign = spatial.provenance.foreign;
    support.matching_radius = R;
    return support;
  };
  auto Untouched = [](const Patch &a, const Patch &b)
  {
    CHECK_THAT(a.weight, WithinAbs(b.weight, 1.0e-15));
    CHECK_THAT(a.domain_weight, WithinAbs(1.0, 1.0e-15));
    CHECK_THAT(a.provenance.quadrature_weight,
               WithinAbs(b.provenance.quadrature_weight, 1.0e-15));
    CHECK(a.longitudinal_cell == b.longitudinal_cell);
    CHECK(a.origin == b.origin);
  };
  auto Owned = [](const Patch &a)
  {
    CHECK(a.weight == 0.0);
    CHECK(a.provenance.quadrature_weight == 0.0);
    CHECK(a.longitudinal_cell == std::array<double, 2>{0.0, 0.0});
    CHECK_THAT(a.domain_weight, WithinAbs(1.0, 1.0e-15));
  };
  config::ElectrostaticSolverData::ResponseCorrectionData data;
  data.matching_radius = R;
  data.models.emplace_back().idx = 1;
  data.models.back().name = "isolated-edge";
  data.models.back().topology = "isolated edge";
  data.models.emplace_back().idx = 2;
  data.models.back().name = "cluster";
  data.models.back().topology = "spatial edge cluster";
  data.models.back().spatial_basis = true;
  SECTION("(a) a stretch partially inside on a Chain: true piece: the inside cells owned, "
          "the straddling cell re-cut at the box face, the outside cell untouched; a "
          "manifest leaf per cut (failing-first on the pre-984 code)")
  {
    // Patch 0 the coupon; 1-4 stretch (20, 0) along y = 1.5: [-1.2, -0.2] and [-0.2, 0.9]
    // wholly inside, [0.9, 2.1] straddling the face x = 1.5, [2.1, 3.3] outside; 5-6
    // stretch (21, 0) wholly outside on the piece's line beyond the face ([1.6, 2.6],
    // [2.6, 3.6]: a control); 7-8 stretch (22, 0) wholly inside on the piece ([-1.2, -0.2],
    // [-0.2, 0.6]: the decision-553 class, bitwise as before, no PartialStretch flag).
    std::vector<Patch> patches = {Spatial(0.0),
                                  Cell(20, 0, -1.2, -0.2, 1.5),
                                  Cell(20, 0, -0.2, 0.9, 1.5),
                                  Cell(20, 0, 0.9, 2.1, 1.5),
                                  Cell(20, 0, 2.1, 3.3, 1.5),
                                  Cell(21, 0, 1.6, 2.6, 1.5),
                                  Cell(21, 0, 2.6, 3.6, 1.5),
                                  Cell(22, 0, -1.2, -0.2, 1.5),
                                  Cell(22, 0, -0.2, 0.6, 1.5)};
    const auto before = patches;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0)};
    // The records (read on the intact patches): ONE partial record (20, 0); the wholly
    // inside records unchanged (22, 0) ForeignContextEdge; the outside stretch nowhere.
    const auto partial = FindTranslationalStretchPartiallyInsideSpatialSupport(
        patches, supports, 3, tolerance);
    REQUIRE(partial.size() == 1);
    CHECK(partial[0].feature == 20);
    CHECK(partial[0].stretch == 0);
    CHECK(partial[0].first_patch == 1);
    CHECK(partial[0].patch_count == 4);
    CHECK(partial[0].spatial_patch == 0);
    CHECK(partial[0].cells_wholly_inside == 2);
    CHECK(partial[0].cells_straddling == 1);
    CHECK(partial[0].cells_subcell == 0);
    CHECK(partial[0].cells_outside == 1);
    CHECK(partial[0].cells_on_chain_edges == 3);
    CHECK(partial[0].cells_on_excluded_edges == 0);
    CHECK(partial[0].treated_cells_on_chain_edges == 3);
    CHECK_THAT(partial[0].length, WithinAbs(4.5, 1.0e-12));
    CHECK_THAT(partial[0].inside_length, WithinAbs(1.0 + 1.1 + 0.6, 1.0e-12));
    const auto wholly =
        FindTranslationalStretchInsideSpatialSupport(patches, supports, 3, tolerance);
    REQUIRE(wholly.size() == 1);
    CHECK(wholly[0].feature == 22);
    CHECK(wholly[0].foreign_context == ForeignContextClass::CONTEXT_EDGE);
    // The treatment.
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 5);
    CHECK(ownership.foreign_context_cells == 5);
    CHECK(ownership.wholly_owned_cells == 4);
    CHECK(ownership.clipped_cells == 1);
    CHECK(ownership.shared_cells == 0);
    CHECK(ownership.partial_stretch_cells == 3);
    CHECK(ownership.partial_stretch_clipped_cells == 1);
    CHECK_THAT(ownership.partial_stretch_owned_length, WithinAbs(2.7, 1.0e-12));
    CHECK(ownership.partial_stretch_subcells.empty());
    CHECK(ownership.partial_stretch_foreign_edge_cells.empty());
    CHECK_THAT(ownership.owned_length, WithinAbs(2.7 + 1.8, 1.0e-12));
    CHECK_THAT(ownership.foreign_context_length, WithinAbs(2.7 + 1.8, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(20, 0, std::size_t{0})),
               WithinAbs(2.7, 1.0e-12));
    CHECK_THAT(ownership.owned_by_stretch.at(std::make_tuple(22, 0, std::size_t{0})),
               WithinAbs(1.8, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(4.5, 1.0e-12));
    // Cells 1-2: owned wholly, flagged partial_stretch.
    Owned(patches[1]);
    Owned(patches[2]);
    CHECK(patches[1].origin == before[1].origin);
    // Cell 3: re-cut at x = 1.5: kept [1.5, 2.1], origin 1.8, cell +-0.3, weight 0.1 x 0.6,
    // quadrature weight 0.6 / 8, the Maxwell anchor moved with the origin, domain weight 1.
    CHECK_THAT(patches[3].origin[0], WithinAbs(1.8, 1.0e-12));
    CHECK_THAT(patches[3].origin[1], WithinAbs(1.5, 1.0e-12));
    CHECK_THAT(patches[3].longitudinal_cell[0], WithinAbs(-0.3, 1.0e-12));
    CHECK_THAT(patches[3].longitudinal_cell[1], WithinAbs(0.3, 1.0e-12));
    CHECK_THAT(patches[3].weight, WithinAbs(0.06, 1.0e-12));
    CHECK_THAT(patches[3].provenance.quadrature_weight, WithinAbs(0.6 / 8.0, 1.0e-12));
    CHECK_THAT(patches[3].maxwell_conductor_anchors[0][0], WithinAbs(1.8, 1.0e-12));
    CHECK_THAT(patches[3].domain_weight, WithinAbs(1.0, 1.0e-15));
    CHECK(patches[3].provenance.segment == 7);
    CHECK(patches[3].provenance.s0 == 0.0);
    CHECK(patches[3].provenance.s1 == 8.0);
    // Cell 4 (outside) and the outside stretch (21, 0): untouched.
    Untouched(patches[4], before[4]);
    Untouched(patches[5], before[5]);
    Untouched(patches[6], before[6]);
    // The wholly inside stretch (22, 0): as before decision 984 (no partial flag).
    Owned(patches[7]);
    Owned(patches[8]);
    int flagged = 0;
    for (const auto &cell : ownership.cells)
    {
      CHECK(cell.foreign_context);
      CHECK(cell.owners == std::vector<std::size_t>{0});
      if (cell.partial_stretch)
      {
        flagged++;
        CHECK(cell.feature == 20);
      }
      else
      {
        CHECK(cell.feature == 22);
        CHECK_THAT(cell.owned_length, WithinAbs(cell.cell_length, 1.0e-12));
      }
      REQUIRE(cell.attributed_intervals.size() == 1);
      CHECK_THAT(cell.attributed_intervals.front()[0][1], WithinAbs(1.5, 1.0e-12));
      CHECK_THAT(cell.attributed_intervals.front()[1][1], WithinAbs(1.5, 1.0e-12));
    }
    CHECK(flagged == 3);
    const auto clipped = std::find_if(ownership.cells.begin(), ownership.cells.end(),
                                      [](const auto &cell) { return cell.patch == 3; });
    REQUIRE(clipped != ownership.cells.end());
    CHECK_THAT(clipped->cell_length, WithinAbs(1.2, 1.0e-12));
    CHECK_THAT(clipped->owned_length, WithinAbs(0.6, 1.0e-12));
    CHECK_THAT(clipped->attributed.front(), WithinAbs(0.6, 1.0e-12));
    // The owned own-edge interval of the clipped cell: x from 0.9 to the face 1.5 on y
    // = 1.5.
    CHECK_THAT(clipped->attributed_intervals.front()[0][0], WithinAbs(0.9, 1.0e-12));
    CHECK_THAT(clipped->attributed_intervals.front()[1][0], WithinAbs(1.5, 1.0e-12));
    // Idempotent: a second pass owns nothing more (the clipped cell has left the box).
    auto again = patches;
    const auto repeat = ApplyContinuationOwnership(again, supports, 3, tolerance, R);
    CHECK(repeat.cells.empty());
    CHECK(repeat.owned_length == 0.0);
    CHECK(repeat.partial_stretch_cells == 0);
    // The Diagnostics: the new leaf (records + the Rule), the per-cut flag on OwnedCells,
    // the PartialStretch counters, the warning and the summary line.
    data.patches = patches;
    const auto description = DescribeTranslationalPartialStretchRecords(
        partial, supports, data, 2.0, &ownership);
    CHECK(description["Count"] == 1);
    CHECK(description["OwnedInsidePart"] == 1);
    CHECK(description["RecordedOnly"] == 0);
    CHECK(description["CellsWhollyInside"] == 2);
    CHECK(description["CellsStraddling"] == 1);
    CHECK(description["CellsSubcell"] == 0);
    CHECK(description["CellsOutside"] == 1);
    CHECK(description["StraddlingCellsOnExcludedEdges"] == 0);
    CHECK_THAT(description["OwnedLength"].get<double>(), WithinAbs(2.0 * 2.7, 1.0e-12));
    CHECK_THAT(description["InsideLength"].get<double>(), WithinAbs(2.0 * 2.7, 1.0e-12));
    CHECK_THAT(description["Length"].get<double>(), WithinAbs(2.0 * 4.5, 1.0e-12));
    REQUIRE(description["Records"].size() == 1);
    CHECK(description["Records"][0]["Feature"] == 20);
    CHECK(description["Records"][0]["Model"] == "isolated-edge");
    CHECK(description["Records"][0]["SpatialModel"] == "cluster");
    CHECK(description["Records"][0]["Treatment"] == "OwnedInsidePart");
    CHECK(description["Records"][0]["TreatedCellsOnChainEdges"] == 3);
    CHECK_THAT(description["Records"][0]["OwnedLength"].get<double>(),
               WithinAbs(2.0 * 2.7, 1.0e-12));
    CHECK(description["Rule"].get<std::string>().find("OI-T5-PARTIAL-STRETCH-CONTEXT") !=
          std::string::npos);
    const std::string warning = DescribeTranslationalPartialStretchWarning(description);
    CHECK(warning.find("1 translational response-correction stretch(es) lie PARTIALLY "
                       "inside") != std::string::npos);
    CHECK(warning.find("2 inside / 1 straddling (0 subcell) / 1 outside cell(s)") !=
          std::string::npos);
    CHECK(warning.find("OwnedInsidePart") != std::string::npos);
    const auto summary = DescribeContinuationOwnership(ownership, supports, data, 2.0);
    CHECK(summary["Cells"] == 5);
    CHECK(summary["WhollyOwnedCells"] == 4);
    CHECK(summary["ClippedCells"] == 1);
    REQUIRE(summary.contains("PartialStretch"));
    CHECK(summary["PartialStretch"]["Cells"] == 3);
    CHECK(summary["PartialStretch"]["ClippedCells"] == 1);
    CHECK_THAT(summary["PartialStretch"]["OwnedLength"].get<double>(),
               WithinAbs(2.0 * 2.7, 1.0e-12));
    CHECK(summary["PartialStretch"]["SubcellCells"] == 0);
    CHECK(summary["PartialStretch"]["ForeignEdgeCells"] == 0);
    int flagged_entries = 0;
    for (const auto &cell : summary["OwnedCells"])
    {
      if (cell.contains("PartialStretch"))
      {
        flagged_entries++;
        CHECK(cell["PartialStretch"] == true);
        CHECK(cell["Feature"] == 20);
      }
      else
      {
        CHECK(cell["Feature"] == 22);
      }
    }
    CHECK(flagged_entries == 3);
    const std::string line = DescribeContinuationOwnershipSummary(summary);
    CHECK(line.find("5 translational cell(s)") != std::string::npos);
    CHECK(line.find("4 wholly, 1 clipped at a box face") != std::string::npos);
    CHECK(line.find("partial-stretch ownership: ") != std::string::npos);
    CHECK(line.find("3 context-edge cell(s) some partially inside stretch pair contains") !=
          std::string::npos);
    CHECK(line.find("(1 re-cut at a box face") != std::string::npos);
  }
  SECTION("(b) a wholly outside stretch and a stretch touching the face from outside stay "
          "untouched and unrecorded")
  {
    std::vector<Patch> patches = {Spatial(0.0), Cell(21, 0, 1.6, 2.6, 1.5),
                                  Cell(21, 0, 2.6, 3.6, 1.5), Cell(23, 0, 1.5, 2.5, 1.5)};
    const auto before = patches;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0)};
    CHECK(FindTranslationalStretchPartiallyInsideSpatialSupport(patches, supports, 3,
                                                                tolerance)
              .empty());
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    CHECK(ownership.partial_stretch_cells == 0);
    for (std::size_t i = 1; i < patches.size(); i++)
    {
      Untouched(patches[i], before[i]);
    }
    // A description without a partial stretch carries no PartialStretch block (the manifest
    // bytes of a placement without one are unchanged).
    data.patches = patches;
    const auto summary = DescribeContinuationOwnership(ownership, supports, data, 1.0);
    CHECK(!summary.contains("PartialStretch"));
  }
  SECTION("(c) a partially inside stretch on metal the context does not list stays "
          "(decision 236: the first cells of a stack adjacent to a cluster are legitimate)")
  {
    std::vector<Patch> patches = {Spatial(0.0), Cell(24, 0, -1.2, -0.2, 2.4),
                                  Cell(24, 0, -0.2, 0.9, 2.4), Cell(24, 0, 0.9, 2.1, 2.4)};
    const auto before = patches;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0)};
    CHECK(FindTranslationalStretchPartiallyInsideSpatialSupport(patches, supports, 3,
                                                                tolerance)
              .empty());
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    for (std::size_t i = 1; i < patches.size(); i++)
    {
      Untouched(patches[i], before[i]);
    }
  }
  SECTION(
      "(d) a partially inside stretch on a Chain: false piece (984 Q1 / Q3 (a)): every "
      "cell inside the box or straddling the face is RECORDED and untouched - weight AND "
      "domain correction kept (OI-T5-PARTIAL-STRETCH-FOREIGN-EDGE); the decision-553 "
      "domain drop stays with wholly inside stretches")
  {
    // Stretch (25, 0) along the Chain: false piece y = -1.5: cells [-1.0, 0.0] and [0.0,
    // 0.9] inside, [0.9, 2.1] straddling the face x = 1.5, [2.1, 3.3] outside; stretch (26,
    // 0) wholly inside on the same piece ([-2.0, -1.0], [-1.0, -0.3]): the 553 class,
    // domain dropped as before.
    std::vector<Patch> patches = {Spatial(0.0),
                                  Cell(25, 0, -1.0, 0.0, -1.5),
                                  Cell(25, 0, 0.0, 0.9, -1.5),
                                  Cell(25, 0, 0.9, 2.1, -1.5),
                                  Cell(25, 0, 2.1, 3.3, -1.5),
                                  Cell(26, 0, -2.0, -1.0, -1.5),
                                  Cell(26, 0, -1.0, -0.3, -1.5)};
    const auto before = patches;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0)};
    const auto partial = FindTranslationalStretchPartiallyInsideSpatialSupport(
        patches, supports, 3, tolerance);
    REQUIRE(partial.size() == 1);
    CHECK(partial[0].feature == 25);
    CHECK(partial[0].cells_on_excluded_edges == 3);
    CHECK(partial[0].straddling_cells_on_excluded_edges == 1);
    CHECK(partial[0].cells_on_chain_edges == 0);
    CHECK(partial[0].treated_cells_on_chain_edges == 0);
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    // The wholly inside stretch (26, 0): domain dropped as before decision 984.
    REQUIRE(ownership.foreign_excluded_cells.size() == 2);
    CHECK(ownership.foreign_excluded_cells[0].patch == 5);
    CHECK(ownership.foreign_excluded_cells[1].patch == 6);
    CHECK(patches[5].domain_weight == 0.0);
    CHECK(patches[6].domain_weight == 0.0);
    CHECK_THAT(patches[5].weight, WithinAbs(before[5].weight, 1.0e-15));
    // The partially inside stretch (25, 0): its three cells on the piece recorded,
    // untouched.
    REQUIRE(ownership.partial_stretch_foreign_edge_cells.size() == 3);
    for (std::size_t i = 0; i < 3; i++)
    {
      const auto &cell = ownership.partial_stretch_foreign_edge_cells[i];
      CHECK(cell.patch == i + 1);
      CHECK(cell.feature == 25);
      CHECK(cell.owners == std::vector<std::size_t>{0});
    }
    CHECK_THAT(ownership.partial_stretch_foreign_edge_cells[0].inside_length,
               WithinAbs(1.0, 1.0e-12));
    CHECK_THAT(ownership.partial_stretch_foreign_edge_cells[2].inside_length,
               WithinAbs(0.6, 1.0e-12));
    CHECK_THAT(ownership.partial_stretch_foreign_edge_length,
               WithinAbs(1.0 + 0.9 + 1.2, 1.0e-12));
    for (std::size_t i = 1; i <= 4; i++)
    {
      Untouched(patches[i], before[i]);
    }
    data.patches = patches;
    const auto description = DescribeTranslationalPartialStretchRecords(
        partial, supports, data, 1.0, &ownership);
    CHECK(description["RecordedOnly"] == 1);
    CHECK(description["OwnedInsidePart"] == 0);
    CHECK(description["CellsOnExcludedEdges"] == 3);
    CHECK(description["StraddlingCellsOnExcludedEdges"] == 1);
    CHECK(description["Records"][0]["Treatment"] == "RecordedOnly");
    const auto summary = DescribeContinuationOwnership(ownership, supports, data, 1.0);
    REQUIRE(summary.contains("PartialStretch"));
    CHECK(summary["PartialStretch"]["Cells"] == 0);
    CHECK(summary["PartialStretch"]["ForeignEdgeCells"] == 3);
    CHECK_THAT(summary["PartialStretch"]["ForeignEdgeLength"].get<double>(),
               WithinAbs(3.1, 1.0e-12));
    CHECK(summary["PartialStretch"]["ForeignEdgeRecords"][2]["Patch"] == 3);
    CHECK(DescribeContinuationOwnershipSummary(summary).find(
              "3 ForeignEdge cell(s) of partial stretches") != std::string::npos);
  }
  SECTION("(e) a box strictly inside ONE cell (OI-T5-PARTIAL-STRETCH-SUBCELL, 984 Q2): the "
          "run completes, the cell stays, the record is written")
  {
    // A coarse cell [-3.5, 2.0] along y = 1.5 spans both faces x = -3 and x = 1.5: its
    // inside interval [-3, 1.5] touches neither cell end. The chain piece spans the whole
    // box width (P = [-2, 1, 1, 1] R) so that the inside interval's ends and midpoint lie
    // on it (a cell is classed by its own inside interval): CHAIN_EDGE, subcell ->
    // untouched and recorded; the next cell [2.0, 3.0] is outside.
    std::vector<Patch> patches = {Spatial(0.0), Cell(26, 0, -3.5, 2.0, 1.5),
                                  Cell(26, 0, 2.0, 3.0, 1.5)};
    patches[0].provenance.chain = {{-2.0, 1.0, 1.0, 1.0}};
    const auto before = patches;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0)};
    const auto partial = FindTranslationalStretchPartiallyInsideSpatialSupport(
        patches, supports, 3, tolerance);
    REQUIRE(partial.size() == 1);
    CHECK(partial[0].cells_straddling == 1);
    CHECK(partial[0].cells_subcell == 1);
    CHECK(partial[0].cells_on_chain_edges == 1);
    CHECK(partial[0].treated_cells_on_chain_edges == 0);
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    CHECK(ownership.partial_stretch_cells == 0);
    REQUIRE(ownership.partial_stretch_subcells.size() == 1);
    CHECK(ownership.partial_stretch_subcells[0].patch == 1);
    CHECK_THAT(ownership.partial_stretch_subcells[0].cell_length, WithinAbs(5.5, 1.0e-12));
    CHECK_THAT(ownership.partial_stretch_subcells[0].inside_length,
               WithinAbs(4.5, 1.0e-12));
    CHECK_THAT(ownership.partial_stretch_subcell_length, WithinAbs(5.5, 1.0e-12));
    Untouched(patches[1], before[1]);
    Untouched(patches[2], before[2]);
    data.patches = patches;
    const auto description = DescribeTranslationalPartialStretchRecords(
        partial, supports, data, 1.0, &ownership);
    CHECK(description["Records"][0]["Treatment"] == "RecordedOnly");
    CHECK(description["CellsSubcell"] == 1);
    const auto summary = DescribeContinuationOwnership(ownership, supports, data, 1.0);
    REQUIRE(summary.contains("PartialStretch"));
    CHECK(summary["PartialStretch"]["SubcellCells"] == 1);
    CHECK(summary["PartialStretch"]["SubcellRecords"][0]["Patch"] == 1);
    CHECK(DescribeContinuationOwnershipSummary(summary).find("1 subcell(s)") !=
          std::string::npos);
  }
  SECTION(
      "(f) two boxes: a cell straddling coupon A's face and wholly inside coupon B on "
      "both chain pieces is owned once, shared by both (the owned length split equally)")
  {
    // Coupon A at the origin (box x in [-3, 1.5]; its chain piece y = 1.5 over x in
    // [-1.5, 1.5]), coupon B at x = 3 (box x in [0, 4.5]; its chain piece P = [-2, 1, 1, 1]
    // R in B's frame = y = 1.5 over x in [0, 4.5], the whole box width). One stretch (27,
    // 0) along y = 1.5 crosses both boxes.
    std::vector<Patch> patches = {Spatial(0.0),
                                  Spatial(3.0),
                                  Cell(27, 0, -0.2, 0.9, 1.5),
                                  Cell(27, 0, 0.9, 2.1, 1.5),
                                  Cell(27, 0, 2.1, 3.3, 1.5),
                                  Cell(27, 0, 3.3, 5.0, 1.5)};
    patches[1].provenance.chain = {{-2.0, 1.0, 1.0, 1.0}};
    patches[1].provenance.feature = 9;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0),
                                                        Support(patches[1], 1)};
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    // Cell 2 [-0.2, 0.9]: wholly inside A on A's piece, straddling B's face x = 0 on B's
    // piece (inside part [0, 0.9]) -> the union is the whole cell: owned wholly, owners
    // A + B, split equally. Cell 3 [0.9, 2.1]: straddles A's face 1.5 (inside [0.9, 1.5])
    // and lies wholly inside B -> owned wholly, owners A + B. Cell 4 [2.1, 3.3]: wholly
    // inside B only. Cell 5 [3.3, 5.0]: straddles B's face 4.5 -> re-cut, kept [4.5, 5.0]
    // (origin 4.75, weight 0.1 x 0.5).
    REQUIRE(ownership.cells.size() == 4);
    CHECK(ownership.shared_cells == 2);
    for (const auto &cell : ownership.cells)
    {
      if (cell.patch == 2 || cell.patch == 3)
      {
        CHECK(cell.owners == std::vector<std::size_t>{0, 1});
        CHECK_THAT(cell.owned_length, WithinAbs(cell.cell_length, 1.0e-12));
        CHECK_THAT(cell.attributed[0], WithinAbs(0.5 * cell.cell_length, 1.0e-12));
        CHECK_THAT(cell.attributed[1], WithinAbs(0.5 * cell.cell_length, 1.0e-12));
      }
      else if (cell.patch == 4)
      {
        CHECK(cell.owners == std::vector<std::size_t>{1});
        CHECK_THAT(cell.owned_length, WithinAbs(1.2, 1.0e-12));
      }
      else
      {
        CHECK(cell.patch == 5);
        CHECK(cell.owners == std::vector<std::size_t>{1});
        CHECK_THAT(cell.owned_length, WithinAbs(1.2, 1.0e-12));
        CHECK_THAT(patches[5].origin[0], WithinAbs(4.75, 1.0e-12));
        CHECK_THAT(patches[5].weight, WithinAbs(0.05, 1.0e-12));
      }
    }
    Owned(patches[2]);
    Owned(patches[3]);
    Owned(patches[4]);
    CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(0.5 * (1.1 + 1.2), 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(1),
               WithinAbs(0.5 * (1.1 + 1.2) + 1.2 + 1.2, 1.0e-12));
  }
  SECTION("(g) two boxes from opposite faces: a cell straddling coupon A's face AND coupon "
          "B's face, neither box containing it, whose inside intervals together cover the "
          "cell is owned WHOLLY (counted wholly, not clipped), shared by both")
  {
    // Coupon A at the origin (box x in [-3, 1.5]; its chain piece y = 1.5 over x in
    // [-1.5, 1.5]), coupon B at x = 3 (box x in [0, 4.5]; its chain piece over the whole
    // box width). One stretch (28, 0) along y = 1.5: [-1.4, -0.5] wholly inside A only,
    // [-0.5, 2.0] straddling A's face 1.5 (inside [-0.5, 1.5]) and B's face 0 (inside
    // [0, 2.0]), [2.0, 3.3] wholly inside B only, [3.3, 5.0] straddling B's face 4.5.
    std::vector<Patch> patches = {Spatial(0.0),
                                  Spatial(3.0),
                                  Cell(28, 0, -1.4, -0.5, 1.5),
                                  Cell(28, 0, -0.5, 2.0, 1.5),
                                  Cell(28, 0, 2.0, 3.3, 1.5),
                                  Cell(28, 0, 3.3, 5.0, 1.5)};
    patches[1].provenance.chain = {{-2.0, 1.0, 1.0, 1.0}};
    patches[1].provenance.feature = 9;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0),
                                                        Support(patches[1], 1)};
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    REQUIRE(ownership.cells.size() == 4);
    CHECK(ownership.wholly_owned_cells == 3);
    CHECK(ownership.clipped_cells == 1);
    CHECK(ownership.shared_cells == 1);
    CHECK(ownership.partial_stretch_cells == 4);
    CHECK(ownership.partial_stretch_clipped_cells == 1);
    CHECK_THAT(ownership.partial_stretch_owned_length,
               WithinAbs(0.9 + 2.5 + 1.3 + 1.2, 1.0e-12));
    CHECK(ownership.partial_stretch_subcells.empty());
    const auto covered = std::find_if(ownership.cells.begin(), ownership.cells.end(),
                                      [](const auto &cell) { return cell.patch == 3; });
    REQUIRE(covered != ownership.cells.end());
    CHECK(covered->partial_stretch);
    CHECK(covered->owners == std::vector<std::size_t>{0, 1});
    CHECK_THAT(covered->cell_length, WithinAbs(2.5, 1.0e-12));
    CHECK_THAT(covered->owned_length, WithinAbs(2.5, 1.0e-12));
    REQUIRE(covered->attributed.size() == 2);
    CHECK_THAT(covered->attributed[0], WithinAbs(1.25, 1.0e-12));
    CHECK_THAT(covered->attributed[1], WithinAbs(1.25, 1.0e-12));
    // The attributed own-edge intervals: A's half x in [-0.5, 0.75], B's [0.75, 2.0].
    CHECK_THAT(covered->attributed_intervals[0][0][0], WithinAbs(-0.5, 1.0e-12));
    CHECK_THAT(covered->attributed_intervals[0][1][0], WithinAbs(0.75, 1.0e-12));
    CHECK_THAT(covered->attributed_intervals[1][0][0], WithinAbs(0.75, 1.0e-12));
    CHECK_THAT(covered->attributed_intervals[1][1][0], WithinAbs(2.0, 1.0e-12));
    Owned(patches[2]);
    Owned(patches[3]);
    Owned(patches[4]);
    CHECK_THAT(patches[5].origin[0], WithinAbs(4.75, 1.0e-12));
    CHECK_THAT(patches[5].weight, WithinAbs(0.05, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(0), WithinAbs(0.9 + 1.25, 1.0e-12));
    CHECK_THAT(ownership.owned_by_support.at(1), WithinAbs(1.25 + 1.3 + 1.2, 1.0e-12));
    data.patches = patches;
    const auto summary = DescribeContinuationOwnership(ownership, supports, data, 1.0);
    CHECK(summary["WhollyOwnedCells"] == 3);
    CHECK(summary["ClippedCells"] == 1);
    REQUIRE(summary.contains("PartialStretch"));
    CHECK(summary["PartialStretch"]["Cells"] == 4);
    CHECK(summary["PartialStretch"]["ClippedCells"] == 1);
  }
  SECTION("(h) two disjoint boxes strictly inside ONE cell: the subcell record carries the "
          "UNION of the inside intervals, not their span")
  {
    // Coupon A at the origin (box x in [-3, 1.5]) and coupon B at x = 6 (box x in
    // [3, 7.5]), both chain pieces over the whole box width; one coarse cell [-3.5, 8.0]
    // along y = 1.5 spans both boxes (inside [-3, 1.5] and [3, 7.5], a gap between them);
    // the next cell [8.0, 9.0] is outside both.
    std::vector<Patch> patches = {Spatial(0.0), Spatial(6.0), Cell(29, 0, -3.5, 8.0, 1.5),
                                  Cell(29, 0, 8.0, 9.0, 1.5)};
    patches[0].provenance.chain = {{-2.0, 1.0, 1.0, 1.0}};
    patches[1].provenance.chain = {{-2.0, 1.0, 1.0, 1.0}};
    patches[1].provenance.feature = 9;
    const auto before = patches;
    const std::vector<SpatialSupportBounds> supports = {Support(patches[0], 0),
                                                        Support(patches[1], 1)};
    const auto partial = FindTranslationalStretchPartiallyInsideSpatialSupport(
        patches, supports, 3, tolerance);
    REQUIRE(partial.size() == 2);
    CHECK(partial[0].cells_subcell == 1);
    CHECK(partial[1].cells_subcell == 1);
    const auto ownership = ApplyContinuationOwnership(patches, supports, 3, tolerance, R);
    CHECK(ownership.cells.empty());
    CHECK(ownership.partial_stretch_cells == 0);
    REQUIRE(ownership.partial_stretch_subcells.size() == 1);
    CHECK(ownership.partial_stretch_subcells[0].patch == 2);
    CHECK(ownership.partial_stretch_subcells[0].owners == std::vector<std::size_t>{0, 1});
    CHECK_THAT(ownership.partial_stretch_subcells[0].cell_length, WithinAbs(11.5, 1.0e-12));
    CHECK_THAT(ownership.partial_stretch_subcells[0].inside_length,
               WithinAbs(4.5 + 4.5, 1.0e-12));
    CHECK_THAT(ownership.partial_stretch_subcell_length, WithinAbs(11.5, 1.0e-12));
    Untouched(patches[2], before[2]);
    Untouched(patches[3], before[3]);
  }
}
// END decision-984 new-API case

TEST_CASE("SurfaceResponseOperatorPartialStretchContextOwnership (decision 984, "
          "failing-first)",
          "[surfaceresponseoperator][partialstretch][failingfirst][Serial]")
{
  // The section-(a) fixture of the case above through main's interfaces only
  // (ApplyContinuationOwnership and the patch fields): compiles against the pre-984 sources
  // and FAILS there - the partially inside stretch's cells keep their weight (the
  // containment was judged per stretch, wholly inside only). Decision 983 (1) / 984.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.5;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  auto Cell = [](int feature, int stretch, double begin, double end, double y)
  {
    Patch patch;
    patch.model = 1;
    patch.origin = {0.5 * (begin + end), y, 0.0};
    patch.axis_u = {0.0, 1.0, 0.0};
    patch.axis_v = {0.0, 0.0, 1.0};
    patch.axis_w = {1.0, 0.0, 0.0};
    patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
    patch.weight = 0.1 * (end - begin);
    patch.provenance.feature = feature;
    patch.provenance.stretch = stretch;
    patch.provenance.segment = 7;
    patch.provenance.s0 = 0.0;
    patch.provenance.s1 = 8.0;
    patch.provenance.quadrature_weight = (end - begin) / 8.0;
    patch.maxwell_conductor_anchors = {patch.origin};
    return patch;
  };
  Patch spatial;
  spatial.model = 2;
  spatial.origin = {0.0, 0.0, 0.0};
  spatial.axis_u = {1.0, 0.0, 0.0};
  spatial.axis_v = {0.0, 1.0, 0.0};
  spatial.axis_w = {0.0, 0.0, 1.0};
  spatial.weight = 1.0;
  spatial.provenance.feature = 8;
  spatial.provenance.claims = {Claim{3, {-2.5, 0.0, 0.0}, {0.0, 0.0, 0.0}},
                               Claim{5, {-2.5, 0.0, 0.0}, {-2.5, 1.0, 0.0}}};
  spatial.provenance.has_support_box = true;
  spatial.provenance.support_box = {-2.0, -2.0, 1.0, 2.0};
  spatial.provenance.chain = {{-1.0, 1.0, 1.0, 1.0}};
  spatial.provenance.foreign = {{-1.5, -1.0, 1.0, -1.0}};
  SpatialSupportBounds support;
  support.patch = 0;
  support.SetMeshAlignedBox({-3.0, -3.0, -2.0}, {1.5, 3.0, 2.0});
  support.claims = spatial.provenance.claims;
  support.has_support_box = true;
  support.support_box = spatial.provenance.support_box;
  support.chain = spatial.provenance.chain;
  support.foreign = spatial.provenance.foreign;
  support.matching_radius = R;
  // Stretch (20, 0) along the Chain: true piece y = 1.5: two cells inside the box
  // (x in [-3, 1.5]), one straddling the face x = 1.5, one outside.
  std::vector<Patch> patches = {spatial, Cell(20, 0, -1.2, -0.2, 1.5),
                                Cell(20, 0, -0.2, 0.9, 1.5), Cell(20, 0, 0.9, 2.1, 1.5),
                                Cell(20, 0, 2.1, 3.3, 1.5)};
  const auto before = patches;
  const auto ownership = ApplyContinuationOwnership(patches, {support}, 3, tolerance, R);
  CHECK(ownership.cells.size() == 3);
  CHECK(ownership.clipped_cells == 1);
  CHECK(ownership.wholly_owned_cells == 2);
  CHECK_THAT(ownership.owned_length, WithinAbs(2.7, 1.0e-12));
  CHECK(patches[1].weight == 0.0);
  CHECK(patches[2].weight == 0.0);
  CHECK_THAT(patches[3].origin[0], WithinAbs(1.8, 1.0e-12));
  CHECK_THAT(patches[3].weight, WithinAbs(0.06, 1.0e-12));
  CHECK_THAT(patches[3].provenance.quadrature_weight, WithinAbs(0.6 / 8.0, 1.0e-12));
  CHECK_THAT(patches[4].weight, WithinAbs(before[4].weight, 1.0e-15));
  CHECK(patches[4].origin == before[4].origin);
}

TEST_CASE("SurfaceResponseOperatorSpatialSupportMarginOverlaps",
          "[surfaceresponseoperator][Serial]")
{
  // Decision 244: the two 19-edge coupons of the S1p re-preflight (R = 1.9, boxes
  // x in [568.55, 592.75] and [583.05, 607.25], the same y and z): A's claim on
  // y = -108.325 ends at its cut x = 587.05 and continues to A's face 592.75 over 2.80 of
  // B's claim [589.95, 593.0]; B's cut at 589.95 continues to B's face 583.05 over 3.80 of
  // A's claims [583.25, 587.05]; the two continuations share the bridge [587.05, 589.95]
  // (2.90): 9.50 of edge corrected by both coupons, recorded (no claim of either inside
  // the other's claims hull). A claim of B reaching into A's hull is a true overlap.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.9;
  const double tolerance = kSignatureParameterToleranceOverRadius * R;
  const double y = -108.325;
  SpatialSupportBounds a, b;
  a.patch = 204;
  a.SetMeshAlignedBox({568.55, -128.2, 2.85}, {592.75, -102.625, 6.8});
  a.claims = {Claim{494, {583.25, y, 4.8}, {583.55, y, 4.8}},
              Claim{514, {583.55, y, 4.8}, {587.05, y, 4.8}},
              Claim{520, {583.25, y, 4.8}, {583.25, -120.0, 4.8}}};
  b.patch = 205;
  b.SetMeshAlignedBox({583.05, -128.2, 2.85}, {607.25, -102.625, 6.8});
  b.claims = {Claim{646, {589.95, y, 4.8}, {593.0, y, 4.8}},
              Claim{650, {593.0, y, 4.8}, {593.0, -120.0, 4.8}}};
  SECTION("a margins-only overlap is recorded with the S1p pair's 9.50 um")
  {
    const auto overlaps = FindSpatialSupportMarginOverlaps({a, b}, 3, tolerance);
    REQUIRE(overlaps.size() == 1);
    const auto &overlap = overlaps.front();
    CHECK(overlap.first_patch == 204);
    CHECK(overlap.second_patch == 205);
    CHECK(!overlap.claim_in_hull);
    CHECK_THAT(overlap.overlap_min[0], WithinAbs(583.05, 1.0e-12));
    CHECK_THAT(overlap.overlap_max[0], WithinAbs(592.75, 1.0e-12));
    CHECK_THAT(overlap.first_margin_over_second_claims, WithinAbs(2.80, 1.0e-9));
    CHECK_THAT(overlap.second_margin_over_first_claims, WithinAbs(3.80, 1.0e-9));
    CHECK_THAT(overlap.margin_over_margin, WithinAbs(2.90, 1.0e-9));
    config::ElectrostaticSolverData::ResponseCorrectionData data;
    data.models.emplace_back().idx = 1;
    data.models.back().name = "spatialedgecluster_edgecount-19";
    data.models.back().spatial_basis = true;
    data.patches.resize(206);
    for (auto &patch : data.patches)
    {
      patch.model = 1;
    }
    const auto description = DescribeSpatialSupportMarginOverlaps(overlaps, data, 1.0);
    CHECK(description["Count"] == 1);
    CHECK(description["ClaimInHull"] == 0);
    CHECK_THAT(description["DoubleCountedLength"].get<double>(), WithinAbs(9.50, 1.0e-9));
    CHECK_THAT(description["MarginOverClaimsLength"].get<double>(),
               WithinAbs(6.60, 1.0e-9));
    CHECK_THAT(description["MarginOverMarginLength"].get<double>(),
               WithinAbs(2.90, 1.0e-9));
    CHECK(description["Pairs"][0]["ClaimInHull"] == false);
    CHECK(DescribeSpatialSupportMarginOverlapWarning(description).find("9.500000e+00") !=
          std::string::npos);
    // The bridge's cells (feature 26: 0.8056 + 1.2889 + 0.8056) continue both claims: owned
    // once, 1.45 attributed to each coupon by the midpoint x = 588.5 of the claim ends.
    auto Cell = [&](double begin, double end)
    {
      Patch patch;
      patch.origin = {0.5 * (begin + end), y, 4.8};
      patch.axis_u = {0.0, 1.0, 0.0};
      patch.axis_v = {0.0, 0.0, 1.0};
      patch.axis_w = {1.0, 0.0, 0.0};
      patch.longitudinal_cell = {begin - patch.origin[0], end - patch.origin[0]};
      patch.weight = end - begin;
      patch.provenance.feature = 26;
      patch.provenance.stretch = 0;
      patch.provenance.segment = 646;
      return patch;
    };
    std::vector<Patch> bridge = {Cell(587.05, 587.8556), Cell(587.8556, 589.1444),
                                 Cell(589.1444, 589.95)};
    const auto ownership = ApplyContinuationOwnership(bridge, {a, b}, 3, tolerance, R);
    CHECK(ownership.shared_cells == 3);
    CHECK_THAT(ownership.owned_length, WithinAbs(2.90, 1.0e-9));
    CHECK_THAT(ownership.owned_by_support.at(204), WithinAbs(1.45, 1.0e-9));
    CHECK_THAT(ownership.owned_by_support.at(205), WithinAbs(1.45, 1.0e-9));
    for (const auto &patch : bridge)
    {
      CHECK(patch.weight == 0.0);
    }
  }
  SECTION("a claim inside the other's claims hull is a true overlap")
  {
    // B's second claim turns into A's hull: x = 586 from y to -115 (its far end strictly
    // inside A's claims' bounding box x in [583.25, 587.05], y in [-120, -108.325]).
    SpatialSupportBounds reaching = b;
    reaching.claims = {Claim{646, {586.0, y, 4.8}, {593.0, y, 4.8}},
                       Claim{650, {586.0, y, 4.8}, {586.0, -115.0, 4.8}}};
    const auto overlaps = FindSpatialSupportMarginOverlaps({a, reaching}, 3, tolerance);
    REQUIRE(overlaps.size() == 1);
    CHECK(overlaps.front().claim_in_hull);
    // The claim SEGMENT is tested, not only its ends (decision 252): B's claim y = -115
    // from x = 582 to 588 crosses A's hull (x in [583.25, 587.05]) with both ends outside
    // it, while B's own hull (x in [582, 593], y in [-115, -108.325]) holds no end of A's
    // claims strictly inside (A's claims lie on its face y = -108.325).
    SpatialSupportBounds crossing = b;
    crossing.claims = {Claim{646, {589.95, y, 4.8}, {593.0, y, 4.8}},
                       Claim{650, {582.0, -115.0, 4.8}, {588.0, -115.0, 4.8}}};
    const auto crossed = FindSpatialSupportMarginOverlaps({a, crossing}, 3, tolerance);
    REQUIRE(crossed.size() == 1);
    CHECK(crossed.front().claim_in_hull);
    // A claim lying on A's hull face x = 587.05 (A's claims' cut) over y in [-110, -115]
    // touches the hull within the tolerance and is not inside it.
    SpatialSupportBounds grazing = b;
    grazing.claims = {Claim{646, {589.95, y, 4.8}, {593.0, y, 4.8}},
                      Claim{650, {587.05, -110.0, 4.8}, {587.05, -115.0, 4.8}}};
    const auto grazed = FindSpatialSupportMarginOverlaps({a, grazing}, 3, tolerance);
    REQUIRE(grazed.size() == 1);
    CHECK(!grazed.front().claim_in_hull);
  }
  SECTION("separate boxes and claim-less (corner) supports are not pairs")
  {
    SpatialSupportBounds apart = b;
    apart.min[0] = 592.75;
    CHECK(FindSpatialSupportMarginOverlaps({a, apart}, 3, tolerance).empty());
    SpatialSupportBounds corner = b;
    corner.claims.clear();
    CHECK(FindSpatialSupportMarginOverlaps({a, corner}, 3, tolerance).empty());
  }
}

TEST_CASE("SurfaceResponseOperatorSpatialClusterPriorityRawRemainder",
          "[surfaceresponseoperator][scphole][Serial][Parallel]")
{
  // OI-SCP-HOLE (decisions 915 / 918 / 922): the transmon's junction-lead cluster (box
  // x in [-10.9, 10.9], y in [-5.7, 17.7], R = 1.9) drops the convex corner at (12, 12)
  // whole (the corner's window x in [10.1, 13.9] overlaps the box over 0.8); its two arms
  // (R along -x on the island edge y = 12, R along +y) are 3.8 of window of which 3.0 lies
  // OUTSIDE the box ([10.9, 12] of the first arm, the whole second arm): that remainder is
  // the fourth raw class; the arm part inside the box is the cluster coupon's. A corner
  // wholly inside the box (the claw corners at (+-50, 541)) is dropped with no remainder; a
  // corner whose window clears the box is not dropped; an already-owned corner and a
  // Missing key's placeholder support are skipped as the operator skips them.
  using Patch = config::ElectrostaticSolverData::ResponseCorrectionPatchData;
  using Claim = Patch::Provenance::Claim;
  const double R = 1.9;
  config::ElectrostaticSolverData::ResponseCorrectionData data;
  data.matching_radius = R;
  data.models.emplace_back().idx = 1;
  data.models.back().name = "spatialedgecluster_edgecount-10";
  data.models.back().topology = "spatial edge cluster";
  data.models.back().spatial_basis = true;
  data.models.emplace_back().idx = 2;
  data.models.back().name = "convex-corner-90deg";
  data.models.back().topology = "convex corner";
  data.models.back().spatial_basis = true;
  auto AddPatch = [&](int model, int feature, std::array<double, 3> origin)
  {
    auto &patch = data.patches.emplace_back();
    patch.model = model;
    patch.weight = 1.0;
    patch.origin = origin;
    patch.axis_u = {1.0, 0.0, 0.0};
    patch.axis_v = {0.0, 1.0, 0.0};
    patch.axis_w = {0.0, 0.0, 1.0};
    patch.provenance.feature = feature;
    return data.patches.size() - 1;
  };
  auto CornerArms = [&](std::size_t patch, std::array<double, 3> first_arm,
                        std::array<double, 3> second_arm)
  {
    const auto &v = data.patches[patch].origin;
    data.patches[patch].provenance.raw_claims = {
        Claim{7, v, {v[0] + R * first_arm[0], v[1] + R * first_arm[1], v[2]}},
        Claim{8, v, {v[0] + R * second_arm[0], v[1] + R * second_arm[1], v[2]}}};
  };
  auto CornerSupport = [&](std::size_t patch)
  {
    SpatialSupportBounds support;
    support.patch = patch;
    const auto &v = data.patches[patch].origin;
    support.SetMeshAlignedBox({v[0] - R, v[1] - R, -R}, {v[0] + R, v[1] + R, R});
    return support;
  };
  // The cluster (patch 0): its claims are the two lead edges inside its box.
  const auto cluster_patch = AddPatch(1, 11, {0.0, 6.0, 0.0});
  data.patches[cluster_patch].provenance.claims = {
      Claim{1, {-10.9, 12.0, 0.0}, {10.9, 12.0, 0.0}},
      Claim{2, {-10.9, 0.0, 0.0}, {10.9, 0.0, 0.0}}};
  SpatialSupportBounds cluster;
  cluster.patch = cluster_patch;
  cluster.SetMeshAlignedBox({-10.9, -5.7, -1.95}, {10.9, 17.7, 2.0});
  cluster.claims = data.patches[cluster_patch].provenance.claims;
  cluster.matching_radius = R;
  // The straddling corner (patch 1) at (12, 12): the island edge arm along -x, the other
  // arm along +y.
  const auto straddling = AddPatch(2, 34, {12.0, 12.0, 0.0});
  CornerArms(straddling, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0});
  // The corner wholly inside the box (patch 2) at (0, 12) is dropped with no remainder.
  const auto inside = AddPatch(2, 35, {0.0, 12.0, 0.0});
  CornerArms(inside, {-1.0, 0.0, 0.0}, {1.0, 0.0, 0.0});
  // The corner clear of the box (patch 3) at (20, 12) keeps its coupon.
  const auto clear = AddPatch(2, 36, {20.0, 12.0, 0.0});
  CornerArms(clear, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0});
  // An already-owned straddling corner (patch 4: a trimmed cell's weight 0) is skipped.
  const auto owned = AddPatch(2, 37, {-12.0, 12.0, 0.0});
  CornerArms(owned, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0});
  data.patches[owned].weight = 0.0;
  // A second cluster (patch 5) whose box (x in [30, 51.8]) clears every corner's window: a
  // matched box of the coverage feed that removes none of the windows' pieces.
  const auto far_cluster_patch = AddPatch(1, 13, {40.9, 6.0, 0.0});
  data.patches[far_cluster_patch].provenance.claims = {
      Claim{3, {30.0, 12.0, 0.0}, {51.8, 12.0, 0.0}},
      Claim{4, {30.0, 0.0, 0.0}, {51.8, 0.0, 0.0}}};
  SpatialSupportBounds far_cluster;
  far_cluster.patch = far_cluster_patch;
  far_cluster.SetMeshAlignedBox({30.0, -5.7, -1.95}, {51.8, 17.7, 2.0});
  far_cluster.claims = data.patches[far_cluster_patch].provenance.claims;
  far_cluster.matching_radius = R;
  std::vector<SpatialSupportBounds> supports = {cluster,
                                                CornerSupport(straddling),
                                                CornerSupport(inside),
                                                CornerSupport(clear),
                                                CornerSupport(owned),
                                                far_cluster};

  const auto exclusions = FindSpatialClusterPriorityExclusions(supports, data, {owned}, 3);
  REQUIRE(exclusions.size() == 2);
  CHECK(exclusions[0].first == straddling);
  CHECK(exclusions[0].second == cluster_patch);
  CHECK(exclusions[1].first == inside);
  CHECK(exclusions[1].second == cluster_patch);

  const auto record =
      CollectSpatialClusterPriorityPortions(exclusions, data.patches, data, supports, 3, R);
  REQUIRE(record.entries.size() == 2);
  CHECK(record.entries[0].patch == straddling);
  CHECK(record.entries[0].owner == cluster_patch);
  CHECK_THAT(record.entries[0].window_length, WithinAbs(2.0 * R, 1.0e-12));
  CHECK_THAT(record.entries[0].outside_length, WithinAbs(1.1 + R, 1.0e-9));
  CHECK(record.entries[1].patch == inside);
  CHECK_THAT(record.entries[1].window_length, WithinAbs(2.0 * R, 1.0e-12));
  CHECK_THAT(record.entries[1].outside_length, WithinAbs(0.0, 1.0e-12));
  // The raw remainder: the first arm's [10.9, 12] and the whole second arm, in arm order.
  REQUIRE(record.portions.portions.size() == 2);
  CHECK(record.portions.patches[0] == std::vector<std::size_t>{straddling});
  CHECK(record.portions.portions[0].feature == 34);
  CHECK(record.portions.portions[0].topology == "convex corner");
  CHECK(record.portions.portions[0].segment == 7);
  CHECK_THAT(record.portions.portions[0].p0[0], WithinAbs(12.0, 1.0e-12));
  CHECK_THAT(record.portions.portions[0].p1[0], WithinAbs(10.9, 1.0e-9));
  CHECK_THAT(record.portions.portions[0].p1[1], WithinAbs(12.0, 1.0e-12));
  CHECK(record.portions.portions[1].segment == 8);
  CHECK_THAT(record.portions.portions[1].p1[1], WithinAbs(12.0 + R, 1.0e-12));
  CHECK(record.portions.translational == std::vector<bool>{false, false});
  CHECK_THAT(record.portions.length, WithinAbs(1.1 + R, 1.0e-9));
  // Ruling 2276 (review dropcover-r2271 MAJOR-1): the coverage partition's feed. The boxes
  // = the supports with claims (the cluster: token m1, its patch; the far cluster); the
  // inside pieces = what the clip removed (the straddling corner's first arm over [10.1,
  // 10.9], both arms of the corner inside the box), labelled by the dropped patch; the
  // holders per window: the clipping box only, never the far cluster's box (review
  // dropcover-fix-r2295 MINOR-1).
  const auto &windows = record.coverage_windows;
  REQUIRE(windows.boxes.size() == 2);
  CHECK(windows.boxes[0].token == "m1");
  CHECK(windows.boxes[0].model == 1);
  CHECK(windows.boxes[0].patch == static_cast<int>(cluster_patch));
  CHECK(windows.boxes[1].patch == static_cast<int>(far_cluster_patch));
  std::map<std::string, double> inside_length;
  std::map<std::string, int> inside_feature;
  for (const auto &piece : windows.inside)
  {
    inside_length[piece.type] += std::hypot(
        piece.p1[0] - piece.p0[0], piece.p1[1] - piece.p0[1], piece.p1[2] - piece.p0[2]);
    inside_feature[piece.type] = piece.feature;
  }
  const std::string straddling_label = "p" + std::to_string(straddling),
                    inside_label = "p" + std::to_string(inside);
  REQUIRE(inside_length.size() == 2);
  CHECK_THAT(inside_length.at(straddling_label), WithinAbs(R - 1.1, 1.0e-9));
  CHECK_THAT(inside_length.at(inside_label), WithinAbs(2.0 * R, 1.0e-12));
  CHECK(inside_feature.at(straddling_label) == 34);
  CHECK(inside_feature.at(inside_label) == 35);
  CHECK(windows.holders.size() == 2);
  CHECK(windows.holders.at(straddling_label) == std::vector<std::size_t>{0});
  CHECK(windows.holders.at(inside_label) == std::vector<std::size_t>{0});

  const auto description =
      DescribeSpatialClusterPriorityExclusions(record, data.patches, data, supports, 1.0);
  CHECK(description["Count"] == 2);
  CHECK_THAT(description["WindowLength"].get<double>(), WithinAbs(4.0 * R, 1.0e-12));
  CHECK_THAT(description["OutsideLength"].get<double>(), WithinAbs(1.1 + R, 1.0e-9));
  REQUIRE(description["Patches"].size() == 2);
  CHECK(description["Patches"][0]["Patch"] == straddling);
  CHECK(description["Patches"][0]["Feature"] == 34);
  CHECK(description["Patches"][0]["Model"] == "convex-corner-90deg");
  CHECK(description["Patches"][0]["Owner"]["Patch"] == cluster_patch);
  CHECK(description["Patches"][0]["Owner"]["Model"] == "spatialedgecluster_edgecount-10");
  CHECK_THAT(description["Patches"][0]["Owner"]["Box"]["Max"][0].get<double>(),
             WithinAbs(10.9, 1.0e-12));
  CHECK_THAT(description["Patches"][0]["Box"]["Min"][0].get<double>(),
             WithinAbs(12.0 - R, 1.0e-12));
  CHECK(description["RawPortions"]["Count"] == 2);
  CHECK(description["RawPortions"]["ByType"]["convex corner"]["Portions"] == 2);

  // A Missing key's placeholder support (from_signature_box) drops nothing.
  auto placeholder = cluster;
  placeholder.from_signature_box = true;
  CHECK(FindSpatialClusterPriorityExclusions(
            {placeholder, CornerSupport(straddling), CornerSupport(inside)}, data, {}, 3)
            .empty());
  // Two clusters are not this rule's (the margin-overlap record / the abort).
  auto cluster_b = cluster;
  cluster_b.patch = AddPatch(1, 12, {5.0, 6.0, 0.0});
  CHECK(FindSpatialClusterPriorityExclusions({cluster, cluster_b}, data, {}, 3).empty());
}

}  // namespace palace

TEST_CASE("SurfaceResponseOperatorMirrorFormedEdgeWeights",
          "[surfaceresponseoperator][mirror][contract][Serial]")
{
  // Decision 557 (4) / impl-B5 CONTRACT.md sections 2-4: the per-Edge weights of a model
  // placed on a mirror-formed configuration come from the identification's contract (1.0 on
  // the RealPortions' edges, 0.0 on the image edges); an ENTRY stamp (per-Edge Weight, the
  // MirrorFormed record) must agree with it or the placement fails closed by name.
  const nlohmann::json contract = {{"Version", 1},
                                   {"Planes", {0}},
                                   {"RealPortions", {0, 3}},
                                   {"RealLengthOverR", 3.977843},
                                   {"ImageLengthOverR", 3.981844},
                                   {"RealFeatures", {45}},
                                   {"ExtendedFeature", 0},
                                   {"Rule", "test"}};
  // An arc portion chorded into three edges (portion 0), then portions 1, 2, 3.
  const std::vector<int> edge_portions = {0, 0, 0, 1, 2, 3};
  const std::vector<std::optional<double>> unstamped(6, std::nullopt);
  SECTION("an ordinary coupon of the key (no stamp, the O1 b0b764b21b95 case): the "
          "contract alone decides")
  {
    const auto weights = palace::MirrorFormedEdgeWeightsOf(contract, edge_portions,
                                                           unstamped, nullptr, "model", 7);
    CHECK(weights.weights == std::vector<double>{1.0, 1.0, 1.0, 0.0, 0.0, 1.0});
    CHECK_THAT(weights.real_length_fraction,
               Catch::Matchers::WithinAbs(3.977843 / (3.977843 + 3.981844), 1.0e-15));
  }
  SECTION("a consistent ENTRY stamp places exactly as the unstamped coupon")
  {
    const std::vector<std::optional<double>> stamped = {1.0, 1.0, 1.0, 0.0, 0.0, 1.0};
    const nlohmann::json entry = {{"Version", 1},
                                  {"RealPortions", {0, 3}},
                                  {"RealLengthFraction", 3.977843 / (3.977843 + 3.981844)}};
    const auto weights = palace::MirrorFormedEdgeWeightsOf(contract, edge_portions, stamped,
                                                           entry, "model", 7);
    CHECK(weights.weights == std::vector<double>{1.0, 1.0, 1.0, 0.0, 0.0, 1.0});
  }
  SECTION("inconsistent records fail closed by name")
  {
    // A stamped Weight disagreeing with the contract.
    std::vector<std::optional<double>> flipped = {1.0, 1.0, 1.0, 1.0, 0.0, 1.0};
    CHECK_THROWS_WITH(
        palace::MirrorFormedEdgeWeightsOf(contract, edge_portions, flipped, nullptr,
                                          "model", 7),
        Catch::Matchers::ContainsSubstring("ENTRY stamps edge 3") &&
            Catch::Matchers::ContainsSubstring("inconsistent MirrorFormed record"));
    // ENTRY RealPortions differing from the contract's.
    const nlohmann::json other = {{"Version", 1}, {"RealPortions", {1, 2}}};
    CHECK_THROWS_WITH(
        palace::MirrorFormedEdgeWeightsOf(contract, edge_portions, unstamped, other,
                                          "model", 7),
        Catch::Matchers::ContainsSubstring("ENTRY RealPortions [1,2] differ"));
    // An ENTRY RealLengthFraction off the contract's by more than the signature tolerance.
    const nlohmann::json fraction = {
        {"Version", 1}, {"RealPortions", {0, 3}}, {"RealLengthFraction", 0.6}};
    CHECK_THROWS_WITH(palace::MirrorFormedEdgeWeightsOf(contract, edge_portions, unstamped,
                                                        fraction, "model", 7),
                      Catch::Matchers::ContainsSubstring("ENTRY RealLengthFraction") &&
                          Catch::Matchers::ContainsSubstring("differs from the contract"));
    // An Edge on no Signature portion (a legacy model).
    const std::vector<int> legacy = {0, 0, 0, 1, 2, -1};
    CHECK_THROWS_WITH(
        palace::MirrorFormedEdgeWeightsOf(contract, legacy, unstamped, nullptr, "model", 7),
        Catch::Matchers::ContainsSubstring("lies on no Signature portion"));
    // A contract whose RealPortions cover every edge (not mirror-formed) or none.
    nlohmann::json all = contract;
    all["RealPortions"] = {0, 1, 2, 3};
    CHECK_THROWS_WITH(palace::MirrorFormedEdgeWeightsOf(all, edge_portions, unstamped,
                                                        nullptr, "model", 7),
                      Catch::Matchers::ContainsSubstring("both real and image edges"));
    nlohmann::json none = contract;
    none["RealPortions"] = nlohmann::json::array();
    CHECK_THROWS_WITH(palace::MirrorFormedEdgeWeightsOf(none, edge_portions, unstamped,
                                                        nullptr, "model", 7),
                      Catch::Matchers::ContainsSubstring("RealPortions are empty"));
  }
}

namespace palace
{

namespace
{

// The file name RebalanceMesh gives the SaveAdaptMesh mesh (upstream's rule, SD-302):
// gzip-compressed ".meshgz" when MFEM is built with zlib, ".mesh" otherwise. MFEM's
// named_ifgzstream reads either form.
std::string SavedAdaptMeshName(const std::string &stem)
{
#if defined(MFEM_USE_ZLIB)
  return stem + ".meshgz";
#else
  return stem + ".mesh";
#endif
}

// Rulings 2059 / 2060 (P4 S2): a coverage cell's covered correction factor F = fabricated /
// served is compared between two runs on its two ingredients, not on the ratio. A cell
// without raw field (a within-R raw W at the field noise, W ~ delta^2 E_elec) has a served
// energy of order-one relative scatter between partitions and F is then a ratio of noise
// (MEASURED on the islands fixture: W / E_elec ~ 1e-30 on the merged head's adapted mesh
// and on the initial mesh of both builds, F ~ 1e29). The served energy is compared with a
// field-noise tolerance, 2 delta_b sqrt(W E_elec) + delta_b^2 E_elec (W = |E0 + noise|^2,
// |noise| <= delta_b sqrt(E_elec)), plus the relative tolerance x the first run's W; the
// fabricated energy (no noise term: it is the library's response to the field) relative.
struct CoveredFactorIngredients
{
  double within;      // W within-R raw (J)
  double served;      // the served raw energy, W (1 - uncovered share)
  double fabricated;  // the covered corrected energy, F x served
};

CoveredFactorIngredients CoveredFactorIngredientsOf(double within, double uncovered_share,
                                                    double factor)
{
  const double served = within * (1.0 - uncovered_share);
  return {within, served, factor * served};
}

struct CoveredFactorReproduction
{
  bool served = false;
  bool fabricated = false;
  bool Pass() const { return served && fabricated; }
};

CoveredFactorReproduction
CompareCoveredFactorIngredients(const CoveredFactorIngredients &first,
                                const CoveredFactorIngredients &second, double e_elec,
                                double delta_b, double relative_tolerance)
{
  // A non-finite ingredient (the NaN of a cell without served energy) must be reproduced as
  // such.
  auto Same = [](double a, double b, double tolerance)
  {
    if (!std::isfinite(a) || !std::isfinite(b))
    {
      return (std::isnan(a) && std::isnan(b)) || a == b;
    }
    return std::abs(b - a) <= tolerance;
  };
  const double within = std::max(std::abs(first.within), std::abs(second.within));
  const double served_tolerance = 2.0 * delta_b * std::sqrt(within * std::abs(e_elec)) +
                                  delta_b * delta_b * std::abs(e_elec) +
                                  relative_tolerance * std::abs(first.within);
  CoveredFactorReproduction result;
  result.served = Same(first.served, second.served, served_tolerance);
  result.fabricated =
      Same(first.fabricated, second.fabricated,
           relative_tolerance * std::max(std::abs(first.fabricated), 1.0e-30));
  return result;
}

// delta_b = 1e-13: the islands fixture's solver tolerances (Solver.Linear.Tol and
// ResponseCorrection.SolveTol = 1e-13) and 100 x the MEASURED field noise (~1e-15 of
// sqrt(E_elec) on a cell without raw field; P4 REPORT STEP 100). The relative tolerance
// 1e-10 is tighter than the table's 1e-8 (MEASURED: the fabricated energies reproduce to
// <= 5.5e-13 at 2 ranks on both builds).
constexpr double covered_factor_delta_b = 1.0e-13;
constexpr double covered_factor_relative_tolerance = 1.0e-10;

}  // namespace

// Decision 899 (OI-DESIGN-L-ARC-ADAPT): a run whose INPUT mesh is the saved adapted mesh of an
// AMR run (SaveAdaptMesh, the MFEM nonconforming format) identifies on the ROOT level of
// that mesh — the producing run's initial mesh — so it reproduces the producing run's
// identification (the features, keys, matched lengths and patches the producer carried
// through its own AMR) and, on the same final mesh with the same patches, its final-cycle
// corrected energies to solver roundoff. Two fixtures: (a) two rounded islands with linear
// fillets (bend arcs) whose corners form one SpatialEdgeCluster matched by a version-2
// Signature model, 2 nonconforming AMR cycles; (b) the cracked 3D CPW (two PEC sheets, the
// isolated-edge patches per segment cell, no EdgeFrameNormal: the process side comes from
// the two crack copies), 3 cycles. On main the follow-on identifies on the leaf perimeter:
// (a) a split perimeter (more segments / vertices), (b) more patches (the segment cells)
// and UndeterminedProcessSide exclusions where the crack copies were refined differently.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator saved adapted mesh reproduces the producing run",
                 "[surfaceresponseoperator][3d][adaptid][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  MPI_Comm comm = Mpi::World();
  auto ReadJson = [](const fs::path &path)
  {
    std::ifstream input(path);
    REQUIRE(input);
    return json::parse(input);
  };

  // The producer (AMR with SaveAdaptMesh) and the follow-on on its saved mesh, then the
  // comparison of the identification, the patch table and the corrected energies.
  auto ProduceAndFollow = [&](json config, const std::string &stem, long long initial_ne,
                              const std::string &placed_model)
  {
    const fs::path producer_dir = temp.temp_dir / (stem + "-producer");
    const fs::path follow_on_dir = temp.temp_dir / (stem + "-follow-on");
    const fs::path saved_mesh_path =
        producer_dir /
        SavedAdaptMeshName(
            fs::path(config["Model"]["Mesh"].get<std::string>()).stem().string());
    config["Problem"]["Output"] = producer_dir.string();
    test::RunElectrostatic(config);
    Mpi::Barrier(comm);
    REQUIRE(fs::is_regular_file(saved_mesh_path));
    json follow_on = config;
    follow_on["Model"]["Mesh"] = saved_mesh_path.string();
    follow_on["Model"]["Refinement"] = {{"MaxIts", 0}};
    follow_on["Problem"]["Output"] = follow_on_dir.string();
    test::RunElectrostatic(follow_on);
    Mpi::Barrier(comm);
    // The premise of the comparison: the saved mesh's perimeter carries
    // refinement-generated vertices, read as the LEAF perimeter (the post-processing
    // extraction, unchanged by decision 899) of both meshes loaded through the same path
    // (the initial mesh's sheets cracked at load, the saved mesh's as saved): more segments
    // on the saved mesh. Without them the identification comparison would hold vacuously.
    auto LeafSegments = [&](const json &run)
    {
      IoData iodata(run, false);
      auto mesh = mesh::ReadMesh(iodata, comm);
      return ExtractMetalEdgeGeometry(*mesh, iodata.boundaries,
                                      JointNoiseExtractionFor(iodata.boundaries))
          .segments.size();
    };
    const std::size_t initial_leaf_segments = LeafSegments(config);
    const std::size_t saved_leaf_segments = LeafSegments(follow_on);
    if (!Mpi::Root(comm))
    {
      return;
    }
    CHECK(saved_leaf_segments > initial_leaf_segments);
    {
      mfem::named_ifgzstream saved(saved_mesh_path.string());
      std::string header;
      std::getline(saved, header);
      CHECK(header == "MFEM NC mesh v1.0");
    }
    const json producer_meta = ReadJson(producer_dir / "palace.json");
    const json follow_on_meta = ReadJson(follow_on_dir / "palace.json");
    // The producer refined the mesh and the follow-on solved on that mesh.
    CHECK(producer_meta["Problem"]["MeshElements"] ==
          follow_on_meta["Problem"]["MeshElements"]);
    CHECK(producer_meta["Problem"]["MeshElements"].get<long long int>() > initial_ne);

    // The identification: the same perimeter (segments, vertices, chains, components), the
    // same models with the same patch counts, the same uncovered length.
    const auto &producer_response = producer_meta["SurfaceResponse"];
    const auto &follow_on_response = follow_on_meta["SurfaceResponse"];
    for (const char *key : {"MetalSegments", "MetalVertices", "PhysicalChains",
                            "MetalComponents", "PhysicalComponents"})
    {
      CHECK(producer_response["Geometry"][key] == follow_on_response["Geometry"][key]);
    }
    REQUIRE(producer_response["ModelCatalog"].size() ==
            follow_on_response["ModelCatalog"].size());
    bool model_placed = false;
    for (std::size_t m = 0; m < producer_response["ModelCatalog"].size(); m++)
    {
      const auto &producer_model = producer_response["ModelCatalog"][m];
      const auto &follow_on_model = follow_on_response["ModelCatalog"][m];
      CHECK(producer_model["Name"] == follow_on_model["Name"]);
      CHECK(producer_model["PatchCount"] == follow_on_model["PatchCount"]);
      if (producer_model["Name"] == placed_model)
      {
        model_placed = producer_model["PatchCount"].get<int>() >= 1 &&
                       follow_on_model["PatchCount"].get<int>() >= 1;
      }
    }
    CHECK(model_placed);
    CHECK(producer_response["Diagnostics"]["Uncovered"]["Length"] ==
          follow_on_response["Diagnostics"]["Uncovered"]["Length"]);

    // The patch table: the same rows (model, origin, axes, weight) to roundoff.
    const auto producer_rows = ReadPatchRows(producer_dir / "surface-response-patches.csv");
    const auto follow_on_rows =
        ReadPatchRows(follow_on_dir / "surface-response-patches.csv");
    REQUIRE(producer_rows.size() == follow_on_rows.size());
    REQUIRE(!producer_rows.empty());
    for (std::size_t r = 0; r < producer_rows.size(); r++)
    {
      REQUIRE(producer_rows[r].size() == follow_on_rows[r].size());
      REQUIRE(producer_rows[r].size() == 14);
      CHECK(std::stoi(producer_rows[r][0]) == std::stoi(follow_on_rows[r][0]));
      for (std::size_t c = 1; c < producer_rows[r].size(); c++)
      {
        CHECK_THAT(std::stod(follow_on_rows[r][c]),
                   WithinAbs(std::stod(producer_rows[r][c]), 1.0e-12));
      }
    }

    // The corrected energies of the producer's last cycle (its final postprocessing files)
    // and of the follow-on on the same mesh with the same patches: 1e-8 relative at the
    // same solver tolerance.
    auto CompareTable = [&](const std::string &name)
    {
      Table producer_table = test::LoadCsv(producer_dir / name);
      Table follow_on_table = test::LoadCsv(follow_on_dir / name);
      REQUIRE(producer_table.n_cols() == follow_on_table.n_cols());
      REQUIRE(producer_table.n_cols() > 0);
      // 1e-8 relative; an entry at roundoff of the table's scale (a zero energy, a closure
      // residual) is read against that scale. The scale is taken over the FINITE entries
      // only and a non-finite entry (the +inf Q of an interface without LossTan, a NaN of
      // an absent evaluation) must be reproduced as such: an infinite scale would make
      // every finite comparison vacuous. Lane L1: the coverage columns are APPENDED after
      // main's columns (DESIGN-v2 s4.3) and the scale is taken over main's columns only,
      // so that main's columns keep main's check: an appended covered correction factor (a
      // covered corrected energy over a near-zero within-R raw W, of order 1e11 here)
      // would make every other comparison vacuous. An appended status must be reproduced
      // exactly; a finite covered correction factor is compared on its ingredients below
      // (rulings 2059 / 2060: on a cell without raw field it is a ratio of noise), a
      // non-finite one must be reproduced as such; every other appended column by main's
      // rule.
      constexpr std::array<std::string_view, 14> coverage_header_stems = {
          "coverage Type",
          "W within-R raw",
          "uncovered raw share of W",
          "Type uncovered raw share of W",
          "Type method-gap raw share of W",
          "Type pending-model share of W",
          "Type covered correction factor",
          "coverage status",
          "regime status",
          "loop remainder unserved (J)",
          "loop remainder of excluded patches kept raw twice (J)",
          "method-gap raw share of W ",
          "pending-model share of W ",
          "covered correction factor "};
      auto HeaderStartsWith = [](const std::string &header, std::string_view stem)
      { return header.compare(0, stem.size(), stem) == 0; };
      std::size_t n_main_cols = producer_table.n_cols();
      for (std::size_t c = 0; c < producer_table.n_cols(); c++)
      {
        const std::string &header = producer_table[c].header_text;
        if (std::any_of(coverage_header_stems.begin(), coverage_header_stems.end(),
                        [&](std::string_view stem)
                        { return HeaderStartsWith(header, stem); }))
        {
          n_main_cols = c;
          break;
        }
      }
      double table_scale = 0.0;
      for (std::size_t c = 0; c < n_main_cols; c++)
      {
        for (const double value : producer_table[c].data)
        {
          if (std::isfinite(value))
          {
            table_scale = std::max(table_scale, std::abs(value));
          }
        }
      }
      REQUIRE(table_scale > 0.0);
      for (std::size_t c = 0; c < producer_table.n_cols(); c++)
      {
        const Column &producer_column = producer_table[c];
        const Column &follow_on_column = follow_on_table[c];
        REQUIRE(producer_column.data.size() == follow_on_column.data.size());
        REQUIRE(follow_on_column.header_text == producer_column.header_text);
        CHECK(follow_on_column.text == producer_column.text);
        const bool covered_factor =
            c >= n_main_cols && producer_column.header_text.find(
                                    "covered correction factor") != std::string::npos;
        for (std::size_t i = 0; i < producer_column.data.size(); i++)
        {
          if (!std::isfinite(producer_column.data[i]))
          {
            CHECK(((std::isnan(producer_column.data[i]) &&
                    std::isnan(follow_on_column.data[i])) ||
                   follow_on_column.data[i] == producer_column.data[i]));
            continue;
          }
          if (covered_factor)
          {
            continue;
          }
          const double scale =
              std::max({std::abs(producer_column.data[i]), 1.0e-6 * table_scale, 1.0e-30});
          CHECK_THAT(follow_on_column.data[i],
                     WithinAbs(producer_column.data[i], 1.0e-8 * scale));
        }
      }
    };
    CompareTable("surface-Q-corrected.csv");
    CompareTable("terminal-C-corrected.csv");
    CompareTable("surface-response-model-energy.csv");

    // The covered correction factor of each coverage cell on its ingredients (rulings 2059
    // / 2060): the served and fabricated energies from the coverage table, E_elec from the
    // producer's surface-Q-corrected.csv row of the same i.
    const Table producer_coverage =
        test::LoadCsv(producer_dir / "surface-response-coverage.csv");
    const Table follow_on_coverage =
        test::LoadCsv(follow_on_dir / "surface-response-coverage.csv");
    const Table producer_q = test::LoadCsv(producer_dir / "surface-Q-corrected.csv");
    const Column &q_index = test::ColumnByHeader(producer_q, "i");
    const Column &q_e_elec = test::ColumnByHeader(producer_q, "E_elec raw (J)");
    auto Ingredients = [](const Table &coverage, std::size_t r)
    {
      return CoveredFactorIngredientsOf(
          test::ColumnByHeader(coverage, "W within-R raw (J)").data[r],
          test::ColumnByHeader(coverage, "uncovered raw share of W").data[r],
          test::ColumnByHeader(coverage, "covered correction factor").data[r]);
    };
    const Column &coverage_index = test::ColumnByHeader(producer_coverage, "i");
    REQUIRE(coverage_index.data.size() ==
            test::ColumnByHeader(follow_on_coverage, "i").data.size());
    REQUIRE(!coverage_index.data.empty());
    for (std::size_t r = 0; r < coverage_index.data.size(); r++)
    {
      CHECK(test::ColumnByHeader(follow_on_coverage, "Type").text[r] ==
            test::ColumnByHeader(producer_coverage, "Type").text[r]);
      const auto q_row =
          std::find(q_index.data.begin(), q_index.data.end(), coverage_index.data[r]);
      REQUIRE(q_row != q_index.data.end());
      const double e_elec =
          q_e_elec.data[static_cast<std::size_t>(q_row - q_index.data.begin())];
      const auto producer_cell = Ingredients(producer_coverage, r);
      const auto follow_on_cell = Ingredients(follow_on_coverage, r);
      INFO("coverage row " << r << " (i = " << coverage_index.data[r] << ", "
                           << test::ColumnByHeader(producer_coverage, "Type").text[r]
                           << "): W " << producer_cell.within << " / "
                           << follow_on_cell.within << ", served " << producer_cell.served
                           << " / " << follow_on_cell.served << ", fabricated "
                           << producer_cell.fabricated << " / " << follow_on_cell.fabricated
                           << ", E_elec " << e_elec);
      const auto reproduction = CompareCoveredFactorIngredients(
          producer_cell, follow_on_cell, e_elec, covered_factor_delta_b,
          covered_factor_relative_tolerance);
      CHECK(reproduction.served);
      CHECK(reproduction.fabricated);
    }
  };

  // (a) The rounded islands: the initial mesh (written for the driver), the cluster's
  // Signature on it, the library (the spatial cluster library's isolated edge and convex
  // corner, the rounded library's fillet corner, the cluster as a Signature model).
  {
    const fs::path mesh_path = temp.temp_dir / "adaptid-islands.mesh";
    const fs::path library_path = temp.temp_dir / "fabrication-process-adaptid-3d.json";
    json config = HighOrderSpatialConfig(crack_policy);
    auto spatial_mesh = MakeIslandMesh(true, false, false, true);
    if (Mpi::Root(comm))
    {
      mfem::Mesh serial = MakeSerialIslandMesh(true, false, false, true);
      std::ofstream output(mesh_path);
      serial.Print(output);
    }
    Mpi::Barrier(comm);
    const auto requirements_path =
        temp.temp_dir / "surface-response-requirements-adaptid.json";
    {
      IoData iodata(config, false);
      iodata.boundaries.cracked_attributes.insert(9);
      iodata.boundaries.cracked_attributes.insert(10);
      WriteSurfaceResponseRequirements(iodata, *spatial_mesh, requirements_path.string());
    }
    const json requirements = ReadJson(requirements_path);
    const auto cluster_feature = std::find_if(
        requirements["Identification"]["Features"].begin(),
        requirements["Identification"]["Features"].end(),
        [](const auto &feature) { return feature["Type"] == "SpatialEdgeCluster"; });
    REQUIRE(cluster_feature != requirements["Identification"]["Features"].end());
    if (Mpi::Root(comm))
    {
      json library = ReadJson(spatial_cluster_library_3d_path);
      const json rounded = ReadJson(rounded_library_3d_path);
      library["Name"] = "unit-test-process-adaptid-3d";
      library["Models"].push_back(rounded["Models"][1]);
      auto &signature_model = library["Models"][2];
      signature_model["Name"] = "adaptid-signature-cluster";
      signature_model["Signature"] = (*cluster_feature)["Signature"];
      signature_model.erase("Edges");
      std::ofstream output(library_path);
      output << library.dump(2) << "\n";
    }
    Mpi::Barrier(comm);
    config["Model"]["Mesh"] = mesh_path.string();
    config["Model"]["L0"] = 1.0;  // the fixture matrices' within-R rows are at R = 0.2 m
    config["Model"]["Refinement"] = {{"MaxIts", 2},           {"Tol", 1.0e-12},
                                     {"UpdateFraction", 0.5}, {"Nonconformal", true},
                                     {"SaveAdaptMesh", true}, {"MaxNCLevels", 8}};
    auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
    correction["Library"] = library_path.string();
    correction.erase("PatchConstruction");  // Features (the default)
    correction["UnmatchedPolicy"] = "Warn";
    // The same solver tolerances in both runs, tight enough for the 1e-8 energy bar under
    // a different partition of the same mesh (the producer's rebalanced one, the
    // follow-on's fresh one).
    correction["Developer"] = true;
    correction["SolveTol"] = 1.0e-13;
    config["Solver"]["Linear"] = {{"Tol", 1.0e-13}, {"MaxIts", 400}};
    ProduceAndFollow(config, "adaptid-islands", spatial_mesh->GetGlobalNE(),
                     "adaptid-signature-cluster");
  }

  // (b) The cracked 3D CPW (test mesh cpw3d-surface-nc.msh: PEC trace 1 / ground 2, the SA
  // sheet 3, substrate 1 / vacuum 2; no EdgeFrameNormal: the process side comes from the
  // two crack copies): the producer is a plain electrostatic AMR run (3 cycles, the metal
  // perimeter refined on one crack side or the other) and the identification is compared
  // at the requirements level (the dry run writes the manifest and the patch table without
  // reading response matrices) on the initial mesh and on the saved mesh.
  // Rulings 1611 / 1615 (P3-26; MEASURED, P3C-REPORT STEP 14): under the legacy form the
  // crack perturbation (Model.CrackDisplacementFactor, default 1e-12 x h_min) moves the two
  // copies of a sheet off its plane in opposite directions, so each copy's faces tilt by
  // +-2.05293e-12 rad here; the frame's process normal is the normalised sum of the
  // supporting faces' sign-aligned normals (BuildMetalEdgeProcessNormals), so the tilts
  // cancel with 2 + 2 faces on the initial mesh and do not with 2 + 8 on the saved mesh
  // (one copy refined): AxisUY = AxisVX = 6 / 10 x 2.05293e-12 = 1.2317579561726798e-12
  // (OI-UNIT-SAVED-MESH-PATCH-AXIS-CRACK-DISPLACEMENT-LEGACY; the new default has no crack
  // and no displacement: exact frames). So the legacy comparison runs (b1) with the factor
  // 0 (coincident copies) at the strict 1e-12 bound, and (b2) with the production default
  // factor, its Axis columns bounded by the largest tilt between the two copies of a face,
  // measured on the initial mesh's own face normals, every other column at 1e-12; (b1) and
  // (b2) have the same identification and patch table outside the Axis columns. That bound
  // is the angle between the two copies (|n_a + n_b| = 2 x each copy's tilt from the sheet
  // plane, 4.10586e-12 here), the worst case for two frames tilted to opposite sides;
  // ruling 1615 names the per-copy tilt (P3-C review m-3: put to the supervisor by the P3
  // lead).
  {
    const fs::path mesh_path = fs::path(PALACE_TEST_DATA_DIR) / "mesh/cpw3d-surface-nc.msh";
    struct CpwComparison
    {
      json initial_identification, adapted_identification;
      std::vector<std::string> header;
      std::vector<std::vector<std::string>> initial_rows, adapted_rows;
      int copy_pairs = 0;  // the face pairs of the two crack copies (initial mesh)
      double largest_copy_tilt = 0.0;  // max |n_a + n_b| over those pairs (unit normals)
    };
    // The faces of the two crack copies of a sheet coincide up to the crack perturbation:
    // pairs of boundary elements with the same centre (1e-9 x the mesh extent) and opposite
    // normals; the angle between a pair's sign-aligned normals is |n_a + n_b|.
    auto CrackCopyTilt = [](mfem::ParMesh &serial)
    {
      struct Face
      {
        std::array<double, 3> centre, normal;
      };
      std::vector<Face> faces;
      mfem::Vector centre(3), normal(3);
      for (int be = 0; be < serial.GetNBE(); be++)
      {
        auto *T = serial.GetBdrElementTransformation(be);
        const auto &ip = mfem::Geometries.GetCenter(T->GetGeometryType());
        T->SetIntPoint(&ip);
        T->Transform(ip, centre);
        mfem::CalcOrtho(T->Jacobian(), normal);
        normal /= normal.Norml2();
        faces.push_back(
            {{centre(0), centre(1), centre(2)}, {normal(0), normal(1), normal(2)}});
      }
      std::sort(faces.begin(), faces.end(),
                [](const Face &a, const Face &b) { return a.centre[0] < b.centre[0]; });
      mfem::Vector bbmin, bbmax;
      mesh::GetAxisAlignedBoundingBox(serial, bbmin, bbmax);
      double extent = 0.0;
      for (int d = 0; d < 3; d++)
      {
        extent = std::max(extent, bbmax[d] - bbmin[d]);
      }
      const double tolerance = 1.0e-9 * extent;
      int pairs = 0;
      double tilt = 0.0;
      for (std::size_t i = 0; i < faces.size(); i++)
      {
        for (std::size_t j = i + 1;
             j < faces.size() && faces[j].centre[0] - faces[i].centre[0] <= tolerance; j++)
        {
          double distance = 0.0, dot = 0.0, sum_squared = 0.0;
          for (int d = 0; d < 3; d++)
          {
            distance =
                std::max(distance, std::abs(faces[j].centre[d] - faces[i].centre[d]));
            dot += faces[i].normal[d] * faces[j].normal[d];
            sum_squared += (faces[i].normal[d] + faces[j].normal[d]) *
                           (faces[i].normal[d] + faces[j].normal[d]);
          }
          if (distance <= tolerance && dot < 0.0)
          {
            pairs++;
            tilt = std::max(tilt, std::sqrt(sum_squared));
          }
        }
      }
      return std::make_pair(pairs, tilt);
    };
    // The producer (plain electrostatic AMR, 3 cycles, the metal perimeter refined on one
    // crack side or the other), then the identification dry runs on the initial mesh and on
    // the saved mesh (the requirements and the patch table without response matrices). An
    // unset factor = the production default. Root only returns the tables.
    auto RunCpw = [&](std::optional<double> crack_displacement_factor,
                      const std::string &tag) -> std::optional<CpwComparison>
    {
      const fs::path producer_dir = temp.temp_dir / ("adaptid-cpw-producer" + tag);
      const fs::path saved_mesh_path =
          producer_dir / SavedAdaptMeshName("cpw3d-surface-nc");
      json dielectric = {{"Thickness", 2.0e-3},
                         {"AutomaticEdges", true},
                         {"EdgeDistances", {2.0}},
                         {"LocalizeEdgeEnergy", false}};
      json sa = dielectric, ms = dielectric, ma = dielectric;
      sa.update({{"Index", 1},
                 {"Attributes", {3}},
                 {"Type", "SA"},
                 {"Permittivity", 4.0},
                 {"LossTan", 2.0e-3}});
      ms.update({{"Index", 2},
                 {"Attributes", {1, 2}},
                 {"Type", "MS"},
                 {"Permittivity", 11.47},
                 {"LossTan", 3.0e-4}});
      ma.update({{"Index", 3},
                 {"Attributes", {1, 2}},
                 {"Type", "MA"},
                 {"Permittivity", 10.0},
                 {"LossTan", 3.0e-2}});
      json config = {
          {"Problem", {{"Type", "Electrostatic"}, {"Output", producer_dir.string()}}},
          {"Model",
           {{"Mesh", mesh_path.string()},
            {"L0", 1.0e-6},
            {"Refinement",
             {{"MaxIts", 3},
              {"Tol", 1.0e-12},
              {"UpdateFraction", 0.7},
              {"Nonconformal", true},
              {"SaveAdaptMesh", true},
              {"MaxNCLevels", 8}}}}},
          {"Domains",
           {{"Materials",
             {{{"Attributes", {1}}, {"Permittivity", 11.47}},
              {{"Attributes", {2}}, {"Permittivity", 1.0}}}}}},
          {"Boundaries",
           {{"Ground", {{"Attributes", {2, 4}}}},
            {"Terminal", {{{"Index", 1}, {"Attributes", {1}}}}},
            {"Postprocessing", {{"Dielectric", {sa, ms, ma}}}}}},
          {"Solver", {{"Order", 1}, {"Linear", {{"Tol", 1.0e-10}, {"MaxIts", 500}}}}}};
      test::ApplyCrackPolicy(config, crack_policy);  // explicit crack policy (P3-23)
      if (crack_displacement_factor)
      {
        config["Model"]["CrackDisplacementFactor"] = *crack_displacement_factor;
      }
      test::RunElectrostatic(config);
      Mpi::Barrier(comm);
      REQUIRE(fs::is_regular_file(saved_mesh_path));

      json identify = config;
      identify["Model"]["Refinement"] = {{"MaxIts", 0}};
      // The developer switch: the legacy crack form cracks the interior Ground sheets
      // (CUT-PLAN step 5a).
      identify["Solver"]["Electrostatic"] = {{"ResponseCorrection",
                                              {{"Library", library_3d_path.string()},
                                               {"TargetInterfaces", {1, 2, 3}},
                                               {"UnmatchedPolicy", "Warn"},
                                               {"TraceCoupling", "Collocated"},
                                               {"Developer", true}}}};
      // Beside the dry run, the LEAF perimeter of the mesh (the post-processing extraction,
      // unchanged by decision 899): its segment count on the saved mesh exceeds the initial
      // mesh's when the AMR refined the perimeter, the premise of the comparison below (the
      // identification then merges the refinement vertices out; without them the comparison
      // would hold vacuously).
      auto Identify = [&](const fs::path &mesh_file, const std::string &stem)
      {
        json run = identify;
        run["Model"]["Mesh"] = mesh_file.string();
        const fs::path out_dir = temp.temp_dir / (stem + tag);
        run["Problem"]["Output"] = out_dir.string();
        if (Mpi::Root(comm))
        {
          fs::create_directories(out_dir);
        }
        Mpi::Barrier(comm);
        IoData iodata(run, false);
        auto mesh = mesh::ReadMesh(iodata, comm);
        const fs::path requirements_path = out_dir / "surface-response-requirements.json";
        WriteSurfaceResponseRequirements(iodata, *mesh, requirements_path.string());
        Mpi::Barrier(comm);
        const auto leaf_perimeter = ExtractMetalEdgeGeometry(
            *mesh, iodata.boundaries, JointNoiseExtractionFor(iodata.boundaries));
        return std::make_tuple(requirements_path, out_dir / "surface-response-patches.csv",
                               leaf_perimeter.segments.size());
      };
      const auto [initial_requirements, initial_patches, initial_leaf_segments] =
          Identify(mesh_path, "adaptid-cpw-initial");
      const auto [adapted_requirements, adapted_patches, adapted_leaf_segments] =
          Identify(saved_mesh_path, "adaptid-cpw-adapted");
      if (!Mpi::Root(comm))
      {
        return std::nullopt;
      }
      // The saved mesh's perimeter carries refinement-generated vertices.
      CHECK(adapted_leaf_segments > initial_leaf_segments);
      CpwComparison result;
      result.initial_identification = ReadJson(initial_requirements)["Identification"];
      result.adapted_identification = ReadJson(adapted_requirements)["Identification"];
      result.initial_rows = ReadPatchRows(initial_patches);
      result.adapted_rows = ReadPatchRows(adapted_patches);
      {
        std::ifstream input(initial_patches);
        std::string line, field;
        std::getline(input, line);
        std::stringstream stream(line);
        while (std::getline(stream, field, ','))
        {
          result.header.push_back(field);
        }
      }
      // The initial mesh as the identification loads it, read serially on the root.
      json initial_run = identify;
      initial_run["Model"]["Mesh"] = mesh_path.string();
      IoData iodata(initial_run, false);
      auto serial_mesh = mesh::ReadMesh(iodata, MPI_COMM_SELF);
      std::tie(result.copy_pairs, result.largest_copy_tilt) = CrackCopyTilt(*serial_mesh);
      return result;
    };
    // The dry-run table carries text columns (Topology, Model) beside the numbers.
    auto Number = [](const std::string &field) -> std::optional<double>
    {
      std::size_t consumed = 0;
      try
      {
        const double value = std::stod(field, &consumed);
        return consumed == field.size() ? std::optional<double>(value) : std::nullopt;
      }
      catch (const std::exception &)
      {
        return std::nullopt;
      }
    };
    auto RowText = [](const std::vector<std::string> &row)
    {
      std::string text;
      for (const auto &field : row)
      {
        text += (text.empty() ? "" : ",") + field;
      }
      return text;
    };
    // Two identifications agree: features, exclusions and the patch table (the Axis columns
    // within axis_bound, every other number within 1e-12, the text columns equal).
    auto CheckSameIdentification =
        [&](const json &a_identification, const json &b_identification,
            const std::vector<std::string> &header,
            const std::vector<std::vector<std::string>> &a_rows,
            const std::vector<std::vector<std::string>> &b_rows, double axis_bound)
    {
      CHECK(b_identification["GeometryDigest"] == a_identification["GeometryDigest"]);
      REQUIRE(b_identification["Features"].size() == a_identification["Features"].size());
      REQUIRE(a_identification["Features"].size() >= 4);
      for (std::size_t f = 0; f < a_identification["Features"].size(); f++)
      {
        const auto &a = a_identification["Features"][f];
        const auto &b = b_identification["Features"][f];
        CHECK(a["Type"] == b["Type"]);
        CHECK(a["Hash"] == b["Hash"]);
        CHECK(a["Match"]["Status"] == b["Match"]["Status"]);
        CHECK_THAT(b["Length"].get<double>(), WithinRel(a["Length"].get<double>(), 1.0e-9));
      }
      CHECK(b_identification["Exclusions"] == a_identification["Exclusions"]);
      REQUIRE(a_rows.size() == b_rows.size());
      REQUIRE(!a_rows.empty());
      for (std::size_t r = 0; r < a_rows.size(); r++)
      {
        REQUIRE(a_rows[r].size() == b_rows[r].size());
        INFO("first patch row " << r << ": " << RowText(a_rows[r]));
        INFO("second patch row " << r << ": " << RowText(b_rows[r]));
        for (std::size_t c = 0; c < a_rows[r].size(); c++)
        {
          const auto a_value = Number(a_rows[r][c]);
          const auto b_value = Number(b_rows[r][c]);
          const std::string name = c < header.size() ? header[c] : "?";
          if (a_value && b_value)
          {
            const bool axis = name.rfind("Axis", 0) == 0;
            INFO("patch row " << r << " column " << c << " " << name << " first "
                              << a_rows[r][c] << " second " << b_rows[r][c] << " bound "
                              << (axis ? axis_bound : 1.0e-12));
            CHECK_THAT(*b_value, WithinAbs(*a_value, axis ? axis_bound : 1.0e-12));
          }
          else
          {
            CHECK(a_rows[r][c] == b_rows[r][c]);
          }
        }
      }
    };
    if (crack_policy == test::CrackPolicy::Legacy)
    {
      const auto coincident = RunCpw(0.0, "");                    // (b1)
      const auto displaced = RunCpw(std::nullopt, "-displaced");  // (b2)
      if (!Mpi::Root(comm))
      {
        return;
      }
      REQUIRE(coincident);
      REQUIRE(displaced);
      INFO("crack copy pairs " << coincident->copy_pairs << " / " << displaced->copy_pairs
                               << ", largest copy tilt " << coincident->largest_copy_tilt
                               << " / " << displaced->largest_copy_tilt);
      // The premise of (b2): the production displacement tilts the crack copies.
      REQUIRE(displaced->copy_pairs > 0);
      CHECK(displaced->copy_pairs == coincident->copy_pairs);
      CHECK(displaced->largest_copy_tilt > 1.0e-13);
      // (b1) the saved mesh reproduces the producing run's identification, strictly.
      CheckSameIdentification(coincident->initial_identification,
                              coincident->adapted_identification, coincident->header,
                              coincident->initial_rows, coincident->adapted_rows, 1.0e-12);
      // (b2) the production displacement: the frames move within the copies' tilt only.
      CheckSameIdentification(displaced->initial_identification,
                              displaced->adapted_identification, displaced->header,
                              displaced->initial_rows, displaced->adapted_rows,
                              displaced->largest_copy_tilt);
      // The factor changes nothing else: (b1) and (b2) on the same mesh.
      CHECK(displaced->header == coincident->header);
      CheckSameIdentification(coincident->initial_identification,
                              displaced->initial_identification, coincident->header,
                              coincident->initial_rows, displaced->initial_rows,
                              displaced->largest_copy_tilt);
      CheckSameIdentification(coincident->adapted_identification,
                              displaced->adapted_identification, coincident->header,
                              coincident->adapted_rows, displaced->adapted_rows,
                              displaced->largest_copy_tilt);
    }
    else
    {
      // Upstream's default: the sheets are not cracked (no copies, no displacement).
      const auto uncracked = RunCpw(std::nullopt, "");
      if (!Mpi::Root(comm))
      {
        return;
      }
      REQUIRE(uncracked);
      CHECK(uncracked->copy_pairs == 0);
      CheckSameIdentification(uncracked->initial_identification,
                              uncracked->adapted_identification, uncracked->header,
                              uncracked->initial_rows, uncracked->adapted_rows, 1.0e-12);
    }
  }
#endif
}

// Rulings 2059 / 2060 (P4 S2): the comparison of a coverage cell's covered correction
// factor on its ingredients (CompareCoveredFactorIngredients, used by the saved-mesh case
// above) with REAL producer / follow-on numbers of that case at 2 ranks (the coverage table
// surface-response-coverage.csv: W, uncovered share, factor; E_elec of
// surface-Q-corrected.csv), read from the kept outputs of P4 REPORT STEP 100: the merged
// head (8398ac162b; adapted mesh 7904 elements; both SA cells without raw field, W / E_elec
// ~1e-30) and our main (81425c2d40; 8968 elements; W / E_elec 8.9e-13 and 6.0e-14). The
// unmutated pairs reproduce; planted differences fail on the expected ingredient.
TEST_CASE("SurfaceResponseOperator covered correction factor ingredients reproduce to the "
          "field noise",
          "[surfaceresponseoperator][Serial]")
{
  struct Pair
  {
    const char *source;
    CoveredFactorIngredients producer, follow_on;
    double e_elec;
  };
  const std::vector<Pair> pairs = {
      {"merged head np 2, i = 1 SA",
       CoveredFactorIngredientsOf(9.039145000507e-39, 6.463869845114e-16,
                                  5.972489304772e+28),
       CoveredFactorIngredientsOf(1.276565375214e-39, 9.153915330750e-16,
                                  4.229019358350e+29),
       5.720718913065e-09},
      {"merged head np 2, i = 2 SA",
       CoveredFactorIngredientsOf(6.337247315055e-39, 1.843950658374e-16,
                                  3.262718756638e+28),
       CoveredFactorIngredientsOf(3.173458589335e-39, 3.682282604269e-16,
                                  6.515495664497e+28),
       5.721263980505e-09},
      {"our main np 2, i = 1 SA",
       CoveredFactorIngredientsOf(4.811926797170e-21, -6.999559158501e-16,
                                  1.143510732571e+11),
       CoveredFactorIngredientsOf(4.811926795146e-21, -5.599647329156e-16,
                                  1.143510733052e+11),
       5.407827515333e-09},
      {"our main np 2, i = 2 SA",
       CoveredFactorIngredientsOf(3.237298146085e-22, -1.040415950687e-15,
                                  6.072253462960e+11),
       CoveredFactorIngredientsOf(3.237298183124e-22, 1.300519923479e-16,
                                  6.072253393482e+11),
       5.408852576167e-09}};
  auto Compare = [](const CoveredFactorIngredients &producer,
                    const CoveredFactorIngredients &follow_on, double e_elec)
  {
    return CompareCoveredFactorIngredients(producer, follow_on, e_elec,
                                           covered_factor_delta_b,
                                           covered_factor_relative_tolerance);
  };
  for (const auto &pair : pairs)
  {
    INFO(pair.source);
    const auto unmutated = Compare(pair.producer, pair.follow_on, pair.e_elec);
    CHECK(unmutated.served);
    CHECK(unmutated.fabricated);
  }

  // (1) The served energy of the larger cell with field (our main's i = 1) x (1 + 1e-6).
  {
    const auto &pair = pairs[2];
    auto follow_on = pair.follow_on;
    follow_on.served *= 1.0 + 1.0e-6;
    const auto planted = Compare(pair.producer, follow_on, pair.e_elec);
    CHECK_FALSE(planted.served);
    CHECK(planted.fabricated);
  }
  // (1') A synthetic cell with W / E_elec = 1e-3: it reproduces, and its served energy x
  // (1 + 1e-6) fails.
  {
    const double e_elec = 5.407827515333e-09;
    const auto cell = CoveredFactorIngredientsOf(1.0e-3 * e_elec, 0.0, 1.5);
    CHECK(Compare(cell, cell, e_elec).Pass());
    auto follow_on = cell;
    follow_on.served *= 1.0 + 1.0e-6;
    const auto planted = Compare(cell, follow_on, e_elec);
    CHECK_FALSE(planted.served);
    CHECK(planted.fabricated);
  }
  // (2) A fabricated energy x (1 + 1e-9), on a cell with field and on one without.
  for (const std::size_t p : {std::size_t(2), std::size_t(0)})
  {
    const auto &pair = pairs[p];
    INFO(pair.source);
    auto follow_on = pair.follow_on;
    follow_on.fabricated *= 1.0 + 1.0e-9;
    const auto planted = Compare(pair.producer, follow_on, pair.e_elec);
    CHECK(planted.served);
    CHECK_FALSE(planted.fabricated);
  }
  // (3) A zero-field cell (the merged head's i = 1) whose served energy is raised to
  // 1e-20 E_elec: a real field where there was none; alone, and with W raised with it.
  {
    const auto &pair = pairs[0];
    auto follow_on = pair.follow_on;
    follow_on.served = 1.0e-20 * pair.e_elec;
    const auto planted = Compare(pair.producer, follow_on, pair.e_elec);
    CHECK_FALSE(planted.served);
    CHECK(planted.fabricated);
    follow_on.within = follow_on.served;
    CHECK_FALSE(Compare(pair.producer, follow_on, pair.e_elec).served);
  }
}

// Ruling 2036 (2) (P4 FM3 merge interaction): for an interface with edge distances the
// within-R raw energy W of a coverage cell (the interface energy minus its edge energy
// outside R) and the coverage partition's own within-R total integrate the same field at
// the same points, so they agree to round-off at every rank count and in both crack forms.
// On the merged head before the fix W came from upstream's libCEED surface functional and
// the partition from the coefficient quadrature: a residual of ~1e-4 of W and coverage
// cells read INCONSISTENT. The two rounded islands of the saved-mesh case (a), one solve.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator coverage W equals the partition within-R total",
                 "[surfaceresponseoperator][3d][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  MPI_Comm comm = Mpi::World();
  const fs::path mesh_path = temp.temp_dir / "closure-islands.mesh";
  const fs::path output_dir =
      temp.temp_dir / (std::string("closure-") + test::CrackPolicyName(crack_policy));
  if (Mpi::Root(comm))
  {
    mfem::Mesh serial = MakeSerialIslandMesh(true, false, false, true);
    std::ofstream output(mesh_path);
    serial.Print(output);
  }
  Mpi::Barrier(comm);
  json config = HighOrderSpatialConfig(crack_policy);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;  // the fixture matrices' within-R rows are at R = 0.2 m
  config["Model"]["Refinement"] = {{"MaxIts", 0}};
  config["Problem"]["Output"] = output_dir.string();
  test::RunElectrostatic(config);
  Mpi::Barrier(comm);
  if (!Mpi::Root(comm))
  {
    return;
  }
  const Table coverage = test::LoadCsv(output_dir / "surface-response-coverage.csv");
  const Column &within = test::ColumnByHeader(coverage, "W within-R raw (J)");
  const Column &partition = test::ColumnByHeader(coverage, "partition within-R raw (J)");
  const Column &status = test::ColumnByHeader(coverage, "coverage status");
  REQUIRE(within.data.size() == partition.data.size());
  REQUIRE(status.text.size() == within.data.size());
  std::size_t compared = 0;
  double largest = 0.0;
  for (std::size_t i = 0; i < within.data.size(); i++)
  {
    CHECK(status.text[i] != "INCONSISTENT");
    if (!(within.data[i] > 0.0))
    {
      continue;
    }
    largest =
        std::max(largest, std::abs(within.data[i] - partition.data[i]) / within.data[i]);
    compared++;
  }
  INFO("cells compared " << compared << ", largest |W - partition| / W "
                         << std::setprecision(17) << largest);
  CHECK(compared > 0);
  // The table's numbers carry 13 significant digits (5e-13 relative).
  CHECK(largest < 1.0e-11);
#endif
}

}  // namespace palace

namespace palace
{

// Decision 899 B2 (OI-ROLEKEY): the role-insensitive Box + Context digest drops the
// Conductor label of the Chain: false pieces only. Two contexts that differ in a Chain:
// false label (the claw shorted to ground vs the cut-short claw whose ground is a new
// conductor) share the digest; a Chain: true label, the geometry or the Box still separate
// them; the stored SpatialSupportContextDigest of the role-1 context is unchanged (no key
// renamed).
TEST_CASE("Role-insensitive context digest ignores the Chain:false conductor labels",
          "[surfaceresponseoperator][signature][adaptid][Serial]")
{
  const json role_1 = {{"Type", "SpatialEdgeCluster"},
                       {"Box", {-2.6878, -5.339595, 5.364831, 6.061562}},
                       {"Context",
                        {{{"Chain", false},
                          {"Conductor", 1},
                          {"Gap", {-1.0, 0.0}},
                          {"Interfaces", {"MA", "MS", "SA"}},
                          {"Law", "{\"Type\":\"PEC\"}"},
                          {"P", {3.522726, -5.339595, 3.522726, -2.796911}}},
                         {{"Chain", true},
                          {"Conductor", 1},
                          {"Gap", {-1.0, 0.0}},
                          {"Interfaces", {"MA", "MS", "SA"}},
                          {"Law", "{\"Type\":\"PEC\"}"},
                          {"P", {-0.6878, -5.339595, -0.6878, -2.339595}}}}}};
  json role_2 = role_1;
  role_2["Context"][0]["Conductor"] = 2;  // the foreign piece on its own conductor
  json chain_relabelled = role_1;
  chain_relabelled["Context"][1]["Conductor"] = 2;  // a chain piece: part of the claims
  json moved = role_1;
  moved["Context"][0]["P"][1] = -5.0;
  json other_box = role_1;
  other_box["Box"][0] = -2.5;

  const std::string digest_1 = RoleInsensitiveContextDigest(role_1);
  REQUIRE(digest_1.size() == 64);
  CHECK(RoleInsensitiveContextDigest(role_2) == digest_1);
  CHECK(RoleInsensitiveContextDigest(chain_relabelled) != digest_1);
  CHECK(RoleInsensitiveContextDigest(moved) != digest_1);
  CHECK(RoleInsensitiveContextDigest(other_box) != digest_1);
  CHECK(SpatialSupportContextDigest(role_1) != SpatialSupportContextDigest(role_2));
  CHECK(SpatialSupportContextDigest(role_1) != digest_1);
  json no_box = role_1;
  no_box.erase("Box");
  CHECK(RoleInsensitiveContextDigest(no_box).empty());
}

}  // namespace palace

namespace palace
{

namespace
{

// A plan of axis-aligned metal rectangles (x0, z0, x1, z1) on the sheet y = 0.5 of a
// Cartesian hex mesh (x in [0, extent_x], y in [0, 1], z in [0, extent_z]; element size
// 0.1): every internal face of the sheet inside a rectangle becomes a boundary element of
// attribute 9 (the cracked PEC sheet of IslandConfig); with plane_attribute > 0 every other
// internal face of the sheet becomes a boundary element of that attribute (the dielectric
// interface beside the metal, the CPW form's SA sheet).
struct PlanRectangle
{
  double x0, z0, x1, z1;
};

mfem::Mesh MakeSheetPlanMesh(double extent_x, double extent_z,
                             const std::vector<PlanRectangle> &metal,
                             int plane_attribute = 0)
{
  constexpr double element_size = 0.1;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(
      static_cast<int>(std::llround(extent_x / element_size)), 4,
      static_cast<int>(std::llround(extent_z / element_size)), mfem::Element::HEXAHEDRON,
      extent_x, 1.0, extent_z);
  for (int face = 0; face < serial.GetNumFaces(); face++)
  {
    int element1, element2;
    serial.GetFaceElements(face, &element1, &element2);
    if (element1 < 0 || element2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    serial.GetFaceVertices(face, vertices);
    bool on_plane = true;
    double xmin = extent_x, xmax = 0.0, zmin = extent_z, zmax = 0.0;
    for (const int vertex : vertices)
    {
      const double *point = serial.GetVertex(vertex);
      on_plane = on_plane && std::abs(point[1] - 0.5) < 1.0e-12;
      xmin = std::min(xmin, point[0]);
      xmax = std::max(xmax, point[0]);
      zmin = std::min(zmin, point[2]);
      zmax = std::max(zmax, point[2]);
    }
    const bool inside_metal =
        std::any_of(metal.begin(), metal.end(),
                    [&](const PlanRectangle &r)
                    {
                      return xmin >= r.x0 - 1.0e-12 && xmax <= r.x1 + 1.0e-12 &&
                             zmin >= r.z0 - 1.0e-12 && zmax <= r.z1 + 1.0e-12;
                    });
    if (on_plane && inside_metal)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, 9);
    }
    else if (on_plane && plane_attribute > 0)
    {
      serial.AddBdrElement(serial.GetFace(face)->Duplicate(&serial));
      serial.SetBdrAttribute(serial.GetNBE() - 1, plane_attribute);
    }
  }
  serial.FinalizeTopology();
  serial.Finalize();
  return serial;
}

}  // namespace

// Decision 899 B2 / 900 MAJOR-1 (OI-ROLEKEY), test U4: the role-insensitive legacy-alias
// lookup END TO END. One straight-corner cluster geometry on the cracked sheet y = 0.5: a
// 1 R wide finger standing on a 4 R thick bar (the two concave corners of the junction are
// one 4-edge SpatialEdgeCluster, the claw of the transmon record's class) with a foreign
// ground corner inside the cluster's support box (a pad whose corner sits 2.5 R from the
// finger's edge and 2.5 R above the bar's edge: beyond the 2 R interaction distance, so its
// edges are context, not claims; inside the box, which the claims' free ends extend by
// 2 R + 1 R padding), built in two roles from one plan: role 1 the pad TIED to the bar by a
// strip outside the box (one perimeter component, the pad edges read the claims' conductor
// label 1), role 2 the tie CUT (two components, the pad edges read label 2). The claims,
// the Box, the ClaimsKey, the chain pieces and the geometry of the foreign pieces are
// identical: only the Chain: false Conductor labels differ, so the Hash and ContextDigest
// differ. The test library carries the claims-only legacy model (its Signature = the
// cluster's claims-only Signature from a third plan WITHOUT the pad, contract 2: the four
// chain continuations are the decision-236 straight continuations) with a
// LegacyContractAlias keyed in role 1 and a one-conductor PlanViewBoundary (claims-only: no
// Box / Context, no plan conductor beyond the claims'). Role 1 resolves through the EXACT
// alias path (USER decision 283: no RoleSwap record, RoleSwapAliasMatches 0, as on main);
// role 2 resolves through the role-insensitive path (a RoleSwap record naming the
// relabelled pieces, RoleSwapAliasMatches 1) and places the model in the same claims-only
// frame: the same patch row. On main the role-2 cluster is Missing (74 + 6 on the
// cut-short transmon, decision 895 (B)). The requirements dry run (no response matrices) on
// every rank count: the identification is decided on the root and broadcast.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator role-insensitive legacy alias places the "
                 "claims-only model in both conductor roles",
                 "[surfaceresponseoperator][3d][signature][adaptid][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  auto ReadJson = [](const fs::path &path)
  {
    std::ifstream input(path);
    REQUIRE(input);
    return json::parse(input);
  };

  // The plan on the sheet y = 0.5 (mesh units; R = 0.2 = the library's radius; element size
  // 0.1 = 0.5 R; the domain 5 x 1 x 5, no metal on its boundary): the bar x in [0.5, 4.5],
  // z in [1.2, 2.0]; the finger x in [2.4, 2.6], z in [2.0, 4.5] (the junction cluster's
  // concave corners at (2.4, 2.0) and (2.6, 2.0); the finger's far end is its own cluster
  // 12.5 R away); the pad x in [0.5, 1.9], z in [2.5, 4.5] (its corner (1.9, 2.5) is 2.5 R
  // from the finger's left edge and 2.5 R above the bar's top edge; its bottom and right
  // edges cross the box's left and top faces); the tie x in [0.5, 1.0], z in [2.0, 2.5]
  // (role 1 only; its concave corners at x = 1.0 lie 7 R from the cluster, outside the
  // box).
  enum class Role
  {
    CLAIMS_ONLY,  // no pad: the legacy (claims-only, contract 2) key
    TIED,         // role 1: the claw (bar + finger) and the pad one component
    CUT           // role 2: the tie absent, the pad its own component
  };
  auto MakeMesh = [&](Role role)
  {
    std::vector<PlanRectangle> metal = {{0.5, 1.2, 4.5, 2.0}, {2.4, 2.0, 2.6, 4.5}};
    if (role != Role::CLAIMS_ONLY)
    {
      metal.push_back({0.5, 2.5, 1.9, 4.5});
    }
    if (role == Role::TIED)
    {
      metal.push_back({0.5, 2.0, 1.0, 2.5});
    }
    mfem::Mesh serial = MakeSheetPlanMesh(5.0, 5.0, metal);
    return std::make_unique<mfem::ParMesh>(comm, serial);
  };

  // The requirements dry run of a plan against a library: the manifest and the patch
  // table (written next to it).
  json config = IslandConfig();
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction["UnmatchedPolicy"] = "Warn";
  correction.erase("PatchConstruction");  // Features (the default)
  auto Identify = [&](Role role, const fs::path &library, const std::string &stem)
  {
    json run = config;
    run["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = library.string();
    const fs::path out_dir = temp.temp_dir / stem;
    if (Mpi::Root(comm))
    {
      fs::create_directories(out_dir);
    }
    Mpi::Barrier(comm);
    run["Problem"]["Output"] = out_dir.string();
    IoData iodata(run, false);
    iodata.boundaries.cracked_attributes.insert(9);
    const auto mesh = MakeMesh(role);
    const fs::path requirements_path = out_dir / "surface-response-requirements.json";
    WriteSurfaceResponseRequirements(iodata, *mesh, requirements_path.string());
    Mpi::Barrier(comm);
    return std::make_pair(requirements_path, out_dir / "surface-response-patches.csv");
  };
  // The junction cluster of a manifest: the one SpatialEdgeCluster with concave corners
  // (the finger's far end is a cluster of convex corners; the tie's concave corners are
  // 2.5 R apart and never cluster).
  auto JunctionCluster = [](const json &manifest) -> json
  {
    json found;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] != "SpatialEdgeCluster")
      {
        continue;
      }
      const auto &vertices = feature["Signature"]["Vertices"];
      if (std::any_of(vertices.begin(), vertices.end(),
                      [](const json &vertex) { return vertex["Type"] == "ConcaveCorner"; }))
      {
        REQUIRE(found.is_null());
        found = feature;
      }
    }
    REQUIRE(found.is_object());
    return found;
  };
  // The Context with the Conductor label removed from the Chain: false pieces (the test's
  // own reading of the role-insensitive rule; RoleInsensitiveContextDigest is the code's).
  auto RoleInsensitiveContext = [](json context)
  {
    for (auto &piece : context)
    {
      if (!piece.value("Chain", false))
      {
        piece.erase("Conductor");
      }
    }
    return context;
  };

  // 1. The claims-only plan against the fixture library: the junction cluster is contract
  //    2 (no Box / Context in its Signature) and Missing; its Signature is the legacy
  //    model's.
  const auto [claims_only_requirements, claims_only_patches] =
      Identify(Role::CLAIMS_ONLY, spatial_cluster_library_3d_path, "u4-claims-only");
  // 2. Role 1 against the fixture library: contract 3 with the pad's two foreign pieces;
  //    Missing. Its Hash and ContextDigest key the alias.
  const auto [tied_probe_requirements, tied_probe_patches] =
      Identify(Role::TIED, spatial_cluster_library_3d_path, "u4-tied-probe");
  json claims_only_feature, tied_probe_feature;
  std::size_t foreign_pieces = 0;
  const fs::path library_path = temp.temp_dir / "fabrication-process-u4-role-swap-3d.json";
  const std::string model_name = "u4-claims-only-junction";
  if (Mpi::Root(comm))
  {
    const json claims_only_manifest = ReadJson(claims_only_requirements);
    claims_only_feature = JunctionCluster(claims_only_manifest);
    CHECK(claims_only_feature["Match"]["Status"] == "Missing");
    CHECK(claims_only_feature["SpatialSupport"]["Contract"] == 2);
    REQUIRE(!claims_only_feature["Signature"].contains("Box"));
    REQUIRE(!claims_only_feature["Signature"].contains("Context"));
    CHECK(claims_only_feature["SpatialSupport"]["ClaimsKey"] ==
          claims_only_feature["Hash"]);
    CHECK(claims_only_manifest["Statistics"]["Matching"].value("RoleSwapAliasMatches", 0) ==
          0);

    const json tied_probe_manifest = ReadJson(tied_probe_requirements);
    tied_probe_feature = JunctionCluster(tied_probe_manifest);
    CHECK(tied_probe_feature["Match"]["Status"] == "Missing");
    CHECK(tied_probe_feature["SpatialSupport"]["Contract"] == 3);
    REQUIRE(tied_probe_feature["Signature"].contains("Box"));
    REQUIRE(tied_probe_feature["Signature"].contains("Context"));
    CHECK(tied_probe_feature["SpatialSupport"]["Context"]["ForeignPieces"] >= 2);
    CHECK(tied_probe_feature["SpatialSupport"]["Context"]["ForeignConductors"] == 0);
    CHECK(tied_probe_feature["SpatialSupport"]["ClaimsKey"] == claims_only_feature["Hash"]);
    CHECK(tied_probe_feature["Hash"] != claims_only_feature["Hash"]);
    // The foreign pieces (the pad's bottom and right edges inside the box; the pad corner's
    // own claims split them) are labelled as the claims (one component); the chain pieces
    // are the claims' continuations.
    foreign_pieces = 0;
    for (const auto &piece : tied_probe_feature["Signature"]["Context"])
    {
      if (!piece["Chain"].get<bool>())
      {
        foreign_pieces++;
        CHECK(piece["Conductor"] == 1);
      }
      else
      {
        CHECK(piece["Conductor"] == 1);
      }
    }
    CHECK(foreign_pieces >= 2);
    CHECK(tied_probe_feature["SpatialSupport"]["Context"]["ForeignPieces"] ==
          foreign_pieces);

    // The test library: the fixture's cluster model becomes the claims-only legacy model
    // (keyed by the claims-only Signature; a one-conductor PlanViewBoundary; the alias =
    // the role-1 key with its context digest and recorded Box + Context).
    json library = ReadJson(spatial_cluster_library_3d_path);
    library["Name"] = "unit-test-process-u4-role-swap-3d";
    auto &model = library["Models"].back();
    model["Name"] = model_name;
    model["Signature"] = claims_only_feature["Signature"];
    model.erase("Edges");
    model["PlanViewBoundary"] = {{{"Conductor", 1},
                                  {"Segments",
                                   {{{-100000000, 0, 0}, {100000000, 0, 0}},
                                    {{-100000000, 0, 0}, {-100000000, 1000000000, 0}},
                                    {{100000000, 0, 0}, {100000000, 1000000000, 0}}}}}};
    model["LegacyContractAliases"] = {
        {{"Key", tied_probe_feature["Hash"]},
         {"ContextDigest", tied_probe_feature["SpatialSupport"]["ContextDigest"]},
         {"Reason", "unit test U4 (decision 899 B2): the claw tied to the pad, role 1"},
         {"Context",
          {{"Box", tied_probe_feature["Signature"]["Box"]},
           {"Context", tied_probe_feature["Signature"]["Context"]}}}}};
    std::ofstream output(library_path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(comm);

  // 3. The three plans against the test library.
  const auto [legacy_requirements, legacy_patches] =
      Identify(Role::CLAIMS_ONLY, library_path, "u4-legacy");
  const auto [tied_requirements, tied_patches] =
      Identify(Role::TIED, library_path, "u4-tied");
  const auto [cut_requirements, cut_patches] = Identify(Role::CUT, library_path, "u4-cut");
  if (!Mpi::Root(comm))
  {
    return;
  }
  const json legacy_manifest = ReadJson(legacy_requirements);
  const json tied_manifest = ReadJson(tied_requirements);
  const json cut_manifest = ReadJson(cut_requirements);
  const json legacy_feature = JunctionCluster(legacy_manifest);
  const json tied_feature = JunctionCluster(tied_manifest);
  const json cut_feature = JunctionCluster(cut_manifest);

  // The claims-only plan: the exact key (neither alias path).
  CHECK(legacy_feature["Match"]["Status"] == "Matched");
  CHECK(legacy_feature["Match"]["Model"] == model_name);
  CHECK(!legacy_feature["Match"].contains("LegacyContract"));
  CHECK(legacy_manifest["Statistics"]["Matching"].value("RoleSwapAliasMatches", 0) == 0);

  // Role 1: the exact alias (USER decision 283), no RoleSwap record, as on main.
  CHECK(tied_feature["Hash"] == tied_probe_feature["Hash"]);
  CHECK(tied_feature["Match"]["Status"] == "Matched");
  CHECK(tied_feature["Match"]["Model"] == model_name);
  REQUIRE(tied_feature["Match"].contains("LegacyContract"));
  CHECK(tied_feature["Match"]["LegacyContract"]["Key"] == tied_feature["Hash"]);
  CHECK(tied_feature["Match"]["LegacyContract"]["ClaimsKey"] ==
        claims_only_feature["Hash"]);
  CHECK(!tied_feature["Match"]["LegacyContract"].contains("RoleSwap"));
  CHECK_THAT(tied_feature["Match"]["Note"].get<std::string>(),
             ContainsSubstring("legacy contract (USER decision 283)"));
  CHECK(tied_manifest["Statistics"]["Matching"].value("RoleSwapAliasMatches", 0) == 0);

  // Role 2: the same claims, Box and ClaimsKey; the foreign piece relabelled 2; the Hash
  // and the ContextDigest differ (the exact alias cannot serve it); the role-insensitive
  // contexts are equal.
  CHECK(cut_feature["SpatialSupport"]["Contract"] == 3);
  CHECK(cut_feature["SpatialSupport"]["ClaimsKey"] == claims_only_feature["Hash"]);
  CHECK(cut_feature["Signature"]["Portions"] == tied_feature["Signature"]["Portions"]);
  CHECK(cut_feature["Signature"]["Box"] == tied_feature["Signature"]["Box"]);
  CHECK(cut_feature["Hash"] != tied_feature["Hash"]);
  CHECK(cut_feature["SpatialSupport"]["ContextDigest"] !=
        tied_feature["SpatialSupport"]["ContextDigest"]);
  REQUIRE(cut_feature["Signature"]["Context"].size() ==
          tied_feature["Signature"]["Context"].size());
  CHECK(cut_feature["Signature"]["Context"] != tied_feature["Signature"]["Context"]);
  CHECK(RoleInsensitiveContext(cut_feature["Signature"]["Context"]) ==
        RoleInsensitiveContext(tied_feature["Signature"]["Context"]));
  std::size_t relabelled_pieces = 0;
  for (std::size_t i = 0; i < cut_feature["Signature"]["Context"].size(); i++)
  {
    const auto &cut_piece = cut_feature["Signature"]["Context"][i];
    const auto &tied_piece = tied_feature["Signature"]["Context"][i];
    CHECK(cut_piece["Chain"] == tied_piece["Chain"]);
    if (cut_piece["Chain"].get<bool>())
    {
      CHECK(cut_piece["Conductor"] == 1);
    }
    else
    {
      relabelled_pieces++;
      CHECK(cut_piece["Conductor"] == 2);
    }
  }
  CHECK(relabelled_pieces == foreign_pieces);
  CHECK(cut_feature["SpatialSupport"]["Context"]["ForeignPieces"] == foreign_pieces);
  CHECK(cut_feature["SpatialSupport"]["Context"]["ForeignConductors"] == 1);
  // Placed through the role-insensitive alias (decision 899 B2): FAILS ON MAIN (Missing).
  CHECK(cut_feature["Match"]["Status"] == "Matched");
  CHECK(cut_feature["Match"]["Model"] == model_name);
  REQUIRE(cut_feature["Match"].contains("LegacyContract"));
  const auto &contract = cut_feature["Match"]["LegacyContract"];
  CHECK(contract["Key"] == tied_feature["Hash"]);
  CHECK(contract["ContextDigest"] == tied_feature["SpatialSupport"]["ContextDigest"]);
  CHECK(contract["ClaimsKey"] == claims_only_feature["Hash"]);
  CHECK(contract["Model"] == model_name);
  REQUIRE(contract.contains("RoleSwap"));
  CHECK(contract["RoleSwap"]["FeatureKey"] == cut_feature["Hash"]);
  CHECK(contract["RoleSwap"]["FeatureContextDigest"] ==
        cut_feature["SpatialSupport"]["ContextDigest"]);
  CHECK(contract["RoleSwap"]["RoleInsensitiveContextDigest"].get<std::string>().size() ==
        64);
  REQUIRE(contract["RoleSwap"]["RelabelledPieces"].size() == foreign_pieces);
  for (const auto &relabelled : contract["RoleSwap"]["RelabelledPieces"])
  {
    CHECK(relabelled["FeatureConductor"] == 2);
    CHECK(relabelled["AliasConductor"] == 1);
    CHECK(!cut_feature["Signature"]["Context"][relabelled["Piece"].get<std::size_t>()]
                      ["Chain"]
                          .get<bool>());
  }
  CHECK_THAT(cut_feature["Match"]["Note"].get<std::string>(),
             ContainsSubstring("role-insensitive legacy contract (decision 899 B2)"));
  CHECK(cut_manifest["Statistics"]["Matching"]["RoleSwapAliasMatches"] == 1);
  // No key renamed: the feature's own hash is the manifest's, the alias key stays role 1's.
  CHECK(cut_feature["Hash"] != contract["Key"]);
  // The same claims-only placement frame in both roles.
  for (const char *key : {"Origin", "Chirality"})
  {
    CHECK(cut_feature["ClaimsFrame"][key] == tied_feature["ClaimsFrame"][key]);
  }

  // The patch table: the model's row is the same in both roles (the claims-only frame);
  // the dry-run table carries text columns (Topology, Model) beside the numbers. The Patch
  // and Feature ids are not compared (the tie adds features of its own).
  auto ModelRows = [&](const fs::path &path)
  {
    std::vector<std::vector<std::string>> rows;
    for (const auto &row : ReadPatchRows(path))
    {
      REQUIRE(row.size() >= 25);
      if (row[3] == model_name)
      {
        rows.push_back(row);
      }
    }
    return rows;
  };
  const auto tied_rows = ModelRows(tied_patches);
  const auto cut_rows = ModelRows(cut_patches);
  const auto legacy_rows = ModelRows(legacy_patches);
  REQUIRE(tied_rows.size() == 1);
  REQUIRE(cut_rows.size() == 1);
  REQUIRE(legacy_rows.size() == 1);
  auto Number = [](const std::string &field) -> std::optional<double>
  {
    std::size_t consumed = 0;
    try
    {
      const double value = std::stod(field, &consumed);
      return consumed == field.size() ? std::optional<double>(value) : std::nullopt;
    }
    catch (const std::exception &)
    {
      return std::nullopt;
    }
  };
  for (const auto *rows : {&cut_rows, &legacy_rows})
  {
    REQUIRE((*rows)[0].size() == tied_rows[0].size());
    for (std::size_t c = 2; c < tied_rows[0].size(); c++)
    {
      const auto tied_value = Number(tied_rows[0][c]);
      const auto other_value = Number((*rows)[0][c]);
      if (tied_value && other_value)
      {
        CHECK_THAT(*other_value, WithinAbs(*tied_value, 1.0e-12));
      }
      else
      {
        CHECK((*rows)[0][c] == tied_rows[0][c]);
      }
    }
  }
#endif
}

// U-INV H7a (readiness hardening DESIGN section 4; decisions 1001 / 1008): the preflight
// predicts the solve's KeyMismatch. The U4 plan in role 1 (the claw tied to the pad)
// against the test library whose LegacyContractAlias carries the role-1 KEY but a WRONG
// ContextDigest (a mis-keyed alias: USER decision 283's fail-closed check). On the
// preflight under the explicit RecordRaw leaf the alias is not applied: the cluster stays
// Missing with the KeyMismatch record in Identification.Diagnostics.GeometryFallbacks; the
// operator (the solve default) runs the SAME matching on the same identification and
// records the same entry (Class, Features, Patches, Models, Length), then places the other
// features of the plan as usual (UnmatchedPolicy Warn). Serial + MPI-2 (the matching runs
// on every rank after the identification broadcast).
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "Geometry fallback invariant U-INV H7a: a mis-keyed legacy alias records "
                 "the same KeyMismatch on the preflight and the operator (decisions 1001 / "
                 "1008)",
                 "[surfaceresponseoperator][geometryfallback][invariant][3d][signature]"
                 "[Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  auto ReadJson = [](const fs::path &path)
  {
    std::ifstream input(path);
    REQUIRE(input);
    return json::parse(input);
  };
  // The U4 plans (the comment of the role-swap case above): the claims-only plan keys the
  // legacy model, the tied plan (role 1) keys the alias.
  const std::vector<PlanRectangle> claims_only_plan = {{0.5, 1.2, 4.5, 2.0},
                                                       {2.4, 2.0, 2.6, 4.5}};
  std::vector<PlanRectangle> tied_plan = claims_only_plan;
  tied_plan.push_back({0.5, 2.5, 1.9, 4.5});
  tied_plan.push_back({0.5, 2.0, 1.0, 2.5});
  auto MakeMesh = [&](const std::vector<PlanRectangle> &plan)
  {
    mfem::Mesh serial = MakeSheetPlanMesh(5.0, 5.0, plan);
    return std::make_unique<mfem::ParMesh>(comm, serial);
  };
  json config = IslandConfig();
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction["UnmatchedPolicy"] = "Warn";
  correction.erase("PatchConstruction");
  auto Preflight = [&](const std::vector<PlanRectangle> &plan, const fs::path &library,
                       const std::string &stem)
  {
    json run = config;
    run["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = library.string();
    run["Solver"]["Electrostatic"]["ResponseCorrection"]["GeometryFailurePolicy"] =
        "RecordRaw";
    const fs::path out_dir = temp.temp_dir / stem;
    if (Mpi::Root(comm))
    {
      fs::create_directories(out_dir);
    }
    Mpi::Barrier(comm);
    run["Problem"]["Output"] = out_dir.string();
    IoData iodata(run, false);
    iodata.boundaries.cracked_attributes.insert(9);
    const auto mesh = MakeMesh(plan);
    const fs::path requirements_path = out_dir / "surface-response-requirements.json";
    WriteSurfaceResponseRequirements(iodata, *mesh, requirements_path.string());
    Mpi::Barrier(comm);
    return ReadJson(requirements_path);
  };
  auto JunctionCluster = [](const json &manifest) -> json
  {
    json found;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] != "SpatialEdgeCluster")
      {
        continue;
      }
      const auto &vertices = feature["Signature"]["Vertices"];
      if (std::any_of(vertices.begin(), vertices.end(),
                      [](const json &vertex) { return vertex["Type"] == "ConcaveCorner"; }))
      {
        REQUIRE(found.is_null());
        found = feature;
      }
    }
    REQUIRE(found.is_object());
    return found;
  };

  // 1. The keys from the fixture library: the claims-only Signature (the legacy model's)
  //    and the role-1 Hash (the alias key); both Missing, no fallback recorded.
  const json claims_only_manifest =
      Preflight(claims_only_plan, spatial_cluster_library_3d_path, "uinv-h7a-claims-only");
  const json tied_probe_manifest =
      Preflight(tied_plan, spatial_cluster_library_3d_path, "uinv-h7a-tied-probe");
  CHECK(
      !claims_only_manifest["Identification"]["Diagnostics"].contains("GeometryFallbacks"));
  CHECK(
      !tied_probe_manifest["Identification"]["Diagnostics"].contains("GeometryFallbacks"));
  const json claims_only_feature = JunctionCluster(claims_only_manifest);
  const json tied_probe_feature = JunctionCluster(tied_probe_manifest);
  REQUIRE(claims_only_feature["Match"]["Status"] == "Missing");
  REQUIRE(tied_probe_feature["Match"]["Status"] == "Missing");
  const std::string alias_key = tied_probe_feature["Hash"].get<std::string>();
  const std::string digest =
      tied_probe_feature["SpatialSupport"]["ContextDigest"].get<std::string>();
  REQUIRE(digest.size() == 64);
  // The wrong digest: the recorded one with its first hex digit moved.
  std::string wrong_digest = digest;
  wrong_digest[0] = wrong_digest[0] == '0' ? '1' : '0';

  // 2. The test library: the U4 legacy model with the alias keyed in role 1 but carrying
  //    the wrong context digest.
  const fs::path library_path = temp.temp_dir / "fabrication-process-uinv-h7a-3d.json";
  const std::string model_name = "uinv-h7a-claims-only-junction";
  if (Mpi::Root(comm))
  {
    json library = ReadJson(spatial_cluster_library_3d_path);
    library["Name"] = "unit-test-process-uinv-h7a-3d";
    for (auto &other : library["Models"])
    {
      // The isolated-edge / convex-corner models keyed on SA only like the plan's features
      // (the domainboundary fixture's form): the rest of the plan is placed, so the
      // KeyMismatch is a placement-time fallback of a run that goes on corrected.
      if (other["Topology"] != "SpatialEdgeCluster")
      {
        other["Interfaces"] = {{{"Type", "SA"}, {"Coupon", 1}}};
      }
    }
    auto &model = library["Models"].back();
    model["Name"] = model_name;
    model["Signature"] = claims_only_feature["Signature"];
    model.erase("Edges");
    model["PlanViewBoundary"] = {{{"Conductor", 1},
                                  {"Segments",
                                   {{{-100000000, 0, 0}, {100000000, 0, 0}},
                                    {{-100000000, 0, 0}, {-100000000, 1000000000, 0}},
                                    {{100000000, 0, 0}, {100000000, 1000000000, 0}}}}}};
    model["LegacyContractAliases"] = {
        {{"Key", alias_key},
         {"ContextDigest", wrong_digest},
         {"Reason", "unit test U-INV H7a: the role-1 key with a wrong context digest"},
         {"Context",
          {{"Box", tied_probe_feature["Signature"]["Box"]},
           {"Context", tied_probe_feature["Signature"]["Context"]}}}}};
    std::ofstream output(library_path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(comm);

  // 3. P: the preflight on the tied plan records KeyMismatch and leaves the cluster
  //    Missing (rc 0 under the explicit RecordRaw leaf).
  const json manifest = Preflight(tied_plan, library_path, "uinv-h7a-tied");
  const json tied_feature = JunctionCluster(manifest);
  CHECK(tied_feature["Hash"] == alias_key);
  CHECK(tied_feature["Match"]["Status"] == "Missing");
  CHECK(!tied_feature["Match"].contains("LegacyContract"));
  REQUIRE(manifest["Identification"]["Diagnostics"].contains("GeometryFallbacks"));
  const auto &preflight_record =
      manifest["Identification"]["Diagnostics"]["GeometryFallbacks"];
  CHECK(preflight_record["Policy"] == "RecordRaw");
  CHECK(preflight_record["Run"] == "Preflight");
  REQUIRE(preflight_record["Classes"].contains("KeyMismatch"));
  CHECK(preflight_record["Classes"]["KeyMismatch"].get<int>() >= 1);
  CHECK(preflight_record["Classes"].size() == 1);
  for (const auto &entry : preflight_record["Entries"])
  {
    CHECK(entry["Class"] == "KeyMismatch");
    CHECK(entry["Features"] == json::array({tied_feature["Id"]}));
    CHECK(entry["Models"][0] == model_name);
  }
  CHECK(manifest["Summary"]["GeometryFallbacks"]["Count"] == preflight_record["Count"]);

  // 4. S: the operator on the same mesh and library (the solve default RecordRaw) records
  //    the same entries and is not a whole-run fallback (the plan's isolated edges and
  //    convex corners are placed).
  json solve_config = config;
  solve_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      library_path.string();
  solve_config["Problem"]["Output"] = (temp.temp_dir / "uinv-h7a-solve").string();
  IoData iodata(solve_config, false);
  iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(MakeMesh(tied_plan)));
  LaplaceOperator laplace(iodata, meshes);
  SurfaceResponseOperator response(iodata, laplace);
  CHECK(!response.IsRawFallback());
  CHECK(response.GetPatchCount() > 0);
  CHECK(manifest["Summary"]["Counts"]["Exact"].get<int>() > 0);
  const json record = response.GetGeometryFallbackRecord();
  REQUIRE(!record.is_null());
  CHECK(record["Classes"]["KeyMismatch"] == preflight_record["Classes"]["KeyMismatch"]);
  CHECK(CheckGeometryFallbackInvariant(manifest, record) ==
        preflight_record["Count"].get<std::size_t>());
  // The banner names the class and the length share of the SA type.
  const std::string banner = GeometryFallbackBanner(record, "palace.json");
  CHECK_THAT(banner,
             ContainsSubstring("LOW CONFIDENCE") && ContainsSubstring("KeyMismatch"));
#endif
}

// Decision 899 B1 mechanism (B) / 900 MINOR-5 (OI-DESIGN-L-ARC-ADAPT), test U5: the Box +
// Context key of a cluster whose box holds EXCLUDED perimeter segments is the root's on a
// locally refined nonconforming mesh. The U4 claw (bar + finger) under a ceiling the finger
// reaches: the finger's top edge is the edge where the sheet meets the PEC ceiling (an
// excluded NonManifold edge, 2.5 R above the junction's concave corners: inside the
// cluster's box, beyond the claims). The two hexahedra under the finger's top are refined
// once (one side of the sheet; the mesh's EdgeFrameNormal keeps mechanism (A) out): the
// leaf perimeter then splits the excluded edge at the refinement vertices, and the key
// records every excluded segment inside the box per MESH segment — on main the cluster's
// Hash, ContextDigest and Context.ExcludedSegments.Pieces change (the C1 abort / C3
// unmatched pair of the record's class); on the branch the root-level perimeter reproduces
// the unrefined mesh's key exactly. Serial + MPI-2 (the refined serial mesh is
// distributed).
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator cluster key with excluded segments in its box is "
                 "the root's on a locally refined NC mesh",
                 "[surfaceresponseoperator][3d][signature][adaptid][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  auto ReadJson = [](const fs::path &path)
  {
    std::ifstream input(path);
    REQUIRE(input);
    return json::parse(input);
  };
  // The plan (mesh units; R = 0.2; the domain 5 x 1 x 2.5): the bar x in [0.5, 4.5],
  // z in [1.2, 2.0]; the finger x in [2.4, 2.6], z in [2.0, 2.5] up to the ceiling.
  constexpr double ceiling = 2.5;
  const std::vector<PlanRectangle> metal = {{0.5, 1.2, 4.5, 2.0}, {2.4, 2.0, 2.6, ceiling}};
  auto MakeMesh = [&](bool refined)
  {
    mfem::Mesh serial = MakeSheetPlanMesh(5.0, ceiling, metal);
    if (refined)
    {
      serial.EnsureNCMesh(true);
      mfem::Array<int> marked;
      for (int e = 0; e < serial.GetNE(); e++)
      {
        mfem::Vector center(3);
        serial.GetElementCenter(e, center);
        if (center(0) > 2.4 && center(0) < 2.6 && center(1) > 0.25 && center(1) < 0.5 &&
            center(2) > ceiling - 0.1)
        {
          marked.Append(e);
        }
      }
      REQUIRE(marked.Size() == 2);
      serial.GeneralRefinement(marked);
    }
    return std::make_unique<mfem::ParMesh>(comm, serial);
  };

  json config = IslandConfig();
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction["Library"] = spatial_cluster_library_3d_path.string();
  correction["UnmatchedPolicy"] = "Warn";
  correction.erase("PatchConstruction");  // Features (the default)
  auto Identify = [&](bool refined, const std::string &stem)
  {
    json run = config;
    const fs::path out_dir = temp.temp_dir / stem;
    if (Mpi::Root(comm))
    {
      fs::create_directories(out_dir);
    }
    Mpi::Barrier(comm);
    run["Problem"]["Output"] = out_dir.string();
    IoData iodata(run, false);
    iodata.boundaries.cracked_attributes.insert(9);
    const auto mesh = MakeMesh(refined);
    const fs::path requirements_path = out_dir / "surface-response-requirements.json";
    WriteSurfaceResponseRequirements(iodata, *mesh, requirements_path.string());
    Mpi::Barrier(comm);
    return std::make_pair(requirements_path, mesh->GetGlobalNE());
  };
  const auto [initial_requirements, initial_ne] = Identify(false, "u5-initial");
  const auto [refined_requirements, refined_ne] = Identify(true, "u5-refined");
  if (!Mpi::Root(comm))
  {
    return;
  }
  CHECK(refined_ne == initial_ne + 14);  // two hexahedra -> eight children each
  auto JunctionCluster = [](const json &manifest) -> json
  {
    json found;
    for (const auto &feature : manifest["Identification"]["Features"])
    {
      if (feature["Type"] != "SpatialEdgeCluster")
      {
        continue;
      }
      const auto &vertices = feature["Signature"]["Vertices"];
      if (std::any_of(vertices.begin(), vertices.end(),
                      [](const json &vertex) { return vertex["Type"] == "ConcaveCorner"; }))
      {
        REQUIRE(found.is_null());
        found = feature;
      }
    }
    REQUIRE(found.is_object());
    return found;
  };
  const json initial = ReadJson(initial_requirements);
  const json refined = ReadJson(refined_requirements);
  const json initial_cluster = JunctionCluster(initial);
  const json refined_cluster = JunctionCluster(refined);
  // The premise: excluded segments inside the box on the unrefined mesh (the finger's top
  // edge at the ceiling), the cluster keyed with Box + Context.
  CHECK(initial_cluster["SpatialSupport"]["Contract"] == 3);
  const auto &initial_excluded =
      initial_cluster["SpatialSupport"]["Context"]["ExcludedSegments"];
  REQUIRE(initial_excluded["Pieces"].get<int>() >= 1);
  const auto &initial_exclusions = initial["Identification"]["Exclusions"];
  CHECK(std::any_of(
      initial_exclusions.begin(), initial_exclusions.end(), [](const json &exclusion)
      { return exclusion["Class"] == "NonManifold" && exclusion["Count"] == 2; }));
  // The refined mesh: more leaf segments overall, the same identification (FAILS ON MAIN:
  // the excluded pieces split, the key changes).
  CHECK(refined["Identification"]["GeometryDigest"] ==
        initial["Identification"]["GeometryDigest"]);
  CHECK(refined_cluster["Hash"] == initial_cluster["Hash"]);
  CHECK(refined_cluster["SpatialSupport"]["ContextDigest"] ==
        initial_cluster["SpatialSupport"]["ContextDigest"]);
  CHECK(refined_cluster["SpatialSupport"]["Context"]["ExcludedSegments"] ==
        initial_excluded);
  CHECK(refined_cluster["Signature"] == initial_cluster["Signature"]);
  CHECK(refined["Identification"]["Exclusions"] == initial["Identification"]["Exclusions"]);
  REQUIRE(refined["Identification"]["Features"].size() ==
          initial["Identification"]["Features"].size());
  for (std::size_t f = 0; f < initial["Identification"]["Features"].size(); f++)
  {
    CHECK(refined["Identification"]["Features"][f]["Hash"] ==
          initial["Identification"]["Features"][f]["Hash"]);
  }
#endif
}

}  // namespace palace

namespace palace
{

// Decision 903 R2 / 904 (adaptid fix round 2, U7): a saved adapted mesh reproduces the
// producing run's UNCOVERED-portion energies. The producer retains its initial-mesh
// (root-level) edge-distance trees across the AMR cycles, so its uncovered portions are
// credited over their whole root segments on the fine mesh; a follow-on on the saved mesh
// must build the same trees (the root-level perimeter), not the leaf perimeter's, on which
// a root portion spanning refined sub-segments is credited on its midpoint's sub-segment
// only (the g3 residual: -13 % of the junction-lead cluster's uncovered raw energy). The
// U5 claw (a finger on a bar on the cracked sheet, IslandConfig, R = 0.2) with the convex
// library (isolated edge + convex corner): the bar's corners and the isolated edges are
// placed, the junction's concave-corner cluster and the finger's far-end cluster have no
// model and are uncovered requirements at the field singularities the AMR refines.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "SurfaceResponseOperator saved adapted mesh reproduces the producing "
                 "run's uncovered-portion energies",
                 "[surfaceresponseoperator][3d][adaptid][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P3-23: both crack forms (the legacy key of SD-801; upstream's default = the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  MPI_Comm comm = Mpi::World();
  auto ReadJson = [](const fs::path &path)
  {
    std::ifstream input(path);
    REQUIRE(input);
    return json::parse(input);
  };
  const fs::path mesh_path = temp.temp_dir / "adaptid-uncovered-claw.mesh";
  const fs::path basis_path = temp.temp_dir / "adaptid-uncovered-basis-points.csv";
  const fs::path library_path =
      temp.temp_dir / "fabrication-process-adaptid-uncovered-3d.json";
  const fs::path producer_dir = temp.temp_dir / "adaptid-uncovered-producer";
  const fs::path follow_on_dir = temp.temp_dir / "adaptid-uncovered-follow-on";
  const fs::path saved_mesh_path =
      producer_dir / SavedAdaptMeshName("adaptid-uncovered-claw");
  // The plan (mesh units; the domain 5 x 1 x 3): the bar x in [0.5, 4.5], z in [1.2, 2.0];
  // the finger x in [2.4, 2.6], z in [2.0, 2.8]; the rest of the sheet y = 0.5 is the SA
  // interface (attribute 10) beside the metal, so that the within-R energy of the
  // uncovered portions is the real field energy at the metal edges (on the PEC itself the
  // tangential field vanishes and the uncovered energy would be roundoff). The library: the
  // convex 3D library's isolated edge and 90-degree convex corner on the SA interface alone
  // (the F-DB-a test's form: Interfaces SA / Coupon 1, the edge's basis points at +-R).
  if (Mpi::Root(comm))
  {
    mfem::Mesh serial =
        MakeSheetPlanMesh(5.0, 3.0, {{0.5, 1.2, 4.5, 2.0}, {2.4, 2.0, 2.6, 2.8}}, 10);
    std::ofstream output(mesh_path);
    serial.Print(output);
    {
      std::ofstream basis(basis_path);
      basis << "x,y,z\n"
            << "-0.2,-0.2,0.0\n"
            << "0.2,-0.2,0.0\n"
            << "0.2,0.2,0.0\n"
            << "-0.2,0.2,0.0\n";
    }
    json library = ReadJson(convex_library_3d_path);
    library["Name"] = "unit-test-process-adaptid-uncovered-3d";
    for (auto &model : library["Models"])
    {
      model["Interfaces"] = {{{"Type", "SA"}, {"Coupon", 1}}};
      if (model["Topology"] == "IsolatedEdge")
      {
        model["BasisPoints"] = basis_path.string();
      }
    }
    std::ofstream output_library(library_path);
    output_library << library.dump(2) << "\n";
  }
  Mpi::Barrier(comm);
  json config = IslandConfig(crack_policy);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;  // the fixture matrices' within-R rows are at R = 0.2 m
  config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {10};
  config["Model"]["Refinement"] = {{"MaxIts", 2},           {"Tol", 1.0e-12},
                                   {"UpdateFraction", 0.5}, {"Nonconformal", true},
                                   {"SaveAdaptMesh", true}, {"MaxNCLevels", 8}};
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction["Library"] = library_path.string();
  correction["UnmatchedPolicy"] = "Warn";
  correction.erase("PatchConstruction");  // Features (the default)
  // The same (tight) solver tolerances in both runs: the 1e-8 energy bar under a different
  // partition of the same mesh (the producer's rebalanced one, the follow-on's fresh one).
  // The case compares every row of the uncovered-energy table, the self-consistent rows
  // too: CorrectionMode Both (the default before the v1 cut; PostprocessOnly leaves those
  // rows nan).
  correction["Developer"] = true;
  correction["CorrectionMode"] = "Both";
  correction["SolveTol"] = 1.0e-13;
  config["Solver"]["Linear"] = {{"Tol", 1.0e-13}, {"MaxIts", 500}};
  config["Problem"]["Output"] = producer_dir.string();
  test::RunElectrostatic(config);
  Mpi::Barrier(comm);
  REQUIRE(fs::is_regular_file(saved_mesh_path));
  json follow_on = config;
  follow_on["Model"]["Mesh"] = saved_mesh_path.string();
  follow_on["Model"]["Refinement"] = {{"MaxIts", 0}};
  follow_on["Problem"]["Output"] = follow_on_dir.string();
  test::RunElectrostatic(follow_on);
  Mpi::Barrier(comm);
  // The premise: the saved mesh's LEAF perimeter carries refinement-generated vertices (the
  // post-processing extraction of main's form; without them the comparison is vacuous).
  auto LeafSegments = [&](const json &run)
  {
    IoData iodata(run, false);
    auto mesh = mesh::ReadMesh(iodata, comm);
    return ExtractMetalEdgeGeometry(*mesh, iodata.boundaries,
                                    JointNoiseExtractionFor(iodata.boundaries))
        .segments.size();
  };
  const std::size_t initial_leaf_segments = LeafSegments(config);
  const std::size_t saved_leaf_segments = LeafSegments(follow_on);
  // The retained trees' perimeter: the producer's is its initial mesh's (leaf = root), the
  // follow-on's the saved mesh's ROOT-LEVEL perimeter (decision 904 A3.2): the same
  // segments in the same order, to the coordinate round trip.
  auto RetainedPerimeter = [&](const json &run)
  {
    IoData iodata(run, false);
    auto mesh = mesh::ReadMesh(iodata, comm);
    MetalSurfaceExtraction surface = JointNoiseExtractionFor(iodata.boundaries);
    surface.root_level_perimeter = true;
    const auto geometry = ExtractMetalEdgeGeometry(*mesh, iodata.boundaries, surface);
    std::vector<std::array<double, 6>> segments;
    for (const auto &segment : geometry.segments)
    {
      const auto &p0 = geometry.vertices[segment.vertices[0]].coordinate;
      const auto &p1 = geometry.vertices[segment.vertices[1]].coordinate;
      segments.push_back({p0[0], p0[1], p0[2], p1[0], p1[1], p1[2]});
    }
    return std::make_pair(segments, geometry.refinement_points.size());
  };
  const auto [initial_segments, initial_refinement_points] = RetainedPerimeter(config);
  const auto [saved_segments, saved_refinement_points] = RetainedPerimeter(follow_on);
  if (!Mpi::Root(comm))
  {
    return;
  }
  CHECK(saved_leaf_segments > initial_leaf_segments);
  CHECK(initial_refinement_points == 0);
  CHECK(saved_refinement_points > 0);
  REQUIRE(saved_segments.size() == initial_segments.size());
  for (std::size_t i = 0; i < initial_segments.size(); i++)
  {
    for (int k = 0; k < 6; k++)
    {
      CHECK_THAT(saved_segments[i][k], WithinAbs(initial_segments[i][k], 1.0e-12));
    }
  }
  const json producer_meta = ReadJson(producer_dir / "palace.json");
  const json follow_on_meta = ReadJson(follow_on_dir / "palace.json");
  CHECK(producer_meta["Problem"]["MeshElements"] ==
        follow_on_meta["Problem"]["MeshElements"]);
  const auto &producer_response = producer_meta["SurfaceResponse"];
  const auto &follow_on_response = follow_on_meta["SurfaceResponse"];
  // The placed set and the uncovered set are the producer's (decision 899 B1), and some
  // feature IS uncovered: a positive uncovered length on both sides.
  REQUIRE(producer_response["ModelCatalog"].size() ==
          follow_on_response["ModelCatalog"].size());
  for (std::size_t m = 0; m < producer_response["ModelCatalog"].size(); m++)
  {
    CHECK(producer_response["ModelCatalog"][m]["Name"] ==
          follow_on_response["ModelCatalog"][m]["Name"]);
    CHECK(producer_response["ModelCatalog"][m]["PatchCount"] ==
          follow_on_response["ModelCatalog"][m]["PatchCount"]);
  }
  REQUIRE(producer_response["Diagnostics"]["Uncovered"]["Length"].get<double>() > 0.0);
  CHECK_THAT(
      follow_on_response["Diagnostics"]["Uncovered"]["Length"].get<double>(),
      Catch::Matchers::WithinRel(
          producer_response["Diagnostics"]["Uncovered"]["Length"].get<double>(), 1e-12));
  CHECK(producer_response["Diagnostics"]["Uncovered"]["Count"] ==
        follow_on_response["Diagnostics"]["Uncovered"]["Count"]);

  // The uncovered-energy table (per source, evaluation and type: the within-R energy of the
  // uncovered portions and its share, per target interface) of the producer's last cycle
  // and of the follow-on: text fields equal, numbers to 1e-8 relative. ON MAIN'S FORM the
  // follow-on's leaf trees credit a refined root portion on one sub-segment only: the
  // uncovered energy differs by the footprint the refinement removed (-57 % to -68 % here;
  // the g3 junction-lead cluster -13 %). In this fixture the uncovered energy is up to ~2 %
  // of a target interface's corrected energy (the within-R field at the metal edges beside
  // the sheet), so the corrected tables below discriminate too: the follow-on's corrected
  // interface energies read up to ~1.5 % below the producer's on main's form.
  auto Number = [](const std::string &field) -> std::optional<double>
  {
    std::size_t consumed = 0;
    try
    {
      const double value = std::stod(field, &consumed);
      return consumed == field.size() ? std::optional<double>(value) : std::nullopt;
    }
    catch (const std::exception &)
    {
      return std::nullopt;
    }
  };
  auto CompareRows = [&](const std::string &name)
  {
    REQUIRE(fs::is_regular_file(producer_dir / name));
    REQUIRE(fs::is_regular_file(follow_on_dir / name));
    const auto producer_rows = ReadPatchRows(producer_dir / name);
    const auto follow_on_rows = ReadPatchRows(follow_on_dir / name);
    REQUIRE(producer_rows.size() == follow_on_rows.size());
    REQUIRE(!producer_rows.empty());
    double table_scale = 0.0;
    for (const auto &row : producer_rows)
    {
      for (const auto &field : row)
      {
        if (const auto value = Number(field))
        {
          table_scale = std::max(table_scale, std::abs(*value));
        }
      }
    }
    for (std::size_t r = 0; r < producer_rows.size(); r++)
    {
      REQUIRE(producer_rows[r].size() == follow_on_rows[r].size());
      for (std::size_t c = 0; c < producer_rows[r].size(); c++)
      {
        const auto producer_value = Number(producer_rows[r][c]);
        const auto follow_on_value = Number(follow_on_rows[r][c]);
        if (producer_value && follow_on_value)
        {
          const double scale =
              std::max({std::abs(*producer_value), 1.0e-6 * table_scale, 1.0e-30});
          CHECK_THAT(*follow_on_value, WithinAbs(*producer_value, 1.0e-8 * scale));
        }
        else
        {
          CHECK(producer_rows[r][c] == follow_on_rows[r][c]);
        }
      }
    }
  };
  CompareRows("surface-response-uncovered-energy.csv");
  // The corrected energies of the producer's last cycle and of the follow-on (the uncovered
  // raw energy is kept in the fixed-trace / fixed-flux / self-consistent energies): 1e-8
  // relative at the same solver tolerance. The table scale is taken over the FINITE entries
  // only and a non-finite entry (the +inf Q of this LossTan-free interface, a NaN of an
  // absent evaluation) must be reproduced as such: an infinite scale would make every
  // finite comparison vacuous.
  auto CompareTable = [&](const std::string &name)
  {
    Table producer_table = test::LoadCsv(producer_dir / name);
    Table follow_on_table = test::LoadCsv(follow_on_dir / name);
    REQUIRE(producer_table.n_cols() == follow_on_table.n_cols());
    REQUIRE(producer_table.n_cols() > 0);
    double table_scale = 0.0;
    for (std::size_t c = 0; c < producer_table.n_cols(); c++)
    {
      for (const double value : producer_table[c].data)
      {
        if (std::isfinite(value))
        {
          table_scale = std::max(table_scale, std::abs(value));
        }
      }
    }
    REQUIRE(table_scale > 0.0);
    for (std::size_t c = 0; c < producer_table.n_cols(); c++)
    {
      const Column &producer_column = producer_table[c];
      const Column &follow_on_column = follow_on_table[c];
      REQUIRE(producer_column.data.size() == follow_on_column.data.size());
      for (std::size_t i = 0; i < producer_column.data.size(); i++)
      {
        if (!std::isfinite(producer_column.data[i]))
        {
          CHECK(((std::isnan(producer_column.data[i]) &&
                  std::isnan(follow_on_column.data[i])) ||
                 follow_on_column.data[i] == producer_column.data[i]));
          continue;
        }
        const double scale =
            std::max({std::abs(producer_column.data[i]), 1.0e-6 * table_scale, 1.0e-30});
        CHECK_THAT(follow_on_column.data[i],
                   WithinAbs(producer_column.data[i], 1.0e-8 * scale));
      }
    }
  };
  CompareTable("surface-Q-corrected.csv");
  CompareTable("terminal-C-corrected.csv");
#endif
}

// Lane L1 (rulings 1714 / 1715; decision 1723: the snap's energy leg on a unit fixture).
// One metal bar on the cracked sheet with the SA interface (attribute 10) around it
// (IslandConfig, R = 0.2; the convex library's isolated edge and 90-degree convex corner on
// SA): the sheet surrounds the bar's four convex corners, so a sheet point diagonal from a
// corner has its nearest foot AT the corner vertex, the clamped end of a tree segment (the
// exterior vertex quadrant). Every served claim end moved 1 ulp per coordinate into its
// portion (toward the other end): (a) as the SERVED list, the ends at a segment end are
// round-off short and snapped: the served bins equal the exact claims' (round-off) and the
// round-off-short population carries energy > 0 (the quadrants the snap gives back); (b) as
// a KEPT class the same list is counted and never snapped: its energy is LOWER than the
// exact list's, by more than 0 and by at most the population's energy (the direction of
// OI-FOOT-TEST-VERTEX- ROUNDOFF: a kept portion one round-off short of a convex vertex
// drops that quadrant).
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "Coverage snap gives back an exterior vertex quadrant's energy",
                 "[postoperator][surfaceresponseoperator][3d][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // P4 S3-0 (review r2084 F-1): both crack forms (the legacy key; upstream's default = the
  // key unset), as P3-23.
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  MPI_Comm comm = Mpi::World();
  const fs::path mesh_path = temp.temp_dir / "coverage-snap-bar.mesh";
  const fs::path basis_path = temp.temp_dir / "coverage-snap-basis-points.csv";
  const fs::path library_path = temp.temp_dir / "fabrication-process-coverage-snap-3d.json";
  // The root writes the inputs; whether it could read the library source is asserted on
  // every rank AFTER the barrier (decision 1616: no root-only REQUIRE before a barrier).
  int input_ok = 1;
  if (Mpi::Root(comm))
  {
    mfem::Mesh serial = MakeSheetPlanMesh(3.0, 3.0, {{1.0, 1.0, 2.0, 2.0}}, 10);
    std::ofstream output(mesh_path);
    serial.Print(output);
    {
      std::ofstream basis(basis_path);
      basis << "x,y,z\n"
            << "-0.2,-0.2,0.0\n"
            << "0.2,-0.2,0.0\n"
            << "0.2,0.2,0.0\n"
            << "-0.2,0.2,0.0\n";
    }
    std::ifstream input(convex_library_3d_path);
    input_ok = input ? 1 : 0;
    if (input_ok)
    {
      json library = json::parse(input);
      library["Name"] = "unit-test-process-coverage-snap-3d";
      for (auto &model : library["Models"])
      {
        model["Interfaces"] = {{{"Type", "SA"}, {"Coupon", 1}}};
        if (model["Topology"] == "IsolatedEdge")
        {
          model["BasisPoints"] = basis_path.string();
        }
      }
      std::ofstream output_library(library_path);
      output_library << library.dump(2) << "\n";
    }
  }
  Mpi::Barrier(comm);
  Mpi::Broadcast(1, &input_ok, 0, comm);
  REQUIRE(input_ok == 1);
  json config = IslandConfig(crack_policy);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;
  config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Attributes"] = {10};
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction["Library"] = library_path.string();
  correction["UnmatchedPolicy"] = "Warn";
  correction.erase("PatchConstruction");  // Features (the default)
  IoData iodata(config, false);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(mesh::ReadMesh(iodata, comm)));
  LaplaceOperator laplace(iodata, meshes);
  SurfaceResponseOperator response(iodata, laplace);
  REQUIRE(response.GetPatchCount() > 0);
  const auto served = response.GetModelRawClaimPortions().portions.Expand();
  REQUIRE_FALSE(served.empty());

  PostOperator<ProblemType::ELECTROSTATIC> post_op(iodata, laplace);
  // A smooth potential with a tangential field on the whole sheet (no solve: the partition
  // only integrates the given field).
  mfem::ParGridFunction potential(&laplace.GetH1Space().Get());
  mfem::FunctionCoefficient potential_coefficient(
      [](const mfem::Vector &x)
      { return std::sin(1.3 * x[0] + 0.4) * std::cosh(0.7 * x[2]) + 0.3 * x[1] * x[1]; });
  potential.ProjectCoefficient(potential_coefficient);
  mfem::ParDiscreteLinearOperator gradient(&laplace.GetH1Space().Get(),
                                           &laplace.GetNDSpace().Get());
  gradient.AddDomainInterpolator(new mfem::GradientInterpolator());
  gradient.Assemble();
  GridFunction field(laplace.GetNDSpace());
  gradient.Mult(potential, field.Real());
  field.Real() *= -1.0;
  Vector e(laplace.GetNDSpace().GetTrueVSize());
  field.Real().GetTrueDofs(e);
  field.Real().SetFromTrueDofs(e);
  field.Real().ExchangeFaceNbrData();

  // Every end 1 ulp toward the other end in each coordinate along which the portion runs.
  auto moved = served;
  for (auto &portion : moved)
  {
    const auto p0 = portion.p0, p1 = portion.p1;
    for (int d = 0; d < 3; d++)
    {
      if (p0[d] != p1[d])
      {
        portion.p0[d] = std::nextafter(p0[d], p1[d]);
        portion.p1[d] = std::nextafter(p1[d], p0[d]);
      }
    }
  }
  const auto &surf_post_op = post_op.GetSurfacePostOp();
  const std::vector<SurfacePostOperator::UncoveredPerimeterPortion> no_claims;
  auto Served = [](const SurfacePostOperator::InterfaceCoveragePartition &partition)
  {
    double sum = 0.0;
    for (const auto &[label, energy] : partition.served)
    {
      (void)label;
      sum += energy;
    }
    return sum;
  };
  auto Kept = [](const SurfacePostOperator::InterfaceCoveragePartition &partition)
  {
    double sum = 0.0;
    for (const auto &[key, energy] : partition.classes)
    {
      (void)key;
      sum += energy;
    }
    return sum;
  };

  // (a) The served list: snapped.
  const auto exact =
      surf_post_op.GetInterfaceCoveragePartition({4}, field, nullptr, {}, served).at(4);
  const auto snapped =
      surf_post_op.GetInterfaceCoveragePartition({4}, field, nullptr, {}, moved).at(4);
  REQUIRE(exact.within > 0.0);
  REQUIRE(Served(exact) > 0.0);
  CHECK(snapped.served_ends.roundoff_count > exact.served_ends.roundoff_count);
  CHECK(snapped.served_ends.roundoff_distance > 0.0);
  CHECK(snapped.served_ends.roundoff_energy > 0.0);  // THE quadrants given back
  CHECK(snapped.served_ends.roundoff_energy <= Served(exact));
  CHECK_THAT(Served(snapped), WithinRel(Served(exact), 1.0e-12));
  CHECK_THAT(snapped.unclaimed, WithinAbs(exact.unclaimed, 1.0e-12 * exact.within));
  for (const auto &[label, energy] : exact.served)
  {
    REQUIRE(snapped.served.count(label) == 1);
    CHECK_THAT(snapped.served.at(label), WithinAbs(energy, 1.0e-12 * exact.within));
  }

  // (b) The same list as a kept class: counted, never snapped.
  const auto kept_exact = surf_post_op
                              .GetInterfaceCoveragePartition(
                                  {4}, field, nullptr, {{"Missing", &served}}, no_claims)
                              .at(4);
  const auto kept_moved = surf_post_op
                              .GetInterfaceCoveragePartition(
                                  {4}, field, nullptr, {{"Missing", &moved}}, no_claims)
                              .at(4);
  CHECK(kept_moved.kept_ends.roundoff_count > kept_exact.kept_ends.roundoff_count);
  CHECK(kept_moved.kept_ends.roundoff_energy > 0.0);
  CHECK(kept_moved.served_ends.roundoff_count == 0);
  const double lost = Kept(kept_exact) - Kept(kept_moved);
  CHECK(lost > 0.0);
  // Ruling 1731: the directional census is EXACT: the kept loss IS the round-off-short
  // energy, and the same vertex quadrants the snap gives back to the served list.
  CHECK_THAT(lost,
             WithinAbs(kept_moved.kept_ends.roundoff_energy, 1.0e-12 * kept_exact.within));
  CHECK_THAT(kept_moved.kept_ends.roundoff_energy,
             WithinAbs(snapped.served_ends.roundoff_energy, 1.0e-12 * exact.within));
  CHECK_THAT(Kept(kept_exact), WithinRel(Served(exact), 1.0e-12));

  // (c) Ruling 1731: every end 1 ulp OUTWARD (beyond its vertex): round-off beyond, the
  // clamped foot reaches the segment end, nothing snapped and nothing at stake; the bins
  // are the exact claims' bitwise, served and kept.
  auto outward = served;
  for (auto &portion : outward)
  {
    const auto p0 = portion.p0, p1 = portion.p1;
    for (int d = 0; d < 3; d++)
    {
      if (p0[d] != p1[d])
      {
        portion.p0[d] = std::nextafter(p0[d], p0[d] + (p0[d] - p1[d]));
        portion.p1[d] = std::nextafter(p1[d], p1[d] + (p1[d] - p0[d]));
      }
    }
  }
  const auto beyond =
      surf_post_op.GetInterfaceCoveragePartition({4}, field, nullptr, {}, outward).at(4);
  CHECK(beyond.served_ends.roundoff_beyond_count > exact.served_ends.roundoff_beyond_count);
  CHECK(beyond.served_ends.roundoff_beyond_distance > 0.0);
  CHECK(beyond.served_ends.roundoff_count == exact.served_ends.roundoff_count);
  CHECK(beyond.served_ends.roundoff_energy == 0.0);
  CHECK(beyond.unclaimed == exact.unclaimed);
  CHECK(beyond.served == exact.served);
  const auto kept_beyond = surf_post_op
                               .GetInterfaceCoveragePartition(
                                   {4}, field, nullptr, {{"Missing", &outward}}, no_claims)
                               .at(4);
  CHECK(kept_beyond.kept_ends.roundoff_beyond_count > 0);
  CHECK(kept_beyond.kept_ends.roundoff_count == kept_exact.kept_ends.roundoff_count);
  CHECK(kept_beyond.kept_ends.roundoff_energy == 0.0);
  CHECK(kept_beyond.classes == kept_exact.classes);
#endif
}

// OI-PATCH-ENERGY-CSV-QUADRATIC-ROOT-WRITER (decision 1544): the Maxwell patch-energy
// rows build a response's max loop residuals ONCE. A timing guard at 2e5 patches x 2e5
// loop records: the former per-row rebuild (rows x loops; ~0.01 s per rebuild at 1e5
// records measured on the cluster host) would take thousands of seconds for these 6e5
// rows; the bound is 10 s.
TEST_CASE("Maxwell patch-energy rows build the max loop residuals once per response",
          "[surfaceresponseoperator][patchenergyrows][Serial]")
{
  using Response = SurfaceResponseOperator::MaxwellResponse;
  {
    Response small;
    small.path_loop_residuals = {{3, 0, 0, 0, 0.5, 1.0},
                                 {3, 0, 1, 0, 0.7, 1.0},
                                 {3, 0, 2, 1, 0.9, 1.0},
                                 {5, 0, 0, 1, 0.4, 1.0}};
    const auto max_loops = MaxwellPatchMaxLoopResiduals(small);
    REQUIRE(max_loops.size() == 1);
    CHECK(max_loops.at(3) == 0.7);
  }
  constexpr int n = 200000;
  Response confidence, self_consistent;
  for (Response *response : {&confidence, &self_consistent})
  {
    response->patch_contributions.resize(n);
    response->path_loop_residuals.resize(n);
    for (int i = 0; i < n; i++)
    {
      response->patch_contributions[i].patch = i;
      response->path_loop_residuals[i].patch = i;
      response->path_loop_residuals[i].kind = i % 7 == 0 ? 1 : 0;
      response->path_loop_residuals[i].residual = 1.0e-3 * (i % 97);
    }
  }
  std::size_t rows = 0, missing = 0, wrong = 0;
  int previous = -1;
  const auto start = std::chrono::steady_clock::now();
  ForEachMaxwellPatchEnergyRow(
      confidence, true, self_consistent, true,
      [&](int evaluation, const Response &response, const std::map<int, double> &max_loops,
          const SurfaceResponseOperator::PatchContribution &data, bool fixed_flux)
      {
        rows++;
        wrong += (evaluation < previous || (evaluation == 1) != fixed_flux ||
                  (evaluation == 2) != (&response == &self_consistent))
                     ? 1
                     : 0;
        previous = evaluation == 1 ? 0 : evaluation;
        const auto loop = max_loops.find(data.patch);
        if (data.patch % 7 == 0)
        {
          missing += loop == max_loops.end() ? 0 : 1;
        }
        else
        {
          missing += loop == max_loops.end() ? 1 : 0;
          wrong += loop != max_loops.end() && loop->second != 1.0e-3 * (data.patch % 97);
        }
      });
  const double wall =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  INFO("wall " << wall << " s for " << rows << " rows");
  CHECK(rows == 3 * static_cast<std::size_t>(n));
  CHECK(missing == 0);
  CHECK(wrong == 0);
  CHECK(wall < 10.0);
}

}  // namespace palace
