// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <random>
#include <tuple>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/edgedistance.hpp"
#include "utils/geodata.hpp"
#include "utils/interfaceownership.hpp"
#include "utils/interfaceregion.hpp"
#include "utils/iodata.hpp"
#include "utils/ownershipquadrature.hpp"
#include "utils/units.hpp"

namespace palace
{
namespace
{
class OwnershipFile
{
public:
  std::string path;
  explicit OwnershipFile(const std::string &rows)
  {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    path = (std::filesystem::temp_directory_path() /
            ("palace-ownership-" + std::to_string(Mpi::Rank(Mpi::World())) + "-" +
             std::to_string(stamp) + ".csv"))
               .string();
    std::ofstream output(path);
    output << "Group,Conductor,Slot,Role,Radius,X0,Y0,Z0,X1,Y1,Z1\n" << rows;
  }
  ~OwnershipFile() { std::filesystem::remove(path); }
};
const std::string two_slots = "1,1,0,Signature,1,0,-2,0,0,2,0\n"
                              "1,1,1,Signature,1,1,-2,0,1,2,0\n";

// The owned-sample cache (package P10d): two ownership groups on the top face z = 1 of the
// unit box, group 1 split at x = 1/2, group 2 at y = 1/2.
const std::string two_groups = two_slots + "2,1,0,Signature,1,-2,0,0,2,0,0\n"
                                           "2,1,1,Signature,1,-2,1,0,2,1,0\n";

// The boundary attribute of the top face z = 1 of a MakeCartesian3D unit box.
int TopAttribute(mfem::Mesh &serial)
{
  mfem::Vector center(3);
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    auto *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
    if (std::abs(center(2) - 1.0) < 1e-12)
    {
      return serial.GetBdrAttribute(be);
    }
  }
  return -1;
}
}  // namespace

TEST_CASE("Interface ownership coordinates and hierarchy",
          "[interfaceownership][Serial][Parallel]")
{
  OwnershipFile file(two_slots);
  InterfaceOwnershipPartition partition(file.path, 1, 1.0), scaled(file.path, 1, 4.0);
  mfem::Vector point(3);
  for (double x : {0.1, 0.49, 0.5, 0.51, 0.9})
  {
    point = 0.0;
    point(0) = x;
    point(2) = 0.2;
    const int expected = x <= 0.5 ? 0 : 1;
    CHECK(partition.SelectSlot(point) == expected);
    point /= 4.0;
    CHECK(scaled.SelectSlot(point) == expected);
  }
  OwnershipFile reversed("1,1,1,Signature,1,1,-2,0,1,2,0\n"
                         "1,1,0,Signature,1,0,-2,0,0,2,0\n");
  point = 0.0;
  point(0) = 0.5;
  CHECK(InterfaceOwnershipPartition(reversed.path, 1, 1.0).SelectSlot(point) == 0);

  OwnershipFile hierarchical("0,1,0,Boundary,1,0,-0.1,0,0,0.1,0\n"
                             "0,2,0,Boundary,1,2,-0.1,0,2,0.1,0\n"
                             "0,1,0,Signature,1,0,-5,0,0,5,0\n"
                             "0,2,1,Signature,1,0.25,-5,0,0.25,5,0\n");
  InterfaceOwnershipPartition sa(hierarchical.path, 0, 1.0);
  point = 0.0;
  point(0) = 0.2;
  point(2) = 10.0;
  CHECK(sa.SelectSlot(point) ==
        0);  // Physical conductor first; z is irrelevant to SA gate.
  point(1) = 4.0;
  CHECK(sa.SelectSlot(point) == 1);  // Beyond 3R, all signatures compete.
  CHECK_THROWS(InterfaceOwnershipPartition(file.path, 99, 1.0));
  CHECK_THROWS(InterfaceOwnershipPartition(file.path, 1, 0.0));
  OwnershipFile malformed(two_slots + "2,1,0,Signature,1,nan,0,0,1,0,0\n");
  CHECK_THROWS(InterfaceOwnershipPartition(malformed.path, 1, 1.0));
  OwnershipFile zero("1,1,0,Signature,1,0,0,0,0,0,0\n");
  CHECK_THROWS(InterfaceOwnershipPartition(zero.path, 1, 1.0));
  OwnershipFile missing("1,1,0,Boundary,1,0,-1,0,0,1,0\n"
                        "1,2,0,Signature,1,1,-1,0,1,1,0\n");
  CHECK_THROWS(InterfaceOwnershipPartition(missing.path, 1, 1.0));

  config::InterfaceDielectricData data;
  Units units(1e-6, 4e-6);
  config::Nondimensionalize(units, data);
  CHECK(data.ownership_coordinate_scale == 4.0);
}

TEST_CASE("Ownership quadrature positive moments", "[interfaceownership][Serial][Parallel]")
{
  for (int order : {2, 12, 20, 32, 48})
  {
    const OwnershipQuadrature quadrature(order);
    const auto &rule = quadrature.Get(mfem::Geometry::TRIANGLE);
    bool positive = true;
    for (int q = 0; q < rule.GetNPoints(); q++)
    {
      positive &= rule.IntPoint(q).weight > 0.0;
    }
    REQUIRE(positive);
    for (int a = 0; a <= std::min(6, order); a++)
    {
      for (int b = 0; b <= std::min(6, order) - a; b++)
      {
        double integral = 0.0;
        for (int q = 0; q < rule.GetNPoints(); q++)
        {
          const auto &p = rule.IntPoint(q);
          integral += p.weight * std::pow(p.x, a) * std::pow(p.y, b);
        }
        const double expected =
            std::tgamma(a + 1.) * std::tgamma(b + 1.) / std::tgamma(a + b + 3.);
        CHECK_THAT(integral, Catch::Matchers::WithinAbs(expected, 1e-13));
      }
    }
  }
}

TEST_CASE("Interface ownership exhaustive surface quadrature",
          "[interfaceownership][Serial][Parallel]")
{
  OwnershipFile file(two_slots);
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::TETRAHEDRON);
  int top = -1;
  mfem::Vector center(3);
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    auto *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
    if (std::abs(center(2) - 1.0) < 1e-12)
    {
      top = serial.GetBdrAttribute(be);
      break;
    }
  }
  REQUIRE(top > 0);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MaterialOperator materials({material}, periodic, ProblemType::ELECTROSTATIC, mesh);
  GridFunction field(nd_space, false);
  mfem::Vector value(3);
  value = 0.0;
  value(2) = 1.0;
  mfem::VectorConstantCoefficient coefficient(value);
  field.Real().ProjectCoefficient(coefficient);

  config::InterfaceDielectricData data;
  data.attributes = {top};
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData plain;
  plain.dielectric.emplace(1, data);
  SurfacePostOperator unmasked(plain, ProblemType::ELECTROSTATIC, materials, h1_space,
                               nd_space);
  const double reference = unmasked.GetInterfaceElectricFieldEnergy(1, field, 0.0);
  CHECK_THAT(reference, Catch::Matchers::WithinAbs(0.05, 1e-12));

  data.ownership_data_file = file.path;
  data.ownership_group = 1;
  data.ownership_quadrature_order = 12;
  data.ownership_slot = 0;
  config::BoundaryPostData partitioned;
  partitioned.dielectric.emplace(1, data);
  data.ownership_slot = 1;
  partitioned.dielectric.emplace(2, data);
  SurfacePostOperator post(partitioned, ProblemType::ELECTROSTATIC, materials, h1_space,
                           nd_space);
  const double a = post.GetInterfaceElectricFieldEnergy(1, field, 0.0);
  const double b = post.GetInterfaceElectricFieldEnergy(2, field, 0.0);
  CHECK_THAT(a + b, Catch::Matchers::WithinAbs(reference, 1e-12));
  CHECK_THAT(a, Catch::Matchers::WithinAbs(reference / 2, 1e-12));
  CHECK_THAT(b, Catch::Matchers::WithinAbs(reference / 2, 1e-12));

  auto matrix_data = partitioned;
  for (auto &[index, entry] : matrix_data.dielectric)
  {
    entry.localize_edge_energy = true;
    entry.save_local_edge_energy = false;
    entry.edge_attributes = {top};
    entry.edge_distances = {2.0};
    entry.edge_frame_normal = std::array<double, 3>{0.0, 0.0, 1.0};
  }
  SurfacePostOperator matrix_post(matrix_data, ProblemType::ELECTROSTATIC, materials,
                                  h1_space, nd_space);
  GridFunction second(nd_space, false);
  value(2) = 2.0;
  mfem::VectorConstantCoefficient second_coefficient(value);
  second.Real().ProjectCoefficient(second_coefficient);
  const auto matrices =
      matrix_post.GetInterfaceElectricFieldEnergyMatrices({&field, &second}, {});
  for (int i = 0; i < 2; i++)
  {
    for (int j = 0; j < 2; j++)
    {
      const double sum =
          matrices.at(1).at(0).energy_total(i, j) + matrices.at(2).at(0).energy_total(i, j);
      CHECK_THAT(sum, Catch::Matchers::WithinAbs(reference * (i + 1) * (j + 1), 1e-12));
    }
  }
  // The streaming one-pass Gram (the archive reduction, decision 62(4)) reproduces the
  // batched matrices to roundoff: the same samples (ownership selection included), each
  // field evaluated once into its amplitude row, S = F W F^T assembled from the rows.
  {
    const auto samples = matrix_post.CacheInterfaceResponseSamples();
    REQUIRE(samples.size() == 2);
    std::size_t sample_total = 0;
    for (const auto &interface_samples : samples)
    {
      CHECK(interface_samples.components == 4);
      CHECK(interface_samples.Count() == interface_samples.elements.size());
      CHECK(interface_samples.Count() == interface_samples.distances.size());
      sample_total += interface_samples.Count();
    }
    Mpi::GlobalSum(1, &sample_total, Mpi::World());
    CHECK(sample_total > 0);
    const GridFunction *fields[2] = {&field, &second};
    for (const auto &interface_samples : samples)
    {
      std::vector<double> rows(2 * interface_samples.RowSize(), 0.0);
      for (int i = 0; i < 2; i++)
      {
        matrix_post.EvaluateInterfaceResponseRow(interface_samples, *fields[i], nullptr,
                                                 rows.data() +
                                                     i * interface_samples.RowSize());
      }
      const auto streamed = matrix_post.AssembleInterfaceResponseMatrices(
          interface_samples, rows.data(), 2, Mpi::World());
      const auto &batched = matrices.at(interface_samples.interface_index);
      REQUIRE(streamed.size() == batched.size());
      for (std::size_t entry = 0; entry < batched.size(); entry++)
      {
        CHECK(streamed[entry].distance == batched[entry].distance);
        const mfem::DenseMatrix *pairs[6][2] = {
            {&streamed[entry].energy_total, &batched[entry].energy_total},
            {&streamed[entry].energy_inside, &batched[entry].energy_inside},
            {&streamed[entry].energy_total_normal, &batched[entry].energy_total_normal},
            {&streamed[entry].energy_inside_normal, &batched[entry].energy_inside_normal},
            {&streamed[entry].energy_total_tangential,
             &batched[entry].energy_total_tangential},
            {&streamed[entry].energy_inside_tangential,
             &batched[entry].energy_inside_tangential}};
        for (const auto &pair : pairs)
        {
          for (int i = 0; i < 2; i++)
          {
            for (int j = 0; j < 2; j++)
            {
              const double scale = std::max(std::abs((*pair[1])(i, j)), 1e-300);
              CHECK_THAT(
                  (*pair[0])(i, j) - (*pair[1])(i, j),
                  Catch::Matchers::WithinAbs(0.0, 1e-12 * std::max(scale, reference)));
              CHECK((*pair[0])(i, j) == (*pair[0])(j, i));
            }
          }
        }
      }
    }
  }
  partitioned.dielectric.erase(2);
  CHECK_THROWS(SurfacePostOperator(partitioned, ProblemType::ELECTROSTATIC, materials,
                                   h1_space, nd_space));
  data.ownership_slot = 0;
  partitioned.dielectric.emplace(2, data);
  CHECK_THROWS(SurfacePostOperator(partitioned, ProblemType::ELECTROSTATIC, materials,
                                   h1_space, nd_space));
  partitioned.dielectric.at(2).ownership_slot = 1;
  partitioned.dielectric.at(2).ownership_quadrature_order = 14;
  CHECK_THROWS(SurfacePostOperator(partitioned, ProblemType::ELECTROSTATIC, materials,
                                   h1_space, nd_space));
}

namespace
{
// The owned-sample cache cases (package P10d): a 4 x 4 x 2 tetrahedral unit box of one
// material (vacuum, or a dielectric for MS), a linear field projected exactly into ND order
// 2, and ownership entries on the top face z = 1 (OwnedEntry).
std::vector<config::MaterialData> BoxMaterial(double epsilon_r)
{
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r = epsilon_r;
  return {material};
}

struct OwnedSampleBox
{
  OwnershipFile file{two_groups};
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(4, 4, 2, mfem::Element::TETRAHEDRON);
  int top = TopAttribute(serial);
  Mesh mesh{std::make_unique<mfem::ParMesh>(Mpi::World(), serial)};
  mfem::H1_FECollection h1{2, 3};
  mfem::ND_FECollection nd{2, 3};
  FiniteElementSpace h1_space{mesh, &h1}, nd_space{mesh, &nd};
  config::PeriodicBoundaryData periodic;
  MaterialOperator materials;
  GridFunction field{nd_space, false};

  explicit OwnedSampleBox(double epsilon_r)
    : materials(BoxMaterial(epsilon_r), periodic, ProblemType::ELECTROSTATIC, mesh)
  {
    fem::DefaultIntegrationOrder::p_trial = 2;
    mfem::VectorFunctionCoefficient linear(3,
                                           [](const mfem::Vector &x, mfem::Vector &E)
                                           {
                                             E(0) = 1.0 + 2.0 * x(0) - 0.5 * x(1);
                                             E(1) = -1.0 + x(1) + 3.0 * x(2);
                                             E(2) = 2.0 - x(0) + 0.7 * x(2);
                                           });
    field.Real().ProjectCoefficient(linear);
  }
};

// An ownership entry of the box's top face: its own group, slot, edge distances, smoothing
// and (when given: {xmin, ymin, xmax, ymax}) region box.
config::InterfaceDielectricData OwnedEntry(const OwnedSampleBox &box,
                                           InterfaceDielectric type, int group, int slot,
                                           std::vector<double> distances, double smoothing,
                                           std::optional<std::array<double, 4>> region)
{
  config::InterfaceDielectricData data;
  data.attributes = {box.top};
  data.type = type;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  data.ownership_data_file = box.file.path;
  data.ownership_group = group;
  data.ownership_slot = slot;
  data.ownership_quadrature_order = 8;
  data.localize_edge_energy = true;
  data.save_local_edge_energy = false;
  data.edge_attributes = {box.top};
  data.edge_distances = std::move(distances);
  data.edge_distance_smoothing = smoothing;
  data.edge_frame_normal = std::array<double, 3>{0.0, 0.0, 1.0};
  if (region)
  {
    const auto &r = *region;
    data.region = config::InterfaceDielectricData::RegionData{
        std::array<double, 3>{r[0], r[1], -1.0}, std::array<double, 3>{r[2], r[3], 2.0}};
  }
  return data;
}

// TODAY'S ARITHMETIC, WRITTEN OUT (main a6df0bdd54, surfacepostoperator.cpp): the windows
// of EdgeDistanceOutsideWeight / EdgeDistanceWindowWeight, the window x coefficient of
// EdgeDistanceCoefficient, and GetLocalSurfaceIntegral at an ownership order.
double ReferenceOutsideWeight(double distance, double radius, double smoothing)
{
  if (!std::isfinite(radius))
  {
    return 0.0;
  }
  if (smoothing == 0.0)
  {
    return distance >= radius ? 1.0 : 0.0;
  }
  const double lower = radius * (1.0 - smoothing);
  const double upper = radius * (1.0 + smoothing);
  if (distance <= lower)
  {
    return 0.0;
  }
  if (distance >= upper)
  {
    return 1.0;
  }
  const double x = (distance - lower) / (upper - lower);
  return x * x * (3.0 - 2.0 * x);
}

// Main's compiled loops round every weight at a call boundary (the band of
// EdgeDistanceOutsideWeight is an out-of-line clone there): so does the reference.
[[gnu::noinline]] double ReferenceOutsideWeightAtCall(double distance, double radius,
                                                      double smoothing)
{
  return ReferenceOutsideWeight(distance, radius, smoothing);
}

[[gnu::noinline]] double ReferenceProductAtCall(double a, double b)
{
  return a * b;
}

double ReferenceWindowWeight(double distance, double distance_min, double distance_max,
                             double smoothing)
{
  return std::max(0.0, ReferenceOutsideWeightAtCall(distance, distance_min, smoothing) -
                           ReferenceOutsideWeightAtCall(distance, distance_max, smoothing));
}

class ReferenceWindowCoefficient : public mfem::Coefficient
{
private:
  mfem::Coefficient &coefficient;
  const EdgeDistanceTree &tree;
  const double distance_min, distance_max, smoothing;

public:
  ReferenceWindowCoefficient(mfem::Coefficient &coefficient, const EdgeDistanceTree &tree,
                             double distance_min, double distance_max, double smoothing)
    : coefficient(coefficient), tree(tree), distance_min(distance_min),
      distance_max(distance_max), smoothing(smoothing)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector point(T.GetSpaceDim());
    T.Transform(ip, point);
    const double distance = std::sqrt(tree.DistanceSquared(point));
    return ReferenceWindowWeight(distance, distance_min, distance_max, smoothing) *
           coefficient.Eval(T, ip);
  }
};

// GetLocalSurfaceIntegral at an ownership order: the rank-local integral.
double ReferenceSurfaceIntegral(OwnedSampleBox &box, mfem::Coefficient &f,
                                const mfem::Array<int> &attr_list, int order)
{
  auto &mesh = box.mesh.Get();
  const auto attr_marker = mesh::AttrToMarker(mesh.bdr_attributes.Max(), attr_list);
  const OwnershipQuadrature rules(order);
  double integral = 0.0;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr <= 0 || attr > attr_marker.Size() || !attr_marker[attr - 1])
    {
      continue;
    }
    auto *T = mesh.GetBdrElementTransformation(be);
    const auto &rule = rules.Get(box.h1_space.Get().GetBE(be)->GetGeomType());
    for (int q = 0; q < rule.GetNPoints(); q++)
    {
      const auto &point = rule.IntPoint(q);
      T->SetIntPoint(&point);
      integral += point.weight * T->Weight() * f.Eval(*T, point);
    }
  }
  return integral;
}
}  // namespace

TEST_CASE("Owned-sample cache keep rule", "[interfaceownership][Serial][Parallel]")
{
  // A point the entry does not own enters as w x 0.0 and w x (window x 0.0): it is kept
  // exactly when one of these terms is not +-0 (a non-finite weight or window).
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<double> planted = {0.0, -0.0, 0.25, 1.0, 1.0e300, inf, -inf, nan};
  for (const double weight : planted)
  {
    CHECK(SurfacePostOperator::KeepsOwnedInterfaceSample(false, weight, {}) ==
          !(weight * 0.0 == 0.0));
    for (const double window : planted)
    {
      const bool zero = weight * 0.0 == 0.0 && weight * (window * 0.0) == 0.0;
      CHECK(SurfacePostOperator::KeepsOwnedInterfaceSample(false, weight, {window}) ==
            !zero);
      CHECK(SurfacePostOperator::KeepsOwnedInterfaceSample(false, weight, {0.5, window}) ==
            !zero);
      CHECK(SurfacePostOperator::KeepsOwnedInterfaceSample(true, weight, {window}));
    }
  }
}

namespace
{
// Two groups of two slots (MAJOR-1 of the P10d review: the slots of one group carry
// DIFFERENT regions, edge distances and smoothing): group 1 of type_a with overlapping
// boxes, group 2 of type_b with disjoint boxes, or with no region in slot 1.
config::BoundaryPostData TwoGroupEntries(const OwnedSampleBox &box,
                                         InterfaceDielectric type_a,
                                         InterfaceDielectric type_b, bool region_b1 = true)
{
  using Box = std::array<double, 4>;
  config::BoundaryPostData post;
  post.dielectric.emplace(
      1, OwnedEntry(box, type_a, 1, 0, {0.1, 0.25}, 0.0, Box{0.1, 0.15, 0.8, 0.9}));
  post.dielectric.emplace(
      2, OwnedEntry(box, type_a, 1, 1, {0.15}, 0.3, Box{0.3, 0.0, 1.0, 0.6}));
  post.dielectric.emplace(
      3, OwnedEntry(box, type_b, 2, 0, {0.2}, 0.1, Box{0.0, 0.0, 0.45, 0.45}));
  post.dielectric.emplace(
      4,
      OwnedEntry(box, type_b, 2, 1, {0.1, 0.3}, 0.0,
                 region_b1 ? std::optional<Box>(Box{0.55, 0.55, 1.0, 1.0}) : std::nullopt));
  return post;
}
}  // namespace

TEST_CASE("Owned-sample cache edge term association",
          "[interfaceownership][Serial][Parallel]")
{
  // The cached edge-energy term is w x (window x f), today's association (the window times
  // the field inside EdgeDistanceCoefficient, then the weight): single terms on planted
  // values, so no accumulation can absorb a last-bit change; (w x window) x f differs on
  // many of them (the check can see a re-association).
  std::mt19937_64 random(20261202);
  std::uniform_real_distribution<double> unit(0.0, 1.0), exponent(-12.0, 4.0);
  int same = 0, reassociated_differs = 0;
  const int count = 100000;
  for (int i = 0; i < count; i++)
  {
    const double w = unit(random) * std::pow(10.0, exponent(random));
    const double window = unit(random), f = std::pow(10.0, exponent(random)) * unit(random);
    const double term = SurfacePostOperator::OwnedEdgeEnergyTerm(w, window, f);
    const double today = w * (window * f), other = (w * window) * f;
    same += std::memcmp(&term, &today, sizeof(double)) == 0;
    reassociated_differs += std::memcmp(&today, &other, sizeof(double)) != 0;
  }
  CHECK(same == count);
  CHECK(reassociated_differs > count / 10);
}

TEST_CASE("Owned-sample cache selection per entry",
          "[interfaceownership][Serial][Parallel]")
{
  // The cache of each entry keeps, in the walk's order, exactly the points its own slot and
  // its own region select, with today's weights, windows and nearest edge data.
  OwnedSampleBox box(1.0);
  SurfacePostOperator post(
      TwoGroupEntries(box, InterfaceDielectric::MA, InterfaceDielectric::SA),
      ProblemType::ELECTROSTATIC, box.materials, box.h1_space, box.nd_space);
  auto &mesh = box.mesh.Get();
  mfem::Vector point(3);
  std::size_t owned_total = 0;
  for (const auto &[idx, data] : post.eps_surfs)
  {
    const auto &samples = post.GetOwnedInterfaceSamples(idx);
    CHECK(&samples == &post.GetOwnedInterfaceSamples(idx));
    const auto attr_marker = mesh::AttrToMarker(mesh.bdr_attributes.Max(), data.attr_list);
    std::size_t k = 0;
    std::array<int, 4> bad{};  // position and owned flag, weight, nearest edge, windows
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      if (!attr_marker[mesh.GetBdrAttribute(be) - 1])
      {
        continue;
      }
      auto *T = mesh.GetBdrElementTransformation(be);
      const auto &rule =
          data.ownership_rule->Get(box.h1_space.Get().GetBE(be)->GetGeomType());
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
        const auto &ip = rule.IntPoint(q);
        T->SetIntPoint(&ip);
        T->Transform(ip, point);
        if (data.ownership->SelectSlot(point) != data.ownership_slot ||
            (data.region && !data.region->Contains(point)))
        {
          continue;  // every weight and window of this mesh is finite: kept = owned
        }
        const auto Same = [](double a, double b)
        { return std::memcmp(&a, &b, sizeof(double)) == 0; };
        const auto &tree = *data.edge_distance_tree;
        const auto nearest = tree.Nearest(point);
        const double distance = std::sqrt(tree.DistanceSquared(point));
        const std::size_t n = data.edge_distances.size();
        if (k >= samples.Count())
        {
          bad[0]++;
          continue;
        }
        bad[0] += !(samples.elements[k] == be && samples.points[k] == q &&
                    samples.rules[k] == &rule && samples.owned[k]);
        bad[1] += !Same(samples.weights[k], ip.weight * T->Weight());
        bad[2] +=
            !(samples.segments[k] == nearest.segment &&
              Same(samples.segment_distances[k], std::sqrt(nearest.distance_squared)) &&
              Same(samples.vertex_distances[k],
                   tree.DistanceAlongEdgeToNonregularVertex(point, nearest.segment)));
        for (std::size_t i = 0; i < n; i++)
        {
          // Bit for bit: every weight rounded at a call boundary, as in main's loops.
          const double radius = data.edge_distances[i], s = data.edge_distance_smoothing;
          const double *windows = samples.windows.data() + 2 * n * k + 2 * i;
          bad[3] +=
              !(Same(windows[0],
                     ReferenceWindowWeight(distance, radius, mfem::infinity(), s)) &&
                Same(windows[1], ReferenceWindowWeight(distance, radius, 2.0 * radius, s)));
        }
        k++;
      }
    }
    INFO("entry " << idx);
    CHECK(bad == std::array<int, 4>{});
    CHECK(k == samples.Count());
    owned_total += k;
  }
  Mpi::GlobalSum(1, &owned_total, Mpi::World());
  CHECK(owned_total > 0);
}

TEST_CASE("Owned-sample cache rule equals the per-call rule",
          "[interfaceownership][Serial][Parallel]")
{
  // E5 of the P10d note, A GUARD (one deterministic constructor; it cannot fail by the
  // change): the entry's rule, built once, equals the rule GetLocalSurfaceIntegral builds
  // per call, point for point and bit for bit.
  const OwnershipQuadrature once(8), per_call(8);
  for (const auto geometry : {mfem::Geometry::TRIANGLE, mfem::Geometry::SQUARE})
  {
    const auto &a = once.Get(geometry);
    const auto &b = per_call.Get(geometry);
    REQUIRE(a.GetNPoints() == b.GetNPoints());
    for (int q = 0; q < a.GetNPoints(); q++)
    {
      const double pa[4] = {a.IntPoint(q).x, a.IntPoint(q).y, a.IntPoint(q).z,
                            a.IntPoint(q).weight};
      const double pb[4] = {b.IntPoint(q).x, b.IntPoint(q).y, b.IntPoint(q).z,
                            b.IntPoint(q).weight};
      CHECK(std::memcmp(pa, pb, sizeof(pa)) == 0);
    }
  }
}

namespace
{
// TODAY'S LOCAL-EDGE LOOP, WRITTEN OUT (main a6df0bdd54, GetInterfaceLocalEdgeElectricField
// Energies): the five rank-local vectors (total, total polarized, inside / annulus, vertex,
// polarized), filtered by Includes, with the wrapped coefficients.
std::array<std::vector<double>, 5> ReferenceLocalEdge(OwnedSampleBox &box, const auto &data)
{
  auto &mesh = box.mesh.Get();
  const auto attr_marker = mesh::AttrToMarker(mesh.bdr_attributes.Max(), data.attr_list);
  const bool polarized = data.type != InterfaceDielectric::DEFAULT;
  using Component = InterfaceDielectricComponent;
  auto coefficient =
      polarized ? nullptr : data.GetCoefficient(box.field, nullptr, box.materials);
  auto normal_coefficient =
      polarized ? data.GetCoefficient(box.field, nullptr, box.materials, Component::NORMAL)
                : nullptr;
  auto tangential_coefficient =
      polarized
          ? data.GetCoefficient(box.field, nullptr, box.materials, Component::TANGENTIAL)
          : nullptr;
  const auto &tree = *data.edge_distance_tree;
  const std::size_t edge_count = tree.Size(), radius_count = data.edge_distances.size();
  std::array<std::vector<double>, 5> local = {
      std::vector<double>(edge_count, 0.0), std::vector<double>(2 * edge_count, 0.0),
      std::vector<double>(2 * radius_count * edge_count, 0.0),
      std::vector<double>(radius_count * edge_count, 0.0),
      std::vector<double>(4 * radius_count * edge_count, 0.0)};
  const double max_distance =
      2.0 * data.edge_distances.back() * (1.0 + data.edge_distance_smoothing);
  mfem::Vector point(mesh.SpaceDimension());
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (!attr_marker[mesh.GetBdrAttribute(be) - 1])
    {
      continue;
    }
    auto *T = mesh.GetBdrElementTransformation(be);
    const auto &ir = data.ownership_rule->Get(box.h1_space.Get().GetBE(be)->GetGeomType());
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      const auto &ip = ir.IntPoint(q);
      T->SetIntPoint(&ip);
      T->Transform(ip, point);
      if (!data.Includes(point))
      {
        continue;
      }
      const auto nearest = tree.Nearest(point);
      const double distance = std::sqrt(nearest.distance_squared);
      const double vertex_distance =
          tree.DistanceAlongEdgeToNonregularVertex(point, nearest.segment);
      const double integration_weight = ip.weight * T->Weight();
      const double normal_energy =
          polarized ? integration_weight * normal_coefficient->Eval(*T, ip) : 0.0;
      const double tangential_energy =
          polarized ? integration_weight * tangential_coefficient->Eval(*T, ip) : 0.0;
      const double energy = polarized ? normal_energy + tangential_energy
                                      : integration_weight * coefficient->Eval(*T, ip);
      local[0][nearest.segment] += energy;
      local[1][2 * nearest.segment] += normal_energy;
      local[1][2 * nearest.segment + 1] += tangential_energy;
      if (distance >= max_distance)
      {
        continue;
      }
      for (std::size_t radius = 0; radius < radius_count; radius++)
      {
        const std::size_t entry = radius * edge_count + nearest.segment;
        const double r = data.edge_distances[radius], s = data.edge_distance_smoothing;
        const double outside_weight = ReferenceOutsideWeightAtCall(distance, r, s);
        const double annulus_weight = ReferenceWindowWeight(distance, r, 2.0 * r, s);
        const double vertex_weight =
            1.0 - ReferenceOutsideWeightAtCall(vertex_distance, r, s);
        // Main's compiled loop rounds each product before adding it (no fused
        // multiply-add).
        const auto P = ReferenceProductAtCall;
        local[2][2 * entry] += P(1.0 - outside_weight, energy);
        local[2][2 * entry + 1] += P(annulus_weight, energy);
        local[3][entry] += P((1.0 - outside_weight) * vertex_weight, energy);
        local[4][4 * entry] += P(1.0 - outside_weight, normal_energy);
        local[4][4 * entry + 1] += P(annulus_weight, normal_energy);
        local[4][4 * entry + 2] += P(1.0 - outside_weight, tangential_energy);
        local[4][4 * entry + 3] += P(annulus_weight, tangential_energy);
      }
    }
  }
  for (auto &vector : local)
  {
    Mpi::GlobalSum(static_cast<int>(vector.size()), vector.data(), Mpi::World());
  }
  return local;
}
}  // namespace

TEST_CASE("Owned-sample cache energies bit for bit",
          "[interfaceownership][Serial][Parallel]")
{
  // (a1) + (a2) of the P10d note: the energy, the outside / annulus energies and every
  // local-edge vector of the cached walk equal today's filtered walk (written out above) to
  // the bit after the same global sums, on two groups whose slots differ in region, edge
  // distances and smoothing (0 and > 0); MA, SA, MS and a generic interface.
  const auto Same = [](double a, double b)
  { return std::memcmp(&a, &b, sizeof(double)) == 0; };
  using Type = InterfaceDielectric;
  struct Layout
  {
    double epsilon_r;
    Type a, b;
    bool region_b1;
  };
  for (const auto &layout : {Layout{1.0, Type::MA, Type::SA, true},
                             Layout{11.45, Type::MS, Type::DEFAULT, false}})
  {
    OwnedSampleBox box(layout.epsilon_r);
    SurfacePostOperator post(TwoGroupEntries(box, layout.a, layout.b, layout.region_b1),
                             ProblemType::ELECTROSTATIC, box.materials, box.h1_space,
                             box.nd_space);
    for (const auto &[idx, data] : post.eps_surfs)
    {
      auto f = data.GetCoefficient(box.field, nullptr, box.materials);
      double energy = ReferenceSurfaceIntegral(box, *f, data.attr_list, 8);
      Mpi::GlobalSum(1, &energy, Mpi::World());
      CHECK(energy > 0.0);
      CHECK(Same(post.GetInterfaceElectricFieldEnergy(idx, box.field, 0.0), energy));

      const std::size_t n = data.edge_distances.size();
      const double s = data.edge_distance_smoothing;
      std::vector<double> edge(2 * n);
      for (std::size_t i = 0; i < n; i++)
      {
        const double r = data.edge_distances[i];
        ReferenceWindowCoefficient outside(*f, *data.edge_distance_tree, r,
                                           mfem::infinity(), s);
        ReferenceWindowCoefficient annulus(*f, *data.edge_distance_tree, r, 2.0 * r, s);
        edge[2 * i] = ReferenceSurfaceIntegral(box, outside, data.attr_list, 8);
        edge[2 * i + 1] = ReferenceSurfaceIntegral(box, annulus, data.attr_list, 8);
      }
      Mpi::GlobalSum(static_cast<int>(edge.size()), edge.data(), Mpi::World());
      const auto edges = post.GetInterfaceEdgeElectricFieldEnergies(idx, box.field);
      REQUIRE(edges.size() == n);
      for (std::size_t i = 0; i < n; i++)
      {
        CHECK(Same(edges[i].energy_outside, edge[2 * i]));
        CHECK(Same(edges[i].energy_annulus, edge[2 * i + 1]));
      }
      // The product's own unchanged route for the outside energy at the last distance (the
      // coverage integral keeps the filtered walk: the same windows' code, the same file).
      CHECK(Same(edges.back().energy_outside,
                 post.GetInterfaceOuterElectricFieldEnergy(idx, box.field).energy_outside));
      const auto product =
          post.GetInterfaceLocalEdgeElectricFieldEnergies(idx, box.field, nullptr, false);
      const auto reference = ReferenceLocalEdge(box, data);
      const std::size_t edge_count = data.edge_distance_tree->Size();
      REQUIRE(product.size() == n * edge_count);
      bool same = true;
      for (std::size_t k = 0; k < product.size(); k++)
      {
        const auto &e = product[k];
        const std::size_t segment = k % edge_count, entry = k;
        same = same && Same(e.energy_total, reference[0][segment]) &&
               Same(e.energy_total_polarized[0], reference[1][2 * segment]) &&
               Same(e.energy_total_polarized[1], reference[1][2 * segment + 1]) &&
               Same(e.energy_inside, reference[2][2 * entry]) &&
               Same(e.energy_annulus, reference[2][2 * entry + 1]) &&
               Same(e.energy_vertex_inside, reference[3][entry]) &&
               Same(e.energy_inside_polarized[0], reference[4][4 * entry]) &&
               Same(e.energy_inside_polarized[1], reference[4][4 * entry + 2]) &&
               Same(e.energy_annulus_polarized[0], reference[4][4 * entry + 1]) &&
               Same(e.energy_annulus_polarized[1], reference[4][4 * entry + 3]);
      }
      CHECK(same);
    }
  }
}

TEST_CASE("Owned-sample cache energy and edge energies in one call",
          "[interfaceownership][Serial][Parallel]")
{
  // P10D-R8 (3): one field evaluation per kept point for both: the combined call equals the
  // two separate calls bit for bit, per source (two fields) and per output, on the
  // two-group layouts (a point one slot owns, the other's region and edge distances do not
  // take).
  const auto Same = [](double a, double b)
  { return std::memcmp(&a, &b, sizeof(double)) == 0; };
  using Type = InterfaceDielectric;
  for (const auto &[epsilon_r, a, b, region_b1] :
       {std::tuple{1.0, Type::MA, Type::SA, true},
        std::tuple{11.45, Type::MS, Type::DEFAULT, false}})
  {
    OwnedSampleBox box(epsilon_r);
    GridFunction second(box.nd_space, false);
    mfem::VectorFunctionCoefficient other(3,
                                          [](const mfem::Vector &x, mfem::Vector &E)
                                          {
                                            E(0) = -0.3 + x(1) - 1.5 * x(2);
                                            E(1) = 2.0 - 0.8 * x(0);
                                            E(2) = 0.5 + 1.2 * x(0) + x(1);
                                          });
    second.Real().ProjectCoefficient(other);
    SurfacePostOperator post(TwoGroupEntries(box, a, b, region_b1),
                             ProblemType::ELECTROSTATIC, box.materials, box.h1_space,
                             box.nd_space);
    for (const GridFunction *field : {&box.field, &second})
    {
      for (const auto &[idx, data] : post.eps_surfs)
      {
        const double energy = post.GetInterfaceElectricFieldEnergy(idx, *field, 0.0);
        const auto edges = post.GetInterfaceEdgeElectricFieldEnergies(idx, *field);
        const auto [combined_energy, combined_edges] =
            post.GetInterfaceElectricFieldEnergyAndEdgeEnergies(idx, *field, 0.0);
        INFO("entry " << idx);
        CHECK(energy > 0.0);
        CHECK(Same(combined_energy, energy));
        REQUIRE(combined_edges.size() == edges.size());
        for (std::size_t i = 0; i < edges.size(); i++)
        {
          CHECK(combined_edges[i].distance == edges[i].distance);
          CHECK(Same(combined_edges[i].energy_outside, edges[i].energy_outside));
          CHECK(Same(combined_edges[i].energy_annulus, edges[i].energy_annulus));
        }
      }
    }
  }
}

TEST_CASE("Response matrices' edge-window diagonals equal the loop's interface pass",
          "[interfaceownership][Serial][Parallel]")
{
  // ONE PASS (a run that makes the aggregated response matrix from trace sources): the
  // rows of surface-Q.csv and surface-Q-edge.csv come from the matrices' diagonal. Asking
  // for the edge windows' diagonal leaves every matrix bit for bit as it was; the diagonal
  // equals the loop's energy and edge energies per field within 1e-12 of the entry's
  // energy, on several types, entries, edge distances, smoothings and regions.
  const auto Same = [](const mfem::DenseMatrix &a, const mfem::DenseMatrix &b)
  {
    return a.Height() == b.Height() && a.Width() == b.Width() &&
           std::memcmp(a.Data(), b.Data(), sizeof(double) * a.Height() * a.Width()) == 0;
  };
  using Type = InterfaceDielectric;
  for (const auto &[epsilon_r, a, b, region_b1] :
       {std::tuple{1.0, Type::MA, Type::SA, true},
        std::tuple{11.45, Type::MS, Type::DEFAULT, false}})
  {
    OwnedSampleBox box(epsilon_r);
    GridFunction second(box.nd_space, false);
    mfem::VectorFunctionCoefficient other(3,
                                          [](const mfem::Vector &x, mfem::Vector &E)
                                          {
                                            E(0) = -0.3 + x(1) - 1.5 * x(2);
                                            E(1) = 2.0 - 0.8 * x(0);
                                            E(2) = 0.5 + 1.2 * x(0) + x(1);
                                          });
    second.Real().ProjectCoefficient(other);
    const auto entries = TwoGroupEntries(box, a, b, region_b1);
    SurfacePostOperator post(entries, ProblemType::ELECTROSTATIC, box.materials,
                             box.h1_space, box.nd_space);
    CHECK(post.CanFillInterfaceTablesFromResponseMatrices());
    const std::vector<const GridFunction *> fields = {&box.field, &second};
    const auto plain = post.GetInterfaceElectricFieldEnergyMatrices(fields, {});
    const auto with =
        post.GetInterfaceElectricFieldEnergyMatrices(fields, {}, 0, nullptr, true);
    REQUIRE(plain.size() == with.size());
    for (const auto &[idx, matrices] : with)
    {
      const auto &reference = plain.at(idx);
      REQUIRE(matrices.size() == reference.size());
      for (std::size_t k = 0; k < matrices.size(); k++)
      {
        INFO("entry " << idx << ", distance " << k);
        CHECK(Same(matrices[k].energy_total, reference[k].energy_total));
        CHECK(Same(matrices[k].energy_inside, reference[k].energy_inside));
        CHECK(Same(matrices[k].energy_total_normal, reference[k].energy_total_normal));
        CHECK(Same(matrices[k].energy_inside_normal, reference[k].energy_inside_normal));
        CHECK(Same(matrices[k].energy_total_tangential,
                   reference[k].energy_total_tangential));
        CHECK(Same(matrices[k].energy_inside_tangential,
                   reference[k].energy_inside_tangential));
        CHECK(reference[k].energy_outside_diagonal.empty());
        CHECK(reference[k].energy_annulus_diagonal.empty());
      }
      for (int i = 0; i < 2; i++)
      {
        const auto [energy, edges] =
            post.GetInterfaceElectricFieldEnergyAndEdgeEnergies(idx, *fields[i], 0.0);
        INFO("entry " << idx << ", field " << i);
        REQUIRE(energy > 0.0);
        CHECK(std::abs(matrices.front().energy_total(i, i) - energy) <= 1e-12 * energy);
        REQUIRE(edges.size() == matrices.size());
        for (std::size_t k = 0; k < edges.size(); k++)
        {
          CHECK(matrices[k].distance == edges[k].distance);
          CHECK(std::abs(matrices[k].energy_outside_diagonal[i] -
                         edges[k].energy_outside) <= 1e-12 * energy);
          CHECK(std::abs(matrices[k].energy_annulus_diagonal[i] -
                         edges[k].energy_annulus) <= 1e-12 * energy);
        }
      }
    }
    // An entry the loop alone serves keeps the loop's pass.
    auto saved = entries;
    saved.dielectric.at(3).save_local_edge_energy = true;
    CHECK_FALSE(SurfacePostOperator(saved, ProblemType::ELECTROSTATIC, box.materials,
                                    box.h1_space, box.nd_space)
                    .CanFillInterfaceTablesFromResponseMatrices());
  }
}
}  // namespace palace
