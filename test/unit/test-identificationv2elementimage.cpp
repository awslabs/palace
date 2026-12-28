// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2maxwellrun.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"

namespace palace
{

using namespace identv2;

namespace
{

// A unit cube of six tetrahedra scaled to h, turned by a rotation that keeps no face
// aligned with an axis and moved to p0: the tiny boundary triangles far from the origin of
// an adaptive level's mesh (the census ladder's level 10: scale 1.48e-5, a sample 2.0e-16
// off its element's plane, MFEM's flag Unknown).
mfem::Mesh TiltedTinyCube(double h, const std::array<double, 3> &p0)
{
  auto mesh = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON, h, h, h);
  const double a = 0.7,
               k[3] = {1.0 / std::sqrt(14.0), 2.0 / std::sqrt(14.0), 3.0 / std::sqrt(14.0)};
  const double c = std::cos(a), s = std::sin(a);
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    double *x = mesh.GetVertex(v);
    const double y[3] = {x[0], x[1], x[2]};
    const double kx = k[0] * y[0] + k[1] * y[1] + k[2] * y[2];
    const double cr[3] = {k[1] * y[2] - k[2] * y[1], k[2] * y[0] - k[0] * y[2],
                          k[0] * y[1] - k[1] * y[0]};
    for (int d = 0; d < 3; d++)  // Rodrigues' rotation about k by a
    {
      x[d] = p0[d] + c * y[d] + s * cr[d] + (1.0 - c) * kx * k[d];
    }
  }
  return mesh;
}

// The two counts of this rank together (the case reads each kind where it knows it).
std::int64_t CountedOnRank()
{
  return SamplesOutsideByDesignOnRank() + SamplesUnconvergedOnRank();
}

// MFEM's flag for x on boundary element be, with InterfaceDensityAt's own settings.
int InverseFlag(mfem::ParMesh &mesh, int be, const Point3 &x)
{
  mfem::ElementTransformation &T = *mesh.GetBdrElementTransformation(be);
  mfem::InverseElementTransformation inverse(&T);
  inverse.SetSolverType(mfem::InverseElementTransformation::Newton);
  inverse.SetInitialGuessType(mfem::InverseElementTransformation::Center);
  mfem::Vector point(const_cast<double *>(x.data()), 3);
  mfem::IntegrationPoint ip;
  return inverse.Transform(point, ip);
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE IMAGE DECIDES (E-21): a tiny element far from the "
          "origin whose inverse map does not converge; a sample beyond the bar stops",
          "[identificationv2][Serial]")
{
  auto serial = TiltedTinyCube(1.5e-5, {0.011, 0.017, 0.023});
  mfem::ParMesh pmesh(MPI_COMM_SELF, serial);
  mfem::ConstantCoefficient density(2.0);
  const double weight = electromagnetics::TimeAverageWeight(false);
  nlohmann::json reset;
  NoteSamplesAcceptedByImage(MPI_COMM_SELF, reset);  // other cases' direct calls
  REQUIRE(CountedOnRank() == 0);
  std::int64_t expected = 0, unknown = 0, stops = 0;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    auto *T = pmesh.GetBdrElementTransformation(be);
    const auto &centre = mfem::Geometries.GetCenter(T->GetGeometryType());
    mfem::Vector c(3);
    T->Transform(centre, c);
    T->SetIntPoint(&centre);
    const mfem::DenseMatrix &J = T->Jacobian();
    double n[3] = {J(1, 0) * J(2, 1) - J(2, 0) * J(1, 1),
                   J(2, 0) * J(0, 1) - J(0, 0) * J(2, 1),
                   J(0, 0) * J(1, 1) - J(1, 0) * J(0, 1)};
    const double norm = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    const double scale = std::sqrt(std::abs(T->Weight()));
    CHECK(std::abs(scale - 1.5e-5) < 1.0e-6);  // the run's scale
    const double bar =
        1.0e-10 * scale + 64.0 * std::numeric_limits<double>::epsilon() * c.Normlinf();
    // The run's sample (about 2e-16 off, its image exact to rounding), one at half the bar
    // (accepted, whatever the flag) and one at four bars (the stop, not counted).
    for (const double d : {2.0e-16 * std::sqrt(3.0), 0.5 * bar, 4.0 * bar})
    {
      Point3 x{c(0) + d * n[0] / norm, c(1) + d * n[1] / norm, c(2) + d * n[2] / norm};
      const int flag = InverseFlag(pmesh, be, x);
      const std::int64_t before = CountedOnRank();
      if (d > bar)
      {
        CHECK_THROWS_AS(InterfaceDensityAt(density, pmesh, 1, be, x), std::runtime_error);
        CHECK(CountedOnRank() == before);
        stops++;
        continue;
      }
      CHECK(InterfaceDensityAt(density, pmesh, 1, be, x) == 2.0 * weight);
      const bool counted = (flag != mfem::InverseElementTransformation::Inside);
      CHECK(CountedOnRank() == before + (counted ? 1 : 0));
      expected += counted ? 1 : 0;
      unknown += (flag == mfem::InverseElementTransformation::Unknown) ? 1 : 0;
    }
  }
  CHECK(stops == pmesh.GetNBE());
  REQUIRE(unknown >= 1);  // the fixture meets MFEM's not-converged flag
  nlohmann::json metadata;
  CHECK(SamplesUnconvergedOnRank() == unknown);  // the kind E-21 was made for
  const auto sums = NoteSamplesAcceptedByImage(MPI_COMM_SELF, metadata);
  CHECK(sums.unconverged == double(unknown));
  CHECK(sums.outside_by_design == double(expected - unknown));
  CHECK(metadata.at("SamplesUnconvergedAcceptedByImage").get<double>() == double(unknown));
  CHECK(metadata.at("SamplesOutsideElementByDesign").get<double>() ==
        double(expected - unknown));
  CHECK(CountedOnRank() == 0);  // THE RESET
}

TEST_CASE(
    "IdentificationV2 serving THE IMAGE DECIDES (E-21): on an element of unit scale "
    "the flag Inside is not counted, the flag Outside (a point of the plane beyond an "
    "edge) is accepted and counted",
    "[identificationv2][Serial]")
{
  auto serial = TiltedTinyCube(1.0, {0.0, 0.0, 0.0});
  mfem::ParMesh pmesh(MPI_COMM_SELF, serial);
  mfem::ConstantCoefficient density(2.0);
  const double weight = electromagnetics::TimeAverageWeight(false);
  nlohmann::json reset;
  NoteSamplesAcceptedByImage(MPI_COMM_SELF, reset);  // other cases' direct calls
  std::int64_t inside = 0, outside = 0;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    auto *T = pmesh.GetBdrElementTransformation(be);
    for (const auto &[r, s] : {std::pair{1.0 / 3.0, 1.0 / 3.0}, std::pair{1.2, 0.3}})
    {
      mfem::IntegrationPoint p;
      p.Set2(r, s);
      mfem::Vector y(3);
      T->Transform(p, y);
      const Point3 x{y(0), y(1), y(2)};
      const int flag = InverseFlag(pmesh, be, x);
      const std::int64_t before = CountedOnRank();
      CHECK(InterfaceDensityAt(density, pmesh, 1, be, x) == 2.0 * weight);
      const bool counted = (flag != mfem::InverseElementTransformation::Inside);
      CHECK(CountedOnRank() == before + (counted ? 1 : 0));
      inside += (flag == mfem::InverseElementTransformation::Inside) ? 1 : 0;
      outside += (flag == mfem::InverseElementTransformation::Outside) ? 1 : 0;
    }
  }
  CHECK(inside == pmesh.GetNBE());                   // every centre
  CHECK(outside == pmesh.GetNBE());                  // every point beyond an edge
  CHECK(SamplesOutsideByDesignOnRank() == outside);  // Outside: by design
  CHECK(SamplesUnconvergedOnRank() == 0);
}

TEST_CASE(
    "IdentificationV2 serving THE IMAGE DECIDES (E-21c): a Maxwell run's count is the "
    "sum over its batches; a batch without the count adds nothing",
    "[identificationv2][Serial]")
{
  // Two batches (a driven run serves one field a batch) of 2 and 3 samples accepted by
  // their image, then one of an older record form (no count): the record holds 5.
  const auto Batch = [](const nlohmann::json *count)
  {
    MaxwellServing served;
    served.metadata["Fields"] = nlohmann::json::array();
    served.metadata["Words"] = "words";
    served.metadata["MaLibraryConvergenceBar"] = 0.1;
    if (count)
    {
      served.metadata["SamplesUnconvergedAcceptedByImage"] = *count;
      served.metadata["SamplesOutsideElementByDesign"] = 10.0 * count->get<double>();
    }
    return served;
  };
  MaxwellRunRecord record;
  const nlohmann::json two = 2.0, three = 3.0;
  AddMaxwellBatch(record, Batch(&two), {});
  CHECK(record.metadata.at("SamplesUnconvergedAcceptedByImage").get<double>() == 2.0);
  CHECK(record.metadata.at("SamplesOutsideElementByDesign").get<double>() == 10.0 * 2.0);
  AddMaxwellBatch(record, Batch(&three), {});
  CHECK(record.metadata.at("SamplesUnconvergedAcceptedByImage").get<double>() == 5.0);
  CHECK(record.metadata.at("SamplesOutsideElementByDesign").get<double>() == 10.0 * 5.0);
  CHECK_NOTHROW(AddMaxwellBatch(record, Batch(nullptr), {}));
  CHECK(record.metadata.at("SamplesUnconvergedAcceptedByImage").get<double>() == 5.0);
  CHECK(record.metadata.at("SamplesOutsideElementByDesign").get<double>() == 10.0 * 5.0);
  CHECK(record.metadata.at("Records").get<std::size_t>() == 0);
}

TEST_CASE("IdentificationV2 serving THE IMAGE DECIDES: the count is summed over the ranks "
          "and reset on each",
          "[identificationv2][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  nlohmann::json reset;
  NoteSamplesAcceptedByImage(comm, reset);  // other cases' direct calls
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  for (int i = 0; i <= rank; i++)
  {
    CountSampleAcceptedByImage(mfem::InverseElementTransformation::Unknown);  // r + 1
    CountSampleAcceptedByImage(mfem::InverseElementTransformation::Outside);
    CountSampleAcceptedByImage(mfem::InverseElementTransformation::Outside);  // 2 (r + 1)
  }
  CHECK(SamplesUnconvergedOnRank() == rank + 1);
  CHECK(SamplesOutsideByDesignOnRank() == 2 * (rank + 1));
  CHECK_THROWS_AS(CountSampleAcceptedByImage(mfem::InverseElementTransformation::Inside),
                  std::logic_error);  // Inside is counted in neither
  nlohmann::json metadata;
  const auto sums = NoteSamplesAcceptedByImage(comm, metadata);
  CHECK(sums.unconverged == 0.5 * size * (size + 1));
  CHECK(sums.outside_by_design == 1.0 * size * (size + 1));
  CHECK(metadata.at("SamplesUnconvergedAcceptedByImage").get<double>() == sums.unconverged);
  CHECK(metadata.at("SamplesOutsideElementByDesign").get<double>() ==
        sums.outside_by_design);
  CHECK(CountedOnRank() == 0);
  const auto again = NoteSamplesAcceptedByImage(comm, metadata);  // nothing carried over
  CHECK(again.unconverged == 0.0);
  CHECK(again.outside_by_design == 0.0);
}

TEST_CASE(
    "IdentificationV2 serving THE IMAGE DECIDES: the counts put back to what a reader "
    "found (the key's pass of the stored models placed by the solved field)",
    "[identificationv2][Serial]")
{
  nlohmann::json reset;
  NoteSamplesAcceptedByImage(MPI_COMM_SELF, reset);  // other cases' direct calls
  CountSampleAcceptedByImage(mfem::InverseElementTransformation::Outside);
  CountSampleAcceptedByImage(mfem::InverseElementTransformation::Unknown);
  const std::int64_t outside = SamplesOutsideByDesignOnRank(),
                     unconverged = SamplesUnconvergedOnRank();
  REQUIRE((outside == 1 && unconverged == 1));
  for (int i = 0; i < 5; i++)  // the pass's own samples
  {
    CountSampleAcceptedByImage(mfem::InverseElementTransformation::Outside);
  }
  CountSampleAcceptedByImage(mfem::InverseElementTransformation::Unknown);
  RestoreSamplesAcceptedByImage(outside, unconverged);
  CHECK((SamplesOutsideByDesignOnRank() == 1 && SamplesUnconvergedOnRank() == 1));
  const auto sums = NoteSamplesAcceptedByImage(MPI_COMM_SELF, reset);
  CHECK((sums.outside_by_design == 1.0 && sums.unconverged == 1.0));
}

}  // namespace palace
