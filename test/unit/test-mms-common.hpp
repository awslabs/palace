// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_MMS_COMMON_HPP
#define PALACE_TEST_MMS_COMMON_HPP

// The part of the Method of Manufactured Solutions (MMS) tests that does not depend on the
// operator: the configuration and mesh setup, the error record and its report, and the
// exactness, convergence, and backend-agreement checks. Each harness
// (test-mms-{electrostatic,magnetostatic,driven}.cpp) supplies only its physics: the
// Palace operator, the manufactured right-hand side, and its error measures.

#include <cmath>
#include <cstdlib>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/mesh.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/units.hpp"

namespace palace::testing::mms
{

// The errors of one solve, in the L2 norm and in the order the harness documents: {V, E}
// for the electrostatic problem, {B} for the magnetostatic one, and {E, ∇×E} for the
// driven ones.
struct MmsError
{
  HYPRE_BigInt primary_dofs;
  std::vector<double> error;
};

struct ElementType
{
  const char *name;
  mfem::Element::Type type;
};
inline constexpr ElementType kHexahedron{"hexahedron", mfem::Element::HEXAHEDRON};
inline constexpr ElementType kTetrahedron{"tetrahedron", mfem::Element::TETRAHEDRON};

// One solve on the n × n × n mesh of the unit cube with the given elements.
using SolveOne =
    std::function<MmsError(int n, int order, mfem::Element::Type type, double linear_tol)>;

// The expected convergence rate of each error measure is order + offset; a measure without
// an offset is reported but not asserted.
using RateOffsets = std::vector<std::optional<int>>;

inline const std::vector<int> kOrders = {1, 2, 3};
inline constexpr double kExactnessTol = 1.0e-10;
inline constexpr double kRateTol = 0.3;
inline constexpr double kBackendAgreementTol = 1.0e-10;

// Configuration common to every MMS problem: nondimensional units with unit characteristic
// length, so that the manufactured data needs no scaling, and a single material on domain
// attribute 1, whose properties the caller sets.
inline IoData MakeIoData(ProblemType type, int order, double linear_tol)
{
  IoData iodata(Units(1.0, 1.0));
  iodata.model.Lc = 1.0;
  iodata.problem.type = type;
  iodata.domains.materials.emplace_back().attributes = {1};
  iodata.solver.order = order;
  iodata.solver.linear.tol = linear_tol;
  return iodata;
}

// Make every boundary attribute of the mesh PEC, except the one given (if any), which the
// caller assigns another boundary condition.
inline void SetPecBoundaries(IoData &iodata, const mfem::Mesh &serial_mesh,
                             int other_attribute = 0)
{
  for (const int attr : serial_mesh.bdr_attributes)
  {
    if (attr != other_attribute)
    {
      iodata.boundaries.pec.attributes.push_back(attr);
    }
  }
}

// Finish the configuration as the driver does and partition the mesh.
inline std::vector<std::unique_ptr<Mesh>>
FinalizeAndDistribute(IoData &iodata, std::unique_ptr<mfem::Mesh> &serial_mesh)
{
  iodata.NondimensionalizeInputs(serial_mesh);
  iodata.CheckConfiguration();
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(
      std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh)));
  return mesh;
}

// MakeCartesian3D splits each hexahedron into six tetrahedra, so h = 1/n is the same cube
// edge length for both element types.
inline std::unique_ptr<mfem::Mesh> MakeUnitCubeMesh(int n, mfem::Element::Type type)
{
  return std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(n, n, n, type, 1.0, 1.0, 1.0));
}

// Apply the essential boundary conditions to a manufactured right-hand side and solve.
// X holds the Dirichlet lift (zero for homogeneous data) on entry and the solution on exit.
// With multigrid the stiffness matrix is a MultigridOperator whose finest level holds the
// eliminated ParOperator, the same unwrapping as the production GetExcitationVector
// methods. EliminateRHS folds -K_ib X_b into RHS and pins the essential dofs.
//
// KspSolver::Mult only warns when the Krylov solve stops at max_it, so convergence is
// required here: otherwise an unconverged solution would surface as a misleading
// discretization error (or silently skew a convergence rate).
inline void SolveEliminated(KspSolver &ksp, const Operator &K, Vector &X, Vector &RHS)
{
  const auto *mg_K = dynamic_cast<const MultigridOperator *>(&K);
  const auto *PtAP_K = mg_K ? dynamic_cast<const ParOperator *>(&mg_K->GetFinestOperator())
                            : dynamic_cast<const ParOperator *>(&K);
  REQUIRE(PtAP_K);
  PtAP_K->EliminateRHS(X, RHS);

  ksp.Mult(RHS, X);
  REQUIRE(ksp.GetConverged());
}

// Observed order of convergence between two refinement levels, assuming e ~ C h^rate.
inline double ConvergenceRate(double h0, double e0, double h1, double e1)
{
  return std::log(e0 / e1) / std::log(h0 / h1);
}

// Print one CSV row of convergence data when PALACE_MMS_REPORT is set, for the
// documentation figures (docs/generate_mms_data.jl). The error measures are the last
// columns.
inline void ReportMmsData(const std::string &dataset, const std::string &solution,
                          const std::string &element, int order,
                          const std::string &resolution_kind, int resolution, double h,
                          const MmsError &error)
{
  if (std::getenv("PALACE_MMS_REPORT"))
  {
    std::string errors;
    for (const double e : error.error)
    {
      errors += fmt::format(",{:.17g}", e);
    }
    Mpi::Print("MMS_DATA,{},{},{},{},{},{},{:.17g},{}{}\n", dataset, solution, element,
               order, resolution_kind, resolution, h, error.primary_dofs, errors);
  }
}

// A polynomial exactness check on one mesh: the lowest order whose space reproduces the
// manufactured polynomial on these elements, so that a mismatch at that order is not
// hidden by spare polynomial degree.
struct ExactnessMesh
{
  ElementType element;
  int order, n;
};

// Polynomial exactness: every error measure is at the level of the linear solver
// tolerance.
inline void CheckExactness(const SolveOne &solve, const std::string &dataset,
                           const std::vector<ExactnessMesh> &meshes)
{
  for (const auto &[element, order, n] : meshes)
  {
    DYNAMIC_SECTION(element.name)
    {
      const auto error = solve(n, order, element.type, /*linear_tol=*/1.0e-13);
      ReportMmsData(dataset, "polynomial", element.name, order, "N", n, 1.0 / n, error);
      for (const double e : error.error)
      {
        CAPTURE(e);
        CHECK(e < kExactnessTol);
      }
    }
  }
}

// Every consecutive pair of refinement levels must reduce each asserted error measure at
// its expected rate.
inline void CheckRates(const std::vector<double> &h, const std::vector<MmsError> &error,
                       int order, const RateOffsets &rate_offsets, double tol = kRateTol)
{
  for (std::size_t i = 0; i + 1 < h.size(); i++)
  {
    REQUIRE(error[i].error.size() == rate_offsets.size());
    for (std::size_t m = 0; m < rate_offsets.size(); m++)
    {
      if (!rate_offsets[m])
      {
        continue;
      }
      const double e0 = error[i].error[m], e1 = error[i + 1].error[m];
      const double rate = ConvergenceRate(h[i], e0, h[i + 1], e1);
      CAPTURE(m, h[i], h[i + 1], e0, e1, rate);
      CHECK(e1 < e0);
      CHECK_THAT(rate, Catch::Matchers::WithinAbs(
                           static_cast<double>(order + *rate_offsets[m]), tol));
    }
  }
}

// Convergence sweep over the element types, the orders, and the resolutions of each order.
inline void CheckConvergence(const SolveOne &solve, const std::string &dataset,
                             const std::string &solution,
                             const std::vector<ElementType> &elements,
                             const std::function<std::vector<int>(int)> &resolutions,
                             const RateOffsets &rate_offsets)
{
  for (const auto &element : elements)
  {
    for (const int order : kOrders)
    {
      DYNAMIC_SECTION(element.name << ", order " << order)
      {
        std::vector<double> h;
        std::vector<MmsError> error;
        for (const int n : resolutions(order))
        {
          h.push_back(1.0 / n);
          error.push_back(solve(n, order, element.type, /*linear_tol=*/1.0e-9));
          ReportMmsData(dataset, solution, element.name, order, "N", n, h.back(),
                        error.back());
        }
        CheckRates(h, error, order, rate_offsets);
      }
    }
  }
}

// Solve the same problem with two backends' data (for example Enzyme-generated and
// hand-derived): the errors must agree. Unlike a pointwise comparison, this exercises the
// callbacks at every quadrature point of the right-hand side and error integrals. The
// callers use a smooth, non-polynomial case, which keeps the errors far above round-off
// (so their relative difference is meaningful) and the Enzyme derivatives from being
// trivially exact.
inline void CheckAgreement(const std::function<MmsError(double linear_tol)> &candidate,
                           const std::function<MmsError(double linear_tol)> &reference)
{
  constexpr double linear_tol = 1.0e-13;
  const auto candidate_error = candidate(linear_tol);
  const auto reference_error = reference(linear_tol);
  REQUIRE(candidate_error.primary_dofs == reference_error.primary_dofs);
  REQUIRE(candidate_error.error.size() == reference_error.error.size());
  for (std::size_t m = 0; m < reference_error.error.size(); m++)
  {
    const double c = candidate_error.error[m], r = reference_error.error[m];
    const double disagreement = std::abs(c - r) / r;
    CAPTURE(m, c, r, disagreement);
    CHECK(disagreement < kBackendAgreementTol);
  }
}

}  // namespace palace::testing::mms

#endif  // PALACE_TEST_MMS_COMMON_HPP
