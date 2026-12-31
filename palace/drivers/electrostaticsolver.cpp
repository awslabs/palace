// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "electrostaticsolver.hpp"

#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "fem/errorindicator.hpp"
#include "fem/mesh.hpp"
#include "fem/shapederivativeform.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "models/laplaceoperator.hpp"
#include "models/postoperator.hpp"
#include "models/sensitivity.hpp"
#include "utils/communication.hpp"
#include "utils/enum_string.hpp"
#include "utils/iodata.hpp"
#include "utils/timer.hpp"

namespace palace
{

std::pair<ErrorIndicator, long long int>
ElectrostaticSolver::Solve(const std::vector<std::unique_ptr<Mesh>> &mesh) const
{
  // Construct the system matrix defining the linear operator. Dirichlet boundaries are
  // handled eliminating the rows and columns of the system matrix for the corresponding
  // dofs. The eliminated matrix is stored in order to construct the RHS vector for nonzero
  // prescribed BC values.
  BlockTimer bt0(Timer::CONSTRUCT);
  LaplaceOperator laplace_op(iodata, mesh);
  auto K = laplace_op.GetStiffnessMatrix();
  const auto &Grad = laplace_op.GetGradMatrix();
  SaveMetadata(laplace_op.GetH1Spaces());

  // Set up the linear solver.
  auto ksp = std::make_unique<KspSolver>(iodata, laplace_op.GetH1Spaces());
  ksp->SetOperators(*K, *K);

  // Terminal indices are the set of boundaries over which to compute the capacitance
  // matrix. Terminal boundaries are aliases for ports.
  PostOperator<ProblemType::ELECTROSTATIC> post_op(iodata, laplace_op);
  int n_step = static_cast<int>(laplace_op.GetSources().size());
  MFEM_VERIFY(n_step > 0, "No terminal boundaries specified for electrostatic simulation!");

  // Right-hand side term and solution vector storage.
  Vector RHS(Grad.Width()), E(Grad.Height());
  std::vector<Vector> V(n_step);

  // Initialize structures for storing and reducing the results of error estimation.
  auto estimator = std::make_unique<GradFluxErrorEstimator<Vector>>(
      laplace_op.GetMaterialOp(), laplace_op.GetNDSpace(), laplace_op.GetRTSpaces(),
      iodata.solver.linear.estimator_tol, iodata.solver.linear.estimator_max_it, 0,
      iodata.solver.linear.estimator_mg, iodata.boundaries.GetSheetAttributes());
  ErrorIndicator indicator;

  // Main loop over terminal boundaries.
  Mpi::Print("\nComputing electrostatic fields for {:d} terminal {}\n", n_step,
             (n_step > 1) ? "boundaries" : "boundary");
  int step = 0;
  auto t0 = Timer::Now();
  for (const auto &[idx, data] : laplace_op.GetSources())
  {
    Mpi::Print("\nIt {:d}/{:d}: Index = {:d} (elapsed time = {:.2e} s)\n", step + 1, n_step,
               idx, Timer::Duration(Timer::Now() - t0).count());

    // Form and solve the linear system for a prescribed nonzero voltage on the specified
    // terminal.
    Mpi::Print("\n");
    laplace_op.GetExcitationVector(idx, *K, V[step], RHS);
    ksp->Mult(RHS, V[step]);
    AddFailure("LinearSolve", {{"Terminal", idx}}, ksp->TakeFailure());

    // Start Post-processing.
    BlockTimer bt2(Timer::POSTPRO);
    Mpi::Print(" Sol. ||V|| = {:.6e} (||RHS|| = {:.6e})\n",
               linalg::Norml2(laplace_op.GetComm(), V[step]),
               linalg::Norml2(laplace_op.GetComm(), RHS));

    // Compute E = -∇V on the true dofs.
    E = 0.0;
    Grad.AddMult(V[step], E, -1.0);

    // Measurement and printing.
    auto total_domain_energy = post_op.MeasureAndPrintAll(step, V[step], E, idx);

    // Calculate and record the error indicators.
    Mpi::Print(" Updating solution error estimates\n");
    estimator->AddErrorIndicator(E, total_domain_energy, indicator);

    // Next terminal.
    step++;
  }

  // Postprocess the capacitance matrix from the computed field solutions.
  BlockTimer bt1(Timer::POSTPRO);
  SaveMetadata(*ksp);

  // The solver, its preconditioner, the error estimator and the operator are no longer
  // needed: release them, so that the sensitivities do not add to their memory.
  ksp.reset();
  estimator.reset();
  K.reset();
  const auto C = PostprocessTerminals(post_op, laplace_op.GetSources(), V);
  if (!iodata.sensitivity.empty())
  {
    PostprocessSensitivities(laplace_op, laplace_op.GetSources(), V, C);
  }
  post_op.MeasureFinalize(indicator);
  return {indicator, laplace_op.GlobalTrueVSize()};
}

mfem::DenseMatrix ElectrostaticSolver::PostprocessTerminals(
    PostOperator<ProblemType::ELECTROSTATIC> &post_op,
    const std::map<int, mfem::Array<int>> &terminal_sources,
    const std::vector<Vector> &V) const
{
  // Postprocess the Maxwell capacitance matrix. See p. 97 of the COMSOL AC/DC Module manual
  // for the associated formulas based on the electric field energy based on a unit voltage
  // excitation for each terminal. Alternatively, we could compute the resulting terminal
  // charges from the prescribed voltage to get C directly as:
  //         Q_i = ∫ ρ dV = ∫ ∇ ⋅ (ε E) dV = ∫ (ε E) ⋅ n dS
  // and C_ij = Q_i/V_j. The energy formulation avoids having to locally integrate E = -∇V.
  mfem::DenseMatrix C(V.size()), Cm(V.size());
  for (int i = 0; i < C.Height(); i++)
  {
    // Diagonal: Cᵢᵢ = 2 Uₑ(Vᵢ) / Vᵢ² = (Vᵢᵀ K Vᵢ) / Vᵢ² (with ∀i, Vᵢ = 1)
    auto &V_gf = post_op.GetVGridFunction().Real();
    auto &D_gf = post_op.GetDomainPostOp().D;
    V_gf.SetFromTrueDofs(V[i]);
    post_op.GetDomainPostOp().M_elec->Mult(V_gf, D_gf);
    C(i, i) = Cm(i, i) = linalg::Dot<Vector>(post_op.GetComm(), V_gf, D_gf);

    // Off-diagonals: Cᵢⱼ = Uₑ(Vᵢ + Vⱼ) / (Vᵢ Vⱼ) - 1/2 (Vᵢ/Vⱼ Cᵢᵢ + Vⱼ/Vᵢ Cⱼⱼ)
    //                    = (Vⱼᵀ K Vᵢ) / (Vᵢ Vⱼ)
    for (int j = i + 1; j < C.Width(); j++)
    {
      V_gf.SetFromTrueDofs(V[j]);
      C(i, j) = linalg::Dot<Vector>(post_op.GetComm(), V_gf, D_gf);
      Cm(i, j) = -C(i, j);
      Cm(i, i) -= Cm(i, j);
    }

    // Copy lower triangle from already computed upper triangle.
    for (int j = 0; j < i; j++)
    {
      C(i, j) = C(j, i);
      Cm(i, j) = Cm(j, i);
      Cm(i, i) -= Cm(i, j);
    }
  }
  mfem::DenseMatrix Cinv(C);
  Cinv.Invert();  // In-place, uses LAPACK (when available) and should be cheap

  // The participation-weighted capacitance matrices of the domain energy and interface
  // dielectric postprocessing: the bilinear forms of their energies over the terminal
  // excitations, normalized like C (collective).
  const auto Cp = post_op.MeasureParticipationCapacitances(V);

  // Only root writes to disk (every process has full matrices).
  if (!root)
  {
    return C;
  }
  using VT = Units::ValueType;

  // Write matrices over the terminals to a file: a column for each terminal j of each
  // matrix, with the header "<label>[i][j] <unit>".
  using LabeledMatrices = std::vector<std::pair<std::string, const mfem::DenseMatrix *>>;
  auto PrintMatrices = [&terminal_sources, this](const std::string &file,
                                                 const std::string &unit, double scale,
                                                 const LabeledMatrices &mats)
  {
    TableWithCSVFile output(post_dir / file);
    output.table.insert(Column("i", "i", 0, 0, 2, ""));
    for (const auto &[idx, data] : terminal_sources)
    {
      output.table["i"] << double(idx);
    }
    for (const auto &[label, mat] : mats)
    {
      int j = 0;
      for (const auto &[idx, data] : terminal_sources)
      {
        const auto key = fmt::format("{}i2{}", label, idx);
        output.table.insert(key, fmt::format("{}[i][{}] {}", label, idx, unit));
        auto &col = output.table[key];
        for (std::size_t i = 0; i < terminal_sources.size(); i++)
        {
          col << (*mat)(i, j) * scale;
        }
        j++;
      }
    }
    output.WriteFullTableTrunc();
  };
  const double F = iodata.units.Dimensionalize<VT::CAPACITANCE>(1.0);
  PrintMatrices("terminal-C.csv", "(F)", F, {{"C", &C}});
  PrintMatrices("terminal-Cinv.csv", "(1/F)", 1.0 / F, {{"C⁻¹", &Cinv}});
  PrintMatrices("terminal-Cm.csv", "(F)", F, {{"C_m", &Cm}});

  // The participation-weighted capacitance matrices, labeled "<name>[k]" by postprocessing
  // index k: for terminal voltages V, the energy of domain or surface k is ½ Vᵀ Cp_k V and
  // its participation ratio is (Vᵀ Cp_k V) / (Vᵀ C V).
  auto Labeled = [](const std::string &name, const std::map<int, mfem::DenseMatrix> &mats)
  {
    LabeledMatrices labeled;
    for (const auto &[k, mat] : mats)
    {
      labeled.emplace_back(fmt::format("{}[{}]", name, k), &mat);
    }
    return labeled;
  };
  if (!Cp.domain.empty())
  {
    PrintMatrices("domain-Cp.csv", "(F)", F, Labeled("Cp_elec", Cp.domain));
  }
  if (!Cp.surface.empty())
  {
    PrintMatrices("surface-Cp.csv", "(F)", F, Labeled("Cp_surf", Cp.surface));
  }

  // Also write out a file with terminal voltage excitations.
  {
    TableWithCSVFile terminal_V(post_dir / "terminal-V.csv");
    terminal_V.table.insert(Column("i", "i", 0, 0, 2, ""));
    terminal_V.table.insert("Vinc", "V_inc[i] (V)");
    for (const auto &[idx, data] : terminal_sources)
    {
      terminal_V.table["i"] << double(idx);
      terminal_V.table["Vinc"] << iodata.units.Dimensionalize<VT::VOLTAGE>(1.0);
    }
    terminal_V.WriteFullTableTrunc();
  }
  return C;
}

void ElectrostaticSolver::PostprocessSensitivities(
    const LaplaceOperator &laplace_op,
    const std::map<int, mfem::Array<int>> &terminal_sources, const std::vector<Vector> &V,
    const mfem::DenseMatrix &C) const
{
  // Each C_ij = V_jᵀ K V_i is stationary with respect to the free DOFs of the solutions, so
  // its derivatives are those of the form at fixed V_i and V_j, with no adjoint solve. With
  // respect to a relative change of the permittivity of a material, it is its share of the
  // form.
  const DesignVelocities velocities(design_velocities.get(), iodata, laplace_op.GetMesh());
  std::unique_ptr<NodalGradients> gradients;
  if (iodata.sensitivity.gradient)
  {
    gradients = std::make_unique<NodalGradients>(iodata, laplace_op.GetMesh());
  }
  Mpi::Print("\nComputing the sensitivities of the capacitance matrix\n");
  const auto comm = laplace_op.GetComm();
  const double F = iodata.units.Dimensionalize<Units::ValueType::CAPACITANCE>(1.0);
  const int n = C.Height();
  std::vector<int> terminals;
  for (const auto &[idx, data] : terminal_sources)
  {
    terminals.push_back(idx);
  }
  auto derivatives = nlohmann::json::object();
  if (velocities.Size() > 0 || gradients)
  {
    const auto dK = laplace_op.GetStiffnessShapeDerivative();
    std::vector<mfem::DenseMatrix> dC(velocities.Size(), mfem::DenseMatrix(n));
    Vector g;
    for (int i = 0; i < n; i++)
    {
      for (int j = i; j < n; j++)
      {
        dK->Mult(V[i], V[j], g);
        const auto d = velocities.Contract(g);
        for (std::size_t p = 0; p < d.size(); p++)
        {
          dC[p](i, j) = dC[p](j, i) = d[p];
        }
        if (gradients)
        {
          gradients->Add(
              {{"Quantity", "Capacitance"}, {"Terminals", {terminals[i], terminals[j]}}}, g,
              F);
        }
      }
    }
    for (std::size_t p = 0; p < dC.size(); p++)
    {
      derivatives[velocities.GetNames()[p]] = ToJson(dC[p], F);
    }
  }
  const auto &h1_fespace = laplace_op.GetH1Space();
  std::vector<Vector> u(n);
  for (int i = 0; i < n; i++)
  {
    u[i].SetSize(h1_fespace.GetVSize());
    u[i].UseDevice(true);
    h1_fespace.GetProlongationMatrix()->Mult(V[i], u[i]);
  }
  for (std::size_t m = 0; m < iodata.domains.materials.size(); m++)
  {
    const auto K_m = laplace_op.GetStiffness(iodata.domains.materials[m].attributes);
    derivatives[MaterialDerivativeName(m, "Permittivity")] =
        ToJson(GramMatrix(*K_m, u, comm), F);
  }
  const nlohmann::json sensitivities = {{"Capacitance",
                                         {{"Unit", "F"},
                                          {"Terminals", terminals},
                                          {"Value", ToJson(C, F)},
                                          {"Derivatives", std::move(derivatives)}}}};
  WriteSensitivities(sensitivities, post_dir, comm, gradients.get());
}

}  // namespace palace
