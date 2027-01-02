// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "drivensolver.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <optional>
#include <Eigen/Dense>
#include <fmt/core.h>
#include <fmt/ranges.h>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "drivers/fluxerrorestimator.hpp"
#include "fem/errorindicator.hpp"
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/floquetcorrection.hpp"
#include "linalg/initialguess.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/floquetportoperator.hpp"
#include "models/identificationv2maxwellrun.hpp"
#include "models/lumpedportoperator.hpp"
#include "models/planewaveoperator.hpp"
#include "models/portexcitations.hpp"
#include "models/postoperator.hpp"
#include "models/romoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/surfacecurrentoperator.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "models/waveportoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/prettyprint.hpp"
#include "utils/timer.hpp"

namespace palace
{

using namespace std::complex_literals;

internal::DrivenSystemOperator internal::BuildDrivenSystemOperator(
    SpaceOperator &space_op, double omega, const ComplexOperator &P,
    std::unique_ptr<ComplexOperator> &K, std::unique_ptr<ComplexOperator> &C,
    std::unique_ptr<ComplexOperator> &M, const ComplexOperator *response_mass,
    const ComplexOperator *response_stiffness)
{
  MFEM_VERIFY(!response_stiffness || response_mass,
              "A response-corrected driven stiffness requires a response mass!");
  DrivenSystemOperator system_op;
  system_op.A = space_op.GetSystemOperator(omega, P);
  if (!system_op.A)
  {
    // The fixed system matrices are only needed when the system cannot be applied through
    // the preconditioner, so assemble them on first use.
    system_op.assembled = true;
    if (!K)
    {
      K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
      C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
      M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    }
    system_op.A2 = space_op.GetExtraSystemOperator(omega, Operator::DIAG_ZERO);
    system_op.A = space_op.GetSystemMatrix(1.0 + 0.0i, 1i * omega, -omega * omega + 0.0i,
                                           K.get(), C.get(), M.get(), system_op.A2.get());
  }
  // The response terms are added to whichever system operator A is (applied through the
  // finest level of P, or assembled), so the corrected solve sees the same system.
  if (response_mass)
  {
    system_op.corrected = std::make_unique<SumComplexOperator>(*system_op.A);
    system_op.corrected->AddOperator(*response_mass, -omega * omega + 0.0i);
    if (response_stiffness)
    {
      system_op.corrected->AddOperator(*response_stiffness, 1.0 + 0.0i);
    }
  }
  return system_op;
}

PreflightCensusOutcome DrivenSolver::PreflightResolutionCensus(
    std::vector<std::unique_ptr<Mesh>> &mesh, bool fail_closed,
    const std::shared_ptr<const SurfaceResponseGeometry> &identified) const
{
  PrepareCensusFirstLevelMesh(mesh, identified, response_geometry);
  return PreflightMaxwellResolutionCensus(mesh, &response_geometry, fail_closed);
}

std::pair<ErrorIndicator, long long int>
DrivenSolver::Solve(const std::vector<std::unique_ptr<Mesh>> &mesh) const
{
  // Set up the spatial discretization and frequency sweep.
  BlockTimer bt0(Timer::CONSTRUCT);
  SpaceOperator space_op(iodata, mesh);
  const auto &port_excitations = space_op.GetPortExcitations();
  SaveMetadata(port_excitations);

  const auto &omega_sample = iodata.solver.driven.sample_f;

  bool adaptive = (iodata.solver.driven.adaptive_tol > 0.0);
  if (adaptive && omega_sample.size() <= iodata.solver.driven.prom_indices.size() &&
      !iodata.solver.driven.adaptive_circuit_synthesis)
  {
    Mpi::Warning("Adaptive frequency sweep requires > {} total frequency samples!\n"
                 "Reverting to uniform sweep!\n",
                 iodata.solver.driven.prom_indices.size());
    adaptive = false;
    if (iodata.solver.driven.adaptive_save_basis)
    {
      Mpi::Warning("\"AdaptiveSaveBasis\" has no effect with the uniform sweep!\n");
    }
  }
  SaveMetadata(space_op.GetNDSpaces());
  Mpi::Print("\nComputing {}frequency response for:\n{}", adaptive ? "adaptive fast " : "",
             port_excitations.FmtLog());

  std::size_t restart = iodata.solver.driven.restart;
  if (restart != 1)
  {
    std::size_t max_iter = omega_sample.size() * space_op.GetPortExcitations().Size();
    MFEM_VERIFY(
        restart - 1 < max_iter,
        fmt::format("\"Restart\" ({}) is greater than the number of total samples ({})!",
                    restart, max_iter));

    Mpi::Print("\nRestarting from solve {}", iodata.solver.driven.restart);
  }

  // Main frequency sweep loop.
  return {adaptive ? SweepAdaptive(space_op) : SweepUniform(space_op),
          space_op.GlobalTrueVSize()};
}

bool DrivenSolver::AddMarkedElements(Mesh &mesh, mfem::Array<int> &marked_elements) const
{
  if (iodata.domains.plane_wave.empty())
  {
    return false;
  }
  PlaneWaveOperator plane_wave_op(iodata.domains.plane_wave, iodata.units, mesh.Get(),
                                  false);
  return plane_wave_op.AddLayerToMarkedElements(mesh, marked_elements);
}

void DrivenSolver::AddRowFailures(const SpaceOperator &space_op,
                                  const FloquetCorrSolver<ComplexVector> *floquet_corr,
                                  int excitation_idx, double omega,
                                  const std::array<double, 2> &linear_failure) const
{
  const double freq = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) /
                      (2 * std::numbers::pi);
  const nlohmann::json output = {{"Excitation", excitation_idx}, {"FrequencyGHz", freq}};
  AddFailure("LinearSolve", output, linear_failure);
  if (floquet_corr)
  {
    AddFailure("FloquetCorrection", output, floquet_corr->TakeFailure());
  }
  if (excitation_idx == space_op.GetPortExcitations().begin()->first)
  {
    // The wave port modes do not depend on the excitation.
    AddFailure(space_op.GetWavePortOp(), {{"FrequencyGHz", freq}});
  }
}

ErrorIndicator DrivenSolver::SweepUniform(SpaceOperator &space_op) const
{
  const auto &port_excitations = space_op.GetPortExcitations();
  const auto &omega_sample = iodata.solver.driven.sample_f;

  // Initialize postprocessing for measurement and printers.
  // Initialize write directory with default path; will be changed for multi-excitations.
  PostOperator<ProblemType::DRIVEN> post_op(iodata, space_op, &response_geometry,
                                            &surface_post_geometry,
                                            &impedance_candidate_geometry);
  post_op.SetSurfaceParticipationTable(surface_participation.get());

  // The fixed system matrices are only needed when the system cannot be applied through
  // the preconditioner (see SpaceOperator::GetSystemOperator), so assemble them on first
  // use. PEC boundaries are handled simply by setting diagonal entries of the system matrix
  // for the corresponding dofs. Because the Dirichlet BC is always homogeneous, no special
  // elimination is required on the RHS.
  std::unique_ptr<ComplexOperator> K, C, M;
  SurfaceResponseOperator *response_correction = post_op.GetSurfaceResponseOperator();
  // IDENTIFICATION v2's ROUTE (lane idv2-wire-mx, MX5b; contract 5): the route the seam
  // held; the operator's record saved and the operator dropped (the solves and outputs are
  // the raw run's); each post-processed field served alone after its outputs (QM5 (A)).
  const auto v2_route = TakeMaxwellServingRoute(response_correction);
  // The driven points' key without the route (a backstop of the load check): every rank,
  // before any solve.
  MFEM_VERIFY(v2_route || !iodata.solver.surface_response_correction ||
                  iodata.solver.surface_response_correction->corrected_frequencies.empty(),
              "Response-correction \"CorrectedFrequencies\" is read on identification v2's "
              "route alone: this run has no such route!");
  identv2::MaxwellRunRecord v2_record;
  std::optional<identv2::MaxwellFieldBatch> v2_batch;  // at most 16 fields held (M2)
  if (v2_route)
  {
    post_op.ReleaseSurfaceResponseOperator();
    response_correction = nullptr;
  }
  if (response_correction && iodata.model.refinement.max_it == 0)
  {
    // Round 2b B3 (decision 1484): no AMR construction follows (Refinement.MaxIts 0).
    ReleaseResponseMatrixCaches();
  }
  const bool self_consistent_response =
      response_correction && !response_correction->IsRawFallback() &&
      iodata.solver.surface_response_correction->IncludesSelfConsistent();
  std::unique_ptr<ComplexWrapperOperator> response_mass;
  // The magnetic (inductive) defect dK (mx-sc-magnetic DESIGN-v2 section 2.1, E1): the
  // K-side twin of the response mass, present only when a loaded model carries a magnetic
  // leaf (a library without them: the operator of record, bitwise).
  std::unique_ptr<SurfaceResponseStiffnessOperator> response_stiffness_real;
  std::unique_ptr<ComplexWrapperOperator> response_stiffness;
  if (self_consistent_response)
  {
    response_mass = std::make_unique<ComplexWrapperOperator>(response_correction, nullptr);
    if (response_correction->HasMagneticModels())
    {
      response_stiffness_real =
          std::make_unique<SurfaceResponseStiffnessOperator>(*response_correction);
      response_stiffness =
          std::make_unique<ComplexWrapperOperator>(response_stiffness_real.get(), nullptr);
    }
  }
  const auto &Curl = space_op.GetCurlMatrix();

  // Set up the linear solver.
  // The operators are constructed for each frequency step and used to initialize the ksp.
  auto ksp = std::make_unique<ComplexKspSolver>(iodata, space_op.GetNDSpaces(),
                                                &space_op.GetH1Spaces());
  std::unique_ptr<ComplexKspSolver> corrected_ksp;
  if (self_consistent_response)
  {
    corrected_ksp = std::make_unique<ComplexKspSolver>(iodata, space_op.GetNDSpaces(),
                                                       &space_op.GetH1Spaces());
    corrected_ksp->SetInitialGuess(true);
    corrected_ksp->SetRelTol(iodata.solver.surface_response_correction->solve_tol);
  }

  // Initialize structures for storing and reducing the results of error estimation.
  std::optional<FluxErrorEstimator<ComplexVector>> estimator_held(std::in_place, space_op,
                                                                  iodata);
  const auto &estimator = *estimator_held;  // released by the route alone (below)

  // Set up RHS vector for the incident field at port boundaries, and the vector for the
  // first frequency step.
  ComplexVector RHS(Curl.Width()), E_corrected, B(Curl.Height()), D, D_corrected;
  RHS.UseDevice(true);
  B.UseDevice(true);
  if (post_op.NeedsRecoveredElectricFlux())
  {
    // The recovered flux is allocated only when interface postprocessing uses it.
    D.SetSize(estimator.GetElectricFluxSpace().GetTrueVSize());
    D.UseDevice(true);
  }
  B = 0.0;
  if (self_consistent_response)
  {
    E_corrected.SetSize(Curl.Width());
    E_corrected.UseDevice(true);
    E_corrected = 0.0;
    if (post_op.NeedsRecoveredElectricFlux())
    {
      D_corrected.SetSize(estimator.GetElectricFluxSpace().GetTrueVSize());
      D_corrected.UseDevice(true);
    }
  }

  ErrorIndicator indicator;

  // If using Floquet BCs, a correction term (kp x E) needs to be added to the B field.
  std::unique_ptr<FloquetCorrSolver<ComplexVector>> floquet_corr;
  if (space_op.GetMaterialOp().HasWaveVector())
  {
    floquet_corr = std::make_unique<FloquetCorrSolver<ComplexVector>>(
        space_op.GetMaterialOp(), space_op.GetNDSpace(), space_op.GetRTSpace(),
        iodata.solver.linear.tol, iodata.solver.linear.max_it, 0);
  }

  // Compute B = -1/(iω) ∇ x E on the true dofs.
  auto CurlE = [&](const ComplexVector &E, ComplexVector &B, double omega)
  {
    Curl.Mult(E.Real(), B.Real());
    Curl.Mult(E.Imag(), B.Imag());
    B *= -1.0 / (1i * omega);
    if (space_op.GetMaterialOp().HasWaveVector())
    {
      // Calculate B field correction for Floquet BCs: B += k_F(ω)/ω × E.
      // With k₀ = k_F_ref/ω_ref stored, k_F(ω)/ω = k_F_ref/ω_ref = k₀, so scale = 1.
      floquet_corr->AddMult(
          E, B, space_op.GetMaterialOp().HasFloquetFrequencyScaling() ? 1.0 : 1.0 / omega);
    }
  };

  // With a plane wave, the solution is the total field on its total-field region and the
  // scattered field elsewhere. The outputs take the total field everywhere, and the far
  // field and the error estimates outside of the total-field region the scattered field.
  const auto &plane_wave_op = space_op.GetPlaneWaveOp();
  ComplexVector E_t, B_t, E_s, B_s;
  if (!plane_wave_op.Empty())
  {
    for (auto *v : {&E_t, &E_s})
    {
      v->SetSize(Curl.Width());
      v->UseDevice(true);
    }
    for (auto *v : {&B_t, &B_s})
    {
      v->SetSize(Curl.Height());
      v->UseDevice(true);
    }
  }

  // Main frequency and excitation loop. The operators, the preconditioner, and the wave
  // port modes depend on the frequency only, so solve all excitations at a frequency before
  // the next one. "Restart" counts the solves in this order.
  auto t0 = Timer::Now();
  const std::size_t num_omega = omega_sample.size(), num_ex = port_excitations.Size();
  const std::size_t start = iodata.solver.driven.restart - 1;

  // With an initial guess, each solve of an excitation after the first starts from the
  // combination of its solutions at up to num_guess previous frequencies which minimizes
  // ||RHS - A E|| (for the second, the previous solution), which the iterative solver then
  // scales in the norm of its stopping test. Errors of the previous solutions which a
  // left-preconditioned stopping test does not see are carried over, amplified by up to
  // Σⱼ |cⱼ|; in tests, the outputs stayed at the level of the linear solver tolerance.
  // The images A E_prev only exist during the least squares solve. E_prev keeps fewer
  // solutions than the solves of an excitation in this run, and none if it could keep only
  // one.
  constexpr std::size_t num_guess = 4;
  const std::size_t max_solves = num_omega - start / num_ex;
  const std::size_t capacity = std::min(num_guess, max_solves - 1);

  // The solution and the frequency-independent excitation vector of each excitation.
  struct ExcitationData
  {
    int idx;
    ComplexVector E, RHS1;
    bool has_RHS1;
    linalg::SolutionHistory<ComplexOperator> E_prev;
  };
  std::vector<ExcitationData> excitations;
  excitations.reserve(num_ex);
  for (const auto &[excitation_idx, excitation_spec] : port_excitations)
  {
    auto &ex = excitations.emplace_back(
        ExcitationData{excitation_idx,
                       ComplexVector(Curl.Width()),
                       {},
                       false,
                       {(iodata.solver.linear.initial_guess && capacity > 1) ? capacity : 0,
                        Curl.Width()}});
    ex.E.UseDevice(true);
    ex.E = 0.0;
    ex.has_RHS1 = space_op.GetExcitationVector1(excitation_idx, ex.RHS1);
  }

  for (std::size_t omega_i = start / num_ex; omega_i < num_omega; omega_i++)
  {
    // Assemble frequency dependent matrices and initialize operators in linear solver. The
    // system operator refers to P, so P must outlive it.
    const double omega = omega_sample[omega_i];
    auto P = space_op.GetPreconditionerMatrix<ComplexOperator>(
        1.0 + 0.0i, 1i * omega, -omega * omega + 0.0i, omega);
    auto system_op = internal::BuildDrivenSystemOperator(
        space_op, omega, *P, K, C, M, response_mass.get(), response_stiffness.get());
    ksp->SetOperators(*system_op.A, *P);
    if (corrected_ksp)
    {
      corrected_ksp->SetOperators(*system_op.corrected, *P);
    }

    for (std::size_t ex_i = (omega_i == start / num_ex) ? start % num_ex : 0; ex_i < num_ex;
         ex_i++)
    {
      auto &[excitation_idx, E, RHS1, has_RHS1, E_prev] = excitations[ex_i];
      Mpi::Print("\nIt {:d}/{:d}{}: ω/2π = {:.3e} GHz (total elapsed time = {:.2e} s{})\n",
                 omega_i + 1, num_omega,
                 (num_ex > 1) ? fmt::format(", excitation {:d}", excitation_idx) : "",
                 iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) /
                     (2 * std::numbers::pi),
                 Timer::Duration(Timer::Now() - t0).count(),
                 (num_ex > 1) ? fmt::format(", solve {:d}/{:d}",
                                            omega_i * num_ex + ex_i + 1, num_omega * num_ex)
                              : "");
      if (corrected_ksp)
      {
        // The path the response-corrected system operator wraps (log only).
        Mpi::Print(" Response-corrected system operator: {}\n",
                   system_op.assembled ? "assembled" : "matrix-free");
      }

      // Solve linear system.
      space_op.GetExcitationVector2(excitation_idx, omega, RHS);
      if (has_RHS1)
      {
        RHS.Add(1i * omega, RHS1);
      }
      space_op.AddPlaneWaveExcitationVector(excitation_idx, omega, *system_op.A, RHS);
      if (E_prev.Size() > 1)
      {
        BlockTimer bt(Timer::KSP_INITIAL_GUESS);
        E_prev.MinimalResidualCombination(space_op.GetComm(), *system_op.A, RHS, E);
      }

      Mpi::Print("\n");
      ksp->Mult(RHS, E);
      const auto linear_failure = ksp->TakeFailure();
      E_prev.Push(E);
      if (response_correction && !response_correction->IsRawFallback() &&
          response_correction->HasConductorConsistencyProbes())
      {
        // The conductor-consistency gate on the Maxwell path (idfix DESIGN B.3; decision
        // 1064 (1)): the raw field of this frequency, BEFORE the self-consistent solve (the
        // weights are read at Mult time, so the corrected field sees the exclusion) and
        // before any energy of this frequency is formed; an excluded patch is excluded at
        // this (excitation, frequency) only under Exclusion PerExcitation, at every later
        // one of this operator under Sticky (lane ccpx).
        BlockTimer gate_timer(Timer::POSTPRO_RESPONSE_COUPON);
        response_correction->ApplyConductorConsistencyGate(
            E, excitation_idx,
            iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * M_PI),
            false);
        if (response_correction->HasMagneticModels())
        {
          // The dual R0-a gate on the magnetic term (DESIGN-v2 section 3): the same raw
          // field, before the corrected solve reads the exclusion.
          response_correction->ApplyMagneticConductorConsistencyGate(
              E, excitation_idx,
              iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * M_PI));
        }
      }
      if (corrected_ksp)
      {
        Mpi::Print(" Solving self-consistent fabrication-response corrected field\n");
        E_corrected = E;
        corrected_ksp->Mult(RHS, E_corrected);
      }

      if (omega_i + 1 == num_omega && ex_i + 1 == num_ex)
      {
        // That was the last solve (raw and, when self-consistent, corrected): save the
        // solver totals and release the linear solvers and system operators, so they do not
        // add to the memory peak of the field output and error estimation which follow.
        SaveMetadata(*ksp);
        ksp.reset();
        for (auto &ex : excitations)
        {
          ex.E_prev.Release();
        }
        if (corrected_ksp)
        {
          SaveSurfaceResponseSolverMetadata(space_op.GetComm(), "Driven",
                                            corrected_ksp->NumTotalMult(),
                                            corrected_ksp->NumTotalMultIterations());
          corrected_ksp.reset();
        }
        system_op.corrected.reset();
        system_op.A.reset();
        system_op.A2.reset();
        P.reset();
        K.reset();
        C.reset();
        M.reset();
      }

      // Start Post-processing.
      BlockTimer bt0(Timer::POSTPRO);
      Mpi::Print(" Sol. ||E|| = {:.6e} (||RHS|| = {:.6e})\n",
                 linalg::Norml2(space_op.GetComm(), E),
                 linalg::Norml2(space_op.GetComm(), RHS));

      // Switch to the ParaView collection of the excitation. The potentially large
      // visualization operators are set up with the first one, when the first solution is
      // ready, so they do not increase the solve/preconditioner peak. Our corrected fields
      // are set after the switch: they are registered in the collection of this solve.
      post_op.InitializeParaviewDataCollection(excitation_idx);
      if (const auto pw_idx = plane_wave_op.GetExcitationPlaneWave(excitation_idx))
      {
        plane_wave_op.GetTotalAndScatteredField(*pw_idx, omega, space_op.GetNDSpace(), E,
                                                E_t, E_s);
        CurlE(E_t, B_t, omega);
        CurlE(E_s, B_s, omega);
        AddRowFailures(space_op, floquet_corr.get(), excitation_idx, omega, linear_failure);
        SaveFailures();  // Before the row of the CSV files, for a restart of the sweep
        post_op.MeasureAndPrintAll(excitation_idx, int(omega_i), E_t, B_t, omega, &E_s,
                                   &B_s);
        Mpi::Print(" Updating solution error estimates\n");
        estimator.AddErrorIndicator(E_t, B_t, E_s, B_s,
                                    plane_wave_op.GetSource(*pw_idx).attr_marker, omega,
                                    indicator);
        continue;
      }
      CurlE(E, B, omega);
      const ComplexVector *recovered_flux = nullptr;
      if (post_op.NeedsRecoveredElectricFlux())
      {
        Mpi::Print(" Recovering electric flux for interface postprocessing\n");
        estimator.RecoverElectricFlux(E, D);
        post_op.SetRecoveredElectricFlux(D);
        recovered_flux = &D;
      }
      if (self_consistent_response)
      {
        // Not corrected_ksp: it is released after the last solve, before this output.
        const ComplexVector *corrected_flux = nullptr;
        if (post_op.NeedsRecoveredElectricFlux())
        {
          Mpi::Print(" Recovering electric flux for corrected interface postprocessing\n");
          estimator.RecoverElectricFlux(E_corrected, D_corrected);
          corrected_flux = &D_corrected;
        }
        post_op.SetSurfaceResponseCorrectedField(E_corrected, corrected_flux);
      }
      AddRowFailures(space_op, floquet_corr.get(), excitation_idx, omega, linear_failure);
      SaveFailures();  // As above
      auto total_domain_energy =
          post_op.MeasureAndPrintAll(excitation_idx, int(omega_i), E, B, omega);
      if (v2_route)
      {
        // The new route's held field of this step (MX5b; M2 MAJOR-2: at most 16 held).
        if (!v2_batch)
        {
          v2_batch.emplace(iodata, *iodata.solver.surface_response_correction,
                           space_op.GetMaterialOp(), post_op.GetSurfacePostOp(),
                           space_op.GetNDSpace().GetParMesh(), *v2_route,
                           *surface_participation, v2_record);
        }
        // A point "CorrectedFrequencies" does not name hands its raw energies alone.
        identv2::AddDrivenSweepPoint(
            *v2_batch, *iodata.solver.surface_response_correction,
            iodata.solver.driven.sample_f, iodata.units, omega_i,
            post_op.GetCachedMaxwellEnergies(),
            iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * M_PI),
            int(excitation_idx),
            [&]
            {
              return identv2::MaxwellPartsInVolts(
                  E, space_op.GetNDSpace().Get(),
                  iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0));
            },
            !ksp);
      }

      // Calculate and record the error indicators.
      Mpi::Print(" Updating solution error estimates\n");
      if (recovered_flux)
      {
        estimator.AddErrorIndicator(E, B, *recovered_flux, total_domain_energy, indicator);
      }
      else
      {
        estimator.AddErrorIndicator(E, B, total_domain_energy, omega, indicator);
      }
    }
  }
  if (v2_route)  // the held fields' last batch, or the word of none (M2 MAJOR-2, m7)
  {
    estimator_held.reset();  // the solves' remains no later step reads go first
    if (!v2_batch)
    {
      v2_batch.emplace(iodata, *iodata.solver.surface_response_correction,
                       space_op.GetMaterialOp(), post_op.GetSurfacePostOp(),
                       space_op.GetNDSpace().GetParMesh(), *v2_route,
                       *surface_participation, v2_record);
    }
    v2_batch->Finish();
  }
  post_op.MeasureFinalize(indicator);
  if (v2_route)
  {
    SaveMaxwellServingRecord(v2_record, space_op.GetComm());
  }
  if (corrected_ksp)
  {
    // Not released (no last solve ran); otherwise its totals were saved at its release.
    SaveSurfaceResponseSolverMetadata(space_op.GetComm(), "Driven",
                                      corrected_ksp->NumTotalMult(),
                                      corrected_ksp->NumTotalMultIterations());
  }
  if (response_correction)
  {
    SaveMetadata(*response_correction);
  }
  if (const auto *candidate = post_op.GetImpedanceRuleCandidateRecord())
  {
    // The impedance-metal rule (RECORD): the candidate block and the candidate's
    // conductor-consistency records, never of record.
    SaveImpedanceRuleCandidateMetadata(*candidate);
    post_op.WriteImpedanceRuleCandidateRecords();
  }
  return indicator;
}

ErrorIndicator DrivenSolver::SweepAdaptive(SpaceOperator &space_op) const
{
  const auto &port_excitations = space_op.GetPortExcitations();
  const auto &omega_sample = iodata.solver.driven.sample_f;
  // Initialize postprocessing for measurement and printers.
  // Initialize write directory with default path; will be changed for multi-excitations.
  PostOperator<ProblemType::DRIVEN> post_op(iodata, space_op, &response_geometry,
                                            &surface_post_geometry,
                                            &impedance_candidate_geometry);
  post_op.SetSurfaceParticipationTable(surface_participation.get());
  SurfaceResponseOperator *response_correction = post_op.GetSurfaceResponseOperator();
  // IDENTIFICATION v2's ROUTE (MX5b; contract 5): as the uniform sweep's; each output
  // frequency's expanded field served alone after its outputs (QM5 (A)).
  const auto v2_route = TakeMaxwellServingRoute(response_correction);
  MFEM_VERIFY(v2_route || !iodata.solver.surface_response_correction ||
                  iodata.solver.surface_response_correction->corrected_frequencies.empty(),
              "Response-correction \"CorrectedFrequencies\" is read on identification v2's "
              "route alone: this run has no such route!");
  identv2::MaxwellRunRecord v2_record;
  std::optional<identv2::MaxwellFieldBatch> v2_batch;  // at most 16 fields held (M2)
  if (v2_route)
  {
    post_op.ReleaseSurfaceResponseOperator();
    response_correction = nullptr;
  }
  if (response_correction && iodata.model.refinement.max_it == 0)
  {
    // Round 2b B3 (decision 1484): no AMR construction follows (Refinement.MaxIts 0).
    ReleaseResponseMatrixCaches();
  }
  const bool self_consistent_response =
      response_correction && !response_correction->IsRawFallback() &&
      iodata.solver.surface_response_correction->IncludesSelfConsistent();

  // Configure PROM parameters if not specified.
  double offline_tol = iodata.solver.driven.adaptive_tol;
  std::size_t convergence_memory = iodata.solver.driven.adaptive_memory;
  std::size_t max_size_per_excitation = iodata.solver.driven.adaptive_max_size;
  std::size_t nprom_indices = iodata.solver.driven.prom_indices.size();
  MFEM_VERIFY(max_size_per_excitation <= 0 || max_size_per_excitation >= nprom_indices,
              "Adaptive frequency sweep must sample at least " << nprom_indices
                                                               << " frequency points!");

  // Initialize structures for storing and reducing the results of error estimation.
  const FluxErrorEstimator<ComplexVector> estimator(space_op, iodata);

  // Allocate negative curl matrix for postprocessing the B-field and vectors for the
  // high-dimensional field solution.
  const auto &Curl = space_op.GetCurlMatrix();
  ComplexVector E(Curl.Width()), E_corrected, B(Curl.Height()), D, D_corrected;
  E.UseDevice(true);
  B.UseDevice(true);
  if (post_op.NeedsRecoveredElectricFlux())
  {
    // The recovered flux is allocated only when interface postprocessing uses it.
    D.SetSize(estimator.GetElectricFluxSpace().GetTrueVSize());
    D.UseDevice(true);
  }
  E = 0.0;
  B = 0.0;
  if (self_consistent_response)
  {
    E_corrected.SetSize(Curl.Width());
    E_corrected.UseDevice(true);
    E_corrected = 0.0;
    if (post_op.NeedsRecoveredElectricFlux())
    {
      D_corrected.SetSize(estimator.GetElectricFluxSpace().GetTrueVSize());
      D_corrected.UseDevice(true);
    }
  }

  ErrorIndicator indicator;

  // If using Floquet BCs, a correction term (kp x E) needs to be added to the B field.
  std::unique_ptr<FloquetCorrSolver<ComplexVector>> floquet_corr;
  if (space_op.GetMaterialOp().HasWaveVector())
  {
    floquet_corr = std::make_unique<FloquetCorrSolver<ComplexVector>>(
        space_op.GetMaterialOp(), space_op.GetNDSpace(), space_op.GetRTSpace(),
        iodata.solver.linear.tol, iodata.solver.linear.max_it, 0);
  }

  // Compute B = -1/(iω) ∇ x E on the true dofs.
  auto CurlE = [&](const ComplexVector &E, ComplexVector &B, double omega)
  {
    Curl.Mult(E.Real(), B.Real());
    Curl.Mult(E.Imag(), B.Imag());
    B *= -1.0 / (1i * omega);
    if (space_op.GetMaterialOp().HasWaveVector())
    {
      // Calculate B field correction for Floquet BCs: B += k_F(ω)/ω × E.
      // With k₀ = k_F_ref/ω_ref stored, k_F(ω)/ω = k_F_ref/ω_ref = k₀, so scale = 1.
      floquet_corr->AddMult(
          E, B, space_op.GetMaterialOp().HasFloquetFrequencyScaling() ? 1.0 : 1.0 / omega);
    }
  };

  // Total and scattered fields of the plane wave excitations, as for the uniform sweep.
  const auto &plane_wave_op = space_op.GetPlaneWaveOp();
  ComplexVector E_t, B_t, E_s, B_s;
  if (!plane_wave_op.Empty())
  {
    for (auto *v : {&E_t, &E_s})
    {
      v->SetSize(Curl.Width());
      v->UseDevice(true);
    }
    for (auto *v : {&B_t, &B_s})
    {
      v->SetSize(Curl.Height());
      v->UseDevice(true);
    }
  }

  // Configure the PROM operator which performs the parameter space sampling and basis
  // construction during the offline phase as well as the PROM solution during the online
  // phase.
  auto t0 = Timer::Now();
  const double unit_GHz = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
                          (2 * std::numbers::pi);
  Mpi::Print("\nBeginning PROM construction offline phase:\n"
             " {:d} points for frequency sweep over [{:.3e}, {:.3e}] GHz\n",
             omega_sample.size(), omega_sample.front() * unit_GHz,
             omega_sample.back() * unit_GHz);
  RomOperator prom_op(iodata, space_op, max_size_per_excitation);
  std::unique_ptr<RomOperator> corrected_prom_op;
  if (self_consistent_response)
  {
    // E4 (USER 1221 D8): the adaptive PROM carries dK as a projected, omega-independent
    // reduced matrix beside the projected response mass.
    std::unique_ptr<ComplexOperator> prom_stiffness;
    if (response_correction->HasMagneticModels())
    {
      prom_stiffness = std::make_unique<ComplexWrapperOperator>(
          std::make_unique<SurfaceResponseStiffnessOperator>(*response_correction),
          std::unique_ptr<Operator>());
    }
    corrected_prom_op = std::make_unique<RomOperator>(
        iodata, space_op, max_size_per_excitation,
        std::make_unique<ComplexWrapperOperator>(response_correction, nullptr),
        std::move(prom_stiffness));
  }
  space_op.GetWavePortOp().SetSuppressOutput(true);
  space_op.GetWavePortOp().ConfigureReducedModelTraining(
      max_size_per_excitation, port_excitations.Size(),
      iodata.solver.driven.adaptive_circuit_synthesis);

  // Add ports to PROM if we do synthesis, followed by the anchor solves for any ports opted
  // in via "SynthesisAnchor" (default screening frequency ν is 1/10 of the lowest sweep
  // sample, well below the band so the anchors capture the inductive-limit response). They
  // are added before the offline sampling loop so the RHS1r projection bookkeeping stays
  // consistent.
  if (iodata.solver.driven.adaptive_circuit_synthesis)
  {
    prom_op.AddLumpedPortModesForSynthesis();
    if (corrected_prom_op)
    {
      corrected_prom_op->AddLumpedPortModesForSynthesis();
    }
    if (space_op.GetWavePortOp().Size() > 0)
    {
      // Use the band center as the reference frequency for seeding wave-port modes.
      // The choice rescales the basis vector but does not change correctness.
      const double omega_ref = 0.5 * (omega_sample.front() + omega_sample.back());
      prom_op.AddWavePortModesForSynthesis(omega_ref);
      if (corrected_prom_op)
      {
        corrected_prom_op->AddWavePortModesForSynthesis(omega_ref);
      }
    }
    if (prom_op.NumSynthesisAnchorPorts() > 0)
    {
      // Screening frequencies in ascending order.
      const auto &nu = iodata.solver.driven.adaptive_circuit_synthesis_anchor_freq;
      std::vector<double> nu_GHz;
      for (auto nu_k : nu)
      {
        nu_GHz.push_back(nu_k * unit_GHz);
      }
      Mpi::Print(" Anchor screening frequenc{}: ν/2π = {:.3e} GHz\n",
                 (nu.size() > 1) ? "ies" : "y", fmt::join(nu_GHz, ", "));
      if (nu.front() >= omega_sample.front())
      {
        Mpi::Warning("The lowest anchor screening frequency ({:.3e} GHz) is not below the "
                     "sweep band, so its anchors are not quasistatic!\n",
                     nu_GHz.front());
      }
      prom_op.AddLumpedPortAnchorModesForSynthesis(nu);
    }
  }

  const auto num_port_modes = prom_op.GetReducedDimension();

  // Initialize the basis with samples from the top and bottom of the frequency
  // range of interest. Each call for an HDM solution adds the frequency sample to P_S and
  // removes it from P \ P_S. Timing for the HDM construction and solve is handled inside
  // of the RomOperator. Returns the relative error of the PROM solution at the sample
  // before the update, from the coefficients of the HDM solution in the updated basis.
  std::size_t num_refined_samples = 0, num_unreproduced = 0;
  auto UpdatePROM = [&](RomOperator &op, ComplexVector &field, int excitation_idx,
                        double omega, std::size_t sample_idx, bool update_indicator)
  {
    // Add the HDM solution to the PROM reduced basis, refined if the PROM does not
    // reproduce it (see RomOperator::AddSamplePROM). A certified solution, started from the
    // PROM solution, can be in the span of the basis to round-off (the linear solver barely
    // changed the PROM solution, or took no iteration): such a part adds no basis vector.
    const auto update = op.AddSamplePROM(
        excitation_idx, omega, field,
        fmt::format("sample_e{:d}_s{:d}", excitation_idx, sample_idx), offline_tol);
    if (update.num_refined > 0)
    {
      Mpi::Print(" Refined the sample at ω = {:.3e} GHz {:d} time{}: the PROM did not "
                 "reproduce it to the tolerance{}\n",
                 omega * unit_GHz, update.num_refined, (update.num_refined == 1) ? "" : "s",
                 update.reproduced ? "" : " (and still does not)");
      num_refined_samples++;
    }
    num_unreproduced += !update.reproduced;
    op.UpdateMRI(excitation_idx, omega, update.c);

    if (!update_indicator)
    {
      return update.error;
    }

    // Compute B = -1/(iω) ∇ x E on the true dofs, and set the internal GridFunctions in
    // PostOperator for energy postprocessing and error estimation. With a plane wave, the
    // error indicator is that of the total and scattered fields (see SweepUniform).
    BlockTimer bt0(Timer::POSTPRO);
    if (const auto pw_idx = plane_wave_op.GetExcitationPlaneWave(excitation_idx))
    {
      plane_wave_op.GetTotalAndScatteredField(*pw_idx, omega, space_op.GetNDSpace(), field,
                                              E_t, E_s);
      CurlE(E_t, B_t, omega);
      CurlE(E_s, B_s, omega);
      estimator.AddErrorIndicator(E_t, B_t, E_s, B_s,
                                  plane_wave_op.GetSource(*pw_idx).attr_marker, omega,
                                  indicator);
      return update.error;
    }
    CurlE(field, B, omega);

    // Measure domain energies for the error indicator only. Don't exchange face_nbr_data,
    // unless printing paraview fields.
    auto total_domain_energy = post_op.MeasureDomainFieldEnergyOnly(field, B, omega);
    estimator.AddErrorIndicator(field, B, total_domain_energy, omega, indicator);
    return update.error;
  };

  // Try to certify the PROM at a sample frequency with an HDM solve started from the PROM
  // solution: the PROM is certified if the solve converges (so E is an acceptable HDM
  // solution) with a correction below the tolerance. The solve uses the tighter of the
  // linear solver tolerance and the tolerance of the sweep, so that a PROM solution which
  // only meets a looser linear solver tolerance is not accepted without a correction. The
  // solve is stopped as soon as the correction exceeds the tolerance, since the sample then
  // has to be solved again from zero anyway. Returns the relative correction if certified,
  // and a negative value if not. Eh holds the PROM solution, only with initial guesses.
  // The response-corrected PROM is certified in the same way, on its own operator and
  // field (decision 2383 Q2: one loop for both PROMs).
  const bool initial_guess = iodata.solver.linear.initial_guess;
  const double certification_tol =
      std::min(prom_op.GetLinearSolver().GetRelTol(), offline_tol);
  ComplexVector Eh(initial_guess ? E.Size() : 0);
  Eh.UseDevice(true);
  auto CertifyPROM =
      [&](RomOperator &op, ComplexVector &field, int excitation_idx, double omega)
  {
    op.SolvePROM(omega, excitation_idx);
    op.ExpandPROMSolution(excitation_idx, Eh);
    if (linalg::Norml2(space_op.GetComm(), Eh) == 0.0)
    {
      return -1.0;
    }
    field = Eh;
    const int num_it = op.GetLinearSolver().NumTotalMultIterations();
    const bool converged = op.SolveHDM(excitation_idx, omega, field, true, offline_tol);
    const int cert_it = op.GetLinearSolver().NumTotalMultIterations() - num_it;
    linalg::AXPY(-1.0, field, Eh);
    const double correction =
        linalg::Norml2(space_op.GetComm(), Eh) / linalg::Norml2(space_op.GetComm(), field);
    const bool certified = converged && correction < offline_tol;
    Mpi::Print("\n Certification from the PROM solution ({:d} iteration{}, tol = {:.3e}): "
               "correction = {:.3e}{}\n",
               cert_it, (cert_it == 1) ? "" : "s", certification_tol, correction,
               certified   ? ", PROM certified"
               : converged ? ", not certified"
                           : ", not certified (solve stopped)");
    return certified ? correction : -1.0;
  };

  auto BuildPROM = [&](RomOperator &op, ComplexVector &field, std::string_view description,
                       bool update_indicator)
  {
    // Restart should not really be used for adaptive sweeps, but must work. Construct each
    // PROM in the same way regardless of restart for consistency.
    int excitation_counter = 0;
    for (const auto &[excitation_idx, excitation_spec] : port_excitations)
    {
      if (port_excitations.Size() > 1)
      {
        Mpi::Print("\nAdding {}excitation index {:d} ({:d}/{:d}):\n", description,
                   excitation_idx, ++excitation_counter, port_excitations.Size());
      }
      // Initialize PROM with explicit HDM samples, record the estimate but do not act on
      // it.
      std::vector<double> max_errors;
      std::size_t counter_rom_sample = 0;
      num_refined_samples = num_unreproduced = 0;
      for (auto i : iodata.solver.driven.prom_indices)
      {
        auto omega = omega_sample[i];
        op.SolveHDM(excitation_idx, omega, field);
        max_errors.push_back(UpdatePROM(op, field, excitation_idx, omega,
                                        counter_rom_sample++, update_indicator));
      }
      // Both PROMs carry the same port modes (added above), num_port_modes of them: the
      // anchor modes go to the raw PROM only, and a corrected PROM with anchors (a
      // self-consistent correction with "SynthesisAnchor") is refused at load.
      MFEM_VERIFY(op.GetReducedDimension() > num_port_modes,
                  "No HDM solution at the initial samples of the adaptive frequency sweep "
                  "was added to the PROM basis: they are zero, or in the span of the port "
                  "modes to the orthogonalization tolerance!");
      // The estimates associated to the end points are assumed inaccurate.
      max_errors[0] = std::numeric_limits<double>::infinity();
      max_errors[1] = std::numeric_limits<double>::infinity();
      auto memory = std::distance(max_errors.rbegin(),
                                  std::find_if(max_errors.rbegin(), max_errors.rend(),
                                               [=](auto x) { return x > offline_tol; }));
      memory = std::max(0L, memory);  // Ensure memory >= 0 as it should be.

      // Greedy procedure for basis construction (offline phase). Basis is initialized with
      // solutions at frequency sweep endpoints and explicit sample frequencies.
      std::size_t it = max_errors.size();
      bool certified_last = false;
      for (std::size_t it0 = it;
           it < max_size_per_excitation && memory < convergence_memory; it++)
      {
        // Compute the location of the maximum error in parameter domain (bounded by the
        // previous samples).
        double omega_star = op.FindMaxError(excitation_idx);

        // Sample HDM and add solution to basis. Basis vectors are solved from zero: a
        // solution started from the PROM solution keeps the error of the PROM in the
        // directions which barely affect the residual of the preconditioned system (weakly
        // excited high-Q modes, for example), and would pollute the basis. With initial
        // guesses, the sample which would complete the convergence memory is first solved
        // from the PROM solution, to certify the PROM there: if the solve converges, to the
        // tighter of the linear solver tolerance and the tolerance of the sweep, with a
        // correction below the tolerance, the PROM solution is within the tolerance of an
        // acceptable HDM solution and the sweep has converged. The certified solution is
        // still added to the basis (unless it is in its span to round-off), as the last
        // sample is without initial guesses: the PROM is then already accurate to the
        // tolerance there, so that the solution only differs from it by a correction below
        // the tolerance. Otherwise, the solve is stopped as soon as the correction exceeds
        // the tolerance, and the sample is solved again from zero (reusing the assembled
        // operators and preconditioner) and added to the basis, as without initial guesses.
        // The error of a certified sample is this correction.
        double error = (initial_guess && memory + 1 == convergence_memory)
                           ? CertifyPROM(op, field, excitation_idx, omega_star)
                           : -1.0;
        const bool certified = (error >= 0.0);
        if (!certified)
        {
          op.SolveHDM(excitation_idx, omega_star, field);
        }
        const auto n = op.GetReducedDimension();
        const double update_error = UpdatePROM(op, field, excitation_idx, omega_star,
                                               counter_rom_sample++, update_indicator);
        max_errors.push_back(certified ? error : update_error);
        memory = max_errors.back() < offline_tol ? memory + 1 : 0;

        Mpi::Print(
            "\n{}Greedy iteration {:d} (n = {:d}): ω* = {:.3e} GHz ({:.3e}), error = "
            "{:.3e}, memory = {:d}/{:d}{}\n",
            description, it - it0 + 1, n, omega_star * unit_GHz, omega_star,
            max_errors.back(), memory, convergence_memory, certified ? " (certified)" : "");
        certified_last = certified;
      }
      Mpi::Print("\nAdaptive {}sampling{} {:d} frequency samples:\n"
                 " n = {:d}, error = {:.3e}, tol = {:.3e}, memory = {:d}/{:d}\n",
                 description,
                 (it == max_size_per_excitation) ? " reached maximum" : " converged with",
                 it, op.GetReducedDimension(), max_errors.back(), offline_tol, memory,
                 convergence_memory);
      if (num_refined_samples > 0)
      {
        Mpi::Print(" Samples refined: {:d}, not reproduced after refinement: {:d}\n",
                   num_refined_samples, num_unreproduced);
      }
      if (memory < convergence_memory)
      {
        if (update_indicator)  // the failures are those of the raw PROM's outputs
        {
          // The sweep converges with convergence_memory samples in a row below the
          // tolerance.
          const auto last =
              max_errors.end() - std::min(max_errors.size(), convergence_memory);
          AddFailure("AdaptiveSweep", {{"Excitation", excitation_idx}},
                     {*std::max_element(last, max_errors.end()), offline_tol});
        }
        Mpi::Warning("Adaptive sampling reached \"AdaptiveMaxSamples\" = {:d} before "
                     "converging to \"AdaptiveTol\" = {:.3e} (last error estimate {:.3e}): "
                     "the outputs may not be accurate to the tolerance. Increase "
                     "\"AdaptiveMaxSamples\" or loosen \"AdaptiveTol\"!\n",
                     max_size_per_excitation, offline_tol, max_errors.back());
      }
      if (num_unreproduced > 0)
      {
        if (update_indicator)
        {
          AddFailure(
              "AdaptiveSweep", {{"Excitation", excitation_idx}},
              "The reduced-order model does not reproduce all samples to AdaptiveTol");
        }
        Mpi::Warning(
            "The PROM did not reproduce {:d} sample{} to \"AdaptiveTol\" = {:.3e} "
            "even after their refinement: the HDM solutions may not reach this "
            "accuracy, and the outputs near these frequencies may not be accurate to "
            "the tolerance. Loosen \"AdaptiveTol\"!\n",
            num_unreproduced, (num_unreproduced == 1) ? "" : "s", offline_tol);
      }
      utils::PrettyPrint(op.GetSamplePoints(excitation_idx), unit_GHz,
                         fmt::format(" {}sampled frequencies (GHz):", description));
      utils::PrettyPrint(max_errors, 1.0, fmt::format(" {}sample errors:", description));
      if (certified_last)
      {
        Mpi::Print(" Last sample certified: its error is the correction of the PROM "
                   "solution by the linear solver, converged to {:.3e} (zero if no "
                   "iteration was needed)\n",
                   certification_tol);
      }
    }
    // Each PROM releases its HDM operators before the next is built (upstream releases
    // the one PROM's after its loop).
    op.ReleaseHDMOperators();
  };

  BuildPROM(prom_op, E, "", true);
  if (corrected_prom_op)
  {
    Mpi::Print("\nConstructing independent fabrication-response corrected PROM\n");
    BuildPROM(*corrected_prom_op, E_corrected, "fabrication-response corrected ", false);
  }

  Mpi::Print(" Total offline phase elapsed time: {:.2e} s\n",
             Timer::Duration(Timer::Now() - t0).count());  // Timing on root

  // Circuit synthesis samples the exact cross-section EVP at a tightened tolerance so the
  // fitted pencil does not depend on the port-mode accuracy floor; keep those solves exact
  // (they also enrich the per-port reduced basis).
  if (iodata.solver.driven.adaptive_circuit_synthesis)
  {
    // Project the interface dielectric energy forms of any interface dielectric
    // postprocessing boundaries (config["Boundaries"]["Postprocessing"]["Dielectric"]) onto
    // the basis, for the interface capacitance matrices rom-interface-<index>-C.csv.
    prom_op.PrintPROMMatrices(
        iodata.units, iodata.problem.output,
        post_op.GetInterfaceElectricFieldEnergyMatrices(prom_op.GetBasis()));
  }

  // Exact wave-port modes computed by the HDM samples (and any synthesis samples) have
  // trained a separate per-port reduced eigenspace. Enable guarded Rayleigh-Ritz evaluation
  // for the online output sweep; failed residual checks transparently fall back to the
  // exact port eigensolver and enrich the basis.
  space_op.GetWavePortOp().EnableReducedModel(iodata.solver.driven.adaptive_tol);
  prom_op.PrepareOnlinePhase();
  post_op.ConfigureReducedPostprocessing(prom_op, iodata.solver.driven.adaptive_tol);

  // Optionally write the PROM basis and its curl; the online sweep below records the
  // reduced solution coefficients, so the fields E(ω) = Σₖ yₖ(ω) Eₖ and
  // B(ω) = (i / ω) Σₖ yₖ(ω) ∇×Eₖ can be rebuilt offline at every output frequency.
  const bool save_basis = iodata.solver.driven.adaptive_save_basis;
  if (save_basis)
  {
    post_op.WriteBasisGridFunctions(prom_op.GetBasis());
  }

  if (floquet_corr)
  {
    floquet_corr->TakeFailure();  // Discard those of the samples, which are not outputs
  }

  // Main fast frequency sweep loop (online phase).
  Mpi::Print("\nBeginning fast frequency sweep online phase\n");
  space_op.GetWavePortOp().SetSuppressOutput(false);  // Disable output suppression
  auto postprocess_online_point = [&](int excitation_idx, std::size_t omega_i)
  {
    const auto omega = omega_sample[omega_i];
    Mpi::Print("\nIt {:d}/{:d}, excitation {:d}: ω/2π = {:.3e} GHz "
               "(total elapsed time = {:.2e} s)\n",
               omega_i + 1, omega_sample.size(), excitation_idx,
               iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) /
                   (2 * std::numbers::pi),
               Timer::Duration(Timer::Now() - t0).count());

    // Reduced postprocessing evaluates the outputs from the reduced solution, mostly
    // without expanding it. Never with a surface response correction: its gate and
    // corrected energies (or identification v2's serving) need the full field
    // postprocessing below.
    const Eigen::VectorXcd y = prom_op.GetReducedSolution(excitation_idx);
    if (save_basis)
    {
      post_op.RecordBasisCoefficients(excitation_idx, omega_i, omega_sample.size(), y);
    }
    const bool reduced = !response_correction && !v2_route &&
                         post_op.HasReducedPostprocessing() &&
                         !post_op.WillWriteFields(static_cast<int>(omega_i));
    const bool expand = !reduced || post_op.ReducedPostprocessingNeedsField(excitation_idx);
    if (expand)
    {
      prom_op.ExpandPROMSolution(excitation_idx, E);
    }
    if (response_correction && !response_correction->IsRawFallback() &&
        response_correction->HasConductorConsistencyProbes())
    {
      // The conductor-consistency gate (idfix DESIGN B.3; decision 1064 (1)) on the
      // reduced-order field of this frequency, before its energies. The corrected PROM
      // was built on the pre-gate operator, so its field is marked SelfConsistentPreGate
      // when an exclusion fires here (the fixed-trace letters are exact).
      BlockTimer gate_timer(Timer::POSTPRO_RESPONSE_COUPON);
      response_correction->ApplyConductorConsistencyGate(
          E, excitation_idx,
          iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * M_PI),
          corrected_prom_op != nullptr);
      if (response_correction->HasMagneticModels())
      {
        response_correction->ApplyMagneticConductorConsistencyGate(
            E, excitation_idx,
            iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * M_PI));
      }
    }
    if (corrected_prom_op)
    {
      corrected_prom_op->ExpandPROMSolution(excitation_idx, E_corrected);
    }
    Mpi::Print("\n");
    if (omega_i == 0 && post_op.WillWriteFields())
    {
      // Switch ParaView subfolders once per excitation. Delay visualization setup until
      // the first online solution is ready.
      post_op.InitializeParaviewDataCollection(excitation_idx);
    }

    if (reduced)
    {
      post_op.MeasureAndPrintReduced(excitation_idx, int(omega_i), expand ? &E : nullptr,
                                     omega, y, prom_op);
      return;
    }

    // Start full post-processing.
    BlockTimer bt0(Timer::POSTPRO);
    Mpi::Print(" Sol. ||E|| = {:.6e}\n", linalg::Norml2(space_op.GetComm(), E));
    if (corrected_prom_op)
    {
      Mpi::Print(" Corrected sol. ||E|| = {:.6e}\n",
                 linalg::Norml2(space_op.GetComm(), E_corrected));
    }

    // Compute B = -1/(iω) ∇ x E on the true dofs, with the total and scattered fields of a
    // plane wave.
    if (const auto pw_idx = plane_wave_op.GetExcitationPlaneWave(excitation_idx))
    {
      plane_wave_op.GetTotalAndScatteredField(*pw_idx, omega, space_op.GetNDSpace(), E, E_t,
                                              E_s);
      CurlE(E_t, B_t, omega);
      CurlE(E_s, B_s, omega);
      post_op.MeasureAndPrintAll(excitation_idx, int(omega_i), E_t, B_t, omega, &E_s, &B_s);
      return;
    }
    CurlE(E, B, omega);
    if (post_op.NeedsRecoveredElectricFlux())
    {
      Mpi::Print(" Recovering electric flux for interface postprocessing\n");
      estimator.RecoverElectricFlux(E, D);
      post_op.SetRecoveredElectricFlux(D);
    }
    if (corrected_prom_op)
    {
      const ComplexVector *corrected_flux = nullptr;
      if (post_op.NeedsRecoveredElectricFlux())
      {
        Mpi::Print(" Recovering electric flux for corrected interface postprocessing\n");
        estimator.RecoverElectricFlux(E_corrected, D_corrected);
        corrected_flux = &D_corrected;
      }
      post_op.SetSurfaceResponseCorrectedField(E_corrected, corrected_flux);
    }
    post_op.MeasureAndPrintAll(excitation_idx, int(omega_i), E, B, omega);
    if (v2_route)
    {
      // The new route's held field at this output frequency (an expanded copy; MX5b; M2
      // MAJOR-2: at most 16 held).
      if (!v2_batch)
      {
        v2_batch.emplace(iodata, *iodata.solver.surface_response_correction,
                         space_op.GetMaterialOp(), post_op.GetSurfacePostOp(),
                         space_op.GetNDSpace().GetParMesh(), *v2_route,
                         *surface_participation, v2_record);
      }
      // A point "CorrectedFrequencies" does not name hands its raw energies alone.
      identv2::AddDrivenSweepPoint(
          *v2_batch, *iodata.solver.surface_response_correction,
          iodata.solver.driven.sample_f, iodata.units, omega_i,
          post_op.GetCachedMaxwellEnergies(),
          iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * M_PI),
          excitation_idx,
          [&]
          {
            return identv2::MaxwellPartsInVolts(
                E, space_op.GetNDSpace().Get(),
                iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0));
          });
    }
  };

  // The PROM (and the port modes) depend on frequency, not excitation: assemble, factor,
  // and solve it for all excitations once per frequency.
  if (!post_op.WillWriteFields() && !response_correction)
  {
    // Not with a surface response correction: its conductor-consistency gate exclusions
    // are sticky (a later solve sees every earlier exclusion), so its sweep stays
    // excitation-major as below.
    for (std::size_t omega_i = 0; omega_i < omega_sample.size(); omega_i++)
    {
      prom_op.SolvePROM(omega_sample[omega_i]);
      for (const auto &[excitation_idx, excitation_spec] : port_excitations)
      {
        postprocess_online_point(excitation_idx, omega_i);
        AddRowFailures(space_op, floquet_corr.get(), excitation_idx, omega_sample[omega_i]);
      }
    }
  }
  else
  {
    // Excitation-major ordering for the excitation-specific field collections and for a
    // surface response correction.
    for (const auto &[excitation_idx, excitation_spec] : port_excitations)
    {
      if (port_excitations.Size() > 1)
      {
        Mpi::Print("\nSweeping excitation index {:d}:\n", excitation_idx);
      }
      for (std::size_t omega_i = 0; omega_i < omega_sample.size(); omega_i++)
      {
        prom_op.SolvePROM(omega_sample[omega_i], excitation_idx);
        if (corrected_prom_op)
        {
          corrected_prom_op->SolvePROM(omega_sample[omega_i], excitation_idx);
        }
        postprocess_online_point(excitation_idx, omega_i);
        AddRowFailures(space_op, floquet_corr.get(), excitation_idx, omega_sample[omega_i]);
      }
    }
  }

  // Final postprocessing & printing: no change to indicator since these are in PROM.
  {
    BlockTimer bt0(Timer::POSTPRO);
    SaveMetadata(prom_op.GetLinearSolver());
    if (save_basis)
    {
      post_op.WriteBasisCoefficients(omega_sample);
    }
  }
  space_op.GetWavePortOp().PrintReducedModelStats();
  if (v2_route)  // the held fields' last batch, or the word of none (M2 MAJOR-2, m7)
  {
    if (!v2_batch)
    {
      v2_batch.emplace(iodata, *iodata.solver.surface_response_correction,
                       space_op.GetMaterialOp(), post_op.GetSurfacePostOp(),
                       space_op.GetNDSpace().GetParMesh(), *v2_route,
                       *surface_participation, v2_record);
    }
    v2_batch->Finish();
  }
  post_op.MeasureFinalize(indicator);
  if (v2_route)
  {
    SaveMaxwellServingRecord(v2_record, space_op.GetComm());
  }
  if (self_consistent_response)
  {
    MFEM_ASSERT(corrected_prom_op, "Missing corrected adaptive driven solver!");
    const auto &corrected_solver = corrected_prom_op->GetLinearSolver();
    SaveSurfaceResponseSolverMetadata(space_op.GetComm(), "AdaptiveDrivenHDM",
                                      corrected_solver.NumTotalMult(),
                                      corrected_solver.NumTotalMultIterations());
  }
  if (response_correction)
  {
    SaveMetadata(*response_correction);
  }
  if (const auto *candidate = post_op.GetImpedanceRuleCandidateRecord())
  {
    // The impedance-metal rule (RECORD): the candidate block and the candidate's
    // conductor-consistency records, never of record.
    SaveImpedanceRuleCandidateMetadata(*candidate);
    post_op.WriteImpedanceRuleCandidateRecords();
  }
  return indicator;
}

}  // namespace palace
