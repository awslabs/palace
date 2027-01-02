// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "drivensubstructuredsweep.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <string>
#include <utility>
#include <vector>
#include <fmt/core.h>
#include <mfem.hpp>
#include "fem/substructure.hpp"
#include "fem/substructuremodel.hpp"
#include "linalg/blockcyclic.hpp"
#include "linalg/lowertriangle.hpp"
#include "linalg/vector.hpp"
#include "models/drivensubstructure.hpp"
#include "models/environmentmodes.hpp"
#include "models/environmentoperator.hpp"
#include "models/lumpedportoperator.hpp"
#include "models/portexcitations.hpp"
#include "models/spaceoperator.hpp"
#include "models/waveportoperator.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/prettyprint.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

// The modes of the environment held apart from its rational model ("EnvironmentModes"):
// those in the band and a tenth of its width on either side, of quality factor 5 or more,
// found by at most kModeShifts shifts from the window's bottom upward, each of
// kModesPerShift modes within kModeRestarts restarts. The modes nearest a shift converge
// first, so that a shift stopped by its restarts gives those from it upward, and the next
// continues from them.
constexpr double kModeMargin = 0.1, kModeMinQ = 5.0;
constexpr int kModesPerShift = 40, kModeRestarts = 20, kModeShifts = 8;
// The bottom of the region a shift searches, relative to the mode under it, and the least
// quality factor of the modes the region holds, the eigenmode solver's: the strongly damped
// modes near a shift (as of lumped ports) converge with the others and are set aside.
constexpr double kModeBottomGap = 1.0e-6, kModeRegionMinQ = 0.54;
// The tolerance of the modes' eigensolve, relative to "AdaptiveTol": near a mode of quality
// factor Q the condensed environment exceeds its smooth part by up to about 2Q, and the
// error of a mode held apart enters the remainder's samples near it as much amplified.
constexpr double kModeTolFactor = 1.0e-4;
// The tolerance of the modes set aside (strongly damped, as of lumped ports): to the
// modes', or to "AdaptiveTol", they take many restarts, the more as they come in pairs,
// holding back the count of the others.
constexpr double kModeLooseTol = 1.0e-3;

// The functional of a wave port's S-parameter at ω as a true-DOF vector l (S = l^T E), as
// in WavePortData::GetSParameter: s / (sqrt(2) R), the unconjugated reaction of the field
// with the port's n×H mode vector s relative to that of the incident wave, sqrt(2) times
// the mode (reaction R of the mode itself).
ComplexVector WaveOverlapFunctional(SpaceOperator &space_op, int idx, double omega)
{
  auto &wp_op = space_op.GetWavePortOp();
  auto s = wp_op.GetModeVector(idx, omega, space_op.GetNDSpace(),
                               space_op.GetNDDbcTDofLists().back());
  ComplexVector l(s->Size());
  l.Real() = s->Real();
  l.Imag() = s->Imag();
  l *= 1.0 /
       (electromagnetics::UnitPowerAmplitude(true) * wp_op.GetPort(idx).modal_reaction);
  return l;
}

// The voltage functional of a lumped port as a true-DOF vector l (V = l^T E, summed over
// the processes), from its voltage linear form.
ComplexVector VoltageFunctional(SpaceOperator &space_op, int idx)
{
  const auto &port = space_op.GetLumpedPortOp().GetPort(idx);
  const Vector v = port.GetVoltageFunctional(space_op.GetNDSpace().Get());
  ComplexVector l(v.Size());
  l.Real() = v;
  l.Imag() = 0.0;
  return l;
}

// The condensation of the environment of an offline driven substructuring, as the
// environment of the region (see EnvironmentOperator): exactly at each frequency of the
// sweep, or at frequencies chosen greedily for a rational model of its condensed data
// (BarycentricInterpolant). The region is then solved against it as online (with a saved
// model, which this saves: at the saved frequencies, or anywhere in the band of a rational
// model).
class DrivenSubstructuredSweep
{
public:
  DrivenSubstructuredSweep(const IoData &iodata, SpaceOperator &space_op,
                           bool adaptive_sweep);

  // The exact model, whose records are condensed (and saved) when the region's sweep
  // reaches their frequencies, by its record function, which holds the sweep (self).
  static std::unique_ptr<EnvironmentOperator>
  ExactModel(const std::shared_ptr<DrivenSubstructuredSweep> &self);

  // The adaptive sampling of the environment's rational model, which the adaptive sweep
  // then reduces the region against.
  std::unique_ptr<EnvironmentOperator> SampleModel();

private:
  using Record = DrivenSubstructureModel::Record;

  const IoData &iodata;
  SpaceOperator &space_op;
  const PortExcitations &port_excitations;
  const std::vector<double> &omega_sample;
  const config::SubstructuringData &sub;
  const bool adaptive;
  const std::string model_path;
  const bool save;
  MPI_Comm comm;
  const bool root;
  const double unit_GHz;
  DrivenSubstructureModel model;
  // The order of the environment, shared by ds and the substructures of its modes' shifts.
  std::shared_ptr<NestedDissectionOrder> order = std::make_shared<NestedDissectionOrder>();
  std::unique_ptr<DrivenSubstructure> ds;
  int nG = 0, n = 0;
  std::vector<int> ex_idx;
  // The ports of the environment, and their attributes (for the model).
  std::vector<int> env_ports, env_port_attributes;
  // A restart continues the sweep in its order, all excitations at a frequency before the
  // next one: the records of the frequencies before that of solve "Restart" are kept.
  std::size_t first_freq = 0;
  // The model: the model column of each excitation (-1: no sources in the environment).
  std::vector<int> ex_col;
  int np = 0, ne = 0;
  // Adaptive: the samples of the rational model, chosen greedily as the adaptive driven
  // solver chooses its own, with the records scaled part by part (by their norms at the
  // first sample) so that the error measure weighs them alike. A sample is distributed as
  // its record: each process holds its share of the lower triangle of S_E (see
  // TriangleShare), and root also the parts after it.
  BarycentricInterpolant fit;
  std::vector<double> part_scale;
  // Adaptive: whether the environment's modes are held apart from the rational model (see
  // FindModes).
  bool modes = false;

  // The model of the sweep.
  void SetUpModel();

  // The tolerance of an excitation's source fingerprint: the modes of the environment's
  // wave ports, and so their sources, are reproducible to their eigensolver tolerance over
  // the spectral gap only.
  double SourceTol(int ex) const;
  // The sources b of a model's excitation k lie away from Γ (as the lumped ports do).
  void CheckSource(int k, const ComplexVector &b) const;
  // The record of the environment at ω: the share of this process of S_E (see
  // TriangleShare), and on rank 0 the condensed functionals h_j of the environment's
  // ports, the condensed sources g_k of the excitations with environment sources, and their
  // pairings c_jk (see DrivenSubstructure::Condense).
  Record CondensedEnvironment(double omega, DrivenSubstructure &substructure);
  // The vectors bordering the environment's system at ω: the sources of the excitations
  // with environment sources, then the functionals of the environment's ports, each
  // computed when taken, so that they are not all held.
  EnvironmentModes::VectorFunction Vectors(double omega);
  // Adaptive: the environment's modes held on Γ in the band and its margin, which the
  // records then exclude (see DrivenSubstructureModel::ModalPart), found by shifts from
  // below the band, each condensing the environment with its factors kept (twice the memory
  // of a condensation) and released before the sampling; and the condensations at the
  // shifts in the band, samples of the remainder.
  void FindModes(std::vector<std::pair<double, Record>> &shifts);
  // The window of the modes: the band and a margin on either side (nondimensional ω).
  std::pair<double, double> ModesWindow() const;
  // The neighborhoods of the modes held apart where a mode's term exceeds a sample by more
  // than the sampling's tolerance over the modes': there its error takes the sample's past
  // the sampling's tolerance, so the sampling takes no sample there. After the first sample
  // (see ScaleRecord).
  std::vector<std::pair<double, double>> ModeNeighborhoods() const;
  // The modes of a model saved by a run with EnvironmentModesOnly, of this environment,
  // its excitations and ports, and a window covering this sweep's, with their couplings on
  // this interface (whose order follows the processes).
  void LoadModes(const std::string &path);
  void ScaleRecord(std::vector<std::complex<double>> &x, bool inverse);
  // Adaptive: sample the environment for the rational model, and check its passivity.
  void SampleEnvironment();
};

DrivenSubstructuredSweep::DrivenSubstructuredSweep(const IoData &iodata,
                                                   SpaceOperator &space_op,
                                                   bool adaptive_sweep)
  : iodata(iodata), space_op(space_op), port_excitations(space_op.GetPortExcitations()),
    omega_sample(iodata.solver.driven.sample_f), sub(*iodata.solver.substructuring),
    adaptive(adaptive_sweep), model_path(substructuring::SaveModelPath(iodata)),
    save(!model_path.empty()), comm(space_op.GetComm()), root(Mpi::Root(comm)),
    unit_GHz(iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
             (2 * std::numbers::pi)),
    fit(comm)
{
  // An exact sweep expands the environment's part of its solutions, an adaptive one needs
  // only the records: the environment's factors are discarded. A parallel ordering orders
  // the environment by nested dissection of its partition, over whose tree a hierarchical
  // condensation condenses it.
  ds = std::make_unique<DrivenSubstructure>(
      space_op, sub.region_attributes, sub.environment_attributes, sub.direct_solver,
      iodata.solver.linear.sym_factorization, !adaptive_sweep, sub.parallel_ordering,
      sub.condensation, sub.leaf_size, sub.compression_tol);
  ds->ShareOrder(order);
  nG = ds->GetInterface().size;
  MFEM_VERIFY(nG > 0, "The substructuring interface holds no unknowns, as of a region "
                      "enclosed by PEC: the region does not couple to the environment, so "
                      "solve it without \"Substructuring\"!");
  Mpi::Print("\nSubstructuring: |Γ| = {:d} interface unknowns\n", nG);
  for (const auto &[idx, spec] : port_excitations)
  {
    ex_idx.push_back(idx);
  }
  n = static_cast<int>(ex_idx.size());
  env_ports = EnvironmentPorts(iodata, *ds, env_port_attributes);
  first_freq = (iodata.solver.driven.restart - 1) / n;
  SetUpModel();
  np = static_cast<int>(env_ports.size());
  ne = static_cast<int>(model.excitations.size());
  // The modes are those of a quadratic eigenvalue problem, with lumped ports: not with wave
  // ports in the environment, whose modal terms and overlaps depend on the frequency, or
  // with second-order absorbing boundaries there.
  if (adaptive && sub.environment_modes)
  {
    modes = std::ranges::none_of(env_ports, [](int p) { return p < 0; }) &&
            EnvironmentModes::Quadratic(space_op, ds->GetInterface(), omega_sample[0]);
    if (!modes)
    {
      Mpi::Warning("The environment's modes are those of a quadratic eigenvalue problem, "
                   "without wave ports or second-order absorbing boundaries in the "
                   "environment: \"Solver.Substructuring.EnvironmentModes\" is not "
                   "used!\n");
    }
#if !defined(PALACE_WITH_SLEPC)
    // Saved modes are read without SLEPc, which only their search needs.
    else if (sub.environment_modes_file.empty())
    {
      modes = false;
      Mpi::Warning("The environment's modes need Palace built with SLEPc: "
                   "\"Solver.Substructuring.EnvironmentModes\" is not used!\n");
    }
#endif
  }
  // A compression's error moves each sharp pole of S_E by about as much: near a mode, a
  // compressed sample is off by about the tolerance over the distance to it, which the mode
  // held apart (the exact operator's) does not cancel.
  if (modes && sub.compression_tol > 0.0)
  {
    Mpi::Warning(
        "The environment's modes are held apart from samples of its condensation "
        "compressed within \"Solver.Substructuring.CompressionTol\" {:.1e}: near a "
        "sharp mode a compressed sample is off by about the tolerance over the "
        "distance to it, which the mode does not cancel, and the sampling can "
        "return there without converging (condense the environment exactly, "
        "\"CompressionTol\" 0, for sharp modes)!\n",
        sub.compression_tol);
  }
}

void DrivenSubstructuredSweep::SetUpModel()
{
  model.nG = nG;
  model.sig_w = SignatureWidth(space_op.GetNDSpace().Get());
  model.signatures =
      TrueDofSignatures(space_op.GetNDSpace().Get(), ds->GetInterface().index, nG);
  model.fp_centers = ds->FingerprintCenters();
  model.env_fp = ds->EnvironmentFingerprint(omega_sample[0]);
  ComplexVector b(space_op.GetNDSpace().GetTrueVSize());
  b.UseDevice(true);
  for (int k = 0; k < n; k++)
  {
    space_op.GetExcitationVector(ex_idx[k], omega_sample[0], b);
    CheckSource(k, b);
    const auto fp = ds->SourceFingerprint(b);
    ex_col.push_back(-1);
    if (fp[0] != 0.0)
    {
      ex_col.back() = static_cast<int>(model.excitations.size());
      model.excitations.push_back(ex_idx[k]);
      model.exc_fp.insert(model.exc_fp.end(), fp.begin(), fp.end());
    }
  }
  model.ports = env_ports;
  model.port_attributes = env_port_attributes;
  model.length_scale = iodata.model.Lc;
  if (adaptive)
  {
    const std::size_t n_init = iodata.solver.driven.prom_indices.size();
    MFEM_VERIFY(iodata.solver.driven.adaptive_max_size >= n_init,
                "Adaptive frequency sweep must sample at least " << n_init
                                                                 << " frequency points!");
    MFEM_VERIFY(sub.adaptive_max_samples >= n_init,
                "The adaptive sampling of the environment must sample at least "
                    << n_init
                    << " frequencies: raise "
                       "config[\"Solver\"][\"Substructuring\"][\"AdaptiveMaxSamples\"]!");
  }
  else
  {
    model.omega = omega_sample;
  }
  if (save)
  {
    Mpi::Print(" Saving the substructuring model to {} ({}{:d} frequencies, {:d} "
               "excitations with environment sources, {:d} environment ports)\n",
               model_path, adaptive ? "up to " : "",
               adaptive ? sub.adaptive_max_samples : omega_sample.size(),
               model.excitations.size(), env_ports.size());
    // The mesh of the region alone for online runs, its collar with the environment's
    // ports, and the record of the environment.
    std::vector<int> port_attrs;
    for (int p : env_ports)
    {
      if (p > 0)
      {
        for (const auto &elem : iodata.boundaries.lumpedport.at(p).elements)
        {
          port_attrs.insert(port_attrs.end(), elem.attributes.begin(),
                            elem.attributes.end());
        }
      }
      else
      {
        const auto &attrs = iodata.boundaries.waveport.at(-p).attributes;
        port_attrs.insert(port_attrs.end(), attrs.begin(), attrs.end());
      }
    }
    const auto &cracked = iodata.boundaries.cracked_attributes;
    model.region_mesh = ds->WriteRegionMesh(
        model_path, port_attrs, iodata.units.GetMeshLengthRelativeScale(), iodata.model.L0,
        std::vector<int>(cracked.begin(), cracked.end()));
    model.environment =
        EnvironmentRecord::Make(space_op.GetNDSpace().GetParMesh(),
                                sub.environment_attributes, *iodata.resolved_config);
  }
  if (save && first_freq > 0)
  {
    // A restarted sweep continues the saved model, from its records before the restart.
    DrivenSubstructureModel saved;
    saved.ReadHeader(model_path, comm);
    double tol = 1.0e-10;
    for (int ex : model.excitations)
    {
      tol = std::max(tol, SourceTol(ex));
    }
    int nrec = root ? saved.NumRecords(model_path) : 0;
    Mpi::Broadcast(1, &nrec, 0, comm);
    MFEM_VERIFY(model.SameHeader(saved, tol) && nrec >= static_cast<int>(first_freq),
                "The substructuring model \""
                    << model_path
                    << "\" does not continue this sweep: a restarted offline sweep needs "
                       "the model it saved before the restart (in the same "
                       "configuration, on as many processes)!");
    if (root)
    {
      model.TruncateRecords(model_path, static_cast<int>(first_freq));
    }
    Mpi::Print(" Continuing the substructuring model from its first {:d} records\n",
               first_freq);
  }
  else if (save && root)
  {
    model.WriteHeader(model_path);
  }
}

// The tolerance of an excitation's source fingerprint: the modes of the environment's
// wave ports, and so their sources, are reproducible to their eigensolver tolerance over
// the spectral gap only.
double DrivenSubstructuredSweep::SourceTol(int ex) const
{
  return SourceTolerance(iodata, port_excitations, env_ports, ex);
}

// The sources of a model's excitations lie away from Γ (as the lumped ports do).
void DrivenSubstructuredSweep::CheckSource(int k, const ComplexVector &b) const
{
  MFEM_VERIFY(!ds->OnInterface(b),
              "Excitation " << ex_idx[k]
                            << " has sources on the substructuring interface: a saved "
                               "driven model, or an adaptive sweep, needs the sources "
                               "(surface currents, current dipoles) away from it!");
}

// The record alone, from the environment (not factoring the region): the sources b_k of
// the excitations with environment sources and the functionals l_j of the environment's
// ports border its system, so that its partial factorization gives S_E with the condensed
// sources g_k and functionals h_j, and the pairings c_jk = l_j^T A_EE^-1 b_E,k (Γ held at
// 0), since l_j^T u_k = c_jk + h_j^T u_Γ,k.
EnvironmentModes::VectorFunction DrivenSubstructuredSweep::Vectors(double omega)
{
  return [this, omega](int k, ComplexVector &y)
  {
    if (k < ne)
    {
      space_op.GetExcitationVector(model.excitations[k], omega, y);
      return;
    }
    const int p = env_ports[k - ne];
    y = (p > 0) ? VoltageFunctional(space_op, p)
                : WaveOverlapFunctional(space_op, -p, omega);
  };
}

DrivenSubstructureModel::Record
DrivenSubstructuredSweep::CondensedEnvironment(double omega,
                                               DrivenSubstructure &substructure)
{
  substructure.Condense(omega, ne + np, Vectors(omega));
  auto [red, pairings] = substructure.TakeBorder();
  DrivenSubstructureModel::Record rec;
  rec.S = substructure.TakeSchur();
  if (root)
  {
    const std::size_t m = static_cast<std::size_t>(ne) + np;
    const auto split = red.begin() + static_cast<std::ptrdiff_t>(nG) * ne;
    rec.g.assign(red.begin(), split);
    rec.h.assign(split, red.end());
    rec.c.resize(static_cast<std::size_t>(np) * ne);
    for (int e = 0; e < ne; e++)
    {
      for (int j = 0; j < np; j++)
      {
        rec.c[static_cast<std::size_t>(e) * np + j] = pairings[e * m + ne + j];
      }
    }
  }
  return rec;
}

void DrivenSubstructuredSweep::ScaleRecord(std::vector<std::complex<double>> &x,
                                           bool inverse)
{
  // The parts of a sample on this process: its share of S_E, then on root g, h and c.
  const auto sz = model.PartSizes();
  const std::size_t rest = root ? sz[1] + sz[2] + sz[3] : 0;
  const std::array<std::size_t, 5> off = {0, x.size() - rest,
                                          x.size() - rest + (root ? sz[1] : 0),
                                          x.size() - (root ? sz[3] : 0), x.size()};
  if (part_scale.empty())
  {
    std::array<double, 4> nrm = {};
    for (std::size_t p = 0; p < nrm.size(); p++)
    {
      for (std::size_t q = off[p]; q < off[p + 1]; q++)
      {
        nrm[p] += std::norm(x[q]);
      }
    }
    Mpi::GlobalSum(static_cast<int>(nrm.size()), nrm.data(), comm);
    for (double v : nrm)
    {
      part_scale.push_back((v > 0.0) ? 1.0 / std::sqrt(v) : 1.0);
    }
  }
  for (std::size_t p = 0; p < part_scale.size(); p++)
  {
    const double c = inverse ? 1.0 / part_scale[p] : part_scale[p];
    for (std::size_t q = off[p]; q < off[p + 1]; q++)
    {
      x[q] *= c;
    }
  }
}

std::pair<double, double> DrivenSubstructuredSweep::ModesWindow() const
{
  const double w0 = omega_sample.front(), w1 = omega_sample.back(),
               margin = kModeMargin * (w1 - w0);
  return {std::max(w0 - margin, 0.5 * w0), w1 + margin};
}

void DrivenSubstructuredSweep::LoadModes(const std::string &path)
{
  const auto [lo, hi] = ModesWindow();
  DrivenSubstructureModel saved;
  saved.ReadModes(path, comm);
  // The fingerprints are of the first frequency of the band, which is then the same.
  constexpr double tol = 1.0e-10;
  const double w0 = omega_sample.front();
  MFEM_VERIFY(std::abs(saved.modal.band_lo - w0) <= tol * w0,
              fmt::format("The saved environment's modes \"{}\" are of a sweep from {:.6e} "
                          "GHz, this one is from {:.6e} GHz: save them again for its band, "
                          "with config[\"Solver\"][\"Substructuring\"]["
                          "\"EnvironmentModesOnly\"]!",
                          path, saved.modal.band_lo * unit_GHz, w0 * unit_GHz));
  auto differs = [&](const char *what)
  {
    return fmt::format("The {} differ from those of the saved environment's modes \"{}\": "
                       "save them again for this run, with "
                       "config[\"Solver\"][\"Substructuring\"][\"EnvironmentModesOnly\"]!",
                       what, path);
  };
  MFEM_VERIFY(DrivenSubstructureModel::SameEnvironment(model.env_fp, saved.env_fp),
              differs("environment's materials and boundaries"));
  MFEM_VERIFY(saved.ports == model.ports && saved.port_attributes == model.port_attributes,
              differs("environment's ports"));
  bool same = (saved.excitations == model.excitations);
  for (std::size_t e = 0; same && e < model.excitations.size(); e++)
  {
    const std::size_t k = DrivenSubstructureModel::kSourceFp * e;
    same = DrivenSubstructureModel::SameSource(
        model.exc_fp.data() + k, saved.exc_fp.data() + k, SourceTol(model.excitations[e]));
  }
  MFEM_VERIFY(same, differs("environment's sources"));
  MFEM_VERIFY(
      saved.modal.lo <= lo * (1.0 + tol) && saved.modal.hi >= hi * (1.0 - tol),
      fmt::format("The saved environment's modes \"{}\" are of {:.6e}–{:.6e} GHz, "
                  "short of this sweep's {:.6e}–{:.6e} GHz: save them again for its "
                  "band, with "
                  "config[\"Solver\"][\"Substructuring\"][\"EnvironmentModesOnly\"]!",
                  path, saved.modal.lo * unit_GHz, saved.modal.hi * unit_GHz, lo * unit_GHz,
                  hi * unit_GHz));
  auto matched = (saved.nG == nG)
                     ? MatchSignatureBasis(model.signatures, saved.signatures, saved.sig_w)
                     : std::nullopt;
  MFEM_VERIFY(matched, InterfaceDiffersMessage(
                           model.signatures, model.sig_w, saved.signatures, saved.sig_w,
                           iodata.units.GetMeshLengthRelativeScale(), path));
  // The modes of the window, their couplings mapped to this interface.
  const auto &m = saved.modal;
  for (std::size_t q = 0; q < m.Size(); q++)
  {
    const double f = m.lambda[q].imag();
    if (f < lo || f > hi)
    {
      continue;
    }
    model.modal.lambda.push_back(m.lambda[q]);
    model.modal.u.push_back(matched->DualRows(m.u[q], 1));
    model.modal.src.insert(model.modal.src.end(), m.src.begin() + q * ne,
                           m.src.begin() + (q + 1) * ne);
    model.modal.port.insert(model.modal.port.end(), m.port.begin() + q * np,
                            m.port.begin() + (q + 1) * np);
  }
  model.modal.lo = lo;
  model.modal.hi = hi;
  model.modal.band_lo = w0;
  model.modal.band_hi = omega_sample.back();
  model.modal.reach = std::min(saved.modal.reach, hi);
  model.modal.tol = saved.modal.tol;
  Mpi::Print(" {:d} modes held apart from the rational model, read from \"{}\"\n",
             model.modal.Size(), path);
  if (model.modal.reach < hi * (1.0 - tol))
  {
    Mpi::Warning("The environment's modes held apart from its rational model, as saved, "
                 "stop at {:.6e} GHz, below {:.6e} GHz: the rational model holds those "
                 "above!\n",
                 model.modal.reach * unit_GHz, hi * unit_GHz);
  }
  const double mode_tol = kModeTolFactor * iodata.solver.driven.adaptive_tol;
  if (saved.modal.tol > mode_tol * (1.0 + tol))
  {
    Mpi::Warning("The saved environment's modes were found to {:.1e}, short of this "
                 "sweep's {:.1e} (a ten-thousandth of \"AdaptiveTol\"): the sampling may "
                 "take more samples near them!\n",
                 saved.modal.tol, mode_tol);
  }
  std::vector<double> f;
  for (const auto &lambda : model.modal.lambda)
  {
    f.push_back(lambda.imag());
  }
  if (!f.empty())
  {
    utils::PrettyPrint(f, unit_GHz, " Frequencies of the modes (GHz):");
  }
}

void DrivenSubstructuredSweep::FindModes(std::vector<std::pair<double, Record>> &shifts)
{
  const auto [lo, hi] = ModesWindow();
  model.modal.lo = lo;
  model.modal.hi = hi;
  EnvironmentModes::Options opts;
  opts.num_modes = kModesPerShift;
  opts.max_it = kModeRestarts;
  opts.tol = kModeTolFactor * iodata.solver.driven.adaptive_tol;
  opts.loose_q = kModeMinQ;
  opts.loose_ratio = std::max(1.0, kModeLooseTol / opts.tol);
  opts.min_q = kModeRegionMinQ;
  opts.verbose = iodata.problem.verbose;
  Mpi::Print(" The environment's modes held on Γ in {:.6e}–{:.6e} GHz, of quality factor "
             "{:g} or more, apart from the rational model:\n",
             lo * unit_GHz, hi * unit_GHz, kModeMinQ);
  // The shifts go up through the window, never at a mode found (a sharp mode there would
  // leave the shifted system nearly singular).
  const double tol = EnvironmentModes::kClusterTol, step = (hi - lo) / kModeShifts;
  double shift = lo, done = lo * (1.0 - tol), bottom = 0.0;
  bool covered = false;
  int k = 0;
  for (; k < kModeShifts && !covered && shift <= hi; k++)
  {
    DrivenSubstructure at(space_op, sub.region_attributes, sub.environment_attributes,
                          sub.direct_solver, iodata.solver.linear.sym_factorization, true,
                          sub.parallel_ordering, sub.condensation, sub.leaf_size,
                          sub.compression_tol);
    at.ShareOrder(order);
    auto rec = CondensedEnvironment(shift, at);
    // The region searched from just below the mode under the shift: the modes there, found
    // again, cannot stall the convergence of those above it.
    opts.bottom = bottom;
    EnvironmentModes::Statistics stats;
    const auto found = at.Modes(shift, opts, Vectors(shift), ne + np, &stats);
    // The modes nearest a shift converge first: one that found all the modes asked for may
    // have cut a repeated eigenvalue at the top, which the next finds whole; one stopped by
    // its restarts found all those from it to the highest. The next shift goes between the
    // highest and the next lower mode, or a step above a single one.
    std::vector<double> f;
    for (const auto &mode : found)
    {
      f.push_back(mode.lambda.imag());
    }
    const double top = f.empty() ? shift : *std::ranges::max_element(f);
    const bool full = (found.size() >= static_cast<std::size_t>(opts.num_modes));
    covered = (top >= hi);
    double below = done, second = -1.0;
    for (double x : f)
    {
      if (x < top * (1.0 - tol))
      {
        below = std::max(below, x);
        second = std::max(second, x);
      }
    }
    const double upto = covered ? hi : (full ? below : top);
    int kept = 0;
    for (std::size_t q = 0; q < found.size(); q++)
    {
      const double q_mode =
          std::abs(found[q].lambda) / (2.0 * std::abs(found[q].lambda.real()));
      if (f[q] > done * (1.0 + tol) && f[q] >= lo && f[q] <= upto && q_mode >= kModeMinQ)
      {
        model.modal.Add(found[q], shift, ne, ds->GetInterface(), comm);
        kept++;
      }
    }
    Mpi::Print("  Shift {:.6e} GHz: {:d} modes found, {:d} kept, in {:.1f} s ({:d} solves, "
               "{:d} FGMRES iterations)\n",
               shift * unit_GHz, found.size(), kept, stats.seconds, stats.solves,
               stats.iterations);
    // EXPERIMENT, not for commit: "STRUMPACKCompressionType": "HSS" keeps every shift.
    if ((shift >= omega_sample.front() && shift <= omega_sample.back()) ||
        iodata.solver.linear.strumpack_compression_type == SparseCompression::HSS)
    {
      shifts.emplace_back(shift, std::move(rec));
    }
    done = std::max(done, upto);
    const double next = (second > shift) ? 0.5 * (second + top) : top + step;
    bottom = ((second > shift) ? second : top) * (1.0 - kModeBottomGap);
    shift = std::max(next, shift + 1.0e-3 * (hi - lo));
  }
  model.modal.band_lo = omega_sample.front();
  model.modal.band_hi = omega_sample.back();
  model.modal.reach = covered ? hi : done;
  model.modal.tol = opts.tol;
  if (!covered)
  {
    Mpi::Warning(
        "The environment's modes held apart from its rational model stop at {:.6e} "
        "GHz, below {:.6e} GHz, after {:d} shifts: the rational model holds those "
        "above!\n",
        done * unit_GHz, hi * unit_GHz, k);
  }
  Mpi::Print(" {:d} modes held apart from the rational model\n", model.modal.Size());
  std::vector<double> f;
  for (const auto &lambda : model.modal.lambda)
  {
    f.push_back(lambda.imag());
  }
  if (!f.empty())
  {
    utils::PrettyPrint(f, unit_GHz, " Frequencies of the modes (GHz):");
  }
}

std::vector<std::pair<double, double>> DrivenSubstructuredSweep::ModeNeighborhoods() const
{
  // A mode's term at ω, in the scales of the samples: 1 / |iω - λ| times the norms of the
  // lower triangle of u uᵀ, of u srcᵀ and u portᵀ, and of port srcᵀ.
  const auto &modal = model.modal;
  const std::size_t ne = model.excitations.size(), np = model.ports.size();
  const double ratio = modal.tol / iodata.solver.driven.adaptive_tol;
  std::vector<std::pair<double, double>> near;
  for (std::size_t m = 0; m < modal.Size() && ratio > 0.0; m++)
  {
    double u2 = 0.0, u4 = 0.0, s2 = 0.0, p2 = 0.0;
    for (const auto &c : modal.u[m])
    {
      u2 += std::norm(c);
      u4 += std::norm(c) * std::norm(c);
    }
    for (std::size_t e = 0; e < ne; e++)
    {
      s2 += std::norm(modal.src[m * ne + e]);
    }
    for (std::size_t j = 0; j < np; j++)
    {
      p2 += std::norm(modal.port[m * np + j]);
    }
    const std::array<double, 4> parts = {0.5 * (u2 * u2 + u4), u2 * s2, u2 * p2, s2 * p2};
    double n2 = 0.0;
    for (std::size_t p = 0; p < parts.size(); p++)
    {
      n2 += part_scale[p] * part_scale[p] * parts[p];
    }
    const double r = ratio * std::sqrt(n2), a = std::abs(modal.lambda[m].real());
    // EXPERIMENT, not for commit: the calibration of the neighborhoods.
    Mpi::Print(
        "  EXP mode {:.6e} GHz: radius {:.3e}, half-width {:.3e} (relative {:.3e})\n",
        modal.lambda[m].imag() * unit_GHz, r, a, r / modal.lambda[m].imag());
    if (r > a)
    {
      const double d = std::sqrt(r * r - a * a), w = modal.lambda[m].imag();
      near.emplace_back(w - d, w + d);
    }
  }
  return near;
}

void DrivenSubstructuredSweep::SampleEnvironment()
{
  BlockTimer bt(Timer::KSP);
  const double tol = iodata.solver.driven.adaptive_tol;
  const std::size_t max_samples = sub.adaptive_max_samples,
                    memory_size = iodata.solver.driven.adaptive_memory;
  Mpi::Print("\nAdaptive sampling of the condensed environment (tol = {:.3e}, at most "
             "{:d} frequencies):\n",
             tol, max_samples);
  model.tol = tol;
  // The bytes of a sample on this process, which the fit holds, as of the first.
  long sample_bytes = 0;
  // The environment's modes, which the records then exclude, and the condensations at their
  // shifts, those in the band samples of the remainder.
  std::vector<std::pair<double, Record>> shifts;
  if (modes)
  {
    if (sub.environment_modes_file.empty())
    {
      FindModes(shifts);
    }
    else
    {
      LoadModes(sub.environment_modes_file);
    }
    if (save && root)
    {
      model.WriteModes(model_path);
      model.WriteHeader(model_path, false);
    }
  }
  // The modes alone, for a sampling on fewer processes (see
  // SubstructuringData::environment_modes_only).
  if (sub.environment_modes_only)
  {
    MFEM_VERIFY(modes, "\"Solver.Substructuring.EnvironmentModesOnly\" saves the "
                       "environment's modes, which this run does not find (see the warning "
                       "above)!");
    Mpi::Print(" The environment's modes are saved in \"{}\", for an offline adaptive "
               "sweep with \"Solver.Substructuring.EnvironmentModesFile\"\n",
               model_path);
    return;
  }
  const double w_lo = omega_sample.front(), w_hi = omega_sample.back();
  // The relative error of the rational model at a new sample (its record, less the modal
  // part), before adding it.
  auto add = [&](double omega, Record rec)
  {
    model.AddModalPart(omega, -1.0, rec, comm);
    if (save)
    {
      model.AppendRecord(model_path, rec, comm);
    }
    auto x = DrivenSubstructureModel::Flatten(std::move(rec));
    sample_bytes = static_cast<long>(x.size() * sizeof(std::complex<double>));
    ScaleRecord(x, false);
    double err = std::numeric_limits<double>::infinity();
    if (fit.Samples().size() >= 2)
    {
      const auto y = fit.Evaluate(omega);
      std::array<double, 2> dm = {0.0, 0.0};
      for (std::size_t q = 0; q < x.size(); q++)
      {
        dm[0] += std::norm(y[q] - x[q]);
        dm[1] += std::norm(x[q]);
      }
      Mpi::GlobalSum(2, dm.data(), comm);
      err = std::sqrt(dm[0] / dm[1]);
    }
    fit.AddSample(omega, x);
    model.weights = fit.Weights();
    model.omega.push_back(omega);
    // A saved model is one stopped here, until the sampling ends.
    model.converged = false;
    model.error = err;
    if (save && root)
    {
      model.WriteHeader(model_path, false);
    }
    return err;
  };
  auto sample = [&](double omega) { return add(omega, CondensedEnvironment(omega, *ds)); };
  std::vector<double> errors;
  for (auto i : iodata.solver.driven.prom_indices)
  {
    errors.push_back(sample(omega_sample[i]));
  }
  // The errors of the end points, and of the shifts' samples, are not estimates.
  errors[0] = errors[1] = std::numeric_limits<double>::infinity();
  for (auto &[omega, rec] : shifts)
  {
    add(omega, std::move(rec));
    errors.push_back(std::numeric_limits<double>::infinity());
  }
  std::size_t memory = 0;
  for (auto it = errors.rbegin(); it != errors.rend() && *it < tol; ++it)
  {
    memory++;
  }
  // Whether another sample fits in the memory of the nodes, its condensation peaking as the
  // last one did, with all the records so far, and its record added.
  bool out_of_memory = false;
  auto room = [&]()
  {
    out_of_memory = !memory_reporting::NodeMemoryAllows(
        sample_bytes, memory_reporting::kNodeMemoryFraction, comm);
    return !out_of_memory;
  };
  // The regions of the band where the samples are not accurate to the tolerance, on root,
  // which chooses the samples (see SampleAccuracy): the sampling samples them no more.
  SampleAccuracy accuracy(tol, omega_sample.front(), omega_sample.back());
  // EXPERIMENT, not for commit: "STRUMPACKCompressionTol": 0.25 keeps no neighborhoods out.
  const auto near = (modes && iodata.solver.linear.strumpack_lr_tol != 0.25)
                        ? ModeNeighborhoods()
                        : std::vector<std::pair<double, double>>{};
  if (!near.empty())
  {
    double widest = 0.0;
    for (const auto &[lo, hi] : near)
    {
      widest = std::max(widest, hi - lo);
    }
    Mpi::Print(
        " No samples near {:d} of the modes held apart, within {:.1e} of the band at "
        "most\n",
        near.size(), widest / (w_hi - w_lo));
  }
  auto near_mode = [&near](double x)
  {
    return std::ranges::any_of(near,
                               [x](const auto &n) { return x > n.first && x < n.second; });
  };
  bool exhausted = false;
  while (model.omega.size() < max_samples && memory < memory_size && room())
  {
    double omega = 0.0;
    if (root)
    {
      omega =
          (accuracy.Limits() || modes)
              ? fit.FindMaxError(
                    [&](double x)
                    {
                      return x < w_lo || x > w_hi || accuracy.Excludes(x) || near_mode(x);
                    })
              : fit.FindMaxError();
    }
    Mpi::Broadcast(1, &omega, 0, comm);
    if (std::isnan(omega))
    {
      exhausted = true;
      break;
    }
    errors.push_back(sample(omega));
    if (root)
    {
      accuracy.Add(omega, errors.back());
    }
    memory = (errors.back() < tol) ? memory + 1 : 0;
    Mpi::Print(" Greedy iteration {:d}: ω* = {:.6e} GHz, error = {:.3e}, memory = "
               "{:d}/{:d}\n",
               model.omega.size() - iodata.solver.driven.prom_indices.size(),
               omega * unit_GHz, errors.back(), memory, memory_size);
  }
  const bool converged = (memory >= memory_size);
  const double error = errors.back();
  Mpi::Print("\nAdaptive sampling{} {:d} frequency samples: error = {:.3e}, tol = {:.3e}, "
             "memory = {:d}/{:d}\n",
             converged       ? " converged with"
             : exhausted     ? " stopped, the rest of the band limited by its samples, at"
             : out_of_memory ? " stopped for the memory of the nodes at"
                             : " reached maximum",
             model.omega.size(), error, tol, memory, memory_size);
  if (!converged && !exhausted)
  {
    Mpi::Warning("The rational environment model did not converge: its sampling stopped at "
                 "{:d} frequencies{}, with an error of {:.3e} at the last for "
                 "\"AdaptiveTol\" {:.3e}, so that the results between them are "
                 "unreliable. {}, or narrow the band!\n",
                 model.omega.size(),
                 out_of_memory ? ", as another would not fit in the memory of the nodes"
                               : " (config[\"Solver\"][\"Substructuring\"]"
                                 "[\"AdaptiveMaxSamples\"])",
                 error, tol, out_of_memory ? "Run on more nodes" : "Raise it");
  }
  // Passivity between the samples, tested by Cholesky factorizations: the least eigenvalue
  // of Im S_E at a midpoint is to be no lower than at the samples beside it, which is zero
  // for a passive environment and can be negative for one that is not, as with a
  // second-order absorbing boundary. A violation beyond the tolerance adds a sample where
  // it is largest. The tests run on a grid of the processes, from the shares of S_E.
  const BlockCyclicGrid grid(comm, nG);
  double passivity = 0.0;               // the least violation, relative (0: none)
  std::map<double, double> at_samples;  // the least eigenvalue at a sample, at most 0
  // S_E at ω, the rational model's remainder with the modal part.
  auto full = [&](double omega)
  {
    Record r;
    r.S = fit.Evaluate(omega);
    if (modes)
    {
      ScaleRecord(r.S, true);
      const auto [e0, e1] = TriangleShare(nG, comm);
      r.S.resize(e1 - e0);
      model.AddModalPart(omega, 1.0, r, comm);
    }
    return std::move(r.S);
  };
  auto sample_passivity = [&](double omega)
  {
    auto [it, added] = at_samples.try_emplace(omega, 0.0);
    if (added)
    {
      const auto x = full(omega);
      it->second = std::min(0.0, DrivenSubstructureModel::Passivity(x.data(), nG, grid));
    }
    return it->second;
  };
  while (true)
  {
    double at = 0.0;
    passivity = 0.0;
    auto z = model.omega;
    std::ranges::sort(z);
    for (std::size_t j = 0; j + 1 < z.size(); j++)
    {
      const double mid = 0.5 * (z[j] + z[j + 1]);
      if (mid < w_lo || mid > w_hi)
      {
        continue;
      }
      const auto x = full(mid);
      if (!DrivenSubstructureModel::Passive(x.data(), nG, tol, grid))
      {
        const double p = DrivenSubstructureModel::Passivity(x.data(), nG, grid) -
                         std::min(sample_passivity(z[j]), sample_passivity(z[j + 1]));
        if (p < passivity)
        {
          passivity = p;
          at = mid;
        }
      }
    }
    if (passivity >= -tol || model.omega.size() >= max_samples || !room())
    {
      break;
    }
    errors.push_back(sample(at));
    if (root)
    {
      accuracy.Add(at, errors.back());
    }
    Mpi::Print(" Passivity sample: ω = {:.6e} GHz (least eigenvalue of Im S_E / ‖S_E‖ "
               "{:.3e} below its samples'), error = {:.3e}\n",
               at * unit_GHz, passivity, errors.back());
  }
  if (passivity < -tol)
  {
    Mpi::Warning("The rational environment model is not passive between its samples "
                 "(least eigenvalue of Im S_E / ‖S_E‖ {:.3e} below the samples'): {}!\n",
                 passivity,
                 out_of_memory ? "run on more nodes"
                               : "raise config[\"Solver\"][\"Substructuring\"]"
                                 "[\"AdaptiveMaxSamples\"]");
  }
  else
  {
    Mpi::Print(" Passive between the samples: least eigenvalue of Im S_E / ‖S_E‖ above "
               "the samples' less {:.3e}\n",
               tol);
  }
  // The regions where the samples limit the model, which its sampling sampled no more.
  model.limited = root ? accuracy.Limited() : std::vector<double>{};
  int num_limited = static_cast<int>(model.limited.size());
  Mpi::Broadcast(1, &num_limited, 0, comm);
  model.limited.resize(num_limited);
  Mpi::Broadcast(num_limited, model.limited.data(), 0, comm);
  if (num_limited > 0)
  {
    // What limits the samples there: a compressed condensation's error, which the poles
    // amplify; else the terms of the modes held apart, of nearly equal ones off by the
    // mixing of their eigenvectors within the eigensolve's tolerance; else rounding.
    const char *why =
        (sub.compression_tol > 0.0)
            ? "condensing the environment exactly "
              "(config[\"Solver\"][\"Substructuring\"][\"CompressionTol\"] 0) makes them "
              "more so"
        : (model.modal.Size() > 0)
            ? "the environment's modes held apart there limit them, nearly equal ones "
              "leaving their terms off by the mixing of their eigenvectors within "
              "the tolerance of their eigensolve"
            : "the rounding of the condensation, which the poles there amplify, "
              "limits them";
    Mpi::Warning("The samples of the rational environment model are not accurate to "
                 "\"AdaptiveTol\" {:.3e} in {:d} regions of the band, where its sampling "
                 "took them again and again without its error falling: {} GHz (the least "
                 "error of their samples). The results there are as accurate as those "
                 "samples: {}!\n",
                 tol, num_limited / 3, LimitedRegions(model.limited, unit_GHz), why);
  }
  utils::PrettyPrint(model.omega, unit_GHz, " Sampled frequencies (GHz):");
  utils::PrettyPrint(errors, 1.0, " Sample errors:");
  model.converged = converged;
  model.error = error;
  model.passivity = passivity;
  if (save && root)
  {
    model.WriteHeader(model_path, false);
  }
}
std::unique_ptr<EnvironmentOperator> DrivenSubstructuredSweep::SampleModel()
{
  SampleEnvironment();
  if (sub.environment_modes_only)
  {
    return nullptr;
  }
  // The region is factored without the environment's factorization, against the samples
  // as recorded, one at a time, each process with its part, which the model then holds:
  // the fit is no longer needed.
  ds.reset();
  auto env = std::make_unique<EnvironmentOperator>(iodata, space_op, model,
                                                   [this](std::size_t j)
                                                   {
                                                     auto x = fit.Sample(j);
                                                     ScaleRecord(x, true);
                                                     return x;
                                                   });
  fit = BarycentricInterpolant(comm);
  return env;
}

std::unique_ptr<EnvironmentOperator>
DrivenSubstructuredSweep::ExactModel(const std::shared_ptr<DrivenSubstructuredSweep> &self)
{
  return std::make_unique<EnvironmentOperator>(
      self->iodata, self->space_op, self->model,
      [self](std::size_t j)
      {
        BlockTimer bt(Timer::KSP);
        auto rec = self->CondensedEnvironment(self->omega_sample[j], *self->ds);
        if (self->save)
        {
          self->model.AppendRecord(self->model_path, rec, self->comm);
        }
        return DrivenSubstructureModel::Flatten(std::move(rec));
      },
      [self](int excitation_idx, double omega, ComplexVector &E)
      {
        // The excitation of the full problem, with its sources in the environment.
        ComplexVector b;
        self->space_op.GetExcitationVector(excitation_idx, omega, b);
        self->ds->ExpandEnvironment(b, E);
      });
}

}  // namespace

std::unique_ptr<EnvironmentOperator> ExactEnvironmentModel(const IoData &iodata,
                                                           SpaceOperator &space_op)
{
  return DrivenSubstructuredSweep::ExactModel(
      std::make_shared<DrivenSubstructuredSweep>(iodata, space_op, false));
}

std::unique_ptr<EnvironmentOperator> SampleEnvironmentModel(const IoData &iodata,
                                                            SpaceOperator &space_op)
{
  return DrivenSubstructuredSweep(iodata, space_op, true).SampleModel();
}

}  // namespace palace
