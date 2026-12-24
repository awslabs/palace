// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SUBSTRUCTURING_SOLVER_IMPL_HPP
#define PALACE_MODELS_SUBSTRUCTURING_SOLVER_IMPL_HPP

#include "models/substructuringsolver.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <set>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "fem/substructure.hpp"
#include "fem/substructuremesh.hpp"
#include "fem/substructuremodel.hpp"
#include "linalg/blockcyclic.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/schurfactory.hpp"
#include "linalg/schursolver.hpp"
#include "linalg/vector.hpp"
#include "models/curlcurloperator.hpp"
#include "models/laplaceoperator.hpp"
#include "models/regionsolver.hpp"
#include "models/superconductorsheetoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{

class SideSystem;

namespace substructuring
{

// A materialized interface operator (S_E, S^K or S^Kin), on a grid, applied to the
// interface entries of true-DOF vectors (index: the index in Gamma of each true DOF, -1 off
// it): the interface vector is summed onto
// every process, each process of the grid multiplies its local part, and the products are
// summed. The operator is 0 off the interface.
class MaterializedDtN : public mfem::Operator
{
public:
  MaterializedDtN(const BlockCyclicGrid &grid, const std::vector<double> &local,
                  const std::vector<int> &index)
    : mfem::Operator(static_cast<int>(index.size())), grid(grid), local(local),
      index(index), xg(grid.Size()), yg(grid.Size())
  {
  }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override
  {
    MPI_Comm comm = grid.GetComm();
    const double *xx = x.HostRead();
    std::fill(xg.begin(), xg.end(), 0.0);
    for (int i = 0; i < height; i++)
    {
      if (index[i] >= 0)
      {
        xg[index[i]] = xx[i];
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, xg.data(), grid.Size(), MPI_DOUBLE, MPI_SUM, comm);
    std::fill(yg.begin(), yg.end(), 0.0);
    const std::size_t lld = grid.LeadingDim();
    for (int jl = 0; jl < grid.LocalCols(); jl++)
    {
      const double xj = xg[grid.GlobalCol(jl)];
      for (int il = 0; il < grid.LocalRows(); il++)
      {
        yg[grid.GlobalRow(il)] += local[il + lld * jl] * xj;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, yg.data(), grid.Size(), MPI_DOUBLE, MPI_SUM, comm);
    double *yy = y.HostWrite();
    for (int i = 0; i < height; i++)
    {
      yy[i] = (index[i] >= 0) ? yg[index[i]] : 0.0;
    }
  }

private:
  const BlockCyclicGrid &grid;
  const std::vector<double> &local;
  const std::vector<int> &index;
  mutable std::vector<double> xg, yg;
};

}  // namespace substructuring

// Region/environment operators are those of Palace's regular solve, restricted to the
// domains of each side; the interface is identified in true-DOF space and the environment
// condensed onto it (a distributed dense DtN).
struct SubstructuringSolver::Impl
{
  const IoData &iodata;
  Mesh &mesh;
  mfem::ParMesh &parent;
  bool magnetostatic;
  // The head of a model, from rank 0: its format version (-1: the file cannot be read, 0:
  // not a model; a container of another version reads as another version), order,
  // interface size, signature type and width (0: another version, or an incomplete model),
  // its records, the interface signatures, the position of S_E, the record of the
  // environment, magnetostatic regularization, and sides of the sheet faces on Gamma (0 or
  // empty: not saved). Collective.
  struct SavedHead
  {
    int version = -1, order = 0, nG = 0, sig_type = 0, width = 0;
    substructuring::ModelFile file;
    std::vector<double> sig;
    EnvironmentRecord environment;
    double regularization = 0.0;
    std::vector<double> sheet_sides;
    long long S_pos = 0;
  };
  static SavedHead ReadSavedHead(const std::string &path, MPI_Comm comm);
  // The head of the model of an online run, checked against the run (empty offline).
  // Collective.
  static SavedHead ReadOnlineHead(const IoData &iodata, bool magnetostatic, MPI_Comm comm);
  SavedHead saved;
  // Online on a mesh of the region alone, read with the model's collar (see
  // AddModelCollar): Γ also holds the region's DOFs on Γ's faces at the saved interface
  // DOFs, and the environment is that of the model.
  bool region_only;
  // The operator of the regular electrostatic or magnetostatic solve on the finest mesh,
  // which assembles the operators of the sides (see GetTerm), and its (unbroken)
  // finite element space.
  std::unique_ptr<LaplaceOperator> laplace_op;
  std::unique_ptr<CurlCurlOperator> curlcurl_op;
  FiniteElementSpace &parent_space;
  mfem::ParFiniteElementSpace &parent_fes;
  // Magnetostatics with two-sided superconductor films: the solution space of the operator,
  // broken across the films, on which the operators and true-DOF vectors act (see
  // SolutionSpace()), its maps to the parent true DOFs, and the parent true DOF of each of
  // its true DOFs.
  const FiniteElementSpace *broken = nullptr;
  std::unique_ptr<mfem::HypreParMatrix> first_version, all_versions;
  std::vector<int> version_parent;
  int nt;

  std::unique_ptr<mfem::HypreParMatrix> A_region;
  mfem::Array<int> ra_arr, ea_arr;
  // The grid of Gamma, of S_E, S^K and S^Kin and of the dense interface system of the
  // region solve, and the region solver.
  std::unique_ptr<BlockCyclicGrid> gamma_grid;
  std::unique_ptr<RegionSolver<double>> region_solver;
  // Local true DOFs: region-free (the region solve), of region elements (where the region
  // operators act), and interface.
  mfem::Array<int> rf_idx, rc_idx, gamma_idx;
  // The environment's side (its interior and Gamma) with Gamma as the Schur variables,
  // which gives S_E and every environment interior solve (kept by CondenseWithModes, the
  // terminals' loads bordering it, for its interior solves only), and how the environment
  // was condensed.
  std::unique_ptr<SchurFactorization<double>> env_schur;
  std::string env_factorization;
  // The step of the complex step (see CondenseWithEnergy): the terms in its square are
  // far below rounding, and the imaginary parts far above the smallest doubles.
  static constexpr double kComplexStep = 1.0e-20;
  // Relative tolerance of the fingerprint checks of a saved model: the fingerprints are
  // sums over elements, which the partition changes by rounding only.
  static constexpr double kFingerprintTol = 1.0e-9;
  // Region energy operator: the solve operator (electrostatics), the volume terms
  // (magnetostatics).
  std::unique_ptr<mfem::HypreParMatrix> A_region_energy;
  mfem::HypreParMatrix *K_region_e = nullptr;
  // The interface (the classes of the true DOFs and the global order of Gamma), and the
  // region-free true DOFs (the region interior and Gamma).
  SubstructureInterface iface;
  std::vector<char> is_region_free;
  mfem::Array<int> dbc_tdofs;
  std::vector<char> env_dbc;  // the Dirichlet true DOFs of environment elements
  std::map<int, std::vector<int>> terminal_tdofs;  // terminal index -> its true DOFs
  std::vector<char> region_dbc;                    // Dirichlet DOFs of region elements
  // The domain attributes of the environment: those of the configuration, or by default the
  // attributes of the mesh not in the region.
  std::vector<int> env_attributes;

  // The interface operator S_E on gamma_grid (its local part).
  std::vector<double> S_grid;
  std::unique_ptr<substructuring::MaterializedDtN> mat_dtn;

  // Dirichlet-lift modes (electrostatics): the environment condensed onto Gamma + a set of
  // Dirichlet lifts x_k (the terminal unit potentials). With t_k = A_env x_k and
  // w_k = A_EE^-1 t_k|_E: the region-solve interface load g_k = (t_k - A_env w_k)|_Gamma
  // (G_rows, owned interface rows: G_rows[r * K + k]), and the environment's exact
  // condensed energy [u_G; V]^T [S_E, G; G^T, Cmode] [u_G; V] with the replicated Cmode. A
  // partition-invariant fingerprint per mode (LiftFingerprint) guards reuse.
  std::vector<int> mode_ids;
  std::vector<double> mode_fp;  // 2 per mode
  std::vector<double> G_rows, Cmode;
  bool modes_ready = false;
  // Magnetostatic energy interface operator S^K (on gamma_grid, like S_E), materialized
  // with a saved model; otherwise the energies use environment solves (electrostatics: S^K
  // = S_E).
  std::vector<double> SK_grid;
  // Rank-independent presence flags (the local parts are empty on the processes outside
  // the grid, so their emptiness must not gate collectives).
  bool have_sk = false;
  std::unique_ptr<substructuring::MaterializedDtN> mat_dtn_K;
  // Kinetic energy interface operator S^Kin = P^T M_kin^E P of the London sheets and
  // domains of the environment, M_kin^E = M_sheet^E + M_London^E (on gamma_grid),
  // materialized with S^K when the environment has them (EnvKinetic); the region's kinetic
  // energy is that of its solution.
  std::vector<double> SKin_grid;
  bool have_skin = false;
  std::unique_ptr<substructuring::MaterializedDtN> mat_dtn_Kin;
  bool env_condenses = false;  // env_schur has Gamma as its Schur variables

  Impl(const IoData &iodata, const std::vector<std::unique_ptr<Mesh>> &mesh);

  // A term of the operator of the solves on the elements with the given domain attributes
  // and the boundary elements bounding them (all, without), from the operator of the
  // regular solve: the volume terms (curl-curl, with the London mass of the London domains,
  // or Laplace), the superconductor sheet terms (magnetostatics; null without sheets), the
  // London mass alone (magnetostatics; null without London domains), or the regularization
  // eps M (magnetostatics, with attrs). Assembled, or applied matrix-free. Collective.
  enum class Term
  {
    VOLUME,
    SHEETS,
    LONDON,
    MASS
  };
  std::unique_ptr<ParOperator> GetTerm(const std::vector<int> *attrs, Term term,
                                       bool assemble) const;

  // The term which raises the regularization on the elements of attrs to its floor (see
  // kRegularizationFloor): the mass weighted by the inverse permeability and by the excess
  // of the floor over mag_eps on each element, or null when no floor exceeds mag_eps.
  // Collective.
  std::unique_ptr<mfem::HypreParMatrix> AssembleFloor(const std::vector<int> &attrs) const;

  // The assembled term (null if there is none), symmetric on a broken space, the
  // regularization raised to its floor. Collective.
  std::unique_ptr<mfem::HypreParMatrix> AssembleTerm(const std::vector<int> *attrs,
                                                     Term term) const;

  // The region operators: of the solves, of the energies, and the sheet terms. Collective.
  void AssembleRegion();

  // Environment operators (whole-mesh size), assembled on first use. Collective. An online
  // run with a matching saved model does not assemble them (its reuse checks apply the
  // environment operator matrix-free, see EnvApply).
  std::unique_ptr<mfem::HypreParMatrix> A_env, K_env, D_env, M_sheet, M_sheet_env;
  const mfem::HypreParMatrix &Aenv();
  // Energy operator: A_env for electrostatics, the volume terms for magnetostatics.
  const mfem::HypreParMatrix &Kenv();
  // D_env = A_env - K_env = eps M_env (magnetostatics).
  const mfem::HypreParMatrix &Denv();
  // Sheet masses on both sides and on the environment side.
  const mfem::HypreParMatrix &Msheet();
  const mfem::HypreParMatrix &MsheetEnv();
  // London masses of the London domains on both sides and on the environment side (null
  // without them).
  std::unique_ptr<mfem::HypreParMatrix> M_london, M_london_env;
  const mfem::HypreParMatrix *Mlondon();
  const mfem::HypreParMatrix *MlondonEnv();
  // Whether the environment has London sheets or domains, of kinetic energy (collective).
  bool EnvKinetic();
  // y = M_kin^E x, the kinetic load of x in the environment. Collective.
  void KineticEnvMult(const mfem::Vector &x, mfem::Vector &y);

  // Y_k = A_env X_k for true-DOF vectors X_k (M_sheet^E X_k without the volume terms), by
  // the assembled operator if there is one, else matrix-free (set up on first use).
  // Collective.
  std::vector<mfem::Vector> EnvApply(const std::vector<const mfem::Vector *> &X,
                                     bool volume = true) const;
  mutable std::unique_ptr<Operator> env_op, env_sheet_op;

  // The space of the operators and true-DOF vectors: the parent space, broken across the
  // two-sided superconductor films.
  const FiniteElementSpace &SolutionSpace() const;

  // The parent true DOF of a true DOF of SolutionSpace() (the DOF it is a version of).
  int ParentTrueDof(int t) const { return broken ? version_parent[t] : t; }

  // A true-DOF vector of SolutionSpace() on the parent space: its first version, the field
  // of one side on the two-sided films (for the output fields).
  const mfem::Vector &FirstVersion(const mfem::Vector &x, mfem::Vector &y) const;

  // With two-sided superconductor films, the solution space of the operator, broken across
  // them, and its version maps. Collective.
  void SetUpBrokenSpace();

  // Mass regularization eps (1/mu) M / L^2 making the singular magnetostatic curl-curl
  // definite outside the London domains, L the extent of the mesh (the largest side of its
  // bounding box, in units of Lc: 1 for the default Lc), so that it scales as the curl-curl
  // operator whatever the permeability and Lc; mag_eps is eps / L^2. The energies of the
  // sources use the unregularized operator in a form stationary in eps, with an error
  // O(eps^2), but the part of a surface current that its quadrature leaves incompatible
  // with the null space is amplified by 1/eps. The kinetic energies, and with them the
  // energies in the volume, are linear in eps, so London sheets and domains take a much
  // smaller eps. On the mesh of the region, which may lack the sheets of the environment
  // and has another extent, mag_eps is that of the model.
  static constexpr double kMagRegularization = 1.0e-3;
  static constexpr double kMagRegularizationSheets = 1.0e-7;
  // Largest regularization energy of a surface current relative to its magnetic energy
  // (about eps / lambda_1 for one that closes exactly, lambda_1 the smallest nonzero
  // eigenvalue), which bounds the error of its energy.
  static constexpr double kMaxRegularizationFraction = 1.0e-2;
  // The regularization's floor in an element of size h (the smallest of its Jacobian) and
  // order p: kRegularizationFloor eps (p + 1)^4 / h^2, eps the machine's, so many times the
  // rounding of the curl-curl operator on the element's gradients relative to its mass.
  // Below it the elimination meets pivots of gradients that rounding dominates: they cost
  // the solves digits, and the complex step's derivative (CondenseWithEnergy) all of them.
  static constexpr double kRegularizationFloor = 10.0;
  double mag_eps = kMagRegularization;

  // Whether the surface current J (on the true DOFs of SolutionSpace()) closes: r = G^T J,
  // G the discrete gradient from the H1 solution space, vanishes at the H1 true DOFs off
  // the conductors (the PEC boundaries and superconductor sheets) and sums to zero over
  // each connected conductor, relative to the largest entry of |G|^T |J| (or, for a
  // conductor, the sum of its entries if larger), up to the quadrature of the excitation.
  // This is the compatibility of J with the null space of the curl-curl and sheet
  // operators, the gradients of the functions constant on each conductor, so it does not
  // depend on the regularization. On the mesh of the region, whose currents may close in
  // the environment, neither the environment elements the mesh holds nor the conductors
  // touching them are checked. Collective.
  bool CurrentCloses(const Vector &J);
  static constexpr double kClosureTol = 1.0e-4;
  // |G|, and the conductor of each H1 true DOF: the least global H1 true DOF of its
  // connected conductor, kOffConductor off the conductors, or kUnchecked. Set up on first
  // use. Collective.
  std::unique_ptr<mfem::HypreParMatrix> closure_G_abs;
  std::vector<HYPRE_BigInt> conductor;
  static constexpr HYPRE_BigInt kOffConductor = -1, kUnchecked = -2;
  const Operator &ClosureGradient() const;
  void SetUpClosure();

  // London superconductor sheets (magnetostatics): whether there are any, the local
  // boundary elements of the one-sided sheets on Gamma, and the sides of these. Like any
  // boundary term of the native operators, a sheet face belongs to the side of its neighbor
  // with the lower domain attribute (see Mesh::GetCeedBdrAttributesByNeighbor), so exactly
  // one side; on Gamma, either side, which the mesh of the region keeps the environment
  // neighbors to tell (see WriteRegionMesh), and which an online run checks against the
  // model, since it assembles only the region's: the moments of AttributeMoments of the
  // faces on Gamma that the region holds, of which the area and the first moments are kept
  // by a refinement of the region. Checks the two-sided films against the interface.
  // Collective.
  bool has_sheets = false, has_london = false;
  std::vector<int> gamma_sheet_faces;
  std::array<double, 6> gamma_sheet_sides = {};
  void CheckSheets();

  // Sheet and London masses of the region, for the flux-loop sources and energies.
  std::unique_ptr<mfem::HypreParMatrix> M_sheet_region, M_london_region;

  // Source modes of magnetostatic sources (see ComputeSourceModes): ids, fingerprints of
  // the environment sources, the interface loads g and energy couplings h (Gamma rows), the
  // constants c and the works B_ij = b^E_i^T W_j, and with S^Kin their kinetic parts
  // h^kin_k = Z^T M_kin^E (W_k - a_k) (Gamma rows) and c^kin_ij = (W_i - a_i)^T
  // M_kin^E (W_j - a_j). Only sources with an environment part have modes.
  std::vector<int> src_ids;
  std::vector<double> src_fp, SG_rows, SH_rows, SC, SB, SHkin_rows, SCkin;
  bool src_ready = false;

  // Environment source b^E = M_sheet^E a + J|_E (J on the environment interior; its
  // interface entries load the region), zero on the Dirichlet DOFs, and its fingerprint,
  // independent of the partition (which changes the basis of some Nédélec DOFs): whether
  // b^E is nonzero (fp[0] = 0: no environment part), and r_k^T b^E for two fixed fields
  // r_k. Collective.
  mfem::Vector EnvSource(const Source &src, std::array<double, 3> &fp);

  // Region source: M_sheet^R a + J on the region-free DOFs.
  mfem::Vector RegionSource(const Source &src) const;

  // Source modes of magnetostatic sources (a_k, J_k). With the environment field
  // u^E = Z u_Gamma + W_k (Z the A-harmonic extension, W_k = A_EE^-1 b^E_k), the
  // environment contributes
  //   g_k = (b^E_k - A_env W_k)|_Gamma                   to the region-condensed load, and
  //   u_i,G^T S^K u_j,G + u_i,G^T h_j + h_i^T u_j,G + c_ij   to the energies, with
  //   h_k = Z^T [(A_env - D_env) W_k - b^E_k],
  //   c_ij = W_i^T K_env W_j + (W_i - a_i)^T M_sheet^E (W_j - a_j) - J_i^E^T W_j
  //          - J_j^E^T W_i
  // (the environment part of the energy of SourceEnergyMatrix). A batched environment
  // solve and a condensation per source (two with S^Kin, for the kinetic parts).
  void ComputeSourceModes(const std::vector<int> &ids, const std::vector<Source> &src);

  // Whether the modes cover every source with an environment part (need[j]; same id and
  // fingerprints), with col[j] its mode column (-1: none, zero modes). On the mesh of the
  // region, a source takes the mode of its id whenever the model has one, as do the
  // model_sources. Collective.
  bool SourceModesMatch(const std::vector<int> &ids, const std::vector<Source> &src,
                        std::vector<int> &col, std::vector<char> &need);

  // Append a record of size bytes to the model file, whose payload rank 0 writes with
  // write (see substructuring::ModelFile::Append). Collective.
  void AppendRecord(const std::string &path, std::uint32_t tag, long long size,
                    const std::function<void(std::ostream &)> &write) const;

  void AppendSourceModes(const std::string &path);

  // Whether the interface holds versions of DOFs split by two-sided films crossing Gamma.
  // Collective.
  bool InterfaceSplit() const;

  // Geometric signatures of the interface DOFs (see TrueDofSignatures), replicated, in
  // global interface order. With width 13 (see InterfaceSplit), the versions of a DOF split
  // by a two-sided film crossing Gamma, which share its signature, have the side moment
  // t·Σ_f (c_f - m) × n_f: t the tangent of the DOF (its e_b moments), m the midpoint of
  // its edge, and f the boundary faces of the region (on Gamma or on the boundary of the
  // mesh) at the edge on the side of the version, of center c_f and unit normal n_f out of
  // the region. It is zero for the other DOFs and flips with the DOF orientation, and every
  // mesh of the region has these faces. Collective.
  std::vector<double> InterfaceSignatures(int width) const;

  // Factor the environment on first use, for its interior solves (A_EE, Gamma held at 0)
  // and, with condense, for its Schur complement S_E and condensations onto Gamma: its
  // side, the interior and then Gamma as the Schur variables. Without condense, the
  // interior alone, as an online run needs for environment fields; a later condense factors
  // the side again with Gamma. The hierarchical condensation (see HierarchicalEnv) always
  // condenses. Collective.
  void EnsureEnv(bool condense = false);

  // The options of the environment's factorizations (see SchurOptions): with condense onto
  // Gamma, ordered by nested dissection with a parallel "ColumnOrdering", or condensed
  // hierarchically (see HierarchicalEnv); at full rank (see kBlrTol).
  SchurOptions EnvOptions(bool condense) const;

  // Whether the environment is condensed hierarchically: offline, as configured (online,
  // its factorization is for the solves of the fields).
  bool HierarchicalEnv() const;

  // The local true DOFs of the environment's side system: its interior and, with gamma,
  // Gamma.
  std::vector<char> EnvSide(bool gamma) const;

  // The parent true DOF of each local true DOF rows[r] of SolutionSpace() (-1 for none),
  // with two-sided films (see SchurOptions::space_rows; none without).
  std::vector<int> ParentRows(const std::vector<int> &rows) const;

  // The entries of v on the environment's interior, or off it, zero elsewhere (and without
  // v).
  mfem::Vector EnvInteriorPart(const mfem::Vector *v, bool interior = true) const;

  // The environment's side system bordered by the loads Y (see SideSystem::Border), their
  // unknowns ahead of Gamma's among the Schur variables, factored for its Schur complement
  // with the values of its parts by coef (see SideSystem::Values). Collective.
  template <typename T>
  struct Bordered
  {
    Bordered(Impl &impl, SideSystem &side, const std::vector<const mfem::Vector *> &Y,
             const std::vector<T> &coef, SchurOptions options);

    // The Schur complement onto Gamma, on gamma_grid; cols receives the loads' columns, on
    // root. Collective.
    std::vector<T> Release(std::vector<T> &cols);

    // From the loads' columns, scaled back: the pairing -y_p^T A_EE^-1 y_q, and the
    // condensed load y_q on Gamma's row r.
    T Pair(const std::vector<T> &cols, int p, int q) const;
    T Onto(const std::vector<T> &cols, int r, int q) const;

    Impl &impl;
    int nb;
    std::vector<double> scale;
    std::unique_ptr<BlockCyclicGrid> grid;  // of the loads' unknowns and Gamma, with loads
    std::unique_ptr<SchurFactorization<T>> schur;
  };

  // The loads t_k = A_env x_k of the lifts x_k, with their ids and fingerprints (mode_ids,
  // mode_fp). Collective.
  std::vector<mfem::Vector> LiftLoads(const std::vector<int> &ids,
                                      const std::vector<mfem::Vector> &x);

  // The modes' C_kl = x_k . t_l + pairs_kl (pairs replicated). Collective.
  void SetModeEnergies(const std::vector<mfem::Vector> &x,
                       const std::vector<mfem::Vector> &t,
                       const std::vector<double> &pairs);

  // As EnsureEnv(true), the release of S_E to gamma_grid and ComputeModes, from one
  // factorization: the terminals' loads t_k = A_env x_k border the environment's system, so
  // that its Schur complement onto [the bordering unknowns, Gamma] is [-T_E^T A_EE^-1 T_E,
  // G^T; G, S_E], with the condensed loads G = T_Gamma - A_Gamma,E A_EE^-1 T_E. The factors
  // are kept with keep_factors, for the environment's fields. Collective.
  void CondenseWithModes(const std::vector<int> &ids, const std::vector<mfem::Vector> &x,
                         bool keep_factors);

  // Recover the environment interior of full fields (region + Dirichlet parts set),
  // batched: u_E = A_EE^-1 (f - A_env u)|_E, with the environment sources f (if any).
  void RecoverEnvInterior(std::vector<mfem::Vector> &u,
                          const std::vector<mfem::Vector> *f = nullptr);

  // E_ij = u_i^T K u_j with the energy operator of the whole domain, applied once per
  // field. Collective.
  mfem::DenseMatrix EnergyGram(const std::vector<mfem::Vector> &u);

  // Unit Dirichlet lift of terminal idx: 1 on its true DOFs.
  mfem::Vector TerminalMode(int idx) const;

  // Whether the energy operator differs from the solve operator (magnetostatics).
  bool EnergyDiffers() const { return magnetostatic; }

  // Fingerprint of a lift's environment side (t = A_env x), independent of the partition
  // (which changes the basis of some Nédélec DOFs): the energies x^T A_env x and
  // (x + r)^T A_env (x + r) for a fixed field r. Collective.
  std::array<double, 2> LiftFingerprint(const mfem::Vector &x, const mfem::Vector &t) const;

  // Modes (see the members) of the lifts x_k from K batched environment solves. Lifts that
  // do not reach the environment interior skip the solve.
  void ComputeModes(const std::vector<int> &ids, const std::vector<mfem::Vector> &x);

  // Whether the current modes cover every lift that reaches the environment (need[j]; same
  // id and fingerprints, or on the mesh of the region an id of the model), with col[j] its
  // mode column (-1: none, zero modes). On the mesh of the region, an excitation the model
  // lacks must have DOFs in it (one without is of the environment). Collective.
  bool ModesMatch(const std::vector<int> &ids, const std::vector<mfem::Vector> &xd,
                  std::vector<int> &col, std::vector<char> &need) const;

  // Append a symmetric interface operator on gamma_grid (its local part) to the model as
  // the record tag, by its lower triangle by columns (see TriangleSize): each rank takes
  // its share of the triangle from the grid (ShareFromGrid), which rank 0 writes in rank
  // order (ToRoot). Collective.
  void AppendTriangle(const std::string &path, std::uint32_t tag,
                      const std::vector<double> &local) const;

  // The local part on gamma_grid of an interface operator of the model at byte offset pos,
  // mapped onto the current interface (S_cur = M^-T S M^-1, see SignatureMap): each rank
  // reads its share of the lower triangle, whose entries go to the processes of the grid
  // holding the entries they add to (see RedistributeTriangle). Collective.
  std::vector<double> ReadTriangle(const std::string &path, std::streamoff pos,
                                   const SignatureMap &map) const;

  // The records of a model file (see substructuring::ModelFile): HEAD [kModelVersion,
  // Solver.Order, nG, signature type], SIGS and LENC (substructuring::InterfaceRecords: the
  // signatures nG x width and Model.Lc of the offline run), SENV [S_E, lower triangle],
  // ENVF [environment fingerprint, 5 doubles], in magnetostatics MEPS [the regularization
  // eps] and SIDS [the sides of the sheet faces on Gamma, 6 doubles], ENVR [the
  // EnvironmentRecord], ELPS [the flux loops of the environment, which the mesh of the
  // region leaves out], and as they are computed SKEN [S^K, lower triangle]
  // (magnetostatics), SKIN [S^Kin, lower triangle] (with London sheets or domains in the
  // environment), MODE [K][ids][fingerprints 2K][G nG x K][Cmode KxK] (electrostatics),
  // SRCM [K][ids][fingerprints 2K][g nG x K][h nG x K][c KxK][B KxK] (then [h^kin nG x
  // K][c^kin KxK] in a model with S^Kin), and FLXD [K][L][excitation ids K][loop ids L]
  // [fluxoids KxL] (flux loops driven together).
  static constexpr int kModelVersion = 11;
  using ModelFile = substructuring::ModelFile;
  static constexpr std::uint32_t kHeadTag = ModelFile::Tag("HEAD"),
                                 kSETag = ModelFile::Tag("SENV"),
                                 kEnvFpTag = ModelFile::Tag("ENVF"),
                                 kEpsTag = ModelFile::Tag("MEPS"),
                                 kSheetSidesTag = ModelFile::Tag("SIDS"),
                                 kEnvRecordTag = substructuring::kEnvironmentRecordTag,
                                 kSKenTag = ModelFile::Tag("SKEN"),
                                 kSKinTag = ModelFile::Tag("SKIN"),
                                 kModesTag = ModelFile::Tag("MODE"),
                                 kSourceModesTag = ModelFile::Tag("SRCM"),
                                 kEnvLoopsTag = ModelFile::Tag("ELPS"),
                                 kFluxoidsTag = ModelFile::Tag("FLXD");

  // The flux loops of the environment, left out of the mesh of the region: no DOF of their
  // films and holes in the region or on Gamma, and no surface current or aperture on them.
  // Set by WriteRegionMesh, read from the model online (ReadEnvLoops, collective).
  std::vector<int> env_loops;
  static std::vector<int> ReadEnvLoops(const std::string &path, MPI_Comm comm);

  // Online: whether the excitations of the environment are those of the model (always on
  // the mesh of the region), and the sources taken from the model whole (see
  // SubstructuringSolver::TakeModelExcitations).
  bool env_excitations_unchanged = false;
  std::set<int> model_sources;

  // Append the fluxoids that the flux-loop excitations ids impose on the loops loop_ids
  // (see SubstructuringSolver::EnvironmentFluxoids) to the model file. Collective.
  void AppendFluxoids(const std::string &path, const std::vector<int> &ids,
                      const std::vector<int> &loop_ids,
                      const mfem::DenseMatrix &fluxoid) const;

  // The width of the interface signatures of a model by their type: 1 H1 coordinates, 2
  // H(curl) moments, 3 with the side moments of split DOFs (0: not a model).
  static int SignatureFileWidth(int sig_type);

  // Fixed projected polynomial field k of the fingerprints (the same on both sides of the
  // two-sided films), about its center: fixed fractions of the bounding box of the centers
  // of the environment elements, which does not depend on the region. Collective.
  mfem::Vector FingerprintField(int k) const;
  const std::array<std::array<double, 3>, 3> &FingerprintCenters() const;
  mutable std::optional<std::array<std::array<double, 3>, 3>> fp_centers;

  // Fingerprint of the environment operator: global counts of the environment-closure DOFs
  // and of the Dirichlet DOFs of environment elements, and the energies r^T A_env r of the
  // three fixed fields. Independent of the region (A_env has no region contribution), of
  // the partition, the DOF numbering and the H(curl) orientations, but it changes with the
  // environment mesh, materials, order, physics or Dirichlet boundaries. With A_env applied
  // by EnvApply (an online run assembles no A_env). Collective.
  static constexpr int kEnvFpSize = 5;
  std::array<double, kEnvFpSize> EnvironmentFingerprint() const;
  mutable std::optional<std::array<double, kEnvFpSize>> env_fp;

  // The fixed fields 0 and 1 of the fingerprints, cached. Collective on first use, on every
  // process alike (also one without true DOFs, whose fields are empty).
  const mfem::Vector &CachedFingerprintField(int k) const;
  mutable std::array<std::optional<mfem::Vector>, 2> fp_fields;

  // Environment fingerprint of a loaded model.
  std::array<double, kEnvFpSize> saved_env_fp = {};
  bool have_env_fp = false;

  // Append the EnvironmentRecord. Collective.
  void AppendEnvRecord(const std::string &path);

  void AppendEnvFingerprint(const std::string &path);

  // The true DOFs of the environment elements touching the marked true DOFs, those of the
  // collar of the mesh of the region (see palace::WriteRegionMesh). Collective.
  std::vector<char> CollarTrueDofs(const std::vector<char> &keep) const;

  // The two-sided films of the mesh of the region with its collar (see WriteRegionMesh),
  // whose interface DOFs must have the versions of the full mesh: the films of the region,
  // and the films given whole (their DOFs are kept). If an element of the collar touches an
  // interface DOF on a film crossing Gamma, the DOFs of the environment film faces at such
  // DOFs are kept, which puts the environment along every crossing in the collar. An
  // interface DOF at the edge of a film of the region is kept, for the environment to join
  // its sides. Returns the other film faces of the environment, written as plain
  // boundaries (the environment DOFs are not solved for). Collective.
  std::vector<char> RegionFilmClosure(std::vector<char> &keep,
                                      const std::set<int> &whole) const;

  // The mesh of the region alone and the interface for online runs (see
  // palace::WriteRegionMesh), next to the model at model_path, which gets their records:
  // its collar holds the environment elements touching the region's Dirichlet DOFs (set on
  // Γ by boundary conditions of the environment) and, in magnetostatics, those of the
  // surface currents and of the flux loops not in env_loops (their films whole), whose
  // excitations need their boundaries, and the two-sided films of RegionFilmClosure.
  // Collective.
  void WriteRegionMesh(const std::string &model_path);

  // Abort if a loaded model was condensed from a different environment than the current
  // one.
  void CheckEnvFingerprint();

  void AppendModes(const std::string &path);

  // Load the records after S_E (collective). Interface rows are mapped onto the online
  // interface like S_E (dual quantities: x_cur = M^-T x_saved, rows and S^K columns); modes
  // absent here are recomputed on demand.
  void LoadSections(const std::string &path, const SignatureMap &map);

  // Factor the region on its first solve: its side (its interior and Gamma, the region-free
  // DOFs) for its Schur complement onto Gamma, with S_E (see RegionSolver). Collective.
  void EnsureRegionSolver();

  // Region solves on the region-free DOFs (rf_idx), in place (right-hand sides in,
  // solutions out), in one batch. Collective.
  void SolveRegion(std::vector<mfem::Vector> &x);

  // Full parent vectors from Dirichlet values xd (on dbc_tdofs) and from region-free values
  // x_rf (and optional Dirichlet values), zero elsewhere.
  mfem::Vector DirichletField(const mfem::Vector &xd) const;
  mfem::Vector RegionField(const mfem::Vector &x_rf,
                           const mfem::Vector *xd = nullptr) const;

  // Batched environment interior solves y_k = A_EE^-1 x_k (inputs/outputs are parent
  // true-DOF vectors; only the environment interior of y_k is kept, the rest is zeroed), by
  // the environment solver. y_k may alias x_k.
  void ApplyAeeInvMulti(const std::vector<const mfem::Vector *> &X,
                        const std::vector<mfem::Vector *> &Y) const;

  // The condensations P^T v_k = v_k|_Gamma - A_Gamma,E A_EE^-1 v_k|_E on the owned
  // interface rows (row-major, width |V|), by the environment solver. Collective.
  void CondenseRows(const std::vector<const mfem::Vector *> &V,
                    std::vector<double> &rows) const;

  // Load S_E and the sections of the saved model onto this interface (the head was read
  // and checked by the constructor). Collective.
  void LoadModel(const std::string &model_path, int sig_w);

  // S_E, S^K = S_E - P^T D P and, with London sheets or domains in the environment, S^Kin
  // = P^T M_kin^E P on gamma_grid, for a magnetostatic model to save, by the complex step,
  // the sources (ids, src) with an environment part bordering it for their modes (see
  // ComputeSourceModes). Collective.
  void CondenseWithEnergy(const std::vector<int> &ids, const std::vector<Source> &src);

  // The loads of sources bordering the complex step (see CondenseWithEnergy) from their
  // loads b: per source, b at ib and, with a generator a, rho at ir (b without one), J^E at
  // ij with a current too (b without a generator, -1 without a current) and M_kin^E a_O at
  // im when a_O is not zero (else -1); u = M_sheet^E a and a_O for the products off the
  // interior. Collective.
  struct SourceLoads
  {
    std::vector<mfem::Vector> y, u, aO, mu;
    std::vector<int> ib, ir, ij, im;
  };
  SourceLoads BorderSources(const std::vector<const Source *> &src,
                            std::vector<mfem::Vector> &&b, bool kin);

  // The source modes (see ComputeSourceModes) of the sources (ids, src) from the loads'
  // columns of the complex step's condensations with D_env (cols1) and, with kin, M_kin^E
  // (cols2). Collective.
  void SetSourceModes(const std::vector<int> &ids, const std::vector<const Source *> &src,
                      const SourceLoads &L, const Bordered<std::complex<double>> &B,
                      const std::vector<std::complex<double>> &cols1,
                      const std::vector<std::complex<double>> &cols2, bool kin);

  // Save S_E, the region mesh and the sections to the model file. Collective.
  void SaveModel(const std::string &model_path, int sig_w);
};

}  // namespace palace

#endif  // PALACE_MODELS_SUBSTRUCTURING_SOLVER_IMPL_HPP
