// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_DRIVEN_SUBSTRUCTURE_HPP
#define PALACE_MODELS_DRIVEN_SUBSTRUCTURE_HPP

#include <array>
#include <complex>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "fem/substructure.hpp"
#include "fem/substructuremesh.hpp"
#include "linalg/blockcyclic.hpp"
#include "linalg/blrsymmetric.hpp"
#include "linalg/denseldlt.hpp"
#include "linalg/nesteddissection.hpp"
#include "linalg/operator.hpp"
#include "linalg/schursolver.hpp"
#include "linalg/vector.hpp"
#include "models/environmentmodes.hpp"
#include "models/waveportoperator.hpp"
#include "utils/labels.hpp"

namespace palace
{

class IoData;

namespace config
{

struct BoundaryData;
struct DomainData;

}  // namespace config

struct LowRankPart;
class PortExcitations;
class SideSystem;
class SpaceOperator;

namespace substructuring
{

struct ModelFile;

}  // namespace substructuring

//
// Barycentric rational interpolation of a vector-valued function of the frequency from its
// samples x_j = x(ω_j), with one set of weights w for all entries,
//   x̃(ω) = Σ_j a_j(ω) x_j,   a_j(ω) = (w_j / (ω - ω_j)) / Σ_k w_k / (ω - ω_k),
// which interpolates the samples. The weights are those of the minimal rational interpolant
// (MRI) of the snapshots {x_j, iω_j x_j}, as for the error indicator of the adaptive driven
// solver (MinimalRationalInterpolation). The entries of the samples are distributed over
// comm (each process holds its entries of every sample), and the weights are replicated.
//
class BarycentricInterpolant
{
public:
  explicit BarycentricInterpolant(MPI_Comm comm = MPI_COMM_SELF) : comm(comm) {}

  // Add a sample (scaled by the caller so that its parts weigh alike), updating the
  // weights.
  void AddSample(double omega, const std::vector<std::complex<double>> &x);

  // The interpolant at ω (the entries of this process).
  std::vector<std::complex<double>> Evaluate(double omega) const;

  // The frequency between the outermost samples where the denominator Σ_j w_j / (ω - ω_j)
  // is smallest (near a pole, or far from the samples): the next sample.
  double FindMaxError() const;

  // As FindMaxError, but not where excluded(ω): NaN if it excludes all the grid.
  double FindMaxError(const std::function<bool(double)> &excluded) const;

  const std::vector<double> &Samples() const { return z; }
  const std::vector<std::complex<double>> &Weights() const { return w; }

  // Sample j as added (the entries of this process), x_j = Σ_i R_ij q_i.
  std::vector<std::complex<double>> Sample(std::size_t j) const;

  // The coefficients a_j(ω) of samples at z with weights w.
  static std::vector<std::complex<double>>
  Coefficients(const std::vector<double> &z, const std::vector<std::complex<double>> &w,
               double omega);

private:
  MPI_Comm comm;
  std::vector<double> z;
  std::vector<std::vector<std::complex<double>>> Q;  // orthonormal basis of the samples
  std::vector<std::complex<double>> R;               // samples = Q R (m x m, column-major)
  std::vector<std::complex<double>> w;

  // The coefficients y_i(ω) of the interpolant over the basis q_i of the samples,
  // x̃(ω) = Σ_i y_i(ω) q_i.
  std::vector<std::complex<double>> BasisCoefficients(double omega) const;
};

//
// The regions of a rational model's band where its samples are not accurate to its
// tolerance. Near a pole that the samples' errors move (an error τ of a condensation's
// factorization moves the poles of its Schur complement by about τ), a sample is off by
// about τ over its distance to the pole, and the interpolant has spurious pole-zero pairs
// there, where a greedy sampling samples again and again. Three samples within a thousandth
// of the band, all above the tolerance, mark such a region, at the least of their errors:
// the sampling samples it no more, and a region met again widens twice as far.
//
class SampleAccuracy
{
public:
  SampleAccuracy(double tol, double lo, double hi) : tol(tol), width(hi - lo) {}

  // Whether ω lies in a limited region, which the sampling samples no more.
  bool Excludes(double omega) const;

  // Whether a region is limited.
  bool Limits() const { return !regions.empty(); }

  // A new sample at ω, where the model before it erred by e.
  void Add(double omega, double e);

  // The limited regions: the lowest and highest frequency of each, then its level.
  std::vector<double> Limited() const;

private:
  struct Region
  {
    double lo, hi, margin, level;
  };
  double tol, width;
  std::vector<std::pair<double, double>> above;  // the samples with errors above tol
  std::vector<Region> regions;
};

// The limited regions of a model (see DrivenSubstructureModel::limited), "lo-hi (level),
// ..." in the units of unit (frequencies times it).
std::string LimitedRegions(const std::vector<double> &limited, double unit);

//
// A model saved by an offline driven substructuring sweep, written and read on rank 0 (the
// header broadcast): the header (the interface signatures, the fingerprints of the
// environment and of its sources, the environment's ports, the frequencies, the reference
// length of the nondimensionalization), the record
// of the environment (see EnvironmentRecord) and one record per frequency: S_E(ω), the
// condensation g of the environment's sources (per excitation with environment sources),
// and the condensed functionals of the environment's ports, whose values are V_j = c_jk +
// h_j^T u_Γ for excitation k. An exact model holds the frequencies of a uniform sweep, a
// rational one (with weights) the samples of an adaptive sweep, interpolated at any
// frequency between them (BarycentricInterpolant).
//
struct DrivenSubstructureModel
{
  static constexpr int kVersion = 16;  // of the model (a new header record leaves it)
  // Of a model with a modal part, whose records are remainders, which a version that does
  // not know it would take for the whole condensation.
  static constexpr int kModalVersion = 17;
  // The versions before real records (see AppendRecord), which hold complex ones only and
  // are read as well.
  static constexpr int kComplexVersion = 14, kComplexModalVersion = 15;
  // Of a model whose records hold S_E in block low-rank form (see AppendRecord), and of one
  // with a modal part too, which a version that does not know that form cannot read.
  static constexpr int kCompressedVersion = 18, kCompressedModalVersion = 19;
  // The most points of a cluster of the interface for that form (see BisectPoints): a
  // sixteenth of the interface, within kMinClusterLeaf and kClusterLeaf.
  static constexpr int kMinClusterLeaf = 64, kClusterLeaf = 1024;
  // A real record holds the imaginary part of S_E as U diag(lambda) U^T, to
  // kRealRecordTol ‖S_E‖₂, when its rank is at most nG / kRealRecordRankDivisor (see
  // LowRankImaginaryPart).
  static constexpr double kRealRecordTol = 1.0e-14;
  static constexpr int kRealRecordRankDivisor = 8;
  static constexpr int kSourceFp = 7;  // see DrivenSubstructure::SourceFingerprint
  // Relative tolerance of the comparisons of the environment with that of a saved model:
  // its fingerprint and element moments are sums over elements, which the partition changes
  // by rounding only.
  static constexpr double kEnvironmentTol = 1.0e-10;
  int nG = 0, sig_w = 0;
  double length_scale = 0.0;      // model.Lc of the offline run
  RegionMeshRecords region_mesh;  // on rank 0 (see palace::WriteRegionMesh)
  EnvironmentRecord environment;
  std::vector<double> signatures;                        // nG x sig_w
  std::vector<double> env_fp;                            // environment fingerprint
  std::array<std::array<double, 3>, 3> fp_centers = {};  // of its fields
  std::vector<int> excitations;  // excitations with environment sources
  std::vector<double> exc_fp;    // their source fingerprints (kSourceFp each)
  std::vector<int> ports;        // environment lumped ports (index) and wave ports (-index)
  std::vector<int> port_attributes;  // of each port: their number, then them (sorted)
  std::vector<double> omega;         // frequencies of the records (nondimensional)
  std::vector<std::complex<double>> weights;  // barycentric weights (rational model)
  // The adaptive sampling of a rational model: whether it met its tolerance tol (false
  // until it ends), the error estimate of its last sample, and the least eigenvalue of
  // Im S_E / ‖S_E‖ between its samples below that at the samples (0 if passive).
  bool converged = true;
  double error = 0.0, tol = 0.0, passivity = 0.0;
  // The regions where the samples limit the model (see SampleAccuracy): the lowest and
  // highest frequency of each, then the least error of its samples.
  std::vector<double> limited;

  // The tolerance of the block low-rank form of the records' S_E (see BlrSymmetric),
  // relative to the 2-norm of each (0 for none), and the clusters of the points of the
  // interface it is on (see SignaturePoints).
  double compression_tol = 0.0;
  PointClusters clusters;
  // Set compression_tol and, for a positive one, the clusters, from the signatures.
  void SetCompression(double tol);

  // The modes of the environment held on Γ that the records exclude (see EnvironmentModes),
  // which makes them remainders: S_E(ω) = R_S(ω) - Σ_m u_m(ω) u_m(ω)ᵀ / ((iω - λ_m) n_m),
  // and likewise g, h and c, with the modes' pairings with the sources' parts b¹ (b(ω) = iω
  // b¹, of lumped ports) and with the port functionals. On every process: the couplings u =
  // uK + iω uC - ω² uM on all of Γ in interface order, and src (modes x excitations) and
  // port (modes x ports), row-major.
  struct ModalPart
  {
    std::vector<std::complex<double>> lambda, norm, src, port;
    std::vector<std::vector<std::complex<double>>> uK, uC, uM;
    // The window of the modes' search (nondimensional ω), those in it held apart; the band
    // of its sweep, how far up the search reached, and its tolerance (0 without a search).
    double lo = 0.0, hi = 0.0, band_lo = 0.0, band_hi = 0.0, reach = 0.0, tol = 0.0;

    std::size_t Size() const { return lambda.size(); }
    // Mode m's coupling u_m(ω) on Γ.
    std::vector<std::complex<double>> Coupling(std::size_t m, double omega) const;
    // The coefficient -1 / ((iω - λ_m) n_m) of mode m's pole at ω.
    std::complex<double> Pole(std::size_t m, double omega) const;
    // Add a mode, from the rows of Γ of its couplings on each process (gathered on all of
    // them), and its pairings with the sources at the frequency omega of its eigensolve
    // (iω b¹, the first num_sources) and with the port functionals. Collective.
    void Add(const EnvironmentModes::Mode &mode, double omega, int num_sources,
             const SubstructureInterface &iface, MPI_Comm comm);
  };
  ModalPart modal;

  struct Record
  {
    // S (nG x nG, complex symmetric) by the share of this process of its lower triangle
    // (see TriangleShare), and on rank 0 g (nG x excitations), h (nG x ports) and c (ports
    // x excitations), column-major.
    std::vector<std::complex<double>> S, g, h, c;
  };

  // A record as the vector of this process (see EnvironmentOperator::RecordFunction): its
  // share of S_E, then the parts after it, handed over. The sizes of the parts of a record
  // in the order of the file: S by the columns of its lower triangle, then g, h and c.
  static std::vector<std::complex<double>> Flatten(Record &&r);
  std::array<std::size_t, 4> PartSizes() const;

  // r += sign times the modal part at omega (see ModalPart) of a record r of this process,
  // or of the same as the vector x of this process (see Flatten). Collective.
  void AddModalPart(double omega, double sign, Record &r, MPI_Comm comm) const;
  void AddModalPart(double omega, double sign, std::vector<std::complex<double>> &x,
                    MPI_Comm comm) const;

  // The records of the model in its file (see substructuring::ModelFile), written and read
  // by the calling process (AppendRecord and ReadHeader are collective): the interface
  // records of a new file (substructuring::InterfaceRecords: nG, sig_w, the signatures and
  // length_scale), the header and the record of the environment, in a new file or appended
  // (superseding the previous ones), and the records of the frequencies, which rank 0
  // writes, S from the shares of the processes in chunks (in block low-rank form for a
  // positive compression_tol).
  void WriteHeader(const std::string &path, bool create = true) const;
  // The records of the modal part and of its window, appended once they are known (the
  // header's version then marks the records as remainders).
  void WriteModes(const std::string &path) const;
  void AppendRecord(const std::string &path, const Record &r, MPI_Comm comm) const;
  void ReadHeader(const std::string &path, MPI_Comm comm);
  // The modal part and window of a model saved by a run with
  // config["Solver"]["Substructuring"]["EnvironmentModesOnly"], which has no records of
  // frequencies, with its fingerprints and interface records. Collective.
  void ReadModes(const std::string &path, MPI_Comm comm);
  // Number of complete records of frequencies in the file.
  int NumRecords(const std::string &path) const;

  // The records of the frequencies in a model file, in order: the position of the payload
  // of each, the rank of the imaginary part of a real one (-1 for a complex one) and, for
  // one in block low-rank form, the ranks of its blocks in order (see BlrSymmetric), each
  // checked to be of its size (on every process). Collective.
  struct RecordLayout
  {
    long long pos;
    int rank;
    std::vector<int> block_ranks;
    bool Compressed() const { return !block_ranks.empty(); }
  };
  std::vector<RecordLayout> RecordLayouts(const std::string &path, MPI_Comm comm) const;
  // The file cut to the header and its first n records (for a restarted sweep).
  void TruncateRecords(const std::string &path, int n) const;

  // Whether a saved header is that of this model: the same interface (and so partition),
  // environment (its fingerprint and record), sources (to source_tol, see SameSource),
  // ports, boundaries, frequencies and compression of the records.
  bool SameHeader(const DrivenSubstructureModel &saved, double source_tol) const;

  // Whether fingerprints agree, to a relative tolerance: the environment's (two counts,
  // then complex quadratic forms) entry by entry (FingerprintsMatch), a source's (a nonzero
  // flag, then complex pairings with the fingerprint fields) relative to its largest
  // pairing (PairingsMatch), since a pairing can vanish up to a rounding that depends on
  // the partition. The default tol suits the exact sources of lumped ports; those of wave
  // ports follow their modes, to the tolerance of their eigensolver.
  static bool SameEnvironment(const std::vector<double> &a, const std::vector<double> &b);
  static bool SameSource(const double *a, const double *b, double tol = 1.0e-10);

  // The passivity of a condensed environment S_E (n x n, complex symmetric), given by the
  // share of this process of its lower triangle (see TriangleShare, over the communicator
  // of the grid): the least eigenvalue of Im S_E, which is positive semidefinite for a
  // passive environment (Im u_Γ^H S_E u_Γ is the power it absorbs), relative to ‖S_E‖_F,
  // computed on the grid. A negative value is a violation. Collective.
  static double Passivity(const std::complex<double> *share, int n,
                          const BlockCyclicGrid &grid);

  // Whether S_E is passive to tol: Im S_E + tol ‖S_E‖_F I is positive definite, that is,
  // Passivity >= -tol (up to rounding), tested by a Cholesky factorization on the grid.
  // Collective.
  static bool Passive(const std::complex<double> *share, int n, double tol,
                      const BlockCyclicGrid &grid);

  // The bytes of a complex record, and of a real one with an imaginary part of rank r: the
  // real part of S_E by the columns of its lower triangle, r, the r eigenvalues and the
  // nG x r factor of its imaginary part, then g, h and c.
  std::size_t RecordBytes() const;
  std::size_t RealRecordBytes(int r) const;
  // The bytes of a record in block low-rank form, real (with an imaginary part of rank r)
  // or complex (r < 0), whose blocks have those ranks: their number, their ranks, the
  // blocks in order, then for a real one r, the eigenvalues and the factor, then g, h and
  // c.
  std::size_t CompressedRecordBytes(const std::vector<int> &block_ranks, int r) const;
  // The entries of the blocks of such a record (0 if the ranks are not as many as the
  // blocks of the clusters).
  std::size_t CompressedEntries(const std::vector<int> &block_ranks) const;

private:
  // The modal part from the entries of its record (see WriteModes), false for entries
  // which are not those of one.
  bool SetModalPart(const std::vector<std::complex<double>> &x);

  // A record in block low-rank form (see AppendRecord), real with the imaginary part low
  // or complex without it. Collective.
  void AppendCompressedRecord(const std::string &path, const Record &r,
                              const LowRankPart *low, MPI_Comm comm) const;

  // What a saved model and saved modes share (see ReadHeader and ReadModes): the
  // fingerprints, excitations, ports, interface and modal part, failing by
  // incomplete(false) and, for a header of another version, by version(false). Collective.
  void ReadShared(const substructuring::ModelFile &file, const std::string &path,
                  MPI_Comm comm, const std::function<void(bool)> &incomplete,
                  const std::function<void(bool)> &version);
};

//
// The environment of a driven substructuring, condensed at a frequency: the environment
// operator A_E(ω) = K_E + iω C_E - ω² M_E + A2_E(ω), assembled with Palace's operators
// restricted to the environment, is condensed onto the interface Γ by a partial complex
// symmetric factorization, which gives S_E(ω), and with it the condensations of vectors of
// the environment bordering its system (see Condense). Online, with a saved model, the
// environment is not assembled: the class classifies the DOFs of Γ and of the two sides,
// and gives the fingerprints and the port and boundary queries of the run (see
// EnvironmentOperator).
//
class DrivenSubstructure
{
public:
  // Offline: the environment is condensed (see Condense), factored with its Schur
  // complement onto Γ by the sparse direct solver given (STRUMPACK, MUMPS or SUPERLU), else
  // by MUMPS, STRUMPACK or SuperLU_DIST (see SchurSolverFor), with the fill-reducing
  // ordering given. With expand, the environment's factors are kept for ExpandEnvironment;
  // without, MUMPS discards them during the factorization, as Condense needs only the Schur
  // complement. With nested_dissection, MUMPS is given the environment ordered in parallel
  // by nested dissection of its partition over the processes (see NestedDissection). A
  // hierarchical condensation condenses it over that tree instead (see
  // HierarchicalSchurSolver), whose leaves of several processes hold at most leaf_rows
  // rows, eliminating its fronts in block low-rank form within compression_tol if set.
  DrivenSubstructure(
      SpaceOperator &space_op, const std::vector<int> &region_attributes,
      const std::vector<int> &environment_attributes,
      LinearSolver solver = LinearSolver::DEFAULT,
      SymbolicFactorization ordering = SymbolicFactorization::DEFAULT, bool expand = true,
      bool nested_dissection = false,
      EnvironmentCondensation condensation = EnvironmentCondensation::DEFAULT,
      long long leaf_rows = kNestedDissectionLeafRows, double compression_tol = 0.0);

  // Online, against a model of the environment (saved, or sampled in this run): its
  // fingerprint centers, and on a mesh of the region alone, whose Γ's faces have the
  // attribute region_mesh_interface (see AddModelCollar), Γ holds the region's DOFs on
  // these faces at the points of its interface DOFs (a mismatch told in mesh length units,
  // coordinates times length_scale). The environment is not condensed.
  DrivenSubstructure(SpaceOperator &space_op, const std::vector<int> &region_attributes,
                     const std::vector<int> &environment_attributes,
                     const DrivenSubstructureModel &model, int region_mesh_interface = 0,
                     double length_scale = 1.0);
  ~DrivenSubstructure();

  // Condense the environment at the angular frequency ω (nondimensional): S_E(ω) (see
  // TakeSchur), and ny vectors y of the environment's interior and Γ (its sources and
  // functionals) bordering its system: their condensations onto Γ, y_Γ - A_ΓE A_EE^-1 y_E,
  // and pairings y_j^T A_EE^-1 y_k (see TakeBorder), from the one partial factorization.
  // vector(k, y) sets y to vector k (true DOFs) at ω, one at a time, and only its entries
  // on its support are kept: its nonzeros at the first frequency, whose analysis is reused,
  // with the DOFs of the environment's wave ports it touches. An environment lossless at
  // the first frequency but for a few complex terms (lumped ports, say) is condensed in
  // real arithmetic onto their unknowns, Γ and the bordering unknowns, a quarter of the
  // flops and half the memory, and those unknowns are then eliminated densely in complex
  // arithmetic (with expand, keeping their factors; see SolveRealEnvironment). Offline
  // only. Collective.
  using VectorFunction = std::function<void(int, ComplexVector &)>;
  void Condense(double omega, int ny, const VectorFunction &vector);

  // Whether the environment is condensed in real arithmetic, and the unknowns of its
  // complex terms among the Schur variables (see Condense), once condensed.
  bool RealEnvironment() const { return env.real; }
  int ComplexTermUnknowns() const { return static_cast<int>(env.complex_rows.size()); }

  // The condensations onto Γ (|Γ| x |y|) and the pairings (|y| x |y|) of the vectors of the
  // last condensation, column-major, on rank 0 (empty on the others), handed over.
  std::pair<std::vector<std::complex<double>>, std::vector<std::complex<double>>>
  TakeBorder()
  {
    return {std::move(red_y), std::move(pair_y)};
  }

  // The environment's part u_E = A_EE^-1 (b_E - A_EΓ u_Γ) of the solution E of the region
  // and Γ (zero on the environment's interior, where it is set) of the right-hand side b,
  // with the environment factorization of the last condensation (kept with expand).
  // Offline only. Collective.
  void ExpandEnvironment(const ComplexVector &b, ComplexVector &E);

  // The modes of the environment held on Γ above omega (see EnvironmentModes), by its
  // factorization at omega, that of its last condensation, kept with expand, paired with
  // num_vectors vectors on the true DOFs. Offline only. Collective.
  std::vector<EnvironmentModes::Mode>
  Modes(double omega, const EnvironmentModes::Options &opts,
        const EnvironmentModes::VectorFunction &vector = {}, int num_vectors = 0,
        EnvironmentModes::Statistics *stats = nullptr);

  // S_E(ω) of the last condensation (complex symmetric, in interface order), by the share
  // of this process of its lower triangle (see TriangleShare), handed over.
  std::vector<std::complex<double>> TakeSchur() { return std::move(S); }

  // The interface Γ, in its order, with the classes of the local true DOFs: the
  // environment interior, Γ and the region interior, none of them Dirichlet.
  const SubstructureInterface &GetInterface() const { return iface; }

  MPI_Comm GetComm() const;

  // Local true DOFs touched by the boundary elements with the given attributes.
  std::vector<char> BoundaryTrueDofs(const std::vector<int> &bdr_attributes) const;

  // The attributes among bdr_attributes of boundary elements on Γ: each of their DOFs an
  // interface DOF or a Dirichlet one, and one at least an interface DOF. Collective.
  std::vector<int>
  InterfaceBoundaryAttributes(const std::vector<int> &bdr_attributes) const;

  // Write the mesh of the region alone and the interface for online runs next to the model
  // at model_path, in mesh length units (coordinates times length_scale, of length_unit
  // m), and return the model's records of them (see palace::WriteRegionMesh): its collar
  // holds the environment elements on the boundary elements with the given attributes (the
  // environment's ports, whose excitations and outputs need them) and those touching the
  // region's Dirichlet DOFs, uncracked on the boundaries of the cracked attributes.
  // Collective.
  RegionMeshRecords WriteRegionMesh(const std::string &model_path,
                                    const std::vector<int> &port_attributes,
                                    double length_scale, double length_unit,
                                    const std::vector<int> &cracked) const;

  // The wave ports in the environment (each wave port lies inside one side).
  std::vector<int> EnvironmentWavePorts() const;

  // Fingerprint of the environment, independent of the region, of the partition and of the
  // DOF numbering: the global counts of environment-interior and interface DOFs, and
  // r_k^T A_E(ω) r_k for three fixed fields r_k, applied with the partially assembled
  // environment operators. Collective.
  std::vector<double> EnvironmentFingerprint(double omega) const;

  // The centers of the fields r_k: those of the saved model, else the FingerprintCenters of
  // the environment.
  const std::array<std::array<double, 3>, 3> &FingerprintCenters() const
  {
    return fp_centers;
  }

  // Fingerprint of the environment part b_E of a right-hand side, independent of the
  // partition (which changes the basis of some Nédélec DOFs): whether b_E is nonzero, and
  // r_k^T b_E for the three fixed fields r_k (complex). Collective.
  std::vector<double> SourceFingerprint(const ComplexVector &b) const;

  // Whether a right-hand side has entries on Γ, which a model cannot hold: they would come
  // from the elements of both sides, and from the offline run. Collective.
  bool OnInterface(const ComplexVector &b) const;

private:
  SpaceOperator &space_op;
  LinearSolver solver;
  SymbolicFactorization ordering;
  bool online, expand = true, nested_dissection = false, region_only = false;
  EnvironmentCondensation condensation = EnvironmentCondensation::DEFAULT;
  long long leaf_rows = kNestedDissectionLeafRows;
  double compression_tol = 0.0;
  std::vector<int> region_attrs;
  SubstructureInterface iface;
  // The frequency of the last condensation (-1 before the first).
  double env_omega = -1.0;

  DrivenSubstructure(SpaceOperator &space_op, const std::vector<int> &region_attributes,
                     const std::vector<int> &environment_attributes,
                     const DrivenSubstructureModel *model, int region_mesh_interface,
                     double length_scale, LinearSolver solver,
                     SymbolicFactorization ordering, bool expand, bool nested_dissection,
                     EnvironmentCondensation condensation, long long leaf_rows,
                     double compression_tol);

  // The operator K + iω C - ω² M + A2(ω) of the environment, factored on its interior and
  // Γ: the lower-triangle pattern and the entries of the
  // frequency-independent parts in pattern order (the assembled operators are not kept).
  struct Side
  {
    std::vector<int> attrs;
    // Local true DOFs pinned in the side's operator: outside its interior and Γ.
    mfem::Array<int> pinned;
    // The factored system, on the side's interior and Γ (see SideSystem), with the entries
    // of the parts Kr, Ki, Cr, Ci, Mr, Mi on its pattern (empty if absent), and its rows
    // and entries extended by the bordering below until factored, when they are handed
    // over.
    std::unique_ptr<SideSystem> system;
    bool extra = false;  // A2(ω) is present
    // Whether the system is real (see Setup), factored in real arithmetic, and its local
    // entries at the first frequency, until factored: real (val_real), or complex.
    bool real = false;
    std::vector<std::complex<double>> val;
    std::vector<double> val_real;
    std::unique_ptr<SchurFactorization<std::complex<double>>> schur;
    std::unique_ptr<SchurFactorization<double>> schur_real;
    // The complex terms of a real system (see Setup): the Schur unknowns of their rows off
    // Γ (system indices, sorted, replicated), its local imaginary entries by pattern index
    // with their row and column among the Schur variables [those unknowns, Γ, the bordering
    // unknowns], and the imaginary entries of its bordering vectors there at the last
    // frequency.
    std::vector<HYPRE_BigInt> complex_rows;
    std::vector<std::array<int, 3>> imag_entries;
    std::vector<GridEntry<std::complex<double>>> border_imag;
    // The rank-one modal terms g s sᵀ of the side's wave ports, bordering the system: an
    // extra unknown y per term after those of the system, on the last rank, with the
    // entries √(gσ) s against the term's DOFs (local true DOFs, in the system) and -σ on
    // its diagonal (eliminating y adds g s sᵀ), σ = border. The entries follow those of the
    // pattern.
    std::vector<int> wave_ports, term_ports;
    std::vector<std::vector<int>> term_dofs;
    double border = 1.0;
    // The vectors y bordering the system (see Condense): an extra unknown per vector, after
    // those of the modal terms, on the last rank, a Schur variable with Γ, with the entries
    // a y against its support (local true DOFs) and none on its diagonal. a scales the
    // vector's largest entry at the first frequency to border, as MUMPS's BLR tolerance is
    // absolute after its scaling of the matrix.
    std::vector<std::vector<int>> border_dofs;
    std::vector<double> border_scale;
  };
  Side env;
  // This process's share of the lower triangle of the last condensation's S_E and, on rank
  // 0, the bordering vectors' condensations and pairings (see TakeBorder), with the grid of
  // the Schur complement (of Γ and the bordering unknowns) on all the processes (offline).
  std::vector<std::complex<double>> S, red_y, pair_y;
  std::unique_ptr<BlockCyclicGrid> schur_grid;
  // The grid of the real Schur complement of an environment with complex terms, onto their
  // unknowns, Γ and the bordering unknowns, before those unknowns' elimination; with
  // expand, that elimination's factors (see EliminateLeadingComplex).
  std::unique_ptr<BlockCyclicGrid> env_grid;
  std::vector<std::complex<double>> env_front;
  LdltFactors<std::complex<double>> env_kept;

  // The local true DOFs of the wave ports (each in the wave_ports of its side).
  std::map<int, std::vector<char>> wave_port_dofs;

  // The fixed fields r_k of the fingerprints (true DOFs), projected on first use, on every
  // process alike (also one without true DOFs, whose fields are empty).
  std::array<std::array<double, 3>, 3> fp_centers;
  mutable std::array<std::optional<Vector>, 3> fp_fields;
  const Vector &FingerprintField(int k) const;

  // The real and imaginary parts of the stiffness (op = 0), damping (1) or mass (2) matrix
  // of a side, assembled on its elements, with its pinned DOFs eliminated (null if zero).
  std::array<std::unique_ptr<mfem::HypreParMatrix>, 2> SideParts(const Side &side,
                                                                 int op) const;

  // The rank-one modal terms of a side's wave ports at ω with their ports, in a fixed
  // order.
  std::vector<std::pair<int, WavePortOperator::ModalCorrectionTerm>>
  ModalTerms(const Side &side, double omega);

  // The assembled parts of A2(ω) of a side, with the pinned DOFs eliminated.
  std::vector<std::unique_ptr<mfem::HypreParMatrix>> ExtraParts(const Side &side,
                                                                double omega);

  // The pattern and entries of a side at the first frequency, bordered by ny vectors.
  void Setup(Side &side, double omega, int ny, const VectorFunction &vector);

  // Factor a side (set up at ω), or refactor it at another frequency.
  void Factor(Side &side, double omega, int ny, const VectorFunction &vector);

  // The entries of a side at ω on its pattern, from its A2(ω), modal terms and bordering
  // vectors: complex, or real (T = double) for a real side but for its complex terms, the
  // imaginary entries of its bordering vectors then in border_imag.
  template <typename T>
  void Fill(const Side &side, double omega,
            const std::vector<std::unique_ptr<mfem::HypreParMatrix>> &extra,
            const std::vector<std::pair<int, WavePortOperator::ModalCorrectionTerm>> &terms,
            int ny, const VectorFunction &vector, std::vector<T> &val,
            std::vector<GridEntry<std::complex<double>>> *border_imag = nullptr) const;

  // The solution x (true DOFs) of a real environment's system (see Condense) on its
  // interior and Γ, for the right-hand side b on its interior (its other entries ignored)
  // and the values u_gamma on Γ (on rank 0, in interface order; 0 if empty), by the last
  // condensation's factors, kept with expand: the real and imaginary parts are reduced in
  // real arithmetic, the complex terms' unknowns solved by their kept elimination, and the
  // parts expanded. x may alias b. Collective.
  void SolveRealEnvironment(const ComplexVector &b,
                            const std::vector<std::complex<double>> &u_gamma,
                            ComplexVector &x);

  // The row among the Schur variables of a real side (see Side) of a local true DOF on Γ or
  // of its complex terms, -1 for another.
  int SchurRow(const Side &side, int i) const;

  // The entries of a real side's complex terms at ω, among its Schur variables (the lower
  // triangle), its bordering vectors' imaginary entries taken.
  std::vector<GridEntry<std::complex<double>>> ComplexTerms(Side &side, double omega) const;
};

// The lumped ports on the environment side (and its wave ports, as -index), with the
// attributes of each (see DrivenSubstructureModel::port_attributes), aborting for a lumped
// port touching Γ (its excitation and voltage would depend on both sides). Collective.
std::vector<int> EnvironmentPorts(const IoData &iodata, const DrivenSubstructure &ds,
                                  std::vector<int> &port_attributes);

// The index of x in y (relative tolerance tol), -1 if none.
int FindValue(const std::vector<double> &y, double x, double tol = 1.0e-10);

// The tolerance of the source fingerprint of an excitation (see
// DrivenSubstructureModel::SameSource): the modes of the environment's wave ports, and so
// their sources, are reproducible to their eigensolver tolerance over the spectral gap
// only.
double SourceTolerance(const IoData &iodata, const PortExcitations &port_excitations,
                       const std::vector<int> &env_ports, int excitation_idx);

}  // namespace palace

#endif  // PALACE_MODELS_DRIVEN_SUBSTRUCTURE_HPP
