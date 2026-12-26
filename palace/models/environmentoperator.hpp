// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_ENVIRONMENT_OPERATOR_HPP
#define PALACE_MODELS_ENVIRONMENT_OPERATOR_HPP

#include <array>
#include <complex>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "fem/substructure.hpp"
#include "linalg/blockcyclic.hpp"
#include "linalg/blrsymmetric.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/drivensubstructure.hpp"

namespace palace
{

class IoData;
class SpaceOperator;

//
// The environment of an online driven substructuring run, condensed onto the interface Γ by
// its saved model (see DrivenSubstructureModel): its Schur complement S_E(ω), the
// condensation g_E(ω) of the sources of the excitations, and the values of its ports, at
// the frequencies of an exact model or anywhere between the samples of a rational one. The
// region is then the driven problem on its elements with S_E(ω) added on Γ (see the
// SpaceOperator of an environment).
//
// The terms at a frequency are those of the model's record there, or of the combination
// Σ_k c_k(ω) of its records with the barycentric coefficients of a rational model, on the
// current interface, each process holding its rows of Γ. They are formed when a frequency
// is first asked for, and held until another one is: the calls are collective, for the
// frequencies in turn. The records of a rational model are held for the terms of a reduced
// model of the region (see RomOperator), S_E by the shares of the processes of its lower
// triangle as recorded, as in the model file: only S_E(ω) is formed on the grid, for the
// factorization of the region.
//
class EnvironmentOperator
{
public:
  // Record j of a model (in the saved basis): each process its share of the lower triangle
  // of S_E (see TriangleShare), then root the parts after it (see
  // DrivenSubstructureModel::Flatten). Called on every process, in turn. Collective.
  using RecordFunction = std::function<std::vector<std::complex<double>>(std::size_t)>;

  // The environment's part of the solution E of the region and Γ of an excitation at the
  // frequency of the last record, set on the environment's interior (see
  // DrivenSubstructure::ExpandEnvironment). Collective.
  using ExpandFunction = std::function<void(int, double, ComplexVector &)>;

  // Read the model and check it against the run: the environment (its record and, on the
  // full mesh, the fingerprint of its operator), the interface, the environment's ports,
  // the sources of the excitations and the frequencies of the sweep. Call before the
  // region is set up, on the operators of the full problem. grid_procs: the number of
  // processes of the grid of the dense matrices on Γ (by default, see BlockCyclicGrid).
  // Collective.
  EnvironmentOperator(const IoData &iodata, SpaceOperator &space_op, int grid_procs = 0);

  // A model of this run's environment, condensed offline on the full mesh: rational, with
  // its samples as records, taken here, or exact, at the frequencies of the sweep, whose
  // records are taken when the sweep reaches them, and which can expand the environment's
  // part of a solution there. Collective.
  EnvironmentOperator(const IoData &iodata, SpaceOperator &space_op,
                      const DrivenSubstructureModel &sampled, const RecordFunction &record,
                      const ExpandFunction &expand = {});
  ~EnvironmentOperator();

  // Whether the mesh is a mesh of the region alone, read with the model's collar.
  bool RegionMesh() const { return region_mesh; }

  // Whether the environment's part of a solution is known (an offline exact sweep, at the
  // frequency of its last record), and that part set in the solution E of the region and Γ
  // of an excitation at ω (see ExpandFunction). Collective.
  bool Expands() const { return static_cast<bool>(expand); }
  void Expand(int excitation_idx, double omega, ComplexVector &E) const
  {
    expand(excitation_idx, omega, E);
  }

  // The domain attributes of the region.
  const std::vector<int> &RegionAttributes() const { return region_attrs; }

  // The true DOFs the region pins, those of the environment off Γ: its interior and, on
  // the mesh of the region, the other DOFs of the environment elements it keeps.
  const mfem::Array<int> &PinnedTrueDofs() const { return pinned; }

  // The environment's lumped ports (index) and wave ports (-index).
  const std::vector<int> &Ports() const { return env_ports; }

  // On the mesh of the region, the boundary attributes of the environment elements it holds
  // (see EnvironmentRecord::bdr_attributes).
  const std::vector<int> &EnvironmentBoundaryAttributes() const
  {
    return model.environment.bdr_attributes;
  }

  // y += R_Γᵀ S_E(ω) R_Γ x.
  void AddMult(double omega, const ComplexVector &x, ComplexVector &y);

  // The dense matrices on Γ (S_E and its records) are 2D block cyclic on this grid, that of
  // the Schur complement of the region (see RegionSolver).
  const BlockCyclicGrid &Grid() const { return *grid; }

  // C += S_E(ω) for the local part C of a matrix on Grid().
  void AddSchurBlocks(double omega, std::vector<std::complex<double>> &C);

  // The interface Γ of the run, in its order (see SubstructureInterface).
  const SubstructureInterface &Interface() const { return iface; }

  // RHS += R_Γᵀ g_E(ω) of an excitation; false if it has no sources in the environment.
  bool AddExcitation(int excitation_idx, double omega, ComplexVector &RHS);

  // The environment's lumped port voltages (V) and wave port overlaps (S) for a solution E
  // of an excitation at ω, or for its values on Γ on this process (in interface order, as
  // LocalInterfaceValues gives them).
  void PortValues(int excitation_idx, double omega, const ComplexVector &E,
                  std::map<int, std::complex<double>> &V,
                  std::map<int, std::complex<double>> &S);
  void PortValues(int excitation_idx, double omega,
                  const std::vector<std::complex<double>> &e_gamma,
                  std::map<int, std::complex<double>> &V,
                  std::map<int, std::complex<double>> &S);

  // The values of a real vector on Γ on this process, in interface order.
  std::vector<double> LocalInterfaceValues(const Vector &x) const;

  // A rational model: its number of records, their coefficients c_k(ω), y += R_Γᵀ S_k R_Γ x
  // for record k, and v = R_Γᵀ g_k of an excitation (false if it has no sources in the
  // environment). With a modal part (see DrivenSubstructureModel::ModalPart), the records
  // are followed by its terms, kModalTerms a mode: the products u_p u_qᵀ of its couplings
  // (made symmetric, six), with no sources, then its couplings u_p as the sources'
  // (three), with none of S_E, for p, q of K, C and M.
  static constexpr int kModalTerms = 9;
  std::size_t NumRecords() const { return records.size() + kModalTerms * modal_u.size(); }
  std::vector<std::complex<double>> Coefficients(double omega) const;
  void RecordAddMult(std::size_t k, const ComplexVector &x, ComplexVector &y) const;

  // For a real vector: y += the real or imaginary part of R_Γᵀ S_k R_Γ x, and the pairings
  // v_Γᵀ g_k of v with the condensed sources of an excitation of every record k (empty if
  // it has no sources in the environment).
  void RecordAddMultPart(std::size_t k, bool imag, const Vector &x, Vector &y) const;
  std::vector<std::complex<double>> RecordExcitationPairings(int excitation_idx,
                                                             const Vector &v) const;

  MPI_Comm GetComm() const { return comm; }

private:
  EnvironmentOperator(const IoData &iodata, SpaceOperator &space_op,
                      const DrivenSubstructureModel *sampled, const RecordFunction &record,
                      int grid_procs);

  MPI_Comm comm;
  const bool root;
  const std::string model_path;
  std::vector<int> region_attrs;
  DrivenSubstructureModel model;
  // The records of an exact model of this run, and its expansion (see the constructor).
  RecordFunction exact_records;
  ExpandFunction expand;
  bool region_mesh = false;
  int nG = 0, np = 0, ne = 0;
  std::vector<int> env_ports;
  SignatureMap gamma_map;  // the saved interface on the current one
  // The current interface DOFs each saved one adds to, with M^-T's coefficients, and the
  // layouts of the records in the model file.
  std::vector<std::vector<std::pair<int, double>>> saved_to_current;
  std::vector<DrivenSubstructureModel::RecordLayout> record_layout;
  // The model column of each excitation with environment sources (absent: none).
  std::map<int, int> ex_col;
  mfem::Array<int> pinned;

  // The interface, and the local true DOFs of Γ on this process, in interface order.
  SubstructureInterface iface;
  std::vector<int> gamma_local;

  // A record: S_E, the local part of S_E on the grid on the current interface or (for the
  // records of a rational model) the share of this process of its lower triangle as
  // recorded (see TriangleShare); for a real record of a rational model (see
  // DrivenSubstructureModel::AppendRecord), the share Sr of its real part instead, and its
  // imaginary part U diag(lambda) U^T by U whole on root (in the saved basis) and, on the
  // current interface, the rows of U of the rows and columns of the grid of this process
  // (U_rows and U_cols, column-major); and on the current interface, the rows of Γ of this
  // process of the condensed sources g (per model column) and of the port functionals h
  // (per port), and c (ports x model columns, column-major) on every process. A record of
  // a rational model in block low-rank form (compressed, see BlrSymmetric) holds the real
  // part as Br, or S as Bc, instead of the share.
  struct Rows
  {
    std::vector<std::complex<double>> S;
    bool real = false, compressed = false;
    std::vector<double> Sr, lambda, U, U_rows, U_cols;
    BlrSymmetric<double> Br;
    BlrSymmetric<std::complex<double>> Bc;
    std::vector<std::vector<std::complex<double>>> g, h;
    std::vector<std::complex<double>> c;
  };

  // The couplings uK, uC and uM of the modal part's modes on the current interface, all of
  // Γ on every process.
  std::vector<std::array<std::vector<std::complex<double>>, 3>> modal_u;
  // The couplings p and q of the product of a modal term t < 6 (see NumRecords).
  static std::array<int, 2> ModalPair(int t);
  // rows += the rows of Γ of this process of Σ_m coef(m) u_m(ω), on the current interface.
  void AddModalRows(double omega,
                    const std::function<std::complex<double>(std::size_t)> &coef,
                    std::vector<std::complex<double>> &rows) const;
  // The values on all of Γ of the product of modal term k (see NumRecords) with x on all of
  // Γ.
  template <typename T>
  std::vector<std::complex<double>> ModalProduct(std::size_t k,
                                                 const std::vector<T> &x) const;

  // The records of a rational model, and the terms at ω: S_E and g at omega_cur, c and h at
  // omega_fun.
  std::vector<Rows> records;
  double omega_cur = std::numeric_limits<double>::quiet_NaN();
  double omega_fun = std::numeric_limits<double>::quiet_NaN();
  Rows cur;

  // The grid of the dense matrices on Γ, and the global rows and columns of the local part.
  std::optional<BlockCyclicGrid> grid;
  std::vector<int> grid_rows, grid_cols;

  // The blocks of the records in block low-rank form (null for records by their shares).
  std::shared_ptr<const BlrLayout> blr;

  // A record from the shares of the processes (see RecordFunction), or record j of the
  // model file, whose S_E each process reads a share of (or its blocks of, for a record in
  // block low-rank form), with S_E on the grid (on_grid) or by the shares or blocks, and
  // the record from the parts after S_E on root. Collective.
  Rows Distribute(std::vector<std::complex<double>> &&x, bool on_grid) const;
  Rows ReadRecord(int j, bool on_grid) const;
  Rows DistributeVectors(const std::complex<double> *tail) const;
  // A record of shares, real (Sr with its imaginary part) or complex (S), held in block
  // low-rank form instead, within model.compression_tol times norm (its ‖S_E‖₂).
  // Collective.
  void Compress(Rows &rows, double norm) const;
  // The blocks of this process of a record in block low-rank form whose blocks start at
  // byte pos of the model file, of those ranks in order.
  template <typename T>
  BlrSymmetric<T> ReadBlocks(long long pos, const std::vector<int> &block_ranks) const;

  // S_E on the grid on the current interface from the shares of its lower triangle as
  // recorded: each entry, mapped onto the current interface, goes to the processes holding
  // the entries it adds to. Collective.
  std::vector<std::complex<double>>
  ToGrid(const std::vector<std::complex<double>> &share) const;

  // S_E of the record whose payload starts at byte pos of the model file (or its real part,
  // for T double), on the grid (each process reads an equal share of its lower triangle,
  // as ToGrid maps), or the share of this process. Collective.
  template <typename T>
  std::vector<T> ReadSchur(long long pos) const;
  template <typename T>
  std::vector<T> ReadShare(long long pos) const;

  // The imaginary part of a real record, from lambda and U on root: rows.lambda on every
  // process, U whole on root and its rows of the grid's rows and columns of this process.
  // Collective.
  void SetImaginaryPart(Rows &rows, std::vector<double> &&lambda,
                        std::vector<double> &&U) const;
  // C += Σ_k a_k i U_k diag(lambda_k) U_k^T for the real records k, C the local part of a
  // matrix on the grid.
  void AddImaginaryParts(const std::vector<std::complex<double>> &a,
                         const std::vector<Rows> &recs,
                         std::vector<std::complex<double>> &C) const;
  // C += A B^T for the rows A (rows of the grid of this process x k) and B (its columns x
  // k) of two factors, column-major, C the local part of a matrix on the grid.
  void AddGridProduct(const std::vector<std::complex<double>> &A,
                      const std::vector<std::complex<double>> &B, int k,
                      std::vector<std::complex<double>> &C) const;
  // C += the modal part at ω (see DrivenSubstructureModel::ModalPart) on the grid.
  void AddModalGrid(double omega, std::vector<std::complex<double>> &C) const;
  // C = Σ_k a_k S_k of the records in block low-rank form, on the grid (the real records'
  // real parts only). Collective.
  void CompressedToGrid(const std::vector<std::complex<double>> &a,
                        const std::vector<const Rows *> &recs,
                        std::vector<std::complex<double>> &C) const;

  // Form the terms of the operator (S_E and g) at ω, or the port functionals (c and h),
  // unless they are held (an exact model reads them whole).
  void Prepare(double omega);
  void PrepareFunctionals(double omega);

  // The values of Γ of a vector on this process, in interface order, and those of all of
  // Γ (on every process).
  std::vector<std::complex<double>> LocalInterfaceValues(const ComplexVector &x) const;
  std::vector<std::complex<double>> AllInterfaceValues(const ComplexVector &x) const;
  std::vector<double> AllInterfaceValues(const Vector &x) const;

  // y = S x on all of Γ (on every process), for a matrix S on the grid (its local part), or
  // for the S_E of a record from the share of this process of its lower triangle, with its
  // entries as entry(S_ab) gives them (for a real x, a real or imaginary part), and coef
  // times the imaginary part U diag(lambda) U^T of a real record imag. Collective.
  std::vector<std::complex<double>>
  Product(const std::vector<std::complex<double>> &S,
          const std::vector<std::complex<double>> &x) const;
  template <typename T, typename V, typename Entry>
  std::vector<T> ShareProduct(const std::vector<V> &S, const std::vector<T> &x, Entry entry,
                              const Rows *imag = nullptr, T coef = T(0.0)) const;
  // The same with the product of this process given in the saved basis, local(xs, ys)
  // adding its part of S xs to ys, as for the blocks of a record in block low-rank form.
  template <typename T, typename Local>
  std::vector<T> SavedProduct(const std::vector<T> &x, Local local,
                              const Rows *imag = nullptr, T coef = T(0.0)) const;
  // y += R_Γᵀ y_Γ for the values y_Γ of all of Γ.
  void AddInterfaceValues(const std::vector<std::complex<double>> &yG,
                          ComplexVector &y) const;
};

}  // namespace palace

#endif  // PALACE_MODELS_ENVIRONMENT_OPERATOR_HPP
