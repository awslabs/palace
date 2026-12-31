// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_FLOQUET_PORT_OPERATOR_HPP
#define PALACE_MODELS_FLOQUET_PORT_OPERATOR_HPP

#include <array>
#include <complex>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include "fem/gridfunction.hpp"
#include "linalg/lowrank.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

class Units;
enum class ProblemType : char;
class MaterialOperator;
class MaterialPropertyCoefficient;

namespace config
{
struct FloquetPortData;
struct PeriodicBoundaryData;
}  // namespace config

// Flags controlling which subsystems use a given Floquet mode.
enum class FloquetModeUse : char
{
  None = 0,
  Output = 1,  // S-parameter CSV output (user-requested ±MaxOrder)
  Dtn = 2,     // DtN boundary correction (BZ-centered range)
  Both = 3     // Output and Dtn
};
inline bool HasFlag(FloquetModeUse u, FloquetModeUse flag)
{
  if (flag == FloquetModeUse::Output)
  {
    return u == FloquetModeUse::Output || u == FloquetModeUse::Both;
  }
  if (flag == FloquetModeUse::Dtn)
  {
    return u == FloquetModeUse::Dtn || u == FloquetModeUse::Both;
  }
  return u == flag;
}

// Represents a single diffraction order (m, n) with TE/TM polarization data.
struct FloquetOrder
{
  int m, n;            // Lattice indices (physical convention)
  FloquetModeUse use;  // Which subsystems use this order
  mfem::Vector B_mn;   // Transverse wavevector B_mn = m*b1 + n*b2
  // gamma_mn^2 = omega^2*mu*eps - |B_mn - k_F|^2 (freq-dependent), complex in a lossy
  // port medium. A mode carries power when FloquetPortData::ModalPower > 0.
  std::complex<double> gamma_sq;
  std::array<mfem::Vector, 2> e_pol;    // Polarization unit vector; 0 = TE, 1 = TM.
  std::array<ComplexVector, 2> v;       // Fourier projections; 0 = TE, 1 = TM.
  std::array<ComplexVector, 3> v_comp;  // Cartesian component projections.
};

// Low-rank complex operator: F*x = sum_k g_k v_k (v_k^H x), used for the Floquet port
// boundary matrix.
class LowRankComplexOperator : public ComplexOperator
{
private:
  LowRankComplexUpdate<true> update;

public:
  // The projection vectors are copied, so they need not outlive the operator.
  // Term k belongs to the block with id block[k], typically its port.
  LowRankComplexOperator(MPI_Comm comm, int n, const std::vector<const ComplexVector *> &v,
                         const std::vector<std::complex<double>> &g,
                         const std::vector<int> &block)
    : ComplexOperator(n), update(comm, n, v, g, block)
  {
  }

  void Mult(const ComplexVector &x, ComplexVector &y) const override;

  void AddMult(const ComplexVector &x, ComplexVector &y,
               const std::complex<double> a = 1.0) const override;
};

//
// Data for a single Floquet port boundary.
//
class FloquetPortData
{
public:
  int excitation;

  [[nodiscard]] constexpr bool HasExcitation() const { return excitation != 0; }
  const auto &GetAttrList() const { return attr_list; }

  // Access the enumerated orders (for CSV column setup).
  const auto &GetOrders() const { return orders; }
  // Unit normal of the port pointing out of the domain.
  const mfem::Vector &GetNormal() const { return port_normal; }
  // Area of the port, the area of the unit cell.
  double GetArea() const { return port_area; }
  // Propagation constant of the (0,0) TE mode, the Robin reference iγ₀/μ (complex in a port
  // medium with loss or gain), or zero (see Initialize).
  std::complex<double> GetGamma0() const { return gamma0; }

  // De-embedding factor exp(iγ_mn d) of the order (m, n) at the current frequency, with
  // the outgoing propagation constant γ_mn of the order and the offset d of the port: it
  // moves the reference plane of the S-parameters of the order by d into the model, both
  // for an outgoing order observed at the port and for the incident order of the port
  // when it is driven. 1 without an offset.
  std::complex<double> GetDeembeddingFactor(int m, int n) const;
  // The same for a wave with the normal propagation constant γ, such as a plane wave which
  // enters through the port.
  std::complex<double> GetDeembeddingFactor(std::complex<double> gamma) const
  {
    return std::exp(std::complex<double>(0.0, 1.0) * gamma * d_offset);
  }

  // Check if mode (m, n, is_te) is part of the incident excitation at this port.
  // For linear polarization (TE/TM), only one matches. For circular (RHC/LHC), both do.
  [[nodiscard]] bool IsIncidentMode(int m, int n, bool is_te) const
  {
    if (m != 0 || n != 0)
    {
      return false;
    }
    return is_te ? (std::abs(inc_alpha_te) > 1e-14) : (std::abs(inc_alpha_tm) > 1e-14);
  }

  // Get the complex polarization coefficient of the incident mode in the TE/TM basis of the
  // (0,0) order.
  [[nodiscard]] std::complex<double> GetIncidentAlpha(bool is_te) const;
  [[nodiscard]] bool HasCircularExcitation() const
  {
    return std::abs(inc_alpha_te) > 1e-14 && std::abs(inc_alpha_tm) > 1e-14;
  }

  // Orientation σ = ±1 of the TE and TM polarization vectors of order (m, n) about the
  // outward normal of the port, the sign of (ê_TE × ê_TM) · n. The circular polarizations
  // rotate by the right-hand rule about the direction of propagation, so that right-hand
  // circular is (ê_TE + iσ ê_TM)/√2 for the wave which enters the domain, and
  // (ê_TE − iσ ê_TM)/√2 for a wave which leaves it. σ is 1 at oblique incidence, and −1
  // at normal incidence on a port whose normal points along a negative coordinate axis.
  [[nodiscard]] double GetOrientation(int m, int n) const;

  FloquetPortData(const config::FloquetPortData &data,
                  const config::PeriodicBoundaryData &periodic, const Units &units,
                  const MaterialOperator &mat_op, mfem::ParFiniteElementSpace &nd_fespace);

  // Update propagation constants for given omega. Cached.
  void Initialize(double omega);

  // Static utility functions (public for testability).
  static void ComputeReciprocalLattice(const mfem::Vector &a1, const mfem::Vector &a2,
                                       mfem::Vector &b1, mfem::Vector &b2);
  // DtN eigenvalue λ of a mode, TE: γ, TM: ω²με/γ, so that the mode's tangential
  // magnetic field is (λ / (ωμ)) n × e and its time-averaged power through the port is
  // |e|² Re{λ} |Γ| / (2ωμ) per unit amplitude.
  static std::complex<double> DtNEigenvalue(bool is_te, std::complex<double> gamma,
                                            double omega, std::complex<double> mu_eps);

  static int ComputeBZOffset(const mfem::Vector &kF_unwrapped,
                             const mfem::Vector &kF_wrapped, const mfem::Vector &b,
                             double b_sq);

  // Append this port's DtN correction terms (projection vector and coefficient) for the
  // boundary operator F(omega).
  void AddBoundaryTerms(std::vector<const ComplexVector *> &v,
                        std::vector<std::complex<double>> &g) const;

  // Compute the DtN correction coefficient g_correction for a single mode at the current
  // frequency. Returns 0 if the mode should be skipped (negligible or near-cutoff cap).
  // Used by both AddBoundaryTerms and the ROM projection.
  std::complex<double> ComputeDtNCorrectionCoeff(const FloquetOrder &order,
                                                 bool is_te) const;

  // S-parameter for all orders which carry power at the current frequency, relative to the
  // unit-power incident wave of the excitation. If subtract_incident is true (the driving
  // port), subtracts the incident field contribution from the (0,0) modes (total →
  // scattered field conversion), which requires that the incident (0,0) mode carries
  // power. A port which is not driven needs no incident wave, and its specular order may be
  // below cutoff.
  // Returns S-parameters in the TE/TM linear basis (always).
  // Circular rotation, if needed, is applied by the caller.
  std::map<std::tuple<int, int, bool>, std::complex<double>>
  GetAllSParameters(const GridFunction &E, bool subtract_incident = false) const;

  // Get the number of propagating modes (orders and polarizations) which carry power at the
  // current frequency.
  int NumPropagatingOrders() const;

  // Add excitation vector contribution directly to the RHS.
  // The incident field is normalized to inject 1 W (nondimensional) through the port,
  // consistent with lumped and wave port conventions.
  bool AddExcitationVector(double omega, ComplexVector &RHS) const;

  // Coefficients s_p of the excitation vector Σ_p s_p conj(v_p) of the (0,0) TE (p = 0)
  // and TM (p = 1) modes.
  std::array<std::complex<double>, 2> GetExcitationCoefficients(double omega) const;

private:
  const MaterialOperator &mat_op;
  mfem::Array<int> attr_list;

  // Lattice and reciprocal lattice vectors.
  mfem::Vector a1, a2, b1, b2;

  // Bloch wave vector (BZ-wrapped, from MaterialOperator).
  mfem::Vector k_F;

  // Port geometry, with the normal pointing out of the domain.
  mfem::Vector port_normal;
  double port_area;

  // Offset distance for S-parameter de-embedding (nondimensional).
  double d_offset;

  // Material properties at the port.
  // mu_r * eps_r (for propagation constant), at omega0: complex for a frequency-dependent
  // port medium, μ_r ε_w(iω) with the wave permittivity of its model and conductivity.
  std::complex<double> mu_eps_port;
  double mu_eps_port_inf;  // mu_r * eps_r with the high-frequency permittivity
  int port_material = -1;  // Frequency-dependent material (model) of the port medium
  double mu_r_port;        // mu_r (for DtN coefficient and excitation)

private:
  // Diffraction order limits.
  int max_order_m, max_order_n;

  // All Floquet orders with pre-assembled projection vectors.
  std::vector<FloquetOrder> orders;

  // Frequency cache.
  double omega0 = 0.0;
  std::complex<double> gamma0 = 0.0;

  // BZ wrapping offset: when MaterialOperator wraps k_F by subtracting G = bz_m*b1+bz_n*b2,
  // the Fourier projection kernel must be shifted accordingly. Mode labels remain physical.
  // The offset is frequency-dependent when FloquetReferenceFrequency is used.
  int bz_m = 0, bz_n = 0;

  // Unwrapped config k_F (in Lc units, before BZ wrapping and frequency scaling).
  // Stored for computing frequency-dependent BZ offsets.
  mfem::Vector kF_config_Lc;

  // Incident polarization coefficients: the amplitudes of the TE and TM parts of the
  // unit-power incident wave in units of √W, so that |α_TE|² + |α_TM|² = 1.
  // TE: (1,0). TM: (0,1). RHC: (1,j)/√2. LHC: (1,-j)/√2, for a TE/TM pair which is
  // right-handed about the port normal (GetIncidentAlpha applies the orientation). TE and
  // TM carry different powers per unit tangential field at oblique incidence, so the equal
  // powers keep a circular wave circular there.
  std::complex<double> inc_alpha_te, inc_alpha_tm;

  // MPI communicator.
  MPI_Comm comm;

  // Compute the DtN eigenvalues and the field amplitudes of the unit-power incident wave,
  // for AddExcitationVector.
  struct IncidentNormalization
  {
    std::complex<double> gamma_00;      // Propagation constant of the (0,0) mode
    std::complex<double> lambda_te_00;  // TE DtN eigenvalue: γ
    std::complex<double> lambda_tm_00;  // TM DtN eigenvalue: ω²με/γ
    // Tangential field amplitudes of the TE (0) and TM (1) parts, α_p / √(Re{λ_p} |Γ| /
    // (2ωμ)), for the real power Re{λ_p} |Γ| / (2ωμ) per unit amplitude.
    std::array<std::complex<double>, 2> amplitude;
  };
  IncidentNormalization ComputeIncidentNormalization(double omega) const;

  // The real power per unit amplitude of a mode at the current frequency, Re{λ} (up to the
  // factor |Γ| / (2ωμ)): positive for a mode which carries power, also in a lossy medium
  // where Re{γ²} ≤ 0, zero for a lossless evanescent mode and at cutoff, and negative for
  // an evanescent mode in a medium with gain.
  double ModalPower(const FloquetOrder &order, bool is_te) const;

  // Compute the full DtN coefficient g_full (NOT the correction g_full - g_uniform).
  // Used internally by ComputeDtNCorrectionCoeff.
  std::complex<double> ComputeDtNFullCoeff(const FloquetOrder &order, bool is_te) const;

  void EnumerateOrders();
  void AssembleFourierProjections(mfem::ParFiniteElementSpace &nd_fespace);
  void UpdateModeVector(FloquetOrder &order, bool is_te) const;
};

//
// Manager class for all Floquet port boundaries.
//
class FloquetPortOperator
{
private:
  const MaterialOperator &mat_op;
  std::map<int, FloquetPortData> ports;
  MPI_Comm comm;
  int n;

public:
  FloquetPortOperator(const std::map<int, config::FloquetPortData> &floquetport,
                      const config::PeriodicBoundaryData &periodic,
                      ProblemType problem_type, const Units &units,
                      const MaterialOperator &mat_op,
                      mfem::ParFiniteElementSpace &nd_fespace);

  const FloquetPortData &GetPort(int idx) const { return ports.at(idx); }
  auto begin() const { return ports.begin(); }
  auto end() const { return ports.end(); }
  auto Size() const { return ports.size(); }
  bool Empty() const { return ports.empty(); }

  // Initialize all ports for the given frequency.
  void Initialize(double omega);

  // Get the combined low-rank boundary operator F(omega) for all Floquet ports.
  // Returns nullptr if no Floquet ports are configured or no order needs a correction.
  std::unique_ptr<ComplexOperator> GetExtraSystemOperator(double omega);

  // Add Robin boundary mass coefficient (iγ₀/μ) for absorption on Floquet port faces.
  void AddExtraSystemBdrCoefficients(double omega, MaterialPropertyCoefficient &fbr,
                                     MaterialPropertyCoefficient &fbi);

  // Add excitation vector contributions for the given excitation index.
  bool AddExcitationVector(int excitation_idx, double omega, ComplexVector &RHS);

  // Collect all boundary attributes from all Floquet ports.
  mfem::Array<int> GetAttrList() const;

  // The index of the port through which a plane wave with the given propagation direction
  // enters the domain, if it enters through exactly one port and propagates along none.
  std::optional<int> GetIlluminatedPort(const mfem::Vector &direction) const;
};

}  // namespace palace

#endif  // PALACE_MODELS_FLOQUET_PORT_OPERATOR_HPP
