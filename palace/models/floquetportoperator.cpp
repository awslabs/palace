// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "floquetportoperator.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <fmt/core.h>
#include <mfem.hpp>
#include "fem/integrator.hpp"
#include "linalg/densematrix.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/prettyprint.hpp"

namespace palace
{

using namespace std::complex_literals;

// =============================================================================
// LowRankComplexOperator
// =============================================================================

void LowRankComplexOperator::Mult(const ComplexVector &x, ComplexVector &y) const
{
  y = 0.0;
  AddMult(x, y, 1.0);
}

void LowRankComplexOperator::AddMult(const ComplexVector &x, ComplexVector &y,
                                     const std::complex<double> a) const
{
  // The Floquet DtN operator: F = Σ g_k v_k v_kᴴ / |Γ| (with 1/|Γ| absorbed into g_k).
  update.AddMult(x, y, a);
}

namespace
{

void ComputePolarization(const mfem::Vector &kt, const mfem::Vector &port_normal,
                         mfem::Vector &e_te, mfem::Vector &e_tm);

constexpr int PolIndex(bool is_te)
{
  return is_te ? 0 : 1;
}

}  // namespace

// =============================================================================
// FloquetPortData
// =============================================================================

FloquetPortData::FloquetPortData(const config::FloquetPortData &data,
                                 const config::PeriodicBoundaryData &periodic_data,
                                 const Units &units, const MaterialOperator &mat_op_ref,
                                 mfem::ParFiniteElementSpace &nd_fespace)
  : excitation(data.excitation), mat_op(mat_op_ref), a1(3), a2(3), b1(3), b2(3), k_F(3),
    port_normal(3), comm(nd_fespace.GetComm())
{
  // Set incident polarization coefficients: E_inc = α_TE ê_TE + α_TM ê_TM.
  const double inv_sqrt2 = 1.0 / std::numbers::sqrt2;
  if (data.inc_polarization == "TE")
  {
    inc_alpha_te = 1.0;
    inc_alpha_tm = 0.0;
  }
  else if (data.inc_polarization == "TM")
  {
    inc_alpha_te = 0.0;
    inc_alpha_tm = 1.0;
  }
  else if (data.inc_polarization == "RHC")
  {
    inc_alpha_te = inv_sqrt2;
    inc_alpha_tm = std::complex<double>(0.0, inv_sqrt2);
  }
  else if (data.inc_polarization == "LHC")
  {
    inc_alpha_te = inv_sqrt2;
    inc_alpha_tm = std::complex<double>(0.0, -inv_sqrt2);
  }
  else
  {
    MFEM_ABORT("Unknown IncidentPolarization: " << data.inc_polarization
                                                << ". Expected TE, TM, RHC, or LHC.");
  }

  // Store boundary attributes.
  attr_list.Append(data.attributes.data(), static_cast<int>(data.attributes.size()));

  // Floquet ports require periodic boundary conditions in the transverse directions.
  // The periodic mesh provides DOF identification on opposite faces, and the Floquet
  // wave vector (if nonzero) provides the Bloch phase shift.
  const auto &periodic = periodic_data;
  MFEM_VERIFY(periodic.boundary_pairs.size() == 2,
              "FloquetPort requires exactly two periodic boundary pairs under "
              "\"Boundaries\"/\"Periodic\"/\"BoundaryPairs\" for the two transverse "
              "periodic directions.");

  auto &mesh = *nd_fespace.GetParMesh();
  auto bdr_marker = mesh::BdrAttrToMarker(mesh, attr_list, true);

  // Extract lattice vectors. If periodic boundary pairs with translations are specified,
  // use them. Otherwise, infer from the port face bounding box (works for axis-aligned
  // rectangular cells with built-in mesh periodicity).
  double mesh_scale = units.GetMeshLengthRelativeScale();
  // The translation component of each affine transform is the lattice vector (in mesh
  // units). Nondimensionalize by dividing by Lc/L0.
  for (int i = 0; i < 3; i++)
  {
    a1(i) = periodic.boundary_pairs[0].affine_transform[i * 4 + 3] / mesh_scale;
    a2(i) = periodic.boundary_pairs[1].affine_transform[i * 4 + 3] / mesh_scale;
  }
  // Fall back to port geometry if translations are missing (e.g., auto-detected periodicity
  // from Gmsh setPeriodic).
  if (a1.Norml2() < 1e-12 || a2.Norml2() < 1e-12)
  {
    // Infer lattice vectors from the port face bounding box. This works for axis-aligned
    // rectangular periodic cells where the port face spans the full unit cell.
    mfem::Vector bbmin, bbmax;
    mesh::GetAxisAlignedBoundingBox(mesh, bdr_marker, true, bbmin, bbmax);
    mfem::Vector extent(3);
    for (int i = 0; i < 3; i++)
    {
      extent(i) = bbmax(i) - bbmin(i);
    }

    // The two tangential directions with the largest extents are the lattice directions.
    // Sort dimensions by extent to identify the two periodic directions.
    int dirs[3] = {0, 1, 2};
    std::sort(dirs, dirs + 3, [&](int a, int b) { return extent(a) > extent(b); });

    a1 = 0.0;
    a2 = 0.0;
    a1(dirs[0]) = extent(dirs[0]);
    a2(dirs[1]) = extent(dirs[1]);

    MFEM_VERIFY(a1.Norml2() > 1e-12 && a2.Norml2() > 1e-12,
                "Could not infer lattice vectors from port face bounding box. "
                "Please specify BoundaryPairs with Translation vectors.");
  }

  // Bloch wave vector: use the BZ-wrapped value from MaterialOperator so the port is
  // consistent with the bulk ∇_F bilinear form. The Floquet port must use the same BZ
  // convention as the volume solve for correct Fourier extraction (v^T E).
  const auto &kF_mat = mat_op.GetWaveVector();
  for (int i = 0; i < 3; i++)
  {
    k_F(i) = (i < kF_mat.Size()) ? kF_mat(i) : 0.0;
  }

  // Compute reciprocal lattice (MUST be before BZ offset which uses b1, b2).
  ComputeReciprocalLattice(a1, a2, b1, b2);

  // Store the unwrapped config kF (Lc units) for frequency-dependent BZ offset.
  kF_config_Lc.SetSize(3);
  for (int i = 0; i < 3; i++)
  {
    kF_config_Lc(i) =
        (i < static_cast<int>(periodic.wave_vector.size())) ? periodic.wave_vector[i] : 0.0;
  }

  // Compute the BZ wrapping offset at the reference frequency.
  {
    const auto &kF_bz = mat_op.GetWaveVectorBZ();
    mfem::Vector kF_wrapped(3);
    for (int i = 0; i < 3; i++)
    {
      kF_wrapped(i) = (i < kF_bz.Size()) ? kF_bz(i) : 0.0;
    }
    bz_m = ComputeBZOffset(kF_config_Lc, kF_wrapped, b1, b1 * b1);
    bz_n = ComputeBZOffset(kF_config_Lc, kF_wrapped, b2, b2 * b2);
    if (bz_m != 0 || bz_n != 0)
    {
      Mpi::Print(" Floquet port: BZ wrapping at ref freq (shift = {:d}*b1 + {:d}*b2)\n",
                 bz_m, bz_n);
    }
  }

  // Compute port normal and area using geodata utilities.
  {
    port_normal = mesh::GetSurfaceNormal(mesh, bdr_marker);
    port_area = mesh::GetSurfaceArea(mesh, bdr_marker);
  }

  // Material properties at the port: find the volume element adjacent to any boundary
  // element on the port face and look up its mu_r, eps_r. In parallel, not all ranks may
  // have port boundary elements — use MPI reduction to broadcast the found attribute.
  {
    int port_vol_attr = -1;
    double outward_sign = 0.0;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      int battr = mesh.GetBdrAttribute(be);
      if (attr_list.Find(battr) < 0)
      {
        continue;
      }
      int f, o;
      mesh.GetBdrElementFace(be, &f, &o);
      int iel1, iel2;
      mesh.GetFaceElements(f, &iel1, &iel2);
      int iel = (iel1 >= 0) ? iel1 : iel2;
      if (iel >= 0)
      {
        port_vol_attr = mesh.GetAttribute(iel);
        // The normal points out of the domain when it points from the center of the
        // adjacent element to that of the boundary element.
        mfem::Vector x_el(mesh.SpaceDimension()), x_be(mesh.SpaceDimension());
        mesh.GetElementCenter(iel, x_el);
        mfem::Array<int> verts;
        mesh.GetBdrElementVertices(be, verts);
        x_be = 0.0;
        for (int v : verts)
        {
          x_be.Add(1.0 / verts.Size(), mfem::Vector(mesh.GetVertex(v), x_be.Size()));
        }
        x_be -= x_el;
        outward_sign = (x_be * port_normal > 0.0) ? 1.0 : -1.0;
        break;
      }
    }
    // Look up material properties on the rank that found the boundary element, then
    // broadcast. The CEED attribute map is rank-local (only includes attributes of elements
    // owned by this rank), so mat_op.GetLightSpeedMin(attr) would fail on ranks that don't
    // own elements with that volume attribute.
    double c_local = -1.0;
    double muinv_local = -1.0;
    if (port_vol_attr > 0)
    {
      c_local = mat_op.GetLightSpeedMin(port_vol_attr);
      muinv_local = mat_op.GetInvPermeability(port_vol_attr)(0, 0);
      port_material = mat_op.GetFrequencyDependentPermittivityModelMaterial(port_vol_attr);
    }

    // Broadcast from the rank that found a valid attribute.
    int found_rank = (port_vol_attr > 0) ? Mpi::Rank(comm) : Mpi::Size(comm);
    Mpi::GlobalMin(1, &found_rank, comm);
    MFEM_VERIFY(found_rank < Mpi::Size(comm),
                "Could not find volume element adjacent to Floquet port!");
    MPI_Bcast(&c_local, 1, MPI_DOUBLE, found_rank, comm);
    MPI_Bcast(&muinv_local, 1, MPI_DOUBLE, found_rank, comm);
    MPI_Bcast(&port_material, 1, MPI_INT, found_rank, comm);
    MPI_Bcast(&outward_sign, 1, MPI_DOUBLE, found_rank, comm);
    outward_normal = port_normal;
    outward_normal *= outward_sign;

    MFEM_VERIFY(c_local > 0.0, "Invalid material speed of light at Floquet port!");
    mu_eps_port = mu_eps_port_inf = 1.0 / (c_local * c_local);
    mu_r_port = 1.0 / muinv_local;
  }

  // Determine max diffraction order.
  if (data.max_order >= 0)
  {
    max_order_m = data.max_order;
    max_order_n = data.max_order;
  }
  else
  {
    // Auto-compute: start with a safe default, will be refined in Initialize().
    max_order_m = 3;
    max_order_n = 3;
  }

  // Cap MaxOrder at the mesh Nyquist limit: p-th order elements can resolve Fourier
  // modes with |B|×h < p×π. Beyond this, projections alias to ~0 with default quadrature.
  {
    double h_max = 0.0;
    mfem::DenseMatrix JtJ;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      if (bdr_marker[mesh.GetBdrAttribute(be) - 1])
      {
        // The largest stretch of the boundary element is the largest singular value of
        // its Jacobian, which has more rows than columns: the square root of the largest
        // eigenvalue of JᵀJ. DenseMatrix::CalcSingularvalue requires a square matrix.
        auto *T = mesh.GetBdrElementTransformation(be);
        T->SetIntPoint(&mfem::Geometries.GetCenter(T->GetGeometryType()));
        // The boundary Jacobian is not square and CalcSingularvalue only checks that in
        // debug builds, so take the largest singular value from J^T J instead.
        const auto &J = T->Jacobian();
        if (JtJ.Height() != J.Width())
        {
          JtJ.SetSize(J.Width(), J.Width());
        }
        mfem::MultAtB(J, J, JtJ);
        h_max = std::max(h_max, std::sqrt(JtJ.CalcSingularvalue(0)));
      }
    }
    Mpi::GlobalMax(1, &h_max, nd_fespace.GetComm());

    if (h_max > 0.0)
    {
      int p = nd_fespace.GetMaxElementOrder();
      int nyquist_m = std::max(
          1, static_cast<int>(std::floor(p * std::numbers::pi / (b1.Norml2() * h_max))));
      int nyquist_n = std::max(
          1, static_cast<int>(std::floor(p * std::numbers::pi / (b2.Norml2() * h_max))));
      if (max_order_m > nyquist_m || max_order_n > nyquist_n)
      {
        Mpi::Print(" Floquet port: capping MaxOrder from ({:d}, {:d}) to ({:d}, {:d}) "
                   "(Nyquist limit for h_max={:.4e}, p={:d})\n",
                   max_order_m, max_order_n, std::min(max_order_m, nyquist_m),
                   std::min(max_order_n, nyquist_n), h_max, p);
        max_order_m = std::min(max_order_m, nyquist_m);
        max_order_n = std::min(max_order_n, nyquist_n);
      }
    }
  }

  // Enumerate diffraction orders and compute mode vectors.
  EnumerateOrders();
  AssembleFourierProjections(nd_fespace);

  Mpi::Print(" Floquet port: {:d} modes ({:d} orders x 2 polarizations)\n",
             static_cast<int>(2 * orders.size()), static_cast<int>(orders.size()));
}

void FloquetPortData::ComputeReciprocalLattice(const mfem::Vector &a1,
                                               const mfem::Vector &a2, mfem::Vector &b1,
                                               mfem::Vector &b2)
{
  // For 2D periodicity in 3D space, the reciprocal lattice vectors satisfy:
  //   a_i . b_j = 2*pi * delta_ij
  //   b_i is perpendicular to a_j (j != i) and lies in the plane of a1, a2.

  // n = a1 x a2 (normal to the lattice plane)
  mfem::Vector n(3);
  n(0) = a1(1) * a2(2) - a1(2) * a2(1);
  n(1) = a1(2) * a2(0) - a1(0) * a2(2);
  n(2) = a1(0) * a2(1) - a1(1) * a2(0);
  double vol = n.Norml2();  // |a1 x a2| = area of unit cell

  MFEM_VERIFY(vol > 0.0, "Lattice vectors a1, a2 are degenerate (zero cross product)!");

  // b1 = 2*pi * (a2 x n) / |a1 x a2|^2
  // b2 = 2*pi * (n x a1) / |a1 x a2|^2
  mfem::Vector a2xn(3), nxa1(3);
  a2xn(0) = a2(1) * n(2) - a2(2) * n(1);
  a2xn(1) = a2(2) * n(0) - a2(0) * n(2);
  a2xn(2) = a2(0) * n(1) - a2(1) * n(0);

  nxa1(0) = n(1) * a1(2) - n(2) * a1(1);
  nxa1(1) = n(2) * a1(0) - n(0) * a1(2);
  nxa1(2) = n(0) * a1(1) - n(1) * a1(0);

  double vol_sq = vol * vol;
  b1.SetSize(3);
  b2.SetSize(3);
  for (int i = 0; i < 3; i++)
  {
    b1(i) = 2.0 * std::numbers::pi * a2xn(i) / vol_sq;
    b2(i) = 2.0 * std::numbers::pi * nxa1(i) / vol_sq;
  }

  // Verify: a_i . b_j = 2*pi * delta_ij.
  MFEM_VERIFY(std::abs(a1 * b1 - 2.0 * std::numbers::pi) < 1e-10 &&
                  std::abs(a2 * b2 - 2.0 * std::numbers::pi) < 1e-10,
              "Reciprocal lattice computation failed: diagonal check!");
  MFEM_VERIFY(std::abs(a1 * b2) < 1e-10 && std::abs(a2 * b1) < 1e-10,
              "Reciprocal lattice computation failed: off-diagonal check!");
}

int FloquetPortData::ComputeBZOffset(const mfem::Vector &kF_unwrapped,
                                     const mfem::Vector &kF_wrapped, const mfem::Vector &b,
                                     double b_sq)
{
  mfem::Vector dkF(kF_unwrapped.Size());
  for (int i = 0; i < kF_unwrapped.Size(); i++)
  {
    dkF(i) = kF_unwrapped(i) - kF_wrapped(i);
  }
  return static_cast<int>(std::round(dkF * b / b_sq));
}

void FloquetPortData::EnumerateOrders()
{
  orders.clear();

  // Enumerate physical mode indices. The range is the union of ±MaxOrder around the
  // specular (0,0) and the BZ-shifted range. This ensures the user always sees their
  // requested diffraction orders, while also including modes near the BZ boundary that
  // are critical for the DtN correction when BZ wrapping is active.
  int m_lo = std::min(-max_order_m, -max_order_m + bz_m);
  int m_hi = std::max(max_order_m, max_order_m + bz_m);
  int n_lo = std::min(-max_order_n, -max_order_n + bz_n);
  int n_hi = std::max(max_order_n, max_order_n + bz_n);
  for (int m = m_lo; m <= m_hi; m++)
  {
    for (int n = n_lo; n <= n_hi; n++)
    {
      // B_mn for the Fourier projection kernel: shifted by BZ offset so that
      // exp(-j B_mn · r) extracts the correct coefficient from E_p (which was solved
      // with the wrapped k_F). Physical mode labels (m, n) are preserved.
      mfem::Vector B_mn(3);
      for (int i = 0; i < 3; i++)
      {
        B_mn(i) = (m - bz_m) * b1(i) + (n - bz_n) * b2(i);
      }

      // Propagation direction k_hat for this order.
      // k_t = B_mn - k_F (transverse wavevector relative to the periodic field)
      // With BZ shift: k_t = (m-bz_m)*b1 + (n-bz_n)*b2 - k_F_wrapped
      //              = m*b1 + n*b2 - k_F_unwrapped (same physical k_t)
      // gamma^2 = omega^2*mu*eps - |k_t|^2, computed in Initialize(omega).

      // Compute TE and TM polarization vectors from the transverse wavevector.
      // Use the physical k_F at the reference frequency for initial assembly.
      // Initialize() will update the polarization when k_F changes with frequency.
      mfem::Vector kt(3);
      {
        const auto &kF_phys = mat_op.HasFloquetFrequencyScaling() ? mat_op.GetWaveVectorBZ()
                                                                  : mat_op.GetWaveVector();
        for (int i = 0; i < 3; i++)
        {
          kt(i) = B_mn(i) + ((i < kF_phys.Size()) ? kF_phys(i) : 0.0);
        }
      }
      mfem::Vector e_te(3), e_tm(3);
      ComputePolarization(kt, port_normal, e_te, e_tm);

      // User-requested modes (±MaxOrder around specular) are for S-parameter output.
      // BZ-shifted modes (±MaxOrder around BZ origin) are for the DtN correction.
      bool in_user_range = (std::abs(m) <= max_order_m && std::abs(n) <= max_order_n);
      bool in_dtn_range =
          (std::abs(m - bz_m) <= max_order_m && std::abs(n - bz_n) <= max_order_n);
      FloquetModeUse use = FloquetModeUse::None;
      if (in_user_range && in_dtn_range)
      {
        use = FloquetModeUse::Both;
      }
      else if (in_user_range)
      {
        use = FloquetModeUse::Output;
      }
      else if (in_dtn_range)
      {
        use = FloquetModeUse::Dtn;
      }

      FloquetOrder order;
      order.m = m;
      order.n = n;
      order.use = use;
      order.B_mn = B_mn;
      order.gamma_sq = 0.0;
      order.e_pol[PolIndex(true)] = e_te;
      order.e_pol[PolIndex(false)] = e_tm;
      orders.push_back(std::move(order));
    }
  }
}

void FloquetPortData::AssembleFourierProjections(mfem::ParFiniteElementSpace &nd_fespace)
{
  // For each mode, assemble: v_j = int_Gamma (n x [n x N_j]) . e_p exp(-i B_mn . r) dS
  // The tangential projection n x (n x N_j) extracts the component of N_j tangential to
  // the port face. For ND basis functions on a boundary face, VectorFEBoundaryLFIntegrator
  // already computes int_Gamma (f . N_j) dS where f is a VectorCoefficient. Since ND basis
  // functions on a face are tangential, (n x [n x N_j]) . e_p = N_j . e_p_tangential.
  //
  // So we need: v_j = int_Gamma N_j(r) . [e_p * exp(-i B_mn . r)] dS.
  // Since this is linear in e_p, assemble Cartesian component projections once and
  // combine them whenever the TE/TM polarization changes with frequency.

  class FloquetComponentCoeff : public mfem::VectorCoefficient
  {
  public:
    const mfem::Vector &B_mn;
    int component;
    bool is_real;  // true = cos part, false = -sin part

    FloquetComponentCoeff(const mfem::Vector &B, int component, bool real_part)
      : mfem::VectorCoefficient(3), B_mn(B), component(component), is_real(real_part)
    {
    }

    void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
              const mfem::IntegrationPoint &ip) override
    {
      mfem::Vector x(3);
      T.Transform(ip, x);
      double phase = 0.0;
      for (int i = 0; i < 3; i++)
      {
        phase += B_mn(i) * x(i);
      }
      V.SetSize(3);
      V = 0.0;
      V(component) = is_real ? std::cos(phase) : -std::sin(phase);
    }
  };

  auto &mesh = *nd_fespace.GetParMesh();
  auto bdr_marker = mesh::BdrAttrToMarker(mesh, attr_list, true);

  int tdof_size = nd_fespace.GetTrueVSize();

  for (auto &order : orders)
  {
    for (auto &v : order.v)
    {
      v.SetSize(tdof_size);
      v.UseDevice(true);
    }

    for (int d = 0; d < 3; d++)
    {
      auto &v_comp = order.v_comp[d];
      v_comp.SetSize(tdof_size);
      v_comp = 0.0;
      v_comp.UseDevice(true);

      FloquetComponentCoeff coeff_r(order.B_mn, d, true);
      FloquetComponentCoeff coeff_i(order.B_mn, d, false);

      mfem::LinearForm lf_r(&nd_fespace);
      lf_r.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(coeff_r), bdr_marker);
      lf_r.UseFastAssembly(false);
      lf_r.UseDevice(false);
      lf_r.Assemble();
      lf_r.UseDevice(true);

      mfem::LinearForm lf_i(&nd_fespace);
      lf_i.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(coeff_i), bdr_marker);
      lf_i.UseFastAssembly(false);
      lf_i.UseDevice(false);
      lf_i.Assemble();
      lf_i.UseDevice(true);

      nd_fespace.GetProlongationMatrix()->MultTranspose(lf_r, v_comp.Real());
      nd_fespace.GetProlongationMatrix()->MultTranspose(lf_i, v_comp.Imag());
    }

    UpdateModeVector(order, true);
    UpdateModeVector(order, false);
  }
}

void FloquetPortData::UpdateModeVector(FloquetOrder &order, bool is_te) const
{
  auto p = PolIndex(is_te);
  order.v[p] = 0.0;
  for (int d = 0; d < 3; d++)
  {
    order.v[p].Real().Add(order.e_pol[p](d), order.v_comp[d].Real());
    order.v[p].Imag().Add(order.e_pol[p](d), order.v_comp[d].Imag());
  }
}

namespace
{

void ComputePolarization(const mfem::Vector &kt, const mfem::Vector &port_normal,
                         mfem::Vector &e_te, mfem::Vector &e_tm)
{
  double kt_norm = kt.Norml2();
  e_te.SetSize(3);
  e_tm.SetSize(3);

  if (kt_norm > 1e-12)
  {
    mfem::Vector kt_hat(3);
    kt_hat = kt;
    kt_hat *= 1.0 / kt_norm;

    e_te(0) = kt_hat(1) * port_normal(2) - kt_hat(2) * port_normal(1);
    e_te(1) = kt_hat(2) * port_normal(0) - kt_hat(0) * port_normal(2);
    e_te(2) = kt_hat(0) * port_normal(1) - kt_hat(1) * port_normal(0);
    double e_te_norm = e_te.Norml2();
    if (e_te_norm > 1e-12)
    {
      e_te *= 1.0 / e_te_norm;
    }

    e_tm(0) = port_normal(1) * e_te(2) - port_normal(2) * e_te(1);
    e_tm(1) = port_normal(2) * e_te(0) - port_normal(0) * e_te(2);
    e_tm(2) = port_normal(0) * e_te(1) - port_normal(1) * e_te(0);
    double e_tm_norm = e_tm.Norml2();
    if (e_tm_norm > 1e-12)
    {
      e_tm *= 1.0 / e_tm_norm;
    }
  }
  else
  {
    // Normal incidence: degenerate TE/TM. Use consistent reference direction.
    mfem::Vector abs_n(3);
    for (int d = 0; d < 3; d++)
    {
      abs_n(d) = std::abs(port_normal(d));
    }
    mfem::Vector ref(3);
    ref = 0.0;
    int min_idx = 0;
    double min_val = abs_n(0);
    for (int d = 1; d < 3; d++)
    {
      if (abs_n(d) < min_val)
      {
        min_val = abs_n(d);
        min_idx = d;
      }
    }
    ref(min_idx) = 1.0;

    e_te(0) = ref(1) * abs_n(2) - ref(2) * abs_n(1);
    e_te(1) = ref(2) * abs_n(0) - ref(0) * abs_n(2);
    e_te(2) = ref(0) * abs_n(1) - ref(1) * abs_n(0);
    double e_te_norm = e_te.Norml2();
    e_te *= 1.0 / e_te_norm;

    e_tm(0) = abs_n(1) * e_te(2) - abs_n(2) * e_te(1);
    e_tm(1) = abs_n(2) * e_te(0) - abs_n(0) * e_te(2);
    e_tm(2) = abs_n(0) * e_te(1) - abs_n(1) * e_te(0);
    double e_tm_norm = e_tm.Norml2();
    e_tm *= 1.0 / e_tm_norm;
  }
}

}  // namespace

void FloquetPortData::Initialize(double omega)
{
  if (omega == omega0 && omega0 != 0.0)
  {
    return;
  }
  omega0 = omega;

  // A frequency-dependent port medium uses its complete wave permittivity ε(iω) + σ/(iω),
  // with its user conductivity, whose loss makes the propagation constants complex. A
  // constant port medium keeps its real permittivity, without a loss tangent or
  // conductivity.
  mu_eps_port = (port_material < 0)
                    ? std::complex<double>(mu_eps_port_inf, 0.0)
                    : mu_r_port * mat_op.EvaluateFrequencyDependentWavePermittivity(
                                      static_cast<std::size_t>(port_material),
                                      std::complex<double>(0.0, omega));

  // Compute k_F at this frequency. When frequency scaling is active, the stored k_F is
  // k₀ = k_F/ω (frequency-independent), so k_F(ω) = ω × k₀. Without scaling, k_F is the
  // fixed Bloch vector and kF_scale = 1.
  double kF_scale = mat_op.HasFloquetFrequencyScaling() ? omega : 1.0;

  // BZ consistency: when frequency scaling is active, BZ wrapping is disabled in
  // MaterialOperator (the volume and port both use the unwrapped kF). No zone
  // transitions are needed. For fixed kF (no frequency scaling), BZ wrapping is
  // handled at construction and stays fixed.
  // (No runtime BZ check needed.)

  gamma0 = 0.0;
  for (auto &order : orders)
  {
    // gamma_mn^2 = omega^2 * mu_r * eps_r - |B_mn + k_F(ω)|^2
    mfem::Vector kt(3);
    for (int i = 0; i < 3; i++)
    {
      kt(i) = order.B_mn(i) + kF_scale * k_F(i);
    }
    double kt_sq = kt * kt;
    order.gamma_sq = omega * omega * mu_eps_port - kt_sq;

    // When k_F scales with frequency, the transverse wavevector direction changes,
    // which rotates the TE/TM polarization vectors. Recompute them.
    if (mat_op.HasFloquetFrequencyScaling())
    {
      mfem::Vector e_te(3), e_tm(3);
      ComputePolarization(kt, port_normal, e_te, e_tm);
      for (bool is_te : {true, false})
      {
        auto p = PolIndex(is_te);
        mfem::Vector &new_pol = is_te ? e_te : e_tm;
        // Check if polarization changed (avoid unnecessary vector updates).
        double pol_diff = 0.0;
        for (int d = 0; d < 3; d++)
        {
          pol_diff += std::abs(order.e_pol[p](d) - new_pol(d));
        }
        if (pol_diff > 1e-14)
        {
          order.e_pol[p] = new_pol;
          UpdateModeVector(order, is_te);
        }
      }
    }
    if (order.m == 0 && order.n == 0)
    {
      // The Robin reference keeps the complex outgoing root of an order which carries
      // power, also with Re{γ²} ≤ 0 in a lossy medium (Re ε < 0). A lossless evanescent or
      // cutoff order carries none and keeps a zero reference; ComputeIncidentNormalization
      // rejects it as the incident mode.
      gamma0 = (ModalPower(order, true) > 0.0) ? OutgoingPropagationConstant(order.gamma_sq)
                                               : 0.0;
    }
  }
}

int FloquetPortData::NumPropagatingOrders() const
{
  int count = 0;
  for (const auto &order : orders)
  {
    for (bool is_te : {true, false})
    {
      count += (ModalPower(order, is_te) > 0.0);
    }
  }
  return count;
}

std::complex<double> FloquetPortData::ComputeDtNCorrectionCoeff(const FloquetOrder &order,
                                                                bool is_te) const
{
  // Compute g_correction = g_full - g_uniform for a single mode.
  // g_uniform uses the TE (0,0) propagation constant as the Robin reference.
  std::complex<double> g_uniform = 1i * gamma0 / (mu_r_port * port_area);
  std::complex<double> g_full = ComputeDtNFullCoeff(order, is_te);
  if (g_full == 0.0)
  {
    return 0.0;
  }

  std::complex<double> g_correction = g_full - g_uniform;

  // Skip negligible corrections.
  if (std::abs(g_correction) < 1e-14 * std::abs(g_full))
  {
    return 0.0;
  }

  return g_correction;
}

std::complex<double> FloquetPortData::ComputeDtNFullCoeff(const FloquetOrder &order,
                                                          bool is_te) const
{
  // Return the full DtN coefficient g_full = iλ/(μ|Γ|) (NOT the correction g_full -
  // g_uniform). The outgoing root covers propagating (iγ), evanescent (|γ|), and lossy
  // orders alike.
  if (order.gamma_sq == 0.0)
  {
    return 0.0;
  }
  const auto gamma = OutgoingPropagationConstant(order.gamma_sq);
  return 1i * DtNEigenvalue(is_te, gamma, omega0, mu_eps_port) / (mu_r_port * port_area);
}

double FloquetPortData::ModalPower(const FloquetOrder &order, bool is_te) const
{
  if (order.gamma_sq == 0.0)
  {
    return 0.0;  // Cutoff
  }
  return DtNEigenvalue(is_te, OutgoingPropagationConstant(order.gamma_sq), omega0,
                       mu_eps_port)
      .real();
}

std::complex<double>
FloquetPortData::OutgoingPropagationConstant(std::complex<double> gamma_sq)
{
  // The principal root, Re{γ} ≥ 0, keeps the outgoing direction of propagation for any
  // medium: Im{γ} < 0 (decay) for a passive one, Im{γ} > 0 (growth) for a gain medium,
  // which a general PoleResidue model may have. A lossless evanescent order (γ² < 0) lies
  // on the branch cut: take the limit Im{γ²} → 0⁻, the decaying root −i|γ|. The port is
  // only evaluated at real frequencies (driven problems). The lossless roots are formed
  // from the real square root: std::sqrt of a complex number on the negative real axis
  // can return a real part of round-off size (1e-16 with libc++), which ModalPower > 0
  // would count as a propagating order.
  if (gamma_sq.imag() == 0.0)
  {
    return (gamma_sq.real() < 0.0) ? std::complex<double>(0.0, -std::sqrt(-gamma_sq.real()))
                                   : std::complex<double>(std::sqrt(gamma_sq.real()), -0.0);
  }
  return std::sqrt(gamma_sq);
}

std::complex<double> FloquetPortData::DtNEigenvalue(bool is_te, std::complex<double> gamma,
                                                    double omega,
                                                    std::complex<double> mu_eps)
{
  return is_te ? gamma : omega * omega * mu_eps / gamma;
}

void FloquetPortData::AddBoundaryTerms(std::vector<const ComplexVector *> &v,
                                       std::vector<std::complex<double>> &g) const
{
  // Robin+correction: the system matrix includes a Robin BC (iγ₀/μ × M_bdr) for the
  // (0,0) mode. This low-rank operator adds per-mode corrections g_k - g_uniform so
  // that each mode sees its correct DtN eigenvalue.
  for (const auto &order : orders)
  {
    if (!HasFlag(order.use, FloquetModeUse::Dtn))
    {
      continue;
    }
    for (bool is_te : {true, false})
    {
      auto p = PolIndex(is_te);
      auto g_k = ComputeDtNCorrectionCoeff(order, is_te);
      if (g_k != 0.0)
      {
        v.push_back(&order.v[p]);
        g.push_back(g_k);
      }
    }
  }
}

double FloquetPortData::GetOrientation(int m, int n) const
{
  const auto it = std::ranges::find_if(orders, [m, n](const FloquetOrder &order)
                                       { return order.m == m && order.n == n; });
  MFEM_VERIFY(it != orders.end(), "Floquet order (" << m << ", " << n << ") not found!");
  const auto &e_te = it->e_pol[PolIndex(true)];
  const auto &e_tm = it->e_pol[PolIndex(false)];
  const double orientation = (e_te(1) * e_tm(2) - e_te(2) * e_tm(1)) * port_normal(0) +
                             (e_te(2) * e_tm(0) - e_te(0) * e_tm(2)) * port_normal(1) +
                             (e_te(0) * e_tm(1) - e_te(1) * e_tm(0)) * port_normal(2);
  return (orientation < 0.0) ? -1.0 : 1.0;
}

std::complex<double> FloquetPortData::GetIncidentAlpha(bool is_te) const
{
  // A circular polarization rotates by the right-hand rule about the direction of
  // propagation, so the phase of its TM part relative to the TE part depends on the
  // orientation of the TE/TM pair, unlike that of a linear polarization.
  if (is_te)
  {
    return inc_alpha_te;
  }
  return HasCircularExcitation() ? GetOrientation(0, 0) * inc_alpha_tm : inc_alpha_tm;
}

FloquetPortData::IncidentNormalization
FloquetPortData::ComputeIncidentNormalization(double omega) const
{
  IncidentNormalization norm{};
  norm.gamma_00 = gamma0;
  MFEM_VERIFY(norm.gamma_00.real() > 0.0,
              "Incident Floquet mode is evanescent or not found!");
  norm.lambda_te_00 = DtNEigenvalue(true, norm.gamma_00, omega, mu_eps_port);
  norm.lambda_tm_00 = DtNEigenvalue(false, norm.gamma_00, omega, mu_eps_port);
  // The unit power is the time-averaged real power through the port, Re{λ} |Γ| / (2ωμ) per
  // unit amplitude: the incident mode is normalized to carry 1 W also in a lossy port
  // medium, |α_p|² W in polarization p.
  for (bool is_te : {true, false})
  {
    const auto alpha = GetIncidentAlpha(is_te);
    auto &amplitude = norm.amplitude[PolIndex(is_te)];
    if (std::abs(alpha) < 1e-14)
    {
      amplitude = 0.0;
      continue;
    }
    const double lambda = (is_te ? norm.lambda_te_00 : norm.lambda_tm_00).real();
    MFEM_VERIFY(lambda > 0.0,
                "Incident Floquet mode carries no power into the port medium!");
    amplitude = alpha / std::sqrt(lambda * port_area / (2.0 * omega * mu_r_port));
  }
  return norm;
}

std::map<std::tuple<int, int, bool>, std::complex<double>>
FloquetPortData::GetAllSParameters(const GridFunction &E, bool subtract_incident) const
{
  std::map<std::tuple<int, int, bool>, std::complex<double>> result;

  // Power-normalized S-parameter extraction.
  //
  // The field amplitude of mode (m, n, p) at the port is its Fourier coefficient
  // c = vᴴE / |Γ|, and the mode carries the time-averaged power |c|² Re{λ} |Γ| / (2ωμ),
  // with λ its DtN eigenvalue (TE: γ, TM: ω²με/γ): Re{λ} is the real power per unit
  // amplitude, also in a lossy port medium. Relative to the unit-power incident wave of the
  // excitation, the S-parameter is the amplitude of the outgoing wave in units of √W,
  //
  //   S = √(Re{λ} |Γ| / (2ωμ)) c,
  //
  // so that Σ |S|² = 1 for a lossless structure. Higher-angle orders carry less power per
  // unit amplitude due to oblique propagation. S depends on the excitation only through
  // the field: a port which only terminates the model needs no incident wave, and its
  // specular order may be below cutoff. At the driving port, the incident wave is
  // subtracted from the (0,0) modes (total → scattered field).
  const double power_scale = port_area / (2.0 * omega0 * mu_r_port);

  // Extract E in the true DOF space. Use GetTrueDofs (extracts owned DOF values)
  // instead of P^T × E_local (which sums shared DOF copies and over-counts in parallel).
  int tdof_size = orders.empty() ? 0 : static_cast<int>(orders[0].v[0].Size());
  Vector E_r_tdof(tdof_size), E_i_tdof(tdof_size);
  E.Real().GetTrueDofs(E_r_tdof);
  if (E.HasImag())
  {
    E.Imag().GetTrueDofs(E_i_tdof);
  }
  else
  {
    E_i_tdof = 0.0;
  }

  for (const auto &order : orders)
  {
    if (!HasFlag(order.use, FloquetModeUse::Output))
    {
      continue;  // Only user-requested orders carry S-parameters.
    }
    for (bool is_te : {true, false})
    {
      // Only modes which carry power have S-parameters: the propagating modes of a lossless
      // medium, and in a lossy medium also those with Re{γ²} ≤ 0 but Re{λ} > 0.
      const double lambda_mn = ModalPower(order, is_te);
      if (lambda_mn <= 0.0)
      {
        continue;
      }
      auto p = PolIndex(is_te);
      const auto &v = order.v[p];
      // Hermitian v^H E = (v_r·E_r + v_i·E_i) + i(v_r·E_i - v_i·E_r).
      double sr =
          linalg::Dot(comm, v.Real(), E_r_tdof) + linalg::Dot(comm, v.Imag(), E_i_tdof);
      double si =
          linalg::Dot(comm, v.Real(), E_i_tdof) - linalg::Dot(comm, v.Imag(), E_r_tdof);

      auto key = std::make_tuple(order.m, order.n, is_te);
      result[key] =
          std::sqrt(lambda_mn * power_scale) * std::complex<double>(sr, si) / port_area;
    }
  }

  // Subtract the incident field contribution at the driving port, whose incident (0,0)
  // mode must carry power. The unit-power incident wave has the amplitude α_p in units of
  // √W in polarization p, so S_{0,0,p} -= α_p.
  if (subtract_incident)
  {
    MFEM_VERIFY(gamma0.real() > 0.0, "Incident Floquet mode is evanescent or not found!");
    for (auto &[key, S] : result)
    {
      auto [m, n, is_te] = key;
      if (IsIncidentMode(m, n, is_te))
      {
        S -= GetIncidentAlpha(is_te);
      }
    }
  }

  return result;
}

std::array<std::complex<double>, 2>
FloquetPortData::GetExcitationCoefficients(double omega) const
{
  // s_p = 2i λ_p a_p / μ_r for the tangential field amplitudes a_p of the incident wave.
  const auto norm = ComputeIncidentNormalization(omega);
  std::array<std::complex<double>, 2> s;
  s[PolIndex(true)] =
      2.0 * 1i * norm.lambda_te_00 * norm.amplitude[PolIndex(true)] / mu_r_port;
  s[PolIndex(false)] =
      2.0 * 1i * norm.lambda_tm_00 * norm.amplitude[PolIndex(false)] / mu_r_port;
  return s;
}

bool FloquetPortData::AddExcitationVector(double omega, ComplexVector &RHS) const
{
  // f = Σ_p s_p × conj(v_p) for the (0,0) TE and TM modes: conj(v) appears because the
  // bilinear form uses v^T (not v^H), and the incident field ê exp(+iB·r) projects to
  // conj(v).
  const auto it = std::ranges::find_if(orders, [](const FloquetOrder &order)
                                       { return order.m == 0 && order.n == 0; });
  if (it == orders.end())
  {
    return false;
  }
  const auto s = GetExcitationCoefficients(omega);
  for (int p = 0; p < 2; p++)
  {
    if (s[p] == 0.0)
    {
      continue;
    }
    // RHS += s × conj(v) = (s_r + i s_i)(v_r - i v_i)
    const auto &mode = it->v[p];
    RHS.Real().Add(s[p].real(), mode.Real());
    RHS.Real().Add(s[p].imag(), mode.Imag());
    RHS.Imag().Add(s[p].imag(), mode.Real());
    RHS.Imag().Add(-s[p].real(), mode.Imag());
  }
  return true;
}

// =============================================================================
// FloquetPortOperator
// =============================================================================

FloquetPortOperator::FloquetPortOperator(
    const std::map<int, config::FloquetPortData> &floquetport,
    const config::PeriodicBoundaryData &periodic, ProblemType problem_type,
    const Units &units, const MaterialOperator &mat_op_ref,
    mfem::ParFiniteElementSpace &nd_fespace)
  : mat_op(mat_op_ref), comm(nd_fespace.GetComm()), n(nd_fespace.GetTrueVSize())
{
  if (floquetport.empty())
  {
    return;
  }
  MFEM_VERIFY(problem_type == ProblemType::DRIVEN,
              "Floquet port boundaries are only available for frequency domain driven "
              "simulations!");

  Mpi::Print("\nConfiguring {:d} Floquet port boundar{}\n", floquetport.size(),
             (floquetport.size() > 1) ? "ies" : "y");

  for (const auto &[idx, data] : floquetport)
  {
    ports.try_emplace(idx, data, periodic, units, mat_op_ref, nd_fespace);
  }
}

void FloquetPortOperator::Initialize(double omega)
{
  for (auto &[idx, port] : ports)
  {
    port.Initialize(omega);
  }
}

std::unique_ptr<ComplexOperator> FloquetPortOperator::GetExtraSystemOperator(double omega)
{
  if (ports.empty())
  {
    return nullptr;
  }

  Initialize(omega);

  // A single operator over all ports, so each product needs one reduction, with the terms
  // of each port in their own block.
  std::vector<const ComplexVector *> v;
  std::vector<std::complex<double>> g;
  std::vector<int> block;
  for (const auto &[idx, port] : ports)
  {
    port.AddBoundaryTerms(v, g);
    block.resize(v.size(), idx);
  }
  if (v.empty())
  {
    return nullptr;
  }
  return std::make_unique<LowRankComplexOperator>(comm, n, v, g, block);
}

void FloquetPortOperator::AddExtraSystemBdrCoefficients(double omega,
                                                        MaterialPropertyCoefficient &fbr,
                                                        MaterialPropertyCoefficient &fbi)
{
  // Add a full-rank Robin BC (iγ₀/μ) on the Floquet port boundary faces.
  Initialize(omega);
  for (const auto &[idx, port] : ports)
  {
    // γ₀ = TE (0,0) mode propagation constant, complex in a lossy port medium:
    // iγ₀ = −Im{γ₀} + i Re{γ₀}.
    const auto gamma0 = port.GetGamma0();
    MaterialPropertyCoefficient muinv_func(mat_op.GetBdrAttributeToMaterial(),
                                           mat_op.GetInvPermeability());
    muinv_func.RestrictCoefficient(mat_op.GetCeedBdrAttributes(port.GetAttrList()));
    fbi.AddCoefficient(muinv_func.GetAttributeToMaterial(),
                       muinv_func.GetMaterialProperties(), gamma0.real());
    if (gamma0.imag() != 0.0)
    {
      fbr.AddCoefficient(muinv_func.GetAttributeToMaterial(),
                         muinv_func.GetMaterialProperties(), -gamma0.imag());
    }
  }
}

bool FloquetPortOperator::AddExcitationVector(int excitation_idx, double omega,
                                              ComplexVector &RHS)
{
  Initialize(omega);
  bool nnz = false;
  for (auto &[idx, port] : ports)
  {
    if (port.excitation != excitation_idx)
    {
      continue;
    }
    nnz |= port.AddExcitationVector(omega, RHS);
  }
  return nnz;
}

int FloquetPortOperator::GetIlluminatedPort(const mfem::Vector &direction) const
{
  int illuminated = 0, n_illuminated = 0;
  for (const auto &[idx, port] : ports)
  {
    const double kn = direction * port.GetOutwardNormal();
    MFEM_VERIFY(std::abs(kn) > 1.0e-6,
                "A plane wave on a periodic cell with Floquet ports must not propagate "
                "along Floquet port "
                    << idx << "!");
    if (kn < 0.0)
    {
      illuminated = idx;
      n_illuminated++;
    }
  }
  MFEM_VERIFY(n_illuminated == 1, "A plane wave on a periodic cell with Floquet ports must "
                                  "enter the domain through exactly one of them (found "
                                      << n_illuminated << ")!");
  return illuminated;
}

mfem::Array<int> FloquetPortOperator::GetAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, port] : ports)
  {
    attr_list.Append(port.GetAttrList());
  }
  return attr_list;
}

}  // namespace palace
