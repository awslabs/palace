// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "output_functionals.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <tuple>
#include "fem/boundary_physical_trace.hpp"
#include "fem/coefficient.hpp"
#include "fem/face_sampling_plan.hpp"
#include "fem/facenbrexchange.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/libceed/basis.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/libceed/coefficient.hpp"
#include "fem/libceed/functional.hpp"
#include "fem/libceed/integrator.hpp"
#include "fem/libceed/restriction.hpp"
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/diagnostic.hpp"
#include "utils/geodata.hpp"

PalacePragmaDiagnosticPush
PalacePragmaDiagnosticDisableUnused

#include "fem/qfunctions/21/surf_21_qf.h"
#include "fem/qfunctions/32/surf_32_qf.h"

PalacePragmaDiagnosticPop

namespace palace
{

namespace
{

// Key identifying a group of boundary elements that share a fixed mapped integration
// rule. Canonical mapped point clouds, not face orientation/local-face metadata, form
// the trace identity; exact point signatures keep the finite registry reusable.
using FaceConfigKey = std::vector<long long>;

// Bound the retained element-output storage for each far-field direction batch. The
// additional direction cap keeps QFunction contexts and component counts modest on
// ranks with only a few marked faces, while ordinary small requests remain single-pass.
constexpr CeedSize FarFieldMaxBatchStorage = 64LL * 1024LL * 1024LL;
constexpr int FarFieldMaxDirectionsPerBatch = 256;

void AppendPointRuleSignature(FaceConfigKey &key,
                              const std::vector<mfem::IntegrationPoint> &pts)
{
  // Coordinate and weight bits are ordered by quadrature point and component. This is
  // part of the process-lifetime registry identity, not merely a collision guard.
  // Every IEEE-754 bit, including signed zero, is kept so the registry never reuses a
  // rule whose supplied point data differ.
  key.push_back(static_cast<long long>(pts.size()));
  for (const auto &ip : pts)
  {
    key.push_back(std::bit_cast<long long>(ip.x));
    key.push_back(std::bit_cast<long long>(ip.y));
    key.push_back(std::bit_cast<long long>(ip.z));
    key.push_back(std::bit_cast<long long>(ip.weight));
  }
}

void VerifyMappedRuleMatches(const mfem::IntegrationRule &ir,
                             const std::vector<mfem::IntegrationPoint> &pts)
{
  MFEM_VERIFY(ir.GetNPoints() == static_cast<int>(pts.size()),
              "Canonical trace-rule key reused with a different number of mapped points!");
  for (int q = 0; q < ir.GetNPoints(); q++)
  {
    const auto &a = ir.IntPoint(q);
    const auto &b = pts[static_cast<std::size_t>(q)];
    const double err = std::max({std::abs(a.x - b.x), std::abs(a.y - b.y),
                                 std::abs(a.z - b.z), std::abs(a.weight - b.weight)});
    MFEM_VERIFY(err <= 1.0e-12,
                "Canonical trace-rule key reused for different mapped reference points; "
                "refine the finite MFEM/NCMesh face-map key before using this group!");
  }
}

// The face rules used here are symmetric under MFEM's finite set of face
// orientations. Sort the mapped volume points to remove only that q-order variation.
// The resulting canonical_q -> original_q map is retained for output routing, so this
// never changes the public boundary point ordering.
struct CanonicalMappedRule
{
  std::vector<mfem::IntegrationPoint> pts;
  std::vector<int> canonical_to_original;
};

void NormalizeReferencePoint(mfem::IntegrationPoint &ip)
{
  // A transformation can introduce -0.0 while its orientation counterpart produces
  // +0.0. They identify the same reference point, so do not let signed zero fragment a
  // finite fixed-rule registry.
  if (ip.x == 0.0)
  {
    ip.x = 0.0;
  }
  if (ip.y == 0.0)
  {
    ip.y = 0.0;
  }
  if (ip.z == 0.0)
  {
    ip.z = 0.0;
  }
  if (ip.weight == 0.0)
  {
    ip.weight = 0.0;
  }
}

bool CanonicalPointLess(const mfem::IntegrationPoint &a, const mfem::IntegrationPoint &b)
{
  return std::tie(a.x, a.y, a.z, a.weight) < std::tie(b.x, b.y, b.z, b.weight);
}

CanonicalMappedRule
CanonicalizeSymmetricMappedRule(const std::vector<mfem::IntegrationPoint> &original)
{
  CanonicalMappedRule rule;
  rule.canonical_to_original.resize(original.size());
  std::iota(rule.canonical_to_original.begin(), rule.canonical_to_original.end(), 0);
  for (const auto &ip : original)
  {
    MFEM_VERIFY(std::isfinite(ip.x) && std::isfinite(ip.y) && std::isfinite(ip.z) &&
                    std::isfinite(ip.weight),
                "Non-finite mapped reference point cannot be canonically routed!");
  }
  std::ranges::stable_sort(rule.canonical_to_original,
                           [&](int i, int j)
                           {
                             mfem::IntegrationPoint a =
                                 original[static_cast<std::size_t>(i)];
                             mfem::IntegrationPoint b =
                                 original[static_cast<std::size_t>(j)];
                             NormalizeReferencePoint(a);
                             NormalizeReferencePoint(b);
                             return CanonicalPointLess(a, b);
                           });
  rule.pts.resize(original.size());
  std::vector<bool> seen(original.size(), false);
  for (std::size_t q = 0; q < rule.canonical_to_original.size(); q++)
  {
    const int original_q = rule.canonical_to_original[q];
    MFEM_VERIFY(original_q >= 0 && original_q < static_cast<int>(original.size()) &&
                    !seen[static_cast<std::size_t>(original_q)],
                "Mapped face rule does not define a bijective canonical q permutation!");
    seen[static_cast<std::size_t>(original_q)] = true;
    rule.pts[q] = original[static_cast<std::size_t>(original_q)];
    NormalizeReferencePoint(rule.pts[q]);
  }
  for (const bool used : seen)
  {
    MFEM_VERIFY(used,
                "Mapped face rule does not define a bijective canonical q permutation!");
  }
  // This is the symmetric-face-rule contract used by grouping: every canonical point
  // is exactly an original mapped point and the permutation covers that point set once.
  // Equal canonical clouds may therefore share an ordinary fixed libCEED tabulation.
  for (std::size_t q = 0; q < rule.pts.size(); q++)
  {
    mfem::IntegrationPoint original_ip =
        original[static_cast<std::size_t>(rule.canonical_to_original[q])];
    NormalizeReferencePoint(original_ip);
    const auto &canonical_ip = rule.pts[q];
    MFEM_VERIFY(canonical_ip.x == original_ip.x && canonical_ip.y == original_ip.y &&
                    canonical_ip.z == original_ip.z &&
                    canonical_ip.weight == original_ip.weight,
                "Canonical face rule is not an exact permutation of mapped points!");
  }
  return rule;
}

std::vector<int> IdentityPointPermutation(int nq)
{
  std::vector<int> perm(nq);
  std::iota(perm.begin(), perm.end(), 0);
  return perm;
}

// Registry of mapped face integration rules. The IntegrationRule objects must have
// application lifetime: mfem::FiniteElement::GetDofToQuad caches tabulations keyed by
// the IntegrationRule pointer inside the (global, shared) FiniteElement objects, so
// destroying an IntegrationRule which was used for tabulation would leave a dangling
// cache entry.
const mfem::IntegrationRule *
GetRegisteredMappedIr(const FaceConfigKey &key,
                      const std::vector<mfem::IntegrationPoint> &pts)
{
  FaceConfigKey registry_key = key;
  AppendPointRuleSignature(registry_key, pts);
  static std::map<FaceConfigKey, std::unique_ptr<mfem::IntegrationRule>> registry;
  static std::mutex registry_mutex;
  std::lock_guard<std::mutex> lock(registry_mutex);
  auto it = registry.find(registry_key);
  if (it == registry.end())
  {
    auto ir = std::make_unique<mfem::IntegrationRule>(static_cast<int>(pts.size()));
    for (std::size_t q = 0; q < pts.size(); q++)
    {
      ir->IntPoint(static_cast<int>(q)) = pts[q];
    }
    it = registry.emplace(std::move(registry_key), std::move(ir)).first;
  }
  else
  {
    VerifyMappedRuleMatches(*it->second, pts);
  }
  return it->second.get();
}

// Evaluation plan for a single marked boundary element: which volume element(s) the
// field is evaluated from, and the face quadrature point positions mapped into the
// volume element reference space(s). elem_b >= 0 indicates two-sided evaluation.
struct ElemPlan
{
  int bdr_elem;
  int elem_a = -1, elem_b = -1;
  std::vector<mfem::IntegrationPoint> pts_a, pts_b;
  bool flip = false;  // Boundary element and face have the same orientation (o % 2 == 0),
                      // legacy coefficients invert the boundary element normal
  bool trace_b = false;  // Far field on a two-sided boundary: trace elem_b, not elem_a
  // Interface dielectric energy: sum the energies of the two sides instead of evaluating
  // that of their average field (see GetInterfaceDielectricSides).
  bool sum_sides = false;
  // A side whose volume element is a face neighbor (ghost) on another process: its field
  // is not in the local vector, so it is pulled via FaceNbrFieldExchange and fed to the
  // operator at the mapped points (only Elem2 can be a ghost, so at most one side).
  bool ghost_a = false, ghost_b = false;
  int face_nbr = -1;   // Face neighbor element index (Elem2No - ParMesh::GetNE())
  int ghost_attr = 0;  // Ghost element mesh attribute (material lookup on the requester)
  mfem::Geometry::Type ghost_geom = mfem::Geometry::INVALID;  // Ghost element geometry
  // Canonical identities of ghost-side point clouds: volume/face geometry plus exact
  // canonical mapped points and weights. These are passed to FaceNbrFieldExchange so
  // remote fixed-rule evaluation uses the same canonical q order.
  std::vector<long long> point_key_a, point_key_b;
};

// Data for one group of boundary elements sharing the same face configuration.
struct FaceGroup
{
  mfem::Geometry::Type bdr_geom;
  mfem::Geometry::Type vol_geom_a = mfem::Geometry::INVALID;
  mfem::Geometry::Type vol_geom_b = mfem::Geometry::INVALID;
  // Separable two-sided operations use two one-sided fixed-rule operators which
  // ApplyAdd into the same output slots. side_scale carries averages and normal_scale
  // is the effective oriented sign, including the boundary-element flip when relevant.
  double side_scale = 1.0;
  double normal_scale = 1.0;
  const mfem::IntegrationRule *mapped_ir_a = nullptr;  // Registry, application lifetime
  const mfem::IntegrationRule *mapped_ir_b = nullptr;
  std::vector<int> bdr_indices, vol_indices_a, vol_indices_b;
  std::vector<int> out_slots;  // Output vector slot for each boundary element
  // Side of the FaceSamplingPlan entry providing the canonical physical trace. The
  // vector is meaningful only for boundary point groups and is retained independently
  // of local/ghost routing.
  std::vector<int> trace_sides;
  // Non-null for private point-field groups assembled from FaceSamplingPlan. These
  // immutable descriptors avoid repeating boundary Jacobian setup per output field.
  std::vector<const FaceSamplingPlan::Entry *> sampling_entries;
  // Per entry, maps canonical mapped-rule q to the legacy boundary-rule q. It is
  // encoded directly in the EVAL_NONE output restriction for pointwise buffers.
  std::vector<std::vector<int>> canonical_to_original;
  // Ghost (face neighbor) side, if any: at most one of ghost_a/ghost_b is set (only
  // Elem2 can be a ghost). For the ghost side, vol_indices are empty; face_nbr and
  // ghost_attr hold the per-element face neighbor index and mesh attribute, and req_idx
  // the FaceNbrFieldExchange request index (filled when the exchange is built).
  bool ghost_a = false, ghost_b = false;
  std::vector<int> face_nbr, ghost_attr, req_idx;
  std::vector<std::vector<long long>> face_nbr_point_keys;
  std::vector<std::vector<mfem::IntegrationPoint>> face_nbr_points;
};

long long EncodeDiscreteHalfScale(double scale)
{
  // Separable face operations use only +/-1 and +/-1/2. Keep that exact discrete state
  // in the group key instead of allowing rounded floating-point scale values to alias.
  const long long encoded = std::llround(2.0 * scale);
  MFEM_VERIFY(std::abs(2.0 * scale - static_cast<double>(encoded)) <= 1.0e-12,
              "Unexpected non-half-integer face side/normal scale!");
  return encoded;
}

std::vector<long long>
MakeCanonicalTracePointKey(mfem::Geometry::Type vol_geom, mfem::Geometry::Type face_geom,
                           const mfem::IntegrationRule &face_ir,
                           const std::vector<mfem::IntegrationPoint> &canonical_pts)
{
  // Reference coordinates and weights are the complete, finite identity of a mapped
  // local face/subface rule. In particular, local-face and orientation ids are excluded:
  // they are represented by the canonical cloud and (for pointwise output) its routing
  // permutation. Distinct local faces and NC subface maps remain distinct because their
  // mapped volume point clouds differ.
  FaceConfigKey key;
  key.reserve(4 + 4 * canonical_pts.size());
  key.push_back(static_cast<long long>(vol_geom));
  key.push_back(static_cast<long long>(face_geom));
  key.push_back(static_cast<long long>(face_ir.GetOrder()));
  AppendPointRuleSignature(key, canonical_pts);
  return key;
}

}  // namespace

SurfaceFunctional::KernelKind SurfaceFunctional::ToKernelKind(Kind kind)
{
  switch (kind)
  {
    case Kind::AREA:
      return KernelKind::AREA;
    case Kind::HCURL_NORM2:
      return KernelKind::HCURL_NORM2;
    case Kind::INTERFACE_EPR:
      return KernelKind::INTERFACE_EPR;
    case Kind::SURFACE_FLUX:
      return KernelKind::SURFACE_FLUX;
    case Kind::CONDUCTOR_LOSS:
      return KernelKind::CONDUCTOR_LOSS;
    case Kind::FARFIELD:
      return KernelKind::FARFIELD;
  }
  MFEM_ABORT("Unknown surface functional kind!");
}

SurfaceFunctional::KernelKind SurfaceFunctional::ToKernelKind(PointFieldKind kind)
{
  switch (kind)
  {
    case PointFieldKind::FIELD_E:
      return KernelKind::BDR_FIELD_E;
    case PointFieldKind::FIELD_B:
      return KernelKind::BDR_FIELD_B;
    case PointFieldKind::FIELD_H1:
      return KernelKind::BDR_FIELD_H1;
    case PointFieldKind::FLUX_Q:
      return KernelKind::BDR_FLUX_Q;
    case PointFieldKind::CURRENT_J:
      return KernelKind::BDR_CURRENT_J;
    case PointFieldKind::ENERGY_E:
      return KernelKind::BDR_ENERGY_E;
    case PointFieldKind::ENERGY_M:
      return KernelKind::BDR_ENERGY_M;
    case PointFieldKind::POYNTING:
      return KernelKind::BDR_POYNTING;
    case PointFieldKind::MODE_SN:
      MFEM_ABORT("Boundary-mode Sn is a domain point field, not a boundary field!");
  }
  MFEM_ABORT("Unknown point field kind!");
}

SurfaceFunctional::SurfaceFunctional(Kind kind, const Mesh &mesh,
                                     const mfem::Array<int> &bdr_attr_marker,
                                     const mfem::ParFiniteElementSpace *fespace)
  : kind(ToKernelKind(kind)), nd_fespace(fespace), rt_fespace(nullptr), mat_op(nullptr),
    comm(mesh.GetComm())
{
  MFEM_VERIFY(kind == Kind::AREA || kind == Kind::HCURL_NORM2,
              "Invalid SurfaceFunctional constructor for the requested functional kind!");
  MFEM_VERIFY(kind == Kind::AREA || fespace,
              "SurfaceFunctional requires a field finite element space for functionals "
              "with field inputs!");
  Assemble(mesh, bdr_attr_marker);
}

SurfaceFunctional::SurfaceFunctional(
    PointFieldKind kind, const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker,
    const mfem::ParFiniteElementSpace &fespace, int lod,
    std::shared_ptr<const FaceSamplingPlan> sampling_plan_,
    std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache_, int trace_side_)
  : kind(ToKernelKind(kind)),
    nd_fespace((kind == PointFieldKind::FIELD_E || kind == PointFieldKind::FIELD_H1)
                   ? &fespace
                   : nullptr),
    rt_fespace(kind == PointFieldKind::FIELD_B ? &fespace : nullptr), mat_op(nullptr),
    comm(mesh.GetComm()), viz_lod(lod), sampling_plan(std::move(sampling_plan_)),
    trace_cache(std::move(trace_cache_)), trace_side(trace_side_)
{
  MFEM_VERIFY(kind == PointFieldKind::FIELD_E || kind == PointFieldKind::FIELD_B ||
                  kind == PointFieldKind::FIELD_H1,
              "Invalid SurfaceFunctional point-field backend constructor!");
  Assemble(mesh, bdr_attr_marker);
  WarmUpBufferOperators();
}

SurfaceFunctional::SurfaceFunctional(
    PointFieldKind kind, const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker,
    const mfem::ParFiniteElementSpace &fespace, const MaterialOperator &mat_op, int lod,
    double scaling, std::shared_ptr<const FaceSamplingPlan> sampling_plan_,
    std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache_, bool imag_permittivity)
  : kind(ToKernelKind(kind)), flux_imag_permittivity(imag_permittivity),
    nd_fespace((kind == PointFieldKind::FLUX_Q || kind == PointFieldKind::ENERGY_E)
                   ? &fespace
                   : nullptr),
    rt_fespace((kind == PointFieldKind::CURRENT_J || kind == PointFieldKind::ENERGY_M)
                   ? &fespace
                   : nullptr),
    mat_op(&mat_op), comm(mesh.GetComm()), viz_lod(lod), viz_scaling(scaling),
    sampling_plan(std::move(sampling_plan_)), trace_cache(std::move(trace_cache_))
{
  MFEM_VERIFY(kind == PointFieldKind::FLUX_Q || kind == PointFieldKind::CURRENT_J ||
                  kind == PointFieldKind::ENERGY_E || kind == PointFieldKind::ENERGY_M,
              "Invalid SurfaceFunctional point-field backend constructor!");
  MFEM_VERIFY(!imag_permittivity || kind == PointFieldKind::FLUX_Q,
              "Imaginary permittivity is only meaningful for the surface charge kernel!");
  Assemble(mesh, bdr_attr_marker);
  WarmUpBufferOperators();
}

SurfaceFunctional::SurfaceFunctional(
    PointFieldKind kind, const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker,
    const mfem::ParFiniteElementSpace &nd_fespace,
    const mfem::ParFiniteElementSpace &rt_fespace, const MaterialOperator &mat_op, int lod,
    double scaling, std::shared_ptr<const FaceSamplingPlan> sampling_plan_,
    std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache_)
  : kind(ToKernelKind(kind)), nd_fespace(&nd_fespace), rt_fespace(&rt_fespace),
    mat_op(&mat_op), comm(mesh.GetComm()), viz_lod(lod), viz_scaling(scaling),
    sampling_plan(std::move(sampling_plan_)), trace_cache(std::move(trace_cache_))
{
  MFEM_VERIFY(kind == PointFieldKind::POYNTING,
              "Invalid SurfaceFunctional point-field backend constructor!");
  Assemble(mesh, bdr_attr_marker);
  WarmUpBufferOperators();
}

SurfaceFunctional::SurfaceFunctional(const Mesh &mesh,
                                     const mfem::Array<int> &bdr_attr_marker,
                                     const mfem::ParFiniteElementSpace &nd_fespace,
                                     const MaterialOperator &mat_op,
                                     InterfaceDielectric type, double t_i, double epsilon_i,
                                     const mfem::Array<int> *sum_sides_marker)
  : kind(KernelKind::INTERFACE_EPR), epr_type(type), epr_t(t_i), epr_epsilon(epsilon_i),
    nd_fespace(&nd_fespace), rt_fespace(nullptr), mat_op(&mat_op), comm(mesh.GetComm())
{
  if (sum_sides_marker)
  {
    epr_sum_sides_marker = *sum_sides_marker;
  }
  Assemble(mesh, bdr_attr_marker);
}

SurfaceFunctional::SurfaceFunctional(const Mesh &mesh,
                                     const mfem::Array<int> &bdr_attr_marker,
                                     const mfem::ParFiniteElementSpace *nd_fespace,
                                     const mfem::ParFiniteElementSpace *rt_fespace,
                                     const MaterialOperator &mat_op, SurfaceFlux type,
                                     bool two_sided, const mfem::Vector &x0,
                                     bool imag_permittivity)
  : kind(KernelKind::SURFACE_FLUX), flux_type(type), flux_two_sided(two_sided),
    flux_imag_permittivity(imag_permittivity), flux_x0(x0), nd_fespace(nd_fespace),
    rt_fespace(rt_fespace), mat_op(&mat_op), comm(mesh.GetComm())
{
  MFEM_VERIFY(
      (nd_fespace || (type != SurfaceFlux::ELECTRIC && type != SurfaceFlux::POWER)) &&
          (rt_fespace || (type != SurfaceFlux::MAGNETIC && type != SurfaceFlux::POWER)),
      "Missing finite element space for surface flux functional!");
  MFEM_VERIFY(!imag_permittivity || type == SurfaceFlux::ELECTRIC,
              "Imaginary permittivity is only meaningful for the electric surface flux!");
  Assemble(mesh, bdr_attr_marker);
}

SurfaceFunctional::SurfaceFunctional(const Mesh &mesh,
                                     const mfem::Array<int> &bdr_attr_marker,
                                     const mfem::ParFiniteElementSpace &rt_fespace,
                                     const MaterialOperator &mat_op, bool thin_film)
  : kind(KernelKind::CONDUCTOR_LOSS), cond_thin_film(thin_film), nd_fespace(nullptr),
    rt_fespace(&rt_fespace), mat_op(&mat_op), comm(mesh.GetComm())
{
  Assemble(mesh, bdr_attr_marker);
}

SurfaceFunctional::SurfaceFunctional(const Mesh &mesh,
                                     const mfem::Array<int> &bdr_attr_marker,
                                     const mfem::ParFiniteElementSpace &nd_fespace,
                                     const mfem::ParFiniteElementSpace &rt_fespace,
                                     const MaterialOperator &mat_op,
                                     const std::vector<std::array<double, 3>> &r_naughts)
  : kind(KernelKind::FARFIELD), farfield_dirs(r_naughts), nd_fespace(&nd_fespace),
    rt_fespace(&rt_fespace), mat_op(&mat_op), comm(mesh.GetComm())
{
  // Frequency-dependent exterior media next to the marked boundaries on any process.
  mfem::Array<int> attr_list;
  for (int i = 0; i < bdr_attr_marker.Size(); i++)
  {
    if (bdr_attr_marker[i])
    {
      attr_list.Append(i + 1);
    }
  }
  for (const auto &[m, attrs] :
       mat_op.SplitCeedBdrAttributesByFrequencyDependentPermittivity(attr_list).materials)
  {
    farfield_models.push_back(m);
  }
  Assemble(mesh, bdr_attr_marker);
}

SurfaceFunctional::SurfaceFunctional(const Mesh &mesh,
                                     const mfem::ParFiniteElementSpace &nd_fespace,
                                     const std::vector<SurfaceModeCoefficient> &mode_coeffs)
  : kind(KernelKind::MODE_OVERLAP), nd_fespace(&nd_fespace), rt_fespace(nullptr),
    mat_op(nullptr), comm(mesh.GetComm())
{
  const mfem::ParMesh &pmesh = mesh.Get();
  const int bdr_attr_max = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
  mfem::Array<int> bdr_attr_marker(bdr_attr_max);
  bdr_attr_marker = 0;
  for (const auto &coeff : mode_coeffs)
  {
    for (int attr : coeff.attr_list)
    {
      MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max,
                  "Invalid boundary attribute for surface mode-overlap functional!");
      bdr_attr_marker[attr - 1] = 1;
      const bool inserted = mode_coeff_by_attr.emplace(attr, coeff).second;
      MFEM_VERIFY(inserted,
                  "Surface mode-overlap functional does not support overlapping mode "
                  "coefficient attributes!");
    }
  }
  Assemble(mesh, bdr_attr_marker);
}

mfem::DenseTensor MetalSubstratePermittivity(const MaterialOperator &mat_op, double omega)
{
  return mat_op.MapFrequencyDependentMaterials(
      mat_op.GetPermittivityReal(),
      [&mat_op, omega](std::size_t m, mfem::DenseMatrix &M)
      {
        const double eps_abs =
            std::abs(mat_op.EvaluateFrequencyDependentPermittivity(m, {0.0, omega}));
        M = 0.0;
        for (int d = 0; d < M.Height(); d++)
        {
          M(d, d) = eps_abs;
        }
      });
}

SurfaceFunctional::~SurfaceFunctional()
{
  fem::DestroyGroupOperators(groups);
}

void SurfaceFunctional::Assemble(const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker)
{
  AssembleLocal(mesh, bdr_attr_marker);

  // The validity decision must be globally consistent: a rank may locally encounter an
  // unsupported configuration while others do not. All ranks must agree on whether the
  // libCEED path is valid so that collective evaluation calls match; model-level callers
  // then report the unsupported configuration directly instead of hiding it behind an
  // alternate writer.
  bool global_valid = valid;
  Mpi::GlobalAnd(1, &global_valid, comm);
  if (!global_valid)
  {
    // Discard any partially assembled local state before the caller selects the explicit
    // unsupported-dimension fallback or reports an invalid supported configuration.
    fem::DestroyGroupOperators(groups);
    face_nbr_exchange.reset();
    elem_attrs.clear();
    for (auto &staging : field_staging)
    {
      staging.Destroy();
    }
    local_out.SetSize(0);
    local_out_attrs.clear();
    buffer_bases.clear();
    buffer_size = 0;
    valid = false;
  }
  if (!IsBufferKind(kind))
  {
    // Field CeedVectors have cached handles and are re-pointed on every apply. Detach
    // their borrowed arrays before releasing the construction storage.
    fem::DetachGroupOperatorFieldVectors(groups);
    for (auto &staging : field_staging)
    {
      staging.Destroy();
      MFEM_ASSERT(staging.Capacity() == 0,
                  "Surface functional staging allocation was not released!");
    }
  }
}

bool SurfaceFunctional::HasFrequencyDependentMaterialTable() const
{
  if (!mat_op || !mat_op->HasFrequencyDependentPermittivity())
  {
    return false;
  }
  switch (kind)
  {
    case KernelKind::INTERFACE_EPR:
      return epr_type == InterfaceDielectric::MS;
    case KernelKind::SURFACE_FLUX:
      return flux_type == SurfaceFlux::ELECTRIC;
    case KernelKind::BDR_FLUX_Q:
    case KernelKind::BDR_ENERGY_E:
    case KernelKind::FARFIELD:
      return true;
    default:
      return false;
  }
}

mfem::DenseTensor SurfaceFunctional::MaterialTable(double omega) const
{
  // The tables at ω = 0 are those of the constant materials, with ε∞ for a
  // frequency-dependent one: the assembled layout, which every evaluation overwrites.
  const bool fd = (omega > 0.0) && HasFrequencyDependentMaterialTable();
  switch (kind)
  {
    case KernelKind::INTERFACE_EPR:
      // |D_n|² = |ε|² |E_n|² for the scalar permittivity of a frequency-dependent
      // substrate, applied to each phase of E; a constant substrate keeps its Re{ε}.
      return fd ? MetalSubstratePermittivity(*mat_op, omega)
                : mat_op->GetPermittivityReal();
    case KernelKind::SURFACE_FLUX:
    case KernelKind::BDR_FLUX_Q:
      if (flux_imag_permittivity)
      {
        return fd ? mat_op->EvaluatePermittivityImag(omega) : mat_op->GetPermittivityImag();
      }
      return fd ? mat_op->EvaluatePermittivityReal(omega) : mat_op->GetPermittivityReal();
    case KernelKind::BDR_ENERGY_E:
      return fd ? mat_op->EvaluateStoredEnergyPermittivity(omega)
                : mat_op->GetPermittivityReal();
    case KernelKind::FARFIELD:
      return fd ? mat_op->EvaluateLightSpeed(omega, farfield_models)
                : mat_op->GetLightSpeed();
    default:
      MFEM_ABORT("Surface functional kind has no permittivity material table!");
  }
  return {};
}

void SurfaceFunctional::AppendMaterialTable(int dim,
                                            std::vector<CeedIntScalar> &base_ctx) const
{
  MaterialPropertyCoefficient func(mat_op->GetAttributeToMaterial(), MaterialTable(0.0));
  auto mat_ctx = ceed::PopulateCoefficientContext(dim, &func);
  if (HasFrequencyDependentMaterialTable())
  {
    material_ctx_offset = static_cast<std::ptrdiff_t>(base_ctx.size());
    material_ctx_dim = dim;
  }
  base_ctx.insert(base_ctx.end(), mat_ctx.begin(), mat_ctx.end());
}

void SurfaceFunctional::UpdateMaterialTable(double omega) const
{
  // Called by every evaluation on every process, also where the functional has no local
  // elements (and no retained contexts), so that errors are collective.
  if (!HasFrequencyDependentMaterialTable())
  {
    return;
  }
  MFEM_VERIFY(omega > 0.0, "Frequency-dependent material postprocessing requires a "
                           "positive frequency!");
  // The table has the layout it was assembled with: only the material values change.
  MaterialPropertyCoefficient func(mat_op->GetAttributeToMaterial(), MaterialTable(omega));
  if (material_ctx_offset >= 0)
  {
    fem::UpdateGroupOperatorContexts(
        groups, static_cast<std::size_t>(material_ctx_offset),
        ceed::PopulateCoefficientContext(material_ctx_dim, &func));
  }
}

std::vector<CeedIntScalar> SurfaceFunctional::BuildBaseContext(int dim, bool is_2d) const
{
  std::vector<CeedIntScalar> base_ctx;
  if (kind == KernelKind::INTERFACE_EPR)
  {
    // CeedIntScalar is a union, so the runtime integrand selector (epr_type) needs its
    // own slot: [0].first = epr_type (0 = DEFAULT, 1 = MA, 2 = MS, 3 = SA), then
    // [1].second = scale0, [2].second = scale1, then (MS only) the material context. The
    // shared kernel passes ctx + 1 to the per-type helpers so their relative layout
    // (scale0, scale1, material) is unchanged.
    base_ctx.resize(3);
    base_ctx[1].second = 0.0;
    base_ctx[2].second = 0.0;
    switch (epr_type)
    {
      case InterfaceDielectric::DEFAULT:
        base_ctx[0].first = 0;
        base_ctx[1].second = 0.5 * epr_t * epr_epsilon;
        break;
      case InterfaceDielectric::MA:
        base_ctx[0].first = 1;
        base_ctx[1].second = 0.5 * epr_t / epr_epsilon;
        break;
      case InterfaceDielectric::MS:
        {
          base_ctx[0].first = 2;
          base_ctx[1].second = 0.5 * epr_t / epr_epsilon;
          AppendMaterialTable(dim, base_ctx);
        }
        break;
      case InterfaceDielectric::SA:
        base_ctx[0].first = 3;
        base_ctx[1].second = 0.5 * epr_t * epr_epsilon;
        base_ctx[2].second = 0.5 * epr_t / epr_epsilon;
        break;
    }
  }
  else if (kind == KernelKind::SURFACE_FLUX)
  {
    base_ctx.resize(5);
    base_ctx[0].second = 1.0;  // Normal sign, set per group
    base_ctx[1].first = flux_two_sided;
    for (int d = 0; d < 3; d++)
    {
      base_ctx[2 + d].second = (flux_x0.Size() > d) ? flux_x0(d) : 0.0;
    }
    if (flux_type == SurfaceFlux::ELECTRIC)
    {
      AppendMaterialTable(3, base_ctx);
    }
    else if (flux_type == SurfaceFlux::POWER)
    {
      MaterialPropertyCoefficient invmu_func(mat_op->GetAttributeToMaterial(),
                                             mat_op->GetInvPermeability());
      auto mat_ctx = ceed::PopulateCoefficientContext(3, &invmu_func);
      base_ctx.insert(base_ctx.end(), mat_ctx.begin(), mat_ctx.end());
    }
  }
  else if (kind == KernelKind::CONDUCTOR_LOSS)
  {
    // [0].second = scale, then the inverse permeability material context (scalar 1x1
    // out-of-plane component in 2D).
    base_ctx.resize(1);
    base_ctx[0].second = 1.0;
    MaterialPropertyCoefficient invmu_func(mat_op->GetAttributeToMaterial(),
                                           mat_op->GetCurlCurlInvPermeability());
    auto mat_ctx = ceed::PopulateCoefficientContext(is_2d ? 1 : dim, &invmu_func);
    base_ctx.insert(base_ctx.end(), mat_ctx.begin(), mat_ctx.end());
  }
  else if (kind == KernelKind::BDR_FLUX_Q || kind == KernelKind::BDR_CURRENT_J)
  {
    base_ctx.resize(2);
    base_ctx[0].second = 1.0;  // Normal sign, set per group
    base_ctx[1].second = viz_scaling;
    const bool magnetic = (kind == KernelKind::BDR_CURRENT_J);
    if (magnetic)
    {
      MaterialPropertyCoefficient coeff_func(mat_op->GetAttributeToMaterial(),
                                             mat_op->GetCurlCurlInvPermeability());
      auto mat_ctx = ceed::PopulateCoefficientContext(is_2d ? 1 : dim, &coeff_func);
      base_ctx.insert(base_ctx.end(), mat_ctx.begin(), mat_ctx.end());
    }
    else
    {
      AppendMaterialTable(dim, base_ctx);
    }
  }
  else if (kind == KernelKind::BDR_POYNTING)
  {
    // Pointwise S = scale * E x (mu^-1 B).
    base_ctx.resize(1);
    base_ctx[0].second = viz_scaling;
    MaterialPropertyCoefficient invmu_func(mat_op->GetAttributeToMaterial(),
                                           mat_op->GetCurlCurlInvPermeability());
    auto mat_ctx = ceed::PopulateCoefficientContext(is_2d ? 1 : dim, &invmu_func);
    base_ctx.insert(base_ctx.end(), mat_ctx.begin(), mat_ctx.end());
  }
  else if (kind == KernelKind::BDR_ENERGY_E || kind == KernelKind::BDR_ENERGY_M)
  {
    // Shared energy kernel: [0].first = piola (0 = ND/E, 1 = RT/B), [1].second = scaling,
    // material table at +2.
    base_ctx.resize(2);
    base_ctx[0].first = (kind == KernelKind::BDR_ENERGY_M) ? 1 : 0;
    base_ctx[1].second = viz_scaling;
    const bool magnetic = (kind == KernelKind::BDR_ENERGY_M);
    if (magnetic)
    {
      MaterialPropertyCoefficient coeff_func(mat_op->GetAttributeToMaterial(),
                                             mat_op->GetCurlCurlInvPermeability());
      auto mat_ctx = ceed::PopulateCoefficientContext(is_2d ? 1 : dim, &coeff_func);
      base_ctx.insert(base_ctx.end(), mat_ctx.begin(), mat_ctx.end());
    }
    else
    {
      AppendMaterialTable(dim, base_ctx);
    }
  }
  else if (kind == KernelKind::MODE_OVERLAP)
  {
    // Group-specific entries are filled after selecting the boundary attribute:
    // [0].first = type, [1].second = scale, [2..4].second = direction/origin.
    base_ctx.resize(5);
  }
  else if (kind == KernelKind::FARFIELD)
  {
    const int N = farfield_batch_size;
    MFEM_VERIFY(N > 0 && N <= static_cast<int>(farfield_dirs.size()),
                "Invalid far-field direction batch size!");
    const auto b_map_type = rt_fespace->FEColl()->GetMapType(dim);
    MFEM_VERIFY(b_map_type == mfem::FiniteElement::H_CURL ||
                    b_map_type == mfem::FiniteElement::H_DIV,
                "Far-field postprocessing requires an H(curl) or H(div) magnetic field "
                "space!");
    base_ctx.resize(8 + 3 * N);
    base_ctx[0].second = 1.0;  // Normal sign, set per group
    base_ctx[1].second = farfield_omega.real();
    base_ctx[2].second = farfield_omega.imag();
    base_ctx[3].first = N;
    base_ctx[4].first = (b_map_type == mfem::FiniteElement::H_DIV) ? 1 : 0;
    const auto k_F = mat_op->GetFloquetWaveVector(farfield_omega.real());
    for (int c = 0; c < 3; c++)
    {
      base_ctx[5 + c].second = k_F[c];
    }
    for (int d = 0; d < N; d++)
    {
      for (int c = 0; c < 3; c++)
      {
        base_ctx[8 + 3 * d + c].second = farfield_dirs[d][c];
      }
    }
    AppendMaterialTable(3, base_ctx);
  }
  else
  {
    base_ctx.resize(2);
    base_ctx[0].second = 0.0;
    base_ctx[1].second = 1.0;
    if (kind == KernelKind::BDR_FIELD_E || kind == KernelKind::BDR_FIELD_B)
    {
      // Shared vector field kernel: [0].first = piola (0 = ND/E, 1 = RT/B),
      // [1].second = output scale.
      base_ctx[0].first = (kind == KernelKind::BDR_FIELD_B) ? 1 : 0;
    }
  }
  return base_ctx;
}

void SurfaceFunctional::ConfigureGroupQFunction(bool is_2d, bool has_b, double side_scale,
                                                double normal_scale, int bdr_attr,
                                                const std::vector<CeedIntScalar> &base_ctx,
                                                std::vector<CeedIntScalar> &ctx,
                                                ceed::CeedQFunctionInfo &info) const
{
  ctx = base_ctx;
  switch (kind)
  {
    case KernelKind::AREA:
      info.apply_qf = is_2d ? f_integ_surf_area_21 : f_integ_surf_area_32;
      info.apply_qf_path = is_2d ? PalaceQFunctionRelativePath(f_integ_surf_area_21_loc)
                                 : PalaceQFunctionRelativePath(f_integ_surf_area_32_loc);
      break;
    case KernelKind::HCURL_NORM2:
      info.apply_qf = is_2d ? f_integ_surf_hcurl_norm2_21 : f_integ_surf_hcurl_norm2_32;
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(f_integ_surf_hcurl_norm2_21_loc)
                : PalaceQFunctionRelativePath(f_integ_surf_hcurl_norm2_32_loc);
      break;
    case KernelKind::INTERFACE_EPR:
      // All four interface types share one kernel; epr_type is set in base_ctx[0].first.
      info.apply_qf = is_2d ? (has_b ? f_integ_surf_epr_2_21 : f_integ_surf_epr_1_21)
                            : (has_b ? f_integ_surf_epr_2_32 : f_integ_surf_epr_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_integ_surf_epr_2_21_loc
                                                    : f_integ_surf_epr_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_integ_surf_epr_2_32_loc
                                                    : f_integ_surf_epr_1_32_loc);
      break;
    case KernelKind::CONDUCTOR_LOSS:
      // The "_2" kernel evaluates the thin film sheet current from both sides; the faces of
      // a thick conductor use separate one-sided operators.
      info.apply_qf = is_2d ? (has_b ? f_integ_surf_cond_2_21 : f_integ_surf_cond_1_21)
                            : (has_b ? f_integ_surf_cond_2_32 : f_integ_surf_cond_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_integ_surf_cond_2_21_loc
                                                    : f_integ_surf_cond_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_integ_surf_cond_2_32_loc
                                                    : f_integ_surf_cond_1_32_loc);
      break;
    case KernelKind::BDR_FIELD_E:
    case KernelKind::BDR_FIELD_B:
      // Shared vector field kernel; the ND/RT Piola is set in base_ctx[0].first.
      // Split fixed-rule sides use ApplyAdd with a half scale for averages.
      ctx[1].second *= side_scale;
      info.apply_qf = is_2d ? (has_b ? f_eval_bdr_field_2_21 : f_eval_bdr_field_1_21)
                            : (has_b ? f_eval_bdr_field_2_32 : f_eval_bdr_field_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_eval_bdr_field_2_21_loc
                                                    : f_eval_bdr_field_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_eval_bdr_field_2_32_loc
                                                    : f_eval_bdr_field_1_32_loc);
      break;
    case KernelKind::BDR_FIELD_H1:
      ctx[1].second *= side_scale;
      info.apply_qf = is_2d ? (has_b ? f_eval_bdr_field_h1_2_21 : f_eval_bdr_field_h1_1_21)
                            : (has_b ? f_eval_bdr_field_h1_2_32 : f_eval_bdr_field_h1_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_eval_bdr_field_h1_2_21_loc
                                                    : f_eval_bdr_field_h1_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_eval_bdr_field_h1_2_32_loc
                                                    : f_eval_bdr_field_h1_1_32_loc);
      break;
    case KernelKind::BDR_FLUX_Q:
      ctx[0].second = normal_scale;
      info.apply_qf = is_2d ? (has_b ? f_eval_bdr_flux_q_2_21 : f_eval_bdr_flux_q_1_21)
                            : (has_b ? f_eval_bdr_flux_q_2_32 : f_eval_bdr_flux_q_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_eval_bdr_flux_q_2_21_loc
                                                    : f_eval_bdr_flux_q_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_eval_bdr_flux_q_2_32_loc
                                                    : f_eval_bdr_flux_q_1_32_loc);
      break;
    case KernelKind::BDR_CURRENT_J:
      ctx[0].second = normal_scale;
      info.apply_qf = is_2d
                          ? (has_b ? f_eval_bdr_current_j_2_21 : f_eval_bdr_current_j_1_21)
                          : (has_b ? f_eval_bdr_current_j_2_32 : f_eval_bdr_current_j_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_eval_bdr_current_j_2_21_loc
                                                    : f_eval_bdr_current_j_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_eval_bdr_current_j_2_32_loc
                                                    : f_eval_bdr_current_j_1_32_loc);
      break;
    case KernelKind::BDR_ENERGY_E:
    case KernelKind::BDR_ENERGY_M:
      // Shared kernel; the ND/RT Piola is set in base_ctx[0].first.
      ctx[1].second *= side_scale;
      info.apply_qf = is_2d ? (has_b ? f_eval_bdr_energy_2_21 : f_eval_bdr_energy_1_21)
                            : (has_b ? f_eval_bdr_energy_2_32 : f_eval_bdr_energy_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_eval_bdr_energy_2_21_loc
                                                    : f_eval_bdr_energy_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_eval_bdr_energy_2_32_loc
                                                    : f_eval_bdr_energy_1_32_loc);
      break;
    case KernelKind::BDR_POYNTING:
      ctx[0].second *= side_scale;
      info.apply_qf = is_2d ? (has_b ? f_eval_bdr_poynting_2_21 : f_eval_bdr_poynting_1_21)
                            : (has_b ? f_eval_bdr_poynting_2_32 : f_eval_bdr_poynting_1_32);
      info.apply_qf_path =
          is_2d ? PalaceQFunctionRelativePath(has_b ? f_eval_bdr_poynting_2_21_loc
                                                    : f_eval_bdr_poynting_1_21_loc)
                : PalaceQFunctionRelativePath(has_b ? f_eval_bdr_poynting_2_32_loc
                                                    : f_eval_bdr_poynting_1_32_loc);
      break;
    case KernelKind::FARFIELD:
      ctx[0].second = normal_scale;
      info.apply_qf = f_integ_surf_farfield_32;
      info.apply_qf_path = PalaceQFunctionRelativePath(f_integ_surf_farfield_32_loc);
      break;
    case KernelKind::MODE_OVERLAP:
      {
        auto mode_it = mode_coeff_by_attr.find(bdr_attr);
        MFEM_VERIFY(mode_it != mode_coeff_by_attr.end(),
                    "Missing mode coefficient for marked boundary attribute!");
        const auto &mode = mode_it->second;
        ctx[0].first = (mode.type == SurfaceModeCoefficient::Type::COAXIAL) ? 1 : 0;
        ctx[1].second = mode.scale;
        const auto &data = (mode.type == SurfaceModeCoefficient::Type::COAXIAL)
                               ? mode.origin
                               : mode.direction;
        for (int d = 0; d < 3; d++)
        {
          ctx[2 + d].second = data[d];
        }
        info.apply_qf = f_integ_surf_mode_32;
        info.apply_qf_path = PalaceQFunctionRelativePath(f_integ_surf_mode_32_loc);
      }
      break;
    case KernelKind::SURFACE_FLUX:
      // A split flux side uses the one-sided kernel and contributes through the
      // effective context normal scale, retaining difference/average semantics.
      ctx[0].second = normal_scale;
      switch (flux_type)
      {
        case SurfaceFlux::ELECTRIC:
          info.apply_qf = has_b ? f_integ_surf_flux_e_2_32 : f_integ_surf_flux_e_1_32;
          info.apply_qf_path = PalaceQFunctionRelativePath(
              has_b ? f_integ_surf_flux_e_2_32_loc : f_integ_surf_flux_e_1_32_loc);
          break;
        case SurfaceFlux::MAGNETIC:
          info.apply_qf = has_b ? f_integ_surf_flux_m_2_32 : f_integ_surf_flux_m_1_32;
          info.apply_qf_path = PalaceQFunctionRelativePath(
              has_b ? f_integ_surf_flux_m_2_32_loc : f_integ_surf_flux_m_1_32_loc);
          break;
        case SurfaceFlux::POWER:
          info.apply_qf = has_b ? f_integ_surf_flux_p_2_32 : f_integ_surf_flux_p_1_32;
          info.apply_qf_path = PalaceQFunctionRelativePath(
              has_b ? f_integ_surf_flux_p_2_32_loc : f_integ_surf_flux_p_1_32_loc);
          break;
      }
      break;
  }
}

void SurfaceFunctional::AssembleLocal(const Mesh &mesh,
                                      const mfem::Array<int> &bdr_attr_marker)
{
  const int dim = mesh.Dimension();
  const int sdim = mesh.SpaceDimension();
  const bool is_2d = (dim == 2 && sdim == 2);
  const bool is_3d = (dim == 3 && sdim == 3);
  if (!is_2d && !is_3d)
  {
    valid = false;
    return;
  }
  if (IsBufferKind(kind))
  {
    buffer_num_comp = BufferNumComp(kind, sdim);
  }
  if (is_2d && kind != KernelKind::AREA && kind != KernelKind::HCURL_NORM2 &&
      kind != KernelKind::INTERFACE_EPR && kind != KernelKind::CONDUCTOR_LOSS &&
      !IsBufferKind(kind))
  {
    valid = false;
    return;
  }
  const mfem::ParMesh &pmesh = mesh.Get();
  MFEM_VERIFY(pmesh.GetNodes(), "The mesh has no nodal FE space!");
  const mfem::FiniteElementSpace &mesh_fespace = *pmesh.GetNodes()->FESpace();
  const bool need_field = (kind != KernelKind::AREA);
  Ceed ceed = ceed::internal::GetCeedObjects()[0];
  // Far fields trace the interior faces from the side facing the center of the bounding
  // box of the marked boundary elements (collective).
  mfem::Vector farfield_x0;
  if (kind == KernelKind::FARFIELD)
  {
    mfem::Vector bbmin, bbmax;
    mesh::GetAxisAlignedBoundingBox(pmesh, bdr_attr_marker, true, bbmin, bbmax);
    farfield_x0 = bbmin;
    farfield_x0 += bbmax;
    farfield_x0 *= 0.5;
  }
  // Plan the evaluation for each marked boundary element and group it by its fixed
  // mapped face/subface transformation. The process-lifetime registry key also carries
  // the exact mapped point-rule signature, so equal canonical maps reuse tabulations
  // across evaluator rebuilds while distinct supplied rules never alias.
  std::map<FaceConfigKey, FaceGroup> face_groups;
  int num_marked = 0;
  const bool buffer_kind = IsBufferKind(kind);
  // Interior boundary elements of buffer kinds write both sides to the output slot of the
  // boundary element, or, for the two-sided output layout of a sampling plan, side B to
  // out_slot_b (see FaceSamplingPlan).
  auto AddBoundaryElement =
      [&](const ElemPlan &plan, int i, int attr, mfem::Geometry::Type bdr_geom, int nq,
          mfem::Geometry::Type vol_geom_a, mfem::Geometry::Type vol_geom_b, int out_slot,
          int out_slot_b, const std::vector<mfem::IntegrationPoint> *cached_points_a,
          const std::vector<int> *cached_permutation_a,
          const std::vector<mfem::IntegrationPoint> *cached_points_b,
          const std::vector<int> *cached_permutation_b,
          const FaceSamplingPlan::Entry *sampling_entry)
  {
    // BoundaryPhysicalTraceCache owns the NC coarse-owner union route. Exclude only
    // those selected leaf sides from this ordinary trace producer; all conforming,
    // fine-side, and no-benefit leaves continue through the established path.
    if (trace_side >= 0 && sampling_entry &&
        (trace_side == 0 ? sampling_entry->union_group_a >= 0
                         : sampling_entry->union_group_b >= 0))
    {
      return;
    }
    auto AddGroup = [&](int elem_a, bool ghost_a, mfem::Geometry::Type geom_a,
                        const std::vector<mfem::IntegrationPoint> &pts_a,
                        const std::vector<long long> &point_key_a, int elem_b, bool ghost_b,
                        mfem::Geometry::Type geom_b,
                        const std::vector<mfem::IntegrationPoint> &pts_b,
                        const std::vector<long long> &point_key_b, double side_scale,
                        double normal_scale, int group_out_slot)
    {
      // INTERFACE_EPR and thin film CONDUCTOR_LOSS are the only non-separable paired
      // operations. Keep their two sides in their common legacy q order. Every one-sided
      // group (including the split buffer and flux paths) instead uses the canonical
      // mapped cloud and retains a canonical_q -> original_q output permutation.
      const bool canonicalize = elem_b < 0;
      const auto Canonicalize = [&](const std::vector<mfem::IntegrationPoint> &pts)
      {
        if (canonicalize)
        {
          const bool is_a = &pts == &plan.pts_a;
          const auto *cached_points = is_a ? cached_points_a : cached_points_b;
          const auto *cached_permutation =
              is_a ? cached_permutation_a : cached_permutation_b;
          if (cached_points && cached_permutation)
          {
            CanonicalMappedRule rule;
            rule.pts = *cached_points;
            rule.canonical_to_original = *cached_permutation;
            return rule;
          }
          return CanonicalizeSymmetricMappedRule(pts);
        }
        CanonicalMappedRule rule;
        rule.pts = pts;
        rule.canonical_to_original = IdentityPointPermutation(static_cast<int>(pts.size()));
        return rule;
      };
      const CanonicalMappedRule routed_a =
          elem_a >= 0 ? Canonicalize(pts_a) : CanonicalMappedRule{};
      const CanonicalMappedRule routed_b =
          elem_b >= 0 ? Canonicalize(pts_b) : CanonicalMappedRule{};

      FaceConfigKey key;
      key.reserve(13 + 4 * (routed_a.pts.size() + routed_b.pts.size()));
      key.push_back(static_cast<long long>(bdr_geom));
      key.push_back(static_cast<long long>(geom_a));
      key.push_back(static_cast<long long>(geom_b));
      key.push_back(static_cast<long long>(ghost_a));
      key.push_back(static_cast<long long>(ghost_b));
      key.push_back(static_cast<long long>(nq));
      // Only normal-dependent kernels need the boundary orientation/sign in their
      // context. Normal-independent averages otherwise fragment into redundant groups.
      const bool uses_normal =
          kind == KernelKind::SURFACE_FLUX || kind == KernelKind::FARFIELD ||
          kind == KernelKind::BDR_FLUX_Q || kind == KernelKind::BDR_CURRENT_J;
      const double effective_normal_scale =
          uses_normal ? (plan.flip ? -normal_scale : normal_scale) : 1.0;
      key.push_back(EncodeDiscreteHalfScale(side_scale));
      key.push_back(EncodeDiscreteHalfScale(effective_normal_scale));
      // EVAL_NONE trace inputs use one canonical side buffer per operator. Keep
      // otherwise equal side-A and side-B groups distinct when a trace cache is used.
      if (trace_cache)
      {
        key.push_back(elem_a == plan.elem_b ? 1 : 0);
      }
      if (kind == KernelKind::MODE_OVERLAP)
      {
        // Mode coefficients are boundary-attribute dependent.
        key.push_back(static_cast<long long>(attr));
      }
      const bool ghost_only_group = elem_a >= 0 && ghost_a && elem_b < 0;
      auto AppendMappedRule = [&key](const std::vector<mfem::IntegrationPoint> &pts)
      { AppendPointRuleSignature(key, pts); };
      // A one-sided ghost group consumes point values imported with EVAL_NONE. Its
      // local operation depends only on the rule size; individual canonical keys are
      // retained for the remote FaceNbrFieldExchange requests below. All locally
      // tabulated sides are keyed by their canonical ordered volume point cloud, not
      // by boundary-face orientation or local-face metadata.
      if (elem_a >= 0 && !ghost_only_group)
      {
        AppendMappedRule(routed_a.pts);
      }
      else
      {
        key.push_back(0);
      }
      if (elem_b >= 0)
      {
        AppendMappedRule(routed_b.pts);
      }
      else
      {
        key.push_back(0);
      }

      auto it = face_groups.find(key);
      if (it == face_groups.end())
      {
        FaceGroup group;
        group.bdr_geom = bdr_geom;
        group.vol_geom_a = geom_a;
        group.vol_geom_b = geom_b;
        group.side_scale = side_scale;
        group.normal_scale = effective_normal_scale;
        group.ghost_a = ghost_a;
        group.ghost_b = ghost_b;
        if (elem_a >= 0)
        {
          FaceConfigKey key_a = key;
          key_a.push_back(0);
          group.mapped_ir_a = GetRegisteredMappedIr(key_a, routed_a.pts);
        }
        if (elem_b >= 0)
        {
          FaceConfigKey key_b = key;
          key_b.push_back(1);
          group.mapped_ir_b = GetRegisteredMappedIr(key_b, routed_b.pts);
        }
        it = face_groups.emplace(key, std::move(group)).first;
      }
      else
      {
        if (elem_a >= 0 && !ghost_only_group)
        {
          MFEM_VERIFY(it->second.mapped_ir_a,
                      "Missing representative side-A mapped rule for trace group!");
          VerifyMappedRuleMatches(*it->second.mapped_ir_a, routed_a.pts);
        }
        if (elem_b >= 0)
        {
          MFEM_VERIFY(it->second.mapped_ir_b,
                      "Missing representative side-B mapped rule for trace group!");
          VerifyMappedRuleMatches(*it->second.mapped_ir_b, routed_b.pts);
        }
      }
      it->second.bdr_indices.push_back(i);
      if (elem_a >= 0)
      {
        if (ghost_a)
        {
          it->second.face_nbr.push_back(plan.face_nbr);
          it->second.ghost_attr.push_back(plan.ghost_attr);
          it->second.face_nbr_point_keys.push_back(point_key_a);
          it->second.face_nbr_points.push_back(routed_a.pts);
        }
        else
        {
          it->second.vol_indices_a.push_back(elem_a);
        }
      }
      if (elem_b >= 0)
      {
        if (ghost_b)
        {
          it->second.face_nbr.push_back(plan.face_nbr);
          it->second.ghost_attr.push_back(plan.ghost_attr);
          it->second.face_nbr_point_keys.push_back(point_key_b);
          it->second.face_nbr_points.push_back(routed_b.pts);
        }
        else
        {
          it->second.vol_indices_b.push_back(elem_b);
        }
      }
      it->second.out_slots.push_back(group_out_slot);
      it->second.trace_sides.push_back(elem_a == plan.elem_b ? 1 : 0);
      it->second.canonical_to_original.push_back(routed_a.canonical_to_original);
      it->second.sampling_entries.push_back(sampling_entry);
    };

    const bool two_sided = plan.elem_a >= 0 && plan.elem_b >= 0;
    if (trace_side == 1 && !two_sided)
    {
      // A physical side-B trace does not exist on an exterior boundary. Leave those
      // entries zero instead of duplicating the local side-A interpolation/Piola work.
      return;
    }
    if (kind == KernelKind::SURFACE_FLUX && two_sided)
    {
      // Surface-flux sides are separable. The normal scale preserves the established
      // two-sided difference or one-sided-value average while both operators reduce
      // into the same boundary-element output slot.
      const double scale_a = flux_two_sided ? 1.0 : 0.5;
      const double scale_b = flux_two_sided ? -1.0 : 0.5;
      AddGroup(plan.elem_a, plan.ghost_a, vol_geom_a, plan.pts_a, plan.point_key_a, -1,
               false, mfem::Geometry::INVALID, {}, {}, 1.0, scale_a, out_slot);
      AddGroup(plan.elem_b, plan.ghost_b, vol_geom_b, plan.pts_b, plan.point_key_b, -1,
               false, mfem::Geometry::INVALID, {}, {}, 1.0, scale_b, out_slot);
    }
    else if (kind == KernelKind::FARFIELD && two_sided)
    {
      // Far fields trace the one side chosen in the plan, with the normal into it: the
      // boundary element normal points into elem_a, so side B flips it (as for the
      // two-sided surface flux).
      if (plan.trace_b)
      {
        AddGroup(plan.elem_b, plan.ghost_b, vol_geom_b, plan.pts_b, plan.point_key_b, -1,
                 false, mfem::Geometry::INVALID, {}, {}, 1.0, -1.0, out_slot);
      }
      else
      {
        AddGroup(plan.elem_a, plan.ghost_a, vol_geom_a, plan.pts_a, plan.point_key_a, -1,
                 false, mfem::Geometry::INVALID, {}, {}, 1.0, 1.0, out_slot);
      }
    }
    else if (buffer_kind && two_sided)
    {
      // Fixed mapped rules are side-specific. Split separable visualization quantities
      // into one-sided operators and accumulate both in the original output slots.
      // Field, energy, and Poynting values average; charge/current are oriented jumps.
      // Physical trace producers retain exactly one side and do not apply the derived
      // output's averaging/jump scale, nor does the two-sided output layout, whose side-B
      // slots are separate.
      const bool average_quantity =
          kind == KernelKind::BDR_FIELD_E || kind == KernelKind::BDR_FIELD_B ||
          kind == KernelKind::BDR_FIELD_H1 || kind == KernelKind::BDR_ENERGY_E ||
          kind == KernelKind::BDR_ENERGY_M || kind == KernelKind::BDR_POYNTING;
      const bool separate_sides = trace_side >= 0 || out_slot_b != out_slot;
      const double side_scale = (average_quantity && !separate_sides) ? 0.5 : 1.0;
      if (trace_side != 1)
      {
        AddGroup(plan.elem_a, plan.ghost_a, vol_geom_a, plan.pts_a, plan.point_key_a, -1,
                 false, mfem::Geometry::INVALID, {}, {}, side_scale, 1.0, out_slot);
      }
      if (trace_side != 0)
      {
        AddGroup(plan.elem_b, plan.ghost_b, vol_geom_b, plan.pts_b, plan.point_key_b, -1,
                 false, mfem::Geometry::INVALID, {}, {}, side_scale, -1.0, out_slot_b);
      }
    }
    else if ((kind == KernelKind::INTERFACE_EPR && plan.sum_sides) ||
             (kind == KernelKind::CONDUCTOR_LOSS && two_sided && !cond_thin_film))
    {
      // An interior boundary separating the fields on its two sides (such as a thin metal
      // sheet, or the two faces of a thick conductor): the energies (losses) of both sides
      // add, as for a mesh cut along the boundary, which makes the operation separable.
      AddGroup(plan.elem_a, plan.ghost_a, vol_geom_a, plan.pts_a, plan.point_key_a, -1,
               false, mfem::Geometry::INVALID, {}, {}, 1.0, 1.0, out_slot);
      AddGroup(plan.elem_b, plan.ghost_b, vol_geom_b, plan.pts_b, plan.point_key_b, -1,
               false, mfem::Geometry::INVALID, {}, {}, 1.0, 1.0, out_slot);
    }
    else
    {
      // Keep non-separable two-sided interface EPR and thin film conductor loss paired.
      // All other unsplit groups are ordinary one-sided fixed mapped-rule operators.
      AddGroup(plan.elem_a, plan.ghost_a, vol_geom_a, plan.pts_a, plan.point_key_a,
               plan.elem_b, plan.ghost_b, vol_geom_b, plan.pts_b, plan.point_key_b, 1.0,
               1.0, out_slot);
    }
  };

  if (buffer_kind && sampling_plan)
  {
    MFEM_VERIFY(
        sampling_plan->Matches(mesh, bdr_attr_marker, viz_lod),
        "Boundary point-field evaluator received an incompatible face sampling plan!");
    FaceSamplingPlan::NoteReuse();
    // Physical trace producers fill the trace layout of the plan, and the visualization
    // fields its output layout (the same unless two-sided).
    const bool output_layout = (trace_side < 0);
    buffer_bases =
        output_layout ? sampling_plan->OutputBases() : sampling_plan->BufferBases();
    buffer_size =
        (output_layout ? sampling_plan->NumOutputPoints() : sampling_plan->NumPoints()) *
        buffer_num_comp;
    num_marked = static_cast<int>(sampling_plan->Entries().size());
    for (const auto &entry : sampling_plan->Entries())
    {
      ElemPlan plan;
      plan.bdr_elem = entry.bdr_elem;
      plan.elem_a = entry.elem_a;
      plan.elem_b = entry.elem_b;
      plan.pts_a = entry.points_a;
      plan.pts_b = entry.points_b;
      plan.flip = entry.flip;
      plan.ghost_b = entry.ghost_b;
      plan.face_nbr = entry.face_nbr;
      plan.ghost_attr = entry.ghost_attr;
      plan.ghost_geom = entry.vol_geom_b;
      plan.point_key_a = entry.point_key_a;
      plan.point_key_b = entry.point_key_b;
      const int nq = static_cast<int>(entry.points_a.size());
      const int out_slot = sampling_plan->OutputBase(entry, 0);
      const int out_slot_b = (output_layout && entry.output_base_b >= 0)
                                 ? sampling_plan->OutputBase(entry, 1)
                                 : out_slot;
      AddBoundaryElement(
          plan, entry.bdr_elem, entry.attr, entry.bdr_geom, nq, entry.vol_geom_a,
          entry.vol_geom_b, out_slot, out_slot_b, &entry.points_a,
          &entry.canonical_to_original_a, entry.elem_b >= 0 ? &entry.points_b : nullptr,
          entry.elem_b >= 0 ? &entry.canonical_to_original_b : nullptr, &entry);
    }
  }
  else
  {
    mfem::FaceElementTransformations FET;
    mfem::IsoparametricTransformation T1, T2;
    for (int i = 0; i < pmesh.GetNBE(); i++)
    {
      const int attr = pmesh.GetBdrAttribute(i);
      if (!bdr_attr_marker[attr - 1])
      {
        continue;
      }

      // Get the face and attached element transformations following the same
      // conventions as the legacy BdrGridFunctionCoefficient evaluation path
      // (FET.Elem1 always exists and is local, FET.Elem2 exists for interior
      // boundaries and may correspond to a face neighbor element on another process
      // for boundaries on parallel interfaces).
      const bool flip = BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(
          i, pmesh, FET, T1, T2);
      const bool has_elem2 = (FET.Elem2 != nullptr);
      const bool elem2_local = has_elem2 && (FET.Elem2No < pmesh.GetNE());

      // Decide which side(s) the field is evaluated from following the established
      // coefficient semantics (see InterfaceDielectricCoefficient and
      // BdrSurfaceFluxCoefficient).
      ElemPlan plan;
      plan.bdr_elem = i;
      plan.flip = flip;
      if (!need_field)
      {
        // No field inputs (side selection does not apply).
      }
      else if (kind == KernelKind::HCURL_NORM2 || kind == KernelKind::MODE_OVERLAP)
      {
        plan.elem_a = FET.Elem1No;
      }
      else if (kind == KernelKind::FARFIELD)
      {
        plan.elem_a = FET.Elem1No;
        if (has_elem2)
        {
          // Interior surface: trace the inside, as the only element of an external
          // boundary, the side facing the center x0: its outward normal at the face center
          // points away from x0. The choice depends on geometry only, so it does not
          // depend on the partitioning (each boundary element is held by a single process;
          // Elem2 can be a face neighbor element). The (flipped) boundary element normal
          // points into Elem1, as in the kernel.
          plan.elem_b = FET.Elem2No;
          mfem::IsoparametricTransformation T;
          pmesh.GetBdrElementTransformation(i, &T);
          const auto &ip = mfem::Geometries.GetCenter(T.GetGeometryType());
          T.SetIntPoint(&ip);
          double n_data[3], dx_data[3];
          mfem::Vector n(n_data, sdim), dx(dx_data, sdim);
          BdrGridFunctionCoefficient::GetNormal(T, n, flip);
          T.Transform(ip, dx);
          dx -= farfield_x0;
          plan.trace_b = (n * dx > 0.0);
        }
      }
      else if (kind == KernelKind::SURFACE_FLUX || kind == KernelKind::CONDUCTOR_LOSS ||
               IsBufferKind(kind))
      {
        plan.elem_a = FET.Elem1No;
        if (has_elem2)
        {
          plan.elem_b = FET.Elem2No;
        }
      }
      else  // INTERFACE_EPR
      {
        // The sides of the interface energy (GetInterfaceDielectricSides), skipping the
        // element if neither side qualifies, as it contributes zero.
        const bool sum_sides = has_elem2 && attr <= epr_sum_sides_marker.Size() &&
                               epr_sum_sides_marker[attr - 1];
        const auto sides =
            GetInterfaceDielectricSides(epr_type, *mat_op, FET.Elem1->Attribute,
                                        has_elem2 ? FET.Elem2->Attribute : 0, sum_sides);
        if (!sides.first)
        {
          continue;
        }
        plan.elem_a = (sides.first == 1) ? FET.Elem1No : FET.Elem2No;
        if (sides.second)
        {
          plan.elem_b = FET.Elem2No;
        }
        plan.sum_sides = sides.sum;
      }

      // A two-sided interior boundary on a parallel interface: the Elem2 side is a face
      // neighbor (ghost) element on another process. Its field is not in the local
      // vector; it is pulled via FaceNbrFieldExchange (built below from the mapped
      // points) and fed to the ghost side of the operator, so the libCEED path handles
      // it without falling back to the legacy coefficients. Only Elem2 can be a ghost.
      if (plan.elem_a >= 0 && plan.elem_a >= pmesh.GetNE())
      {
        plan.ghost_a = true;
      }
      if (plan.elem_b >= 0 && !elem2_local)
      {
        plan.ghost_b = true;
      }
      if (plan.ghost_a || plan.ghost_b)
      {
        plan.face_nbr = FET.Elem2No - pmesh.GetNE();
        plan.ghost_attr = FET.Elem2->Attribute;
        // The ghost element index is out of range for pmesh.GetElementGeometry; capture
        // its geometry here while the face neighbor transformation is in scope.
        plan.ghost_geom = FET.Elem2->GetGeometryType();
      }

      // Map the face quadrature points to the volume element reference space(s):
      // boundary element reference coordinates -> face reference coordinates
      // (TransformBdrElementToFace with the boundary element to face orientation) ->
      // element 1/2 reference coordinates (FET.Loc1/Loc2).
      const auto bdr_geom = pmesh.GetBdrElementGeometry(i);
      const bool buffer_kind = IsBufferKind(kind);
      const mfem::IntegrationRule &face_ir =
          buffer_kind ? mfem::GlobGeometryRefiner.Refine(bdr_geom, viz_lod, 1)->RefPts
                      : mfem::IntRules.Get(
                            bdr_geom, fem::DefaultIntegrationOrder::Get(pmesh, bdr_geom));
      const int nq = face_ir.GetNPoints();
      int f, o;
      pmesh.GetBdrElementFace(i, &f, &o);
      auto MapPoints = [&](mfem::IntegrationPointTransformation &loc,
                           std::vector<mfem::IntegrationPoint> &pts)
      {
        pts.resize(nq);
        for (int q = 0; q < nq; q++)
        {
          mfem::IntegrationPoint fip = mfem::Mesh::TransformBdrElementToFace(
              FET.GetGeometryType(), o, face_ir.IntPoint(q));
          loc.Transform(fip, pts[q]);
          pts[q].weight = face_ir.IntPoint(q).weight;
        }
      };
      if (plan.elem_a >= 0)
      {
        MapPoints(plan.elem_a == FET.Elem1No ? FET.Loc1 : FET.Loc2, plan.pts_a);
      }
      if (plan.elem_b >= 0)
      {
        MapPoints(FET.Loc2, plan.pts_b);
      }

      // Canonicalize the mapped volume cloud before deriving its finite registry key.
      // The boundary element's face orientation can only reorder this symmetric rule;
      // local faces and NC subfaces with genuinely different maps retain distinct clouds.
      const auto vol_geom_a = plan.ghost_a         ? plan.ghost_geom
                              : (plan.elem_a >= 0) ? pmesh.GetElementGeometry(plan.elem_a)
                                                   : mfem::Geometry::INVALID;
      const auto vol_geom_b = plan.ghost_b         ? plan.ghost_geom
                              : (plan.elem_b >= 0) ? pmesh.GetElementGeometry(plan.elem_b)
                                                   : mfem::Geometry::INVALID;
      if (plan.elem_a >= 0)
      {
        const auto canonical = CanonicalizeSymmetricMappedRule(plan.pts_a);
        plan.point_key_a =
            MakeCanonicalTracePointKey(vol_geom_a, bdr_geom, face_ir, canonical.pts);
      }
      if (plan.elem_b >= 0)
      {
        const auto canonical = CanonicalizeSymmetricMappedRule(plan.pts_b);
        plan.point_key_b =
            MakeCanonicalTracePointKey(vol_geom_b, bdr_geom, face_ir, canonical.pts);
      }

      int out_slot;
      if (IsBufferKind(kind))
      {
        if (buffer_bases.empty())
        {
          buffer_bases.resize(pmesh.GetNBE(), -1);
        }
        const int nc = buffer_num_comp;
        out_slot = buffer_size / nc;
        buffer_bases[i] = out_slot;
        buffer_size += nq * nc;
        num_marked++;
      }
      else
      {
        out_slot = num_marked++;
        local_out_attrs.push_back(attr);
      }

      AddBoundaryElement(plan, i, attr, bdr_geom, nq, vol_geom_a, vol_geom_b, out_slot,
                         out_slot, nullptr, nullptr, nullptr, nullptr, nullptr);
    }
  }

  // Far-field operators produce 6 values (Re/Im of a 3-vector) per direction. Process
  // directions in bounded batches: reference backends retain an element output vector
  // with num_marked * num_out entries for each operator, even though the final reduction
  // has only num_out entries. Each batch therefore bounds the aggregate retained element
  // storage across groups, and the output restriction reduces elements directly into the
  // compact local output vector.
  int num_out = 1;
  if (kind == KernelKind::FARFIELD)
  {
    MFEM_VERIFY(!farfield_dirs.empty(),
                "Far-field postprocessing requires at least one observation direction!");
    MFEM_VERIFY(farfield_dirs.size() <=
                    static_cast<std::size_t>(std::numeric_limits<int>::max() / 6),
                "Too many far-field observation directions!");
    const CeedSize values_per_direction =
        6 * static_cast<CeedSize>(std::max(num_marked, 1));
    const CeedSize storage_batch_size = std::max<CeedSize>(
        1, FarFieldMaxBatchStorage / (sizeof(CeedScalar) * values_per_direction));
    farfield_batch_size = static_cast<int>(std::min<CeedSize>(
        std::min<CeedSize>(farfield_dirs.size(), FarFieldMaxDirectionsPerBatch),
        storage_batch_size));
    num_out = 6 * farfield_batch_size;
  }
  local_out.SetSize(buffer_kind                      ? 0
                    : (kind == KernelKind::FARFIELD) ? num_out
                                                     : num_marked * num_out);
  local_out.UseDevice(true);

  auto GetFieldStaging = [this](int source,
                                const mfem::ParFiniteElementSpace &fespace) -> Vector &
  {
    MFEM_VERIFY(source >= 0 && source < static_cast<int>(field_staging.size()),
                "Invalid source slot for surface functional field input!");
    auto &staging = field_staging[source];
    if (staging.Size() == 0)
    {
      staging.SetSize(fespace.GetVSize());
      staging.UseDevice(true);
      staging = 0.0;
    }
    MFEM_VERIFY(staging.Size() == fespace.GetVSize(),
                "Surface functional source slot is used with mismatched field spaces!");
    return staging;
  };

  // Build the (group independent part of the) QFunction context for the integrand.
  std::vector<CeedIntScalar> base_ctx = BuildBaseContext(dim, is_2d);
  // Build the face neighbor field exchange for any ghost (face neighbor) sides of
  // two-sided interior boundaries on parallel interfaces. Collective: all processes
  // participate (those without ghost faces pose no requests), so the decision is reduced
  // globally. Each ghost face requests the neighbor's volume field at the mapped face
  // quadrature points; the returned physical-space values feed the ghost side below.
  {
    int any_ghost = 0;
    for (const auto &[k, g] : face_groups)
    {
      if (g.ghost_a || g.ghost_b)
      {
        any_ghost = 1;
        break;
      }
    }
    Mpi::GlobalSum(1, &any_ghost, comm);
    if (any_ghost > 0 && !trace_cache)
    {
      // Source slots match the field inputs: SURFACE_FLUX uses slot 0 = E (nd_fespace)
      // and slot 1 = B (rt_fespace), FARFIELD the real and imaginary parts of both; all
      // other kinds carry a single field at slot 0.
      std::array<const mfem::ParFiniteElementSpace *, FaceNbrFieldExchange::MaxSources>
          ex_fes = {nullptr, nullptr, nullptr, nullptr};
      unsigned int source_mask;
      if (kind == KernelKind::SURFACE_FLUX)
      {
        ex_fes[0] = nd_fespace;
        ex_fes[1] = rt_fespace;
        source_mask = (flux_type == SurfaceFlux::ELECTRIC)   ? 0b01u
                      : (flux_type == SurfaceFlux::MAGNETIC) ? 0b10u
                                                             : 0b11u;
      }
      else if (kind == KernelKind::BDR_POYNTING)
      {
        ex_fes[0] = nd_fespace;
        ex_fes[1] = rt_fespace;
        source_mask = 0b11u;
      }
      else if (kind == KernelKind::FARFIELD)
      {
        // Slots 0-1 = Re/Im E (nd_fespace), slots 2-3 = Re/Im B (rt_fespace).
        ex_fes = {nd_fespace, nd_fespace, rt_fespace, rt_fespace};
        source_mask = 0b1111u;
      }
      else
      {
        ex_fes[0] = rt_fespace ? rt_fespace : nd_fespace;
        source_mask = 0b01u;
      }
      std::vector<FaceNbrFieldExchange::Request> requests;
      for (auto &[k, g] : face_groups)
      {
        if (!(g.ghost_a || g.ghost_b))
        {
          continue;
        }
        const mfem::IntegrationRule &ir = g.ghost_a ? *g.mapped_ir_a : *g.mapped_ir_b;
        std::vector<mfem::IntegrationPoint> pts(ir.GetNPoints());
        for (int q = 0; q < ir.GetNPoints(); q++)
        {
          pts[q] = ir.IntPoint(q);
        }
        MFEM_VERIFY(g.face_nbr_point_keys.size() == g.face_nbr.size() &&
                        g.face_nbr_points.size() == g.face_nbr.size(),
                    "Invalid face-neighbor point-key layout for surface functional!");
        g.req_idx.resize(g.face_nbr.size());
        for (std::size_t e = 0; e < g.face_nbr.size(); e++)
        {
          g.req_idx[e] = static_cast<int>(requests.size());
          auto &req = requests.emplace_back();
          req.face_nbr_elem = g.face_nbr[e];
          req.source_mask = source_mask;
          req.point_key = g.face_nbr_point_keys[e];
          req.pts = g.face_nbr_points[e].empty() ? pts : g.face_nbr_points[e];
        }
      }
      face_nbr_exchange = std::make_unique<FaceNbrFieldExchange>(mesh, ex_fes, requests);
      // Warm-up is collective: this rank may serve a neighbor's request for a source slot
      // that none of its local output groups consume. Allocate every exchanged source at
      // its exact FE-space length before passing the synthetic source array to Exchange().
      for (int source = 0; source < FaceNbrFieldExchange::MaxSources; source++)
      {
        if ((source_mask & (1u << source)) && ex_fes[source])
        {
          GetFieldStaging(source, *ex_fes[source]);
        }
      }
    }
  }

  // Assemble a libCEED operator for each group. For now, all operators are constructed
  // on a single Ceed context (no OpenMP parallel assembly or application; correctness
  // first, this can be extended with the thread partitioning of fem/mesh.cpp later).
  for (auto &face_group : face_groups)
  {
    auto &group = face_group.second;
    const std::size_t num_elem = group.bdr_indices.size();
    const bool has_b = !group.vol_indices_b.empty() || group.ghost_b;
    const bool buffer_kind = IsBufferKind(kind);
    const mfem::IntegrationRule &face_ir =
        buffer_kind
            ? mfem::GlobGeometryRefiner.Refine(group.bdr_geom, viz_lod, 1)->RefPts
            : mfem::IntRules.Get(group.bdr_geom,
                                 fem::DefaultIntegrationOrder::Get(pmesh, group.bdr_geom));

    // Objects are owned by the assembled operator; scratch destroys our references.
    ceed::CeedAssemblyScratch scratch(ceed);

    // Assemble the inputs in the order expected by the QFunctions: quadrature weights
    // and boundary element mesh node gradients (surface measure and normal), per-side
    // volume element attributes (material lookup) and mesh node gradients at the mapped
    // points (Piola transformations), coordinates (SURFACE_FLUX only), then the field
    // inputs (side 1 fields, then side 2 fields). The geometry is computed on the fly
    // in the QFunctions (no stored geometry factor data).
    std::vector<ceed::CeedFunctionalFieldInput> inputs;
    std::vector<std::pair<std::string, int>> field_sources;
    std::vector<std::string> mesh_node_fields;
    const bool field_value_kind = kind == KernelKind::BDR_FIELD_E ||
                                  kind == KernelKind::BDR_FIELD_B ||
                                  kind == KernelKind::BDR_FIELD_H1;
    const bool needs_face_geom = !field_value_kind && kind != KernelKind::BDR_ENERGY_E &&
                                 kind != KernelKind::BDR_ENERGY_M &&
                                 kind != KernelKind::BDR_POYNTING;
    const bool needs_elem_attr = !field_value_kind && kind != KernelKind::MODE_OVERLAP;

    // Fixed mapped volume rules use canonical q order. Face-only quantities must use
    // that same order, but a boundary-element basis is naturally tabulated in the
    // legacy boundary-rule order. Precompute the small face geometry/coordinate arrays
    // once at setup and pass them through ordinary EVAL_NONE restrictions. This is a
    // setup-only CPU loop; all recurring field evaluation and routing remains device
    // libCEED work.
    const int face_nq = face_ir.GetNPoints();
    MFEM_VERIFY(group.canonical_to_original.size() == num_elem,
                "Missing canonical permutation for face-only point data!");
    auto AddFixedFacePointInput = [&](const std::string &name, Vector &data, int num_comp)
    {
      std::vector<CeedInt> offsets(num_elem * face_nq);
      for (std::size_t e = 0; e < num_elem; e++)
      {
        for (int q = 0; q < face_nq; q++)
        {
          offsets[e * face_nq + q] = static_cast<CeedInt>(e * num_comp * face_nq + q);
        }
      }
      CeedElemRestriction restr;
      PalaceCeedCall(
          ceed, CeedElemRestrictionCreate(ceed, static_cast<CeedInt>(num_elem), face_nq,
                                          num_comp, face_nq, data.Size(), CEED_MEM_HOST,
                                          CEED_COPY_VALUES, offsets.data(), &restr));
      CeedVector vec;
      ceed::InitCeedVector(data, ceed, &vec);
      inputs.push_back({name, vec, restr, nullptr, ceed::EvalMode::None});
      scratch.vectors.push_back(vec);
      scratch.restrictions.push_back(restr);
    };
    auto OriginalFaceQ = [&](std::size_t e, int canonical_q)
    {
      const auto &perm = group.canonical_to_original[e];
      MFEM_VERIFY(perm.size() == static_cast<std::size_t>(face_nq),
                  "Invalid canonical permutation for face-only point data!");
      const int original_q = perm[static_cast<std::size_t>(canonical_q)];
      MFEM_VERIFY(original_q >= 0 && original_q < face_nq,
                  "Invalid canonical face-only point permutation entry!");
      return original_q;
    };
    if (needs_face_geom && kind == KernelKind::AREA)
    {
      // AREA has no volume basis from which the reduction helper can obtain Q. It is
      // order-invariant, so retain its ordinary fixed face-basis pathway.
      const mfem::FiniteElement *face_mesh_fe =
          mesh_fespace.FEColl()->FiniteElementForGeometry(group.bdr_geom);
      if (!face_mesh_fe)
      {
        face_mesh_fe = mesh_fespace.FEColl()->TraceFiniteElementForGeometry(group.bdr_geom);
      }
      CeedBasis face_mesh_basis;
      ceed::InitCachedBasisFromRule(*face_mesh_fe, face_ir, mesh_fespace.GetVDim(), ceed,
                                    &face_mesh_basis);
      CeedElemRestriction face_mesh_restr = FiniteElementSpace::BuildCeedElemRestriction(
          mesh_fespace, ceed, group.bdr_geom, group.bdr_indices, /*is_interp*/ true);
      CeedVector mesh_nodes_vec;
      ceed::InitCeedVector(*mesh_fespace.GetMesh()->GetNodes(), ceed, &mesh_nodes_vec);
      inputs.push_back({"qw", nullptr, nullptr, face_mesh_basis, ceed::EvalMode::Weight});
      inputs.push_back(
          {"x_f", mesh_nodes_vec, face_mesh_restr, face_mesh_basis, ceed::EvalMode::Grad});
      mesh_node_fields.push_back("grad_x_f");
      scratch.vectors.push_back(mesh_nodes_vec);
      scratch.restrictions.push_back(face_mesh_restr);
      scratch.bases.push_back(face_mesh_basis);
    }
    else if (needs_face_geom)
    {
      if (!buffer_kind)
      {
        auto &qw = elem_attrs.emplace_back(num_elem * face_nq);
        for (std::size_t e = 0; e < num_elem; e++)
        {
          for (int q = 0; q < face_nq; q++)
          {
            qw[e * face_nq + q] = face_ir.IntPoint(OriginalFaceQ(e, q)).weight;
          }
        }
        AddFixedFacePointInput("qw", qw, 1);
      }
      const int face_jac_size = sdim * (dim - 1);
      auto &face_geom = elem_attrs.emplace_back(num_elem * face_jac_size * face_nq);
      face_geom = 0.0;
      MFEM_VERIFY(group.sampling_entries.empty() ||
                      group.sampling_entries.size() == num_elem,
                  "Invalid face sampling descriptor layout for boundary point group!");
      for (std::size_t e = 0; e < num_elem; e++)
      {
        const auto *entry =
            group.sampling_entries.empty() ? nullptr : group.sampling_entries[e];
        if (entry)
        {
          MFEM_VERIFY(entry->face_jacobians.size() ==
                          static_cast<std::size_t>(face_jac_size * face_nq),
                      "Face sampling plan has an invalid Jacobian descriptor!");
          for (int q = 0; q < face_nq; q++)
          {
            const int original_q = OriginalFaceQ(e, q);
            for (int c = 0; c < face_jac_size; c++)
            {
              face_geom[e * face_jac_size * face_nq + c * face_nq + q] =
                  entry->face_jacobians[c * face_nq + original_q];
            }
          }
          continue;
        }
        mfem::IsoparametricTransformation T;
        pmesh.GetBdrElementTransformation(group.bdr_indices[e], &T);
        for (int q = 0; q < face_nq; q++)
        {
          const auto &ip = face_ir.IntPoint(OriginalFaceQ(e, q));
          T.SetIntPoint(&ip);
          const mfem::DenseMatrix &J = T.Jacobian();
          for (int d = 0; d < J.Width(); d++)
          {
            for (int c = 0; c < J.Height(); c++)
            {
              face_geom[e * face_jac_size * face_nq + (c + sdim * d) * face_nq + q] =
                  J(c, d);
            }
          }
        }
      }
      AddFixedFacePointInput("grad_x_f", face_geom, face_jac_size);
    }
    auto AddVolGeomInputs = [&](const std::string &suffix, const std::vector<int> &indices,
                                mfem::Geometry::Type geom, const mfem::IntegrationRule &ir)
    {
      const int num_pts = ir.GetNPoints();
      CeedElemRestriction attr_restr = nullptr;
      CeedBasis attr_basis = nullptr;
      CeedVector attr_vec = nullptr;
      if (needs_elem_attr)
      {
        const auto &loc_attr = mesh.GetCeedAttributes();
        auto &elem_attr = elem_attrs.emplace_back(indices.size());
        for (std::size_t k = 0; k < indices.size(); k++)
        {
          elem_attr[k] = loc_attr.at(pmesh.GetAttribute(indices[k]));
        }
        PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(
                                 ceed, indices.size(), 1, 1, indices.size(),
                                 CEED_STRIDES_BACKEND, &attr_restr));
        ceed::InitConstantLineBasis(ceed, 1, num_pts, &attr_basis);
        ceed::InitCeedVector(elem_attr, ceed, &attr_vec);
        inputs.push_back(
            {"attr_" + suffix, attr_vec, attr_restr, attr_basis, ceed::EvalMode::Interp});
      }
      CeedElemRestriction mesh_restr = FiniteElementSpace::BuildCeedElemRestriction(
          mesh_fespace, ceed, geom, indices, /*is_interp*/ true);
      const mfem::FiniteElement *mesh_fe =
          mesh_fespace.FEColl()->FiniteElementForGeometry(geom);
      CeedBasis mesh_basis;
      ceed::InitCachedBasisFromRule(*mesh_fe, ir, mesh_fespace.GetVDim(), ceed,
                                    &mesh_basis);
      CeedVector mesh_nodes_vec;
      ceed::InitCeedVector(*mesh_fespace.GetMesh()->GetNodes(), ceed, &mesh_nodes_vec);
      inputs.push_back(
          {"x_" + suffix, mesh_nodes_vec, mesh_restr, mesh_basis, ceed::EvalMode::Grad});
      mesh_node_fields.push_back("grad_x_" + suffix);
      if (needs_elem_attr)
      {
        scratch.vectors.push_back(attr_vec);
        scratch.restrictions.push_back(attr_restr);
        scratch.bases.push_back(attr_basis);
      }
      scratch.vectors.push_back(mesh_nodes_vec);
      scratch.restrictions.push_back(mesh_restr);
      scratch.bases.push_back(mesh_basis);
    };
    // Physical-value variant: face-neighbor inputs and materialized traces already
    // live in physical space, so their volume Jacobian is a constant identity. Ghost
    // sides get their attributes from group.ghost_attr; local trace sides retain their
    // local attributes. Same input names/positions as AddVolGeomInputs
    // ("grad_x_<suffix>" via EVAL_NONE matches the EVAL_GRAD naming), so the kernels
    // are unchanged.
    auto AddVolGeomInputsPhysical =
        [&](const std::string &suffix, const std::vector<int> &indices,
            const mfem::IntegrationRule &ir, bool ghost_attributes)
    {
      const int num_pts = ir.GetNPoints();
      CeedElemRestriction attr_restr = nullptr;
      CeedBasis attr_basis = nullptr;
      CeedVector attr_vec = nullptr;
      if (needs_elem_attr)
      {
        const std::size_t num_attr =
            ghost_attributes ? group.ghost_attr.size() : indices.size();
        auto &elem_attr = elem_attrs.emplace_back(num_attr);
        const auto &loc_attr = mesh.GetCeedAttributes();
        for (std::size_t k = 0; k < num_attr; k++)
        {
          const int attr =
              ghost_attributes ? group.ghost_attr[k] : pmesh.GetAttribute(indices[k]);
          elem_attr[k] = loc_attr.at(attr);
        }
        PalaceCeedCall(ceed,
                       CeedElemRestrictionCreateStrided(ceed, num_attr, 1, 1, num_attr,
                                                        CEED_STRIDES_BACKEND, &attr_restr));
        ceed::InitConstantLineBasis(ceed, 1, num_pts, &attr_basis);
        ceed::InitCeedVector(elem_attr, ceed, &attr_vec);
        inputs.push_back(
            {"attr_" + suffix, attr_vec, attr_restr, attr_basis, ceed::EvalMode::Interp});
      }

      // Constant identity Jacobian (component-major [comp][pt]), passed directly to the
      // kernel's grad_x_<suffix> input (EVAL_NONE). Every element references the same
      // immutable 2x2 (2D line) or 3x3 (3D surface) data instead of storing a duplicate
      // at every lattice point of every trace-consumer group.
      const int geom_comp = dim * sdim;
      auto &ident = elem_attrs.emplace_back(geom_comp * num_pts);
      ident = 0.0;
      for (int d = 0; d < dim; d++)
      {
        const int c = d * (sdim + 1);
        for (int i = 0; i < num_pts; i++)
        {
          ident[c * num_pts + i] = 1.0;
        }
      }
      std::vector<CeedInt> ident_offsets(num_elem * num_pts);
      for (std::size_t e = 0; e < num_elem; e++)
      {
        for (int i = 0; i < num_pts; i++)
        {
          ident_offsets[e * num_pts + i] = i;
        }
      }
      CeedElemRestriction ident_restr;
      PalaceCeedCall(ceed,
                     CeedElemRestrictionCreate(
                         ceed, static_cast<CeedInt>(num_elem), num_pts, geom_comp, num_pts,
                         static_cast<CeedSize>(geom_comp) * num_pts, CEED_MEM_HOST,
                         CEED_COPY_VALUES, ident_offsets.data(), &ident_restr));
      CeedVector ident_vec;
      ceed::InitCeedVector(ident, ceed, &ident_vec);
      inputs.push_back(
          {"grad_x_" + suffix, ident_vec, ident_restr, nullptr, ceed::EvalMode::None});
      if (needs_elem_attr)
      {
        scratch.vectors.push_back(attr_vec);
        scratch.restrictions.push_back(attr_restr);
        scratch.bases.push_back(attr_basis);
      }
      scratch.vectors.push_back(ident_vec);
      scratch.restrictions.push_back(ident_restr);
    };
    if (trace_cache)
    {
      // Trace values have already received their ND/RT Piola map. Feed an identity
      // volume Jacobian to the legacy derived-output QFunctions so they consume those
      // physical values directly; face geometry remains the real boundary Jacobian.
      AddVolGeomInputsPhysical("1", group.vol_indices_a, *group.mapped_ir_a, group.ghost_a);
      if (has_b)
      {
        AddVolGeomInputsPhysical("2", group.vol_indices_b, *group.mapped_ir_b,
                                 group.ghost_b);
      }
    }
    else
    {
      if (group.ghost_a)
      {
        AddVolGeomInputsPhysical("1", group.vol_indices_a, *group.mapped_ir_a, true);
      }
      else if (!group.vol_indices_a.empty())
      {
        AddVolGeomInputs("1", group.vol_indices_a, group.vol_geom_a, *group.mapped_ir_a);
      }
      if (group.ghost_b)
      {
        AddVolGeomInputsPhysical("2", group.vol_indices_b, *group.mapped_ir_b, true);
      }
      else if (!group.vol_indices_b.empty())
      {
        AddVolGeomInputs("2", group.vol_indices_b, group.vol_geom_b, *group.mapped_ir_b);
      }
    }
    if (kind == KernelKind::SURFACE_FLUX || kind == KernelKind::FARFIELD ||
        kind == KernelKind::MODE_OVERLAP)
    {
      // Like grad_x_f above, coordinates must follow the canonical volume q order.
      // Store component-major per-element point data for the ordinary EVAL_NONE
      // restriction, rather than reintroducing a runtime mapped-point basis.
      auto &x_pts = elem_attrs.emplace_back(num_elem * sdim * face_nq);
      x_pts = 0.0;
      for (std::size_t e = 0; e < num_elem; e++)
      {
        mfem::IsoparametricTransformation T;
        pmesh.GetBdrElementTransformation(group.bdr_indices[e], &T);
        for (int q = 0; q < face_nq; q++)
        {
          const auto &ip = face_ir.IntPoint(OriginalFaceQ(e, q));
          mfem::Vector x(sdim);
          T.Transform(ip, x);
          for (int d = 0; d < sdim; d++)
          {
            x_pts[e * sdim * face_nq + d * face_nq + q] = x(d);
          }
        }
      }
      AddFixedFacePointInput("x", x_pts, sdim);
    }
    auto AddFieldInput = [&](const std::string &name, int source,
                             const mfem::ParFiniteElementSpace &fespace,
                             const std::vector<int> &indices, mfem::Geometry::Type geom,
                             const mfem::IntegrationRule &ir)
    {
      CeedElemRestriction restr;
      CeedBasis basis;
      CeedVector vec;
      ceed::InitRestriction(fespace, indices, false, /*is_interp*/ true, false, ceed,
                            &restr);
      const mfem::FiniteElement *fe = fespace.FEColl()->FiniteElementForGeometry(geom);
      MFEM_VERIFY(fe, "Unable to get field finite element for surface functional!");
      ceed::InitCachedBasisFromRule(*fe, ir, fespace.GetVDim(), ceed, &basis);
      ceed::InitCeedVector(GetFieldStaging(source, fespace), ceed, &vec);
      inputs.push_back({name, vec, restr, basis, ceed::EvalMode::Interp});
      field_sources.emplace_back(name, source);
      scratch.vectors.push_back(vec);
      scratch.restrictions.push_back(restr);
      scratch.bases.push_back(basis);
    };
    // Ghost (face neighbor) field input: the neighbor's physical field values at the
    // mapped points, imported via FaceNbrFieldExchange. The indexed restriction slices
    // the shared imported vector per element (base = ImportOffset) and transposes its
    // point-major layout ([pt][comp]) to the component-major layout the kernel reads
    // (offset base + sdim*pt, comp_stride 1). Re-pointed at the imported vector on each
    // apply via source index 4 (see fem::ApplyAddGroupOperators).
    auto AddFieldInputGhost =
        [&](const std::string &name, int slot, const mfem::IntegrationRule &ir)
    {
      const int nq = ir.GetNPoints();
      const int num_comp = face_nbr_exchange->ImportNumComp(slot);
      std::vector<CeedInt> offsets(num_elem * nq);
      for (std::size_t e = 0; e < num_elem; e++)
      {
        const int base = face_nbr_exchange->ImportOffset(group.req_idx[e], slot);
        for (int i = 0; i < nq; i++)
        {
          offsets[e * nq + i] = base + num_comp * i;
        }
      }
      CeedElemRestriction restr;
      PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                               ceed, static_cast<CeedInt>(num_elem), nq, num_comp, 1,
                               static_cast<CeedSize>(face_nbr_exchange->ImportSize()),
                               CEED_MEM_HOST, CEED_COPY_VALUES, offsets.data(), &restr));
      CeedVector vec;
      ceed::InitCeedVector(face_nbr_exchange->Imported(), ceed, &vec);
      inputs.push_back({name, vec, restr, nullptr, ceed::EvalMode::None});
      field_sources.emplace_back(name, 4);  // 4 -> imported (see ApplyAddGroupOperators)
      scratch.vectors.push_back(vec);
      scratch.restrictions.push_back(restr);
    };
    // Trace storage is component-major over the complete side lattice.  The input
    // restriction deliberately uses canonical q (not the ParaView original-q route);
    // the output restriction below remains responsible for public VTU ordering.
    auto AddTraceFieldInput = [&](const std::string &name, int source,
                                  const mfem::ParFiniteElementSpace &trace_fespace)
    {
      MFEM_VERIFY(trace_cache && sampling_plan,
                  "Boundary physical trace input requires a sampling plan and cache!");
      MFEM_VERIFY(group.trace_sides.size() == num_elem && !group.trace_sides.empty(),
                  "Missing side identity for boundary physical trace input!");
      const int side = group.trace_sides.front();
      for (const int group_side : group.trace_sides)
      {
        MFEM_VERIFY(group_side == side,
                    "Physical trace groups must not mix side-A and side-B routes!");
      }
      const int num_comp = trace_cache->NumComponents(trace_fespace);
      const int trace_points = trace_cache->NumPoints();
      std::vector<CeedInt> offsets(num_elem * face_nq);
      for (std::size_t e = 0; e < num_elem; e++)
      {
        const auto *entry = group.sampling_entries[e];
        MFEM_VERIFY(entry, "Physical trace group is missing its sampling entry!");
        const int base = sampling_plan->BufferBases()[entry->bdr_elem];
        MFEM_VERIFY(base >= 0, "Invalid physical trace point base!");
        for (int q = 0; q < face_nq; q++)
        {
          offsets[e * face_nq + q] = base + q;
        }
      }
      CeedElemRestriction restr;
      PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                               ceed, static_cast<CeedInt>(num_elem), face_nq, num_comp,
                               trace_points, static_cast<CeedSize>(trace_points) * num_comp,
                               CEED_MEM_HOST, CEED_COPY_VALUES, offsets.data(), &restr));
      CeedVector vec;
      // Unlike an FE source vector, this EVAL_NONE input has the full trace-buffer
      // length. Create an unbound vector of that exact length; ApplyAddGroupOperators
      // attaches the device-resident cache allocation on its first use.
      PalaceCeedCall(ceed, CeedVectorCreate(
                               ceed, static_cast<CeedSize>(trace_points) * num_comp, &vec));
      inputs.push_back({name, vec, restr, nullptr, ceed::EvalMode::None});
      field_sources.emplace_back(name, source);
      scratch.vectors.push_back(vec);
      scratch.restrictions.push_back(restr);
    };
    if (trace_cache)
    {
      MFEM_VERIFY(buffer_kind,
                  "Boundary physical traces are only valid for point-field evaluators!");
      const int side = group.trace_sides.front();
      if (kind == KernelKind::BDR_POYNTING)
      {
        AddTraceFieldInput("u_e_1", side, *nd_fespace);
        AddTraceFieldInput("u_b_1", 2 + side, *rt_fespace);
      }
      else
      {
        AddTraceFieldInput("u_1", side, *(rt_fespace ? rt_fespace : nd_fespace));
      }
    }
    else if (kind == KernelKind::BDR_POYNTING)
    {
      auto AddPoyntingSide = [&](const std::string &suffix, const std::vector<int> &indices,
                                 mfem::Geometry::Type geom, const mfem::IntegrationRule &ir,
                                 bool ghost)
      {
        const std::string e_name = "u_e_" + suffix;
        const std::string b_name = "u_b_" + suffix;
        if (ghost)
        {
          AddFieldInputGhost(e_name, 0, ir);
          AddFieldInputGhost(b_name, 1, ir);
        }
        else
        {
          AddFieldInput(e_name, 0, *nd_fespace, indices, geom, ir);
          AddFieldInput(b_name, 1, *rt_fespace, indices, geom, ir);
        }
      };
      AddPoyntingSide("1", group.vol_indices_a, group.vol_geom_a, *group.mapped_ir_a,
                      group.ghost_a);
      if (has_b)
      {
        AddPoyntingSide("2", group.vol_indices_b, group.vol_geom_b, *group.mapped_ir_b,
                        group.ghost_b);
      }
    }
    else if (kind == KernelKind::HCURL_NORM2 || kind == KernelKind::INTERFACE_EPR ||
             kind == KernelKind::CONDUCTOR_LOSS || kind == KernelKind::MODE_OVERLAP ||
             buffer_kind)
    {
      const auto &field_fespace = rt_fespace ? *rt_fespace : *nd_fespace;
      if (group.ghost_a)
      {
        AddFieldInputGhost("u_1", 0, *group.mapped_ir_a);
      }
      else
      {
        AddFieldInput("u_1", 0, field_fespace, group.vol_indices_a, group.vol_geom_a,
                      *group.mapped_ir_a);
      }
      if (has_b)
      {
        if (group.ghost_b)
        {
          AddFieldInputGhost("u_2", 0, *group.mapped_ir_b);
        }
        else
        {
          AddFieldInput("u_2", 0, field_fespace, group.vol_indices_b, group.vol_geom_b,
                        *group.mapped_ir_b);
        }
      }
    }
    else if (kind == KernelKind::FARFIELD)
    {
      // Far-field groups are one-sided (the traced side of an interior surface): side 1
      // is either local or a face neighbor element.
      const mfem::IntegrationRule &ir = *group.mapped_ir_a;
      for (int source = 0; source < 4; source++)
      {
        const std::string name = "u_" + std::to_string(source + 1);
        if (group.ghost_a)
        {
          AddFieldInputGhost(name, source, ir);
        }
        else
        {
          AddFieldInput(name, source, (source < 2) ? *nd_fespace : *rt_fespace,
                        group.vol_indices_a, group.vol_geom_a, ir);
        }
      }
    }
    else if (kind == KernelKind::SURFACE_FLUX)
    {
      int count = 0;
      auto AddSide = [&](const std::vector<int> &indices, mfem::Geometry::Type geom,
                         const mfem::IntegrationRule &ir, bool ghost)
      {
        if (flux_type == SurfaceFlux::ELECTRIC || flux_type == SurfaceFlux::POWER)
        {
          const std::string nm = "u_" + std::to_string(++count);
          if (ghost)
          {
            AddFieldInputGhost(nm, 0, ir);
          }
          else
          {
            AddFieldInput(nm, 0, *nd_fespace, indices, geom, ir);
          }
        }
        if (flux_type == SurfaceFlux::MAGNETIC || flux_type == SurfaceFlux::POWER)
        {
          const std::string nm = "u_" + std::to_string(++count);
          if (ghost)
          {
            AddFieldInputGhost(nm, 1, ir);
          }
          else
          {
            AddFieldInput(nm, 1, *rt_fespace, indices, geom, ir);
          }
        }
      };
      AddSide(group.vol_indices_a, group.vol_geom_a, *group.mapped_ir_a, group.ghost_a);
      if (has_b)
      {
        AddSide(group.vol_indices_b, group.vol_geom_b, *group.mapped_ir_b, group.ghost_b);
      }
    }

    // Output restriction: boundary visualization fields scatter component-major lanes
    // over all lattice points. Ordinary functionals retain one slot per marked boundary
    // element for attribute binning, except far fields, whose duplicate offsets reduce
    // elements directly into one compact component vector.
    CeedElemRestriction out_restr;
    if (buffer_kind)
    {
      const int nq = face_ir.GetNPoints();
      const int nc = buffer_num_comp;
      const int component_stride = buffer_size / nc;
      MFEM_VERIFY(group.canonical_to_original.size() == num_elem,
                  "Missing canonical output permutation for boundary point group!");
      std::vector<CeedInt> offsets(num_elem * nq);
      for (std::size_t e = 0; e < num_elem; e++)
      {
        const auto &perm = group.canonical_to_original[e];
        MFEM_VERIFY(perm.size() == static_cast<std::size_t>(nq),
                    "Invalid canonical output permutation size!");
        for (int j = 0; j < nq; j++)
        {
          const int original_q = perm[static_cast<std::size_t>(j)];
          MFEM_VERIFY(original_q >= 0 && original_q < nq,
                      "Invalid canonical output permutation entry!");
          // Materialized physical traces retain canonical q order. Public point fields
          // instead scatter canonical QFunction tuples into the legacy boundary-rule
          // order. Both routes stay in ordinary device-side EVAL_NONE restrictions.
          offsets[e * nq + j] = group.out_slots[e] + (trace_side >= 0 ? j : original_q);
        }
      }
      // Keep the output as an EVAL_NONE restriction so fixed-rule point routing and
      // scatter into the visualization buffer stay on the device.
      PalaceCeedCall(ceed, CeedElemRestrictionCreate(ceed, static_cast<CeedInt>(num_elem),
                                                     nq, nc, component_stride,
                                                     static_cast<CeedSize>(buffer_size),
                                                     CEED_MEM_HOST, CEED_COPY_VALUES,
                                                     offsets.data(), &out_restr));
    }
    else
    {
      std::vector<int> reduced_out_slots;
      const int *out_slots = group.out_slots.data();
      const bool reduce_farfield = (kind == KernelKind::FARFIELD);
      if (reduce_farfield)
      {
        reduced_out_slots.assign(num_elem, 0);
        out_slots = reduced_out_slots.data();
      }
      PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                               ceed, static_cast<CeedInt>(num_elem), 1, num_out,
                               reduce_farfield ? 1 : num_marked, local_out.Size(),
                               CEED_MEM_HOST, CEED_COPY_VALUES, out_slots, &out_restr));
    }
    scratch.restrictions.push_back(out_restr);

    // Select the QFunction and finalize the (group dependent) context.
    int bdr_attr = 0;
    if (kind == KernelKind::MODE_OVERLAP)
    {
      MFEM_VERIFY(!group.bdr_indices.empty(),
                  "Empty boundary group for mode-overlap functional!");
      bdr_attr = pmesh.GetBdrAttribute(group.bdr_indices.front());
    }
    std::vector<CeedIntScalar> ctx;
    ceed::CeedQFunctionInfo info;
    ConfigureGroupQFunction(is_2d, has_b, group.side_scale, group.normal_scale, bdr_attr,
                            base_ctx, ctx, info);

    // Assemble the operator.
    CeedOperator op;
    CeedQFunctionContext op_ctx = nullptr;
    // Retain the context for runtime updates of the far-field batches or of a
    // frequency-dependent material table (UpdateMaterialTable).
    const bool retain_ctx = (kind == KernelKind::FARFIELD) || material_ctx_offset >= 0;
    if (buffer_kind)
    {
      ceed::AssembleCeedPointEvaluator(info, ctx.data(), ctx.size() * sizeof(CeedIntScalar),
                                       ceed, inputs, buffer_num_comp, out_restr, &op,
                                       retain_ctx ? &op_ctx : nullptr);
    }
    else
    {
      ceed::AssembleCeedSurfaceFunctional(
          info, ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed, inputs, num_out,
          out_restr, &op, retain_ctx ? &op_ctx : nullptr);
    }
    groups.push_back({ceed, op, std::move(field_sources), op_ctx});
    if (!mesh_node_fields.empty())
    {
      groups.back().mesh_nodes = pmesh.GetNodes();
      groups.back().mesh_node_fields = std::move(mesh_node_fields);
    }
    fem::CacheGroupOperatorFieldVectors(groups.back());
    if (trace_cache)
    {
      // Trace EVAL_NONE vectors were created unbound at their final cache size. Avoid
      // taking a nonexistent construction array before the first cache attachment.
      groups.back().field_vectors_detached = true;
    }
  }
}

void SurfaceFunctional::ApplyAdd(const std::array<const Vector *, 4> &srcs) const
{
  if (face_nbr_exchange)
  {
    face_nbr_exchange->Exchange(srcs);
    fem::ApplyAddGroupOperators(groups, srcs, local_out, &face_nbr_exchange->Imported());
  }
  else
  {
    fem::ApplyAddGroupOperators(groups, srcs, local_out);
  }
}

double SurfaceFunctional::EvalLocal(const std::array<const Vector *, 4> &srcs) const
{
  MFEM_VERIFY(valid, "Eval called on an invalid (unassembled) SurfaceFunctional!");
  // A process holding the face neighbor exchange must still apply (the exchange is
  // collective: it may need to export its local field for a neighbor's ghost request
  // even with no local marked elements). ApplyAdd is a no-op on the empty group set.
  if (local_out.Size() == 0 && !face_nbr_exchange)
  {
    return 0.0;
  }
  if (local_out.Size() > 0)
  {
    local_out = 0.0;
  }
  ApplyAdd(srcs);
  return (local_out.Size() > 0) ? linalg::LocalSum(local_out) : 0.0;
}

void SurfaceFunctional::BinLocalOutByAttribute(const mfem::Array<int> &attr_to_bin,
                                               int num_bins, std::vector<double> &bins,
                                               double scale) const
{
  if (local_out.Size() == 0)
  {
    return;
  }
  MFEM_VERIFY(local_out_attrs.size() == static_cast<std::size_t>(local_out.Size()),
              "SurfaceFunctional attribute bins require one output slot per element!");
  const double *vals = local_out.HostRead();
  for (int i = 0; i < local_out.Size(); i++)
  {
    const int attr = local_out_attrs[i];
    const int bin = (attr > 0 && attr <= attr_to_bin.Size()) ? attr_to_bin[attr - 1] : -1;
    if (bin >= 0)
    {
      MFEM_VERIFY(bin < num_bins, "SurfaceFunctional attribute bin out of range!");
      bins[bin] += scale * vals[i];
    }
  }
}

double SurfaceFunctional::Eval(const Vector *u) const
{
  MFEM_VERIFY(kind == KernelKind::AREA || u,
              "SurfaceFunctional::Eval requires a field vector for functionals with "
              "field inputs!");
  MFEM_VERIFY(!HasFrequencyDependentMaterialTable(),
              "SurfaceFunctional::Eval of a frequency-dependent material requires the "
              "frequency of the fields!");
  double dot = EvalLocal({u, nullptr});
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

double SurfaceFunctional::Eval(const GridFunction &u, double omega) const
{
  MFEM_VERIFY(valid, "Eval called on an invalid (unassembled) SurfaceFunctional!");
  MFEM_VERIFY(kind == KernelKind::HCURL_NORM2 || kind == KernelKind::INTERFACE_EPR ||
                  kind == KernelKind::CONDUCTOR_LOSS,
              "SurfaceFunctional::Eval with a grid function is only valid for functionals "
              "quadratic in a single field!");
  UpdateMaterialTable(omega);
  double dot = 0.0;
  if (local_out.Size() > 0 || face_nbr_exchange)
  {
    if (local_out.Size() > 0)
    {
      local_out = 0.0;
    }
    ApplyAdd({&u.Real(), nullptr});
    if (u.HasImag())
    {
      ApplyAdd({&u.Imag(), nullptr});
    }
    if (local_out.Size() > 0)
    {
      dot = linalg::LocalSum(local_out);
    }
  }
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

std::complex<double> SurfaceFunctional::EvalModeOverlap(const GridFunction &E) const
{
  MFEM_VERIFY(kind == KernelKind::MODE_OVERLAP,
              "SurfaceFunctional::EvalModeOverlap is only valid for mode-overlap "
              "functionals!");
  std::complex<double> dot(EvalLocal({&E.Real(), nullptr}), 0.0);
  if (E.HasImag())
  {
    dot.imag(EvalLocal({&E.Imag(), nullptr}));
  }
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

std::vector<std::complex<double>> SurfaceFunctional::EvalModeOverlapByAttribute(
    const GridFunction &E, const mfem::Array<int> &attr_to_bin, int num_bins) const
{
  MFEM_VERIFY(kind == KernelKind::MODE_OVERLAP,
              "SurfaceFunctional::EvalModeOverlapByAttribute is only valid for "
              "mode-overlap functionals!");
  MFEM_VERIFY(num_bins >= 0, "Invalid number of output bins!");
  auto AccumulateBins = [&](const Vector &u, std::vector<double> &bins)
  {
    if (local_out.Size() > 0)
    {
      local_out = 0.0;
    }
    // Keep the apply collective even on ranks with no local marked elements, matching
    // the per-port EvalModeOverlap path and the binned power evaluator.
    ApplyAdd({&u, nullptr});
    BinLocalOutByAttribute(attr_to_bin, num_bins, bins, 1.0);
  };

  std::vector<double> real(num_bins, 0.0), imag(num_bins, 0.0);
  AccumulateBins(E.Real(), real);
  if (E.HasImag())
  {
    AccumulateBins(E.Imag(), imag);
  }

  std::vector<double> packed(2 * num_bins, 0.0);
  for (int i = 0; i < num_bins; i++)
  {
    packed[2 * i + 0] = real[i];
    packed[2 * i + 1] = imag[i];
  }
  Mpi::GlobalSum(static_cast<int>(packed.size()), packed.data(), comm);

  std::vector<std::complex<double>> result(num_bins);
  for (int i = 0; i < num_bins; i++)
  {
    result[i] = {packed[2 * i + 0], packed[2 * i + 1]};
  }
  return result;
}

void SurfaceFunctional::WarmUpBufferOperators() const
{
  auto DestroyStaging = [this]()
  {
    for (auto &staging : field_staging)
    {
      staging.Destroy();
      MFEM_ASSERT(staging.Capacity() == 0,
                  "Surface functional staging allocation was not released!");
    }
  };
  if (!valid || !IsBufferKind(kind))
  {
    DestroyStaging();
    return;
  }
  if (trace_cache)
  {
    // Consumer operators borrow only the cache vectors at evaluation time. Do not
    // materialize fake sources during setup; detach the construction staging vectors
    // exactly as the normal warm-up path does.
    fem::DetachGroupOperatorFieldVectors(groups);
    DestroyStaging();
    return;
  }
  // Do not return early on ranks with no local groups. Face-neighbor exchange is
  // collective and another rank may have a marked interface face even when this rank has
  // no output entries.
  // Force libCEED/CUDA lazy initialization for boundary point-field operators while the
  // output backend is being configured instead of during the first VTU payload write.
  // This does not remove any output fields or payload bytes; secondary timers track the
  // shifted setup cost in the full application run. A rank with no local output groups
  // may still need to export values requested by a neighbor, so prepare the exact source
  // lengths independently of local group construction.
  auto PrepareStaging = [this](int source, const mfem::ParFiniteElementSpace *fespace)
  {
    MFEM_VERIFY(fespace, "Missing finite element space for point-field warm-up source!");
    auto &staging = field_staging[source];
    if (staging.Size() == 0)
    {
      staging.SetSize(fespace->GetVSize());
      staging.UseDevice(true);
      staging = 0.0;
    }
    MFEM_VERIFY(staging.Size() == fespace->GetVSize(),
                "Point-field warm-up source has a mismatched staging length!");
  };
  if (kind == KernelKind::BDR_POYNTING)
  {
    PrepareStaging(0, nd_fespace);
    PrepareStaging(1, rt_fespace);
  }
  else
  {
    PrepareStaging(0, rt_fespace ? rt_fespace : nd_fespace);
  }
  Vector buffer(buffer_size);
  buffer.UseDevice(true);
  buffer = 0.0;
  const std::array<const Vector *, 4> sources = {&field_staging[0], &field_staging[1],
                                                 &field_staging[2], &field_staging[3]};
  if (face_nbr_exchange)
  {
    face_nbr_exchange->Exchange(sources);
    fem::ApplyAddGroupOperators(groups, sources, buffer, &face_nbr_exchange->Imported());
  }
  else
  {
    fem::ApplyAddGroupOperators(groups, sources, buffer);
  }
  // Normal evaluations re-point the cached passive vectors to caller-owned field data.
  // Detach every operator which borrowed the warm-up vectors before releasing them.
  if (face_nbr_exchange)
  {
    face_nbr_exchange->DetachFieldVectors();
  }
  fem::DetachGroupOperatorFieldVectors(groups);
  DestroyStaging();
}

std::complex<double> SurfaceFunctional::EvalFlux(const GridFunction *E,
                                                 const GridFunction *B, double omega) const
{
  MFEM_VERIFY(kind == KernelKind::SURFACE_FLUX,
              "SurfaceFunctional::EvalFlux is only valid for surface flux functionals!");
  MFEM_VERIFY(
      (E || (flux_type != SurfaceFlux::ELECTRIC && flux_type != SurfaceFlux::POWER)) &&
          (B || (flux_type != SurfaceFlux::MAGNETIC && flux_type != SurfaceFlux::POWER)),
      "Missing E or B field grid function for surface flux evaluation!");
  UpdateMaterialTable(omega);

  // For complex-valued fields, output the separate real and imaginary parts for the
  // time-harmonic quantity. For power flux (Poynting vector), output only the
  // stationary real part and not the part which has double the frequency (the real and
  // imaginary part contributions add).
  const bool has_imag = E ? E->HasImag() : B->HasImag();
  std::complex<double> dot(EvalLocal({E ? &E->Real() : nullptr, B ? &B->Real() : nullptr}),
                           0.0);
  if (has_imag)
  {
    const double doti = EvalLocal({E ? &E->Imag() : nullptr, B ? &B->Imag() : nullptr});
    if (flux_type == SurfaceFlux::POWER)
    {
      dot += doti;
    }
    else
    {
      dot.imag(doti);
    }
  }
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

void SurfaceFunctional::EvalBufferTrace(const std::array<const Vector *, 4> &traces,
                                        double omega, Vector &buffer, bool zero) const
{
  MFEM_VERIFY(valid && IsBufferKind(kind) && trace_cache,
              "EvalBufferTrace requires a traced boundary point evaluator!");
  MFEM_ASSERT(buffer.Size() == buffer_size, "Invalid buffer size for EvalBufferTrace!");
  UpdateMaterialTable(omega);
  if (zero)
  {
    buffer = 0.0;
  }
  // Trace materialization owns all ghost exchange.  These EVAL_NONE consumers must
  // never initiate a second exchange or interpret its point-major payload as storage.
  fem::ApplyAddGroupOperators(groups, traces, buffer);
}

void SurfaceFunctional::EvalBuffer(const Vector &u, double omega, Vector &buffer) const
{
  MFEM_VERIFY(
      valid && IsBufferKind(kind) && kind != KernelKind::BDR_POYNTING,
      "EvalBuffer requires a valid single-field boundary visualization functional!");
  MFEM_ASSERT(buffer.Size() == buffer_size, "Invalid buffer size for EvalBuffer!");
  UpdateMaterialTable(omega);
  buffer = 0.0;
  if (face_nbr_exchange)
  {
    face_nbr_exchange->Exchange({&u});
    fem::ApplyAddGroupOperators(groups, {&u}, buffer, &face_nbr_exchange->Imported());
  }
  else
  {
    fem::ApplyAddGroupOperators(groups, {&u}, buffer);
  }
}

void SurfaceFunctional::EvalBuffer(const GridFunction &u, double omega,
                                   Vector &buffer) const
{
  MFEM_VERIFY(
      valid && IsBufferKind(kind) && kind != KernelKind::BDR_POYNTING,
      "EvalBuffer requires a valid single-field boundary visualization functional!");
  MFEM_ASSERT(buffer.Size() == buffer_size, "Invalid buffer size for EvalBuffer!");
  UpdateMaterialTable(omega);
  buffer = 0.0;
  auto Apply = [&](const Vector &v)
  {
    if (face_nbr_exchange)
    {
      face_nbr_exchange->Exchange({&v});
      fem::ApplyAddGroupOperators(groups, {&v}, buffer, &face_nbr_exchange->Imported());
    }
    else
    {
      fem::ApplyAddGroupOperators(groups, {&v}, buffer);
    }
  };
  Apply(u.Real());
  if (u.HasImag())
  {
    Apply(u.Imag());
  }
}

void SurfaceFunctional::EvalBuffer(const GridFunction &E, const GridFunction &B,
                                   Vector &buffer) const
{
  MFEM_VERIFY(valid && kind == KernelKind::BDR_POYNTING,
              "EvalBuffer requires a valid boundary Poynting visualization functional!");
  MFEM_VERIFY(E.HasImag() == B.HasImag(),
              "Mismatch between real- and complex-valued E and B fields in boundary "
              "Poynting visualization!");
  MFEM_ASSERT(buffer.Size() == buffer_size, "Invalid buffer size for EvalBuffer!");
  buffer = 0.0;
  auto Apply = [&](const Vector &e, const Vector &b)
  {
    if (face_nbr_exchange)
    {
      face_nbr_exchange->Exchange({&e, &b});
      fem::ApplyAddGroupOperators(groups, {&e, &b}, buffer, &face_nbr_exchange->Imported());
    }
    else
    {
      fem::ApplyAddGroupOperators(groups, {&e, &b}, buffer);
    }
  };
  Apply(E.Real(), B.Real());
  if (E.HasImag())
  {
    Apply(E.Imag(), B.Imag());
  }
}

std::vector<std::array<std::complex<double>, 3>>
SurfaceFunctional::EvalFarField(const GridFunction &E, const GridFunction &B,
                                std::complex<double> omega)
{
  MFEM_VERIFY(kind == KernelKind::FARFIELD && E.HasImag() && B.HasImag(),
              "SurfaceFunctional::EvalFarField requires a far-field functional and "
              "complex-valued fields!");
  MFEM_VERIFY(valid, "EvalFarField called on an invalid (unassembled) SurfaceFunctional!");

  // Frequency and directions enter only the retained QFunction contexts. Reuse the
  // assembled bases, restrictions, and geometry inputs while processing bounded
  // direction batches. FARFIELD context layout is [0] normal sign, [1..2] omega,
  // [3] batch size, [4] B Piola map, [5..7] Floquet wave vector k_F, [8..] batch
  // directions, then material data.
  const int N = static_cast<int>(farfield_dirs.size());
  MFEM_VERIFY(farfield_batch_size > 0 && local_out.Size() == 6 * farfield_batch_size,
              "Invalid far-field batch output layout!");
  // The wave speed of a frequency-dependent exterior medium is that at Re{ω}.
  UpdateMaterialTable(omega.real());
  const auto k_F = mat_op->GetFloquetWaveVector(omega.real());
  std::vector<double> integrals(6 * N, 0.0);
  const std::array<const Vector *, 4> srcs = {&E.Real(), &E.Imag(), &B.Real(), &B.Imag()};
  if (face_nbr_exchange)
  {
    // Collective: import the face neighbor fields once, they do not change across the
    // direction batches.
    face_nbr_exchange->Exchange(srcs);
  }
  for (int first = 0; first < N; first += farfield_batch_size)
  {
    const int batch_count = std::min(farfield_batch_size, N - first);
    for (auto &group : groups)
    {
      if (!group.ctx)
      {
        continue;
      }
      CeedIntScalar *data;
      PalaceCeedCall(group.ceed,
                     CeedQFunctionContextGetData(group.ctx, CEED_MEM_HOST, &data));
      data[1].second = omega.real();
      data[2].second = omega.imag();
      for (int c = 0; c < 3; c++)
      {
        data[5 + c].second = k_F[c];
      }
      for (int d = 0; d < farfield_batch_size; d++)
      {
        for (int c = 0; c < 3; c++)
        {
          data[8 + 3 * d + c].second =
              (d < batch_count) ? farfield_dirs[first + d][c] : 0.0;
        }
      }
      PalaceCeedCall(group.ceed, CeedQFunctionContextRestoreData(group.ctx, &data));
    }

    local_out = 0.0;
    fem::ApplyAddGroupOperators(groups, srcs, local_out,
                                face_nbr_exchange ? &face_nbr_exchange->Imported()
                                                  : nullptr);
    const double *batch_data = local_out.HostRead();
    std::copy_n(batch_data, 6 * batch_count, integrals.data() + 6 * first);
  }
  farfield_omega = omega;
  Mpi::GlobalSum(6 * N, integrals.data(), comm);

  std::vector<std::array<std::complex<double>, 3>> result(N);
  for (int d = 0; d < N; d++)
  {
    const auto &r = farfield_dirs[d];
    const double *Ir = integrals.data() + 6 * d, *Ii = integrals.data() + 6 * d + 3;
    const double cr[3] = {r[1] * Ir[2] - r[2] * Ir[1], r[2] * Ir[0] - r[0] * Ir[2],
                          r[0] * Ir[1] - r[1] * Ir[0]};
    const double ci[3] = {r[1] * Ii[2] - r[2] * Ii[1], r[2] * Ii[0] - r[0] * Ii[2],
                          r[0] * Ii[1] - r[1] * Ii[0]};
    for (int c = 0; c < 3; c++)
    {
      result[d][c] = {cr[c], ci[c]};
    }
  }
  return result;
}

std::complex<double> SurfaceFunctional::EvalComplexPower(const GridFunction &E,
                                                         const GridFunction &B) const
{
  MFEM_VERIFY(kind == KernelKind::SURFACE_FLUX && flux_type == SurfaceFlux::POWER &&
                  flux_two_sided,
              "SurfaceFunctional::EvalComplexPower is only valid for two-sided POWER "
              "flux functionals!");
  MFEM_VERIFY(E.HasImag() == B.HasImag(),
              "Mismatch between real- and complex-valued E and B fields in port power "
              "calculation!");

  // Following LumpedPortData::GetPower: P = ∫ (E x H*) ⋅ n dS =
  // -∫ E ⋅ (n x H*) dS, with H = μ⁻¹ B and n the normal oriented into element 1
  // (contributions from both sides of an interior boundary add). With
  // S(e, b) = ∫ (e x μ⁻¹ b) ⋅ n dS (the two-sided POWER flux functional),
  //   Re{P} = S(E_re, B_re) + S(E_im, B_im)
  //   Im{P} = S(E_im, B_re) - S(E_re, B_im) .
  const bool has_imag = E.HasImag();
  std::complex<double> dot(EvalLocal({&E.Real(), &B.Real()}), 0.0);
  if (has_imag)
  {
    dot += EvalLocal({&E.Imag(), &B.Imag()});
    dot.imag(EvalLocal({&E.Imag(), &B.Real()}) - EvalLocal({&E.Real(), &B.Imag()}));
  }
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

std::vector<std::complex<double>>
SurfaceFunctional::EvalComplexPowerByAttribute(const GridFunction &E, const GridFunction &B,
                                               const mfem::Array<int> &attr_to_bin,
                                               int num_bins) const
{
  MFEM_VERIFY(kind == KernelKind::SURFACE_FLUX && flux_type == SurfaceFlux::POWER &&
                  flux_two_sided,
              "SurfaceFunctional::EvalComplexPowerByAttribute is only valid for "
              "two-sided POWER flux functionals!");
  MFEM_VERIFY(E.HasImag() == B.HasImag(),
              "Mismatch between real- and complex-valued E and B fields in batched "
              "port power calculation!");
  MFEM_VERIFY(num_bins >= 0, "Invalid number of output bins!");

  auto AccumulateBins = [&](const std::array<const Vector *, 4> &srcs,
                            std::vector<double> &bins, double scale)
  {
    if (local_out.Size() > 0)
    {
      local_out = 0.0;
    }
    // Keep the apply collective even on ranks with no local marked elements, since a
    // face-neighbor exchange may need this rank to export field data for another rank's
    // processor-boundary side.
    ApplyAdd(srcs);
    BinLocalOutByAttribute(attr_to_bin, num_bins, bins, scale);
  };

  std::vector<double> real(num_bins, 0.0), imag(num_bins, 0.0);
  AccumulateBins({&E.Real(), &B.Real()}, real, 1.0);
  if (E.HasImag())
  {
    AccumulateBins({&E.Imag(), &B.Imag()}, real, 1.0);
    AccumulateBins({&E.Imag(), &B.Real()}, imag, 1.0);
    AccumulateBins({&E.Real(), &B.Imag()}, imag, -1.0);
  }

  std::vector<double> packed(2 * num_bins, 0.0);
  for (int i = 0; i < num_bins; i++)
  {
    packed[2 * i + 0] = real[i];
    packed[2 * i + 1] = imag[i];
  }
  Mpi::GlobalSum(static_cast<int>(packed.size()), packed.data(), comm);

  std::vector<std::complex<double>> result(num_bins);
  for (int i = 0; i < num_bins; i++)
  {
    result[i] = {packed[2 * i + 0], packed[2 * i + 1]};
  }
  return result;
}

}  // namespace palace
