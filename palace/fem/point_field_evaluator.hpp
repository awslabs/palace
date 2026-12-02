// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_POINT_FIELD_EVALUATOR_HPP
#define PALACE_FEM_POINT_FIELD_EVALUATOR_HPP

#include <memory>
#include <vector>
#include <mfem.hpp>
#include "linalg/vector.hpp"
#include "utils/labels.hpp"
#include "utils/precision.hpp"

namespace palace
{

class BoundaryDerivedFieldBundle;
class BoundaryPhysicalTraceCache;
class DomainPointFieldEvaluator;
class FaceSamplingPlan;
class GridFunction;
class MaterialOperator;
class Mesh;
class SurfaceFunctional;

// Non-reducing libCEED evaluator for visualization point fields. Unlike reduction
// functionals, this produces one value per local visualization point and is intended to
// feed ParaView point data. Domain direct-VTU buffers are point-major; boundary buffers
// use the existing component-major writer path. The mesh entity location selects domain
// elements or boundary elements; the operation remains pointwise, not an MPI-reduced
// functional.
class PointFieldEvaluator
{
public:
  using Kind = PointFieldKind;

private:
  MeshEntityType location;
  Kind kind;
  bool valid = false;
  std::unique_ptr<DomainPointFieldEvaluator> domain_eval;
  std::unique_ptr<SurfaceFunctional> boundary_eval;
  std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache;
  // Optional 3D E/B fused boundary bundle. It exposes one packed field slice per
  // callback and replaces independent trace-consumer applies for its supported kinds.
  std::shared_ptr<BoundaryDerivedFieldBundle> derived_bundle;
  const mfem::ParFiniteElementSpace *trace_fespace_a = nullptr;
  const mfem::ParFiniteElementSpace *trace_fespace_b = nullptr;

public:
  // Domain pointwise evaluator for U_e, U_m, or S at VTU visualization points. The
  // target space is retained only to preserve the existing GridFunction export path.
  PointFieldEvaluator(Kind kind, const Mesh &mesh, const MaterialOperator &mat_op,
                      const mfem::ParFiniteElementSpace *nd_fespace,
                      const mfem::ParFiniteElementSpace *rt_fespace,
                      const mfem::ParFiniteElementSpace &target_fespace, real_t scaling,
                      bool build_gridfunction = true, bool build_buffer = true);

  // Boundary field evaluator for E or B at boundary VTU visualization points.
  PointFieldEvaluator(Kind kind, const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker,
                      const mfem::ParFiniteElementSpace &fespace, int lod,
                      std::shared_ptr<const FaceSamplingPlan> sampling_plan = nullptr,
                      std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache = nullptr,
                      std::shared_ptr<BoundaryDerivedFieldBundle> derived_bundle = nullptr);

  // Boundary material-dependent evaluator for Q_s, J_s, U_e, or U_m. For Q_s,
  // imag_permittivity evaluates Im{ε} E ⋅ n instead of Re{ε} E ⋅ n (never served by the
  // fused bundle, which handles the complex permittivity itself).
  PointFieldEvaluator(Kind kind, const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker,
                      const mfem::ParFiniteElementSpace &fespace,
                      const MaterialOperator &mat_op, int lod, real_t scaling,
                      std::shared_ptr<const FaceSamplingPlan> sampling_plan = nullptr,
                      std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache = nullptr,
                      std::shared_ptr<BoundaryDerivedFieldBundle> derived_bundle = nullptr,
                      bool imag_permittivity = false);

  // Boundary Poynting vector evaluator.
  PointFieldEvaluator(Kind kind, const Mesh &mesh, const mfem::Array<int> &bdr_attr_marker,
                      const mfem::ParFiniteElementSpace &nd_fespace,
                      const mfem::ParFiniteElementSpace &rt_fespace,
                      const MaterialOperator &mat_op, int lod, real_t scaling,
                      std::shared_ptr<const FaceSamplingPlan> sampling_plan = nullptr,
                      std::shared_ptr<BoundaryPhysicalTraceCache> trace_cache = nullptr,
                      std::shared_ptr<BoundaryDerivedFieldBundle> derived_bundle = nullptr);
  ~PointFieldEvaluator();

  PointFieldEvaluator(const PointFieldEvaluator &) = delete;
  PointFieldEvaluator &operator=(const PointFieldEvaluator &) = delete;

  bool IsValid() const;
  MeshEntityType Location() const { return location; }
  Kind GetKind() const { return kind; }

  int BufferSize() const;
  int BufferNumComp() const;
  const std::vector<int> &BufferBases() const;

  // Non-null only for boundary evaluators. This exposes identity for focused setup
  // tests while keeping evaluation resources immutable and shared.
  const FaceSamplingPlan *SamplingPlan() const;
  const BoundaryPhysicalTraceCache *TraceCache() const { return trace_cache.get(); }

  // The evaluations take the real angular frequency ω of the fields, which the surface
  // charge and electric energy density of a frequency-dependent material need (ω > 0), also
  // through a shared fused bundle (see SurfaceFunctional, DomainPointFieldEvaluator and
  // BoundaryDerivedFieldBundle). ω is unused otherwise.

  // Domain-only compatibility path for grid-function output.
  void Eval(const GridFunction *E, const GridFunction *B, double omega, Vector &out) const;

  // Fill the visualization buffer. Domain buffers are point-major for direct VTU output;
  // boundary buffers are component-major. The Vector overload is for already split
  // real/imaginary fields; the GridFunction overload accumulates real and imaginary
  // contributions for quadratic single-field quantities. For POYNTING pass E and B to
  // the two-field overload.
  void EvalBuffer(const Vector &u, double omega, Vector &buffer) const;
  void EvalBuffer(const GridFunction &u, double omega, Vector &buffer) const;
  void EvalBuffer(const GridFunction *E, const GridFunction *B, double omega,
                  Vector &buffer) const;
};

}  // namespace palace

#endif  // PALACE_FEM_POINT_FIELD_EVALUATOR_HPP
