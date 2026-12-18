// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/bilinearform.hpp"
#include "fem/brokenspace.hpp"
#include "fem/coefficient.hpp"
#include "fem/errorindicator.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "fem/output_functionals.hpp"
#include "linalg/entityjacobi.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/hypre.hpp"
#include "linalg/iterative.hpp"
#include "linalg/jacobi.hpp"
#include "linalg/rap.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

namespace palace
{

using namespace Catch::Matchers;

namespace
{

constexpr int crack_attr = 7;
constexpr double x_crack = 0.5;
constexpr double x_sheet = 0.25;  // Second interior boundary, for tests with two of them

// The HypreParMatrix of a prolongation, also when it is applied with
// hypre::HypreProlongation.
const mfem::HypreParMatrix *GetHypreParMatrix(const Operator *P)
{
  if (const auto *fP = dynamic_cast<const hypre::HypreProlongation *>(P))
  {
    return &fP->GetMatrix();
  }
  return dynamic_cast<const mfem::HypreParMatrix *>(P);
}

// Unit cube mesh of hexahedra for x < x_crack and pyramids for x > x_crack (each hexahedron
// split into six pyramids with their apex at its center).
mfem::Mesh MakeHexPyramidMesh(int n)
{
  auto hex = mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);
  int num_pyr_hex = 0;
  for (int e = 0; e < hex.GetNE(); e++)
  {
    mfem::Vector c(3);
    hex.GetElementCenter(e, c);
    num_pyr_hex += (c(0) > x_crack);
  }
  mfem::Mesh mesh(3, hex.GetNV() + num_pyr_hex, hex.GetNE() + 5 * num_pyr_hex,
                  hex.GetNBE());
  for (int v = 0; v < hex.GetNV(); v++)
  {
    mesh.AddVertex(hex.GetVertex(v));
  }
  for (int e = 0; e < hex.GetNE(); e++)
  {
    mfem::Vector c(3);
    hex.GetElementCenter(e, c);
    const auto &el = *hex.GetElement(e);
    if (c(0) < x_crack)
    {
      mesh.AddElement(el.Duplicate(&mesh));
      continue;
    }
    const int apex = mesh.AddVertex(c.GetData());
    const int *v = el.GetVertices();
    for (int f = 0; f < 6; f++)
    {
      // The hexahedron faces are oriented outward, the pyramid bases toward the apex.
      const int *fv = mfem::Geometry::Constants<mfem::Geometry::CUBE>::FaceVert[f];
      const int pv[5] = {v[fv[0]], v[fv[3]], v[fv[2]], v[fv[1]], apex};
      mesh.AddElement(new mfem::Pyramid(pv, 1));
    }
  }
  for (int be = 0; be < hex.GetNBE(); be++)
  {
    mesh.AddBdrElement(hex.GetBdrElement(be)->Duplicate(&mesh));
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, true);
  return mesh;
}

// Unit cube (or square) mesh with interior boundary elements (attribute crack_attr) on the
// plane x = x_crack (or on the given planes), for y <= y_max (the interior boundary has a
// free edge for y_max < 1). For type mfem::Element::PYRAMID, the mesh is that of
// MakeHexPyramidMesh.
mfem::Mesh MakeCrackedCubeMesh(int n, mfem::Element::Type type, double y_max = 1.0,
                               const std::vector<double> &x_planes = {x_crack})
{
  const bool is_2d =
      (type == mfem::Element::TRIANGLE || type == mfem::Element::QUADRILATERAL);
  auto base = is_2d ? mfem::Mesh::MakeCartesian2D(n, n, type, false, 1.0, 1.0)
              : (type == mfem::Element::PYRAMID)
                  ? MakeHexPyramidMesh(n)
                  : mfem::Mesh::MakeCartesian3D(n, n, n, type, 1.0, 1.0, 1.0);
  const int dim = base.Dimension();
  std::vector<int> crack_faces;
  mfem::Array<int> fv;
  for (int f = 0; f < base.GetNumFaces(); f++)
  {
    int e1, e2;
    base.GetFaceElements(f, &e1, &e2);
    if (e2 < 0)
    {
      continue;
    }
    base.GetFaceVertices(f, fv);
    for (auto x_plane : x_planes)
    {
      bool on_plane = true;
      for (auto v : fv)
      {
        on_plane = on_plane && (std::abs(base.GetVertex(v)[0] - x_plane) < 1.0e-12) &&
                   (base.GetVertex(v)[1] < y_max + 1.0e-12);
      }
      if (on_plane)
      {
        crack_faces.push_back(f);
      }
    }
  }
  mfem::Mesh mesh(dim, base.GetNV(), base.GetNE(),
                  base.GetNBE() + static_cast<int>(crack_faces.size()));
  for (int v = 0; v < base.GetNV(); v++)
  {
    mesh.AddVertex(base.GetVertex(v));
  }
  for (int e = 0; e < base.GetNE(); e++)
  {
    mesh.AddElement(base.GetElement(e)->Duplicate(&mesh));
  }
  for (int be = 0; be < base.GetNBE(); be++)
  {
    mesh.AddBdrElement(base.GetBdrElement(be)->Duplicate(&mesh));
  }
  for (auto f : crack_faces)
  {
    auto *el = base.GetFace(f)->Duplicate(&mesh);
    el->SetAttribute(crack_attr);
    mesh.AddBdrElement(el);
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.SetAttribute(e, 1);
  }
  mesh.SetAttributes();
  return mesh;
}

// Air bridge standing on a ground plane, as interior boundaries (attribute crack_attr) in
// a unit cube mesh: the ground plane z = 0.25, and a bridge over the strip
// 0.25 < x < 0.75, made of the legs x = 0.25 and x = 0.75 for 0.25 < z < z_top and of the
// top z = z_top, for y_lo < y < y_hi (open at both ends, or a tunnel through the domain for
// y_lo = 0 and y_hi = 1).
mfem::Mesh MakeAirBridgeMesh(int n, mfem::Element::Type type, double y_lo = 0.25,
                             double y_hi = 0.75, double z_top = 0.625)
{
  constexpr double z_ground = 0.25, lo = 0.25, hi = 0.75, eps = 1.0e-12;
  auto base = mfem::Mesh::MakeCartesian3D(n, n, n, type, 1.0, 1.0, 1.0);
  auto In = [](double t, double a, double b) { return t > a - eps && t < b + eps; };
  auto Near = [](double t, double a) { return std::abs(t - a) < eps; };
  const std::array<std::function<bool(const double *)>, 4> pieces = {
      [&](const double *x) { return Near(x[2], z_ground); }, [&](const double *x)
      { return Near(x[2], z_top) && In(x[0], lo, hi) && In(x[1], y_lo, y_hi); },
      [&](const double *x)
      { return Near(x[0], lo) && In(x[2], z_ground, z_top) && In(x[1], y_lo, y_hi); },
      [&](const double *x)
      { return Near(x[0], hi) && In(x[2], z_ground, z_top) && In(x[1], y_lo, y_hi); }};
  std::vector<int> sheet_faces;
  mfem::Array<int> fv;
  for (int f = 0; f < base.GetNumFaces(); f++)
  {
    int e1, e2;
    base.GetFaceElements(f, &e1, &e2);
    if (e2 < 0)
    {
      continue;
    }
    base.GetFaceVertices(f, fv);
    for (const auto &on_piece : pieces)
    {
      if (std::all_of(fv.begin(), fv.end(),
                      [&](int v) { return on_piece(base.GetVertex(v)); }))
      {
        sheet_faces.push_back(f);
        break;
      }
    }
  }
  mfem::Mesh mesh(3, base.GetNV(), base.GetNE(),
                  base.GetNBE() + static_cast<int>(sheet_faces.size()));
  for (int v = 0; v < base.GetNV(); v++)
  {
    mesh.AddVertex(base.GetVertex(v));
  }
  for (int e = 0; e < base.GetNE(); e++)
  {
    mesh.AddElement(base.GetElement(e)->Duplicate(&mesh));
  }
  for (int be = 0; be < base.GetNBE(); be++)
  {
    mesh.AddBdrElement(base.GetBdrElement(be)->Duplicate(&mesh));
  }
  for (auto f : sheet_faces)
  {
    auto *el = base.GetFace(f)->Duplicate(&mesh);
    el->SetAttribute(crack_attr);
    mesh.AddBdrElement(el);
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.SetAttribute(e, 1);
  }
  mesh.SetAttributes();
  return mesh;
}

double ElementCentroidX(const mfem::Mesh &mesh, const mfem::Element &el)
{
  double xc = 0.0;
  for (int k = 0; k < el.GetNVertices(); k++)
  {
    xc += mesh.GetVertex(el.GetVertices()[k])[0];
  }
  return xc / el.GetNVertices();
}

// The same mesh, cut along the interior boundary: the vertices on the plane (except for
// those on the free edge y = y_max of the interior boundary) are duplicated for the
// elements (and boundary elements) with x > x_crack. The element ordering is unchanged.
mfem::Mesh CutMesh(const mfem::Mesh &mesh, double y_max = 1.0)
{
  std::vector<int> copy(mesh.GetNV(), -1);
  int nv = mesh.GetNV();
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    if (std::abs(mesh.GetVertex(v)[0] - x_crack) < 1.0e-12 &&
        (y_max >= 1.0 || mesh.GetVertex(v)[1] < y_max - 1.0e-12))
    {
      copy[v] = nv++;
    }
  }
  int num_crack_bdr = 0;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    num_crack_bdr += (mesh.GetBdrAttribute(be) == crack_attr);
  }
  mfem::Mesh cut(mesh.Dimension(), nv, mesh.GetNE(), mesh.GetNBE() + num_crack_bdr);
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    cut.AddVertex(mesh.GetVertex(v));
  }
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    if (copy[v] >= 0)
    {
      cut.AddVertex(mesh.GetVertex(v));
    }
  }
  auto AddRemapped = [&](const mfem::Element &el, bool bdr)
  {
    auto *new_el = el.Duplicate(&cut);
    int *verts = new_el->GetVertices();
    for (int k = 0; k < new_el->GetNVertices(); k++)
    {
      if (copy[verts[k]] >= 0)
      {
        verts[k] = copy[verts[k]];
      }
    }
    bdr ? cut.AddBdrElement(new_el) : cut.AddElement(new_el);
  };
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    const auto &el = *mesh.GetElement(e);
    if (ElementCentroidX(mesh, el) > x_crack)
    {
      AddRemapped(el, false);
    }
    else
    {
      cut.AddElement(el.Duplicate(&cut));
    }
  }
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const auto &el = *mesh.GetBdrElement(be);
    if (mesh.GetBdrAttribute(be) == crack_attr)
    {
      cut.AddBdrElement(el.Duplicate(&cut));  // Side x < x_crack
      AddRemapped(el, true);                  // Side x > x_crack
    }
    else if (ElementCentroidX(mesh, el) > x_crack)
    {
      AddRemapped(el, true);
    }
    else
    {
      cut.AddBdrElement(el.Duplicate(&cut));
    }
  }
  cut.FinalizeTopology();
  cut.Finalize();
  cut.SetAttributes();
  return cut;
}

// The same mesh with the elements selected by the predicate on their center numbered
// first.
template <typename Predicate>
mfem::Mesh ReorderElements(const mfem::Mesh &mesh, Predicate &&first)
{
  mfem::Mesh out(mesh.Dimension(), mesh.GetNV(), mesh.GetNE(), mesh.GetNBE());
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    out.AddVertex(mesh.GetVertex(v));
  }
  mfem::Vector c(mesh.SpaceDimension());
  for (bool pass : {true, false})
  {
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      const_cast<mfem::Mesh &>(mesh).GetElementCenter(e, c);
      if (first(c) == pass)
      {
        out.AddElement(mesh.GetElement(e)->Duplicate(&out));
      }
    }
  }
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    out.AddBdrElement(mesh.GetBdrElement(be)->Duplicate(&out));
  }
  out.FinalizeTopology();
  out.Finalize();
  out.SetAttributes();
  return out;
}

// Partition such that process boundaries both coincide with the interior boundary and
// cross it.
std::vector<int> Partition(const mfem::Mesh &mesh, int num_procs)
{
  std::vector<int> part(mesh.GetNE());
  mfem::Vector c(mesh.SpaceDimension());
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    const_cast<mfem::Mesh &>(mesh).GetElementCenter(e, c);
    part[e] =
        ((c(0) > x_crack) + 2 * (c(1) > 0.5) + (c.Size() > 2 && c(2) > 0.5)) % num_procs;
  }
  return part;
}

Mesh MakeParMesh(MPI_Comm comm, mfem::Mesh &smesh, std::vector<int> &part)
{
  smesh.EnsureNodes();
  return Mesh(std::make_unique<mfem::ParMesh>(comm, smesh, part.data()));
}

// True DOFs of the interpolant of a vector field.
Vector Interpolate(FiniteElementSpace &fespace,
                   void (*F)(const mfem::Vector &, mfem::Vector &))
{
  mfem::VectorFunctionCoefficient coeff(fespace.SpaceDimension(), F);
  mfem::ParGridFunction gf(&fespace.Get());
  gf.ProjectCoefficient(coeff);
  Vector x(fespace.GetTrueVSize());
  gf.ParallelProject(x);
  return x;
}

// True DOFs of the interpolant of a scalar field.
Vector Interpolate(FiniteElementSpace &fespace, double (*F)(const mfem::Vector &))
{
  mfem::FunctionCoefficient coeff(F);
  mfem::ParGridFunction gf(&fespace.Get());
  gf.ProjectCoefficient(coeff);
  Vector x(fespace.GetTrueVSize());
  gf.ParallelProject(x);
  return x;
}

double Jump(double x)
{
  return (x > x_crack) ? 1.0 : 0.0;
}

// 2D fields: E with a normal jump, scalar B = ∇ × E with an arbitrary jump.
void SmoothE2D(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = 1.0 + x(0) * x(1) + 2.0 * Jump(x(0));
  E(1) = std::sin(2.0 * x(1)) + x(0);
}

double SmoothB2D(const mfem::Vector &x)
{
  return 1.0 + x(0) * x(1) * x(1) - 3.0 * Jump(x(0)) * x(1);
}

void JumpE2D(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = 1.0 + Jump(x(0));
  E(1) = 0.5;
}

double JumpB2D(const mfem::Vector &x)
{
  return 1.0 - 2.0 * Jump(x(0));
}

// Fields with a smooth part and a jump across the interior boundary in the components which
// the respective spaces allow to be discontinuous (normal for ND, tangential for RT).
void SmoothE(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = 1.0 + x(0) * x(1) + 2.0 * Jump(x(0));
  E(1) = std::sin(2.0 * x(1)) * x(2);
  E(2) = x(0) * x(2) + x(1);
}

void SmoothB(const mfem::Vector &x, mfem::Vector &B)
{
  B(0) = x(1) * x(2) + 1.0;
  B(1) = x(0) + std::cos(x(2)) - 3.0 * Jump(x(0));
  B(2) = x(0) * x(1) + 2.0 * Jump(x(0)) * x(1);
}

// Piecewise constant fields with a jump, recovered exactly by broken spaces.
void JumpE(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = 1.0 + Jump(x(0));
  E(1) = 0.5;
  E(2) = -0.25;
}

void JumpB(const mfem::Vector &x, mfem::Vector &B)
{
  B(0) = 0.75;
  B(1) = 1.0 - 2.0 * Jump(x(0));
  B(2) = 0.5 * Jump(x(0));
}

// Piecewise constant fields with jumps across the two interior boundaries x = x_sheet and
// x = x_crack (different values in the three regions).
double Jump2(double x)
{
  return ((x > x_sheet) ? 1.0 : 0.0) + 2.0 * Jump(x);
}

void JumpE2(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = 1.0 + Jump2(x(0));
  E(1) = 0.5;
  E(2) = -0.25;
}

void JumpB2(const mfem::Vector &x, mfem::Vector &B)
{
  B(0) = 0.75;
  B(1) = 1.0 - 2.0 * Jump2(x(0));
  B(2) = 0.5 * Jump2(x(0));
}

// Piecewise constant fields for the tunnel of MakeAirBridgeMesh (y_lo = 0, y_hi = 1, and
// z_top = 0.75): the tangential component B_y (and so H_y) differs in the three regions
// below the ground plane, in the tunnel, and above, with junctions of the three regions at
// the footprints of the legs. The normal component D_z jumps across the ground plane.
int TunnelRegion(const mfem::Vector &x)
{
  if (x(2) < 0.25)
  {
    return 0;
  }
  return (x(0) > 0.25 && x(0) < 0.75 && x(2) < 0.75) ? 1 : 2;
}

void JumpETunnel(const mfem::Vector &x, mfem::Vector &E)
{
  E(0) = 0.5;
  E(1) = -0.25;
  E(2) = (TunnelRegion(x) == 0) ? 1.0 : 2.0;
}

void JumpBTunnel(const mfem::Vector &x, mfem::Vector &B)
{
  constexpr double By[3] = {1.0, -0.5, 2.0};
  B(0) = 0.75;
  B(1) = By[TunnelRegion(x)];
  B(2) = 0.5;
}

// The parallel runs of the estimator tests cover a subset of the orders and element types
// of the serial runs: their parallel aspects (interior boundaries on process boundaries,
// shared and constrained entities, rebalancing and the reconstruction of the sides) do not
// depend on them, and the cost of the parallel runs is dominated by the communication in
// the iterative solves.
template <typename T>
std::vector<T> SerialOrParallel(MPI_Comm comm, std::vector<T> serial,
                                std::vector<T> parallel)
{
  return (Mpi::Size(comm) > 1) ? parallel : serial;
}

struct EstimatorSetup
{
  Mesh mesh;
  MaterialOperator mat_op;
  mfem::ND_FECollection nd_fec;
  mfem::RT_FECollection rt_fec;
  FiniteElementSpaceHierarchy nd_fespaces, rt_fespaces;

  EstimatorSetup(MPI_Comm comm, mfem::Mesh &smesh, std::vector<int> &part, int order,
                 const config::MaterialData &material,
                 const config::PeriodicBoundaryData &periodic)
    : mesh(MakeParMesh(comm, smesh, part)),
      mat_op({material}, periodic, ProblemType::EIGENMODE, mesh), nd_fec(order, 3),
      rt_fec(order - 1, 3),
      nd_fespaces(std::make_unique<FiniteElementSpace>(mesh, &nd_fec)),
      rt_fespaces(std::make_unique<FiniteElementSpace>(mesh, &rt_fec))
  {
  }

  // Element-wise squared estimates for the gradient and curl flux estimators (with Jacobi
  // or algebraic multigrid preconditioning for the flux recovery).
  std::pair<Vector, Vector> Estimate(void (*E)(const mfem::Vector &, mfem::Vector &),
                                     void (*B)(const mfem::Vector &, mfem::Vector &),
                                     const std::vector<int> &crack_attr_list,
                                     bool use_mg = false)
  {
    constexpr double tol = 1.0e-14;
    constexpr int max_it = 10000, print = 0;
    auto &nd_fespace = nd_fespaces.GetFinestFESpace();
    auto &rt_fespace = rt_fespaces.GetFinestFESpace();
    GradFluxErrorEstimator<Vector> grad(mat_op, nd_fespace, rt_fespaces, tol, max_it, print,
                                        use_mg, crack_attr_list);
    CurlFluxErrorEstimator<Vector> curl(mat_op, rt_fespace, nd_fespaces, tol, max_it, print,
                                        use_mg, crack_attr_list);
    ErrorIndicator grad_ind, curl_ind;
    grad.AddErrorIndicator(Interpolate(nd_fespace, E), 0.5, grad_ind);
    curl.AddErrorIndicator(Interpolate(rt_fespace, B), 0.5, curl_ind);
    return {grad_ind.Local(), curl_ind.Local()};
  }
};

struct EstimatorSetup2D
{
  Mesh mesh;
  MaterialOperator mat_op;
  mfem::ND_FECollection nd_fec;
  mfem::RT_FECollection rt_fec;
  mfem::H1_FECollection h1_fec;
  mfem::L2_FECollection l2_fec;
  FiniteElementSpaceHierarchy nd_fespaces, rt_fespaces, h1_fespaces;
  FiniteElementSpace l2_fespace;

  EstimatorSetup2D(MPI_Comm comm, mfem::Mesh &smesh, std::vector<int> &part, int order,
                   const config::MaterialData &material,
                   const config::PeriodicBoundaryData &periodic)
    : mesh(MakeParMesh(comm, smesh, part)),
      mat_op({material}, periodic, ProblemType::EIGENMODE, mesh), nd_fec(order, 2),
      rt_fec(order - 1, 2), h1_fec(order, 2),
      l2_fec(order - 1, 2, mfem::BasisType::GaussLegendre, mfem::FiniteElement::INTEGRAL),
      nd_fespaces(std::make_unique<FiniteElementSpace>(mesh, &nd_fec)),
      rt_fespaces(std::make_unique<FiniteElementSpace>(mesh, &rt_fec)),
      h1_fespaces(std::make_unique<FiniteElementSpace>(mesh, &h1_fec)),
      l2_fespace(mesh, &l2_fec)
  {
  }

  std::pair<Vector, Vector> Estimate(void (*E)(const mfem::Vector &, mfem::Vector &),
                                     double (*B)(const mfem::Vector &),
                                     const std::vector<int> &crack_attr_list)
  {
    constexpr double tol = 1.0e-14;
    constexpr int max_it = 10000, print = 0;
    constexpr bool use_mg = false;
    auto &nd_fespace = nd_fespaces.GetFinestFESpace();
    GradFluxErrorEstimator<Vector> grad(mat_op, nd_fespace, rt_fespaces, tol, max_it, print,
                                        use_mg, crack_attr_list);
    CurlFluxErrorEstimator<Vector> curl(mat_op, l2_fespace, h1_fespaces, tol, max_it, print,
                                        use_mg, crack_attr_list);
    ErrorIndicator grad_ind, curl_ind;
    grad.AddErrorIndicator(Interpolate(nd_fespace, E), 0.5, grad_ind);
    curl.AddErrorIndicator(Interpolate(l2_fespace, B), 0.5, curl_ind);
    return {grad_ind.Local(), curl_ind.Local()};
  }
};

// Compare element-wise estimates, relative to the largest estimate (with an absolute floor
// for estimates which vanish up to round-off).
void CompareEstimates(MPI_Comm comm, const Vector &actual, const Vector &expected,
                      const char *what)
{
  REQUIRE(actual.Size() == expected.Size());
  double max_expected = expected.Size() ? expected.Max() : 0.0;
  Mpi::GlobalMax(1, &max_expected, comm);
  const auto *ha = actual.HostRead();
  const auto *he = expected.HostRead();
  double max_diff = 0.0;
  for (int i = 0; i < actual.Size(); i++)
  {
    max_diff = std::max(max_diff, std::abs(ha[i] - he[i]));
  }
  Mpi::GlobalMax(1, &max_diff, comm);
  INFO(what << ": max. difference " << max_diff << " (max. estimate " << max_expected
            << ")");
  CHECK(max_diff <= 1.0e-8 * max_expected + 1.0e-14);
}

double GlobalMax(MPI_Comm comm, const Vector &v)
{
  double max = v.Size() ? v.Max() : 0.0;
  Mpi::GlobalMax(1, &max, comm);
  return max;
}

// Refine the elements selected by the predicate on their center, nonconformingly, as in an
// adaptive loop (without the final mesh update, to allow for rebalancing first).
template <typename Predicate>
void RefineWhere(Mesh &mesh, Predicate &&pred)
{
  auto &pmesh = mesh.Get();
  mfem::Array<int> marked;
  mfem::Vector c(pmesh.SpaceDimension());
  for (int e = 0; e < pmesh.GetNE(); e++)
  {
    pmesh.GetElementCenter(e, c);
    if (pred(c))
    {
      marked.Append(e);
    }
  }
  pmesh.GeneralRefinement(marked, 1, 0);
}

}  // namespace

TEST_CASE("Interior boundary sides", "[brokenspace][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON,
                             mfem::Element::WEDGE, mfem::Element::PYRAMID,
                             mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL);
  auto smesh = MakeCrackedCubeMesh(4, type);
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const auto &pmesh = mesh.Get();

  const std::vector<int> attr_list = {crack_attr};
  const auto &sides = mesh.GetCrackSides(attr_list);
  REQUIRE(sides.split.size() == static_cast<std::size_t>(pmesh.GetNE()));
  REQUIRE(sides.version.size() == static_cast<std::size_t>(pmesh.GetNE()));
  REQUIRE(sides.side.size() == static_cast<std::size_t>(pmesh.GetNE()));

  // For a plane spanning the domain, exactly one side of every interior boundary entity
  // reads the copy: all elements on one side of the plane touching an entity of the plane
  // read version 1 and those on the other side version 0. The side reading the original
  // DOFs of an entity is the one with the smallest global element number, which depends on
  // the partitioning.
  mfem::Array<int> ev, ee, eo, ef, efo;
  mfem::Vector c(3);
  int num_bad = 0, num_set = 0;
  for (int e = 0; e < pmesh.GetNE(); e++)
  {
    const auto geom = pmesh.GetElementGeometry(e);
    const int nv_e = mfem::Geometry::NumVerts[geom], ne_e = mfem::Geometry::NumEdges[geom];
    pmesh.GetElementVertices(e, ev);
    pmesh.GetElementEdges(e, ee, eo);
    if (pmesh.Dimension() == 3)
    {
      pmesh.GetElementFaces(e, ef, efo);
    }
    else
    {
      ef.SetSize(0);
    }
    std::uint32_t on_plane = 0;
    for (int i = 0; i < ev.Size(); i++)
    {
      if (std::abs(pmesh.GetVertex(ev[i])[0] - x_crack) < 1.0e-12)
      {
        on_plane |= (1u << i);
      }
    }
    mfem::Array<int> verts;
    for (int i = 0; i < ee.Size(); i++)
    {
      pmesh.GetEdgeVertices(ee[i], verts);
      if (std::abs(pmesh.GetVertex(verts[0])[0] - x_crack) < 1.0e-12 &&
          std::abs(pmesh.GetVertex(verts[1])[0] - x_crack) < 1.0e-12)
      {
        on_plane |= (1u << (nv_e + i));
      }
    }
    for (int i = 0; i < ef.Size(); i++)
    {
      pmesh.GetFaceVertices(ef[i], verts);
      bool face_on_plane = true;
      for (auto v : verts)
      {
        face_on_plane =
            face_on_plane && (std::abs(pmesh.GetVertex(v)[0] - x_crack) < 1.0e-12);
      }
      if (face_on_plane)
      {
        on_plane |= (1u << (nv_e + ne_e + i));
      }
    }
    // Only entities on the plane are split, with versions 0 and 1.
    const auto copy = sides.CopyBits(e);
    num_bad += ((copy & ~on_plane) != 0) + (sides.split[e] != on_plane);
    for (int b = 0; b < 32; b++)
    {
      num_bad += (((sides.split[e] >> b) & 1u) && sides.GetVersion(e, b) > 1);
    }
    num_set += (copy != 0);
  }
  Mpi::GlobalSum(1, &num_bad, comm);
  Mpi::GlobalSum(1, &num_set, comm);
  CHECK(num_bad == 0);
  CHECK(num_set > 0);

  // No interior boundary: no sides.
  const std::vector<int> other_list = {1};
  const auto &no_sides = mesh.GetCrackSides(other_list);
  int num_nonzero = 0;
  for (std::size_t e = 0; e < no_sides.split.size(); e++)
  {
    num_nonzero += (no_sides.split[e] != 0) + (no_sides.CopyBits(static_cast<int>(e)) != 0);
  }
  Mpi::GlobalSum(1, &num_nonzero, comm);
  CHECK(num_nonzero == 0);
}

TEST_CASE("Interior boundary sides of an air bridge", "[brokenspace][Serial][Parallel]")
{
  // The edges of the footprints of the legs of the bridge on the ground plane have three
  // sides (below the ground plane, under and above the bridge), each reading its own
  // version of their DOFs, and the other split entities two.
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON);
  auto smesh = MakeAirBridgeMesh(8, type);
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const auto &sides = mesh.GetCrackSides({crack_attr});
  const auto &pmesh = mesh.Get();
  int counts[4] = {0, 0, 0, 0};  // Versions 0, 1, 2 of footprint edges, other versions
  mfem::Array<int> ee, eo, verts;
  for (int e = 0; e < pmesh.GetNE(); e++)
  {
    const auto geom = pmesh.GetElementGeometry(e);
    const int nv_e = mfem::Geometry::NumVerts[geom];
    pmesh.GetElementEdges(e, ee, eo);
    for (int i = 0; i < ee.Size(); i++)
    {
      const int b = nv_e + i;
      if (!((sides.split[e] >> b) & 1u))
      {
        continue;
      }
      pmesh.GetEdgeVertices(ee[i], verts);
      bool footprint = true;
      for (auto v : verts)
      {
        const double *x = pmesh.GetVertex(v);
        footprint = footprint && std::abs(x[2] - 0.25) < 1.0e-12 &&
                    (std::abs(x[0] - 0.25) < 1.0e-12 || std::abs(x[0] - 0.75) < 1.0e-12) &&
                    x[1] > 0.25 - 1.0e-12 && x[1] < 0.75 + 1.0e-12;
      }
      const int v = sides.GetVersion(e, b);
      if (footprint && v <= 2)
      {
        counts[v]++;
      }
      else if (!footprint && v > 1)
      {
        counts[3]++;
      }
    }
  }
  Mpi::GlobalSum(4, counts, comm);
  CAPTURE(type, counts[0], counts[1], counts[2], counts[3]);
  CHECK(counts[0] > 0);
  CHECK(counts[1] > 0);
  CHECK(counts[2] > 0);
  CHECK(counts[3] == 0);
}

TEST_CASE("Hanging entities", "[brokenspace][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON,
                             mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL);
  auto smesh = MakeCrackedCubeMesh(4, type);
  smesh.EnsureNCMesh(true);
  auto part = Partition(smesh, Mpi::Size(comm));
  mfem::ParMesh pmesh(comm, smesh, part.data());
  CHECK(!mesh::HasHangingEntities(pmesh));

  // Uniform refinement leaves no hanging entities, local refinement does.
  mfem::Array<int> all(pmesh.GetNE());
  std::iota(all.begin(), all.end(), 0);
  pmesh.GeneralRefinement(all, 1, 0);
  CHECK(!mesh::HasHangingEntities(pmesh));
  mfem::Array<int> first;
  if (Mpi::Root(comm))
  {
    first.Append(0);
  }
  pmesh.GeneralRefinement(first, 1, 0);
  CHECK(mesh::HasHangingEntities(pmesh));
}

TEST_CASE("Interior boundary sides through refinement", "[brokenspace][Serial][Parallel]")
{
  // After a uniform nonconforming refinement, which leaves no hanging entities, the sides
  // inherited through the refinement are those computed on the refined mesh (up to the
  // choice of the base side). The mesh has no nodes, since MFEM does not support the
  // refinement of the nodes of a mesh with pyramids.
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON,
                             mfem::Element::WEDGE, mfem::Element::PYRAMID,
                             mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL);
  const double y_max = GENERATE(1.0, 0.5);
  auto smesh = MakeCrackedCubeMesh(4, type, y_max);
  smesh.EnsureNCMesh(true);
  auto part = Partition(smesh, Mpi::Size(comm));
  mfem::ParMesh pmesh(comm, smesh, part.data());
  mfem::Array<int> marker(crack_attr);
  marker = 0;
  marker[crack_attr - 1] = 1;
  const auto coarse_sides = mesh::ComputeCrackSides(pmesh, marker);
  mfem::Array<int> all(pmesh.GetNE());
  std::iota(all.begin(), all.end(), 0);
  pmesh.GeneralRefinement(all, 1, 0);
  REQUIRE(!mesh::HasHangingEntities(pmesh));
  const auto inherited =
      mesh::InheritCrackSides(pmesh, pmesh.GetRefinementTransforms(), coarse_sides);
  const auto computed = mesh::ComputeCrackSides(pmesh, marker);

  // The split entities agree, and so do the copies of split entities, on every element or
  // on none (the base side is the other one), and the side labels are those of the parents.
  int num_split = 0, num_diff_split = 0, num_same_copy = 0, num_flipped_copy = 0,
      num_diff_side = 0;
  const auto &cf = pmesh.GetRefinementTransforms();
  for (int e = 0; e < pmesh.GetNE(); e++)
  {
    const auto split = computed.split[e];
    num_split += (split != 0);
    num_diff_split += (inherited.split[e] != split);
    num_diff_side += (inherited.side[e] != coarse_sides.side[cf.embeddings[e].parent]);
    if (split)
    {
      const auto copy = inherited.CopyBits(e);
      num_same_copy += (copy == computed.CopyBits(e));
      num_flipped_copy += (copy == (split & ~computed.CopyBits(e)));
    }
  }
  Mpi::GlobalSum(1, &num_diff_side, comm);
  CHECK(num_diff_side == 0);
  Mpi::GlobalSum(1, &num_split, comm);
  Mpi::GlobalSum(1, &num_diff_split, comm);
  Mpi::GlobalSum(1, &num_same_copy, comm);
  Mpi::GlobalSum(1, &num_flipped_copy, comm);
  INFO("type " << type << ", y_max " << y_max << ": split " << num_split << ", diff. split "
               << num_diff_split << ", same copy " << num_same_copy << ", flipped copy "
               << num_flipped_copy);
  CHECK(num_split > 0);
  CHECK(num_diff_split == 0);
  CHECK((num_same_copy == num_split || num_flipped_copy == num_split));
}

TEST_CASE("Interior boundary sides of root elements", "[brokenspace][Serial][Parallel]")
{
  // After nonconforming refinements next to the interior boundary, which leave hanging
  // entities, the sides inherited from the root elements are those inherited through each
  // refinement (up to the numbering of the copies of each split entity), also for the
  // tetrahedral children of pyramids and for anisotropic refinements.
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON,
                             mfem::Element::WEDGE, mfem::Element::PYRAMID,
                             mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL);
  const double y_max = GENERATE(1.0, 0.5);
  const bool aniso = (type == mfem::Element::HEXAHEDRON && y_max < 1.0);
  CAPTURE(type, y_max);
  auto smesh = MakeCrackedCubeMesh(4, type, y_max);
  smesh.EnsureNCMesh(true);
  auto part = Partition(smesh, Mpi::Size(comm));
  mfem::ParMesh pmesh(comm, smesh, part.data());
  mfem::Array<int> marker(crack_attr);
  marker = 0;
  marker[crack_attr - 1] = 1;
  auto sides = mesh::ComputeCrackSides(pmesh, marker);
  for (int level = 0; level < 2; level++)
  {
    mfem::Array<mfem::Refinement> refs;
    mfem::Vector c;
    for (int e = 0; e < pmesh.GetNE(); e++)
    {
      pmesh.GetElementCenter(e, c);
      if (std::abs(c(0) - x_crack) < 0.3 && c(1) < 0.5)
      {
        refs.Append(aniso ? mfem::Refinement(e, (level == 0) ? mfem::Refinement::X
                                                             : mfem::Refinement::YZ)
                          : mfem::Refinement(e));
      }
    }
    pmesh.GeneralRefinement(refs, 1, 0);
    sides = mesh::InheritCrackSides(pmesh, pmesh.GetRefinementTransforms(), sides);
  }
  REQUIRE(mesh::HasHangingEntities(pmesh));
  RootCrackSides root_sides;
  REQUIRE(mesh::ComputeRootCrackSides(pmesh, marker, root_sides));
  const auto inherited = mesh::InheritRootCrackSides(pmesh, root_sides);

  // The split entities and their carriers agree, and the versions of each split entity
  // correspond one to one.
  int num_split = 0, num_diff_split = 0, num_diff_carrier = 0, num_diff_version = 0;
  std::map<std::pair<int, int>, std::map<int, int>> to_inherited, to_sides;
  mfem::Array<int> verts, edges, faces, ori;
  for (int e = 0; e < pmesh.GetNE(); e++)
  {
    const auto split = sides.split[e];
    num_split += (split != 0);
    num_diff_split += (inherited.split[e] != split);
    pmesh.GetElementVertices(e, verts);
    pmesh.GetElementEdges(e, edges, ori);
    if (pmesh.Dimension() == 3)
    {
      pmesh.GetElementFaces(e, faces, ori);
    }
    for (int b = 0; b < 32; b++)
    {
      if (!((split >> b) & 1u))
      {
        continue;
      }
      num_diff_carrier += (inherited.GetCarrier(e, b) != sides.GetCarrier(e, b));
      const std::pair<int, int> entity =
          (b < verts.Size()) ? std::pair{0, verts[b]}
          : (b < verts.Size() + edges.Size())
              ? std::pair{1, edges[b - verts.Size()]}
              : std::pair{2, faces[b - verts.Size() - edges.Size()]};
      const int v = sides.GetVersion(e, b), w = inherited.GetVersion(e, b);
      num_diff_version += (to_inherited[entity].try_emplace(v, w).first->second != w);
      num_diff_version += (to_sides[entity].try_emplace(w, v).first->second != v);
    }
  }
  Mpi::GlobalSum(1, &num_split, comm);
  Mpi::GlobalSum(1, &num_diff_split, comm);
  Mpi::GlobalSum(1, &num_diff_carrier, comm);
  Mpi::GlobalSum(1, &num_diff_version, comm);
  INFO("split " << num_split << ", diff. split " << num_diff_split << ", diff. carrier "
                << num_diff_carrier << ", diff. version " << num_diff_version);
  CHECK(num_split > 0);
  CHECK(num_diff_split == 0);
  CHECK(num_diff_carrier == 0);
  CHECK(num_diff_version == 0);

  // The interior boundary must be a union of faces of the root elements: not when part of
  // a refined root element face is removed from it.
  int num_removed = 0;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    pmesh.GetBdrElementVertices(be, verts);
    double c[3] = {0.0, 0.0, 0.0};
    for (auto v : verts)
    {
      for (int d = 0; d < pmesh.SpaceDimension(); d++)
      {
        c[d] += pmesh.GetVertex(v)[d] / verts.Size();
      }
    }
    if (pmesh.GetBdrAttribute(be) == crack_attr && c[1] < 0.1 &&
        (pmesh.Dimension() < 3 || c[2] < 0.1))
    {
      pmesh.SetBdrAttribute(be, crack_attr + 1);
      num_removed++;
    }
  }
  Mpi::GlobalSum(1, &num_removed, comm);
  REQUIRE(num_removed > 0);
  CHECK_FALSE(mesh::ComputeRootCrackSides(pmesh, marker, root_sides));
}

TEST_CASE("Broken space prolongation", "[brokenspace][Serial][Parallel][GPU]")
{
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE(1, 2);
  const bool nonconforming = GENERATE(false, true);
  auto smesh = MakeCrackedCubeMesh(4, mfem::Element::TETRAHEDRON);
  if (nonconforming)
  {
    smesh.EnsureNCMesh(true);
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const std::vector<int> attr_list = {crack_attr};
  if (nonconforming)
  {
    // Refinement ending on the interior boundary, with hanging entities on it, for which
    // the prolongation is a HypreParMatrix (the sides are computed before the refinement,
    // as by an estimator in an adaptive loop).
    mesh.GetCrackSides(attr_list);
    RefineWhere(mesh, [](const mfem::Vector &c)
                { return std::abs(c(0) - x_crack) < 0.25 && c(1) < 0.5; });
    mesh.Update();
    REQUIRE(mesh::HasHangingEntities(mesh.Get()));
  }
  mfem::ND_FECollection nd_fec(order, 3);
  mfem::RT_FECollection rt_fec(order - 1, 3);
  mfem::H1_FECollection h1_fec(order, 3);
  for (const mfem::FiniteElementCollection *fec :
       std::vector<const mfem::FiniteElementCollection *>{&nd_fec, &rt_fec, &h1_fec})
  {
    FiniteElementSpace base_fespace(mesh, fec);
    const auto tsize0 = base_fespace.GlobalTrueVSize();
    FiniteElementSpace fespace(base_fespace, mesh.GetCrackSides(attr_list));
    REQUIRE(fespace.IsBroken());
    CHECK(fespace.GlobalTrueVSize() > tsize0);

    // The broken view shares the MFEM space, and leaves the given space unchanged.
    CHECK(&fespace.Get() == &base_fespace.Get());
    CHECK(!base_fespace.IsBroken());
    CHECK(base_fespace.GlobalTrueVSize() == tsize0);
    CHECK(base_fespace.GetProlongationMatrix() != fespace.GetProlongationMatrix());

    // Compare with the global size of the space on the cut mesh.
    if (!nonconforming)
    {
      auto cut = CutMesh(smesh);
      auto cut_mesh = MakeParMesh(comm, cut, part);
      FiniteElementSpace cut_fespace(cut_mesh, fec);
      CHECK(fespace.GlobalTrueVSize() == cut_fespace.GlobalTrueVSize());
    }

    // The vectors are used on the device. The results must not depend on where the output
    // vectors are valid before the products (only on the host, or only on the device with
    // stale contents).
    const Operator &P = *fespace.GetProlongationMatrix();
    const auto *bP = GetHypreParMatrix(&P);
    REQUIRE(bP);
    CHECK(bP == fespace.Dof_TrueDof_Matrix());
    CHECK(bP->GetGlobalNumRows() == fespace.GlobalVSize());
    CHECK(bP->GetGlobalNumCols() == fespace.GlobalTrueVSize());
    if (nonconforming)
    {
      CHECK(GetHypreParMatrix(base_fespace.GetProlongationMatrix()) != nullptr);
    }
    std::mt19937 gen(Mpi::Rank(comm) + 1);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Vector x(P.Width()), y(P.Height()), ones(P.Height());
    std::array<Vector, 2> Px, Pty, absPt1;
    for (int k = 0; k < 2; k++)
    {
      Px[k].SetSize(P.Height());
      Pty[k].SetSize(P.Width());
      absPt1[k].SetSize(P.Width());
    }
    for (Vector *v :
         {&x, &y, &ones, &Px[0], &Px[1], &Pty[0], &Pty[1], &absPt1[0], &absPt1[1]})
    {
      v->UseDevice(true);
    }
    for (Vector *v : {&x, &y})
    {
      auto *h_v = v->HostWrite();
      for (int i = 0; i < v->Size(); i++)
      {
        h_v[i] = dist(gen);
      }
    }
    ones = 1.0;
    Px[1] = 1.0e30;
    Pty[1] = 1.0e30;
    absPt1[1] = 1.0e30;
    for (int k = 0; k < 2; k++)
    {
      P.Mult(x, Px[k]);
      P.MultTranspose(y, Pty[k]);
      bP->AbsMultTranspose(1.0, ones, 0.0, absPt1[k]);
    }
    // Reductions on the host, after synchronization (the debug device does not support
    // device reductions).
    auto MaxDiff = [&](const Vector &a, const Vector &b)
    {
      const auto *A = a.HostRead();
      const auto *B = b.HostRead();
      double max = 0.0;
      for (int i = 0; i < a.Size(); i++)
      {
        max = std::max(max, std::abs(A[i] - B[i]));
      }
      Mpi::GlobalMax(1, &max, comm);
      return max;
    };
    auto Dot = [](const Vector &a, const Vector &b)
    {
      const auto *A = a.HostRead();
      const auto *B = b.HostRead();
      double dot = 0.0;
      for (int i = 0; i < a.Size(); i++)
      {
        dot += A[i] * B[i];
      }
      return dot;
    };
    CHECK(MaxDiff(Px[0], Px[1]) <= 1.0e-12);
    CHECK(MaxDiff(Pty[0], Pty[1]) <= 1.0e-12);
    CHECK(MaxDiff(absPt1[0], absPt1[1]) == 0.0);

    // Adjointness of the prolongation and its transpose. The L-vector inner product is not
    // a global inner product (shared L-DOFs are counted on each process), but
    // y · P x = Pᵀ y · x holds summed over processes.
    double dots[2] = {Dot(y, Px[0]), Dot(Pty[0], x)};
    Mpi::GlobalSum(2, dots, comm);
    CHECK_THAT(dots[0], WithinRel(dots[1], 1.0e-12));

    // Each true DOF, including the copies, has an L-DOF with a unit prolongation entry, so
    // |P|ᵀ 1 >= 1 (a positive diagonal for Jacobi smoothing).
    double min = 1.0, max = 0.0;
    {
      const auto *D = absPt1[0].HostRead();
      for (int i = 0; i < absPt1[0].Size(); i++)
      {
        min = std::min(min, D[i]);
        max = std::max(max, D[i]);
      }
    }
    Mpi::GlobalMin(1, &min, comm);
    Mpi::GlobalMax(1, &max, comm);
    CHECK(min >= 1.0 - 1.0e-12);

    // y = a |P|ᵀ x + b y.
    bP->AbsMultTranspose(2.0, ones, 0.5, absPt1[1]);
    absPt1[0] *= 2.5;
    CHECK(MaxDiff(absPt1[0], absPt1[1]) <= 2.5e-12 * max);
  }
}

TEST_CASE("Broken space boundary DOFs", "[brokenspace][Serial][Parallel]")
{
  // A boundary standing on one side of the interior boundary (the sheet y = 0.5 for
  // x > x_crack, attribute 9, which meets the interior boundary along an edge) reads and
  // makes essential the versions of that side only: each of its DOFs in the underlying
  // space is essential in exactly one version of the broken space.
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE(1, 2);
  constexpr int sheet_attr = 9;
  auto base = MakeCrackedCubeMesh(4, mfem::Element::TETRAHEDRON);
  std::vector<int> sheet_faces;
  mfem::Array<int> fv;
  for (int f = 0; f < base.GetNumFaces(); f++)
  {
    int e1, e2;
    base.GetFaceElements(f, &e1, &e2);
    base.GetFaceVertices(f, fv);
    bool on_sheet = (e2 >= 0);
    for (auto v : fv)
    {
      on_sheet = on_sheet && std::abs(base.GetVertex(v)[1] - 0.5) < 1.0e-12 &&
                 base.GetVertex(v)[0] > x_crack - 1.0e-12;
    }
    if (on_sheet)
    {
      sheet_faces.push_back(f);
    }
  }
  REQUIRE(!sheet_faces.empty());
  mfem::Mesh smesh(3, base.GetNV(), base.GetNE(),
                   base.GetNBE() + static_cast<int>(sheet_faces.size()));
  for (int v = 0; v < base.GetNV(); v++)
  {
    smesh.AddVertex(base.GetVertex(v));
  }
  for (int e = 0; e < base.GetNE(); e++)
  {
    smesh.AddElement(base.GetElement(e)->Duplicate(&smesh));
  }
  for (int be = 0; be < base.GetNBE(); be++)
  {
    smesh.AddBdrElement(base.GetBdrElement(be)->Duplicate(&smesh));
  }
  for (auto f : sheet_faces)
  {
    auto *el = base.GetFace(f)->Duplicate(&smesh);
    el->SetAttribute(sheet_attr);
    smesh.AddBdrElement(el);
  }
  smesh.FinalizeTopology();
  smesh.Finalize();
  smesh.SetAttributes();
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const auto &sides = mesh.GetCrackSides({crack_attr});
  mfem::ND_FECollection nd_fec(order, 3);
  FiniteElementSpace nd_fespace(mesh, &nd_fec);
  FiniteElementSpace nd_broken(nd_fespace, sides);
  mfem::Array<int> marker(mesh.Get().bdr_attributes.Max());
  marker = 0;
  marker[sheet_attr - 1] = 1;

  // The boundary element DOFs are those read by the adjacent element.
  mfem::Array<int> bdofs, edofs;
  mfem::DofTransformation dof_trans;
  int num_bdr = 0;
  for (int be = 0; be < mesh.Get().GetNBE(); be++)
  {
    if (mesh.Get().GetBdrAttribute(be) != sheet_attr)
    {
      continue;
    }
    int e, info;
    mesh.Get().GetBdrElementAdjacentElement(be, e, info);
    nd_broken.GetBdrElementDofs(be, bdofs, dof_trans);
    nd_broken.GetElementDofs(e, edofs, dof_trans);
    for (auto d : bdofs)
    {
      const int l = (d >= 0) ? d : -1 - d;
      bool found = false;
      for (auto ed : edofs)
      {
        found = found || ((ed >= 0) ? ed : -1 - ed) == l;
      }
      CHECK(found);
    }
    num_bdr++;
  }
  Mpi::GlobalSum(1, &num_bdr, comm);
  CHECK(num_bdr == static_cast<int>(sheet_faces.size()));

  // One version per essential DOF of the underlying space, and only the versions of the
  // sheet side: the elements on the other side read no essential L-DOF (the sheet's DOFs on
  // the interior boundary are split, since the interior boundary spans the domain there).
  mfem::Array<int> ess_u, ess_b;
  nd_fespace.GetEssentialTrueDofs(marker, ess_u);
  nd_broken.GetEssentialTrueDofs(marker, ess_b);
  int sizes[2] = {ess_u.Size(), ess_b.Size()};
  Mpi::GlobalSum(2, sizes, comm);
  CHECK(sizes[0] == sizes[1]);
  int num_split = 0;
  for (auto t : ess_u)
  {
    num_split += (nd_broken.GetNumVersions(t) > 1);
  }
  Mpi::GlobalSum(1, &num_split, comm);
  CHECK(num_split > 0);
  Vector ess_t(nd_broken.GetTrueVSize()), ess_l(nd_broken.GetVSize());
  ess_t.UseDevice(false);
  ess_l.UseDevice(false);
  ess_t = 0.0;
  for (auto t : ess_b)
  {
    ess_t(t) = 1.0;
  }
  nd_broken.GetProlongationMatrix()->Mult(ess_t, ess_l);
  int num_wrong = 0;
  for (int e = 0; e < mesh.Get().GetNE(); e++)
  {
    mfem::Vector c;
    mesh.Get().GetElementCenter(e, c);
    if (c(0) > x_crack)
    {
      continue;
    }
    nd_broken.GetElementDofs(e, edofs, dof_trans);
    for (auto d : edofs)
    {
      num_wrong += (ess_l((d >= 0) ? d : -1 - d) != 0.0);
    }
  }
  Mpi::GlobalSum(1, &num_wrong, comm);
  CHECK(num_wrong == 0);
}

TEST_CASE("Broken space interpolators", "[brokenspace][Serial][Parallel]")
{
  // The discrete gradient, curl, and p-prolongation between spaces broken with the same
  // sides, which are assembled from the interpolators between the underlying spaces (see
  // FiniteElementSpace::BuildBrokenInterpolator), including on a mesh with hanging
  // entities on the interior boundary, where some copies are read only through the
  // constraints.
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE(1, 2);
  const bool nonconforming = GENERATE(false, true);
  const bool free_edge = GENERATE(false, true);
  fem::DefaultIntegrationOrder::p_trial = order;
  auto smesh = MakeCrackedCubeMesh(4, mfem::Element::TETRAHEDRON, free_edge ? 0.5 : 1.0);
  if (nonconforming)
  {
    smesh.EnsureNCMesh(true);
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const std::vector<int> attr_list = {crack_attr};
  if (nonconforming)
  {
    mesh.GetCrackSides(attr_list);
    RefineWhere(mesh, [](const mfem::Vector &c)
                { return c(0) > x_crack && c(0) < x_crack + 0.25 && c(1) < 0.5; });
    mesh.Update();
    REQUIRE(mesh::HasHangingEntities(mesh.Get()));
  }
  const auto &sides = mesh.GetCrackSides(attr_list);
  mfem::H1_FECollection h1_fec(order, 3);
  mfem::ND_FECollection nd_fec(order, 3), nd_fec_coarse(std::max(order - 1, 1), 3);
  mfem::RT_FECollection rt_fec(order - 1, 3), rt_fec_coarse(std::max(order - 2, 0), 3);
  FiniteElementSpace h1_fespace(mesh, &h1_fec), nd_fespace(mesh, &nd_fec),
      rt_fespace(mesh, &rt_fec), nd_fespace_coarse(mesh, &nd_fec_coarse),
      rt_fespace_coarse(mesh, &rt_fec_coarse);
  FiniteElementSpace h1_broken(h1_fespace, sides), nd_broken(nd_fespace, sides),
      rt_broken(rt_fespace, sides);
  FiniteElementSpaceHierarchy nd_hierarchy, rt_hierarchy;
  nd_hierarchy.AddLevel(std::make_unique<FiniteElementSpace>(nd_fespace_coarse, sides));
  nd_hierarchy.AddLevel(std::make_unique<FiniteElementSpace>(nd_fespace, sides));
  rt_hierarchy.AddLevel(std::make_unique<FiniteElementSpace>(rt_fespace_coarse, sides));
  rt_hierarchy.AddLevel(std::make_unique<FiniteElementSpace>(rt_fespace, sides));
  const Operator &G = nd_broken.GetDiscreteInterpolator(h1_broken);
  const Operator &C = rt_broken.GetDiscreteInterpolator(nd_broken);
  const Operator &P_nd = nd_hierarchy.GetProlongationAtLevel(0);
  const Operator &P_rt = rt_hierarchy.GetProlongationAtLevel(0);
  const Operator &C_coarse = rt_hierarchy.GetFESpaceAtLevel(0).GetDiscreteInterpolator(
      nd_hierarchy.GetFESpaceAtLevel(0));
  CHECK(dynamic_cast<const mfem::HypreParMatrix *>(&G));
  CHECK(G.Height() == nd_broken.GetTrueVSize());
  CHECK(G.Width() == h1_broken.GetTrueVSize());

  std::mt19937 gen(Mpi::Rank(comm) + 1);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  auto Random = [&](int n)
  {
    Vector v(n);
    for (int i = 0; i < n; i++)
    {
      v(i) = dist(gen);
    }
    return v;
  };
  auto MaxAbs = [&](const Vector &v)
  {
    double max = v.Normlinf();
    Mpi::GlobalMax(1, &max, comm);
    return max;
  };

  // A field of the underlying space, copied to all versions, is interpolated as by the
  // interpolator of the underlying spaces.
  FiniteElementSpaceHierarchy nd_hierarchy_u;
  nd_hierarchy_u.AddLevel(std::make_unique<FiniteElementSpace>(mesh, &nd_fec_coarse));
  nd_hierarchy_u.AddLevel(std::make_unique<FiniteElementSpace>(mesh, &nd_fec));
  auto CheckCopies = [&](const FiniteElementSpace &trial, const FiniteElementSpace &test,
                         const Operator &G_u, const Operator &G_b)
  {
    auto Y_trial = trial.BuildVersionMap(FiniteElementSpace::VersionMap::ALL),
         Y_test = test.BuildVersionMap(FiniteElementSpace::VersionMap::ALL);
    Vector x = Random(G_u.Width()), y(G_u.Height()), xb(G_b.Width()), yb(G_b.Height()),
           zb(G_b.Height());
    G_u.Mult(x, y);
    Y_trial->MultTranspose(x, xb);
    G_b.Mult(xb, yb);
    Y_test->MultTranspose(y, zb);
    zb -= yb;
    CHECK(MaxAbs(zb) <= 1.0e-12 * MaxAbs(yb));
  };
  CheckCopies(h1_broken, nd_broken, nd_fespace.GetDiscreteInterpolator(h1_fespace), G);
  CheckCopies(nd_broken, rt_broken, rt_fespace.GetDiscreteInterpolator(nd_fespace), C);
  CheckCopies(nd_hierarchy.GetFESpaceAtLevel(0), nd_broken,
              nd_hierarchy_u.GetProlongationAtLevel(0), P_nd);

  // The de Rham complex of the broken spaces: the curl of a gradient of any broken field
  // (with different values on the two sides) is zero, and the curl of the p-prolongation
  // of a broken field is the p-prolongation of its curl.
  {
    Vector x = Random(G.Width()), g(G.Height()), c(C.Height());
    G.Mult(x, g);
    C.Mult(g, c);
    CHECK(MaxAbs(c) <= 1.0e-12 * MaxAbs(g));
  }
  {
    Vector x = Random(P_nd.Width()), px(P_nd.Height()), cpx(C.Height()),
           cx(C_coarse.Height()), pcx(P_rt.Height());
    P_nd.Mult(x, px);
    C.Mult(px, cpx);
    C_coarse.Mult(x, cx);
    P_rt.Mult(cx, pcx);
    pcx -= cpx;
    CHECK(MaxAbs(pcx) <= 1.0e-12 * MaxAbs(cpx));
  }

  // Two mesh levels: the fine mesh is a uniform refinement of the mesh, with the sides
  // inherited from it, and the h-prolongations of broken hierarchies are assembled from
  // MFEM's transfer operators. The curl of the h-prolongation of a broken field is the
  // h-prolongation of its curl.
  if (!nonconforming)
  {
    Mesh fine_mesh(std::make_unique<mfem::ParMesh>(mesh.Get()));
    fine_mesh.Get().UniformRefinement();
    fine_mesh.InheritCrackSides(attr_list, mesh);
    const auto &fine_sides = fine_mesh.GetCrackSides(attr_list);
    FiniteElementSpace nd_fine(fine_mesh, &nd_fec), rt_fine(fine_mesh, &rt_fec);
    FiniteElementSpaceHierarchy nd_h, rt_h, nd_h_u;
    nd_h.AddLevel(std::make_unique<FiniteElementSpace>(nd_fespace, sides));
    nd_h.AddLevel(std::make_unique<FiniteElementSpace>(nd_fine, fine_sides));
    rt_h.AddLevel(std::make_unique<FiniteElementSpace>(rt_fespace, sides));
    rt_h.AddLevel(std::make_unique<FiniteElementSpace>(rt_fine, fine_sides));
    nd_h_u.AddLevel(std::make_unique<FiniteElementSpace>(mesh, &nd_fec));
    nd_h_u.AddLevel(std::make_unique<FiniteElementSpace>(fine_mesh, &nd_fec));
    CHECK(nd_h.GetFESpaceAtLevel(1).GlobalTrueVSize() > nd_fine.GlobalTrueVSize());
    const Operator &Ph_nd = nd_h.GetProlongationAtLevel(0);
    const Operator &Ph_rt = rt_h.GetProlongationAtLevel(0);
    CHECK(dynamic_cast<const mfem::HypreParMatrix *>(&Ph_nd));
    CheckCopies(nd_h.GetFESpaceAtLevel(0), nd_h.GetFESpaceAtLevel(1),
                nd_h_u.GetProlongationAtLevel(0), Ph_nd);
    const Operator &C_fine =
        rt_h.GetFESpaceAtLevel(1).GetDiscreteInterpolator(nd_h.GetFESpaceAtLevel(1));
    const Operator &C_c =
        rt_h.GetFESpaceAtLevel(0).GetDiscreteInterpolator(nd_h.GetFESpaceAtLevel(0));
    Vector x = Random(Ph_nd.Width()), px(Ph_nd.Height()), cpx(C_fine.Height()),
           cx(C_c.Height()), pcx(Ph_rt.Height());
    Ph_nd.Mult(x, px);
    C_fine.Mult(px, cpx);
    C_c.Mult(x, cx);
    Ph_rt.Mult(cx, pcx);
    pcx -= cpx;
    CHECK(MaxAbs(pcx) <= 1.0e-12 * MaxAbs(cpx));
  }
}

TEST_CASE("Broken space error estimators",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {2})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON, mfem::Element::PYRAMID},
      {mfem::Element::TETRAHEDRON})));
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeCrackedCubeMesh(4, type);
  auto cut = CutMesh(smesh);
  auto part = Partition(smesh, Mpi::Size(comm));
  EstimatorSetup uncut_setup(comm, smesh, part, order, material, periodic);
  EstimatorSetup cut_setup(comm, cut, part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};

  SECTION("Equivalence with a cut mesh")
  {
    // Broken recovery on the uncut mesh is the recovery on the cut mesh (on which the
    // interior boundary attribute is ignored, since it is not interior).
    const auto [grad_broken, curl_broken] =
        uncut_setup.Estimate(SmoothE, SmoothB, attr_list);
    const auto [grad_cut, curl_cut] = cut_setup.Estimate(SmoothE, SmoothB, attr_list);
    const auto [grad_cut_ref, curl_cut_ref] =
        cut_setup.Estimate(SmoothE, SmoothB, no_attr_list);
    CompareEstimates(comm, grad_broken, grad_cut, "gradient flux (broken vs. cut)");
    CompareEstimates(comm, curl_broken, curl_cut, "curl flux (broken vs. cut)");
    CompareEstimates(comm, grad_cut, grad_cut_ref, "gradient flux (cut)");
    CompareEstimates(comm, curl_cut, curl_cut_ref, "curl flux (cut)");

    // With multigrid requested, the broken spaces still use Jacobi preconditioning (without
    // a multigrid hierarchy), so the estimates are the same.
    const auto [grad_mg, curl_mg] = uncut_setup.Estimate(SmoothE, SmoothB, attr_list, true);
    CompareEstimates(comm, grad_mg, grad_broken, "gradient flux (multigrid requested)");
    CompareEstimates(comm, curl_mg, curl_broken, "curl flux (multigrid requested)");

    // Without the broken recovery the estimates differ.
    const auto [grad_cont, curl_cont] =
        uncut_setup.Estimate(SmoothE, SmoothB, no_attr_list);
    auto diff = grad_cont;
    diff -= grad_broken;
    CHECK(GlobalMax(comm, diff) > 1.0e-3 * GlobalMax(comm, grad_cont));
    diff = curl_cont;
    diff -= curl_broken;
    CHECK(GlobalMax(comm, diff) > 1.0e-3 * GlobalMax(comm, curl_cont));
  }

  SECTION("Exact recovery of a jump")
  {
    // A piecewise constant flux with a jump across the interior boundary is recovered
    // exactly by the broken spaces, but not by the continuous ones. (The recovery on the
    // mesh with pyramids is not exact for piecewise constant fields at higher orders, also
    // without interior boundaries.)
    if (type == mfem::Element::PYRAMID && order > 1)
    {
      return;
    }
    const auto [grad_broken, curl_broken] = uncut_setup.Estimate(JumpE, JumpB, attr_list);
    const auto [grad_cont, curl_cont] = uncut_setup.Estimate(JumpE, JumpB, no_attr_list);
    const double grad_max = GlobalMax(comm, grad_cont),
                 curl_max = GlobalMax(comm, curl_cont);
    CHECK(grad_max > 1.0e-2);
    CHECK(curl_max > 1.0e-2);
    CHECK(GlobalMax(comm, grad_broken) < 1.0e-6 * grad_max);
    CHECK(GlobalMax(comm, curl_broken) < 1.0e-6 * curl_max);
  }
}

namespace
{

// Element-wise values matched between two meshes of the same geometry and partitioning by
// sorting the local elements by their centers.
std::vector<double> SortByCenter(Mesh &mesh, const Vector &v)
{
  auto &pmesh = mesh.Get();
  std::vector<std::pair<std::array<double, 3>, double>> entries;
  mfem::Vector c(pmesh.SpaceDimension());
  const auto *h_v = v.HostRead();
  for (int e = 0; e < pmesh.GetNE(); e++)
  {
    pmesh.GetElementCenter(e, c);
    std::array<double, 3> key = {0.0, 0.0, 0.0};
    for (int d = 0; d < c.Size(); d++)
    {
      key[d] = std::round(c(d) * 1.0e8) * 1.0e-8;
    }
    entries.emplace_back(key, h_v[e]);
  }
  std::sort(entries.begin(), entries.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  std::vector<double> sorted;
  for (const auto &entry : entries)
  {
    sorted.push_back(entry.second);
  }
  return sorted;
}

double GlobalSumSquares(MPI_Comm comm, const Vector &v)
{
  double sum = v * v;
  Mpi::GlobalSum(1, &sum, comm);
  return sum;
}

// Complete a mesh modification: update the mesh and the finite element spaces.
void UpdateSetup(Mesh &mesh, FiniteElementSpaceHierarchy &nd_fespaces,
                 FiniteElementSpaceHierarchy &rt_fespaces)
{
  mesh.Update();
  for (auto *fespaces : {&nd_fespaces, &rt_fespaces})
  {
    fespaces->GetFinestFESpace().Get().Update(false);
    fespaces->GetFinestFESpace().Update();
  }
}

}  // namespace

TEST_CASE("Broken space error estimators (nonconforming)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {2})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON},
      {mfem::Element::HEXAHEDRON})));
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeCrackedCubeMesh(4, type);
  auto cut = CutMesh(smesh);
  smesh.EnsureNCMesh(true);
  cut.EnsureNCMesh(true);
  auto part = Partition(smesh, Mpi::Size(comm));
  auto cut_part = Partition(cut, Mpi::Size(comm));
  EstimatorSetup uncut_setup(comm, smesh, part, order, material, periodic);
  EstimatorSetup cut_setup(comm, cut, cut_part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};

  // Sides are computed before the refinement (as by an estimator in an adaptive loop).
  uncut_setup.mesh.GetCrackSides(attr_list);

  SECTION("Equivalence with a cut mesh")
  {
    // Refinement which is the same on both sides of the interior boundary, and ends on it
    // (hanging entities on the interior boundary and away from it).
    for (auto *setup : {&uncut_setup, &cut_setup})
    {
      RefineWhere(setup->mesh, [](const mfem::Vector &c)
                  { return std::abs(c(0) - x_crack) < 0.25 && c(1) < 0.5; });
      UpdateSetup(setup->mesh, setup->nd_fespaces, setup->rt_fespaces);
    }
    REQUIRE(mesh::HasHangingEntities(uncut_setup.mesh.Get()));
    const auto [grad_broken, curl_broken] =
        uncut_setup.Estimate(SmoothE, SmoothB, attr_list);
    const auto [grad_cut, curl_cut] = cut_setup.Estimate(SmoothE, SmoothB, no_attr_list);
    auto Compare = [&](const Vector &a, const Vector &b, const char *what)
    {
      const auto sa = SortByCenter(uncut_setup.mesh, a);
      const auto sb = SortByCenter(cut_setup.mesh, b);
      CHECK(sa.size() == sb.size());  // Not REQUIRE: the reductions below are collective
      double max_diff = 0.0, max_ref = 0.0;
      for (std::size_t i = 0; i < std::min(sa.size(), sb.size()); i++)
      {
        max_diff = std::max(max_diff, std::abs(sa[i] - sb[i]));
        max_ref = std::max(max_ref, std::abs(sb[i]));
      }
      Mpi::GlobalMax(1, &max_diff, comm);
      Mpi::GlobalMax(1, &max_ref, comm);
      INFO(what << ": max. difference " << max_diff << " (max. estimate " << max_ref
                << ")");
      CHECK(max_diff <= 1.0e-8 * max_ref + 1.0e-14);
    };
    Compare(grad_broken, grad_cut, "gradient flux (broken vs. cut)");
    Compare(curl_broken, curl_cut, "curl flux (broken vs. cut)");

    // With multigrid requested, the broken spaces still use Jacobi preconditioning (without
    // a multigrid hierarchy), so the estimates are the same.
    const auto [grad_mg, curl_mg] = uncut_setup.Estimate(SmoothE, SmoothB, attr_list, true);
    CompareEstimates(comm, grad_mg, grad_broken, "gradient flux (multigrid requested)");
    CompareEstimates(comm, curl_mg, curl_broken, "curl flux (multigrid requested)");
  }

  SECTION("Exact recovery of a jump with hanging entities across the interior boundary")
  {
    // Refinement of one side only, then of part of the other side.
    RefineWhere(uncut_setup.mesh, [](const mfem::Vector &c)
                { return c(0) < x_crack && c(0) > 0.25 && c(2) < 0.75; });
    UpdateSetup(uncut_setup.mesh, uncut_setup.nd_fespaces, uncut_setup.rt_fespaces);
    uncut_setup.mesh.GetCrackSides(attr_list);
    RefineWhere(uncut_setup.mesh, [](const mfem::Vector &c)
                { return c(0) > x_crack && c(0) < 0.75 && c(1) < 0.4; });
    UpdateSetup(uncut_setup.mesh, uncut_setup.nd_fespaces, uncut_setup.rt_fespaces);
    REQUIRE(mesh::HasHangingEntities(uncut_setup.mesh.Get()));
    const auto [grad_broken, curl_broken] = uncut_setup.Estimate(JumpE, JumpB, attr_list);
    const auto [grad_cont, curl_cont] = uncut_setup.Estimate(JumpE, JumpB, no_attr_list);
    const double grad_max = GlobalMax(comm, grad_cont),
                 curl_max = GlobalMax(comm, curl_cont);
    CHECK(grad_max > 1.0e-4);
    CHECK(curl_max > 1.0e-4);
    CHECK(GlobalMax(comm, grad_broken) < 1.0e-6 * grad_max);
    CHECK(GlobalMax(comm, curl_broken) < 1.0e-6 * curl_max);
  }

  SECTION("Interior boundary sides through rebalancing")
  {
    // Two identical setups, one of which is rebalanced after the refinement.
    if (Mpi::Size(comm) > 1)
    {
      EstimatorSetup other_setup(comm, smesh, part, order, material, periodic);
      other_setup.mesh.GetCrackSides(attr_list);
      for (auto *setup : {&uncut_setup, &other_setup})
      {
        RefineWhere(setup->mesh, [](const mfem::Vector &c)
                    { return c(0) < x_crack && c(0) > 0.25 && c(2) < 0.75; });
        UpdateSetup(setup->mesh, setup->nd_fespaces, setup->rt_fespaces);
        setup->mesh.GetCrackSides(attr_list);
        RefineWhere(setup->mesh, [](const mfem::Vector &c)
                    { return c(0) > x_crack && c(0) < 0.75 && c(1) < 0.4; });
        if (setup == &uncut_setup)
        {
          setup->mesh.Get().Rebalance();
        }
        UpdateSetup(setup->mesh, setup->nd_fespaces, setup->rt_fespaces);
      }
      const auto [grad_reb, curl_reb] = uncut_setup.Estimate(SmoothE, SmoothB, attr_list);
      const auto [grad_ref, curl_ref] = other_setup.Estimate(SmoothE, SmoothB, attr_list);
      const auto [grad_cont, curl_cont] =
          other_setup.Estimate(SmoothE, SmoothB, no_attr_list);
      CHECK_THAT(GlobalSumSquares(comm, grad_reb),
                 WithinRel(GlobalSumSquares(comm, grad_ref), 1.0e-8));
      CHECK_THAT(GlobalSumSquares(comm, curl_reb),
                 WithinRel(GlobalSumSquares(comm, curl_ref), 1.0e-8));
      CHECK(std::abs(GlobalSumSquares(comm, grad_cont) - GlobalSumSquares(comm, grad_ref)) >
            1.0e-3 * GlobalSumSquares(comm, grad_ref));
    }
  }
}

TEST_CASE("Broken space error estimators (nonconforming input mesh)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // A nonconforming input mesh, refined before the simulation, with pyramids or with
  // anisotropic refinements, whose interior boundary sides are inherited from those of its
  // root elements. With the same refinement on both sides of the interior boundary, the
  // estimates with the broken spaces are those of the cut mesh refined in the same way.
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::PYRAMID, mfem::Element::HEXAHEDRON, mfem::Element::TETRAHEDRON},
      {mfem::Element::PYRAMID, mfem::Element::HEXAHEDRON})));
  CAPTURE(type);
  constexpr int order = 1;
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  // Two levels of refinement of the elements touching the interior boundary (for y < 0.5),
  // anisotropic (normal to it) for the mesh of hexahedra, and of the tetrahedral children
  // of the pyramids. The refinement is the same on both sides of the interior boundary (the
  // estimates differ where only one side is refined). MFEM does not refine meshes with
  // pyramids and nodes, so the meshes are refined before creating the setups.
  auto smesh = MakeCrackedCubeMesh(4, type);
  auto cut = CutMesh(smesh);
  for (auto *m : {&smesh, &cut})
  {
    m->EnsureNCMesh(true);
    for (int level = 0; level < 2; level++)
    {
      mfem::Array<mfem::Refinement> refs;
      mfem::Array<int> v;
      mfem::Vector c;
      for (int e = 0; e < m->GetNE(); e++)
      {
        m->GetElementCenter(e, c);
        m->GetElementVertices(e, v);
        if (c(1) < 0.5 &&
            std::any_of(v.begin(), v.end(), [&](int i)
                        { return std::abs(m->GetVertex(i)[0] - x_crack) < 1.0e-12; }))
        {
          refs.Append((type == mfem::Element::HEXAHEDRON)
                          ? mfem::Refinement(e, mfem::Refinement::X)
                          : mfem::Refinement(e));
        }
      }
      m->GeneralRefinement(refs, 1, 0);
    }
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  auto cut_part = Partition(cut, Mpi::Size(comm));
  EstimatorSetup uncut_setup(comm, smesh, part, order, material, periodic);
  EstimatorSetup cut_setup(comm, cut, cut_part, order, material, periodic);
  REQUIRE(mesh::HasHangingEntities(uncut_setup.mesh.Get()));
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};
  int any_split = uncut_setup.mesh.GetCrackSides(attr_list).Any();
  Mpi::GlobalMax(1, &any_split, comm);
  REQUIRE(any_split);

  const auto [grad_broken, curl_broken] = uncut_setup.Estimate(SmoothE, SmoothB, attr_list);
  const auto [grad_cut, curl_cut] = cut_setup.Estimate(SmoothE, SmoothB, no_attr_list);
  auto Compare = [&](const Vector &a, const Vector &b, const char *what)
  {
    const auto sa = SortByCenter(uncut_setup.mesh, a);
    const auto sb = SortByCenter(cut_setup.mesh, b);
    CHECK(sa.size() == sb.size());  // Not REQUIRE: the reductions below are collective
    double max_diff = 0.0, max_ref = 0.0;
    for (std::size_t i = 0; i < std::min(sa.size(), sb.size()); i++)
    {
      max_diff = std::max(max_diff, std::abs(sa[i] - sb[i]));
      max_ref = std::max(max_ref, std::abs(sb[i]));
    }
    Mpi::GlobalMax(1, &max_diff, comm);
    Mpi::GlobalMax(1, &max_ref, comm);
    INFO(what << ": max. difference " << max_diff << " (max. estimate " << max_ref << ")");
    CHECK(max_diff <= 1.0e-8 * max_ref + 1.0e-14);
  };
  Compare(grad_broken, grad_cut, "gradient flux (broken vs. cut)");
  Compare(curl_broken, curl_cut, "curl flux (broken vs. cut)");
}

TEST_CASE("Broken space error estimators (saved nonconforming mesh)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // A nonconforming mesh refined in a previous simulation, saved and loaded as for a
  // restart: the interior boundary sides are inherited from the root elements of its
  // refinement hierarchy.
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {1})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON},
      {mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON})));
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeCrackedCubeMesh(4, type);
  smesh.EnsureNCMesh(true);
  auto part = Partition(smesh, Mpi::Size(comm));
  EstimatorSetup setup(comm, smesh, part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};
  setup.mesh.GetCrackSides(attr_list);

  // Two levels of refinement: of one side, then across the interior boundary.
  RefineWhere(setup.mesh, [](const mfem::Vector &c)
              { return c(0) < x_crack && c(0) > 0.25 && c(2) < 0.75; });
  UpdateSetup(setup.mesh, setup.nd_fespaces, setup.rt_fespaces);
  setup.mesh.GetCrackSides(attr_list);
  RefineWhere(setup.mesh, [](const mfem::Vector &c)
              { return std::abs(c(0) - x_crack) < 0.2 && c(1) < 0.4; });
  UpdateSetup(setup.mesh, setup.nd_fespaces, setup.rt_fespaces);
  REQUIRE(mesh::HasHangingEntities(setup.mesh.Get()));

  // Save the mesh as for config["Model"]["Refinement"]["SaveAdaptMesh"], and load it on all
  // processes.
  std::string saved;
  {
    mfem::ParMesh gmesh(setup.mesh.Get());
    mfem::Array<int> serial_partition(gmesh.GetNE());
    serial_partition = 0;
    gmesh.Rebalance(serial_partition);
    if (Mpi::Root(comm))
    {
      std::ostringstream fo;
      fo.precision(17);
      gmesh.Mesh::Print(fo);
      saved = fo.str();
    }
    int len = static_cast<int>(saved.size());
    Mpi::Broadcast(1, &len, 0, comm);
    saved.resize(len);
    Mpi::Broadcast(len, saved.data(), 0, comm);
  }
  std::istringstream fi(saved);
  mfem::Mesh loaded(fi, 0, 1, false);
  REQUIRE(loaded.Nonconforming());
  auto loaded_part = Partition(loaded, Mpi::Size(comm));
  EstimatorSetup loaded_setup(comm, loaded, loaded_part, order, material, periodic);
  REQUIRE(mesh::HasHangingEntities(loaded_setup.mesh.Get()));

  // The partitioning keeps the elements of the loaded mesh on the processes of the refined
  // one, so that the estimates can be compared locally.
  const auto [grad_ref, curl_ref] = setup.Estimate(SmoothE, SmoothB, attr_list);
  const auto [grad_loaded, curl_loaded] =
      loaded_setup.Estimate(SmoothE, SmoothB, attr_list);
  const auto [grad_cont, curl_cont] = loaded_setup.Estimate(SmoothE, SmoothB, no_attr_list);
  auto Compare = [&](const Vector &a, const Vector &b, const char *what)
  {
    const auto sa = SortByCenter(loaded_setup.mesh, a);
    const auto sb = SortByCenter(setup.mesh, b);
    CHECK(sa.size() == sb.size());  // Not REQUIRE: the reductions below are collective
    double max_diff = 0.0, max_ref = 0.0;
    for (std::size_t i = 0; i < std::min(sa.size(), sb.size()); i++)
    {
      max_diff = std::max(max_diff, std::abs(sa[i] - sb[i]));
      max_ref = std::max(max_ref, std::abs(sb[i]));
    }
    Mpi::GlobalMax(1, &max_diff, comm);
    Mpi::GlobalMax(1, &max_ref, comm);
    INFO(what << ": max. difference " << max_diff << " (max. estimate " << max_ref << ")");
    CHECK(max_diff <= 1.0e-8 * max_ref + 1.0e-14);
  };
  Compare(grad_loaded, grad_ref, "gradient flux (loaded vs. refined)");
  Compare(curl_loaded, curl_ref, "curl flux (loaded vs. refined)");
  CHECK(std::abs(GlobalSumSquares(comm, grad_cont) - GlobalSumSquares(comm, grad_ref)) >
        1.0e-3 * GlobalSumSquares(comm, grad_ref));
}

TEST_CASE("Broken space error estimators (two interior boundaries)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // Two parallel interior boundaries with a single layer of elements between them. With a
  // nonconforming refinement of part of the layer, the DOFs of hanging entities are
  // constrained by those of both interior boundaries, so the elements of the layer have to
  // read either the original DOFs of both or the copies of both. The recovery of a
  // piecewise constant field with jumps across both boundaries is then exact, independently
  // of the numbering of the elements and of the partitioning.
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {1})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON},
      {mfem::Element::HEXAHEDRON})));
  const bool nonconforming =
      GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {0, 1}, {1})));
  const bool layer_first = GENERATE(false, true);
  const bool swap_ranks =
      GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {0}, {0, 1})));
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto InLayer = [](const mfem::Vector &c) { return c(0) > x_sheet && c(0) < x_crack; };
  auto smesh = MakeCrackedCubeMesh(4, type, 1.0, {x_sheet, x_crack});
  if (layer_first)
  {
    smesh = ReorderElements(smesh, InLayer);
  }
  if (nonconforming)
  {
    smesh.EnsureNCMesh(true);
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  if (swap_ranks)
  {
    for (auto &p : part)
    {
      p = Mpi::Size(comm) - 1 - p;
    }
  }
  EstimatorSetup setup(comm, smesh, part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};
  setup.mesh.GetCrackSides(attr_list);
  if (nonconforming)
  {
    RefineWhere(setup.mesh,
                [&](const mfem::Vector &c) { return InLayer(c) && c(1) < 0.5; });
    UpdateSetup(setup.mesh, setup.nd_fespaces, setup.rt_fespaces);
    REQUIRE(mesh::HasHangingEntities(setup.mesh.Get()));
  }
  const auto [grad_broken, curl_broken] = setup.Estimate(JumpE2, JumpB2, attr_list);
  const auto [grad_cont, curl_cont] = setup.Estimate(JumpE2, JumpB2, no_attr_list);
  const double grad_max = GlobalMax(comm, grad_cont), curl_max = GlobalMax(comm, curl_cont);
  CAPTURE(order, type, nonconforming, layer_first, swap_ranks);
  CHECK(grad_max > 1.0e-4);
  CHECK(curl_max > 1.0e-4);
  CHECK(GlobalMax(comm, grad_broken) < 1.0e-6 * grad_max);
  CHECK(GlobalMax(comm, curl_broken) < 1.0e-6 * curl_max);
}

TEST_CASE("Broken space error estimators (junctions)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // A tunnel through a ground plane: its legs meet the ground plane at junctions of three
  // regions, each of which reads its own version of the DOFs of the junction edges. The
  // recovery of piecewise constant fields with different values in the three regions is
  // exact, also with a nonconforming refinement next to a junction on one side only (with
  // hanging entities constrained by the DOFs of the junction edges).
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {2})));
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON);
  const bool nonconforming = GENERATE(false, true);
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeAirBridgeMesh(4, type, 0.0, 1.0, 0.75);
  if (nonconforming)
  {
    smesh.EnsureNCMesh(true);
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  EstimatorSetup setup(comm, smesh, part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};
  setup.mesh.GetCrackSides(attr_list);
  if (nonconforming)
  {
    // The elements in the tunnel next to the junction x = 0.25, z = 0.25.
    RefineWhere(setup.mesh, [](const mfem::Vector &c)
                { return c(0) > 0.25 && c(0) < 0.5 && c(2) > 0.25 && c(2) < 0.5; });
    UpdateSetup(setup.mesh, setup.nd_fespaces, setup.rt_fespaces);
    REQUIRE(mesh::HasHangingEntities(setup.mesh.Get()));
  }
  const auto [grad_broken, curl_broken] =
      setup.Estimate(JumpETunnel, JumpBTunnel, attr_list);
  const auto [grad_cont, curl_cont] =
      setup.Estimate(JumpETunnel, JumpBTunnel, no_attr_list);
  const double grad_max = GlobalMax(comm, grad_cont), curl_max = GlobalMax(comm, curl_cont);
  CAPTURE(order, type, nonconforming);
  CHECK(grad_max > 1.0e-4);
  CHECK(curl_max > 1.0e-4);
  CHECK(GlobalMax(comm, grad_broken) < 1.0e-6 * grad_max);
  CHECK(GlobalMax(comm, curl_broken) < 1.0e-6 * curl_max);
}

TEST_CASE("Broken space error estimators (partial interior boundary)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // An interior boundary with a free edge (at y = 0.5), where the recovery remains
  // continuous, and a partitioning where some processes do not touch the interior boundary.
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {1})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON},
      {mfem::Element::TETRAHEDRON})));
  const bool nonconforming = GENERATE(false, true);
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;
  constexpr double y_max = 0.5;

  auto smesh = MakeCrackedCubeMesh(4, type, y_max);
  auto cut = CutMesh(smesh, y_max);
  if (nonconforming)
  {
    smesh.EnsureNCMesh(true);
    cut.EnsureNCMesh(true);
  }
  auto PartitionY = [](const mfem::Mesh &mesh, int num_procs)
  {
    std::vector<int> part(mesh.GetNE());
    mfem::Vector c(3);
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      const_cast<mfem::Mesh &>(mesh).GetElementCenter(e, c);
      part[e] = std::min(num_procs - 1, static_cast<int>(c(1) * num_procs));
    }
    return part;
  };
  auto part = PartitionY(smesh, Mpi::Size(comm));
  auto cut_part = PartitionY(cut, Mpi::Size(comm));
  EstimatorSetup uncut_setup(comm, smesh, part, order, material, periodic);
  EstimatorSetup cut_setup(comm, cut, cut_part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};
  if (nonconforming)
  {
    uncut_setup.mesh.GetCrackSides(attr_list);
    auto pred = [](const mfem::Vector &c) { return c(0) < 0.75 && c(1) < 0.75; };
    RefineWhere(uncut_setup.mesh, pred);
    UpdateSetup(uncut_setup.mesh, uncut_setup.nd_fespaces, uncut_setup.rt_fespaces);
    RefineWhere(cut_setup.mesh, pred);
    UpdateSetup(cut_setup.mesh, cut_setup.nd_fespaces, cut_setup.rt_fespaces);
  }
  const auto [grad_broken, curl_broken] = uncut_setup.Estimate(SmoothE, SmoothB, attr_list);
  const auto [grad_cut, curl_cut] = cut_setup.Estimate(SmoothE, SmoothB, no_attr_list);
  auto Compare = [&](const Vector &a, const Vector &b, const char *what)
  {
    const auto sa = SortByCenter(uncut_setup.mesh, a);
    const auto sb = SortByCenter(cut_setup.mesh, b);
    CHECK(sa.size() == sb.size());
    double max_diff = 0.0, max_ref = 0.0;
    for (std::size_t i = 0; i < std::min(sa.size(), sb.size()); i++)
    {
      max_diff = std::max(max_diff, std::abs(sa[i] - sb[i]));
      max_ref = std::max(max_ref, std::abs(sb[i]));
    }
    Mpi::GlobalMax(1, &max_diff, comm);
    Mpi::GlobalMax(1, &max_ref, comm);
    INFO(what << ": max. difference " << max_diff << " (max. estimate " << max_ref << ")");
    CHECK(max_diff <= 1.0e-8 * max_ref + 1.0e-14);
  };
  Compare(grad_broken, grad_cut, "gradient flux (broken vs. cut)");
  Compare(curl_broken, curl_cut, "curl flux (broken vs. cut)");
}

TEST_CASE("Broken space error estimators (2D)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {2})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL},
      {mfem::Element::TRIANGLE})));
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeCrackedCubeMesh(6, type);
  auto cut = CutMesh(smesh);
  auto part = Partition(smesh, Mpi::Size(comm));
  EstimatorSetup2D uncut_setup(comm, smesh, part, order, material, periodic);
  EstimatorSetup2D cut_setup(comm, cut, part, order, material, periodic);
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};

  SECTION("Equivalence with a cut mesh")
  {
    const auto [grad_broken, curl_broken] =
        uncut_setup.Estimate(SmoothE2D, SmoothB2D, attr_list);
    const auto [grad_cut, curl_cut] =
        cut_setup.Estimate(SmoothE2D, SmoothB2D, no_attr_list);
    CompareEstimates(comm, grad_broken, grad_cut, "gradient flux (broken vs. cut)");
    CompareEstimates(comm, curl_broken, curl_cut, "curl flux (broken vs. cut)");
    const auto [grad_cont, curl_cont] =
        uncut_setup.Estimate(SmoothE2D, SmoothB2D, no_attr_list);
    auto diff = grad_cont;
    diff -= grad_broken;
    CHECK(GlobalMax(comm, diff) > 1.0e-3 * GlobalMax(comm, grad_cont));
    diff = curl_cont;
    diff -= curl_broken;
    CHECK(GlobalMax(comm, diff) > 1.0e-3 * GlobalMax(comm, curl_cont));
  }

  SECTION("Exact recovery of a jump")
  {
    const auto [grad_broken, curl_broken] =
        uncut_setup.Estimate(JumpE2D, JumpB2D, attr_list);
    const auto [grad_cont, curl_cont] =
        uncut_setup.Estimate(JumpE2D, JumpB2D, no_attr_list);
    const double grad_max = GlobalMax(comm, grad_cont),
                 curl_max = GlobalMax(comm, curl_cont);
    CHECK(grad_max > 1.0e-4);
    CHECK(curl_max > 1.0e-4);
    CHECK(GlobalMax(comm, grad_broken) < 1.0e-6 * grad_max);
    CHECK(GlobalMax(comm, curl_broken) < 1.0e-6 * curl_max);
  }
}

TEST_CASE("Broken space error estimators (2D nonconforming mesh without history)",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // A mesh refined before its interior boundary sides are computed, as one loaded from a
  // previous simulation: the sides are inherited from the root elements. The
  // refinement is the same on both sides of the interior boundary, for the equivalence with
  // a cut mesh (the limits in y are on element boundaries, so that the triangles on both
  // sides of an interior boundary edge are refined alike).
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE_COPY(from_range(SerialOrParallel<int>(comm, {1, 2}, {1})));
  const auto type = GENERATE_COPY(from_range(SerialOrParallel<mfem::Element::Type>(
      comm, {mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL},
      {mfem::Element::QUADRILATERAL})));
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeCrackedCubeMesh(6, type);
  auto cut = CutMesh(smesh);
  for (auto *m : {&smesh, &cut})
  {
    m->EnsureNCMesh(true);
    for (const auto &[dx, y_max] : {std::pair{0.3, 0.5}, std::pair{0.15, 0.25}})
    {
      mfem::Array<int> marked;
      mfem::Vector c(2);
      for (int e = 0; e < m->GetNE(); e++)
      {
        m->GetElementCenter(e, c);
        if (std::abs(c(0) - x_crack) < dx && c(1) < y_max)
        {
          marked.Append(e);
        }
      }
      m->GeneralRefinement(marked, 1, 0);
    }
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  auto cut_part = Partition(cut, Mpi::Size(comm));
  EstimatorSetup2D uncut_setup(comm, smesh, part, order, material, periodic);
  EstimatorSetup2D cut_setup(comm, cut, cut_part, order, material, periodic);
  REQUIRE(mesh::HasHangingEntities(uncut_setup.mesh.Get()));
  const std::vector<int> attr_list = {crack_attr}, no_attr_list = {};
  const auto [grad_broken, curl_broken] =
      uncut_setup.Estimate(SmoothE2D, SmoothB2D, attr_list);
  const auto [grad_cut, curl_cut] = cut_setup.Estimate(SmoothE2D, SmoothB2D, no_attr_list);
  const auto [grad_cont, curl_cont] =
      uncut_setup.Estimate(SmoothE2D, SmoothB2D, no_attr_list);
  auto Compare = [&](const Vector &a, const Vector &b, const char *what)
  {
    const auto sa = SortByCenter(uncut_setup.mesh, a);
    const auto sb = SortByCenter(cut_setup.mesh, b);
    CHECK(sa.size() == sb.size());  // Not REQUIRE: the reductions below are collective
    double max_diff = 0.0, max_ref = 0.0;
    for (std::size_t i = 0; i < std::min(sa.size(), sb.size()); i++)
    {
      max_diff = std::max(max_diff, std::abs(sa[i] - sb[i]));
      max_ref = std::max(max_ref, std::abs(sb[i]));
    }
    Mpi::GlobalMax(1, &max_diff, comm);
    Mpi::GlobalMax(1, &max_ref, comm);
    INFO(what << ": max. difference " << max_diff << " (max. estimate " << max_ref << ")");
    CHECK(max_diff <= 1.0e-8 * max_ref + 1.0e-14);
  };
  Compare(grad_broken, grad_cut, "gradient flux (broken vs. cut)");
  Compare(curl_broken, curl_cut, "curl flux (broken vs. cut)");
  CHECK(std::abs(GlobalSumSquares(comm, grad_cont) - GlobalSumSquares(comm, grad_broken)) >
        1.0e-3 * GlobalSumSquares(comm, grad_broken));
}

TEST_CASE("Interface dielectric energy on interior boundaries separating fields",
          "[brokenspace][surfacefunctional][Serial][Parallel]")
{
  // On an interior boundary which separates the fields on its two sides (such as a thin
  // metal sheet), the interface energy sums the energies of both sides, as for a mesh cut
  // along the boundary.
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON);
  const int order = GENERATE(1, 2);
  const bool dielectric = GENERATE(false, true);
  fem::DefaultIntegrationOrder::p_trial = order;
  config::MaterialData material;
  material.attributes = {1};
  if (dielectric)
  {
    material.epsilon_r.s = {11.7, 11.7, 11.7};
  }
  config::PeriodicBoundaryData periodic;

  auto smesh = MakeCrackedCubeMesh(4, type);
  auto cut = CutMesh(smesh);
  auto part = Partition(smesh, Mpi::Size(comm));
  auto cut_part = Partition(cut, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  auto cut_mesh = MakeParMesh(comm, cut, cut_part);
  MaterialOperator mat_op({material}, periodic, ProblemType::EIGENMODE, mesh);
  MaterialOperator cut_mat_op({material}, periodic, ProblemType::EIGENMODE, cut_mesh);
  mfem::ND_FECollection nd_fec(order, 3);
  FiniteElementSpace nd_fespace(mesh, &nd_fec), cut_nd_fespace(cut_mesh, &nd_fec);
  auto Project = [](FiniteElementSpace &fespace)
  {
    auto E = std::make_unique<GridFunction>(fespace, true);
    mfem::VectorFunctionCoefficient fr(3, SmoothE), fi(3, JumpE);
    E->Real().ProjectCoefficient(fr);
    E->Imag().ProjectCoefficient(fi);
    E->Real().ExchangeFaceNbrData();  // For the legacy coefficient evaluation
    E->Imag().ExchangeFaceNbrData();
    return E;
  };
  auto E = Project(nd_fespace);
  auto cut_E = Project(cut_nd_fespace);

  const int bdr_attr_max = mesh.Get().bdr_attributes.Max();
  mfem::Array<int> marker(bdr_attr_max), none(bdr_attr_max);
  marker = 0;
  none = 0;
  marker[crack_attr - 1] = 1;
  const double t_i = 2.0e-3, epsilon_i = 10.0;

  // Legacy coefficient integral over the marked boundary elements.
  auto LegacyIntegral = [&](mfem::Coefficient &f, const mfem::ParMesh &pmesh)
  {
    double sum = 0.0;
    for (int be = 0; be < pmesh.GetNBE(); be++)
    {
      if (pmesh.GetBdrAttribute(be) != crack_attr)
      {
        continue;
      }
      auto &T = *const_cast<mfem::ParMesh &>(pmesh).GetBdrElementTransformation(be);
      const auto &ir = mfem::IntRules.Get(T.GetGeometryType(), 2 * order + 2);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
        const auto &ip = ir.IntPoint(q);
        T.SetIntPoint(&ip);
        sum += ip.weight * T.Weight() * f.Eval(T, ip);
      }
    }
    Mpi::GlobalSum(1, &sum, comm);
    return sum;
  };

  for (auto epr_type :
       {InterfaceDielectric::DEFAULT, InterfaceDielectric::MA, InterfaceDielectric::MS})
  {
    CAPTURE(static_cast<int>(epr_type), dielectric);
    SurfaceFunctional sum_sides(mesh, marker, nd_fespace.Get(), mat_op, epr_type, t_i,
                                epsilon_i, &marker);
    SurfaceFunctional average(mesh, marker, nd_fespace.Get(), mat_op, epr_type, t_i,
                              epsilon_i, &none);
    SurfaceFunctional cut_ref(cut_mesh, marker, cut_nd_fespace.Get(), cut_mat_op, epr_type,
                              t_i, epsilon_i);
    REQUIRE(sum_sides.IsValid());
    REQUIRE(cut_ref.IsValid());
    // The constant materials do not depend on the frequency of the fields.
    constexpr double omega = 1.0;
    const double val = sum_sides.Eval(*E, omega), ref = cut_ref.Eval(*cut_E, omega),
                 avg = average.Eval(*E, omega);
    const bool qualifies = (epr_type == InterfaceDielectric::DEFAULT) ||
                           ((epr_type == InterfaceDielectric::MA) != dielectric);
    CAPTURE(val, ref, avg);
    if (qualifies)
    {
      CHECK_THAT(val, WithinRel(ref, 1.0e-10));
      CHECK(std::abs(val - avg) > 1.0e-3 * std::abs(val));
    }
    else
    {
      CHECK(std::abs(val) < 1.0e-14);
      CHECK(std::abs(ref) < 1.0e-14);
    }

    // The legacy coefficient path agrees.
    auto Legacy = [&]() -> std::unique_ptr<mfem::Coefficient>
    {
      switch (epr_type)
      {
        case InterfaceDielectric::DEFAULT:
          return std::make_unique<
              InterfaceDielectricCoefficient<InterfaceDielectric::DEFAULT>>(
              *E, mat_op, t_i, epsilon_i, &marker);
        case InterfaceDielectric::MA:
          return std::make_unique<InterfaceDielectricCoefficient<InterfaceDielectric::MA>>(
              *E, mat_op, t_i, epsilon_i, &marker);
        default:
          return std::make_unique<InterfaceDielectricCoefficient<InterfaceDielectric::MS>>(
              *E, mat_op, t_i, epsilon_i, &marker);
      }
    }();
    const double legacy = LegacyIntegral(*Legacy, mesh.Get());
    CHECK_THAT(legacy, WithinRel(val, 1.0e-8) || WithinAbs(val, 1.0e-14));
  }
}

namespace
{

// Check the entity block Jacobi preconditioner B of the mass matrix M = Pᵀ A_loc P on the
// given space against its definition: each block of B is the inverse of the block of the
// globally assembled M (ParallelAssemble), and with a coefficient which makes every block
// negative definite, B is the inverse diagonal. Also checks that B is SPD, its inverse
// diagonal for the stopping norm is that of Jacobi, the complex application, and that PCG
// converges to the solution in fewer iterations than with Jacobi by the given factor.
// Returns the global number of blocks of a single true DOF and the maximum block size.
std::array<HYPRE_BigInt, 2> CheckEntityBlockJacobi(const FiniteElementSpace &fespace,
                                                   double min_gain)
{
  const auto comm = fespace.GetComm();
  BilinearForm m(fespace);
  m.AddDomainIntegrator<VectorFEMassIntegrator>();
  auto m_loc = m.PartialAssemble();
  ParOperator M(*m_loc, fespace);
  EntityBlockJacobiSolver<Operator> B(*m_loc, fespace);
  B.SetOperator(M);
  const int n = fespace.GetTrueVSize();
  const auto &block_ptr = B.GetBlockOffsets();
  const auto &block_dofs = B.GetBlockDofs();
  REQUIRE(block_dofs.size() == std::size_t(n));
  std::vector<int> block(n, -1);
  HYPRE_BigInt max_size = 0, num_single = 0;
  for (std::size_t b = 0; b + 1 < block_ptr.size(); b++)
  {
    max_size = std::max<HYPRE_BigInt>(max_size, block_ptr[b + 1] - block_ptr[b]);
    num_single += (block_ptr[b + 1] - block_ptr[b] == 1);
    for (int k = block_ptr[b]; k < block_ptr[b + 1]; k++)
    {
      REQUIRE(block[block_dofs[k]] < 0);
      block[block_dofs[k]] = static_cast<int>(b);
    }
  }
  Mpi::GlobalSum(1, &num_single, comm);
  Mpi::GlobalMax(1, &max_size, comm);
  auto MaxAbs = [comm](const Vector &v)
  {
    double max = v.Normlinf();
    Mpi::GlobalMax(1, &max, comm);
    return max;
  };

  // Reference blocks S from the assembled global operator, including the contributions of
  // the elements of other processes, and z = S x (blockwise).
  ParOperator M_glob(*m_loc, fespace);
  mfem::SparseMatrix S;
  M_glob.ParallelAssemble().GetDiag(S);
  std::mt19937 gen(Mpi::Rank(comm) + 1);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  Vector x(n), y(n), z(n), Bx(n), By(n), Bz(n);
  for (int i = 0; i < n; i++)
  {
    x(i) = dist(gen);
    y(i) = dist(gen);
  }
  z = 0.0;
  for (int t = 0; t < n; t++)
  {
    for (int k = S.GetI()[t]; k < S.GetI()[t + 1]; k++)
    {
      if (block[S.GetJ()[k]] == block[t])
      {
        z(t) += S.GetData()[k] * x(S.GetJ()[k]);
      }
    }
  }
  B.Mult(z, Bz);
  Bz -= x;
  INFO("block inverse error " << MaxAbs(Bz) / MaxAbs(x));
  CHECK(MaxAbs(Bz) <= 1.0e-7 * MaxAbs(x));

  // With every block negative definite, B is the inverse diagonal.
  {
    const auto &mesh = fespace.GetMesh();
    MaterialPropertyCoefficient neg_coeff(mesh.MaxCeedAttribute());
    neg_coeff.AddMaterialProperty(mesh.GetCeedAttributes(1), -1.0);
    BilinearForm m_neg(fespace);
    m_neg.AddDomainIntegrator<VectorFEMassIntegrator>(neg_coeff);
    EntityBlockJacobiSolver<Operator> B_neg(*m_neg.PartialAssemble(), fespace);
    B_neg.Mult(x, Bz);
    for (int t = 0; t < n; t++)
    {
      z(t) = x(t) / S(t, t);
      Bz(t) += z(t);
    }
    CHECK(MaxAbs(Bz) <= 1.0e-14 * MaxAbs(z));
  }

  // The preconditioner is symmetric and positive definite, and its inverse diagonal is
  // that of Jacobi.
  B.Mult(x, Bx);
  B.Mult(y, By);
  CHECK_THAT(linalg::Dot(comm, x, By), WithinRel(linalg::Dot(comm, y, Bx), 1.0e-10));
  CHECK(linalg::Dot(comm, x, Bx) > 0.0);
  CHECK(linalg::Dot(comm, y, By) > 0.0);
  JacobiSmoother<Operator> jacobi(comm, 1.0);
  jacobi.SetOperator(M);
  z = B.GetInverseDiagonal();
  z -= *jacobi.GetHostRealScaling();
  CHECK(MaxAbs(z) == 0.0);

  // For complex vectors, the real and imaginary parts are preconditioned separately.
  {
    EntityBlockJacobiSolver<ComplexOperator> Bc(*m_loc, fespace);
    ComplexParOperator Mc(m_loc.get(), nullptr, fespace);
    Bc.SetOperator(Mc);
    ComplexVector xc(n), Bxc(n);
    xc.Real() = x;
    xc.Imag() = y;
    Bc.Mult(xc, Bxc);
    Bxc.Real() -= Bx;
    Bxc.Imag() -= By;
    CHECK(linalg::Norml2(comm, Bxc) <=
          1.0e-14 * std::hypot(linalg::Norml2(comm, Bx), linalg::Norml2(comm, By)));
  }

  // PCG converges to the solution (x, for the right-hand side M x), and in fewer iterations
  // than with Jacobi preconditioning.
  auto Solve = [&](const Solver<Operator> &pc, double tol, const Vector &b, Vector &u)
  {
    CgSolver<Operator> pcg(comm, 0);
    pcg.SetOperator(M);
    pcg.SetPreconditioner(pc);
    pcg.SetRelTol(tol);
    pcg.SetMaxIter(50000);
    u.SetSize(n);
    u = 0.0;
    pcg.Mult(b, u);
    CHECK(pcg.GetConverged());
    return pcg.GetNumIterations();
  };
  Vector Mx(n), u;
  M.Mult(x, Mx);
  Solve(B, 1.0e-10, Mx, u);
  Vector e(u), Me(n);
  e -= x;
  M.Mult(e, Me);
  const double error = std::sqrt(linalg::Dot(comm, e, Me) / linalg::Dot(comm, x, Mx));
  const int its_jac = Solve(jacobi, 1.0e-6, x, u);
  const int its = Solve(B, 1.0e-6, x, u);
  INFO(its << " vs. " << its_jac << " iterations, error " << error);
  CHECK(error < 1.0e-6);
  CHECK(min_gain * its < its_jac);
  return {num_single, max_size};
}

}  // namespace

TEST_CASE("Entity block Jacobi preconditioner",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // The error estimator projections solve with the H(curl) or H(div) mass matrix of a
  // broken space, or of the unbroken space without interior boundaries, also on
  // nonconforming meshes. On the anisotropic mesh, the basis functions of each entity are
  // close to linearly dependent.
  const auto comm = MPI_COMM_WORLD;
  const int order = GENERATE(2, 3);
  const bool nonconforming = GENERATE(false, true);
  const double z_scale = GENERATE(1.0, 1.0e-3);
  fem::DefaultIntegrationOrder::p_trial = order;
  auto smesh = MakeCrackedCubeMesh(4, mfem::Element::TETRAHEDRON);
  smesh.Transform(
      [z_scale](const mfem::Vector &x, mfem::Vector &y)
      {
        y = x;
        y(2) *= z_scale;
      });
  if (nonconforming)
  {
    smesh.EnsureNCMesh(true);
  }
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const std::vector<int> attr_list = {crack_attr};
  if (nonconforming)
  {
    mesh.GetCrackSides(attr_list);
    RefineWhere(mesh, [](const mfem::Vector &c)
                { return std::abs(c(0) - x_crack) < 0.25 && c(1) < 0.5; });
    mesh.Update();
    REQUIRE(mesh::HasHangingEntities(mesh.Get()));
  }
  const bool host =
      !mfem::Device::Allows(mfem::Backend::DEVICE_MASK | mfem::Backend::OMP_MASK);
  mfem::ND_FECollection nd_fec(order, 3);
  mfem::RT_FECollection rt_fec(order - 1, 3);
  for (const mfem::FiniteElementCollection *fec :
       std::vector<const mfem::FiniteElementCollection *>{&nd_fec, &rt_fec})
  {
    FiniteElementSpace base_fespace(mesh, fec);
    FiniteElementSpace fespace(base_fespace, mesh.GetCrackSides(attr_list));
    int max_versions = 1;
    for (int v : fespace.GetBrokenProlongation()->num_versions)
    {
      max_versions = std::max(max_versions, v);
    }
    Mpi::GlobalMax(1, &max_versions, comm);
    REQUIRE(max_versions > 1);
    for (const FiniteElementSpace *space : {&base_fespace, &fespace})
    {
      INFO("order " << order << ", nonconforming " << nonconforming << ", z_scale "
                    << z_scale << ", " << fec->Name() << ", broken " << space->IsBroken());
      CHECK(EntityBlockJacobiSolver<Operator>::Supported(*space) == host);
      if (!host)
      {
        continue;
      }
      const auto [num_single, max_size] =
          CheckEntityBlockJacobi(*space, (z_scale < 1.0) ? 2.0 : 1.1);
      INFO(num_single << " blocks of a single true DOF, maximum block size " << max_size);
      CHECK(max_size == std::max({fec->DofForGeometry(mfem::Geometry::SEGMENT),
                                  fec->DofForGeometry(mfem::Geometry::TRIANGLE),
                                  fec->DofForGeometry(mfem::Geometry::TETRAHEDRON)}));
      if (Mpi::Size(comm) == 1)
      {
        // Every true DOF has an unconstrained local L-DOF.
        CHECK(num_single == 0);
      }
    }
  }

  // At first order, every entity has a single DOF.
  mfem::ND_FECollection nd1_fec(1, 3);
  mfem::RT_FECollection rt0_fec(0, 3);
  CHECK_FALSE(
      EntityBlockJacobiSolver<Operator>::Supported(FiniteElementSpace(mesh, &nd1_fec)));
  CHECK_FALSE(
      EntityBlockJacobiSolver<Operator>::Supported(FiniteElementSpace(mesh, &rt0_fec)));
}

TEST_CASE("Entity block Jacobi preconditioner on prisms and triangles",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  const auto type = GENERATE(mfem::Element::WEDGE, mfem::Element::TRIANGLE);
  const int order = GENERATE(2, 3);
  fem::DefaultIntegrationOrder::p_trial = order;
  auto smesh = MakeCrackedCubeMesh(4, type);
  const int dim = smesh.Dimension();
  auto part = Partition(smesh, Mpi::Size(comm));
  auto mesh = MakeParMesh(comm, smesh, part);
  const std::vector<int> attr_list = {crack_attr};
  const bool host =
      !mfem::Device::Allows(mfem::Backend::DEVICE_MASK | mfem::Backend::OMP_MASK);
  mfem::ND_FECollection nd_fec(order, dim);
  mfem::RT_FECollection rt_fec(order - 1, dim);
  for (const mfem::FiniteElementCollection *fec :
       std::vector<const mfem::FiniteElementCollection *>{&nd_fec, &rt_fec})
  {
    FiniteElementSpace base_fespace(mesh, fec);
    FiniteElementSpace fespace(base_fespace, mesh.GetCrackSides(attr_list));
    for (const FiniteElementSpace *space : {&base_fespace, &fespace})
    {
      INFO("order " << order << ", " << fec->Name() << ", broken " << space->IsBroken());
      CHECK(EntityBlockJacobiSolver<Operator>::Supported(*space) == host);
      if (!host)
      {
        continue;
      }
      const auto [num_single, max_size] = CheckEntityBlockJacobi(*space, 1.1);
      CHECK((Mpi::Size(comm) > 1 || num_single == 0));
      CHECK(max_size <= 30);
    }
  }
}

TEST_CASE("Entity block Jacobi preconditioner supported spaces",
          "[brokenspace][errorestimator][Serial][Parallel]")
{
  // Prisms from fourth order, simplices from fifth order, and meshes with hexahedra,
  // pyramids or quadrilaterals use Jacobi.
  const auto comm = MPI_COMM_WORLD;
  auto Supported = [comm](mfem::Element::Type type, int order)
  {
    auto smesh = MakeCrackedCubeMesh(4, type);
    auto part = Partition(smesh, Mpi::Size(comm));
    auto mesh = MakeParMesh(comm, smesh, part);
    mfem::ND_FECollection nd_fec(order, smesh.Dimension());
    mfem::RT_FECollection rt_fec(order - 1, smesh.Dimension());
    const bool nd =
        EntityBlockJacobiSolver<Operator>::Supported(FiniteElementSpace(mesh, &nd_fec));
    const bool rt =
        EntityBlockJacobiSolver<Operator>::Supported(FiniteElementSpace(mesh, &rt_fec));
    CHECK(nd == rt);
    return nd;
  };
  const bool host =
      !mfem::Device::Allows(mfem::Backend::DEVICE_MASK | mfem::Backend::OMP_MASK);
  CHECK(Supported(mfem::Element::TETRAHEDRON, 3) == host);
  CHECK(Supported(mfem::Element::TETRAHEDRON, 4) == host);
  CHECK(Supported(mfem::Element::TRIANGLE, 4) == host);
  CHECK_FALSE(Supported(mfem::Element::TETRAHEDRON, 5));
  CHECK_FALSE(Supported(mfem::Element::WEDGE, 4));
  CHECK_FALSE(Supported(mfem::Element::HEXAHEDRON, 3));
  CHECK_FALSE(Supported(mfem::Element::PYRAMID, 2));
  CHECK_FALSE(Supported(mfem::Element::QUADRILATERAL, 3));
}

}  // namespace palace
