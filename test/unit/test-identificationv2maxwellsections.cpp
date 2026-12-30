// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// THE SECTIONS SERVED TO A MAXWELL FIELD (lane idv2-wire-mx, commit MX3; contract 3.3;
// rulings WM-R2 QM4, WM-R4, WM-R6): the section pass with the Maxwell integrand on a
// Nedelec field against the electrostatic pass on its potential (MXS-1: a potential and a
// loop), each station's own potentials on a voltage that varies along the run (MXS-2), the
// reading, its scale and the count of WM-R6 (MXS-3). Synthetic, hand-made fixtures only.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "models/identificationv2application.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellsections.hpp"
#include "models/identificationv2maxwellserving.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// THE SYNTHETIC SECTION of the stations' cases (test-identificationv2stations.cpp's
// SectionBuild, written again here): the closed square wall of half-width a drawn
// counterclockwise from (-a, -a), knots every 2a / per_side and at the contacts' ends; the
// own film's contact (group 1) on the right side at y in [0, film], the ground's (group 0)
// on the left at the same heights; rows: group 1's lift, then K modes zero on every
// contact, M-orthonormal; Q of SA, MS, MA fixed symmetric positive matrices.
std::array<double, 2> PerimeterPoint(double a, double s)
{
  s = std::fmod(s, 8.0 * a);
  if (s < 2.0 * a)
  {
    return {-a + s, -a};
  }
  if (s < 4.0 * a)
  {
    return {a, -a + (s - 2.0 * a)};
  }
  if (s < 6.0 * a)
  {
    return {a - (s - 4.0 * a), a};
  }
  return {-a, a - (s - 6.0 * a)};
}

// With `g` > 0 (ruling WM-R12) group `facing_group` (1: the own film's; 0: the ground's)
// holds a contact run on the right side at y in [g - film, g]: the facing sheet's interval
// [x_facing, a]. The SMP (the contact runs' intervals): group 0's [-a, -a / 2] and group
// 1's [0, a] on the own sheet.
StoredBuild SectionBuild(double a, int per_side, int K, double film = 0.1, double g = 0.0,
                         double x_facing = 0.0, int facing_group = 1)
{
  std::set<double> perimeter;
  for (int k = 0; k < 4 * per_side; k++)
  {
    perimeter.insert(2.0 * a * k / per_side);
  }
  std::vector<std::array<double, 3>> contacts = {{3 * a, 3 * a + film, 1.0},
                                                 {7 * a - film, 7 * a, 0.0}};
  if (g > 0.0)
  {
    contacts.push_back({3 * a + g - film, 3 * a + g, static_cast<double>(facing_group)});
  }
  for (const auto &c : contacts)
  {
    perimeter.insert(c[0]);
    perimeter.insert(c[1]);
  }
  StoredBuild b;
  b.row.name = "sec";
  b.row.family = "SECTION";
  b.row.state = "BUILT";
  b.has_arrays = true;
  b.entry = {{"substrate_side", 1},
             {"rep_conductors", nlohmann::json::parse("[[0], [1]]")}};
  b.entry["smp"] = {
      {"R", 1.0},
      {"a", a},
      {"eps_sub", 11.45},
      {"kappa", 0.0},
      {"profile", {{"t", film}}},
      {"layers", nlohmann::json::object()},
      {"groups", {{{"id", 0}, {"kind", "GROUND"}}, {{"id", 1}, {"kind", "OWN"}}}},
      {"own", {{-a, -0.5 * a, "GROUND", 0}, {0.0, a, "OWN", 1}}},
      {"facing", (g > 0.0)
                     ? nlohmann::json{{"g", g},
                                      {"intervals",
                                       {{x_facing, a, facing_group == 1 ? "OWN" : "GROUND",
                                         facing_group}}}}
                     : nlohmann::json(nullptr)}};
  auto &s = b.stored;
  s.wall_dimension = 1;
  s.groups = 2;
  std::vector<double> at;
  for (const double x : perimeter)
  {
    const auto p = PerimeterPoint(a, x);
    s.X.insert(s.X.end(), p.begin(), p.end());
    at.push_back(x);
    int g = -1;
    for (const auto &c : contacts)
    {
      g = (x >= c[0] && x <= c[1]) ? static_cast<int>(c[2]) : g;
    }
    s.group.push_back(g);
  }
  const std::size_t n = s.group.size();
  for (std::size_t k = 0; k < n; k++)
  {
    s.cells.insert(s.cells.end(), {static_cast<int>(k), static_cast<int>((k + 1) % n)});
  }
  for (std::size_t k = 0; k < n; k++)
  {
    s.rows.push_back((s.group[k] == 1)   ? 1.0
                     : (s.group[k] == 0) ? 0.0
                                         : (s.X[2 * k] + a) / (2 * a));
  }
  s.row_kind = {StoredRowKind::kLift};
  s.row_group = {1};
  std::vector<std::vector<double>> modes;
  for (int k = 1; modes.size() < static_cast<std::size_t>(K); k++)
  {
    std::vector<double> v(n, 0.0);
    for (std::size_t i = 0; i < n; i++)
    {
      v[i] = (s.group[i] < 0) ? std::sin(k * M_PI * at[i] / (8 * a)) : 0.0;
    }
    for (const auto &u : modes)
    {
      const auto Mu = WallMassProduct(s, u);
      const double c = std::inner_product(v.begin(), v.end(), Mu.begin(), 0.0);
      for (std::size_t i = 0; i < n; i++)
      {
        v[i] -= c * u[i];
      }
    }
    const auto Mv = WallMassProduct(s, v);
    const double norm = std::sqrt(std::inner_product(v.begin(), v.end(), Mv.begin(), 0.0));
    for (auto &x : v)
    {
      x /= norm;
    }
    modes.push_back(v);
    s.rows.insert(s.rows.end(), v.begin(), v.end());
    s.row_kind.push_back(StoredRowKind::kMode);
    s.row_group.push_back(-1);
  }
  const std::size_t R = 1 + K;
  for (const auto &[type, scale] :
       {std::pair{"SA", 1.0e-18}, std::pair{"MS", 2.0e-18}, std::pair{"MA", 5.0e-19}})
  {
    std::vector<double> Q(R * R);
    for (std::size_t i = 0; i < R; i++)
    {
      for (std::size_t j = 0; j < R; j++)
      {
        Q[i * R + j] = scale * ((i == j ? 2.0 + i : 0.0) +
                                0.25 / (1.0 + std::abs(double(i) - double(j))));
      }
    }
    s.responses.push_back({0, type, Q, std::nullopt});
  }
  b.prepared = PrepareStoredEntry(s);
  return b;
}

// The device box [0, 20] x [-8, 8] x [-8, 8] um in cubes of 2 um, six tetrahedra each.
mfem::Mesh Box()
{
  auto box =
      mfem::Mesh::MakeCartesian3D(10, 8, 8, mfem::Element::TETRAHEDRON, 20.0, 16.0, 16.0);
  for (int v = 0; v < box.GetNV(); v++)
  {
    double *x = box.GetVertex(v);
    x[1] -= 8.0;
    x[2] -= 8.0;
  }
  return box;
}

using Field = std::function<double(const mfem::Vector &)>;
using VectorField = std::function<void(const mfem::Vector &, mfem::Vector &)>;

// A potential V written into H1 of `order` on closed uniform nodes (a polynomial of degree
// <= order with dyadic coefficients: exact at every node) and the Maxwell field E = -grad V
// in Nedelec of `order` (the discrete gradient: exact) plus `loop` projected (null: none).
struct TestFields
{
  mfem::H1_FECollection h1c;
  mfem::ND_FECollection ndc;
  mfem::ParFiniteElementSpace h1, nd;
  mfem::ParGridFunction V, E;
  TestFields(mfem::ParMesh &mesh, int order, const Field &v, const VectorField &loop = {})
    : h1c(order, 3, mfem::BasisType::ClosedUniform), ndc(order, 3), h1(&mesh, &h1c),
      nd(&mesh, &ndc), V(&h1), E(&nd)
  {
    mfem::FunctionCoefficient c(v);
    V.ProjectCoefficient(c);
    mfem::ParDiscreteLinearOperator grad(&h1, &nd);
    grad.AddDomainInterpolator(new mfem::GradientInterpolator());
    grad.Assemble();
    grad.Finalize();
    grad.Mult(V, E);
    E *= -1.0;
    if (loop)
    {
      mfem::VectorFunctionCoefficient l(3, loop);
      mfem::ParGridFunction X(&nd);
      X.ProjectCoefficient(l);
      E += X;
    }
  }
};

constexpr double kHalfWidth = 3.0, kFilm = 0.1;

// A straight stretch along x on the line (y, z), its span [1, 19] um.
SectionStretch Stretch(std::int64_t owner, double y, double z, int metal, int substrate)
{
  SectionStretch s;
  s.owner = owner;
  s.build = "sec";
  s.polyline = {0.0, y, z, 20.0, y, z};
  s.xi0 = 1.0;
  s.xi1 = 19.0;
  s.metal_side = metal;
  s.substrate_side = substrate;
  return s;
}

// One section pass on `mesh` (um; R = 1 um): the owner blocks, the stations, each stretch's
// group points at its first station's placed contacts (group 0 at (-a, film / 2), group 1
// at (a, film / 2): the electrostatic pass's probes), then the electrostatic pass on V or
// (`maxwell`) the Maxwell pass on the parts {E, im} (im null: none) with the integrand.
struct SectionRun
{
  std::vector<int> blocks;
  std::vector<SectionStretch> stretches;
  std::vector<StretchStations> stations;
  std::vector<StretchApplication> apps;
  MaxwellSectionState state;
};
SectionRun Run(mfem::ParMesh &mesh, std::vector<SectionStretch> stretches,
               const HeldEntries &held, const TestFields &f, int order, bool maxwell,
               double t_um = 0.0,
               const std::function<void(SectionIntegrand &)> &extend = {},
               const mfem::ParGridFunction *im = nullptr)
{
  SectionRun run;
  run.state.t_um = t_um;  // the readable contacts' 2 t (WM-R12 (1))
  const double R = 1.0, tau = kInFaceToleranceOverR * R;
  run.blocks = OwnerBlocks(StretchWork(stretches, R), Mpi::Size(mesh.GetComm()));
  run.stations = StationsOnMesh(mesh, stretches, run.blocks, order, 1.0, tau);
  for (std::size_t i = 0; i < stretches.size(); i++)
  {
    auto &s = stretches[i];
    if (run.stations[i].stations.empty())
    {
      continue;
    }
    const int s_z = SectionStationSz(s.substrate_side);  // the walk's one definition (D8)
    const auto frame = FrameOfStation(run.stations[i].stations[0], s.metal_side, s_z);
    for (const double x : {-kHalfWidth, kHalfWidth})
    {
      const double xy[2] = {x, 0.5 * kFilm};
      const auto p = PlacedKnot(frame, xy, 1.0);
      s.group_points.push_back({p[0], p[1], p[2]});
    }
    const auto held_build = held.builds.find(s.build);  // MXS-9's island: unread probes
    while (held_build != held.builds.end() &&
           s.group_points.size() <
               static_cast<std::size_t>(held_build->second.stored.groups))
    {
      s.group_points.push_back(s.group_points.back());
    }
  }
  run.stretches = stretches;
  const StationWalkSettings walk = {tau, kDeltaOutOverR * R, 1.0};
  if (maxwell)
  {
    const std::array<const mfem::ParGridFunction *, 2> parts = {&f.E, im};
    auto integrand = MaxwellSectionIntegrand(run.state);
    if (extend)
    {
      extend(integrand);  // MXS-8: the walk's extra segments (WM-R28)
    }
    run.apps = ApplySectionsAtStations(mesh, run.stretches, run.blocks, run.stations, held,
                                       parts, {}, walk, integrand);
  }
  else
  {
    const std::array<const mfem::ParGridFunction *, 1> fields = {&f.V};
    const std::array<double, 1> excitation = {1.0};
    run.apps = ApplySectionsAtStations(mesh, run.stretches, run.blocks, run.stations, held,
                                       fields, excitation, walk);
  }
  return run;
}

// The x component of a station frame's normal x up (the wall's counterclockwise sense).
double NormalCrossUp(const SectionStretch &s, const Station &station)
{
  const auto frame =
      FrameOfStation(station, s.metal_side, SectionStationSz(s.substrate_side));
  return frame.normal[1] * frame.up[2] - frame.normal[2] * frame.up[1];
}

void Report(const char *what, double value)
{
  if (std::getenv("IDENTV2_MX_REPORT") && Mpi::Root(MPI_COMM_WORLD))
  {
    std::printf("MX-REPORT %s %.6e\n", what, value);
  }
}

// W: constant on both contacts (y = +-a) and at the probes, varying around the wall.
double W(const mfem::Vector &x)
{
  return 0.5 + 0.25 * x(1) + (x(1) * x(1) - 9.0) * (0.125 + 0.0625 * x(2));
}

// MXS-9's sections (ruling WM-R33): SectionBuild with a facing sheet at g (group 1's
// interval [x_facing, a]) and, with `island`, a third group's interval on the facing sheet
// (kind OTHER, no wall contact; its lift 1/4 on the wall's free knots); with `own_x1` < a,
// group 1's own interval cut to [0, own_x1] and its own contact knots freed (its one wall
// contact the facing one: a sliver where a - x_facing is not above 2 t).
StoredBuild FootBuild(double g, double x_facing, std::array<double, 2> island,
                      double own_x1 = kHalfWidth)
{
  auto b = SectionBuild(kHalfWidth, 6, 6, kFilm, g, x_facing, 1);
  auto &s = b.stored;
  auto &smp = b.entry["smp"];
  const std::size_t n = s.group.size();
  if (own_x1 < kHalfWidth)
  {
    smp["own"][1][1] = own_x1;
    for (std::size_t i = 0; i < n; i++)
    {
      s.group[i] = (s.group[i] == 1 && s.X[2 * i + 1] < 0.5 * g) ? -1 : s.group[i];
    }
  }
  if (island[1] > island[0])
  {
    b.entry["rep_conductors"] = nlohmann::json::parse("[[0], [1], [2]]");
    smp["groups"].push_back({{"id", 2}, {"kind", "OTHER"}});
    auto &intervals = smp["facing"]["intervals"];
    intervals.insert(intervals.begin(),
                     nlohmann::json::array({island[0], island[1], "OTHER", 2}));
    s.groups = 3;
    for (std::size_t i = 0; i < n; i++)
    {
      s.rows.push_back(s.group[i] < 0 ? 0.25 : 0.0);
    }
    s.row_kind.push_back(StoredRowKind::kLift);
    s.row_group.push_back(2);
    const std::size_t R = s.row_kind.size();
    for (auto &r : s.responses)  // SectionBuild's form over the R rows
    {
      const double scale = r.Q[0] / 2.25;
      r.Q.assign(R * R, 0.0);
      for (std::size_t i = 0; i < R; i++)
      {
        for (std::size_t j = 0; j < R; j++)
        {
          r.Q[i * R + j] = scale * ((i == j ? 2.0 + i : 0.0) +
                                    0.25 / (1.0 + std::abs(double(i) - double(j))));
        }
      }
    }
  }
  b.prepared = PrepareStoredEntry(s);
  return b;
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell sections: MXS-1 a potential and a loop",
          "[identificationv2][Serial][Parallel]")
{
  // V = W + (y^2 - 9) x / 32 (constant on both contacts and at the probes; varying around
  // the wall and along the run), p = 3; its Nedelec gradient plus a rigid rotation c (0,
  // -z, y) about the stretches' line (curl 2 c e_x), on two stretches (metal and substrate
  // sides +1 and -1). THE MAXWELL PASS = THE ELECTROSTATIC PASS ON V: every station's
  // K-vector (relative to its largest) and the sums within 1e-12; the Im part (null) 0. THE
  // ROTATION ALONE: each station's misclosure = -8 c a^2 (n x u)_x within 1e-12 and, after
  // the spread by arc length, no potential: K-vectors within 1e-12 of 8 c a^2.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild(kHalfWidth, 6, 6, kFilm));
  REQUIRE(held.builds.at("sec").prepared.accepted);
  const std::vector<SectionStretch> stretches = {Stretch(0, 0.0, 0.0, 1, 1),
                                                 Stretch(6, 0.0, 0.0, -1, -1)};
  const int p = 3;
  const double c = 0.0625, M0 = 8.0 * c * kHalfWidth * kHalfWidth;
  const Field V = [](const mfem::Vector &x)
  { return W(x) + 0.03125 * (x(1) * x(1) - 9.0) * x(0); };
  const VectorField loop = [c](const mfem::Vector &x, mfem::Vector &e)
  {
    e.SetSize(3);
    e(0) = 0.0;
    e(1) = -c * x(2);
    e(2) = c * x(1);
  };
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields both(mesh, p, V, loop);
  const TestFields rotation(mesh, p, [](const mfem::Vector &) { return 0.0; }, loop);
  const auto es = Run(mesh, stretches, held, both, p, false);
  const auto mx = Run(mesh, stretches, held, both, p, true);
  const auto rot = Run(mesh, stretches, held, rotation, p, true);
  REQUIRE(es.apps.size() == mx.apps.size());
  REQUIRE(rot.apps.size() == mx.apps.size());
  double worst = 0.0, worst_sum = 0.0, worst_m = 0.0, worst_loop = 0.0, served = 0.0;
  for (std::size_t ai = 0; ai < mx.apps.size(); ai++)
  {
    const auto &e = es.apps[ai], &m = mx.apps[ai], &r = rot.apps[ai];
    REQUIRE(e.fallback.empty());
    REQUIRE(m.groups.size() == 2);
    CHECK_FALSE(m.groups[0].conductors);
    const auto &s = mx.stretches[m.stretch];
    const auto &st = mx.stations[m.stretch].stations;
    for (std::size_t j = 0; j < st.size(); j++)
    {
      const auto &a = e.stations[j].fields[0].amplitudes;
      const auto &b = m.stations[j].fields[0].amplitudes;
      REQUIRE(a.size() == b.size());
      double scale = 0.0;
      for (const double x : a)
      {
        scale = std::max(scale, std::abs(x));
      }
      for (std::size_t k = 0; k < a.size(); k++)
      {
        worst = std::max(worst, std::abs(a[k] - b[k]) / scale);
      }
      for (const double x : m.stations[j].fields[1].amplitudes)
      {
        CHECK(x == 0.0);
      }
      const double M = -M0 * NormalCrossUp(s, st[j]);
      worst_m =
          std::max(worst_m, std::abs(rot.state.reads[ai][j][0].misclosure[0] - M) / M0);
      for (const double x : r.stations[j].fields[0].amplitudes)
      {
        worst_loop = std::max(worst_loop, std::abs(x) / M0);
      }
      served += 1.0;
    }
    for (int set = 0; set < 2; set++)
    {
      REQUIRE(m.sums[0][set].size() == e.sums[0][set].size());
      for (std::size_t t = 0; t < e.sums[0][set].size(); t++)
      {
        const double x = e.sums[0][set][t].energy;
        worst_sum = std::max(worst_sum, std::abs(m.sums[0][set][t].energy - x) / x);
      }
      for (const auto &t : m.sums[1][set])
      {
        CHECK(t.energy == 0.0);
      }
    }
  }
  Mpi::GlobalSum(1, &served, MPI_COMM_WORLD);
  CHECK(served == 2.0 * 10.0 * (2 * p + 3));
  CHECK(worst <= 1.0e-12);
  CHECK(worst_sum <= 1.0e-12);
  CHECK(worst_m <= 1.0e-12);
  CHECK(worst_loop <= 1.0e-12);
  Report("mxs1-k-vector", worst);
  Report("mxs1-sums", worst_sum);
  Report("mxs1-misclosure", worst_m);
  Report("mxs1-loop-potential", worst_loop);
  // The reading of the gradient (no departure at a contact): served, the sums unchanged.
  auto apps = mx.apps;
  const auto scale = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                           nullptr, 1, MPI_COMM_WORLD);
  REQUIRE(scale.size() == 1u);
  CHECK(std::abs(scale[0].scale - 1.5) <= 1.0e-12 * 1.5);
  for (std::size_t ai = 0; ai < apps.size(); ai++)
  {
    CHECK_FALSE(apps[ai].groups[0].conductors);
    CHECK(apps[ai].sums[0][0].size() == mx.apps[ai].sums[0][0].size());
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-2 each station its own potentials",
          "[identificationv2][Serial][Parallel]")
{
  // V = (1 + beta x) W, beta = 1 / 16 per um: the run's conductor voltage grows linearly
  // along the run (a standing wave's slope; 1.0625 to 2.1875 times W's over the span), p =
  // 4. In a station's plane the field is (1 + beta x_j) W's, so (ruling WM-R6) the run's
  // sums = SUM_j w_j (1 + beta x_j)^2 E_j(W) within 1e-12 (E_j(W): the same station under
  // W) and the sections' A_max = max_j (1 + beta x_j) |W_1 - W_0| (|W_1 - W_0| = 1.5)
  // within 1e-12. A RUN-MEAN POTENTIAL (each station's V_ref, the run's mean V_1 - V_ref)
  // moves the sums by more than 0.1 % (0.37 % at the walk's frame since D8, 1e9 x the
  // closed form's bar; the amount printed with IDENTV2_MX_REPORT).
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild(kHalfWidth, 6, 6, kFilm));
  const auto &b = held.builds.at("sec");
  const std::vector<SectionStretch> stretches = {Stretch(0, 0.0, 0.0, 1, 1),
                                                 Stretch(6, 0.0, 0.0, -1, -1)};
  const int p = 4;
  const double beta = 0.0625;
  const Field V = [beta](const mfem::Vector &x) { return (1.0 + beta * x(0)) * W(x); };
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields fw(mesh, p, W), fv(mesh, p, V);
  const auto mw = Run(mesh, stretches, held, fw, p, true);
  const auto mv = Run(mesh, stretches, held, fv, p, true);
  double worst = 0.0, mean_route = std::numeric_limits<double>::infinity(), amax = 0.0;
  for (std::size_t ai = 0; ai < mv.apps.size(); ai++)
  {
    const auto &app = mv.apps[ai];
    const auto &st = mv.stations[app.stretch].stations;
    std::array<std::vector<double>, 2> closed, mean;
    double alpha = 0.0;
    for (std::size_t j = 0; j < st.size(); j++)
    {
      const auto &V_j = mv.state.reads[ai][j][0].potential[0];
      alpha += (V_j[1] - V_j[0]) / static_cast<double>(st.size());
      amax = std::max(amax, (1.0 + beta * st[j].point[0]) * 1.5);
    }
    for (std::size_t j = 0; j < st.size(); j++)
    {
      const double f = 1.0 + beta * st[j].point[0];
      const auto &E_w = mw.apps[ai].stations[j].fields[0].energies;
      const auto &V_j = mv.state.reads[ai][j][0].potential[0];
      const std::vector<double> run_mean = {V_j[0], V_j[0] + alpha};
      // Q3 (ruling WR-R58): the station's load is emptied once its K-vector is formed: the
      // run-mean K-vector by the projection's linearity in (load, potentials) jointly,
      // K(b, V_mean) = K(b, V_j) + K(0, V_mean) - K(0, V_j), K(b, V_j) the walk's.
      CHECK(app.stations[j].fields[0].load.empty());
      const std::vector<double> zero(b.stored.group.size(), 0.0);
      const auto k_mean = ProjectWallLoad(b.stored, b.prepared, zero, run_mean);
      const auto k_own = ProjectWallLoad(b.stored, b.prepared, zero, V_j);
      auto a = app.stations[j].fields[0].amplitudes;
      REQUIRE(a.size() == k_mean.size());
      for (std::size_t k = 0; k < a.size(); k++)
      {
        a[k] += k_mean[k] - k_own[k];
      }
      const auto E_mean = OwnedSlotEnergies(b.stored, a, std::vector<int>{0});
      auto &c = closed[st[j].set];
      auto &m = mean[st[j].set];
      c.resize(E_w.size(), 0.0);
      m.resize(E_w.size(), 0.0);
      for (std::size_t t = 0; t < E_w.size(); t++)
      {
        c[t] += st[j].weight * f * f * E_w[t].energy;
        m[t] += st[j].weight * E_mean[t].energy;
      }
    }
    for (int set = 0; set < 2; set++)
    {
      REQUIRE(app.sums[0][set].size() == closed[set].size());
      for (std::size_t t = 0; t < closed[set].size(); t++)
      {
        const double x = app.sums[0][set][t].energy;
        worst = std::max(worst, std::abs(x - closed[set][t]) / closed[set][t]);
        mean_route = std::min(mean_route, std::abs(mean[set][t] - x) / x);
      }
    }
  }
  Mpi::GlobalMax(1, &worst, MPI_COMM_WORLD);
  Mpi::GlobalMax(1, &amax, MPI_COMM_WORLD);
  Mpi::GlobalMin(1, &mean_route, MPI_COMM_WORLD);
  CHECK(worst <= 1.0e-12);
  CHECK(mean_route > 1.0e-3);
  Report("mxs2-closed-form", worst);
  Report("mxs2-run-mean-potential-smallest-shift", mean_route);
  auto apps = mv.apps;
  const auto scale = FinishMaxwellSections(mv.state, apps, mv.stretches, mv.stations,
                                           nullptr, 1, MPI_COMM_WORLD);
  CHECK(std::abs(scale[0].sections - amax) <= 1.0e-12 * amax);
  CHECK(scale[0].scale == scale[0].sections);
  CHECK(scale[0].stricter == 0.0);
  // A RUN'S MISCLOSURE OVER ITS STATIONS' OWN SCALES (MINOR-5 of the re-check): each
  // station's over its own wall's scale, the run's the largest: two stations set by hand
  // (|m| 5 over 10 and 1 over 1: 1.0; over the other's scale 0.5 or 5), the others none.
  auto own = mv.state;
  auto own_apps = mv.apps;
  std::vector<MaxwellRunCheck> rows;
  std::int64_t run = -1;
  for (std::size_t ai = 0; ai < own_apps.size() && ai < own.reads.size(); ai++)
  {
    for (std::size_t j = 0; j < own.reads[ai].size(); j++)
    {
      auto &rd = own.reads[ai][j].at(0);
      rd.contact_scale = (run < 0 && j < 2) ? ((j == 0) ? 10.0 : 1.0) : 0.0;
      rd.misclosure =
          (j == 0) ? std::array<double, 2>{3.0, 4.0} : std::array<double, 2>{0.6, 0.8};
    }
    run = (run < 0 && own.reads[ai].size() >= 2)
              ? mv.stretches.at(own_apps[ai].stretch).owner
              : run;
  }
  FinishMaxwellSections(own, own_apps, mv.stretches, mv.stations, nullptr, 1,
                        MPI_COMM_WORLD, &rows);
  int checked = 0;
  for (const auto &row : rows)
  {
    CHECK((row.run != run || row.misclosure_own == 1.0));
    checked += (row.run == run) ? 1 : 0;
  }
  Mpi::GlobalSum(1, &checked, MPI_COMM_WORLD);
  CHECK(checked >= 1);
  // A FIELD READS AS SERVED ALONE (MAJOR-2 of the re-check): a run outside the field's
  // own pass enters neither its A_max nor its rows nor its counts.
  auto out_apps = mv.apps;
  const std::vector<std::vector<char>> none(out_apps.size(), std::vector<char>(1, 0));
  std::vector<MaxwellRunCheck> out_rows;
  const auto out_scale =
      FinishMaxwellSections(mv.state, out_apps, mv.stretches, mv.stations, nullptr, 1,
                            MPI_COMM_WORLD, &out_rows, none);
  CHECK((out_scale[0].sections == 0.0 && out_rows.empty()));
  CHECK((out_scale[0].contact_runs == 0.0 && out_scale[0].sliver_runs == 0.0));
  const std::vector<std::vector<char>> torn(out_apps.size() + 1, std::vector<char>(1, 1));
  CHECK_THROWS(FinishMaxwellSections(mv.state, out_apps, mv.stretches, mv.stations, nullptr,
                                     1, MPI_COMM_WORLD, nullptr, torn));
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-3 the reading, its scale and the count",
          "[identificationv2][Serial][Parallel]")
{
  // V = W + delta z, p = 3: across each contact (its two knots at the heights 0 and the
  // film's 0.1 um) the potential departs by 0.1 delta from the group's reading at its knot
  // on the sheet plane (WM-R14 Q2), where the device has no metal: THE READING IS ON THE
  // SHEET-PLANE KNOTS ONLY (WM-R25 Q1 (A)): each group's spread 0 (1e-12) and every run
  // served at delta = 2 (the film-height drop 13.3 % of the scale |V_1 - V_0| = 1.5 refused
  // it before) and at delta = 1/4, the sums kept; the every-knot departures (information)
  // still 0.1 delta. THE COUNT (WM-R6): with the 3D pass's
  // A_max 1 and three reads planted on the root at ratios 0.025 (CONDUCTORS by its own
  // A_max, within the bar against the scale 1.5), 0.5 (beyond it) and 0.01 (not
  // CONDUCTORS): 1.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild(kHalfWidth, 6, 6, kFilm));
  const std::vector<SectionStretch> stretches = {Stretch(0, 0.0, 0.0, 1, 1),
                                                 Stretch(6, 0.0, 0.0, -1, -1)};
  const int p = 3;
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  WalkMesh walk(mesh);
  const auto planted = [](double ratio)
  {
    MaxwellPlacementRead r;
    r.fields.resize(1);
    auto &x = r.fields[0].read;
    x.has_reading = true;
    x.reading = ratio;
    x.ratio = ratio;
    return r;
  };
  for (const double delta : {2.0, 0.25})
  {
    CAPTURE(delta);
    const TestFields f(mesh, p,
                       [delta](const mfem::Vector &x) { return W(x) + delta * x(2); });
    const auto mx = Run(mesh, stretches, held, f, p, true);
    auto apps = mx.apps;
    const auto own = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                           nullptr, 1, MPI_COMM_WORLD);
    CHECK(std::abs(own[0].scale - 1.5) <= 1.0e-12 * 1.5);
    const bool conductors = false;  // WM-R25 Q1 (A): the film-height drop is not read
    double worst = 0.0;
    for (const auto &app : apps)
    {
      for (std::size_t part = 0; part < 2; part++)
      {
        CHECK(app.groups[part].conductors == conductors);
        CHECK(app.sums[part][0].empty() == conductors);
        CHECK(app.sums[part][1].empty() == conductors);
      }
      REQUIRE(app.groups[0].spread.size() == 2u);
      for (std::size_t k = 0; k < 2; k++)
      {
        worst = std::max(worst, std::abs(app.groups[0].spread[k]) / (0.1 * delta));
        CHECK(app.groups[1].spread[k] == app.groups[0].spread[k]);  // one, phase-free
      }
    }
    CHECK(worst <= 1.0e-12);
    double film = 0.0;  // the every-knot departures (information): the film-height drop
    for (const auto &reads : mx.state.reads)
    {
      for (const auto &station : reads)
      {
        for (const double d : station.at(0).departure[0])
        {
          film = std::max(film, std::abs(d));
        }
      }
    }
    Mpi::GlobalMax(1, &film, MPI_COMM_WORLD);
    CHECK(std::abs(film - 0.1 * delta) <= 1.0e-12 * delta);
    MaxwellServingState three_d{walk, {}, 0.0, nullptr, {}, {}, {conductors ? 100.0 : 1.0}};
    if (Mpi::Root(MPI_COMM_WORLD) && !conductors)
    {
      three_d.reads = {planted(0.025), planted(0.5), planted(0.01)};
    }
    apps = mx.apps;
    const auto with = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                            &three_d, 1, MPI_COMM_WORLD);
    CHECK(with[0].sections == own[0].sections);
    CHECK(with[0].scale == std::max(own[0].sections, three_d.amax[0]));
    CHECK(with[0].stricter == (conductors ? 0.0 : 1.0));
    for (const auto &app : apps)
    {
      CHECK_FALSE(app.groups[0].conductors);
      CHECK_FALSE(app.sums[0][0].empty());
    }
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-4 the frame at all four pairs of sides",
          "[identificationv2][Serial][Parallel]")
{
  // The wiring lane's D8 (rulings WR-R22, WM-R10): a stored section is canonical (its own
  // substrate at y < 0, its film's contacts at y in [0, film] above it); at a member
  // station the frame's up points AWAY from the member's own substrate, whatever the
  // entry's side. THE PHYSICS, written here and not by the product's rule: V = z, p = 1, on
  // the four pairs (entry substrate side +1 / -1 x member substrate side +1 / -1; the
  // member's substrate along +z for side +1): each contact knot's departure phi - V_k is
  // its placed height less its group's reading, -(member side) (y - y_k) (y_k = 0: the
  // run is read at its knot on its own sheet plane, WM-R14 Q2): the film grows away from
  // the member's substrate. The old rule (s_z = +1 where the member's side is the entry's)
  // gives 2 on the entry-(+1) pairs.
  HeldEntries held;
  for (const int entry : {1, -1})
  {
    StoredBuild b = SectionBuild(kHalfWidth, 6, 6, kFilm);
    const std::string name = (entry == 1) ? "sec" : "sec-";
    b.row.name = name;
    b.entry["substrate_side"] = entry;
    held.builds.emplace(name, std::move(b));
  }
  std::vector<SectionStretch> stretches;
  for (const int entry : {1, -1})
  {
    for (const int member : {1, -1})
    {
      const auto owner = static_cast<std::int64_t>(6 * stretches.size());
      stretches.push_back(Stretch(owner, 0.0, 0.0, 1, member));
      stretches.back().build = (entry == 1) ? "sec" : "sec-";
    }
  }
  const int p = 1;
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields f(mesh, p, [](const mfem::Vector &x) { return x(2); });
  const auto mx = Run(mesh, stretches, held, f, p, true);
  const auto &wall = held.builds.at("sec").stored;
  std::vector<double> y;  // the contact knots' canonical y less their reading's (y = 0)
  for (std::size_t k = 0; k < wall.group.size(); k++)
  {
    if (wall.group[k] >= 0)
    {
      y.push_back(wall.X[2 * k + 1]);
    }
  }
  REQUIRE(y.size() == 4u);
  double worst = 0.0, read = 0.0;
  for (std::size_t ai = 0; ai < mx.apps.size(); ai++)
  {
    const auto &s = mx.stretches[mx.apps[ai].stretch];
    const auto &st = mx.stations[mx.apps[ai].stretch].stations;
    for (std::size_t j = 0; j < st.size(); j++)
    {
      // The station keeps the smallest and largest knot departure (M1 MAJOR-1: not one a
      // knot): those of -side y over the four contact knots.
      const auto &rd = mx.state.reads.at(ai).at(j).at(0);
      const auto &dep = rd.departure[0];
      REQUIRE(rd.knots[0] == y.size());
      CHECK((rd.on_plane[0].empty() && rd.on_plane[1].empty()));  // emptied once read
      double lo = 0.0, hi = 0.0;
      for (std::size_t c = 0; c < y.size(); c++)
      {
        const double d = -s.substrate_side * y[c];
        lo = (c == 0) ? d : std::min(lo, d), hi = (c == 0) ? d : std::max(hi, d);
      }
      worst = std::max({worst, std::abs(dep[0] - lo) / (0.5 * kFilm),
                        std::abs(dep[1] - hi) / (0.5 * kFilm)});
      read += 1.0;
    }
  }
  Mpi::GlobalSum(1, &read, MPI_COMM_WORLD);
  Mpi::GlobalMax(1, &worst, MPI_COMM_WORLD);
  Report("MXS-4 the largest departure error over film / 2", worst);
  CHECK(read == 4.0 * 10.0 * (2 * p + 3));
  CHECK(worst <= 1.0e-12);
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-5 the contact runs of one group",
          "[identificationv2][Serial][Parallel]")
{
  // Rulings WM-R12, WM-R13: group 1 holds its own film's run (y in [0, film]) and a facing
  // run (y in [g - film, g]) on the right side; V = z^2 (p = 2: exact), so that the two
  // runs read different potentials at all four pairs of sides (entry x member substrate
  // side). THE PHYSICS, written here: with the facing interval READABLE (width 2 > 2 t)
  // group 1's potential is the mean of its runs' readings ON THEIR SHEET PLANES (WM-R14 Q2:
  // y = 0 and g), (0 + 2.25) / 2, each run departs by 1.125 and the wall's largest |phi -
  // V_0| is 9: the run is CONDUCTORS (0.125 > 2 %); with a SLIVER (width 0.03 < 2 t = 0.04)
  // the facing run is not read: group 1 reads its own run alone, nothing departs, the run
  // is served and counted CONTACT-SLIVER.
  const double g = 1.5, t = 0.02;
  HeldEntries held;
  for (const int entry : {1, -1})
  {
    for (const double x_facing : {1.0, kHalfWidth - 0.03})
    {
      StoredBuild b = SectionBuild(kHalfWidth, 6, 6, kFilm, g, x_facing);
      b.row.name = fmt::format("sec{}{}", entry, (x_facing < 2.0) ? "-wide" : "-sliver");
      b.entry["substrate_side"] = entry;
      held.builds.emplace(b.row.name, std::move(b));
    }
  }
  std::vector<SectionStretch> stretches;
  for (const int entry : {1, -1})
  {
    for (const int member : {1, -1})
    {
      for (const char *kind : {"-wide", "-sliver"})
      {
        const auto owner = static_cast<std::int64_t>(6 * stretches.size());
        stretches.push_back(Stretch(owner, 0.0, 0.0, 1, member));
        stretches.back().build = fmt::format("sec{}{}", entry, kind);
      }
    }
  }
  const int p = 2;
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields f(mesh, p, [](const mfem::Vector &x) { return x(2) * x(2); });
  auto mx = Run(mesh, stretches, held, f, p, true, t);
  auto apps = mx.apps;
  const auto scales = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                            nullptr, 1, MPI_COMM_WORLD);
  REQUIRE(scales.size() == 1u);
  double wide = 0.0, sliver = 0.0, wrong = 0.0;
  for (std::size_t ai = 0; ai < apps.size(); ai++)
  {
    const bool is_wide = mx.stretches[apps[ai].stretch].build.ends_with("-wide");
    (is_wide ? wide : sliver) += 1.0;
    wrong += (apps[ai].groups.at(0).conductors != is_wide) ? 1.0 : 0.0;
    for (const auto &station : mx.state.reads.at(ai))
    {
      const double expect = is_wide ? 0.125 : 0.0;
      wrong += (std::abs(station.at(0).contact - expect) > 1.0e-12) ? 1.0 : 0.0;
    }
  }
  Mpi::GlobalSum(1, &wide, MPI_COMM_WORLD);
  Mpi::GlobalSum(1, &sliver, MPI_COMM_WORLD);
  Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
  CHECK(wide == 4.0);
  CHECK(sliver == 4.0);
  CHECK(wrong == 0.0);
  CHECK(scales[0].contact_runs == 4.0);
  CHECK(scales[0].sliver_runs == 4.0);
  CHECK(scales[0].largest_passing <= 1.0e-12);
  CHECK(std::abs(scales[0].smallest_refused - 0.125) <= 1.0e-12);
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 Maxwell sections: MXS-6 the per-run rows where each run "
                 "is decided (MXT-12 (a))",
                 "[identificationv2][Serial][Parallel]")
{
  // Rulings WM-R23 (A), WM-R24: FinishMaxwellSections's rows, one a run read (and a run of
  // a word) and field, formed on the run's rank. THE CAUSE IN THE ORDER OF THE BARS:
  // MXS-5's wide runs CONTACT (departure 0.125 over the wall's scale 9; one run's second
  // station planted at 0.5 over a scale of 123: its row reads that station's scale), its
  // slivers served '-' (departure 0); a run whose station pass set CONDUCTORS planted
  // before the finish: DEFECT whatever its numbers; MXS-3's delta = 2 and 1/4 served, the
  // on-plane reading 0 (WM-R25 Q1 (A)), a potential: no misclosure (1e-12 of the scale);
  // a stretch whose build is not held: the application's own word, its numbers NaN. The
  // decisions are the same with and without the rows. Each row names its run (the stretch's
  // owner), build and stretch. Would fail: the order CONTACT before DEFECT, the wall's
  // scale of another station, the reading not over the scale.
  const double g = 1.5, t = 0.02;
  HeldEntries held;
  for (const double x_facing : {1.0, kHalfWidth - 0.03})
  {
    StoredBuild b = SectionBuild(kHalfWidth, 6, 6, kFilm, g, x_facing);
    b.row.name = (x_facing < 2.0) ? "sec-wide" : "sec-sliver";
    held.builds.emplace(b.row.name, std::move(b));
  }
  std::vector<SectionStretch> stretches;
  for (const char *kind : {"sec-wide", "sec-sliver", "sec-wide"})
  {
    stretches.push_back(
        Stretch(static_cast<std::int64_t>(6 * stretches.size()), 0.0, 0.0, 1, 1));
    stretches.back().build = kind;
  }
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  {
    const TestFields f(mesh, 2, [](const mfem::Vector &x) { return x(2) * x(2); });
    auto mx = Run(mesh, stretches, held, f, 2, true, t);
    for (std::size_t ai = 0; ai < mx.apps.size(); ai++)  // PLANTED: stretch 0's 2nd station
    {
      if (mx.apps[ai].stretch == 0 && mx.state.reads.at(ai).size() > 2)
      {
        mx.state.reads[ai][1][0].contact = 0.5,
        mx.state.reads[ai][1][0].contact_scale = 123.0;
      }
    }
    auto apps = mx.apps, plain = mx.apps;
    for (auto &app : apps)  // the third stretch's run: CONDUCTORS by its station pass
    {
      app.groups.at(0).conductors = app.groups.at(0).conductors || app.stretch == 2;
    }
    for (auto &app : plain)
    {
      app.groups.at(0).conductors = app.groups.at(0).conductors || app.stretch == 2;
    }
    std::vector<MaxwellRunCheck> rows;
    FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations, nullptr, 1,
                          MPI_COMM_WORLD, &rows);
    FinishMaxwellSections(mx.state, plain, mx.stretches, mx.stations, nullptr, 1,
                          MPI_COMM_WORLD);
    double count = static_cast<double>(rows.size()), wrong = 0.0;
    for (std::size_t ai = 0; ai < apps.size(); ai++)
    {
      wrong +=
          (apps[ai].groups[0].conductors != plain[ai].groups[0].conductors) ? 1.0 : 0.0;
    }
    REQUIRE(rows.size() == apps.size());
    for (std::size_t i = 0; i < rows.size(); i++)
    {
      const auto &x = rows[i];
      const auto &s = mx.stretches.at(apps[i].stretch);
      CAPTURE(x.run, x.cause, x.contact, x.wall_scale);
      const std::size_t k = apps[i].stretch;
      const char *cause = (k == 2) ? "DEFECT" : (k == 0) ? "CONTACT" : "-";
      wrong +=
          (x.cause != cause || x.field != 0 || x.run != s.owner || x.build != s.build ||
           x.polyline != s.polyline || x.xi0 != s.xi0 || x.xi1 != s.xi1)
              ? 1.0
              : 0.0;
      const double contact = (k == 1) ? 0.0 : (k == 0) ? 0.5 : 0.125;
      const double wall = (k == 0) ? 123.0 : 9.0;  // the planted station's own scale
      wrong += (std::abs(x.contact - contact) > 1.0e-12 ||
                std::abs(x.wall_scale - wall) > 1.0e-12 * wall || !std::isfinite(x.reading))
                   ? 1.0
                   : 0.0;
    }
    Mpi::GlobalSum(1, &count, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
    CHECK(count == 3.0);
    CHECK(wrong == 0.0);
  }
  HeldEntries one;
  one.builds.emplace("sec", SectionBuild(kHalfWidth, 6, 6, kFilm));
  std::vector<SectionStretch> three = {Stretch(0, 0.0, 0.0, 1, 1),
                                       Stretch(6, 0.0, 0.0, -1, -1),
                                       Stretch(12, 0.0, 0.0, 1, 1)};
  three[2].build = "not-held";
  for (const double delta : {2.0, 0.25})
  {
    CAPTURE(delta);
    const TestFields f(mesh, 3,
                       [delta](const mfem::Vector &x) { return W(x) + delta * x(2); });
    const auto mx = Run(mesh, three, one, f, 3, true);
    auto apps = mx.apps;
    std::vector<MaxwellRunCheck> rows;
    const auto scale = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                             nullptr, 1, MPI_COMM_WORLD, &rows);
    REQUIRE(rows.size() == apps.size());
    double wrong = 0.0, words = 0.0;
    for (const auto &x : rows)
    {
      CAPTURE(x.run, x.cause, x.reading, x.misclosure_rel);
      const auto app = std::find_if(apps.begin(), apps.end(), [&](const auto &a)
                                    { return mx.stretches[a.stretch].owner == x.run; });
      REQUIRE(app != apps.end());
      if (!app->fallback.empty())  // the run of a word: not read
      {
        words += 1.0;
        wrong += (x.cause != app->fallback || !std::isnan(x.reading) ||
                  !std::isnan(x.contact) || !std::isnan(x.misclosure))
                     ? 1.0
                     : 0.0;
        continue;
      }
      wrong += (x.cause != "-" || !(std::abs(x.reading) <= 1.0e-12) ||
                std::abs(scale[0].scale - 1.5) > 1.0e-12 * 1.5 ||
                !(x.misclosure_rel <= 1.0e-12) || !(x.contact <= kContactRunBar))
                   ? 1.0
                   : 0.0;
    }
    Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &words, MPI_COMM_WORLD);
    CHECK(words == 1.0);
    CHECK(wrong == 0.0);
  }
  // OVER THE RANKS AND OVER ONE RANK (MXT-12 (c)): MXS-5's three runs (over the ranks'
  // owner blocks, their walls walked over the partition) through MaxwellRunEntries and
  // MaxwellRunChecksOnRoot (each run its own key; no station problem, no record): the file
  // from the run's ranks is byte-equal to the one formed on MPI_COMM_SELF.
  std::vector<SourceRawEnergies> sources(1);
  const auto file = [&](MPI_Comm comm, const std::filesystem::path &csv)
  {
    auto box = Box();
    mfem::ParMesh m(comm, box);
    const TestFields f(m, 2, [](const mfem::Vector &x) { return x(2) * x(2); });
    auto mx = Run(m, stretches, held, f, 2, true, t);
    std::vector<MaxwellRunCheck> rows;
    FinishMaxwellSections(mx.state, mx.apps, mx.stretches, mx.stations, nullptr, 1, comm,
                          &rows);
    MaxwellRunEntries(rows, held);
    HandOver h;
    std::vector<ServedStretch> plan;
    for (const auto &s : stretches)
    {
      h.runs.resize(static_cast<std::size_t>(s.owner) + 1);
      h.runs.back().stretch = static_cast<std::int32_t>(s.owner);
      h.runs.back().s_hi = 20.0;
      plan.emplace_back().run = s.owner;
      plan.back().stretch = s;
    }
    const RouteHandOver held(h);
    const auto all = MaxwellRunChecksOnRoot(comm, rows, held, nullptr, plan, {}, t);
    for (const auto &x : all)
    {
      CHECK(x.cause != "-");  // no record at its field: NOT-USED (M1 MINOR-5)
    }
    if (Mpi::Root(comm))
    {
      WriteMaxwellRunChecks(csv.string(), all, sources);
    }
    return all.size();
  };
  const std::size_t world = file(MPI_COMM_WORLD, temp_dir / "world.csv");
  file(MPI_COMM_SELF, temp_dir / "self.csv");
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    const auto bytes = [](const std::filesystem::path &p)
    {
      std::ifstream in(p, std::ios::binary);
      return std::string(std::istreambuf_iterator<char>(in),
                         std::istreambuf_iterator<char>());
    };
    CHECK(world == 3u);
    const std::string a = bytes(temp_dir / "world.csv");
    CHECK(a == bytes(temp_dir / "self.csv"));
    CHECK(a.find("CONTACT") != std::string::npos);
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-7 the reading on the sheet-plane knots "
          "(WM-R25)",
          "[identificationv2][Serial][Parallel]")
{
  // Ruling WM-R25 Q1 (A), written here in the section's own coordinates (x across the edge,
  // y up: the frame's n = +e_y for metal side +1, up = SectionStationSz(1) e_z), g = 2, the
  // film 0.1, p = 4, t = 0.02. (a) THE GROUND ON THE FACING SHEET in a uniform gap field:
  // V = (x + 3) (1 - y / 2) / 4: group 1's own run reads 1.5, group 0's runs (own at x =
  // -3, facing at x = 3, y = 2) 0 and 0: every on-plane knot agrees: SERVED, reading 0; its
  // film knots depart by 0.075 = 5 % of the scale 1.5 (the every-knot departures,
  // information): the old reading refused it. (b) A REAL DEPARTURE ON THE PLANE: group 1
  // own and facing, V = W + (x + 3) y / 16 + (x^2 - 9) y^2: its runs read 1.25 and 2.0,
  // each 0.375 from their mean, the scale 1.875: READING at 0.2, the wall's |phi - V_0|
  // about 80 keeping the contact check under its bar. (c) A LOOP REMAINDER: group 1 own and
  // facing, E = -grad W plus a rotation about the line (y, z) = (2, 0) (the field is not a
  // potential; a rotation about the stretch's own line spreads uniformly and leaves no
  // trace, MXS-1): the runs' readings differ: refused. Would fail: the reading over every
  // knot ((a) refused), the on-plane departure dropped ((b), (c) served).
  const double g = 2.0, t = 0.02;
  const double up = SectionStationSz(1);
  HeldEntries held;
  StoredBuild ground = SectionBuild(kHalfWidth, 6, 6, kFilm, g, 1.0, 0);
  ground.row.name = "sec-ground";
  held.builds.emplace(ground.row.name, std::move(ground));
  StoredBuild own = SectionBuild(kHalfWidth, 6, 6, kFilm, g, 1.0, 1);
  own.row.name = "sec-own";
  held.builds.emplace(own.row.name, std::move(own));
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const auto ys = [up](const mfem::Vector &x) { return up * x(2); };
  const Field gap = [ys](const mfem::Vector &x)
  { return 0.25 * (x(1) + 3.0) * (1.0 - 0.5 * ys(x)); };
  const Field real = [ys](const mfem::Vector &x)
  {
    const double y = ys(x);
    return W(x) + 0.0625 * (x(1) + 3.0) * y + (x(1) * x(1) - 9.0) * y * y;
  };
  const VectorField loop = [](const mfem::Vector &x, mfem::Vector &e)
  {
    e.SetSize(3);
    e(0) = 0.0, e(1) = -0.0625 * x(2), e(2) = 0.0625 * (x(1) - 2.0);
  };
  struct Case
  {
    const char *name, *build;
    const Field *v;
    const VectorField *loop;
  };
  for (const Case &c :
       {Case{"gap", "sec-ground", &gap, nullptr}, Case{"real", "sec-own", &real, nullptr},
        Case{"loop", "sec-own", nullptr, &loop}})
  {
    CAPTURE(c.name);
    std::vector<SectionStretch> one = {Stretch(0, 0.0, 0.0, 1, 1)};
    one[0].build = c.build;
    const TestFields f(mesh, 4, c.v ? *c.v : Field(W), c.loop ? *c.loop : VectorField());
    auto mx = Run(mesh, one, held, f, 4, true, t);
    auto apps = mx.apps;
    std::vector<MaxwellRunCheck> rows;
    FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations, nullptr, 1,
                          MPI_COMM_WORLD, &rows);
    double n = static_cast<double>(rows.size()), wrong = 0.0, film = 0.0;
    for (const auto &x : rows)
    {
      CAPTURE(x.cause, x.reading, x.contact, x.misclosure_rel);
      const std::string name = c.name;
      wrong += (name == "gap" && (x.cause != "-" || !(std::abs(x.reading) <= 1.0e-12)))
                   ? 1.0
                   : 0.0;
      wrong +=
          (name == "real" && (x.cause != "READING" || std::abs(x.reading - 0.2) > 1.0e-9 ||
                              !(x.contact <= kContactRunBar)))
              ? 1.0
              : 0.0;
      wrong += (name == "loop" && x.cause == "-") ? 1.0 : 0.0;
    }
    for (const auto &reads : mx.state.reads)
    {
      for (const auto &station : reads)
      {
        for (const double d : station.at(0).departure[0])
        {
          film = std::max(film, std::abs(d));
        }
      }
    }
    Mpi::GlobalSum(1, &n, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
    Mpi::GlobalMax(1, &film, MPI_COMM_WORLD);
    CHECK(n == 1.0);
    CHECK(wrong == 0.0);
    if (std::string(c.name) == "gap")  // what the old reading read: 5 % of the scale
    {
      CHECK(std::abs(film - 0.075) <= 1.0e-9);
      CHECK(film / 1.5 > kMaxwellReadingBar);
    }
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-8 the walk's extra segments (WM-R28)",
          "[identificationv2][Serial][Parallel]")
{
  // MXS-1's V (p = 3), no loop, its two stretches. Per station TWO EXTRA SEGMENTS (section
  // coordinates): the stored wall's first knot -> (0, film / 2) -> (a / 2, film), side +up.
  // (1) THE WALK WITH `feet` GIVES EVERY STATION AND FIELD BIT FOR BIT WHAT IT GIVES
  // WITHOUT (never loaded); `feet` asked once a station, `foot` told once a station and
  // field; (2) each segment's pieces tile [0, 1] once; (3) the integral of their
  // interpolants of g = E.(p1 - p0) is V(p0) - V(p1) within 1e-12 (V is O(1)); the null
  // part's pieces 0.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild(kHalfWidth, 6, 6, kFilm));
  REQUIRE(held.builds.at("sec").prepared.accepted);
  const std::vector<SectionStretch> stretches = {Stretch(0, 0.0, 0.0, 1, 1),
                                                 Stretch(6, 0.0, 0.0, -1, -1)};
  const int p = 3;
  const Field V = [](const mfem::Vector &x)
  { return W(x) + 0.03125 * (x(1) * x(1) - 9.0) * x(0); };
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields f(mesh, p, V);
  struct Got
  {
    std::size_t app, j, field;
    std::vector<std::vector<PieceValues>> pieces;
  };
  std::vector<Got> got;
  double asked = 0.0;
  const auto segments = [](const StoredBuild &b)
  {
    return std::vector<std::array<double, 6>>{
        {b.stored.X[0], b.stored.X[1], 0.0, 0.5 * kFilm, 0.0, 1.0},
        {0.0, 0.5 * kFilm, 0.5 * kHalfWidth, kFilm, 0.0, 1.0}};
  };
  const auto extend = [&](SectionIntegrand &in)
  {
    in.feet = [&](std::size_t, std::size_t, const StoredBuild &b, std::uint8_t)
    {
      asked += 1.0;
      return segments(b);
    };
    in.foot = [&](std::size_t app, std::size_t j, std::size_t field,
                  std::vector<std::vector<PieceValues>> &&pieces)
    { got.push_back({app, j, field, std::move(pieces)}); };
  };
  const auto same = [](const std::vector<double> &a, const std::vector<double> &b)
  {
    return a.size() == b.size() &&
           std::equal(a.begin(), a.end(), b.begin(), [](double x, double y)
                      { return x == y || (std::isnan(x) && std::isnan(y)); });
  };
  const auto plain = Run(mesh, stretches, held, f, p, true);
  const auto with = Run(mesh, stretches, held, f, p, true, 0.0, extend);
  REQUIRE(plain.apps.size() == with.apps.size());
  double stations = 0.0, tiled = 0.0, worst = 0.0;
  for (std::size_t ai = 0; ai < with.apps.size(); ai++)
  {
    const auto &a = plain.apps[ai], &b = with.apps[ai];
    REQUIRE(a.stations.size() == b.stations.size());
    REQUIRE(a.groups.size() == b.groups.size());
    for (std::size_t fi = 0; fi < a.groups.size(); fi++)
    {
      CHECK(same(a.groups[fi].potential, b.groups[fi].potential));
      CHECK(a.groups[fi].conductors == b.groups[fi].conductors);
    }
    for (std::size_t j = 0; j < a.stations.size(); j++, stations += 1.0)
    {
      for (std::size_t fi = 0; fi < a.stations[j].fields.size(); fi++)
      {
        CHECK(same(a.stations[j].fields[fi].load, b.stations[j].fields[fi].load));
        CHECK(
            same(a.stations[j].fields[fi].amplitudes, b.stations[j].fields[fi].amplitudes));
      }
    }
  }
  CHECK(asked == stations);
  CHECK(static_cast<double>(got.size()) == 2.0 * stations);
  const auto rule = GaussLegendre(p + 2);
  for (const auto &g : got)
  {
    const auto &s = with.stretches[with.apps[g.app].stretch];
    const auto frame = FrameOfStation(with.stations[with.apps[g.app].stretch].stations[g.j],
                                      s.metal_side, SectionStationSz(s.substrate_side));
    const auto seg = segments(held.builds.at("sec"));
    REQUIRE(g.pieces.size() == seg.size());
    for (std::size_t e = 0; e < seg.size(); e++)
    {
      const auto &pv = g.pieces[e];
      REQUIRE(!pv.empty());
      bool tile = pv.front().t0 == 0.0 && pv.back().t1 == 1.0;
      double integral = 0.0;
      for (std::size_t i = 0; i < pv.size(); i++)
      {
        tile = tile && (i == 0 || pv[i].t0 == pv[i - 1].t1);
        const double h = pv[i].t1 - pv[i].t0;
        for (std::size_t q = 0; q < rule.x.size(); q++)
        {
          const double u = pv[i].t0 + 0.5 * (rule.x[q] + 1.0) * h;
          integral +=
              0.5 * rule.w[q] * h * InterpolatePiece(pv[i].values, pv[i].t0, pv[i].t1, u);
        }
      }
      CHECK(tile);
      tiled += tile ? 1.0 : 0.0;
      auto p0 = PlacedKnot(frame, &seg[e][0], 1.0), p1 = PlacedKnot(frame, &seg[e][2], 1.0);
      const mfem::Vector x0(p0.data(), 3), x1(p1.data(), 3);
      const double want = (g.field % 2 == 0) ? V(x0) - V(x1) : 0.0;
      worst = std::max(worst, std::abs(integral - want));
    }
  }
  Mpi::GlobalSum(1, &tiled, MPI_COMM_WORLD);
  Mpi::GlobalMax(1, &worst, MPI_COMM_WORLD);
  CHECK(tiled > 0.0);
  CHECK(worst <= 1.0e-12);
  Report("MXS-8 worst foot integral", worst);
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-9 the section foot (WM-R33)",
          "[identificationv2][Serial][Parallel]")
{
  // A facing sheet at g = 0.75 (group 1's [1, a]), t = 0.05 um, MXS-1's V plus z / 32 (p =
  // 3; varying along the wall's sides, where the feet start) and its stretches. (1) AN
  // ISLAND IN A KNOWN POTENTIAL: group 2's [-2, -0.5] on the facing sheet, no wall contact:
  // its foot at the electrostatic route's point (-1.25, g) by two paths from (+-a, g); at
  // every station V_2 - V_0 = V(P) - V(-a, 0) within 1e-12 and the paths agree to 1e-12;
  // every run served. (2) A LOOP: MXS-1's rotation c = 1/16 added: the two paths differ by
  // 2 a c g (its flux between them) within 1e-12, every run CONDUCTORS by FOOT, its row
  // holding the group, the point and the paths; (2b) within the bar (c = 1/1024): served at
  // the paths' mean; (2c) the loop in Im alone: FOOT by the complex modulus. (3) NO
  // INTERVAL WIDER THAN 2 t (closed, or half-open at the wall): group 2's [-1, -0.95] or
  // [-a, -a + 0.05]: no foot, every run DEFECT by NO-READABLE-RUN. (4) THE SLIVER SECTION:
  // group 1's own [0, 2], its one wall contact the facing sliver [a
  // - 0.04, a] (not read): its foot at (1, 0) along the own sheet; served, V_1 - V_0 = V(P)
  // - V(-a, 0).
  const std::vector<SectionStretch> stretches = {Stretch(0, 0.0, 0.0, 1, 1),
                                                 Stretch(6, 0.0, 0.0, -1, -1)};
  const int p = 3;
  const double a = kHalfWidth, g = 0.75, t = 0.05, c = 0.0625;
  const Field V = [](const mfem::Vector &x)  // + z / 32: varying along the sides x = +-a
  { return W(x) + 0.03125 * (x(1) * x(1) - 9.0) * x(0) + 0.03125 * x(2); };
  const VectorField loop = [c](const mfem::Vector &x, mfem::Vector &e)
  {
    e.SetSize(3);
    e(0) = 0.0;
    e(1) = -c * x(2);
    e(2) = c * x(1);
  };
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields plain(mesh, p, V), looped(mesh, p, V, loop);
  struct Read
  {
    SectionRun run;
    std::vector<MaxwellRunCheck> rows;
  };
  const auto read = [&](const StoredBuild &b, const TestFields &f,
                        const mfem::ParGridFunction *im = nullptr)
  {
    HeldEntries held;
    held.builds.emplace("sec", b);
    REQUIRE(held.builds.at("sec").prepared.accepted);
    Read r{Run(mesh, stretches, held, f, p, true, t, {}, im), {}};
    FinishMaxwellSections(r.run.state, r.run.apps, r.run.stretches, r.run.stations, nullptr,
                          1, MPI_COMM_WORLD, &r.rows);
    return r;
  };
  // Per station of this rank at part `part`: the worst |(V_k - V_0) - (V(P) - V(-a, 0))|
  // and the worst ||path 1 - path 2| - want| of the foot `f` (P, k its own).
  const auto check = [&](const Read &r, std::size_t f, int k, double want, double &drop,
                         double &paths, std::size_t part = 0)
  {
    if (r.run.apps.empty())  // no run on this rank: no feet formed
    {
      return;
    }
    const auto &feet = r.run.state.feet.at({"sec", 0});
    REQUIRE(f < feet.size());
    CHECK(feet[f].group == k);
    for (std::size_t ai = 0; ai < r.run.apps.size(); ai++)
    {
      const auto &s = r.run.stretches[r.run.apps[ai].stretch];
      const auto &st = r.run.stations[r.run.apps[ai].stretch].stations;
      for (std::size_t j = 0; j < st.size() && j < r.run.state.reads[ai].size(); j++)
      {
        const auto frame =
            FrameOfStation(st[j], s.metal_side, SectionStationSz(s.substrate_side));
        const double Q[2] = {-a, 0.0};
        auto x0 = PlacedKnot(frame, feet[f].point.data(), 1.0),
             x1 = PlacedKnot(frame, Q, 1.0);
        const mfem::Vector P0(x0.data(), 3), P1(x1.data(), 3);
        const auto &rd = r.run.state.reads[ai][j][0];
        drop = std::max(drop, std::abs(rd.potential[part][k] - rd.potential[part][0] -
                                       (V(P0) - V(P1))));
        const auto &v = rd.paths[part].at(f);
        REQUIRE(v.size() == 2);
        paths = std::max(paths, std::abs(std::abs(v[0] - v[1]) - want));
      }
    }
  };
  const auto causes = [](const Read &r, const std::string &cause)
  {
    double n = 0.0, all = static_cast<double>(r.rows.size());
    for (const auto &x : r.rows)
    {
      n += (x.cause == cause) ? 1.0 : 0.0;
    }
    Mpi::GlobalSum(1, &n, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &all, MPI_COMM_WORLD);
    return std::array<double, 2>{n, all};
  };
  // (1) The island in a known potential.
  const auto island = FootBuild(g, 1.0, {-2.0, -0.5});
  {
    const auto r = read(island, plain);
    if (!r.run.apps.empty())
    {
      const auto &feet = r.run.state.feet.at({"sec", 0});
      REQUIRE(feet.size() == 1);
      CHECK(feet[0].point == std::array<double, 2>{-1.25, g});
      CHECK(feet[0].starts == std::vector<std::array<double, 2>>{{a, g}, {-a, g}});
      CHECK(feet[0].side == -1.0);
    }
    double drop = 0.0, paths = 0.0;
    check(r, 0, 2, 0.0, drop, paths);
    Mpi::GlobalMax(1, &drop, MPI_COMM_WORLD);
    Mpi::GlobalMax(1, &paths, MPI_COMM_WORLD);
    CHECK(drop <= 1.0e-12);
    CHECK(paths <= 1.0e-12);
    const auto served = causes(r, "-");
    CHECK(served[1] == 2.0);
    CHECK(served[0] == served[1]);
    Report("MXS-9 island: worst V_2 - V_0 against V(P) - V(-a, 0)", drop);
  }
  // (2) The loop.
  {
    const auto r = read(island, looped);
    double drop = 0.0, paths = 0.0;
    check(r, 0, 2, 2.0 * a * c * g, drop, paths);
    Mpi::GlobalMax(1, &paths, MPI_COMM_WORLD);
    CHECK(paths <= 1.0e-12);
    const auto foot = causes(r, "FOOT");
    CHECK(foot[1] == 2.0);
    CHECK(foot[0] == foot[1]);
    for (const auto &x : r.rows)
    {
      CHECK(x.foot > kContactRunBar);
      CHECK(x.foot_group == 2);
      CHECK(x.foot_point == std::array<double, 2>{-1.25, g});
      CHECK(std::abs(std::abs(x.foot_paths[0] - x.foot_paths[2]) - 2.0 * a * c * g) <=
            1.0e-12);
      CHECK(x.foot_paths[1] == 0.0);
      CHECK(x.foot_paths[3] == 0.0);
    }
    for (const auto &app : r.run.apps)
    {
      CHECK(app.groups[0].conductors);
      CHECK(app.groups[1].conductors);
    }
    Report("MXS-9 loop: worst |path 1 - path 2| against 2 a c g", paths);
  }
  // (2b) A loop within the bar: c = 1/1024: served, V_2 the paths' mean: V(P) - V(-a, 0) +
  // c g x_P up to its sign. (2c) THE COMPLEX MODULUS: Re the potential alone, Im with the
  // loop of (2): CONDUCTORS by FOOT, the Re paths equal and the Im ones 2 a c g apart in
  // the row.
  {
    const double cs = 1.0 / 1024.0;
    const TestFields slight(mesh, p, V,
                            [cs](const mfem::Vector &x, mfem::Vector &e)
                            {
                              e.SetSize(3);
                              e(0) = 0.0, e(1) = -cs * x(2), e(2) = cs * x(1);
                            });
    const auto r = read(island, slight);
    double drop = 0.0, paths = 0.0;
    check(r, 0, 2, 2.0 * a * cs * g, drop, paths);
    Mpi::GlobalMax(1, &drop, MPI_COMM_WORLD);
    Mpi::GlobalMax(1, &paths, MPI_COMM_WORLD);
    CHECK(std::abs(drop - cs * g * 1.25) <= 1.0e-12);
    CHECK(paths <= 1.0e-12);
    const auto served = causes(r, "-");
    CHECK(served[0] == served[1]);
    const auto c2 = read(island, plain, &looped.E);
    const auto foot = causes(c2, "FOOT");
    CHECK(foot[1] == 2.0);
    CHECK(foot[0] == foot[1]);
    for (const auto &x : c2.rows)
    {
      CHECK(std::abs(x.foot_paths[0] - x.foot_paths[2]) <= 1.0e-12);
      CHECK(std::abs(std::abs(x.foot_paths[1] - x.foot_paths[3]) - 2.0 * a * c * g) <=
            1.0e-12);
    }
  }
  // (3) No interval wider than 2 t (closed; and half-open at the wall, where the
  // electrostatic route's point would lie 2 t inside its closed end: off the piece).
  for (const auto &iv :
       {std::array<double, 2>{-1.0, -0.95}, std::array<double, 2>{-a, -a + 0.05}})
  {
    const auto r = read(FootBuild(g, 1.0, iv), plain);
    CHECK((r.run.apps.empty() || r.run.state.feet.at({"sec", 0}).empty()));
    const auto defect = causes(r, "DEFECT");
    CHECK(defect[1] == 2.0);
    CHECK(defect[0] == defect[1]);
    for (const auto &x : r.rows)
    {
      CHECK(x.defect == "NO-READABLE-RUN");
      CHECK(x.foot_group == -1);
    }
  }
  // (4) The sliver section.
  {
    const auto r = read(FootBuild(g, a - 0.04, {0.0, 0.0}, 2.0), plain);
    if (!r.run.apps.empty())
    {
      const auto &feet = r.run.state.feet.at({"sec", 0});
      REQUIRE(feet.size() == 1);
      CHECK(feet[0].point == std::array<double, 2>{1.0, 0.0});
      CHECK(feet[0].starts == std::vector<std::array<double, 2>>{{a, 0.0}, {-a, 0.0}});
      CHECK(feet[0].side == 1.0);
      const auto &runs = r.run.state.runs.at({"sec", 0});
      CHECK(std::none_of(runs.begin(), runs.end(),
                         [](const ContactRun &x) { return x.group == 1 && x.readable; }));
    }
    double drop = 0.0, paths = 0.0;
    check(r, 0, 1, 0.0, drop, paths);
    Mpi::GlobalMax(1, &drop, MPI_COMM_WORLD);
    Mpi::GlobalMax(1, &paths, MPI_COMM_WORLD);
    CHECK(drop <= 1.0e-12);
    CHECK(paths <= 1.0e-12);
    const auto served = causes(r, "-");
    CHECK(served[0] == served[1]);
    Report("MXS-9 sliver: worst V_1 - V_0 against V(P) - V(-a, 0)", drop);
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-10 the places the lookup did not read "
          "(WR-R54; WM-R37)",
          "[identificationv2][Serial][Parallel]")
{
  // Ruling WM-R37 (2): a readable contact run at a place of its stretch's unread_places
  // (ContactPlaceBit: sheet 1 side +1 the facing run, sheet 0 side +1 group 1's own run) is
  // taken out before the reading; the feet member tells the walk's places to the station
  // member's key. MXS-5's wide builds (V = z^2, exact at p = 2; both entry sides, both
  // member sides): UNMASKED group 1 reads the mean of its two runs and each departs by
  // 0.125 of the wall's scale (CONDUCTORS); THE FACING PLACE masked: group 1 reads its own
  // run alone, nothing departs (served), one run taken out an application; BOTH OF GROUP
  // 1'S PLACES masked: two runs taken out, group 1 left with no readable run (blind, one an
  // application) and given a foot (WM-R33), which it has at neither of the other masks.
  const double g = 1.5, t = 0.02;
  HeldEntries held;
  for (const int entry : {1, -1})
  {
    StoredBuild b = SectionBuild(kHalfWidth, 6, 6, kFilm, g, 1.0);
    b.row.name = fmt::format("sec{}", entry);
    b.entry["substrate_side"] = entry;
    held.builds.emplace(b.row.name, std::move(b));
  }
  const auto bit = [](int sheet, int side)
  { return static_cast<std::uint8_t>(1u << ContactPlaceBit(sheet, side)); };
  const std::uint8_t facing = bit(1, 1), both = bit(1, 1) | bit(0, 1);
  const int p = 2;
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields f(mesh, p, [](const mfem::Vector &x) { return x(2) * x(2); });
  for (const std::uint8_t places : {std::uint8_t{0}, facing, both})
  {
    std::vector<SectionStretch> stretches;
    for (const int entry : {1, -1})
    {
      for (const int member : {1, -1})
      {
        const auto owner = static_cast<std::int64_t>(6 * stretches.size());
        stretches.push_back(Stretch(owner, 0.0, 0.0, 1, member));
        stretches.back().build = fmt::format("sec{}", entry);
        stretches.back().places_xi = {0.0};  // one piece (WR-R75)
        stretches.back().unread_places = {places};
      }
    }
    auto mx = Run(mesh, stretches, held, f, p, true, t);
    auto apps = mx.apps;
    const auto scales = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                              nullptr, 1, MPI_COMM_WORLD);
    REQUIRE(scales.size() == 1u);
    double n = 0.0, conductors = 0.0, wrong = 0.0;
    for (std::size_t ai = 0; ai < apps.size(); ai++)
    {
      n += 1.0;
      conductors += apps[ai].groups.at(0).conductors ? 1.0 : 0.0;
      const auto feet = mx.state.feet.find({mx.stretches[apps[ai].stretch].build, places});
      const bool footed = feet != mx.state.feet.end() &&
                          std::any_of(feet->second.begin(), feet->second.end(),
                                      [](const SectionFoot &x) { return x.group == 1; });
      wrong += (feet == mx.state.feet.end() || footed != (places == both)) ? 1.0 : 0.0;
      for (const auto &station : mx.state.reads.at(ai))
      {
        const double expect = (places == 0) ? 0.125 : 0.0;
        const bool off = std::abs(station.at(0).contact - expect) > 1.0e-12;
        wrong += (places != both && off) ? 1.0 : 0.0;
      }
    }
    Mpi::GlobalSum(1, &n, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &conductors, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
    INFO("places " << static_cast<int>(places));
    CHECK(n == 4.0);
    CHECK(wrong == 0.0);
    if (places != both)
    {
      CHECK(conductors == ((places == 0) ? 4.0 : 0.0));
    }
    const double taken = (places == 0) ? 0.0 : (places == facing) ? 1.0 : 2.0;
    CHECK(scales[0].unread_runs_sections == 4.0 * taken);
    CHECK(scales[0].unread_places_sections == 4.0 * std::popcount(places));
    CHECK(scales[0].blind_groups_sections == ((places == both) ? 4.0 : 0.0));
    // MINOR-C of the second re-check: the masked counts of a field over its own pass only:
    // with each rank's first application out of field 0's pass, its runs taken out, places
    // and blind groups leave the counts.
    auto out_apps = mx.apps;
    std::vector<std::vector<char>> in_pass(out_apps.size(), std::vector<char>(1, 1));
    double dropped = in_pass.empty() ? 0.0 : 1.0;
    if (!in_pass.empty())
    {
      in_pass[0][0] = 0;
    }
    Mpi::GlobalSum(1, &dropped, MPI_COMM_WORLD);
    const auto part = FinishMaxwellSections(mx.state, out_apps, mx.stretches, mx.stations,
                                            nullptr, 1, MPI_COMM_WORLD, nullptr, in_pass);
    REQUIRE(part.size() == 1u);
    CHECK(part[0].unread_runs_sections == (4.0 - dropped) * taken);
    CHECK(part[0].unread_places_sections == (4.0 - dropped) * std::popcount(places));
    CHECK(part[0].blind_groups_sections == ((places == both) ? 4.0 - dropped : 0.0));
  }
}

TEST_CASE(
    "IdentificationV2 Maxwell sections: MXS-11 a run kept whole reads each station at "
    "its own piece's places (WR-R75; the join)",
    "[identificationv2][Serial][Parallel]")
{
  // MXS-10's builds (V = z^2, exact at p = 2; both entry sides, both member sides), each
  // stretch kept whole over two pieces (WR-R75): from 0 um every place read, from 10 um the
  // facing place not read. Each station is read at its own piece's key: before 10 um group
  // 1 reads the mean of its two runs and departs by 0.125 of the wall's scale, from 10 um
  // it reads its own run alone (0). The counts are the pieces' sum: one run taken out, one
  // place, no blind group an application. A key a run (the last station's places) reads
  // the stations before 10 um at the facing mask: 0 there.
  const double g = 1.5, t = 0.02;
  HeldEntries held;
  for (const int entry : {1, -1})
  {
    StoredBuild b = SectionBuild(kHalfWidth, 6, 6, kFilm, g, 1.0);
    b.row.name = fmt::format("sec{}", entry);
    b.entry["substrate_side"] = entry;
    held.builds.emplace(b.row.name, std::move(b));
  }
  const auto facing = static_cast<std::uint8_t>(1u << ContactPlaceBit(1, 1));
  const int p = 2;
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const TestFields f(mesh, p, [](const mfem::Vector &x) { return x(2) * x(2); });
  std::vector<SectionStretch> stretches;
  for (const int entry : {1, -1})
  {
    for (const int member : {1, -1})
    {
      const auto owner = static_cast<std::int64_t>(6 * stretches.size());
      stretches.push_back(Stretch(owner, 0.0, 0.0, 1, member));
      stretches.back().build = fmt::format("sec{}", entry);
      stretches.back().places_xi = {0.0, 10.0};
      stretches.back().unread_places = {std::uint8_t{0}, facing};
    }
  }
  auto mx = Run(mesh, stretches, held, f, p, true, t);
  auto apps = mx.apps;
  const auto scales = FinishMaxwellSections(mx.state, apps, mx.stretches, mx.stations,
                                            nullptr, 1, MPI_COMM_WORLD);
  REQUIRE(scales.size() == 1u);
  double n = 0.0, before = 0.0, after = 0.0, wrong = 0.0;
  for (std::size_t ai = 0; ai < apps.size(); ai++)
  {
    n += 1.0;
    const auto &at = mx.stations.at(apps[ai].stretch).stations;
    const auto &reads = mx.state.reads.at(ai);
    for (std::size_t j = 0; j < reads.size() && j < at.size(); j++)
    {
      if (reads[j].empty())
      {
        continue;
      }
      const bool first = at[j].xi < 10.0;
      const auto told = mx.state.places.find({ai, j});
      wrong += (told == mx.state.places.end() || told->second != (first ? 0 : facing))
                   ? 1.0
                   : 0.0;
      const double expect = first ? 0.125 : 0.0;
      wrong += (std::abs(reads[j].at(0).contact - expect) > 1.0e-12) ? 1.0 : 0.0;
      (first ? before : after) += 1.0;
    }
  }
  for (double *x : {&n, &before, &after, &wrong})
  {
    Mpi::GlobalSum(1, x, MPI_COMM_WORLD);
  }
  CHECK(n == 4.0);
  CHECK(before > 0.0);
  CHECK(after > 0.0);
  CHECK(wrong == 0.0);
  CHECK(scales[0].unread_runs_sections == 4.0);
  CHECK(scales[0].unread_places_sections == 4.0);
  CHECK(scales[0].blind_groups_sections == 0.0);
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-12 a blind group's foot at its widest "
          "interval (WM-R72; the join)",
          "[identificationv2][Serial]")
{
  // MXS-9's island (group 2 on the facing sheet at g = 0.75, no wall contact; t = 0.05 um)
  // with a second interval of group 2 before it. SectionGroupFramePoints gives a point at
  // each (the wiring's B-M1); the foot keeps the widest interval's point as before the
  // join: [-2.8, -2.4] then [-2.0, -0.5]: the second's midpoint (the first point would be
  // the narrower's); equal widths [-2.9, -2.4] and [-1.5, -1.0]: the smaller x0's.
  const double g = 0.75, t = 0.05;
  struct Form
  {
    std::array<double, 2> first, second, want;
  };
  for (const Form &form : {Form{{-2.8, -2.4}, {-2.0, -0.5}, {-2.0, -0.5}},
                           Form{{-2.9, -2.4}, {-1.5, -1.0}, {-2.9, -2.4}}})
  {
    auto b = FootBuild(g, 1.0, form.second);
    auto &intervals = b.entry["smp"]["facing"]["intervals"];
    intervals.insert(intervals.begin(),
                     nlohmann::json::array({form.first[0], form.first[1], "OTHER", 2}));
    SectionProblem prob;
    REQUIRE_FALSE(ReadSmpSectionProblem(b.entry.at("smp"), prob).has_value());
    const auto smp_groups =
        b.entry.at("rep_conductors").get<std::vector<std::vector<int>>>();
    const auto points =
        SectionGroupFramePoints(prob, std::span(smp_groups).subspan(2, 1), t);
    REQUIRE(points);
    CHECK(points->front().size() == 2u);  // a point at each interval (B-M1)
    const auto runs = SectionContactRuns(b.stored.X, b.stored.group, prob, smp_groups, t);
    const auto feet = SectionFeet(prob, smp_groups, runs, b.stored.X, b.stored.group, t);
    const auto foot = std::find_if(feet.begin(), feet.end(),
                                   [](const SectionFoot &x) { return x.group == 2; });
    REQUIRE(foot != feet.end());
    INFO("first [" << form.first[0] << ", " << form.first[1] << "]");
    CHECK(foot->point[0] == 0.5 * (form.want[0] + form.want[1]));
    CHECK(foot->point[1] == g);
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-13 the walk's piece values of every part "
          "at once equal the per-part form's to the bit",
          "[identificationv2][Serial][Parallel]")
{
  // MXS-1's two stretches walked with two parts of different values on one Nedelec space
  // (Re: a gradient plus a rotation and a shear; Im: another projected field), p = 1, 2, 3:
  // once with the integrand's `pieces` (every part at once) and once without it (`piece` a
  // part). Every piece the station callbacks receive (t0, t1, values, in order) and every
  // station's reading are the same bits, and `pieces` was called.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild(kHalfWidth, 6, 6, kFilm));
  REQUIRE(held.builds.at("sec").prepared.accepted);
  const std::vector<SectionStretch> stretches = {Stretch(0, 0.0, 0.0, 1, 1),
                                                 Stretch(6, 0.0, 0.0, -1, -1)};
  const Field V = [](const mfem::Vector &x)
  { return W(x) + 0.03125 * (x(1) * x(1) - 9.0) * x(0); };
  const VectorField loop = [](const mfem::Vector &x, mfem::Vector &e)
  {
    e.SetSize(3);
    e(0) = 0.1 * x(2);
    e(1) = -0.0625 * x(2) + 0.3 * x(0);
    e(2) = 0.0625 * x(1);
  };
  mfem::VectorFunctionCoefficient other(3,
                                        [](const mfem::Vector &x, mfem::Vector &e)
                                        {
                                          e.SetSize(3);
                                          e(0) = std::sin(0.3 * x(1));
                                          e(1) = 0.2 * x(0) * x(2);
                                          e(2) = std::cos(0.3 * x(0));
                                        });
  const auto record = [](std::vector<double> &seen, SectionIntegrand &in)
  {
    in.station =
        [station = in.station,
         &seen](std::size_t app, std::size_t j, std::size_t field, const StoredBuild &build,
                std::span<const WallSubSegment> subs, std::span<const double> lengths,
                std::vector<std::vector<PieceValues>> &wall, GroupPotentials &groups)
    {
      for (const auto &sub : wall)
      {
        for (const auto &pv : sub)
        {
          seen.insert(seen.end(), {pv.t0, pv.t1});
          seen.insert(seen.end(), pv.values.begin(), pv.values.end());
        }
      }
      station(app, j, field, build, subs, lengths, wall, groups);
    };
  };
  const auto differ = [](double a, double b)
  {
    return std::bit_cast<std::uint64_t>(a) != std::bit_cast<std::uint64_t>(b) ? 1.0 : 0.0;
  };
  auto serial = Box();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  for (const int p : {1, 2, 3})
  {
    TestFields re(mesh, p, V, loop);
    mfem::ParGridFunction im(&re.nd);
    im.ProjectCoefficient(other);
    std::vector<double> with, without;
    double calls = 0.0, wrong = 0.0, count = 0.0;
    const auto all = Run(
        mesh, stretches, held, re, p, true, 0.0,
        [&](SectionIntegrand &in)
        {
          in.pieces = [pieces = in.pieces,
                       &calls](std::span<const mfem::ParGridFunction *const> f, int cell,
                               std::span<const mfem::IntegrationPoint> ip,
                               const std::array<double, 3> &p0,
                               const std::array<double, 3> &p1, std::span<double> values)
          {
            calls += 1.0;
            pieces(f, cell, ip, p0, p1, values);
          };
          record(with, in);
        },
        &im);
    const auto one = Run(
        mesh, stretches, held, re, p, true, 0.0,
        [&](SectionIntegrand &in)
        {
          in.pieces = nullptr;
          record(without, in);
        },
        &im);
    wrong += (with.size() != without.size()) ? 1.0 : 0.0;
    for (std::size_t i = 0; i < std::min(with.size(), without.size()); i++)
    {
      wrong += differ(with[i], without[i]);
    }
    count = static_cast<double>(with.size());
    const auto &a = all.state.reads, &b = one.state.reads;
    wrong += (a.size() != b.size()) ? 1.0 : 0.0;
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); i++)
    {
      wrong += (a[i].size() != b[i].size()) ? 1.0 : 0.0;
      for (std::size_t j = 0; j < std::min(a[i].size(), b[i].size()); j++)
      {
        wrong += (a[i][j].size() != b[i][j].size()) ? 1.0 : 0.0;
        for (std::size_t k = 0; k < std::min(a[i][j].size(), b[i][j].size()); k++)
        {
          wrong += differ(a[i][j][k].reading, b[i][j][k].reading) +
                   differ(a[i][j][k].amplitude, b[i][j][k].amplitude);
        }
      }
    }
    Mpi::GlobalSum(1, &calls, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
    Mpi::GlobalSum(1, &count, MPI_COMM_WORLD);
    INFO("p = " << p << ", piece values compared " << count << ", calls " << calls);
    CHECK(wrong == 0.0);
    CHECK(calls > 0.0);
    CHECK(count > 0.0);
  }
}

TEST_CASE("IdentificationV2 Maxwell sections: MXS-14 the piece values of every part at "
          "once on one space, with a null part and on two spaces",
          "[identificationv2][Serial][Parallel]")
{
  // The Maxwell integrand's `pieces` against its `piece` a part on the first local cells of
  // a box, p = 1, 2, 3: dofs of no pattern (every rounding shows), four reference points
  // (one a vertex), an item along no axis, the output filled with NaN first. (a) Two parts
  // on one space; (b) a null part between them (its values 0); (c) a part on a space of
  // order p + 1 beside one of order p; (d) a Raviart-Thomas part of the same order p; (e) a
  // part on a second space object of the same collection ((c)-(e) the per-part form: spaces
  // are told apart by the object, not by the order). Every value the same bits.
  auto serial =
      mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  MaxwellSectionState state;
  const auto in = MaxwellSectionIntegrand(state);
  REQUIRE(in.pieces);
  const std::array<double, 3> p0 = {0.1, 0.27, 0.33}, p1 = {0.71, 0.09, 0.58};
  std::vector<mfem::IntegrationPoint> ip(4);
  ip[0].Set3(0.1, 0.2, 0.3);
  ip[1].Set3(0.25, 0.25, 0.25);
  ip[2].Set3(0.6, 0.1, 0.05);
  ip[3].Set3(0.0, 0.0, 0.0);
  const std::size_t m = ip.size();
  double wrong = 0.0, compared = 0.0, nonzero = 0.0;
  for (const int p : {1, 2, 3})
  {
    mfem::ND_FECollection fc(p, 3), gc(p + 1, 3);
    mfem::RT_FECollection dc(p - 1, 3);
    mfem::ParFiniteElementSpace fs(&mesh, &fc), gs(&mesh, &gc), ds(&mesh, &dc);
    mfem::ParFiniteElementSpace fs2(&mesh, &fc);
    mfem::ParGridFunction a(&fs), b(&fs), c(&gs), d(&ds), a2(&fs2);
    for (int i = 0; i < a.Size(); i++)
    {
      a(i) = std::sin(1.3 * i + 0.1);
      b(i) = std::cos(0.7 * i + 0.2);
      a2(i) = std::cos(0.5 * i + 0.6);
    }
    for (int i = 0; i < c.Size(); i++)
    {
      c(i) = std::sin(0.9 * i + 0.4);
    }
    for (int i = 0; i < d.Size(); i++)
    {
      d(i) = std::sin(1.1 * i + 0.3);
    }
    using Parts = std::vector<const mfem::ParGridFunction *>;
    for (const Parts &parts : {Parts{&a, &b}, Parts{&a, nullptr, &b}, Parts{&a, &c},
                               Parts{&a, &d}, Parts{&a, &a2}})
    {
      for (int cell = 0; cell < std::min(mesh.GetNE(), 6); cell++)
      {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        std::vector<double> all(parts.size() * m, nan), one(parts.size() * m, nan);
        in.pieces(parts, cell, ip, p0, p1, all);
        for (std::size_t f = 0; f < parts.size(); f++)
        {
          in.piece(parts[f], cell, ip, p0, p1, std::span<double>(one).subspan(f * m, m));
        }
        for (std::size_t i = 0; i < all.size(); i++)
        {
          wrong +=
              std::bit_cast<std::uint64_t>(all[i]) != std::bit_cast<std::uint64_t>(one[i])
                  ? 1.0
                  : 0.0;
          nonzero += (all[i] != 0.0) ? 1.0 : 0.0;
          compared += 1.0;
        }
      }
    }
  }
  Mpi::GlobalSum(1, &wrong, MPI_COMM_WORLD);
  Mpi::GlobalSum(1, &compared, MPI_COMM_WORLD);
  Mpi::GlobalSum(1, &nonzero, MPI_COMM_WORLD);
  INFO("values compared " << compared << ", of them not zero " << nonzero);
  CHECK(wrong == 0.0);
  CHECK(compared > 0.0);
  CHECK(nonzero > 0.5 * compared);
}
