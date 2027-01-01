// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/interpolator.hpp"
#include "fem/substructure.hpp"
#include "fem/substructuremesh.hpp"
#include "fem/substructuremodel.hpp"
#include "fixtures.hpp"
#include "linalg/blockcyclic.hpp"
#include "linalg/lowertriangle.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

namespace palace
{

TEST_CASE("Interface true DOFs are identified consistently in parallel",
          "[substructure][Serial][Parallel]")
{
  // The global interface true-DOF count must be independent of the MPI partition. Cube
  // split at x=0.5, H1: 49 interface DOFs at order 1 (7x7 plane), 169 at order 2.
  auto count = [](int order)
  {
    mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::HEXAHEDRON);
    for (int e = 0; e < serial.GetNE(); e++)
    {
      mfem::Vector c;
      serial.GetElementCenter(e, c);
      serial.SetAttribute(e, (c(0) < 0.5) ? 1 : 2);
    }
    serial.SetAttributes();
    mfem::ParMesh mesh(Mpi::World(), serial);
    mfem::H1_FECollection fec(order, 3);
    mfem::ParFiniteElementSpace pfes(&mesh, &fec);
    mfem::Array<int> ra(1), ea(1);
    ra[0] = 1;
    ea[0] = 2;
    mfem::Array<int> rm, em;
    return MarkInterfaceTrueDofs(pfes, ra, ea, rm, em);
  };
  CHECK(count(1) == 49);
  CHECK(count(2) == 169);
}

TEST_CASE("The interface of a substructured space is numbered by rank",
          "[substructure][Serial][Parallel]")
{
  // The cube split at x = 0.5 at order 2, without Dirichlet DOFs: the 169 interface DOFs
  // are numbered in blocks of the ranks in rank order, each in local order, and each index
  // gives back its true DOF.
  MPI_Comm comm = Mpi::World();
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::HEXAHEDRON);
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c;
    serial.GetElementCenter(e, c);
    serial.SetAttribute(e, (c(0) < 0.5) ? 1 : 2);
  }
  serial.SetAttributes();
  mfem::ParMesh mesh(comm, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace pfes(&mesh, &fec);
  mfem::Array<int> ra({1}), ea({2}), rm, em;
  MarkInterfaceTrueDofs(pfes, ra, ea, rm, em);
  const int nt = pfes.GetTrueVSize();
  const HYPRE_BigInt tstart = pfes.GetMyTDofOffset();
  const SubstructureInterface iface(
      ClassifyInterfaceTrueDofs(rm, em, std::vector<char>(nt, 0), {}), tstart, comm);
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  CHECK(iface.size == 169);
  REQUIRE(static_cast<int>(iface.counts.size()) == nranks);
  CHECK(iface.count == iface.counts[rank]);
  CHECK(iface.offset == iface.offsets[rank]);
  CHECK(iface.offsets.back() + iface.counts.back() == iface.size);
  REQUIRE(iface.tdofs.size() == static_cast<std::size_t>(iface.size));
  int wrong = 0, next = iface.offset;
  for (int i = 0; i < nt; i++)
  {
    if (iface.gamma[i])
    {
      wrong += (iface.index[i] != next++ || iface.tdofs[iface.index[i]] != tstart + i);
    }
    else
    {
      wrong += (iface.index[i] != -1);
    }
  }
  wrong += (next != iface.offset + iface.count);
  Mpi::GlobalSum(1, &wrong, comm);
  CHECK(wrong == 0);
}

TEST_CASE("Element moments tell sets of elements apart", "[substructure][Serial][Parallel]")
{
  // A box [0, 2] x [-0.3, 0.3]^2, and the same rotated by 90 degrees about the z axis: the
  // same count, volume and distances from the origin, told apart by the centroid moments
  // (of which some vanish, up to rounding). The moments are those of any partition, and a
  // subset differs.
  auto box = [](bool rotate)
  {
    mfem::Mesh serial =
        mfem::Mesh::MakeCartesian3D(4, 2, 2, mfem::Element::HEXAHEDRON, 2.0, 0.6, 0.6);
    serial.Transform(
        [rotate](const mfem::Vector &x, mfem::Vector &y)
        {
          y = x;
          y(1) -= 0.3;
          y(2) -= 0.3;
          if (rotate)
          {
            y(0) = -(x(1) - 0.3);
            y(1) = x(0);
          }
        });
    return serial;
  };
  mfem::Mesh serial = box(false), rotated = box(true);
  mfem::ParMesh mesh(Mpi::World(), serial), mesh_rotated(Mpi::World(), rotated);
  std::vector<int> part(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    part[e] = (serial.GetNE() - 1 - e) % Mpi::Size(Mpi::World());  // another partition
  }
  mfem::ParMesh mesh_repartitioned(Mpi::World(), serial, part.data());
  const auto m = AttributeMoments(mesh, {1})[0];
  CHECK(m[0] == 16.0);
  CHECK(std::abs(m[1] - 0.72) <= 1.0e-12);
  CHECK(MomentsMatch(m, AttributeMoments(mesh_repartitioned, {1})[0], 1.0e-12));
  const auto r = AttributeMoments(mesh_rotated, {1})[0];
  CHECK(r[0] == m[0]);
  CHECK(std::abs(r[1] - m[1]) <= 1.0e-12 * m[1]);
  CHECK(std::abs(r[2] - m[2]) <= 1.0e-12 * m[2]);
  CHECK_FALSE(MomentsMatch(m, r, 1.0e-9));
  // Half of the elements by position (every other local element is all of them when each
  // process holds one).
  std::vector<char> half(mesh.GetNE(), 0);
  mfem::Vector c;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, c);
    half[e] = (c(0) < 1.0);
  }
  CHECK_FALSE(MomentsMatch(m, AttributeMoments(mesh, {1}, half)[0], 1.0e-9));
}

TEST_CASE("Configuration hash of the environment", "[substructure][Serial]")
{
  // The hash of the configuration on an environment (domain attributes 2 and 3, boundary
  // attributes 4, 5, 8 and 9) sees no change off it, of postprocessing, or of the order of
  // entries and lists, but any change on it; without the excitations, neither the indices
  // nor the sources.
  using json = nlohmann::json;
  const json base = json::parse(R"({
    "Problem": {"Type": "Magnetostatic", "Output": "postpro"},
    "Model": {"Mesh": "mesh.msh", "Refinement": {}},
    "Domains": {
      "Materials": [{"Attributes": [1, 2], "Permeability": 2.0},
                    {"Attributes": [3], "Permeability": [5.0, 1.0, 1.0],
                     "MaterialAxes": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]}],
      "Postprocessing": {"Energy": [{"Index": 1, "Attributes": [2]}]}},
    "Boundaries": {
      "PEC": {"Attributes": [4, 7]},
      "Superconductor": [{"Attributes": [8], "PenetrationDepth": 0.1, "Thickness": 0.01}],
      "SurfaceCurrent": [{"Index": 1, "Elements": [{"Attributes": [5], "Direction": "+X"},
                                                   {"Attributes": [6], "Direction": "-X"}]}],
      "FluxLoop": [{"Index": 2, "FilmAttributes": [8], "HoleAttributes": [9]}],
      "Periodic": {"BoundaryPairs": [
          {"DonorAttributes": [4], "ReceiverAttributes": [9], "Translation": [1, 0, 0]},
          {"DonorAttributes": [6], "ReceiverAttributes": [7], "Translation": [0, 1, 0]}]},
      "Postprocessing": {"SurfaceFlux": [{"Index": 1, "Attributes": [5], "Type": "Magnetic"}]}},
    "Solver": {"Order": 2, "QuadratureOrderExtra": 0,
               "Substructuring": {"SaveModel": true}}})");
  const std::vector<int> attrs = {3, 2}, bdr = {9, 8, 5, 4};
  for (const bool excitations : {false, true})
  {
    CAPTURE(excitations);
    const auto hash = EnvironmentConfigHash(base, attrs, bdr, excitations);
    auto differs = [&](const std::function<void(json &)> &change)
    {
      json config = base;
      change(config);
      return EnvironmentConfigHash(config, attrs, bdr, excitations) != hash;
    };
    auto &mat = base["Domains"]["Materials"];
    // Off the environment, of postprocessing, the order, and the run.
    CHECK_FALSE(differs(
        [&](json &c)
        {
          c["Domains"]["Materials"] = {{{"Attributes", {3}},
                                        {"Permeability", mat[1]["Permeability"]},
                                        {"MaterialAxes", mat[1]["MaterialAxes"]}},
                                       {{"Attributes", {2, 2}}, {"Permeability", 2.0}},
                                       {{"Attributes", {1}}, {"Permeability", 7.0}}};
        }));
    CHECK_FALSE(differs([](json &c) { c["Boundaries"]["PEC"]["Attributes"] = {4}; }));
    CHECK_FALSE(
        differs([](json &c) { c["Boundaries"]["PEC"]["Attributes"] = {7, 4, 1, 4}; }));
    CHECK_FALSE(differs(
        [](json &c)
        { c["Boundaries"]["SurfaceCurrent"][0]["Elements"][1]["Direction"] = "+Y"; }));
    CHECK_FALSE(differs(
        [](json &c)
        {
          c["Domains"]["Postprocessing"]["Energy"][0]["Attributes"] = {3};
          c["Boundaries"]["Postprocessing"]["SurfaceFlux"][0]["Attributes"] = {4};
        }));
    CHECK_FALSE(differs(
        [](json &c)
        {
          c["Problem"]["Output"] = "online";
          c["Model"]["Mesh"] = "region.mesh";
          c["Model"]["Refinement"]["UniformLevels"] = 1;
          c["Solver"]["Substructuring"] = {{"ModelFile", "postpro/environment.model"}};
        }));
    CHECK_FALSE(differs(
        [](json &c)
        { c["Boundaries"]["Periodic"]["BoundaryPairs"][1]["Translation"] = {0, 2, 0}; }));
    // As parsed: a material, a number and a boundary written another way.
    CHECK_FALSE(differs([](json &c) { c["Domains"]["Materials"][0]["Permeability"] = 2; }));
    CHECK_FALSE(differs(
        [](json &c) { c["Domains"]["Materials"][0]["Permeability"] = {2.0, 2.0, 2.0}; }));
    CHECK_FALSE(differs(
        [](json &c)
        {
          c["Domains"]["Materials"][0]["MaterialAxes"] = {{0, 1, 0}, {1, 0, 0}, {0, 0, -1}};
        }));
    CHECK_FALSE(differs(
        [](json &c)
        {
          c["Boundaries"]["Ground"] = c["Boundaries"]["PEC"];
          c["Boundaries"].erase("PEC");
        }));
    // On the environment.
    CHECK(differs(
        [](json &c)
        { c["Boundaries"]["Periodic"]["BoundaryPairs"][0]["Translation"] = {2, 0, 0}; }));
    CHECK(differs([](json &c) { c["Domains"]["Materials"][1]["Permeability"][0] = 6.0; }));
    CHECK(differs([](json &c)
                  { c["Domains"]["Materials"][1]["MaterialAxes"][0] = {0, 1, 0}; }));
    CHECK(differs([](json &c) { c["Domains"]["Materials"][0]["Attributes"] = {1}; }));
    CHECK(differs([](json &c) { c["Domains"]["Materials"][1]["Attributes"] = {2, 3}; }));
    CHECK(differs([](json &c) { c["Boundaries"]["PEC"]["Attributes"] = {7}; }));
    CHECK(differs([](json &c) { c["Boundaries"]["PMC"]["Attributes"] = {9}; }));
    CHECK(differs([](json &c)
                  { c["Boundaries"]["Superconductor"][0]["PenetrationDepth"] = 0.2; }));
    CHECK(differs([](json &c) { c["Solver"]["Order"] = 3; }));
    CHECK(differs([](json &c) { c["Solver"]["QuadratureOrderExtra"] = 1; }));
    CHECK(differs([](json &c) { c["Model"]["CrackInternalBoundaryElements"] = true; }));
    CHECK(differs([](json &c) { c["Model"]["L0"] = 1.0e-5; }));
    // The polarity of a wave port, signal then ground, is ordered.
    auto polarity = [&](int signal, int ground)
    {
      json config = base;
      config["Boundaries"]["WavePort"] = {
          {{"Index", 3}, {"Attributes", {9}}, {"PolarityAttributes", {signal, ground}}}};
      return EnvironmentConfigHash(config, attrs, bdr, excitations);
    };
    CHECK(polarity(4, 5) != polarity(5, 4));
    CHECK(differs([](json &c) { c["Problem"]["Type"] = "Electrostatic"; }));
    // The excitations.
    CHECK(differs([](json &c) { c["Boundaries"]["FluxLoop"][0]["Index"] = 3; }) ==
          excitations);
    CHECK(
        differs([](json &c) { c["Boundaries"]["FluxLoop"][0]["HoleAttributes"] = {5}; }) ==
        excitations);
    CHECK(differs(
              [](json &c)
              {
                c["Boundaries"]["SurfaceCurrent"][0]["Elements"][0]["Direction"] = "+Y";
              }) == excitations);
  }
}

TEST_CASE("Environment records are those of any partition",
          "[substructure][Serial][Parallel]")
{
  // The boundary attributes next to a domain (either side of an interior boundary), the
  // moments of its elements and of the boundary elements within it (not those between the
  // domains), and so the record of an environment, are those of any partition; the record
  // survives its bytes, and other bytes are none.
  mfem::Mesh serial = MakeInteriorBoundaryBox();
  std::vector<int> part(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    part[e] = (serial.GetNE() - 1 - e) % Mpi::Size(Mpi::World());
  }
  mfem::ParMesh mesh(Mpi::World(), serial),
      repartitioned(Mpi::World(), serial, part.data());
  CHECK(BoundaryAttributesNextTo(mesh, {2}) == std::vector<int>{2, 3, 4, 5});
  CHECK(BoundaryAttributesNextTo(mesh, {1}) == std::vector<int>{1, 3, 4});
  const auto m = BoundaryAttributeMoments(mesh, {2, 3, 4, 5}, {2});
  REQUIRE(m.size() == 4);
  const double count[4] = {4.0, 16.0, 0.0, 4.0}, area[4] = {1.0, 4.0, 0.0, 1.0};
  for (int a = 0; a < 4; a++)
  {
    CHECK(m[a][0] == count[a]);
    CHECK(std::abs(m[a][1] - area[a]) <= 1.0e-12);
  }
  const auto config = nlohmann::json::parse(
      R"({"Domains": {"Materials": [{"Attributes": [2], "Permittivity": 2.0}]}})");
  const auto r = EnvironmentRecord::Make(mesh, {2}, config),
             s = EnvironmentRecord::Make(repartitioned, {2}, config);
  CHECK(r.bdr_attributes == s.bdr_attributes);
  CHECK(r.config_hash == s.config_hash);
  CHECK(r.excitations_hash == s.excitations_hash);
  for (const auto v : {&EnvironmentRecord::moments, &EnvironmentRecord::bdr_moments})
  {
    REQUIRE((r.*v).size() == (s.*v).size());
    for (std::size_t a = 0; a < (r.*v).size(); a++)
    {
      CHECK(MomentsMatch((r.*v)[a], (s.*v)[a], 1.0e-12));
    }
  }
  const auto bytes = r.Serialize();
  const auto t = EnvironmentRecord::Deserialize(bytes);
  REQUIRE(t);
  CHECK(t->attributes == r.attributes);
  CHECK(t->bdr_attributes == r.bdr_attributes);
  CHECK(t->moments == r.moments);
  CHECK(t->bdr_moments == r.bdr_moments);
  CHECK(t->config_hash == r.config_hash);
  CHECK(t->excitations_hash == r.excitations_hash);
  CHECK_FALSE(
      EnvironmentRecord::Deserialize(std::vector<char>(bytes.begin(), bytes.end() - 1)));
  auto longer = bytes;
  longer.push_back(0);
  CHECK_FALSE(EnvironmentRecord::Deserialize(longer));
  // The full mesh holds the environment (a mesh of the region alone is read with the
  // model's collar), and the record tells whether the excitations of the environment are
  // its own (a flux loop added next to it changes them, not its configuration).
  CHECK_FALSE(r.CheckMesh(mesh, config, 1.0e-9, false));
  CHECK(r.CheckMesh(mesh, config, 1.0e-9, true));
  CHECK(r.CheckConfig(config, {2}, false));
  auto excited = config;
  excited["Boundaries"]["FluxLoop"] = {{{"Index", 1},
                                        {"FilmAttributes", {3}},
                                        {"HoleAttributes", {4}},
                                        {"FluxAmounts", {1.0}},
                                        {"Direction", "+Z"}}};
  CHECK_FALSE(r.CheckConfig(excited, {2}, false));
  // A port next to the environment is of its configuration, but whether and how it is
  // excited is of its excitations.
  auto port = config;
  port["Boundaries"]["LumpedPort"] = {
      {{"Index", 1}, {"R", 50.0}, {"Attributes", {5}}, {"Direction", "+Z"}}};
  const auto q = EnvironmentRecord::Make(mesh, {2}, port);
  CHECK(q.config_hash != r.config_hash);
  port["Boundaries"]["LumpedPort"][0]["Excitation"] = true;
  port["Boundaries"]["LumpedPort"][0]["ExcitationAmplitude"] = 2.0;
  CHECK_FALSE(q.CheckConfig(port, {2}, false));
}

TEST_CASE("Boundaries and points of the region", "[substructure][Serial][Parallel]")
{
  // Unit cube with the region at x < 1/2 and interior boundaries at x = 1/4 (attribute 7)
  // and x = 1/2 (8), on processes alternating in x: the boundaries at x = 0 (5) and x = 1/4
  // border the region only, the one at x = 1 (3) the environment only, and y = 0 (2) and
  // x = 1/2 both. A probe is in the region if it is found in one of its elements, and one
  // on x = 1/2 is found on one side.
  mfem::Mesh cube = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON);
  mfem::Mesh serial(3, cube.GetNV(), cube.GetNE(), cube.GetNBE() + 32);
  for (int v = 0; v < cube.GetNV(); v++)
  {
    serial.AddVertex(cube.GetVertex(v));
  }
  mfem::Array<int> vtx;
  mfem::Vector c;
  for (int e = 0; e < cube.GetNE(); e++)
  {
    cube.GetElementVertices(e, vtx);
    cube.GetElementCenter(e, c);
    serial.AddHex(vtx.GetData(), (c(0) < 0.5) ? 1 : 2);
  }
  for (int b = 0; b < cube.GetNBE(); b++)
  {
    cube.GetBdrElementVertices(b, vtx);
    serial.AddBdrQuad(vtx.GetData(), cube.GetBdrAttribute(b));
  }
  for (int f = 0; f < cube.GetNFaces(); f++)
  {
    cube.GetFaceVertices(f, vtx);
    double lo = 1.0, hi = 0.0;
    for (int v : vtx)
    {
      lo = std::min(lo, cube.GetVertex(v)[0]);
      hi = std::max(hi, cube.GetVertex(v)[0]);
    }
    if (hi - lo < 1.0e-12 &&
        (std::abs(lo - 0.25) < 1.0e-12 || std::abs(lo - 0.5) < 1.0e-12))
    {
      serial.AddBdrQuad(vtx.GetData(), (lo < 0.4) ? 7 : 8);
    }
  }
  serial.FinalizeHexMesh(1, 0, true);
  std::vector<int> part(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    serial.GetElementCenter(e, c);
    part[e] = (static_cast<int>(4.0 * c(0)) + 4 * static_cast<int>(4.0 * c(1))) %
              Mpi::Size(Mpi::World());
  }
  mfem::ParMesh mesh(Mpi::World(), serial, part.data());
  const std::vector<int> region = {1};
  CHECK(BoundaryAttributesInRegion(mesh, region) == std::vector<int>{5, 7});
  CHECK(BoundaryAttributesInRegion(mesh, {2}) == std::vector<int>{3});
  CHECK(BoundaryAttributesInRegion(mesh, {1, 2}) ==
        std::vector<int>{1, 2, 3, 4, 5, 6, 7, 8});
#if defined(MFEM_USE_GSLIB)
  mesh.EnsureNodes();  // as a Palace mesh, for the point search
  std::map<int, config::ProbeData> probes;
  probes[1].center = {0.2, 0.4, 0.6};
  probes[2].center = {0.8, 0.4, 0.6};
  probes[3].center = {2.0, 0.4, 0.6};
  CHECK(fem::ProbesInDomains(probes, mesh, region) == std::vector<int>{1});
  CHECK(fem::ProbesInDomains(probes, mesh, {2}) == std::vector<int>{2});
  // A probe on the face between the domains is in both.
  std::map<int, config::ProbeData> on_gamma;
  on_gamma[1].center = {0.5, 0.4, 0.6};
  CHECK(fem::ProbesInDomains(on_gamma, mesh, region) == std::vector<int>{1});
  CHECK(fem::ProbesInDomains(on_gamma, mesh, {2}) == std::vector<int>{1});
#endif
}

TEST_CASE("Nédélec DOFs at the points of saved ones", "[substructure][Serial]")
{
  // Point-tangent DOFs u(p).t, with signatures (t_b, p_a t_b): a DOF at a saved point
  // matches whatever its tangent (another one, as a face DOF in another basis, or the
  // opposite one), a DOF off the saved points does not.
  auto add = [](std::vector<double> &sig, std::array<double, 3> p, std::array<double, 3> t)
  {
    sig.insert(sig.end(), t.begin(), t.end());
    for (int a = 0; a < 3; a++)
    {
      for (int b = 0; b < 3; b++)
      {
        sig.push_back(p[a] * t[b]);
      }
    }
  };
  std::vector<double> saved, candidates;
  add(saved, {0.1, 0.2, 0.3}, {1.0, 0.0, 0.0});
  add(saved, {0.5, -0.2, 0.0}, {0.0, 0.6, 0.8});
  add(saved, {0.5, 0.4, 0.0}, {0.0, 0.0, 1.0});
  add(candidates, {0.1, 0.2, 0.3}, {0.0, 1.0, 0.0});
  add(candidates, {0.5, -0.2, 0.0}, {0.0, -0.6, -0.8});
  add(candidates, {0.5, -0.2, 1.0e-6}, {0.0, 0.6, 0.8});
  add(candidates, {0.1 + 1.0e-12, 0.2, 0.3}, {1.0, 0.0, 0.0});
  add(candidates, {0.5, 0.4, 0.0}, {0.6, 0.8, 0.0});
  const auto match = MatchSignaturePoints(candidates, 12, saved, 12);
  REQUIRE(match.size() == 5);
  CHECK(match[0]);
  CHECK(match[1]);
  CHECK_FALSE(match[2]);
  CHECK(match[3]);
  CHECK(match[4]);
}

TEST_CASE("Versions of split Nédélec DOFs are matched by their sides",
          "[substructure][Serial]")
{
  // The versions of a DOF split by a two-sided film share its 12 moments and have side
  // moments of opposite signs; a DOF away from the film has none. An orientation flip
  // negates all 13 columns. Each current version must map to the saved version of its side
  // (of the same 12 moments, which alone would pair the first one with the wrong side).
  auto add = [](std::vector<double> &sig, std::array<double, 3> p, std::array<double, 3> t,
                double side)
  {
    sig.insert(sig.end(), t.begin(), t.end());
    for (int a = 0; a < 3; a++)
    {
      for (int b = 0; b < 3; b++)
      {
        sig.push_back(p[a] * t[b]);
      }
    }
    sig.push_back(side);
  };
  const std::array<double, 3> p = {0.0, 0.3, 0.0}, t = {0.0, 0.1, 0.0}, q = {0.5, 0.2, 0.1},
                              u = {0.1, 0.0, 0.05};
  const double side = 2.0e-3;
  std::vector<double> saved, current;
  add(saved, p, t, -side);
  add(saved, p, t, side);
  add(saved, q, u, 0.0);
  add(current, p, t, -side);
  add(current, q, {-u[0], -u[1], -u[2]}, 0.0);
  add(current, p, {-t[0], -t[1], -t[2]}, -side);
  const SignatureMap map = MatchSignatureBasis(current, saved, 13).value();
  REQUIRE(map.rows.size() == 3);
  using Entry = std::vector<std::pair<int, double>>;
  CHECK(map.rows[0] == Entry{{0, 1.0}});
  CHECK(map.rows[1] == Entry{{2, -1.0}});
  CHECK(map.rows[2] == Entry{{1, -1.0}});

  // A version whose side moment matches neither saved one is rejected, even though the
  // combinations of the saved versions reproduce it.
  current[12] *= 2.0;
  CHECK_FALSE(MatchSignatureBasis(current, saved, 13));
}

TEST_CASE("H1 DOFs at the points of saved ones", "[substructure][Serial]")
{
  // H1 signatures are the DOF coordinates: a DOF matches a saved one at its point, within
  // the matching tolerance, and not off it.
  const std::vector<double> saved = {0.1, 0.2, 0.3, 0.5, -0.2, 0.0},
                            candidates = {0.5, -0.2, 0.0,  0.1,   0.2 + 1.0e-12,
                                          0.3, 0.5,  -0.2, 1.0e-6};
  const auto match = MatchSignaturePoints(candidates, 3, saved, 3);
  REQUIRE(match.size() == 3);
  CHECK(match[0]);
  CHECK(match[1]);
  CHECK_FALSE(match[2]);
}

TEST_CASE("An interface DOF without counterpart is told by its point",
          "[substructure][Serial]")
{
  // A saved DOF without a current one at its point first, then a current one without a
  // saved one, in mesh length units; else, with every DOF at a point of the other's, that
  // their bases differ (as when Γ's faces are divided otherwise at the same points).
  const std::vector<double> saved = {0.1, 0.2, 0.3, 0.5, -0.2, 0.0};
  std::vector<char> saved_matched;
  MatchSignaturePoints({0.5, -0.2, 0.0, 0.1, 0.2, 0.3 + 1.0e-6}, 3, saved, 3,
                       &saved_matched);
  CHECK(saved_matched == std::vector<char>{0, 1});
  auto message = [&](const std::vector<double> &current)
  {
    return InterfaceDiffersMessage(current, 3, saved, 3, 10.0, "postpro/environment.model");
  };
  using Catch::Matchers::ContainsSubstring;
  CHECK_THAT(message({0.5, -0.2, 0.0, 0.1, 0.2, 0.4}),
             ContainsSubstring("at (1, 2, 3)") &&
                 ContainsSubstring("postpro/environment_interface.msh"));
  CHECK_THAT(message({0.5, -0.2, 0.0, 0.1, 0.2, 0.3, 0.7, 0.8, 0.9}),
             ContainsSubstring("at (7, 8, 9)"));
  CHECK_THAT(message({0.1, 0.2, 0.3, 0.5, -0.2, 0.0}),
             ContainsSubstring("in other bases") && !ContainsSubstring(" at (") &&
                 ContainsSubstring("postpro/environment_interface.msh"));

  // Nédélec DOFs: the two of a face, at its center in other bases on either side, and one
  // which the current interface holds at another point. That point is told, not the face's,
  // whose second saved DOF the first current one must not leave unmatched.
  auto nedelec = [](const std::array<double, 3> &x, const std::array<double, 3> &t)
  {
    std::vector<double> s(12);
    for (int b = 0; b < 3; b++)
    {
      s[b] = t[b];
      for (int a = 0; a < 3; a++)
      {
        s[3 + 3 * a + b] = x[a] * t[b];
      }
    }
    return s;
  };
  auto join = [](std::initializer_list<std::vector<double>> parts)
  {
    std::vector<double> v;
    for (const auto &p : parts)
    {
      v.insert(v.end(), p.begin(), p.end());
    }
    return v;
  };
  const std::array<double, 3> face = {0.1, 0.2, 0.3}, there = {0.5, -0.2, 0.0},
                              elsewhere = {0.5, -0.2, 0.1};
  const auto saved_nd =
      join({nedelec(face, {1.0e-3, 0.0, 0.0}), nedelec(face, {0.0, 1.0e-3, 0.0}),
            nedelec(there, {0.0, 0.0, 1.0e-3})});
  const auto current_nd =
      join({nedelec(face, {1.0e-3, 1.0e-3, 0.0}), nedelec(face, {1.0e-3, -1.0e-3, 0.0}),
            nedelec(elsewhere, {0.0, 0.0, 1.0e-3})});
  MatchSignaturePoints(current_nd, 12, saved_nd, 12, &saved_matched);
  CHECK(saved_matched == std::vector<char>{1, 1, 0});
  CHECK_THAT(InterfaceDiffersMessage(current_nd, 12, saved_nd, 12, 10.0,
                                     "postpro/environment.model"),
             ContainsSubstring("at (5, -2, 0)"));
}

TEST_CASE("Saved DOFs are matched in large sets", "[substructure][Serial]")
{
  // Random signatures, permuted, perturbed below the matching tolerance and, for Nédélec
  // DOFs, flipped: the map recovers the permutation and the flips. H1 DOFs (points) are
  // never flipped: points mirrored through the origin do not match.
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  const int n = 20000;
  for (const int width : {3, 12})
  {
    std::vector<double> saved(static_cast<std::size_t>(n) * width), current(saved.size());
    for (auto &x : saved)
    {
      x = u(gen);
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), gen);
    std::vector<double> sign(n);
    for (int g = 0; g < n; g++)
    {
      sign[g] = (width == 12 && g % 3 == 0) ? -1.0 : 1.0;
      for (int q = 0; q < width; q++)
      {
        current[static_cast<std::size_t>(g) * width + q] =
            sign[g] * saved[static_cast<std::size_t>(perm[g]) * width + q] +
            1.0e-10 * u(gen);
      }
    }
    const SignatureMap map = MatchSignatureBasis(current, saved, width).value();
    int wrong = 0;
    for (int g = 0; g < n; g++)
    {
      wrong += (map.rows[g] != std::vector<std::pair<int, double>>{{perm[g], sign[g]}});
    }
    CAPTURE(width);
    CHECK(wrong == 0);
    if (width == 3)
    {
      for (auto &x : current)
      {
        x = -x;
      }
      CHECK_FALSE(MatchSignatureBasis(current, saved, width));
    }
  }
}

TEST_CASE("Saved Nédélec DOFs are mapped across meshes and partitions",
          "[substructure][Serial][Parallel]")
{
  // The same tetrahedra in a different element and vertex order (so different face
  // orientations, as a different partition gives): the true-DOF bases of second-order
  // Nédélec elements differ beyond signs on the faces. The signature map must transform a
  // linear form and the mass matrix of one space into those of the other (dual quantities,
  // x_cur = M^-T x_saved), the matrix from the shares of its lower triangle onto a grid of
  // the processes, as a model's S_E is read (see RedistributeTriangle).
  //
  // Also elements of a few microns far from the origin of a chip some centimetres long, in
  // units of its length: their signatures are small against the matching tolerance (see
  // SignatureTolerance), and DOFs at nearby points with similar tangents must not be
  // paired.
  const int order = GENERATE(1, 2);
  const double side = GENERATE(1.0, 1.0e-4);
  CAPTURE(order, side);
  mfem::Mesh base =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, side, side, side);
  if (side < 1.0)
  {
    for (int v = 0; v < base.GetNV(); v++)
    {
      double *x = base.GetVertex(v);
      x[0] += 0.05;
      x[1] -= 0.01;
      x[2] += 0.002;
    }
  }
  mfem::Mesh perm(3, base.GetNV(), base.GetNE());
  const int nv = base.GetNV();
  for (int v = 0; v < nv; v++)
  {
    perm.AddVertex(base.GetVertex((v * 7) % nv));  // 7 and nv = 27 are coprime
  }
  std::vector<int> inv(nv);
  for (int v = 0; v < nv; v++)
  {
    inv[(v * 7) % nv] = v;
  }
  for (int e = base.GetNE() - 1; e >= 0; e--)
  {
    const int *ev = base.GetElement(e)->GetVertices();
    // An even permutation of the vertices keeps the orientation.
    perm.AddTet(inv[ev[1]], inv[ev[2]], inv[ev[0]], inv[ev[3]]);
  }
  perm.FinalizeTetMesh(1, 0, true);
  auto measure = [order](mfem::Mesh &serial, std::vector<double> &sig,
                         std::vector<double> &b, std::vector<double> &M)
  {
    mfem::ParMesh mesh(Mpi::World(), serial);
    mfem::ND_FECollection fec(order, 3);
    mfem::ParFiniteElementSpace fes(&mesh, &fec);
    const int nt = fes.GetTrueVSize();
    const int n = static_cast<int>(fes.GlobalTrueVSize());
    std::vector<int> index(nt);
    for (int i = 0; i < nt; i++)
    {
      index[i] = static_cast<int>(fes.GetMyTDofOffset()) + i;
    }
    sig = TrueDofSignatures(fes, index, n);
    // A linear form and the mass matrix, replicated (n is small).
    mfem::VectorFunctionCoefficient f(3,
                                      [](const mfem::Vector &x, mfem::Vector &v)
                                      {
                                        v.SetSize(3);
                                        v(0) = std::sin(3.0 * x(1)) + x(2);
                                        v(1) = x(0) * x(2) * x(2);
                                        v(2) = std::cos(2.0 * x(0) + x(1));
                                      });
    mfem::ParLinearForm lf(&fes);
    lf.AddDomainIntegrator(new mfem::VectorFEDomainLFIntegrator(f));
    lf.Assemble();
    std::unique_ptr<mfem::HypreParVector> bt(lf.ParallelAssemble());
    mfem::ParBilinearForm a(&fes);
    a.AddDomainIntegrator(new mfem::VectorFEMassIntegrator);
    a.Assemble();
    a.Finalize();
    std::unique_ptr<mfem::HypreParMatrix> A(a.ParallelAssemble());
    b.assign(n, 0.0);
    M.assign(static_cast<std::size_t>(n) * n, 0.0);
    mfem::Vector e(nt), Ae(nt);
    for (int j = 0; j < n; j++)
    {
      e = 0.0;
      const int jl = j - static_cast<int>(fes.GetMyTDofOffset());
      if (jl >= 0 && jl < nt)
      {
        e(jl) = 1.0;
      }
      A->Mult(e, Ae);
      const double *ae = Ae.HostRead();
      for (int i = 0; i < nt; i++)
      {
        M[static_cast<std::size_t>(j) * n + index[i]] = ae[i];
      }
    }
    const double *bh = bt->HostRead();
    for (int i = 0; i < nt; i++)
    {
      b[index[i]] = bh[i];
    }
    MPI_Allreduce(MPI_IN_PLACE, b.data(), n, MPI_DOUBLE, MPI_SUM, Mpi::World());
    MPI_Allreduce(MPI_IN_PLACE, M.data(), n * n, MPI_DOUBLE, MPI_SUM, Mpi::World());
  };
  std::vector<double> sig_s, b_s, M_s, sig_c, b_c, M_c;
  measure(base, sig_s, b_s, M_s);
  measure(perm, sig_c, b_c, M_c);
  const SignatureMap map = MatchSignatureBasis(sig_c, sig_s, 12).value();
  int blocks = 0;
  for (const auto &r : map.rows)
  {
    blocks += (r.size() > 1);
  }
  if (order > 1)
  {
    CHECK(blocks > 0);  // face DOFs whose basis is not a signed permutation of the other's
  }
  const auto b = map.DualRows(b_s, 1);
  const int n = static_cast<int>(b_s.size());
  std::vector<std::vector<std::pair<int, double>>> to(n);
  for (int g = 0; g < n; g++)
  {
    for (const auto &[a, c] : map.rows[g])
    {
      to[a].emplace_back(g, c);
    }
  }
  MPI_Comm comm = Mpi::World();
  const BlockCyclicGrid grid(comm, n, Mpi::Size(comm), 2);
  std::vector<double> M(grid.LocalSize(), 0.0);
  RedistributeTriangle<double>(
      comm, n,
      [&](long long e, long long m, double *x)
      {
        auto [a, c] = TriangleEntry(n, e);
        for (long long k = 0; k < m; k++)
        {
          x[k] = M_s[static_cast<std::size_t>(c) * n + a];
          if (++a == n)
          {
            a = ++c;
          }
        }
      },
      to, [&](int g, int h) { return grid.Owner(g, h); },
      [&](int g, int h) { return grid.LocalIndex(g, h); }, M);
  double db = 0.0, mb = 0.0, dM[2] = {0.0, 0.0};
  for (std::size_t i = 0; i < b.size(); i++)
  {
    db = std::max(db, std::abs(b[i] - b_c[i]));
    mb = std::max(mb, std::abs(b_c[i]));
  }
  for (int jl = 0; jl < grid.LocalCols(); jl++)
  {
    for (int il = 0; il < grid.LocalRows(); il++)
    {
      const double ref =
          M_c[static_cast<std::size_t>(grid.GlobalCol(jl)) * n + grid.GlobalRow(il)];
      dM[0] = std::max(
          dM[0], std::abs(M[il + static_cast<std::size_t>(grid.LeadingDim()) * jl] - ref));
      dM[1] = std::max(dM[1], std::abs(ref));
    }
  }
  Mpi::GlobalMax(2, dM, comm);
  CAPTURE(blocks, db, mb, dM[0], dM[1]);
  CHECK(db <= 1.0e-12 * mb);
  CHECK(dM[0] <= 1.0e-12 * dM[1]);
}

namespace
{

// The redistribution of the lower triangle of a symmetric n x n matrix S, each process
// holding its share, through a signed permutation of its DOFs (S_cur(g, h) = s_g s_h
// S(p_g, p_h), or S without it), onto the rows of a block of DOFs on each process and onto
// a block cyclic grid of all of them, against S_cur on every process.
template <typename T>
void CheckTriangleRedistribution(int n, bool mapped)
{
  MPI_Comm comm = Mpi::World();
  const int nranks = Mpi::Size(comm), rank = Mpi::Rank(comm);
  // The entries of S, each computed once, so that each use of one is the same value.
  std::vector<T> S(static_cast<std::size_t>(n) * n);
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j <= i; j++)
    {
      if constexpr (std::is_same_v<T, double>)
      {
        S[static_cast<std::size_t>(i) * n + j] = std::sin(1.0 + i + 3.1 * j);
      }
      else
      {
        S[static_cast<std::size_t>(i) * n + j] =
            T(std::sin(1.0 + i + 3.1 * j), std::cos(0.5 * i - 2.0 * j));
      }
      S[static_cast<std::size_t>(j) * n + i] = S[static_cast<std::size_t>(i) * n + j];
    }
  }
  auto value = [&](int a, int b) { return S[static_cast<std::size_t>(a) * n + b]; };
  std::vector<int> perm(n);
  std::iota(perm.begin(), perm.end(), 0);
  std::mt19937 rng(7);
  std::shuffle(perm.begin(), perm.end(), rng);
  std::vector<int> saved(n);
  std::vector<std::vector<std::pair<int, double>>> to;
  if (mapped)
  {
    to.resize(n);
    for (int a = 0; a < n; a++)
    {
      to[a] = {{perm[a], (a % 3 == 0) ? -1.0 : 1.0}};
      saved[perm[a]] = a;
    }
  }
  auto expected = [&](int g, int h)
  {
    if (!mapped)
    {
      return value(g, h);
    }
    const int a = saved[g], b = saved[h];
    return ((a % 3 == 0) ? -1.0 : 1.0) * ((b % 3 == 0) ? -1.0 : 1.0) * value(a, b);
  };
  auto read = [&](long long e, long long m, T *x)
  {
    long long b = 0;
    while (TriangleColumnStart(n, b + 1) <= e)
    {
      b++;
    }
    long long a = b + (e - TriangleColumnStart(n, b));
    for (long long k = 0; k < m; k++)
    {
      x[k] = value(static_cast<int>(a), static_cast<int>(b));
      if (++a == n)
      {
        a = ++b;
      }
    }
  };

  // The rows [n r / p, n (r + 1) / p) on process r.
  auto first = [&](int r)
  { return static_cast<int>(static_cast<long long>(n) * r / nranks); };
  std::vector<T> rows(static_cast<std::size_t>(first(rank + 1) - first(rank)) * n, T(0.0));
  RedistributeTriangle<T>(
      comm, n, read, to,
      [&](int g, int)
      {
        int q = 0;
        while (first(q + 1) <= g)
        {
          q++;
        }
        return q;
      },
      [&](int g, int h) { return static_cast<std::size_t>(g - first(rank)) * n + h; },
      rows);
  double err = 0.0;
  for (int g = first(rank); g < first(rank + 1); g++)
  {
    for (int h = 0; h < n; h++)
    {
      err = std::max(err, std::abs(rows[static_cast<std::size_t>(g - first(rank)) * n + h] -
                                   expected(g, h)));
    }
  }

  // The grid of all processes, in blocks of 4.
  const BlockCyclicGrid grid(comm, n, nranks, 4);
  std::vector<T> local(grid.LocalSize(), T(0.0));
  RedistributeTriangle<T>(
      comm, n, read, to, [&](int g, int h) { return grid.Owner(g, h); },
      [&](int g, int h) { return grid.LocalIndex(g, h); }, local);
  for (int jl = 0; jl < grid.LocalCols(); jl++)
  {
    for (int il = 0; il < grid.LocalRows(); il++)
    {
      const int g = grid.GlobalRow(il), h = grid.GlobalCol(jl);
      err = std::max(err, std::abs(local[grid.LocalIndex(g, h)] - expected(g, h)));
    }
  }

  // Back to the share of each process of the lower triangle, from the grid.
  const auto share = ShareFromGrid(grid, local);
  const auto range = TriangleShare(n, comm);
  REQUIRE(share.size() == static_cast<std::size_t>(range[1] - range[0]));
  const auto entry = TriangleEntry(n, range[0]);
  long long a = entry[0], b = entry[1];
  for (const T v : share)
  {
    err = std::max(err, std::abs(v - expected(static_cast<int>(a), static_cast<int>(b))));
    if (++a == n)
    {
      a = ++b;
    }
  }
  Mpi::GlobalMax(1, &err, comm);
  CHECK(err == 0.0);
}

}  // namespace

TEST_CASE("Saved lower triangles are redistributed onto rows and process grids",
          "[substructure][Serial][Parallel]")
{
  const int n = GENERATE(1, 2, 37);
  const bool mapped = GENERATE(false, true);
  CAPTURE(n, mapped);
  CheckTriangleRedistribution<double>(n, mapped);
  CheckTriangleRedistribution<std::complex<double>>(n, mapped);
}

TEST_CASE("The imaginary part of a lower triangle of low rank is found from its shares",
          "[substructure][Serial][Parallel]")
{
  // S = A + i B, A real symmetric of norm about 1, and B of rank 7 (orthonormal columns V)
  // whose eigenvalues reach below tol ‖S‖₂, of rank 80 (beyond a first range of 64), zero,
  // or of full rank, or S zero; each process its share.
  MPI_Comm comm = Mpi::World();
  const auto row = GENERATE(table<int, std::string>({{1, "low rank"},
                                                     {40, "low rank"},
                                                     {201, "low rank"},
                                                     {201, "high rank"},
                                                     {1, "zero"},
                                                     {40, "zero"},
                                                     {201, "zero"},
                                                     {1, "full rank"},
                                                     {40, "full rank"},
                                                     {201, "full rank"},
                                                     {40, "null"}}));
  const int n = std::get<0>(row);
  const std::string kind = std::get<1>(row);
  CAPTURE(n, kind);
  constexpr double tol = 1.0e-14;
  std::vector<double> mu;
  if (kind == "low rank")
  {
    mu = {1.0e-3, -2.0e-5, 1.0e-7, -3.0e-9, 1.0e-11, 1.0e-13, 1.0e-16};
  }
  else if (kind == "high rank")
  {
    for (int c = 0; c < 80; c++)
    {
      mu.push_back(((c % 2) ? -1.0e-3 : 1.0e-3) * std::pow(0.9, c));
    }
  }
  std::mt19937_64 gen(42);
  std::normal_distribution<double> normal;
  auto symmetric = [&](double scale)
  {
    std::vector<double> X(static_cast<std::size_t>(n) * n);
    for (int j = 0; j < n; j++)
    {
      for (int i = j; i < n; i++)
      {
        X[i + j * n] = X[j + i * n] = scale * normal(gen) / std::sqrt(n);
      }
    }
    return X;
  };
  const auto A = (kind == "null") ? std::vector<double>(static_cast<std::size_t>(n) * n)
                                  : symmetric(1.0);
  std::vector<double> B(static_cast<std::size_t>(n) * n, 0.0);
  int expected = 0;
  if (!mu.empty())
  {
    // Orthonormal V by Gram-Schmidt of normal vectors.
    const int r = std::min<int>(n, static_cast<int>(mu.size()));
    std::vector<std::vector<double>> V;
    while (static_cast<int>(V.size()) < r)
    {
      std::vector<double> v(n);
      for (auto &x : v)
      {
        x = normal(gen);
      }
      for (int pass = 0; pass < 2; pass++)
      {
        for (const auto &u : V)
        {
          const double d = std::inner_product(u.begin(), u.end(), v.begin(), 0.0);
          for (int i = 0; i < n; i++)
          {
            v[i] -= d * u[i];
          }
        }
      }
      const double nv = std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0));
      for (auto &x : v)
      {
        x /= nv;
      }
      V.push_back(v);
    }
    for (int c = 0; c < r; c++)
    {
      expected += (std::abs(mu[c]) > 1.0e-14);
      for (int j = 0; j < n; j++)
      {
        for (int i = 0; i < n; i++)
        {
          B[i + j * n] += mu[c] * V[c][i] * V[c][j];
        }
      }
    }
  }
  else if (kind == "full rank")
  {
    B = symmetric(1.0e-2);
  }
  const auto range = TriangleShare(n, comm);
  auto [a, b] = TriangleEntry(n, range[0]);
  std::vector<std::complex<double>> share;
  for (long long e = range[0]; e < range[1]; e++)
  {
    share.emplace_back(A[a + b * n], B[a + b * n]);
    if (++a == n)
    {
      a = ++b;
    }
  }
  const double norm = TriangleNorm(comm, n, share);
  CHECK((norm > 0.0) == (kind != "null"));
  const int max_rank = (n == 1) ? 1 : (n == 201 && kind != "low rank") ? 100 : 10;
  const auto part = LowRankImaginaryPart(comm, n, share, norm, tol, max_rank);
  if (kind == "full rank" && n > max_rank)
  {
    CHECK(!part);
    return;
  }
  if (!mu.empty())
  {
    // A bound below the rank refuses it.
    CHECK(!LowRankImaginaryPart(comm, n, share, norm, tol, expected - 1));
  }
  REQUIRE(part);
  if (kind == "zero" || kind == "null")
  {
    CHECK(part->Rank() == 0);
  }
  if (!mu.empty())
  {
    CHECK(part->Rank() == expected);
  }
  // The eigenvalues the same on every process, and on rank 0 U Λ U^T reproduces B to the
  // tolerance, with orthonormal columns.
  const int r = part->Rank();
  double sum = std::accumulate(part->lambda.begin(), part->lambda.end(), 0.0), lo = sum,
         hi = sum;
  int r_lo = r, r_hi = r;
  Mpi::GlobalMin(1, &lo, comm);
  Mpi::GlobalMax(1, &hi, comm);
  Mpi::GlobalMin(1, &r_lo, comm);
  Mpi::GlobalMax(1, &r_hi, comm);
  CHECK(lo == hi);
  CHECK(r_lo == r_hi);
  if (!Mpi::Root(comm))
  {
    CHECK(part->U.empty());
    return;
  }
  REQUIRE(part->U.size() == static_cast<std::size_t>(n) * r);
  double err = 0.0, orth = 0.0;
  for (int j = 0; j < n; j++)
  {
    for (int i = 0; i < n; i++)
    {
      double x = 0.0;
      for (int c = 0; c < r; c++)
      {
        x += part->U[i + c * n] * part->lambda[c] * part->U[j + c * n];
      }
      err = std::max(err, std::abs(x - B[i + j * n]));
    }
  }
  for (int c = 0; c < r; c++)
  {
    for (int d = 0; d < r; d++)
    {
      double x = 0.0;
      for (int i = 0; i < n; i++)
      {
        x += part->U[i + c * n] * part->U[i + d * n];
      }
      orth = std::max(orth, std::abs(x - (c == d)));
    }
  }
  CHECK(err <= 10.0 * tol * norm);
  CHECK(orth <= 1.0e-12);
}

TEST_CASE("The 2-norm of a lower triangle from its shares",
          "[substructure][Serial][Parallel]")
{
  // A diagonal matrix of entries d_i (complex, or their real parts), whose 2-norm is the
  // largest |d_i|, which the estimate approaches from below.
  MPI_Comm comm = Mpi::World();
  const int n = 37;
  std::vector<std::complex<double>> d(n);
  for (int i = 0; i < n; i++)
  {
    d[i] = {std::cos(0.7 * i), std::sin(1.3 * i) + 0.1 * i};
  }
  const auto range = TriangleShare(n, comm);
  auto [a, b] = TriangleEntry(n, range[0]);
  std::vector<std::complex<double>> share;
  std::vector<double> share_r;
  for (long long e = range[0]; e < range[1]; e++)
  {
    share.push_back((a == b) ? d[a] : 0.0);
    share_r.push_back(share.back().real());
    if (++a == n)
    {
      a = ++b;
    }
  }
  double max_c = 0.0, max_r = 0.0;
  for (const auto &v : d)
  {
    max_c = std::max(max_c, std::abs(v));
    max_r = std::max(max_r, std::abs(v.real()));
  }
  for (const auto &[norm, max] : {std::pair{TriangleNorm(comm, n, share), max_c},
                                  std::pair{TriangleNorm(comm, n, share_r), max_r}})
  {
    CHECK(norm <= max * (1.0 + 1.0e-12));
    CHECK(norm >= 0.98 * max);
  }
}

TEST_CASE("The parts of a model record pass through rank 0 in chunks",
          "[substructure][Serial][Parallel]")
{
  // Rank q holds 3 q + 2 doubles, but rank 1 none; a chunk of 1 or 4 doubles holds part of
  // those of a rank, the largest one all of them.
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  const std::size_t chunk = GENERATE(1, 4, 1000);
  auto count = [](int q) { return (q == 1) ? 0 : 3 * q + 2; };
  auto value = [](int q, int i) { return 100.0 * q + i; };
  std::vector<long long> size(nranks);
  for (int q = 0; q < nranks; q++)
  {
    size[q] = count(q);
  }
  std::vector<double> x(count(rank)), expected;
  for (int i = 0; i < count(rank); i++)
  {
    x[i] = value(rank, i);
  }
  std::vector<double> got;
  std::size_t most = 0;
  ToRoot<double>(comm, x, size, chunk,
                 [&](const double *y, std::size_t n)
                 {
                   got.insert(got.end(), y, y + n);
                   most = std::max(most, n);
                 });
  for (int q = 0; Mpi::Root(comm) && q < nranks; q++)
  {
    for (int i = 0; i < count(q); i++)
    {
      expected.push_back(value(q, i));
    }
  }
  CHECK(got == expected);
  CHECK(most <= chunk);
}

namespace
{

// The sections of an interface file by name, without their name and end lines.
std::map<std::string, std::vector<std::string>> InterfaceSections(const std::string &text)
{
  std::istringstream in(text);
  std::map<std::string, std::vector<std::string>> sections;
  for (std::string line, name; std::getline(in, line);)
  {
    if (line.starts_with("$End"))
    {
      name.clear();
    }
    else if (line.starts_with("$"))
    {
      name = line;
    }
    else
    {
      sections[name].push_back(line);
    }
  }
  return sections;
}

std::string ReadText(const std::string &path)
{
  std::ifstream in(path);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// n^3 cubes in tetrahedra, of the given geometric order, split at x = 0.5 into the region
// (1) and the environment (2), numbered the other way round with reversed.
mfem::Mesh SplitCube(int n, int order, bool reversed = false)
{
  auto mesh = mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON);
  if (reversed)
  {
    mfem::Array<int> ordering(mesh.GetNE());
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      ordering[e] = mesh.GetNE() - 1 - e;
    }
    mesh.ReorderElements(ordering);
  }
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Vector c;
    mesh.GetElementCenter(e, c);
    mesh.SetAttribute(e, (c(0) < 0.5) ? 1 : 2);
  }
  mesh.SetAttributes();
  if (order > 1)
  {
    mesh.SetCurvature(order);
  }
  return mesh;
}

// A copy of a serial mesh with its boundary elements taking the attributes given by
// attribute(be), or dropped where it gives 0.
template <typename Attribute>
mfem::Mesh WithBoundary(const mfem::Mesh &m, const Attribute &attribute)
{
  mfem::Mesh out(m.Dimension(), m.GetNV(), m.GetNE(), 0, m.SpaceDimension());
  for (int v = 0; v < m.GetNV(); v++)
  {
    out.AddVertex(m.GetVertex(v));
  }
  for (int e = 0; e < m.GetNE(); e++)
  {
    out.AddElement(m.GetElement(e)->Duplicate(&out));
  }
  for (int be = 0; be < m.GetNBE(); be++)
  {
    if (const int a = attribute(be); a > 0)
    {
      mfem::Element *el = m.GetBdrElement(be)->Duplicate(&out);
      el->SetAttribute(a);
      out.AddBdrElement(el);
    }
  }
  out.FinalizeTopology(false);
  out.Finalize(false, false);
  if (const mfem::GridFunction *nodes = m.GetNodes())
  {
    out.SetCurvature(nodes->FESpace()->GetMaxElementOrder(), false, m.SpaceDimension(),
                     nodes->FESpace()->GetOrdering());
    mfem::Array<int> vdofs, out_vdofs;
    mfem::Vector values;
    for (int e = 0; e < m.GetNE(); e++)
    {
      nodes->FESpace()->GetElementVDofs(e, vdofs);
      nodes->GetSubVector(vdofs, values);
      out.GetNodes()->FESpace()->GetElementVDofs(e, out_vdofs);
      out.GetNodes()->SetSubVector(out_vdofs, values);
    }
  }
  return out;
}

}  // namespace

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "The interface of a curved mesh shares its nodes",
                 "[substructure][Serial][Parallel]")
{
  // Γ of a second-order mesh of n^3 cubes split at x = 0.5 (n^2 squares of two triangles):
  // six-node triangles on its (n + 1)^2 vertices and 3 n^2 + 2 n edges, with the attribute
  // after the cube's six. The mesh of the region alone holds the region's elements, with
  // Γ's faces as boundary elements of that attribute.
  constexpr int n = 2;
  auto serial = SplitCube(n, 2);
  mfem::ParMesh mesh(Mpi::World(), serial);
  mfem::H1_FECollection fec(1, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  const auto model = (temp_dir / "curved.model").string();
  const auto records =
      WriteRegionMesh(model, fespace, {1}, {2},
                      std::vector<char>(fespace.GetTrueVSize(), 0), 1.0, 1.0e-6, {});
  CHECK(records.written);
  Mpi::Barrier(Mpi::World());
  const std::string text = ReadText(InterfaceMeshPath(model));
  auto sections = InterfaceSections(text);
  CHECK(std::stoi(sections["$Nodes"].front()) == (n + 1) * (n + 1) + 3 * n * n + 2 * n);
  REQUIRE(std::stoi(sections["$Elements"].front()) == 2 * n * n);
  for (std::size_t i = 1; i < sections["$Elements"].size(); i++)
  {
    std::istringstream element(sections["$Elements"][i]);
    int id, type, ntags, attribute;
    element >> id >> type >> ntags >> attribute;
    CHECK(type == 9);
    CHECK(attribute == 7);
  }
  CHECK(sections["$PalaceInterface"] ==
        std::vector<std::string>{"version 1", "geometric_order 2", "order 1",
                                 "length_unit 9.9999999999999995e-07"});
  mfem::Mesh region(RegionMeshPath(model).c_str(), 1, 0, false);
  CHECK(RegionElementsOnly(region, {1}));
  CHECK(2 * region.GetNE() == serial.GetNE());
  int gamma = 0;
  for (int be = 0; be < region.GetNBE(); be++)
  {
    gamma += (region.GetBdrAttribute(be) == 7);
  }
  CHECK(gamma == 2 * n * n);
  if (Mpi::Root(Mpi::World()))
  {
    // Γ the model holds is the file, and without an environment element written its
    // collar is empty.
    CHECK(records.interface == text);
    CHECK(records.collar == "palace_collar 2 0\n");
  }
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "The interface file is Γ's, whatever the mesh's numbering",
                 "[substructure][Serial][Parallel]")
{
  // Γ of a second-order mesh of n^3 cubes split at x = 0.5, written from the mesh and from
  // the mesh with its elements, and so its vertices and faces, numbered the other way
  // round.
  constexpr int n = 2;
  std::vector<std::string> files;
  for (bool reversed : {false, true})
  {
    auto serial = SplitCube(n, 2, reversed);
    mfem::ParMesh mesh(Mpi::World(), serial);
    mfem::H1_FECollection fec(1, 3);
    mfem::ParFiniteElementSpace fespace(&mesh, &fec);
    const auto model = (temp_dir / ("numbered_" + std::to_string(reversed) + ".model"));
    WriteRegionMesh(model.string(), fespace, {1}, {2},
                    std::vector<char>(fespace.GetTrueVSize(), 0), 1.0, 1.0e-6, {});
    Mpi::Barrier(Mpi::World());
    files.push_back(ReadText(InterfaceMeshPath(model.string())));
  }
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  CHECK(files[0] == files[1]);

  // The nodes by their coordinates, each face from its least node with its normal out of
  // the region (+x), the faces by their nodes.
  const InterfaceFaces gamma = ParseInterface(files[0]);
  REQUIRE(gamma.faces.size() == 2 * n * n);
  CHECK(std::ranges::is_sorted(gamma.nodes));
  std::vector<std::vector<int>> keys;
  for (const auto &face : gamma.faces)
  {
    CHECK(face[0] == *std::min_element(face.begin(), face.begin() + 3));
    const auto &a = gamma.nodes[face[0]], &b = gamma.nodes[face[1]],
               &c = gamma.nodes[face[2]];
    CHECK((b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]) > 0.0);
    keys.emplace_back(face.begin(), face.begin() + 3);
    std::ranges::sort(keys.back());
  }
  CHECK(std::ranges::is_sorted(keys));
}

namespace
{

// Each element of a mesh by its vertices (rounded), with its attribute and nodes (if any).
std::map<std::vector<long long>, std::pair<int, std::vector<long long>>>
ElementsByVertices(const mfem::Mesh &m)
{
  std::map<std::vector<long long>, std::pair<int, std::vector<long long>>> els;
  auto key = [sdim = m.SpaceDimension()](const double *x, std::vector<long long> &k)
  {
    for (int d = 0; d < sdim; d++)
    {
      k.push_back(std::llround(1.0e9 * x[d]));
    }
  };
  mfem::Array<int> v, vdofs;
  mfem::Vector values;
  for (int e = 0; e < m.GetNE(); e++)
  {
    m.GetElementVertices(e, v);
    std::vector<std::vector<long long>> corners;
    for (int i : v)
    {
      corners.emplace_back();
      key(m.GetVertex(i), corners.back());
    }
    std::ranges::sort(corners);
    std::vector<long long> k;
    for (const auto &c : corners)
    {
      k.insert(k.end(), c.begin(), c.end());
    }
    std::vector<long long> n;
    if (m.GetNodes())
    {
      m.GetNodes()->FESpace()->GetElementVDofs(e, vdofs);
      m.GetNodes()->GetSubVector(vdofs, values);
      for (int i = 0; i < values.Size(); i++)
      {
        n.push_back(std::llround(1.0e9 * values(i)));
      }
    }
    els[k] = {m.GetAttribute(e), n};
  }
  return els;
}

// The boundary elements of a mesh by attribute.
std::map<int, int> BoundaryAttributeCounts(const mfem::Mesh &m)
{
  std::map<int, int> n;
  for (int be = 0; be < m.GetNBE(); be++)
  {
    n[m.GetBdrAttribute(be)]++;
  }
  return n;
}

}  // namespace

TEST_CASE_METHOD(palace::test::SharedTempDir, "A mesh of the region takes its collar back",
                 "[substructure][Serial]")
{
  // A curved model's mesh of the region (1) and its collar (2), split: the region alone, Γ
  // and the collar the model holds, added back, give each element with its nodes, and the
  // boundary elements. With a vertex of Γ moved, the face there is told.
  auto mesh =
      mfem::Mesh::MakeCartesian3D(3, 2, 2, mfem::Element::TETRAHEDRON, 1.5, 1.0, 1.0);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Vector c;
    mesh.GetElementCenter(e, c);
    mesh.SetAttribute(e, (c(0) < 0.5) ? 1 : 2);
  }
  mesh.SetAttributes();
  mesh.SetCurvature(2);
  mfem::GridFunction &nodes = *mesh.GetNodes();
  mfem::VectorFunctionCoefficient bend(3,
                                       [](const mfem::Vector &x, mfem::Vector &y)
                                       {
                                         y = x;
                                         y(1) += 0.05 * std::sin(3.0 * x(0)) * x(2);
                                       });
  nodes.ProjectCoefficient(bend);
  const std::string path = (temp_dir / "collar_region.mesh").string();
  {
    std::ofstream out(path);
    out.precision(std::numeric_limits<double>::max_digits10);
    mesh.Print(out);
  }
  mfem::Mesh model(path.c_str(), 1, 0, false);
  auto parts = SplitRegionMesh(model, {1}, std::vector<char>(model.GetNE(), 1),
                               model.bdr_attributes.Max() + 1, 0, 1, 1.0e-6);
  CHECK(RegionElementsOnly(parts.region, {1}));
  const auto merged = AddRegionCollar(parts.region, parts.interface, parts.collar, "Γ.msh");
  REQUIRE(merged->GetNE() == model.GetNE());
  CHECK(BoundaryAttributeCounts(*merged) == BoundaryAttributeCounts(model));
  CHECK(ElementsByVertices(*merged) == ElementsByVertices(model));

  // A vertex of Γ moved off it.
  mfem::Array<int> v;
  int moved = -1;
  for (int f = 0; f < parts.region.GetNumFaces() && moved < 0; f++)
  {
    int e1, e2;
    parts.region.GetFaceElements(f, &e1, &e2);
    parts.region.GetFaceVertices(f, v);
    if (e2 < 0 && std::abs(parts.region.GetVertex(v[0])[0] - 0.5) < 1.0e-12)
    {
      moved = v[0];
    }
  }
  REQUIRE(moved >= 0);
  parts.region.GetVertex(moved)[1] += 1.0e-3;
  CHECK_THROWS_WITH(AddRegionCollar(parts.region, parts.interface, parts.collar, "Γ.msh"),
                    Catch::Matchers::ContainsSubstring(
                        "does not hold the face of the model's interface"));
}

TEST_CASE("A mesh of the region alone is checked against Γ", "[substructure][Serial]")
{
  // The region (x < 0.5) of a second-order mesh of a cube, its collar the environment
  // elements of a quarter of Γ, and meshes of the region alone that differ from the model's
  // on Γ: refined, with its faces divided otherwise (the diagonals of its squares flipped),
  // with its faces moved off it, with Γ's attribute on another face, and without the
  // boundary elements on Γ, which the faces of Γ off the collar take back.
  auto model = SplitCube(2, 2);
  const int gamma = 7;  // after the six faces of the cube
  std::vector<char> collar(model.GetNE(), 0);
  int uncovered = 0, ncollar = 0;  // Γ's faces off the collar, and its elements
  {
    mfem::Vector c;
    for (int e = 0; e < model.GetNE(); e++)
    {
      model.GetElementCenter(e, c);
      collar[e] = (model.GetAttribute(e) == 2 && c(1) < 0.5 && c(2) < 0.5);
      ncollar += collar[e];
    }
    for (int f = 0; f < model.GetNumFaces(); f++)
    {
      int e1, e2;
      model.GetFaceElements(f, &e1, &e2);
      if (e1 >= 0 && e2 >= 0 && model.GetAttribute(e1) != model.GetAttribute(e2))
      {
        uncovered += !collar[(model.GetAttribute(e1) == 2) ? e1 : e2];
      }
    }
  }
  REQUIRE(uncovered == 6);
  auto parts = SplitRegionMesh(model, {1}, collar, gamma, 0, 1, 1.0e-6);
  auto add = [&](mfem::Mesh &region)
  { return AddRegionCollar(region, parts.interface, parts.collar, "Γ.msh"); };
  // The faces of Γ's attribute on the region's side.
  auto gamma_faces = [&](const mfem::Mesh &m)
  {
    int count = 0;
    for (int be = 0; be < m.GetNBE(); be++)
    {
      int e, info;
      m.GetBdrElementAdjacentElement(be, e, info);
      count += (m.GetBdrAttribute(be) == gamma && m.GetAttribute(e) == 1);
    }
    return count;
  };
  using Catch::Matchers::ContainsSubstring;

  SECTION("As written")
  {
    const auto merged = add(parts.region);
    CHECK(gamma_faces(*merged) == uncovered);
    CHECK(merged->GetNE() == parts.region.GetNE() + ncollar);
  }
  SECTION("Refined")
  {
    mfem::Mesh region(parts.region);
    region.UniformRefinement();
    CHECK_THROWS_WITH(add(region),
                      ContainsSubstring("does not hold the face of the model's interface"));
  }
  SECTION("With its faces divided otherwise")
  {
    // Mirrored in y: every vertex of Γ stays, and the diagonals of its squares flip (read
    // back, for the vertices of the curved mesh and its orientation).
    mfem::Mesh mirrored(parts.region);
    mirrored.Transform(
        [](const mfem::Vector &x, mfem::Vector &y)
        {
          y = x;
          y(1) = 1.0 - x(1);
        });
    std::stringstream text;
    text.precision(std::numeric_limits<double>::max_digits10);
    mirrored.Print(text);
    mfem::Mesh region(text, 1, 0, true);
    CHECK_THROWS_WITH(add(region),
                      ContainsSubstring("does not hold the face of the model's interface"));
  }
  SECTION("With its nodes off Γ")
  {
    // The second-order nodes of Γ moved off its plane, its vertices kept.
    mfem::Mesh region(parts.region);
    region.Transform(
        [](const mfem::Vector &x, mfem::Vector &y)
        {
          y = x;
          constexpr double pi = std::numbers::pi;
          y(0) += 1.0e-3 * (std::sin(2.0 * pi * x(1)) + std::sin(2.0 * pi * x(2)));
        });
    CHECK_THROWS_WITH(add(region), ContainsSubstring("has a node on the face"));
  }
  SECTION("With Γ's attribute on another face")
  {
    int other = -1;
    for (int be = 0; be < parts.region.GetNBE() && other < 0; be++)
    {
      other = (parts.region.GetBdrAttribute(be) != gamma) ? be : -1;
    }
    REQUIRE(other >= 0);
    auto region =
        WithBoundary(parts.region, [&](int be)
                     { return (be == other) ? gamma : parts.region.GetBdrAttribute(be); });
    CHECK_THROWS_WITH(add(region), ContainsSubstring("off the interface"));
  }
  SECTION("Without the boundary elements on Γ")
  {
    auto region = WithBoundary(parts.region,
                               [&](int be)
                               {
                                 const int a = parts.region.GetBdrAttribute(be);
                                 return (a == gamma) ? 0 : a;
                               });
    const auto merged = add(region);
    CHECK(gamma_faces(*merged) == uncovered);
  }
}

TEST_CASE("A 2D mesh of the region takes its collar back", "[substructure][Serial]")
{
  // As in 3D, on quadrilaterals and triangles, straight and curved: the collar of a model's
  // mesh of the region (2), added to the region alone (1), gives back each element with its
  // nodes, and the boundary elements.
  const auto type = GENERATE(mfem::Element::QUADRILATERAL, mfem::Element::TRIANGLE);
  const int order = GENERATE(1, 2);
  CAPTURE(type, order);
  auto mesh = mfem::Mesh::MakeCartesian2D(3, 2, type, true, 1.5, 1.0);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Vector c;
    mesh.GetElementCenter(e, c);
    mesh.SetAttribute(e, (c(0) < 0.5) ? 1 : 2);
  }
  mesh.SetAttributes();
  if (order == 2)
  {
    mesh.SetCurvature(2);
    mfem::VectorFunctionCoefficient bend(2,
                                         [](const mfem::Vector &x, mfem::Vector &y)
                                         {
                                           y = x;
                                           y(1) += 0.05 * std::sin(3.0 * x(0));
                                         });
    mesh.GetNodes()->ProjectCoefficient(bend);
  }
  std::stringstream text;
  text.precision(std::numeric_limits<double>::max_digits10);
  mesh.Print(text);
  mfem::Mesh model(text, 1, 0, false);
  auto parts = SplitRegionMesh(model, {1}, std::vector<char>(model.GetNE(), 1),
                               model.bdr_attributes.Max() + 1, 0, 1, 1.0e-6);
  // The storage of a vertex in 2D has a third coordinate, which is not set: set it, so that
  // a use of it shows on any platform.
  for (int v = 0; v < parts.region.GetNV(); v++)
  {
    parts.region.GetVertex(v)[2] = 1.0e3 + v;
  }
  const auto merged = AddRegionCollar(parts.region, parts.interface, parts.collar, "Γ.msh");
  CHECK(merged->GetNE() == model.GetNE());
  CHECK(BoundaryAttributeCounts(*merged) == BoundaryAttributeCounts(model));
  CHECK(ElementsByVertices(*merged) == ElementsByVertices(model));
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "A mesh of the region alone is read with the model's collar",
                 "[substructure][Serial]")
{
  // The collar is added to a mesh of the region alone as it is read: a model that cannot be
  // read, or one without the records of a mesh of the region, is rejected by what it lacks.
  // With them, the faces of Γ are told (by their attribute, which no boundary condition
  // takes), and the boundary attributes Palace adds where the mesh has no boundary element
  // are above those of the environment that the configuration names, which the mesh lacks.
  auto read = [&](const std::string &mesh_path, const std::string &model,
                  const nlohmann::json &boundaries, int *interface = nullptr)
  {
    nlohmann::json config = {
        {"Problem",
         {{"Type", "Electrostatic"}, {"Output", (temp_dir / "postpro").string()}}},
        {"Model", {{"Mesh", mesh_path}}},
        {"Domains", {{"Materials", {{{"Attributes", {1, 2}}, {"Permittivity", 1.0}}}}}},
        {"Boundaries", boundaries},
        {"Solver",
         {{"Substructuring",
           {{"Region", {{"Attributes", {1}}}},
            {"Environment", {{"Attributes", {2}}}},
            {"ModelFile", model}}}}}};
    IoData iodata(config, false);
    auto mesh = mesh::ReadMesh(iodata, Mpi::World());
    if (interface)
    {
      *interface = iodata.region_mesh_interface;
    }
    return mesh;
  };
  const auto alone_path = (temp_dir / "region_alone.mesh").string();
  mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON).Save(alone_path);
  using Catch::Matchers::ContainsSubstring;
  CHECK_THROWS_WITH(
      read(alone_path, (temp_dir / "missing.model").string(), nlohmann::json::object()),
      ContainsSubstring("Cannot read the substructuring model"));
  const auto without = (temp_dir / "without_records.model").string();
  substructuring::ModelFile::Create(without, Mpi::World());
  CHECK_THROWS_WITH(read(alone_path, without, nlohmann::json::object()),
                    ContainsSubstring("holds no interface and collar"));

  // A model of a cube split at x = 0.5, without a collar, and its mesh of the region alone
  // without its boundary elements off Γ: Γ's faces (7) are told, and the boundary
  // attribute of the region's outer faces, which Palace numbers 7 + 2 above the mesh's
  // largest attribute, is above the environment's ground (9) too.
  auto cube = SplitCube(2, 1);
  auto parts = SplitRegionMesh(cube, {1}, std::vector<char>(cube.GetNE(), 0), 7, 0, 1, 1.0);
  const auto model = (temp_dir / "split.model").string();
  substructuring::ModelFile::Create(model, Mpi::World());
  AppendRegionMeshRecords(model, Mpi::World(), {parts.interface, parts.collar, true});
  const auto region_path = (temp_dir / "split_region.mesh").string();
  WithBoundary(parts.region,
               [&](int be)
               {
                 const int a = parts.region.GetBdrAttribute(be);
                 return (a == 7) ? 7 : 0;
               })
      .Save(region_path);
  int interface = 0;
  const auto mesh =
      read(region_path, model, {{"Ground", {{"Attributes", {9}}}}}, &interface);
  CHECK(interface == 7);
  CHECK(mesh->bdr_attributes.Find(7) >= 0);
  CHECK(mesh->bdr_attributes.Find(9) < 0);
}

TEST_CASE_METHOD(palace::test::SharedTempDir, "Records of a substructuring model file",
                 "[substructure][Serial][Parallel]")
{
  // Records appended to a model file are read back by tag, the last of a tag superseding
  // the earlier ones; a record cut short ends the complete ones, and a file of another
  // container version or none is told apart.
  using substructuring::ModelFile;
  MPI_Comm comm = Mpi::World();
  const std::string path = (temp_dir / "records.model").string();
  const auto A = ModelFile::Tag("AAAA"), B = ModelFile::Tag("BBBB");
  auto append = [&](std::uint32_t tag, std::vector<double> x)
  {
    ModelFile::Append(
        path, comm, tag, static_cast<long long>(sizeof(double) * x.size()),
        [&](std::ostream &f)
        { f.write(reinterpret_cast<const char *>(x.data()), sizeof(double) * x.size()); });
  };
  auto values = [&](const ModelFile &file, std::uint32_t tag)
  {
    const auto *r = file.Find(tag);
    REQUIRE(r);
    const std::vector<char> p = ModelFile::ReadPayload(path, *r, comm);
    std::vector<double> x(p.size() / sizeof(double));
    std::memcpy(x.data(), p.data(), p.size());
    return x;
  };
  ModelFile::Create(path, comm);
  append(A, {1.0, 2.0});
  append(B, {3.0});
  append(A, {4.0, 5.0, 6.0});
  ModelFile file = ModelFile::Read(path, comm);
  CHECK(file.version == static_cast<int>(ModelFile::kVersion));
  CHECK_FALSE(file.incomplete);
  CHECK(file.records.size() == 3);
  CHECK(values(file, A) == std::vector<double>{4.0, 5.0, 6.0});
  CHECK(values(file, B) == std::vector<double>{3.0});
  CHECK(file.Find(ModelFile::Tag("CCCC")) == nullptr);

  // A cut inside the last record leaves the first two.
  if (Mpi::Root(comm))
  {
    std::filesystem::resize_file(path, std::filesystem::file_size(path) - sizeof(double));
  }
  Mpi::Barrier(comm);
  file = ModelFile::Read(path, comm);
  CHECK(file.incomplete);
  CHECK(file.records.size() == 2);
  CHECK(values(file, A) == std::vector<double>{1.0, 2.0});

  // A record of another size than announced stops every rank.
#if defined(MFEM_USE_EXCEPTIONS)
  CHECK_THROWS_WITH(ModelFile::Append(path, comm, A, 8, [](std::ostream &) {}),
                    Catch::Matchers::ContainsSubstring("instead of 8"));
#endif

  // Another container version, a file that is not a model, and no file.
  if (Mpi::Root(comm))
  {
    std::fstream f(path, std::ios::binary | std::ios::in | std::ios::out);
    const std::uint32_t version = ModelFile::kVersion + 1;
    f.seekp(sizeof(std::uint32_t));
    f.write(reinterpret_cast<const char *>(&version), sizeof(version));
  }
  Mpi::Barrier(comm);
  CHECK(ModelFile::Read(path, comm).version == static_cast<int>(ModelFile::kVersion) + 1);
  if (Mpi::Root(comm))
  {
    std::ofstream(path, std::ios::binary) << "not a model";
  }
  Mpi::Barrier(comm);
  CHECK(ModelFile::Read(path, comm).version == 0);
  if (Mpi::Root(comm))
  {
    std::filesystem::remove(path);
  }
  Mpi::Barrier(comm);
  CHECK(ModelFile::Read(path, comm).version == -1);
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "Interface operators of a substructuring model in block low-rank form",
                 "[substructure][Serial][Parallel]")
{
  // A real and a complex operator on the clusters of an interface's points, compressed and
  // written with the cluster record (the real one with a tail after its blocks), are read
  // back by the blocks of each process as written, and by one process whole within the
  // threshold of their entries; the cluster record is refused for another interface.
  using substructuring::ClusterRecord;
  using substructuring::ModelFile;
  using cplx = std::complex<double>;
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const std::string path = (temp_dir / "compressed.model").string();
  const int n = 300;
  std::vector<double> sig(3 * n);
  for (int k = 0; k < n; k++)
  {
    for (int d = 0; d < 3; d++)
    {
      const double u = std::sin(12.9898 * k + 78.233 * d + 1.0) * 43758.5453;
      sig[3 * k + d] = ((d == 0) ? 16.0 : 1.0) * (u - std::floor(u));
    }
  }
  const auto cr = ClusterRecord::Make(1.0e-8, sig, 3);
  REQUIRE(cr.clusters.Size() > 1);
  const auto layout = cr.Layout(comm);
  auto entry = [&](int a, int b)
  {
    double r2 = 0.0;
    for (int d = 0; d < 3; d++)
    {
      r2 += (sig[3 * a + d] - sig[3 * b + d]) * (sig[3 * a + d] - sig[3 * b + d]);
    }
    return std::exp(-std::sqrt(r2)) + ((a == b) ? 1.0 : 0.0);
  };
  const auto range = TriangleShare(n, comm);
  std::vector<double> share_r;
  std::vector<cplx> share_z;
  {
    auto [a, b] = TriangleEntry(n, range[0]);
    for (long long e = range[0]; e < range[1]; e++)
    {
      share_r.push_back(entry(static_cast<int>(a), static_cast<int>(b)));
      share_z.push_back(cplx(1.0, 0.3) * share_r.back());
      if (++a == n)
      {
        a = ++b;
      }
    }
  }
  const double thr = 1.0e-8 * TriangleNorm(comm, n, share_r);
  const BlrSymmetric<double> R(layout, share_r, thr);
  const BlrSymmetric<cplx> Z(layout, share_z, thr);
  const auto A = ModelFile::Tag("AAAA"), B = ModelFile::Tag("BBBB");
  const std::vector<double> tail = {1.0, 2.0, 3.0};
  ModelFile::Create(path, comm);
  cr.Append(path, comm);
  substructuring::AppendCompressed(
      path, A, R, static_cast<long long>(sizeof(double) * tail.size()),
      [&](std::ostream &f)
      {
        f.write(reinterpret_cast<const char *>(tail.data()), sizeof(double) * tail.size());
      });
  substructuring::AppendCompressed(path, B, Z);
  const auto file = ModelFile::Read(path, comm);
  ClusterRecord read;
  REQUIRE(read.Read(path, file, n, comm));
  CHECK(read.tol == 1.0e-8);
  CHECK(read.clusters.perm == cr.clusters.perm);
  CHECK(read.clusters.offset == cr.clusters.offset);
  CHECK_FALSE(ClusterRecord().Read(path, file, n + 1, comm));

  // Records of 4 points that are not clusters of them, a point twice or offsets out of
  // order, are refused; those that are, read.
  for (const auto &c :
       {std::tuple{std::vector<int>{0, 2, 4}, std::vector<int>{0, 1, 1, 3}, false},
        std::tuple{std::vector<int>{0, 3, 1, 4}, std::vector<int>{0, 1, 2, 3}, false},
        std::tuple{std::vector<int>{0, 2, 4}, std::vector<int>{3, 1, 0, 2}, true}})
  {
    const auto &off = std::get<0>(c), &perm = std::get<1>(c);
    const bool valid = std::get<2>(c);
    const std::string bad = (temp_dir / "clusters.model").string();
    const double t = 1.0e-8;
    const int nc = static_cast<int>(off.size()) - 1;
    ModelFile::Create(bad, comm);
    ModelFile::Append(bad, comm, ClusterRecord::kTag,
                      static_cast<long long>(sizeof(double) +
                                             sizeof(int) * (1 + off.size() + perm.size())),
                      [&](std::ostream &f)
                      {
                        f.write(reinterpret_cast<const char *>(&t), sizeof(double));
                        f.write(reinterpret_cast<const char *>(&nc), sizeof(int));
                        f.write(reinterpret_cast<const char *>(off.data()),
                                static_cast<std::streamsize>(sizeof(int) * off.size()));
                        f.write(reinterpret_cast<const char *>(perm.data()),
                                static_cast<std::streamsize>(sizeof(int) * perm.size()));
                      });
    CHECK(ClusterRecord().Read(bad, ModelFile::Read(bad, comm), 4, comm) == valid);
  }

  // An interface without DOFs: no clusters, and a record without blocks.
  {
    const std::string empty = (temp_dir / "empty.model").string();
    const auto ce = ClusterRecord::Make(1.0e-8, {}, 3);
    CHECK(ce.clusters.Size() == 0);
    ModelFile::Create(empty, comm);
    ce.Append(empty, comm);
    substructuring::AppendCompressed(empty, A,
                                     BlrSymmetric<double>(ce.Layout(comm), {}, 0.0));
    const auto fe = ModelFile::Read(empty, comm);
    ClusterRecord re;
    REQUIRE(re.Read(empty, fe, 0, comm));
    const auto ranks =
        substructuring::ReadCompressedRanks(empty, *fe.Find(A), re.clusters, comm);
    REQUIRE(ranks);
    CHECK(ranks->empty());
    CHECK(fe.Find(A)->size == static_cast<long long>(substructuring::CompressedBytes(
                                  re.clusters, *ranks, sizeof(double))));
  }

  // The ranks on every process.
  const auto ranks_r =
      substructuring::ReadCompressedRanks(path, *file.Find(A), read.clusters, comm);
  const auto ranks_z =
      substructuring::ReadCompressedRanks(path, *file.Find(B), read.clusters, comm);
  REQUIRE(ranks_r);
  REQUIRE(ranks_z);
  const auto &rr = *ranks_r, &rz = *ranks_z;
  REQUIRE(static_cast<long long>(rr.size()) == layout->NumBlocks());
  REQUIRE(static_cast<long long>(rz.size()) == layout->NumBlocks());
  CHECK(std::ranges::count_if(rr, [](int r) { return r >= 0; }) > 0);
  CHECK(file.Find(A)->size ==
        static_cast<long long>(
            substructuring::CompressedBytes(read.clusters, rr, sizeof(double)) +
            sizeof(double) * tail.size()));
  CHECK(file.Find(B)->size == static_cast<long long>(substructuring::CompressedBytes(
                                  read.clusters, rz, sizeof(cplx))));

  // The blocks of each process as written, and the tail after them.
  const auto R2 =
      substructuring::ReadCompressedBlocks<double>(path, file.Find(A)->pos, layout, rr);
  const auto Z2 =
      substructuring::ReadCompressedBlocks<cplx>(path, file.Find(B)->pos, layout, rz);
  REQUIRE(R2.Blocks().size() == R.Blocks().size());
  REQUIRE(Z2.Blocks().size() == Z.Blocks().size());
  for (std::size_t k = 0; k < R.Blocks().size(); k++)
  {
    CHECK(R2.Blocks()[k].rank == R.Blocks()[k].rank);
    CHECK(R2.Blocks()[k].data == R.Blocks()[k].data);
    CHECK(Z2.Blocks()[k].rank == Z.Blocks()[k].rank);
    CHECK(Z2.Blocks()[k].data == Z.Blocks()[k].data);
  }
  if (root)
  {
    std::vector<double> t(tail.size());
    std::ifstream f(path, std::ios::binary);
    f.seekg(file.Find(A)->pos + static_cast<long long>(substructuring::CompressedBytes(
                                    read.clusters, rr, sizeof(double))));
    f.read(reinterpret_cast<char *>(t.data()), sizeof(double) * t.size());
    CHECK(t == tail);

    // On one process, all the blocks: the operator within the threshold.
    const auto serial = read.Layout(MPI_COMM_SELF);
    const auto Rs =
        substructuring::ReadCompressedBlocks<double>(path, file.Find(A)->pos, serial, rr);
    std::vector<double> y(static_cast<std::size_t>(n) * n, 0.0);
    serial->ToTarget<double>([&](long long b, std::vector<double> &D)
                             { Rs.AddBlock(b, 1.0, D); }, {}, [](int, int) { return 0; },
                             [n](int g, int h)
                             { return g + static_cast<std::size_t>(n) * h; }, y);
    double err = 0.0;
    for (int b = 0; b < n; b++)
    {
      for (int a = 0; a < n; a++)
      {
        err = std::max(err, std::abs(y[a + static_cast<std::size_t>(n) * b] - entry(a, b)));
      }
    }
    CHECK(err <= thr);
  }
}

}  // namespace palace
