// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <tuple>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "utils/geodata.hpp"
#include "utils/nodalfields.hpp"

namespace palace
{

TEST_CASE_METHOD(palace::test::SharedTempDir, "Design velocities of a Gmsh file",
                 "[sensitivity][Serial]")
{
  // A third-order tetrahedron, whose nodes MFEM's reader moves from the uniformly spaced
  // points of the file to the Gauss-Lobatto points of its basis: a table at the nodes of
  // the file gives the velocities at those of the mesh.
  using Point = std::array<double, 3>;
  const std::array<Point, 4> v = {
      {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
  std::vector<Point> x(v.begin(), v.end());
  for (const auto &[a, b] : {std::pair{0, 1}, std::pair{1, 2}, std::pair{2, 0},
                             std::pair{3, 0}, std::pair{3, 2}, std::pair{3, 1}})
  {
    for (const double t : {1.0 / 3.0, 2.0 / 3.0})
    {
      x.push_back({v[a][0] + t * (v[b][0] - v[a][0]), v[a][1] + t * (v[b][1] - v[a][1]),
                   v[a][2] + t * (v[b][2] - v[a][2])});
    }
  }
  for (const auto &f :
       {std::array{0, 2, 1}, std::array{0, 1, 3}, std::array{0, 3, 2}, std::array{3, 1, 2}})
  {
    Point c = {0.0, 0.0, 0.0};
    for (const int k : f)
    {
      for (int d = 0; d < 3; d++)
      {
        c[d] += v[k][d] / 3.0;
      }
    }
    x.push_back(c);
  }
  const auto path = temp_dir / "tet20.msh";
  const auto table = temp_dir / "tet20.csv";
  auto V = [](const Point &p) -> Point
  { return {1.0 + 2.0 * p[0] - p[2], 0.5 * p[1], 3.0 * p[0] + p[1] - 2.0 * p[2]}; };
  {
    std::ofstream fo(path), ft(table);
    fo.precision(17);
    ft.precision(17);
    fo << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << x.size() << "\n";
    ft << "x, y, z, v.x, v.y, v.z\n";
    for (std::size_t k = 0; k < x.size(); k++)
    {
      fo << k + 1 << " " << x[k][0] << " " << x[k][1] << " " << x[k][2] << "\n";
      const auto w = V(x[k]);
      ft << x[k][0] << ", " << x[k][1] << ", " << x[k][2] << ", " << w[0] << ", " << w[1]
         << ", " << w[2] << "\n";
    }
    fo << "$EndNodes\n$Elements\n1\n1 29 2 1 1";
    for (std::size_t k = 0; k < x.size(); k++)
    {
      fo << " " << k + 1;
    }
    fo << "\n$EndElements\n";
  }
  auto Points = [](const mfem::GridFunction &nodes)
  {
    const auto &fespace = *nodes.FESpace();
    const auto *h_nodes = nodes.HostRead();
    std::vector<Point> points;
    for (int i = 0; i < fespace.GetNDofs(); i++)
    {
      points.push_back({h_nodes[fespace.DofToVDof(i, 0)], h_nodes[fespace.DofToVDof(i, 1)],
                        h_nodes[fespace.DofToVDof(i, 2)]});
    }
    return points;
  };
  auto Same = [&](const std::vector<Point> &points)
  {
    return std::ranges::all_of(points,
                               [&](const Point &p)
                               {
                                 return std::ranges::any_of(
                                     x,
                                     [&](const Point &q)
                                     {
                                       return std::abs(p[0] - q[0]) +
                                                  std::abs(p[1] - q[1]) +
                                                  std::abs(p[2] - q[2]) <
                                              1.0e-14;
                                     });
                               });
  };
  mfem::Mesh mesh(path.string());
  CHECK(!Same(Points(*mesh.GetNodes())));
  CHECK(Same(Points(*mesh::FileNodes(mesh, path.string()))));

  mesh::NodalFields fields;
  fields.Read(table.string(), path.string(), mesh);
  REQUIRE(fields.GetNames() == std::vector<std::string>{"v"});
  const auto &values = fields.GetValues();
  const auto &fespace = *values.FESpace();
  const auto *h_values = values.HostRead();
  const auto nodes = Points(*mesh.GetNodes());
  double error = 0.0;
  for (int i = 0; i < fespace.GetNDofs(); i++)
  {
    const auto w = V(nodes[i]);
    for (int d = 0; d < 3; d++)
    {
      error = std::max(error, std::abs(h_values[fespace.DofToVDof(i, d)] - w[d]));
    }
  }
  CHECK(error < 1.0e-13);
}

TEST_CASE_METHOD(palace::test::SharedTempDir, "Design velocity table formats",
                 "[sensitivity][Serial]")
{
  // The table of two hexahedra, with CRLF line ends, signs and no digit before the decimal
  // point, blanks and blank lines, or no final end of line, gives the same velocities. A
  // row which is not of finite numbers is rejected.
  auto smesh =
      mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 1.0, 0.5, 0.5);
  const auto path = temp_dir / "hex2.mesh";
  {
    std::ofstream fo(path);
    fo.precision(17);
    smesh.Print(fo);
  }
  mfem::Mesh mesh(path.string());
  using Point = std::array<double, 3>;
  auto V = [](const double *x) -> Point
  { return {0.5 * x[0] - 0.25, -0.125 * x[1], 0.25 + x[2]}; };
  auto Number = [](double v, bool short_form)
  {
    // With a sign, and without the digit before the decimal point.
    auto t = fmt::format("{}", v);
    if (short_form)
    {
      if (t.starts_with("0."))
      {
        t = t.substr(1);
      }
      else if (t.starts_with("-0."))
      {
        t = "-" + t.substr(2);
      }
      if (!std::signbit(v))
      {
        t = "+" + t;
      }
    }
    return t;
  };
  auto Read = [&](const std::string &name, const std::string &eol, bool short_form,
                  bool blanks, const std::function<std::string(int, std::string)> &edit)
  {
    const auto table = temp_dir / name;
    {
      std::ofstream ft(table);
      ft << "x, y, z, v.x, v.y, v.z" << eol;
      for (int i = 0; i < smesh.GetNV(); i++)
      {
        const double *x = smesh.GetVertex(i);
        const auto v = V(x);
        std::string row;
        for (int c = 0; c < 6; c++)
        {
          row += (c > 0 ? (blanks ? " ,\t" : ", ") : (blanks ? "  " : "")) +
                 Number((c < 3) ? x[c] : v[c - 3], short_form);
        }
        row = edit(i, row);
        ft << row << ((blanks && i + 1 == smesh.GetNV()) ? "" : eol);
        if (blanks && i == 0)
        {
          ft << " \t" << eol << eol;
        }
      }
    }
    auto fields = std::make_unique<mesh::NodalFields>();
    fields->Read(table.string(), path.string(), mesh);
    return fields;
  };
  const auto same = [](int, std::string row) { return row; };
  const auto ref = Read("plain.csv", "\n", false, false, same);
  const auto &values = ref->GetValues();
  const auto &fespace = *values.FESpace();
  const auto *h_values = values.HostRead();
  const auto *h_nodes = mesh.GetNodes()->HostRead();
  const auto &nodal = *mesh.GetNodes()->FESpace();
  for (int i = 0; i < fespace.GetNDofs(); i++)
  {
    const double x[3] = {h_nodes[nodal.DofToVDof(i, 0)], h_nodes[nodal.DofToVDof(i, 1)],
                         h_nodes[nodal.DofToVDof(i, 2)]};
    const auto v = V(x);
    for (int c = 0; c < 3; c++)
    {
      CHECK(h_values[fespace.DofToVDof(i, c)] == v[c]);
    }
  }
  for (const auto &[name, eol, short_form, blanks] :
       {std::tuple{"crlf.csv", "\r\n", false, false},
        std::tuple{"short.csv", "\n", true, false},
        std::tuple{"blanks.csv", "\r\n", true, true}})
  {
    INFO("Table " << name);
    const auto fields = Read(name, eol, short_form, blanks, same);
    const auto *h_v = fields->GetValues().HostRead();
    for (int i = 0; i < values.Size(); i++)
    {
      CHECK(h_v[i] == h_values[i]);
    }
  }

  // The fourth column of the second row, replaced.
  auto Replace = [](const std::string &value)
  {
    return [value](int i, std::string row)
    {
      if (i != 1)
      {
        return row;
      }
      std::size_t p = 0;
      for (int c = 0; c < 3; c++)
      {
        p = row.find(',', p) + 1;
      }
      const auto q = row.find(',', p);
      return row.substr(0, p) + value + row.substr(q);
    };
  };
  for (const auto *value :
       {"nan", "inf", "-inf", "+-0.25", "+ 0.25", "\v0.25", "0.25 1", ""})
  {
    INFO("Value \"" << value << "\"");
    CHECK_THROWS(Read("bad.csv", "\n", false, false, Replace(value)));
  }
  CHECK_THROWS(Read("short_row.csv", "\n", false, false, [](int i, std::string row)
                    { return (i == 1) ? row.substr(0, row.rfind(',')) : row; }));
  CHECK_THROWS(Read("long_row.csv", "\n", false, false,
                    [](int i, std::string row) { return (i == 1) ? row + ", 0" : row; }));
}

}  // namespace palace
