// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

using namespace palace;

namespace
{

// Two unit squares sharing the interior face x = 1 (boundary attribute 99, uncracked), with
// the element attributes given (1 = substrate eps_r 4, 2 = vacuum, 3 = substrate eps_r 6),
// generic linear fields E and D, each real and complex, and the sheet face and the outer
// face x = 0 of the left element (a one-sided boundary).
constexpr int golden_sheet_attr = 99;

struct GoldenSheet
{
  std::unique_ptr<Mesh> mesh;
  std::unique_ptr<MaterialOperator> mat_op;
  mfem::ND_FECollection nd_fec;
  mfem::RT_FECollection rt_fec;
  std::unique_ptr<FiniteElementSpace> nd_fespace, rt_fespace;
  std::unique_ptr<GridFunction> E, D, Ec, Dc;
  mfem::Array<int> sum_sides_marker;
  int sheet_be = -1, outer_be = -1;

  GoldenSheet(int attr_left, int attr_right);
};

void Project(GridFunction &U, bool imag, double a, double b)
{
  // A field linear in x and y on each side, with a jump at x = 1.
  mfem::VectorFunctionCoefficient f(2,
                                    [=](const mfem::Vector &x, mfem::Vector &v)
                                    {
                                      const double s = (x(0) < 1.0) ? 1.0 : -0.6;
                                      v(0) = a + 0.37 * x(0) + 0.11 * s * x(1);
                                      v(1) = b - 0.23 * s * x(0) + 0.29 * x(1);
                                    });
  auto &part = imag ? U.Imag() : U.Real();
  part.ProjectCoefficient(f);
  part.ExchangeFaceNbrData();
}

GoldenSheet::GoldenSheet(int attr_left, int attr_right) : nd_fec(2, 2), rt_fec(1, 2)
{
  mfem::Mesh serial_mesh =
      mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL, false, 2.0, 1.0);
  mfem::Vector c(2);
  for (int e = 0; e < serial_mesh.GetNE(); e++)
  {
    serial_mesh.GetElementCenter(e, c);
    serial_mesh.SetAttribute(e, (c(0) < 1.0) ? attr_left : attr_right);
  }
  for (int f = 0; f < serial_mesh.GetNumFaces(); f++)
  {
    int e1, e2;
    serial_mesh.GetFaceElements(f, &e1, &e2);
    if (e1 >= 0 && e2 >= 0)
    {
      serial_mesh.AddBdrElement(serial_mesh.GetFace(f)->Duplicate(&serial_mesh));
      serial_mesh.SetBdrAttribute(serial_mesh.GetNBE() - 1, golden_sheet_attr);
    }
  }
  serial_mesh.FinalizeTopology();
  serial_mesh.Finalize();
  serial_mesh.SetAttributes();
  mesh = std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), serial_mesh));
  std::vector<config::MaterialData> materials;
  for (const int attr : {attr_left, attr_right})
  {
    if (attr == attr_right && attr == attr_left && !materials.empty())
    {
      continue;  // One material per attribute
    }
    config::MaterialData material;
    material.attributes = {attr};
    if (attr != 2)
    {
      const double eps = (attr == 1) ? 4.0 : 6.0;
      material.epsilon_r.s = {eps, eps, eps};
    }
    materials.push_back(material);
  }
  mat_op = std::make_unique<MaterialOperator>(materials, config::PeriodicBoundaryData(),
                                              ProblemType::ELECTROSTATIC, *mesh);
  nd_fespace = std::make_unique<FiniteElementSpace>(*mesh, &nd_fec);
  rt_fespace = std::make_unique<FiniteElementSpace>(*mesh, &rt_fec);
  E = std::make_unique<GridFunction>(*nd_fespace);
  D = std::make_unique<GridFunction>(*rt_fespace);
  Ec = std::make_unique<GridFunction>(*nd_fespace, true);
  Dc = std::make_unique<GridFunction>(*rt_fespace, true);
  for (auto *U : {E.get(), Ec.get()})
  {
    Project(*U, false, 3.0, 4.0);
  }
  Project(*Ec, true, 0.7, -1.3);
  for (auto *U : {D.get(), Dc.get()})
  {
    Project(*U, false, 7.0, 8.5);
  }
  Project(*Dc, true, 0.6, 0.4);
  sum_sides_marker.SetSize(golden_sheet_attr);
  sum_sides_marker = 0;
  sum_sides_marker[golden_sheet_attr - 1] = 1;
  const auto &pmesh = mesh->Get();
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    mfem::Array<int> vertices;
    pmesh.GetBdrElementVertices(be, vertices);
    bool left_side = true;
    for (int v : vertices)
    {
      left_side = left_side && (pmesh.GetVertex(v)[0] == 0.0);
    }
    if (pmesh.GetBdrAttribute(be) == golden_sheet_attr)
    {
      sheet_be = be;
    }
    else if (left_side)
    {
      outer_be = be;
    }
  }
  REQUIRE(sheet_be >= 0);
  REQUIRE(outer_be >= 0);
}

// A double as a hexadecimal floating-point literal (bitwise).
std::string Hex(double value)
{
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%a", value);
  return buffer;
}

// The message of an MFEM verification: its text after "--> ", without the file and line.
std::string Message(const std::exception &e)
{
  const std::string what = e.what();
  const auto start = what.find("--> ");
  if (start == std::string::npos)
  {
    return what;
  }
  const auto end = what.find('\n', start);
  return what.substr(start + 4, (end == std::string::npos) ? end : end - start - 4);
}

// One line per quadrature point of the boundary element be: Eval, IsSummedSample and
// EvalEnergyField of the coefficient, or the message of the refusal.
template <InterfaceDielectric Type>
void Record(std::vector<std::string> &lines, const std::string &key, GoldenSheet &sheet,
            int be, bool marked, bool with_flux, bool complex,
            InterfaceDielectricComponent component, const mfem::DenseTensor *epsilon_s)
{
  const GridFunction &E = complex ? *sheet.Ec : *sheet.E;
  const GridFunction *D = with_flux ? (complex ? sheet.Dc.get() : sheet.D.get()) : nullptr;
  InterfaceDielectricCoefficient<Type> coefficient(
      E, *sheet.mat_op, 2.0e-3, 5.0, marked ? &sheet.sum_sides_marker : nullptr, D,
      component, epsilon_s);
  auto &T = *sheet.mesh->Get().GetBdrElementTransformation(be);
  for (const double x : {0.2, 0.5, 0.8})
  {
    mfem::IntegrationPoint ip;
    ip.Set1w(x, 1.0);
    T.SetIntPoint(&ip);
    std::string line = key + " ip " + Hex(x);
    try
    {
      line += " Eval " + Hex(coefficient.Eval(T, ip));
    }
    catch (const std::exception &e)
    {
      line += " Eval! " + Message(e);
    }
    line += std::string(" Summed ") + (coefficient.IsSummedSample(T, ip) ? "1" : "0");
    try
    {
      mfem::Vector field;
      coefficient.EvalEnergyField(T, ip, field);
      line += " Field";
      for (int i = 0; i < field.Size(); i++)
      {
        line += " " + Hex(field[i]);
      }
    }
    catch (const std::exception &e)
    {
      line += " Field! " + Message(e);
    }
    lines.push_back(line);
  }
}

}  // namespace

// THE GOLDEN VALUES OF OUR MAIN (plan check MAJOR-1 of the ninth upstream sync): #1156
// moved the evaluation sides of InterfaceDielectricCoefficient into
// GetInterfaceDielectricSides / ForEachSideValue, and our recovered flux D, the polarized
// components, the substrate permittivity table epsilon_s and the batched amplitudes are
// carried into that form. Every value (as a hexadecimal literal) and every refusal message
// of the four types on the side cases of a sheet face and of a one-sided boundary face,
// marked or not, with or without D, real or complex, for each component (and epsilon_s for
// MS), equals the record made with the same test on our main fef12c4f66 before the sync
// (test/data/surfaceresponse/ interface-coefficient-golden.txt). With
// PALACE_INTERFACE_GOLDEN_OUT set, the test writes the record to that file instead.
TEST_CASE("InterfaceDielectricCoefficient equals the golden values of our main",
          "[coefficient][Serial]")
{
  using Component = InterfaceDielectricComponent;
  std::vector<std::string> lines;
  for (const auto &[left, right] : {std::array<int, 2>{2, 1}, std::array<int, 2>{1, 2},
                                    std::array<int, 2>{2, 2}, std::array<int, 2>{1, 3}})
  {
    GoldenSheet sheet(left, right);
    mfem::DenseTensor epsilon_s(sheet.mat_op->GetPermittivityReal());
    for (int k = 0; k < epsilon_s.SizeK(); k++)
    {
      epsilon_s(k) *= 1.75;  // A substrate table other than Re{ε}
    }
    for (const int be : {sheet.sheet_be, sheet.outer_be})
    {
      for (const bool marked : {false, true})
      {
        for (const bool with_flux : {false, true})
        {
          for (const bool complex : {false, true})
          {
            for (const auto component :
                 {Component::TOTAL, Component::NORMAL, Component::TANGENTIAL})
            {
              const std::string key = std::to_string(left) + "|" + std::to_string(right) +
                                      (be == sheet.sheet_be ? " sheet" : " outer") +
                                      " marked " + std::to_string(marked) + " flux " +
                                      std::to_string(with_flux) + " complex " +
                                      std::to_string(complex) + " component " +
                                      std::to_string(static_cast<int>(component));
              Record<InterfaceDielectric::DEFAULT>(lines, key + " DEFAULT", sheet, be,
                                                   marked, with_flux, complex, component,
                                                   nullptr);
              Record<InterfaceDielectric::MA>(lines, key + " MA", sheet, be, marked,
                                              with_flux, complex, component, nullptr);
              Record<InterfaceDielectric::MS>(lines, key + " MS", sheet, be, marked,
                                              with_flux, complex, component, nullptr);
              Record<InterfaceDielectric::MS>(lines, key + " MS epsilon_s", sheet, be,
                                              marked, with_flux, complex, component,
                                              &epsilon_s);
              Record<InterfaceDielectric::SA>(lines, key + " SA", sheet, be, marked,
                                              with_flux, complex, component, nullptr);
            }
          }
        }
      }
    }
  }
  if (const char *out = std::getenv("PALACE_INTERFACE_GOLDEN_OUT"))
  {
    std::ofstream record(out);
    for (const auto &line : lines)
    {
      record << line << "\n";
    }
    REQUIRE(record.good());
    return;
  }
  const auto golden_path = std::filesystem::path(PALACE_TEST_DATA_DIR) / "surfaceresponse" /
                           "interface-coefficient-golden.txt";
  std::ifstream golden(golden_path);
  REQUIRE(golden.is_open());
  std::vector<std::string> golden_lines;
  for (std::string line; std::getline(golden, line);)
  {
    golden_lines.push_back(line);
  }
  REQUIRE(golden_lines.size() == lines.size());
  for (std::size_t i = 0; i < lines.size(); i++)
  {
    CHECK(lines[i] == golden_lines[i]);
  }
}
