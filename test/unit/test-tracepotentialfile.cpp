// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "models/tracepotentialrow.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{

namespace
{

namespace fs = std::filesystem;
using json = nlohmann::json;
using Catch::Matchers::ContainsSubstring;

// The unit cube of tetrahedra (2 x 2 x 2 cells); the source is a prescribed potential on
// the face z = 0 (MFEM's boundary attribute 1) given by its triangles, the face z = 1
// (attribute 6) is grounded.
mfem::Mesh MakeSerialTraceFileMesh()
{
  return mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
}

// The mesh and the surface form (rows x,y,z,V,triangle) of two traces, written once by the
// root into the shared temporary directory: V = 1 + x + 2 y on the face z = 0 (trace.csv)
// and V = 2 - x + y / 2 on the face z = 1 (trace-top.csv, MFEM's boundary attribute 6).
void WriteTraceFileFixture(const fs::path &dir)
{
  if (Mpi::Root(Mpi::World()))
  {
    const auto mesh = MakeSerialTraceFileMesh();
    {
      std::ofstream output(dir / "trace-file.mesh");
      mesh.Print(output);
    }
    const auto write =
        [&](const std::string &name, int attribute, double c, double cx, double cy)
    {
      std::ofstream trace(dir / name);
      trace << std::setprecision(17) << "x,y,z,V,triangle\n";
      for (int be = 0, triangle = 0; be < mesh.GetNBE(); be++)
      {
        if (mesh.GetBdrAttribute(be) != attribute)
        {
          continue;
        }
        mfem::Array<int> vertices;
        mesh.GetBdrElementVertices(be, vertices);
        triangle++;
        for (const int v : vertices)
        {
          const double *x = mesh.GetVertex(v);
          trace << x[0] << "," << x[1] << "," << x[2] << "," << c + cx * x[0] + cy * x[1]
                << "," << triangle << "\n";
        }
      }
    };
    write("trace.csv", 1, 1.0, 1.0, 2.0);
    write("trace-top.csv", 6, 2.0, -1.0, 0.5);
  }
  Mpi::Barrier(Mpi::World());
}

// The configuration of one source per (boundary attribute, trace file), indices from 1, on
// the fixture's mesh with the given grounded attribute.
json TraceFileConfig(const fs::path &dir,
                     const std::vector<std::pair<int, fs::path>> &sources, int ground)
{
  json potentials = json::array();
  for (std::size_t i = 0; i < sources.size(); i++)
  {
    potentials.push_back({{"Index", static_cast<int>(i) + 1},
                          {"Attributes", {sources[i].first}},
                          {"DataFile", sources[i].second.string()}});
  }
  return {
      {"Problem",
       {{"Type", "Electrostatic"}, {"Verbose", 0}, {"Output", (dir / "unused").string()}}},
      {"Model", {{"Mesh", (dir / "trace-file.mesh").string()}}},
      {"Domains",
       {{"Materials", json::array({{{"Attributes", {1}}, {"Permittivity", 1.0}}})}}},
      {"Boundaries",
       {{"Ground", {{"Attributes", {ground}}}}, {"PrescribedPotential", potentials}}},
      {"Solver", {{"Order", 2}}}};
}

json TraceFileConfig(const fs::path &dir, const fs::path &data_file)
{
  return TraceFileConfig(dir, {{1, data_file}}, 6);
}

// The lift X and the right-hand side RHS of source idx of the configuration.
std::pair<Vector, Vector> SourceExcitation(const json &config, int idx = 1)
{
  const IoData iodata(config, false);
  mfem::Mesh serial = MakeSerialTraceFileMesh();
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(
      std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), serial)));
  LaplaceOperator laplace_op(iodata, meshes);
  auto K = laplace_op.GetStiffnessMatrix();
  Vector X, RHS;
  laplace_op.GetExcitationVector(idx, *K, X, RHS);
  return {std::move(X), std::move(RHS)};
}

// A row parsed by the stream, as the trace file's parse did every row before
// ParsePlainTraceRow and still does every row that it refuses.
std::vector<double> StreamParsedRow(std::string line)
{
  std::replace(line.begin(), line.end(), ',', ' ');
  std::istringstream row(line);
  std::vector<double> data;
  double entry;
  while (row >> entry)
  {
    data.push_back(entry);
  }
  return data;
}

bool SameBits(const std::vector<double> &a, const std::vector<double> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

// The row through ParsePlainTraceRow: taken, and then the stream's doubles to the bit; or
// refused, and then the numbers as they were.
bool ParsedAsTheStream(const std::string &line, bool &taken)
{
  std::vector<double> data = {-7.0};
  taken = ParsePlainTraceRow(line.data(), line.data() + line.size(), data);
  if (!taken)
  {
    return SameBits(data, {-7.0});
  }
  data.erase(data.begin());
  return SameBits(data, StreamParsedRow(line));
}

}  // namespace

// A source's trace file is read by the root process alone and its bytes broadcast
// (LaplaceOperator::GetExcitationVector): the excitation is the same, bit for bit, when the
// other processes are given a path that does not exist.
TEST_CASE_METHOD(test::SharedTempDir,
                 "LaplaceOperator::GetExcitationVector reads a prescribed potential trace "
                 "file on the root process alone",
                 "[laplaceoperator][Serial][Parallel]")
{
  WriteTraceFileFixture(temp_dir);
  const auto [X_ref, RHS_ref] =
      SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "trace.csv"));
  const auto path = Mpi::Root(Mpi::World()) ? temp_dir / "trace.csv"
                                            : temp_dir / "absent-on-this-process.csv";
  const auto [X, RHS] = SourceExcitation(TraceFileConfig(temp_dir, path));
  REQUIRE(X.Size() == X_ref.Size());
  REQUIRE(RHS.Size() == RHS_ref.Size());
  bool same = std::equal(X.HostRead(), X.HostRead() + X.Size(), X_ref.HostRead()) &&
              std::equal(RHS.HostRead(), RHS.HostRead() + RHS.Size(), RHS_ref.HostRead());
  Mpi::GlobalAnd(1, &same, Mpi::World());
  CHECK(same);
  // The lift carries the trace: not a vector of zeros.
  double lift_norm = linalg::Norml2(Mpi::World(), X_ref);
  CHECK(lift_norm > 0.0);
}

// The root reads a trace file in chunks of 64 KiB (ReadTraceFileOnRoot): a file of more
// than one chunk, 70 KiB of comment lines before the fixture's rows, gives the excitation
// of the fixture's file bit for bit.
TEST_CASE_METHOD(test::SharedTempDir,
                 "LaplaceOperator::GetExcitationVector reads a prescribed potential trace "
                 "file longer than one read chunk",
                 "[laplaceoperator][Serial][Parallel]")
{
  WriteTraceFileFixture(temp_dir);
  const auto padded = temp_dir / "trace-padded.csv";
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(temp_dir / "trace.csv");
    std::ofstream output(padded);
    for (int i = 0; i < 1024; i++)
    {
      output << '#' << std::string(68, '-') << '\n';  // 70 bytes a line, 70 KiB in all.
    }
    output << input.rdbuf();
  }
  Mpi::Barrier(Mpi::World());
  REQUIRE(fs::file_size(padded) >= fs::file_size(temp_dir / "trace.csv") + 70 * 1024);
  const auto [X_ref, RHS_ref] =
      SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "trace.csv"));
  const auto [X, RHS] = SourceExcitation(TraceFileConfig(temp_dir, padded));
  REQUIRE(X.Size() == X_ref.Size());
  REQUIRE(RHS.Size() == RHS_ref.Size());
  bool same = std::equal(X.HostRead(), X.HostRead() + X.Size(), X_ref.HostRead()) &&
              std::equal(RHS.HostRead(), RHS.HostRead() + RHS.Size(), RHS_ref.HostRead());
  Mpi::GlobalAnd(1, &same, Mpi::World());
  CHECK(same);
}

// Every source's lift comes from its own trace file: the second of two sources (on the
// faces z = 0 and z = 1, which share no boundary point; the ground x = 1 touches both) has
// the excitation, bit for bit, of the same trace as the only source of a run.
TEST_CASE_METHOD(test::SharedTempDir,
                 "LaplaceOperator::GetExcitationVector reads each source's own trace file",
                 "[laplaceoperator][Serial][Parallel]")
{
  WriteTraceFileFixture(temp_dir);
  const auto bottom = temp_dir / "trace.csv", top = temp_dir / "trace-top.csv";
  const auto two = TraceFileConfig(temp_dir, {{1, bottom}, {6, top}}, 3);
  const auto [X_first, RHS_first] = SourceExcitation(two, 1);
  const auto [X_second, RHS_second] = SourceExcitation(two, 2);
  const auto [X_alone, RHS_alone] =
      SourceExcitation(TraceFileConfig(temp_dir, {{6, top}}, 3));
  const auto same = [](const Vector &a, const Vector &b)
  {
    bool equal = a.Size() == b.Size() &&
                 std::equal(a.HostRead(), a.HostRead() + a.Size(), b.HostRead());
    Mpi::GlobalAnd(1, &equal, Mpi::World());
    return equal;
  };
  CHECK(same(X_second, X_alone));
  CHECK(same(RHS_second, RHS_alone));
  CHECK_FALSE(same(X_first, X_second));
}

// A trace file that cannot be used stops EVERY process, none left waiting in a collective,
// with the message of the case: the root cannot open it; a directory reads as no bytes, as
// the line-by-line read of the file did; a malformed row after the data.
TEST_CASE_METHOD(test::SharedTempDir,
                 "LaplaceOperator::GetExcitationVector tells an unusable prescribed "
                 "potential trace file on every process",
                 "[laplaceoperator][Serial][Parallel]")
{
  WriteTraceFileFixture(temp_dir);
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(temp_dir / "trace.csv");
    std::ofstream output(temp_dir / "malformed.csv");
    output << input.rdbuf() << "0.5,0.5,0,not-a-number,1\n";
  }
  Mpi::Barrier(Mpi::World());
  CHECK_THROWS_WITH(SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "absent.csv")),
                    ContainsSubstring("Unable to open prescribed potential trace file"));
  CHECK_THROWS_WITH(SourceExcitation(TraceFileConfig(temp_dir, temp_dir)),
                    ContainsSubstring("contains no data"));
  CHECK_THROWS_WITH(SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "malformed.csv")),
                    ContainsSubstring("Could not parse prescribed potential trace file"));
}

// The plain-row parse of a trace file's rows (ParsePlainTraceRow) against the stream's:
// random doubles over the whole range in the printf forms and the stream form of the
// fixtures (17 digits), with the separators of real files; then rows at the edges.
TEST_CASE("ParsePlainTraceRow gives the stream's doubles to the bit",
          "[tracepotentialrow][Serial]")
{
  std::mt19937_64 rng(2595);
  std::uniform_int_distribution<std::uint64_t> bits;
  std::uniform_real_distribution<double> coordinate(-2.0e3, 2.0e3);
  const char *formats[] = {"%.17g", "%.16e",  "%.6e",  "%.3f",
                           "%g",    "%+.17g", "%.15E", "%+.9e"};
  const char *separators[] = {",", ", ", ",\t", " "};
  int taken_rows = 0;
  for (int k = 0; k < 20000; k++)
  {
    std::ostringstream stream_form;
    stream_form << std::setprecision(17);
    std::string line;
    for (int c = 0; c < 5; c++)
    {
      double value = coordinate(rng);
      if (c >= 3)
      {
        const std::uint64_t b = bits(rng);  // Any finite double, subnormals among them.
        std::memcpy(&value, &b, sizeof(value));
        value = std::isfinite(value) ? value : 0.0;
      }
      char token[512];
      std::snprintf(token, sizeof(token), formats[(k + c) % 8], value);
      line += token;
      line += (c < 4) ? separators[k % 4] : ((k % 5 == 0) ? "\r" : "");
      stream_form << value << ((c < 4) ? "," : "");
    }
    for (const auto &row : {line, stream_form.str()})
    {
      CAPTURE(row);
      bool taken = false;
      CHECK(ParsedAsTheStream(row, taken));
      taken_rows += taken;
    }
  }
  CHECK(taken_rows == 40000);
  for (const std::string row :
       {"4.9e-324,1e-310,2.2250738585072014e-308,-0,0e-999", "5.,.5,+.5,+5,-.5",
        "1e0000000000000000000001,1E5,1e+5,1e-5,00012.5000", "  1,\t2 ,3,4\r", "1,,2,,3,4",
        "3.14159265358979323846264338327950288419716939937510,1,2,3", "", " , ,"})
  {
    CAPTURE(row);
    bool taken = false;
    CHECK(ParsedAsTheStream(row, taken));
    CHECK(taken);
  }
  // Refused, for the stream: a header, a comment after the data, inf, nan, hex, a token not
  // taken whole, a number out of range, a vertical tab; a failing token after taken ones
  // (the numbers taken before it are given back), a separator and an exponent that the
  // stream does not take.
  for (const std::string row :
       {"x,y,z,V,triangle", "1,2,3,4 # comment", "1,2,inf,4",    "nan,1,2,3", "0x1p3,1,2,3",
        "1e,2,3,4",         "1e+,2,3,4",         "1.5.3,2,3,4",  "1-2,3,4,5", "+-1,2,3,4",
        "--1,2,3,4",        "1e400,2,3,4",       "1e-400,2,3,4", "1,2,3,4\v", "+,1,2,3",
        "-,1,2,3",          ".,1,2,3",           "1,2,--3,4",    "1;2;3;4",   "1D5,2,3,4"})
  {
    CAPTURE(row);
    bool taken = true;
    CHECK(ParsedAsTheStream(row, taken));
    CHECK_FALSE(taken);
  }
}

// Every row of the trace file of this file's fixture, as LaplaceOperator reads it: the
// header refused, every data row taken with the stream's doubles.
TEST_CASE_METHOD(test::SharedTempDir,
                 "ParsePlainTraceRow takes every data row of a written trace file",
                 "[tracepotentialrow][Serial]")
{
  WriteTraceFileFixture(temp_dir);
  std::ifstream input(temp_dir / "trace.csv");
  std::string line;
  int line_number = 0, taken_rows = 0;
  while (std::getline(input, line))
  {
    CAPTURE(line);
    line_number++;
    bool taken = false;
    CHECK(ParsedAsTheStream(line, taken));
    CHECK(taken == (line_number > 1));
    taken_rows += taken;
  }
  CHECK(taken_rows == 3 * 8);  // 8 triangles on the face z = 0 of 2 x 2 x 2 cubes.
}

}  // namespace palace
