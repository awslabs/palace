// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "test-helpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <random>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <unistd.h>
#include "fem/substructuremesh.hpp"
#include "fixtures.hpp"
#include "linalg/lowertriangle.hpp"
#include "models/drivensubstructure.hpp"
#include "utils/iodata.hpp"

mfem::Mesh SingleTetMesh()
{
  auto mesh = mfem::Mesh(3, 4, 1, 4);
  mesh.AddVertex(0.0, 0.0, 0.0);
  mesh.AddVertex(1.0, 0.0, 0.0);
  mesh.AddVertex(0.0, 1.0, 0.0);
  mesh.AddVertex(0.0, 0.0, 1.0);
  mesh.AddTet(0, 1, 2, 3);
  mesh.AddBdrTriangle(1, 2, 3, 1);
  mesh.AddBdrTriangle(0, 3, 2, 2);
  mesh.AddBdrTriangle(0, 1, 3, 3);
  mesh.AddBdrTriangle(0, 2, 1, 4);
  mesh.FinalizeTopology();
  mesh.Finalize(true, false);
  return mesh;
}

std::string CaptureStdout(const std::function<void()> &f)
{
  std::fflush(stdout);
  std::FILE *file = std::tmpfile();
  const int saved = dup(fileno(stdout));
  dup2(fileno(file), fileno(stdout));
  auto restore = [&]()
  {
    std::fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
  };
  try
  {
    f();
  }
  catch (...)
  {
    restore();
    std::fclose(file);
    throw;
  }
  restore();
  std::rewind(file);
  std::string out;
  for (int c = std::fgetc(file); c != EOF; c = std::fgetc(file))
  {
    out.push_back(static_cast<char>(c));
  }
  std::fclose(file);
  return out;
}

mfem::Mesh MakeInteriorBoundaryBox()
{
  constexpr int nx = 4, n = 2;
  auto vid = [](int i, int j, int k) { return (i * (n + 1) + j) * (n + 1) + k; };
  mfem::Mesh mesh(3, (nx + 1) * (n + 1) * (n + 1), nx * n * n, 2 * n * n * 2 + 4 * nx * n,
                  3);
  for (int i = 0; i <= nx; i++)
  {
    for (int j = 0; j <= n; j++)
    {
      for (int k = 0; k <= n; k++)
      {
        mesh.AddVertex(0.5 * i, 0.5 * j, 0.5 * k);
      }
    }
  }
  for (int i = 0; i < nx; i++)
  {
    for (int j = 0; j < n; j++)
    {
      for (int k = 0; k < n; k++)
      {
        const int v[8] = {vid(i, j, k),
                          vid(i + 1, j, k),
                          vid(i + 1, j + 1, k),
                          vid(i, j + 1, k),
                          vid(i, j, k + 1),
                          vid(i + 1, j, k + 1),
                          vid(i + 1, j + 1, k + 1),
                          vid(i, j + 1, k + 1)};
        mesh.AddHex(v, (i < 2) ? 1 : 2);
      }
    }
  }
  for (int a = 0; a < n; a++)
  {
    for (int b = 0; b < n; b++)
    {
      for (const auto [i, attr] : {std::pair{0, 1}, {2, 4}, {3, 5}, {nx, 2}})
      {
        const int q[4] = {vid(i, a, b), vid(i, a + 1, b), vid(i, a + 1, b + 1),
                          vid(i, a, b + 1)};
        mesh.AddBdrQuad(q, attr);
      }
    }
  }
  for (int i = 0; i < nx; i++)
  {
    for (int a = 0; a < n; a++)
    {
      for (int side = 0; side <= n; side += n)
      {
        const int qy[4] = {vid(i, side, a), vid(i + 1, side, a), vid(i + 1, side, a + 1),
                           vid(i, side, a + 1)};
        const int qz[4] = {vid(i, a, side), vid(i + 1, a, side), vid(i + 1, a + 1, side),
                           vid(i, a + 1, side)};
        mesh.AddBdrQuad(qy, 3);
        mesh.AddBdrQuad(qz, 3);
      }
    }
  }
  mesh.FinalizeHexMesh(1, 0, true);
  return mesh;
}

std::string TestMeshPath(const std::string &name)
{
  const std::string stored_dir = PALACE_TEST_DATA_DIR "/mesh/";
  static const std::map<std::string, std::string> simplicial_parent = {
      {"star-tri.mesh", "star-quad.mesh"}, {"fichera-tet.mesh", "fichera-hex.mesh"}};
  const auto it = simplicial_parent.find(name);
  if (it == simplicial_parent.end())
  {
    return stored_dir + name;
  }

  // Each process (CTest job or MPI rank) writes its own copy, so no two processes share a
  // file. MakeSimplicial is deterministic, so all ranks read the same mesh.
  static const palace::test::PerRankTempDir dir;
  const auto path = dir.temp_dir / name;
  if (!std::filesystem::exists(path))
  {
    mfem::Mesh parent(stored_dir + it->second);
    auto mesh = mfem::Mesh::MakeSimplicial(parent);
    std::ofstream out(path);
    // Full precision, so the file holds exactly the parent's vertex coordinates.
    out.precision(std::numeric_limits<double>::max_digits10);
    mesh.Print(out);
    if (!out)
    {
      throw std::runtime_error("Failed to write " + path.string());
    }
  }
  return path.string();
}

namespace palace::test
{

void SetModelRun(nlohmann::json &config, std::string_view mode,
                 const std::string &model_path)
{
  const std::filesystem::path path(model_path);
  if (mode == "Online")
  {
    config["Solver"]["Substructuring"]["ModelFile"] = model_path;
    return;
  }
  if (path.filename() != "environment.model")
  {
    throw std::invalid_argument("An offline run saves its model as environment.model!");
  }
  config["Problem"]["Output"] = path.parent_path().string();
  config["Solver"]["Substructuring"]["SaveModel"] = true;
  std::error_code ec;
  std::filesystem::create_directories(path.parent_path(), ec);
}

mfem::Mesh ReadSerialRegionMesh(IoData &iodata,
                                const std::function<void(mfem::Mesh &)> &change)
{
  auto serial = std::make_unique<mfem::Mesh>(
      RegionMeshPath(iodata.solver.substructuring->model_file).c_str());
  if (change)
  {
    change(*serial);
  }
  iodata.region_mesh_interface = AddModelCollar(serial, iodata);
  return std::move(*serial);
}

std::unique_ptr<mfem::ParMesh>
ReadRegionMesh(IoData &iodata, const std::function<void(mfem::Mesh &)> &change)
{
  mfem::Mesh serial = ReadSerialRegionMesh(iodata, change);
  return std::make_unique<mfem::ParMesh>(Mpi::World(), serial);
}

std::string CaptureStdout(const std::function<void()> &f)
{
  struct Redirect
  {
    std::FILE *file = std::tmpfile();
    int saved = -1;
    Redirect()
    {
      if (!file)
      {
        throw std::runtime_error("Failed to open a temporary file for the standard output");
      }
      std::fflush(stdout);
      saved = dup(fileno(stdout));
      dup2(fileno(file), fileno(stdout));
    }
    ~Redirect()
    {
      std::fflush(stdout);
      dup2(saved, fileno(stdout));
      close(saved);
      std::fclose(file);
    }
  } redirect;
  f();
  std::fflush(stdout);
  std::rewind(redirect.file);
  std::string out;
  for (int c; (c = std::fgetc(redirect.file)) != EOF;)
  {
    out.push_back(static_cast<char>(c));
  }
  return out;
}

std::vector<std::array<mfem::Vector, 3>> ObliqueFrames(int num_frames)
{
  std::mt19937 gen(877);
  std::normal_distribution<double> dist;
  std::vector<std::array<mfem::Vector, 3>> frames;
  while (static_cast<int>(frames.size()) < num_frames)
  {
    mfem::Vector n(3), a(3), e1(3), e2(3);
    for (int d = 0; d < 3; d++)
    {
      n(d) = dist(gen);
      a(d) = dist(gen);
    }
    n /= n.Norml2();
    a.Add(-(a * n), n);
    if (a.Norml2() < 1.0e-3 || std::abs(n(0) * n(1) * n(2)) < 1.0e-2)
    {
      continue;  // Keep the planes oblique to every axis
    }
    e1 = a;
    e1 /= e1.Norml2();
    e2(0) = n(1) * e1(2) - n(2) * e1(1);
    e2(1) = n(2) * e1(0) - n(0) * e1(2);
    e2(2) = n(0) * e1(1) - n(1) * e1(0);
    frames.push_back({e1, e2, n});
  }
  return frames;
}

std::vector<std::complex<double>> ReadDrivenRecord(const DrivenSubstructureModel &model,
                                                   const std::string &path, int j)
{
  // A complex record as saved, or a real one with its imaginary part U diag(lambda) U^T
  // added back, S_E by the columns of its lower triangle (from its blocks, for a record in
  // block low-rank form).
  const auto layouts = model.RecordLayouts(path, MPI_COMM_SELF);
  MFEM_VERIFY(j >= 0 && static_cast<std::size_t>(j) < layouts.size(),
              "No record " << j << " in the substructuring model \"" << path << "\"!");
  const auto &layout = layouts[j];
  const int rank = layout.rank, n = model.nG;
  const auto sz = model.PartSizes();
  std::vector<std::complex<double>> x(sz[0] + sz[1] + sz[2] + sz[3]);
  std::ifstream f(path, std::ios::binary);
  f.seekg(layout.pos);
  auto read = [&f](auto *y, std::size_t m)
  { f.read(reinterpret_cast<char *>(y), static_cast<std::streamsize>(sizeof(*y) * m)); };
  if (layout.Compressed())
  {
    long long nb = 0;
    read(&nb, 1);
    std::vector<int> ranks(nb);
    read(ranks.data(), ranks.size());
    auto blr =
        std::make_shared<const BlrLayout>(MPI_COMM_SELF, PointClusters(model.clusters));
    const auto &cl = blr->Clusters();
    auto expand = [&]<typename T>()
    {
      std::vector<typename BlrSymmetric<T>::Block> blocks(nb);
      for (long long b = 0; b < nb; b++)
      {
        const auto [i, k] = blr->Block(b);
        blocks[b].rank = ranks[b];
        blocks[b].data.resize(
            BlrSymmetric<T>::Entries(cl.Length(i), cl.Length(k), ranks[b]));
        read(blocks[b].data.data(), blocks[b].data.size());
      }
      const BlrSymmetric<T> B(blr, std::move(blocks));
      std::vector<std::complex<double>> D;
      for (long long b = 0; b < nb; b++)
      {
        const auto [i, k] = blr->Block(b);
        const int m = cl.Length(i), w = cl.Length(k);
        D.assign(static_cast<std::size_t>(m) * w, 0.0);
        B.AddBlock(b, 1.0, D);
        for (int c = 0; c < w; c++)
        {
          for (int r = 0; r < m; r++)
          {
            const long long g = cl.perm[cl.offset[i] + r], h = cl.perm[cl.offset[k] + c];
            const long long lo = std::min(g, h), hi = std::max(g, h);
            x[TriangleColumnStart(n, lo) + (hi - lo)] =
                D[r + static_cast<std::size_t>(m) * c];
          }
        }
      }
    };
    if (rank < 0)
    {
      expand.template operator()<std::complex<double>>();
      read(x.data() + sz[0], x.size() - sz[0]);
      MFEM_VERIFY(f, "Truncated substructuring model \"" << path << "\"!");
      return x;
    }
    expand.template operator()<double>();
  }
  else if (rank < 0)
  {
    read(x.data(), x.size());
    MFEM_VERIFY(f, "Truncated substructuring model \"" << path << "\"!");
    return x;
  }
  else
  {
    std::vector<double> re(sz[0]);
    read(re.data(), re.size());
    for (std::size_t e = 0; e < re.size(); e++)
    {
      x[e] = re[e];
    }
  }
  std::vector<double> lambda(rank), U(static_cast<std::size_t>(rank) * n);
  double r = 0.0;
  read(&r, 1);
  read(lambda.data(), lambda.size());
  read(U.data(), U.size());
  read(x.data() + sz[0], x.size() - sz[0]);
  std::size_t e = 0;
  for (int b = 0; b < n; b++)
  {
    for (int a = b; a < n; a++, e++)
    {
      double im = 0.0;
      for (int c = 0; c < rank; c++)
      {
        im += U[a + static_cast<std::size_t>(c) * n] * lambda[c] *
              U[b + static_cast<std::size_t>(c) * n];
      }
      x[e] += std::complex<double>(0.0, im);
    }
  }
  MFEM_VERIFY(f, "Truncated substructuring model \"" << path << "\"!");
  return x;
}

std::complex<double> ExactAbsorbingParallelPlateKn(double W, double H, double k, int m,
                                                   int abc_order)
{
  auto F = [&](std::complex<double> kappa)
  {
    const std::complex<double> gamma =
        (abc_order > 1) ? 0.5 * k + 0.5 * kappa * kappa / k : std::complex<double>(k);
    return kappa * std::sin(0.5 * kappa * W) -
           std::complex<double>(0.0, 1.0) * gamma * std::cos(0.5 * kappa * W);
  };
  // Secant iteration from near the mode with PEC sides (κ = π/W).
  std::complex<double> kappa0(0.9 * std::numbers::pi / W, 0.1 / W),
      kappa1(std::numbers::pi / W, 0.0);
  std::complex<double> F0 = F(kappa0), F1 = F(kappa1);
  for (int it = 0; it < 100 && std::abs(kappa1 - kappa0) > 1.0e-15 * std::abs(kappa1); it++)
  {
    const std::complex<double> kappa2 = kappa1 - F1 * (kappa1 - kappa0) / (F1 - F0);
    kappa0 = kappa1;
    F0 = F1;
    kappa1 = kappa2;
    F1 = F(kappa1);
  }
  const double ky = m * std::numbers::pi / H;
  return std::sqrt(k * k - kappa1 * kappa1 - ky * ky);
}

}  // namespace palace::test
