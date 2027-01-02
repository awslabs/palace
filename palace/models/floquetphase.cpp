// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "floquetphase.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"

namespace palace
{

bool FloquetPhase::DependsOnFrequency() const
{
  return mat_op && mat_op->HasFloquetFrequencyScaling();
}

FloquetPhase::Wave FloquetPhase::GetWave(double omega, int sign) const
{
  if (!mat_op)
  {
    return {};
  }
  MFEM_VERIFY(omega > 0.0 || !DependsOnFrequency(),
              "The Floquet phase needs the frequency with FloquetReferenceFrequency!");
  const auto k_F = mat_op->GetFloquetWaveVector(omega);
  Wave wave{mfem::Vector(3), &boundary.shifts};
  std::copy(k_F.begin(), k_F.end(), wave.k.HostWrite());
  for (const auto &e : boundary.continued)
  {
    wave.k.Add(-(e * wave.k), e);
  }
  wave.k *= sign;
  return wave;
}

std::complex<double> FloquetPhase::Wave::Eval(mfem::ElementTransformation &T,
                                              const mfem::IntegrationPoint &ip) const
{
  if (k.Size() == 0)
  {
    return 1.0;
  }
  double x_data[3];
  mfem::Vector x(x_data, 3);
  T.Transform(ip, x);
  if (const auto it = shifts->find(T.ElementNo); it != shifts->end())
  {
    x += it->second;
  }
  return Eval(x);
}

std::complex<double> FloquetPhase::Wave::Eval(const mfem::Vector &x) const
{
  return (k.Size() > 0) ? std::polar(1.0, k * x) : 1.0;
}

bool HasComponent(const mfem::Vector &k, const std::vector<mfem::Vector> &directions)
{
  return std::ranges::any_of(directions, [&k](const mfem::Vector &e)
                             { return std::abs(k * e) > 1.0e-4 * k.Norml2(); });
}

void FloquetPhaseCoefficient::Eval(mfem::Vector &V, mfem::ElementTransformation &T,
                                   const mfem::IntegrationPoint &ip)
{
  Q->Eval(V, T, ip);
  const auto phase = c * wave.Eval(T, ip);
  V *= imag ? phase.imag() : phase.real();
}

PeriodicContinuation::PeriodicContinuation(const mfem::ParFiniteElementSpace &h1_fespace)
  : h1_fespace(h1_fespace), id(h1_fespace.GetVSize())
{
  // Random numbers for the true dofs (the finalizer of SplitMix64 of their global index),
  // so that those interpolated to the hanging vertices of nonconforming meshes differ too.
  mfem::Vector true_id(h1_fespace.GetTrueVSize());
  auto *data = true_id.HostWrite();
  for (int i = 0; i < true_id.Size(); i++)
  {
    auto z = static_cast<std::uint64_t>(h1_fespace.GetMyTDofOffset() + i + 1);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    data[i] = static_cast<double>((z ^ (z >> 31)) >> 20);
  }
  h1_fespace.GetProlongationMatrix()->Mult(true_id, id);
}

UnfoldedBoundary PeriodicContinuation::Unfold(const mfem::Array<int> &attr_list) const
{
  // Gather the corners of all faces of the boundary, with their numbers.
  auto &mesh = *h1_fespace.GetParMesh();
  const auto marker = mesh::AttrToMarker(mesh::GetMaxBdrAttribute(mesh), attr_list, true);
  const auto *id_data = id.HostRead();
  std::vector<double> local;
  std::vector<int> local_faces;
  mfem::Array<int> dofs;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (!marker[mesh.GetBdrAttribute(be) - 1])
    {
      continue;
    }
    local_faces.push_back(be);
    h1_fespace.GetBdrElementDofs(be, dofs);
    auto &T = *mesh.GetBdrElementTransformation(be);
    const auto &corners = *mfem::Geometries.GetVertices(T.GetGeometryType());
    for (int c = 0; c < 4; c++)
    {
      const int v = std::min(c, corners.GetNPoints() - 1);  // The last one twice
      mfem::Vector x(3);
      T.Transform(corners.IntPoint(v), x);
      local.insert(local.end(), {id_data[dofs[v]], x(0), x(1), x(2)});
    }
  }
  const MPI_Comm comm = mesh.GetComm();
  const int send = static_cast<int>(local.size());
  std::vector<int> counts(Mpi::Size(comm)), displs(Mpi::Size(comm), 0);
  Mpi::Allgather(1, &send, counts.data(), comm);
  std::partial_sum(counts.begin(), counts.end() - 1, displs.begin() + 1);
  std::vector<double> data(displs.back() + counts.back());
  Mpi::Allgatherv(send, local.data(), data.data(), counts.data(), displs.data(), comm);
  const auto n = data.size() / 4;
  auto Corner = [&](std::size_t i)
  { return mfem::Vector({data[4 * i + 1], data[4 * i + 2], data[4 * i + 3]}); };
  double size = 0.0;
  for (std::size_t i = 0; i < n; i++)
  {
    auto d = Corner(i);
    d -= Corner(0);
    size = std::max(size, d.Normlinf());
  }
  const double tol = 1.0e-6 * size;  // The accuracy of the mesh

  // Each face has a translation relative to its parent, and the root of its tree has none.
  std::vector<std::size_t> parent(n / 4), order(n);
  std::vector<mfem::Vector> shift(n / 4, mfem::Vector({0.0, 0.0, 0.0}));
  std::iota(parent.begin(), parent.end(), 0);
  std::iota(order.begin(), order.end(), 0);
  auto Find = [&](std::size_t f)
  {
    auto s = mfem::Vector({0.0, 0.0, 0.0});
    while (parent[f] != f)
    {
      shift[f] += shift[parent[f]];
      parent[f] = parent[parent[f]];
      s += shift[f];
      f = parent[f];
    }
    return std::make_pair(f, s);
  };

  // Join the faces at the corners with the same number.
  UnfoldedBoundary boundary;
  constexpr double id_tol = 0.25;  // For numbers below 2⁴⁴, above the round-off
  std::ranges::sort(order, {}, [&](std::size_t i) { return data[4 * i]; });
  for (std::size_t a = 0, b = 0; b < n; b++)
  {
    const auto i = order[a], j = order[b];
    if (data[4 * j] - data[4 * i] >= id_tol)
    {
      a = b;
      continue;
    }
    // The translation of the second tree which brings its corner to that of the first.
    const auto [root_i, shift_i] = Find(i / 4);
    const auto [root_j, shift_j] = Find(j / 4);
    auto d = Corner(i);
    d -= Corner(j);
    d += shift_i;
    d -= shift_j;
    const bool moved = d.Normlinf() > tol;
    if (root_i != root_j)
    {
      parent[root_j] = root_i;
      if (moved)
      {
        shift[root_j] = d;
      }
    }
    else if (moved)
    {
      d /= d.Norml2();
      for (const auto &e : boundary.continued)
      {
        d.Add(-(e * d), e);
      }
      if (const double norm = d.Norml2(); norm > 1.0e-3)
      {
        d /= norm;
        boundary.continued.push_back(d);
      }
    }
  }

  // The translations relative to the part of each tree with the lowest corner, without
  // their component in the directions in which the boundary continues.
  auto Lower = [&](std::size_t i, std::size_t j)
  {
    auto d = Corner(j);
    d -= Corner(i);
    const auto *c = std::find_if(d.begin(), d.end(),
                                 [tol](double value) { return std::abs(value) > tol; });
    return c != d.end() && *c > 0.0;
  };
  std::vector<std::size_t> lowest(n / 4, n);
  for (std::size_t i = 0; i < n; i++)
  {
    auto &l = lowest[Find(i / 4).first];
    if (l == n || Lower(i, l))
    {
      l = i;
    }
  }
  for (std::size_t f = 0; f < local_faces.size(); f++)
  {
    auto [root, s] = Find(displs[Mpi::Rank(comm)] / 16 + f);
    s -= Find(lowest[root] / 4).second;
    for (const auto &e : boundary.continued)
    {
      s.Add(-(e * s), e);
    }
    if (s.Normlinf() > tol)
    {
      boundary.shifts.emplace(local_faces[f], std::move(s));
    }
  }
  return boundary;
}

}  // namespace palace
