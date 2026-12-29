// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "floquetphase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <fmt/ranges.h>
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"

namespace palace
{

bool FloquetPhase::DependsOnFrequency() const
{
  return mat_op && mat_op->HasFloquetFrequencyScaling();
}

mfem::Vector FloquetPhase::GetWaveVector(double omega, int sign) const
{
  if (!mat_op)
  {
    return {};
  }
  MFEM_VERIFY(omega > 0.0 || !DependsOnFrequency(),
              "The Floquet phase needs the frequency with FloquetReferenceFrequency!");
  const auto k_F = mat_op->GetFloquetWaveVector(omega);
  mfem::Vector k(3);
  std::copy(k_F.begin(), k_F.end(), k.HostWrite());
  for (const auto &e : continued)
  {
    k.Add(-(e * k), e);
  }
  k *= sign;
  return k;
}

std::complex<double> EvalFloquetPhase(const mfem::Vector &k, const mfem::Vector &x)
{
  return (k.Size() > 0) ? std::polar(1.0, k * x) : 1.0;
}

std::complex<double> EvalFloquetPhase(const mfem::Vector &k, mfem::ElementTransformation &T,
                                      const mfem::IntegrationPoint &ip)
{
  if (k.Size() == 0)
  {
    return 1.0;
  }
  double x_data[3];
  mfem::Vector x(x_data, 3);
  T.Transform(ip, x);
  return EvalFloquetPhase(k, x);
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
  const auto phase = c * EvalFloquetPhase(k, T, ip);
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

PeriodicContinuation::Directions
PeriodicContinuation::GetDirections(const mfem::Array<int> &attr_list) const
{
  // Gather the corners of all faces of the boundary, with their numbers.
  auto &mesh = *h1_fespace.GetParMesh();
  const auto marker = mesh::AttrToMarker(mesh::GetMaxBdrAttribute(mesh), attr_list, true);
  const auto *id_data = id.HostRead();
  std::vector<double> local;
  mfem::Array<int> dofs;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (!marker[mesh.GetBdrAttribute(be) - 1])
    {
      continue;
    }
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
  auto Difference = [&](std::size_t i, std::size_t j)
  {
    mfem::Vector d(3);
    for (int k = 0; k < 3; k++)
    {
      d(k) = data[4 * j + 1 + k] - data[4 * i + 1 + k];
    }
    return d;
  };
  double size = 0.0;
  for (std::size_t i = 0; i < n; i++)
  {
    size = std::max(size, Difference(0, i).Normlinf());
  }

  // Connect the corners of each face, and those with the same number at the same place.
  std::vector<std::size_t> parent(n), order(n);
  std::iota(parent.begin(), parent.end(), 0);
  std::iota(order.begin(), order.end(), 0);
  auto Find = [&](std::size_t i)
  {
    while (parent[i] != i)
    {
      i = parent[i] = parent[parent[i]];
    }
    return i;
  };
  for (std::size_t i = 0; i < n; i++)
  {
    parent[Find(i)] = Find(i - i % 4);
  }
  constexpr double id_tol = 0.25;  // For numbers below 2⁴⁴, above the round-off
  std::ranges::sort(order, {}, [&](std::size_t i) { return data[4 * i]; });
  std::vector<std::pair<std::size_t, std::size_t>> copies;
  for (std::size_t a = 0, b = 0; a < n; a = b)
  {
    std::vector<std::size_t> places;
    for (b = a; b < n && data[4 * order[b]] - data[4 * order[a]] < id_tol; b++)
    {
      const auto same = std::ranges::find_if(
          places, [&](std::size_t i)
          { return Difference(i, order[b]).Normlinf() <= 1.0e-6 * size; });
      if (same != places.end())
      {
        parent[Find(order[b])] = Find(*same);
        continue;
      }
      for (const auto i : places)
      {
        copies.emplace_back(i, order[b]);
      }
      places.push_back(order[b]);
    }
  }

  // First the translations between connected copies, then the others if they have a
  // component besides, up to the accuracy of the mesh.
  Directions directions;
  for (const bool connected : {true, false})
  {
    for (const auto &[i, j] : copies)
    {
      if ((Find(i) == Find(j)) != connected)
      {
        continue;
      }
      auto d = Difference(i, j);
      d /= d.Norml2();
      for (const auto &e : directions.all)
      {
        d.Add(-(e * d), e);
      }
      if (const double norm = d.Norml2(); norm > 1.0e-3)
      {
        d /= norm;
        directions.all.push_back(d);
        if (!connected)
        {
          directions.cut.push_back(d);
        }
      }
    }
  }
  return directions;
}

void PeriodicContinuation::WarnCut(std::string_view kind, const std::vector<int> &indices)
{
  if (!indices.empty())
  {
    Mpi::Warning("Periodic boundaries cut the {} {} into separate parts: the phase of the "
                 "component of the Floquet wave vector across the cut is not included!\n",
                 kind, fmt::join(indices, ", "));
  }
}

}  // namespace palace
