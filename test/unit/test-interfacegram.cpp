// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <memory>
#include <type_traits>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/interfacegram.hpp"
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

using namespace palace;

namespace
{

// The two kernels of the batched interface Gram against MFEM's own calls (the old form) on
// a real mesh of the tree: the 3D CPW of the test data (substrate 1, vacuum 2; the metal
// sheets 1 and 2 and the exposed substrate 3 are interior faces with an element on each
// side). The fields are smooth projections, distinct for each of the N sources; the flux
// fields D live in an RT space, so that a shape held for one space is never read for the
// other.
struct CpwSources
{
  mfem::Mesh serial;
  Mesh mesh;
  mfem::ND_FECollection nd{2, 3};
  mfem::RT_FECollection rt{1, 3};
  FiniteElementSpace nd_space, rt_space;
  config::PeriodicBoundaryData periodic;
  MaterialOperator materials;
  std::vector<std::unique_ptr<GridFunction>> E, D;

  static std::vector<config::MaterialData> Materials()
  {
    config::MaterialData substrate, vacuum;
    substrate.attributes = {1};
    substrate.epsilon_r.s = {11.45, 11.45, 11.45};
    vacuum.attributes = {2};
    return {substrate, vacuum};
  }

  explicit CpwSources(int n)
    : serial(mfem::Mesh::LoadFromFile(
          (std::filesystem::path(PALACE_TEST_DATA_DIR) / "mesh/cpw3d-surface-nc.msh")
              .string())),
      mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial)), nd_space(mesh, &nd),
      rt_space(mesh, &rt),
      materials(Materials(), periodic, ProblemType::ELECTROSTATIC, mesh)
  {
    for (int s = 0; s < n; s++)
    {
      const double a = 0.013 * (s + 1), b = 0.021 - 0.004 * s, c = 0.7 + 0.1 * s;
      mfem::VectorFunctionCoefficient field(
          3,
          [=](const mfem::Vector &x, mfem::Vector &V)
          {
            V(0) = std::sin(a * x(0) + b * x(1)) + c * 0.01 * x(2);
            V(1) = std::cos(b * x(2) - a * x(0)) - 0.5 * c;
            V(2) = std::sin(c * 0.02 * x(1)) * std::cos(a * x(2)) + 0.3 * s;
          });
      E.push_back(std::make_unique<GridFunction>(nd_space));
      E.back()->Real().ProjectCoefficient(field);
      E.back()->Real().ExchangeFaceNbrData();
      D.push_back(std::make_unique<GridFunction>(rt_space));
      D.back()->Real().ProjectCoefficient(field);
      D.back()->Real().ExchangeFaceNbrData();
    }
  }
};

// A tally of evaluations compared bit for bit.
struct Tally
{
  std::int64_t values = 0, equal = 0;
  void Add(const mfem::Vector &a, const mfem::Vector &b)
  {
    values++;
    equal += (a.Size() == b.Size() &&
              std::memcmp(a.GetData(), b.GetData(), sizeof(double) * a.Size()) == 0);
  }
};

}  // namespace

namespace
{

// The batched amplitudes of the N sources at every sample of the given boundary attributes
// (EvalEnergyField in the batched pass's order: the N coefficients at one sample, then the
// next sample): N coefficients by MFEM's evaluation (the old form) against the pass's form
// (N coefficients sharing one shape cache, with the fields' local data, and the first one's
// geometry: SetGeometrySource), compared bit for bit. With reverse, each sample's
// coefficients are evaluated last to first: the others then find the first one at the
// previous sample and make their own geometry. The new form's amplitudes and the samples'
// weights are kept in the pass's layout for the product's check.
template <InterfaceDielectric Type>
Tally CompareAmplitudes(CpwSources &cpw, const std::vector<int> &attributes, bool flux,
                        ElementVectorShapeCache &cache, std::vector<double> &weights,
                        std::vector<double> &amplitudes, bool reverse = false)
{
  std::vector<std::unique_ptr<InterfaceDielectricCoefficient<Type>>> plain, cached;
  for (std::size_t s = 0; s < cpw.E.size(); s++)
  {
    const GridFunction *D = flux ? cpw.D[s].get() : nullptr;
    plain.push_back(std::make_unique<InterfaceDielectricCoefficient<Type>>(
        *cpw.E[s], cpw.materials, 0.2, 4.0, nullptr, D));
    cached.push_back(std::make_unique<InterfaceDielectricCoefficient<Type>>(
        *cpw.E[s], cpw.materials, 0.2, 4.0, nullptr, D));
    cached.back()->SetVectorShapeCache(&cache);
    if (s > 0)
    {
      cached.back()->SetGeometrySource(cached.front().get());
    }
  }
  auto &mesh = cpw.mesh.Get();
  Tally tally;
  mfem::Vector a;
  std::vector<mfem::Vector> b(cpw.E.size());
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (std::find(attributes.begin(), attributes.end(), mesh.GetBdrAttribute(be)) ==
        attributes.end())
    {
      continue;
    }
    auto *T = mesh.GetBdrElementTransformation(be);
    const auto &ir = mfem::IntRules.Get(mesh.GetBdrElementGeometry(be), 4);
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      const auto &ip = ir.IntPoint(q);
      T->SetIntPoint(&ip);
      weights.push_back(ip.weight * T->Weight());
      for (std::size_t k = 0; k < cpw.E.size(); k++)
      {
        const std::size_t s = reverse ? cpw.E.size() - 1 - k : k;
        plain[s]->EvalEnergyField(*T, ip, a);
        cached[s]->EvalEnergyField(*T, ip, b[s]);
        tally.Add(a, b[s]);
      }
      for (const auto &field : b)
      {
        amplitudes.insert(amplitudes.end(), field.begin(), field.end());
      }
    }
  }
  return tally;
}

// The pass's two sample matrices (N x S normal, N x sdim S tangential amplitudes, each
// scaled by sqrt(w / 2)) from the amplitudes of CompareAmplitudes.
void SampleMatrices(int n, const std::vector<double> &weights,
                    const std::vector<double> &amplitudes, mfem::DenseMatrix &normal,
                    mfem::DenseMatrix &tangential)
{
  const int samples = static_cast<int>(weights.size()), sdim = 3;
  normal.SetSize(n, samples);
  tangential.SetSize(n, sdim * samples);
  for (int sample = 0; sample < samples; sample++)
  {
    const double scale = std::sqrt(0.5 * weights[sample]);
    for (int s = 0; s < n; s++)
    {
      const std::size_t offset = (static_cast<std::size_t>(sample) * n + s) * (sdim + 1);
      normal(s, sample) = scale * amplitudes[offset];
      for (int d = 0; d < sdim; d++)
      {
        tangential(s, sdim * sample + d) = scale * amplitudes[offset + d + 1];
      }
    }
  }
}

// AddMultAAtByColumns against mfem::AddMult_a_AAt(1.0, ...) on A, into a zero result and
// into a result already holding values: true when both results are equal bit for bit.
bool SameProduct(const mfem::DenseMatrix &A)
{
  const int n = A.Height();
  for (const bool preloaded : {false, true})
  {
    mfem::DenseMatrix old_form(n), new_form(n);
    old_form = 0.0;
    for (int i = 0; preloaded && i < n; i++)
    {
      for (int j = 0; j < n; j++)
      {
        old_form(i, j) = std::ldexp(1.0 + 0.37 * i - 0.11 * j, (i * 7 + j * 3) % 9 - 4);
      }
    }
    new_form = old_form;
    mfem::AddMult_a_AAt(1.0, A, old_form);
    AddMultAAtByColumns(A, new_form);
    if (n > 0 && std::memcmp(old_form.Data(), new_form.Data(), sizeof(double) * n * n) != 0)
    {
      return false;
    }
  }
  return true;
}

}  // namespace

TEST_CASE(
    "Batched interface amplitudes through a shared shape cache equal MFEM's bit for bit",
    "[InterfaceGram][Serial][Parallel]")
{
  // Every Type on its faces, with and without a recovered flux in the RT space: each of the
  // N = 5 amplitudes of every sample equal by memcmp, in the pass's order and with the
  // first coefficient last, and the cache used (each shape of a sample computed once for
  // the first source and reused by the four others; each field's local data on an element
  // gathered once and reused at the element's other samples).
  constexpr int n = 5;
  CpwSources cpw(n);
  using Type = InterfaceDielectric;
  const std::vector<int> metal = {1, 2}, exposed = {3};
  std::int64_t values = 0, equal = 0, computed = 0, reused = 0, gathered = 0,
               gathered_reused = 0;
  auto Run = [&](auto tag, const std::vector<int> &attributes, bool flux)
  {
    for (const bool reverse : {false, true})
    {
      ElementVectorShapeCache cache;
      std::vector<double> weights, amplitudes;
      const auto tally = CompareAmplitudes<decltype(tag)::value>(
          cpw, attributes, flux, cache, weights, amplitudes, reverse);
      values += tally.values;
      equal += tally.equal;
      computed += static_cast<std::int64_t>(cache.Computed());
      reused += static_cast<std::int64_t>(cache.Reused());
      gathered += static_cast<std::int64_t>(cache.Gathered());
      gathered_reused += static_cast<std::int64_t>(cache.GatheredReused());
      CHECK(tally.equal == tally.values);
      CHECK(cache.Reused() >= (n - 1) * cache.Computed());
      CHECK(cache.GatheredReused() >= cache.Gathered());
    }
  };
  for (const bool flux : {false, true})
  {
    Run(std::integral_constant<Type, Type::MA>{}, metal, flux);
    Run(std::integral_constant<Type, Type::MS>{}, metal, flux);
    Run(std::integral_constant<Type, Type::SA>{}, exposed, flux);
  }
  Run(std::integral_constant<Type, Type::DEFAULT>{}, exposed, false);
  Mpi::GlobalSum(1, &values, Mpi::World());
  Mpi::GlobalSum(1, &equal, Mpi::World());
  Mpi::GlobalSum(1, &computed, Mpi::World());
  Mpi::GlobalSum(1, &reused, Mpi::World());
  Mpi::GlobalSum(1, &gathered, Mpi::World());
  Mpi::GlobalSum(1, &gathered_reused, Mpi::World());
  INFO("values " << values << ", equal " << equal << ", shapes computed " << computed
                 << ", reused " << reused << ", local data gathered " << gathered
                 << ", reused " << gathered_reused);
  CHECK(values > 0);
  CHECK(equal == values);
  CHECK(computed > 0);
  CHECK(reused >= (n - 1) * computed);
  CHECK(gathered > 0);
  CHECK(gathered_reused > gathered);
}

TEST_CASE(
    "A coefficient reads the geometry of its source only at the sample the source made",
    "[InterfaceGram][Serial][Parallel]")
{
  // At each sample the source makes its geometry WITHOUT a normal (IsSummedSample); the
  // other coefficient needs one (MA): it makes its own, equal bit for bit to MFEM's form.
  // A source must be another coefficient with its own geometry.
  CpwSources cpw(2);
  using Coefficient = InterfaceDielectricCoefficient<InterfaceDielectric::MA>;
  Coefficient plain(*cpw.E[1], cpw.materials, 0.2, 4.0),
      source(*cpw.E[0], cpw.materials, 0.2, 4.0), other(*cpw.E[1], cpw.materials, 0.2, 4.0),
      third(*cpw.E[0], cpw.materials, 0.2, 4.0);
  other.SetGeometrySource(&source);
  CHECK_THROWS_WITH(source.SetGeometrySource(&source),
                    Catch::Matchers::ContainsSubstring("A geometry source must be"));
  CHECK_THROWS_WITH(third.SetGeometrySource(&other),
                    Catch::Matchers::ContainsSubstring("A geometry source must be"));
  auto &mesh = cpw.mesh.Get();
  Tally tally;
  mfem::Vector a, b;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr != 1 && attr != 2)
    {
      continue;
    }
    auto *T = mesh.GetBdrElementTransformation(be);
    const auto &ir = mfem::IntRules.Get(mesh.GetBdrElementGeometry(be), 4);
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      const auto &ip = ir.IntPoint(q);
      T->SetIntPoint(&ip);
      CHECK_FALSE(source.IsSummedSample(*T, ip));
      plain.EvalEnergyField(*T, ip, a);
      other.EvalEnergyField(*T, ip, b);
      tally.Add(a, b);
    }
  }
  Mpi::GlobalSum(1, &tally.values, Mpi::World());
  Mpi::GlobalSum(1, &tally.equal, Mpi::World());
  CHECK(tally.values > 0);
  CHECK(tally.equal == tally.values);
}

TEST_CASE("Shape cache on local and face-neighbour elements equals MFEM's bit for bit",
          "[InterfaceGram][Serial][Parallel]")
{
  // The faces shared between ranks: element 1 is local, element 2 a face neighbour (its
  // dofs from the exchanged data). At one rank there is no shared face and nothing to
  // compare; at two or more every face-neighbour value is compared.
  constexpr int n = 3;
  CpwSources cpw(n);
  auto &mesh = cpw.mesh.Get();
  mesh.ExchangeFaceNbrData();
  ElementVectorShapeCache cache;
  Tally tally;
  std::int64_t neighbor_values = 0;
  mfem::Vector a, b;
  for (int sf = 0; sf < mesh.GetNSharedFaces(); sf++)
  {
    auto *FET = mesh.GetSharedFaceTransformations(sf);
    const auto &ir = mfem::IntRules.Get(FET->GetGeometryType(), 4);
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      FET->SetAllIntPoints(&ir.IntPoint(q));
      for (auto *elem : {FET->Elem1, FET->Elem2})
      {
        for (const auto *fields : {&cpw.E, &cpw.D})
        {
          for (const auto &U : *fields)
          {
            U->Real().GetVectorValue(*elem, elem->GetIntPoint(), a);
            cache.GetVectorValue(U->Real(), *elem, b);
            tally.Add(a, b);
            neighbor_values += (elem == FET->Elem2);
          }
        }
      }
    }
  }
  Mpi::GlobalSum(1, &tally.values, Mpi::World());
  Mpi::GlobalSum(1, &tally.equal, Mpi::World());
  Mpi::GlobalSum(1, &neighbor_values, Mpi::World());
  INFO("values " << tally.values << ", face-neighbour values " << neighbor_values);
  CHECK(tally.equal == tally.values);
  CHECK((Mpi::Size(Mpi::World()) == 1 || neighbor_values > 0));
}

TEST_CASE("AddMultAAtByColumns equals MFEM's AddMult_a_AAt bit for bit",
          "[InterfaceGram][Serial][Parallel]")
{
  // (1) The pass's own sample matrices on the real mesh (the normal and the tangential
  // amplitudes of N = 5 sources, several Types): the product into a zero result and into a
  // result holding values, against MFEM's call, by memcmp. (2) Small shapes of every width
  // modulo four (the column blocks and the remaining columns), one row and none, entries of
  // both signs, exact zeros, a negative zero and magnitudes over 60 binary orders.
  constexpr int n = 5;
  CpwSources cpw(n);
  using Type = InterfaceDielectric;
  int matrices = 0, same = 0;
  auto Check = [&](auto tag, const std::vector<int> &attributes, bool flux)
  {
    ElementVectorShapeCache cache;
    std::vector<double> weights, amplitudes;
    CompareAmplitudes<decltype(tag)::value>(cpw, attributes, flux, cache, weights,
                                            amplitudes);
    mfem::DenseMatrix normal, tangential;
    SampleMatrices(n, weights, amplitudes, normal, tangential);
    for (const auto *A : {&normal, &tangential})
    {
      matrices++;
      same += SameProduct(*A);
    }
  };
  Check(std::integral_constant<Type, Type::MA>{}, {1, 2}, true);
  Check(std::integral_constant<Type, Type::MS>{}, {1, 2}, false);
  Check(std::integral_constant<Type, Type::SA>{}, {3}, true);
  Check(std::integral_constant<Type, Type::DEFAULT>{}, {3}, false);
  CHECK(same == matrices);

  std::uint64_t state = 0x9e3779b97f4a7c15ull;
  auto Next = [&state]()
  {
    state = state * 6364136223846793005ull + 1442695040888963407ull;
    return state >> 11;
  };
  int shapes = 0, same_shapes = 0;
  for (const int rows : {0, 1, 2, 3, 5, 8})
  {
    for (const int columns : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 17})
    {
      mfem::DenseMatrix A(rows, columns);
      for (int e = 0; e < rows * columns; e++)
      {
        const std::uint64_t r = Next();
        const double mantissa = static_cast<double>(r % 2000001) / 1000000.0 - 1.0;
        A.Data()[e] = (r % 11 == 0) ? 0.0
                      : (r % 13 == 0)
                          ? -0.0
                          : std::ldexp(mantissa, static_cast<int>((r >> 32) % 61) - 30);
      }
      shapes++;
      same_shapes += SameProduct(A);
    }
  }
  CHECK(same_shapes == shapes);
}
