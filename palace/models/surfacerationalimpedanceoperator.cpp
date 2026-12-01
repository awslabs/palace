// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "surfacerationalimpedanceoperator.hpp"

#include <cmath>
#include <complex>
#include <numbers>
#include "models/boundaryattributes.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/precision.hpp"
#include "utils/prettyprint.hpp"

namespace palace
{

namespace
{

// Horner evaluation of a polynomial with real coefficients stored highest-degree-first,
// i.e. coeffs = {c_n, ..., c_1, c_0} represents c_n s^n + ... + c_1 s + c_0.
std::complex<real_t> EvalPoly(const std::vector<real_t> &coeffs, std::complex<real_t> s)
{
  std::complex<real_t> val = 0.0;
  for (real_t c : coeffs)
  {
    val = val * s + c;
  }
  return val;
}

// Effective polynomial degree (ignoring leading zero coefficients). Returns -1 if all zero.
int EffectiveDegree(const std::vector<real_t> &coeffs)
{
  const int n = static_cast<int>(coeffs.size());
  for (int i = 0; i < n; i++)
  {
    if (coeffs[i] != 0.0)
    {
      return (n - 1) - i;
    }
  }
  return -1;
}

// Polynomial long division a = q·b + r with deg(r) < deg(b), real coefficients stored
// highest-degree-first. An empty vector is the zero polynomial.
void PolyDivMod(std::vector<real_t> a, std::vector<real_t> b, std::vector<real_t> &q,
                std::vector<real_t> &r)
{
  // Strip leading zero coefficients of the divisor.
  std::size_t lead = 0;
  while (lead < b.size() && b[lead] == 0.0)
  {
    lead++;
  }
  b.erase(b.begin(), b.begin() + lead);
  MFEM_VERIFY(!b.empty(), "Polynomial long division requires a nonzero divisor!");
  const std::size_t db = b.size() - 1;
  if (a.size() <= db)
  {
    q.clear();
    r = std::move(a);
    return;
  }
  q.assign(a.size() - db, 0.0);
  for (std::size_t i = 0; i + db < a.size(); i++)
  {
    const real_t c = a[i] / b[0];
    q[i] = c;
    for (std::size_t j = 0; j <= db; j++)
    {
      a[i + j] -= c * b[j];
    }
  }
  r.assign(a.end() - db, a.end());
}

}  // namespace

SurfaceRationalImpedanceOperator::SurfaceRationalImpedanceOperator(
    const std::vector<config::RationalImpedanceData> &impedance,
    const std::unordered_set<int> &split_attributes, ProblemType problem_type,
    const Units &units, const MaterialOperator &mat_op, const mfem::ParMesh &mesh)
  : mat_op(mat_op), freq_scale(units.GetScaleFactor<Units::ValueType::FREQUENCY>())
{
  SetUpBoundaryProperties(impedance, split_attributes, problem_type, mesh);
  PrintBoundaryInfo(units, mesh);
}

SurfaceRationalImpedanceOperator::SurfaceRationalImpedanceOperator(
    const IoData &iodata, const MaterialOperator &mat_op, const mfem::ParMesh &mesh)
  : SurfaceRationalImpedanceOperator(iodata.boundaries.rational_impedance,
                                     iodata.boundaries.split_impedance_attributes,
                                     iodata.problem.type, iodata.units, mat_op, mesh)
{
}

void SurfaceRationalImpedanceOperator::SetUpBoundaryProperties(
    const std::vector<config::RationalImpedanceData> &impedance,
    const std::unordered_set<int> &split_attributes, ProblemType problem_type,
    const mfem::ParMesh &mesh)
{
  // Check that rational impedance boundary attributes have been specified correctly.
  MeshBoundaryAttributes mesh_attrs(mesh);
  if (!impedance.empty())
  {
    CheckBoundaryAttributes(mesh_attrs, impedance, "rational impedance");
  }

  // A rational surface impedance contributes only to the frequency-dependent system matrix
  // A2(ω) in 3D simulations; it has no time-domain (transient) or static realization here.
  // In boundary mode (and the wave port 2D eigenproblem) the operating frequency is fixed,
  // so Zs(iω) is simply evaluated there.
  MFEM_VERIFY(impedance.empty() || problem_type == ProblemType::DRIVEN ||
                  problem_type == ProblemType::EIGENMODE ||
                  problem_type == ProblemType::BOUNDARYMODE,
              "Rational impedance boundaries are only available for frequency-domain "
              "simulation types!");

  boundaries.reserve(impedance.size());
  for (const auto &data : impedance)
  {
    MFEM_VERIFY(!data.num.empty() && !data.den.empty(),
                "Rational impedance boundary requires nonempty \"Numerator\" and "
                "\"Denominator\" coefficient lists!");
    auto &bdr = boundaries.emplace_back();
    bdr.num.assign(data.num.begin(), data.num.end());
    bdr.den.assign(data.den.begin(), data.den.end());
    // Long division of the Robin coefficient g(s) = s·D(s)/N(s) = P(s) + R(s)/N(s): the
    // polynomial part P is exactly representable in a polynomial eigenvalue pencil, while
    // the strictly proper remainder R/N carries the poles of g (the zeros of Zs). This is
    // the exact split of the term of SurfaceTerms, for circuit synthesis and the seed of
    // the nonlinear eigensolver.
    std::vector<real_t> sD = bdr.den;
    sD.push_back(0.0);  // s·D(s)
    PolyDivMod(std::move(sD), bdr.num, bdr.robin_quotient, bdr.robin_remainder);
    // Passivity necessary condition at infinity: a positive-real (passive) impedance has
    // numerator and denominator degrees differing by at most one.
    const int dN = EffectiveDegree(bdr.num);
    const int dD = EffectiveDegree(bdr.den);
    if (dN >= 0 && dD >= 0 && std::abs(dN - dD) > 1)
    {
      Mpi::Warning("Rational impedance boundary (attribute {:d}) has numerator/denominator "
                   "degree difference |{:d} - {:d}| > 1; Zs cannot be a passive "
                   "(positive-real) impedance!\n",
                   data.attributes.empty() ? -1 : data.attributes.front(), dN, dD);
    }
    bdr.attr_list.Reserve(static_cast<int>(data.attributes.size()));
    for (auto attr : data.attributes)
    {
      if (!mesh_attrs.Contains(attr))
      {
        continue;  // Can just ignore if wrong
      }
      bdr.attr_list.Append(attr);
      // Twice the impedance on each face where it is split between the two faces of a
      // crack (legacy mesh cracking).
      bdr.attr_scaling[attr] = split_attributes.contains(attr) ? 2.0 : 1.0;
    }
  }
}

void SurfaceRationalImpedanceOperator::PrintBoundaryInfo(const Units &units,
                                                         const mfem::ParMesh &mesh)
{
  if (boundaries.empty())
  {
    return;
  }
  Mpi::Print("\nConfiguring Robin rational impedance BC at attributes:\n");
  for (const auto &bdr : boundaries)
  {
    for (auto attr : bdr.attr_list)
    {
      Mpi::Print(" {:d}: Zs(iω) = N(iω)/D(iω), N deg = {:d}, D deg = {:d}, n = ({:+.1f})\n",
                 attr, EffectiveDegree(bdr.num), EffectiveDegree(bdr.den),
                 fmt::join(mesh::GetSurfaceNormal(mesh, attr), ","));
    }
  }
}

mfem::Array<int> SurfaceRationalImpedanceOperator::GetAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &bdr : boundaries)
  {
    attr_list.Append(bdr.attr_list);
  }
  return attr_list;
}

void SurfaceRationalImpedanceOperator::AddUnitBdrCoefficients(
    int idx, MaterialPropertyCoefficient &fb, real_t coeff) const
{
  const auto &bdr = boundaries[idx];
  for (auto attr : bdr.attr_list)
  {
    fb.AddMaterialProperty(mat_op.GetCeedBdrAttributes(attr),
                           coeff / bdr.attr_scaling.at(attr));
  }
}

std::complex<real_t>
SurfaceRationalImpedanceOperator::EvalRobinCoefficient(int idx,
                                                       std::complex<real_t> s) const
{
  const auto &bdr = boundaries[idx];
  const std::complex<real_t> N = EvalPoly(bdr.num, s);
  MFEM_VERIFY(std::abs(N) > 0.0,
              "Rational impedance boundary has a transmission zero (Zs = 0) at the "
              "evaluation frequency; the admittance iω/Zs is singular!");
  // s times the surface admittance Ys = 1/Zs = D/N (finite since N != 0). Working with the
  // admittance directly avoids forming Zs = N/D, which is infinite at an impedance pole (D
  // = 0) even though the Robin coefficient s·Ys is well-defined (and zero) there.
  return s * (EvalPoly(bdr.den, s) / N);
}

double SurfaceRationalImpedanceOperator::GetStaticRobinCoefficient(int idx) const
{
  // With the lowest nonzero coefficients N(s) ~ n s^zn and D(s) ~ d s^zd as s → 0, the
  // Robin coefficient is g(s) = s·D/N ~ (d/n) s^(1 + zd - zn), also when N and D have a
  // common factor s.
  const auto &bdr = boundaries[idx];
  auto LowestOrder = [](const auto &p)
  {
    std::size_t z = 0;
    while (z < p.size() && p[p.size() - 1 - z] == 0.0)
    {
      z++;
    }
    MFEM_VERIFY(z < p.size(), "Rational impedance boundary has a zero polynomial!");
    return z;
  };
  const std::size_t zn = LowestOrder(bdr.num), zd = LowestOrder(bdr.den);
  MFEM_VERIFY(zn <= zd + 1, "Rational impedance boundary has a transmission zero of order "
                                << zn - zd << " at s = 0, where iω/Zs is singular!");
  return (zn == zd + 1)
             ? bdr.den[bdr.den.size() - 1 - zd] / bdr.num[bdr.num.size() - 1 - zn]
             : 0.0;
}

bool SurfaceRationalImpedanceOperator::CheckPassivity(int idx, double omega)
{
  // Passivity necessary condition on the imaginary axis: Re{Zs} >= 0 <=> Re{Ys} >= 0, with
  // the surface admittance Ys = 1/Zs = D/N. Warn once per boundary (relative tolerance
  // avoids false alarms on lossless reactive terminations).
  auto &bdr = boundaries[idx];
  if (bdr.warned_passivity)
  {
    return false;
  }
  const std::complex<real_t> s(0.0, omega);  // s = iω (nondimensional)
  const std::complex<real_t> Y = EvalPoly(bdr.den, s) / EvalPoly(bdr.num, s);
  if (Y.real() < -1.0e-9 * std::abs(Y))
  {
    const real_t f_ghz = omega * freq_scale / (2.0 * std::numbers::pi);
    Mpi::Warning("Rational impedance boundary (attribute {:d}) is not passive at "
                 "f = {:.4f} GHz: Re(Zs) = {:.3e} < 0!\n",
                 bdr.attr_list.Size() ? bdr.attr_list[0] : -1, f_ghz,
                 (real_t{1} / Y).real());
    bdr.warned_passivity = true;
    return true;
  }
  return false;
}

std::complex<real_t>
SurfaceRationalImpedanceOperator::EvalRobinRemainder(int idx, std::complex<real_t> s) const
{
  const auto &bdr = boundaries[idx];
  const std::complex<real_t> N = EvalPoly(bdr.num, s);
  MFEM_VERIFY(std::abs(N) > 0.0,
              "Rational impedance boundary has a transmission zero (Zs = 0) at the "
              "evaluation frequency; the admittance iω/Zs is singular!");
  return EvalPoly(bdr.robin_remainder, s) / N;
}

int SurfaceRationalImpedanceOperator::GetRobinQuotientDegree(int idx) const
{
  return EffectiveDegree(boundaries[idx].robin_quotient);
}

}  // namespace palace
