// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwelltotals.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include "utils/constants.hpp"

namespace palace::identv2
{

namespace
{

[[noreturn]] void FieldRecordDefect(const std::string &what)
{
  throw std::logic_error("IDENTIFICATION v2 the Maxwell field records: " + what);
}

// The parts of one field must agree on everything that is not an energy.
void CheckSameField(const ServedRecord &re, const ServedRecord &im, std::size_t k)
{
  const OwnerRecord &a = re.record, &b = im.record;
  if (a.owner != b.owner || a.row != b.row || re.run != im.run || a.by != b.by ||
      a.word != b.word || re.cell_word != im.cell_word ||
      a.pieces_without_d != b.pieces_without_d || re.units.size() != im.units.size())
  {
    FieldRecordDefect(fmt::format("records {} and {} (the two parts of field {}) disagree "
                                  "on owner, run, cause, word, cell word or pieces",
                                  k, k + 1, a.field.field / 2));
  }
}

}  // namespace

double MaxwellWhole(double re, double im)
{
  return electromagnetics::TimeAverageWeight(true) * (re + im);
}

std::vector<ServedRecord> MaxwellFieldRecords(std::span<const ServedRecord> records,
                                              std::size_t fields)
{
  // The parts' count formed in double and tested against the field index's type.
  if (2.0 * static_cast<double>(fields) >
      static_cast<double>(std::numeric_limits<std::int32_t>::max()))
  {
    FieldRecordDefect(
        fmt::format("{} fields: more parts than a field index holds", fields));
  }
  const auto parts = static_cast<std::int32_t>(2 * fields);
  std::vector<ServedRecord> out;
  out.reserve(records.size() / 2);
  for (std::size_t k = 0; k < records.size(); k += 2)
  {
    const ServedRecord &re = records[k];
    const FieldPart &fp = re.record.field;
    if (fp.part != 0 || fp.field < 0 || fp.field >= parts || fp.field % 2 != 0)
    {
      FieldRecordDefect(fmt::format("record {} at part ({}, {}) is not a real part of the "
                                    "run's {} fields",
                                    k, fp.field, fp.part, fields));
    }
    if (k + 1 >= records.size() || records[k + 1].record.field.part != 0 ||
        records[k + 1].record.field.field != fp.field + 1)
    {
      FieldRecordDefect(fmt::format("record {} (the real part of field {}) is not followed "
                                    "by its imaginary part",
                                    k, fp.field / 2));
    }
    const ServedRecord &im = records[k + 1];
    CheckSameField(re, im, k);
    ServedRecord w = re;
    OwnerRecord &o = w.record;
    const OwnerRecord &a = re.record, &b = im.record;
    o.field = {fp.field / 2, kFieldPartWhole};
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      o.served[T] = MaxwellWhole(a.served[T], b.served[T]);
      o.thin[T] = MaxwellWhole(a.thin[T], b.thin[T]);
      for (std::size_t u = 0; u < w.units.size(); u++)
      {
        w.units[u][T] = MaxwellWhole(re.units[u][T], im.units[u][T]);
      }
    }
    o.cell_device = MaxwellWhole(a.cell_device, b.cell_device);
    o.cell_device_d = MaxwellWhole(a.cell_device_d, b.cell_device_d);
    o.cell_bar = MaxwellWhole(a.cell_bar, b.cell_bar);
    o.cell_stored = MaxwellWhole(a.cell_stored, b.cell_stored);
    // Both parts carry the field's own residual and departure (the read's loop residual
    // over both parts, P7M 2.9's energy-weighted form; the groups' complex-modulus spread):
    // phase-free, so the larger is that number (ruling WM-R58 m11).
    o.residual = std::max(a.residual, b.residual);
    o.departure = std::max(a.departure, b.departure);
    out.push_back(std::move(w));
  }
  return out;
}

ServedEnergies MaxwellFieldServing(MPI_Comm comm, const ServedEnergies &served,
                                   std::size_t fields)
{
  ServedEnergies whole;
  std::string error;
  try
  {
    whole.records = MaxwellFieldRecords(served.records, fields);
  }
  catch (const std::exception &e)
  {
    error = e.what();
  }
  StopOnAnyRank(comm, error);
  whole.runs = served.runs;
  whole.covers = served.covers;
  return whole;
}

SurfaceDensity MaxwellFieldDensity(SurfaceDensity part_density)
{
  return [part = std::move(part_density)](std::int32_t e, std::size_t F, int be,
                                          const Point3 &x)
  { return MaxwellWhole(part(e, 2 * F, be, x), part(e, 2 * F + 1, be, x)); };
}

namespace
{

// THE INTEGRAND'S STATE OF ONE ELEMENT AND ITS KEPT REFERENCE SHAPES (the closure of a
// rank's own elements holds one; the integrand of the elements given to a rank another).
// ONE SHAPE EVALUATION A POINT FOR BOTH PARTS: mfem's GridFunction::GetVectorValue of an
// element's vector-valued field is its dofs (GetElementVDofs, GetSubVector,
// InvTransformPrimal), CalcVShape at the transformation's point and MultTranspose; the
// two parts share the element and the point, so the dofs are taken once an element and
// the shapes once a point, and each part's value is the same product of the same
// numbers: bit for bit GetVectorValue's.
struct MaxwellIntegrandState
{
  int element = -1, vdim = 0;
  const mfem::FiniteElement *fe = nullptr;
  mfem::Array<int> vdofs;
  mfem::DofTransformation doftrans;
  mfem::Vector local_re, local_im;
  mfem::DenseMatrix vshape;
  // THE REFERENCE SHAPES OF A RULE POINT, KEPT BY ITS REFERENCE COORDINATES: the cut-cell
  // rules' points are the rule's points on a few red sub-elements, so the same reference
  // points recur element after element. A simplex Nedelec element's CalcVShape(T, shape)
  // is CalcVShape(ip, reference) then Mult(reference, T.InverseJacobian(), shape)
  // (VectorFiniteElement::CalcVShape_ND): the reference shapes of a point are kept the
  // first time (a function of the point alone) and the product is formed as there: the
  // same shapes bit for bit. THE MEMORY LAW: the kept shapes hold at most
  // kReferenceShapesBytes a rank (dof x dim doubles a point: 480 B at order 2 on a
  // tetrahedron) in a table of kReferenceSlots places; a point beyond either is
  // evaluated as before.
  struct Slot
  {
    const mfem::FiniteElement *fe = nullptr;  // null: an empty place
    std::uint64_t x = 0, y = 0, z = 0;
    std::uint32_t index = 0;
  };
  std::vector<Slot> table;
  std::vector<mfem::DenseMatrix> reference;
  std::size_t reference_bytes = 0;
  bool simplex = false;
  // AN AFFINE SIMPLEX: the Jacobian of a first-order simplex transformation is the same
  // at every point (its nodal shapes' reference gradients are the constants -1, 0, 1,
  // formed from exact terms), so its inverse is taken at the element's first point and
  // the transformation is not evaluated again for the kept shapes.
  bool affine = false, inverse_set = false;
  mfem::DenseMatrix inverse;
};
constexpr std::size_t kReferenceShapesBytes = std::size_t{16} << 20;
constexpr std::size_t kReferenceSlots = std::size_t{1} << 16;  // a power of two

// The state's element: its Nedelec element and what follows from it and from T (no
// arithmetic; the two parts' local dofs are the caller's).
void SetIntegrandElement(MaxwellIntegrandState &state, const mfem::FiniteElement *fe,
                         int dim, mfem::ElementTransformation &T)
{
  state.fe = fe;
  state.vdim = std::max(dim, state.fe->GetRangeDim());
  state.vshape.SetSize(state.fe->GetDof(), state.vdim);
  state.simplex = dynamic_cast<const mfem::ND_TetrahedronElement *>(state.fe) != nullptr ||
                  dynamic_cast<const mfem::ND_TriangleElement *>(state.fe) != nullptr;
  state.affine = state.simplex && T.Order() <= 1;
  state.inverse_set = false;
}

// THE INTEGRAND AT T's POINT ON THE STATE'S ELEMENT: ONE body, never inlined, for a rank's
// own elements and for the elements given to it (the levelled form's energies on the
// helping rank): it reads the Nedelec element, T at its point, the two local dof vectors
// and the permittivity, so the same numbers give the same bits on any rank.
[[gnu::noinline]] double MaxwellPointEnergy(MaxwellIntegrandState &state, mfem::Vector &e,
                                            mfem::Vector &d, mfem::ElementTransformation &T,
                                            const mfem::DenseMatrix &eps)
{
  const mfem::IntegrationPoint &ip = T.GetIntPoint();
  const mfem::DenseMatrix *kept = nullptr;
  if (state.simplex)
  {
    if (state.table.empty())
    {
      state.table.resize(kReferenceSlots);
    }
    const std::uint64_t x = std::bit_cast<std::uint64_t>(ip.x),
                        y = std::bit_cast<std::uint64_t>(ip.y),
                        z = std::bit_cast<std::uint64_t>(ip.z);
    std::uint64_t h = (x * 0x9E3779B97F4A7C15ull) ^ (y * 0xC2B2AE3D27D4EB4Full) ^
                      (z * 0x165667B19E3779F9ull) ^ std::bit_cast<std::uint64_t>(state.fe);
    h ^= h >> 29;
    for (std::size_t at = h & (kReferenceSlots - 1);; at = (at + 1) & (kReferenceSlots - 1))
    {
      MaxwellIntegrandState::Slot &slot = state.table[at];
      if (slot.fe == state.fe && slot.x == x && slot.y == y && slot.z == z)
      {
        kept = &state.reference[slot.index];
        break;
      }
      if (slot.fe == nullptr)
      {
        const std::size_t bytes =
            sizeof(double) *
            static_cast<std::size_t>(state.fe->GetDof() * state.fe->GetDim());
        if (state.reference_bytes + bytes <= kReferenceShapesBytes &&
            2 * (state.reference.size() + 1) <= kReferenceSlots)
        {
          slot = {state.fe, x, y, z, static_cast<std::uint32_t>(state.reference.size())};
          state.reference.emplace_back(state.fe->GetDof(), state.fe->GetDim());
          state.fe->CalcVShape(ip, state.reference.back());
          state.reference_bytes += bytes;
          kept = &state.reference.back();
        }
        break;
      }
    }
  }
  if (kept != nullptr && state.affine)
  {
    if (!state.inverse_set)
    {
      state.inverse = T.InverseJacobian();
      state.inverse_set = true;
    }
    mfem::Mult(*kept, state.inverse, state.vshape);
  }
  else if (kept != nullptr)
  {
    mfem::Mult(*kept, T.InverseJacobian(), state.vshape);
  }
  else
  {
    state.fe->CalcVShape(T, state.vshape);
  }
  e.SetSize(state.vdim);
  state.vshape.MultTranspose(state.local_re, e);
  eps.Mult(e, d);
  const double re = e * d;
  state.vshape.MultTranspose(state.local_im, e);
  eps.Mult(e, d);
  return MaxwellWhole(re, e * d);
}

}  // namespace

cutcell::CellIntegrand MaxwellCellIntegrand(const mfem::ParGridFunction &E_re,
                                            const mfem::ParGridFunction &E_im)
{
  const mfem::ParFiniteElementSpace *fespace = E_re.ParFESpace();
  const int dim = fespace->GetParMesh()->SpaceDimension();
  if (E_im.ParFESpace() != fespace ||
      fespace->FEColl()->GetRangeType(dim) != mfem::FiniteElement::VECTOR)
  {
    throw std::invalid_argument("MaxwellCellIntegrand: the two parts on one space of a "
                                "vector-valued (Nedelec) collection");
  }
  return [&E_re, &E_im, fespace, dim, state = MaxwellIntegrandState(),
          e = mfem::Vector(dim), d = mfem::Vector(dim)](
             mfem::ElementTransformation &T, const mfem::DenseMatrix &eps) mutable
  {
    if (T.ElementType != mfem::ElementTransformation::ELEMENT)
    {
      E_re.GetVectorValue(T, T.GetIntPoint(), e);
      eps.Mult(e, d);
      const double re = e * d;
      E_im.GetVectorValue(T, T.GetIntPoint(), e);
      eps.Mult(e, d);
      return MaxwellWhole(re, e * d);
    }
    if (T.ElementNo != state.element)
    {
      state.element = T.ElementNo;
      fespace->GetElementVDofs(state.element, state.vdofs, state.doftrans);
      E_re.GetSubVector(state.vdofs, state.local_re);
      state.doftrans.InvTransformPrimal(state.local_re);
      E_im.GetSubVector(state.vdofs, state.local_im);
      state.doftrans.InvTransformPrimal(state.local_im);
      SetIntegrandElement(state, fespace->GetFE(state.element), dim, T);
    }
    return MaxwellPointEnergy(state, e, d, T, eps);
  };
}

cutcell::GivenIntegrand MaxwellGivenIntegrand(const mfem::ParGridFunction &E_re,
                                              const mfem::ParGridFunction &E_im)
{
  const mfem::ParFiniteElementSpace *fespace = E_re.ParFESpace();
  const int dim = fespace->GetParMesh()->SpaceDimension();
  if (E_im.ParFESpace() != fespace ||
      fespace->FEColl()->GetRangeType(dim) != mfem::FiniteElement::VECTOR)
  {
    throw std::invalid_argument("MaxwellGivenIntegrand: the two parts on one space of a "
                                "vector-valued (Nedelec) collection");
  }
  cutcell::GivenIntegrand out;
  // Whether this rank's elements may travel: each is the collection's one element of its
  // geometry (a space of one order: what a helping rank finds in its own collection).
  out.travels = [fespace]()
  {
    const mfem::ParMesh &mesh = *fespace->GetParMesh();
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      if (fespace->GetFE(e) !=
          fespace->FEColl()->FiniteElementForGeometry(mesh.GetElementBaseGeometry(e)))
      {
        return false;
      }
    }
    return true;
  };
  // The element's two parts' local dofs as MaxwellCellIntegrand's state holds them (the
  // same calls on the same vectors: the same doubles), real then imaginary.
  out.pack = [&E_re, &E_im, fespace, vdofs = mfem::Array<int>(),
              doftrans = mfem::DofTransformation(),
              local = mfem::Vector()](int element, std::vector<double> &data) mutable
  {
    fespace->GetElementVDofs(element, vdofs, doftrans);
    for (const mfem::ParGridFunction *part : {&E_re, &E_im})
    {
      part->GetSubVector(vdofs, local);
      doftrans.InvTransformPrimal(local);
      data.insert(data.end(), local.GetData(), local.GetData() + local.Size());
    }
  };
  // The integrand of ONE element held by its packed dofs: the Nedelec element is this
  // rank's collection's of T's geometry (taken at the element's first point); the point's
  // body is MaxwellCellIntegrand's own.
  struct Given
  {
    MaxwellIntegrandState state;
    mfem::Vector e, d;
    bool set = false;
    cutcell::CellIntegrand q;
  };
  auto held = std::make_shared<Given>();
  held->e.SetSize(dim), held->d.SetSize(dim);
  held->q = [fespace, dim, g = held.get()](mfem::ElementTransformation &T,
                                           const mfem::DenseMatrix &eps)
  {
    if (!g->set)
    {
      const mfem::FiniteElement *fe =
          fespace->FEColl()->FiniteElementForGeometry(T.GetGeometryType());
      if (fe == nullptr || T.ElementType != mfem::ElementTransformation::ELEMENT ||
          fe->GetDof() != g->state.local_re.Size())
      {
        throw std::logic_error("MaxwellGivenIntegrand: a given element's dofs are not its "
                               "Nedelec element's");
      }
      SetIntegrandElement(g->state, fe, dim, T);
      g->set = true;
    }
    return MaxwellPointEnergy(g->state, g->e, g->d, T, eps);
  };
  out.given = [held](std::span<const double> data) -> const cutcell::CellIntegrand &
  {
    if (data.size() % 2 != 0)
    {
      throw std::logic_error("MaxwellGivenIntegrand: a given element's dofs are not two "
                             "parts'");
    }
    const int n = static_cast<int>(data.size() / 2);
    held->state.local_re.SetSize(n), held->state.local_im.SetSize(n);
    std::copy_n(data.data(), n, held->state.local_re.GetData());
    std::copy_n(data.data() + n, n, held->state.local_im.GetData());
    held->set = false;
    return held->q;
  };
  return out;
}

}  // namespace palace::identv2
