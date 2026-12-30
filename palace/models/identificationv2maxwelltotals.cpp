// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwelltotals.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <utility>
#include <fmt/format.h>
#include <mfem.hpp>
#include "utils/constants.hpp"

namespace palace::identv2
{

namespace
{

// The Maxwell cells' integrand keeps at most this many bytes of reference shapes a process
// (one table: the integrands of a group of fields share it, MaxwellCellShapes): every
// distinct rule point of an Order-2 run fits (about 24,600 points of 480 B of shapes each
// on a tetrahedron); a higher order keeps what fits and evaluates the rest as before.
constexpr std::size_t kMaxwellShapeBytes = std::size_t{16} << 20;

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

std::shared_ptr<cutcell::ReferenceValueTable> MaxwellCellShapes()
{
  return std::make_shared<cutcell::ReferenceValueTable>(
      cutcell::ReferenceValueTable::VectorShapes(kMaxwellShapeBytes));
}

cutcell::CellIntegrand MaxwellCellIntegrand(const mfem::ParGridFunction &E_re,
                                            const mfem::ParGridFunction &E_im)
{
  return MaxwellCellIntegrand(E_re, E_im, MaxwellCellShapes());
}

cutcell::CellIntegrand
MaxwellCellIntegrand(const mfem::ParGridFunction &E_re, const mfem::ParGridFunction &E_im,
                     std::shared_ptr<cutcell::ReferenceValueTable> shapes)
{
  const mfem::ParFiniteElementSpace *fespace = E_re.ParFESpace();
  const int dim = fespace->GetParMesh()->SpaceDimension();
  if (E_im.ParFESpace() != fespace ||
      fespace->FEColl()->GetRangeType(dim) != mfem::FiniteElement::VECTOR || !shapes)
  {
    throw std::invalid_argument("MaxwellCellIntegrand: the two parts on one space of a "
                                "vector-valued (Nedelec) collection, and a shapes table");
  }
  // ONE SHAPE EVALUATION A POINT FOR BOTH PARTS: GridFunction::GetVectorValue of an own
  // element's vector-valued field is its dofs (GetElementVDofs, GetSubVector,
  // InvTransformPrimal), CalcVShape at the transformation's point and MultTranspose; the
  // two parts share the element and the point, so the dofs are taken once an element (at
  // its first point: the fields do not change while the integrand is used) and the shapes
  // once a point, and each part's value is the same product of the same numbers:
  // GetVectorValue's, bit for bit. Another transformation (not an own element) is
  // evaluated by GetVectorValue itself.
  struct Element
  {
    int number = -1, vdim = 0;
    const mfem::FiniteElement *fe = nullptr;
    mfem::Array<int> vdofs;
    mfem::DofTransformation doftrans;
    mfem::Vector re, im;
    mfem::DenseMatrix vshape;
    bool kept_shapes = false, one_jacobian = false, inverse_set = false;
    mfem::DenseMatrix inverse;
  };
  // THE REFERENCE SHAPES OF A RULE POINT KEPT (cutcell::ReferenceValueTable, a table of
  // vector shapes): a simplex Nedelec element's CalcVShape(T, shape) is CalcVShape(ip,
  // reference) then Mult(reference, T.InverseJacobian(), shape)
  // (VectorFiniteElement::CalcVShape_ND), and the cut rules' points recur element after
  // element: the kept reference shapes are the bits of that evaluation, and the product is
  // formed as there.
  return [&E_re, &E_im, fespace, dim, at = Element(), shapes = std::move(shapes),
          e = mfem::Vector(dim), d = mfem::Vector(dim)](
             mfem::ElementTransformation &T, const mfem::DenseMatrix &eps) mutable
  {
    if (T.ElementType != mfem::ElementTransformation::ELEMENT ||
        T.ElementNo >= fespace->GetNE())
    {
      E_re.GetVectorValue(T, T.GetIntPoint(), e);
      eps.Mult(e, d);
      const double re = e * d;
      E_im.GetVectorValue(T, T.GetIntPoint(), e);
      eps.Mult(e, d);
      return MaxwellWhole(re, e * d);
    }
    if (T.ElementNo != at.number)
    {
      at.number = T.ElementNo;
      fespace->GetElementVDofs(at.number, at.vdofs, at.doftrans);
      at.fe = fespace->GetFE(at.number);
      E_re.GetSubVector(at.vdofs, at.re);
      at.doftrans.InvTransformPrimal(at.re);
      E_im.GetSubVector(at.vdofs, at.im);
      at.doftrans.InvTransformPrimal(at.im);
      at.vdim = std::max(dim, at.fe->GetRangeDim());
      at.vshape.SetSize(at.fe->GetDof(), at.vdim);
      at.kept_shapes = typeid(*at.fe) == typeid(mfem::ND_TetrahedronElement) ||
                       typeid(*at.fe) == typeid(mfem::ND_TriangleElement);
      at.one_jacobian = cutcell::HasPointIndependentJacobian(T);
      at.inverse_set = false;
    }
    if (at.kept_shapes && at.one_jacobian)
    {
      // One Jacobian at every point: its inverse is the element's first point's (the
      // same nonzero numbers; a zero's sign reaches no energy: every sum of them starts
      // at +0).
      if (!at.inverse_set)
      {
        at.inverse = T.InverseJacobian();
        at.inverse_set = true;
      }
      mfem::Mult(shapes->VectorShape(*at.fe, T.GetIntPoint()), at.inverse, at.vshape);
    }
    else if (at.kept_shapes)
    {
      mfem::Mult(shapes->VectorShape(*at.fe, T.GetIntPoint()), T.InverseJacobian(),
                 at.vshape);
    }
    else
    {
      at.fe->CalcVShape(T, at.vshape);
    }
    e.SetSize(at.vdim);
    at.vshape.MultTranspose(at.re, e);
    eps.Mult(e, d);
    const double re = e * d;
    at.vshape.MultTranspose(at.im, e);
    eps.Mult(e, d);
    return MaxwellWhole(re, e * d);
  };
}

}  // namespace palace::identv2
