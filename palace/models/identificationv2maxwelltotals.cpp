// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwelltotals.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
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
  return [&E_re, &E_im, e = mfem::Vector(dim), d = mfem::Vector(dim)](
             mfem::ElementTransformation &T, const mfem::DenseMatrix &eps) mutable
  {
    E_re.GetVectorValue(T, T.GetIntPoint(), e);
    eps.Mult(e, d);
    const double re = e * d;
    E_im.GetVectorValue(T, T.GetIntPoint(), e);
    eps.Mult(e, d);
    return MaxwellWhole(re, e * d);
  };
}

}  // namespace palace::identv2
