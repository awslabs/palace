// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The unit cases' held forms of the cut-cell rules and of the device cells' energies (no
// run holds them: a run streams its rules a block of elements at a time). Each is made of
// the product's own pieces: the rules' build loop with a sink that keeps every element
// (internal::BuildPartitionCellRulesInto), the per-element energies' body
// (internal::AddElementEnergies) and its compensated sums, so that the held rules and
// their energies are, bit for bit, what the build and the energies form when nothing is
// dropped; the streamed forms are compared with them.

#ifndef PALACE_TEST_UNIT_CUT_CELL_RULE_TESTING_HPP
#define PALACE_TEST_UNIT_CUT_CELL_RULE_TESTING_HPP

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "models/cutcellrule.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "utils/communication.hpp"

namespace palace::cutcell::testing
{

// The potential's integrand on a table of gradients of its own (kCellIntegrandTableBytes).
inline CellIntegrand PotentialDensity(const mfem::ParGridFunction &phi)
{
  return cutcell::PotentialDensity(
      phi, std::make_shared<ReferenceValueTable>(
               ReferenceValueTable::Gradients(kCellIntegrandTableBytes)));
}

// THE HELD RULES OF ONE PARTITION (no run holds them): the build's every element in
// element order, what the build was given (the mesh, the counts of the wanted slots and
// of the segments, the revolution measure, the radius and the tie tolerance) and its work.
struct HeldPartitionCellRules
{
  using Element = PartitionCellRules::Element;
  const mfem::ParMesh *mesh = nullptr;
  std::size_t slots = 0, segments = 0;
  bool axisymmetric = false;
  double radius = 0.0, tie_tolerance = 0.0;
  std::vector<Element> elements;
  PartitionWork work;
};

// THE HELD RULES: the build's every element kept, in element order (its work the build's).
inline HeldPartitionCellRules
BuildPartitionCellRules(const mfem::ParFiniteElementSpace &fespace,
                        const std::vector<Segment> &segments, double radius,
                        double tie_tolerance, const std::vector<int> &slots,
                        bool axisymmetric = false, std::array<double, 3> whole_scale = {})
{
  HeldPartitionCellRules rules;
  const internal::ElementSink keep = [&rules](PartitionCellRules::Element &&element)
  { rules.elements.push_back(std::move(element)); };
  rules.work = internal::BuildPartitionCellRulesInto(
      fespace, segments, radius, tie_tolerance, slots, axisymmetric, whole_scale, keep);
  rules.mesh = fespace.GetParMesh(), rules.slots = slots.size();
  rules.segments = segments.size(), rules.axisymmetric = axisymmetric;
  rules.radius = radius, rules.tie_tolerance = tie_tolerance;
  return rules;
}

// THE HELD RULES' ENERGIES: 1/2 INTEGRAL over each wanted slot's cell of q ([slot][level]),
// the elements' energies added in element order, summed over the processes (collective).
inline std::vector<std::array<double, 2>>
ApplyPartitionCellRules(const HeldPartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                        const Permittivity &epsilon)
{
  auto &mesh = *fespace.GetParMesh();
  if (rules.mesh != &mesh)
  {
    throw std::invalid_argument("the held rules' apply: a space on another mesh");
  }
  const int dim = mesh.SpaceDimension();
  std::vector<std::array<internal::CompensatedSum, 2>> totals(rules.slots);
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix eps(dim);
  mfem::Vector x(dim);
  for (const auto &element : rules.elements)
  {
    internal::AddElementEnergies(element, mesh, rules.axisymmetric, q, epsilon, T, eps, x,
                                 totals.data(), nullptr);
  }
  std::vector<std::array<double, 2>> energies(rules.slots);
  for (std::size_t k = 0; k < rules.slots; k++)
  {
    energies[k] = {totals[k][0].Value(), totals[k][1].Value()};
  }
  Mpi::GlobalSum(static_cast<int>(2 * rules.slots), energies.data()->data(),
                 mesh.GetComm());
  return energies;
}

// The held rules built and applied once.
inline std::vector<std::array<double, 2>>
PartitionCellEnergies(const mfem::ParFiniteElementSpace &fespace, const CellIntegrand &q,
                      const Permittivity &epsilon, const std::vector<Segment> &segments,
                      double radius, double tie_tolerance, const std::vector<int> &slots,
                      bool axisymmetric = false)
{
  // Qualified: the names are the product's too where it holds them (no lookup by argument).
  const auto rules = testing::BuildPartitionCellRules(fespace, segments, radius,
                                                      tie_tolerance, slots, axisymmetric);
  return testing::ApplyPartitionCellRules(rules, fespace, q, epsilon);
}

// THE CELLS' ENERGIES CELL BY CELL (the per-cell reference of the partition's build): per
// local element and cell (in the cells' order) BuildElementRules of that cell alone at the
// potential's rule order (plus the revolution measure's in an axisymmetric run), the built
// cells' rules the element's slots in that order, and their energies added by the
// per-element body: 1/2 INTEGRAL over each cell of eps |grad phi|^2 ([cell][level]),
// summed over the processes (collective).
inline std::vector<std::array<double, 2>>
CellEnergies(const mfem::ParGridFunction &phi, const Permittivity &epsilon,
             const std::vector<CellIndicator> &cells, bool axisymmetric = false)
{
  const auto &fespace = *phi.ParFESpace();
  auto &mesh = *fespace.GetParMesh();
  MFEM_VERIFY(!axisymmetric || (mesh.Dimension() == 2 && mesh.SpaceDimension() == 2),
              "The cut cell's axisymmetric (r, z) measure needs a two-dimensional mesh!");
  const int dim = mesh.SpaceDimension();
  std::vector<std::array<internal::CompensatedSum, 2>> totals(cells.size());
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix eps(dim);
  mfem::Vector x(dim);
  const CellIntegrand q = testing::PotentialDensity(phi);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    const int order = fespace.GetFE(e)->GetOrder();
    PartitionCellRules::Element element{e, {}, order, {}};
    for (std::size_t k = 0; k < cells.size(); k++)
    {
      mesh.GetElementTransformation(e, &T);
      ElementRules rules;
      const int rule_order = FieldRuleOrder(order, T) + (axisymmetric ? T.Order() : 0);
      if (BuildElementRules(T, cells[k], rule_order, rules))
      {
        element.slots.emplace_back(k, rules);
      }
    }
    internal::AddElementEnergies(element, mesh, axisymmetric, q, epsilon, T, eps, x,
                                 totals.data(), nullptr);
  }
  std::vector<std::array<double, 2>> energies(cells.size());
  for (std::size_t k = 0; k < cells.size(); k++)
  {
    energies[k] = {totals[k][0].Value(), totals[k][1].Value()};
  }
  Mpi::GlobalSum(static_cast<int>(2 * cells.size()), energies.data()->data(),
                 mesh.GetComm());
  return energies;
}

}  // namespace palace::cutcell::testing

namespace palace::identv2::testing
{

// THE DEVICE CELLS' HELD RULES of part f: the held build of its cells (no stage line).
inline cutcell::testing::HeldPartitionCellRules
DeviceCellRules(const mfem::ParFiniteElementSpace &fespace, const DeviceCells &cells,
                std::size_t, bool axisymmetric = false)
{
  return cutcell::testing::BuildPartitionCellRules(fespace, cells.segments, cells.radius,
                                                   cells.tie_tolerance, cells.slots,
                                                   axisymmetric, cells.scale);
}

// THE DEVICE CELLS' ENERGIES OF PART f ON HELD RULES: on the root per record k of the slots
// cell_device = to_joule SUM over k's slots of level 3, cell_bar = to_joule |SUM level 3 -
// SUM level 2|, cell_device_d = cell_device where its cell word is D-READ, else 0, and
// cell_device_evaluated = true (the serving's records' arithmetic; no refusal checked).
inline void DeviceCellEnergies(const cutcell::testing::HeldPartitionCellRules &rules,
                               const mfem::ParFiniteElementSpace &fespace,
                               const cutcell::CellIntegrand &q,
                               const cutcell::Permittivity &epsilon,
                               const std::vector<std::int64_t> &record, double to_joule,
                               std::size_t, std::vector<ServedRecord> &records)
{
  const auto e = cutcell::testing::ApplyPartitionCellRules(rules, fespace, q, epsilon);
  if (!Mpi::Root(fespace.GetComm()))
  {
    return;
  }
  std::map<std::int64_t, std::array<double, 2>> sum;  // per record its levels 2 and 3
  for (std::size_t i = 0; i < record.size(); i++)
  {
    auto &s = sum[record[i]];
    s[0] += e[i][0], s[1] += e[i][1];
  }
  for (const auto &[k, s] : sum)
  {
    ServedRecord &r = records[static_cast<std::size_t>(k)];
    r.record.cell_device = to_joule * s[1];
    r.record.cell_bar = to_joule * std::abs(s[1] - s[0]);
    r.record.cell_device_d = (r.cell_word == kCellReadWord) ? r.record.cell_device : 0.0;
    r.cell_device_evaluated = true;
  }
}

// The same on the held rules of part f's cells, built for it.
inline void DeviceCellEnergies(const mfem::ParFiniteElementSpace &fespace,
                               const cutcell::CellIntegrand &q,
                               const cutcell::Permittivity &epsilon,
                               const DeviceCells &cells, double to_joule, std::size_t f,
                               std::vector<ServedRecord> &records,
                               bool axisymmetric = false)
{
  testing::DeviceCellEnergies(testing::DeviceCellRules(fespace, cells, f, axisymmetric),
                              fespace, q, epsilon, cells.record, to_joule, f, records);
}

}  // namespace palace::identv2::testing

#endif  // PALACE_TEST_UNIT_CUT_CELL_RULE_TESTING_HPP
