// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_TOTALS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_TOTALS_HPP

#include <cstddef>
#include <span>
#include <vector>
#include <mpi.h>
#include "models/cutcellrule.hpp"
#include "models/identificationv2servingcells.hpp"
#include "models/identificationv2servingenergies.hpp"

namespace mfem
{
class ParGridFunction;
}  // namespace mfem

namespace palace::identv2
{

//
// THE WHOLE FIELD OF A MAXWELL RUN ON THE CELL SIDE (lane idv2-wire-mx, commit MX4;
// contract 3.4, 3.5; rulings WM-R2 QM1 (A), QM6 (B), WM-R7 Q3 (A)): a Maxwell run serves
// its fields' parts f = 2 F + p (p = 0 the real part, 1 the imaginary part, both in the
// peak form); from the served records on, each field F is ONE WHOLE FIELD (FieldPart {F,
// kFieldPartWhole}): its records, its class table, its sample densities and its cell
// integrand combine the two parts with the time-average weight, so that the serving's own
// ledgers, device cells and totals (CellClassTableOf, ServingCellLedgers,
// DeviceCellEnergies, V2TotalsOf, ConsistentTotalOf, CheckServingLedgers) run on the whole
// field unchanged: one cell loop a field; no ledger of a part. Not part of Palace's
// interface.
//

// THE TIME-AVERAGE WEIGHT, the one place it is applied: a whole field's value from its two
// parts' peak-form values, kappa (re + im) with kappa = electromagnetics::TimeAverageWeight
// (true) (1/2: Palace's complex peak phasor, as its raw energies).
double MaxwellWhole(double re, double im);

// THE FIELD RECORDS (QM1 (A), ONE function; contract 3.5's table): the root's records of a
// Maxwell run (canonical order, GatherServedRecords; each at {2 F + p, 0}, F < fields) as
// one record a whole field at {F, kFieldPartWhole}, in the order of the real parts'
// records: served, thin and units per Type, cell_device, cell_device_d, cell_bar and
// cell_stored by MaxwellWhole of the two parts' (cell_bar: a bound of the whole's level
// difference); owner, row, run, cause, word, cell word and pieces_without_d the field's
// (the two parts' must agree); residual and departure the larger part's, the parts carrying
// the field's own phase-free numbers (information, P7-R7; WM-R58 m11). Each real part's
// record is followed by its imaginary part's (the canonical
// order: one owner's or run's parts in field order). std::logic_error: a record outside
// the fields' parts or of a part other than 0, a real part without its imaginary part next,
// two parts that disagree, more fields than a record's field index holds.
std::vector<ServedRecord> MaxwellFieldRecords(std::span<const ServedRecord> records,
                                              std::size_t fields);

// THE WHOLE FIELDS' SERVING (for CellClassTableOf(handover, stations, plan, it, fields)
// and the device cells): `served` (ServeEnergies' result of a Maxwell run of `fields`
// fields: the root's records, empty elsewhere) with its records replaced by
// MaxwellFieldRecords; its runs and covers (once a mesh) kept. Collective: a defect on the
// root is told on every rank (std::runtime_error, StopOnAnyRank) before any later
// collective.
ServedEnergies MaxwellFieldServing(MPI_Comm comm, const ServedEnergies &served,
                                   std::size_t fields);

// THE WHOLE FIELD'S SAMPLE DENSITY (contract 3.4; for ServingCellLedgers at parts =
// fields): at whole field F, MaxwellWhole of part_density at parts 2 F and 2 F + 1 (the
// caller's: Palace's interface coefficient of the entry's Type called on that part, in
// the peak form).
SurfaceDensity MaxwellFieldDensity(SurfaceDensity part_density);

// THE WHOLE FIELD'S CELL INTEGRAND (QM6 (B); for DeviceCellEnergies on the field's Nedelec
// space, at whole field F): MaxwellWhole(eps E_re . E_re, eps E_im . E_im) at the point, so
// that 1/2 its integral over a cell is the whole field's time-averaged electric energy
// there (on the whole mesh: Palace's E_elec of the field). The two parts are on one space
// of a vector-valued (Nedelec) collection: else std::invalid_argument. Both fields are
// referenced, not copied.
cutcell::CellIntegrand MaxwellCellIntegrand(const mfem::ParGridFunction &E_re,
                                            const mfem::ParGridFunction &E_im);

// THE SAME INTEGRAND FOR ELEMENTS GIVEN TO A HELPING RANK (cutcell::GivenIntegrand; the
// levelled form's energies: values travel, not rules): `pack` writes an element's two
// parts' local dofs as MaxwellCellIntegrand's state holds them (after InvTransformPrimal);
// `given` is the integrand on one element held by those dofs, on any rank of the space:
// the Nedelec element is the collection's of the transformation's geometry and the
// point's body is MaxwellCellIntegrand's (one never-inlined function): the same bits.
// `travels`: every local element is the collection's one element of its geometry.
cutcell::GivenIntegrand MaxwellGivenIntegrand(const mfem::ParGridFunction &E_re,
                                              const mfem::ParGridFunction &E_im);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_TOTALS_HPP
