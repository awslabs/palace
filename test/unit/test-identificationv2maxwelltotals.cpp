// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE WHOLE FIELD OF A MAXWELL RUN ON THE CELL SIDE (lane idv2-wire-mx, MX4; contract 3.4,
// 3.5, 7 MXT-8; rulings WM-R2 QM1, QM6, WM-R7): the cell integrand of an ND field, the
// field records with the time-average weight, the serving's totals on them.

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/cutcellrule.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2maxwelltotals.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellsboxes.hpp"
#include "models/identificationv2servingcells.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/labels.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// An anisotropic permittivity (the off-diagonal term read too).
void TotalsPermittivity(int, mfem::DenseMatrix &eps)
{
  eps.SetSize(3);
  eps = 0.0;
  eps(0, 0) = 2.0, eps(1, 1) = 3.0, eps(2, 2) = 5.0;
  eps(0, 1) = eps(1, 0) = 0.5;
}

mfem::DenseMatrix TotalsPermittivityMatrix()
{
  mfem::DenseMatrix eps;
  TotalsPermittivity(1, eps);
  return eps;
}

// The unit cube in 48 tetrahedra.
mfem::ParMesh TotalsMesh(MPI_Comm comm)
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  return mfem::ParMesh(comm, serial);
}

// V = x^p + y^(p-1) z / 2 (degree p) and its field minus grad V (degree p - 1).
double TotalsPotential(const mfem::Vector &x, int p)
{
  return std::pow(x(0), p) + 0.5 * std::pow(x(1), p - 1) * x(2);
}
void TotalsGradientField(const mfem::Vector &x, int p, mfem::Vector &E)
{
  E.SetSize(3);
  E(0) = -p * std::pow(x(0), p - 1);
  E(1) = (p > 1) ? -0.5 * (p - 1) * std::pow(x(1), p - 2) * x(2) : 0.0;
  E(2) = -0.5 * std::pow(x(1), p - 1);
}

// A curl field of ND_p's top degree: z^(p-1) (-y, x, 0) (homogeneous of degree p, E.x = 0).
void TotalsCurlField(const mfem::Vector &x, int p, mfem::Vector &E)
{
  E.SetSize(3);
  const double s = std::pow(x(2), p - 1);
  E(0) = -s * x(1), E(1) = s * x(0), E(2) = 0.0;
}

// The whole mesh as one cell (every element within the radius of slot 0's one segment);
// two cut cells (slots 0 and 1).
const std::vector<cutcell::Segment> kWholeSegments = {
    {0, {0.5, 0.5, 0.5}, {0.1, 0.0, 0.0}}};
const std::vector<cutcell::Segment> kCutSegments = {{0, {0.0, 0.3, 0.45}, {1.0, 0.0, 0.0}},
                                                    {1, {0.0, 0.75, 0.6}, {1.0, 0.0, 0.0}}};

// Palace's electric energy of a complex field: 1/2 TimeAverageWeight(true) (E_re^T M E_re +
// E_im^T M E_im), M the Nedelec space's eps mass matrix (the domain post-operator's form).
double TotalsMassEnergy(mfem::ParFiniteElementSpace &nd, const mfem::ParGridFunction &E_re,
                        const mfem::ParGridFunction &E_im)
{
  mfem::MatrixConstantCoefficient eps(TotalsPermittivityMatrix());
  mfem::ParBilinearForm m(&nd);
  m.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(eps));
  m.Assemble();
  m.Finalize();
  std::unique_ptr<mfem::HypreParMatrix> M(m.ParallelAssemble());
  double sum = 0.0;
  for (const auto *E : {&E_re, &E_im})
  {
    std::unique_ptr<mfem::HypreParVector> t(E->ParallelProject());
    mfem::HypreParVector Mt(*t);
    M->Mult(*t, Mt);
    sum += mfem::InnerProduct(*t, Mt);
  }
  return 0.5 * electromagnetics::TimeAverageWeight(true) * sum;
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell totals: MXT-8a the cell integrand of a Nedelec field",
          "[identificationv2][Serial][Parallel]")
{
  // At Nedelec orders p = 1, 2, 4 (WM-R7 Q1): (a) the whole mesh as one cell of the curl
  // field z^(p-1) (-y, x, 0) (eps |E|^2 of degree 2p): 1/2 INTEGRAL eps E.E = 17 / (24 (2p
  // - 1)) at both levels (1e-12; the rule of the element order integrates degree 2p - 2
  // only); the imaginary part 0: the time-average weight halves it; the same field on both
  // parts: whole; (b) the whole mesh of the curl field + i minus grad V = Palace's electric
  // energy by the mass matrix (1e-12); (c) two cut cells of minus grad V = the potential
  // form (CellEnergies of V on H1 of order p + 1: the same rule) at both levels (1e-12);
  // (d) an H1 field or parts on two spaces refused.
  MPI_Comm comm = Mpi::World();
  auto mesh = TotalsMesh(comm);
  const double R = 0.35, tol = 1e-12;
  for (const int p : {1, 2, 4})
  {
    INFO("p " << p);
    mfem::ND_FECollection nd_fec(p, 3);
    mfem::ParFiniteElementSpace nd(&mesh, &nd_fec);
    mfem::ParGridFunction curl(&nd), grad(&nd), zero(&nd);
    mfem::VectorFunctionCoefficient fc(3, [p](const mfem::Vector &x, mfem::Vector &E)
                                       { TotalsCurlField(x, p, E); });
    mfem::VectorFunctionCoefficient fg(3, [p](const mfem::Vector &x, mfem::Vector &E)
                                       { TotalsGradientField(x, p, E); });
    curl.ProjectCoefficient(fc);
    grad.ProjectCoefficient(fg);
    zero = 0.0;
    const auto whole = [&](const mfem::ParGridFunction &re, const mfem::ParGridFunction &im)
    {
      return cutcell::PartitionCellEnergies(nd, MaxwellCellIntegrand(re, im),
                                            TotalsPermittivity, kWholeSegments, 10.0, tol,
                                            {0});
    };
    const double closed = 17.0 / (24.0 * (2 * p - 1));
    const auto half = whole(curl, zero), full = whole(curl, curl);
    for (int l = 0; l < 2; l++)
    {
      CHECK(std::abs(half[0][l] - 0.5 * closed) <= 1e-12 * closed);
      CHECK(std::abs(full[0][l] - closed) <= 1e-12 * closed);
    }
    const double mass = TotalsMassEnergy(nd, curl, grad);
    const auto both = whole(curl, grad);
    CHECK(mass > 0.0);
    CHECK(std::abs(both[0][1] - mass) <= 1e-12 * mass);
    mfem::H1_FECollection h1_fec(p + 1, 3);
    mfem::ParFiniteElementSpace h1(&mesh, &h1_fec);
    mfem::ParGridFunction phi(&h1);
    mfem::FunctionCoefficient fv([p](const mfem::Vector &x)
                                 { return TotalsPotential(x, p); });
    phi.ProjectCoefficient(fv);
    const auto nd_cut =
        cutcell::PartitionCellEnergies(nd, MaxwellCellIntegrand(grad, grad),
                                       TotalsPermittivity, kCutSegments, R, tol, {0, 1});
    std::vector<cutcell::CellIndicator> cells;
    for (const int slot : {0, 1})
    {
      cells.emplace_back(kCutSegments, R, tol, slot, 3);
    }
    const auto h1_cut = cutcell::CellEnergies(phi, TotalsPermittivity, cells);
    for (std::size_t k = 0; k < 2; k++)
    {
      for (int l = 0; l < 2; l++)
      {
        INFO("slot " << k << " level " << l);
        CHECK(h1_cut[k][l] > 0.0);
        CHECK(std::abs(nd_cut[k][l] - h1_cut[k][l]) <= 1e-12 * h1_cut[k][l]);
      }
    }
    CHECK_THROWS_AS(MaxwellCellIntegrand(phi, phi), std::invalid_argument);
    mfem::ParFiniteElementSpace nd2(&mesh, &nd_fec);
    mfem::ParGridFunction other(&nd2);
    CHECK_THROWS_AS(MaxwellCellIntegrand(curl, other), std::invalid_argument);
  }
}

TEST_CASE("IdentificationV2 Maxwell totals: MXT-8d the cell integrand on a helping rank",
          "[identificationv2][Serial][Parallel]")
{
  // THE ENERGIES OF GIVEN ELEMENTS ON THE HELPING RANK (MaxwellGivenIntegrand; values
  // travel, not rules): at Nedelec orders 1 and 2, on the cube in 384 tetrahedra, plain and
  // curved (a nodal space of order 2, its nodes moved), two complex fields a group, the
  // segments crowded in one corner (its rank gives under the bar 1): the levelled energies
  // with the travelling integrands are StreamPartitionCellEnergies's BIT FOR BIT at both
  // levels; every given element came back as values; without them (the rules travel) the
  // same bits; an H1 field and parts on two spaces are refused.
  MPI_Comm comm = Mpi::World();
  const double R = 0.3, tol = 1e-12;
  const std::vector<int> slots = {2, 0, 1};
  std::vector<cutcell::Segment> segments;
  for (int i = 0; i < 6; i++)
  {
    segments.push_back(
        {i % 3, {0.03 + 0.01 * i, 0.1 + 0.07 * i, 0.12 + 0.05 * i}, {0.5, 0.02 * i, 0.01}});
  }
  for (const bool curved : {false, true})
  {
    mfem::Mesh serial =
        mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
    if (curved)
    {
      serial.SetCurvature(2);
      serial.Transform(
          [](const mfem::Vector &x, mfem::Vector &y)
          {
            y = x;
            y(0) += 0.03 * std::sin(3.0 * x(1)) * x(2);
            y(2) += 0.02 * x(0) * x(1);
          });
    }
    mfem::ParMesh mesh(comm, serial);
    for (const int p : {1, 2})
    {
      INFO("curved " << curved << " p " << p);
      mfem::ND_FECollection nd_fec(p, 3);
      mfem::ParFiniteElementSpace nd(&mesh, &nd_fec);
      mfem::ParGridFunction curl(&nd), grad(&nd);
      mfem::VectorFunctionCoefficient fc(3, [p](const mfem::Vector &x, mfem::Vector &E)
                                         { TotalsCurlField(x, p + 1, E); });
      mfem::VectorFunctionCoefficient fg(3, [p](const mfem::Vector &x, mfem::Vector &E)
                                         { TotalsGradientField(x, p + 1, E); });
      curl.ProjectCoefficient(fc);
      grad.ProjectCoefficient(fg);
      const std::vector<cutcell::CellIntegrand> q = {MaxwellCellIntegrand(curl, grad),
                                                     MaxwellCellIntegrand(grad, curl)};
      const std::vector<cutcell::GivenIntegrand> given = {
          MaxwellGivenIntegrand(curl, grad), MaxwellGivenIntegrand(grad, curl)};
      CHECK(given[0].travels());
      const auto plain = cutcell::StreamPartitionCellEnergies(
          nd, q, TotalsPermittivity, segments, R, tol, slots, false);
      for (const bool values : {true, false})
      {
        INFO("values " << values);
        const auto levelled = cutcell::StreamPartitionCellEnergiesLevelled(
            nd, q, TotalsPermittivity, segments, R, tol, slots, false, 0.0, 1.0, 0,
            values ? std::span<const cutcell::GivenIntegrand>(given)
                   : std::span<const cutcell::GivenIntegrand>());
        long long moved[3] = {levelled.given, levelled.helped, levelled.valued};
        Mpi::GlobalSum(3, moved, comm);
        CHECK(moved[0] == moved[1]);
        CHECK((moved[0] > 0) == (Mpi::Size(comm) > 1));
        CHECK(moved[2] == (values ? moved[0] : 0));
        for (std::size_t i = 0; i < q.size(); i++)
        {
          const auto a = plain.Energies(i, slots.size(), comm);
          const auto b = levelled.Energies(i, slots.size(), comm);
          REQUIRE(a.size() == b.size());
          for (std::size_t k = 0; k < a.size(); k++)
          {
            INFO("integrand " << i << " slot " << slots[k]);
            CHECK(a[k][1] > 0.0);
            CHECK(std::bit_cast<std::uint64_t>(a[k][0]) ==
                  std::bit_cast<std::uint64_t>(b[k][0]));
            CHECK(std::bit_cast<std::uint64_t>(a[k][1]) ==
                  std::bit_cast<std::uint64_t>(b[k][1]));
          }
        }
      }
      mfem::H1_FECollection h1_fec(p, 3);
      mfem::ParFiniteElementSpace h1(&mesh, &h1_fec);
      mfem::ParGridFunction phi(&h1);
      CHECK_THROWS_AS(MaxwellGivenIntegrand(phi, phi), std::invalid_argument);
      mfem::ParFiniteElementSpace nd2(&mesh, &nd_fec);
      mfem::ParGridFunction other(&nd2);
      CHECK_THROWS_AS(MaxwellGivenIntegrand(curl, other), std::invalid_argument);
    }
  }
}

namespace
{

// A hand-over of three owners (0 a stored model, 1 a NOT-BUILT section, 2 raw) and four
// runs (0 a section home's, 1 owner 0's, 2 and 3 owner 1's).
HandOver TotalsHandOver()
{
  HandOver h;
  h.owners.resize(3);
  const std::array<std::array<double, 2>, 4> s = {
      {{0.0, 2.0}, {2.0, 4.0}, {4.0, 5.0}, {5.0, 6.0}}};
  for (std::size_t r = 0; r < 4; r++)
  {
    StationRun run;
    run.claim_kind = (r == 0) ? 0 : 1;
    run.stretch = (r == 3) ? 2 : static_cast<std::int32_t>(r);
    run.s_lo = s[r][0], run.s_hi = s[r][1];
    run.answer.reason = (r == 3) ? LookupReason::kNoModel : LookupReason::kServed;
    h.runs.push_back(run);
  }
  h.owner_runs_off = {0, 1, 3, 3};
  h.owner_runs = {1, 2, 3};
  return h;
}
HandedStations TotalsStations(const HandOver &h)
{
  HandedStations hs;
  for (const StationRun &run : h.runs)
  {
    hs.stations.claim_kind.push_back(run.claim_kind);
    hs.stations.stretch.push_back(run.stretch);
    hs.stations.s_lo.push_back(run.s_lo);
    hs.stations.s_hi.push_back(run.s_hi);
    hs.chain.push_back(0);
  }
  return hs;
}
ServingPlan TotalsPlan()
{
  ServingPlan plan;
  plan.owner_by = {ServedBy::kStoredModel, ServedBy::kSectionNotBuilt, ServedBy::kRaw};
  plan.owner_word = {"", "", "NO-MODEL"};
  return plan;
}

// The root's records of a Maxwell run of two fields (part f = 2 F + p), canonical order:
// owner 0's model serves field 0 (its D read) and is CONDUCTORS at field 1, where its run 1
// serves it; owner 1's section and its run 2; the section home's run 0; and owner 0's
// cover.
ServedEnergies TotalsPartServed()
{
  ServedEnergies served;
  const auto add = [&](std::int64_t owner, std::int64_t run, std::int32_t F, ServedBy by,
                       const std::string &word)
  {
    for (std::int32_t p = 0; p < 2; p++)
    {
      ServedRecord &s = served.records.emplace_back();
      const double k = static_cast<double>(served.records.size());
      s.record.owner = owner, s.run = run, s.record.field = {2 * F + p, 0};
      s.record.by = by, s.record.word = word;
      s.record.served = {k, 2.0 * k + 1.0, 0.0};
      s.record.departure = 0.1 * k, s.record.residual = 0.01 * k;
      s.units = {{0.5 * k, k + 1.0, 0.0}, {0.25 * k, 3.0, 0.0}};
      const bool d = (owner == 0 && run < 0 && F == 0);
      s.cell_word = d ? kCellReadWord : "";
      s.record.cell_stored = d ? 3.0 + k : 0.0;
      s.record.pieces_without_d = d ? 0 : 1;
    }
  };
  add(0, -1, 0, ServedBy::kStoredModel, "");
  add(0, -1, 1, ServedBy::kSectionConductors, "CONDUCTORS");
  add(0, 1, 1, ServedBy::kSectionConductors, "");
  add(1, -1, 0, ServedBy::kSectionNotBuilt, "");
  add(1, -1, 1, ServedBy::kSectionNotBuilt, "");
  add(1, 2, 0, ServedBy::kSectionNotBuilt, "");
  add(1, 2, 1, ServedBy::kSectionNotBuilt, "");
  add(-1, 0, 0, ServedBy::kSectionOwner, "");
  add(-1, 0, 1, ServedBy::kSectionOwner, "");
  ServedCover &cover = served.covers.emplace_back();
  cover.placement.owner = 0;
  ServedCandidate &c = cover.placement.candidates.emplace_back();
  c.placed.origin = {0.0, 0.0};
  c.placed.frame = {1.0, 0.0, 0.0, 1.0};
  c.placed.z0 = 0.0;
  c.stretch = {{2.0, 0.0, 0.0, 4.0, 0.0, 0.0}};
  cover.placement.taken = 0;
  cover.cover = {{{0.0, 1.0}}};
  return served;
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell totals: MXT-8b the field records with the time-average "
          "weight",
          "[identificationv2][Serial]")
{
  // QM1 (A): each whole record = 1/2 (real part + imaginary part) of every energy (bit for
  // bit: kappa = 1/2 is exact), the field's cause, word, cell word and pieces, the larger
  // part's departure and residual, at {F, kFieldPartWhole} in the real parts' order; the
  // class table takes the whole records (WM-R7 Q2) and still refuses a part 1; a record set
  // that is not two parts a field refused.
  CHECK(MaxwellWhole(3.0, 5.0) == 4.0);
  CHECK(MaxwellWhole(3.0, 5.0) == electromagnetics::TimeAverageWeight(true) * 8.0);
  const ServedEnergies parts = TotalsPartServed();
  const auto whole = MaxwellFieldRecords(parts.records, 2);
  REQUIRE(whole.size() == parts.records.size() / 2);
  for (std::size_t j = 0; j < whole.size(); j++)
  {
    INFO("whole record " << j);
    const ServedRecord &re = parts.records[2 * j], &im = parts.records[2 * j + 1];
    const ServedRecord &w = whole[j];
    const OwnerRecord &a = re.record, &b = im.record, &o = w.record;
    CHECK((o.field.field == a.field.field / 2 && o.field.part == kFieldPartWhole));
    CHECK((o.owner == a.owner && w.run == re.run && o.by == a.by && o.word == a.word));
    CHECK((w.cell_word == re.cell_word && o.pieces_without_d == a.pieces_without_d));
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      CHECK(o.served[T] == 0.5 * (a.served[T] + b.served[T]));
      CHECK(o.thin[T] == 0.0);
      for (std::size_t u = 0; u < 2; u++)
      {
        CHECK(w.units.at(u)[T] == 0.5 * (re.units[u][T] + im.units[u][T]));
      }
    }
    CHECK(o.cell_stored == 0.5 * (a.cell_stored + b.cell_stored));
    CHECK((o.departure == b.departure && o.residual == b.residual));
  }
  CHECK(whole[0].record.cell_stored == 0.5 * (4.0 + 5.0));
  const HandOver h = TotalsHandOver();
  ServedEnergies w = parts;
  w.records = whole;
  const CellClassTable t = CellClassTableOf(h, TotalsStations(h), TotalsPlan(), w, 2);
  CHECK(t.parts == 2);
  CHECK(t.owner_record.at(0 * 2 + 1) == 1);  // owner 0 at field 1: its own whole record
  CHECK(t.run_record.at(1 * 2 + 1) == 2);    // run 1 at field 1
  CHECK(t.run_record.at(1 * 2 + 0) == -1);
  ServedEnergies one = w;
  one.records[3].record.field.part = 1;
  CHECK_THROWS_AS(CellClassTableOf(h, TotalsStations(h), TotalsPlan(), one, 2),
                  std::logic_error);
  // Not two parts a field: the real part first, its imaginary part next, the two alike.
  auto shifted = parts.records;
  shifted.erase(shifted.begin());
  CHECK_THROWS_AS(MaxwellFieldRecords(shifted, 2), std::logic_error);
  auto lone = parts.records;
  lone.pop_back();
  CHECK_THROWS_AS(MaxwellFieldRecords(lone, 2), std::logic_error);
  for (int c = 0; c < 4; c++)
  {
    auto differ = parts.records;
    ServedRecord &s = differ[5];
    if (c == 0)
    {
      s.record.word = "DRIVE";
    }
    else if (c == 1)
    {
      s.cell_word = kCellReadWord;
    }
    else if (c == 2)
    {
      s.run = 3;
    }
    else
    {
      s.record.pieces_without_d = 2;
    }
    CHECK_THROWS_AS(MaxwellFieldRecords(differ, 2), std::logic_error);
  }
  CHECK_THROWS_AS(MaxwellFieldRecords(parts.records, 1), std::logic_error);
  CHECK_THROWS_AS(MaxwellFieldRecords({}, std::size_t{1} << 30), std::logic_error);
  CHECK(MaxwellFieldRecords({}, 3).empty());
}

TEST_CASE("IdentificationV2 Maxwell totals: MXT-8c the serving's totals on a whole field",
          "[identificationv2][Serial][Parallel]")
{
  // The serving's own functions on the whole records (QM1 (A), WR-R4 (3)): the empty index
  // U_T = U_T^raw and E_cons = E_raw BIT FOR BIT; a planted ledger: U_T = U_T^raw - SUM
  // theta + SUM served over the served whole records, thin on them; A PLANTED D = THE
  // DEVICE'S OWN CELL FORM (each part's a^T D a = its own peak cell energy, combined by
  // MaxwellWhole; the device side DeviceCellEnergies with MaxwellCellIntegrand): E_cons =
  // E_raw to 1e-12 (kappa missing on cell_stored: E_cons off by the cell's energy); the
  // whole density; MaxwellFieldServing on every rank, a root's defect told on all.
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const ServedEnergies parts = TotalsPartServed();
  ServedEnergies mine = parts;
  if (!root)
  {
    mine.records.clear();
  }
  const ServedEnergies w = MaxwellFieldServing(comm, mine, 2);
  CHECK(w.records.size() == (root ? parts.records.size() / 2 : 0));
  CHECK((w.covers.size() == 1 && w.runs.size() == parts.runs.size()));
  ServedEnergies bad = mine;
  if (root)
  {
    bad.records.pop_back();
  }
  CHECK_THROWS_AS(MaxwellFieldServing(comm, bad, 2), std::runtime_error);
  const SurfaceDensity part = [](std::int32_t e, std::size_t f, int be, const Point3 &x)
  { return (1.0 + static_cast<double>(f)) * x[0] + e + 0.5 * be; };
  const SurfaceDensity field = MaxwellFieldDensity(part);
  const Point3 x = {0.3, 0.2, 0.1};
  CHECK(field(2, 1, 4, x) == 0.5 * ((3.0 * 0.3 + 2 + 2.0) + (4.0 * 0.3 + 2 + 2.0)));
  // The ledgers' slot 0: one unboxed SA entry.
  std::vector<owners::TargetEntry> entries(1);
  entries[0].index = 1, entries[0].type = static_cast<int>(InterfaceDielectric::SA);
  const HandOver h = TotalsHandOver();
  const ServingPlan plan = TotalsPlan();
  const ServedEnergies whole = {MaxwellFieldRecords(parts.records, 2), parts.runs,
                                parts.covers};
  const CellClassTable t = CellClassTableOf(h, TotalsStations(h), plan, whole, 2);
  const auto same_table = [](const CellClassTable &a, const CellClassTable &b)
  {
    return a.parts == b.parts && a.owner_by == b.owner_by &&
           a.owner_record_by == b.owner_record_by && a.owner_record == b.owner_record &&
           a.owner_cover == b.owner_cover && a.run_record == b.run_record &&
           a.run_raw_off == b.run_raw_off && a.run_end_off == b.run_end_off &&
           a.run_chain == b.run_chain && a.run_closed == b.run_closed &&
           a.run_served == b.run_served && a.run_word == b.run_word &&
           a.run_raw == b.run_raw && a.run_end == b.run_end && a.run_s == b.run_s &&
           a.covers.size() == b.covers.size();
  };
  // ONE FIELD READ IN PLACE (CellClassTableOfField) = the table over that field's records
  // copied with field 0, its record indices mapped back to the whole list's.
  for (std::int32_t F = 0; F < 2; F++)
  {
    ServedEnergies one;
    one.runs = whole.runs, one.covers = whole.covers, one.contacts = whole.contacts;
    std::vector<std::int64_t> index;
    for (std::size_t k = 0; k < whole.records.size(); k++)
    {
      if (whole.records[k].record.field.field == F)
      {
        one.records.push_back(whole.records[k]);
        one.records.back().record.field.field = 0;
        index.push_back(static_cast<std::int64_t>(k));
      }
    }
    CellClassTable copy = CellClassTableOf(h, TotalsStations(h), plan, one, 1);
    for (auto *v : {&copy.owner_record, &copy.run_record})
    {
      for (auto &k : *v)
      {
        k = (k >= 0) ? index.at(static_cast<std::size_t>(k)) : k;
      }
    }
    const CellClassTable at = CellClassTableOfField(h, TotalsStations(h), plan, whole, F);
    CHECK((!index.empty() && index.size() < whole.records.size()));
    CHECK(same_table(at, copy));
  }
  CHECK_THROWS_AS(CellClassTableOfField(h, TotalsStations(h), plan, whole, -1),
                  std::invalid_argument);
  // ANOTHER FIELD ON A KEPT TABLE (CellClassTableSetField) = that field's own table; the
  // two fields' tables differ (their records' indices).
  {
    CellClassTable kept = CellClassTableOfField(h, TotalsStations(h), plan, whole, 0);
    CHECK(!same_table(kept, CellClassTableOfField(h, TotalsStations(h), plan, whole, 1)));
    for (const std::int32_t F : {1, 0, 1})
    {
      CellClassTableSetField(h, plan, whole, F, kept);
      CHECK(same_table(kept, CellClassTableOfField(h, TotalsStations(h), plan, whole, F)));
    }
    CHECK_THROWS_AS(CellClassTableSetField(h, plan, whole, -1, kept),
                    std::invalid_argument);
    CellClassTable two = t;  // a table of two parts: not one field's
    CHECK_THROWS_AS(CellClassTableSetField(h, plan, whole, 0, two), std::invalid_argument);
  }
  const std::int32_t raw_label = kClassOwnerWord - 2;  // owner 2: raw by NO-MODEL
  const int scale = owners::ScaleExponent(100.0);
  {
    owners::CellLedger empty(scale, scale);
    empty.AddTerm(0, raw_label, -1, 1.0), empty.AddTerm(0, raw_label, 0, 0.25);
    std::vector<ServedRecord> none;
    const std::array<double, kServedTypes> raw = {1.0 / 3.0, 0.0, 0.0};
    V2Totals v = V2TotalsOf(0, empty, entries, t, plan, none, raw);
    ConsistentTotalOf(0, none, 0.7, v);
    CHECK((v.corrected[0] == raw[0] && v.consistent_total == 0.7 && v.raw_total == 0.7));
    CHECK(v.raw_by_word.at("NO-MODEL")[0] == 0.25);
  }
  std::vector<ServedRecord> records = whole.records;
  owners::CellLedger ledger(scale, scale);
  const std::array<std::pair<std::int32_t, double>, 5> theta = {
      {{0, 2.5}, {3, 1.5}, {5, 0.75}, {7, 0.5}, {raw_label, 0.25}}};
  for (const auto &[label, energy] : theta)
  {
    ledger.AddTerm(0, label, -1, 1.0), ledger.AddTerm(0, label, 0, energy);
  }
  const std::array<double, kServedTypes> raw = {10.0, 0.0, 0.0};
  V2Totals v = V2TotalsOf(0, ledger, entries, t, plan, records, raw);
  const double served = records[0].record.served[0] + records[3].record.served[0] +
                        records[5].record.served[0] + records[7].record.served[0];
  CHECK(std::abs(v.corrected[0] - (10.0 - 5.25 + served)) <= 1e-13 * 20.0);
  CHECK((v.near_edge[0] == 5.5 && records[0].record.thin[0] == 2.5));
  CHECK((records[5].record.thin[0] == 0.75 && records[1].record.thin[0] == 0.0));
  CHECK(v.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][0] == 0.25);
  // A PLANTED D (owner 0's model at field 0, D-READ): each part's a^T D a = its own peak
  // cell energy (level 3) combined by MaxwellWhole; the device side's cell of the field.
  auto mesh = TotalsMesh(comm);
  const int p = 2;
  const double R = 0.35, tol = 1e-12;
  mfem::ND_FECollection nd_fec(p, 3);
  mfem::ParFiniteElementSpace nd(&mesh, &nd_fec);
  mfem::ParGridFunction E_re(&nd), E_im(&nd);
  mfem::VectorFunctionCoefficient fc(3, [p](const mfem::Vector &y, mfem::Vector &E)
                                     { TotalsCurlField(y, p, E); });
  mfem::VectorFunctionCoefficient fg(3, [p](const mfem::Vector &y, mfem::Vector &E)
                                     { TotalsGradientField(y, p, E); });
  E_re.ProjectCoefficient(fc);
  E_im.ProjectCoefficient(fg);
  const auto own = [&](const mfem::ParGridFunction &E)
  {
    return cutcell::PartitionCellEnergies(nd, MaxwellCellIntegrand(E, E),
                                          TotalsPermittivity, kCutSegments, R, tol,
                                          {0})[0][1];
  };
  const double s_re = own(E_re), s_im = own(E_im);
  DeviceCells cells;
  cells.segments = kCutSegments, cells.slots = {0}, cells.record = {0};
  cells.radius = R, cells.tie_tolerance = tol;
  std::vector<ServedRecord> device = root ? records : std::vector<ServedRecord>{};
  if (root)
  {
    device[0].record.cell_stored = MaxwellWhole(s_re, s_im);
  }
  DeviceCellEnergies(nd, MaxwellCellIntegrand(E_re, E_im), TotalsPermittivity, cells, 1.0,
                     0, device);
  if (root)
  {
    const double E_raw = 3.0, cd = device[0].record.cell_device;
    V2Totals d = v;
    ConsistentTotalOf(0, device, E_raw, d);
    CHECK((cd > 0.0 && device[0].record.cell_device_d == cd));
    CHECK(std::abs(cd - 0.5 * (s_re + s_im)) <= 1e-12 * cd);
    CHECK(std::abs(d.consistent_total - E_raw) <= 1e-12 * E_raw);
    CHECK((d.covered_share == 1.0 && d.pieces_without_d.at("D-NOT-JUDGED") == 3));
    std::vector<ServedRecord> no_kappa = device;  // the parts' D summed without kappa
    no_kappa[0].record.cell_stored = s_re + s_im;
    V2Totals e = v;
    ConsistentTotalOf(0, no_kappa, E_raw, e);
    CHECK(std::abs(e.consistent_total - (E_raw + cd)) <= 1e-12 * E_raw);
  }
}
