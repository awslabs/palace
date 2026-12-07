// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commit p7-2: the array core of the application of stored
// responses (design note 2.4, 4.1, 21; tests T17-a, -c, -e, G-R6), on three stored entries
// of end-to-end round 6 (test/data/identificationv2/p7/: the wall, groups, rows and
// Palace's responses of each, and per served member the offline reference drive3.py's form
// (ii) load, potentials, amplitudes and energies beside route6's nodal values).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2application.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

using Arrays = std::map<std::string, npy::NpyArray>;

std::vector<double> Values(const Arrays &arrays, const std::string &name)
{
  return npy::Float64Values(arrays.at(name));
}

std::vector<int> Integers(const Arrays &arrays, const std::string &name)
{
  const auto values = Values(arrays, name);
  return std::vector<int>(values.begin(), values.end());
}

// A stored entry of the test data (p7_2_testdata.py's arrays, every one binary64).
struct TestEntry
{
  StoredEntry entry;
  Arrays arrays;
  std::vector<double> check2_combination, check2_energy;
};

TestEntry LoadEntry(const fs::path &path)
{
  TestEntry test{{}, npy::ReadNpz(path), {}, {}};
  const auto &z = test.arrays;
  StoredEntry &entry = test.entry;
  entry.wall_dimension = 2;
  entry.X = Values(z, "X");
  entry.cells = Integers(z, "T");
  entry.group = Integers(z, "group");
  entry.groups = Integers(z, "groups").front();
  for (const int kind : Integers(z, "row_kind"))
  {
    entry.row_kind.push_back(kind == 0 ? StoredRowKind::kLift : StoredRowKind::kMode);
  }
  entry.row_group = Integers(z, "row_group");
  entry.rows = Values(z, "rows");
  entry.check_combination = Values(z, "check_combination");
  const auto Q = Values(z, "Q");
  const auto slot = Integers(z, "response_slot"), type = Integers(z, "response_type");
  const auto check = Values(z, "check_energy");
  const std::size_t R = entry.row_kind.size();
  const char *types[] = {"SA", "MS", "MA"};
  for (std::size_t p = 0; p < slot.size(); p++)
  {
    entry.responses.push_back(
        {slot[p], types[type[p]],
         std::vector<double>(Q.begin() + p * R * R, Q.begin() + (p + 1) * R * R),
         check[p]});
  }
  test.check2_combination = Values(z, "check2_combination");
  if (z.count("check2_energy"))
  {
    test.check2_energy = Values(z, "check2_energy");
  }
  return test;
}

fs::path DataDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7";
}

const std::vector<std::string> kEntryFiles = {"r6-O4-win-w0005.npz", "r6-S7-win-w0005.npz",
                                              "r6-S7-win-w0017.npz"};

// The combination sum_r c_r row_r: a P1 function on the wall.
std::vector<double> Combination(const StoredEntry &entry, const std::vector<double> &c)
{
  const std::size_t n = entry.group.size();
  std::vector<double> w(n, 0.0);
  for (std::size_t r = 0; r < c.size(); r++)
  {
    for (std::size_t i = 0; i < n; i++)
    {
      w[i] += c[r] * entry.rows[r * n + i];
    }
  }
  return w;
}

// The conductor potentials of a combination's own trace: each group but the reference at
// its lift's coefficient, the reference at 0, every one shifted by s.
std::vector<double> CombinationPotentials(const StoredEntry &entry,
                                          const PreparedEntry &prepared,
                                          const std::vector<double> &c, double s)
{
  std::vector<double> potentials(entry.groups, s);
  for (int g = 1; g < entry.groups; g++)
  {
    potentials[g] += c[prepared.lift_row[g]];
  }
  return potentials;
}

double LargestDifference(const std::vector<double> &a, const std::vector<double> &b)
{
  REQUIRE(a.size() == b.size());
  double largest = 0.0;
  for (std::size_t i = 0; i < a.size(); i++)
  {
    largest = std::max(largest, std::abs(a[i] - b[i]));
  }
  return largest;
}

double LargestMagnitude(const std::vector<double> &a)
{
  double largest = 0.0;
  for (const double x : a)
  {
    largest = std::max(largest, std::abs(x));
  }
  return largest;
}

// The room an amplitude error leaves a quadratic form (code review MINOR-5): for a
// symmetric Q, a^T Q a - c^T Q c = (a - c)^T Q (a + c), so the two differ by at most
// |a - c|^T |Q| |a + c|, plus 4 eps |a|^T |Q| |a| for the rounding of the two forms.
double EnergyRoom(const std::vector<double> &Q, const std::vector<double> &a,
                  const std::vector<double> &c)
{
  const std::size_t R = a.size();
  double exact = 0.0, rounding = 0.0;
  for (std::size_t i = 0; i < R; i++)
  {
    for (std::size_t j = 0; j < R; j++)
    {
      const double q = std::abs(Q[i * R + j]);
      exact += std::abs(a[i] - c[i]) * q * std::abs(a[j] + c[j]);
      rounding += std::abs(a[i]) * q * std::abs(a[j]);
    }
  }
  return exact + 4.0 * std::numeric_limits<double>::epsilon() * rounding;
}

// A planted graded wall (the review's kind of trace, ruling P7-R23): a 12 x 6 grid of
// triangles over 96 x 48 um (a window wall's size), bent; contact group k = 1 .. groups - 1
// on 3 vertices of its bottom edge, the reference group 0 with no contact; its lift 1 on
// its own contacts, 0 on the others', smooth on the free wall.
StoredEntry PlantedGrid(int groups)
{
  StoredEntry entry;
  entry.groups = groups;
  const int nx = 12, ny = 6;
  for (int j = 0; j <= ny; j++)
  {
    for (int i = 0; i <= nx; i++)
    {
      entry.X.insert(entry.X.end(), {8.0 * i, 8.0 * j, 1.2 * std::sin(0.5 * i + 0.3 * j)});
      entry.group.push_back((j == 0 && i % 4 < 3 && i / 4 + 1 < groups) ? i / 4 + 1 : -1);
    }
  }
  for (int j = 0; j < ny; j++)
  {
    for (int i = 0; i < nx; i++)
    {
      const int v = j * (nx + 1) + i;
      entry.cells.insert(entry.cells.end(),
                         {v, v + 1, v + nx + 2, v, v + nx + 2, v + nx + 1});
    }
  }
  for (int k = 1; k < groups; k++)
  {
    for (std::size_t v = 0; v < entry.group.size(); v++)
    {
      const double d = std::abs(entry.X[3 * v] - 32.0 * k + 24.0) + entry.X[3 * v + 1];
      entry.rows.push_back((entry.group[v] >= 0) ? ((entry.group[v] == k) ? 1.0 : 0.0)
                                                 : 0.5 * std::exp(-0.0625 * d));
    }
  }
  return entry;
}

// The planted wall's K modes: 0 on every contact, smooth on the free wall (in lengths of
// `unit`), M-orthonormalised on the wall's own P1 mass, a wall's or a section's (modified
// Gram-Schmidt, two passes).
std::vector<std::vector<double>> PlantedModes(const StoredEntry &entry, std::size_t K,
                                              double unit)
{
  const std::size_t n = entry.group.size(), w = (entry.wall_dimension == 2) ? 3 : 2;
  const auto Inner = [&](const std::vector<double> &u, const std::vector<double> &v)
  {
    const auto product = WallMassProduct(entry, v);
    double inner = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      inner += u[i] * product[i];
    }
    return inner;
  };
  std::vector<std::vector<double>> modes;
  for (std::size_t m = 0; m < K; m++)
  {
    std::vector<double> psi(n, 0.0);
    for (std::size_t i = 0; i < n; i++)
    {
      const double x = entry.X[w * i] / unit, y = entry.X[w * i + 1] / unit,
                   s = static_cast<double>(m);
      psi[i] = (entry.group[i] < 0)
                   ? std::sin(0.37 * (s + 1.0) * x + 0.23 * (s + 2.0) * y + s)
                   : 0.0;
    }
    for (int pass = 0; pass < 2; pass++)
    {
      for (const auto &other : modes)
      {
        const double inner = Inner(psi, other);
        for (std::size_t i = 0; i < n; i++)
        {
          psi[i] -= inner * other[i];
        }
      }
      const double norm = std::sqrt(Inner(psi, psi));
      for (double &x : psi)
      {
        x /= norm;
      }
    }
    modes.push_back(std::move(psi));
  }
  return modes;
}

// The planted wall with its drive basis, the rows interleaved: a lift at every odd row
// while lifts last, the modes between.
StoredEntry PlantedWall(int groups, std::size_t K)
{
  auto entry = PlantedGrid(groups);
  const auto modes = PlantedModes(entry, K, 8.0);
  const std::size_t n = entry.group.size(), lifts = entry.rows.size() / n;
  std::vector<double> rows;
  std::size_t lift = 0, mode = 0;
  for (std::size_t r = 0; r < lifts + K; r++)
  {
    const bool take_lift = lift < lifts && (r % 2 == 1 || mode == K);
    const double *row = take_lift ? &entry.rows[lift * n] : modes[mode].data();
    rows.insert(rows.end(), row, row + n);
    entry.row_kind.push_back(take_lift ? StoredRowKind::kLift : StoredRowKind::kMode);
    entry.row_group.push_back(take_lift ? static_cast<int>(++lift) : -1);
    mode += take_lift ? 0 : 1;
  }
  entry.rows = std::move(rows);
  return entry;
}

// A planted section (code review MINOR-7): the closed polyline of a 2 x 1 rectangle, 24
// knots 0.25 apart from (0, 0) counter-clockwise; the reference group 0 on knots 2-4, group
// 1 on knots 14-16; group 1's lift linear in arclength between them both ways round.
StoredEntry PlantedSection()
{
  StoredEntry entry;
  entry.wall_dimension = 1;
  entry.groups = 2;
  std::vector<double> lift;
  for (int k = 0; k < 24; k++)
  {
    const double s = 0.25 * k;
    const double x = (s < 2.0) ? s : (s < 3.0) ? 2.0 : (s < 5.0) ? 5.0 - s : 0.0;
    const double y = (s < 2.0) ? 0.0 : (s < 3.0) ? s - 2.0 : (s < 5.0) ? 1.0 : 6.0 - s;
    entry.X.insert(entry.X.end(), {x, y});
    entry.cells.insert(entry.cells.end(), {k, (k + 1) % 24});
    entry.group.push_back((k >= 2 && k <= 4) ? 0 : (k >= 14 && k <= 16) ? 1 : -1);
    lift.push_back((k <= 1)    ? 1.0 - (s + 2.0) / 2.5
                   : (k <= 4)  ? 0.0
                   : (k <= 13) ? (s - 1.0) / 2.5
                   : (k <= 16) ? 1.0
                               : 1.0 - (s - 4.0) / 2.5);
  }
  entry.rows = lift;
  return entry;
}

}  // namespace

TEST_CASE("IdentificationV2 application: round 6's stored entries pass the at-load checks",
          "[identificationv2][Serial]")
{
  // Design note 2.4: the three entries (1, 2 and 3 groups) are accepted with K = 80 and
  // their mass products; then one planted fault at a time is refused, the failed check
  // named.
  for (const auto &file : kEntryFiles)
  {
    CAPTURE(file);
    const auto test = LoadEntry(DataDir() / file);
    const auto prepared = PrepareStoredEntry(test.entry);
    CHECK(prepared.accepted);
    CHECK(prepared.refusal.empty());
    CHECK(prepared.mode_row.size() == 80);
    CHECK(prepared.mass_reference.size() == test.entry.group.size());
    CHECK(prepared.mass_lift.size() ==
          test.entry.group.size() * static_cast<std::size_t>(test.entry.groups - 1));
  }
  const auto test = LoadEntry(DataDir() / kEntryFiles[2]);
  const auto &entry = test.entry;
  const std::size_t n = entry.group.size(), R = entry.row_kind.size();
  const auto prepared = PrepareStoredEntry(entry);
  REQUIRE(prepared.accepted);
  const std::size_t mode = prepared.mode_row.front(), lift = prepared.lift_row[1];
  const std::size_t contact =
      std::find(entry.group.begin(), entry.group.end(), 1) - entry.group.begin();
  REQUIRE(contact < n);
  const std::size_t free_vertex =
      std::find(entry.group.begin(), entry.group.end(), -1) - entry.group.begin();
  REQUIRE(free_vertex < n);
  const auto Refused = [](const StoredEntry &faulty, const std::string &what)
  {
    const auto refused = PrepareStoredEntry(faulty);
    CAPTURE(what, refused.refusal);
    CHECK(!refused.accepted);
    CHECK(refused.refusal.find(what) != std::string::npos);
    CHECK(refused.mass_reference.empty());
  };
  auto faulty = entry;
  faulty.rows[mode * n + contact] = 1.0e-300;
  Refused(faulty, "on contact vertex");
  faulty = entry;
  faulty.rows[lift * n + contact] = 1.0 - 1.0e-16;
  Refused(faulty, "on contact vertex");
  faulty = entry;
  for (std::size_t i = 0; i < n; i++)
  {
    faulty.rows[mode * n + i] *= 1.0 + 1.0e-9;
  }
  Refused(faulty, "M-orthonormal");
  faulty = entry;
  faulty.responses[1].Q[1] += 1.0e-11 * LargestMagnitude(faulty.responses[1].Q);
  Refused(faulty, "not symmetric");
  faulty = entry;
  *faulty.responses[2].check_energy *= 1.0 + 1.0e-8;
  Refused(faulty, "CHECK source reads");
  faulty = entry;
  faulty.row_group[lift] = 2;
  Refused(faulty, "group 1 has 0 lifts");
  faulty = entry;
  faulty.check_combination.resize(R - 1);
  Refused(faulty, "not over the rows");
  faulty = entry;
  faulty.cells[7] = static_cast<int>(n);
  Refused(faulty, "names vertex");
  faulty = entry;
  faulty.rows[mode * n + free_vertex] = std::numeric_limits<double>::quiet_NaN();
  Refused(faulty, "not finite");
  faulty = entry;
  faulty.X[0] = std::numeric_limits<double>::infinity();
  Refused(faulty, "not finite");
  faulty = entry;
  faulty.responses[0].Q[0] = std::numeric_limits<double>::quiet_NaN();
  Refused(faulty, "not a finite matrix");
}

TEST_CASE("IdentificationV2 application: the CHECK sources and a common shift (T17-a)",
          "[identificationv2][Serial]")
{
  // The trace of each stored CHECK combination c (round 6 keeps CHECK and CHECK2, both with
  // a lift where the entry has one), fed as its exact load b = M w with its own conductor
  // potentials, returns a = c, and a^T Q a of each slot and type reads Palace's energy of
  // that source; a common shift of 0.37 V of the trace and of every conductor moves no
  // amplitude. The amplitudes' bar is the note's 1e-14 (the vertex form, ruling P7-R23); an
  // energy's is 1e-9 of it plus the room the amplitudes' round-off leaves it (EnergyRoom: a
  // source almost empty in a slot moves by more than 1e-9 of itself), beside c^T Q c
  // against it at 1e-9 (the route's known answer).
  for (const auto &file : kEntryFiles)
  {
    const auto test = LoadEntry(DataDir() / file);
    const auto &entry = test.entry;
    const auto prepared = PrepareStoredEntry(entry);
    REQUIRE(prepared.accepted);
    for (const int source : {1, 2})
    {
      CAPTURE(file, source);
      const auto &c = (source == 1) ? entry.check_combination : test.check2_combination;
      const auto w = Combination(entry, c);
      const auto a = ProjectWallLoad(entry, prepared, WallMassProduct(entry, w),
                                     CombinationPotentials(entry, prepared, c, 0.0));
      CAPTURE(LargestDifference(a, c));
      CHECK(LargestDifference(a, c) <= 1.0e-14);
      auto shifted = w;
      for (double &x : shifted)
      {
        x += 0.37;
      }
      const auto a_shifted =
          ProjectWallLoad(entry, prepared, WallMassProduct(entry, shifted),
                          CombinationPotentials(entry, prepared, c, 0.37));
      CAPTURE(LargestDifference(a_shifted, a));
      CHECK(LargestDifference(a_shifted, a) <= 1.0e-14);
      for (std::size_t p = 0; p < entry.responses.size(); p++)
      {
        const auto &response = entry.responses[p];
        const double stored =
            (source == 1) ? *response.check_energy : test.check2_energy[p];
        const int slot[1] = {response.slot};
        double energy = 0.0;
        for (const auto &typed : OwnedSlotEnergies(entry, a, slot))
        {
          energy += (typed.type == response.type) ? typed.energy : 0.0;
        }
        CAPTURE(response.slot, response.type, energy, stored);
        CHECK(std::abs(ResponseEnergy(response.Q, c) - stored) <=
              1.0e-9 * std::abs(stored));
        CHECK(std::abs(energy - stored) <=
              1.0e-9 * std::abs(stored) + EnergyRoom(response.Q, a, c));
      }
    }
  }
}

TEST_CASE("IdentificationV2 application: V_ref = 0 reads the plain form exactly (T17-c)",
          "[identificationv2][Serial]")
{
  // With the reference conductor at 0 V the gauge's terms vanish exactly: the amplitudes
  // are those of the plain form alpha_k = V_k, beta = Z^T (b - sum_k V_k M l_k) over the
  // free vertices, bit for bit.
  // And route6's nodal route of round 6 (its amplitudes a1 of the member) is the core's L2
  // form fed b = M v~, v~ = the member's vertex samples with the contacts at their
  // conductors' potentials (design note 4.2: the identity), within the route's own bar.
  for (const auto &file : kEntryFiles)
  {
    const auto test = LoadEntry(DataDir() / file);
    const auto &entry = test.entry;
    const auto prepared = PrepareStoredEntry(entry);
    REQUIRE(prepared.accepted);
    const std::size_t n = entry.group.size(), K = prepared.mode_row.size();
    std::vector<double> b(n), potentials(entry.groups, 0.0);
    for (std::size_t i = 0; i < n; i++)
    {
      b[i] = std::sin(0.37 * static_cast<double>(i)) * 1.0e-3;
    }
    for (int g = 1; g < entry.groups; g++)
    {
      potentials[g] = 0.5 * g;
    }
    const auto a = ProjectWallLoad(entry, prepared, b, potentials);
    std::vector<double> plain(entry.row_kind.size(), 0.0);
    for (int g = 1; g < entry.groups; g++)
    {
      plain[prepared.lift_row[g]] = potentials[g];
    }
    for (std::size_t m = 0; m < K; m++)
    {
      double beta = 0.0;
      for (std::size_t i = 0; i < n; i++)
      {
        double x = b[i];
        for (int g = 1; g < entry.groups; g++)
        {
          x -= potentials[g] * prepared.mass_lift[n * (g - 1) + i];
        }
        beta += (entry.group[i] < 0) ? entry.rows[prepared.mode_row[m] * n + i] * x : 0.0;
      }
      plain[prepared.mode_row[m]] = beta;
    }
    CHECK(a == plain);
    for (const int member : Integers(test.arrays, "members"))
    {
      const std::string key = "m" + std::to_string(member) + "_";
      const auto potential = Values(test.arrays, key + "potential");
      if (potential.front() != 0.0)
      {
        continue;  // the members at V_ref != 0: the next case
      }
      CAPTURE(file, member);
      const auto a_route = Values(test.arrays, key + "a_route6");
      const auto a_core = ProjectWallLoad(
          entry, prepared, WallMassProduct(entry, Values(test.arrays, key + "Vt")),
          potential);
      CHECK(LargestDifference(a_core, a_route) <= 1.0e-9 * LargestMagnitude(a_route));
    }
  }
}

TEST_CASE(
    "IdentificationV2 application: the offline reference's loads (drive3.py, form (ii))",
    "[identificationv2][Serial]")
{
  // Per member of the test data (V_ref 0 and 1 V; 1, 2 and 3 groups): drive3.py's form (ii)
  // load (one 7-point rule a stored triangle, on round 6's bm field) and conductor
  // potentials give the core's amplitudes and energies; drive3 solved M_ff c_f = b_f - M_fc
  // c_c and projected (no K-vectors): the same algebra, to round-off. The nodal route6 the
  // same way.
  for (const auto &file : kEntryFiles)
  {
    const auto test = LoadEntry(DataDir() / file);
    const auto &entry = test.entry;
    const auto prepared = PrepareStoredEntry(entry);
    REQUIRE(prepared.accepted);
    const double vinc = Values(test.arrays, "vinc").front();
    for (const int member : Integers(test.arrays, "members"))
    {
      CAPTURE(file, member);
      const std::string key = "m" + std::to_string(member) + "_";
      const auto potential = Values(test.arrays, key + "potential");
      const auto a =
          ProjectWallLoad(entry, prepared, Values(test.arrays, key + "b"), potential);
      const auto a_drive3 = Values(test.arrays, key + "a_drive3");
      const double scale = LargestMagnitude(a_drive3);
      CHECK(LargestDifference(a, a_drive3) / scale <= 1.0e-12);
      const auto slots = Integers(test.arrays, key + "slots");
      const auto energies = OwnedSlotEnergies(entry, a, slots);
      const auto E_drive3 = Values(test.arrays, key + "E_drive3");
      REQUIRE(energies.size() == 3);
      for (std::size_t t = 0; t < 3; t++)
      {
        CAPTURE(energies[t].type);
        CHECK(std::abs(energies[t].energy * vinc * vinc / E_drive3[t] - 1.0) <= 1.0e-12);
      }
      const auto a_route = Values(test.arrays, key + "a_route6");
      const auto a_nodal = ProjectWallLoad(
          entry, prepared, WallMassProduct(entry, Values(test.arrays, key + "Vt")),
          potential);
      CHECK(LargestDifference(a_nodal, a_route) / LargestMagnitude(a_route) <= 1.0e-12);
    }
  }
}

TEST_CASE("IdentificationV2 application: a non-zero reference with a lift (T17-e)",
          "[identificationv2][Serial]")
{
  // G-U8, planted on the stored 2-group and 3-group entries: g = V_ref + sum_k alpha_k l_k
  // + sum_m beta_m psi_m with V_ref = 0.37 V, alpha = (-1.0, 0.5), beta fixed and spread,
  // given as point values at each stored triangle's 7-point rule (the ruled form (ii);
  // exact for a P1 g). The core returns a = (alpha, beta), and a^T Q a per slot and type.
  const double s15 = std::sqrt(15.0);
  const double a1 = (6.0 - s15) / 21.0, b1 = (9.0 + 2.0 * s15) / 21.0;
  const double a2 = (6.0 + s15) / 21.0, b2 = (9.0 - 2.0 * s15) / 21.0;
  const double w1 = (155.0 - s15) / 1200.0, w2 = (155.0 + s15) / 1200.0, third = 1.0 / 3.0;
  const double rule[7][4] = {{third, third, third, 9.0 / 40.0},
                             {a1, a1, b1, w1},
                             {a1, b1, a1, w1},
                             {b1, a1, a1, w1},
                             {a2, a2, b2, w2},
                             {a2, b2, a2, w2},
                             {b2, a2, a2, w2}};
  for (const auto &file : {kEntryFiles[1], kEntryFiles[2]})
  {
    CAPTURE(file);
    const auto test = LoadEntry(DataDir() / file);
    const auto &entry = test.entry;
    const auto prepared = PrepareStoredEntry(entry);
    REQUIRE(prepared.accepted);
    const std::size_t n = entry.group.size();
    const double reference = 0.37, alpha[2] = {-1.0, 0.5};
    std::vector<double> planted(entry.row_kind.size(), 0.0),
        potentials(entry.groups, reference);
    for (int g = 1; g < entry.groups; g++)
    {
      planted[prepared.lift_row[g]] = alpha[g - 1];
      potentials[g] += alpha[g - 1];
    }
    for (std::size_t m = 0; m < prepared.mode_row.size(); m++)
    {
      planted[prepared.mode_row[m]] = std::sin(1.3 * static_cast<double>(m) + 0.2);
    }
    auto g = Combination(entry, planted);
    for (double &x : g)
    {
      x += reference;
    }
    std::vector<double> b(n, 0.0);
    for (std::size_t c = 0; c < entry.cells.size() / 3; c++)
    {
      const int *id = &entry.cells[3 * c];
      const double *p0 = &entry.X[3 * id[0]], *p1 = &entry.X[3 * id[1]],
                   *p2 = &entry.X[3 * id[2]];
      const double u[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
      const double v[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
      const double cross[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                               u[0] * v[1] - u[1] * v[0]};
      const double area =
          0.5 * std::sqrt(cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]);
      for (const auto &point : rule)
      {
        const double value =
            point[0] * g[id[0]] + point[1] * g[id[1]] + point[2] * g[id[2]];
        for (int k = 0; k < 3; k++)
        {
          b[id[k]] += area * point[3] * value * point[k];
        }
      }
    }
    const auto a = ProjectWallLoad(entry, prepared, b, potentials);
    // a = (alpha, beta) to the note's 1e-14 (14.2; the vertex form, ruling P7-R23).
    for (int g = 1; g < entry.groups; g++)
    {
      CHECK(std::abs(a[prepared.lift_row[g]] - planted[prepared.lift_row[g]]) <= 1.0e-14);
    }
    CAPTURE(LargestDifference(a, planted));
    CHECK(LargestDifference(a, planted) <= 1.0e-14);
    for (const auto &response : entry.responses)
    {
      const int slot[1] = {response.slot};
      double energy = 0.0;
      for (const auto &typed : OwnedSlotEnergies(entry, a, slot))
      {
        energy += (typed.type == response.type) ? typed.energy : 0.0;
      }
      const double want = ResponseEnergy(response.Q, planted);
      CAPTURE(response.slot, response.type, energy, want);
      CHECK(std::abs(energy - want) <= 1.0e-12 * std::abs(want));
    }
  }
}

TEST_CASE("IdentificationV2 application: planted graded walls of 1 to 4 groups (T17-a, -e)",
          "[identificationv2][Serial]")
{
  // The review's kind of trace (ruling P7-R23): on planted walls of 1 to 4 groups (the
  // reference group without a contact, lift and mode rows interleaved) a trace g = V_ref +
  // sum_k alpha_k l_k + sum_m beta_m psi_m with V_ref in [-1, 1], fed as its exact load
  // b = M g with its conductors' potentials, returns a = (alpha, beta) to the note's 1e-14.
  for (int groups = 1; groups <= 4; groups++)
  {
    const auto entry = PlantedWall(groups, 12);
    const auto prepared = PrepareStoredEntry(entry);
    CAPTURE(groups, prepared.refusal);
    REQUIRE(prepared.accepted);
    for (int trace = 0; trace < 3; trace++)
    {
      const double reference = std::sin(1.7 * trace + 0.4 * groups);
      std::vector<double> c(entry.row_kind.size()), potentials(groups, reference);
      for (std::size_t r = 0; r < c.size(); r++)
      {
        c[r] = std::cos(2.3 * static_cast<double>(r) + 0.9 * trace + groups);
        potentials[std::max(entry.row_group[r], 0)] +=
            (entry.row_group[r] > 0) ? c[r] : 0.0;
      }
      auto g = Combination(entry, c);
      for (double &x : g)
      {
        x += reference;
      }
      const auto a =
          ProjectWallLoad(entry, prepared, WallMassProduct(entry, g), potentials);
      CAPTURE(trace, reference, LargestDifference(a, c));
      CHECK(LargestDifference(a, c) <= 1.0e-14);
    }
  }
}

TEST_CASE("IdentificationV2 application: the section form on a planted closed polyline",
          "[identificationv2][Serial]")
{
  // Code review MINOR-7: wall dimension 1 (a section's closed polyline; the 1D P1 mass
  // |S| / 6 (1 + delta)). 1^T M 1 is the perimeter; a trace g = V_ref + alpha l + sum_m
  // beta_m psi_m (V_ref = 0.37 V, 6 modes) fed as b = M g returns a = (alpha, beta) to the
  // note's 1e-14 and its energy a^T Q a over a planted SPD Q; the at-load checks hold.
  auto entry = PlantedSection();
  const std::size_t n = entry.group.size(), R = 7;
  for (const auto &mode : PlantedModes(entry, R - 1, 0.25))
  {
    entry.rows.insert(entry.rows.end(), mode.begin(), mode.end());
  }
  entry.row_kind.assign(R, StoredRowKind::kMode);
  entry.row_kind[0] = StoredRowKind::kLift;
  entry.row_group.assign(R, -1);
  entry.row_group[0] = 1;
  std::vector<double> Q(R * R, 0.0), c(R);
  for (std::size_t i = 0; i < R; i++)
  {
    c[i] = (i == 0) ? -0.8 : std::cos(0.9 * static_cast<double>(i) + 0.1);
    for (std::size_t j = 0; j < R; j++)
    {
      for (std::size_t k = 0; k < R; k++)
      {
        Q[i * R + j] +=
            std::sin(1.1 * static_cast<double>(k) + 0.7 * static_cast<double>(i)) *
            std::sin(1.1 * static_cast<double>(k) + 0.7 * static_cast<double>(j));
      }
      Q[i * R + j] += (i == j) ? 0.5 : 0.0;
    }
  }
  entry.check_combination = c;
  entry.responses = {{0, "SA", Q, ResponseEnergy(Q, c)}};
  const auto prepared = PrepareStoredEntry(entry);
  CAPTURE(prepared.refusal);
  REQUIRE(prepared.accepted);
  double perimeter = 0.0;
  for (const double x : WallMassProduct(entry, std::vector<double>(n, 1.0)))
  {
    perimeter += x;
  }
  CHECK(std::abs(perimeter - 6.0) <= 1.0e-15);
  auto g = Combination(entry, c);
  for (double &x : g)
  {
    x += 0.37;
  }
  const std::vector<double> potentials = {0.37, 0.37 + c[0]};
  const auto a = ProjectWallLoad(entry, prepared, WallMassProduct(entry, g), potentials);
  CAPTURE(LargestDifference(a, c));
  CHECK(LargestDifference(a, c) <= 1.0e-14);
  const int slot[1] = {0};
  const auto energies = OwnedSlotEnergies(entry, a, slot);
  REQUIRE(energies.size() == 1);
  CHECK(std::abs(energies[0].energy - ResponseEnergy(Q, c)) <= EnergyRoom(Q, a, c));
  auto faulty = entry;
  faulty.rows[n + 3] = 1.0e-300;  // the first mode on contact knot 3
  CHECK(PrepareStoredEntry(faulty).refusal.find("on contact vertex") != std::string::npos);
  faulty = entry;
  for (std::size_t i = 0; i < n; i++)
  {
    faulty.rows[2 * n + i] *= 1.0 + 1.0e-9;
  }
  CHECK(PrepareStoredEntry(faulty).refusal.find("M-orthonormal") != std::string::npos);
}

TEST_CASE("IdentificationV2 application: a corner member's sub-slots (G-R6)",
          "[identificationv2][Serial]")
{
  // Design note 21 (Q18 (A)): the representative's stretch (um) bends at (10, 0, 0);
  // sub-slot 0 is (0, 0, 0)-(4, 0, 0), sub-slot 1 is (4, 0, 0)-(10, 0, 0)-(10, 3, 0); t =
  // 0.02 R.
  auto test = LoadEntry(DataDir() / kEntryFiles[0]);
  auto &entry = test.entry;
  entry.sub_slots = {{0, {0.0, 0.0, 0.0, 4.0, 0.0, 0.0}},
                     {1, {4.0, 0.0, 0.0, 10.0, 0.0, 0.0, 10.0, 3.0, 0.0}}};
  const auto prepared = PrepareStoredEntry(entry);
  REQUIRE(prepared.accepted);
  const double t = 0.02 * 1.9;
  const auto Stretch = [](double begin, double end, double z)
  { return std::vector<double>{4.0 + begin, 0.0, z, 10.0, 0.0, z, 10.0, 3.0 + end, z}; };
  // The member 0.5 t off its representative: its sub-slot unchanged. THE IDENTITY: two such
  // members, one along each sub-slot, are served no sub-slot twice, and their energies sum
  // to the representative's over all its slots (to 1e-12, per type).
  const auto near = AssignSubSlots(entry, Stretch(0.0, 0.0, 0.5 * t), t);
  CHECK(near.slots == std::vector<int>{1});
  CHECK_FALSE(near.to_fallback);
  CHECK(std::max({near.uncovered, near.excess[0], near.excess[1]}) <= 1.0e-12);
  const auto first =
      AssignSubSlots(entry, std::vector<double>{0.0, 0.0, 0.5 * t, 4.0, 0.0, 0.5 * t}, t);
  CHECK(first.slots == std::vector<int>{0});
  CHECK_FALSE(first.to_fallback);
  std::vector<double> a(entry.row_kind.size());
  for (std::size_t r = 0; r < a.size(); r++)
  {
    a[r] = std::cos(0.7 * static_cast<double>(r));
  }
  const int all[2] = {0, 1};
  const auto one = OwnedSlotEnergies(entry, a, first.slots);
  const auto other = OwnedSlotEnergies(entry, a, near.slots);
  const auto representative = OwnedSlotEnergies(entry, a, all);
  REQUIRE(one.size() == representative.size());
  REQUIRE(other.size() == representative.size());
  for (std::size_t k = 0; k < representative.size(); k++)
  {
    CHECK(one[k].type == representative[k].type);
    CHECK(std::abs(one[k].energy + other[k].energy - representative[k].energy) <=
          1.0e-12 * std::abs(representative[k].energy));
  }
  // The tolerance pinned: a member 0.99 t off normal keeps its sub-slot; 1.5 t off, none.
  const auto inside = AssignSubSlots(entry, Stretch(0.0, 0.0, 0.99 * t), t);
  CHECK(inside.slots == std::vector<int>{1});
  CHECK_FALSE(inside.to_fallback);
  const auto outside = AssignSubSlots(entry, Stretch(0.0, 0.0, 1.5 * t), t);
  CHECK(outside.slots.empty());
  CHECK(outside.to_fallback);
  // An end 1.5 t short of the sub-slots: kept, the excess read; 3 t beyond them: SLOTS,
  // from either sense of the stretch; 3 t off the representative: no sub-slot, SLOTS; a
  // stretch over both sub-slots: both, in their order along it.
  const auto short_end = AssignSubSlots(entry, Stretch(1.5 * t, 0.0, 0.0), t);
  CHECK(short_end.slots == std::vector<int>{1});
  CHECK_FALSE(short_end.to_fallback);
  CHECK(std::abs(short_end.excess[0] - 1.5 * t) <= 1.0e-12);
  CHECK(short_end.uncovered <= 1.0e-12);
  const auto long_end = AssignSubSlots(entry, Stretch(0.0, 3.0 * t, 0.0), t);
  CHECK(long_end.slots == std::vector<int>{1});
  CHECK(long_end.to_fallback);
  CHECK(std::abs(long_end.uncovered - 3.0 * t) <= 1.0e-12);
  const std::vector<double> reversed = {10.0, 3.0 + 3.0 * t, 0.0, 10.0, 0.0,
                                        0.0,  4.0,           0.0, 0.0};
  const auto long_reversed = AssignSubSlots(entry, reversed, t);
  CHECK(long_reversed.to_fallback);
  CHECK(std::abs(long_reversed.uncovered - 3.0 * t) <= 1.0e-12);
  const auto far = AssignSubSlots(entry, Stretch(0.0, 0.0, 3.0 * t), t);
  CHECK(far.slots.empty());
  CHECK(far.to_fallback);
  const auto both = AssignSubSlots(
      entry, std::vector<double>{0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 10.0, 3.0, 0.0}, t);
  CHECK(both.slots == std::vector<int>{0, 1});
  CHECK_FALSE(both.to_fallback);
  CHECK(std::string(kSubSlotRefusalReason) == "SLOTS");
}

TEST_CASE("IdentificationV2 application: a member's cover chained by geometry (G-R6)",
          "[identificationv2][Serial]")
{
  // Ruling P7-R24: the cover reads no stored order. A straight 9-um stretch, 3-um
  // sub-slots, t = 0.02 R. Stored out of the stretch's order, one in the other sense: all
  // three, in their order along the stretch, nothing uncovered, no excess.
  auto test = LoadEntry(DataDir() / kEntryFiles[0]);
  auto &entry = test.entry;
  const double t = 0.02 * 1.9;
  const std::vector<double> stretch = {0.0, 0.0, 0.0, 9.0, 0.0, 0.0};
  const auto Piece = [](double from, double to)
  { return std::vector<double>{from, 0.0, 0.0, to, 0.0, 0.0}; };
  entry.sub_slots = {{7, Piece(6.0, 9.0)}, {3, Piece(3.0, 0.0)}, {5, Piece(3.0, 6.0)}};
  REQUIRE(PrepareStoredEntry(entry).accepted);
  const auto shuffled = AssignSubSlots(entry, stretch, t);
  CHECK(shuffled.slots == std::vector<int>{3, 5, 7});
  CHECK_FALSE(shuffled.to_fallback);
  CHECK(std::max({shuffled.uncovered, shuffled.excess[0], shuffled.excess[1]}) <= 1.0e-12);
  // W4d: each assigned sub-slot's span, aligned with `slots`; a point's sub-slot is the
  // first closed span holding its place (the shared end 3: sub-slot 3's), none in a gap
  // (where CoveredOnStretch is false too).
  REQUIRE(shuffled.spans.size() == 3);
  for (std::size_t i = 0; i < 3; i++)
  {
    CHECK(std::abs(shuffled.spans[i][0] - 3.0 * double(i)) <= 1.0e-12);
    CHECK(std::abs(shuffled.spans[i][1] - 3.0 * double(i + 1)) <= 1.0e-12);
  }
  const std::vector<std::vector<double>> line = {stretch};
  const std::vector<std::vector<std::array<double, 2>>> spans = {shuffled.spans},
                                                        gapped = {{shuffled.spans[0],
                                                                   shuffled.spans[2]}};
  const double p0[3] = {1.0, 0.4, 0.0}, p1[3] = {3.0, -0.2, 0.0}, p2[3] = {7.5, 0.0, 0.0},
               p3[3] = {4.5, 0.1, 0.0};
  CHECK(SpanOnStretch(line, spans, p0) == std::array<std::int64_t, 2>{0, 0});
  CHECK(SpanOnStretch(line, spans, p1) == std::array<std::int64_t, 2>{0, 0});
  CHECK(SpanOnStretch(line, spans, p2) == std::array<std::int64_t, 2>{0, 2});
  CHECK(SpanOnStretch(line, gapped, p3) == std::array<std::int64_t, 2>{0, -1});
  CHECK_FALSE(CoveredOnStretch(line, {{{0.0, 3.0}, {6.0, 9.0}}}, p3));
  CHECK_THROWS_AS(SpanOnStretch(line, {}, p0), std::invalid_argument);
  // An interior gap between two sub-slots: 1.5 t uncovered is printed and kept; 3 t SLOTS.
  for (const double gap : {1.5, 3.0})
  {
    entry.sub_slots = {{3, Piece(0.0, 4.5 - 0.5 * gap * t)},
                       {5, Piece(9.0, 4.5 + 0.5 * gap * t)}};
    const auto gapped = AssignSubSlots(entry, stretch, t);
    CAPTURE(gap, gapped.uncovered);
    CHECK(gapped.slots == std::vector<int>{3, 5});
    CHECK(std::abs(gapped.uncovered - gap * t) <= 1.0e-12);
    CHECK(gapped.to_fallback == (gap > kSubSlotEndBound));
  }
  // A missing sub-slot, the middle one or the last: its 3 um uncovered, SLOTS.
  for (const auto &kept : {std::vector<int>{3, 7}, std::vector<int>{3, 5}})
  {
    entry.sub_slots.clear();
    for (const int slot : {7, 5, 3})
    {
      if (std::find(kept.begin(), kept.end(), slot) != kept.end())
      {
        entry.sub_slots.push_back({slot, Piece(1.5 * (slot - 3), 1.5 * (slot - 1))});
      }
    }
    const auto missing = AssignSubSlots(entry, stretch, t);
    CAPTURE(kept, missing.uncovered);
    CHECK(missing.slots == kept);
    CHECK(std::abs(missing.uncovered - 3.0) <= 1.0e-12);
    CHECK(missing.to_fallback);
  }
}

TEST_CASE("IdentificationV2 application battery on the end-to-end records (T17-b, T17-d)",
          "[identificationv2][Serial]")
{
  // The lane's battery (p7_2_battery_export.py): lib10/ holds every stored entry of rounds
  // 4-5 with its ladder samples s4-s6 (contacts at route5's conductor potentials), route5's
  // route_J and relproj10's relative_J; r6/ every stored entry of round 6 with CHECK and
  // CHECK2. T17-b: the core fed b = M v~ reads route5's energies within 1e-12 (and
  // relproj10's); T17-d: c^T Q c of each CHECK source against Palace's energy of it within
  // 1e-9 (route6.known_answers' bar), the core's projection of its trace returning c within
  // the note's 1e-14, and its energy through the core within its room (T17-a).
  const char *dir = std::getenv("PALACE_IDV2_P7_BATTERY");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_P7_BATTERY to the battery's directory (lib10/, r6/) to run it");
  }
  std::size_t entries = 0, cells = 0, refused = 0;
  double worst_route = 0.0, worst_relproj = 0.0, worst_check = 0.0, worst_a = 0.0,
         worst_room = 0.0;
  for (const auto &item : fs::directory_iterator(fs::path(dir) / "lib10"))
  {
    const auto test = LoadEntry(item.path());
    const auto prepared = PrepareStoredEntry(test.entry);
    CAPTURE(item.path().string(), prepared.refusal);
    CHECK(prepared.accepted);
    if (!prepared.accepted)
    {
      refused++;
      continue;
    }
    const auto &entry = test.entry;
    const auto potential = Values(test.arrays, "potential");
    const auto route = Values(test.arrays, "route_J");
    const bool relproj = test.arrays.count("relproj_J") > 0;
    const auto relative =
        relproj ? Values(test.arrays, "relproj_J") : std::vector<double>();
    for (int level = 0; level < 3; level++)
    {
      const auto b =
          WallMassProduct(entry, Values(test.arrays, "Vt_" + std::to_string(level)));
      const auto a = ProjectWallLoad(entry, prepared, b, potential);
      for (std::size_t p = 0; p < entry.responses.size(); p++, cells++)
      {
        const double energy = ResponseEnergy(entry.responses[p].Q, a);
        const double want = route[3 * p + level];
        const double off = (want != 0.0) ? std::abs(energy / want - 1.0) : std::abs(energy);
        worst_route = std::max(worst_route, off);
        CHECK(off <= 1.0e-12);
        if (relproj)
        {
          const double r = relative[3 * p + level];
          worst_relproj = std::max(worst_relproj, (r != 0.0) ? std::abs(energy / r - 1.0)
                                                             : std::abs(energy));
        }
      }
    }
    entries++;
  }
  for (const auto &item : fs::directory_iterator(fs::path(dir) / "r6"))
  {
    const auto test = LoadEntry(item.path());
    const auto &entry = test.entry;
    const auto prepared = PrepareStoredEntry(entry);
    CAPTURE(item.path().string(), prepared.refusal);
    CHECK(prepared.accepted);
    if (!prepared.accepted)
    {
      refused++;
      continue;
    }
    for (const int source : {1, 2})
    {
      const auto &c = (source == 1) ? entry.check_combination : test.check2_combination;
      const auto a =
          ProjectWallLoad(entry, prepared, WallMassProduct(entry, Combination(entry, c)),
                          CombinationPotentials(entry, prepared, c, 0.0));
      worst_a = std::max(worst_a, LargestDifference(a, c));
      for (std::size_t p = 0; p < entry.responses.size(); p++, cells++)
      {
        const auto &Q = entry.responses[p].Q;
        const double stored =
            (source == 1) ? *entry.responses[p].check_energy : test.check2_energy[p];
        const double known = std::abs(ResponseEnergy(Q, c) - stored) / std::abs(stored);
        worst_check = std::max(worst_check, known);
        CHECK(known <= 1.0e-9);
        const double room = 1.0e-9 * std::abs(stored) + EnergyRoom(Q, a, c);
        worst_room = std::max(worst_room, std::abs(ResponseEnergy(Q, a) - stored) / room);
      }
    }
    entries++;
  }
  CHECK(refused == 0);
  CHECK(worst_relproj <= 1.0e-12);
  CHECK(worst_a <= 1.0e-14);
  CHECK(worst_room <= 1.0);
  std::printf(
      "IDENTIFICATION v2 P7 BATTERY: %zu entries, %zu cells, %zu refused; route5 (T17-b) "
      "%.2e, relproj10 %.2e, CHECK / CHECK2 c^T Q c (T17-d) %.2e, |a - c| "
      "%.2e, "
      "energy through the core / its room %.2e\n",
      entries, cells, refused, worst_route, worst_relproj, worst_check, worst_a,
      worst_room);
}

TEST_CASE(
    "IdentificationV2 application: THE COVERED INTERVALS of a member's sub-slots and a "
    "point's place on its stretch (P7-R72)",
    "[identificationv2][Serial]")
{
  // A straight stretch (um) from (-1, 0, 0) to (14, 0, 0); sub-slots 0 (0-4), 3 (4.5-6.5)
  // and 2 (6-8) along it: their spans 1-5, 5.5-7.5 and 7-9 merge to [1, 5] and [5.5, 9];
  // UNCOVERED 15 - 7.5. The union is what a foot is read against: IN inside it (closed
  // ends), OWN-STRETCH in the gap and beyond the last span.
  auto test = LoadEntry(DataDir() / kEntryFiles[0]);
  auto &entry = test.entry;
  entry.sub_slots = {{0, {0.0, 0.0, 0.0, 4.0, 0.0, 0.0}},
                     {3, {4.5, 0.0, 0.0, 6.5, 0.0, 0.0}},
                     {2, {6.0, 0.0, 0.0, 8.0, 0.0, 0.0}}};
  const double t = 0.02 * 1.9;
  const std::vector<double> line = {-1.0, 0.0, 0.0, 14.0, 0.0, 0.0};
  const auto a = AssignSubSlots(entry, line, t);
  CHECK(a.slots == std::vector<int>{0, 3, 2});
  REQUIRE(a.covered.size() == 2);
  const auto near = [](double x, double y) { return std::abs(x - y) <= 1.0e-12; };
  CHECK((near(a.covered[0][0], 1.0) && near(a.covered[0][1], 5.0)));
  CHECK((near(a.covered[1][0], 5.5) && near(a.covered[1][1], 9.0)));
  CHECK(near(a.uncovered, 7.5));
  // No sub-slot within t: nothing covered, the whole stretch uncovered.
  const auto far =
      AssignSubSlots(entry, std::vector<double>{0.0, 5.0, 0.0, 3.0, 5.0, 0.0}, t);
  CHECK(far.covered.empty());
  CHECK(far.to_fallback);
  // A point's place: its nearest polyline and arclength there.
  const std::vector<std::vector<double>> one = {line};
  const std::vector<std::vector<std::array<double, 2>>> cover = {a.covered};
  const auto In = [&](double x, double y)
  {
    const double p[3] = {x, y, 0.0};
    return CoveredOnStretch(one, cover, p);
  };
  CHECK(In(2.0, 0.01));
  CHECK(In(0.0, 0.0));        // along 1: the interval's closed end
  CHECK(In(4.0, -0.3));       // along 5
  CHECK_FALSE(In(4.2, 0.0));  // along 5.2: the gap
  CHECK(In(4.5, 0.0));        // along 5.5
  CHECK_FALSE(In(13.0, 0.0));
  CHECK_FALSE(In(-1.0, 0.0));  // along 0: before the first span
  // Two polylines: the nearer one's cover is read (the second covers nothing).
  const std::vector<std::vector<double>> two = {line, {0.0, 5.0, 0.0, 3.0, 5.0, 0.0}};
  const std::vector<std::vector<std::array<double, 2>>> covers = {a.covered, {}};
  const double upper[3] = {1.0, 4.9, 0.0}, lower[3] = {1.0, 0.2, 0.0};
  CHECK_FALSE(CoveredOnStretch(two, covers, upper));
  CHECK(CoveredOnStretch(two, covers, lower));
  CHECK_THROWS_AS(CoveredOnStretch(two, cover, lower), std::invalid_argument);
}
