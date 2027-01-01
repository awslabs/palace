// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2servingplacing.hpp"

namespace palace
{
namespace
{

using namespace identv2;

// An owner key ordered by x (tier 0; P_min (x, 0, 0); direction e_x; metal side e_y; length
// 1).
owners::OwnerKey Key(double x)
{
  owners::OwnerKey key;
  key.p_min = {x, 0.0, 0.0};
  key.direction = {1.0, 0.0, 0.0};
  key.metal_side = {0.0, 1.0, 0.0};
  key.length = 1.0;
  return key;
}

std::vector<owners::OwnerKey> Keys(std::size_t n)
{
  std::vector<owners::OwnerKey> keys;
  for (std::size_t i = 0; i < n; i++)
  {
    keys.push_back(Key(static_cast<double>(i)));
  }
  return keys;
}

// Whether each owner holds a region: here wherever its thin energy is not 0.
std::vector<std::uint8_t> HeldWhereNotZero(const std::vector<double> &thin)
{
  std::vector<std::uint8_t> holds;
  for (const double x : thin)
  {
    holds.push_back((x != 0.0) ? 1 : 0);
  }
  return holds;
}

// One ranked Type (SA) with the owners' thin energies `sa` and the near-edge energy `near`.
PlacingTypes OneType(const std::vector<double> &sa, double near)
{
  PlacingTypes types;
  types.thin.assign(sa.size() * kServedTypes, 0.0);
  for (std::size_t o = 0; o < sa.size(); o++)
  {
    types.thin[o * kServedTypes] = sa[o];
  }
  types.holds = HeldWhereNotZero(types.thin);
  types.near_edge = {near, 0.0, 0.0};
  types.ranked = {true, false, false};
  return types;
}

}  // namespace

TEST_CASE("IdentificationV2 placing: the hash of a canonical key by known answer",
          "[identificationv2][Serial]")
{
  // An independent reference of the chained splitmix64 gives these words.
  CHECK(PlacingHash(Key(0.0)) == 0x0DA423E5D96489BBULL);
  CHECK(PlacingHash(Key(2.0)) == 0xEE3B115753F5C94CULL);
  CHECK(PlacingHash(Key(9.0)) == 0x14B8F8F14CF69380ULL);
  owners::OwnerKey moved = Key(2.0);
  moved.length = std::nextafter(1.0, 2.0);
  CHECK(PlacingHash(moved) != PlacingHash(Key(2.0)));
  moved = Key(2.0);
  moved.tier = 1;
  CHECK(PlacingHash(moved) != PlacingHash(Key(2.0)));
}

TEST_CASE("IdentificationV2 placing: the line keeps the shortest leading list, its <= and "
          "its ties by the canonical key",
          "[identificationv2][Serial]")
{
  const auto keys = Keys(5);
  const PlacingConstants c{0.25, 32, 0};
  // B by thin / 16: 8, 4, 2, 1, 1; the bar 0.25 x 16 = 4: the owners left after the
  // first two hold 2 + 1 + 1 = 4 <= 4: two kept.
  const auto two = PlaceByEnergy(keys, OneType({8, 4, 2, 1, 1}, 16), {}, {}, c);
  CHECK(two.whole == PlacedWhole::kNo);
  CHECK(two.kept == 2);
  CHECK(two.state[0] == Placed::kKept);
  CHECK(two.state[1] == Placed::kKept);
  CHECK(two.state[2] != Placed::kKept);
  CHECK(two.line_last_key == 4.0 / 16.0);
  CHECK(two.line_first_key == 2.0 / 16.0);
  // The bar 1.5: the line falls between the two owners of equal key B: the smaller
  // canonical key is kept.
  const PlacingConstants tie{1.5 / 16.0, 32, 0};
  const auto first = PlaceByEnergy(keys, OneType({8, 4, 2, 1, 1}, 16), {}, {}, tie);
  CHECK(first.kept == 4);
  CHECK(first.state[3] == Placed::kKept);
  CHECK(first.state[4] != Placed::kKept);
  auto swapped = keys;
  std::swap(swapped[3], swapped[4]);
  const auto second = PlaceByEnergy(swapped, OneType({8, 4, 2, 1, 1}, 16), {}, {}, tie);
  CHECK(second.state[3] != Placed::kKept);
  CHECK(second.state[4] == Placed::kKept);
}

TEST_CASE("IdentificationV2 placing: the sample by size, its floor and its hash by known "
          "answer",
          "[identificationv2][Serial]")
{
  // The bar 0.125 x 128 = 16 keeps owners 0 and 1 (the seven left hold 13). m = 2: n = 7
  // left, p = min(1, max(1 / 8, 3.5 B / the sum of B left)): owners 2, 3 p = 1; 4, 5 p =
  // 7 / 13; 7 p = 3.5 / 13; 6 and 8 (no thin energy) the floor 1 / 8. The hashes / 2^64 of
  // owners 4 to 8 (an independent reference): 0.6166, 0.3400, 0.6942, 0.3726, 0.1037.
  const auto keys = Keys(9);
  const PlacingConstants c{0.125, 2, 0};
  const auto placing =
      PlaceByEnergy(keys, OneType({64, 8, 4, 4, 2, 2, 0, 1, 0}, 128), {}, {}, c);
  const std::vector<Placed> expect = {Placed::kKept,    Placed::kKept, Placed::kSampled,
                                      Placed::kSampled, Placed::kNot,  Placed::kSampled,
                                      Placed::kNot,     Placed::kNot,  Placed::kSampled};
  CHECK(placing.state == expect);
  CHECK(placing.kept == 2);
  CHECK(placing.sampled == 4);
  CHECK(placing.not_placed == 3);
  CHECK(placing.p[2] == 1.0);
  CHECK(std::abs(placing.p[4] - 7.0 / 13.0) < 1e-15);
  CHECK(std::abs(placing.p[7] - 3.5 / 13.0) < 1e-15);
  CHECK(placing.p[6] == 0.125);
  CHECK(placing.p[8] == 0.125);
  CHECK(placing.thin_not_placed[0] == 3.0);
  CHECK(placing.thin_not_placed[1] == 0.0);
  // The nearest decision: owner 8, |0.1037 - 0.125|.
  CHECK(std::abs(placing.sample_margin - (0.125 - 0x1A89F419AD795849ULL / 0x1p64)) < 1e-15);
}

TEST_CASE("IdentificationV2 placing: the estimate D and its spread s by hand",
          "[identificationv2][Serial]")
{
  // Kept, sampled at 1 / 4 and 1 / 2, not placed, sampled at p = 1: only the two sampled
  // with p < 1 count. Column 0: D = 2 x 3 + (-1) x 1 = 5, s^2 = 4 x 0.75 / 0.0625 + 1 x 0.5
  // / 0.25 = 50. Column 1: D = 0.5 x 3 = 1.5, s^2 = 0.25 x 12 = 3.
  FieldPlacing placing;
  placing.state = {Placed::kKept, Placed::kSampled, Placed::kSampled, Placed::kNot,
                   Placed::kSampled};
  placing.p = {1.0, 0.25, 0.5, 0.3, 1.0};
  const std::vector<double> delta = {100, 9, 2, 0.5, -1, 0, 50, 9, 7, 9};
  const auto est = EstimateNotPlaced(placing, delta, 2);
  REQUIRE(est.size() == 2);
  CHECK(est[0].D == 5.0);
  CHECK(est[0].s == std::sqrt(50.0));
  CHECK(est[1].D == 1.5);
  CHECK(est[1].s == std::sqrt(3.0));
  CHECK((est[0].near_edge == 0.0 && est[1].near_edge == 0.0));  // the summary sets it
  CHECK_THROWS_AS(EstimateNotPlaced(placing, delta, 3), std::invalid_argument);
  CHECK(kPlacingIntervalMultiple == 5.0);
}

TEST_CASE("IdentificationV2 placing: below the count and where the key cannot rank every "
          "owner is kept",
          "[identificationv2][Serial]")
{
  const auto keys = Keys(5);
  const auto types = OneType({8, 4, 2, 1, 1}, 16);
  const auto at = PlaceByEnergy(keys, types, {}, {}, {0.25, 32, 5});
  CHECK(at.whole == PlacedWhole::kNo);
  CHECK(at.kept == 2);
  const auto below = PlaceByEnergy(keys, types, {}, {}, {0.25, 32, 6});
  CHECK(below.whole == PlacedWhole::kBelowCount);
  CHECK(below.kept == 5);
  CHECK(below.sampled + below.not_placed == 0);
  CHECK(std::all_of(below.p.begin(), below.p.end(), [](double p) { return p == 1.0; }));
  CHECK(PlaceByEnergy(keys, OneType({8, 4, 2, 1, 1}, 0), {}, {}, {0.25, 32, 0}).whole ==
        PlacedWhole::kCannotRank);
  CHECK(PlaceByEnergy(keys, OneType({0, 0, 0, 0, 0}, 16), {}, {}, {0.25, 32, 0}).whole ==
        PlacedWhole::kCannotRank);
  // A Type that is not ranked does not stop the rule, whatever its numbers.
  auto other = types;
  other.near_edge[1] = 0.0;
  other.thin[1] = 7.0;
  CHECK(PlaceByEnergy(keys, other, {}, {}, {0.25, 32, 0}).whole == PlacedWhole::kNo);
}

TEST_CASE(
    "IdentificationV2 placing: the line holds for every ranked Type; a box's own line "
    "and count; a target entry's own line keeps",
    "[identificationv2][Serial]")
{
  // SA [4, 0, 1, 0], MS [0, 4, 0, 1], both 5; the bar 0.2 x 5 = 1: B = 0.8, 0.8, 0.2, 0.2;
  // the owners left after two hold SA 1 and MS 1: two kept. With MS not ranked, B = 0.8,
  // 0, 0.2, 0: the line keeps owner 0 alone.
  const auto keys4 = Keys(4);
  PlacingTypes two;
  two.thin = {4, 0, 0, 0, 4, 0, 1, 0, 0, 0, 1, 0};
  two.holds = HeldWhereNotZero(two.thin);
  two.near_edge = {5, 5, 0};
  two.ranked = {true, true, false};
  const auto both = PlaceByEnergy(keys4, two, {}, {}, {0.2, 32, 0});
  CHECK(both.state[0] == Placed::kKept);
  CHECK(both.state[1] == Placed::kKept);
  CHECK(both.kept == 2);
  two.ranked = {true, false, false};
  const auto sa = PlaceByEnergy(keys4, two, {}, {}, {0.2, 32, 0});
  CHECK(sa.state[0] == Placed::kKept);
  CHECK(sa.kept == 1);
  // SA [8, 4, 2, 1, 0.5, 0.5], 16, the bar 4: owners 0 and 1 kept. Box 0: two owners hold
  // its thin energy, fewer than the count 3: both kept. Box 1: three owners, its bar 0.25 x
  // 8 = 2: owner 2 kept. Owner 3 is left alone (p = 1 / 4, its hash 0.6131): not placed
  // without the target entry; the entry's own line (its bar 0.25 x 1) keeps it.
  const auto keys6 = Keys(6);
  std::vector<PlacingColumn> boxes(2);
  boxes[0].thin = {0, 0, 0, 0, 0.5, 0.25};
  boxes[0].near_edge = 1.0;
  boxes[1].thin = {0, 0, 1, 1, 1, 0};
  boxes[1].near_edge = 8.0;
  std::vector<PlacingColumn> targets(1);
  targets[0].thin = {0, 0, 0, 1, 0, 0};
  targets[0].near_edge = 1.0;
  for (auto *c : {&boxes[0], &boxes[1], &targets[0]})
  {
    c->holds = HeldWhereNotZero(c->thin);
  }
  const auto types6 = OneType({8, 4, 2, 1, 0.5, 0.5}, 16);
  const auto alone = PlaceByEnergy(keys6, types6, boxes, {}, {0.25, 4, 3});
  const std::vector<Placed> expect = {Placed::kKept, Placed::kKept, Placed::kKept,
                                      Placed::kNot,  Placed::kKept, Placed::kKept};
  CHECK(alone.state == expect);
  CHECK(alone.p[3] == 0.25);
  CHECK(alone.thin_not_placed[0] == 1.0);
  REQUIRE(alone.box_thin_not_placed.size() == 2);
  CHECK(alone.box_thin_not_placed[0] == 0.0);
  CHECK(alone.box_thin_not_placed[1] == 1.0);
  CHECK(alone.target_kept.empty());
  const auto boxed = PlaceByEnergy(keys6, types6, boxes, targets, {0.25, 4, 3});
  CHECK(boxed.state == std::vector<Placed>(6, Placed::kKept));
  CHECK((boxed.kept == 6 && boxed.sampled == 0 && boxed.not_placed == 0));
  CHECK(boxed.p[3] == 1.0);
  CHECK(boxed.thin_not_placed[0] == 0.0);
  CHECK(boxed.box_thin_not_placed == std::vector<double>{0.0, 0.0});
  CHECK(boxed.target_kept == std::vector<std::uint8_t>{0, 0, 0, 1, 0, 0});
  CHECK(boxed.target_beyond_types == 1);
}

TEST_CASE("IdentificationV2 placing: the same sets whatever the owners' order; the "
          "arguments refused",
          "[identificationv2][Serial]")
{
  const std::size_t n = 500;
  std::uint64_t z = 12345;
  const auto next = [&z]()
  { return (z = z * 6364136223846793005ULL + 1442695040888963407ULL) >> 11; };
  PlacingTypes types;
  for (std::size_t i = 0; i < n * kServedTypes; i++)
  {
    const double x = static_cast<double>(next() % 1000000) / 1000.0;
    types.thin.push_back(x * x * x);
  }
  types.near_edge = {2e11, 2e11, 2e11};
  types.ranked = {true, true, true};
  std::vector<PlacingColumn> boxes(1);
  for (std::size_t o = 0; o < n; o++)
  {
    boxes[0].thin.push_back((o % 7 == 0) ? types.thin[o * kServedTypes] : 0.0);
  }
  boxes[0].near_edge = 4e10;
  types.holds = HeldWhereNotZero(types.thin);
  boxes[0].holds = HeldWhereNotZero(boxes[0].thin);
  const auto keys = Keys(n);
  const PlacingConstants c{0.01, 4, 0};
  const auto a = PlaceByEnergy(keys, types, boxes, {}, c);
  CHECK(a.sampled > 0);
  CHECK(a.not_placed > 0);
  // The owners in another order: owner o at position perm[o].
  std::vector<std::size_t> perm(n);
  for (std::size_t o = 0; o < n; o++)
  {
    perm[o] = (n - 1 - o + 137) % n;
  }
  PlacingTypes shuffled = types;
  std::vector<PlacingColumn> sboxes = boxes;
  std::vector<owners::OwnerKey> skeys(keys);
  for (std::size_t o = 0; o < n; o++)
  {
    std::copy_n(types.thin.begin() + o * kServedTypes, kServedTypes,
                shuffled.thin.begin() + perm[o] * kServedTypes);
    std::copy_n(types.holds.begin() + o * kServedTypes, kServedTypes,
                shuffled.holds.begin() + perm[o] * kServedTypes);
    sboxes[0].thin[perm[o]] = boxes[0].thin[o];
    sboxes[0].holds[perm[o]] = boxes[0].holds[o];
    skeys[perm[o]] = keys[o];
  }
  const auto b = PlaceByEnergy(skeys, shuffled, sboxes, {}, c);
  bool same = a.kept == b.kept && a.sampled == b.sampled;
  for (std::size_t o = 0; o < n; o++)
  {
    same = same && a.state[o] == b.state[perm[o]] && a.p[o] == b.p[perm[o]];
  }
  CHECK(same);
  CHECK(a.thin_not_placed == b.thin_not_placed);
  CHECK(a.box_thin_not_placed == b.box_thin_not_placed);
  CHECK(a.line_last_key == b.line_last_key);
  // Refused: sizes, a non-finite energy, two equal keys, the constants.
  auto twice = keys;
  twice[1] = twice[0];
  CHECK_THROWS_AS(PlaceByEnergy(twice, types, {}, {}, c), std::invalid_argument);
  auto not_finite = types;
  not_finite.thin[4] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(PlaceByEnergy(keys, not_finite, {}, {}, c), std::invalid_argument);
  auto short_box = boxes;
  short_box[0].thin.pop_back();
  CHECK_THROWS_AS(PlaceByEnergy(keys, types, short_box, {}, c), std::invalid_argument);
  CHECK_THROWS_AS(PlaceByEnergy(keys, types, {}, {}, {1.0, 4, 0}), std::invalid_argument);
  CHECK_THROWS_AS(PlaceByEnergy(keys, types, {}, {}, {0.01, 0, 0}), std::invalid_argument);
  CHECK_THROWS_AS(PlaceByEnergy(keys, types, {}, {}, {0.01, 2048, 0}),
                  std::invalid_argument);
}

// A NEGATIVE THIN ENERGY (a ledger's signed sums leave a region a little below 0) ranks as
// 0 and stops nothing: owner 3's SA and box energies at -2^-5 give the decision of the same
// owner at 0 (line: owners 0-2 by the Type, 2 and 4 by the box); the thin energy not
// placed is the signed sum (binary fractions: exact).
TEST_CASE("IdentificationV2 placing: a negative thin energy ranks as 0 and stops nothing",
          "[identificationv2][Serial]")
{
  const std::vector<double> sa = {8.0, 4.0, 2.0, 0.0, 1.0, 0.5, 0.25, 0.125};
  PlacingTypes zero = OneType(sa, 16.0);
  zero.holds[3 * kServedTypes] = 1;  // owner 3 holds the region, its energy 0 or below
  std::vector<PlacingColumn> boxes(1);
  boxes[0].thin = {0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0};
  boxes[0].holds = {0, 0, 1, 1, 1, 0, 0, 0};
  boxes[0].near_edge = 4.0;
  const auto keys = Keys(sa.size());
  const PlacingConstants c{0.125, 2, 0};
  const FieldPlacing b = PlaceByEnergy(keys, zero, boxes, {}, c);
  // -4 is larger in size than the Types' bar (eps x 16 = 2): a line on the signed thin
  // would end at owner 1, not at owner 2 (the box keeps owner 2 all the same).
  for (const double negative_thin : {-0.03125, -4.0})
  {
    CAPTURE(negative_thin);
    PlacingTypes negative = zero;
    negative.thin[3 * kServedTypes] = negative_thin;
    std::vector<PlacingColumn> negative_boxes = boxes;
    negative_boxes[0].thin[3] = negative_thin;
    FieldPlacing a;
    REQUIRE_NOTHROW(a = PlaceByEnergy(keys, negative, negative_boxes, {}, c));
    CHECK(a.whole == PlacedWhole::kNo);
    CHECK(a.kept == 4);
    CHECK((a.state == b.state && a.p == b.p));
    CHECK((a.kept == b.kept && a.sampled == b.sampled && a.not_placed == b.not_placed));
    CHECK((a.line_last_key == b.line_last_key && a.line_first_key == b.line_first_key));
    CHECK(a.state[3] != Placed::kKept);
    const double signed_part = (a.state[3] == Placed::kNot) ? negative_thin : 0.0;
    CHECK(a.thin_not_placed[0] == b.thin_not_placed[0] + signed_part);
    CHECK(a.box_thin_not_placed[0] == b.box_thin_not_placed[0] + signed_part);
    CHECK(a.holds_not_placed[0] == (a.state[3] == Placed::kNot));
  }
}

// THE TESTS ON THE REGION, NOT ON THE THIN ENERGY (a region of thin energy 0 can still be
// served, as MA's): SA [8, 4, 2, 1, 0, 0.5, 0] over 16 and MS [2, 0, ...] over 2, eps 1/4:
// the Types' line keeps owners 0 and 1. The box (thin [.., 0, 0.25, 0], held by owners 4
// and 5) keeps both: fewer holders than the count 3, owner 4 at thin 0 too. Owners 2, 3 and
// 6 are left out (p 1/2, 1/4, the floor 1/16; hashes 0.931, 0.613, 0.694): not placed.
// Owner 6 holds MS's region at thin 0: MS holds an owner not placed, its thin 0.
TEST_CASE("IdentificationV2 placing: a box's owners and a row's owners left out are those "
          "holding its region, of thin energy 0 or not",
          "[identificationv2][Serial]")
{
  PlacingTypes types = OneType({8.0, 4.0, 2.0, 1.0, 0.0, 0.5, 0.0}, 16.0);
  types.thin[1] = 2.0, types.holds[1] = 1;  // MS: owner 0's
  types.holds[6 * kServedTypes + 1] = 1;    // MS: owner 6 holds it at thin 0
  types.near_edge[1] = 2.0, types.ranked[1] = true;
  std::vector<PlacingColumn> boxes(1);
  boxes[0].thin = {0.0, 0.0, 0.0, 0.0, 0.0, 0.25, 0.0};
  boxes[0].holds = {0, 0, 0, 0, 1, 1, 0};
  boxes[0].near_edge = 1.0;
  const auto placing = PlaceByEnergy(Keys(7), types, boxes, {}, {0.25, 4, 3});
  const std::vector<Placed> expect = {Placed::kKept, Placed::kKept, Placed::kNot,
                                      Placed::kNot,  Placed::kKept, Placed::kKept,
                                      Placed::kNot};
  CHECK(placing.state == expect);
  CHECK((placing.kept == 4 && placing.sampled == 0 && placing.not_placed == 3));
  CHECK(placing.p[6] == 0.0625);
  CHECK(placing.box_thin_not_placed[0] == 0.0);
  CHECK((placing.thin_not_placed[0] == 3.0 && placing.thin_not_placed[1] == 0.0));
  CHECK(placing.holds_not_placed == std::array<bool, kServedTypes>{true, true, false});
}

// THE SAME SETS AT ANY RANK COUNT (run on 1 and on 2 ranks): the draw reads the canonical
// key alone. SA [2, 100, 3, 10] over 120, eps 0.15, m 4: the line keeps owner 1 (those left
// hold 15 <= 18); p = 3/4 x 2/15 = 0.1, 0.15, 0.5 for owners 0, 2, 3, whose hashes are
// 0.0533, 0.931 and 0.613: owner 0 sampled by less than 1/16 (a draw that read anything
// of the run, its rank count among them, would move it), 2 and 3 not placed.
TEST_CASE(
    "IdentificationV2 placing: the same booked set at any rank count, by known answer",
    "[identificationv2][Serial][Parallel]")
{
  const auto placing =
      PlaceByEnergy(Keys(4), OneType({2.0, 100.0, 3.0, 10.0}, 120.0), {}, {}, {0.15, 4, 0});
  const std::vector<Placed> expect = {Placed::kSampled, Placed::kKept, Placed::kNot,
                                      Placed::kNot};
  CHECK(placing.state == expect);
  CHECK((placing.kept == 1 && placing.sampled == 1 && placing.not_placed == 2));
  CHECK(std::abs(placing.p[0] - 0.1) <= 1e-15);
  CHECK(std::ldexp(static_cast<double>(PlacingHash(Key(0.0))), -64) < placing.p[0]);
}

// THE CHIP'S SHAPE (on a chip a small feature's two rows moved outside their intervals: the
// Types' line kept none of its holders). 5,000 owners, the default constants: SA 1 on
// owners 0 to 19 and 1e-8 on each other; one target entry held by owners 100 to 199, four
// of 6e-6, 92 of 6e-8 and four of 1e-10 (in their SA too), its near-edge energy theirs and
// 1e-5 of section owners: about 1e-6 of the Type's 30. The Types' line keeps owners 0 to 19
// alone; the entry's own line keeps its 96 largest holders (the four left hold 4e-10 <=
// 1e-4 N_e); every owner booked without the entry is booked, the others' draws unchanged.
TEST_CASE("IdentificationV2 placing: every target entry's own line keeps, in the chip's "
          "shape; the booked set without it inside the new one",
          "[identificationv2][Serial]")
{
  const std::size_t n = 5000;
  const auto keys = Keys(n);
  std::vector<double> sa(n, 1.0e-8);
  std::fill(sa.begin(), sa.begin() + 20, 1.0);
  std::vector<PlacingColumn> targets(1);
  targets[0].thin.assign(n, 0.0);
  for (std::size_t j = 0; j < 100; j++)
  {
    targets[0].thin[100 + j] = (j < 4) ? 6.0e-6 : (j < 96) ? 6.0e-8 : 1.0e-10;
    sa[100 + j] += targets[0].thin[100 + j];
  }
  targets[0].holds = HeldWhereNotZero(targets[0].thin);
  targets[0].near_edge = owners::ExactSum(targets[0].thin) + 1.0e-5;
  const PlacingTypes types = OneType(sa, owners::ExactSum(sa) + 10.0);
  const PlacingConstants constants;  // eps 1e-4, m 32, count 4,096
  const FieldPlacing types_only = PlaceByEnergy(keys, types, {}, {}, constants);
  const FieldPlacing f = PlaceByEnergy(keys, types, {}, targets, constants);
  REQUIRE(types_only.whole == PlacedWhole::kNo);
  CHECK(types_only.kept == 20);
  REQUIRE(f.target_kept.size() == n);
  std::int64_t on_lines = 0;
  std::vector<double> row_left;
  for (std::size_t o = 0; o < n; o++)
  {
    CAPTURE(o);
    on_lines += f.target_kept[o];
    CHECK(f.target_kept[o] == ((targets[0].thin[o] > 1.0e-9) ? 1 : 0));
    CHECK((f.target_kept[o] == 0 || f.state[o] == Placed::kKept));
    CHECK((types_only.state[o] == Placed::kNot || f.state[o] != Placed::kNot));
    CHECK((f.target_kept[o] != 0 ||
           (f.state[o] == types_only.state[o] && f.p[o] == types_only.p[o])));
    if (f.state[o] == Placed::kNot)
    {
      row_left.push_back(targets[0].thin[o]);
    }
  }
  CHECK(on_lines == 96);
  CHECK(f.target_beyond_types == 96);
  CHECK(f.kept == 116);
  CHECK(f.kept + f.sampled + f.not_placed == static_cast<std::int64_t>(n));
  // The row's thin energy not placed, and so its move where the full route serves twice the
  // thin energy (delta = thin): at most eps of the row's near-edge energy.
  CHECK(owners::ExactSum(row_left) <= constants.eps * targets[0].near_edge);
}

// THE ENTRIES' LINES AT THEIR EDGES (8 owners, the field's count 0, eps 1e-4; SA 1000 on
// owners 0 and 1 and 0.171 on the others: the Types' line keeps 0 and 1). Entry A of 3D
// owners alone (N_e = its holders' sum 100.150001): owners 0, 2, 3, 4 hold 100, 0.1, 0.05,
// 1e-6: its bar 1.0015e-2 keeps 0, 2 and 3 (owner 0 on both lines: one owner). Entry B of
// one owner (5, 1e-3): kept. Entry C of near-edge energy 0 (owners 4 and 5 hold its area,
// no energy): keeps none. Entry D: owners 6 and 7 tie at 0.01, N_e 100.02 with section
// owners: one is kept, the one first by the WHOLE key (their keys differ in the length
// alone: owner 7's is the shorter).
TEST_CASE("IdentificationV2 placing: the entries' lines of 3D owners alone, of one owner, "
          "of no energy and of tied owners; the kept set a union",
          "[identificationv2][Serial]")
{
  auto keys = Keys(8);
  keys[6] = Key(6.0), keys[7] = Key(6.0);
  keys[6].length = 2.0;
  const std::vector<double> sa = {1000.0, 1000.0, 0.1, 0.05, 1.0e-6, 1.0e-3, 0.01, 0.01};
  std::vector<PlacingColumn> targets(4);
  targets[0].thin = {100.0, 0.0, 0.1, 0.05, 1.0e-6, 0.0, 0.0, 0.0};
  targets[1].thin = {0.0, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0, 0.0};
  targets[2].thin.assign(8, 0.0);
  targets[3].thin = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.01, 0.01};
  for (auto &t : targets)
  {
    t.holds = HeldWhereNotZero(t.thin);
  }
  targets[2].holds = {0, 0, 0, 0, 1, 1, 0, 0};
  targets[0].near_edge = owners::ExactSum(targets[0].thin);
  targets[1].near_edge = 1.0e-3, targets[2].near_edge = 0.0, targets[3].near_edge = 100.02;
  const PlacingConstants constants = {1.0e-4, 32, 0};
  const auto f =
      PlaceByEnergy(keys, OneType(sa, owners::ExactSum(sa) + 10.0), {}, targets, constants);
  REQUIRE(f.whole == PlacedWhole::kNo);
  CHECK(f.target_kept == std::vector<std::uint8_t>{1, 0, 1, 1, 0, 1, 0, 1});
  CHECK(f.target_beyond_types == 4);
  CHECK(f.kept == 6);
  for (const std::size_t o : std::vector<std::size_t>{0, 1, 2, 3, 5, 7})
  {
    CHECK(f.state[o] == Placed::kKept);
  }
  for (const std::size_t o : std::vector<std::size_t>{4, 6})
  {
    CHECK(f.state[o] != Placed::kKept);
    CHECK((std::isfinite(f.p[o]) && f.p[o] > 0.0 && f.p[o] < 1.0));
  }
  for (std::size_t e = 0; e < targets.size(); e++)
  {
    std::vector<double> left;
    for (std::size_t o = 0; o < 8; o++)
    {
      left.push_back((f.state[o] == Placed::kNot) ? targets[e].thin[o] : 0.0);
    }
    CHECK(owners::ExactSum(left) <= constants.eps * targets[e].near_edge);
  }
}

// AN ENTRY'S HOLDER OF NEGATIVE THIN ENERGY (a ledger's signed sums can leave an owner's
// energy on a row below 0) ranks as 0 on the entry's own line. 8 owners, eps 1/8, the
// field's count 0; SA 1000 on owners 0 and 1 (the Types' line keeps them alone). The
// unboxed entry is held by owners 4 to 7 at 8, 3, 1.5 and -4, its near-edge energy 16 (bar
// 2): its line keeps owners 4 and 5, those left hold 1.5 by their positive parts, and the
// decision is that of owner 7 at 0. A line on the signed energies would keep owner 4 alone
// (those left would sum to 0.5) and leave 4.5 of positive parts.
TEST_CASE("IdentificationV2 placing: an entry's holder of negative thin energy ranks as 0 "
          "on the entry's own line; those left hold at most eps N_e by positive parts",
          "[identificationv2][Serial]")
{
  const auto keys = Keys(8);
  const std::vector<double> sa = {1000.0, 1000.0, 0.5, 0.5, 8.0, 3.0, 1.5, -4.0};
  const PlacingTypes types = OneType(sa, owners::ExactSum(sa) + 10.0);
  std::vector<PlacingColumn> targets(1);
  targets[0].thin = {0.0, 0.0, 0.0, 0.0, 8.0, 3.0, 1.5, -4.0};
  targets[0].holds = HeldWhereNotZero(targets[0].thin);
  targets[0].near_edge = 16.0;
  std::vector<PlacingColumn> at_zero = targets;
  at_zero[0].thin[7] = 0.0;  // owner 7 still holds the region
  const PlacingConstants constants = {0.125, 32, 0};
  const FieldPlacing f = PlaceByEnergy(keys, types, {}, targets, constants);
  const FieldPlacing g = PlaceByEnergy(keys, types, {}, at_zero, constants);
  REQUIRE(f.whole == PlacedWhole::kNo);
  CHECK(f.target_kept == std::vector<std::uint8_t>{0, 0, 0, 0, 1, 1, 0, 0});
  CHECK(f.target_beyond_types == 2);
  CHECK(f.kept == 4);
  CHECK((f.state == g.state && f.p == g.p && f.target_kept == g.target_kept));
  std::vector<double> left, not_placed;
  for (std::size_t o = 0; o < keys.size(); o++)
  {
    const double positive = std::max(targets[0].thin[o], 0.0);
    left.push_back((f.target_kept[o] == 0) ? positive : 0.0);
    not_placed.push_back((f.state[o] == Placed::kNot) ? positive : 0.0);
  }
  CHECK(owners::ExactSum(left) == 1.5);
  CHECK(owners::ExactSum(left) <= constants.eps * targets[0].near_edge);
  CHECK(owners::ExactSum(not_placed) <= constants.eps * targets[0].near_edge);
}

// AN ENTRY'S OWN LINE RANKS ITS HOLDERS BY THEIR ENERGY ON THE ENTRY, NOT BY THE TYPES' KEY
// B: 8 owners, eps 1/8, the field's count 0; SA 1000 on owners 0 and 1 (the Types' line
// keeps them alone), 40 on owner 2 and 8 on owner 3. The unboxed entry is held by owner 2
// at 0.5 (the first of its holders by B), owner 3 at 8 and owner 4 at 0.25, its near-edge
// energy 8.75 (bar 1.09375): its line keeps owner 3 alone (those left hold 0.75). Ranked by
// B the line would keep owners 2 and 3.
TEST_CASE("IdentificationV2 placing: an entry's own line ranks its holders by their energy "
          "on the entry, not by the Types' key",
          "[identificationv2][Serial]")
{
  const auto keys = Keys(8);
  const std::vector<double> sa = {1000.0, 1000.0, 40.0, 8.0, 0.25, 0.5, 0.5, 0.5};
  std::vector<PlacingColumn> targets(1);
  targets[0].thin = {0.0, 0.0, 0.5, 8.0, 0.25, 0.0, 0.0, 0.0};
  targets[0].holds = HeldWhereNotZero(targets[0].thin);
  targets[0].near_edge = 8.75;
  const PlacingConstants constants = {0.125, 32, 0};
  const FieldPlacing f =
      PlaceByEnergy(keys, OneType(sa, owners::ExactSum(sa) + 10.0), {}, targets, constants);
  REQUIRE(f.whole == PlacedWhole::kNo);
  CHECK(f.target_kept == std::vector<std::uint8_t>{0, 0, 0, 1, 0, 0, 0, 0});
  CHECK(f.target_beyond_types == 1);
  CHECK(f.kept == 3);
  for (std::size_t o = 0; o < keys.size(); o++)
  {
    CAPTURE(o);
    CHECK((f.state[o] == Placed::kKept) == (o == 0 || o == 1 || o == 3));
  }
  std::vector<double> left;
  for (std::size_t o = 0; o < keys.size(); o++)
  {
    left.push_back((f.target_kept[o] == 0) ? targets[0].thin[o] : 0.0);
  }
  CHECK(owners::ExactSum(left) == 0.75);
  CHECK(owners::ExactSum(left) <= constants.eps * targets[0].near_edge);
}

}  // namespace palace
