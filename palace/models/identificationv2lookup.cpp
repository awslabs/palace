// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2lookup.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2split.hpp"

namespace palace::identv2
{

namespace
{

// The exact arithmetic of CompareSquaredDistances (Shewchuk's error-free transformations;
// this unit is compiled with floating-point contraction off, palace/CMakeLists.txt).
void TwoSum(double a, double b, double &x, double &y)
{
  x = a + b;
  const double bv = x - a, av = x - bv;
  y = (a - av) + (b - bv);
}

void Split(double a, double &hi, double &lo)
{
  const double c = 134217729.0 * a;  // 2^27 + 1
  const double big = c - a;
  hi = c - big;
  lo = a - hi;
}

void TwoProduct(double a, double b, double &x, double &y)
{
  x = a * b;
  double ah, al, bh, bl;
  Split(a, ah, al);
  Split(b, bh, bl);
  y = al * bl - (((x - ah * bh) - al * bh) - ah * bl);
}

// Adds b to the nonoverlapping expansion e (increasing magnitude) exactly.
void Grow(std::vector<double> &e, double b)
{
  double q = b;
  for (auto &c : e)
  {
    double h;
    TwoSum(q, c, q, h);
    c = h;
  }
  e.push_back(q);
}

// The squared plan distance |p - q|^2 as exact terms, sign `sign`, added to e.
void AddSquaredDistance(std::vector<double> &e, const double *p, const double *q,
                        double sign)
{
  for (int k = 0; k < 2; k++)
  {
    double dh, dl;
    TwoSum(p[k], -q[k], dh, dl);
    double x, y;
    TwoProduct(dh, dh, x, y);
    Grow(e, sign * x), Grow(e, sign * y);
    TwoProduct(dh, dl, x, y);
    Grow(e, 2.0 * sign * x), Grow(e, 2.0 * sign * y);
    TwoProduct(dl, dl, x, y);
    Grow(e, sign * x), Grow(e, sign * y);
  }
}

// A point of `what` (its words in the refusal) inside S0's input domain: each coordinate
// zero or of magnitude in [2^-100, 2^100]; else the lookup's input error, the value exact.
void CheckDomain(const double *p, const char *what)
{
  for (int k = 0; k < 2; k++)
  {
    const double a = std::abs(p[k]);
    if (!(a == 0.0 || (a >= 0x1p-100 && a <= 0x1p100)))
    {
      char value[40];
      std::snprintf(value, sizeof(value), "%a", p[k]);
      throw LookupInputError(std::string("identification v2 lookup: ") + what +
                             " coordinate " + value +
                             " outside the exact predicates' input domain");
    }
  }
}

// The 24 one-to-one pairings of four corners: pairing k maps corner i of the
// representative to corner k[i] of the member.
std::vector<std::array<int, 4>> Pairings()
{
  std::vector<std::array<int, 4>> out;
  std::array<int, 4> p = {0, 1, 2, 3};
  do
  {
    out.push_back(p);
  } while (std::next_permutation(p.begin(), p.end()));
  return out;
}

}  // namespace

std::string_view LookupReasonCode(LookupReason reason)
{
  static constexpr std::array<std::string_view, 11> codes = {
      "SERVED",         "NO-MODEL",   "NOT-BUILT",  "STAMP",     "WALL",         "K-SHORT",
      "GROUP-UNMAPPED", "SHEET-SIDE", "TRUNC-COND", "OWN-COUNT", "INPUT-REFUSED"};
  return codes.at(static_cast<std::size_t>(reason));
}

int CompareSquaredDistances(const double *p, const double *q, const double *r,
                            const double *s)
{
  for (const double *x : {p, q, r, s})
  {
    CheckDomain(x, "a box corner");
  }
  const auto rounded = [](const double *a, const double *b)
  {
    const double dx = a[0] - b[0], dy = a[1] - b[1];
    return dx * dx + dy * dy;
  };
  // Each rounded value is within 4.0001 u of its exact one (u = 2^-53; no underflow in the
  // input domain): a difference beyond 8 u (d1 + d2) decides the sign.
  const double d1 = rounded(p, q), d2 = rounded(r, s), bound = 0x1p-50 * (d1 + d2);
  if (d1 - d2 > bound)
  {
    return 1;
  }
  if (d2 - d1 > bound)
  {
    return -1;
  }
  std::vector<double> e;
  e.reserve(48);
  AddSquaredDistance(e, p, q, 1.0);
  AddSquaredDistance(e, r, s, -1.0);
  for (auto it = e.rbegin(); it != e.rend(); ++it)
  {
    if (*it != 0.0)
    {
      return (*it > 0.0) ? 1 : -1;
    }
  }
  return 0;
}

namespace
{

// The sign of a nonoverlapping expansion: of its largest nonzero component.
int ExpansionSign(const std::vector<double> &e)
{
  for (auto it = e.rbegin(); it != e.rend(); ++it)
  {
    if (*it != 0.0)
    {
      return (*it > 0.0) ? 1 : -1;
    }
  }
  return 0;
}

// THE READING'S TIE (READING-TIE.md): d = |p - q| within b of d_min = |r - s|, exactly: A =
// D - D_min - b^2 <= 0, or A^2 <= 4 b^2 D_min (every product error-free).
bool WithinTieBound(const double *p, const double *q, const double *r, const double *s,
                    double b)
{
  std::vector<double> A, e, D;
  AddSquaredDistance(A, p, q, 1.0), AddSquaredDistance(A, r, s, -1.0);
  double h, l, x, y;
  TwoProduct(b, b, h, l);
  Grow(A, -h), Grow(A, -l);
  if (ExpansionSign(A) <= 0)
  {
    return true;
  }
  for (const double ai : A)
  {
    for (const double aj : A)
    {
      TwoProduct(ai, aj, x, y);
      Grow(e, x), Grow(e, y);
    }
  }
  AddSquaredDistance(D, r, s, 1.0);
  for (const double d : D)
  {
    for (const double f : {h, l})
    {
      TwoProduct(4.0 * f, d, x, y);
      Grow(e, -x), Grow(e, -y);
    }
  }
  return ExpansionSign(e) <= 0;
}

}  // namespace

std::size_t NearestPlacedBox(const std::vector<std::array<double, 8>> &placed,
                             const std::array<double, 8> &member, double tie_bound)
{
  if (placed.empty())
  {
    throw std::logic_error("identification v2 lookup: the reading's rule with no pair");
  }
  static const auto pairings = Pairings();
  // A box's bottleneck, as its attaining corner pair (representative corner, member's).
  const auto bottleneck = [&](const std::array<double, 8> &a)
  {
    std::array<int, 2> best = {-1, -1};
    for (const auto &k : pairings)
    {
      int worst = 0;
      for (int i = 1; i < 4; i++)
      {
        if (CompareSquaredDistances(&a[2 * i], &member[2 * k[i]], &a[2 * worst],
                                    &member[2 * k[worst]]) > 0)
        {
          worst = i;
        }
      }
      if (best[0] < 0 || CompareSquaredDistances(&a[2 * worst], &member[2 * k[worst]],
                                                 &a[2 * best[0]], &member[2 * best[1]]) < 0)
      {
        best = {worst, k[worst]};
      }
    }
    return best;
  };
  // The nearest (an exact tie: the earlier), then THE TIE RULE (P6-R63 (2)): the first pair
  // in canonical order whose distance lies within tie_bound of the nearest's.
  std::vector<std::array<int, 2>> at;
  std::size_t nearest = 0;
  for (std::size_t j = 0; j < placed.size(); j++)
  {
    at.push_back(bottleneck(placed[j]));
    if (j > 0 && CompareSquaredDistances(&placed[j][2 * at[j][0]], &member[2 * at[j][1]],
                                         &placed[nearest][2 * at[nearest][0]],
                                         &member[2 * at[nearest][1]]) < 0)
    {
      nearest = j;
    }
  }
  for (std::size_t j = 0; j < nearest; j++)
  {
    if (WithinTieBound(&placed[j][2 * at[j][0]], &member[2 * at[j][1]],
                       &placed[nearest][2 * at[nearest][0]], &member[2 * at[nearest][1]],
                       tie_bound))
    {
      return j;
    }
  }
  return nearest;
}

double ReadingTieBound(double X, double W)
{
  return 2.0 * (0x1p-47 * X + 0x1p-36 * W);  // E = 2^6 u X + 2^17 u W, u = 2^-53
}

int ExactTurnSign(const double *a, const double *b, const double *c)
{
  for (const double *x : {a, b, c})
  {
    CheckDomain(x, "a kept chain node");
  }
  // (u0 + u1) (v0 + v1) for each product, every difference and product error-free.
  const auto diff = [](double x, double y)
  {
    std::array<double, 2> d;
    TwoSum(x, -y, d[0], d[1]);
    return d;
  };
  const auto ux = diff(b[0], a[0]), uy = diff(b[1], a[1]), vx = diff(c[0], b[0]),
             vy = diff(c[1], b[1]);
  std::vector<double> e;
  for (int i = 0; i < 2; i++)
  {
    for (int j = 0; j < 2; j++)
    {
      double x, y;
      TwoProduct(ux[i], vy[j], x, y);
      Grow(e, x), Grow(e, y);
      TwoProduct(uy[i], vx[j], x, y);
      Grow(e, -x), Grow(e, -y);
    }
  }
  for (auto it = e.rbegin(); it != e.rend(); ++it)
  {
    if (*it != 0.0)
    {
      return (*it > 0.0) ? 1 : -1;
    }
  }
  return 0;
}

int ExactSideSign(const double *a, const double *b, const double *m)
{
  CheckDomain(a, "a kept chain node"), CheckDomain(b, "a kept chain node");
  CheckDomain(m, "a kept piece's n_metal");
  // (bx - ax) my - (by - ay) mx, every difference and product error-free.
  std::vector<double> e;
  for (int k = 0; k < 2; k++)
  {
    double dh, dl, x, y;
    TwoSum(b[k], -a[k], dh, dl);
    const double f = (k == 0) ? m[1] : -m[0];
    TwoProduct(dh, f, x, y);
    Grow(e, x), Grow(e, y);
    TwoProduct(dl, f, x, y);
    Grow(e, x), Grow(e, y);
  }
  for (auto it = e.rbegin(); it != e.rend(); ++it)
  {
    if (*it != 0.0)
    {
      return (*it > 0.0) ? 1 : -1;
    }
  }
  return 0;
}

void CountAnswer(LookupCounts &counts, bool section, int kind, std::int64_t length_pm,
                 const LookupAnswer &answer)
{
  auto &row = counts.answers[{section, section ? -1 : kind, answer.reason}];
  row[0] += 1;
  row[1] += length_pm;
  counts.refused_pairs += answer.refused_pairs;
  for (const auto &c : answer.candidates)
  {
    counts.reading_no_box += c.reading_no_box ? 1 : 0;
    counts.reading_differs += c.reading_differs ? 1 : 0;
  }
}

namespace
{

bool BuiltForBox(const LibraryEntry &entry)
{
  const auto &e = entry.build.entry;
  return e.is_object() && e.contains("box_of") && !e.at("box_of").is_null();
}

std::string NotBuiltCause(const LibraryEntry &entry)
{
  const auto &e = entry.build.entry;
  if (e.is_object() && e.contains("not_built") && e.at("not_built").is_object() &&
      e.at("not_built").contains("cause") && e.at("not_built").at("cause").is_string())
  {
    return e.at("not_built").at("cause").get<std::string>();
  }
  return {};
}

// The candidates within t in stored rank (M4): a key's rank is one in its list (the
// reader's RANK).
std::vector<std::size_t> InRank(const Library &library, std::vector<std::size_t> within)
{
  std::sort(
      within.begin(), within.end(), [&](std::size_t a, std::size_t b)
      { return *library.entries[a].build.row.rank < *library.entries[b].build.row.rank; });
  return within;
}

// The refused pairs (ruling P6-R55): their count, and those that could change which entry
// serves: the pair's entry matched by no other pair, BUILT, not refused, of the one count,
// before the answer's first candidate in rank (or the answer has none) and, for a station,
// not after its first WALL within t (`wall`: that entry; the scan ends there, M4).
void CountRefused(const Library &library, const std::vector<std::size_t> &within,
                  std::optional<std::size_t> wall, LookupAnswer &answer)
{
  answer.refused_pairs = static_cast<std::int64_t>(answer.refused.size());
  const auto rank = [&](std::size_t i) { return *library.entries[i].build.row.rank; };
  for (const auto &pair : answer.refused)
  {
    const auto i = static_cast<std::size_t>(pair[0]);
    const auto &e = library.entries[i];
    if (std::find(within.begin(), within.end(), i) != within.end() ||
        e.build.row.state != "BUILT" || e.refusal || e.record.K < kModeCount ||
        (wall && rank(i) > rank(*wall)))
    {
      continue;
    }
    if (answer.candidates.empty() || rank(i) < rank(answer.candidates[0].entry))
    {
      answer.refused_serving++;
    }
  }
}

// The representative's builder's box in its build frame: the K record's box (x0, x1, y0,
// y1) in its frame, the build frame (ruling P6-R47 Q1), as four corners.
std::array<double, 8> RepresentativeBoxCorners(const KRecord &record)
{
  const auto &b = record.box;
  return {b[0], b[2], b[1], b[2], b[1], b[3], b[0], b[3]};
}

}  // namespace

LibraryLookup::LibraryLookup(const Library &library, LookupOptions options,
                             ContactsFunction contacts)
  : library_(library), options_(std::move(options)), contacts_(std::move(contacts))
{
  finders_.resize(library.entries.size());
  problem_checked_.assign(library.entries.size(), 0);
  for (std::size_t i = 0; i < library.entries.size(); i++)
  {
    const auto &entry = library.entries[i];
    if (BuiltForBox(entry))
    {
      const auto &parent = entry.build.entry.at("box_of").at("parent");
      if (parent.is_string())
      {
        box_entries_[parent.get<std::string>()].push_back(i);
      }
      continue;  // never offered by M (I4)
    }
    if (!entry.build.row.rank)
    {
      continue;
    }
    if (entry.problem)
    {
      const auto &p = *entry.problem;
      try
      {
        problem_checked_[i] = CheckProblem3D(p).empty() ? 1 : 0;
      }
      catch (...)
      {
        problem_checked_[i] = 0;  // Within3D meets it at a pair, as before
      }
      auto &rows = buckets3d_[BucketKey3D(p, kMatchingToleranceR)];
      for (std::size_t j = 0; j < p.readings.size(); j++)
      {
        finders_[i].push_back(FinderNumbers3D(p, static_cast<int>(j)));
        rows.push_back({finders_[i].back().V.at(0), i, static_cast<int>(j)});
      }
    }
    else if (entry.section)
    {
      buckets2d_[BucketKey2D(*entry.section)].push_back(i);
    }
  }
  for (auto &bucket : buckets3d_)
  {
    auto &rows = bucket.second;
    std::sort(rows.begin(), rows.end(),
              [](const Reading3DRow &a, const Reading3DRow &b)
              {
                return std::tie(a.v0, a.entry, a.reading) <
                       std::tie(b.v0, b.entry, b.reading);
              });
  }
  section_checked_.assign(library.entries.size(), 0);
  section_readings_.assign(library.entries.size(), std::nullopt);
  for (const auto &[key, bucket] : buckets2d_)
  {
    auto &index = index2d_[key];
    for (std::size_t place = 0; place < bucket.size(); place++)
    {
      const auto &p = *library.entries[bucket[place]].section;
      if (!CheckSectionProblem(p).empty())
      {
        index.unchecked.push_back(place);
        continue;
      }
      section_checked_[bucket[place]] = 1;
      section_readings_[bucket[place]].emplace(p, kMatchingToleranceR);
      double inner = std::numeric_limits<double>::infinity();
      const auto ends = SectionEnds(p, kMatchingToleranceR);
      for (int j = 0; j < 2; j++)
      {
        for (const auto &e : ends[static_cast<std::size_t>(j)])
        {
          index.ends[{j, e.side, e.label}].push_back({e.x, place});
          inner = (j == 0 && e.depth && !e.served) ? std::min(inner, std::abs(e.x)) : inner;
        }
      }
      index.inner.push_back({inner, place});
    }
    for (auto &[k, rows] : index.ends)
    {
      std::sort(rows.begin(), rows.end());
    }
    std::sort(index.inner.begin(), index.inner.end());
  }
}

std::vector<std::size_t> LibraryLookup::SectionEntries() const
{
  std::vector<std::size_t> out;
  for (const auto &[key, entries] : buckets2d_)
  {
    out.insert(out.end(), entries.begin(), entries.end());
  }
  std::sort(out.begin(), out.end());
  return out;
}

std::vector<std::size_t> LibraryLookup::Entries3D() const
{
  std::vector<std::size_t> out;
  for (const auto &[key, rows] : buckets3d_)
  {
    for (const auto &row : rows)
    {
      out.push_back(row.entry);
    }
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}

std::vector<std::size_t> LibraryLookup::SectionPlaces(const SectionIndex &index,
                                                      const SectionProblem &station) const
{
  // (i): the station's ends at depth (not its served edge) on sheet 0, else on its facing
  // sheet, the two nearest the edge (each window a necessary condition: they intersect);
  // (ii) where it has none. The windows widened by m past t R.
  const auto ends = SectionEnds(station, kMatchingToleranceR);
  std::vector<const SectionEnd *> picks;
  int sheet = 0;
  for (int j = 0; j < (station.facing ? 2 : 1) && picks.empty(); j++)
  {
    for (const auto &e : ends[static_cast<std::size_t>(j)])
    {
      if (e.depth && !e.served)
      {
        picks.push_back(&e), sheet = j;
      }
    }
  }
  std::sort(picks.begin(), picks.end(), [](const SectionEnd *u, const SectionEnd *v)
            { return std::pair(std::abs(u->x), u->x) < std::pair(std::abs(v->x), v->x); });
  picks.resize(std::min<std::size_t>(picks.size(), 2));
  const double tR = kMatchingToleranceR * station.R, m = 1e-9 * (station.a + station.R);
  const auto window =
      [&](const std::vector<std::pair<double, std::size_t>> &v, double lo, double hi)
  {
    std::vector<std::size_t> found;
    for (auto it = std::lower_bound(v.begin(), v.end(), std::pair(lo, std::size_t(0)));
         it != v.end() && it->first <= hi; ++it)
    {
      found.push_back(it->second);
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    return found;
  };
  std::vector<std::size_t> places;
  if (picks.empty())
  {
    places = window(index.inner, station.a - 2.0 * tR - m,
                    std::numeric_limits<double>::infinity());
  }
  static const std::vector<std::pair<double, std::size_t>> none;
  for (std::size_t k = 0; k < picks.size(); k++)
  {
    const auto *e = picks[k];
    const auto rows = index.ends.find({sheet, e->side, e->label});
    const auto found = window(rows == index.ends.end() ? none : rows->second, e->x - tR - m,
                              e->x + tR + m);
    std::vector<std::size_t> both;
    std::set_intersection(places.begin(), places.end(), found.begin(), found.end(),
                          std::back_inserter(both));
    places = (k == 0) ? found : both;
  }
  std::vector<std::size_t> out;  // with the places every station tests
  std::set_union(places.begin(), places.end(), index.unchecked.begin(),
                 index.unchecked.end(), std::back_inserter(out));
  return out;
}

std::vector<std::size_t>
LibraryLookup::SectionCandidates(const SectionProblem &station) const
{
  std::vector<std::size_t> out;
  const auto bucket = buckets2d_.find(BucketKey2D(station));
  if (bucket != buckets2d_.end())
  {
    for (const auto place : SectionPlaces(index2d_.at(bucket->first), station))
    {
      out.push_back(bucket->second[place]);
    }
  }
  return out;
}
std::int64_t LibraryLookup::FindBoxEntry(const std::string &parent,
                                         const nlohmann::json &problem,
                                         const nlohmann::json &declared) const
{
  // THE BOX ANSWER (7.10; page I4): the three equalities as JSON values (C2: nlohmann's
  // equality compares numbers as binary64 values, arrays in order, objects by key sets).
  const auto found = box_entries_.find(parent);
  if (found == box_entries_.end() || problem.is_null())
  {
    return -1;
  }
  for (const auto i : found->second)
  {
    const auto &entry = library_.entries[i];
    const auto &e = entry.build.entry;
    const bool section = entry.build.row.family == "SECTION";
    if (entry.build.row.state == "BUILT" && !entry.refusal &&
        e.at(section ? "smp" : "problem") == problem &&
        e.at("box_of").at("declared") == declared)
    {
      return static_cast<std::int64_t>(i);
    }
  }
  return -1;
}

bool LibraryLookup::MapGroups(LookupCandidate &c, const LookupOwner3D &owner,
                              const LibraryEntry &entry, const PlaneMetalFunction &metal,
                              std::string &check)
{
  // THE GROUP MAP BY POSITION (7.7): each SHEET contact placed by the reading taken and
  // read in the metal of the plane it lies on (its z within the page's 1e-6 um of the
  // entry's own sheet z0: the member's own sheet; else its facing sheet: the flags keep
  // their meaning under s_z = -1); a row closer than delta = t R + OveretchDepth to an edge
  // of that plane's metal is skipped; a row off the metal names no conductor.
  auto read = contacts_read_.find(c.entry);
  if (read == contacts_read_.end())
  {
    SheetContacts rows;
    try
    {
      rows = contacts_(entry);
    }
    catch (const std::runtime_error &e)
    {
      // An archive that cannot be read: the candidate's refusal by R3's name, and the owner
      // passes on to the next candidate in rank (P6-R24), as for the reader's own refusal.
      rows = SheetContacts{StoreRefusal{"ZIP", e.what()}, {}};
    }
    read = contacts_read_.emplace(c.entry, std::move(rows)).first;
  }
  const auto &contacts = read->second;
  if (contacts.refusal)
  {
    check = contacts.refusal->check;
    return false;
  }
  const std::size_t groups = entry.build.entry.at("groups").size();
  const double delta =
      kMatchingToleranceR * library_.index.matching_radius + entry.problem->profile[1];
  std::vector<std::set<std::int32_t>> under(groups);
  c.unread_contacts.clear();
  for (const auto &row : contacts.rows)
  {
    if (row.group < 0 || static_cast<std::size_t>(row.group) >= groups)
    {
      check = "FIELD-TYPE";
      return false;
    }
    const int plane = (std::abs(row.x[2] - c.placed.z0) <= 1.0e-6) ? 0 : 1;
    const auto x = PlacedPoint(c.placed, row.x.data());
    const auto hit = metal(owner.owner, plane, {x[0], x[1]});
    if (!(hit.edge_distance >= delta) || hit.conductor < 0)
    {
      c.unread_contacts.push_back(row.vertex);  // never read by the serving (WR-R50)
      continue;
    }
    under[static_cast<std::size_t>(row.group)].insert(hit.conductor);
  }
  c.group_off.assign(1, 0);
  for (const auto &set : under)
  {
    if (set.empty())
    {
      return false;  // GROUP-UNMAPPED
    }
    c.group_conductors.insert(c.group_conductors.end(), set.begin(), set.end());
    c.group_off.push_back(static_cast<std::int64_t>(c.group_conductors.size()));
  }
  return true;
}

std::vector<LibraryLookup::Pair3D> LibraryLookup::Pairs3D(const LookupOwner3D &owner,
                                                          std::int64_t *window_rows) const
{
  std::vector<Pair3D> pairs;
  // Decided before any search (8.1, 8.2): no pair is tested.
  if (owner.tier == split::kTierRawTruncCond || owner.own_count ||
      (owner.substrate_side != 1 && owner.substrate_side != -1))
  {
    return pairs;
  }
  const auto &p = owner.problem;
  if (const auto failed = CheckProblem3D(p); !failed.empty())
  {
    throw LookupInputError("identification v2 lookup: owner " +
                           std::to_string(owner.owner) + "'s problem: " + failed);
  }
  // M2 (7.3): the bucket, the finder's window (wider than its admission by the first
  // number: it only adds candidates), the admission; the exact distance per pair is
  // Decide3D's.
  const double t = kMatchingToleranceR, window = 2.0 * (t + 2.0e-7);
  const auto bucket = buckets3d_.find(BucketKey3D(p, t));
  for (std::size_t im = 0; bucket != buckets3d_.end() && im < p.readings.size(); im++)
  {
    const auto &rows = bucket->second;
    const auto f = FinderNumbers3D(p, static_cast<int>(im));
    auto it = std::lower_bound(rows.begin(), rows.end(), f.V.at(0) - window,
                               [](const Reading3DRow &r, double v) { return r.v0 < v; });
    for (; it != rows.end() && it->v0 <= f.V.at(0) + window; ++it)
    {
      if (window_rows)
      {
        (*window_rows)++;
      }
      if (FinderAdmits3D(finders_[it->entry][it->reading], f, t))
      {
        pairs.push_back({it->entry, it->reading, static_cast<std::int32_t>(im)});
      }
    }
  }
  return pairs;
}

Decision LibraryLookup::Decide3D(const Problem3D &owner, const Problem3D &entry,
                                 bool checked, std::int32_t reading, std::int32_t i_m)
{
  // The owner's problem passed its check in Pairs3D; an entry's that passed its own is
  // not checked again at every reading pair (the same decision: Within3DChecked).
  return checked ? Within3DChecked(owner, i_m, entry, reading, kMatchingToleranceR)
                 : Within3D(owner, i_m, entry, reading, kMatchingToleranceR);
}

LookupAnswer LibraryLookup::Find3D(const LookupOwner3D &owner,
                                   const PlaneMetalFunction &metal)
{
  const std::vector<Pair3D> pairs = Pairs3D(owner);
  std::vector<Decision> decisions;
  decisions.reserve(pairs.size());
  for (const auto &pair : pairs)
  {
    decisions.push_back(Decide3D(owner.problem, *library_.entries[pair.entry].problem,
                                 problem_checked_[pair.entry] != 0, pair.reading,
                                 pair.i_m));
  }
  return Find3D(owner, metal, pairs, decisions);
}

LookupAnswer LibraryLookup::Find3D(const LookupOwner3D &owner,
                                   const PlaneMetalFunction &metal,
                                   std::span<const Pair3D> tested,
                                   std::span<const Decision> decisions)
{
  LookupAnswer answer;
  const auto decided = [&answer](LookupReason reason, const std::string &cause)
  {
    answer.reason = answer.fallback = reason;
    answer.cause = answer.fallback_cause = cause;
    return answer;
  };
  // Decided before any search (8.1, 8.2): P5's RAW and CONDUCTORS owners, an undecided
  // sheet.
  if (owner.tier == split::kTierRawTruncCond)
  {
    return decided(LookupReason::kTruncCond, "");
  }
  if (owner.own_count)
  {
    return decided(LookupReason::kOwnCount, "");
  }
  if (owner.substrate_side != 1 && owner.substrate_side != -1)
  {
    return decided(LookupReason::kSheetSide, owner.sheet);
  }
  const auto &p = owner.problem;
  if (tested.size() != decisions.size())
  {
    throw std::logic_error(
        "identification v2 lookup: Find3D's pairs and their decisions differ in number");
  }
  // The pairs within t by entry, and the pairs refused as input, in Pairs3D's order.
  std::map<std::size_t, std::vector<ReadingPair>> matched;
  for (std::size_t k = 0; k < tested.size(); k++)
  {
    const Pair3D &pair = tested[k];
    const Decision &d = decisions[k];
    if (d.within)
    {
      matched[pair.entry].push_back({pair.reading, pair.i_m});
    }
    else if (d.cause == static_cast<std::uint8_t>(Cause3D::kInput))
    {
      answer.refused.push_back({static_cast<std::int64_t>(pair.entry), pair.reading,
                                static_cast<std::int64_t>(pair.i_m)});
    }
  }
  std::vector<std::size_t> within;
  for (auto &[i, pairs] : matched)
  {
    std::sort(pairs.begin(), pairs.end(), [](const ReadingPair &a, const ReadingPair &b)
              { return std::tie(a.i_r, a.i_m) < std::tie(b.i_r, b.i_m); });
    within.push_back(i);
  }
  // M4: the scan in stored rank; the first failure in rank names the answer.
  bool failed = false;
  for (const auto i : InRank(library_, within))
  {
    const auto &entry = library_.entries[i];
    const auto fail = [&](LookupReason reason, const std::string &cause)
    {
      if (!failed && answer.candidates.empty())
      {
        answer.fallback = reason, answer.fallback_cause = cause;
      }
      if (!failed)
      {
        answer.reason = reason, answer.cause = cause;
      }
      failed = true;
    };
    if (entry.build.row.state != "BUILT")
    {
      fail((entry.build.row.state == "WALL") ? LookupReason::kWall
                                             : LookupReason::kNotBuilt,
           NotBuiltCause(entry));
      continue;
    }
    if (entry.refusal)
    {
      fail(LookupReason::kStamp, entry.refusal->check);
      continue;
    }
    // M6, THE READING (7.5): of the matched pairs, the one whose placed representative box
    // lies nearest the member's own box; without a box on either side the first pair.
    LookupCandidate c;
    c.entry = i;
    const auto &pairs = matched.at(i);
    Placement member;
    member.owner = owner.owner, member.z = owner.z,
    member.substrate_side = owner.substrate_side;
    std::vector<PlacedFrame> frames;
    for (const auto &rp : pairs)
    {
      member.origin = p.readings[static_cast<std::size_t>(rp.i_m)].O;
      member.frame = p.readings[static_cast<std::size_t>(rp.i_m)].M;
      if (const auto f = ComposePlacedFrame(member, {rp.i_r, rp.i_m}, entry.build))
      {
        frames.push_back(*f);
      }
    }
    if (frames.size() != pairs.size())
    {
      fail(LookupReason::kStamp, "READING");
      continue;
    }
    std::size_t taken = 0;
    c.reading_no_box = !(owner.box && entry.record_box);
    if (!c.reading_no_box && pairs.size() > 1)
    {
      const auto rep = RepresentativeBoxCorners(entry.record);
      std::vector<std::array<double, 8>> placed(pairs.size());
      for (std::size_t k = 0; k < pairs.size(); k++)
      {
        for (int j = 0; j < 4; j++)
        {
          const double x[3] = {rep[2 * j], rep[2 * j + 1], frames[k].z0};
          const auto u = PlacedPoint(frames[k], x);
          placed[k][2 * j] = u[0], placed[k][2 * j + 1] = u[1];
        }
      }
      // THE TIE's magnitudes, as this twin holds them (READING-TIE.md): X of the pairs'
      // member origins and the two K-record frame origins; W of both boxes and the pairs'
      // stored (build-frame) representative origins O', |O'|_1.
      double X = 0.0, W = 0.0;
      for (const double v : {p.k.frame_O[0], p.k.frame_O[1], entry.record.frame_O[0],
                             entry.record.frame_O[1]})
      {
        X = std::max(X, std::abs(v));
      }
      for (int j = 0; j < 4; j++)
      {
        W = std::max({W, std::abs(entry.record.box[j]), std::abs(p.k.box[j])});
      }
      for (const auto &rp : pairs)
      {
        const auto &O = p.readings[static_cast<std::size_t>(rp.i_m)].O;
        X = std::max({X, std::abs(O[0]), std::abs(O[1])});
        const auto &Or = entry.build.entry.at("problem").at("frames").at(rp.i_r).at("O");
        W = std::max(W, std::abs(Or[0].get<double>()) + std::abs(Or[1].get<double>()));
      }
      taken = NearestPlacedBox(placed, p.k.corners, ReadingTieBound(X, W));
    }
    c.reading = pairs[taken];
    c.placed = frames[taken];
    std::string check;
    if (!MapGroups(c, owner, entry, metal, check))
    {
      fail(check.empty() ? LookupReason::kGroupUnmapped : LookupReason::kStamp, check);
      continue;
    }
    // M3 ON THE ONE COUNT (ME-R41): the entry's record against the member's kModeCount
    // (the stored K is never read here; vacuous when the library holds the one count).
    if (entry.record.K < kModeCount)
    {
      fail(LookupReason::kKShort, "");
      continue;
    }
    for (const auto &declared : options_.boxes)
    {
      c.box_entry.push_back(FindBoxEntry(entry.build.row.name, owner.record, declared));
    }
    const auto plan = owner.plan_reading.find(entry.build.row.name);
    c.reading_differs =
        plan != owner.plan_reading.end() &&
        (plan->second.i_r != c.reading.i_r || plan->second.i_m != c.reading.i_m);
    if (!failed && answer.candidates.empty())
    {
      answer.fallback = LookupReason::kStamp, answer.fallback_cause.clear();
    }
    answer.candidates.push_back(std::move(c));
  }
  CountRefused(library_, within, std::nullopt, answer);
  if (!answer.candidates.empty())
  {
    answer.reason = LookupReason::kServed, answer.cause.clear();
  }
  return answer;
}

LookupAnswer LibraryLookup::FindStation(const LookupStation &station,
                                        std::int64_t *pairs_tested) const
{
  LookupAnswer answer;
  if (station.substrate_side != 1 && station.substrate_side != -1)
  {
    answer.reason = answer.fallback = LookupReason::kSheetSide;
    answer.cause = answer.fallback_cause = station.sheet;
    return answer;
  }
  if (const auto failed = CheckSectionProblem(station.problem); !failed.empty())
  {
    throw LookupInputError("identification v2 lookup: station " +
                           std::to_string(station.station) + "'s problem: " + failed);
  }
  std::vector<std::size_t> within;
  const auto candidates = SectionCandidates(station.problem);
  if (pairs_tested)
  {
    *pairs_tested += static_cast<std::int64_t>(candidates.size());
  }
  const SectionReading2D station_reading(station.problem, kMatchingToleranceR);
  for (const auto i : candidates)  // in bucket order: the plain scan's order
  {
    // The station passed its check above; an entry that passed its own is not checked
    // again at every pair, and what the decision reads of the station alone or of the
    // entry alone is made once, not once a pair (the same decision: Within2DRead).
    const SectionProblem &section = *library_.entries[i].section;
    const auto d = section_checked_[i]
                       ? Within2DRead(station_reading, *section_readings_[i], true)
                       : Within2D(station.problem, section, kMatchingToleranceR);
    if (d.within)
    {
      within.push_back(i);
    }
    else if (d.cause == static_cast<std::uint8_t>(Cause2D::kInput))
    {
      answer.refused.push_back({static_cast<std::int64_t>(i), 0, 0});
    }
  }
  bool failed = false;
  std::optional<std::size_t> wall;  // the first WALL within t in rank
  for (const auto i : InRank(library_, within))
  {
    const auto &entry = library_.entries[i];
    const auto fail = [&](LookupReason reason, const std::string &cause)
    {
      if (!failed && answer.candidates.empty())
      {
        answer.fallback = reason, answer.fallback_cause = cause;
      }
      if (!failed)
      {
        answer.reason = reason, answer.cause = cause;
      }
      failed = true;
    };
    const auto &state = entry.build.row.state;
    if (state == "WALL")
    {
      // A WALL representative within t ends the search: THE ANSWER IS WALL (M4), and so
      // after P7's read refuses every candidate before it.
      answer.reason = answer.fallback = LookupReason::kWall;
      answer.cause.clear(), answer.fallback_cause.clear();
      wall = i;
      break;
    }
    if (state != "BUILT")
    {
      fail(LookupReason::kNotBuilt, NotBuiltCause(entry));
      continue;
    }
    if (entry.refusal)
    {
      fail(LookupReason::kStamp, entry.refusal->check);
      continue;
    }
    if (entry.record.K < kModeCount)
    {
      fail(LookupReason::kKShort, "");
      continue;
    }
    LookupCandidate c;
    c.entry = i;
    c.reading = {0, 0};
    const auto &e = entry.build.entry;
    c.placed.s_z = SectionStationSz(station.substrate_side);  // WR-R22: a section's
    // WR-R54: the stored contact places the station's own cross-section does not hold.
    c.unread_places = SectionUnreadPlaces(station.problem, *entry.section);
    for (const auto &declared : options_.boxes)
    {
      c.box_entry.push_back(FindBoxEntry(entry.build.row.name, station.smp, declared));
    }
    if (answer.candidates.empty())
    {
      const auto &flags = e.at("flags");
      answer.clipped = std::find(flags.begin(), flags.end(), "CLIPPED-BOX") != flags.end();
      if (!failed)
      {
        answer.fallback = LookupReason::kStamp, answer.fallback_cause.clear();
      }
    }
    answer.candidates.push_back(std::move(c));
  }
  CountRefused(library_, within, wall, answer);
  if (!answer.candidates.empty())
  {
    answer.reason = LookupReason::kServed, answer.cause.clear();
  }
  return answer;
}

}  // namespace palace::identv2
