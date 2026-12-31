// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2maxwellruncheck.hpp"

#include <algorithm>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <fmt/format.h>
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2library.hpp"
#include "utils/communication.hpp"
#include "utils/outputfile.hpp"
#include "utils/tablecsv.hpp"

namespace palace::identv2
{

namespace
{

constexpr std::array<const char *, 4> kKindWords = {"SERVED", "OWN", "GROUND", "OTHER"};

// The rows' bytes for the gather: every field in order, a size before each list.
struct Writer
{
  std::vector<char> out;
  template <class T>
  void Put(const T &v)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    const char *p = reinterpret_cast<const char *>(&v);
    out.insert(out.end(), p, p + sizeof(T));
  }
  void Put(const std::string &s)
  {
    Put(static_cast<std::int64_t>(s.size()));
    out.insert(out.end(), s.begin(), s.end());
  }
  void Put(const MaxwellRunPiece &p)  // field by field: no padding byte is sent
  {
    Put(p.group), Put(p.sheet), Put(p.kind), Put(p.x0), Put(p.x1);
  }
  template <class T>
  void Put(const std::vector<T> &v)
  {
    Put(static_cast<std::int64_t>(v.size()));
    for (const auto &x : v)
    {
      Put(x);
    }
  }
};

struct Reader
{
  std::string_view in;
  std::size_t at = 0;
  void Need(std::size_t bytes)
  {
    if (bytes > in.size() - at)
    {
      throw std::logic_error("the Maxwell run checks' bytes end inside a field");
    }
  }
  template <class T>
  void Get(T &v)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    Need(sizeof(T));
    std::memcpy(&v, in.data() + at, sizeof(T));
    at += sizeof(T);
  }
  void Get(std::string &s)
  {
    std::int64_t n = 0;
    Get(n);
    Need(static_cast<std::size_t>(n));
    s.assign(in.data() + at, static_cast<std::size_t>(n));
    at += static_cast<std::size_t>(n);
  }
  void Get(MaxwellRunPiece &p)
  {
    Get(p.group), Get(p.sheet), Get(p.kind), Get(p.x0), Get(p.x1);
  }
  template <class T>
  void Get(std::vector<T> &v)
  {
    std::int64_t n = 0;
    Get(n);
    Need(static_cast<std::size_t>(n));  // every element at least one byte
    v.resize(static_cast<std::size_t>(n));
    for (auto &x : v)
    {
      Get(x);
    }
  }
};

void PutRow(Writer &w, const MaxwellRunCheck &r)
{
  w.Put(r.field), w.Put(r.run), w.Put(r.build), w.Put(r.cause), w.Put(r.defect);
  w.Put(r.reading), w.Put(r.contact), w.Put(r.wall_scale), w.Put(r.misclosure);
  w.Put(r.misclosure_rel), w.Put(r.polyline), w.Put(r.xi0), w.Put(r.xi1);
  w.Put(r.list), w.Put(r.key), w.Put(r.pieces);
  w.Put(r.foot), w.Put(r.foot_group), w.Put(r.foot_point), w.Put(r.foot_paths);
  w.Put(r.reading_own), w.Put(r.misclosure_own), w.Put(r.uncovered);
}

MaxwellRunCheck GetRow(Reader &r)
{
  MaxwellRunCheck x;
  r.Get(x.field), r.Get(x.run), r.Get(x.build), r.Get(x.cause), r.Get(x.defect);
  r.Get(x.reading), r.Get(x.contact), r.Get(x.wall_scale), r.Get(x.misclosure);
  r.Get(x.misclosure_rel), r.Get(x.polyline), r.Get(x.xi0), r.Get(x.xi1);
  r.Get(x.list), r.Get(x.key), r.Get(x.pieces);
  r.Get(x.foot), r.Get(x.foot_group), r.Get(x.foot_point), r.Get(x.foot_paths);
  r.Get(x.reading_own), r.Get(x.misclosure_own), r.Get(x.uncovered);
  return x;
}

// A held section's wall groups' pieces: group k's SMP intervals of its rep_conductors.
std::vector<MaxwellRunPiece> PiecesOf(const StoredBuild &build)
{
  SectionProblem p;
  if (ReadSmpSectionProblem(build.entry.at("smp"), p))
  {
    return {};  // refused: the run's own word says so (GROUPS); no piece shown
  }
  const auto groups = build.entry.at("rep_conductors").get<std::vector<std::vector<int>>>();
  std::vector<MaxwellRunPiece> out;
  for (std::size_t k = 0; k < groups.size(); k++)
  {
    for (std::uint8_t j = 0; j < 2; j++)
    {
      for (std::size_t i = 0; i < p.x0[j].size(); i++)
      {
        const auto &g = groups[k];
        if (std::find(g.begin(), g.end(), p.group[j].at(i)) != g.end())
        {
          out.push_back({static_cast<std::int32_t>(k), j, p.kind[j].at(i), p.x0[j][i],
                         p.x1[j].at(i)});
        }
      }
    }
  }
  return out;
}

}  // namespace

void MaxwellRunEntries(std::vector<MaxwellRunCheck> &rows, const HeldEntries &held)
{
  std::map<std::string, std::vector<MaxwellRunPiece>> pieces;  // once a build
  for (auto &row : rows)
  {
    const auto it = held.builds.find(row.build);
    if (it == held.builds.end())
    {
      continue;  // not held: the run's own word (no entry served)
    }
    row.list = it->second.row.family, row.key = it->second.row.key;
    if (row.cause != "-" && row.cause != "DEFECT" && row.cause != "CONTACT" &&
        row.cause != "READING")
    {
      continue;  // the run's own word: its section not read
    }
    auto at = pieces.find(row.build);
    if (at == pieces.end())
    {
      at = pieces.emplace(row.build, PiecesOf(it->second)).first;
    }
    row.pieces = at->second;
  }
}

std::string MaxwellRunGroups(std::span<const MaxwellRunPiece> pieces,
                             std::span<const SectionProblem *const> members, double t_um,
                             bool &tied)
{
  tied = false;
  if (pieces.empty())
  {
    return "-";
  }
  // Per piece the member groups it overlaps by more than 2 t at any station; per station
  // and stored group the member groups its pieces overlap (two or more: tied).
  std::vector<std::set<std::int32_t>> at_piece(pieces.size());
  for (const SectionProblem *m : members)
  {
    std::map<std::int32_t, std::set<std::int32_t>> at_group;
    for (std::size_t q = 0; m && q < pieces.size(); q++)
    {
      const auto &x = pieces[q];
      const std::size_t j = x.sheet;
      for (std::size_t i = 0;
           j < 2 && i < m->x0[j].size() && i < m->x1[j].size() && i < m->group[j].size();
           i++)
      {
        if (std::min(x.x1, m->x1[j][i]) - std::max(x.x0, m->x0[j][i]) > 2.0 * t_um)
        {
          at_piece[q].insert(m->group[j][i]);
          at_group[x.group].insert(m->group[j][i]);
        }
      }
    }
    for (const auto &[g, set] : at_group)
    {
      tied = tied || set.size() > 1;
    }
  }
  std::string out;
  for (std::size_t q = 0; q < pieces.size(); q++)
  {
    const auto &x = pieces[q];
    std::string to;
    for (const std::int32_t g : at_piece[q])
    {
      to += fmt::format("{}m{}", to.empty() ? "" : "+", g);
    }
    out += fmt::format("{}g{} {} {} [{} {}] -> {}", q == 0 ? "" : "; ", x.group,
                       x.sheet == 0 ? "own" : "facing", kKindWords.at(x.kind), x.x0, x.x1,
                       to.empty() ? "none" : to);
  }
  return out;
}

std::vector<MaxwellRunCheck>
MaxwellRunChecksOnRoot(MPI_Comm comm, const std::vector<MaxwellRunCheck> &rows,
                       const RouteHandOver &h, const LookupStations *stations,
                       std::span<const ServedStretch> plan,
                       std::span<const ServedRecord> whole, double t_um)
{
  Writer w;
  for (const auto &row : rows)
  {
    PutRow(w, row);
  }
  const auto all = Mpi::GatherLarge(w.out, 0, comm);
  std::vector<MaxwellRunCheck> out;
  std::string error;
  try
  {
    Reader r{std::string_view(all.data(), all.size())};
    while (r.at < all.size())
    {
      out.push_back(GetRow(r));
    }
    std::sort(out.begin(), out.end(), [](const auto &a, const auto &b)
              { return std::tie(a.field, a.run) < std::tie(b.field, b.run); });
    std::map<std::int64_t, const ServedStretch *> of_run;
    for (const auto &s : plan)
    {
      of_run.emplace(s.run, &s);
    }
    std::map<std::pair<std::uint8_t, std::int32_t>, std::vector<std::size_t>> at_stretch;
    for (std::size_t k = 0; stations && k < stations->problems.size(); k++)
    {
      at_stretch[{stations->claim_kind.at(k), stations->stretch.at(k)}].push_back(k);
    }
    std::map<std::pair<std::int64_t, std::int64_t>, std::array<double, kServedTypes>> thin;
    for (const auto &g : whole)
    {
      auto &t = thin[{g.run, g.record.field.field}];
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        t[T] += g.record.thin[T];
      }
    }
    std::map<std::int64_t, std::pair<std::string, bool>> groups;  // once a run
    for (std::size_t i = 0; Mpi::Root(comm) && i < out.size(); i++)
    {
      auto &x = out[i];
      const auto s = of_run.find(x.run);
      if (x.run < 0 || static_cast<std::size_t>(x.run) >= h.Whole().runs.size() ||
          s == of_run.end() || s->second->stretch.polyline != x.polyline ||
          s->second->stretch.xi0 != x.xi0 || s->second->stretch.xi1 != x.xi1 ||
          (i > 0 && out[i - 1].field == x.field && out[i - 1].run == x.run))
      {
        throw std::logic_error(
            fmt::format("run {} at field {} is not the plan's stretch of that run once",
                        x.run, x.field));
      }
      const StationRun &k = h.Whole().runs[static_cast<std::size_t>(x.run)];
      x.claim = k.claim_kind, x.stretch = k.stretch, x.s_lo = k.s_lo, x.s_hi = k.s_hi;
      auto g = groups.find(x.run);
      if (g == groups.end())
      {
        std::vector<const SectionProblem *> members;
        const auto st = at_stretch.find({k.claim_kind, k.stretch});
        for (std::size_t m = 0; st != at_stretch.end() && m < st->second.size(); m++)
        {
          const std::size_t q = st->second[m];
          if (stations->s_lo.at(q) >= k.s_lo && stations->s_hi.at(q) <= k.s_hi)
          {
            members.push_back(&stations->problems[q].problem);
          }
        }
        bool tied = false;
        auto text = MaxwellRunGroups(x.pieces, members, t_um, tied);
        g = groups.emplace(x.run, std::make_pair(std::move(text), tied)).first;
      }
      x.groups = g->second.first;
      x.tied = x.pieces.empty() ? "-" : (g->second.second ? "yes" : "no");
      const auto t = thin.find({x.run, x.field});
      if (t == thin.end())
      {
        x.thin.fill(MaxwellRunCheck::kNaN);  // no record of the run at that field
        x.cause = (x.cause.empty() || x.cause == "-") ? "NOT-USED" : x.cause;  // M1 MINOR-5
      }
      else
      {
        x.thin = t->second;
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("the Maxwell run checks: ") + e.what() + "\n";
    out.clear();
  }
  StopOnAnyRank(comm, error);
  return out;
}

void WriteMaxwellRunChecks(const std::string &path, std::span<const MaxwellRunCheck> rows,
                           std::span<const SourceRawEnergies> raw)
{
  Table table;
  table.insert(Column::Integer("source", "source"));
  table.insert(Column::Integer("run", "run"));
  table.insert(Column::Integer("claim", "claim kind"));
  table.insert(Column::Integer("stretch", "stretch"));
  table.insert("s_lo", "s_lo (mesh units)");
  table.insert("s_hi", "s_hi (mesh units)");
  for (const char *name : {"list", "key", "build", "cause", "defect"})
  {
    table.insert(Column::Text(name, name));
  }
  table.insert("reading", "reading / scale");
  table.insert("contact", "contact departure");
  table.insert("wall_scale_V", "wall scale (V)");
  table.insert("misclosure_V", "misclosure (V)");
  table.insert("misclosure_rel", "misclosure / scale");
  table.insert("reading_own", "reading / own wall scale");  // M1 MAJOR-2
  table.insert("misclosure_own", "misclosure / own wall scale");
  table.insert("uncovered_um", "uncovered wall (um)");          // M1 MINOR-6
  table.insert("foot", "foot paths' difference / wall scale");  // WM-R33
  table.insert(Column::Integer("foot_group", "foot group"));
  table.insert("foot_x_um", "foot x (um)");
  table.insert("foot_y_um", "foot y (um)");
  for (const char *name :
       {"foot_path1_re_V", "foot_path1_im_V", "foot_path2_re_V", "foot_path2_im_V"})
  {
    table.insert(name, name);
  }
  table.insert(Column::Text("groups", "groups"));
  table.insert(Column::Text("tied", "tied"));
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    table.insert(fmt::format("thin_{}", kServedTypeNames[T]),
                 fmt::format("thin {} (J)", kServedTypeNames[T]));
  }
  for (const auto &r : rows)  // the rows' check first: a refused table touches no file
  {
    if (r.field < 0 || static_cast<std::size_t>(r.field) >= raw.size())
    {
      throw std::logic_error(fmt::format(
          "identification v2 Maxwell run checks: a row of field {} of {} sources", r.field,
          raw.size()));
    }
  }
  // Each column found once by its name (the rows' cells go to them directly).
  const std::array<Column *, 7> text_col = {
      &table["list"],   &table["key"],    &table["build"], &table["cause"],
      &table["defect"], &table["groups"], &table["tied"]};
  constexpr std::array<const char *, 22> kNumberColumns = {"source",
                                                           "run",
                                                           "claim",
                                                           "stretch",
                                                           "s_lo",
                                                           "s_hi",
                                                           "reading",
                                                           "contact",
                                                           "wall_scale_V",
                                                           "misclosure_V",
                                                           "misclosure_rel",
                                                           "reading_own",
                                                           "misclosure_own",
                                                           "uncovered_um",
                                                           "foot",
                                                           "foot_group",
                                                           "foot_x_um",
                                                           "foot_y_um",
                                                           "foot_path1_re_V",
                                                           "foot_path1_im_V",
                                                           "foot_path2_re_V",
                                                           "foot_path2_im_V"};
  std::array<Column *, kNumberColumns.size()> number_col{};
  for (std::size_t i = 0; i < kNumberColumns.size(); i++)
  {
    number_col[i] = &table[kNumberColumns[i]];
  }
  std::array<Column *, kServedTypes> thin_col{};
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    thin_col[T] = &table[fmt::format("thin_{}", kServedTypeNames[T])];
  }
  auto write_rows = [&](std::ostream &os)
  {
    TableRowStream out(table, os);
    for (const auto &r : rows)
    {
      const auto f = static_cast<std::size_t>(r.field);
      std::array<std::string, 7> text = {r.list,   CsvKey(r.key), r.build, r.cause,
                                         r.defect, r.groups,      r.tied};
      for (std::size_t t = 0; t < text.size(); t++)
      {
        std::string &cell = text[t];
        cell = cell.empty() ? std::string("-") : cell;  // an empty cell reads '-'
        // The table's text cells hold no comma (tablecsv.hpp): one is written ';'.
        std::replace(cell.begin(), cell.end(), ',', ';');
        *text_col[t] << std::move(cell);
      }
      const std::array<double, kNumberColumns.size()> number = {
          static_cast<double>(raw[f].source),
          static_cast<double>(r.run),
          static_cast<double>(r.claim),
          static_cast<double>(r.stretch),
          r.s_lo,
          r.s_hi,
          r.reading,
          r.contact,
          r.wall_scale,
          r.misclosure,
          r.misclosure_rel,
          r.reading_own,
          r.misclosure_own,
          r.uncovered,
          r.foot,
          static_cast<double>(r.foot_group),
          r.foot_point[0],
          r.foot_point[1],
          r.foot_paths[0],
          r.foot_paths[1],
          r.foot_paths[2],
          r.foot_paths[3]};
      for (std::size_t i = 0; i < number.size(); i++)
      {
        *number_col[i] << number[i];
      }
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        *thin_col[T] << r.thin[T];
      }
      out.EndRow();
    }
  };
  WriteOutputFile(path, write_rows);
}

}  // namespace palace::identv2
