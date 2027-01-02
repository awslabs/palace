// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2.hpp"

#include <array>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2stageb.hpp"
#include "models/identificationv2statement.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/outputdir.hpp"

namespace palace::identv2
{

namespace
{

// The passes of the seam in this process, each dumped as its own iteration<k> (ruling
// P0-R5: an adaptive run passes once, so a run dumps iteration1).
int seam_passes = 0;

// The next pass's dump directory (design note 7): <output>/diagnostics/identification-v2/
// iteration<k>, k counting this process's passes.
fs::path NextDumpDirectory(const IoData &iodata)
{
  return fs::path(iodata.problem.output) / "diagnostics" / "identification-v2" /
         fmt::format("iteration{:d}", ++seam_passes);
}

// The edge stage's lines (root only): what was gathered and what it cost, the tolerance,
// and the sub-edges by class with the information rows of the array core.
void PrintEdgeStage(MPI_Comm comm, const EdgeStageResult &stage, double seconds)
{
  const EdgeClassification &c = stage.classification;
  std::array<std::int64_t, 9> by_class{};
  for (const auto k : c.edge_class)
  {
    by_class[k]++;
  }
  for (const auto k : c.diel_class)
  {
    by_class[k]++;
  }
  Mpi::Print(comm,
             "IDENTIFICATION v2: edge stage: {:d} triangles ({:d} B) gathered on the root "
             "from {:d} ranks; root memory {:d} B before; process high-water mark {:d} B "
             "before, {:d} B after; {:.2f} s\n",
             stage.triangles, stage.gathered_bytes, Mpi::Size(comm),
             stage.root_memory_before, stage.root_high_water_before,
             stage.root_high_water_after, seconds);
  Mpi::Print(comm,
             "IDENTIFICATION v2: X = {:.17g}, R = {:.17g}, tol = {:.17g} (nondimensional); "
             "{:d} welded nodes, {:d} sub-edges\n",
             stage.X, stage.R, FilterTolerance(stage.X, stage.R), c.node.size(),
             c.edge.size());
  Mpi::Print(comm,
             "IDENTIFICATION v2: sub-edges by class: S {:d}, P {:d}, C {:d}, W {:d}, "
             "UNDECIDED {:d}, INTERIOR {:d}, NONE {:d}; dielectric DIEL {:d}, "
             "DIEL-UNDECIDED {:d}\n",
             by_class[kClassS], by_class[kClassP], by_class[kClassC], by_class[kClassW],
             by_class[kClassUndecided], by_class[kClassInterior], by_class[kClassNone],
             by_class[kClassDiel], by_class[kClassDielUndecided]);
  Mpi::Print(comm,
             "IDENTIFICATION v2: triangles dropped: {:d} degenerate, {:d} untagged faces "
             "equal to a boundary triangle; {:d} merged ({:d} of different attributes); "
             "{:d} edges whose metal faces differ in attribute; quadrilateral faces left "
             "out: {:d} metal or truncation, {:d} other\n",
             c.degenerate_dropped, c.untagged_dropped, c.merged,
             c.merged_different_attribute, c.edge_attribute_differs,
             stage.quadrilateral_boundary, stage.quadrilateral_other);
  const ChainSet &ch = stage.chains;
  Mpi::Print(comm,
             "IDENTIFICATION v2: chains: {:d} ({:d} loops, {:d} open; ends {:d} END, {:d} "
             "JUNCTION); raw nodes {:d}, kept by the exact filter {:d}; metal-side nodes "
             "{:d}; loop starts provisional (the smallest kept node)\n",
             ch.chains.size(), ch.loops, std::int64_t(ch.chains.size()) - ch.loops,
             ch.end_ends, ch.junction_ends, ch.raw_nodes, ch.kept_nodes,
             ch.metal_side_nodes);
}

// THE PERIMETER TABLE (design note 6; lengths in mesh units: the classification's x the
// relative scale) and the two load-time lines (SPEC S1.10; design note 5.1, 5.2).
void PrintPerimeterTable(MPI_Comm comm, const EdgeStageResult &stage, double length_scale)
{
  const PerimeterLengths p = EdgeLengths(stage.classification);
  const double k = length_scale;
  Mpi::Print(
      comm,
      "IDENTIFICATION v2: perimeter table (mesh units): S {:.9g}, P {:.9g}, C {:.9g}, W "
      "{:.9g}, UNDECIDED {:.9g}; Gamma = S + P {:.9g}; metal edges {:.9g}; "
      "unclassified {:.9g}; DIEL {:.9g}, DIEL-UNDECIDED {:.9g}\n",
      k * p.s, k * p.p, k * p.c, k * p.w, k * p.undecided, k * p.gamma, k * p.metal,
      k * p.unclassified, k * p.diel, k * p.diel_undecided);
  Mpi::Print(comm, "{}",
             CoordinateQuantumLine(stage.file_digits, stage.file_max_abs,
                                   FilterTolerance(stage.X, stage.R) * length_scale));
  Mpi::Print(comm,
             "IDENTIFICATION v2: {:d} raw edge nodes within [tol/4, 4 tol] of their raw "
             "neighbours' segment, on {:d} chains\n",
             stage.chains.nearband_nodes, stage.chains.nearband_chains);
}

// The statement stage's cost on the root (stage.json, P1's keys' form; design note 8.2):
// the root's resident memory and the process high-water mark before it, the mark after the
// dump's reading, and the seconds of the dump's reading (the classification's are the
// result's).
struct StatementStageCost
{
  long memory_before = 0, high_water_before = 0, high_water_after = 0;
  double dump_seconds = 0.0, fold_seconds = 0.0;
};

// The fold decision's edge counts (ruling P2-R33): the UNDECIDED edges read and how they
// end (the facets, F, F_box), the DIEL-UNDECIDED ones (DIEL, dropped), and the second
// form's ties at a branch and sections at the bound.
std::map<std::string, std::int64_t> FoldEdgeCounts(const FoldDecision &folds)
{
  std::map<std::string, std::int64_t> n{
      {"FoldEdgesUndecided", 0}, {"FoldEdgesSmooth", 0},        {"FoldEdgesF", 0},
      {"FoldEdgesFBox", 0},      {"FoldEdgesDielUndecided", 0}, {"FoldEdgesDiel", 0},
      {"FoldEdgesDropped", 0},   {"FoldBranchTies", 0},         {"FoldTieBounds", 0}};
  for (const auto &e : folds.edges)
  {
    n[e.diel ? "FoldEdgesDielUndecided" : "FoldEdgesUndecided"]++;
    n["FoldEdgesSmooth"] += (e.after == FoldAfter::kInterior) ? 1 : 0;
    n["FoldEdgesF"] += (e.after == FoldAfter::kF || e.after == FoldAfter::kFBox) ? 1 : 0;
    n["FoldEdgesFBox"] += (e.after == FoldAfter::kFBox) ? 1 : 0;
    n["FoldEdgesDiel"] += (e.after == FoldAfter::kDiel) ? 1 : 0;
    n["FoldEdgesDropped"] += (e.after == FoldAfter::kDropped) ? 1 : 0;
    n["FoldBranchTies"] += e.branch_tie ? 1 : 0;
    n["FoldTieBounds"] += e.tie_bound ? 1 : 0;
  }
  return n;
}

// The fold decision's console line (root only; ruling P2-R33): the edges read and how they
// end, then the perimeter table after the fold in P1's line form (mesh units), the seconds.
void PrintFoldStage(MPI_Comm comm, const FoldDecision &folds, double length_scale,
                    double seconds)
{
  auto n = FoldEdgeCounts(folds);
  const FoldPerimeter &p = folds.perimeter;
  const double k = length_scale;
  Mpi::Print(
      comm,
      "IDENTIFICATION v2: fold decision (package P2) on the root: {:d} UNDECIDED edges "
      "({:d} SMOOTH, {:d} F of them F_box {:d}), {:d} DIEL-UNDECIDED ({:d} DIEL, {:d} "
      "dropped); perimeter table after it (mesh units): S {:.9g}, P {:.9g}, C {:.9g}, "
      "F {:.9g}, F_box {:.9g}, W {:.9g}, UNDECIDED {:.9g}; Gamma = S + P {:.9g}; "
      "metal edges {:.9g}; unclassified {:.9g}; DIEL {:.9g}, DIEL-UNDECIDED {:.9g}; "
      "{:.2f} s\n",
      n["FoldEdgesUndecided"], n["FoldEdgesSmooth"], n["FoldEdgesF"], n["FoldEdgesFBox"],
      n["FoldEdgesDielUndecided"], n["FoldEdgesDiel"], n["FoldEdgesDropped"], k * p.s,
      k * p.p, k * p.c, k * p.f, k * p.f_box, k * p.w, k * p.undecided, k * p.gamma,
      k * p.metal, k * p.unclassified, k * p.diel, k * p.diel_undecided, seconds);
}

// The statement stage's console block (root only): the chains read, their members by class,
// the points dumped, the scale and the guard's domain; the root's memory and the seconds.
void PrintStatementStage(MPI_Comm comm, const StatementStageResult &st,
                         const StatementDump &dump, const StatementStageCost &cost)
{
  std::int64_t z_plane = 0, turn = 0;
  for (const auto &c : st.chains)
  {
    z_plane += c.frame.z_plane ? 1 : 0;
  }
  const auto read = std::int64_t(st.chains.size());
  const std::int64_t metal_right = StatementChainsMetalOnRight(st);
  for (const auto cls : dump.member_cls)
  {
    turn += (cls == std::uint8_t(MemberClass::kTurn)) ? 1 : 0;
  }
  const auto members = std::int64_t(dump.member_cls.size());
  Mpi::Print(
      comm,
      "IDENTIFICATION v2: class statement (package P2) on the root: {:d} chains after the "
      "fold read, {:d} in their planes z = const and {:d} in their own plane's frame ({:d} "
      "of them not within the length guard of it); {:d} with the metal on the right; {:d} "
      "members ({:d} TURN, {:d} WINDOW); {:d} points dumped (the kept nodes and the "
      "members' ends); scale 1.9 / R = {:.17g}, X = {:.17g} statement um\n",
      read, z_plane, read - z_plane, std::int64_t(st.non_planar.size()), metal_right,
      members, turn, members - turn, std::int64_t(dump.s.size()), st.scale, st.X);
  // the named limit L-FOLD (R19I-R39 (2)): the chords below R / 32 that the collapse reads,
  // after the exact node filter, printed once; a nonzero count is a CHECK on its chains
  std::int64_t short_chords = 0;
  std::string with;
  std::size_t n_with = 0;
  for (const auto &c : st.chains)
  {
    short_chords += std::int64_t(c.reading.atoms.short_chords);
    if (c.reading.atoms.short_chords > 0 && n_with++ < 20)
    {
      with += (with.empty() ? "" : ", ") + std::to_string(c.chain);
    }
  }
  Mpi::Print(comm,
             "IDENTIFICATION v2: class statement: {:d} chords below R / 32 after the exact "
             "node filter on {:d} chains (the named limit L-FOLD)\n",
             short_chords, std::int64_t(n_with));
  if (short_chords > 0)
  {
    Mpi::Print(
        comm,
        "IDENTIFICATION v2: CHECK: chords below R / 32 present: a fold can hide there "
        "only with nanometre node noise (chains {}{})\n",
        with, n_with > 20 ? " and " + std::to_string(n_with - 20) + " more" : "");
  }
  Mpi::Print(comm,
             "IDENTIFICATION v2: class statement: root memory {:d} B before; process "
             "high-water mark {:d} B before, {:d} B after; {:.2f} s, the dump's reading "
             "{:.2f} s\n",
             cost.memory_before, cost.high_water_before, cost.high_water_after, st.seconds,
             cost.dump_seconds);
}

// P2's keys in the pass's stage.json (P1's file of what depends on the rank count, the
// partition and the host): the statement's seconds, its dump's reading's, the root's
// memory; the chains read with the metal on their right (ruling P2-R31 (2)); the fold
// decision's seconds (DecideFolds and the rebuild), its edge counts and the name and sha256
// of its perimeter file (ruling P2-R33).
void AddStatementStageKeys(std::string &stage_json, const StatementStageResult &st,
                           const StatementStageCost &cost, const FoldDecision &folds,
                           const std::string &fold_perimeter)
{
  auto run = nlohmann::json::parse(stage_json);
  run["StatementChainsMetalOnRight"] = StatementChainsMetalOnRight(st);
  run["StatementSeconds"] = st.seconds;
  run["StatementDumpSeconds"] = cost.dump_seconds;
  run["StatementRootMemoryBefore"] = cost.memory_before;
  run["StatementRootProcessHighWaterMarkBefore"] = cost.high_water_before;
  run["StatementRootProcessHighWaterMarkAfter"] = cost.high_water_after;
  run["FoldSeconds"] = cost.fold_seconds;
  for (const auto &[key, n] : FoldEdgeCounts(folds))
  {
    run[key] = n;
  }
  run["FoldPerimeterFile"] = "fold_perimeter.json";
  run["FoldPerimeterSha256"] = Sha256Hex(fold_perimeter);
  stage_json = run.dump(2) + "\n";
}

// A NAMED STOP BEFORE P2's STATEMENT (the fold page's FoldFormStop, package P3's needle;
// rulings P2-R29 (1), P3-R25 (Q1)): when the root has one, P1's files (made before the
// fold) are written in the pass's directory, as without package P2 (P2's stage has not
// completed: ruling P2-R41), then every process stops with the root's text.
void StopAfterEdgeStage(MPI_Comm comm, const IoData &iodata,
                        const std::map<std::string, std::string> &files,
                        const std::string &stop)
{
  int stopping = stop.empty() ? 0 : 1;
  Mpi::Broadcast(1, &stopping, 0, comm);
  if (!stopping)
  {
    return;
  }
  const fs::path dir = NextDumpDirectory(iodata);
  EnsureDirectory(dir, comm);
  if (Mpi::Root(comm))
  {
    WriteEdgeStageDump(dir, files);
  }
  StopOnRootText(comm, stop);
}

// PACKAGE P3's STAGE on the root (design note 12; rulings P3-R24 (C), P3-R25): the arm
// table checked first (a stop: its text returned, the files untouched), then the map of
// every chain the statement read (LayersOf on the rows P2's plane rule reads); its lines
// printed, its files merged into the pass's. Returns the stop's text (empty: none): an
// exception of the stage or its dump is a named stop too, P3's files not merged
// (MINORS-OWED 27), among them a table form that no branch of the pinned statement serves,
// once reached (TABLE-UNSUPPORTED by its name, R19I-R31 Q5). extent_um: P3's layer
// extents, for package P3b's stage; held: the stage's result, kept by the caller (package
// P5's stage reads it).
std::string ProviderStageOnRoot(MPI_Comm comm, const StatementStageResult &statement,
                                const EdgeClassification &c, const ChainSet &chains,
                                std::span<const StatementDumpPoints> points,
                                std::map<std::string, std::string> &files,
                                std::vector<std::array<double, 2>> &extent_um,
                                ProviderStageResult &held, const RootSpread *spread)
{
  const ArmTable *table = nullptr;
  try
  {
    table = &StatementArmTable();
  }
  catch (const std::exception &err)
  {
    return err.what();
  }
  return StageStopText(
      "the provider stage (package P3)",
      [&]()
      {
        std::vector<std::vector<double>> raw;
        for (const EdgeChain &ch : chains.chains)
        {
          raw.push_back(RawRows(c, ch, statement.scale));
        }
        const long before = memory_reporting::GetPeakMemory();
        auto provider = RunProviderStage(statement, raw, points, *table, spread);
        provider.high_water_before = before;
        provider.high_water_after = memory_reporting::GetPeakMemory();
        Mpi::Print(comm, "{}\n{}\n{}\n", ArmTableStampLine(*table),
                   LayerLine(provider.layers), ProviderStageLine(provider));
        auto dump = ProviderDumpFiles(provider, statement.X, *table);
        files.merge(dump);
        extent_um = provider.layers.extent;
        held = std::move(provider);
      });
}

// THE MATCHING'S PARTS ON THE ROOT (a log line only): the root's clock read at the end of
// each part of the pass, so that the parts tile the pass's wall on the root; a part may
// hold named sub-parts the stage read itself. No value, count or choice reads them.
class MatchingParts
{
public:
  explicit MatchingParts(MPI_Comm comm)
    : root_(Mpi::Root(comm)), start_(Clock::now()), last_(start_)
  {
  }
  // The part since the last lap: its named sub-parts first, the rest named `name`; outside
  // the stages' units when `unit` is false.
  void Lap(std::string name, bool unit = true,
           std::vector<std::pair<std::string, double>> sub = {})
  {
    const auto now = Clock::now();
    double rest = std::chrono::duration<double>(now - last_).count();
    last_ = now;
    for (auto &[n, s] : sub)
    {
      rest -= s;
      parts_.push_back({std::move(n), s, true});
    }
    parts_.push_back({std::move(name), rest, unit});
  }
  std::string Line() const
  {
    if (!root_)
    {
      return {};
    }
    std::string units, names;
    double outside = 0.0;
    for (const auto &[n, s, unit] : parts_)
    {
      std::string &to = unit ? units : names;
      to += fmt::format("{}{} {:.3f} s", to.empty() ? "" : ", ", n, s);
      outside += unit ? 0.0 : s;
    }
    return fmt::format("Identification v2 matching, its parts on the root: {}; outside the "
                       "stages {:.3f} s ({}); in all {:.3f} s\n",
                       units, outside, names,
                       std::chrono::duration<double>(last_ - start_).count());
  }

private:
  using Clock = std::chrono::steady_clock;
  bool root_;
  Clock::time_point start_, last_;
  std::vector<std::tuple<std::string, double, bool>> parts_;
};

}  // namespace

std::int64_t StatementChainsMetalOnRight(const StatementStageResult &stage)
{
  std::int64_t n = 0;
  for (const auto &c : stage.chains)
  {
    n += c.reading.metal_left ? 0 : 1;
  }
  return n;
}

bool SwitchOn(const config::ElectrostaticSolverData::ResponseCorrectionData &request)
{
  return request.identification_v2;
}

LibraryRoute
RouteLibrary(const config::ElectrostaticSolverData::ResponseCorrectionData &request)
{
  if (!SwitchOn(request))
  {
    return LibraryRoute::kRecord;
  }
  // The Version alone (design note 14.3, MINOR-11): nothing else is read or checked here.
  std::ifstream input(request.library);
  const auto data = nlohmann::json::parse(input, nullptr, false);
  const bool version4 = data.is_object() && data.contains("Version") &&
                        data.at("Version").is_number_integer() &&
                        data.at("Version").get<std::int64_t>() == 4;
  return version4 ? LibraryRoute::kVersion4 : LibraryRoute::kRecord;
}

PassRadius PassRadiusOf(const IoData &iodata, const LibraryProcess &process)
{
  PassRadius r;
  r.R_um = (process.R_um > 0.0) ? process.R_um : kMatchingRadiusWithoutLibraryMicrometres;
  if (process.R > 0.0)
  {
    r.R = process.R;
    return r;
  }
  // R_um's shortest decimal (d.ddde+XX) with its exponent lowered by 6: metres, read back.
  std::array<char, 64> text{};
  const auto end = std::to_chars(text.data(), text.data() + text.size(), r.R_um,
                                 std::chars_format::scientific)
                       .ptr;
  const std::string digits(text.data(), end);
  const std::size_t e = digits.find('e');
  const std::string metres =
      digits.substr(0, e) + "e" + std::to_string(std::stoi(digits.substr(e + 1)) - 6);
  double R_m = 0.0;
  std::from_chars(metres.data(), metres.data() + metres.size(), R_m);
  r.R = iodata.units.Nondimensionalize<Units::ValueType::LENGTH>(R_m);
  return r;
}

std::shared_ptr<const ServingRoute>
RouteIdentification(const config::ElectrostaticSolverData::ResponseCorrectionData &request,
                    const IoData &iodata, const mfem::ParMesh &mesh,
                    const LibraryProcess &process, const Version4Run *version4)
{
  if (!SwitchOn(request))
  {
    return nullptr;
  }
  MPI_Comm comm = mesh.GetComm();
  Mpi::Print(comm, "{}", kSwitchOnLine);
  const PassRadius radius = PassRadiusOf(iodata, process);
  const double R = radius.R;
  MatchingParts parts(comm);
  const auto started = std::chrono::steady_clock::now();
  // Not const: on the root the fold decision reclassifies its classification in place, once
  // P1's files are made (ruling P2-R33 (i)).
  EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  parts.Lap("the edge stage");
  const double length_scale = iodata.units.GetMeshLengthRelativeScale();
  PrintEdgeStage(comm, stage, seconds);
  PrintPerimeterTable(comm, stage, length_scale);
  // PACKAGE P2 (design notes 7, 8): on the root alone (ruling P2-R4: measured first), after
  // the profile line: P1's files made from P1's stage, then the fold decision on its
  // classification (in place) and the chains rebuilt after it (ruling P2-R33 (i)), then the
  // class statement on those chains.
  // A REFUSED PROFILE (ruling P2-R41): P1's stage has completed, so its files are written
  // as without package P2 (the pass's directory, the same bytes), then the named stop ends
  // the run on every process alike: a later stage's stop does not erase an earlier stage's
  // files. The test reads the radius R stands for (R_um_of_R: never written) and then the
  // literal radius.R_um that every writer takes: both must be the profile's 1.9 um.
  const double R_um_of_R = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(R) * 1e6;
  const double R_um_tested = ProfileAccepted(R_um_of_R) ? radius.R_um : R_um_of_R;
  if (!ProfileAccepted(R_um_tested))
  {
    const fs::path dir = NextDumpDirectory(iodata);
    EnsureDirectory(dir, comm);
    if (Mpi::Root(comm))
    {
      WriteEdgeStageDump(dir,
                         EdgeStageDumpFiles(stage, length_scale, Mpi::Size(comm), seconds));
    }
  }
  StopOnProfile(R_um_tested);
  std::map<std::string, std::string> files;  // the pass's dump: P1's files, then P2's
  FoldDecision folds;
  std::string fold_perimeter;
  StatementStageResult statement;
  StatementDump statement_dump;
  StatementStageCost cost;
  ChainSet chains;
  StatementStageInput input;
  std::string stop;  // the root's named stop: the fold page's form (FoldFormStop), a needle
  // The fillets' arc-length table is built once a process, at its first use. Every rank,
  // the root included, builds it here at the same time, before the folds' spread: the
  // edges and chains the other ranks read in the spreads below then cost what they cost on
  // the root, and no rank waits in a spread for another's build (the table is a function
  // of constants: the same on every rank).
  stageb::ArcLengths();
  // The root's spread for the folds' readings (identificationv2spread.hpp): while the root
  // floods the surface around each undecided edge, the other ranks read the floods it
  // packs for them, until its Finish.
  RootSpread fold_spread(comm);
  if (Mpi::Root(comm))
  {
    files = EdgeStageDumpFiles(stage, length_scale, Mpi::Size(comm), seconds);
    cost.memory_before = memory_reporting::GetCurrentMemory();
    cost.high_water_before = memory_reporting::GetPeakMemory();
    const auto fold_at = std::chrono::steady_clock::now();
    try
    {
      folds = DecideFolds(stage.classification, stage.X, stage.R, &fold_spread);
      chains = RebuildChainsAfterFolds(stage.classification, stage.X, stage.R);
    }
    catch (const FoldFormStop &err)
    {
      stop = err.what();
    }
    catch (const std::exception &err)
    {
      // raised on the root alone (a pack it could not hold): a named stop, told on every
      // rank by StopAfterEdgeStage below
      stop = fmt::format("IDENTIFICATION v2 STOP in the edges' folds: {}", err.what());
    }
    fold_spread.Finish();
    const auto read_at = std::chrono::steady_clock::now();
    cost.fold_seconds = std::chrono::duration<double>(read_at - fold_at).count();
    if (stop.empty())
    {
      // PACKAGE P3's NEEDLE CHECK (design note 8.2; ruling P3-R25 (Q1)) on P2's one input,
      // between StatementInputOf and the reading: ClassifyChains split, no change.
      input = StatementInputOf(stage.classification, chains, stage.X, stage.R);
      statement.seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - read_at).count();
      const auto needles = Needles(Guard(input.input.X), input.input.chains);
      stop = needles.empty() ? std::string() : NeedleStopText(needles);
    }
  }
  fold_spread.Finish();  // the other ranks: the folds' readings until the root's end
  StopAfterEdgeStage(comm, iodata, files, stop);
  std::vector<StatementDumpPoints> points;
  // The root's spread for the chains' readings (identificationv2spread.hpp): while the
  // root classifies, the other ranks read the chains it packs for them, until its Finish.
  RootSpread statement_spread(comm);
  if (Mpi::Root(comm))
  {
    const auto read_at = std::chrono::steady_clock::now();
    const double input_seconds = statement.seconds;
    statement = ClassifyStatementInput(std::move(input), &statement_spread);
    statement_spread.Finish();
    const auto dump_at = std::chrono::steady_clock::now();
    statement.seconds =
        input_seconds + std::chrono::duration<double>(dump_at - read_at).count();
    points = StatementDumpPointsOf(statement, stage.classification, chains, length_scale);
    statement_dump = StatementDumpArrays(statement, points);
    fold_perimeter = FoldPerimeterFile(folds, stage.classification, chains, stage.X,
                                       stage.R, length_scale);
    cost.dump_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - dump_at).count();
    cost.high_water_after = memory_reporting::GetPeakMemory();
    statement.peak_gb = double(cost.high_water_after) / 1e9;
  }
  statement_spread.Finish();  // the other ranks: the chains' readings until the root's end
  PrintFoldStage(comm, folds, length_scale, cost.fold_seconds);
  PrintStatementStage(comm, statement, statement_dump, cost);
  // PACKAGE P3 (design note 12; ruling P3-R24 (C)): on the root, after P2's statement, the
  // provider map of every chain read, its files with P1's and P2's once it has completed.
  std::string table_stop;
  // Package P6's stop, kept apart: P4's every-rank stage runs before it is told.
  std::string p6_stop;
  std::string preflight_lines;  // package P6's line, printed after P4's
  std::map<std::string, std::string> station_files;  // package P3b's, for 'stations/'
  PreflightWrite preflight;                          // package P6's (commit a2)
  std::unique_ptr<WiringRoot> wiring;                // package P6's (commit a4)
  owners::OwnerCellsRootInput cells_input;           // package P4's, from P5's (root)
  // The root's spread (identificationv2spread.hpp): while the root runs the stages below,
  // the other ranks answer the blocks of independent items it packs for them, until its
  // Finish.
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    // P1's files (made before the fold) and P2's (kStatementDumpFileNames) in the one
    // directory, each written once by its producer; P2's keys in stage.json.
    files.merge(StatementDumpFiles(statement_dump, folds, fold_perimeter));
    AddStatementStageKeys(files.at("stage.json"), statement, cost, folds, fold_perimeter);
    std::vector<std::array<double, 2>> extent_um;
    ProviderStageResult provider;
    parts.Lap("the folds and the class statement");
    table_stop = ProviderStageOnRoot(comm, statement, stage.classification, chains, points,
                                     files, extent_um, provider, &spread);
    // PACKAGE P3b (design note 13; commit 7): on the root after P3's map, on the pass's
    // classification (after the folds) and chains; P1's gather released after it.
    std::string lines;
    parts.Lap("the provider map");
    auto device = std::make_unique<DeviceStageResult>();
    if (table_stop.empty())
    {
      table_stop = DeviceStageOnRoot(iodata, stage, chains, statement, extent_um, *device,
                                     files, station_files, lines, &spread);
    }
    parts.Lap("the device stage's files", true,
              {{"the mesh file's sha256 (read once)", device->mesh_seconds},
               {"the device stage", device->seconds}});
    // PACKAGE P5 (its design note 2.1, 14 commit 6): on the root after P3b's stage, from
    // P3's and P3b's results; its files and line beside theirs. Nothing is served by it.
    // Its input and result held for P4's input and P6's preflight and wiring after it.
    SplitStageInput split_input;
    SplitStageResult split;
    if (table_stop.empty())
    {
      std::string split_lines;
      table_stop = SplitStageOnRoot(iodata, stage, chains, statement, provider, *device,
                                    files, split_lines, split_input, split);
      lines += split_lines;
      parts.Lap("the split stage");
      if (table_stop.empty())
      {
        // PACKAGE P4's input on the root, from P5's list and chains (NOTES W3: q bit for
        // bit).
        table_stop =
            StageStopText("the owner cells (package P4)",
                          [&]()
                          {
                            cells_input = owners::OwnerCellsRootInputOf(
                                stage.classification, split_input.chains, split.owners.list,
                                stage.R, split_input.params.tau_id);
                          });
      }
    }
    parts.Lap("the owner cells' input");
    // PACKAGE P6, commit a2 (its design note 11.1): the preflight on P5's hand-out; its
    // files and the station record written below, its line beside the others.
    if (table_stop.empty())
    {
      p6_stop = PreflightAtSeam(iodata, request.preflight_only, process, radius.R_um, stage,
                                statement, *device, extent_um, split_input, split, files,
                                station_files, preflight, preflight_lines);
    }
    parts.Lap("the preflight");
    // PACKAGE P6, commits a4 (1), (2) (rulings P6-R102, R103): a Version-4 library's owners
    // and stations for the lookup, formed from P5's and a2's results before they are
    // released.
    if (version4 && table_stop.empty() && p6_stop.empty() &&
        preflight.stage.refusal.empty())
    {
      p6_stop = StageStopText(
          "the wiring (package P6)",
          [&]()
          {
            // The station file's facts (the device stage's own).
            const double k = iodata.units.GetMeshLengthRelativeScale();
            const StationFacts facts{
                stage.R * k, k,
                iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) / k};
            wiring = std::make_unique<WiringRoot>(
                WiringRootOf(stage.classification, chains, *device, split_input, split,
                             std::move(preflight.stage), process, facts, &spread));
          });
    }
    parts.Lap("the wiring's root and its station check");
    preflight.stage = PreflightStageResult{};
    device.reset();
    stage.gathered = BoundaryTriangles();
    Mpi::Print(comm, "{}", lines);
  }
  spread.Finish();
  parts.Lap("the releases, the lines and the spread's end", false);
  // PACKAGE P4 (its design note 8.6, 11 commit 5; rulings P4-R41, R42): on every rank after
  // P5's stage when the root has no stop pending; its files and line beside the others'.
  // Nothing is served by it.
  std::string cells_lines;
  const std::string cells_stop =
      owners::OwnerCellsStage(comm, iodata, request.target_interfaces, mesh,
                              table_stop.empty(), cells_input, files, cells_lines);
  Mpi::Print(comm, "{}", cells_lines);
  parts.Lap("the owner cells' stage");
  // The first stop of P1-P5, P4 and P6, in that order (a P6 stop is told after P4's stage).
  table_stop = !table_stop.empty()   ? table_stop
               : !cells_stop.empty() ? cells_stop
                                     : p6_stop;
  // P6 after P4 (ruling P6-R109; neither reads the other): its line follows P4's, and a P4
  // stop leaves no P6 file. P6's root data is formed above, from P3b's result the root
  // releases before P4's stage.
  if (Mpi::Root(comm))
  {
    Mpi::Print(comm, "{}", cells_stop.empty() ? preflight_lines : std::string());
    if (!cells_stop.empty())
    {
      preflight = PreflightWrite{};
      wiring.reset();
    }
  }
  // The dump for the bridge (design note 7): one directory per pass of the seam, P3b's
  // station files in its 'stations/' (note 11.8).
  const fs::path dir = NextDumpDirectory(iodata);
  int with_stations = station_files.empty() ? 0 : 1;
  Mpi::Broadcast(1, &with_stations, 0, comm);
  EnsureDirectory(with_stations ? dir / "stations" : dir, comm);
  if (Mpi::Root(comm))
  {
    WriteEdgeStageDump(dir, files);
    WriteStationFiles(dir / "stations", station_files);
  }
  // P6's preflight directory (the first pass's, or this pass's own: PreflightAtSeam) and
  // the station record beside P3b's station file.
  std::array<int, 2> with = {preflight.preflight.empty() ? 0 : (preflight.in_pass ? 2 : 1),
                             preflight.record.empty() ? 0 : 1};
  Mpi::Broadcast(2, with.data(), 0, comm);
  const fs::path pre = (with[0] == 2 ? dir : fs::path(iodata.problem.output)) /
                       "identification-v2-preflight";
  if (with[0])
  {
    EnsureDirectory(pre, comm);
  }
  if (with[1])
  {
    EnsureDirectory(dir / "station-record", comm);
  }
  if (Mpi::Root(comm))
  {
    WriteEdgeStageDump(pre, preflight.preflight);
    WriteEdgeStageDump(dir / "station-record", preflight.record);
  }
  std::size_t dump_files = 0, dump_bytes = 0;  // the root's: the others hold none
  for (const auto *m : {&files, &station_files, &preflight.preflight, &preflight.record})
  {
    dump_files += m->size();
    for (const auto &[name, bytes] : *m)
    {
      dump_bytes += bytes.size();
    }
  }
  parts.Lap(fmt::format("the pass's dump ({:d} files, {:d} B)", dump_files, dump_bytes));
  StopOnRootText(comm, table_stop);
  parts.Lap("the stop told", false);
  // PACKAGE P6, commit a4 (1): the lookup and the hand-over on every rank, once the earlier
  // stop has been told (ruling P6-R101 Q1); what it hands on (the answers and their owner
  // rows, on every rank) is HELD for the serving after the solve (WR-R2
  // Q2): with the wiring's root and P4's input on the root.
  if (version4 == nullptr)
  {
    Mpi::Print(comm, "{}", parts.Line());
    return nullptr;
  }
  WiredLookup wired = WireLookup(comm, request, *version4, wiring.get(), dir);
  parts.Lap("the wiring");
  auto route = std::make_shared<ServingRoute>();
  route->store = version4->store, route->run = version4->run;
  route->handover = std::move(wired.handover),
  route->owner_row = std::move(wired.owner_row);
  route->builds = std::move(wired.builds), route->handover_bytes = wired.handover_bytes;
  route->checked = std::move(wired.checked);
  route->process = std::make_shared<const LibraryProcess>(process);
  route->root = std::move(wiring);
  if (Mpi::Root(comm))
  {
    route->cells_input =
        std::make_unique<owners::OwnerCellsRootInput>(std::move(cells_input));
  }
  Mpi::Print(
      comm,
      "Identification v2 serving: the hand-over holds {:d} bytes on the root and its "
      "index {:d} bytes on every other rank\n",
      route->handover_bytes, PackHandOverIndex(route->handover).size());
  parts.Lap("the route and its line", false);
  // A FULL run: the serving plan on the root with its ledgers L1, L4, L2 (lane idv2-wire,
  // W2; a failing one is a named stop on every rank); an electrostatic run goes on with the
  // route held for the serving after its solve (W6b), a Maxwell one on
  // whole fields; both also with adaptive rounds: each level re-makes its route (K1,
  // E-11); a parked Maxwell mode stops by name below.
  if (!request.preflight_only)
  {
    std::string plan_stop;
    if (Mpi::Root(comm) && route->root)
    {
      try
      {
        Mpi::Print(comm, "{}", TimedServingPlanLine(*route));
      }
      catch (const std::exception &e)
      {
        plan_stop = std::string("IDENTIFICATION v2 STOP in the serving plan: ") + e.what();
      }
    }
    StopOnRootText(comm, plan_stop);
    parts.Lap("the serving plan");
  }
  // A Maxwell run on the new route (lane idv2-wire-mx, MX5b; QM8): post-processing only.
  MFEM_VERIFY(request.preflight_only || version4->run == StoreRunKind::kElectrostatic ||
                  (!request.IncludesSelfConsistent() &&
                   request.translational_domain_correction !=
                       ResponseCorrection::TranslationalDomainCorrection::FIXED_FLUX),
              kVersion4MaxwellParkedModeStop);
  // The pages the matching's stages freed are given back before the solves (the C library
  // keeps them otherwise, on every rank, to the run's end). No value is read or changed.
  Mpi::Print(comm,
             "Identification v2: the matching's freed memory given back to the system: "
             "{:.3f} GB over the ranks\n",
             GiveBackFreedMemory(comm) / 1e9);
  parts.Lap("the freed memory given back", false);
  Mpi::Print(comm, "{}", parts.Line());
  return route;
}

void StopOnProfile(double R_um)
{
  MFEM_VERIFY(ProfileAccepted(R_um),
              "IDENTIFICATION v2 STOP (ruling P2-R2): the class statement reads at the "
              "library radius 1.9 um only; this run's matching radius is "
                  << fmt::format("{:.17g}", R_um)
                  << " um (|R / 1.9 - 1| above 1e-12): the statement's windows at another "
                     "radius are a rule question (design note 2.2 (c)).");
}

void StopOnRootText(MPI_Comm comm, const std::string &root_text)
{
  std::string text = Mpi::Root(comm) ? root_text : std::string();
  int n = static_cast<int>(text.size());
  Mpi::Broadcast(1, &n, 0, comm);
  text.resize(static_cast<std::size_t>(n));
  if (n > 0)
  {
    Mpi::Broadcast(n, text.data(), 0, comm);
  }
  MFEM_VERIFY(text.empty(), text);
}

}  // namespace palace::identv2
