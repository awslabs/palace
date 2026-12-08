// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_LIBRARY_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_LIBRARY_HPP

#include <cstdint>
#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>
#include <nlohmann/json.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2problems.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "utils/configfile.hpp"

namespace palace::identv2
{

//
// Identification v2, package P6, lane P6b (design note version 4b, sections 7, 10, 14): the
// run-time side of the stored library of identification v2. Reached only through the second
// seam RouteLibrary (identificationv2.hpp) with the developer switch on and a Version-4
// index; with the switch off nothing of it runs. P7's reader (identificationv2field.hpp)
// reads the store's files and holds every check of the schema page's section R; this unit
// adds the rows the page gives package P6 and decides which stored entry serves an owner.
//

// THE PRODUCT'S MATCHING TOLERANCE t, in units of the matching radius R (decision 2513; the
// design note's constants rows 1 and 2): a rule constant, never read from a configuration.
// A Version-4 index of another MatchingTolerance stops the run at load.
inline constexpr double kMatchingToleranceR = 0.02;

// THE PRODUCT'S RULE VERSION (ruling P6-R47 Q5): the class statement the identification
// applies, as the index writes it in RuleVersion (the schema tool of record's value today).
// The one named constant: the rules round that changes the statement moves it together with
// the tool and the builders' index. A Version-4 index of another RuleVersion stops the run.
// "10a-19i": the statement 10a under round 19i's rules (decision 2564; ruling RV-R1).
inline constexpr std::string_view kRuleVersion = "10a-19i";
// The rules of kRuleVersion: the pinned Python sources the site tables
// identificationv2sites*.hpp are written from when the version was set (sha256, file; read
// by scripts/check-identificationv2-ruleversion: rules that change without the version,
// outside a recorded exception, fail that check; ruling R19I-R43):
//   6fba99814bf383fc4b82ec2a9568d33f34b9be5927b5f3244663c42fc8a247f9 classify_r10a_i.py
//   d899d4a5e0d8966b6c7a167a448a206738a00f019b19f2fe851b0d05f42a8a8d classify_r6_i.py
//   f54da016918be0191e5fd60fe63716d2dc3e75113d86303c57f744a6a93d1d49 provider_r16_i.py
//   6ef7425b6c9fb2bfadbd552d4e96a8ef8e0709a193cdfb62af5a4ea26b350b80 foldpin.py
//   3d563969ad720269f6eb2b6441b4c988e177e5d4bf742f493a2cf475f1ba615c plane_rule.py

// THE ONE MODE COUNT of every stored model, 3D and section (ruling ME-R41 (3), decision
// 2535: the K sentence is withdrawn): the member's count K(o) that the matching clause M3
// compares with an entry's record (an entry recorded below it is K-SHORT).
inline constexpr int kModeCount = 160;

// The one metal law and crack form a Version-4 library may be built with (the schema page's
// T1: any other value refused; a PEC-built entry serves an Ls sheet of either crack form up
// to the configured bound, decision 2398).
inline constexpr std::string_view kVersion4MetalLaw = "PEC";
inline constexpr std::string_view kVersion4CrackForm = "NONE";

// The index's file name in its store (the schema page's I3): the configured Library of a
// Version-4 library names <store>/process-library.json.
inline constexpr std::string_view kStoreIndexFileName = "process-library.json";

// Package P6's rows of the check at load (design note 10.2; the schema page's T1 "NEW rows
// of P6: exact"; ruling P6-R47 Q3), each a STOP row at any difference, by name: the index's
// MatchingTolerance against kMatchingToleranceR, RuleVersion against kRuleVersion, MetalLaw
// and CrackForm against the one law and form, CurvatureTolerance null (the product
// decides a section's curvature by the section builder's clause alone, ERRATA-v4b E2 (a)),
// and ModeCount, where the index holds one, against kModeCount (draft 7e; ruling P6-R67).
// `library` names the configured Library in each row. A refused index has no rows here: its
// refusal is the check's 'library file' row.
std::vector<LibraryCheckRow> Version4IndexRows(const StoreIndex &index,
                                               const std::string &library);

// The check at load of a Version-4 library (design note 10.1, 14.3 (1)): the index read
// once by P7's ReadStoreIndex (R1, its strict Version 4, TEST-LIBRARY without "Developer"),
// its fields for the load check's rows on main (StoreCheckLibrary; lengths x length_scale),
// and Version4IndexRows. A configured Library whose file name is not kStoreIndexFileName,
// or an index the reader refuses, gives a library with its refusal (the 'library file' STOP
// row).
struct Version4LoadCheck
{
  LibraryCheckLibrary library;
  std::vector<LibraryCheckRow> rows;
};
Version4LoadCheck ReadVersion4LoadCheck(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    double length_scale);

// THE INNER FORM OF A STORED PROBLEM'S READINGS (the schema page's B 'problem' and its Z2
// (3): the form is package P6's, fixed here once; ruling P6-R47). entry.json's problem is
// {readings, frames, K, K_cause, K_grow} (strict, the reader's R1); reading j is
// problems3d's reading j as the product's C++ made it, in its READING frame, as one object
// holding exactly these fields (the names of keys/pairset.py's problem dict):
//   a, b        [[x, y], ...]        each piece's ends (R), one per piece
//   s           [[[x, y], ...], ...] the served stretch's polylines (R), none empty
//   occ, dn, oc [2 kProbeCount]      per probe k and sheet j at 2 k + j (0 own, 1 facing):
//                                    the occupancy, the distance to that sheet's nearest
//                                    edge (R; null: no such sheet, read as +inf), the
//                                    conductor of the metal there (-1 off metal)
//   lab, cond, maxdepth  [pieces]    each piece's label, conductor and largest depth (R)
//   own         [1 or 2 conductors]  the own conductors
//   dz          number or null       the facing sheet's distance (R; null: none)
//   cut         number               the key's reach MODEL_CUT_R (R)
// The last five are the problem's own and EQUAL IN EVERY READING (as JSON values). Reading
// j's frame is problem.frames[j] (its O and M in the build frame F1). The kind is the
// entry's (by name), the profile the entry's stamps (T1's five, um and degrees), the GROUND
// list empty (GROUND merged: P6-R3). Any other form: the entry is refused, FIELD-TYPE.

// One served build as the lookup reads it (design note 7.1): the reader's JSON-only read
// (no archive opened), the key data the matching rule reads, and THE REPRESENTATIVE'S
// PROBLEM (a 3D entry's problem in the inner form above; a section's smp, sections2d's
// canonical form, as keys/pairs.py section_from_smp reads it). A refused build holds its
// refusal (the reader's check by name, or FIELD-TYPE for the inner form) and serves nobody:
// a refusal of an entry is never a refusal of the run.
struct LibraryEntry
{
  StoredBuild build;
  std::optional<StoreRefusal> refusal;
  // THE PRODUCT'S K RECORD of the representative (problem's or smp's K, K_cause, K_grow):
  // the K the matching clause compares (P6-R28 (1)); record.w_um = K_grow. record_box: its
  // frame, box and corners are held, read from a version-2 3D entry's problem (frame_M,
  // frame_O, K_box: draft 7e; ruling P6-R67); a version-1 entry holds none (the reading
  // then takes the first matched pair, READING-NO-BOX: P6-R47 Q1).
  // record.cause is not set: the page's words (B: four causes in version 1, ONE-COUNT in
  // version 2) are more than S0's KCause holds; the word is record_cause.
  KRecord record;
  std::string record_cause;
  bool record_box = false;
  // K-RAISED: the stored K above the record's (the builder's raise, P10BC-R42): counted,
  // never a refusal.
  bool raised = false;
  std::optional<Problem3D> problem;
  std::optional<SectionProblem> section;
};

// The library a run reads once on the root (design note 7.1): the index (P7's
// ReadStoreIndex) and, of every key the index serves (SCH-R22: its one served build; a key
// the index refuses, SERVED or RANK, has none), the served build as LibraryEntry, in the
// index's order (Entries3D, then Sections). The counts: refused entries by check name;
// K-RAISED.
struct Library
{
  StoreIndex index;
  std::vector<LibraryEntry> entries;
  std::map<std::string, std::int64_t> refused;
  std::int64_t raised = 0;
};
Library ReadLibrary(const std::filesystem::path &store, const StoreReadOptions &options);
// The same with the json-only read's files already read (ruling WR-R41 (3); by build name:
// SpreadEntryFiles): a build among them reads no file of its own, the others are read.
Library ReadLibrary(const std::filesystem::path &store, const StoreReadOptions &options,
                    const std::map<std::string, EntryFiles> &files);

// The inner form's readers (above): a 3D entry.json's representative problem, and a
// section's SMP as keys/pairs.py section_from_smp reads it (no image row: no SMP holds one,
// ERRATA-v4b E2 (c)). Each fills its output and returns std::nullopt, or returns the
// refusal by name (FIELD-TYPE, what failed) on any other form, the arrays' own checks
// (CheckProblem3D, CheckSectionProblem) included.
std::optional<StoreRefusal> ReadEntryProblem3D(const nlohmann::json &entry,
                                               Problem3D &problem);
std::optional<StoreRefusal> ReadSmpSectionProblem(const nlohmann::json &smp,
                                                  SectionProblem &section);

// The JSON text Python's json.dumps(value, sort_keys=True) writes (its default separators,
// floats by repr, ensure_ascii): the bytes of a section problem's discrete part
// (keys/pairs.py section_from_smp), so that C++ and Python make one disc. compact: the
// separators (',', ':') instead (sections2d smp.dumps: a station's SMP bytes).
std::string PythonJsonDumps(const nlohmann::json &value, bool compact = false);

// A candidate's SHEET-contact rows (P7's ReadSheetContacts on the served build's archive),
// for the group map by position (design note 7.7).
SheetContacts ReadCandidateContacts(const std::filesystem::path &store,
                                    const LibraryEntry &entry);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_LIBRARY_HPP
