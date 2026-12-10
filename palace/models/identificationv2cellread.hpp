// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_CELL_READ_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_CELL_READ_HPP

#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "utils/filesystem.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

struct StoreReadOptions;

//
// THE CELL ARRAYS OF A VERSION-2 ENTRY (package P7, commit p7-8b; rulings P7-R63, P7-R64):
// the store reader's read of the schema page's F8 (draft 7e of record): the members of the
// energy-consistent total's cell form, their shapes (R3) and the page's check R12, a state
// of the entry's cell form that NEVER refuses the entry (its surface responses are read as
// before in every state: only R1 to R11 refuse an entry). The reference is the tool of
// record's cell_state (tools/schema2.py).
//

// F8's arrays of one owned sub-slot (page F2; J at the normalised drive, a section's per
// 1-um slice; um^3; um): the cell form D over the basis rows in V's order (row-major, rows
// x rows), the check drives' cell energies DC and their cross terms DX (2 x rows), the
// rule's level bar DB, the meshed cell's volume VC and centroid VM, the reference's VR and
// MR (3 numbers a 3D entry's centroid, 2 a section's, in the build or section frame).
struct CellSubSlotArrays
{
  std::vector<double> D, DX, VM, MR;
  std::array<double, 2> DC = {0.0, 0.0}, DB = {0.0, 0.0};
  double VC = 0.0, VR = 0.0;
};

// The cell state of a build (F8 (6)): not judged (a refused build, or a JSON-only read),
// D-READ (every check passed), D-ABSENT (a version-1 entry, or cell null: no F8 array), or
// D-REFUSED with ONE cause (G-CELL, IDENTITY, PSD, SHARE, LEVEL, CELL).
enum class CellState : std::uint8_t
{
  kNotJudged,
  kRead,
  kAbsent,
  kRefused
};

// THE CELL FORM HANDED ON (to the device caller of the energy-consistent total): its state,
// the cause and what failed (D-REFUSED), the basis rows' count, and ONLY IN D-READ per
// owned sub-slot i (0 .. owned_slots - 1) its arrays, the check drives' whole-domain
// energies EC (one an entry: every sub-slot's denominator) and, in a section entry built
// for a box, the cell form's lateral moments DM0 / DM1 (rows x rows; empty elsewhere).
struct StoredCell
{
  CellState state = CellState::kNotJudged;
  std::string cause, detail;
  std::size_t rows = 0;
  std::vector<CellSubSlotArrays> sub_slots;
  std::array<double, 2> EC = {0.0, 0.0};
  std::vector<double> DM0, DM1;
};

// F8 (3)'s members appended to `names` (the F2 member set of entry `e`, as the reader made
// it), in the tool's order: in a BUILT entry whose cell's gate is PASS, per owned sub-slot
// D, DC, DX, DB, VC, VM, VR, MR, then EC, then DM0_s0, DM1_s0 where `names` holds M0_s0_SA.
void AppendCellMemberNames(const nlohmann::json &e, std::vector<std::string> &names);

// F2's shape of an F8 member (rows = G - 1 + K; dim 3 a 3D entry, 2 a section), none for
// every other member.
std::optional<std::vector<std::int64_t>>
CellMemberShape(const std::string &name, std::int64_t rows, std::int64_t dim);

// The F8 arrays of a build from its archive's members, after R3 (every member present,
// shaped and finite): none where AppendCellMemberNames names none. Not judged.
StoredCell TakeCellArrays(const nlohmann::json &e,
                          const std::map<std::string, npy::NpyArray> &members);

// R12 (F8 (5), (6)) on an entry R1 to R11 READ: its state set in `cell`, the checks in the
// page's fixed order, the first failing naming the one cause; c0, c1 the rows of the
// entry's C (the check drives over the basis rows). The arrays are dropped unless D-READ.
void JudgeStoredCell(const nlohmann::json &e, std::span<const double> c0,
                     std::span<const double> c1, StoredCell &cell);

// "D-READ", "D-ABSENT", "D-REFUSED <cause>"; "" when not judged. kCellReadWord: D-READ's
// one spelling (the serving's records compare it).
inline constexpr const char *kCellReadWord = "D-READ";
std::string CellStateWord(const StoredCell &cell);

// Every build READ in words of its cell state, as the tool's cell_states (a developer and
// test path: each build is read in full and dropped in turn); a refused index: none.
std::map<std::string, std::string> ReadCellStateWords(const fs::path &store,
                                                      const StoreReadOptions &options);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_CELL_READ_HPP
