// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2cellread.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <Eigen/Dense>
#include "models/identificationv2application.hpp"
#include "models/identificationv2field.hpp"

namespace palace::identv2
{

namespace
{

using json = nlohmann::json;

// F8 (5)'s bars, the page's (the tool's constants): R9's symmetry bar and F4's bar of the
// check energies and cross terms, on D as on Q; PSD's (basis NONE); LEVEL's (basis NONE
// beyond 'a tenth of the library's 1 percent bound'); CELL's two, PROVISIONAL (basis one
// model: three times the measured).
constexpr double kCellSymmetryBar = 1.0e-12;
constexpr double kCellIdentityBar = 1.0e-9;
constexpr double kCellPsdBar = 1.0e-12;
constexpr double kCellLevelBar = 1.0e-3;
constexpr double kCellVolumeBar = 0.0017;
constexpr double kCellCentroidBarUm = 0.235;
// F8 (3)'s compared words of the stamp (cause CELL) and its levels (cause LEVEL).
constexpr const char *kCellRule = "I7-O1";
constexpr const char *kCellSubdivision = "red, shortest-diagonal, ties lexicographic";
constexpr std::array<std::int64_t, 2> kCellLevels = {2, 3};
// F2's members of an owned sub-slot, in the tool's order; F8 (5)'s causes after G-CELL, in
// the page's fixed order.
constexpr std::array<const char *, 8> kCellSubSlotMembers = {"D",  "DC", "DX", "DB",
                                                             "VC", "VM", "VR", "MR"};
constexpr std::array<const char *, 5> kCellCauses = {"IDENTITY", "PSD", "SHARE", "LEVEL",
                                                     "CELL"};

// F8 (3): the F8 arrays are stored exactly in a BUILT entry whose cell's gate is PASS.
bool CellArraysStored(const json &e)
{
  return e.at("state") == "BUILT" && e.contains("cell") && e.at("cell").is_object() &&
         e.at("cell").contains("gate") && e.at("cell").at("gate") == "PASS";
}

// R9's form: max |M - M^T| <= bar max |M| (an n x n row-major matrix).
bool Symmetric(const std::vector<double> &M, std::size_t n)
{
  double asymmetry = 0.0, largest = 0.0;
  for (std::size_t i = 0; i < n; i++)
  {
    for (std::size_t j = 0; j < n; j++)
    {
      asymmetry = std::max(asymmetry, std::abs(M[i * n + j] - M[j * n + i]));
      largest = std::max(largest, std::abs(M[i * n + j]));
    }
  }
  return asymmetry <= kCellSymmetryBar * largest;
}

// IDENTITY on one owned sub-slot (F4's identities on D as on Q): D symmetric; per check k
// and row j |DX[k, j] - (c_k^T D)_j| <= bar sqrt(|DC[k]| |D_jj|); |c_k^T D c_k - DC[k]| <=
// bar |DC[k]|.
bool IdentityHolds(const CellSubSlotArrays &s, std::span<const double> c0,
                   std::span<const double> c1, std::size_t n)
{
  if (!Symmetric(s.D, n))
  {
    return false;
  }
  for (std::size_t k = 0; k < 2; k++)
  {
    const auto c = k ? c1 : c0;
    for (std::size_t j = 0; j < n; j++)
    {
      double cD = 0.0;
      for (std::size_t m = 0; m < n; m++)
      {
        cD += c[m] * s.D[m * n + j];
      }
      if (std::abs(s.DX[k * n + j] - cD) >
          kCellIdentityBar * std::sqrt(std::abs(s.DC[k]) * std::abs(s.D[j * n + j])))
      {
        return false;
      }
    }
    if (!(std::abs(ResponseEnergy(s.D, c) - s.DC[k]) <=
          kCellIdentityBar * std::abs(s.DC[k])))
    {
      return false;
    }
  }
  return true;
}

// PSD: the smallest eigenvalue of D at least -bar of its largest (when positive).
bool PsdHolds(const std::vector<double> &D, std::size_t n)
{
  if (n == 0)
  {
    return true;
  }
  const Eigen::Map<
      const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>
      M(D.data(), n, n);
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(M, Eigen::EigenvaluesOnly);
  const auto &lambda = eigen.eigenvalues();  // ascending
  return lambda(0) >= -kCellPsdBar * std::max(lambda(n - 1), 0.0);
}

// One cause's check on one owned sub-slot (F8 (5); EC the entry's check-drive energies).
bool SubSlotHolds(const std::string &cause, const CellSubSlotArrays &s,
                  const std::array<double, 2> &EC, std::span<const double> c0,
                  std::span<const double> c1, std::size_t n)
{
  if (cause == "IDENTITY")
  {
    return IdentityHolds(s, c0, c1, n);
  }
  if (cause == "PSD")
  {
    return PsdHolds(s.D, n);
  }
  bool holds = true;
  for (std::size_t k = 0; k < 2; k++)
  {
    holds =
        holds && (cause == "SHARE"   ? 0.0 <= s.DC[k] && s.DC[k] <= EC[k]
                  : cause == "LEVEL" ? 0.0 <= s.DB[k] && s.DB[k] <= kCellLevelBar * EC[k]
                                     : true);
  }
  if (cause == "CELL")
  {
    double distance = 0.0;
    for (std::size_t d = 0; d < s.VM.size(); d++)
    {
      distance += (s.VM[d] - s.MR[d]) * (s.VM[d] - s.MR[d]);
    }
    holds = s.VR > 0.0 && std::abs(s.VC / s.VR - 1.0) <= kCellVolumeBar &&
            std::sqrt(distance) <= kCellCentroidBarUm;
  }
  return holds;
}

// One cause's entry-wide part (F8 (5), evaluated with the cause): IDENTITY the moments'
// symmetry where held; SHARE THE EXACT SUM (the owned sub-slots' cells are disjoint); LEVEL
// the stamp's levels; CELL the stamp's rule, subdivision and R_um (stamps.R_um bit for
// bit).
bool EntryHolds(const std::string &cause, const json &e, const StoredCell &cell)
{
  const auto &stamp = e.at("cell");
  if (cause == "IDENTITY")
  {
    return (cell.DM0.empty() || Symmetric(cell.DM0, cell.rows)) &&
           (cell.DM1.empty() || Symmetric(cell.DM1, cell.rows));
  }
  if (cause == "SHARE")
  {
    bool holds = true;
    for (std::size_t k = 0; k < 2; k++)
    {
      double sum = 0.0;
      for (const auto &s : cell.sub_slots)
      {
        sum += s.DC[k];
      }
      holds = holds && sum <= cell.EC[k];
    }
    return holds;
  }
  if (cause == "LEVEL")
  {
    const auto &levels = stamp.at("levels");
    return levels.size() == 2 && levels[0] == kCellLevels[0] && levels[1] == kCellLevels[1];
  }
  if (cause == "CELL")
  {
    const auto &R = stamp.at("R_um"), &R_stamps = e.at("stamps").at("R_um");
    return stamp.at("rule") == kCellRule && stamp.at("subdivision") == kCellSubdivision &&
           R_stamps.is_number() && R.get<double>() == R_stamps.get<double>();
  }
  return true;
}

}  // namespace

void AppendCellMemberNames(const json &e, std::vector<std::string> &names)
{
  if (!CellArraysStored(e))
  {
    return;
  }
  const bool moments = std::find(names.begin(), names.end(), "M0_s0_SA") != names.end();
  for (std::int64_t i = 0; i < e.at("owned_slots").get<std::int64_t>(); i++)
  {
    for (const char *array : kCellSubSlotMembers)
    {
      names.push_back(std::string(array) + "_s" + std::to_string(i));
    }
  }
  names.push_back("EC");
  if (moments)
  {
    names.insert(names.end(), {"DM0_s0", "DM1_s0"});
  }
}

std::optional<std::vector<std::int64_t>>
CellMemberShape(const std::string &name, std::int64_t rows, std::int64_t dim)
{
  const std::string array = name.substr(0, name.find("_s"));
  if (array == "D" || array == "DM0" || array == "DM1")
  {
    return std::vector<std::int64_t>{rows, rows};
  }
  if (array == "DC" || array == "DB" || array == "EC")
  {
    return std::vector<std::int64_t>{2};
  }
  if (array == "DX")
  {
    return std::vector<std::int64_t>{2, rows};
  }
  if (array == "VC" || array == "VR")
  {
    return std::vector<std::int64_t>{1};
  }
  if (array == "VM" || array == "MR")
  {
    return std::vector<std::int64_t>{dim};
  }
  return std::nullopt;
}

StoredCell TakeCellArrays(const json &e,
                          const std::map<std::string, npy::NpyArray> &members)
{
  StoredCell cell;
  cell.rows = static_cast<std::size_t>(static_cast<std::int64_t>(e.at("groups").size()) -
                                       1 + e.at("K").get<std::int64_t>());  // R3: V's rows
  if (!CellArraysStored(e))
  {
    return cell;
  }
  const auto values = [&members](const std::string &name)
  { return npy::Float64Values(members.at(name)); };
  for (std::int64_t i = 0; i < e.at("owned_slots").get<std::int64_t>(); i++)
  {
    const std::string slot = "_s" + std::to_string(i);
    auto &s = cell.sub_slots.emplace_back();
    s.D = values("D" + slot);
    s.DX = values("DX" + slot);
    s.VM = values("VM" + slot);
    s.MR = values("MR" + slot);
    const auto DC = values("DC" + slot), DB = values("DB" + slot);
    s.DC = {DC[0], DC[1]};
    s.DB = {DB[0], DB[1]};
    s.VC = values("VC" + slot)[0];
    s.VR = values("VR" + slot)[0];
  }
  const auto EC = values("EC");
  cell.EC = {EC[0], EC[1]};
  if (members.count("DM0_s0"))
  {
    cell.DM0 = values("DM0_s0");
    cell.DM1 = values("DM1_s0");
  }
  return cell;
}

void JudgeStoredCell(const json &e, std::span<const double> c0, std::span<const double> c1,
                     StoredCell &cell)
{
  const auto judged = [&cell](CellState state, std::string cause, std::string detail)
  {
    cell.state = state;
    cell.cause = std::move(cause);
    cell.detail = std::move(detail);
    if (state != CellState::kRead)
    {  // the arrays are handed on only in D-READ
      cell.sub_slots.clear();
      cell.DM0.clear();
      cell.DM1.clear();
      cell.EC = {0.0, 0.0};
    }
  };
  if (!e.contains("cell") || e.at("cell").is_null())
  {
    judged(CellState::kAbsent, "",
           "entry_version " + e.at("entry_version").dump() +
               (e.contains("cell") ? ", cell null" : ""));
    return;
  }
  if (e.at("cell").at("gate") == "G-CELL")
  {
    judged(CellState::kRefused, "G-CELL", "the builders' gate (E10): no F8 array");
    return;
  }
  for (const char *cause : kCellCauses)
  {
    for (std::size_t i = 0; i < cell.sub_slots.size(); i++)
    {
      if (!SubSlotHolds(cause, cell.sub_slots[i], cell.EC, c0, c1, cell.rows))
      {
        judged(CellState::kRefused, cause, "owned sub-slot " + std::to_string(i));
        return;
      }
    }
    if (!EntryHolds(cause, e, cell))
    {
      judged(CellState::kRefused, cause,
             std::string(cause) == "SHARE" ? "the sum over the owned sub-slots"
                                           : "the stamp or the moments");
      return;
    }
  }
  judged(CellState::kRead, "", "");
}

std::string CellStateWord(const StoredCell &cell)
{
  switch (cell.state)
  {
    case CellState::kRead:
      return kCellReadWord;
    case CellState::kAbsent:
      return "D-ABSENT";
    case CellState::kRefused:
      return "D-REFUSED " + cell.cause;
    case CellState::kNotJudged:
      break;
  }
  return "";
}

std::map<std::string, std::string> ReadCellStateWords(const fs::path &store,
                                                      const StoreReadOptions &options)
{
  std::map<std::string, std::string> words;
  const auto index = ReadStoreIndex(store, options);
  if (index.refusal)
  {
    return words;
  }
  std::map<std::string, int> listed;
  for (const auto &row : index.rows)
  {
    listed[row.name]++;
  }
  for (const auto &row : index.rows)
  {
    const auto build = ReadStoredBuild(store, index, row, listed[row.name] > 1, options);
    if (!build.refusal)
    {
      words[row.name] = CellStateWord(build.cell);
    }
  }
  return words;
}

}  // namespace palace::identv2
