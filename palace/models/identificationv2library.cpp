// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2library.hpp"

#include <filesystem>
#include <utility>
#include <nlohmann/json.hpp>

namespace palace::identv2
{

namespace
{

namespace fs = std::filesystem;

// A STOP row of the load check (the form of the check's own rows: the quantity, the entry,
// what the product holds, what the library holds, exact).
LibraryCheckRow StopRow(std::string quantity, const std::string &library,
                        std::string product_value, std::string library_value)
{
  LibraryCheckRow row;
  row.kind = LibraryCheckRow::Kind::STOP;
  row.quantity = std::move(quantity);
  row.entry = "Library \"" + library + "\"";
  row.config_value = std::move(product_value);
  row.library_value = std::move(library_value);
  row.tolerance = "exact";
  return row;
}

}  // namespace

std::vector<LibraryCheckRow> Version4IndexRows(const StoreIndex &index,
                                               const std::string &library)
{
  std::vector<LibraryCheckRow> rows;
  if (index.refusal)
  {
    return rows;
  }
  const auto &idx = index.fields;
  // Each field as the reader's strict spec typed it (R1): MatchingTolerance a number,
  // RuleVersion, MetalLaw and CrackForm strings, CurvatureTolerance a number or null.
  const auto &t = idx.at("MatchingTolerance");
  if (t.get<double>() != kMatchingToleranceR)
  {
    rows.push_back(StopRow("matching tolerance", library,
                           "the product's t = 0.02 R (a rule constant)",
                           t.dump() + " (MatchingTolerance)"));
  }
  const auto &rule = idx.at("RuleVersion");
  if (rule.get<std::string>() != kRuleVersion)
  {
    rows.push_back(StopRow("rule version", library,
                           "the product's \"" + std::string(kRuleVersion) + "\"",
                           rule.dump() + " (RuleVersion)"));
  }
  const auto &law = idx.at("MetalLaw"), &crack = idx.at("CrackForm");
  if (law.get<std::string>() != kVersion4MetalLaw ||
      crack.get<std::string>() != kVersion4CrackForm)
  {
    rows.push_back(StopRow("metal law of a Version-4 library", library,
                           "\"" + std::string(kVersion4MetalLaw) +
                               "\" built, crack form \"" + std::string(kVersion4CrackForm) +
                               "\"",
                           law.dump() + " (MetalLaw), " + crack.dump() + " (CrackForm)"));
  }
  const auto &curvature = idx.at("CurvatureTolerance");
  if (!curvature.is_null())
  {
    rows.push_back(StopRow("curvature tolerance", library,
                           "null (the section builder's curvature clause)",
                           curvature.dump() + " (CurvatureTolerance)"));
  }
  return rows;
}

Version4LoadCheck ReadVersion4LoadCheck(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    double length_scale)
{
  Version4LoadCheck check;
  const fs::path path(request.library);
  if (path.filename() != kStoreIndexFileName)
  {
    check.library.name = path.stem().string();
    check.library.path = request.library;
    check.library.refusal = "a Version-4 library is read as <store>/" +
                            std::string(kStoreIndexFileName) + " (the store's index)";
    return check;
  }
  StoreReadOptions options;
  options.developer = request.developer;
  const auto index = ReadStoreIndex(path.parent_path(), options);
  check.library = StoreCheckLibrary(index, path.parent_path(), length_scale);
  check.library.path = request.library;
  check.rows = Version4IndexRows(index, request.library);
  return check;
}

}  // namespace palace::identv2
