// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_LIBRARY_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_LIBRARY_HPP

#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2field.hpp"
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
inline constexpr std::string_view kRuleVersion = "10a";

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
// and CrackForm against the one law and form, and CurvatureTolerance null (the product
// decides a section's curvature by the section builder's clause alone, ERRATA-v4b E2 (a)).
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

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_LIBRARY_HPP
