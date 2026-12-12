// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_FOLD_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_FOLD_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2guard.hpp"

namespace palace::identv2
{

class RootSpread;

//
// THE FOLD DECISION (package P2, design note 7; its pinned form is the fold-pin lane's
// page, FOLD-PIN.md, and its goldens: ruling P2-R3; the form's VERSION 2.1, fold-pin
// rulings FP-R2, FP-R6..R10, FP-R18: goldens v2 and v2nc gate the fold commits). Every
// UNDECIDED edge of P1 (two metal faces, not opposite) and every DIEL-UNDECIDED edge of the
// interface surface is read SMOOTH or FOLD by the pinned statement on its NORMAL SECTION:
// the flood from the edge's own triangles through shared sub-edges of every triangle the
// plane through M normal to d cuts within D_section = R + sqrt 2 R of M (a vertex read on
// the plane pushes every triangle holding it: the fan; the flood and the cut read P1's
// common subdivision, FP-R18), the two branches through the two faces (at a branching
// point the straightest continuation, site FP-TURN; a tie walks every candidate; where the
// walk meets a branching point M's two halves are walked in both orders and other sections
// are a tie, FP-R9), V = b2 reversed + b1, filtered with M fixed, read at M as one open
// chain. THE SECTION IS A SET (FP-R8, FP-R10): each cut end carries its origin (a mesh
// vertex, or the side it was cut on), a copy is a segment of the same two origins and is
// kept once (copies of other bits: the stop FP-DUP-BITS). Standard headers only.
//

// The answer, its kind and the edge's class after it (FOLD-PIN K2).
enum class FoldAnswer : std::uint8_t
{
  kSmooth,
  kFold
};
enum class FoldKind : std::uint8_t
{
  kSmooth,
  kFoldTurn,
  kFoldWindow,
  kFoldShort
};
enum class FoldAfter : std::uint8_t
{
  kInterior,
  kF,
  kFBox,
  kDiel,
  kDropped
};

// A plane cut of one triangle [base 12 classify.py:371-378]: P its three nodes, h their
// signed distances to the plane and side the decided side of each (-1, 0 on the plane, +1:
// by the raw sign or by fold-pin's guarded FP-SIDE); a node on the plane is taken, a side
// whose ends lie strictly apart is cut at P[j] + h[j] / (h[j] - h[j+1]) (P[j+1] - P[j]); in
// node order.
std::vector<Point3> CutTriangle(const std::array<Point3, 3> &P,
                                const std::array<double, 3> &h,
                                const std::array<int, 3> &side);

// One decision's margins in the goldens' form (FOLD-PIN K2 'margins'): the site's name
// (FP-DIR, FP-AXIS, FP-NEAR, FP-BRANCH, FP-TURN, FP-SENSE, FP-NORM / FP-NAXIS, FP-SIDE,
// FP-CLIP, FP-JOIN, ...), the largest mu inside its guard, the smallest outside, the values
// inside.
struct FoldMargin
{
  std::string site;
  double inside_max = 0.0, outside_min = 0.0;
  long inside = 0;
};

// One edge's normal section (design note 7.2-7.4): M, the unit direction d (from the
// lexicographically smaller welded end), the section's nodes V (rows x, y, z) with M at
// index im, the segment and node counts, FP-BRANCH's count of walk steps with a choice, and
// the frame (e1, e2 in the plane normal to d; the sense of V) the statement reads it in.
struct FoldSection
{
  Point3 M{}, d{};
  std::vector<double> V;
  std::size_t im = 0;
  int nseg = 0, branch = 0;
  Point3 e1{}, e2{};
  int sense = 1;
};

// One edge's reading (FOLD-PIN K2; design note 7.3, 9.1): the edge (its index in the
// classification's edge list, or in diel_edge when diel), its two ends (welded node ids,
// lexicographic; a golden edge is matched by the unordered pair of their positions, FP-R4),
// the answer, kind and class after, the code of the reading at M, the four orientation
// codes (d and the sense flipped), nseg / nV / nkept, FP-BRANCH, the kept section's turn at
// M (deg) and length (statement um), and the decisions' margins. THE FORM'S SECOND VERSION
// (fold-pin rulings FP-R6, FP-R7): at a branching point the walk takes the straightest
// continuation (site FP-TURN); where that singles out none (a tie, or no incoming segment)
// every tied candidate is walked and the edge takes the first answer in the precedence
// FOLD-TURN, FOLD-WINDOW, FOLD-SHORT, SMOOTH: branch_tie = a tie at a branch decided the
// answer by the precedence; walks = the number of sections walked (1 with no tie, 0 when
// tie_bound); tie_bound = the bound was reached (more than 4 tied branching points on one
// section or more than 16 sections in all): the answer is FOLD-TURN by the bound.
struct FoldReading
{
  std::int64_t edge = -1;
  bool diel = false;
  std::array<std::int64_t, 2> ends{-1, -1};
  FoldAnswer answer = FoldAnswer::kFold;
  FoldKind kind = FoldKind::kFoldShort;
  FoldAfter after = FoldAfter::kF;
  std::int8_t code_at_M = 0;
  std::array<std::int8_t, 4> orient{};
  int nseg = 0, nV = 0, nkept = 0, branch = 0;
  double turn_deg = 0.0, kept_length = 0.0;
  bool branch_tie = false;
  int walks = 1;
  bool tie_bound = false;
  std::vector<FoldMargin> margins;
};

// THE PERIMETER TABLE after the decision (design note 7.5; base 12 classify.py:244-268):
// the lengths of S, P, C, F, F_box, W, Gamma = S + P, every metal edge (the facet edges
// leave it), the unclassified (expected 0), DIEL, and UNDECIDED / DIEL-UNDECIDED (must read
// 0 after it).
struct FoldPerimeter
{
  double s = 0.0, p = 0.0, c = 0.0, f = 0.0, f_box = 0.0, w = 0.0, gamma = 0.0, metal = 0.0,
         unclassified = 0.0, diel = 0.0, undecided = 0.0, diel_undecided = 0.0;
};

// The decision on a classification: every UNDECIDED and DIEL-UNDECIDED edge's reading, in
// the order of the classification's edge lists, and the perimeter after it.
struct FoldDecision
{
  std::vector<FoldReading> edges;
  FoldPerimeter perimeter;
};

// DECIDE THE FOLDS (identificationv2fold.cpp, worker A): the sections, their readings by
// the pinned statement (X and R in the classification's units: the guard's X is the whole
// mesh's, ruling P2-R3 / Q5), and the classification updated: an UNDECIDED edge read SMOOTH
// becomes INTERIOR with edge_facet, FOLD becomes kClassF (F_box in edge_fbox); a
// DIEL-UNDECIDED edge read FOLD becomes DIEL, SMOOTH is dropped.
// With a spread (identificationv2spread.hpp) each edge's flood is made on the root and the
// rest of its reading on a rank (kind kFoldSections: FoldSectionsKernel); the readings,
// their order and a stop's words are the same.
FoldDecision DecideFolds(EdgeClassification &classification, double X, double R,
                         const RootSpread *spread = nullptr);
std::string FoldSectionsKernel(std::string_view item);

// A NAMED STOP OF THE FOLD PAGE's FORM (FOLD-PIN S2c (3), S2d; foldpin.FormStop): an
// internal assertion of the page (FP-POLY, FP-DUP-BITS, I1, I2), never a class, that
// DecideFolds throws on the root; the seam catches it and stops every process alike by name
// (P1's form: ruling P2-R29 (1); P2's ERRATA E12; P3-R24 (C)).
class FoldFormStop : public std::logic_error
{
public:
  using std::logic_error::logic_error;
};

// THE CHAIN JOINS (R16; design note 7.6): the chains rebuilt by P1's BuildChains from the
// reclassified edges (a chain end on an edge now SMOOTH joins; one on a FOLD stays an end),
// so chains with no end on a SMOOTH edge come out identical to P1's.
ChainSet RebuildChainsAfterFolds(const EdgeClassification &classification, double X,
                                 double R);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_FOLD_HPP
