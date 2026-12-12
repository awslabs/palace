// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_PLACES_PIECES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_PLACES_PIECES_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <vector>
#include <mpi.h>
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2stations.hpp"

namespace palace::identv2
{

//
// THE PIECES OF PLACES OF A SERVED SECTION RUN, for the settled test's served-set bound: a
// run is kept whole where its cells differ only in the places the lookup did not read, and
// its stretch holds those pieces (SectionStretch::places_xi: piece k from places_xi[k] to
// the next start or xi1). Each piece's served sums by Type are cut from the section pass's
// own station sums, so that a change of serving in one piece weighs that piece alone.
//

// The served sums by Type (kServedTypeNames' order) of each piece of places of the run
// applied by `app` at its stations `at` on stretch `s`, at part f, COUNTED CAUTIOUSLY: a
// piece takes the whole station sum (SUM w_j E_T(j) over the set-0 stations, in station
// order) of EVERY sub-interval of `at.breakpoints` it overlaps, a sub-interval straddling a
// piece's start in each piece it touches. So (energies >= 0) a piece's sum is never below
// that of its own stations (a piece shorter than the station spacing holds its
// sub-interval's whole sum), and the pieces' sums add to at least the run's. EMPTY (the run
// is held whole) where the stretch holds fewer than two pieces, the run is not applied, its
// sums at f are empty (CONDUCTORS), a sub-interval holds a clipped station (that
// sub-interval is raw and its thin energy has no served share to follow) or a station holds
// no energies at f.
std::vector<std::array<double, kServedTypes>> PlacesPieceSums(const StretchApplication &app,
                                                              const StretchStations &at,
                                                              const SectionStretch &s,
                                                              std::size_t f);

// The census of one level's pieces: Record (the section pass's hook, on every rank, after
// the pass's own finish) keeps this rank's applied runs of two pieces or more, every part;
// SumsOf gathers them once to the root.
class PlacesPieceCensus
{
public:
  explicit PlacesPieceCensus(MPI_Comm comm) : comm(comm) {}

  void Record(const SectionPass &pass);

  // Per record of `records` (the root's canonical records; empty elsewhere) of a section
  // run of two pieces or more, keyed by its index: its pieces' served sums by Type at the
  // record's part; a Maxwell field's record (part kFieldPartWhole, field F): MaxwellWhole
  // of the sums at parts 2 F and 2 F + 1, piece by piece (none unless both are recorded
  // with as many pieces). A run recorded twice stops every rank, named. Collective.
  std::map<std::size_t, std::vector<std::array<double, kServedTypes>>>
  SumsOf(const std::vector<ServedRecord> &records) const;

  // The doubles this rank holds (3 + kServedTypes x pieces a recorded run and part).
  std::size_t Size() const { return mine.size(); }

private:
  MPI_Comm comm;
  std::vector<double> mine;  // per run and part: run, part, pieces, then their sums
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_PLACES_PIECES_HPP
