// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_WALLS_CENSUS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_WALLS_CENSUS_HPP

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2placespieces.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2servingenergies.hpp"

namespace mfem
{
class ParMesh;
}  // namespace mfem

namespace palace::identv2
{

//
// THE WALLS CENSUS OF A LEVEL (contract addendum 1, A6; ruling CN-R11):
// one h / R a served record, for the settled test's guard on the walls (m90_wall). h = the
// LONGEST EDGE of the leaf holding a wall point; a point on a face shared by several leaves
// takes the LARGEST (decision 1863; the same on any rank count): main's census rule,
// LocateResolutionPatchKnots (no fallback search). R = the matching radius, in the mesh's
// unit. A 3D placement's h / R (its record: run -1, by the record's OwnerList row, which is
// the placement's owner field, MemberPlacement's) = the LOWER MEDIAN over
// its placed wall vertices (those the walk placed: WalkedChunk.located.points); a section
// run's (its records: by their run, which is its stretch's owner field, PlanServing's
// unit of a section) = the lower median over the placed wall knots of every station of
// the run (FrameOfStation, PlacedKnot and SectionStationSz, as the walk places them). A
// point in no leaf is left out; a piece with none located, a run not applied or a record
// of neither: NaN (not read). The two hooks only collect points; Readings locates them
// once a level.
//
class WallsCensus
{
public:
  // R_um: the matching radius (um); length_scale: um to the mesh's unit.
  WallsCensus(mfem::ParMesh &mesh, double R_um, double length_scale);

  // The hooks of ServeEnergies (ChunkConsumer, SectionConsumer): they record this rank's
  // pieces (a placement's located wall vertices; an applied run's station knots) and, after
  // the section pass's own finish, its applied runs' pieces of places (PlacesPieceCensus).
  ChunkConsumer Placements();
  SectionConsumer Sections();
  // The same hooks composed with another consumer of the same pass (a Maxwell serving's
  // chunk consumer and its sections' finish; ruling CN-R32, E-13): this census's hook,
  // then `next` when it is set, then the pieces of places (a finish may clear a part's
  // sums).
  ChunkConsumer Placements(ChunkConsumer next);
  SectionConsumer Sections(SectionConsumer next);

  // Per record of `records` (the root's canonical gather; empty elsewhere), in order, its
  // h / R; NaN: not read. Collective (every rank, once, after ServeEnergies).
  std::vector<double> Readings(const std::vector<ServedRecord> &records) const;

  // The section runs' pieces of places of `records` (PlacesPieceCensus::SumsOf). Collective
  // (every rank, once, after ServeEnergies).
  std::map<std::size_t, std::vector<std::array<double, kServedTypes>>>
  PlacesPieces(const std::vector<ServedRecord> &records) const
  {
    return pieces.SumsOf(records);
  }

  // The pieces recorded on this rank, in order: their kind (0 a placement, 1 a run) and
  // key (its OwnerList row, its run), and their points (x y z each, the mesh's unit).
  const std::vector<std::pair<int, std::int64_t>> &Keys() const { return keys; }
  const std::vector<std::vector<std::array<double, 3>>> &Points() const { return points; }

private:
  // The station knots of an applied run (the section hook's walls part).
  SectionConsumer Knots();

  mfem::ParMesh &mesh;
  double R_mesh, length_scale;
  std::vector<std::pair<int, std::int64_t>> keys;
  std::vector<std::vector<std::array<double, 3>>> points;
  PlacesPieceCensus pieces;
};

// m90_wall OF ONE FIELD (addendum A6; tools/walls_census.py's weighted quantile): per Type
// T (the order of record), over the records of field `field`, the h / R (`readings`, one
// a record) of the first record, in ascending h / R, whose cumulative weight reaches
// kWallsQuantile of the Type's whole weight; a record's weight is record.served[T] (a
// non-positive one counts 0). NaN (WALLS-NOT-READ) where a record of weight > 0 has no
// finite h / R, or where no record has weight. Throws std::invalid_argument when
// `readings` is not one a record.
std::array<double, kServedTypes> WallsM90(const std::vector<ServedRecord> &records,
                                          std::span<const double> readings,
                                          std::int32_t field);

// A TABLE ROW'S m90_wall: `m90` (WallsM90 of the row's source) at the Type of the target
// entry of the row's interface `interface` (ServedTypeOf of its type); NaN where no entry
// is the interface's.
double RowWallsM90(int interface, std::span<const owners::TargetEntry> entries,
                   const std::array<double, kServedTypes> &m90);

// THE SETTLED TEST'S RECORDS ON ONE FIELD'S ROWS (ruling CN-R32; the Maxwell serving's
// call, E-12; the electrostatic serving's form): each row's route digest, the field's held
// served-set record and its digest (empty when `served_set` is null), its walls' m90_wall
// (RowWallsM90 of `m90` at the row's interface) and the field's lumped ports' |EPR| (an
// eigenmode's join fingerprint, E-14; empty for a driven field).
void SetRowResolutionRecords(std::span<SurfaceParticipationRow> rows,
                             const std::string &route_digest,
                             const std::shared_ptr<const ServedSetRecord> &served_set,
                             const std::array<double, kServedTypes> &m90,
                             std::span<const owners::TargetEntry> entries,
                             const std::map<int, double> &ports);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_WALLS_CENSUS_HPP
