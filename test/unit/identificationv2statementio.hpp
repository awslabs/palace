// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_UNIT_IDENTIFICATION_V2_STATEMENT_IO_HPP
#define PALACE_TEST_UNIT_IDENTIFICATION_V2_STATEMENT_IO_HPP

#include <cstddef>
#include <map>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2statement.hpp"
#include "utils/filesystem.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2::io
{

//
// TEST-ONLY: the class statement's structs <-> NumPy arrays (design note 9.2, 11.5, G13).
// THE ASSET LAYOUT, written by test/identificationv2/statement/asset_layout.py (S3's dump
// tools) and read and written here: one .npz (or a directory of .npy files) per set, every
// chain of the set in its order, FIELD BY FIELD ("columns"; the pinned file's names):
//  - a scalar field: one element per chain ('T', 'closed', 'cons', ...);
//  - a vector field: the chains' values concatenated, and '<name>.off' ('<i8', chains + 1
//    entries from 0): chain k's values are [off[k], off[k + 1]) (rows x, y flattened);
//  - a list of records ('groups', 'iso', 'chain_g', 'runs', 'clusters', 'ks.parts'):
//    '<list>.off' per chain; each field '<list>.<field>' one element per record, or a
//    vector per record with its own '<list>.<field>.off'; a list inside a record
//    ('runs.cores', 'clusters.subs') the same one level down ('runs.cores.off' per run,
//    ...);
//  - an optional value (the file's None): '<name>.none' ('|u1', 1 = None) beside it, the
//    value 0 there; keep_map's None: 'keep_map.none' per chain.
// dtypes: '<f8' floats, '<i8' counts and indices, '|u1' flags, '|i1' codes: TailCode, a
// seam name as its index in kSeamBits + 1 (0 = '' or None), MemberClass, kind 'V' / 'F' as
// its character. The constants p are not stored: every chain of an asset reads
// kStatementDefaults (the tools check it) with its own 'metal_left'.
//
using Columns = std::map<std::string, npy::NpyArray>;

// THE STAGE-A ASSET (B's feed): every field of ReadingAtoms, and beside them what StageB
// reads with them: the chain's context nodes 'others' (rows x, y), 'metal_left', 'guard_X'.
Columns AtomsColumns(std::span<const ReadingAtoms> atoms);
std::vector<ReadingAtoms> AtomsFromColumns(const Columns &columns);
struct StageAChain
{
  ReadingAtoms atoms;
  std::vector<double> others;
  bool metal_left = true;
  double X = 0.0;
};
Columns StageAColumns(std::span<const StageAChain> chains);
std::vector<StageAChain> StageAFromColumns(const Columns &columns);

// THE PER-CHAIN ASSET: ChainReading = the atoms' columns that res holds (a stage-A asset
// holds them all; a per-chain asset of the suite only res's: absent columns read empty) and
// stage B's ('clusters', 'ks', 'cells.wl', 'cells.wr', 'n_closing', 'loop_window',
// 'loop_band', 'cons', 'metal_left', 'guard_X').
Columns ReadingColumns(std::span<const ChainReading> readings);
std::vector<ChainReading> ReadingsFromColumns(const Columns &columns);

// One .npz (npy::ReadNpz) or a directory of .npy files <name>.npy; written as the latter
// through the checked writer.
Columns ReadColumns(const fs::path &path);
void WriteColumns(const fs::path &dir, const Columns &columns);

// THE BRIDGE'S INPUT (design note 9.2; P1's battery form, test-identificationv2filter.cpp):
// per chain '<case>#<k>__P' ('<f8', rows x, y or x, y, z: the written nodes before the
// filter), '<case>#<k>__meta' ('<f8': closed, X, R), optional '__fixed' ('|u1' per node)
// and
// '__metal_left' ('|u1', one; 1 when absent); k = the chain's index in its case (a name
// without '#<k>' is chain 0). FamilyCases puts each chain through P1's exact filter
// (KeptNodes) and gives every case its StatementInput (the kept rows x, y; X the case's
// largest; others empty: the context is the caller's) and the kept raw indices per chain.
struct FamilyCase
{
  std::string name;
  StatementInput input;
  std::vector<std::vector<std::size_t>> kept;
  double R = 0.0;
};
std::vector<FamilyCase> FamilyCases(const Columns &family);

}  // namespace palace::identv2::io

#endif  // PALACE_TEST_UNIT_IDENTIFICATION_V2_STATEMENT_IO_HPP
