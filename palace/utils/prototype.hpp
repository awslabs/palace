// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_PROTOTYPE_HPP
#define PALACE_UTILS_PROTOTYPE_HPP

namespace palace::prototype
{

// Test-only switches of an electrostatic response-matrix run (config["Solver"]
// ["Electrostatic"]: "CellMatrixBLAS", "PhaseTimers"), set by the driver before its source
// loop and read by the post-processing. Off by default: the run is then unchanged.
struct Options
{
  bool cell_matrix_blas = false;
  bool phase_timers = false;
};

inline Options &GetOptions()
{
  static Options options;
  return options;
}

}  // namespace palace::prototype

#endif  // PALACE_UTILS_PROTOTYPE_HPP
