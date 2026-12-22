// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINEARFORM_BENCHMARK_HPP
#define PALACE_LINEARFORM_BENCHMARK_HPP

#include <cmath>
#include <string>
#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace::test
{

// Exercise the same fresh assemblies with and without --skip-benchmarks. The global norm
// synchronizes device work before the timer stops.
template <typename MFEMAssembly, typename CeedAssembly>
void CheckAndBenchmarkLinearForms(MFEMAssembly assemble_mfem, CeedAssembly assemble_ceed,
                                  const std::string &mfem_label,
                                  const std::string &ceed_label)
{
  auto expected = assemble_mfem();
  auto error = assemble_ceed();
  error -= expected;
  const double norm = linalg::Norml2(Mpi::World(), expected);
  REQUIRE(norm > 0.0);
  REQUIRE(linalg::Norml2(Mpi::World(), error) <= 2.0e-12 * norm);

  auto mfem_norm = [&]() { return linalg::Norml2(Mpi::World(), assemble_mfem()); };
  auto ceed_norm = [&]() { return linalg::Norml2(Mpi::World(), assemble_ceed()); };
  CHECK(std::abs(mfem_norm() - ceed_norm()) <= 2.0e-12 * norm);
  Catch::Benchmark::Benchmark{std::string(mfem_label)} = mfem_norm;
  Catch::Benchmark::Benchmark{std::string(ceed_label)} = ceed_norm;
}

}  // namespace palace::test

#endif
