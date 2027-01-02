# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# CMake configuration for the main Palace application
#

# CMake 3.27 was released in Jul. 2023 (required for AOCL in FindBLAS/FindLAPACK)
cmake_minimum_required(VERSION 3.27)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Prohibit in-source builds
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR "In-source builds are prohibited")
endif()

# C++ standard. Override via -DCMAKE_CXX_STANDARD=<VALUE>
if(NOT DEFINED CMAKE_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD 20)
endif()
if(CMAKE_CXX_STANDARD LESS 20)
  message(FATAL_ERROR "Palace requires C++20 or later (got ${CMAKE_CXX_STANDARD})")
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Initialize the project
project(palace LANGUAGES CXX VERSION 0.20.0)

# Define build settings and defaults
set(PALACE_WITH_OPENMP OFF CACHE BOOL "Use OpenMP for shared-memory parallelism")
set(PALACE_WITH_CUDA OFF CACHE BOOL "Use CUDA for NVIDIA GPU support")
set(PALACE_WITH_HIP OFF CACHE BOOL "Use HIP for AMD or NVIDIA GPU support")

set(PALACE_WITH_SUPERLU ON CACHE BOOL "Build with SuperLU_DIST sparse direct solver")
set(PALACE_WITH_STRUMPACK OFF CACHE BOOL "Build with STRUMPACK sparse direct solver")
set(PALACE_WITH_MUMPS OFF CACHE BOOL "Build with MUMPS sparse direct solver")
set(PALACE_WITH_CUDSS OFF CACHE BOOL "Build with cuDSS sparse direct solver")
set(PALACE_WITH_PARMETIS OFF CACHE BOOL "Build with ParMETIS column ordering for sparse direct solvers")
set(PALACE_WITH_SLEPC ON CACHE BOOL "Build with SLEPc eigenvalue solver")
set(PALACE_WITH_ARPACK OFF CACHE BOOL "Build with ARPACK eigenvalue solver")
set(PALACE_WITH_SUNDIALS ON CACHE BOOL "Build with SUNDIALS time integrators")
set(PALACE_WITH_GSLIB ON CACHE BOOL "Build with GSLIB for high-order field interpolation")

set(ANALYZE_SOURCES_CLANG_TIDY OFF CACHE BOOL "Run static analysis checks using clang-tidy")
set(ANALYZE_SOURCES_CPPCHECK OFF CACHE BOOL "Run static analysis checks using cppcheck")

set(PALACE_BUILD_WITH_COVERAGE OFF CACHE BOOL "Compile Palace with coverage flags (source-based for LLVM; gcov for GCC)")
set(PALACE_BUILD_WITH_SANITIZERS OFF CACHE BOOL "Compile Palace with sanitizers (AddressSanitizer + UndefinedBehaviorSanitizer)")
set(PALACE_WITH_ENZYME OFF CACHE BOOL "Build Enzyme support for Palace unit tests")

# Help find third-party dependencies
set(MFEM_DIR "" CACHE STRING
  "Path to MFEM build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(LIBCEED_DIR "" CACHE STRING
  "Path to libCEED build or installation directory (not required if already on CMAKE_PREFIX_PATH or PKG_CONFIG_PATH)"
)
set(PETSC_DIR "" CACHE STRING
  "Path to PETSc build or installation directory (not required if already on CMAKE_PREFIX_PATH or PKG_CONFIG_PATH)"
)
set(SLEPC_DIR "" CACHE STRING
  "Path to SLEPc build or installation directory (not required if already on CMAKE_PREFIX_PATH or PKG_CONFIG_PATH)"
)
set(ARPACK_DIR "" CACHE STRING
  "Path to ARPACK build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(HYPRE_DIR "" CACHE STRING
  "Path to HYPRE build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(MUMPS_DIR "" CACHE STRING
  "Path to MUMPS build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(STRUMPACK_DIR "" CACHE STRING
  "Path to STRUMPACK build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(SUPERLU_DIST_DIR "" CACHE STRING
  "Path to SuperLU_DIST build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(METIS_DIR "" CACHE STRING
  "Path to METIS build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(PARMETIS_DIR "" CACHE STRING
  "Path to ParMETIS build or installation directory, used with PALACE_WITH_PARMETIS (not required if already on CMAKE_PREFIX_PATH)"
)
set(SUNDIALS_DIR "" CACHE STRING
  "Path to SUNDIALS build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(GSLIB_DIR "" CACHE STRING
  "Path to GSLIB build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(SCALAPACK_DIR "" CACHE STRING
  "Path to ScaLAPACK build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(CUDSS_DIR "" CACHE STRING
  "Path to cuDSS installation directory (not required if already on CMAKE_PREFIX_PATH)"
)
set(ENZYME_DIR "" CACHE STRING
  "Path to Enzyme build or installation directory (not required if already on CMAKE_PREFIX_PATH)"
)

# Enable Fortran if required
if(PALACE_WITH_ARPACK OR PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS)
  enable_language(Fortran)
endif()

# Enable CUDA/HIP if required
if(PALACE_WITH_CUDA AND PALACE_WITH_HIP)
  message(FATAL_ERROR "PALACE_WITH_CUDA is not compatible with PALACE_WITH_HIP")
endif()
if(PALACE_WITH_CUDA)
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  # C++20 device code: nvcc supports -std=c++20 from 12.0
  if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA" AND
     CMAKE_CUDA_COMPILER_VERSION VERSION_LESS 12.0)
    message(FATAL_ERROR
      "PALACE_WITH_CUDA requires CUDA 12.0 or later (found ${CMAKE_CUDA_COMPILER_VERSION})")
  endif()
  set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --expt-extended-lambda")
elseif(PALACE_WITH_HIP)
  enable_language(HIP)
endif()

# Device translation units share headers with host code, so compile them with the same C++
# standard (otherwise nvcc/hipcc use their own default)
set(CMAKE_CUDA_STANDARD ${CMAKE_CXX_STANDARD})
set(CMAKE_CUDA_STANDARD_REQUIRED ON)
set(CMAKE_CUDA_EXTENSIONS OFF)
set(CMAKE_HIP_STANDARD ${CMAKE_CXX_STANDARD})
set(CMAKE_HIP_STANDARD_REQUIRED ON)
set(CMAKE_HIP_EXTENSIONS OFF)

# Set a default build type if none was provided
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting CMAKE_BUILD_TYPE to 'Release' as none was specified")
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING
    "Specifies the build type ('Debug' or 'Release', for example)" FORCE
  )
endif()

# Centralize Error handling
add_library(common_warnings INTERFACE)
target_compile_options(
  common_warnings
  INTERFACE -Wall
            -Wpedantic
            -Wno-deprecated-declarations
)

if(PALACE_BUILD_WITH_COVERAGE)
  add_library(coverage_flags INTERFACE)
  target_compile_options(
    coverage_flags
    INTERFACE
        $<$<CXX_COMPILER_ID:AppleClang,Clang,IntelLLVM>:-fprofile-instr-generate>
        $<$<CXX_COMPILER_ID:AppleClang,Clang,IntelLLVM>:-fcoverage-mapping>
        $<$<CXX_COMPILER_ID:GNU>:--coverage>
        $<$<CXX_COMPILER_ID:GNU>:-fprofile-abs-path>
        $<$<CXX_COMPILER_ID:GNU>:-fprofile-dir=${CMAKE_BINARY_DIR}/coverage.%p>
  )
  target_link_options(
    coverage_flags
    INTERFACE
        $<$<CXX_COMPILER_ID:AppleClang,Clang,IntelLLVM>:-fprofile-instr-generate>
        $<$<CXX_COMPILER_ID:AppleClang,Clang,IntelLLVM>:-fcoverage-mapping>
        $<$<CXX_COMPILER_ID:GNU>:--coverage>
  )
endif()

if(PALACE_BUILD_WITH_SANITIZERS)
  if(CMAKE_SYSTEM_NAME STREQUAL "Darwin" AND CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64"
     AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR
      "PALACE_BUILD_WITH_SANITIZERS is not compatible with GCC on macOS Apple Silicon. "
      "GCC does not ship libasan on this platform. Use Clang instead "
      "(e.g. -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++)."
    )
  endif()
  add_library(sanitizer_flags INTERFACE)
  target_compile_options(sanitizer_flags INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(sanitizer_flags INTERFACE -fsanitize=address,undefined)
endif()

# Add extra CMake modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# Warn about known bugs of the C++ compiler
include(CheckCompilerFeatureSupport)
check_gcc_pr124802(CXX)

# Find MPI
find_package(MPI REQUIRED)
if(PALACE_WITH_ARPACK OR PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS)
  find_package(MPI REQUIRED COMPONENTS Fortran)
endif()

# Find OpenMP
if(PALACE_WITH_OPENMP)
  find_package(OpenMP REQUIRED)
endif()

# Find LAPACK
find_package(LAPACK REQUIRED)

# Find Umpire and Camp (needed when CUDA/HIP is enabled)
if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  find_package(umpire REQUIRED CONFIG)
  find_package(camp REQUIRED CONFIG)
endif()

# Find nlohmann/json
find_package(nlohmann_json REQUIRED CONFIG)
message(STATUS "Found nlohmann/json: ${nlohmann_json_VERSION} in ${nlohmann_json_DIR}")

# Find nlohmann/json-schema-validator
find_package(nlohmann_json_schema_validator REQUIRED CONFIG)
message(STATUS "Found nlohmann_json_schema_validator: ${nlohmann_json_schema_validator_VERSION} in ${nlohmann_json_schema_validator_DIR}")

# Find fmt
find_package(fmt REQUIRED CONFIG)
message(STATUS "Found fmt: ${fmt_VERSION} in ${fmt_DIR}")

# Find scn
find_package(scn REQUIRED CONFIG)
message(STATUS "Found scn: ${scn_VERSION} in ${scn_DIR}")

# Find Eigen
find_package(Eigen3 REQUIRED CONFIG)
message(STATUS "Found Eigen: ${Eigen3_VERSION} in ${Eigen3_DIR}")

# Find Enzyme for unit tests
if(PALACE_WITH_ENZYME)
  if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(FATAL_ERROR
      "PALACE_WITH_ENZYME requires upstream Clang built against the same LLVM as Enzyme "
      "(got ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION})"
    )
  endif()
  find_package(Enzyme REQUIRED CONFIG HINTS "${ENZYME_DIR}")
  set(ENZYME_LLVM_VERSION
    "${Enzyme_LLVM_VERSION_MAJOR}.${Enzyme_LLVM_VERSION_MINOR}.${Enzyme_LLVM_VERSION_PATCH}"
  )
  if(NOT TARGET ClangEnzymeFlags OR
     NOT TARGET ClangEnzyme-${Enzyme_LLVM_VERSION_MAJOR})
    message(FATAL_ERROR
      "The Enzyme package does not provide its Clang compiler plugin targets. "
      "Rebuild Enzyme with the matching Clang development package."
    )
  endif()
  if(NOT CMAKE_CXX_COMPILER_VERSION VERSION_EQUAL ENZYME_LLVM_VERSION)
    message(FATAL_ERROR
      "Enzyme requires matching Clang and LLVM versions: compiler is "
      "${CMAKE_CXX_COMPILER_VERSION}, Enzyme uses LLVM ${ENZYME_LLVM_VERSION}"
    )
  endif()
  message(STATUS "Found Enzyme for LLVM ${ENZYME_LLVM_VERSION} in ${Enzyme_DIR}")
endif()

# Find MFEM (recent MFEM targets link to target Threads::Threads, for some reason)
find_package(Threads REQUIRED)

# MFEM in Spack is currently using autotools, and this find_package will fail
# (hence the QUIET), but this is not a problem.
if(NOT "${MFEM_DIR}" STREQUAL "")
  # MFEM_DIR provided, assume MFEM is available (e.g., from Spack with autotools)
  set(MFEM_ROOT ${MFEM_DIR})
  find_library(MFEM_LIBRARY NAMES mfem HINTS ${MFEM_DIR}/lib REQUIRED)
  message(STATUS "Found MFEM: ${MFEM_LIBRARY}")
else()
  # Try to find MFEM via CMake config
  find_package(MFEM QUIET CONFIG)
  if(MFEM_FOUND)
    message(STATUS "Found MFEM: ${MFEM_VERSION} in ${MFEM_DIR}")
    if(NOT MFEM_USE_MPI)
      message(FATAL_ERROR "Build requires MFEM with MPI support")
    endif()
    set(MFEM_LIBRARY mfem)
  else()
    message(FATAL_ERROR "MFEM not found. Set MFEM_DIR or ensure MFEM is on CMAKE_PREFIX_PATH")
  endif()
endif()


# Find libCEED
include(PkgConfigHelpers)
set(GPU_TEST_DEPS)
if(PALACE_WITH_CUDA)
  if(BUILD_SHARED_LIBS)
    list(APPEND GPU_TEST_DEPS CUDA::cudart CUDA::cublas CUDA::cuda_driver)
  else()
    list(APPEND GPU_TEST_DEPS CUDA::cudart_static CUDA::cublas_static CUDA::cuda_driver)
  endif()
elseif(PALACE_WITH_HIP)
  list(APPEND GPU_TEST_DEPS hip::host)
endif()
set(LIBCEED_TEST_DEPS ${GPU_TEST_DEPS})
if(PALACE_WITH_OPENMP)
  list(APPEND LIBCEED_TEST_DEPS OpenMP::OpenMP_CXX)
endif()
find_libceed_pkgconfig("${LIBCEED_TEST_DEPS}" LIBCEED_TARGET)
if("${LIBCEED_TARGET}" STREQUAL "")
  message(FATAL_ERROR "libCEED could not be found, be sure to set LIBCEED_DIR")
endif()

# Find PETSc and SLEPc
if(PALACE_WITH_SLEPC)
  set(PETSC_TEST_DEPS MPI::MPI_CXX ${GPU_TEST_DEPS})
  if(PALACE_WITH_OPENMP)
    list(APPEND PETSC_TEST_DEPS OpenMP::OpenMP_CXX)
  endif()
  find_petsc_pkgconfig("${PETSC_TEST_DEPS}" PETSC_TARGET)
  if("${PETSC_TARGET}" STREQUAL "")
    message(FATAL_ERROR "PETSc could not be found, be sure to set PETSC_DIR")
  endif()
  find_slepc_pkgconfig("${PETSC_TARGET};${PETSC_TEST_DEPS}" SLEPC_TARGET)
  if("${SLEPC_TARGET}" STREQUAL "")
    message(FATAL_ERROR "SLEPc could not be found, be sure to set SLEPC_DIR")
  endif()
elseif(NOT PALACE_WITH_ARPACK)
  message(FATAL_ERROR "Build requires at least one of ARPACK or SLEPc dependencies")
endif()

# Find ARPACK
if(PALACE_WITH_ARPACK)
  if(NOT "${ARPACK_DIR}" STREQUAL "")
    set(arpackng_ROOT ${ARPACK_DIR})
  endif()
  find_package(arpackng REQUIRED CONFIG)
  message(STATUS "Found ARPACK: ${arpackng_VERSION} in ${arpackng_DIR}")
elseif(NOT PALACE_WITH_SLEPC)
  message(FATAL_ERROR "Build requires at least one of ARPACK or SLEPc dependencies")
endif()

# Optionally configure static analysis
include(StaticAnalysisHelpers)
if(ANALYZE_SOURCES_CLANG_TIDY)
  configure_clang_tidy()
else()
  message(STATUS "Static analysis with clang-tidy not requested")
endif()
if(ANALYZE_SOURCES_CPPCHECK)
  configure_cppcheck()
else()
  message(STATUS "Static analysis with cppcheck not requested")
endif()

# Add library target
set(LIB_TARGET_NAME libpalace)
add_library(${LIB_TARGET_NAME} "")
target_include_directories(${LIB_TARGET_NAME} PUBLIC ${CMAKE_SOURCE_DIR})
target_include_directories(${LIB_TARGET_NAME} PUBLIC ${CMAKE_BINARY_DIR}/generated)

# Add source files
add_subdirectory(drivers)
add_subdirectory(fem)
add_subdirectory(linalg)
add_subdirectory(models)
add_subdirectory(utils)

target_sources(${LIB_TARGET_NAME}
  PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/driver.cpp
)

# Add executable target
set(TARGET_NAME palace)
add_executable(${TARGET_NAME} ${CMAKE_SOURCE_DIR}/main.cpp)
target_link_libraries(${TARGET_NAME}
  PRIVATE ${LIB_TARGET_NAME}
          $<$<BOOL:${PALACE_BUILD_WITH_SANITIZERS}>:sanitizer_flags>)

# Add binary extension for build architecture
if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm")
  set(TARGET_EXTENSION "arm64")
else()
  set(TARGET_EXTENSION "x86_64")
endif()
set_target_properties(${TARGET_NAME}
  PROPERTIES
  OUTPUT_NAME "${TARGET_NAME}-${TARGET_EXTENSION}"
  SUFFIX ".bin"
)
set_target_properties(${LIB_TARGET_NAME}
  PROPERTIES OUTPUT_NAME "${TARGET_NAME}"
)

# Handle device source code
#
# TARGET_SOURCES_DEVICE defines a list of files that contain device code.
# We manually specify this list because we cannot use compilers like nvcc for
# everything, since they tend to be slower and do not support everything we need.
if(NOT "${TARGET_SOURCES_DEVICE}" STREQUAL "" AND (PALACE_WITH_CUDA OR PALACE_WITH_HIP))
  if(PALACE_WITH_CUDA)
    set(LANGUAGE_PROPERTY CUDA)
  elseif(PALACE_WITH_HIP)
    set(LANGUAGE_PROPERTY HIP)
  endif()
  set(COMPILE_OPTIONS_PROPERTY "-Wno-pedantic")
  if(PALACE_WITH_OPENMP)
    set(COMPILE_OPTIONS_PROPERTY "${COMPILE_OPTIONS_PROPERTY} ${OpenMP_CXX_FLAGS}")
  endif()
  set_property(
    SOURCE ${TARGET_SOURCES_DEVICE}
    PROPERTY LANGUAGE ${LANGUAGE_PROPERTY}
  )
  set_property(
    SOURCE ${TARGET_SOURCES_DEVICE}
    APPEND PROPERTY COMPILE_OPTIONS "${COMPILE_OPTIONS_PROPERTY}"
  )
endif()

# Identification v2's array translation units decide by tolerances at round-off: the exact
# filter's arithmetic and the class statement's (package P2: its guard, first-order factors,
# kernels and stages) are pinned to binary64 with no fused multiply-add (decision 2436 (b)),
# so contraction is off for these units alone. Unit cases (the filter's and the statement's
# bit canaries) fail if the option does not take effect.
# The application core of package P7 is one of them: its sums are compared with the offline
# reference's unfused arithmetic; so is its mesh side (the store reader's at-load tests).
# The mesh side's location unit (identificationv2placement.cpp) is NOT listed: it calls the
# surface-response locator, whose inline bodies are compiled as in the operator's unit.
# So is the ruled projection form's walk (identificationv2walkmesh.cpp); its arithmetic on
# data (identificationv2walk.cpp: the rule points, the exact test) is listed.
# Package P6's array core (identificationv2problems.cpp) IS listed: the lookup's distance
# decides every comparison exactly, its filter's bounds assume unfused binary64 (a unit canary).
# So are the sections at their stations' arrays (identificationv2stations.cpp); their mesh
# side (identificationv2stationwalk.cpp) is compiled as the walk's unit.
# The array core of package P4 (identificationv2ownercells.cpp, identificationv2ownercellscut.cpp,
# identificationv2ownercellssubdivision.cpp, identificationv2ownercellsboxes.cpp) is one of them: its exact orientation sign and exact sums are error-free transformations of
# unfused binary64, and its leaf cuts share their cut points bit for bit.
# The cell read of a version-2 entry (identificationv2cellread.cpp) is NOT listed (MINORS-OWED
# 137): Eigen's kernels it calls fuse by explicit instructions whatever the option, and its
# decisions on the arrays (R12: IDENTITY, symmetric to 1e-12 of the largest entry; PSD, the
# smallest eigenvalue at least -1e-12 of the largest; LEVEL, CELL) are tolerance tests far
# above that rounding, and SHARE's exact sum is of additions alone (nothing to contract).
set(IDENTIFICATION_V2_ARRAY_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2application.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2chains.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2edges.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2field.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2filter.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2firstorder.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2guard.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2kernels.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2cells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2fold.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2members.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2polyline.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2read.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2reading.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2statementstage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2windows.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2maxwell.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2problems.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2walk.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2stations.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2ownercells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2ownercellscut.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2ownercellssubdivision.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2ownercellsboxes.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2conductors.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2kept.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2items.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2claims.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2sections.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2stationlist.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2devicestage.cpp
)
# Package P3's sources (the value-provider map; every one an array unit) join the library and
# the array units here.
set(IDENTIFICATION_V2_PROVIDER_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2armtable.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2arms.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2provider.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2context.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2layers.cpp
)
target_sources(${LIB_TARGET_NAME} PRIVATE ${IDENTIFICATION_V2_PROVIDER_SOURCES})
list(APPEND IDENTIFICATION_V2_ARRAY_SOURCES ${IDENTIFICATION_V2_PROVIDER_SOURCES})
# Package P3's stage at the seam (its dump files and lines; the map's arithmetic is in the
# array units above): a library source, not an array unit.
target_sources(${LIB_TARGET_NAME} PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2providerstage.cpp
)
# Package P5's sources (the window split and the caps; every one an array unit) join the
# library and the array units here.
set(IDENTIFICATION_V2_SPLIT_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2split.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2cut.cpp
)
target_sources(${LIB_TARGET_NAME} PRIVATE ${IDENTIFICATION_V2_SPLIT_SOURCES})
list(APPEND IDENTIFICATION_V2_ARRAY_SOURCES ${IDENTIFICATION_V2_SPLIT_SOURCES})
# Package P5's stage at the seam (its dump files and line): a library source, not an array
# unit.
target_sources(${LIB_TARGET_NAME} PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2splitstage.cpp
)
# Package P4's mesh unit (the owner cells' stage at the seam): a library source; contraction
# off as the array units, for its flatness test against delta (P4-R42 (1)).
target_sources(${LIB_TARGET_NAME} PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2ownercellsmesh.cpp
)
list(APPEND IDENTIFICATION_V2_ARRAY_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2ownercellsmesh.cpp)
# Package P6's library, lookup, keys and preflight units (the placement, its exact tie
# decisions, the frame function's sums, the preflight's written numbers) join them.
list(APPEND IDENTIFICATION_V2_ARRAY_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2library.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2keys.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2stationsmp.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2lookup.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2preflight.cpp)
# The Maxwell line pieces (lane idv2-wire-mx: the decision lines, the stations' cuts, the
# Gauss points) and their field integrals join them.
list(APPEND IDENTIFICATION_V2_ARRAY_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2maxwelllines.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2maxwellserving.cpp)
# R2.3's feet (lane idv2-wire-mx, MX2b) join them; the general segment flood they walk
# (identificationv2segmentflood.cpp) is the station walk's mesh side and is compiled as it is
# (as the walk's unit), so that the two give the same pieces bit for bit.
list(APPEND IDENTIFICATION_V2_ARRAY_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/models/identificationv2maxwellfeet.cpp)
# They need the floating-point operations kept exact as written (no contraction into fused
# operations, no reassociation): GNU, Clang and AppleClang by -ffp-contract=off, IntelLLVM
# also by -fp-model=precise (its default is fast), given FIRST: a -fp-model after
# -ffp-contract=off turns contraction on again; any other compiler is refused here.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
  set(IDENTIFICATION_V2_EXACT_OPTIONS "-ffp-contract=off")
  if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set(IDENTIFICATION_V2_EXACT_OPTIONS "-fp-model=precise" "-ffp-contract=off")
  endif()
  set_property(
    SOURCE ${IDENTIFICATION_V2_ARRAY_SOURCES}
    APPEND PROPERTY COMPILE_OPTIONS ${IDENTIFICATION_V2_EXACT_OPTIONS}
  )
else()
  message(FATAL_ERROR
    "Identification v2 needs exact floating-point operations: no option of ${CMAKE_CXX_COMPILER_ID} "
    "is known to keep them (GNU, Clang, AppleClang or IntelLLVM are accepted)")
endif()
# The prescribed potential trace search: its one evaluation routine and its bounds round
# every operation (no fused multiply-add), so that the grid and the brute force choose the
# same triangle bit for bit and the search's bound holds (models/tracetrianglesearch.cpp);
# IntelLLVM's -fp-model=precise is given first, as above.
set(TRACE_TRIANGLE_SEARCH_SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/models/tracetrianglesearch.cpp)
target_sources(${LIB_TARGET_NAME} PRIVATE ${TRACE_TRIANGLE_SEARCH_SOURCE})
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
  set(TRACE_TRIANGLE_SEARCH_OPTIONS "-ffp-contract=off")
  if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set(TRACE_TRIANGLE_SEARCH_OPTIONS "-fp-model=precise" "-ffp-contract=off")
  endif()
  set_property(
    SOURCE ${TRACE_TRIANGLE_SEARCH_SOURCE}
    APPEND PROPERTY COMPILE_OPTIONS ${TRACE_TRIANGLE_SEARCH_OPTIONS}
  )
else()
  message(STATUS "Trace triangle search: no contraction option for ${CMAKE_CXX_COMPILER_ID}")
endif()

if(PALACE_WITH_CUDA)
  if (BUILD_SHARED_LIBS)
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC CUDA::cudart CUDA::cublas)
  else()
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC CUDA::cudart_static CUDA::cublas_static)
  endif()
endif()

# Add JIT source file path definition for libCEED
set_property(
  SOURCE ${CMAKE_SOURCE_DIR}/main.cpp
  APPEND PROPERTY COMPILE_DEFINITIONS "PALACE_LIBCEED_JIT_SOURCE;PALACE_LIBCEED_JIT_SOURCE_DIR=\"${CMAKE_INSTALL_PREFIX}/include/palace/\""
)

# Generate embedded schema header from JSON schema files
include(${CMAKE_SOURCE_DIR}/../cmake/EmbedSchema.cmake)
include(${CMAKE_SOURCE_DIR}/../cmake/EmbedVerdictBars.cmake)
include(${CMAKE_SOURCE_DIR}/../cmake/EmbedIdentificationV2Arms.cmake)

# Add Git revision information (forces reconfigure when Git status changes). Builds without
# usable Git metadata (e.g. Spack) can supply it via PALACE_GIT_COMMIT_ID, as a CMake variable
# or, failing that, an environment variable.
set(PALACE_GIT_COMMIT_ID "" CACHE STRING "Version string to embed instead of git describe")
if(PALACE_GIT_COMMIT_ID)
  set(GIT_COMMIT_ID "${PALACE_GIT_COMMIT_ID}")
elseif(NOT "$ENV{PALACE_GIT_COMMIT_ID}" STREQUAL "")
  set(GIT_COMMIT_ID "$ENV{PALACE_GIT_COMMIT_ID}")
else()
  include(GetGitDescription)
  git_describe(GIT_COMMIT_ID)
endif()
message(STATUS "Git string: ${GIT_COMMIT_ID}")
if(NOT GIT_COMMIT_ID MATCHES "NOTFOUND")
  set_property(
    SOURCE ${CMAKE_SOURCE_DIR}/main.cpp
    APPEND PROPERTY COMPILE_DEFINITIONS "PALACE_GIT_COMMIT;PALACE_GIT_COMMIT_ID=\"${GIT_COMMIT_ID}\""
  )
endif()

# Identifier of the producing build (e.g. the Spack DAG hash), printed by --version
set(PALACE_BUILD_ID "" CACHE STRING "Build identifier to embed (e.g. Spack DAG hash)")
if(PALACE_BUILD_ID)
  set_property(
    SOURCE ${CMAKE_SOURCE_DIR}/main.cpp
    APPEND PROPERTY COMPILE_DEFINITIONS "PALACE_BUILD_ID=\"${PALACE_BUILD_ID}\""
  )
endif()

# Check C++ compiler support for constexpr std::sqrt and std::filesystem
if(NOT DEFINED STD_FS_LIBRARIES_CACHE)
  check_std_fs_support(STD_FS_SUPPORT STD_FS_LIBRARIES)
  if(NOT STD_FS_SUPPORT)
    message(FATAL_ERROR "Could not compile a C++ program using std::filesystem")
  endif()
  set(STD_FS_LIBRARIES_CACHE ${STD_FS_LIBRARIES} CACHE INTERNAL "")
endif()
if(NOT "${STD_FS_LIBRARIES_CACHE}" STREQUAL "")
  target_link_libraries(${LIB_TARGET_NAME}
    PUBLIC ${STD_FS_LIBRARIES_CACHE}
  )
endif()

# Link with third-party dependencies
if(PALACE_WITH_SLEPC)
  target_link_libraries(${LIB_TARGET_NAME}
    PUBLIC ${SLEPC_TARGET} ${PETSC_TARGET}
  )
  target_compile_definitions(${LIB_TARGET_NAME}
    PUBLIC PALACE_WITH_SLEPC
  )
endif()
if(PALACE_WITH_ARPACK)
  target_link_libraries(${LIB_TARGET_NAME}
    PUBLIC PARPACK::PARPACK ARPACK::ARPACK ${MPI_Fortran_LIBRARIES}
  )
  target_compile_definitions(${LIB_TARGET_NAME}
    PUBLIC PALACE_WITH_ARPACK
  )
endif()
if(PALACE_WITH_OPENMP)
  target_link_libraries(${LIB_TARGET_NAME}
    PUBLIC OpenMP::OpenMP_CXX
  )
endif()
target_link_libraries(${LIB_TARGET_NAME}
  PUBLIC ${MFEM_LIBRARY} ${LIBCEED_TARGET} nlohmann_json::nlohmann_json
         nlohmann_json_schema_validator::validator fmt::fmt scn::scn
         Eigen3::Eigen LAPACK::LAPACK MPI::MPI_CXX
)
if(PALACE_WITH_CUDA)
  # libCEED uses the CUDA driver API. FindCUDAToolkit resolves this target to
  # the toolkit stub at build time without adding the stub directory to RPATH;
  # the NVIDIA driver provides libcuda.so.1 at runtime.
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC CUDA::cuda_driver)
endif()

# Add MFEM include directory for Spack builds
if(NOT "${MFEM_DIR}" STREQUAL "")
  target_include_directories(${LIB_TARGET_NAME} PUBLIC ${MFEM_DIR}/include)
endif()
if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  target_link_libraries(${LIB_TARGET_NAME}
    PUBLIC umpire camp
  )
endif()

# Set package roots from *_DIR variables
if(NOT "${HYPRE_DIR}" STREQUAL "")
  set(HYPRE_ROOT ${HYPRE_DIR})
endif()
if(NOT "${STRUMPACK_DIR}" STREQUAL "")
  set(strumpack_ROOT ${STRUMPACK_DIR})
endif()
if(NOT "${METIS_DIR}" STREQUAL "")
  set(METIS_ROOT ${METIS_DIR})
endif()
if(NOT "${PARMETIS_DIR}" STREQUAL "")
  set(ParMETIS_ROOT ${PARMETIS_DIR})
endif()
if(NOT "${SUPERLU_DIST_DIR}" STREQUAL "")
  set(superlu_dist_ROOT ${SUPERLU_DIST_DIR})
endif()
if(NOT "${MUMPS_DIR}" STREQUAL "")
  set(MUMPS_ROOT ${MUMPS_DIR})
endif()
if(NOT "${SUNDIALS_DIR}" STREQUAL "")
  set(SUNDIALS_ROOT ${SUNDIALS_DIR})
endif()
if(NOT "${GSLIB_DIR}" STREQUAL "")
  set(GSLIB_ROOT ${GSLIB_DIR})
endif()
if(NOT "${SCALAPACK_DIR}" STREQUAL "")
  set(SCALAPACK_ROOT ${SCALAPACK_DIR})
endif()

# Find METIS and ParMETIS early (needed for MUMPS/STRUMPACK/SuperLU CMake configs)
# but link them later for correct static library ordering
find_package(METIS QUIET)
if(NOT TARGET METIS::METIS)
  find_library(METIS_LIBRARY NAMES metis HINTS ${METIS_ROOT}/lib REQUIRED)
  find_path(METIS_INCLUDE_DIR NAMES metis.h HINTS ${METIS_ROOT}/include REQUIRED)
  add_library(METIS::METIS UNKNOWN IMPORTED)
  set_target_properties(METIS::METIS PROPERTIES
    IMPORTED_LOCATION "${METIS_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${METIS_INCLUDE_DIR}")
  message(STATUS "Found METIS: ${METIS_LIBRARY}")
else()
  message(STATUS "Found METIS: ${METIS_VERSION}")
endif()

if(PALACE_WITH_PARMETIS)
  find_package(ParMETIS QUIET)
  if(NOT TARGET ParMETIS::ParMETIS)
    find_library(PARMETIS_LIBRARY NAMES parmetis HINTS ${ParMETIS_ROOT}/lib REQUIRED)
    find_path(PARMETIS_INCLUDE_DIR NAMES parmetis.h HINTS ${ParMETIS_ROOT}/include REQUIRED)
    add_library(ParMETIS::ParMETIS UNKNOWN IMPORTED)
    set_target_properties(ParMETIS::ParMETIS PROPERTIES
      IMPORTED_LOCATION "${PARMETIS_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${PARMETIS_INCLUDE_DIR}"
      INTERFACE_LINK_LIBRARIES "METIS::METIS")
    message(STATUS "Found ParMETIS: ${PARMETIS_LIBRARY}")
  else()
    message(STATUS "Found ParMETIS: ${ParMETIS_VERSION}")
  endif()
endif()

# Find ScaLAPACK early (needed for MUMPS/STRUMPACK CMake configs)
if(PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS)
  if(NOT SCALAPACK_ROOT)
    find_package(scalapack QUIET)
  endif()
  if(NOT TARGET SCALAPACK::SCALAPACK AND NOT TARGET scalapack)
    if(PALACE_WITH_64BIT_INT)
      set(_scalapack_mkl_name mkl_scalapack_ilp64)
    else()
      set(_scalapack_mkl_name mkl_scalapack_lp64)
    endif()
    find_library(SCALAPACK_LIBRARY NAMES scalapack ${_scalapack_mkl_name}
      HINTS ${SCALAPACK_ROOT}/lib ${CMAKE_INSTALL_PREFIX}/lib REQUIRED)
    add_library(SCALAPACK::SCALAPACK UNKNOWN IMPORTED)
    set_target_properties(SCALAPACK::SCALAPACK PROPERTIES
      IMPORTED_LOCATION "${SCALAPACK_LIBRARY}")
    message(STATUS "Found ScaLAPACK: ${SCALAPACK_LIBRARY}")
  elseif(TARGET scalapack AND NOT TARGET SCALAPACK::SCALAPACK)
    add_library(SCALAPACK::SCALAPACK ALIAS scalapack)
    message(STATUS "Found ScaLAPACK: scalapack target")
  else()
    message(STATUS "Found ScaLAPACK: SCALAPACK::SCALAPACK target")
  endif()
endif()

# Link ZLIB
find_package(ZLIB)
if(ZLIB_FOUND)
  message(STATUS "Found ZLIB: ${ZLIB_VERSION_STRING}")
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC ZLIB::ZLIB)
endif()

# Link HYPRE
find_package(HYPRE QUIET)
if(TARGET HYPRE::HYPRE)
  message(STATUS "Found HYPRE: ${HYPRE_VERSION}")
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC HYPRE::HYPRE)
else()
  find_library(HYPRE_LIBRARY NAMES HYPRE HINTS ${HYPRE_ROOT}/lib REQUIRED)
  find_path(HYPRE_INCLUDE_DIR NAMES HYPRE.h HINTS ${HYPRE_ROOT}/include REQUIRED)
  message(STATUS "Found HYPRE: ${HYPRE_LIBRARY}")
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${HYPRE_LIBRARY})
  target_include_directories(${LIB_TARGET_NAME} PUBLIC ${HYPRE_INCLUDE_DIR})
endif()

# Link SuperLU_DIST
if(PALACE_WITH_SUPERLU)
  find_package(superlu_dist QUIET)
  if(TARGET superlu_dist::superlu_dist)
    message(STATUS "Found SuperLU_DIST: ${superlu_dist_VERSION}")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC superlu_dist::superlu_dist)
  else()
    find_library(SUPERLU_DIST_LIBRARY NAMES superlu_dist HINTS ${superlu_dist_ROOT}/lib REQUIRED)
    find_path(SUPERLU_DIST_INCLUDE_DIR NAMES superlu_defs.h HINTS ${superlu_dist_ROOT}/include REQUIRED)
    message(STATUS "Found SuperLU_DIST: ${SUPERLU_DIST_LIBRARY}")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${SUPERLU_DIST_LIBRARY})
    target_include_directories(${LIB_TARGET_NAME} PUBLIC ${SUPERLU_DIST_INCLUDE_DIR})
  endif()
endif()

# Link STRUMPACK
if(PALACE_WITH_STRUMPACK)
  find_package(strumpack QUIET)
  if(TARGET strumpack::strumpack)
    message(STATUS "Found STRUMPACK: ${strumpack_VERSION}")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC strumpack::strumpack)
  else()
    find_library(STRUMPACK_LIBRARY NAMES strumpack HINTS ${strumpack_ROOT}/lib REQUIRED)
    find_path(STRUMPACK_INCLUDE_DIR NAMES StrumpackSparseSolverMPIDist.hpp HINTS ${strumpack_ROOT}/include REQUIRED)
    message(STATUS "Found STRUMPACK: ${STRUMPACK_LIBRARY}")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${STRUMPACK_LIBRARY})
    target_include_directories(${LIB_TARGET_NAME} PUBLIC ${STRUMPACK_INCLUDE_DIR})
  endif()

  # STRUMPACK dependencies (ScaLAPACK target created earlier)
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC SCALAPACK::SCALAPACK ${MPI_Fortran_LIBRARIES})

  find_package(ButterflyPACK QUIET)
  if(ButterflyPACK_FOUND)
    message(STATUS "Found ButterflyPACK")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC
      ButterflyPACK::dbutterflypack ButterflyPACK::zbutterflypack
      ButterflyPACK::sbutterflypack ButterflyPACK::cbutterflypack)
  endif()

  foreach(pkg zfp slate lapackpp blaspp ptscotch)
    find_package(${pkg} QUIET)
    if(${pkg}_FOUND)
      message(STATUS "Found ${pkg}")
      if(TARGET ${pkg}::${pkg})
        target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${pkg}::${pkg})
      else()
        target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${pkg})
      endif()
    endif()
  endforeach()
endif()

# Link MUMPS
if(PALACE_WITH_MUMPS)
  # Palace requires the real and complex double precision MUMPS libraries (dmumps and
  # zmumps).
  find_package(MUMPS QUIET)
  if(TARGET MUMPS::MUMPS)
    # The MUMPS CMake package exports MUMPS::ZMUMPS and sets MUMPS_z_FOUND when it is built
    # with complex double precision.
    if(NOT TARGET MUMPS::ZMUMPS AND NOT MUMPS_z_FOUND)
      message(FATAL_ERROR "Palace requires MUMPS with complex double precision (zmumps)")
    endif()
    message(STATUS "Found MUMPS: ${MUMPS_VERSION}")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC MUMPS::MUMPS)
  else()
    find_library(DMUMPS_LIBRARY NAMES dmumps HINTS ${MUMPS_ROOT}/lib REQUIRED)
    find_library(MUMPS_COMMON_LIBRARY NAMES mumps_common HINTS ${MUMPS_ROOT}/lib REQUIRED)
    find_library(PORD_LIBRARY NAMES pord HINTS ${MUMPS_ROOT}/lib REQUIRED)
    find_library(ZMUMPS_LIBRARY NAMES zmumps HINTS ${MUMPS_ROOT}/lib)
    if(NOT ZMUMPS_LIBRARY)
      message(FATAL_ERROR "Palace requires MUMPS with complex double precision (zmumps)")
    endif()
    find_path(MUMPS_INCLUDE_DIR NAMES zmumps_c.h HINTS ${MUMPS_ROOT}/include REQUIRED)
    message(STATUS "Found MUMPS: ${ZMUMPS_LIBRARY};${DMUMPS_LIBRARY}")
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC
      ${ZMUMPS_LIBRARY} ${DMUMPS_LIBRARY} ${MUMPS_COMMON_LIBRARY} ${PORD_LIBRARY}
      SCALAPACK::SCALAPACK ${MPI_Fortran_LIBRARIES})
    target_include_directories(${LIB_TARGET_NAME} PUBLIC ${MUMPS_INCLUDE_DIR})
  endif()
endif()

# Link cuDSS
if(PALACE_WITH_CUDSS)
  find_library(CUDSS_LIBRARY NAMES cudss HINTS ${CUDSS_DIR}/lib REQUIRED)
  find_path(CUDSS_INCLUDE_DIR NAMES cudss.h HINTS ${CUDSS_DIR}/include REQUIRED)
  message(STATUS "Found cuDSS: ${CUDSS_LIBRARY}")
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${CUDSS_LIBRARY})
  target_include_directories(${LIB_TARGET_NAME} PUBLIC ${CUDSS_INCLUDE_DIR})
endif()

# Link PT-Scotch. It needs MPI_C, but MPI is not a valid target because we only specify CXX as
# language for palace.
if(NOT TARGET MPI::MPI_C AND TARGET MPI::MPI_CXX)
  add_library(MPI::MPI_C ALIAS MPI::MPI_CXX)
endif()
find_package(SCOTCH 7.0.18 REQUIRED CONFIG)
message(STATUS "Found PT-Scotch: ${SCOTCH_VERSION}")
target_link_libraries(${LIB_TARGET_NAME} PUBLIC SCOTCH::ptscotch SCOTCH::ptscotcherr)

# Link METIS and ParMETIS (must come after SuperLU_DIST, STRUMPACK, MUMPS for static linking)
if(PALACE_WITH_PARMETIS)
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC ParMETIS::ParMETIS)
  target_compile_definitions(${LIB_TARGET_NAME} PUBLIC PALACE_WITH_PARMETIS)
endif()
target_link_libraries(${LIB_TARGET_NAME} PUBLIC METIS::METIS)

# Link SUNDIALS
if(PALACE_WITH_SUNDIALS)
  # SUNDIALS needs MPI_C, but MPI is not a valid target because we only
  # specify CXX as language for palace.
  if(NOT TARGET MPI::MPI_C AND TARGET MPI::MPI_CXX)
    add_library(MPI::MPI_C ALIAS MPI::MPI_CXX)
  endif()
  find_package(SUNDIALS REQUIRED)
  message(STATUS "Found SUNDIALS: ${SUNDIALS_VERSION}")
  # Check if we are building static or shared libraries
  if(TARGET SUNDIALS::arkode)
    set(_sundials_suffix "")
  else()
    set(_sundials_suffix "_static")
  endif()
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC
    SUNDIALS::arkode${_sundials_suffix} SUNDIALS::cvodes${_sundials_suffix}
    SUNDIALS::kinsol${_sundials_suffix} SUNDIALS::nvecparallel${_sundials_suffix}
    SUNDIALS::nvecmpiplusx${_sundials_suffix})
  if(PALACE_WITH_CUDA)
    target_link_libraries(${LIB_TARGET_NAME} PUBLIC SUNDIALS::nveccuda${_sundials_suffix})
  endif()
endif()

# Link GSLIB
if(PALACE_WITH_GSLIB)
  find_library(GSLIB_LIBRARY NAMES gs gslib HINTS ${GSLIB_ROOT}/lib REQUIRED)
  message(STATUS "Found GSLIB: ${GSLIB_LIBRARY}")
  target_link_libraries(${LIB_TARGET_NAME} PUBLIC ${GSLIB_LIBRARY})

  # Only utils/gslibversion.cpp includes the GSLIB header, for the version query
  get_filename_component(_gslib_prefix "${GSLIB_LIBRARY}" DIRECTORY)
  find_path(GSLIB_INCLUDE_DIR gslib.h
    HINTS ${GSLIB_ROOT}/include ${_gslib_prefix}/../include PATH_SUFFIXES gslib REQUIRED)
  target_sources(${LIB_TARGET_NAME} PRIVATE ${CMAKE_SOURCE_DIR}/utils/gslibversion.cpp)
  set_property(
    SOURCE ${CMAKE_SOURCE_DIR}/utils/gslibversion.cpp
    APPEND PROPERTY INCLUDE_DIRECTORIES ${GSLIB_INCLUDE_DIR}
  )
endif()

target_link_libraries(
  ${LIB_TARGET_NAME}
  PRIVATE $<BUILD_INTERFACE:$<$<CONFIG:Debug,RelWithDebInfo>:common_warnings>>
          $<$<BOOL:${PALACE_BUILD_WITH_COVERAGE}>:coverage_flags>
          $<$<BOOL:${PALACE_BUILD_WITH_SANITIZERS}>:sanitizer_flags>)
if(PALACE_WITH_GSLIB)
  target_compile_definitions(${LIB_TARGET_NAME}
    PUBLIC PALACE_WITH_GSLIB
  )
endif()

# Tell utils/versions.cpp which optional dependencies are linked. Versions of dependencies
# without a header or runtime query that Palace can reach are taken from CMake.
set(VERSION_DEFINITIONS)
if(PALACE_WITH_SUPERLU)
  list(APPEND VERSION_DEFINITIONS PALACE_WITH_SUPERLU)
endif()
if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  list(APPEND VERSION_DEFINITIONS PALACE_WITH_UMPIRE)
endif()
if(PALACE_WITH_CUDSS)
  list(APPEND VERSION_DEFINITIONS PALACE_WITH_CUDSS)
endif()
if(ZLIB_FOUND)
  list(APPEND VERSION_DEFINITIONS PALACE_WITH_ZLIB)
endif()
foreach(pkg zfp slate lapackpp blaspp)
  if(PALACE_WITH_STRUMPACK AND ${pkg}_FOUND)
    string(TOUPPER ${pkg} _pkg)
    list(APPEND VERSION_DEFINITIONS PALACE_WITH_${_pkg})
  endif()
endforeach()
# The BLAS/LAPACK vendor selects which vendor-specific version query to compile in. Match
# BLA_VENDOR and library file names only, since directory names (e.g. hashes) are arbitrary.
set(_blas_lapack "${BLA_VENDOR}")
foreach(_lib IN LISTS LAPACK_LIBRARIES BLAS_LIBRARIES)
  get_filename_component(_lib "${_lib}" NAME)
  list(APPEND _blas_lapack "${_lib}")
endforeach()
string(TOLOWER "${_blas_lapack}" _blas_lapack)
if(_blas_lapack MATCHES "(^|;)(lib)?openblas")
  list(APPEND VERSION_DEFINITIONS PALACE_BLAS_OPENBLAS)
  # ILP64 OpenBLAS built with SYMBOLSUFFIX=64_ is named libopenblas64_
  if(_blas_lapack MATCHES "(^|;)(lib)?openblas[op]?64_")
    list(APPEND VERSION_DEFINITIONS PALACE_BLAS_OPENBLAS64)
  endif()
elseif(_blas_lapack MATCHES "(^|;)((lib)?mkl_|intel10)")
  list(APPEND VERSION_DEFINITIONS PALACE_BLAS_MKL)
elseif(_blas_lapack MATCHES "(^|;)((lib)?armpl|arm)")
  list(APPEND VERSION_DEFINITIONS PALACE_BLAS_ARMPL)
elseif(_blas_lapack MATCHES "(^|;)((lib)?blis|aocl)")
  list(APPEND VERSION_DEFINITIONS PALACE_BLAS_AOCL)
endif()
if(nlohmann_json_schema_validator_VERSION)
  list(APPEND VERSION_DEFINITIONS
    "PALACE_JSON_SCHEMA_VALIDATOR_VERSION=\"${nlohmann_json_schema_validator_VERSION}\"")
endif()
if(PALACE_WITH_ARPACK AND arpackng_VERSION)
  list(APPEND VERSION_DEFINITIONS "PALACE_ARPACK_VERSION=\"${arpackng_VERSION}\"")
endif()
if(PALACE_WITH_STRUMPACK AND ButterflyPACK_FOUND AND ButterflyPACK_VERSION)
  list(APPEND VERSION_DEFINITIONS
    "PALACE_BUTTERFLYPACK_VERSION=\"${ButterflyPACK_VERSION}\"")
endif()
# libxsmm and MAGMA are only linked by libCEED, so check its pkg-config dependencies. Query
# pkg-config directly, since pkg_check_modules caches its results across reconfigures.
if(libCEED_STATIC_LIBRARIES MATCHES "(^|;)(:lib)?xsmm(\\.a)?(;|$)")
  execute_process(
    COMMAND ${PKG_CONFIG_EXECUTABLE} --modversion libxsmm
    OUTPUT_VARIABLE _libxsmm_version OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE _result ERROR_QUIET
  )
  if(_result EQUAL 0 AND _libxsmm_version)
    list(APPEND VERSION_DEFINITIONS "PALACE_LIBXSMM_VERSION=\"${_libxsmm_version}\"")
  endif()
endif()
if(libCEED_STATIC_LIBRARIES MATCHES "(^|;)(:lib)?magma(\\.a)?(;|$)")
  # magma.pc carries no version, so read it from the headers
  pkg_get_variable(_magma_includedir magma includedir)
  find_file(MAGMA_TYPES_HEADER magma_types.h HINTS ${_magma_includedir})
  if(MAGMA_TYPES_HEADER)
    set(_magma_version)
    foreach(_part MAJOR MINOR MICRO)
      file(STRINGS ${MAGMA_TYPES_HEADER} _define
        REGEX "^#define MAGMA_VERSION_${_part}[ \t]+[0-9]+")
      if(NOT _define MATCHES "^#define MAGMA_VERSION_${_part}[ \t]+([0-9]+)")
        set(_magma_version)
        break()
      endif()
      list(APPEND _magma_version ${CMAKE_MATCH_1})
    endforeach()
    if(_magma_version)
      list(JOIN _magma_version "." _magma_version)
      list(APPEND VERSION_DEFINITIONS "PALACE_MAGMA_VERSION=\"${_magma_version}\"")
    endif()
  endif()
endif()
set_property(
  SOURCE ${CMAKE_SOURCE_DIR}/utils/versions.cpp
  APPEND PROPERTY COMPILE_DEFINITIONS "${VERSION_DEFINITIONS}"
)


# Install target and helper scripts
install(
  TARGETS ${TARGET_NAME} ${LIB_TARGET_NAME}
  RUNTIME DESTINATION bin
)
install(
  FILES ${CMAKE_SOURCE_DIR}/../scripts/palace ${CMAKE_SOURCE_DIR}/../scripts/validate-config
  DESTINATION bin
  PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE
              WORLD_READ WORLD_EXECUTE
)
install(
  DIRECTORY ${CMAKE_SOURCE_DIR}/../scripts/schema
  DESTINATION bin
  FILE_PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ WORLD_READ
)
install(
  DIRECTORY ${CMAKE_SOURCE_DIR}/fem/qfunctions
  DESTINATION include/palace
  FILE_PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ WORLD_READ
)

# Add tests (disabled by default)
add_subdirectory(../test/unit ${CMAKE_BINARY_DIR}/test/unit EXCLUDE_FROM_ALL)

# Status messages for build settings
message(STATUS "CMake build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Building for architecture: ${CMAKE_SYSTEM_PROCESSOR}")
message(STATUS "Summary of extra compiler flags: ${CMAKE_CXX_FLAGS}")
message(STATUS "Installation directory: ${CMAKE_INSTALL_PREFIX}/bin")
