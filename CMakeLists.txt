# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# CMake superbuild for Palace and its dependencies
#

# CMake 3.27 was released in Jul. 2023 (required for AOCL in FindBLAS/FindLAPACK)
cmake_minimum_required(VERSION 3.27)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Prohibit in-source builds
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR "In-source builds are prohibited")
endif()

# Initialize the project
project(palace-superbuild LANGUAGES CXX C VERSION 0.20.0)

# Define build settings and defaults
set(PALACE_WITH_64BIT_INT OFF CACHE BOOL "Use 64 bit integers")
set(PALACE_WITH_64BIT_BLAS_INT OFF CACHE BOOL "Use ILP64 BLAS/LAPACK interface instead of LP64 (experimental, not recommended)")
set(PALACE_WITH_OPENMP OFF CACHE BOOL "Use OpenMP for shared-memory parallelism")
set(PALACE_WITH_CUDA OFF CACHE BOOL "Use CUDA for NVIDIA GPU support")
set(PALACE_WITH_HIP OFF CACHE BOOL "Use HIP for AMD or NVIDIA GPU support")
set(PALACE_PRECISION "double" CACHE STRING "Floating-point precision for Palace, MFEM, hypre and libCEED (double or single)")
set_property(CACHE PALACE_PRECISION PROPERTY STRINGS double single)

set(PALACE_BUILD_EXTERNAL_DEPS ON CACHE BOOL "Build external third-party dependency libraries")
set(PALACE_WITH_SUPERLU ON CACHE BOOL "Build with SuperLU_DIST sparse direct solver")
set(PALACE_WITH_STRUMPACK OFF CACHE BOOL "Build with STRUMPACK sparse direct solver")
set(PALACE_WITH_MUMPS OFF CACHE BOOL "Build with MUMPS sparse direct solver")
set(PALACE_WITH_CUDSS OFF CACHE BOOL "Build with cuDSS sparse direct solver")
set(PALACE_WITH_PARMETIS OFF CACHE BOOL "Build with ParMETIS column ordering for sparse direct solvers")
set(PALACE_WITH_SLEPC ON CACHE BOOL "Build with SLEPc eigenvalue solver")
set(PALACE_WITH_ARPACK OFF CACHE BOOL "Build with ARPACK eigenvalue solver")
set(PALACE_WITH_LIBXSMM ON CACHE BOOL "Build with LIBXSMM backend for libCEED")
set(PALACE_WITH_MAGMA ON CACHE BOOL "Build with MAGMA backend for libCEED")
set(PALACE_WITH_GSLIB ON CACHE BOOL "Build with GSLIB library for high-order field interpolation")

set(PALACE_WITH_STRUMPACK_BUTTERFLYPACK OFF CACHE BOOL "Build with ButterflyPACK support for STRUMPACK solver")
set(PALACE_WITH_STRUMPACK_ZFP OFF CACHE BOOL "Build with ZFP support for STRUMPACK solver")

set(PALACE_WITH_SUNDIALS ON CACHE BOOL "Build with SUNDIALS differential/algebraic equations solver")

set(ANALYZE_SOURCES_CLANG_TIDY OFF CACHE BOOL "Run static analysis checks using clang-tidy")
set(ANALYZE_SOURCES_CPPCHECK OFF CACHE BOOL "Run static analysis checks using cppcheck")

set(PALACE_BUILD_WITH_COVERAGE OFF CACHE BOOL "Compile Palace with coverage flags (source-based for LLVM; gcov for GCC)")
set(PALACE_BUILD_WITH_SANITIZERS OFF CACHE BOOL "Compile Palace with sanitizers (AddressSanitizer + UndefinedBehaviorSanitizer)")
set(PALACE_WITH_ENZYME OFF CACHE BOOL "Build Enzyme support for Palace unit tests")
set(PALACE_TESTS_NUMPROC 2 CACHE STRING "MPI ranks per [Parallel] unit-test case")
set(PALACE_REGRESSION_NUMPROC 2 CACHE STRING "MPI ranks per [Regression]/[Long] case")
set(PALACE_TESTS_OMP_THREADS 1 CACHE STRING "OpenMP threads per test process")
set(PALACE_GIT_COMMIT_ID "" CACHE STRING "Version string to embed instead of git describe")
set(PALACE_BUILD_ID "" CACHE STRING "Build identifier to embed (e.g. Spack DAG hash)")
set(LLVM_DIR "" CACHE PATH "Path to the LLVM CMake package used to build Enzyme")
set(ENZYME_DIR "" CACHE PATH
  "Path to an existing Enzyme installation (build Enzyme when empty)"
)

# Enable Fortran if required
if(PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS OR PALACE_WITH_ARPACK)
  enable_language(Fortran)
endif()

if(NOT PALACE_PRECISION MATCHES "^(double|single)$")
  message(FATAL_ERROR "PALACE_PRECISION must be double or single (got ${PALACE_PRECISION})")
endif()
if(PALACE_PRECISION STREQUAL "single" AND (PALACE_WITH_SLEPC OR PALACE_WITH_SUPERLU OR
   PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS OR PALACE_WITH_CUDSS OR PALACE_WITH_SUNDIALS OR
   PALACE_WITH_GSLIB OR PALACE_WITH_LIBXSMM))
  message(FATAL_ERROR "PALACE_PRECISION=single supports only ARPACK and MAGMA among the optional "
                      "packages; disable SLEPc, SuperLU_DIST, STRUMPACK, MUMPS, cuDSS, SUNDIALS, "
                      "GSLIB and LIBXSMM")
endif()

# Enable CUDA/HIP if required
if(PALACE_WITH_CUDA AND PALACE_WITH_HIP)
  message(FATAL_ERROR "PALACE_WITH_CUDA is not compatible with PALACE_WITH_HIP")
endif()
if(PALACE_WITH_CUDA)
  # Note: The new behavior of CMake policy CMP0104 will initialize CMAKE_CUDA_ARCHITECTURES
  # to an (old) compatible value even when not set by the user.
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES OR CMAKE_CUDA_ARCHITECTURES STREQUAL "52")
    find_program(NVIDIA_SMI_CMD nvidia-smi)
    if(NVIDIA_SMI_CMD)
      execute_process(COMMAND ${NVIDIA_SMI_CMD} --query-gpu=compute_cap --format=csv,noheader
        OUTPUT_VARIABLE CUDA_CAPS RESULT_VARIABLE SMI_RESULT ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)
      if(SMI_RESULT EQUAL 0 AND CUDA_CAPS)
        # Remove dots (8.6 -> 86) and convert newlines to semicolons
        string(REGEX REPLACE "\\." "" CUDA_CAPS "${CUDA_CAPS}")
        string(REGEX REPLACE "\n" ";" CUDA_CAPS "${CUDA_CAPS}")
        list(REMOVE_DUPLICATES CUDA_CAPS)
        set(CMAKE_CUDA_ARCHITECTURES "${CUDA_CAPS}")
        message(STATUS "Detected CUDA architectures: ${CMAKE_CUDA_ARCHITECTURES}")
      else()
        set(CMAKE_CUDA_ARCHITECTURES "70")
        message(STATUS "nvidia-smi failed, using default CUDA architecture: 70")
      endif()
    else()
      set(CMAKE_CUDA_ARCHITECTURES "70")
      message(STATUS "nvidia-smi not found, using default CUDA architecture: 70")
    endif()
    set(CMAKE_CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}" CACHE STRING "CUDA architectures" FORCE)
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  # Fail before building dependencies: Palace's C++20 device code needs nvcc 12.0
  if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA" AND
     CMAKE_CUDA_COMPILER_VERSION VERSION_LESS 12.0)
    message(FATAL_ERROR
      "PALACE_WITH_CUDA requires CUDA 12.0 or later (found ${CMAKE_CUDA_COMPILER_VERSION})")
  endif()
elseif(PALACE_WITH_HIP)
  enable_language(HIP)
  get_filename_component(HIPCC_DIR ${CMAKE_HIP_COMPILER} DIRECTORY)
  get_filename_component(BIN_HIPCC_DIR ${HIPCC_DIR} DIRECTORY)
  set(ROCM_DIR "${BIN_HIPCC_DIR}" CACHE STRING
    "CUDA installation directory, typically /opt/rocm"
  )
  message(STATUS "Found HIP: ${ROCM_DIR}")
  if(NOT DEFINED CMAKE_HIP_ARCHITECTURES)
    message(STATUS "Setting CMAKE_HIP_ARCHITECTURES to 'gfx900' as none were specified")
    set(CMAKE_HIP_ARCHITECTURES "gfx900" CACHE STRING
      "Specifies the list of AMD GPU architectures to generate device code for"
    )
  endif()
endif()

# Set a default build type if none was provided
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting CMAKE_BUILD_TYPE to 'Release' as none was specified")
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING
    "Specifies the build type ('Debug' or 'Release', for example)" FORCE
  )
endif()

string(TOUPPER "${CMAKE_BUILD_TYPE}" BUILD_TYPE_UPPER)

# Set a default installation location if none was provided
if(NOT CMAKE_INSTALL_PREFIX OR CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  message(STATUS "Setting CMAKE_INSTALL_PREFIX to '${CMAKE_BINARY_DIR}' as none was specified")
  set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}" CACHE STRING
    "Install directory used by install()" FORCE
  )
endif()

# Set a default for dependency library builds if none was provided
if(NOT DEFINED BUILD_SHARED_LIBS)
  message(STATUS "Setting BUILD_SHARED_LIBS to 'OFF' as it was not specified")
  set(BUILD_SHARED_LIBS OFF CACHE BOOL
    "Global flag to cause add_library() to create shared libraries if ON"
  )
endif()

# Configure default RPATH for installed targets if not provided
if(NOT DEFINED CMAKE_INSTALL_RPATH)
  message(STATUS "Setting CMAKE_INSTALL_RPATH to '\${CMAKE_INSTALL_PREFIX}/lib;\${CMAKE_INSTALL_PREFIX}/lib64' as it was not specified")
  set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib$<SEMICOLON>${CMAKE_INSTALL_PREFIX}/lib64" CACHE STRING
    "Global RPATH to use for installed targets"
  )
endif()
if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  message(STATUS "Setting CMAKE_INSTALL_RPATH_USE_LINK_PATH to 'ON' as it was not specified")
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON CACHE BOOL
    "Global flag to append to the RPATH of installed binaries any directories which linked library files if ON"
  )
endif()

# Add extra CMake modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
include(ArchitectureHelpers)

# Intel classic compilers no longer supported (prior to CMake 3.20, the new compilers are
# detected as Clang instead of IntelLLVM)
if(CMAKE_C_COMPILER_ID STREQUAL "Intel" OR CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
  message(WARNING "The Intel classic compilers (icc/icpc) are no longer supported and \
have been replaced by the newer Clang-based icx/icpx from Intel oneAPI")
endif()

# cuDSS is only for CUDA builds
if(PALACE_WITH_CUDSS AND NOT PALACE_WITH_CUDA)
  message(FATAL_ERROR "PALACE_WITH_CUDSS requires PALACE_WITH_CUDA")
endif()

# MAGMA is only for GPU builds
if(PALACE_WITH_MAGMA AND NOT (PALACE_WITH_CUDA OR PALACE_WITH_HIP))
  message(STATUS "Disabling MAGMA due to lack of CUDA or HIP support")
  set(PALACE_WITH_MAGMA OFF CACHE BOOL
    "Build with MAGMA backend when libCEED is enabled" FORCE
  )
endif()

# Umpire is only for GPU builds.
if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  set(PALACE_WITH_UMPIRE ON)
else()
  set(PALACE_WITH_UMPIRE OFF)
endif()

# MPI is required for most dependency builds
message(STATUS "====================== Configuring MPI dependency ======================")
find_package(MPI REQUIRED)

# Add BLAS/LAPACK libraries
message(STATUS "================= Configuring BLAS/LAPACK dependencies =================")
include(ExternalBLASLAPACK)

# Default arguments for all external CMake builds (needs to happen after BLAS/LAPACK
# detection in case CMAKE_PREFIX_PATH is modified). Compilers and flags are added on a
# package by package basis.
# See Spack docs: http://tinyurl.com/43t2recp
set(PALACE_SUPERBUILD_DEFAULT_ARGS
  "-DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}"
  "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}"
  "-DBUILD_SHARED_LIBS=${BUILD_SHARED_LIBS}"
  "-DCMAKE_EXE_LINKER_FLAGS=${CMAKE_EXE_LINKER_FLAGS}"
  "-DCMAKE_MODULE_LINKER_FLAGS=${CMAKE_MODULE_LINKER_FLAGS}"
  "-DCMAKE_SHARED_LINKER_FLAGS=${CMAKE_SHARED_LINKER_FLAGS}"
  "-DCMAKE_STATIC_LINKER_FLAGS=${CMAKE_STATIC_LINKER_FLAGS}"
)
if(NOT "${CMAKE_PREFIX_PATH}" STREQUAL "")
  string(REPLACE ";" "$<SEMICOLON>" PALACE_CMAKE_PREFIX_PATH "${CMAKE_PREFIX_PATH}")
  list(APPEND PALACE_SUPERBUILD_DEFAULT_ARGS
    "-DCMAKE_PREFIX_PATH=${PALACE_CMAKE_PREFIX_PATH}$<SEMICOLON>${CMAKE_INSTALL_PREFIX}"
  )
else()
  list(APPEND PALACE_SUPERBUILD_DEFAULT_ARGS
    "-DCMAKE_PREFIX_PATH=${CMAKE_INSTALL_PREFIX}"
  )
endif()
if(NOT "${CMAKE_INSTALL_RPATH}" STREQUAL "")
  string(REPLACE ";" "$<SEMICOLON>" PALACE_CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_RPATH}")
  list(APPEND PALACE_SUPERBUILD_DEFAULT_ARGS
    "-DCMAKE_INSTALL_RPATH=${PALACE_CMAKE_INSTALL_RPATH}"
  )
endif()
if(NOT "${CMAKE_INSTALL_RPATH_USE_LINK_PATH}" STREQUAL "")
  list(APPEND PALACE_SUPERBUILD_DEFAULT_ARGS
    "-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=${CMAKE_INSTALL_RPATH_USE_LINK_PATH}"
  )
endif()

# Sub-make for the external project steps: $(MAKE) passes the parent make's jobserver, which
# GNU make 4.3 and later otherwise drop (building at -j1)
set(PALACE_MAKE_COMMAND "$(MAKE)")

# Add other third-party dependency builds
include(ExternalGitTags)
if(PALACE_BUILD_EXTERNAL_DEPS)
  add_subdirectory("extern")
endif()

# Add the main Palace project
message(STATUS "========================== Configuring Palace ==========================")
include(ExternalPalace)

# Create CTestTestfile manually (don't use enable_testing() as it gets overwritten)
file(WRITE "${CMAKE_BINARY_DIR}/CTestTestfile.cmake" "
# CMake generated Testfile for Palace superbuild
set(CTEST_PROJECT_NAME \"palace\")

# Include palace unit tests
subdirs(\"palace-build/test/unit\")
")

# Finished with superbuild configuration
message(STATUS "======================= Configure stage complete =======================")
