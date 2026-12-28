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
if(DEFINED PALACE_BUILD_EXTERNAL_DEPS AND NOT PALACE_BUILD_EXTERNAL_DEPS)
  message(FATAL_ERROR "PALACE_BUILD_EXTERNAL_DEPS=OFF is not supported: to build Palace with "
    "existing dependencies, configure ${CMAKE_SOURCE_DIR}/palace")
endif()

# Initialize the project
project(palace-superbuild LANGUAGES CXX C VERSION 0.20.0)

# Define build settings and defaults
set(PALACE_WITH_64BIT_INT OFF CACHE BOOL "Use 64 bit integers")
set(PALACE_WITH_64BIT_BLAS_INT OFF CACHE BOOL "Use ILP64 BLAS/LAPACK interface instead of LP64 (experimental, not recommended)")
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
  "Path to the CMake package of an existing Enzyme installation (build Enzyme when empty)"
)

# Enable Fortran if required
if(PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS OR PALACE_WITH_ARPACK)
  enable_language(Fortran)
  # Clang and GCC can differ in whether they link position-independent executables by
  # default, and the objects of one then do not link into the executables of the other
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    foreach(_lang IN ITEMS C CXX Fortran)
      string(APPEND CMAKE_${_lang}_FLAGS " -fPIC")
    endforeach()
  endif()
endif()

# Enable CUDA/HIP if required
if(PALACE_WITH_CUDA AND PALACE_WITH_HIP)
  message(FATAL_ERROR "PALACE_WITH_CUDA is not compatible with PALACE_WITH_HIP")
endif()
if(PALACE_WITH_CUDA)
  # enable_language(CUDA) initializes CMAKE_CUDA_ARCHITECTURES from CUDAARCHS
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES AND "$ENV{CUDAARCHS}" STREQUAL "")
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
  # The ROCm installation of the HIP compiler (clang++ in <ROCm>/llvm/bin), found by CMake
  file(REAL_PATH "${CMAKE_HIP_COMPILER_ROCM_ROOT}" HIP_COMPILER_ROCM_DIR)
  set(ROCM_DIR "${HIP_COMPILER_ROCM_DIR}" CACHE STRING
    "ROCm installation directory, typically /opt/rocm"
  )
  message(STATUS "Found HIP: ${ROCM_DIR}")
  # enable_language(HIP) sets a default CMAKE_HIP_ARCHITECTURES only on the first configure
  if("${CMAKE_HIP_ARCHITECTURES}" STREQUAL "")
    message(FATAL_ERROR "Set CMAKE_HIP_ARCHITECTURES to the GPU architectures to build for "
      "(for example gfx90a)")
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

# Warn about known bugs of the compilers before the dependencies are built with them
include(${CMAKE_SOURCE_DIR}/palace/cmake/CheckCompilerFeatureSupport.cmake)
foreach(LANG C CXX Fortran)
  if(CMAKE_${LANG}_COMPILER_LOADED)
    check_gcc_pr124802(${LANG})
  endif()
endforeach()

# Intel classic compilers are not supported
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

# CMake leaves the implicit link directories out of the RPATHs. They include the directories
# of LIBRARY_PATH (set by the environment scripts of Intel oneAPI), which the dynamic linker
# does not search, and the CUDA library directory. Add those of the BLAS/LAPACK, MPI, and
# CUDA libraries with linker flags, since some dependencies override CMAKE_INSTALL_RPATH.
if(CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(_library_path)
  string(REPLACE ":" ";" _dirs "$ENV{LIBRARY_PATH}")
  foreach(_dir IN LISTS _dirs)
    get_filename_component(_dir "${_dir}" REALPATH)
    list(APPEND _library_path "${_dir}")
  endforeach()
  set(_rpath_dirs ${CUDAToolkit_LIBRARY_DIR})
  string(REPLACE "$<SEMICOLON>" ";" _libraries "${BLAS_LAPACK_LIBRARIES}")
  foreach(_lib IN LISTS _libraries MPI_C_LIBRARIES MPI_CXX_LIBRARIES)
    get_filename_component(_dir "${_lib}" DIRECTORY)
    get_filename_component(_real_dir "${_dir}" REALPATH)
    if(IS_ABSOLUTE "${_lib}" AND _real_dir IN_LIST _library_path)
      list(APPEND _rpath_dirs "${_dir}")
    endif()
  endforeach()
  list(REMOVE_DUPLICATES _rpath_dirs)
  foreach(_dir IN LISTS _rpath_dirs)
    if(NOT _dir IN_LIST CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES)
      string(APPEND CMAKE_EXE_LINKER_FLAGS " -Wl,-rpath,${_dir}")
      string(APPEND CMAKE_SHARED_LINKER_FLAGS " -Wl,-rpath,${_dir}")
    endif()
  endforeach()
endif()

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
# Search the dependencies built here before other installations of them
if(NOT "${CMAKE_PREFIX_PATH}" STREQUAL "")
  string(REPLACE ";" "$<SEMICOLON>" PALACE_CMAKE_PREFIX_PATH "${CMAKE_PREFIX_PATH}")
  list(APPEND PALACE_SUPERBUILD_DEFAULT_ARGS
    "-DCMAKE_PREFIX_PATH=${CMAKE_INSTALL_PREFIX}$<SEMICOLON>${PALACE_CMAKE_PREFIX_PATH}"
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
add_subdirectory("extern")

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
