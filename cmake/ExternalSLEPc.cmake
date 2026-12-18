# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build PETSc and SLEPc
#

# Force build order
set(PETSC_DEPENDENCIES)
set(SLEPC_DEPENDENCIES petsc)

# First build PETSc
set(PETSC_OPTIONS
  "COPTFLAGS=${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_${BUILD_TYPE_UPPER}}"
  "CXXOPTFLAGS=${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${BUILD_TYPE_UPPER}}"
  "--prefix=${CMAKE_INSTALL_PREFIX}"
  "--with-cc=${CMAKE_C_COMPILER}"
  "--with-cxx=${CMAKE_CXX_COMPILER}"
  "--with-fc=0"
  "--with-scalar-type=complex"
  "--with-precision=double"
  "--with-clanguage=c"
  "--with-x=0"
  # "--with-petsc4py=1"
)
if(CMAKE_BUILD_TYPE MATCHES "Debug|debug|DEBUG")
  list(APPEND PETSC_OPTIONS "--with-debugging=1")
else()
  list(APPEND PETSC_OPTIONS "--with-debugging=0")
endif()
if(BUILD_SHARED_LIBS)
  list(APPEND PETSC_OPTIONS "--with-shared-libraries=1")
else()
  list(APPEND PETSC_OPTIONS "--with-shared-libraries=0")
endif()
if(PALACE_WITH_64BIT_INT)
  list(APPEND PETSC_OPTIONS "--with-64-bit-indices")
endif()
if(PALACE_WITH_64BIT_BLAS_INT)
  list(APPEND PETSC_OPTIONS "--known-64-bit-blas-indices=1")
  list(APPEND PETSC_OPTIONS "--with-64-bit-blas-indices")
else()
  list(APPEND PETSC_OPTIONS "--known-64-bit-blas-indices=0")
endif()
if(PALACE_WITH_OPENMP)
  list(APPEND PETSC_OPTIONS "--with-openmp")
endif()

# User might specify the MPI compiler wrappers directly, otherwise we need to supply MPI
# as found from the CMake module
if(NOT MPI_FOUND)
  message(FATAL_ERROR "MPI is not found when trying to build PETSc")
endif()
if(NOT CMAKE_CXX_COMPILER STREQUAL MPI_CXX_COMPILER)
  # For OpenMPI at least, when given a C++ compiler, PETSc needs the C++ MPI libraries for
  # its CxxMPICheck
  string(REPLACE ";" "," PETSC_MPI_LIBRARIES "${MPI_CXX_LIBRARIES}")
  string(REPLACE ";" "," PETSC_MPI_INCLUDE_DIRS "${MPI_CXX_INCLUDE_DIRS}")
  list(APPEND PETSC_OPTIONS
    "--with-mpi-lib=[${PETSC_MPI_LIBRARIES}]"
    "--with-mpi-include=[${PETSC_MPI_INCLUDE_DIRS}]"
  )
endif()

# Configure BLAS/LAPACK
if(NOT "${BLAS_LAPACK_LIBRARIES}" STREQUAL "")
  string(REPLACE "$<SEMICOLON>" "," PETSC_BLAS_LAPACK_LIBRARIES "${BLAS_LAPACK_LIBRARIES}")
  list(APPEND PETSC_OPTIONS
    "--with-blaslapack-lib=[${PETSC_BLAS_LAPACK_LIBRARIES}]"
  )
  # PETSc detects the optional MKL extensions from the headers
  if(BLA_VENDOR MATCHES "^Intel" AND NOT MKL_DIR STREQUAL "")
    list(APPEND PETSC_OPTIONS "--with-blaslapack-include=[${MKL_DIR}/include]")
  endif()
endif()

# Configure GPU support
if(PALACE_WITH_CUDA)
  list(APPEND PETSC_OPTIONS "--with-cuda")
  if(NOT "${CMAKE_CUDA_ARCHITECTURES}" STREQUAL "")
    palace_cuda_gencode_flags(
      PETSC_CUDA_GENCODE_FLAGS "${CMAKE_CUDA_ARCHITECTURES}"
    )
    list(GET CMAKE_CUDA_ARCHITECTURES 0 PETSC_CUDA_ARCH_RAW)
    palace_parse_cuda_architecture(
      "${PETSC_CUDA_ARCH_RAW}" PETSC_CUDA_ARCH PETSC_CUDA_ARCH_KIND
    )
    list(APPEND PETSC_OPTIONS
      "CUDAFLAGS=${PETSC_CUDA_GENCODE_FLAGS}"
      # PETSc 3.24 needs one architecture to avoid probing for a local GPU.
      # CUDAFLAGS above controls the complete set of generated device code.
      "--with-cuda-arch=${PETSC_CUDA_ARCH}"
    )
  endif()
endif()
if(PALACE_WITH_HIP)
  list(APPEND PETSC_OPTIONS "--with-hip")
  if(NOT "${CMAKE_HIP_ARCHITECTURES}" STREQUAL "")
    list(GET CMAKE_HIP_ARCHITECTURES 0 PETSC_HIP_ARCH)
    list(APPEND PETSC_OPTIONS
      "--with-hip-arch=${PETSC_HIP_ARCH}"
    )
  endif()
endif()

string(REPLACE ";" "; " PETSC_OPTIONS_PRINT "${PETSC_OPTIONS}")
message(STATUS "PETSC_OPTIONS: ${PETSC_OPTIONS_PRINT}")

# Shallow clones for tag or branch names, since the full histories are large (a commit hash
# needs the full history)
foreach(_pkg PETSC SLEPC)
  if(EXTERN_${_pkg}_GIT_TAG MATCHES "^[0-9a-f]+$")
    set(${_pkg}_GIT_SHALLOW FALSE)
  else()
    set(${_pkg}_GIT_SHALLOW TRUE)
  endif()
endforeach()

include(ExternalProject)
ExternalProject_Add(petsc
  DEPENDS             ${PETSC_DEPENDENCIES}
  GIT_REPOSITORY      ${EXTERN_PETSC_URL}
  GIT_TAG             ${EXTERN_PETSC_GIT_TAG}
  GIT_SHALLOW         ${PETSC_GIT_SHALLOW}
  SOURCE_DIR          ${CMAKE_BINARY_DIR}/extern/petsc
  INSTALL_DIR         ${CMAKE_INSTALL_PREFIX}
  PREFIX              ${CMAKE_BINARY_DIR}/extern/petsc-cmake
  BUILD_IN_SOURCE     TRUE
  UPDATE_COMMAND      ""
  CONFIGURE_COMMAND   ./configure ${PETSC_OPTIONS}
  # TEST_COMMAND        ${CMAKE_MAKE_PROGRAM} check  # Use auto-detected PETSC_DIR/PETSC_ARCH
  TEST_COMMAND        ""
  TEST_BEFORE_INSTALL TRUE
)

# Configure SLEPc eigenvalue solver (most options come from PETSc)
set(SLEPC_OPTIONS
  "--prefix=${CMAKE_INSTALL_PREFIX}"
  "--with-feast=0"
  "--with-arpack=0"
  # "--with-slepc4py=1
)

string(REPLACE ";" "; " SLEPC_OPTIONS_PRINT "${SLEPC_OPTIONS}")
message(STATUS "SLEPC_OPTIONS: ${SLEPC_OPTIONS_PRINT}")

# Patches: convergence checks within Krylov-Schur cycles (EPSKrylovSchurSetCheckInterval)
set(SLEPC_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/slepc/patch_krylovschur_check_interval.diff"
)

include(ExternalProject)
ExternalProject_Add(slepc
  DEPENDS             ${SLEPC_DEPENDENCIES}
  GIT_REPOSITORY      ${EXTERN_SLEPC_URL}
  GIT_TAG             ${EXTERN_SLEPC_GIT_TAG}
  GIT_SHALLOW         ${SLEPC_GIT_SHALLOW}
  SOURCE_DIR          ${CMAKE_BINARY_DIR}/extern/slepc
  INSTALL_DIR         ${CMAKE_INSTALL_PREFIX}
  PREFIX              ${CMAKE_BINARY_DIR}/extern/slepc-cmake
  BUILD_IN_SOURCE     TRUE
  UPDATE_COMMAND      ""
  PATCH_COMMAND
    git reset --hard &&
    git clean -fd &&
    git apply "${SLEPC_PATCH_FILES}"
  CONFIGURE_COMMAND   SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ./configure ${SLEPC_OPTIONS}
  BUILD_COMMAND       SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ${PALACE_MAKE_COMMAND}
  INSTALL_COMMAND     SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ${PALACE_MAKE_COMMAND} install
  # TEST_COMMAND        SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ${CMAKE_MAKE_PROGRAM} check
  TEST_COMMAND        ""
  TEST_BEFORE_INSTALL TRUE
)
