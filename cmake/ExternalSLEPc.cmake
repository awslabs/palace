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
  "LDFLAGS=${CMAKE_SHARED_LINKER_FLAGS}"
  "--prefix=${CMAKE_INSTALL_PREFIX}"
  "--with-cc=${CMAKE_C_COMPILER}"
  "--with-cxx=${CMAKE_CXX_COMPILER}"
  "--with-fc=0"
  "--with-scalar-type=complex"
  "--with-precision=double"
  "--with-clanguage=c"
  "--with-x=0"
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
string(REPLACE "$<SEMICOLON>" "," PETSC_BLAS_LAPACK_LIBRARIES "${BLAS_LAPACK_LIBRARIES}")
list(APPEND PETSC_OPTIONS
  "--with-blaslapack-lib=[${PETSC_BLAS_LAPACK_LIBRARIES}]"
)
# PETSc detects the optional MKL extensions from the headers
if(BLA_VENDOR MATCHES "^Intel" AND NOT MKL_DIR STREQUAL "")
  list(APPEND PETSC_OPTIONS "--with-blaslapack-include=[${MKL_DIR}/include]")
endif()

# Configure GPU support
if(PALACE_WITH_CUDA)
  list(APPEND PETSC_OPTIONS "--with-cuda")
  if(NOT "${CMAKE_CUDA_ARCHITECTURES}" STREQUAL "")
    palace_cuda_gencode_flags(
      PETSC_CUDA_GENCODE_FLAGS "${CMAKE_CUDA_ARCHITECTURES}"
    )
    # Without --with-cuda-arch PETSc probes the GPU of the build host. It takes plain
    # numbers (80,90) and adds their cubins to CUDAFLAGS, which has the exact device code.
    palace_cuda_sm_targets(PETSC_CUDA_ARCH "${CMAKE_CUDA_ARCHITECTURES}")
    string(REGEX REPLACE "sm_([0-9]+)[af]?" "\\1" PETSC_CUDA_ARCH "${PETSC_CUDA_ARCH}")
    string(REPLACE " " "," PETSC_CUDA_ARCH "${PETSC_CUDA_ARCH}")
    list(APPEND PETSC_OPTIONS
      "CUDAFLAGS=${PETSC_CUDA_GENCODE_FLAGS}"
      "--with-cuda-arch=${PETSC_CUDA_ARCH}"
    )
  endif()
endif()
if(PALACE_WITH_HIP)
  list(APPEND PETSC_OPTIONS "--with-hip")
  if(NOT "${CMAKE_HIP_ARCHITECTURES}" STREQUAL "")
    # --with-hip-arch goes to --offload-arch, which takes a comma-separated list
    list(JOIN CMAKE_HIP_ARCHITECTURES "," PETSC_HIP_ARCH)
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
  TEST_COMMAND        ""
)

# Configure SLEPc eigenvalue solver (most options come from PETSc)
set(SLEPC_OPTIONS
  "--prefix=${CMAKE_INSTALL_PREFIX}"
  "--with-feast=0"
  "--with-arpack=0"
)

string(REPLACE ";" "; " SLEPC_OPTIONS_PRINT "${SLEPC_OPTIONS}")
message(STATUS "SLEPC_OPTIONS: ${SLEPC_OPTIONS_PRINT}")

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
  CONFIGURE_COMMAND   SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ./configure ${SLEPC_OPTIONS}
  BUILD_COMMAND       SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ${PALACE_MAKE_COMMAND}
  INSTALL_COMMAND     SLEPC_DIR=<SOURCE_DIR> PETSC_DIR=${CMAKE_INSTALL_PREFIX} PETSC_ARCH= ${PALACE_MAKE_COMMAND} install
  TEST_COMMAND        ""
)
