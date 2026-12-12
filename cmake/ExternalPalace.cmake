# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build Palace
#

# Force build order
set(PALACE_DEPENDENCIES mfem libCEED json json_schema_validator fmt eigen scn)
if(PALACE_WITH_PARMETIS)
  list(APPEND PALACE_DEPENDENCIES parmetis)
endif()
if(PALACE_WITH_SLEPC)
  list(APPEND PALACE_DEPENDENCIES slepc)
endif()
if(PALACE_WITH_ARPACK)
  list(APPEND PALACE_DEPENDENCIES arpack-ng)
endif()
if(TARGET enzyme)
  list(APPEND PALACE_DEPENDENCIES enzyme)
endif()

set(PALACE_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
list(APPEND PALACE_OPTIONS
  "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
  "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
  "-DPALACE_WITH_SLEPC=${PALACE_WITH_SLEPC}"
  "-DPALACE_WITH_ARPACK=${PALACE_WITH_ARPACK}"
  "-DPALACE_WITH_PARMETIS=${PALACE_WITH_PARMETIS}"
  "-DANALYZE_SOURCES_CLANG_TIDY=${ANALYZE_SOURCES_CLANG_TIDY}"
  "-DANALYZE_SOURCES_CPPCHECK=${ANALYZE_SOURCES_CPPCHECK}"
  "-DPALACE_FETCH_CATCH2=ON"
  "-DPALACE_BUILD_WITH_COVERAGE=${PALACE_BUILD_WITH_COVERAGE}"
  "-DPALACE_BUILD_WITH_SANITIZERS=${PALACE_BUILD_WITH_SANITIZERS}"
  "-DPALACE_WITH_ENZYME=${PALACE_WITH_ENZYME}"
  "-DPALACE_TESTS_NUMPROC=${PALACE_TESTS_NUMPROC}"
  "-DPALACE_REGRESSION_NUMPROC=${PALACE_REGRESSION_NUMPROC}"
  "-DPALACE_TESTS_OMP_THREADS=${PALACE_TESTS_OMP_THREADS}"
  "-DPALACE_GIT_COMMIT_ID=${PALACE_GIT_COMMIT_ID}"
  "-DPALACE_BUILD_ID=${PALACE_BUILD_ID}"
  "-DLIBCEED_DIR=${CMAKE_INSTALL_PREFIX}"
  "-DMFEM_ROOT=${CMAKE_INSTALL_PREFIX}"
)
if(PALACE_WITH_ENZYME AND NOT "${ENZYME_DIR}" STREQUAL "")
  list(APPEND PALACE_OPTIONS "-DEnzyme_DIR=${ENZYME_DIR}")
endif()
if(PALACE_WITH_CUDSS)
  # For MFEM's CMake package, which finds cuDSS
  list(APPEND PALACE_OPTIONS "-Dcudss_ROOT=${CUDSS_DIR}")
endif()
if(PALACE_WITH_ARPACK AND NOT BUILD_SHARED_LIBS)
  # The CMake package of a static ARPACK enables Fortran
  list(APPEND PALACE_OPTIONS
    "-DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}"
    "-DCMAKE_Fortran_FLAGS=${CMAKE_Fortran_FLAGS}"
  )
endif()

# Configure LAPACK dependency
if(NOT "${BLAS_LAPACK_LIBRARIES}" STREQUAL "")
  list(APPEND PALACE_OPTIONS
    "-DBLAS_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
    "-DLAPACK_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
  )
endif()

# Configure GPU support
if(PALACE_WITH_CUDA)
  list(APPEND PALACE_OPTIONS
    "-DCMAKE_CUDA_COMPILER=${CMAKE_CUDA_COMPILER}"
    "-DCMAKE_CUDA_FLAGS=${CMAKE_CUDA_FLAGS}"
  )
  palace_append_cuda_architectures(PALACE_OPTIONS)
endif()
if(PALACE_WITH_HIP)
  list(APPEND PALACE_OPTIONS
    "-DCMAKE_HIP_COMPILER=${CMAKE_HIP_COMPILER}"
    "-DCMAKE_HIP_FLAGS=${CMAKE_HIP_FLAGS}"
  )
  if(NOT "${CMAKE_HIP_ARCHITECTURES}" STREQUAL "")
    list(APPEND PALACE_OPTIONS
      "-DCMAKE_HIP_ARCHITECTURES=${CMAKE_HIP_ARCHITECTURES}"
    )
  endif()
endif()

string(REPLACE ";" "; " PALACE_OPTIONS_PRINT "${PALACE_OPTIONS}")
message(STATUS "PALACE_OPTIONS: ${PALACE_OPTIONS_PRINT}")

include(ExternalProject)
ExternalProject_Add(palace
  DEPENDS           ${PALACE_DEPENDENCIES}
  SOURCE_DIR        ${CMAKE_SOURCE_DIR}/palace
  BINARY_DIR        ${CMAKE_BINARY_DIR}/palace-build
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/palace-cmake
  BUILD_ALWAYS      TRUE
  DOWNLOAD_COMMAND  ""
  CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${PALACE_OPTIONS}"
  TEST_COMMAND      ""
)

# Add target for Palace unit tests. They require MFEM with exceptions (see
# test/unit/main.cpp): when the superbuild builds MFEM without them, fail right away instead
# of after building all the dependencies.
if(NOT PALACE_MFEM_USE_EXCEPTIONS)
  add_custom_target(palace-tests
    COMMAND ${CMAKE_COMMAND} -E echo
      "Palace unit tests require MFEM built with MFEM_USE_EXCEPTIONS:"
      "configure with -DPALACE_MFEM_USE_EXCEPTIONS=ON"
    COMMAND ${CMAKE_COMMAND} -E false
  )
else()
  ExternalProject_Add_Step(palace tests
    COMMAND           ${PALACE_MAKE_COMMAND} palace-tests
    DEPENDEES         install
    DEPENDERS         ""
    COMMENT           "Building and installing unit tests for 'palace'"
    WORKING_DIRECTORY <BINARY_DIR>
    EXCLUDE_FROM_MAIN TRUE
  )
  ExternalProject_Add_StepTargets(palace tests)
endif()
