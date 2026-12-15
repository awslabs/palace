# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build Umpire.
#

# Force build order
set(UMPIRE_DEPENDENCIES fmt)

set(UMPIRE_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
list(APPEND UMPIRE_OPTIONS
  "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
  "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
  "-DUMPIRE_ENABLE_C=ON"  # hypre uses the C interface
  # Use the fmt of the superbuild, otherwise Umpire installs its own copy of fmt over it
  "-Dfmt_DIR=${CMAKE_INSTALL_PREFIX}"
)

# Configure GPU support.
if(PALACE_WITH_CUDA)
  list(APPEND UMPIRE_OPTIONS
    "-DENABLE_CUDA=ON"
    "-DCMAKE_CUDA_COMPILER=${CMAKE_CUDA_COMPILER}"
    "-DCUDA_TOOLKIT_ROOT_DIR=${CUDAToolkit_LIBRARY_ROOT}"
    # The shared CUDA runtime, which Palace links, for Umpire, camp, and the "cuda" target of
    # BLT, instead of the static one
    "-DCMAKE_CUDA_RUNTIME_LIBRARY=Shared"
    "-DCUDA_USE_STATIC_CUDA_RUNTIME=OFF"
  )
  palace_append_architectures(UMPIRE_OPTIONS CUDA)
elseif(PALACE_WITH_HIP)
  list(APPEND UMPIRE_OPTIONS
    "-DENABLE_HIP=ON"
    "-DCMAKE_HIP_COMPILER=${CMAKE_HIP_COMPILER}"
  )
  palace_append_architectures(UMPIRE_OPTIONS HIP)
endif()

string(REPLACE ";" "; " UMPIRE_OPTIONS_PRINT "${UMPIRE_OPTIONS}")
message(STATUS "UMPIRE_OPTIONS: ${UMPIRE_OPTIONS_PRINT}")

include(ExternalProject)
ExternalProject_Add(umpire
  DEPENDS           ${UMPIRE_DEPENDENCIES}
  GIT_REPOSITORY    ${EXTERN_UMPIRE_URL}
  GIT_TAG           ${EXTERN_UMPIRE_GIT_TAG}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/umpire
  BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/umpire-build
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/umpire-cmake
  UPDATE_COMMAND    ""
  CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${UMPIRE_OPTIONS}"
  TEST_COMMAND      ""
)
