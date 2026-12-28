# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build MAGMA
#

# Force build order
set(MAGMA_DEPENDENCIES)

set(MAGMA_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
list(APPEND MAGMA_OPTIONS
  "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
  "-DCMAKE_C_FLAGS=${CMAKE_C_FLAGS}"
  "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
  "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
  "-DUSE_FORTRAN=OFF"
)

# Always build MAGMA as a shared library
list(TRANSFORM MAGMA_OPTIONS REPLACE
 ".*BUILD_SHARED_LIBS.*" "-DBUILD_SHARED_LIBS=ON"
)

# Configure LAPACK dependency
list(APPEND MAGMA_OPTIONS
  "-DLAPACK_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
)

# Configure GPU support (make generate reads the architectures from make.inc)
if(PALACE_WITH_CUDA)
  list(APPEND MAGMA_OPTIONS
    "-DMAGMA_ENABLE_CUDA=ON"
    "-DCMAKE_CUDA_COMPILER=${CMAKE_CUDA_COMPILER}"
    "-DCMAKE_CUDA_FLAGS=${CMAKE_CUDA_FLAGS}"
    "-DCMAKE_CUDA_RUNTIME_LIBRARY=Shared"  # Palace links the shared CUDA runtime
  )
  # No GPU_TARGET, which overrides CMAKE_CUDA_ARCHITECTURES and drops -real/-virtual
  palace_append_architectures(MAGMA_OPTIONS CUDA)
  palace_cuda_sm_targets(MAGMA_GPU_TARGET "${CMAKE_CUDA_ARCHITECTURES}")
  set(MAKE_GENERATE_INC "BACKEND = cuda\\nGPU_TARGET = ${MAGMA_GPU_TARGET}\\n")
endif()
if(PALACE_WITH_HIP)
  # MAGMA compiles its HIP sources as C++, and adds no --offload-arch for GPU_TARGET
  list(JOIN CMAKE_HIP_ARCHITECTURES " " MAGMA_GPU_TARGET)
  list(APPEND MAGMA_OPTIONS
    "-DMAGMA_ENABLE_HIP=ON"
    "-DCMAKE_CXX_COMPILER=${CMAKE_HIP_COMPILER}"
    "-DGPU_TARGET=${MAGMA_GPU_TARGET}"
  )
  palace_append_hip_gpu_targets(MAGMA_OPTIONS)
  set(MAKE_GENERATE_INC "BACKEND = hip\\nGPU_TARGET = ${MAGMA_GPU_TARGET}\\n")
endif()
set(MAKE_GENERATE_INC "${MAKE_GENERATE_INC}FORT = true\\n")
file(WRITE ${CMAKE_BINARY_DIR}/extern/magma-cmake/make.inc.cmake
  "file(WRITE make.inc \"${MAKE_GENERATE_INC}\")\n"
)

string(REPLACE ";" "; " MAGMA_OPTIONS_PRINT "${MAGMA_OPTIONS}")
message(STATUS "MAGMA_OPTIONS: ${MAGMA_OPTIONS_PRINT}")

# Note: MAGMA requires Python < 3.12 for patch step as of June 2024
include(ExternalProject)
ExternalProject_Add(magma
  DEPENDS           ${MAGMA_DEPENDENCIES}
  GIT_REPOSITORY    ${EXTERN_MAGMA_URL}
  GIT_TAG           ${EXTERN_MAGMA_GIT_TAG}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/magma
  BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/magma-build
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/magma-cmake
  UPDATE_COMMAND    ""
  PATCH_COMMAND
    ${CMAKE_COMMAND} -P ../magma-cmake/make.inc.cmake &&
    ${CMAKE_MAKE_PROGRAM} generate
  CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${MAGMA_OPTIONS}"
  TEST_COMMAND      ""
)
