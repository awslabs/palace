# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build STRUMPACK and dependencies
#

# Force build order
set(STRUMPACK_DEPENDENCIES scalapack metis scotch)
# if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
#   list(APPEND STRUMPACK_DEPENDENCIES slate)
# endif()
# if(PALACE_WITH_MAGMA)
#   list(APPEND STRUMPACK_DEPENDENCIES magma)
# endif()

# Build ZFP dependency for lossy compression
if(PALACE_WITH_STRUMPACK_ZFP)
  set(ZFP_DEPENDENCIES)

  set(ZFP_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
  list(APPEND ZFP_OPTIONS
    "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
    "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
    "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
    "-DCMAKE_C_FLAGS=${CMAKE_C_FLAGS}"
    "-DBUILD_ZFORP=OFF"
    "-DBUILD_UTILITIES=OFF"
    "-DBUILD_TESTING=OFF"
    "-DBUILD_EXAMPLES=OFF"
    "-DZFP_WITH_OPENMP=${PALACE_WITH_OPENMP}"
  )

  string(REPLACE ";" "; " ZFP_OPTIONS_PRINT "${ZFP_OPTIONS}")
  message(STATUS "ZFP_OPTIONS: ${ZFP_OPTIONS_PRINT}")

  # Fix zfp_stream_maximum_size() overflow (https://github.com/LLNL/zfp/issues/270), using
  # the patch from the Spack build (https://github.com/spack/spack-packages/pull/6879)
  include(PatchHelpers)
  set(ZFP_PATCH_FILES)
  download_patch(ZFP_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/zfp-patches"
    stream-maximum-size-overflow.patch
    "https://raw.githubusercontent.com/spack/spack-packages/94ba1d9eb8e89a4e01919a9f41b8c857b5fbe5cc/repos/spack_repo/builtin/packages/zfp/stream-maximum-size-overflow.patch"
    7ed755650fdcd79208ab165b42c902d64a916187be6dade4643814c09ba6d894
  )

  include(ExternalProject)
  ExternalProject_Add(zfp
    DEPENDS           ${ZFP_DEPENDENCIES}
    GIT_REPOSITORY    ${EXTERN_ZFP_URL}
    GIT_TAG           ${EXTERN_ZFP_GIT_TAG}
    SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/zfp
    BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/zfp-build
    INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
    PREFIX            ${CMAKE_BINARY_DIR}/extern/zfp-cmake
    UPDATE_COMMAND    ""
    PATCH_COMMAND
      git reset --hard &&
      git clean -fd &&
      git apply "${ZFP_PATCH_FILES}"
    CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${ZFP_OPTIONS}"
    TEST_COMMAND      ""
  )
  list(APPEND STRUMPACK_DEPENDENCIES zfp)

  include(GNUInstallDirs)
  if(BUILD_SHARED_LIBS)
    set(_ZFP_LIB_SUFFIX ${CMAKE_SHARED_LIBRARY_SUFFIX})
  else()
    set(_ZFP_LIB_SUFFIX ${CMAKE_STATIC_LIBRARY_SUFFIX})
  endif()
  set(_ZFP_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libzfp${_ZFP_LIB_SUFFIX})
  # list(APPEND _ZFP_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/zFORp${_ZFP_LIB_SUFFIX})
endif()

# Build ButterflyPACK dependency for HODLR/HODBF compression
if(PALACE_WITH_STRUMPACK_BUTTERFLYPACK)
  set(BUTTERFLYPACK_DEPENDENCIES scalapack)

  set(BUTTERFLYPACK_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
  list(APPEND BUTTERFLYPACK_OPTIONS
    "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
    "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
    "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
    "-DCMAKE_C_FLAGS=${CMAKE_C_FLAGS}"
    "-DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}"
    "-DCMAKE_Fortran_FLAGS=${CMAKE_Fortran_FLAGS}"
    "-Denable_doc=OFF"
    "-Denable_openmp=${PALACE_WITH_OPENMP}"
    "-DTPL_SCALAPACK_LIBRARIES=${SCALAPACK_LIBRARIES}"
  )
  # if(PALACE_WITH_STRUMPACK_ZFP)
  #   string(REPLACE ";" "$<SEMICOLON>" _ZFP_LIBRARIES "${_ZFP_LIBRARIES}")
  #   list(APPEND BUTTERFLYPACK_OPTIONS
  #     "-DTPL_ZFP_LIBRARIES=${_ZFP_LIBRARIES}"
  #     "-DTPL_ZFP_INCLUDE=${CMAKE_INSTALL_PREFIX}/include"
  #   )
  # endif()

  # Nested Fortran functions in ButterflyPACK cause a static linkage problem Clang on MacOS
  if(NOT BUILD_SHARED_LIBS AND
     (CMAKE_SYSTEM_NAME MATCHES "Darwin" AND CMAKE_C_COMPILER_ID MATCHES "Clang"))
    list(TRANSFORM BUTTERFLYPACK_OPTIONS REPLACE
      ".*BUILD_SHARED_LIBS.*" "-DBUILD_SHARED_LIBS=ON"
    )
  endif()

  # Configure BLAS/LAPACK
  if(NOT "${BLAS_LAPACK_LIBRARIES}" STREQUAL "")
    list(APPEND BUTTERFLYPACK_OPTIONS
      "-DBLAS_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
      "-DLAPACK_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
    )
  endif()

  string(REPLACE ";" "; " BUTTERFLYPACK_OPTIONS_PRINT "${BUTTERFLYPACK_OPTIONS}")
  message(STATUS "BUTTERFLYPACK_OPTIONS: ${BUTTERFLYPACK_OPTIONS_PRINT}")

  # Fix build
  set(BUTTERFLYPACK_PATCH_FILES
    "${CMAKE_SOURCE_DIR}/extern/patch/ButterflyPACK/patch_build.diff"
  )

  include(ExternalProject)
  ExternalProject_Add(butterflypack
    DEPENDS           ${BUTTERFLYPACK_DEPENDENCIES}
    GIT_REPOSITORY    ${EXTERN_BUTTERFLYPACK_URL}
    GIT_TAG           ${EXTERN_BUTTERFLYPACK_GIT_TAG}
    SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/ButterflyPACK
    BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/ButterflyPACK-build
    INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
    PREFIX            ${CMAKE_BINARY_DIR}/extern/ButterflyPACK-cmake
    UPDATE_COMMAND    ""
    PATCH_COMMAND     git apply "${BUTTERFLYPACK_PATCH_FILES}"
    CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${BUTTERFLYPACK_OPTIONS}"
    TEST_COMMAND      ""
  )
  list(APPEND STRUMPACK_DEPENDENCIES butterflypack)

  include(GNUInstallDirs)
  if(BUILD_SHARED_LIBS OR
     (CMAKE_SYSTEM_NAME MATCHES "Darwin" AND CMAKE_C_COMPILER_ID MATCHES "Clang"))
    set(_BUTTERFLYPACK_LIB_SUFFIX ${CMAKE_SHARED_LIBRARY_SUFFIX})
  else()
    set(_BUTTERFLYPACK_LIB_SUFFIX ${CMAKE_STATIC_LIBRARY_SUFFIX})
  endif()
  set(_BUTTERFLYPACK_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libdbutterflypack${_BUTTERFLYPACK_LIB_SUFFIX})
  list(APPEND _BUTTERFLYPACK_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libsbutterflypack${_BUTTERFLYPACK_LIB_SUFFIX})
  list(APPEND _BUTTERFLYPACK_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libzbutterflypack${_BUTTERFLYPACK_LIB_SUFFIX})
  list(APPEND _BUTTERFLYPACK_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libcbutterflypack${_BUTTERFLYPACK_LIB_SUFFIX})
endif()

set(STRUMPACK_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
list(APPEND STRUMPACK_OPTIONS
  "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
  "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
  "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
  "-DCMAKE_C_FLAGS=${CMAKE_C_FLAGS}"
  "-DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}"
  "-DCMAKE_Fortran_FLAGS=${CMAKE_Fortran_FLAGS}"
  "-DSTRUMPACK_USE_MPI=ON"
  "-DTPL_ENABLE_PARMETIS=OFF"
  "-DTPL_METIS_LIBRARIES=${METIS_LIBRARIES}"
  "-DTPL_METIS_INCLUDE_DIRS=${CMAKE_INSTALL_PREFIX}/include"
  "-DTPL_ENABLE_SCOTCH=ON"
  "-DTPL_ENABLE_PTSCOTCH=ON"
  "-DTPL_SCOTCH_PREFIX=${CMAKE_INSTALL_PREFIX}"
  "-DTPL_PTSCOTCH_PREFIX=${CMAKE_INSTALL_PREFIX}"
  "-DTPL_ENABLE_COMBBLAS=OFF"
  "-DTPL_ENABLE_PAPI=OFF"
  "-DTPL_SCALAPACK_LIBRARIES=${SCALAPACK_LIBRARIES}"
  "-DSTRUMPACK_PBLAS_BLOCKSIZE=128"
)
if(PALACE_WITH_STRUMPACK_BUTTERFLYPACK)
  list(APPEND STRUMPACK_OPTIONS
    "-DTPL_ENABLE_BPACK=ON"
    "-DTPL_BUTTERFLYPACK_PREFIX=${CMAKE_INSTALL_PREFIX}"
  )
else()
  list(APPEND STRUMPACK_OPTIONS
    "-DTPL_ENABLE_BPACK=OFF"
  )
endif()
if(PALACE_WITH_STRUMPACK_ZFP)
  list(APPEND STRUMPACK_OPTIONS
    "-DTPL_ENABLE_ZFP=ON"
    "-DTPL_ZFP_PREFIX=${CMAKE_INSTALL_PREFIX}"
  )
else()
  list(APPEND STRUMPACK_OPTIONS
    "-DTPL_ENABLE_ZFP=OFF"
  )
endif()

# Always disable OpenMP (seems slower in all cases, just link to threaded BLAS/LAPACK)
# if(PALACE_WITH_OPENMP)
#   list(APPEND STRUMPACK_OPTIONS
#     "-DSTRUMPACK_USE_OPENMP=ON"
#   )
# else()
  list(APPEND STRUMPACK_OPTIONS
    "-DSTRUMPACK_USE_OPENMP=OFF"
  )
# endif()

# Configure BLAS/LAPACK
if(NOT "${BLAS_LAPACK_LIBRARIES}" STREQUAL "")
  list(APPEND STRUMPACK_OPTIONS
    "-DLAPACK_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
    "-DBLAS_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
  )
endif()

# Configure GPU support (for now, disable since faster on CPU)
list(APPEND STRUMPACK_OPTIONS
  "-DTPL_ENABLE_SLATE=OFF"
  "-DSTRUMPACK_USE_CUDA=OFF"
  "-DSTRUMPACK_USE_HIP=OFF"
)
# if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
#   list(APPEND STRUMPACK_OPTIONS
#     "-DTPL_ENABLE_SLATE=ON"
#     "-DTPL_SLATE_PREFIX=${CMAKE_INSTALL_PREFIX}"
#   )
# else()
#   list(APPEND STRUMPACK_OPTIONS
#     "-DTPL_ENABLE_SLATE=OFF"
#   )
# endif()
# if(PALACE_WITH_CUDA)
#   list(APPEND STRUMPACK_OPTIONS
#     "-DSTRUMPACK_USE_CUDA=ON"
#     "-DCMAKE_CUDA_COMPILER=${CMAKE_CUDA_COMPILER}"
#     "-DCMAKE_CUDA_FLAGS=${CMAKE_CUDA_FLAGS}"
#   )
#   if(NOT "${CMAKE_CUDA_ARCHITECTURES}" STREQUAL "")
#     list(APPEND STRUMPACK_OPTIONS
#       "-DCMAKE_CUDA_ARCHITECTURES=${CMAKE_CUDA_ARCHITECTURES}"
#     )
#   endif()
# else()
#   list(APPEND STRUMPACK_OPTIONS
#     "-DSTRUMPACK_USE_CUDA=OFF"
#   )
# endif()
# if(PALACE_WITH_HIP)
#   list(APPEND STRUMPACK_OPTIONS
#     "-DSTRUMPACK_USE_HIP=ON"
#     "-DHIP_ROOT_DIR=${ROCM_DIR}"
#     "-DCMAKE_HIP_COMPILER=${CMAKE_HIP_COMPILER}"
#     "-DCMAKE_HIP_FLAGS=${CMAKE_HIP_FLAGS}"
#   )
#   if(NOT "${CMAKE_HIP_ARCHITECTURES}" STREQUAL "")
#     list(APPEND STRUMPACK_OPTIONS
#       "-DCMAKE_HIP_ARCHITECTURES=${CMAKE_HIP_ARCHITECTURES}"
#     )
#   endif()
# else()
#   list(APPEND STRUMPACK_OPTIONS
#     "-DSTRUMPACK_USE_HIP=OFF"
#   )
# endif()
# if(PALACE_WITH_MAGMA)
#   list(APPEND STRUMPACK_OPTIONS
#     "-DTPL_ENABLE_MAGMA=ON"
#     "-DTPL_MAGMA_PREFIX=${CMAKE_INSTALL_PREFIX}"
#   )
# else()
#   list(APPEND STRUMPACK_OPTIONS
#     "-DTPL_ENABLE_MAGMA=OFF"
#   )
# endif()

string(REPLACE ";" "; " STRUMPACK_OPTIONS_PRINT "${STRUMPACK_OPTIONS}")
message(STATUS "STRUMPACK_OPTIONS: ${STRUMPACK_OPTIONS_PRINT}")

# Fix build
set(STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_build.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_gpu_init.diff"
)

# Lower the communication cost of the distributed solve phase
# (https://github.com/pghysels/STRUMPACK/pull/163)
include(PatchHelpers)
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr163.diff
  "https://github.com/pghysels/STRUMPACK/commit/4b657da56db958f4e00d2396a8fbb568f5cb3c16.diff"
  4c62877148ccd76ad96dce2bb69b5ae4ac6a8b7d1b1d2ae0d42b0b52913de0b1
)
# Reset the caches of the solve phase when the separators are reordered, which happens
# again with compression when the matrix values are updated
# (https://github.com/pghysels/STRUMPACK/pull/164)
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr164.diff
  "https://github.com/pghysels/STRUMPACK/commit/f94faa48ce857905ef68f2826d05d92218a66e26.diff"
  4d561698fc2d19c31953ccd91e7df90daf89aedbf6434e016a283b9f7dff7b9a
)

# Faster solve phase for few right-hand sides: selective inversion of the well-conditioned
# distributed fronts (matrix products instead of blocked triangular solves), streaming
# kernels for the local fronts, and a configurable PBLAS block size
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_selective_inversion.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_solve_kernels.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_pblas_blocksize.diff"
)

# Parallel column ordering: PT-Scotch computes the distributed separators on a subset of
# the processes and METIS orders the subgraph of each process, instead of METIS on a single
# process for the whole matrix
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_ptscotch_ordering.diff"
)

# Per-process memory of the distributed solver: the fill-reducing permutation stored once per
# node (sequential and PT-Scotch orderings), no arrays of the global matrix dimension per process
list(APPEND STRUMPACK_PATCH_FILES "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_memory.diff")

# Balance of the solve phase: the factor memory mapping of the elimination tree also counts
# a cost per front, the processes of a subtree are split to minimize the largest work per
# process (instead of rounding the proportional share), and no subtree traversals per solve
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_solve_balance.diff"
)

# Setup of the distributed solver on thousands of processes: the orderings of the process
# subgraphs go to one process per node instead of all of them, a process is sent only the
# fronts it stores of the symbolic factorization of a subgraph and the sender does not wait
# for them, the BLACS contexts which only the compressed fronts use are created on demand,
# and the fronts of an amalgamated tree are numbered in postorder (upstream numbers a front
# without columns before a child ending at the same column: out-of-bounds writes for the
# subgraph orderings of this patch set)
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_setup_scaling.diff"
)

# A solver takes over the column ordering of another one for the same sparsity pattern
# (SparseSolverMPIDist::reorder_from): the complex-valued factorization after the real one
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_reorder_from.diff"
)

# Nested dissection along the row distribution of the matrix (ReorderingStrategy::PARTITION,
# the "Partition" column ordering): the separator tree is the recursive bisection of the
# range of processes, each process orders its own rows with METIS and factorizes them
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/patch_partition_ordering.diff"
)

include(ExternalProject)
ExternalProject_Add(strumpack
  DEPENDS           ${STRUMPACK_DEPENDENCIES}
  GIT_REPOSITORY    ${EXTERN_STRUMPACK_URL}
  GIT_TAG           ${EXTERN_STRUMPACK_GIT_TAG}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/STRUMPACK
  BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/STRUMPACK-build
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/STRUMPACK-cmake
  UPDATE_COMMAND    ""
  PATCH_COMMAND
    git reset --hard &&
    git clean -fd &&
    git apply "${STRUMPACK_PATCH_FILES}"
  CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${STRUMPACK_OPTIONS}"
  TEST_COMMAND      ""
)

# Save variables to cache
set(_STRUMPACK_EXTRA_LIBRARIES)
if(PALACE_WITH_STRUMPACK_BUTTERFLYPACK)
  list(APPEND _STRUMPACK_EXTRA_LIBRARIES ${_BUTTERFLYPACK_LIBRARIES})
endif()
if(PALACE_WITH_STRUMPACK_ZFP)
  list(APPEND _STRUMPACK_EXTRA_LIBRARIES ${_ZFP_LIBRARIES})
endif()
# if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
#   include(GNUInstallDirs)
#   if(BUILD_SHARED_LIBS)
#     set(_SLATE_LIB_SUFFIX ${CMAKE_SHARED_LIBRARY_SUFFIX})
#   else()
#     set(_SLATE_LIB_SUFFIX ${CMAKE_STATIC_LIBRARY_SUFFIX})
#   endif()
#   set(_SLATE_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libslate${_SLATE_LIB_SUFFIX})
#   list(APPEND _SLATE_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/liblapackpp${_SLATE_LIB_SUFFIX})
#   list(APPEND _SLATE_LIBRARIES ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/libblaspp${_SLATE_LIB_SUFFIX})
#   list(APPEND _STRUMPACK_EXTRA_LIBRARIES ${_SLATE_LIBRARIES})
# endif()
# if(PALACE_WITH_MAGMA)
#   set(_MAGMA_LIBRARIES ${CMAKE_INSTALL_PREFIX}/lib/libmagma_sparse${CMAKE_SHARED_LIBRARY_SUFFIX})
#   list(APPEND _MAGMA_LIBRARIES ${CMAKE_INSTALL_PREFIX}/lib/libmagma${CMAKE_SHARED_LIBRARY_SUFFIX})
#   list(APPEND _STRUMPACK_EXTRA_LIBRARIES ${_MAGMA_LIBRARIES})
# endif()
if(NOT "${_STRUMPACK_EXTRA_LIBRARIES}" STREQUAL "")
  string(REPLACE ";" "$<SEMICOLON>" _STRUMPACK_EXTRA_LIBRARIES "${_STRUMPACK_EXTRA_LIBRARIES}")
  set(STRUMPACK_EXTRA_LIBRARIES ${_STRUMPACK_EXTRA_LIBRARIES} CACHE STRING
    "List of extra library files for STRUMPACK"
  )
endif()
