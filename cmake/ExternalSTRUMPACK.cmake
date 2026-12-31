# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build STRUMPACK and dependencies
#

# Force build order
if(PALACE_WITH_PARMETIS)
  set(STRUMPACK_DEPENDENCIES scalapack parmetis scotch)
else()
  set(STRUMPACK_DEPENDENCIES scalapack metis scotch)
endif()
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
  "-DTPL_ENABLE_PARMETIS=${PALACE_WITH_PARMETIS}"
  "-DTPL_METIS_LIBRARIES=${METIS_LIBRARIES}"
  "-DTPL_METIS_INCLUDE_DIRS=${CMAKE_INSTALL_PREFIX}/include"
  "-DTPL_ENABLE_SCOTCH=ON"
  "-DTPL_ENABLE_PTSCOTCH=ON"
  "-DTPL_SCOTCH_PREFIX=${CMAKE_INSTALL_PREFIX}"
  "-DTPL_PTSCOTCH_PREFIX=${CMAKE_INSTALL_PREFIX}"
  "-DTPL_ENABLE_COMBBLAS=OFF"
  "-DTPL_ENABLE_PAPI=OFF"
  "-DTPL_SCALAPACK_LIBRARIES=${SCALAPACK_LIBRARIES}"
)
if(PALACE_WITH_PARMETIS)
  list(APPEND STRUMPACK_OPTIONS
    "-DTPL_PARMETIS_LIBRARIES=${PARMETIS_LIBRARIES}$<SEMICOLON>${METIS_LIBRARIES}"
    "-DTPL_PARMETIS_INCLUDE_DIRS=${CMAKE_INSTALL_PREFIX}/include"
  )
endif()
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

# PBLAS block size of the distributed fronts: 128 instead of the STRUMPACK default of 32
# gives faster factorizations and solves. The value set here would also replace the block
# size of 512 that STRUMPACK uses with SLATE, which is not built here. Needs the patch for
# https://github.com/pghysels/STRUMPACK/pull/169 below
list(APPEND STRUMPACK_OPTIONS
  "-DSTRUMPACK_PBLAS_BLOCKSIZE=128"
)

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
  "https://github.com/pghysels/STRUMPACK/commit/4b657da56db958f4e00d2396a8fbb568f5cb3c16.diff?full_index=1"
  b9a4d57b05a1790c6858f570d7a2c7fb82b7b4b6d6feaa39a364b0d56fefe092
)
# Reset the caches of the solve phase when the separators are reordered, which happens
# again with compression when the matrix values are updated
# (https://github.com/pghysels/STRUMPACK/pull/164)
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr164.diff
  "https://github.com/pghysels/STRUMPACK/commit/f94faa48ce857905ef68f2826d05d92218a66e26.diff?full_index=1"
  9e5d099fcb55b2a5630ad2fa2ac961bdccabffe3304282183eb911395da2aa4b
)
# Lower-latency distributed triangular solves for a few right-hand sides
# (https://github.com/pghysels/STRUMPACK/pull/165), without its test and CI changes, which
# need test infrastructure added after STRUMPACK 8.1.0. These solves handle block sizes up
# to 32, so they are not used with the block size set above. The patch is kept because the
# patch for PR 169 below changes its sources
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr165.diff
  "https://raw.githubusercontent.com/awslabs/palace/0bbc11478dd7faa1a5f89b4f52d34c1205273e1f/extern/patch/STRUMPACK/strumpack_pr165.diff"
  b5032afa23be7511413e4532c85799e2f89d7ed1a379dde23537f8aa5a116294
)
# Allow setting the PBLAS block size with CMake, and use the triangular solves of PR 165
# only for the block sizes they handle (https://github.com/pghysels/STRUMPACK/pull/169),
# without its change to a test added after STRUMPACK 8.1.0
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_pr169.diff"
)
# Lower the memory of the distributed solver, whose row to front map and column scaling
# were stored for the whole matrix on every process
# (https://github.com/pghysels/STRUMPACK/pull/171), without its test, which needs test
# infrastructure added after STRUMPACK 8.1.0
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_pr171.diff"
)
# Fix the pivoting of the distributed BLR fronts: the row interchanges of a diagonal tile
# were not applied to the tiles of L on its left, which the solve expects, so that with BLR
# compression on two or more processes the factorization of an indefinite matrix was
# inaccurate whatever the compression tolerance. These are the changes to
# src/BLR/BLRMatrix.cpp and src/BLR/BLRMatrixMPI.cpp of the STRUMPACK commits
# https://github.com/pghysels/STRUMPACK/commit/3f30760de7fdff5d7dd5cf31333ba004460db249
# and
# https://github.com/pghysels/STRUMPACK/commit/668cd1b80e741b9ebff486905024e46853164afd
# by the STRUMPACK maintainer, which came after STRUMPACK 8.1.0, without their tests, which
# need test infrastructure added after 8.1.0. To be removed with the next STRUMPACK release
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_blr_pivoting.diff"
)
# Add an option, off by default, to store the fill-reducing permutation of the distributed
# solver and its inverse once per node, in an MPI shared memory window, instead of on every
# process (https://github.com/pghysels/STRUMPACK/pull/174), without its tests, which need
# test infrastructure added after STRUMPACK 8.1.0
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_pr174.diff"
)
# Add an option, off by default, to replace the triangular factors of the fronts
# distributed over several processes by their inverses after each factorization (selective
# inversion), so that the solves use matrix products instead of distributed triangular
# solves (https://github.com/pghysels/STRUMPACK/pull/173), without its test, which needs
# test infrastructure added after STRUMPACK 8.1.0
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_pr173.diff"
)
# Gather and scatter matrices with 2^31 or more nonzeros on the root, for which the
# reordering of the distributed solver crashed in MPI_Gatherv
# (https://github.com/pghysels/STRUMPACK/pull/180)
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr180.diff
  "https://github.com/pghysels/STRUMPACK/commit/c5698897e9a0c38599b8935787a4333fc21452d5.diff?full_index=1"
  391a89c1b7b9bb8f974a8bb1cb81886f8ed64999be0f8b0e48197e7cc4f35c0a
)
# With selective inversion, keep the triangular factors of a distributed front which is
# stored compressed, with ZFP (https://github.com/pghysels/STRUMPACK/pull/176), decide the
# inversion of the two triangular factors of a front separately, each by its own condition
# number, instead of inverting a front only if both are at most the limit
# (https://github.com/pghysels/STRUMPACK/pull/177, which needs PR 176), and do not invert
# a factor U whose condition number has a lower bound above the limit, which was inverted
# and then rejected (https://github.com/pghysels/STRUMPACK/pull/178, which needs PR 177),
# without their changes to the test of PR 173
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr176.diff
  "https://raw.githubusercontent.com/awslabs/palace/cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/strumpack_pr176.diff"
  03c374e4d4563605ae26f2b4d45c444ce57c600799535c40f4752b61917e2be2
)
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr177.diff
  "https://raw.githubusercontent.com/awslabs/palace/cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/strumpack_pr177.diff"
  b752eaf788b932e5773efef12259256c4b355abfa3190b567eb1b31933401c4b
)
download_patch(STRUMPACK_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/STRUMPACK-patches"
  strumpack_pr178.diff
  "https://raw.githubusercontent.com/awslabs/palace/cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/strumpack_pr178.diff"
  1e521490c2875e6c64752da5705cc8452c2ec37456b1ee5e37f853b9dfa4a21c
)
# LAB (pts-lab2), not for a pull request: three orderings to compare in one build, and
# statistics lines. In this order, after the patches above:
# - ReorderingStrategy::METIS_TREE, a METIS nested dissection which is parallel over the
#   separator tree (needs METIS only);
# - the PT-Scotch separator ordering patch: ReorderingStrategy::PTSCOTCH computes only the
#   distributed separators with PT-Scotch and orders the leaves with METIS (needs the
#   patch before it);
# - the fronts are numbered in postorder after the amalgamation of a separator tree, which
#   the PT-Scotch ordering can reach;
# - statistics lines of the ordering and of the mapping of the elimination tree, printed
#   only with the environment variable STRUMPACK_LAB_STATS, and (pts-lab3) the switches of
#   the ordering study for the PT-Scotch separator ordering, each an environment variable
#   (see ConfigureStrumpackLabSwitches in palace/linalg/strumpack.hpp);
# and (pts-lab4), each behind environment variables which are off when unset (see
# ConfigureStrumpackLabSwitches and ConfigureStrumpackLabSwitchesSecondKey):
# - four changes of the steps between the ordering and the factorization, and their
#   statistics lines;
# - the tree-parallel METIS ordering deals the rows without off-diagonal entries evenly to
#   the leaves of the distributed tree;
# - the rows without off-diagonal entries get fronts of their own, spread over the
#   separator tree, for every tree which is built from a permutation (needs the patch
#   before it);
# - a profile of the distributed solve;
# - a limit for the work of the subtree of one process in the proportional mapping, and
#   its statistics line;
# - two changes of the solve (matrix-vector products for one right-hand side column in
#   the fronts with inverted factors; work arrays of the sequential part kept between
#   solves);
# - the profile also for solves with several right-hand side columns;
# - statistics lines of the stored zeros of the matrix and of the connected components of
#   its graph;
# and (pts-lab5), in the same way (see ConfigureStrumpackLabSwitchesSecondKey):
# - the small connected components of the matrix get separator trees of their own, hung
#   below the leaves of the separator tree of the other rows, for every tree which is
#   built from a permutation, and their statistics line;
# - three changes of the proportional mapping: a cost per front in the work of a subtree
#   with the mapping by factor size, a split of the processes of a front which minimizes
#   the larger work per process of its two subtrees, and a split which minimizes the
#   largest work of a process below a front with few processes;
# - solve kernels for the sequential dense fronts with 2 to 4 right-hand side columns
list(APPEND STRUMPACK_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_metis_tree.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_ptscotch_ordering.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_amalgamation_order.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_lab_switches.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_setup_changes.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_metis_tree_isolated_lab.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_isolated_rows_lab.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_solve_profile.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_mapping_rule.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_mapping_rule_stats.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_solve_fixes.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_solve_profile_columns.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_lab_stats_components.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_forest_lab.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_solve_balance_lab.diff"
  "${CMAKE_SOURCE_DIR}/extern/patch/STRUMPACK/strumpack_solve_kernels_lab.diff"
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
# The Scotch libraries of the Scotch and PT-Scotch column orderings
include(GNUInstallDirs)
if(BUILD_SHARED_LIBS)
  set(_SCOTCH_LIB_SUFFIX ${CMAKE_SHARED_LIBRARY_SUFFIX})
else()
  set(_SCOTCH_LIB_SUFFIX ${CMAKE_STATIC_LIBRARY_SUFFIX})
endif()
foreach(_SCOTCH_LIB IN ITEMS ptscotch scotch ptscotcherr)
  list(APPEND _STRUMPACK_EXTRA_LIBRARIES
    ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/lib${_SCOTCH_LIB}${_SCOTCH_LIB_SUFFIX}
  )
endforeach()
if(NOT "${_STRUMPACK_EXTRA_LIBRARIES}" STREQUAL "")
  string(REPLACE ";" "$<SEMICOLON>" _STRUMPACK_EXTRA_LIBRARIES "${_STRUMPACK_EXTRA_LIBRARIES}")
  set(STRUMPACK_EXTRA_LIBRARIES ${_STRUMPACK_EXTRA_LIBRARIES} CACHE STRING
    "List of extra library files for STRUMPACK"
  )
endif()
