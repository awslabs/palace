# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build MFEM
#

# Force build order
if(PALACE_BUILD_EXTERNAL_DEPS)
  set(MFEM_DEPENDENCIES hypre metis)
  if(PALACE_WITH_MUMPS)
    list(APPEND MFEM_DEPENDENCIES mumps)
  endif()
  if(PALACE_WITH_STRUMPACK)
    list(APPEND MFEM_DEPENDENCIES strumpack)
  endif()
  if(PALACE_WITH_SUPERLU)
    list(APPEND MFEM_DEPENDENCIES superlu_dist)
  endif()
  if(PALACE_WITH_SUNDIALS)
    list(APPEND MFEM_DEPENDENCIES sundials)
  endif()
  if(PALACE_WITH_GSLIB)
    list(APPEND MFEM_DEPENDENCIES gslib)
  endif()
  if(PALACE_WITH_UMPIRE)
    list(APPEND MFEM_DEPENDENCIES umpire)
  endif()
else()
  set(MFEM_DEPENDENCIES)
endif()

# Silence #pragma omp warnings when not building with OpenMP
set(MFEM_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
if(PALACE_WITH_STRUMPACK AND NOT PALACE_WITH_OPENMP)
  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag(-Wno-unknown-pragmas SUPPORTS_NOPRAGMA_WARNING)
  if(SUPPORTS_NOPRAGMA_WARNING)
    set(MFEM_CXX_FLAGS "${MFEM_CXX_FLAGS} -Wno-unknown-pragmas")
  endif()
endif()

# Silence some CUDA/HIP include file warnings
if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  set(MFEM_CUDA_FLAGS "${CMAKE_CUDA_FLAGS}")
  set(MFEM_HIP_FLAGS "${CMAKE_HIP_FLAGS}")
  if(MFEM_CXX_FLAGS MATCHES "-pedantic")
    string(REGEX REPLACE "-pedantic" "" MFEM_CXX_FLAGS ${MFEM_CXX_FLAGS})
  endif()
  if(MFEM_CUDA_FLAGS MATCHES "-pedantic")
    string(REGEX REPLACE "-pedantic" "" MFEM_CUDA_FLAGS ${MFEM_CUDA_FLAGS})
  endif()
  if(MFEM_HIP_FLAGS MATCHES "-pedantic")
    string(REGEX REPLACE "-pedantic" "" MFEM_HIP_FLAGS ${MFEM_HIP_FLAGS})
  endif()
  if(MFEM_CUDA_FLAGS MATCHES "-ccbin")
    # MFEM adds this via CMAKE_CUDA_HOST_COMPILER
    string(REGEX REPLACE "-ccbin ([^ ]+)" "" MFEM_CUDA_FLAGS ${MFEM_CUDA_FLAGS})
  endif()
endif()

# Find optional MFEM dependencies with CMake because once passed to MFEM, they are
# required
set(PALACE_MFEM_WITH_ZLIB NO)
set(PALACE_MFEM_WITH_LIBUNWIND NO)
find_package(ZLIB)
if(ZLIB_FOUND)
  message(STATUS "Building MFEM with zlib support for binary output compression")
  set(PALACE_MFEM_WITH_ZLIB YES)
endif()
if(CMAKE_BUILD_TYPE MATCHES "Debug|debug|DEBUG")
  find_path(LIBUNWIND_INCLUDE_DIR
    NAMES libunwind.h
    HINTS /usr
  )
  if(LIBUNWIND_INCLUDE_DIR)
    message(STATUS "Building MFEM with libunwind support")
    set(PALACE_MFEM_WITH_LIBUNWIND YES)
  endif()
endif()

# Replace mfem abort calls with exceptions for testing, default off
set(PALACE_MFEM_USE_EXCEPTIONS NO CACHE BOOL "MFEM throw exceptions instead of abort calls")

set(MFEM_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
list(APPEND MFEM_OPTIONS
  "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
  "-DCMAKE_CXX_FLAGS=${MFEM_CXX_FLAGS}"
  "-DMFEM_USE_MPI=YES"
  "-DMFEM_USE_OPENMP=${PALACE_WITH_OPENMP}"
  "-DMFEM_THREAD_SAFE=${PALACE_WITH_OPENMP}"
  "-DMFEM_USE_SUPERLU=${PALACE_WITH_SUPERLU}"
  "-DMFEM_USE_STRUMPACK=${PALACE_WITH_STRUMPACK}"
  "-DMFEM_USE_MUMPS=${PALACE_WITH_MUMPS}"
  "-DMFEM_USE_ZLIB=${PALACE_MFEM_WITH_ZLIB}"
  "-DMFEM_USE_LIBUNWIND=${PALACE_MFEM_WITH_LIBUNWIND}"
  "-DMFEM_USE_METIS_5=YES"
  "-DMFEM_USE_CEED=NO"
  "-DMFEM_USE_SUNDIALS=${PALACE_WITH_SUNDIALS}"
  "-DMFEM_USE_EXCEPTIONS=${PALACE_MFEM_USE_EXCEPTIONS}"
)
if(PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS)
  list(APPEND MFEM_OPTIONS
    "-DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}"
    "-DCMAKE_Fortran_FLAGS=${CMAKE_Fortran_FLAGS}"
  )
endif()

# Configure BLAS/LAPACK for dependencies
if(NOT "${BLAS_LAPACK_LIBRARIES}" STREQUAL "")
  list(APPEND MFEM_OPTIONS
    # "-DMFEM_USE_LAPACK=YES"
    "-DBLAS_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
    "-DLAPACK_LIBRARIES=${BLAS_LAPACK_LIBRARIES}"
  )
endif()

# Configure GPU support
if(PALACE_WITH_CUDA)
  list(APPEND MFEM_OPTIONS
    "-DMFEM_USE_CUDA=YES"
    "-DCMAKE_CUDA_COMPILER=${CMAKE_CUDA_COMPILER}"
    "-DCMAKE_CUDA_FLAGS=${MFEM_CUDA_FLAGS}"
    "-DMFEM_USE_CUDSS=${PALACE_WITH_CUDSS}"
  )
  if(PALACE_WITH_CUDSS AND NOT "${CUDSS_DIR}" STREQUAL "")
    list(APPEND MFEM_OPTIONS
      "-DCUDSS_DIR=${CUDSS_DIR}"
    )
  endif()
  if(PALACE_WITH_CUDSS)
    # cuDSS loads its MPI calls from a small plugin that must be compiled against the same
    # MPI as Palace. Build it from the source NVIDIA ships with cuDSS rather than using the
    # bundled Open MPI binary.
    set(PALACE_CUDSS_COMM_SRC "${CUDSS_DIR}/src/cudss_commlayer_openmpi.cu")
    if(NOT EXISTS "${PALACE_CUDSS_COMM_SRC}")
      message(FATAL_ERROR
        "Could not find ${PALACE_CUDSS_COMM_SRC}. The cuDSS tarball archives include the "
        "communication layer source under src/; the pip/conda wheels do not. Install the "
        "archive and set CUDSS_DIR to it."
      )
    endif()
    find_package(cudss CONFIG REQUIRED HINTS "${CUDSS_DIR}/lib/cmake/cudss")
    add_library(cudss_commlayer_mpi SHARED "${PALACE_CUDSS_COMM_SRC}")
    target_link_libraries(cudss_commlayer_mpi PRIVATE cudss CUDA::cudart MPI::MPI_CXX)
    set_target_properties(cudss_commlayer_mpi PROPERTIES
      CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}"
      LIBRARY_OUTPUT_DIRECTORY "${CMAKE_INSTALL_PREFIX}/lib"
      BUILD_WITH_INSTALL_RPATH ON
      INSTALL_RPATH_USE_LINK_PATH ON
    )
    set(PALACE_CUDSS_COMM_LIB
      "${CMAKE_INSTALL_PREFIX}/lib/${CMAKE_SHARED_LIBRARY_PREFIX}cudss_commlayer_mpi${CMAKE_SHARED_LIBRARY_SUFFIX}"
    )
    message(STATUS "Building cuDSS communication layer for the selected MPI: ${PALACE_CUDSS_COMM_LIB}")
    list(APPEND MFEM_DEPENDENCIES cudss_commlayer_mpi)
    list(APPEND MFEM_OPTIONS "-DMFEM_CUDSS_COMM_LIB=${PALACE_CUDSS_COMM_LIB}")
  endif()
  palace_append_cuda_architectures(MFEM_OPTIONS)
else()
  list(APPEND MFEM_OPTIONS
    "-DMFEM_USE_CUDA=NO"
    "-DMFEM_USE_CUDSS=NO"
  )
endif()
if(PALACE_WITH_HIP)
  list(APPEND MFEM_OPTIONS
    "-DMFEM_USE_HIP=YES"
    "-DROCM_PATH=${ROCM_DIR}"
    "-DCMAKE_HIP_COMPILER=${CMAKE_HIP_COMPILER}"
    "-DCMAKE_HIP_FLAGS=${MFEM_HIP_FLAGS}"
  )
  if(NOT "${CMAKE_HIP_ARCHITECTURES}" STREQUAL "")
    list(APPEND MFEM_OPTIONS
      "-DCMAKE_HIP_ARCHITECTURES=${CMAKE_HIP_ARCHITECTURES}"
      "-DHIP_ARCH=${CMAKE_HIP_ARCHITECTURES}"
    )
  endif()
else()
  list(APPEND MFEM_OPTIONS
    "-DMFEM_USE_HIP=NO"
  )
endif()
if(PALACE_WITH_UMPIRE)
  list(APPEND MFEM_OPTIONS
    "-DMFEM_USE_UMPIRE=YES"
  )
endif()

# MFEM with GSLIB is always built internally
if(PALACE_WITH_GSLIB)
  list(APPEND MFEM_OPTIONS "-DMFEM_USE_GSLIB=YES")
  if(PALACE_BUILD_EXTERNAL_DEPS)
    list(APPEND MFEM_OPTIONS "-DGSLIB_DIR=${CMAKE_INSTALL_PREFIX}")
  else()
    list(APPEND MFEM_OPTIONS "-DGSLIB_DIR=${GSLIB_DIR}")
  endif()
endif()

# Configure the rest of MFEM's dependencies
if(PALACE_BUILD_EXTERNAL_DEPS)
  list(APPEND MFEM_OPTIONS
    "-DMETIS_LIBRARIES=${METIS_LIBRARIES}"
    "-DMETIS_INCLUDE_DIRS=${CMAKE_INSTALL_PREFIX}/include"
    "-DHYPRE_DIR=${CMAKE_INSTALL_PREFIX}"
  )

  # HYPRE is built with cusparse, curand (or HIP counterparts), and these are added to
  # HYPRE_LIBRARIES by the MFEM CMake build. However, this ignores the include directories
  # (for #include <cusparse.h>, for example), which we can add this way via CMake defining
  # CUDAToolkit_INCLUDE_DIRS (and the HIP counterpart).
  if(PALACE_WITH_CUDA)
    list(APPEND MFEM_OPTIONS
      "-DHYPRE_REQUIRED_PACKAGES=CUDAToolkit"
    )
  endif()
  if(PALACE_WITH_HIP)
    list(APPEND MFEM_OPTIONS
      "-DHYPRE_REQUIRED_PACKAGES=rocsparse"
    )
  endif()

  # Need to pass gfortran (or similar) dependency to C++ linker for MFEM link line
  if(PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
      if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        set(STRUMPACK_MUMPS_GFORTRAN_LIBRARY gfortran)
      else()
        find_library(STRUMPACK_MUMPS_GFORTRAN_LIBRARY
          NAMES gfortran
          PATHS ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES}
          NO_DEFAULT_PATH
          REQUIRED
        )
      endif()
    elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
      if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Intel|IntelLLVM")
        message(FATAL_ERROR "Intel Fortran compiler detected but not compatible without \
Intel C++ compiler for MUMPS and STRUMPACK dependencies")
      endif()
      set(STRUMPACK_MUMPS_GFORTRAN_LIBRARY ifport$<SEMICOLON>ifcore)
    endif()
  endif()

  # Find cuBLAS and cuSOLVER (or ROCm counterparts)
  if(PALACE_WITH_SUPERLU OR PALACE_WITH_STRUMPACK)
    if(PALACE_WITH_CUDA)
      find_package(CUDAToolkit REQUIRED)
      get_target_property(SUPERLU_STRUMPACK_CUBLAS_LIBRARY CUDA::cublas LOCATION)
      get_target_property(SUPERLU_STRUMPACK_CUBLASLT_LIBRARY CUDA::cublasLt LOCATION)
      get_target_property(SUPERLU_STRUMPACK_CUSOLVER_LIBRARY CUDA::cusolver LOCATION)
      set(SUPERLU_STRUMPACK_CUDA_LIBRARIES
        ${SUPERLU_STRUMPACK_CUBLAS_LIBRARY}
        ${SUPERLU_STRUMPACK_CUBLASLT_LIBRARY}
        ${SUPERLU_STRUMPACK_CUSOLVER_LIBRARY}
      )
    endif()
    if(PALACE_WITH_HIP)
      find_package(hipblas REQUIRED)
      find_package(rocblas REQUIRED)
      find_package(rocsolver REQUIRED)
      get_target_property(SUPERLU_STRUMPACK_HIPBLAS_LIBRARY roc::hipblas LOCATION)
      get_target_property(SUPERLU_STRUMPACK_ROCBLAS_LIBRARY roc::rocblas LOCATION)
      get_target_property(SUPERLU_STRUMPACK_ROCSOLVER_LIBRARY roc::rocsolver LOCATION)
      set(SUPERLU_STRUMPACK_ROCM_LIBRARIES
        ${SUPERLU_STRUMPACK_ROCBLAS_LIBRARY}
        ${SUPERLU_STRUMPACK_HIPBLAS_LIBRARY}
        ${SUPERLU_STRUMPACK_ROCSOLVER_LIBRARY}
      )
    endif()
  endif()

  # Configure SuperLU_DIST
  if(PALACE_WITH_SUPERLU)
    set(SUPERLU_REQUIRED_PACKAGES "METIS" "LAPACK" "BLAS" "MPI")
    set(SUPERLU_REQUIRED_LIBRARIES)
    if(PALACE_WITH_OPENMP)
      list(APPEND SUPERLU_REQUIRED_PACKAGES "OpenMP")
    endif()
    if(PALACE_WITH_CUDA)
      list(APPEND SUPERLU_REQUIRED_PACKAGES "CUDAToolkit")
      list(APPEND SUPERLU_REQUIRED_LIBRARIES ${SUPERLU_STRUMPACK_CUDA_LIBRARIES})
    endif()
    if(PALACE_WITH_HIP)
      list(APPEND SUPERLU_REQUIRED_PACKAGES "hipblas$<SEMICOLON>rocblas")
      list(APPEND SUPERLU_REQUIRED_LIBRARIES ${SUPERLU_STRUMPACK_ROCM_LIBRARIES})
    endif()
    string(REPLACE ";" "$<SEMICOLON>" SUPERLU_REQUIRED_PACKAGES "${SUPERLU_REQUIRED_PACKAGES}")
    string(REPLACE ";" "$<SEMICOLON>" SUPERLU_REQUIRED_LIBRARIES "${SUPERLU_REQUIRED_LIBRARIES}")
    list(APPEND MFEM_OPTIONS
      "-DSuperLUDist_DIR=${CMAKE_INSTALL_PREFIX}"
      "-DSuperLUDist_REQUIRED_PACKAGES=${SUPERLU_REQUIRED_PACKAGES}"
    )
    if(NOT "${SUPERLU_REQUIRED_LIBRARIES}" STREQUAL "")
      list(APPEND MFEM_OPTIONS
        "-DSuperLUDist_REQUIRED_LIBRARIES=${SUPERLU_REQUIRED_LIBRARIES}"
      )
    endif()
  endif()

  # Configure STRUMPACK
  if(PALACE_WITH_STRUMPACK)
    set(STRUMPACK_REQUIRED_PACKAGES "METIS" "LAPACK" "BLAS" "MPI" "MPI_Fortran")
    set(STRUMPACK_REQUIRED_LIBRARIES ${SCALAPACK_LIBRARIES} ${STRUMPACK_MUMPS_GFORTRAN_LIBRARY})
    # STRUMPACK is built with the Scotch and PT-Scotch orderings
    include(GNUInstallDirs)
    if(BUILD_SHARED_LIBS)
      set(_SCOTCH_LIB_SUFFIX ${CMAKE_SHARED_LIBRARY_SUFFIX})
    else()
      set(_SCOTCH_LIB_SUFFIX ${CMAKE_STATIC_LIBRARY_SUFFIX})
    endif()
    foreach(_SCOTCH_LIB IN ITEMS ptscotch ptscotcherr scotch scotcherr)
      list(APPEND STRUMPACK_REQUIRED_LIBRARIES
        ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/lib${_SCOTCH_LIB}${_SCOTCH_LIB_SUFFIX})
    endforeach()
    if(NOT "${STRUMPACK_EXTRA_LIBRARIES}" STREQUAL "")
      list(PREPEND STRUMPACK_REQUIRED_LIBRARIES ${STRUMPACK_EXTRA_LIBRARIES})
    endif()
    if(PALACE_WITH_OPENMP)
      list(APPEND STRUMPACK_REQUIRED_PACKAGES "OpenMP")
    endif()
    if(PALACE_WITH_CUDA)
      list(APPEND STRUMPACK_REQUIRED_PACKAGES "CUDAToolkit")
      list(APPEND STRUMPACK_REQUIRED_LIBRARIES ${SUPERLU_STRUMPACK_CUDA_LIBRARIES})
    endif()
    if(PALACE_WITH_HIP)
      list(APPEND STRUMPACK_REQUIRED_PACKAGES "hipblas$<SEMICOLON>rocblas")
      list(APPEND STRUMPACK_REQUIRED_LIBRARIES ${SUPERLU_STRUMPACK_ROCM_LIBRARIES})
    endif()
    string(REPLACE ";" "$<SEMICOLON>" STRUMPACK_REQUIRED_PACKAGES "${STRUMPACK_REQUIRED_PACKAGES}")
    string(REPLACE ";" "$<SEMICOLON>" STRUMPACK_REQUIRED_LIBRARIES "${STRUMPACK_REQUIRED_LIBRARIES}")
    list(APPEND MFEM_OPTIONS
      "-DSTRUMPACK_DIR=${CMAKE_INSTALL_PREFIX}"
      "-DSTRUMPACK_REQUIRED_PACKAGES=${STRUMPACK_REQUIRED_PACKAGES}"
      "-DSTRUMPACK_REQUIRED_LIBRARIES=${STRUMPACK_REQUIRED_LIBRARIES}"
    )
  endif()

  # Configure MUMPS
  if(PALACE_WITH_MUMPS)
    set(MUMPS_REQUIRED_PACKAGES "METIS" "LAPACK" "BLAS" "MPI" "MPI_Fortran" "Threads")
    if(PALACE_WITH_OPENMP)
      list(APPEND MUMPS_REQUIRED_PACKAGES "OpenMP")
    endif()
    string(REPLACE ";" "$<SEMICOLON>" MUMPS_REQUIRED_PACKAGES "${MUMPS_REQUIRED_PACKAGES}")
    list(APPEND MFEM_OPTIONS
      "-DMUMPS_DIR=${CMAKE_INSTALL_PREFIX}"
      "-DMUMPS_REQUIRED_PACKAGES=${MUMPS_REQUIRED_PACKAGES}"
      "-DMUMPS_REQUIRED_LIBRARIES=${SCALAPACK_LIBRARIES}$<SEMICOLON>${STRUMPACK_MUMPS_GFORTRAN_LIBRARY}"
    )
  endif()

  # Configure SUNDIALS
  if(PALACE_WITH_SUNDIALS)
    set(SUNDIALS_REQUIRED_PACKAGES "LAPACK" "BLAS" "MPI")
    if(PALACE_WITH_OPENMP)
      list(APPEND SUNDIALS_REQUIRED_PACKAGES "OpenMP")
    endif()
    if(PALACE_WITH_CUDA)
      list(APPEND SUNDIALS_REQUIRED_PACKAGES "CUDAToolkit")
      list(APPEND SUNDIALS_REQUIRED_LIBRARIES ${SUPERLU_STRUMPACK_CUDA_LIBRARIES})
    endif()
    string(REPLACE ";" "$<SEMICOLON>" SUNDIALS_REQUIRED_PACKAGES "${SUNDIALS_REQUIRED_PACKAGES}")
    string(REPLACE ";" "$<SEMICOLON>" SUNDIALS_REQUIRED_LIBRARIES "${SUNDIALS_REQUIRED_LIBRARIES}")
    list(APPEND MFEM_OPTIONS
      "-DSUNDIALS_DIR=${CMAKE_INSTALL_PREFIX}"
      "-DSUNDIALS_REQUIRED_PACKAGES=${SUNDIALS_REQUIRED_PACKAGES}"
    )
    if(NOT "${SUNDIALS_REQUIRED_LIBRARIES}" STREQUAL "")
      list(APPEND MFEM_OPTIONS
        "-DSUNDIALS_REQUIRED_LIBRARIES=${SUNDIALS_REQUIRED_LIBRARIES}"
      )
    endif()
  endif()

else()
  # Help find dependencies for the internal MFEM build
  # If we trust MFEM's Find<PACKAGE>.cmake module, we can just set <PACKAGE>_DIR and, if
  # needed, <PACKAGE>_REQUIRED_PACKAGES. The extra <PACKAGE>_REQUIRED_LIBRARIES can be used
  # to add any additional dependency libraries.
  set(PALACE_MFEM_DEPS
    "METIS"
    "HYPRE"
    "SuperLUDist"
    "STRUMPACK"
    "MUMPS"
    "SUNDIALS"
  )
  foreach(DEP IN LISTS PALACE_MFEM_DEPS)
    set(${DEP}_DIR "" CACHE STRING "Path to ${DEP} build or installation directory")
    set(${DEP}_REQUIRED_PACKAGES "" CACHE STRING "List of additional required packages for ${DEP}")
    set(${DEP}_REQUIRED_LIBRARIES "" CACHE STRING "List of additional required libraries for ${DEP}")
    # set(${DEP}_LIBRARIES "" CACHE STRING "List of library files for ${DEP}")
    # set(${DEP}_INCLUDE_DIRS "" CACHE STRING "Path to ${DEP} include directories")
    if(NOT "${${DEP}_DIR}" STREQUAL "")
      string(REPLACE ";" "$<SEMICOLON>" DEP_DIR "${${DEP}_DIR}")
      list(APPEND MFEM_OPTIONS
        "-D${DEP}_DIR=${DEP_DIR}"
      )
    endif()
    if(NOT "${${DEP}_REQUIRED_PACKAGES}" STREQUAL "")
      string(REPLACE ";" "$<SEMICOLON>" DEP_REQUIRED_PACKAGES "${${DEP}_REQUIRED_PACKAGES}")
      list(APPEND MFEM_OPTIONS
        "-D${DEP}_REQUIRED_PACKAGES=${DEP_REQUIRED_PACKAGES}"
      )
    endif()
    if(NOT "${${DEP}_REQUIRED_LIBRARIES}" STREQUAL "")
      string(REPLACE ";" "$<SEMICOLON>" DEP_REQUIRED_LIBRARIES "${${DEP}_REQUIRED_LIBRARIES}")
      list(APPEND MFEM_OPTIONS
        "-D${DEP}_REQUIRED_LIBRARIES=${DEP_REQUIRED_LIBRARIES}"
      )
    endif()
    # if(NOT "${${DEP}_LIBRARIES}" STREQUAL "")
    # string(REPLACE ";" "$<SEMICOLON>" DEP_LIBRARIES "${${DEP}_LIBRARIES}")
    #   list(APPEND MFEM_OPTIONS
    #     "-D${DEP}_LIBRARIES=${DEP_LIBRARIES}"
    #   )
    # endif()
    # if(NOT "${${DEP}_INCLUDE_DIRS}" STREQUAL "")
    # string(REPLACE ";" "$<SEMICOLON>" DEP_INCLUDE_DIRS "${${DEP}_INCLUDE_DIRS}")
    #   list(APPEND MFEM_OPTIONS
    #     "-D${DEP}_INCLUDE_DIRS=${DEP_INCLUDE_DIRS}"
    #   )
    # endif()
  endforeach()
endif()

string(REPLACE ";" "; " MFEM_OPTIONS_PRINT "${MFEM_OPTIONS}")
message(STATUS "MFEM_OPTIONS: ${MFEM_OPTIONS_PRINT}")

# Download the MFEM patches used by the Spack build.
include(PatchHelpers)
set(MFEM_PATCH_DIR "${CMAKE_BINARY_DIR}/extern/mfem-patches")
set(MFEM_PATCH_FILES)

# https://github.com/mfem/mfem/pull/3847
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr3847.diff
  "https://github.com/mfem/mfem/compare/2d574015756711029556c14d096ca52c15d5b663...50ead1a9a785e3273b2a72ff59ac8ed8a496b498.diff"
  e9be1a0d4b2642ed1b72f31c36065cf0aacbe342b6594d5d943782c73a6177f4
)
# https://github.com/mfem/mfem/pull/5353
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5353.diff
  "https://raw.githubusercontent.com/awslabs/palace/b22f654ab36fe01f1f3176349c60626efed1a6a2/extern/patch/mfem/mfem_pr5353.diff"
  c35f584090f97c84c12fc80e6d5c068512911d192132e18f5aa4254f507c5e4f
)
# https://github.com/mfem/mfem/pull/5711
# DofTransformation in LinearForm::AssembleDelta (current dipoles on Nedelec spaces of
# order 2 and above on elements with triangular faces), rebased onto the PR 5353
# snapshot above, so it must be applied after it.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5711.diff
  "https://raw.githubusercontent.com/awslabs/palace/3316062b3655bed6aba8e856e066c20ac213f98c/extern/patch/mfem/mfem_pr5711.diff"
  4613a04c1cad8953b640c415ad093f4206390bc9bc49ad5d7042ec3bb8f6b470
)
# https://github.com/mfem/mfem/pull/5494
# NCMesh partition fixes; not yet in MFEM 4.10. Applied directly from the
# upstream PR range, which uses FlipIndexSign (present as of 4.10).
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5494.diff
  "https://github.com/mfem/mfem/compare/10b0b596dbc26dca384b9f25f23026b1a6403592...399d72c2b7607e25d196dc19fd70b8840eaf1cc8.diff"
  771d758ce461c7353d2b33ff6b5c9fd5404cae77a0340c1a67c3935ce606fd4c
)
# https://github.com/mfem/mfem/pull/5502
# NCMesh: fix 8-bit reference-counter overflow at high-valence vertices.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5502.diff
  "https://github.com/mfem/mfem/commit/3091ba40b238c4008b67216314bb26da6738b833.diff"
  52ccf3332f87aaf7ebc84674448226201c04343a3e298006bea5fd8be8e92533
)
# https://github.com/mfem/mfem/pull/5531
# Essential DOFs on interior boundaries of 2D nonconforming meshes refined on one side.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5531.diff
  "https://github.com/mfem/mfem/commit/641e56439e63a1774f43bc2ba904797694a047ad.diff"
  2da8792e74465c9c0767c4c21961bb5af11fa9b4cd57aa06e8ce0db6479641fe
)

# https://github.com/mfem/mfem/pull/5639
# Consistent order of the shared entities of ParSubMesh groups across ranks.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5639.diff
  "https://github.com/mfem/mfem/commit/864d476acf25135d2059d3379d208e635823f26c.diff"
  9b0063b6a6717fa951bb4af1bc7944f9896eccb69ec01d869c7e48aef9066e03
)
# https://github.com/mfem/mfem/pull/5698
# NCMesh::GetRootTransforms and NCMesh::GetElementCornerNodes, for the interior boundary
# sides of nonconforming meshes computed on their root elements.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5698.diff
  "https://github.com/mfem/mfem/commit/e38d2e051b05ba10e27eeb96dfc556ce6424c649.diff"
  eed51f3d84468daa250f1ba71f0bd6072e9c98ab96f244b62820bf0a1c32bc7f
)
# https://github.com/mfem/mfem/pull/5610
# Host hypre matrix products no longer read hypre's device-resident row cache.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5610.diff
  "https://github.com/mfem/mfem/commit/e9247694fb4e8e433df3ce24c4aaa3c5d5487c91.diff"
  917b2c01f2032ececb8f7ae3b7a23c82d2ccd3b7c8ebcdffdea80d64c10ab964
)
# https://github.com/mfem/mfem/pull/5714
# Gmsh meshes with boundary elements of a different order than the volume elements, which
# the Gmsh reader of MFEM 4.10 rejects.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5714.diff
  "https://github.com/mfem/mfem/commit/c09fb9b6c1178afaae083aa19448a9b4abc3c35f.diff"
  3c692ce61f90033c3aa9434f64fc91360859f9a7db10c72b1ae1366ccbb673b5
)
# https://github.com/mfem/mfem/pull/5717
# All processes take part in the exchange of the face neighbor orientations of
# nonconforming meshes with triangular faces.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5717.diff
  "https://github.com/mfem/mfem/commit/d7d1f7f944d81f6f30a62a59ad70bf10f6ca1810.diff"
  f4790b244052fde312590c9264f6609b81efb434f1298b23cbd6d4ea3aaa60c3
)
# https://github.com/mfem/mfem/pull/5721
# Nonconforming refinement, derefinement and rebalancing in parallel process their messages in
# the order of the source ranks, so the mesh numbering does not depend on message timing.
download_patch(MFEM_PATCH_FILES "${MFEM_PATCH_DIR}"
  mfem_pr5721.diff
  "https://github.com/mfem/mfem/commit/c79f309399361b2d6aadc207087ca6dc475513b4.diff"
  75576858e3dd903b89fb049a5757966153c65406d52456915ff6f2b19c261456
)

# Hash-indexed DSTable and STable3D: the edge and face tables of meshes with tens of millions
# of elements (FinalizeTopology, refinement marking) take a few memory accesses per lookup
# instead of a traversal of the entries of a row.
list(APPEND MFEM_PATCH_FILES "${CMAKE_SOURCE_DIR}/extern/patch/mfem/patch_mesh_tables.diff")

# A ParNCMesh holds all root elements on every process: give ghost indices only to the
# edges and faces of the ghost elements (and to their slaves and masters), so that the
# arrays over the ghost entities and DOFs of nonconforming meshes and finite element spaces
# do not grow with the number of root elements. Made against the upstream-patched sources.
list(APPEND MFEM_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/mfem/mfem_ncmesh_ghost_entities.diff")

include(ExternalProject)
# Local patches, applied after the upstream ones: store rows of the parallel conforming
# interpolation only for the referenced ghost DOFs of nonconforming meshes (the ghost DOF
# numbering covers the coarse mesh replicated on every process).
list(APPEND MFEM_PATCH_FILES "${CMAKE_SOURCE_DIR}/extern/patch/mfem/pfespace_ghost_rows.diff")
# Rows of the conforming interpolation received for the DOFs of a shared face of a
# nonconforming mesh use the inverse of the relative face orientation (rotated faces).
list(APPEND MFEM_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/mfem/pfespace_nc_face_orientation.diff")
# The encoding of an element set of a nonconforming mesh (one per neighbor message) visits the
# root elements of the set only, instead of every root element of the mesh.
list(APPEND MFEM_PATCH_FILES "${CMAKE_SOURCE_DIR}/extern/patch/mfem/pncmesh_encode_roots.diff")
# Debug device: a host access through an alias protects the device pages of the alias, so
# the next device access of the whole block must lift the protection again.
list(APPEND MFEM_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/mfem/patch_mmu_alias_protect.diff")
# The boundary elements of a parallel nonconforming mesh are numbered in the order of the
# elements of the process, not of the internal face ids (which depend on the history of the
# mesh, including the elements of other processes).
list(APPEND MFEM_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/mfem/ncmesh_boundary_order.diff")
# The root elements of a nonconforming mesh beyond the ghost layer of a process do not use
# their edges and faces (inactive root elements), and a nonconforming parallel mesh can be
# built from a conforming serial mesh without the serial NCMesh: the node and face tables of
# a process no longer hold the whole coarse mesh.
list(APPEND MFEM_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/mfem/ncmesh_inactive_roots.diff")
# The transfer of grid functions through the rebalancing of a nonconforming mesh takes the
# signs of the element DOFs and the orientations of the element faces into account (Nedelec
# and Raviart-Thomas spaces).
list(APPEND MFEM_PATCH_FILES
  "${CMAKE_SOURCE_DIR}/extern/patch/mfem/pfespace_rebalance_signs.diff")

ExternalProject_Add(mfem
  DEPENDS           ${MFEM_DEPENDENCIES}
  GIT_REPOSITORY    ${EXTERN_MFEM_URL}
  GIT_TAG           ${EXTERN_MFEM_GIT_TAG}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/mfem
  BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/mfem-build
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/mfem-cmake
  UPDATE_COMMAND    ""
  # Upstream commits can also edit MFEM's CHANGELOG, which differs from the release.
  PATCH_COMMAND
    git reset --hard &&
    git clean -fd &&
    git apply --exclude=CHANGELOG "${MFEM_PATCH_FILES}"
  CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${MFEM_OPTIONS}"
  TEST_COMMAND      ${CMAKE_MAKE_PROGRAM} ex1 ex1p
)
