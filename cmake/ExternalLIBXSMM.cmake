# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build LIBXSMM (for libCEED)
#

# Force build order
set(LIBXSMM_DEPENDENCIES)

set(LIBXSMM_OPTIONS
  # "PREFIX=${CMAKE_INSTALL_PREFIX}"  # Don't use install step, see comment below
  "OUTDIR=${CMAKE_INSTALL_PREFIX}/lib"
  "PINCDIR=${CMAKE_INSTALL_PREFIX}/include"  # pkg-config includedir (headers installed below)
  "DIRSTATE=."
  "CC=${CMAKE_C_COMPILER}"
  "CXX=${CMAKE_CXX_COMPILER}"
  "FC="
  "FORTRAN=0"
  "BLAS=0"  # For now, no BLAS linkage (like PyFR)
  "SYM=1"   # Always build with symbols
  "VERBOSE=1"
)

# Homebrew Clang takes its macOS SDK from a per-target config file (e.g.
# arm64-apple-macosx26.cfg). LIBXSMM adds -target arm64-apple-macos, which
# matches none, so system headers are not found (seen with Homebrew LLVM 19.1.7
# and 22.1.8, CMake 4.0.3). Pass the SDK as a compiler flag so system headers
# remain available without requiring callers to export SDKROOT.
if(CMAKE_SYSTEM_NAME MATCHES "Darwin")
  set(LIBXSMM_OSX_SYSROOT "${CMAKE_OSX_SYSROOT}")
  if(NOT IS_ABSOLUTE "${LIBXSMM_OSX_SYSROOT}")
    set(LIBXSMM_OSX_SDK "${LIBXSMM_OSX_SYSROOT}")
    if(NOT LIBXSMM_OSX_SDK)
      set(LIBXSMM_OSX_SDK macosx)
    endif()
    execute_process(
      COMMAND xcrun --sdk "${LIBXSMM_OSX_SDK}" --show-sdk-path
      OUTPUT_VARIABLE LIBXSMM_OSX_SYSROOT
      OUTPUT_STRIP_TRAILING_WHITESPACE
      RESULT_VARIABLE LIBXSMM_XCRUN_RESULT
    )
    if(NOT LIBXSMM_XCRUN_RESULT EQUAL 0 OR NOT IS_ABSOLUTE "${LIBXSMM_OSX_SYSROOT}")
      message(FATAL_ERROR
        "Unable to determine the macOS SDK path for LIBXSMM using SDK "
        "'${LIBXSMM_OSX_SDK}'"
      )
    endif()
  endif()
  list(APPEND LIBXSMM_OPTIONS
    "RPM_OPT_FLAGS=-isysroot ${LIBXSMM_OSX_SYSROOT}"
  )
endif()

# macOS SDK from xcrun (https://github.com/libxsmm/libxsmm/pull/1116)
include(PatchHelpers)
set(LIBXSMM_PATCH_FILES)
download_patch(LIBXSMM_PATCH_FILES "${CMAKE_BINARY_DIR}/extern/libxsmm-patches"
  libxsmm_pr1116.diff
  "https://github.com/libxsmm/libxsmm/commit/94fc7c10209f20c043d08b53d3df9f9345c78339.diff?full_index=1"
  18cdac5e852c070dffee5edeb8480cee6549f36efef61c17f2a5aee3acbc4f54
)

# Always build LIBXSMM as a shared library
list(APPEND LIBXSMM_OPTIONS
  "STATIC=0"
)

# Configure debugging
if(CMAKE_BUILD_TYPE MATCHES "Debug|debug|DEBUG")
  list(APPEND LIBXSMM_OPTIONS
    "DBG=1"
    "TRACE=1"
  )
endif()

# Fix libxsmmext library linkage on macOS
if(CMAKE_SYSTEM_NAME MATCHES "Darwin")
  list(APPEND LIBXSMM_OPTIONS
    "LDFLAGS=-undefined dynamic_lookup"
  )
endif()

string(REPLACE ";" "; " LIBXSMM_OPTIONS_PRINT "${LIBXSMM_OPTIONS}")
message(STATUS "LIBXSMM_OPTIONS: ${LIBXSMM_OPTIONS_PRINT}")

# Don't use LIBXSMM install step, since it just copies shared libraries and doesn't modify
# the dependency locations directly (doesn't use RPATH). Just build directly into the
# installation directory instead. See https://github.com/libxsmm/libxsmm/issues/883.
# The build itself writes pkg-config and CMake config files to lib/pkgconfig and
# lib/cmake/libxsmm.
set(LIBXSMM_INSTALL_HEADERS
  libxsmm.h
  libxsmm_config.h
  libxsmm_version.h
  libxsmm_cpuid.h
  libxsmm_fsspmdm.h
  libxsmm_generator.h
  libxsmm_intrinsics_x86.h
  libxsmm_macros.h
  libxsmm_math.h
  libxsmm_malloc.h
  libxsmm_memory.h
  libxsmm_sync.h
  libxsmm_typedefs.h
)
list(TRANSFORM LIBXSMM_INSTALL_HEADERS PREPEND <SOURCE_DIR>/include/)

include(ExternalProject)
ExternalProject_Add(libxsmm
  DEPENDS           ${LIBXSMM_DEPENDENCIES}
  GIT_REPOSITORY    ${EXTERN_LIBXSMM_URL}
  GIT_TAG           ${EXTERN_LIBXSMM_GIT_TAG}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/libxsmm
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/libxsmm-cmake
  BUILD_IN_SOURCE   TRUE
  UPDATE_COMMAND    ""
  PATCH_COMMAND
    git reset --hard &&
    git clean -fd &&
    git apply "${LIBXSMM_PATCH_FILES}"
  CONFIGURE_COMMAND ""
  BUILD_COMMAND     ${PALACE_MAKE_COMMAND} ${LIBXSMM_OPTIONS}
  INSTALL_COMMAND
    ${CMAKE_COMMAND} -E echo "LIBXSMM installing interface..." &&
    ${CMAKE_COMMAND} -E make_directory ${CMAKE_INSTALL_PREFIX}/include &&
    ${CMAKE_COMMAND} -E copy ${LIBXSMM_INSTALL_HEADERS} ${CMAKE_INSTALL_PREFIX}/include &&
    ${CMAKE_COMMAND} -E rm -f
      ${CMAKE_INSTALL_PREFIX}/lib/libxsmm.env
      ${CMAKE_INSTALL_PREFIX}/lib/.make
      ${CMAKE_INSTALL_PREFIX}/lib/pkgconfig/.make
      ${CMAKE_INSTALL_PREFIX}/lib/cmake/libxsmm/.make
  TEST_COMMAND      ""
)
