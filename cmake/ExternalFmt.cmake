# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Configure fmt library
#

set(FMT_OPTIONS ${PALACE_SUPERBUILD_DEFAULT_ARGS})
list(APPEND FMT_OPTIONS
  "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
  "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
  # Build fmt at Palace's C++ standard (palace/CMakeLists.txt sets 20): fmt's header-defined
  # layouts depend on the standard ([[no_unique_address]] from C++20 on), and the linker may
  # pair libfmt's code with an inline fmt function compiled in a Palace object
  "-DCMAKE_CXX_STANDARD=20"
  "-DFMT_INSTALL=ON"
  "-DFMT_DOC=OFF"
  "-DFMT_TEST=OFF"
)

string(REPLACE ";" "; " FMT_OPTIONS_PRINT "${FMT_OPTIONS}")
message(STATUS "FMT_OPTIONS: ${FMT_OPTIONS_PRINT}")

include(ExternalProject)
ExternalProject_Add(fmt
  URL               ${EXTERN_FMT_URL}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/fmt
  BINARY_DIR        ${CMAKE_BINARY_DIR}/extern/fmt-build
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/fmt-cmake
  UPDATE_COMMAND    ""
  CONFIGURE_COMMAND ${CMAKE_COMMAND} <SOURCE_DIR> "${FMT_OPTIONS}"
  TEST_COMMAND      ""
)
