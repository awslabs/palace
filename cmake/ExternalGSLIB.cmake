# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Build GSLIB
#

# Force build order
set(GSLIB_DEPENDENCIES)

set(GSLIB_OPTIONS
  "INSTALL_ROOT=${CMAKE_INSTALL_PREFIX}"
  "CC=${CMAKE_C_COMPILER}"
  "MPI=1"
)

set(GSLIB_CFLAGS "${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_${BUILD_TYPE_UPPER}}")
set(GSLIB_LDFLAGS ${CMAKE_EXE_LINKER_FLAGS})

# GSLIB will add -fPIC as necessary
if(BUILD_SHARED_LIBS)
  list(APPEND GSLIB_OPTIONS
    "STATIC=0"
    "SHARED=1"
  )
else()
  list(APPEND GSLIB_OPTIONS
    "STATIC=1"
    "SHARED=0"
  )
endif()

# User might specify the MPI compiler wrappers directly, otherwise we need to supply MPI
# as found from the CMake module
if(NOT CMAKE_C_COMPILER STREQUAL MPI_C_COMPILER)
  foreach(INCLUDE_DIR IN LISTS MPI_C_INCLUDE_DIRS)
    set(GSLIB_CFLAGS "${GSLIB_CFLAGS} -I${INCLUDE_DIR}")
  endforeach()
  # Like CMake, skip the implicit link directories in the RPATHs to the MPI libraries (the
  # linker flags have those of LIBRARY_PATH)
  foreach(LIB IN LISTS MPI_C_LIBRARIES)
    get_filename_component(LIB_DIR "${LIB}" DIRECTORY)
    set(GSLIB_LDFLAGS "${GSLIB_LDFLAGS} ${LIB}")
    if(IS_ABSOLUTE "${LIB}" AND NOT LIB_DIR IN_LIST CMAKE_C_IMPLICIT_LINK_DIRECTORIES AND
       NOT LIB_DIR IN_LIST CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES)
      set(GSLIB_LDFLAGS "${GSLIB_LDFLAGS} -Wl,-rpath,${LIB_DIR}")
    endif()
  endforeach()
endif()

list(APPEND GSLIB_OPTIONS
  "CFLAGS=${GSLIB_CFLAGS}"
  "LDFLAGS=${GSLIB_LDFLAGS}"
)

string(REPLACE ";" "; " GSLIB_OPTIONS_PRINT "${GSLIB_OPTIONS}")
message(STATUS "GSLIB_OPTIONS: ${GSLIB_OPTIONS_PRINT}")

include(ExternalProject)
ExternalProject_Add(gslib
  DEPENDS           ${GSLIB_DEPENDENCIES}
  GIT_REPOSITORY    ${EXTERN_GSLIB_URL}
  GIT_TAG           ${EXTERN_GSLIB_GIT_TAG}
  SOURCE_DIR        ${CMAKE_BINARY_DIR}/extern/gslib
  INSTALL_DIR       ${CMAKE_INSTALL_PREFIX}
  PREFIX            ${CMAKE_BINARY_DIR}/extern/gslib-cmake
  BUILD_IN_SOURCE   TRUE
  UPDATE_COMMAND    ""
  CONFIGURE_COMMAND ""
  BUILD_COMMAND     ""
  INSTALL_COMMAND   ${PALACE_MAKE_COMMAND} ${GSLIB_OPTIONS} install
  TEST_COMMAND      ""
)
