# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Check compiler support for various features by compiling and running a test program, and
# check for known compiler bugs
#

if(__check_compiler_feature_support)
  return()
endif()
set(__check_compiler_feature_support YES)

function(check_std_fs_support _has_std_fs_support _extra_fs_libraries)
  set(STD_FS_TEST_DIR ${CMAKE_BINARY_DIR}/CMakeFiles/try_run)
  set(STD_FS_TEST_CPP ${STD_FS_TEST_DIR}/std_fs_test.cpp)
  file(WRITE ${STD_FS_TEST_CPP}
"#include <iostream>
#if defined(__cpp_lib_filesystem) || \
    defined(__has_include) && __has_include(<filesystem>)
#include <filesystem>
namespace fs = std::filesystem;
#else
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#endif
int main()
{
  std::cout << \"Current path is \" << fs::current_path() << '\\n';
  return 0;
}
")
  try_run(
    STD_FS_TEST_EXITCODE
    STD_FS_TEST_COMPILED
    ${STD_FS_TEST_DIR}
    ${STD_FS_TEST_CPP}
    COMPILE_OUTPUT_VARIABLE STD_FS_TEST_COMPILE_OUTPUT
    RUN_OUTPUT_VARIABLE STD_FS_TEST_OUTPUT
  )
  if(STD_FS_TEST_COMPILED AND STD_FS_TEST_EXITCODE EQUAL 0)
    message(STATUS "CXX compiler supports std::filesystem")
    set(${_has_std_fs_support} TRUE PARENT_SCOPE)
    set(${_extra_fs_libraries} "" PARENT_SCOPE)
    return()
  endif()

  # Try with -lstdc++fs
  try_run(
    STD_FS_TEST_EXITCODE
    STD_FS_TEST_COMPILED
    ${STD_FS_TEST_DIR}
    ${STD_FS_TEST_CPP}
    CMAKE_FLAGS
      "-DLINK_LIBRARIES=stdc++fs"
    COMPILE_OUTPUT_VARIABLE STD_FS_TEST_COMPILE_OUTPUT
    RUN_OUTPUT_VARIABLE STD_FS_TEST_OUTPUT
  )
  if(STD_FS_TEST_COMPILED AND STD_FS_TEST_EXITCODE EQUAL 0)
    message(STATUS "CXX compiler supports std::filesystem with -lstdc++fs")
    set(${_has_std_fs_support} TRUE PARENT_SCOPE)
    set(${_extra_fs_libraries} stdc++fs PARENT_SCOPE)
  else()
    set(${_has_std_fs_support} FALSE PARENT_SCOPE)
    set(${_extra_fs_libraries} "" PARENT_SCOPE)
  endif()
endfunction()

# Warn if the compiler of the language _lang (C, CXX, or Fortran) has GCC PR 124802, which
# miscompiles complex arithmetic for x86 targets with FMA, such as -march=x86-64-v3 (the
# default of the amd64v3 packages of Ubuntu 26.04) or -march=native on recent processors:
# GCC 15.1 and 15.2, and the development snapshots of GCC 15 before 2026-04-14 and of GCC 16
# before 2026-04-07 (https://gcc.gnu.org/PR124802). -fno-tree-slp-vectorize does not avoid
# it, since the loop vectorizer is affected too; -ffp-contract=off or -fno-tree-vectorize do.
function(check_gcc_pr124802 _lang)
  set(version "${CMAKE_${_lang}_COMPILER_VERSION}")
  string(TOUPPER "${CMAKE_BUILD_TYPE}" config)
  set(flags "${CMAKE_${_lang}_FLAGS} ${CMAKE_${_lang}_FLAGS_${config}}")
  if(NOT CMAKE_${_lang}_COMPILER_ID STREQUAL "GNU" OR
     NOT CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64" OR
     NOT (version VERSION_GREATER_EQUAL 15 AND version VERSION_LESS 15.3 OR
          version VERSION_GREATER_EQUAL 16 AND version VERSION_LESS 16.1) OR
     flags MATCHES "-ffp-contract=off|-fno-tree-vectorize")
    return()
  endif()
  # The snapshots print their date after the version.
  execute_process(COMMAND ${CMAKE_${_lang}_COMPILER} --version OUTPUT_VARIABLE out
                  ERROR_QUIET)
  set(date 0)
  if(out MATCHES " ${version} ([0-9]+)")
    set(date ${CMAKE_MATCH_1})
  endif()
  if(version VERSION_EQUAL 15.2.1 AND date GREATER_EQUAL 20260414 OR
     version VERSION_GREATER_EQUAL 16 AND date GREATER_EQUAL 20260407)
    return()
  endif()
  separate_arguments(flags NATIVE_COMMAND "${flags}")
  execute_process(COMMAND ${CMAKE_${_lang}_COMPILER} ${flags} -Q --help=target
                  OUTPUT_VARIABLE out ERROR_QUIET)
  if(out MATCHES "-mfma[ \t]+\\[enabled\\]")
    message(WARNING "GCC ${version} (${CMAKE_${_lang}_COMPILER}) miscompiles complex "
      "arithmetic for targets with FMA (https://gcc.gnu.org/PR124802): use GCC 14, or GCC "
      "15.3 and later, or add -ffp-contract=off to CMAKE_${_lang}_FLAGS")
  endif()
endfunction()
