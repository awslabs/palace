# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Check for known bugs of the compilers
#

if(__check_compiler_feature_support)
  return()
endif()
set(__check_compiler_feature_support YES)

# Warn if the compiler of the language _lang (C, CXX, or Fortran), with the flags of the
# build, has GCC PR 124802 (https://gcc.gnu.org/PR124802): GCC 15.1 and 15.2, and the
# development snapshots before the fix, miscompile complex arithmetic in the vectorizer with
# -ffp-contract=fast (the default) for x86 targets with FMA, such as -march=x86-64-v3 (the
# default of the amd64v3 packages of Ubuntu 26.04) or -march=native on recent processors.
# Unless cross-compiling, the check runs a test of the bug, which also sees a fix that a
# distribution backported without changing the version.
function(check_gcc_pr124802 _lang)
  set(version "${CMAKE_${_lang}_COMPILER_VERSION}")
  if(NOT CMAKE_${_lang}_COMPILER_ID STREQUAL "GNU" OR
     NOT CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64" OR
     NOT (version VERSION_GREATER_EQUAL 15 AND version VERSION_LESS 15.3 OR
          version VERSION_GREATER_EQUAL 16 AND version VERSION_LESS 16.1))
    return()
  endif()

  # The bug needs FMA, -ffp-contract=fast, and one of the vectorizers: ask the compiler what
  # the flags enable, in English (GCC translates "[enabled]")
  string(TOUPPER "${CMAKE_BUILD_TYPE}" config)
  separate_arguments(flags NATIVE_COMMAND
                     "${CMAKE_${_lang}_FLAGS} ${CMAKE_${_lang}_FLAGS_${config}}")
  execute_process(COMMAND ${CMAKE_COMMAND} -E env LC_ALL=C ${CMAKE_${_lang}_COMPILER}
                          ${flags} -Q --help=target --help=optimizers
                  OUTPUT_VARIABLE out ERROR_QUIET)
  if(NOT out MATCHES "-mfma[ \t]+\\[enabled\\]" OR
     NOT out MATCHES "-ffp-contract=[^ \t\n]*[ \t]+fast" OR
     NOT out MATCHES "-ftree-(loop|slp)-vectorize[ \t]+\\[enabled\\]")
    return()
  endif()

  # Build the test with the flags of the build type (try_run uses Debug by default)
  if(NOT CMAKE_CROSSCOMPILING OR CMAKE_CROSSCOMPILING_EMULATOR)
    set(CMAKE_TRY_COMPILE_CONFIGURATION "${CMAKE_BUILD_TYPE}")
    set(ext_C c)
    set(ext_CXX cpp)
    set(ext_Fortran f90)
    try_run(exit_code compiled
            SOURCES ${CMAKE_CURRENT_FUNCTION_LIST_DIR}/gcc_pr124802/test.${ext_${_lang}}
            NO_CACHE
            COMPILE_OUTPUT_VARIABLE compile_output
            RUN_OUTPUT_VARIABLE run_output)
    if(compiled AND exit_code EQUAL 0)
      return()
    endif()
  endif()
  message(WARNING "GCC ${version} (${CMAKE_${_lang}_COMPILER}) miscompiles complex "
    "arithmetic for targets with FMA (https://gcc.gnu.org/PR124802): use GCC 14, or GCC "
    "15.3 and later, or add -ffp-contract=off to CMAKE_${_lang}_FLAGS")
endfunction()
