# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Helper functions to import and test libCEED, PETSc, and SLEPc targets using pkg-config
#

function(set_if_empty _variable _arg)
  if("${${_variable}}" STREQUAL "")
    set(${_variable} ${_arg} PARENT_SCOPE)
  endif()
endfunction()

set(_LIBCEED_DIR ${LIBCEED_DIR})
set(_PETSC_DIR ${PETSC_DIR})
set(_SLEPC_DIR ${SLEPC_DIR})
set_if_empty(_LIBCEED_DIR "$ENV{LIBCEED_DIR}")
set_if_empty(_PETSC_DIR "$ENV{PETSC_DIR}")
set_if_empty(_SLEPC_DIR "$ENV{SLEPC_DIR}")
set_if_empty(_SLEPC_DIR "${_PETSC_DIR}")
if(NOT "${_LIBCEED_DIR}" STREQUAL "")
  set(ENV{PKG_CONFIG_PATH} "${_LIBCEED_DIR}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
  set(ENV{PKG_CONFIG_PATH} "${_LIBCEED_DIR}/lib64/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()
if(NOT "${_PETSC_DIR}" STREQUAL "")
  set(ENV{PKG_CONFIG_PATH} "${_PETSC_DIR}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
  set(ENV{PKG_CONFIG_PATH} "${_PETSC_DIR}/lib64/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()
if(NOT "${_SLEPC_DIR}" STREQUAL "" AND NOT _SLEPC_DIR STREQUAL _PETSC_DIR)
  set(ENV{PKG_CONFIG_PATH} "${_SLEPC_DIR}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
  set(ENV{PKG_CONFIG_PATH} "${_SLEPC_DIR}/lib64/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()
find_package(PkgConfig REQUIRED)

# Check that the test program _source compiles and links with the libraries ARGN and, if
# _run is true, runs. Set _diagnostic to an empty string on success, or else to the reason
# of the failure.
function(check_pkgconfig_build _name _source _run _diagnostic)
  # When cross-compiling, try_run asks for the exit code in the cache variable of its result
  string(TOUPPER ${_name} _var)
  if(_run)
    try_run(${_var}_TEST_EXITCODE _compiled
      SOURCES ${_source}
      NO_CACHE
      LINK_LIBRARIES ${ARGN}
      COMPILE_OUTPUT_VARIABLE _compile_output
      RUN_OUTPUT_VARIABLE _run_output
    )
    set(_exit_code "${${_var}_TEST_EXITCODE}")
  else()
    try_compile(_compiled
      SOURCES ${_source}
      NO_CACHE
      LINK_LIBRARIES ${ARGN}
      OUTPUT_VARIABLE _compile_output
    )
    set(_exit_code 0)
  endif()
  if(NOT _compiled)
    set(${_diagnostic} "Compile output:\n${_compile_output}" PARENT_SCOPE)
  elseif(_exit_code MATCHES "^PLEASE_FILL_OUT-")
    string(CONCAT _message
           "The ${_name} test program compiled, but CMake did not run it while "
           "cross-compiling. Set CMAKE_CROSSCOMPILING_EMULATOR or provide the "
           "try_run cache results requested above.")
    set(${_diagnostic} "${_message}" PARENT_SCOPE)
  elseif(_exit_code STREQUAL "FAILED_TO_RUN")
    string(CONCAT _message
           "The ${_name} test program compiled, but CMake could not execute it.\n"
           "${_run_output}")
    set(${_diagnostic} "${_message}" PARENT_SCOPE)
  elseif(NOT _exit_code EQUAL 0)
    set(${_diagnostic} "Exited with code ${_exit_code}\n${_run_output}" PARENT_SCOPE)
  else()
    set(${_diagnostic} "" PARENT_SCOPE)
  endif()
endfunction()

# Find the first of the pkg-config modules MODULES of the package _name that exists, and
# check that the test program SOURCE builds with it and the libraries DEPS.
# With RUN, the test program must also run, except in GPU builds: these must configure on
# build hosts without a GPU or driver, which the execution host supplies. If the check
# fails, retry with the libraries of pkg-config --static. Set _target to the imported
# target, or to an empty string if no module is found or the check fails.
function(find_pkgconfig_target _target _name)
  cmake_parse_arguments(PARSE_ARGV 2 arg "RUN" "SOURCE" "MODULES;DEPS")
  if(MFEM_USE_CUDA OR MFEM_USE_HIP)
    set(arg_RUN FALSE)
  endif()
  set(${_target} "" PARENT_SCOPE)
  foreach(_module IN LISTS arg_MODULES)
    pkg_check_modules(${_name} IMPORTED_TARGET GLOBAL ${_module})
    if(${_name}_FOUND)
      break()
    endif()
  endforeach()
  if(NOT ${_name}_FOUND)
    return()
  endif()
  message(STATUS "Found ${_name}: ${${_name}_VERSION}")
  check_pkgconfig_build(${_name} ${arg_SOURCE} ${arg_RUN} _default_diagnostic
                        PkgConfig::${_name} ${arg_DEPS})
  if(_default_diagnostic STREQUAL "")
    message(STATUS "${_name} test program - Successful")
    set(${_target} PkgConfig::${_name} PARENT_SCOPE)
    return()
  endif()
  message(STATUS "${_name} test program - Failed")

  # Try with --static libraries
  set(PKG_CONFIG_ARGN ${PKG_CONFIG_ARGN} --static)
  foreach(_module IN LISTS arg_MODULES)
    pkg_check_modules(${_name}_STATIC QUIET IMPORTED_TARGET GLOBAL ${_module})
    if(${_name}_STATIC_FOUND)
      break()
    endif()
  endforeach()
  if(NOT ${_name}_STATIC_FOUND)
    message(STATUS "${_name} test program diagnostics:\n${_default_diagnostic}")
    return()
  endif()
  check_pkgconfig_build(${_name} ${arg_SOURCE} ${arg_RUN} _static_diagnostic
                        PkgConfig::${_name}_STATIC ${arg_DEPS})
  if(_static_diagnostic STREQUAL "")
    message(STATUS "${_name} test program with static linkage - Successful")
    set(${_target} PkgConfig::${_name}_STATIC PARENT_SCOPE)
    return()
  endif()
  message(STATUS "${_name} test program with static linkage - Failed")
  message(STATUS
    "${_name} test program diagnostics (default pkg-config):\n${_default_diagnostic}"
  )
  message(STATUS
    "${_name} test program diagnostics (--static pkg-config):\n${_static_diagnostic}"
  )
endfunction()
