# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Flags to work around known bugs of the compilers
#

if(__compiler_workarounds)
  return()
endif()
set(__compiler_workarounds YES)

# Set _flags to the flags which work around the known bugs of the compiler of the language
# _lang (C, CXX, or Fortran):
#
#   - GCC 15.1 and 15.2 (and the development snapshots of GCC 15 and 16 before 15.3 and
#     16.1) miscompile complex arithmetic in the SLP vectorizer, which forms the patterns of
#     the vfmaddsub instructions with the wrong operands for targets with FMA, such as
#     -march=x86-64-v3 (the default of the amd64v3 packages of Ubuntu 26.04) or
#     -march=native on recent x86 processors: https://gcc.gnu.org/PR124802. This gives wrong
#     PML operators, for example. -fno-tree-slp-vectorize disables the basic block
#     vectorizer, which forms these patterns.
function(get_compiler_workaround_flags _lang _flags)
  set(flags)
  set(version "${CMAKE_${_lang}_COMPILER_VERSION}")
  if(CMAKE_${_lang}_COMPILER_ID STREQUAL "GNU" AND
     ((version VERSION_GREATER_EQUAL 15 AND version VERSION_LESS 15.3) OR
      (version VERSION_GREATER_EQUAL 16 AND version VERSION_LESS 16.1)))
    list(APPEND flags -fno-tree-slp-vectorize)
  endif()
  set(${_flags} "${flags}" PARENT_SCOPE)
endfunction()
