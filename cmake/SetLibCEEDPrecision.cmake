# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# libCEED selects CeedScalar by the header include/ceed/types.h includes, and the same header
# is installed and used for runtime JIT, so it must be rewritten in the source tree.
# Usage: cmake -DLIBCEED_TYPES_H=<path> -DPALACE_PRECISION=<double|single> -P <this file>

file(READ "${LIBCEED_TYPES_H}" types_h)
if(PALACE_PRECISION STREQUAL "single")
  string(REPLACE "#include \"ceed-f64.h\"" "#include \"ceed-f32.h\"" types_h "${types_h}")
  set(expected "#include \"ceed-f32.h\"")
else()
  string(REPLACE "#include \"ceed-f32.h\"" "#include \"ceed-f64.h\"" types_h "${types_h}")
  set(expected "#include \"ceed-f64.h\"")
endif()
string(FIND "${types_h}" "${expected}" found)
if(found EQUAL -1)
  message(FATAL_ERROR "Could not set libCEED precision in ${LIBCEED_TYPES_H}")
endif()
file(WRITE "${LIBCEED_TYPES_H}" "${types_h}")
