# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Helper script for generating embedded_identificationv2_arms.hpp (identification v2,
# package P3, design note 2.2): the arm table's bytes as adjacent C++ raw string literals
# that add no byte (no newline after an opening delimiter, no replacement), and the build's
# sha256 of the same file. A file holding the closing delimiter stops the build.
# Called via: cmake -DARMS_FILE=<json> -DARMS_HEADER=<output> -P embed_identificationv2_arms.cmake

if(NOT DEFINED ARMS_FILE OR NOT DEFINED ARMS_HEADER)
  message(FATAL_ERROR "ARMS_FILE and ARMS_HEADER must be defined")
endif()

file(READ "${ARMS_FILE}" ARMS_CONTENT)
file(SHA256 "${ARMS_FILE}" ARMS_SHA256)
string(FIND "${ARMS_CONTENT}" ")p3arms\"" ARMS_DELIMITER_AT)
if(NOT ARMS_DELIMITER_AT EQUAL -1)
  message(FATAL_ERROR "identification v2: the arm table ${ARMS_FILE} holds the raw "
    "string delimiter )p3arms\" at byte ${ARMS_DELIMITER_AT}: it cannot be embedded")
endif()

# Literals of 16,384 bytes each (one literal of up to 65,536 characters is what the standard
# guarantees); adjacent literals concatenate, so the embedded text is the file's bytes.
string(LENGTH "${ARMS_CONTENT}" ARMS_BYTES)
set(ARMS_LITERALS "")
set(ARMS_AT 0)
while(ARMS_AT LESS ARMS_BYTES)
  string(SUBSTRING "${ARMS_CONTENT}" ${ARMS_AT} 16384 ARMS_PIECE)
  string(APPEND ARMS_LITERALS "    R\"p3arms(${ARMS_PIECE})p3arms\"\n")
  math(EXPR ARMS_AT "${ARMS_AT} + 16384")
endwhile()
if(ARMS_BYTES EQUAL 0)
  set(ARMS_LITERALS "    \"\"\n")
endif()

file(WRITE "${ARMS_HEADER}"
"// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Auto-generated file - do not edit
// Generated from palace/models/identificationv2_arms_r18.json (identification v2, package
// P3): the arm table's bytes unchanged, and the build's sha256 of that file.

#ifndef PALACE_EMBEDDED_IDENTIFICATION_V2_ARMS_HPP
#define PALACE_EMBEDDED_IDENTIFICATION_V2_ARMS_HPP

#include <string_view>

namespace palace::identv2::embedded
{

inline constexpr char kArmTableChars[] =
${ARMS_LITERALS};

inline constexpr std::string_view kArmTableText(kArmTableChars, sizeof(kArmTableChars) - 1);

inline constexpr std::string_view kArmTableFileSha256 = \"${ARMS_SHA256}\";

}  // namespace palace::identv2::embedded

#endif  // PALACE_EMBEDDED_IDENTIFICATION_V2_ARMS_HPP
")
