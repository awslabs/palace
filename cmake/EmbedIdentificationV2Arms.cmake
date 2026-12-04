# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Embed the arm table of identification v2 (package P3, design note 2.2):
# palace/models/identificationv2_arms_r18.json, the rule lane's arms_r18.json byte for byte,
# as adjacent C++ raw string literals that add no byte, with the build's sha256 of the file.
# The product compares both with the statement's constant (identificationv2armtable.cpp).

set(IDENTIFICATION_V2_ARMS_FILE "${CMAKE_SOURCE_DIR}/models/identificationv2_arms_r18.json")
set(IDENTIFICATION_V2_ARMS_HEADER
  "${CMAKE_BINARY_DIR}/generated/embedded_identificationv2_arms.hpp")

if(NOT EXISTS "${IDENTIFICATION_V2_ARMS_FILE}")
  message(FATAL_ERROR "Identification v2 arm table not found: ${IDENTIFICATION_V2_ARMS_FILE}")
endif()

file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/generated)

# Regenerate the header during build (not configure) when the table changes
add_custom_command(
  OUTPUT ${IDENTIFICATION_V2_ARMS_HEADER}
  COMMAND ${CMAKE_COMMAND}
    -DARMS_FILE=${IDENTIFICATION_V2_ARMS_FILE}
    -DARMS_HEADER=${IDENTIFICATION_V2_ARMS_HEADER}
    -P ${CMAKE_CURRENT_LIST_DIR}/embed_identificationv2_arms.cmake
  DEPENDS ${IDENTIFICATION_V2_ARMS_FILE}
    ${CMAKE_CURRENT_LIST_DIR}/embed_identificationv2_arms.cmake
  COMMENT "Regenerating the embedded arm table of identification v2"
)
add_custom_target(embedded_identificationv2_arms DEPENDS ${IDENTIFICATION_V2_ARMS_HEADER})

# Make the library target depend on the generated header
add_dependencies(${LIB_TARGET_NAME} embedded_identificationv2_arms)
