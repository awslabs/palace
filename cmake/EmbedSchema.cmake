# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Embed the JSON schema of the configuration file as a C++ string literal
# This allows schema validation without runtime file dependencies

set(SCHEMA_FILE "${CMAKE_SOURCE_DIR}/../scripts/schema/config-schema.json")
set(SCHEMA_HEADER "${CMAKE_BINARY_DIR}/generated/embedded_schema.hpp")

# Regenerate the header during build (not configure) when the schema changes
add_custom_command(
  OUTPUT ${SCHEMA_HEADER}
  COMMAND ${CMAKE_COMMAND}
    -DSCHEMA_FILE=${SCHEMA_FILE}
    -DSCHEMA_HEADER=${SCHEMA_HEADER}
    -P ${CMAKE_CURRENT_LIST_DIR}/embed_schema.cmake
  DEPENDS ${SCHEMA_FILE} ${CMAKE_CURRENT_LIST_DIR}/embed_schema.cmake
  COMMENT "Regenerating embedded JSON schema"
)
add_custom_target(embedded_schemas DEPENDS ${SCHEMA_HEADER})

# Make the library target depend on the generated header
add_dependencies(${LIB_TARGET_NAME} embedded_schemas)
