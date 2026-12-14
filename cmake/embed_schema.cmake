# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Helper script for generating embedded_schema.hpp
# Called via: cmake -DSCHEMA_FILE=<file> -DSCHEMA_HEADER=<output> -P embed_schema.cmake

if(NOT DEFINED SCHEMA_FILE OR NOT DEFINED SCHEMA_HEADER)
  message(FATAL_ERROR "SCHEMA_FILE and SCHEMA_HEADER must be defined")
endif()

get_filename_component(SCHEMA_NAME "${SCHEMA_FILE}" NAME)
string(MAKE_C_IDENTIFIER "${SCHEMA_NAME}" VAR_NAME)

# Escape for C++ raw string (just need to avoid )json" sequence)
file(READ "${SCHEMA_FILE}" FILE_CONTENT)
string(REPLACE ")json\"" ")json_\"" FILE_CONTENT "${FILE_CONTENT}")

file(WRITE "${SCHEMA_HEADER}"
"// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Auto-generated file - do not edit
// Generated from scripts/schema/${SCHEMA_NAME}
// Provides embedded JSON schema strings for runtime config validation without file dependencies.

#ifndef PALACE_EMBEDDED_SCHEMA_HPP
#define PALACE_EMBEDDED_SCHEMA_HPP

#include <string>
#include <unordered_map>

namespace palace::schema
{

inline const char* ${VAR_NAME} = R\"json(
${FILE_CONTENT})json\";

// Look up embedded schema strings by their relative path (e.g. \"config-schema.json\").
inline const std::unordered_map<std::string, const char*>& GetSchemaMap()
{
  static const std::unordered_map<std::string, const char*> schema_map = {
    {\"${SCHEMA_NAME}\", ${VAR_NAME}},
  };
  return schema_map;
}

}  // namespace palace::schema

#endif  // PALACE_EMBEDDED_SCHEMA_HPP
")

message(STATUS "Generated embedded schema header: ${SCHEMA_HEADER}")
