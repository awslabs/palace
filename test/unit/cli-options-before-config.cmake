# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Runs the Palace binary on one process with options before a small configuration file:
# the configuration file is the last argument (main.cpp reads argv[argc - 1]), so each run
# must end with code 0 and write <Output>/<stem>_resolved.json named after the file. The
# second form puts a PETSc option, which main.cpp does not remove from argv, before it.
# Usage: cmake -DPALACE_EXECUTABLE=<palace-*.bin> -DMESH=<mesh file> -DWORK_DIR=<dir>
#              -P cli-options-before-config.cmake

foreach(var PALACE_EXECUTABLE MESH WORK_DIR)
  if(NOT DEFINED ${var})
    message(FATAL_ERROR "${var} is not set")
  endif()
endforeach()

file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
set(config_stem "cli-options-before-config")
file(WRITE "${WORK_DIR}/${config_stem}.json" "{
  \"Problem\": {\"Type\": \"Electrostatic\", \"Verbose\": 1, \"Output\": \"postpro\"},
  \"Model\": {\"Mesh\": \"${MESH}\"},
  \"Domains\": {\"Materials\": [{\"Attributes\": [1], \"Permittivity\": 1.0}]},
  \"Boundaries\": {\"Ground\": {\"Attributes\": [1]},
                 \"Terminal\": [{\"Index\": 1, \"Attributes\": [2]}]},
  \"Solver\": {\"Order\": 1, \"Electrostatic\": {\"Save\": 0}}
}
")

# Each form: the options, then the configuration file as the last argument.
function(run_form)
  list(JOIN ARGN " " options)
  file(REMOVE_RECURSE "${WORK_DIR}/postpro")
  execute_process(
    COMMAND "${PALACE_EXECUTABLE}" ${ARGN} "${config_stem}.json"
    WORKING_DIRECTORY "${WORK_DIR}"
    RESULT_VARIABLE rc
    OUTPUT_VARIABLE out
    ERROR_VARIABLE out)
  if(NOT rc EQUAL 0)
    message(FATAL_ERROR "'palace ${options} ${config_stem}.json' ended with ${rc}:\n${out}")
  endif()
  if(NOT EXISTS "${WORK_DIR}/postpro/${config_stem}_resolved.json")
    message(FATAL_ERROR "'palace ${options} ${config_stem}.json' wrote no "
                        "postpro/${config_stem}_resolved.json:\n${out}")
  endif()
  message(STATUS "'palace ${options} ${config_stem}.json': end code 0, "
                 "postpro/${config_stem}_resolved.json written")
endfunction()

run_form(--mesh-statistics)
run_form(--mesh-statistics -options_left 0)
