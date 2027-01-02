# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Add source files and subdirectories.
#

target_sources(${LIB_TARGET_NAME}
  PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/ceedparaviewdatacollection.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/conductivitymodel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/configfile.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/device.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/dorfler.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/edgedistance.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/enum_string.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/geodata.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/geodata_impl.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/iodata.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/iodata_concretize.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/jsonschema.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/memoryreporting.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/metaledge.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/meshio.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/ncmeshio.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/nodalfields.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/npyarray.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/omp.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/partition.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/permittivitymodel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/tablecsv.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/versions.cpp
)
