# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Add source files and subdirectories.
#

target_sources(${LIB_TARGET_NAME}
  PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/boundarymodeoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/curlcurloperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/currentdipoleoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/domainpostoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/drivensubstructure.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/environmentmodes.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/environmentoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/farfieldboundaryoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/floquetportoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/laplaceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/lumpedportoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/materialoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/planewaveoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/modeeigensolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/modeoperatorassembly.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/pml.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/postoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/postoperatorcsv.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/portexcitations.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/regionsolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/romoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/strattonchu.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/spaceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructuringassembly.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructuringenvironment.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructuringmodel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructuringsolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfaceconductivityoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfacecurlsolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfacecurrentoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfacefluxoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfaceimpedanceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfacepostoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfacerationalimpedanceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfaceterms.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/superconductorsheetoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/timeoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/waveportoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/waveportreducedmodel.cpp
)
