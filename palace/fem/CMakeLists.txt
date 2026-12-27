# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Add source files and subdirectories.
#

target_sources(${LIB_TARGET_NAME}
  PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/bilinearform.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/brokenspace.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/boundary_derived_field_bundle.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/boundary_physical_trace.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/coefficient.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/ceed_group_operator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/domain_point_field_evaluator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/errorindicator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/face_sampling_plan.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/facenbrexchange.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/fespace.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/fieldtransfer.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/gridfunction.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integrator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/interpolator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/lineintegrator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/lumpedelement.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/mesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/output_functionals.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/point_field_evaluator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructure.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructuremesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/substructuremodel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/curlcurl.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/curlcurlmass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/diffusion.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/diffusionmass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/divdiv.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/divdivmass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/grad.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/mass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/mixedveccurl.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/mixedvecgrad.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/pml.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/rotatedmass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/integ/vecfemass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/basis.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/ceed.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/coefficient.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/functional.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/integrator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/operator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/restriction.cpp
)

# Handle device source code
set(TARGET_SOURCES_DEVICE
  ${TARGET_SOURCES_DEVICE}
  ${CMAKE_CURRENT_SOURCE_DIR}/errorindicator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/mesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/libceed/operator.cpp
  PARENT_SCOPE
)
