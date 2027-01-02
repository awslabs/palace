# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# CMake configuration for Palace unit tests
#

# Add Catch2
if(PALACE_BUILD_EXTERNAL_DEPS)
  Include(FetchContent)
  FetchContent_Declare(Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG        v3.16.0
  )
  FetchContent_MakeAvailable(Catch2)
else()
  find_package(Catch2 3 QUIET)
  if(NOT Catch2_FOUND)
    message(WARNING "Catch2 not found, unit-tests target will not be available")
    return()
  endif()
endif()

# Add executable target
add_executable(unit-tests
  ${CMAKE_CURRENT_SOURCE_DIR}/fixtures.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/surfaceresponse-fixtures.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-2d-submesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-axisymmetric.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-aaa.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-amg.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-ams.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-basesolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cgsolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-boundarymodeoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-brokenspace.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-coefficient.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-interfacecoefficientgolden.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-collectiveenvironment.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-communication.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-complexdirectsolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-conductivitymodel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-config.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-correctedcapacitance.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-correctedsolve.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-correcteddrivenpath.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-regiontarget.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-selfconsistentdriven.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-coveragepolicy.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-constants.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cornerbasisrefinement.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cornerarmtrim.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cornercontainment.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-consistentmortar.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cornerfamily.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-conductorconsistency.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-conductorconsistency-r0a.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-curlcurloperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-densematrix.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-device.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-domainboundary.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-domainboundary-blocked.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-excludedpatchportions-index.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-geometryfallback.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-preflightonly.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-substratepermittivity.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-lawcausedmissing.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-divfree.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-domainpostoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-domainsubmesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-driver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-eigensolver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-eigenmode.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-eigenmodedriver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-electrostaticblocksolve.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-energybalance.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-errorestimator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-floquetphase.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-floquetport.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-frequencydependentpostpro.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-geodata.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-gmg.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-helpers.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2application.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2chains.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2edges.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2field.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2filter.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2guard.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2kernels.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2cells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2fold.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2members.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2polyline.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2read.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2reading.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2statementstage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2windows.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2foldinputs.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2statementio.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/identificationv2statementio.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwell.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2mesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2placement.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2conductors.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2kept.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2items.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2claims.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2sections.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2stationlist.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2devicestage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2sha256.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2wallside.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ports.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2armtable.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2provider.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2providercontext.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2providerlayers.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2problems.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2library.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2lookup.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2lookupscan.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2handover.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2keys.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2stationsmp.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2preflight.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2wiring.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2split.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2splitstage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2stations.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2walk.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellscut.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellssubdivision.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellsboxes.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellsmesh.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2expansions.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2cellread.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2serving.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2servingenergies.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwelllines.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellserving.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2segmentflood.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellfeet.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellsections.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwelltotals.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellsolve.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2servingcells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2electrostaticserving.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2resolution.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2wallscensus.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2placespieces.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2resolutionmaxwell.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellrun.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2contactruns.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2elementimage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2wiringstations.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2splitfar.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2spread.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2find3dspread.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2servingplacing.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2servingplacingpass.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2spreadpack.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2edgesplits.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2foldspread.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2providerspread.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2servingsolve.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2handoverindex.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2spreadcall.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2fix3d.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2fix3dstage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2fix3drun.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2fix3dmaxwell.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2devicespread.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2keptlayers.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2matchingparts.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-initialguess.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-interfaceownership.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-interfaceregion.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-iterative.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-libceed.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-libraryqualification.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-lineintegrator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-loaderconductors.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-lowrank.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-lumpedportintegration.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-magneticresponse.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-materialoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-maxwellhangingedge.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-maxwellinplanelines.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-maxwelllinecoverage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-memoryreporting.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-meshio.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-metadatafile.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-mixedelementfaces.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-driven.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-driven-analytic.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-electrostatic.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-electrostatic-analytic.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-magnetostatic.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-nleps.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-nondimensionalize.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-orthog.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-outputdir.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-partition.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-permittivitymodel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-planewaveoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-pml.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-pml-extrude.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-postoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-postoperatorcsv.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-pointlocatorblocked.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-prescribedpotentialsheet.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-rap.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-responsearchive.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-responsegeometry-residency.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-responsesetupcache.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-romoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-schema.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-sheetenergy.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-sheetflux.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-signaturekeytext.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-sensitivity.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-shapederivative.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-smoother.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-solver.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-spaceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-strattonchu.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-strumpack.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-strumpackcholesky.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfacecharge.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfacefunctional.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-postoperator-boundary-viz.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-superconductorsheetoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceimpedanceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceparticipation.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponsecoverage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponseemptyrank.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponsefilmrule.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponselibrarycheck.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponselocator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponseresolution.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponseidentification.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponse-rootgather.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponseoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceresponsesegmentindex.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfacerationalimpedanceoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-surfaceterms.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-tablecsv.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-tablecsv-append.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-tablecsv-keys.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-timeaverage.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-translationalmortarstrip.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-timeoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-vector.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-waveportimpedance.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-waveportoperator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/regression_helpers.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/regression/cases.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cutcellrule.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-tracetrianglesearch.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-interfacegram.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-responsetables.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-tracepotentialfile.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistancetrim.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistanceweight.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-cutcellrulework.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellintegrand.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-npyarraystreambytes.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-eigensolverstaged.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-rootonlyedgesegments.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistancepart.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistancepartsrun.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgeexclusionrootperimeter.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistanceshare.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistancestopeveryrank.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2tablerows.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-tablecsv-cells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2edgesorder.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2curvaturepieces.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-perimeterpointweld.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-edgedistancewithin.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/identificationv2-listener.cpp
)

if(PALACE_WITH_ENZYME)
  # Enzyme-differentiated sources are compiled into their own object library so the Enzyme
  # Clang plugin (ClangEnzymeFlags) applies only here, not to the rest of unit-tests.
  add_library(enzyme-unit-tests OBJECT
    ${CMAKE_CURRENT_SOURCE_DIR}/test-enzyme.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-driven-enzyme.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/test-mms-electrostatic-enzyme.cpp
  )
  target_link_libraries(enzyme-unit-tests
    PRIVATE Catch2::Catch2
            ${LIB_TARGET_NAME}
            ClangEnzymeFlags
  )

  # ASan only, not the shared sanitizer_flags: its UBSan (-fsanitize=undefined) injects
  # runtime-handler calls that Enzyme's autodiff pass cannot differentiate, breaking the
  # compile. ASan is compatible; its runtime comes from unit-tests' sanitizer_flags.
  if(PALACE_BUILD_WITH_SANITIZERS)
    target_compile_options(enzyme-unit-tests PRIVATE -fsanitize=address -fno-omit-frame-pointer)
  endif()

  target_sources(unit-tests PRIVATE $<TARGET_OBJECTS:enzyme-unit-tests>)
endif()

# Set output name for installed binary
set_target_properties(unit-tests PROPERTIES OUTPUT_NAME palace-unit-tests)

# Let regression/*.cpp find regression_helpers.hpp via a bare include.
target_include_directories(unit-tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
# Below we link using WHOLE_ARCHIVE with coverage, otherwise LLVM won't report coverage of
# all palace files. The actual linker commands to do this by hand is delicate. (see
# https://cmake.org/cmake/help/latest/variable/CMAKE_LANG_LINK_LIBRARY_USING_FEATURE.html#loading-a-whole-static-library)
target_link_libraries(unit-tests
  PRIVATE Catch2::Catch2
          $<$<BOOL:${PALACE_BUILD_WITH_COVERAGE}>:coverage_flags>
          $<$<BOOL:${PALACE_BUILD_WITH_SANITIZERS}>:sanitizer_flags>
          $<IF:$<BOOL:${PALACE_BUILD_WITH_COVERAGE}>,$<LINK_LIBRARY:WHOLE_ARCHIVE,${LIB_TARGET_NAME}>,${LIB_TARGET_NAME}>
          )

# ARPACK and ScaLAPACK both define zzdotc_, with different interfaces. The tests which use
# STRUMPACK or MUMPS directly make it, and with it ScaLAPACK, a direct dependency of this
# executable, while the linker drops libarpack, which the executable does not call. PARPACK
# then finds the routine of ScaLAPACK first and crashes when it extracts eigenvectors. Keep
# every linked library a direct dependency, so that libarpack stays ahead of them as on the
# link line. Not needed on macOS, where a symbol is bound to the library it was linked from.
if(PALACE_WITH_ARPACK AND NOT APPLE)
  target_link_options(unit-tests PRIVATE "LINKER:--no-as-needed")
endif()

# The PostOperator boundary-viz regression decodes MFEM's compressed binary VTU output
# when MFEM is built with zlib support.
find_package(ZLIB QUIET)
if(ZLIB_FOUND)
  target_link_libraries(unit-tests PRIVATE ZLIB::ZLIB)
endif()

# Handle device source code
set(TARGET_SOURCES_DEVICE
  ${CMAKE_SOURCE_DIR}/fem/libceed/operator.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-orthog.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/test-vector.cpp
)
if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  if(PALACE_WITH_CUDA)
    set(LANGUAGE_PROPERTY CUDA)
  elseif(PALACE_WITH_HIP)
    set(LANGUAGE_PROPERTY HIP)
  endif()
  set(COMPILE_OPTIONS_PROPERTY "-Wno-pedantic")
  if(PALACE_WITH_OPENMP)
    set(COMPILE_OPTIONS_PROPERTY "${COMPILE_OPTIONS_PROPERTY} ${OpenMP_CXX_FLAGS}")
  endif()
  set_property(
    SOURCE ${TARGET_SOURCES_DEVICE}
    PROPERTY LANGUAGE ${LANGUAGE_PROPERTY}
  )
  set_property(
    SOURCE ${TARGET_SOURCES_DEVICE}
    APPEND PROPERTY COMPILE_OPTIONS "${COMPILE_OPTIONS_PROPERTY}"
  )
endif()

# Resolve linker error with CUDA and static linkage
if(PALACE_WITH_CUDA)
  set_target_properties(unit-tests PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS ON)
endif()

# Add JIT source file path definition for libCEED
set_property(
  SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp
  APPEND PROPERTY COMPILE_DEFINITIONS "PALACE_LIBCEED_JIT_SOURCE_DIR=\"${CMAKE_INSTALL_PREFIX}/include/palace/\""
)

# Identification v2's application core (palace/CMakeLists.txt, IDENTIFICATION_V2_ARRAY_SOURCES)
# and its test are compiled with contraction off alike: the test's exact identities compare
# the core's sums with its own.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
  set_property(
    SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2application.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2field.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwell.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2walk.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2stations.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercells.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellscut.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellssubdivision.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2ownercellsboxes.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2expansions.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2cellread.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwelllines.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellserving.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellfeet.cpp
           ${CMAKE_CURRENT_SOURCE_DIR}/test-identificationv2maxwellsections.cpp
    APPEND PROPERTY COMPILE_OPTIONS "-ffp-contract=off"
  )
endif()

# Add path for test data files.
target_compile_definitions(
  unit-tests
  PRIVATE "PALACE_TEST_DATA_DIR=\"${CMAKE_INSTALL_PREFIX}/share/palace/test/data\""
  PRIVATE $<TARGET_PROPERTY:${LIB_TARGET_NAME},COMPILE_DEFINITIONS>
          $<$<AND:$<BOOL:${PALACE_BUILD_WITH_COVERAGE}>,$<OR:$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>,$<CXX_COMPILER_ID:IntelLLVM>>>:PALACE_WITH_COVERAGE="LLVM">
          $<$<AND:$<BOOL:${PALACE_BUILD_WITH_COVERAGE}>,$<CXX_COMPILER_ID:GNU>>:PALACE_WITH_COVERAGE="GCC">
)

# The bridge for the suite (identification v2, design note 9.2): a developer test
# executable built with the unit tests and never installed.
add_executable(palace-idv2-bridge
  ${CMAKE_CURRENT_SOURCE_DIR}/../identificationv2/statement/bridge.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/../identificationv2/statement/bridgeownercells.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/identificationv2statementio.cpp
)
target_include_directories(palace-idv2-bridge PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(palace-idv2-bridge
  PRIVATE $<$<BOOL:${PALACE_BUILD_WITH_SANITIZERS}>:sanitizer_flags>
          ${LIB_TARGET_NAME}
)
add_dependencies(unit-tests palace-idv2-bridge)

# Status messages for test target
message(STATUS "Configured unit-tests target for unit tests using Catch2")

# Install Catch2 libraries
if(PALACE_BUILD_EXTERNAL_DEPS)
  install(
    TARGETS Catch2
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
  )
endif()

# Install unit-tests executable to bin directory
install(
  TARGETS unit-tests
  RUNTIME DESTINATION bin
)

# Install test data files to share directory. Some source-tree regression fixtures are
# symlinks to shared example inputs; dereference them so installed test data is
# self-contained.
set(PALACE_TEST_DATA_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../data")
install(CODE
  "file(COPY \"${PALACE_TEST_DATA_SOURCE_DIR}\" DESTINATION \"\${CMAKE_INSTALL_PREFIX}/share/palace/test\" FOLLOW_SYMLINK_CHAIN)"
)

# Install jsons from the all the examples (used in some tests)
install(
  DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../../examples/
  DESTINATION share/palace/test/data/examples
  FILES_MATCHING
    PATTERN "*.json"
    PATTERN "*/postpro/*" EXCLUDE     # Skip palace.json files
)

# Enable CTest for coverage support
include(CTest)

# Discover and register tests with CTest using Catch2's built-in function
include(Catch)

# Common coverage environment variable setup
set(SHOULD_SET_LLVM_PROFILE_FILE "$<AND:$<BOOL:${PALACE_BUILD_WITH_COVERAGE}>,$<OR:$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>,$<CXX_COMPILER_ID:IntelLLVM>>>")

# Test parallelism is a build-time contract so CTest accounts for every CPU a
# test process occupies: <ranks> MPI ranks x PALACE_TESTS_OMP_THREADS OpenMP
# threads = the PROCESSORS slots each case reserves. The OpenMP count is pinned
# via each test's ENVIRONMENT below (rather than read from a runtime
# OMP_NUM_THREADS) so the slot accounting cannot drift. Unit and regression
# cases keep separate rank counts: unit [Parallel] cases just exercise the
# parallel code paths (2 ranks is plenty and keeps the sweep fast), while
# regression solves need more ranks for speed and to keep tail eigenvalues on
# the reference (too few ranks shifts them past tolerance for some solvers).
set(PALACE_TESTS_NUMPROC 2 CACHE STRING
    "MPI ranks per [Parallel] unit-test case.")
set(PALACE_REGRESSION_NUMPROC 2 CACHE STRING
    "MPI ranks per [Regression]/[Long] case.")
set(PALACE_TESTS_OMP_THREADS 1 CACHE STRING
    "OpenMP threads per test process.")
math(EXPR PALACE_TESTS_PROCESSORS "${PALACE_TESTS_NUMPROC} * ${PALACE_TESTS_OMP_THREADS}")
math(EXPR PALACE_REGRESSION_PROCESSORS "${PALACE_REGRESSION_NUMPROC} * ${PALACE_TESTS_OMP_THREADS}")
set(PALACE_TESTS_OMP_ENV "OMP_NUM_THREADS=${PALACE_TESTS_OMP_THREADS}")

# Install-only test runners (e.g. Spack jobs that install from a buildcache)
# have no build tree, so the CTestTestfiles `catch_discover_tests` writes below
# are unavailable. Install a relocatable, fully generic CTestTestfile next to
# the test data so those jobs can run
# `ctest --test-dir <prefix>/share/palace/test`. It is parameterized entirely
# at run time (binary on PATH, cases discovered from the binary, ranks/threads/
# solver/device from the environment), so it needs no regeneration or baked
# values -- see regression/installed_ctest.cmake.
install(
  FILES ${CMAKE_CURRENT_SOURCE_DIR}/regression/installed_ctest.cmake
  DESTINATION share/palace/test
  RENAME CTestTestfile.cmake
)

# Serial tests
catch_discover_tests(unit-tests
  TEST_PREFIX "serial-"
  # Exclude [Regression] (slow, own registration) and [Long] (run only via the
  # long-* registration), keeping the default sweep fast. [Long] is an
  # orthogonal modifier: it applies to unit tests too, not just regression.
  TEST_SPEC "[Serial]~[Regression]~[Long]"
  EXTRA_ARGS --skip-benchmarks
  PROPERTIES
    PROCESSORS ${PALACE_TESTS_OMP_THREADS}
    SKIP_RETURN_CODE 4
    # Pin OpenMP threads; set LLVM_PROFILE_FILE for parallel coverage runs.
    ENVIRONMENT "${PALACE_TESTS_OMP_ENV};$<${SHOULD_SET_LLVM_PROFILE_FILE}:LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/serial/coverage-%p.profraw>"
)

# MPI tests  
catch_discover_tests(unit-tests
  TEST_PREFIX "mpi-"
  TEST_SPEC "[Parallel]~[Regression]~[Long]"
  TEST_EXECUTOR ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${PALACE_TESTS_NUMPROC} ${MPIEXEC_PREFLAGS}
  EXTRA_ARGS ${MPIEXEC_POSTFLAGS} --skip-benchmarks
  PROPERTIES
    PROCESSORS ${PALACE_TESTS_PROCESSORS}
    SKIP_RETURN_CODE 4
    ENVIRONMENT "${PALACE_TESTS_OMP_ENV};$<${SHOULD_SET_LLVM_PROFILE_FILE}:LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/mpi/coverage-%p.profraw>"
)

# Fail-fast check (decision 346 (b)): one rank exits mid-run and the job must abort (the
# abort line of Mpi's destructor) instead of hanging in MPI_Finalize; a hang fails on the
# timeout. The case skips itself unless PALACE_TEST_ABNORMAL_EXIT=1, so its mpi-* entry
# above (the discovered [Parallel] case) is a skip and only this entry exercises the abort.
add_test(NAME failfast-AbnormalExitAbortsAllRanks
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${PALACE_TESTS_NUMPROC} ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:unit-tests> ${MPIEXEC_POSTFLAGS} AbnormalExitAbortsAllRanks
)
set_tests_properties(failfast-AbnormalExitAbortsAllRanks PROPERTIES
  ENVIRONMENT "${PALACE_TESTS_OMP_ENV};PALACE_TEST_ABNORMAL_EXIT=1"
  PASS_REGULAR_EXPRESSION "Abnormal exit on MPI rank [0-9]+ before the end of the program: aborting all ranks"
  TIMEOUT 120
  PROCESSORS ${PALACE_TESTS_PROCESSORS}
)

# The spread's messages (identification v2): an MPI error returned in a block's messages
# must abort the job with its line, not leave the root and a rank out of step.
add_test(NAME failfast-SpreadMpiErrorAbortsAllRanks
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${PALACE_TESTS_NUMPROC} ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:unit-tests> ${MPIEXEC_POSTFLAGS}
          "IdentificationV2 spread: an MPI error in a block's messages ends the job"
)
set_tests_properties(failfast-SpreadMpiErrorAbortsAllRanks PROPERTIES
  ENVIRONMENT "${PALACE_TESTS_OMP_ENV};PALACE_TEST_SPREAD_MPI_ERROR=1"
  PASS_REGULAR_EXPRESSION "identification v2 spread: an MPI error in a block's head received"
  TIMEOUT 120
  PROCESSORS ${PALACE_TESTS_PROCESSORS}
)

# The route hand-over (identification v2): a read of its whole on a rank that holds its index
# must end the job with its line, the reader named, at 2 and at 4 ranks.
foreach(np 2 4)
  add_test(NAME failfast-HandOverWholeOffRootAbortsAllRanks-np${np}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:unit-tests> ${MPIEXEC_POSTFLAGS}
            "IdentificationV2 route hand-over: a read of the whole off the root ends the job"
  )
  set_tests_properties(failfast-HandOverWholeOffRootAbortsAllRanks-np${np} PROPERTIES
    ENVIRONMENT "${PALACE_TESTS_OMP_ENV};PALACE_TEST_HANDOVER_WHOLE_OFF_ROOT=1"
    PASS_REGULAR_EXPRESSION "IDENTIFICATION v2 STOP: the hand-over's whole .* read by .* on rank [1-9][0-9]*, which holds its index only: aborting all ranks"
    TIMEOUT 120
    PROCESSORS ${np}
  )
endforeach()

# A read of an unset route hand-over (made by default, moved from) must end the job with its
# line, the reader named: a default one on 1 rank, a moved-from one on 1 rank (the whole moved
# from: no other rank prints the line for it) and on 2.
foreach(form_np default-1 moved-1 moved-2)
  string(REPLACE "-" ";" form_np_list ${form_np})
  list(GET form_np_list 0 form)
  list(GET form_np_list 1 np)
  add_test(NAME failfast-HandOverUnsetReadAbortsAllRanks-${form}-np${np}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:unit-tests> ${MPIEXEC_POSTFLAGS}
            "IdentificationV2 route hand-over: a read of an unset hand-over ends the job"
  )
  set_tests_properties(failfast-HandOverUnsetReadAbortsAllRanks-${form}-np${np} PROPERTIES
    ENVIRONMENT "${PALACE_TESTS_OMP_ENV};PALACE_TEST_HANDOVER_UNSET_READ=${form}"
    PASS_REGULAR_EXPRESSION "IDENTIFICATION v2 STOP: the hand-over read by .* on rank [0-9]+, which holds it unset \\(made by default or moved from\\): aborting all ranks"
    TIMEOUT 120
    PROCESSORS ${np}
  )
endforeach()

# Options before the configuration file (review of the ninth sync, F5): the binary itself on
# one process, with an option and then a small configuration; each form must end with code 0
# and name the resolved configuration after the file (main.cpp reads argv[argc - 1], where
# upstream's #1260 read argv[1]).
add_test(NAME cli-OptionsBeforeConfiguration
  COMMAND ${CMAKE_COMMAND} -DPALACE_EXECUTABLE=$<TARGET_FILE:palace>
          -DMESH=${PALACE_TEST_DATA_SOURCE_DIR}/mesh/fichera-hex.mesh
          -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/cli-options-before-config
          -P ${CMAKE_CURRENT_SOURCE_DIR}/cli-options-before-config.cmake
)
set_tests_properties(cli-OptionsBeforeConfiguration PROPERTIES
  ENVIRONMENT "${PALACE_TESTS_OMP_ENV}"
  TIMEOUT 300
  PROCESSORS 1
)

# Device code paths that MFEM's debug device runs on the host, so that CPU builds test them
if(NOT (PALACE_WITH_CUDA OR PALACE_WITH_HIP))
  catch_discover_tests(unit-tests
    TEST_PREFIX "debug-"
    TEST_SPEC "[lowrank][Parallel]"
    TEST_EXECUTOR ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${PALACE_TESTS_NUMPROC} ${MPIEXEC_PREFLAGS}
    EXTRA_ARGS ${MPIEXEC_POSTFLAGS} --device debug --skip-benchmarks
    PROPERTIES
      PROCESSORS ${PALACE_TESTS_PROCESSORS}
      SKIP_RETURN_CODE 4
      ENVIRONMENT "${PALACE_TESTS_OMP_ENV};$<${SHOULD_SET_LLVM_PROFILE_FILE}:LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/mpi/coverage-%p.profraw>"
  )
endif()

# Regression tests: full-mesh Palace solves diffed against reference CSVs under
# PALACE_TEST_DATA_DIR/regression/ref. Slow enough to deserve their own ctest
# prefix (`ctest -L "^regression$"` to select, `-LE "^(regression|long)$"` to
# skip both regression flavors). Ranks use PALACE_REGRESSION_NUMPROC (more than
# the unit count); threads/slots follow the shared PALACE_TESTS_OMP_THREADS.
catch_discover_tests(unit-tests
  TEST_PREFIX "regression-"
  TEST_SPEC "[Regression]~[Long]"
  TEST_EXECUTOR ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${PALACE_REGRESSION_NUMPROC} ${MPIEXEC_PREFLAGS}
  EXTRA_ARGS ${MPIEXEC_POSTFLAGS}
  PROPERTIES
    LABELS regression
    PROCESSORS ${PALACE_REGRESSION_PROCESSORS}
    SKIP_RETURN_CODE 4
    ENVIRONMENT "${PALACE_TESTS_OMP_ENV};$<${SHOULD_SET_LLVM_PROFILE_FILE}:LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/regression/coverage-%p.profraw>"
)

# Long tests: cases too slow to run on every PR, tagged `[Long]`. These
# are regression cases whose full-mesh Palace solves take 10+ minutes even
# at modest rank counts (transmon eigenmodes, driven and eigenmode
# simulations of a 17-transmon processor), tagged `[Regression][Long]`,
# and unit tests such as the analytic MMS convergence studies. They are
# registered only as `long-*` ctest entries with label `long`, run on
# PALACE_REGRESSION_NUMPROC processes here and on PALACE_TEST_NUMPROC
# (the runner's core count in CI) in the installed test tree, so a `[Long]`
# case must also be tagged `[Parallel]` and must tolerate any rank count.
# Default `palace-unit-tests` and `ctest -L "^regression$"` runs skip
# them; the long-tests CI workflow (triggered by the `trigger-long-tests`
# PR label) selects them via `ctest -L "^long$"`.
catch_discover_tests(unit-tests
  TEST_PREFIX "long-"
  TEST_SPEC "[Long]"
  TEST_EXECUTOR ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${PALACE_REGRESSION_NUMPROC} ${MPIEXEC_PREFLAGS}
  EXTRA_ARGS ${MPIEXEC_POSTFLAGS}
  PROPERTIES
    LABELS long
    PROCESSORS ${PALACE_REGRESSION_PROCESSORS}
    SKIP_RETURN_CODE 4
    ENVIRONMENT "${PALACE_TESTS_OMP_ENV};$<${SHOULD_SET_LLVM_PROFILE_FILE}:LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/regression/coverage-%p.profraw>"
)

# GPU tests (if available)
if(PALACE_WITH_CUDA)
  set(PALACE_GPU_DEVICE cuda)
elseif(PALACE_WITH_HIP)
  set(PALACE_GPU_DEVICE hip)
endif()

if(PALACE_WITH_CUDA OR PALACE_WITH_HIP)
  catch_discover_tests(unit-tests
    TEST_PREFIX "gpu-"
    # Exclude [Regression] (own registration) and [Long] (long-* only) so the
    # GPU sweep stays focused on fast unit tests.
    TEST_SPEC "[GPU]~[Regression]~[Long]"
    EXTRA_ARGS --device ${PALACE_GPU_DEVICE} --skip-benchmarks
    PROPERTIES
      # Don't allow more than one GPU test at a time.
      # In theory, we could allow one per GPU, but that's much harder to implement.
      RESOURCE_LOCK gpu
      PROCESSORS ${PALACE_TESTS_OMP_THREADS}
      SKIP_RETURN_CODE 4

      # Pin OpenMP threads; set LLVM_PROFILE_FILE for parallel coverage runs.
      ENVIRONMENT "${PALACE_TESTS_OMP_ENV};$<${SHOULD_SET_LLVM_PROFILE_FILE}:LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/gpu/coverage-%p.profraw>"
  )

  # TODO: ADD MPI+GPU tests. This requires checking that we have enough GPUs
  # (one per rank).
endif()

# Enable testing
enable_testing()
