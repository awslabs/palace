# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#
# Download and build third-party dependencies
#

# Add METIS/ParMETIS libraries
message(STATUS "================ Configuring METIS/ParMETIS dependencies ===============")
include(ExternalMETIS)

# Add Scotch (for the PT-Scotch column ordering of STRUMPACK)
if(PALACE_WITH_STRUMPACK)
  message(STATUS "==================== Configuring Scotch dependency =====================")
  include(ExternalScotch)
endif()

# Add SuperLU_DIST
if(PALACE_WITH_SUPERLU)
  message(STATUS "================= Configuring SuperLU_DIST dependency ==================")
  include(ExternalSuperLU_DIST)
endif()

# Add ScaLAPACK
if(PALACE_WITH_STRUMPACK OR PALACE_WITH_MUMPS)
  message(STATUS "=================== Configuring ScaLAPACK dependency ===================")
  include(ExternalScaLAPACK)
endif()

# Add MAGMA (for STRUMPACK with GPU support and for libCEED)
if(PALACE_WITH_MAGMA)
  message(STATUS "===================== Configuring MAGMA dependency =====================")
  include(ExternalMAGMA)
endif()

# Add fmt (before Umpire, which uses it)
message(STATUS "====================== Configuring fmt dependency ======================")
include(ExternalFmt)

# Add UMPIRE (for HYPRE)
if(PALACE_WITH_UMPIRE)
  message(STATUS "==================== Configuring UMPIRE dependency =====================")
  include(ExternalUmpire)
endif()

# Add STRUMPACK
if(PALACE_WITH_STRUMPACK)
  message(STATUS "=================== Configuring STRUMPACK dependency ===================")
  include(ExternalSTRUMPACK)
endif()

# Add MUMPS
if(PALACE_WITH_MUMPS)
  message(STATUS "===================== Configuring MUMPS dependency =====================")
  include(ExternalMUMPS)
endif()

# Add PETSc and SLEPc
if(PALACE_WITH_SLEPC)
  message(STATUS "=============== Configuring PETSc and SLEPc dependencies ===============")
  include(ExternalSLEPc)
endif()

# Add ARPACK
if(PALACE_WITH_ARPACK)
  message(STATUS "==================== Configuring ARPACK dependency =====================")
  include(ExternalARPACK)
endif()

# Add LIBXSMM (for libCEED)
if(PALACE_WITH_LIBXSMM)
  message(STATUS "==================== Configuring LIBXSMM dependency ====================")
  include(ExternalLIBXSMM)
endif()

# Add HYPRE
message(STATUS "===================== Configuring HYPRE dependency =====================")
include(ExternalHYPRE)

# Add JSON
message(STATUS "================= Configuring nlohmann/json dependency =================")
include(ExternalJSON)

# Add JSON Schema Validator
message(STATUS "========== Configuring nlohmann/json-schema-validator dependency ==========")
include(ExternalJSONSchemaValidator)

# Add scn
message(STATUS "====================== Configuring scn dependency ======================")
include(ExternalScn)

# Add Eigen
message(STATUS "===================== Configuring Eigen dependency =====================")
include(ExternalEigen)

# Add Enzyme
if(PALACE_WITH_ENZYME AND "${ENZYME_DIR}" STREQUAL "")
  message(STATUS "===================== Configuring Enzyme dependency ====================")
  include(ExternalEnzyme)
endif()

# Add SUNDIALS
if(PALACE_WITH_SUNDIALS)
  message(STATUS "===================== Configuring SUNDIALS dependency =====================")
  include(ExternalSUNDIALS)
endif()

# Add GSLIB
if(PALACE_WITH_GSLIB)
  message(STATUS "===================== Configuring GSLIB dependency =====================")
  include(ExternalGSLIB)
endif()

# Add libCEED
message(STATUS "==================== Configuring libCEED dependency ====================")
include(ExternalLibCEED)

# Add MFEM
message(STATUS "====================== Configuring MFEM dependency =====================")
include(ExternalMFEM)
