// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "fem/integrator.hpp"

#include "fem/libceed/coefficient.hpp"
#include "fem/libceed/integrator.hpp"
#include "utils/diagnostic.hpp"

PalacePragmaDiagnosticPush
PalacePragmaDiagnosticDisableUnused

#include "fem/qfunctions/hcurlhdiv_qf.h"
#include "fem/qfunctions/hcurll2_qf.h"
#include "fem/qfunctions/hdiv_qf.h"

PalacePragmaDiagnosticPop

namespace palace
{

using namespace ceed;

void MixedVectorCurlIntegrator::Assemble(Ceed ceed, CeedElemRestriction trial_restr,
                                         CeedElemRestriction test_restr,
                                         CeedBasis trial_basis, CeedBasis test_basis,
                                         CeedVector geom_data,
                                         CeedElemRestriction geom_data_restr,
                                         const CeedMaterialFieldData *field_data,
                                         CeedOperator *op) const
{
  MFEM_VERIFY(!field_data, "This integrator does not support material fields!");
  CeedQFunctionInfo info;
  info.assemble_q_data = assemble_q_data;

  // Set up QFunctions.
  CeedInt dim, space_dim, trial_num_comp, test_num_comp;
  PalaceCeedCall(ceed, CeedBasisGetDimension(trial_basis, &dim));
  PalaceCeedCall(ceed, CeedGeometryDataGetSpaceDimension(geom_data_restr, dim, &space_dim));
  MFEM_VERIFY((dim == 3 || dim == 2) && space_dim == 3,
              "MixedVectorCurlIntegrator is only available in 3D!");
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(trial_basis, &trial_num_comp));
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(test_basis, &test_num_comp));
  MFEM_VERIFY(
      trial_num_comp == test_num_comp && trial_num_comp == 1,
      "MixedVectorCurlIntegrator requires test and trial spaces with a single component!");
  if (dim == 2)
  {
    // On the boundary of a 3D domain, the curl of the tangential trace is its normal
    // component, used as the vector (n · curl u) n. The quadrature data cannot be assembled
    // since it would map the scalar curl to the two components of the H(curl) test
    // function, and the quadrature data layout assumes square maps.
    MFEM_VERIFY(test_map_type == mfem::FiniteElement::H_CURL,
                "MixedVectorCurlIntegrator on boundaries requires an H(curl) test space!");
    info.assemble_q_data = false;
    info.apply_qf = f_apply_l2hcurl_32;
    info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_l2hcurl_32_loc);
  }
  else if (test_map_type == mfem::FiniteElement::H_DIV)
  {
    info.apply_qf = assemble_q_data ? f_build_hdiv_33 : f_apply_hdiv_33;
    info.apply_qf_path = PalaceQFunctionRelativePath(assemble_q_data ? f_build_hdiv_33_loc
                                                                     : f_apply_hdiv_33_loc);
  }
  else if (test_map_type == mfem::FiniteElement::H_CURL)
  {
    info.apply_qf = assemble_q_data ? f_build_hdivhcurl_33 : f_apply_hdivhcurl_33;
    info.apply_qf_path = PalaceQFunctionRelativePath(
        assemble_q_data ? f_build_hdivhcurl_33_loc : f_apply_hdivhcurl_33_loc);
  }
  else
  {
    MFEM_ABORT("Invalid trial/test element map type for MixedVectorCurlIntegrator!");
  }
  info.trial_ops = EvalMode::Curl;
  info.test_ops = EvalMode::Interp;

  // Set up the coefficient and assemble.
  auto ctx = PopulateCoefficientContext(space_dim, Q, transpose, scale);
  AssembleCeedOperator(info, (void *)ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed,
                       trial_restr, test_restr, trial_basis, test_basis, geom_data,
                       geom_data_restr, field_data, op);
}

void MixedVectorWeakCurlIntegrator::Assemble(Ceed ceed, CeedElemRestriction trial_restr,
                                             CeedElemRestriction test_restr,
                                             CeedBasis trial_basis, CeedBasis test_basis,
                                             CeedVector geom_data,
                                             CeedElemRestriction geom_data_restr,
                                             const CeedMaterialFieldData *field_data,
                                             CeedOperator *op) const
{
  MFEM_VERIFY(!field_data, "This integrator does not support material fields!");
  CeedQFunctionInfo info;
  info.assemble_q_data = assemble_q_data;

  // Set up QFunctions.
  CeedInt dim, space_dim, trial_num_comp, test_num_comp;
  PalaceCeedCall(ceed, CeedBasisGetDimension(trial_basis, &dim));
  PalaceCeedCall(ceed, CeedGeometryDataGetSpaceDimension(geom_data_restr, dim, &space_dim));
  MFEM_VERIFY((dim == 3 || dim == 2) && space_dim == 3,
              "MixedVectorWeakCurlIntegrator is only available in 3D!");
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(trial_basis, &trial_num_comp));
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(test_basis, &test_num_comp));
  MFEM_VERIFY(trial_num_comp == test_num_comp && trial_num_comp == 1,
              "MixedVectorWeakCurlIntegrator requires test and trial spaces with a single "
              "component!");
  if (dim == 2)
  {
    // On the boundary of a 3D domain, see MixedVectorCurlIntegrator.
    MFEM_VERIFY(trial_map_type == mfem::FiniteElement::H_CURL,
                "MixedVectorWeakCurlIntegrator on boundaries requires an H(curl) trial "
                "space!");
    info.assemble_q_data = false;
    info.apply_qf = f_apply_hcurll2_32;
    info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_hcurll2_32_loc);
  }
  else if (trial_map_type == mfem::FiniteElement::H_DIV)
  {
    info.apply_qf = assemble_q_data ? f_build_hdiv_33 : f_apply_hdiv_33;
    info.apply_qf_path = PalaceQFunctionRelativePath(assemble_q_data ? f_build_hdiv_33_loc
                                                                     : f_apply_hdiv_33_loc);
  }
  else if (trial_map_type == mfem::FiniteElement::H_CURL)
  {
    info.apply_qf = assemble_q_data ? f_build_hcurlhdiv_33 : f_apply_hcurlhdiv_33;
    info.apply_qf_path = PalaceQFunctionRelativePath(
        assemble_q_data ? f_build_hcurlhdiv_33_loc : f_apply_hcurlhdiv_33_loc);
  }
  else
  {
    MFEM_ABORT("Invalid trial/test element map type for MixedVectorWeakCurlIntegrator!");
  }
  info.trial_ops = EvalMode::Interp;
  info.test_ops = EvalMode::Curl;

  // Set up the coefficient and assemble.
  auto ctx = PopulateCoefficientContext(space_dim, Q, transpose, -scale);
  AssembleCeedOperator(info, (void *)ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed,
                       trial_restr, test_restr, trial_basis, test_basis, geom_data,
                       geom_data_restr, field_data, op);
}

// With s the scale, the transpose of s (Q curl u, v) is s (Q curl v, u) = s (Qᵀ u, curl v),
// the weak curl form with Qᵀ and the scale -s, and vice versa.
std::unique_ptr<BilinearFormIntegrator> MixedVectorCurlIntegrator::GetTranspose() const
{
  auto integ = Q ? std::make_unique<MixedVectorWeakCurlIntegrator>(*Q, !transpose)
                 : std::make_unique<MixedVectorWeakCurlIntegrator>();
  integ->SetScale(-scale);
  if (assemble_q_data)
  {
    integ->AssembleQuadratureData();
  }
  return integ;
}

std::unique_ptr<BilinearFormIntegrator> MixedVectorWeakCurlIntegrator::GetTranspose() const
{
  auto integ = Q ? std::make_unique<MixedVectorCurlIntegrator>(*Q, !transpose)
                 : std::make_unique<MixedVectorCurlIntegrator>();
  integ->SetScale(-scale);
  if (assemble_q_data)
  {
    integ->AssembleQuadratureData();
  }
  return integ;
}

}  // namespace palace
