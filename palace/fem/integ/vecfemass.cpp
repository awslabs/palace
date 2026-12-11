// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "fem/integrator.hpp"

#include "fem/libceed/coefficient.hpp"
#include "fem/libceed/integrator.hpp"

#include "fem/qfunctions/hcurl_qf.h"
#include "fem/qfunctions/hcurlhdiv_qf.h"
#include "fem/qfunctions/hdiv_qf.h"

namespace palace
{

using namespace ceed;

void VectorFEMassIntegrator::Assemble(Ceed ceed, CeedElemRestriction trial_restr,
                                      CeedElemRestriction test_restr, CeedBasis trial_basis,
                                      CeedBasis test_basis, CeedVector geom_data,
                                      CeedElemRestriction geom_data_restr,
                                      const CeedMaterialFieldData *field_data,
                                      CeedOperator *op) const
{
  CeedQFunctionInfo info;
  info.assemble_q_data = assemble_q_data;

  // Set up QFunctions.
  CeedInt dim, space_dim, trial_num_comp, test_num_comp;
  PalaceCeedCall(ceed, CeedBasisGetDimension(trial_basis, &dim));
  PalaceCeedCall(ceed, CeedGeometryDataGetSpaceDimension(geom_data_restr, dim, &space_dim));
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(trial_basis, &trial_num_comp));
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(test_basis, &test_num_comp));
  MFEM_VERIFY(
      trial_num_comp == test_num_comp && trial_num_comp == 1,
      "VectorFEMassIntegrator requires test and trial spaces with a single component!");
  MFEM_VERIFY(!field_data ||
                  (space_dim == 2 && dim == 2 && trial_map_type == test_map_type &&
                   (trial_map_type == mfem::FiniteElement::H_CURL ||
                    trial_map_type == mfem::FiniteElement::H_DIV)),
              "Material fields require matching 2D H(curl) or H(div) mass spaces!");
  switch (10 * space_dim + dim)
  {
    case 22:
      if (trial_map_type == mfem::FiniteElement::H_CURL &&
          test_map_type == mfem::FiniteElement::H_CURL)
      {
        if (field_data)
        {
          info.apply_qf = f_apply_hcurl_field_22;
          info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_hcurl_field_22_loc);
        }
        else
        {
          info.apply_qf = assemble_q_data ? f_build_hcurl_22 : f_apply_hcurl_22;
          info.apply_qf_path = PalaceQFunctionRelativePath(
              assemble_q_data ? f_build_hcurl_22_loc : f_apply_hcurl_22_loc);
        }
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        if (field_data)
        {
          info.apply_qf = f_apply_hdiv_22_field;
          info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_hdiv_22_field_loc);
        }
        else
        {
          info.apply_qf = assemble_q_data ? f_build_hdiv_22 : f_apply_hdiv_22;
          info.apply_qf_path = PalaceQFunctionRelativePath(
              assemble_q_data ? f_build_hdiv_22_loc : f_apply_hdiv_22_loc);
        }
      }
      else if (trial_map_type == mfem::FiniteElement::H_CURL &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurlhdiv_22 : f_apply_hcurlhdiv_22;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurlhdiv_22_loc : f_apply_hcurlhdiv_22_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hdivhcurl_22 : f_apply_hdivhcurl_22;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdivhcurl_22_loc : f_apply_hdivhcurl_22_loc);
      }
      else
      {
        MFEM_ABORT("Invalid trial/test element map type for VectorFEMassIntegrator!");
      }
      break;
    case 33:
      if (trial_map_type == mfem::FiniteElement::H_CURL &&
          test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurl_33 : f_apply_hcurl_33;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurl_33_loc : f_apply_hcurl_33_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hdiv_33 : f_apply_hdiv_33;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdiv_33_loc : f_apply_hdiv_33_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_CURL &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurlhdiv_33 : f_apply_hcurlhdiv_33;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurlhdiv_33_loc : f_apply_hcurlhdiv_33_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hdivhcurl_33 : f_apply_hdivhcurl_33;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdivhcurl_33_loc : f_apply_hdivhcurl_33_loc);
      }
      else
      {
        MFEM_ABORT("Invalid trial/test element map type for VectorFEMassIntegrator!");
      }
      break;
    case 21:
      if (trial_map_type == mfem::FiniteElement::H_CURL &&
          test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurl_21 : f_apply_hcurl_21;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurl_21_loc : f_apply_hcurl_21_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hdiv_21 : f_apply_hdiv_21;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdiv_21_loc : f_apply_hdiv_21_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_CURL &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurlhdiv_21 : f_apply_hcurlhdiv_21;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurlhdiv_21_loc : f_apply_hcurlhdiv_21_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hdivhcurl_21 : f_apply_hdivhcurl_21;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdivhcurl_21_loc : f_apply_hdivhcurl_21_loc);
      }
      else
      {
        MFEM_ABORT("Invalid trial/test element map type for VectorFEMassIntegrator!");
      }
      break;
    case 31:
      if (trial_map_type == mfem::FiniteElement::H_CURL &&
          test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurl_31 : f_apply_hcurl_31;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurl_31_loc : f_apply_hcurl_31_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hdiv_31 : f_apply_hdiv_31;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdiv_31_loc : f_apply_hdiv_31_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_CURL &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurlhdiv_31 : f_apply_hcurlhdiv_31;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurlhdiv_31_loc : f_apply_hcurlhdiv_31_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hdivhcurl_31 : f_apply_hdivhcurl_31;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdivhcurl_31_loc : f_apply_hdivhcurl_31_loc);
      }
      else
      {
        MFEM_ABORT("Invalid trial/test element map type for VectorFEMassIntegrator!");
      }
      break;
    case 32:
      if (trial_map_type == mfem::FiniteElement::H_CURL &&
          test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurl_32 : f_apply_hcurl_32;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurl_32_loc : f_apply_hcurl_32_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hdiv_32 : f_apply_hdiv_32;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdiv_32_loc : f_apply_hdiv_32_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_CURL &&
               test_map_type == mfem::FiniteElement::H_DIV)
      {
        info.apply_qf = assemble_q_data ? f_build_hcurlhdiv_32 : f_apply_hcurlhdiv_32;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hcurlhdiv_32_loc : f_apply_hcurlhdiv_32_loc);
      }
      else if (trial_map_type == mfem::FiniteElement::H_DIV &&
               test_map_type == mfem::FiniteElement::H_CURL)
      {
        info.apply_qf = assemble_q_data ? f_build_hdivhcurl_32 : f_apply_hdivhcurl_32;
        info.apply_qf_path = PalaceQFunctionRelativePath(
            assemble_q_data ? f_build_hdivhcurl_32_loc : f_apply_hdivhcurl_32_loc);
      }
      else
      {
        MFEM_ABORT("Invalid trial/test element map type for VectorFEMassIntegrator!");
      }
      break;
    default:
      MFEM_ABORT("Invalid value of (dim, space_dim) = ("
                 << dim << ", " << space_dim << ") for VectorFEMassIntegrator!");
  }
  info.trial_ops = EvalMode::Interp;
  info.test_ops = EvalMode::Interp;

  // Set up the coefficient and assemble.
  auto ctx = PopulateCoefficientContext(space_dim, Q, transpose);
  AssembleCeedOperator(info, (void *)ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed,
                       trial_restr, test_restr, trial_basis, test_basis, geom_data,
                       geom_data_restr, field_data, op);
}

}  // namespace palace
