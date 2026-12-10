// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "fem/integrator.hpp"

#include "fem/libceed/coefficient.hpp"
#include "fem/libceed/integrator.hpp"

#include "fem/qfunctions/l2mass_qf.h"

namespace palace
{

using namespace ceed;

void DivDivMassIntegrator::Assemble(Ceed ceed, CeedElemRestriction trial_restr,
                                    CeedElemRestriction test_restr, CeedBasis trial_basis,
                                    CeedBasis test_basis, CeedVector geom_data,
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
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(trial_basis, &trial_num_comp));
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(test_basis, &test_num_comp));
  MFEM_VERIFY(
      trial_num_comp == test_num_comp && trial_num_comp == 1,
      "DivDivMassIntegrator requires test and trial spaces with a single component!");
  switch (10 * space_dim + dim)
  {
    case 22:
      info.apply_qf = assemble_q_data ? f_build_l2mass_22 : f_apply_l2mass_22;
      info.apply_qf_path = PalaceQFunctionRelativePath(
          assemble_q_data ? f_build_l2mass_22_loc : f_apply_l2mass_22_loc);
      break;
    case 33:
      info.apply_qf = assemble_q_data ? f_build_l2mass_33 : f_apply_l2mass_33;
      info.apply_qf_path = PalaceQFunctionRelativePath(
          assemble_q_data ? f_build_l2mass_33_loc : f_apply_l2mass_33_loc);
      break;
    case 21:
      info.apply_qf = assemble_q_data ? f_build_l2mass_21 : f_apply_l2mass_21;
      info.apply_qf_path = PalaceQFunctionRelativePath(
          assemble_q_data ? f_build_l2mass_21_loc : f_apply_l2mass_21_loc);
      break;
    case 31:
      info.apply_qf = assemble_q_data ? f_build_l2mass_31 : f_apply_l2mass_31;
      info.apply_qf_path = PalaceQFunctionRelativePath(
          assemble_q_data ? f_build_l2mass_31_loc : f_apply_l2mass_31_loc);
      break;
    case 32:
      info.apply_qf = assemble_q_data ? f_build_l2mass_32 : f_apply_l2mass_32;
      info.apply_qf_path = PalaceQFunctionRelativePath(
          assemble_q_data ? f_build_l2mass_32_loc : f_apply_l2mass_32_loc);
      break;
    default:
      MFEM_ABORT("Invalid value of (dim, space_dim) = (" << dim << ", " << space_dim
                                                         << ") for DivDivMassIntegrator!");
  }
  info.trial_ops = EvalMode::Div | EvalMode::Interp | EvalMode::Weight;
  info.test_ops = EvalMode::Div | EvalMode::Interp;

  // Set up the coefficient and assemble. Mass goes first.
  auto ctx = PopulateCoefficientContext(space_dim, Q_mass, 1, Q, transpose_mass, transpose);
  AssembleCeedOperator(info, (void *)ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed,
                       trial_restr, test_restr, trial_basis, test_basis, geom_data,
                       geom_data_restr, field_data, op);
}

}  // namespace palace
