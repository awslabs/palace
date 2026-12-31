// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "integrator.hpp"

#include <string>
#include <ceed/backend.h>
#include <mfem.hpp>
#include "utils/diagnostic.hpp"

PalacePragmaDiagnosticPush
PalacePragmaDiagnosticDisableUnused

#include "fem/qfunctions/apply_qf.h"
#include "fem/qfunctions/geom_qf.h"

PalacePragmaDiagnosticPop

namespace palace::ceed
{

namespace
{

void AddQFunctionActiveInputs(unsigned int ops, Ceed ceed, CeedBasis basis,
                              CeedQFunction qf, std::string name = "u")
{
  // Add inputs or outputs with evaluation modes for the active vector of a QFunction.
  CeedInt num_comp;
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(basis, &num_comp));
  if (ops & EvalMode::None)
  {
    PalaceCeedCall(ceed, CeedQFunctionAddInput(qf, name.c_str(), num_comp, CEED_EVAL_NONE));
  }
  if (ops & EvalMode::Interp)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_INTERP, &q_comp));
    PalaceCeedCall(
        ceed, CeedQFunctionAddInput(qf, name.c_str(), num_comp * q_comp, CEED_EVAL_INTERP));
  }
  if (ops & EvalMode::Grad)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_GRAD, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddInput(qf, (std::string("grad_") + name).c_str(),
                                               num_comp * q_comp, CEED_EVAL_GRAD));
  }
  if (ops & EvalMode::Div)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_DIV, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddInput(qf, (std::string("div_") + name).c_str(),
                                               num_comp * q_comp, CEED_EVAL_DIV));
  }
  if (ops & EvalMode::Curl)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_CURL, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddInput(qf, (std::string("curl_") + name).c_str(),
                                               num_comp * q_comp, CEED_EVAL_CURL));
  }
}

void AddQFunctionActiveOutputs(unsigned int ops, Ceed ceed, CeedBasis basis,
                               CeedQFunction qf, std::string name = "v")
{
  // Add inputs or outputs with evaluation modes for the active vector of a QFunction.
  CeedInt num_comp;
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(basis, &num_comp));
  if (ops & EvalMode::None)
  {
    PalaceCeedCall(ceed,
                   CeedQFunctionAddOutput(qf, name.c_str(), num_comp, CEED_EVAL_NONE));
  }
  if (ops & EvalMode::Interp)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_INTERP, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddOutput(qf, name.c_str(), num_comp * q_comp,
                                                CEED_EVAL_INTERP));
  }
  if (ops & EvalMode::Grad)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_GRAD, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddOutput(qf, (std::string("grad_") + name).c_str(),
                                                num_comp * q_comp, CEED_EVAL_GRAD));
  }
  if (ops & EvalMode::Div)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_DIV, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddOutput(qf, (std::string("div_") + name).c_str(),
                                                num_comp * q_comp, CEED_EVAL_DIV));
  }
  if (ops & EvalMode::Curl)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_CURL, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddOutput(qf, (std::string("curl_") + name).c_str(),
                                                num_comp * q_comp, CEED_EVAL_CURL));
  }
}

void AddOperatorActiveFields(unsigned int ops, Ceed ceed, CeedElemRestriction restr,
                             CeedBasis basis, CeedOperator op, const std::string &name,
                             CeedVector v)
{
  // Set active input or output vector fields of an operator.
  if (ops & EvalMode::None)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(op, name.c_str(), restr, CEED_BASIS_NONE, v));
  }
  if (ops & EvalMode::Interp)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(op, name.c_str(), restr, basis, v));
  }
  if (ops & EvalMode::Grad)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(op, (std::string("grad_") + name).c_str(),
                                              restr, basis, v));
  }
  if (ops & EvalMode::Div)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(op, (std::string("div_") + name).c_str(),
                                              restr, basis, v));
  }
  if (ops & EvalMode::Curl)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(op, (std::string("curl_") + name).c_str(),
                                              restr, basis, v));
  }
}

void AddOperatorActiveInputFields(unsigned int ops, Ceed ceed, CeedElemRestriction restr,
                                  CeedBasis basis, CeedOperator op, std::string name = "u",
                                  CeedVector v = CEED_VECTOR_ACTIVE)
{
  AddOperatorActiveFields(ops, ceed, restr, basis, op, name, v);
}

void AddOperatorActiveOutputFields(unsigned int ops, Ceed ceed, CeedElemRestriction restr,
                                   CeedBasis basis, CeedOperator op, std::string name = "v",
                                   CeedVector v = CEED_VECTOR_ACTIVE)
{
  AddOperatorActiveFields(ops, ceed, restr, basis, op, name, v);
}

// Geometry factors have two nodes and assembled quadrature data has one node when they are
// stored once per element instead of at the quadrature points (see CeedGeomFactorData).
bool IsStoredPerElement(Ceed ceed, CeedElemRestriction data_restr, CeedBasis basis)
{
  CeedInt num_nodes, num_qpts;
  PalaceCeedCall(ceed, CeedElemRestrictionGetElementSize(data_restr, &num_nodes));
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(basis, &num_qpts));
  return num_nodes <= 2 && num_nodes != num_qpts;
}

void AddQFunctionDataInput(Ceed ceed, CeedElemRestriction data_restr, CeedBasis basis,
                           CeedQFunction qf, const char *name)
{
  CeedInt num_comp;
  PalaceCeedCall(ceed, CeedElemRestrictionGetNumComponents(data_restr, &num_comp));
  PalaceCeedCall(ceed, CeedQFunctionAddInput(qf, name, num_comp,
                                             IsStoredPerElement(ceed, data_restr, basis)
                                                 ? CEED_EVAL_INTERP
                                                 : CEED_EVAL_NONE));
}

void AddOperatorDataField(Ceed ceed, CeedVector data, CeedElemRestriction data_restr,
                          CeedBasis basis, CeedOperator op, const char *name)
{
  CeedBasis data_basis = CEED_BASIS_NONE;
  if (IsStoredPerElement(ceed, data_restr, basis))
  {
    // Expand the values for the weights 0 and 1 to those for the weights of the points.
    CeedInt num_comp, num_nodes, num_qpts;
    PalaceCeedCall(ceed, CeedElemRestrictionGetNumComponents(data_restr, &num_comp));
    PalaceCeedCall(ceed, CeedElemRestrictionGetElementSize(data_restr, &num_nodes));
    PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(basis, &num_qpts));
    CeedVector w_vec;
    const CeedScalar *w;
    PalaceCeedCall(ceed, CeedVectorCreate(ceed, num_qpts, &w_vec));
    PalaceCeedCall(ceed, CeedBasisApply(basis, 1, CEED_NOTRANSPOSE, CEED_EVAL_WEIGHT,
                                        CEED_VECTOR_NONE, w_vec));
    PalaceCeedCall(ceed, CeedVectorGetArrayRead(w_vec, CEED_MEM_HOST, &w));
    mfem::DenseMatrix interp(num_nodes, num_qpts);
    for (CeedInt q = 0; q < num_qpts; q++)
    {
      interp(0, q) = 1.0 - w[q];
      interp(num_nodes - 1, q) = w[q];
    }
    PalaceCeedCall(ceed, CeedVectorRestoreArrayRead(w_vec, &w));
    PalaceCeedCall(ceed, CeedVectorDestroy(&w_vec));
    PalaceCeedCall(ceed, CeedBasisCreateH1(ceed, CEED_TOPOLOGY_LINE, num_comp, num_nodes,
                                           num_qpts, interp.GetData(), nullptr, nullptr,
                                           nullptr, &data_basis));
  }
  PalaceCeedCall(ceed, CeedOperatorSetField(op, name, data_restr, data_basis, data));
  PalaceCeedCall(ceed, CeedBasisDestroy(&data_basis));
}

std::vector<CeedInt> QuadratureDataSetup(unsigned int ops, Ceed ceed,
                                         CeedElemRestriction restr, CeedBasis basis,
                                         CeedBasis geom_basis, CeedVector *q_data,
                                         CeedElemRestriction *q_data_restr)
{
  // Operator application at each quadrature point should be square, so just use the inputs
  // and ignore the outputs.
  CeedInt num_comp;
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(basis, &num_comp));

  std::vector<CeedInt> active_input_sizes;
  if (ops & EvalMode::None)
  {
    active_input_sizes.push_back(num_comp);
  }
  if (ops & EvalMode::Interp)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_INTERP, &q_comp));
    active_input_sizes.push_back(num_comp * q_comp);
  }
  if (ops & EvalMode::Grad)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_GRAD, &q_comp));
    active_input_sizes.push_back(num_comp * q_comp);
  }
  if (ops & EvalMode::Div)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_DIV, &q_comp));
    active_input_sizes.push_back(num_comp * q_comp);
  }
  if (ops & EvalMode::Curl)
  {
    CeedInt q_comp;
    PalaceCeedCall(ceed,
                   CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_CURL, &q_comp));
    active_input_sizes.push_back(num_comp * q_comp);
  }

  CeedInt num_elem, num_qpts, q_data_size = 0;
  PalaceCeedCall(ceed, CeedElemRestrictionGetNumElements(restr, &num_elem));
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(geom_basis, &num_qpts));
  for (auto size : active_input_sizes)
  {
    q_data_size += size * size;
  }

  PalaceCeedCall(
      ceed, CeedVectorCreate(ceed, static_cast<CeedSize>(num_elem) * num_qpts * q_data_size,
                             q_data));
  PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(
                           ceed, num_elem, num_qpts, q_data_size,
                           static_cast<CeedSize>(num_elem) * num_qpts * q_data_size,
                           CEED_STRIDES_BACKEND, q_data_restr));

  return active_input_sizes;
}

void QuadratureDataAssembly(const std::vector<CeedInt> &qf_active_sizes,
                            const CeedQFunctionInfo &info, Ceed ceed,
                            CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                            CeedBasis trial_basis, CeedBasis test_basis, CeedVector q_data,
                            CeedElemRestriction q_data_restr, CeedOperator *op)
{
  // Assemble the quadrature data, destroy the operator, and create a new one for the
  // actual operator application.
  PalaceCeedCall(ceed,
                 CeedOperatorApply(*op, CEED_VECTOR_NONE, q_data, CEED_REQUEST_IMMEDIATE));
  PalaceCeedCall(ceed, CeedOperatorDestroy(op));

  MFEM_VERIFY(!qf_active_sizes.empty() && qf_active_sizes.size() <= 2,
              "Invalid number of active QFunction input/output fields ("
                  << qf_active_sizes.size() << ")!");
  CeedQFunction apply_qf;
  CeedInt qf_size_1 = qf_active_sizes[0],
          qf_size_2 = (qf_active_sizes.size() > 1) ? qf_active_sizes[1] : 0;
  MFEM_VERIFY(!info.q_data_cross || (qf_size_1 == 3 && qf_size_2 == 3),
              "Quadrature data coupling the active fields across is only available for a "
              "pair of 3-component fields (got ("
                  << qf_size_1 << ", " << qf_size_2 << "))!");
  switch (10 * qf_size_1 + qf_size_2)
  {
    case 1:
    case 10:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_1,
                               PalaceQFunctionRelativePath(f_apply_1_loc), &apply_qf));
      break;
    case 2:
    case 20:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_2,
                               PalaceQFunctionRelativePath(f_apply_2_loc), &apply_qf));
      break;
    case 3:
    case 30:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_3,
                               PalaceQFunctionRelativePath(f_apply_3_loc), &apply_qf));
      break;
    case 22:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_22,
                               PalaceQFunctionRelativePath(f_apply_22_loc), &apply_qf));
      break;
    case 33:
      if (info.q_data_cross)
      {
        PalaceCeedCall(ceed,
                       CeedQFunctionCreateInterior(
                           ceed, 1, f_apply_33_cross,
                           PalaceQFunctionRelativePath(f_apply_33_cross_loc), &apply_qf));
        break;
      }
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_33,
                               PalaceQFunctionRelativePath(f_apply_33_loc), &apply_qf));
      break;
    case 12:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_12,
                               PalaceQFunctionRelativePath(f_apply_12_loc), &apply_qf));
      break;
    case 13:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_13,
                               PalaceQFunctionRelativePath(f_apply_13_loc), &apply_qf));
      break;
    case 21:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_21,
                               PalaceQFunctionRelativePath(f_apply_21_loc), &apply_qf));
      break;
    case 31:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_apply_31,
                               PalaceQFunctionRelativePath(f_apply_31_loc), &apply_qf));
      break;
    default:
      MFEM_ABORT("Invalid number of QFunction input/output components ("
                 << qf_size_1 << ", " << qf_size_2 << ")!");
      apply_qf = nullptr;  // Silence compiler warning
  }

  // Inputs/outputs.
  AddQFunctionDataInput(ceed, q_data_restr, trial_basis, apply_qf, "q_data");
  AddQFunctionActiveInputs(info.trial_ops, ceed, trial_basis, apply_qf);
  AddQFunctionActiveOutputs(info.test_ops, ceed, test_basis, apply_qf);

  // Create the actual operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  AddOperatorDataField(ceed, q_data, q_data_restr, trial_basis, *op, "q_data");
  AddOperatorActiveInputFields(info.trial_ops, ceed, trial_restr, trial_basis, *op);
  AddOperatorActiveOutputFields(info.test_ops, ceed, test_restr, test_basis, *op);

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op));
}

}  // namespace

int CeedGeometryDataGetSpaceDimension(CeedElemRestriction geom_data_restr, CeedInt dim,
                                      CeedInt *space_dim)
{
  if (space_dim)
  {
    Ceed ceed;
    CeedInt geom_data_size;
    PalaceCeedCallBackend(CeedElemRestrictionGetCeed(geom_data_restr, &ceed));
    PalaceCeedCall(ceed,
                   CeedElemRestrictionGetNumComponents(geom_data_restr, &geom_data_size));
    *space_dim = (geom_data_size - 2) / dim;
    MFEM_ASSERT(2 + (*space_dim) * dim == geom_data_size,
                "Invalid size for geometry quadrature data!");
  }
  return CEED_ERROR_SUCCESS;
}

void AssembleCeedGeometryData(Ceed ceed, CeedElemRestriction mesh_restr,
                              CeedBasis mesh_basis, CeedVector mesh_nodes,
                              CeedElemRestriction attr_restr, CeedBasis attr_basis,
                              CeedVector elem_attr, CeedVector geom_data,
                              CeedElemRestriction geom_data_restr, bool coords)
{
  CeedInt dim, space_dim, num_qpts;
  PalaceCeedCall(ceed, CeedBasisGetDimension(mesh_basis, &dim));
  PalaceCeedCall(ceed, CeedBasisGetNumComponents(mesh_basis, &space_dim));
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(mesh_basis, &num_qpts));
  MFEM_VERIFY(!coords || (space_dim == 3 && dim == 3),
              "Geometry factor quadrature data with coordinates is only available for 3D "
              "elements!");

  // Create the QFunction that computes the quadrature data.
  CeedQFunction build_qf;
  switch (10 * space_dim + dim)
  {
    case 22:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_build_geom_factor_22,
                               PalaceQFunctionRelativePath(f_build_geom_factor_22_loc),
                               &build_qf));
      break;
    case 33:
      if (coords)
      {
        PalaceCeedCall(ceed,
                       CeedQFunctionCreateInterior(
                           ceed, 1, f_build_geom_factor_coords_33,
                           PalaceQFunctionRelativePath(f_build_geom_factor_coords_33_loc),
                           &build_qf));
      }
      else
      {
        PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                                 ceed, 1, f_build_geom_factor_33,
                                 PalaceQFunctionRelativePath(f_build_geom_factor_33_loc),
                                 &build_qf));
      }
      break;
    case 21:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_build_geom_factor_21,
                               PalaceQFunctionRelativePath(f_build_geom_factor_21_loc),
                               &build_qf));
      break;
    case 31:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_build_geom_factor_31,
                               PalaceQFunctionRelativePath(f_build_geom_factor_31_loc),
                               &build_qf));
      break;
    case 32:
      PalaceCeedCall(ceed, CeedQFunctionCreateInterior(
                               ceed, 1, f_build_geom_factor_32,
                               PalaceQFunctionRelativePath(f_build_geom_factor_32_loc),
                               &build_qf));
      break;
    default:
      MFEM_ABORT("Invalid value of (dim, space_dim) = ("
                 << dim << ", " << space_dim << ") for geometry factor quadrature data!");
      build_qf = nullptr;  // Silence compiler warning
  }

  // Inputs/outputs. The quadrature point coordinates are the interpolated mesh nodes.
  PalaceCeedCall(ceed, CeedQFunctionAddInput(build_qf, "attr", 1, CEED_EVAL_INTERP));
  PalaceCeedCall(ceed, CeedQFunctionAddInput(build_qf, "q_w", 1, CEED_EVAL_WEIGHT));
  PalaceCeedCall(
      ceed, CeedQFunctionAddInput(build_qf, "grad_x", space_dim * dim, CEED_EVAL_GRAD));
  if (coords)
  {
    PalaceCeedCall(ceed, CeedQFunctionAddInput(build_qf, "x", space_dim, CEED_EVAL_INTERP));
  }
  {
    CeedInt geom_data_size;
    PalaceCeedCall(ceed,
                   CeedElemRestrictionGetNumComponents(geom_data_restr, &geom_data_size));
    MFEM_VERIFY(geom_data_size == CeedGeometryDataSize(space_dim, dim, coords),
                "Insufficient storage for geometry quadrature data!");
    PalaceCeedCall(ceed, CeedQFunctionAddOutput(build_qf, "geom_data", geom_data_size,
                                                CEED_EVAL_NONE));
  }

  // Create the operator that builds the quadrature data.
  CeedOperator build_op;
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, build_qf, nullptr, nullptr, &build_op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&build_qf));

  PalaceCeedCall(ceed,
                 CeedOperatorSetField(build_op, "attr", attr_restr, attr_basis, elem_attr));
  PalaceCeedCall(ceed, CeedOperatorSetField(build_op, "q_w", CEED_ELEMRESTRICTION_NONE,
                                            mesh_basis, CEED_VECTOR_NONE));
  PalaceCeedCall(ceed, CeedOperatorSetField(build_op, "grad_x", mesh_restr, mesh_basis,
                                            CEED_VECTOR_ACTIVE));
  if (coords)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(build_op, "x", mesh_restr, mesh_basis,
                                              CEED_VECTOR_ACTIVE));
  }
  PalaceCeedCall(ceed, CeedOperatorSetField(build_op, "geom_data", geom_data_restr,
                                            CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

  PalaceCeedCall(ceed, CeedOperatorCheckReady(build_op));

  // Compute the quadrature data for the operator.
  PalaceCeedCall(
      ceed, CeedOperatorApply(build_op, mesh_nodes, geom_data, CEED_REQUEST_IMMEDIATE));
  PalaceCeedCall(ceed, CeedOperatorDestroy(&build_op));
}

void AssembleCeedOperator(const CeedQFunctionInfo &info, void *ctx, std::size_t ctx_size,
                          Ceed ceed, CeedElemRestriction trial_restr,
                          CeedElemRestriction test_restr, CeedBasis trial_basis,
                          CeedBasis test_basis, CeedVector geom_data,
                          CeedElemRestriction geom_data_restr, CeedOperator *op)
{
  // If we are going to be assembling the quadrature data, construct the storage vector for
  // it (to be owned by the operator).
  CeedVector q_data = nullptr;
  CeedElemRestriction q_data_restr = nullptr;
  std::vector<CeedInt> qf_active_sizes;
  CeedBasis geom_basis = nullptr;
  if (info.assemble_q_data && IsStoredPerElement(ceed, geom_data_restr, trial_basis))
  {
    // The quadrature data is proportional to the quadrature weight, so compute it once per
    // element, at a single point of weight one.
    const CeedScalar one = 1.0;
    PalaceCeedCall(ceed, CeedBasisCreateH1(ceed, CEED_TOPOLOGY_LINE, 1, 1, 1, &one, nullptr,
                                           nullptr, &one, &geom_basis));
  }
  else
  {
    PalaceCeedCall(ceed, CeedBasisReferenceCopy(trial_basis, &geom_basis));
  }
  if (info.assemble_q_data)
  {
    qf_active_sizes = QuadratureDataSetup(info.trial_ops, ceed, trial_restr, trial_basis,
                                          geom_basis, &q_data, &q_data_restr);
  }

  // Create the QFunction that defines the action of the operator (or its setup).
  CeedQFunction apply_qf;
  PalaceCeedCall(ceed, CeedQFunctionCreateInterior(ceed, 1, info.apply_qf,
                                                   info.apply_qf_path.c_str(), &apply_qf));

  CeedQFunctionContext apply_ctx;
  PalaceCeedCall(ceed, CeedQFunctionContextCreate(ceed, &apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextSetData(apply_ctx, CEED_MEM_HOST,
                                                   CEED_COPY_VALUES, ctx_size, ctx));
  PalaceCeedCall(ceed, CeedQFunctionSetContext(apply_qf, apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextDestroy(&apply_ctx));

  // Inputs/outputs.
  AddQFunctionDataInput(ceed, geom_data_restr, geom_basis, apply_qf, "geom_data");
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedQFunctionAddInput(apply_qf, "q_w", 1, CEED_EVAL_WEIGHT));
  }
  MFEM_VERIFY(!(info.test_ops & EvalMode::Weight),
              "CeedOperator should not have quadrature weight output!");
  if (!info.assemble_q_data)
  {
    AddQFunctionActiveInputs(info.trial_ops, ceed, trial_basis, apply_qf);
    AddQFunctionActiveOutputs(info.test_ops, ceed, test_basis, apply_qf);
  }
  else
  {
    CeedInt q_data_size;
    PalaceCeedCall(ceed, CeedElemRestrictionGetNumComponents(q_data_restr, &q_data_size));
    PalaceCeedCall(ceed,
                   CeedQFunctionAddOutput(apply_qf, "q_data", q_data_size, CEED_EVAL_NONE));
  }

  // Create the operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  AddOperatorDataField(ceed, geom_data, geom_data_restr, geom_basis, *op, "geom_data");
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(*op, "q_w", CEED_ELEMRESTRICTION_NONE,
                                              geom_basis, CEED_VECTOR_NONE));
  }
  if (!info.assemble_q_data)
  {
    AddOperatorActiveInputFields(info.trial_ops, ceed, trial_restr, trial_basis, *op);
    AddOperatorActiveOutputFields(info.test_ops, ceed, test_restr, test_basis, *op);
  }
  else
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(*op, "q_data", q_data_restr, CEED_BASIS_NONE,
                                              CEED_VECTOR_ACTIVE));
  }

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op));
  PalaceCeedCall(ceed, CeedBasisDestroy(&geom_basis));

  // Assemble the quadrature data and create the actual operator.
  if (info.assemble_q_data)
  {
    QuadratureDataAssembly(qf_active_sizes, info, ceed, trial_restr, test_restr,
                           trial_basis, test_basis, q_data, q_data_restr, op);

    // Cleanup (these are now owned by the operator).
    PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&q_data_restr));
    PalaceCeedCall(ceed, CeedVectorDestroy(&q_data));
  }
}

void AssembleCeedInterpolator(Ceed ceed, CeedElemRestriction trial_restr,
                              CeedElemRestriction test_restr, CeedBasis interp_basis,
                              CeedOperator *op, CeedOperator *op_t)
{
  // Create the QFunction that defines the action of the operator (only an identity as
  // element dof multiplicity is handled outside of libCEED).
  CeedQFunction apply_qf, apply_qf_t;
  PalaceCeedCall(ceed, CeedQFunctionCreateIdentity(ceed, 1, CEED_EVAL_INTERP,
                                                   CEED_EVAL_NONE, &apply_qf));
  PalaceCeedCall(ceed, CeedQFunctionCreateIdentity(ceed, 1, CEED_EVAL_NONE,
                                                   CEED_EVAL_INTERP, &apply_qf_t));

  // Create the operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "input", trial_restr, interp_basis,
                                            CEED_VECTOR_ACTIVE));
  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "output", test_restr, CEED_BASIS_NONE,
                                            CEED_VECTOR_ACTIVE));

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op));

  // Create the transpose operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf_t, nullptr, nullptr, op_t));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf_t));

  PalaceCeedCall(ceed, CeedOperatorSetField(*op_t, "input", test_restr, CEED_BASIS_NONE,
                                            CEED_VECTOR_ACTIVE));
  PalaceCeedCall(ceed, CeedOperatorSetField(*op_t, "output", trial_restr, interp_basis,
                                            CEED_VECTOR_ACTIVE));

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op_t));
}

void AssembleCeedShapeIntegrator(const CeedQFunctionInfo &info, void *ctx,
                                 std::size_t ctx_size, Ceed ceed, CeedVector u,
                                 CeedVector w, CeedElemRestriction restr, CeedBasis basis,
                                 CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                                 CeedVector geom_data, CeedElemRestriction geom_data_restr,
                                 CeedOperator *op)
{
  MFEM_VERIFY(!info.assemble_q_data,
              "Shape derivative integrators do not support quadrature data assembly!");

  // Create the QFunction that defines the action of the operator.
  CeedQFunction apply_qf;
  PalaceCeedCall(ceed, CeedQFunctionCreateInterior(ceed, 1, info.apply_qf,
                                                   info.apply_qf_path.c_str(), &apply_qf));

  CeedQFunctionContext apply_ctx;
  PalaceCeedCall(ceed, CeedQFunctionContextCreate(ceed, &apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextSetData(apply_ctx, CEED_MEM_HOST,
                                                   CEED_COPY_VALUES, ctx_size, ctx));
  PalaceCeedCall(ceed, CeedQFunctionSetContext(apply_qf, apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextDestroy(&apply_ctx));

  // Inputs/outputs. "Trial" and "test" operations are those for u and w.
  AddQFunctionDataInput(ceed, geom_data_restr, basis, apply_qf, "geom_data");
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedQFunctionAddInput(apply_qf, "q_w", 1, CEED_EVAL_WEIGHT));
  }
  AddQFunctionActiveInputs(info.trial_ops, ceed, basis, apply_qf, "u");
  AddQFunctionActiveInputs(info.test_ops, ceed, basis, apply_qf, "w");
  {
    CeedInt num_comp, q_comp;
    PalaceCeedCall(ceed, CeedBasisGetNumComponents(mesh_basis, &num_comp));
    PalaceCeedCall(
        ceed, CeedBasisGetNumQuadratureComponents(mesh_basis, CEED_EVAL_GRAD, &q_comp));
    PalaceCeedCall(ceed, CeedQFunctionAddOutput(apply_qf, "grad_x", num_comp * q_comp,
                                                CEED_EVAL_GRAD));
  }

  // Create the operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  AddOperatorDataField(ceed, geom_data, geom_data_restr, basis, *op, "geom_data");
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(*op, "q_w", CEED_ELEMRESTRICTION_NONE, basis,
                                              CEED_VECTOR_NONE));
  }
  AddOperatorActiveInputFields(info.trial_ops, ceed, restr, basis, *op, "u", u);
  AddOperatorActiveInputFields(info.test_ops, ceed, restr, basis, *op, "w", w);
  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "grad_x", mesh_restr, mesh_basis,
                                            CEED_VECTOR_ACTIVE));

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op));
}

void AssembleCeedElementErrorIntegrator(
    const CeedQFunctionInfo &info, void *ctx, std::size_t ctx_size, Ceed ceed,
    CeedVector input1, CeedVector input2, CeedElemRestriction input1_restr,
    CeedElemRestriction input2_restr, CeedBasis input1_basis, CeedBasis input2_basis,
    CeedElemRestriction mesh_elem_restr, CeedVector geom_data,
    CeedElemRestriction geom_data_restr, CeedOperator *op)
{
  MFEM_VERIFY(!info.assemble_q_data,
              "Quadrature interpolator does not support quadrature data assembly!");

  // Create basis for summing contributions from all quadrature points on the element.
  CeedInt num_qpts;
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(input1_basis, &num_qpts));
  CeedBasis mesh_elem_basis;
  InitConstantLineBasis(ceed, 1, num_qpts, &mesh_elem_basis);

  // Create the QFunction that defines the action of the operator.
  CeedQFunction apply_qf;
  PalaceCeedCall(ceed, CeedQFunctionCreateInterior(ceed, 1, info.apply_qf,
                                                   info.apply_qf_path.c_str(), &apply_qf));

  CeedQFunctionContext apply_ctx;
  PalaceCeedCall(ceed, CeedQFunctionContextCreate(ceed, &apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextSetData(apply_ctx, CEED_MEM_HOST,
                                                   CEED_COPY_VALUES, ctx_size, ctx));
  PalaceCeedCall(ceed, CeedQFunctionSetContext(apply_qf, apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextDestroy(&apply_ctx));

  // Inputs/outputs. "Test" operations are the operations for the second input vector.
  AddQFunctionDataInput(ceed, geom_data_restr, input1_basis, apply_qf, "geom_data");
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedQFunctionAddInput(apply_qf, "q_w", 1, CEED_EVAL_WEIGHT));
  }
  AddQFunctionActiveInputs(info.trial_ops, ceed, input1_basis, apply_qf, "u_1");
  AddQFunctionActiveInputs(info.test_ops, ceed, input2_basis, apply_qf, "u_2");
  PalaceCeedCall(ceed, CeedQFunctionAddOutput(apply_qf, "v", 1, CEED_EVAL_INTERP));

  // Create the operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  AddOperatorDataField(ceed, geom_data, geom_data_restr, input1_basis, *op, "geom_data");
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(*op, "q_w", CEED_ELEMRESTRICTION_NONE,
                                              input1_basis, CEED_VECTOR_NONE));
  }
  AddOperatorActiveInputFields(info.trial_ops, ceed, input1_restr, input1_basis, *op, "u_1",
                               input1);
  AddOperatorActiveInputFields(info.test_ops, ceed, input2_restr, input2_basis, *op, "u_2",
                               input2);
  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "v", mesh_elem_restr, mesh_elem_basis,
                                            CEED_VECTOR_ACTIVE));

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op));

  // Cleanup (this is now owned by the operator).
  PalaceCeedCall(ceed, CeedBasisDestroy(&mesh_elem_basis));
}

void AssembleCeedElementErrorIntegrator(const CeedQFunctionInfo &info, void *ctx,
                                        std::size_t ctx_size, Ceed ceed,
                                        const std::vector<CeedErrorIntegratorInput> &inputs,
                                        CeedElemRestriction mesh_elem_restr,
                                        CeedVector geom_data,
                                        CeedElemRestriction geom_data_restr,
                                        CeedOperator *op, CeedQFunctionContext *ctx_out)
{
  MFEM_VERIFY(!info.assemble_q_data,
              "Quadrature interpolator does not support quadrature data assembly!");
  MFEM_VERIFY(!inputs.empty(), "Element error integrator requires an input!");

  // Basis summing the contributions of all quadrature points on the element.
  CeedInt num_qpts;
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(inputs[0].basis, &num_qpts));
  CeedBasis mesh_elem_basis;
  InitConstantLineBasis(ceed, 1, num_qpts, &mesh_elem_basis);

  CeedQFunction apply_qf;
  PalaceCeedCall(ceed, CeedQFunctionCreateInterior(ceed, 1, info.apply_qf,
                                                   info.apply_qf_path.c_str(), &apply_qf));
  CeedQFunctionContext apply_ctx;
  PalaceCeedCall(ceed, CeedQFunctionContextCreate(ceed, &apply_ctx));
  PalaceCeedCall(ceed, CeedQFunctionContextSetData(apply_ctx, CEED_MEM_HOST,
                                                   CEED_COPY_VALUES, ctx_size, ctx));
  PalaceCeedCall(ceed, CeedQFunctionSetContext(apply_qf, apply_ctx));
  if (ctx_out)
  {
    *ctx_out = apply_ctx;
  }
  else
  {
    PalaceCeedCall(ceed, CeedQFunctionContextDestroy(&apply_ctx));
  }

  AddQFunctionDataInput(ceed, geom_data_restr, inputs[0].basis, apply_qf, "geom_data");
  MFEM_VERIFY(!(info.trial_ops & EvalMode::Weight),
              "Element error integrator does not support quadrature weight inputs!");
  for (std::size_t k = 0; k < inputs.size(); k++)
  {
    AddQFunctionActiveInputs(info.trial_ops, ceed, inputs[k].basis, apply_qf,
                             "u_" + std::to_string(k + 1));
  }
  PalaceCeedCall(ceed, CeedQFunctionAddOutput(apply_qf, "v", 1, CEED_EVAL_INTERP));

  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  AddOperatorDataField(ceed, geom_data, geom_data_restr, inputs[0].basis, *op, "geom_data");
  for (std::size_t k = 0; k < inputs.size(); k++)
  {
    AddOperatorActiveInputFields(info.trial_ops, ceed, inputs[k].restr, inputs[k].basis,
                                 *op, "u_" + std::to_string(k + 1), inputs[k].vec);
  }
  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "v", mesh_elem_restr, mesh_elem_basis,
                                            CEED_VECTOR_ACTIVE));

  PalaceCeedCall(ceed, CeedOperatorCheckReady(*op));
  PalaceCeedCall(ceed, CeedBasisDestroy(&mesh_elem_basis));
}

}  // namespace palace::ceed
