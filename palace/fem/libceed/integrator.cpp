// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "integrator.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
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

bool AssembleAllQuadratureData()
{
  // The CPU backends gather a copy of every passive input of an operator (geometry factors
  // or quadrature data) into their element layout, so operators reading the smaller
  // quadrature data (stored once per element where possible) use less memory.
  return !mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
}

bool UsePerElementQuadratureData()
{
  // GPU backends read passive inputs in their own layout instead of copying them per
  // operator, so per-element storage would only add the expansion to the points there.
  return !mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
}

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

std::vector<CeedInt> QuadratureDataSetup(unsigned int ops, Ceed ceed,
                                         CeedElemRestriction restr, CeedBasis basis,
                                         CeedVector *q_data,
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
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(basis, &num_qpts));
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

// Quadrature data which is the same at all points of each element up to the quadrature
// weight (affine elements with elementwise constant coefficients) is stored once per
// element and expanded to the points at application time by a basis with one node whose
// interpolation values are the weights. Otherwise the per-point data is kept. Besides the
// storage of the vector, this also avoids the copy of it which CPU backends gather per
// operator into their element layout. Returns false if any element of the local subset
// varies between points (or on GPU backends, see UsePerElementQuadratureData).
bool CompressQuadratureData(Ceed ceed, CeedBasis basis, CeedVector q_data,
                            CeedElemRestriction q_data_restr, CeedVector *qe_data,
                            CeedElemRestriction *qe_restr, CeedBasis *qe_basis)
{
  if (!UsePerElementQuadratureData())
  {
    return false;
  }
  CeedInt num_elem, num_qpts, num_comp, layout[3];
  PalaceCeedCall(ceed, CeedElemRestrictionGetNumElements(q_data_restr, &num_elem));
  PalaceCeedCall(ceed, CeedElemRestrictionGetElementSize(q_data_restr, &num_qpts));
  PalaceCeedCall(ceed, CeedElemRestrictionGetNumComponents(q_data_restr, &num_comp));
  PalaceCeedCall(ceed, CeedElemRestrictionGetLLayout(q_data_restr, layout));
  // Tensor-product bases only store the one-dimensional weights (and their elements are
  // rarely affine).
  bool is_tensor;
  PalaceCeedCall(ceed, CeedBasisIsTensor(basis, &is_tensor));
  if (is_tensor)
  {
    return false;
  }
  CeedInt basis_num_qpts;
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(basis, &basis_num_qpts));
  const CeedScalar *qw = nullptr;
  PalaceCeedCall(ceed, CeedBasisGetQWeights(basis, &qw));
  if (num_elem == 0 || basis_num_qpts != num_qpts || !qw)
  {
    return false;
  }
  CeedInt q0 = 0;
  for (CeedInt q = 1; q < num_qpts; q++)
  {
    if (std::abs(qw[q]) > std::abs(qw[q0]))
    {
      q0 = q;
    }
  }
  if (qw[q0] == 0.0)
  {
    return false;
  }

  // Check every element: the data at each point must be the weight times the data at the
  // reference point (or the same at all points, for data without the weight), to rounding.
  constexpr double tol = 1.0e-11;
  const CeedScalar *qd;
  PalaceCeedCall(ceed, CeedVectorGetArrayRead(q_data, CEED_MEM_HOST, &qd));
  auto Check = [&](bool weighted)
  {
    for (CeedInt e = 0; e < num_elem; e++)
    {
      const CeedScalar *qde = qd + static_cast<std::ptrdiff_t>(e) * layout[2];
      double emax = 0.0;
      for (CeedInt c = 0; c < num_comp; c++)
      {
        for (CeedInt q = 0; q < num_qpts; q++)
        {
          emax = std::max(emax, std::abs(qde[c * layout[1] + q * layout[0]]));
        }
      }
      for (CeedInt c = 0; c < num_comp; c++)
      {
        const CeedScalar d =
            qde[c * layout[1] + q0 * layout[0]] / (weighted ? qw[q0] : 1.0);
        for (CeedInt q = 0; q < num_qpts; q++)
        {
          const CeedScalar s = weighted ? qw[q] : 1.0;
          if (std::abs(qde[c * layout[1] + q * layout[0]] - s * d) >
              tol * emax * std::max(std::abs(s), 1.0))
          {
            return false;
          }
        }
      }
    }
    return true;
  };
  const bool weighted = Check(true);
  const bool constant = !weighted && Check(false);
  if (!weighted && !constant)
  {
    PalaceCeedCall(ceed, CeedVectorRestoreArrayRead(q_data, &qd));
    return false;
  }

  // Per-element data: layout [element][component].
  const CeedSize length = static_cast<CeedSize>(num_elem) * num_comp;
  PalaceCeedCall(ceed, CeedVectorCreate(ceed, length, qe_data));
  CeedScalar *qe;
  PalaceCeedCall(ceed, CeedVectorGetArrayWrite(*qe_data, CEED_MEM_HOST, &qe));
  for (CeedInt e = 0; e < num_elem; e++)
  {
    const CeedScalar *qde = qd + static_cast<std::ptrdiff_t>(e) * layout[2];
    for (CeedInt c = 0; c < num_comp; c++)
    {
      qe[static_cast<std::ptrdiff_t>(e) * num_comp + c] =
          qde[c * layout[1] + q0 * layout[0]] / (weighted ? qw[q0] : 1.0);
    }
  }
  PalaceCeedCall(ceed, CeedVectorRestoreArray(*qe_data, &qe));
  PalaceCeedCall(ceed, CeedVectorRestoreArrayRead(q_data, &qd));
  const CeedInt strides[3] = {1, 1, num_comp};
  PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(ceed, num_elem, 1, num_comp, length,
                                                        strides, qe_restr));
  std::vector<CeedScalar> B(num_qpts), G(num_qpts, 0.0), qX(num_qpts, 0.0),
      qW(num_qpts, 0.0);
  for (CeedInt q = 0; q < num_qpts; q++)
  {
    B[q] = weighted ? qw[q] : 1.0;
  }
  PalaceCeedCall(ceed,
                 CeedBasisCreateH1(ceed, CEED_TOPOLOGY_LINE, num_comp, 1, num_qpts,
                                   B.data(), G.data(), qX.data(), qW.data(), qe_basis));
  return true;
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
  CeedVector qe_data = nullptr;
  CeedElemRestriction qe_restr = nullptr;
  CeedBasis qe_basis = nullptr;
  const bool per_elem = CompressQuadratureData(ceed, trial_basis, q_data, q_data_restr,
                                               &qe_data, &qe_restr, &qe_basis);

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
  {
    CeedInt q_data_size;
    PalaceCeedCall(ceed, CeedElemRestrictionGetNumComponents(q_data_restr, &q_data_size));
    PalaceCeedCall(ceed,
                   CeedQFunctionAddInput(apply_qf, "q_data", q_data_size,
                                         per_elem ? CEED_EVAL_INTERP : CEED_EVAL_NONE));
  }
  AddQFunctionActiveInputs(info.trial_ops, ceed, trial_basis, apply_qf);
  AddQFunctionActiveOutputs(info.test_ops, ceed, test_basis, apply_qf);

  // Create the actual operator.
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, apply_qf, nullptr, nullptr, op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&apply_qf));

  if (per_elem)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(*op, "q_data", qe_restr, qe_basis, qe_data));
    PalaceCeedCall(ceed, CeedVectorDestroy(&qe_data));
    PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&qe_restr));
    PalaceCeedCall(ceed, CeedBasisDestroy(&qe_basis));
  }
  else
  {
    PalaceCeedCall(
        ceed, CeedOperatorSetField(*op, "q_data", q_data_restr, CEED_BASIS_NONE, q_data));
  }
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
  if (info.assemble_q_data)
  {
    qf_active_sizes = QuadratureDataSetup(info.trial_ops, ceed, trial_restr, trial_basis,
                                          &q_data, &q_data_restr);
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
  {
    CeedInt geom_data_size;
    PalaceCeedCall(ceed,
                   CeedElemRestrictionGetNumComponents(geom_data_restr, &geom_data_size));
    PalaceCeedCall(
        ceed, CeedQFunctionAddInput(apply_qf, "geom_data", geom_data_size, CEED_EVAL_NONE));
  }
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

  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "geom_data", geom_data_restr,
                                            CEED_BASIS_NONE, geom_data));
  if (info.trial_ops & EvalMode::Weight)
  {
    PalaceCeedCall(ceed, CeedOperatorSetField(*op, "q_w", CEED_ELEMRESTRICTION_NONE,
                                              trial_basis, CEED_VECTOR_NONE));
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
  {
    CeedInt geom_data_size;
    PalaceCeedCall(ceed,
                   CeedElemRestrictionGetNumComponents(geom_data_restr, &geom_data_size));
    PalaceCeedCall(
        ceed, CeedQFunctionAddInput(apply_qf, "geom_data", geom_data_size, CEED_EVAL_NONE));
  }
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

  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "geom_data", geom_data_restr,
                                            CEED_BASIS_NONE, geom_data));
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

  {
    CeedInt geom_data_size;
    PalaceCeedCall(ceed,
                   CeedElemRestrictionGetNumComponents(geom_data_restr, &geom_data_size));
    PalaceCeedCall(
        ceed, CeedQFunctionAddInput(apply_qf, "geom_data", geom_data_size, CEED_EVAL_NONE));
  }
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

  PalaceCeedCall(ceed, CeedOperatorSetField(*op, "geom_data", geom_data_restr,
                                            CEED_BASIS_NONE, geom_data));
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
