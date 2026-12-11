// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "interfacegram.hpp"

#include <algorithm>
#include <cstring>
#include <vector>

namespace palace
{

void ElementVectorShapeCache::GetVectorValue(const mfem::ParGridFunction &U,
                                             mfem::ElementTransformation &T,
                                             mfem::Vector &val)
{
  const mfem::IntegrationPoint &ip = T.GetIntPoint();
  if (T.ElementType != mfem::ElementTransformation::ELEMENT)
  {
    U.GetVectorValue(T, ip, val);
    return;
  }
  const mfem::ParFiniteElementSpace &fespace = *U.ParFESpace();
  const int neighbor = T.ElementNo - fespace.GetParMesh()->GetNE();
  const mfem::FiniteElement *fe =
      (neighbor < 0) ? fespace.GetFE(T.ElementNo) : fespace.GetFaceNbrFE(neighbor);
  if (fe->GetRangeType() != mfem::FiniteElement::VECTOR)
  {
    U.GetVectorValue(T, ip, val);
    return;
  }

  // The shapes of (space, element, point): reused when held, else computed as MFEM does
  // (a zeroed matrix of dof x max(space dimension, range dimension), then CalcVShape).
  const double point[3] = {ip.x, ip.y, ip.z};
  const Slot *slot = nullptr;
  for (const auto &s : slots)
  {
    if (s.fespace == &fespace && s.element == T.ElementNo &&
        std::memcmp(s.point, point, sizeof(point)) == 0)
    {
      slot = &s;
      break;
    }
  }
  if (slot)
  {
    reused++;
  }
  else
  {
    Slot &s = slots[next];
    next = (next + 1) % slots.size();
    s.fespace = &fespace;
    s.element = T.ElementNo;
    std::memcpy(s.point, point, sizeof(point));
    const int vdim = std::max(fespace.GetMesh()->SpaceDimension(), fe->GetRangeDim());
    s.shape.SetSize(fe->GetDof(), vdim);
    s.shape = 0.0;
    fe->CalcVShape(T, s.shape);
    computed++;
    slot = &s;
  }

  // The rest of MFEM's evaluation: the element's (or the face neighbour's) dofs of U and
  // their transformation, gathered once for the samples of the element, then the shapes'
  // transposed product.
  const std::size_t number =
      field_numbers.try_emplace(&U, field_numbers.size()).first->second;
  LocalData *local = nullptr;
  for (auto &l : local_data)
  {
    if (l.fespace == &fespace && l.element == T.ElementNo)
    {
      local = &l;
      break;
    }
  }
  if (!local)
  {
    local = &local_data[next_local];
    next_local = (next_local + 1) % local_data.size();
    local->fespace = &fespace;
    local->element = T.ElementNo;
    std::fill(local->held.begin(), local->held.end(), 0);
  }
  if (local->data.size() <= number)
  {
    local->data.resize(number + 1);
    local->held.resize(number + 1, 0);
  }
  mfem::Vector &loc_data = local->data[number];
  if (local->held[number])
  {
    gathered_reused++;
  }
  else
  {
    mfem::Array<int> vdofs;
    mfem::DofTransformation doftrans;
    if (neighbor < 0)
    {
      fespace.GetElementVDofs(T.ElementNo, vdofs, doftrans);
      U.GetSubVector(vdofs, loc_data);
    }
    else
    {
      fespace.GetFaceNbrElementVDofs(neighbor, vdofs, doftrans);
      U.FaceNbrData().GetSubVector(vdofs, loc_data);
    }
    doftrans.InvTransformPrimal(loc_data);
    local->held[number] = 1;
    gathered++;
  }
  val.SetSize(slot->shape.Width());
  slot->shape.MultTranspose(loc_data, val);
}

void AddMultAAtByColumns(const mfem::DenseMatrix &A, mfem::DenseMatrix &AAt)
{
  const int n = A.Height(), m = A.Width();
  MFEM_VERIFY(AAt.Height() == n && AAt.Width() == n,
              "AddMultAAtByColumns needs a square result of the height of A!");
  // D(i, j), j <= i, row-major: the sums d of MFEM's loop, each starting at zero.
  std::vector<double> D(static_cast<std::size_t>(n) * n, 0.0);
  const double *data = A.Data();
  int k = 0;
  for (; k + 4 <= m; k += 4)
  {
    const double *c0 = data + static_cast<std::size_t>(k) * n;
    const double *c1 = c0 + n, *c2 = c1 + n, *c3 = c2 + n;
    for (int i = 0; i < n; i++)
    {
      const double a0 = c0[i], a1 = c1[i], a2 = c2[i], a3 = c3[i];
      double *Di = D.data() + static_cast<std::size_t>(i) * n;
      for (int j = 0; j <= i; j++)
      {
        double d = Di[j];
        d += a0 * c0[j];
        d += a1 * c1[j];
        d += a2 * c2[j];
        d += a3 * c3[j];
        Di[j] = d;
      }
    }
  }
  for (; k < m; k++)
  {
    const double *c0 = data + static_cast<std::size_t>(k) * n;
    for (int i = 0; i < n; i++)
    {
      const double a0 = c0[i];
      double *Di = D.data() + static_cast<std::size_t>(i) * n;
      for (int j = 0; j <= i; j++)
      {
        Di[j] += a0 * c0[j];
      }
    }
  }
  for (int i = 0; i < n; i++)
  {
    const double *Di = D.data() + static_cast<std::size_t>(i) * n;
    for (int j = 0; j < i; j++)
    {
      AAt(i, j) += Di[j];
      AAt(j, i) += Di[j];
    }
    AAt(i, i) += Di[i];
  }
}

}  // namespace palace
