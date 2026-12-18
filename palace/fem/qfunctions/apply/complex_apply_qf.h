// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LIBCEED_COMPLEX_APPLY_QF_H
#define PALACE_LIBCEED_COMPLEX_APPLY_QF_H

// H(curl)/H(div) fields and H1 gradients have layout [physical component][real/imag
// component][Q].
// Retain separate passive QData fields, including their original restrictions, so
// coefficient updates and backend-specific QData layouts remain valid.
CEED_QFUNCTION(f_apply_complex_3)(void *, CeedInt Q, const CeedScalar *const *in,
                                  CeedScalar *const *out)
{
  const CeedScalar *__restrict__ qr = in[0], *__restrict__ qi = in[1],
                                 *__restrict__ u = in[2];
  CeedScalar *__restrict__ v = out[0];
  CeedPragmaSIMD for (CeedInt q = 0; q < Q; q++)
  {
    for (CeedInt r = 0; r < 3; r++)
    {
      CeedScalar vr = 0.0, vi = 0.0;
      for (CeedInt c = 0; c < 3; c++)
      {
        const CeedScalar ar = qr[q + (r + 3 * c) * Q];
        const CeedScalar ai = qi[q + (r + 3 * c) * Q];
        const CeedScalar ur = u[q + (2 * c) * Q];
        const CeedScalar ui = u[q + (2 * c + 1) * Q];
        vr += ar * ur - ai * ui;
        vi += ai * ur + ar * ui;
      }
      v[q + (2 * r) * Q] = vr;
      v[q + (2 * r + 1) * Q] = vi;
    }
  }
  return 0;
}

// Real f_apply_33: interpolation tensor first, curl tensor second.
// Imaginary f_apply_3: interpolation tensor only.
CEED_QFUNCTION(f_apply_complex_33)(void *ctx, CeedInt Q, const CeedScalar *const *in,
                                   CeedScalar *const *out)
{
  f_apply_complex_3(ctx, Q, in, out);
  const CeedScalar *__restrict__ qd = in[0] + 9 * Q, *__restrict__ u = in[3];
  CeedScalar *__restrict__ v = out[1];
  CeedPragmaSIMD for (CeedInt q = 0; q < Q; q++)
  {
    for (CeedInt r = 0; r < 3; r++)
    {
      for (CeedInt c = 0; c < 2; c++)
      {
        v[q + (2 * r + c) * Q] = qd[q + (r + 0) * Q] * u[q + (0 + c) * Q] +
                                 qd[q + (r + 3) * Q] * u[q + (2 + c) * Q] +
                                 qd[q + (r + 6) * Q] * u[q + (4 + c) * Q];
      }
    }
  }
  return 0;
}

// Real leaves without a partner in the imaginary part: the real QData acts on both the real
// and the imaginary coefficient blocks. The arithmetic per component matches f_apply_3 and
// f_apply_33.
CEED_QFUNCTION(f_apply_real_3)(void *, CeedInt Q, const CeedScalar *const *in,
                               CeedScalar *const *out)
{
  const CeedScalar *__restrict__ qd = in[0], *__restrict__ u = in[1];
  CeedScalar *__restrict__ v = out[0];
  CeedPragmaSIMD for (CeedInt q = 0; q < Q; q++)
  {
    for (CeedInt r = 0; r < 3; r++)
    {
      for (CeedInt c = 0; c < 2; c++)
      {
        v[q + (2 * r + c) * Q] = qd[q + (r + 0) * Q] * u[q + (0 + c) * Q] +
                                 qd[q + (r + 3) * Q] * u[q + (2 + c) * Q] +
                                 qd[q + (r + 6) * Q] * u[q + (4 + c) * Q];
      }
    }
  }
  return 0;
}

// Interpolation tensor first, curl tensor second.
CEED_QFUNCTION(f_apply_real_33)(void *ctx, CeedInt Q, const CeedScalar *const *in,
                                CeedScalar *const *out)
{
  f_apply_real_3(ctx, Q, in, out);
  const CeedScalar *in_curl[2] = {in[0] + 9 * Q, in[2]};
  CeedScalar *out_curl[1] = {out[1]};
  f_apply_real_3(ctx, Q, in_curl, out_curl);
  return 0;
}


// Symmetric variants of the packed kernels. They read only the six independent entries of
// each symmetric 3x3 QData tensor, with the layout of the dense QData unchanged.
CEED_QFUNCTION(f_apply_complex_sym_3)(void *, CeedInt Q, const CeedScalar *const *in,
                                      CeedScalar *const *out)
{
  const CeedScalar *__restrict__ qr = in[0], *__restrict__ qi = in[1],
                                 *__restrict__ u = in[2];
  CeedScalar *__restrict__ v = out[0];
  CeedPragmaSIMD for (CeedInt q = 0; q < Q; q++)
  {
    const CeedScalar ar00 = qr[q + 0 * Q], ar01 = qr[q + 1 * Q], ar02 = qr[q + 2 * Q],
                     ar11 = qr[q + 4 * Q], ar12 = qr[q + 5 * Q], ar22 = qr[q + 8 * Q];
    const CeedScalar ai00 = qi[q + 0 * Q], ai01 = qi[q + 1 * Q], ai02 = qi[q + 2 * Q],
                     ai11 = qi[q + 4 * Q], ai12 = qi[q + 5 * Q], ai22 = qi[q + 8 * Q];
    const CeedScalar ur0 = u[q + 0 * Q], ui0 = u[q + 1 * Q], ur1 = u[q + 2 * Q],
                     ui1 = u[q + 3 * Q], ur2 = u[q + 4 * Q], ui2 = u[q + 5 * Q];
    v[q + 0 * Q] = (ar00 * ur0 + ar01 * ur1 + ar02 * ur2) -
                   (ai00 * ui0 + ai01 * ui1 + ai02 * ui2);
    v[q + 1 * Q] = (ai00 * ur0 + ai01 * ur1 + ai02 * ur2) +
                   (ar00 * ui0 + ar01 * ui1 + ar02 * ui2);
    v[q + 2 * Q] = (ar01 * ur0 + ar11 * ur1 + ar12 * ur2) -
                   (ai01 * ui0 + ai11 * ui1 + ai12 * ui2);
    v[q + 3 * Q] = (ai01 * ur0 + ai11 * ur1 + ai12 * ur2) +
                   (ar01 * ui0 + ar11 * ui1 + ar12 * ui2);
    v[q + 4 * Q] = (ar02 * ur0 + ar12 * ur1 + ar22 * ur2) -
                   (ai02 * ui0 + ai12 * ui1 + ai22 * ui2);
    v[q + 5 * Q] = (ai02 * ur0 + ai12 * ur1 + ai22 * ur2) +
                   (ar02 * ui0 + ar12 * ui1 + ar22 * ui2);
  }
  return 0;
}

// Symmetric real tensor acting on the six-component complex vector field.
CEED_QFUNCTION(f_apply_sym_3)(void *, CeedInt Q, const CeedScalar *const *in,
                              CeedScalar *const *out)
{
  const CeedScalar *__restrict__ qd = in[0], *__restrict__ u = in[1];
  CeedScalar *__restrict__ v = out[0];
  CeedPragmaSIMD for (CeedInt q = 0; q < Q; q++)
  {
    const CeedScalar a00 = qd[q + 0 * Q], a01 = qd[q + 1 * Q], a02 = qd[q + 2 * Q],
                     a11 = qd[q + 4 * Q], a12 = qd[q + 5 * Q], a22 = qd[q + 8 * Q];
    for (CeedInt c = 0; c < 2; c++)
    {
      const CeedScalar u0 = u[q + (0 + c) * Q], u1 = u[q + (2 + c) * Q],
                       u2 = u[q + (4 + c) * Q];
      v[q + (0 + c) * Q] = a00 * u0 + a01 * u1 + a02 * u2;
      v[q + (2 + c) * Q] = a01 * u0 + a11 * u1 + a12 * u2;
      v[q + (4 + c) * Q] = a02 * u0 + a12 * u1 + a22 * u2;
    }
  }
  return 0;
}

CEED_QFUNCTION(f_apply_complex_sym_33)(void *ctx, CeedInt Q,
                                       const CeedScalar *const *in,
                                       CeedScalar *const *out)
{
  f_apply_complex_sym_3(ctx, Q, in, out);
  const CeedScalar *in_curl[2] = {in[0] + 9 * Q, in[3]};
  CeedScalar *out_curl[1] = {out[1]};
  f_apply_sym_3(ctx, Q, in_curl, out_curl);
  return 0;
}

CEED_QFUNCTION(f_apply_real_sym_3)(void *ctx, CeedInt Q, const CeedScalar *const *in,
                                   CeedScalar *const *out)
{
  return f_apply_sym_3(ctx, Q, in, out);
}

CEED_QFUNCTION(f_apply_real_sym_33)(void *ctx, CeedInt Q, const CeedScalar *const *in,
                                    CeedScalar *const *out)
{
  f_apply_sym_3(ctx, Q, in, out);
  const CeedScalar *in_curl[2] = {in[0] + 9 * Q, in[2]};
  CeedScalar *out_curl[1] = {out[1]};
  f_apply_sym_3(ctx, Q, in_curl, out_curl);
  return 0;
}

#endif  // PALACE_LIBCEED_COMPLEX_APPLY_QF_H
