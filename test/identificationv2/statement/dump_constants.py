# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2: THE CONSTANTS OF THE PINNED STATEMENT as a json (design note 5.3 (i)). Imports the
pinned file (classify_r10a_i.py, with classify_r6_i.py and guard_r19i.py beside it) and writes its P_DEFAULT (every
key, the measurement options of 3.3 among them), its module constants (R, PHI_TIE_DEG, NODE_NOISE_UM, PHI_NOISE, L0,
the arc-length table _LA / _LR) and SEAM_BITS, each float as float.hex (binary64 bit for bit) beside its repr, and the
sha256 of the three files. The C++ table identificationv2statementconstants.hpp is compared with it member by member.
  python dump_constants.py <proofs dir> <out.json> [<kernel-cases.json>]
(the second file: the pinned file's shared kernels on a fixed loop and open chain, for the kernels' unit cases)
Not run by CTest; numpy (the pinned file's own import)."""
import hashlib
import json
import os
import sys


def _val(v):
    """a json form that keeps every bit: floats as hex, tuples and dicts element by element."""
    if isinstance(v, bool) or v is None or isinstance(v, str):
        return v
    if isinstance(v, int):
        return {"int": v}
    if isinstance(v, float):
        return {"hex": v.hex(), "repr": repr(v)}
    if isinstance(v, dict):
        return {k: _val(v[k]) for k in sorted(v)}
    if isinstance(v, (tuple, list)):
        return [_val(x) for x in v]
    return [_val(float(x)) for x in v]   # a numpy array of floats


def kernel_cases(S):
    """the pinned file's own shared kernels on a fixed loop and a fixed open chain (statement um, R = 1.9): HatSum,
    _f_io, _f_hat, _f_lin, _f_run, _f_at_max, _components, _comps_on, _hull_gap, _dist_to, _bspline_cdf."""
    import numpy as np
    G, out = S._G, {}
    for name, closed in (("loop", True), ("open", False)):
        k = np.arange(13.0)
        th = 2 * np.pi * k / 13 + 0.05 * np.sin(3 * k)
        P = np.c_[(6.0 + 0.4 * np.cos(5 * k)) * np.cos(th), (6.0 + 0.4 * np.cos(5 * k)) * np.sin(th)] + 1234.5
        if not closed:
            P = P[:10]
        G.begin([dict(P=P)])
        P_in = P.copy()
        P, s, c, T, phi = S._prep(P, closed, 1e-4 * S.R)
        Fi, Fo = S._f_io(c, closed, len(P))
        h, q = 0.25 * S.R, np.linspace(-1.0, T + 1.0, 29)
        u, du = 1.0 + 0.1 * np.cos(s), np.abs(0.1 * np.sin(s))
        mask = np.abs(phi) > np.median(np.abs(phi))
        out[name] = dict(
            X=G.STATE["X"], P=P.ravel(), s=s, c=c, T=T, phi=phi, Fi=Fi, Fo=Fo, h=h, q=q, u=u, du=du, mask=mask.astype(int),
            hat=S.HatSum(s, phi, h, closed, T)(q), f_hat=S._f_hat(s, np.abs(phi), u, du, Fi, Fo, h, closed, T, q),
            f_lin=S._f_lin(u, np.abs(phi), Fi, Fo, closed, du), f_run_one=S._f_run([2, 3, 4], Fi, Fo, closed),
            f_run_wrap=S._f_run([0, 1, len(P) - 1], Fi, Fo, closed), f_run_gaps=S._f_run([1, 3, 4], Fi, Fo, closed),
            f_at_max=S._f_at_max(np.abs(phi), Fi + Fo, "A"), comps=[list(map(int, r[:2])) + [bool(r[2])] for r in
                                                                 S._components(mask, closed)],
            comps_on=[[int(r[0]), int(r[1]), r[2], r[3]] for r in S._comps_on(s, mask, T, closed)],
            hull_gap=[S._hull_gap((1.0, 3.0), (y0, y0 + 2.0), T, closed) for y0 in (2.0, 5.0, T - 1.5, T + 4.0)],
            dist_to=S._dist_to(q, np.array([0.5, T - 0.25, 7.0]), T, closed),
            cdf=S._bspline_cdf(q - 3.0, h / np.sqrt(2.0)), P_in=P_in.ravel())
        e, w = out[name], np.where(mask, 0.05, 0.0)
        a, b = (T - 2.0, T + 1.0) if closed else (1.0, 4.0)
        span, own = S.in_span(s, T, closed, a, b), S.owned(s, T, closed, a, b, True)
        cw = (0.1 + 0.01 * np.arange(len(s)), 0.2 * np.ones(len(s)))
        f, cen = S.cell_frac(s, cw, T, closed, 1.0, 5.0, mask)
        e.update(w=w, conc=S.conc_sum(s, phi, w, 2 * S.R, closed, T)(q), plateau=S.plateau(s, T, closed, 1.0, 3.0, 2 * S.R),
                 span_ab=[a, b], span=span[0].astype(int), span_pos=span[1], own=own[0].astype(int), cw=list(cw),
                 cell_f=f, cell_cen=cen)
    p = dict(S.P_DEFAULT, metal_left=True)
    near = [(8.1, 185.0, 0.3, 1e-3, 1e-3), (8.0 * 1.25 + 1e-9, 150.0, 0.2, None, None), (4.0, 205.0, 0.36, 2.0, 0.5)]
    out["near"] = [list(x) + [S.C6._near(p, *x)] for x in near]
    K = lambda kind, th, L, F: dict(kind=kind, theta=th, L=L, F_theta=F)
    tails = [[K("V", 88.0, 0.1, 1e-3)], [K("V", -44.0, 0.1, 1e-3)], [K("V", -91.0, 0.1, 1e-3)], [K("V", 60.0, 0.1, 0.0)],
             [K("F", 50.0, 2.0, 1e-3), K("F", 40.0, 1.8, 1e-3)], [K("F", 90.0, 1.0, 0.0)], [K("V", 30.0, 0.1, 0.0),
                                                                                          K("F", 20.0, 3.0, 0.0)]]
    out["tail"] = [dict(keys=k, cls=S.tail_class(k, p)) for k in tails]
    return out


def main(proofs, out, cases=None):
    os.environ.pop("GUARD19H_RECORD", None)
    sys.path.insert(0, proofs)
    import classify_r10a_i as S
    files = ("classify_r10a_i.py", "classify_r6_i.py", "guard_r19i.py")
    doc = dict(sha256={f: hashlib.sha256(open(os.path.join(proofs, f), "rb").read()).hexdigest() for f in files},
               P_DEFAULT=_val(S.P_DEFAULT), SEAM_BITS=_val(S.SEAM_BITS),
               module={k: _val(getattr(S, k)) for k in ("R", "PHI_TIE_DEG", "NODE_NOISE_UM", "PHI_NOISE", "L0")},
               LA=_val(S._LA), LR=_val(S._LR), guard=dict(R=_val(S._G.R), EPS=_val(S._G.EPS), ELL_A=_val(S._G.ELL_A)))
    with open(out + ".tmp", "w") as f:
        json.dump(doc, f, indent=1, sort_keys=True)
        f.write("\n")
    os.replace(out + ".tmp", out)
    print("%s: %d keys of P_DEFAULT, %d seam bits, %d arc-length rows" % (
        out, len(S.P_DEFAULT), len(S.SEAM_BITS), len(S._LA)))
    if cases:
        doc = dict(sha256=doc["sha256"], cases=_val(kernel_cases(S)))
        with open(cases + ".tmp", "w") as f:
            json.dump(doc, f, indent=1, sort_keys=True)
            f.write("\n")
        os.replace(cases + ".tmp", cases)
        print("%s: the shared kernels on a loop and an open chain" % cases)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
