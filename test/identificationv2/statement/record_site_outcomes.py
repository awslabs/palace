# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2: THE GUARD'S PER-SITE OUTCOMES ON THE RECORD'S VALUE SETS (design note 6.5 (c), 10.2 G9;
the C++ guard's replay test reads them). Runs the pinned statement (round 19i: classify_r10a_i through guard_r19i,
GUARD19H_MODE=pin) on a gated set's families as the harness builds them (SUITE_INPUT_FILTER=exact-r19e,
SUITE_INPUT_WRITE=full-r19f; main readings, rm=False), and records, per call string, guarded calls with their inputs,
the guard's domain X and the pinned output; each call is also evaluated with the file's own comparisons (mode off), and
the calls whose pinned answer differs from the plain one are kept first. Per site at most CAP calls; element-wise
operands sliced to their first SLICE elements (argmin0 by its points, sort_by whole). One json line per call, every float
as float.hex; a last line with the counts per site.
  python record_site_outcomes.py <identv2 lane> <set> <out.jsonl> [CAP=24] [SLICE=48] [--only=fam1,fam2]
Not run by CTest; numpy (the pinned file's own import)."""
import json
import os
import sys

import numpy as np

ONLY = next((a[7:].split(",") for a in sys.argv if a.startswith("--only=")), None)   # some families of the set only
ARGS = [a for a in sys.argv if not a.startswith("--only=")]
L, SET, OUT = ARGS[1:4]
CAP = int(ARGS[4]) if len(ARGS) > 4 else 24
SLICE = int(ARGS[5]) if len(ARGS) > 5 else 48
FAMS = dict(main="families", map="families_r12", att="families_r13", r16="families_r16")
os.environ.update(SUITE_P2_FORM="r19i", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                  SUITE_FAMILIES=FAMS[SET], GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
os.environ.pop("GUARD19H_RECORD", None)
sys.path[:0] = [L + "/curve-suite", L + "/proofs"]
import guard_r19i as G  # noqa: E402
import harness as H  # noqa: E402

KEPT, SEEN = {}, {}


def enc(v):
    """a json form that keeps every bit: floats as hex, arrays flattened with their shape."""
    if v is None or isinstance(v, (bool, np.bool_, str)):
        return v if not isinstance(v, np.bool_) else bool(v)
    if isinstance(v, (int, np.integer)):
        return {"int": int(v)}
    if isinstance(v, (float, np.floating)):
        return {"hex": float(v).hex()}
    if isinstance(v, list) and v and isinstance(v[0], dict):
        return [{k: enc(x) for k, x in d.items()} for d in v]
    a = np.asarray(v)
    flat = a.astype(float).ravel() if a.dtype != object else np.asarray([float(x) for x in a.ravel()])
    return {"a": [x.hex() for x in flat.tolist()], "shape": list(a.shape), "bool": a.dtype == bool}


def cut(v, n):
    """the first n elements of a 1-D operand (a scalar or a 0-d value unchanged)."""
    return v[:n] if isinstance(v, np.ndarray) and v.ndim == 1 else v


def keep(site, helper, args, run):
    """records one call: run(args) under the pinned guard and under the file's own comparisons."""
    SEEN[site] = SEEN.get(site, 0) + 1
    rows = KEPT.setdefault(site, [])
    if len(rows) >= CAP:
        return
    pin = run(args)
    G.MODE = "off"
    try:
        plain = run(args)
    finally:
        G.MODE = "pin"
    flip = not np.array_equal(np.asarray(pin, dtype=object), np.asarray(plain, dtype=object))
    if flip or len(rows) < CAP // 2:
        rows.append(dict(site=site, helper=helper, X=enc(G.STATE["X"]), flip=flip,
                         args={k: enc(v) for k, v in args.items()}, out=enc(pin)))


ORIG = {k: getattr(G, k) for k in ("cmp", "count", "sign", "mod", "half_turn", "argmin0", "sort_by")}


def w_cmp(site, a, op, b, kind, scale=None, t=None, eps=0.0, F=None):
    args = dict(a=cut(a, SLICE), op=op, b=cut(b, SLICE), kind=kind, scale=cut(scale, SLICE), t=cut(t, SLICE),
                eps=cut(eps, SLICE), F=cut(F, SLICE))
    keep(site, "cmp", args, lambda x: ORIG["cmp"](site, x["a"], op, x["b"], kind, x["scale"], x["t"], x["eps"], x["F"]))
    return ORIG["cmp"](site, a, op, b, kind, scale, t, eps, F)


def w_count(site, q, h, how):
    keep(site, "count", dict(q=cut(q, SLICE), h=h, how=how), lambda x: ORIG["count"](site, x["q"], h, how))
    return ORIG["count"](site, q, h, how)


def w_sign(site, x, kind, F=None):
    keep(site, "sign", dict(x=cut(x, SLICE), kind=kind, F=cut(F, SLICE)),
         lambda y: ORIG["sign"](site, y["x"], kind, F=y["F"]))
    return ORIG["sign"](site, x, kind, F=F)


def w_mod(site, x, T, kind, py=False, F=None):
    keep(site, "mod", dict(x=cut(x, SLICE), T=T, kind=kind, F=cut(F, SLICE)),
         lambda y: ORIG["mod"](site, y["x"], T, kind, py=py, F=y["F"]))
    return ORIG["mod"](site, x, T, kind, py=py, F=F)


def w_half_turn(site, wrapped, raw, F, phis=()):
    keep(site, "half_turn", dict(wrapped=wrapped, raw=raw, F=F), lambda y: ORIG["half_turn"](site, wrapped, raw, F))
    return ORIG["half_turn"](site, wrapped, raw, F, phis)


def w_argmin0(site, dd, kind, keys):
    d = np.asarray(dd, float)
    d = d[:, :SLICE] if d.ndim == 2 else d
    ks = [dict(values=np.asarray(k[0], float), kind=k[1], sense=k[2],
               factors=(None if len(k) < 4 or k[3] is None else np.asarray(k[3], float))) for k in keys]
    keep(site, "argmin0", dict(dd=d, kind=kind, keys=ks),
         lambda y: ORIG["argmin0"](site, d, kind, keys))
    return ORIG["argmin0"](site, dd, kind, keys)


def w_sort_by(site, items, key, kind, tie):
    idx = list(range(len(items)))
    ks = [float(key(x)) for x in items]
    ties = [[float(v) for v in tie(x)] for x in items]
    keep(site, "sort_by", dict(keys=np.asarray(ks), kind=kind, ties=ties),
         lambda y: ORIG["sort_by"](site, idx, lambda i: ks[i], kind, lambda i: tuple(ties[i])))
    return ORIG["sort_by"](site, items, key, kind, tie)


for name, f in (("cmp", w_cmp), ("count", w_count), ("sign", w_sign), ("mod", w_mod), ("half_turn", w_half_turn),
                ("argmin0", w_argmin0), ("sort_by", w_sort_by)):
    setattr(G, name, f)


def main():
    mod = H.load(L + "/proofs/classify_r10a_i.py")
    names = [n for n in sorted(H.FAM.families().keys()) if ONLY is None or n in ONLY]
    for name in names:
        fam = H.FAM.families()[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False):
            H.read_case(mod, fam, c, name, rm=False)
    with open(OUT + ".tmp", "w") as f:
        for site in sorted(KEPT):
            for row in KEPT[site]:
                f.write(json.dumps(row, sort_keys=True) + "\n")
        f.write(json.dumps(dict(set=SET, families=len(names), seen=SEEN,
                                kept={s: len(r) for s, r in KEPT.items()}), sort_keys=True) + "\n")
    os.replace(OUT + ".tmp", OUT)
    print("%s: %d sites seen, %d calls kept" % (OUT, len(SEEN), sum(len(r) for r in KEPT.values())))


if __name__ == "__main__":
    main()
