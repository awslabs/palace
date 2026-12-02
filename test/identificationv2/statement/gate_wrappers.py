# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, worker B (design note 10.2 G1, 11.3 B6): THE PER-POINT GATE of the C++ statement.
  python gate_wrappers.py points <identv2 lane> <set> <out.npz> [--part=i/n]
writes the harness's design points of every chain of a set (read_case's sq: u = arange(0, len, du_R R) mapped through the
node parameters onto the chain's arclength; rot 23.7, no start shift), chains in the dump tools' order (sorted families,
cases, chains), as 'q' with its CSR 'q.off', and <out>.index.json (per chain: family, case tag, chain k). No statement is
run: harness.build alone (SUITE_INPUT_FILTER=exact-r19e, SUITE_INPUT_WRITE=full-r19f, as the goldens were written).
  python gate_wrappers.py golden <C++ read dir|npz> <points .index.json> <golden dir> [--tau=1e-7] [--json=out.json]
compares palace-idv2-bridge read's per-point columns with a golden set (golden-r19h-<set> or golden-r19g-<set>), family by
family: code nsub band mask coarse poly tail tail_cls EXACT, theta L kR within tau (NaN where NaN), and the golden's ctx /
ctx_cls all NaN / 'nan' (the provider's, not the statement's). Exit 0 when every family read is equal. Not run by CTest."""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asset_layout as AL  # noqa: E402

EXACT = ("code", "nsub", "band", "mask", "coarse", "poly", "tail", "tail_cls")
KEYS = ("theta", "L", "kR")
TAIL = {v: k for k, v in AL.TAIL.items() if k is not None}   # TailCode -> the golden's name
# the sets' family lists, as dump_chain_reading.py names them
FAMS = dict(main="families", map="families_r12", att="families_r13", r15="families_r15", scan="families_r15scan",
            r16="families_r16", r17="families_r17", bd="families_r17bd", r18="families_r18", r19="families_r19")


def points(L, SET, OUT, part):
    """read_case's design points [harness.py:221-227], per chain in the dump tools' order."""
    os.environ.update(SUITE_P2_FORM="r10a", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                      SUITE_FAMILIES=FAMS[SET], GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
    if SET == "bd":
        os.environ.update(SUITE_PB_CAPS=L + "/curve-suite/pb_caps_r15.json", PROVIDER15_ARMS=L + "/proofs/arms_r16.json")
    sys.path[:0] = [L + "/curve-suite", L + "/proofs"]
    import harness as H
    PI, PN = (int(x) for x in part.split("/"))
    fams = H.FAM.families()
    every = sorted(fams)
    q, off, index = [], [0], []
    for name in every[PI * len(every) // PN:(PI + 1) * len(every) // PN]:
        fam = fams[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False):
            for k, ch in enumerate(H.build(fam, c, name, 23.7)):
                s = H.node_s(ch["P"], ch["closed"])
                U = ch["U"]
                U2 = np.r_[U, U[0] + ch["T"]] if ch["closed"] else U
                u = np.arange(0.0, fam["chains"][k]["_len"], H.BARS["du_R"] * H.R)
                q.append(np.interp(u, U2, s))
                off.append(off[-1] + len(u))
                index.append([name, H.tag(c), k])
    np.savez(OUT, **{"q": np.concatenate(q) if q else np.zeros(0), "q.off": np.asarray(off, "<i8")})
    with open(OUT[:-4] + ".index.json", "w") as f:
        json.dump(dict(set=SET, part=part, chains=index), f)
    print(json.dumps(dict(set=SET, part=part, chains=len(index), points=off[-1])))


def family_differs(cpp, lo, hi, offs, g, tau):
    """the fields of one family that differ from its golden (the chains' point counts first)."""
    if not np.array_equal(np.diff(offs), np.diff(g["off"])):
        return ["off"]
    bad = []
    for f in EXACT:
        a = cpp[f][lo:hi]
        a = np.array([TAIL[int(x)] for x in a], dtype=g[f].dtype) if f == "tail_cls" else a.astype(g[f].dtype)
        if not np.array_equal(a, g[f]):
            bad.append(f)
    for f in KEYS:
        a, b = cpp[f][lo:hi], g[f]
        same = (a == b) | (np.isnan(a) & np.isnan(b)) | (np.abs(a - b) <= tau)
        if not same.all():
            bad.append(f)
    if not (np.isnan(g["ctx"]).all() and (g["ctx_cls"] == "nan").all()):
        bad.append("ctx")   # the statement's goldens carry no context reading
    return bad


def golden(CPP, INDEX, GOLD, tau, out_json):
    cpp, chains = AL.load(CPP), json.load(open(INDEX))["chains"]
    off, fams = cpp["off"], {}
    for i, (fam, _, _) in enumerate(chains):
        fams.setdefault(fam, []).append(i)
    rows = []
    for fam, ch in fams.items():
        if ch != list(range(ch[0], ch[-1] + 1)):
            raise SystemExit("golden: the chains of %s are not contiguous" % fam)
        lo, hi = int(off[ch[0]]), int(off[ch[-1] + 1])
        with np.load(os.path.join(GOLD, fam + ".npz")) as z:
            g = {k: z[k] for k in z.files}
        rows.append(dict(family=fam, points=hi - lo, differ=family_differs(cpp, lo, hi, off[ch[0]:ch[-1] + 2], g, tau)))
    equal = sum(1 for r in rows if not r["differ"])
    head = dict(golden=GOLD, families=len(rows), equal=equal, points=int(sum(r["points"] for r in rows)), tau=tau)
    if out_json:
        with open(out_json, "w") as f:
            json.dump(dict(head, rows=rows), f, indent=1)
    print(json.dumps(dict(head, differ=[r["family"] for r in rows if r["differ"]][:10])))
    return 0 if equal == len(rows) else 1


if __name__ == "__main__":
    opt = {a.split("=")[0]: a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--")}
    arg = [a for a in sys.argv[2:] if not a.startswith("--")]
    if len(sys.argv) > 1 and sys.argv[1] == "points" and len(arg) == 3:
        points(*arg, opt.get("--part", "0/1"))
    elif len(sys.argv) > 1 and sys.argv[1] == "golden" and len(arg) == 3:
        sys.exit(golden(*arg, float(opt.get("--tau", "1e-7")), opt.get("--json")))
    else:
        raise SystemExit(__doc__)
