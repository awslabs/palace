# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2 (S3; design note 10.2 G13): THE PER-CHAIN ASSET, dumped ONCE from the pinned statement
(round 19h's classify_r10a_h through guard_r19h, GUARD19H_MODE=pin) on a gated set as the harness builds it
(SUITE_INPUT_FILTER=exact-r19e, SUITE_INPUT_WRITE=full-r19f; every case of harness.cases(False), main readings,
rm=False, as golden_arrays forms them): per chain every field of ChainReading that res holds (asset_layout.reading),
full precision (binary64 as stored). With --stage-a (dump_stage_a.py) the STAGE-A ASSET instead: classify_chain's
locals at the cut (the first line of stage B, found in the file's source: 'subs = []') with the record, and what
StageB reads beside them (others, metal_left, guard_X).
  python dump_chain_reading.py <identv2 lane> <set> <out.npz> [--stage-a] [--part i/n] [--only=f1,f2 --ncases=k --stored] [--order=reverse]
writes <out.npz> (asset_layout.save: deflated, sorted members, a fixed date: a re-made set has the same bytes) and
<out>.index.json (per chain: family, case tag, chain index; the counts; the pinned files' sha256). Chains are written
in the sorted families' order whatever order they are read in (--order=reverse: the re-make proof). --part i/n: block
i of n of the sorted families (parts merge in order by asset_layout.py merge). Not run by CTest."""
import copy
import hashlib
import json
import os
import sys

import numpy as np

L, SET, OUT = sys.argv[1:4]
STAGE_A = "--stage-a" in sys.argv
STORED = "--stored" in sys.argv   # members stored, not deflated (the in-tree fixtures: read with or without zlib)
PART = next((a.replace("--part=", "") for a in sys.argv[4:] if "/" in a), "0/1")
PI, PN = (int(x) for x in PART.split("/"))
ONLY = next((a[7:].split(",") for a in sys.argv[4:] if a.startswith("--only=")), None)   # a fixture's families
ORDER = next((a[8:] for a in sys.argv[4:] if a.startswith("--order=")), "sorted")   # the families read in
NCASES = next((int(a[9:]) for a in sys.argv[4:] if a.startswith("--ncases=")), None)     # and its first cases
FAMS = dict(main="families", map="families_r12", att="families_r13", r15="families_r15", scan="families_r15scan",
            r16="families_r16", r17="families_r17", bd="families_r17bd", r18="families_r18", r19="families_r19")
os.environ.update(SUITE_P2_FORM="r10a", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                  SUITE_FAMILIES=FAMS[SET], GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
os.environ.pop("GUARD19H_RECORD", None)
if SET == "bd":   # as rules19h/tools/read19h.py runs it (the provider's caps; the statement does not read them)
    os.environ.update(SUITE_PB_CAPS=L + "/curve-suite/pb_caps_r15.json", PROVIDER15_ARMS=L + "/proofs/arms_r16.json")
sys.path[:0] = [L + "/curve-suite", L + "/proofs", os.path.dirname(os.path.abspath(__file__))]
import asset_layout as AL  # noqa: E402
import harness as H  # noqa: E402

PINNED = ("proofs/classify_r10a_h.py", "proofs/guard_r19h.py", "proofs/classify_r6_h.py")
CUT_NAMES = ("P", "s", "c", "T", "phi", "closed", "keep_map", "folds", "Fi", "Fo", "Fn", "st", "groups", "gV", "PhiV",
             "FPhiV", "iso", "chain_pts", "vband_pts", "chain_g", "hulls", "isV", "isV_rec", "phiD", "wA", "C", "F_C",
             "F_Cmax", "hi", "lo", "runs", "m_in")
CAP = []   # per classify_chain call: (its locals at the cut, or None for a chain of no length; its res)


def cut_line(mod):
    """the first line of stage B in classify_chain (design note 3.1): 'subs = []'."""
    import inspect
    src, first = inspect.getsourcelines(mod.classify_chain)
    hits = [first + k for k, line in enumerate(src) if line.strip() == "subs = []"]
    if len(hits) != 1:
        raise SystemExit("dump: %d cut lines in classify_chain" % len(hits))
    return hits[0]


def tracer(code, cut):
    """a trace of classify_chain only: its locals copied at the cut, paired with its return value."""
    pending = {}

    def local(frame, event, arg):
        if event == "line" and frame.f_lineno == cut:
            pending[id(frame)] = copy.deepcopy({k: frame.f_locals[k] for k in CUT_NAMES})
        elif event == "return":
            CAP.append((pending.pop(id(frame), None), arg))
        return local

    def glob(frame, event, arg):
        return local if frame.f_code is code else None
    return glob


def main():
    mod = H.load(L + "/proofs/classify_r10a_h.py")
    fam_cols, fam_index, cur = {}, {}, [None, None]   # per family: its chains in case order
    orig = mod.suite_read
    ref = repr({k: v for k, v in mod.P_DEFAULT.items() if k != "metal_left"})   # the asset stores no p

    def wrapped(ins, prm=None):
        del CAP[:]
        rd = orig(ins, prm)
        if STAGE_A and len(CAP) != len(rd):
            raise SystemExit("dump: %d chains read, %d captured" % (len(rd), len(CAP)))
        cols, index = fam_cols.setdefault(cur[0], AL.Columns()), fam_index.setdefault(cur[0], [])
        for k, r in enumerate(rd):
            res = r["res"]
            if repr({k: v for k, v in res["p"].items() if k != "metal_left"}) != ref:
                raise SystemExit("dump: a chain read with constants other than P_DEFAULT")
            if STAGE_A:
                d, res_ = CAP[k]
                assert res_ is res
                d = dict(res, m_in=len(res["record"]["sag"])) if d is None else \
                    dict(d, record=res["record"], record_c=res["record_c"])
                oth = [np.asarray(o["P"], float)[:, :2] for j, o in enumerate(ins) if j != k]
                AL.stage_a(cols, d, np.concatenate(oth) if oth else [], ins[k].get("metal_left", True), res["guard_X"])
            else:
                AL.reading(cols, res)
            index.append([cur[0], cur[1], k])
        return rd
    mod.suite_read = wrapped
    if STAGE_A:
        sys.settrace(tracer(mod.classify_chain.__code__, cut_line(mod)))
    fams = H.FAM.families()
    every = [n for n in sorted(fams) if ONLY is None or n in ONLY]
    names = every[PI * len(every) // PN:(PI + 1) * len(every) // PN]   # part i of n: a block of the sorted order
    for name in (names[::-1] if ORDER == "reverse" else names):
        fam = fams[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False)[:NCASES]:
            cur[:] = [name, H.tag(c)]
            H.read_case(mod, fam, c, name, rm=False)
    sys.settrace(None)
    arrays = AL.save(OUT, AL.merge([fam_cols[n].arrays() for n in names if n in fam_cols]), deflate=not STORED)
    index = [row for n in names for row in fam_index.get(n, [])]
    sha = {f: hashlib.sha256(open(os.path.join(L, f), "rb").read()).hexdigest() for f in PINNED}
    head = dict(set=SET, part=PART, stage_a=STAGE_A, families=len(names), chains=len(index), columns=len(arrays),
                bytes=int(sum(a.nbytes for a in arrays.values())), pinned_sha256=sha, p_default="P_DEFAULT (checked per chain)")
    with open(OUT[:-4] + ".index.json" if OUT.endswith(".npz") else OUT + ".index.json", "w") as f:
        json.dump(dict(head=head, chains=index), f, sort_keys=True)
    import resource
    print(json.dumps(dict(head, peak_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))


if __name__ == "__main__":
    main()
