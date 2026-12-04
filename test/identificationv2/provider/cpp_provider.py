# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3: THE SUITE BRIDGE (design note 15.1): the curve-suite harness's classifier module over the
C++ map. The C++ map's outputs of a set (PALACE_IDV2_PROVIDER_OUT of test-identificationv2provider.cpp: the map fed P2's
per-chain asset, the pinned statement's readings, with the statement's calls replayed from the record) are served to the
harness IN PLACE OF THE PINNED MAP'S FIELDS THAT THE C++ FORMS (CPP_FIELDS and the pieces, pb and loop model; per commit),
chain by chain by the record's index; every other field and the statement's interface stay the pinned map's (named here),
and a reading at points other than the C++'s own (the harness's other readings) is the pinned map's, counted. Round 19h's goldens' set-up (provgold19h.py).
  python cpp_provider.py <identv2 lane> <set> <record.npz> <C++ output dir of the set> [--only=f1,f2]
reads every family with this module as the harness's classifier (read_case, main readings, rm=False) and prints one json
line: per family the chains, the points served and the harness's P1 on the C++ fields (provider_checks.p1_case: the pieces
sum to T, one piece a point, the provider's kind against the class); exit 0 = no P1 violation. Not run by CTest."""
import json
import os
import sys

L, SET, REC, CPP = sys.argv[1:5]
ONLY = next((a[7:].split(",") for a in sys.argv[5:] if a.startswith("--only=")), None)
TOOLS = os.path.join(L, "rules19h", "tools")
os.environ.update(PROVIDER15_ARMS=L + "/proofs/arms_r16.json", RV_CLF=L + "/proofs/provider_r16_h.py", LANE19H=L,
                  OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
os.environ.pop("GUARD19H_RECORD", None)
sys.argv = [TOOLS + "/read19h.py", SET, "np", "none", "/var/tmp/cpp_provider-unused.json", "1"]
sys.path.insert(0, TOOLS)
import numpy as np  # noqa: E402
import read19h as RV  # noqa: E402   (its set-up only: the harness's build, the 19h modules, the plain arithmetic)

H = RV.H
MOD = H.load(RV.CLF)
# THE FIELDS THE C++ FORMS (commit 2; commit 4: the facing 3 and the context flag, its class and dom; commit 5: the
# offsets in these, mesh_dep and the bands: every field)
CPP_FIELDS = ("prov", "prov_c", "prov_hits", "tail12", "tail12_cls", "arm_unm", "ctx12", "ctx12_cls", "ctx12_dom",
              "prov_band", "mesh_dep")


def load_cpp(d):
    a = {f[:-4]: np.load(os.path.join(d, f)) for f in os.listdir(d) if f.endswith(".npy")}
    o, b = a["strings.off"], a["strings"]
    return a, [bytes(b[o[i]:o[i + 1]]).decode() for i in range(len(o) - 1)]


C, S = load_cpp(CPP)
INDEX = {tuple(x): c for c, x in enumerate(json.load(open(REC[:-4] + ".index.json"))["chains"])}


def rng(name, c):
    o = C[name + ".off"]
    return int(o[c]), int(o[c + 1])


def pieces(c):
    lo, hi = rng("pieces", c)
    return [(float(C["pieces.a"][k]), float(C["pieces.b"][k]), int(C["pieces.prov"][k]), int(C["pieces.member"][k]))
            for k in range(lo, hi)]


def serve(o, q, c):
    """the pinned reading o at q with the C++'s fields put in (q: the C++'s own points, bit for bit)."""
    lo, hi = rng("q", c)
    q = np.asarray(q, float)
    if q.shape != (hi - lo,) or q.tobytes() != C["q"][lo:hi].tobytes():
        return o, False   # the harness's other readings (not the main one): the pinned map's, counted apart
    o = dict(o)
    for f in CPP_FIELDS:
        v = C[f][lo:hi]
        o[f] = np.array([S[x] for x in v], dtype=object) if f.endswith("_cls") else (v.astype(bool) if v.dtype == np.uint8 else v)
    return o, True


class CppMap:
    """the harness's classifier: the pinned map's suite_read (the statement's interface), its map's pieces, edges and loop
    model and its at()'s C++-formed fields replaced by the C++'s for the case the driver names (self.key)."""

    def __init__(self):
        self.key, self.NeedleChain, self.served, self.passed = None, MOD.NeedleChain, 0, 0

    def suite_read(self, ins):
        rd = MOD.suite_read(ins)
        for k, x in enumerate(rd):
            c = INDEX[self.key + (k,)]
            lo, hi = rng("pb", c)
            pb = [(float(C["pb.a"][j]), float(C["pb.b"][j])) for j in range(lo, hi)]
            x["pieces"], x["loop_model"] = pieces(c), bool(C["loop_model"][c])
            x["res"] = dict(x["res"], pm=dict(x["res"]["pm"], pieces=x["pieces"], pb=pb, loop_model=x["loop_model"]))
            x["at"] = (lambda q, f=x["at"], c=c: self.count(serve(f(q), q, c)))
        return rd

    def count(self, o_served):
        o, served = o_served
        self.served, self.passed = self.served + (len(o["prov"]) if served else 0), self.passed + (0 if served else 1)
        return o


def main():
    fams, shim, rows = H.FAM.families(), CppMap(), []
    for name in [n for n in sorted(fams) if ONLY is None or n in ONLY]:
        fam, p1, n0, m0 = fams[name], 0, shim.served, shim.passed
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False):
            shim.key = (name, H.tag(c))
            try:
                p1 += sum(int(r.get("P1_bad", 0)) for r in H.read_case(shim, fam, c, name, rm=False))
            except MOD.NeedleChain:
                continue
        rows.append(dict(family=name, points=shim.served - n0, P1_bad=p1, other_readings=shim.passed - m0))
    bad = sum(r["P1_bad"] for r in rows)
    print(json.dumps(dict(set=SET, cpp=CPP, families=len(rows), points=shim.served, P1_bad=bad, rows=rows)))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
