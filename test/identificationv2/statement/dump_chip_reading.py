# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2 (S3; design note 10.2 G13): THE CHIPS' PER-CHAIN AND STAGE-A ASSETS, dumped once from
the pinned statement by the chip tools' READ STAGE as round 19h runs it (rules19h/tools/chips19h.py over the C6 reading
of rules19h/chips/tools, read-only here: the EXACT filter, the guard's X recovered at every filter call from the
filter's tau = 4096 eps (X + R), GUARD19H_MODE=pin). Per chain (the plan's global chains, in their order) the reading's
classify_chain call is taken as made (its P, closed, context nodes and metal_left; guard_X = the X then set): in ONE
reading both assets, its res as asset_layout.reading and its locals at the cut (asset_layout.tracer) as stage_a.
  python dump_chip_reading.py <identv2 lane> <plan dir> <out prefix> <nproc> [--first=k]
writes <prefix>-r.npz and <prefix>-a.npz (asset_layout.save: deflated, re-makeable) with their .index.json. Not run by CTest."""
import importlib
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

L, PLAN, OUT, NPROC = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
FIRST = next((int(a[8:]) for a in sys.argv if a.startswith("--first=")), 0)
os.environ.update(GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
for k in ("PROVIDER15_ARMS", "PROVIDER15_WAY", "PROVIDER15_RULES", "PROVIDER16_CLASSIFIER", "GUARD19H_RECORD"):
    os.environ.pop(k, None)
CT = os.path.join(L, "rules19h", "chips", "tools")
sys.path[:0] = [CT, os.path.join(L, "proofs"), os.path.dirname(os.path.abspath(__file__))]
import asset_layout as AL  # noqa: E402
import nodefilter as NF  # noqa: E402

_k0 = NF.ks_filter


def _ks_filter(P, closed, tol, *a, **k):
    """rules19h/tools/chips19h.py's filter hook, as it is: the guard's X from the filter's tau, the guard begun."""
    os.environ["GUARD19H_X_UM"] = repr(float(tol) / (4096.0 * 2.220446049250313e-16) - 1.9)
    import guard_r19h
    guard_r19h.begin([])
    return _k0(P, closed, tol, *a, **k)


NF.ks_filter = _ks_filter
C6 = importlib.import_module("c6_chips")
CV = C6.CV
CALLS = []
M10 = CV.stmt()
_classify_chain = M10.classify_chain


def _recorded(P, closed, others=(), prm=None):
    """classify_chain as the reading calls it, its call and result kept (CALLS) for the chain being read."""
    res = _classify_chain(P, closed, others, prm)
    CALLS.append((np.asarray(P, float), bool(closed), list(others), dict(prm or {}), res))
    return res


M10.classify_chain = _recorded

def work(idx):
    """read chains idx as c6_chips.work reads them (the candidate's filter, the chain's context nodes): per chain its
    asset columns."""
    chs, p, ctx = C6.G["chains"], C6.G["p"], C6.G["ctx"]
    CV.CAND.update(name=C6.G["cand"], q=C6.G["q"], tau=p.tau_id)
    sys.settrace(AL.tracer(_classify_chain.__code__, AL.cut_line(_classify_chain)))
    out = []
    for g in idx:
        del CALLS[:], AL.CAP[:]
        CV.read_chain(chs[g], p, ctx[g])
        (P, closed, others, prm, res), X = CALLS[-1], float(os.environ["GUARD19H_X_UM"])
        ca, cr = AL.Columns(), AL.Columns()
        d, res_ = AL.CAP[-1]
        assert res_ is res
        d = dict(res, m_in=len(res["record"]["sag"])) if d is None else \
            dict(d, record=res["record"], record_c=res["record_c"])
        AL.stage_a(ca, d, np.concatenate(others) if others else [], prm.get("metal_left", True), X)
        AL.reading(cr, dict(res, guard_X=X))
        out.append((int(g), ca.arrays(), cr.arrays()))
    sys.settrace(None)
    return out


def main():
    """c6_chips' read stage as it runs (its global chains, context nodes, the chains by size over nproc processes),
    the columns written in the chains' order."""
    import hashlib
    chs, p, q = C6.global_chains(PLAN)
    C6.G.update(chains=chs, p=p, q=q, cand="EXACT")
    CV.CAND.update(name="EXACT", q=q, tau=p.tau_id)
    C6.G["ctx"] = CV.context_nodes(chs, p)
    order = np.argsort(-np.array([len(c.raw_x) for c in chs]), kind="stable")
    if FIRST:   # a smoke test: the FIRST smallest chains only (not an asset)
        order = order[-FIRST:]
    with Pool(NPROC) as pool:
        parts = pool.map(work, [order[i::4 * NPROC].tolist() for i in range(4 * NPROC)], chunksize=1)
    got = sorted((x for pt in parts for x in pt), key=lambda x: x[0])
    files = ("proofs/classify_r10a_h.py", "proofs/guard_r19h.py", "proofs/classify_r6_h.py")
    sha = {f: hashlib.sha256(open(os.path.join(L, f), "rb").read()).hexdigest() for f in files}
    for m, k in (("a", 1), ("r", 2)):
        arrays = AL.save("%s-%s.npz" % (OUT, m), AL.merge([x[k] for x in got]))
        head = dict(plan=PLAN, stage_a=(m == "a"), chains=len(got), columns=len(arrays),
                    bytes=int(sum(a.nbytes for a in arrays.values())), pinned_sha256=sha)
        with open("%s-%s.index.json" % (OUT, m), "w") as f:
            json.dump(dict(head=head, chains=[x[0] for x in got]), f, sort_keys=True)
        print(json.dumps(head))
    import resource
    print(json.dumps(dict(peak_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))


if __name__ == "__main__":
    main()
