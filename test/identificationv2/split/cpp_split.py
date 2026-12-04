# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P5: THE SPLIT BRIDGE (design note 13.0 (b); commit 4). Serves the C++ split's owners
(PALACE_IDV2_SPLIT_OUT of test-identificationv2split.cpp's recorded-layouts case: one directory a layout) to base 13's
own test of the caps IN PLACE OF tiers.build_owners' NON-SECTION OWNERS (T2, T3, T4): the reference's T1 owners stay,
its T2 / T3 / T4 are dropped and the C++ owners appended, so test_caps.check_layout's INDEPENDENT checks (caps
recomputed from the spans and the mesh, E_in from its own feature edges by dense sampling) read the product. The
reasons are commit 5's (C10): a C++ T4 is served with the reason 'CONTENT' (named). Not run by CTest.
  <python of identv2-ref/.venv> cpp_split.py <base13 dir> <C++ owners dir> [--seeds=0-29]
Prints one json line a layout and a summary line; exit 0 = 0 stops, claims and owners sum to Gamma within 1e-12,
over_cap 0, t4_not_content 0, t2_over_cap 0 on every layout (test_caps_quick's assertions)."""
import json
import os
import sys

BASE, CPP = sys.argv[1], sys.argv[2]
SEEDS = next((a[8:] for a in sys.argv[3:] if a.startswith("--seeds=")), "0-29")
sys.argv = [sys.argv[0], BASE, os.devnull, "--seeds=" + SEEDS]      # the recorder's set-up only (no file written)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import record_split as RS  # noqa: E402   (the manifest check, the read-only import of base 13, its codes)
import numpy as np  # noqa: E402
import test_caps  # noqa: E402
from identv2.tiers import Owner  # noqa: E402

TIER_NAME = {v: k for k, v in RS.TIER.items()}


def cpp_owners(d):
    """The C++ owners of one layout as base 13's Owner objects (spans in chain arclength, E_in and L_cap in info)."""
    a = {f[:-4]: np.load(os.path.join(d, f)) for f in os.listdir(d) if f.endswith(".npy")}
    off = a["own_span_off"].astype(np.int64)
    out = []
    for k in range(len(a["own_tier"])):
        tier = TIER_NAME[int(a["own_tier"][k])]
        spans = [(int(a["own_span_chain"][s]), float(a["own_span_t0"][s]), float(a["own_span_t1"][s]))
                 for s in range(off[k], off[k + 1])]
        info = {} if tier == "T2" else {"E_in": float(a["own_e_in"][k]), "L_cap": float(a["own_l_cap"][k])}
        out.append(Owner(tier, None, spans, reason="CONTENT" if tier == "T4" else "",
                         region=int(a["own_region"][k]), info=info))
    return out


def serve(seed):
    """check_layout(seed) with build_owners' non-section owners replaced by the C++ owners of the seed."""
    served = {}

    def wrapped(cl, st, chains, shapes, ec, it, p, **kw):
        ref = RS.ORIGINAL_BUILD_OWNERS(cl, st, chains, shapes, ec, it, p, **kw)
        cpp = cpp_owners(os.path.join(CPP, "layout-seed%02d" % seed))
        served.update(ref=sum(o.tier in RS.TIER for o in ref), cpp=len(cpp))
        return [o for o in ref if o.tier not in RS.TIER] + cpp
    RS.API.build_owners = wrapped
    r = test_caps.check_layout(seed)
    r.update(served_ref=served.get("ref", 0), served_cpp=served.get("cpp", 0))
    return r


if __name__ == "__main__":
    bad = 0
    for seed in RS.SEEDS:
        r = serve(seed)
        ok = ("stop" not in r and r["claims_rel"] <= 1e-12 and r["owners_rel"] <= 1e-12 and r["over_cap"] == 0
              and r["t4_not_content"] == 0 and r["t2_over_cap"] == 0)
        bad += not ok
        print(json.dumps(dict(r, ok=ok)), flush=True)
    print(json.dumps({"manifest_sha16": RS.MANIFEST_SHA16, "layouts": len(RS.SEEDS), "failed": bad}), flush=True)
    sys.exit(1 if bad else 0)
