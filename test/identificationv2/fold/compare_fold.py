# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, THE FOLD DECISION: THE C++ READINGS AGAINST THE GOLDENS, field by field (FOLD-PIN K3).
The C++ gate (test-identificationv2fold.cpp, 'reads the fold-pin goldens') checks the gated fields itself; this tool
reads what it wrote (PALACE_IDV2_FOLD_OUT: <set>.json, the direct path, node ids = the set file's X rows) beside the
golden of each set and prints per set: the edges matched by their ends (bit for bit), the gated fields that differ
(answer, kind, after, branch_tie, walks, tie_bound: must be 0), the sites whose margins differ from the golden's bit for
bit (the per-site record of the guard's width, ruling P2-R35: must be none), the ungated ones that differ (code, orient,
nseg, nV, nkept, branch, turn_deg: for diagnosis) and, for the off-plane cases kept beside the gate
(goldens/v2nc-fp-g7), what the C++ reads on each of their edges beside the pinned form's and the exact reading.
  python compare_fold.py <dir of set files> <dir of C++ readings> <fold-pin goldens dir> [--json out.json]
Exit 1 when a gated field or a margin differs or an edge is unmatched. Not run by CTest."""
import json
import os
import sys

import numpy as np

GATED = ("answer", "kind", "after", "branch_tie", "walks", "tie_bound")
UNGATED = ("code", "orient", "nseg", "nV", "nkept", "branch", "turn_deg")


def key(P):
    """an unordered pair of end positions as a hashable key (the bits of the six coordinates)."""
    a, b = sorted((tuple(float(c).hex() for c in P[0]), tuple(float(c).hex() for c in P[1])))
    return a + b


def golden_of(gold, name):
    for sub in ("v2", "v2nc"):
        p = os.path.join(gold, sub, "golden2-foldpin-%s.json" % name)
        if os.path.exists(p):
            return json.load(open(p))
    return None


def cpp_value(r, f):
    """a C++ field in the goldens' convention (code / orient -2 = none; turn_deg null = none)."""
    v = r.get(f)
    if f == "code":
        return None if v == -2 else v
    if f == "orient":  # no section read (FOLD-SHORT before the walks, or past the bound): the goldens' null
        o = [None if c == -2 else c for c in v]
        return None if o == [None] * 4 else o
    return v


def margins_differ(r, ge):
    """THE PER-SITE RECORD (ruling P2-R35): the sites whose margins (the largest mu inside the guard, the smallest
    outside, the count inside: the guard's width at every call of the site) differ from the golden's, bit for bit (the
    C++ writes an infinite smallest-outside as -1, the goldens as 'inf')."""
    a = {s: [v[0], float("inf") if v[1] == -1.0 else v[1], v[2]] for s, v in r.get("margins", {}).items()}
    b = {s: [v[0], float(v[1]), v[2]] for s, v in ge.get("margins", {}).items()}
    return sorted(s for s in set(a) | set(b) if a.get(s) != b.get(s))


def compare_set(X, cpp, g):
    gk = {key([[float.fromhex(c) for c in e] for e in ge["ends_hex"]]): ge for ge in g["edges"]}
    out = dict(gold=len(g["edges"]), cpp=len(cpp), matched=0, gated=0, ungated={f: 0 for f in UNGATED}, first=[],
               turn_max=0.0, margins={})
    seen = set()
    for r in cpp:
        k = key([X[r["ends"][0]], X[r["ends"][1]]])
        ge = gk.get(k)
        if ge is None or k in seen:
            out["first"] += [] if len(out["first"]) > 4 else ["unmatched %s" % (r["ends"],)]
            continue
        seen.add(k)
        out["matched"] += 1
        if any(cpp_value(r, f) != ge[f] for f in GATED):
            out["gated"] += 1
            out["first"] += [] if len(out["first"]) > 4 else [{f: (cpp_value(r, f), ge[f]) for f in GATED}]
        for f in UNGATED:
            a, b = cpp_value(r, f), ge[f]
            if f == "turn_deg" and a is not None and b is not None:
                out["turn_max"] = max(out["turn_max"], abs(a - b))
            out["ungated"][f] += int(a != b)
        for site in margins_differ(r, ge):
            out["margins"][site] = out["margins"].get(site, 0) + 1
    out["pass"] = out["matched"] == out["gold"] == out["cpp"] and out["gated"] == 0 and not out["margins"]
    return out


def fp_g7(sets, reads, gold):
    """the off-plane cases kept beside the gate: per edge (the reference's node ids) the C++ reading's (kind,
    branch_tie, walks, tie_bound) beside the pinned form's and the exact reading's."""
    out = []
    for case in json.load(open(os.path.join(gold, "v2nc-fp-g7", "FP-G7-NC.json")))["cases"]:
        name = case["recipe"].split("'")[1]
        path = os.path.join(reads, name + ".json")
        cpp = json.load(open(path)) if os.path.exists(path) else []
        for e in case["edges"]:
            r = [x for x in cpp if sorted(x["ends"]) == sorted(e["ends_node_ids"])]
            c = [r[0]["kind"], r[0]["branch_tie"], r[0]["walks"], r[0]["tie_bound"]] if r else None
            out.append(dict(set=name, ends=e["ends_node_ids"], cpp=c, pin21=e["pin21"], exact=e["exact"]))
    return out


def main(argv):
    if len(argv) not in (4, 6) or (len(argv) == 6 and argv[4] != "--json"):
        sys.exit(__doc__)
    sets, reads, gold = argv[1:4]
    rows, ok = {}, True
    for f in sorted(os.listdir(reads)):
        name = f[:-5]
        g = golden_of(gold, name) if f.endswith(".json") and not f.endswith("-p1.json") else None
        if g is None:
            continue
        X = np.load(os.path.join(sets, name + ".npz"))["X"].reshape(-1, 3)
        rows[name] = r = compare_set(X, json.load(open(os.path.join(reads, f))), g)
        ok &= r["pass"]
        print("%-28s %s gold %d cpp %d matched %d gated-differ %d margins-differ %s ungated %s turn<=%.3g %s" % (
            name, "PASS" if r["pass"] else "FAIL", r["gold"], r["cpp"], r["matched"], r["gated"], r["margins"],
            {k: v for k, v in r["ungated"].items() if v}, r["turn_max"], r["first"][:2] if r["first"] else ""))
    g7 = fp_g7(sets, reads, gold)
    for e in g7:
        print("FP-G7 %-18s %-12s C++ %s pin21 %s exact %s" % (e["set"], e["ends"], e["cpp"], e["pin21"], e["exact"]))
    print("sets %d, PASS %d, edges matched %d of %d, margins differ on %d; FP-G7 edges read %d of %d" % (
        len(rows), sum(r["pass"] for r in rows.values()), sum(r["matched"] for r in rows.values()),
        sum(r["gold"] for r in rows.values()), sum(sum(r["margins"].values()) for r in rows.values()),
        sum(e["cpp"] is not None for e in g7), len(g7)))
    if len(argv) == 6:
        json.dump(dict(sets=rows, fp_g7=g7), open(argv[5], "w"), indent=1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
