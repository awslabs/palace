# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3: THE MAP AGAINST THE PINNED GOLDENS (design note 15.2 T11; rules19h/PAGE-PINNED.md's compare:
discrete fields array-equal, keys within tau = 1e-7 of their unit (q, prov_c in um: 1e-7 R), prov_c MODULO THE LOOP (round
19h's finding 2: a member centred at a loop's seam reads 0 or T), pb AS A SET (finding 3: its generation order)). Compares a
record of record_statement_calls.py (its expected outputs: the pinned map's own) or the C++ map's outputs
(PALACE_IDV2_PROVIDER_OUT, in the record's columns) with golden-provmap-r19h-<set>, chain by chain by the record's index.
  python compare_provider.py <golden dir> <record.npz> [--cpp=<C++ output dir of the set>] [--fields=f1,f2] [--comparable]
--fields: the per-point fields compared (default the eleven); 'prov3' = prov with the facing 3 read as 0 (before commit 4);
--comparable: only chains without an envelope arm (the records before commit 3). Prints one json line; exit 0 = no
difference. Not run by CTest."""
import json
import os
import sys

import numpy as np

R, TAU = 1.9, 1e-7 * 1.9
ELEVEN = ("prov", "prov_band", "tail12", "ctx12", "prov_c", "prov_hits", "mesh_dep", "tail12_cls", "arm_unm", "ctx12_cls",
          "ctx12_dom")
CODED = ("tail12_cls", "ctx12_cls")


def table(a, name):
    o, b = a[name + ".off"], a[name]
    return [bytes(b[o[i]:o[i + 1]]).decode() for i in range(len(o) - 1)]


def rng(a, name, c):
    o = a[name + ".off"]
    return int(o[c]), int(o[c + 1])


def chain_records(a, S, c, cpp=False):
    """chain c's map records in the goldens' json form (provgold19h's _js); the C++ outputs hold no envelope, risk, flag
    or offset (the record does)."""
    def rows(name, fields):
        lo, hi = rng(a, name, c) if name + ".off" in a else (0, 0)
        return [[a[name + "." + f][k] for f in fields] for k in range(lo, hi)]
    out = dict(loop_model=bool(a["loop_model"][c]))
    out["pieces"] = [[float(x), float(y), int(p), None if m == -2 else int(m)] for x, y, p, m in rows("pieces", ("a", "b", "prov", "member"))]
    out["unm"] = [[float(x), float(y)] for x, y in rows("unm", ("a", "b"))]
    out["tails"] = [[float(x), float(y), S[cl], float(h), float(sd), int(m)] for x, y, cl, h, sd, m in rows("tails", ("a", "b", "cls", "x", "side", "member"))]
    out["pb"] = [[float(x), float(y), S[s]] for x, y, s in rows("pb", ("a", "b", "src"))]
    arms = []
    for k in range(*rng(a, "arms", c)):
        d = {f: float(a["arms." + f][k]) for f in ("ga", "gb", "mL", "mR", "tL", "tR")}
        d.update(cls=None if a["arms.cls.none"][k] else S[a["arms.cls"][k]], unmeas=bool(a["arms.unmeas"][k]), near=bool(a["arms.near"][k]))
        if a["arms.open_tail"][k] >= 0:
            d["open_tail"] = bool(a["arms.open_tail"][k])
        if not cpp and a["arms.envelope"][k] >= 0:
            d["envelope"] = bool(a["arms.envelope"][k])
        arms.append(d)
    out["arms"] = arms
    if not cpp:
        out["risks"] = [sorted(x for x in S[a["arms.risks"][k]].split(",") if x) for k in range(*rng(a, "arms", c))]
        out["flags"] = [S[a["arms.flag"][k]] for k in range(*rng(a, "arms", c))]
        out["offset_iv"] = [[float(x), float(y), S[cl] or None, bool(bd), float(xe)] for x, y, cl, bd, xe in rows("offset_iv", ("a", "b", "cls", "band", "xe"))]
    return out


def golden_records(ch):
    """a golden chain's records in the same form (None lists as empty; pb with its sources)."""
    g = {k: (v if v is not None else []) for k, v in ch.items()}
    g["pb"] = [[float(x), float(y), s] for (x, y), s in zip(g["pb"], g["pb_src"] or [""] * len(g["pb"]))]
    g["loop_model"] = bool(ch["loop_model"])
    return g


def same_records(mine, gold, cpp):
    """the record kinds that differ (pb: as a list and as a set, with every source since commit 3; the C++ outputs: arms
    without the envelope key)."""
    bad = []
    for k in ("pieces", "unm", "tails", "loop_model") + (() if cpp else ("arms", "risks", "flags", "offset_iv")):
        bad += [k] if mine[k] != gold[k] else []
    if cpp:
        bad += ["arms"] if mine["arms"] != [{f: v for f, v in d.items() if f != "envelope"} for d in gold["arms"]] else []
    pg = list(gold["pb"])
    bad += ["pb-set"] if sorted(map(tuple, mine["pb"])) != sorted(map(tuple, pg)) else []
    bad += ["pb-list"] if mine["pb"] != pg else []
    return bad


def same_points(a, S, c, G, j, closed, T, fields, cnt):
    """chain c's per-point fields against golden chain j of its family (G: the family's npz)."""
    lo, hi = rng(a, "q", c)
    glo, ghi = int(G["off"][j]), int(G["off"][j + 1])
    if hi - lo != ghi - glo or np.any(np.abs(a["q"][lo:hi] - G["q"][glo:ghi]) > TAU):
        cnt["q-misaligned"] = cnt.get("q-misaligned", 0) + 1
        return
    cnt["points"] = cnt.get("points", 0) + hi - lo
    for f in fields:
        g = G["prov" if f == "prov3" else f][glo:ghi]
        m = a["prov" if f == "prov3" else f][lo:hi]
        if f in CODED:
            m = np.array([S[x] for x in m], dtype=g.dtype) if len(m) else g[:0]
        if f == "prov3":
            g = np.where(g == 3, 0, g)
        if f == "prov_c":
            d = np.abs(m - g)
            seam = closed & (d > TAU) & (np.abs(d - T) <= TAU)
            cnt["prov_c-seam"] = cnt.get("prov_c-seam", 0) + int(seam.sum())
            ok = (np.isnan(m) & np.isnan(g)) | (d <= TAU) | seam
        else:
            ok = m.astype(g.dtype) == g
        cnt["diff-" + f] = cnt.get("diff-" + f, 0) + int((~ok).sum())


def check(rec, chains, gdir, S, cpp=None, fields=ELEVEN, comparable=False):
    """rec: the record's columns (its index chains: [family, tag, k]); cpp: the C++ output's columns (or None: the record's
    own expected outputs are compared); returns the counts (every 'diff-*' and 'records-*' 0 when equal)."""
    a, SA = (cpp, table(cpp, "strings")) if cpp is not None else (rec, S)
    cnt, fam, G, J = {"chains": 0, "compared": 0}, None, None, None
    for c, (name, tag, k) in enumerate(chains):
        if name != fam:
            fam, G = name, np.load(os.path.join(gdir, name + ".npz"))
            js = json.load(open(os.path.join(gdir, name + ".json")))
            J, j = {}, 0
            for case in js["cases"]:
                for kk, ch in enumerate(case["chains"]):
                    J[(case["case"], kk)], j = (j, ch), j + 1
        cnt["chains"] += 1
        if rec["stop"][c] or (tag, k) not in J:
            cnt["stopped-or-absent"] = cnt.get("stopped-or-absent", 0) + 1
            continue
        j, ch = J[(tag, k)]
        if comparable and any("envelope" in d for d in ch["arms"] or []):
            continue
        cnt["compared"] += 1
        for kind in same_records(chain_records(a, SA, c, cpp is not None), golden_records(ch), cpp is not None):
            cnt["records-" + kind] = cnt.get("records-" + kind, 0) + 1
        same_points(a, SA, c, G, j, bool(rec["closed"][c]), float(rec["T"][c]), fields, cnt)
    return cnt


def main():
    gdir, rec_path = sys.argv[1:3]
    opt = dict((x[2:].split("=", 1) + [""])[:2] for x in sys.argv[3:] if x.startswith("--"))
    rec = dict(np.load(rec_path))
    chains = json.load(open(rec_path[:-4] + ".index.json"))["chains"]
    cpp = None
    if opt.get("cpp"):
        cpp = {f[:-4]: np.load(os.path.join(opt["cpp"], f)) for f in os.listdir(opt["cpp"]) if f.endswith(".npy")}
    fields = opt["fields"].split(",") if opt.get("fields") else ELEVEN
    cnt = check(rec, chains, gdir, table(rec, "strings"), cpp, fields, "comparable" in opt)
    bad = sum(v for k, v in cnt.items() if k.startswith(("diff-", "records-")) or k == "q-misaligned")
    print(json.dumps(dict(golden=gdir, record=rec_path, cpp=opt.get("cpp"), fields=list(fields), **cnt, differing=bad), sort_keys=True))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
