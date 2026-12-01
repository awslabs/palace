# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P1: THE EXACT FILTER'S BATTERIES (TESTS T1, T2, T3, T4, T5 (a): modes t1, t2, t3, t4, t5; each
mode's function says what it writes). Writes, by numpy, one .npz
per battery shape: per chording <c>__P (the stored binary64 polyline, unchanged), <c>__meta (closed, X, R) and <c>__kept =
the record nodefilter_r19e.kept(P, closed, whole_mesh_x(P), 1.9) (the filter of record, sha256 eb1679ad). The unit case
'IdentificationV2 filter battery against the record on stored arrays' compares the product's kept sets with it by array:
  python filter_battery.py t3 <curve-suite/battery dir> <identv2/proofs dir> <out dir>
  PALACE_IDV2_FILTER_BATTERY=<out dir> palace-unit-tests "IdentificationV2 filter battery*"
Not run by CTest (ruling P1-R11 (c)). The curve suite and the proofs are only read."""
import csv, hashlib, json, os, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np

R_UM = 1.9


def t3(battery, proofs, out):
    sys.path.insert(0, str(proofs))
    import nodefilter_r19e as NF
    assert hashlib.sha256(Path(NF.__file__).read_bytes()).hexdigest()[:8] == "eb1679ad"
    rows = []
    for m in ("MANIFEST.tsv", "MANIFEST-r19c.tsv"):
        with open(Path(battery) / m) as f:
            rows += list(csv.DictReader(f, delimiter="\t"))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    shapes, cases = sorted({r["shape"] for r in rows}), 0
    for shape in shapes:
        z = np.load(Path(battery) / "polylines" / (shape + ".npz"))
        closed = bool(json.loads(str(z["meta"]))["closed"])
        rec = {}
        for r in (r for r in rows if r["shape"] == shape):
            P = z[r["chording"] + "__P"]
            assert hashlib.sha256(P.tobytes()).hexdigest() == r["sha256_P"] and len(P) == int(r["nodes"])
            X = NF.whole_mesh_x(P)
            rec[r["chording"] + "__P"] = P
            rec[r["chording"] + "__meta"] = np.array([float(closed), X, R_UM])
            rec[r["chording"] + "__kept"] = np.asarray(NF.kept(P, closed, X, R_UM), np.int64)
            cases += 1
        np.savez(out / (shape + ".npz"), **rec)
    print(f"t3: {len(shapes)} shapes, {cases} cases written to {out}")


# T1: the gated sets of the curve suite as the rule lane built its goldens of record (rules19f/run_goldens19f.sh: the
# families module of each set, the full-precision write full-r19f; the filter applied here, not by the harness)
SET_MODULES = dict(main="families", map="families_r12", att="families_r13", r15="families_r15", scan="families_r15scan",
                   r16="families_r16", r17="families_r17", bd="families_r17bd", r18="families_r18", r19="families_r19")


def t1_family(name):
    """every chain of every case of one family: P as harness.build makes it under full-r19f, (closed, X, R) with X the
    case's own (every node of the case) and the record's kept set"""
    rec = {}
    for c in H.cases():
        chains = H.build(H.FAM.families()[name], c, name)
        X = NF.whole_mesh_x(*[ch["P"] for ch in chains])
        for i, ch in enumerate(chains):
            key = f"{H.tag(c)}_c{i}"
            rec[key + "__P"] = ch["P"]
            rec[key + "__meta"] = np.array([float(ch["closed"]), X, R_UM])
            rec[key + "__kept"] = np.asarray(NF.kept(ch["P"], ch["closed"], X, R_UM), np.int64)
    np.savez(OUT / (name + ".npz"), **rec)
    return name, len(rec) // 3


def t1(set_name, suite, proofs, out, nproc="8"):
    """T1: one gated set, one .npz per family; the families module is chosen before the harness is imported"""
    global H, NF, OUT
    os.environ.update(SUITE_FAMILIES=SET_MODULES[set_name], SUITE_INPUT_WRITE="full-r19f", SUITE_P2_FORM="r10a")
    os.environ.pop("SUITE_INPUT_FILTER", None)
    os.environ.pop("SUITE_INPUT_FILTER_X_UM", None)
    sys.path[:0] = [str(suite), str(proofs)]
    os.chdir(suite)
    import harness as H
    import nodefilter_r19e as NF
    assert hashlib.sha256(Path(NF.__file__).read_bytes()).hexdigest()[:8] == "eb1679ad"
    assert H.INPUT_WRITE == "full-r19f" and H.INPUT_FILTER is None and H.R == R_UM
    OUT = Path(out)
    OUT.mkdir(parents=True, exist_ok=True)
    names = sorted(H.FAM.families())
    with Pool(int(nproc)) as pool:
        done = pool.map(t1_family, names)
    print(f"t1 {set_name}: {len(done)} families, {sum(n for _, n in done)} chains written to {OUT}")


def chip_chains(plan_dir, base12):
    """T5 (a): a chip's Gamma chains as base 12 builds them from its tiles (build_chains_arrays with the record's filter
    in place of compress at X = the cache's extent, as the reviewers' chip_check.load gathers the tiles), each raw walk
    with the fixed flags the builder computes: [(P, closed, fixed)], and X"""
    sys.path.insert(0, str(base12))
    from identv2 import chains as CH
    plan = json.load(open(Path(plan_dir) / "plan.json"))
    parts = [np.load(Path(plan_dir) / "curve" / "tiles" / f"{t['k']}.npz") for t in plan["tiles"]]
    E = np.concatenate([q["E"] for q in parts])
    cls, cond, nm = (np.concatenate([q[k] for q in parts]) for k in ("cls", "cond", "nm"))
    con, XE = np.concatenate([q["contact"] for q in parts]), np.concatenate([q["X"] for q in parts])
    _, first = np.unique(np.sort(E, axis=1), axis=0, return_index=True)
    X = np.full((int(E.max()) + 1, 3), np.nan)
    X[E.ravel()] = XE.reshape(-1, 3)
    contact = np.zeros(len(X), bool)
    np.logical_or.at(contact, E.ravel(), con.ravel())
    walks = []
    extent = float(np.load(plan["cache"], mmap_mode="r")["extent"])
    CH.compress = lambda x, loop, tol, fixed=None: (walks.append((np.array(x), bool(loop), np.array(fixed))),
                                                    np.asarray(NF.kept(x, loop, extent, R_UM, fixed)))[1]
    keep = np.sort(first)
    CH.build_chains_arrays(E[keep], cls[keep], cond[keep], nm[keep], contact, X, 1e-9, R=R_UM)
    return walks, extent


def bisect(P, fixed, closed, times):
    """every raw chord split at a + (b - a) / 2, `times` times (Palace's uniform rounds on a linear mesh, as the
    reviewers' chip_remesh.py); the new nodes are not fixed"""
    for _ in range(times):
        m = len(P) if closed else len(P) - 1
        Q, F = np.empty((len(P) + m, P.shape[1])), np.zeros(len(P) + m, bool)
        Q[0::2], F[0::2] = P, fixed
        Q[1::2] = P[:m] + 0.5 * (np.roll(P, -1, 0)[:m] - P[:m])
        P, fixed = Q, F
    return P, fixed


def t5(chip, plan_dir, base12, proofs, out):
    """T5 (a): the chip's chains WITH their fixed flags, as a control WITHOUT them, and bisected 1-3 times with them
    (the record's kept positions restored, checked here); one .npz each for the unit case"""
    global NF
    sys.path.insert(0, str(proofs))
    import nodefilter_r19e as NF
    assert hashlib.sha256(Path(NF.__file__).read_bytes()).hexdigest()[:8] == "eb1679ad"
    walks, X = chip_chains(plan_dir, base12)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    n = dict(chains=len(walks), fixed=sum(int(f.sum()) for _, _, f in walks),
             fixed_chains=sum(bool(f.any()) for _, _, f in walks), X=X)
    for variant, times, flags in (("", 0, True), ("-nofix", 0, False), ("-b1", 1, True), ("-b2", 2, True),
                                  ("-b3", 3, True)):
        rec, kept, restored = {}, 0, 0
        for i, (P, closed, fixed) in enumerate(walks):
            Q, F = bisect(P, fixed, closed, times)
            k = np.asarray(NF.kept(Q, closed, X, R_UM, F if flags else None), np.int64)
            rec[f"c{i}__P"], rec[f"c{i}__meta"], rec[f"c{i}__kept"] = Q, np.array([float(closed), X, R_UM]), k
            if flags:
                rec[f"c{i}__fixed"] = F.astype(np.uint8)
            k0 = NF.kept(P, closed, X, R_UM, fixed)
            restored += sorted(map(tuple, Q[k].tolist())) == sorted(map(tuple, P[k0].tolist()))
            kept += len(k)
        np.savez(out / f"{chip}{variant}.npz", **rec)
        n[f"kept{variant}"], n[f"restored{variant}"] = kept, restored
    print(f"t5 {chip}: " + json.dumps(n))


def walks(P, closed):
    """every walk of a chain: an open chain in both senses, a loop from every start in both senses"""
    if not closed:
        return [P, P[::-1].copy()]
    return [np.roll(P[::sense], -k, axis=0) for sense in (1, -1) for k in range(len(P))]


def t2_chains(lanes):
    """T2: the reviewers' three chain batteries, by their own generators (read-only; the scratch module the first one
    imports for its own filter is stubbed, it is not used here): [(battery, kind, P, closed, X, R)]"""
    import types
    out = []
    sys.path[:0] = [f"{lanes}/identv2/review-batteries/r17", f"{lanes}/identv2-nodes/tools"]
    import mychains
    import cmp300
    for c in mychains.chains300() + cmp300.attacks(np.random.default_rng(7)):
        out.append(("r17", c["kind"], c["P"], c["closed"], NF.whole_mesh_x(c["P"]), mychains.R))
    sys.modules["ksmine"] = types.SimpleNamespace(ks_mine=None, tol_ex=None, segdist=None)
    sys.path.insert(0, f"{lanes}/identv2-nodes/review-battery")
    import chains300
    for kind, P, closed in chains300.gen_chains(chains300.rng):
        out.append(("nodes300", kind, P, closed, float(np.abs(P).max()), chains300.R))
    rng, X = np.random.default_rng(19), 5000.0   # review-batteries/r18/rv_ties.py's loops, re-stated line for line
    tol = 4096 * np.finfo(float).eps * (X + R_UM)
    for _ in range(400):
        n = int(rng.integers(4, 9))
        out.append(("r18ties", "tiny", np.array([5000.0, -3000.0]) + rng.integers(0, 3, (n, 2)) * tol / 8, True, X, R_UM))
    for _ in range(400):
        n = int(rng.integers(4, 10))
        P = np.array([4096.0, -2048.0]) + rng.integers(-2, 3, (n, 2)).astype(float)
        out.append(("r18ties", "lattice", P, True, X, R_UM))
    return out


def save_parts(out, stem, rec, cases=15000):
    """rec's cases (their <c>__ members together) in .npz files of at most `cases` cases each: P0's reader takes no ZIP64
    archive, so a file stays below 65,535 members"""
    names = sorted({k.rsplit("__", 1)[0] for k in rec})
    for part in range(0, len(names), cases):
        keep = set(names[part:part + cases])
        np.savez(out / f"{stem}-{part // cases}.npz", **{k: v for k, v in rec.items() if k.rsplit("__", 1)[0] in keep})


def t2(lanes, proofs, out):
    """T2: every walk of every chain of the three batteries with the record's kept set; checked here: the record keeps
    the same positions from every walk (as a multiset); one .npz per battery for the unit case"""
    global NF
    sys.path.insert(0, str(proofs))
    import nodefilter_r19e as NF
    assert hashlib.sha256(Path(NF.__file__).read_bytes()).hexdigest()[:8] == "eb1679ad"
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    per = {}
    for battery, kind, P, closed, X, R in t2_chains(lanes):
        rec, n = per.setdefault(battery, ({}, dict(chains=0, walks=0, kept=0, positions_differ=0)))
        first = None
        for w, Q in enumerate(walks(P, closed)):
            k = np.asarray(NF.kept(Q, closed, X, R), np.int64)
            key = f"c{n['chains']}_w{w}"
            rec[key + "__P"], rec[key + "__meta"], rec[key + "__kept"] = Q, np.array([float(closed), X, R]), k
            positions = sorted(map(tuple, Q[k].tolist()))
            first = positions if first is None else first
            n["positions_differ"] += positions != first
            n["walks"] += 1
            n["kept"] += len(k)
        n["chains"] += 1
    for battery, (rec, n) in per.items():
        save_parts(out, f"t2-{battery}", rec)
        print(f"t2 {battery}: " + json.dumps(n))


# T4: the seven re-mesh ensembles as the rule lane's rules19e/dev19e.py 'filter' step reads them (its SRC, relative to
# lanes/identv2/): the RAW variant chains of record; the filtered ones of record are rules19e/logs/dev19e/<ens>/
ENSEMBLES = dict(stored="proofs/logs", added="rules19/logs/dev19/added", bat="rules19/logs/dev19/bat",
                 groups="rules19c/logs/dev19c/groups", wideord="rules19c/logs/dev19c/wideord",
                 e4="rules19e/logs/dev19e/e4/raw", e4s="rules19e/logs/dev19e/e4s/raw")


def t4(identv2, out):
    """T4: every variant chain of every ensemble at its device's X (devx19e.json) and the gate's R, with the record's kept
    set; checked here: the record's kept nodes are, bit for bit, the filtered ensemble of record (the statement's and
    price18's input), so kept sets equal by array give the statement the same input, cell by cell"""
    import re
    global NF
    sys.path[:0] = [f"{identv2}/proofs"]
    import nodefilter_r19e as NF
    import provider_r16
    assert hashlib.sha256(Path(NF.__file__).read_bytes()).hexdigest()[:8] == "eb1679ad"
    R, devx, out = float(provider_r16.R), json.load(open(f"{identv2}/rules19e/devx19e.json")), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for ens, src in ENSEMBLES.items():
        raw = np.load(f"{identv2}/{src}/devgate16-ensemble.npz", allow_pickle=True)
        filtered = np.load(f"{identv2}/rules19e/logs/dev19e/{ens}/devgate16-ensemble.npz", allow_pickle=True)
        rec, n = {}, dict(variants=0, chains=0, nodes=0, kept=0, R=R, filtered_of_record_differ=0)
        for k in (k for k in raw.files if re.match(r"^d(\d+)_v(\d+)$", k)):
            X = float(devx[re.match(r"^d(\d+)_", k).group(1)]["X_um"])
            for i, (v, f) in enumerate(zip(raw[k], filtered[k])):
                P, closed = np.asarray(v["P"], float), bool(v.get("closed", False))
                kept = np.asarray(NF.kept(P, closed, X, R), np.int64)
                rec[f"{k}_c{i}__P"], rec[f"{k}_c{i}__meta"] = P, np.array([float(closed), X, R])
                rec[f"{k}_c{i}__kept"] = kept
                n["filtered_of_record_differ"] += not np.array_equal(P[kept], np.asarray(f["P"], float))
                n["chains"], n["nodes"], n["kept"] = n["chains"] + 1, n["nodes"] + len(P), n["kept"] + len(kept)
            n["variants"] += 1
        save_parts(out, f"t4-{ens}", rec)
        print(f"t4 {ens}: " + json.dumps(n), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "t3":
        t3(*sys.argv[2:5])
    elif sys.argv[1] == "t1":
        t1(*sys.argv[2:7])
    elif sys.argv[1] == "t5":
        t5(*sys.argv[2:7])
    elif sys.argv[1] == "t2":
        t2(*sys.argv[2:5])
    elif sys.argv[1] == "t4":
        t4(*sys.argv[2:4])
    else:
        raise SystemExit("modes: t3, t1, t5, t2, t4")
