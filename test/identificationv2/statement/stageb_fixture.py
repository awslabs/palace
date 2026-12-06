# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, worker B (review MAJOR-1, ruling P2-R18): THE ALWAYS-ON FIXTURE OF STAGE B AND read(),
made from the pinned statement (round 19i's classify_r10a_i through guard_r19i, GUARD19H_MODE=pin, its record on):
  python stageb_fixture.py <identv2 lane> <out dir>
writes in <out dir> (the in-tree copy: test/data/identificationv2/statement/; a re-make gives the same bytes):
  stageb-fixture-a.npz     the stage-A asset of every chain (asset_layout.stage_a: StageB's feed; stored members)
  stageb-fixture-r.npz     their per-chain readings (asset_layout.reading: StageB's answer)
  stageb-fixture-q.npz     per chain its points 'q' ('q.off') and the pinned read() there: code theta L nsub kR band
                           mask coarse poly tail tail_cls (TailCode), the dtypes of palace-idv2-bridge read
  stageb-fixture-rec.json  the pinned file's guard record of the same reading (classify, then read() once at q), per
                           stage-B call string (every k<site> of identificationv2{members,cells,windows,read}.cpp):
                           calls, values, values inside the guard, flips, values inside the raised guard only, the
                           largest raise (guard_r19i._rec / _rec_raise)
  stageb-fixture-MANIFEST.json  the chains (name, kind, classification, points), each file's sha256, the rule lane's
                           files' sha256, the interpreter (python, numpy)
THE CHAINS: the 10 map chains of asset-small (map12_arm_end_d3, map12_loop_p10, map12_pair_v90_d9, map12_taper_in_arm;
cases hNone and h0.5) and five more map cases (MAP_EXTRA) at the harness's design points [harness.py:221-227], as the
gates read them; and 37 ATTACK chains of the review's kinds (hairpins exact and within round-off, 2- and 3-node chains,
loops of perimeter 8 R, two tails of one class and of two classes meeting, three and four corners in one group, convex
and concave fillets, coarse fillets, a vertex beside an arc, two arcs a short gap apart, cells far below R, a cusp, a
flat run within the guard, a 96-gon, a 200-deg fillet, a facing pair, vertices beside the tail classes' angles; last,
ruling P2-R42 (2): an S-MERGE pair of unequal strengths), each
read at its ends, every node +- 1e-12, the seam +- 1e-12, its members' edges +- 1e-12 and a grid of R / 8 past its ends.
Refuses an interpreter but CPython 3.12 or later (review MINOR-4, ruling P2-R19: the design points sum segment lengths
with the built-in sum()). Not run by CTest: the unit cases of test-identificationv2windows.cpp and -read.cpp read its
files."""
import hashlib
import json
import os
import platform
import re
import shutil
import sys
import tempfile

if sys.implementation.name != "cpython" or sys.version_info < (3, 12):
    raise SystemExit("stageb_fixture: %s %s refused: the pinned sums need CPython 3.12 or later (ruling P2-R19)"
                     % (platform.python_implementation(), platform.python_version()))

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = [os.path.join(HERE, "..", "..", "..", "palace", "models", "identificationv2%s.cpp" % u)
           for u in ("members", "cells", "windows", "read")]
MAP = ("map12_arm_end_d3", "map12_loop_p10", "map12_pair_v90_d9", "map12_taper_in_arm")
# five more map cases, found from the pinned records and assets: a loop of 32 nodes a quarter with a 1-nm jog (the members'
# template's raised factor, 10a:437:13 / 439:25); two jittered loops whose members read S-JOIN (the join band of their
# keys); two graded / alternating loops with values inside the guard of read()'s nearest sub-cluster (10a:1179:13)
MAP_EXTRA = (("map12_loop_p10", "nq32-even-n0-free-hNone-jog1"), ("map12_loop_p15", "nq4-jit30-n0-free-h0.5"),
             ("map12_loop_p20", "nq3-jit30-n0-free-h0.5"), ("map12_loop_p10", "nq1-grade4-n0-free-hNone"),
             ("map12_loop_p10", "nq2-alt2-n0-free-hNone"))
RULE_FILES = ("proofs/classify_r10a_i.py", "proofs/guard_r19i.py", "proofs/classify_r6_i.py", "curve-suite/harness.py")
FLIP_EXEMPT = ("10a:444:39", "10a:446:24")   # gate_wrappers.py's: flips at exact ties, not compared
EDGE = 1e-12   # the offset of a point beside a node, a seam or a member's edge


def _place(P, deg, at):
    """P (rows x, y; um) turned by deg about the origin and moved to at."""
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    P = np.asarray(P, float)
    return np.c_[c * P[:, 0] - s * P[:, 1], s * P[:, 0] + c * P[:, 1]] + np.asarray(at, float)


def _path(R, *legs):
    """an open polyline from (0, 0) heading +x: ('L', length / R, chords) a straight run, ('T', deg) a turn at the
    current node, ('A', radius / R, deg, chords) an arc of equal chords."""
    x, h, P = np.zeros(2), 0.0, [np.zeros(2)]
    for leg in legs:
        if leg[0] == "T":
            h += np.radians(leg[1])
            continue
        n = leg[2] if leg[0] == "L" else leg[3]
        for _ in range(n):
            if leg[0] == "L":
                step = leg[1] * R / n
            else:
                h += np.radians(leg[2]) / n / 2
                step = 2 * leg[1] * R * np.sin(abs(np.radians(leg[2])) / n / 2)
            x = x + step * np.array([np.cos(h), np.sin(h)])
            h += np.radians(leg[2]) / n / 2 if leg[0] == "A" else 0.0
            P.append(x)
    return np.array(P)


def _square(side, n):
    """a closed square (no repeated node), n chords a side, from (0, 0) counter-clockwise."""
    t, z = np.arange(n) / n * side, np.zeros(n)
    return np.r_[np.c_[t, z], np.c_[z + side, t], np.c_[side - t, z + side], np.c_[z, side - t]]


def attack_chains(R, EPS):
    """the attack chains as classifications: per suite_read call a list of (name, P, closed, metal_left)."""
    A, O = 23.7, (300.0, 200.0)   # turned and moved off the axes, as the harness turns its families (rot 23.7)
    t = lambda P: _place(P, A, O)  # noqa: E731
    v = lambda deg: _path(R, ("L", 8, 4), ("T", deg), ("L", 8, 4))  # noqa: E731
    flat = np.c_[np.arange(41) * R / 2 + O[0], np.full(41, O[1])]
    gL = 4096.0 * EPS * (float(np.max(np.abs(flat))) + R)   # guard_r19i.begin's width of this chain's domain
    flat[:, 1] += 0.5 * gL * ((np.arange(41) * 7) % 5 - 2) / 2   # within +-0.5 gL of a line
    k96 = np.arange(96) * 2 * np.pi / 96
    one = [
        ("hairpin3-exact", [[0, 0], [10 * R, 0], [0, 0]], False, True),
        ("hairpin3-p1e-13", [[0, 0], [10 * R, 0], [0, 1e-13]], False, True),
        ("hairpin3-m1e-9", [[0, 0], [10 * R, 0], [0, -1e-9]], False, True),
        ("hairpin5-p1e-6", [[0, 0], [5 * R, 0], [10 * R, 0], [5 * R, 1e-6], [0, 1e-6]], False, True),
        ("two-node", t(_path(R, ("L", 12, 1))), False, True),
        ("three-node-v90", t(_path(R, ("L", 8, 1), ("T", 90), ("L", 8, 1))), False, True),
        ("three-node-v90-concave", t(_path(R, ("L", 8, 1), ("T", 90), ("L", 8, 1))), False, False),
        ("loop-8R", _square(2 * R, 1), True, True),
        ("loop-8R-3", t(_square(2 * R, 3)), True, True),
        ("loop-7.2R-3", t(_square(1.8 * R, 3)), True, True),
        ("loop-8.8R-3", t(_square(2.2 * R, 3)), True, True),
        ("tails-v90-v90", t(_path(R, ("L", 8, 8), ("T", 90), ("L", 10, 10), ("T", 90), ("L", 8, 8))), False, True),
        ("tails-v90-v45", t(_path(R, ("L", 8, 8), ("T", 90), ("L", 10, 10), ("T", 45), ("L", 8, 8))), False, True),
        ("corners-3", t(_path(R, ("L", 8, 4), ("T", 30), ("L", 2, 1), ("T", -30), ("L", 2, 1), ("T", 30),
                              ("L", 8, 4))), False, True),
        ("corners-4", t(_path(R, ("L", 8, 4), ("T", 30), ("L", 2, 1), ("T", -30), ("L", 2, 1), ("T", 30),
                              ("L", 2, 1), ("T", -30), ("L", 8, 4))), False, True),
        ("fillet-2R-100", t(_path(R, ("L", 8, 4), ("A", 2, 100, 10), ("L", 8, 4))), False, True),
        ("vertex-beside-arc", t(_path(R, ("L", 8, 4), ("T", 60), ("L", 3, 3), ("A", 4, 25, 5), ("L", 8, 4))),
         False, True),
        ("cusp-179.999999", t(_path(R, ("L", 10, 1), ("T", 179.999999), ("L", 10, 1))), False, True),
        ("flat-41-half-gL", flat, False, True),
        ("polygon-96", np.c_[10 * R * np.cos(k96), 10 * R * np.sin(k96)] + np.asarray(O), True, True),
        ("fillet-3R-200", t(_path(R, ("L", 6, 3), ("A", 3, 200, 20), ("L", 6, 3))), False, True),
        ("vertex-85", t(v(85)), False, True),
        ("vertex-95-concave", t(v(95)), False, False),
        ("vertex-50", t(v(50)), False, True),
        # cells far below R beside a vertex: the raise of the factors of the
        # members' template (PQ19); coarse fillets whose middle node reads a vertex inside the fillet (the keys at a tie
        # of read()'s nearest sub-cluster, 10a:1179); two arcs a short gap apart (the fidelity join of cores, S-JOIN)
        ("vertex-fine-cells", t(_path(R, ("L", 8, 4), ("L", 0.1, 10), ("T", 90), ("L", 0.1, 10), ("L", 8, 4))),
         False, True),
        ("fillet-2chord-90", t(_path(R, ("L", 8, 4), ("A", 2, 90, 2), ("L", 8, 4))), False, True),
        ("fillet-3chord-120", t(_path(R, ("L", 8, 4), ("A", 2, 120, 3), ("L", 8, 4))), False, True),
        ("arcs-gap-0.5R", t(_path(R, ("L", 8, 4), ("A", 3, 45, 6), ("L", 0.5, 1), ("A", 3, 45, 6), ("L", 8, 4))),
         False, True),
        ("arcs-gap-1R", t(_path(R, ("L", 8, 4), ("A", 3, 45, 6), ("L", 1, 1), ("A", 3, 45, 6), ("L", 8, 4))),
         False, True),
        ("arcs-gap-2R", t(_path(R, ("L", 8, 4), ("A", 3, 45, 6), ("L", 2, 2), ("A", 3, 45, 6), ("L", 8, 4))),
         False, True),
        # concave fillets of 100 to 150 deg at 1 to 2 R (the metal on the right of a left turn)
        ("cfillet-100-r2-4", t(_path(R, ("L", 8, 4), ("A", 2, 100, 4), ("L", 8, 4))), False, False),
        ("cfillet-120-r1.2-4", t(_path(R, ("L", 8, 4), ("A", 1.2, 120, 4), ("L", 8, 4))), False, False),
        ("cfillet-135-r1-6", t(_path(R, ("L", 8, 4), ("A", 1, 135, 6), ("L", 8, 4))), False, False),
        ("cfillet-150-r1.2-6", t(_path(R, ("L", 8, 4), ("A", 1.2, 150, 6), ("L", 8, 4))), False, False),
    ]
    facing = [("facing-a", t(_path(R, ("L", 12, 6), ("T", 90), ("L", 6, 3))), False, True),
              ("facing-b", t(_path(R, ("L", 12, 6), ("T", 90), ("L", 6, 3)) + [0, 1.5 * R]), False, False)]
    # an S-MERGE pair of UNEQUAL strengths (ruling P2-R42 (2), the review's MINOR-4 and T5): fillets of 45 and 28 deg
    # 3 R apart, the weaker within +-25 % of Theta_merge, the stronger beyond it: merge_near reads the STRONGER one
    # (10a:720:44), so the pinned reading has no S-MERGE band here and the weaker one's would
    merge = ("merge-pair-45-28-g3", t(_path(R, ("L", 8, 4), ("A", 3, 45, 9), ("L", 3, 3), ("A", 3, 28, 6), ("L", 8, 4))),
             False, True)
    single = lambda n, P, c, m: [(n, np.asarray(P, float), c, m)]  # noqa: E731
    return [single(*x) for x in one] + [facing] + [single(*merge)]


def attack_points(R, P, closed, res):
    """an attack chain's points: its ends, every node (input and reading) and its members' edges, each +- EDGE, and a
    grid of R / 8 from -R to T + R (clipped past an open chain's ends, wrapped on a loop: the seam)."""
    T = float(res["T"])
    c = np.sqrt((((np.roll(P, -1, 0) - P) if closed else np.diff(P, axis=0)) ** 2).sum(1))
    base = [0.0, T] + np.r_[0.0, np.cumsum(c)].tolist() + np.asarray(res["s"], float).tolist()
    base += [float(x) for cl in res["clusters"] for x in (cl["a"], cl["b"])]
    q = {b + e for b in base for e in (-EDGE, 0.0, EDGE)} | set(np.arange(-R, T + R, R / 8).tolist())
    return np.array(sorted(q))


POINT_FIELDS = (("code", "|i1"), ("theta", "<f8"), ("L", "<f8"), ("nsub", "<i4"), ("kR", "<f8"), ("band", "|u1"),
                ("mask", "<u4"), ("coarse", "|u1"), ("poly", "|u1"), ("tail", "|u1"))


def point_columns(TAIL, reads):
    """read()'s per-point fields of every chain in order (a null chain's read has no tail: none), tail_cls as TailCode."""
    cols = {f: [] for f, _ in POINT_FIELDS + (("tail_cls", "|i1"),)}
    for n, o in reads:
        for f, dt in POINT_FIELDS:
            cols[f].append(np.zeros(n, dt) if o.get(f) is None else np.asarray(o[f]).astype(dt))
        tc = o.get("tail_cls")
        cols["tail_cls"].append(np.zeros(n, "|i1") if tc is None else np.array([TAIL[str(x)] for x in tc], "|i1"))
    return {f: np.concatenate(v) for f, v in cols.items()}


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main(L, OUT):
    os.environ.update(SUITE_P2_FORM="r19i", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                      SUITE_FAMILIES="families_r12", GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
    for k in ("GUARD19H_RECORD", "GUARD19H_X_UM", "SUITE_INPUT_FILTER_X_UM"):
        os.environ.pop(k, None)   # the record is switched on below, around the statement's calls only
    sys.path[:0] = [L + "/curve-suite", L + "/proofs", HERE]
    import asset_layout as AL
    import guard_r19i as GR
    import harness as H
    mod = H.load(L + "/proofs/classify_r10a_i.py")
    trace = AL.tracer(mod.classify_chain.__code__, AL.cut_line(mod))
    rec_dir = tempfile.mkdtemp(prefix="stageb-fixture-")   # guard_r19i.flush's files: removed at the end
    parts_a, parts_r, reads, qs, index = [], [], [], [], []   # the columns per classification, merged in order

    def classification(ins, points, label):
        """one suite_read of ins (stage A traced to its cut), each chain then read once at its points, recorded."""
        del AL.CAP[:]
        cols_a, cols_r = AL.Columns(), AL.Columns()
        GR.REC_DIR = rec_dir
        sys.settrace(trace)
        try:
            rd = mod.suite_read(ins)
        finally:
            sys.settrace(None)
        if len(AL.CAP) != len(rd):
            raise SystemExit("stageb_fixture: %d chains read, %d captured" % (len(rd), len(AL.CAP)))
        for k, r in enumerate(rd):
            res = r["res"]
            d, res_ = AL.CAP[k]
            assert res_ is res
            d = dict(res, m_in=len(res["record"]["sag"])) if d is None else \
                dict(d, record=res["record"], record_c=res["record_c"])
            oth = [np.asarray(o["P"], float)[:, :2] for j, o in enumerate(ins) if j != k]
            AL.stage_a(cols_a, d, np.concatenate(oth) if oth else [], ins[k].get("metal_left", True), res["guard_X"])
            AL.reading(cols_r, res)
            q = np.asarray(points(k, res), float)
            reads.append((len(q), r["at"](q)))
            qs.append(q)
            index.append(label(k) + [len(q)])
        GR.REC_DIR = ""
        parts_a.append(cols_a.arrays())
        parts_r.append(cols_r.arrays())
    fams = H.FAM.families()

    def family_case(name, c, kind):
        """one case of a map family as the harness builds it, read at its design points [harness.py:221-227]."""
        fam = fams[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        chains = H.build(fam, c, name, 23.7)

        def design(k, res):
            ch = chains[k]
            s, U = H.node_s(ch["P"], ch["closed"]), ch["U"]
            U2 = np.r_[U, U[0] + ch["T"]] if ch["closed"] else U
            return np.interp(np.arange(0.0, fam["chains"][k]["_len"], H.BARS["du_R"] * H.R), U2, s)
        classification([dict(P=ch["P"], closed=ch["closed"]) for ch in chains], design,
                       lambda k: [name, kind, H.tag(c), k])
    for name in sorted(MAP):
        for c in H.cases(False)[:2]:
            family_case(name, c, "map")
    small = AL.load(os.path.join(HERE, "..", "..", "data", "identificationv2", "statement", "asset-small-a.npz"))
    mine = AL.merge(parts_a)
    if sorted(small) != sorted(mine) or any(small[f].dtype != mine[f].dtype or small[f].shape != mine[f].shape or
                                            small[f].tobytes() != mine[f].tobytes() for f in small):
        raise SystemExit("stageb_fixture: the map chains' stage A differs from asset-small-a.npz")
    for name, want in MAP_EXTRA:
        family_case(name, next(c for c in H.cases(False) if H.tag(c) == want), "map-extra")
    for j, group in enumerate(attack_chains(H.R, GR.EPS)):
        ins = [dict(P=P, closed=cl, metal_left=ml) for _, P, cl, ml in group]
        classification(ins, lambda k, res, ins=ins: attack_points(H.R, ins[k]["P"], ins[k]["closed"], res),
                       lambda k, group=group, j=j: [group[k][0], "attack", "classification-%d" % j, k])
    write(L, OUT, AL, GR, AL.merge(parts_a), AL.merge(parts_r), reads, qs, index)
    shutil.rmtree(rec_dir, ignore_errors=True)


def write(L, OUT, AL, GR, arrays_a, arrays_r, reads, qs, index):
    """the fixture's five files (stored .npz members: read with or without zlib; sorted keys; no date, no path)."""
    os.makedirs(OUT, exist_ok=True)
    path = lambda f: os.path.join(OUT, "stageb-fixture-" + f)  # noqa: E731
    AL.save(path("a.npz"), arrays_a, deflate=False)
    AL.save(path("r.npz"), arrays_r, deflate=False)
    off = np.r_[0, np.cumsum([len(q) for q in qs])].astype("<i8")
    AL.save(path("q.npz"), dict(point_columns(AL.TAIL, reads), q=np.concatenate(qs).astype("<f8"), **{"q.off": off}),
            deflate=False)
    want = sorted({"%s:%s:%s%s" % m.groups() for src in SOURCES
                   for m in re.finditer(r"\bk(10a|r6)_(\d+)_(\d+)([a-z]?)\b", open(src).read())})
    sites = {}
    for s in want:
        e, ra = GR._REC.get(s, {}), GR._RAISE.get(s, {})
        sites[s] = [int(e.get("calls", 0)), int(e.get("n", 0)), int(e.get("n_in", 0)), int(e.get("n_flip", 0)),
                    int(ra.get("n_raised", 0)), float(ra.get("max_raise", 1.0))]
    with open(path("rec.json"), "w") as f:
        json.dump(dict(columns=["calls", "values", "inside", "flips", "raised", "max_raise"],
                       flip_exempt=list(FLIP_EXEMPT), sites=sites), f, indent=0, sort_keys=True)
    files = {"stageb-fixture-" + f: sha256(path(f)) for f in ("a.npz", "r.npz", "q.npz", "rec.json")}
    head = dict(tool="test/identificationv2/statement/stageb_fixture.py", chains=len(index), points=int(off[-1]),
                sites=len(sites), sites_called=sum(1 for v in sites.values() if v[0]),
                sites_inside=sum(1 for v in sites.values() if v[2]), files=files,
                rule_lane_sha256={f: sha256(os.path.join(L, f)) for f in RULE_FILES},
                python=platform.python_version(), numpy=np.__version__)
    with open(path("MANIFEST.json"), "w") as f:
        json.dump(dict(head=head, chains=index), f, indent=0, sort_keys=True)
    print(json.dumps(dict(head, bytes=sum(os.path.getsize(path(f)) for f in ("a.npz", "r.npz", "q.npz", "rec.json")))))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(*sys.argv[1:3])
