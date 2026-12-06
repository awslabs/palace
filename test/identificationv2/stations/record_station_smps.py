# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SHARED STATION FIXTURE (package P6, lane P6a, commit a1; rulings P6-R76 Q1, P6-R83): a
PLANTED station list (synthetic, in the station file's form: one .npy a field) holding a station
for every word of the sections builder's fold (sections2d/stations.py _skip and _member) and one
for every adjacent pair of its order, and member stations of every form of the canonical SMP; for
each station THE FOLD'S WORD AND THE SMP'S BYTES MADE BY MAIN'S PYTHON (stations.py _skip,
_member, raw_reading; smp.py canonical, dumps, sha), never typed. The product's twin
(identificationv2stationsmp.cpp StationSmpOf) reads the same files in the C++ default stream
(test-identificationv2stationsmp.cpp) and the builders' suite reads them too
(sections2d/tests/test_station_smp_fixture.py). The product's claim flag STATION-CHECK stands
where check() would refuse (REFUSED by st.bad): the fold's first word, in its place (P6-R83); a
frame check()'s frame_tests refuse is FRAME-NZ, next (P6-R87). Every word and member is planted
twice: walked as planted (n_z = +e_z) and walked the other way (u reversed, n_z = -e_z, every
height negated: the section read by the side times the sign of n_z, P6-R87), with equal words
and bytes; a left-handed and a tilted frame are refused FRAME-NZ.

    python test/identificationv2/stations/record_station_smps.py [--check]
"""

import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, *[os.pardir] * 3))
sys.path.insert(0, os.path.join(ROOT, "examples", "surface_response_library"))
OUT = os.path.join(ROOT, "test", "data", "identificationv2", "stationsmp")

import numpy as np  # noqa: E402

from sections2d import smp as SM, stations as ST  # noqa: E402

R = 1.9
BOX = 3.0 * R  # _steps' box (the header's R)
PROCESS = {"R": R, "profile": dict(SM.PROFILE), "layers": {k: list(v) for k, v in SM.LAYERS.items()},
           "eps_sub": SM.EPS_SUB}
NAN = float("nan")
FIELDS = {  # the StationList fields the twin reads, with the product's dtypes (identificationv2p3btypes.hpp)
    "claim": "<i4", "chain": "<i4", "s": "<f8", "s_lo": "<f8", "s_hi": "<f8", "sub_stretch": "<i4", "kap": "<f8",
    "kR": "<f8", "m_off": "<i8", "m_sheet": "|u1", "m_x_lo": "<f8", "m_x_hi": "<f8", "m_conductor": "<i4",
    "m_relation": "|u1", "h_facing": "<f8", "w_off": "<i8", "w_seg": "<f8", "w_side": "|i1", "flags": "|u1",
    "u": "<f8", "n_m": "<f8", "n_z": "<f8"}
TURN = 1e-3  # a tilted frame: turned about u by this angle (rad)
FRAMES = {  # (u, n_m, n_z): walked as planted, walked the other way, left-handed, tilted (right-handed)
    "up": ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
    "down": ((-1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, -1.0)),
    "left-handed": ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, -1.0)),
    "tilted": ((1.0, 0.0, 0.0), (0.0, math.cos(TURN), math.sin(TURN)), (0.0, -math.sin(TURN), math.cos(TURN)))}
OWN, OTHER = 1, 2  # the relations SAME and OTHER


def station(name, metal=((0, 0.0, 3.0, 1, OWN), (0, -4.0, -0.5, 2, OTHER)), h=NAN, traces=(), rates=None,
            kap=0.01, kR=0.019, length=0.002, flags=0, check=False, side=-1, frame="up", cell=None):
    """one planted station: metal (sheet, x_lo, x_hi, conductor, relation), the facing height h, the traces
    (x0, h0, x1, h1, w_side), each trace's four rates (default 0.0), kap, kR, the cell's length (um), the flags,
    the claim's STATION-CHECK, the substrate side of its sheet, its frame (FRAMES) and its cell's ends about s
    (cell: (lo, hi) offsets; default -+ length / 2)."""
    rates = [[0.0] * 4 for _ in traces] if rates is None else rates
    return dict(name=name, metal=list(metal), h=h, traces=list(traces), rates=rates, kap=kap, kR=kR,
                length=length, flags=flags, check=check, side=side, frame=frame, cell=cell)


def walked_back(c):
    """station c walked the other way: u reversed (n_z = u x n_m = -e_z), every height along n_z negated, the
    rates of the ends along n_m negated (s runs the other way; a height's rate keeps its sign)."""
    def neg(x):
        return x if math.isnan(x) else -x
    traces = [(x0, neg(h0), x1, neg(h1), sd) for x0, h0, x1, h1, sd in c["traces"]]
    rates = [[neg(r[0]), r[1], neg(r[2]), r[3]] for r in c["rates"]]
    return dict(c, name="down:" + c["name"], h=neg(c["h"]), traces=traces, rates=rates, frame="down")


def rim(x, depth, side=1, sheet_y=0.0, into=-1.0):
    """a vertical trace at x from a sheet's plane (y) into its substrate (into: -1 the own, +1 the facing)."""
    return (x, sheet_y, x, sheet_y + into * depth, side)


def floor(x, depth, side=1):
    """the own sheet's floor of a rim at x, depth deep, from x to the box's side on the rim's side."""
    return (x, -depth, BOX, -depth, side) if side > 0 else (-BOX, -depth, x, -depth, side)


NEAR, FAR = 4.8, 5.4  # a step in the near ring [D R, 2.7 R) and one in the far ring
FACING = (1, -1.0, 1.0, 3, OTHER)  # a facing sheet's interval of another conductor
TOUCH = ((0, 0.0, 3.0, 1, OWN), (0, 3.0, 4.0, 2, OTHER))


def cases():
    """the planted stations: every word of the fold, every adjacent pair of its order (the first word wins),
    and members of every SMP form. Not planted (CONTRACT 6): REFUSED:w_seg (the skip's WALL-NOT-STEP first)."""
    W, Fr = 1, (1, 3.0)  # the wall flag; a facing sheet at h 3
    frim = rim(NEAR, BOX - 3.0, sheet_y=3.0, into=1.0)  # a step of the facing sheet into its substrate
    slope = (4.8, 0.0, 5.0, -2.0, 1)
    out = [station("member-plain"), station("member-facing", metal=station("")["metal"] + [FACING], h=2.0),
           station("member-facing-beyond", h=5.69), station("member-kappa", kap=0.3),
           station("member-mirrored", metal=station("")["metal"] + [FACING], h=-2.0, side=1),
           station("member-clipped-merged", metal=((0, 0.0, 3.0, 1, OWN), (0, 2.5, 7.0, 1, OWN), (0, -9.0, -0.5, 2, OTHER))),
           station("member-cell-open", metal=((0, 0.0, 3.0, 1, OWN),)),
           station("member-wall", flags=W, traces=[rim(NEAR, BOX)]),
           station("STATION-CHECK", check=True), station("NOT-SECTION", kap=NAN, kR=NAN),
           station("WEIGHT-0", length=0.0), station("TRUNC-COND", flags=16), station("WALL-CURVED", flags=32),
           station("WALL-SIDE", traces=[rim(NEAR, BOX, side=0)]),
           station("wall-REFUSED:substrate_side", flags=W, traces=[rim(NEAR, BOX)], side=0),
           station("wall-REFUSED:h_facing", flags=W, traces=[rim(NEAR, BOX)], h=-1.0),
           station("WALL-NOT-STEP", flags=W, traces=[slope]), station("WALL", flags=W, traces=[rim(FAR, BOX)]),
           station("WALL-FACING", flags=W, metal=station("")["metal"] + [FACING], h=Fr[1], traces=[frim]),
           station("WALL-FLOOR", flags=W, traces=[rim(NEAR, 2.0), floor(NEAR, 2.0)]),
           station("WALL-NO-RATE", flags=W, traces=[rim(NEAR, BOX)], rates=[[NAN, 0.0, 0.0, 0.0]]),
           station("WALL-RATE", flags=W, traces=[rim(NEAR, BOX)], rates=[[0.1, 0.0, 0.0, 0.0]]),
           station("REFUSED:m_x_lo", metal=((0, 0.5, 3.0, 1, OWN),)),
           station("REFUSED:m_relation", metal=((0, 0.0, 3.0, 1, OWN), (0, -4.0, -0.5, 1, OTHER))),
           station("REFUSED:substrate_side", side=0), station("REFUSED:h_facing", h=-1.0),
           station("REFUSED:content-touch", metal=TOUCH),
           station("REFUSED:content-edge-dropped", metal=((0, 0.0, 4e-7, 1, OWN), (0, 1.0, 3.0, 1, OWN)))]
    bad_rel = ((0, 0.5, 3.0, 1, OWN), (0, -4.0, -0.5, 1, OTHER))
    out += [station("pair-STATION-CHECK-NOT-SECTION", check=True, kap=NAN, kR=NAN),
            station("pair-NOT-SECTION-WEIGHT-0", kap=NAN, kR=NAN, length=0.0),
            station("pair-WEIGHT-0-TRUNC-COND", length=0.0, flags=16),
            station("pair-TRUNC-COND-WALL-CURVED", flags=48),
            station("pair-WALL-CURVED-WALL-SIDE", flags=32, traces=[rim(NEAR, BOX, side=0)]),
            station("pair-WALL-SIDE-substrate_side", flags=W, traces=[rim(NEAR, BOX, side=0)], side=0),
            station("pair-substrate_side-h_facing", flags=W, traces=[rim(NEAR, BOX)], side=0, h=-1.0),
            station("pair-h_facing-WALL-NOT-STEP", flags=W, traces=[slope], h=-1.0),
            station("pair-WALL-WALL-FACING", flags=W, metal=station("")["metal"] + [FACING], h=3.0,
                    traces=[rim(FAR, BOX), frim]),
            station("pair-WALL-FACING-WALL-FLOOR", flags=W, metal=station("")["metal"] + [FACING], h=3.0,
                    traces=[frim, rim(NEAR, 2.0), floor(NEAR, 2.0)]),
            station("pair-WALL-FLOOR-WALL-NO-RATE", flags=W, traces=[rim(NEAR, 2.0), floor(NEAR, 2.0)],
                    rates=[[0.0] * 4, [NAN, 0.0, 0.0, 0.0]]),
            station("pair-WALL-NO-RATE-WALL-RATE", flags=W, traces=[rim(NEAR, BOX), rim(5.0, BOX)],
                    rates=[[NAN, 0.0, 0.0, 0.0], [0.1, 0.0, 0.0, 0.0]]),
            station("pair-WALL-RATE-m_x_lo", flags=W, traces=[rim(NEAR, BOX)], rates=[[0.1, 0.0, 0.0, 0.0]],
                    metal=((0, 0.5, 3.0, 1, OWN),)),
            station("pair-m_x_lo-m_relation", metal=bad_rel),
            station("pair-m_relation-substrate_side", metal=((0, 0.0, 3.0, 1, OWN), (0, -4.0, -0.5, 1, OTHER)),
                    side=0),
            station("pair-substrate_side-h_facing-member", side=0, h=-1.0),
            station("pair-h_facing-content", h=-1.0, metal=TOUCH)]
    out += [walked_back(c) for c in out[:28]]  # every member form and every word, walked the other way
    out += [station("FRAME-NZ-left-handed", frame="left-handed"), station("FRAME-NZ-tilted", frame="tilted"),
            station("pair-STATION-CHECK-FRAME-NZ", check=True, frame="tilted"),
            station("pair-FRAME-NZ-NOT-SECTION", frame="left-handed", kap=NAN, kR=NAN)]
    out += thresholds()
    return out


def thresholds():
    """THE THRESHOLDS (P6-R89 F2, the a1 review's MAJOR-2): a station on each side of every bound a twin could
    move silently, the values by main's arithmetic (asserted here): the near ring's 2.7 R and the grid value
    below it, GAMMA_MAX and the double above, a floor at |h1 - h0| = q, a far end at q, an interval of one
    quantum, a facing sheet at g + oe = a and one quantum below, h_f = 0; a cell end not finite (m2), also with
    kap = kR = NaN (the narrow check's F-b: _skip's order, REFUSED:s_lo before NOT-SECTION)."""
    W, q, oe = 1, SM.QUANTUM_UM, SM.PROFILE["oe"]
    x27, a = SM.NEAR_RING_R * R, SM.qz(SM.A_R * R)
    g, h0 = SM.qz(a - oe), -1.5e-6
    assert SM.qz(x27) == x27 and g + oe == a and abs((h0 + q) - h0) == q and SM.qz(q) == q
    up = math.nextafter(SM.GAMMA_MAX, 1.0)
    facing = station("")["metal"] + [FACING]
    return [station("T-ring-at-2.7R", flags=W, traces=[rim(x27, BOX)]),
            station("T-ring-below-2.7R", flags=W, traces=[rim(SM.qz(x27 - q), BOX)]),
            station("T-rate-at-GAMMA_MAX", flags=W, traces=[rim(NEAR, BOX)], rates=[[SM.GAMMA_MAX, 0.0, 0.0, 0.0]]),
            station("T-rate-above-GAMMA_MAX", flags=W, traces=[rim(NEAR, BOX)], rates=[[up, 0.0, 0.0, 0.0]]),
            station("T-floor-at-q", flags=W, traces=[rim(NEAR, -h0), (NEAR, h0, BOX, h0 + q, 1)]),
            station("T-far-end-at-q", flags=W, traces=[(NEAR, 0.5 * q, NEAR, -q, 1), floor(NEAR, q)]),
            station("T-interval-of-one-quantum", metal=station("")["metal"] + [(1, 0.0, q, 3, OTHER)], h=2.0),
            station("T-facing-at-a", metal=facing, h=g),
            station("T-facing-below-a", metal=facing, h=SM.qz(g - q)),
            station("T-facing-on-the-own-sheet", metal=facing, h=0.0),
            station("T-cell-lo-not-finite", cell=(NAN, 0.001)),
            station("T-cell-hi-not-finite", cell=(-0.001, math.inf)),
            station("T-cell-both-not-finite", cell=(-math.inf, NAN)),
            station("T-cell-lo-not-finite-NOT-SECTION", cell=(NAN, 0.001), kap=NAN, kR=NAN)]


def lists(cs):
    """the planted stations as LIST StationList's fields (one claim and one sub-stretch a station), SubStretches'
    r_off and rate, ClaimSet.flags and the stations' substrate sides."""
    a = {f: [] for f in FIELDS}
    a["m_off"], a["w_off"], r_off, rate, cflags, sides = [0], [0], [0], [], [], []
    for k, c in enumerate(cs):
        a["claim"].append(k), a["chain"].append(0), a["sub_stretch"].append(k)
        s = 1.0 + k
        lo, hi = (-c["length"] / 2, c["length"] / 2) if c["cell"] is None else c["cell"]
        a["s"].append(s), a["s_lo"].append(s + lo), a["s_hi"].append(s + hi)
        a["kap"].append(c["kap"]), a["kR"].append(c["kR"]), a["h_facing"].append(c["h"]), a["flags"].append(c["flags"])
        for f, v in zip(("u", "n_m", "n_z"), FRAMES[c["frame"]]):
            a[f].append(list(v))
        for sheet, x0, x1, cond, rel in c["metal"]:
            a["m_sheet"].append(sheet), a["m_x_lo"].append(x0), a["m_x_hi"].append(x1)
            a["m_conductor"].append(cond), a["m_relation"].append(rel)
        a["m_off"].append(len(a["m_sheet"]))
        for x0, h0, x1, h1, side in c["traces"]:
            a["w_seg"].append([x0, h0, x1, h1]), a["w_side"].append(side)
        a["w_off"].append(len(a["w_side"]))
        rate += [0.0] * (2 * len(c["metal"])) + [r for t in c["rates"] for r in t]
        r_off.append(len(rate))
        cflags.append(8 if c["check"] else 0), sides.append(c["side"])
    arrays = {f: np.array(v, dtype=FIELDS[f]) for f, v in a.items()}
    arrays["w_seg"] = arrays["w_seg"].reshape(-1, 4)
    for f in ("u", "n_m", "n_z"):
        arrays[f] = arrays[f].reshape(-1, 3)
    sub = {"r_off": np.array(r_off, "<i8"), "rate": np.array(rate, "<f8")}
    return arrays, sub, np.array(cflags, "|u1"), np.array(sides, "|i1")


def words(arrays, sub, cflags, sides):
    """per station main's fold loop (stations.py fold: _skip, then _member; a StationRefused or an SMPError is
    REFUSED by its field): its word ('' a member), weight (1-pm quanta) and SMP bytes (smp.dumps) and sha
    (smp.sha). check()'s REFUSED (st.bad) stands for the claim's STATION-CHECK, else for a frame frame_tests
    refuses (FRAME-NZ). The counts are asserted equal to stations.fold's own on the same list."""
    flagged = (cflags[arrays["claim"]] & 8) != 0
    frame_bad = np.zeros(len(flagged), bool)
    for _, _, bad in ST.frame_tests(arrays):
        frame_bad |= bad

    def stations():
        st = ST.Stations(ST.SCHEMA_P3B, {"R": R}, dict(arrays, substrate_side=sides), sub=sub)
        st.bad[:] = flagged | frame_bad
        return st
    st, out = stations(), []
    wq = st.weight_quanta()
    for k in range(st.n):
        m = None
        try:
            why = ST._skip(st, k, wq)
            if why is None:
                m, h = ST._member(st, k, PROCESS, {})
        except (ST.StationRefused, SM.SMPError) as e:
            why = "REFUSED:" + getattr(e, "field", "content")
        why = ("STATION-CHECK" if flagged[k] else "FRAME-NZ") if why == "REFUSED" else why
        out.append(dict(cause=why or "", weight_pm=int(wq[k]), bytes=SM.dumps(m) if m else "",
                        sha256=SM.sha(m) if m else "", effective_side=ST.effective_side(st, k) if m else 0))
    f = ST.fold(stations(), PROCESS)
    got = {}
    for o in out:
        key = "REFUSED" if o["cause"].startswith("REFUSED:") or o["cause"] in ("STATION-CHECK", "FRAME-NZ") else o["cause"]
        if key:
            got[key] = got.get(key, 0) + 1
    assert got == {k: v[0] for k, v in f["skipped"].items()}, (got, f["skipped"])
    assert [o["sha256"] for o in out if not o["cause"]] == [f["shas"][j] for j in f["problem_of"] if j >= 0]
    return out


def npy(x):
    """an array's .npy bytes as NumPy writes them (format 1.0: the same bytes at every run)."""
    import io
    b = io.BytesIO()
    np.lib.format.write_array(b, np.ascontiguousarray(x), version=(1, 0), allow_pickle=False)
    return b.getvalue()


def files():
    cs = cases()
    arrays, sub, cflags, sides = lists(cs)
    out = {"StationList.%s.npy" % f: npy(v) for f, v in arrays.items()}
    out.update({"SubStretches.%s.npy" % f: npy(v) for f, v in sub.items()})
    out["ClaimSet.flags.npy"], out["StationRecord.substrate_side.npy"] = npy(cflags), npy(sides)
    rows = [dict(name=c["name"], **w) for c, w in zip(cs, words(arrays, sub, cflags, sides))]
    by = {r["name"]: r for r in rows}
    for r in rows:  # walked the other way: the word and the bytes of the station as planted (P6-R87)
        if r["name"].startswith("down:"):
            up = by[r["name"][5:]]
            assert (r["cause"], r["bytes"], r["weight_pm"]) == (up["cause"], up["bytes"], up["weight_pm"]), r["name"]
    doc = {"schema": "p6a-station-smp-fixture-1", "R_header": R, "length_scale": 1.0, "unit_m": 1e-6,
           "process": PROCESS, "stations": rows}
    out["expected.json"] = (json.dumps(doc, indent=1, sort_keys=True) + "\n").encode()
    man = ["# THE SHARED STATION FIXTURE (P6 lane P6a, commit a1; P6-R76 Q1, P6-R83, P6-R87): "
           "test/identificationv2/stations/record_station_smps.py with main's sections2d stations.py and smp.py; "
           "synthetic, no chip data; re-made byte for byte by --check", "# file\tbytes\tsha256"]
    man += ["%s\t%d\t%s" % (n, len(b), hashlib.sha256(b).hexdigest()) for n, b in sorted(out.items())]
    out["MANIFEST.tsv"] = ("\n".join(man) + "\n").encode()
    return out


def main():
    fs = files()
    if "--check" in sys.argv[1:]:
        same = all(os.path.exists(os.path.join(OUT, n)) and open(os.path.join(OUT, n), "rb").read() == b
                   for n, b in fs.items())
        print("station fixture", "equal" if same else "DIFFERS")
        return 0 if same else 1
    os.makedirs(OUT, exist_ok=True)
    for n, b in fs.items():
        with open(os.path.join(OUT, n), "wb") as f:
            f.write(b)
    print("wrote %d files to %s" % (len(fs), OUT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
