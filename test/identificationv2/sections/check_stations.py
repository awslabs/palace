# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""[identification v2, package P3b, commit 0 part 4; note 11.7, 11.9, 12.9 with errata E2, E5, E6, E11, E12] A COMPLETE STATION
RECORD: the rules of 11.9 on the station files (11.8) of record_stations.py; the first broken rule of each kind is
reported with its field and station (row) and the record is REFUSED (rc 1), never repaired. --plant plants one fault a
rule in a copy held in memory and checks that each is reported (rc 0 only when every planted fault is caught).
A PRODUCT PASS'S FILES (P3B-R48, erratum E14; run_facts: ../chain_loop.npy and ../perimeter.json beside stations/):
the stage writes its nondimensional numbers times k (mesh units), s and x rounded once each and separately, so three
rules read DERIVED FORWARD BOUNDS there (the recorder's files keep TAU): the rate rule |x1 - x0 - r ds| <= the stage's
guard tau max(1, |x1| / k) + |r| U (|s1| + |s0|) + 2 U (|x1| + |x0| + |r ds|) (rate_bound; U the unit round-off); the
cell count within the rounding of 4 v l / t, 4 v U (|s_ev0| + |s_ev1|) / t + 4 U of it, and of each narrow width's
4 |r| l / tol (t_rule, narrow_expected's side); and a stretch through its loop's start shares ONE event stored as L
and 0 (loop_starts). Measured on the two chips' product files (8b): largest over bound 0.873 | 0.973 (metal rate),
0.181 | 0.416 (walls), 0.834 | 0.820 (cell count). Round-off guards, not tolerances: no value reads them. THE FILE'S
FORM HIDES WHAT THE STAGE'S CHECK SEES on the highest-rate ends (P3B-R49): the bound exceeds the stage's guard by more
than 2 on 33,440 of 11,527,607 | 138,281 of 13,564,975 metal-end station pairs (factor up to 167 | 600; rates above
about 2e3: ends crossing the whole reach within about 1e-3 um); the largest bound there 1.52e-6 um = 4.0e-5 t |
5.46e-6 um = 1.44e-4 t. There the stage's in-memory check (every product run) is the check of record. Teeth: a rate
error at 1.01 d_min (the in-memory check's smallest) is refused on the lowest-rate sub-stretch, 0.5 and 0.1 d_min
pass; on the first chip's highest-rate end it is refused from about 64 d_min.
FLAGGED CLAIMS (P3B-R55 (2), R56, erratum E17): beside a product pass's stations/ the claims flagged STATION-CHECK
(../ClaimSet.flags.npy bit 3) have their stretches excluded by that flag and counted (excluded_by_flag, with the
unflagged stations the stretch-wide cut takes beside them); the rest is checked as before. A flag without a finding in
the header's check_findings, or a finding without a flag, is refused (MINORS-OWED 82).
usage: check_stations.py DIR R T_R [--plant]"""
import hashlib
import json
import os
import sys

import numpy as np

TAU = 1e-9
U = np.finfo(float).eps / 2  # the unit round-off of a float64 (P3B-R48 (2): the rounding of a product file's form)
CHECK_SLACK = 1e-9      # the check's ONE round-off slack (relative; erratum E13): t / 8 and the narrow eighth alike
NARROW_EPS, C_GAP, C_STRIP = 0.01, 1.76, 0.53   # erratum E11 (TS-R6; CLAUSE.md b2378879eda51739 (a)): record_stations.py's


def load(d):
    """the header and every array it lists, checked against the header's dtype, shape and sha256 (a missing or altered
    array: a refusal naming it)."""
    h = json.load(open(os.path.join(d, "header.json")))
    A, bad = {}, []
    for e in h["arrays"]:
        p = os.path.join(d, e["file"])
        if not os.path.exists(p):
            bad.append("array %s: missing" % e["file"])
            continue
        a = np.load(p, allow_pickle=False)
        if a.dtype.str != e["dtype"] or list(a.shape) != e["shape"] or hashlib.sha256(a.tobytes()).hexdigest() != e["sha256"]:
            bad.append("array %s: dtype / shape / sha256 differ from the header" % e["file"])
        A[(e["list"], e["name"])] = a
    return h, A, bad


def _first(out, mask, what):
    """one finding per broken rule: the rule's words and the first row breaking it."""
    m = np.asarray(mask)
    if m.any():
        out.append("%s (first at row %d; %d rows)" % (what, int(np.argmax(m)), int(m.sum())))


def run_facts(d):
    """THE RUN'S FACTS BESIDE A PRODUCT PASS'S stations/ (P3B-R48): the loop flag of each chain (../chain_loop.npy) and
    the stage's guard in file units (../perimeter.json: its Nondimensional Tolerance times MeshLengthRelativeScale k);
    None beside the recorder's files (no stretch of its passes a loop's start; its guard is TAU)."""
    up = os.path.dirname(os.path.abspath(d))
    p, c = os.path.join(up, "perimeter.json"), os.path.join(up, "chain_loop.npy")
    if not (os.path.exists(p) and os.path.exists(c)):
        return None
    with open(p) as f:
        per = json.load(f)
    k = float(per["MeshLengthRelativeScale"])
    return {"loop": np.load(c).astype(bool), "k": k, "tau": float(per["Nondimensional"]["Tolerance"]) * k}


def loop_starts(chain, lo, hi, run):
    """the rows i (of i, i + 1) where a stretch passes its loop's start (erratum E14): the chain's loop flag set, hi[i]
    the chain's length as written (its largest hi) and lo[i + 1] = 0.0: ONE event stored as L and 0."""
    if run is None or len(chain) < 2:
        return np.zeros(max(len(chain) - 1, 0), bool)
    L = np.zeros(int(chain.max()) + 1)
    np.maximum.at(L, chain, hi)
    c = chain[1:]
    return (c == chain[:-1]) & run["loop"][c] & (lo[1:] == 0.0) & (hi[:-1] == L[c])


def rules_header(h, R, t_R):
    out = []
    if h.get("schema") != "p3b-stations-1" or not str(h.get("units", "")).startswith("mesh units"):
        out.append("header: schema or units differ from 'p3b-stations-1' / mesh units")
    if abs(h.get("R", -1) - R) > TAU * R or abs(h.get("t_R", -1) - t_R) > TAU or abs(h.get("delta", -1) - t_R * R / 8) > TAU * R:
        out.append("header: R, t_R or delta differ from the builder's")
    return out


def rules_cells(S, B, t, run=None):
    """weights, the partition of each stretch (shared ends ONE number; a loop's start L and 0, E14), s in its cell, the
    sort, the rule v w / 2 <= t/8, the sub-stretch index and its cell, station0 / n_cells."""
    out, n, nb = [], len(S["s"]), len(B["s_ev0"])
    _first(out, ~(S["s_hi"] - S["s_lo"] > 0), "StationList.s_hi - s_lo: a weight not positive")
    _first(out, (S["s"] < S["s_lo"]) | (S["s"] > S["s_hi"]), "StationList.s: outside its cell [s_lo, s_hi]")
    same = (S["claim_kind"][1:] == S["claim_kind"][:-1]) & (S["stretch"][1:] == S["stretch"][:-1])
    same &= ~loop_starts(S["chain"], S["s_lo"], S["s_hi"], run)
    _first(out, same & (S["s_lo"][1:] != S["s_hi"][:-1]), "StationList.s_lo: a cell of a stretch does not start where the one before ends (bit for bit)")
    key = S["claim_kind"].astype(np.int64) * (1 << 40) + S["stretch"].astype(np.int64)
    _first(out, np.diff(key) < 0, "StationList: rows not sorted by (claim_kind, stretch)")
    j = S["sub_stretch"].astype(np.int64)
    _first(out, (j < 0) | (j >= nb), "StationList.sub_stretch: not an id of LIST SubStretches")
    j = np.clip(j, 0, max(nb - 1, 0))
    _first(out, (B["s_ev0"][j] > S["s_lo"]) | (S["s_hi"] > B["s_ev1"][j]), "StationList.sub_stretch: its sub-stretch does not hold the cell")
    _first(out, (B["chain"][j] != S["chain"]) | (B["stretch"][j] != S["stretch"]) | (B["claim_kind"][j] != S["claim_kind"]),
           "StationList.sub_stretch: its sub-stretch lies on another chain or stretch")
    eps = 4.0 * np.finfo(float).eps * np.maximum(1.0, np.abs(S["s"]))      # the stored ends' rounding
    _first(out, B["v"][j] * (S["s_hi"] - S["s_lo"] - eps) / 2 > t / 8 * (1 + CHECK_SLACK), "StationList: the rule v (s_hi - s_lo) / 2 <= t/8 fails")
    if int(B["n_cells"].sum()) != n:
        out.append("SubStretches.n_cells: their sum differs from the station count")
    else:
        loc = np.arange(n) - np.repeat(np.cumsum(B["n_cells"]) - B["n_cells"], B["n_cells"])
        _first(out, np.repeat(B["station0"], B["n_cells"]) + loc != np.arange(n),
               "SubStretches.station0 / n_cells: its stations are not station0 .. station0 + n_cells - 1")
        _first(out, np.repeat(np.arange(nb), B["n_cells"]) != S["sub_stretch"],
               "SubStretches.station0: a station's sub_stretch is not the sub-stretch listing it")
    return out


def rules_frame(S, B):
    """u, n_m unit and orthogonal, n_z = u x n_m, n_m the sub-stretch's; x on a straight line with s along a sub-stretch;
    every value finite but kap / kR (rules_kap: NaN = no SECTION reading; h_facing NaN = no facing sheet)."""
    out = []
    for k in ("s", "s_lo", "s_hi", "x", "u", "n_m", "n_z", "m_x_lo", "m_x_hi", "w_seg"):
        fin = np.isfinite(S[k])  # all over a row's columns; an empty field (no walls) reads
        fin = fin.all(axis=tuple(range(1, fin.ndim))) if fin.ndim > 1 else fin
        _first(out, ~fin, "StationList.%s: a value not finite" % k)
    nu, nn = np.linalg.norm(S["u"], axis=1), np.linalg.norm(S["n_m"], axis=1)
    _first(out, (np.abs(nu - 1) > TAU) | (np.abs(nn - 1) > TAU) | (np.abs((S["u"] * S["n_m"]).sum(1)) > TAU),
           "StationList.u / n_m: not unit or not orthogonal within tau_id")
    _first(out, np.abs(np.cross(S["u"], S["n_m"]) - S["n_z"]).max(axis=1) > TAU, "StationList.n_z: not u x n_m")
    j = S["sub_stretch"].astype(np.int64)
    _first(out, np.abs(B["n_m"][j] - S["n_m"]).max(axis=1) > TAU, "StationList.n_m: not its sub-stretch's n_m")
    f = np.r_[True, j[1:] != j[:-1]]
    i0 = np.maximum.accumulate(np.where(f, np.arange(len(j)), 0))
    d = S["x"] - S["x"][i0]
    _first(out, np.abs(d - S["u"] * (S["s"] - S["s"][i0])[:, None]).max(axis=1) > TAU * np.maximum(1, np.abs(S["s"])),
           "StationList.x: not on the straight kept piece at s (x - x_first != u (s - s_first))")
    return out


def rules_kap(S, R):
    """erratum E12, P3B-R41 (1): kap and kR NaN together (NaN = no SECTION reading at the station: exempt from 'finite',
    counted by the recorder's summary), never infinite, kap = kR / R where read; a kap of exactly 0 on EVERY station of a
    chip is a finding (a default, not the statement's reading)."""
    out, kap, kR = [], S["kap"], S["kR"]
    _first(out, np.isnan(kap) != np.isnan(kR), "StationList.kap / kR: one NaN without the other")
    _first(out, np.isinf(kap) | np.isinf(kR), "StationList.kap / kR: infinite")
    f = np.isfinite(kap) & np.isfinite(kR)
    _first(out, f & (np.abs(kap * R - kR) > TAU * np.maximum(1.0, np.abs(kR))), "StationList.kap: not kR / R")
    if len(kap) and np.all(kap == 0.0):
        out.append("StationList.kap: exactly 0 on every station (a default, not the statement's reading)")
    return out


def _csr(out, S, c, keys):
    o, n = S[c + "_off"], len(S["s"])
    if len(o) != n + 1 or o[0] != 0 or np.any(np.diff(o) < 0) or any(len(S[k]) != o[-1] for k in keys):
        out.append("StationList.%s_off: not a CSR over %s" % (c, ", ".join(keys)))
        return None
    return np.repeat(np.arange(n), np.diff(o))


def rules_content(S, B, h, a):
    """the metal intervals (ends in the box, ordered, own sheet first with the own interval at x = 0: n_m into the metal;
    conductor ids in [0, n_conductors); relation / law / sheet words), the wall segments (in the box; flags; sides), the
    image CSR, and the wall bits of the station = its segments'."""
    out = []
    r = _csr(out, S, "m", ("m_sheet", "m_x_lo", "m_x_hi", "m_conductor", "m_relation", "m_law"))
    if r is not None:
        _first(out, ~(S["m_x_lo"] < S["m_x_hi"]) | (np.abs(S["m_x_lo"]) > a * (1 + TAU)) | (np.abs(S["m_x_hi"]) > a * (1 + TAU)),
               "StationList.m_x_lo / m_x_hi: an interval empty or outside abs(x) <= a")
        _first(out, (S["m_conductor"] < 0) | (S["m_conductor"] >= h["n_conductors"]), "StationList.m_conductor: outside [0, n_conductors)")
        _first(out, ~np.isin(S["m_relation"], (1, 2)) | ~np.isin(S["m_law"], (0, 1)) | ~np.isin(S["m_sheet"], (0, 1)),
               "StationList.m_relation / m_law / m_sheet: a word outside the list's")
        own0 = np.zeros(len(S["s"]), bool)
        np.logical_or.at(own0, r, (S["m_sheet"] == 0) & (S["m_x_lo"] == 0.0) & (S["m_x_hi"] > 0) & (S["m_relation"] == 1))
        _first(out, ~own0, "StationList.m_*: no own-sheet interval [0, x > 0] of relation SAME (n_m not into the metal)")
    w = _csr(out, S, "w", ("w_seg", "w_flags", "w_side"))
    if w is not None:
        _first(out, np.abs(S["w_seg"]).max(axis=1, initial=0) > a * (1 + TAU) if len(S["w_seg"]) else np.zeros(0, bool),
               "StationList.w_seg: a segment end outside the box")
        _first(out, ~np.isin(S["w_side"], (-1, 0, 1)), "StationList.w_side: not +1 / -1 / 0")
        fl = np.zeros(len(S["s"]), np.uint8)
        np.bitwise_or.at(fl, w, S["w_flags"] & 3)
        _first(out, (S["flags"] & 3) != fl, "StationList.flags bits 0-1: the wall bits differ from its segments' (w_flags)")
    _csr(out, S, "i", ("i_x", "i_h", "i_parity"))
    return out


def rate_bound(x1, x0, r, ds, s1, s0, run):
    """THE RATE RULE'S DERIVED FORWARD BOUND (P3B-R48 (2)) on |x1 - x0 - r ds|: the guard (TAU max(1, |x1|) on the
    recorder's files; on a product pass the stage's own, tau max(1, |x1| / k) in file units) and, on a product pass, the
    rounding of the files' form: s and x are scaled to mesh units separately and rounded once each (U a value), so ds
    carries U (|s1| + |s0|), multiplied by |r|, and the rule's arithmetic 2 U (|x1| + |x0| + |r ds|)."""
    if run is None:
        return TAU * np.maximum(1.0, np.abs(x1))
    sc = (np.abs(s1) + np.abs(s0))[:, None]
    return (run["tau"] * np.maximum(1.0, np.abs(x1) / run["k"]) + np.abs(r) * U * sc
            + 2 * U * (np.abs(x1) + np.abs(x0) + np.abs(r * ds[:, None])))


def rules_rates(S, B, run=None):
    """every interval end of a station = the one of the station before it in its sub-stretch moved by its rate x the
    distance (the content's order: m_x_lo, m_x_hi of each interval, then x0, h0, x1, h1 of each segment); one content
    count a sub-stretch."""
    out, j = [], S["sub_stretch"].astype(np.int64)
    nm, nw = np.diff(S["m_off"]), np.diff(S["w_off"])
    _first(out, np.diff(B["r_off"])[j] != 2 * nm + 4 * nw, "SubStretches.r_off: its rate count differs from its stations' content")
    same = j[1:] == j[:-1]
    _first(out, same & ((nm[1:] != nm[:-1]) | (nw[1:] != nw[:-1])), "StationList: two stations of one sub-stretch hold different contents")
    if out:
        return out
    ds = np.r_[0.0, np.diff(S["s"])]
    for c, keys, w in (("m", ("m_x_lo", "m_x_hi"), 2), ("w", ("w_seg",), 4)):
        o = S[c + "_off"]
        row = np.repeat(np.arange(len(j)), np.diff(o))
        k = np.arange(len(row)) - np.repeat(o[:-1], np.diff(o))
        m = np.r_[False, same][row]
        p, q, i = np.arange(len(row))[m], (o[row - 1] + k)[m], row[m]
        base = B["r_off"][j[i]] + (0 if c == "m" else 2 * nm[i]) + w * k[m]
        X = np.c_[S["m_x_lo"], S["m_x_hi"]] if c == "m" else S["w_seg"]
        rt = B["rate"][base[:, None] + np.arange(w)[None, :]] if len(base) else np.zeros((0, w))
        err = (np.abs(X[p] - X[q] - rt * ds[i][:, None])
               - rate_bound(X[p], X[q], rt, ds[i], S["s"][i], S["s"][i - 1], run))
        _first(out, (err > 0).any(axis=1), "StationList.%s: an end not moved by its rate x the distance (SubStretches.rate)" % "/".join(keys))
    return out


def t_rule(B, t, run=None, side=0):
    """the t-rule's cells max(1, ceil(4 v l / t)); side -1 / +1 moves 4 v l / t by its rounding on a product pass
    (P3B-R48 (2): l from s_ev0, s_ev1 rounded once each, 4 v U (|s_ev0| + |s_ev1|) / t, and 4 U of the quotient)."""
    x = 4.0 * B["v"] * (B["s_ev1"] - B["s_ev0"]) / t
    b = 4.0 * B["v"] * U * (np.abs(B["s_ev0"]) + np.abs(B["s_ev1"])) / t + 4 * U * x if run else 0.0 * x
    return np.maximum(1, np.ceil(x + side * b - 1e-12)).astype(np.int64)


def rules_sub(S, B, t, run=None):
    """LIST SubStretches: events ordered and shared (ONE number), kinds and kept-node indices (erratum E5), a stretch
    bounded by STRETCH-END events, v = the largest rate magnitude, n_cells by the rule, the wall bits = its stations'."""
    out, nb = [], len(B["s_ev0"])
    _first(out, ~(B["s_ev0"] < B["s_ev1"]), "SubStretches.s_ev0 / s_ev1: not s_ev0 < s_ev1")
    same = (B["claim_kind"][1:] == B["claim_kind"][:-1]) & (B["stretch"][1:] == B["stretch"][:-1])
    _first(out, same & ~loop_starts(B["chain"], B["s_ev0"], B["s_ev1"], run) & (B["s_ev0"][1:] != B["s_ev1"][:-1]),
           "SubStretches.s_ev0: an event not shared bit for bit with the sub-stretch before")
    _first(out, np.r_[True, ~same] & (B["ev_kind0"] != 0), "SubStretches.ev_kind0: a stretch's first event not STRETCH-END")
    _first(out, np.r_[~same, True] & (B["ev_kind1"] != 0), "SubStretches.ev_kind1: a stretch's last event not STRETCH-END")
    for e in "01":
        k, nd = B["ev_kind" + e], B["ev_node" + e]
        _first(out, (k > 5) | ((k == 1) != (nd >= 0)), "SubStretches.ev_node%s: -1 unless ev_kind%s is KEPT-NODE, an index there" % (e, e))
    _first(out, same & ((B["ev_kind0"][1:] != B["ev_kind1"][:-1]) | (B["ev_node0"][1:] != B["ev_node1"][:-1])),
           "SubStretches.ev_kind / ev_node: a shared event of two kinds or nodes")
    o = B["r_off"]
    mx = np.zeros(nb)
    np.maximum.at(mx, np.repeat(np.arange(nb), np.diff(o)), np.abs(B["rate"]))
    _first(out, np.abs(B["v"] - mx) > TAU * np.maximum(1.0, mx), "SubStretches.v: not the largest rate magnitude")
    _first(out, t_rule(B, t, run, -1) > B["n_cells"], "SubStretches.n_cells: below max(1, ceil(4 v l / t))")
    fl = np.zeros(nb, np.uint8)
    np.bitwise_or.at(fl, S["sub_stretch"].astype(np.int64), S["flags"] & 3)
    _first(out, fl != B["wall"], "SubStretches.wall: not its stations' wall bits")
    return out


def narrow_expected(S, B, t, a, run=None, side=0):
    """erratum E11 (CLAUSE.md (b), (e)) on SECTION stretches (claim kind 0, E11b): per sub-stretch its narrow widths at
    its first station (g the largest own-sheet m_x_hi in (-a, 0), w the own row from m_x_lo = 0 when m_x_hi < a), each moved to the two events by its m_x_hi rate;
    the cells they ask (1 where none; a width closing on the sub-stretch asks none and is counted) and the largest
    half-cell move |r| l / (2 n_cells) in eighths of tol(d_min) = min(t, eps d_min / c)."""
    nb, k, mo = len(B["s_ev0"]), B["station0"].astype(np.int64), S["m_off"].astype(np.int64)
    cnt = mo[k + 1] - mo[k]
    sub = np.repeat(np.arange(nb), cnt)
    j = np.arange(int(cnt.sum())) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    row = mo[k][sub] + j
    sh, lo, hi = S["m_sheet"][row], S["m_x_lo"][row], S["m_x_hi"][row]
    r = B["rate"][B["r_off"].astype(np.int64)[sub] + 2 * j + 1]
    sh = np.where(B["claim_kind"][sub] == 0, sh, 255)               # erratum E11b: section stretches only
    need, move, closing = np.ones(nb, np.int64), np.zeros(nb), 0
    for sel, sign, c in (((sh == 0) & (hi < 0) & (hi > -a), -1.0, C_GAP), ((sh == 0) & (lo == 0) & (hi < a), 1.0, C_STRIP)):
        q = np.nonzero(sel)[0]
        q = q[np.lexsort((hi[q], sub[q]))]
        q = q[np.r_[sub[q][1:] != sub[q][:-1], True]] if len(q) else q      # the largest m_x_hi of each sub-stretch
        b, d, rr = sub[q], sign * hi[q], sign * r[q]
        dm = np.minimum(d + rr * (B["s_ev0"][b] - S["s"][k[b]]), d + rr * (B["s_ev1"][b] - S["s"][k[b]]))
        # P3B-R55 (1), erratum E16: a product pass's width closes at d_min <= the stage's guard tau_id (run's tau);
        # side -1 / +1 move the guard by the rounding of d_min (closing more / less); the recorder's files: 0.
        g = 0.0 if run is None else run["tau"] - side * U * (np.abs(rr) * (np.abs(B["s_ev0"][b]) + np.abs(B["s_ev1"][b])
                                                                + 2 * np.abs(S["s"][k[b]])) + 2 * np.abs(d))
        ok, closing = dm > g, closing + int((dm <= g).sum())
        b, rr, tol, dd, sst = b[ok], np.abs(rr[ok]), np.minimum(t, NARROW_EPS * dm[ok] / c), d[ok], S["s"][k[b[ok]]]
        ell = B["s_ev1"][b] - B["s_ev0"][b]
        xn = 4.0 * rr * ell / tol
        if run is not None and side:  # P3B-R48 (2): 4 |r| l / tol moved by the rounding of l and of d_min
            se = np.abs(B["s_ev0"][b]) + np.abs(B["s_ev1"][b])
            rel = np.where(tol < t, (rr * U * (se + 2 * np.abs(sst)) + 2 * U * np.abs(dd)) / dm[ok], 0.0)
            xn = xn + side * (4.0 * rr * U * se / tol + xn * (4 * U + rel))
        np.maximum.at(need, b, np.maximum(1, np.ceil(xn - 1e-12)).astype(np.int64))
        np.maximum.at(move, b, rr * ell / (2.0 * B["n_cells"][b]) / (tol / 8.0))
    return need, move, closing


def rules_narrow(S, B, t, a, run=None):
    """erratum E11's eighth rule: n_cells = max(the t-rule's, each narrow width's cells), and no narrow width moves more
    than an eighth of its tolerance within half a cell (the rounding allowed)."""
    out = []
    lo = np.maximum(t_rule(B, t, run, -1), narrow_expected(S, B, t, a, run, -1)[0])
    hi = np.maximum(t_rule(B, t, run, +1), narrow_expected(S, B, t, a, run, +1)[0])
    need, move, _ = narrow_expected(S, B, t, a, run)
    _first(out, (B["n_cells"] < lo) | (B["n_cells"] > hi), "SubStretches.n_cells: not max(the t-rule's, each narrow width's cells) (E11)")
    _first(out, move > 1.0 + CHECK_SLACK, "StationList.m_x_hi: a narrow width moves above an eighth of its tolerance in half a cell (E11)")
    return out


def rules_claims(S):
    """the claim of every station is an id; the claim's bits (S_TAPER, TAPER_NB, TRUNC_COND) are the same on all its
    stations (TRUNC_COND exactly on the stations of TRUNC-COND claims, as far as the file can show it)."""
    out, c = [], S["claim"].astype(np.int64)
    _first(out, c < 0, "StationList.claim: no claim holds the station's point")
    o = np.argsort(c, kind="stable")
    cs, fs = c[o], S["flags"][o] & 28
    _first(out, (cs[1:] == cs[:-1]) & (fs[1:] != fs[:-1]), "StationList.flags bits 2-4: two stations of one claim differ")
    return out


def check(h, A, R, t_R, run=None):
    """every rule of 11.9 that the files can show; [] = a complete station record (run: run_facts of a product pass)."""
    S = {k: v for (l, k), v in A.items() if l == "StationList"}
    B = {k: v for (l, k), v in A.items() if l == "SubStretches"}
    t, a = t_R * R, h["a_R"] * R
    out = rules_header(h, R, t_R)
    for f in (lambda: rules_cells(S, B, t, run), lambda: rules_frame(S, B), lambda: rules_kap(S, R),
              lambda: rules_content(S, B, h, a),
              lambda: rules_rates(S, B, run), lambda: rules_sub(S, B, t, run), lambda: rules_narrow(S, B, t, a, run),
              lambda: rules_claims(S)):
        try:
            out += f()
        except (IndexError, ValueError, KeyError) as e:
            out.append("a rule could not be read: %s: %s" % (type(e).__name__, e))
    return out


def _plants(A):
    """one planted fault a rule (in copies): (name, the field its finding must name, the change)."""
    S = lambda k: ("StationList", k)                                      # noqa: E731
    B = lambda k: ("SubStretches", k)                                     # noqa: E731
    n1 = np.nonzero(A[B("n_cells")] > 1)[0]
    i = int(A[B("station0")][n1[0]]) if len(n1) else 0
    def put(key, idx, val):
        def f(C):
            C[key] = C[key].copy()
            C[key][idx] = val(C[key][idx])
        return f
    return [("partition", "s_lo", put(S("s_lo"), i + 1, lambda v: np.nextafter(v, np.inf))),
            ("weight zero", "s_hi - s_lo", put(S("s_hi"), 0, lambda v: A[S("s_lo")][0])),
            ("n_m flipped", "n_m", put(S("n_m"), i, lambda v: -v)),
            ("conductor id", "m_conductor", put(S("m_conductor"), 0, lambda v: v + 10 ** 6)),
            ("wall bit", "flags bits 0-1", put(S("flags"), i, lambda v: v ^ 1)),
            ("rate", "rate", put(B("rate"), int(A[B("r_off")][int(A[S("sub_stretch")][i])]), lambda v: v + 1e-3)),
            ("kept node", "ev_node0", put(B("ev_node0"), 0, lambda v: 3)),
            ("rule", "n_cells", put(B("v"), int(A[S("sub_stretch")][i]), lambda v: 2.0 * v + 1.0)),
            ("side", "w_side" if len(A[S("w_side")]) else "claim", put(S("w_side"), 0, lambda v: 2) if len(A[S("w_side")]) else put(S("claim"), 0, lambda v: -1)),
            ("claim", "claim", put(S("claim"), len(A[S("claim")]) - 1, lambda v: -1)),
            ("sub-stretch", "sub_stretch", put(S("sub_stretch"), i, lambda v: v + 1)),
            ("sort", "sorted", put(S("stretch"), 0, lambda v: 2 ** 30)),
            ("kap all 0", "exactly 0 on every station", _all_zero_kap)]


def _all_zero_kap(C):
    """P3B-R41 (1)'s plant: kap = kR = 0 on every station (the files of 6c)."""
    for k in ("kap", "kR"):
        C[("StationList", k)] = np.zeros_like(C[("StationList", k)])


def _narrow_plant(A, t, a):
    """erratum E11's plant: a sub-stretch whose narrow width binds given the t-rule's cells alone (none: no plant)."""
    S = {k: v for (l, k), v in A.items() if l == "StationList"}
    B = {k: v for (l, k), v in A.items() if l == "SubStretches"}
    nt = np.maximum(1, np.ceil(4.0 * B["v"] * (B["s_ev1"] - B["s_ev0"]) / t - 1e-12)).astype(np.int64)
    b = np.nonzero(narrow_expected(S, B, t, a)[0] > nt)[0]
    if not len(b):
        return []
    def f(C):
        C[("SubStretches", "n_cells")] = C[("SubStretches", "n_cells")].copy()
        C[("SubStretches", "n_cells")][b[0]] = nt[b[0]]
    return [("narrow width", "each narrow width's cells", f)]


STATION_CHECK = 8  # ClaimSet.flags bit 3 (P3B-R55 (2), R56; erratum E17): a finding of the stage's check names it


def flagged_claims(d):
    """the claims a product pass flagged STATION-CHECK (../ClaimSet.flags.npy beside its stations/); None without it."""
    p = os.path.join(os.path.dirname(os.path.abspath(d)), "ClaimSet.flags.npy")
    return (np.load(p) & STATION_CHECK) != 0 if os.path.exists(p) else None


def without_stretches(A, drop):
    """the record less every stretch (claim kind, stretch id) that holds a station of a flagged claim (drop: its
    stations' mask): its stations with their m / w / i rows, its sub-stretches with their rates, station0 renumbered."""
    S, B = lambda k: A[("StationList", k)], lambda k: A[("SubStretches", k)]
    key = S("claim_kind").astype(np.int64) * (1 << 32) + S("stretch").astype(np.int64)
    bad = np.isin(key, np.unique(key[drop]))
    kb = ~np.isin(B("claim_kind").astype(np.int64) * (1 << 32) + B("stretch").astype(np.int64), np.unique(key[drop]))
    C, n = {}, len(bad)
    keep = np.nonzero(~bad)[0]
    for (l, k), v in A.items():
        if l == "StationList" and k[:2] not in ("m_", "w_", "i_"):
            C[(l, k)] = v[keep]
    for c in "mwi":
        off = S(c + "_off").astype(np.int64)
        rows = np.concatenate([np.arange(off[i], off[i + 1]) for i in keep]) if len(keep) else np.zeros(0, np.int64)
        C[("StationList", c + "_off")] = np.r_[0, np.cumsum(off[keep + 1] - off[keep])].astype(S(c + "_off").dtype)
        for (l, k), v in A.items():
            if l == "StationList" and k.startswith(c + "_") and k != c + "_off":
                C[(l, k)] = v[rows]
    sub = np.nonzero(kb)[0]
    ro = B("r_off").astype(np.int64)
    rr = np.concatenate([np.arange(ro[b], ro[b + 1]) for b in sub]) if len(sub) else np.zeros(0, np.int64)
    for (l, k), v in A.items():
        if l == "SubStretches" and k not in ("r_off", "rate"):
            C[(l, k)] = v[sub]
    C[("SubStretches", "r_off")] = np.r_[0, np.cumsum(ro[sub + 1] - ro[sub])].astype(B("r_off").dtype)
    C[("SubStretches", "rate")] = B("rate")[rr]
    new = np.full(n + 1, -1, np.int64)
    new[keep] = np.arange(len(keep))
    C[("SubStretches", "station0")] = new[B("station0").astype(np.int64)[sub]].astype(B("station0").dtype)
    old_sub = np.full(len(B("s_ev0")), -1, np.int64)
    old_sub[sub] = np.arange(len(sub))
    C[("StationList", "sub_stretch")] = old_sub[S("sub_stretch").astype(np.int64)[keep]].astype(S("sub_stretch").dtype)
    return C, int(bad.sum()), int((~kb).sum())


def agreement(fl, found):
    """MINORS-OWED 82: STATION-CHECK flags without a finding in the header (a defect hidden by a flag), or findings
    without a flag, are refused (fl: the claims' STATION-CHECK bits or None; found: the header's check_findings)."""
    agree = fl is None or bool(fl.any()) == bool(found)
    return [] if agree else ["header check_findings (%d) and ClaimSet.flags STATION-CHECK (%d claims) disagree"
                             % (len(found), int(fl.sum()))]


def _agreement_plants(fl):
    """the agreement rule's two plants: (name, flags, findings); each must be refused."""
    base = np.zeros(1, bool) if fl is None else np.asarray(fl, bool)
    on = base.copy()
    on[0] = True
    return [("check_findings emptied, flags kept", on, []),
            ("STATION-CHECK cleared, findings kept", np.zeros_like(base), ["a planted finding"])]


def main(argv):
    d, R, t_R = argv[0], float(argv[1]), float(argv[2])
    h, A, bad = load(d)
    run = run_facts(d)
    fl, excluded = flagged_claims(d), None
    found = h.get("check_findings") or []
    out = agreement(fl, found)
    if fl is not None and fl.any():  # P3B-R55 (2) (d): the flagged claims' stretches excluded BY THEIR FLAG, counted
        c = A[("StationList", "claim")].astype(np.int64)
        drop = (c >= 0) & (c < len(fl)) & fl[np.clip(c, 0, len(fl) - 1)]
        A, n_st, n_sub = without_stretches(A, drop)
        # the stations of unflagged claims that the stretch-wide cut excludes beside the flagged ones
        excluded = dict(claims_flagged=int(fl.sum()), stations=n_st, sub_stretches=n_sub,
                        unflagged_stations=n_st - int(drop.sum()))
    out += bad + check(h, A, R, t_R, run)
    res = dict(dir=d, n_stations=h.get("n_stations"), n_sub=h.get("n_sub"), run_facts=run is not None, findings=out,
               complete=not out, excluded_by_flag=excluded, header_check_findings=h.get("check_findings"))
    if "--plant" in argv:
        caught = []
        for name, field, f in _plants(A) + _narrow_plant(A, t_R * R, h["a_R"] * R):
            C = dict(A)
            f(C)
            got = check(h, C, R, t_R, run) if name != "header" else []
            caught.append(dict(plant=name, caught=any(field in x for x in got), findings=len(got)))
        for name, f_, fd in _agreement_plants(fl):
            got = agreement(f_, fd)
            caught.append(dict(plant=name, caught=any("disagree" in x for x in got), findings=len(got)))
        res["plants"], res["plants_caught"] = caught, sum(c["caught"] for c in caught)
    print(json.dumps(res, indent=1))
    ok = not out and ("--plant" not in argv or res["plants_caught"] == len(res["plants"]))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
