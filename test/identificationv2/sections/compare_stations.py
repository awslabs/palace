# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""[identification v2, package P3b, commit 8; note 15.6 (a), 11.3, 11.7, 12.9; rulings P3B-R41 (1), R44 (4)] THE C++
STATION LISTS AGAINST THE RECORDER'S, SEGMENT BY SEGMENT. The two station files (note 11.8) of one mesh are read from
the directories the ENVIRONMENT names, nothing else: P3B_CPP_STATIONS (the stations/ directory of a run's pass) and
P3B_RECORDER_STATIONS (record_stations.py's). Both are first checked against their headers (check_stations.load).
The C++ chains are carried into the recorder's frame by THE CHAIN MAP (chain_frame: the two sides number, walk and
start a chain differently). On each chain the cells [s_lo, s_hi) of the two sides are matched within the guard
(GUARD max(1, |s|), mesh units), and so are the sub-stretches [s_ev0, s_ev1). A matched pair's fields are
compared: claim_kind and flags exactly; x, u, n_m, n_z, h_facing and the metal and wall rows by their largest
difference (u, n_z and the heights along n_z turned where the recorder walks the other way); kap and kR NaN where
NaN, then by their largest relative difference; the conductor ids as a one-to-one map of the two sides' names.
Every cell left unmatched gets ONE cause, in this order: ROUNDOFF (a recorder sub-stretch shorter than the guard:
excluded by name, P3B-R41 (1)); TILING (inside a C++ sub-stretch that a boundary of two recorder claim parts cuts
where no C++ claim ends: the recorder's tiles); DIEL-PIECE (P3B-R46 (A): in a C++ sub-stretch that recorder pieces
of one stretch tile, cut only at the ends of the reference's dielectric pieces where nothing changes: every inner end
a DIEL-END, every piece's rate v and every other field equal to the C++ one's: diel_pieces; the unmatched C++
sub-stretches are printed by the first check they fail); COVERAGE (no cell of the other side overlaps it: a stretch
one side claims and the other does not); CELLS (the rest: the two sides cut a stretch both hold into different cells).
Prints one JSON object.
  P3B_CPP_STATIONS=<dir> P3B_RECORDER_STATIONS=<dir> python3 compare_stations.py"""
import importlib.util
import json
import os
import sys
import time

import numpy as np

GUARD = 1e-9  # the recorder's one guard (record_stations.py GUARD; mesh units, times max(1, |s|))
HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("check_stations", os.path.join(HERE, "check_stations.py"))
check_stations = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check_stations)
T0 = time.time()


def note(what):
    print("%8.1f s %s" % (time.time() - T0, what), file=sys.stderr, flush=True)


def side(env):
    """one side's header, StationList and SubStretches arrays (refused when an array is not its header's)."""
    h, A, bad = check_stations.load(os.environ[env])
    if bad:
        raise SystemExit("%s refused: %s" % (env, "; ".join(bad[:3])))
    return (h, {k[1]: v for k, v in A.items() if k[0] == "StationList"},
            {k[1]: v for k, v in A.items() if k[0] == "SubStretches"})


def guard(s):
    return GUARD * np.maximum(1.0, np.abs(s))


def match(ca, la, ha, cb, lb, hb):
    """the intervals [l, h) of chain c of side a matched to side b's within the guard at both ends: (ia, ib) index
    pairs into the given arrays (each side's interval of one chain met at most once)."""
    oa, ob = np.lexsort((la, ca)), np.lexsort((lb, cb))
    ka, kb = ca[oa], cb[ob]
    pa, pb = [], []
    for c in np.intersect1d(np.unique(ca), np.unique(cb)):
        sa = oa[np.searchsorted(ka, c, "left"):np.searchsorted(ka, c, "right")]
        sb = ob[np.searchsorted(kb, c, "left"):np.searchsorted(kb, c, "right")]
        j = np.clip(np.searchsorted(lb[sb], la[sa] - guard(la[sa])), 0, len(sb) - 1)
        ok = (np.abs(lb[sb][j] - la[sa]) <= guard(la[sa])) & (np.abs(hb[sb][j] - ha[sa]) <= guard(ha[sa]))
        pa.append(sa[ok])
        pb.append(sb[j[ok]])
    cat = (lambda p: np.concatenate(p) if p else np.zeros(0, np.int64))
    return cat(pa), cat(pb)



def ends(S):
    """per chain (its cells sorted by s_lo): its id, its length, its points at s = 0 and at s = L, u at s = 0."""
    o = np.lexsort((S["s_lo"], S["chain"]))
    c = S["chain"][o]
    first = np.r_[True, c[1:] != c[:-1]]
    i, j = o[first], o[np.r_[first[1:], True]]
    p0 = S["x"][i] - S["u"][i] * (S["s"][i] - S["s_lo"][i])[:, None]
    p1 = S["x"][j] + S["u"][j] * (S["s_hi"][j] - S["s"][j])[:, None]
    return c[first], S["s_hi"][j], p0, p1, S["u"][i]



def chain_frame(A, B, tol=1e-3):
    """THE CHAIN MAP (the two sides name and walk a chain differently: P1's chain order and canonical direction and
    loop start against the reference's): per C++ chain, the recorder's chain of the same length (within tol, mesh
    units) whose start is the C++ chain's start (same way, offset 0), its end (an open chain walked the other way) or,
    on a loop, the start of one of its C++ cells, the nearest (offset that cell's s_lo; the way by the two first cells'
    u): a dict
    C++ chain -> (recorder chain, offset, +1 or -1, length)."""
    ca, la, pa, qa, ua = ends(A)
    cb, lb, pb, qb, ub = ends(B)
    near = (lambda p, q: np.abs(p - q).max() <= tol)
    P = A["x"] - A["u"] * (A["s"] - A["s_lo"])[:, None]
    o = np.argsort(P[:, 0], kind="stable")
    px, length, frame = P[o, 0], dict(zip(ca.tolist(), la.tolist())), {}
    for k in range(len(cb)):
        for a in np.flatnonzero(np.abs(la - lb[k]) <= tol):
            if ca[a] not in frame and near(pa[a], pb[k]) and near(qa[a], qb[k]) and ua[a] @ ub[k] > 0:
                frame[int(ca[a])] = (int(cb[k]), 0.0, 1, float(la[a]))
            elif ca[a] not in frame and not near(pb[k], qb[k]) and near(qa[a], pb[k]) and near(pa[a], qb[k]):
                frame[int(ca[a])] = (int(cb[k]), float(la[a]), -1, float(la[a]))
        if int(cb[k]) in {v[0] for v in frame.values()} or not near(pb[k], qb[k]):
            continue
        cand = o[np.searchsorted(px, pb[k][0] - tol):np.searchsorted(px, pb[k][0] + tol, "right")]
        d = np.abs(P[cand] - pb[k]).max(axis=1)
        for i in cand[d <= tol][np.argsort(d[d <= tol], kind="stable")]:  # the nearest cell start first
            a = int(A["chain"][i])
            if a not in frame and abs(length[a] - lb[k]) <= tol:
                frame[a] = (int(cb[k]), float(A["s_lo"][i]), 1 if A["u"][i] @ ub[k] > 1 - 1e-9 else -1, length[a])
                break
    return frame



def to_frame(frame, c, lo, hi):
    """intervals [lo, hi) of C++ chains c in the recorder's frame: (its chain, -1 unmapped; lo', hi'; the way)."""
    m = np.array([frame.get(int(k), (-1, 0.0, 1, 1.0)) for k in range(int(c.max(initial=-1)) + 1)], dtype=float)
    m = m.reshape(-1, 4)
    b, s0, sg, L = m[c, 0].astype(np.int64), m[c, 1], m[c, 2], m[c, 3]
    lo2 = np.mod(np.where(sg > 0, lo - s0, s0 - hi), L)
    lo2 = np.where(lo2 > L - guard(L), lo2 - L, lo2)
    return b, lo2, lo2 + (hi - lo), sg


class Chains:
    """one side's intervals [l, h) on one line, chain c's s at off[c + 1] + s (the chains apart by more than their
    lengths), sorted: meeting(c, lo, hi) the ones of chain c meeting (lo, hi) beyond the guard (one query);
    any_meeting(c, lo, hi) whether any does (vectorized over queries)."""

    def __init__(self, off, c, l, h):
        self.off = off
        self.o = np.argsort(off[c + 1] + l, kind="stable")
        self.l, self.h = (off[c + 1] + l)[self.o], (off[c + 1] + h)[self.o]

    def bounds(self, c, lo, hi):
        return (np.searchsorted(self.h, self.off[c + 1] + lo + guard(lo), "right"),
                np.searchsorted(self.l, self.off[c + 1] + hi - guard(hi), "left"))

    def meeting(self, c, lo, hi):
        i, j = self.bounds(c, lo, hi)
        return self.o[i:max(i, j)]

    def any_meeting(self, c, lo, hi):
        i, j = self.bounds(c, lo, hi)
        return j > i


def chain_offsets(*sides):
    """off[c + 1]: the start of chain c (-1: unmapped) on the one line, from the (chain, s_hi) arrays of the sides."""
    n = max(int(c.max(initial=-1)) for c, _ in sides) + 2
    span = np.zeros(n)
    for c, h in sides:
        np.maximum.at(span, c + 1, h)
    return np.r_[0.0, np.cumsum(span + 1.0)][:-1]


def claim_ends(S):
    """the points where two consecutive cells of a chain (contiguous within the guard) hold two claims: (chain, s)."""
    o = np.lexsort((S["s_lo"], S["chain"]))
    c, lo, hi, cl = S["chain"][o], S["s_lo"][o], S["s_hi"][o], S["claim"][o]
    k = (c[1:] == c[:-1]) & (np.abs(lo[1:] - hi[:-1]) <= guard(hi[:-1])) & (cl[1:] != cl[:-1])
    return c[:-1][k], hi[:-1][k]


def rows(A, B, ia, ib, off):
    """the matched pairs' CSR rows of one kind: the pairs whose row sizes differ, and the element index pairs of the
    others (row r of the pair: element off[i] + k against off[j] + k)."""
    la, lb = A[off][ia + 1] - A[off][ia], B[off][ib + 1] - B[off][ib]
    same = la == lb
    n = la[same]
    ea = np.repeat(A[off][ia][same], n) + (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))
    eb = np.repeat(B[off][ib][same], n) + (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))
    return int((~same).sum()), ea, eb, np.repeat(np.flatnonzero(same), n)


def largest(a, b):
    d = np.abs(np.asarray(a, float) - np.asarray(b, float))
    return float(d.max()) if d.size else 0.0


def one_to_one(a, b):
    """the pairs of two sides' names (a's id, b's id) seen together: the ids of either side seen with two of the
    other, and a's ids."""
    p = np.unique(np.stack([a, b], axis=1), axis=0) if len(a) else np.zeros((0, 2), np.int64)
    return int((np.unique(p[:, 0], return_counts=True)[1] > 1).sum()), \
        int((np.unique(p[:, 1], return_counts=True)[1] > 1).sum()), int(len(np.unique(p[:, 0])))


def fields(A, B, ia, ib):
    """a matched pair's fields, by their counts of differences or their largest differences (note 12.9)."""
    f = {"pairs": int(len(ia)),
         "claim_kind_differ": int((A["claim_kind"][ia] != B["claim_kind"][ib]).sum())}
    x = A["flags"][ia] ^ B["flags"][ib]
    f["flags_differ"] = int((x != 0).sum())
    f["flags_differ_by_bit"] = [int(((x >> k) & 1).sum()) for k in range(6)]
    sg = A["sign"][ia]  # the recorder's way along the chain: u, n_z and the heights along n_z turn with it
    for k in ("x", "u", "n_m", "n_z"):
        f[k + "_largest"] = largest(A[k][ia] * (sg[:, None] if k in ("u", "n_z") else 1.0), B[k][ib])
    for k in ("kap", "kR", "h_facing"):
        a, b = A[k][ia] * (sg if k == "h_facing" else 1.0), B[k][ib]
        na, nb = np.isnan(a), np.isnan(b)
        both = ~na & ~nb
        f[k + "_nan_differ"] = int((na != nb).sum())
        f[k + "_nan_both"] = int((na & nb).sum())
        f[k + "_largest"] = largest(a[both], b[both])
        rel = np.abs(a[both] - b[both]) / np.maximum(np.abs(b[both]), np.finfo(float).tiny)
        f[k + "_largest_relative"] = float(rel.max()) if rel.size else 0.0
    n, ea, eb, pe = rows(A, B, ia, ib, "m_off")
    f["metal_rows_size_differ"] = n
    f["metal_elements"] = int(len(ea))
    f["metal_x_largest"] = max(largest(A["m_x_lo"][ea], B["m_x_lo"][eb]), largest(A["m_x_hi"][ea], B["m_x_hi"][eb]))
    f["metal_kind_differ"] = int(((A["m_sheet"][ea] != B["m_sheet"][eb]) | (A["m_relation"][ea] != B["m_relation"][eb])
                                  | (A["m_law"][ea] != B["m_law"][eb])).sum())
    f["metal_conductor_names"] = one_to_one(A["m_conductor"][ea], B["m_conductor"][eb])
    n, ea, eb, pe = rows(A, B, ia, ib, "w_off")
    f["wall_rows_size_differ"] = n
    f["wall_elements"] = int(len(ea))
    f["wall_seg_largest"] = largest(A["w_seg"][ea] * np.stack([np.ones(len(pe)), sg[pe]] * 2, axis=1), B["w_seg"][eb])
    f["wall_kind_differ"] = int(((A["w_flags"][ea] != B["w_flags"][eb]) | (A["w_side"][ea] != B["w_side"][eb])).sum())
    n, ea, eb, pe = rows(A, B, ia, ib, "i_off")
    f["image_rows_size_differ"] = n
    f["image_elements"] = int(len(ea))
    return f


DIEL_END, V_REL, V_ZERO = 4, 1e-9, 1e-12  # ev_kind DIEL-END; P3B-R46 (A)'s tolerances (a rate is dimensionless)
PIECE = ("DIEL-PIECE", "UNTILED", "OTHER-ENDS", "V", "FIELDS", "RATES")


def same_rate(a, b):
    """rates a equal to b: relative V_REL; where b is zero up to round-off (|b| <= V_ZERO, ABSOLUTE against a rate of
    one mesh unit per mesh unit) within V_ZERO."""
    return np.where(np.abs(b) <= V_ZERO, np.abs(a - b) <= V_ZERO, np.abs(a - b) <= V_REL * np.abs(b))


def piece_class(UA, UB, i, m, nm_a, nm_b):
    """the PIECE class of C++ sub-stretch i (the recorder's frame) against the recorder sub-stretches m meeting it
    (sorted by s_ev0; nm_a, nm_b their metal interval counts): the first check it fails, 0 if none."""
    lo, hi, sg = UA["s_ev0"][i], UA["s_ev1"][i], UA["sign"][i]
    g = 2 * guard(np.r_[lo, hi, UB["s_ev1"][m[:-1]]])
    if (len(m) < 2 or abs(UB["s_ev0"][m[0]] - lo) > g[0] or abs(UB["s_ev1"][m[-1]] - hi) > g[1]
            or np.any(np.abs(UB["s_ev0"][m[1:]] - UB["s_ev1"][m[:-1]]) > g[2:])):
        return 1
    if np.any(UB["ev_kind1"][m[:-1]] != DIEL_END) or np.any(UB["ev_kind0"][m[1:]] != DIEL_END):
        return 2
    if not np.all(same_rate(UB["v"][m], UA["v"][i])):
        return 3
    k0, k1 = (UA["ev_kind0"][i], UA["ev_kind1"][i])[::int(sg)]  # the C++ ends in the recorder's way
    na = UA["r_off"][i + 1] - UA["r_off"][i]
    if (np.any(UB["claim_kind"][m] != UA["claim_kind"][i]) or np.any(UB["wall"][m] != UA["wall"][i])
            or np.any(np.abs(UB["n_m"][m] - UA["n_m"][i]) > 1e-9) or np.any(nm_b != nm_a)
            or np.any(np.diff(UB["r_off"])[m] != na) or np.any(UB["stretch"][m] != UB["stretch"][m[0]])
            or UB["ev_kind0"][m[0]] != k0 or UB["ev_kind1"][m[-1]] != k1):
        return 4
    mult = np.r_[np.full(2 * nm_a, sg), np.tile([sg, 1.0, sg, 1.0], (na - 2 * nm_a) // 4)]  # d/ds turns with the way
    ra = UA["rate"][UA["r_off"][i]:UA["r_off"][i + 1]] * mult
    tol = V_ZERO if UA["v"][i] <= V_ZERO else V_REL * UA["v"][i]  # the rates at their scale v (W-78-17)
    ok = all(np.all(np.abs(UB["rate"][UB["r_off"][j]:UB["r_off"][j + 1]] - ra) <= tol) for j in m)
    return 0 if ok else 5


def diel_pieces(A, UA, B, UB, un):
    """P3B-R46 (A): each unmatched C++ sub-stretch (indices un; the recorder's frame) classed by PIECE: DIEL-PIECE when
    two or more sub-stretches of ONE recorder stretch tile it within twice the guard, every inner end is a DIEL-END,
    every piece's v equals its v (same_rate), and every other field of every piece equals its own: claim_kind, wall,
    n_m (1e-9), the content (metal intervals, rate count), the outer end kinds and the signed rates (turned by the
    frame's way; within V_REL x its v, V_ZERO where v is zero); else the first check it fails. Returns the classes and
    the recorder pieces of DIEL-PIECE."""
    off = chain_offsets((UA["chain"], UA["s_ev1"]), (UB["chain"], UB["s_ev1"]))
    rec = Chains(off, UB["chain"], UB["s_ev0"], UB["s_ev1"])
    nm_a, nm_b = np.diff(A["m_off"])[UA["station0"]], np.diff(B["m_off"])[UB["station0"]]
    cls, pieces = np.zeros(len(un), np.int8), [np.zeros(0, np.int64)]
    for q, i in enumerate(un):
        m = rec.meeting(UA["chain"][i], UA["s_ev0"][i], UA["s_ev1"][i])
        m = m[np.argsort(UB["s_ev0"][m])]
        cls[q] = piece_class(UA, UB, i, m, nm_a[i], nm_b[m])
        if cls[q] == 0:
            pieces.append(m)
    return cls, np.concatenate(pieces)


def tally(S, kind, cause, names):
    """per cause the cells (count, length) by claim kind (0 the homes', 1 the 3D claims')."""
    w = S["s_hi"] - S["s_lo"]
    return {names[c]: {"cells": [int(((cause == c) & (kind == k)).sum()) for k in (0, 1)],
                       "length": [float(w[(cause == c) & (kind == k)].sum()) for k in (0, 1)]}
            for c in range(len(names))}


CAUSES = ("MATCHED", "ROUNDOFF", "TILING", "COVERAGE", "CELLS", "DIEL-PIECE")


def causes(A, UA, B, ia, ib, roundoff, dp_a, dp_b):
    """one cause per cell (module text): the C++ cells' and the recorder's, with the tile cuts; dp_a, dp_b mark the
    sub-stretches of each side that DIEL-PIECE explains (diel_pieces)."""
    ka, kb = np.full(len(A["s"]), 4, np.int8), np.full(len(B["s"]), 4, np.int8)
    ka[ia], kb[ib] = 0, 0
    kb[roundoff] = 1
    off = chain_offsets((A["chain"], A["s_hi"]), (B["chain"], B["s_hi"]), (UA["chain"], UA["s_ev1"]))
    ends = claim_ends(A)
    ends_a = Chains(off, ends[0], ends[1], ends[1])
    subs = Chains(off, UA["chain"], UA["s_ev0"], UA["s_ev1"])
    tiled, cuts = np.zeros(len(UA["s_ev0"]), bool), 0
    for c, p in zip(*claim_ends(B)):
        if len(ends_a.meeting(c, p - 2 * guard(p), p + 2 * guard(p))) == 0:  # no C++ claim ends there
            cuts += 1
            tiled[subs.meeting(c, p, p)] = True
    ka[(ka == 4) & tiled[A["sub_stretch"]]] = 2
    rec, cpp = Chains(off, B["chain"], B["s_lo"], B["s_hi"]), Chains(off, A["chain"], A["s_lo"], A["s_hi"])
    for s in np.flatnonzero(tiled):
        m = rec.meeting(UA["chain"][s], UA["s_ev0"][s], UA["s_ev1"][s])
        kb[m[kb[m] == 4]] = 2
    ka[(ka == 4) & dp_a[A["sub_stretch"]]] = 5
    kb[(kb == 4) & dp_b[B["sub_stretch"]]] = 5
    i = np.flatnonzero(ka == 4)
    ka[i] = np.where(rec.any_meeting(A["chain"][i], A["s_lo"][i], A["s_hi"][i]), 4, 3)
    j = np.flatnonzero(kb == 4)
    kb[j] = np.where(cpp.any_meeting(B["chain"][j], B["s_lo"][j], B["s_hi"][j]), 4, 3)
    return ka, kb, cuts, int(tiled.sum())


def main():
    ha, A, UA = side("P3B_CPP_STATIONS")
    hb, B, UB = side("P3B_RECORDER_STATIONS")
    note("read")
    frame = chain_frame(A, B)
    A = dict(A)
    A["chain"], lo, hi, A["sign"] = to_frame(frame, A["chain"], A["s_lo"], A["s_hi"])
    A["s"], A["s_lo"], A["s_hi"] = lo + (A["s"] - A["s_lo"]), lo, hi
    note("the chain map")
    UA = dict(UA)
    UA["chain"], UA["s_ev0"], UA["s_ev1"], UA["sign"] = to_frame(frame, UA["chain"], UA["s_ev0"], UA["s_ev1"])
    note("the frame")
    short = (UB["s_ev1"] - UB["s_ev0"]) < guard(UB["s_ev0"])
    roundoff = short[B["sub_stretch"]]  # the recorder's round-off sub-stretches' cells, excluded by name
    keep = np.flatnonzero(~roundoff)
    ia, jb = match(A["chain"], A["s_lo"], A["s_hi"], B["chain"][keep], B["s_lo"][keep], B["s_hi"][keep])
    ib = keep[jb]
    note("the cells matched")
    sa, sb = match(UA["chain"], UA["s_ev0"], UA["s_ev1"], UB["chain"], UB["s_ev0"], UB["s_ev1"])
    note("the sub-stretches matched")
    un = np.setdiff1d(np.arange(len(UA["s_ev0"])), sa)
    cls, pieces = diel_pieces(A, UA, B, UB, un)
    dp_a, dp_b = np.zeros(len(UA["s_ev0"]), bool), np.zeros(len(UB["s_ev0"]), bool)
    dp_a[un[cls == 0]], dp_b[pieces] = True, True
    note("the dielectric pieces")
    ka, kb, cuts, tiled = causes(A, UA, B, ia, ib, roundoff, dp_a, dp_b)
    note("the causes")
    out = {"header": {k: [ha.get(k), hb.get(k)] for k in ("R", "t_R", "a_R", "units", "n_stations", "n_sub",
                                                            "n_conductors", "mesh_sha256")},
           "roundoff_sub_stretches": {"sub_stretches": int(short.sum()), "stations": int(roundoff.sum()),
                                      "length": float((B["s_hi"] - B["s_lo"])[roundoff].sum())},
           "sub_stretches_matched": [int(len(sa)), int(len(UA["s_ev0"])), int(len(UB["s_ev0"]))],
           "chains_mapped": [len(frame), sum(v[2] < 0 for v in frame.values()),
                             sum(v[1] != 0 and v[2] > 0 for v in frame.values())],
           "tile_cuts": cuts, "cpp_sub_stretches_cut_by_a_tile": tiled,
           "unmatched_cpp_sub_stretches": {PIECE[k]: [int((cls == k).sum()),
                                                    float((UA["s_ev1"] - UA["s_ev0"])[un[cls == k]].sum())]
                                           for k in range(len(PIECE))},
           "diel_piece_recorder_pieces": int(len(pieces)),
           "cells_cpp": tally(A, A["claim_kind"], ka, CAUSES),
           "cells_recorder": tally(B, B["claim_kind"], kb, CAUSES),
           "fields": fields(A, B, ia, ib)}
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
