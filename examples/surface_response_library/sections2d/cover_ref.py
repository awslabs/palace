# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The section cover of record, ported (package P10a; design note 4.1, 4.3; A8).

within2d is the reference's model key K4 read on a section problem (the canonical SMP):
two problems are within t when their discrete parts agree (profile, dielectrics, facing
presence), their gaps differ by at most t, their groups at depth >= t agree, their
occupancy per sheet at x = -R, 0, +R agrees, and every metal end at depth >= t has an end of
its label and side within t, both ways. greedy_cover is round 13's greedy (SR4): the
representative is the unserved problem whose ball holds the largest unserved weight
(integers: exact sums; ties by the smaller sha); it serves only what lies within t of it
(no chains). fold_exact folds problems within 1e-6 R of each other (round 13's exact
duplicates). The semantics of record: bld-section tools/cover.py (= base 13's
tools/sec/cover.py), base 13's identv2/cover.py greedy_cover and seccover13.py fold2d.
"""

import heapq
import json

import numpy as np
from scipy.spatial import cKDTree

CAUSES = (
    "profile/facing presence",
    "gap",
    "own role",
    "groups",
    "occupancy",
    "own-sheet ends",
    "facing-sheet ends",
)
PROBES_R = (-1.0, 0.0, 1.0)  # the probes across the edge (+-3 R lie on the wall)
T_MAX_R = 0.05  # the finder holds for every t <= this
LABELS = {
    True: ("SERVED", "OWN", "GROUND", "OTHER"),
    False: ("SERVED", "SAME", "OTHER"),
    "k4": ("SERVED", "OWN", "GROUND", "OTHER"),
}
ROLE = "k4"  # the reference's K4: no own role; the role is this one switchable constant
EXACT_R = 1e-6  # round 13's exact duplicates: within this they are one problem
W_QUANTUM_UM = 1e-6  # a weight's unit (1 pm): integer sums are exact


def int_weights(lengths_um):
    return np.rint(np.asarray(lengths_um, float) / W_QUANTUM_UM).astype(np.int64)


def prep(m, role=ROLE):
    """The parts of a canonical SMP that within2d compares: per sheet the intervals (x0, x1,
    label, group, kind) and the ends (x, side +1 for metal on x > end, label; SERVED = the
    own edge), the discrete part, the gap and (with the role True) the own role."""
    og = [gr for x0, _, k, gr in m["own"] if x0 == 0.0 and k == "OWN"][0]
    kinds = {g_["id"]: g_["kind"] for g_ in m["groups"]}

    def lab(k, gr):
        return k if role else ("SAME" if gr == og else "OTHER")

    sheets = [m["own"]] + ([m["facing"]["intervals"]] if m["facing"] else [])
    ivs = [[(x0, x1, lab(k, gr), gr, kinds[gr]) for x0, x1, k, gr in s] for s in sheets]
    ends = [
        [
            (x, side, "SERVED" if (j == 0 and x == 0.0 and side == 1 and gr == og) else l_)
            for x0, x1, l_, gr, _ in s
            for x, side in ((x0, 1), (x1, -1))
            if -m["a"] < x < m["a"]
        ]
        for j, s in enumerate(ivs)
    ]
    disc = json.dumps(
        [m["profile"], m["layers"], m["eps_sub"], m["a"], m["R"]], sort_keys=True
    )
    return {
        "disc": (disc, m["facing"] is not None),
        "g": m["facing"]["g"] if m["facing"] else None,
        "ivs": ivs,
        "ends": ends,
        "a": m["a"],
        "R": m["R"],
        "own_role": kinds[og] if role is True else None,
        "role": role,
        "og": og,
    }


def groups(P, t):
    """The groups whose metal reaches depth >= t (um): with the role (GROUND present, the
    number of OTHER groups); "k4" (the number of GROUND groups other than the own one, the
    number of OTHER groups); without it their number."""
    lim = P["a"] - t
    gs = {(gr, kd) for s in P["ivs"] for x0, x1, _, gr, kd in s if x0 < lim and x1 > -lim}
    if not P["role"]:
        return (len({gr for gr, _ in gs}),)
    if P["role"] == "k4":
        ground = {gr for gr, kd in gs if kd == "GROUND" and gr != P["og"]}
        return (len(ground), len({gr for gr, kd in gs if kd == "OTHER"}))
    return (
        any(kd == "GROUND" for _, kd in gs),
        len({gr for gr, kd in gs if kd == "OTHER"}),
    )


def occ(P, j, x):
    return next((l_ for x0, x1, l_, _, _ in P["ivs"][j] if x0 < x < x1), "SUBSTRATE")


def ends_cover(EA, EB, a, t):
    """Every end of EA at depth a - |x| >= t has an end of EB of its label and side within
    t."""
    return all(
        a - abs(x) < t
        or any(s2 == s and l2 == l_ and abs(x - x2) <= t for x2, s2, l2 in EB)
        for x, s, l_ in EA
    )


def within2d(A, B, t_R):
    """(agree, cause): do two prepared problems agree within t (in R)? cause = the first
    failing clause (CAUSES)."""
    t = t_R * A["R"]
    if A["disc"] != B["disc"]:
        return False, CAUSES[0]
    if A["g"] is not None and abs(A["g"] - B["g"]) > t:
        return False, CAUSES[1]
    if A["own_role"] != B["own_role"]:
        return False, CAUSES[2]
    if groups(A, t) != groups(B, t):
        return False, CAUSES[3]
    for j in range(len(A["ivs"])):
        E = A["ends"][j] + B["ends"][j]
        for x in (xr * A["R"] for xr in PROBES_R):
            if all(abs(x - e[0]) > t for e in E) and occ(A, j, x) != occ(B, j, x):
                return False, CAUSES[4]
    for j in range(len(A["ivs"])):
        a = A["a"]
        if not (
            ends_cover(A["ends"][j], B["ends"][j], a, t)
            and ends_cover(B["ends"][j], A["ends"][j], a, t)
        ):
            return False, CAUSES[5 + j]
    return True, None


def features(P, step_R=0.5):
    """The finder's numbers (necessary conditions only): per sheet, label and side, the
    distance from probes every 0.5 R to the nearest such end, capped at the probe's depth
    less 2 T_MAX (1-Lipschitz in the ends for t <= T_MAX: an exempt rim end reads as the
    cap); then the gap."""
    a, R = P["a"], P["R"]
    xs = np.arange(-a, a + 1e-9, step_R * R)
    cap = np.maximum(a - np.abs(xs) - 2 * T_MAX_R * R, 0.0)
    f = []
    for j in (0, 1):
        for l_ in LABELS[P["role"]]:
            for s in (1, -1):
                ends = P["ends"][j] if j < len(P["ends"]) else []
                e = np.array([x for x, s2, l2 in ends if s2 == s and l2 == l_])
                if len(e):
                    d = np.abs(xs[:, None] - e[None, :]).min(axis=1)
                else:
                    d = np.full(len(xs), np.inf)
                f.append(np.minimum(d, cap))
    return np.r_[np.concatenate(f), P["g"] if P["g"] is not None else -1.0]


def balls(P, t_R, F=None):
    """{i: sorted [j within t of i]} (i included) over the prepared problems P: candidates
    from the finder (a k-d tree in the max norm within each (discrete part, own role)
    bucket), within2d decides each pair. Every pair is held: for small populations."""
    t = t_R * P[0]["R"]
    F = np.array([features(p) for p in P]) if F is None else F
    nb = {i: {i} for i in range(len(P))}
    bk = {}
    for i, p in enumerate(P):
        bk.setdefault((p["disc"], p["own_role"]), []).append(i)
    for idx in bk.values():
        for u, v in cKDTree(F[idx]).query_pairs(t * (1 + 1e-9), p=np.inf):
            if within2d(P[idx[u]], P[idx[v]], t_R)[0]:
                nb[idx[u]].add(idx[v]), nb[idx[v]].add(idx[u])
    return {i: sorted(v) for i, v in nb.items()}


def greedy_cover(w, sha, ball, ub=None):
    """Round 13's greedy (SR4): w (n,) int64 weights > 0; sha: n strings; ball(i) -> the
    members within t of i (i excluded), exact; ub (n,) upper bounds of the closed balls'
    weights (default: every ball's). A popped entry exact for the current state is the
    rule's choice; else its unserved weight is recomputed and pushed back (dropped at 0).
    Returns (reps in order, rep_of (n,))."""
    n = len(w)
    served, rep_of, memo = np.zeros(n, bool), np.full(n, -1, np.int64), {}

    def B(i):
        if i not in memo:
            memo[i] = np.unique(np.asarray(ball(i), np.int64))
        return memo[i]

    def score(i):
        b = B(i)
        return int(w[i]) * (not served[i]) + int(w[b][~served[b]].sum())

    keys = [score(i) for i in range(n)] if ub is None else [int(u) for u in ub]
    heap = [(-k, sha[i], i, -1) for i, k in enumerate(keys)]
    heapq.heapify(heap)
    reps, ver = [], 0
    while heap and not served.all():
        k, s, i, v = heapq.heappop(heap)
        if served[i]:  # a representative is a member not yet served
            continue
        if v == ver:
            reps.append(i)
            for j in np.r_[i, B(i)].tolist():
                if not served[j]:
                    served[j], rep_of[j] = True, i
            ver += 1
            continue
        sc = score(i)
        if sc > 0:
            heapq.heappush(heap, (-sc, s, i, ver))
    return reps, rep_of


def fold_exact(P, sh, F=None, within=None):
    """The leader of every prepared problem: problems whose finder numbers share a grid cell
    of EXACT_R and lie within EXACT_R of the cell's leader (the smallest sha; within2d, or
    within(leader, i) where the caller decides by its own distance: the plan's) are its
    duplicates (linear: no pair search in a dense cluster). F: the finder's numbers
    (default: features), a number more of a clause more (the plan's curvature)."""
    R = P[0]["R"]
    F = np.array([features(p) for p in P]) if F is None else F
    same = within or (lambda x, i: within2d(P[x], P[i], EXACT_R)[0])
    F = np.where(np.isfinite(F), F, -7.0)
    cell = {}
    for i in sorted(range(len(P)), key=lambda i: sh[i]):
        key = np.round(F[i] / (EXACT_R * R)).astype(np.int64).tobytes()
        cell.setdefault((P[i]["disc"], key), []).append(i)
    lead = np.arange(len(P))
    for g in cell.values():
        L = []
        for i in g:
            hit = next((x for x in L if same(x, i)), None)
            if hit is None:
                L.append(i)
            else:
                lead[i] = hit
    return lead
