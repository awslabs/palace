# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE COVER OF A LIBRARY'S 3D OWNERS AT BUILD TIME (package P6, the Python half of commit
a3; design note 4b, 5.5 (b), 6.3, 6.4; rulings P6-R2, R4, R5, R13, R49).

The members (corner members or windows, read by problem3d.read_preflight) are covered by
BALLS: the ball of r = the members m within t_ball of r by THE DISTANCE, pairs.within3d
(some reading pair, decided exactly), with K(m) <= K(r) (a directed relation, P6-R5; K is
the preflight's record, never evaluated here, P6-R49). The seeds (a store's BUILT
representatives, in rank) serve their balls first; then the member not yet served whose
ball holds the largest unserved weight (integer sums) is the next representative, ties by
the smaller tie key (6.4), then the smaller owner index; repeat. Exact duplicates (within
EXACT_R = 1e-6 R, the same mode count) are folded into a leader first and leaders pair at
t_ball - 2 EXACT_R, as base 13 does (5.5 (b): the plan then verifies every member
against its own representative). The candidates of a pair come from THE FINDER: the twin of
the product's FinderNumbers3D / FinderAdmits3D (identificationv2problems.hpp), NECESSARY
conditions only: it never decides a pair. The result is independent of the members' order
and of the number of processes (the decisions are made in parallel and sorted).
"""

import heapq
import multiprocessing
import time

import numpy as np
from scipy.spatial import cKDTree

from . import pairs as PR

EXACT_R = 1e-6  # K6: an exact duplicate of its leader within this (constants row 8)
FINDER_SLACK_R = 2.0 * PR.FINDER_QUANTUM_R  # the finder's admission: t + 2 q (row 9)
UNDECIDED = -5  # a probe's occupancy not decided at T_MAX
_PROBES = np.array(PR.PROBES, np.float64)
_GRID = np.array(PR.GRID, np.float64)


def _dist(Q, A, B):
    """The plain binary64 distances from the points Q (n, 2) to the segments [A, B] (m, 2):
    (n, m) (the finder's numbers only)."""
    d = B - A
    L2 = np.einsum("ij,ij->i", d, d)
    w = Q[:, None, :] - A[None, :, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        u = np.where(
            L2 > 0.0, np.einsum("nmk,mk->nm", w, d) / np.where(L2 > 0.0, L2, 1.0), 0.0
        )
    u = np.clip(u, 0.0, 1.0)
    e = w - u[:, :, None] * d[None, :, :]
    return np.hypot(e[:, :, 0], e[:, :, 1])


def _rows(P, r, Q, role):
    """FinderRows (C++): phi = the points' distance to the stretch; psi = per label (merged
    by the role) the distance to its pieces capped at cut - phi - 2 T_MAX, label major."""
    S0 = np.array([q for poly in r["s"] for q in poly[:-1] or poly], np.float64).reshape(
        -1, 2
    )
    S1 = np.array([q for poly in r["s"] for q in (poly[1:] or poly)], np.float64).reshape(
        -1, 2
    )
    phi = _dist(Q, S0, S1).min(axis=1)
    cap = P["cut"] - phi - 2.0 * PR.T_MAX_R
    psi = np.tile(cap, (8, 1))
    if P["lab"]:
        D = _dist(Q, np.array(r["a"], np.float64), np.array(r["b"], np.float64))
        lab = np.array([PR.role_label(x, role) for x in P["lab"]])
        for l in np.unique(lab).tolist():
            psi[l] = np.minimum(psi[l], D[:, lab == l].min(axis=1))
    return phi, psi.ravel()


def finder(P, i, role=PR.MERGED):
    """FinderNumbers3D of reading i: (V, Psi, Oc) as the C++ states them."""
    r = P["readings"][i]
    phi, psi = _rows(P, r, _PROBES, role)
    phix, psix = _rows(P, r, _GRID, role)
    V = np.append(phi, 0.0 if np.isnan(P["dz"]) else P["dz"])
    deep = PR.probe_depths(P, r, PR.T_MAX_R)
    oc = [
        (
            PR.role_occupancy(r["occ"][k], role)
            if deep[k // 2] and r["dn"][k] > PR.T_MAX_R and r["occ"][k] != PR.UNREAD
            else UNDECIDED
        )
        for k in range(2 * len(PR.PROBES))
    ]
    return V, np.concatenate([psi, phix, psix]), np.array(oc, np.int8)


def bucket(P, t, role=PR.MERGED):
    """The discrete part K4 compares first (BucketKey3D's parts): kind, profile, facing,
    n_own, the non-own conductor counts at depth >= t. Two problems of different buckets
    are never within t."""
    facing = not np.isnan(P["dz"])
    nonown = PR.non_own_conductors(P, t, role)
    return (P["kind"], tuple(P["profile"]), facing, len(P["own"])) + tuple(nonown)


class Numbers:
    """The finder's numbers of every reading of some problems, made once (they do not
    depend on t)."""

    def __init__(self, problems, role=PR.MERGED):
        self.problems, self.role, self._n = problems, role, {}

    def __call__(self, p, i):
        if (p, i) not in self._n:
            self._n[(p, i)] = finder(self.problems[p], i, self.role)
        return self._n[(p, i)]


class Index:
    """The rows (problem, reading) of some problems, by bucket at t, with the finder's
    numbers stacked."""

    def __init__(self, numbers, which, t):
        self.t, self.rows, self.groups = t, [], {}
        V, Ps, Oc = [], [], []
        for p in which:
            P = numbers.problems[p]
            b = bucket(P, t, numbers.role)
            for i in range(len(P["readings"])):
                v, s, o = numbers(p, i)
                self.groups.setdefault(b, []).append(len(self.rows))
                self.rows.append((p, i))
                V.append(v), Ps.append(s), Oc.append(o)
        self.V = np.array(V, np.float64).reshape(len(self.rows), -1)
        self.Ps = np.array(Ps, np.float64).reshape(len(self.rows), -1)
        self.Oc = np.array(Oc, np.int8).reshape(len(self.rows), -1)
        self.trees = {}

    def tree(self, b):
        if b not in self.trees:
            self.trees[b] = cKDTree(self.V[self.groups[b]])
        return self.trees[b]


def _admitted(A, u, B, v, radius, chunk=5000):
    """The row pairs (u in A, v in B) the finder admits: Psi within radius in the max norm
    and no probe decided in both whose occupancy differs (V: the trees' radius)."""
    keep = []
    for k in range(0, len(u), chunk):
        a, b = u[k : k + chunk], v[k : k + chunk]
        ok = np.abs(A.Ps[a] - B.Ps[b]).max(axis=1) <= radius
        oa, ob = A.Oc[a], B.Oc[b]
        ok &= ~np.any((oa != ob) & (oa != UNDECIDED) & (ob != UNDECIDED), axis=1)
        keep.append(ok)
    return np.concatenate(keep) if keep else np.zeros(0, bool)


def candidates_within(A, t):
    """{(pa, pb): [(ia, ib), ...]} with pa < pb: the reading pairs of two problems of A the
    finder admits at t (a superset of the pairs within t)."""
    radius, out = t + FINDER_SLACK_R, {}
    for b, g in sorted(A.groups.items(), key=lambda x: repr(x[0])):
        if len(g) < 2:
            continue
        pr = A.tree(b).query_pairs(radius, p=np.inf, output_type="ndarray")
        if not len(pr):
            continue
        g = np.asarray(g)
        u, v = g[pr[:, 0]], g[pr[:, 1]]
        ok = _admitted(A, u, A, v, radius)
        for x, y in zip(u[ok].tolist(), v[ok].tolist()):
            (pa, ia), (pb, ib) = A.rows[x], A.rows[y]
            if pa != pb:
                key, val = ((pa, pb), (ia, ib)) if pa < pb else ((pb, pa), (ib, ia))
                out.setdefault(key, []).append(val)
    return out


def candidates_between(A, B, t):
    """{(pa, pb): [(ia, ib), ...]}: the reading pairs of a problem of A and one of B the
    finder admits at t (pa of A, pb of B)."""
    radius, out = t + FINDER_SLACK_R, {}
    for b, g in sorted(A.groups.items(), key=lambda x: repr(x[0])):
        if b not in B.groups:
            continue
        hits = B.tree(b).query_ball_point(A.V[g], r=radius, p=np.inf)
        gb = np.asarray(B.groups[b])
        u = np.array([x for x, h in zip(g, hits) for _ in h], np.int64)
        v = np.array([gb[j] for h in hits for j in h], np.int64)
        ok = _admitted(A, u, B, v, radius)
        for x, y in zip(u[ok].tolist(), v[ok].tolist()):
            (pa, ia), (pb, ib) = A.rows[x], B.rows[y]
            out.setdefault((pa, pb), []).append((ia, ib))
    return out


_JOB = {}  # the problems of a decision run (fork-shared with its workers)


def _decide(job):
    t, role, items = job
    P = _JOB["problems"]
    return [
        (pa, pb)
        for (pa, pb), rows in items
        if any(PR.within3d(P[pa], ia, P[pb], ib, t, role)[0] for ia, ib in rows)
    ]


def decide(problems, items, t, nproc=1, role=PR.MERGED):
    """The problem pairs of items (candidates_*) within t BY THE DISTANCE (some admitted
    reading pair, pairs.within3d), sorted: the same list for any number of processes."""
    items = sorted(items.items())
    k = max(1, 8 * nproc)
    jobs = [(t, role, items[i::k]) for i in range(k)]
    _JOB["problems"] = problems
    try:
        if nproc > 1:
            with multiprocessing.get_context("fork").Pool(nproc) as pool:
                res = pool.map(_decide, jobs, chunksize=1)
        else:
            res = [_decide(j) for j in jobs]
    finally:
        _JOB.clear()
    return sorted(x for r in res for x in r)


def fold(numbers, which, t, tie, K):
    """{p: its leader} over the problems `which` (base 13's fold, 6.3): the readings grouped
    by their bucket, mode count and finder numbers to q; in a group, rows in (tie, problem,
    reading) order; a problem not yet a leader joins the first leader row within EXACT_R of
    one of its rows by the distance, else it leads. Order-free."""
    q, sig, P = PR.FINDER_QUANTUM_R, {}, numbers.problems
    for p in which:
        b = repr(bucket(P[p], t, numbers.role))
        for i in range(len(P[p]["readings"])):
            V, Ps, Oc = numbers(p, i)
            r = lambda x: np.round(x / q).astype(np.int64).tobytes()  # noqa: E731
            sig.setdefault((b, K[p], r(V), r(Ps), Oc.tobytes()), []).append((tie[p], p, i))
    lead, is_lead = {p: p for p in which}, set()
    for h in sorted(sig):
        L = []
        for _, p, i in sorted(sig[h]):
            if lead[p] != p:
                continue
            hit = None
            if p not in is_lead:
                within = lambda x: PR.within3d(
                    P[x[0]], x[1], P[p], i, EXACT_R, numbers.role
                )[
                    0
                ]  # noqa: E731
                hit = next((x for x in L if within(x)), None)
            if hit is not None and hit[0] != p:
                lead[p] = hit[0]
            else:
                is_lead.add(p)
                L.append((p, i))
    return lead


def greedy(weight, tie, ball, served, served_by, candidates):
    """6.3's lazy greedy over the candidates not yet served: the largest unserved weight of
    a closed ball (exact integer sums), ties by (tie key, index); its ball is served. A key
    in the heap is an upper bound of a candidate's current weight (weights only fall), so a
    candidate popped with its weight for the current state is the rule's choice."""

    def score(i):
        return (0 if i in served else weight[i]) + sum(
            weight[j] for j in ball[i] if j not in served
        )

    heap = [(-score(i), tie[i], i, -1) for i in candidates if i not in served]
    heapq.heapify(heap)
    chosen, ver = [], 0
    while heap:
        k, s, i, v = heapq.heappop(heap)
        if i in served:
            continue
        if v == ver:
            chosen.append(i)
            for j in [i] + ball[i]:
                if j not in served:
                    served.add(j)
                    served_by[j] = i
            ver += 1
            continue
        sc = score(i)
        if sc > 0:
            heapq.heappush(heap, (-sc, s, i, ver))
    return chosen


def cover(problems, t_ball, tie, seeds=(), nproc=1, role=PR.MERGED):
    """THE COVER (6.3) of the members `problems` (their owner, weight > 0, K and pairs.py's
    fields) at t_ball, with the seeds [P] (a store's BUILT representatives in rank, their K
    the record's) serving first. tie: a key a member (6.4). Returns, by OWNER: {reps: the
    members chosen, in the order of choice; served_by: per member the greedy's server,
    ('seed', s) or ('member', r); lead_of: per member its leader; record}. The members'
    order and nproc change nothing (members are taken in owner order)."""
    t0 = time.time()
    order = sorted(range(len(problems)), key=lambda m: problems[m]["owner"])
    S = len(seeds)
    nodes = list(seeds) + [problems[m] for m in order]
    K = [int(P["K"]) for P in nodes]
    ties = [("", s) for s in range(S)] + [tie[m] for m in order]
    numbers = Numbers(nodes, role)
    members = list(range(S, len(nodes)))
    lead = fold(numbers, members, t_ball, ties, K)
    leaders = [p for p in members if lead[p] == p]
    t_pair = t_ball - 2.0 * EXACT_R
    items = candidates_within(Index(numbers, list(range(S)) + leaders, t_pair), t_pair)
    items = {k: v for k, v in items.items() if k[1] >= S}  # a seed's pair with a seed: none
    pairs = decide(nodes, items, t_pair, nproc, role)
    ball = {p: [] for p in range(len(nodes))}
    for a, b in pairs:
        if b >= S and K[b] <= K[a]:
            ball[a].append(b)
        if a >= S and K[a] <= K[b]:
            ball[b].append(a)
    weight = {p: 0 for p in range(len(nodes))}
    for p in members:
        weight[lead[p]] += int(nodes[p]["weight"])
    served, served_by = set(), {}
    for s in range(S):
        for j in ball[s]:
            if j not in served:
                served.add(j)
                served_by[j] = s
    t1 = time.time()
    chosen = greedy(weight, ties, ball, served, served_by, leaders)
    back = {
        S + k: problems[m]["owner"] for k, m in enumerate(order)
    }  # the identity: the owner
    who = lambda x: ("seed", x) if x < S else ("member", back[x])  # noqa: E731
    record = dict(
        t_ball_R=t_ball,
        members=len(problems),
        seeds=S,
        leaders=len(leaders),
        candidate_pairs=len(items),
        pairs=len(pairs),
        representatives=len(chosen),
        wall_s=dict(pairs=round(t1 - t0, 1), greedy=round(time.time() - t1, 1)),
        nproc=nproc,
    )
    return dict(
        reps=[back[i] for i in chosen],
        served_by={back[p]: who(served_by[lead[p]]) for p in members},
        lead_of={back[p]: back[lead[p]] for p in members},
        record=record,
    )
