# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The build plan of a library's sections: a bounded cover of built representatives (package
P10a; design note 4.4-4.6; rulings P10AE-R26..R29; A9).

The members are the folded station problems of positive weight (stations.fold: a station of
weight zero is no member). Round 13's exact duplicates are folded first
(cover_ref.fold_exact); then every leader's ball weight is found by ONE query of a k-d tree
in the max norm (a tree a bucket of the discrete part and the own role: a prefilter, every
pair it returns decided by the plan's distance), no ball or pair list is ever stored; the
lazy greedy of round 13 (cover_ref.greedy_cover's rule) chooses the representatives, each
ball recomputed when it is needed. Built representatives enter as seeds, first, and keep
their ranks; a representative that did not build is re-covered before any fallback.

THE PLAN'S DISTANCE IS THE LOOKUP'S (decision 2513; rulings P10BC-R74 (2), R82 (1)):
keys/pairs.within2d, the one exact Python predicate of the pair (K4 in 2D, the curvature
clause, the wall clause, the images and the narrow-feature clause of erratum E1, as coded
there: P6-R44 (2)), with the role of the constant cover_ref.ROLE ('k4' = pairs.REFERENCE).
It decides the exact duplicates' fold, every ball, a member's check against its
representative and the run-time choice (serve). The radius is an argument: a product plan
covers at t - t / 8 (the stations lie within t / 8 of every point they stand for), round
13's known answer at t - 2e-6 R.
"""

import heapq
import json
import os
import resource
import time

import numpy as np
from scipy.spatial import cKDTree

from keys import pairs as PR

from . import cover_ref as CR

ATTEMPTS = 3  # a representative that did not build: its ball re-covered at most this often
PAIRS_ROLE = {"k4": PR.REFERENCE}  # cover_ref's role -> the pair predicate's (no other)
# P10BC-R82 (1): REFERENCE kept (called by tests only in keys/pairs.py); stricter than the product's MERGED (a REFERENCE pair
# is a MERGED pair)


def peak_gb():
    """the peak RSS (GB) of this process and of its largest child (Linux: KiB)."""
    s = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    c = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return round(s / 2**20, 3), round(c / 2**20, 3)


def kappa_feature(m):
    """kappa a^2 / 2: the curvature clause as a 1-Lipschitz number of the finder."""
    return m.get("kappa", 0.0) * m["a"] ** 2 / 2


def wall_key(m):
    """K4's wall clause (note 6.3): the steps' discrete part [(sheet, side, depth)] and
    their offsets x_w, in one order (one step a sheet and side: mesh2d.walled; a depth
    beyond the box is its floor, smp.canonical)."""
    ws = sorted((w[0], w[2], w[3], w[1]) for w in m.get("walls", []))
    return [list(w[:3]) for w in ws], [w[3] for w in ws]


def prep(m, role=CR.ROLE):
    """cover_ref.prep with the steps' discrete part joined to its discrete part (no step:
    cover_ref.prep's own)."""
    p, (key, _) = CR.prep(m, role), wall_key(m)
    if key:
        p["disc"] = (p["disc"][0] + json.dumps(key), p["disc"][1])
    return p


def extras(smps, width=None):
    """the finder's numbers beyond cover_ref.features: the curvature, then every step's
    x_w (1-Lipschitz; zero-padded to width steps: the discrete part holds the count)."""
    xw = [wall_key(m)[1] for m in smps]
    n = max([len(x) for x in xw] + [0]) if width is None else width
    rows = [[kappa_feature(m)] + x + [0.0] * (n - len(x)) for m, x in zip(smps, xw)]
    return np.array(rows, float).reshape(len(smps), 1 + n)


def numbers(P, X):
    """the finder's numbers of prepared problems: cover_ref.features and the extras."""
    if not len(P):
        return np.zeros((0, 1))
    return np.c_[np.array([CR.features(p) for p in P]), X]


def section(m):
    """a canonical SMP as the pair predicate's section arrays (keys/pairs.section_from_smp)."""
    return PR.section_from_smp(m)


def within(A, B, r_R, role=CR.ROLE):
    """THE PLAN'S DISTANCE: two problems' section arrays within r_R (in R) by
    keys/pairs.within2d at the pair predicate's form of role (a role it has not: KeyError).
    """
    return PR.within2d(A, B, r_R, PAIRS_ROLE[role])[0]


class Finder:
    """The prepared problems, their finder numbers (cover_ref.features and the curvature),
    one k-d tree a (discrete part, own role) bucket; ball(i) by one query."""

    def __init__(self, smps, role=CR.ROLE):
        self.P = [prep(m, role) for m in smps]
        self.S, self.role = [section(m) for m in smps], role
        self.X = extras(smps)
        self.F = numbers(self.P, self.X)
        bk = {}
        for i, p in enumerate(self.P):
            bk.setdefault((p["disc"], p["own_role"]), []).append(i)
        self.bucket, self.idx, self.tree = np.empty(len(smps), np.int64), [], []
        for b, ix in enumerate(bk.values()):
            ix = np.asarray(ix, np.int64)
            self.bucket[ix] = b
            self.idx.append(ix)
            self.tree.append(cKDTree(self.F[ix]))

    def within(self, i, j, r_R):
        return within(self.S[i], self.S[j], r_R, self.role)

    def ball(self, i, r_R):
        """the problems within r_R of i (i excluded), sorted."""
        b, t = self.bucket[i], r_R * self.P[i]["R"]
        hit = self.tree[b].query_ball_point(self.F[i], t * (1 + 1e-9), p=np.inf)
        cand = self.idx[b][np.asarray(hit, np.int64)]
        return np.array(
            sorted(int(j) for j in cand if j != i and self.within(i, j, r_R)), np.int64
        )


_SHARED = {}  # the weight pass's arrays, shared with its forked workers read-only


def _keys(job):
    lo, hi = job
    f, w, served, r_R = (_SHARED[k] for k in ("finder", "w", "served", "r_R"))
    out = []
    for i in range(lo, hi):
        b = f.ball(i, r_R)
        out.append(int(w[i]) * (not served[i]) + int(w[b][~served[b]].sum()))
    return out


def weight_pass(finder, w, served, r_R, nproc=1):
    """every problem's closed-ball unserved weight (an integer): one query each, in nproc
    forked workers sharing the arrays."""
    _SHARED.update(finder=finder, w=w, served=served, r_R=r_R)
    n = len(w)
    step = max(1, n // (max(nproc, 1) * 16) + 1)
    jobs = [(lo, min(n, lo + step)) for lo in range(0, n, step)]
    if nproc <= 1:
        return np.array([k for j in jobs for k in _keys(j)], np.int64)
    from multiprocessing import get_context

    with get_context("fork").Pool(nproc) as pool:
        return np.array(
            [k for r in pool.map(_keys, jobs, chunksize=1) for k in r], np.int64
        )


def lazy_greedy(w, sha, ball, keys, served, rep_of, candidate, cache=2048):
    """cover_ref.greedy_cover's rule over the unserved candidates with ub = keys (the closed
    balls' unserved weights), each ball made when needed (a bounded cache): pop (-key,
    sha); an entry exact for the current state is the choice; else its unserved weight is
    recomputed and pushed back (dropped at 0). served and rep_of are updated in place.
    Returns (the representatives in the order of choice, stats)."""
    memo, st = {}, dict(pops=0, recomputed=0, balls=0)

    def B(i):
        if i not in memo:
            if len(memo) >= cache:
                memo.pop(next(iter(memo)))
            memo[i] = ball(i)
            st["balls"] += 1
        return memo[i]

    def score(i):
        b = B(i)
        return int(w[i]) * (not served[i]) + int(w[b][~served[b]].sum())

    heap = [
        (-int(keys[i]), sha[i], int(i), -1) for i in np.flatnonzero(candidate & ~served)
    ]
    heapq.heapify(heap)
    reps, ver, left = [], 0, int((~served & (w > 0)).sum())
    while heap and left:
        k, s, i, v = heapq.heappop(heap)
        st["pops"] += 1
        if served[i]:
            continue
        if v == ver:
            reps.append(i)
            for j in np.r_[i, B(i)].tolist():
                if not served[j]:
                    served[j], rep_of[j] = True, i
                    left -= int(w[j] > 0)
            ver += 1
            continue
        sc = score(i)
        st["recomputed"] += 1
        if sc > 0:
            heapq.heappush(heap, (-sc, s, i, ver))
    return reps, st


def plan(smps, shas, weight, radius_R, seeds=(), exclude=(), nproc=1, role=CR.ROLE):
    """The cover of the members (smps, shas, weight int64 > 0: stations.fold's problems) at
    radius_R (in R). seeds: the library's built representatives [(sha, smp)] in their rank
    order: each first serves the unserved members of its ball, and keeps its rank. exclude:
    shas that may not be chosen (representatives that did not build). Round 13's exact
    duplicates are folded first (a member is served through its leader). Returns {reps:
    [{sha, rank, seed}], rep_of: a representative's sha a member (None: unserved), record}.
    """
    T = [time.time()]
    w = np.asarray(weight, np.int64)
    if len(w) != len(shas) or (w <= 0).any():
        raise ValueError(
            "a member of weight zero (P10AE-R27: a station that weighs nothing)"
        )
    P0, S0 = [prep(m, role) for m in smps], [section(m) for m in smps]
    k0 = extras(smps)
    # round 13's exact duplicates; the extras numbers of the grid (a cell <= EXACT_R R)
    lead = (
        CR.fold_exact(
            P0,
            list(shas),
            numbers(P0, k0),
            lambda x, i: within(S0[x], S0[i], CR.EXACT_R, role),
        )
        if len(smps)
        else np.zeros(0, int)
    )
    L = np.flatnonzero(lead == np.arange(len(smps)))
    pos = np.full(len(smps), -1, np.int64)
    pos[L] = np.arange(len(L))
    lm = pos[lead]
    ex = set(exclude)
    seeds = [(h, m) for h, m in seeds]
    pop = [smps[i] for i in L] + [m for _, m in seeds]
    sha = [shas[i] for i in L] + [h for h, _ in seeds]
    wl = np.zeros(len(pop), np.int64)
    np.add.at(wl, lm, w)
    T.append(time.time())
    finder = Finder(pop, role)
    served, rep_of = np.zeros(len(pop), bool), np.full(len(pop), -1, np.int64)
    reps = []
    for k in range(len(L), len(pop)):  # the seeds, in their rank order
        reps.append(k)
        for j in np.r_[k, finder.ball(k, radius_R)].tolist():
            if not served[j]:
                served[j], rep_of[j] = True, k
    candidate = np.zeros(len(pop), bool)
    candidate[: len(L)] = True
    candidate[[k for k in range(len(L)) if sha[k] in ex]] = False
    T.append(time.time())
    keys = weight_pass(finder, wl, served, radius_R, nproc)
    T.append(time.time())
    chosen, st = lazy_greedy(
        wl, sha, lambda i: finder.ball(i, radius_R), keys, served, rep_of, candidate
    )
    reps += chosen
    T.append(time.time())
    out_rep = [None if rep_of[lm[i]] < 0 else sha[rep_of[lm[i]]] for i in range(len(smps))]
    rank = {sha[r]: n for n, r in enumerate(reps)}
    beyond = sum(
        1
        for i in range(len(smps))
        if out_rep[i] is not None
        and not _within_member(finder, rep_of[lm[i]], S0[i], radius_R)
    )
    record = dict(
        radius_R=radius_R,
        role=role,
        members=len(smps),
        leaders=int(len(L)),
        seeds=len(seeds),
        exclude=sorted(ex),
        representatives=len(reps),
        chosen=len(chosen),
        unserved=int(sum(r is None for r in out_rep)),
        members_beyond=beyond,
        buckets=len(finder.idx),
        stats=st,
        wall_s=dict(
            fold=round(T[1] - T[0], 1),
            seeds=round(T[2] - T[1], 1),
            weights=round(T[3] - T[2], 1),
            greedy=round(T[4] - T[3], 1),
        ),
        peak_gb_self_child=peak_gb(),
        nproc=nproc,
        pid=os.getpid(),
    )
    reps_out = [dict(sha=sha[r], rank=rank[sha[r]], seed=r >= len(L)) for r in reps]
    rep_smp = {sha[r]: pop[r] for r in reps}
    return dict(reps=reps_out, rep_of=out_rep, rep_smp=rep_smp, record=record)


def _within_member(finder, r, Sm, radius_R):
    """a member within its representative's radius (a leader's duplicate: within radius + 2
    EXACT_R, as round 13's)."""
    return within(finder.S[r], Sm, radius_R + 2 * CR.EXACT_R, finder.role)


def recover(prev, smps, shas, weight, radius_R, failed, tries=None, nproc=1, role=CR.ROLE):
    """A representative that did not build: its members return to unserved, it leaves the
    candidates, and the greedy runs again on them with every other built and planned
    representative fixed (the seeds, in their ranks); a member served by ATTEMPTS failed
    representatives goes to the fallback NOT-BUILT (named and counted). tries: a member's
    sha -> its failed representatives so far. Returns plan()'s result with fallback, tries.
    """
    bad, tries = set(failed), dict(tries or {})
    for h, r in zip(shas, prev["rep_of"]):
        if r in bad:
            tries[h] = tries.get(h, 0) + 1
    keep = [i for i, h in enumerate(shas) if tries.get(h, 0) < ATTEMPTS]
    seeds = [
        (r["sha"], prev["rep_smp"][r["sha"]]) for r in prev["reps"] if r["sha"] not in bad
    ]
    out = plan(
        [smps[i] for i in keep],
        [shas[i] for i in keep],
        np.asarray(weight, np.int64)[keep],
        radius_R,
        seeds,
        set(prev["record"]["exclude"]) | bad,
        nproc,
        role,
    )
    out["fallback"] = sorted(h for h in shas if tries.get(h, 0) >= ATTEMPTS)
    out["tries"] = tries
    out["record"]["fallback_not_built"] = len(out["fallback"])
    return out


def serve(rep_smps, m, t_R, role=CR.ROLE):
    """The run-time choice (note 4.6 (v)): the first representative within t in the stored
    rank order (rep_smps in rank order); None: no model within t (the fallback, named)."""
    Sm = section(m)
    for k, r in enumerate(rep_smps):
        if within(section(r), Sm, t_R, role):
            return k
    return None
