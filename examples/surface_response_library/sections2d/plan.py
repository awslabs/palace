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

import functools
import hashlib
import heapq
import json
import os
import pickle
import resource
import shutil
import sys
import threading
import time

import numpy as np
from scipy.spatial import cKDTree

from keys import pairs as PR
from keys import stepend
from keys.workers import Workers

from . import cover_ref as CR

ATTEMPTS = 3  # a representative that did not build: its ball re-covered at most this often
PAIRS_ROLE = {"k4": PR.REFERENCE}  # cover_ref's role -> the pair predicate's (no other)
# P10BC-R82 (1): REFERENCE kept (called by tests only in keys/pairs.py); stricter than the product's MERGED (a REFERENCE pair
# is a MERGED pair)
WEIGHT_JOB = 2048  # the weight pass's job: this many problems whatever the worker count (a resume record's unit)
EVERY_S = 60.0  # the greedy's state saved and the progress line printed at most this often
SECTION_CACHE = 1 << 15  # a weight-pass worker's sections kept read back from the store


def peak_gb():
    """the peak RSS (GB) of this process and of its largest child (Linux: KiB)."""
    s = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    c = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return round(s / 2**20, 3), round(c / 2**20, 3)


def _replace(path, write):
    """PATH written by WRITE(file) as PATH.new, then renamed (stepend.replace_whole: a stopped or failed writer leaves no
    half-written PATH and no PATH.new)."""
    stepend.replace_whole(path, write)


class ResumeRecord:
    """THE PLAN'S RESUME RECORD, a directory that lives only while the plan is unfinished: binding.json (what the plan is of: a
    restart of another binding is refused by name, PLAN-RESUME), each weight-pass job's keys (weights-<lo>-<hi>.npy, once
    made), the greedy's state (greedy.npz, at most every EVERY_S seconds) and the workers' store (store/)."""

    def __init__(self, path, binding):
        self.path, b = path, os.path.join(path, "binding.json")
        os.makedirs(os.path.join(path, "store"), exist_ok=True)
        for f in [f for f in os.listdir(path) if f.endswith(".new")]:
            os.remove(os.path.join(path, f))
        if os.path.isfile(b):
            with open(b) as f:
                if json.load(f) != binding:
                    raise ValueError("PLAN-RESUME: %s was made for other inputs: a person removes it" % path)
        elif set(os.listdir(path)) != {"store"} or os.listdir(os.path.join(path, "store")):   # work, no binding
            raise ValueError("PLAN-RESUME: %s holds work but no binding.json (a removal cut short, or not a record of "
                             "this step): a person removes it" % path)
        else:
            _replace(b, lambda f: f.write(json.dumps(binding, sort_keys=True).encode()))

    def job(self, lo, hi):
        """the keys of the job of problems lo..hi-1 once made (None: not made; a file of another length is not it)."""
        p = os.path.join(self.path, "weights-%d-%d.npy" % (lo, hi))
        k = np.load(p) if os.path.isfile(p) else None
        return k if k is not None and len(k) == hi - lo else None

    def put_job(self, lo, hi, keys):
        _replace(os.path.join(self.path, "weights-%d-%d.npy" % (lo, hi)), lambda f: np.save(f, keys))

    def greedy(self):
        p = os.path.join(self.path, "greedy.npz")
        if not os.path.isfile(p):
            return None
        with np.load(p) as z:
            return {k: z[k] for k in z.files}

    def put_greedy(self, **state):
        _replace(os.path.join(self.path, "greedy.npz"), lambda f: np.savez(f, **state))

    def remove(self):
        remove_record(self.path)


def remove_record(path):
    """the resume record at PATH removed with its binding.json last: a removal cut short (a SIGKILL) leaves a record that
    still names its inputs (the same command takes it up or ends its removal), never work without a binding."""
    if os.path.isdir(path):
        for f in sorted(os.listdir(path), key=lambda f: f == "binding.json"):
            p = os.path.join(path, f)
            try:   # as before, an error ignored (a record left with work and no binding is refused by name)
                shutil.rmtree(p) if os.path.isdir(p) and not os.path.islink(p) else os.remove(p)
            except OSError:
                pass
    shutil.rmtree(path, ignore_errors=True)


class Progress:
    """THE PROGRESS LINE (stderr, every EVERY_S seconds from a thread of its own, and at each phase's end):
    PLANFILE PROGRESS <phase> done=<k> of <n> rate=<a minute> eta=<UTC> (weights: the jobs of WEIGHT_JOB problems; greedy:
    the members served of the members to serve)."""

    def __init__(self, out=None):
        self.out, self.stop, self.t0, self.made = out or sys.stderr, None, time.time(), 0
        self.phase, self.done, self.total = "fold", 0, 0

    def begin(self, phase, done, total):
        self.phase, self.done, self.total, self.made, self.t0 = phase, done, total, 0, time.time()
        if self.stop is None:
            self.stop = threading.Event()
            threading.Thread(target=lambda: [self.line() for _ in iter(lambda: self.stop.wait(EVERY_S), True)],
                             daemon=True).start()

    def line(self):
        rate = 60.0 * self.made / max(time.time() - self.t0, 1e-9)
        eta = time.time() + 60.0 * (self.total - self.done) / rate if rate > 0 else None
        print("PLANFILE PROGRESS %s done=%d of %d rate=%.2f/min eta=%s" % (self.phase, self.done, self.total, rate, "-" if eta
              is None else time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(eta))), file=self.out, flush=True)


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


def write_store(d, finder, w, served, r_R):
    """THE WORKERS' STORE in directory D: all a weight-pass worker reads (store_open), nothing of the parent's process:
    the problems' section arrays (one pickle each: their exact types, in one file with its offsets), the finder's numbers,
    each problem's R and bucket, the weights, the served flags, the radius and the role. Each file .new, then renamed."""
    off = [0]
    os.makedirs(d, exist_ok=True)

    def sections(f):
        for s in finder.S:
            b = pickle.dumps(s, protocol=4)
            f.write(b)
            off.append(off[-1] + len(b))
    _replace(os.path.join(d, "sections.bin"), sections)
    arrays = dict(F=finder.F, bucket=finder.bucket, R=np.array([p["R"] for p in finder.P], float), w=w, served=served,
                  off=np.asarray(off, np.int64))
    for k, x in arrays.items():
        _replace(os.path.join(d, k + ".npy"), lambda f, x=x: np.save(f, np.asarray(x)))
    _replace(os.path.join(d, "meta.json"), lambda f: f.write(json.dumps({"r_R": r_R, "role": finder.role}).encode()))
    return d


_STORE = {}  # a weight-pass worker's store (store_open): read-only arrays, its trees made a bucket at a time


def store_open(d):
    """a spawned weight-pass worker's start: the store's arrays opened read-only (mapped, not copied)."""
    _STORE.update({k: np.load(os.path.join(d, k + ".npy"), mmap_mode="r") for k in ("F", "bucket", "R", "w", "served",
                                                                                   "off")}, trees={}, idx={})
    with open(os.path.join(d, "meta.json")) as f:
        _STORE.update(json.load(f))
    _STORE["bin"] = np.memmap(os.path.join(d, "sections.bin"), np.uint8, "r") if _STORE["off"][-1] else None
    _store_section.cache_clear()


@functools.lru_cache(maxsize=SECTION_CACHE)
def _store_section(j):
    o = _STORE["off"]
    return pickle.loads(_STORE["bin"][o[j]: o[j + 1]].tobytes())


def _store_ball(i):
    """Finder.ball(i, r_R) from the store: the same bucket's tree made from the same numbers, the same candidates, the
    plan's distance on the same section arrays (so the same ball)."""
    st, b = _STORE, int(_STORE["bucket"][i])
    if b not in st["trees"]:
        st["idx"][b] = np.flatnonzero(np.asarray(st["bucket"]) == b)
        st["trees"][b] = cKDTree(np.asarray(st["F"][st["idx"][b]]))
    t = st["r_R"] * float(st["R"][i])
    hit = st["trees"][b].query_ball_point(np.asarray(st["F"][i]), t * (1 + 1e-9), p=np.inf)
    cand, Si = st["idx"][b][np.asarray(hit, np.int64)], _store_section(i)
    return np.array(sorted(int(j) for j in cand if j != i and within(Si, _store_section(int(j)), st["r_R"], st["role"])),
                    np.int64)


def _store_keys(job):
    """_keys of JOB (lo, hi) in a spawned worker: (lo, the keys as an int64 array)."""
    lo, hi = job
    w, served = np.asarray(_STORE["w"]), np.asarray(_STORE["served"])
    return lo, np.array([int(w[i]) * (not served[i]) + int(w[b][~served[b]].sum()) for i in range(lo, hi)
                         for b in (_store_ball(i),)], np.int64)


def weight_pass(finder, w, served, r_R, nproc=1, resume=None, progress=None):
    """every problem's closed-ball unserved weight (an integer): one query each, in jobs of WEIGHT_JOB problems, each
    job's keys kept in RESUME once made (a restart makes only the jobs it lacks); in this process (nproc 1) or in nproc
    SPAWNED workers reading the workers' store (write_store: no forked copy of this process)."""
    _SHARED.update(finder=finder, w=w, served=served, r_R=r_R)
    n = len(w)
    jobs = [(lo, min(n, lo + WEIGHT_JOB)) for lo in range(0, n, WEIGHT_JOB)]
    keys = {lo: resume.job(lo, hi) for lo, hi in jobs} if resume is not None else {}
    todo, pool, tmp, hi_of = [j for j in jobs if keys.get(j[0]) is None], None, None, dict(jobs)
    progress and progress.begin("weights", len(jobs) - len(todo), len(jobs))
    try:
        if todo and nproc > 1:   # the store's folder named first and made by write_store inside this try
            d = os.path.join(resume.path, "store") if resume is not None else stepend.scratch_name("plan-store-")
            tmp = None if resume is not None else d
            pool = Workers(nproc, _store_keys, "spawn", store_open, (write_store(d, finder, w, served, r_R),))
        for lo, k in pool.run(todo) if pool else ((j[0], np.array(_keys(j), np.int64)) for j in todo):
            keys[lo] = k
            resume is None or resume.put_job(lo, hi_of[lo], k)
            if progress:
                progress.done, progress.made = progress.done + 1, progress.made + 1
    finally:
        try:
            pool is None or pool.close()
        finally:   # the scratch store removed even if a stop lands above
            tmp is None or shutil.rmtree(tmp, ignore_errors=True)
    return np.concatenate([keys[lo] for lo, _ in jobs]).astype(np.int64) if jobs else np.zeros(0, np.int64)


def lazy_greedy(w, sha, ball, keys, served, rep_of, candidate, cache=2048, resume=None, progress=None):
    """cover_ref.greedy_cover's rule over the unserved candidates with ub = keys (the closed
    balls' unserved weights), each ball made when needed (a bounded cache): pop (-key,
    sha); an entry exact for the current state is the choice; else its unserved weight is
    recomputed and pushed back (dropped at 0). served and rep_of are updated in place.
    RESUME: the state (heap, served, rep_of, choices, counters, the cache's keys in order) saved
    at most every EVERY_S seconds and at the end, and taken up by a restart (the cache made again
    uncounted: the stats are an unstopped run's).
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
    z, total = (resume.greedy() if resume is not None else None), left
    if z is not None:  # a restart: the saved state; the ball cache made again, uncounted
        heap = [(k, sha[i], i, v) for k, i, v in zip(*(z[x].tolist() for x in ("heap_k", "heap_i", "heap_v")))]
        served[:], rep_of[:], reps = z["served"], z["rep_of"], z["reps"].tolist()
        ver, left, st["pops"], st["recomputed"], st["balls"] = z["counts"].tolist()
        for i in z["memo"].tolist():
            memo[i] = ball(i)

    def save():
        resume.put_greedy(heap_k=np.array([h[0] for h in heap], np.int64), heap_i=np.array([h[2] for h in heap], np.int64),
                          heap_v=np.array([h[3] for h in heap], np.int64), served=served, rep_of=rep_of,
                          reps=np.asarray(reps, np.int64), memo=np.asarray(list(memo), np.int64),
                          counts=np.array([ver, left, st["pops"], st["recomputed"], st["balls"]], np.int64))
    progress and progress.begin("greedy", total - left, total)
    last, left0 = time.time(), left
    while heap and left:
        if resume is not None and time.time() - last >= EVERY_S:
            save()
            last = time.time()
        if progress:
            progress.done, progress.made = total - left, left0 - left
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
    resume is None or save()
    return reps, st


def plan_binding(shas, w, radius_R, seeds, exclude, role):
    """what a plan's resume record is of: the members in their order (shas, weights), the radius, the seeds' shas, the excluded,
    the role, and the code of the cover (this file, cover_ref, smp, keys/pairs): a restart that differs is refused."""
    h = hashlib.sha256(json.dumps([list(shas), np.asarray(w).tolist(), radius_R, [s for s, _ in seeds], sorted(exclude),
                                   role]).encode())
    here = os.path.dirname(os.path.abspath(__file__))
    for p in [os.path.join(here, f) for f in ("plan.py", "cover_ref.py", "smp.py")] + [PR.__file__]:
        with open(p, "rb") as f:
            h.update(f.read())
    return {"sha256": h.hexdigest(), "members": len(shas), "radius_R": radius_R, "role": role}


def plan(smps, shas, weight, radius_R, seeds=(), exclude=(), nproc=1, role=CR.ROLE, resume_dir=None, progress=None):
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
    resume = None if resume_dir is None else ResumeRecord(resume_dir, plan_binding(shas, w, radius_R, seeds, ex, role))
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
    keys = weight_pass(finder, wl, served, radius_R, nproc, resume, progress)
    T.append(time.time())
    chosen, st = lazy_greedy(
        wl, sha, lambda i: finder.ball(i, radius_R), keys, served, rep_of, candidate, resume=resume, progress=progress
    )
    reps += chosen
    progress and progress.line()  # the greedy's last line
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
