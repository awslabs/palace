# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE 3D PLAN OF A LIBRARY BUILD (package P6, the Python half of commit a3; design note
4b, 6.1-6.5, 7.5, 9.2 (2) (a), 11.2, 11.3; rulings P6-R2, R4, R5, R27, R30, R47, R48, R49).

ONE PASS, before any leg: the cover of the preflight's 3D owners (cover3d at t - t / 8,
seeds = a store's BUILT representatives in rank); every member's ASSIGNMENT BY THE RULE M
at t (6.1, M1 read as BUILT): the representatives within t scanned in rank, the first whose
record's K is at least the member's serves (M3, M4), so a member is assigned only where
pairs.within3d says within (the verification); a member none serves is re-covered; THE
READING of every assignment by 7.5's rule (the placed box nearest the member's own box,
the boxes the K records', P6-R47; exact); the members' owned stretches mapped into the
representative's device frame by the inverse placement of that reading; and the outputs:
per NEW representative its problem file (the page's A) and plan row (B's rank and
problem), the build list, the plan record (per member its reading). The K record is read,
never evaluated (P6-R49). Python only; Palace does not read it.
"""

import argparse
import itertools
import json
import multiprocessing
import os
import resource
import sys
import time
from fractions import Fraction

from . import cover3d as C
from . import pairs as PR
from . import problem3d as P3

MATCHING_TOLERANCE_R = 0.02  # t, the rule constant (decisions 2439, 2513; P6-R7)
PLANNING_MARGIN = 8  # the balls at t - t / 8 (P6-R2: a convention; 0.0175 R at t = 0.02 R)
PLAN_VERSION = 1
RECOVER_ROUNDS = 8  # a member is within t of itself: one round serves every member left
COLUMNS = (
    "name",
    "kind",
    "K",
    "K_cause",
    "rank",
    "key",
    "members",
    "weight",
    "problem",
    "plan_row",
    "entry",
    "supersedes",
    "edge_length_R",
    "box_x_um",
    "box_y_um",
)


def box_corners(box):
    """The four plan corners of a K record's box (x M + O in the device; x0, x1 by y)."""
    M, O = box["M"], box["O"]
    return [
        (O[0] + (x * M[0] + y * M[2]), O[1] + (x * M[1] + y * M[3]))
        for x in (box["x0"], box["x1"])
        for y in (box["y0"], box["y1"])
    ]


def placement(rr, rm):
    """7.5: the representative's reading rr and the member's rm (O um, M row major, both in
    the device) give M_p = M_r^T M_m and O_p = O_m - O_r M_p, each entry a sum of two
    products in index order (binary64; no fused operation in Python)."""
    Mr, Mm, Or, Om = rr["M"], rm["M"], rr["O"], rm["O"]
    Mp = [Mr[0 + i] * Mm[0 + j] + Mr[2 + i] * Mm[2 + j] for i in (0, 1) for j in (0, 1)]
    Op = [Om[j] - (Or[0] * Mp[0 + j] + Or[1] * Mp[2 + j]) for j in (0, 1)]
    return Mp, Op


def place(x, Mp, Op):
    """x_u = O_p + x M_p."""
    return (Op[0] + (x[0] * Mp[0] + x[1] * Mp[2]), Op[1] + (x[0] * Mp[1] + x[1] * Mp[3]))


def unplace(x, Mp, Op):
    """The inverse placement: x_b = (x_u - O_p) M_p^T (M_p orthonormal)."""
    d0, d1 = x[0] - Op[0], x[1] - Op[1]
    return (d0 * Mp[0] + d1 * Mp[1], d0 * Mp[2] + d1 * Mp[3])


def bottleneck(A, B):
    """The bottleneck distance, SQUARED and EXACT, between two sets of four plan points: the
    smallest over the 24 one-to-one pairings of the largest squared distance of a pair (the
    binary64 points' exact values, 5.3)."""
    d = [
        [
            (Fraction(a[0]) - Fraction(b[0])) ** 2 + (Fraction(a[1]) - Fraction(b[1])) ** 2
            for b in B
        ]
        for a in A
    ]
    return min(max(d[k][p[k]] for k in range(4)) for p in itertools.permutations(range(4)))


def reading(rep, member, matched):
    """THE READING (7.5; P6-R27, R30, R47 Q1): of the matched pairs (i_r, i_m), the one
    whose placed box (the representative's K record box placed by the pair) lies nearest
    the member's own box by the exact bottleneck; an exact tie by the smaller i_r, then
    i_m. A representative with no box (a stored entry: P6-R47) takes the first matched
    pair, and the second value says so (READING-NO-BOX)."""
    matched = sorted(matched)
    if rep.get("box") is None:
        return matched[0], True
    own, cr = box_corners(member["box"]), box_corners(rep["box"])

    def D(pair):
        Mp, Op = placement(rep["readings"][pair[0]], member["readings"][pair[1]])
        return bottleneck([place(c, Mp, Op) for c in cr], own)

    return min(matched, key=lambda pair: (D(pair), pair)), False


_JOB = {}  # the members, the representatives and their candidates (fork-shared)


def _assign(job):
    """M at t (6.1) for some members: per member the first representative in rank with the
    record's K at least its own (M3) and some reading pair within t by the distance (M2),
    then its reading among every matched pair (M6). K-short or not within: the scan goes
    on (M4)."""
    t, role, which = job
    mem, reps, cand = _JOB["members"], _JOB["reps"], _JOB["cand"]
    out = []
    for m in which:
        M, got = mem[m], None
        for r in sorted(cand.get(m, {}), key=lambda r: reps[r]["rank"]):
            R = reps[r]
            if R["K"] < M["K"]:
                continue
            pairs = [
                (ir, im) for im, ir in cand[m][r] if PR.within3d(R, ir, M, im, t, role)[0]
            ]
            if pairs:
                (ir, im), nobox = reading(R, M, pairs)
                got = (r, ir, im, nobox, len(pairs))
                break
        out.append((m, got))
    return out


def assign(members, reps, t, nproc=1, role=PR.MERGED):
    """THE ASSIGNMENT BY M at t of every member (index into members) over the
    representatives reps (dicts with rank, K and pairs.py's fields; the plan reads every
    one as BUILT): {m: (r, i_r, i_m, no_box, matched pairs) or None}. The finder (cover3d)
    gives the candidates; pairs.within3d decides; the answer is independent of nproc."""
    numbers_m, numbers_r = C.Numbers(members, role), C.Numbers(reps, role)
    A = C.Index(numbers_m, range(len(members)), t)
    B = C.Index(numbers_r, range(len(reps)), t)
    cand = {}
    for (m, r), rows in C.candidates_between(A, B, t).items():
        cand.setdefault(m, {})[r] = rows
    order = list(range(len(members)))
    k = max(1, 8 * nproc)
    jobs = [(t, role, order[i::k]) for i in range(k)]
    _JOB.update(members=members, reps=reps, cand=cand)
    try:
        if nproc > 1:
            with multiprocessing.get_context("fork").Pool(nproc) as pool:
                res = pool.map(_assign, jobs, chunksize=1)
        else:
            res = [_assign(j) for j in jobs]
    finally:
        _JOB.clear()
    return dict(x for part in res for x in part)


def mapped_stretches(rep, member, ir, im):
    """The member's owned stretch in the representative's device frame (um), by the inverse
    placement of its reading: [(name, polyline)], the name the member's owner (its further
    polylines '<owner>/<j>')."""
    Mp, Op = placement(rep["readings"][ir], member["readings"][im])
    out = []
    for j, poly in enumerate(member["owned"]):
        name = str(member["owner"]) if j == 0 else "%d/%d" % (member["owner"], j)
        out.append((name, [unplace(x, Mp, Op) for x in poly]))
    return out


def edge_length_R(P):
    """The size proxy of the price table (the cost lane's): the metal-edge length in the
    cut, pieces of depth >= 0 on both sheets, in R (reading 0)."""
    r = P["readings"][0]
    return sum(
        ((b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2) ** 0.5
        for a, b, d in zip(r["a"], r["b"], P["maxdepth"])
        if d >= 0.0
    )


class PlanRefused(Exception):
    """The plan cannot be made as the rule says: CODE and what."""

    def __init__(self, code, detail):
        super().__init__("%s: %s" % (code, detail))
        self.code = code


def _rep(P, rank, seed=None):
    return dict(P, rank=rank, seed=seed)


def plan(pre, store=None, nproc=1, tie=None, role=PR.MERGED):
    """THE PLAN, ONE PASS (9.2 (2) (a)) of a preflight pre (problem3d.read_preflight) with
    the seeds of store (problem3d.read_store, or None). tie: {owner: key} (default: the
    canonical tie key, 6.4). Returns {reps, rows, counts, recover, refused} (by owner and
    key: the members' order and nproc change nothing)."""
    t = MATCHING_TOLERANCE_R
    tb = t - t / PLANNING_MARGIN
    if pre["meta"]["t_R"] != t or (store is not None and store["t_R"] != t):
        raise PlanRefused("TOLERANCE", "the preflight's or the store's t is not %r" % t)
    members = pre["problems"]
    seeds = store["seeds"] if store else []
    ties = tie or {P["owner"]: P3.tie_key(P, pre["meta"]["R_um"]) for P in members}
    stored_keys = {s["key"] for s in (store["seeds"] + store["other"])} if store else set()
    used = [s["rank"] for s in seeds] + (
        [o["rank"] for o in store["other"]] if store else []
    )
    nxt = rank0 = max(used, default=-1) + 1  # new ranks follow every stored one
    R = [_rep(s["P"], s["rank"], seed=s) for s in seeds]  # every representative, by rank
    by_owner = {P["owner"]: k for k, P in enumerate(members)}
    got, left, rounds, greedy_of = {}, list(range(len(members))), [], {}
    for rnd in range(RECOVER_ROUNDS + 1):
        sub = [members[m] for m in left]
        res = C.cover(
            sub,
            tb,
            [ties[P["owner"]] for P in sub],
            seeds=[r for r in R] if rnd == 0 else [],
            nproc=nproc,
            role=role,
        )
        if rnd == 0:
            greedy_of = res["served_by"]
        first = len(R)
        for o in res["reps"]:
            R.append(_rep(members[by_owner[o]], nxt))
            nxt += 1
        new = assign(sub, R if rnd == 0 else R[first:], t, nproc, role)
        off = 0 if rnd == 0 else first
        for k, a in new.items():
            if a is not None:
                got[left[k]] = (a[0] + off,) + a[1:]
        rounds.append(dict(round=rnd, members=len(sub), representatives=len(R) - first))
        left = [m for m in left if m not in got]
        if not left:
            break
    keys = {}
    for k, r in enumerate(R):
        r["key"] = r["seed"]["key"] if r["seed"] else P3.key_digest(r)
        if r["seed"] is None and r["key"] in stored_keys:
            raise PlanRefused(
                "STORED-KEY",
                "a new representative's key %s is a stored key" % r["key"][:16],
            )
        if r["key"] in keys:
            raise PlanRefused(
                "KEY-TWICE",
                "two representatives of key %s (K %d, %d)"
                % (r["key"][:16], R[keys[r["key"]]]["K"], r["K"]),
            )
        keys[r["key"]] = k
    return _result(pre, R, members, got, left, rounds, greedy_of, rank0)


def _result(pre, R, members, got, left, rounds, greedy_of, nxt):
    """The plan by owner and key: a new representative M assigns no member is dropped
    (EMPTY: no member's first match, so no answer moves) and the new ranks closed up."""
    served = {}
    for m in sorted(got):
        served.setdefault(got[m][0], []).append(m)
    keep = [k for k, r in enumerate(R) if r["seed"] is not None or k in served]
    reps, rank = [], {}
    for k in keep:
        r = R[k]
        if r["seed"] is None:
            r["rank"], nxt = nxt, nxt + 1
        mem = [members[m] for m in served.get(k, [])]
        box = r.get("box")
        reps.append(
            dict(
                key=r["key"],
                rank=r["rank"],
                seed=r["seed"] is not None,
                name=r["seed"]["name"] if r["seed"] else None,
                owner=None if r["seed"] else r["owner"],
                kind=PR.KINDS[r["kind"]] if r["seed"] else P3.page_kind(r),
                K=int(r["K"]),
                K_cause=r["K_cause"],
                members=sorted(P["owner"] for P in mem),
                weight=sum(int(P["weight"]) for P in mem),
                edge_length_R=round(edge_length_R(r), 6),
                box_x_um=None if box is None else round(box["x1"] - box["x0"], 6),
                box_y_um=None if box is None else round(box["y1"] - box["y0"], 6),
            )
        )
        rank[k] = r["rank"]
    rows, nobox, differs = [], 0, 0
    for m in sorted(got, key=lambda m: members[m]["owner"]):
        k, ir, im, nb, n = got[m]
        o = members[m]["owner"]
        rows.append(dict(member=o, reading=[R[k]["key"], ir, im], matched=n))
        nobox += nb
        mine = ("seed", k) if R[k]["seed"] is not None else ("member", R[k]["owner"])
        differs += greedy_of.get(o) != mine
    fam = lambda xs, f: sum(1 for x in xs if x == f)  # noqa: E731
    new = [r for r in reps if not r["seed"]]
    counts = dict(
        members={f: fam([P["family"] for P in members], f) for f in P3.FAMILIES},
        refused=len(pre["refused"]),
        representatives_new={
            f: fam([r["kind"].split("-")[0] for r in new], f) for f in P3.FAMILIES
        },
        new_by_K={str(K): fam([r["K"] for r in new], K) for K in (80, 160)},
        cover_new={  # the cover's new representatives by family, before the EMPTY drop
            f: fam([P3.page_kind(r).split("-")[0] for r in R if r["seed"] is None], f)
            for f in P3.FAMILIES
        },
        seeds=sum(1 for r in R if r["seed"] is not None),
        served_by_seeds=sum(
            len(served.get(k, [])) for k, r in enumerate(R) if r["seed"] is not None
        ),
        empty_dropped=sum(
            1 for k, r in enumerate(R) if r["seed"] is None and k not in served
        ),
        unservable=sorted(members[m]["owner"] for m in left),
        reading_no_box=nobox,
        greedy_differs_from_M=differs,
    )
    problems = {r["key"]: r for r in R}  # not written: the representatives' problems
    return dict(
        reps=reps,
        rows=rows,
        counts=counts,
        recover=rounds,
        refused=pre["refused"],
        problems=problems,
    )


def input_digests(pre):
    """The plan's input, free of the rows' order: preflight.json's and owners.npz's sha256
    and the problems' content digest (per owner, in owner order: its key digest, family,
    weight and K record), with the owners the reader refused."""
    rows = [
        [
            P["owner"],
            P3.key_digest(P),
            P["family"],
            P["weight"],
            P["K"],
            P["K_cause"],
            P["box"],
        ]
        for P in pre["problems"]
    ]
    content = P3.entrycheck.canon_digest([rows, [list(x) for x in pre["refused"]]])
    keep = ("preflight.json", "owners.npz")
    return dict({k: pre["sha256"][k] for k in keep}, problems=content)


def write(res, pre, out, rule, run=None):
    """The plan's files in out: problems/<key>.problem.json and rows/<key>.plan-row.json of
    every NEW representative (the builder reads them: devcut.entry.read_problem,
    plan_record), build-list.tsv (one row a model to build), plan-record.json (per member
    its reading; byte-equal for one plan) and, when given, plan-run.json (time, memory)."""
    for d in ("problems", "rows"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    meta, by_owner = pre["meta"], {P["owner"]: P for P in pre["problems"]}
    stretches = {}
    for row in res["rows"]:
        key, ir, im = row["reading"]
        rep = res["problems"][key]
        if rep["seed"] is None:
            got = mapped_stretches(rep, by_owner[row["member"]], ir, im)
            stretches.setdefault(key, []).extend(got)
    lines = ["\t".join(COLUMNS)]
    for r in res["reps"]:
        if r["seed"]:
            continue
        P = res["problems"][r["key"]]
        pf, rf = "problems/%s.problem.json" % r["key"], "rows/%s.plan-row.json" % r["key"]
        P3.write_json(
            os.path.join(out, pf),
            P3.problem_file(P, meta, sorted(stretches[r["key"]]), r["key"]),
        )
        prow = dict(
            key=r["key"],
            kind=r["kind"],
            rank=r["rank"],
            box_of=None,
            problem=P3.problem_record(P),
        )
        P3.write_json(os.path.join(out, rf), prow)
        vals = dict(
            r, name="r%05d" % r["rank"], problem=pf, plan_row=rf, entry="", supersedes=""
        )
        vals["members"] = len(r["members"])
        lines.append("\t".join("" if vals[c] is None else str(vals[c]) for c in COLUMNS))
    tmp = os.path.join(out, "build-list.tsv.partial")
    with open(tmp, "w") as f:
        f.write("\n".join(lines) + "\n")
    os.replace(tmp, os.path.join(out, "build-list.tsv"))
    keep = ("counts", "recover", "refused", "reps", "rows")
    record = dict(
        plan_version=PLAN_VERSION,
        rule=rule,
        input=input_digests(pre),
        k_source=meta["k_source"],
    )
    record.update({k: res[k] for k in keep})
    P3.write_json(os.path.join(out, "plan-record.json"), record)
    if run is not None:
        P3.write_json(os.path.join(out, "plan-run.json"), run)
    return record


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="python -m keys.plan3d", description=__doc__.split("\n\n")[0]
    )
    ap.add_argument("--preflight", required=True, help="the preflight directory")
    ap.add_argument(
        "--store", default=None, help="a store's process-library.json (the seeds)"
    )
    ap.add_argument("--out", required=True, help="a new directory for the plan's files")
    ap.add_argument("--nproc", type=int, default=1)
    ap.add_argument(
        "--tie", default=None, help="TEST ONLY: a JSON {owner: key} for the ties"
    )
    ap.add_argument(
        "--reference-ground", action="store_true", help="TEST ONLY: the reference's GROUND"
    )
    a = ap.parse_args(argv)
    if os.path.exists(a.out):
        print("PLAN3D REFUSED %s exists: a plan is written once" % a.out)
        return 2
    t0 = time.time()
    pre = P3.read_preflight(a.preflight)
    store = P3.read_store(a.store) if a.store else None
    tie = None
    if a.tie:
        with open(a.tie) as f:
            tie = {int(k): v for k, v in json.load(f).items()}
    role = PR.REFERENCE if a.reference_ground else PR.MERGED
    res = plan(pre, store, a.nproc, tie, role)
    t = MATCHING_TOLERANCE_R
    rule = dict(
        t_R=t,
        t_ball_R=t - t / PLANNING_MARGIN,
        tie="given" if tie else "canonical",
        ground="reference" if role else "merged",
    )
    usage = [
        resource.getrusage(w).ru_maxrss
        for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)
    ]
    run = dict(
        wall_s=round(time.time() - t0, 1),
        peak_rss_gb=[round(u / 1e6, 3) for u in usage],
        nproc=a.nproc,
        files_sha256=pre["sha256"],
    )
    rec = write(res, pre, a.out, rule, run)
    c = rec["counts"]
    print(
        "PLAN3D OK %s new=%s seeds=%d unservable=%d wall=%.0fs"
        % (a.out, c["representatives_new"], c["seeds"], len(c["unservable"]), run["wall_s"])
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
