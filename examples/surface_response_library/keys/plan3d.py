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
the boxes the K records', P6-R47; exact, the placements within their rounding bound tied
and read in the canonical order, P6-R63); the members' owned stretches mapped into the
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
import shutil
import sys
import time
from fractions import Fraction

from devcut import recipe as DR

from . import cover3d as C
from . import pairs as PR
from . import problem3d as P3
from . import stepend
from .poolpreflight import POOL_FILE

MATCHING_TOLERANCE_R = 0.02  # t, the rule constant (decisions 2439, 2513; P6-R7)
PLANNING_MARGIN = 8  # the balls at t - t / 8 (P6-R2: a convention; 0.0175 R at t = 0.02 R)
PLAN_VERSION = 2  # 2: not_built, recipe_version, supersedes, the counts by cause (P6-R63)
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


def tie_bound(rep, member, matched):
    """THE READING'S ROUNDING BOUND E (um; the lane's READING-TIE.md, ruling P6-R63 (2)):
    2^-47 X + 2^-36 W bounds the rounding of a placed box's bottleneck distance in either
    twin; X the largest device coordinate of the pairs' reading origins and the boxes'
    origins, W the largest box coordinate or |O_r - O_F|_1 of the pairs."""
    rb, mb, ro = rep["box"], member["box"], [rep["readings"][i]["O"] for i, _ in matched]
    mo = [member["readings"][j]["O"] for _, j in matched]
    X = max(abs(v) for O in ro + mo + [rb["O"], mb["O"]] for v in O)
    W = max(
        [abs(b[k]) for b in (rb, mb) for k in ("x0", "x1", "y0", "y1")]
        + [abs(O[0] - rb["O"][0]) + abs(O[1] - rb["O"][1]) for O in ro]
    )
    return Fraction(2.0**-47) * Fraction(X) + Fraction(2.0**-36) * Fraction(W)


def reading(rep, member, matched):
    """THE READING (7.5; P6-R27, R30, R47 Q1, R63 (2)): of the matched pairs (i_r, i_m),
    the one whose placed box (the representative's K record box placed by the pair) lies
    nearest the member's own box by the exact bottleneck; the pairs within B = 2 E
    (tie_bound) of the smallest distance are TIED and the smaller i_r, then i_m, decides. A
    representative with no box (a stored entry: P6-R47) takes the first matched pair, and
    the second value says so (READING-NO-BOX)."""
    matched = sorted(matched)
    if rep.get("box") is None:
        return matched[0], True
    own, cr = box_corners(member["box"]), box_corners(rep["box"])

    def D(pair):
        Mp, Op = placement(rep["readings"][pair[0]], member["readings"][pair[1]])
        return bottleneck([place(c, Mp, Op) for c in cr], own)

    Ds = [D(pair) for pair in matched]
    low, B = min(Ds), 2 * tie_bound(rep, member, matched)
    A = [d - low - B * B for d in Ds]  # d within B of the smallest: A <= 0 or A^2 <= ...
    return [p for p, a in zip(matched, A) if a <= 0 or a * a <= 4 * B * B * low][0], False


_JOB = {}  # the members, the representatives and their candidates (fork-shared)


def _assign(job):
    """M at t (6.1) for some members: per member the first representative in rank with the
    record's K at least its own (M3) and some reading pair within t by the distance (M2),
    then its reading among every matched pair (M6). K-short or not within: the scan goes
    on (M4); a stored NOT-BUILT entry within t serves none and the scan goes on (P6-R4),
    the first such one named for a member none serves."""
    t, role, which = job
    mem, reps, cand = _JOB["members"], _JOB["reps"], _JOB["cand"]
    out = []
    for m in which:
        M, got, nb = mem[m], None, None
        for r in sorted(cand.get(m, {}), key=lambda r: reps[r]["rank"]):
            R = reps[r]
            if R["K"] < M["K"] or (nb is not None and R["state"] == "NOT-BUILT"):
                continue
            pairs = [
                (ir, im) for im, ir in cand[m][r] if PR.within3d(R, ir, M, im, t, role)[0]
            ]
            if pairs and R["state"] == "NOT-BUILT":
                nb = r
            elif pairs:
                (ir, im), nobox = reading(R, M, pairs)
                got = (r, ir, im, nobox, len(pairs))
                break
        out.append((m, got, None if got else nb))
    return out


def assign(members, reps, t, nproc=1, role=PR.MERGED):
    """THE ASSIGNMENT BY M at t of every member (index into members) over the
    representatives reps (dicts with rank, K, state and pairs.py's fields; the plan reads
    every new one as BUILT): {m: (served, not_built)}: served (r, i_r, i_m, no_box, matched
    pairs) or None, not_built the first stored NOT-BUILT r within t of a member none serves,
    or None. The finder (cover3d) gives the candidates; pairs.within3d decides; the answer
    is independent of nproc."""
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
    return {m: (got, nb) for part in res for m, got, nb in part}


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


def _rep(P, rank, key, seed=None, state="NEW", supersedes=None):
    return dict(P, rank=rank, key=key, seed=seed, state=state, supersedes=supersedes)


def _new_rep(P, rank, stored, recipe):
    """A representative the cover chose, its key MET AGAIN in the store (P6-R63 (1)): a
    stored NOT-BUILT build of the plan's recipe version stands in its place at its stored
    rank (not listed again: a model that failed is not re-made by the same recipe); of
    another recipe version the key is listed again, a new build at the key's rank that
    supersedes it (the page's served-build rule; nothing stored is replaced). A stored key
    below the member's mode count cannot serve it: STORED-K-SHORT; a stored BUILT one
    serves every member within t of its K or below: else the member is not within t of its
    own key (UNSERVABLE)."""
    key = P3.key_digest(P)
    s = stored.get(key)
    if s is None:
        return _rep(P, rank, key)
    if s["K"] < P["K"] or s["state"] == "BUILT":
        code = "STORED-K-SHORT" if s["K"] < P["K"] else "UNSERVABLE"
        raise PlanRefused(
            code,
            "owner %d (K %d) meets the stored %s %s (K %d)"
            % (P["owner"], P["K"], s["state"], s["name"], s["K"]),
        )
    if s["recipe"] == recipe:
        return _rep(dict(P, K=s["K"]), s["rank"], key, seed=s, state="NOT-BUILT")
    return _rep(P, s["rank"], key, supersedes=s["name"])


def plan(pre, store=None, nproc=1, tie=None, role=PR.MERGED, recipe=None):
    """THE PLAN, ONE PASS (9.2 (2) (a)) of a preflight pre (problem3d.read_preflight) with
    the seeds of store (problem3d.read_store, or None), for builds of the recipe version
    recipe (with a store, an input: none is RECIPE-VERSION). tie: {owner: key} (default:
    the canonical tie key, 6.4). Returns {reps, rows, not_built, counts, recover, refused}
    (by owner and key: the members' order and nproc change nothing)."""
    t = MATCHING_TOLERANCE_R
    tb = t - t / PLANNING_MARGIN
    if pre["meta"]["t_R"] != t or (store is not None and store["t_R"] != t):
        raise PlanRefused("TOLERANCE", "the preflight's or the store's t is not %r" % t)
    if store is not None and not recipe:
        raise PlanRefused("RECIPE-VERSION", "a plan on a store names its recipe version")
    members = pre["problems"]
    seeds = store["seeds"] if store else []
    ties = tie or {P["owner"]: P3.tie_key(P, pre["meta"]["R_um"]) for P in members}
    stored = {s["key"]: dict(s, state="BUILT") for s in seeds}
    stored.update({o["key"]: o for o in (store["other"] if store else [])})
    # new ranks follow every stored one; R: every representative
    nxt = rank0 = max((s["rank"] for s in stored.values()), default=-1) + 1
    R = [_rep(s["P"], s["rank"], s["key"], seed=s, state="BUILT") for s in seeds]
    by_owner = {P["owner"]: k for k, P in enumerate(members)}
    got, nb, left, rounds, greedy_of = {}, {}, list(range(len(members))), [], {}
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
            R.append(_new_rep(members[by_owner[o]], nxt, stored, recipe))
            nxt += 1
        check = left + sorted(nb)  # a later model may serve a NOT-BUILT answer (P6-R4)
        new = assign(
            [members[m] for m in check], R if rnd == 0 else R[first:], t, nproc, role
        )
        off = 0 if rnd == 0 else first
        for k, (a, n) in new.items():
            m = check[k]
            if a is not None:
                got[m] = (a[0] + off,) + a[1:]
                nb.pop(m, None)
            elif n is not None and (m not in nb or R[n + off]["rank"] < R[nb[m]]["rank"]):
                nb[m] = n + off
        rounds.append(dict(round=rnd, members=len(sub), representatives=len(R) - first))
        left = [m for m in left if m not in got and m not in nb]
        own = sorted(
            o for o in res["reps"] if by_owner[o] not in got and by_owner[o] not in nb
        )
        if own or (left and rnd == RECOVER_ROUNDS):
            who = own or [members[m]["owner"] for m in left]
            raise PlanRefused("UNSERVABLE", "owners %s: within t of no model" % who[:8])
        if not left:
            break
    keys = {}
    for k, r in enumerate(R):
        if r["key"] in keys:
            raise PlanRefused(
                "KEY-TWICE",
                "two representatives of key %s (K %d, %d)"
                % (r["key"][:16], R[keys[r["key"]]]["K"], r["K"]),
            )
        keys[r["key"]] = k
    res = _result(pre, R, members, got, nb, rounds, greedy_of, rank0)
    return dict(res, recipe_version=recipe)


def _result(pre, R, members, got, nb, rounds, greedy_of, nxt):
    """The plan by owner and key: a new representative M assigns no member is dropped
    (EMPTY: no member's first match, so no answer moves) and the new ranks closed up (a
    re-made key keeps its stored rank); a stored NOT-BUILT entry met again is no
    representative: its members' answer NOT-BUILT is listed (not_built) by key and cause."""
    served = {}
    for m in sorted(got):
        served.setdefault(got[m][0], []).append(m)
    keep = [
        k
        for k, r in enumerate(R)
        if r["state"] == "BUILT" or (r["state"] == "NEW" and k in served)
    ]
    reps, rank = [], {}
    for k in keep:
        r = R[k]
        seed = r["state"] == "BUILT"
        if not seed and r["supersedes"] is None:
            r["rank"], nxt = nxt, nxt + 1
        mem = [members[m] for m in served.get(k, [])]
        box = r.get("box")
        reps.append(
            dict(
                key=r["key"],
                rank=r["rank"],
                seed=seed,
                name=r["seed"]["name"] if seed else None,
                owner=None if seed else r["owner"],
                kind=PR.KINDS[r["kind"]] if seed else P3.page_kind(r),
                supersedes=r["supersedes"],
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
        k, ir, im, no_box, n = got[m]
        o = members[m]["owner"]
        rows.append(dict(member=o, reading=[R[k]["key"], ir, im], matched=n))
        nobox += no_box
        mine = ("seed", k) if R[k]["state"] == "BUILT" else ("member", R[k]["owner"])
        differs += greedy_of.get(o) != mine
    not_built = [
        dict(member=members[m]["owner"], key=R[k]["key"], name=R[k]["seed"]["name"])
        for m, k in sorted(nb.items(), key=lambda x: members[x[0]]["owner"])
    ]
    causes = [R[k]["seed"]["cause"] for k in nb.values()]
    fam = lambda xs, f: sum(1 for x in xs if x == f)  # noqa: E731
    new = [r for r in reps if not r["seed"]]
    counts = dict(
        members={f: fam([P["family"] for P in members], f) for f in P3.FAMILIES},
        refused=len(pre["refused"]),
        representatives_new={
            f: fam([r["kind"].split("-")[0] for r in new], f) for f in P3.FAMILIES
        },
        new_by_K={str(K): fam([r["K"] for r in new], K) for K in (80, 160)},
        cover_new={  # the cover's choices by family, before the EMPTY drop
            f: fam([P3.page_kind(r).split("-")[0] for r in R if r["state"] != "BUILT"], f)
            for f in P3.FAMILIES
        },
        seeds=sum(1 for r in R if r["state"] == "BUILT"),
        served_by_seeds=sum(
            len(served.get(k, [])) for k, r in enumerate(R) if r["state"] == "BUILT"
        ),
        empty_dropped=sum(
            1 for k, r in enumerate(R) if r["state"] == "NEW" and k not in served
        ),
        not_built={c: causes.count(c) for c in sorted(set(causes))},
        stored_not_built_met=sum(1 for r in R if r["state"] == "NOT-BUILT"),
        remade=sum(1 for r in reps if r["supersedes"] is not None),
        reading_no_box=nobox,
        greedy_differs_from_M=differs,
    )
    reps.sort(key=lambda r: r["rank"])
    problems = {r["key"]: r for r in R}  # not written: the representatives' problems
    return dict(
        reps=reps,
        rows=rows,
        not_built=not_built,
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


def write(res, pre, out, rule, run=None, entry_version=None):
    """The plan's files in out: problems/<key>.problem.json and rows/<key>.plan-row.json of
    every NEW representative (the builder reads them: devcut.entry.read_problem,
    plan_record), build-list.tsv (one row a model to build), plan-record.json (per member
    its reading; byte-equal for one plan) and, when given, plan-run.json (time, memory).
    ENTRY_VERSION: the rows' problem record's (None: devcut.recipe.ENTRY_VERSION)."""
    entry_version = DR.ENTRY_VERSION if entry_version is None else entry_version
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
            supersedes=r["supersedes"],
            owner=int(P["owner"]),  # P10BC-R157 A: the representative's owner (a pooled one: POOL.json's), not the problem's
            problem=P3.problem_record(P, entry_version),
        )
        if entry_version == 2 and meta["k_source"] == "ONE-COUNT":  # P10BC-R154 (6): the entry's one word, in the row
            prow["problem"]["K_cause"] = DR.MODE_COUNT_CAUSE_V2  # (the problem file keeps the preflight's UNDECIDED)
        P3.write_json(os.path.join(out, rf), prow)
        vals = dict(r, name="r%05d" % r["rank"], problem=pf, plan_row=rf, entry="")
        vals["supersedes"] = r["supersedes"] or ""
        vals["members"] = len(r["members"])
        lines.append("\t".join("" if vals[c] is None else str(vals[c]) for c in COLUMNS))
    tmp = os.path.join(out, "build-list.tsv.partial")
    with open(tmp, "w") as f:
        f.write("\n".join(lines) + "\n")
    os.replace(tmp, os.path.join(out, "build-list.tsv"))
    keep = ("counts", "recover", "refused", "reps", "rows", "not_built", "recipe_version")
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
    ap.add_argument(
        "--recipe-version",
        default=None,
        help="the builder's recipe version the listed models will be built by (with --store)",
    )
    ap.add_argument(
        "--entry-version",
        type=int,
        choices=(1, 2),
        default=DR.ENTRY_VERSION,
        help="1 | 2 (default the recipe's, P10BC-R142): 2: the plan rows carry the K record's box (page 7e's B, P10BC-R96 Q1)",
    )
    a = ap.parse_args(argv)
    t_start, out = time.time(), {"rc": 1, "done": 0}
    try:
        out["rc"] = _main(a, out)
        return out["rc"]
    finally:  # the step's last line, for a harness: rc 0 only with the plan's files written whole
        stepend.print_end("plan3d", out["rc"], out["done"], out["done"], t_start)


def _main(a, out):
    """the command's work on the arguments A; OUT['done']: the models of its build list once written."""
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
    res = plan(pre, store, a.nproc, tie, role, a.recipe_version)
    t = MATCHING_TOLERANCE_R
    rule = dict(
        t_R=t,
        t_ball_R=t - t / PLANNING_MARGIN,
        tie="given" if tie else "canonical",
        ground="reference" if role else "merged",
    )
    if a.entry_version == 2:  # recorded for version 2 only (a version-1 plan byte-equal to the plans before it)
        rule["entry_version"] = 2
    usage = [
        resource.getrusage(w).ru_maxrss
        for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)
    ]
    pool = os.path.join(a.preflight, POOL_FILE)   # P10BC-R157 A: a pooled preflight's owners by set, beside the plan
    pool_sha = {POOL_FILE: P3._sha256(pool)} if os.path.isfile(pool) else {}
    run = dict(
        wall_s=round(time.time() - t0, 1),
        peak_rss_gb=[round(u / 1e6, 3) for u in usage],
        nproc=a.nproc,
        files_sha256=dict(pre["sha256"], **pool_sha),
    )
    rec = write(res, pre, a.out, rule, run, a.entry_version)
    if pool_sha:   # copied byte for byte (its sha256 in plan-run.json): the builders' samples step routes by it
        shutil.copyfile(pool, os.path.join(a.out, POOL_FILE))
    c = rec["counts"]
    new = c["representatives_new"]
    out["done"] = sum(new.values()) if isinstance(new, dict) else int(new)
    print(
        "PLAN3D OK %s new=%s seeds=%d not_built=%d wall=%.0fs"
        % (
            a.out,
            c["representatives_new"],
            c["seeds"],
            len(rec["not_built"]),
            run["wall_s"],
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
