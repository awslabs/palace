#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P6, lane P6b (commit b2): THE SYNTHETIC TEST LIBRARY of the library's unit cases
(test-identificationv2library.cpp), in the form of the shared schema page of record (v1/lanes/idv2-schema/SCHEMA.md, draft
7c3, sha256 9cfe931f84fce46c...). EVERY PUBLISHED BUILD IS WRITTEN BY THE SCHEMA LANE'S REFERENCE TOOL OF RECORD
tools/schema2.py (sha256 01ec95b5da2ea56c..., checked here; its functions called unchanged, never edited), FROM HAND-MADE
PROBLEMS ONLY: the 3D problems are keys/pairset.py's planted problems (plain3d), the sections hand-written SMPs; no number
of a chip. A PRODUCT library (Test false, one served build a key):
  3D builds, NOT-BUILT in the page's EMPTY FORM (X1: no box, no archive), each with its representative's problem in the
  inner form of identificationv2library.hpp: c80 (K 80), j160 (K 160 JUNCTION-GAP, a facing sheet), raised (stored K 160
  above its record's 80: K-RAISED, served);
  section builds, NOT-BUILT in the empty form: s80 (no facing sheet), s160 (a facing sheet, a wall step, kappa);
  TWO BUILDS OF ONE KEY (review 1, MAJOR-1): c80 and s80 published twice under one parent, b0001 (CONDUCTORS) then b0002
  (MESH-GATE): SCH-R22 serves b0002; b0001 is listed, NOT SERVED (expected.json: <tag>-b0001);
  PLANTED REFUSALS, each a published build re-written in place by this script (its entry.json edited, the index re-made by
  the tool's index writer so that its sha matches): kbelow (stored K 80 below its record's 160: K-RECORD), norecord (a
  null problem: K-RECORD), ulp (a profile stamp one float off: STAMP), k160none (K 160 with K_cause NONE: STAMP), cutdiffers
  (reading 1's cut differs from reading 0's: FIELD-TYPE, the inner form), nooc (a reading without oc: FIELD-TYPE), skbelow
  (a section's stored K below its smp's record: K-RECORD).
  expected.json   per build its word (READ or REFUSED <check>) and, read, its problem as keys/pairs.py holds it
                  (check_problem3d's dict; section_from_smp's dict), NaN and +inf written null.
  MANIFEST.tsv    the tool's sha256, python and numpy, then every file's bytes and sha256.
usage: make_store.py TOOL OUT     (TOOL: a byte copy of tools/schema2.py; OUT must not exist)"""
import copy
import hashlib
import importlib.util
import json
import math
import os
import platform
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "examples", "surface_response_library"))
from keys import pairs as PR  # noqa: E402
from keys import pairset as PS  # noqa: E402
from sections2d import smp as SMP  # noqa: E402

TOOL_SHA256 = "01ec95b5da2ea56c4e4275ccf33d0b44fca0b0a74fd188be146d1f1da8fdb52d"
UTC = "2026-12-04T00:00:00Z"   # every build's created_utc: the store is re-made byte for byte
METAL = "p3b-metal 1 (stand-in)"
EMPTY = {"box": {"lo": [], "hi": []}, "groups": [], "rep_conductors": [], "slots": 0, "owned_slots": 0,
         "state": "NOT-BUILT", "converted_from": None, "created_utc": UTC,
         "not_built": {"cause": "CONDUCTORS", "chain": ["cut:CONDUCTORS"], "end_words": {}, "node_h": 0.0}}
FRAME = {"O": [0.0, 0.0], "M": [[1.0, 0.0], [0.0, 1.0]], "mirror": False, "z0": 0.0}
# MAJOR-1 of review 1: one 3D key and one section key published twice (b0001 as above, then b0002 with another cause):
# the served build is b0002 (SCH-R22), b0001 is listed and NOT SERVED.
AGAIN = {tag: {"cause": "MESH-GATE", "chain": ["mesh:MESH-GATE"], "end_words": {}, "node_h": 0.0}
         for tag in ("c80", "s80")}
SHARED = ("lab", "cond", "maxdepth", "own", "dz", "cut")


def tool(path):
    """the reference tool of record, its sha256 checked."""
    with open(path, "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != TOOL_SHA256:
            raise SystemExit("REFUSED: %s is not the tool of record (sha256 %s...)" % (path, TOOL_SHA256[:16]))
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    spec = importlib.util.spec_from_file_location("schema2", path)
    S = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(S)
    return S


def null(x):
    """NaN and +inf written null (the inner form: JSON holds neither)."""
    return None if isinstance(x, float) and (math.isnan(x) or math.isinf(x)) else x


def inner(P):
    """the problem dict of keys/pairset.py as the inner form of entry.json's problem: per reading its arrays and the
    problem's shared fields; the frames (each reading's O, M) beside."""
    shared = {k: [null(v) for v in P[k]] if isinstance(P[k], list) else null(P[k]) for k in SHARED}
    readings = [dict(shared, a=[list(p) for p in r["a"]], b=[list(p) for p in r["b"]],
                     s=[[list(p) for p in poly] for poly in r["s"]], occ=list(r["occ"]),
                     dn=[null(d) for d in r["dn"]], oc=list(r["oc"])) for r in P["readings"]]
    frames = [{"O": list(r["O"]), "M": [r["M"][0:2], r["M"][2:4]]} for r in P["readings"]]
    return readings, frames


def mirrored(P):
    """P with a second reading: its mirror in y (the reading frame reflected, the pieces' ends swapped so that the
    metal stays on the left), as the product's C++ forms the readings of a symmetric corner."""
    Q = copy.deepcopy(P)
    r = copy.deepcopy(P["readings"][0])
    r["M"] = [1.0, 0.0, 0.0, -1.0]
    flip = lambda pts: [(x, -y + 0.0) for x, y in pts]          # noqa: E731  (+ 0.0: the canonical zero, C3)
    r["a"], r["b"] = flip(P["readings"][0]["b"]), flip(P["readings"][0]["a"])
    r["s"] = [flip(poly) for poly in P["readings"][0]["s"]]
    at = {p: k for k, p in enumerate(PR.PROBES)}
    for k, (x, y) in enumerate(PR.PROBES):                     # probe k reads what probe (x, -y) read
        for j in (0, 1):
            for f in ("occ", "dn", "oc"):
                r[f][2 * k + j] = P["readings"][0][f][2 * at[(x, -y)] + j]
    Q["readings"].append(r)
    return Q


PROFILE_SMP = {"angle_deg": 90.0, "oe": 0.05, "r_bot": 0.0, "r_top": 0.0, "t": 0.1}
LAYERS_SMP = {"MA": [0.002, 10.0], "MS": [0.002, 11.45], "SA": [0.002, 4.0]}
S80 = {"R": 1.9, "a": 5.7, "cell": [-0.5, 1.0], "eps_sub": 11.45, "facing": None,
       "groups": [{"id": 0, "kind": "GROUND"}], "layers": LAYERS_SMP,
       "own": [[-5.7, -1.0, "OWN", 0], [0.0, 5.7, "OWN", 0]], "profile": PROFILE_SMP, "reference": 0,
       "version": "smp-1"}
S160 = {"R": 1.9, "a": 5.7, "cell": [-0.5, 1.0], "eps_sub": 11.45,
        "facing": {"g": 4.8, "intervals": [[0.5, 2.5, "OTHER", 1]]},
        "groups": [{"id": 0, "kind": "GROUND"}, {"id": 1, "kind": "OTHER"}], "kappa": 0.01, "layers": LAYERS_SMP,
        "own": [[-5.7, -1.5, "OTHER", 1], [0.0, 3.0, "OWN", 0]], "profile": PROFILE_SMP, "reference": 0,
        "version": "smp-2", "walls": [["own", -3.0, -1, 0.5]]}


def product(S, idx, fam, kind, rank, K, Kc, record_K, record_Kc, owner, again=None):
    """a NOT-BUILT product build in the page's empty form (X1), its record the product's K, K_cause, K_grow. AGAIN (a
    not_built record): the key published once more under one parent (b0001, then b0002 with that cause; SCH-R22 serves
    the newest NOT-BUILT, b0002). Returns the names published, the newest last."""
    il = {t: {"Thickness": 0.002, "Permittivity": p} for t, p in zip(S.TYPES, (4.0, 11.45, 10.0))}
    rec = {"K": record_K, "K_cause": record_Kc, "K_grow": 1.9}
    proof = {"builder_source_sha256": "0" * 64, "trace_tool": "none (synthetic)", "trace_manifest": {}}
    recorded = S.recorded_of([])
    recorded["metal_definition"] = METAL
    if fam == "3D":
        readings, frames = inner(owner)
        extra = {"frame": FRAME, "problem": dict(rec, readings=readings, frames=frames)}
    else:
        extra = {"smp": dict(owner, **rec)}
    e = S.entry_json(fam, kind, "0" * 64, "p6b-test-1", S.PROFILE_OF_RECORD, il, 11.45, EMPTY["box"], [], [], K, Kc,
                     0, 0, recorded, proof, None, substrate_side=-1, **extra)
    e.update(copy.deepcopy(EMPTY), rank=rank)
    e["key"] = S.key_of(e) if fam == "3D" else SMP.sha(owner)
    e["name"] = "%s/%s/%s" % ("3d" if fam == "3D" else "sections", e["key"], e["name"].split("/", 2)[2])
    builds = [e] + ([dict(copy.deepcopy(e), not_built=again)] if again else [])
    names = []
    for b in builds:
        item = S.publish(STORE, idx, b, None, {"build.json": {"synthetic": "lane P6b make_store.py"}})
        idx["Entries3D" if fam == "3D" else "Sections"].append(item)
        names.append(item["name"])
    return names


def plant(S, idx, name, edit):
    """a published build re-written in place (a planted refusal), its index row's sha made again."""
    p = os.path.join(STORE, name, "entry.json")
    e = S.load_json(p)
    edit(e)
    with open(p, "w") as f:
        f.write(S.dumps(e))
    for row in idx["Entries3D"] + idx["Sections"]:
        if row["name"] == name:
            row["entry_json_sha256"] = S.sha256(p)


def problem3d(y, dz=math.nan):
    """keys/pairset.py's plain problem, its OWN piece moved to y (a distinct key each), with its mirror reading."""
    return mirrored(PS._moved_own(PS.plain3d(dz), y))


def smp(base, x):
    """a hand-written SMP, its first own interval ending at x (a distinct key each)."""
    m = copy.deepcopy(base)
    m["own"][0][1] = x
    return m


def expected3d(P, kind):
    """the problem as keys/pairs.py holds it (the product reads GROUND merged: no ground list), NaN and +inf null."""
    if PR.check_problem3d(P):
        raise SystemExit("REFUSED: a planted problem fails check_problem3d: %s" % PR.check_problem3d(P))
    out = {k: [null(v) for v in P[k]] if isinstance(P[k], list) else null(P[k]) for k in SHARED}
    out.update(kind=PR.KINDS.index(kind), profile=list(P["profile"]))
    out["readings"] = [{"O": list(r["O"]), "M": list(r["M"]), "a": [list(p) for p in r["a"]],
                        "b": [list(p) for p in r["b"]], "s": [[list(p) for p in q] for q in r["s"]],
                        "occ": list(r["occ"]), "dn": [null(d) for d in r["dn"]], "oc": list(r["oc"])}
                       for r in P["readings"]]
    return out


def expected2d(m):
    d = PR.section_from_smp(m)
    return {k: null(v) if not isinstance(v, list) else v for k, v in d.items()}


# THE BUILT LIBRARY (review 2, MINOR-7; ruling P6-R64): a second PRODUCT library, store-built/, whose archives are made
# here from HAND-MADE WALLS (faces of the box [-4, 4]^2 x [-2, 2] um; stand-in responses, not physics): key 'built' published
# twice (b0001 NOT-BUILT CONTENT in the empty form, b0002 BUILT: SCH-R22 serves the BUILT), 'noshared' BUILT with two wall
# components (group 0's SHEET contacts on face x-, group 1's alone on face x+: served in an electrostatic read, refused
# NO-SHARED-GROUP in a Maxwell one), 'swall' a WALL section with its basis archive. Every build K 160 (the one count).
K_ONE = 160
NOT_MADE = {"state": "NOT-MADE", "reason": "a synthetic build of lane P6b's make_store.py: no convergence run"}


def box_wall(faces, zstep):
    """the named faces ('x-', 'x+', 'y-', 'y+', 'z-', 'z+') of the box [-4, 4]^2 x [-2, 2] um, each a grid of 1-um cells
    (zstep um along z), two triangles a cell wound outward (N2); X (n, 3), T (m, 3)."""
    lo, hi, step = np.array([-4.0, -4.0, -2.0]), np.array([4.0, 4.0, 2.0]), np.array([1.0, 1.0, zstep])
    at, X, T = {}, [], []

    def vid(p):
        p = tuple(float(v) + 0.0 for v in p)
        if p not in at:
            at[p] = len(X)
            X.append(p)
        return at[p]

    for f in faces:
        a, side = "xyz".index(f[0]), f[1]
        b, c = [k for k in range(3) if k != a]
        out = np.zeros(3)
        out[a] = -1.0 if side == "-" else 1.0

        def point(i, j):
            p = np.zeros(3)
            p[a], p[b], p[c] = lo[a] if side == "-" else hi[a], lo[b] + i * step[b], lo[c] + j * step[c]
            return vid(p)

        for i in range(int((hi[b] - lo[b]) / step[b])):
            for j in range(int((hi[c] - lo[c]) / step[c])):
                q = [point(i, j), point(i + 1, j), point(i + 1, j + 1), point(i, j + 1)]
                for t in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
                    n = np.cross(np.subtract(X[t[1]], X[t[0]]), np.subtract(X[t[2]], X[t[0]]))
                    T.append(t if n @ out > 0 else (t[0], t[2], t[1]))
    return np.array(X), np.array(T, dtype=np.int32)


def modes(M, group, K):
    """K modes 0 on every contact, orthonormal under the P1 mass M: the first K free vertices' indicators by the inverse
    of their mass block's Cholesky factor (F2 ORTHONORMAL)."""
    free = np.flatnonzero(group < 0)[:K]
    Z = np.zeros((K, len(group)))
    Z[:, free] = np.linalg.inv(np.linalg.cholesky(M[np.ix_(free, free)]))
    return Z


def mass3d(X, T):
    """the wall's P1 mass (A / 12 (1 + delta_ij) a triangle; schema2.gram's form, formed here)."""
    M = np.zeros((len(X), len(X)))
    for t in T:
        A = 0.5 * np.linalg.norm(np.cross(X[t[1]] - X[t[0]], X[t[2]] - X[t[0]]))
        M[np.ix_(t, t)] += A / 12.0 * (np.ones((3, 3)) + np.eye(3))
    return M


def arrays3d(S, e, faces, zstep, contact):
    """F2's members of a BUILT 3D build: the wall, its SHEET contacts (contact(x) -> group, on the sheet z = 0), the lifts
    and modes, stand-in Q per slot and type (QC, QX and F4's C made by the tool's noconv), one owned segment."""
    X, T = box_wall(faces, zstep)
    group = np.array([contact(x) if x[2] == 0.0 else -1 for x in X], dtype=np.int32)
    G, rows = len(e["groups"]), len(e["groups"]) - 1 + e["K"]
    lifts = np.array([(group == k).astype(float) for k in range(1, G)]).reshape(G - 1, len(X))
    A = {"X": X, "T": T, "group": group, "sheet": (group >= 0).astype(np.uint8),
         "V": np.vstack([lifts, modes(mass3d(X, T), group, e["K"])]), "C": np.zeros((2, rows)),
         "seg_s0": np.array([[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]])}
    for i in range(e["slots"]):
        for k, t in enumerate(S.TYPES):
            A["Q_s%d_%s" % (i, t)] = (1.0 + 0.5 * i + 0.25 * k) * np.eye(rows)
    S.noconv(e, A)
    return A


def wall2d(e, contact_y):
    """F2's basis members of a WALL section: the closed boundary of [-6, 6] x [-2, 2] um counterclockwise (0.25-um
    segments: the normals outward), group 0 at its two points of y = contact_y on the sides, no lift, K modes
    orthonormal under the segments' P1 mass (l / 6 (1 + delta_ij))."""
    q = 0.25
    xs = [-6.0 + q * i for i in range(48)]
    ys = [-2.0 + q * i for i in range(16)]
    xy = [(x, -2.0) for x in xs] + [(6.0, y) for y in ys] + [(-x, 2.0) for x in xs] + [(-6.0, -y) for y in ys]
    xy = np.array(xy) + 0.0
    group = np.array([0 if p[1] == contact_y and abs(p[0]) == 6.0 else -1 for p in xy], dtype=np.int32)
    M = np.zeros((len(xy), len(xy)))
    for i in range(len(xy)):
        j = (i + 1) % len(xy)
        M[np.ix_([i, j], [i, j])] += np.linalg.norm(xy[j] - xy[i]) / 6.0 * (np.ones((2, 2)) + np.eye(2))
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))])
    return {"xy": xy, "s": s, "group": group, "L": np.zeros((0, len(xy))), "Z": modes(M, group, e["K"]),
            "w": np.ones(e["K"])}


def built_library(S, out, il):
    """store-built/ and expected-built.json (the words the store-based case asserts)."""
    global STORE
    STORE = os.path.join(out, "store-built")
    os.makedirs(STORE)
    idx = S.new_index(il, 11.45, S.PROFILE_OF_RECORD)
    idx["Test"] = False
    exp = {}
    for rank, (tag, groups, faces, zstep, contact) in enumerate([
            ("built", [("GROUND", [1])], ("x-", "x+", "y-", "y+", "z-", "z+"), 1.0, lambda x: 0),
            ("noshared", [("GROUND", [1]), ("OTHER", [2])], ("x-", "x+"), 0.25, lambda x: 0 if x[0] < 0 else 1)],
            start=1):
        P = problem3d(0.125 * rank)
        names = product(S, idx, "3D", "corner-single-vertex", rank, K_ONE, "OTHER-PLANE-METAL", K_ONE,
                        "OTHER-PLANE-METAL", P) if tag == "built" else []
        readings, frames = inner(P)
        e = S.load_json(os.path.join(STORE, names[0], "entry.json")) if names else None
        if e is None:
            e = S.entry_json("3D", "corner-single-vertex", "0" * 64, "p6b-test-1", S.PROFILE_OF_RECORD, il, 11.45,
                             EMPTY["box"], [], [], K_ONE, "OTHER-PLANE-METAL", 0, 0, S.recorded_of([]),
                             {"builder_source_sha256": "0" * 64, "trace_tool": "none (synthetic)", "trace_manifest": {}},
                             None, substrate_side=-1, frame=FRAME,
                             problem={"K": K_ONE, "K_cause": "OTHER-PLANE-METAL", "K_grow": 1.9, "readings": readings,
                                      "frames": frames})
            e["recorded"]["metal_definition"] = METAL
            e["key"] = S.key_of(e)
            e["name"] = "3d/%s/%s" % (e["key"], e["name"].split("/", 2)[2])
        e.update(state="BUILT", not_built=None, created_utc=UTC, rank=rank, box={"lo": [-4.0, -4.0, -2.0],
                 "hi": [4.0, 4.0, 2.0]}, groups=[{"group": g, "kind": k, "served": True, "sheets": [0]}
                                                 for g, (k, _) in enumerate(groups)],
                 rep_conductors=[c for _, c in groups], slots=2, owned_slots=1)
        e["name"] = names[0] if names else e["name"]
        A = arrays3d(S, e, faces, zstep, contact)
        item = S.publish(STORE, idx, e, A, {"build.json": {"synthetic": "lane P6b make_store.py"},
                                             "convergence.json": NOT_MADE})
        idx["Entries3D"].append(item)
        exp[tag] = {"name": item["name"], "superseded": names, "problem": expected3d(P, "corner-single-vertex")}
    m = smp(S80, -0.75)
    e = S.entry_json("SECTION", "section", "0" * 64, "p6b-test-1", S.PROFILE_OF_RECORD, il, 11.45,
                     {"lo": [-6.0, -2.0], "hi": [6.0, 2.0]}, [{"group": 0, "kind": "GROUND", "served": True,
                                                             "sheets": [0]}], [[1]], 80, "NONE", 1, 1,
                     dict(S.recorded_of([]), metal_definition=METAL),
                     {"builder_source_sha256": "0" * 64, "trace_tool": "none (synthetic)", "trace_manifest": {}},
                     None, substrate_side=-1, smp=dict(m, K=80, K_cause="NONE", K_grow=1.9))
    e.update(state="WALL", created_utc=UTC, rank=1, limit=dict(e["limit"], levels_um=[0.001]))
    e["key"] = SMP.sha(m)
    e["name"] = "sections/%s/%s" % (e["key"], e["name"].split("/", 2)[2])
    item = S.publish(STORE, idx, e, wall2d(e, 0.0), {"build.json": {"synthetic": "lane P6b make_store.py"}})
    idx["Sections"].append(item)
    exp["swall"] = {"name": item["name"], "section": expected2d(m)}
    S.write_index(STORE, idx)
    words = S.read_library(STORE, developer=False)[1]
    maxwell = S.read_library(STORE, developer=False, field="maxwell")[1]
    for v in exp.values():
        v.update(tool_word=words.get(v["name"]), tool_word_maxwell=maxwell.get(v["name"]))
    with open(os.path.join(out, "expected-built.json"), "w") as f:
        f.write(json.dumps(exp, sort_keys=True, indent=1, allow_nan=False) + "\n")
    return sorted(set(words.values()) | set(maxwell.values()))


def main(tool_path, out):
    global STORE
    if os.path.exists(out):
        raise SystemExit("REFUSED-EXISTS " + out)
    S = tool(tool_path)
    STORE = os.path.join(out, "store")
    os.makedirs(STORE)
    idx = S.new_index({t: {"Thickness": 0.002, "Permittivity": p} for t, p in zip(S.TYPES, (4.0, 11.45, 10.0))},
                      11.45, S.PROFILE_OF_RECORD)
    idx["Test"] = False
    exp, names, superseded = {}, {}, {}
    plan3d = [("c80", "corner-single-vertex", 80, "NONE", 80, "NONE", problem3d(0.0)),
              ("j160", "window-junction-gap", 160, "JUNCTION-GAP", 160, "JUNCTION-GAP", problem3d(0.25, 2.0)),
              ("raised", "corner-compound", 160, "OTHER-PLANE-METAL", 80, "NONE", problem3d(0.5)),
              ("kbelow", "corner-fillet", 160, "BOTH", 160, "BOTH", problem3d(0.75)),
              ("norecord", "window-plain", 80, "NONE", 80, "NONE", problem3d(1.0)),
              ("ulp", "window-plain", 80, "NONE", 80, "NONE", problem3d(1.25)),
              ("k160none", "window-facing-other", 80, "NONE", 80, "NONE", problem3d(1.5)),
              ("cutdiffers", "corner-single-vertex", 80, "NONE", 80, "NONE", problem3d(1.75)),
              ("nooc", "corner-single-vertex", 80, "NONE", 80, "NONE", problem3d(2.0))]
    for rank, (tag, kind, K, Kc, rK, rKc, P) in enumerate(plan3d, start=1):
        *superseded[tag], names[tag] = product(S, idx, "3D", kind, rank, K, Kc, rK, rKc, P, AGAIN.get(tag))
        exp[tag] = {"word": "READ", "problem": expected3d(P, kind), "raised": K > rK, "record": [rK, rKc, 1.9]}
    for rank, (tag, K, Kc, rK, rKc, m) in enumerate(
            [("s80", 80, "NONE", 80, "NONE", smp(S80, -1.0)), ("s160", 160, "JUNCTION-GAP", 160, "JUNCTION-GAP",
              smp(S160, -1.5)), ("skbelow", 160, "JUNCTION-GAP", 160, "JUNCTION-GAP", smp(S80, -1.25))], start=1):
        *superseded[tag], names[tag] = product(S, idx, "SECTION", "section", rank, K, Kc, rK, rKc, m, AGAIN.get(tag))
        exp[tag] = {"word": "READ", "section": expected2d(m), "raised": K > rK, "record": [rK, rKc, 1.9]}
    for tag, word, edit in [
            ("kbelow", "K-RECORD", lambda e: e.update(K=80, K_cause="NONE")),
            ("skbelow", "K-RECORD", lambda e: e.update(K=80, K_cause="NONE")),
            ("norecord", "K-RECORD", lambda e: e.update(problem=None)),
            ("ulp", "STAMP", lambda e: e["stamps"]["profile"].update(MetalThickness=float(np.nextafter(0.1, 1.0)))),
            ("k160none", "STAMP", lambda e: e.update(K=160)),
            ("cutdiffers", "FIELD-TYPE", lambda e: e["problem"]["readings"][1].update(cut=4.0)),
            ("nooc", "FIELD-TYPE", lambda e: e["problem"]["readings"][0].pop("oc"))]:
        plant(S, idx, names[tag], edit)
        exp[tag] = {"word": "REFUSED " + word}
    S.write_index(STORE, idx)
    words = S.read_library(STORE, developer=False)[1]
    for tag, name in names.items():
        exp[tag].update(name=name, tool_word=words.get(name))
    for tag, old in superseded.items():
        for name in old:
            exp[tag + "-" + name[-5:]] = {"word": "NOT SERVED", "name": name, "tool_word": words.get(name)}
    with open(os.path.join(out, "expected.json"), "w") as f:
        f.write(json.dumps(exp, sort_keys=True, indent=1, allow_nan=False) + "\n")
    built_words = built_library(S, out, {t: {"Thickness": 0.002, "Permittivity": p}
                                         for t, p in zip(S.TYPES, (4.0, 11.45, 10.0))})
    rows = []
    for d, _, files in sorted(os.walk(out)):
        for name in sorted(files):
            p = os.path.join(d, name)
            rows.append("%s\t%d\t%s" % (os.path.relpath(p, out), os.path.getsize(p), S.sha256(p)))
    head = ["# Identification v2, package P6, lane P6b (commit b2): the synthetic test library of",
            "# test/identificationv2/p6store/make_store.py, written by the schema lane's reference tool of record",
            "# tools/schema2.py, sha256 %s, python %s, numpy %s. file\tbytes\tsha256"
            % (TOOL_SHA256, platform.python_version(), np.__version__)]
    with open(os.path.join(out, "MANIFEST.tsv"), "w") as f:
        f.write("\n".join(head + rows) + "\n")
    print("%d files, %d bytes; the tool's words: %s; the built library's: %s" % (
        len(rows), sum(int(r.split("\t")[1]) for r in rows), sorted(set(words.values())), built_words))


if __name__ == "__main__":
    main(*sys.argv[1:3])
