# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE 3D PROBLEMS OF A PREFLIGHT AT BUILD TIME (package P6, the Python half of commit a3;
design note 4b, 3, 11.1-11.3; rulings P6-R8, R47, R48, R49).

read_preflight reads <Output>/identification-v2-preflight/ in the one form the product's
preflight writer follows: preflight.json; problems3d.npz = every array of pairs.pack3d as
it stands (the readings as the product made them, lengths in R in each reading's frame;
r_O in um and r_M in the device frame) plus the arrays of EXTRA3D (the owner, the family,
the weight, the sheet, THE K RECORD, the device side); owners.npz, read for its tier and
its digest. This module NAMES (the key digest, the tie key) and WRITES (a representative's
problem file, the schema page's A; its plan row's problem record, B); it never decides:
the distance is pairs.within3d, and the K record is an input whose source preflight.json
names (P6-R49). Python only; Palace does not read it.
"""

import hashlib
import json
import math
import os
import re

import numpy as np

from devcut import entrycheck
from devcut import recipe as DR

from . import pairs as PR

PREFLIGHT_VERSION, PROBLEM_VERSION = 1, 2
PROFILE_NAMES = (
    "MetalThickness",
    "OveretchDepth",
    "SidewallAngle",
    "TopRoundingRadius",
    "BottomRoundingRadius",
)
FAMILIES = ("corner", "window")  # p_family; the owner list's tiers 2 and 3
FAMILY_TIER = (2, 3)
K_CAUSES = ("NONE", "JUNCTION-GAP", "OTHER-PLANE-METAL", "BOTH", "UNDECIDED")  # p_K_cause
# preflight.json k_source (P6-R49, R50): the product's evaluator; the sentence on the reach (a
# lower bound); one count for every model; the builder's chain on each member's box.
K_SOURCES = ("PRODUCT", "K-ON-REACH", "ONE-COUNT", "BUILDER-BOX")
PORT_KIND = PR.KINDS.index("window-port")  # no problem file has it (decision 2493)
EPS_M = entrycheck.EPS_M  # a frame's canonical zero and unit (page C3, H4)
TIE_QUANTUM_UM = 1e-6  # 6.4: the tie key's lengths in pm
RULE_VERSION = "10a-19i"  # the class statement of the problems (= devcut.entry.RULE_VERSION)
SHA256_FORM = re.compile(r"[0-9a-f]{64}\Z")
ONE_COUNT_K = 160  # ONE-COUNT: every record K 160, K_cause UNDECIDED (ME-R41, P6-R54)
UNDECIDED = K_CAUSES.index("UNDECIDED")
META = {
    "preflight_version": int,
    "mesh_sha256": str,
    "config_sha256": str,
    "R_um": float,
    "t_R": float,
    "rule_version": str,
    "k_source": str,
    "profile": dict,
    "sheets": list,
    "counts": dict,
}
# pairs.pack3d's arrays, as they stand: (dtype, offsets of) for the reader's checks.
PACK3D = {
    "p_kind": np.uint8,
    "p_profile": np.float64,
    "p_dz": np.float64,
    "p_cut": np.float64,
    "p_piece_off": np.int64,
    "p_own_off": np.int64,
    "p_own": np.int32,
    "p_ground_off": np.int64,
    "p_ground": np.int32,
    "p_read_off": np.int64,
    "k_lab": np.uint8,
    "k_cond": np.int32,
    "k_maxdepth": np.float64,
    "r_O": np.float64,
    "r_M": np.float64,
    "r_piece_off": np.int64,
    "r_ab": np.float64,
    "r_poly_off": np.int64,
    "s_node_off": np.int64,
    "s_nodes": np.float64,
    "r_occ": np.int8,
    "r_dn": np.float64,
    "r_oc": np.int32,
}
# The preflight's own arrays: (dtype, row shape, rows: 'n' problems, 'm' pieces, or the
# CSR whose values they are).
EXTRA3D = {
    "p_owner": (np.int64, (), "n"),
    "p_family": (np.uint8, (), "n"),
    "p_weight": (np.int64, (), "n"),
    "p_sheet": (np.int8, (), "n"),
    "p_z0": (np.float64, (), "n"),
    "p_zf": (np.float64, (), "n"),
    "p_K": (np.uint8, (), "n"),
    "p_K_cause": (np.uint8, (), "n"),
    "p_box_M": (np.float64, (4,), "n"),
    "p_box_O": (np.float64, (2,), "n"),
    "p_box": (np.float64, (4,), "n"),
    "p_box_w": (np.float64, (), "n"),
    "d_ab": (np.float64, (4,), "m"),
    "d_S_off": (np.int64, (), "n+1"),
    "d_S_node_off": (np.int64, (), "d_S_off"),
    "d_S_nodes": (np.float64, (2,), "d_S_node_off"),
    "o_off": (np.int64, (), "n+1"),
    "o_node_off": (np.int64, (), "o_off"),
    "o_nodes": (np.float64, (2,), "o_node_off"),
    "c_off": (np.int64, (), "n+1"),
    "c_rows": (np.float64, (11,), "c_off"),
}
# THE OWNED ROW (c_rows, 11 numbers: Group, Conductor, Slot, Role, Radius, X0, Y0, Z0, X1, Y1,
# Z1; um, the device frame) and ITS ROLE CODE (rulings P6-R121, P10BC-R166): the ownership files
# and their readers name the role by a WORD, this float form by a number: 1 = Signature,
# 0 = Boundary. The product states Signature rows of group 1, conductor 1, slot 0 only (a
# corner's run; a window none); read_preflight refuses any other (ROWS); the problem file keeps
# the first four as ints.
OWNED_ROLE_CODES = {1: "Signature", 0: "Boundary"}
OWNED_ROW_GROUP, OWNED_ROW_SLOT, OWNED_ROW_ROLE = 1, 0, 1  # the one form (Role 1 = Signature)
PACK3D_CSR = (
    ("p_piece_off", "k_lab"),
    ("p_own_off", "p_own"),
    ("p_ground_off", "p_ground"),
    ("p_read_off", "r_O"),
    ("r_piece_off", "r_ab"),
    ("s_node_off", "s_nodes"),
)
# The preflight's CSR: (offsets, values, the values are offsets themselves).
EXTRA_CSR = (
    ("d_S_off", "d_S_node_off", True),
    ("d_S_node_off", "d_S_nodes", False),
    ("o_off", "o_node_off", True),
    ("o_node_off", "o_nodes", False),
    ("c_off", "c_rows", False),
)


class PreflightRefused(Exception):
    """The preflight cannot be read as its form says: CODE and what (never a default)."""

    def __init__(self, code, detail):
        super().__init__("%s: %s" % (code, detail))
        self.code = code


def _offsets(off, rows, name):
    """A CSR's offsets: start 0, non-decreasing, end at the values' rows."""
    if len(off) == 0 or off[0] != 0 or np.any(np.diff(off) < 0) or off[-1] != rows:
        raise PreflightRefused("CSR", "%s against %d rows" % (name, rows))


def read_meta(path):
    """preflight.json, strict (the page's C4 rule: missing, extra, a wrong type refused)."""
    with open(path, "rb") as f:
        raw = f.read()
    m = json.loads(raw)
    if not isinstance(m, dict) or m.get("preflight_version") != PREFLIGHT_VERSION:
        raise PreflightRefused("VERSION", "preflight.json")
    if sorted(m) != sorted(META) or any(type(m[k]) is not t for k, t in META.items()):
        raise PreflightRefused("FIELD", "preflight.json %s" % sorted(set(m) ^ set(META)))
    if sorted(m["profile"]) != sorted(PROFILE_NAMES) or m["k_source"] not in K_SOURCES:
        raise PreflightRefused("FIELD", "preflight.json profile or k_source")
    for s in m["sheets"]:
        if sorted(s) != ["substrate_side", "z"] or s["substrate_side"] not in (-1, 0, 1):
            raise PreflightRefused("FIELD", "preflight.json sheet %r" % (s,))
    if not (m["R_um"] > 0.0 and m["t_R"] > 0.0):
        raise PreflightRefused("FIELD", "preflight.json R_um or t_R")
    if m["rule_version"] != RULE_VERSION:
        raise PreflightRefused("RULE-VERSION", "preflight.json %r" % m["rule_version"])
    if not all(SHA256_FORM.match(m[k]) for k in ("mesh_sha256", "config_sha256")):
        raise PreflightRefused("FIELD", "preflight.json mesh_sha256 or config_sha256")
    c = m["counts"]
    if sorted(c) != ["corners", "windows"] or any(type(v) is not int for v in c.values()):
        raise PreflightRefused("COUNTS", "preflight.json counts %r" % (c,))
    return m, hashlib.sha256(raw).hexdigest()


def _arrays(path):
    """problems3d.npz: exactly PACK3D's and EXTRA3D's arrays, each of its dtype."""
    with np.load(path, allow_pickle=False) as f:
        z = {k: f[k] for k in f.files}
    want = dict(PACK3D, **{k: v[0] for k, v in EXTRA3D.items()})
    if sorted(z) != sorted(want):
        raise PreflightRefused("ARRAYS", "problems3d.npz %s" % sorted(set(z) ^ set(want)))
    for k, t in want.items():
        if z[k].dtype != np.dtype(t):
            raise PreflightRefused(
                "DTYPE", "%s is %s, not %s" % (k, z[k].dtype, np.dtype(t))
            )
    n, m = len(z["p_kind"]), len(z["k_lab"])
    for off, vals in PACK3D_CSR:
        _offsets(z[off], len(z[vals]), off)
    _offsets(z["r_poly_off"], len(z["s_node_off"]) - 1, "r_poly_off")
    for k, (t, shape, rows) in EXTRA3D.items():
        fixed = {"n": n, "m": m, "n+1": n + 1}.get(rows)
        if (
            z[k].shape[1:] != shape
            or z[k].ndim != 1 + len(shape)
            or fixed not in (None, len(z[k]))
        ):
            raise PreflightRefused("SHAPE", "%s %s" % (k, z[k].shape))
    for off, vals, nested in EXTRA_CSR:
        _offsets(z[off], len(z[vals]) - (1 if nested else 0), off)
    return z


def _orthonormal(M):
    """A 2 x 2 frame (row major) orthonormal to 1e-12 (page H4)."""
    m = np.array(M, float).reshape(2, 2)
    return bool(np.all(np.isfinite(m)) and np.abs(m @ m.T - np.eye(2)).max() <= 1e-12)


def _polylines(off, node_off, nodes, p):
    rows = range(int(off[p]), int(off[p + 1]))
    return [
        [(float(x), float(y)) for x, y in nodes[node_off[j] : node_off[j + 1]]]
        for j in rows
    ]


def _sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def _form(P, z, p, meta, o, fam, sheet):
    """The form of row p a plan and its files rely on (review MINOR-2), refused at the read
    by name: KIND (a code beyond pairs.KINDS, or window-port: decision 2493), FAMILY (p_family
    not its kind's), SHEET-SIDE (its sheet's substrate side undecided), SHEETS (z0 finite; zf
    NaN exactly on one sheet, dz NaN), FRAME (a reading's r_O finite, r_M orthonormal),
    ROWS (c_rows finite), OWNED (an owned stretch: a polyline of two finite nodes or more).
    """
    k = int(P["kind"])
    if k >= len(PR.KINDS) or k == PORT_KIND:
        raise PreflightRefused("KIND", "owner %d: kind %d" % (o, k))
    if PR.KINDS[k].split("-")[0] != FAMILIES[fam]:
        raise PreflightRefused("FAMILY", "owner %d: %s, family %d" % (o, PR.KINDS[k], fam))
    if meta["sheets"][sheet]["substrate_side"] == 0:
        raise PreflightRefused("SHEET-SIDE", "owner %d: its sheet's side undecided" % o)
    z0, zf = float(z["p_z0"][p]), float(z["p_zf"][p])
    if not math.isfinite(z0) or not (math.isfinite(zf) or math.isnan(zf)):
        raise PreflightRefused("SHEETS", "owner %d: z0 %r, zf %r" % (o, z0, zf))
    if math.isnan(zf) != math.isnan(P["dz"]):
        raise PreflightRefused("SHEETS", "owner %d: zf %r with dz %r" % (o, zf, P["dz"]))
    for r in P["readings"]:
        if not (all(math.isfinite(v) for v in r["O"]) and _orthonormal(r["M"])):
            raise PreflightRefused("FRAME", "owner %d: a reading's frame" % o)
    if not np.all(np.isfinite(z["c_rows"][z["c_off"][p] : z["c_off"][p + 1]])):
        raise PreflightRefused("ROWS", "owner %d: c_rows not finite" % o)
    for r in z["c_rows"][z["c_off"][p] : z["c_off"][p + 1]]:  # P10BC-R166: an owned row's form
        g, c, s, role = (float(v) for v in r[:4])
        form = (OWNED_ROW_GROUP, OWNED_ROW_SLOT, OWNED_ROW_ROLE)
        if (g, s, role) != form or c < 1 or c != int(c):
            raise PreflightRefused(
                "ROWS",
                "owner %d: owned row %s is not Group %d, Conductor >= 1, Slot %d, Role %d (%s)"
                % ((o, [float(v) for v in r]) + form + (OWNED_ROLE_CODES[OWNED_ROW_ROLE],)),
            )
    owned = _polylines(z["o_off"], z["o_node_off"], z["o_nodes"], p)
    if not owned or any(len(s) < 2 or not np.all(np.isfinite(s)) for s in owned):
        raise PreflightRefused("OWNED", "owner %d: no owned stretch" % o)


def _extend(P, z, p, meta, tier):
    """pairs.py's dict P of row p gains the preflight's fields (refused by name where the
    form does not hold)."""
    o, fam = int(z["p_owner"][p]), int(z["p_family"][p])
    K, cause, sheet = int(z["p_K"][p]), int(z["p_K_cause"][p]), int(z["p_sheet"][p])
    if fam >= len(FAMILIES) or tier[o] != FAMILY_TIER[fam]:
        raise PreflightRefused("OWNER", "owner %d: family %d, tier %d" % (o, fam, tier[o]))
    if K not in (80, 160) or cause >= len(K_CAUSES) or (K == 160) != (cause != 0):
        raise PreflightRefused("K-RECORD", "owner %d: K %d, cause %d" % (o, K, cause))
    b, Mb, w = (
        [float(x) for x in z["p_box"][p]],
        [float(x) for x in z["p_box_M"][p]],
        float(z["p_box_w"][p]),
    )
    Ob = [float(x) for x in z["p_box_O"][p]]
    finite = all(math.isfinite(x) for x in b + Ob + [w])
    if not (finite and _orthonormal(Mb) and b[0] <= b[1] and b[2] <= b[3] and w >= 0.0):
        raise PreflightRefused(
            "K-RECORD", "owner %d: the box %r, frame %r, w %r" % (o, b, Mb, w)
        )
    if list(P["profile"]) != [meta["profile"][k] for k in PROFILE_NAMES]:
        raise PreflightRefused("PROFILE", "owner %d" % o)
    if z["p_weight"][p] <= 0 or not 0 <= sheet < len(meta["sheets"]):
        raise PreflightRefused(
            "FIELD", "owner %d: weight %d, sheet %d" % (o, z["p_weight"][p], sheet)
        )
    _form(P, z, p, meta, o, fam, sheet)
    ab = z["d_ab"][z["p_piece_off"][p] : z["p_piece_off"][p + 1]]
    P.update(
        owner=o,
        family=FAMILIES[fam],
        weight=int(z["p_weight"][p]),
        sheet=sheet,
        z0=float(z["p_z0"][p]),
        zf=float(z["p_zf"][p]),
        K=K,
        K_cause=K_CAUSES[cause],
        box=dict(M=Mb, O=Ob, x0=b[0], x1=b[1], y0=b[2], y1=b[3], w=w),
        A=[(float(r[0]), float(r[1])) for r in ab],
        B=[(float(r[2]), float(r[3])) for r in ab],
        S=_polylines(z["d_S_off"], z["d_S_node_off"], z["d_S_nodes"], p),
        owned=_polylines(z["o_off"], z["o_node_off"], z["o_nodes"], p),
        rows=[
            [float(v) for v in r] for r in z["c_rows"][z["c_off"][p] : z["c_off"][p + 1]]
        ],
    )
    return P


def read_preflight(d):
    """The preflight of directory d: {meta, problems, refused, n_owners, sha256}. Each
    problem is pairs.py's dict (pairs.unpack3d, bit for bit) with owner, family, weight,
    sheet, z0, zf (um; NaN: one sheet), K, K_cause, box {M, O, x0, x1, y0, y1, w} (the K
    record, um), A, B, S, owned (um, the device frame) and rows (the page's owned rows), in
    the owners' canonical order whatever the rows' order on file. A problem the distance's
    own checks refuse (pairs.check_problem3d) is not planned: listed in 'refused' as (owner,
    cause)."""
    meta, msha = read_meta(os.path.join(d, "preflight.json"))
    z = _arrays(os.path.join(d, "problems3d.npz"))
    with np.load(os.path.join(d, "owners.npz"), allow_pickle=False) as f:
        tier = f["tier"].astype(np.int64)
    own = z["p_owner"]
    if len(set(own.tolist())) != len(own) or np.any(own < 0) or np.any(own >= len(tier)):
        raise PreflightRefused("OWNER", "p_owner: not distinct rows of owners.npz")
    one, undecided = meta["k_source"] == "ONE-COUNT", z["p_K_cause"] == UNDECIDED
    if np.any(undecided != one) or (one and np.any(z["p_K"] != ONE_COUNT_K)):
        raise PreflightRefused("K-SOURCE", "%s: the K records" % meta["k_source"])
    fam = z["p_family"].tolist()
    problems, refused = [], []
    for p, P in enumerate(PR.unpack3d(z)):
        P = _extend(P, z, p, meta, tier)
        why = PR.check_problem3d(P)
        if why:
            refused.append((P["owner"], why))
        else:
            problems.append(P)
    if meta["counts"] != dict(corners=fam.count(0), windows=fam.count(1)):
        raise PreflightRefused("COUNTS", "preflight.json counts against p_family")
    problems.sort(key=lambda P: P["owner"])
    shas = {k: _sha256(os.path.join(d, k)) for k in ("problems3d.npz", "owners.npz")}
    return dict(
        meta=meta,
        problems=problems,
        refused=sorted(refused),
        n_owners=len(tier),
        sha256=dict(shas, **{"preflight.json": msha}),
    )


# ---- NAMES (they name, never decide) ----


def _num(x):
    """A stored float: the canonical zero (page C3); NaN and inf as null (no JSON value)."""
    x = float(x)
    return x + 0.0 if math.isfinite(x) else None


def readings_record(P):
    """problem.readings in P6b's inner form (its CONTRACT 2.5), GROUND merged (page B): per
    reading its arrays in R in its reading frame (a, b, s, occ, dn, oc) and the problem's
    shared arrays (lab, cond, maxdepth, own, dz, cut), equal in every reading."""
    pt = lambda q: [_num(q[0]), _num(q[1])]  # noqa: E731
    shared = dict(
        lab=[PR.role_label(int(x), PR.MERGED) for x in P["lab"]],
        cond=[int(x) for x in P["cond"]],
        maxdepth=[_num(x) for x in P["maxdepth"]],
        own=[int(x) for x in P["own"]],
        dz=_num(P["dz"]),
        cut=_num(P["cut"]),
    )
    out = []
    for r in P["readings"]:
        out.append(
            dict(
                shared,
                a=[pt(q) for q in r["a"]],
                b=[pt(q) for q in r["b"]],
                s=[[pt(q) for q in poly] for poly in r["s"]],
                occ=[PR.role_occupancy(int(x), PR.MERGED) for x in r["occ"]],
                dn=[_num(x) for x in r["dn"]],
                oc=[int(x) for x in r["oc"]],
            )
        )
    return out


def key_digest(P):
    """THE KEY DIGEST (the page's I1, SCH-R31: its one definition, devcut.entrycheck's): the
    sha256 of the canonical JSON of problem.readings."""
    return entrycheck.canon_digest(readings_record(P))


def tie_key(P, R_um):
    """THE TIE KEY OF THE COVER (6.4): the sha256 of a canonical JSON of the geometry with
    every length in pm (R_um um per R), free of the order of the pieces and polylines and of
    the conductors' numbers (named by their first piece in the sorted order, then by the
    probes): two problems that differ beyond 1 pm or by a partition differ."""
    q = lambda x: (
        None if not math.isfinite(x) else int(round(x * R_um / TIE_QUANTUM_UM))
    )  # noqa: E731
    lab = [PR.role_label(int(x), PR.MERGED) for x in P["lab"]]
    r0 = P["readings"][0]
    order = sorted(
        range(len(lab)),
        key=lambda k: (
            lab[k],
            q(r0["a"][k][0]),
            q(r0["a"][k][1]),
            q(r0["b"][k][0]),
            q(r0["b"][k][1]),
        ),
    )
    name = {}
    for c in (
        [P["cond"][k] for k in order] + list(r0["oc"]) + list(P["own"]) + list(P["ground"])
    ):
        if c >= 0:
            name.setdefault(int(c), len(name))
    nm = lambda c: name[int(c)] if c >= 0 else int(c)  # noqa: E731
    reads = []
    for r in P["readings"]:
        pieces = sorted(
            [lab[k], nm(P["cond"][k]), q(P["maxdepth"][k])]
            + [q(v) for v in list(r["a"][k]) + list(r["b"][k])]
            for k in range(len(lab))
        )
        polys = sorted([[q(v) for v in pt] for pt in poly] for poly in r["s"])
        occ = [PR.role_occupancy(int(x), PR.MERGED) for x in r["occ"]]
        reads.append(
            [pieces, polys, occ, [q(x) for x in r["dn"]], [nm(c) for c in r["oc"]]]
        )
    head = [int(P["kind"]), [float(x) for x in P["profile"]], q(P["dz"]), q(P["cut"])]
    own = sorted(nm(c) for c in P["own"])
    ground = sorted(nm(c) for c in P["ground"])
    return entrycheck.canon_digest([head, own, ground, reads])


# ---- WHAT THE BUILDER READS (the page's A and B) ----


def _canon(m):
    """A frame's entry in the page's canonical form (C3, H4): 0 and +-1 within EPS_M."""
    if abs(m) <= EPS_M:
        return 0.0
    if abs(abs(m) - 1.0) <= EPS_M:
        return math.copysign(1.0, m)
    return m + 0.0


def frames_record(P):
    """Every reading's frame in THE K RECORD'S FRAME (FrameF1's M and O: a build-frame
    point y lies at y M + O in the device): O' = (O - O_F) M_F^T, M' = M M_F^T, each a sum
    of two products in index order, in the page's canonical form."""
    F, OF = P["box"]["M"], P["box"]["O"]
    out = []
    for r in P["readings"]:
        O, M = r["O"], r["M"]
        d0, d1 = O[0] - OF[0], O[1] - OF[1]
        o = [d0 * F[0] + d1 * F[1], d0 * F[2] + d1 * F[3]]
        m = [
            [M[0] * F[0] + M[1] * F[1], M[0] * F[2] + M[1] * F[3]],
            [M[2] * F[0] + M[3] * F[1], M[2] * F[2] + M[3] * F[3]],
        ]
        out.append(
            dict(O=[o[0] + 0.0, o[1] + 0.0], M=[[_canon(v) for v in row] for row in m])
        )
    return out


def problem_record(P, entry_version=None):
    """entry.json's 'problem' as the plan row hands it (the page's B; P6-R8: the plan's
    exact bytes): {readings, frames, K, K_cause, K_grow}; ENTRY_VERSION 2 (page 7e's B,
    P10BC-R96 Q1): also the K record's box as the product's frame function gives it,
    frame_M (rows e1, e2), frame_O (um, plan) and K_box [x0, x1, y0, y1] (um, that frame).
    None: devcut.recipe.ENTRY_VERSION (the one default, P10BC-R142)."""
    entry_version = DR.ENTRY_VERSION if entry_version is None else entry_version
    out = dict(
        readings=readings_record(P),
        frames=frames_record(P),
        K=int(P["K"]),
        K_cause=P["K_cause"],
        K_grow=float(P["box"]["w"]),
    )
    if entry_version == 2:
        b = P["box"]
        M = [float(v) + 0.0 for v in b["M"]]
        out.update(
            frame_M=[M[0:2], M[2:4]],
            frame_O=[float(v) + 0.0 for v in b["O"]],
            K_box=[float(b[k]) + 0.0 for k in ("x0", "x1", "y0", "y1")],
        )
    elif entry_version != 1:
        raise ValueError("entry_version %r: 1 or 2 (the page's F6)" % (entry_version,))
    return out


def page_kind(P):
    """The page's kind of a problem (A's six; the port kind refused: decision 2493)."""
    if P["kind"] == PORT_KIND:
        raise PreflightRefused(
            "KIND", "owner %d: window-port has no problem file" % P["owner"]
        )
    return PR.KINDS[P["kind"]]


def problem_file(P, meta, members, key=None):
    """THE PROBLEM FILE of a representative P (the page's A, version 2; device frame, um):
    members = [(member name, polyline)] (each member's owned stretch mapped into P's device
    frame by its reading). Refused by name where the page's A cannot hold it (the port kind;
    a sheet whose substrate side is undecided, P6-R35)."""
    side = meta["sheets"][P["sheet"]]["substrate_side"]
    if side == 0:
        raise PreflightRefused(
            "SHEET-SIDE", "owner %d: the sheet's substrate side is undecided" % P["owner"]
        )
    pt = lambda q: [_num(q[0]), _num(q[1])]  # noqa: E731
    r0, R = P["readings"][0], float(meta["R_um"])
    out = dict(
        problem_version=PROBLEM_VERSION,
        kind=page_kind(P),
        key_digest=key or key_digest(P),
        t_R=float(meta["t_R"]),
        R=R,
        O=pt(r0["O"]),
        chord=[[_num(r0["M"][0]), _num(r0["M"][1])], [_num(r0["M"][2]), _num(r0["M"][3])]],
        S=[[pt(q) for q in poly] for poly in P["S"]],
        z0=_num(P["z0"]),
        zf=_num(P["zf"]),
        dz_R=_num(P["dz"]),
        A=[pt(q) for q in P["A"]],
        B=[pt(q) for q in P["B"]],
        lab=[PR.role_label(int(x), PR.MERGED) for x in P["lab"]],
        cond=[int(x) for x in P["cond"]],
        own=sorted(int(x) for x in P["own"]),
        ground=[],
        profile={k: float(meta["profile"][k]) for k in PROFILE_NAMES},
        owned=[[int(v) for v in r[:4]] + [_num(v) for v in r[4:]] for r in P["rows"]],
        members=[dict(member=str(m), stretch=[pt(q) for q in s]) for m, s in members],
        substrate_side=int(side),
        K=int(P["K"]),
        K_cause=P["K_cause"],
        K_grow=float(P["box"]["w"]),
        device=dict(mesh_sha256=meta["mesh_sha256"], config_sha256=meta["config_sha256"]),
    )
    return out


def write_json(path, obj, indent=1):
    """The page's C2 (sorted keys, no NaN) and C5 (written to <path>.partial, renamed)."""
    tmp = path + ".partial"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(json.dumps(obj, sort_keys=True, indent=indent, allow_nan=False))
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


# ---- THE SEEDS: A STORE'S BUILT REPRESENTATIVES (the page's I3; P6-R4) ----

SHARED = ("lab", "cond", "maxdepth", "own", "dz", "cut")  # equal in every reading (P6b 2.5)
RECIPE_NAME = re.compile(r"[a-z0-9.-]+\Z")  # the page's I1: a recipe version's alphabet


def recipe_of(e):
    """THE RECIPE VERSION of a listed 3D build (P6-R63 (1)): its name's third part (the
    page's I1: 3d/<key digest>/<recipe version>/<profile stamp>/<limit form>/b<NNNN>); a
    name that carries none, or another key, is refused by name (RECIPE-VERSION)."""
    parts = e["name"].split("/")
    if len(parts) != 6 or parts[:2] != ["3d", e["key"]] or not RECIPE_NAME.match(parts[2]):
        raise PreflightRefused(
            "RECIPE-VERSION", "%s: no recipe version of its key (I1)" % e["name"]
        )
    return parts[2]


def problem_from_record(rec, kind, profile):
    """A stored representative's problem record (B's 'problem') as pairs.py's dict: the
    inverse of problem_record (null read back as the field's one non-finite value: dz NaN,
    dn inf); its readings' frames are the build frame's (H2); K the record's; no box (an
    entry holds none yet: its reading is the first matched, counted READING-NO-BOX, P6-R47).
    """
    R = rec["readings"]
    if not R or any(r[k] != R[0][k] for r in R for k in SHARED):
        raise PreflightRefused(
            "STORE", "problem.readings: the shared arrays differ between readings"
        )
    s0, pt = R[0], lambda q: (float(q[0]), float(q[1]))  # noqa: E731
    reads = []
    for r, fr in zip(R, rec["frames"]):
        reads.append(
            dict(
                O=[float(v) for v in fr["O"]],
                M=[float(v) for row in fr["M"] for v in row],
                a=[pt(q) for q in r["a"]],
                b=[pt(q) for q in r["b"]],
                s=[[pt(q) for q in poly] for poly in r["s"]],
                occ=[int(x) for x in r["occ"]],
                dn=[math.inf if x is None else float(x) for x in r["dn"]],
                oc=[int(x) for x in r["oc"]],
            )
        )
    return dict(
        kind=PR.KINDS.index(kind),
        profile=[float(x) for x in profile],
        dz=math.nan if s0["dz"] is None else float(s0["dz"]),
        cut=float(s0["cut"]),
        lab=[int(x) for x in s0["lab"]],
        cond=[int(x) for x in s0["cond"]],
        maxdepth=[float(x) for x in s0["maxdepth"]],
        own=[int(x) for x in s0["own"]],
        ground=[],
        readings=reads,
        K=int(rec["K"]),
        K_cause=rec["K_cause"],
        box=None,
    )


def _entry(root, e):
    """A listed build's entry.json against its index row: its sha256, its problem record
    (devcut.entrycheck.problem_record), its readings' digest = its key; a NOT-BUILT one's
    not_built cause one of the page's X2 causes. Returns the entry."""
    path = os.path.join(root, e["name"], "entry.json")
    if _sha256(path) != e["entry_json_sha256"]:
        raise PreflightRefused(
            "STORE", "%s: entry.json against its index sha256" % e["name"]
        )
    with open(path) as f:
        ent = json.load(f)
    try:  # a version-2 entry's problem holds the K record's box and the one count (entrycheck.nested7's rule)
        v2 = isinstance(ent, dict) and ent.get("entry_version") == 2
        entrycheck.problem_record(ent.get("problem"), box=v2, one_count=v2)
    except (entrycheck.EntryRefused, AttributeError, TypeError) as x:
        raise PreflightRefused("STORE", "%s: %s" % (e["name"], x))
    if entrycheck.canon_digest(ent["problem"]["readings"]) != e["key"]:
        raise PreflightRefused(
            "STORE", "%s: its readings' digest is not its key" % e["name"]
        )
    nb = ent.get("not_built")
    if e["state"] == "NOT-BUILT" and not (
        isinstance(nb, dict) and nb.get("cause") in entrycheck.CAUSES
    ):
        raise PreflightRefused("STORE", "%s: NOT-BUILT with no cause" % e["name"])
    return ent


def read_store(index_path):
    """The seeds of a plan from a store's index <store>/process-library.json (page I3):
    every SERVED build of Entries3D, each entry.json checked against its row (_entry) and
    its recipe version read from its name (recipe_of); a BUILT one is a seed in rank; a
    NOT-BUILT one is no seed (P6-R4) and is listed with its cause, for the plan's rule on a
    key met again (P6-R63 (1)); another state of a 3D build is refused (STORE); an index
    whose RuleVersion is not RULE_VERSION (or has none) is refused (RULE-VERSION) before any
    seed is read (RV-R4). Returns
    {seeds [{rank, key, name, recipe, K, P}], other [{rank, key, name, recipe, K, state,
    cause}], t_R}."""
    with open(index_path) as f:
        idx = json.load(f)
    if idx.get("RuleVersion") != RULE_VERSION:  # RV-R4: an old rule's builds are no seeds
        raise PreflightRefused(
            "RULE-VERSION", "%s: RuleVersion %r is not the builders' %r"
            % (index_path, idx.get("RuleVersion"), RULE_VERSION)
        )
    root, prof = os.path.dirname(index_path), [
        float(idx["Fabrication"][k]) for k in PROFILE_NAMES
    ]
    seeds, other = [], []
    for e in idx["Entries3D"]:
        if not e["served"]:
            continue
        if type(e["rank"]) is not int or e["state"] not in ("BUILT", "NOT-BUILT"):
            raise PreflightRefused(
                "STORE", "%s: rank %r, state %r" % (e["name"], e["rank"], e["state"])
            )
        rec = _entry(root, e)
        s = dict(rank=e["rank"], key=e["key"], name=e["name"], recipe=recipe_of(e))
        s["K"] = int(rec["problem"]["K"])
        if e["state"] == "BUILT":
            seeds.append(dict(s, P=problem_from_record(rec["problem"], e["kind"], prof)))
        else:
            other.append(dict(s, state=e["state"], cause=rec["not_built"]["cause"]))
    seeds.sort(key=lambda s: (s["rank"], s["key"]))
    ranks = [s["rank"] for s in seeds] + [o["rank"] for o in other]
    if len(set(ranks)) != len(ranks):
        raise PreflightRefused("STORE", "two served keys share a rank (INDEX-RANK)")
    return dict(
        seeds=seeds,
        other=sorted(other, key=lambda o: (o["rank"], o["key"])),
        t_R=float(idx["MatchingTolerance"]),
    )


# ---- THE FORM'S PYTHON WRITER (tests, the reference's conversion; the product's: C++) ----


def _csr_polys(per_problem):
    """[[polyline]] a problem -> (off, node_off, nodes) of the form."""
    off, node_off, nodes = [0], [0], []
    for polys in per_problem:
        for poly in polys:
            nodes += [list(q) for q in poly]
            node_off.append(len(nodes))
        off.append(len(node_off) - 1)
    return (
        np.array(off, np.int64),
        np.array(node_off, np.int64),
        np.array(nodes, np.float64).reshape(-1, 2),
    )


def _savez(path, arrays):
    tmp = path + ".partial"
    with open(tmp, "wb") as f:
        np.savez(f, **arrays)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def write_preflight(d, meta, problems, tier):
    """The preflight form of directory d from meta (preflight.json's fields), problems (the
    dicts read_preflight returns, in any order) and tier (owners.npz's tier, uint8: a
    stand-in owner list holds it alone); preflight.json's counts are the problems' own."""
    os.makedirs(d, exist_ok=True)
    fams = [P["family"] for P in problems]
    counts = dict(corners=fams.count("corner"), windows=fams.count("window"))
    z = PR.pack3d(problems)
    col = lambda k, t: np.array([P[k] for P in problems], t)  # noqa: E731
    S_off, S_node_off, S_nodes = _csr_polys([P["S"] for P in problems])
    o_off, o_node_off, o_nodes = _csr_polys([P["owned"] for P in problems])
    rows = [r for P in problems for r in P["rows"]]
    box = lambda f: np.array([f(P["box"]) for P in problems], np.float64)  # noqa: E731
    z.update(
        p_owner=col("owner", np.int64),
        p_family=np.array([FAMILIES.index(P["family"]) for P in problems], np.uint8),
        p_weight=col("weight", np.int64),
        p_sheet=col("sheet", np.int8),
        p_z0=col("z0", np.float64),
        p_zf=col("zf", np.float64),
        p_K=col("K", np.uint8),
        p_K_cause=np.array([K_CAUSES.index(P["K_cause"]) for P in problems], np.uint8),
        p_box_M=box(lambda b: b["M"]).reshape(-1, 4),
        p_box_O=box(lambda b: b["O"]).reshape(-1, 2),
        p_box=box(lambda b: [b["x0"], b["x1"], b["y0"], b["y1"]]).reshape(-1, 4),
        p_box_w=box(lambda b: b["w"]),
        d_ab=np.array(
            [list(a) + list(b) for P in problems for a, b in zip(P["A"], P["B"])],
            np.float64,
        ).reshape(-1, 4),
        d_S_off=S_off,
        d_S_node_off=S_node_off,
        d_S_nodes=S_nodes,
        o_off=o_off,
        o_node_off=o_node_off,
        o_nodes=o_nodes,
        c_off=np.array([0] + list(np.cumsum([len(P["rows"]) for P in problems])), np.int64),
        c_rows=np.array(rows, np.float64).reshape(-1, 11),
    )
    write_json(os.path.join(d, "preflight.json"), dict(meta, counts=counts))
    _savez(os.path.join(d, "problems3d.npz"), z)
    _savez(os.path.join(d, "owners.npz"), dict(tier=np.asarray(tier, np.uint8)))
