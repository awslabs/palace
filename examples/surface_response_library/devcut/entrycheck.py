# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE ENTRY WRITER'S OWN READ OF WHAT IT MADE (the schema page P2: '<target>.partial ... checked by F5 (1) and every check
of R'; the page of record DRAFT 7f (7e with the rule version 10a-19i, ruling RV-R2; SCHEMA-draft7f.md sha256
1a66a769baff782d...) and its reference tool idv2-schema tools/schema2-r13.py, sha256 335e29dad3e05676..., read_build,
ported for a 3D entry): check(entry_dir, field) raises EntryRefused(name, why) with the page's name of the first check that fails, in the
page's order: R1 the fields (C4: VERSION, FIELD-MISSING, FIELD-EXTRA, FIELD-TYPE; the nested objects; LEVELS), F5 (1)
NPZ-SHA, R3 the archive (ZIP, CRC, DEFLATED, MEMBER-MISSING, MEMBER-EXTRA, NPY-FORMAT, DTYPE, ORDER, SHAPE, CHECK-IN-Q,
NONFINITE), R4-R7 the geometry (ZERO, FRAME, INDEX, SHEET, DEGENERATE, TOPOLOGY, GROUPS, NORMAL-INWARD, NO-CONTACT, the
wall's NO-SHEET-CONTACT (a far-face-only group too) and, for a Maxwell field, NO-SHARED-GROUP: SCH-R26 / R29), R8-R9 the
basis (BASIS, ORTHONORMAL, SYMMETRY, CHECK, SLOTS), R10's stamp classes and K (STAMP, K-RECORD, STAMP-CLASS), R11 (KEY,
BOX, RANK). The store check index_order names INDEX-ORDER (SCH-R38). What needs the index (JSON-SHA, the index's stamps,
CONVERTED, SERVED, LISTING) is the job driver's store step's (S4) and the reader's: the index is never this package's."""
import hashlib
import io
import json
import os
import zipfile

import numpy as np

from .recipe import MODE_COUNT, MODE_COUNT_CAUSE_V2 as ONE_COUNT   # B (draft 7e): the one count and its one cause

TYPES = ("SA", "MS", "MA")
STAMPS = {"profile", "interface_layers", "substrate_permittivity", "R_um", "length_unit", "t_R", "metal_law", "crack_form",
          "rule_version"}
RECORDED = {"image", "tools", "threads", "platform", "ranks", "mesh_sha256", "inputs_sha256", "metal_definition",
            "recipe_constants"}
FIELDS = {"entry_version": int, "family": str, "kind": str, "key": str, "name": str, "build_serial": int,
          "supersedes": (str, None), "state": str, "flags": list, "not_built": (dict, None), "converted_from": (dict, None),
          "npz_sha256": (str, None), "box": dict, "groups": list, "rep_conductors": list, "K": int, "K_cause": str,
          "slots": int, "owned_slots": int, "limit": dict, "convergence": (dict, None), "stamps": dict, "recorded": dict,
          "proof": dict, "created_utc": str, "frame": dict, "rank": (int, None), "box_of": (dict, None),
          "substrate_side": int, "problem": (dict, None)}             # draft 7b's B for a 3D entry
PROBLEM = {"readings": list, "frames": list, "K": int, "K_cause": str, "K_grow": float}   # B's problem (P6-R8)
PROBLEM_BOX = {"frame_M": list, "frame_O": list, "K_box": list}   # B (draft 7e, SCH-R57 (2)): a version-2 3D entry's K record's box
CELL_STAMP = {"rule": str, "R_um": float, "levels": list, "quadrature": str, "subdivision": str, "routine_version": str,
              "gate": str}                         # F8 (3): the cell stamp of a version-2 entry (draft 7d)
F8 = ("D", "DC", "DX", "DB", "VC", "VR", "VM", "MR")   # F8's arrays of each owned sub-slot (EC: one an entry)
PROBLEM_FILE = {"problem_version": int, "kind": str, "key_digest": str, "t_R": float, "R": float, "O": list, "chord": list,
                "S": list, "z0": float, "zf": (float, None), "dz_R": (float, None), "A": list, "B": list, "lab": list,
                "cond": list, "own": list, "ground": list, "profile": dict, "owned": list, "members": list,
                "substrate_side": int, "K": int, "K_cause": str, "K_grow": float, "device": dict}   # A (draft 7b)
KINDS = ("corner-single-vertex", "corner-compound", "corner-fillet", "window-plain", "window-facing-other",
         "window-junction-gap")                    # A's kinds (no 'window-port': decision 2493, SCH-R36)
CAUSES = ("MESH-GATE", "CONTENT", "CONDUCTORS", "CONVERGENCE", "CAP", "PROFILE", "LEG", "OWNERSHIP")  # X2 (SCH-R46)
K_CAUSES = ("NONE", "JUNCTION-GAP", "OTHER-PLANE-METAL", "BOTH", "UNDECIDED")
EPS_M = 2.0 ** -40
H4_BAR = 1e-12   # H4: a frame's |M M^T - I| at most this
CHECK_ROWS_MAX = 256   # F4's precondition (SCH-R47): both sequences have period 256


def canon_frame(M):
    """C3 WITH H4 for a frame's 2 x 2 matrix (MINORS-OWED 178; lane builders-fix, BF-R1): each entry 0.0 within
    EPS_M of 0 and +-1.0 within EPS_M of +-1 (C3), as before; where that alone takes a turn (M orthogonal within
    H4_BAR) off the identity by more than H4_BAR (a turn within about 1.35e-6 rad of a quarter turn: an entry set to
    +-1 while its partner, up to that size, stayed; or one diagonal set to +-1 and the other just outside EPS_M), the
    frame is the signed permutation of each row's largest entry (its sign there, 0.0 elsewhere) when those positions
    form a permutation: orthogonal exactly (the review of package 1, MINOR-2); else C3's form (the writer refuses it).
    Every other frame is returned as before, bit for bit (one the per-entry form leaves within H4; one that was never
    orthogonal, which the writer's H4 refuses as before)."""
    m = np.array(M, float)
    c = np.where(np.abs(m) <= EPS_M, 0.0, np.where(np.abs(np.abs(m) - 1.0) <= EPS_M, np.sign(m), m)) + 0.0
    one, eye = np.abs(c) == 1.0, np.eye(len(c))
    if np.abs(c @ c.T - eye).max() > H4_BAR and np.abs(m @ m.T - eye).max() <= H4_BAR and one.any():
        rows, big = np.arange(len(m)), np.abs(m).argmax(axis=1)
        if len(set(big.tolist())) == len(big):
            c = np.zeros_like(c)
            c[rows, big] = np.sign(m[rows, big])
            c = c + 0.0
    return c


class EntryRefused(Exception):
    """a made entry that a check of the page refuses; .name is the check's name (section R)."""

    def __init__(self, name, why=""):
        super().__init__("%s: %s" % (name, why))
        self.name = name


def strict(d, spec, where, version_key=None, version=None):
    """C4: VERSION first, then FIELD-MISSING, FIELD-EXTRA, FIELD-TYPE (no default, ever)."""
    if not isinstance(d, dict):
        raise EntryRefused("FIELD-TYPE", where)
    if version_key in d and d[version_key] != version:
        raise EntryRefused("VERSION", "%s %s = %r" % (where, version_key, d[version_key]))
    miss, extra = sorted(set(spec) - set(d)), sorted(set(d) - set(spec))
    if miss or extra:
        raise EntryRefused("FIELD-MISSING" if miss else "FIELD-EXTRA", "%s %s" % (where, miss or extra))
    for k, t in spec.items():
        ts = tuple(type(None) if x is None else x for x in (t if isinstance(t, tuple) else (t,)))
        if not isinstance(d[k], ts) or (isinstance(d[k], bool) and bool not in ts):   # a boolean never an int (C4)
            raise EntryRefused("FIELD-TYPE", "%s %s" % (where, k))


def problem_file(P):
    """A's reader (C4): version 2 strict (a port field FIELD-EXTRA), the kind one of A's six, members rows {member,
    stretch}, substrate_side -1 or +1, the K record's domain (FIELD-TYPE)."""
    strict(P, PROBLEM_FILE, "problem file", "problem_version", 2)
    for i, r in enumerate(P["members"]):
        strict(r, {"member": str, "stretch": list}, "problem file members[%d]" % i)
    if P["kind"] not in KINDS or P["substrate_side"] not in (-1, 1) or not k_domain_ok(P["K"], P["K_cause"]):
        raise EntryRefused("FIELD-TYPE", "problem file kind %r substrate_side %r K %r K_cause %r" % (
            P["kind"], P["substrate_side"], P["K"], P["K_cause"]))


def fields(e):
    """R1 on entry.json and every nested object of B, with the enumerations inside them (SCH-R24, R25); entry_version 1 or 2
    (F6: 2 holds the field cell, FIELD-EXTRA in 1; its stamp strict, its gate PASS or G-CELL, null on a NOT-BUILT entry)."""
    v = e.get("entry_version") if isinstance(e, dict) and e.get("entry_version") in (1, 2) else 1
    strict(e, dict(FIELDS, cell=(dict, None)) if v == 2 else FIELDS, "entry.json", "entry_version", v)
    if v == 2 and e["cell"] is not None:
        strict(e["cell"], CELL_STAMP, "cell")
        if e["state"] != "BUILT" or e["cell"]["gate"] not in ("PASS", "G-CELL") or not all(
                type(x) is int for x in e["cell"]["levels"]):
            raise EntryRefused("FIELD-TYPE", "cell %r on a %s entry" % (e["cell"], e["state"]))
    for k, spec in (("box", {"lo": list, "hi": list}), ("limit", {"form": str, "levels_um": list, "exponents": (dict, None)}),
                    ("proof", {"builder_source_sha256": str, "trace_tool": str, "trace_manifest": dict}),
                    ("frame", {"O": list, "M": list, "mirror": bool, "z0": float})):
        strict(e[k], spec, k)
    for k, spec in (("not_built", {"cause": str, "chain": list, "end_words": dict, "node_h": float}),
                    ("converted_from", {"lane_path": str, "sha256": str}),
                    ("convergence", {"eps_conv": float, "r_bar": float, "types": dict})):
        if e[k] is not None:
            strict(e[k], spec, k)
    for i, g in enumerate(e["groups"]):
        strict(g, {"group": int, "kind": str, "served": bool, "sheets": list}, "groups[%d]" % i)
        if g["kind"] not in ("GROUND", "OWN", "OTHER"):
            raise EntryRefused("FIELD-TYPE", "groups[%d].kind %r" % (i, g["kind"]))
    if e["family"] != "3D" or e["state"] not in ("BUILT", "NOT-BUILT") or e["flags"] not in ([], ["JUNCTION-GAP"]):   # 7d
        raise EntryRefused("FIELD-TYPE", "family %r state %r flags %r" % (e["family"], e["state"], e["flags"]))
    if (e["state"] == "NOT-BUILT") != (e["not_built"] is not None):
        raise EntryRefused("FIELD-TYPE", "state %r not_built %r" % (e["state"], e["not_built"]))
    if e["not_built"] is not None and e["not_built"]["cause"] not in CAUSES:
        raise EntryRefused("FIELD-TYPE", "not_built.cause %r" % e["not_built"]["cause"])
    if e["npz_sha256"] is None and e["state"] == "BUILT":
        raise EntryRefused("FIELD-TYPE", "npz_sha256 null")
    # SCH-R45 (X1, B; = P10BC-R59 as written): the box three floats a side, or empty on both sides only in a NOT-BUILT entry
    # with npz_sha256 null (the cut refused before its box existed); a NOT-BUILT entry's levels = the levels meshed, possibly
    # none; a BUILT entry holds at least one unless converted. In the reference tool's order: box, levels' type, [], order.
    lo, hi, nb = e["box"]["lo"], e["box"]["hi"], e["state"] == "NOT-BUILT"
    if not (all(len(v) == 3 and all(type(x) is float for x in v) for v in (lo, hi))
            or (nb and lo == [] and hi == [] and e["npz_sha256"] is None)):
        raise EntryRefused("FIELD-TYPE", "box %r" % (e["box"],))
    lv = e["limit"]["levels_um"]
    if not all(type(h) in (int, float) for h in lv):
        raise EntryRefused("FIELD-TYPE", "limit.levels_um %r" % (lv,))
    if not lv and e["converted_from"] is None and not nb:
        raise EntryRefused("LEVELS", "limit.levels_um [] on a %s entry" % e["state"])
    if any(a <= b for a, b in zip(lv, lv[1:])) or not all(0 < h < float("inf") for h in lv):
        raise EntryRefused("LEVELS", "limit.levels_um %r" % (lv,))
    nested7(e)


def nested7(e):
    """draft 7b's nested objects (R1): substrate_side -1 or +1; problem (problem_record); box_of strict (I4, SCH-R37)."""
    if e["substrate_side"] not in (-1, 1):
        raise EntryRefused("FIELD-TYPE", "substrate_side %r" % (e["substrate_side"],))
    if e["problem"] is not None:
        problem_record(e["problem"], box=e["entry_version"] == 2, one_count=e["entry_version"] == 2)
    if e["box_of"] is not None:
        strict(e["box_of"], {"parent": str, "region": dict, "region_sha256": str, "declared": dict}, "box_of")


def problem_record(p, where="problem", box=False, one_count=False):
    """B's problem (P6-R8; the plan's bytes): strict at its top level, an object a reading, one frame a reading of B's
    form (O float[2], M float[2][2] passing H4 and C3), the K record's domain; else FIELD-TYPE (C4). BOX (a version-2 3D
    entry, draft 7e): the K record's box too (K-BOX, R10); ONE_COUNT: its K the one count and its K_cause ONE-COUNT."""
    strict(p, dict(PROBLEM, **PROBLEM_BOX) if box else PROBLEM, where)
    if box:
        k_box(p, where)
    if not all(isinstance(r, dict) for r in p["readings"]) or len(p["frames"]) != len(p["readings"]):
        raise EntryRefused("FIELD-TYPE", "%s: %d readings, %d frames" % (where, len(p["readings"]), len(p["frames"])))
    for i, r in enumerate(p["frames"]):
        strict(r, {"O": list, "M": list}, "%s.frames[%d]" % (where, i))
        if not frame_form_ok(r["O"], r["M"]):
            raise EntryRefused("FIELD-TYPE", "%s.frames[%d] %r" % (where, i, r))
    if not k_domain_ok(p["K"], p["K_cause"], one_count):
        raise EntryRefused("FIELD-TYPE", "%s: the K record K %r, K_cause %r" % (where, p["K"], p["K_cause"]))


def k_box(p, where):
    """R10 K-BOX (draft 7e): frame_M float[2][2] with |M M^T - I| <= 1e-12, frame_O float[2], K_box [x0, x1, y0, y1] floats
    with x0 < x1 and y0 < y1 and its corners finite, K_grow > 0."""
    M, O, b = p["frame_M"], p["frame_O"], p["K_box"]
    if not (len(M) == 2 and all(isinstance(r, list) and len(r) == 2 and all(type(v) is float for v in r) for r in M) and
            len(O) == 2 and all(type(v) is float for v in O) and len(b) == 4 and all(type(v) is float for v in b)):
        raise EntryRefused("FIELD-TYPE", "%s: the K record's box %r %r %r" % (where, M, O, b))
    m, o = np.array(M), np.array(O)
    corners = [o + x * m[0] + y * m[1] for x in b[:2] for y in b[2:]]
    if not (np.all(np.isfinite(corners)) and b[0] < b[1] and b[2] < b[3] and np.abs(m @ m.T - np.eye(2)).max() <= H4_BAR
            and p["K_grow"] > 0.0):
        raise EntryRefused("K-BOX", "%s: frame_M %r frame_O %r K_box %r K_grow %r" % (where, M, O, b, p["K_grow"]))


def k_domain_ok(K, cause, one_count=False):
    """B: K 80 or 160, K_cause one of K_CAUSES, 160 iff the cause is not NONE (the stored K and its record alike); ONE_COUNT (a
    version-2 entry, draft 7e): K the one count and K_cause ONE-COUNT."""
    if one_count:
        return type(K) is int and K == MODE_COUNT and cause == ONE_COUNT
    return type(K) is int and K in (80, 160) and cause in K_CAUSES and (K == 160) == (cause != "NONE")


def frame_form_ok(O, M):
    """B (SCH-R36): a reading frame: O float[2], M float[2][2] passing H4 (1e-12) and C3 (the canonical zero)."""
    if not (isinstance(O, list) and len(O) == 2 and all(type(v) is float for v in O) and isinstance(M, list) and len(M) == 2
            and all(isinstance(r, list) and len(r) == 2 and all(type(v) is float for v in r) for r in M)):
        return False
    m, o = np.array(M, float), np.array(O, float)
    canon = np.where(np.abs(m) <= EPS_M, 0.0, np.where(np.abs(np.abs(m) - 1.0) <= EPS_M, np.sign(m), m)) + 0.0
    return bool(np.array_equal(canon.view(np.uint64), m.view(np.uint64)) and not np.any(np.signbit(o) & (o == 0)) and
                np.abs(m @ m.T - np.eye(2)).max() <= H4_BAR)


def member_names(e):
    """F2: the exact member set (a NOT-BUILT entry: the basis only, X1)."""
    names = ["X", "T", "group", "sheet", "V"]
    if e["state"] == "BUILT":
        names += ["Q_s%d_%s" % (i, t) for i in range(e["slots"]) for t in TYPES]
        names += ["QC_s%d_%s" % (i, t) for i in range(e["slots"]) for t in TYPES]
        names += ["QX_s%d_%s" % (i, t) for i in range(e["slots"]) for t in TYPES] + ["C"]   # F2 (P10BC-R62)
        names += ["seg_s%d" % i for i in range(e["owned_slots"])]
        if cell_stored(e):                            # F8 (3): a version-2 BUILT entry whose gate is PASS
            names += ["%s_s%d" % (a, i) for i in range(e["owned_slots"]) for a in F8] + ["EC"]
    return names


def cell_stored(e):
    """F8 (3): the entry holds the cell arrays: entry_version 2, BUILT, its cell stamp's gate PASS."""
    return e.get("entry_version") == 2 and e["state"] == "BUILT" and e.get("cell") is not None and e["cell"]["gate"] == "PASS"


def dtype_of(name):
    return "<i4" if name in ("T", "group") else "|u1" if name == "sheet" else "<f8"


def read_npz(path, e):
    """R3 in the page's order: ZIP, CRC, DEFLATED, MEMBER-MISSING, MEMBER-EXTRA, NPY-FORMAT, DTYPE, ORDER; the arrays."""
    names, raw, heads = member_names(e), {}, {}
    try:
        z = zipfile.ZipFile(path)
    except (zipfile.BadZipFile, OSError, EOFError, ValueError) as x:
        raise EntryRefused("ZIP", str(x)[:60])
    with z:
        if z.testzip() is not None:
            raise EntryRefused("CRC", path)
        info = z.infolist()
        if any(i.compress_type != zipfile.ZIP_STORED for i in info):
            raise EntryRefused("DEFLATED", [i.filename for i in info if i.compress_type != zipfile.ZIP_STORED][0])
        have = [i.filename for i in info]             # F1: member names '<array>.npy' exactly (a name without it keeps
        want = [n + ".npy" for n in names]            # its full name: the page's Z5 (ddd))
        if set(want) - set(have):
            raise EntryRefused("MEMBER-MISSING", str(sorted(set(want) - set(have))))
        if set(have) - set(want) or len(have) != len(set(have)):
            raise EntryRefused("MEMBER-EXTRA", str(sorted(set(have) - set(want)) or "a repeated name"))
        raw = {n: z.read(n + ".npy") for n in names}
    for n in names:
        f = io.BytesIO(raw[n])
        try:
            if np.lib.format.read_magic(f) != (1, 0):
                raise ValueError("not NPY 1.0")
            heads[n] = np.lib.format.read_array_header_1_0(f)
        except ValueError as x:
            raise EntryRefused("NPY-FORMAT", "%s: %s" % (n, x))
    for n in names:
        if heads[n][2].str != dtype_of(n):
            raise EntryRefused("DTYPE", "%s is %s" % (n, heads[n][2].str))
    for n in names:
        if heads[n][1]:
            raise EntryRefused("ORDER", n)
    return {n: np.lib.format.read_array(io.BytesIO(raw[n]), allow_pickle=False) for n in names}


def shapes(e, A):
    """R3 SHAPE (a Q of side rows + 2: CHECK-IN-Q), then NONFINITE."""
    rows, n = len(e["groups"]) - 1 + e["K"], len(A["X"])
    want = {"X": (n, 3), "T": (A["T"].shape[0], 3), "group": (n,), "sheet": (n,), "V": (rows, n), "EC": (2,)}
    cell = {"D": (rows, rows), "DC": (2,), "DX": (2, rows), "DB": (2,), "VC": (1,), "VR": (1,), "VM": (3,), "MR": (3,)}
    for k, a in A.items():
        w = cell.get(k.split("_s")[0]) if k.split("_s")[0] in cell else \
            (rows, rows) if k.startswith("Q_s") else (2,) if k.startswith("QC_s") else (2, rows) if k == "C" or \
            k.startswith("QX_s") else (max(a.shape[0], 1), 2, 3) if k.startswith("seg_s") else want[k]
        if a.shape != w:
            raise EntryRefused("CHECK-IN-Q" if k.startswith("Q_s") and a.shape == (rows + 2, rows + 2) else "SHAPE",
                               "%s %s, want %s" % (k, a.shape, w))
    for k, a in A.items():
        if a.dtype.kind == "f" and not np.all(np.isfinite(a)):
            raise EntryRefused("NONFINITE", k)


def triangles(X, T):
    n = np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]])
    a = np.linalg.norm(n, axis=1)
    return n / np.where(a > 0, a, 1)[:, None], X[T].mean(1), 0.5 * a


def outward(X, T, lo, hi, R):
    """N2: c + delta n outside the box and c - delta n inside, per triangle."""
    n, c, _ = triangles(X, T)
    inside = lambda P: np.all((P > lo) & (P < hi), axis=1)   # noqa: E731
    return ~inside(c + 1e-3 * R * n) & inside(c - 1e-3 * R * n)


def wall_components(A, field):
    """R7 (SCH-R26, the anchor rule of SCH-R29): NO-SHEET-CONTACT for every run; NO-SHARED-GROUP for a Maxwell field."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    T, g, sh = A["T"], A["group"], A["sheet"]
    e = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    n, comp = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(g), len(g))), directed=False)
    sg = [set(g[(comp == k) & (sh == 1)].tolist()) for k in range(n)]
    ff = sorted(set(g[sh == 2].tolist()) - set(g[sh == 1].tolist()))   # G6 (draft 7): a group with FAR-FACE contacts only
    if not all(sg) or not any(0 in s for s in sg) or ff:
        raise EntryRefused("NO-SHEET-CONTACT", "components %s of %d; far-face-only groups %s" % (
            [k for k, s in enumerate(sg) if not s], n, ff))
    s0 = set().union(*(s for s in sg if 0 in s))
    if field == "maxwell" and any(not s & s0 for s in sg):
        raise EntryRefused("NO-SHARED-GROUP", "components %s of %d" % ([k for k, s in enumerate(sg) if not s & s0], n))


def wall_refusal(A, G):
    """SCH-R34: THE WALL CHECKS a NOT-BUILT is stored without its basis for (raised, never a stop of the writer):
    NO-CONTACT (a group with no contact vertex), NO-SHEET-CONTACT (wall_components' electrostatic reading)."""
    g = A["group"]
    if set(range(G)) - set(np.unique(g[g >= 0]).tolist()):
        raise EntryRefused("NO-CONTACT", "groups %s" % sorted(set(range(G)) - set(np.unique(g[g >= 0]).tolist())))
    wall_components(A, "electrostatic")


def topology(A):
    """N6: THE WALL IS A SURFACE: no two triangles on the same three vertices, no edge on more than two triangles, every
    vertex in a triangle (exact counts; TOPOLOGY)."""
    T = A["T"].astype(np.int64)
    per_edge = np.unique(np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1), axis=0, return_counts=True)[1]
    rep, lone = len(T) - len(np.unique(np.sort(T, axis=1), axis=0)), len(A["X"]) - len(np.unique(T.ravel()))
    if rep or per_edge.max() > 2 or lone:
        raise EntryRefused("TOPOLOGY", "%d repeated, %d edges on more than two, %d vertices in none" % (
            rep, int((per_edge > 2).sum()), lone))


def geometry(e, A, R, field):
    """R4 ZERO, FRAME; R5 INDEX, SHEET, DEGENERATE, GROUPS; R6 NORMAL-INWARD; R7 NO-CONTACT and the wall."""
    G, f = len(e["groups"]), e["frame"]
    lo, hi, M = np.array(e["box"]["lo"], float), np.array(e["box"]["hi"], float), np.array(f["M"], float)
    if M.shape != (2, 2) or np.shape(f["O"]) != (2,):
        raise EntryRefused("FRAME", "M or O of the wrong shape")
    canon = np.where(np.abs(M) <= EPS_M, 0.0, np.where(np.abs(np.abs(M) - 1.0) <= EPS_M, np.sign(M), M)) + 0.0
    coords = [A["X"], lo, hi, np.array(f["O"], float), np.array([f["z0"]], float)] + \
        [a for k, a in A.items() if k.startswith("seg_s")]
    if not np.array_equal(canon.view(np.uint64), M.view(np.uint64)) or \
            any(np.any(np.signbit(c) & (c == 0)) for c in coords):
        raise EntryRefused("ZERO", "a stored coordinate or the frame is not canonical")
    if np.abs(M @ M.T - np.eye(2)).max() > H4_BAR or f["mirror"] != bool(np.linalg.det(M) < 0):
        raise EntryRefused("FRAME", str(f))
    g, T = A["group"], A["T"]
    if g.size and (g.min() < -1 or g.max() > G - 1) or T.size and (T.min() < 0 or T.max() >= len(A["X"])):
        raise EntryRefused("INDEX", "group or T out of range")
    if np.any((g >= 0) != (A["sheet"] > 0)) or (A["sheet"].size and A["sheet"].max() > 2):
        raise EntryRefused("SHEET", "sheet against group")
    area = triangles(A["X"], T)[2]
    if area.size == 0 or area.min() < 1e-14 * np.median(area):   # no triangle at all: DEGENERATE (the page's Z5 (ddd))
        raise EntryRefused("DEGENERATE", "%d of %d" % (int(np.sum(area < 1e-14 * np.median(area))) if area.size else 0,
                                                       area.size))
    topology(A)                                             # N6 (P7M-R19), after DEGENERATE
    kinds = [x["kind"] for x in e["groups"]]
    if [x["group"] for x in e["groups"]] != list(range(G)) or ("GROUND" in kinds and kinds[0] != "GROUND"):
        raise EntryRefused("GROUPS", "groups %s kinds %s (G2)" % ([x["group"] for x in e["groups"]], kinds))
    if not outward(A["X"], T, lo, hi, R).all():
        raise EntryRefused("NORMAL-INWARD", "%d of %d" % (int((~outward(A["X"], T, lo, hi, R)).sum()), len(area)))
    if set(range(G)) - set(np.unique(g[g >= 0]).tolist()):
        raise EntryRefused("NO-CONTACT", "groups %s" % sorted(set(range(G)) - set(np.unique(g[g >= 0]).tolist())))
    wall_components(A, field)


def gram(Z, X, T):
    """Z M Z^T on the wall's own P1 mass (a triangle of area A: A / 12 (S S^T + sum_i z_i z_i^T), S = z_0 + z_1 + z_2)."""
    f = np.sqrt(triangles(X, T)[2] / 12.0)
    parts = [Z[:, T[:, i]] * f for i in range(3)]
    S = sum(parts)
    return S @ S.T + sum(p @ p.T for p in parts)


def f4_weights(n, lifts=0):
    """F4 AS AMENDED BY SCH-R49 (the page of record 7c3; the check's own reading, independent of devcut.drive.check_rows):
    over the basis rows j = 0..n-1 of which the first LIFTS are lifts: a mode row c0[j] = (-1)^j (256 + 3 ((77 j + 3) mod
    256)) / 1024, c1[j] = (-1)^floor(j/2) (256 + 3 ((141 j + 101) mod 256)) / 1024; a lift row (c0, c1) = (1, 1), (1, 0),
    (0, 1) for j mod 3 = 0, 1, 2."""
    j = np.arange(n, dtype=np.int64)
    c0 = np.where(j % 2 == 0, 1, -1) * (256 + 3 * ((77 * j + 3) % 256))
    c1 = np.where((j // 2) % 2 == 0, 1, -1) * (256 + 3 * ((141 * j + 101) % 256))
    c0 = np.where(j < lifts, np.where(j % 3 != 2, 1024, 0), c0)
    c1 = np.where(j < lifts, np.where(j % 3 != 1, 1024, 0), c1)
    return np.array([c0, c1], dtype=np.float64) / 1024.0


def slots(e):
    """R9 SLOTS FROM entry.json ALONE (SCH-R45; with or without entry.npz): S1's counts (slots = owned_slots + 1, owned_slots
    >= 1); a NOT-BUILT entry's 0 / 0 or S1's; cause OWNERSHIP (SCH-R46) and the entry with no box 0 / 0 only."""
    n, o, nb = e["slots"], e["owned_slots"], e["state"] == "NOT-BUILT"
    s1 = o >= 1 and n == o + 1
    zero_only = nb and (e["not_built"]["cause"] == "OWNERSHIP" or e["box"]["lo"] == [])
    if not ((n, o) == (0, 0) if zero_only else s1 or (nb and (n, o) == (0, 0))):
        raise EntryRefused("SLOTS", "slots %d owned %d (%s%s)" % (n, o, e["state"], ", 0 / 0 only" if zero_only else ""))


def basis(e, A):
    """R8 BASIS, ORTHONORMAL; R9 SYMMETRY, CHECK, SLOTS (S2: no segment twice)."""
    G, K, V, g = len(e["groups"]), e["K"], A["V"], A["group"]
    for k in range(1, G):
        if not (np.all(V[k - 1, g == k] == 1.0) and np.all(V[k - 1, (g >= 0) & (g != k)] == 0.0)):
            raise EntryRefused("BASIS", "lift of group %d" % k)
    if np.any(V[G - 1:, g >= 0] != 0.0):
        raise EntryRefused("BASIS", "a mode is not 0 on a contact")
    dev = np.abs(gram(V[G - 1:], A["X"], A["T"]) - np.eye(K)).max()
    if dev > 1e-10:
        raise EntryRefused("ORTHONORMAL", "%.2e" % dev)
    cells = [(i, t) for i in range(e["slots"]) for t in TYPES] if e["state"] == "BUILT" else []
    if cells and G - 1 + K > CHECK_ROWS_MAX:          # F4's precondition (SCH-R47): no BUILT entry above it
        raise EntryRefused("CHECK", "%d basis rows above F4's %d (stored NOT-BUILT, CHECK-ROWS)" % (G - 1 + K, CHECK_ROWS_MAX))
    for i, t in cells:
        Q = A["Q_s%d_%s" % (i, t)]
        if np.abs(Q - Q.T).max() > 1e-12 * np.abs(Q).max():
            raise EntryRefused("SYMMETRY", "Q_s%d_%s" % (i, t))
    for i, t in cells:                                # R9 CHECK (F4, P10BC-R62): the checks, C, the cross terms
        Q, QC, QX = A["Q_s%d_%s" % (i, t)], A["QC_s%d_%s" % (i, t)], A["QX_s%d_%s" % (i, t)]
        for c, qc in zip(A["C"], QC):
            if abs(c @ Q @ c - qc) > 1e-9 * abs(qc):
                raise EntryRefused("CHECK", "slot %d %s: %.3e against %.3e" % (i, t, c @ Q @ c, qc))
        if e["converted_from"] is None and A["C"].tobytes() != f4_weights(len(Q), len(e["groups"]) - 1).tobytes():
            raise EntryRefused("CHECK", "C is not F4's two sequences as SCH-R49 amends them (bit for bit)")
        over = np.abs(QX - A["C"] @ Q) - 1e-9 * np.sqrt(np.abs(QC)[:, None] * np.abs(np.diag(Q))[None, :])
        if (over > 0).any():                          # F4's bar: 1e-9 sqrt(|QC[k]| |Q_jj|) per cross term
            k, j = np.unravel_index(np.argmax(over), over.shape)
            raise EntryRefused("CHECK", "slot %d %s: the cross term QX[%d, %d] beyond F4's bar" % (i, t, k, j))
    slots(e)
    seen = set()
    for i in range(e["owned_slots"]) if cells else []:
        for p, q in A["seg_s%d" % i].tolist():
            s = (min(tuple(p), tuple(q)), max(tuple(p), tuple(q)))
            if s in seen:
                raise EntryRefused("SLOTS", "a segment twice (S2): %s" % (s,))
            seen.add(s)


def stamps(e):
    """R10's part without the index: STAMP (K with K_cause), K-RECORD (the stored K at least its record's, problem.K; a
    converted entry has none), STAMP-CLASS (the two classes exact)."""
    if not k_domain_ok(e["K"], e["K_cause"], e["entry_version"] == 2):      # a version-2 entry: the one count (draft 7e)
        raise EntryRefused("MODE-COUNT" if e["entry_version"] == 2 and e["K_cause"] == ONE_COUNT else "STAMP",
                           "K %r with K_cause %r" % (e["K"], e["K_cause"]))
    rec = e["problem"] if e["converted_from"] is None else {"K": 0, "K_cause": "", "K_grow": 0.0}
    if not (isinstance(rec, dict) and type(rec.get("K")) is int and isinstance(rec.get("K_cause"), str) and
            type(rec.get("K_grow")) is float and e["K"] >= rec["K"]):     # P6-R28: no record, or below it: K-RECORD
        raise EntryRefused("K-RECORD", "the stored K %d against its record %r" % (e["K"], rec and {
            k: rec.get(k) for k in ("K", "K_cause", "K_grow")}))
    if set(e["stamps"]) != STAMPS or set(e["recorded"]) != RECORDED:
        raise EntryRefused("STAMP-CLASS", "stamps %s / recorded %s" % (sorted(set(e["stamps"]) ^ STAMPS),
                                                                    sorted(set(e["recorded"]) ^ RECORDED)))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def canon_digest(obj):
    """I1 (SCH-R31): THE KEY DIGEST's one definition: sha256 of the canonical JSON (sorted keys, ',' and ':', no NaN)."""
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")).hexdigest()


def json7(e):
    """R11 (JSON-level) in the page's order: KEY (the digest of problem.readings; a converted entry's null problem: none),
    BOX (this builder stores no entry built for a box: P10BC-R53, a named gap), RANK (an integer, null exactly for a box
    entry, never a boolean)."""
    if e["problem"] is not None and e["key"] != canon_digest(e["problem"]["readings"]):
        raise EntryRefused("KEY", "key %s against the digest of its problem's readings" % e["key"][:16])
    if e["box_of"] is not None:
        raise EntryRefused("BOX", "an entry built for a box: not built by the device-cut builder (a named gap)")
    if (e["rank"] is None) != (e["box_of"] is not None) or isinstance(e["rank"], bool):
        raise EntryRefused("RANK", "rank %r with box_of %s" % (e["rank"], "set" if e["box_of"] is not None else "null"))


def index_order(idx):
    """SCH-R38, THE STORE CHECK: the index's Entries3D and Sections each in THE ONE ORDER (rank null last, rank, key, build
    serial, name); another order is the index writer's defect, named INDEX-ORDER (never a refusal of a run)."""
    def order(r):
        return (r["rank"] is None, r["rank"] if r["rank"] is not None else 0, r["key"], int(r["name"].rsplit("/b", 1)[1]),
                r["name"])
    for part in ("Entries3D", "Sections"):
        rows = idx[part]
        if [order(r) for r in rows] != sorted(order(r) for r in rows):
            raise EntryRefused("INDEX-ORDER", "%s: the rows are not in the page's one order" % part)


def check(d, field="electrostatic"):
    """every check above on the entry directory D (the writer's .partial) in the page's order; returns the arrays."""
    try:
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
    except (OSError, ValueError) as x:
        raise EntryRefused("JSON", str(x)[:60])
    fields(e)
    if not isinstance(e["stamps"].get("R_um"), float):
        stamps(e)                                           # STAMP-CLASS (R_um missing) before the geometry reads R
        raise EntryRefused("FIELD-TYPE", "stamps.R_um %r" % (e["stamps"].get("R_um"),))
    A = {}
    p = os.path.join(d, "entry.npz")
    if e["npz_sha256"] is not None or os.path.exists(p):
        if e["npz_sha256"] is None or not os.path.exists(p) or sha256(p) != e["npz_sha256"]:
            raise EntryRefused("NPZ-SHA", d)
        A = read_npz(p, e)
        shapes(e, A)
        geometry(e, A, float(e["stamps"]["R_um"]), field)
        basis(e, A)
    elif e["state"] == "NOT-BUILT":
        slots(e)                                            # R9 SLOTS without entry.npz (SCH-R45)
    stamps(e)
    json7(e)
    return A
