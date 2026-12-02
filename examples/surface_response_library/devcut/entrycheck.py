# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE ENTRY WRITER'S OWN READ OF WHAT IT MADE (the schema page P2: '<target>.partial ... checked by F5 (1) and every check
of R'; the page's reference tool idv2-schema tools/schema2.py, sha256 841f5610904921ca..., read_build, ported for a 3D
entry): check(entry_dir, field) raises EntryRefused(name, why) with the page's name of the first check that fails, in the
page's order: R1 the fields (C4: VERSION, FIELD-MISSING, FIELD-EXTRA, FIELD-TYPE; the nested objects; LEVELS), F5 (1)
NPZ-SHA, R3 the archive (ZIP, CRC, DEFLATED, MEMBER-MISSING, MEMBER-EXTRA, NPY-FORMAT, DTYPE, ORDER, SHAPE, CHECK-IN-Q,
NONFINITE), R4-R7 the geometry (ZERO, FRAME, INDEX, SHEET, DEGENERATE, GROUPS, NORMAL-INWARD, NO-CONTACT, the wall's
NO-SHEET-CONTACT and, for a Maxwell field, NO-SHARED-GROUP: SCH-R26 / R29), R8-R9 the basis (BASIS, ORTHONORMAL, SYMMETRY,
CHECK, SLOTS), R10's stamp classes and K (STAMP, STAMP-CLASS). What needs the index (JSON-SHA, the index's stamps,
CONVERTED, SERVED, LISTING) is the job driver's store step's (S4) and the reader's: the index is never this package's."""
import hashlib
import io
import json
import os
import zipfile

import numpy as np

TYPES = ("SA", "MS", "MA")
STAMPS = {"profile", "interface_layers", "substrate_permittivity", "R_um", "length_unit", "t_R", "metal_law", "crack_form",
          "rule_version"}
RECORDED = {"image", "tools", "threads", "platform", "ranks", "mesh_sha256", "inputs_sha256", "recipe_constants"}
FIELDS = {"entry_version": int, "family": str, "kind": str, "key": str, "name": str, "build_serial": int,
          "supersedes": (str, None), "state": str, "flags": list, "not_built": (dict, None), "converted_from": (dict, None),
          "npz_sha256": (str, None), "box": dict, "groups": list, "rep_conductors": list, "K": int, "K_cause": str,
          "slots": int, "owned_slots": int, "limit": dict, "convergence": (dict, None), "stamps": dict, "recorded": dict,
          "proof": dict, "created_utc": str, "frame": dict}
CAUSES = ("MESH-GATE", "CONTENT", "CONDUCTORS", "CONVERGENCE", "CAP", "PROFILE", "LEG")
K_CAUSES = ("JUNCTION-GAP", "OTHER-PLANE-METAL", "BOTH", "NONE")
EPS_M = 2.0 ** -40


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
        if not isinstance(d[k], ts) or (ts == (int,) and isinstance(d[k], bool)):
            raise EntryRefused("FIELD-TYPE", "%s %s" % (where, k))


def fields(e):
    """R1 on entry.json and every nested object of B, with the enumerations inside them (SCH-R24, R25)."""
    strict(e, FIELDS, "entry.json", "entry_version", 1)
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
    if e["family"] != "3D" or e["state"] not in ("BUILT", "NOT-BUILT") or e["flags"]:
        raise EntryRefused("FIELD-TYPE", "family %r state %r flags %r" % (e["family"], e["state"], e["flags"]))
    if (e["state"] == "NOT-BUILT") != (e["not_built"] is not None):
        raise EntryRefused("FIELD-TYPE", "state %r not_built %r" % (e["state"], e["not_built"]))
    if e["not_built"] is not None and e["not_built"]["cause"] not in CAUSES:
        raise EntryRefused("FIELD-TYPE", "not_built.cause %r" % e["not_built"]["cause"])
    if e["npz_sha256"] is None and e["state"] == "BUILT":
        raise EntryRefused("FIELD-TYPE", "npz_sha256 null")
    lv = e["limit"]["levels_um"]
    if not all(type(h) in (int, float) for h in lv):
        raise EntryRefused("FIELD-TYPE", "limit.levels_um %r" % (lv,))
    if any(a <= b for a, b in zip(lv, lv[1:])) or not all(0 < h < float("inf") for h in lv):
        raise EntryRefused("LEVELS", "limit.levels_um %r" % (lv,))


def member_names(e):
    """F2: the exact member set (a NOT-BUILT entry: the basis only, X1)."""
    names = ["X", "T", "group", "sheet", "V"]
    if e["state"] == "BUILT":
        names += ["Q_s%d_%s" % (i, t) for i in range(e["slots"]) for t in TYPES]
        names += ["QC_s%d_%s" % (i, t) for i in range(e["slots"]) for t in TYPES] + ["C"]
        names += ["seg_s%d" % i for i in range(e["owned_slots"])]
    return names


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
        have = [i.filename[:-4] if i.filename.endswith(".npy") else i.filename for i in info]
        if set(names) - set(have):
            raise EntryRefused("MEMBER-MISSING", str(sorted(set(names) - set(have))))
        if set(have) - set(names) or len(have) != len(set(have)):
            raise EntryRefused("MEMBER-EXTRA", str(sorted(set(have) - set(names)) or "a repeated name"))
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
    want = {"X": (n, 3), "T": (A["T"].shape[0], 3), "group": (n,), "sheet": (n,), "V": (rows, n)}
    for k, a in A.items():
        w = (rows, rows) if k.startswith("Q_s") else (2,) if k.startswith("QC_s") else (2, rows) if k == "C" else \
            (max(a.shape[0], 1), 2, 3) if k.startswith("seg_s") else want[k]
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
    if not all(sg) or not any(0 in s for s in sg):
        raise EntryRefused("NO-SHEET-CONTACT", "components %s of %d" % ([k for k, s in enumerate(sg) if not s], n))
    s0 = set().union(*(s for s in sg if 0 in s))
    if field == "maxwell" and any(not s & s0 for s in sg):
        raise EntryRefused("NO-SHARED-GROUP", "components %s of %d" % ([k for k, s in enumerate(sg) if not s & s0], n))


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
    if np.abs(M @ M.T - np.eye(2)).max() > 1e-12 or f["mirror"] != bool(np.linalg.det(M) < 0):
        raise EntryRefused("FRAME", str(f))
    g, T = A["group"], A["T"]
    if g.min() < -1 or g.max() > G - 1 or T.min() < 0 or T.max() >= len(A["X"]):
        raise EntryRefused("INDEX", "group or T out of range")
    if np.any((g >= 0) != (A["sheet"] > 0)) or A["sheet"].max() > 2:
        raise EntryRefused("SHEET", "sheet against group")
    area = triangles(A["X"], T)[2]
    if area.min() < 1e-14 * np.median(area):
        raise EntryRefused("DEGENERATE", "%d" % int(np.sum(area < 1e-14 * np.median(area))))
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
    for i, t in cells:
        Q, QC = A["Q_s%d_%s" % (i, t)], A["QC_s%d_%s" % (i, t)]
        if np.abs(Q - Q.T).max() > 1e-12 * np.abs(Q).max():
            raise EntryRefused("SYMMETRY", "Q_s%d_%s" % (i, t))
        for c, qc in zip(A["C"], QC):
            if abs(c @ Q @ c - qc) > 1e-9 * abs(qc):
                raise EntryRefused("CHECK", "slot %d %s: %.3e against %.3e" % (i, t, c @ Q @ c, qc))
    if e["slots"] != e["owned_slots"] + 1 or e["owned_slots"] < 1:
        raise EntryRefused("SLOTS", "slots %d owned %d" % (e["slots"], e["owned_slots"]))
    seen = set()
    for i in range(e["owned_slots"]) if cells else []:
        for p, q in A["seg_s%d" % i].tolist():
            s = (min(tuple(p), tuple(q)), max(tuple(p), tuple(q)))
            if s in seen:
                raise EntryRefused("SLOTS", "a segment twice (S2): %s" % (s,))
            seen.add(s)


def stamps(e):
    """R10's part without the index: STAMP (K with K_cause), STAMP-CLASS (the two classes exact)."""
    if e["K"] not in (80, 160) or e["K_cause"] not in K_CAUSES or (e["K"] == 160) != (e["K_cause"] != "NONE"):
        raise EntryRefused("STAMP", "K %r with K_cause %r" % (e["K"], e["K_cause"]))
    if set(e["stamps"]) != STAMPS or set(e["recorded"]) != RECORDED:
        raise EntryRefused("STAMP-CLASS", "stamps %s / recorded %s" % (sorted(set(e["stamps"]) ^ STAMPS),
                                                                    sorted(set(e["recorded"]) ^ RECORDED)))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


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
    stamps(e)
    return A
