# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""idv2-schema round 4: A REFERENCE WRITER AND READER OF THE SCHEMA PAGE (SCHEMA.md, draft 4 = draft 3 + SCH-R19), written from the page
alone; numpy and the standard library only; NOT product code. 'convert' writes five offline entries in the page's form (the
converter of section O: test-only, stamped CONVERTED, a TEST library) into a store of this lane (a re-make is a new serial:
nothing stored is replaced); 'read' runs every check of section R in the page's order and refuses by the first failing check's
name; 'faults' plants the lane's faults on copies, each must be refused by its name. The developer flag of R10's TEST-LIBRARY
(the run configuration's "Developer": true) is read_library's argument; a caller that cannot pass it (the review battery)
sets SCHEMA2_DEVELOPER=1.
    usage: schema2.py STORE SCRATCH OUT.json      (the proof: STORE and SCRATCH inside this lane; SCRATCH emptied at the end)
           schema2.py --base STORE                (the five written afresh into an empty STORE: the review battery's base)"""
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import socket
import sys
import zipfile
import zlib
from datetime import datetime, timezone

import numpy as np

V1 = "/Users/simlap/bedrock-tests/coupon-accuracy-assessment-20260913/v1"
# DRAFT 7e (SCH-R57, SCH-R58; tools/schema2-r12.py): THE ONE MODE COUNT (I3 ModeCount; B ONE-COUNT; R10 MODE-COUNT) and, in a
# version-2 3D entry, THE K RECORD'S BOX in problem (B; R10 K-BOX); a version-1 entry and an index without ModeCount: as before
# SCH-R59 (round 7e's fix session): a duplicated key in any JSON object FIELD-TYPE (C2, no_duplicate_keys); ModeCount 1..255 (I3)
KCAUSE_V2 = "ONE-COUNT"                                    # B (draft 7e; P6-R54 (B)): the only K_cause of a version-2 entry and of its record
PROBLEM_V2_BOX = {"frame_M": list, "frame_O": list, "K_box": list}   # B (draft 7e): the K record's frame and box (the KRecord's names)
K_BOX_FRAME_BAR = 1e-12                                    # R10 K-BOX: H4's bound |M M^T - I| entrywise, reused (its basis H4's)
RULE_VERSION = "10a"                                       # T (draft 7e; P6-R47 Q5): round 19i moves it with the product's constant
MODE_COUNT_MAX = 255                                       # I3 (SCH-R59): ModeCount 1..255, the product's KRecord holds K in eight bits
TYPES, SNAP, EPS_M = ("SA", "MS", "MA"), 1e-6, 2.0 ** -40
# F8 (draft 7d; SCH-R51, SCH-R52, SCH-R54): THE CELL ARRAYS of an entry_version 2 entry (a version-1 entry is read as before: D-ABSENT; F6's two ruled changes aside)
CELL = {"rule": str, "R_um": float, "levels": list, "quadrature": str, "subdivision": str, "routine_version": str, "gate": str}
CELL_WORDS = {"rule": "I7-O1", "subdivision": "red, shortest-diagonal, ties lexicographic"}   # F8 (3): compared (cause CELL)
CELL_LEVELS, CELL_GATES = [2, 3], ("PASS", "G-CELL")      # F8 (3): the rule's levels (cause LEVEL); (4) the builders' gates
CELL_CAUSES = ("G-CELL", "IDENTITY", "PSD", "SHARE", "LEVEL", "CELL")   # F8 (5): the fixed order; the first failing names it
PSD_BAR, LEVEL_BAR = 1e-12, 1e-3                           # F8 (5): basis NONE; NONE beyond 'a tenth of the 1 percent bound'
CELL_BAR_V, CELL_BAR_M_UM = 0.0017, 0.235                  # F8 (5) CELL: PROVISIONAL, BASIS ONE MODEL (3 x the measured)
PROFILE = ("MetalThickness", "OveretchDepth", "SidewallAngle", "TopRoundingRadius", "BottomRoundingRadius")
STAMPS = {"profile", "interface_layers", "substrate_permittivity", "R_um", "length_unit", "t_R", "metal_law", "crack_form",
          "rule_version"}
RECORDED = {"image", "tools", "threads", "platform", "ranks", "mesh_sha256", "inputs_sha256", "metal_definition", "recipe_constants"}
COMMON = {"entry_version": int, "family": str, "kind": str, "key": str, "name": str, "build_serial": int, "supersedes": (str, None),
          "state": str, "flags": list, "not_built": (dict, None), "converted_from": (dict, None), "npz_sha256": (str, None),
          "box": dict, "groups": list, "rep_conductors": list, "K": int, "K_cause": str, "slots": int, "owned_slots": int,
          "limit": dict, "convergence": (dict, None), "stamps": dict, "recorded": dict, "proof": dict, "created_utc": str,
          "rank": (int, None), "box_of": (dict, None), "substrate_side": int}                  # draft 7: rank both families (P6-R4); box_of (I4)
FIELDS = {"3D": dict(COMMON, frame=dict, problem=(dict, None)), "SECTION": dict(COMMON, smp=dict)}   # problem: P6-R8
INDEX = {"Version": int, "MatchingRadius": float, "MatchingTolerance": float, "Fabrication": dict, "MetalLaw": str,
         "CrackForm": str, "RuleVersion": str, "LimitForm": dict, "CurvatureTolerance": (float, None), "Test": bool, "Entries3D": list,
         "Sections": list, "Changes": list}


class Refused(Exception):
    """a refusal by a check of the page; .name is the check's name (section R)."""

    def __init__(self, name, why=""):
        super().__init__("%s: %s" % (name, why))
        self.name = name


def canon(x):
    """C3: a stored coordinate as computed, + 0.0 (no -0.0); never re-snapped."""
    return np.asarray(x, float) + 0.0


def canon_m(M):
    """C3 for a frame matrix: 0.0 within 2^-40 of 0, +-1.0 within 2^-40 of +-1."""
    M = np.array(M, float)
    M[np.abs(M) <= EPS_M] = 0.0
    one = np.abs(np.abs(M) - 1.0) <= EPS_M
    M[one] = np.sign(M[one])
    return M + 0.0


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def dumps(obj):
    """C2."""
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False)


def no_duplicate_keys(where):
    """C2 (SCH-R59): the object_pairs_hook of every reader: a key twice in one JSON object is refused (FIELD-TYPE)."""
    def hook(pairs):
        d = dict(pairs)
        if len(d) != len(pairs):
            raise Refused("FIELD-TYPE", "%s: duplicate key %r" % (where, sorted(k for k in d if [p[0] for p in pairs].count(k) > 1)))
        return d
    return hook


def load_json(path):
    """C2: NaN and Infinity refused (FIELD-TYPE); a duplicated key in any object likewise (SCH-R59); a file that is not
    JSON likewise (never a crash)."""
    def bad(c):
        raise Refused("FIELD-TYPE", "%s: %s" % (path, c))
    try:
        with open(path) as f:
            return json.load(f, parse_constant=bad, object_pairs_hook=no_duplicate_keys(path))
    except (ValueError, UnicodeDecodeError) as x:
        raise Refused("FIELD-TYPE", "%s: not JSON (%s)" % (path, str(x)[:60]))


def strict(d, spec, where, version_key=None, version=None):
    """C4: VERSION first, then FIELD-MISSING, FIELD-EXTRA, FIELD-TYPE (no default, ever)."""
    if not isinstance(d, dict):
        raise Refused("FIELD-TYPE", where)
    if version_key in d and d[version_key] != version:
        raise Refused("VERSION", "%s %s = %r" % (where, version_key, d[version_key]))
    miss, extra = sorted(set(spec) - set(d)), sorted(set(d) - set(spec))
    if miss:
        raise Refused("FIELD-MISSING", "%s %s" % (where, miss))
    if extra:
        raise Refused("FIELD-EXTRA", "%s %s" % (where, extra))
    for k, t in spec.items():
        ts = tuple(type(None) if x is None else x for x in (t if isinstance(t, tuple) else (t,)))
        if not isinstance(d[k], ts) or (isinstance(d[k], bool) and bool not in ts):   # C4: a boolean is never an int (SCH-R36)
            raise Refused("FIELD-TYPE", "%s %s" % (where, k))


# ---------------------------------------------------------------- THE RECORDS (I2, SCH-R19): ONE WRITER, ONE READER
RECORDS_KEPT, RECORDS_KEPT_BELOW, MANIFEST = ("build.json", "convergence.json", "problem.json"), 4096, "manifest.json"
MANIFEST_SPEC = {"records_version": int, "records": list}
RECORD_ROW = {"name": str, "bytes": int, "sha256": str, "stored_bytes": int, "stored_sha256": str}


def stored_name(name, nbytes):
    """I2: the stored file of the record NAME (its path under records/) of NBYTES uncompressed bytes: the three small JSON
    under 4,096 bytes as they are, every other record <name>.gz."""
    return name if name in RECORDS_KEPT and nbytes < RECORDS_KEPT_BELOW else name + ".gz"


def record_stored(name, raw):
    """I2: (stored file name, stored bytes); <name>.gz = gzip.compress(raw, compresslevel=6, mtime=0): no time, no name."""
    sname = stored_name(name, len(raw))
    return sname, raw if sname == name else gzip.compress(raw, compresslevel=6, mtime=0)


def write_records(rdir, items):
    """THE ONE WRITER OF A BUILD'S RECORDS (I2): items [(name, bytes)], one stored file each, then records/manifest.json
    (rows sorted by name); an existing file is refused (C5). Returns the manifest."""
    rows = []
    os.makedirs(rdir, exist_ok=True)
    for name, raw in sorted(items):
        sname, data = record_stored(name, raw)
        path = os.path.join(rdir, sname)
        if name == MANIFEST or os.path.exists(path):
            raise SystemExit("REFUSED-EXISTS " + path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(data)
        rows.append({"name": name, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                     "stored_bytes": len(data), "stored_sha256": hashlib.sha256(data).hexdigest()})
    man = {"records_version": 1, "records": rows}
    with open(os.path.join(rdir, MANIFEST), "w") as f:
        f.write(dumps(man))
    return man


def read_record(bdir, name, man):
    """THE ONE READER OF A RECORD (I2): the uncompressed bytes of the record NAME of the build BDIR (MAN its manifest), or
    Refused RECORD-SHA (listed not once, missing, a byte count or sha256 of the stored or the uncompressed file not as
    listed: the copy's integrity and the record's identity) or RECORD-FORM (SCH-R20: a .gz that does not decompress or whose
    10-byte gzip header is not 1f 8b, method 8, time 0, flags free of extra, name, comment and the reserved bits 5-7).
    The identity is the uncompressed sha256: no re-compression is ever compared (another deflate's valid record is read)."""
    rows = [r for r in man["records"] if r["name"] == name]
    if len(rows) != 1:
        raise Refused("RECORD-SHA", "%s listed %d times" % (name, len(rows)))
    row = rows[0]
    kept = stored_name(name, row["bytes"]) == name
    path = os.path.join(bdir, "records", name if kept else name + ".gz")
    if not os.path.isfile(path):
        raise Refused("RECORD-SHA", "%s missing" % path)
    with open(path, "rb") as f:
        data = f.read()
    if len(data) != row["stored_bytes"] or hashlib.sha256(data).hexdigest() != row["stored_sha256"]:
        raise Refused("RECORD-SHA", "%s: the stored file" % name)
    if not kept and (len(data) < 10 or data[:3] != b"\x1f\x8b\x08" or data[3] & 0xFC or data[4:8] != bytes(4)):
        raise Refused("RECORD-FORM", "%s: the gzip header %s" % (name, data[:10].hex()))
    try:
        raw = data if kept else gzip.decompress(data)
    except (OSError, EOFError, zlib.error) as x:
        raise Refused("RECORD-FORM", "%s: not gzip (%s)" % (name, str(x)[:60]))
    if len(raw) != row["bytes"] or hashlib.sha256(raw).hexdigest() != row["sha256"]:
        raise Refused("RECORD-SHA", "%s: the uncompressed file" % name)
    return raw


def check_records(bdir):
    """I2 on the records/ of the build BDIR: the manifest strict (C4); every other file listed once, in name order
    (RECORD-SHA); every record read by read_record. Returns {name: sha256 of its uncompressed bytes}."""
    rd = os.path.join(bdir, "records")
    man = load_json(os.path.join(rd, MANIFEST))
    strict(man, MANIFEST_SPEC, "records/manifest.json", "records_version", 1)
    for r in man["records"]:
        strict(r, RECORD_ROW, "records/manifest.json row")
    names = [r["name"] for r in man["records"]]
    want = sorted([MANIFEST] + [stored_name(r["name"], r["bytes"]) for r in man["records"]])
    have = sorted(os.path.relpath(os.path.join(p, f), rd) for p, _, fs in os.walk(rd) for f in fs)
    if have != want or names != sorted(set(names)):
        raise Refused("RECORD-SHA", "records/ holds %s; the manifest lists %s" % (sorted(set(have) ^ set(want))[:3], names[:3]))
    return {n: hashlib.sha256(read_record(bdir, n, man)).hexdigest() for n in names}


def check_convergence_record(bdir, e):
    """Q2 (draft 7, P10BC-R38), the record reader's: a BUILT 3D product entry with convergence null holds records/convergence.json
    = {state "NOT-MADE", reason (a non-empty str), ...}; else CONVERGENCE-REASON (the product never opens records/)."""
    if e["family"] != "3D" or e["state"] != "BUILT" or e["converted_from"] is not None or e["convergence"] is not None:
        return
    man = load_json(os.path.join(bdir, "records", MANIFEST))
    rec = json.loads(read_record(bdir, "convergence.json", man), object_pairs_hook=no_duplicate_keys("convergence.json")) \
        if "convergence.json" in [r["name"] for r in man["records"]] else None
    if not (isinstance(rec, dict) and rec.get("state") == "NOT-MADE" and isinstance(rec.get("reason"), str) and rec["reason"].strip()):
        raise Refused("CONVERGENCE-REASON", "convergence null and records/convergence.json %r" % (rec if rec is None else sorted(rec),))


def zero_ok(x):
    """C3 on stored coordinates: no -0.0."""
    x = np.asarray(x, float)
    return not bool(np.any(np.signbit(x) & (x == 0)))


def walls(X, T):
    """3D: (unit normals, centroids, areas) of the stored triangles; 2D (T None): of the closed curve's segments."""
    if T is None:
        d = np.roll(X, -1, axis=0) - X
        ln = np.hypot(d[:, 0], d[:, 1])
        return np.c_[d[:, 1], -d[:, 0]] / np.where(ln > 0, ln, 1)[:, None], X + 0.5 * d, ln
    n = np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]])
    a = np.linalg.norm(n, axis=1)
    return n / np.where(a > 0, a, 1)[:, None], X[T].mean(1), 0.5 * a


def outward(X, T, lo, hi, R):
    """N2 / N3 / N5: c + delta n outside the box and c - delta n inside, per triangle (or segment)."""
    n, c, _ = walls(X, T)
    inside = lambda P: np.all((P > lo) & (P < hi), axis=1)   # noqa: E731
    return ~inside(c + 1e-3 * R * n) & inside(c - 1e-3 * R * n)


def gram(Z, X, T):
    """Z M Z^T on the wall's own P1 mass, never forming M: a triangle of area A gives A / 12 (S S^T + sum_i z_i z_i^T) with
    S = z_0 + z_1 + z_2 (M_loc = A / 12 (1 + delta_ij)); a segment of length l gives l / 6 (S S^T + z_0 z_0^T + z_1 z_1^T)."""
    _, _, w = walls(X, T)
    idx = [np.arange(len(X)), np.roll(np.arange(len(X)), -1)] if T is None else [T[:, 0], T[:, 1], T[:, 2]]
    f = np.sqrt(w / (6.0 if T is None else 12.0))
    parts = [Z[:, i] * f for i in idx]
    S = sum(parts)
    return S @ S.T + sum(p @ p.T for p in parts)


def basis_rows(npz, fam):
    """the basis rows in their stored order: 3D V; a section L then Z (the row order of V)."""
    return npz["V"] if fam == "3D" else np.vstack([npz["L"], npz["Z"]])


def member_names(e):
    """F2: the exact member set of an entry (a NOT-BUILT or a WALL build: the basis only, X1, X4)."""
    s3 = e["family"] == "3D"
    names = ["X", "T", "group", "sheet", "V"] if s3 else ["xy", "s", "group", "L", "Z", "w"]
    if e["state"] == "BUILT":
        names += ["Q_s%d_%s" % (i, t) for i in range(e["slots"]) for t in TYPES]
        names += ["%s_s%d_%s" % (a, i, t) for a in ("QC", "QX") for i in range(e["slots"]) for t in TYPES] + ["C"]   # F4: both
        if s3:
            names += ["seg_s%d" % i for i in range(e["owned_slots"])]
        elif e["box_of"] is not None and e["box_of"]["region"]["cut"] == "OBLIQUE":   # I4, F2: an OBLIQUE section box entry
            names += ["M%d_s0_%s" % (j, t) for j in (0, 1) for t in TYPES]
    if e["state"] == "BUILT" and (e.get("cell") or {}).get("gate") == "PASS":   # F8 (3) (draft 7d): only in version 2
        names += ["%s_s%d" % (a, i) for i in range(e["owned_slots"]) for a in ("D", "DC", "DX", "DB", "VC", "VM", "VR", "MR")]
        names += ["EC"] + (["DM0_s0", "DM1_s0"] if "M0_s0_SA" in names else [])
    return names


def dtype_of(name):
    return "<i4" if name in ("T", "group") else "|u1" if name == "sheet" else "<f8"


CHECK_ROWS_MAX = 256   # F4's precondition (SCH-R47): both sequences have period 256, so rows j and j + 256 weigh alike


def check_weights(n):
    """F4's TWO MODE FORMULAS at the row indices j = 0..n-1, each an integer over 1024 (exact): c0[j] = (-1)^j (256 + 3 ((77 j + 3)
    mod 256)) / 1024; c1[j] = (-1)^(j // 2) (256 + 3 ((141 j + 101) mod 256)) / 1024. A mode row's weights; C itself is check_c."""
    j = np.arange(n, dtype=np.int64)
    c0 = (1 - 2 * (j % 2)) * (256 + 3 * ((77 * j + 3) % 256))
    c1 = (1 - 2 * ((j // 2) % 2)) * (256 + 3 * ((141 * j + 101) % 256))
    return np.vstack([c0, c1]).astype(np.float64) / 1024.0


def check_c(n, lifts):
    """F4's C (SCH-R49) over the n basis rows, the first LIFTS of them lifts (lifts = len(entry.json groups) - 1): a mode row j
    (j >= lifts) check_weights' two formulas at its index j; a LIFT row j weighs 0 or 1, (C[0, j], C[1, j]) = (1, 1), (1, 0),
    (0, 1) for j mod 3 = 0, 1, 2 (one Palace source holds its TerminalAttributes at exactly 1 V, every other terminal at 0)."""
    if not 0 <= lifts <= n:
        raise ValueError("check_c: %d lifts of %d rows" % (lifts, n))
    C = check_weights(n)
    C[:, :lifts] = np.array([[1.0, 1.0, 0.0], [1.0, 0.0, 1.0]])[:, np.arange(lifts) % 3]
    return C


def zip_check(path):
    """R3 ZIP: an end record, no ZIP64 end record (palace::npy reads none: npyarray.cpp:294-296), every member inside the file;
    a damaged archive refuses THAT entry, never a crash. Returns the open ZipFile."""
    size = os.path.getsize(path)
    with open(path, "rb") as f:
        f.seek(max(0, size - 65557))
        tail = f.read()
    k = tail.rfind(b"PK\x05\x06")
    if k < 0 or len(tail) - k < 22:
        raise Refused("ZIP", "no end record")
    if k >= 20 and tail[k - 20:k - 16] == b"PK\x06\x07":
        raise Refused("ZIP", "a ZIP64 end record")
    try:
        z = zipfile.ZipFile(path)
    except (zipfile.BadZipFile, OSError, EOFError, ValueError) as x:
        raise Refused("ZIP", str(x)[:60])
    for i in z.infolist():
        if i.header_offset + 30 + len(i.filename) + i.compress_size > size:
            z.close()
            raise Refused("ZIP", "member %s beyond the file" % i.filename)
    return z


def read_npz(path, e):
    """R3 in the page's order: ZIP, CRC, DEFLATED, MEMBER-MISSING, MEMBER-EXTRA (a repeated name too), NPY-FORMAT, DTYPE, ORDER
    (each over every member before the next); then the arrays."""
    import io
    import zlib
    names, raw = member_names(e), {}
    with zip_check(path) as z:
        info = z.infolist()
        try:
            bad = z.testzip()                                  # every member's CRC-32 and size
        except (zipfile.BadZipFile, zlib.error, OSError, EOFError, ValueError, NotImplementedError) as x:
            raise Refused("CRC", str(x)[:60])
        if bad is not None:
            raise Refused("CRC", bad)
        for i in info:
            if i.compress_type != zipfile.ZIP_STORED:
                raise Refused("DEFLATED", i.filename)
        have = [i.filename for i in info]                  # F1: names '<array>.npy' EXACTLY; any other keeps its full name
        want = [n + ".npy" for n in names]
        if sorted(set(want) - set(have)):
            raise Refused("MEMBER-MISSING", str(sorted(set(want) - set(have))))
        if sorted(set(have) - set(want)) or len(have) != len(set(have)):
            raise Refused("MEMBER-EXTRA", str(sorted(set(have) - set(want)) or "a repeated name"))
        for n in names:
            raw[n] = z.read(n + ".npy")
    heads = {}
    for n in names:                                            # NPY-FORMAT over every member
        f = io.BytesIO(raw[n])
        try:
            if np.lib.format.read_magic(f) != (1, 0):
                raise ValueError("not NPY 1.0")
            heads[n] = np.lib.format.read_array_header_1_0(f)
        except ValueError as x:
            raise Refused("NPY-FORMAT", "%s: %s" % (n, x))
    for n in names:                                            # then DTYPE, then ORDER
        if heads[n][2].str != dtype_of(n):
            raise Refused("DTYPE", "%s is %s" % (n, heads[n][2].str))
    for n in names:
        if heads[n][1]:
            raise Refused("ORDER", n)
    try:
        return {n: np.lib.format.read_array(io.BytesIO(raw[n]), allow_pickle=False) for n in names}
    except ValueError as x:
        raise Refused("NPY-FORMAT", str(x)[:60])


def cell_shape(k, rows, s3):
    """F2's shapes of F8's members (draft 7d), or None for every other member."""
    d = 3 if s3 else 2
    return {"D": (rows, rows), "DM0": (rows, rows), "DM1": (rows, rows), "DC": (2,), "DB": (2,), "EC": (2,), "DX": (2, rows),
            "VC": (1,), "VR": (1,), "VM": (d,), "MR": (d,)}.get(k.split("_s")[0])


def check_shapes(e, A):
    """R3: SHAPE over every member (a Q of side rows + 2 is named CHECK-IN-Q), then NONFINITE over every member."""
    G, K, s3 = len(e["groups"]), e["K"], e["family"] == "3D"
    rows = G - 1 + K
    lead = lambda a: a.shape[0] if a.ndim else -1          # noqa: E731  (a 0-d member fails SHAPE, never a crash)
    n = lead(A["X"] if s3 else A["xy"])
    want = {"X": (n, 3), "T": (lead(A["T"]), 3), "group": (n,), "sheet": (n,), "V": (rows, n)} if s3 else \
        {"xy": (n, 2), "s": (n,), "group": (n,), "L": (G - 1, n), "Z": (K, n), "w": (K,)}
    for k, a in A.items():
        w = cell_shape(k, rows, s3) or ((rows, rows) if k.startswith(("Q_s", "M0_s", "M1_s")) else (2,) if k.startswith("QC_s") else (2, rows) if k == "C" or
                                        k.startswith("QX_s") else (max(lead(a), 1), 2, 3) if k.startswith("seg_s") else want[k])
        if a.shape != w:
            q = k.startswith("Q_s") and a.shape == (rows + 2, rows + 2)
            raise Refused("CHECK-IN-Q" if q else "SHAPE", "%s %s, want %s" % (k, a.shape, w))
    for k, a in A.items():
        if a.dtype.kind == "f" and not np.all(np.isfinite(a)):
            raise Refused("NONFINITE", k)


def check_geometry(e, A, R):
    """R4 ZERO, FRAME; R5 INDEX, SHEET, DEGENERATE, GROUPS; R6 NORMAL-INWARD; R7 NO-CONTACT (3D)."""
    s3, G = e["family"] == "3D", len(e["groups"])
    lo, hi = np.array(e["box"]["lo"], float), np.array(e["box"]["hi"], float)
    coords = [A["X"] if s3 else A["xy"], lo, hi] + [a for k, a in A.items() if k.startswith("seg_s")]
    if s3:
        f = e["frame"]
        M = np.array(f["M"], float)
        coords += [np.array(f["O"], float), np.array([f["z0"]], float)]
        if M.shape != (2, 2) or np.shape(f["O"]) != (2,):
            raise Refused("FRAME", "M or O of the wrong shape")
        if not np.array_equal(canon_m(M).view(np.uint64), M.view(np.uint64)):
            raise Refused("ZERO", "frame M %s" % M.tolist())
    if not all(zero_ok(c) for c in coords):
        raise Refused("ZERO", "a stored coordinate is not canonical")
    if s3 and (np.abs(M @ M.T - np.eye(2)).max() > 1e-12 or f["mirror"] != bool(np.linalg.det(M) < 0)):
        raise Refused("FRAME", str(f))
    g = A["group"]
    if g.size and (g.min() < -1 or g.max() > G - 1) or (s3 and A["T"].size and (A["T"].min() < 0 or A["T"].max() >= len(A["X"]))):
        raise Refused("INDEX", "group or T out of range")
    if s3 and (np.any((g >= 0) != (A["sheet"] > 0)) or A["sheet"].max() > 2):
        raise Refused("SHEET", "sheet against group")
    X, T = (A["X"], A["T"]) if s3 else (A["xy"], None)
    area = walls(X, T)[2]
    if area.size == 0 or area.min() < 1e-14 * np.median(area):        # no triangle (or knot segment) at all: DEGENERATE (Z5 (ddd))
        raise Refused("DEGENERATE", "%d of %d" % (int(np.sum(area < 1e-14 * np.median(area))) if area.size else 0, area.size))
    if s3:
        check_topology(A)                                                  # N6 (P7M-R19), after DEGENERATE
    kinds = [g["kind"] for g in e["groups"]]
    if [g["group"] for g in e["groups"]] != list(range(G)) or ("GROUND" in kinds and kinds[0] != "GROUND"):
        raise Refused("GROUPS", "groups %s kinds %s (G2)" % ([g["group"] for g in e["groups"]], kinds))
    if not outward(X, T, lo, hi, R).all():
        raise Refused("NORMAL-INWARD", "%d of %d" % (int((~outward(X, T, lo, hi, R)).sum()), len(area)))
    if s3 and set(range(G)) - set(np.unique(g[g >= 0]).tolist()):
        raise Refused("NO-CONTACT", "groups %s" % sorted(set(range(G)) - set(np.unique(g[g >= 0]).tolist())))


def check_topology(A):
    """N6 (3D): THE WALL IS A SURFACE: no two triangles hold the same three vertices, no edge is held by more than two
    triangles, every vertex lies in a triangle (exact counts; TOPOLOGY)."""
    T = A["T"].astype(np.int64)
    per_edge = np.unique(np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1), axis=0, return_counts=True)[1]
    rep, lone = len(T) - len(np.unique(np.sort(T, axis=1), axis=0)), len(A["X"]) - len(np.unique(T.ravel()))
    if rep or per_edge.max() > 2 or lone:
        raise Refused("TOPOLOGY", "%d repeated, %d edges on more than two, %d vertices in none" % (rep, int((per_edge > 2).sum()), lone))


def check_wall(A, field="electrostatic", foot=None):
    """SCH-R26 as ruled by P7-R31, the anchor rule of SCH-R29 (3D): the wall's components by its triangles. NO-SHEET-CONTACT
    (every run): a component with no SHEET contact, or none with a SHEET contact of group 0. A component is ANCHORED when it holds
    a SHEET contact of a group that has a SHEET contact (for a Maxwell field, or a FAR-FACE contact whose foot passes foot(v):
    P7M-R22; foot None = the guard read where placed) on a component holding a group-0 SHEET contact (group 0 among them; one
    step, order-free). NO-SHARED-GROUP (a Maxwell field only): a component not anchored; in the electrostatic reading such an
    entry is served and the fact returned (a list of words)."""
    if field not in ("electrostatic", "maxwell"):
        raise SystemExit("REFUSED-INPUT field kind %r" % field)
    T, g, sh = A["T"], A["group"], A["sheet"]
    lab = np.arange(len(A["X"]))
    while True:                                             # each vertex: the least vertex index of its component
        new = lab.copy()
        np.minimum.at(new, T.ravel(), np.repeat(lab[T].min(1), 3))
        new = new[new]
        if np.array_equal(new, lab):
            break
        lab = new
    roots = np.unique(lab)
    sg = [set(g[(lab == k) & (sh == 1)].tolist()) for k in roots]
    ref = [i for i, s in enumerate(sg) if 0 in s]
    ff = sorted(set(g[sh == 2].tolist()) - set(g[sh == 1].tolist()))   # G6 (draft 7): a group with FAR-FACE contacts only
    if not ref or not all(sg) or ff:
        raise Refused("NO-SHEET-CONTACT", "components %s of %d; far-face-only groups %s" % ([i for i, s in enumerate(sg) if not s],
                                                                                         len(sg), ff))
    s0 = set().union(*(sg[i] for i in ref))                  # SCH-R29: the groups with a SHEET contact on a group-0 component
    ok = np.ones(len(g), bool) if foot is None else np.isin(np.arange(len(g)), [v for v in np.flatnonzero(sh == 2) if foot(v)])
    s0 |= set().union(*(set(g[(lab == roots[i]) & (sh == 2) & ok].tolist()) for i in ref)) if field == "maxwell" else set()
    apart = [i for i, s in enumerate(sg) if not s & s0]      # P7M-R22: a FAR-FACE contact on a group-0 component anchors (Maxwell)
    if apart and field == "maxwell":
        raise Refused("NO-SHARED-GROUP", "components %s of %d" % (apart, len(sg)))
    s1 = set().union(*(sg[i] for i in ref))
    via = [i for i, s in enumerate(sg) if not s & s1] if field == "maxwell" else []
    if via:                                                  # anchored through a far face only: its guard read where placed
        return ["FAR-FACE ANCHOR (Maxwell): components %s of %d, the foot's guard %s" % (via, len(sg), "read" if foot else "at placement")]
    return ["NO-SHARED-GROUP served (electrostatic): components %s of %d" % (apart, len(sg))] if apart else []


def check_slots(e):
    """R9 SLOTS from entry.json alone (SCH-R45: a build without entry.npz is checked too): S1's counts (3D: slots = owned_slots
    + 1, owned_slots >= 1; a section 1 / 1); a NOT-BUILT 0 / 0 or S1's; cause OWNERSHIP and the entry with no box 0 / 0 only."""
    s3, n, o, nb = e["family"] == "3D", e["slots"], e["owned_slots"], e["state"] == "NOT-BUILT"
    s1 = o >= 1 and n == (o + 1 if s3 else 1) and (s3 or o == 1)
    zero_only = nb and (e["not_built"]["cause"] == "OWNERSHIP" or e["box"]["lo"] == [])
    if not ((n, o) == (0, 0) if zero_only else s1 or (nb and (n, o) == (0, 0))):
        raise Refused("SLOTS", "slots %d owned %d (%s%s)" % (n, o, e["state"], ", 0 / 0 only" if zero_only else ""))


def check_basis(e, A):
    """R8 BASIS, ORTHONORMAL; R9 SYMMETRY, CHECK, SLOTS."""
    s3, G, K = e["family"] == "3D", len(e["groups"]), e["K"]
    B, g = basis_rows(A, e["family"]), A["group"]
    for k in range(1, G):
        if not (np.all(B[k - 1, g == k] == 1.0) and np.all(B[k - 1, (g >= 0) & (g != k)] == 0.0)):
            raise Refused("BASIS", "lift of group %d" % k)
    if np.any(B[G - 1:, g >= 0] != 0.0):
        raise Refused("BASIS", "a mode is not 0 on a contact")
    Zm = B[G - 1:]
    Gm = gram(Zm, A["X"], A["T"]) if s3 else gram(Zm, A["xy"], None)
    if np.abs(Gm - np.eye(K)).max() > 1e-10:
        raise Refused("ORTHONORMAL", "%.2e" % np.abs(Gm - np.eye(K)).max())
    built = e["state"] == "BUILT"
    if built and G - 1 + K > CHECK_ROWS_MAX:                   # F4's precondition (SCH-R47): no BUILT entry above it
        raise Refused("CHECK", "%d basis rows: above F4's %d (the writer stores it NOT-BUILT, CHECK-ROWS)" % (G - 1 + K, CHECK_ROWS_MAX))
    cells = [(i, t) for i in range(e["slots"]) for t in TYPES] if built else []
    for i, t in cells:
        Q = A["Q_s%d_%s" % (i, t)]
        if np.abs(Q - Q.T).max() > 1e-12 * np.abs(Q).max():
            raise Refused("SYMMETRY", "Q_s%d_%s" % (i, t))
    for m in [k for k in A if k.startswith(("M0_s", "M1_s"))]:     # I4: a section box entry's moments, as Q (R9)
        if np.abs(A[m] - A[m].T).max() > 1e-12 * np.abs(A[m]).max():
            raise Refused("SYMMETRY", m)
    for i, t in cells:                                         # R9 CHECK (F4; both families, P10BC-R62)
        Q, QC, QX = A["Q_s%d_%s" % (i, t)], A["QC_s%d_%s" % (i, t)], A["QX_s%d_%s" % (i, t)]
        for c, qc in zip(A["C"], QC):
            if abs(c @ Q @ c - qc) > 1e-9 * abs(qc):
                raise Refused("CHECK", "slot %d %s: %.3e against %.3e" % (i, t, c @ Q @ c, qc))
        if e["converted_from"] is None and not np.array_equal(A["C"].view(np.uint64), check_c(len(Q), G - 1).view(np.uint64)):
            raise Refused("CHECK", "C is not F4's form for %d lifts (bit for bit)" % (G - 1))
        over = np.abs(QX - A["C"] @ Q) - 1e-9 * np.sqrt(np.abs(QC)[:, None] * np.abs(np.diag(Q))[None, :])
        if (over > 0).any():                                   # F4's bar: 1e-9 sqrt(|QC[k]| |Q_jj|) per cross term
            k, j = np.unravel_index(np.argmax(over), over.shape)
            raise Refused("CHECK", "slot %d %s: the cross term QX[%d, %d] beyond F4's bar" % (i, t, k, j))
    check_slots(e)                                             # R9 SLOTS (SCH-R45)
    seen = set()                                               # S2: the DISTINCT pieces, no segment twice
    for i in range(e["owned_slots"]) if s3 and built else []:
        for p, q in A["seg_s%d" % i].tolist():
            s = (min(tuple(p), tuple(q)), max(tuple(p), tuple(q)))
            if s in seen:
                raise Refused("SLOTS", "a segment twice (S2): %s" % (s,))
            seen.add(s)


def check_k_box(p):
    """R10 K-BOX (draft 7e; SCH-R57 (2)): a version-2 3D entry's K record's box (problem.frame_M, frame_O, K_box, K_grow): every
    number and the four corners O + (x, y) M finite, x0 < x1, y0 < y1, |M M^T - I| <= H4's 1e-12 entrywise, K_grow > 0."""
    M, O, b = np.array(p["frame_M"], float), np.array(p["frame_O"], float), np.array(p["K_box"], float)
    with np.errstate(all="ignore"):
        corners = O + np.array([[x, y] for x in b[:2] for y in b[2:]]) @ M
        dev = np.abs(M @ M.T - np.eye(2)).max()
    if not (np.isfinite(np.r_[M.ravel(), O, b, corners.ravel(), p["K_grow"]]).all() and b[0] < b[1] and b[2] < b[3]
            and dev <= K_BOX_FRAME_BAR and p["K_grow"] > 0.0):
        raise Refused("K-BOX", "frame_M %r frame_O %r K_box %r K_grow %r (|M M^T - I| %.3g)" % (
            p["frame_M"], p["frame_O"], p["K_box"], p["K_grow"], dev))


def check_stamps(e, idx, item, fam, twice=False):
    """R10 in the page's order: STAMP (T1 against the index, exact; K with K_cause), K-RECORD (the stored K at least its record's),
    STAMP-CLASS (the two classes exact),
    CONVERTED and SERVED (the library's Test, I3), LISTING (the entry against its index row)."""
    fab, s = idx["Fabrication"], e["stamps"]
    want = {"profile": {k: fab[k] for k in PROFILE}, "interface_layers": fab["InterfaceLayers"],
            "substrate_permittivity": fab["SubstratePermittivity"], "R_um": idx["MatchingRadius"],
            "length_unit": fab["LengthUnit"], "t_R": idx["MatchingTolerance"], "metal_law": idx["MetalLaw"],
            "crack_form": idx["CrackForm"], "rule_version": idx["RuleVersion"]}
    for k, v in want.items():
        if k not in s or s[k] != v:
            raise Refused("STAMP", "%s: %r against the index's %r" % (k, s.get(k, "missing"), v))
    if {k: e["limit"][k] for k in ("form", "exponents")} != idx["LimitForm"]:
        raise Refused("STAMP", "limit %r" % e["limit"])
    ver2, mc = e["entry_version"] == 2, idx.get("ModeCount")    # draft 7e: the version-2 domain, the library's one count
    if not k_domain_ok(e["K"], e["K_cause"], ver2):
        raise Refused("STAMP", "K %r with K_cause %r" % (e["K"], e["K_cause"]))
    rec = (e["problem"] if e["family"] == "3D" else e["smp"]) if e["converted_from"] is None else {"K": 0, "K_cause": "", "K_grow": 0.0}
    if ver2 and (mc is None or e["K"] != mc or (e["converted_from"] is None and isinstance(rec, dict) and
                                                type(rec.get("K")) is int and rec["K"] != mc)):   # a converted entry: no record
        raise Refused("MODE-COUNT", "K %r, its record's %r, the index's ModeCount %r (I3)" % (
            e["K"], rec.get("K") if isinstance(rec, dict) else None, mc))
    if not (isinstance(rec, dict) and type(rec.get("K")) is int and isinstance(rec.get("K_cause"), str) and
            type(rec.get("K_grow")) is float and e["K"] >= rec["K"]):     # P6-R28: at least the record's K; no record: K-RECORD
        raise Refused("K-RECORD", "the stored K %d against its record %r" % (e["K"], {k: rec.get(k) for k in ("K", "K_cause", "K_grow")}
                                                                         if isinstance(rec, dict) else None))
    if ver2 and e["family"] == "3D" and isinstance(rec, dict) and "K_box" in rec:
        check_k_box(rec)                                        # R10 K-BOX (draft 7e): the K record's box
    if set(e["stamps"]) != STAMPS or set(e["recorded"]) != RECORDED:
        raise Refused("STAMP-CLASS", "stamps %s / recorded %s" % (sorted(set(e["stamps"]) ^ STAMPS),
                                                               sorted(set(e["recorded"]) ^ RECORDED)))
    conv = e["converted_from"] is not None
    if conv != idx["Test"]:                                    # SCH-R16: a product library holds no converted build
        raise Refused("CONVERTED", "%s build in a %s library" % ("a converted" if conv else "a product",
                                                              "test" if idx["Test"] else "product"))
    if idx["Test"] and item["served"]:
        raise Refused("SERVED", "a served build in a test library")
    m, row = re.fullmatch(r".*/b(\d{4})", e["name"]), ("kind", e["kind"]) if fam == "3D" else ("rank", e.get("rank"))
    if twice or e["name"] != item["name"] or e["family"] != fam or e["key"] != item["key"] or e["state"] != item["state"] \
            or item[row[0]] != row[1] or item["rank"] != e["rank"] or not m or int(m.group(1)) != e["build_serial"]:
        raise Refused("LISTING", "%s%s" % (item["name"], " listed twice" if twice else " against its row"))


CAUSES = ("MESH-GATE", "CONTENT", "CONDUCTORS", "CONVERGENCE", "CAP", "PROFILE", "LEG", "OWNERSHIP")   # X2 (OWNERSHIP: P10BC-R57)


PROBLEM = {"readings": list, "frames": list, "K": int, "K_cause": str, "K_grow": float}  # B's problem (P6-R8): strict top level
REGION = {"3D": {"lo": list, "hi": list, "M": list}, "SECTION": {"cut": str, "interval": list, "inside": int, "z": (list, None)}}  # I4


KCAUSES = ("NONE", "JUNCTION-GAP", "OTHER-PLANE-METAL", "BOTH", "UNDECIDED")   # B (SCH-R36; P6 note 7.6 (c): UNDECIDED)


def k_domain_ok(K, cause, ver2=False):
    """B: a version-1 entry: K 80 or 160, K_cause one of KCAUSES, 160 iff the cause is not NONE; a version-2 entry (draft 7e):
    K an int > 0 (its value against ModeCount: MODE-COUNT) and K_cause ONE-COUNT; the stored K and its record alike."""
    if ver2:
        return type(K) is int and K > 0 and cause == KCAUSE_V2
    return type(K) is int and K in (80, 160) and cause in KCAUSES and (K == 160) == (cause != "NONE")


def frame_form_ok(O, M):
    """B (SCH-R36): a reading frame: O float[2], M float[2][2] passing H4 (1e-12) and C3 (the canonical zero)."""
    if not (isinstance(O, list) and len(O) == 2 and all(type(v) is float for v in O) and isinstance(M, list) and len(M) == 2
            and all(isinstance(r, list) and len(r) == 2 and all(type(v) is float for v in r) for r in M)):
        return False
    m = np.array(M, float)
    return bool(np.array_equal(canon_m(m).view(np.uint64), m.view(np.uint64)) and zero_ok(O) and
                np.abs(m @ m.T - np.eye(2)).max() <= 1e-12)


def nested7(e):
    """draft 7's nested objects (R1): frame.substrate_side -1 or +1; problem's readings (objects), frames and members rows;
    box_of's region by family; a BUILT section that is not converted carries its convergence record (B, P10BC-R38)."""
    if e["substrate_side"] not in (-1, 1):
        raise Refused("FIELD-TYPE", "substrate_side %r" % (e["substrate_side"],))
    p = e["problem"] if e["family"] == "3D" else None
    if p is not None and not all(isinstance(r, dict) for r in p["readings"]):
        raise Refused("FIELD-TYPE", "problem.readings: an object each")
    for i, r in enumerate(p["frames"] if p else []):
        strict(r, {"O": list, "M": list}, "problem.frames[%d]" % i)
        if not frame_form_ok(r["O"], r["M"]):                     # B (SCH-R36): the shapes, H4 and C3
            raise Refused("FIELD-TYPE", "problem.frames[%d] %r" % (i, r))
    if p is not None and len(p["frames"]) != len(p["readings"]):
        raise Refused("FIELD-TYPE", "problem: %d frames, %d readings" % (len(p["frames"]), len(p["readings"])))
    rec = p if e["family"] == "3D" else e["smp"] if isinstance(e["smp"], dict) else None
    if rec is not None and type(rec.get("K")) is int and isinstance(rec.get("K_cause"), str) and \
            not k_domain_ok(rec["K"], rec["K_cause"], e["entry_version"] == 2):   # B (SCH-R36; draft 7e): the K record's domain
        raise Refused("FIELD-TYPE", "the K record: K %r, K_cause %r" % (rec["K"], rec["K_cause"]))
    flat = lambda v, n: isinstance(v, list) and len(v) == n and all(type(x) is float for x in v)   # noqa: E731
    if p is not None and e["entry_version"] == 2 and not (flat(p["frame_O"], 2) and flat(p["K_box"], 4) and isinstance(
            p["frame_M"], list) and len(p["frame_M"]) == 2 and all(flat(r, 2) for r in p["frame_M"])):   # B (draft 7e): the shapes
        raise Refused("FIELD-TYPE", "problem: the K record's box %r" % ({k: p[k] for k in PROBLEM_V2_BOX},))
    if e["box_of"] is not None:
        strict(e["box_of"]["region"], REGION[e["family"]], "box_of.region")
        if e["family"] == "SECTION" and (e["box_of"]["region"]["inside"] not in (-1, 1) or
                                         e["box_of"]["region"]["cut"] not in ("ALONG", "OBLIQUE")):
            raise Refused("FIELD-TYPE", "box_of.region.inside %r" % (e["box_of"]["region"]["inside"],))
    if e["family"] == "SECTION" and e["state"] == "BUILT" and e["converted_from"] is None and e["convergence"] is None:
        raise Refused("FIELD-TYPE", "a BUILT section without its convergence record (B; P10BC-R38)")


def nested(e):
    """R1 on every nested object of B (C4), and the enumerations inside them."""
    sub = [("box", {"lo": list, "hi": list}), ("limit", {"form": str, "levels_um": list, "exponents": (dict, None)}),
           ("proof", {"builder_source_sha256": str, "trace_tool": str, "trace_manifest": dict})]
    sub += [("frame", {"O": list, "M": list, "mirror": bool, "z0": float})] if e["family"] == "3D" else []
    opt = [("not_built", {"cause": str, "chain": list, "end_words": dict, "node_h": float}),
           ("converted_from", {"lane_path": str, "sha256": str}), ("convergence", {"eps_conv": float, "r_bar": float, "types": dict}),
           ("box_of", {"parent": str, "region": dict, "region_sha256": str, "declared": dict})]   # I4; declared: SCH-R37
    opt += [("problem", dict(PROBLEM, **PROBLEM_V2_BOX) if e["entry_version"] == 2 else PROBLEM)] if e["family"] == "3D" else []   # draft 7e
    for k, spec in sub + [(k, sp) for k, sp in opt if e[k] is not None]:
        strict(e[k], spec, k)
    nested7(e)
    for i, g in enumerate(e["groups"]):
        strict(g, {"group": int, "kind": str, "served": bool, "sheets": list}, "groups[%d]" % i)
        if g["kind"] not in ("GROUND", "OWN", "OTHER"):
            raise Refused("FIELD-TYPE", "groups[%d].kind %r" % (i, g["kind"]))
    sec = e["family"] == "SECTION"
    if e["state"] not in (("BUILT", "NOT-BUILT", "WALL") if sec else ("BUILT", "NOT-BUILT")) or \
            not (set(e["flags"]) <= {"CLIPPED-BOX"} if sec else e["flags"] in ([], ["JUNCTION-GAP"])):   # B; draft 7d: SCH-R53
        raise Refused("FIELD-TYPE", "state %r flags %r" % (e["state"], e["flags"]))
    if (e["state"] == "NOT-BUILT") != (e["not_built"] is not None):  # SCH-R25: filled iff NOT-BUILT
        raise Refused("FIELD-TYPE", "state %r not_built %r" % (e["state"], e["not_built"]))
    if e["not_built"] is not None and e["not_built"]["cause"] not in CAUSES:
        raise Refused("FIELD-TYPE", "not_built.cause %r" % e["not_built"]["cause"])
    b, d = e["box"], 3 if e["family"] == "3D" else 2           # B, X1 (SCH-R45): d numbers a side, or empty on both sides
    empty = b["lo"] == [] and b["hi"] == []
    if not (empty and e["state"] == "NOT-BUILT" and e["npz_sha256"] is None) and not \
            (len(b["lo"]) == len(b["hi"]) == d and all(type(v) in (int, float) for v in b["lo"] + b["hi"])):
        raise Refused("FIELD-TYPE", "box %r in a %s build (empty on both sides: a NOT-BUILT, npz_sha256 null)" % (b, e["state"]))
    lv = e["limit"]["levels_um"]
    if not all(type(h) in (int, float) for h in lv):
        raise Refused("FIELD-TYPE", "limit.levels_um %r" % (lv,))
    if not lv and e["converted_from"] is None and e["state"] != "NOT-BUILT":   # B (SCH-R45): a NOT-BUILT's = the levels meshed
        raise Refused("LEVELS", "limit.levels_um [] in a %s entry not converted" % e["state"])
    if any(a <= b for a, b in zip(lv, lv[1:])) or not all(0 < h < float("inf") for h in lv):  # SCH-R24, R25
        raise Refused("LEVELS", "limit.levels_um %r" % (lv,))
    if empty and lv:                                           # SCH-R51 (6), THE OWED ITEM: X1's empty form holds no level
        raise Refused("LEVELS", "limit.levels_um %r in X1's empty form (no box)" % (lv,))
    if "cell" in e:                                            # entry_version 2 only (F6; in 1 FIELD-EXTRA by R1)
        nested_cell(e)


def nested_cell(e):
    """F8 (3), R1 on entry.json cell (draft 7d): strict (C4); levels a list of int; the gate one of its two words; an object only in
    a BUILT entry (a NOT-BUILT or WALL entry holds no response: null). Its VALUES are F8 (5)'s (cell_state), never a refusal."""
    c = e["cell"]
    if c is not None:
        strict(c, CELL, "cell")
        if e["state"] != "BUILT" or c["gate"] not in CELL_GATES or not all(type(x) is int for x in c["levels"]):
            raise Refused("FIELD-TYPE", "cell (gate %r, levels %r) in a %s entry" % (c["gate"], c["levels"], e["state"]))

def canon_digest(obj):
    """OP1's canonical key JSON: sha256 of json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)."""
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")).hexdigest()


def key_of(e):
    """B, I4: the key an entry must carry; None where the page checks none (a converted 3D entry's null problem; a section's
    SMP sha, made by smp.py)."""
    s3, b = e["family"] == "3D", e["box_of"]
    owner = (e["problem"]["readings"] if e["problem"] is not None else None) if s3 else e["smp"]
    if b is not None and owner is not None:
        return canon_digest({"parent": b["parent"], "region_sha256": b["region_sha256"], "readings" if s3 else "smp": owner})
    return canon_digest(owner) if s3 and owner is not None else None


def check_box(e, idx):
    """I4's conditions (BOX): the parent listed once in the same list, BUILT, ranked (not itself built for a box), and a 3D box
    entry holding its owner's problem; the region cuts the model box (3D: the interiors meet by the separating-axis test on the
    plan axes of both and on z, and not all box corners lie in the region's closure; a section: x0 < x1 inside the 2D box's x range,
    z null or meeting its y range). Exact comparisons (the region's M: H4's 1e-12)."""
    b, s3 = e["box_of"], e["family"] == "3D"
    par = [r for r in idx["Entries3D" if s3 else "Sections"] if r["name"] == b["parent"]]
    lo, hi, g = np.array(e["box"]["lo"], float), np.array(e["box"]["hi"], float), b["region"]
    if len(par) != 1 or par[0]["state"] != "BUILT" or par[0]["rank"] is None or (s3 and e["problem"] is None) or \
            (not idx["Test"] and not par[0]["served"]):            # SCH-R36 m1: the owner's SERVED entry (a product library)
        raise Refused("BOX", "parent %s" % b["parent"])
    if not s3:
        x, z = g["interval"], g["z"]
        if not (len(x) == 2 and lo[0] <= x[0] <= x[1] <= hi[0] and (x[0] < x[1]) == (g["cut"] == "OBLIQUE") and (z is None or (len(z) == 2 and max(z[0], lo[1]) < min(z[1], hi[1])))):
            raise Refused("BOX", "region %s against the 2D box" % g)
        return
    rl, rh, M = np.array(g["lo"], float), np.array(g["hi"], float), np.array(g["M"], float)
    ok = rl.shape == rh.shape == (3,) and M.shape == (2, 2) and np.abs(M @ M.T - np.eye(2)).max() <= 1e-12 and \
        max(rl[2], lo[2]) < min(rh[2], hi[2])
    if ok:
        bc = np.array([[x, y] for x in (lo[0], hi[0]) for y in (lo[1], hi[1])])          # the model box's plan corners
        rc = np.array([[u, v] for u in (rl[0], rh[0]) for v in (rl[1], rh[1])]) @ M       # the region's, in the build frame
        ok = all(max((bc @ a).min(), (rc @ a).min()) < min((bc @ a).max(), (rc @ a).max()) for a in np.vstack([np.eye(2), M]))
        q = bc @ M.T
        ok = ok and not (np.all((q >= rl[:2]) & (q <= rh[:2])) and rl[2] <= lo[2] and hi[2] <= rh[2])
    if not ok:
        raise Refused("BOX", "region %s does not cut the model box" % g)


def check_json7(e, idx):
    """R11 in the page's order (JSON-level): KEY (made and checked by the Python tools only: SCH-R31; the product computes no
    digest), BOX, RANK (the entry's half; the index's in read_library)."""
    k = key_of(e)
    if k is not None and e["key"] != k:
        raise Refused("KEY", "key %s against the digest %s of its problem" % (e["key"][:16], k[:16]))
    if e["box_of"] is not None and e["box_of"]["region_sha256"] != canon_digest(e["box_of"]["declared"]):
        raise Refused("KEY", "box_of.region_sha256 is not the digest of its declared Region (I4; SCH-R37)")
    if e["box_of"] is not None:
        check_box(e, idx)
    if (e["rank"] is None) != (e["box_of"] is not None) or isinstance(e["rank"], bool):
        raise Refused("RANK", "rank %r with box_of %s" % (e["rank"], "set" if e["box_of"] is not None else "null"))


def json_equal(a, b):
    """C2 (SCH-R33): equal AS JSON VALUES: every number as the binary64 it parses to (IEEE ==), arrays in order, objects by
    their key sets and values; a boolean, a string and null only equal their own kind; never as bytes."""
    if any(isinstance(v, (bool, str)) or v is None for v in (a, b)):
        return type(a) is type(b) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return float(a) == float(b)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(json_equal(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(json_equal(a[k], b[k]) for k in a)
    return False


BOX_PLACED_TOL_UM = 1e-6   # I4 (SCH-R37): F2 / N2's coordinate tolerance, used for placed offsets: PROVISIONAL (Z2 (5))


def find_box(entries, parent, problem, declared):
    """I4 (SCH-R33, SCH-R37): the run's lookup of a box entry among the SERVED box entries' entry.json (ENTRIES): the parent
    equal, the owner's problem (3D: problem; a section: smp) and declared equal AS JSON VALUES. Returns the entries found."""
    return [x for x in entries if x["box_of"] is not None and x["box_of"]["parent"] == parent and
            json_equal(x["problem"] if x["family"] == "3D" else x["smp"], problem) and
            json_equal(x["box_of"]["declared"], declared)]


def box_region_ok(region, declared, M_p, O_p, s_z, z_m, z0, tol=BOX_PLACED_TOL_UM):
    """I4 (SCH-R37): THE GEOMETRY CHECK after a 3D box entry is found: the declared box (the tool's stand-in form {lo, hi}
    float[3], device um: P4's form is provisional) mapped into the owner's build frame by the owner's placement (H2: M_p, O_p,
    s_z, the member's sheet z_m, the entry's z0) equals the stored region: M = M_p^T within H4's 1e-12, lo and hi within tol
    um. False: that owner's in-box part is RAW, reason BOX, counted (never a refusal of the entry)."""
    L, H, Mp, Op = (np.array(v, float) for v in (declared["lo"], declared["hi"], M_p, O_p))
    zl, zh = sorted((z0 + s_z * (L[2] - z_m), z0 + s_z * (H[2] - z_m)))
    lo, hi = np.r_[L[:2] - Op, zl], np.r_[H[:2] - Op, zh]
    return bool(np.abs(np.array(region["M"], float) - Mp.T).max() <= 1e-12 and
                np.abs(np.array(region["lo"], float) - lo).max() <= tol and np.abs(np.array(region["hi"], float) - hi).max() <= tol)


PROBLEM_FILE = {"problem_version": int, "kind": str, "key_digest": str, "t_R": float, "R": float, "O": list, "chord": list,
                "S": list, "z0": float, "zf": (float, None), "dz_R": (float, None), "A": list, "B": list, "lab": list,
                "cond": list, "own": list, "ground": list, "profile": dict, "owned": list, "members": list, "substrate_side": int,
                "K": int, "K_cause": str, "K_grow": float, "device": dict}  # A (draft 7): no junction_ports (D2493)


def read_problem(path):
    """A's reader (C4): version 2 strict (a port field FIELD-EXTRA), members rows {member, stretch}, substrate_side +-1."""
    P = load_json(path)
    strict(P, PROBLEM_FILE, "problem file", "problem_version", 2)
    for i, r in enumerate(P["members"]):
        strict(r, {"member": str, "stretch": list}, "problem file members[%d]" % i)
    if P["substrate_side"] not in (-1, 1):
        raise Refused("FIELD-TYPE", "problem file substrate_side %r" % (P["substrate_side"],))
    return P


def read_plan_rows(rows, problem_of):
    """H2 (SCH-R36 m9; P6 note v4 7.5, 11.2): THE PLAN RECORD's rows {member (the owner's canonical index, owners.npz), reading
    [entry, i_r, i_m]} (C4), ONE ROW PER (member, entry), i_r in [0, len(problem.readings)) of its entry (problem_of: name ->
    problem), i_m >= 0 (its bound: the member's own readings, the run's), else READING. Returns {(member, entry): (i_r, i_m)}."""
    out = {}
    for i, r in enumerate(rows):
        strict(r, {"member": int, "reading": list}, "plan record row %d" % i)
        rd = r["reading"]
        if not (len(rd) == 3 and isinstance(rd[0], str) and all(type(v) is int for v in rd[1:])):
            raise Refused("FIELD-TYPE", "plan record row %d reading %r" % (i, rd))
        if rd[0] not in problem_of or not 0 <= rd[1] < len(problem_of[rd[0]]["readings"]) or rd[2] < 0 or (r["member"], rd[0]) in out:
            raise Refused("READING", "plan record row %d: %r" % (i, r))
        out[(r["member"], rd[0])] = (rd[1], rd[2])
    return out


def reading_finding(plan, member, entry, run_reading):
    """H2: the run's own reading COMPARED with the plan record's: 'READING-DIFFERS' (a finding, counted), else None."""
    return "READING-DIFFERS" if (member, entry) in plan and plan[(member, entry)] != run_reading else None


def read_build(store, item, idx, fam, twice=False, path=None, field="electrostatic", facts=None):
    """every check of section R on one listed build IN THE PAGE'S ORDER (R1 ... R10; the first failure named); returns
    (entry, arrays) or raises Refused. path: the directory read (default <store>/<name>; the writer's .partial). field: the
    run's field kind for check_wall (SCH-R26, P7-R31); facts: a list that receives the facts of a build served."""
    d = path or os.path.join(store, item["name"])
    if not os.path.isfile(os.path.join(d, "entry.json")):                    # R10 LISTING: a listed build that is not stored
        raise Refused("LISTING", "%s: no stored build" % item["name"])
    e = load_json(os.path.join(d, "entry.json"))                               # R1
    ver2 = isinstance(e, dict) and type(e.get("entry_version")) is int and e["entry_version"] == 2   # F6 (draft 7d): 1 or 2
    spec = FIELDS.get(e.get("family") if isinstance(e, dict) else None, FIELDS["3D"])
    strict(e, dict(spec, cell=(dict, None)) if ver2 else spec, "entry.json", "entry_version", 2 if ver2 else 1)
    nested(e)
    if e["npz_sha256"] is None and (e["state"] == "BUILT" or os.path.exists(os.path.join(d, "entry.npz"))):
        raise Refused("FIELD-TYPE", "npz_sha256 null")
    if sha256(os.path.join(d, "entry.json")) != item["entry_json_sha256"]:   # R2
        raise Refused("JSON-SHA", item["name"])
    A = {}
    if e["npz_sha256"] is not None:
        p = os.path.join(d, "entry.npz")
        if not os.path.exists(p) or sha256(p) != e["npz_sha256"]:
            raise Refused("NPZ-SHA", item["name"])
        A = read_npz(p, e)                                                     # R3
        check_shapes(e, A)
        check_geometry(e, A, idx["MatchingRadius"])                            # R4-R7
        got = check_wall(A, field) if e["family"] == "3D" else []              # R7: SCH-R26 (P7-R31)
        if facts is not None:
            facts.extend(got)
        check_basis(e, A)                                                      # R8, R9
    elif e["state"] == "NOT-BUILT":                                          # (a WALL without entry.npz: as before, Z5 (ggg))
        check_slots(e)                                                         # R9 SLOTS without entry.npz (SCH-R45)
    check_stamps(e, idx, item, fam, twice)                                     # R10
    check_json7(e, idx)                                                        # R11 (draft 7)
    return e, A


def cell_state(e, A):
    """R12 (draft 7d): F8 (5) on an entry R1-R11 READ, cause by cause in the fixed order (each over every owned sub-slot before the
    next); returns (state, detail): D-READ, D-ABSENT or 'D-REFUSED <CAUSE>': a state of D, NEVER a refusal of the entry."""
    c = e.get("cell")
    if c is None:
        return "D-ABSENT", "entry_version %d%s" % (e["entry_version"], ", cell null" if "cell" in e else "")
    if c["gate"] == "G-CELL":
        return "D-REFUSED G-CELL", "the builders' gate (E10): no F8 array"
    C, EC = A["C"], A["EC"]
    S = [{a: A["%s_s%d" % (a, i)] for a in ("D", "DC", "DX", "DB", "VC", "VM", "VR", "MR")} for i in range(e["owned_slots"])]
    sym = lambda M: np.abs(M - M.T).max() <= 1e-12 * np.abs(M).max()   # noqa: E731  (R9's bar)
    cross = lambda s: not (np.abs(s["DX"] - C @ s["D"]) >                # noqa: E731  (F4's bar)
                           1e-9 * np.sqrt(np.abs(s["DC"])[:, None] * np.abs(np.diag(s["D"]))[None, :])).any()
    eig = lambda D: np.linalg.eigvalsh(D)[[0, -1]]                       # noqa: E731  (the smallest, the largest)
    once = {"IDENTITY": all(sym(A[m]) for m in ("DM0_s0", "DM1_s0") if m in A), "PSD": True,
            "SHARE": all(sum(s["DC"][k] for s in S) <= EC[k] for k in (0, 1)),   # F8 (5) THE EXACT SUM (SCH-R54 (5)): the cells are disjoint
            "LEVEL": c["levels"] == CELL_LEVELS,
            "CELL": all(c[k] == v for k, v in CELL_WORDS.items()) and c["R_um"] == e["stamps"]["R_um"]}
    each = {"IDENTITY": lambda s: sym(s["D"]) and cross(s) and
            all(abs(C[k] @ s["D"] @ C[k] - s["DC"][k]) <= 1e-9 * abs(s["DC"][k]) for k in (0, 1)),
            "PSD": lambda s: eig(s["D"])[0] >= -PSD_BAR * max(eig(s["D"])[1], 0.0),
            "SHARE": lambda s: all(0.0 <= s["DC"][k] <= EC[k] for k in (0, 1)),
            "LEVEL": lambda s: all(0.0 <= s["DB"][k] <= LEVEL_BAR * EC[k] for k in (0, 1)),
            "CELL": lambda s: s["VR"][0] > 0.0 and abs(s["VC"][0] / s["VR"][0] - 1.0) <= CELL_BAR_V and
            float(np.linalg.norm(s["VM"] - s["MR"])) <= CELL_BAR_M_UM}
    for cause in CELL_CAUSES[1:]:
        bad = [i for i, s in enumerate(S) if not each[cause](s)]
        if bad or not once[cause]:
            return "D-REFUSED " + cause, "owned sub-slot %d" % bad[0] if bad else \
                "the sum over the owned sub-slots" if cause == "SHARE" else "the stamp or the moments"
    return "D-READ", ""


def cell_states(store, developer=None, field="electrostatic"):
    """R12 over a library: {name: (state, detail)} of every listed build R1-R11 READ (read_library's words are unchanged)."""
    idx, words = read_library(store, developer, field)
    rows = [(it, "3D") for it in idx["Entries3D"]] + [(it, "SECTION") for it in idx["Sections"]]
    return {it["name"]: cell_state(*read_build(store, it, idx, fam, field=field)) for it, fam in rows if words.get(it["name"]) == "READ"}


ITEM3D = {"key": str, "kind": str, "name": str, "entry_json_sha256": str, "state": str, "served": bool, "rank": (int, None)}
ITEM2D = {"key": str, "name": str, "entry_json_sha256": str, "state": str, "served": bool, "rank": (int, None)}


def read_library(store, developer=None, field="electrostatic"):
    """the index (I3; R1; TEST-LIBRARY before any entry), then every listed build (R1-R10); in a product library SERVED per
    key. developer = the run configuration's "Developer" (None: SCHEMA2_DEVELOPER=1); field = the run's field kind (check_wall;
    a fact of a build READ is listed as 'fact <name>'). Returns (index, {name: word}); a
    failure of the index itself raises (main's 'library file' STOP row)."""
    if developer is None:
        developer = os.environ.get("SCHEMA2_DEVELOPER") == "1"
    idx = load_json(os.path.join(store, "process-library.json"))
    mc = isinstance(idx, dict) and "ModeCount" in idx              # I3 (draft 7e): with ModeCount a version-2 library
    strict(idx, dict(INDEX, ModeCount=int) if mc else INDEX, "index", "Version", 4)
    if mc and not 1 <= idx["ModeCount"] <= MODE_COUNT_MAX:
        raise Refused("FIELD-TYPE", "index ModeCount %r (an int from 1 to %d)" % (idx["ModeCount"], MODE_COUNT_MAX))
    if idx["Test"] and not developer:
        raise Refused("TEST-LIBRARY", "a test library is read only with Developer: true (SCH-R16)")
    items = [(it, ITEM3D, "3D") for it in idx["Entries3D"]] + [(it, ITEM2D, "SECTION") for it in idx["Sections"]]
    names = [it.get("name") if isinstance(it, dict) else None for it, _, _ in items]
    out, served = {}, {}
    for it, spec, fam in items:
        strict(it, spec, "index item")
        try:
            facts = []
            read_build(store, it, idx, fam, twice=names.count(it["name"]) > 1, field=field, facts=facts)
            out[it["name"]] = "READ"
            out.update({"fact " + it["name"]: "; ".join(facts)} if facts else {})
        except Refused as r:
            out[it["name"]] = "REFUSED " + r.name
        served.setdefault((fam, it["key"]), []).append(it["served"])
    for (fam, k), v in served.items():
        if not idx["Test"] and sum(v) != 1:
            out["key " + k] = "REFUSED SERVED"
    for rows in (idx["Entries3D"], idx["Sections"]):                        # R11 RANK, the index's half (I3): a key's rank
        rk = {}
        for r in rows:
            rk.setdefault(r["key"], set()).add(r["rank"])
        for k, s in rk.items():
            if len(s) > 1 or any(x is not None and sum(x in t for t in rk.values()) > 1 for x in s):
                out.setdefault("key " + k, "REFUSED RANK")
    return idx, out


def scan(idx, fam, within, refused=(), K_of=None, k_member=0):
    """I3's SCAN IN RANK, a REFERENCE of the page's sentence for its toys (P6's lookup is P6b's): WITHIN = the keys within t of a
    member (3D) or a station (SECTION); REFUSED = names refused at load or at the read (R1-R11): each is PASSED OVER to the next in
    rank (SCH-R32). Only each key's SERVED build, in rank, with ITS RECORD'S K at least the member's (K_of: name -> problem.K; a
    section: its station record's smp.K; NEVER the stored K): the first BUILT one not refused serves (its name); a WALL one ends a
    station's search; else 'NOT-BUILT' when one within t is NOT-BUILT; else 'STAMP' when every candidate was refused (a 3D owner
    to tier 3, a station RAW, reason STAMP, counted); else None. Never another build of a served key."""
    rows = sorted((r for r in idx["Entries3D" if fam == "3D" else "Sections"] if r["served"] and r["key"] in within and
                   r["rank"] is not None and (K_of is None or K_of[r["name"]] >= k_member)), key=lambda r: r["rank"])
    for r in rows:
        if r["state"] == "WALL" and fam == "SECTION":
            return "WALL"
        if r["state"] == "BUILT" and r["name"] not in refused:
            return r["name"]
    return "NOT-BUILT" if any(r["state"] == "NOT-BUILT" for r in rows) else "STAMP" if rows else None   # both: tier 3 / RAW


# ---------------------------------------------------------------- THE WRITER (the converter of section O; test-only)
def profile_stamp(p):
    """I1: sha16 of the five profile numbers as floats, compact JSON."""
    return hashlib.sha256(json.dumps([float(p[k]) for k in PROFILE], separators=(",", ":")).encode()).hexdigest()[:16]


def tree_sha(d):
    """P1 / Z5 (l): sha256 of the sorted lines '<sha256>  <relative path>' of the package's files (here: its *.py)."""
    lines = sorted("%s  %s" % (sha256(os.path.join(d, f)), f) for f in os.listdir(d) if f.endswith(".py"))
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def layers(cfg):
    """stamps.interface_layers and substrate_permittivity from a thick leg's resolved configuration."""
    il = {e["Type"]: {"Thickness": e["Thickness"], "Permittivity": e["Permittivity"]}
          for e in cfg["Boundaries"]["Postprocessing"]["Dielectric"]}
    sub = [m["Permittivity"] for m in cfg["Domains"]["Materials"] if m["Permittivity"] != 1.0]
    if len(sub) != 1 or set(il) != set(TYPES):
        raise SystemExit("REFUSED-INPUT layers %s %s" % (sub, sorted(il)))
    return il, float(sub[0])


def palace_q(path, R_um):
    """F3: {interface: the full symmetric matrix of 'Q_ij (J)' over Palace's indices 1..n} at 'R (m)' = R x 1e-6; one edge each."""
    rows, edges = {}, {}
    with open(path) as f:
        rd = csv.reader(f)
        ci = {h.strip(): k for k, h in enumerate(next(rd))}
        for r in rd:
            if not r or abs(float(r[ci["R (m)"]]) / (R_um * 1e-6) - 1.0) > 1e-9:
                continue
            itf = int(r[ci["interface"]])
            edges.setdefault(itf, set()).add(int(r[ci["edge"]]))
            rows.setdefault(itf, []).append((int(r[ci["basis_i"]]), int(r[ci["basis_j"]]), float(r[ci["Q_ij (J)"]])))
    out = {}
    for itf, rr in rows.items():
        if len(edges[itf]) != 1:
            raise SystemExit("REFUSED-INPUT interface %d has edges %s" % (itf, sorted(edges[itf])))
        n = max(max(i, j) for i, j, _ in rr)
        Q = np.zeros((n, n))
        for i, j, q in rr:
            Q[i - 1, j - 1] = Q[j - 1, i - 1] = q                # both halves from ONE value
        out[itf] = Q
    return out


def wind(X, T, lo, hi, R):
    """N2: every vertex on the box's boundary; each triangle (segment order for 2D: T None) wound out of the box, else turned."""
    on = np.any((np.abs(X - lo) <= SNAP) | (np.abs(X - hi) <= SNAP), axis=1)
    if not on.all():
        raise SystemExit("REFUSED-INPUT %d wall vertices off the box" % int((~on).sum()))
    if T is None:                                           # a section: counterclockwise knots (N5)
        d = np.roll(X, -1, axis=0)
        if np.sum(X[:, 0] * d[:, 1] - d[:, 0] * X[:, 1]) < 0:
            raise SystemExit("REFUSED-INPUT clockwise knots (the converter does not reverse a section)")
        return None
    T = np.array(T, np.int32)
    bad = ~outward(X, T, lo, hi, R)
    T[bad] = T[bad][:, [0, 2, 1]]
    if not outward(X, T, lo, hi, R).all():
        raise SystemExit("REFUSED-INPUT a triangle fails both ways")
    return T, int(bad.sum())


def arrays3d(X, T, group, V, files, src, Qf, entries, combos, seg, z_sheets, R):
    """F2 for a 3D entry from canonical inputs: X snapped (C3), T wound (N2), sheet (MINOR-8), Q / QC / C (F3, F4), seg_s<i>."""
    X = canon(X)
    lo, hi = X.min(0), X.max(0)
    T, turned = wind(X, T, lo, hi, R)
    contact = group >= 0
    near = np.min(np.abs(X[:, 2][:, None] - np.asarray(z_sheets, float)[None, :]), axis=1) <= SNAP
    sheet = np.where(contact, np.where(near, 1, 2), 0).astype(np.uint8)
    A = {"X": X, "T": T, "group": group.astype(np.int32), "sheet": sheet, "V": V}
    pos = {f: r for r, f in enumerate(files)}
    if src[:2] != ["check.csv", "check2.csv"] or sorted(src[2:]) != sorted(files):
        raise SystemExit("REFUSED-INPUT the leg's sources are not CHECK, CHECK2 and the rows")
    p = [src.index(f) for f in files]                       # Palace Index - 1 of each canonical row
    for e in entries:                                       # Palace's Dielectric index -> (Type, slot)
        Q = Qf[e["index"]]
        A["Q_s%d_%s" % (e["slot"], e["type"])] = Q[np.ix_(p, p)].copy()
        A["QC_s%d_%s" % (e["slot"], e["type"])] = np.array([Q[0, 0], Q[1, 1]])
        A["QX_s%d_%s" % (e["slot"], e["type"])] = Q[np.ix_([0, 1], p)].copy()   # F4: Palace's Q(CHECK k, row j) at (k+1, j+3)
    C = np.zeros((2, len(files)))
    for r, comb in enumerate(combos):
        for c, f in comb:
            C[r, pos[f]] = c
    A["C"] = C
    A.update({"seg_s%d" % i: canon(s) for i, s in seg.items()})
    return A, {"lo": lo.tolist(), "hi": hi.tolist()}, turned


def entry_json(fam, kind, key, recipe, profile, il, sub, box, groups, repc, K, Kc, slots, owned, recorded, proof, conv, **extra):
    """B: entry.json of a CONVERTED build (limit NONE, convergence null: O2)."""
    name = "%s/%s/%s/%s/NONE/b0001" % ("3d" if fam == "3D" else "sections", key, recipe, profile_stamp(profile))
    e = {"entry_version": 1, "family": fam, "kind": kind, "key": key, "name": name, "build_serial": 1, "supersedes": None,
         "state": "BUILT", "flags": [], "not_built": None, "converted_from": conv, "npz_sha256": None, "box": box,
         "groups": groups, "rep_conductors": repc, "K": K, "K_cause": Kc, "slots": slots, "owned_slots": owned,
         "limit": {"form": "NONE", "levels_um": [], "exponents": None}, "convergence": None,
         "stamps": {"profile": {k: float(profile[k]) for k in PROFILE}, "interface_layers": il,
                    "substrate_permittivity": sub, "R_um": 1.9, "length_unit": "um", "t_R": 0.02, "metal_law": "PEC",
                    "crack_form": "NONE", "rule_version": RULE_VERSION},
         "recorded": recorded, "proof": proof, "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
         "rank": int(key[:7], 16), "box_of": None}         # draft 7: a converted key's rank from its digest (distinct keys)
    e.update({"problem": None} if fam == "3D" else {})    # B: a converted 3D entry's problem is null
    e.update(extra)
    return e


def recorded_of(inputs):
    """T2 of a converted build: what the converter knows (offline runs did not record the rest)."""
    return {"image": "not recorded offline", "tools": {"numpy": np.__version__, "python": sys.version.split()[0]},
            "threads": {"OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "unset")}, "platform": "aarch64 AL2023",
            "ranks": None, "mesh_sha256": {}, "inputs_sha256": {os.path.basename(p): sha256(p) for p in inputs},
            "metal_definition": None, "recipe_constants": {}}


WALL_CHECKS = ("NO-CONTACT", "NO-SHEET-CONTACT")   # SCH-R34: a NOT-BUILT whose basis fails one is stored without it


def stage(part, e, A, records):
    """C5 / P2: the .partial directory: entry.npz STORED in F2's order (A None: none, npz_sha256 null), entry.json with
    npz_sha256, records/ (I2: one file each, the manifest). Returns (the records' (name, bytes) items, the index item)."""
    shutil.rmtree(part, ignore_errors=True)
    os.makedirs(os.path.join(part, "records"))
    e["npz_sha256"] = None
    if A is not None:
        np.savez(os.path.join(part, "entry.npz"),
                 **{k: np.ascontiguousarray(A[k], dtype=np.dtype(dtype_of(k))) for k in member_names(e)})
        e["npz_sha256"] = sha256(os.path.join(part, "entry.npz"))
    with open(os.path.join(part, "entry.json"), "w") as f:
        f.write(dumps(e))
    items = [(fn, dumps(obj).encode("utf-8")) for fn, obj in records.items()]
    write_records(os.path.join(part, "records"), items)
    item = {"key": e["key"], "name": e["name"], "entry_json_sha256": sha256(os.path.join(part, "entry.json")),
            "state": e["state"], "served": False}
    item.update({"kind": e["kind"]} if e["family"] == "3D" else {}, rank=e["rank"])
    return items, item


def box_exists(store, idx, e):
    """I4 (SCH-R37): a box entry whose key (its parent, its owner's readings or SMP, its declared box) already holds a build of
    ANOTHER region is refused at store time (REFUSED-EXISTS); the same region is a re-make (I1)."""
    for r in (idx["Entries3D" if e["family"] == "3D" else "Sections"] if e["box_of"] is not None else []):
        if r["key"] == e["key"] and not json_equal(load_json(os.path.join(store, r["name"], "entry.json"))["box_of"]["region"],
                                                   e["box_of"]["region"]):
            raise SystemExit("REFUSED-EXISTS %s: a box entry of the same three with another region (SCH-R37)" % r["name"])


def publish(store, idx, e, A, records):
    """C5 / P2: <target>.partial (entry.npz STORED in F2's order, entry.json with npz_sha256, records/), every check of R
    on the made files, then the rename. The serial is the next free under its parent (I1): a re-make is a NEW build whose
    supersedes names the newest older one, which stays (nothing stored is replaced). SCH-R34: a NOT-BUILT whose stored basis
    fails a wall check is stored WITHOUT it (npz_sha256 null; the refusal in records/build.json 'wall'). Returns the index item."""
    if e["state"] == "BUILT" and len(e["groups"]) - 1 + e["K"] > CHECK_ROWS_MAX:   # F4's precondition (SCH-R47): the drive
        e.update(state="NOT-BUILT", slots=0, owned_slots=0, convergence=None,        # set refuses the model: no basis, no response
                 not_built={"cause": "CONDUCTORS", "chain": ["drive:CHECK-ROWS"], "end_words": {}, "node_h": 0.0})
        A = None
    parent = os.path.dirname(e["name"])
    pd = os.path.join(store, parent)
    have = sorted(int(n[1:]) for n in (os.listdir(pd) if os.path.isdir(pd) else []) if re.fullmatch(r"b\d{4}", n))
    serial = have[-1] + 1 if have else 1
    e.update(name="%s/b%04d" % (parent, serial), build_serial=serial,
             supersedes="%s/b%04d" % (parent, have[-1]) if have else None)
    tgt = os.path.join(store, e["name"])
    if os.path.exists(tgt):
        raise SystemExit("REFUSED-EXISTS " + e["name"])
    box_exists(store, idx, e)                                          # I4 (SCH-R37)
    part, fam = tgt + ".partial", "3D" if e["family"] == "3D" else "SECTION"
    items, item = stage(part, e, A, records)
    try:
        try:
            read_build(store, item, idx, fam, path=part)               # refuses by name before anything is published
        except Refused as r:                                           # SCH-R34: a NOT-BUILT whose wall fails a wall check
            if e["state"] != "NOT-BUILT" or r.name not in WALL_CHECKS or A is None:
                raise
            records = dict(records, **{"build.json": dict(records.get("build.json", {}), wall={"refused": r.name, "why": str(r)})})
            items, item = stage(part, e, None, records)                # stored WITHOUT its basis, the wall's facts in records
            read_build(store, item, idx, fam, path=part)
        if check_records(part) != {n: hashlib.sha256(b).hexdigest() for n, b in items}:   # I2: the bytes back, sha256 equal
            raise Refused("RECORD-SHA", "the records read back are not the bytes written")
        check_convergence_record(part, e)                              # Q2 (draft 7): a null record's reason
    except Refused as r:
        shutil.rmtree(part)
        raise SystemExit("ENTRY REFUSED-INPUT %s (%s) -" % (e["name"], r))
    os.rename(part, tgt)
    return item


def index_row(store, name):
    """I3, SCH-R22: a stored build's index row made again from its entry.json (served false until the mark)."""
    p = os.path.join(store, name, "entry.json")
    e = load_json(p)
    row = {"key": e["key"], "name": name, "entry_json_sha256": sha256(p), "state": e["state"], "served": False}
    row.update({"kind": e["kind"]} if e["family"] == "3D" else {}, rank=e["rank"])
    return row


def relist(store, idx):
    """SCH-R22: every stored build (a b<NNNN> directory with entry.json) not listed is listed again; nothing stored is replaced."""
    listed = {it["name"] for it in idx["Entries3D"] + idx["Sections"]}
    for top in ("3d", "sections"):
        for d, subs, files in os.walk(os.path.join(store, top)):
            if re.fullmatch(r"b\d{4}", os.path.basename(d)):
                subs[:] = []
                name = os.path.relpath(d, store)
                if "entry.json" in files and name not in listed:
                    idx["Entries3D" if top == "3d" else "Sections"].append(index_row(store, name))
    idx["Entries3D"].sort(key=list_order)
    idx["Sections"].sort(key=list_order)


def list_order(it):
    """I3 (SCH-R36 m6): THE ONE ORDER of Entries3D and Sections: rank null last, rank, key, build serial, name."""
    return (it["rank"] is None, it["rank"] or 0, it["key"], int(it["name"][-4:]), it["name"])


def mark_served(idx, utc):
    """SCH-R22 (a product library): a key's served build = its newest BUILT, else newest WALL, else newest NOT-BUILT (the
    highest build_serial, then the greater name); every change of the mark one Changes row; a key's first mark no row."""
    for rows in (idx["Entries3D"], idx["Sections"]):
        for k in sorted({r["key"] for r in rows}):
            rs = [r for r in rows if r["key"] == k]
            st = next((s for s in ("BUILT", "WALL", "NOT-BUILT") if any(r["state"] == s for r in rs)), None)
            if st is None:
                raise SystemExit("REFUSED-INPUT key %s: no build of state BUILT, WALL or NOT-BUILT" % k)
            new = max((r for r in rs if r["state"] == st), key=lambda r: (int(r["name"][-4:]), r["name"]))
            old = [r["name"] for r in rs if r["served"]]
            if old and old != [new["name"]]:
                idx["Changes"].append({"utc": utc, "key": k, "from": ",".join(old), "to": new["name"], "why": "newest " + st})
            for r in rs:
                r["served"] = r is new


def proc_start(pid):
    """the start time of a live process on this host (/proc/<pid>/stat field 22, clock ticks since boot), or None when gone."""
    try:
        return open("/proc/%d/stat" % int(pid)).read().rsplit(")", 1)[1].split()[19]
    except (OSError, ValueError, IndexError):
        return None


def v2_counts(p):
    """I3 (draft 7e): (K, its record's K) of a stored VERSION-2 build's entry.json; None for a version-1 or unreadable one."""
    try:
        e = load_json(p)
    except Refused:
        return None
    if not (isinstance(e, dict) and type(e.get("entry_version")) is int and e["entry_version"] == 2):
        return None
    rec = (e.get("problem") if e.get("family") == "3D" else e.get("smp")) if e.get("converted_from") is None else None
    return e.get("K"), rec.get("K") if isinstance(rec, dict) else None


def index_problems(store, idx):
    """I3's store check of the index (SCH-R38, T15-R21, T15-R26): INDEX-ORDER (a list not in the one order), INDEX-RANK (per
    list a key with two ranks or two keys sharing one rank), LISTING <name> (a listed build not stored with the row's sha)."""
    out = set()
    for rows in (idx["Entries3D"], idx["Sections"]):
        out |= {"INDEX-ORDER"} if [list_order(r) for r in rows] != sorted(list_order(r) for r in rows) else set()
        rk, by = {}, {}
        for r in rows:
            rk.setdefault(r["key"], set()).add(r["rank"])
            by.setdefault(r["rank"], set()).add(r["key"]) if r["rank"] is not None else None
            p = os.path.join(store, r["name"], "entry.json")
            out |= set() if os.path.isfile(p) and sha256(p) == r["entry_json_sha256"] else {"LISTING " + r["name"]}
            ks = v2_counts(p) if os.path.isfile(p) else None          # draft 7e: a version-2 build's K and its record's
            out |= {"MODE-COUNT"} if ks and any(k != idx.get("ModeCount") for k in ks if k is not None) else set()
        out |= {"INDEX-RANK"} if any(len(s) > 1 for s in list(rk.values()) + list(by.values())) else set()
    return sorted(out)


def check_library(store, developer=True, field="electrostatic"):
    """THE STORE CHECK TOOL's library check (SCH-R38): the reader's reading (read_library: another order is read without a
    word) and the index's own words (index_problems), reported as out['index'], never a refusal of a run."""
    idx, out = read_library(store, developer, field)
    return idx, dict(out, **({"index": "; ".join(index_problems(store, idx))} if index_problems(store, idx) else {}))


def break_lock(store, lock):
    """I3 (SCH-R42 = T15-R21): a lock whose owner (its owner file '<host> <pid> <start>') is on this host and gone is broken ONCE,
    after the stored index passes the store check (it parses, every listed build stored with its sha, the one order): returns
    'INDEX-LOCK-BROKEN <owner line>'; an owner on another host, alive, unreadable, or an index failing: INDEX-LOCK-STALE (a stop)."""
    p, ip = os.path.join(lock, "owner"), os.path.join(store, "process-library.json")
    line = open(p).read().strip() if os.path.isfile(p) else ""
    f = line.split()
    gone = len(f) == 3 and f[0] == socket.gethostname() and f[1].isdigit() and proc_start(f[1]) != f[2]
    try:
        bad = [w for w in index_problems(store, load_json(ip)) if w != "INDEX-RANK"] if os.path.exists(ip) else []
    except (Refused, OSError, KeyError, TypeError, AttributeError) as x:
        bad = ["unparsed: %s" % x]
    if not gone or bad:
        raise SystemExit("INDEX-LOCK-STALE %s: owner %r, the index's check %s: the lane stops by name" % (lock, line, bad or "passes"))
    shutil.rmtree(lock)
    os.mkdir(lock)
    return "INDEX-LOCK-BROKEN " + line


def write_index(store, idx):
    """I3: the one mutable file, under the store's lock, as .partial + rename."""
    lock = os.path.join(store, ".lock", "index")
    os.makedirs(os.path.dirname(lock), exist_ok=True)
    if idx["Test"] and any(it["served"] for it in idx["Entries3D"] + idx["Sections"]):
        raise SystemExit("REFUSED-INPUT a served build in a test library (SCH-R16)")
    words = []
    try:
        os.mkdir(lock)                                      # an atomic mkdir: a second writer fails here
    except FileExistsError:
        words.append(break_lock(store, lock))               # SCH-R42: INDEX-LOCK-BROKEN once, or the stop INDEX-LOCK-STALE
    with open(os.path.join(lock, "owner"), "w") as f:
        f.write("%s %d %s\n" % (socket.gethostname(), os.getpid(), proc_start(os.getpid())))
    try:
        relist(store, idx)                                  # SCH-R22: a stored build not listed is listed again
        if "INDEX-RANK" in index_problems(store, idx):     # T15-R26: nothing written, the lane's stop by name
            raise SystemExit("INDEX-RANK %s: a key with two ranks or two keys sharing one rank: nothing written" % store)
        if "MODE-COUNT" in index_problems(store, idx):    # I3 (draft 7e): ONE mode count a library: nothing written
            raise SystemExit("MODE-COUNT %s: a listed version-2 build's K or its record's is not ModeCount %r: nothing written"
                             % (store, idx.get("ModeCount")))
        if not idx["Test"]:
            mark_served(idx, datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
        p = os.path.join(store, "process-library.json")
        with open(p + ".partial", "w") as f:
            f.write(dumps(idx))
        os.replace(p + ".partial", p)
    finally:
        os.remove(os.path.join(lock, "owner"))
        os.rmdir(lock)
    return words


def new_index(il, sub, profile, mode_count=None):
    """I3: a new index (Version 4); MODE_COUNT given: the library's one mode count, ModeCount (draft 7e: a version-2 library)."""
    fab = dict({k: float(profile[k]) for k in PROFILE}, SubstratePermittivity=sub, LengthUnit="um", InterfaceLayers=il)
    idx = {"Version": 4, "MatchingRadius": 1.9, "MatchingTolerance": 0.02, "Fabrication": fab, "MetalLaw": "PEC",
           "CrackForm": "NONE", "RuleVersion": RULE_VERSION, "LimitForm": {"form": "NONE", "exponents": None},
           "CurvatureTolerance": None, "Test": True, "Entries3D": [], "Sections": [], "Changes": []}
    return dict(idx, ModeCount=mode_count) if mode_count is not None else idx


def k_record_v2(e, mode_count, frame_M=None, frame_O=None, K_box=None):
    """THE WRITER'S HALF OF DRAFT 7e (B) for a version-2 entry E (a copy returned): the stored K and its record's K = MODE_COUNT
    (the index's ModeCount), K_cause ONE-COUNT for both; a 3D entry's problem gains the K record's frame_M [2][2], frame_O [2] (um,
    plan) and K_box [x0, x1, y0, y1] (um, that frame) as floats (C3's + 0.0); its K_grow (the record's w) is the plan's, as given."""
    e = json.loads(json.dumps(e))
    e.update(K=mode_count, K_cause=KCAUSE_V2)
    rec = e.get("problem") if e["family"] == "3D" else e.get("smp")
    if isinstance(rec, dict):
        rec.update(K=mode_count, K_cause=KCAUSE_V2)
    if e["family"] == "3D" and isinstance(rec, dict):
        rec.update(frame_M=[[float(v) + 0.0 for v in r] for r in frame_M], frame_O=[float(v) + 0.0 for v in frame_O],
                   K_box=[float(v) + 0.0 for v in K_box])
    return e


E2E, BC, BS = (os.path.join(V1, "lanes", n) for n in ("identv2-e2e", "bld-cut", "bld-section"))
PROFILE_OF_RECORD = dict(zip(PROFILE, (0.1, 0.05, 90.0, 0.0, 0.0)))


def canon_groups(cond, pts, ref):
    """G2 on a converter's input: offline labels (-1 free) -> canonical: the reference 0, the others by their smallest metal
    vertex (x, then y, then z) in the build frame; pts[label] = the points of the metal the builder meshed for that label."""
    labs = sorted(set(cond[cond >= 0].tolist()) | {ref})
    first = {}
    for lb in labs:
        P = pts[lb]
        if lb != ref:
            first[lb] = tuple(P[np.lexsort(P.T[::-1])[0]])
    order = [ref] + sorted(first, key=lambda lb: first[lb])
    m = {lb: k for k, lb in enumerate(order)}
    return np.array([m[c] if c >= 0 else -1 for c in cond.tolist()], np.int32), m


def k_cause(K, jgap, other):
    c = "BOTH" if jgap and other else "JUNCTION-GAP" if jgap else "OTHER-PLANE-METAL" if other else "NONE"
    if (K == 160) != (c != "NONE"):
        raise SystemExit("REFUSED-INPUT K %d with the offline cause %s" % (K, c))
    return c


def rows_canon(B, m):
    """offline rows (kind, j) -> the permutation into V's order (lifts of groups 1..G-1, then modes 0..K-1) and the files."""
    rows = [(str(k), int(j)) for k, j in zip(B["kind"], B["j"])]
    lifts = sorted((m[j], r) for r, (k, j) in enumerate(rows) if k in ("lift", "unit"))
    modes = sorted((j, r) for r, (k, j) in enumerate(rows) if k == "mode")
    if [g for g, _ in lifts] != list(range(1, len(m))) or [j for j, _ in modes] != list(range(len(modes))):
        raise SystemExit("REFUSED-INPUT the offline rows are not one lift a group but the reference, then modes 0..K-1")
    perm = [r for _, r in lifts] + [r for _, r in modes]
    return perm, ["%s-%03d.csv" % rows[r] for r in perm]


def seg_rows(path, slots):
    """S2 (SCH-R15): seg_s<i> = the DISTINCT pieces of slot i: the rows of OwnershipGroup 1, in the file's order (X0..Z1);
    REFUSED-INPUT when another OwnershipGroup's rows differ (Palace repeats every piece once per Dielectric Type)."""
    with open(path) as f:
        rows = list(csv.DictReader(f))
    by = {}
    for r in rows:
        by.setdefault(r["Group"], []).append(tuple(v for k, v in r.items() if k != "Group"))
    if "1" not in by or any(v != by["1"] for v in by.values()):
        raise SystemExit("REFUSED-INPUT the OwnershipGroups' rows differ (or no group 1): groups %s" % sorted(by))
    out = {i: [] for i in range(slots)}
    for r in rows:
        if r["Group"] == "1" and int(r["Slot"]) in out:
            out[int(r["Slot"])].append([[float(r["X0"]), float(r["Y0"]), float(r["Z0"])],
                                        [float(r["X1"]), float(r["Y1"]), float(r["Z1"])]])
    if not all(out.values()):
        raise SystemExit("REFUSED-INPUT an owned slot without segments")
    return {i: np.array(v) for i, v in out.items()}


def substrate_side(dev, z0):
    """H4 (draft 7): a converted entry's own-sheet substrate side from its device record's plane at z0 (facing up: the substrate
    below, -1; facing down: +1); never a literal."""
    pl = [p for p in json.loads(str(np.load(dev)["planes_json"])) if abs(float(p["z"]) - z0) <= SNAP]
    if len(pl) != 1 or pl[0].get("facing") not in ("up", "down"):
        raise SystemExit("REFUSED-INPUT no one plane with its facing at z0 %r in %s" % (z0, dev))
    return -1 if pl[0]["facing"] == "up" else 1


def conv_r6(W, kind, wid):
    """O2: one window ('win') or corner cut ('cut') of end-to-end round 6 (built in the device frame: H4). The ground =
    device.npz ground_comp; the run = renames.json's name (route6.py:136-137); G2 by the metal its builder meshed (the device
    record's metal inside the cut box with the wall's contact vertices); REFUSED-INPUT if G2's reference is not the offline one."""
    O = os.path.join(E2E, "runs", "r6", W)
    lib = os.path.join(O, "lib", kind, "w%04d" % wid)
    L, B = json.load(open(os.path.join(lib, "lib.json"))), np.load(os.path.join(lib, "basis.npz"))
    rn, run = os.path.join(O, "lib", "renames.json"), "lib6-%s-%s-w%04d" % (W, kind, wid)
    run = (json.load(open(rn)) if os.path.exists(rn) else {}).get(run, run)
    csvp = os.path.join(E2E, "spr-run", "runs", run, "fetched", "postpro", "surface-response-matrix.csv")
    cfg, dev = json.load(open(os.path.join(E2E, L["config"]))), np.load(os.path.join(O, "device.npz"))
    gdev, ground = [int(g) for g in L["group_device"]], int(dev["ground_comp"])
    planes = [float(p["z"]) for p in json.loads(str(dev["planes_json"]))]   # SCH-R27: every chip's sheet plane
    ref = gdev.index(ground) if ground in gdev else 0         # G2: the ground if in the cut, else the slot-0 conductor
    lifts = {int(j) for k, j in zip(B["kind"], B["j"]) if str(k) in ("lift", "unit")}
    if [i for i in range(len(gdev)) if i not in lifts] != [ref]:
        raise SystemExit("REFUSED-INPUT G2's reference %d is not the offline one (no re-gauge)" % gdev[ref])
    cond, X = np.array([gdev.index(c) if c >= 0 else -1 for c in B["cond_dev"].tolist()]), B["X"]
    lo, hi, pts = X.min(0), X.max(0), {}
    for i, c in enumerate(gdev):
        P = dev["X"][np.unique(dev["metal_tri"][dev["metal_comp"] == c].ravel())]
        pts[i] = np.vstack([P[np.all((P >= lo - 1e-9) & (P <= hi + 1e-9), axis=1)], X[cond == i]])
    group, m = canon_groups(cond, pts, ref)
    perm, files = rows_canon(B, m)
    src = [os.path.basename(p["DataFile"]) for p in sorted(cfg["Boundaries"]["PrescribedPotential"], key=lambda p: p["Index"])]
    A, box, turned = arrays3d(B["X"], B["T"], group, B["V"][perm], files, src, palace_q(csvp, 1.9), L["entries"],
                              [L["check_combination"], L["check2_combination"]],
                              seg_rows(os.path.join(lib, "ownership.csv"), L["own_slots"]), planes, 1.9)
    il, sub = layers(cfg)
    inv = {k: off for off, k in m.items()}
    on = [sorted(i for i, z in enumerate(planes) if np.any((A["sheet"] == 1) & (group == k) & (np.abs(A["X"][:, 2] - z) <= SNAP)))
          for k in range(len(m))]                         # SCH-R28: the planes of a group's SHEET contacts (0 own, 1 facing)
    groups = [{"group": k, "kind": "GROUND" if gdev[inv[k]] == ground else "OWN" if k == 0 else "OTHER", "served": k == 0,
               "sheets": on[k]} for k in range(len(m))]
    jg, oth = L["why"]["narrowest_gap_um"] < 0.25 * 1.9, bool(L["why"]["facing_non_ground"])
    return A, box, turned, dict(L=L, lib=lib, csv=csvp, cfg=cfg, il=il, sub=sub, groups=groups, gdev=gdev, inv=inv,
                                K=k_cause(L["K"], jg, oth), dev=os.path.join(O, "device.npz"), run=run)


def trace_rows(manifest, test, file_col, sha_col):
    """proof.trace_manifest of a converted build: the offline lane's trace manifest rows of this entry (first host's)."""
    out = {}
    for r in csv.DictReader(open(manifest), delimiter="\t"):
        if test(r) and "/traces/" in r[file_col]:
            out.setdefault(os.path.basename(r[file_col]), r[sha_col])
    return out


def build_r6(store, idx, W, kind, wid):
    A, box, turned, I = conv_r6(W, kind, wid)
    key = sha256(os.path.join(I["lib"], "lib.json"))
    proof = {"builder_source_sha256": tree_sha(os.path.join(E2E, "tools")), "trace_tool": "identv2-e2e-tools offline",
             "trace_manifest": trace_rows(os.path.join(E2E, "runs", "r6", "TRACE-MANIFEST.tsv"),
                                          lambda r: r["window"] == W and r["entry"] == "%s/w%04d" % (kind, wid), "file", "sha256")}
    e = entry_json("3D", "window-plain" if kind == "win" else "corner-unrecorded", key, "converted-e2e-r6", PROFILE_OF_RECORD,
                   I["il"], I["sub"], box, I["groups"],
                   [[I["gdev"][I["inv"][k]]] for k in range(len(I["groups"]))], I["L"]["K"], I["K"], len(I["L"]["slots"]),
                   I["L"]["own_slots"], recorded_of([os.path.join(I["lib"], "basis.npz"), I["csv"], I["dev"]]), proof,
                   {"lane_path": os.path.relpath(I["lib"], V1), "sha256": sha256(os.path.join(I["lib"], "basis.npz"))},
                   frame={"O": [0.0, 0.0], "M": [[1.0, 0.0], [0.0, 1.0]], "mirror": False, "z0": 0.0},
                   substrate_side=substrate_side(I["dev"], 0.0))
    rec = {"build.json": {"offline_lib_json": I["L"], "triangles_turned": turned, "run": I["run"]}}
    return publish(store, idx, e, A, rec), turned


def conv_bldcut(chip="designc", model="corner-compound-m1618", run="bldcut-f3-designl-c-compound-m1618-thick-r"):
    """O2: one corner cut of the device-cut lane (built in its frame F1: frame.json; X already local)."""
    mdir = os.path.join(BC, "runs", "models-f3", chip, model)
    lib = os.path.join(mdir, "lib")
    L, B = json.load(open(os.path.join(lib, "lib.json"))), np.load(os.path.join(lib, "basis.npz"))
    P, fr = json.load(open(L["problem"])), json.load(open(os.path.join(mdir, "frame.json")))
    chk, cfg = json.load(open(os.path.join(lib, "check.json"))), json.load(open(os.path.join(lib, "thick-r", "config.json")))
    csvp = os.path.join(BC, "spr-run", "runs", run, "fetched", "postpro", "surface-response-matrix.csv")
    if len(set(B["cond_dev"][B["cond_dev"] >= 0].tolist())) > 1:     # G2 needs the local device at rc: not read here
        raise SystemExit("REFUSED-INPUT a bld-cut cut with two groups: G2's metal (the local device at rc) is not read here")
    group, m = canon_groups(B["cond_dev"], {0: B["X"]}, 0)  # groups_of puts the Ground first: offline 0 = the ground
    perm, files = rows_canon(B, m)
    src = [os.path.basename(p["DataFile"]) for p in sorted(cfg["Boundaries"]["PrescribedPotential"], key=lambda p: p["Index"])]
    zs = [P["z0"]] + ([P["zf"]] if P["zf"] is not None else [])
    A, box, turned = arrays3d(B["X"], B["T"], group, B["V"][perm], files, src, palace_q(csvp, 1.9), L["legs"][0]["entries"],
                              [chk["check"], chk["check2"]], seg_rows(os.path.join(lib, "ownership.csv"), 1), zs, 1.9)
    il, sub = layers(cfg)
    mid = 0.5 * (zs[0] + zs[-1])
    groups = [{"group": k, "kind": "GROUND" if k == 0 else "OTHER", "served": k == 0 and P["own"] in P["ground"],
               "sheets": sorted({int(z > mid) for z in A["X"][group == k, 2]}) if len(zs) > 1 else [0]} for k in range(len(m))]
    w = L["K_why"].replace(" ", "").replace("-", "").lower()      # e.g. 'no facing other potential'
    Kc = k_cause(L["K"], "junction" in w or "jgap" in w, "facing" in w and not w.startswith("nofacing"))
    M = canon_m(fr["M"])
    frame = {"O": canon(fr["O"]).tolist(), "M": M.tolist(), "mirror": bool(np.linalg.det(M) < 0), "z0": float(canon(P["z0"]))}
    side = substrate_side(os.path.join(mdir, "device.npz"), float(P["z0"]))
    return A, box, turned, dict(L=L, lib=lib, P=P, csv=csvp, il=il, sub=sub, groups=groups, Kc=Kc, frame=frame, mdir=mdir, side=side)


def build_bldcut(store, idx):
    A, box, turned, I = conv_bldcut()
    key = sha256(I["L"]["problem"])
    proof = {"builder_source_sha256": tree_sha(os.path.join(BC, "tools", "bldcut")), "trace_tool": "bld-cut-tools offline",
             "trace_manifest": trace_rows(os.path.join(BC, "TRACE-MANIFEST.tsv"),
                                          lambda r: os.path.basename(I["mdir"]) + "/lib/" in r["path (relative to the lane twin)"],
                                          "path (relative to the lane twin)", "sha256")}
    e = entry_json("3D", "corner-compound", key, "converted-bld-cut", dict(zip(PROFILE, I["P"]["profile"])), I["il"], I["sub"],
                   box, I["groups"], [sorted(I["P"]["ground"])] + [[] for _ in I["groups"][1:]], I["L"]["K"], I["Kc"],
                   len(I["L"]["slots"]), 1, recorded_of([os.path.join(I["lib"], "basis.npz"), I["csv"], I["L"]["problem"]]),
                   proof, {"lane_path": os.path.relpath(I["lib"], V1), "sha256": sha256(os.path.join(I["lib"], "basis.npz"))},
                   frame=I["frame"], substrate_side=I["side"])
    rec = {"build.json": {"offline_lib_json": I["L"], "triangles_turned": turned}, "problem.json": I["P"]}
    return publish(store, idx, e, A, rec), turned


def build_section(store, idx, rep="rep002-F", state="BUILT", not_built=None):
    """O2: one stored section of the section lane (its finest level as the form NONE; THEORY's '@lim' is not this library's);
    state WALL (X4, SCH-R23) or NOT-BUILT (X1, with not_built): the same entry in X1's form, the basis only."""
    d = os.path.join(BS, "runs", "cover", "build-designl", "models", rep)
    Z0, smp, rec = np.load(os.path.join(d, "response.npz")), json.load(open(os.path.join(d, "smp.json"))), \
        json.load(open(os.path.join(d, "record.json")))
    ident = {k: v for k, v in smp.items() if k != "info"}
    key = hashlib.sha256(json.dumps(ident, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if key != smp["info"]["sha"] or key != rec["sha"] or smp["facing"]["intervals"]:
        raise SystemExit("REFUSED-INPUT the SMP's sha (P10AE-R2) or a facing interval this converter does not order")
    ref, first = smp["reference"], {}
    for x0, x1, kind, g in smp["own"]:
        if g != ref:
            first[g] = min(first.get(g, (np.inf, 0.0)), (min(x0, x1), 0.0))
    order = [ref] + sorted(first, key=lambda g: first[g])
    m = {g: k for k, g in enumerate(order)}
    lg, nl, K = [int(g) for g in rec["lift_groups"]], int(rec["n_lift"]), Z0["Z"].shape[1]
    if sorted(lg) != sorted(order[1:]) or nl != len(lg):
        raise SystemExit("REFUSED-INPUT the lifts are not one a group but the reference")
    p = [lg.index(order[k]) for k in range(1, len(order))] + [nl + j for j in range(K)]
    a = float(smp["a"])
    A = {"xy": canon(Z0["xy"]), "s": Z0["s"], "group": np.array([m[g] if g >= 0 else -1 for g in Z0["group"].tolist()]),
         "L": Z0["L"].T[p[:nl]], "Z": Z0["Z"].T.copy(), "w": Z0["w"]}
    A.update({"Q_s0_%s" % t: Z0["%s@1nm" % t][np.ix_(p, p)].copy() for t in TYPES})
    A["C"] = check_c(len(p), nl)                        # O2: its builder ran no check: C by F4, QC and QX from its Q (test only)
    A.update({"QC_s0_%s" % t: np.einsum("ki,ij,kj->k", A["C"], A["Q_s0_%s" % t], A["C"]) for t in TYPES})
    A.update({"QX_s0_%s" % t: A["C"] @ A["Q_s0_%s" % t] for t in TYPES})
    lo, hi = np.array([-a, -a]), np.array([a, a])
    wind(A["xy"], None, lo, hi, smp["R"])
    kinds = {g["id"]: g["kind"] for g in smp["groups"]}
    own = {g for _, _, kd, g in smp["own"] if kd == "OWN"}
    groups = [{"group": k, "kind": kinds[order[k]] if kinds[order[k]] in ("GROUND", "OTHER") else "OWN",
               "served": order[k] in own, "sheets": [0]} for k in range(len(order))]
    il = {t: {"Thickness": smp["layers"][t][0], "Permittivity": smp["layers"][t][1]} for t in TYPES}
    pr = smp["profile"]
    profile = dict(zip(PROFILE, (pr["t"], pr["oe"], pr["angle_deg"], pr["r_top"], pr["r_bot"])))
    tr = os.path.join(d, "traces")
    proof = {"builder_source_sha256": tree_sha(os.path.join(BS, "tools")), "trace_tool": "bld-section-tools offline",
             "trace_manifest": {f: sha256(os.path.join(tr, f)) for f in sorted(os.listdir(tr))}}
    e = entry_json("SECTION", "section", key, "converted-bld-section", profile, il, float(smp["eps_sub"]),
                   {"lo": lo.tolist(), "hi": hi.tolist()}, groups, [[order[k]] for k in range(len(order))], K,
                   k_cause(K, False, False), 1, 1, recorded_of([os.path.join(d, "response.npz"), os.path.join(d, "smp.json")]),
                   proof, {"lane_path": os.path.relpath(d, V1), "sha256": sha256(os.path.join(d, "response.npz"))},
                   smp=ident, rank=int(smp["info"]["rank"]),
                   substrate_side=-1 if smp["facing"]["g"] > 0 else 1)   # H4: the facing sheet above: the substrate below
    e["limit"]["levels_um"] = sorted((float(h) for h in rec["levels_um"]), reverse=True)   # every level built, finest last
    if state != "BUILT":
        e.update(state=state, not_built=not_built)
        A = {k: A[k] for k in member_names(e)}
    return publish(store, idx, e, A, {"build.json": {"offline_record": rec, "form": "NONE = the finest (1-nm) level's Q"}}), 0


FIVE = (("window r6 O4 win/w0003", lambda s, i: build_r6(s, i, "O4", "win", 3)), ("corner cut bld-cut m1618", build_bldcut),
        ("section bld-section rep002-F", build_section),
        ("corner cut r6 O4 cut/w0001 (two owned sub-slots)", lambda s, i: build_r6(s, i, "O4", "cut", 1)),
        ("corner cut r6 S7 cut/w0007 (G 3: two lifts)", lambda s, i: build_r6(s, i, "S7", "cut", 7)))


def convert(store):
    """the five entries into STORE, a TEST library (SCH-R16). A store with an index keeps every build it lists (nothing
    stored is replaced): a re-made entry gets the next serial; the index (the one mutable file) is rewritten in this page's
    form, listing every published build."""
    os.makedirs(store, exist_ok=True)
    idx = new_index({t: {"Thickness": 0.002, "Permittivity": p} for t, p in zip(TYPES, (4.0, 11.45, 10.0))}, 11.45,
                    PROFILE_OF_RECORD)
    ip = os.path.join(store, "process-library.json")
    if os.path.exists(ip):
        old = json.load(open(ip))
        idx.update(Entries3D=old["Entries3D"], Sections=old["Sections"], Changes=old["Changes"])
    out = {}
    for tag, fn in FIVE:
        item, turned = fn(store, idx)
        idx["Entries3D" if "kind" in item else "Sections"].append(item)
        d = os.path.join(store, item["name"])
        out[tag] = {"name": item["name"], "triangles_turned": turned, "supersedes": load_json(os.path.join(d, "entry.json"))["supersedes"],
                    "bytes": {f: os.path.getsize(os.path.join(d, f)) for f in ("entry.json", "entry.npz")}}
        man = load_json(os.path.join(d, "records", MANIFEST))
        out[tag]["records"] = {r["name"]: {"stored": stored_name(r["name"], r["bytes"]), "bytes": r["bytes"],
                                          "stored_bytes": r["stored_bytes"]} for r in man["records"]}
        out[tag]["records_read_back"] = check_records(d) == {r["name"]: r["sha256"] for r in man["records"]}
    idx["Entries3D"].sort(key=list_order)
    idx["Sections"].sort(key=list_order)
    write_index(store, idx)
    return out


# ---------------------------------------------------------------- THE TEN PLANTED FAULTS (each must be refused by its name)
def pad_group(e, A):
    """a second group with NO contact vertex: its (vacuous) lift row first, Q and C padded (the shapes stay consistent)."""
    e["groups"].append({"group": len(e["groups"]), "kind": "OTHER", "served": False, "sheets": [0]})
    e["rep_conductors"].append([])
    A["V"] = np.vstack([np.zeros((1, A["V"].shape[1])), A["V"]])
    A["C"] = np.hstack([np.zeros((2, 1)), A["C"]])
    for k in [k for k in A if k.startswith("QX_s")]:                   # round 7c: the cross terms padded alike
        A[k] = np.hstack([np.zeros((2, 1)), A[k]])
    for k in [k for k in A if k.startswith("Q_s")]:
        A[k] = np.pad(A[k], ((1, 0), (1, 0)))


def check_in_q(e, A):
    Q, qc = A["Q_s0_SA"], A["QC_s0_SA"]
    big = np.zeros((len(Q) + 2,) * 2)
    big[2:, 2:], big[0, 0], big[1, 1] = Q, qc[0], qc[1]
    A["Q_s0_SA"] = big


def neg_zero(e, A):
    i = np.flatnonzero(A["X"][:, 2] == 0.0)[0]
    A["X"][i, 2] = -0.0


FAULTS = [  # (the fault, the name it must be refused by, the plant on (entry, arrays), members to deflate, the index's sha stale)
    ("a deflated member", "DEFLATED", lambda e, A: None, ("V",), False),
    ("a wrong dtype (T as <i8)", "DTYPE", lambda e, A: A.update(T=A["T"].astype("<i8")), (), False),
    ("a missing field (K_cause)", "FIELD-MISSING", lambda e, A: e.pop("K_cause"), (), False),
    ("an unknown version (entry_version 3)", "VERSION", lambda e, A: e.update(entry_version=3), (), False),   # draft 7d: 2 is known
    ("a triangle wound inward", "NORMAL-INWARD", lambda e, A: A["T"].__setitem__(0, A["T"][0][[0, 2, 1]]), (), False),
    ("a non-canonical zero (-0.0 in X)", "ZERO", neg_zero, (), False),
    ("a wrong sha256 (entry.json changed after the index)", "JSON-SHA", lambda e, A: e.update(created_utc="x"), (), True),
    ("a group with no contact", "NO-CONTACT", pad_group, (), False),
    ("a check array inside Q", "CHECK-IN-Q", check_in_q, (), False),
    ("a stamp of the wrong class (image among the compared)", "STAMP-CLASS",
     lambda e, A: e["stamps"].update(image=e["recorded"].pop("image")), (), False)]
def noconv(e, A):
    """a converted build turned into a product one (round 7c fixture): one level when it has none (B), and F4's C with QC, QX
    re-made from its Q (a product entry holds F4's sequences; the offline C is a converted entry's only)."""
    e.update(converted_from=None, limit=dict(e["limit"], levels_um=e["limit"]["levels_um"] or [0.001]))
    if "C" in A:
        A["C"] = check_c(A["C"].shape[1], len(e["groups"]) - 1)
        for k in [k for k in A if k.startswith("Q_s")]:
            A["QC" + k[1:]], A["QX" + k[1:]] = np.einsum("ki,ij,kj->k", A["C"], A[k], A["C"]), A["C"] @ A[k]


NOCONV = noconv
CASES3 = [  # ROUND 3 (MAJOR-1, MAJOR-2): (the case, the word wanted, the plant, the index's change, the row's change, Developer)
    ("a segment twice (seg_s0's first row repeated)", "REFUSED SLOTS",
     lambda e, A: A.update(seg_s0=np.concatenate([A["seg_s0"], A["seg_s0"][:1]])), {}, {}, True),
    ("a product library (Test false) listing a converted build", "REFUSED CONVERTED", lambda e, A: None, {"Test": False},
     {"served": True}, True),
    ("a test library read without Developer", "REFUSED TEST-LIBRARY", lambda e, A: None, {}, {}, False),
    ("a product library whose key has no served build", "REFUSED SERVED", NOCONV, {"Test": False}, {}, True),
    ("control: that build served in a product library", "READ", NOCONV, {"Test": False}, {"served": True}, True)]


def seg_case(scratch):
    """the writer's half of MAJOR-1 (SCH-R15): an ownership file whose OwnershipGroup 2 differs from group 1: REFUSED-INPUT."""
    rows = open(os.path.join(E2E, "runs", "r6", "O4", "lib", "win", "w0003", "ownership.csv")).read().splitlines()
    k = next(i for i, r in enumerate(rows) if r.startswith("2,"))
    rows[k] = ",".join(rows[k].split(",")[:-1] + ["%.9f" % (float(rows[k].split(",")[-1]) + 1e-3)])
    p = os.path.join(scratch, "ownership-group2-differs.csv")
    with open(p, "w") as f:
        f.write("\n".join(rows) + "\n")
    try:
        seg_rows(p, 1)
        got = "WRITTEN"
    except SystemExit as x:
        got = str(x).split(" ")[0]
    return {"fault": "the writer: an OwnershipGroup's rows differ", "want": "REFUSED-INPUT", "got": got, "ok": got == "REFUSED-INPUT"}


def faults(store, scratch, name):
    """each case on its own copy of the build NAME (this round's round-6 window), in a scratch store whose index lists that
    build alone; the words of every listed build and key that are not READ (or the index's refusal) are the case's result."""
    import io
    idx = load_json(os.path.join(store, "process-library.json"))
    item = [it for it in idx["Entries3D"] if it["name"] == name][0]
    e0, A0 = read_build(store, item, idx, "3D")
    cases = [(w, "REFUSED " + n, p, df, st, {}, {}, True) for w, n, p, df, st in FAULTS] + \
        [(w, want, p, (), False, ixc, itc, dev) for w, want, p, ixc, itc, dev in CASES3]
    res = []
    for c, (what, want, plant, deflate, stale, ixc, itc, dev) in enumerate(cases):
        st = os.path.join(scratch, "case%02d" % c)
        shutil.rmtree(st, ignore_errors=True)
        d = os.path.join(st, item["name"])
        shutil.copytree(os.path.join(store, item["name"]), d)
        e, A = json.loads(json.dumps(e0)), {k: v.copy() for k, v in A0.items()}
        plant(e, A)
        with zipfile.ZipFile(os.path.join(d, "entry.npz"), "w") as z:
            for k, a in A.items():
                b = io.BytesIO()
                np.lib.format.write_array(b, a, allow_pickle=False)
                z.writestr(zipfile.ZipInfo(k + ".npy"), b.getvalue(),
                           compress_type=zipfile.ZIP_DEFLATED if k in deflate else zipfile.ZIP_STORED)
        e["npz_sha256"] = sha256(os.path.join(d, "entry.npz"))
        with open(os.path.join(d, "entry.json"), "w") as f:
            f.write(dumps(e))
        it = dict(item, entry_json_sha256=item["entry_json_sha256"] if stale else sha256(os.path.join(d, "entry.json")), **itc)
        with open(os.path.join(st, "process-library.json"), "w") as f:   # the case's index is a plant: not marked (SCH-R22)
            f.write(dumps(dict(idx, Entries3D=[it], Sections=[], **ixc)))
        try:
            words = read_library(st, developer=dev)[1]
            got = "; ".join(sorted({v for v in words.values() if v != "READ"})) or "READ"
        except Refused as r:
            got = "REFUSED " + r.name
        res.append({"fault": what, "want": want, "got": got, "ok": got == want})
    return res + [seg_case(scratch)]


# ---------------------------------------------------------------- I2's TESTS (SCH-R19): round trip, two processes, two faults
def records_items():
    """records made from fixed inputs: the 4,096-byte edge (problem.json 4,095 B kept, convergence.json 4,096 B compressed), a
    small JSON not of the three, an empty log, a 60-column table of 2,000 rows, 64 kB of noise (it grows when compressed)."""
    rng = np.random.default_rng(20261202)
    tab = "\n".join(",".join("%.17g" % v for v in row) for row in rng.standard_normal((2000, 60))).encode()
    return [("build.json", b"{}"), ("problem.json", b"[" + b"0," * 2046 + b"0]"), ("convergence.json", b" " * 4096),
            ("sources.json", b"{}"), ("legs/0.02/r/log", b""), ("legs/0.02/r/surface-response-matrix.csv", tab),
            ("legs/0.02/r/noise.bin", rng.bytes(1 << 16))]


def tree_files(d):
    return sorted(os.path.relpath(os.path.join(p, f), d) for p, _, fs in os.walk(d) for f in fs)


def records_test(store, scratch, name):
    """(1) the round trip of records_items; (2) the same records written by a second process: every file byte for byte equal;
    (3) on copies of the build NAME: an unplanted copy (READ) and the two planted faults, each refused by its name."""
    import subprocess
    st, items = os.path.join(scratch, "records-test"), records_items()
    a, b = os.path.join(st, "a"), os.path.join(st, "b")
    write_records(os.path.join(a, "records"), items)
    man = load_json(os.path.join(a, "records", MANIFEST))
    trip = check_records(a) == {n: hashlib.sha256(r).hexdigest() for n, r in items} and \
        all(read_record(a, n, man) == r for n, r in items)
    code = "import sys; sys.path.insert(0, %r); import schema2 as S; S.write_records(%r, S.records_items())" % (
        os.path.dirname(os.path.abspath(__file__)), os.path.join(b, "records"))
    subprocess.run([sys.executable, "-B", "-c", code], check=True)
    same = tree_files(a) == tree_files(b) and all(
        open(os.path.join(a, f), "rb").read() == open(os.path.join(b, f), "rb").read() for f in tree_files(a))
    res = {"round_trip": trip, "records": len(items), "two_processes_equal": same, "files": len(tree_files(a)),
           "stored": {r["name"]: [stored_name(r["name"], r["bytes"]), r["bytes"], r["stored_bytes"]] for r in man["records"]}}
    return res, record_faults(store, st, name)


def record_faults(store, st, name):
    """on copies of the build NAME, its first compressed record: unplanted (READ); one stored byte flipped (RECORD-SHA);
    re-compressed with a time in its header (RECORD-FORM); SCH-R20: level 9, time 0 (READ: another deflate's valid record);
    a name in its header (RECORD-FORM); one uncompressed byte flipped (RECORD-SHA); in the last four the manifest's
    stored_bytes and stored_sha256 made to match."""
    import io
    man0 = load_json(os.path.join(store, name, "records", MANIFEST))
    gz = [r for r in man0["records"] if stored_name(r["name"], r["bytes"]) != r["name"]][0]
    res = []
    for c, (what, want) in enumerate((("unplanted copy", "READ"), ("a stored byte flipped", "REFUSED RECORD-SHA"),
                                      ("a time in the gzip header (mtime 1764633600)", "REFUSED RECORD-FORM"),
                                      ("level 9, time 0 (another deflate)", "READ"),
                                      ("a name in the gzip header", "REFUSED RECORD-FORM"),
                                      ("one uncompressed byte flipped", "REFUSED RECORD-SHA"))):
        d = os.path.join(st, "fault%d" % c)
        shutil.copytree(os.path.join(store, name), d)
        p, man = os.path.join(d, "records", gz["name"] + ".gz"), man0
        data = data0 = open(p, "rb").read()
        raw = gzip.decompress(data)
        if c == 1:
            data = data[:20] + bytes([data[20] ^ 1]) + data[21:]
        if c == 2:
            data = gzip.compress(raw, compresslevel=6, mtime=1764633600)
        if c == 3:
            data = gzip.compress(raw, compresslevel=9, mtime=0)
        if c == 4:
            b = io.BytesIO()
            with gzip.GzipFile(filename=os.path.basename(gz["name"]), mode="wb", compresslevel=6, fileobj=b, mtime=0) as g:
                g.write(raw)
            data = b.getvalue()
        if c == 5:
            data = gzip.compress(raw[:5] + bytes([raw[5] ^ 1]) + raw[6:], compresslevel=6, mtime=0)
        if c >= 2:
            man = dict(man0, records=[dict(r, stored_bytes=len(data), stored_sha256=hashlib.sha256(data).hexdigest())
                                      if r is gz else r for r in man0["records"]])
        with open(p, "wb") as f:
            f.write(data)
        with open(os.path.join(d, "records", MANIFEST), "w") as f:
            f.write(dumps(man))
        try:
            check_records(d)
            got = "READ"
        except Refused as r:
            got = "REFUSED " + r.name
        res.append({"fault": "%s: %s" % (gz["name"], what), "want": want, "got": got, "ok": got == want,
                    "header": data[:10].hex(), "stored_differs": data != data0, "stored_bytes": len(data)})
    return res


def main(argv):
    lane = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    base, check = argv[0] == "--base", argv[0] == "--check"     # --check STORE SCRATCH OUT: read + cases, no conversion
    store, scratch, out = (argv[1], None, None) if base else argv[1:4] if check else argv[:3]
    for p in (store, scratch) if not base else (store,):
        if not os.path.abspath(p).startswith(lane + os.sep):
            raise SystemExit("STORE and SCRATCH must lie inside this lane: %s" % p)
    if base:                                                   # the review battery's base: the five written afresh
        if os.path.exists(store):
            raise SystemExit("REFUSED-EXISTS " + store)
        print(json.dumps({k: v["name"] for k, v in convert(store).items()}, indent=1))
        return
    w3 = os.path.join(E2E, "runs", "r6", "O4", "lib", "win", "w0003", "lib.json")
    res = {"convert": json.load(open(out))["convert"] if check else convert(store)}   # --check keeps the run's record
    res["read"] = read_library(store, developer=True)[1]
    name = max(n for n in res["read"] if n.startswith("3d/%s/converted-e2e-r6/" % sha256(w3)))   # the newest w0003 build
    res["faults"] = faults(store, scratch, name)
    cut = max(n for n in res["read"] if "/converted-bld-cut/" in n)          # the newest bld-cut build: problem.json.gz
    res["records_test"], res["record_faults"] = records_test(store, scratch, cut)
    shutil.rmtree(scratch)
    res["summary"] = {"read_back": sum(v == "READ" for v in res["read"].values()), "listed": len(res["read"]),
                      "five_read_back": sum(res["read"].get(v["name"]) == "READ" for v in res["convert"].values()),
                      "cases_as_wanted": sum(f["ok"] for f in res["faults"]), "cases": len(res["faults"]),
                      "five_records_read_back": sum(v.get("records_read_back") is True for v in res["convert"].values()),
                      "records_round_trip": res["records_test"]["round_trip"],
                      "records_two_processes_equal": res["records_test"]["two_processes_equal"],
                      "record_faults_as_wanted": sum(f["ok"] for f in res["record_faults"]), "record_faults": len(res["record_faults"])}
    with open(out, "w") as f:
        f.write(dumps(res))
    print(json.dumps(res["summary"]))
    for f in res["faults"] + res["record_faults"]:
        print("%-58s want %-20s got %s" % (f["fault"][:58], f["want"], f["got"]))


if __name__ == "__main__":
    main(sys.argv[1:])
