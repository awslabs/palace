# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The store of a 2D section build: one BUILD of the library written as the shared schema
page rules it (v1/lanes/idv2-schema/SCHEMA.md, the page of record at draft 7f = 7e with the
rule version 10a-19i (ruling RV-R2), sha256 1a66a769baff782d00dcf16645ed09d6b9f909a3b549e58900e23a8d1fe950dd; its
F4 as ruling SCH-R49 makes it: the check drives' lift weights 0 or 1; page sections cited).

A build is the directory sections/<sha>/<recipe version>/<profile stamp>/<limit
form>/b<NNNN> (I1) holding entry.json (B), entry.npz (F: numpy.savez, every member stored,
functions as rows: xy, s, group, L, Z, w and the served Q_s0_<T> in J per 1-um slice) and
records/ (I2: one stored file a record, <name>.gz by gzip level 6 with header time 0 and no
name, the small build.json and convergence.json as they are, and records/manifest.json; a
record's identity is the sha256 of its uncompressed bytes), written as <target>.partial and
renamed (C5): nothing stored is ever replaced; a re-make is a new serial with supersedes. A
NOT-BUILT build is stored with its basis and no Q (X1), a WALL section in the same form, as
a state with not_built null (X4, SCH-R23: the basis only where a model was made, else no
entry.npz). The dispatch lock <store>/.lock/<sha> (an atomic mkdir) lets one driver build a
sha at a time. THE INDEX IS NOT WRITTEN HERE (I3, Z5 (b); ruling P10AE-R17): after each
batch the store calls THE ONE INDEX WRITER, the job driver's, through publish_batch(store,
rows, index_writer): rows are the batch's Sections rows {key, name, entry_json_sha256,
state, served, rank} (I3; index_row, served false); the writer takes <store>/.lock/index by
an atomic mkdir, reports a stale lock and never breaks it, lists again every stored build no
row names, marks each key's served build (SCH-R22: the newest BUILT, else WALL, else NOT-
BUILT; one Changes row a change) and rewrites process-library.json as .partial + rename.
write_file writes entry.json and entry.npz; write_records writes the records and read_record
reads one back (I2). THE PAGE'S LINES: C5 l.21 (atomic write), B l.47-73 (entry.json), F1-F2
l.75-116 (entry.npz), G2 l.121 (groups), N5 l.154 (the knots counterclockwise), S1 l.157
(one slot), Q1-Q2 l.166-176 (limit, convergence), I1-I3 l.178-211 (names, THE RECORDS
l.186-196, THE INDEX AND ITS ONE WRITER l.197-211), X l.212-225 (NOT-BUILT), T1-T2 l.227-243
(stamps), P2-P3 l.254-266 (the entry writer and the trace tool: their calls and exit words),
R l.280-298 (the checks), Z5 (b) l.325 (the one index-writer function)."""

import argparse
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import socket
import time
import zlib
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np

from limit import exponents as LE
from limit import forms as LF
from limit import stamps as LS
from devcut import cellread
from devcut import recipe as DR
from devcut.entry import RULE_VERSION   # RV-R2 (b): the builders' one rule version
from devcut.recipe import MODE_COUNT, MODE_COUNT_CAUSE   # P10BC-R85 (3): the one count and its one cause

from . import build as B
from . import drive as DV
from . import gates2d as GT
from . import mesh2d as MH
from . import smp as S
from . import stations as STN

PAGE_SHA256 = "1a66a769baff782d00dcf16645ed09d6b9f909a3b549e58900e23a8d1fe950dd"  # 7f
RECIPE_VERSION = "p10a-2.1.0"  # F6: moves with F4 (the check drives, QC, QX and C); 2.1.0: the one mode count (P10BC-R85 (3))
RECIPE_VERSION_V2 = "p10a-2.2.0"  # I1: a version-2 section (2.1.0 + the thick legs' CellMatrix key and F8's arrays)
TYPES = ("SA", "MS", "MA")
PROFILE_KEYS = (
    "MetalThickness",
    "OveretchDepth",
    "SidewallAngle",
    "TopRoundingRadius",
    "BottomRoundingRadius",
)
# The page's one cause list (X2) of each cause the build names (WALL is a state, B).
CAUSE_OF = {
    "MESHER": "MESH-GATE",
    "GATE-Gn": "MESH-GATE",
    "SOLVE": "LEG",
    "SIGNAL-TWICE": "LEG",
    "LIMIT": "LEG",
    "CONVERGENCE": "CONVERGENCE",
    "PROFILE": "PROFILE",
    "CHECK-ROWS": "CONDUCTORS",  # X2: more basis rows than F4's precondition (SCH-R47)
}
CHAIN_WORD = {"CHECK-ROWS": "drive:CHECK-ROWS"}  # X2's chain word of a cause with no leg
# The section builder's constants stamped on every entry (T1): sections are built with
# perfect conductors and no crack.
METAL_LAW, CRACK_FORM = "PEC", "NONE"


def sha256_of(data):
    return hashlib.sha256(data).hexdigest()


def write_file(root, name, data):
    """THE ONE WRITER OF A STORED FILE (records and entry files alike): data (bytes) at
    root/name; returns (name, bytes, sha256). An existing file is refused (C5)."""
    path = os.path.join(root, name)
    if os.path.exists(path):
        raise FileExistsError("REFUSED-EXISTS %s" % path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    return name, len(data), sha256_of(data)


def dumps(obj):
    """C2: sorted keys, indent 1, no NaN or Infinity."""
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False).encode()


def finite_json(obj):
    """(obj with every non-finite number made null, their count): the one sanitizer of the
    records (P10AE-R18; a drive with no geometric tail has b_conv = inf)."""
    n = 0

    def walk(x):
        nonlocal n
        if isinstance(x, float) and not math.isfinite(x):
            n += 1
            return None
        if isinstance(x, dict):
            return {k: walk(v) for k, v in x.items()}
        return [walk(v) for v in x] if isinstance(x, (list, tuple)) else x

    return walk(obj), n


def record_json(obj):
    """A JSON record through finite_json, the count of its nulled numbers stated in it."""
    clean, n = finite_json(obj)
    return dumps(dict(clean, non_finite_to_null=n))


# I2: the small JSON records kept as they are below this size; every other record <name>.gz.
RECORDS_KEPT, RECORDS_KEPT_BELOW, MANIFEST = (
    ("build.json", "convergence.json", "problem.json"),
    4096,
    "manifest.json",
)


class RecordRefused(ValueError):
    """A record that does not read back as listed: RECORD-SHA or RECORD-FORM (I2)."""

    def __init__(self, check, reason):
        super().__init__("%s: %s" % (check, reason))
        self.name = check


def stored_name(name, nbytes):
    """I2: the stored file of the record name (its path under records/) of nbytes bytes."""
    return name if name in RECORDS_KEPT and nbytes < RECORDS_KEPT_BELOW else name + ".gz"


def write_records(rdir, items):
    """THE ONE WRITER OF A BUILD'S RECORDS (I2): items [(name, bytes)], one stored file each
    (gzip level 6, header time 0 and no name, unless kept), then manifest.json with each
    record's uncompressed and stored bytes and sha256, rows by name. Returns the manifest.
    """
    rows = []
    for name, raw in sorted(items):
        sname = stored_name(name, len(raw))
        data = raw if sname == name else gzip.compress(raw, compresslevel=6, mtime=0)
        write_file(rdir, sname, data)
        rows.append({"name": name, "bytes": len(raw), "sha256": sha256_of(raw)})
        rows[-1].update(stored_bytes=len(data), stored_sha256=sha256_of(data))
    man = {"records_version": 1, "records": rows}
    write_file(rdir, MANIFEST, dumps(man))
    return man


def read_record(rdir, name, man):
    """THE ONE READER OF A RECORD (I2): its uncompressed bytes, or RecordRefused: RECORD-SHA
    (listed not once, missing, the stored or the uncompressed byte count or sha256 not as
    listed) or RECORD-FORM (a .gz whose 10-byte header is not 1f 8b, method 8, time 0, no
    extra, name or comment and no reserved flag, or that does not decompress). A record's
    identity is its uncompressed sha256: a re-compression is never compared."""
    rows = [r for r in man["records"] if r["name"] == name]
    if len(rows) != 1:
        raise RecordRefused("RECORD-SHA", "%s listed %d times" % (name, len(rows)))
    row, path = rows[0], os.path.join(rdir, stored_name(name, rows[0]["bytes"]))
    if not os.path.isfile(path):
        raise RecordRefused("RECORD-SHA", "%s missing" % path)
    with open(path, "rb") as f:
        data = f.read()
    if len(data) != row["stored_bytes"] or sha256_of(data) != row["stored_sha256"]:
        raise RecordRefused("RECORD-SHA", "%s: the stored file" % name)
    kept = stored_name(name, row["bytes"]) == name
    if not kept and (
        len(data) < 10
        or data[:3] != b"\x1f\x8b\x08"
        or data[3] & 0xFC
        or data[4:8] != bytes(4)
    ):
        raise RecordRefused(
            "RECORD-FORM", "%s: the gzip header %s" % (name, data[:10].hex())
        )
    try:
        raw = data if kept else gzip.decompress(data)
    except (OSError, EOFError, zlib.error) as err:
        raise RecordRefused("RECORD-FORM", "%s: not gzip (%s)" % (name, str(err)[:60]))
    if len(raw) != row["bytes"] or sha256_of(raw) != row["sha256"]:
        raise RecordRefused("RECORD-SHA", "%s: the uncompressed file" % name)
    return raw


def profile_stamp(smp):
    """I1: sha16 of the five profile numbers as floats, compact JSON."""
    p = smp["profile"]
    five = [float(p[k]) for k in ("t", "oe", "angle_deg", "r_top", "r_bot")]
    return sha256_of(json.dumps(five, separators=(",", ":")).encode())[:16]


def groups_field(smp, order):
    """B: one row a group in the canonical order: kind, served (holds the own edge's metal),
    the sheets it lies on (0 own, 1 facing): information, never an index."""
    kinds = {g["id"]: g["kind"] for g in smp["groups"]}
    on = {g: set() for g in order}
    for sheet, ivs in (
        (0, smp["own"]),
        (1, smp["facing"]["intervals"] if smp["facing"] else []),
    ):
        for _, _, _, g in ivs:
            on[g].add(sheet)
    served = {g for x0, _, kind, g in smp["own"] if kind == "OWN"}
    rows = []
    for k, g in enumerate(order):
        kind = kinds[g] if kinds[g] in ("GROUND", "OTHER") else "OWN"
        rows.append(
            {"group": k, "kind": kind, "served": g in served, "sheets": sorted(on[g])}
        )
    return rows


def k_cause(smp, K):
    """B: the builder's K_cause: the one count's (devcut.recipe.MODE_COUNT_CAUSE, P10BC-R85 (3)) at the one count, NONE at
    80 (a recipe's explicit K); S1.60's triggers decide nothing."""
    if K not in (80, MODE_COUNT):
        raise ValueError("REFUSED-INPUT K %r: the page stores 80 or 160 (B)" % K)
    return MODE_COUNT_CAUSE if K == MODE_COUNT else "NONE"


def station_record(station, rec, smp):
    """P10AE-R32, R33: the representative station's record, required, of the product's
    station file (in ANY library: a record of base 13's adapter is never stored); returns
    the stored K and K_cause (the side that gave the stored K, the product's on a tie) and
    the K_check."""
    if station is None or station.get("substrate_side") not in (-1, 1):
        raise ValueError(
            "SHEET-SIDE: the station's substrate side %r"
            % (station or {}).get("substrate_side")
        )
    if station.get("source") != STN.SCHEMA_P3B:
        raise ValueError(
            "K-RECORD: a record not of the product's station file: %r"
            % station.get("source")
        )
    ok = type(station.get("K")) is int and type(station.get("K_grow")) is float
    ok = ok and math.isfinite(station["K_grow"]) and station["K_grow"] >= 0.0  # P10AE-R39
    if not (
        ok and station.get("K_cause") in STN.K_CAUSES and station.get("metal_definition")
    ):
        raise ValueError("K-RECORD: the station's record %r" % station)
    if (station["K"] == 160) != (station["K_cause"] != "NONE") or station["K"] not in (
        80,
        160,
    ):
        raise ValueError(
            "K-RECORD: K %r with K_cause %r" % (station["K"], station["K_cause"])
        )
    own = MODE_COUNT
    builder = {"K": own, "K_cause": k_cause(smp, own)}
    product = {"K": station["K"], "K_cause": station["K_cause"]}
    K = rec.get("K", own)
    if K != MODE_COUNT:  # P10BC-R97 (3), MINOR-3: a section stores the one count only (a recipe's explicit K is no entry's)
        raise ValueError("K-COUNT: the build's K %r is not the one count %d" % (K, MODE_COUNT))
    if K < station["K"]:
        raise ValueError(
            "K-RECORD: the stored K %d below its record's %d" % (K, station["K"])
        )
    cause = product["K_cause"] if K == station["K"] else k_cause(smp, K)
    word = "AGREE" if builder == product else "DISAGREE"
    return K, cause, {"product": product, "builder": builder, "word": word}


def entry_arrays(arr, smp, order, nl, built):
    """F2 in the page's layout: the knots (xy with one canonical zero, s, group in the
    canonical numbering), the basis as ROWS (L: the lifts in group order 1..G-1, Z: the
    modes), w, and for a BUILT build the served Q of each Type over those rows, the checks'
    QC and QX (F4) and their weights C (drive.check_weights)."""
    m, K = {g: k for k, g in enumerate(order)}, arr["Z"].shape[1]
    perm = DV.stored_rows(smp, dict.fromkeys(g for g in m if g != smp["reference"]), K)
    out = {
        "xy": np.asarray(arr["xy"], float) + 0.0,
        "s": np.asarray(arr["s"], float) + 0.0,
        "group": np.array(
            [m[g] if g >= 0 else -1 for g in arr["group"].tolist()], np.int32
        ),
        "L": np.ascontiguousarray(np.asarray(arr["L"]).T[perm[: len(order) - 1]]),
        "Z": np.ascontiguousarray(np.asarray(arr["Z"]).T),
        "w": np.asarray(arr["w"], float),
    }
    if built:  # F4: QC at the checks' own columns 0, 1; QX over the rows from column 2
        out["C"], x, nd = DV.check_weights(nl, K), B.CHECK_SUFFIX, nl + K
        for t in TYPES:
            q, X = arr["%s@served" % t], arr["%s%s@served" % (t, x)]
            out["Q_s0_%s" % t] = np.ascontiguousarray(q[np.ix_(perm, perm)])
            out["QC_s0_%s" % t] = np.array([X[0, 0], X[1, 1]])
            out["QX_s0_%s" % t] = np.ascontiguousarray(X[:, 2 : 2 + nd][:, perm])
    if built and "cell-D" in arr:  # F8: the cell form over the same stored rows as Q (build.cell_arrays)
        out.update(D_s0=np.ascontiguousarray(arr["cell-D"][np.ix_(perm, perm)]))
        out.update({"DX_s0": np.ascontiguousarray(arr["cell-DX"][:, perm])} if "cell-DX" in arr else {})
        out.update({"EC": np.asarray(arr["cell-EC"], float)} if "cell-EC" in arr else {})  # the present (MINOR-4)
        out.update({"%s_s0" % k: np.asarray(arr["cell-" + k], float) for k in ("DC", "DB", "VC", "VM", "VR", "MR")
                    if "cell-" + k in arr})
    return out


def _finite(x):
    """A stored number: None where the record's value is infinite (b_conv at r >= 1; C2)."""
    x = float(x)
    return x if np.isfinite(x) else None


def convergence_field(record):
    """Q2 from limit's convergence record: per Type at the summed form, graded (SA, MS) or
    recorded (MA), verdict PASS, REFUSED (graded) or NOT-CONVERGED (MA: served, flagged)."""
    types = {}
    for t in TYPES:
        r, graded = record["types"][t], t in record["graded_types"]
        summed = r["summed"]
        verdict = "PASS" if r["converged"] else ("REFUSED" if graded else "NOT-CONVERGED")
        types[t] = {"graded": graded, "verdict": verdict}
        types[t].update({k: _finite(summed[k][0]) for k in ("delta", "r", "b_conv")})
    return {
        "eps_conv": float(record["eps_conv"]),
        "r_bar": float(record["r_max"]),
        "types": types,
    }


def limit_field(form, levels_um, exponents):
    """Q1: the library's form, every level built (finest last), the exponents at full
    precision ({type: rate}; null under NONE)."""
    rates = None if form == "NONE" else {t: float(exponents[t]) for t in TYPES}
    return {"form": form, "levels_um": [float(h) for h in levels_um], "exponents": rates}


def stamps_field(smp, rule_version, t_R):
    """T1, THE MAP OF limit/'s STAMP NAMES TO THE PAGE'S (one place; limit/ unchanged):
    Fabrication.{the five} -> profile; Fabrication.SubstratePermittivity ->
    substrate_permittivity; Layers {T: [Thickness, Permittivity]} -> interface_layers {T:
    {Thickness, Permittivity}}; the SMP's R -> R_um; the builder's PEC / no crack ->
    metal_law, crack_form; the library's rule version and t (in R) -> rule_version, t_R.
    (LimitForm, Levels, Exponents -> limit; ConvergenceBar, Convergence -> convergence;
    ThinLeg, Check, Builder -> records/build.json.)"""
    proc = S.process(smp)
    fab, layers = LS.fabrication_field(proc), LS.layers_field(proc)
    return {
        "profile": {k: float(fab[k]) for k in PROFILE_KEYS},
        "interface_layers": {
            t: {"Thickness": float(layers[t][0]), "Permittivity": float(layers[t][1])}
            for t in TYPES
        },
        "substrate_permittivity": float(fab["SubstratePermittivity"]),
        "R_um": float(smp["R"]),
        "length_unit": "um",
        "t_R": float(t_R),
        "metal_law": METAL_LAW,
        "crack_form": CRACK_FORM,
        "rule_version": str(rule_version),
    }


def tree_sha(d):
    """P1, Z5 (l): sha256 of the sorted lines '<sha256>  <file>' of the package's *.py
    files and '<sha256>  limit/<file>' of its sibling limit/'s, which make the served Q."""
    lines = []
    for pre, root in (("", d), ("limit/", os.path.join(os.path.dirname(d), "limit"))):
        for f in sorted(os.listdir(root)):
            if f.endswith(".py"):
                with open(os.path.join(root, f), "rb") as fh:
                    lines.append("%s  %s%s" % (sha256_of(fh.read()), pre, f))
    return sha256_of(("\n".join(sorted(lines)) + "\n").encode())


def recipe_constants():
    """The builder's named constants (T2: recorded; refused at build by the builder's
    check)."""
    return {
        "recipe_version": RECIPE_VERSION,
        "size_rule": [MH.GROWTH, MH.H_NEAR, MH.H_FAR, MH.D_FAR],
        "trace": [DV.SPACING_PER_A, DV.GRADE_FACTOR, DV.GRADE_SPANS],
        "gates": [GT.SICN_FLOOR, GT.N_FILM, GT.N_OE, GT.N_GAP, GT.H_R, GT.N_EL_MAX],
        "order": B.ORDER,
        "box_a_R": S.A_R,
        "quantum_um": S.QUANTUM_UM,
    }


def record_files(work, rec):
    """I2's records as [(name under records/, bytes)]: build.json (the build record),
    convergence.json (per probe and per drive), sources.json (the wall operator's
    eigenvalues), and per solve legs/<level um>/<leg>/ its configuration, response matrices,
    Palace's record and log (the last attempt's; a first attempt that was retried under
    retried/legs/)."""
    out = [("build.json", record_json(rec))]
    attempts = rec.get("attempts", [])
    if attempts and "convergence" in attempts[-1]:
        out.append(("convergence.json", record_json(attempts[-1]["convergence"])))
    path = os.path.join(work, "build.npz")
    if os.path.exists(path):
        w = np.load(path)["w"]
        out.append(("sources.json", dumps({"w": [float(x) for x in w], "K": rec.get("K")})))
    for i, a in enumerate(attempts):
        adir = work if i == 0 else os.path.join(work, "retry")
        top = "legs" if i == len(attempts) - 1 else "retried/legs"
        for lg in a["legs"]:
            for sv in lg.get("solves", []):
                for rel in sv.get("records", []):
                    with open(os.path.join(adir, rel), "rb") as f:
                        data = f.read()
                    name = "%s/%g/%s/%s" % (
                        top,
                        lg["h_um"],
                        sv["tag"],
                        os.path.basename(rel),
                    )
                    out.append((name, data))
    c = rec.get("cell") or {}
    for L in c.get("levels", []):  # I2 (SCH-R52): each keyed level's cell record (information, no check)
        out.append(("legs/%g/%s/cell.json" % (L["level_um"], L["leg"]), record_json(dict(L, VR=c["VR"], MR=c["MR"]))))
    return out


def state_of(rec, smp):
    """(state, not_built) of a build: BUILT, WALL (a section holding a dielectric step the
    wall section does not serve by its geometry: smp.wall_cause, the far ring or the switch
    off; in X1's form with not_built null: X4, SCH-R23), or NOT-BUILT with its cause (X2).
    A station's rate is not the entry's: the plan holds a steep one (P10AE-R36)."""
    if rec["status"] == "BUILT":
        held = smp.get("walls") and S.wall_cause(smp["walls"], smp["R"], smp["a"])
        return ("WALL" if held else "BUILT"), None
    cause = rec["causes"][0]
    if cause == "WALL":
        return "WALL", None
    chain, words = [], {}
    for a in rec.get("attempts", []):
        for lg in a["legs"]:
            words[lg["tag"]] = lg["status"] if lg["status"] != "NOT BUILT" else lg["cause"]
            for sv in lg.get("solves", []):
                words[sv["tag"]] = (
                    sv["status"] if sv["status"] != "NOT BUILT" else sv["cause"]
                )
                if sv["status"] == "NOT BUILT":
                    chain.append("a%d:%s:%s" % (a["attempt"], sv["tag"], sv["cause"]))
            if lg["status"] == "NOT BUILT" and not lg.get("solves"):
                chain.append("a%d:%s:%s" % (a["attempt"], lg["tag"], lg["cause"]))
        if "convergence" in a and a["convergence"]["refused_types"]:
            chain.append(
                "a%d:CONVERGENCE:%s"
                % (a["attempt"], ",".join(a["convergence"]["refused_types"]))
            )
    node_h = float(rec.get("core_s", 0.0)) / 3600.0 / 64.0
    nb = {
        "cause": CAUSE_OF[B.cause_of(cause)],
        "chain": chain or [CHAIN_WORD.get(cause, cause)],
        "end_words": words,
    }
    nb["node_h"] = node_h
    return "NOT-BUILT", nb


def build_trace_manifest(traces):
    """B4: the build's own manifest of its traces (drive.TRACE_MANIFEST), carried in the entry's
    proof: it names every model trace of the work's traces/ (a device drive is a comparison,
    not part of the model) by the sha256 its file holds; else TRACE-MANIFEST."""
    if not os.path.isfile(os.path.join(traces, DV.TRACE_MANIFEST)):
        raise ValueError("TRACE-MANIFEST: the build wrote none")
    man = DV.read_trace_manifest(traces)
    model = sorted(f for f in os.listdir(traces) if f != DV.TRACE_MANIFEST and not f.startswith("device"))
    if sorted(man) != model:
        raise ValueError("TRACE-MANIFEST: it names %d files, traces/ holds %d" % (len(man), len(model)))
    for f in model:
        with open(os.path.join(traces, f), "rb") as fh:
            if sha256_of(fh.read()) != man[f]:
                raise ValueError("TRACE-MANIFEST: %s does not hold its sha256" % f)
    return man


def entry_json(work, rec, smp, library, rank, state, not_built, station=None):
    """B: entry.json of one build (name, serial, supersedes, npz_sha256 set at publish);
    station: the representative station's record (station_record)."""
    K, K_cause, rec["K_check"] = station_record(station, rec, smp)
    order, proc = DV.group_order(smp), S.process(smp)
    a, legs = float(smp["a"]), rec.get("attempts", [{}])[-1].get("legs", [])
    conv = rec.get("attempts", [{}])[-1].get("convergence")
    levels = rec.get("levels_um") or B.built_levels(
        B.Recipe(library.limit_form, library.levels_um)
    )
    traces = os.path.join(work, "traces")
    manifest = build_trace_manifest(traces) if os.path.isdir(traces) else {}
    version = entry_version_of(smp, library)
    e = {
        "entry_version": version,
        "family": "SECTION",
        "kind": "section",
        "key": rec["sha"],
    }
    e.update(
        name=None, build_serial=None, supersedes=None, state=state, not_built=not_built
    )
    e.update(flags=[f for f in S.states(smp) if f == S.CLIPPED_BOX], converted_from=None)
    e.update(
        npz_sha256=None, box={"lo": [-a, -a], "hi": [a, a]}, groups=groups_field(smp, order)
    )
    e.update(rep_conductors=[[int(g)] for g in order], slots=1, owned_slots=1)
    e.update(
        K=K,
        K_cause=K_cause,
        convergence=None if conv is None else convergence_field(conv),
    )
    e["limit"] = limit_field(library.limit_form, levels, LE.exponents(proc))
    e["stamps"] = stamps_field(smp, library.rule_version, library.t_R)
    e["recorded"] = recorded_field(rec, legs, work)
    e["recorded"]["metal_definition"] = station["metal_definition"]
    e["substrate_side"] = station["substrate_side"]  # the preflight's, copied (SCH-R36)
    e["proof"] = {
        "builder_source_sha256": tree_sha(os.path.dirname(os.path.abspath(__file__)))
    }
    e["proof"].update(trace_tool="sections2d.store.make_traces " + RECIPE_VERSION)
    e["proof"]["trace_manifest"] = manifest
    rec_K = {k: station[k] for k in ("K", "K_cause", "K_grow")}
    if version == 2:  # draft 7e's B: the one count, ONE-COUNT, its record's alike (P6-R54 (B)); the cell stamp (F8 (3))
        if K != MODE_COUNT:
            raise ValueError("MODE-COUNT: a version-2 section's K %r is not the one count %d" % (K, MODE_COUNT))
        e.update(K=K, K_cause=DR.MODE_COUNT_CAUSE_V2, cell=cell_stamp(rec, state, e["stamps"]["R_um"]))
        rec_K.update(K=K, K_cause=DR.MODE_COUNT_CAUSE_V2)
    e.update(smp=dict(S.identity(smp), **rec_K), rank=rank, box_of=None)
    e["created_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return e


def cell_stamp(rec, state, R_um):
    """F8 (3): a version-2 section's cell stamp from its build record's cell (build.cell_arrays; the gate G-CELL without an
    array); null on a NOT-BUILT or WALL entry, or a BUILT one built without the key (D-ABSENT)."""
    c = rec.get("cell") or {}
    if state != "BUILT" or c.get("gate") not in ("PASS", "G-CELL"):
        return None
    return dict(cellread.STAMP_WORDS, R_um=R_um, quadrature=B.QUADRATURE_2D, gate=c["gate"],
                routine_version=c.get("routine_version") or "not run (gate G-CELL)")


@dataclass(frozen=True)
class Library:
    """The library's choices a build is stored under: its one limit form and the stamped
    levels, the identification rule version and the matching tolerance t (in R)."""

    limit_form: str
    levels_um: tuple
    rule_version: str
    t_R: float = 0.02
    entry_version: int = DR.ENTRY_VERSION   # F6: 2 stores F8's cell arrays (page 7e) where the section is straight


def entry_version_of(smp, library):
    """F6: a section's entry_version in LIBRARY: the library's; a curved section too (P10BC-R104, MINORS-OWED 57: the cut-cell
    routine weights a body of revolution's rule by 2 pi r since decision 2545). SMP: kept for the callers' one signature."""
    return 2 if library.entry_version == 2 else 1


def recipe_version_of(version):
    """I1: the recipe version naming a section's entry (p10a-2.2.0 for a version-2 entry)."""
    return RECIPE_VERSION_V2 if version == 2 else RECIPE_VERSION


def recorded_field(rec, legs, work):
    """T2, recorded only: the Palace binary, the tools, threads, platform, ranks, each leg's
    mesh sha256, the inputs' sha256, the recipe's constants."""
    solves = [sv for lg in legs for sv in lg.get("solves", [])]
    with open(os.path.join(work, "smp.json"), "rb") as f:
        smp_sha = sha256_of(f.read())
    return {
        "image": rec.get("palace", {}),
        "tools": rec.get("tool_versions", {}),
        "threads": {"OMP_NUM_THREADS": "1", "gmsh": 1},
        "platform": rec.get("platform", ""),
        "ranks": solves[0]["nproc"] if solves else None,
        "mesh_sha256": {lg["tag"]: lg["mesh_sha256"] for lg in legs if "mesh_sha256" in lg},
        "inputs_sha256": {"smp.json": smp_sha},
        "recipe_constants": recipe_constants(),
    }


def member_names(state, cell=False):
    """F2's members of a section entry: the basis, and of a BUILT build only the served Q,
    the checks' QC and QX and their weights C (F4; NOT-BUILT and WALL: the basis only, X1,
    X4); CELL (a version-2 entry whose gate is PASS): F8's arrays of sub-slot 0 and EC."""
    names = ["xy", "s", "group", "L", "Z", "w"]
    if state != "BUILT":
        return names
    f8 = ["%s_s0" % a for a in ("D", "DC", "DX", "DB", "VC", "VR", "VM", "MR")] + ["EC"] if cell else []
    return names + ["%s_s0_%s" % (a, t) for a in ("Q", "QC", "QX") for t in TYPES] + ["C"] + f8


def check_entry(e):
    """The writer's and the trace tool's checks of entry.json's fields (B, R1; SCH-R24,
    R25): FIELD-TYPE (a level not a finite number; not_built filled unless the state is
    NOT-BUILT, or null when it is) and LEVELS (a level of zero or less, or the levels not
    strictly decreasing). Returns the first failure's name or None."""
    lv = e["limit"]["levels_um"]
    if not all(type(h) in (int, float) and math.isfinite(h) for h in lv):
        return "FIELD-TYPE"
    if any(h <= 0.0 for h in lv) or any(a <= b for a, b in zip(lv, lv[1:])):
        return "LEVELS"
    if (e["state"] == "NOT-BUILT") != (e["not_built"] is not None):
        return "FIELD-TYPE"
    return None


def check_arrays(A, e, floor_of=None):
    """The writer's checks of the section R lines on its own arrays before the rename (P2):
    ZERO (C3), INDEX and GROUPS (R5), NORMAL-INWARD (N5), BASIS and ORTHONORMAL (R8),
    SYMMETRY, CHECK (check_rows) and NONFINITE (R9, R3). Returns the first failure's name or
    None."""
    xy, g, G = A["xy"], A["group"], len(e["groups"])
    if any(np.signbit(v) and v == 0.0 for v in xy.ravel()) or not all(
        map(np.isfinite, xy.ravel())
    ):
        return "ZERO"
    if (
        g.min() < -1
        or g.max() > G - 1
        or [r["group"] for r in e["groups"]] != list(range(G))
    ):
        return "INDEX"
    if (
        any(r["kind"] == "GROUND" for r in e["groups"])
        and e["groups"][0]["kind"] != "GROUND"
    ):
        return "GROUPS"
    lo, hi, nxt = (
        np.asarray(e["box"]["lo"]),
        np.asarray(e["box"]["hi"]),
        np.roll(xy, -1, axis=0),
    )
    on_box = np.any((np.abs(xy - lo) <= 1e-6) | (np.abs(xy - hi) <= 1e-6), axis=1).all()
    if not on_box or 0.5 * np.sum(xy[:, 0] * nxt[:, 1] - nxt[:, 0] * xy[:, 1]) <= 0.0:
        return "NORMAL-INWARD"
    for k in range(1, G):
        on, other = g == k, (g >= 0) & (g != k)
        if not (np.all(A["L"][k - 1][on] == 1.0) and np.all(A["L"][k - 1][other] == 0.0)):
            return "BASIS"
    if np.any(A["Z"][:, g >= 0] != 0.0):
        return "BASIS"
    M, _ = DV.trace_fem({"s": A["s"], "perimeter": 8.0 * e["box"]["hi"][0]})
    if np.abs(A["Z"] @ M @ A["Z"].T - np.eye(len(A["Z"]))).max() > 1e-10:
        return "ORTHONORMAL"
    for t in TYPES if "Q_s0_SA" in A else ():
        Q = A["Q_s0_%s" % t]
        if not np.all(np.isfinite(Q)) or np.abs(Q - Q.T).max() > 1e-12 * np.abs(Q).max():
            return "SYMMETRY"
    if (e.get("cell") or {}).get("gate") == "PASS":  # P10BC-R109 (MINORS-OWED 70): F8 whole, finite
        f8 = set(member_names(e["state"], cell=True)) - set(member_names(e["state"]))
        sub = cellread.SUB_SLOT_ARRAYS
        have = {k for k in A if k == "EC" or re.fullmatch(r"(%s)_s\d+" % "|".join(sub), k)}
        if have != f8:
            return "MEMBER-MISSING" if f8 - have else "MEMBER-EXTRA"
        if not all(np.all(np.isfinite(A[k])) for k in sorted(f8)):
            return "NONFINITE"
    return check_rows(A, floor_of) if "C" in A else None


def check_rows(A, floor_of=None):
    """R9 CHECK on a BUILT section's arrays (F4 as SCH-R49 rules it): C bit for bit the
    weights of drive.check_weights over at most CHECK_ROWS_MAX rows; c_k^T Q c_k = QC[k]
    within 1e-9 |QC[k]| and (c_k^T Q)_j = QX[k, j] within 1e-9 sqrt(|QC[k]| |Q_jj|), every
    Type and row read. Returns NONFINITE, CHECK, CHECK-FLOOR or None. CHECK-FLOOR (rulings
    P10S-R2, R4): EVERY failing reading's bound from the digits its inputs were written with
    exceeds its bar (one decidable failure: CHECK): with floor_of(t) = (HQ, HQC, HQX), the
    bounds of Type t's served entries (floor_reader), the bound of c^T Q c = QC is |c|^T HQ
    |c| + HQC and of (c^T Q)_j = QX_j is (|c|^T HQ)_j + HQX_j (floor_of None: every failure
    reads CHECK). Never stored either way."""
    nl, K = len(A["L"]), len(A["Z"])
    want = DV.check_weights(nl, K)
    if nl + K > DV.CHECK_ROWS_MAX or A["C"].shape != want.shape:
        return "CHECK"
    if not np.array_equal(A["C"].view(np.uint64), want.view(np.uint64)):
        return "CHECK"
    floors = []  # one per failing reading: True where its bound from the written digits exceeds its bar
    for t in TYPES:
        Q, QC, QX = (A["%s_s0_%s" % (a, t)] for a in ("Q", "QC", "QX"))
        if not (np.all(np.isfinite(QC)) and np.all(np.isfinite(QX))):
            return "NONFINITE"
        C = np.abs(A["C"])
        bad = [k for k, (c, qc) in enumerate(zip(A["C"], QC)) if abs(c @ Q @ c - qc) > 1e-9 * abs(qc)]
        bar = 1e-9 * np.sqrt(np.abs(QC)[:, None] * np.abs(np.diag(Q))[None, :])
        over = np.abs(QX - A["C"] @ Q) > bar
        if bad or over.any():
            HQ, HQC, HQX = floor_of(t) if floor_of else (0.0 * Q, 0.0 * QC, 0.0 * QX)
            floors += [bool(C[k] @ HQ @ C[k] + HQC[k] > 1e-9 * abs(QC[k])) for k in bad]
            floors += (C @ HQ + HQX > bar)[over].tolist()
    return ("CHECK-FLOOR" if all(floors) else "CHECK") if floors else None


def written_half_unit(x, digits):
    """h(x): half a unit of the last of digits significant digits of x (0 where x is 0)."""
    x = np.abs(np.asarray(x, float))
    return np.where(x > 0.0, 0.5 * 10.0 ** (np.floor(np.log10(np.where(x > 0.0, x, 1.0))) - digits + 1), 0.0)


def table_digits(data, column="Q_total_ij (J)"):
    """The significant digits a Palace response table (its bytes) is written with: the most
    mantissa digits of a cell of the column read (13 under %+.12e, 17 under %+.16e): the
    leg's own file, so the bound is right whatever Palace wrote, without a constant."""
    rows = data.decode().splitlines()
    ci = [h.strip() for h in rows[0].split(",")].index(column)
    m = (r.split(",")[ci].strip().lstrip("+-").lower().split("e")[0].replace(".", "") for r in rows[1:])
    digits = max((len(x.lstrip("0")) for x in m), default=0)
    if digits == 0:
        raise ValueError("DIGITS: the table's column %r holds no nonzero number" % column)
    return digits


def record_digits(read):
    """served_floor's digits(h_um, leg tag) from a build's records (read(name): the bytes of
    records/<name>, record_files' names), each level's table read once."""
    got = {}

    def digits(h, tag):
        name = "legs/%g/%s/surface-response-matrix.csv" % (h, tag)
        return got[name] if name in got else got.setdefault(name, table_digits(read(name)))

    return digits


def limit_weights(limit, levels):
    """{type: [w_l]}: the served Q = sum_l w_l Q_l over the levels (coarse to fine), read by
    serving unit levels through limit.forms.serve, which is linear in Q (THEORY, MS at the
    exponent 0.7431: -1.4842, +2.4842)."""
    rates = limit["exponents"] or dict.fromkeys(TYPES)
    unit = [{h: dict.fromkeys(TYPES, float(h == lv)) for h in levels} for lv in levels]
    served = [LF.serve(limit["form"], levels, u, rates) for u in unit]
    return {t: [float(s[t]) for s in served] for t in TYPES}


def served_floor(arr, rec, smp, limit, digits):
    """MAJOR-1 of the p10s review: {'<t>@served', '<t>#check@served': the bound of each entry
    of the served arrays from the digits their inputs were written with}, in the build's
    layout. A served array is sum_l w_l X_l over the stamped levels' solves at the served
    order (limit_weights), so its bound is sum_l |w_l| h(X_l), h at digits(h_um, leg tag), the
    digits of that level's own table, of the values as written (a curved section's per length:
    axisym.per_length)."""
    lv, p = rec["stamped_levels_um"], rec["attempts"][-1]["legs"][0]["solves"][0]["order"]
    f = B.AX.per_length(smp, {"f": 1.0})["f"] if B.AX.curved(smp) else 1.0
    nd, nc, w = rec["n_lift"] + rec["K"], len(B.CHECK_FILES), limit_weights(limit, lv)
    out = {}
    for t in TYPES:
        for x, cut in (("", np.s_[:nd, :nd]), (B.CHECK_SUFFIX, np.s_[:, : nc + nd])):
            out["%s%s@served" % (t, x)] = sum(
                abs(wl) * f * written_half_unit(arr[B.array_name(t + x, "thick", h, p)][cut] / f,
                                                digits(h, B.leg_tag("thick", h, p)))
                for wl, h in zip(w[t], lv))
    return out


def floor_reader(arr, rec, smp, limit, digits):
    """check_rows' floor_of(t): (HQ, HQC, HQX) of Type t in the stored layout (entry_arrays
    maps served_floor as it maps the served arrays), made on the first call: only a failing
    R9 reading asks, and the levels' tables are read then."""
    got = {}

    def floor_of(t):
        if not got:
            H = dict(arr)
            H.update(served_floor(arr, rec, smp, limit, digits))
            got.update(entry_arrays(H, smp, DV.group_order(smp), rec["n_lift"], True))
        return tuple(got["%s_s0_%s" % (a, t)] for a in ("Q", "QC", "QX"))

    return floor_of


def next_serial(store, parent):
    """I1: (the next free serial under parent, the newest older build's name or None)."""
    d = os.path.join(store, parent)
    have = (
        sorted(int(n[1:]) for n in os.listdir(d) if re.fullmatch(r"b\d{4}", n))
        if os.path.isdir(d)
        else []
    )
    serial = have[-1] + 1 if have else 1
    return serial, ("%s/b%04d" % (parent, have[-1]) if have else None)


def write_npz(part, A, state, cell=False):
    """F1: numpy.savez (every member stored) in F2's order and dtypes; its sha256."""
    dtype = lambda k: np.int32 if k == "group" else np.float64
    members = {k: np.ascontiguousarray(A[k], dtype=dtype(k)) for k in member_names(state, cell)}
    buf = io.BytesIO()
    np.savez(buf, **members)
    return write_file(part, "entry.npz", buf.getvalue())[2]


def write_build(store, work, library, rank, station=None, box=None):
    """P2, the entry writer of a section: the build in the work directory written as its
    store's next serial (<target>.partial, F5 (1) and the writer's checks, then the rename).
    station: the plan's record of the representative station (P10AE-R32: required; else
    K-RECORD or SHEET-SIDE); box: an entry built for a box (I4), which this builder does not
    build (BOX). Returns (the exit line 'ENTRY <word> <name> <npz sha256 or ->', the index
    row or None): STORED, NOT-BUILT (stored, X1), REFUSED-EXISTS, REFUSED-INPUT (the
    .partial removed; a NOT-RUN record, Palace not run: LAUNCH, B3, is refused first; a
    library or a store's index of another rule version: RULE-VERSION, RV-R2 (b), RV-R4)."""
    if box is not None:  # P10AE-R32 (3): a named gap of v1, nothing stored
        return "ENTRY REFUSED-INPUT - - (BOX: no section built for a box: P10AE-R32)", None
    if isinstance(rank, bool) or not isinstance(rank, (int, np.integer)):
        return "ENTRY REFUSED-INPUT - - (RANK: rank %r is no integer)" % (rank,), None
    if library.rule_version != RULE_VERSION:  # RV-R4: the stamp is the builders', never the caller's
        why = "the library's %r is not the builders' %r" % (library.rule_version, RULE_VERSION)
        return "ENTRY REFUSED-INPUT - - (RULE-VERSION: %s)" % why, None
    index = os.path.join(store, "process-library.json")
    if os.path.isfile(index):  # RV-R2 (b): a store's index of another rule version is refused by name
        with open(index) as f:
            got = json.load(f).get("RuleVersion")
        if got != RULE_VERSION:
            why = "the store's index %s: RuleVersion %r is not the builders' %r" % (index, got, RULE_VERSION)
            return "ENTRY REFUSED-INPUT - - (RULE-VERSION: %s)" % why, None
    with open(os.path.join(work, "build-record.json")) as f:
        rec = json.load(f)
    if rec.get("status") == B.NOT_RUN:  # B3: Palace did not run (LAUNCH): never stored, made again
        return "ENTRY REFUSED-INPUT - - (NOT-RUN)", None
    with open(os.path.join(work, "smp.json")) as f:
        smp = S.read(json.load(f))
    try:
        if S.sha(smp) != rec["sha"]:
            raise ValueError("REFUSED-INPUT the SMP's sha is not its record's")
        # rulings P10AE-R23, R25: a box that reaches its curvature axis is refused by name
        if S.reaches_axis(smp):
            why = "the box (a %g um) reaches the curvature axis (1 / |kappa| = %g um)"
            raise ValueError("CLIPPED-BOX: " + why % (smp["a"], 1.0 / abs(smp["kappa"])))
        state, nb = state_of(rec, smp)
        e = entry_json(work, rec, smp, library, int(rank), state, nb, station)
        rv = (rec.get("cell") or {}).get("entry_version", 1)
        if state == "BUILT" and rv != e["entry_version"]:  # the build's key and the library's version agree (F6)
            raise ValueError("VERSION: a build of entry_version %d in a library of %d" % (rv, e["entry_version"]))
    except ValueError as err:
        return "ENTRY REFUSED-INPUT - - (%s)" % err, None
    parent = "sections/%s/%s/%s/%s" % (
        rec["sha"],
        recipe_version_of(e["entry_version"]),
        profile_stamp(smp),
        library.limit_form,
    )
    serial, older = next_serial(store, parent)
    e.update(name="%s/b%04d" % (parent, serial), build_serial=serial, supersedes=older)
    target = os.path.join(store, e["name"])
    if os.path.exists(target):
        return "ENTRY REFUSED-EXISTS %s -" % e["name"], None
    part = target + ".partial"
    shutil.rmtree(part, ignore_errors=True)
    os.makedirs(part)
    try:
        return publish(part, target, work, rec, smp, e, state)
    except Exception as err:  # never a .partial left behind (P10AE-R18)
        shutil.rmtree(part, ignore_errors=True)
        why = "%s: %s" % (type(err).__name__, err)
        return "ENTRY REFUSED-INPUT %s - (%s)" % (e["name"], why), None


def publish(part, target, work, rec, smp, e, state):
    """Fill the .partial (entry.npz, records/, entry.json), check it, rename it (C5)."""
    path = os.path.join(work, "build.npz")
    problem = check_entry(e)
    if os.path.exists(path):
        arr = dict(np.load(path))
        A = entry_arrays(arr, smp, DV.group_order(smp), rec["n_lift"], state == "BUILT")
        cell = (e.get("cell") or {}).get("gate") == "PASS"
        digits = record_digits(lambda name: dict(record_files(work, rec))[name])  # read on a failing R9 reading only
        problem = problem or check_arrays(A, e, floor_reader(arr, rec, smp, e["limit"], digits))  # P10BC-R117 MINOR-4: checked before anything is written
        e["npz_sha256"] = write_npz(part, A, state, cell) if problem is None else None
        if e.get("cell") is not None and problem is None:  # R12 as the reader will give it (never a refusal)
            S0 = [{a: A["%s_s0" % a] for a in ("D", "DC", "DX", "DB", "VC", "VR", "VM", "MR")}] if cell else []
            rec["cell"]["state"] = cellread.cell_state(e["cell"], S0, A.get("EC"), A["C"], e["stamps"]["R_um"])[0]
    elif state == "BUILT":
        problem = "MEMBER-MISSING"
    items = record_files(work, rec)
    man = write_records(os.path.join(part, "records"), items)
    for name, raw in items:  # every record read back by the one reader before the rename
        try:
            if read_record(os.path.join(part, "records"), name, man) != raw:
                problem = problem or "RECORD-SHA"
        except RecordRefused as err:
            problem = problem or err.name
    write_file(part, "entry.json", dumps(e))
    if problem is not None:
        shutil.rmtree(part)
        return "ENTRY REFUSED-INPUT %s - (%s)" % (e["name"], problem), None
    os.rename(part, target)
    word = "NOT-BUILT" if state == "NOT-BUILT" else "STORED"
    return "ENTRY %s %s %s" % (word, e["name"], e["npz_sha256"] or "-"), index_row(target)


def index_row(entry_dir):
    """I3: a stored build's Sections row made from its entry.json, served false: the one
    index writer marks each key's served build (SCH-R22) and lists again, from this row, a
    stored build that no row names."""
    with open(os.path.join(entry_dir, "entry.json"), "rb") as f:
        raw = f.read()
    e = json.loads(raw)
    row = {"key": e["key"], "name": e["name"], "entry_json_sha256": sha256_of(raw)}
    row.update(state=e["state"], served=False, rank=e["rank"])
    return row


def parent_of(smp, library):
    return "sections/%s/%s/%s/%s" % (
        S.sha(smp),
        recipe_version_of(entry_version_of(smp, library)),
        profile_stamp(smp),
        library.limit_form,
    )


def _alive(owner):
    if owner.get("host") != socket.gethostname():
        return True  # another host's owner cannot be read from here: reported as live
    try:
        os.kill(int(owner["pid"]), 0)
    except (OSError, ValueError):
        return False
    return True


def claim(store, smp, library):
    """The dispatch lock <store>/.lock/<sha> (note 4.6 (vi)): an atomic mkdir with its owner
    (host, pid, start). Returns True when taken; False when a build of the sha is published
    under the library's parent (tested again once the lock is taken: a build published and
    released meanwhile) or a live owner holds the lock. A lock whose owner on this host is
    gone, or that has no readable owner after OWNERLESS_STALE_S, is reclaimed once."""
    parent = parent_of(smp, library)
    if next_serial(store, parent)[0] > 1:
        return False
    lock = os.path.join(store, ".lock", S.sha(smp))
    os.makedirs(os.path.dirname(lock), exist_ok=True)
    for _ in range(2):
        try:
            os.mkdir(lock)
        except FileExistsError:
            try:
                with open(os.path.join(lock, "owner.json")) as f:
                    owner = json.load(f)
            except (OSError, ValueError):
                if not _ownerless_stale(lock):
                    return False  # an owner still writing its file
                shutil.rmtree(lock, ignore_errors=True)
                continue
            if _alive(owner):
                return False
            shutil.rmtree(lock)
            continue
        own = {"host": socket.gethostname(), "pid": os.getpid(), "start": time.time()}
        write_file(lock, "owner.json", dumps(own))
        if next_serial(store, parent)[0] > 1:
            release(store, smp)
            return False
        return True
    return False


OWNERLESS_STALE_S = 60.0  # as the slot tool: a lock with no owner file is stale after 60 s


def _ownerless_stale(lock):
    try:
        return time.time() - os.stat(lock).st_mtime > OWNERLESS_STALE_S
    except FileNotFoundError:
        return True


def release(store, smp):
    shutil.rmtree(os.path.join(store, ".lock", S.sha(smp)), ignore_errors=True)


def publish_batch(store, rows, index_writer):
    """I3, Z5 (b): the batch's index rows handed to THE ONE INDEX WRITER (the job driver's;
    ruling P10AE-R17): index_writer(store, rows) takes <store>/.lock/index, lists the rows
    and every stored build no row names in process-library.json, marks each key's served
    build (SCH-R22; .partial + rename) and returns its exit word; a held lock is
    reported, never broken. The store writes no index."""
    return index_writer(store, [dict(r) for r in rows]) if rows else "INDEX NOTHING"


def make_traces(entry_dir, outdir):
    """P3 for a section: the DataFiles in Palace's Index order, CHECK and CHECK2 (check.csv,
    check2.csv: the stored C over the stored rows, drive.check_trace) of a BUILT entry, then
    the stored basis rows (lift<group>.csv by the representative's group id, mode<j>.csv),
    as closed x,y,z,V curves through the stored knots, placed as the build places them
    (build.write_sources: a curved section's knots in the (r, z) half-plane, axisym.place_xy,
    B4), and trace-manifest.tsv (drive.write_trace_manifest), written as <outdir>.partial and
    renamed. Returns TRACES-OK or REFUSED-INPUT [(why)]; an entry.npz that is not entry.json's
    npz_sha256 is refused by name (NPZ-SHA; review MINOR-4)."""
    with open(os.path.join(entry_dir, "entry.json")) as f:
        e = json.load(f)
    if e["npz_sha256"] is None or os.path.exists(outdir):
        return "REFUSED-INPUT"
    if check_entry(e) is not None:
        return "REFUSED-INPUT " + check_entry(e)
    with open(os.path.join(entry_dir, "entry.npz"), "rb") as f:
        data = f.read()
    if sha256_of(data) != e["npz_sha256"]:  # a damaged archive, or another build's
        return "REFUSED-INPUT (NPZ-SHA: entry.npz does not hold entry.json's npz_sha256)"
    A = np.load(io.BytesIO(data))
    kn = {"xy": A["xy"]}
    pl = (lambda xy: B.AX.place_xy(e["smp"], xy)) if B.AX.curved(e["smp"]) else None
    part = outdir + ".partial"
    shutil.rmtree(part, ignore_errors=True)
    os.makedirs(part)
    names = ["lift%02d.csv" % e["rep_conductors"][k][0] for k in range(1, len(e["groups"]))]
    names += ["mode%03d.csv" % j for j in range(len(A["Z"]))]
    rows = list(np.vstack([A["L"], A["Z"]]))
    if "C" in A.files:
        names, rows = (
            list(B.CHECK_FILES) + names,
            [DV.check_trace(c, rows) for c in A["C"]] + rows,
        )
    for name, row in zip(names, rows):
        DV.write_trace(os.path.join(part, name), kn, row, pl)
    DV.write_trace_manifest(part, names)
    os.rename(part, outdir)
    return "TRACES-OK"


def main(argv=None):
    """python -m sections2d.store traces ENTRY OUTDIR: the section kind's trace tool (B4; the
    run harness's S5 PROOF compares OUTDIR's trace-manifest.tsv with the entry's
    proof.trace_manifest). Prints TRACES-OK (rc 0) or REFUSED-INPUT [(why)] (rc 2)."""
    ap = argparse.ArgumentParser(prog="python -m sections2d.store", description="The sections' store tools.")
    sub = ap.add_subparsers(dest="tool", required=True)
    t = sub.add_parser("traces", help="a stored entry's traces and their manifest, made again")
    t.add_argument("entry", help="a stored entry's directory")
    t.add_argument("outdir", help="a new directory for the traces")
    a = ap.parse_args(argv)
    try:
        word = make_traces(a.entry, a.outdir)
    except (OSError, ValueError, KeyError, zipfile.BadZipFile, EOFError) as err:
        word = "REFUSED-INPUT (%s: %s)" % (type(err).__name__, err)
    print(word)
    return 0 if word == "TRACES-OK" else 2


if __name__ == "__main__":
    raise SystemExit(main())
