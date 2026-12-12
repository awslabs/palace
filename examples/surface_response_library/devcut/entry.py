# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE ENTRY WRITER (design note P10b+c 7.4, 8.2 (c); the schema page B, F, G, H, I, P2, Q, S, T, X; rulings P10BC-R14,
R34, R38): ONE MODEL'S STORED ENTRY, made from its build and its solved legs and written to <target>.partial (entry.json,
entry.npz with every member STORED, records/ in the page's stored form I2), read back by every check of the page's section
R that needs no index (devcut.entrycheck), then renamed to <target>. Nothing stored is replaced: an existing target is
REFUSED-EXISTS; a re-make is a new serial chosen by the caller (the job driver's S4 TARGET row). The index is the job
driver's (P10AE-R17): never written here. THE SERVED Q is formed by limit/ for the levels built (one level: NONE; two or
three: the form the caller names); the convergence record is stored when the caller gives it (P10BC-R38), else null.
THE MODEL LAYOUT (devcut.cut, devcut.build, devcut.drive.make, devcut.configure.write_legs): BASIS = MODEL_DIR/drive/
basis.npz beside drive.json; MODEL_DIR/build.json, kinds.json, frame.json; MODEL_DIR/lib/legs.json, ownership.csv,
<leg>/config.json; the traces' manifest MODEL_DIR/traces/trace-manifest.tsv unless the plan row names one. EVERY INPUT IS
BOUND TO THE MODEL (P10BC-R52): each leg by the harness's inputs.json beside its fetched directory, the basis by drive.json's
wall_sha256, a BUILT entry by its trace manifest and the traces its stored archive re-makes.
    python -m devcut.entry --problem P --plan-row ROW.json --legs LEGS.json --basis B --target T [--test]
    -> last line 'ENTRY <STORED|NOT-BUILT|REFUSED-EXISTS|REFUSED-INPUT> <name> <npz sha256|->' (before it 'K-CHECK <word>
    <name>' when the problem holds its K record); the page of record: draft 7f (7e with the rule version 10a-19i, ruling
    RV-R2; idv2-schema SCHEMA-draft7f.md sha256 1a66a769baff782d...; its reference tool tools/schema2-r13.py sha256
    335e29dad3e05676...); its entries stay version 1 (K 160, cause UNDECIDED) until the version-2 writer."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import sys
import time

import numpy as np

from . import buildlist, cellread, cellref, entrycheck, legread, recipe, traces
from .drive import check_rows, wall_sha256
from .recipe import (GAP_CHECK_BARS, GAP_CHECK_DIVISOR, GAP_CHECK_TAG, GAP_CHECK_WORDS, JGAP_MA_UNCERTAINTY, PROFILE_NAMES,
                     RECIPE_VERSION)

METAL_LAW, CRACK_FORM, RULE_VERSION, LENGTH_UNIT = "PEC", "NONE", "10a-19i", "um"   # what this builder builds (T1)
T_R_OF_RECORD = 0.02      # the matching tolerance (in R) of a version-1 problem, which does not carry it
DONE = "DONE"             # the end word of a leg that completed (the job driver's S3)
KIND_OF_V1 = {"single_vertex": "corner-single-vertex", "compound": "corner-compound", "fillet": "corner-fillet",
              "plain": "window-plain", "port": "window-port", "facing-other": "window-facing-other",
              "junction-gap": "window-junction-gap"}
KEPT_PLAIN = ("build.json", "convergence.json", "problem.json")   # I2: kept as they are under 4,096 bytes
HERE = os.path.dirname(os.path.abspath(__file__))
METAL_DEFINITION = "devcut.device %s" % entrycheck.sha256(os.path.join(HERE, "device.py"))[:16]   # T2 (W20)


class InputRefused(Exception):
    """an input of the entry writer missing or inconsistent (REFUSED-INPUT)."""


def read_problem(path, test=False):
    """THE PROBLEM FILE: version 2, strict by the page's A (C4; six kinds, no 'window-port': SCH-R36; members rows;
    substrate_side +-1; the K record's domain); a version-1 file (the lanes' problem_io) REFUSED-INPUT VERSION unless
    TEST (P10BC-R53: key = the file's sha256, kind from model_kind, profile a list, t_R of record, no K record). Returns
    {key, kind, t_R, profile, raw, v1, K, K_cause, K_grow, substrate_side}."""
    with open(path, "rb") as f:
        raw = f.read()
    P, out = json.loads(raw), {"raw": raw, "v1": False, "K": None, "K_cause": None, "K_grow": None, "substrate_side": None}
    if P.get("problem_version", P.get("version")) == 1 and "problem_version" not in P:
        if not test:
            raise InputRefused("VERSION: %s is a version-1 problem file: read only under the TEST option" % path)
        out.update(v1=True, key=hashlib.sha256(raw).hexdigest(), t_R=T_R_OF_RECORD, profile=dict(zip(PROFILE_NAMES, P["profile"])),
                   kind=KIND_OF_V1.get(str(P.get("model_kind") or P["kind"]).lower().replace(" ", "_")))
        if out["kind"] is None:
            raise InputRefused("FIELD-TYPE: problem %s: kind %r" % (path, P.get("model_kind") or P["kind"]))
    else:
        try:
            entrycheck.problem_file(P)
        except entrycheck.EntryRefused as x:
            raise InputRefused("%s (problem %s)" % (x, path))
        out.update(key=P["key_digest"], kind=P["kind"], t_R=P["t_R"], profile=P["profile"], K=P["K"], K_cause=P["K_cause"],
                   K_grow=P["K_grow"], substrate_side=P["substrate_side"])
    if sorted(out["profile"]) != sorted(PROFILE_NAMES) or any(type(v) not in (int, float) for v in out["profile"].values()):
        raise InputRefused("FIELD-TYPE: problem %s: profile %r" % (path, out["profile"]))
    matching_radius(P.get("R"), "problem %s" % path)   # P10BC-R134: both versions, the plan, mesh and entry steps
    return dict(out, profile={k: float(out["profile"][k]) for k in PROFILE_NAMES})


def plan_record(plan_row, P, box=False):
    """THE PLAN'S PART OF THE ENTRY (W16): (rank, problem). An entry built for a box (the plan row's box_of) REFUSED-INPUT
    BOX (this builder builds none: a named gap, P10BC-R53); the rank an integer (missing or null RANK, a boolean or another
    type FIELD-TYPE: P10BC-R59); the problem = the plan's exact bytes
    {readings, frames, K, K_cause, K_grow} (B; FIELD-* by C4), its K record the problem file's (K-RECORD); its readings'
    digest = the problem file's key_digest = the entry's key is asserted by the writer's own read (KEY, SCH-R31); a
    version-1 problem (TEST) has none. BOX (a version-2 build, draft 7e): the row's problem carries the K record's box
    (frame_M, frame_O, K_box; keys.problem3d.problem_record under the version-2 switch), checked as R10's K-BOX."""
    if plan_row.get("box_of") is not None:
        raise InputRefused("BOX: the plan row asks an entry built for a box: the device-cut builder builds none (a named gap)")
    rank = plan_row.get("rank")
    if rank is None:
        raise InputRefused("RANK: the plan row has no rank (null only for a box entry)")
    if type(rank) is not int:                         # P10BC-R59: a boolean or a non-integer: the page's FIELD-TYPE (C4)
        raise InputRefused("FIELD-TYPE: the plan row's rank %r is not an integer" % (rank,))
    if P["v1"]:
        return rank, None
    p = plan_row.get("problem")
    if box and isinstance(p, dict) and not set(entrycheck.PROBLEM_BOX) <= set(p):
        raise InputRefused("K-BOX: the plan row's problem holds no K record's box (a version-2 build reads a plan made with "
                           "--entry-version 2, P10BC-R96)")
    one = box and isinstance(p, dict) and p.get("K_cause") == recipe.MODE_COUNT_CAUSE_V2   # P10BC-R154 (6): a version-2
    try:                                       # row of a one-count plan names the entry's word; its file the preflight's
        entrycheck.problem_record(p, "the plan row's problem", box=box, one_count=one)
    except entrycheck.EntryRefused as x:
        raise InputRefused(str(x))
    have = [P["K"], recipe.MODE_COUNT_CAUSE_V2 if one and P["K_cause"] == recipe.MODE_COUNT_CAUSE else P["K_cause"],
            P["K_grow"]]
    if [p[k] for k in ("K", "K_cause", "K_grow")] != have:
        raise InputRefused("K-RECORD: the plan's K record %r is not the problem file's %r" % (
            [p[k] for k in ("K", "K_cause", "K_grow")], [P[k] for k in ("K", "K_cause", "K_grow")]))
    return rank, p


def problem_file_record(P):
    """P10BC-R58: the problem a model folder was meshed from, as the mesh step writes it into build.json ('problem_file') and
    the writer asserts it: the file's sha256 and its key digest (a version-1 file's key is its sha256)."""
    return {"sha256": hashlib.sha256(P["raw"]).hexdigest(), "key_digest": P["key"]}


def bind_problem(build, P, plan_row, mdir):
    """P10BC-R58: THE MODEL FOLDER BOUND TO ITS PROBLEM, else PROBLEM-MODEL: build.json's problem_file is the given problem's,
    and every leg of the plan row is of this folder (its configuration <folder>/lib/<leg>/config.json: the plan row's model,
    W24). A folder meshed before R58 holds no record: refused, read only under TEST (a version-1 problem, W25)."""
    rec, want = build.get("problem_file"), problem_file_record(P)
    if rec is None and not P["v1"]:
        raise InputRefused("PROBLEM-MODEL: %s/build.json holds no problem record (meshed before P10BC-R58)" % mdir)
    if rec is not None and rec != want:
        got = rec if isinstance(rec, dict) else {}
        raise InputRefused("PROBLEM-MODEL: the problem (sha256 %s, key %s) is not the one %s was meshed from (%s, %s)" % (
            want["sha256"][:16], want["key_digest"][:16], mdir, str(got.get("sha256"))[:16], str(got.get("key_digest"))[:16]))
    for m in plan_row.get("legs") or []:
        folder = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(m["config"]))))
        if os.path.realpath(folder) != os.path.realpath(mdir):
            raise InputRefused("PROBLEM-MODEL: the plan row's leg %s is of the folder %s, not %s" % (m["name"], folder, mdir))


def index_path(target):
    """the store's index <store>/process-library.json (I3) of an entry TARGET <store>/3d/<key>/<recipe>/<profile>/<form>/b<N>."""
    store = target
    for _ in range(6):
        store = os.path.dirname(store)
    return os.path.join(store, "process-library.json")


def matching_radius(R, what):
    """P6-R93, P10BC-R134: R is the profile's literal limit.profile.MATCHING_RADIUS_UM (a float of the same bits), else
    InputRefused MATCHING-RADIUS naming WHAT; never snapped or re-formed."""
    from limit.profile import MATCHING_RADIUS_UM
    if not (type(R) is float and R.hex() == MATCHING_RADIUS_UM.hex()):
        raise InputRefused("MATCHING-RADIUS: %s: R %r is not the profile's literal %r (type and bits)" % (what, R,
                                                                                                    MATCHING_RADIUS_UM))


def rule_version(version, what):
    """RV-R2 (b): an entry is written only into a store whose index carries the builders' RULE_VERSION (the product
    refuses an index of another rule version at load, and an entry of another than its index's), else InputRefused
    RULE-VERSION naming WHAT."""
    if version != RULE_VERSION:
        raise InputRefused("RULE-VERSION: %s: RuleVersion %r is not the builders' %r" % (what, version, RULE_VERSION))


def test_library(target):
    """W17 (P10BC-R53): what the TEST option stores goes to a TEST library: the target's store holds its index
    process-library.json with Test true (I3, SCH-R16), else REFUSED-INPUT TEST-LIBRARY."""
    p = index_path(target)
    if not (os.path.isfile(p) and load(p).get("Test") is True):
        raise InputRefused("TEST-LIBRARY: the TEST option writes only into a test library (%s with Test true)" % p)


def device_substrate_side(mdir, z0):
    """H4's rule for an entry with no problem record (a TEST entry): the own sheet's substrate side from the device's plane
    at z0 (facing up: the substrate below, -1; facing down: +1); never a literal."""
    with np.load(os.path.join(mdir, "device.npz"), allow_pickle=False) as z:
        pl = [p for p in json.loads(str(z["planes_json"])) if abs(float(p["z"]) - z0) <= 1e-6]
    if len(pl) != 1 or pl[0].get("facing") not in ("up", "down"):
        raise InputRefused("SUBSTRATE-SIDE: no one device plane with its facing at z0 = %r" % z0)
    return -1 if pl[0]["facing"] == "up" else 1


def profile_stamp(profile):
    """I1: sha16 of the five profile numbers as floats, compact JSON."""
    return hashlib.sha256(json.dumps([float(profile[k]) for k in PROFILE_NAMES], separators=(",", ":")).encode()).hexdigest()[:16]


def load(path):
    with open(path) as f:
        return json.load(f)


def cell_record(mdir):
    """lib/legs.json's 'cell' of the model MDIR (devcut.configure.write_legs: a version-2 build's keyed legs), or None."""
    p = os.path.join(mdir, "lib", "legs.json")
    return load(p).get("cell") if os.path.isfile(p) else None


def entry_version_of(mdir, plan_row=None):
    """The page's entry_version of the model's entry (F6): 2 where its configure step keyed its legs; a model whose legs were
    never configured (a NOT-BUILT before or at configure: no cell record) takes its PLAN ROW's (P10BC-R157 D, R150's rule: 2
    iff the row's problem holds the K record's box), else 1."""
    c = cell_record(mdir)
    if c is not None:
        return int(c["entry_version"])
    p = (plan_row or {}).get("problem")
    return 2 if isinstance(p, dict) and set(entrycheck.PROBLEM_BOX) <= set(p) else 1


def recipe_version_of(mdir, plan_row=None):
    """I1: the recipe version naming the model's entry (the version-2 name of a version-2 build, else the build's recipe:
    devcut.recipe.RECIPE_VERSIONS). P10BC-R109 (MINORS-OWED 68): THE NAME IS THE CODE'S, NEVER THE MODEL'S: a model whose
    build.json was meshed under a recipe this builder does not build (build.json recipe.recipe_version) is refused, RECIPE
    (its meshes are not the recipe the name would say). The far recipe is the builder's second recipe; ONE TABLE A RECIPE
    VERSION: a far build whose class switch's table (build.json recipe.far.table) is not this builder's is refused, RECIPE."""
    built = load(os.path.join(mdir, "build.json")).get("recipe") or {}
    meshed = built.get("recipe_version")
    if meshed not in (RECIPE_VERSION, recipe.RECIPE_VERSION_FAR):
        raise InputRefused("RECIPE: the model's meshes are %s, this builder names %s or %s" % (meshed, RECIPE_VERSION,
                                                                                            recipe.RECIPE_VERSION_FAR))
    table = (built.get("far") or {}).get("table")
    if meshed == recipe.RECIPE_VERSION_FAR and table != recipe.far_table_record():
        raise InputRefused("RECIPE: the model's far forms were chosen by the table %s, this builder's %s is %s" % (
            table, meshed, recipe.far_table_record()))
    return recipe.RECIPE_VERSIONS[meshed] if entry_version_of(mdir, plan_row) == 2 else meshed


def level_of(build, tag):
    """a mesh tag's corner level in um: the first recipe number of its attempt or level (4.5)."""
    for a in build["base"]["attempts"] + build.get("levels", []) + [g for g in [build.get("gap_check")] if g] + [
            g for g in [build.get("far_check")] if g and g.get("gates")]:   # the far check's mesh (none: no leg)
        if a["tag"] == tag:
            return float(a["recipe"][0])
    raise InputRefused("no attempt or level %r in build.json" % tag)


def meshed_levels(build):
    """P10BC-R59: the levels (um, finest last) of a NOT-BUILT entry with no leg, from build.json: a passing base, its legs'
    (the final r mesh and every passing level, as the configure step builds them); a failing one, every attempt meshed; []
    for a model refused before any mesh (CUT CONDUCTORS, STAMP PROFILE or GMSH: the empty form, named for the page)."""
    base = build.get("base") or {}
    if base.get("final") == "PASS":
        tags = [base["final_tag"]] + [L["tag"] for L in build.get("levels") or [] if (L.get("gates") or {}).get("pass")]
    else:
        tags = [a["tag"] for a in base.get("attempts") or []]
    return sorted({level_of(build, t) for t in tags}, reverse=True)


def domain_box(mdir):
    """P10BC-R59: the model's domain in the build frame from the window builder's facts (mesh/w0000/facts.json: the plan
    box and z), for a NOT-BUILT entry with no wall; None when no domain was made (a model refused before the window)."""
    p = os.path.join(mdir, "mesh", "w0000", "facts.json")
    if not os.path.isfile(p):
        return None
    f = load(p)
    (x0, y0, x1, y1), (z0, z1) = f["box"], f["z"]
    return {"lo": [float(x0) + 0.0, float(y0) + 0.0, float(z0) + 0.0], "hi": [float(x1) + 0.0, float(y1) + 0.0, float(z1) + 0.0]}


def leg_rows(mdir, plan_row, legs):
    """[{leg, lib, tag, level_um, dir, end_word, node_h}] coarse level first: each driver leg's plan row (by name) names its
    configuration MODEL_DIR/lib/<lib leg>/config.json; lib/legs.json gives that leg's mesh tag; build.json its level."""
    rows = {m["name"]: m for m in plan_row.get("legs") or []}
    tags = {x["name"]: x["tag"] for x in load(os.path.join(mdir, "lib", "legs.json"))["legs"]}
    build, out = load(os.path.join(mdir, "build.json")), []
    for x in legs:
        m = rows.get(x["leg"])
        if m is None:
            raise InputRefused("leg %s is not in the plan row" % x["leg"])
        lib = os.path.basename(os.path.dirname(m["config"]))
        if lib not in tags:
            raise InputRefused("leg %s: %s is not a leg of lib/legs.json" % (x["leg"], lib))
        nh = x.get("node_h")
        if type(nh) not in (int, float) or not 0.0 <= nh < float("inf"):   # P10BC-R54 (MINOR-5): a NUMBER's cost, never 0
            raise InputRefused("LEG-NODE-H: leg %s has no node_h (%r)" % (x["leg"], nh))
        out.append({"leg": x["leg"], "lib": lib, "tag": tags[lib], "level_um": level_of(build, tags[lib]), "dir": x["dir"],
                    "end_word": x["end_word"], "node_h": float(nh)})
    out.sort(key=lambda r: -r["level_um"])
    lv = [r for r in out if r["tag"] not in (GAP_CHECK_TAG, recipe.FAR_CHECK_TAG) and
          r["lib"] != buildlist.COUNT_CHECK_LEG and r["lib"] not in buildlist.ORDER_LEGS]   # NL-R13, P10BC-R87, R104 (3): the gap
    # check leg, the count check leg and the element-order legs are at the base level, no level of their own (and the far
    # recipe's far check leg)
    if len({r["level_um"] for r in lv}) != len(lv):
        raise InputRefused("two legs at one level: %s" % [(r["leg"], r["level_um"]) for r in lv])
    return out


def dumps(obj):
    """C2: the page's JSON form."""
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False)


def write_records(rdir, items):
    """THE ONE WRITER OF A BUILD'S RECORDS (I2; SCH-R19, R20): items [(name, bytes)], one stored file each (<name>.gz =
    gzip.compress(raw, compresslevel=6, mtime=0); build.json, convergence.json, problem.json under 4,096 bytes as they are),
    then records/manifest.json {records_version 1, records [{name, bytes, sha256, stored_bytes, stored_sha256}] by name}."""
    rows = []
    for name, raw in sorted(items):
        plain = name in KEPT_PLAIN and len(raw) < 4096
        sname, data = (name, raw) if plain else (name + ".gz", gzip.compress(raw, compresslevel=6, mtime=0))
        path = os.path.join(rdir, sname)
        if name == "manifest.json" or os.path.exists(path):
            raise InputRefused("record %s twice" % name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(data)
        rows.append({"name": name, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(), "stored_bytes": len(data),
                     "stored_sha256": hashlib.sha256(data).hexdigest()})
    with open(os.path.join(rdir, "manifest.json"), "w") as f:
        f.write(dumps({"records_version": 1, "records": rows}))


def read_records(rdir):
    """THE ONE READER OF A BUILD'S RECORDS (I2): {name: sha256 of the uncompressed bytes}; RECORD-SHA (a file missing or
    unlisted, a stored or an uncompressed count or sha256 not as listed), RECORD-FORM (a .gz whose header is not the
    writer's: 1f 8b, deflate, time 0, no name, extra field or comment) raise entrycheck.EntryRefused."""
    man, out = load(os.path.join(rdir, "manifest.json")), {}
    listed = set()
    for r in man["records"]:
        sname = r["name"] if r["name"] in KEPT_PLAIN and r["bytes"] < 4096 else r["name"] + ".gz"
        listed.add(sname)
        p = os.path.join(rdir, sname)
        if not os.path.isfile(p):
            raise entrycheck.EntryRefused("RECORD-SHA", "%s missing" % sname)
        with open(p, "rb") as f:
            data = f.read()
        if len(data) != r["stored_bytes"] or hashlib.sha256(data).hexdigest() != r["stored_sha256"]:
            raise entrycheck.EntryRefused("RECORD-SHA", "%s stored" % sname)
        if sname.endswith(".gz"):
            if data[:3] != b"\x1f\x8b\x08" or data[4:8] != b"\0\0\0\0" or data[3] & 0xFC:
                raise entrycheck.EntryRefused("RECORD-FORM", sname)
            try:
                data = gzip.decompress(data)
            except (OSError, EOFError) as x:
                raise entrycheck.EntryRefused("RECORD-FORM", "%s: %s" % (sname, x))
        if len(data) != r["bytes"] or hashlib.sha256(data).hexdigest() != r["sha256"]:
            raise entrycheck.EntryRefused("RECORD-SHA", "%s uncompressed" % sname)
        out[r["name"]] = r["sha256"]
    files = {os.path.relpath(os.path.join(t, f), rdir) for t, _, fs in os.walk(rdir) for f in fs} - {"manifest.json"}
    if files - listed:
        raise entrycheck.EntryRefused("RECORD-SHA", "unlisted %s" % sorted(files - listed)[:3])
    return out


def served(form, levels, per_level, process):
    """{(Type, slot): (Q, QC, QX)} at the library's form (limit.forms.serve; one level: NONE); PER_LEVEL {level: {"Q": {(T, s):
    Q}, "QC": {(T, s): QC}, "QX": {(T, s): QX}}}; the exponents {T: rate} (None for NONE). Every limit form is linear in Q:
    QC and QX by the same operation (F4), so c^T Q c = QC and c^T Q = QX hold at every form."""
    from limit import exponents, forms
    rates = {t: None for t in legread.TYPES} if form == "NONE" else exponents.exponents(process)
    out = {}
    for key in sorted(per_level[levels[-1]]["Q"]):
        t = key[0]
        q, qc, qx = (forms.serve(form, levels, {h: {t: per_level[h][a][key]} for h in levels}, {t: rates[t]})[t]
                     for a in ("Q", "QC", "QX"))
        out[key] = (np.asarray(q, float), np.asarray(qc, float), np.asarray(qx, float))
    return out, (None if form == "NONE" else {t: float(rates[t]) if rates[t] is not None else None for t in legread.TYPES})


def build_cause(build):
    """X2's cause and chain of a model the build did not make (its NUMBER): CONDUCTORS, PROFILE, CONTENT, CAP, else MESH-GATE."""
    n = build.get("number") or {"reason": "MESH-GATE", "word": build.get("cause") or "?", "cause": build.get("cause"),
                                "cause_chain": build.get("cause") or "?"}
    c = n["cause"] if n.get("cause") in ("PROFILE", "CONDUCTORS") else "CONDUCTORS" if n["reason"] == "CONDUCTORS" else \
        next((w for w in ("CONTENT", "CAP") if w in str(n["word"])), "MESH-GATE")
    return c, str(n["cause_chain"]).split(" -> ")


def segments(path, owned):
    """S2 (SCH-R15): seg_s<i> = the rows of OwnershipGroup 1 of slot i in the file's order, (m, 2, 3); refused when another
    group's rows differ (Palace repeats every piece once per Dielectric Type) or an owned slot has none."""
    with open(path) as f:
        rows = list(csv.DictReader(f))
    by = {}
    for r in rows:
        by.setdefault(r["Group"], []).append(tuple(v for k, v in r.items() if k != "Group"))
    if "1" not in by or any(v != by["1"] for v in by.values()):   # P10BC-R59: S2's refusal named SEGMENTS
        raise InputRefused("SEGMENTS: the ownership file's groups differ (or no group 1): %s" % sorted(by))
    out = {i: [] for i in range(owned)}
    for r in rows:
        if r["Group"] == "1" and int(r["Slot"]) in out:
            out[int(r["Slot"])].append([[float(r[k]) + 0.0 for k in ("X0", "Y0", "Z0")],
                                        [float(r[k]) + 0.0 for k in ("X1", "Y1", "Z1")]])
    if not all(out.values()):
        raise InputRefused("SEGMENTS: an owned slot without segments")
    return {i: np.array(v, float) for i, v in out.items()}


def canon_m(M):
    """C3 for the frame matrix with H4 (entrycheck.canon_frame: 0.0 within 2^-40 of 0, +-1.0 within 2^-40 of +-1,
    and the partners of a +-1 set to 0.0 where that alone breaks H4)."""
    return entrycheck.canon_frame(M)


def tree_sha(d):
    """P1: sha256 of the sorted lines '<sha256>  <package>/<file>' of the builder's source files: this package's (*.py,
    *.jl) and limit/'s (*.py: it forms the served Q and its exponents; P10BC-R54, MINOR-7), D the library directory."""
    lines = sorted("%s  %s/%s" % (entrycheck.sha256(os.path.join(d, p, f)), p, f) for p in ("devcut", "limit")
                   for f in os.listdir(os.path.join(d, p)) if f.endswith((".py", ".jl")))
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def trace_manifest(path):
    """{file: sha256} of a trace-manifest.tsv (file TAB sha256); {} when there is none (a model whose wall was never made)."""
    if not path or not os.path.isfile(path):
        return {}
    with open(path) as f:
        return dict(line.rstrip("\n").split("\t")[:2] for line in f if "\t" in line)


def run_record(leg_dir, name):
    """a key of the harness's run request beside a leg's fetched directory (request.json), or None."""
    p = os.path.join(os.path.dirname(os.path.abspath(leg_dir)), "request.json")
    return load(p).get(name) if os.path.isfile(p) else None


def bind_basis(A, drive):
    """P10BC-R52 (b): the basis is the drive set's own wall (devcut.drive.wall_sha256 and the counts in drive.json)."""
    want = (drive.get("wall_sha256"), drive.get("wall_vertices"), drive.get("wall_triangles"))
    have = (wall_sha256(A["X"], A["T"], A["group"], A["sheet"]), len(A["X"]), len(A["T"]))
    if have != want:
        raise InputRefused("BASIS-WALL: the basis (%d vertices, %d triangles, wall %s) is not drive.json's (%s, %s, %s)" % (
            have[1], have[2], have[0][:16], want[1], want[2], str(want[0])[:16]))


def bind_leg(r, build, manifest, ownership_sha):
    """P10BC-R52 (a): a leg is the model's by the harness's record of its run's inputs (inputs.json beside fetched/): its
    /Model/Mesh the sha256 build.json records for the leg's tag, its PrescribedPotential DataFiles the plan row's trace
    manifest file for file, its OwnershipDataFile the model's lib/ownership.csv. A leg not DONE with no record: unbound."""
    p = os.path.join(os.path.dirname(os.path.abspath(r["dir"])), "inputs.json")
    if not os.path.isfile(p):
        if r["end_word"] != DONE:
            return
        raise InputRefused("LEG-INPUTS: leg %s has no record of its run's inputs (%s)" % (r["leg"], p))
    files = load(p)["files"]
    if any(f.get("state") != "OK" or not f.get("sha256") for f in files):
        raise InputRefused("LEG-INPUTS: leg %s: an input of its run not recorded OK" % r["leg"])
    mesh, want = [f["sha256"] for f in files if f["key"] == "/Model/Mesh"], (build.get("meshes") or {}).get(
        "thick-%s.msh2" % r["tag"], [None])[0]
    if mesh != [want]:
        raise InputRefused("LEG-MESH: leg %s read the mesh %s; build.json's thick-%s is %s" % (r["leg"], mesh, r["tag"], want))
    tl = [(os.path.basename(f["path"]), f["sha256"]) for f in files if f["key"].startswith("/Boundaries/PrescribedPotential")
          and f["key"].endswith("/DataFile")]
    if len(tl) != len(dict(tl)) or dict(tl) != manifest:
        raise InputRefused("LEG-TRACES: leg %s read %d traces, %d of them not as the plan row's manifest of %d" % (
            r["leg"], len(tl), sum(manifest.get(k) != v for k, v in tl), len(manifest)))
    own = {f["sha256"] for f in files if f["key"].endswith("/OwnershipDataFile")}
    if own != {ownership_sha}:
        raise InputRefused("LEG-OWNERSHIP: leg %s read the ownership file %s, not lib/ownership.csv" % (r["leg"], sorted(own)))


def prove_traces(npz, manifest):
    """P10BC-R52 (c): the traces re-made from the archive a BUILT entry stores (devcut.traces, as the proof step S5) are
    the plan row's manifest, file for file (before the rename)."""
    got = {n: hashlib.sha256(b).hexdigest() for n, b in traces.trace_bodies(*traces.read_basis(npz))}
    if got != manifest:
        bad = sorted(k for k in set(got) | set(manifest) if got.get(k) != manifest.get(k))
        raise InputRefused("TRACES: %d of %d traces re-made from the basis differ from the manifest's %d (%s)" % (
            len(bad), len(got), len(manifest), ", ".join(bad[:3])))


def library_exponents(st):
    """the library's exponents {Type: rate} of the T1 stamps ST (stamps_of's: the profile, the interface layers and the
    substrate; limit.exponents), as an entry of a form other than NONE and the index template (devcut.index_template)
    carry them."""
    from limit import exponents as lexp, stamps as lstamps
    fab = dict(st["profile"], SubstratePermittivity=st["substrate_permittivity"])
    rates = lexp.exponents(lstamps.process_from_fields(fab, {t: [v["Thickness"], v["Permittivity"]] for t, v in
                                                              st["interface_layers"].items()}))
    return {t: None if rates[t] is None else float(rates[t]) for t in legread.TYPES}


def stamps_of(problem, R):
    """T1, THE COMPARED STAMPS: the profile, the configuration's interface layers and substrate (devcut.configure's
    constants), R, and what this builder builds."""
    from . import configure
    il = {t: {"Thickness": float(configure.INTERFACE_LAYERS[t][0]), "Permittivity": float(configure.INTERFACE_LAYERS[t][1])}
          for t in legread.TYPES}
    return {"profile": dict(problem["profile"]), "interface_layers": il,
            "substrate_permittivity": float(configure.SUBSTRATE_PERMITTIVITY), "R_um": float(R), "length_unit": LENGTH_UNIT,
            "t_R": float(problem["t_R"]), "metal_law": METAL_LAW, "crack_form": CRACK_FORM, "rule_version": RULE_VERSION}


def recorded_of(build, rows, inputs, legs=()):
    """T2, THE RECORDED STAMPS (never compared); LEGS (lib/legs.json's): their linear solver among the tools ('linear_solver',
    P10BC-R146 (4): which solver built the legs; none written for a model with no configured leg)."""
    s = build.get("stamps") or {}
    solvers = sorted({leg.get("solver", "MUMPS") for leg in legs})
    return {"image": {r["leg"]: run_record(r["dir"], "selector") or "not recorded" for r in rows},
            "tools": dict((s.get("versions") or {}).get("have") or {}, devcut=s.get("code_version"),
                          **({"linear_solver": ",".join(solvers)} if solvers else {})),
            "threads": s.get("threads_env"), "platform": s.get("platform"),
            "ranks": {r["leg"]: (run_record(r["dir"], "nodes") or 0) * (run_record(r["dir"], "ranks_per_node") or 0)
                      for r in rows},
            "mesh_sha256": {k: v[0] for k, v in sorted((build.get("meshes") or {}).items()) if k.startswith("thick-")},
            "inputs_sha256": {k: entrycheck.sha256(p) for k, p in sorted(inputs.items()) if p and os.path.isfile(p)},
            "recipe_constants": build.get("recipe") or {}}


def page_convergence(rec):
    """Q2's entry form of limit.convergence.model_record: {eps_conv, r_bar, types {T: {graded, delta, r, b_conv,
    verdict}}} at the summed form; verdict PASS, REFUSED (a graded type) or NOT-CONVERGED (MA); an infinite number null."""
    def num(x):
        return float(x) if x is not None and np.isfinite(x) else None
    types = {}
    for t in legread.TYPES:
        s, g, ok = rec["types"][t]["summed"], t in rec["graded_types"], rec["types"][t]["converged"]
        types[t] = {"graded": g, "delta": num(s["delta"][0]), "r": num(s["r"][0]), "b_conv": num(s["b_conv"][0]),
                    "verdict": "PASS" if ok else "REFUSED" if g else "NOT-CONVERGED"}
    return {"eps_conv": float(rec["eps_conv"]), "r_bar": float(rec["r_max"]), "types": types}


def json_safe(x):
    """a record with every infinite or undefined number as null (C2: no NaN, no Infinity in a stored JSON)."""
    if isinstance(x, dict):
        return {k: json_safe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [json_safe(v) for v in x]
    return None if isinstance(x, float) and not np.isfinite(x) else x


def not_made_reason(cs):
    """MINORS-OWED 159 (P10BC-R179 (3)): the NOT-MADE reason of records/convergence.json from the check sample's record CS
    (None: a model not sampled): the order legs run on the check sample only, at level r; their record is information."""
    o = (cs or {}).get("order_record")
    if o is None:
        return "order legs on the check sample only: none in this build (P10BC-R38, R179)"
    if o["cause"]:
        return "order legs on the check sample only: this sampled model's were not read (%s)" % o["cause"]
    return ("order legs on the check sample only: this sampled model's ran at level r, their record is "
            "check_sample.order_record (information, no gate); S2.12's record at the finest level is not made")


def convergence_records(plan_row, rows, form):
    """(entry.json's convergence, records/convergence.json): the caller's record (P10e's limit/convergence.py
    model_record, given as plan_row['convergence']) in the page's form; else null and NOT-MADE with the evidence that does
    exist (P10BC-R38: the levels built, the limit's form, a third level)."""
    rec = plan_row.get("convergence")
    if rec is not None:
        return page_convergence(rec), json_safe(rec)
    return None, {"state": "NOT-MADE", "reason": not_made_reason(None),
                  "evidence": {"levels_um": [r["level_um"] for r in rows], "limit_form": form,
                               "third_level": len(rows) >= 3, "end_words": {r["leg"]: r["end_word"] for r in rows}}}


def leg_items(rows, mdir):
    """records/legs/<level um>/<leg>/<file>: every fetched file of each leg (but the transfer's own sums) and its
    configuration's ownership file."""
    items = []
    for r in rows:
        base = "legs/%.6g/%s/" % (r["level_um"], r["lib"])
        for t, _, fs in os.walk(r["dir"]) if os.path.isdir(r["dir"]) else []:
            for f in sorted(fs):
                if f not in ("remote.sha256", "local.sha256"):
                    with open(os.path.join(t, f), "rb") as fh:
                        items.append((base + os.path.relpath(os.path.join(t, f), r["dir"]), fh.read()))
        with open(os.path.join(mdir, "lib", "ownership.csv"), "rb") as fh:
            items.append((base + "ownership.csv", fh.read()))
    return items


def jgap_class(build):
    """P10BC-R75: THE JUNCTION-GAP CLASS of a build, its ONE boolean build.json junction_gap_class (the builder's sentence,
    devcut.jgap); page 7d's 3D flag JUNCTION-GAP is set from it alone (part 2). Another value: REFUSED-INPUT (JGAP-CLASS)."""
    v = build.get("junction_gap_class")
    if type(v) is not bool:
        raise InputRefused("JGAP-CLASS: build.json junction_gap_class is %r, not a boolean" % (v,))
    return v


GAP_CHECK_PLAN, NOT_SAMPLED = "gap-check-plan.json", "NOT SAMPLED"   # P10BC-R80 (2): the plan step's decision, the cause
JGAP_FLAG = "JUNCTION-GAP"   # page 7d (SCH-R53): a 3D entry's flag, set iff the builder's junction-gap class is true
COUNT_CHECK_PLAN, COUNT_CHECK_SIZE = "count-check-plan.json", "SIZE"   # P10BC-R87: the configure step's decision, a cause
CHECK_SAMPLE_PLAN = "check-sample-plan.json"   # P10BC-R104 (3): the plan step's record of the check sample, the entry's input


def gap_check_not_sampled(mdir):
    """P10BC-R80 (2): the gap check record of a class model whose leg the chip's sample did not plan (the plan step's
    MODEL_DIR/GAP_CHECK_PLAN with cause NOT SAMPLED): cause, rule, the model's place and gap in the sample, the sample
    file's sha256; None where the plan recorded no such decision (then a missing leg is refused, NL-R13)."""
    p = os.path.join(mdir, GAP_CHECK_PLAN)
    d = load(p) if os.path.isfile(p) else {}
    if d.get("cause") != NOT_SAMPLED or d.get("sampled") is not False:
        return None
    return {"cause": NOT_SAMPLED, "rule": d["rule"], "order": d["order"], "gap_um": d["gap_um"],
            "sample_sha256": d["sample_sha256"], "words": GAP_CHECK_WORDS, "types": {}}


def check_gap_rows(g):
    """the gap check mesh's measured rows (jgap.gap_counts) with each row's size_um the CHECK's box size (the record's
    boxes, recipe.gap_boxes at GAP_CHECK_DIVISOR: gap / 8), not the polygon set's gap / 4 that gap_counts repeats
    (MINORS-OWED row 26); a row with no box of its plane and gap: KeyError."""
    size = {(b["plane"], b["gap_um"]): b["size_um"] for b in g.get("boxes") or []}
    return [dict(c, size_um=size[(c["plane"], c["gap_um"])]) for c in g.get("gap_counts") or []]


def gap_check_record(build, check, r_row, drive, slots_n):
    """NL-R13 THE GAP CHECK of an entry of the junction-gap class (records/convergence.json gap_check): its mesh (sha256,
    tets, the boxes at gap / 8 with size / r), per Type the relative change v(gap / 8) / v(gap / 4) - 1 of the base leg
    R_ROW's value at the summed form (unit weights: Q's diagonal over the stored drives and the slots), per slot and per
    drive; the verdict a Type (SA, MS: beyond recipe.GAP_CHECK_BARS FAILED; MA RECORDED); the words of the ruling.
    Returns (the record, the Types beyond their bars)."""
    g, R = build["gap_check"], drive_R([r_row])
    q8, q4 = (legread.read_leg(x["dir"], drive["rows"], R, slots_n)["Q"] for x in (check, r_row))
    msh = (build.get("meshes") or {}).get("thick-%s.msh2" % g["tag"])
    rec, bad = {"leg": check["leg"], "tag": g["tag"], "mesh_sha256": msh[0] if msh else None,
                "thick_tets": g.get("thick_tets"), "boxes": g.get("boxes"), "divisor": GAP_CHECK_DIVISOR,
                "words": GAP_CHECK_WORDS, "types": {}}, []
    a0 = next((a for a in (build.get("base") or {}).get("attempts", []) if a.get("tag") == build["base"].get("final_tag")), {})
    rec["gap_measured"] = {"base": a0.get("gap_counts"), "check": check_gap_rows(g)}   # P10BC-R78: read from each mesh
    for t in legread.TYPES:
        d8, d4 = ({s: np.diag(q[(tq, s)]) for tq, s in q if tq == t} for q in (q8, q4))
        rel = lambda a, b: float(a / b - 1.0) if b != 0 else None                         # noqa: E731
        summed = rel(sum(v.sum() for v in d8.values()), sum(v.sum() for v in d4.values()))
        bar = GAP_CHECK_BARS.get(t)
        verdict = "RECORDED" if bar is None else "PASS" if summed is not None and abs(summed) <= bar else "FAILED"
        rec["types"][t] = {"summed": summed, "per_slot": {str(s): rel(d8[s].sum(), d4[s].sum()) for s in sorted(d4)},
                           "per_drive": [rel(a, b) for a, b in zip(sum(d8.values()), sum(d4.values()))], "bar": bar,
                           "verdict": verdict}
        bad += [t] if verdict == "FAILED" else []
    return rec, bad


def far_check_record(build, farc, r_row, drive, libd):
    """THE FAR CHECK of an entry built in its far form on the plan's check sample (records/convergence.json far_check): per
    Type on the OWNED slots summed, the relative change v(r) / v(check) - 1 of level r's wall trace (Q's diagonal over the
    mode rows) and of each lift (a lift row's own energy) against the far check's leg FARC (today's far mesh with the cure
    at the same numbers); a Type's verdict: its largest |change| beyond GAP_CHECK_BARS FAILED (a zero reference: no value,
    FAILED); MA RECORDED. No leg (a build by the net), its mesh failing its gates, no leg row (SIZE) or a leg not DONE:
    its word, nothing read, no verdict. Returns (the record, the Types beyond their bars)."""
    fc = build["far_check"]
    rec = {"tag": fc["tag"], "leg": farc[0]["leg"] if farc else None, "bars": dict(GAP_CHECK_BARS), "types": {}}
    if not fc.get("gates"):
        return dict(rec, word="NO-LEG", why=fc.get("why")), []
    if not fc["gates"]["pass"] or not farc or farc[0]["end_word"] != DONE:
        return dict(rec, word="MESH:" + "+".join(fc["gates"]["failed"]) if not fc["gates"]["pass"] else
                    "NOT-MADE" if not farc else "LEG:%s" % farc[0]["end_word"]), []
    R, L = drive_R([r_row]), sum(1 for x in drive["rows"] if not x.startswith("mode-"))
    qr, qf = (legread.read_leg(x["dir"], drive["rows"], R, libd["slots_n"])["Q"] for x in (r_row, farc[0]))
    bad = []
    for t in legread.TYPES:
        dr, df = (np.diag(sum(q[(t, s)] for s in range(libd["owned"]))) for q in (qr, qf))
        pairs = zip([dr[L:].sum()] + list(dr[:L]), [df[L:].sum()] + list(df[:L]))   # the wall trace, then each lift
        ch = [float(a / b - 1.0) if b != 0 else None for a, b in pairs]
        top, bar = None if None in ch else max(ch, key=abs), GAP_CHECK_BARS.get(t)
        verdict = "RECORDED" if bar is None else "PASS" if top is not None and abs(top) <= bar else "FAILED"
        rec["types"][t] = {"wall_trace": ch[0], "lifts": ch[1:], "largest": top, "bar": bar, "verdict": verdict}
        bad += [t] if verdict == "FAILED" else []
    return dict(rec, word="READ"), bad


def count_check_unplanned(mdir):
    """P10BC-R87: the count check record of a model whose leg at twice the count was not made (MODEL_DIR/COUNT_CHECK_PLAN,
    the configure step's): NOT SAMPLED with its cause (NOT SAMPLED, SIZE: R87 (c), or DRIVE:<sub>), rule, place, kind,
    unknowns, the sample's sha256;
    None where no plan was recorded (no sample given) or the plan made the leg."""
    p = os.path.join(mdir, COUNT_CHECK_PLAN)
    d = load(p) if os.path.isfile(p) else {}
    if not d.get("cause"):
        return None
    return {"word": NOT_SAMPLED, "cause": d["cause"], "rule": d["rule"], "order": d["order"], "kind": d["kind"],
            "unknowns": d["unknowns"], "sample_sha256": d["sample_sha256"], "words": recipe.COUNT_CHECK_WORDS, "types": {}}


def count_check_record(r, mdir, R, slots, owned):
    """P10BC-R87 (b), ME-R43 (2): THE COUNT CHECK of a sampled model (records/convergence.json count_check) from its leg R at
    twice the count on level r's mesh (its drive set MODEL_DIR/buildlist.COUNT_CHECK_DRIVE), per Type on the OWNED slots
    summed (the served part): the share of the response form's trace (Q's diagonal over the mode rows) in the modes from the
    count on, and each check drive served at the count (its first G-1+K rows: drive.check_rows' prefix) and at twice the
    count, both from this one leg's Q (as the model-error lane's indicator); information, no bar. A leg not DONE: its end
    word as the cause, nothing read."""
    dj = load(os.path.join(mdir, buildlist.COUNT_CHECK_DRIVE, "drive.json"))
    K, K2, G = recipe.MODE_COUNT, int(dj["K"]), len(dj["groups"])
    pl = load(os.path.join(mdir, COUNT_CHECK_PLAN))
    rec = dict({k: pl.get(k) for k in ("rule", "order", "kind", "unknowns", "sample_sha256")}, leg=r["leg"], K=K, K2=K2,
               wall_sha256=dj["wall_sha256"], words=recipe.COUNT_CHECK_WORDS,
               cause=None if r["end_word"] == DONE else "LEG:%s" % r["end_word"], types={})
    if rec["cause"]:
        return rec
    q, C, n = legread.read_leg(r["dir"], dj["rows"], R, slots)["Q"], check_rows(G, K2), G - 1 + K
    for t in legread.TYPES:
        Q = sum(q[(t, s)] for s in range(owned))
        d = np.diag(Q)[G - 1:]
        rec["types"][t] = dict({nm: {"at_K": float(c[:n] @ Q[:n, :n] @ c[:n]), "at_2K": float(c @ Q @ c)}
                                for nm, c in zip(("CHECK", "CHECK2"), C)}, trace_share_above=float(d[K:].sum() / d.sum()))
    return rec


def check_sample_plan(mdir):
    """P10BC-R104 (3): the plan step's record of the check sample (MODEL_DIR/CHECK_SAMPLE_PLAN) or None (no sample given)."""
    p = os.path.join(mdir, CHECK_SAMPLE_PLAN)
    return load(p) if os.path.isfile(p) else None


def check_sample_record(csp, cause, rows, third, orders, drive, libd):
    """P10BC-R104 (3): (records/convergence.json check_sample, the third level's leg to read or None, why the three-level check
    is not read or None) from the plan step's record CSP. A model not sampled: its cause NOT SAMPLED and its place; a sampled
    model's second build: its third level (built, the build's reason, SIZE where the plan did not make its leg (P10BC-R117
    MAJOR-1), its leg's end word) and its order legs
    (order_legs_record); an entry NOT-BUILT (CAUSE): nothing read, cause ENTRY:<cause>. Information, no bar."""
    rec = dict({k: csp.get(k) for k in ("rule", "sample_sha256", "first", "chip", "kind", "order", "forced", "sampled",
                                       "cause")}, words=recipe.COUNT_CHECK_WORDS)
    rec.update({"second": csp["second"]} if csp.get("second") else {})   # P10BC-R117 MINOR-5: a refused second build
    if csp["cause"] is not None:
        return rec, None, None
    if cause is not None:
        return dict(rec, cause="ENTRY:%s" % cause), None, None
    tl = dict(csp.get("third_level") or {}, end_word=third[0]["end_word"] if third else None)
    ol = order_legs_record(csp, rows[0], orders, drive, libd["slots_n"], libd["owned"])
    rec.update(third_level=tl, order_legs=ol, order_record=order_record(rows, orders, ol, drive, libd["slots_n"], libd["owned"]))
    if not tl.get("built"):
        why = "CAP" if tl.get("reason") == "CAP" else "NOT-BUILT:%s" % tl.get("reason")
    elif tl.get("cause") == "SIZE":                   # P10BC-R117 MAJOR-1: no node count of the table holds it: not made
        why = "SIZE"
    else:
        why = None if tl["end_word"] == DONE else "LEG:%s" % (tl["end_word"] or "ABSENT")
    return rec, third[0] if why is None else None, why


def order_legs_record(csp, r_row, orders, drive, slots_n, owned):
    """P10BC-R104 (3): THE ELEMENT-ORDER LEGS of a sampled model (check_sample.order_legs): each planned leg's Order, unknowns
    and layout (the plan step's record CSP), and per Type the relative change v(p -+ 1) / v(p) - 1 of level r's value at
    unit weights (Q's diagonal over the stored drives, as the gap check reads it) against its leg R_ROW at Order p: the OWNED
    slots summed (the served part) and per slot; information, no bar. A leg not made (SIZE), absent or not DONE: its cause
    (SIZE, LEG:ABSENT, LEG:<end word>), nothing read; a leg whose resolved Solver.Order is not its planned Order, or every
    leg where R_ROW's is not configure.ORDER: LEG:ORDER (P10BC-R117 MINOR-3), nothing read."""
    from .configure import ORDER
    order_of = lambda d: load(os.path.join(d, legread.RESOLVED)).get("Solver", {}).get("Order")   # noqa: E731
    R, got, out, r_ok = drive_R([r_row]), {r["lib"]: r for r in orders}, {}, order_of(r_row["dir"]) == ORDER
    qp = legread.read_leg(r_row["dir"], drive["rows"], R, slots_n)["Q"]
    rel = lambda a, b: float(a / b - 1.0) if b != 0 else None   # noqa: E731
    for leg, pl in sorted(csp["legs"].items()):
        r = got.get(leg)
        why = pl["cause"] or ("LEG:ABSENT" if r is None else None if r["end_word"] == DONE else "LEG:%s" % r["end_word"])
        why = "LEG:ORDER" if why is None and not (r_ok and order_of(r["dir"]) == pl["order"]) else why
        out[leg] = dict(pl, leg=r["leg"] if r else None, cause=why, types={})
        q = legread.read_leg(r["dir"], drive["rows"], R, slots_n)["Q"] if why is None else {}
        for t in legread.TYPES if why is None else ():
            d, dp = ({s: float(np.trace(x[(tq, s)])) for tq, s in x if tq == t} for x in (q, qp))
            out[leg]["types"][t] = {"owned": rel(sum(d[s] for s in range(owned)), sum(dp[s] for s in range(owned))),
                                    "per_slot": {str(s): rel(d[s], dp[s]) for s in sorted(dp)}}
    return out


ORDER_RECORD_FORM = ("S2.12's summed probe (limit.convergence.type_record) at level_um, the level the element-order legs ran; "
                     "h_move against Order p at pair_level_um (the finer level of the pair); the owned slots' energies at "
                     "unit weights over the stored drives")


def owned_energies(leg_dir, drive, R, slots_n, owned):
    """{Type: the OWNED slots' energy at unit weights over the stored drives} of one leg (Q's diagonal summed over the
    drives, then over slots 0 .. OWNED - 1, as order_legs_record sums it)."""
    q = legread.read_leg(leg_dir, drive["rows"], R, slots_n)["Q"]
    return {t: sum(float(np.trace(q[(t, s)])) for s in range(owned)) for t in legread.TYPES}


def order_record(rows, orders, legs, drive, slots_n, owned):
    """P10BC-R183 (3), MINORS-OWED 159: THE ORDER RECORD of a sampled model (check_sample.order_record) in the builders' own
    form (ORDER_RECORD_FORM): per Type delta, r, b_conv and h_move of Orders p - 1, p, p + 1 at level r (ROWS[0]) with Order
    p at level r / 2 (ROWS[1]). Information, no gate: S2.12's refusal is not applied, the entry's convergence stays null.
    Not made (its cause, no Type) unless both order legs were read (LEGS: order_legs_record's) and level r / 2 exists."""
    from limit.convergence import EPS_CONV, type_record
    from .configure import ORDER
    lo, hi = (next(k for k, o in buildlist.ORDER_LEGS.items() if o == ORDER + d) for d in (-1, 1))
    why = ["%s %s" % (k, (legs.get(k) or {}).get("cause", "LEG:ABSENT")) for k in (lo, hi)
           if (legs.get(k) or {}).get("cause", "LEG:ABSENT") is not None] + (["no level r / 2"] if len(rows) < 2 else [])
    rec = {"level_um": rows[0]["level_um"], "pair_level_um": rows[1]["level_um"] if len(rows) > 1 else None,
           "orders": [ORDER - 1, ORDER, ORDER + 1], "form": ORDER_RECORD_FORM, "words": recipe.COUNT_CHECK_WORDS,
           "cause": "; ".join(why) or None, "types": {}}
    if why:
        return rec
    got, R = {r["lib"]: r for r in orders}, drive_R([rows[0]])
    E = [owned_energies(d, drive, R, slots_n, owned) for d in (got[lo]["dir"], rows[0]["dir"], got[hi]["dir"], rows[1]["dir"])]
    for t in legread.TYPES:
        s = type_record(*(e[t] for e in E), EPS_CONV)["summed"]
        rec["types"][t] = {k: s[k][0] for k in ("delta", "r", "b_conv", "h_move")}
    return json_safe(rec)


def third_level_check(per, levels, process):
    """NL-R8 (b), P10BC-R73 (4): THE THIRD-LEVEL CHECK of a model read at three corner levels (limit.check.check_model,
    the 3D bars), MA's by the two-term form of the profile's two lines (limit.exponents.two_term_rates); a Type's
    energies at a level: each stored drive's own energy over the whole model (Q's diagonal summed over the slots).
    REPORTED in records/convergence.json (third_level_check): it fails no entry (S2.7). None below three levels. Each Type
    with a rate also carries pair_limits (P10BC-R183 (3), MINORS-OWED 159): the limits of the pairs (h, h / 2) and (h / 2,
    h / 4) at its rate of record (limit.check.extrapolate, the summed drives) and their signed relative difference."""
    if len(levels) != 3:
        return None
    from limit import check as lcheck, exponents
    E = {t: [sum(np.diag(q) for (tq, _), q in sorted(per[h]["Q"].items()) if tq == t) for h in levels] for t in legread.TYPES}
    rates = exponents.exponents(process)
    out = lcheck.check_model("3D", E, rates, two_term=exponents.two_term_rates(process))
    for t in [t for t in legread.TYPES if rates[t] is not None]:
        l12, l24 = (float(lcheck.extrapolate(np.sum(E[t][k]), np.sum(E[t][k + 1]), rates[t])) for k in (0, 1))
        out[t]["pair_limits"] = {"L_h_h2": l12, "L_h2_h4": l24, "difference": l24 / l12 - 1.0 if l12 != 0 else None}
    return json_safe(out)


def arrays_of(basis, drive, rows, lib, form, problem, check3=None):
    """F2: the basis arrays (X, T, group, sheet, V) and, for a BUILT entry, Q_s<i>_<T>, QC_s<i>_<T> and QX_s<i>_<T> at the
    served form, C and seg_s<i>; returns (arrays, exponents, the third-level check or None). CHECK3 (P10BC-R104 (3)): a
    check sample's third level's leg, read for the third-level check only (never served: the library's form, G1)."""
    from limit import stamps as lstamps
    with np.load(basis, allow_pickle=False) as z:
        A = {k: z[k] for k in ("X", "T", "group", "sheet", "V", "C")}
    bind_basis(A, drive)
    C = A.pop("C")
    if not rows:
        return A, None, None
    levels = [r["level_um"] for r in rows]
    per = {r["level_um"]: legread.read_leg(r["dir"], drive["rows"], drive_R(rows), lib["slots_n"]) for r in rows}
    fab = dict({k: problem["profile"][k] for k in PROFILE_NAMES}, SubstratePermittivity=float(lib["substrate"]))
    proc = lstamps.process_from_fields(fab, {t: [v["Thickness"], v["Permittivity"]] for t, v in lib["layers"].items()})
    sq, expo = served(form, levels, per, proc)
    for (t, s), (q, qc, qx) in sq.items():
        A["Q_s%d_%s" % (s, t)], A["QC_s%d_%s" % (s, t)], A["QX_s%d_%s" % (s, t)] = q, qc, qx
    A["C"] = C
    A.update({"seg_s%d" % i: s for i, s in segments(os.path.join(lib["dir"], "ownership.csv"), lib["owned"]).items()})
    if check3 is not None:
        per[check3["level_um"]] = legread.read_leg(check3["dir"], drive["rows"], drive_R(rows + [check3]), lib["slots_n"])
        levels = levels + [check3["level_um"]]
    return A, expo, third_level_check(per, levels, proc)


def drive_R(rows):
    """R of the legs (the resolved configurations' EdgeDistances, one value for every leg and entry)."""
    Rs = {d.get("EdgeDistances", [None])[0] for r in rows for d in
          load(os.path.join(r["dir"], legread.RESOLVED))["Boundaries"]["Postprocessing"]["Dielectric"]}
    if len(Rs) != 1 or None in Rs:
        raise InputRefused("the legs' EdgeDistances %s are not one R" % sorted(map(str, Rs)))
    return float(Rs.pop())


def target_name(target, P, form, recipe_version=RECIPE_VERSION):
    """I1: the target must be <store>/3d/<key>/<recipe version>/<profile stamp>/<limit form>/b<NNNN>; (name, serial)."""
    parent = "3d/%s/%s/%s/%s" % (P["key"], recipe_version, profile_stamp(P["profile"]), form)
    parts = target.split("/")
    if len(parts) < 7 or "/".join(parts[-6:-1]) != parent or len(parts[-1]) != 5 or parts[-1][0] != "b" or \
            not parts[-1][1:].isdigit():
        raise InputRefused("TARGET: %s is not <store>/%s/b<NNNN>" % (target, parent))
    return "/".join(parts[-6:]), int(parts[-1][1:])


def drive_refusal(basis):
    """MODEL_DIR/drive/refused.json (the drive set's refusal, with what it computed before it: K, K_cause, k_inputs, the
    box), or None."""
    rp = os.path.join(os.path.dirname(basis), "refused.json")
    return load(rp) if os.path.isfile(rp) else None


def k_of(drive, refused, P):
    """P10BC-R53, R54: the (K, K_cause, K_check) stored. The builder's (K, K_cause) = THE ONE COUNT (devcut.recipe.MODE_COUNT,
    MODE_COUNT_CAUSE: P10BC-R85 (3)), as the drive set (or its refusal) recorded it (else K-COUNT); with the problem's record
    (the product's): the larger K, the cause of the side that gave it (the product's on a tie), K_check {product, builder,
    word AGREE|DISAGREE}, the drive set built with it (a record above the drive set's K: K-RECORD, P10BC-R59; else
    K-COUNT); no builder evaluation: the record's; none: NO-K."""
    src = drive if drive is not None else refused if refused and "K" in refused else None
    prod = None if P.get("K") is None else (P["K"], P["K_cause"])
    if src is None:
        if prod is None:
            raise InputRefused("NO-K: no K computed before the refusal and none recorded in the problem")
        one = (recipe.MODE_COUNT, recipe.MODE_COUNT_CAUSE)   # P10BC-R97 (3), MINOR-3: never below the one count
        return (prod if prod[0] >= one[0] else one) + (None,)
    chk = src.get("K_check")
    b = (chk["builder"]["K"], chk["builder"]["K_cause"]) if chk else (src["K"], src["K_cause"])
    if b != (recipe.MODE_COUNT, recipe.MODE_COUNT_CAUSE):
        raise InputRefused("K-COUNT: the builder's K %r %r is not the one count %r %r" % (
            b + (recipe.MODE_COUNT, recipe.MODE_COUNT_CAUSE)))
    want = b if prod is None else prod if prod[0] >= b[0] else b
    check = None if prod is None else {"product": {"K": prod[0], "K_cause": prod[1]}, "builder": {"K": b[0], "K_cause": b[1]},
                                        "word": "AGREE" if prod == b else "DISAGREE"}
    if drive is not None and prod is not None and prod[0] > drive["K"]:   # P10BC-R59: the page's K-RECORD (R10, B)
        raise InputRefused("K-RECORD: the problem's K record %r %r is above the drive set's K %r" % (
            prod[0], prod[1], drive["K"]))
    if drive is not None and ((drive["K"], drive["K_cause"]) != want or chk != check):
        raise InputRefused("K-COUNT: the drive set's K %r %r is not the larger of its record and the one count %r" % (
            drive["K"], drive["K_cause"], want))
    return want[0], want[1], check


def state_of(build, drive, basis, rows):
    """(cause, chain) of a model that is NOT-BUILT (X2), or (None, []): the build's number, the drive set's refusal
    (MODEL_DIR/drive/refused.json), a leg whose end word is not DONE."""
    if not build.get("built"):
        return build_cause(build)
    if drive is None:
        r = drive_refusal(basis)
        if r is None:
            raise InputRefused("no basis %s and no refusal of its drive set" % basis)
        return "CONDUCTORS", ["drive:%s" % r["sub"]]
    lp = os.path.join(os.path.dirname(os.path.dirname(basis)), "lib", "legs.json")
    ref = load(lp).get("refused") if os.path.isfile(lp) else None
    if ref and ref["sub"] == "OWNERSHIP":   # P10BC-R57, R67 (SCH-R46): the NOT-BUILT record stored, no basis, slots 0 / 0
        return "OWNERSHIP", ["configure:OWNERSHIP"]
    if ref:   # P10BC-R39 (NO-SA): X2's nearest cause; the page has none for a mesh lacking an interface type (named gap)
        return "MESH-GATE", ["configure:%s" % ref["sub"]]
    bad = ["%s:%s" % (r["lib"], r["end_word"]) for r in rows if r["end_word"] != DONE]
    return ("LEG", bad or ["no leg solved"]) if bad or not rows else (None, [])


QUADRATURE_3D = "mfem-tet-order6-24pt"   # F8 (3): the rule a sub-tetrahedron at p = 4 (order 2p - 2; recorded, not compared)


def routine_version(leg_dir):
    """the cut-cell routine's version a leg ran (F8 (3): recorded, never compared): its binary's GitTag in postpro/palace.json."""
    p = os.path.join(leg_dir, "postpro", "palace.json")
    if not os.path.isfile(p) or not isinstance(load(p).get("GitTag"), str):
        raise InputRefused("CELL-LEG: %s holds no GitTag (the routine's version)" % p)
    return load(p)["GitTag"]


def cell_part(mdir, rows, drive, owned, box, R, stamps, C):
    """THE CELL OF A VERSION-2 BUILT ENTRY (F8; ERRATA-v2 E2, E9-E11; CONTRACT-B2 3-6): (arrays, stamp, records items, the
    state R12 will give, C the entry's check weights). G-CELL first (every owned row at least R inside BOX: else the stamp's gate G-CELL and no array);
    then the ONE LEG, the finest stored level ROWS[-1] (E11: never extrapolated), read by devcut.cellread; VR, MR by
    devcut.cellref on the leg's own ownership file and the window's films; each keyed level's record cell.json (I2)."""
    own = list(range(owned))
    o_rows, o_slots = cellref.ownership_rows(os.path.join(mdir, "lib", "ownership.csv"), recipe.CELL_GROUP)
    keyed = (cell_record(mdir) or {}).get("legs") or []
    if not rows or rows[-1]["lib"] not in keyed:
        raise InputRefused("CELL-LEG: the finest level's leg %s carries no cut-cell key (keyed: %s)" % (
            rows[-1]["lib"] if rows else None, keyed))
    stamp = dict(cellread.STAMP_WORDS, R_um=stamps["R_um"], quadrature=QUADRATURE_3D,
                 routine_version=routine_version(rows[-1]["dir"]), gate="PASS")
    if not cellref.gate_3d(o_rows, o_slots, own, R, box["lo"], box["hi"]):
        return {}, dict(stamp, gate="G-CELL"), [], ("D-REFUSED G-CELL", "an owned row within R of the box")
    films = cellref.films_3d(load(os.path.join(mdir, "mesh", "w0000", "pset-thick.json")))
    ref = cellref.references_3d(o_rows, o_slots, own, R, box["lo"], box["hi"], films)
    n = len(drive["rows"])
    got = [(r, cellread.read_leg_cells(os.path.join(r["dir"], "postpro"), n, n + 2, own, 3)) for r in rows if r["lib"] in keyed]
    one = got[-1][1]
    A = {"EC": one["EC"]}
    for i in own:
        A.update({"%s_s%d" % (a, i): one["slots"][i][a] for a in ("D", "DC", "DX", "DB", "VC", "VM")},
                 **{"VR_s%d" % i: ref[i][0], "MR_s%d" % i: ref[i][1]})
    S = [{a: A["%s_s%d" % (a, i)] for a in entrycheck.F8} for i in own]
    return A, stamp, cell_records(got, ref), cellread.cell_state(stamp, S, A["EC"], C, stamps["R_um"])


def cell_records(got, ref):
    """records/legs/<level um>/<leg>/cell.json of each keyed level (SCH-R52, I2; information, no check): per owned sub-slot
    VC, VM, DC and DB of that leg, VR, MR (the reference: one an entry); the finest's also the signed (DC_finest - DC of the
    next coarser keyed level) / EC per sub-slot and check."""
    items = []
    for k, (r, c) in enumerate(got):
        slots = {str(i): {"VC": float(a["VC"][0]), "VM": a["VM"].tolist(), "DC": a["DC"].tolist(), "DB": a["DB"].tolist(),
                          "VR": float(ref[i][0][0]), "MR": ref[i][1].tolist(), "lattice_undecided_um3": float(ref[i][2])}
                 for i, a in c["slots"].items()}
        rec = {"leg": r["lib"], "level_um": r["level_um"], "stored": k == len(got) - 1, "EC": c["EC"].tolist(), "slots": slots}
        if k == len(got) - 1 and k > 0:
            prev = got[k - 1][1]
            rec["dDC_over_EC"] = {str(i): ((a["DC"] - prev["slots"][i]["DC"]) / c["EC"]).tolist() for i, a in c["slots"].items()}
        items.append(("legs/%.6g/%s/cell.json" % (r["level_um"], r["lib"]), dumps(json_safe(rec)).encode()))
    return items


def write_entry(problem, plan_row, legs, basis, target, field="electrostatic", test=False, said=None):
    """THE INTERFACE (the page's P2; T15-R3): the entry of the model whose basis is BASIS into TARGET (via .partial);
    returns (word, name, npz sha256 or '-'), word STORED, NOT-BUILT or REFUSED-EXISTS; raises InputRefused. TEST: a
    version-1 problem's entry, stamped converted, into a test library (P10BC-R53, W17). SAID: a callable given the
    writer's other printed lines ('K-CHECK <AGREE|DISAGREE> <name>')."""
    target, basis, P = os.path.abspath(target).rstrip("/"), os.path.abspath(basis), read_problem(problem, test)
    if os.path.isfile(index_path(target)):              # P10BC-R134 (3): the store's index carries the literal
        idx = load(index_path(target))
        matching_radius(idx.get("MatchingRadius"), "the store's index %s" % index_path(target))
        rule_version(idx.get("RuleVersion"), "the store's index %s" % index_path(target))   # RV-R2 (b)
    if test and not P["v1"]:
        raise InputRefused("TEST: the TEST option reads version-1 problems only; %s is of the page's version 2" % problem)
    form = plan_row.get("limit_form") or "NONE"
    version = entry_version_of(os.path.dirname(os.path.dirname(basis)), plan_row)   # F6; never configured: the row's
    name, serial = target_name(target, P, form, recipe_version_of(os.path.dirname(os.path.dirname(basis)), plan_row))
    if P["v1"]:
        test_library(target)
    rank, prec = plan_record(plan_row, P, box=version == 2)
    if os.path.exists(target):
        return "REFUSED-EXISTS", name, "-"
    part, mdir = target + ".partial", os.path.dirname(os.path.dirname(basis))
    if os.path.exists(part):
        raise InputRefused("%s exists" % part)
    build, dj = load(os.path.join(mdir, "build.json")), os.path.join(os.path.dirname(basis), "drive.json")
    bind_problem(build, P, plan_row, mdir)            # P10BC-R58: the folder is the problem's, the plan row's legs the folder's
    drive = load(dj) if os.path.isfile(basis) and os.path.isfile(dj) else None
    rows = leg_rows(mdir, plan_row, legs) if legs else []
    check, rows = [r for r in rows if r["tag"] == GAP_CHECK_TAG], [r for r in rows if r["tag"] != GAP_CHECK_TAG]
    farc, rows = [r for r in rows if r["tag"] == recipe.FAR_CHECK_TAG], [r for r in rows if r["tag"] != recipe.FAR_CHECK_TAG]
    cc = buildlist.COUNT_CHECK_LEG                    # P10BC-R87: the count check leg is no level of the entry
    count, rows = [r for r in rows if r["lib"] == cc], [r for r in rows if r["lib"] != cc]
    csp = check_sample_plan(mdir)                     # P10BC-R104 (3): the order legs and a second build's third level
    orders, rows = [r for r in rows if r["lib"] in buildlist.ORDER_LEGS], [r for r in rows if r["lib"] not in buildlist.ORDER_LEGS]
    second = bool(build.get("check_sample"))          # its third level is a check, never a stored level (G1)
    third, rows = ([r for r in rows if r["lib"] == buildlist.THIRD_LEVEL_LEG] if second else [],
                   [r for r in rows if not (second and r["lib"] == buildlist.THIRD_LEVEL_LEG)])
    if (orders or second) and (csp is None or csp["cause"] is not None):
        raise InputRefused("CHECK-SAMPLE: a sampled model's legs without the plan step's record %s" % CHECK_SAMPLE_PLAN)
    manifest = trace_manifest(plan_row.get("trace_manifest") or os.path.join(mdir, "traces", "trace-manifest.tsv"))
    op = os.path.join(mdir, "lib", "ownership.csv")
    if rows and not manifest:                         # P10BC-R52 (c): a leg read traces: never an empty proof
        raise InputRefused("TRACE-MANIFEST: no trace manifest (the plan row's or traces/trace-manifest.tsv) for the legs")
    for r in rows + check + third + orders + farc:    # P10BC-R52 (a): every leg bound to this model
        bind_leg(r, build, manifest, entrycheck.sha256(op) if os.path.isfile(op) else None)
    for r in count:                                   # P10BC-R87: the count check leg on its own traces
        bind_leg(r, build, trace_manifest(os.path.join(mdir, buildlist.COUNT_CHECK_TRACES, "trace-manifest.tsv")),
                 entrycheck.sha256(op) if os.path.isfile(op) else None)
    cause, chain = state_of(build, drive, basis, rows + check)
    conv, conv_rec = convergence_records(plan_row, rows, form)
    if cause is None and conv is not None and any(v["verdict"] == "REFUSED" for v in conv["types"].values()):
        cause, chain = "CONVERGENCE", ["%s:REFUSED" % t for t, v in sorted(conv["types"].items()) if v["verdict"] == "REFUSED"]
    st = stamps_of(P, drive_R(rows) if cause is None else float(build["R_um"]))
    lp = os.path.join(mdir, "lib", "legs.json")
    if drive is not None and not os.path.isfile(lp):
        raise InputRefused("a drive set without its legs' configuration (%s)" % lp)
    lib = load(lp) if drive is not None and cause != "OWNERSHIP" else {"slots": [], "owned_slots": 0}   # SCH-R46: 0 / 0
    libd = {"dir": os.path.join(mdir, "lib"), "slots_n": len(lib["slots"]), "owned": lib["owned_slots"],
            "layers": st["interface_layers"], "substrate": st["substrate_permittivity"]}
    if jgap_class(build):                             # NL-R13, R14: the class's gap check and MA's named uncertainty
        unsampled = gap_check_not_sampled(mdir) if not check else None   # P10BC-R80 (2): the leg on a sample
        if cause is None and not check and unsampled is None:
            raise InputRefused("GAP-CHECK: an entry of the junction-gap class without its gap check leg (NL-R13)")
        if cause is None and unsampled is not None:
            conv_rec["gap_check"] = unsampled
        elif cause is None:
            conv_rec["gap_check"], bad = gap_check_record(build, check[0], rows[0], drive, libd["slots_n"])
            if bad:                                   # beyond SA's or MS's bar: NOT-BUILT, cause CONVERGENCE
                cause, chain = "CONVERGENCE", ["gapcheck:%s:%+.4f%%" % (t, 100.0 * conv_rec["gap_check"]["types"][t]["summed"])
                                               for t in bad]
        conv_rec["junction_gap_class"] = {"ma_uncertainty": JGAP_MA_UNCERTAINTY, "ruling": "NL-R14: MA's two-level value "
                                          "between two film walls is not a corner's; stored with this named uncertainty"}
    if cause is None and build.get("far_check"):     # the far recipe's far check: a miss is the model's post-solve net
        conv_rec["far_check"], bad = far_check_record(build, farc, rows[0], drive, libd)
        if bad:                                       # beyond SA's or MS's bar: NOT-BUILT, cause CONVERGENCE
            ty = conv_rec["far_check"]["types"]
            cause, chain = "CONVERGENCE", ["farcheck:%s:%s" % (t, "NO-VALUE" if ty[t]["largest"] is None else
                                                             "%+.4f%%" % (100.0 * ty[t]["largest"])) for t in bad]
    if cause is None and (count or count_check_unplanned(mdir)):   # P10BC-R87: the count check records, it never judges
        conv_rec["count_check"] = count_check_record(count[0], mdir, drive_R(rows), libd["slots_n"], libd["owned"]) \
            if count else count_check_unplanned(mdir)
    if any(L.get("cap") for L in build.get("levels") or []):   # NL-R15: the third level over the cell cap, not built
        conv_rec.update(third_level_check=None, third_level_reason="CAP")
    read3 = None                                      # P10BC-R104 (3): the check sample, recorded, no bar (its entry stored)
    if csp is not None:
        conv_rec["check_sample"], read3, why = check_sample_record(csp, cause, rows, third, orders, drive, libd)
        conv_rec.update({"third_level_check": None, "third_level_reason": why} if why else {})
        if conv is None:                              # MINORS-OWED 159: the reason names where the order record is
            conv_rec["reason"] = not_made_reason(conv_rec["check_sample"])
    for r in rows + third + orders if cause is None else []:   # EVERY Dielectric entry (a Type and slot) at the stamp's layer
        ds = load(os.path.join(r["dir"], legread.RESOLVED))["Boundaries"]["Postprocessing"]["Dielectric"]
        bad = [d["Index"] for d in ds if st["interface_layers"].get(d["Type"]) != {"Thickness": d["Thickness"],
                                                                                 "Permittivity": d["Permittivity"]}]
        if bad or {d["Type"] for d in ds} != set(st["interface_layers"]):
            raise InputRefused("LAYERS: leg %s: its Dielectric entries %s are not at the stamp's interface layers" % (
                r["leg"], bad or "(a Type missing)"))
    try:
        A, expo, chk = arrays_of(basis, drive, rows if cause is None else [], libd, form, P, read3) if drive and \
            cause != "OWNERSHIP" else ({}, None, None)   # SCH-R46: an OWNERSHIP record stores no basis (no entry.npz)
    except legread.LegRefused as x:
        raise InputRefused(str(x))
    if chk is not None:                               # NL-R8 (b): REPORTED beside the convergence record, failing nothing
        conv_rec["third_level_check"] = chk
    wall = None
    try:                                              # SCH-R34: a wall failing the wall checks: stored without its basis
        entrycheck.wall_refusal(A, len(drive["groups"])) if drive and A else None
    except entrycheck.EntryRefused as x:
        wall, A, cause, chain = {"refused": x.name, "why": str(x)}, {}, "CONDUCTORS", ["wall:%s" % x.name]
    fr = load(os.path.join(mdir, "frame.json"))
    M = canon_m(fr["M"])
    X, refused = A.get("X"), drive_refusal(basis) if drive is None else None
    K, K_cause, K_check = k_of(drive, refused, P)
    if version == 2:                                  # draft 7e's B: the one count, ONE-COUNT, the record's alike (P6-R54 (B))
        if P["v1"] or K != recipe.MODE_COUNT:
            raise InputRefused("MODE-COUNT: a version-2 entry's K %r is not the one count %d" % (K, recipe.MODE_COUNT))
        K_cause, prec = recipe.MODE_COUNT_CAUSE_V2, dict(prec, K=K, K_cause=recipe.MODE_COUNT_CAUSE_V2)
    if refused and refused.get("sub") in ("NO-CONTACT", "NO-SHEET-CONTACT"):
        wall = {"refused": refused["sub"], "why": refused.get("why")}
    if wall and drive:                                # the box of the wall refused (its basis not stored)
        with np.load(basis, allow_pickle=False) as z:
            X = z["X"]
    box = {"lo": (X.min(0) + 0.0).tolist(), "hi": (X.max(0) + 0.0).tolist()} if X is not None else (refused or {}).get(
        "box") or domain_box(mdir) or {"lo": [], "hi": []}   # R54: the refusal's box; R59: the window's; none: named
    stamp, citems, cstate = None, [], None
    if version == 2 and cause is None and A:          # F8: the cell of the one leg (a G-CELL gate keeps no array)
        try:
            cA, stamp, citems, cstate = cell_part(mdir, rows, drive, libd["owned"], box, drive_R(rows), st, A["C"])
        except cellread.CellLegRefused as x:          # a keyed leg without its complete cell files: a broken leg, by name
            raise InputRefused(str(x))
        A.update(cA)
    e = {"entry_version": version, "family": "3D", "kind": P["kind"], "key": P["key"], "name": name, "build_serial": serial,
         "supersedes": plan_row.get("supersedes") or None, "state": "BUILT" if cause is None else "NOT-BUILT",
         "flags": [JGAP_FLAG] if jgap_class(build) else [],   # page 7d's B (SCH-R53, P10BC-R75 (A)): iff the class
         "not_built": None if cause is None else {"cause": cause, "chain": chain, "node_h": float(sum(r["node_h"] for r in
                                                                                                   rows + check)),
                                                  "end_words": {r["leg"]: r["end_word"] for r in rows + check}},
         "converted_from": {"lane_path": os.path.abspath(problem), "sha256": hashlib.sha256(P["raw"]).hexdigest()} if P["v1"]
         else None, "npz_sha256": None, "rank": rank, "box_of": None, "problem": prec,
         "substrate_side": device_substrate_side(mdir, float(json.loads(P["raw"])["z0"])) if P["v1"] else P["substrate_side"],
         "box": box,
         "groups": [{k: g[k] for k in ("group", "kind", "served", "sheets")} for g in drive["groups"]] if drive else [],
         "rep_conductors": [[g["device_conductor"]] for g in drive["groups"]] if drive else [],
         "K": K, "K_cause": K_cause,
         "slots": libd["slots_n"], "owned_slots": libd["owned"],
         "limit": {"form": form, "levels_um": [r["level_um"] for r in rows] or meshed_levels(build),
                   "exponents": expo}, "convergence": conv,
         "stamps": st, "recorded": dict(recorded_of(build, rows + check, {"problem": problem, "basis": basis, "device.npz": os.path.join(
             mdir, "device.npz")}, lib.get("legs", ())), metal_definition=None if P["v1"] else METAL_DEFINITION),
         "proof": {"builder_source_sha256": tree_sha(os.path.dirname(HERE)), "trace_tool": "devcut.traces %s" % entrycheck.sha256(
             os.path.join(HERE, "traces.py"))[:16], "trace_manifest": manifest},
         "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "frame": {"O": (np.asarray(fr["O"], float) + 0.0).tolist(), "M": M.tolist(), "mirror": bool(np.linalg.det(M) < 0),
                   "z0": float(json.loads(P["raw"])["z0"]) + 0.0}}
    if version == 2:                                  # B: the cell stamp (null: NOT-BUILT, D-ABSENT)
        e["cell"] = stamp
    if form != "NONE":                                # the library's exponents: the profile's, BUILT or not (T1)
        e["limit"]["exponents"] = library_exponents(st)
    rec = {"build": build, "drive": {k: v for k, v in (drive or {}).items() if k != "lam"}, "legs": rows,
           "kinds": load(os.path.join(mdir, "kinds.json")) if os.path.isfile(os.path.join(mdir, "kinds.json")) else None,
           "frame": fr, "K_read": drive is not None, "plan_row": {k: v for k, v in plan_row.items() if k != "convergence"},
           "K_check": K_check, "wall": wall}            # B's K row: the K check; X1 / SCH-R34: the wall's refusal
    rec["linear_solver"] = {r["leg"]: legread.solver_counts(r["dir"]) for r in rows + check + count + third + orders
                            if r["end_word"] == DONE}  # P10BC-R183 (3): each ended leg's iterations and solves, a flag
    items = [("build.json", dumps(rec).encode()), ("problem.json", P["raw"]), ("convergence.json", dumps(conv_rec).encode())]
    items += [("sources.json", dumps({"lam": drive["lam"], "rows": drive["rows"]}).encode())] if drive else []
    items += leg_items(rows, mdir) + citems
    try:
        os.makedirs(os.path.join(part, "records"))
        if A:
            np.savez(os.path.join(part, "entry.npz"), **{k: np.ascontiguousarray(A[k], dtype=np.dtype(entrycheck.dtype_of(k)))
                                                         for k in entrycheck.member_names(e)})
            e["npz_sha256"] = entrycheck.sha256(os.path.join(part, "entry.npz"))
        with open(os.path.join(part, "entry.json"), "w") as f:
            f.write(dumps(e))
        write_records(os.path.join(part, "records"), items)
        entrycheck.check(part, field)
        if read_records(os.path.join(part, "records")) != {n: hashlib.sha256(b).hexdigest() for n, b in items}:
            raise entrycheck.EntryRefused("RECORD-SHA", "the records read back are not the bytes written")
        if cause is None:                             # P10BC-R52 (c): the stored basis re-makes the traces the legs read
            prove_traces(os.path.join(part, "entry.npz"), manifest)
    except (entrycheck.EntryRefused, InputRefused, legread.LegRefused, traces.RefusedInput) as x:
        shutil.rmtree(part, ignore_errors=True)
        raise InputRefused(str(x))
    except Exception:                                 # anything else: nothing left behind, the caller names it
        shutil.rmtree(part, ignore_errors=True)
        raise
    os.rename(part, target)
    if K_check is not None:                           # B's K row: printed and counted, never a refusal
        (said or (lambda line: None))("K-CHECK %s %s" % (K_check["word"], name))
    if cstate is not None:                            # R12 as the reader will give it: printed and counted, never a refusal
        (said or (lambda line: None))("CELL %s %s" % (cstate[0], name))
    return ("STORED" if cause is None else "NOT-BUILT"), name, e["npz_sha256"] or "-"


def main(argv):
    ap = argparse.ArgumentParser(prog="python -m devcut.entry")
    for k in ("--problem", "--plan-row", "--legs", "--basis", "--target"):
        ap.add_argument(k, required=True)
    ap.add_argument("--test", action="store_true", help="read a version-1 problem; its entry goes to a test library")
    a = ap.parse_args(argv)
    try:
        word, name, sha = write_entry(a.problem, load(a.plan_row), load(a.legs), a.basis, a.target, test=a.test, said=print)
    except Exception as x:                            # P10BC-R54 (MINOR-2): every failure ends in one ENTRY line
        why = str(x) if isinstance(x, InputRefused) else "%s: %s" % (type(x).__name__, x)
        print("REFUSED-INPUT %s" % why[:600].replace("\n", " "))
        print("ENTRY REFUSED-INPUT %s -" % a.target.rstrip("/").split("/store/", 1)[-1])
        return 2
    print("ENTRY %s %s %s" % (word, name, sha))
    return 3 if word == "REFUSED-EXISTS" else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
