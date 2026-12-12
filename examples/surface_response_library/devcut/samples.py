# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SAMPLES OF A PLAN DIRECTORY (rulings P10BC-R153 (5), R155 (2), R157 A and F; DESIGN-20b (d)): ONE file D/samples.json,
written once BEFORE ANY MODEL, from the plan alone: its rows in rank order, its problems and the devices of its sets. Each
model's set and device (a pooled plan: the set of its representative's owner by D/POOL.json; one set: the one device whose
mesh_sha256 every problem names), and its junction-gap class and narrowest gap FROM ITS CUT (the cut and the window builder's
inputs at the depth ladder's first rung, no mesh: the mesh step's own functions). Then the three samples, each a function of
the plan alone (no model's result is read, so a model's prepare depends on the plan directory and its rank alone):
- COUNT (P10BC-R87 (b) as R153 (5), R157 F): the stratum (kind, class); the first model of each stratum by rank and every
  64th within it (its positions 0, 64, 128, ...), over the plan (both sets of a pooled plan: one build);
- GAP (P10BC-R80 (2)): of each set, its narrowest-gap class model and every eighth class model by rank;
- CHECK (P10BC-R104 (3), R106 (2); 32 models, the USER's): devcut.buildlist.check_sample over the plan's rows by rank, the
  strata (set, kind), the first model of each kind forced.
A SAMPLED MODEL THAT ENDS NOT-BUILT IS REPORTED, NOT REPLACED: the file is never drawn again (a second samples step refuses
an existing file); prepare records the NOT-BUILT model's cause, its sample word stays. A FORCED CHECK SAMPLE WHOSE EXTRA
LEGS CANNOT RUN (SIZE, the cell cap: P10BC-R183 (3)) PASSES, at this step, to the next model of its kind by rank whose legs
fit (CHECK_PASS_RULE; each forced model and each candidate built once here by the mesh step's functions, check_fit).
    python -m devcut.build_library samples --plan-dir D --device [LABEL=]DEV [--device ...] [--solver X]"""
import hashlib
import json
import os
import shutil
import tempfile

import numpy as np

from . import build, buildlist, cut, entry, gates, jgap, localdev, recipe, window

SAMPLES_FILE, SAMPLES_VERSION, POOL_FILE = "samples.json", 1, "POOL.json"
COUNT_RULE = ("P10BC-R153 (5), R157 F: the stratum (kind, class); the first model of each stratum by rank and every 64th "
              "model within it (its positions 0, 64, ...), over the plan; drawn from the plan alone")
GAP_RULE = "P10BC-R80 (2), R155 (2): of each set, its narrowest-gap class model and every eighth class model by rank"
CHECK_RULE = ("P10BC-R104 (3), R155 (2): devcut.buildlist.check_sample over the plan's rows by rank (strata (set, kind); the "
              "first model of each kind forced); a sampled model that ends NOT-BUILT is reported, not replaced")
CHECK_PASS_RULE = ("P10BC-R183 (3): a forced model whose extra legs cannot run (devcut.buildlist.check_legs_unfit on its own "
                   "build with the third level, made at the samples step: the third level over the cell cap, an order leg "
                   "or a count check no node count holds) passes to the next model of its kind by rank, not already "
                   "sampled, whose legs fit (a model whose cut or build is refused passed over); each read records why")


class Refused(Exception):
    """an input the samples step or its reader refuses, by name (the word before the first colon)."""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def plan_rows(D):
    """the plan directory's rows (build-list.tsv, keys.plan3d's) in rank order, each with its plan row file read."""
    p = os.path.join(D, "build-list.tsv")
    if not os.path.isfile(p):
        raise Refused("PLAN: %s holds no build-list.tsv" % D)
    with open(p) as f:
        lines = [x.rstrip("\n").split("\t") for x in f if x.strip()]
    rows = [dict(zip(lines[0], x)) for x in lines[1:]]
    for r in rows:
        r["rank"] = int(r["rank"])
        r["row"] = entry.load(os.path.join(D, r["plan_row"]))
    if len({r["rank"] for r in rows}) != len(rows):
        raise Refused("PLAN: %s: a rank twice" % p)
    return sorted(rows, key=lambda r: r["rank"])


def device_digest(path):
    """the chip's mesh sha256 a device file was read from (devcut.device: spec_json's mesh_sha256)."""
    with np.load(path, allow_pickle=False) as z:
        return json.loads(str(z["spec_json"]))["mesh_sha256"]


def bind_devices(D, rows, given):
    """(devices [{label, path, sha256, mesh_sha256}], each row's label) for GIVEN [(label or None, path)] (R157 A): a pooled
    plan (D/POOL.json) one device a set, each bound by the set's mesh_sha256 as POOL.json records it, each row's set that of
    its representative's owner (the row's 'owner'); a plan without POOL.json one device, the digest its problems name."""
    pool = entry.load(os.path.join(D, POOL_FILE)) if os.path.isfile(os.path.join(D, POOL_FILE)) else None
    want = {s["label"]: s["mesh_sha256"] for s in pool["sets"]} if pool else None
    if pool is None and len(given) != 1:
        raise Refused("DEVICE: a plan of one set takes one --device, %d given" % len(given))
    labels = [g[0] for g in given]
    if pool is not None and (None in labels or len(set(labels)) != len(labels) or set(labels) != set(want)):
        raise Refused("DEVICE: the pool's sets %s need one --device LABEL=DEV each (given %s)" % (sorted(want), labels))
    devs = []
    for label, path in given:
        d = dict(label=label, path=os.path.abspath(path), mesh_sha256=device_digest(path), sha256=sha256(path))
        if pool is not None and d["mesh_sha256"] != want[label]:
            raise Refused("DEVICE-DIGEST: %s was read from mesh %s, the set %s's is %s" % (path, d["mesh_sha256"][:16], label,
                                                                                       want[label][:16]))
        devs.append(d)
    out = []
    for r in rows:
        if pool is None:
            if entry.load(os.path.join(D, r["problem"]))["device"]["mesh_sha256"] != devs[0]["mesh_sha256"]:
                raise Refused("DEVICE-DIGEST: rank %d's problem names another mesh than %s" % (r["rank"], devs[0]["path"]))
            out.append(devs[0]["label"])
        elif not isinstance(r["row"].get("owner"), int) or not 0 <= r["row"]["owner"] < len(pool["owners"]):
            raise Refused("OWNER: rank %d's plan row names no pooled owner (keys.plan3d writes it: P10BC-R157 A)" % r["rank"])
        else:
            out.append(pool["owners"][r["row"]["owner"]][0])
    return devs, out


def cut_facts(dev, P, scratch, name):
    """{cut, class, gap_um} of one problem by the mesh step's own functions without a mesh: the cut (devcut.cut), then
    where the build would mesh (no profile, conductor or clip refusal) the window builder's inputs at the depth ladder's
    first rung (devcut.build.window_at): the class of their thick plane set (devcut.jgap, as devcut.mesh.base_and_retry) and
    its narrowest B8 gap (um, as the gap check's boxes; None without one). A refusal before the window: its word, class
    False. The scratch folder is removed."""
    mdir = os.path.join(scratch, name)
    try:
        cut.cut_problem(dev, P, mdir, name)
        refused = entry.load(os.path.join(mdir, "frame.json")).get("refused")
        if refused:   # the cut's FREE-PLANE (devcut.cut.free_plane_refusal): nothing else was cut
            return {"cut": refused.split(":")[0], "class": False, "gap_um": None}
        try:
            recipe.check_profile(P["profile_list"])
        except recipe.ProfileRefused:
            return {"cut": "PROFILE", "class": False, "gap_um": None}
        kinds, frame = (entry.load(os.path.join(mdir, f)) for f in ("kinds.json", "frame.json"))
        if kinds.get("refused") or (frame.get("clip") or {}).get("refused"):
            return {"cut": "CONDUCTORS" if kinds.get("refused") else "CLIP-BC", "class": False, "gap_um": None}
        d = os.path.join(mdir, "mesh", "w0000")
        os.makedirs(d)
        try:
            build.window_at(gates.DeviceIndex(os.path.join(mdir, "device.npz")), mdir, d, P["R"], recipe.DEPTH_LADDER_R[0])
        except (window.UnionError, window.DieError, window.CutGeometryError, window.PocketError,
                window.FreeMetalError) as e:
            return {"cut": str(e).split(":")[0], "class": False, "gap_um": None}
        pset = entry.load(os.path.join(d, "pset-thick.json"))
        gaps = [float(z["Gap"]) for z in pset.get("LocalSizes", [])]
        return {"cut": "OK", "class": bool(jgap.junction_gap_class(pset, P["R"])["class"]), "gap_um": min(gaps) if gaps else None}
    finally:
        shutil.rmtree(mdir, ignore_errors=True)


def check_fit(dev, P, scratch, name, count, table):
    """P10BC-R183 (3), MINORS-OWED 160: ({leg: CAP | SIZE} of the extra legs a check sample of this problem could not run,
    None) by its own builds at the samples step, as prepare makes them (the mesh step's functions, no mesh kept): the first
    build (devcut.cut, devcut.build.build_model at the corner levels), whose level r decides the order legs and the count
    check, then only where they fit the second build with the third level as the check level; devcut.buildlist.
    check_legs_unfit on the node TABLE (COUNT: a model of the count sample); ({}, BUILD:<cause> <detail>) where a build is
    NOT-BUILT (devcut.prepare.not_built's reading: no leg of it runs). A build that ends in prepare's FAULT class (the
    environment, a worker, a join: devcut.prepare.Fault) refuses the step by name, FAULT (nothing written: never a silent
    'held'). The scratch folders are removed."""
    from .prepare import Fault, not_built          # prepare's own reading of an unbuilt build (one rule)
    unfit, why = {}, None
    for k, levels in enumerate((tuple(recipe.CORNER_LEVELS), tuple(recipe.CORNER_LEVELS) + (buildlist.THIRD_LEVEL,))):
        mdir = os.path.join(scratch, "%s-%d" % (name, k))
        try:
            cut.cut_problem(dev, P, mdir, name)
            b = build.build_model(mdir, P["R"], P["page_kind"], P["profile_list"], levels,
                                  check_level=buildlist.THIRD_LEVEL if k else None)
            try:
                unfit, why = ({}, "BUILD:%s %s" % not_built(mdir)) if not b["built"] else (
                    buildlist.check_legs_unfit(b, table, count), None)
            except Fault as x:
                raise Refused("FAULT: %s's build %s at the samples step: %s" % (name, ",".join(levels), x))
        finally:
            shutil.rmtree(mdir, ignore_errors=True)
        if unfit or why:
            break
    return unfit, why


def draw(models):
    """the three samples on MODELS (rank order; each with kind, label, class, gap_um): count, gap, check, check_forced."""
    seen = {}
    for m in models:                                    # COUNT: positions 0, 64, ... of each (kind, class) stratum
        k = seen[(m["kind"], m["class"])] = seen.get((m["kind"], m["class"]), -1) + 1
        m["count"] = k % buildlist.COUNT_SAMPLE_EVERY == 0
        m["gap"] = None                                  # GAP: a class model's word; None for a model out of the class
    for label in sorted({m["label"] for m in models}, key=str):
        cls = [m for m in models if m["label"] == label and m["class"]]
        pick = buildlist.gap_check_sample([float("inf") if m["gap_um"] is None else m["gap_um"] for m in cls])
        for k, m in enumerate(cls):
            m["gap"] = k in pick
    picked, forced = buildlist.check_sample([(m["label"], m["kind"]) for m in models])   # CHECK: the plan's rows by rank
    for k, m in enumerate(models):
        m.update(check=k in picked, check_forced=k in forced)
    return models


def pass_forced(models, fit):
    """P10BC-R183 (3), MINORS-OWED 160 (CHECK_PASS_RULE): each forced check sample of MODELS (draw's, rank order) whose extra
    legs cannot run (FIT(m) = check_fit's pair) passes to the next model of its kind by rank, not already sampled, whose
    legs fit; a model whose cut or build is refused is passed over; each model FIT read records check_pass {word HELD,
    PASSED, PASSED-OVER, REPLACES or NO-REPLACEMENT, for / to (ranks), unfit, build}. A forced model whose own build is
    refused is HELD (a sampled model that ends NOT-BUILT is reported, not replaced); no model fitting: NO-REPLACEMENT."""
    for f in [m for m in models if m["check_forced"]]:
        unfit, why = fit(f)
        f["check_pass"] = {"word": "PASSED" if unfit else "HELD", "for": None, "to": None, "unfit": unfit, "build": why}
        for m in [m for m in models if unfit and m["kind"] == f["kind"] and m["rank"] > f["rank"] and not m["check"]]:
            u, w = fit(m) if m["cut"] == "OK" else ({}, "CUT:%s" % m["cut"])
            m["check_pass"] = {"word": "PASSED-OVER" if u or w else "REPLACES", "for": f["rank"], "to": None, "unfit": u,
                               "build": w}
            if not (u or w):
                m.update(check=True, check_forced=True)
                f.update(check=False, check_forced=False)
                f["check_pass"]["to"] = m["rank"]
                break
        else:
            f["check_pass"]["word"] = "NO-REPLACEMENT" if unfit else f["check_pass"]["word"]
    return models


def make(D, given, solver=None, scratch=None, recipe_version=None):
    """D/samples.json (written once: an existing one REFUSED SAMPLES-EXISTS); returns its content. RECIPE_VERSION: the
    recipe the plan builds, written as its "recipe" (devcut.recipe.recipe_of_plan; None: no field, today's recipe)."""
    out = os.path.join(D, SAMPLES_FILE)
    if os.path.exists(out):
        raise Refused("SAMPLES-EXISTS: %s exists: the samples of a plan are drawn once (a NOT-BUILT model is not replaced)" % out)
    named = None if recipe_version is None else recipe.recipe_of_plan({"recipe": recipe_version})   # refused before a cut
    solver = solver or recipe.LINEAR_SOLVER_3D
    rows = plan_rows(D)
    devs, labels = bind_devices(D, rows, given)
    from .build_library import read_problem          # the mesh step's reading of a problem (one rule)
    tmp, models, by = tempfile.mkdtemp(prefix="samples-", dir=scratch), [], {}
    try:
        for r, label in zip(rows, labels):
            if label not in by:
                by[label] = localdev.Device(next(d["path"] for d in devs if d["label"] == label))
            P = read_problem(os.path.join(D, r["problem"]))
            models.append(dict(rank=r["rank"], name=r["name"], kind=P["page_kind"], label=label,
                               **cut_facts(by[label], P, tmp, r["name"])))
        table, path = buildlist.NODE_TABLES[solver], {r["rank"]: os.path.join(D, r["problem"]) for r in rows}
        pass_forced(draw(models), lambda m: check_fit(by[m["label"]], read_problem(path[m["rank"]]), tmp, m["name"],
                                                      m["count"], table))   # R183 (3): the forced samples' own builds
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    pool = os.path.join(D, POOL_FILE)
    doc = {"samples_version": SAMPLES_VERSION, "solver": solver, "devices": devs, "plan": {
        "build_list_sha256": sha256(os.path.join(D, "build-list.tsv")), "models": len(rows),
        "pool_sha256": sha256(pool) if os.path.isfile(pool) else None},
        "rule": {"count": COUNT_RULE, "count_every": buildlist.COUNT_SAMPLE_EVERY, "count_row": buildlist.COUNT_CHECK_ROW,
                 "gap": GAP_RULE, "gap_every": buildlist.GAP_SAMPLE_EVERY, "check": CHECK_RULE, "check_pass": CHECK_PASS_RULE,
                 "check_size": buildlist.CHECK_SAMPLE_SIZE, "check_seed": buildlist.CHECK_SAMPLE_SEED},
        "models": models}
    if named is not None:
        doc["recipe"] = named
    with open(out + ".partial", "w") as f:
        json.dump(doc, f, indent=1, sort_keys=True)
    os.replace(out + ".partial", out)
    return doc


def load(D, solver=None):
    """D/samples.json, refused unless it is this plan's (SAMPLES-PLAN: build-list.tsv or POOL.json moved since) and made for
    SOLVER (SOLVER: BN's rule, a count check of another solver's node table)."""
    p = os.path.join(D, SAMPLES_FILE)
    if not os.path.isfile(p):
        raise Refused("SAMPLES: %s is absent: the samples step runs once a plan directory, before any prepare" % p)
    s = entry.load(p)
    pool = os.path.join(D, POOL_FILE)
    if s.get("samples_version") != SAMPLES_VERSION or s["plan"] != {
            "build_list_sha256": sha256(os.path.join(D, "build-list.tsv")), "models": s["plan"]["models"],
            "pool_sha256": sha256(pool) if os.path.isfile(pool) else None}:
        raise Refused("SAMPLES-PLAN: %s was drawn from another plan than %s's" % (p, D))
    if s["solver"] != (solver or recipe.LINEAR_SOLVER_3D):
        raise Refused("SOLVER: %s was drawn for %s, this prepare builds %s (--solver)" % (p, s["solver"],
                                                                                   solver or recipe.LINEAR_SOLVER_3D))
    return dict(s, path=p, sha256=sha256(p))


def model_of(s, rank):
    """the samples' row of plan rank RANK (RANK: none or several)."""
    me = [m for m in s["models"] if m["rank"] == rank]
    if len(me) != 1:
        raise Refused("RANK: the plan's samples hold rank %r %d times (one expected)" % (rank, len(me)))
    return me[0]


def device_of(s, m):
    """the device file of model M's set, refused (DEVICE-DIGEST) unless its bytes are the ones the samples were cut on."""
    d = next(d for d in s["devices"] if d["label"] == m["label"])
    if not os.path.isfile(d["path"]) or sha256(d["path"]) != d["sha256"]:
        raise Refused("DEVICE-DIGEST: %s is not the device the samples were cut on" % d["path"])
    return d["path"]


def _extract(path, s, doc):
    """one model's extract in the form its step's reader reads (the plan's samples named with their sha256)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(dict(doc, plan_samples={"path": s["path"], "sha256": s["sha256"]}), f, indent=1, sort_keys=True)
    return path


def count_extract(path, s, m, mdir, unknowns, table):
    """the count sample's row of the model at MDIR (configure --count-sample's form): sampled, cause None, SIZE where its
    leg at twice the count does not fit one node (P10BC-R87 (c)), else NOT SAMPLED."""
    cause = entry.NOT_SAMPLED if not m["count"] else None if buildlist.count_check_fits(unknowns, table) else \
        entry.COUNT_CHECK_SIZE
    row = {"model": os.path.abspath(mdir), "order": m["rank"], "kind": m["kind"], "unknowns": unknowns, "sampled": m["count"],
           "cause": cause}
    return _extract(path, s, {"rule": s["rule"]["count"], "every": s["rule"]["count_every"], "row": s["rule"]["count_row"],
                              "models": [row], "solver": s["solver"]})


def gap_extract(path, s, m, mdir):
    """the gap sample's row of a class model at MDIR (plan --gap-sample's form)."""
    return _extract(path, s, {"rule": s["rule"]["gap"], "every": s["rule"]["gap_every"], "models": [
        {"model": os.path.abspath(mdir), "order": m["rank"], "gap_um": m["gap_um"], "sampled": bool(m["gap"])}]})


def check_extract(path, s, m, first, meshes):
    """the check sample's row of the model whose first build is FIRST (mesh --check-sample and plan --check-sample's form):
    MESHES its first build's thick meshes [sha256, bytes]."""
    return _extract(path, s, {"rule": s["rule"]["check"], "size": s["rule"]["check_size"], "seed": s["rule"]["check_seed"],
                              "models": [{"model": os.path.abspath(first), "chip": m["label"], "order": m["rank"],
                                          "kind": m["kind"], "built": True, "sampled": m["check"], "forced": m["check_forced"],
                                          "meshes": meshes, "cause": None if m["check"] else entry.NOT_SAMPLED}]})


def main(argv):
    """the samples step's command line (python -m devcut.build_library samples ...); one line, exit 0 or 2."""
    import argparse
    ap = argparse.ArgumentParser(prog="python -m devcut.build_library samples", description=__doc__.split("\n")[0])
    ap.add_argument("--plan-dir", required=True, type=os.path.abspath)
    ap.add_argument("--device", action="append", required=True, help="[LABEL=]DEVICE.npz (build_library device's)")
    ap.add_argument("--solver", choices=recipe.LINEAR_SOLVERS_3D, default=None)
    ap.add_argument("--scratch", default=None, help="the cuts' scratch (default the system's temporary directory)")
    ap.add_argument("--recipe", choices=(recipe.RECIPE_VERSION, recipe.RECIPE_VERSION_FAR), default=None,
                    help="the recipe the plan builds (default: none written, today's %s)" % recipe.RECIPE_VERSION)
    a = ap.parse_args(argv)
    given = [tuple(x.split("=", 1)) if "=" in x else (None, x) for x in a.device]
    try:
        s = make(a.plan_dir, given, a.solver, a.scratch, a.recipe)
    except (Refused, entry.InputRefused, OSError, KeyError, ValueError) as x:
        print("SAMPLES REFUSED %s %s" % (a.plan_dir, str(x)[:600].replace("\n", " ")))
        return 2
    ms = s["models"]
    print("SAMPLES OK %s models=%d class=%d count=%d gap=%d check=%d forced=%d solver=%s" % (
        a.plan_dir, len(ms), sum(m["class"] for m in ms), sum(m["count"] for m in ms), sum(bool(m["gap"]) for m in ms),
        sum(m["check"] for m in ms), sum(m["check_forced"] for m in ms), s["solver"]))
    return 0
