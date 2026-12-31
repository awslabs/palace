# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE MESHES OF ONE CUT MODEL, BY THE RECIPE, WITH NO HAND STEP (design note P10b+c 4.1-4.7; ported from the builders'
mesh_model.py): the base attempt and the one retry by rule (devcut.mesh), then the corner levels ASKED (each the passing
recipe with r divided, the same cut, rule F3 in every mesh, the same gates; a level that fails ends the model), the cause
of a model that does not build as a NUMBER (S1.57's reason word, the kind, the cause chain per attempt, the sizes), and
THE BUILD RECORD (MODEL_DIR/build.json): every attempt's gates with G7's h_max / R, the recipe's constants, the stamps of
4.7 with the rule version the builders ran with (stamps.rule_version = devcut.entry.RULE_VERSION, MINORS-OWED 156: the run
harness compares it with the store's index), P10c's junction-gap class with its K-160 flag and the departures (D-jgap-1); the
meshes kept as sha256 + bytes (DISK rule 3) and removed unless asked to keep them.
    build_model(MODEL_DIR, R, kind, levels)   (MODEL_DIR/device.npz, row.json; meshes in MODEL_DIR/mesh/w0000)"""
import glob
import json
import os
import shutil
import time
import traceback

import shapely.errors

from . import capwidth, clip, gates, jgap, mesh, recipe, records, vzone, window
from .cut import PAD_UM
from .entry import RULE_VERSION

LEVEL_TIMEOUT_S = 1100.0  # a level's mesh job longer than this is stopped: class TIMEOUT


def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False, capped_cell_width=False,
          row_law="today", vertex_ladder_um=None, gap_field=None, far_form=None):
    """one corner level of a passing cut (the builders' corner_levels step): the thick mesh at NUMBERS (rule B11 as in the
    passing attempt: GAP_STATIONS; VERTEX-ZONE's zoned thick sets: VERTEX_ZONES; CAPPED-CELL-WIDTH's keyword:
    CAPPED_CELL_WIDTH; NL-R7's ROW_LAW with the vertex ladder held at the passing attempt's r: VERTEX_LADDER_UM), the join
    of a two-plane cut, the gates;
    the worker's thin mesh beside it (the passing thin mesh again) is removed (not a level)."""
    t0 = time.time()
    kw = dict(({"vertex_zones": True} if vertex_zones else {}),
              **({"capped_cell_width": True} if capped_cell_width else {}))  # none when off: today's call
    if row_law != "today":
        kw.update(row_law=row_law, vertex_ladder_um=vertex_ladder_um)
    if gap_field is not None:  # P10BC-R48 / NL-R9: the junction-gap class's gap field at the level
        kw.update(gap_field=gap_field)
    kw.update(z_interval_max_um=recipe.WALL_DZ_MAX_R * R)   # P10BC-R85 (2): the wall bound in every thick mesh
    if w.region_size_max_um is not None:  # P10BC-R100: the cap ladder's rung of this build (um)
        kw.update(region_size_max_um=w.region_size_max_um)
    if w.wall_end_extent_um is not None:  # BF-R11, R14: the retry's wall-end bound (um)
        kw.update(wall_end_extent_um=w.wall_end_extent_um)
    if w.far is not None:   # the far recipe: its form and the cure's ends in every job (Worker.job's 17th, 18th tokens)
        kw.update(mesh.far_job_keywords(w))
        if far_form is not None:   # the far check's mesh: today's far mesh with the cure in a build of another form
            kw["far_form"] = far_form
    s, m, rep = mesh.mesher_record(w, lambda: w.job(d, tag, numbers, LEVEL_TIMEOUT_S, gap_stations=gap_stations, **kw),
                                   d, tag)
    rec = {"tag": tag, "from_tag": from_tag, "recipe": list(numbers), "gap_stations": bool(gap_stations),
           "mesh_status": s, "mesh_wall_s": round(time.time() - t0, 2), "row_law": row_law,
           "vertex_ladder_um": vertex_ladder_um, "z_interval_max_um": kw["z_interval_max_um"]}   # NL-R7: the law, the ladder
    if "region_size_max_um" in kw:
        rec["region_size_max_um"] = kw["region_size_max_um"]
    if "wall_end_extent_um" in kw:
        rec["wall_end_extent_um"] = kw["wall_end_extent_um"]
    if "far_form" in kw:   # the far recipe (the recheck re-makes the level with them: records.job_keywords)
        rec.update(far_form=kw["far_form"], cure_ends=kw["cure_ends"])
    if gap_field is not None:
        rec["gap_field"] = gap_field
    if vertex_zones:
        rec["vertex_zones"] = True
    if capped_cell_width:
        rec["capped_cell_width"] = True
    if rep is not None:   # P10BC-R165 (2): the mesher's failure on the geometry and its one repeat
        rec["mesh_repeat"] = rep
    if s == "DONE":       # the mesher's own record (a DONE without it is WORKER-DIED: mesh.mesher_record)
        rec["mesh"] = m
        if rec["mesh"]["thick"].get("per_plane") and rec["mesh"]["thick"]["ok"]:
            rec["join"] = mesh.join(d, tag, w.gmsh, kw["z_interval_max_um"], front=w.join_front, seed=w.join_seed,
                                    next_seeds=w.join_next_seeds)   # R185 (1); the seed way
        ok = rec["mesh"]["thick"]["ok"] and rec["mesh"]["thin"]["ok"]   # BF-R12: both legs by the mesher's own record
        join_ok = not rec.get("join") or rec["join"]["ok"]
        ok = ok and join_ok
        lost = mesh.lost_legs(d, tag, rec["mesh"]) if ok else []   # P10BC-R169b: a mesh lost is never gated
        if ok and not lost:
            try:
                g = gates.main(d, tag, dev, R)
                rec.update(gates={"pass": g["pass"], "failed": g["failed"]}, thick_tets=g["G8"].get("thick_tets"))
            except Exception as e:  # noqa: BLE001  (recorded, never repaired)
                rec["gates"] = {"pass": False, "failed": ["GATE-ERROR"], "error": repr(e)[-400:]}
            if rec["gates"]["pass"] and "clip_json" in dev:   # P10BC-R43: the clip face re-tagged after a passing gate
                try:
                    rec["clip"] = clip.apply(dev, d, tag)
                except clip.ClipNoFace as e:  # CLIP-NO-FACE: recorded, never repaired (another exception: a fault, R165 (2))
                    rec["gates"] = {"pass": False, "failed": ["CLIP-NO-FACE"], "error": str(e)[-400:]}
            rec["thick_sha16"] = mesh.sha16(os.path.join(d, "thick-%s.msh2" % tag))
            if gap_field is not None:  # JG-R15 / H2: N2 of every B8 gap at the level, beside G4
                rec["gap_counts"] = jgap.gap_counts(d, tag)
        elif lost:
            rec["gates"] = {"pass": False, "failed": ["MESH-LOST"], "lost": lost}
        else:
            rec["gates"] = {"pass": False, "failed": ["NO-MESH" if join_ok else rec["join"].get("word", "JOIN")]}
        th = os.path.join(d, "thin-%s.msh2" % tag)
        if os.path.exists(th):
            os.remove(th)
    else:
        rec["gates"] = {"pass": False, "failed": [s]}
    w.gated(tag, rec["gates"])   # the seed way's rule: a failed level or leg takes the build's seeds away
    return rec


def passing_level(w, dev, d, tag, numbers, a0, tag0, R, gap_field=None, retry=True, far_form=None):
    """a corner level (or the gap check leg) of the passing attempt A0 at NUMBERS with A0's keywords (B11's gap stations,
    the vertex zones, the capped cell width, NL-R7's row law with its ladder held) and GAP_FIELD (NL-R12, R13), then the
    level's one retry by rule: VERTEX-ZONE on G7 alone, CAPPED-CELL-WIDTH on G1 alone, P10c's gapgrade on G4 alone; RETRY
    False (the far form's first try, build_model's net): the level alone, no retry."""
    vz = bool(a0.get("vertex_zones"))
    cw = {"capped_cell_width": True} if a0.get("capped_cell_width") else {}
    law = {} if a0.get("row_law", "today") == "today" else {"row_law": a0["row_law"], "vertex_ladder_um": a0["vertex_ladder_um"]}
    if gap_field is not None:
        law["gap_field"] = gap_field
    if far_form is not None:   # FAR_FORM: the far check's form in every mesh of the level (build.far_check_leg)
        law["far_form"] = far_form
    args = (w, dev, d, tag, numbers, tag0, R, a0.get("gap_stations", False))
    L = level(*args, vertex_zones=vz, **cw, **law)  # none when off: today's call
    if not retry:
        return L
    if not vz and L["gates"]["failed"] == ["G7"] and vzone.retry_zones(d, tag, R):
        L = dict(level(*args, vertex_zones=True, **cw, **law), first=L)
    elif not cw and L["gates"]["failed"] == ["G1"] and capwidth.retry_fires(d, tag):
        L = dict(level(*args, vertex_zones=vz, capped_cell_width=True, **law), first=L)
    elif not args[-1] and L["gates"]["failed"] == ["G4"] and mesh.gapgrade_fires(d, tag, R):
        L = dict(level(*args[:-1], True, vertex_zones=vz, **cw, **law), first=L)
    return L


def gap_check_leg(w, dev, d, a0, tag0, R, retry=True):
    """NL-R13 THE GAP CHECK LEG of a model of the junction-gap class: the passing attempt's numbers at the base level with
    the B8 sizes halved (recipe.GAP_CHECK_DIVISOR: gap / 8), as a level (passing_level); a halved size below r is refused
    GAP-BAND before any mesh. Its record carries the boxes at the check (size and size / r)."""
    with open(os.path.join(d, "pset-thick.json")) as f:
        local = json.load(f).get("LocalSizes", [])
    r, tag = float(a0["recipe"][0]), recipe.GAP_CHECK_TAG
    boxes, band = (f(local, r, recipe.GAP_CHECK_DIVISOR) for f in (recipe.gap_boxes, recipe.gap_band))
    if band:
        L = {"tag": tag, "from_tag": tag0, "recipe": list(a0["recipe"]), "gap_band": band, "boxes": boxes,
             "gates": {"pass": False, "failed": ["GAP-BAND"]}}
        w.gated(tag, L["gates"])   # the seed way's rule, as a level's
        return L
    return dict(passing_level(w, dev, d, tag, tuple(a0["recipe"]), a0, tag0, R, recipe.GAP_CHECK_DIVISOR, retry), boxes=boxes)


def far_check_leg(w, dev, d, a0, tag0, R, retry=True):
    """THE FAR CHECK'S MESH (the far recipe, a model of the plan's check sample built in its far form): the passing attempt
    A0's numbers and keywords (its gap field where the cut is of the class) by today's far mesh with the cure, as a level
    (passing_level); its gates are recorded and are no cause of the model (cause and depth_refusal do not read it)."""
    return passing_level(w, dev, d, recipe.FAR_CHECK_TAG, tuple(a0["recipe"]), a0, tag0, R, a0.get("gap_field"), retry,
                         recipe.FAR_TODAY)


def band_cure(path):
    """the cure record (band.cure) of the thick mesh manifest PATH (the mesher's); None where the file or the record is absent."""
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return (json.load(f).get("band") or {}).get("cure")


def cure_record(d, ends_file, steps):
    """THE CURE'S COUNT of a build in the far recipe (build.json far.cure): over each meshed step of STEPS, the cure record
    (band.cure) of its thick meshes (the own plane's: the one mesh of a step given the ends): the ends given, matched and
    unmatched summed over the meshes, the unmatched ends with their mesh and distance, the shortest interval of a cut
    curve; a meshed step with no cure record while the ends file holds ends is named in without_record; the ends of the
    fold form (their station would fold the band at a joint: far_law.jl) once each in at_vertex (absent: none), as the
    first mesh that lists it gives it: the per-mesh unmatched_ends (each with its mesh and fold_bound_um) are the record
    of one answer an end at every level; at_vertex does not compare them."""
    with open(ends_file) as f:
        n = len(json.load(f)["ends"])
    out = {"ends_per_mesh": n, "meshes": [], "ends": 0, "matched": 0, "unmatched": 0, "unmatched_ends": [],
           "shortest_interval_um": None, "without_record": []}
    for tag in [s["tag"] for s in steps if s.get("mesh_status") == "DONE"]:
        files = sorted(glob.glob(os.path.join(d, "thick-%s-plane-*.json" % tag))) or [os.path.join(d, "thick-%s.json" % tag)]
        cures = [(os.path.basename(p), c) for p, c in ((p, band_cure(p)) for p in files) if c is not None]
        if n and not cures:
            out["without_record"].append(tag)
        for name, c in cures:
            out["meshes"].append(name)
            for k in ("ends", "matched", "unmatched"):
                out[k] += c[k]
            out["unmatched_ends"] += [dict(u, mesh=name) for u in c["unmatched_ends"]]
            s = [x for x in (out["shortest_interval_um"], c.get("shortest_interval_um")) if x is not None]
            out["shortest_interval_um"] = min(s) if s else None
    once = {}   # the fold form's ends ('vertex'), each once: one answer an end at every level of the build, by its attempt's r
    for u in out["unmatched_ends"]:
        if "vertex" in u:
            once.setdefault((u["x"], u["y"]), {k: u[k] for k in ("x", "y", "vertex", "distance_um", "fold_bound_um")})
    if once:
        out["at_vertex"] = list(once.values())
    return out


def level_state(L, jg, check_level):
    """a corner level's record L as the build keeps it: NL-R15, THE CELL CAP: the third level (recipe.JGAP_CAP_LEVEL) of a
    model of the junction-gap class (JG) or of a check sample failing G8 alone is not built, cap {reason CAP}; P10BC-R104
    (3): the check sample's third level (CHECK_LEVEL) carries check_level and, failing any other gate, not_built {reason its
    gates}: neither is a cause of the model (cause) nor read by the depth ladder (depth_refusal)."""
    tag, failed = L["tag"], L["gates"]["failed"]
    if (jg or tag == check_level) and tag == recipe.JGAP_CAP_LEVEL and failed == ["G8"]:
        L["cap"] = {"reason": "CAP", "thick_tets": L.get("thick_tets"), "built": None}
    if tag == check_level:
        L["check_level"] = True
        if not L["gates"]["pass"] and not L.get("cap"):
            L["not_built"] = {"reason": "+".join(failed), "built": None}
    return L


def cause(rec):
    """the first stage that stopped the model and its failed gates (a NUMBER's cause)."""
    b = rec.get("base") or {}
    if rec.get("error"):
        return "BUILD-ERROR"
    if b.get("final") != "PASS":
        att = b.get("attempts") or [{}]
        return "r:" + "+".join(att[-1].get("gates", {}).get("failed", [b.get("class", "?")])) + (
            "(after %s)" % att[-1]["tag"] if len(att) > 1 else "")
    for L in rec.get("levels", []):
        if not L["gates"]["pass"] and not L.get("cap") and not L.get("check_level"):   # NL-R15 (CAP), P10BC-R104 (3)
            return "%s:%s" % (L["tag"], "+".join(L["gates"]["failed"]))
    g = rec.get("gap_check")
    if g is not None and not g["gates"]["pass"]:          # NL-R13: the gap check leg is a mesh of the build
        return "%s:%s" % (g["tag"], "+".join(g["gates"]["failed"]))
    return None


NOT_BUILT = {"BUILD-ERROR", "NO-MESH", "JOIN", "TIMEOUT", "WORKER-DIED", "GATE-ERROR", "JOIN-FAULT", "MESHER-FAULT",
             "MESH-UNREPEATED", "MESH-LOST"}   # no mesh gated (the faults among them: devcut.prepare.FAULTS)


def readings(d, tag, gated=False):
    """an attempt's or level's sizes and G7's h_max / R per leg (P10BC-R3), from its gate record; GATED (it failed
    WALL-EXTENT: the cap ladder's walk reads its extents, in_plane_refusal): the record absent is a lost file, an OSError
    (a fault, P10BC-R169b), never a refusal without its readings."""
    p = os.path.join(d, "gates-%s.json" % tag)
    if not os.path.exists(p) and not gated:
        return {"tag": tag}
    with open(p) as f:
        g = json.load(f)
    g8, g7 = g.get("G8") or {}, g.get("G7") or {}
    return {"tag": tag, "thick_tets": g8.get("thick_tets"), "thin_tets": g8.get("thin_tets"),
            "thick_counts": g8.get("thick_counts"),   # S-R6 (2): the node table's input (devcut.buildlist)
            "g7_h_max_over_R": {k: v.get("h_max_over_R") for k, v in g7.items() if isinstance(v, dict)},
            "wall": {k: (g.get("WALL-EXTENT") or {}).get(k)   # P10BC-R91, R100: the three extents, the failed readings
                     for k in ("longest_z_R", "axis_xy_R", "longest_any_R", "failed_extents")}}


def number(rec, kind):
    """A MODEL THAT DOES NOT BUILD IS A NUMBER (4.4, S1.57): its reason word (CONDUCTORS when G5 failed, NOT-BUILT with
    the end word when no mesh was gated, else MESH-GATE with the failed gates), the kind, the cause chain per attempt
    and level (e.g. 'r:G7 -> half:G8'; r = the base), the sizes; None for a model that builds."""
    c = cause(rec)
    if c is None:
        return None
    steps = [(a["tag"], a["gates"]["failed"]) for a in (rec.get("base") or {}).get("attempts", [])]
    for L in [x for x in rec.get("levels", []) if not x.get("cap") and not x.get("check_level")] + [
            g for g in [rec.get("gap_check")] if g]:
        steps.append((L["tag"], L["gates"]["failed"]))
        if L["gates"]["failed"]:
            break
    failed = ["BUILD-ERROR"] if rec.get("error") else (steps[-1][1] if steps else ["BUILD-ERROR"])
    reason = "NOT-BUILT" if set(failed) & NOT_BUILT else ("CONDUCTORS" if "G5" in failed else "MESH-GATE")
    chain = " -> ".join("%s:%s" % ("r" if t == "base" else t, "+".join(f) or "PASS") for t, f in steps)
    return {"reason": reason, "word": "+".join(failed), "kind": kind, "cause": c, "cause_chain": chain or c,
            "sizes": rec.get("sizes", [])}


def junction_gap_record(base, built):
    """P10c in the build record: the class (its inputs stay in the base record), whether the gapgrade trigger held; and the
    departures: 'D-jgap-1' (5.7) for every model of the class that builds (its K is the one count: P10BC-R85 (3))."""
    jg = (base or {}).get("junction_gap")
    if jg is None:
        return None, []
    rec = {"class": jg["class"], "by_sentence": jg["by_sentence"],   # no port clause (P10BC-R41)
           "gapgrade_trigger": base.get("junction_gap_trigger", False)}
    return rec, [recipe.JGAP_DEPARTURE] if built and jg["class"] else []


def window_at(dev, mdir, d, R, zkeep_r, first_row=None):
    """the window builder's inputs in D at the depth ladder's rung ZKEEP_R (P10BC-R85 (1)): made where absent; inputs made at
    another rung (facts.json's z_keep_R) are removed first with every mesh of D (the worker's log stays); inputs that carry
    no rung (planted before the ladder) are kept as they are. FIRST_ROW (BF-R19 (1)): the wall-row retry's walls."""
    fp = os.path.join(d, "facts.json")
    if os.path.exists(fp):
        with open(fp) as f:
            if json.load(f).get("z_keep_R", zkeep_r) == zkeep_r:
                return
        clear_window(d)
    try:
        window.main(dev, os.path.join(mdir, "row.json"), 0, d, PAD_UM, R, zkeep_r,
                    **({"first_row": first_row} if first_row is not None else {}))   # none when off: today's call
    except shapely.errors.ShapelyError as e:   # P10BC-R118 (4): the window or corner cut's geometry raised: named
        raise window.CutGeometryError(e) from e


def clear_window(d):
    """every input and mesh of the window D removed (the worker's log stays): a new depth rung or cap rung starts clean."""
    for n in sorted(set(os.listdir(d)) - {"worker.log"}):
        p = os.path.join(d, n)
        if os.path.isdir(p):
            shutil.rmtree(p)
        else:
            os.remove(p)


def first_pass_joins(d):
    """P10BC-R185 (1): the joins the first way made in D before a level's crash decided the model's one way (information,
    read before D is cleared): {tag: {join_method, cavity_tets_new, min_sicn_cavity, gates_failed}} from each join-TAG.json
    and gates-TAG.json (the crashed level has no join record: its children's are removed before each child)."""
    out = {}
    for n in sorted(f for f in os.listdir(d) if f.startswith("join-") and f.endswith(".json")):
        tag = n[len("join-"):-len(".json")]
        with open(os.path.join(d, n)) as f:
            j = json.load(f).get("record") or {}
        g = os.path.join(d, "gates-%s.json" % tag)
        out[tag] = {k: j.get(k) for k in ("join_method", "cavity_tets_new", "min_sicn_cavity")}
        if os.path.exists(g):
            with open(g) as f:
                out[tag]["gates_failed"] = json.load(f).get("failed")
    return out


def seed_way_open(front_decided):
    """THE SEED WAY'S RULE: a build is never given another seed after any check or gate of it has failed; a seed re-makes
    only a build whose every failure was a crash of the cavity mesher. True where FRONT_DECIDED (front_decided_by) is a
    front decided by the first way's two marked crashes (not by an invalid cavity or by Delaunay's refusal of its boundary
    recovery) with no attempt, level or leg of the first pass failed before them (first_pass_failed: mesh.Worker.first_failure)."""
    return not {"first_way_invalid", "first_way_delaunay_refusal", "first_pass_failed"} & set(front_decided)


def depth_refusal(rec):
    """P10BC-R85 (1): the first mesh of a build record (an attempt, a level or its first try, the gap check leg) whose thick
    leg the graded sweep refused at the box's depth (recipe.SWEEP_DEPTH_REFUSAL in its error): {tag, error}; else None. The
    check sample's third level is not read (P10BC-R104 (3): it never moves its model's depth)."""
    tried = (rec.get("base") or {}).get("attempts", []) + [x for L in [y for y in rec.get("levels", []) if not y.get("check_level")] + [
        g for g in [rec.get("gap_check")] if g] for x in (L.get("first"), L) if x]
    for a in tried:
        err = ((a.get("mesh") or {}).get("thick") or {}).get("error") or ""
        if recipe.SWEEP_DEPTH_REFUSAL in err:
            return {"tag": a["tag"], "error": err[-400:]}
    return None


def build_at_depth(*args, **kwargs):
    """_build_at_depth(STARTED, *ARGS, **KWARGS)'s build record; every mesh worker that build started is stopped when an
    exception of any kind ends it (an error, a stop: a SystemExit), before its caller removes the model's folder (each
    of its returns stops its worker itself): no mesher outlives its build (a front or seed build again is a build of its
    own, its worker stopped alike). A stop that lands while they are stopped (its handler holds any later one) leaves
    none: each is stopped again (stop() of a stopped worker does nothing), then the stop is raised."""
    started = []
    try:
        return _build_at_depth(started, *args, **kwargs)
    except BaseException:
        try:
            for w in started:
                w.stop()
        finally:
            for w in started:
                w.stop()
        raise


def _build_at_depth(started, mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, cap_um=None, check_level=None,
                    front_decided=None, wall_end_um=None, wall_row_um=None, far=None, first_try=False, seed_decided=None):
    """the meshes of one cut model (MODEL_DIR/device.npz and row.json from devcut.cut) by the recipe at the depth ladder's rung
    ZKEEP_R (REFUSED: the rungs the graded sweep refused before it; devcut.build.build_model walks the ladder): the window
    builder's inputs at that rung, the base and the one retry, the levels asked and, for a cut of the junction-gap class, its gap
    check leg (NL-R13; its fixed gap in every mesh, NL-R12); CAP_UM (P10BC-R100): the cap ladder's rung, every thick mesh's
    region plan size max (None: no cap); WALL_END_UM (BF-R11, R14): the cap retry's wall-end bound, every thick mesh's
    wall_end_extent_um (None: none, today's job lines); WALL_ROW_UM (BF-R19 (1)): the wall-row retry's first row, B2r's walls
    placed with window.main's first_row (None: today's walls); CHECK_LEVEL (P10BC-R104 (3)): the check sample's third
    level (buildlist.THIRD_LEVEL),
    whose failure is recorded on its level (cap: CAP; not_built: its gates) and is no cause; returns and writes
    MODEL_DIR/build.json. P10BC-R185 (1), ONE WAY A MODEL, DECIDED HERE ALONE: where a join's first way dies by SIGSEGV in
    the cavity's mesher twice, or (BF-R1) makes a cavity mesh the join's checks refuse, or (BF-R5) meets Delaunay's
    refusal of its boundary recovery (devcut.mesh.FrontDecided: the
    base, its retry, a level, its retry, the check sample's third
    level or the gap check leg), the window is cleared (every input and mesh of this build, as a new rung) and the model
    is built again, FRONT_DECIDED (that level's record, front_decided_by) given: a fresh worker, every join by the front.
    FIRST_TRY (build_model's net: the far form tried once): the base, each level and the gap check leg without their one
    retry by rule; a join decided by the front is the model's own join, chosen by its mesh, and stays in it.
    THE SEED WAY, DECIDED HERE ALONE: where the front build (not the first try's: its crash takes the net,
    as before) or a build at a seed ends by a join child's SIGSEGV in the cavity's mesher (the mark left: mesh.SeedDecided),
    the window is cleared and the model built again, SEED_DECIDED ({seed, crashed}: seed_decided_by) given, with EVERY join
    by the first way at mesh.SEED_WAY_SEEDS' next seed; anything else in a seed build ends as in the front build. ITS RULE:
    a build is never given another seed after any check or gate of it has failed; a seed re-makes only a build whose every
    failure was a crash of the cavity mesher (seed_way_open: the front decided by two marked crashes of the first way, no
    failure before them; mesh.Worker.gated: the first failed attempt, level or leg of a build takes its seeds away)."""
    t0 = time.time()
    d = os.path.join(mdir, "mesh", "w0000")
    rec = {"model": os.path.abspath(mdir), "start": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "kind": kind,
           "R_um": R, "levels_asked": list(levels), "levels": [], "recipe": recipe.constants(
               far["recipe"] if far else recipe.RECIPE_VERSION), "gate_bars": gates.bars(),
           "stamps": dict(records.stamps(), rule_version=RULE_VERSION),   # MINORS-OWED 156: the rule version built by
           "junction_gap_class": False,   # P10BC-R75: the class, ONE boolean (set below)
           "depth": {"z_keep_R": zkeep_r, "depth_um": max(3.0 * R, zkeep_r * R) + PAD_UM, "refused": list(refused)}}
    if front_decided is not None:   # P10BC-R185 (1): the level whose first way's crash decided the model's one way
        rec["front_decided_by"] = front_decided
    if seed_decided is not None:   # the joins whose crashes decided the seed way, and this build's seed
        rec["seed_decided_by"] = seed_decided
    try:
        recipe.check_profile(profile)
    except recipe.ProfileRefused as e:  # C3: refused by name, nothing meshed
        n = {"reason": "STAMP", "word": "PROFILE", "kind": kind, "cause": "PROFILE", "cause_chain": str(e), "sizes": []}
        rec.update(cause="PROFILE", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    fp0, cut_refused = os.path.join(mdir, "frame.json"), None
    if os.path.exists(fp0):
        with open(fp0) as f:
            cut_refused = json.load(f).get("refused")
    if cut_refused:  # the cut refused the claim's plane (devcut.cut.free_plane_refusal, FREE-PLANE): NOT-BUILT, nothing meshed
        word = cut_refused.split(":")[0]
        n = {"reason": "NOT-BUILT", "word": word, "kind": kind, "cause": word, "cause_chain": cut_refused, "sizes": []}
        rec.update(cause=word, built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    kp, kinds_refused = os.path.join(mdir, "kinds.json"), None
    if os.path.exists(kp):
        with open(kp) as f:
            kinds_refused = json.load(f).get("refused")
    if kinds_refused:  # P10BC-R25: the cut's conductors refused (devcut.cut.conductor_kinds): NOT-BUILT, nothing meshed
        n = {"reason": "NOT-BUILT", "word": "CONDUCTORS", "kind": kind, "cause": "CONDUCTORS", "cause_chain": kinds_refused,
             "sizes": []}
        rec.update(cause="CONDUCTORS", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    fp, clip_rec = os.path.join(mdir, "frame.json"), {}
    if os.path.exists(fp):
        with open(fp) as f:
            clip_rec = json.load(f).get("clip") or {}
    if clip_rec.get("refused"):  # P10BC-R43: the clip face cannot carry the device's own condition: NOT-BUILT, nothing meshed
        n = {"reason": "NOT-BUILT", "word": "CLIP-BC", "kind": kind, "cause": "CLIP-BC", "cause_chain": clip_rec["refused"],
             "sizes": []}   # stored as X2's MESH-GATE with this chain (page 7c3 has no CLIP-BC; as CUT-DOMAIN's before)
        rec.update(cause="CLIP-BC", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    os.makedirs(d, exist_ok=True)
    dev = gates.DeviceIndex(os.path.join(mdir, "device.npz"))
    seed = None if seed_decided is None else seed_decided["seed"]   # this build's seed (None: none set)
    way = front_decided is not None and not first_try and seed_way_open(front_decided)   # the seed way's rule (its first half)
    nxt = () if not way else (mesh.SEED_WAY_SEEDS if seed is None else
                              mesh.SEED_WAY_SEEDS[mesh.SEED_WAY_SEEDS.index(seed) + 1:])
    w = mesh.Worker(open(os.path.join(d, "worker.log"), "a", buffering=1), region_size_max_um=cap_um,
                    **({"wall_end_extent_um": wall_end_um} if wall_end_um is not None else {}),   # BF-R11, R14
                    **({"join_front": True} if front_decided is not None else {}),   # none when off: today's call
                    **({"join_seed": seed} if seed is not None else {}),   # every join by the seed way
                    **({"join_next_seeds": nxt} if nxt else {}),   # the seeds left (none in the first try or a closed way)
                    **({"far": dict(far)} if far else {}))   # the far recipe (no "form": the class switch decides)
    started.append(w)   # stopped by build_at_depth when an exception of any kind ends this build

    def by_the_front(e):   # P10BC-R185 (1): the model built again in a cleared window, every join by the front
        if front_decided is not None:   # the front's build never raises it: a second decision is the code's own fault
            raise e
        w.stop()
        decided = dict(e.decision, first_pass=first_pass_joins(d), first_pass_wall_s=round(time.time() - t0, 2),
                       **({"first_pass_failed": w.first_failure} if w.first_failure is not None else {}))   # no seed way
        clear_window(d)
        return build_at_depth(mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, cap_um, check_level, decided,
                              wall_end_um, wall_row_um, far, first_try)   # a join by the front: the model's own, no retry

    def by_the_seed(e):   # a marked crash of the front's or a seed's cavity mesher: built again at the next seed
        if not nxt:   # join raises it only while a seed is left: anything else is the code's own fault
            raise e
        w.stop()
        crashed = list((seed_decided or {}).get("crashed", [])) + [
            dict(e.decision, first_pass=first_pass_joins(d), first_pass_wall_s=round(time.time() - t0, 2))]
        clear_window(d)
        return build_at_depth(mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, cap_um, check_level,
                              front_decided, wall_end_um, wall_row_um, far, first_try,
                              {"seed": e.next_seed, "crashed": crashed})   # every join by the first way at that seed
    try:
        window_at(dev, mdir, d, R, zkeep_r, **({"first_row": wall_row_um} if wall_row_um is not None else {}))   # BF-R19 (1)
        rec["base"] = {k: v for k, v in mesh.base_and_retry(w, dev, d, R, **({"retry": False} if first_try else {})).items()
                       if k != "facts"}   # FIRST_TRY: the base alone (build_model's net)
        if far:   # the far recipe's record: the form this build meshed and the cure's input (its counts: each mesh record)
            rec["far"] = dict(rec["base"].get("far", {}), form=w.far["form"], ends_file=far["ends"])
        rec["junction_gap_class"] = bool((rec["base"].get("junction_gap") or {}).get("class"))   # the sentence's, jgap
    except mesh.FrontDecided as e:   # the base or its retry
        return by_the_front(e)
    except mesh.SeedDecided as e:   # the same, by the seed way
        return by_the_seed(e)
    except records.GmshRefused as e:  # P10BC-R24: the worker's Gmsh refused by name, nothing meshed
        n = {"reason": "STAMP", "word": "GMSH", "kind": kind, "cause": "GMSH", "cause_chain": str(e), "sizes": []}
        rec["stamps"].update(gmsh=dict(w.gmsh), versions=records.lock_check(w.gmsh.get("GMSH_VERSION")))
        rec.update(cause="GMSH", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    except (window.UnionError, window.DieError, window.CutGeometryError, window.PocketError,
            window.FreeMetalError) as e:  # B14 UNION; B13 DIE-*; FREE-METAL;
        # CUT-GEOMETRY; D1 (BF-R19 (3)) POCKET-*
        w.stop()
        word = str(e).split(":")[0]
        n = {"reason": "NOT-BUILT", "word": word, "kind": kind, "cause": word, "cause_chain": str(e), "sizes": []}
        rec.update(cause=word, built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    except Exception:  # noqa: BLE001  (recorded, never repaired)
        rec["error"] = traceback.format_exc()[-800:]
    if rec.get("base", {}).get("final") == "PASS":
        tag0 = rec["base"]["final_tag"]
        a0 = [a for a in rec["base"]["attempts"] if a["tag"] == tag0][-1]
        jg = rec["junction_gap_class"]
        try:
            for tag in levels:  # each level from the passing attempt (passing_level: its keywords and the level's one retry)
                L = passing_level(w, dev, d, tag, recipe.level_numbers(a0["recipe"], tag), a0, tag0, R, a0.get("gap_field"),
                                  not first_try)
                rec["levels"].append(level_state(L, jg, check_level))
            if jg:
                rec["gap_check"] = gap_check_leg(w, dev, d, a0, tag0, R, not first_try)
            if far and far.get("check"):   # the far check on the plan's check sample: no leg in a build by the net
                rec["far_check"] = (far_check_leg(w, dev, d, a0, tag0, R, not first_try) if w.far["form"] != recipe.FAR_TODAY
                                    else {"tag": recipe.FAR_CHECK_TAG, "leg": None, "why": "built by today's far mesh"})
        except mesh.FrontDecided as e:   # a level, its retry, the check sample's third level, the gap check leg
            return by_the_front(e)
        except mesh.SeedDecided as e:   # the same, by the seed way
            return by_the_seed(e)
        except (OSError, MemoryError):   # review 3 MINOR-1: the host's (a full disk, memory): prepare.main names them
            w.stop()
            raise
        except Exception:  # noqa: BLE001  BF-R18 (a): recorded as the base's (BUILD-ERROR, a fault), never a prepare
            rec["error"] = traceback.format_exc()[-800:]   # ended without its build record
    w.stop()
    rec["stamps"]["gmsh"] = dict(w.gmsh)  # the ONE pinned Gmsh the worker and the join used
    rec["stamps"]["versions"] = records.lock_check(w.gmsh.get("GMSH_VERSION"))
    recs = rec.get("base", {}).get("attempts", []) + rec["levels"] + ([rec["gap_check"]] if rec.get("gap_check") else [])
    rec["sizes"] = [readings(d, x["tag"], "WALL-EXTENT" in x["gates"]["failed"]) for x in recs]   # R169b: the walk's
    fc = rec.get("far_check")
    if fc is not None and fc.get("gates"):   # the far check's mesh readings beside the record's sizes (no cause, in-plane
        fc["readings"] = readings(d, fc["tag"])   # refusal or number reads them): the build list prices its leg by them
    if far and rec.get("far") is not None:   # the cure's count over the meshes of the kept attempt, the levels and the legs
        att = rec["base"].get("attempts", [])
        kept = [a for a in att if a["tag"] == rec["base"].get("final_tag")] or att   # not built: the last attempt
        rec["far"]["cure"] = cure_record(d, far["ends"], kept[-1:] + rec["levels"] +
                                         [g for g in (rec.get("gap_check"), fc) if g])
    rec.update(cause=cause(rec), wall_s=round(time.time() - t0, 2))
    rec["number"] = number(rec, kind)
    rec["meshes"] = records.keep_as_sha256(d, keep_meshes)
    rec["built"] = rec["cause"] is None
    rec["junction_gap"], rec["departures"] = junction_gap_record(rec.get("base"), rec["built"])
    tried = rec.get("base", {}).get("attempts", []) + [x for L in rec["levels"] + [g for g in [rec.get("gap_check")] if g]
                                                       for x in (L.get("first"), L) if x]
    front = [a["tag"] for a in tried if ((a.get("join") or {}).get("record") or {}).get("join_method") == "front"]
    if front:  # P10BC-R51: a cavity meshed by the advancing front where Delaunay refused its boundary recovery
        rec["joined_by_front"] = front   # (and P10BC-R185 (1): every join of a model whose first way crashed twice)
    crashed = front_decided and not {"first_way_invalid", "first_way_delaunay_refusal"} & set(front_decided)   # BF-R1,
    # BF-R5: a front decided by the mesh (an invalid cavity mesh, Delaunay's refusal) is no signal
    by_way = 2 if seed_decided is None else "first-seed"   # the way that made the joins: the front, or the seed way's word
    signals = dict(signal_joins(tried), **({front_decided["tag"]: by_way} if crashed else {}))
    if signals:  # P10BC-R181: the levels whose join's first way died by SIGSEGV: {tag: 1 (then clean) or 2 (the front)}
        rec["joined_after_signal"] = signals   # or 'first-seed' (the seed way: every join by the first way at a seed)
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


def in_plane_refusal(rec):
    """P10BC-R100: the meshes of a build record that the mesh gate WALL-EXTENT failed by its in-plane reading (axis_xy):
    [{tag, axis_xy_R}] in the build's order; [] where none did."""
    return [{"tag": z["tag"], "axis_xy_R": z["wall"]["axis_xy_R"]} for z in rec.get("sizes", [])
            if "axis_xy" in ((z.get("wall") or {}).get("failed_extents") or [])]


def build_at_caps(mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, check_level=None, wall_row_um=None,
                  far=None, first_try=False):
    """P10BC-R100: THE CAP LADDER AT ONE DEPTH RUNG (inside the depth ladder): build_at_depth at each rung k of
    recipe.WALL_CAP_LADDER_K in turn (every thick mesh's region plan size max recipe.wall_cap_um(k, R)); the next rung ONLY when
    the build is not built and a mesh of it failed WALL-EXTENT by its in-plane reading; the sweep's depth refusal ends the walk
    (the depth ladder decides first). The record kept is the last rung's, with wall_cap {k, region_size_max_um, extents (the
    three per mesh), refused}; every rung refused: NOT-BUILT by the mesh gate, cause WALL-EXTENT. No ladder: no cap.
    BF-R11, R14, THE WALL-END RETRY: the ladder is walked WHOLE as above first (every build this walk keeps is today's, by
    construction); only where it ends refused in plane at every rung, it is walked again from its first rung with every
    thick mesh's wall-end bound WALL_DZ_MAX_R x R (the gate's own bound), wall_cap.retry naming it; a rung of the second
    walk refused in plane is listed in refused with its wall_end_extent_um. FIRST_TRY (build_model's net): the first rung
    alone, its record returned as it ends."""
    if recipe.WALL_CAP_LADDER_K is None:
        return build_at_depth(mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, check_level=check_level,
                              wall_row_um=wall_row_um, far=far, first_try=first_try)
    caps_refused, d = [], os.path.join(mdir, "mesh", "w0000")
    bound = recipe.WALL_DZ_MAX_R * R
    for i, (wall_end, k) in enumerate((e, k) for e in (None, bound) for k in recipe.WALL_CAP_LADDER_K):
        if i and os.path.isdir(d):
            clear_window(d)                            # the next rung starts clean (no mesh of the rung before kept)
        cap = recipe.wall_cap_um(k, R)
        rec = build_at_depth(mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, cap, check_level,
                             wall_end_um=wall_end, wall_row_um=wall_row_um, far=far, first_try=first_try)
        x = [] if depth_refusal(rec) is not None else in_plane_refusal(rec)
        rec["wall_cap"] = {"k": k, "region_size_max_um": cap, "refused": list(caps_refused),
                           "extents": {z["tag"]: z.get("wall") for z in rec.get("sizes", [])}}
        if wall_end is not None:
            rec["wall_cap"]["retry"] = {"wall_end_extent_um": wall_end, "after": "every rung refused in plane"}
        if rec.get("built") or not x or first_try:
            records.write_json(os.path.join(mdir, "build.json"), rec)
            return rec
        caps_refused.append(dict({"k": k, "region_size_max_um": cap, "meshes": x},
                                 **({} if wall_end is None else {"wall_end_extent_um": wall_end})))
    rec["wall_cap"].update(k=None, refused=list(caps_refused))
    rec.update(built=False, cause="WALL-EXTENT", number={
        "reason": "MESH-GATE", "word": "WALL-EXTENT", "kind": kind, "cause": "WALL-EXTENT", "sizes": rec.get("sizes", []),
        "cause_chain": "wall extent: the %d cap rungs refused in plane, the last %g um, and again with the wall-end bound %g um"
        % (len(recipe.WALL_CAP_LADDER_K), cap, bound)})
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


BAND_REFUSALS = ("the fronts collide", "Band end columns overlap along the wall run")   # the window mesher's two band
# sentences (structured_band.jl): a band column of a metal edge at the box wall that does not fit (BF-R19 (1))


def band_refusal(rec):
    """BF-R19 (1): {sentence, first_row_um} of a build record whose BASE attempt's thick leg the mesher refused twice with
    one of BAND_REFUSALS (its gates NO-MESH, its repeat the same; first_row_um its own recorded r); else None."""
    a = ((rec.get("base") or {}).get("attempts") or [{}])[0]
    rep = a.get("mesh_repeat") or {}
    text = str((rep.get("first") or {}).get("thick", ""))
    if a.get("tag") != "base" or (a.get("gates") or {}).get("failed") != ["NO-MESH"] or rep.get("first") != rep.get("second"):
        return None
    return {"sentence": text[-400:], "first_row_um": float(a["recipe"][0])} if any(s in text for s in BAND_REFUSALS) else None


def wall_row_retry(rec, mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, check_level, far=None):
    """BF-R19 (1), THE WALL-ROW RETRY: where the build REC (the cap ladder walked as today) ends with its base attempt's
    thick leg refused by the band (band_refusal), the window is cleared and the cap ladder walked again from its first rung
    with B2r's walls also moved off every metal edge that crosses a wall within that attempt's first row r (window.main's
    first_row); the record names it (wall_row_retry: the first walk's sentence, r and the walls' moves). Any other build
    is returned as it is: a model that builds today meets no such refusal and is meshed as today."""
    b = band_refusal(rec)
    if b is None:
        return rec
    d = os.path.join(mdir, "mesh", "w0000")
    clear_window(d)
    rec = build_at_caps(mdir, R, kind, profile, levels, keep_meshes, zkeep_r, refused, check_level, b["first_row_um"],
                        far=far)
    fp, moved = os.path.join(d, "facts.json"), None
    if os.path.exists(fp):   # the window of the retry's last rung (absent where its cut refused before a window)
        with open(fp) as f:
            moved = (json.load(f).get("wall_row_retry") or {}).get("wall_shifts")
    rec["wall_row_retry"] = dict(b, wall_shifts=moved)
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


def retries_named(rec):
    """MINORS 216 (BF-R20): the retries a build record's walk was in when it met its depth refusal, for that depth-refusal
    row (the order at every depth stays: main's walk first, so the next depth may build without them): retry (the record
    keys of each, in the order taken), wall_end_extent_um (wall_cap.retry's bound), wall_row_um (wall_row_retry's first
    row); {} where the refusal was met in today's walk."""
    cap, row = (rec.get("wall_cap") or {}).get("retry"), rec.get("wall_row_retry")
    out = {"retry": [n for n, x in (("wall_row_retry", row), ("wall_cap.retry", cap)) if x]}
    if cap:
        out["wall_end_extent_um"] = cap["wall_end_extent_um"]
    if row:
        out["wall_row_um"] = row["first_row_um"]
    return out if out["retry"] else {}


def build_model(mdir, R, kind, profile, levels=("cr2",), keep_meshes=False, check_level=None, far=None):
    """THE MESHES OF ONE CUT MODEL WITH ITS DEPTH (P10BC-R85 (1)): the build at the first rung of recipe.DEPTH_LADDER_R (with
    its cap ladder, build_at_caps: P10BC-R100), then at each next rung while the graded sweep refuses the depth
    (depth_refusal), up to the ladder's top; the record kept is the last rung's, with the refused rungs (rung, tag, error) in
    its depth record. CHECK_LEVEL: the check sample's third level (build_at_depth). FAR (the far recipe):
    {"recipe", "ends": MODEL/slot-ends.json}: every mesh of the build carries the far form and the cure's ends
    (devcut.mesh.Worker's far; build.json recipe and far); a form not given is the class switch's, tried once by
    far_first_try (the net); None: today's recipe. Returns and writes MODEL_DIR/build.json."""
    if far and far.get("post_solve"):
        return far_post_solve(mdir, R, kind, profile, levels, keep_meshes, check_level, far)
    if far and far.get("form") is None:
        return far_first_try(mdir, R, kind, profile, levels, keep_meshes, check_level, far)
    refused = []
    for zr in recipe.DEPTH_LADDER_R:
        rec = wall_row_retry(build_at_caps(mdir, R, kind, profile, levels, keep_meshes, zr, refused, check_level, far=far),
                             mdir, R, kind, profile, levels, keep_meshes, zr, refused, check_level, far=far)   # BF-R19 (1)
        r = depth_refusal(rec)
        if r is None:                                  # P10BC-R99 (3): the levels the wall bound added, by mesh record
            rec["depth"]["wall_levels_added"] = wall_levels_added(os.path.join(mdir, "mesh", "w0000"))
            records.write_json(os.path.join(mdir, "build.json"), rec)
            return rec
        refused.append(dict(r, z_keep_R=zr, **retries_named(rec)))   # MINORS 216: the retry's name and bound
    # P10BC-R97 (3), MINOR-2: every rung refused: the top rung's refusal recorded too, no rung kept, NOT-BUILT by DEPTH
    rec["depth"].update(z_keep_R=None, refused=list(refused))
    rec.update(built=False, cause="DEPTH", number={"reason": "MESH-GATE", "word": "DEPTH", "kind": kind, "cause": "DEPTH",
                                                   "cause_chain": "depth: the %d rungs refused, the top %g R" % (
                                                       len(refused), refused[-1]["z_keep_R"]),
                                                   "sizes": (rec.get("number") or {}).get("sizes", [])})
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


def far_first_try(mdir, R, kind, profile, levels, keep_meshes, check_level, far):
    """THE FAR RECIPE'S NET: the cut's far form (the class switch: devcut.mesh.base_and_retry) tried ONCE, at the first depth
    rung and the first cap rung, the base, each level and the gap check leg without their one retry, no wall-end walk, no
    wall-row retry (a join decided by the front is the model's own join, chosen by its mesh: no retry of the far form); kept
    where it builds (cause None, no depth refusal). Else the window is cleared and the model built by today's far mesh with
    the cure (recipe.FAR_TODAY) through build_model's whole ladder in its order. build.json far: asked (the form tried; None:
    refused before its form), built (the form kept; None: not built), net, cause and first_try (far_try_summary)."""
    d = os.path.join(mdir, "mesh", "w0000")
    rec = build_at_caps(mdir, R, kind, profile, levels, keep_meshes, recipe.DEPTH_LADDER_R[0], [], check_level, far=far,
                        first_try=True)
    asked, refusal = (rec.get("far") or {}).get("form"), depth_refusal(rec)
    if rec.get("built") and refusal is None:
        rec["depth"]["wall_levels_added"] = wall_levels_added(d)
        rec["far"].update(asked=asked, built=asked, net=False, cause=None)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    first = far_try_summary(rec, refusal)
    if os.path.isdir(d):
        clear_window(d)
    rec = build_model(mdir, R, kind, profile, levels, keep_meshes, check_level, dict(far, form=recipe.FAR_TODAY))
    rec["far"] = dict(rec.get("far") or {}, asked=asked, built=recipe.FAR_TODAY if rec.get("built") else None, net=True,
                      cause=first["cause"], first_try=first)
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


def far_post_solve(mdir, R, kind, profile, levels, keep_meshes, check_level, far):
    """THE POST-SOLVE NET: a model whose far check missed (FAR["post_solve"]: the plan's far-net file's row, read by
    devcut.prepare) built by today's far mesh with the cure through build_model's whole ladder; build.json far: net
    "post-solve", asked and cause the missed build's, built (today; None: not built)."""
    ps = far["post_solve"]
    rec = build_model(mdir, R, kind, profile, levels, keep_meshes, check_level,
                      dict({k: v for k, v in far.items() if k != "post_solve"}, form=recipe.FAR_TODAY))
    rec["far"] = dict(rec.get("far") or {}, asked=ps["asked"], built=recipe.FAR_TODAY if rec.get("built") else None,
                      net="post-solve", cause=ps["cause"])
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


def far_try_summary(rec, refusal):
    """the far form's first try as the net keeps it beside the build (build.json far.first_try): its cause (DEPTH where the
    sweep refused the depth: REFUSAL), the failed gates of each attempt, level and gap check leg, its far record, its word,
    its meshes' sha256 (records.keep_as_sha256: made before the window was cleared)."""
    steps = (rec.get("base") or {}).get("attempts", []) + rec.get("levels", []) + [g for g in [rec.get("gap_check")] if g]
    return {"cause": "DEPTH" if refusal is not None else rec.get("cause"), "depth_refusal": refusal, "far": rec.get("far"),
            "failed": {x["tag"]: x["gates"]["failed"] for x in steps if not x["gates"]["pass"]},
            "number": (rec.get("number") or {}).get("word"), "wall_s": rec.get("wall_s"), "meshes": rec.get("meshes")}


def far_words(rec):
    """the far record of a build as the mesh step prints it: FAR <the form built> (asked <form>), or FAR NET <the form
    built> asked <form> cause <the first try's cause>; a form not built reads NOT-BUILT; then cure <matched>/<ends> (the
    cure's count over the build's meshes, far.cure) where the build counted it."""
    f = rec.get("far") or {}
    built = f.get("built") or "NOT-BUILT"
    cure = " cure %d/%d" % (f["cure"]["matched"], f["cure"]["ends"]) if f.get("cure") else ""
    if f.get("net"):
        return "FAR NET%s %s asked %s cause %s%s" % (" post-solve" if f["net"] == "post-solve" else "", built,
                                                  f.get("asked"), f.get("cause"), cure)
    return "FAR %s asked %s%s" % (built, f.get("asked"), cure)


def wall_levels_added(d):
    """P10BC-R99 (3): the z levels the wall bound added to the band's stacks, per thick mesh record of the window D (the
    mesher's graded_sweep 'wall_z_added_levels'; 0 where Z_K is within the bound, as at the first rung of today's models)."""
    out = {}
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if f.startswith("thick-") and f.endswith(".json"):
            with open(os.path.join(d, f)) as fh:
                g = json.load(fh).get("graded_sweep") or {}
            if "wall_z_added_levels" in g:
                out[f] = int(g["wall_z_added_levels"])
    return out


def depth_ladder_count(recs):
    """P10BC-R85 (1): how many build records of a build set kept a deeper rung than the ladder's first (the set builder
    prints it beside its other counts)."""
    return sum(1 for b in recs if b.get("built") and (b.get("depth") or {}).get("refused"))   # MINOR-2: built ones only


def front_join_count(recs):
    """P10BC-R51: how many build records of a build set were joined (at any attempt or level) by the advancing front; the
    set builder prints it beside its other counts."""
    return sum(1 for b in recs if b.get("joined_by_front"))


def seed_way_count(recs):
    """how many build records of a build set were BUILT by the seed way (seed_decided_by: every join by the first way at a
    seed); the set builder prints it beside the depth line."""
    return sum(1 for b in recs if b.get("built") and b.get("seed_decided_by"))


def signal_joins(tried):
    """P10BC-R181: {tag: how many times its join's first way died by SIGSEGV} over the attempts and levels TRIED, for
    those where it did (devcut.mesh.join's first_way_rc): 1 = then a clean first way (its mesh), 2 = the second way."""
    return {a["tag"]: n for a in tried
            for n in [((a.get("join") or {}).get("first_way_rc") or []).count(mesh.JOIN_CRASH_RC)] if n}
