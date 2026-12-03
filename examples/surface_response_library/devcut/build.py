# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE MESHES OF ONE CUT MODEL, BY THE RECIPE, WITH NO HAND STEP (design note P10b+c 4.1-4.7; ported from the builders'
mesh_model.py): the base attempt and the one retry by rule (devcut.mesh), then the corner levels ASKED (each the passing
recipe with r divided, the same cut, rule F3 in every mesh, the same gates; a level that fails ends the model), the cause
of a model that does not build as a NUMBER (S1.57's reason word, the kind, the cause chain per attempt, the sizes), and
THE BUILD RECORD (MODEL_DIR/build.json): every attempt's gates with G7's h_max / R, the recipe's constants, the stamps of
4.7, P10c's junction-gap class with its K-160 flag and the departures (D-jgap-1); the meshes kept as sha256 + bytes (DISK
rule 3) and removed unless asked to keep them.
    build_model(MODEL_DIR, R, kind, levels)   (MODEL_DIR/device.npz, row.json; meshes in MODEL_DIR/mesh/w0000)"""
import json
import os
import time
import traceback

from . import capwidth, gates, jgap, mesh, recipe, records, vzone, window
from .cut import PAD_UM

LEVEL_TIMEOUT_S = 1100.0  # a level's mesh job longer than this is stopped: class TIMEOUT


def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False, capped_cell_width=False,
          row_law="today", vertex_ladder_um=None, gap_field=None):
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
    s = w.job(d, tag, numbers, LEVEL_TIMEOUT_S, gap_stations=gap_stations, **kw)
    rec = {"tag": tag, "from_tag": from_tag, "recipe": list(numbers), "gap_stations": bool(gap_stations),
           "mesh_status": s, "mesh_wall_s": round(time.time() - t0, 2), "row_law": row_law,
           "vertex_ladder_um": vertex_ladder_um}  # NL-R7: the level record carries the law and the ladder
    if gap_field is not None:
        rec["gap_field"] = gap_field
    if vertex_zones:
        rec["vertex_zones"] = True
    if capped_cell_width:
        rec["capped_cell_width"] = True
    mp = os.path.join(d, "mesh-%s.json" % tag)
    if s == "DONE" and os.path.exists(mp):
        with open(mp) as f:
            rec["mesh"] = json.load(f)
        if rec["mesh"]["thick"].get("per_plane") and rec["mesh"]["thick"]["ok"]:
            rec["join"] = mesh.join(d, tag, w.gmsh)
        if rec["mesh"]["thick"]["ok"] and (not rec.get("join") or rec["join"]["ok"]):
            try:
                g = gates.main(d, tag, dev, R)
                rec.update(gates={"pass": g["pass"], "failed": g["failed"]}, thick_tets=g["G8"].get("thick_tets"))
            except Exception as e:  # noqa: BLE001  (recorded, never repaired)
                rec["gates"] = {"pass": False, "failed": ["GATE-ERROR"], "error": repr(e)[-400:]}
            rec["thick_sha16"] = mesh.sha16(os.path.join(d, "thick-%s.msh2" % tag))
            if gap_field is not None:  # JG-R15 / H2: N2 of every B8 gap at the level, beside G4
                rec["gap_counts"] = jgap.gap_counts(d, tag)
        else:
            rec["gates"] = {"pass": False, "failed": ["JOIN" if rec.get("join") else "NO-MESH"]}
        th = os.path.join(d, "thin-%s.msh2" % tag)
        if os.path.exists(th):
            os.remove(th)
    else:
        rec["gates"] = {"pass": False, "failed": [s]}
    return rec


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
        if not L["gates"]["pass"]:
            return "%s:%s" % (L["tag"], "+".join(L["gates"]["failed"]))
    return None


NOT_BUILT = {"BUILD-ERROR", "NO-MESH", "JOIN", "TIMEOUT", "WORKER-DIED", "GATE-ERROR"}


def readings(d, tag):
    """an attempt's or level's sizes and G7's h_max / R per leg (P10BC-R3), from its gate record."""
    p = os.path.join(d, "gates-%s.json" % tag)
    if not os.path.exists(p):
        return {"tag": tag}
    with open(p) as f:
        g = json.load(f)
    g8, g7 = g.get("G8") or {}, g.get("G7") or {}
    return {"tag": tag, "thick_tets": g8.get("thick_tets"), "thin_tets": g8.get("thin_tets"),
            "g7_h_max_over_R": {k: v.get("h_max_over_R") for k, v in g7.items() if isinstance(v, dict)}}


def number(rec, kind):
    """A MODEL THAT DOES NOT BUILD IS A NUMBER (4.4, S1.57): its reason word (CONDUCTORS when G5 failed, NOT-BUILT with
    the end word when no mesh was gated, else MESH-GATE with the failed gates), the kind, the cause chain per attempt
    and level (e.g. 'r:G7 -> half:G8'; r = the base), the sizes; None for a model that builds."""
    c = cause(rec)
    if c is None:
        return None
    steps = [(a["tag"], a["gates"]["failed"]) for a in (rec.get("base") or {}).get("attempts", [])]
    for L in rec.get("levels", []):
        steps.append((L["tag"], L["gates"]["failed"]))
        if L["gates"]["failed"]:
            break
    failed = ["BUILD-ERROR"] if rec.get("error") else (steps[-1][1] if steps else ["BUILD-ERROR"])
    reason = "NOT-BUILT" if set(failed) & NOT_BUILT else ("CONDUCTORS" if "G5" in failed else "MESH-GATE")
    chain = " -> ".join("%s:%s" % ("r" if t == "base" else t, "+".join(f) or "PASS") for t, f in steps)
    return {"reason": reason, "word": "+".join(failed), "kind": kind, "cause": c, "cause_chain": chain or c,
            "sizes": rec.get("sizes", [])}


def junction_gap_record(base, built):
    """P10c in the build record: the class (its inputs stay in the base record), the K-160 flag of the class (5.3; K's
    use is the drive set's), whether the gapgrade trigger held; and the departures: 'D-jgap-1' (5.7) for every model of
    the class that builds."""
    jg = (base or {}).get("junction_gap")
    if jg is None:
        return None, []
    rec = {"class": jg["class"], "by_sentence": jg["by_sentence"],   # no port clause (P10BC-R41)
           "K_160_by_class": jg["class"], "gapgrade_trigger": base.get("junction_gap_trigger", False)}
    return rec, [recipe.JGAP_DEPARTURE] if built and jg["class"] else []


def build_model(mdir, R, kind, profile, levels=("cr2",), keep_meshes=False, gap_option=None):
    """the meshes of one cut model (MODEL_DIR/device.npz and row.json from devcut.cut) by the recipe: the window builder's
    inputs if not made, the base and the one retry, the levels asked; returns and writes MODEL_DIR/build.json. GAP_OPTION:
    the junction-gap class's gap option of its open recipe (devcut.recipe.JGAP_GAP_OPTIONS; a cut of the class only)."""
    t0 = time.time()
    d = os.path.join(mdir, "mesh", "w0000")
    rec = {"model": os.path.abspath(mdir), "start": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "kind": kind,
           "R_um": R, "levels_asked": list(levels), "levels": [], "recipe": recipe.constants(), "gate_bars": gates.bars(),
           "stamps": records.stamps()}
    try:
        recipe.check_profile(profile)
    except recipe.ProfileRefused as e:  # C3: refused by name, nothing meshed
        n = {"reason": "STAMP", "word": "PROFILE", "kind": kind, "cause": "PROFILE", "cause_chain": str(e), "sizes": []}
        rec.update(cause="PROFILE", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    kp, refused = os.path.join(mdir, "kinds.json"), None
    if os.path.exists(kp):
        with open(kp) as f:
            refused = json.load(f).get("refused")
    if refused:  # P10BC-R25: the cut's conductors refused (devcut.cut.conductor_kinds): NOT-BUILT, nothing meshed
        n = {"reason": "NOT-BUILT", "word": "CONDUCTORS", "kind": kind, "cause": "CONDUCTORS", "cause_chain": refused,
             "sizes": []}
        rec.update(cause="CONDUCTORS", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    os.makedirs(d, exist_ok=True)
    dev = gates.DeviceIndex(os.path.join(mdir, "device.npz"))
    w = mesh.Worker(open(os.path.join(d, "worker.log"), "a", buffering=1))
    try:
        if not os.path.exists(os.path.join(d, "facts.json")):
            window.main(dev, os.path.join(mdir, "row.json"), 0, d, PAD_UM, R)
        rec["base"] = {k: v for k, v in mesh.base_and_retry(w, dev, d, R, gap_option).items() if k != "facts"}
    except records.GmshRefused as e:  # P10BC-R24: the worker's Gmsh refused by name, nothing meshed
        n = {"reason": "STAMP", "word": "GMSH", "kind": kind, "cause": "GMSH", "cause_chain": str(e), "sizes": []}
        rec["stamps"].update(gmsh=dict(w.gmsh), versions=records.lock_check(w.gmsh.get("GMSH_VERSION")))
        rec.update(cause="GMSH", built=False, meshes={}, number=n)
        records.write_json(os.path.join(mdir, "build.json"), rec)
        return rec
    except (window.UnionError, window.DieError) as e:  # B14 (P10b-3 fix (vi)): UNION; B13 (fix (i)): DIE-* (the first word)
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
        for tag in levels:  # P10b-3 VERTEX-ZONE: a vzone attempt's levels keep the zones; a level failing G7 alone on its
            vz = bool(a0.get("vertex_zones"))  # thick mesh alone takes the zones as its one retry ("first": the level before)
            cw = {"capped_cell_width": True} if a0.get("capped_cell_width") else {}  # P10b-3 CAPPED-CELL-WIDTH: the
            law = {} if a0.get("row_law", "today") == "today" else {  # NL-R7: the passing attempt's law, its ladder held
                "row_law": a0["row_law"], "vertex_ladder_um": a0["vertex_ladder_um"]}
            if a0.get("gap_field") is not None:  # P10BC-R48 / NL-R9: the class's gap option at the level
                law["gap_field"] = recipe.gap_field(rec["base"]["gap_option"], tag)
            args = (w, dev, d, tag, recipe.level_numbers(a0["recipe"], tag), tag0, R, a0.get("gap_stations", False))
            L = level(*args, vertex_zones=vz, **cw, **law)  # same form for G1 alone (none when off: today's call)
            if not vz and L["gates"]["failed"] == ["G7"] and vzone.retry_zones(d, tag, R):
                L = dict(level(*args, vertex_zones=True, **cw, **law), first=L)
            elif not cw and L["gates"]["failed"] == ["G1"] and capwidth.retry_fires(d, tag):
                L = dict(level(*args, vertex_zones=vz, capped_cell_width=True, **law), first=L)
            elif not args[-1] and L["gates"]["failed"] == ["G4"] and mesh.gapgrade_fires(d, tag, R):  # P10b-3 (iv):
                L = dict(level(*args[:-1], True, vertex_zones=vz, **cw, **law), first=L)  # P10c's gapgrade at the level
            rec["levels"].append(L)
    w.stop()
    rec["stamps"]["gmsh"] = dict(w.gmsh)  # the ONE pinned Gmsh the worker and the join used
    rec["stamps"]["versions"] = records.lock_check(w.gmsh.get("GMSH_VERSION"))
    tags = [a["tag"] for a in rec.get("base", {}).get("attempts", [])] + [L["tag"] for L in rec["levels"]]
    rec["sizes"] = [readings(d, t) for t in tags]
    rec.update(cause=cause(rec), wall_s=round(time.time() - t0, 2))
    rec["number"] = number(rec, kind)
    rec["meshes"] = records.keep_as_sha256(d, keep_meshes)
    rec["built"] = rec["cause"] is None
    rec["junction_gap"], rec["departures"] = junction_gap_record(rec.get("base"), rec["built"])
    tried = rec.get("base", {}).get("attempts", []) + [x for L in rec["levels"] for x in (L.get("first"), L) if x]
    front = [a["tag"] for a in tried if ((a.get("join") or {}).get("record") or {}).get("join_method") == "front"]
    if front:  # P10BC-R51: a cavity meshed by the advancing front where Delaunay refused its boundary recovery
        rec["joined_by_front"] = front
    records.write_json(os.path.join(mdir, "build.json"), rec)
    return rec


def front_join_count(recs):
    """P10BC-R51: how many build records of a build set were joined (at any attempt or level) by the advancing front; the
    set builder prints it beside its other counts."""
    return sum(1 for b in recs if b.get("joined_by_front"))
