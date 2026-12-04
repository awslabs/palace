# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE MESH ATTEMPTS OF ONE CUT (design note P10b+c 4.1, 4.4, 4.7; ported from the builders' tools/v3/batch.py): one
persistent Julia worker (devcut/mesher.jl) meshes the thick and thin legs of each attempt, a two-plane cut's per-plane
thick meshes are JOINED (devcut.join, its own process), and the gates (devcut.gates) read them. THE BASE RECIPE, THEN THE
ONE AUTOMATIC RETRY BY RULE (devcut.recipe.retry_tag: only when every failed gate is G4 or G7, at the half recipe, or at
'gapgrade' (the base numbers + rule B11) where P10c's class-bounded trigger holds (devcut.jgap); 'vzone' / 'capwidth'
(P10b-3: G7 / G1 alone on the thick mesh alone: devcut.vzone, devcut.capwidth); never for NO-MESH, JOIN, a
thin-only G6 or any other failure; the round-1 lesson: a retry that rescues few and breaks many is not added). A Julia
job longer than its timeout is stopped (class TIMEOUT) and a fresh worker continues. Every recipe number goes to the
worker in full precision (repr): the value recorded is the value used. The worker and the join run single-threaded."""
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
import traceback

from . import capwidth, clip, gates, jgap, recipe, records, vzone

HERE = os.path.dirname(os.path.abspath(__file__))
WINDOW_MESHER = os.path.normpath(os.path.join(HERE, "..", "..", "cpw3d_surface", "window_validation"))
SINGLE_THREAD = {"OMP_NUM_THREADS": "1", "JULIA_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
JOB_TIMEOUT_S = 1100.0  # a mesh job longer than this is stopped: class TIMEOUT


class Worker:
    def __init__(self, log, region_size_max_um=None):
        """REGION_SIZE_MAX_UM (P10BC-R100): the cap ladder's rung of the build this worker meshes (um): mesh.attempt and
        build.level give it to every job (the 15th token, the region's plan size max); None: no 15th token, today's line."""
        self.log, self.p, self.gmsh = log, None, {}
        self.region_size_max_um = region_size_max_um

    def start(self):
        env = dict(os.environ, **SINGLE_THREAD)
        env.pop("LD_LIBRARY_PATH", None)  # the pinned Gmsh's library path is the join's only
        self.done, self.want, self.gmsh = threading.Event(), "READY", {}
        self.p = subprocess.Popen(["julia", "--project=" + WINDOW_MESHER, os.path.join(HERE, "mesher.jl")],
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                  bufsize=1, env=env)
        threading.Thread(target=self._read, daemon=True).start()
        if not (self.done.wait(900) and self.p.poll() is None):
            raise RuntimeError("the mesh worker did not start (log: %s)" % getattr(self.log, "name", "?"))
        try:
            records.check_gmsh(self.gmsh.get("GMSH_VERSION"))  # P10BC-R24: another Gmsh is refused by name
        except records.GmshRefused:
            self.stop()
            raise

    def _read(self):
        for line in self.p.stdout:
            self.log.write(line)
            k, _, v = line.rstrip("\n").partition(" ")
            if k in ("GMSH_LIB", "GMSH_LIBPATH", "GMSH_VERSION", "GMSH_JLL"):
                self.gmsh[k] = v
            if self.want and line.strip() == self.want:
                self.done.set()
        self.done.set()

    def job(self, d, tag, numbers, timeout, gap_stations=False, vertex_zones=False, capped_cell_width=False,
            row_law="today", vertex_ladder_um=None, gap_field=None, z_interval_max_um=None, region_size_max_um=None):
        if self.p is None or self.p.poll() is not None:
            self.start()
        self.want = "DONE %s %s" % (d, tag)
        self.done.clear()
        vz = " 1" if vertex_zones else ""  # P10b-3 VERTEX-ZONE: the 9th token only when on (the job line of today else)
        if capped_cell_width:  # P10b-3 CAPPED-CELL-WIDTH: the 10th token only when on (after the 9th, written then)
            vz = " %d 1" % int(bool(vertex_zones))
        if row_law != "today" or vertex_ladder_um is not None or gap_field is not None:  # NL-R7: the 11th (the row law),
            vz = " %d %d %s %s" % (int(bool(vertex_zones)), int(bool(capped_cell_width)), row_law,  # 12th (the ladder's r)
                                   "NaN" if vertex_ladder_um is None else repr(float(vertex_ladder_um)))
        if gap_field is not None:  # NL-R12, R13: the 13th, the class's gap field ('fixed'; the check leg: its divisor)
            vz += " " + (gap_field if gap_field == "fixed" else repr(float(gap_field)))
        if z_interval_max_um is not None:  # P10BC-R85 (2): the 14th, the wall bound (um); every token before it written
            vz = " %d %d %s %s %s %r" % (int(bool(vertex_zones)), int(bool(capped_cell_width)), row_law,
                                         "NaN" if vertex_ladder_um is None else repr(float(vertex_ladder_um)),
                                         "NaN" if gap_field is None else gap_field if gap_field == "fixed" else
                                         repr(float(gap_field)), float(z_interval_max_um))
        if region_size_max_um is not None:  # P10BC-R100: the 15th, the cap ladder's rung (um), after the 14th
            if z_interval_max_um is None:
                raise ValueError("region_size_max_um needs z_interval_max_um (the 15th token follows the 14th)")
            vz += " %r" % float(region_size_max_um)
        self.p.stdin.write("%s %s %r %r %r %r %r %d%s\n" % ((d, tag) + tuple(numbers) + (recipe.VERTEX_COLUMN_Z_RATIO,
                                                                                 int(bool(gap_stations)), vz)))
        self.p.stdin.flush()
        ok = self.done.wait(timeout)
        died = self.p.poll() is not None
        if ok and not died:
            return "DONE"
        self.stop()
        return "WORKER-DIED" if died else "TIMEOUT"

    def stop(self):
        if self.p is not None:
            self.p.kill()
            self.p.wait()
        self.p = None


def sha16(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def join(d, tag, gmsh, z_interval_max_um=None):
    """a two-plane cut: the per-plane thick meshes -> thick-TAG.msh2 (+ .json) by devcut.join in its own process, with the
    pinned Gmsh the worker reported; returns the record (or the JOIN error). The process runs in the package's directory,
    so the model folder D is made absolute first (P10BC-R49: a relative folder failed). Z_INTERVAL_MAX_UM: the wall
    bound the plane meshes were made with (P10BC-R92: the join then splits its wall strips on z_m; None: as before)."""
    d = os.path.abspath(d)
    env = dict(os.environ, LD_LIBRARY_PATH=gmsh["GMSH_LIBPATH"], **SINGLE_THREAD)
    pkg = os.path.dirname(HERE)
    bound = [] if z_interval_max_um is None else [repr(float(z_interval_max_um))]
    r = subprocess.run([sys.executable, "-B", "-m", "devcut.join", gmsh["GMSH_LIB"], d, tag] + bound, cwd=pkg, env=env,
                       capture_output=True, text=True)
    path = os.path.join(d, "join-%s.json" % tag)
    if r.returncode != 0 or not os.path.exists(path):
        return {"ok": False, "error": ("join process rc %d: " % r.returncode + r.stderr)[-600:], "record": {}}
    with open(path) as f:
        return json.load(f)


def attempt(w, dev, d, tag, numbers, R, timeout=JOB_TIMEOUT_S, row_law="today", gap_field=None):
    """one attempt (the base or the retry): both legs meshed at NUMBERS (rule B11 in the thick leg where the tag is one of
    recipe.GAP_STATIONS_TAGS or the cut is of the junction-gap class, P10BC-R78; VERTEX-ZONE's zoned thick sets where the tag is recipe.VZONE_RETRY_TAG; CAPPED-CELL-WIDTH's
    keyword where it is recipe.CAPWIDTH_RETRY_TAG; ROW_LAW, NL-R7: 'nested' with the vertex ladder at this attempt's
    own r, the base level), a two-plane thick leg joined, the gates."""
    t0 = time.time()
    b11, vz, cw = tag in recipe.GAP_STATIONS_TAGS, tag == recipe.VZONE_RETRY_TAG, tag == recipe.CAPWIDTH_RETRY_TAG
    b11 = b11 or (gap_field is not None and recipe.JGAP_GAP_STATIONS)   # P10BC-R78: B11 on for the class (its levels inherit)
    kw = dict(({"vertex_zones": True} if vz else {}), **({"capped_cell_width": True} if cw else {}))  # none: today's call
    ladder = float(numbers[0]) if row_law == "nested" else None  # NL-R7: the ladder held at the base level (this r)
    if row_law != "today":
        kw.update(row_law=row_law, vertex_ladder_um=ladder)
    if gap_field is not None:  # NL-R12: the junction-gap class's gap field (devcut.recipe.JGAP_GAP_FIELD)
        kw.update(gap_field=gap_field)
    kw.update(z_interval_max_um=recipe.WALL_DZ_MAX_R * R)   # P10BC-R85 (2): the wall bound in every thick mesh
    if w.region_size_max_um is not None:  # P10BC-R100: the cap ladder's rung of this build (um)
        kw.update(region_size_max_um=w.region_size_max_um)
    st = w.job(d, tag, numbers, timeout, gap_stations=b11, **kw)
    rec = {"tag": tag, "recipe": list(numbers), "gap_stations": b11, "mesh_status": st,
           "mesh_wall_s": round(time.time() - t0, 2), "row_law": row_law, "vertex_ladder_um": ladder,
           "z_interval_max_um": kw["z_interval_max_um"]}
    if "region_size_max_um" in kw:
        rec["region_size_max_um"] = kw["region_size_max_um"]
    if gap_field is not None:
        rec["gap_field"] = gap_field
    if vz:
        rec["vertex_zones"] = True
    if cw:
        rec["capped_cell_width"] = True
    mp = os.path.join(d, "mesh-%s.json" % tag)
    if st == "DONE" and os.path.exists(mp):
        with open(mp) as f:
            rec["mesh"] = json.load(f)
        if rec["mesh"]["thick"].get("per_plane") and rec["mesh"]["thick"]["ok"]:
            rec["join"] = join(d, tag, w.gmsh, kw["z_interval_max_um"])
            rec["mesh"]["thick"]["ok"] = rec["join"]["ok"]
        for side in ("thick", "thin"):
            f = os.path.join(d, "%s-%s.msh2" % (side, tag))
            if os.path.exists(f):
                rec["mesh"][side]["sha16"] = sha16(f)
    t1 = time.time()
    if st != "DONE":  # MINOR-1: a job stopped by its timeout or a dead worker keeps its word (as build.level)
        rec["gates"] = {"pass": False, "failed": [st]}
    elif rec.get("join") and not rec["join"]["ok"]:
        rec["gates"] = {"pass": False, "failed": ["JOIN"]}
    else:
        try:
            g = gates.main(d, tag, dev, R)
            rec["gates"] = {"pass": g["pass"], "failed": g["failed"]}
        except Exception:  # noqa: BLE001  (recorded, never repaired)
            rec["gates"] = {"pass": False, "failed": ["GATE-ERROR"], "error": traceback.format_exc()[-600:]}
        if rec["gates"]["pass"] and "clip_json" in dev:   # P10BC-R43: the clip face re-tagged after a passing gate
            try:
                rec["clip"] = clip.apply(dev, d, tag)
                rec["mesh"]["thick"]["sha16"] = sha16(os.path.join(d, "thick-%s.msh2" % tag))
            except ValueError as e:  # CLIP-NO-FACE: recorded, never repaired
                rec["gates"] = {"pass": False, "failed": ["CLIP-NO-FACE"], "error": str(e)[-600:]}
        if gap_field is not None:  # JG-R15 / H2: the ray-independent count N2 of every B8 gap, beside G4
            rec["gap_counts"] = jgap.gap_counts(d, tag)
    rec["gate_wall_s"] = round(time.time() - t1, 2)
    return rec


def gapgrade_fires(d, tag, R):
    """P10b-3 fix (iv): P10c's class-bounded gapgrade trigger (devcut.jgap) read on the gate record of TAG (a corner
    level's own), with the cut's facts and thick set, as base_and_retry reads it on the base's record."""
    with open(os.path.join(d, "facts.json")) as f:
        facts = json.load(f)
    with open(os.path.join(d, "pset-thick.json")) as f:
        pset = json.load(f)
    with open(os.path.join(d, "gates-%s.json" % tag)) as f:
        g = json.load(f)
    return jgap.gapgrade_trigger(g, facts, pset, jgap.junction_gap_class(pset, R), R)


def base_and_retry(w, dev, d, R):
    """the base attempt and, by rule, THE ONE RETRY (4.4; P10c 5.3-5.4): the cut's junction-gap class (devcut.jgap), the
    gapgrade retry where the class-bounded trigger holds, else the half by 4.4; the record of the builders' batch
    (attempts, final, the passing tag) with the class, the trigger and the row law (NL-R7). A cut of the class takes its
    one recipe's gap field (NL-R12: devcut.recipe.JGAP_GAP_FIELD) in every attempt; a box below r refused GAP-BAND first."""
    t0 = time.time()
    with open(os.path.join(d, "facts.json")) as f:
        facts = json.load(f)
    with open(os.path.join(d, "pset-thick.json")) as f:
        pset = json.load(f)
    cls = jgap.junction_gap_class(pset, R)
    law = recipe.row_law(cls["class"])  # NL-R7 (the junction-gap class: today's rows, NL-R12)
    rec = {"start": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "facts": {k: v for k, v in facts.items() if k != "claim_pts"}, "junction_gap": cls, "row_law": law}
    gf = rec["gap_field"] = recipe.JGAP_GAP_FIELD if cls["class"] else None
    n0 = recipe.numbers(facts, "base")
    band = recipe.gap_band(pset.get("LocalSizes", []), n0[0]) if gf is not None else []
    if band:  # JG-R18: NOT-BUILT, MESH-GATE, chain word GAP-BAND, with the gap widths; nothing meshed
        rec.update(attempts=[{"tag": "base", "recipe": list(n0), "gap_band": band,
                              "gates": {"pass": False, "failed": ["GAP-BAND"]}}], final="FAIL", final_tag=None,
                   junction_gap_trigger=False, window_wall_s=round(time.time() - t0, 2))
        return rec
    r0 = attempt(w, dev, d, "base", n0, R, row_law=law, gap_field=gf)
    rec["attempts"] = [r0]
    trig = False
    if r0["gates"]["failed"] == ["G4"]:
        with open(os.path.join(d, "gates-base.json")) as f:
            trig = jgap.gapgrade_trigger(json.load(f), facts, pset, cls, R)
    rec["junction_gap_trigger"] = trig
    vzn = vzone.retry_zones(d, "base", R) if r0["gates"]["failed"] == ["G7"] else 0  # P10b-3 VERTEX-ZONE's trigger
    if vzn:
        rec["vertex_zones"] = vzn
    cw = r0["gates"]["failed"] == ["G1"] and capwidth.retry_fires(d, "base")  # P10b-3 CAPPED-CELL-WIDTH's trigger
    if cw:
        rec["capped_cell_width"] = True
    retry = recipe.retry_tag(r0["gates"]["failed"], trig, vzn > 0, cw)
    if r0["gates"]["pass"]:
        rec.update({"final": "PASS", "final_tag": "base"})
    elif retry is not None:
        r1 = attempt(w, dev, d, retry, recipe.numbers(facts, retry), R, row_law=law, gap_field=gf)
        rec["attempts"].append(r1)
        rec.update({"final": "PASS" if r1["gates"]["pass"] else "FAIL", "final_tag": retry if r1["gates"]["pass"] else None})
    else:
        rec.update({"final": "FAIL", "final_tag": None})
    rec["window_wall_s"] = round(time.time() - t0, 2)
    return rec
