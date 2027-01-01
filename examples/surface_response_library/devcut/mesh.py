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
import re
import signal
import subprocess
import sys
import threading
import time
import traceback

from . import capwidth, clip, gates, jgap, recipe, records, split_planes, vzone
from .join import CAVITY_MARK, FRONT_FLAG, SEED_FLAG

HERE = os.path.dirname(os.path.abspath(__file__))
WINDOW_MESHER = os.path.normpath(os.path.join(HERE, "..", "..", "cpw3d_surface", "window_validation"))
# THE WORKER FROM ITS COMPILED IMAGE (mesher_image.jl: the package DevcutMeshWorker of WINDOW_MESHER's project, mesher.jl
# compiled with its workload): its MESHER_IMAGE line names each file of the image and its sha256 then; one that differs from
# the file on disk, or another Julia, is refused by name (MESHER-IMAGE-STALE); no such line: MESHER-IMAGE-ABSENT
MESHER_LAUNCHER = os.path.join(HERE, "mesher_image.jl")
EXAMPLES = os.path.normpath(os.path.join(HERE, "..", ".."))


class MesherImageRefused(RuntimeError):
    pass


def check_image(line):
    """the worker's MESHER_IMAGE LINE against the files on disk (paths under EXAMPLES): None, or MesherImageRefused."""
    if not line:
        raise MesherImageRefused("MESHER-IMAGE-ABSENT: the worker printed no MESHER_IMAGE line")
    words = dict(w.split("=", 1) for w in line.split()[1:])
    if words.pop("julia", None) != words.pop("now", ""):
        raise MesherImageRefused("MESHER-IMAGE-STALE: the image's Julia is not this process's (%s)" % line[:200])
    for f, h in sorted(words.items()):
        p = os.path.join(EXAMPLES, f)
        now = hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.isfile(p) else "absent"
        if now != h:
            raise MesherImageRefused("MESHER-IMAGE-STALE: %s: the image's sha256 %s, the file's %s" % (f, h[:16], now[:16]))
    if not words:
        raise MesherImageRefused("MESHER-IMAGE-STALE: the image names no file")
# THE WINDOW MESHER'S OWN COLUMN LAW AT A CHAIN NODE (structured_band.jl; the builders pass no fan_turn_angle_deg), read by
# devcut.window.first_row_nodes (BF-R22 (2)); not the cut's numbers: test_wall_row_retry reads them from the mesher's source
MESHER_FAN_TURN_DEG = 90.0  # DEFAULT_FAN_TURN_ANGLE_DEG
MESHER_FAN_TURN_TOLERANCE_DEG = 1.0e-6  # FAN_TURN_TOLERANCE_DEG
MESHER_FAN_COLUMNS = 7  # FAN_COLUMNS
SINGLE_THREAD = {"OMP_NUM_THREADS": "1", "JULIA_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
JOB_TIMEOUT_S = 1100.0  # a mesh job longer than this is stopped: class TIMEOUT
# P10BC-R165 (2): WHAT A FAILURE TEXT OF A MESH OR JOIN RECORD IS. The mesher (devcut/mesher.jl run_one) records a failed
# leg's exception as sprint(showerror, e): Gmsh's errors and the mesher's own refusals (error(...), an ErrorException)
# print their message alone, every other Julia exception its type first. A leg's text is the geometry's (the mesher's own
# report that it could not mesh it) unless MESHER_FAULT_TYPE matches a plane's part of it or RESOURCE_TEXT matches it.
MESHER_FAULT_TYPE = re.compile(r"(?:^|; )(?:L\d+: )?(?:[A-Z][\w.]*(?:Error|Exception)\b|DimensionMismatch\b)")
RESOURCE_TEXT = re.compile(r"out ?of ?memory|bad_alloc|cannot allocate memory|no space left on device|read-only file system|"
                           r"permission denied", re.IGNORECASE)
JOIN_OWN_ERRORS = ("JoinError(", "Exception(")   # the join's record: repr of its checks' JoinError or Gmsh's Exception
CAVITY_INVALID = "CavityInvalid("   # BF-R1: the record of a first way whose cavity mesh failed the join's checks
DELAUNAY_REFUSED = "DelaunayRefused("   # BF-R5 (MINOR-3): the record of a first way whose Delaunay refused its boundary
# P10BC-R181: the one death of the join's child that, twice on the same inputs in two fresh processes, is the geometry's
# (Gmsh 4.15.2's Netgen optimizer dies on some cavities' zero-volume slivers); R185: only where both deaths left the cavity
# mark, and then the model's every join is by the front (FrontDecided)
JOIN_CRASH_RC = -signal.SIGSEGV
# THE SEED WAY'S SEEDS, in this order: the next two after Gmsh's default Mesh.RandomSeed (1); no other basis. ITS RULE: a
# build is never given another seed after any check or gate of it has failed; a seed re-makes only a build whose every
# failure was a crash of the cavity mesher (Worker.gated; devcut.build.seed_way_open)
SEED_WAY_SEEDS = (2, 3)


class SeedDecided(Exception):
    """THE SEED WAY, A THIRD MODEL-WIDE WAY: a join child of the model's front build (or of its build at a
    seed) died by SIGSEGV inside the cavity's volume mesh generation (it left the cavity mark): the model is to be built
    once more with EVERY join by the first way at the seed NEXT_SEED. Raised by join ONLY after such a crash and only
    while the build holds a seed (Worker.join_next_seeds): a build is never given another seed after any check or gate
    of it has failed (Worker.gated; that would be fishing for a pass). Decided by devcut.build.build_at_depth (DECISION:
    the tag, the way that crashed, its seed, the code)."""

    def __init__(self, tag, way, seed, rc, next_seed):
        super().__init__("the join of %s by the %s died by SIGSEGV in the cavity's mesher: every join by the first way at "
                         "seed %d" % (tag, way, next_seed))
        self.decision = {"tag": tag, "join_way": way, "join_seed": seed, "rc": rc, "cavity_mark": True}
        self.next_seed = next_seed


class FrontDecided(Exception):
    """P10BC-R185 (1), ONE WAY A MODEL: the first way's join child of a level died by SIGSEGV twice, both inside the cavity's
    volume mesh generation (both left the cavity mark), or (BF-R1) its cavity mesh failed the join's own checks (INVALID:
    the child's error, join.CavityInvalid), or (BF-R5) its Delaunay refused the boundary recovery (REFUSED: the child's
    error, join.DelaunayRefused): the model's EVERY level is to be joined by the front. Raised by join to
    devcut.build.build_at_depth, the one place that decides (DECISION: the level's tag and its children's codes, and
    first_way_invalid or first_way_delaunay_refusal where the mesh decided)."""

    def __init__(self, tag, rcs, marks, invalid=None, refused=None):
        super().__init__("the join of %s %s: every join by the front" % (
            tag, "made a cavity mesh the join's checks refuse" if invalid is not None else
            "met Delaunay's refusal of its boundary recovery" if refused is not None else
            "died by SIGSEGV in the cavity's mesher twice"))
        self.decision = {"tag": tag, "first_way_rc": list(rcs), "first_way_cavity_mark": list(marks)}
        if invalid is not None:
            self.decision["first_way_invalid"] = invalid
        if refused is not None:
            self.decision["first_way_delaunay_refusal"] = refused


class Worker:
    def __init__(self, log, region_size_max_um=None, join_front=False, wall_end_extent_um=None, far=None, join_seed=None,
                 join_next_seeds=()):
        """REGION_SIZE_MAX_UM (P10BC-R100): the cap ladder's rung of the build this worker meshes (um): mesh.attempt and
        build.level give it to every job (the 15th token, the region's plan size max); None: no 15th token, today's line.
        JOIN_FRONT (P10BC-R185 (1)): every join of the build this worker meshes is by the front (join's FRONT).
        WALL_END_EXTENT_UM (BF-R11, R14): the wall-end bound of the build's retry (um), the 16th token of every thick job;
        None: no 16th token, today's line. FAR (the far recipe): {"recipe", "ends": MODEL/slot-ends.json,
        "form"}: the 17th and 18th tokens of every job (far_form; the cure's ends); None: today's recipe, today's lines.
        JOIN_SEED: every join of the build is by the seed way at that seed (join's SEED); JOIN_NEXT_SEEDS: the
        seeds left after a marked crash of this build's front or seed way (join's NEXT_SEEDS; (): JOIN-FAULT as before),
        taken away at the build's first failure (gated). FIRST_FAILURE: the tag of the build's first attempt, level or leg
        that did not pass (None: none yet)."""
        self.log, self.p, self.gmsh = log, None, {}
        self.region_size_max_um, self.join_front = region_size_max_um, join_front
        self.join_seed, self.join_next_seeds, self.first_failure = join_seed, tuple(join_next_seeds), None
        self.wall_end_extent_um, self.far = wall_end_extent_um, far

    def gated(self, tag, gates):
        """THE SEED WAY'S RULE: a build is never given another seed after any check or gate of it has failed. An attempt, a
        level or a leg of this build that did not pass (GATES: its record's; a failed join check, the mesher's failure, a
        fault or a gate alike) takes the build's seeds away (a later marked crash: JOIN-FAULT as before); the first such
        tag is the build's FIRST_FAILURE."""
        if not gates["pass"]:
            self.join_next_seeds = ()
            self.first_failure = tag if self.first_failure is None else self.first_failure

    def start(self):
        env = dict(os.environ, **SINGLE_THREAD)
        env.pop("LD_LIBRARY_PATH", None)  # the pinned Gmsh's library path is the join's only
        self.done, self.want, self.gmsh, self.seen, self.image_line = threading.Event(), "READY", {}, False, None
        self.p = subprocess.Popen(["julia", "--project=" + WINDOW_MESHER, MESHER_LAUNCHER],
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                  bufsize=1, env=env)
        threading.Thread(target=self._read, args=(self.p, self.done), daemon=True).start()
        if not (self.done.wait(900) and self.seen):   # P10BC-R165 (2): its own READY line, never the end of its output
            raise RuntimeError("the mesh worker did not start (log: %s)" % getattr(self.log, "name", "?"))
        try:
            records.check_gmsh(self.gmsh.get("GMSH_VERSION"))  # P10BC-R24: another Gmsh is refused by name
            check_image(self.image_line)  # a stale compiled image is refused by name
        except (records.GmshRefused, MesherImageRefused):
            self.stop()
            raise

    def _read(self, p, done):
        """the output of the worker process P: its event DONE set at the line awaited (seen: the worker's own record of the
        job) or at the end of its output (the process has ended: never seen); a process stopped before leaves no word."""
        for line in p.stdout:
            self.log.write(line)
            k, _, v = line.rstrip("\n").partition(" ")
            if k in ("GMSH_LIB", "GMSH_LIBPATH", "GMSH_VERSION", "GMSH_JLL"):
                self.gmsh[k] = v
            if k == "MESHER_IMAGE":
                self.image_line = line.rstrip("\n")
            if done is self.done and self.want and line.strip() == self.want:
                self.seen = True
                done.set()
        done.set()

    def job(self, d, tag, numbers, timeout, gap_stations=False, vertex_zones=False, capped_cell_width=False,
            row_law="today", vertex_ladder_um=None, gap_field=None, z_interval_max_um=None, region_size_max_um=None,
            wall_end_extent_um=None, far_form=None, cure_ends=None, cure_r_um=None):
        if self.p is None or self.p.poll() is not None:
            self.start()
        self.want, self.seen = "DONE %s %s" % (d, tag), False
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
        if wall_end_extent_um is not None:  # BF-R11, R14: the 16th, the retry's wall-end bound (um), after the 15th
            if region_size_max_um is None:
                raise ValueError("wall_end_extent_um needs region_size_max_um (the 16th token follows the 15th)")
            vz += " %r" % float(wall_end_extent_um)
        if far_form is not None:   # the far recipe: the 17th (the far form) and 18th (the cure's ends) after every token
            if z_interval_max_um is None:
                raise ValueError("the far recipe's tokens need z_interval_max_um (the 17th follows the 14th to 16th)")
            vz += "" if region_size_max_um is not None else " NaN"
            vz += "" if wall_end_extent_um is not None else " NaN"
            vz += " %s %s" % (far_form, cure_ends or "-")
            ladder = float(numbers[0]) if vertex_ladder_um is None else float(vertex_ladder_um)   # the mesher's ladder r
            if cure_r_um is not None and float(cure_r_um) != ladder:   # the 19th: the attempt's r for the cure's fold,
                vz += " %r" % float(cure_r_um)                         # only where it is not the ladder's (one answer)
        self.p.stdin.write("%s %s %r %r %r %r %r %d%s\n" % ((d, tag) + tuple(numbers) + (recipe.VERTEX_COLUMN_Z_RATIO,
                                                                                 int(bool(gap_stations)), vz)))
        self.p.stdin.flush()
        ok = self.done.wait(timeout)
        if ok and self.seen:   # the worker's own DONE line (its mesh record is written before it)
            return "DONE"
        self.stop()            # P10BC-R165 (2): an output ended without its DONE line is a dead worker, never DONE
        return "WORKER-DIED" if ok else "TIMEOUT"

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


def failed_legs(m):
    """the legs the mesher's own record M (mesh-TAG.json) reports failed: {side: its error text}."""
    return {s: str(m[s].get("error")) for s in ("thick", "thin") if not m[s].get("ok")}


def lost_legs(d, tag, m):
    """where the mesher's own record M reports every leg ok (the thick one after its join): the legs whose mesh
    D/<leg>-TAG.msh2 is absent. A mesh lost after the mesher's ok record is the fault MESH-LOST (P10BC-R169b), never read
    by the gates as NO-MESH; a failed leg keeps its own word (NO-MESH on its record twice; the sweep's depth text)."""
    legs = ("thick", "thin")
    if not all(m[s].get("ok") for s in legs):
        return []
    return [s for s in legs if not os.path.exists(os.path.join(d, "%s-%s.msh2" % (s, tag)))]


def mesher_record(w, job, d, tag):
    """THE MESHER'S OWN RECORD OF A MESH JOB (P10BC-R165 (2)): JOB() runs it on the worker W; (status, the record or None,
    the repeat's record or None). A DONE without D/mesh-TAG.json is WORKER-DIED; a failed leg's fault text MESHER-FAULT;
    the sweep's depth refusal (recipe.SWEEP_DEPTH_REFUSAL: the depth ladder walks it) stands as recorded; any other failed
    leg (the mesher's own report on the geometry) is run ONCE MORE in a fresh worker process: the same legs with the same
    texts again stand (the gates then read no mesh: NO-MESH); anything else is a fault (its word, or MESH-UNREPEATED)."""
    mp = os.path.join(d, "mesh-%s.json" % tag)

    def run():
        st = job()
        if st != "DONE" or not os.path.exists(mp):
            return ("WORKER-DIED" if st == "DONE" else st), None, {}
        with open(mp) as f:
            m = json.load(f)
        fl = failed_legs(m)
        bad = any(MESHER_FAULT_TYPE.search(t) or RESOURCE_TEXT.search(t) for t in fl.values())
        return ("MESHER-FAULT" if bad else "DONE"), m, fl

    st, m, first = run()
    if st != "DONE" or not first or recipe.SWEEP_DEPTH_REFUSAL in first.get("thick", ""):
        return st, m, None
    w.stop()                                         # the repeat ONCE, in a fresh worker process
    st, m, again = run()
    rep = {"first": first, "second": again if st == "DONE" else st}
    return ("MESH-UNREPEATED" if st == "DONE" and again != first else st), m, rep


def join_child(d, tag, gmsh, bound, front_first=False, seed=None):
    """one join child in a FRESH process: python -B -m devcut.join in the package's directory, with the pinned Gmsh the
    worker reported (its libraries alone on LD_LIBRARY_PATH), single-threaded; FRONT_FIRST: the second way's token; SEED:
    the seed way's token SEED_FLAG=SEED.
    P10BC-R185 (3): the record, the joined mesh and its manifest of an earlier child (or attempt) of TAG and the cavity
    mark are removed first: what the parent reads after it is this child's alone."""
    for f in ("join-%s.json", "thick-%s.msh2", "thick-%s.json", CAVITY_MARK):
        if os.path.exists(os.path.join(d, f % tag)):
            os.remove(os.path.join(d, f % tag))
    env = dict(os.environ, LD_LIBRARY_PATH=gmsh["GMSH_LIBPATH"], **SINGLE_THREAD)
    return subprocess.run([sys.executable, "-B", "-m", "devcut.join", gmsh["GMSH_LIB"], d, tag] + bound +
                          ([FRONT_FLAG] if front_first else []) + (["%s=%d" % (SEED_FLAG, seed)] if seed is not None else []),
                          cwd=os.path.dirname(HERE), env=env, capture_output=True,
                          text=True)


def join(d, tag, gmsh, z_interval_max_um=None, front=False, seed=None, next_seeds=()):
    """a two-plane cut: the per-plane thick meshes -> thick-TAG.msh2 (+ .json) by devcut.join in its own process, with the
    pinned Gmsh the worker reported; returns the record (or the JOIN error; the word JOIN-FAULT where the join's process
    failed: P10BC-R165 (2)). The process runs in the package's directory,
    so the model folder D is made absolute first (P10BC-R49: a relative folder failed). Z_INTERVAL_MAX_UM: the wall
    bound the plane meshes were made with (P10BC-R92: the join then splits its wall strips on z_m; None: as before).
    P10BC-R181 AS R185 RULES IT: a child that dies by SIGSEGV is run once more in a fresh process (a crash once may be the
    host); when BOTH deaths were SIGSEGV inside the cavity's volume mesh generation (both left join.CAVITY_MARK), the
    geometry crashes the cavity's mesher: FrontDecided is raised (ONE WAY A MODEL: the model's every join by the front,
    decided by devcut.build.build_at_depth). One SIGSEGV then a clean first way: the first way's mesh. Two SIGSEGV of which
    one left no mark, any other end of the repeat, every other death: JOIN-FAULT (a join after a SIGSEGV is never a
    stored JOIN). FRONT (R185 (1); the build's Worker.join_front): one fresh child, the cavity by the front from the start
    (FRONT_FLAG); any end but its join is JOIN-FAULT. The record says so: join_way ('first' | 'front'), first_way_rc and
    first_way_cavity_mark (each first-way child's return code and whether it left the mark). SEED (the
    build's Worker.join_seed): one fresh child, the cavity by the first way at Gmsh's RandomSeed SEED, every other end as
    the front's. NEXT_SEEDS (Worker.join_next_seeds): where the front's or the seed way's child dies by SIGSEGV leaving the
    mark and a seed is left, SeedDecided names the first (the model built again at it); none left: JOIN-FAULT as before.
    join_seed (None: none set, Gmsh's default) and, for the seed way ('first-seed'), seed_way_rc are stamped too."""
    one = front or seed is not None   # one fresh child of the model's decided way: the front's or the seed way's
    d = os.path.abspath(d)
    bound = [] if z_interval_max_um is None else [repr(float(z_interval_max_um))]
    path, mark, rcs, marks = os.path.join(d, "join-%s.json" % tag), os.path.join(d, CAVITY_MARK % tag), [], []
    while not one and len(rcs) < 2 and (not rcs or rcs[-1] == JOIN_CRASH_RC):
        r = join_child(d, tag, gmsh, bound)
        rcs.append(r.returncode)
        marks.append(r.returncode == JOIN_CRASH_RC and os.path.exists(mark))
    if marks == [True, True]:
        raise FrontDecided(tag, rcs, marks)
    if one:
        r = join_child(d, tag, gmsh, bound, front_first=seed is None, seed=seed)
        if r.returncode == JOIN_CRASH_RC and os.path.exists(mark) and next_seeds:   # a marked crash alone
            raise SeedDecided(tag, "front" if seed is None else "first-seed", seed, r.returncode, next_seeds[0])
    stamp = {"join_way": "first-seed" if seed is not None else "front" if front else "first", "join_seed": seed,
             "first_way_rc": rcs, "first_way_cavity_mark": marks}
    if seed is not None:   # the seed way's one child
        stamp["seed_way_rc"] = [r.returncode]
    if r.returncode != 0 or not os.path.exists(path):   # P10BC-R165 (2): the join PROCESS failed: a fault, never JOIN
        return dict({"ok": False, "word": "JOIN-FAULT", "error": ("join process rc %d: " % r.returncode + r.stderr)[-600:],
                     "record": {}}, **stamp)
    with open(path) as f:
        rec = json.load(f)
    err = str(rec.get("error"))
    if not one and rcs == [0] and not rec["ok"] and err.startswith(CAVITY_INVALID):   # BF-R1: ONE WAY A MODEL
        raise FrontDecided(tag, rcs, marks, invalid=err[:300])
    if not one and rcs == [0] and not rec["ok"] and err.startswith(DELAUNAY_REFUSED):   # BF-R5: the same
        raise FrontDecided(tag, rcs, marks, refused=err[:300])
    if not rec["ok"] and (one or len(rcs) > 1 or not err.startswith(JOIN_OWN_ERRORS) or RESOURCE_TEXT.search(err)):
        rec["word"] = "JOIN-FAULT"   # the process's own exception (memory, a file, its code), or a refusal after a SIGSEGV
    rec.update(stamp)
    return rec


def far_job_keywords(w):
    """the far recipe's keywords of every job of worker W (Worker.job's 17th to 19th tokens): the cut's far form, the
    cure's ends and the r of the attempt the job's level is made from (attempt sets it: the cure's fold is read with it at
    every level). A form not decided (base_and_retry decides it before the base attempt) is refused: never today's mesh."""
    if w.far.get("form") not in recipe.FAR_FORMS:
        raise ValueError("the far recipe's form %r is none of %s" % (w.far.get("form"), ", ".join(recipe.FAR_FORMS)))
    return dict({"far_form": w.far["form"], "cure_ends": w.far["ends"]},
                **({"cure_r_um": w.far["cure_r_um"]} if "cure_r_um" in w.far else {}))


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
    if w.wall_end_extent_um is not None:  # BF-R11, R14: the retry's wall-end bound (um)
        kw.update(wall_end_extent_um=w.wall_end_extent_um)
    if w.far is not None:   # the far recipe: its form and the cure's ends in every job (Worker.job's 17th, 18th tokens)
        w.far["cure_r_um"] = float(numbers[0])   # the cure's fold at every level made from this attempt: by its r
        kw.update(far_job_keywords(w))
    st, m, rep = mesher_record(w, lambda: w.job(d, tag, numbers, timeout, gap_stations=b11, **kw), d, tag)
    rec = {"tag": tag, "recipe": list(numbers), "gap_stations": b11, "mesh_status": st,
           "mesh_wall_s": round(time.time() - t0, 2), "row_law": row_law, "vertex_ladder_um": ladder,
           "z_interval_max_um": kw["z_interval_max_um"]}
    if "region_size_max_um" in kw:
        rec["region_size_max_um"] = kw["region_size_max_um"]
    if "wall_end_extent_um" in kw:
        rec["wall_end_extent_um"] = kw["wall_end_extent_um"]
    if "far_form" in kw:   # the far recipe (the recheck re-makes the step with them: records.job_keywords)
        rec.update(far_form=kw["far_form"], cure_ends=kw["cure_ends"])
    if gap_field is not None:
        rec["gap_field"] = gap_field
    if vz:
        rec["vertex_zones"] = True
    if cw:
        rec["capped_cell_width"] = True
    if rep is not None:   # P10BC-R165 (2): the mesher's failure on the geometry and its one repeat
        rec["mesh_repeat"] = rep
    if st == "DONE":     # the mesher's own record (a DONE without it is WORKER-DIED: mesher_record)
        rec["mesh"] = m
        if rec["mesh"]["thick"].get("per_plane") and rec["mesh"]["thick"]["ok"]:
            rec["join"] = join(d, tag, w.gmsh, kw["z_interval_max_um"], front=w.join_front, seed=w.join_seed,
                               next_seeds=w.join_next_seeds)   # R185 (1): the model's way (the seed way's too)
            rec["mesh"]["thick"]["ok"] = rec["join"]["ok"]
        for side in ("thick", "thin"):
            f = os.path.join(d, "%s-%s.msh2" % (side, tag))
            if os.path.exists(f):
                rec["mesh"][side]["sha16"] = sha16(f)
    t1 = time.time()
    lost = lost_legs(d, tag, rec["mesh"]) if st == "DONE" else []   # P10BC-R169b: never gated, a fault
    if st != "DONE":  # MINOR-1: a timeout, a dead worker or a mesher's fault keeps its word (as build.level)
        rec["gates"] = {"pass": False, "failed": [st]}
    elif rec.get("join") and not rec["join"]["ok"]:
        rec["gates"] = {"pass": False, "failed": [rec["join"].get("word", "JOIN")]}   # JOIN-FAULT: the join's process
    elif lost:
        rec["gates"] = {"pass": False, "failed": ["MESH-LOST"], "lost": lost}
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
            except clip.ClipNoFace as e:  # CLIP-NO-FACE: recorded, never repaired (another exception: a fault, R165 (2))
                rec["gates"] = {"pass": False, "failed": ["CLIP-NO-FACE"], "error": str(e)[-600:]}
        if gap_field is not None and rec["mesh"]["thick"]["ok"]:  # JG-R15 / H2: the ray-independent count N2 of every
            rec["gap_counts"] = jgap.gap_counts(d, tag)   # B8 gap, beside G4; BF-R12: on a thick mesh the mesher's record holds
    rec["gate_wall_s"] = round(time.time() - t1, 2)
    w.gated(tag, rec["gates"])   # the seed way's rule: a failed attempt takes the build's seeds away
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


def base_and_retry(w, dev, d, R, retry=True):
    """the base attempt and, by rule, THE ONE RETRY (4.4; P10c 5.3-5.4): the cut's junction-gap class (devcut.jgap), the
    gapgrade retry where the class-bounded trigger holds, else the half by 4.4; the record of the builders' batch
    (attempts, final, the passing tag) with the class, the trigger and the row law (NL-R7). A cut of the class takes its
    one recipe's gap field (NL-R12: devcut.recipe.JGAP_GAP_FIELD) in every attempt; a box below r refused GAP-BAND first.
    RETRY False (the far form's first try, devcut.build.far_first_try): the base alone; a failing base reads no trigger."""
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
    if w.far is not None:   # the far recipe: THE CUT'S FAR FORM, from data read before the base attempt (one function)
        holds = bool(split_planes.plane_sets(pset))   # a faced plane with an edge in the box: its own plan mesh
        if w.far.get("form") is None:   # not forced (the net forces FAR_TODAY)
            w.far["form"] = recipe.far_form(cls["class"], holds)
        rec["far"] = {"form": w.far["form"], "holds_facing_sheet": holds}
    n0 = recipe.numbers(facts, "base")
    band = recipe.gap_band(pset.get("LocalSizes", []), n0[0]) if gf is not None else []
    if band:  # JG-R18: NOT-BUILT, MESH-GATE, chain word GAP-BAND, with the gap widths; nothing meshed
        rec.update(attempts=[{"tag": "base", "recipe": list(n0), "gap_band": band,
                              "gates": {"pass": False, "failed": ["GAP-BAND"]}}], final="FAIL", final_tag=None,
                   junction_gap_trigger=False, window_wall_s=round(time.time() - t0, 2))
        return rec
    r0 = attempt(w, dev, d, "base", n0, R, row_law=law, gap_field=gf)
    rec["attempts"] = [r0]
    if not (retry or r0["gates"]["pass"]):   # the first try: no retry by rule, no trigger read
        rec.update(junction_gap_trigger=False, final="FAIL", final_tag=None, window_wall_s=round(time.time() - t0, 2))
        return rec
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
