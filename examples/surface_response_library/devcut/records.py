# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BUILD'S RECORDS (design note P10b+c 4.7, MINOR-1, MINOR-6; ported from the builders' mesh_model.keep_as_sha256,
mesh_manifest.py and rebuild.py): the stamps a byte-equal rebuild needs (one thread everywhere, the platform, the Python
and library versions against the package's lock file, the code version), the meshes kept as sha256 + bytes and removed
(DISK rule 3), THE MESH MANIFEST (one row a mesh: sha256, bytes, model, level, file, kind, recipe, code version) and THE
RECHECK (every recorded mesh rebuilt from the build record and compared byte for byte; a rebuild proof holds per platform)."""
import glob
import hashlib
import json
import os
import platform
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LOCK_FILE = os.path.join(os.path.dirname(HERE), "python-lock.txt")
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "JULIA_NUM_THREADS")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def write_json(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, default=float)


def keep_as_sha256(d, keep=False):
    """every mesh of DIR as [sha256, bytes], removed unless keep (the recipe is in the build record)."""
    rec = {}
    for f in sorted(glob.glob(os.path.join(d, "*.msh2"))):
        rec[os.path.basename(f)] = [sha256_file(f), os.path.getsize(f)]
        if not keep:
            os.remove(f)
    return rec


def code_version():
    """sha16 of the builder's code as it stands: devcut, the window mesher (and its Gmsh pin), the thin mesher, the lock."""
    ex = os.path.dirname(os.path.dirname(HERE))
    files = sorted(glob.glob(os.path.join(HERE, "*.py")) + [os.path.join(HERE, "mesher.jl"), LOCK_FILE,
                   os.path.join(ex, "surface_response_identification", "mesh_thin_window.jl")]
                   + [p for p in glob.glob(os.path.join(ex, "cpw3d_surface", "window_validation", "*.jl"))
                      if not os.path.basename(p).startswith("test_")])
    h = hashlib.sha256()
    for p in files:
        h.update(os.path.relpath(p, ex).encode() + sha256_file(p).encode())
    return h.hexdigest()[:16]


class GmshRefused(RuntimeError):
    """the mesh worker's Gmsh is not the lock file's gmsh (P10BC-R24): every byte-equality record rests on that one Gmsh."""


def lock_check(gmsh=None):
    """the running Python and library versions against the package's lock file (name==version a line); the mesh
    worker's Gmsh (GMSH_VERSION, its API version) is compared when given."""
    import numpy
    import scipy
    import shapely
    have = {"python": platform.python_version(), "numpy": numpy.__version__, "scipy": scipy.__version__,
            "shapely": shapely.__version__, "geos": shapely.geos_version_string}
    if gmsh is not None:
        have["gmsh"] = gmsh
    with open(LOCK_FILE) as f:
        want = dict(x.strip().split("==", 1) for x in f if x.strip() and not x.startswith("#"))
    return {"have": have, "lock": want, "differs": sorted(k for k in want if k in have and have[k] != want[k])}


def check_gmsh(gmsh):
    """refuses by name (GmshRefused) a mesh worker whose Gmsh differs from the lock file's or was not reported."""
    v = lock_check(gmsh)
    if gmsh is None or "gmsh" in v["differs"]:
        raise GmshRefused("GMSH: the mesh worker's Gmsh %s is not the lock file's gmsh==%s (%s); instantiate "
                          "examples/cpw3d_surface/window_validation (README)" % (gmsh, v["lock"].get("gmsh"), LOCK_FILE))
    return v


def os_release():
    try:
        with open("/etc/os-release") as f:
            kv = dict(x.rstrip("\n").split("=", 1) for x in f if "=" in x)
        return kv.get("PRETTY_NAME", "").strip('"')
    except OSError:
        return platform.platform()


def stamps():
    """what a byte-equal rebuild needs (4.7, MINOR-6): the thread variables (the worker and the join force 1), the
    platform, the versions against the lock file, the code version; the pinned Gmsh is added by the build."""
    return {"threads_env": {v: os.environ.get(v) for v in THREAD_VARIABLES}, "worker_threads": 1,
            "platform": {"machine": platform.machine(), "system": platform.system(), "os": os_release()},
            "versions": lock_check(), "code_version": code_version(), "python_executable": sys.executable}


MANIFEST_HEAD = ["sha256", "bytes", "model", "level", "file", "kind", "recipe [r, t, lc_fine, lc_far(, B11)]", "code_version"]


def recipes_of(b):
    """level tag -> the numbers it was meshed at (every attempt and level of a build record), + "B11" where rule B11 was on."""
    steps = ((b.get("base") or {}).get("attempts") or []) + b.get("levels", [])
    return {s["tag"]: (s.get("recipe") or []) + (["B11"] if s.get("gap_stations") else []) if s.get("recipe") is not None
            else None for s in steps}


def manifest_rows(b, model):
    """THE MESH MANIFEST's rows of one build record (MODEL a label of the model, e.g. its path under the build root)."""
    rec, rows = recipes_of(b), []
    for f, (h, size) in sorted((b.get("meshes") or {}).items()):
        kind, rest = f[:-5].split("-", 1)
        tag, plane = rest.split("-plane-") if "-plane-" in rest else (rest, "")
        rows.append([h, str(size), model, tag, f, kind + (" plane " + plane if plane else ""), json.dumps(rec.get(tag)),
                     b["stamps"]["code_version"]])
    return rows


def write_manifest(path, rows):
    with open(path, "w") as f:
        f.write("\n".join("\t".join(r) for r in [MANIFEST_HEAD] + rows) + "\n")


def job_keywords(step, cure_r_um=None):
    """the worker's keywords of one step of the build record, as mesh.attempt and build.level called the worker and record
    them: P10b-3's vertex zones and capped cell width (when on), NL-R7's row law with its vertex ladder (when not today's),
    NL-R12's gap field and the gap check leg's divisor (when given); in the far recipe CURE_R_UM, the r of the attempt the
    step was made from (mesh.attempt: the cure's fold). The recheck re-makes a mesh at ALL its recorded numbers (the row law changes every
    mesh of the rebuild: a recheck at today's law differs on every nested mesh)."""
    kw = {k: True for k in ("vertex_zones", "capped_cell_width") if step.get(k)}
    if step.get("row_law", "today") != "today":
        kw.update(row_law=step["row_law"], vertex_ladder_um=step.get("vertex_ladder_um"))
    if step.get("gap_field") is not None:
        kw.update(gap_field=step["gap_field"])
    if step.get("z_interval_max_um") is not None:   # P10BC-R85 (2): the wall bound the step was meshed with
        kw.update(z_interval_max_um=step["z_interval_max_um"])
    if step.get("region_size_max_um") is not None:   # P10BC-R100: the cap ladder's rung the step was meshed with
        kw.update(region_size_max_um=step["region_size_max_um"])
    if step.get("wall_end_extent_um") is not None:   # BF-R11, R14: the retry's wall-end bound the step was meshed with
        kw.update(wall_end_extent_um=step["wall_end_extent_um"])
    if step.get("far_form") is not None:   # the far recipe: the form and the cure's ends the step was meshed with
        kw.update(far_form=step["far_form"], cure_ends=step.get("cure_ends"),
                  **({"cure_r_um": cure_r_um} if cure_r_um is not None else {}))
    return kw


def recheck(mdir, keep=False):
    """THE RECHECK: every mesh of the build record rebuilt at its recorded numbers (each attempt and level that meshed)
    and compared with the recorded sha256 byte for byte -> MODEL_DIR/recheck.json."""
    from . import mesh
    t0 = time.time()
    with open(os.path.join(mdir, "build.json")) as f:
        b = json.load(f)
    d = os.path.join(mdir, "mesh", "w0000")
    steps = (b.get("base") or {}).get("attempts", []) + b.get("levels", []) + [g for g in [b.get("gap_check")] if g] + [
        g for g in [b.get("far_check")] if g and g.get("gates")]   # the far check's mesh (none where it made no leg)
    attempt_r = {a["tag"]: a["recipe"][0] for a in (b.get("base") or {}).get("attempts", [])}   # a level's fold r: its attempt's
    sel = [(s["tag"], s["recipe"], s.get("gap_stations", False),
            job_keywords(s, attempt_r.get(s.get("from_tag"), s["recipe"][0]))) for s in steps
           if s.get("mesh_status") == "DONE"]
    levels = {L["tag"] for L in steps[len((b.get("base") or {}).get("attempts", [])):]}   # NL-R13: the steps after the
    # attempts (the levels, the gap check leg, the far check's mesh): no thin kept
    clipped = {s["tag"] for s in steps if s.get("clip")}   # P10BC-R43: the thick meshes the build re-tagged
    if clipped:
        import numpy as np
        from . import clip
        with np.load(os.path.join(mdir, "device.npz")) as z:
            cdev = {"clip_json": z["clip_json"]}
    w = mesh.Worker(open(os.path.join(d, "recheck-worker.log"), "a", buffering=1))
    rec = {"model": os.path.abspath(mdir), "jobs": []}
    decided = {}   # BF-R5 (MINOR-4): tag -> the words of a first way refused HERE (valid at the build; Netgen varies)
    for tag, r, b11, kw in sel:
        s = w.job(d, tag, tuple(r), mesh.JOB_TIMEOUT_S, gap_stations=b11, **kw)
        m = json.load(open(os.path.join(d, "mesh-%s.json" % tag))) if s == "DONE" else {}
        if m.get("thick", {}).get("per_plane") and m["thick"].get("ok"):
            try:   # R92; R185 (1); a seed-built model's joins at its seed
                mesh.join(d, tag, w.gmsh, kw.get("z_interval_max_um"), front="front_decided_by" in b,
                          seed=(b.get("seed_decided_by") or {}).get("seed"))
            except mesh.FrontDecided as e:   # (no seed left in a recheck: a seed way's crash is its JOIN-FAULT)
                decided[tag] = "%s %s" % (e, e.decision)
        if tag in clipped and s == "DONE":
            clip.apply(cdev, d, tag)
        if tag in levels and os.path.exists(os.path.join(d, "thin-%s.msh2" % tag)):
            os.remove(os.path.join(d, "thin-%s.msh2" % tag))  # a level's thin mesh is not kept (as the build)
        rec["jobs"].append({"tag": tag, "recipe": r, "gap_stations": b11, "keywords": kw, "status": s})
    w.stop()
    names = {"%s-%s%s.msh2" % (p, t, x) for t, *_ in sel for p in ("thick", "thin") for x in ("", "-plane-L1", "-plane-L2")}
    want = {f: v[0] for f, v in b["meshes"].items() if f in names}
    got = {f: v[0] for f, v in keep_as_sha256(d, keep).items()}
    rec.update(equal=sorted(f for f in want if got.get(f) == want[f]), differ=sorted(f for f in want if f in got and got[f] != want[f]),
               missing=sorted(f for f in want if f not in got), wall_s=round(time.time() - t0, 2))
    for tag, words in decided.items():   # its joined mesh was not made again: it differs, with the words
        f = "thick-%s.msh2" % tag
        if f in want:
            rec["equal"], rec["missing"] = [x for x in rec["equal"] if x != f], [x for x in rec["missing"] if x != f]
            rec["differ"] = sorted(set(rec["differ"]) | {f})
    if decided:
        rec["front_decided"] = decided
    rec["byte_equal"] = not rec["differ"] and not rec["missing"]
    write_json(os.path.join(mdir, "recheck.json"), rec)
    return rec
