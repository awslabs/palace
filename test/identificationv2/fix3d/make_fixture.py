#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE GENERATOR OF THE FIXTURE FIX3D-A (a synthetic device whose plan serves stored 3D models): the device's mesh, the product's PreflightOnly,
the plan of its 3D models and of its sections, the builders' steps of each model at the TEST RECIPE
(fixture_recipe.py), the legs, the entries, the index and MANIFEST.tsv, into test/data/identificationv2/fix3d.

    python3 make_fixture.py STEP WORK        (one step; WORK a scratch directory; README.md gives the order)
    make_fixture.sh WORK                     (every step in order: THE ONE COMMAND)

Each step reads only what the steps before it wrote under WORK, refuses an output that exists, and appends one row to
WORK/steps.tsv (step, wall seconds, the largest resident size of the step's process and of its children in MB).
Environment: PALACE (the palace launcher script of a build of this tree), LAUNCH (an MPI launch form up to the rank
count, e.g. 'plaunch -np'), NP (ranks, default 4), JULIA (default julia), SPR_HARNESS (the run harness's directory: the
index writer, INTERIM: the one writer is to move into the builders)."""
import glob
import hashlib
import json
import os
import resource
import shlex
import shutil
import subprocess
import sys
import time

import fixture_recipe as FR

HERE = FR.HERE
ROOT = FR.ROOT
DATA = os.path.join(ROOT, "test", "data", "identificationv2", "fix3d")
SPEC = os.path.join(HERE, "spec.txt")
LAYOUT = "fix3d-a"
SET = "fix3d"
R_UM = 1.9           # the matching radius of record (EdgeDistances)
T_R = 0.02           # the matching tolerance of record
NOT_BUILT_SERIAL = 1   # the NOT-BUILT window's serial (its only build)
SINGLE = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "JULIA_NUM_THREADS": "1"}


class Refused(Exception):
    """a step's input missing or an output already there (the step writes nothing)."""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_json(path, obj):
    with open(path + ".partial", "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write("\n")
    os.replace(path + ".partial", path)


def new(path):
    if os.path.lexists(path):
        raise Refused("EXISTS: %s (a step writes a new output; remove it to make it again)" % path)
    return path


def need(path):
    if not os.path.exists(path):
        raise Refused("MISSING: %s (an earlier step's output)" % path)
    return path


def run(cmd, cwd=None, env=None, log=None):
    """one command, single-threaded unless the caller's environment says otherwise; its output to LOG (or printed)."""
    e = dict(os.environ, **SINGLE)
    e.update(env or {})
    out = open(log, "w") if log else None
    try:
        rc = subprocess.call(cmd, cwd=cwd, env=e, stdout=out, stderr=subprocess.STDOUT if out else None)
    finally:
        if out:
            out.close()
    if rc != 0:
        raise Refused("RC %d: %s%s" % (rc, " ".join(shlex.quote(c) for c in cmd), " (log %s)" % log if log else ""))


def device_config(mesh, library, output, preflight):
    """the device's electrostatic configuration: the synthetic layers (fixture_recipe.INTERFACE_LAYERS), R 1.9 um."""
    lt = {"SA": 0.002, "MS": 0.0003, "MA": 0.03}
    diel = []
    for i, (t, attrs) in enumerate((("SA", [8]), ("MS", [5, 9]), ("MA", [5, 9]))):
        d = {"Index": i + 1, "Attributes": attrs, "Type": t, "Thickness": FR.INTERFACE_LAYERS[t][0],
             "Permittivity": FR.INTERFACE_LAYERS[t][1], "LossTan": lt[t], "AutomaticEdges": True,
             "LocalizeEdgeEnergy": False, "EdgeDistances": [R_UM], "SaveLocalEdgeEnergy": False}
        d.update({"EdgeFrameNormal": [0.0, 0.0, 1.0]} if t != "SA" else {})
        diel.append(d)
    rc = {"Library": library, "TargetInterfaces": [1, 2, 3], "UnmatchedPolicy": "Warn",
          "CorrectionMode": "PostprocessOnly", "TraceCoupling": "Collocated", "PatchEnergy": True,
          "Diagnostics": {"ExclusionEnergy": True, "WithinRVolumeEnergy": True, "Directory": "diagnostics",
                          "ConductorConsistencyRecords": "Directory"},
          "GeometryFailurePolicy": "RecordRaw", "Developer": True, "IdentificationV2": True}
    rc.update({"PreflightOnly": True} if preflight else {})
    return {"Problem": {"Type": "Electrostatic", "Verbose": 1, "Output": output,
                        "OutputFormats": {"Paraview": False, "GridFunction": False}},
            "Boundaries": {"Ground": {"Attributes": [5]}, "Terminal": [{"Index": 1, "Attributes": [9]}],
                           "Postprocessing": {"Dielectric": diel}},
            "Model": {"Refinement": {"MaxIts": 0, "UniformLevels": 0, "SerialUniformLevels": 0}, "Mesh": mesh,
                      "L0": 1e-06},
            "Domains": {"Postprocessing": {"Energy": [{"Attributes": [1], "Index": 1}]},
                        "Materials": [{"Attributes": [1], "Permittivity": 11.45}, {"Attributes": [2], "Permittivity": 1.0}]},
            "Solver": {"Order": 2, "Electrostatic": {"Save": 1, "ResponseCorrection": rc},
                       "Linear": {"Type": "BoomerAMG", "KSPType": "CG", "Tol": 1e-10, "MaxIts": 1000,
                                  "EstimatorTol": 0.1, "EstimatorMG": True}}}


def module_main(main, argv, what):
    """a builders' command run in this process under the test recipe (its exit code 0, else Refused)."""
    with FR.patched():
        rc = main(argv)
    if rc not in (0, None):
        raise Refused("RC %r: %s %s" % (rc, what, " ".join(argv)))


def palace(cfg, cwd, log, np=None):
    """the product on CFG by the MPI launch form LAUNCH at NP ranks (the environment's PALACE)."""
    launch = shlex.split(os.environ.get("LAUNCH", "plaunch -np"))
    run(launch + [str(np or os.environ.get("NP", "4")), os.environ.get("PALACE", "palace"), cfg], cwd=cwd, log=log)


def step_mesh(W):
    """the device's thin mesh from spec.txt (synthetic_layouts.jl; Gmsh of the window mesher's pinned environment)."""
    out = new(os.path.join(W, "mesh"))
    jl = os.path.join(ROOT, "examples", "surface_response_identification", "synthetic_layouts.jl")
    env = os.path.join(ROOT, "examples", "cpw3d_surface", "window_validation")
    run([os.environ.get("JULIA", "julia"), "--project=" + env, jl, SPEC, out], log=os.path.join(W, "mesh.log"))
    need(os.path.join(out, LAYOUT + ".msh2"))


def step_template(W):
    """the store's empty index by the builders' index-template under the test recipe (the preflight reads its process)."""
    FR.builders_path()
    from devcut import index_template
    st = new(os.path.join(W, "store"))
    os.makedirs(st)
    with FR.patched():
        index_template.write(os.path.join(W, "index-template.json"))
    shutil.copyfile(os.path.join(W, "index-template.json"), os.path.join(st, "process-library.json"))


def step_preflight(W):
    """the product's PreflightOnly on the device with the fixture's store (its stations, records and problems)."""
    d = new(os.path.join(W, "preflight"))
    os.makedirs(d)
    cfg = device_config(need(os.path.join(W, "mesh", LAYOUT + ".msh2")),
                        need(os.path.join(W, "store", "process-library.json")), os.path.join(d, "out"), True)
    write_json(os.path.join(d, "config.json"), cfg)
    palace(os.path.join(d, "config.json"), d, os.path.join(d, "palace.log"), np=2)


def step_plan(W):
    """the plan of the 3D models (keys.poolpreflight, keys.plan3d) and of the sections (sections2d.planfile, buildlist)."""
    FR.builders_path()
    from keys import plan3d, poolpreflight
    from sections2d import buildlist, planfile
    it = os.path.join(need(os.path.join(W, "preflight", "out")), "diagnostics", "identification-v2", "iteration1")
    pre, d = new(os.path.join(W, "pre")), new(os.path.join(W, "plan3d"))
    pf = os.path.join(W, "preflight", "out", "identification-v2-preflight")
    module_main(poolpreflight.main, ["--set", SET, pf, "--out", pre], "keys.poolpreflight")
    module_main(plan3d.main, ["--preflight", pre, "--out", d], "keys.plan3d")
    st, rec = need(os.path.join(it, "stations")), need(os.path.join(it, "station-record"))
    plan = new(os.path.join(W, "sections-plan.json"))
    module_main(planfile.main, ["--set", SET, st, rec, "--out", plan, "--nproc", "1"], "sections2d.planfile")
    module_main(buildlist.main, ["--set", SET, st, rec, "--plan", plan, "--out", new(os.path.join(W, "SECTIONS.tsv"))],
                "sections2d.buildlist")


def step_device(W):
    """the device of the builders (devcut.build_library device) from the thin mesh and the preflight's configuration."""
    FR.builders_path()
    from devcut import build_library
    module_main(build_library.main, ["device", "--mesh", need(os.path.join(W, "mesh", LAYOUT + ".msh2")), "--config",
                                     need(os.path.join(W, "preflight", "config.json")), "--out",
                                     new(os.path.join(W, "device.npz"))], "devcut.build_library device")


def step_model(W, rank):
    """RANK's model by the builders' steps that devcut.prepare runs (mesh, configure, traces, plan), at the test recipe:
    ONE corner level (no --levels), no check sample (no samples step: no accuracy is claimed), the limit form NONE."""
    FR.builders_path()
    from devcut import build_library as BL
    from devcut import prepare
    D = need(os.path.join(W, "plan3d"))
    r = prepare.plan_row(D, rank)
    M = new(os.path.join(W, "models", r["name"]))
    os.makedirs(os.path.dirname(M), exist_ok=True)
    st, dev = prepare.Steps(), need(os.path.join(W, "device.npz"))
    with FR.patched():
        steps = ((BL.step_mesh, "mesh", dict(model=M, device=dev, problem=r["problem"], levels="", label=r["name"], test=False,
                                             check_sample=None, first=None)),
                 (BL.step_configure, "configure", dict(model=M, problem=r["problem"], test=False, entry_version=None,
                                                       solver=None, count_sample=None, run_dir=None, run_mesh_dir=None)),
                 (BL.step_traces, "traces", dict(model=M)),
                 (BL.step_plan, "plan", dict(model=M, problem=r["problem"], test=False, prefix=r["name"],
                                             form=FR.LIMIT_FORM, supersedes=r["supersedes"] or None, node_table=None,
                                             solver=None, gap_sample=None, check_sample=None, second=None)))
        for fn, name, kw in steps:
            if st.run(fn, name, **kw) != "OK":
                raise Refused("MODEL %s: the step %s did not end OK (a test recipe's model must build)" % (r["name"], name))
    write_json(os.path.join(M, "fixture-walls.json"), st.walls)


def leg_rows(M):
    """the model's build list (devcut.buildlist's 21 columns): [(leg, config)] in its order."""
    rows = []
    with open(need(os.path.join(M, "build-list.tsv"))) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c and c[0]:
                rows.append((c[0][len(os.path.basename(M)) + 1:], c[1]))
    return rows


def leg_inputs(cfg):
    """inputs.json of a leg, in the run harness's form (sprrun/inputs.py: the keys as JSON paths, each file once): the files
    its configuration names under Mesh, DataFile and OwnershipDataFile, each with its size and sha256 (the entry writer
    binds a leg to its model by them: devcut.entry.bind_leg)."""
    rows, seen = [], set()

    def walk(o, p):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, "%s/%s" % (p, k))
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, "%s[%d]" % (p, i))
        elif isinstance(o, str) and p.rsplit("/", 1)[-1] in ("Mesh", "DataFile", "OwnershipDataFile") and o not in seen:
            seen.add(o)
            rows.append({"key": p, "value": o, "path": o, "where": "local", "state": "OK",
                         "size": os.path.getsize(need(o)), "sha256": sha256(o)})
    with open(cfg) as f:
        walk(json.load(f), "")
    return {"files": rows}


def step_legs(W, rank):
    """RANK's legs by the product at NP ranks (LAUNCH, PALACE), each in W/legs/<model>/<leg> (its fetched directory: the
    entry writer reads postpro/ there and request.json beside it)."""
    FR.builders_path()
    from devcut import prepare
    name = prepare.plan_row(need(os.path.join(W, "plan3d")), rank)["name"]
    M, np_ = need(os.path.join(W, "models", name)), int(os.environ.get("NP", "4"))
    for leg, cfg in leg_rows(M):
        d = new(os.path.join(W, "legs", name, leg, "fetched"))
        os.makedirs(d)
        write_json(os.path.join(os.path.dirname(d), "request.json"),
                   {"selector": "fixture palace %s" % sha256(os.environ.get("PALACE", "palace"))[:16], "nodes": 1,
                    "ranks_per_node": np_})
        write_json(os.path.join(os.path.dirname(d), "inputs.json"), leg_inputs(need(cfg)))
        t0 = time.time()
        palace(need(cfg), d, os.path.join(d, "palace.log"), np=np_)
        pp = os.path.join(d, "postpro")   # the fetched form (paladin's name of the product's resolved configuration)
        shutil.copyfile(need(os.path.join(pp, "config_resolved.json")), os.path.join(pp, "palace_config_resolved.json"))
        write_json(os.path.join(os.path.dirname(d), "leg.json"), {"wall_s": round(time.time() - t0, 1), "ranks": np_})
        print("LEG %s %s DONE wall=%.1fs" % (name, leg, time.time() - t0), flush=True)


def model_legs(M):
    """the model's build-list rows as the job driver hands them (a dict over devcut.buildlist.COLUMNS each)."""
    from devcut import buildlist
    with open(need(os.path.join(M, "build-list.tsv"))) as f:
        return [dict(zip(buildlist.COLUMNS, line.rstrip("\n").split("\t"))) for line in f if line.strip()]


def step_entry(W, rank, serial=1, end_word="DONE"):
    """RANK's entry into W/store by the builders' entry writer (devcut.entry.write_entry) under the test recipe, handed
    what the job driver hands it (sprrun/build.py write_entry): the plan's row file + the build list's fields, and each
    leg's fetched directory with its end word and its cost in 192-core node-hours (the legs' cores x wall). END_WORD
    other than DONE stores the model NOT-BUILT (cause LEG) under SERIAL: the fixture's one NOT-BUILT window."""
    FR.builders_path()
    from devcut import entry, prepare
    D = need(os.path.join(W, "plan3d"))
    r = prepare.plan_row(D, rank)
    M, rows = need(os.path.join(W, "models", r["name"])), model_legs(os.path.join(W, "models", r["name"]))
    prow, x = dict(r["row"]), rows[0]
    pr = dict(prow, kind=x["kind"], basis=x["basis"], entry=x["entry"], supersedes=x["supersedes"] or None, legs=rows,
              model=r["name"], plan="fix3d", trace_tool="devcut.traces", limit_form=x["entry"].rstrip("/").split("/")[-1],
              problem_file=x["problem"])
    legs = []
    for m in rows:
        leg = m["name"][len(r["name"]) + 1:]
        d = os.path.join(W, "legs", r["name"], leg, "fetched")
        lj = {"ranks": 0, "wall_s": 0.0}            # a leg not run (the NOT-BUILT window): no cost, no inputs record
        if end_word == "DONE":
            with open(need(os.path.join(os.path.dirname(need(d)), "leg.json"))) as f:
                lj = json.load(f)
        legs.append({"leg": m["name"], "dir": d, "end_word": end_word, "node_h": round(lj["ranks"] * lj["wall_s"] / 3600.0 / 192, 6),
                     "node_h_ledger": None})
    target = new(os.path.join(W, "store", x["entry"], "b%04d" % serial))
    with FR.patched():
        word, name, npz = entry.write_entry(x["problem"], pr, legs, x["basis"], target)
    print("ENTRY %s %s %s" % (word, name, npz), flush=True)
    if word != ("STORED" if end_word == "DONE" else "NOT-BUILT"):
        raise Refused("ENTRY %s %s: not the word asked" % (word, name))


def step_notbuilt(W, rank):
    """RANK's build stored NOT-BUILT, serial SERIAL: its legs handed NOT-RUN, the run harness's word for a leg that did
    not run (they are not run: cause LEG); the window the product then reads raw on this device (no 3D owner here holds a station
    run of its own)."""
    step_entry(W, rank, serial=NOT_BUILT_SERIAL, end_word="NOT-RUN")


def step_section(W, model):
    """the section MODEL of SECTIONS.tsv into W/store by the section builder's node command (sections2d.node_build) under
    the test recipe, its legs by the product at NP ranks (LAUNCH, PALACE; --image names the binary by its sha256)."""
    with open(need(os.path.join(W, "SECTIONS.tsv"))) as f:
        lines = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    rows = [dict(zip(lines[0], l)) for l in lines[1:] if l[0] == str(model)]
    if len(rows) != 1:
        raise Refused("SECTION: SECTIONS.tsv holds model %d %d times" % (model, len(rows)))
    rj, binary = os.path.join(W, "section-%d.json" % model), os.environ.get("PALACE", "palace")
    write_json(new(rj), rows[0])
    lib = os.environ.get("LD_LIBRARY_PATH", "").split(":")[0] or None
    argv = [rj, "--store", need(os.path.join(W, "store")), "--work", new(os.path.join(W, "section-work-%d" % model)),
            "--launcher", os.environ.get("LAUNCH", "plaunch -np"), "--palace", binary, "--image",
            "fixture-desktop:%s" % sha256(binary), "--np", os.environ.get("NP", "4")] + (["--palace-lib", lib] if lib else [])
    run([sys.executable, os.path.abspath(__file__), "_node_build"] + argv, env=gmsh_env(),
        log=os.path.join(W, "section-%d.log" % model))


def gmsh_env():
    """the section mesher's gmsh Python API: the gmsh_jll artifact of the window mesher's pinned Julia environment (its
    gmsh.py on PYTHONPATH, its libraries after the product's on LD_LIBRARY_PATH)."""
    env = os.path.join(ROOT, "examples", "cpw3d_surface", "window_validation")
    out = subprocess.check_output([os.environ.get("JULIA", "julia"), "--project=" + env, "-e",
                                   "using gmsh_jll; println(gmsh_jll.artifact_dir); println(gmsh_jll.LIBPATH[])"],
                                  env=dict(os.environ, **SINGLE), text=True).split("\n")
    have = os.environ.get("LD_LIBRARY_PATH", "")
    return {"PYTHONPATH": os.pathsep.join(x for x in (os.path.join(out[0], "lib"), os.environ.get("PYTHONPATH")) if x),
            "LD_LIBRARY_PATH": ":".join(x for x in (have, out[1]) if x)}


def node_build_child(argv):
    """the section builder's node command in this process under the test recipe (step section's child)."""
    FR.builders_path()
    from sections2d import node_build
    with FR.patched():
        return node_build.main(argv)


def harness():
    """the run harness's index writer by its path (SPR_HARNESS: sprrun/compose.py write_index = the tail of the job
    driver's one writer sprrun/build.py index: the one order, the served marks, its own index check, the rename). INTERIM
    (the one writer is to move into the builders)."""
    h = os.environ.get("SPR_HARNESS")
    if not h or not os.path.isfile(os.path.join(h, "sprrun", "compose.py")):
        raise Refused("SPR_HARNESS: %r is not the run harness's directory (sprrun/compose.py)" % h)
    sys.path.insert(0, h)
    from sprrun import build, compose
    return build, compose


def step_index(W):
    """the store's index process-library.json over every stored build (the harness's listing rule, stored_unlisted;
    each row from its entry.json as the driver reads it, entry_reading) by the harness's writer, on the template's head.
    THE HARNESS IS NOT IN THIS REPOSITORY (SPR_HARNESS): with the tree alone this step cannot run, so a designer cannot
    re-make the index. THE ROW BELOW IS A COPY of the row the job driver forms for a stored build (the harness's
    sprrun/build.py, where it lists a build in the index: key, name, entry.json's sha256, state, served, rank and a 3D
    build's kind); the driver's check of a build's records directory is not run here (the fixture keeps no records)."""
    build, compose = harness()
    st = need(os.path.join(W, "store"))
    with open(need(os.path.join(W, "index-template.json"))) as f:
        tpl = json.load(f)
    head = {k: v for k, v in tpl.items() if k not in compose.LISTS + ("Changes",)}
    rows = {sec: [] for sec in compose.LISTS}
    for n in build.stored_unlisted(st, {}):
        e, bad = build.entry_reading(os.path.join(st, n))
        if bad:
            raise Refused("INDEX: %s refused by the driver's reading: %s" % (n, bad))
        sec = "Sections" if e.get("family") == "SECTION" else "Entries3D"
        r = {"key": e.get("key"), "name": n, "entry_json_sha256": sha256(os.path.join(st, n, "entry.json")),
             "state": e.get("state"), "served": False, "rank": e.get("rank")}
        r.update({"kind": e.get("kind")} if sec == "Entries3D" else {})
        rows[sec].append((0, r))
    os.remove(os.path.join(st, "process-library.json"))   # the template's copy (the preflight's), replaced whole
    idx, path = compose.write_index(st, head, rows, [], "Changes" in tpl)
    print("INDEX %s Entries3D=%d Sections=%d" % (path, len(idx["Entries3D"]), len(idx["Sections"])), flush=True)


EXPECTED = {("3d", 2): "BUILT", ("3d", 0): "BUILT", ("3d", 3): "NOT-BUILT", ("sections", 0): "BUILT"}   # the stored form


def layers_of(stamps):
    return {t: (v["Thickness"], v["Permittivity"]) for t, v in stamps.items()}


def step_check(W):
    """EVERY OUTPUT AGAINST THE TEST RECIPE (fixture_recipe.py): a constant that did not reach a builder fails here, by
    name: the index's process, form and count; each stored build's name, state, stamps, levels, K and recorded recipe;
    each 3D leg's Order and layers; the section's SMP layers (its key is the product's only with the index's layers).
    And WHAT WAS MADE, not only the constants the recipe hands over: each model's mesher's record (the first row (r, t) as
    meshed, the wall's interval WALL_DZ_MAX_R x R), each BUILT 3D entry's V (K + 1 rows, a column a wall node) and the
    section's stamped levels."""
    import numpy
    bad, st = [], need(os.path.join(W, "store"))
    with open(need(os.path.join(st, "process-library.json"))) as f:
        idx = json.load(f)
    fab, want = idx["Fabrication"], {t: tuple(v) for t, v in FR.INTERFACE_LAYERS.items()}
    bad += ["index layers %r" % fab["InterfaceLayers"]] if layers_of(fab["InterfaceLayers"]) != want else []
    bad += ["index %s %r" % (k, v) for k, v, w in (("LimitForm", idx["LimitForm"]["form"], FR.LIMIT_FORM),
                                                      ("ModeCount", idx.get("ModeCount"), FR.MODE_COUNT),
                                                      ("Test", idx["Test"], False)) if v != w]
    got = {}
    for sec, top, name in (("Entries3D", "3d", FR.NAME_V2), ("Sections", "sections", FR.SECTION_NAME_V2)):
        for r in idx[sec]:
            with open(os.path.join(st, r["name"], "entry.json")) as f:
                e = json.load(f)
            got[(top, r["rank"])] = e["state"]
            bad += ["%s: not of the recipe %s" % (r["name"], name)] if r["name"].split("/")[2] != name else []
            bad += ["%s: layers %r" % (r["name"], e["stamps"]["interface_layers"])] if layers_of(
                e["stamps"]["interface_layers"]) != want else []
            bad += ["%s: form %r K %r" % (r["name"], e["limit"]["form"], e["K"])] if (
                e["limit"]["form"], e["K"]) != (FR.LIMIT_FORM, FR.MODE_COUNT) else []
            rc = (e.get("recorded") or {}).get("recipe_constants") or {}
            if top == "3d" and (rc.get("recipe_version"), rc.get("wall_dz_max_R"), (rc.get("recipes") or {}).get("base", [])[:2]) != (
                    FR.NAME, FR.WALL_DZ_MAX_R, list(FR.FIRST_ROW_UM)):
                bad.append("%s: recorded recipe %r" % (r["name"], {k: rc.get(k) for k in ("recipe_version", "wall_dz_max_R")}))
            if top == "3d" and e["state"] == "BUILT" and e["limit"]["levels_um"] != [FR.FIRST_ROW_UM[0]]:
                bad.append("%s: levels %r (one corner level, r)" % (r["name"], e["limit"]["levels_um"]))
            if top == "3d" and e["state"] == "BUILT":  # WHAT WAS MADE: the stored wall's V, K + 1 rows, a column a node
                with numpy.load(os.path.join(st, r["name"], "entry.npz")) as z:
                    v, x = z["V"].shape, z["X"].shape
                bad += ["%s: V %r, X %r" % (r["name"], v, x)] if v != (FR.MODE_COUNT + 1, x[0]) else []
            if top == "sections":  # the stamped levels as made: the recipe's, the builders' 2 h before a single h
                lv = list(FR.SECTION_LEVELS_UM)
                lv = ([2.0 * lv[0]] if len(lv) == 1 else []) + lv
                bad += ["%s: levels %r, not %r" % (r["name"], e["limit"]["levels_um"], lv)] if e["limit"]["levels_um"] != lv else []
    bad += ["store: %r, expected %r" % (got, EXPECTED)] if got != EXPECTED else []
    for m in sorted(os.listdir(os.path.join(W, "models"))):
        records = sorted(glob.glob(os.path.join(W, "models", m, "mesh", "*", "mesh-base.json")))
        bad += ["%s: no mesher's record" % m] if not records else []
        for path in records:  # WHAT WAS MESHED: the first row (r, t) and the wall's interval WALL_DZ_MAX_R x R
            with open(path) as f:
                mb = json.load(f)
            made = (mb["radial_um"], mb["tangential_um"], mb["z_interval_max_um"])
            want_mb = (FR.FIRST_ROW_UM[0], FR.FIRST_ROW_UM[1], FR.WALL_DZ_MAX_R * R_UM)
            bad += ["%s: meshed %r, not %r" % (path, made, want_mb)] if any(
                abs(u - w) > 1e-9 * max(1.0, abs(w)) for u, w in zip(made, want_mb)) else []
        legs = leg_rows(os.path.join(W, "models", m))
        bad += ["%s: legs %r (r alone)" % (m, [l for l, _ in legs])] if [l for l, _ in legs] != ["thick-r"] else []
        for leg, cfg in legs:
            with open(cfg) as f:
                c = json.load(f)
            lt = {(d["Type"], d["Thickness"], d["Permittivity"]) for d in c["Boundaries"]["Postprocessing"]["Dielectric"]}
            bad += ["%s %s: Order %r" % (m, leg, c["Solver"]["Order"])] if c["Solver"]["Order"] != FR.ORDER_3D else []
            bad += ["%s %s: layers %r" % (m, leg, sorted(lt))] if lt != {(t,) + v for t, v in want.items()} else []
    for p in sorted(os.listdir(os.path.join(W, "smp"))):
        with open(os.path.join(W, "smp", p)) as f:
            s = json.load(f)
        bad += ["smp %s: layers %r" % (p[:16], s["layers"])] if {t: tuple(v) for t, v in s["layers"].items()} != want else []
    if bad:
        raise Refused("CHECK-STORE %d: %s" % (len(bad), "; ".join(bad)))
    print("CHECK-STORE OK %d builds %s" % (len(got), sorted(got.items())), flush=True)


def tools_line():
    """MANIFEST.tsv's tools: the Python and numpy that wrote the files, the product binary and the harness writer."""
    import numpy
    h = os.environ.get("SPR_HARNESS", "")
    return "# tools: python %s numpy %s; palace binary sha256 %s; harness sprrun/compose.py %s build.py %s" % (
        sys.version.split()[0], numpy.__version__, sha256(os.environ.get("PALACE", "palace")),
        sha256(os.path.join(h, "sprrun", "compose.py")), sha256(os.path.join(h, "sprrun", "build.py")))


def step_collect(W):
    """the fixture into FIX3D_OUT (default test/data/identificationv2/fix3d; new): the mesh, the configuration form, the
    store's index and each listed build's entry.json and entry.npz (records/ stay out: no product code reads them), and
    MANIFEST.tsv (every file's bytes and sha256)."""
    out = new(os.environ.get("FIX3D_OUT", DATA))
    st = need(os.path.join(W, "store"))
    os.makedirs(os.path.join(out, "store"))
    shutil.copyfile(need(os.path.join(W, "mesh", LAYOUT + ".msh2")), os.path.join(out, LAYOUT + ".msh2"))
    write_json(os.path.join(out, "config-es.json"), device_config(LAYOUT + ".msh2", "store/process-library.json",
                                                                   "postpro", False))
    shutil.copyfile(os.path.join(st, "process-library.json"), os.path.join(out, "store", "process-library.json"))
    with open(os.path.join(st, "process-library.json")) as f:
        idx = json.load(f)
    for r in idx["Entries3D"] + idx["Sections"]:
        os.makedirs(os.path.join(out, "store", r["name"]))
        for n in ("entry.json", "entry.npz"):
            if os.path.isfile(os.path.join(st, r["name"], n)):
                shutil.copyfile(os.path.join(st, r["name"], n), os.path.join(out, "store", r["name"], n))
    files = sorted(os.path.relpath(os.path.join(d, n), out) for d, _, fs in os.walk(out) for n in fs)
    lines = ["# THE FIXTURE FIX3D-A (a synthetic device): made by test/identificationv2/fix3d/make_fixture.sh; its test",
             "# recipe (NOT a recipe of the builders): %s" % json.dumps(FR.constants(), sort_keys=True), tools_line(),
             "# file\tbytes\tsha256"]
    lines += ["%s\t%d\t%s" % (p, os.path.getsize(os.path.join(out, p)), sha256(os.path.join(out, p))) for p in files]
    with open(os.path.join(out, "MANIFEST.tsv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("COLLECT %s files=%d bytes=%d" % (out, len(files), sum(os.path.getsize(os.path.join(out, p)) for p in files)))


RANKED = ("model", "legs", "entry", "notbuilt", "section")
STEPS = {"mesh": step_mesh, "template": step_template, "preflight": step_preflight, "plan": step_plan,
         "device": step_device, "model": step_model, "legs": step_legs, "entry": step_entry, "notbuilt": step_notbuilt,
         "section": step_section, "index": step_index, "check-store": step_check, "collect": step_collect}


def main(argv):
    if argv[:1] == ["_node_build"]:
        return node_build_child(argv[1:])
    if len(argv) not in (2, 3) or argv[0] not in STEPS or (len(argv) == 3) != (argv[0] in RANKED):
        print(__doc__)
        print("steps: %s (%s take a rank)" % (" ".join(STEPS), " ".join(RANKED)))
        return 64
    step, W, more = argv[0], os.path.abspath(argv[1]), [int(x) for x in argv[2:]]
    os.makedirs(W, exist_ok=True)
    t0 = time.time()
    try:
        STEPS[step](W, *more)
    except Refused as x:
        print("FIX3D %s REFUSED %s" % (step, x), flush=True)
        return 2
    wall = time.time() - t0
    rss = [resource.getrusage(w).ru_maxrss / 1024.0 for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    with open(os.path.join(W, "steps.tsv"), "a") as f:
        f.write("%s\t%.1f\t%.0f\t%.0f\n" % (" ".join(argv[:1] + argv[2:]), wall, rss[0], rss[1]))
    print("FIX3D %s OK wall=%.1fs rss_self=%.0fMB rss_children=%.0fMB" % (step, wall, rss[0], rss[1]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
