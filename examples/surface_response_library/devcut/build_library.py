# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE COMMAND OF THE DEVICE-CUT BUILDER (design note P10b+c 1 and 9.3; P10BC-R14): one model problem through the builder's
steps, one step a call, every step's record in the model directory (the guide: this directory's README.md).

    python -m devcut.build_library device    --mesh CHIP.msh2 --config CHIP.json --out DEVICE.npz
    python -m devcut.build_library mesh      --device DEVICE.npz --problem P.json --model DIR [--levels cr2] [--label L]
    python -m devcut.build_library configure --model DIR --problem P.json [--run-dir RUN] [--run-mesh-dir MESHDIR]
    python -m devcut.build_library traces    --model DIR
    python -m devcut.build_library plan      --model DIR --problem P.json --prefix NAME [--form NONE] [--supersedes NAME]
                                             [--node-table FILE] [--fill]
    python -m devcut.build_library entry     --problem P.json --plan-row ROW --legs LEGS --basis B --target T
    python -m devcut.build_library recheck   --model DIR
    python -m devcut.build_library table     DIR [DIR ...] [--out MODELS.tsv]
    python -m devcut.build_library samples   --plan-dir D --device [LABEL=]DEVICE.npz [...] [--solver X] [--workers W]
                                             (devcut.samples)
    python -m devcut.build_library prepare   --plan-dir D --rank K --model-dir M --run-dir S [--solver X] [--fill]
                                                                                   (devcut.prepare)
    python -m devcut.build_library index-template --out F [--test]                     (devcut.index_template)

Each step prints one line '<STEP> <word> <model> <detail>' (the device step, of the plan phase, then keys.stepend's
STEP device END line): word OK, NUMBER (the model ends there, its cause recorded: a
result, exit 0) or REFUSED (an input the step refuses, exit 2; a step never overwrites its own output: a re-make is a new
model directory). 'entry' is the entry writer's own interface (devcut.entry). Submit, store, proof and release are the
job driver's: nothing here calls the cluster."""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

from keys import stepend

from . import build, buildlist, configure, cut, device, drive, entry, localdev, records, recipe, traces

LEG_OF_LEVEL = {"cr2": "thick-r2", "cr4": buildlist.THIRD_LEVEL_LEG}   # the leg of a corner level (the r leg: thick-r)
GAP_CHECK_LEG = buildlist.GAP_CHECK_LEG                 # NL-R13: the junction-gap class's gap check leg (no level)


class StepRefused(Exception):
    """an input a step refuses (printed REFUSED, exit 2)."""


def read_problem(path, test=False):
    """the model problem at PATH as the cut reads it, with 'page_kind' (the schema page's kind) and 'profile_list' (the
    recipe's order): version 2 (the page's A, strict) or, under TEST only, version 1 (the device-cut lane's problem_io: the
    lanes' assets; P10BC-R53). The version, the kind, the profile and R (MATCHING-RADIUS, P10BC-R134: the profile's literal,
    never snapped) are checked by the entry writer's rule (one rule)."""
    head = entry.read_problem(path, test)
    with open(path) as f:
        P = json.load(f)
    for k in ("O", "chord", "A", "B"):
        P[k] = np.asarray(P[k], float)
    for k in ("lab", "cond"):
        P[k] = np.asarray(P[k], np.int64)
    P["S"] = [np.asarray(s, float) for s in P["S"]]
    P["page_kind"], P["profile_list"] = head["kind"], [head["profile"][k] for k in recipe.PROFILE_NAMES]
    return P


def refuse_existing(path, what):
    if os.path.exists(path):
        raise StepRefused("%s exists (%s): a re-make is a new model directory" % (path, what))


def step_device(a):
    """READ (step 1): the device of the chip's thin mesh and its Palace configuration, read once for every cut of the chip."""
    if not a.out.endswith(".npz"):
        raise StepRefused("--out %s: the device is saved as .npz" % a.out)
    refuse_existing(a.out, "a device")
    with open(a.config) as f:
        dev = device.read_device(a.mesh, json.load(f))
    np.savez(a.out, **dev)
    return "DEVICE", "OK", a.out, "pieces=%d reference_piece=%d" % (len(dev["comp_area"]), int(dev["ground_comp"]))


SLOT_ENDS_FILE = "slot-ends.json"   # the far recipe's cure: the owned stretches' ends, an input of every thick mesh job


def slot_ends(mdir, P):
    """THE CUT'S CURE'S INPUT (the far recipe): the plan points of both ends of every segment of every owned sub-slot of the
    model (owned_sub_slots: the segments lib/ownership.csv will hold as its owned slots; no owned rows: the claim's segments),
    at the ownership file's 9 decimals: MODEL/slot-ends.json; its path."""
    owned, _ = owned_sub_slots(mdir, P)
    if owned is None:
        owned = [entry.load(os.path.join(mdir, "row.json"))["windows"][0]["claim_segments"]]
    ends = sorted({(round(float(s[k]), 9), round(float(s[k + 1]), 9)) for slot in owned for s in slot for k in (0, 3)})
    out = os.path.join(mdir, SLOT_ENDS_FILE)
    records.write_json(out, {"ends": [list(e) for e in ends], "owned_slots": len(owned)})
    return out


def step_mesh(a):
    """FRAME, CUT, KIND, MESH, GATE, LEVELS (steps 2-7): the cut of the problem on the device, its build by the recipe (the
    one retry, the levels asked); the thick meshes kept for the drive set and the run, every other mesh kept as its sha256
    in build.json (the recheck re-makes it byte for byte), with the problem file's sha256 and key digest (P10BC-R58). With
    --check-sample and --first (P10BC-R104 (3)): a sampled model's second build, its third corner level added under the check
    level's rule (devcut.build), its first build's meshes proven equal (build.json check_sample; else CHECK-SAMPLE-MESH)."""
    refuse_existing(os.path.join(a.model, "build.json"), "a build")
    P = read_problem(a.problem, a.test)
    levels = tuple(x for x in (a.levels or "").split(",") if x)
    pf = entry.problem_file_record(entry.read_problem(a.problem, a.test))   # P10BC-R58: the folder's problem
    cs = check_sample_first(a, levels, pf)               # P10BC-R104 (3): read (and refused) before anything is cut
    cut.cut_problem(localdev.Device(a.device), P, a.model, a.label or a.problem)
    rv = getattr(a, "recipe", None) or recipe.RECIPE_VERSION   # the far recipe only where the plan names it (prepare)
    far = {"far": {"recipe": rv, "ends": slot_ends(a.model, P)}} if rv == recipe.RECIPE_VERSION_FAR else {}
    if far and cs:                                       # the far check: the plan's check sample, its second build
        far["far"]["check"] = True
    if far and getattr(a, "far_net", None):              # the post-solve net: the plan's far-net row (devcut.prepare)
        far["far"]["post_solve"] = a.far_net
    b = build.build_model(a.model, P["R"], P["page_kind"], P["profile_list"], levels, keep_meshes=True,
                          check_level=buildlist.THIRD_LEVEL if cs else None, **far)
    if far:   # the far recipe: the form asked and the form built, the net by name (never silent)
        print(build.far_words(b), flush=True)
    b["problem_file"] = pf
    bad = check_sample_proof(b, cs) if cs else None
    records.write_json(os.path.join(a.model, "build.json"), b)
    for f in glob.glob(os.path.join(a.model, "mesh", "w0000", "*.msh2")):
        if os.path.basename(f).startswith("thin-") or "-plane-" in os.path.basename(f):
            os.remove(f)
    if bad:
        raise StepRefused(bad)
    if b["built"]:
        return "MESH", "OK", a.model, "final=%s levels=%s" % (b["base"]["final_tag"], ",".join(levels) or "-")
    return "MESH", "NUMBER", a.model, "%s %s" % (b["cause"], (b.get("number") or {}).get("word") or "")


def check_sample_first(a, levels, problem_file):
    """P10BC-R104 (3) (the lane's CONTRACT-B5 5 (a)): THE SECOND MESH STEP OF A SAMPLED MODEL (--check-sample,
    samples.check_extract; --first its first build's folder): that model's row of the sample with its first build.json, refused
    (CHECK-SAMPLE) unless the sample holds it once and sampled, LEVELS are its levels with buildlist.THIRD_LEVEL added and the
    problem file is the one it was meshed from. None without --check-sample."""
    if not a.check_sample:
        if a.first:
            raise StepRefused("CHECK-SAMPLE: --first %s without --check-sample" % a.first)
        return None
    s = entry.load(a.check_sample)
    me = [m for m in s["models"] if m["model"] == a.first]
    if len(me) != 1 or not me[0]["sampled"]:
        raise StepRefused("CHECK-SAMPLE: %s holds %s %d times%s" % (a.check_sample, a.first, len(me), "" if len(me) != 1 else
                                                                   ", not sampled"))
    fb = entry.load(os.path.join(a.first, "build.json"))
    want = list(fb.get("levels_asked") or []) + [buildlist.THIRD_LEVEL]
    if list(levels) != want:
        raise StepRefused("CHECK-SAMPLE: levels %s; the first build's with the third level: %s" % (",".join(levels),
                                                                                                  ",".join(want)))
    if fb.get("problem_file") != problem_file:
        raise StepRefused("CHECK-SAMPLE: the problem file is not the one %s was meshed from" % a.first)
    return dict(me[0], rule=s["rule"], sample=a.check_sample, sample_sha256=entry.entrycheck.sha256(a.check_sample))


def check_sample_proof(b, cs):
    """P10BC-R104 (3): the second build's record of the check sample (build.json check_sample, from CS, the sample's row): the
    first build's thick meshes (the sample's sha256) against this build's and the third level's state (built, or not built:
    reason CAP or its gates, devcut.build's check level). Returns the refusal CHECK-SAMPLE-MESH where this build is not built
    or a mesh of the first build differs (the builder is deterministic, ME-R13), else None."""
    first, mine = cs["meshes"], b.get("meshes") or {}
    differ = sorted(k for k in first if mine.get(k) != first[k])
    L = next((x for x in b.get("levels", []) if x.get("check_level")), None)
    b["check_sample"] = dict({k: cs[k] for k in ("rule", "sample", "sample_sha256", "chip", "kind", "order", "forced")},
                             first=cs["model"], meshes_equal=sorted(set(first) - set(differ)), meshes_differ=differ,
                             third_level=None if L is None else {
                                 "tag": L["tag"], "leg": buildlist.THIRD_LEVEL_LEG, "built": bool(L["gates"]["pass"]),
                                 "reason": (L.get("cap") or L.get("not_built") or {}).get("reason")})
    return mesh_refusal(b)


def mesh_refusal(b):
    """the refusal CHECK-SAMPLE-MESH of a second build B (its build.json, check_sample written) not built or with a mesh of
    the first build differing, else None (the mesh step's and, P10BC-R117 MINOR-5, the plan step's reading)."""
    # CHECK-SAMPLE-FRONT (a stated limit, its own word): the differing meshes are all of levels the front joined
    # (joined_by_front) and the front was decided by the check level itself (front_decided_by: the third level's crashes
    # gave the model its one join way, so the levels the first build joined by the first way were joined again by the
    # front): read from the record alone.
    cs = b["check_sample"]
    if not b["built"]:
        return "CHECK-SAMPLE-MESH: the second build of %s is not built (%s)" % (cs["first"], b["cause"])
    if cs["meshes_differ"]:
        check = next((x["tag"] for x in b.get("levels", []) if x.get("check_level")), None)
        front, joined = (b.get("front_decided_by") or {}).get("tag"), set(b.get("joined_by_front") or [])
        by_front = check is not None and front == check and all(
            m.split(".")[0][len("thick-"):].split("-plane-")[0] in joined for m in cs["meshes_differ"])
        return "%s: %d of the first build's meshes differ: %s%s" % (
            "CHECK-SAMPLE-FRONT" if by_front else "CHECK-SAMPLE-MESH", len(cs["meshes_differ"]), ",".join(cs["meshes_differ"]),
            " (the check level %s decided the front; every differing level joined by it)" % front if by_front else "")
    return None


def owned_sub_slots(mdir, P):
    """P10BC-R60 (the page's S1): the problem's owned slot 0 mapped into the cut's build frame and split at every covered
    member's mapped end (devcut.configure.sub_slots, within t = t_R R); (None, None) where the problem gives no owned rows.
    P10BC-R159 (P6-R117: a corner's own stretch may be its turn run alone, shorter than S): every end of an owned row lies
    on the cut's claim S (row.json claim_segments, within t), else REFUSED OWNED-S (the plan's problem, never a NOT-BUILT)."""
    if not P.get("owned"):
        return None, None
    fr, row = entry.load(os.path.join(mdir, "frame.json")), entry.load(os.path.join(mdir, "row.json"))["windows"][0]
    pieces, members = configure.problem_owned(P, fr["O"], fr["M"], float(row["z"]))
    if pieces is None:
        return None, None
    t, S = float(P["t_R"]) * float(P["R"]), [np.asarray(s, float) for s in row["claim_segments"]]
    ends = np.array([p[k:k + 2] for p in pieces for k in (0, 3)], float)
    off = np.min([configure.seg_dist(ends, s[:2], s[3:5])[0] for s in S], axis=0)
    if off.max() > t:
        raise StepRefused("OWNED-S: an owned row's end lies %.6g um off the cut's claim S (t = %.6g um): %s" % (
            off.max(), t, ends[int(off.argmax())].tolist()))
    return configure.sub_slots(pieces, members, t)


def cell_keyed(level_legs, entry_version):
    """THE LEGS THAT CARRY THE CUT-CELL KEY (page 7e's F8; P10BC-R96): none in a version-1 build; in a version-2 build every
    corner-level leg of LEVEL_LEGS (recipe.CELL_KEY_LEVELS 'all') or the finest level's only ('finest': the one leg the page
    stores, E11); never the gap check's or the count check's leg (no level of the stored limit)."""
    if entry_version == 1:
        return []
    if entry_version != 2 or recipe.CELL_KEY_LEVELS not in ("all", "finest"):
        raise StepRefused("entry version %r, key levels %r: 1 or 2, all or finest" % (entry_version, recipe.CELL_KEY_LEVELS))
    names = [n for n, _ in level_legs]
    if recipe.CELL_KEY_LEVELS == "all":
        return names
    return [max(level_legs, key=lambda leg: recipe.LEVELS.get(leg[1], 1.0))[0]]   # the largest divisor of r: the finest


def plan_row_of(problem):
    """THE PLAN ROW of a problem file of a plan directory (keys.plan3d.write: PLAN/problems/<key>.problem.json beside
    PLAN/build-list.tsv, whose one row naming this problem names its plan_row, as the run harness finds it), or None for a
    problem not in a plan directory (a test's, a lane's: no build-list.tsv with the columns problem and plan_row there)."""
    d = os.path.dirname(os.path.dirname(os.path.abspath(problem)))
    lst = os.path.join(d, "build-list.tsv")
    if not os.path.isfile(lst):
        return None
    with open(lst) as f:
        lines = [x.rstrip("\n").split("\t") for x in f if x.strip()]
    if not lines or not {"problem", "plan_row"} <= set(lines[0]):
        return None
    want = os.path.realpath(problem)
    hit = [r for r in (dict(zip(lines[0], x)) for x in lines[1:]) if os.path.realpath(os.path.join(d, r["problem"])) == want]
    if len(hit) != 1:
        raise StepRefused("PLAN-ROW: %d rows of %s name the problem %s (one expected)" % (len(hit), lst, problem))
    return entry.load(os.path.join(d, hit[0]["plan_row"]))


def entry_version_for(a):
    """THE ENTRY VERSION CONFIGURED (P10BC-R150; the plan owns the fact): the plan row's when the problem's plan directory
    gives one (a version-2 row's problem holds the K record's box, keys.problem3d.problem_record), else --entry-version,
    else the recipe's. An option the row contradicts is refused here, before any leg: K-BOX (2 asked of a version-1 row:
    the entry step's own word) or ENTRY-VERSION (1 asked of a version-2 row: the entry step refuses it FIELD-EXTRA)."""
    return entry_version_and_source(a)[0]


def entry_version_and_source(a):
    """entry_version_for's (version, its source): 'row' (the plan row's), 'option' (--entry-version), 'recipe' (the
    default): configure names both in its OK line and in lib/legs.json 'entry_version' (P10BC-R163 (m4))."""
    p = (plan_row_of(a.problem) or {}).get("problem")
    listed = (2 if set(entry.entrycheck.PROBLEM_BOX) <= set(p) else 1) if isinstance(p, dict) else None
    if listed is not None and a.entry_version not in (None, listed):
        raise StepRefused(("K-BOX: the plan row's problem holds no K record's box: a version-2 configure reads a plan made "
                           "with --entry-version 2" if a.entry_version == 2 else "ENTRY-VERSION: the plan row is a "
                           "version-2 row (the K record's box): a version-1 entry refuses it FIELD-EXTRA") + " (%s)" % a.problem)
    return (listed, "row") if listed else (a.entry_version, "option") if a.entry_version else (recipe.ENTRY_VERSION, "recipe")


def step_configure(a):
    """DRIVE (step 8, its first half): the drive set on the passing r mesh (devcut.drive) and the Palace configuration of
    every leg built (the r leg and each passing level), with the paths the run reads: the meshes in RUN_MESH_DIR, the
    traces and the ownership file under RUN_DIR (default: this model directory's own)."""
    mdir = a.model
    b = entry.load(os.path.join(mdir, "build.json"))
    if not b["built"]:
        return "CONFIGURE", "NUMBER", mdir, "the build's %s" % b["cause"]
    if (b.get("check_sample") or {}).get("meshes_differ"):   # P10BC-R104 (3): the second build the mesh step refused
        raise StepRefused("CHECK-SAMPLE-MESH: %s: the first build's meshes differ" % mdir)
    refuse_existing(os.path.join(mdir, "drive"), "a drive set")
    P, tag = read_problem(a.problem, a.test), b["base"]["final_tag"]
    version, vsource = entry_version_and_source(a)     # P10BC-R150: refused here, before any leg; R163 (m4): named
    solver = a.solver or recipe.LINEAR_SOLVER_3D       # P10BC-R146 (4): a property of the build; the plan reads it
    cplan = count_check_planned(a, mdir, solver)        # P10BC-R87: read (and refused) before anything is written
    try:
        dr = drive.make(mdir, tag, P)
    except drive.Refused as r:
        os.makedirs(os.path.join(mdir, "drive"), exist_ok=True)
        records.write_json(os.path.join(mdir, "drive", "refused.json"), dict(r.computed, sub=r.sub, why=r.why))
        return "CONFIGURE", "NUMBER", mdir, "CONDUCTORS:%s" % r.sub
    legs = [("thick-r", tag)] + [(LEG_OF_LEVEL[L["tag"]], L["tag"]) for L in b["levels"] if (L.get("gates") or {}).get("pass")]
    cs = b.get("check_sample")                           # P10BC-R104 (3): a sampled model's second build (step mesh)
    stored = [x for x in legs if not (cs and x[0] == buildlist.THIRD_LEVEL_LEG)]   # its third level a check, no stored level
    cell_legs = cell_keyed(stored, version)              # page 7e's F8: the corner-level legs that carry the cut-cell key
    if b.get("gap_check"):                              # NL-R13: a BUILT model of the class has passed it (build.cause)
        legs.append((GAP_CHECK_LEG, b["gap_check"]["tag"]))
    if ((b.get("far_check") or {}).get("gates") or {}).get("pass"):   # the far check's leg (its mesh passed its gates)
        legs.append((buildlist.FAR_CHECK_LEG, b["far_check"]["tag"]))
    if cs:                                              # the element-order legs on level r's mesh, drive set and traces
        legs += [(name, tag) for name in buildlist.ORDER_LEGS]
    md = os.path.abspath(a.run_mesh_dir or os.path.join(mdir, "mesh", "w0000"))
    rd = os.path.abspath(a.run_dir or mdir)
    if cplan:                                           # P10BC-R87: level r's mesh once more, at twice the count
        try:
            dc = drive.make(mdir, tag, P, out=os.path.join(mdir, buildlist.COUNT_CHECK_DRIVE), count_check=True)
            legs.append((buildlist.COUNT_CHECK_LEG, tag, dc, os.path.join(rd, buildlist.COUNT_CHECK_TRACES)))
        except drive.Refused as r:                      # the check records, it never ends a model: its refusal named
            records.write_json(os.path.join(mdir, entry.COUNT_CHECK_PLAN), dict(cplan, cause="DRIVE:%s" % r.sub))
    run = {"mesh": {leg[1]: os.path.join(md, "thick-%s.msh2" % leg[1]) for leg in legs}, "traces": os.path.join(rd, "traces"),
           "ownership": os.path.join(rd, "lib", "ownership.csv")}
    try:
        configure.write_legs(mdir, dr, legs, run, os.path.join(mdir, "lib"), P["R"], *owned_sub_slots(mdir, P),
                             cell_legs=cell_legs, solver=solver, entry_version={"version": version, "source": vsource})
    except configure.ConfigRefused as r:   # OWNERSHIP (P10BC-R57, R67): NOT-BUILT by name, its record stored 0 / 0 (SCH-R46)
        return "CONFIGURE", "NUMBER", mdir, str(r) if r.sub == "OWNERSHIP" else "MESH-GATE:configure:%s" % r.sub
    return "CONFIGURE", "OK", mdir, "K=%d %s legs=%s entry_version=%d (%s)" % (dr["K"], dr["K_cause"], ",".join(
        leg[0] for leg in legs), version, vsource)


def step_traces(a):
    """the wall traces the run reads (the trace tool, devcut.traces) from the drive set's basis, into MODEL_DIR/traces (and
    the count check's, from its own drive set, into MODEL_DIR/buildlist.COUNT_CHECK_TRACES: P10BC-R87)."""
    man = traces.make_traces(os.path.join(a.model, "drive", "basis.npz"), os.path.join(a.model, "traces"))
    cb = os.path.join(a.model, buildlist.COUNT_CHECK_DRIVE, "basis.npz")
    cc = traces.make_traces(cb, os.path.join(a.model, buildlist.COUNT_CHECK_TRACES)) if os.path.isfile(cb) else []
    return "TRACES", "OK", a.model, "files=%d" % len(man) + (" count-check=%d" % len(cc) if cc else "")


def step_plan(a):
    """the build list of the model's legs for the job driver (devcut.buildlist: its 20 columns (19 the forced class, 20 the
    sample word), one row a leg, coarse level first) with the entry's parent name (I1: 3d/<key>/<recipe>/<profile stamp>/<limit
    form>; the serial is the driver's); est_min the upper minutes, or under --fill the fill where the legs are those it was
    measured on (buildlist.fill_rows): the line's detail ends 'EST-MIN FILL: <why>' or 'EST-MIN UPPER: <why>'."""
    out = os.path.join(a.model, "build-list.tsv")
    refuse_existing(out, "a build list")
    pe = entry.read_problem(a.problem, a.test)
    try:                                                 # P10BC-R109: the recipe named is the code's (RECIPE)
        rv = entry.recipe_version_of(a.model)
    except entry.InputRefused as x:
        raise StepRefused(str(x))
    parent = "3d/%s/%s/%s/%s" % (pe["key"], rv, entry.profile_stamp(pe["profile"]), a.form)
    table = node_table(a)
    rows = buildlist.model_rows(a.model, a.prefix, os.path.abspath(a.problem), parent, a.supersedes, table, a.solver)
    rows = gap_sampled(a, rows)
    rows, cs = check_sampled(a, rows)                    # P10BC-R104 (3): the check sample's legs (SIZE dropped) and record
    checks = (GAP_CHECK_LEG, buildlist.COUNT_CHECK_LEG, buildlist.FAR_CHECK_LEG) + tuple(buildlist.ORDER_LEGS) + (
        (buildlist.THIRD_LEVEL_LEG,) if cs else ())   # no level of the stored limit (a check sample's third level: a check)
    n = sum(1 for r in rows if not r["name"].endswith(tuple("-" + x for x in checks)))   # the levels
    from limit import forms
    if a.form not in forms.FORMS or n not in forms.LEVEL_COUNTS[a.form] or (n == 1 and a.form != "NONE"):
        raise StepRefused("form %s with %d levels: one level is NONE, two or three a form limit/ offers" % (a.form, n))
    rows, said = buildlist.fill_rows(rows, a.fill)       # est_min: the upper minutes, or the fill where asked and measured
    buildlist.write(out, rows)
    return "PLAN", "OK", a.model, "legs=%d entry=%s EST-MIN %s" % (len(rows), parent, said)


def count_check_planned(a, mdir, solver="MUMPS"):
    """P10BC-R87 (b), (c): this model's row of the chip's count check sample (--count-sample: samples.count_extract), recorded in
    MODEL_DIR/entry.COUNT_CHECK_PLAN (the entry writer reads its cause: NOT SAMPLED, SIZE, or DRIVE:<sub> where the drive set
    at twice the count is refused); returns the row where its leg is to be made, else None. No sample: no count check, no
    record. A model the sample does not hold exactly once, or a sample made for another SOLVER than this configure's
    (its 'solver'; none: MUMPS's, P10BC-R146 (4)): refused, before the record."""
    if not a.count_sample:
        return None
    s = entry.load(a.count_sample)
    if s.get("solver", "MUMPS") != solver:
        raise StepRefused("SOLVER: the count sample %s was made for %s, this configure builds %s (--solver)"
                          % (a.count_sample, s.get("solver", "MUMPS"), solver))
    me = [m for m in s["models"] if m["model"] == os.path.abspath(mdir)]
    if len(me) != 1:
        raise StepRefused("COUNT-SAMPLE: %s holds this model %d times, not once" % (a.count_sample, len(me)))
    plan = dict(me[0], rule=s["rule"], sample=a.count_sample, sample_sha256=entry.entrycheck.sha256(a.count_sample))
    records.write_json(os.path.join(mdir, entry.COUNT_CHECK_PLAN), plan)
    return plan if plan["cause"] is None else None


def node_table(a):
    """S-R6 (2): the node table of --node-table (the harness's), else None (the default: buildlist.NODE_TABLES by the legs'
    solver). P10BC-R106 (1): a file may name its solver ('solver'; without it the table is MUMPS's: the plan refuses it for
    legs on another solver, SOLVER-TABLE)."""
    table = entry.load(a.node_table) if a.node_table else None
    if table is not None and sorted(set(table) - {"solver"}) != sorted(buildlist.NODE_TABLE):
        raise StepRefused("the node table %s: keys %s, not %s" % (a.node_table, sorted(table), sorted(buildlist.NODE_TABLE)))
    return table


def gap_sampled(a, rows):
    """P10BC-R80 (2): a class model's gap check row stays iff the chip's sample (--gap-sample: samples.gap_extract) holds it
    sampled (no sample given: it stays); with a sample the decision is recorded in MODEL_DIR/entry.GAP_CHECK_PLAN, which
    the entry writer reads (cause NOT SAMPLED). A class model the sample does not hold exactly once: refused."""
    chk = [r for r in rows if r["name"].endswith("-" + GAP_CHECK_LEG)]
    if not chk or not a.gap_sample:
        return rows
    s = entry.load(a.gap_sample)
    me = [m for m in s["models"] if m["model"] == os.path.abspath(a.model)]
    if len(me) != 1:
        raise StepRefused("GAP-SAMPLE: %s holds this class model %d times, not once" % (a.gap_sample, len(me)))
    records.write_json(os.path.join(a.model, entry.GAP_CHECK_PLAN), dict(
        me[0], rule=s["rule"], sample=a.gap_sample, sample_sha256=entry.entrycheck.sha256(a.gap_sample),
        cause=None if me[0]["sampled"] else entry.NOT_SAMPLED))
    return rows if me[0]["sampled"] else [r for r in rows if r not in chk]


def check_sampled(a, rows):
    """P10BC-R104 (3): THE CHECK SAMPLE AT THE PLAN (--check-sample: samples.check_extract): (rows, the build's check_sample or
    None). A sampled model's second build keeps its third level's row and each element-order row its own row holds, the
    others dropped (cause SIZE: not made); a model the sample holds not sampled: no row changed, cause NOT SAMPLED; both
    recorded in MODEL_DIR/entry.CHECK_SAMPLE_PLAN (the entry writer's input). Refused (CHECK-SAMPLE): a sampled model's first
    build (its second build is the one planned; with --second its refused second build: cause its refusal's word, CHECK-SAMPLE-MESH
    or CHECK-SAMPLE-FRONT), a model the sample does not hold once, a second build of another sample or
    without its sample."""
    cs = entry.load(os.path.join(a.model, "build.json")).get("check_sample")
    if not a.check_sample:
        if cs:
            raise StepRefused("CHECK-SAMPLE: %s is a sampled model's second build: planned with its sample only" % a.model)
        if getattr(a, "second", None):
            raise StepRefused("CHECK-SAMPLE: --second %s without --check-sample" % a.second)
        return rows, None
    sha, s = entry.entrycheck.sha256(a.check_sample), entry.load(a.check_sample)
    second = second_build_refused(a, sha) if getattr(a, "second", None) else None   # P10BC-R117 MINOR-5
    me = [m for m in s["models"] if m["model"] == (cs["first"] if cs else os.path.abspath(a.model))]
    if len(me) != 1 or (cs is None and second is None) == bool(me[0]["sampled"]) or (cs and cs["sample_sha256"] != sha):
        raise StepRefused("CHECK-SAMPLE: %s is not a model of %s planned by its build (held %d times)" % (
            a.model, a.check_sample, len(me)))
    rec = dict({k: me[0][k] for k in ("chip", "kind", "order", "forced", "sampled")}, rule=s["rule"], sample=a.check_sample,
               sample_sha256=sha, first=me[0]["model"], cause=None if cs else entry.NOT_SAMPLED, legs={})
    if second:                                           # its second mesh step refused: this first build, the cause named
        rec.update(cause=second["refusal"].split(":")[0], second=second)   # CHECK-SAMPLE-MESH or CHECK-SAMPLE-FRONT
    for r in [r for r in rows if r["name"].endswith(tuple("-" + x for x in buildlist.ORDER_LEGS))] if cs else []:
        leg = r["name"][len(a.prefix) + 1:]
        rec["legs"][leg] = {"order": buildlist.ORDER_LEGS[leg], "unknowns": r["unknowns"], "layout": r["layout"] or None,
                            "cause": "SIZE" if r["node_word"] == "SIZE" else None}
    records.write_json(os.path.join(a.model, entry.CHECK_SAMPLE_PLAN), dict(rec, third_level=third_level_planned(a, rows, cs)))
    return [r for r in rows if r["node_word"] != "SIZE"], cs


def second_build_refused(a, sha):
    """P10BC-R117 MINOR-5: a sampled model's second mesh step refused (--second, its folder): that build.json's check_sample
    (this model's, this sample's: SHA) read by mesh_refusal -> {folder, refusal}; the first build is then planned with its
    record's cause the refusal's word (CHECK-SAMPLE-MESH, or CHECK-SAMPLE-FRONT), never silently without its sample. Refused (CHECK-SAMPLE): another model's or sample's
    second build, or one the mesh step did not refuse (that build is the one planned)."""
    b = entry.load(os.path.join(a.second, "build.json"))
    c = b.get("check_sample") or {}
    if c.get("first") != os.path.abspath(a.model) or c.get("sample_sha256") != sha:
        raise StepRefused("CHECK-SAMPLE: %s is not a second build of %s by %s" % (a.second, a.model, a.check_sample))
    why = mesh_refusal(b)
    if why is None:
        raise StepRefused("CHECK-SAMPLE: the second build %s was not refused: it is the one planned" % a.second)
    return {"folder": a.second, "refusal": why}


def third_level_planned(a, rows, cs):
    """P10BC-R117 MAJOR-1: the second build's third level (build.json check_sample third_level) with its leg's plan: unknowns,
    layout and cause SIZE where no node count of the table holds it (the leg not made; buildlist.model_rows)."""
    tl = (cs or {}).get("third_level")
    r4 = [r for r in rows if r["name"] == "%s-%s" % (a.prefix, buildlist.THIRD_LEVEL_LEG)]
    if tl is None or not r4:
        return tl
    return dict(tl, unknowns=r4[0]["unknowns"], layout=r4[0]["layout"] or None,
                cause="SIZE" if r4[0]["node_word"] == "SIZE" else None)


def step_recheck(a):
    """THE RECHECK (devcut.records): every mesh of the build re-made at its recorded numbers, against its sha256; the
    meshes are then kept as their sha256 only (run it once the legs' runs have read their meshes)."""
    rec = records.recheck(a.model)
    return "RECHECK", "OK" if rec["byte_equal"] else "DIFFER", a.model, "equal=%d differ=%d missing=%d" % (
        len(rec["equal"]), len(rec["differ"]), len(rec["missing"]))


def page_kind(kind):
    """the schema page's kind of a build record's kind (the lanes' spellings folded, as the entry writer reads them)."""
    k = str(kind)
    return k if k.startswith(("corner-", "window-")) else entry.KIND_OF_V1.get(k.lower().replace(" ", "_"), k)


def model_state(mdir):
    """(kind, stage, cause, retry) of one model directory: the first step that ended it (CUT, STAMP, MESH, DRIVE,
    CONFIGURE) with its cause, else BUILT (meshed) or CONFIGURED (its legs ready for the run); the retry's tag or '-'."""
    b = entry.load(os.path.join(mdir, "build.json"))
    base = b.get("base") or {}
    retry = base.get("final_tag") if base.get("final_tag") not in (None, "base") else "-"
    kind = page_kind(b.get("kind"))
    if not b["built"]:
        n = b.get("number") or {}
        stage = "CUT" if b["cause"] == "CONDUCTORS" else "STAMP" if n.get("reason") == "STAMP" else "MESH"
        return kind, stage, "%s %s" % (n.get("reason"), n.get("word") or b["cause"]), retry
    rp, lp = os.path.join(mdir, "drive", "refused.json"), os.path.join(mdir, "lib", "legs.json")
    if os.path.isfile(rp):
        return kind, "DRIVE", "NOT-BUILT CONDUCTORS:%s" % entry.load(rp)["sub"], retry
    ref = entry.load(lp).get("refused") if os.path.isfile(lp) else None
    if ref:
        return kind, "CONFIGURE", "NOT-BUILT %s" % ("OWNERSHIP" if ref["sub"] == "OWNERSHIP" else
                                                   "MESH-GATE:configure:%s" % ref["sub"]), retry
    return kind, "CONFIGURED" if os.path.isfile(lp) else "BUILT", "-", retry


def no_hand_table(mdirs, out=None):
    """THE NO-HAND TABLE (note 11): the models by kind, how many built with no hand step (of them on the one retry), and
    every other model by the first step that ended it and its cause; OUT (optional) one TSV row a model. Returns the lines."""
    st = [(m,) + model_state(m) for m in mdirs]
    if out:
        with open(out, "w") as f:
            f.write("model\tkind\tstage\tcause\tretry\n" + "".join("%s\t%s\t%s\t%s\t%s\n" % r for r in st))
    lines = ["%-22s %6s %6s %8s  %s" % ("kind", "models", "built", "on-retry", "ended (stage cause: models)")]
    for kind in sorted({r[1] for r in st}) + ["all"]:
        rs = [r for r in st if kind in ("all", r[1])]
        ok = [r for r in rs if r[2] in ("BUILT", "CONFIGURED")]
        ended = {}
        for r in rs:
            if r not in ok:
                ended["%s %s" % (r[2], r[3])] = ended.get("%s %s" % (r[2], r[3]), 0) + 1
        lines.append("%-22s %6d %6d %8d  %s" % (kind, len(rs), len(ok), sum(r[4] != "-" for r in ok),
                                                 "; ".join("%s: %d" % kv for kv in sorted(ended.items())) or "-"))
    recs = [entry.load(os.path.join(m, "build.json")) for m in mdirs if os.path.isfile(os.path.join(m, "build.json"))]
    lines.append("depth %d of %d build records kept a deeper rung than the ladder's first (P10BC-R85 (1))" % (
        build.depth_ladder_count(recs), len(recs)))
    lines.append("seed %d of %d build records were built by the seed way (every join by the first way at a seed)" % (
        build.seed_way_count(recs), len(recs)))
    return lines


def step_table(a):
    for line in no_hand_table(a.models, a.out):
        print(line)
    return "TABLE", "OK", "-", "models=%d" % len(a.models)


def parser():
    ap = argparse.ArgumentParser(prog="python -m devcut.build_library", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="step", required=True)
    steps = {"device": ("--mesh", "--config", "--out"), "mesh": ("--device", "--problem", "--model"),
             "configure": ("--model", "--problem"), "traces": ("--model",), "plan": ("--model", "--problem", "--prefix"),
             "recheck": ("--model",)}
    for name, required in steps.items():
        s = sub.add_parser(name)
        for k in required:   # every path made absolute here: devcut.mesh.join runs in the package's directory
            s.add_argument(k, required=True, type=str if k == "--prefix" else os.path.abspath)
        if "--problem" in required:     # P10BC-R53: a version-1 problem is read only under this option
            s.add_argument("--test", action="store_true", help="read a version-1 problem (the lanes'; a test library's)")
    sub.choices["mesh"].add_argument("--levels", default="", help="the corner levels asked, e.g. cr2 (default: r only)")
    sub.choices["mesh"].add_argument("--recipe", choices=(recipe.RECIPE_VERSION, recipe.RECIPE_VERSION_FAR), default=None,
                                      help="the recipe built (default: today's %s)" % recipe.RECIPE_VERSION)
    sub.choices["mesh"].add_argument("--label", default=None, help="the problem's name in row.json (default: its path)")
    sub.choices["mesh"].add_argument("--check-sample", default=None, type=os.path.abspath,
                                     help="the check sample (samples.check_extract): the second build of a sampled model")
    sub.choices["mesh"].add_argument("--first", default=None, type=os.path.abspath, help="with --check-sample: its first build")
    sub.choices["configure"].add_argument("--run-dir", default=None, help="where the run reads traces/ and lib/")
    sub.choices["configure"].add_argument("--run-mesh-dir", default=None, help="where the run reads the thick meshes")
    sub.choices["configure"].add_argument("--entry-version", type=int, choices=(1, 2), default=None,
                                          help="2: the corner-level legs carry the cut-cell key (page 7e's F8); default: the "
                                               "plan row's version, else devcut.recipe.ENTRY_VERSION (P10BC-R142, R150)")
    for name in ("configure", "plan"):   # P10BC-R146 (4): the legs' linear solver, a property of the build
        sub.choices[name].add_argument("--solver", choices=recipe.LINEAR_SOLVERS_3D, default=None,
                                       help="configure: the legs' solver (default devcut.recipe.LINEAR_SOLVER_3D); plan: a "
                                            "check of the legs' (a difference: SOLVER)")
    sub.choices["plan"].add_argument("--form", default="NONE", help="the limit form (one level: NONE)")
    sub.choices["plan"].add_argument("--supersedes", default=None)
    sub.choices["plan"].add_argument("--fill", action="store_true",
                                     help="est_min the fill (devcut.buildlist.FILL_LAW) where the legs' solver, recipe and "
                                          "node class are those it was measured on (default: the upper minutes); only "
                                          "with a harness whose re-make of a cut leg is limited by the leg's own limit")
    sub.choices["plan"].add_argument("--node-table", default=None, type=os.path.abspath,
                                     help="a JSON node table (devcut.buildlist.NODE_TABLE's form; default: that table, a "
                                          "copy of the run harness's; the rebuild passes the harness's table)")
    t = sub.add_parser("table")
    t.add_argument("models", nargs="+")
    t.add_argument("--out", default=None)
    sub.choices["plan"].add_argument("--gap-sample", default=None, type=os.path.abspath,
                                     help="the model's gap check sample (samples.gap_extract; default: the leg planned)")
    sub.choices["plan"].add_argument("--check-sample", default=None, type=os.path.abspath,
                                     help="the model's check sample (devcut.samples.check_extract; P10BC-R104 (3))")
    sub.choices["plan"].add_argument("--second", default=None, type=os.path.abspath,
                                     help="with --check-sample: a sampled model's refused second build (P10BC-R117)")
    sub.choices["configure"].add_argument("--count-sample", default=None, type=os.path.abspath,
                                          help="the model's count check sample (samples.count_extract; default: none)")
    return ap


STEPS = {"device": step_device, "mesh": step_mesh, "configure": step_configure, "traces": step_traces, "plan": step_plan,
         "recheck": step_recheck, "table": step_table}   # the samples: devcut.samples (P10BC-R155 (2): from the plan alone)


def main(argv, restore=True):
    """the command's steps; RESTORE False (the command itself): the samples step's stops held to the exit (its main)."""
    if argv[:1] == ["entry"]:
        return entry.main(argv[1:])
    if argv[:1] in (["samples"], ["prepare"], ["index-template"]):   # P10BC-R155: the rebuild's commands (their modules)
        from . import index_template, prepare, samples
        if argv[0] == "samples":
            return samples.main(argv[1:], restore=restore)
        return {"prepare": prepare.main, "index-template": index_template.main}[argv[0]](argv[1:])
    a, t0, rc = parser().parse_args(argv), time.time(), 1
    try:
        rc = run_step(a)
        return rc
    finally:
        if a.step == "device":   # the plan phase's step: its last line, for a harness (keys.stepend)
            stepend.print_end("device", rc, int(rc == 0), 1, t0)


def run_step(a):
    """one step of the parsed arguments A: its line printed; 0, or 2 for an input it refuses."""
    try:
        step, word, model, detail = STEPS[a.step](a)
    except (StepRefused, entry.InputRefused, traces.RefusedInput, OSError, KeyError, ValueError) as x:
        print("%s REFUSED %s %s" % (a.step.upper(), getattr(a, "model", "-"), str(x)[:600].replace("\n", " ")))
        return 2
    print("%s %s %s %s" % (step, word, model, detail))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:], restore=False))
