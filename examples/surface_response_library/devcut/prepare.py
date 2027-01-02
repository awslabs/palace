# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BUILDERS' ONE COMMAND A MODEL (rulings T20-R1 (2), P10BC-R155 (1), R157; the run harness's DESIGN-20b (d)):
    python -m devcut.build_library prepare --plan-dir D --rank K --model-dir M --run-dir S [--solver X] [--entry-version N]
                                           [--fill]
    python -m devcut.build_library prepare --causes
the model of plan rank K through every builders' step before a leg, in a NEW folder M (an existing M is refused): the cut
on its set's device and the mesh at the recipe's corner levels (devcut.recipe.CORNER_LEVELS), a check-sampled model's
second build with the third level in M/check-second, configure (the legs' run folder S, the driver's stage folder: gap B4;
the solver by --solver; the entry version the plan row's: P10BC-R150), traces, and the model's rows (prefix basename(M),
the form devcut.recipe.LIMIT_FORM). Its samples are the plan directory's (D/samples.json, devcut.samples): nothing of another
model is read, so prepare(K) depends on D, K and the options alone and a re-run writes the same rows byte for byte. --fill
is the plan step's (est_min: the upper minutes, or the fill where it was measured); M/prepare.json's est_min is its one line.
THE LAST LINE, exit 0:  PREPARED <model> rows=<n>      M/build-list.tsv: the model's rows, 21 columns (devcut.buildlist)
                        NOT-BUILT <model> <CAUSE> <DETAIL>   a refusal of the recipe's own gates: CAUSE the page's (CAUSES),
                        DETAIL the gate's word (DETAILS; a mesh gate's: its failed gates joined by '+'; the cut's refusal:
                        its sub-cause, devcut.cut.CUT_SUB_CAUSES); M holds build.json
                        and what the refusing step wrote, M/not-built.tsv ONE row of the 21 columns with no configuration.
ANY OTHER OUTCOME IS A NONZERO EXIT AND NEVER A NOT-BUILT LINE: 'PREPARE REFUSED' (exit 2: a typed, named refusal of the
plan's own inputs wherever raised: M exists, the samples absent or of another plan or solver, the plan row's version, the
owned rows, ...; an untyped KeyError / ValueError only before M is made: P10BC-R170); 'PREPARE FAULT' (exit 3: a fault
word of the build, FAULTS, a word outside the closed lists, an OSError of the host outside those named checks, a KeyError,
a ValueError or a traces refusal of the builders' own basis once M exists); an exception (exit 1). A
fault never becomes a stored NOT-BUILT entry. A NOT-BUILT by NO-MESH rests on the mesher's own failure record twice
(devcut.mesh.mesher_record: P10BC-R165 (2)); a mesh absent after the mesher's ok record is the fault MESH-LOST (R169b)."""
import argparse
import os
import resource
import shutil
import sys
import time
from argparse import Namespace

from . import build_library as BL, buildlist, configure, cut, entry, recipe, records, samples

CAUSES = ("CAP", "CONDUCTORS", "CONTENT", "MESH-GATE", "OWNERSHIP", "PROFILE")   # the page's X2 causes before a leg
_MESH = ("G1", "G2", "G3", "G4", "G6", "G6b", "G7", "G8", "WALL-EXTENT", "CUT-DOMAIN", "NO-MESH", "JOIN", "GAP-BAND", "DEPTH",
         "CLIP-BC", "CLIP-NO-FACE", "UNION", "CUT-GEOMETRY", "DIE-THIN", "DIE-ABSENT", "DIE-SLOPE", "DIE-METAL",
         "POCKET-DEPTHS", "POCKET-FILLED", "POCKET-DOWN")   # D1 (BF-R19 (3)): devcut.window.PocketError
_MESH += ("FREE-METAL", "FREE-PLANE")   # devcut.window.FreeMetalError; devcut.cut.free_plane_refusal
_DRIVE = ("NO-REFERENCE", "NO-CONTACT", "NO-SHEET-CONTACT", "K-INPUTS", "CHECK-ROWS", "K-RECORD")
# THE DETAILS (closed): each word a step before a leg ends a model with -> the page's cause it gives alone (the writer's own
# reading: entry.build_cause, entry.state_of); CAP and CONTENT are the page's, no 3D gate gives them today
DETAILS = dict([("PROFILE", "PROFILE"), ("CONDUCTORS", "CONDUCTORS"), ("G5", "CONDUCTORS"), ("OWNERSHIP", "OWNERSHIP"),
                ("NO-SA", "MESH-GATE"), ("ROWS", "MESH-GATE")] + [(w, "MESH-GATE") for w in _MESH] +
               [(w, "CONDUCTORS") for w in _DRIVE + cut.CUT_SUB_CAUSES])   # the cut's sub-causes: P10BC-R165 (3) m3
FAULTS = ("BUILD-ERROR", "WORKER-DIED", "TIMEOUT", "GATE-ERROR", "GMSH", "JOIN-FAULT", "MESHER-FAULT",   # never NOT-BUILT:
          "MESH-UNREPEATED", "MESH-LOST")   # the build's words for a fault (devcut.mesh: P10BC-R165 (2), R169b)
SECOND = "check-second"   # a check-sampled model's second build (its third level), inside M


class Fault(Exception):
    """a fault of the environment or a word outside the closed lists: exit 3, never a NOT-BUILT line."""


def no_mesh_unproved(b):
    """P10BC-R169b: the build record B holds a mesh (an attempt, a level or its first try, the gap check leg) that read
    NO-MESH without the mesher's own failure record twice (mesh_repeat, its first and second outcomes equal)."""
    tried = (b.get("base") or {}).get("attempts", []) + [x for L in b.get("levels", []) + [
        g for g in [b.get("gap_check")] if g] for x in (L.get("first"), L) if x]
    reps = [a.get("mesh_repeat") or {} for a in tried if "NO-MESH" in (a.get("gates") or {}).get("failed", [])]
    return any(not (r.get("first") and r.get("first") == r.get("second")) for r in reps)


def not_built(mdir):
    """(CAUSE, DETAIL) of the model folder MDIR that a step ended; Fault for a fault word or a word outside the lists."""
    b = entry.load(os.path.join(mdir, "build.json"))
    if not b["built"]:
        n = b.get("number") or {}
        detail = str(n.get("word") or b.get("cause"))
        if b.get("error") or set(detail.split("+")) & set(FAULTS) or "GMSH" in (n.get("cause"), b.get("cause")):
            last = (str(b.get("error") or "").strip().splitlines() or [str(n.get("cause_chain") or "")])[-1]   # its message
            raise Fault("%s %s" % (detail, last[-300:]))
        if "NO-MESH" in detail.split("+") and no_mesh_unproved(b):   # a mesh absent that the mesher never refused
            raise Fault("MESH-LOST NO-MESH without the mesher's own failure record twice: %s" % n.get("cause_chain"))
        cause = entry.build_cause(b)[0]
        if detail == "CONDUCTORS":   # the cut's refusal (kinds.json): its DETAIL is the sub-cause (P10BC-R165 (3) m3)
            why = str(entry.load(os.path.join(mdir, "kinds.json")).get("refused"))   # 'CONDUCTORS: <SUB-CAUSE>: ...'
            detail = (why.split(": ") + ["?"])[1]
    elif os.path.isfile(os.path.join(mdir, "drive", "refused.json")):
        cause, detail = "CONDUCTORS", entry.load(os.path.join(mdir, "drive", "refused.json"))["sub"]
    else:
        sub = (entry.load(os.path.join(mdir, "lib", "legs.json")).get("refused") or {}).get("sub")
        cause, detail = ("OWNERSHIP" if sub == "OWNERSHIP" else "MESH-GATE"), str(sub)
    if cause not in CAUSES or not all(w in DETAILS for w in detail.split("+")):
        raise Fault("UNLISTED %s %s: a refusal outside the closed lists is never stored" % (cause, detail))
    return cause, detail


def plan_row(D, rank):
    """the plan directory's row of RANK: {name, problem (absolute), supersedes, row (its plan row file)}."""
    me = [r for r in samples.plan_rows(D) if r["rank"] == rank]
    if len(me) != 1:
        raise samples.Refused("RANK: the plan %s holds rank %r %d times" % (D, rank, len(me)))
    return dict(me[0], problem=os.path.join(D, me[0]["problem"]))


class Steps:
    """the steps of one prepare (the builders' own step functions, one Namespace each), their lines and walls."""

    def __init__(self):
        self.walls, self.details = {}, {}

    def run(self, fn, wall_name, **kw):
        t0 = time.time()
        step, word, m, detail = fn(Namespace(**kw))
        self.walls[wall_name], self.details[wall_name] = round(time.time() - t0, 2), detail
        print("%s %s %s %s" % (step, word, m, detail), flush=True)
        return word


def not_built_row(M, mdir, r, solver):
    """M/not-built.tsv (P10BC-R157 C): ONE row of the list's 21 columns, no configuration: the model, kind, basis, problem,
    the entry's parent (col 16: the plan row's version names its recipe, devcut.entry.recipe_version_of) and the solver."""
    pe, name = entry.read_problem(r["problem"]), os.path.basename(M)
    parent = "3d/%s/%s/%s/%s" % (pe["key"], entry.recipe_version_of(mdir, r["row"]), entry.profile_stamp(pe["profile"]),
                                 recipe.LIMIT_FORM)
    row = dict(name=name, config="", layout="", limit_min=0, peak_gb=0, expected_gb=0, largest_gb=0, expect="", fetch="",
               est_min=0, model=name, level=0, kind=buildlist.KIND, basis=os.path.join(mdir, "drive", "basis.npz"),
               problem=r["problem"], entry=parent, supersedes=r["supersedes"] or "", unknowns="", sample="-", solver=solver)
    buildlist.write(os.path.join(M, "not-built.tsv"), [row])


def far_net_row(D, K, rv, s):
    """THE POST-SOLVE NET'S READER: the plan D's optional recipe.FAR_NET_FILE ({"ranks": [{"rank", "asked", "cause"}]}: the
    models whose far check missed, the form each was built in and the miss's chain; written by the build's driver): rank
    K's row, or None (no file; K not in it). Refused by name (FAR-NET): a file not of that form, a plan of today's recipe
    RV, a rank not in the plan's samples S or twice, a row whose build was by today's far mesh (already built by the net)."""
    p = os.path.join(D, recipe.FAR_NET_FILE)
    if not os.path.isfile(p):
        return None
    try:
        rows = entry.load(p)["ranks"]
        ranks = [x["rank"] for x in rows]
        malformed = [x for x in rows if not (type(x["rank"]) is int and isinstance(x["asked"], str)
                                             and isinstance(x["cause"], str))]
    except (ValueError, KeyError, TypeError) as e:
        raise samples.Refused("FAR-NET: %s is not of the form {ranks: [{rank, asked, cause}]} (%s)" % (p, e))
    netted = [x["rank"] for x in rows if x["asked"] not in (recipe.FAR_LAW, recipe.FAR_FACED_SHEET)]
    for why, bad in (("rows not of the form {rank, asked, cause}", malformed),
                     ("a plan of today's recipe " + rv, rv != recipe.RECIPE_VERSION_FAR),
                     ("ranks not in the plan", sorted(set(ranks) - {m["rank"] for m in s["models"]})),
                     ("ranks twice", sorted({k for k in ranks if ranks.count(k) > 1})),
                     ("ranks already built by the net", netted)):
        if bad:
            raise samples.Refused("FAR-NET: %s: %s%s" % (p, why, "" if bad is True else " %s" % bad))
    return next((x for x in rows if x["rank"] == K), None)


def prepare(D, K, M, S, solver=None, entry_version=None, fill=False, device_root=None):
    """the model of plan rank K of D into the new folder M (its legs' run folder S; FILL: the plan's --fill; DEVICE_ROOT: the
    folder its set's device is found in by the plan's sha256, samples.device_of): (the result line, its Steps)."""
    D, M, S = (os.path.abspath(x) for x in (D, M, S))
    if os.path.lexists(M):
        raise samples.Refused("MODEL-DIR: %s exists: prepare writes a new folder" % M)
    solver = solver or recipe.LINEAR_SOLVER_3D
    s = samples.load(D, solver)
    rv = recipe.recipe_of_plan(s)   # the recipe the plan names (the far recipe only where named)
    far = {"recipe": rv} if rv == recipe.RECIPE_VERSION_FAR else {}
    if far:
        print("RECIPE %s asked by the plan %s" % (rv, D), flush=True)
    m, r = samples.model_of(s, K), plan_row(D, K)
    net = far_net_row(D, K, rv, s)   # the post-solve net: this rank built by today's far mesh with the cure
    if net:
        far["far_net"] = net
        print("FAR-NET rank %d by today's far mesh with the cure (asked %s, cause %s)" % (K, net["asked"], net["cause"]),
              flush=True)
    p, want = r["row"].get("problem"), entry_version or recipe.ENTRY_VERSION   # P10BC-R163 (m4): never another silently
    if (2 if isinstance(p, dict) and set(entry.entrycheck.PROBLEM_BOX) <= set(p) else 1) != want:
        raise samples.Refused("ENTRY-VERSION: rank %d's plan row is not of version %d (the version asked: default "
                              "devcut.recipe.ENTRY_VERSION; another only by --entry-version)" % (K, want))
    dev, name, st, t0 = samples.device_of(s, m, device_root), os.path.basename(M), Steps(), time.time()
    os.makedirs(M)
    lv = ",".join(recipe.CORNER_LEVELS)

    def mesh(mdir, levels, cs=None, first=None):
        return st.run(BL.step_mesh, "mesh" if first is None else "mesh-second", model=mdir, device=dev, problem=r["problem"],
                      levels=levels, label=name, test=False, check_sample=cs, first=first, **far)

    def ended(mdir):
        cause, detail = not_built(mdir)
        not_built_row(M, mdir, r, solver)
        return "NOT-BUILT %s %s %s" % (name, cause, detail), st
    if mesh(M, lv) != "OK":
        return ended(M)
    b = entry.load(os.path.join(M, "build.json"))
    if bool(b["junction_gap_class"]) != bool(m["class"]):
        raise Fault("SAMPLE-CLASS: the build's junction-gap class %s, the samples' %s" % (b["junction_gap_class"], m["class"]))
    thick = {k: v for k, v in (b.get("meshes") or {}).items() if k.startswith("thick-")}
    cx = samples.check_extract(os.path.join(M, "samples", "check.json"), s, m, M, thick if m["check"] else {})
    planned, second = M, None
    if m["check"]:                                     # its second build with the third level (P10BC-R104 (3))
        try:
            mesh(os.path.join(M, SECOND), lv + "," + buildlist.THIRD_LEVEL, cx, M)
            planned = os.path.join(M, SECOND)
            third = entry.load(os.path.join(planned, "build.json"))["check_sample"]["third_level"] or {}
            if set(str(third.get("reason")).split("+")) & set(FAULTS):   # P10BC-R165 (2): a fault, never the level's gate
                raise Fault("THIRD-LEVEL %s: the check sample's third level %s" % (third["reason"], third["tag"]))
        except BL.StepRefused as x:                    # CHECK-SAMPLE-MESH / -FRONT: the first build planned with its record
            if not str(x).startswith(("CHECK-SAMPLE-MESH", "CHECK-SAMPLE-FRONT")) or not os.path.isfile(
                    os.path.join(M, SECOND, "build.json")):
                raise
            if not entry.load(os.path.join(M, SECOND, "build.json"))["built"]:
                not_built(os.path.join(M, SECOND))     # a fault in the second build is a fault (raises), never a record
            second = os.path.join(M, SECOND)
            print("MESH REFUSED %s %s" % (second, str(x)[:300]), flush=True)
    pb = entry.load(os.path.join(planned, "build.json"))
    counts = {x["tag"]: x.get("thick_counts") for x in pb.get("sizes") or []}.get(pb["base"]["final_tag"])
    ccx = samples.count_extract(os.path.join(M, "samples", "count.json"), s, m, planned,
                                buildlist.unknowns(counts, configure.ORDER), buildlist.NODE_TABLES[solver])
    if st.run(BL.step_configure, "configure", model=planned, problem=r["problem"], test=False, entry_version=None,
              solver=solver, count_sample=ccx, run_dir=S, run_mesh_dir=None) != "OK":
        return ended(planned)
    st.run(BL.step_traces, "traces", model=planned)
    gx = samples.gap_extract(os.path.join(M, "samples", "gap.json"), s, m, planned) if pb.get("gap_check") else None
    st.run(BL.step_plan, "plan", model=planned, problem=r["problem"], test=False, prefix=name, form=recipe.LIMIT_FORM,
           supersedes=r["supersedes"] or None, node_table=None, solver=solver, gap_sample=gx, check_sample=cx, second=second,
           fill=fill)
    if planned != M:
        shutil.copyfile(os.path.join(planned, "build-list.tsv"), os.path.join(M, "build-list.tsv"))
    with open(os.path.join(M, "build-list.tsv")) as f:
        n = sum(1 for x in f if x.strip())
    st.walls["all"] = round(time.time() - t0, 2)
    return "PREPARED %s rows=%d" % (name, n), st


def causes_lines():
    """prepare --causes: the closed lists and the map (the driver's breaker counts by the pair CAUSE, DETAIL)."""
    return (["CAUSES %s" % " ".join(CAUSES)] + ["DETAIL %s %s" % kv for kv in sorted(DETAILS.items())] +
            ["FAULTS %s" % " ".join(FAULTS),
             "LINES PREPARED <model> rows=<n> | NOT-BUILT <model> <CAUSE> <DETAIL> (exit 0); a mesh gate's DETAIL is its failed "
             "gates joined by '+' (each a DETAIL); any other line or exit is a fault (2 refused input, 3 fault, 1 exception)"])


def main(argv):
    ap = argparse.ArgumentParser(prog="python -m devcut.build_library prepare", description=__doc__.split("\n")[0])
    ap.add_argument("--plan-dir", type=os.path.abspath)
    ap.add_argument("--rank", type=int)
    ap.add_argument("--model-dir", type=os.path.abspath, help="a NEW folder (the driver's <root>/prepare/<P>-<row name>)")
    ap.add_argument("--run-dir", help="the legs' run folder on the cluster (the driver's stage folder of the model)")
    ap.add_argument("--solver", choices=recipe.LINEAR_SOLVERS_3D, default=None)
    ap.add_argument("--entry-version", type=int, choices=(1, 2), default=None,
                    help="a plan row of another version than devcut.recipe.ENTRY_VERSION is refused unless asked here")
    ap.add_argument("--causes", action="store_true", help="print the closed lists of causes, details and faults")
    ap.add_argument("--fill", action="store_true", help="the plan step's --fill (est_min the fill where it was measured)")
    ap.add_argument("--device-root", type=os.path.abspath, default=None,
                    help="the folder holding the plan's devices by their file names, each checked by the plan's sha256 "
                         "(a plan made on another host; default: the path the samples step recorded)")
    a = ap.parse_args(argv)
    if a.causes:
        print("\n".join(causes_lines()))
        return 0
    if None in (a.plan_dir, a.rank, a.model_dir, a.run_dir):
        ap.error("--plan-dir, --rank, --model-dir and --run-dir are required")
    name = os.path.basename(a.model_dir)
    try:
        line, st = prepare(a.plan_dir, a.rank, a.model_dir, a.run_dir, a.solver, a.entry_version, a.fill, a.device_root)
    except Fault as x:
        print("PREPARE FAULT %s %s" % (name, str(x)[:600].replace("\n", " ")))
        return 3
    except (samples.Refused, BL.StepRefused, entry.InputRefused) as x:   # P10BC-R170: a typed refusal of the plan's inputs
        print("PREPARE REFUSED %s %s" % (name, str(x)[:600].replace("\n", " ")))
        return 2
    except (BL.traces.RefusedInput, KeyError, ValueError) as x:   # untyped: refused before M exists, else a fault (R170)
        if os.path.lexists(a.model_dir):   # M exists (prepare refuses an existing M first): the builders' own making
            print("PREPARE FAULT %s %s %s" % (name, type(x).__name__.upper(), str(x)[:600].replace("\n", " ")))
            return 3
        print("PREPARE REFUSED %s %s" % (name, str(x)[:600].replace("\n", " ")))
        return 2
    except OSError as x:   # P10BC-R165 (3) m4: the host's (EACCES, EISDIR, ENOSPC, a file gone), never a refused input
        print("PREPARE FAULT %s OSERROR %s" % (name, str(x)[:600].replace("\n", " ")))
        return 3
    use = [resource.getrusage(w).ru_maxrss / 1e6 for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    records.write_json(os.path.join(a.model_dir, "prepare.json"), dict({
        "plan_dir": a.plan_dir, "rank": a.rank, "run_dir": a.run_dir, "solver": a.solver or recipe.LINEAR_SOLVER_3D,
        "result": line, "walls_s": st.walls, "peak_rss_gb": {"self": round(use[0], 3), "children": round(use[1], 3)},
        "est_min": st.details.get("plan", "").partition("EST-MIN ")[2] or None},   # the plan's one line: FILL or UPPER
        **({} if a.device_root is None else {"device_root": a.device_root})))   # recorded where given only
    print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
