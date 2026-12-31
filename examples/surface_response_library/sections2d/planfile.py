# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE CHIP'S SECTION PLAN FILE (ruling P10S-R3): PLAN.json, the input of the sections' build
list (buildlist --plan), written from a chip's station file and its station record by the
product's own steps: stations.read and read_record at the matching tolerance t, stations.fold
under the builder's process of record (buildlist.PROCESS: the list's own reading, so every
representative is a problem the list finds), and ONE plan.plan call on the fold's problems that
SECTION stations hold, weighed by those stations alone (claim kind T1: the plan of record,
P10BC-R80 (4); a 3D claim's stations are its model's), at t - t / 8 (keys.plan3d's
PLANNING_MARGIN: the stations lie within t / 8 of what they stand for),
no seeds. The file holds the representatives [{sha, rank, seed}] and the plan's record without
its run's own fields (wall times, memory, pid, nproc: printed, not written), so equal inputs
give equal bytes; it is written as <out>.partial and renamed, never over an existing file.

A module of its own beside buildlist (not a subcommand of plan): plan is the cover alone and
reads no file; this command, like buildlist, reads a chip's station files and writes one file.

usage: python -m sections2d.planfile --stations DIR --record DIR --out PLAN.json [--nproc N]
   or: python -m sections2d.planfile --set LABEL STATIONS RECORD [--set ...] --out PLAN.json [--nproc N]
THE POOLED PLAN (P10BC-R142 (2); decision 2544 (9): one library holds both chips): several station sets, each with a
label that is the caller's (keys.poolpreflight's rule: at most 16 characters, no slash), make ONE plan (plan_sets):
the sets are taken in the order of their labels whatever the order of the options, a problem common to the sets is
one member (its weight the sum of the sets' integer quanta), the ranks are those of the one cover (unique; equal
inputs give equal bytes); each representative names 'serves' {label: quanta} and the file 'sets'. One set alone, in
either form, writes the plan file of before byte for byte (no label is written).
prints PLANFILE OK <out> reps=N problems=M sha256=<the file's sha256> wall=<s> peak_gb=<GB>
(rc 0), or PLANFILE REFUSED-INPUT (why) or PLANFILE FAILED DISK-FULL (why) (rc 2), or PLANFILE FAILED WORKER-DIED (why)
phase=<p> done=<k> of <n> kept (rc 1; a job's own error alike, with its traceback), or PLANFILE STOPPED <SIGTERM, SIGINT
or SIGHUP> phase=<p> done=<k> of <n> kept (rc 143, 130, 129); then, the last line, STEP planfile END rc=<n>
done=<members served> total=<members> wall=<s>. A stopped call leaves <out>.resume; the next call
with the same inputs takes up its work (plan.ResumeRecord); a progress line every minute on stderr.
"""

import argparse
import hashlib
import json
import os
import resource
import shutil
import time

import numpy as np

from keys import stepend
from keys.workers import WorkerDied, WorkerError
from keys.plan3d import MATCHING_TOLERANCE_R, PLANNING_MARGIN

from . import buildlist as BL
from . import plan as PL
from . import stations as STN

RADIUS_R = MATCHING_TOLERANCE_R - MATCHING_TOLERANCE_R / PLANNING_MARGIN  # t - t / 8
RUN_FIELDS = ("wall_s", "peak_gb_self_child", "pid", "nproc")  # the run's own: printed, not written
RESUME_SUFFIX = ".resume"  # <out>.resume: the plan's resume record (sections2d.plan.ResumeRecord) until the file is whole


def plan_file(stations_dir, record_dir, nproc=1, resume_dir=None, progress=None):
    """(PLAN.json's content, the plan's run fields) of one chip's station file and record: plan_sets of that one set
    (its bytes those of the plan file before pooling, P10BC-R142 (2)). The cover's weights are the SECTION stations'
    alone (claim kind T1, a section home's stretch: the plan of record, P10BC-R80 (4), R82 (1)): a 3D claim's stations
    are its model's to serve (the order of serving, P10BC-R15); a problem only 3D stations hold is not covered."""
    return plan_sets([(None, stations_dir, record_dir)], nproc, resume_dir, progress)


def members(F):
    """(the indices, the weights) of the folded sets F's members that a plan is of: those of positive weight."""
    w = sum(F["weight"].values())
    return np.flatnonzero(w > 0).tolist(), w


def whole_beside_record(out, sets, state):
    """rc 0 where OUT exists beside its resume record: a call was ended (a SIGKILL) between the file's rename and the
    record's removal. OUT is whole, since only run_step's last rename makes it, after the plan, and the record is removed
    next; it is of this call's inputs when the record's binding.json is this call's (plan.plan_binding of the members
    plan_sets plans, as plan.plan binds its record: the test a restart makes): the record is then removed and OUT's own
    counts said. Another binding: REFUSED-INPUT (rc 2), the record kept."""
    F = BL.fold_sets(sets)
    sel, w = members(F)
    binding = PL.plan_binding([F["shas"][i] for i in sel], np.asarray(w[sel], np.int64), RADIUS_R, [], set(), PL.CR.ROLE)
    with open(os.path.join(out + RESUME_SUFFIX, "binding.json")) as f:
        if json.load(f) != json.loads(json.dumps(binding)):
            print("PLANFILE REFUSED-INPUT (OUT: %s exists beside a resume record of other inputs: a person removes them)" % out)
            return 2
    with open(out, "rb") as f:
        data = f.read()
    rec = json.loads(data)["record"]
    shutil.rmtree(out + RESUME_SUFFIX, ignore_errors=True)
    state.update(done=rec["members"] - rec["unserved"], total=rec["members"])
    print("PLANFILE OK %s sha256=%s whole (renamed before its call ended; its record removed)" % (out, hashlib.sha256(data).hexdigest()))
    return 0


def plan_sets(sets, nproc=1, resume_dir=None, progress=None):
    """(PLAN.json's content, the run fields) of SETS [(label, stations dir, record dir)] folded as one (buildlist.fold_sets:
    the sets in label order, a common problem one member weighing the sum of the sets' quanta, exact integers) and ONE
    plan.plan call on the members of positive weight. Two or more sets: each representative's 'serves' {label: the
    quanta of that set's members it serves} and 'sets' [{label, problems, problems_section, weight}]; one set: neither."""
    F = BL.fold_sets(sets)
    sel, w = members(F)
    res = PL.plan([F["smps"][i] for i in sel], [F["shas"][i] for i in sel], w[sel], RADIUS_R, nproc=nproc,
                  resume_dir=resume_dir, progress=progress)   # RESUME_DIR: plan.ResumeRecord's (a restart's work kept)
    record = {k: v for k, v in res["record"].items() if k not in RUN_FIELDS}
    doc = dict(reps=res["reps"], record=record, radius_R=RADIUS_R, t_R=MATCHING_TOLERANCE_R)
    doc.update(problems=len(F["shas"]), problems_section=len(sel))
    if len(sets) > 1:
        pooled_fields(doc, F, sel, res["rep_of"])
    return doc, {k: res["record"].get(k) for k in RUN_FIELDS}


def pooled_fields(doc, F, sel, rep_of):
    """A POOLED PLAN's own fields (P10BC-R142 (2)), in DOC: per representative 'serves' {label: quanta} (the members it
    serves, by the set whose stations hold them; a label of no such weight is not written) and 'sets'."""
    labels = sorted(F["weight"])
    serves = {r["sha"]: dict.fromkeys(labels, 0) for r in doc["reps"]}
    for k, i in enumerate(sel):
        if rep_of[k] is not None:
            for label in labels:
                serves[rep_of[k]][label] += int(F["weight"][label][i])
    for r in doc["reps"]:
        r["serves"] = {label: q for label, q in serves[r["sha"]].items() if q}
    doc["sets"] = [dict(label=label, problems=F["problems"][label], problems_section=int((F["weight"][label] > 0).sum()),
                        weight=int(F["weight"][label].sum())) for label in labels]


def write(out, doc):
    """PLAN.json as <out>.partial, renamed (sorted keys, one line; stepend.replace_whole); returns its sha256."""
    data = (json.dumps(doc, sort_keys=True) + "\n").encode()
    stepend.replace_whole(out, lambda f: f.write(data), ".partial", final=True)   # stops ignored from its rename
    return hashlib.sha256(data).hexdigest()


def main(argv=None, restore=True):
    """the step's command line; RESTORE: the caller's stop handlers set back after it (an in-process caller's); the
    command's own (False) are held from its END line to its exit, so that its exit code is its END line's rc."""
    ap = argparse.ArgumentParser(prog="python -m sections2d.planfile", description=__doc__.split("\n\n")[0])
    BL.add_set_arguments(ap)
    ap.add_argument("--out", required=True, help="PLAN.json (a new file)")
    ap.add_argument("--nproc", type=int, default=1, help="the plan's weight-pass workers")
    a = ap.parse_args(argv)
    t0, state, rc = time.time(), {"phase": "fold", "done": 0, "total": 0}, 1

    def stopped(x):   # the stop's word, with the phase it reached and the work its record keeps; its code
        print("PLANFILE STOPPED %s phase=%s done=%d of %d kept" % (x.signame, state["phase"], state["done"], state["total"]))
        return x.code
    before = None   # the handlers before (restore_signals'): set first in the try, so a stop as they are set ends by name
    try:
        before = stepend.stop_on_signals()   # a stop signal ends the step as an error does, with its END line
        rc = run_step(a, state)
    except stepend.Stopped as x:   # wherever it came (the plan, a word's handler, run_step's finally)
        rc = stopped(x)
        raise
    finally:  # the step's last line, for a harness: rc 0 only with the plan file written whole
        try:   # first in the finally: a stop that comes before hold_stops takes effect is raised here, END still follows
            stepend.hold_stops()
        except stepend.Stopped as x:
            rc = stopped(x)
            raise
        finally:
            stepend.print_end("planfile", rc, state["done"], state["total"], t0)
            restore and stepend.restore_signals(before)
    return rc


def reached(progress):
    """(phase, done, total) where a plan stopped, by its Progress (weights: its jobs; greedy: the members served of those
    to serve; fold: before either)."""
    return progress.phase, progress.done, progress.total


def run_step(a, state):
    """the command's work: PLAN.json from the sets of A, or a refusal by name (rc 2); STATE: members served of total."""
    try:
        sets = BL.sets_of(a)
    except ValueError as err:  # SET: or LABEL: (P10BC-R142 (2))
        print("PLANFILE REFUSED-INPUT (%s)" % err)
        return 2
    if os.path.exists(a.out):
        if os.path.isfile(os.path.join(a.out + RESUME_SUFFIX, "binding.json")):   # beside its record: whole_beside_record
            try:
                return whole_beside_record(a.out, sets, state)
            except (OSError, ValueError, STN.StationRefused) as err:
                print("PLANFILE REFUSED-INPUT (%s: %s)" % (type(err).__name__, err))
                return 2
        print("PLANFILE REFUSED-INPUT (OUT: %s exists: a plan file is written once)" % a.out)
        return 2
    t0, progress = time.time(), PL.Progress()
    try:
        doc, run = plan_sets(sets, a.nproc, a.out + RESUME_SUFFIX, progress)
    except (OSError, ValueError, STN.StationRefused) as err:
        word = "FAILED DISK-FULL" if stepend.disk_full(err) else "REFUSED-INPUT"   # a full disk: the steps' one word
        print("PLANFILE %s (%s: %s)" % (word, type(err).__name__, err))
        return 2
    except (WorkerDied, WorkerError) as err:   # by its word; the work made before it is kept in <out>.resume
        print("PLANFILE FAILED %s (%s) phase=%s done=%d of %d kept" % (str(err).split(":")[0], err, *reached(progress)))
        return 1
    except Exception as err:   # a job's own error: named here, then raised as before (its traceback; rc 1)
        print("PLANFILE FAILED %s (%s) phase=%s done=%d of %d kept" % (type(err).__name__, err, *reached(progress)))
        raise
    finally:
        progress.stop is None or progress.stop.set()   # the progress line's thread ends with the plan
        state.update(zip(("phase", "done", "total"), reached(progress)))   # a stop part-way: the phase it reached
    try:
        sha = write(a.out, doc)
    except OSError as err:
        if not stepend.disk_full(err):
            raise
        print("PLANFILE FAILED DISK-FULL (%s: %s)" % (type(err).__name__, err))
        return 2
    shutil.rmtree(a.out + RESUME_SUFFIX, ignore_errors=True)  # the file is whole: the plan's resume record has served
    state.update(done=doc["record"]["members"] - doc["record"]["unserved"], total=doc["record"]["members"])
    peak = max(resource.getrusage(w).ru_maxrss for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)) / 2**20
    print("PLANFILE OK %s reps=%d problems=%d sha256=%s wall=%.0fs peak_gb=%.2f"
          % (a.out, len(doc["reps"]), doc["record"]["members"], sha, time.time() - t0, peak))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(restore=False))
