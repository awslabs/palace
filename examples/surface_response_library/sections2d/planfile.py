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
prints PLANFILE OK <out> reps=N problems=M sha256=<the file's sha256> wall=<s> peak_gb=<GB>
(rc 0), or PLANFILE REFUSED-INPUT (why) (rc 2).
"""

import argparse
import hashlib
import json
import os
import resource
import time

import numpy as np

from keys.plan3d import MATCHING_TOLERANCE_R, PLANNING_MARGIN

from . import buildlist as BL
from . import plan as PL
from . import smp as S
from . import stations as STN

RADIUS_R = MATCHING_TOLERANCE_R - MATCHING_TOLERANCE_R / PLANNING_MARGIN  # t - t / 8
RUN_FIELDS = ("wall_s", "peak_gb_self_child", "pid", "nproc")  # the run's own: printed, not written


def plan_file(stations_dir, record_dir, nproc=1):
    """(PLAN.json's content, the plan's run fields) of one chip's station file and record. The
    cover's weights are the SECTION stations' alone (claim kind T1, a section home's stretch:
    the plan of record, P10BC-R80 (4), R82 (1)): a 3D claim's stations are its model's to serve
    (the order of serving, P10BC-R15); a problem only 3D stations hold is not covered."""
    st = STN.read(stations_dir, S.R_UM, MATCHING_TOLERANCE_R)
    STN.read_record(st, record_dir)
    fold = STN.fold(st, BL.PROCESS)
    po, on = fold["problem_of"], st.a["claim_kind"] == STN.CLAIM_T1
    on = on & (po >= 0)
    w = np.bincount(po[on], weights=st.weight_quanta()[on], minlength=len(fold["shas"])).astype(np.int64)
    sel = np.flatnonzero(w > 0).tolist()
    res = PL.plan([fold["smps"][i] for i in sel], [fold["shas"][i] for i in sel], w[sel], RADIUS_R, nproc=nproc)
    record = {k: v for k, v in res["record"].items() if k not in RUN_FIELDS}
    doc = dict(reps=res["reps"], record=record, radius_R=RADIUS_R, t_R=MATCHING_TOLERANCE_R)
    doc.update(problems=len(fold["shas"]), problems_section=len(sel))
    return doc, {k: res["record"].get(k) for k in RUN_FIELDS}


def write(out, doc):
    """PLAN.json as <out>.partial, renamed (sorted keys, one line); returns its sha256."""
    data = (json.dumps(doc, sort_keys=True) + "\n").encode()
    with open(out + ".partial", "wb") as f:
        f.write(data)
    os.replace(out + ".partial", out)
    return hashlib.sha256(data).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m sections2d.planfile", description=__doc__.split("\n\n")[0])
    ap.add_argument("--stations", required=True, help="the station file's directory (stations.read)")
    ap.add_argument("--record", required=True, help="the station record's directory (stations.read_record)")
    ap.add_argument("--out", required=True, help="PLAN.json (a new file)")
    ap.add_argument("--nproc", type=int, default=1, help="the plan's weight-pass workers")
    a = ap.parse_args(argv)
    if os.path.exists(a.out):
        print("PLANFILE REFUSED-INPUT (OUT: %s exists: a plan file is written once)" % a.out)
        return 2
    t0 = time.time()
    try:
        doc, run = plan_file(a.stations, a.record, a.nproc)
    except (OSError, ValueError, STN.StationRefused) as err:
        print("PLANFILE REFUSED-INPUT (%s: %s)" % (type(err).__name__, err))
        return 2
    sha = write(a.out, doc)
    peak = max(resource.getrusage(w).ru_maxrss for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)) / 2**20
    print("PLANFILE OK %s reps=%d problems=%d sha256=%s wall=%.0fs peak_gb=%.2f"
          % (a.out, len(doc["reps"]), doc["record"]["members"], sha, time.time() - t0, peak))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
