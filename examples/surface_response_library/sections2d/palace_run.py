# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Run Palace on a section leg and read its response matrices.

The Palace executable and its MPI launcher are the caller's: palace is the binary's path,
launcher the launcher's argv up to the rank count (["mpirun", "-n"] by default), lib an
optional directory put first on LD_LIBRARY_PATH (a bundled binary). One thread a rank. The
peak memory is the summed RSS of the run's process tree, sampled every 0.25 s (Linux /proc).
"""

import csv
import json
import os
import subprocess
import time

import numpy as np

LAUNCHER = ("mpirun", "-n")


class Launch(RuntimeError):
    """THE VEHICLE'S CAUSE LAUNCH (SS-R3; design sec-scale 3 B3): a run that ended with a return code
    other than 0 (rc None: the launcher could not be started) having written no Palace record (no
    palace.json in its configuration's Problem.Output): Palace did not run; not a signal, not SOLVE."""

    def __init__(self, rc, wall_s, why):
        super().__init__(why)
        self.rc, self.wall_s = rc, wall_s


def palace_record(cfg_path):
    """The path of the run's Palace record: palace.json in the configuration's Problem.Output."""
    with open(cfg_path) as f:
        out = json.load(f)["Problem"]["Output"]
    return os.path.join(os.path.dirname(os.path.abspath(cfg_path)), out, "palace.json")


def _tree_rss(root):
    """The summed resident memory (bytes) of root and all its descendants."""
    kids, rss = {}, {}
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                with open("/proc/%s/stat" % d) as f:
                    st = f.read().rsplit(")", 1)[1].split()
                kids.setdefault(int(st[1]), []).append(int(d))
                rss[int(d)] = int(st[21]) * os.sysconf("SC_PAGE_SIZE")
            except (OSError, IndexError, ValueError):
                pass
    tot, todo = 0, [root]
    while todo:
        p = todo.pop()
        tot += rss.get(p, 0)
        todo += kids.get(p, [])
    return tot


def run(
    cfg_path, palace, nproc=4, launcher=LAUNCHER, lib=None, log="palace.log", timeout_s=3600
):
    """One Palace run in the configuration's directory: (return code, wall s, peak GB). A
    run past timeout_s is killed (its return code then reports the signal). Raises Launch
    when the run wrote no Palace record (palace_record), whatever its return code: Palace
    never started (ruling P10S-R4: a launcher that exits 0 without Palace is LAUNCH too)."""
    env = dict(os.environ, OMP_NUM_THREADS="1")
    if lib:
        env["LD_LIBRARY_PATH"] = str(lib) + ":" + os.environ.get("LD_LIBRARY_PATH", "")
    cmd = list(launcher) + [str(nproc), str(palace), os.path.basename(cfg_path)]
    cwd = os.path.dirname(os.path.abspath(cfg_path))
    record = palace_record(cfg_path)
    t0, peak = time.time(), 0
    with open(os.path.join(cwd, log), "w") as f:
        try:
            p = subprocess.Popen(
                cmd,
                cwd=cwd,
                stdout=f,
                stderr=subprocess.STDOUT,
                env=env,
                stdin=subprocess.DEVNULL,
            )
        except OSError as err:  # the launcher is no program that can be started here
            raise Launch(None, time.time() - t0, "the launcher did not start: %s" % err)
        while p.poll() is None:
            peak = max(peak, _tree_rss(p.pid))
            if time.time() - t0 > timeout_s:
                p.kill()
            time.sleep(0.25)
    if not written_since(record, t0):
        raise Launch(p.returncode, time.time() - t0, "rc %d with no Palace record" % p.returncode)
    return p.returncode, time.time() - t0, peak / 2**30


def written_since(path, t0):
    """A file written by this run: present with its time at or after the launch (a file's
    clock is the kernel's coarse one: 1 s of slack)."""
    return os.path.isfile(path) and os.path.getmtime(path) >= t0 - 1.0


def ended_by_signal(rc):
    """A launcher reports a rank's signal as 128 + n; a run killed here returns -n."""
    return rc > 128 or rc < 0


def read_matrix(path, col, n, key=("interface",)):
    """{key value: (n, n) symmetric matrix of column col} from a Palace response-matrix CSV
    (basis indices from 1)."""
    out = {}
    with open(path) as f:
        rows = list(csv.reader(f))
    hdr = [h.strip() for h in rows[0]]
    ci = {h.split(" ")[0].split("(")[0]: k for k, h in enumerate(hdr)}
    for r in rows[1:]:
        k = tuple(int(float(r[ci[x]])) for x in key)
        i, j = int(float(r[ci["basis_i"]])) - 1, int(float(r[ci["basis_j"]])) - 1
        Q = out.setdefault(k, np.zeros((n, n)))
        Q[i, j] = Q[j, i] = float(r[hdr.index(col)])
    return out
