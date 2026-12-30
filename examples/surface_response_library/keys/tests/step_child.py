# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A PLAN-PHASE STEP RUN WITH A FAILURE PLANTED, for the cases that read the process table after it (test_step_processes):

    python -B -m keys.tests.step_child        (the environment's STEP_CHILD = STEP:WHAT:DIR)

STEP samples (2 forked workers) or planfile (2 spawned workers); every unit starts a child process (a mesher's stand-in,
asleep), names it in DIR/pids/<worker pid>.pid and sleeps, but the first unit (the plan's first model or job), once two
units have their child: WHAT dead: kills its own worker; error: raises; full: returns (its result's write then meets a
full disk); wait: sleeps too (the case stops the step). The plant is made at this module's import, so a spawned worker
(which imports it again as its main module) has it too."""
import os
import signal
import subprocess
import sys
import time

WHAT = os.environ.get("STEP_CHILD", "::").split(":", 2)
_KEYS = {}


def _first_unit(make, first):
    """the plant: the child started and named; the first unit's WHAT once two units have their child; else asleep."""
    d = os.path.join(WHAT[2], "pids")
    c = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"])
    with open(os.path.join(d, "%d.new" % os.getpid()), "w") as f:
        f.write("%d %d" % (os.getpid(), c.pid))
    os.replace(os.path.join(d, "%d.new" % os.getpid()), os.path.join(d, "%d.pid" % os.getpid()))
    t0 = time.time()
    while first and len([f for f in os.listdir(d) if f.endswith(".pid")]) < 2 and time.time() - t0 < 60:
        time.sleep(0.05)
    if first and WHAT[1] == "dead":
        os.kill(os.getpid(), signal.SIGKILL)
    if first and WHAT[1] == "error":
        raise RuntimeError("a unit's own error (planted)")
    if first and WHAT[1] == "full":
        return make()
    time.sleep(600)


def planted_cut(dev, P, tmp, name):
    from devcut.tests.test_samples_resume import cut_standin
    return _first_unit(lambda: cut_standin(dev, P, tmp, name), name == "r00000")


def planted_store_keys(job):
    return _first_unit(lambda: _KEYS["store_keys"](job), job[0] == 0)


if WHAT[0] == "planfile":
    from sections2d import plan as _PL
    _KEYS["store_keys"], _PL._store_keys, _PL.WEIGHT_JOB = _PL._store_keys, planted_store_keys, 1


def main():
    from keys.tests import fulldisk
    os.makedirs(os.path.join(WHAT[2], "pids"), exist_ok=True)
    room = fulldisk.full("weights-0-1.npy.new" if WHAT[0] == "planfile" else ".resume.new", 0) if WHAT[1] == "full" else None
    if WHAT[0] == "samples":
        from devcut import samples
        from devcut.tests.test_samples import device, plan_dir
        from devcut.tests.test_samples_resume import patches
        D = plan_dir(os.path.join(WHAT[2], "plan"), ["window-plain", "corner-compound"] * 3)
        dev = device(os.path.join(WHAT[2], "d.npz"), "a" * 64)
        for p in patches(cut=planted_cut, every=0.0):
            p.start()
        argv, run = ["--plan-dir", D, "--device", dev, "--workers", "2"], samples.main
    else:
        from sections2d import planfile
        from sections2d.tests.test_planfile import station_files
        st_dir, rec_dir = station_files(WHAT[2])
        argv = ["--stations", st_dir, "--record", rec_dir, "--out", os.path.join(WHAT[2], "PLAN.json"), "--nproc", "2"]
        run = planfile.main
    if room is None:
        return run(argv)
    with room:
        return run(argv)


if __name__ == "__main__":
    raise SystemExit(main())
