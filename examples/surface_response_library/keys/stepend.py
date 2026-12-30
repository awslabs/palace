# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE LAST LINE OF A STEP OF THE PLAN PHASE, for a harness that launches the steps and reads how each ended:

    STEP <name> END rc=<n> done=<k> total=<n> wall=<s>

rc: the step's exit code (0 only with its output written whole; a step stopped part-way exits non-zero); done of total:
the step's own units (devcut samples: models cut of the plan's models; sections2d.planfile: members served of members, or,
stopped part-way, the units of the phase it reached as its FAILED line names them;
keys.plan3d: models listed; sections2d.buildlist: rows listed; devcut device and keys.poolpreflight: files written of
one); wall: whole seconds since the step's start. The step's own lines (OK, REFUSED, FAILED) come before it. A step's files
are written whole (replace_whole); a full disk is the word DISK-FULL in every step."""
import errno
import os
import time

STEP_NAMES = ("device", "poolpreflight", "plan3d", "samples", "planfile", "buildlist")
DISK_FULL_ERRNOS = (errno.ENOSPC, errno.EDQUOT)


def disk_full(x):
    """X a write's error of a full disk or a full quota (the steps' one word for it: DISK-FULL)."""
    return isinstance(x, OSError) and x.errno in DISK_FULL_ERRNOS


def replace_whole(path, write, suffix=".new", mode="wb"):
    """PATH written by WRITE(file) as PATH + SUFFIX, synced, then renamed: a write that fails or is stopped (a full disk,
    SIGTERM) leaves neither a half-written PATH nor its temporary file (a SIGKILL leaves the latter to the next start)."""
    tmp = path + suffix
    try:
        with open(tmp, mode) as f:
            write(f)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def end_line(name, rc, done, total, t0):
    """the line of step NAME (one of STEP_NAMES) that began at time T0 (time.time())."""
    if name not in STEP_NAMES:
        raise ValueError("STEP: %r is not a step of the plan phase (%s)" % (name, ", ".join(STEP_NAMES)))
    return "STEP %s END rc=%d done=%d total=%d wall=%.0f" % (name, rc, done, total, time.time() - t0)


def print_end(name, rc, done, total, t0):
    print(end_line(name, rc, done, total, t0), flush=True)
