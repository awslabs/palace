# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE LAST LINE OF A STEP OF THE PLAN PHASE, for a harness that launches the steps and reads how each ended:

    STEP <name> END rc=<n> done=<k> total=<n> wall=<s>

rc: the step's exit code (0 only with its output written whole; a step stopped part-way exits non-zero); done of total:
the step's own units (devcut samples: models cut of the plan's models; sections2d.planfile: members served of members;
keys.plan3d: models listed; sections2d.buildlist: rows listed; devcut device and keys.poolpreflight: files written of
one); wall: whole seconds since the step's start. The step's own lines (OK, REFUSED) come before it."""
import time

STEP_NAMES = ("device", "poolpreflight", "plan3d", "samples", "planfile", "buildlist")


def end_line(name, rc, done, total, t0):
    """the line of step NAME (one of STEP_NAMES) that began at time T0 (time.time())."""
    if name not in STEP_NAMES:
        raise ValueError("STEP: %r is not a step of the plan phase (%s)" % (name, ", ".join(STEP_NAMES)))
    return "STEP %s END rc=%d done=%d total=%d wall=%.0f" % (name, rc, done, total, time.time() - t0)


def print_end(name, rc, done, total, t0):
    print(end_line(name, rc, done, total, t0), flush=True)
