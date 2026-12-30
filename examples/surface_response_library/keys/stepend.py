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
import signal
import tempfile
import threading
import time
import uuid

STEP_NAMES = ("device", "poolpreflight", "plan3d", "samples", "planfile", "buildlist")
DISK_FULL_ERRNOS = (errno.ENOSPC, errno.EDQUOT)
SIGTERM_RC = 128 + signal.SIGTERM   # 143: the shell's code of a process ended by SIGTERM (SIGINT 130, SIGHUP 129)
STOP_SIGNALS = (signal.SIGTERM, signal.SIGINT, signal.SIGHUP)   # a launcher's stop, Ctrl-C, a terminal closed


class Stopped(SystemExit):
    """the step stopped by a stop signal (STOP_SIGNALS): raised in its main thread, it ends the step through the same
    finally blocks as an error (its workers' process groups killed, no half-written file); its code 128 + the signal
    (SIGTERM_RC for SIGTERM), its signal's name SIGNAME (the STOPPED word's)."""

    def __init__(self, code=SIGTERM_RC, signame="SIGTERM"):
        super().__init__(code)
        self.signame = signame


def _stop(signum, frame):
    hold_stops()   # one stop: another stop signal while the step ends is ignored
    raise Stopped(128 + signum, signal.Signals(signum).name)


def stop_on_signals():
    """the stop signals raised as Stopped in this (main) thread from now on: SIGTERM always, SIGINT and SIGHUP unless
    ignored already (a background job's SIGINT, nohup's SIGHUP stay ignored); returns the handlers before
    (restore_signals')."""
    if threading.current_thread() is not threading.main_thread():
        return None
    return {s: signal.signal(s, _stop) or signal.SIG_DFL for s in STOP_SIGNALS   # None: a handler not set from Python
            if s == signal.SIGTERM or signal.getsignal(s) is not signal.SIG_IGN}


def restore_signals(before):
    for s, handler in (before or {}).items():
        signal.signal(s, handler)


def hold_stops():
    """the stop signals ignored from here where the step's own handler is set (stop_on_signals', from the main thread;
    elsewhere nothing changes): what is left of the step, its END line above all, is not cut; a step's finally begins
    with it inside a try of its own, so that a stop which comes before it takes effect is raised there and still ends
    with the END line (restore_signals sets the handlers before back)."""
    if threading.current_thread() is threading.main_thread():
        for s in [s for s in STOP_SIGNALS if signal.getsignal(s) is _stop]:
            signal.signal(s, signal.SIG_IGN)


def disk_full(x):
    """X a write's error of a full disk or a full quota (the steps' one word for it: DISK-FULL)."""
    return isinstance(x, OSError) and x.errno in DISK_FULL_ERRNOS


def scratch_name(prefix, parent=None):
    """a new folder's path under PARENT (default the system's temporary directory), named and not made: the caller makes
    it (os.mkdir) inside the try whose finally removes it, so that a stop at any point between leaves no folder."""
    return os.path.join(parent or tempfile.gettempdir(), prefix + uuid.uuid4().hex[:16])


def replace_whole(path, write, suffix=".new", mode="wb", final=False):
    """PATH written by WRITE(file) as PATH + SUFFIX, synced, then renamed: a write that fails or is stopped (a full disk,
    SIGTERM) leaves neither a half-written PATH nor its temporary file (a SIGKILL leaves the latter to the next start).
    FINAL (a step's own file): stops ignored from just before the rename (hold_stops): once the file is whole the step
    ends as it would have (its record removed, its words, rc 0), never 143 with a whole file."""
    tmp = path + suffix
    try:
        with open(tmp, mode) as f:
            write(f)
            f.flush()
            os.fsync(f.fileno())
        final and hold_stops()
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
