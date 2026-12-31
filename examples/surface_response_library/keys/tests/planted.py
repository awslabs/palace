# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A PLAN-PHASE STEP'S COMMAND RUN WITH A STOP PLANTED AT A LINE OF ITS OWN, for the cases that read how it ends
(test_step_stops):

    python -B -m keys.tests.planted MODULE NEEDLE SIGNAL ARGS...

MODULE's main(ARGS, restore=False) is run as the command runs it (its stops held to the exit; its return the exit
code); SIGNAL (TERM, INT, HUP) is sent to this
process when its main thread first reaches the one line of MODULE's file (of its function PLANTED_FUNCTION, from the
environment, where one is named) whose text holds NEEDLE (sys.settrace: the handler then runs where Python next checks
for signals, as a launcher's stop that lands there would). The command starts
with a foreground job's dispositions (SIGINT Python's own handler, SIGHUP the default) whatever the test's own process
inherited (a background job ignores SIGINT), but for the environment's PLANTED_IGNORED (TERM, INT, HUP): ignored, as
a launcher's job may inherit it (nohup)."""
import importlib
import inspect
import os
import signal
import sys


def plant(path, needle, signum, span=None):
    with open(path) as f:
        at = [k for k, text in enumerate(f, 1) if needle in text and (span is None or k in span)]
    if len(at) != 1:
        raise SystemExit("PLANT: %r is on %d lines of %s, not one" % (needle, len(at), path))
    me, sent = os.getpid(), []

    def local(frame, event, arg):
        if event == "line" and frame.f_lineno == at[0] and not sent:
            sent.append(at[0])
            os.kill(me, signum)
        return local

    sys.settrace(lambda frame, event, arg: local if os.path.abspath(frame.f_code.co_filename) == path else None)


if __name__ == "__main__":
    module, needle, sig, args = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    signal.signal(signal.SIGINT, signal.default_int_handler)
    signal.signal(signal.SIGHUP, signal.SIG_DFL)
    if os.environ.get("PLANTED_IGNORED"):
        signal.signal(getattr(signal, "SIG" + os.environ["PLANTED_IGNORED"]), signal.SIG_IGN)
    mod = importlib.import_module(module)
    fn, span = os.environ.get("PLANTED_FUNCTION"), None
    if fn:
        src, first = inspect.getsourcelines(getattr(mod, fn))
        span = range(first, first + len(src))
    plant(os.path.abspath(mod.__file__), needle, getattr(signal, "SIG" + sig), span)
    raise SystemExit(mod.main(args, restore=False))
