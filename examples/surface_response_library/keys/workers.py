# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE WORKER PROCESSES OF A STEP OF THE PLAN PHASE (devcut samples, sections2d.planfile's weight pass): N processes of
their own, all started when the Workers are made (so before the step starts any thread of its own), each taking jobs from
one queue and making FN(job); the results come back as they are made, in any order (the step keeps them by their key).
CONTEXT 'fork': a worker inherits the caller's state as it was (its modules and loaded data); 'spawn': a worker starts
clean and runs INIT(*INITARGS) first. A WORKER THAT DIES (a signal, the memory killer, a crash of the interpreter) ends the
step by name, WorkerDied, within WATCH_S seconds: never a wait without end. An error FN raises comes back and is raised
in the step (a result that cannot be sent back is raised as WorkerDied's sibling, WorkerError, by name). NO PROCESS IS LEFT
BEHIND: each worker leads a process group of its own, which the mesher and join processes it starts join; close() kills
every worker's group; a worker ends its group when its parent ends (Linux's parent-death signal, SIGTERM; it follows the
thread that started the worker, so the Workers are made in the main thread only: elsewhere WORKERS-THREAD) or on a
SIGTERM of its own."""
import ctypes
import multiprocessing
import os
import pickle
import queue
import signal
import threading

WATCH_S = 5.0  # how often the step looks at its workers while it waits for a result
PR_SET_PDEATHSIG = 1  # prctl(2)'s option: the signal a process is sent when the thread that started it ends


def _end_group(*_):
    """this worker's process group killed: the worker and every process it started (a mesher, a join) at once."""
    os.killpg(os.getpgrp(), signal.SIGKILL)


def _own_group(parent):
    """the worker made the leader of a process group of its own before it serves, ended whole on SIGTERM, sent SIGTERM
    when its parent ends (prctl: Linux; a parent already gone before it is set ends the worker here)."""
    os.setpgid(0, 0)
    signal.signal(signal.SIGTERM, _end_group)
    prctl = getattr(ctypes.CDLL(None, use_errno=True), "prctl", None)
    if prctl is not None and prctl(PR_SET_PDEATHSIG, *map(ctypes.c_ulong, (signal.SIGTERM, 0, 0, 0))) != 0:
        raise OSError(ctypes.get_errno(), "a worker's parent-death signal could not be set (prctl)")
    if os.getppid() != parent:
        _end_group()


class WorkerDied(RuntimeError):
    """a worker of the step ended while jobs were not made (WORKER-DIED)."""


class WorkerError(RuntimeError):
    """a worker's result or error that could not be sent back (WORKER-ERROR)."""


def _exit_code(p):
    """worker P's exit code once it has ended (-N: ended by signal N), None while it runs: read by waitid with WNOWAIT,
    which does not wait for it (reap it), so an ended worker keeps its process id, and its group's, until close()."""
    try:
        info = os.waitid(os.P_PID, p.pid, os.WEXITED | os.WNOHANG | os.WNOWAIT)
    except ChildProcessError:   # waited for already: its code as multiprocessing read it
        return p._popen.returncode if p._popen.returncode is not None else "unknown"
    if info is None:
        return None
    return info.si_status if info.si_code == os.CLD_EXITED else -info.si_status


def _held(p):
    """True while worker P's process id is still its own: started, not waited for by multiprocessing (its returncode
    None) and a child of this process that no one has waited for (waitid WNOWAIT finds it)."""
    if p._popen is None or p._popen.returncode is not None:
        return False
    try:
        os.waitid(os.P_PID, p.pid, os.WEXITED | os.WNOHANG | os.WNOWAIT)
    except ChildProcessError:
        return False
    return True


def _serve(fn, tasks, results, init, initargs, parent):
    _own_group(parent)
    if init is not None:
        init(*initargs)
    for job in iter(tasks.get, None):
        try:
            out = (True, fn(job))
        except BaseException as x:  # sent back and raised in the step
            out = (False, x)
        try:
            data = pickle.dumps(out)
        except Exception as x:
            data = pickle.dumps((False, WorkerError("WORKER-ERROR: a worker's result could not be sent back: %r" % (x,))))
        results.put(data)


class Workers:
    """N worker processes making FN (a module's function: CONTEXT 'spawn' sends it by name)."""

    def __init__(self, n, fn, context="fork", init=None, initargs=()):
        if threading.current_thread() is not threading.main_thread():   # a thread that ends would end its workers
            raise RuntimeError("WORKERS-THREAD: the workers of a step are made in its main thread (their parent-death "
                               "signal follows the thread that starts them), not in %s" % threading.current_thread().name)
        if signal.getsignal(signal.SIGCHLD) is signal.SIG_IGN:   # inherited from a launcher: the kernel would wait
            signal.signal(signal.SIGCHLD, signal.SIG_DFL)          # for an ended worker at once and free its id
        ctx = multiprocessing.get_context(context)
        self.tasks, self.results = ctx.Queue(), ctx.Queue()
        self.procs = [ctx.Process(target=_serve, args=(fn, self.tasks, self.results, init, initargs, os.getpid()),
                                  daemon=True) for _ in range(n)]
        try:
            for p in self.procs:
                p.start()
        except BaseException:   # a stop or an error as one starts (a spawned one may be half started): no Workers
            for p in self.procs:   # those started killed while held (by id: no group yet), waited for; then raised
                if _held(p):
                    p.kill()
                p._popen is None or p.join()
            raise

    def run(self, jobs):
        """FN(job) of every job of JOBS, yielded as each is made."""
        jobs = list(jobs)
        for job in jobs:
            self.tasks.put(job)
        for _ in jobs:
            while True:
                try:
                    ok, value = pickle.loads(self.results.get(timeout=WATCH_S))
                    break
                except queue.Empty:
                    dead = [c for c in map(_exit_code, self.procs) if c is not None]   # read, never waited for
                    if dead:
                        raise WorkerDied("WORKER-DIED: a worker of the step ended (exit code %s) with jobs not made"
                                         % dead[0])
            if not ok:
                raise value
            yield value

    def close(self):
        """every worker's process group killed (the worker, busy or not, with the mesher and join processes it started; a
        worker that died alone leaves its group to this kill), then the workers waited for; jobs not taken are dropped.
        A group is signalled only while its worker is not yet waited for (the watch reads an end without waiting): its
        id is then still held by that worker, so no id that is not ours can be signalled (SIGCHLD found ignored was set
        to its default when the Workers were made: an ended worker keeps its id until it is waited for)."""
        self.tasks.cancel_join_thread()
        for p in [p for p in self.procs if _held(p)]:
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except (ProcessLookupError, PermissionError):   # no group of its own yet (it starts none before it has one)
                p.kill()
        for p in self.procs:
            p.join()
        self.tasks.close()
        self.results.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
