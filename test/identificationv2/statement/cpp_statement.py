# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, stage B6 (design note 9.2, N2): THE PRODUCT'S CLASS STATEMENT AS A CURVE-SUITE
CLASSIFIER. A classifier module as the pinned file (identv2 lane, proofs/classify_r10a_h.py) is one: classify(chains),
suite_read(chains) and read(res, q), whose statement is the C++ one: every call goes to one long-lived process
'palace-idv2-bridge serve' per Python process (the executable named by PALACE_IDV2_BRIDGE; framing at the bridge's
ReadMessage). classify sends the chains as the caller gives them (the harness's input filter is the caller's) with the
guard's X of the pinned begin() (GUARD19H_X_UM, else SUITE_INPUT_FILTER_X_UM, else the largest absolute coordinate of
the call's chains); the bridge reads them by Classify, each chain's context every other chain's nodes, and answers the
per-chain asset's columns, from which res is rebuilt with what the harness's checks, the battery, the U-turn reader and
the re-mesh pricing read (P, s, phi, T, closed, null, clusters with their subs, cells, folds, record, loop_window,
loop_band, cons, p's metal_left, guard_X). read(res, q) asks the bridge for Read at q: read()'s fields and dtypes (tail
and tail_cls absent on a chain of no length, as the pinned read()). The constants are the product's (kStatementDefaults):
a prm other than None or {} is refused. Used by gate_wrappers.py (G3, G10) and as harness.py --classifier cpp_statement.py."""
import io
import os
import struct
import subprocess
import sys
import weakref

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asset_layout as AL  # noqa: E402

TAIL = {v: k for k, v in AL.TAIL.items() if k is not None}   # TailCode -> read()'s name ('' for none)
_PROC = {}      # os.getpid() -> the bridge process of that Python process
_DROPS = []     # ids whose readings no Python object holds any more: dropped before the next request


def _bridge():
    """this Python process's bridge (started on first use; a forked worker starts its own)."""
    p = _PROC.get(os.getpid())
    if p is None or p.poll() is not None:
        exe = os.environ.get("PALACE_IDV2_BRIDGE")
        if not exe or not os.access(exe, os.X_OK):
            raise SystemExit("cpp_statement: PALACE_IDV2_BRIDGE must name the palace-idv2-bridge executable (%r)" % exe)
        p = _PROC[os.getpid()] = subprocess.Popen([exe, "serve"], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        _DROPS.clear()
    return p


def _send(w, op, arrays):
    b = op.encode()
    w.write(struct.pack("<I", len(b)) + b + struct.pack("<I", len(arrays)))
    for name, a in arrays.items():
        buf = io.BytesIO()
        np.lib.format.write_array(buf, np.ascontiguousarray(a), allow_pickle=False)
        nb, data = name.encode(), buf.getvalue()
        w.write(struct.pack("<I", len(nb)) + nb + struct.pack("<Q", len(data)) + data)
    w.flush()


def _recv(p):
    def take(n):
        b = p.stdout.read(n)
        if len(b) != n:
            raise RuntimeError("cpp_statement: the bridge ended (rc %s)" % p.poll())
        return b
    op = take(struct.unpack("<I", take(4))[0]).decode()
    out = {}
    for _ in range(struct.unpack("<I", take(4))[0]):
        name = take(struct.unpack("<I", take(4))[0]).decode()
        data = take(struct.unpack("<Q", take(8))[0])
        out[name] = np.lib.format.read_array(io.BytesIO(data), allow_pickle=False)
    return op, out


def _call(op, arrays):
    """one request and its answer (the pending drops of this process sent first); an 'error: ...' answer raises."""
    p, pid = _bridge(), os.getpid()
    while _DROPS:
        owner, rid = _DROPS.pop()
        if owner == pid:
            _send(p.stdin, "drop", dict(id=np.array([rid], np.int64)))
            if _recv(p)[0] != "dropped":
                raise RuntimeError("cpp_statement: the bridge did not drop readings %d" % rid)
    _send(p.stdin, op, arrays)
    got, out = _recv(p)
    if got.startswith("error"):
        raise RuntimeError("cpp_statement: the bridge's %s" % got)
    return out


class _Readings:
    """the readings of one classify call, kept in the bridge under id while this object lives (every res of the call
    holds it); its end queues the drop for the process that made it."""

    def __init__(self, rid):
        self.id = rid
        weakref.finalize(self, _DROPS.append, (os.getpid(), rid))


def _one(a, name, k):
    """chain (or record) k's value of a column: its vector where the column has a CSR, else its element."""
    off = a.get(name + ".off")
    return a[name][int(off[k]):int(off[k + 1])] if off is not None else a[name][k]


def _span(a, lst, k):
    off = a[lst + ".off"]
    return range(int(off[k]), int(off[k + 1]))


def _subs(a, j):
    """member j's sub-clusters (the fields read: kind, a, b, theta, L, jnear, mnear, n_hull)."""
    L = "clusters.subs"
    return [dict(kind=chr(int(a[L + ".kind"][m])), a=float(a[L + ".a"][m]), b=float(a[L + ".b"][m]),
                 theta=float(a[L + ".theta"][m]), L=float(a[L + ".L"][m]), jnear=bool(a[L + ".jnear"][m]),
                 mnear=bool(a[L + ".mnear"][m]), n_hull=int(a[L + ".n_hull"][m])) for m in _span(a, L, j)]


def _clusters(a, k):
    """chain k's members, res['clusters'] (the fields read: a, b, cls, open_end, theta, L, dev, ts, tt, near as seam
    names, mnear, n_merged, tail as its name, subs)."""
    L = "clusters"
    return [dict(a=float(a[L + ".a"][j]), b=float(a[L + ".b"][j]), cls="WINDOW" if a[L + ".cls"][j] else "TURN",
                 open_end=bool(a[L + ".open_end"][j]), theta=float(a[L + ".theta"][j]), L=float(a[L + ".L"][j]),
                 dev=float(a[L + ".dev"][j]), ts=_one(a, L + ".ts", j).copy(), tt=_one(a, L + ".tt", j).copy(),
                 near=[AL.SEAMS[int(v) - 1] for v in _one(a, L + ".near", j)], mnear=bool(a[L + ".mnear"][j]),
                 n_merged=int(a[L + ".n_merged"][j]), tail=TAIL[int(a[L + ".tail"][j])], subs=_subs(a, j))
            for j in _span(a, L, k)]


def _res(a, k, holder):
    """chain k's res, as the pinned classify_chain returns it, for the fields named in the module's text."""
    v = lambda name: _one(a, name, k).copy()  # noqa: E731
    lw = int(a["loop_window"][k])
    return dict(P=v("P").reshape(-1, 2), s=v("s"), phi=v("phi"), T=float(a["T"][k]), closed=bool(a["closed"][k]),
                null=bool(a["null"][k]), clusters=_clusters(a, k), cells=(v("cells.wl"), v("cells.wr")),
                folds=v("folds"), record=dict(sag=v("record.sag"), b=v("record.b"), joint=v("record.joint")),
                loop_window=AL.SEAMS[lw - 1] if lw else None, loop_band=bool(a["loop_band"][k]),
                cons=float(a["cons"][k]), p=dict(metal_left=bool(a["metal_left"][k])), guard_X=float(a["guard_X"][k]),
                _bridge=(holder, k))


def classify(chains, prm=None):
    """the chains read by the C++ statement: one res per chain, in order (the pinned classify's form)."""
    if prm:
        raise ValueError("cpp_statement: the product's constants only (prm %r refused)" % (prm,))
    Ps = [np.asarray(ch["P"], float) for ch in chains]
    Ps = [P[:, :2] if P.size else np.zeros((0, 2)) for P in Ps]
    xs = [float(np.max(np.abs(P))) for P in Ps if len(P)]
    X = float(os.environ.get("GUARD19H_X_UM") or os.environ.get("SUITE_INPUT_FILTER_X_UM") or max(xs, default=0.0))
    a = _call("classify", {"P": np.concatenate([P.ravel() for P in Ps] + [np.zeros(0)]),
                           "P.off": np.cumsum([0] + [P.size for P in Ps]).astype(np.int64),
                           "closed": np.array([bool(ch.get("closed", False)) for ch in chains], np.uint8),
                           "metal_left": np.array([bool(ch.get("metal_left", True)) for ch in chains], np.uint8),
                           "X": np.array([X], float)})
    holder = _Readings(int(a["id"][0]))
    return [_res(a, k, holder) for k in range(len(chains))]


def read(res, q):
    """read() at polyline arclengths q of a res of classify, by the bridge's Read (the pinned read()'s fields)."""
    holder, k = res["_bridge"]
    q = np.ascontiguousarray(np.atleast_1d(np.asarray(q, float)))
    a = _call("read", dict(id=np.array([holder.id], np.int64), k=np.array([k], np.int64), q=q))
    out = dict(code=a["code"].astype(int), theta=a["theta"], L=a["L"], nsub=a["nsub"].astype(int), kR=a["kR"],
               band=a["band"].astype(bool), mask=a["mask"].astype(int), coarse=a["coarse"].astype(bool),
               poly=a["poly"].astype(bool))
    if not res["null"]:
        out.update(tail=a["tail"].astype(bool), tail_cls=np.array([TAIL[int(c)] for c in a["tail_cls"]], dtype=object))
    return out


def suite_read(chains, prm=None):
    """the curve-suite interface (the pinned suite_read's): per chain at(q), sag, T, cons, res and the TURN members."""
    out = []
    for res in classify(chains, prm):
        mem = [dict(a=cl["a"], b=cl["b"], ts=cl["ts"], tt=cl["tt"], band=bool(cl["near"] or cl["mnear"]),
                    kind="+".join(k["kind"] for k in cl["subs"])) for cl in res["clusters"] if cl["cls"] == "TURN"]
        out.append(dict(at=(lambda q, res=res: read(res, q)), sag=res["record"]["sag"], T=res["T"], cons=res["cons"],
                        res=res, members=mem))
    return out
