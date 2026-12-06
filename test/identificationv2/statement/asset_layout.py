# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2: THE ASSET LAYOUT, the Python side (the C++ side and the layout's statement:
test/unit/identificationv2statementio.hpp). One set's chains, field by field: a scalar one element per chain; a vector
its values concatenated with '<name>.off'; a list of records '<list>.off' and '<list>.<field>'; the file's None as
'<name>.none'; dtypes <f8, <i8, |u1 flags, |i1 codes (seam names: index in SEAMS + 1, 0 = '' or None; TAIL codes; kind
as its character). Columns are created as the C++ Writer creates them (a record field on its first record), so that a
set written here and re-written by the C++ has the same columns and bytes. Used by dump_stage_a.py,
dump_chain_reading.py and compare_chain_reading.py; numpy only."""
import copy

import numpy as np

SEAMS = ["S-CONC", "S-EDGE", "S-MERGE", "S-JOIN", "S-LMAX", "S-THMAX", "S-MIX", "S-NSUB", "S-LCAP", "S-LOOP", "S-ALL",
         "S-CORNER", "S-VTX", "S-DEV", "S-FOLD"]   # kSeamBits' order (identificationv2statementconstants.hpp)
TAIL = {None: 0, "": 0, "V90x": 1, "V45x": 2, "V90c": 3, "F2": 4, "UNMEASURED": 5}   # TailCode


def seam(name):
    return 0 if not name else SEAMS.index(name) + 1


class Columns:
    """the columns of a set, built chain by chain (the C++ Writer's form)."""

    def __init__(self):
        self.c = {}

    def scalar(self, name, v, dt="<f8"):
        self.c.setdefault(name, [dt, [], False])[1].append(v)

    def vector(self, name, v, dt="<f8"):
        a = np.ascontiguousarray(np.asarray(v, dtype=dt).ravel())
        self.c.setdefault(name, [dt, [], True])[1].append(a)
        off = self.c.setdefault(name + ".off", ["<i8", [0], False])[1]
        off.append(off[-1] + a.size)

    def count(self, lst, n):
        off = self.c.setdefault(lst + ".off", ["<i8", [0], False])[1]
        off.append(off[-1] + n)

    def optional(self, name, v):
        self.scalar(name, 0.0 if v is None else float(v))
        self.scalar(name + ".none", 1 if v is None else 0, "|u1")

    def arrays(self):
        """name -> 1-D array, as np.savez stores them (the C++ reads them by name)."""
        out = {}
        for name, (dt, vals, is_vec) in self.c.items():
            out[name] = np.concatenate(vals).astype(dt) if (is_vec and vals) else np.asarray(vals, dtype=dt)
        return out


def _ragged(cols, name, v, dt="<f8"):
    cols.vector(name, [] if v is None else v, dt)


def _groups(cols, lst, groups):
    cols.count(lst, len(groups))
    for g in groups:
        cols.vector(lst + ".idx", np.asarray(g["idx"], np.int64), "<i8")
        for k in ("a", "b", "sign"):
            cols.scalar(lst + "." + k, float(g[k]))
        cols.scalar(lst + ".soft", 1 if g.get("soft") else 0, "|u1")


def _sharp(cols, groups):
    cols.count("chain_g", len(groups))
    for g in groups:
        cols.scalar("chain_g.lo", float(g["lo"]))
        cols.scalar("chain_g.hi", float(g["hi"]))
        cols.vector("chain_g.idx", np.asarray(g["idx"], np.int64), "<i8")
        for k in ("sign", "peak", "tot"):
            cols.scalar("chain_g." + k, float(g[k]))
        cols.optional("chain_g.F_pk", g.get("F_pk"))
        cols.optional("chain_g.F_tot", g.get("F_tot"))


def _runs(cols, runs):
    cols.count("runs", len(runs))
    for r in runs:
        cols.count("runs.cores", len(r["cores"]))
        for a, b, cm in r["cores"]:
            cols.scalar("runs.cores.a", float(a))
            cols.scalar("runs.cores.b", float(b))
            cols.scalar("runs.cores.cmax", float(cm))
        cols.scalar("runs.full", 1 if r["full"] else 0, "|u1")
        cols.scalar("runs.i0", int(r["i0"]), "<i8")
        cols.scalar("runs.i1", int(r["i1"]), "<i8")
        for k in ("gaps_c", "F_cores", "F_gaps"):
            cols.vector("runs." + k, r[k])
        cols.scalar("runs.jn_in", 1 if r.get("jn_in") else 0, "|u1")
        cols.scalar("runs.jn_out", 1 if r.get("jn_out") else 0, "|u1")


def _record(cols, name, rec):
    for k in ("sag", "b", "joint"):
        _ragged(cols, name + "." + k, rec.get(k))


RES_VECTORS = ("folds", "Fi", "Fo", "st", "gV", "PhiV", "FPhiV", "chain_pts", "vband_pts", "C", "F_C")
STAGE_A_VECTORS = ("Fn", "phiD", "wA")


def atoms(cols, d, full):
    """one chain's atoms: full = every field of ReadingAtoms (the stage-A asset: d = classify_chain's locals at the
    cut, with record and record_c); else the fields res holds (d = res, F_io given as Fi, Fo)."""
    cols.scalar("null", 1 if d.get("null") else 0, "|u1")
    cols.vector("P", np.asarray(d["P"], float)[:, :2] if len(d["P"]) else [])
    cols.vector("s", d["s"])
    cols.scalar("T", float(d["T"]))
    cols.vector("phi", d["phi"])
    cols.scalar("closed", 1 if d["closed"] else 0, "|u1")
    for k in RES_VECTORS + (STAGE_A_VECTORS if full else ()):
        _ragged(cols, k, d.get(k))
    _groups(cols, "groups", d.get("groups", []))
    _record(cols, "record_c", d.get("record_c", {}))
    _record(cols, "record", d.get("record", {}))
    if not full:
        return
    cols.scalar("m_in", int(d["m_in"]), "<i8")
    _ragged(cols, "c", d.get("c"))
    km = d.get("keep_map")
    cols.scalar("keep_map.none", 1 if km is None else 0, "|u1")
    _ragged(cols, "keep_map", km, "<i8")
    _groups(cols, "iso", d.get("iso", []))
    _sharp(cols, d.get("chain_g", []))
    _ragged(cols, "hulls", np.asarray(d.get("hulls", []), float).ravel())
    for k in ("isV", "isV_rec", "hi", "lo"):
        _ragged(cols, k, np.asarray(d[k], bool) if d.get(k) is not None else None, "|u1")
    cols.scalar("F_Cmax", float(d.get("F_Cmax", 0.0)))
    _runs(cols, d.get("runs", []))


def _subs(cols, keys):
    L = "clusters.subs"
    cols.count(L, len(keys))
    for k in keys:
        for f in ("a", "b", "theta", "L", "mix", "cen", "cmax"):
            cols.scalar(L + "." + f, float(k[f]))
        cols.scalar(L + ".F_cmax", float(k.get("F_cmax", 0.0)))
        cols.scalar(L + ".kind", ord(k["kind"]), "|i1")
        cols.scalar(L + ".jnear", 1 if k["jnear"] else 0, "|u1")
        cols.scalar(L + ".mnear", 1 if k["mnear"] else 0, "|u1")
        cols.scalar(L + ".n_hull", int(k["n_hull"]), "<i8")
        cols.optional(L + ".F_theta", k.get("F_theta"))
        cols.optional(L + ".F_mix", k.get("F_mix"))
        cols.optional(L + ".F_L", k.get("F_L"))   # round 19i: the factor of L (P3's coded factors read it)


def _members(cols, members):
    L = "clusters"
    cols.count(L, len(members))
    for m in members:
        for f in ("a", "b", "dev", "b_dev", "theta", "L"):
            cols.scalar(L + "." + f, float(m[f]))
        cols.scalar(L + ".open_end", 1 if m["open_end"] else 0, "|u1")
        cols.scalar(L + ".cls", 1 if m["cls"] == "WINDOW" else 0, "|u1")
        cols.scalar(L + ".why", seam(m["why"]), "|i1")
        _subs(cols, m["subs"])
        for f in ("ts", "tt", "kap"):
            cols.vector(L + "." + f, m[f])
        cols.scalar(L + ".tail", TAIL[m["tail"]], "|i1")
        cols.vector(L + ".b_dev_type", [float(v) for v in m["b_dev_type"].values()])
        cols.optional(L + ".ctx", m["ctx"])
        cols.scalar(L + ".n_merged", int(m["n_merged"]), "<i8")
        cols.scalar(L + ".mnear", 1 if m["mnear"] else 0, "|u1")
        cols.vector(L + ".near", [seam(x) for x in m["near"]], "|i1")


def _density(cols, ks, T):
    """res['ks']: a SectionDensity (its parts), a periodic HatSum (r9's loop form: its node weights, the unrolled
    copy at k = 0, which holds s in [0, T) in node order) or the null chain's function (nothing)."""
    periodic, a, parts, own, fb = False, [], [], 0.0, 0
    if hasattr(ks, "parts"):
        parts, own, fb = ks.parts, float(ks.own_total), int(ks.fallback)
    elif hasattr(ks, "x"):
        periodic, sel = True, (ks.x >= 0.0) & (ks.x < T)
        a = ks.a[sel]
    cols.scalar("ks.periodic", 1 if periodic else 0, "|u1")
    cols.vector("ks.periodic_a", a)
    cols.count("ks.parts", len(parts))
    for lo, hi, hs in parts:
        cols.scalar("ks.parts.lo", float(lo))
        cols.scalar("ks.parts.hi", float(hi))
        cols.vector("ks.parts.ys", [] if hs is None else hs.x)
        cols.vector("ks.parts.w", [] if hs is None else hs.a)
    cols.scalar("ks.own_total", own)
    cols.scalar("ks.fallback", fb, "<i8")


def reading(cols, res, full=False, d=None):
    """one chain's ChainReading: its atoms (d, the stage-A locals, when full) and stage B's fields from res."""
    if full:
        atoms(cols, d, True)
    else:
        fio = res.get("F_io") or (None, None)
        atoms(cols, dict(res, Fi=fio[0], Fo=fio[1]), False)
    _members(cols, res["clusters"])
    _density(cols, res["ks"], float(res["T"]))
    wl, wr = res.get("cells") or ([], [])
    cols.vector("cells.wl", wl)
    cols.vector("cells.wr", wr)
    cols.scalar("n_closing", int(res.get("n_closing", 0)), "<i8")
    cols.scalar("loop_window", seam(res.get("loop_window")), "|i1")
    cols.scalar("loop_band", 1 if res.get("loop_band") else 0, "|u1")
    cols.scalar("cons", float(res.get("cons", 0.0)))
    cols.scalar("metal_left", 1 if res["p"].get("metal_left", True) else 0, "|u1")
    cols.scalar("guard_X", float(res.get("guard_X", 0.0)))


def stage_a(cols, d, others, metal_left, X):
    """one chain of the stage-A asset: every atom, and what StageB reads beside them (io::StageAChain)."""
    atoms(cols, d, True)
    cols.vector("others", np.asarray(others, float)[:, :2] if len(others) else [])
    cols.scalar("metal_left", 1 if metal_left else 0, "|u1")
    cols.scalar("guard_X", float(X))


# THE STAGE-A CUT (design note 3.1): classify_chain's locals at the first line of stage B, read by a trace.
CUT_NAMES = ("P", "s", "c", "T", "phi", "closed", "keep_map", "folds", "Fi", "Fo", "Fn", "st", "groups", "gV", "PhiV",
             "FPhiV", "iso", "chain_pts", "vband_pts", "chain_g", "hulls", "isV", "isV_rec", "phiD", "wA", "C", "F_C",
             "F_Cmax", "hi", "lo", "runs", "m_in")
CAP = []   # per classify_chain call: (its locals at the cut, or None for a chain of no length; its res)


def cut_line(fn):
    """the first line of stage B in classify_chain (design note 3.1): 'subs = []' (fn: the function or its module)."""
    import inspect
    src, first = inspect.getsourcelines(getattr(fn, "classify_chain", fn))
    hits = [first + k for k, line in enumerate(src) if line.strip() == "subs = []"]
    if len(hits) != 1:
        raise RuntimeError("dump: %d cut lines in classify_chain" % len(hits))   # not SystemExit: a pool worker
    return hits[0]


def tracer(code, cut):
    """a trace of classify_chain only: its locals copied at the cut, paired with its return value."""
    pending = {}

    def local(frame, event, arg):
        if event == "line" and frame.f_lineno == cut:
            pending[id(frame)] = copy.deepcopy({k: frame.f_locals[k] for k in CUT_NAMES})
        elif event == "return":
            CAP.append((pending.pop(id(frame), None), arg))
        return local

    def glob(frame, event, arg):
        return local if frame.f_code is code else None
    return glob


ZIP_DATE = (1980, 1, 1, 0, 0, 0)   # every member's date: a set re-made gives the same bytes (the re-make proof)


def save(path, arrays, deflate=True):
    """a set's columns (a Columns or its arrays) as one .npz that np.load and the C++ npy::ReadNpz read: members in
    sorted order, each written by numpy's own write_array (no pickle), one fixed date, deflated (level 6) or stored;
    written to <path>.tmp and renamed. Returns the arrays."""
    import io
    import os
    import zipfile
    arrays = arrays.arrays() if isinstance(arrays, Columns) else arrays
    with zipfile.ZipFile(path + ".tmp", "w", allowZip64=True) as zf:
        for name in sorted(arrays):
            buf = io.BytesIO()
            np.lib.format.write_array(buf, np.ascontiguousarray(arrays[name]), allow_pickle=False)
            info = zipfile.ZipInfo(name + ".npy", date_time=ZIP_DATE)
            info.compress_type = zipfile.ZIP_DEFLATED if deflate else zipfile.ZIP_STORED
            info.external_attr = 0o644 << 16
            zf.writestr(info, buf.getvalue(), compresslevel=6 if deflate else None)
    os.replace(path + ".tmp", path)
    return arrays


def merge(parts):
    """the columns of consecutive chain sets as one set: the columns the C++ Writer makes for their chains in that
    order (a '.off' shifted by the parts before it; a column absent from a part: that part holds none of it)."""
    out = {}
    for name in sorted(set().union(*parts)):
        if name.endswith(".off"):
            acc, total = [np.zeros(1, np.int64)], 0
            for p in parts:
                o = p.get(name, np.zeros(1, np.int64))
                acc.append(o[1:] + total)
                total += int(o[-1])
            out[name] = np.concatenate(acc)
        else:
            have = [p[name] for p in parts if name in p]
            out[name] = np.concatenate(have).astype(have[0].dtype)
    return out


def load(path):
    """a set's columns from an .npz or a directory of .npy files (the C++ WriteColumns form)."""
    import os
    if os.path.isdir(path):
        return {f[:-4]: np.load(os.path.join(path, f)) for f in sorted(os.listdir(path)) if f.endswith(".npy")}
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def expand(path, out_dir):
    """an asset's members as stored .npy files in out_dir (C++ io::ReadColumns reads the directory): for a build of
    the C++ without zlib, where npy::ReadNpz refuses a deflated member."""
    import os
    os.makedirs(out_dir, exist_ok=True)
    arrays = load(path)
    for name in sorted(arrays):
        np.save(os.path.join(out_dir, name + ".npy"), arrays[name], allow_pickle=False)
    return len(arrays)


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 4 and sys.argv[1] == "merge":   # merge <out.npz> <part.npz> ...: parts in the given order
        a = save(sys.argv[2], merge([load(p) for p in sys.argv[3:]]))
        print("merged %d parts: %d columns, %d chains" % (len(sys.argv) - 3, len(a), len(a["P.off"]) - 1))
    elif len(sys.argv) == 4 and sys.argv[1] == "expand":   # expand <asset.npz> <out dir>
        print("expanded %d columns into %s" % (expand(sys.argv[2], sys.argv[3]), sys.argv[3]))
    else:
        raise SystemExit("usage: asset_layout.py merge <out.npz> <part.npz>... | expand <asset.npz> <out dir>")
