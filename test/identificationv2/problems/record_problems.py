# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P6, lane P6a, commit a1 (3): THE PROBLEMS' RECORDER (design note 3.3, 3.4; test L13).
Runs the reference's base 13 (frozen code of CODE-MANIFEST-v4d.txt, imported READ-ONLY: no file of it is copied or
edited) problem.Problem on PLANTED cut problems and writes what it reads. Per layout of P5's split fixtures
(test/data/identificationv2/split/layout-seedNN.npz: the kept chains, the sub-edges' conductors and the owners' spans):
every T3 window (S = its spans' polylines by split.chain_points; its pieces base 13's gather, the cut P5's recorder
recorded, checked equal) and one planted corner per P2 member (S = the chain over [a - 2 R, b + 2 R], O = the chain at
(a + b) / 2: the member row's xy; corner_frames); and one synthetic layout of its own (two sheets, an open chain, a
chain with its metal on the right, a segment without a sub-edge). OWN IS A SET (P6-R13): a piece or a probe's metal is
OWN iff its conductor is in it; GROUND is never written (P5-R2). A probe's metal side is each chain's own (P2-R31: base
13's Layout.occupancy with each tied segment's offset signed by its chain's side) and its tie d <= d_min (1 + 1e-9) +
1e-12 R (ruling P6-R81: no length in mesh units). Writes per layout problems-<name>.npz (the planted CutProblem fields,
the sheets' segments and the reference's outputs: the kept pieces, maxdepth, every reading's O, M, a, b, s, occ, dn,
oc) and MANIFEST.tsv. Read by test/unit/test-identificationv2keys.cpp through palace/utils/npyarray.hpp; not run by CTest.
  <python of identv2-ref/.venv> record_problems.py <base13 dir> <split fixture dir> <out dir>
Prints one json line a layout; exit 0 when every layout was recorded."""
import glob
import hashlib
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
BASE, SPLIT, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
MANIFEST = os.path.join(BASE, "CODE-MANIFEST-v4d.txt")


def check_manifest():
    """Every identv2/*.py equals the manifest's sha256 (else a named stop); returns the manifest's own sha16."""
    want = {}
    with open(MANIFEST) as f:
        for ln in f:
            if not ln.startswith("#") and len(ln.split()) == 2:
                h, path = ln.split()
                want[path] = h
    for d, _, files in os.walk(os.path.join(BASE, "identv2")):
        for fn in sorted(files):
            if fn.endswith(".py"):
                rel = os.path.relpath(os.path.join(d, fn), BASE)
                with open(os.path.join(BASE, rel), "rb") as f:
                    if want.get(rel) != hashlib.sha256(f.read()).hexdigest():
                        raise SystemExit("REFERENCE-NOT-FROZEN: " + rel)
    with open(MANIFEST, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()[:16]


MANIFEST_SHA16 = check_manifest()
sys.path.insert(0, BASE)
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
from identv2 import problem as PB, split as SPL  # noqa: E402
from identv2.chains import Chain  # noqa: E402

ARM_R = 2.0          # the planted corners' arms beyond the member's hull (R)
TIE_R = 1e-12        # the probes' absolute tie term (R; P6-R81)
OWN, OTHER = PB.KIND["OWN"], PB.KIND["OTHER"]
CHAIN_FIELDS = ("ch_x_off", "ch_x", "ch_q_off", "ch_q", "ch_loop", "ch_layer", "ch_nmetal0", "layer_z", "ch_seg_off",
                "ch_seg_subedge", "dc_subedge")


def chains_of(z):
    """base 13's Chain of each recorded SplitChain (kept nodes x, reading arclength s, loop) and its metal side:
    +1 when n_metal0 lies on the left of the first kept segment, else -1."""
    xo, qo = z["ch_x_off"], z["ch_q_off"]
    out, side = [], []
    for i in range(len(xo) - 1):
        x = np.asarray(z["ch_x"][xo[i]:xo[i + 1]], float)
        out.append(Chain(nodes=None, x=x, loop=bool(z["ch_loop"][i]), cls=None, nmetal=None, conductor=None, ends=(),
                         s=np.asarray(z["ch_q"][qo[i]:qo[i + 1]], float)))
        u, n = x[1] - x[0], z["ch_nmetal0"][i]
        side.append(1 if u[0] * n[1] - u[1] * n[0] > 0 else -1)
    return out, side


def layout_of(z, chains, side, R):
    """base 13's Layout of the chains (cut_arrays' form): per sheet its segments, the conductor of the sub-edge under
    each (-1 none) and its chain's metal side."""
    so = z["ch_seg_off"]
    seg_c = np.where(z["ch_seg_subedge"] >= 0, z["dc_subedge"][z["ch_seg_subedge"]], -1)
    zs = [float(z["layer_z"][k]) for k in z["ch_layer"]]
    lay = PB.Layout([c.x[:, :2] for c in chains], [c.loop for c in chains], zs, [0] * len(chains), R)
    for zz, sh in lay.sheets.items():
        on = [i for i in range(len(chains)) if zs[i] == zz]
        Q = [np.vstack([chains[i].x[:, :2], chains[i].x[:1, :2]]) if chains[i].loop else chains[i].x[:, :2]
             for i in on]
        keep = np.concatenate([np.linalg.norm(np.diff(q, axis=0), axis=1) > 0 for q in Q])
        sh["C"] = np.concatenate([seg_c[so[i]:so[i + 1]] for i in on])[keep]
        sh["side"] = np.concatenate([np.full(len(q) - 1, side[i]) for q, i in zip(Q, on)])[keep]
        assert len(sh["C"]) == len(sh["A"]), (zz, len(sh["C"]), len(sh["A"]))
    return lay, zs, seg_c


def occupancy(lay, G, z):
    """base 13's Layout.occupancy with each tied segment's signed offset times its chain's metal side (P2-R31), the
    candidates a superset of the tie (near() at the tie's own bound) and the tie's absolute term in R."""
    sh, R = lay.sheets[z], lay.R
    d0 = sh["tree"].query(G)[0]
    dn, inm, cc = np.zeros(len(G)), np.zeros(len(G), bool), np.full(len(G), -1, np.int64)
    for i, x in enumerate(G):
        ids = lay.near(z, x[None], d0[i] * (1 + 1e-9) + TIE_R * R)
        d = PB.seg_dist(x[None], sh["A"][ids], sh["B"][ids])[0]
        tie = ids[d <= d.min() * (1 + 1e-9) + TIE_R * R]
        u = sh["B"][tie] - sh["A"][tie]
        c = (u[:, 0] * (x[1] - sh["A"][tie][:, 1]) - u[:, 1] * (x[0] - sh["A"][tie][:, 0])) / np.linalg.norm(u, axis=1)
        dn[i], inm[i] = d.min(), np.sum(sh["side"][tie] * c) > 0
        cc[i] = sh["C"][ids[np.argmin(d)]] if inm[i] else -1
    return dn, inm, cc


def occ_function(lay, z0, zf, own):
    def occ(G):
        o, dn, oc = np.full((len(G), 2), PB.UNREAD), np.full((len(G), 2), np.inf), np.full((len(G), 2), -1, np.int64)
        for j, z in enumerate((z0, zf)):
            if z is None:
                continue
            dn[:, j], inm, oc[:, j] = occupancy(lay, G, z)
            o[:, j] = [(OWN if int(c) in own else OTHER) if m else PB.SUBSTRATE for c, m in zip(oc[:, j], inm)]
        return o, dn, oc
    return occ


def cut_of(lay, chains, so, seg_c, zs, spans):
    """The planted CutProblem of a set of spans (chain, t0, t1) as P5 hands it: S, the gathered pieces (own sheet,
    then facing; base 13's gather), then S's segments SERVED with the conductor under each; OWN the set of those
    conductors (>= 0); lab = 4 sheet + (OWN if cond in OWN else OTHER), the served 0."""
    S, served = [], []
    for (c, a, b) in sorted(spans):
        P, ts = SPL.chain_points(chains[c], a, b)
        S.append(P[:, :2])
        mid = np.mod(0.5 * (ts[:-1] + ts[1:]), chains[c].s[-1]) if chains[c].loop else 0.5 * (ts[:-1] + ts[1:])
        k = np.clip(np.searchsorted(chains[c].s, mid, side="right") - 1, 0, so[c + 1] - so[c] - 1)
        served += [(P[i, :2], P[i + 1, :2], int(seg_c[so[c] + k[i]])) for i in range(len(P) - 1)]
    z0 = zs[sorted(spans)[0][0]]
    zf = lay.facing(z0)
    A, B, sid, C = lay.gather(S, z0, zf)
    own = sorted({c for (_, _, c) in served if c >= 0})
    lab = [4 * int(s) + (OWN if int(c) in own else OTHER) for s, c in zip(sid, C)] + [0] * len(served)
    return dict(S=S, z0=z0, zf=zf, own=own, A=np.vstack([A.reshape(-1, 2)] + [s[0][None] for s in served]),
                B=np.vstack([B.reshape(-1, 2)] + [s[1][None] for s in served]), lab=np.array(lab, np.int64),
                cond=np.r_[np.asarray(C, np.int64), [s[2] for s in served]].astype(np.int64), sid=sid, C=C)


def problem_of(lay, cp, family, kind, O=None):
    """The reference's Problem of a planted cut: a window's frames and O by window_frames, a corner's by
    corner_frames about O; None (cause 1, OWN-COUNT) when three or more conductors are own."""
    if len(cp["own"]) > 2:
        return None
    if family == 0:
        O, frames = PB.window_frames(cp["S"])
    else:
        frames = PB.corner_frames(cp["S"][0])
    dz = None if cp["zf"] is None else abs(cp["zf"] - cp["z0"]) / lay.R
    return PB.Problem(cp["S"], O, frames, (cp["A"], cp["B"], cp["lab"], cp["cond"]),
                      occ_function(lay, cp["z0"], cp["zf"], set(cp["own"])), kind, dz, None, [], lay.R)


class Rows:
    """The problems of one layout as flat arrays with CSR offsets (the C++ test's form)."""

    def __init__(self):
        self.v = {k: [] for k in ("family", "kind", "cause", "z0", "zf", "dz", "O", "S_off", "S_node_off", "S_xy",
                                  "cut_off", "cut_a", "cut_b", "cut_lab", "cut_cond", "own_off", "own", "keep",
                                  "keep_off", "maxdepth", "read_off", "r_O", "r_M", "r_a", "r_b", "r_s", "r_occ",
                                  "r_dn", "r_oc")}
        for k in ("S_off", "S_node_off", "cut_off", "own_off", "keep_off", "read_off"):
            self.v[k].append(0)

    def add(self, cp, family, kind, O, pb):
        v = self.v
        v["family"].append(family), v["kind"].append(kind), v["cause"].append(0 if pb is not None else 1)
        v["z0"].append(cp["z0"]), v["zf"].append(np.nan if cp["zf"] is None else cp["zf"])
        v["O"].append([np.nan, np.nan] if O is None else list(O))
        for s in cp["S"]:
            v["S_xy"] += [list(p) for p in s]
            v["S_node_off"].append(len(v["S_xy"]))
        v["S_off"].append(len(v["S_node_off"]) - 1)
        v["cut_a"] += cp["A"].tolist()
        v["cut_b"] += cp["B"].tolist()
        v["cut_lab"] += cp["lab"].tolist()
        v["cut_cond"] += cp["cond"].tolist()
        v["cut_off"].append(len(v["cut_lab"]))
        v["own"] += cp["own"]
        v["own_off"].append(len(v["own"]))
        if pb is None:
            v["dz"].append(np.nan), v["keep_off"].append(len(v["keep"])), v["read_off"].append(len(v["r_O"]))
            return
        v["dz"].append(np.nan if pb.dz is None else pb.dz)
        keep = np.flatnonzero(np.linalg.norm(cp["B"] - cp["A"], axis=1) > 1e-9 * pb.R)
        assert np.array_equal(cp["A"][keep], pb.A) and np.array_equal(cp["lab"][keep], pb.lab)
        v["keep"] += keep.tolist()
        v["maxdepth"] += pb.maxdepth.tolist()
        v["keep_off"].append(len(v["keep"]))
        for r in pb.reads:
            v["r_O"].append(list(r["O"])), v["r_M"].append(list(np.asarray(r["M"]).ravel()))
            v["r_a"] += np.asarray(r["a"]).reshape(-1, 2).tolist()
            v["r_b"] += np.asarray(r["b"]).reshape(-1, 2).tolist()
            v["r_s"] += [list(p) for s in r["s"] for p in s]
            v["r_occ"].append(np.asarray(r["occ"]).ravel().tolist()), v["r_dn"].append(np.asarray(r["dn"]).ravel().tolist())
            v["r_oc"].append(np.asarray(r["oc"]).ravel().tolist())
        v["read_off"].append(len(v["r_O"]))

    def arrays(self):
        f = {"family": np.uint8, "kind": np.uint8, "cause": np.uint8, "cut_lab": np.uint8, "cut_cond": np.int32,
             "own": np.int32, "keep": np.int32, "r_occ": np.int32, "r_oc": np.int32}
        shape = {"O": (-1, 2), "S_xy": (-1, 2), "cut_a": (-1, 2), "cut_b": (-1, 2), "r_O": (-1, 2), "r_M": (-1, 4),
                 "r_a": (-1, 2), "r_b": (-1, 2), "r_s": (-1, 2), "r_occ": (-1, 50), "r_dn": (-1, 50), "r_oc": (-1, 50)}
        out = {}
        for k, x in self.v.items():
            t = f.get(k, np.int32 if k.endswith("_off") else float)
            out["pb_" + k] = np.array(x, t).reshape(shape[k]) if k in shape else np.array(x, t)
        return out


def sheet_arrays(lay):
    """Every sheet's segments in base 13's Layout order (z ascending): the C++ SheetOf's expected form."""
    a, b, c, s, z, off = [], [], [], [], [], [0]
    for zz in sorted(lay.sheets):
        sh = lay.sheets[zz]
        a += sh["A"].tolist()
        b += sh["B"].tolist()
        c += sh["C"].tolist()
        s += sh["side"].tolist()
        z.append(zz), off.append(len(c))
    return dict(sh_z=np.array(z, float), sh_off=np.array(off, np.int32), sh_a=np.array(a, float).reshape(-1, 2),
                sh_b=np.array(b, float).reshape(-1, 2), sh_c=np.array(c, np.int32), sh_side=np.array(s, np.int32))


def corners_of(z, chains, R):
    """One planted corner per TURN member of P2 (a, b in reading arclength): S over [a - ARM_R R, b + ARM_R R] (an
    open chain's clipped to it; a span reaching the loop's length is a loop model: none planted), O the chain at
    (a + b) / 2, the kind planted by the member's index (0, 1, 2)."""
    out, mo = [], z["mem_off"]
    for i in range(len(chains)):
        L = chains[i].length
        for m in range(mo[i], mo[i + 1]):
            if not z["mem_turn"][m]:
                continue
            a, b = float(z["mem_a"][m]) - ARM_R * R, float(z["mem_b"][m]) + ARM_R * R
            if not chains[i].loop:
                a, b = max(a, 0.0), min(b, L)
            elif b - a >= L:
                continue
            O = SPL.chain_pos(chains[i], np.array([0.5 * (float(z["mem_a"][m]) + float(z["mem_b"][m]))]))[0][:2]
            out.append(([(i, a, b)], m % 3, O))
    return out


def record_layout(z, windows, corners, check_cut):
    """The planted problems of one layout (windows: span lists; corners: (spans, kind, O)) and their reference."""
    R = float(z["meta"][0])
    chains, side = chains_of(z)
    lay, zs, seg_c = layout_of(z, chains, side, R)
    so, rows, n = z["ch_seg_off"], Rows(), dict(windows=0, corners=0, own_count=0, cut_differs=0, readings=0,
                                                isotropic=0)
    for w, spans in enumerate(windows):
        cp = cut_of(lay, chains, so, seg_c, zs, spans)
        if check_cut:
            lo, hi = z["cut_off"][w], z["cut_off"][w + 1]
            kind = np.r_[cp["sid"], np.full(len(cp["A"]) - len(cp["sid"]), 2)]
            own = z["cut_own"][z["cut_own_off"][w]:z["cut_own_off"][w + 1]].tolist()
            same = hi - lo == len(cp["A"]) and all(np.array_equal(x, y) for x, y in (
                (z["cut_a"][lo:hi], cp["A"]), (z["cut_b"][lo:hi], cp["B"]), (z["cut_kind"][lo:hi], kind),
                (z["cut_cond"][lo:hi], cp["cond"]), (own, cp["own"])))
            n["cut_differs"] += not same
        pb = problem_of(lay, cp, 0, 3)
        rows.add(cp, 0, 3, None, pb)
        n["windows"] += 1
        n["own_count"] += pb is None
        n["readings"] += 0 if pb is None else len(pb.reads)
        n["isotropic"] += pb is not None and len(pb.reads) > 4
    for spans, kind, O in corners:
        cp = cut_of(lay, chains, so, seg_c, zs, spans)
        pb = problem_of(lay, cp, 1, kind, O)
        rows.add(cp, 1, kind, O, pb)
        n["corners"] += 1
        n["own_count"] += pb is None
        n["readings"] += 0 if pb is None else len(pb.reads)
    out = rows.arrays()
    out.update(sheet_arrays(lay))
    out["meta"] = np.array([R, ARM_R, TIE_R], float)
    return out, n


def split_windows(z):
    """The T3 owners' spans (chain, t0, t1) in the owner list's order (= the recorded cut's rows)."""
    t, off = z["own_tier"], z["own_span_off"]
    return [[(int(z["own_span_chain"][k]), float(z["own_span_t0"][k]), float(z["own_span_t1"][k]))
             for k in range(off[o], off[o + 1])] for o in range(len(t)) if t[o] == 3]


def planted_layout():
    """THE PLANTED LAYOUT (um; R = 1.9 um), in the split fixtures' chain form. Layer 0 (z = 0): chain 0 OPEN, metal on
    its LEFT, (0, 0) (12, 0) (24, 0) (24, 10) (24, 20), its second segment WITHOUT a sub-edge and its last of another
    conductor (3); chain 1 a square LOOP walked clockwise, metal on its RIGHT (conductor 1). Layer 1 (z = 5 um, the
    facing sheet of layer 0 and back): chain 2 a rectangle walked counter-clockwise, metal on its left (conductor 2)."""
    x = [[(0, 0), (12, 0), (24, 0), (24, 10), (24, 20)], [(6, -4), (16, -4), (16, -14), (6, -14)],
         [(-4, 3), (30, 3), (30, 9), (-4, 9)]]
    loop, layer, layer_z = [0, 1, 1], [0, 0, 1], [0.0, 5.0]
    nm = [(0.0, 1.0, 0.0), (0.0, -1.0, 0.0), (0.0, 1.0, 0.0)]
    ch_x, ch_q, xo, qo, seg_off = [], [], [0], [0], [0]
    for c, p in enumerate(x):
        q = p + p[:1] if loop[c] else p
        s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(np.asarray(q, float), axis=0), axis=1))]
        ch_x += [(u, v, layer_z[layer[c]]) for u, v in p]
        ch_q += s.tolist()
        xo.append(len(ch_x)), qo.append(len(ch_q)), seg_off.append(seg_off[-1] + len(q) - 1)
    return dict(meta=np.array([1.9], float), ch_x_off=np.array(xo, np.int32), ch_x=np.array(ch_x, float),
                ch_q_off=np.array(qo, np.int32), ch_q=np.array(ch_q, float), ch_loop=np.array(loop, np.uint8),
                ch_layer=np.array(layer, np.int32), ch_nmetal0=np.array(nm, float), layer_z=np.array(layer_z, float),
                ch_seg_off=np.array(seg_off, np.int32),
                ch_seg_subedge=np.array([0, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10], np.int32),
                dc_subedge=np.array([0, 0, 3, 1, 1, 1, 1, 2, 2, 2, 2], np.int32))


# The planted layout's windows (span lists) and corners ((spans, kind, O)): own {0} across the segment without a
# sub-edge; own {0, 3}; the metal-right loop; a span wrapping the loop's start; the facing layer's own window; the
# whole square (an isotropic moment); the bend of the open chain, a node of the square, the clipped start.
PLANTED_WINDOWS = [[(0, 2.0, 30.0)], [(0, 20.0, 40.0)], [(1, 5.0, 25.0)], [(1, 35.0, 48.0)], [(2, 10.0, 30.0)],
                   [(1, 0.0, 40.0)]]
PLANTED_CORNERS = [([(0, 19.2, 28.8)], 0, (24.0, 0.0)), ([(1, 5.2, 14.8)], 2, (16.0, -4.0)),
                   ([(0, 0.0, 4.8)], 1, (1.0, 0.0))]


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for path in sorted(glob.glob(os.path.join(SPLIT, "layout-seed*.npz"))):
        z = np.load(path)
        chains, _ = chains_of(z)
        out, n = record_layout(z, split_windows(z), corners_of(z, chains, float(z["meta"][0])), True)
        name = "problems-" + os.path.basename(path)[len("layout-"):]
        np.savez_compressed(os.path.join(OUT, name), **out)
        rows.append(dict(file=name, **n))
        print(json.dumps(rows[-1]), flush=True)
        if n["cut_differs"]:
            raise SystemExit("CUT-DIFFERS: the planted cut is not the recorded cut of " + path)
    z = planted_layout()
    out, n = record_layout(z, PLANTED_WINDOWS, [(s, k, np.array(o, float)) for s, k, o in PLANTED_CORNERS], False)
    out.update(z)
    np.savez_compressed(os.path.join(OUT, "problems-planted.npz"), **out)
    rows.append(dict(file="problems-planted.npz", **n))
    print(json.dumps(rows[-1]), flush=True)
    with open(os.path.join(OUT, "MANIFEST.tsv"), "w") as f:
        f.write("# THE PROBLEMS' FIXTURES (P6a a1 (3)): test/identificationv2/problems/record_problems.py on base 13 "
                "(CODE-MANIFEST-v4d.txt sha16 %s) and P5's split fixtures\n# file\tbytes\tsha256\n" % MANIFEST_SHA16)
        for r in rows:
            with open(os.path.join(OUT, r["file"]), "rb") as g:
                data = g.read()
            f.write("%s\t%d\t%s\n" % (r["file"], len(data), hashlib.sha256(data).hexdigest()))
    print(json.dumps(dict(layouts=len(rows), bytes=sum(os.path.getsize(os.path.join(OUT, r["file"])) for r in rows))))


if __name__ == "__main__":
    main()
