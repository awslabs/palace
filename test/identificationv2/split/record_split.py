# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P5: THE SPLIT'S RECORDER (design note 13.0 (a); commit 4). Runs the reference's base 13
(frozen code of CODE-MANIFEST-v4d.txt, imported READ-ONLY: no file of it is copied or edited) on the random dense
layouts of its test_caps (seeds as given; test_caps.random_layout, mesh_layout at h = 2 R, the Setup with NO PORT
DECLARED: B13-R17, P5-R7) and writes per layout one npz of THE SPLIT'S INPUTS as P5 reads them (the kept chains with
their reading arclength, P3-R1's layers and the A10 start; the claims with section, first reason and flags; P2's
members; the items of K1 WITHOUT the images of K5 (C12: LIST ItemSet holds no image); P1's metal sub-edges of the
classes E_in counts; THE DEVICE-CONDUCTOR MAP from the metal, P3b 5.2: connected metal triangles joined by a shared
edge, named by the smallest node by position) and ITS OUTPUTS (base 13's non-section owners: tier, region, spans,
E_in, L_cap). Read by test/unit/test-identificationv2split.cpp through palace/utils/npyarray.hpp; not run by CTest.
  <python of identv2-ref/.venv> record_split.py <base13 dir> <out dir> [--seeds=0-29]
Prints one json line a layout and a last line with the file sizes; exit 0 when every layout was recorded."""
import hashlib
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
BASE, OUT = sys.argv[1], sys.argv[2]
SEEDS = next((a[8:] for a in sys.argv[3:] if a.startswith("--seeds=")), "0-29")
SEEDS = range(int(SEEDS.split("-")[0]), int(SEEDS.split("-")[-1]) + 1)
MANIFEST = os.path.join(BASE, "CODE-MANIFEST-v4d.txt")


def check_manifest():
    """Every identv2/*.py (each listed) and tests/test_caps.py equal the manifest's sha256 (else a named stop);
    returns the manifest's own sha16."""
    want = {}
    with open(MANIFEST) as f:
        for ln in f:
            if not ln.startswith("#") and len(ln.split()) == 2:
                h, path = ln.split()
                want[path] = h
    for d, _, files in os.walk(os.path.join(BASE, "identv2")):
        for fn in files:
            if fn.endswith(".py"):
                rel = os.path.relpath(os.path.join(d, fn), BASE)
                with open(os.path.join(BASE, rel), "rb") as f:
                    got = hashlib.sha256(f.read()).hexdigest()
                if want.get(rel) != got:
                    raise SystemExit("REFERENCE-NOT-FROZEN: " + rel)
    with open(os.path.join(BASE, "tests", "test_caps.py"), "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != want.get("tests/test_caps.py"):
            raise SystemExit("REFERENCE-NOT-FROZEN: tests/test_caps.py")
    with open(MANIFEST, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()[:16]


MANIFEST_SHA16 = check_manifest()
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "tests"))
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
import identv2.api as API  # noqa: E402
from identv2.curve import layers_of, layer_tol, loop_anchor_s  # noqa: E402
from identv2.strata import REASONS  # noqa: E402
from identv2.testing.layouts import mesh_layout  # noqa: E402
from test_caps import R, random_layout  # noqa: E402

# The reference's codes -> P5's recorded form (identificationv2split.hpp, P1's kClass codes).
ITEM_KIND = {"LINE": 0, "BENT": 1, "END": 2, "C": 3, "F": 4, "W": 5, "DIEL": 6, "TRUNC": 7, "MFACE": 8, "DFACE": 9}
CLASS_CODE = {2: 2, 3: 3, 4: 4, 5: 9, 6: 6}       # base 13's S, P, C, F, W -> P1's kClassS, P, C, F, W
TIER = {"T2": 2, "T3": 3, "T4": 4}
ORIGINAL_BUILD_OWNERS = API.build_owners


def capture():
    """build_owners wrapped in memory: its inputs and its owners (identify's own call, unchanged)."""
    box = {}
    inner = ORIGINAL_BUILD_OWNERS

    def wrapped(cl, st, chains, shapes, ec, it, p, **kw):
        owners = inner(cl, st, chains, shapes, ec, it, p, **kw)
        box.update(cl=cl, st=st, chains=chains, shapes=shapes, ec=ec, it=it, p=p, owners=owners)
        return owners
    API.build_owners = wrapped
    return box


def chain_arrays(chains, p):
    """P5's SplitChain: x (kept nodes), q (= base 13's s: the reading arclength of a whole-chain reading), loop,
    P3-R1's layer (layers_of on the chains' z ranges), the A10 start of a loop (loop_anchor_s), nmetal[0]."""
    zlo = np.array([c.x[:, 2].min() for c in chains])
    zhi = np.array([c.x[:, 2].max() for c in chains])
    _, layer, _ = layers_of(zlo, zhi, p.tau_id, layer_tol(p))
    n_layers = int(layer.max()) + 1 if len(layer) else 0
    layer_z = np.array([zlo[layer == k].min() for k in range(n_layers)], float)
    x_off = np.cumsum([0] + [len(c.x) for c in chains]).astype(np.int32)
    q_off = np.cumsum([0] + [len(c.s) for c in chains]).astype(np.int32)
    a10 = np.array([loop_anchor_s(c, p) if c.loop else np.nan for c in chains], float)
    return dict(ch_x_off=x_off, ch_x=np.concatenate([c.x for c in chains]).astype(float), ch_q_off=q_off,
                ch_q=np.concatenate([c.s for c in chains]).astype(float),
                ch_loop=np.array([c.loop for c in chains], np.uint8), ch_layer=layer.astype(np.int32),
                ch_a10=a10, ch_nmetal0=np.array([c.nmetal[0] for c in chains], float), layer_z=layer_z)


def claim_arrays(cl, st):
    """LIST ClaimSet's recorded form: base 13 keeps one arclength (t_k = t_r) and only the FIRST reason of a claim
    (REASONS index; PORT never: no port declared), written as its one bit; flags 0 (base 13 has no TRUNC_COND)."""
    first = np.asarray(st.reason, np.int64)
    if np.any(first == REASONS.index("PORT")):
        raise SystemExit("PORT-REASON: a port reason with no port declared")
    first = np.where(first >= 0, first - 1, -1)          # REASONS[1:] = P3b's bits 0..7 in order
    order = np.lexsort((cl.t0, cl.chain))
    if np.any(order != np.arange(len(order))):
        raise SystemExit("CLAIM-ORDER: base 13's claims are not in (chain, t0) order")
    return dict(cl_chain=np.asarray(cl.chain, np.int32), cl_t0=np.asarray(cl.t0, float),
                cl_t1=np.asarray(cl.t1, float), cl_section=np.asarray(st.section, np.uint8),
                cl_first=first.astype(np.int32))


def member_arrays(shapes, chains, p):
    """P2's members as X2 reads them: the reading's clusters (lo, hi, TURN) and loop_window, per chain."""
    a, b, turn, off, lw = [], [], [], [0], []
    for c, sh in zip(chains, shapes):
        rd = sh.reading
        if abs(rd.L - c.length) > p.tau_id:
            raise SystemExit("READING-LENGTH: a reading's L differs from its chain's length")
        for k in rd.clusters:
            a.append(k["lo"]), b.append(k["hi"]), turn.append(k["cls"] == "TURN")
        off.append(len(a))
        lw.append(bool(rd.loop_window()))
    return dict(mem_off=np.array(off, np.int32), mem_a=np.array(a, float), mem_b=np.array(b, float),
                mem_turn=np.array(turn, np.uint8), mem_loop_window=np.array(lw, np.uint8))


def item_arrays(it):
    """LIST ItemSet's recorded form: the items of K1 (no image of K5: C12), renumbered in their order."""
    keep = [i for i, inf in enumerate(it.info) if "image_of" not in inf]
    new = {i: k for k, i in enumerate(keep)}
    kinds = [it.kind[i] for i in keep]
    if any(k not in ITEM_KIND for k in kinds):
        raise SystemExit("ITEM-KIND: " + repr(sorted(set(kinds) - set(ITEM_KIND))))
    si = [q for q, i in enumerate(np.asarray(it.seg_item).tolist()) if i in new]
    ti = [q for q, i in enumerate(np.asarray(it.tri_item).tolist()) if i in new]
    return dict(it_kind=np.array([ITEM_KIND[k] for k in kinds], np.uint8),
                it_seg_a=np.asarray(it.seg_a, float).reshape(-1, 3)[si],
                it_seg_b=np.asarray(it.seg_b, float).reshape(-1, 3)[si],
                it_seg_item=np.array([new[int(it.seg_item[q])] for q in si], np.int32),
                it_tri=np.asarray(it.tri, float).reshape(-1, 9)[ti],
                it_tri_item=np.array([new[int(it.tri_item[q])] for q in ti], np.int32)), len(it.info) - len(keep)


def metal_arrays(ec, layer_z, p):
    """P1's metal sub-edges of the classes X6 counts (S, P, C, F, W), in base 13's order, with P1's class codes and a
    layer id: the layer whose plane holds both ends within layer_tol (P3-R1 (b)), -1 else (a tilted wall)."""
    keep = np.flatnonzero(np.isin(ec.cls, list(CLASS_CODE)))
    E = np.asarray(ec.E)[keep]
    za, zb = ec.X[E[:, 0], 2], ec.X[E[:, 1], 2]
    lay = np.full(len(E), -1, np.int32)
    for k, z in enumerate(layer_z.tolist()):
        lay[(np.abs(za - z) <= layer_tol(p)) & (np.abs(zb - z) <= layer_tol(p)) & (np.abs(za - zb) <= p.tau_id)] = k
    return dict(ec_a=ec.X[E[:, 0]].astype(float), ec_b=ec.X[E[:, 1]].astype(float),
                ec_class=np.array([CLASS_CODE[int(c)] for c in ec.cls[keep]], np.uint8), ec_layer=lay)


def conductor_arrays(md, st, ec_a, ec_b):
    """THE DEVICE-CONDUCTOR MAP FROM THE METAL (P3b 5.2; P5-R1): the metal triangles (attributes of the Setup's metal)
    joined when they share an edge (union-find, the smaller root kept), a piece named by its smallest node by
    position, ids in name order; per recorded sub-edge the conductor of the triangles on it (-1 none)."""
    T = md.tri[np.isin(md.tri_attr, np.array(sorted(st.metal), np.int64))]
    root = list(range(len(T)))

    def find(i):
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i
    first = {}
    for t, tri in enumerate(T.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            k = (min(a, b), max(a, b))
            if k in first:
                ra, rb = find(first[k]), find(t)
                root[max(ra, rb)] = min(ra, rb)
            else:
                first[k] = t
    piece = np.array([find(t) for t in range(len(T))], np.int64)
    names = {}
    for t, r in enumerate(piece.tolist()):
        for v in T[t].tolist():
            x = tuple(md.X[v].tolist())
            names[r] = min(names.get(r, x), x)
    order = sorted(names, key=lambda r: names[r])
    cid = {r: i for i, r in enumerate(order)}
    by_pos = {}
    for (a, b), t in first.items():
        pa, pb = tuple(md.X[a].tolist()), tuple(md.X[b].tolist())
        by_pos[(min(pa, pb), max(pa, pb))] = cid[int(piece[t])]
    sub = [by_pos.get((min(a, b), max(a, b)), -1) for a, b in zip(map(tuple, ec_a.tolist()), map(tuple, ec_b.tolist()))]
    return dict(dc_subedge=np.array(sub, np.int32), dc_name=np.array([names[r] for r in order], float).reshape(-1, 3),
                dc_triangle=np.array([cid[int(r)] for r in piece], np.int32))


def owner_arrays(owners):
    """Base 13's non-section owners in its order: tier, region, spans (chain, t0, t1), E_in and L_cap (T3 / T4)."""
    ns = [o for o in owners if o.tier in TIER]
    off = np.cumsum([0] + [len(o.spans) for o in ns]).astype(np.int32)
    sp = [s for o in ns for s in o.spans]
    return dict(own_tier=np.array([TIER[o.tier] for o in ns], np.uint8),
                own_region=np.array([o.region for o in ns], np.int32), own_span_off=off,
                own_span_chain=np.array([s[0] for s in sp], np.int32), own_span_t0=np.array([s[1] for s in sp], float),
                own_span_t1=np.array([s[2] for s in sp], float),
                own_e_in=np.array([o.info.get("E_in", np.nan) for o in ns], float),
                own_l_cap=np.array([o.info.get("L_cap", np.nan) for o in ns], float))


def record(seed):
    rng = np.random.default_rng(seed)
    polys, dom = random_layout(rng)
    md, st, ext = mesh_layout(polys, dom, h=2 * R)
    if st.ports:
        raise SystemExit("PORT-DECLARED: the recorder runs with no port (B13-R17)")
    box = capture()
    API.identify(md, st, R_m=R * 1e-6, exterior_attrs=ext, with_windows=False)
    if not box:
        return {"seed": seed, "chains": 0}
    p, chains = box["p"], box["chains"]
    rec = dict(meta=np.array([p.R, p.extent, p.tau_id, p.D, p.D + p.S, p.E_cap], float))
    rec.update(chain_arrays(chains, p))
    rec.update(claim_arrays(box["cl"], box["st"]))
    rec.update(member_arrays(box["shapes"], chains, p))
    items, n_image = item_arrays(box["it"])
    rec.update(items)
    rec.update(metal_arrays(box["ec"], rec["layer_z"], p))
    rec.update(conductor_arrays(md, st, rec["ec_a"], rec["ec_b"]))
    rec.update(owner_arrays(box["owners"]))
    rec["n_image_items"] = np.array([n_image], np.int32)
    path = os.path.join(OUT, "layout-seed%02d.npz" % seed)
    np.savez_compressed(path, **rec)
    t = rec["own_tier"].tolist()
    return {"seed": seed, "chains": len(chains), "claims": len(rec["cl_t0"]),
            "section": int(rec["cl_section"].sum()), "T2": t.count(2), "T3": t.count(3), "T4": t.count(4),
            "items": len(rec["it_kind"]), "image_items": n_image, "subedges": len(rec["ec_class"]),
            "conductors": len(rec["dc_name"]), "layers": len(rec["layer_z"]), "bytes": os.path.getsize(path)}


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    total = 0
    for seed in SEEDS:
        r = record(seed)
        total += r.get("bytes", 0)
        print(json.dumps(r), flush=True)
    print(json.dumps({"manifest_sha16": MANIFEST_SHA16, "layouts": len(SEEDS), "bytes": total}), flush=True)
