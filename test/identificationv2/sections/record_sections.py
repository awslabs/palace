# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3b, COMMIT 0 (design note 15.1 (a), 15.2, 21; rulings P3B-R4, R5, R7, R11, R12, R16, R19,
R20): THE RECORDER. Base 13's identify() as frozen (identv2-ref/base13, CODE-MANIFEST-v4b.txt, its venv) run on a layout or a
chip tile with five read-only hooks, and the answers P3b's C++ must give written beside it:
  (1) THE FULL REASON SET of every claim (strata6.section_test's local mask, P3B-R4), as bits over LIST Reason (base 13's
      REASONS less PORT: base 13's PORT is kept in a column of its own, it is no reason of P3b: decision 2493);
  (2) THE TAPER PIECES of the cut (the forced 'TAPER' claims) and THE THREE TAPER-NEIGHBOUR READINGS (9.5);
  (3) THE OUTER CLASS OF THE WALLS (7.1-7.2): a wall plane read OTHER is imaged as an open face only to find what would hold
      its image; every such image item is replaced by that plane's TRUNC item (CUT), then base 13's own sweep assembles the
      claims: the TRUNC-COND set exactly (7.2 (b); D18's oracle);
  (4) THE SECOND RECORDING (B13-R16: tools/strata16.py): the content's relation by the device's metal;
  (5) per claim its edge items within the band's reach a_drive + 2 h_K = 8.66 R (13.3).
On a chip (15.2 (iv)): every tile of the records of record re-run at its pass of record (retile13's scratch plan: nothing is
written into the reference), its owners checked equal to the record, every claim's parts in the tile's core mapped to the
GLOBAL chains by the curve pass's own map (chip_tiles._map_runs); then the counts of sec. 21: the stations of every stretch by
the rule (11.2) in the claim reading and in SR1's map reading, the stretch length read both ways (10.2), the taper readings,
the edge items per claim, the wall stations' SIDE (P3B-R20) and EXTERIOR-EDGE (5.2). Not run by CTest.
  python record_sections.py layout B13 MESH CONFIG OUT.npz             (a device or a window: every wall class, 7.3's line)
  python record_sections.py tile B13 PLAN SCRATCH CHIP K OUT.npz       (one chip tile; IDV2_DEVICE_DIR set)
  python record_sections.py tiles B13 PLAN SCRATCH CHIP OUTDIR NPROC   (every tile of a plan, a process pool)
  python record_sections.py chip B13 PLAN CHIP DIEL.npz OUTDIR OUT.json NPROC   (the chip's counts from the tiles' records)"""
import json
import os
import sys
import time

import numpy as np

# THE ONE ENUMERATION OF REASONS (LIST Reason, design note 12.3): base 13's REASONS [strata.py:13] less PORT (its index 0)
REASON_BITS = ("METAL3D", "CUT", "BENT", "CURVED", "OBLIQUE", "TAPER", "FACE", "TURN-NEIGHBOUR")
OUTER_CLASSES = ("NONE", "CONDUCTOR", "OPEN", "OTHER")      # LIST KeptDevice.outer_class
BAND_REACH_R = 3.0 + 2.0 * np.sqrt(2.0) * 2.0                # a_drive + 2 h_K = 8.66 R (9.4, 13.3)
T_R = 0.02                                                   # the cover's tolerance t at the operating point (11.2)
SIDE_PROBE_R = 1.0 / 64.0                                    # the wall side's probe offset beside a wall's trace (P3B-R20)
_H = {}                                                      # the hooks' records of the last identify() of this process


def reference(b13):
    """put base 13's code (a checked copy) on the path: identv2, tools, tools/sec, corpus."""
    for d in (b13, os.path.join(b13, "tools"), os.path.join(b13, "tools", "sec"), os.path.join(b13, "corpus")):
        if d not in sys.path:
            sys.path.insert(0, d)
    if os.environ.get("IDV2_DEVICE_DIR"):        # the chips' device meshes (identv2-g20 data/dev): metal13 reads them
        import metal13
        metal13.DEV = os.path.join(os.environ["IDV2_DEVICE_DIR"], "%s-device.npz")


def install_hooks(dm=None):
    """wrap strata6._first_reason (the mask), strata6.section_test (the forced taper pieces, the claims before the cut) and
    images.image_filter (the OTHER walls: 7.2 (b)); with dm, strata16.install (the second recording). Idempotent; only the
    filter can change an answer, and only where begin() names OTHER walls."""
    import identv2.images as IM
    import identv2.strata6 as S6
    o = _H.setdefault("orig", dict(first=S6._first_reason, test=S6.section_test, filt=IM.image_filter))

    def first(mask):
        _H["masks"].append(np.array(mask, np.int64))
        return o["first"](mask)

    def test(cl, *a, **k):
        _H["tests"].append((cl, dict(k.get("forced") or {})))
        return o["test"](cl, *a, **k)

    def filt(pm, pitem, it, chains, p):
        return other_filter(o["filt"], pm, pitem, it, chains, p, _H.get("other", set()))
    S6._first_reason, S6.section_test, IM.image_filter = first, test, filt
    if dm is not None and "dm" not in _H:
        import strata16
        strata16.install(dm)
        _H["dm"] = dm


def begin(other=()):
    """before one identify(): the hooks' records emptied; other = the wall attributes read as class OTHER."""
    _H.update(masks=[], tests=[], other=set(int(a) for a in other))


def other_filter(orig, pm, pitem, it, chains, p, other):
    """7.2 for the walls of class OTHER (their condition set 'natural' in the Setup, so that base 13 images them as OPEN
    faces and exempts a right-angle END: 7.2 (a)): base 13's filter, then in every sub-interval each image item of an OTHER
    plane group is replaced by that group's TRUNC items present there (reason CUT: 7.2 (b)); a sub-interval where several
    planes keep their TRUNC items is base 13's own CUT (it holds an OTHER TRUNC item: TRUNC-COND)."""
    qm, qi = orig(pm, pitem, it, chains, p)
    if not other or len(qi) == 0:
        return qm, qi
    from identv2.images import plane_groups
    gid = plane_groups(it, p)
    og = {g for k, g in gid.items() if int(it.info[k].get("attr", -1)) in other}
    if not og:
        return qm, qi
    img = np.array([gid.get(inf.get("plane_item"), -1) if "plane_item" in inf else -1 for inf in it.info], np.int64)
    trg = np.array([gid.get(k, -1) for k in range(len(it.kind))], np.int64)
    hit = np.isin(img[qi], list(og))
    if not hit.any():
        return qm, qi
    want = set(zip(qm[hit].tolist(), img[qi[hit]].tolist()))          # (sub-interval, OTHER group) holding its image
    add = [(int(m), int(k)) for m, k in zip(pm.tolist(), pitem.tolist()) if (int(m), int(trg[k])) in want]
    am = np.array([m for m, _ in add], qm.dtype)
    ai = np.array([k for _, k in add], qi.dtype)
    out_m, out_i = np.r_[qm[~hit], am], np.r_[qi[~hit], ai]
    o = np.lexsort((out_i, out_m))
    return out_m[o], out_i[o]


def _bits(mask):
    """base 13's reason mask (bit i = REASONS[i], PORT = bit 0) -> (LIST Reason's bits, base 13's PORT bit)."""
    m = np.asarray(mask, np.int64)
    return (m >> 1).astype(np.uint16), (m & 1).astype(bool)


def _parents(cl0, cl, tol):
    """per claim of the final claims the claim before THE CUT holding it (the cut only splits claims: containment
    within tau_id)."""
    out = np.full(len(cl.t0), -1, np.int64)
    if cl0 is None:
        return np.arange(len(cl.t0))
    for c in range(len(cl.t0)):
        m = np.flatnonzero((cl0.chain == cl.chain[c]) & (cl0.t0 <= cl.t0[c] + tol) & (cl0.t1 >= cl.t1[c] - tol))
        out[c] = int(m[0]) if len(m) else -1
    return out


def _csr(lists, dtype=np.int64):
    off = np.zeros(len(lists) + 1, np.int64)
    off[1:] = np.cumsum([len(x) for x in lists])
    return off, (np.concatenate([np.asarray(x, dtype) for x in lists]) if off[-1] else np.zeros(0, dtype))


def _near(g, src, dst, r):
    """claims of the set dst having a sub-segment within r of a sub-segment of a claim of src (base 13's own test)."""
    from identv2 import spatial
    out = np.zeros(len(g.L), bool)
    if len(src) == 0 or len(dst) == 0:
        return out
    ms, md = np.isin(g.seg_claim, src), np.isin(g.seg_claim, dst)
    cand = spatial.segment_pairs(g.seg_a[md], g.seg_b[md], g.seg_a[ms], g.seg_b[ms], r)
    if len(cand):
        out[g.seg_claim[md][cand[:, 0]]] = True
    return out


def taper_readings(I, g, reasons, piece):
    """9.5's three readings per claim: (a) base 13's 'first reason TAPER' (st.taper_nb, the code's); (b) 'TAPER in the
    set' (a section claim within D of a claim whose reason set holds TAPER); (c) the spec's station level (a station of a
    section claim within D of ANY taper piece of the cut, whatever its reason; stations = the claim's ends and the chain's
    R/8 grid strictly inside, S2's (4))."""
    from identv2 import spatial
    from identv2.split import chain_pos
    st, cl, p = I.strata, I.claims, I.params
    sec = np.flatnonzero(st.section)
    a = np.asarray(st.taper_nb, bool)
    b = _near(g, np.flatnonzero(reasons & (1 << REASON_BITS.index("TAPER"))), sec, p.D)
    c = np.zeros(len(cl.t0), bool)
    tp = np.flatnonzero(piece)
    if len(tp) and len(sec):
        mt = np.isin(g.seg_claim, tp)
        h = p.R / 8.0
        for k in sec.tolist():
            t0, t1 = float(cl.t0[k]), float(cl.t1[k])
            tie = 1e-9 * max(float(I.chains[int(cl.chain[k])].length), 1.0)       # GRID_TIE (K14)
            s = np.r_[t0, np.arange(np.ceil(t0 / h), np.floor(t1 / h) + 1) * h, t1]
            s = np.unique(s[(s == t0) | (s == t1) | ((s > t0 + tie) & (s < t1 - tie))])
            X = chain_pos(I.chains[int(cl.chain[k])], s)
            c[k] = len(spatial.segment_pairs(X, X, g.seg_a[mt], g.seg_b[mt], p.D)) > 0
    return a, b, c


def edge_items_within(I, g, r):
    """per claim the number of distinct EDGE items (LINE, C, F, W, DIEL; images included) with a segment within r of the
    claim, its own line excluded (13.3: the S2 reading scales with it)."""
    from identv2 import spatial
    from identv2.strata import EDGE_KINDS, own_line_items
    it, cl = I.items, I.claims
    out = np.zeros(len(cl.t0), np.int64)
    if len(it.seg_item) == 0 or len(g.seg_claim) == 0:
        return out
    ek = np.isin(it.kind_arr[it.seg_item], list(EDGE_KINDS))
    cand = spatial.segment_pairs(g.seg_a, g.seg_b, it.seg_a[ek], it.seg_b[ek], r)
    if len(cand) == 0:
        return out
    pr = np.unique(np.c_[g.seg_claim[cand[:, 0]], it.seg_item[ek][cand[:, 1]]], axis=0)
    pr = pr[pr[:, 1] != own_line_items(cl, it, I.chains)[pr[:, 0]]]
    np.add.at(out, pr[:, 0], 1)
    return out


def home_of(I):
    """per claim its T1 home (base 13's T1 owner whose spans hold the claim's midpoint), -1 for none."""
    cl, out = I.claims, np.full(len(I.claims.t0), -1, np.int64)
    t1 = [o for o in I.owners if o.tier == "T1"]
    for h, o in enumerate(t1):
        for c_, a, b in o.spans:
            L = float(I.chains[int(c_)].length)
            m = 0.5 * (cl.t0 + cl.t1)
            ins = (cl.chain == c_) & np.any([(a <= m + k * L) & (m + k * L <= b) for k in (-1, 0, 1)], axis=0)
            out[ins & (out < 0)] = h
    return out


def claims_record(I, other=()):
    """the per-claim answers of the last identify() with the hooks' records (15.1 (a)): one row a claim of base 13's
    final claims; LIST ClaimSet's fields where base 13 has them (t0 / t1 in base 13's chain arclength)."""
    import strata16
    from identv2.strata import claim_geometry
    cl, st, it, p = I.claims, I.strata, I.items, I.params
    n = len(cl.t0)
    mask = _H["masks"][-1]
    assert len(mask) == n, (len(mask), n)
    reasons, port = _bits(mask)
    cut = len(_H["tests"]) > 1
    forced = _H["tests"][-1][1] if cut else {}
    piece = np.array([isinstance(forced.get(c), tuple) and forced[c][0] == "TAPER" for c in range(n)], bool)
    g = claim_geometry(cl, I.chains, None, I.pieces)
    ta, tb, tc = taper_readings(I, g, reasons, piece)
    ctx = [np.asarray(cl.items(c), np.int64) for c in range(n)]
    otr = np.array([k == "TRUNC" and int(inf.get("attr", -1)) in set(other) for k, inf in zip(it.kind, it.info)], bool)
    lo = reasons & -reasons
    first = np.where(reasons == 0, -1, np.log2(np.maximum(lo, 1)).astype(np.int64)).astype(np.int8)
    L = strata16.LAST if strata16.LAST.get("cl") is cl else {}
    rec = dict(chain=np.asarray(cl.chain, np.int32), t0=np.asarray(cl.t0, float), t1=np.asarray(cl.t1, float),
               section=np.asarray(st.section, np.uint8), reasons=reasons, first=first, port=port.astype(np.uint8),
               b13_reason=np.asarray(st.reason, np.int8), s_taper=np.asarray(st.s_taper, np.uint8),
               taper_nb=ta.astype(np.uint8), taper_nb_set=tb.astype(np.uint8), taper_nb_station=tc.astype(np.uint8),
               taper_piece=piece.astype(np.uint8), parent=_parents(_H["tests"][0][0] if cut else None, cl, p.tau_id),
               trunc_cond=np.array([bool(otr[x].any()) if len(x) else False for x in ctx], np.uint8),
               edge_items_8p66R=edge_items_within(I, g, BAND_REACH_R * p.R), home=home_of(I),
               content=np.array([repr(x) for x in st.content]),
               content_metal=np.array([repr(x) for x in L["metal"]]) if L else np.array([""] * n))
    rec["context_off"], rec["context"] = _csr(ctx)
    return rec, g


def s2_record(st):
    """S2 [R6]'s per (claim, item) answers and per claim its sample stations (9.2 (4)-(6)): the gate's 'T', band, off."""
    res = getattr(st, "res", None)
    if res is None:
        return {}
    out = {"s2_" + k: np.asarray(res[k]) for k in ("claim", "item", "off", "span", "gamma", "ok", "band", "seen") if k in res}
    cs = sorted(res["stations"])
    out["s2st_claim"] = np.array(cs, np.int64)
    for j, name in enumerate(("s", "T", "band")):
        lists = [np.zeros(0) if res["stations"][c][j] is None else np.asarray(res["stations"][c][j]) for c in cs]
        out["s2st_" + name + "_off"], out["s2st_" + name] = _csr(lists, float if j == 0 else np.uint8)
    return out


def items_record(I):
    """K1's items (LIST ItemSet's content as base 13 has it): kind, the edge segments, a patch's plane and attribute."""
    it = I.items
    pl = [inf.get("plane") for inf in it.info]
    return dict(item_kind=np.array(list(it.kind)), seg_a=np.asarray(it.seg_a, float), seg_b=np.asarray(it.seg_b, float),
                seg_item=np.asarray(it.seg_item, np.int64),
                item_attr=np.array([int(inf.get("attr", -1)) for inf in it.info], np.int64),
                item_cond=np.array([str(inf.get("cond", "")) for inf in it.info]),
                item_image_of=np.array([int(inf.get("image_of", -1)) for inf in it.info], np.int64),
                plane_p0=np.array([x[0] if x is not None else [np.nan] * 3 for x in pl], float).reshape(-1, 3),
                plane_n=np.array([x[1] if x is not None else [np.nan] * 3 for x in pl], float).reshape(-1, 3))


def _attrs(e):
    out = []
    for x in e if isinstance(e, list) else [e]:
        out += list(x.get("Attributes", [])) + [a for el in x.get("Elements", []) for a in el.get("Attributes", [])]
    return {int(a) for a in out}


def boundary_words(cfg):
    """5.1 and 7.1 read from the run's file ONCE: per attribute its metal kind or refusal, else its condition word."""
    b = cfg.get("Boundaries", {})
    metal, refused, word = set(), {}, {}
    for k in ("PEC", "Ground", "PrescribedPotential"):
        metal |= _attrs(b.get(k, []))
    for t in b.get("Terminal", []):
        metal |= _attrs(t)
    for z in b.get("Impedance", []):
        ls = z.get("Ls", 0.0) > 0.0 and z.get("Rs", 0.0) == 0.0 and z.get("Cs", 0.0) == 0.0
        metal |= _attrs(z) if ls else set()
        refused.update({a: "Impedance" for a in (set() if ls else _attrs(z))})
    for k in ("Conductivity", "RationalImpedance"):
        refused.update({a: k for a in _attrs(b.get(k, []))})
    for k, v in b.items():
        if k not in ("Postprocessing", "PEC", "Ground", "PrescribedPotential", "Terminal"):
            word.update({a: k for a in _attrs(v)})
    return metal, refused, word


def outer_class(word):
    """7.1's table: a condition word of a NON-metal outer face -> OPEN or OTHER (no word: natural, OPEN; C18: any word
    not listed reads OTHER)."""
    return 2 if word in (None, "PMC", "ZeroCharge") else 3


def components(tri):
    """connected pieces of a triangle set through shared edges (welded vertex ids: a conforming mesh)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    E = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    own = np.tile(np.arange(len(tri)), 3)
    o = np.lexsort((E[:, 1], E[:, 0]))
    E, own = E[o], own[o]
    s = np.all(E[1:] == E[:-1], axis=1)
    g = coo_matrix((np.ones(int(s.sum())), (own[:-1][s], own[1:][s])), shape=(len(tri), len(tri)))
    return connected_components(g, directed=False)[1]


def face_counts(md):
    """per boundary triangle the number of volume elements it bounds (1 = one-sided): a tile's from its whole mesh, a
    layout's from its volume elements (base 13's classes.volume_faces, as classify reads it)."""
    if md.face_count is not None:
        return np.asarray(md.face_count)
    from identv2 import classes
    return np.asarray(classes.volume_faces(md.tri, md.tet, md.tet_attr)[0])


def metal_partition(md, cfg):
    """5.1-5.2 on a mesh: the exterior FACES (a metal-kind face on a box plane), the chain metal, THE CONDUCTORS (pieces of
    ALL metal-kind faces, the exterior included), TWO-PIECES nodes, JOINED / ALONE, the refusals off the box; the outer
    class of every one-sided face that is not chain metal (6.1) and, per box plane, its classes (7.3's line)."""
    metal, refused, word = boundary_words(cfg)
    X, T, A = md.X, np.asarray(md.tri), np.asarray(md.tri_attr)
    lo, hi, V = X.min(0), X.max(0), X[np.asarray(md.tri)]
    plane = np.full(len(T), -1, np.int64)
    for a in range(3):
        for j, s in enumerate((lo[a], hi[a])):
            on = np.all(np.abs(V[:, :, a] - s) <= 1e-9 * max(1.0, float(hi[a] - lo[a])), axis=1)
            plane[on & (plane < 0)] = 2 * a + j
    mk = np.isin(A, sorted(metal))
    ext = mk & (plane >= 0)
    idx = np.flatnonzero(mk)
    lab = components(T[idx]) if len(idx) else np.zeros(0, np.int64)
    cm = ~ext[idx]
    before = components(T[idx[cm]]) if cm.any() else np.zeros(0, np.int64)
    per = [np.unique(before[lab[cm] == c]) for c in range(int(lab.max(initial=-1)) + 1)]
    on_n = np.zeros(len(X), np.int64)
    for c in range(len(per)):
        on_n[np.unique(T[idx[lab == c]])] += 1
    oc = np.zeros(len(T), np.uint8)
    one = (face_counts(md) == 1) & ~(mk & ~ext)
    oc[one] = [1 if ext[k] else outer_class(word.get(int(A[k]))) for k in np.flatnonzero(one)]
    planes = {nm: {OUTER_CLASSES[c]: int(((plane == q) & (oc == c)).sum()) for c in (1, 2, 3) if ((plane == q) & (oc == c)).any()}
              for q, nm in enumerate(("x-", "x+", "y-", "y+", "z-", "z+"))}
    return dict(conductors=len(per), pieces_chain_metal=int(before.max(initial=-1)) + 1, exterior_triangles=int(ext.sum()),
                joined=sum(len(x) > 1 for x in per), alone=sum(len(x) == 0 for x in per), two_pieces_nodes=int((on_n > 1).sum()),
                refused=sorted({(int(a), refused[int(a)]) for a in A[np.isin(A, sorted(refused)) & (plane < 0)]}),
                planes=planes, off_box_outer=int((one & (plane < 0) & (oc > 0)).sum())), oc, plane


def _run(md, setup, other=(), **kw):
    """one identify() with the hooks emptied first; the record of its claims, items and S2 answers."""
    from identv2.api import identify
    begin(other)
    t0 = time.time()
    I = identify(md, setup, with_windows=False, **kw)
    rec, g = claims_record(I, other)
    rec.update(items_record(I))
    rec.update(s2_record(I.strata))
    return I, rec, g, time.time() - t0


def near_wall_length(chains, walls, D):
    """7.3's L: the length of chain-metal edge (the kept polylines) closer than D to a wall plane (axis, value): on a
    segment the distance to an axis plane is linear, so the part within D of the union of planes is exact."""
    L = 0.0
    for ch in chains:
        x = np.vstack([ch.x, ch.x[:1]]) if ch.loop else np.asarray(ch.x, float)
        for P, Q in zip(x[:-1], x[1:]):
            iv = []
            for a, c in walls:
                p, q = P[a] - c, Q[a] - c
                if abs(q - p) < 1e-300:
                    iv += [(0.0, 1.0)] if abs(p) < D else []
                    continue
                lo, hi = sorted(((-D - p) / (q - p), (D - p) / (q - p)))
                if min(hi, 1.0) > max(lo, 0.0):
                    iv.append((max(lo, 0.0), min(hi, 1.0)))
            iv.sort()
            cov, end = 0.0, 0.0
            for a_, b_ in iv:
                cov += max(0.0, b_ - max(a_, end))
                end = max(end, b_)
            L += cov * float(np.linalg.norm(Q - P))
    return L


def layout_dm(md, cfg, scratch):
    """the second recording's device metal on a layout (B13-R16): its OWN conductors (5.2) as strata16 reads a device
    (an npz of X, metal_tri, metal_comp in scratch)."""
    import strata16
    metal, _, _ = boundary_words(cfg)
    T = np.asarray(md.tri)
    idx = np.flatnonzero(np.isin(np.asarray(md.tri_attr), sorted(metal)))
    path = os.path.join(scratch, "layout-device.npz")
    np.savez(path, X=md.X, metal_tri=T[idx], metal_comp=components(T[idx]))
    return strata16.device_metal(path)


def _save(out, rec, meta):
    """one npz: every array as it is, strings as unicode arrays, the summary as a JSON string 'meta'."""
    np.savez_compressed(out, meta=np.array(json.dumps(meta, default=float)), **rec)


def limit_summary(I, rec, wall_planes, wall_attrs):
    """7.3's numbers of an OTHER run: L (edge within D of an OTHER wall), L' and m (the TRUNC-COND claims), the sections
    among them, Q26's mixed claims (a TRUNC-COND claim on a chain that ends at right angles on a wall, touching that end)."""
    from identv2.images import perpendicular_ends
    p, cl, it = I.params, I.claims, I.items
    tc = rec["trunc_cond"].astype(bool)
    ln = rec["t1"] - rec["t0"]
    wtr = {k for k, kd in enumerate(it.kind) if kd == "TRUNC" and int(it.info[k].get("attr", -1)) in set(wall_attrs)}
    pe = {int(c) for tr, c in perpendicular_ends(it, I.chains, p) if tr in wtr}
    mixed = [c for c in np.flatnonzero(tc).tolist() if int(cl.chain[c]) in pe and
             (rec["t0"][c] <= p.tau_id or rec["t1"][c] >= I.chains[int(cl.chain[c])].length - p.tau_id)]
    return dict(L_um=near_wall_length(I.chains, wall_planes, p.D), trunc_cond_um=float(ln[tc].sum()),
                trunc_cond_claims=int(tc.sum()), trunc_cond_sections=int((tc & (rec["section"] > 0)).sum()),
                mixed_claims=len(mixed), chains_right_angle_on_wall=len(pe), claims=int(len(ln)), edge_um=float(ln.sum()))


def run_layout(b13, mesh, config, out):
    """15.2 (iii): a device or a window under its file of record (its walls as the file gives them) and under each wall
    class: OPEN and OTHER are run; CONDUCTOR's claims are OPEN's by construction (the same images, odd: 7.2) and only its
    partition is made (the walls exterior: they connect)."""
    import copy
    reference(b13)
    from identv2.mesh import read_msh2, setup_from_config
    md, base, cfg = read_msh2(mesh), setup_from_config(config), json.load(open(config))
    part, oc, plane = metal_partition(md, cfg)
    wall = (plane >= 0) & (oc >= 2)
    wattrs = sorted(set(np.asarray(md.tri_attr)[wall].tolist()))
    lo, hi = md.X.min(0), md.X.max(0)
    wplanes = [(q // 2, (lo, hi)[q % 2][q // 2]) for q in sorted(set(plane[wall].tolist()))]
    install_hooks(layout_dm(md, cfg, os.path.dirname(os.path.abspath(out))))
    I, ro, _, to = _run(md, base)
    oth = copy.deepcopy(base)
    oth.conditions.update({a: "natural" for a in wattrs})
    J, rx, _, tx = _run(md, oth, other=wattrs)
    cc = copy.deepcopy(cfg)
    cc.setdefault("Boundaries", {}).setdefault("PEC", {}).setdefault("Attributes", []).extend(wattrs)
    meta = dict(mesh=mesh, config=config, walls=wattrs, wall_planes=[[int(a), float(c)] for a, c in wplanes],
                conditions={str(a): base.conditions.get(a, "natural") for a in wattrs}, partition=part,
                partition_walls_conductor=metal_partition(md, cc)[0], open=limit_summary(I, ro, wplanes, []),
                other=limit_summary(J, rx, wplanes, wattrs), seconds=[round(to, 1), round(tx, 1)])
    _save(out, {**{"open_" + k: v for k, v in ro.items()}, **{"other_" + k: v for k, v in rx.items()},
                "outer_class": oc, "box_plane": plane}, meta)
    print(json.dumps({k: v for k, v in meta.items() if k != "partition_walls_conductor"}, default=float))


def hook_identify():
    """wrap identv2.api.identify so that a tile run by chip_tiles.run_tile leaves its Identification here (idempotent)."""
    import identv2.api as api
    o = _H.setdefault("orig_identify", api.identify)

    def ident(*a, **k):
        _H["ident"] = o(*a, **k)
        return _H["ident"]
    api.identify = ident


def core_intervals(CT, ch, core):
    """the tile chain's arclength intervals inside the tile's core (chip_tiles.clip_core on its kept segments)."""
    x = np.vstack([ch.x, ch.x[:1]]) if ch.loop else np.asarray(ch.x, float)
    s = np.asarray(ch.s, float)[:len(x)]
    A, B = x[:-1], x[1:]
    A2, B2, k = CT.clip_core(A, B, core)
    ln = np.maximum(np.linalg.norm(B[k] - A[k], axis=1), 1e-300)
    lo = s[k] + (s[k + 1] - s[k]) * np.linalg.norm(A2 - A[k], axis=1) / ln
    hi = s[k] + (s[k + 1] - s[k]) * np.linalg.norm(B2 - A[k], axis=1) / ln
    out = []
    for a, b in zip(lo.tolist(), hi.tolist()):
        if out and a <= out[-1][1] + 1e-12 * max(1.0, abs(a)):
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def tile_runs(CT, pdir, grep, chains):
    """per tile chain its runs on the GLOBAL chains by the curve pass's own map (curve/index.npz; as curve_for reads it)."""
    z = _H.setdefault("cix", {}).get(pdir)
    if z is None:
        q = np.load(os.path.join(pdir, "curve", "index.npz"))
        z = _H["cix"][pdir] = {k: q[k] for k in q.files}
    out = []
    for ch in chains:
        gid = np.asarray(grep[ch.nodes], np.int64)
        lo, hi = np.searchsorted(z["node"], gid, "left"), np.searchsorted(z["node"], gid, "right")
        chain_at, s_of, gs = {}, {}, set()
        for v, a, b in zip(gid.tolist(), lo.tolist(), hi.tolist()):
            for r in range(a, b):
                g = int(z["chain"][r])
                chain_at.setdefault(v, []).append(g)
                s_of[(v, g)] = float(z["s"][r])
                gs.add(g)
        out.append(CT._map_runs({"nodes": gid, "s": ch.s, "loop": ch.loop, "x": ch.x}, chain_at, s_of,
                                {g: float(z["length"][g]) for g in gs}, {g: bool(z["loop"][g]) for g in gs}))
    return out, z


def claim_parts(CT, ch, runs, civ, t0, t1, z):
    """the parts of the claim [t0, t1] of a tile chain inside the tile's core, on the global chains: ([(g, a, b)], the
    claim's in-core length on the tile chain)."""
    L, out, inc = float(ch.length), [], 0.0
    for sh in CT._shifts(L, ch.loop):
        for lo, hi in civ:
            a, b = max(t0 + sh, lo), min(t1 + sh, hi)
            inc += max(0.0, b - a)
            for ru, x0, x1 in (CT._run_parts(runs, a, b, L, False) if b > a else []):
                g = int(ru["g"])
                out += [(g, u, v) for u, v in CT._to_global(ru, x0, x1, float(z["length"][g]), bool(z["loop"][g]))]
    return out, inc


def run_tile_record(b13, plan, sdir, chip, k, out):
    """15.2 (iv): one tile of a chip's records of record re-run at its pass of record in retile13's scratch plan (nothing is
    written into the reference), its owners checked equal to the record; every claim with a part in the core kept, with
    its parts on the global chains (g, a, b) and its length in the core."""
    import pickle
    reference(b13)
    import chip_tiles as CT
    import retile13
    import strata16
    retile13.scratch(plan, sdir)
    k = int(k)
    rec0 = pickle.load(open(os.path.join(plan, "out", "%d.pkl" % k), "rb"))["rec"]
    install_hooks(strata16.device_metal(chip))
    hook_identify()
    begin()
    t0 = time.time()
    CT.run_tile(sdir, k, rec0["pass"])
    new = pickle.load(open(os.path.join(sdir, "out", "%d.pkl" % k), "rb"))["rec"]
    for f in os.listdir(os.path.join(sdir, "out")):
        if f.startswith("%d." % k):
            os.remove(os.path.join(sdir, "out", f))          # the scratch plan keeps no tile output
    I = _H["ident"]
    rec, _ = claims_record(I)
    runs, z = tile_runs(CT, plan, np.load(os.path.join(plan, "tiles", "%d.npz" % k))["grep"], I.chains)
    civ = [core_intervals(CT, ch, rec0["core"]) for ch in I.chains]
    parts = [claim_parts(CT, I.chains[c], runs[c], civ[c], a, b, z) for c, a, b in zip(rec["chain"], rec["t0"], rec["t1"])]
    return _tile_save(out, k, rec, parts, new["owners"] == rec0["owners"], rec0, time.time() - t0)


def _tile_save(out, k, rec, parts, same, rec0, secs):
    """one tile's npz: the rows of the claims with a part in the core (their context re-packed), their global parts, and
    the in-core length that the curve pass's map did not place (unmapped: 0 expected)."""
    import resource
    ch = rec["chain"]
    inc = np.array([x[1] for x in parts])
    parts = [x[0] for x in parts]
    mapped = np.array([sum(b - a for _, a, b in x) for x in parts])
    keep = np.flatnonzero((inc > 0) | (mapped > 0))
    ctx = [rec["context"][rec["context_off"][c]:rec["context_off"][c + 1]] for c in keep.tolist()]
    row = {f: v[keep] for f, v in rec.items() if f not in ("context", "context_off") and len(v) == len(ch)}
    row["context_off"], row["context"] = _csr(ctx)
    pp = [parts[c] for c in keep.tolist()]
    row["parts_off"], flat = _csr([np.array(x, float).reshape(-1, 3) for x in pp], float)
    row["parts"] = flat.reshape(-1, 3)
    row["in_core_um"] = inc[keep]
    meta = dict(tile=k, pass_no=rec0["pass"], core=rec0["core"], owners_equal=bool(same), claims=int(len(ch)),
                kept=int(len(keep)), unmapped_um=float(max(0.0, (inc - mapped)[keep].sum())), seconds=round(secs, 1),
                peak_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576.0)
    _save(out, row, meta)
    return meta


def _tile_job(a):
    try:
        return run_tile_record(*a)
    except Exception as e:                                    # a tile that fails is named, never skipped silently
        return dict(tile=int(a[4]), error=repr(e))


def run_tiles(b13, plan, sdir, chip, outdir, nproc):
    """every tile of a plan's records of record through a process pool; a tile already recorded is kept (a re-run resumes)."""
    from multiprocessing import Pool
    reference(b13)
    import retile13
    retile13.scratch(plan, sdir)
    os.makedirs(outdir, exist_ok=True)
    ks = sorted(int(f[:-4]) for f in os.listdir(os.path.join(plan, "out")) if f.endswith(".pkl") and not f.endswith(".ex.pkl"))
    jobs = [(b13, plan, sdir, chip, k, os.path.join(outdir, "%d.npz" % k)) for k in ks
            if not os.path.exists(os.path.join(outdir, "%d.npz" % k))]
    print(json.dumps(dict(plan=plan, tiles=len(ks), to_run=len(jobs))), flush=True)
    with Pool(int(nproc), maxtasksperchild=8) as pool:
        for m in pool.imap_unordered(_tile_job, jobs, chunksize=1):
            print(json.dumps(m, default=float), flush=True)


def _rate(P, Q, xm, lim):
    """the largest |d(across, height) / d(along)| of the segments P -> Q (frame rows: along, across[, height]) crossing the
    normal plane along = xm inside the box |across|, |height| <= lim: an interval end's EXACT rate (11.1)."""
    m = (P[:, 0] - xm) * (Q[:, 0] - xm) < 0
    if not m.any():
        return 0.0
    d = (Q[m] - P[m]) / (Q[m, 0] - P[m, 0])[:, None]
    Y = P[m] + (xm - P[m, 0])[:, None] * d
    ins = np.all(np.abs(Y[:, 1:]) <= lim, axis=1)
    return float(np.abs(d[ins, 1:]).max()) if ins.any() else 0.0


def _crossings(P, Q, xm, a):
    """the DIEL edges' crossings of the normal plane along = xm inside the box |across|, |height| <= a: (across, height)."""
    m = (P[:, 0] - xm) * (Q[:, 0] - xm) < 0
    Y = P[m] + ((xm - P[m, 0]) / (Q[m, 0] - P[m, 0]))[:, None] * (Q[m] - P[m])
    return Y[(np.abs(Y[:, 1]) <= a) & (np.abs(Y[:, 2]) <= a)][:, 1:]


def sheet_faces(cache, config, tol):
    """P3B-R20's reading (one sentence, NOTES.md): per horizontal plane z the mesh faces lying in it that have SUBSTRATE
    on a side: a tagged face whose two volume materials include one of permittivity other than 1 (the cache's 'side'
    holds material entry indices of the configuration), an untagged material interface always; a 2D tree each."""
    from scipy.spatial import cKDTree
    z, cfg = np.load(cache, mmap_mode="r"), json.load(open(config))
    mats = cfg["Domains"]["Materials"]
    vac = [i for i, m in enumerate(mats) if np.all(np.asarray(m.get("Permittivity", 1.0), float) == 1.0)]
    S = np.asarray(z["side"])
    ok = ((S >= 0) & ~np.isin(S, vac)).any(axis=1)
    V = np.asarray(z["X"])[np.r_[np.asarray(z["tri"])[ok], np.asarray(z["untagged"])]]
    V = V[np.ptp(V[:, :, 2], axis=1) <= tol]
    zz, out = np.round(V[:, 0, 2], 6), {}
    for h in np.unique(zz).tolist():
        T = V[zz == h][:, :, :2]
        c = T.mean(axis=1)
        r = np.linalg.norm(T - c[:, None], axis=2).max(axis=1)
        k = np.ceil(np.log2(np.maximum(r, 1e-6) / 1e-6)).astype(np.int64)   # size classes: a graded mesh meets O(1)
        out[h] = [(cKDTree(c[k == q]), T[k == q], float(r[k == q].max())) for q in np.unique(k).tolist()]
    return out


def substrate_at(faces, z0, xy, tol):
    """a point of the plane z0 has substrate beneath when it lies in one of that plane's faces (barycentric, within tol)."""
    for tree, T, r in faces.get(round(float(z0), 6), []):
        for i in tree.query_ball_point(xy, r):
            a, b, c = T[i]
            M = np.array([b - a, c - a]).T
            if abs(np.linalg.det(M)) > 0:
                l1, l2 = np.linalg.solve(M, xy - a)
                if l1 >= -tol and l2 >= -tol and l1 + l2 <= 1 + tol:
                    return True
    return False


def _metal_frame(lay, zs, A, u, n, L, a, R):
    """the metal segments of the sheets zs near the own straight piece in its frame (along, across): as stationrule."""
    X = A[None, :] + np.linspace(0.0, L, max(2, int(np.ceil(L / (0.5 * R))) + 1))[:, None] * u[None, :]
    MP, MQ = [np.zeros((0, 2))], [np.zeros((0, 2))]
    for z in zs:
        ids = lay.near(z, X, a + 0.5 * R)
        if len(ids):
            sh = lay.sheets[z]
            MP.append(np.c_[(sh["A"][ids] - A) @ u, (sh["A"][ids] - A) @ n])
            MQ.append(np.c_[(sh["B"][ids] - A) @ u, (sh["B"][ids] - A) @ n])
    return np.concatenate(MP), np.concatenate(MQ)


def wall_side(P, Q, A, u, n, nm, xm, a, z0, R):
    """P3B-R20 / R22 (A) at one wall sub-stretch's midpoint: per DIEL crossing (x_w, h_w) the probes of THE PLANE THAT
    HOLDS IT (a plane of faces within 1e-3 R of its height; none: the own sheet plane) at
    x_w +- R/64 on the normal line; side +1 = the vacuum toward the metal (along n_m), -1 away, 0 UNDECIDED (both probes
    or neither on substrate). Returns (crossings, +1, -1, undecided, crossings off the sheet plane (|h| > 1e-3 R), of them
    undecided)."""
    sg = 1.0 if float(n @ nm[:2]) >= 0 else -1.0
    out = [0, 0, 0, 0, 0, 0]
    keys = np.array(sorted(_H["faces"]))
    for x_w, h_w in _crossings(P, Q, xm, a):
        j = int(np.argmin(np.abs(keys - (z0 + h_w))))         # P3B-R22 (A): the plane that holds the crossing
        zp = float(keys[j]) if abs(keys[j] - (z0 + h_w)) <= 1e-3 * R else z0     # no plane holds it: the own plane
        hp, hm = (substrate_at(_H["faces"], zp, A + xm * u + (x_w + d * SIDE_PROBE_R * R) * n, 1e-9) for d in (1.0, -1.0))
        out[0] += 1
        k = 3 if hp == hm else (1 if (not hp) == (sg > 0) else 2)
        out[k] += 1
        if abs(h_w) > 1e-3 * R:
            out[4] += 1
            out[5] += int(k == 3)
    return tuple(out)


def rate_rows(g, sa, sb):
    """sr1_13.stretch_stations's sub-stretches of chain g's [sa, sb] (its code path: events 11.1) with the EXACT rates of
    their interval ends and the wall side: rows (g, s0, s1, wall in, wall out, v metal, v diel, wall_side's six counts)."""
    S = _H["S"]
    lay, ch, R = S._G["lay"], S._G["chains"][g], S._G["lay"].R
    a, z0 = S.A_R * R, float(ch.x[0, 2])
    zf = lay.facing(z0)
    zs = [z0] if zf is None else [z0, zf]
    sc = np.asarray(ch.s, float)
    rows = []
    for s0, s1 in zip(*(lambda c: (c[:-1], c[1:]))(np.unique(np.r_[sa, sc[(sc > sa) & (sc < sb)], sb]))):
        A, B = S.sec13.at(ch, s0)[0], S.sec13.at(ch, s1)[0]
        L = float(np.linalg.norm(B - A))
        if L <= S.EV_TOL_UM:
            continue
        u = (B - A) / L
        n = np.array([-u[1], u[0]])
        nm = np.asarray(ch.nmetal, float)[min(int(np.searchsorted(sc, s0 + 0.5 * (s1 - s0)) - 1), len(ch.nmetal) - 1)]
        P, Q, po = S._diel_frame(A, u, n, L, a, z0)
        ev = np.unique(np.r_[0.0, L, np.concatenate([S._metal_events(A, u, n, L, a, lay, z) for z in zs] + [S._diel_events(P, Q, a, L)])])
        ev = ev[np.r_[True, np.diff(ev) > S.EV_TOL_UM]]
        MP, MQ = _metal_frame(lay, zs, A, u, n, L, a, R)
        for e0, e1 in zip(ev[:-1], ev[1:]):
            xm = 0.5 * (e0 + e1)
            w = S._wall_at(P, Q, po, xm, a)
            sd = wall_side(P, Q, A, u, n, nm, xm, a, z0, R) if (w[0] or w[1]) else (0,) * 6
            rows.append((g, s0 + e0 * (s1 - s0) / L, s0 + e1 * (s1 - s0) / L) + w + (_rate(MP, MQ, xm, a), _rate(P, Q, xm, a)) + sd)
    return rows


def _union(iv):
    """intervals (a, b) as sorted disjoint intervals; two parts within 1e-6 mesh units are one (5e-7 R: the parts of one
    stretch in two tiles' cores meet at the core boundary through two tiles' maps)."""
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 1e-6:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def _minus(A, B):
    """the length of the union A less the union B (both sorted and disjoint): a sweep."""
    tot, j = 0.0, 0
    for a, b in A:
        while j < len(B) and B[j][1] <= a:
            j += 1
        cov, k = 0.0, j
        while k < len(B) and B[k][0] < b:
            cov += max(0.0, min(b, B[k][1]) - max(a, B[k][0]))
            k += 1
        tot += (b - a) - cov
    return tot


def load_tiles(outdir):
    """every tile record of a chip: the rows (tile, its fields) and the parts (row, g, a, b); the tiles' metas."""
    rows, parts, metas = {}, [], []
    for f in sorted(os.listdir(outdir), key=lambda x: int(x.split(".")[0]) if x[0].isdigit() else -1):
        if not f.endswith(".npz"):
            continue
        z = np.load(os.path.join(outdir, f))
        metas.append(json.loads(str(z["meta"])))
        n0 = sum(len(v) for v in rows.get("section", []))
        for k in ("section", "reasons", "first", "port", "s_taper", "taper_nb", "taper_nb_set", "taper_nb_station",
                  "taper_piece", "trunc_cond", "edge_items_8p66R", "home", "in_core_um"):
            rows.setdefault(k, []).append(z[k])
        rows.setdefault("tile", []).append(np.full(len(z["section"]), metas[-1]["tile"]))
        o = z["parts_off"]
        parts.append(np.c_[n0 + np.repeat(np.arange(len(o) - 1), np.diff(o)), z["parts"]])
    return {k: np.concatenate(v) for k, v in rows.items()}, np.concatenate(parts), metas


def _chunk(items):
    return [r for g, a, b in items for r in rate_rows(int(g), float(a), float(b))]


def stations_of(name, stretches, pool, nproc):
    """11.2 on a set of stretches [(g, a, b)]: the sub-stretches (rate_rows), n = max(1, ceil(4 v l / t)) at t = 0.02 R,
    and P3B-R20's wall sides; one summary line."""
    parts = [q for q in np.array_split(np.arange(len(stretches)), nproc * 16) if len(q)]
    rows = [r for part in pool.map(_chunk, [[stretches[i] for i in q] for q in parts], chunksize=1) for r in part]
    rows = np.array(rows, float).reshape(-1, 13)
    R = float(_H["S"]._G["R"])
    ell, v = rows[:, 2] - rows[:, 1], np.maximum(rows[:, 5], rows[:, 6])
    n = np.maximum(1, np.ceil(4.0 * v * ell / (T_R * R) - 1e-12)).astype(np.int64)
    wall, und = (rows[:, 3] > 0) | (rows[:, 4] > 0), rows[:, 10] > 0
    return dict(set=name, stretches=len(stretches), length_um=float(ell.sum()), substretches=int(len(rows)),
                stations=int(n.sum()), wall_substretches=int(wall.sum()), wall_stations=int(n[wall].sum()),
                wall_um=float(ell[wall].sum()), wall_crossings=int(rows[:, 7].sum()), side_plus=int(rows[:, 8].sum()),
                side_minus=int(rows[:, 9].sum()), side_undecided_crossings=int(rows[:, 10].sum()),
                off_plane_crossings=int(rows[:, 11].sum()), off_plane_undecided=int(rows[:, 12].sum()),
                undecided_substretches=int(und.sum()), undecided_stations=int(n[und].sum()), undecided_um=float(ell[und].sum()),
                split_substretches=int((n > 1).sum())), rows


def map_pieces(pres, chains, kinds):
    """SR1's reading: the map's pieces of the given kinds (0 SECTION, 1 arms, 2 corner / window claims) as stretches,
    a loop's taken modulo its length and split at 0 (sr1_13.stretches for kind 0)."""
    out = []
    for g, (r, ch) in enumerate(zip(pres, chains)):
        if r is None or r.get("null") or not r["T"] > 0:
            continue
        T = float(r["T"])
        for a, b, kind, _ in r["pm"]["pieces"]:
            a, b = float(a), float(b)
            if int(kind) not in kinds or b - a <= 1e-9:
                continue
            if ch.loop:
                k = np.floor(a / T)
                a, b = a - k * T, b - k * T
                out += [(g, a, T), (g, 0.0, b - T)] if b > T + 1e-9 else [(g, a, min(b, T))]
            else:
                out.append((g, max(a, 0.0), min(b, T)))
    return out


def exterior_edge(plan, chains):
    """5.2's EXTERIOR-EDGE on a chip: the length of the global chains' raw polylines lying on an edge that an exterior face
    bounds (0 expected; D19), beside the junction: the edges an exterior face shares with the chain metal."""
    pl = json.load(open(os.path.join(plan, "plan.json")))
    z = np.load(pl["cache"], mmap_mode="r")
    metal, _, _ = boundary_words(json.load(open(json.load(open(pl["cache"] + ".json"))["config"])))
    X, T, A = np.asarray(z["X"]), np.asarray(z["tri"]), np.asarray(z["tri_attr"])
    lo, hi, V, N = X.min(0), X.max(0), X[T], np.int64(len(X))
    onb = np.zeros(len(T), bool)
    for a in range(3):
        for c in (lo[a], hi[a]):
            onb |= np.all(np.abs(V[:, :, a] - c) <= 1e-9 * max(1.0, float(hi[a] - lo[a])), axis=1)
    mk = np.isin(A, sorted(metal))

    def keys(F):
        E = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
        return np.unique(E[:, 0] * N + E[:, 1])
    ee = keys(T[mk & onb])
    L = 0.0
    for ch in chains:
        r = np.asarray(ch.raw_nodes, np.int64)
        r = np.r_[r, r[:1]] if ch.loop else r
        e = np.sort(np.c_[r[:-1], r[1:]], axis=1)
        on = np.isin(e[:, 0] * N + e[:, 1], ee)
        L += float(np.linalg.norm(X[r[1:]][on] - X[r[:-1]][on], axis=1).sum())
    return dict(exterior_triangles=int((mk & onb).sum()), exterior_edges=int(len(ee)),
                junction_edges=int(np.isin(ee, keys(T[mk & ~onb])).sum()), exterior_edge_um=L)


def taper_counts(r):
    """9.5's three readings over the tile rows (a claim's part in one tile's core): flagged claims, their in-core length,
    the claims and tile-local homes where each pair of readings differs."""
    a, b, c, L = (r["taper_nb"] > 0), (r["taper_nb_set"] > 0), (r["taper_nb_station"] > 0), r["in_core_um"]
    out = {nm: dict(claims=int(x.sum()), um=float(L[x].sum())) for nm, x in (("first_reason", a), ("in_set", b), ("station", c))}
    for nm, x, y in (("first_vs_set", a, b), ("first_vs_station", a, c), ("set_vs_station", b, c)):
        d = x != y
        out[nm] = dict(claims=int(d.sum()), um=float(L[d].sum()),
                       homes=len({(int(t), int(h)) for t, h in zip(r["tile"][d], r["home"][d]) if h >= 0}))
    return out


def edge_item_counts(r):
    """13.3's edge items per claim within 8.66 R: quantiles over the claims (tile rows) and weighted by their length."""
    k, L = r["edge_items_8p66R"].astype(float), r["in_core_um"]
    o = np.argsort(k)
    cw = np.cumsum(L[o]) / max(L.sum(), 1e-300)
    return dict(claims=int(len(k)), mean=float(k.mean()) if len(k) else 0.0, length_weighted_mean=float((k * L).sum() / max(L.sum(), 1e-300)),
                q50_90_99=[float(np.quantile(k, q)) for q in (0.5, 0.9, 0.99)] if len(k) else [],
                length_q50_90_99=[float(k[o][np.searchsorted(cw, q)]) for q in (0.5, 0.9, 0.99)] if len(k) else [],
                max=int(k.max(initial=0)), section_mean=float(k[r["section"] > 0].mean()) if (r["section"] > 0).any() else 0.0)


def claim_stretches(r, parts):
    """the claim reading on the global chains: per chain the union of the section claims' parts as maximal runs (the
    section stretches: a run of section claims, 10.2) and every non-section claim's part as its own 3D stretch (11.10)."""
    sec = r["section"][parts[:, 0].astype(np.int64)] > 0
    by = {}
    for g, a, b in parts[sec, 1:].tolist():
        by.setdefault(int(g), []).append((a, b))
    s0 = {g: _union(v) for g, v in by.items()}
    return s0, [(int(g), a, b) for g, iv in sorted(s0.items()) for a, b in iv], [(int(g), a, b) for g, a, b in parts[~sec, 1:].tolist()]


def _by_chain(st):
    m = {}
    for g, a, b in st:
        m.setdefault(int(g), []).append((a, b))
    return {g: _union(v) for g, v in m.items()}


def both_ways(s0, m0, m1=(), m2=()):
    """10.2 read both ways per chain: the length in the claim reading's section stretches and not in SR1's, and back;
    and the claims' section length lying in the map's arms (kind 1) and in its corner / window claims (kind 2)."""
    m, k1, k2 = _by_chain(m0), _by_chain(m1), _by_chain(m2)
    cs = sum(_minus(s0.get(g, []), m.get(g, [])) for g in set(s0) | set(m))
    sc = sum(_minus(m.get(g, []), s0.get(g, [])) for g in set(s0) | set(m))
    tot = lambda d: float(sum(b - a for v in d.values() for a, b in v))        # noqa: E731
    inter = lambda k: tot(s0) - sum(_minus(s0.get(g, []), k.get(g, [])) for g in s0)      # noqa: E731
    return dict(claim_reading_um=tot(s0), sr1_um=tot(m), in_claims_not_sr1_um=float(cs), in_sr1_not_claims_um=float(sc),
                claims_in_map_arms_um=float(inter(k1)), claims_in_map_corner_window_um=float(inter(k2)))


def run_chip(b13, plan, chip, dielp, outdir, out, nproc):
    """sec. 21's counts on a chip from its tiles' records: (i) the stations of every stretch by the rule (11.2), the 3D
    owners' in the claim reading and in SR1's map reading, beside the section stretches'; (ii) 10.2 both ways; (iii) the
    three taper readings; (v) the edge items per claim; P3B-R20's wall sides; 5.2's EXTERIOR-EDGE."""
    from multiprocessing import Pool
    t0 = time.time()
    reference(b13)
    import sr1_13 as S
    pres, chains, info = S.setup(plan, chip, dielp)
    _H["S"] = S
    pl = json.load(open(os.path.join(plan, "plan.json")))
    _H["faces"] = sheet_faces(pl["cache"], json.load(open(pl["cache"] + ".json"))["config"], 1e-3 * float(S._G["R"]))
    r, parts, metas = load_tiles(outdir)
    s0, c0, c1 = claim_stretches(r, parts)
    m0, m12 = S.stretches(pres, chains), map_pieces(pres, chains, (1, 2))
    print(json.dumps(dict(setup_s=round(time.time() - t0, 1), stretches=[len(m0), len(m12), len(c0), len(c1)])), flush=True)
    st, per = [], dict(length=np.array([float(c.length) for c in chains]),
                       centroid=np.array([np.asarray(c.x, float).mean(axis=0) for c in chains]),
                       z_exact=np.array([float(np.ptp(np.asarray(c.x, float)[:, 2])) == 0.0 for c in chains]))
    with Pool(int(nproc)) as pool:
        for nm, x in (("sr1_section", m0), ("sr1_map_3d", m12), ("claims_section", c0), ("claims_3d", c1)):
            sm, rw = stations_of(nm, x, pool, int(nproc))
            st.append(sm)
            n = np.maximum(1, np.ceil(4.0 * np.maximum(rw[:, 5], rw[:, 6]) * (rw[:, 2] - rw[:, 1]) / (T_R * float(S._G["R"])) - 1e-12))
            per[nm] = np.bincount(rw[:, 0].astype(np.int64), weights=n, minlength=len(chains)).astype(np.int64)
            print(json.dumps(dict(st[-1], t_s=round(time.time() - t0, 1))), flush=True)
    np.savez(out[:-5] + "-perchain.npz", **per)                 # per global chain: its stations in each set
    rec = dict(plan=plan, chip=chip, t_R=T_R, tiles=len(metas), owners_equal=sum(m.get("owners_equal", False) for m in metas),
               tile_errors=[m for m in metas if "error" in m], unmapped_um=float(sum(m.get("unmapped_um", 0.0) for m in metas)),
               tile_seconds=float(sum(m.get("seconds", 0.0) for m in metas)), tile_peak_gb=max(m.get("peak_gb", 0.0) for m in metas),
               rows=int(len(r["section"])), stations=st, both_ways=both_ways(s0, m0, map_pieces(pres, chains, (1,)), map_pieces(pres, chains, (2,))), taper=taper_counts(r),
               edge_items=edge_item_counts(r), exterior=exterior_edge(plan, chains), port_rows=int((r["port"] > 0).sum()),
               trunc_cond_rows=int((r["trunc_cond"] > 0).sum()), setup=info, seconds=round(time.time() - t0, 1))
    json.dump(rec, open(out, "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in rec.items() if k not in ("setup",)}, default=float))


def main(argv):
    mode, a = argv[0], argv[1:]
    if mode == "layout":
        return run_layout(*a[:4])
    if mode == "tile":
        return print(json.dumps(run_tile_record(*a[:6]), default=float))
    if mode == "tiles":
        return run_tiles(*a[:6])
    if mode == "chip":
        return run_chip(*a[:7])
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
