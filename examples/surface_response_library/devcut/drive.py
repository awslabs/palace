# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE DRIVE SET OF ONE MESHED CUT (design note P10b+c 7.1-7.3; S1.59-S1.63; the schema page G2, L1, F2, SCH-R26; ported
from the device-cut lane's cfg/partb_config.py traces, lib_config.py write_traces and cfg/wallbasis.py SmallBasis).
THE WALL TRACE MESH is the thick r leg's own wall (the mesher's exterior_boundary and substrate_backside triangles), graded by
the mesher at every metal crossing (S1.61, read by wall_grading). THE GROUPS are the cut's meshed conductors numbered by the
page's rule G2 FROM THE METAL (group 0 the ground where the meshed metal holds it, else the own conductor; the others by their
smallest metal vertex in the build frame), never from a label or a device number (P10BC-R32, R33). A LIFT for every group but
group 0, K wall modes (zero on every contact, M-orthonormal; a fixed start vector and a fixed sign, so that a rebuild repeats
them), CHECK and CHECK2 as exact combinations of every row (F4 as amended by SCH-R49: a lift weighed 0 or 1). The K SENTENCE with its inputs (P10BC-R7). What the
page refuses at the builder (cause CONDUCTORS): a group with no wall contact (L1, NO-CONTACT), a wall component with no sheet
contact (SCH-R26 as amended by P10BC-R34: one sharing no group with the reference component is recorded), K's inputs
unreadable, more basis rows than F4's 256 (CHECK-ROWS, SCH-R47), a stored K the wall cannot carry (K-RECORD, P10BC-R42:
K is decided once by the product, the problem's record; the builder's own K sentence is its check and gives the larger)."""
import hashlib
import json
import os
import re

import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as csgraph
import scipy.sparse.linalg as spla
import shapely

from . import msh2

WALL_NAMES = ("exterior_boundary", "substrate_backside")  # the window mesher's wall surfaces
SHEET_TOL_UM = 1e-6       # F2: a contact within this of a sheet plane is a SHEET contact (1), any other a FAR-FACE one (2)
START_SEED = 20261202     # the wall eigensolver's start vector: numpy's frozen RandomState stream (a rebuild repeats it)
K_BASE, K_RAISED = 80, 160  # S1.60: the two mode counts of the ruled sentence
OTHER_AREA_MIN_UM2 = 1e-6   # the K sentence's area test: other-plane metal of at least this in the box (a 1-nm x 1-um strip)
CHECK_ROWS_MAX = 256  # F4's precondition (SCH-R47): both check sequences have period 256; a cut of more rows is CHECK-ROWS


class Refused(Exception):
    """a cut the page refuses at the builder: NOT-BUILT, cause CONDUCTORS, with its sub-cause (NO-CONTACT, NO-SHEET-CONTACT,
    K-INPUTS, NO-REFERENCE, CHECK-ROWS, K-RECORD: a stored K the wall cannot carry, P10BC-R42)."""

    def __init__(self, sub, why):
        super().__init__("%s: %s" % (sub, why))
        self.sub, self.why, self.computed = sub, why, {}   # computed: what the drive set had before it (P10BC-R54)


def metal_attributes(manifest, ground, ground_alias=None):
    """{surface attribute: cut conductor} of a thick mesh's metal (its manifest's names, the window builder's): 'ground_*' the
    cut's ground GROUND (or the window builder's GROUND-ALIAS conductor 'c<n>_...' where the box holds no ground), 'c<n>_*'
    the cut's conductor n (the id the cut's device.npz gives that metal)."""
    alias = int(re.match(r"^c(\d+)_", ground_alias).group(1)) if ground_alias else int(ground)
    out = {}
    for name, v in sorted(manifest.items()):
        m = re.match(r"^c(\d+)_", name)
        if v["dimension"] == 2 and name.startswith("ground_"):
            out[int(v["attribute"])] = alias
        elif v["dimension"] == 2 and m:
            out[int(v["attribute"])] = int(m.group(1))
    return out


def wall(mesh_path, manifest, metal):
    """the wall trace mesh of a thick mesh: X (nv, 3) and T (nt, 3) in the mesh's own order, the wall attributes, per wall
    vertex the cut conductor of its contact (-1 free), and the surface attributes present. A vertex on two conductors is an
    inconsistent mesh (ValueError: conductors that touch are one conductor)."""
    m = msh2.read(mesh_path)
    present = set(m.trit.tolist())
    walls = sorted(int(manifest[n]["attribute"]) for n in WALL_NAMES if n in manifest and manifest[n]["attribute"] in present)
    sw = np.isin(m.trit, walls)
    wv = np.unique(m.tri[sw])
    loc = np.full(len(m.xyz), -1)
    loc[wv] = np.arange(len(wv))
    cond = np.full(len(wv), -1)
    for a, c in sorted(metal.items()):
        v = loc[np.unique(m.tri[m.trit == a])]
        v = v[v >= 0]
        if np.any((cond[v] >= 0) & (cond[v] != c)):
            raise ValueError("a wall vertex on two conductors (%d and %d)" % (c, int(cond[v][cond[v] >= 0][0])))
        cond[v] = c
    return m.xyz[wv], loc[m.tri[sw]].astype(np.int32), walls, cond, present


def canonical_groups(dev, meshed, ground, own):
    """G2 on the cut's MESHED conductors (ids of the cut's device.npz): group 0 = the ground where the meshed metal holds it,
    else the own conductor (of two: the first in the order below); then the others in increasing order of their smallest
    metal vertex (x, then y, then z) in the build frame over the cut's device metal. Returns {cut conductor: group}: the
    order is read from the metal's coordinates, never from the ids' values (a renumbering changes no group)."""
    X, T, C = dev["X"], dev["metal_tri"], dev["metal_comp"]
    first = {}
    for c in sorted(set(meshed)):
        V = X[np.unique(T[C == c])]
        if not len(V):
            raise Refused("NO-REFERENCE", "the meshed conductor %d has no metal in the cut's device" % c)
        first[c] = tuple(V[np.lexsort((V[:, 2], V[:, 1], V[:, 0]))[0]])
    order = sorted(first, key=lambda c: first[c])
    refs = [ground] if ground in first else [c for c in order if c in set(own)]
    if not refs:
        raise Refused("NO-REFERENCE", "the meshed metal holds neither the ground nor an own conductor")
    return {c: k for k, c in enumerate(refs[:1] + [c for c in order if c != refs[0]])}


def sheet_flags(X, group, z_sheets):
    """F2's sheet array: 0 free; 1 SHEET, a contact within SHEET_TOL_UM of a sheet plane (z0; zf); 2 FAR-FACE, any other."""
    near = np.min(np.abs(X[:, 2][:, None] - np.asarray(z_sheets, float)[None, :]), axis=1) <= SHEET_TOL_UM
    return np.where(group >= 0, np.where(near, 1, 2), 0).astype(np.uint8)


def wall_refusal(X, T, group, sheet, G):
    """the page's refusals of a wall (L1; SCH-R26 as amended by P10BC-R34), raised as Refused (NOT-BUILT, cause CONDUCTORS):
    NO-CONTACT a group 0..G-1 with no contact vertex (an island); NO-SHEET-CONTACT a wall component with no sheet contact, or
    none with a sheet contact of group 0. ANCHORED (SCH-R29, order-free, one step): a component holding a SHEET contact of a
    group that has a SHEET contact on a component holding a group-0 SHEET contact; SHEET contacts only on both sides. A
    component not anchored is RECORDED, not refused (P10BC-R34: an electrostatic run serves it). Components numbered by
    their lowest vertex. Returns [{component, groups, sheet_groups, anchored}] for the records."""
    missing = sorted(set(range(G)) - set(group[group >= 0].tolist()))
    if missing:
        raise Refused("NO-CONTACT", "group(s) %s touch no wall (an island, page L1)" % missing)
    e = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    A = sp.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(X), len(X)))
    n, comp = csgraph.connected_components(A, directed=False)
    sg = [set(group[(comp == k) & (sheet == 1)].tolist()) for k in range(n)]
    bare = [k for k in range(n) if not sg[k]]
    if bare:
        raise Refused("NO-SHEET-CONTACT", "wall component(s) %s of %d have no sheet contact" % (bare, n))
    s0 = set().union(*(s for s in sg if 0 in s))
    if not s0:
        raise Refused("NO-SHEET-CONTACT", "group 0 has no sheet contact")
    groups = [sorted(set(group[(comp == k) & (group >= 0)].tolist())) for k in range(n)]
    return [{"component": k, "groups": g, "sheet_groups": sorted(sg[k]), "anchored": bool(sg[k] & s0)}
            for k, g in enumerate(groups)]


def surface_fem(X, T):
    """P1 stiffness S and mass M on a triangulated surface (cfg/wallbasis.surface_fem, unchanged)."""
    a, b, c = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
    A = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    E = [c - b, a - c, b - a]  # the edge opposite each vertex
    rows, cols, ks, ms = [], [], [], []
    for i in range(3):
        for j in range(3):
            rows.append(T[:, i]), cols.append(T[:, j])
            ks.append(np.einsum("ij,ij->i", E[i], E[j]) / (4 * A))
            ms.append(A / 12 * (2 if i == j else 1))
    r, cl = np.concatenate(rows), np.concatenate(cols)
    S = sp.csr_matrix((np.concatenate(ks), (r, cl)), shape=(len(X), len(X)))
    M = sp.csr_matrix((np.concatenate(ms), (r, cl)), shape=(len(X), len(X)))
    return S, M


def as_trace_values(v):
    """the values a trace file carries ('%.15g', the lanes' write_csv; one canonical zero): the stored basis IS what Palace
    applies, and the trace tool re-prints it to the same bytes."""
    return np.array([float("%.15g" % x) + 0.0 for x in v.tolist()])


def wall_basis(X, T, group, G, K):
    """S1.59, S1.62: the basis rows V (G-1+K, nv) in the page's order (F2): row k-1 = the LIFT of group k (the discrete
    harmonic extension over the free wall of 1 on its contacts, 0 on the others), then K wall modes (the smoothest
    Laplace-Beltrami modes with every contact held at 0, M-orthonormal), and the K eigenvalues. The eigensolver starts from
    a fixed vector and each mode's largest entry is made positive, so a rebuild repeats the basis (the lanes' start was
    ARPACK's process state: their signs were not reproducible)."""
    S, M = surface_fem(X, T)
    free, con = np.flatnonzero(group < 0), np.flatnonzero(group >= 0)
    Sff, Mff = S[free][:, free].tocsc(), M[free][:, free].tocsc()
    v0 = np.random.RandomState(START_SEED).uniform(-1.0, 1.0, len(free))
    lam, psi = spla.eigsh(Sff, k=K, M=Mff, sigma=0.0, which="LM", v0=v0)
    o = np.argsort(lam, kind="stable")
    lam, psi = lam[o], psi[:, o]
    psi = psi * np.sign(psi[np.argmax(np.abs(psi), axis=0), np.arange(K)])
    lu, Sfc, V = spla.splu(Sff), S[free][:, con], np.zeros((G - 1 + K, len(X)))
    for k in range(1, G):
        e = (group[con] == k).astype(float)
        V[k - 1, con], V[k - 1, free] = e, -lu.solve(Sfc @ e)
    V[G - 1:, free] = psi.T
    return np.array([as_trace_values(v) for v in V]), lam


def check_rows(G, K):
    """C (2, G-1+K) over the basis rows j = 0..G-2+K in V's order, each an integer over 1024, exact in binary64 (SCH-R49 =
    P10BC-R71, PROVISIONAL until real solves pass; F4 amended: Palace holds a source's TerminalAttributes at exactly 1 V, so
    a lift is weighed 0 or 1): a MODE row j >= G-1 keeps F4's formulas at its row index, CHECK c0[j] = (-1)^j (256 + 3
    ((77 j + 3) mod 256)) / 1024, CHECK2 c1[j] = (-1)^floor(j/2) (256 + 3 ((141 j + 101) mod 256)) / 1024; a LIFT row j <=
    G-2 weighs (c0, c1) = (1, 1), (1, 0), (0, 1) for j mod 3 = 0, 1, 2 (above three lifts two lifts three apart share
    their pair: a named limit, built). Exact combinations, never rows of Q."""
    j = np.arange(G - 1 + K, dtype=np.int64)
    c0 = (1 - 2 * (j % 2)) * (256 + 3 * ((77 * j + 3) % 256))
    c1 = (1 - 2 * ((j // 2) % 2)) * (256 + 3 * ((141 * j + 101) % 256))
    lift = j < G - 1
    c0[lift], c1[lift] = np.where(j[lift] % 3 != 2, 1024, 0), np.where(j[lift] % 3 != 1, 1024, 0)
    return np.vstack([c0, c1]).astype(np.float64) / 1024.0


def eigen_gap(lam, k):
    """MINOR-11 (P10BC-R7): the relative gap lam[k] / lam[k-1] - 1 of the wall operator between modes k-1 and k (0-based),
    None where the basis holds no mode k."""
    return float(lam[k] / lam[k - 1] - 1.0) if len(lam) > k else None


def truncation_allowed(lam, k, tol):
    """a basis may be read truncated to its first k modes only where the eigen-gap at k is at least TOL (the per-entry K
    criterion of the note's 7.3 is not measured: no product path truncates; TOL is the caller's, with no default)."""
    g = eigen_gap(lam, k)
    return g is not None and g >= tol


def wall_grading(X, T, group, R):
    """S1.61 read on the wall trace mesh: far = the longest wall edge, crossing = the longest edge of a triangle holding a
    contact vertex; graded = far <= 4 R and crossing <= far / 4 (recorded with the entry's inputs)."""
    L = np.linalg.norm(X[T[:, [1, 2, 0]]] - X[T], axis=2).max(axis=1)
    touch = np.any(group[T] >= 0, axis=1)
    far, cross = float(L.max()), float(L[touch].max()) if touch.any() else 0.0
    return {"far_um": far, "crossing_um": cross, "far_over_R": far / R, "graded": bool(far <= 4 * R and cross <= far / 4)}


def k_sentence(dev, kinds, box, z0, zf, jgap):
    """P10BC-R7 (S1.60 as amended): K = 160 where the cut is of the junction-gap class (P10c: two conductors of one plane
    less than 0.25 R apart, P10BC-R4; no port is read, R41) OR metal of the other plane belonging to a
    conductor NOT IN THE ENTRY'S OWN (the ground included; bump-joined grounds are one conductor) lies in the model's box
    (an area test over the cut's device metal, whether or not it has an edge there); else 80. Never a default: inputs that
    cannot be read (the class not read, a plane of the problem not the device's, no own conductor, no box) refuse
    (K-INPUTS). Returns (K, K_cause, the inputs)."""
    planes = [float(p["z"]) for p in json.loads(str(dev["planes_json"]))]
    own = sorted(int(c) for c, v in kinds.items() if v["kind"] == "OWN")
    on = lambda z: any(abs(z - p) <= SHEET_TOL_UM for p in planes)  # noqa: E731
    why = ("the junction-gap class was not read" if jgap is None else "no box" if not box else "no own conductor" if not own
           else "the own plane z0 = %r is not a device plane %s" % (z0, planes) if not on(float(z0))
           else "the facing plane zf = %r is not a device plane %s" % (zf, planes) if zf is not None and not on(float(zf))
           else "the device has planes %s, the problem names one" % planes if zf is None and len(planes) > 1 else None)
    if why:
        raise Refused("K-INPUTS", why)
    X, T, C = dev["X"], dev["metal_tri"], dev["metal_comp"]
    zt = X[T][:, :, 2]
    other = (np.ptp(zt, axis=1) < 1e-9) & (np.abs(zt[:, 0] - float(z0)) > SHEET_TOL_UM)
    tri = shapely.polygons(X[T[other]][:, :, :2])
    area = shapely.area(shapely.intersection(tri, shapely.box(*[float(v) for v in box])))
    by = {}
    for c, a in zip(C[other].tolist(), area.tolist()):
        k = kinds[str(c)]["kind"]  # the cut kinds OWN from the metal under the own pieces (one or two, P10BC-R33)
        by[k] = by.get(k, 0.0) + a
    inputs = {"junction_gap": jgap, "other_plane_area_um2": by, "own": own, "planes_z": planes, "box": list(box)}
    return k_of_inputs(inputs) + (inputs,)


def k_of_inputs(inputs):
    """THE K SENTENCE ON ITS RECORDED INPUTS (k_sentence's; the entry writer re-reads a drive set's K by it, P10BC-R54):
    (K, K_cause) from the junction-gap class and the other-plane area of the ground and the OTHER conductors in the box."""
    by = inputs["other_plane_area_um2"]
    raised = {"JUNCTION-GAP": bool(inputs["junction_gap"]["class"]),
              "OTHER-PLANE-METAL": by.get("GROUND", 0.0) + by.get("OTHER", 0.0) >= OTHER_AREA_MIN_UM2}
    cause = "BOTH" if all(raised.values()) else next((k for k, v in raised.items() if v), "NONE")
    return (K_RAISED if cause != "NONE" else K_BASE), cause


def k_stored(K, cause, P):
    """THE STORED K (the page's B, K row; P10BC-R42, R53): with the problem's record (a version-2 problem's K, K_cause:
    the product's) the larger of it and the builder's (K, CAUSE), the cause of the side that gave it (the product's on a
    tie), and K_check {product, builder, word AGREE or DISAGREE}; no record (a TEST problem): the builder's, no check."""
    if P.get("K") is None:
        return K, cause, None
    prod = (int(P["K"]), P["K_cause"])
    want = prod if prod[0] >= K else (K, cause)
    return want[0], want[1], {"product": {"K": prod[0], "K_cause": prod[1]}, "builder": {"K": K, "K_cause": cause},
                              "word": "AGREE" if prod == (K, cause) else "DISAGREE"}


def outward(X, T, lo, hi, R):
    """N2's triangle test: c + 1e-3 R n outside the box [lo, hi] and c - 1e-3 R n inside, n = (X1 - X0) x (X2 - X0)."""
    a, b, c = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
    n = np.cross(b - a, c - a)
    n = n / np.linalg.norm(n, axis=1)[:, None]
    m, d = (a + b + c) / 3.0, 1e-3 * R * n
    inside = lambda p: np.all((p >= lo) & (p <= hi), axis=1)  # noqa: E731
    return ~inside(m + d) & inside(m - d)


def wind(X, T, R):
    """N2 (the writer's rule, before any trace is made): every wall vertex on the box's boundary within 1e-6 um, every
    triangle wound out of the domain (turned by swapping its last two vertices where it is not); a triangle failing both
    ways, or a vertex off the box, stops (ValueError). Returns (T, the box (lo, hi), the count turned)."""
    lo, hi = X.min(axis=0), X.max(axis=0)
    if not np.all(np.any((np.abs(X - lo) <= SHEET_TOL_UM) | (np.abs(X - hi) <= SHEET_TOL_UM), axis=1)):
        raise ValueError("a wall vertex lies off the domain's box")
    T = np.array(T, np.int32)
    bad = ~outward(X, T, lo, hi, R)
    T[bad] = T[bad][:, [0, 2, 1]]
    if not outward(X, T, lo, hi, R).all():
        raise ValueError("a wall triangle is wound out of the box neither way")
    return T, (lo, hi), int(bad.sum())


def cut_wall(mdir, tag, P):
    """the K sentence, the canonical groups and the wound wall of a built cut MDIR (devcut.cut + devcut.build) on its thick
    mesh TAG; P the model problem (z0, zf, R). Refused (a NOT-BUILT of cause CONDUCTORS) as the page says."""
    w = os.path.join(mdir, "mesh", "w0000")
    with open(os.path.join(mdir, "build.json")) as f:
        b = json.load(f)
    with open(os.path.join(mdir, "kinds.json")) as f:
        kinds = json.load(f)["conductors"]
    with open(os.path.join(w, "facts.json")) as f:
        facts = json.load(f)
    with open(os.path.join(w, "thick-%s.json" % tag)) as f:
        manifest = json.load(f)["attributes"]
    dev = dict(np.load(os.path.join(mdir, "device.npz")))
    K, cause, kin = k_sentence(dev, kinds, facts.get("box"), P["z0"], P.get("zf"), b.get("junction_gap"))
    try:
        ground = int(dev["ground_comp"])
        metal = metal_attributes(manifest, ground, facts.get("ground_alias"))
        X, T, walls, cond, present = wall(os.path.join(w, "thick-%s.msh2" % tag), manifest, metal)
        metal = {a: c for a, c in metal.items() if a in present}
        gmap = canonical_groups(dev, metal.values(), ground, kin["own"])
    except Refused as r:                              # P10BC-R54: the refusal keeps the K computed before it
        r.computed = {"K": K, "K_cause": cause, "k_inputs": kin}
        raise
    group = np.array([gmap[c] if c >= 0 else -1 for c in cond.tolist()], np.int32)
    X = X + 0.0  # C3: one canonical zero; X otherwise stored as computed
    T, box, turned = wind(X, T, float(P["R"]))
    return dict(K=K, K_cause=cause, k_inputs=kin, gmap=gmap, metal=metal, walls=walls, X=X, T=T, group=group, box=box,
                turned=turned, kinds=kinds, ground=ground, sheets_z=sorted(float(p["z"]) for p in facts["planes"]))


def groups_record(c, gmap, metal, X, group, sheet, z0):
    """the page's groups[k] (kind GROUND for the device's ground, else OWN where it holds slot-0 pieces, else OTHER; served;
    sheets = the planes (0 own, 1 facing) on which it has a SHEET contact: SCH-R28) + the record's: the cut conductor, its
    device conductor and its metal attributes."""
    own = set(c["k_inputs"]["own"])
    out = []
    for cid, k in sorted(gmap.items(), key=lambda kv: kv[1]):
        z = X[(group == k) & (sheet == 1), 2]
        out.append({"group": k, "kind": "GROUND" if cid == c["ground"] else "OWN" if cid in own else "OTHER",
                    "served": cid in own, "sheets": sorted({int(abs(v - z0) > SHEET_TOL_UM) for v in z.tolist()}),
                    "conductor": cid, "device_conductor": c["kinds"][str(cid)]["device_conductor"],
                    "attributes": sorted(a for a, m in metal.items() if m == cid)})
    return out


def save_npz(path, **arrays):
    """numpy.savez (every member STORED, page F1) to PATH through PATH.partial and a rename (C5)."""
    with open(path + ".partial", "wb") as f:
        np.savez(f, **arrays)
    os.replace(path + ".partial", path)


def wall_sha256(X, T, group, sheet):
    """P10BC-R52 (b): THE WALL'S IDENTITY, recorded in drive.json when the drive set is made and asserted by the entry
    writer on the basis it stores: sha256 of the bytes of X ('<f8'), T ('<i4'), group ('<i4'), sheet ('|u1'), C order."""
    h = hashlib.sha256()
    for a, dt in ((X, "<f8"), (T, "<i4"), (group, "<i4"), (sheet, "|u1")):
        h.update(np.ascontiguousarray(a, dtype=np.dtype(dt)).tobytes())
    return h.hexdigest()


def make(mdir, tag, P, out=None):
    """THE DRIVE SET of the built cut MDIR on its thick mesh TAG (the r level's: every leg of the model reuses it): writes
    OUT (MDIR/drive)/basis.npz in the entry.npz form without a response (X, T, group, sheet, V, C: the trace tool's input)
    and drive.json (K and its inputs, the groups, the walls, the eigenvalues, the grading); returns the record. A cut the
    page refuses raises Refused (NOT-BUILT, cause CONDUCTORS) and writes nothing."""
    out = out or os.path.join(mdir, "drive")
    c = cut_wall(mdir, tag, P)
    G, X, T, group = len(c["gmap"]), c["X"], c["T"], c["group"]
    K, cause, check = k_stored(c["K"], c["K_cause"], P)   # the record's K when larger: the basis holds the stored K
    zs = c["sheets_z"]  # P10BC-R34: every sheet plane of the cut, of both chips, from the cut's facts
    sheet = sheet_flags(X, group, zs)
    try:
        comps = wall_refusal(X, T, group, sheet, G)
    except Refused as r:                              # P10BC-R54: the refusal keeps the K and the box computed before it
        r.computed = {"K": c["K"], "K_cause": c["K_cause"], "k_inputs": c["k_inputs"],
                      "box": {"lo": c["box"][0].tolist(), "hi": c["box"][1].tolist()}}
        raise
    if G - 1 + K > CHECK_ROWS_MAX:                   # F4's precondition (SCH-R47): NOT-BUILT, chain 'drive:CHECK-ROWS'
        r = Refused("CHECK-ROWS", "%d basis rows (G %d - 1 + K %d) above F4's %d" % (G - 1 + K, G, K, CHECK_ROWS_MAX))
        r.computed = {"K": c["K"], "K_cause": c["K_cause"], "k_inputs": c["k_inputs"],
                      "box": {"lo": c["box"][0].tolist(), "hi": c["box"][1].tolist()}}
        raise r
    nfree = int((group < 0).sum())
    if nfree <= K:                                   # P10BC-R42: a K the wall cannot carry is refused by name, never cut down
        r = Refused("K-RECORD", "K %d (%s, the %s's) needs more than the wall's %d free vertices" % (
            K, cause, "record" if check and (K, cause) == (check["product"]["K"], check["product"]["K_cause"]) else "builder",
            nfree))
        r.computed = {"K": c["K"], "K_cause": c["K_cause"], "k_inputs": c["k_inputs"],
                      "box": {"lo": c["box"][0].tolist(), "hi": c["box"][1].tolist()}}
        raise r
    V, lam = wall_basis(X, T, group, G, K)
    rows = ["lift-%03d" % k for k in range(1, G)] + ["mode-%03d" % j for j in range(K)]
    rec = {"tag": tag, "mesh_sha256": msh2.sha256_file(os.path.join(mdir, "mesh", "w0000", "thick-%s.msh2" % tag)),
           "K": K, "K_cause": cause, "K_check": check, "k_inputs": c["k_inputs"], "eigen_gap_at_80": eigen_gap(lam, K_BASE),
           "groups": groups_record(c, c["gmap"], c["metal"], X, group, sheet, float(P["z0"])), "walls": c["walls"], "rows": rows,
           "wall_vertices": int(len(X)), "wall_triangles": int(len(T)), "wall_sha256": wall_sha256(X, T, group, sheet),
           "triangles_turned": c["turned"],
           "wall_components": comps, "grading": wall_grading(X, T, group, float(P["R"])), "start_seed": START_SEED,
           "box": {"lo": c["box"][0].tolist(), "hi": c["box"][1].tolist()}, "z_sheets": zs, "lam": lam.tolist()}
    os.makedirs(out, exist_ok=True)
    save_npz(os.path.join(out, "basis.npz"), X=X, T=T, group=group, sheet=sheet, V=V, C=check_rows(G, K))
    with open(os.path.join(out, "drive.json"), "w") as f:
        json.dump(rec, f, indent=1, sort_keys=True)
    return rec
