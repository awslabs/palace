# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN of a two-plane cut (design note P10b+c 4.1; ported from the builders' tools/v3/join_planes.py, fix 1: one
plan mesh per plane): join the two per-plane thick meshes of a two-plane model.

Each per-plane mesh (split_planes.py, then the mesher) covers the whole window and holds only ITS plane's edges (and the
bumps); the gap midpoint z_m is a z level of every stack of the graded sweep, so no tetrahedron crosses it. The joined
mesh keeps the LOWER plane's mesh below z_m and the UPPER plane's above it, except the tetrahedra that touch z_m (the
CAVITY: vacuum only, checked); the cavity is re-meshed by Gmsh's 3D mesher on its own closed boundary (Delaunay; where
Delaunay refuses the boundary recovery, the advancing front, once: P10BC-R51): the faces it
shares with the kept tetrahedra (unchanged) and, on each box wall and each bump wall facet it meets, a new planar
triangulation of the wall strip between the kept wall triangles below and above (no new node on the strip's edges);
under the wall bound (P10BC-R92, R93) each strip's polyline on z_m carries the nodes of one side (the one with more
there; a tie: the lower), that side's half kept, the other half re-triangulated between its row and the polyline, so
that no strip edge is longer along z than the plane meshes' own wall intervals.
No device surface is moved: the cavity lies in the gap between the chips; a bump wall in it keeps its plane.
Checks (a failure raises JoinError: the window fails with class JOIN): no tetrahedron crosses z_m; the cavity is vacuum;
its boundary is closed (every edge in two triangles); the 3D mesh keeps that boundary exactly; every tetrahedron has
positive volume; the volume is conserved. Attributes are remapped by physical NAME to the whole window's table
(mesher-v4's attribute_table: ground 4 / 5, the terminals in the window's order 7 / 8, 10 / 11, ...).
Run by devcut.mesh in its own process, with the ONE pinned Gmsh's Python module and libraries (devcut/mesher.jl prints
them): python -B -m devcut.join GMSH_LIB DIR TAG [WALL_BOUND_UM] [--cavity-front] (DIR/thick-TAG-plane-L1/L2.msh2 ->
DIR/thick-TAG.msh2 + .json and the record DIR/join-TAG.json; --cavity-front: the second way of P10BC-R181, see
devcut.mesh.join)."""
import json
import os
import resource
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

from . import msh2

Z_TOL = 1.0e-9          # a node is on z_m (or on a wall plane) within this (um); the levels are exact
VOLUME_REL_BAR = 1.0e-9   # the cavity's tetrahedra sum to the removed cavity's volume within this, relative (an overlap adds)
SIDES = ("lower", "upper")   # P10BC-R93: the side whose z_m nodes a strip's polyline carries (the record's words)
VACUUM = 2
# P10BC-R51: the cavity by Gmsh's Delaunay (Algorithm3D 1); where Delaunay refuses its boundary recovery (Gmsh's words
# below), by the advancing front (Algorithm3D 4: it meshes from the boundary inward), once; the join's checks after either
DELAUNAY, FRONT, DELAUNAY_REFUSAL = 1, 4, "Could not recover boundary mesh"
FRONT_FLAG = "--cavity-front"   # P10BC-R181: the token of the join's second way (the cavity by the front from the start)
# the token of the join's seed way, SEED_FLAG=N: the cavity by the first way with Gmsh's Mesh.RandomSeed N
SEED_FLAG = "--cavity-seed"
# P10BC-R185 (2): THE CAVITY MARK, a file in the model's folder that exists only while the cavity's volume mesh is generated:
# devcut.mesh.join takes the front only when both SIGSEGV deaths of the first way left it (the cavity's mesher crashed)
CAVITY_MARK = "join-%s.cavity-mark"
FIXED = {"substrate": (3, 1), "vacuum": (3, 2), "exterior_boundary": (2, 3), "ground_air": (2, 4),
         "ground_substrate": (2, 5), "substrate_air": (2, 6), "substrate_backside": (2, 9), "exterior_ends": (2, 11460)}


class JoinError(RuntimeError):
    pass


class CavityInvalid(JoinError):
    """(lane builders-fix, BF-R1) the first way's (Delaunay's) cavity mesh fails the join's own checks (cavity_check:
    none made, the boundary not kept, overlapping tetrahedra: Gmsh's Netgen pass can leave them): devcut.mesh.join makes
    the model's every join by the front (P10BC-R185 (1), ONE WAY A MODEL: no stored ladder mixes two cavity meshers)."""


class DelaunayRefused(JoinError):
    """(BF-R5, the review of package 1's MINOR-3) the first way's Delaunay refused the cavity's boundary recovery
    (P10BC-R51's DELAUNAY_REFUSAL): as CavityInvalid, devcut.mesh.join makes the model's every join by the front (ONE WAY
    A MODEL), where P10BC-R51 had joined that level alone by the front."""


def window_table(pset):
    """{physical name: (dim, attribute)} of the whole window (mesher-v4's attribute_table and physical_names)."""
    labels = sorted({q["Conductor"] for pl in pset["Planes"] for q in pl["Polygons"]} - {"ground"})
    terms = pset.get("Terminals", labels)
    t = dict(FIXED)
    for i, lab in enumerate(terms):
        a, s = (7, 8) if i == 0 else (10 + 2 * (i - 1), 11 + 2 * (i - 1))
        t[lab + "_air"], t[lab + "_substrate"] = (2, a), (2, s)
    for c in pset.get("Cavities", []):
        t["pocket_floor_" + c["Plane"]], t["pocket_wall_" + c["Plane"]] = (2, 11458), (2, 11459)
    zs = sorted(q["SurfaceZ"] for q in pset["Planes"])
    for d in pset.get("DieFootprint", []):  # P10b-3 fix (i): the mesher's DIE_WALL_ATTRIBUTES, by the plane's rank in z
        q = next(q for q in pset["Planes"] if q["Name"] == d["Plane"])
        t["die_wall_" + d["Plane"]] = (2, (11461, 11462)[zs.index(q["SurfaceZ"])])
    return t


def remap(m, table, alias=None):
    """the half's element tags mapped to the window's attributes by physical name; unnamed tags (port faces) kept. With
    a PlaneGroundAlias X (a per-plane set without the window's ground: X stood for ground there) ground_* maps to X_*."""
    def f(dim, tags):
        out = tags.copy()
        for t in np.unique(tags):
            n = m.names.get((dim, int(t)))
            if alias and n in ("ground_air", "ground_substrate"):
                n = alias + n[len("ground"):]
            if n is not None and n in table:
                out[tags == t] = table[n][1]
            elif n is not None and not n.startswith("port_"):  # port faces keep their attribute (the polygon set's)
                raise JoinError("physical name %s of a half is not in the window's table" % n)
        return out
    return f(2, m.trit), f(3, m.tett)


def write_msh2(path, xyz, tri, trit, tet, tett, names):
    """MSH 2.2 binary; two tags per element (physical = elementary = the attribute); nodes 1-based."""
    with open(path, "wb") as f:
        f.write(b"$MeshFormat\n2.2 1 8\n")
        f.write(np.array([1], "<i4").tobytes() + b"\n$EndMeshFormat\n")
        f.write(b"$PhysicalNames\n%d\n" % len(names))
        for (dim, tag), n in sorted(names.items()):
            f.write(b'%d %d "%s"\n' % (dim, tag, n.encode()))
        f.write(b"$EndPhysicalNames\n$Nodes\n%d\n" % len(xyz))
        rec = np.zeros(len(xyz), dtype=np.dtype([("id", "<i4"), ("x", "<f8", (3,))]))
        rec["id"], rec["x"] = np.arange(1, len(xyz) + 1), xyz
        f.write(rec.tobytes() + b"\n$EndNodes\n$Elements\n%d\n" % (len(tri) + len(tet)))
        eid = 1
        for etype, conn, tags in ((2, tri, trit), (4, tet, tett)):
            if len(conn) == 0:
                continue
            f.write(np.array([etype, len(conn), 2], "<i4").tobytes())
            blk = np.empty((len(conn), 3 + conn.shape[1]), "<i4")
            blk[:, 0] = np.arange(eid, eid + len(conn)); blk[:, 1] = tags; blk[:, 2] = tags; blk[:, 3:] = conn + 1
            f.write(blk.tobytes())
            eid += len(conn)
        f.write(b"\n$EndElements\n")


def tet_volume(X, T):
    a = X[T[:, 0]]
    return np.einsum("ij,ij->i", np.cross(X[T[:, 1]] - a, X[T[:, 2]] - a), X[T[:, 3]] - a) / 6.0


W_REG = np.linalg.inv(np.array([[1.0, 0.5, 0.5], [0.0, np.sqrt(3) / 2, np.sqrt(3) / 6], [0.0, 0.0, np.sqrt(2.0 / 3.0)]]))


def sicn(X, T, chunk=500000):
    """G1's measure (gates.quality): 3 / (|A| |A^-1|) of the Jacobian against the regular tetrahedron, signed by the
    orientation (positive = the volume's sign)."""
    out = np.empty(len(T))
    for k in range(0, len(T), chunk):
        V = X[T[k:k + chunk]]
        E = np.transpose(V[:, 1:] - V[:, :1], (0, 2, 1))
        det = np.linalg.det(E)
        A = E @ W_REG
        ok = np.abs(det) > 0
        Ai = np.zeros_like(A)
        Ai[ok] = np.linalg.inv(A[ok])
        kap = np.linalg.norm(A, axis=(1, 2)) * np.linalg.norm(Ai, axis=(1, 2))
        out[k:k + chunk] = np.where(ok, 3.0 / np.maximum(kap, 1e-300), 0.0) * np.sign(det)
    return out


def faces_of(T):
    """the 4 faces of each tetrahedron, sorted node triples (n x 4 x 3) and the opposite node (n x 4)."""
    F = np.stack([T[:, [1, 2, 3]], T[:, [0, 2, 3]], T[:, [0, 1, 3]], T[:, [0, 1, 2]]], axis=1)
    return np.sort(F, axis=2), T


def key3(F):
    """one int64 per sorted node triple (node ids < 2^21 each)."""
    F = F.astype(np.int64)
    return (F[..., 0] << 42) | (F[..., 1] << 21) | F[..., 2]


def half(m, zm, below, tags):
    """one per-plane mesh on its side of z_m: the kept tetrahedra and boundary triangles (none touches z_m), the cavity
    part (the tetrahedra that touch z_m; vacuum) with its lid faces (shared with kept tetrahedra, oriented out of the
    cavity) and its boundary triangles (box and bump walls)."""
    X, trit, tett = m.xyz, tags[0], tags[1]
    if len(X) >= 2 ** 21:
        raise JoinError("too many nodes for the face keys")
    zt = X[m.tet, 2]
    if ((zt.min(1) < zm - Z_TOL) & (zt.max(1) > zm + Z_TOL)).any():
        raise JoinError("tetrahedra cross z_m = %.9g" % zm)
    sel = zt.mean(1) < zm if below else zt.mean(1) > zm
    tet, tt = m.tet[sel], tett[sel]
    on = np.abs(X[:, 2] - zm) < Z_TOL
    touch = on[tet].any(1)
    if (tt[touch] != VACUUM).any():
        raise JoinError("the cavity at z_m holds non-vacuum tetrahedra")
    zs = X[m.tri, 2].mean(1)
    tsel = zs < zm if below else zs > zm
    tri, trt = m.tri[tsel], trit[tsel]
    Fr, _ = faces_of(tet[touch]); Fk, _ = faces_of(tet[~touch])
    kr, kk = key3(Fr), key3(Fk)
    tk = key3(np.sort(tri, axis=1))
    ttouch = np.isin(tk, kr)  # boundary triangles of the cavity's tetrahedra
    order = np.argsort(kr.ravel())
    pos = order[np.searchsorted(kr.ravel()[order], tk[ttouch])]
    wopp = tet[touch][pos // 4, pos % 4]  # the node opposite each of them in its cavity tetrahedron
    lid = np.isin(kr, kk)
    rows, cols = np.nonzero(lid)
    T4 = tet[touch][rows]
    opp = T4[np.arange(len(rows)), cols]
    L = np.stack([T4[np.arange(len(rows)), (cols + 1) % 4], T4[np.arange(len(rows)), (cols + 2) % 4],
                  T4[np.arange(len(rows)), (cols + 3) % 4]], axis=1)
    n = np.cross(X[L[:, 1]] - X[L[:, 0]], X[L[:, 2]] - X[L[:, 0]])
    inward = np.einsum("ij,ij->i", n, X[opp] - X[L[:, 0]]) > 0
    L[inward] = L[inward][:, [0, 2, 1]]  # normals out of the cavity
    return {"X": X, "tet": tet[~touch], "tett": tt[~touch], "tri": tri[~ttouch], "trit": trt[~ttouch],
            "cav_tet": tet[touch], "lid": L, "wall": tri[ttouch], "wallt": trt[ttouch], "wopp": wopp}


def wall_groups(X, tri, pset):
    """the planar facet each cavity wall triangle lies on: ("box", k) for the box walls x0 x1 y0 y1, ("bump", b, e) for
    edge e of bump b's footprint; with the facet's outward normal of the domain (out of the vacuum)."""
    bx, by = pset["Box"]["X"], pset["Box"]["Y"]
    P = X[tri]
    out = {}
    for k, (ax, val, nrm) in enumerate(((0, bx[0], (-1, 0, 0)), (0, bx[1], (1, 0, 0)),
                                        (1, by[0], (0, -1, 0)), (1, by[1], (0, 1, 0)))):
        sel = np.all(np.abs(P[:, :, ax] - val) < Z_TOL, axis=1)
        for i in np.where(sel)[0]:
            out[int(i)] = (("box", k), np.array(nrm, float))
    for b, bump in enumerate(pset.get("Bumps", [])):
        F = np.array(bump["Footprint"], float)
        area = 0.5 * np.sum(F[:, 0] * np.roll(F[:, 1], -1) - np.roll(F[:, 0], -1) * F[:, 1])
        for e in range(len(F)):
            p0, p1 = F[e], F[(e + 1) % len(F)]
            d = (p1 - p0) / np.linalg.norm(p1 - p0)
            inward = np.array([-d[1], d[0]]) * np.sign(area)  # into the bump = out of the vacuum
            dist = np.abs((P[:, :, 0] - p0[0]) * d[1] - (P[:, :, 1] - p0[1]) * d[0])
            sel = np.all(dist < 1e-7, axis=1)
            for i in np.where(sel)[0]:
                if int(i) not in out:
                    out[int(i)] = (("bump", b, e), np.array([inward[0], inward[1], 0.0]))
    return out  # the others (device surfaces a cavity tetrahedron reaches, e.g. a metal face) stay as they are


def strip(X, groups_tris, zm, normal, new_xyz, base):
    """re-triangulate one wall strip: groups_tris = [lower triangles, upper triangles] (global ids); the boundary of each
    side's part, without its edges on z_m, closes into one loop a piece (the two sides' z_m end nodes coincide;
    mapped to the lower's; a wall a bump crosses is in pieces: strip_pieces). Returns the triangles (global ids; new
    interior nodes appended to new_xyz from id base) and the node map."""
    loop_edges, zmap = [], {}
    ends = []
    for T in groups_tris:
        if len(T) == 0:
            continue
        E = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
        u, c = np.unique(E, axis=0, return_counts=True)
        u = u[c == 1]
        onz = np.abs(X[u, 2] - zm) < Z_TOL
        keep = ~(onz[:, 0] & onz[:, 1])
        loop_edges.append(u[keep])
        ends.append(np.unique(u[keep][onz[keep]]))
    if len(ends) == 2:
        tree = cKDTree(X[ends[0]])
        d, j = tree.query(X[ends[1]])
        if (d > 1e-9).any():
            raise JoinError("a wall strip's two sides do not meet at z_m")
        zmap = {int(a): int(ends[0][k]) for a, k in zip(ends[1], j)}
    E = np.concatenate(loop_edges)
    E = np.vectorize(lambda i: zmap.get(int(i), int(i)))(E) if zmap else E
    return strip_pieces(X, E, normal, new_xyz, base), zmap


def walk_loops(E):
    """the node ids of each simple closed loop the edges E (pairs) make, in walking order: the first from E's first
    node, each next from the first node of E not yet walked (a wall strip in pieces: a bump crossing the wall);
    JoinError where a node is not on exactly two edges."""
    nbr = {}
    for a, b in E:
        nbr.setdefault(int(a), []).append(int(b)); nbr.setdefault(int(b), []).append(int(a))
    if any(len(v) != 2 for v in nbr.values()):
        raise JoinError("a wall strip's boundary is not one simple loop")
    loops, seen = [], set()
    for s in E[:, 0]:
        if int(s) in seen:
            continue
        loop, prev = [int(s)], None
        while True:
            nx = [v for v in nbr[loop[-1]] if v != prev]
            prev = loop[-1]
            if nx[0] == loop[0]:
                break
            loop.append(nx[0])
        loops.append(loop); seen.update(loop)
    return loops


def strip_pieces(X, E, normal, new_xyz, base):
    """the wall strip bounded by the edges E, triangulated piece by piece: each loop of E (walk_loops) one planar piece
    meshed by mesh_loop, in walking order. A loop inside another (a hole in a piece) is refused by name: the join's
    planar mesher meshes a piece without holes."""
    loops = walk_loops(E)
    if len(loops) > 1:
        n = np.asarray(normal, float)
        uz = lambda lp: np.c_[X[lp] @ np.array([-n[1], n[0], 0.0]), X[lp, 2]]   # noqa: E731 (u along the wall, z)
        P = [uz(lp) for lp in loops]
        for i, j in ((i, j) for i in range(len(P)) for j in range(len(P)) if i != j):
            if inside(P[i][0], P[j]):
                raise JoinError("a wall strip's boundary has a loop inside another (%d loops)" % len(loops))
    return np.concatenate([mesh_loop(X, lp, normal, new_xyz, base) for lp in loops])


def inside(p, P):
    """the point p (2) strictly inside the closed polygon P (n x 2) by the even-odd rule."""
    a, b = P, np.roll(P, -1, axis=0)
    up = (a[:, 1] > p[1]) != (b[:, 1] > p[1])
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = a[:, 0] + (p[1] - a[:, 1]) * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
    return bool(np.sum(up & (xc > p[0])) % 2)


def mesh_loop(X, loop, normal, new_xyz, base):
    """the join's planar mesher: the planar loop (node ids) triangulated by Gmsh with no new node on its edges (new
    interior nodes appended to new_xyz from id base); the triangles (global ids) oriented along NORMAL."""
    import gmsh  # the pinned Gmsh's Python module (see join)
    gmsh.model.add("strip")
    P = X[loop]
    seg = np.linalg.norm(P - np.roll(P, -1, axis=0), axis=1)
    lc = np.minimum(seg, np.roll(seg, 1))
    pts = [gmsh.model.geo.addPoint(*P[i], lc[i]) for i in range(len(loop))]
    lines = [gmsh.model.geo.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
    cl = gmsh.model.geo.addCurveLoop(lines)
    sf = gmsh.model.geo.addPlaneSurface([cl])
    gmsh.model.geo.synchronize()
    for ln in lines:
        gmsh.model.mesh.setTransfiniteCurve(ln, 2)
    gmsh.model.mesh.generate(2)
    nt, nc, _ = gmsh.model.mesh.getNodes(2, sf, includeBoundary=True)
    C = np.array(nc).reshape(-1, 3)
    d, j = cKDTree(P).query(C)
    idmap = {}
    for tag, dd, jj, c in zip(nt, d, j, C):
        if dd < 1e-9:
            idmap[int(tag)] = loop[jj]
        else:
            idmap[int(tag)] = base + len(new_xyz); new_xyz.append(c)
    _, _, en = gmsh.model.mesh.getElements(2, sf)
    T = np.array([idmap[int(t)] for t in en[0]], np.int64).reshape(-1, 3)
    gmsh.model.remove()
    allX = np.concatenate([X, np.array(new_xyz).reshape(-1, 3)]) if new_xyz else X
    n = np.cross(allX[T[:, 1]] - allX[T[:, 0]], allX[T[:, 2]] - allX[T[:, 0]])
    flip = n @ normal < 0
    T[flip] = T[flip][:, [0, 2, 1]]
    return T


def half_strip(X, groups_tris, zm, normal, zmap, new_xyz, base):
    """P10BC-R93 (the wall bound on; R92 amended): one wall strip whose polyline on z_m carries the nodes of ONE side,
    the side with more z_m nodes on the facet (a tie: the lower), whose own half is kept as its plane mesh has it; the
    other half is re-triangulated by mesh_loop between its own row and that polyline, piece by piece (strip_pieces;
    ZMAP: an upper node within 1e-9 of
    a lower one is the lower's). Every node of a half lies within its interval at z_m, so no strip edge is longer along
    z than the larger of the two; no edge joins the two sides' near-coincident columns. -> (triangles, the side kept)."""
    T = [np.vectorize(lambda i: zmap.get(int(i), int(i)))(t) if zmap and len(t) else t for t in groups_tris]
    n = [len(np.unique(t[np.abs(X[t, 2] - zm) < Z_TOL])) for t in T]
    k = 0 if n[0] >= n[1] else 1
    K = T[k].copy()
    nk = np.cross(X[K[:, 1]] - X[K[:, 0]], X[K[:, 2]] - X[K[:, 0]])
    K[nk @ normal < 0] = K[nk @ normal < 0][:, [0, 2, 1]]   # out of the domain, as mesh_loop orients its triangles
    if len(T[1 - k]) == 0:
        return K, SIDES[k]
    B = []
    for t in T:
        u, c = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0,
                         return_counts=True)
        B.append((u[c == 1], (np.abs(X[u[c == 1], 2] - zm) < Z_TOL).all(1)))
    E = np.concatenate([B[1 - k][0][~B[1 - k][1]], B[k][0][B[k][1]]])   # its row + the kept polyline
    return np.concatenate([K, strip_pieces(X, E, normal, new_xyz, base)]), SIDES[k]


def closed_check(S, what):
    E = np.concatenate([S[:, [0, 1]], S[:, [1, 2]], S[:, [2, 0]]])
    k = np.sort(E, axis=1)
    u, inv, c = np.unique(k, axis=0, return_inverse=True, return_counts=True)
    if (c != 2).any():
        raise JoinError("%s is not closed: %d edges in %s triangles" % (what, (c != 2).sum(), sorted(set(c.tolist()))))
    fwd = (E[:, 0] < E[:, 1]).astype(int)
    if (np.bincount(inv.ravel(), weights=fwd) != 1).any():
        raise JoinError("%s is not consistently oriented" % what)


def mesh_cavity(gmsh, X2, S, ids, algorithm, mark=None, seed=None):
    """the cavity's 3D mesh by Gmsh's ALGORITHM on its closed boundary S (one discrete surface, its volume); returns the
    nodes' tags and coordinates and the volume's tetrahedra (the Gmsh calls of the join's first form, in their order).
    MARK (P10BC-R185 (2)): the path of the cavity mark, written just before generate(3) and removed right after it (also
    when it raises): a process that dies inside the generation leaves it. SEED: Gmsh's Mesh.RandomSeed for
    this generation alone, set with the cavity's other options (None: none set, Gmsh's default: today's calls)."""
    gmsh.model.add("cavity")
    e = gmsh.model.addDiscreteEntity(2)
    gmsh.model.mesh.addNodes(2, e, (ids + 1).tolist(), X2[ids].ravel().tolist())
    gmsh.model.mesh.addElementsByType(e, 2, [], (S + 1).ravel().tolist())
    v = gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop([e])])
    gmsh.model.geo.synchronize()
    for k, val in (("Mesh.Algorithm3D", algorithm), ("Mesh.Optimize", 1), ("Mesh.OptimizeNetgen", 1), ("Mesh.Renumber", 0),
                   ("Mesh.MeshSizeMax", 30.0)) + ((("Mesh.RandomSeed", seed),) if seed is not None else ()):
        gmsh.option.setNumber(k, val)
    if mark:
        open(mark, "w").close()
    try:
        gmsh.model.mesh.generate(3)
    finally:
        if mark and os.path.exists(mark):
            os.remove(mark)
    nt, nc, _ = gmsh.model.mesh.getNodes()
    _, _, en = gmsh.model.mesh.getElements(3, v)
    return nt, nc, en


def cavity_by_rule(gmsh, X2, S, ids, rec, front_first=False, mark=None, seed=None):
    """P10BC-R51 AS BF-R5 RULES IT: the cavity by Delaunay; where Delaunay refuses its boundary recovery (Gmsh's words
    DELAUNAY_REFUSAL), DelaunayRefused (the model's front decides: devcut.mesh.join); any other error propagates (the
    JOIN error). FRONT_FIRST (P10BC-R181, R185 (1)): the model's every join by the front, as
    devcut.mesh.join runs it once its first way was decided against (two SIGSEGV in the cavity's mesher, an invalid
    cavity mesh, Delaunay's refusal): the cavity by the front from the start (join_method front); a refusal of the front
    propagates. MARK: the cavity mark of each generation (mesh_cavity). SEED (the seed way): the cavity by
    Delaunay with Gmsh's RandomSeed SEED (join_method first-seed); checked as the front's mesh is, any error propagates."""
    if seed is not None:
        rec.update(join_method="first-seed", join_seed=seed)
        return mesh_cavity(gmsh, X2, S, ids, DELAUNAY, mark, seed)
    if front_first:
        rec.update(join_method="front")
        return mesh_cavity(gmsh, X2, S, ids, FRONT, mark)
    try:
        return mesh_cavity(gmsh, X2, S, ids, DELAUNAY, mark)
    except Exception as ex:
        if DELAUNAY_REFUSAL not in str(ex):
            raise
        raise DelaunayRefused(str(ex)[:300]) from ex


def checked_cavity(nt, nc, en, X2, S, ids):
    """the cavity's tetrahedra in the join's numbering (new nodes after X2), CHECKED whatever the method: no boundary node
    moved, the tetrahedra's one-sided faces are exactly the boundary S handed in (none split, none missing)."""
    nt = np.array(nt, np.int64); nc = np.array(nc).reshape(-1, 3)
    if not len(en):
        raise JoinError("gmsh made no tetrahedron in the cavity")
    known = np.isin(nt - 1, ids)
    if not np.allclose(nc[known], X2[nt[known] - 1], atol=1e-12, rtol=0):
        raise JoinError("gmsh moved a node of the cavity's boundary")
    gid = np.full(nt.max() + 1, -1, np.int64)
    gid[nt[known]] = nt[known] - 1
    gid[nt[~known]] = len(X2) + np.arange((~known).sum())
    X3 = np.concatenate([X2, nc[~known]])
    CT = gid[np.array(en[0], np.int64).reshape(-1, 4)]
    F, _ = faces_of(CT)
    kf, cf = np.unique(key3(F).ravel(), return_counts=True)
    if not np.array_equal(np.sort(kf[cf == 1]), np.sort(key3(np.sort(S, axis=1)))):
        a, b = set(kf[cf == 1].tolist()), set(key3(np.sort(S, axis=1)).tolist())
        raise JoinError("gmsh changed the cavity's boundary (%d faces against %d; %d new, %d lost; counts %s)" %
                        ((cf == 1).sum(), len(S), len(a - b), len(b - a), np.bincount(cf).tolist()))
    return X3, CT


def cavity_check(nt, nc, en, X2, S, ids, sgn, vin):
    """the join's own checks of one cavity mesh, as join applies them to the mesh it keeps: checked_cavity (made, the
    boundary S kept node for node and face for face), every tetrahedron of non-zero volume and their volumes summing to
    the removed cavity's VIN within VOLUME_REL_BAR of it (an overlap adds its volume); SGN: the plane meshes' orientation."""
    X3, CT = checked_cavity(nt, nc, en, X2, S, ids)
    v = np.abs(sgn * tet_volume(X3, CT))
    if not (v > 0).all() or abs(v.sum() - vin) > VOLUME_REL_BAR * vin:
        raise JoinError("cavity tetrahedra: min volume %.3g; cavity %.12g vs %.12g um^3" % (v.min(), v.sum(), vin))


def join(lower, upper, pset, out, aliases=(None, None), wall_z_interval_max_um=None, front_first=False, mark=None,
         seed=None):
    """WALL_Z_INTERVAL_MAX_UM (P10BC-R92): given when the plane meshes were made under the wall bound: the cavity's wall
    strips by half_strip (none longer along z than the two intervals at z_m); None: by strip, as before (byte for byte).
    FRONT_FIRST (P10BC-R181): the cavity by the advancing front from the start (cavity_by_rule). MARK (P10BC-R185 (2)):
    the cavity mark's path (mesh_cavity). SEED: the seed way's cavity (cavity_by_rule)."""
    import gmsh  # the pinned Gmsh's Python module (main puts its directory first on sys.path)
    rec = {"lower": lower, "upper": upper, "ground_aliases": list(aliases)}
    mA, mB = msh2.read(lower), msh2.read(upper)
    table = window_table(pset)
    pl = pset["Planes"]
    zm = 0.5 * (pl[0]["SurfaceZ"] + pl[1]["SurfaceZ"])
    rec["z_m"] = zm
    A, B = half(mA, zm, True, remap(mA, table, aliases[0])), half(mB, zm, False, remap(mB, table, aliases[1]))
    nL = len(A["X"])
    X = np.concatenate([A["X"], B["X"]])
    sh = lambda a: a + nL  # noqa: E731
    cav = np.concatenate([A["cav_tet"], sh(B["cav_tet"])])
    lids = np.concatenate([A["lid"], sh(B["lid"])])
    walls = [(A["wall"], A["wallt"], A["wopp"], 0), (sh(B["wall"]), B["wallt"], sh(B["wopp"]), 1)]
    groups, fixed, fixedt = {}, [], []
    for T, tg, opp, s in walls:
        wg = wall_groups(X, T, pset)
        for i in range(len(T)):
            if i in wg:
                key, nrm = wg[i]
                g = groups.setdefault(key, {"tris": [[], []], "tags": set(), "normal": nrm})
                g["tris"][s].append(T[i]); g["tags"].add(int(tg[i]))
            else:
                if (np.abs(X[T[i], 2] - zm) < Z_TOL).any():
                    raise JoinError("a device surface triangle off the walls touches z_m")
                t = T[i].copy()
                n = np.cross(X[t[1]] - X[t[0]], X[t[2]] - X[t[0]])
                if np.dot(n, X[opp[i]] - X[t[0]]) > 0:
                    t = t[[0, 2, 1]]
                fixed.append(t); fixedt.append(int(tg[i]))
    fixed = np.array(fixed, np.int64).reshape(-1, 3)
    rec["fixed_device_triangles"] = int(len(fixed))
    zmap = {}
    if wall_z_interval_max_um is not None:   # P10BC-R92: an upper z_m wall node within 1e-9 of a lower one is the lower's
        rec["wall_z_interval_max_um"] = float(wall_z_interval_max_um)
        za, zb = (np.unique(w[np.abs(X[w, 2] - zm) < Z_TOL]) for w in (A["wall"], sh(B["wall"])))
        dz, jz = cKDTree(X[za]).query(X[zb]) if len(za) and len(zb) else ([], [])
        zmap = {int(b): int(za[k]) for b, dd, k in zip(zb, dz, jz) if dd < 1e-9}
    new_xyz, strips, stript = [], [], []
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Verbosity", 1)
        for key, g in sorted(groups.items()):
            if len(g["tags"]) != 1:
                raise JoinError("wall facet %s carries attributes %s" % (key, sorted(g["tags"])))
            tris = [np.array(t, np.int64).reshape(-1, 3) for t in g["tris"]]
            if wall_z_interval_max_um is not None:   # P10BC-R93: the side kept, recorded per facet
                T, side = half_strip(X, tris, zm, g["normal"], zmap, new_xyz, len(X))
                rec.setdefault("strip_sides", {})["-".join(map(str, key))] = side
            else:
                T, _ = strip(X, tris, zm, g["normal"], new_xyz, len(X))
            strips.append(T); stript.append(np.full(len(T), g["tags"].pop()))
        S = np.concatenate([lids, fixed] + strips)
        closed_check(S, "the cavity's boundary")
        X2 = np.concatenate([X, np.array(new_xyz).reshape(-1, 3)])
        ids = np.unique(S)
        sgn = np.sign(np.median(tet_volume(A["X"], A["tet"][:1000])))
        vin = abs(tet_volume(X, cav)).sum()
        nt, nc, en = cavity_by_rule(gmsh, X2, S, ids, rec, front_first, mark, seed)
        if not rec.get("join_method"):   # Delaunay's mesh: not a mesh of the cavity -> the model's one way, the front
            try:
                cavity_check(nt, nc, en, X2, S, ids, sgn, vin)
            except JoinError as e:
                raise CavityInvalid(str(e)) from e
    finally:
        gmsh.finalize()
    X3, CT = checked_cavity(nt, nc, en, X2, S, ids)
    vc = tet_volume(X3, CT)
    CT[vc * sgn < 0] = CT[vc * sgn < 0][:, [1, 0, 2, 3]]
    tet = np.concatenate([A["tet"], sh(B["tet"]), CT])
    tett = np.concatenate([A["tett"], B["tett"], np.full(len(CT), VACUUM)])
    tri = np.concatenate([A["tri"], sh(B["tri"]), fixed] + strips)
    trit = np.concatenate([A["trit"], B["trit"], np.array(fixedt, np.int64)] + stript)
    vol = sgn * tet_volume(X3, tet)
    if not (vol > 0).all() or abs(abs(vc).sum() - vin) > VOLUME_REL_BAR * vin:
        raise JoinError("joined tetrahedra: min volume %.3g; cavity %.12g vs %.12g um^3" % (vol.min(), abs(vc).sum(), vin))
    used = np.unique(np.concatenate([tet.ravel(), tri.ravel()]))
    re = np.full(len(X3), -1, np.int64); re[used] = np.arange(len(used))
    xyz, tet, tri = X3[used], re[tet], re[tri]
    q = sgn * sicn(xyz, tet)
    qc = q[len(tet) - len(CT):]
    rec.update({"cavity_tets_removed": int(len(cav)), "cavity_tets_new": int(len(CT)), "lid_faces": int(len(lids)),
                "wall_strips": len(strips), "strip_triangles": int(sum(len(t) for t in strips)),
                "new_nodes": int(len(X3) - len(X)), "tets": int(len(tet)), "nodes": int(len(xyz)),
                "triangles": int(len(tri)), "min_sicn_all": float(q.min()), "min_sicn_cavity": float(qc.min()),
                "n_cavity_sicn_below_1e-3": int((qc < 1e-3).sum()),
                "min_sicn_kept": float(q[:len(tet) - len(CT)].min())})
    if wall_z_interval_max_um is not None and strips:   # P10BC-R92: the strips' longest z extent (information)
        zs = X3[np.concatenate(strips), 2]
        rec["strip_longest_z_um"] = float((zs.max(1) - zs.min(1)).max())
    used_t = set(map(int, np.unique(trit))) | set(map(int, np.unique(tett)))
    names = {dt: n for n, dt in table.items() if dt[1] in used_t}
    for m in (mA, mB):
        for (dim, t), n in m.names.items():
            if n not in table and t in used_t:
                names[(dim, t)] = n
    write_msh2(out, xyz, tri, trit, tet, tett, names)
    return rec, names


def write_manifest(out, lower, upper, rec, names):
    """OUT.json: the joined mesh's attribute table (what the gates read), counts, the join record and both halves'."""
    man = {"mesh": os.path.abspath(out), "joined_from": [lower, upper], "join": rec,
           "attributes": {n: {"attribute": t, "dimension": d} for (d, t), n in names.items()},
           "tetrahedra": rec["tets"], "nodes": rec["nodes"]}
    for k, path in (("lower", lower), ("upper", upper)):
        mj = os.path.splitext(path)[0] + ".json"
        if os.path.exists(mj):
            h = json.load(open(mj))
            man[k] = {x: h.get(x) for x in ("tetrahedra", "first_layer_normal_height_um", "band", "z_levels",
                                            "cross_plane_reconciliation", "plan_nodes", "plan_triangles")}
    with open(os.path.splitext(out)[0] + ".json", "w") as f:
        json.dump(man, f, indent=1, default=float)


def main(gmsh_lib, d, tag, wall_z_interval_max_um=None, front_first=False, seed=None):
    """the builders' batch.join: the per-plane meshes of attempt TAG -> DIR/thick-TAG.msh2 + .json; the record (or the
    JOIN error, never hidden) -> DIR/join-TAG.json. WALL_Z_INTERVAL_MAX_UM: the wall bound the planes were meshed with.
    FRONT_FIRST (the token FRONT_FLAG; P10BC-R181): the join's second way (the cavity by the front from the start).
    SEED (the token SEED_FLAG=N): the seed way (the first way with Gmsh's RandomSeed N).
    DIR/CAVITY_MARK (P10BC-R185 (2)) exists only while the cavity's volume mesh is generated."""
    sys.path.insert(0, gmsh_lib)
    t0 = time.time()
    lo, up = [os.path.join(d, "thick-%s-plane-%s.msh2" % (tag, p)) for p in ("L1", "L2")]
    out = os.path.join(d, "thick-%s.msh2" % tag)
    try:
        with open(os.path.join(d, "pset-thick.json")) as f:
            pset = json.load(f)
        aliases = []
        for p in ("L1", "L2"):
            with open(os.path.join(d, "pset-plane-%s.json" % p)) as f:
                aliases.append(json.load(f).get("PlaneGroundAlias"))
        rec, names = join(lo, up, pset, out, aliases=tuple(aliases), wall_z_interval_max_um=None if
                          wall_z_interval_max_um is None else float(wall_z_interval_max_um), front_first=front_first,
                          mark=os.path.join(d, CAVITY_MARK % tag), seed=seed)
        write_manifest(out, lo, up, rec, names)
        ok, err = True, None
    except Exception as e:  # JoinError or anything else: a failure of class JOIN, never hidden
        rec, ok, err = {}, False, repr(e)[:600]
    res = {"ok": ok, "error": err, "wall_s": round(time.time() - t0, 2),
           "peak_rss_mb_process": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1), "record": rec}
    with open(os.path.join(d, "join-%s.json" % tag), "w") as f:
        json.dump(res, f, indent=1, default=float)


def cli(argv):
    """the command line: GMSH_LIB DIR TAG [WALL_BOUND_UM], and FRONT_FLAG or SEED_FLAG=N anywhere after them."""
    seeds = [int(a.split("=", 1)[1]) for a in argv if a.startswith(SEED_FLAG + "=")]
    args = [a for a in argv if a != FRONT_FLAG and not a.startswith(SEED_FLAG + "=")]
    return main(*args[:4], front_first=FRONT_FLAG in argv, seed=seeds[0] if seeds else None)


if __name__ == "__main__":
    cli(sys.argv[1:])
