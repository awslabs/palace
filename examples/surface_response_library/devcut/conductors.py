# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""GATE G5's conductor count (design note P10b+c 4.2): the connected metal pieces of a mesh, joined where they bound one
excluded metal solid (rule C1 of the programme's conductor check), and the parts of the domain the metal cuts. Ported
from the programme's checks (v1/checks topology.py, common.pieces, conductor_check.conductors / bounded_by; the counts of
conductor_check.check without its circuit test and its form word, which decide nothing in G5). Read-only on the mesh.
Topology(mesh): every tetrahedron face once: FREE faces (used by one tetrahedron: the outer walls and the surface of any
excluded solid) with that tetrahedron's volume tag, INTERIOR faces (used by two); tri_free: for each tagged triangle the
free face it lies on, or -1; outer_face: one face of the bounding box, the area the tetrahedra cover there and its HOLES;
regions: the connected parts of the domain when the faces under the given tags are cut. Keys: a face (or edge) is its
sorted node triple (pair), packed into one int64 through the rank of its first two nodes."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

FACE = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])  # face k of a tetrahedron = without its vertex k


def tri_area(P):
    return 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)


def horizontal(P, cos=0.99):
    """Triangles whose normal is within acos(0.99) of z (8.1 degrees): the plan faces of planar metal."""
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    return np.abs(n[:, 2]) > cos * np.maximum(np.linalg.norm(n, axis=1), 1e-300)


class Topology:
    def __init__(self, mesh):
        self.m = m = mesh
        self.n = n = np.int64(len(m.xyz))
        F = np.sort(m.tet[:, FACE].reshape(-1, 3), axis=1).astype(np.int64)
        k12 = F[:, 0] * n + F[:, 1]
        self.u12, inv = np.unique(k12, return_inverse=True)
        key = inv.astype(np.int64) * n + F[:, 2]
        del k12, inv
        o = np.argsort(key, kind="stable")
        ks = key[o]
        st = np.r_[0, np.nonzero(ks[1:] != ks[:-1])[0] + 1]
        sz = np.diff(np.r_[st, len(ks)])
        if (sz > 2).any():
            raise ValueError("a face is shared by more than two tetrahedra (%d faces)" % int((sz > 2).sum()))
        fi = o[st[sz == 1]]
        self.free_key = ks[st[sz == 1]]
        self.free_tet = (fi // 4).astype(np.int64)
        self.free_nodes = F[fi]
        ii = st[sz == 2]
        self.int_key, self.int_a, self.int_b = ks[ii], o[ii] // 4, o[ii + 1] // 4
        self.tri_key = self.keys(m.tri)
        p = np.searchsorted(self.free_key, self.tri_key)
        p = np.minimum(p, len(self.free_key) - 1)
        self.tri_free = np.where(self.free_key[p] == self.tri_key, p, -1) if len(self.free_key) else -np.ones(len(m.tri), int)
        self.tri_A = tri_area(m.xyz[m.tri])
        V = m.xyz[m.tet]
        self.tet_vol = np.abs(np.einsum("ij,ij->i", np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), V[:, 3] - V[:, 0])) / 6.0
        e = np.sort(np.concatenate([m.tri[:, [0, 1]], m.tri[:, [1, 2]], m.tri[:, [0, 2]]]), axis=1).astype(np.int64)
        ek = e[:, 0] * n + e[:, 1]
        self.edge_o = np.argsort(ek, kind="stable")
        self.edge_k = ek[self.edge_o]
        self.edge_tri = self.edge_o % len(m.tri) if len(m.tri) else self.edge_o

    def keys(self, tri3):
        """The face keys of node triples (a triple that is no tetrahedron face gets -1)."""
        s = np.sort(np.asarray(tri3), axis=1).astype(np.int64)
        k12 = s[:, 0] * self.n + s[:, 1]
        r = np.minimum(np.searchsorted(self.u12, k12), max(len(self.u12) - 1, 0))
        return np.where(self.u12[r] == k12, r.astype(np.int64) * self.n + s[:, 2], -1)

    def tris_of_edges(self, a, b):
        """For node pairs (a, b): (pair index, tagged triangle index) of every tagged triangle holding that edge."""
        lo, hi = np.minimum(a, b).astype(np.int64), np.maximum(a, b).astype(np.int64)
        k = lo * self.n + hi
        l, r = np.searchsorted(self.edge_k, k, "left"), np.searchsorted(self.edge_k, k, "right")
        cnt = r - l
        pair = np.repeat(np.arange(len(k)), cnt)
        pos = np.repeat(l, cnt) + (np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt))
        return pair, self.edge_tri[pos]

    def box(self, tol_len=1e-3):
        """(lo, hi, eps) of the mesh's bounding box; eps = max(tol_len, 1e-6 x extent)."""
        lo, hi = self.m.xyz.min(0), self.m.xyz.max(0)
        return lo, hi, max(tol_len, 1e-6 * float((hi - lo).max()))

    def on_box(self, P, tol_len=1e-3):
        """For triangles P (n, 3, 3): all three vertices on one face of the bounding box."""
        lo, hi, eps = self.box(tol_len)
        k = np.zeros(len(P), bool)
        for ax in range(3):
            for b in (lo[ax], hi[ax]):
                k |= (np.abs(P[:, :, ax] - b) <= eps).all(1)
        return k

    def regions(self, cut_tags, tol_len=1e-3):
        """[{n_tet, volume, tags, enclosed}] of the connected parts of the domain, the faces under cut_tags cut, largest
        first; 'enclosed' = every free face of the part is metal and none lies on the box (the inside of a conductor)."""
        cut = np.unique(self.tri_key[np.isin(self.m.trit, np.asarray(sorted(cut_tags), dtype=np.int32))])
        keep = ~np.isin(self.int_key, cut)
        nt = len(self.m.tet)
        g = coo_matrix((np.ones(int(keep.sum())), (self.int_a[keep], self.int_b[keep])), shape=(nt, nt))
        nc, lab = connected_components(g, directed=False)
        mtri = np.isin(self.m.trit, np.asarray(sorted(cut_tags), dtype=np.int32)) & (self.tri_free >= 0)
        mf = np.zeros(len(self.free_key), bool)
        mf[self.tri_free[mtri]] = True
        open_f = ~mf | self.on_box(self.m.xyz[self.free_nodes], tol_len)
        n_open = np.bincount(lab[self.free_tet[open_f]], minlength=nc)
        out = []
        for c in range(nc):
            k = lab == c
            out.append({"n_tet": int(k.sum()), "volume": float(self.tet_vol[k].sum()), "enclosed": bool(n_open[c] == 0),
                        "tags": sorted({int(t) for t in np.unique(self.m.tett[k])}), "label": c})
        self.region_label = lab
        return sorted(out, key=lambda r: -r["volume"])

    def outer_face(self, ax, bound, lo, hi, eps, metal=()):
        """The face of the box [lo, hi] on axis ax at bound: {'area', 'covered', 'free_on', 'holes'}; a hole = {'area'
        (None when its loop is not simple), 'bbox', 'n_edges', 'n_metal_edges' (edges held by a metal triangle off the
        face), 'tris': the tagged triangles off the face that hold its edges}. A hole whose every edge is metal is the
        cross-section of an excluded metal solid at the wall."""
        X = self.m.xyz
        o = [a for a in range(3) if a != ax]
        on = (np.abs(X[self.free_nodes][:, :, ax] - bound) <= eps).all(1)
        C = self.free_nodes[on]
        W, H = float(hi[o[0]] - lo[o[0]]), float(hi[o[1]] - lo[o[1]])
        res = {"area": W * H, "covered": float(tri_area(X[C]).sum()) if len(C) else 0.0, "free_on": np.nonzero(on)[0],
               "holes": []}
        if res["area"] - res["covered"] <= 1e-9 * res["area"]:
            return res
        if not len(C):
            res["holes"].append({"area": res["area"], "n_edges": 0, "tris": []})
            return res
        e = np.concatenate([C[:, [0, 1]], C[:, [1, 2]], C[:, [0, 2]]])
        _, idx, cnt = np.unique(e[:, 0] * self.n + e[:, 1], return_index=True, return_counts=True)
        be = e[idx[cnt == 1]]
        U, V = X[:, o[0]], X[:, o[1]]
        u0, u1, v0, v1 = lo[o[0]], hi[o[0]], lo[o[1]], hi[o[1]]

        def bits(q):
            return ((np.abs(V[q] - v0) <= eps) * 1 | (np.abs(U[q] - u1) <= eps) * 2 |
                    (np.abs(V[q] - v1) <= eps) * 4 | (np.abs(U[q] - u0) <= eps) * 8)

        def tpar(q, b):
            return {1: U[q] - u0, 2: W + V[q] - v0, 4: W + H + u1 - U[q], 8: 2 * W + H + v1 - V[q]}[b]

        common = bits(be[:, 0]) & bits(be[:, 1])
        border, hole_e = be[common != 0], be[common == 0]
        P = 2 * (W + H)
        corners = [(0.0, (u0, v0)), (W, (u1, v0)), (W + H, (u1, v1)), (2 * W + H, (u0, v1))]
        iv = []
        for (a, b), c in zip(border, common[common != 0]):
            bit = int(c & -c)
            ta, tb = float(tpar(a, bit)), float(tpar(b, bit))
            iv.append((ta, a, tb, b) if ta <= tb else (tb, b, ta, a))
        iv.sort()
        links = [(int(a), int(b), []) for a, b in hole_e]
        if iv:
            gaps, end, en = [], iv[0][2], iv[0][3]
            for t0, n0, t1, n1 in iv[1:]:
                if t0 > end + eps:
                    gaps.append((end, en, t0, n0))
                if t1 > end:
                    end, en = t1, n1
            if iv[0][0] + P > end + eps:
                gaps.append((end, en, iv[0][0] + P, iv[0][1]))
            for ta, na, tb, nb in gaps:
                pts = [xy for t, xy in corners + [(c + P, xy) for c, xy in corners] if ta + eps < t < tb - eps]
                links.append((int(na), int(nb), pts))
        nodes = np.unique(np.array([[a, b] for a, b, _ in links]).ravel())
        li = {int(x): i for i, x in enumerate(nodes)}
        g = coo_matrix((np.ones(len(links)), ([li[a] for a, _, _ in links], [li[b] for _, b, _ in links])),
                       shape=(len(nodes), len(nodes)))
        nc, lab = connected_components(g, directed=False)
        pair, tris = self.tris_of_edges(hole_e[:, 0], hole_e[:, 1]) if len(hole_e) else (np.zeros(0, int), np.zeros(0, int))
        offface = ~(np.abs(X[self.m.tri[tris]][:, :, ax] - bound) <= eps).all(1) if len(tris) else np.zeros(0, bool)
        comp = {}
        for k, (a, _, _) in enumerate(links):
            comp.setdefault(int(lab[li[a]]), []).append(k)
        link_lab = np.array([lab[li[a]] for a, _, _ in links[:len(hole_e)]], dtype=np.int64)
        em = np.zeros(len(hole_e), bool)
        if len(pair):
            ism = offface & np.isin(self.m.trit[tris], np.asarray(sorted(metal), dtype=np.int32))
            em[pair[ism]] = True
        for c in range(nc):
            mine = comp.get(c, [])
            sel = offface & (link_lab[pair] == c) if len(pair) else np.zeros(0, bool)
            hn = np.unique(np.array([[links[k][0], links[k][1]] for k in mine], dtype=np.int64).ravel())
            res["holes"].append({"area": self._loop_area(links, mine, U, V) if iv else None,
                                 "bbox": [round(float(f(X[hn, j])), 3) for j in range(3) for f in (np.min, np.max)],
                                 "n_edges": sum(1 for k in mine if k < len(hole_e)),
                                 "n_metal_edges": int(em[link_lab == c].sum()) if len(em) else 0,
                                 "tris": sorted({int(t) for t in tris[sel]})})
        return res

    @staticmethod
    def _loop_area(links, mine, U, V):
        adj = {}
        for k in mine:
            a, b, _ = links[k]
            adj.setdefault(a, []).append(k)
            adj.setdefault(b, []).append(k)
        if any(len(v) != 2 for v in adj.values()):
            return None
        k0 = mine[0]
        start, cur, k, pts, used = links[k0][0], links[k0][0], k0, [], 0
        while True:
            a, b, mid = links[k]
            nxt, seq = (b, mid) if cur == a else (a, mid[::-1])
            pts.append((U[cur], V[cur]))
            pts.extend(seq)
            cur, used = nxt, used + 1
            if cur == start:
                break
            k = adj[cur][0] if adj[cur][0] != k else adj[cur][1]
        if used != len(mine):
            return None
        x, y = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
        return float(abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2)


def pieces(mesh, tags):
    """[{tags, area, bbox, n_tri}] of the connected pieces of the triangles carrying any of tags, largest area first."""
    sel = np.nonzero(np.isin(mesh.trit, np.asarray(list(tags), dtype=np.int32)))[0]
    if len(sel) == 0:
        return []
    tri = mesh.tri[sel]
    nodes, inv = np.unique(tri.ravel(), return_inverse=True)
    inv = inv.reshape(-1, 3)
    n_t, n_n = len(sel), len(nodes)
    rows = np.repeat(np.arange(n_t), 3)
    g = coo_matrix((np.ones(3 * n_t), (rows, n_t + inv.ravel())), shape=(n_t + n_n, n_t + n_n))
    _, lab = connected_components(g, directed=False)
    lab = lab[:n_t]
    V = mesh.xyz[tri]
    area = 0.5 * np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1)
    out = []
    for L in np.unique(lab):
        k = lab == L
        P = V[k].reshape(-1, 3)
        tg = mesh.trit[sel][k]
        out.append({"tags": sorted({int(t) for t in np.unique(tg)}), "area": float(area[k].sum()), "n_tri": int(k.sum()),
                    "tris": sel[k],
                    "bbox": [round(float(v), 3) for v in (P[:, 0].min(), P[:, 0].max(), P[:, 1].min(), P[:, 1].max(),
                                                          P[:, 2].min(), P[:, 2].max())],
                    "nodes": np.unique(tri[k].ravel())})
    return sorted(out, key=lambda p: -p["area"])


FACES = (("x-", 0, 0), ("x+", 0, 1), ("y-", 1, 0), ("y+", 1, 1), ("z-", 2, 0), ("z+", 2, 1))


def conductors(m, T, metal, tol_len=1e-3):
    """The face-pieces of the metal, the joins of rule C1 and the conductors (groups of pieces)."""
    P = pieces(m, metal)
    owner = np.full(len(m.tri), -1, dtype=np.int64)
    for i, p in enumerate(P):
        owner[p["tris"]] = i
    root = list(range(len(P)))

    def find(i):
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i
    lo, hi = m.xyz.min(0), m.xyz.max(0)
    eps = max(tol_len, 1e-6 * float((hi - lo).max()))
    joins, holes = [], []
    for f, ax, side in FACES:
        for h in T.outer_face(ax, (lo, hi)[side][ax], lo, hi, eps, metal)["holes"]:
            ps = sorted({int(owner[t]) for t in h["tris"] if owner[t] >= 0})
            ok = h["n_edges"] > 0 and h["n_metal_edges"] == h["n_edges"]
            holes.append({"face": f, "area": h["area"], "bbox": h.get("bbox"), "pieces": ps, "metal": ok,
                          "other_tags": sorted({int(m.trit[t]) for t in h["tris"] if owner[t] < 0})})
            if ok and len(ps) > 1 and len({find(i) for i in ps}) > 1:
                joins.append({"face": f, "pieces": ps, "area": h["area"], "bbox": h.get("bbox")})
                for i in ps[1:]:
                    root[find(i)] = find(ps[0])
    groups = {}
    for i in range(len(P)):
        groups.setdefault(find(i), []).append(i)
    box_xy = float((hi[0] - lo[0]) * (hi[1] - lo[1]))
    cond = []
    for g in sorted(groups.values(), key=lambda g: -sum(P[i]["area"] for i in g)):
        tri = np.concatenate([P[i]["tris"] for i in g])
        V = m.xyz[m.tri[tri]]
        hz = horizontal(V) & ~T.on_box(V, tol_len)
        zl = np.round(V[hz][:, :, 2].mean(1) / eps) * eps
        lev = {}
        for z, a in zip(zl, T.tri_A[tri][hz]):
            lev[float(z)] = lev.get(float(z), 0.0) + float(a)
        span = sorted(z for z, a in lev.items() if a >= (1 - 1e-6) * box_xy)
        cond.append({"pieces": g, "area": float(sum(P[i]["area"] for i in g)),
                     "tags": sorted({t for i in g for t in P[i]["tags"]}), "spans_box_at_z": span})
    return P, joins, holes, cond


def bounded_by(T, P, cond, metal, regions):
    """Adds to each region the sorted conductor indices whose metal faces bound it (free metal faces of its tetrahedra and
    the cut metal faces between its tetrahedra and others)."""
    m = T.m
    who = np.full(len(m.tri), -1, dtype=np.int64)
    for k, c in enumerate(cond):
        for i in c["pieces"]:
            who[P[i]["tris"]] = k
    lab = T.region_label
    t_free = np.nonzero((who >= 0) & (T.tri_free >= 0))[0]
    pairs = [np.stack([lab[T.free_tet[T.tri_free[t_free]]], who[t_free]], 1)]
    t_cut = np.nonzero((who >= 0) & (T.tri_free < 0) & (T.tri_key >= 0))[0]
    if len(t_cut) and len(T.int_key):
        j = np.minimum(np.searchsorted(T.int_key, T.tri_key[t_cut]), len(T.int_key) - 1)
        ok = T.int_key[j] == T.tri_key[t_cut]
        for side in (T.int_a, T.int_b):
            pairs.append(np.stack([lab[side[j[ok]]], who[t_cut[ok]]], 1))
    u = np.unique(np.concatenate(pairs), axis=0) if any(len(p) for p in pairs) else np.zeros((0, 2), np.int64)
    by = {}
    for r, k in u:
        by.setdefault(int(r), []).append(int(k))
    for r in regions:
        r["conductors"] = sorted(by.get(r["label"], []))


def side(m, metal, tol_len=1e-3):
    """one mesh's count: its face-pieces, conductors after rule C1 and the parts of the domain the metal cuts."""
    T = Topology(m)
    P, joins, holes, cond = conductors(m, T, metal, tol_len)
    Rall = T.regions(metal, tol_len)
    bounded_by(T, P, cond, metal, Rall)
    R = [r for r in Rall if not r["enclosed"]]
    return {"pieces": len(P), "joins": len(joins), "conductors": len(cond),
            "live_regions": len([r for r in R if len(r["conductors"]) >= 2]),
            "spans": sum(1 for c in cond if c["spans_box_at_z"]), "regions": len(R)}


def check_pair(a, b):
    """conductor_check.check's verdict on two sides' counts (A thick, B thin): equal conductors, equal regions bounded by
    two or more conductors, equal conductors that cover the box's cross-section."""
    diffs = []
    if a["conductors"] != b["conductors"]:
        diffs.append("conductors: A %d, B %d (A - B = %+d; face-pieces %d / %d)" % (
            a["conductors"], b["conductors"], a["conductors"] - b["conductors"], a["pieces"], b["pieces"]))
    if a["live_regions"] != b["live_regions"]:
        diffs.append("regions: the metal cuts the domain into %d parts bounded by two or more conductors on A, %d on B" % (
            a["live_regions"], b["live_regions"]))
    if a["spans"] != b["spans"]:
        diffs.append("cuts: %d conductor(s) cover the whole cross-section of the box on A, %d on B" % (a["spans"], b["spans"]))
    return ("PASS" if not diffs else "FAIL"), diffs
