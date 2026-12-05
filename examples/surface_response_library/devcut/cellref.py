# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE COMPUTED REFERENCE OF THE CELL CHECK (ERRATA-v2 E2; the page of record draft 7e, F8 (1) and (5) CELL; SCH-R54 (4),
SCH-R55; CONTRACT-B2 4): VR and MR, the volume and the centroid of the I7 cell of one owned sub-slot, made from the Signature
rows (3D: segments; a section: its sites, points) and R with the film removed, integrated on a lattice of the entry's box,
independent of the leg's mesh. THE CELL is the routine's (palace/models/cutcellrule.cpp, its prototype idv2-econs cutcell.py):
a point x of the field region (the metal's interior is not in it) is in the cell of slot i where d_i(x) <= R and its foot's
slot is i, the foot the nearest row and a tie within 1e-12 max(R, 1) to the smaller slot. THE LATTICE: cubes (2D squares)
aligned on the claim plane, classified in, out or undecided by 1-Lipschitz bounds of the distances, the undecided split to
a fixed depth and the last level sampled by one jittered point in each of its 2^d halves (stratified, a fixed seed: no bias,
so a straight face of the cell parallel to the lattice leaves no coherent error, which a fixed rule there does). Lengths in um."""
import numpy as np
import shapely

TIE_REL = 1e-12      # the routine's tie: 1e-12 max(R, 1), the 1 one mesh unit (basis NONE: roundoff)
ROOT_UM = 0.8        # the root cell's side: 8 film thicknesses of the profile of record (0.1 um), so its faces stay lattice planes
DEPTH = 6            # the splits below the root: the last side 0.0125 um = R / 152 at R = 1.9 um (the tests' closed forms)
SEED = 2026          # the stratified points' generator: one seed, so a reference is the same bytes every time


def seg_distances(X, P0, P1, chunk=4096):
    """(m, k): the distance of each point X (m, d) to each segment P0 -> P1 (k, d); a point site is a segment of length 0."""
    D, L2 = P1 - P0, ((P1 - P0) ** 2).sum(1)
    out = np.empty((len(X), len(P0)))
    for a in range(0, len(X), chunk):
        x = X[a:a + chunk, None, :] - P0[None]
        t = np.clip(np.einsum("nkd,kd->nk", x, D) / np.where(L2 > 0.0, L2, 1.0), 0.0, 1.0)
        r = x - t[:, :, None] * D[None]
        out[a:a + chunk] = np.sqrt(np.einsum("nkd,nkd->nk", r, r))
    return out


class Cell:
    """THE CELL OF OWNED SLOT OWNED: ROWS (k, 2, d) the rows' two ends (a section's sites: (p, p)), SLOTS (k,) their slots, R;
    BOX (lo, hi) the entry's box; FILM [(polygon, lo, hi)]: a 3D prism (a shapely plan polygon x [lo, hi] in z) or a 2D
    rectangle (polygon None, lo (x0, y0), hi (x1, y1)): the metal, not in the field region."""

    def __init__(self, rows, slots, owned, R, box, film=()):
        rows = np.asarray(rows, float)
        self.P0, self.P1, self.dim = rows[:, 0].copy(), rows[:, 1].copy(), rows.shape[2]
        self.slots = np.asarray(slots, int)
        self.order = sorted(set(self.slots.tolist()))
        self.i, self.R, self.tol = self.order.index(owned), float(R), TIE_REL * max(float(R), 1.0)
        self.lo, self.hi = np.asarray(box[0], float), np.asarray(box[1], float)
        self.film = [(p, np.asarray(lo, float), np.asarray(hi, float)) for p, lo, hi in film]

    def distances(self, X):
        """(m, slots): each point's distance to each slot's rows (min over the slot; +inf for a slot with no row kept)."""
        d = seg_distances(X, self.P0, self.P1)
        return np.stack([d[:, self.slots == s].min(1) if (self.slots == s).any() else np.full(len(X), np.inf)
                         for s in self.order], 1)

    def near(self, lo, hi):
        """the same cell over the box [LO, HI] with only the rows within R of it (exact there: a farther row is never the
        foot of a point within R of its own nearest row, and no point farther than R from the owned rows is in the cell)."""
        c, h = (np.asarray(lo) + np.asarray(hi)) / 2.0, float(np.linalg.norm(np.asarray(hi) - np.asarray(lo))) / 2.0
        keep = seg_distances(c[None], self.P0, self.P1)[0] - h <= self.R + self.tol
        out = object.__new__(Cell)
        out.__dict__.update(self.__dict__, P0=self.P0[keep], P1=self.P1[keep], slots=self.slots[keep])
        return out

    def in_film(self, X):
        out = np.zeros(len(X), bool)
        for poly, lo, hi in self.film:
            if poly is None:
                out |= np.all((X >= lo) & (X <= hi), 1)
                continue
            z = (X[:, 2] >= lo) & (X[:, 2] <= hi)
            if z.any():
                out[z] |= shapely.contains_xy(poly, X[z, 0], X[z, 1])
        return out

    def chi(self, X):
        """the indicator at the points X: in the box, not in the metal, within R, the foot's slot the owned one."""
        d = self.distances(X)
        foot = np.argmax(d <= d.min(1, keepdims=True) + self.tol, 1)   # the smallest slot within the tie
        box = np.all((X >= self.lo) & (X <= self.hi), 1)
        return (foot == self.i) & (d[:, self.i] <= self.R) & box & ~self.in_film(X)

    def film_bounds(self, C, a):
        """(clear, inside) of the cubes (centres C, half side a) against the metal: clear = no metal point in the cube,
        inside = every point metal (both by the box of the cube and the polygon's distance, 1-Lipschitz)."""
        clear, inside = np.ones(len(C), bool), np.zeros(len(C), bool)
        for poly, lo, hi in self.film:
            if poly is None:
                clear &= np.any((C + a <= lo) | (C - a >= hi), 1)
                inside |= np.all((C - a >= lo) & (C + a <= hi), 1)
                continue
            zc, zi = (C[:, 2] + a <= lo) | (C[:, 2] - a >= hi), (C[:, 2] - a >= lo) & (C[:, 2] + a <= hi)
            near = ~zc
            if near.any():
                pts = shapely.points(C[near, 0], C[near, 1])
                d, rp = shapely.distance(poly, pts), a * np.sqrt(2.0)
                zc[near] |= d > rp
                zi[near] &= shapely.contains_xy(poly, C[near, 0], C[near, 1]) & (shapely.distance(poly.boundary, pts) > rp)
            clear &= zc
            inside |= zi & near
        return clear, inside

    def classify(self, C, a):
        """+1: every point of the cube (centre C, half side a) in the cell; -1: none; 0: undecided."""
        r, d = a * np.sqrt(self.dim), self.distances(C)
        di, others = d[:, self.i], np.delete(d, self.i, 1)
        nearer = np.all(di[:, None] + r + self.tol < others - r, 1)
        beaten = np.any(others + r + self.tol < di[:, None] - r, 1)
        box_in = np.all((C - a >= self.lo) & (C + a <= self.hi), 1)
        box_out = np.any((C + a <= self.lo) | (C - a >= self.hi), 1)
        clear, metal = self.film_bounds(C, a)
        inside = (di + r <= self.R) & nearer & box_in & clear
        return np.where(inside, 1, np.where((di - r > self.R) | beaten | box_out | metal, -1, 0))


def _roots(lo, hi, s, align):
    """the centres of the root cells of side S covering [lo, hi], their faces on the planes through ALIGN (per axis)."""
    axes = []
    for a, b, o in zip(lo, hi, align):
        k0, k1 = np.floor((a - o) / s), np.ceil((b - o) / s)
        axes.append(o + s * (np.arange(k0, k1) + 0.5))
    return np.stack([g.ravel() for g in np.meshgrid(*axes, indexing="ij")], 1)


def reference(cell, lo, hi, align, root=ROOT_UM, depth=DEPTH, seed=SEED, chunk=65536, kappa=0.0):
    """(VR (um^d), MR (d,) um, the undecided volume at the last level): the cell's volume and centroid on the lattice over
    [LO, HI] (the region that can hold the cell: the box within R of the owned rows), its faces through ALIGN. KAPPA (a 2D
    section of revolution, signed curvature 1/um; P10BC-R104): every point weighted by r / r_e = 1 - kappa x, x the section
    frame's (exact on each full square): VR the equivalent area V / (2 pi r_e), MR the revolved cell's mean in that frame."""
    d = cell.dim
    if kappa and d != 2:
        raise ValueError("the radial weight is a 2D section's (dim %d)" % d)
    rng = np.random.default_rng(seed)
    kids = np.stack([x.ravel() for x in np.meshgrid(*[[-0.5, 0.5]] * d, indexing="ij")], 1)
    C, a, vol, mom, cut = _roots(np.asarray(lo, float), np.asarray(hi, float), root, align), root / 2.0, 0.0, np.zeros(d), 0.0
    for level in range(depth + 1):
        nxt = []
        for k in range(0, len(C), chunk):
            c = C[k:k + chunk]
            cl = cell.near(c.min(0) - a, c.max(0) + a)
            s = cl.classify(c, a)
            full = c[s == 1]
            if kappa:   # the integrals of (1 - kappa x) and of (1 - kappa x) X over each full square of side 2a
                w = (2 * a) ** d * (1.0 - kappa * full[:, 0])
                vol, mom = vol + w.sum(), mom + w @ full - np.array([kappa * (2 * a) ** d * a * a / 3.0 * len(full), 0.0])
            else:
                vol, mom = vol + len(full) * (2 * a) ** d, mom + full.sum(0) * (2 * a) ** d
            u = c[s == 0]
            if level < depth:
                nxt.append((u[:, None, :] + a * kids[None]).reshape(-1, d))
                continue
            X = (u[:, None, :] + a * kids[None] + rng.uniform(-a / 2.0, a / 2.0, (len(u), len(kids), d))).reshape(-1, d)
            wx = a ** d * cl.chi(X)                                     # each half: a sub-cell of side a
            if kappa:
                wx = wx * (1.0 - kappa * X[:, 0])
            vol, mom, cut = vol + wx.sum(), mom + wx @ X, cut + len(u) * (2 * a) ** d
        if level < depth:
            C, a = (np.concatenate(nxt) if nxt else np.zeros((0, d))), a / 2.0
    return vol, mom / vol, cut


def ownership_rows(path, group=1):
    """(rows (k, 2, 3), slots (k,)): the Signature rows of GROUP of an ownership file (devcut.configure.write_ownership's
    columns Group, Conductor, Slot, Role, Radius, X0, Y0, Z0, X1, Y1, Z1), in the file's order."""
    rows, slots = [], []
    with open(path) as f:
        head = f.readline().strip().split(",")
        for line in f:
            r = dict(zip(head, line.strip().split(",")))
            if r and int(r["Group"]) == group and r["Role"] == "Signature":
                rows.append([[float(r[k]) for k in ("X0", "Y0", "Z0")], [float(r[k]) for k in ("X1", "Y1", "Z1")]])
                slots.append(int(r["Slot"]))
    return np.array(rows, float).reshape(-1, 2, 3), np.array(slots, int)


def films_3d(pset):
    """the metal of a window's plane set (pset-thick.json: Planes[].Polygons {Outer, Holes}, SurfaceZ, Facing; Process
    MetalThickness): a prism a polygon, [z, z + t] on a plane facing up, [z - t, z] on one facing down (the profile of record:
    a vertical, unrounded film)."""
    from shapely.geometry import Polygon
    t, out = float(pset["Process"]["MetalThickness"]), []
    for p in pset["Planes"]:
        z = float(p["SurfaceZ"])
        lo, hi = (z, z + t) if p["Facing"] == "up" else (z - t, z)
        out += [(Polygon(q["Outer"], q.get("Holes") or []), lo, hi) for q in p["Polygons"]]
    return out


def gate_3d(rows, slots, owned_slots, R, lo, hi):
    """G-CELL (F8 (4), E10): every row of the owned sub-slots at least R inside the entry's box [LO, HI] (x, y and z)."""
    own = np.isin(slots, list(owned_slots))
    P = rows[own].reshape(-1, 3)
    return bool(len(P)) and bool(np.all(P - R >= np.asarray(lo)) and np.all(P + R <= np.asarray(hi)))


def references_3d(rows, slots, owned_slots, R, lo, hi, films, **kw):
    """{i: (VR (1,) um^3, MR (3,) um, the lattice's undecided volume)} of every owned sub-slot of a 3D entry: the lattice over
    the box within R of the slot's rows, its planes through the claim plane (z of the rows)."""
    out, lo, hi = {}, np.asarray(lo, float), np.asarray(hi, float)
    for i in owned_slots:
        P = rows[slots == i].reshape(-1, 3)
        cell = Cell(rows, slots, i, R, (lo, hi), films)
        V, M, cut = reference(cell, np.maximum(P.min(0) - R, lo), np.minimum(P.max(0) + R, hi), [0.0, 0.0, float(P[0, 2])], **kw)
        out[i] = (np.array([V]), M, cut)
    return out


def gate_2d(sites, slots, owned, R, lo, hi):
    """A SECTION'S GATE (P10BC-R96 Q3): the owned site's R-disk inside the 2D box [LO, HI]; the section condition (a claim's
    ends against out-of-plane edges) is the device side's, by the plan's reach (K6), not a builder's."""
    p = np.asarray(sites, float)[np.asarray(slots) == owned].reshape(-1, 2)
    return len(p) == 1 and bool(np.all(p[0] - R >= np.asarray(lo)) and np.all(p[0] + R <= np.asarray(hi)))


def reference_2d(sites, slots, owned, R, lo, hi, films, **kw):
    """(VR (1,) um^3 of the 1-um slice, MR (2,) um, the undecided area): the section cell of the OWNED site among all SITES
    ((k, 2) in the section frame; P7-R57: every metal end of the claim plane), FILMS the metal rectangles; kappa= (KW) a
    curved section's: reference's radial weight (VR the equivalent area, MR the revolved mean, both in the section frame)."""
    s = np.asarray(sites, float)
    cell = Cell(np.stack([s, s], 1), slots, owned, R, (lo, hi), films)
    p = s[np.asarray(slots) == owned][0]
    V, M, cut = reference(cell, np.maximum(p - R, lo), np.minimum(p + R, hi), [float(p[0]), float(p[1])], **kw)
    return np.array([V]), M, cut
