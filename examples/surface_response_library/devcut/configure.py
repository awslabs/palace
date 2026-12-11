# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE PALACE CONFIGURATION OF A MODEL'S LEGS AND ITS OWNERSHIP FILE (design note P10b+c 7.1; the schema page S, F3; ported
from the device-cut lane's config.py (ownership_csv, other_pieces, leg) and cfg/partb_config.py (leg_config)): one thick leg
= Palace's electrostatic solve at Order 4 with MUMPS (or STRUMPACK: recipe.LINEAR_SOLVER_3D) and one multigrid level, the
drive set's sources as PrescribedPotential
(Index 1 CHECK, 2 CHECK2, then the basis rows in the page's order), the owned-cell energies through Postprocessing Dielectric
with OwnershipDataFile / OwnershipGroup (1 SA, 2 MS, 3 MA) / OwnershipSlot and LocalizeEdgeEnergy at EdgeDistances = [R],
ResponseMatrix + AggregateResponseMatrix, and the sources solved in blocks (BlockSolveSize: recipe.BLOCK_SOLVE_SIZE_3D;
AC-R2). The paths the run reads (the mesh, the traces, the ownership
file) are inputs: they are where the run sees them. R comes from the problem (M11): no micron length stands for it."""
import json
import os

import numpy as np

from . import buildlist, clip, msh2, recipe
from .drive import WALL_NAMES, check_rows
from .gates import MOVE_TOL  # G6b's bar (1 nm): a claim edge lies on the metal edge within it (P10BC-R57)

ORDER = 4                                # S2.10: the thick legs at Order 4 ...
LINEAR = {"Type": "MUMPS", "KSPType": recipe.KSP_TYPE_3D, "Tol": recipe.LINEAR_TOL_3D, "MaxIts": 1000, "EstimatorTol": 1.0,
          "EstimatorMaxIts": 5, "EstimatorMG": False, "MGMaxLevels": 1}  # ... with MUMPS on the whole operator, one multigrid
# level; KSPType the recipe's Krylov wrapper (BS2-R3: FGMRES, was CG; LINEAR_STRUMPACK inherits it); Tol the recipe's
# LINEAR_TOL_3D (MINORS-OWED 219: 1e-12, was 1e-10; LINEAR_STRUMPACK inherits it); EstimatorTol
# 1.0 (P10BC-R76, the USER's decision 2521; was 0.5): the estimator's seconds halve, the owned energies unchanged (9.2e-13);
# EstimatorMG false (P10BC-R80 (3); was true): the estimator's solve without its multigrid saves a further 3 to 4 % of a
# leg's time, the answers within 9.8e-13 (the build-cost lane's checked row)
LINEAR_STRUMPACK = dict(LINEAR, Type="STRUMPACK", ColumnOrdering="PTScotch")   # P10BC-R106 (1), AM-R5: Type changed and the
# explicit ordering added, nothing else of the block (an image without PT-Scotch in STRUMPACK stops at its first
# factorisation, never takes sequential METIS silently: measured, accel-mrs RESULT session 3, 'THE KEYS')


def linear_block(solver):
    """the Solver.Linear block of a 3D leg for the recipe's setting SOLVER (devcut.recipe.LINEAR_SOLVER_3D): a copy."""
    if solver not in recipe.LINEAR_SOLVERS_3D:
        raise ValueError("the 3D legs' solver %r: one of %s" % (solver, ", ".join(recipe.LINEAR_SOLVERS_3D)))
    return dict(LINEAR if solver == "MUMPS" else LINEAR_STRUMPACK)
INTERFACE_LAYERS = {"SA": (0.002, 4.0), "MS": (0.002, 11.45), "MA": (0.002, 10.0)}  # (Thickness um, Permittivity): the stamp
LOSS_TAN = 0.001
SUBSTRATE_PERMITTIVITY, VACUUM_PERMITTIVITY = 11.45, 1.0
REGION_HALF_UM = 1.7     # the owned cell's slab about the claim's plane: holds its sheet, never the facing one (4.7-4.8 um)
OWNERSHIP_QUADRATURE = 8
TYPES = ("SA", "MS", "MA")               # OwnershipGroup 1, 2, 3
SEG_MIN_UM = 1e-9                        # a piece shorter than this is not a row


class ConfigRefused(Exception):
    """a model whose legs cannot be configured as every measured model was: NOT-BUILT (.sub its sub-cause, P10BC-R39)."""

    def __init__(self, sub, why):
        super().__init__("%s: %s" % (sub, why))
        self.sub = sub


def remainder(a, b, C, tol):
    """the parameter intervals of the segment a-b NOT covered by the collinear claim segments C (within tol)."""
    d = b - a
    L = float(np.hypot(*d))
    if L <= tol:
        return []
    u, n = d / L, np.array([-d[1], d[0]]) / L
    cov = []
    for p, q in C:
        if abs((p - a) @ n) <= tol and abs((q - a) @ n) <= tol:
            s0, s1 = sorted(((p - a) @ u, (q - a) @ u))
            if s1 > tol and s0 < L - tol:
                cov.append((max(0.0, s0) / L, min(L, s1) / L))
    out, t = [], 0.0
    for s0, s1 in sorted(cov):
        if s0 * L > t * L + tol:
            out.append((t, s0))
        t = max(t, s1)
    if (1.0 - t) * L > tol:
        out.append((t, 1.0))
    return out


def other_pieces(pset, zc, claim, box, R, tol=MOVE_TOL, clip_planes=()):
    """the last slot (S1): every edge piece of the claim plane's polygons within the cut box grown by R, the parts on the
    claim (within G6b's bar) removed; rows [x0, y0, z, x1, y1, z]. P10BC-R43 (BR-R20's third defect): a piece on a clip
    plane (axis, plane) is the device's wall, not an edge: dropped, so that the member's cell keeps the wedge up to it."""
    x0, y0, x1, y1 = box[0] - R, box[1] - R, box[2] + R, box[3] + R
    C = [(np.array(s[:2]), np.array(s[3:5])) for s in claim]
    out = []
    for pl in pset["Planes"]:
        if abs(float(pl["SurfaceZ"]) - zc) > 1e-6:
            continue
        for q in pl["Polygons"]:
            for ring in [q["Outer"]] + q["Holes"]:
                P = np.asarray(ring, float)
                for a, b in zip(P, np.roll(P, -1, axis=0)):
                    if max(a[0], b[0]) < x0 or min(a[0], b[0]) > x1 or max(a[1], b[1]) < y0 or min(a[1], b[1]) > y1:
                        continue
                    if any(abs(a[ax] - v) <= tol and abs(b[ax] - v) <= tol for ax, v in clip_planes):
                        continue
                    out += [(a + t0 * (b - a), a + t1 * (b - a)) for t0, t1 in remainder(a, b, C, tol)]
    return [[p[0], p[1], zc, q[0], q[1], zc] for p, q in out]


def problem_owned(P, O, M, zc):
    """P10BC-R60 (the page's A owned, members; S1): the problem's owned slot-0 rows and its members' stretches mapped into
    the build frame (x_local = (x_dev - O) M^T, snapped as the cut is): (pieces [[x0, y0, zc, x1, y1, zc]], one a row, a
    repeated or reversed row kept once; {member: plan polyline}); (None, {}) where the problem gives no owned rows (a
    version-1 or test problem: the claim is slot 0)."""
    from .localdev import snap
    to = lambda p: snap((np.asarray(p, float)[..., :2] - np.asarray(O, float)) @ np.asarray(M, float).T)  # noqa: E731
    rows = [r for r in P.get("owned") or [] if int(r[2]) == 0 and int(r[0]) == 1]      # OwnershipGroup 1, in order
    same = lambda r, q: r[5:11] in (q[5:11], q[8:11] + q[5:8])  # noqa: E731  (P10BC-R73: identical or reversed)
    pieces = [[float(v) for v in to(r[5:7])] + [zc] + [float(v) for v in to(r[8:10])] + [zc] for k, r in enumerate(rows)
              if not any(same(r, q) for q in rows[:k])]
    members = {str(m["member"]): to(m["stretch"]) for m in P.get("members") or [] if len(m["stretch"]) >= 2}
    return (pieces or None), members


def seg_dist(P, a, b):
    """the distances of the points P to the segment a-b and their parameters on it (clipped to [0, 1])."""
    d = b - a
    t = np.clip(((P - a) @ d) / max(float(d @ d), 1e-300), 0.0, 1.0)
    return np.linalg.norm(P - (a + t[:, None] * d[None, :]), axis=1), t


def sub_slots(pieces, members, tol):
    """S1 (P10BC-R60; e2e subslot6.py's construction): the owned pieces split at every covered member's mapped end (a vertex
    of its mapped stretch within TOL of a piece and inside it; breakpoints closer than TOL are one); a part belongs to member
    u when its midpoint lies within TOL of u's mapped stretch; the parts of one owner set are ONE sub-slot, the sub-slots in
    the order of their first part. Returns (sub-slots [[row, ...], ...], {member: [sub-slot, ...]})."""
    parts = []
    for s in pieces:
        a, b, L = np.array(s[:2], float), np.array(s[3:5], float), float(np.hypot(s[3] - s[0], s[4] - s[1]))
        ts = sorted({0.0, 1.0} | {float(x) for m in members.values() for x, dd in zip(*reversed(seg_dist(m, a, b)))
                                  if dd < tol and 1e-6 < x < 1.0 - 1e-6})
        keep = [0.0]
        for x in ts[1:-1]:
            if (x - keep[-1]) * L >= tol and (1.0 - x) * L >= tol:
                keep.append(x)
        parts += [(a + t0 * (b - a), a + t1 * (b - a), s[2]) for t0, t1 in zip(keep, keep[1:] + [1.0])]
    own = {u: {k for k, (p, q, _) in enumerate(parts) if min(seg_dist((0.5 * (p + q))[None, :], m[i], m[i + 1])[0][0]
                                                              for i in range(len(m) - 1)) < tol} for u, m in members.items()}
    grp = {}
    for k in range(len(parts)):
        grp.setdefault(tuple(sorted(u for u in own if k in own[u])), []).append(k)
    keys = sorted(grp, key=lambda g: min(grp[g]))
    row = lambda p, q, z: [float(p[0]), float(p[1]), z, float(q[0]), float(q[1]), z]  # noqa: E731
    return [[row(*parts[k]) for k in grp[g]] for g in keys], {u: [i for i, g in enumerate(keys) if u in g] for u in sorted(own)}


def along(a, b, p0, p1):
    """the length of the part of the segment p0-p1 over the extent of a-b that lies within G6b's bar of a-b's line at both
    its ends; 0 when that part is not longer than the bar (a-b longer than the bar)."""
    L = float(np.hypot(*(b - a)))
    u, n = (b - a) / L, np.array([a[1] - b[1], b[0] - a[0]]) / L
    t0, t1 = (p0 - a) @ u, (p1 - a) @ u
    lo, hi = max(min(t0, t1), 0.0), min(max(t0, t1), L)
    if hi - lo > MOVE_TOL and max(abs((p0 + (t - t0) / (t1 - t0) * (p1 - p0) - a) @ n) for t in (lo, hi)) <= MOVE_TOL:
        return hi - lo
    return 0.0


def check_partition(pset, zc, owned, other):
    """P10BC-R57: the slots PARTITION the claim plane's edges, else ConfigRefused OWNERSHIP: no owned length off every edge
    of the plane (remainder within G6b's bar), no last-slot piece ON an owned piece (its part over the owned piece's extent,
    longer than the bar, within the bar of that piece's line at both ends: its exact length along it: devcut.configure.along)
    and (P10BC-R73) no owned length owned twice (two owned pieces of any slots overlapping so, measured alike)."""
    E = [(a, b) for pl in pset["Planes"] if abs(float(pl["SurfaceZ"]) - zc) <= 1e-6 for q in pl["Polygons"]
         for P in [np.asarray(r, float) for r in [q["Outer"]] + q["Holes"]] for a, b in zip(P, np.roll(P, -1, axis=0))]
    S = [(np.array(s[:2], float), np.array(s[3:5], float)) for segs in owned for s in segs]
    S = [(a, b) for a, b in S if float(np.hypot(*(b - a))) > MOVE_TOL]
    off, on, twice = 0.0, 0.0, 0.0
    for i, (a, b) in enumerate(S):
        off += float(np.hypot(*(b - a))) * sum(t1 - t0 for t0, t1 in remainder(a, b, E, MOVE_TOL))
        on += sum(along(a, b, np.array(p[:2], float), np.array(p[3:5], float)) for p in other)
        twice += sum(along(a, b, p0, p1) for p0, p1 in S[i + 1:])
    if off > 0.0 or on > 0.0 or twice > 0.0:
        raise ConfigRefused("OWNERSHIP", "the slots do not partition the plane's edges: %.6g um of the owned slots off "
                            "them, %.6g um of the last slot on an owned piece, %.6g um owned twice" % (off, on, twice))


def write_ownership(path, owned, other, R):
    """THE OWNERSHIP FILE (Palace's OwnershipDataFile, Signature rows only): slots 0..n-1 = the owned sub-slots OWNED (a list
    of segment lists; a window has one), slot n = the other pieces OTHER; the same rows in OwnershipGroup 1, 2, 3 (SA, MS,
    MA); Radius = R. Rows [x0, y0, z, x1, y1, z], one canonical zero. Returns the piece count per slot."""
    rows, n = [], [0] * (len(owned) + 1)
    for g in range(1, len(TYPES) + 1):
        for slot, segs in enumerate(list(owned) + [other]):
            for s in segs:
                if np.hypot(s[3] - s[0], s[4] - s[1]) < SEG_MIN_UM:
                    continue
                rows.append("%d,1,%d,Signature,%.6f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f" % ((g, slot, R) + tuple(float(v) + 0.0 for v in s)))
                n[slot] += g == 1
    with open(path, "w") as f:
        f.write("Group,Conductor,Slot,Role,Radius,X0,Y0,Z0,X1,Y1,Z1\n" + "\n".join(rows) + "\n")
    return n


def present_attributes(mesh_path):
    """the surface attributes a leg's mesh holds (its triangles' tags)."""
    return set(msh2.read(mesh_path).trit.tolist())


def interface_attributes(manifest, have):
    """the leg mesh's interface attributes by Type (the window mesher's names): SA substrate-air and the pockets' faces, MS
    metal-substrate, MA metal-air; its volumes; its wall attributes."""
    att = {k: int(v["attribute"]) for k, v in manifest.items()}
    vols = {k: a for k, a in att.items() if manifest[k]["dimension"] == 3}
    by = {"SA": [a for k, a in att.items() if k == "substrate_air" or k.startswith("pocket_")],
          "MS": [a for k, a in att.items() if k.endswith("_substrate") and k not in vols],
          "MA": [a for k, a in att.items() if k.endswith("_air") and k != "substrate_air"]}
    walls = sorted(att[n] for n in WALL_NAMES if n in att and att[n] in have)
    return {t: [a for a in v if a in have] for t, v in by.items()}, vols, walls


def dielectric_entries(by, walls, box, zc, R, n_slots, ownership):
    """Postprocessing Dielectric: one entry a (Type, slot), the Types the mesh holds, in the owned cell's box slab."""
    reg = {"BoxMin": [box[0], box[1], zc - REGION_HALF_UM], "BoxMax": [box[2], box[3], zc + REGION_HALF_UM]}
    diel = []
    for g, t in enumerate(TYPES, start=1):
        for slot in range(n_slots):
            if by[t]:
                diel.append({"Index": len(diel) + 1, "Type": t, "Attributes": sorted(by[t]), "Thickness": INTERFACE_LAYERS[t][0],
                             "Permittivity": INTERFACE_LAYERS[t][1], "LossTan": LOSS_TAN, "Region": reg,
                             "OwnershipDataFile": ownership, "OwnershipGroup": g, "OwnershipSlot": slot,
                             "OwnershipQuadratureOrder": OWNERSHIP_QUADRATURE, "LocalizeEdgeEnergy": True,
                             "SaveLocalEdgeEnergy": False, "EdgeAttributes": sorted(by["SA"]), "EdgeExcludeAttributes": walls,
                             "EdgeFrameNormal": [0.0, 0.0, 1.0], "EdgeDistances": [R], "EdgeDistanceSmoothing": 0.0})
    return diel


def leg_config(drive, manifest, have, mesh, traces, ownership, box, zc, R, n_slots, cell=None, order=ORDER, solver=None):
    """ONE THICK LEG's Palace configuration (a dict): DRIVE the drive set's record (devcut.drive.make), MANIFEST / HAVE the
    leg mesh's attribute names and the surface attributes it holds; MESH, TRACES (a directory), OWNERSHIP: the paths the run
    reads; BOX, ZC: the owned cell's plan box and plane; N_SLOTS: the ownership file's slots; CELL: the owned slots of the
    cut-cell key (Solver.Electrostatic.CellMatrix on the same ownership file, page 7e's F8; None: no key, version 1); ORDER
    the leg's Solver.Order (ORDER; the check sample's element-order legs: buildlist.ORDER_LEGS, P10BC-R104 (3)); SOLVER the
    legs' linear solver (None: devcut.recipe.LINEAR_SOLVER_3D; the configure step's --solver, P10BC-R146 (4))."""
    by, vols, walls = interface_attributes(manifest, have)
    clips = sorted(a for a in clip.CLIP_ATTR.values() if a in have)   # P10BC-R43: no edge on a clip face (no trace there)
    if not by["SA"]:   # P10BC-R39: no substrate-air surface, no edge source the measured models had: NOT-BUILT
        raise ConfigRefused("NO-SA", "the leg's mesh holds no substrate-air surface (the edges are its perimeter)")
    grp = {g["group"]: sorted(a for a in g["attributes"] if a in have) for g in drive["groups"]}
    C = check_rows(len(drive["groups"]), drive["K"])   # SCH-R49: a check holds at 1 V every lift group it weighs 1
    if C.shape[1] != len(drive["rows"]):
        raise ConfigRefused("ROWS", "the drive set's %d rows against C's %d" % (len(drive["rows"]), C.shape[1]))
    held = {r: [int(r[5:]) for j, r in enumerate(drive["rows"]) if r.startswith("lift-") and C[k, j] == 1.0]
            for k, r in enumerate(("check", "check2"))}
    pp = []
    for i, r in enumerate(["check", "check2"] + drive["rows"], start=1):
        s = {"Index": i, "Attributes": walls, "DataFile": os.path.join(traces, r + ".csv")}
        terms = held[r] if r in held else [int(r[5:])] if r.startswith("lift-") else []
        if terms:
            s["TerminalAttributes"] = sorted(a for g in terms for a in grp[g])
        pp.append(s)
    mats = [{"Attributes": sorted(a for k, a in vols.items() if k.startswith(p)), "Permittivity": e}
            for p, e in (("substrate", SUBSTRATE_PERMITTIVITY), ("vacuum", VACUUM_PERMITTIVITY))]
    cfg = {"Problem": {"Type": "Electrostatic", "Verbose": 2, "Output": "postpro",
                       "OutputFormats": {"Paraview": False, "GridFunction": False}},
           "Model": {"Mesh": mesh, "L0": 1e-06}, "Domains": {"Materials": [m for m in mats if m["Attributes"]]},
           "Boundaries": {"PrescribedPotential": pp,
                          "Postprocessing": {"Dielectric": dielectric_entries(by, sorted(walls + clips), box, zc, R, n_slots,
                                                                              ownership)}},
           "Solver": {"Order": order,
                      "Electrostatic": {"Save": 0, "ResponseMatrix": True, "AggregateResponseMatrix": True,
                                        "BlockSolveSize": recipe.BLOCK_SOLVE_SIZE_3D},   # AC-R2: the block solve
                      "Linear": linear_block(recipe.LINEAR_SOLVER_3D if solver is None else solver)}}
    if grp[0] or clip.CLIP_ATTR["ground"] in clips:   # P10BC-R43: a clip face on the device's ground joins the Ground
        cfg["Boundaries"]["Ground"] = {"Attributes": sorted(grp[0] + [a for a in clips if a == clip.CLIP_ATTR["ground"]])}
    if cell is not None:   # page 7e's F8 (ecell CONTRACT s4): the cell of each owned slot, over every source of the leg
        cfg["Solver"]["Electrostatic"]["CellMatrix"] = {"OwnershipDataFile": ownership, "OwnershipGroup": recipe.CELL_GROUP,
                                                       "OwnedSlots": [int(s) for s in cell]}
    return cfg


def write_json_as_palace_reads(path, cfg):
    """a configuration as the lanes wrote it (json.dump, indent 1, no newline at the end)."""
    with open(path, "w") as f:
        json.dump(cfg, f, indent=1)


def write_legs(mdir, drive, legs, run, out, R, owned=None, members=None, cell_legs=(), solver=None, entry_version=None):
    """THE LEGS OF ONE MODEL: OUT/ownership.csv and OUT/<leg>/config.json for every (leg name, mesh tag) of LEGS, on the drive
    set DRIVE (devcut.drive.make's record) of the cut MDIR (a leg (name, tag, drive, traces) on its own drive set and trace
    directory: the count check's, P10BC-R87). RUN = the paths the run reads: {"mesh": {tag: path}, "traces":
    directory, "ownership": path}. OWNED = the owned sub-slots (segment lists; None: one, the claim), MEMBERS {member: its
    sub-slots} (recorded). CELL_LEGS: the legs that carry the cut-cell key over every owned sub-slot (a version-2 build, page
    7e's F8; recorded as legs.json's 'cell'; none: version 1, no key, no record). The last slot = every other edge piece, the
    owned pieces removed. SOLVER: every leg's linear solver (leg_config; each leg's record names it: 'solver'; and its
    linear-solver tolerance 'tol' and its 'block_solve_size'). Returns the
    record, also written to OUT/legs.json (the entry writer reads the slots and each leg's
    mesh tag from it)."""
    w = os.path.join(mdir, "mesh", "w0000")
    with open(os.path.join(mdir, "row.json")) as f:
        W = json.load(f)["windows"][0]
    with open(os.path.join(w, "facts.json")) as f:
        box = [float(v) for v in json.load(f)["box"]]
    with open(os.path.join(w, "pset-thick.json")) as f:
        pset = json.load(f)
    zc, claim = float(W["z"]), W["claim_segments"]
    owned = owned if owned is not None else [claim]
    os.makedirs(out, exist_ok=True)
    fp, cp = os.path.join(mdir, "frame.json"), ()
    if os.path.exists(fp):   # P10BC-R43: the clip planes of a clipped cut (devcut.cut)
        with open(fp) as f:
            cp = [(s["axis"], s["plane"]) for s in (json.load(f).get("clip") or {"sides": {}})["sides"].values()]
    other = other_pieces(pset, zc, [s for slot in owned for s in slot], box, R, clip_planes=cp)
    try:                                   # P10BC-R57: no ownership file whose slots do not partition the edges
        check_partition(pset, zc, owned, other)
    except ConfigRefused as r:
        with open(os.path.join(out, "legs.json"), "w") as f:
            json.dump({"slots": [], "owned_slots": len(owned), "legs": [], "refused": {"sub": r.sub, "why": str(r)}}, f,
                      indent=1, sort_keys=True)
        raise
    n = write_ownership(os.path.join(out, "ownership.csv"), owned, other, R)
    rec = {"slots": n, "owned_slots": len(owned), "legs": []}
    if entry_version:                      # P10BC-R163 (m4): the version configured and its source (row, option, recipe)
        rec["entry_version"] = dict(entry_version)
    if cell_legs:
        rec["cell"] = {"entry_version": 2, "group": recipe.CELL_GROUP, "legs": sorted(cell_legs), "key_levels": recipe.CELL_KEY_LEVELS}
    if members:
        rec["members"] = {u: members[u] for u in sorted(members)}
    made = []
    try:                                   # every leg's configuration made before any is written (P10BC-R39)
        for leg in legs:   # (name, tag) on DRIVE and run's traces, or (name, tag, its drive set, its traces): the count check
            name, tag = leg[:2]
            dr, tr = leg[2:] or (drive, run["traces"])
            with open(os.path.join(w, "thick-%s.json" % tag)) as f:
                manifest = json.load(f)["attributes"]
            have = present_attributes(os.path.join(w, "thick-%s.msh2" % tag))
            made.append((name, tag, leg_config(dr, manifest, have, run["mesh"][tag], tr, run["ownership"], box, zc, R,
                                               len(n), list(range(len(owned))) if name in cell_legs else None,
                                               buildlist.ORDER_LEGS.get(name, ORDER), solver)))
    except ConfigRefused as r:
        rec["refused"] = {"sub": r.sub, "why": str(r)}
    for name, tag, cfg in made if "refused" not in rec else []:
        os.makedirs(os.path.join(out, name), exist_ok=True)
        write_json_as_palace_reads(os.path.join(out, name, "config.json"), cfg)
        diel = cfg["Boundaries"]["Postprocessing"]["Dielectric"]
        rec["legs"].append({"name": name, "tag": tag, "sources": len(cfg["Boundaries"]["PrescribedPotential"]),
                            "solver": cfg["Solver"]["Linear"]["Type"],   # P10BC-R106 (1): the leg's record names its solver
                            # ... and its tolerance and block size as the configuration writes them (AC2-R10 (m4))
                            "tol": cfg["Solver"]["Linear"]["Tol"],
                            "block_solve_size": cfg["Solver"]["Electrostatic"]["BlockSolveSize"],
                            "entries": [{"index": e["Index"], "type": e["Type"], "slot": e["OwnershipSlot"]} for e in diel]})
        if cfg["Solver"]["Order"] != ORDER:   # P10BC-R104 (3): an element-order leg's Order (absent: ORDER, the records as before)
            rec["legs"][-1]["order"] = cfg["Solver"]["Order"]
    with open(os.path.join(out, "legs.json"), "w") as f:
        json.dump(rec, f, indent=1, sort_keys=True)
    if "refused" in rec:
        raise ConfigRefused(rec["refused"]["sub"], rec["refused"]["why"])
    return rec
