# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE DEVICE, READ FROM ITS MESH AND ITS CONFIGURATION (design note P10b+c 2.1, choice C1; step 1 READ).

The attribute lists of the device (metal, bump, ports, gap, exterior, substrate, vacuum) come from the device's own Palace
configuration and mesh BY RULE (spec_from_config; the metal by the product's one table, boundary_materials and device_metal:
P10BC-R44, R118), never from a file per design. read_device then returns the metal, bump, port and gap triangles, a
CONDUCTOR id per metal triangle (components of all metal-kind triangles by shared edges, the exterior included: bump
columns join the planes), the ground conductor, the planes (z, facing, substrate extent), the free-standing metal planes
(z, triangles, area: a level of flat metal that no substrate volume touches; only where one exists) and the device's box.
"""
import json

import numpy as np

from . import msh2


def components(tri):
    """Connected pieces of a triangle set by shared edges (vertex ids): THE ONE RULE OF A CONDUCTOR'S IDENTITY in the
    builders (P10BC-R118: a connected metal piece is one conductor whatever labels it carries); labels in the order of
    each piece's first triangle."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = len(tri)
    E = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(n), 3)
    order = np.lexsort((E[:, 1], E[:, 0]))
    E, owner = E[order], owner[order]
    same = np.all(E[1:] == E[:-1], axis=1)
    a, b = owner[:-1][same], owner[1:][same]
    g = coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    return connected_components(g, directed=False)[1]


def _attrs(entries):
    """the attributes of a configuration block: a dict with Attributes, or a list of them (with their Elements)."""
    out = []
    for e in entries if isinstance(entries, list) else [entries]:
        out += list(e.get("Attributes", []))
        for el in e.get("Elements", []):
            out += list(el.get("Attributes", []))
    return sorted({int(a) for a in out})


MU0 = 1.25663706127e-6  # Palace's electromagnetics::mu0_ (H / m): a Superconductor's equivalent Ls in a refusal's words


def _entries(b, key):
    """the entries of block key of a Boundaries dict as a list (a dict is one entry); Terminal and PrescribedPotential in
    the order of their Index (Palace's maps)."""
    v = b.get(key, [])
    v = v if isinstance(v, list) else [v]
    return sorted(v, key=lambda e: e.get("Index", 0)) if key in ("Terminal", "PrescribedPotential") else v


def _mark(out, attributes, cls, law, word):
    """one row of THE ONE TABLE (the product's Mark): a REFUSED class is never overwritten and overrides a METAL one
    (W-c1-3); a METAL word replaces NONE only."""
    for a in attributes:
        m = out.setdefault(int(a), {"class": "NONE", "law": "PEC", "ls": 0.0, "word": "", "refusal": ""})
        if m["class"] != "REFUSED" and (cls == "REFUSED" or m["class"] == "NONE"):
            m.update({"class": cls, "law": law, "word": word})


def _applied_other_words(b):
    """P3B-R28: per attribute every word the solve applies that the table does not read as metal, each once, in the
    product's order of kinds (AppliedOtherWords: the first names the class of a magnetostatic-only listing beside it)."""
    out = {}
    for word, keys in (("PMC", ("PMC", "ZeroCharge")), ("WavePortPEC", ("WavePortPEC",)), ("Absorbing", ("Absorbing",)),
                       ("LumpedPort", ("LumpedPort",)), ("WavePort", ("WavePort",)), ("FloquetPort", ("FloquetPort",)),
                       ("SurfaceCurrent", ("SurfaceCurrent",))):
        for a in _attrs([e for k in keys for e in _entries(b, k)]):
            out.setdefault(a, []).append(word)
    periodic = [a for p in (b.get("Periodic") or {}).get("BoundaryPairs", [])
                for a in p.get("DonorAttributes", []) + p.get("ReceiverAttributes", [])]
    for a in sorted({int(a) for a in periodic}):
        out.setdefault(a, []).append("Periodic")
    return out


def _superconductor_ls(s, L0):
    """a Superconductor's equivalent sheet inductance in SI (H / sq), for a refusal's words only: its KineticInductance,
    else mu0 lambda coth(d / lambda) with lambda = PenetrationDepth L0 (m); 0 when neither is given."""
    if s.get("KineticInductance", 0.0) > 0.0:
        return float(s["KineticInductance"])
    lam, d = s.get("PenetrationDepth", 0.0), s.get("Thickness", 0.0)
    return MU0 * lam * L0 / np.tanh(d / lam) if lam > 0.0 and d > 0.0 else 0.0


def _magnetostatic_only(out, attributes, word, ls, other):
    """P3B-R26, R28 (the product's MarkMagnetostaticOnly; its printed notes are not kept here): an attribute listed ONLY
    under a boundary Palace applies in magnetostatic runs only (Superconductor, FluxLoop) is REFUSED; listed beside a word
    of the table it reads as that word; beside an applied word the table does not read as metal, as that word (NONE)."""
    for a in (int(a) for a in attributes):
        alone = a not in out
        m = out.setdefault(a, {"class": "NONE", "law": "PEC", "ls": 0.0, "word": "", "refusal": ""})
        if alone and a not in other:
            m.update({"class": "REFUSED", "word": word, "refusal": (
                "identification v2: a %s boundary on attribute %d is outside v1: Palace applies this boundary in "
                "magnetostatic runs only: declare an Impedance with Ls = %s H/sq or a perfect conductor"
                % (word, a, "%.6e" % ls if ls > 0.0 else "<its sheet inductance>"))})
        elif alone:
            m["word"] = other[a][0]


def boundary_materials(config):
    """THE ONE TABLE (P10BC-R44, R118; the product's ReadBoundaryMaterials, design note P3b 5.1 (i), (iv)): per boundary
    attribute its class METAL / REFUSED / NONE, law PEC / LS_SHEET, ls (H / sq), the deciding word and a refusal's words.
    METAL: PEC (Ground), Terminal, PrescribedPotential (Attributes and TerminalAttributes), an Ls sheet (Impedance with
    Ls > 0, Rs = Cs = 0). REFUSED: any other Impedance, Conductivity, RationalImpedance; a Superconductor or FluxLoop
    listing as _magnetostatic_only says. NONE: every other word, WavePortPEC among them (P3B-R17). An attribute absent
    from the dict is NONE."""
    b, out = config.get("Boundaries", {}), {}
    _mark(out, _attrs([e for k in ("PEC", "Ground") for e in _entries(b, k)]), "METAL", "PEC", "PEC")
    for e in _entries(b, "Terminal"):
        _mark(out, e.get("Attributes", []), "METAL", "PEC", "Terminal")
    for e in _entries(b, "PrescribedPotential"):
        _mark(out, e.get("Attributes", []) + e.get("TerminalAttributes", []), "METAL", "PEC", "PrescribedPotential")
    for z in _entries(b, "Impedance"):
        sheet = z.get("Ls", 0.0) > 0.0 and z.get("Rs", 0.0) == 0.0 and z.get("Cs", 0.0) == 0.0
        _mark(out, z.get("Attributes", []), "METAL" if sheet else "REFUSED", "LS_SHEET" if sheet else "PEC", "Impedance")
    for k in ("Conductivity", "RationalImpedance"):
        for e in _entries(b, k):
            _mark(out, e.get("Attributes", []), "REFUSED", "PEC", k)
    for a, m in out.items():
        sheet = m["class"] == "METAL" and m["law"] == "LS_SHEET"
        m["ls"] = next(float(z["Ls"]) for z in _entries(b, "Impedance") if a in z.get("Attributes", [])) if sheet else 0.0
        if m["class"] == "REFUSED":
            m["refusal"] = ("identification v2: a %s boundary on attribute %d is outside v1 (perfect conductors and Ls "
                            "sheets)" % (m["word"], a))
    other, L0 = _applied_other_words(b), float(config.get("Model", {}).get("L0", 1e-6))
    for s in _entries(b, "Superconductor"):
        _magnetostatic_only(out, s.get("Attributes", []), "Superconductor", _superconductor_ls(s, L0), other)
    for f in _entries(b, "FluxLoop"):
        _magnetostatic_only(out, f.get("FilmAttributes", []), "FluxLoop", 0.0, other)
        _magnetostatic_only(out, f.get("HoleAttributes", []), "FluxLoop", 0.0, other)
    return out


def device_metal(config, m, tol=1e-9):
    """THE DEVICE'S METAL (the product's BuildDeviceMetal, note P3b 5.1-5.2; P10BC-R44, R118), per triangle of the
    msh2.Mesh m: KIND (its attribute METAL in boundary_materials), EXTERIOR (a metal-kind face whose three vertices lie
    within tol max(1, extent) of one plane of the mesh's bounding box: a set of faces, not of attributes) and CHAIN (metal
    kind, not exterior: the metal the cut reads). THE CONDUCTORS are device.components of ALL metal-kind faces, THE
    EXTERIOR INCLUDED (an enclosure and every film touching it: one conductor), chain faces first (a conductor of exterior
    faces only, ALONE, is labelled after every conductor holding chain metal). A face of a REFUSED attribute off the box
    is refused by name (ValueError 'METAL: REFUSED: <the product's words>'); on the box it is no metal and no stop."""
    mat = boundary_materials(config)
    X, tri, trit = m.xyz, m.tri, m.trit
    lo, hi, V = X.min(0), X.max(0), X[tri]
    on_box = np.zeros(len(tri), bool)
    for a in range(3):
        for s in (lo[a], hi[a]):
            on_box |= np.all(np.abs(V[:, :, a] - s) <= tol * max(1.0, float(hi[a] - lo[a])), axis=1)
    off = np.flatnonzero(np.isin(trit, [a for a, v in mat.items() if v["class"] == "REFUSED"]) & ~on_box)
    if len(off):
        raise ValueError("METAL: REFUSED: " + mat[int(trit[off[0]])]["refusal"])
    kind = np.isin(trit, [a for a, v in mat.items() if v["class"] == "METAL"])
    chain, exterior = kind & ~on_box, kind & on_box
    lab = components(np.concatenate([tri[chain], tri[exterior]]))
    return {"materials": mat, "chain": chain, "exterior": exterior, "on_box": on_box,
            "chain_comp": lab[:int(chain.sum())], "exterior_comp": lab[int(chain.sum()):]}


def spec_from_config(config, m, tol=1e-9, dm=None):
    """RULE C1 AS THE PRODUCT'S METAL (P10BC-R44, R118: device_metal; DM its dict where the caller has it): metal = the
    attributes holding CHAIN metal (metal-kind faces off the box), exterior = those holding EXTERIOR faces; bump = a metal
    attribute with a chain triangle that is not horizontal (the columns joining the planes); ports = the LumpedPort
    attributes; gap = the SA Dielectric attributes; vacuum = the materials of permittivity 1, substrate = the others."""
    b, X, tri, trit = config["Boundaries"], m.xyz, m.tri, m.trit
    dm = device_metal(config, m, tol) if dm is None else dm
    lo, hi = X.min(0), X.max(0)
    flat = np.ptp(X[tri][:, :, 2], axis=1) <= tol * max(1.0, float(hi[2] - lo[2]))
    exterior = sorted(int(a) for a in np.unique(trit[dm["exterior"]]))
    metal = sorted(int(a) for a in np.unique(trit[dm["chain"]]))
    mats = config.get("Domains", {}).get("Materials", [])
    eps1 = [m_ for m_ in mats if np.all(np.asarray(m_.get("Permittivity", 1.0), float) == 1.0)]
    return {"metal": metal, "bump": [a for a in metal if not flat[dm["chain"] & (trit == a)].all()],
            "ports": _attrs(b.get("LumpedPort", [])), "exterior": exterior,
            "gap": _attrs([d for d in b.get("Postprocessing", {}).get("Dielectric", []) if d.get("Type") == "SA"]),
            "substrate": _attrs([m_ for m_ in mats if m_ not in eps1]), "vacuum": _attrs(eps1), "mesh_sha256": m.sha256}


AREA_TIE_REL = 1e-9  # the two largest metal pieces' areas closer than this (relative): a tie, refused by name (P10BC-R36)


def side_conditions(config, m, tol=1e-9):
    """P10BC-R43 (a cut leaving the device is clipped at its plan box): the device's OWN condition on each side x0, x1, y0,
    y1 of that box = the kinds of the boundary triangles lying on its plane: 'natural' (named by no boundary condition, or
    by PMC / ZeroCharge: Palace's homogeneous Neumann), 'ground' (PEC / Ground: a perfect electric wall at 0 V),
    'other:<attribute>' (any other condition); a side with no triangle has no kind (the clip refuses it)."""
    b = config["Boundaries"]
    blocks = {k: v for k, v in b.items() if k != "Postprocessing" and isinstance(v, (dict, list))}
    ground = set(_attrs([blocks[k] for k in ("PEC", "Ground") if k in blocks]))
    natural = set(_attrs([blocks[k] for k in ("PMC", "ZeroCharge") if k in blocks]))
    named = {a for v in blocks.values() for a in _attrs(v)}
    X, V = m.xyz, m.xyz[m.tri]
    lo, hi, out = X.min(0), X.max(0), {}
    for name, a, s in (("x0", 0, lo[0]), ("x1", 0, hi[0]), ("y0", 1, lo[1]), ("y1", 1, hi[1])):
        on = np.all(np.abs(V[:, :, a] - s) <= tol * max(1.0, float(hi[a] - lo[a])), axis=1)
        out[name] = sorted({"ground" if t in ground else "natural" if t in natural or t not in named else "other:%d" % t
                            for t in np.unique(m.trit[on]).tolist()})
    return out


def ground_conductor(carea):
    """THE REFERENCE METAL (note 2.1 as ruled by P10BC-R36): the device's largest connected metal piece by area (bump
    columns join the planes: one piece), ONE RULE FOR EVERY CONFIGURATION (the Ground block is not an input: a model must
    not depend on how a run is configured); the two largest within AREA_TIE_REL of each other: refused (GROUND-TIE)."""
    a = np.asarray(carea, float)
    o = np.argsort(-a, kind="stable")
    if len(o) > 1 and a[o[1]] >= a[o[0]] * (1.0 - AREA_TIE_REL):
        raise ValueError("CONDUCTORS: GROUND-TIE: the two largest metal pieces %d, %d have areas %r, %r um2"
                         % (o[0], o[1], a[o[0]], a[o[1]]))
    return int(o[0])


def ground_block_pieces(config, metal_attr, comp):
    """INFORMATION (P10BC-R36): the metal pieces holding the configuration's Ground attributes (none without the block)."""
    b = config["Boundaries"]
    return sorted(np.unique(comp[np.isin(metal_attr, _attrs(b["Ground"]) if "Ground" in b else [])]).tolist())


def read_device(mesh, config):
    """the device of the mesh (a path or an msh2.Mesh) and its Palace configuration (a dict): the dict of arrays the cut
    reads (localdev.Device takes it as it is)."""
    m = msh2.read(mesh) if isinstance(mesh, str) else mesh
    dm = device_metal(config, m)
    spec = spec_from_config(config, m, dm=dm)
    X, tri, trit = m.xyz, m.tri, m.trit
    metal = dm["chain"]
    # conductors on the WHOLE device (a cut must not split a conductor that is joined outside it: choice C4), THE EXTERIOR
    # INCLUDED (device_metal, P10BC-R118); comp_area = each conductor's CHAIN-metal area (an exterior-only one has none)
    comp = dm["chain_comp"]
    n_conductors = int(max(comp.max(initial=-1), dm["exterior_comp"].max(initial=-1))) + 1
    area = 0.5 * np.linalg.norm(np.cross(X[tri[metal, 1]] - X[tri[metal, 0]], X[tri[metal, 2]] - X[tri[metal, 0]]), axis=1)
    carea = np.bincount(comp, weights=area, minlength=n_conductors)
    ground = ground_conductor(carea)
    # planes: z of horizontal metal triangles; facing from the substrate volumes' z extents. A level whose own flat metal
    # triangles have no vertex in a substrate tet is a FREE-STANDING metal plane (an air bridge's top: vacuum on both
    # sides): it has no facing and no substrate extent, so it is recorded apart (free_planes_json, at any count of
    # triangles) and is not one of the planes
    tz = X[tri[metal]][:, :, 2]
    flat = np.ptp(tz, axis=1) < 1e-9
    zs = np.unique(np.round(tz[flat, 0], 6))
    sub = np.isin(m.tett, spec["substrate"])
    planes, free = [], []
    for k, z in enumerate(sorted(zs)):
        on = flat & (np.abs(tz[:, 0] - z) < 1e-6)
        mine = np.zeros(len(X), bool)
        mine[tri[metal][on].ravel()] = True   # the vertices of the level's own flat metal triangles
        if not mine[m.tet[sub]].any():
            free.append({"z": float(z), "triangles": int(on.sum()), "area_um2": float(area[on].sum())})
            continue
        if on.sum() < 10:
            continue
        below = sub & np.any(np.abs(X[m.tet][:, :, 2] - z) < 1e-6, axis=1)
        zt = X[m.tet[below]][:, :, 2].mean(1)
        facing = "up" if np.median(zt) < z else "down"
        st = sub & np.isin(m.tett, np.unique(m.tett[below]))
        zz = X[m.tet[st]][:, :, 2]
        extent = float(z - zz.min()) if facing == "up" else float(zz.max() - z)
        planes.append({"z": float(z), "facing": facing, "substrate_thickness": extent})
    names = {t: n for (d, t), n in m.names.items() if d == 2}
    res = {"X": X, "metal_tri": tri[metal], "metal_attr": trit[metal], "metal_comp": comp,
           "ground_comp": ground, "comp_area": carea, "tet": m.tet, "tett": m.tett}
    sel = {"bump": np.isin(trit, spec["bump"]) & metal, "exterior": dm["exterior"]}   # the bumps' chain faces; the faces
    for key in ("bump", "ports", "gap", "exterior"):
        s = sel[key] if key in sel else np.isin(trit, spec[key])
        res[key + "_tri"], res[key + "_attr"] = tri[s], trit[s]
    res["lo"], res["hi"] = X.min(0), X.max(0)
    res["planes_json"] = np.array(json.dumps(planes))
    if free:   # written only where one exists: a device without a free-standing plane is read as before
        res["free_planes_json"] = np.array(json.dumps(free))
    res["names_json"] = np.array(json.dumps({str(k): v for k, v in names.items()}))
    res["spec_json"] = np.array(json.dumps(spec))
    res["side_bc_json"] = np.array(json.dumps(side_conditions(config, m)))   # P10BC-R43: read by the clip alone
    res["ground_block_json"] = np.array(json.dumps({"pieces": ground_block_pieces(config, trit[metal], comp),
                                                   "rule_piece": ground}))   # information only (P10BC-R36)
    return res
