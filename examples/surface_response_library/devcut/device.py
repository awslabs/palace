# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE DEVICE, READ FROM ITS MESH AND ITS CONFIGURATION (design note P10b+c 2.1, choice C1; step 1 READ).

The attribute lists of the device (metal, bump, ports, gap, exterior, substrate, vacuum) come from the device's own Palace
configuration and mesh BY RULE (spec_from_config), never from a file per design. read_device then returns the metal, bump,
port and gap triangles, a CONDUCTOR id per metal triangle (connected pieces of all metal triangles by shared edges: bump
columns join the planes), the ground conductor, the planes (z, facing, substrate extent) and the device's box.
"""
import json

import numpy as np

from . import msh2


def components(tri):
    """Connected pieces of a triangle set by shared edges (vertex ids)."""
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


def spec_from_config(config, m, tol=1e-9):
    """RULE C1 (the lanes' rule, identv2-g20 data/dev/*-spec.json 'note'): metal = the PEC, Ground and Terminal
    attributes and the Ls sheets (an Impedance of Ls > 0 with Rs = Cs = 0: served by PEC models, decision 2398) minus the
    EXTERIOR (an attribute every triangle of which lies on the mesh's bounding box); bump = a metal
    attribute with a triangle that is not horizontal (the columns joining the planes); ports = the LumpedPort attributes;
    gap = the SA Dielectric attributes; vacuum = the materials of permittivity 1, substrate = the others."""
    b, X, tri, trit = config["Boundaries"], m.xyz, m.tri, m.trit
    ls = [z for z in b.get("Impedance", []) if z.get("Ls", 0.0) > 0.0 and z.get("Rs", 0.0) == 0.0 and z.get("Cs", 0.0) == 0.0]
    cand = _attrs([b[k] for k in ("PEC", "Ground") if k in b] + list(b.get("Terminal", [])) + ls)
    lo, hi = X.min(0), X.max(0)
    V = X[tri]
    on_box = np.zeros(len(tri), bool)
    for a in range(3):
        for s in (lo[a], hi[a]):
            on_box |= np.all(np.abs(V[:, :, a] - s) <= tol * max(1.0, float(hi[a] - lo[a])), axis=1)
    flat = np.ptp(V[:, :, 2], axis=1) <= tol * max(1.0, float(hi[2] - lo[2]))
    exterior = [a for a in cand if np.isin(trit, [a]).any() and on_box[trit == a].all()]
    metal = [a for a in cand if a not in exterior and (trit == a).any()]
    mats = config.get("Domains", {}).get("Materials", [])
    eps1 = [m_ for m_ in mats if np.all(np.asarray(m_.get("Permittivity", 1.0), float) == 1.0)]
    return {"metal": metal, "bump": [a for a in metal if not flat[trit == a].all()],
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
    spec = spec_from_config(config, m)
    X, tri, trit = m.xyz, m.tri, m.trit
    metal = np.isin(trit, spec["metal"])
    # conductors on the WHOLE device (a cut must not split a conductor that is joined outside it: choice C4)
    comp = components(tri[metal])
    area = 0.5 * np.linalg.norm(np.cross(X[tri[metal, 1]] - X[tri[metal, 0]], X[tri[metal, 2]] - X[tri[metal, 0]]), axis=1)
    carea = np.bincount(comp, weights=area)
    ground = ground_conductor(carea)
    # planes: z of horizontal metal triangles; facing from the substrate volumes' z extents
    tz = X[tri[metal]][:, :, 2]
    flat = np.ptp(tz, axis=1) < 1e-9
    zs = np.unique(np.round(tz[flat, 0], 6))
    sub = np.isin(m.tett, spec["substrate"])
    planes = []
    for k, z in enumerate(sorted(zs)):
        if np.sum(np.abs(tz[flat, 0] - z) < 1e-6) < 10:
            continue
        below = sub & np.any(np.abs(X[m.tet][:, :, 2] - z) < 1e-6, axis=1)
        zt = X[m.tet[below]][:, :, 2].mean(1) if below.any() else np.array([0.0])
        facing = "up" if np.median(zt) < z else "down"
        st = sub & np.isin(m.tett, np.unique(m.tett[below]))
        zz = X[m.tet[st]][:, :, 2]
        extent = float(z - zz.min()) if facing == "up" else float(zz.max() - z)
        planes.append({"z": float(z), "facing": facing, "substrate_thickness": extent})
    names = {t: n for (d, t), n in m.names.items() if d == 2}
    res = {"X": X, "metal_tri": tri[metal], "metal_attr": trit[metal], "metal_comp": comp,
           "ground_comp": ground, "comp_area": carea, "tet": m.tet, "tett": m.tett}
    for key in ("bump", "ports", "gap", "exterior"):
        s = np.isin(trit, spec[key])
        res[key + "_tri"], res[key + "_attr"] = tri[s], trit[s]
    res["lo"], res["hi"] = X.min(0), X.max(0)
    res["planes_json"] = np.array(json.dumps(planes))
    res["names_json"] = np.array(json.dumps({str(k): v for k, v in names.items()}))
    res["spec_json"] = np.array(json.dumps(spec))
    res["side_bc_json"] = np.array(json.dumps(side_conditions(config, m)))   # P10BC-R43: read by the clip alone
    res["ground_block_json"] = np.array(json.dumps({"pieces": ground_block_pieces(config, trit[metal], comp),
                                                   "rule_piece": ground}))   # information only (P10BC-R36)
    return res
