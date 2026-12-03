# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10c: THE JUNCTION-GAP CLASS AND ITS RETRY TRIGGER (design note P10b+c 5.1, 5.4; rulings P10BC-R4, R5; SPEC S2.4).
THE CLASS, for K and for the stamp: S2.4's sentence EVALUATED ON THE CUT'S METAL ALONE (two conductors of one plane less
than 0.25 R apart). THE PORT CLAUSE IS WITHDRAWN (ruling P10BC-R41, decision 2493: the builders read no port; the
model-error lane's M7 measured the plain build within three floors of the port clause's on four windows): no lumped port
enters the class, the trigger, K or a record. THE TRIGGER of the gap-graded retry, BOUNDED BY THE CLASS: the model is of
the class, every failed gate is G4, and every ray of every plane whose G4 fails lies in a gap of the class (across two
conductors of its plane less than 0.25 R apart). B8's 1.0-um zone stays the mesher's sizing rule and is not the
trigger."""
import json
import os

import numpy as np
from shapely.geometry import Point, Polygon

from . import msh2

SENTENCE_R = 0.25  # S2.4: two conductors of one plane less than this x R apart
END_UM = 1e-6  # a ray's end lies on a conductor when it is within this of one of the conductor's polygons


def plane_metal(pset):
    """plane name -> {conductor: [Polygon, ...]}: the cut's metal of each plane by conductor (the device's conductor
    labels: a ground the cut severs is one conductor, C4)."""
    out = {}
    for pl in pset["Planes"]:
        by = out.setdefault(pl["Name"], {})
        for q in pl["Polygons"]:
            by.setdefault(q["Conductor"], []).append(Polygon(q["Outer"], q.get("Holes") or []))
    return out


def narrowest_pair(metal):
    """the smallest distance (um) between two conductors of one plane and the pair; (inf, None) with fewer than two."""
    best, pair = float("inf"), None
    labs = sorted(metal)
    for i, a in enumerate(labs):
        for b in labs[i + 1:]:
            d = min(p.distance(q) for p in metal[a] for q in metal[b])
            if d < best:
                best, pair = d, [a, b]
    return best, pair


def junction_gap_class(pset, R):
    """THE CLASS (5.1) of a cut: S2.4's sentence on its metal alone (P10BC-R41); the record with its inputs (per plane the
    narrowest two-conductor distance in um and in R, the pair)."""
    planes = {}
    for name, metal in sorted(plane_metal(pset).items()):
        d, pair = narrowest_pair(metal)
        planes[name] = {"two_conductor_um": d if pair else None, "over_R": d / R if pair else None, "pair": pair}
    sentence = any(p["pair"] is not None and p["two_conductor_um"] < SENTENCE_R * R for p in planes.values())
    return {"class": sentence, "by_sentence": sentence, "sentence_R": SENTENCE_R, "planes": planes}


def conductors_at(metal, pt):
    """the conductors of a plane whose metal lies within END_UM of the point."""
    P = Point(pt)
    return {c for c, polys in metal.items() if any(p.distance(P) <= END_UM for p in polys)}


def class_gap(ray, metal, R):
    """a ray lies in a gap of the class: across two conductors of its plane (METAL: plane_metal's entry) less than
    0.25 R apart."""
    a, b = (conductors_at(metal, e) for e in ray["ends"])
    return ray["width"] < SENTENCE_R * R and len(a) == 1 and len(b) == 1 and a != b


def gapgrade_trigger(g, facts, pset, cls, R):
    """THE TRIGGER (5.4, P10BC-R4) on the base attempt's gate record G: the model is of the class (CLS), every failed gate
    is G4, and every ray of every plane whose G4 fails lies in a gap of the class. G4 is gated per plane by the fewest
    elements over its rays (the facts' rays within 1.5 x the narrowest gap): a failing plane's rays are read as its failing
    rays."""
    if not cls["class"] or list(g["failed"]) != ["G4"]:
        return False
    metal = plane_metal(pset)
    for k, y in enumerate(g["G4"]):
        if y["pass"]:
            continue
        gap = facts["planes"][k]["narrowest"]["gap"]
        rays = gap.get("rays") or [{"width": gap["width"], "ends": gap["ends"]}]
        if not all(class_gap(r, metal.get(y["plane"], {}), R) for r in rays):
            return False
    return True


def gap_counts(d, tag):
    """JG-R15 / the jgap lane's H2, H4: THE RAY-INDEPENDENT COUNT N2 of each B8 gap (the thick polygon set's LocalSizes of one
    plane, gap and size: its boxes together) on the thick mesh TAG of the folder D: the gap's width over the median edge of
    the mesh's horizontal substrate-air triangles whose centroid lies in one of its boxes (None where none does)."""
    with open(os.path.join(d, "pset-thick.json")) as f:
        local = json.load(f).get("LocalSizes", [])
    with open(os.path.join(d, "thick-%s.json" % tag)) as f:
        man = json.load(f)
    m = msh2.read(os.path.join(d, "thick-%s.msh2" % tag))
    sa = [v["attribute"] for k, v in man["attributes"].items() if v["dimension"] == 2 and k.startswith("substrate_air")]
    P = m.xyz[m.tri[np.isin(m.trit, sa)]]
    P = P[np.ptp(P[:, :, 2], axis=1) < 1e-9]
    c, E = P.mean(axis=1), np.linalg.norm(P[:, [1, 2, 0]] - P, axis=2)
    out = {}
    for z in local:
        x0, y0, x1, y1 = z["Box"]
        g = out.setdefault((z["Plane"], z["Gap"], z["Size"]), np.zeros(len(c), bool))
        g |= (c[:, 0] >= x0) & (c[:, 0] <= x1) & (c[:, 1] >= y0) & (c[:, 1] <= y1)
    rows = []
    for (plane, gap, size), inb in sorted(out.items()):
        med = float(np.median(E[inb])) if inb.any() else None
        rows.append({"plane": plane, "gap_um": gap, "size_um": size, "floor_triangles": int(inb.sum()),
                     "median_floor_edge_um": med, "N2": gap / med if med else None})
    return rows
