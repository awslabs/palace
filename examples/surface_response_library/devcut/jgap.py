# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10c: THE JUNCTION-GAP CLASS AND ITS RETRY TRIGGER (design note P10b+c 5.1, 5.4; rulings P10BC-R4, R5; SPEC S2.4).
THE CLASS, for K and for the stamp: S2.4's sentence EVALUATED ON THE CUT (two conductors of one plane less than 0.25 R
apart) OR A LUMPED PORT'S SQUARE INSIDE THE CUT, whatever the port's R, L or C (ruling P10BC-R23: the model draws no port,
rule F2, and a port's electrical kind is the run's configuration, not the geometry; the device's LumpedPort squares,
records only under F2: the cut's facts 'port_squares'). THE TRIGGER of the gap-graded retry, BOUNDED BY THE CLASS: the
model is of the class, every failed gate is G4, and every ray of every plane whose G4 fails lies in a gap of the class
(across two conductors of its plane less than 0.25 R apart, or inside a lumped port's square). B8's 1.0-um zone stays the
mesher's sizing rule and is not the trigger. The builders' port_gap_only (bld-cut tools/bldcut/v3/batch.py l.37-51) is
the port clause alone."""
from shapely.geometry import LineString, Point, Polygon

SENTENCE_R = 0.25  # S2.4: two conductors of one plane less than this x R apart
PORT_GROW_UM = 1e-6  # a ray lies inside a port square when its midpoint lies in the square grown by this (port_gap_only's)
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


def junction_gap_class(pset, squares, R):
    """THE CLASS (5.1) of a cut: S2.4's sentence on its metal OR a lumped port's square inside it, of any R, L or C
    (SQUARES: the facts' port_squares); the record with its inputs (per plane the narrowest two-conductor distance in um
    and in R, the pair; the number of port squares)."""
    planes = {}
    for name, metal in sorted(plane_metal(pset).items()):
        d, pair = narrowest_pair(metal)
        planes[name] = {"two_conductor_um": d if pair else None, "over_R": d / R if pair else None, "pair": pair}
    sentence = any(p["pair"] is not None and p["two_conductor_um"] < SENTENCE_R * R for p in planes.values())
    return {"class": bool(sentence or squares), "by_sentence": sentence, "by_port": bool(squares),
            "port_squares": len(squares), "sentence_R": SENTENCE_R, "planes": planes}


def conductors_at(metal, pt):
    """the conductors of a plane whose metal lies within END_UM of the point."""
    P = Point(pt)
    return {c for c, polys in metal.items() if any(p.distance(P) <= END_UM for p in polys)}


def class_gap(ray, metal, ports, R):
    """a ray lies in a gap of the class: inside a lumped port's square (PORTS: the squares grown by PORT_GROW_UM), or
    across two conductors of its plane (METAL: plane_metal's entry) less than 0.25 R apart."""
    if any(P.contains(LineString(ray["ends"]).centroid) for P in ports):
        return True
    a, b = (conductors_at(metal, e) for e in ray["ends"])
    return ray["width"] < SENTENCE_R * R and len(a) == 1 and len(b) == 1 and a != b


def gapgrade_trigger(g, facts, pset, squares, cls, R):
    """THE TRIGGER (5.4, P10BC-R4) on the base attempt's gate record G: the model is of the class (CLS), every failed gate
    is G4, and every ray of every plane whose G4 fails lies in a gap of the class. G4 is gated per plane by the fewest
    elements over its rays (the facts' rays within 1.5 x the narrowest gap): a failing plane's rays are read as its failing
    rays, as port_gap_only reads them."""
    if not cls["class"] or list(g["failed"]) != ["G4"]:
        return False
    metal = plane_metal(pset)
    ports = [Polygon(q).buffer(PORT_GROW_UM) for q in squares]
    for k, y in enumerate(g["G4"]):
        if y["pass"]:
            continue
        gap = facts["planes"][k]["narrowest"]["gap"]
        rays = gap.get("rays") or [{"width": gap["width"], "ends": gap["ends"]}]
        if not all(class_gap(r, metal.get(y["plane"], {}), ports, R) for r in rays):
            return False
    return True
