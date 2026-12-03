# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""ONE PLAN MESH PER PLANE (the builders' fix 1): the per-plane polygon sets of a two-plane window.

For plane k the derived set keeps plane k's polygons, its ports and its cavities; the OTHER plane keeps no metal except one
pad per bump (the bump's own footprint, so the pad adds no plan curve: every plane's plan holds the bump footprints anyway,
and the mesher needs a bump to stand on metal of both planes). The terminals are the labels present in the derived set,
in the original order. Nothing else changes (box, process, planes' z, substrates, vacuum, matching radius).
A window with a plane WITHOUT AN EDGE in the box (bare, or metal over the whole box) is not split: its one plan mesh holds only the other
plane's edges (and the bumps), and a per-plane mesh of the bare plane would hold no metal edge at all."""
import copy


def has_edges(plane, box, tol=1e-7):
    """whether a plane's metal has an edge inside the box (a segment not lying on a box wall)."""
    (x0, x1), (y0, y1) = box["X"], box["Y"]
    for q in plane["Polygons"]:
        for ring in [q["Outer"]] + list(q.get("Holes", [])):
            for a, b in zip(ring, ring[1:] + ring[:1]):
                on = any(abs(a[i] - v) < tol and abs(b[i] - v) < tol for i, v in ((0, x0), (0, x1), (1, y0), (1, y1)))
                if not on:
                    return True
    return False


def plane_sets(pset):
    """[(plane name, derived polygon set)] for a two-plane set; [] for a one-plane set."""
    planes = pset["Planes"]
    if len(planes) != 2 or not all(has_edges(pl, pset["Box"]) for pl in planes):
        return []  # one plane, or a plane without an edge in the box (bare, or metal over the whole box): one plan mesh
        #            holds only one plane's edges already (mesher-v5's bare plane)
    out = []
    for k, keep in enumerate(planes):
        d = copy.deepcopy(pset)
        d.pop("GroundAlias", None)  # the builder's B5 record of the WINDOW's alias: not this set's
        other = d["Planes"][1 - k]
        other["Polygons"] = [{"Conductor": b.get("Conductor", "ground"), "Outer": b["Footprint"], "Holes": []}
                             for b in pset.get("Bumps", [])]
        d["Ports"] = [p for p in pset.get("Ports", []) if p.get("Plane") == keep["Name"]]
        d["Cavities"] = [c for c in pset.get("Cavities", []) if c.get("Plane") == keep["Name"]]
        d["LocalSizes"] = [z for z in pset.get("LocalSizes", []) if z.get("Plane") == keep["Name"]]  # B8 (round 3)
        d["DieFootprint"] = [e for e in pset.get("DieFootprint", []) if e["Plane"] == keep["Name"]]  # B13: its own die
        for key in ("Ports", "Cavities", "LocalSizes", "DieFootprint"):
            if not d[key]:
                del d[key]
        labels = {q["Conductor"] for pl in d["Planes"] for q in pl["Polygons"]}
        if "ground" not in labels:  # the mesher needs a ground: the largest conductor of this set stands for it here,
            from shapely.geometry import Polygon  # and the join maps its faces back to its own name (PlaneGroundAlias)
            area = {}
            for pl in d["Planes"]:
                for q in pl["Polygons"]:
                    area[q["Conductor"]] = area.get(q["Conductor"], 0.0) + Polygon(q["Outer"], q.get("Holes", [])).area
            alias = max(area, key=area.get)
            for pl in d["Planes"]:
                for q in pl["Polygons"]:
                    if q["Conductor"] == alias:
                        q["Conductor"] = "ground"
            for b in d.get("Bumps", []):
                if b.get("Conductor", "ground") == alias:
                    b["Conductor"] = "ground"
            d["PlaneGroundAlias"] = alias
            labels = {q["Conductor"] for pl in d["Planes"] for q in pl["Polygons"]}
        labels -= {"ground"}
        order = pset.get("Terminals", sorted(labels))
        d["Terminals"] = [t for t in order if t in labels] + sorted(labels - set(order))
        d["Name"] = "%s-plane-%s" % (pset.get("Name", "window"), keep["Name"])
        out.append((keep["Name"], d))
    return out
