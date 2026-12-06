# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10b-3 RULE VERTEX-ZONE (lane idv2-p10b3 FIX-NOTE s.4; the rebuild pilot's F-a, ported): where an attempt or a level
fails G7 on its THICK mesh only, its one retry puts a plan size zone at every metal vertex of the cut that turns by more
than recipe.VZONE_MIN_TURN_DEG and is not on the cut's wall: a square of half-width recipe.VZONE_HALF_R x R about the
vertex, of size recipe.VZONE_SIZE_R x R, clipped to the box, in the THICK polygon sets only (pset-thick.vz.json and
pset-plane-*.vz.json beside the sets they extend; the thin set is never touched). G7's target is the point at in-plane
distance R from a claim point; next to a convex vertex it falls in the wedge outside the band's corner, where the
region's triangles come out larger than along a straight run (measured: 1.196 R at a 90-deg vertex, 1.236 R at a
22.5-deg chord node, bar 1.12 R). The parameters and their basis: devcut.recipe."""
import glob
import json
import os

import numpy as np

from . import recipe

WALL_TOL_UM = 1e-6  # a vertex this close to a box wall is the cut's, not the device's (F1's snap, window.SNAP_UM)


def vertex_zones(pset, R):
    """the LocalSizes records of the rule for one polygon set: one per metal polygon vertex (outer rings and holes, of
    every plane of the set) turning by more than VZONE_MIN_TURN_DEG and not on the box wall."""
    (X0, X1), (Y0, Y1) = pset["Box"]["X"], pset["Box"]["Y"]
    h, out = recipe.VZONE_HALF_R * R, []
    for q in pset["Planes"]:
        for poly in q["Polygons"]:
            for ring in [poly["Outer"]] + list(poly.get("Holes") or []):
                P = np.asarray(ring, float)
                P = P[:-1] if len(P) > 1 and np.allclose(P[0], P[-1]) else P
                for k in range(len(P)):
                    u, v, b = P[k] - P[k - 1], P[(k + 1) % len(P)] - P[k], P[k]
                    turn = abs(np.degrees(np.arctan2(u[0] * v[1] - u[1] * v[0], u @ v)))
                    if turn <= recipe.VZONE_MIN_TURN_DEG or min(abs(b[0] - X0), abs(b[0] - X1), abs(b[1] - Y0),
                                                        abs(b[1] - Y1)) < WALL_TOL_UM:
                        continue
                    out.append({"Plane": q["Name"], "Box": [max(X0, b[0] - h), max(Y0, b[1] - h), min(X1, b[0] + h),
                                                            min(Y1, b[1] + h)], "Size": recipe.VZONE_SIZE_R * R, "Vertex": True})
    return out


def thick_only_g7(gates_record):
    """the trigger: the attempt or level failed G7 and nothing else, on its thick mesh only (the thin passes)."""
    g7 = gates_record.get("G7") or {}
    return (gates_record.get("failed") == ["G7"] and not (g7.get("thick") or {}).get("pass", True)
            and bool((g7.get("thin") or {}).get("pass")))


def zoned_path(path):
    """the zoned polygon set beside a thick set: pset-X.json -> pset-X.vz.json."""
    return path[:-len(".json")] + ".vz.json"


def retry_zones(d, tag, R):
    """the rule's trigger for the attempt or level TAG of the cut in D: where its gate record failed G7 alone, on the thick
    mesh alone, the zoned thick sets are written and their zone count returned (0: no vertex qualifies); else 0 and
    nothing written. Called on a G7 the gates wrote: their record absent is a lost file, an OSError (a fault), never 'no
    retry' (P10BC-R169b: a refusal is never proved by a file's absence)."""
    with open(os.path.join(d, "gates-%s.json" % tag)) as f:
        return write_zoned_sets(d, R) if thick_only_g7(json.load(f)) else 0


def write_zoned_sets(d, R):
    """the THICK polygon sets of the cut in D with the zones of the cut's metal (pset-thick.json's planes) added, written
    beside each (*.vz.json): a plane's set (pset-plane-X.json) takes its own plane's zones, as devcut.split_planes gives it
    its own LocalSizes (the other plane there is the bumps' footprints, which the one-mesh set does not zone either);
    returns the zone count (0: no vertex qualifies, and no retry by this rule)."""
    with open(os.path.join(d, "pset-thick.json")) as fh:
        z = vertex_zones(json.load(fh), R)
    for f in sorted(glob.glob(os.path.join(d, "pset-plane-*.json")) + [os.path.join(d, "pset-thick.json")]):
        if f.endswith(".vz.json"):
            continue
        with open(f) as fh:
            p = json.load(fh)
        name = os.path.basename(f)[len("pset-plane-"):-len(".json")] if "pset-plane-" in f else None
        p["LocalSizes"] = list(p.get("LocalSizes", [])) + [q for q in z if name is None or q["Plane"] == name]
        with open(zoned_path(f), "w") as fh:
            json.dump(p, fh, indent=1)
    return len(z)
