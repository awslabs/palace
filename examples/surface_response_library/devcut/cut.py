# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CUT OF ONE MODEL PROBLEM (design note P10b+c 3, steps 2-3): the frame (rule F1), the device in that frame, the
claim row in the window builder's form. The device is read once for many problems.

R comes from the problem (choice C2 as ruled, P10BC-R13): the R parts of every cut length scale with it; the micron
constants below stay microns for the profile of record (the 2.68 um in R is gap G-R3, named)."""
import os

import numpy as np

from . import frame
from . import localdev
from .jsonio import write_json

PAD_UM = 2.68                 # MODEL_CUT_R = 3 R + 2.68 um (= 4.41 R at R = 1.9 um) from the claim's box
WALL_MOVES_UM = 1.9           # B2r: at most 19 moves of 0.1 um outward per wall
CLAIM_STEP_UM = 0.1           # the claim's sample points (the window builder's form)


def model_cut_um(R):
    """MODEL_CUT_R in um: the plan margin of the box about the claim (walls >= 3.41 R from every owned cell)."""
    return 3.0 * R + PAD_UM


def claim_row(S, z, reason, label):
    """the window builder's row (id 0) of a claim made of the polylines S (frame coordinates, um) on the plane z."""
    segs = [(np.r_[a, z], np.r_[b, z]) for s in S for a, b in zip(s[:-1], s[1:]) if np.linalg.norm(b - a) > 1e-9]
    pts = np.concatenate([np.linspace(p0, p1, max(2, int(np.ceil(np.linalg.norm(p1 - p0) / CLAIM_STEP_UM)) + 1))
                          for p0, p1 in segs])
    sub = pts[:: max(1, len(pts) // 400)]
    diam = float(np.max(np.linalg.norm(sub[:, None, :2] - sub[None, :, :2], axis=2)))
    ln = float(sum(np.linalg.norm(p1 - p0) for p0, p1 in segs))
    return {"id": 0, "class": "-1", "reason": reason, "junction_region": "False", "claim_len": ln, "claim_diam": diam,
            "content": ln, "z": float(z), "centroid": pts.mean(axis=0).tolist(), "claim_pts": pts.tolist(),
            "claim_bbox": [float(pts[:, 0].min()), float(pts[:, 0].max()), float(pts[:, 1].min()), float(pts[:, 1].max())],
            "station_max": 0.0, "claim_segments": [list(p0) + list(p1) for p0, p1 in segs], "member": label}


def conductor_kinds(loc, ren, P, dev):
    """CONDUCTORS KINDED (note 3.3, C4): every conductor of the cut (its id after rename_conductors) gets its kind, GROUND
    (the device's ground), OWN (the conductors of the problem's slot-0 pieces, 'own'; the ground too when it is own, as
    the problem's piece labels have it) or OTHER, and the sheets it has metal on (0 = the claim's plane z0, 1 = facing).
    A problem whose ground is not the device's is refused."""
    ground = int(dev["ground_comp"])
    if sorted(int(g) for g in P["ground"]) != [ground]:
        raise ValueError("CONDUCTORS: the problem's ground %s is not the device's (%d)" % (P["ground"], ground))
    own = {int(c) for c in np.atleast_1d(P["own"])}
    zt = loc["X"][loc["metal_tri"]][:, :, 2]
    flat = np.ptp(zt, axis=1) < 1e-9           # the sheets (a bump column's triangles are not on a plane)
    out = {}
    for c, r in sorted(ren.items(), key=lambda kv: kv[1]):
        on = flat & (loc["metal_comp"] == r)
        sheets = sorted({0 if abs(zz - float(P["z0"])) < 1e-6 else 1 for zz in zt[on, 0].tolist()})
        kind = "OWN" if c in own else "GROUND" if c == ground else "OTHER"
        out[str(r)] = {"kind": kind, "sheets": sheets, "device_conductor": int(c)}
    return out


def cut_problem(dev, P, d, label):
    """the cut of the problem P (the model-problem dict: kind, R, O, chord, A, B, lab, S, z0) on the Device dev, written to
    the directory d (device.npz, row.json, frame.json); returns the frame record."""
    O, R = np.asarray(P["O"], float), float(P["R"])
    M, finfo = frame.choose_frame(P["A"], P["B"], P["lab"], O, P["chord"], R)
    S = [localdev.snap((np.asarray(s, float) - O) @ M.T) for s in P["S"]]
    g = model_cut_um(R)
    rc = np.sqrt(2.0) * (max(np.linalg.norm(np.asarray(s, float) - O, axis=1).max() for s in P["S"]) + g + WALL_MOVES_UM) + 2.0 * R
    loc, _ = localdev.local_device(dev, O, M, rc)
    ren = localdev.rename_conductors(loc, int(dev["ground_comp"]))
    loc = localdev.finish(dev, loc, rc)
    row = claim_row(S, P["z0"], P["kind"], os.path.basename(label))
    cb = row["claim_bbox"]
    corners = np.array([[x, y] for x in (cb[0] - g - WALL_MOVES_UM, cb[1] + g + WALL_MOVES_UM)
                        for y in (cb[2] - g - WALL_MOVES_UM, cb[3] + g + WALL_MOVES_UM)]) @ M + O
    lo, hi = dev["lo"][:2], dev["hi"][:2]
    inside = bool(np.all((corners >= lo) & (corners <= hi)))
    os.makedirs(d, exist_ok=True)
    np.savez(os.path.join(d, "device.npz"), **loc)
    write_json(os.path.join(d, "row.json"), {"source": label, "windows": [row]})
    write_json(os.path.join(d, "kinds.json"), {"conductors": conductor_kinds(loc, ren, P, dev)}, indent=1)
    rec = dict(problem=label, O=O.tolist(), M=M.tolist(), frame=finfo, rc_um=float(rc), conductors=len(ren),
               device_vertices=int(len(loc["X"])), cut_inside_device=inside, R_um=R, pad_um=PAD_UM)
    write_json(os.path.join(d, "frame.json"), rec, indent=1)
    return rec

