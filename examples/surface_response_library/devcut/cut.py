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
OWN_PROBE_R = 1e-3            # P10BC-R25: an own piece's metal is probed this far (R) on its left: far below any gap (0.06 R)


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


def own_conductors(loc, P, O, M):
    """the conductors (loc's ids) of the sheet-0 metal just left of each of the problem's sheet-0 SERVED and OWN pieces
    (labels 4 x sheet + kind: 0 and 1; a piece has its metal on its left in the device's plan), one list a piece."""
    X, T, C = loc["X"], loc["metal_tri"], loc["metal_comp"]
    zt = X[T][:, :, 2]
    on = (np.ptp(zt, axis=1) < 1e-9) & (np.abs(zt[:, 0] - float(P["z0"])) < 1e-6)
    tri, comp = X[T[on]][:, :, :2], C[on]
    a = np.asarray(P["A"], float)[:, :2][np.isin(np.asarray(P["lab"]), (0, 1))]
    b = np.asarray(P["B"], float)[:, :2][np.isin(np.asarray(P["lab"]), (0, 1))]
    a, b = a[np.linalg.norm(b - a, axis=1) > 1e-9], b[np.linalg.norm(b - a, axis=1) > 1e-9]
    t = (b - a) / np.linalg.norm(b - a, axis=1)[:, None]
    p = (0.5 * (a + b) + OWN_PROBE_R * float(P["R"]) * np.c_[-t[:, 1], t[:, 0]] - O) @ np.asarray(M, float).T
    out = []
    for q in p:
        v = tri - q
        c = [v[:, i, 0] * v[:, (i + 1) % 3, 1] - v[:, i, 1] * v[:, (i + 1) % 3, 0] for i in range(3)]
        hit = ((c[0] >= 0) & (c[1] >= 0) & (c[2] >= 0)) | ((c[0] <= 0) & (c[1] <= 0) & (c[2] <= 0))
        out.append(sorted(set(comp[hit].tolist())))
    return out


def conductor_kinds(loc, ren, P, dev, O, M):
    """CONDUCTORS KINDED (note 3.3, C4; ruling P10BC-R25): every conductor of the cut (its id after rename_conductors) gets
    its kind, GROUND (the device's ground), OWN (the device's metal under the problem's own pieces, own_conductors; the
    ground too when it is own) or OTHER, and the sheets it has metal on (0 = the claim's plane z0, 1 = facing). Returns
    (the kinds, the refusal or None): a problem whose ground is not the device's, or whose own conductors are not the
    device's metal under its own pieces (a piece on no metal or on two; none in the cut), is refused 'CONDUCTORS: ...',
    which the build makes a NUMBER (devcut.build)."""
    ground, back = int(dev["ground_comp"]), {r: c for c, r in ren.items()}
    under = own_conductors(loc, P, O, M)
    own = {back[r] for g in under for r in g}
    want = {int(c) for c in np.atleast_1d(P["own"])}
    refused = None
    if sorted(int(g) for g in P["ground"]) != [ground]:
        refused = "CONDUCTORS: the problem's ground %s is not the device's (%d)" % (P["ground"], ground)
    elif not under or any(len(g) != 1 for g in under) or own != want:
        refused = "CONDUCTORS: the device's metal under the problem's %d own pieces is %s (%d on no metal), its own is %s" % (
            len(under), sorted(own), sum(not g for g in under), sorted(want))
    zt = loc["X"][loc["metal_tri"]][:, :, 2]
    flat = np.ptp(zt, axis=1) < 1e-9           # the sheets (a bump column's triangles are not on a plane)
    out = {}
    for c, r in sorted(ren.items(), key=lambda kv: kv[1]):
        on = flat & (loc["metal_comp"] == r)
        sheets = sorted({0 if abs(zz - float(P["z0"])) < 1e-6 else 1 for zz in zt[on, 0].tolist()})
        kind = "OWN" if c in own else "GROUND" if c == ground else "OTHER"
        out[str(r)] = {"kind": kind, "sheets": sheets, "device_conductor": int(c)}
    return out, refused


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
    kinds, refused = conductor_kinds(loc, ren, P, dev, O, M)
    write_json(os.path.join(d, "kinds.json"), dict({"conductors": kinds}, **({"refused": refused} if refused else {})), indent=1)
    rec = dict(problem=label, O=O.tolist(), M=M.tolist(), frame=finfo, rc_um=float(rc), conductors=len(ren),
               device_vertices=int(len(loc["X"])), cut_inside_device=inside, R_um=R, pad_um=PAD_UM)
    write_json(os.path.join(d, "frame.json"), rec, indent=1)
    return rec

