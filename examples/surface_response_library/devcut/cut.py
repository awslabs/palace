# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CUT OF ONE MODEL PROBLEM (design note P10b+c 3, steps 2-3): the frame (rule F1), the device in that frame, the
claim row in the window builder's form. The device is read once for many problems.

R comes from the problem (choice C2 as ruled, P10BC-R13): the R parts of every cut length scale with it; the micron
constants below stay microns for the profile of record (the 2.68 um in R is gap G-R3, named)."""
import json
import os

import numpy as np

from . import frame
from . import localdev
from . import shells
from . import window
from .gates import MOVE_TOL  # G6b's bar (1 nm): a piece lies on an owned span's line within it
from .jsonio import write_json

PAD_UM = 2.68                 # MODEL_CUT_R = 3 R + 2.68 um (= 4.41 R at R = 1.9 um) from the claim's box
WALL_MOVES_UM = 1.9           # B2r: at most 19 moves of 0.1 um outward per wall
CLAIM_STEP_UM = 0.1           # the claim's sample points (the window builder's form)
OWN_PROBE_R = 1e-3            # P10BC-R25: an own piece's metal is probed this far (R) on its left: far below any gap (0.06 R)
# label_partition's refusals by sub-cause (kinds.json 'refused' = 'CONDUCTORS: <SUB-CAUSE>: ...'; prepare's DETAIL: R165 m3)
CUT_SUB_CAUSES = ("PIECE-NO-METAL", "PIECE-TWO-METALS", "LABEL-SPLIT", "LABEL-MERGED", "OWN-COUNT")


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


def inside_part(a, b, O, rc):
    """P10BC-R69: the parameter interval (s0, s1) of the part of the plan segment a -> b within rc of O (the local device's
    reach: every metal triangle holding a point within rc is in the cut); None where no part lies within."""
    d, f = b - a, a - O
    A, B, C = d @ d, 2.0 * (f @ d), f @ f - rc * rc
    disc = B * B - 4.0 * A * C
    if A <= 0.0 or disc <= 0.0:
        return None
    s0, s1 = max(0.0, (-B - np.sqrt(disc)) / (2.0 * A)), min(1.0, (-B + np.sqrt(disc)) / (2.0 * A))
    return (s0, s1) if s1 > s0 else None


def covered_parts(a, b, spans, tol=MOVE_TOL):
    """the parameter intervals of the plan segment a -> b covered by the SPANS (plan point pairs) lying on its line within tol."""
    L = float(np.hypot(*(b - a)))
    u, n = (b - a) / L, np.array([a[1] - b[1], b[0] - a[0]]) / L
    out = []
    for p, q in spans:
        if abs((p - a) @ n) <= tol and abs((q - a) @ n) <= tol:
            s0, s1 = sorted(((p - a) @ u / L, (q - a) @ u / L))
            if min(s1, 1.0) > max(s0, 0.0):
                out.append((max(s0, 0.0), min(s1, 1.0)))
    return out


def served_spans(P):
    """the problem's owned slot-0 spans (the page's A 'owned': ownership-file rows [Group, Conductor, Slot, Role, Radius, X0,
    Y0, Z0, X1, Y1, Z1] in the device frame) as plan point pairs; None where the problem gives none (a version-1 file)."""
    rows = [r for r in (P.get("owned") or []) if int(r[2]) == 0]
    return [(np.asarray(r[5:7], float), np.asarray(r[8:10], float)) for r in rows] or None


def probe_mid(a, b, O, rc, spans=None):
    """P10BC-R69: THE PROBE OF A PIECE IS TAKEN WHERE THE MODEL IS: at the midpoint of the part of a -> b within rc of O and,
    where SPANS are given (a served piece's owned span, R60), of the longest part within them too; the whole piece's midpoint
    (today's arithmetic) where the piece lies within; None where no part of it lies in the cut (nothing there to probe)."""
    part = inside_part(a, b, O, rc)
    if part is None:
        return None
    cand = [(max(s0, part[0]), min(s1, part[1])) for s0, s1 in covered_parts(a, b, spans)] if spans else []
    cand = [c for c in cand if c[1] > c[0]]
    s0, s1 = max(cand, key=lambda c: c[1] - c[0]) if cand else part
    return 0.5 * (a + b) if (s0, s1) == (0.0, 1.0) else a + 0.5 * (s0 + s1) * (b - a)


def edge_conductors(loc, P, O, M, rc):
    """P10BC-R25 / R32 / R69: the conductors (loc's ids) of the metal just LEFT of each edge of the problem at its probe point
    (probe_mid: where the model is; a piece has its metal on its left in the device's plan), on its sheet's plane (lab // 4:
    0 = z0, 1 = the facing zf): ([(lab, cond, [ids])] for every edge longer than 1e-9 um with a part in the cut, the count of
    the edges with none)."""
    X, T, C = loc["X"], loc["metal_tri"], loc["metal_comp"]
    zt = X[T][:, :, 2]
    flat = np.ptp(zt, axis=1) < 1e-9
    sheet = {s: flat & (np.abs(zt[:, 0] - float(z)) < 1e-6) for s, z in ((0, P["z0"]), (1, P.get("zf"))) if z is not None}
    lab, cond = np.asarray(P["lab"]), np.asarray(P["cond"])
    a, b = np.asarray(P["A"], float)[:, :2], np.asarray(P["B"], float)[:, :2]
    keep = np.linalg.norm(b - a, axis=1) > 1e-9
    spans = served_spans(P)
    mid = [probe_mid(x, y, O, rc, spans if int(lb) == 0 else None) for x, y, lb in zip(a[keep], b[keep], lab[keep])]
    inn = np.array([m is not None for m in mid], bool)
    t = (b - a)[keep][inn] / np.linalg.norm(b - a, axis=1)[keep][inn][:, None]
    p = (np.array([m for m in mid if m is not None]).reshape(-1, 2) + OWN_PROBE_R * float(P["R"]) * np.c_[-t[:, 1], t[:, 0]]
         - O) @ np.asarray(M, float).T
    out = []
    for q, lb, cb in zip(p, lab[keep][inn], cond[keep][inn]):
        on = sheet.get(int(lb) // 4, np.zeros(len(T), bool))
        v = X[T[on]][:, :, :2] - q
        c = [v[:, i, 0] * v[:, (i + 1) % 3, 1] - v[:, i, 1] * v[:, (i + 1) % 3, 0] for i in range(3)]
        hit = ((c[0] >= 0) & (c[1] >= 0) & (c[2] >= 0)) | ((c[0] <= 0) & (c[1] <= 0) & (c[2] <= 0))
        out.append((int(lb), int(cb), sorted(set(C[on][hit].tolist()))))
    return out, int((~inn).sum())


def label_partition(edges):
    """RULINGS P10BC-R32 / R33: A CONDUCTOR'S IDENTITY IS THE METAL, ITS NUMBER IS A NAME. edges = [(lab, cond, [device
    conductors under it])]; the own pieces are lab 0 and 1. Returns (OWN, label_map, label_split, refusal or None):
    OWN = the device conductors under the own pieces (one or two); each label's HOME = the one conductor under its other
    edges (or under its own pieces when it has no other); label_map = the homes that are not the label's own number;
    label_split = a label whose own pieces lie off its home or on two conductors (builds: R33). Refused (sub-causes):
    PIECE-NO-METAL, PIECE-TWO-METALS, LABEL-SPLIT (a label's other edges on two conductors), LABEL-MERGED (two labels
    with one home), OWN-COUNT (three or more own conductors, or none)."""
    if any(not g for _, _, g in edges) or any(len(g) > 1 for _, _, g in edges):
        bad = "PIECE-NO-METAL" if any(not g for _, _, g in edges) else "PIECE-TWO-METALS"
        return set(), {}, {}, "%s: %d of %d edges" % (bad, sum(len(g) != 1 for _, _, g in edges), len(edges))
    other, ownc = {}, {}
    for lb, cb, (d,) in edges:
        (ownc if lb in (0, 1) else other).setdefault(cb, set()).add(d)
    if any(len(s) > 1 for s in other.values()):
        return set(), {}, {}, "LABEL-SPLIT: %s" % {c: sorted(s) for c, s in other.items() if len(s) > 1}
    home = {c: min(s) for c, s in other.items()}
    home.update({c: min(s) for c, s in ownc.items() if c not in home and len(s) == 1})
    if len(set(home.values())) < len(home):
        return set(), {}, {}, "LABEL-MERGED: %s" % home
    own = set().union(*ownc.values()) if ownc else set()
    if not 1 <= len(own) <= 2:
        return own, {}, {}, "OWN-COUNT: %s" % sorted(own)
    split = {c: sorted(s | ({home[c]} if c in home else set())) for c, s in ownc.items() if s != {home.get(c)}}
    return own, {c: d for c, d in home.items() if c != d}, split, None


def conductor_kinds(loc, ren, P, dev, O, M, rc):
    """CONDUCTORS KINDED (note 3.3, C4; rulings P10BC-R25, R32, R33, R36): every conductor of the cut (its id after
    rename_conductors) gets its kind, GROUND (the cut's metal on the device's rule piece, ground_comp: the metal decides),
    OWN (label_partition's: the device's metal under the problem's own pieces; the ground too when it is own) or OTHER,
    and the sheets it has metal on (0 = the claim's plane z0, 1 = facing). Returns (the kinds, the refusal or None, the
    records label_map / label_split / ground_mismatch where not empty): the problem's ground number is a name, never an
    identity (R36): where it is not the rule piece's it is recorded; a problem that label_partition refuses is refused
    'CONDUCTORS: ...', which the build makes a NUMBER (devcut.build)."""
    ground, back = int(dev["ground_comp"]), {r: c for c, r in ren.items()}
    edges, outside = edge_conductors(loc, P, O, M, rc)
    own, lmap, split, why = label_partition([(lb, cb, [int(back[r]) for r in g]) for lb, cb, g in edges])
    refused, extra = ("CONDUCTORS: " + why) if why else None, {}
    if outside:  # P10BC-R69: edges with no part in the cut are not probed (no metal of the model there), counted
        extra["edges_outside_cut"] = outside
    if sorted(int(g) for g in P["ground"]) != [ground]:
        extra["ground_mismatch"] = {"problem": sorted(int(g) for g in P["ground"]), "device": ground}
    for key, v in (("label_map", lmap), ("label_split", split)):
        if v:
            extra[key] = {str(c): v[c] for c in sorted(v)}
    zt = loc["X"][loc["metal_tri"]][:, :, 2]
    flat = np.ptp(zt, axis=1) < 1e-9           # the sheets (a bump column's triangles are not on a plane)
    out = {}
    for c, r in sorted(ren.items(), key=lambda kv: kv[1]):
        on = flat & (loc["metal_comp"] == r)
        sheets = sorted({0 if abs(zz - float(P["z0"])) < 1e-6 else 1 for zz in zt[on, 0].tolist()})
        kind = "OWN" if c in own else "GROUND" if c == ground else "OTHER"
        out[str(r)] = {"kind": kind, "sheets": sheets, "device_conductor": int(c)}
    return out, refused, extra


def clip_record(dev, O, M, corners):
    """P10BC-R43 (BR-R5's clip, ported): the device's plan box in the (device-aligned) model frame and each side of the cut's
    widest box (CORNERS, device coordinates) that leaves it: its plane, the device side it lies on and the device's own
    condition there (device.side_conditions): 'natural' or 'ground'; any other, several or none: refused CLIP-BC."""
    sb = json.loads(str(dev["side_bc_json"])) if "side_bc_json" in dev else {}
    D = (np.array([[x, y] for x in (dev["lo"][0], dev["hi"][0]) for y in (dev["lo"][1], dev["hi"][1])]) - O) @ M.T
    B = (np.asarray(corners, float) - O) @ M.T
    dlo, dhi = localdev.snap(D.min(0)), localdev.snap(D.max(0))
    blo, bhi = B.min(0), B.max(0)
    sides, bad = {}, []
    for name, ax, out, plane in (("x0", 0, blo[0] < dlo[0], dlo[0]), ("x1", 0, bhi[0] > dhi[0], dhi[0]),
                                 ("y0", 1, blo[1] < dlo[1], dlo[1]), ("y1", 1, bhi[1] > dhi[1], dhi[1])):
        if not out:
            continue
        nrm = np.zeros(2)
        nrm[ax] = -1.0 if name.endswith("0") else 1.0
        dside = {(-1, 0): "x0", (1, 0): "x1", (0, -1): "y0", (0, 1): "y1"}[tuple(np.rint(nrm @ M).astype(int).tolist())]
        kinds = sb.get(dside, [])
        bc = kinds[0] if len(kinds) == 1 and kinds[0] in ("natural", "ground") else None
        if bc is None:
            bad.append("%s: %s" % (dside, "+".join(kinds) or "none"))
        sides[name] = {"axis": ax, "plane": float(plane), "device_side": dside, "bc": bc}
    return {"dev_lo_model": dlo.tolist(), "dev_hi_model": dhi.tolist(), "sides": sides,
            "refused": ("CLIP-BC (%s)" % "; ".join(bad)) if bad else None}


def in_frame(dev, P, O, M, label):
    """the cut's parts that depend on its frame (O, M): the local device (cropped, renamed, finished), the renaming, the
    claim row, the plan corners of the widest box the window can make (device coordinates) and the crop radius."""
    R = float(P["R"])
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
    return loc, ren, row, corners, rc


def free_plane_refusal(dev, z0):
    """FREE-PLANE: the words when the claim's plane z0 is a free-standing metal plane of the device (devcut.device's
    free_planes_json: no substrate, no facing), on which no model kind holds a claim; else None."""
    free = json.loads(str(dev["free_planes_json"])) if "free_planes_json" in dev else []
    at = [p for p in free if abs(float(p["z"]) - float(z0)) <= 1e-6]
    return None if not at else ("FREE-PLANE: the claim's plane z0 = %r is a free-standing metal plane of the device (%d "
                                "triangles, %.6g um2; no substrate side)" % (float(z0), at[0]["triangles"],
                                                                             at[0]["area_um2"]))


def cut_problem(dev, P, d, label):
    """the cut of the problem P (the model-problem dict: kind, R, O, chord, A, B, lab, S, z0) on the Device dev, written to
    the directory d (device.npz, row.json, frame.json); returns the frame record. A claim on a free-standing metal plane
    (free_plane_refusal) is cut no further: frame.json holds its frame (O, M: every entry reads them) and its words
    ('refused'), read by the build as NOT-BUILT."""
    O, R = np.asarray(P["O"], float), float(P["R"])
    M, finfo = frame.choose_frame(P["A"], P["B"], P["lab"], O, P["chord"], R)
    free = free_plane_refusal(dev, P["z0"])
    if free:
        os.makedirs(d, exist_ok=True)
        rec = dict(problem=label, O=O.tolist(), M=M.tolist(), frame=finfo, R_um=R, refused=free)
        write_json(os.path.join(d, "frame.json"), rec, indent=1)
        return rec
    g = model_cut_um(R)
    loc, ren, row, corners, rc = in_frame(dev, P, O, M, label)
    inside = bool(np.all((corners >= dev["lo"][:2]) & (corners <= dev["hi"][:2])))
    clip = None
    if not inside:  # P10BC-R43: a cut leaving the device is clipped at the device's plan box, in the aligned frame
        Ma = frame.clip_frame(M)
        if not np.array_equal(Ma, M):
            finfo = dict(finfo, clip_reframe={"from": M.tolist(), "to": Ma.tolist()})
            M = Ma
            loc, ren, row, corners, rc = in_frame(dev, P, O, M, label)
        clip = clip_record(dev, O, M, corners)
        loc["lo"][:2], loc["hi"][:2] = clip["dev_lo_model"], clip["dev_hi_model"]   # window.main cuts its box there
        loc["clip_json"] = np.array(json.dumps(clip))                              # the re-tag and the legs read it
    cb = row["claim_bbox"]
    os.makedirs(d, exist_ok=True)
    np.savez(os.path.join(d, "device.npz"), **loc)
    # P10BC-R22 (P10b-3 FIX-NOTE s.12a): the closed conductor shells of the widest search region the window can make,
    # as facts of the device; the gate decides on the final box. No file where there is none.
    zw = window.widest_z(json.loads(str(dev["planes_json"])), float(P["z0"]), R, PAD_UM, float(dev["lo"][2]),
                         float(dev["hi"][2]))
    sh = shells.closed_shells(dev, O, M, rc, *shells.widest_region(cb, g + WALL_MOVES_UM, zw))
    if sh is not None:
        np.savez(os.path.join(d, shells.SHELLS_FILE), **sh)
    write_json(os.path.join(d, "row.json"), {"source": label, "windows": [row]})
    kinds, refused, extra = conductor_kinds(loc, ren, P, dev, O, M, rc)
    write_json(os.path.join(d, "kinds.json"), dict({"conductors": kinds}, **extra, **({"refused": refused} if refused else {})),
               indent=1)
    rec = dict(problem=label, O=O.tolist(), M=M.tolist(), frame=finfo, rc_um=float(rc), conductors=len(ren),
               device_vertices=int(len(loc["X"])), cut_inside_device=inside, R_um=R, pad_um=PAD_UM)
    if clip is not None:
        rec["clip"] = clip
    write_json(os.path.join(d, "frame.json"), rec, indent=1)
    return rec

