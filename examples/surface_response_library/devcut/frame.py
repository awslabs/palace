# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""RULE F1: THE FRAME a model problem's cut is built in (design note P10b+c 3.1). Origin = the problem's O; axes = the
layout's own axes at the member (the DOMINANT metal-edge direction modulo 90 deg, by length) or, when no direction holds
DOMINANT_SHARE of the length, the problem's own chord frame; of the 8 frames of that square symmetry (4 turns x mirror) the
one whose canonical description is smallest. Every step is order-free and turns with the input."""
import numpy as np

BIN_DEG = 0.01            # the direction histogram's bin (deg)
REFINE_DEG = 0.05         # the dominant direction = the length-weighted mean of the pieces within this of the top bin
DOMINANT_SHARE = 0.2      # below this share of the length no layout axis is defined (the chord frame is used)
DESC_Q_R = 1e-3           # the canonical description's snap (in R)


def rot(a):
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


def layout_axis(A, B):
    """the dominant metal-edge direction modulo 90 deg (radians in [0, pi/2)) of the pieces (A, B) (plan, (n, 2)), or None.
    Ties between bins of equal length are broken by the smaller angle (a tie of exactly equal lengths only)."""
    d = np.asarray(B, float) - np.asarray(A, float)
    w = np.hypot(d[:, 0], d[:, 1])
    k = w > 0
    d, w = d[k], w[k]
    if not len(w):
        return None
    th = np.mod(np.degrees(np.arctan2(d[:, 1], d[:, 0])), 90.0)
    nb = int(round(90.0 / BIN_DEG))
    b = np.minimum((th / BIN_DEG).astype(np.int64), nb - 1)
    h = np.bincount(b, weights=w, minlength=nb)
    h2 = h + np.roll(h, 1)                       # a direction on a bin edge counts with its neighbour
    top = int(np.argmax(h2))
    c = (top * BIN_DEG) % 90.0                   # the shared edge of bins top-1 and top
    dd = (th - c + 45.0) % 90.0 - 45.0           # signed distance mod 90 to that edge
    near = np.abs(dd) <= REFINE_DEG + BIN_DEG
    if w[near].sum() < DOMINANT_SHARE * w.sum():
        return None
    c = (c + np.average(dd[near], weights=w[near])) % 90.0
    dd = (th - c + 45.0) % 90.0 - 45.0           # second pass centred on the first mean: the window turns with the input
    near = np.abs(dd) <= REFINE_DEG
    return float(np.radians((c + np.average(dd[near], weights=w[near])) % 90.0)) if near.any() else float(np.radians(c))


def candidate_frames(phi, chord):
    """the 8 frames (2 x 2 rows e1, e2; a reflection when det < 0) of the square symmetry about the layout axis phi, or
    about the chord frame (its det +1 reading) when phi is None."""
    base = np.array([[np.cos(phi), np.sin(phi)], [-np.sin(phi), np.cos(phi)]]) if phi is not None else np.asarray(chord, float)
    if np.linalg.det(base) < 0:
        base = np.array([-base[0], base[1]])
    out = []
    for k in range(4):
        M = base @ rot(-k * np.pi / 2).T                 # rows turned by k x 90 deg
        out += [M, np.array([-M[0], M[1]])]
    return out


def description(A, B, lab, O, M, R):
    """the canonical description of the pieces in frame (O, M): sorted (label, a, b) snapped to DESC_Q_R (metal on the left:
    a piece is reversed under a reflection)."""
    a, b = (np.asarray(A, float) - O) @ M.T / R, (np.asarray(B, float) - O) @ M.T / R
    if np.linalg.det(M) < 0:
        a, b = b, a
    q = lambda x: np.round(x / DESC_Q_R).astype(np.int64)  # noqa: E731
    return sorted(zip(np.asarray(lab).tolist(), *(q(a).T.tolist()), *(q(b).T.tolist())))



def choose_frame(A, B, lab, O, chord, R):
    """rule F1: the build frame M of a problem with pieces (A, B, lab), origin O and chord frame `chord` -> (M, info)."""
    O = np.asarray(O, float)
    phi = layout_axis(A, B)
    frames = candidate_frames(phi, chord)
    keys = [description(A, B, lab, O, M, R) for M in frames]
    j = min(range(len(frames)), key=lambda i: keys[i])
    return frames[j], {"phi_deg": None if phi is None else float(np.degrees(phi)),
                       "axis": "layout" if phi is not None else "chord", "mirror": bool(np.linalg.det(frames[j]) < 0),
                       "e1": frames[j][0].tolist(), "ties": int(sum(k == keys[j] for k in keys)) - 1}


def clip_frame(M):
    """P10BC-R43 (the blind-route lane's clipped cut, BR-R5): the frame of a cut that leaves the device = the signed
    permutation of M's determinant nearest to M (largest Frobenius product; the first on a tie), so that each side of the
    device's axis-aligned plan box the cut is clipped at is a plane of the model's box."""
    c = [np.array(m, float) for m in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]])]
    if np.linalg.det(M) < 0:
        c = [m @ np.diag([1.0, -1.0]) for m in c]
    return max(c, key=lambda m: float(np.sum(m * np.asarray(M, float))))
