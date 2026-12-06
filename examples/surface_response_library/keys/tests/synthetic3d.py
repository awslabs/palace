# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Synthetic 3D owners for the plan's tests (no chip data): pairset.py's planted problems
placed in a device, with the preflight's fields (problem3d.EXTRA3D) filled as a product's
preflight would fill them, and a synthetic store."""

import copy
import hashlib
import json
import math
import os

from keys import pairs as PR
from keys import pairset as PS
from keys import problem3d as P3

R_UM = 1.9
G_UM, W_UM = 3.0 * R_UM + 2.68, 1.9  # the builder's g and w (devcut/cut.py)
RECIPE = "p10b-recipe-test"  # the synthetic store's recipe version (the page's I1)


def meta(**kw):
    """preflight.json of a synthetic device (two sheets, substrate outside the gap)."""
    m = dict(
        preflight_version=1,
        mesh_sha256="0" * 64,
        config_sha256="1" * 64,
        R_um=R_UM,
        t_R=0.02,
        rule_version="10a-19i",
        k_source="K-ON-REACH",
        profile=dict(zip(P3.PROFILE_NAMES, PS.PROFILE)),
        sheets=[dict(z=0.0, substrate_side=-1), dict(z=4.8, substrate_side=1)],
        counts=dict(corners=0, windows=0),
    )
    m.update(kw)
    return m


def to_device(q, O, M):
    """A reading-frame point q (R) at x = O + R q M in the device (um)."""
    return (
        O[0] + R_UM * (q[0] * M[0] + q[1] * M[2]),
        O[1] + R_UM * (q[0] * M[1] + q[1] * M[3]),
    )


def place(
    P,
    owner,
    family="corner",
    weight=1000,
    K=80,
    cause="NONE",
    O=(0.0, 0.0),
    M=(1.0, 0.0, 0.0, 1.0),
    box=None,
):
    """A planted problem P (pairset.py's: one reading in its own frame, or several) as an
    owner of the device: reading 0's frame (O um, M) gives the device side (A, B, S, the
    owned stretch = S); the K record's frame = reading 0's frame, its box the claim's
    bounding box grown by g + w (devcut/cut.py's form) unless given (x0, x1, y0, y1)."""
    P = copy.deepcopy(P)
    r0 = P["readings"][0]  # the other readings' frames are the caller's
    r0["O"], r0["M"] = [float(O[0]), float(O[1])], [float(x) for x in M]
    dev = lambda q: to_device(q, O, M)  # noqa: E731
    S = [[dev(q) for q in poly] for poly in r0["s"]]
    xs = [R_UM * q[0] for poly in r0["s"] for q in poly]
    ys = [R_UM * q[1] for poly in r0["s"] for q in poly]
    g = G_UM + W_UM
    b = box or (min(xs) - g, max(xs) + g, min(ys) - g, max(ys) + g)
    P.update(
        owner=owner,
        family=family,
        weight=weight,
        sheet=0,
        z0=0.0,
        zf=math.nan if math.isnan(P["dz"]) else 4.8,
        K=K,
        K_cause=cause,
        box=dict(
            M=[float(x) for x in M],
            O=[float(O[0]), float(O[1])],
            x0=b[0],
            x1=b[1],
            y0=b[2],
            y1=b[3],
            w=W_UM,
        ),
        A=[dev(a) for a in r0["a"]],
        B=[dev(b) for b in r0["b"]],
        S=S,
        owned=copy.deepcopy(S),
        rows=[],
    )
    return P


def tiers(problems, n=None):
    """owners.npz's tier for these owners (the rest tier 1, a section home)."""
    t = [1] * (n or 1 + max(P["owner"] for P in problems))
    for P in problems:
        t[P["owner"]] = P3.FAMILY_TIER[P3.FAMILIES.index(P["family"])]
    return t


def write_store(root, entries, t_R=0.02, entry_version=1, rule_version=P3.RULE_VERSION):
    """A synthetic store: process-library.json (the page's I3: the fields read_store reads)
    and per entry (P, rank, state, served[, recipe version]) an entry.json holding its
    'problem' record and, NOT-BUILT, its not_built cause (MESH-GATE); ENTRY_VERSION 1: no
    entry_version field (the entries before page 7e); 2: the field, the box, the one count.
    The index's RuleVersion is rule_version, the builders' constant by default (RV-R4);
    None writes no RuleVersion field."""
    rows = []
    for P, rank, state, served, *recipe in entries:
        key = P3.key_digest(P)
        name = "3d/%s/%s/0000000000000000/NONE/b0001" % (key, (recipe or [RECIPE])[0])
        os.makedirs(os.path.join(root, name), exist_ok=True)
        path = os.path.join(root, name, "entry.json")
        nb = dict(cause="MESH-GATE") if state == "NOT-BUILT" else None
        if entry_version == 1:
            ent = dict(problem=P3.problem_record(P, 1), not_built=nb)
        else:
            ent = dict(entry_version=2, not_built=nb, problem=dict(P3.problem_record(P, 2), K=160, K_cause="ONE-COUNT"))
        P3.write_json(path, ent)
        with open(path, "rb") as f:
            sha = hashlib.sha256(f.read()).hexdigest()
        rows.append(
            dict(
                key=key,
                kind=PR.KINDS[P["kind"]],
                name=name,
                entry_json_sha256=sha,
                state=state,
                served=served,
                rank=rank,
            )
        )
    index = dict(
        Version=4,
        MatchingTolerance=t_R,
        Fabrication=dict(zip(P3.PROFILE_NAMES, PS.PROFILE)),
        Entries3D=rows,
        Sections=[],
    )
    if rule_version is not None:
        index["RuleVersion"] = rule_version
    path = os.path.join(root, "process-library.json")
    with open(path, "w") as f:
        json.dump(index, f, sort_keys=True, indent=1)
    return path
