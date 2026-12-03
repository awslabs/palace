# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2: THE PLANE RULE AND THE LAYER RULE (the supervisor's ruling P3-R1 (a), (b), 2026-12-01),
the pinned file of the site group 'p2' (gen_sites.py reads its guarded calls). A chain is PLANAR when the spread of its z (max - min) is
within the length guard of zero, by round 19h's rule of a decision: not by exact equality of z (base 12's
np.ptp(z) == 0 leaves 22 of 118 and 27 of 231 upper-plane chains of the two chips without their context). A
non-planar chain is named by the caller. The C++ forms are identificationv2kernels.cpp PlanarChain, PlaneLayers and
LayersMet, called by P2's stages and by P3. Needs guard_r19h on the path, its domain set by begin()."""
import numpy as np

import guard_r19h as _G

# THE LAYER RULE'S TOLERANCE (statement um): the page's 0.5 um, read by layers() and meets() alike.
LINK = 0.5


def planar(z):
    """True when the spread of z is within the length guard of zero (an empty chain: True)."""
    z = np.asarray(z, float)
    spread = float(np.max(z) - np.min(z)) if len(z) else 0.0
    return bool(_G.cmp("p2:plane", spread, "<=", 0.0, "L"))


def layers(z, link=LINK):
    """THE LAYER RULE (ruling P3-R1 (b)): the layers of the PLANAR chains' plane heights z (statement um) by single
    linkage within link (the page's 0.5 um): heights in increasing order, a new layer where the gap to the previous
    height exceeds link; returns each height's layer, numbered from 0 in increasing height. A non-planar chain links
    nothing (the caller leaves it out)."""
    z = np.asarray(z, float)
    order = np.argsort(z, kind="stable")
    lay, cur = np.zeros(len(z), int), 0
    for k in range(1, len(order)):
        if not _G.cmp("p2:layer", z[order[k]] - z[order[k - 1]], "<=", link, "L"):
            cur += 1
        lay[order[k]] = cur
    return lay


def meets(zlo, zhi, lo, hi, link=LINK):
    """THE LAYERS A NON-PLANAR CHAIN MEETS (ruling P2-R27; P3-R1 (c); base 13's curve.layers_of): the chain's z range
    [zlo, zhi] meets layer k of extent [lo[k], hi[k]] (the smallest and largest plane height of its planar chains) when
    lo[k] - link <= zhi and hi[k] + link >= zlo, each compare by the rule of a decision (within the guard it reads as
    at the threshold: met, as p2:layer reads a gap within link); returns the layers met, in increasing order."""
    out = []
    for k in range(len(lo)):
        if _G.cmp("p2:meets-lo", lo[k] - link, "<=", zhi, "L") and _G.cmp("p2:meets-hi", hi[k] + link, ">=", zlo, "L"):
            out.append(k)
    return out
