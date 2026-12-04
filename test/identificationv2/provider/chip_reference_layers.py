# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3: THE REFERENCE OF THE MAP'S LAYERS (rulings P3-R1, P3-R13, P2-R27 (1); design note
10.1, 10.4). A chain is PLANAR by P2's plane rule and the planar chains' planes (each the least z of its nodes, the
note's C9) form THE LAYERS by P2's layer rule; a NON-PLANAR chain links nothing and MEETS the layers P2's meets rule
gives (test/identificationv2/statement/plane_rule.py: planar, layers, meets; sites 'p2:plane', 'p2:layer',
'p2:meets-lo', 'p2:meets-hi'): the one layer rule, P2's since the join (the provisional p3l sites removed). The C++
form is identificationv2layers.cpp LayersOf.
  python chip_reference_layers.py <identv2 lane> cases   (the unit cases' answers, the guard's calls, values, flips)
Needs guard_r19h on the path (the lane's proofs/ when run). Not run by CTest."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if __name__ == "__main__":
    sys.path.insert(0, os.path.join(sys.argv[1], "proofs"))   # guard_r19h
sys.path.insert(0, os.path.join(HERE, "..", "statement"))
import plane_rule as PL  # noqa: E402

_G = PL._G
LINK = PL.LINK  # statement um: the layer rule's link, ONE constant for the link and the meets


def meets(ext, zlo, zhi, link=LINK):
    """the layers a non-planar chain of z range [zlo, zhi] reads: P2's meets over the layers' extents ext."""
    return PL.meets(zlo, zhi, [a for a, _ in ext], [b for _, b in ext], link)


def partition(zs, link=LINK):
    """zs: per chain the z of its kept nodes (statement um, non-empty). Per chain planar, its least and largest z (a
    planar chain's plane: the least), its layer (-1: non-planar) and the layers it reads; per layer its extent."""
    planar = [PL.planar(z) for z in zs]
    zlo = [float(np.min(np.asarray(z, float))) for z in zs]
    zhi = [float(np.max(np.asarray(z, float))) for z in zs]
    ids = [i for i, p in enumerate(planar) if p]
    lay = PL.layers([zlo[i] for i in ids], link) if ids else []
    layer = [-1] * len(zs)
    for j, i in enumerate(ids):
        layer[i] = int(lay[j])
    n = max(layer) + 1 if ids else 0
    ext = [[float(np.min([zlo[i] for i in ids if layer[i] == k])), float(np.max([zlo[i] for i in ids if layer[i] == k]))]
           for k in range(n)]
    read = [[layer[i]] if planar[i] else meets(ext, zlo[i], zhi[i], link) for i in range(len(zs))]
    return dict(planar=planar, zlo=zlo, zhi=zhi, layer=layer, ext=ext, meets=read)


def _cases(shift=0.0):
    """the unit cases of the note's 10.4 and of P3-R13 (3) (statement um, z of each chain's nodes), shifted by shift."""
    up, dn, gL = np.nextafter(4.8, 10.0), np.nextafter(4.8, 0.0), float(_G.STATE["gL"])
    cs = dict(noise=[[4.8, up, dn, 4.8]], rise=[[4.8, 4.8005, 4.801]], gap04=[[0.0, 0.0], [0.4, 0.4]],
              gap06=[[0.0, 0.0], [0.6, 0.6]], across475=[[4.74, 4.74], [4.76, 4.76]],
              bump=[[0.0, 0.0], [4.8, 4.8], [0.0, 2.4, 4.8, 2.4, 0.0]], none=[[0.0, 0.0], [4.8, 4.8], [1.5, 2.0]],
              undecided=[[0.0, 0.0], [4.8, 4.8], [2.0, 4.3 - gL / 2]],
              wide=[[0.0, 0.0], [0.3, 0.3], [4.8, 4.8], [0.75, 1.0, 2.0]])
    return {k: [[z + shift for z in c] for c in v] for k, v in cs.items()}


def main():
    sites = {}

    def rec(site, kind, d, g, ref, flip=0, g0=None):
        e = sites.setdefault(site, [0, 0, 0])
        e[0], e[1], e[2] = e[0] + 1, e[1] + int(np.size(d)), e[2] + int(flip)
    _G.REC_DIR, _G._rec, _G._case = "/var/tmp/chip_reference_layers-unused", rec, (lambda chains: None)
    _G.begin([dict(P=np.array([[10000.0, 0.0]]))])   # the domain of a chip (P2's kernel case: X = 10,000 um)
    for shift in (0.0, 1000.0):
        for name, zs in _cases(shift).items():
            sites.clear()
            out = partition(zs)
            print(json.dumps(dict(case=name, shift=shift, gL=float(_G.STATE["gL"]), sites=sites, **out)))


if __name__ == "__main__" and sys.argv[2:3] == ["cases"]:
    main()
