# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P1: A RENUMBERED COPY of a Gmsh 2.2 ASCII mesh (TESTS T6 (b)): its nodes and its elements
under fixed random permutations (numpy's default_rng(seed)); every coordinate kept as the file's own text (so the same
binary64 values), every element's type, tags and node order kept; the sections around $Nodes and $Elements unchanged.
  python renumber_msh2.py <in.msh2> <out.msh2> [seed = 4711]
Not run by CTest (ruling P1-R11 (c))."""
import sys
import numpy as np


def main(src, dst, seed="4711"):
    rng = np.random.default_rng(int(seed))
    with open(src, "rb") as f:
        lines = f.read().split(b"\n")
    i, j = lines.index(b"$Nodes"), lines.index(b"$Elements")
    nn, ne = int(lines[i + 1]), int(lines[j + 1])
    nodes, elements = lines[i + 2:i + 2 + nn], lines[j + 2:j + 2 + ne]
    assert lines[i + 2 + nn] == b"$EndNodes" and lines[j + 2 + ne] == b"$EndElements"
    old = [int(line.split(b" ", 1)[0]) for line in nodes]
    new = (rng.permutation(nn) + 1).tolist()
    of = [0] * (max(old) + 1)
    for o, n in zip(old, new):
        of[o] = n
    out_nodes = [b""] * nn
    for line, n in zip(nodes, new):
        out_nodes[n - 1] = b"%d %s" % (n, line.split(b" ", 1)[1])
    out_elements = []
    for m, e in enumerate(rng.permutation(ne).tolist()):
        p = elements[e].split()
        k = 3 + int(p[2])
        out_elements.append(b" ".join([b"%d" % (m + 1)] + p[1:k] + [b"%d" % of[int(v)] for v in p[k:]]))
    body = lines[:i + 2] + out_nodes + lines[i + 2 + nn:j + 2] + out_elements + lines[j + 2 + ne:]
    with open(dst, "wb") as f:
        f.write(b"\n".join(body))
    print(f"renumbered: {nn} nodes, {ne} elements, seed {seed}: {dst}")


if __name__ == "__main__":
    main(*sys.argv[1:])
