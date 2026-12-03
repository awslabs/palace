# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Read a Gmsh 2.2 mesh (ASCII or binary) into nodes, triangles and tetrahedra with their physical tags and the
physical names; read-only on the mesh. The parser of the programme's checks (v1/checks/meshio.py) without its cache."""
import hashlib
import os

import numpy as np

NNODES = {1: 2, 2: 3, 3: 4, 4: 4, 5: 8, 6: 6, 7: 5, 8: 3, 9: 6, 11: 10, 15: 1}


class Mesh:
    def __init__(self, path, sha256, xyz, tri, trit, tet, tett, names):
        self.path, self.sha256 = path, sha256
        self.xyz, self.tri, self.trit, self.tet, self.tett = xyz, tri, trit, tet, tett
        self.names = names  # {(dim, tag): name}

    def name(self, dim, tag):
        return self.names.get((dim, int(tag)), "?")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def _section(b, name):
    i = b.find(b"$" + name + b"\n")
    j = b.find(b"$End" + name, i)
    if i < 0 or j < 0:
        raise ValueError("no section %s" % name.decode())
    return b[i + len(name) + 2:j]


def _ascii(b):
    nb = _section(b, b"Nodes")
    k = nb.find(b"\n")
    nn = int(nb[:k])
    nodes = np.fromstring(nb[k + 1:].decode(), dtype=np.float64, sep=" ").reshape(-1, 4)
    if nodes.shape[0] != nn:
        raise ValueError("nodes %d != %d" % (nodes.shape[0], nn))
    eb = _section(b, b"Elements")
    k = eb.find(b"\n")
    ne = int(eb[:k])
    tok = np.fromstring(eb[k + 1:].decode(), dtype=np.int64, sep=" ")
    tris, trit, tets, tett, pos, seen = [], [], [], [], 0, 0
    while pos < tok.size:
        eid, et, nt = tok[pos], tok[pos + 1], tok[pos + 2]
        L = 3 + nt + NNODES[int(et)]
        ks = np.arange((tok.size - pos) // L)
        st = pos + ks * L
        ok = (tok[st] == eid + ks) & (tok[st + 1] == et) & (tok[st + 2] == nt)
        run = len(ks) if ok.all() else int(np.argmin(ok))
        blk = tok[pos:pos + run * L].reshape(run, L)
        if et == 2:
            tris.append(blk[:, 3 + nt:3 + nt + 3]); trit.append(blk[:, 3])
        elif et == 4:
            tets.append(blk[:, 3 + nt:3 + nt + 4]); tett.append(blk[:, 3])
        pos += run * L
        seen += run
    if seen != ne:
        raise ValueError("elements %d != %d" % (seen, ne))
    return nodes, tris, trit, tets, tett


def _binary(b):
    i = b.find(b"$Nodes\n") + 7
    k = b.find(b"\n", i)
    nn = int(b[i:k])
    arr = np.frombuffer(b, dtype=np.dtype([("id", "<i4"), ("x", "<f8", (3,))]), count=nn, offset=k + 1)
    nodes = np.empty((nn, 4))
    nodes[:, 0], nodes[:, 1:] = arr["id"], arr["x"]
    p = k + 1 + nn * 28
    i = b.find(b"$Elements\n", p) + 10
    k = b.find(b"\n", i)
    ne, p = int(b[i:k]), k + 1
    tris, trit, tets, tett, seen = [], [], [], [], 0
    while seen < ne:
        et, num, nt = np.frombuffer(b, dtype="<i4", count=3, offset=p)
        p += 12
        L = 1 + nt + NNODES[int(et)]
        blk = np.frombuffer(b, dtype="<i4", count=num * L, offset=p).reshape(num, L).astype(np.int64)
        p += num * L * 4
        if et == 2:
            tris.append(blk[:, 1 + nt:1 + nt + 3]); trit.append(blk[:, 1])
        elif et == 4:
            tets.append(blk[:, 1 + nt:1 + nt + 4]); tett.append(blk[:, 1])
        seen += num
    return nodes, tris, trit, tets, tett


def _cat(parts, width):
    return np.concatenate(parts) if parts else np.zeros((0, width) if width else (0,), dtype=np.int64)


def read(path):
    """the Mesh of the Gmsh 2.2 file at path (its sha256 recorded)."""
    path = os.path.abspath(path)
    sha = sha256_file(path)
    with open(path, "rb") as f:
        b = f.read()
    head = _section(b, b"MeshFormat").split()
    if head[0] != b"2.2":
        raise ValueError("not MSH 2.2: %s" % head[:3])
    names = {}
    try:
        for line in _section(b, b"PhysicalNames").decode().splitlines()[1:]:
            dim, t, n = line.split(maxsplit=2)
            names[(int(dim), int(t))] = n.strip('"')
    except ValueError:
        pass
    nodes, tris, trit, tets, tett = _binary(b) if head[1] == b"1" else _ascii(b)
    del b
    ids = nodes[:, 0].astype(np.int64)
    lut = np.full(ids.max() + 1, -1, dtype=np.int64)
    lut[ids] = np.arange(nodes.shape[0])
    tri, tet = lut[_cat(tris, 3)].astype(np.int32), lut[_cat(tets, 4)].astype(np.int32)
    if (tri < 0).any() or (tet < 0).any():
        raise ValueError("an element names a node that is not in $Nodes")
    m = Mesh(path, sha, nodes[:, 1:4].copy(), tri, _cat(trit, 0).astype(np.int32), tet, _cat(tett, 0).astype(np.int32), names)
    return m
