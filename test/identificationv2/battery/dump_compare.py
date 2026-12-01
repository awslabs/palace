# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P1: THE DUMP'S COMPARISONS (TESTS T5 (b), T6 (b), T8; design note 7, 8.1). A dump is one
pass's directory postpro/diagnostics/identification-v2/iteration<k>/ of a run with the switch on.
  python dump_compare.py same <dump> <dump>...           every file but stage.json byte-equal (T6: rank counts, numbering)
  python dump_compare.py kept <dump k> <dump k+1>        the kept polylines identical, position for position (T8)
  python dump_compare.py oracle <dump> <plan dir> <base12> <proofs> <L0 in m>   the kept index sets of every chain against
      the reference's chains of the same chip (filter_battery.chip_chains: base 12 with the record's filter), positions
      taken to the file's units by the dump's scale and matched within 4 ulp of X (the scaling rule, T5 (b))
Not run by CTest (ruling P1-R11 (c)); numpy (and scipy for oracle)."""
import hashlib, json, sys
from pathlib import Path
import numpy as np


def same(*dumps):
    names = [sorted(p.name for p in Path(d).iterdir() if p.name != "stage.json") for d in dumps]
    ok = all(n == names[0] for n in names)
    for name in names[0]:
        digests = [hashlib.sha256((Path(d) / name).read_bytes()).hexdigest() for d in dumps]
        ok &= len(set(digests)) == 1
        if len(set(digests)) != 1:
            print(f"DIFFERS {name}")
    print(f"same: {len(dumps)} dumps, {len(names[0])} files: " + ("BYTE-EQUAL" if ok else "DIFFER"))
    return 0 if ok else 1


def chains(dump):
    """[(loop, kept positions (k, 3))] of a dump's chains, in its units (nondimensional)"""
    d = Path(dump)
    off, kof = np.load(d / "chain_offsets.npy"), np.load(d / "kept_offsets.npy")
    loop, xyz, kept = np.load(d / "chain_loop.npy"), np.load(d / "raw_xyz.npy"), np.load(d / "kept.npy")
    return [(bool(loop[c]), xyz[off[c]:off[c + 1]][kept[kof[c]:kof[c + 1]]]) for c in range(len(loop))]


def canonical(loop, P):
    """a kept polyline as a tuple of positions: the smaller of its two senses, a loop from its smallest node"""
    seqs = [P, P[::-1]]
    if loop:
        seqs = [np.roll(s, -int(np.lexsort(s.T[::-1])[0]), 0) for s in seqs]
    return min(tuple(map(tuple, s.tolist())) for s in seqs)


def kept(a, b):
    A, B = (sorted(canonical(*c) for c in chains(d)) for d in (a, b))
    ok = A == B
    print(f"kept: {len(A)} / {len(B)} chains, {sum(map(len, A))} / {sum(map(len, B))} kept nodes: "
          + ("IDENTICAL" if ok else "DIFFER"))
    return 0 if ok else 1


def oracle(dump, plan_dir, base12, proofs):
    """every chain of the dump against the reference chain that holds its raw nodes: the same raw nodes, the same kept set"""
    from scipy.spatial import cKDTree
    sys.path[:0] = [str(Path(__file__).parent), str(proofs)]
    import filter_battery as FB
    import nodefilter_r19e as NF
    FB.NF = NF
    walks, X = FB.chip_chains(plan_dir, base12)
    ref = np.concatenate([P for P, _, _ in walks])
    owner = np.concatenate([np.full(len(P), i) for i, (P, _, _) in enumerate(walks)])
    index = np.concatenate([np.arange(len(P)) for P, _, _ in walks])
    refkept = [set(NF.kept(P, closed, X, FB.R_UM, fixed)) for P, closed, fixed in walks]
    d = Path(dump)
    scale = json.load(open(d / "perimeter.json"))["MeshLengthRelativeScale"]
    off, kof = np.load(d / "chain_offsets.npy"), np.load(d / "kept_offsets.npy")
    xyz, kept = np.load(d / "raw_xyz.npy") * scale, np.load(d / "kept.npy")
    dist, near = cKDTree(ref).query(xyz)
    tol = 4 * np.spacing(X)
    n = dict(chains=len(off) - 1, reference=len(walks), unmatched_nodes=int((dist > tol).sum()), differ=0)
    for c in range(len(off) - 1):
        o = owner[near[off[c]:off[c + 1]]]
        mine = set(index[near[off[c]:off[c + 1]]][kept[kof[c]:kof[c + 1]]].tolist())
        n["differ"] += not (len(set(o)) == 1 and off[c + 1] - off[c] == len(walks[o[0]][0]) and mine == refkept[o[0]])
    n["near_tolerance_nodes"] = json.load(open(d / "lines.json"))["NearToleranceNodes"]
    print("oracle: " + json.dumps(n))
    return 0 if n["differ"] == 0 and n["unmatched_nodes"] == 0 and n["chains"] == n["reference"] else 1


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    sys.exit(dict(same=same, kept=kept, oracle=oracle)[mode](*args))
