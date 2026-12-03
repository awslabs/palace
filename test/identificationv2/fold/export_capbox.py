# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, THE FOLD's CLOSED-BOX FIXTURE (ruling P2-R38 (4): the case that catches worker A's MF6,
the other order of M's two halves never walked). The fold-pin lane's closed boxes cap2 / cap4 (tools/fancases.py: a bent
sheet with a box on two fine floor rows, ended by a cap lying in the cut plane of a fold edge; FOLD-PIN.md O2b: 'the first
order of M's halves only: the closed box under renumbering'), wrapped as one PEC metal sheet the way tools/fam2.py wraps
its families, written as export_t7b.py writes the in-tree fixture: per box its array-core input (P1's path) and its edges'
gated fields read by the pinned foldpin.py on version 2.1's ladder (tools/v21set.py's reading and golden.write_set).
  python export_capbox.py <fold-pin lane> <out dir>      (foldpin-fixture-cap2|cap4.npz / .json + a manifest)
Refuses a foldpin.py that is not the pinned one (export_t7b.setup). Not run by CTest."""
import hashlib
import json
import os
import sys
import tempfile

import export_t7b

BOXES = ["cap2", "cap4"]


def main(lane, out):
    sets, foldpin = export_t7b.setup(lane)
    import fam2
    import fancases
    import golden
    import readset
    import v21set
    for name in BOXES:   # fam2.build reads (X, T, info); fancases.case gives the welded (X, T)
        fam2.FAMS[name] = (lambda n=name: fancases.case(n) + ({},))
    os.makedirs(out, exist_ok=True)
    names = []
    with tempfile.TemporaryDirectory() as tmp:
        golden.GOLD2, golden.FORM2 = tmp, v21set.FORM21   # a trial's directory, never the stored goldens
        for name in BOXES:
            arrays = {k: v for k, v in export_t7b.export(lane, name).items() if k == "meta" or k.startswith("bt__")}
            assert "bt__xyz" in arrays, "a fixture set is read through the array core"
            export_t7b.save(os.path.join(out, "foldpin-fixture-%s.npz" % name), arrays, deflate=False)
            md, st, ext, p = sets.mesh(name)
            ec, r = readset.read_set(md, st, ext, p, ladder=v21set.LADDER21)
            r["name"], r["v2"] = name, True
            path, _ = golden.write_set(name, r)
            g = json.load(open(path))
            edges = [{k: e[k] for k in export_t7b.GATED} for e in g["edges"]]
            json.dump(dict(head=dict(export_t7b.head(), set=name, golden=g["head"]["form"]), edges=edges),
                      open(os.path.join(out, "foldpin-fixture-%s.json" % name), "w"), indent=0, sort_keys=True)
            names += ["foldpin-fixture-%s.npz" % name, "foldpin-fixture-%s.json" % name]
    with open(os.path.join(out, "foldpin-fixture-capbox-MANIFEST.sha256"), "w") as m:
        for n in names:
            m.write("%s  %s\n" % (hashlib.sha256(open(os.path.join(out, n), "rb").read()).hexdigest(), n))
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
