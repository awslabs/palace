# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Rule F1 with F1-ZERO (ruling P10BC-R17) ON THE MESHES: the package's synthetic two-plane problem moved, turned,
mirrored, renumbered and their products, cut by the builder and MESHED by its worker at the base recipe (both planes,
joined, and the thin leg): every .msh2 byte-equal to the reference's. Needs Julia with the window mesher's environment
(examples/cpw3d_surface/window_validation); about 5 minutes on one core; skipped without julia on the path or the mesher's
git-ignored Manifest.toml (devcut.tests.mesher_env, P10BC-R121 MINOR-5)."""
import json
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import cut, localdev, mesh, recipe, records, window  # noqa: E402
from devcut.tests import mesher_env, synth  # noqa: E402

MOVES = {"turned 90": dict(deg=90.0), "turned 123.456": dict(deg=123.456), "mirrored": dict(mirror=True),
         "mirrored + turned 41.7": dict(mirror=True, deg=41.7, shift=(-300.0, 77.7))}


def meshed(w, dev, P, root, name):
    d = os.path.join(root, name.replace(" ", "_").replace("+", "p"))
    cut.cut_problem(localdev.Device(dev), P, d, name)
    wd = os.path.join(d, "w")
    window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, wd, cut.PAD_UM, P["R"])
    with open(os.path.join(wd, "facts.json")) as f:
        nums = recipe.numbers(json.load(f), "base")
    if w.job(wd, "base", nums, mesh.JOB_TIMEOUT_S) != "DONE":
        raise RuntimeError("the mesh worker did not finish " + name)
    with open(os.path.join(wd, "mesh-base.json")) as f:
        m = json.load(f)
    if m["thick"].get("per_plane") and m["thick"]["ok"] and not mesh.join(wd, "base", w.gmsh)["ok"]:
        raise RuntimeError("the join failed " + name)
    return {f: v[0] for f, v in records.keep_as_sha256(wd).items()}


@unittest.skipUnless(mesher_env.READY, mesher_env.WHY)
class InvarianceMeshes(unittest.TestCase):
    def test_thin_and_thick_meshes_are_byte_equal_under_every_move(self):
        dev, P = synth.device(), synth.problem()
        variants = {n: synth.moved(dev, P, **m) for n, m in MOVES.items()}
        variants["renumbered"] = synth.renumbered(dev, P)
        variants["renumbered + mirrored + turned 301.1"] = synth.renumbered(
            *synth.moved(dev, P, deg=301.1, shift=(17.0, 29.0), mirror=True), seed=11)
        with tempfile.TemporaryDirectory() as root:
            w = mesh.Worker(open(os.path.join(root, "worker.log"), "a", buffering=1))
            try:
                ref = meshed(w, dev, P, root, "ref")
                self.assertEqual(sorted(ref), ["thick-base-plane-L1.msh2", "thick-base-plane-L2.msh2", "thick-base.msh2",
                                               "thin-base.msh2"])
                for name, (d, p) in variants.items():
                    with self.subTest(name):
                        self.assertEqual(meshed(w, d, p, root, name), ref, name)
            finally:
                w.stop()


if __name__ == "__main__":
    unittest.main()
