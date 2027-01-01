# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE MESH WORKER'S COMPILED IMAGE IS REFUSED WHEN STALE (devcut.mesh.check_image, the worker's MESHER_IMAGE line): every
file the image names must have, on disk, the sha256 it had when the image was compiled, under the same Julia; a worker
without the line is refused. The image's file list (window_validation/src/DevcutMeshWorker.jl IMAGE_SOURCES) holds every
file its sources include, so that Julia's own recompilation and the stamp cover the same files."""
import hashlib
import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import mesh  # noqa: E402

PACKAGE = os.path.join(mesh.WINDOW_MESHER, "src", "DevcutMeshWorker.jl")


def sources():
    with open(PACKAGE) as f:
        text = f.read()
    block = re.search(r"const IMAGE_SOURCES = \((.*?)\n\)", text, re.S).group(1)
    return re.findall(r'"([^"]+)"', block)


def sha(f):
    with open(os.path.join(mesh.EXAMPLES, f), "rb") as g:
        return hashlib.sha256(g.read()).hexdigest()


def line(files, julia="1.12.5", now="1.12.5"):
    return " ".join(["MESHER_IMAGE", "julia=" + julia, "now=" + now] + ["%s=%s" % (f, h) for f, h in files])


class MesherImage(unittest.TestCase):
    def test_the_image_of_the_files_on_disk_is_taken(self):
        files = [f for f in sources() if not f.endswith("Manifest.toml")]   # git ignores the Manifest: absent in a clean tree
        self.assertIsNone(mesh.check_image(line([(f, sha(f)) for f in files])))

    def test_a_file_changed_since_the_image_is_refused_by_name(self):
        files = [(f, sha(f)) for f in sources() if not f.endswith("Manifest.toml")]
        files[2] = (files[2][0], "0" * 64)
        with self.assertRaises(mesh.MesherImageRefused) as e:
            mesh.check_image(line(files))
        self.assertIn("MESHER-IMAGE-STALE: %s:" % files[2][0], str(e.exception))

    def test_a_changed_project_file_is_refused_by_name(self):
        """the stamp guards a COPIED cache only: on its own depot Julia itself refuses a stale cache (after any change of an
        included file, of Project.toml or Manifest.toml, or of Julia) and compiles it anew, so the stamp does not fire
        there; this case is the stamp's own refusal of a project file, by name."""
        files = [(f, sha(f)) for f in sources() if not f.endswith("Manifest.toml")]
        k = next(i for i, (f, _) in enumerate(files) if f.endswith("window_validation/Project.toml"))
        files[k] = (files[k][0], hashlib.sha256(b"name = \"DevcutMeshWorker\"\n").hexdigest())
        with self.assertRaises(mesh.MesherImageRefused) as e:
            mesh.check_image(line(files))
        self.assertIn("MESHER-IMAGE-STALE: %s:" % files[k][0], str(e.exception))

    def test_another_julia_an_absent_file_and_no_line_are_refused(self):
        f = sources()[0]
        for bad, word in ((line([(f, sha(f))], now="1.12.6"), "the image's Julia"),
                          (line([("cpw3d_surface/window_validation/no-such-file.jl", "0" * 64)]), "the file's absent"),
                          (line([]), "names no file")):
            with self.assertRaises(mesh.MesherImageRefused) as e:
                mesh.check_image(bad)
            self.assertIn(word, str(e.exception))
        with self.assertRaises(mesh.MesherImageRefused) as e:
            mesh.check_image(None)
        self.assertIn("MESHER-IMAGE-ABSENT", str(e.exception))

    def test_the_image_lists_every_file_its_sources_include(self):
        listed = sources()
        self.assertIn("surface_response_library/devcut/mesher.jl", listed)
        self.assertIn("cpw3d_surface/window_validation/Manifest.toml", listed)
        for f in [f for f in listed if f.endswith(".jl")]:
            with open(os.path.join(mesh.EXAMPLES, f)) as g:
                text = g.read()
            for inc in re.findall(r'^\s*include\(\s*"([^"]+\.jl)"\s*\)', text, re.M):   # a literal name: beside the file
                self.assertIn(os.path.normpath(os.path.join(os.path.dirname(f), inc)), listed, (f, inc))
        with open(os.path.join(mesh.HERE, "mesher.jl")) as g:   # mesher.jl includes its two meshers by joined paths
            text = g.read()
        self.assertIn('include(joinpath(M, "PolygonWindowMesh.jl"))', text)
        self.assertIn('"mesh_thin_window.jl"', text)

    def test_the_worker_starts_from_the_image(self):
        self.assertTrue(mesh.MESHER_LAUNCHER.endswith("mesher_image.jl") and os.path.isfile(mesh.MESHER_LAUNCHER))
        with open(mesh.MESHER_LAUNCHER) as f:
            self.assertIn("using DevcutMeshWorker", f.read())
        with open(os.path.join(mesh.WINDOW_MESHER, "Project.toml")) as f:
            self.assertRegex(f.read(), r'^name = "DevcutMeshWorker"\nuuid = "[0-9a-f-]{36}"\n')


if __name__ == "__main__":
    unittest.main()
