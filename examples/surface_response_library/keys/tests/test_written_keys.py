# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The written form of a key cell of our CSV output tables (CsvKey, palace/utils/tablecsv.hpp:
a full SHA-256 digest is written "sha256:<digits>"): every written digest of the fixture
test/data/csv-keys/words.txt reads as TEXT in pandas' read_csv (its C and python engines)
and in numpy's genfromtxt, each word alone in a one-column table, so that it is the first
word a reader tries. Each pandas read runs in its own process: a crash of the parser (as on
a bare digest such as 314e1592..., digits, e and an exponent that overflows) fails the case
instead of the runner. Without pandas (or numpy) the case is skipped and says so. The
fixture's two words that are not digests read as numbers (the reason no key column of ours
holds such a word bare); they are read here by Python's float alone.
Run from examples/surface_response_library: python3 -m unittest keys.tests.test_written_keys"""

import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest

FIXTURE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..",
                       "test", "data", "csv-keys", "words.txt")


def fixture_words():
    """The fixture's pairs (the bare word, the word as written)."""
    with open(FIXTURE) as f:
        return [tuple(line.split()) for line in f if line.strip() and not line.startswith("#")]


def written_digests():
    return [w for bare, w in fixture_words() if w != bare]


class WrittenKeys(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.dir.cleanup()

    def table(self, i, word):
        path = os.path.join(self.dir.name, "key-%d.csv" % i)
        with open(path, "w") as f:
            f.write("key\n%s\n" % word)
        return path

    def test_fixture(self):
        words = fixture_words()
        self.assertEqual(len(words), 8)
        self.assertEqual(len(written_digests()), 3)
        for bare, written in words:
            if written != bare:
                self.assertTrue(all(p.startswith("sha256:") and len(p) == 71 for p in written.split("+")))

    @unittest.skipUnless(importlib.util.find_spec("pandas"), "SKIPPED: pandas is not installed")
    def test_pandas_reads_every_written_digest_as_text(self):
        for i, word in enumerate(written_digests()):
            path = self.table(i, word)
            for engine in ("c", "python"):
                code = ("import pandas as pd; d = pd.read_csv(%r, engine=%r); "
                        "print(d['key'].dtype, d['key'][0])" % (path, engine))
                run = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True)
                self.assertEqual(run.returncode, 0, "%s (%s engine): %s" % (word, engine, run.stderr[-300:]))
                self.assertEqual(run.stdout.split(), ["object", word])

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "SKIPPED: numpy is not installed")
    def test_numpy_reads_every_written_digest_as_text(self):
        import numpy as np
        for i, word in enumerate(written_digests()):
            a = np.genfromtxt(self.table(i, word), delimiter=",", names=True, dtype=None, encoding="utf-8")
            self.assertEqual(a.dtype["key"].kind, "U", word)
            self.assertEqual(str(a["key"]), word)

    def test_the_words_that_are_not_digests_read_as_numbers(self):
        others = [w for bare, w in fixture_words() if w == bare and w[0].isdigit()]
        self.assertEqual(others, ["314e159265358979", "1e4294967295"])
        for word in others:
            self.assertEqual(float(word), float("inf"))


if __name__ == "__main__":
    unittest.main()
