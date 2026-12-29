# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Unit tests of scripts/check-csv-text-cells on planted tables (stdlib unittest only).

Run: python3 -m unittest discover -s scripts -p 'test_*.py' -v
"""

import contextlib
import importlib.machinery
import importlib.util
import io
import os
import tempfile
import unittest

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "check-csv-text-cells")


def load_script():
    loader = importlib.machinery.SourceFileLoader("check_csv_text_cells", SCRIPT)
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


CHECK = load_script()

# Hand-made words of a digest's form (64 lowercase hexadecimal digits).
DIGEST_WITH_LETTERS = ("27e8" + "ab12cd34ef56" * 6)[:64]
DIGEST_OF_PI = "314e159265358979323846264338327950288419716939937510582097494459"


class CheckCsvTextCellsTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)

    def table(self, lines, name="table.csv"):
        path = os.path.join(self.dir.name, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        return path

    def reports(self, column, header="label"):
        """The report lines of a one-column table holding the cells COLUMN (padded as the
        tables of a run pad a text cell)."""
        return CHECK.check_table(self.table(["%12s" % header] + ["%12s" % c for c in column]))

    def test_number_like_label_among_words_is_reported(self):
        out = self.reports(["alpha", "1e5", "beta"])
        self.assertEqual(len(out), 1)
        self.assertIn("1 cells read as numbers and 2 words", out[0])

    def test_bare_digest_with_letters_is_reported(self):
        out = self.reports([DIGEST_WITH_LETTERS, "-"], header="key")
        self.assertEqual(len(out), 1)
        self.assertIn("a word that begins like a number", out[0])

    def test_prefixed_digest_is_not_reported(self):
        cells = ["sha256:" + DIGEST_WITH_LETTERS, "sha256:" + DIGEST_OF_PI, "-", ""]
        self.assertEqual(self.reports(cells, header="key"), [])

    def test_clean_numeric_column_is_not_reported(self):
        cells = ["0", "+1.000000000000e+00", "-2.5e-07", "3", "nan", "inf", "-inf"]
        self.assertEqual(self.reports(cells, header="value (J)"), [])

    def test_main_returns_one_on_a_report_and_zero_on_a_clean_tree(self):
        self.table(["id,label", "1,alpha", "2,beta"], name="clean.csv")
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            self.assertEqual(CHECK.main([self.dir.name]), 0)
        self.assertIn("1 tables read, 0 columns reported", printed.getvalue())
        os.makedirs(os.path.join(self.dir.name, "diagnostics"))
        self.table(["label", "alpha", "1e5"], name=os.path.join("diagnostics", "planted.csv"))
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            self.assertEqual(CHECK.main([self.dir.name]), 1)
        self.assertIn("2 tables read, 1 columns reported", printed.getvalue())

    def test_digest_of_decimal_digits_and_an_e_is_reported_alone(self):
        # Python's float reads it as inf: a strict reading refuses its 60-digit exponent.
        out = self.reports([DIGEST_OF_PI], header="key")
        self.assertEqual(len(out), 1)
        self.assertIn("a word that begins like a number: '%s'" % DIGEST_OF_PI, out[0])

    def test_overflowing_or_long_exponent_among_numbers_is_reported(self):
        for word in ("1e2147483648", "1e4294967295", "1e999", "-2.5E+1000", "1e-1000",
                     "0e123456789"):
            with self.subTest(word=word):
                out = self.reports(["1.0", word, "2.0"], header="value")
                self.assertEqual(len(out), 1)
                self.assertIn("a word that begins like a number: '%s'" % word, out[0])
        self.assertEqual(self.reports(["1e308", "1e-400", "-1.5e+099"]), [])

    def test_missing_and_non_finite_words_among_words_are_reported(self):
        for word in ("nan", "inf", "-Infinity", "NA", "NULL", "None", "N/A", "#N/A", "<NA>"):
            with self.subTest(word=word):
                out = self.reports(["alpha", word, "beta"])
                self.assertEqual(len(out), 1)
                self.assertIn("missing or non-finite numbers (first: '%s')" % word, out[0])

    def test_a_line_beginning_with_hash_is_read_as_a_row(self):
        out = CHECK.check_table(self.table(["value", "1.0", "# a note", "2.0"]))
        self.assertEqual(len(out), 1)
        self.assertIn("2 cells read as numbers and 1 words (first: '# a note')", out[0])
        out = CHECK.check_table(self.table(["# a note", "value", "1.0"]))
        self.assertEqual(len(out), 1)
        self.assertIn("column 0 '# a note'", out[0])


if __name__ == "__main__":
    unittest.main()
