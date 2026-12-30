"""Unit tests for compare_counts.py: false-pass canaries and true matches.

Each case runs the script as a subprocess on a fresh temporary pair of
tables and checks the exit code (0 = match, nonzero = mismatch or error).

Run with:
    python -m unittest discover -s scripts/differential -p "test_*.py"
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("compare_counts.py")


class CompareCountsTests(unittest.TestCase):
    """Canary cases: every deliberately wrong table must fail."""

    def run_compare(self, a: str, b: str, tol: str | None = None) -> int:
        with tempfile.TemporaryDirectory() as tmp:
            path_a = Path(tmp) / "a.tsv"
            path_b = Path(tmp) / "b.tsv"
            path_a.write_text(a, encoding="utf-8", newline="\n")
            path_b.write_text(b, encoding="utf-8", newline="\n")
            cmd = [sys.executable, str(SCRIPT), str(path_a), str(path_b)]
            if tol is not None:
                cmd += ["--tol", tol]
            return subprocess.run(cmd, check=False).returncode

    def test_align_samples_by_name(self):
        a = "feature\tA\tB\ng\t1\t2\n"
        self.assertEqual(self.run_compare(a, "feature\tB\tA\ng\t2\t1\n"), 0)
        self.assertEqual(self.run_compare(a, "feature\tB\tA\ng\t1\t2\n"), 1)
        self.assertEqual(self.run_compare(a, a.replace("A", "X")), 1)

    def test_invalid_identical_inputs_fail(self):
        for data in ("a\tNaN", "a\tInf", "a\t-1", "a\t1\nb\t1\t2",
                     "feature\tx\tx\na\t1\t2", "Status\ta\tb\nAssigned\t1"):
            self.assertEqual(self.run_compare(data, data), 1)
        for tol in ("NaN", "-1", "Inf"):
            self.assertEqual(self.run_compare("a\t1", "a\t1", tol), 1)

    def test_exact_large_integers(self):
        self.assertEqual(self.run_compare("a\t9007199254740993", "a\t9007199254740992"), 1)

    def test_identical_multi_column_tables_match(self):
        table = "feature\tS1\tS2\nG1\t3\t4\nG2\t1\t2\n"
        self.assertEqual(self.run_compare(table, table), 0)

    def test_first_sample_column_change_fails(self):
        # Regression: only the last column used to be compared, so a
        # changed FIRST sample column used to pass silently.
        self.assertEqual(
            self.run_compare("feature\tS1\tS2\nG1\t3\t4\n", "feature\tS1\tS2\nG1\t9\t4\n"),
            1,
        )

    def test_last_column_change_fails(self):
        self.assertEqual(
            self.run_compare("feature\tS1\tS2\nG1\t3\t4\n", "feature\tS1\tS2\nG1\t3\t9\n"),
            1,
        )

    def test_duplicate_feature_rows_fail(self):
        # Regression: duplicate rows used to overwrite each other and pass.
        self.assertEqual(self.run_compare("G1\t1\nG1\t2\n", "G1\t1\nG1\t2\n"), 1)

    def test_empty_tables_fail(self):
        # Regression: two empty tables used to print `OK: 0 feature(s)`.
        self.assertEqual(self.run_compare("", ""), 1)

    def test_wrong_single_column_value_fails(self):
        self.assertEqual(self.run_compare("G1\t4\nG2\t1\n", "G1\t3\nG2\t1\n"), 1)

    def test_featurecounts_shape_full_vector_compared(self):
        # Geneid-style metadata prefix: counts follow the six metadata
        # columns, and the whole vector per feature is compared.
        a = "# Program:x\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tS1\nG1\tchr1\t100\t399\t+\t300\t2\n"
        self.assertEqual(self.run_compare(a, a), 0)
        changed = a.replace("\t300\t2\n", "\t300\t5\n")
        self.assertEqual(self.run_compare(a, changed), 1)

    def test_featurecounts_each_metadata_field_is_compared_by_gene(self):
        header = "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1\tS2\n"
        rows = "A\tchr1;chr1\t101;501\t300;700\t+;+\t400\t2\t4\nB\tchr2\t1\t10\t-\t10\t3\t5\n"
        table = header + rows
        self.assertEqual(self.run_compare(table, header + "\n".join(reversed(rows.strip().split("\n"))) + "\n"), 0)
        for old, new in (("chr1", "chr3"), ("101;501", "102;501"),
                         ("300;700", "301;700"), ("+;+", "+;-"), ("400", "401")):
            with self.subTest(field=old):
                self.assertEqual(self.run_compare(table, table.replace(old, new)), 1)
        self.assertEqual(self.run_compare(table, table.replace("Start\tEnd", "End\tStart")), 1)

    def test_featurecounts_metadata_tuples_are_order_independent(self):
        header = "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1\n"
        original = header + "A\tchr1;chr2;chr1\t1;5;1\t3;6;3\t+;-;+\t5\t2\n"
        reordered = header + "A\tchr1;chr1;chr2\t1;1;5\t3;3;6\t+;+;-\t5\t2\n"
        self.assertEqual(self.run_compare(original, reordered), 0)
        # Swapping only one axis must not silently reassign an exon coordinate.
        crossed = header + "A\tchr2;chr1;chr1\t1;5;1\t3;6;3\t+;-;+\t5\t2\n"
        self.assertEqual(self.run_compare(original, crossed), 1)
        removed_duplicate = header + "A\tchr1;chr2\t1;5\t3;6\t+;-\t5\t2\n"
        self.assertEqual(self.run_compare(original, removed_duplicate), 1)

    def test_invalid_featurecounts_metadata_is_rejected_even_on_both_sides(self):
        header = "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1\n"
        for row in ("A\tchr1;chr2\t1\t2;3\t+;-\t3\t1\n",
                    "A\tchr1\t0\t3\t+\t3\t1\n",
                    "A\tchr1\t3\t2\t+\t3\t1\n",
                    "A\tchr1\t1\t2\t\t3\t1\n"):
            with self.subTest(row=row):
                self.assertEqual(self.run_compare(header + row, header + row), 1)

    def test_malformed_numeric_cell_fails(self):
        # Regression: non-numeric rows used to be skipped into a false pass.
        self.assertEqual(self.run_compare("G1\t3\n", "G1\tnot-a-number\n"), 1)

    def test_tolerance_is_applied_per_count(self):
        self.assertEqual(self.run_compare("G1\t1.0\t2.0\n", "G1\t1.4\t2.4\n", "0.5"), 0)
        self.assertEqual(self.run_compare("G1\t1.0\t2.0\n", "G1\t1.6\t2.0\n", "0.5"), 1)


if __name__ == "__main__":
    unittest.main()
