import contextlib
import io
from pathlib import Path
import tempfile
import unittest

from compare_counts import TableError
from expanded import check_table, validate_named_table


class ExpandedComparisonTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        root = Path(self.temp.name)
        self.oracle = root / "oracle.tsv"
        self.observed = root / "observed.tsv"
        self.oracle.write_text("feature\tS1\tS2\ng1\t1\t2\ng2\t3\t8\ng3\t10\t13\n")

    def test_complete_labelled_permutation_passes(self):
        self.observed.write_text("feature\tS2\tS1\ng3\t13\t10\ng2\t8\t3\ng1\t2\t1\n")
        with contextlib.redirect_stdout(io.StringIO()):
            check_table("native", self.oracle, self.observed, 2)

    def test_header_only_permutation_or_changed_cell_fails(self):
        for table, row in [
            (self.oracle.read_text().replace("S1\tS2", "S2\tS1"), "g1"),
            (self.oracle.read_text().replace("g2\t3\t8", "g2\t4\t8"), "g2"),
        ]:
            with self.subTest(row=row):
                self.observed.write_text(table)
                with contextlib.redirect_stdout(io.StringIO()) as output:
                    with self.assertRaisesRegex(TableError, "native disagrees"):
                        check_table("native", self.oracle, self.observed, 2)
                self.assertIn(f"MISMATCH {row}", output.getvalue())

    def test_matching_tables_must_include_all_samples_and_genes(self):
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(TableError, "sample count"):
                check_table("native", self.oracle, self.oracle, 3)
        with self.assertRaisesRegex(TableError, "sample labels"):
            validate_named_table(self.oracle, ["S1", "S3"], {"g1", "g2", "g3"})
        with self.assertRaisesRegex(TableError, "missing features.*g4"):
            validate_named_table(self.oracle, ["S1", "S2"], {"g1", "g2", "g3", "g4"})


if __name__ == "__main__":
    unittest.main()
