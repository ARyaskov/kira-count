"""Regression tests for validation, independent of optional R/Bioconductor consumers."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from scanpy_seurat import inspect_mex

HERE = Path(__file__).parent


class TestSmoke(unittest.TestCase):
    def test_mex_different_axes_and_named_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "features.tsv").write_text("g1\tGene1\tGene Expression\ng2\tGene2\tGene Expression\ng3\tGene3\tGene Expression\n")
            (root / "barcodes.tsv").write_text("b2\nb1\n")
            path = root / "matrix.mtx"
            path.write_text("%%MatrixMarket matrix coordinate integer general\n3 2 2\n1 1 2\n3 2 5\n")
            genes, cells, values = inspect_mex(root)
            self.assertEqual(genes, ["g1", "g2", "g3"])
            self.assertEqual(cells, ["b2", "b1"])
            self.assertEqual(values, {(0, 0): 2, (2, 1): 5})
            path.write_text("%%MatrixMarket matrix coordinate real general\n3 2 1\n1 1 0.5\n")
            with self.assertRaises(ValueError):
                inspect_mex(root)

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_bulk_import_identifiers_and_invalid_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            counts = root / "counts.tsv"
            samples = root / "samples.tsv"
            samples.write_text("sample\tcondition\ns2\tB\ns1\tA\n")
            command = ["Rscript", str(HERE / "multiqc_desq2_edgeR.R"), str(counts),
                       str(samples), str(root), "--validate-only"]
            counts.write_text("g1\t3\t5\ng2\t4\t0\n__ambiguous\t1\t2\n")
            subprocess.run(command, check=True, capture_output=True)
            validated = root / "validated_counts.tsv"
            self.assertEqual(validated.read_text(), "feature\ts2\ts1\ng1\t3\t5\ng2\t4\t0\n")
            counts.write_text("feature\ts1\ts2\ng1\t5\t3\ng2\t0\t4\n")
            subprocess.run(command, check=True, capture_output=True)
            self.assertEqual(validated.read_text(), "feature\ts1\ts2\ng1\t5\t3\ng2\t0\t4\n")
            counts.write_text("g1\t0.5\t2\n")
            self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)


if __name__ == "__main__":
    unittest.main()
