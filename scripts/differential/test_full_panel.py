import tempfile
from pathlib import Path
import unittest

from full_panel import compare_full


class FullPanelTest(unittest.TestCase):
    def test_distinguishes_changed_values_exon_linkage_and_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right = Path(tmp) / "left", Path(tmp) / "right"
            header = "Geneid\tChr\tStart\tEnd\tStrand\tLength\tx.bam\n"
            row = "G\ta;b\t1;4\t6;9\t+;-\t12\t7\n"
            summary = "Status\tx.bam\nAssigned\t7\n"
            left.write_text(header + row)
            left.with_suffix(".summary").write_text(summary)
            right.write_text(header + "G\tb;a\t4;1\t9;6\t-;+\t12\t7\n")
            right.with_suffix(".summary").write_text(summary)
            compare_full(left, right, "x.bam")
            for changed, statuses in [
                (row.replace("7", "8"), summary),
                (row.replace("a;b", "b;a"), summary),
                (row, summary.replace("7", "6")),
            ]:
                right.write_text(header + changed)
                right.with_suffix(".summary").write_text(statuses)
                with self.assertRaises(ValueError):
                    compare_full(left, right, "x.bam")
