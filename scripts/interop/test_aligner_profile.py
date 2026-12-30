import hashlib
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).with_name("aligner_profile.py")


class AlignerProfileTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.fasta = self.root / "ref.fa"
        self.fasta.write_text(">chr1\n" + "ACGT" * 30 + "\n", encoding="ascii")
        self.sam = self.root / "in.sam"
        self.out = self.root / "out.sam"
        self.header = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:120\n"

    def run_adapter(self, body, header=None, *options):
        self.sam.write_text((header or self.header) + body, encoding="ascii")
        return subprocess.run(
            [sys.executable, str(SCRIPT), "--fasta", str(self.fasta), "--input", str(self.sam),
             "--output", str(self.out), "--observed-alignments", *options], capture_output=True, text=True,
        )

    def test_single_end_loci_reference_and_supplementary(self):
        checksum = hashlib.md5(b"ACGT" * 30, usedforsecurity=False).hexdigest()
        header = self.header.replace("LN:120", f"LN:120\tM5:{checksum}")
        result = self.run_adapter(
            "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tZZ:Z:keep\n"
            "r\t256\tchr1\t5\t20\t4M\t*\t0\t0\tACGT\tIIII\n"
            "r\t2048\tchr1\t9\t20\t4M\t*\t0\t0\tACGT\tIIII\tSA:Z:keep\n",
            header,
            "--require-m5",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = self.out.read_text().splitlines()
        self.assertEqual(lines[1], header.splitlines()[1])
        self.assertTrue(lines[2].endswith("ZZ:Z:keep\tNH:i:2\tHI:i:1"))
        self.assertTrue(lines[3].endswith("NH:i:2\tHI:i:2"))
        self.assertTrue(lines[4].endswith("SA:Z:keep"))

    def test_missing_checksum_stays_unverified(self):
        body = "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        for sequence in ("ACGT" * 30, "T" + ("ACGT" * 30)[1:]):
            with self.subTest(sequence=sequence[:4]):
                self.fasta.write_text(f">chr1\n{sequence}\n", encoding="ascii")
                strict = self.run_adapter(body, self.header, "--require-m5")
                self.assertNotEqual(strict.returncode, 0)
                self.assertIn("missing producer @SQ M5", strict.stderr)
                self.assertFalse(self.out.exists())
                permissive = self.run_adapter(body)
                self.assertEqual(permissive.returncode, 0, permissive.stderr)
                self.assertIn("remain unverified", permissive.stderr)
                self.assertEqual(self.out.read_text().splitlines()[1], self.header.splitlines()[1])
                self.out.unlink()

    def test_matching_names_and_lengths_do_not_override_checksum_mismatch(self):
        body = "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        different = b"T" + (b"ACGT" * 30)[1:]
        checksum = hashlib.md5(different, usedforsecurity=False).hexdigest()
        header = self.header.replace("LN:120", f"LN:120\tM5:{checksum}")
        result = self.run_adapter(body, header)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("@SQ M5 mismatch", result.stderr)
        self.assertFalse(self.out.exists())

    def test_reciprocal_pairs_receive_shared_locus_ids(self):
        result = self.run_adapter(
            "r\t99\tchr1\t1\t60\t4M\t=\t21\t24\tACGT\tIIII\n"
            "r\t147\tchr1\t21\t60\t4M\t=\t1\t-24\tACGT\tIIII\n"
            "r\t355\tchr1\t41\t20\t4M\t=\t61\t24\tACGT\tIIII\n"
            "r\t403\tchr1\t61\t20\t4M\t=\t41\t-24\tACGT\tIIII\n"
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.out.read_text().splitlines()[2:]
        self.assertTrue(all(row.endswith("NH:i:2\tHI:i:1") for row in rows[:2]))
        self.assertTrue(all(row.endswith("NH:i:2\tHI:i:2") for row in rows[2:]))

    def test_rejects_inconsistent_input_without_publishing(self):
        single = "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII"
        for body, header in [
            (single + "\tXA:Z:chr1,+5,4M,0;\n", None),
            (single + "\tNH:i:2\n", None),
            (single + "\n" + single.replace("r\t", "s\t", 1) + "\n" + single + "\n", None),
            (single + "\n", self.header.replace("LN:120", "LN:121")),
            (single.replace("chr1", "chr2") + "\n", None),
            ("r\t99\tchr1\t1\t60\t4M\t=\t21\t24\tACGT\tIIII\n"
             "r\t147\tchr1\t21\t60\t4M\t=\t2\t-24\tACGT\tIIII\n", None),
        ]:
            with self.subTest(body=body):
                result = self.run_adapter(body, header)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(self.out.exists())

    def test_read_groups_preserve_hit_indices_in_arbitrary_order(self):
        primary = "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII"
        secondary = "r\t256\tchr1\t21\t60\t4M\t*\t0\t0\tACGT\tIIII"
        result = self.run_adapter(primary + "\tRG:Z:a\n" + primary + "\tRG:Z:b\n"
                                  + secondary + "\tRG:Z:a\tHI:i:1\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.out.read_text().splitlines()[2:]
        self.assertTrue(rows[0].endswith("NH:i:2\tHI:i:2"))
        self.assertTrue(rows[1].endswith("NH:i:1\tHI:i:1"))
        self.assertTrue(rows[2].endswith("HI:i:1\tNH:i:2"))

    def test_late_collation_and_resource_failures_are_atomic(self):
        scratch = self.root / "scratch"
        scratch.mkdir()
        row = "{}\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        body = "".join(row.format(i) for i in range(10000))
        for data, options in [
            (body + row.format(0), ["--memory-limit", "1M"]),
            (body, ["--max-temporary-bytes", "64"]),
            (body, ["--max-bytes-per-template", "64"]),
            (row.format(0) * 2, ["--max-records-per-template", "1"]),
            (row.format(0).rstrip() + "\tHI:i:0\n", []),
        ]:
            result = self.run_adapter(data, self.header, "--tmp-dir", str(scratch), *options)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(self.out.exists())
            self.assertEqual(list(scratch.iterdir()), [])

    def test_output_cannot_be_overwritten(self):
        self.out.write_text("keep")
        result = self.run_adapter("r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.out.read_text(), "keep")

    @unittest.skipUnless(os.environ.get("KIRA_ALIGNER_BIN") and os.environ.get("KIRA_COUNT_BIN"),
                         "set KIRA_ALIGNER_BIN and KIRA_COUNT_BIN for the real integration")
    def test_real_aligner_and_count_sam_bam_cram(self):
        import pysam

        rng = random.Random(814)
        sequence = "".join(rng.choice("ACGT") for _ in range(2000))
        self.fasta.write_text(">chr1\n" + sequence + "\n", encoding="ascii")
        pysam.faidx(str(self.fasta))
        reads = self.root / "reads.fq"
        placements = {"r1": (500, 600), "r2": (1500, 1600), "r3": (1510, 1610)}
        reads.write_text("".join(
            f"@{name}\n{sequence[start:end]}\n+\n{'I' * (end - start)}\n"
            for name, (start, end) in placements.items()
        ))
        index = self.root / "ref.kiraidx"
        subprocess.run([os.environ["KIRA_ALIGNER_BIN"], "index", str(self.fasta), "-o", str(index)], check=True)
        subprocess.run([os.environ["KIRA_ALIGNER_BIN"], "mem", "--index", str(index), "-a",
                        str(self.fasta), str(reads), "-o", str(self.sam)], check=True)
        with pysam.AlignmentFile(self.sam, "r") as source:
            checksum = hashlib.md5(sequence.encode("ascii"), usedforsecurity=False).hexdigest()
            self.assertEqual(source.header.to_dict()["SQ"][0]["M5"], checksum)
            observed = {
                record.query_name: (record.reference_start, record.reference_end)
                for record in source if not record.is_secondary and not record.is_supplementary
            }
            self.assertEqual(observed, placements)
        different = self.root / "different.fa"
        other_base = "A" if sequence[0] != "A" else "C"
        different.write_text(f">chr1\n{other_base}{sequence[1:]}\n", encoding="ascii")
        wrong_fasta = subprocess.run(
            [sys.executable, str(SCRIPT), "--fasta", str(different), "--input", str(self.sam),
             "--output", str(self.out), "--observed-alignments"], capture_output=True, text=True,
        )
        self.assertNotEqual(wrong_fasta.returncode, 0)
        self.assertIn("M5 mismatch", wrong_fasta.stderr)
        self.assertFalse(self.out.exists())
        subprocess.run([sys.executable, str(SCRIPT), "--fasta", str(self.fasta), "--input", str(self.sam),
                        "--output", str(self.out), "--observed-alignments", "--require-m5"], check=True)
        annotation = self.root / "genes.gtf"
        annotation.write_text(
            'chr1\ttest\texon\t501\t501\t.\t+\t.\tgene_id "A";\n'
            'chr1\ttest\texon\t1550\t1550\t.\t+\t.\tgene_id "B";\n'
            'chr1\ttest\texon\t601\t601\t.\t+\t.\tgene_id "C";\n'
        )
        paths = [self.out]
        for extension, mode in [("bam", "wb"), ("cram", "wc")]:
            path = self.root / f"reads.{extension}"
            with pysam.AlignmentFile(self.out, "r") as source:
                with pysam.AlignmentFile(path, mode, header=source.header,
                                         reference_filename=str(self.fasta)) as dest:
                    for record in source:
                        dest.write(record)
            paths.append(path)
        for path in paths:
            reference = ["--reference", str(self.fasta)] if path.suffix == ".cram" else []
            output = subprocess.run(
                [os.environ["KIRA_COUNT_BIN"], "count", "--bam", str(path), "--annotation", str(annotation),
                 *reference, "--unit", "alignment", "--multimapping", "loci"],
                check=True, capture_output=True, text=True,
            )
            self.assertEqual(output.stdout, "A\t1\nB\t2\nC\t0\n", f"{path}: {output.stderr}")


if __name__ == "__main__":
    unittest.main()
