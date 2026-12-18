"""Exercise the release CLI against actual featureCounts, HTSeq and bedtools."""

import argparse
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import HTSeq
import pysam

from compare_counts import compare, read_table

ROOT = Path(__file__).resolve().parents[2]
HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n"


def run(*cmd, stdout=None):
    result = subprocess.run(cmd, text=True, stdout=stdout or subprocess.PIPE,
                            stderr=subprocess.PIPE)
    if result.returncode:
        raise RuntimeError(f"{cmd} failed: {result.stderr}")
    return (result.stdout or "") + result.stderr


def record(name, pos, flag=0, mapq=60, cigar="10M", mate=0, tlen=0, tags=""):
    n = sum(int(v) for v in re.findall(r"(\d+)[MIS=X]", cigar))
    return (f"{name}\t{flag}\tchr1\t{pos}\t{mapq}\t{cigar}\t"
            f"{'=' if mate else '*'}\t{mate}\t{tlen}\t{'A'*n}\t{'I'*n}{tags}\n")


def suite(binary, root):
    if HTSeq.__version__ != "2.0.5" or "v2.1.1" not in run("featureCounts", "-v"):
        raise RuntimeError("expected HTSeq 2.0.5 and featureCounts 2.1.1")
    if "v2.31.1" not in run("bedtools", "--version"):
        raise RuntimeError("expected bedtools 2.31.1")
    genes = ROOT / "tests/fixtures/genes.gtf"
    basic = ROOT / "tests/fixtures/reads.sam"
    actual, expected = root / "actual", root / "expected"
    failures = []
    checks = 0

    def check(name, suffix="", tolerance="0"):
        nonlocal checks
        checks += 1
        print(name, flush=True)
        if compare(Path(str(actual) + suffix), Path(str(expected) + suffix), tolerance):
            failures.append(name)

    def fc(reads, *options, annotation=genes):
        args = ("-a", annotation, *options)
        run("featureCounts", "-T", "1", *args, "-o", expected, reads)
        run(binary, "featurecounts", *args, "-o", actual, reads)
        label = f"featureCounts {reads.name} {' '.join(options)}"
        check(label, tolerance="0.005" if "--fraction" in options else "0")
        check(label + " summary", ".summary")

    def ht(reads, *options):
        args = ("-r", "pos", "-s", "no", *options)
        with expected.open("w") as out:
            run(sys.executable, "-m", "HTSeq.scripts.count", "-f", reads.suffix[1:],
                *args, reads, genes, stdout=out)
        run(binary, "htseq", *args, reads, genes, "-c", actual)
        check(f"HTSeq {reads.name} {' '.join(options)}", tolerance="0.000001")

    def sam(name, *records):
        path = root / (name + ".sam")
        path.write_text(HEADER + "".join(records))
        return path

    fc(basic)
    ht(basic)
    mixed = sam("mixed", record("a", 101, mapq=255), record("b", 121, mapq=2),
                record("split", 291, cigar="10M200N10M"), record("dup", 601, 1024),
                record("rev", 901, 16), record("outside", 1201))
    bam = root / "mixed.bam"
    with pysam.AlignmentFile(str(mixed), "r") as src, pysam.AlignmentFile(
            str(bam), "wb", template=src) as dest:
        for read in src:
            dest.write(read)
    for reads in (mixed, bam):
        fc(reads, "-Q", "10", "--ignoreDup")
        ht(reads)
    for mode in ("intersection-strict", "intersection-nonempty"):
        ht(mixed, "-m", mode)
    no_header = root / "headerless.sam"
    no_header.write_text(mixed.read_text()[len(HEADER):])
    # The reference requires a dictionary. Compare with the same records
    # including @SQ, then exercise Kira on the headerless representation.
    with expected.open("w") as out:
        run(sys.executable, "-m", "HTSeq.scripts.count", "-f", "sam", "-r", "pos",
            "-s", "no", mixed, genes, stdout=out)
    run(binary, "htseq", "-r", "pos", "-s", "no", no_header, genes, "-c", actual)
    check("headerless SAM vs HTSeq on equivalent headered SAM")
    paired = sam("paired", record("x", 101, 99, mate=201, tlen=110),
                 record("y", 131, 99, mate=241, tlen=120),
                 record("x", 201, 147, mate=101, tlen=-110),
                 record("y", 241, 147, mate=131, tlen=-120))
    ht(paired)
    fc(paired, "-p")
    fc(paired, "-p", "--countReadPairs", "-B", "-C", "-P", "-d", "100", "-D", "115")
    multi = sam("multi", record("m", 101, tags="\tNH:i:2\tHI:i:1"),
                record("m", 901, 256, tags="\tNH:i:2\tHI:i:2"))
    fc(multi)
    fc(multi, "-M", "--fraction")
    fc(multi, "-M", "--primary")
    ht(multi)
    ht(multi, "--nonunique", "fraction")
    alt = sam("paired_multi",
              record("alt", 101, 99, mate=201, tlen=110, tags="\tNH:i:2\tHI:i:1"),
              record("alt", 201, 147, mate=101, tlen=-110, tags="\tNH:i:2\tHI:i:1"),
              record("alt", 901, 355, mate=1001, tlen=110, tags="\tNH:i:2\tHI:i:2"),
              record("alt", 1001, 403, mate=901, tlen=-110, tags="\tNH:i:2\tHI:i:2"))
    fc(alt, "-p", "--countReadPairs", "--primary", "-M")
    fc(alt, "-p", "--countReadPairs", "-M", "--fraction")
    redundant = root / "overlap.gtf"
    redundant.write_text(genes.read_text() +
                         'chr1\ttest\texon\t106\t200\t.\t+\t.\tgene_id "G3";\n')
    fc(multi, "-M", "-O", "--fraction", annotation=redundant)
    fc(multi, "-M", "--largestOverlap", annotation=redundant)
    fc(multi, "-M", "--fracOverlap", "0.8", annotation=redundant)
    fc(multi, "-M", "--fracOverlapFeature", "0.04", annotation=redundant)
    fc(mixed, "--fracOverlapFeature", "0.04")
    fc(mixed, "--fracOverlapFeature", "0.06")
    # Both formats must return exactly the records overlapping the region.
    # Compare against independently fetched records from htslib.
    for csi in (False, True):
        pysam.index(*(["-c"] if csi else []), str(bam))
        subset = root / "region.sam"
        with pysam.AlignmentFile(str(bam), "rb") as source, pysam.AlignmentFile(
                str(subset), "w", template=source) as target:
            for read in source.fetch("chr1", 100, 151):
                target.write(read)
        args = ("--annotation", genes, "--unit", "alignment")
        run(binary, "count", "--bam", subset, *args, "--output", expected)
        run(binary, "count", "--bam", bam, *args, "--region", "chr1:101-151", "--output", actual)
        check("htslib fetch " + ("CSI" if csi else "BAI"))
        Path(str(bam) + (".csi" if csi else ".bai")).unlink()
    fasta = root / "reference.fa"
    fasta.write_text(">chr1\n" + "A" * 4000 + "\n")
    pysam.faidx(str(fasta))
    cram = root / "mixed.cram"
    with pysam.AlignmentFile(str(bam), "rb") as source, pysam.AlignmentFile(
            str(cram), "wc", template=source, reference_filename=str(fasta)) as target:
        for read in source:
            target.write(read)
    run(binary, "count", "--bam", mixed, "--annotation", genes, "--output", expected)
    run(binary, "count", "--bam", cram, "--annotation", genes, "--reference", fasta,
        "--output", actual)
    check("htslib CRAM vs source SAM")
    # bedtools returns one row per intersecting exon. Collapse to read/gene
    # pairs before counting so a junction read hits the same gene only once.
    rows = run("bedtools", "intersect", "-a", bam, "-b", genes, "-bed", "-split",
               "-wa", "-wb").splitlines()
    hits = {(line.split("\t")[3], re.search('gene_id "([^"]+)"', line)[1]) for line in rows}
    expected.write_text("".join(f"{gene}\t{sum(g == gene for _, g in hits)}\n"
                                for gene in ("G1", "G2")))
    run(binary, "htseq", "-r", "pos", "-s", "no", "-a", "0", bam, genes, "-c", actual)
    counts = read_table(actual)[1]
    actual.write_text("".join(f"{g}\t{v[0]}\n" for g, v in counts.items() if not g.startswith("__")))
    check("bedtools split BAM, distinct read/gene")
    if failures:
        raise RuntimeError(f"{len(failures)}/{checks} comparisons failed: {failures}")
    print(f"Passed {checks} comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kira-bin", required=True, type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        suite(args.kira_bin.resolve(), Path(tmp))
