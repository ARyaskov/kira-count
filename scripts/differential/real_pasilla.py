"""Check two pasilla chromosome 4 libraries against featureCounts and pysam."""

import argparse
import gzip
from pathlib import Path
import tempfile

import pysam

from compare_counts import compare, read_table
from real_airway import native_oracle, run, verify_files


INPUTS = {
    "dm3_chr4.fa": "45706f559827cb720e24d856493b4e9f64b29f0359cdcd3f1b66fa527c6db12b",
    "refGene.txt.gz": "1860f5190252d24c7c3ce529b35911057b093b7960b465ef59fb4e51bc6be77e",
    "untreated1_chr4.bam": "1ce9010d96ecccf284e1f617ccb93f429252be49a6210d5608dab389cd717c17",
    "untreated3_chr4.bam": "56d90c075b3cec46645240a02fc8cb13fdf22e72899cc863a7ea60024f335650",
}


def annotation(source, target):
    """UCSC refGene exon starts are zero-based, exon ends exclusive."""
    with gzip.open(source, "rt") as rows, target.open("w") as out:
        for line in rows:
            fields = line.rstrip().split("\t")
            if fields[2] != "chr4":
                continue
            starts, ends = (v.rstrip(",").split(",") for v in fields[9:11])
            if not len(starts) == len(ends) == int(fields[8]):
                raise ValueError(f"Invalid exon count for {fields[1]}")
            for start, end in zip(starts, ends):
                out.write(f"chr4\trefGene\texon\t{int(start)+1}\t{end}\t.\t{fields[3]}\t.\t"
                          f'gene_id "{fields[12]}"; transcript_id "{fields[1]}";\n')


def write_cram(bam, fasta, destination):
    # The supplied FASTA contains only chr4. All records and mapped mates
    # must be on that contig before we can project the dictionary safely.
    with pysam.AlignmentFile(bam) as reader:
        source_id = reader.get_tid("chr4")
        if source_id < 0:
            raise ValueError("Missing chr4")
        header = reader.header.to_dict()
        header["SQ"] = [header["SQ"][source_id]]
        with pysam.AlignmentFile(destination, "wc", header=header,
                                 reference_filename=str(fasta)) as writer:
            for record in reader:
                if record.reference_id != source_id or record.next_reference_id not in (-1, source_id):
                    raise ValueError(f"Cannot project {record.query_name} onto chr4")
                projected = pysam.AlignedSegment.fromstring(record.to_string(), writer.header)
                writer.write(projected)


def check(left, right):
    if compare(left, right):
        raise ValueError(f"Mismatch between {left.name} and {right.name}")


def validate(binary, data, work):
    verify_files(data, INPUTS)
    version = run(["featureCounts", "-v"], data)
    if "2.1.1" not in version.stdout + version.stderr:
        raise ValueError("Expected featureCounts 2.1.1")
    gtf = work / "chr4.gtf"
    annotation(data / "refGene.txt.gz", gtf)
    bams = [name for name in INPUTS if name.endswith(".bam")]
    options = [arg for name in bams for arg in ("--bam", name)]
    native_oracle([data / name for name in bams], gtf, work / "oracle")
    run([binary, "count", "--unit", "alignment", "--annotation", gtf, *options],
        data, work / "native")
    check(work / "oracle", work / "native")
    fasta = work / "chr4.fa"
    fasta.write_bytes((data / "dm3_chr4.fa").read_bytes())
    pysam.faidx(str(fasta))
    for bam in bams:
        paired = bam.startswith("untreated3")
        flags = ["-p", "--countReadPairs"] if paired else []
        for strand in ("0", "1", "2"):
            args = ["-T", "1", *flags, "-s", strand, "-a", gtf]
            for command, name in [(["featureCounts"], "reference"), ([binary, "featurecounts"], "candidate")]:
                run([*command, *args, "-o", work / name, bam], data)
            check(work / "reference", work / "candidate")
            check(work / "reference.summary", work / "candidate.summary")
            _, counts, _ = read_table(work / "reference")
            print("MATCH", bam, strand, len(counts), sum(row[0] for row in counts.values()), flush=True)
        cram = work / "chr4.cram"
        write_cram(data / bam, fasta, cram)
        args = [binary, "count", "--unit", "alignment", "--annotation", gtf]
        run([*args, "--bam", bam], data, work / "bam.tsv")
        run([*args, "--bam", cram, "--reference", fasta], data, work / "cram.tsv")
        check(work / "bam.tsv", work / "cram.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kira-bin", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    config = parser.parse_args()
    with tempfile.TemporaryDirectory() as scratch:
        validate(config.kira_bin.resolve(), config.data.resolve(), Path(scratch))
