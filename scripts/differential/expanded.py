#!/usr/bin/env python3
"""Compare stranded counters and alignment representations on pinned airway data."""

import argparse
from pathlib import Path
import re
import sys
import tempfile

import pysam

from compare_counts import TableError, compare, read_table
from real_airway import CHECKSUMS, native_oracle, run, verify_files


STRANDS = [("forward", "1", "yes"), ("reverse", "2", "reverse")]


def panel(data):
    expected = {}
    for line in CHECKSUMS.read_text(encoding="ascii").splitlines():
        checksum, name = line.split()
        if Path(name).name != name or name in expected:
            raise ValueError("invalid airway checksum manifest")
        expected[name] = checksum
    verify_files(data, expected)
    bams = sorted(name for name in expected if name.endswith(".bam"))
    gtfs = [name for name in expected if name.endswith(".gtf")]
    if len(bams) != 8 or len(gtfs) != 1:
        raise ValueError("airway manifest must name eight BAMs and one GTF")
    return bams, gtfs[0]


def require_version(command, expected, cwd):
    result = run(command, cwd)
    version = result.stdout + result.stderr
    if not re.search(rf"(?<![\d.]){re.escape(expected)}(?![\d.])", version):
        raise ValueError(f"{command[0]} {expected} is required, got {version.strip()!r}")
    print(f"VERSION {command[0]} {expected}")


def check_table(label, expected, actual, sample_count):
    print(f"COMPARE {label}", flush=True)
    if compare(expected, actual):
        raise TableError(f"{label} disagrees")
    samples, rows, _ = read_table(expected)
    nonzero = {name for name, values in rows.items() if any(values)}
    width = len(next(iter(rows.values())))
    if width != sample_count or (samples is not None and len(samples) != width):
        raise TableError(f"{label}: inconsistent sample count")
    total = sum(sum(values) for values in rows.values())
    assigned = (sum(rows["Assigned"]) if "Assigned" in rows else
                sum(sum(values) for name, values in rows.items() if not name.startswith("__")))
    print(f"RESULT {label} rows={len(rows)} samples={width} nonzero_rows={len(nonzero)} "
          f"assigned={assigned} table_sum={total}")


def stranded_profiles(binary, data, work, bams, gtf):
    require_version(["featureCounts", "-v"], "2.1.1", data)
    require_version(["htseq-count", "--version"], "2.0.5", data)
    for strand, fc_strand, ht_strand in STRANDS:
        fc = work / f"reference.{strand}.fc"
        kfc = work / f"kira.{strand}.fc"
        options = ["-T", "1", "-p", "--countReadPairs", "-a", gtf, "-s", fc_strand]
        run(["featureCounts", *options, "-o", str(fc), *bams], data)
        run([binary, "featurecounts", *options, "-o", str(kfc), *bams], data)
        check_table(f"featureCounts-{strand}", fc, kfc, len(bams))
        summary, kira_summary = (Path(str(path) + ".summary") for path in (fc, kfc))
        check_table(f"featureCounts-{strand}-summary", summary, kira_summary, len(bams))
        observed = read_table(summary)[1]
        print(f"CATEGORIES featureCounts-{strand} " +
              " ".join(sorted(name for name, counts in observed.items() if any(counts))))

        ht = work / f"reference.{strand}.ht"
        kht = work / f"kira.{strand}.ht"
        # HTSeq output has no sample header. Both invocations use the same named
        # inputs in the same order, with identical strand and pairing arguments.
        options = ["-r", "pos", "-s", ht_strand, *bams, gtf]
        run(["htseq-count", *options], data, ht)
        run([binary, "htseq", *options], data, kht)
        check_table(f"HTSeq-{strand}-with-special-counters", ht, kht, len(bams))


def recode(source, destination, mode, **options):
    with pysam.AlignmentFile(source, "rb") as reader:
        with pysam.AlignmentFile(destination, mode, header=reader.header, **options) as writer:
            for record in reader.fetch(until_eof=True):
                writer.write(record)


def make_variants(data, work, bams):
    variants = [("name-bam", "name"), ("name-sam", "name"), ("reference-free-cram", "pos")]
    for label, _ in variants:
        (work / label).mkdir()
    for bam in bams:
        name_bam = work / "name-bam" / bam
        pysam.sort("-n", "-o", str(name_bam), str(data / bam))
        # Reuse basenames so kira-count serializes identical sample labels.
        # The reader detects SAM, BAM and CRAM by their bytes.
        recode(name_bam, work / "name-sam" / bam, "w")
        recode(data / bam, work / "reference-free-cram" / bam, "wc", format_options=[b"no_ref=1"])
    return variants


def native_counts(binary, directory, bams, annotation, unit, order, threads, output):
    run(
        [binary, "count", "--unit", unit, "--order", order, "--threads", str(threads),
         "--annotation", str(annotation),
         *(option for bam in bams for option in ("--bam", bam))],
        directory,
        output,
    )


def validate_named_table(path, samples, genes):
    labels, rows, metadata = read_table(path)
    if labels != tuple(sorted(samples)) or metadata is not None:
        raise TableError(f"{path.name}: unexpected sample labels or table shape")
    missing = set(genes) - rows.keys()
    unexpected = rows.keys() - set(genes)
    if missing or unexpected:
        raise TableError(f"{path.name}: missing features {sorted(missing)}, unexpected {sorted(unexpected)}")


def native_comparisons(binary, data, work, bams, gtf):
    annotation = data / gtf
    variants = make_variants(data, work, bams)
    oracle = work / "pysam.tsv"
    native_oracle([data / name for name in bams], annotation, oracle)
    genes = set(read_table(oracle)[1])
    validate_named_table(oracle, bams, genes)
    for unit in ("alignment", "fragment"):
        baseline = work / f"baseline.{unit}.tsv"
        native_counts(binary, data, bams, annotation, unit, "pos", 1, baseline)
        validate_named_table(baseline, bams, genes)
        if unit == "alignment":
            check_table("native-alignment-vs-pysam-blocks", oracle, baseline, len(bams))
        for label, directory, order in [
            ("original-bam", data, "pos"),
            *((label, work / label, order) for label, order in variants),
        ]:
            # Permute complete samples and vary the worker count. Compare by
            # sample label and feature ID after reading the actual output.
            observed = work / f"{label}.{unit}.tsv"
            native_counts(binary, directory, list(reversed(bams)), annotation, unit, order, 4, observed)
            validate_named_table(observed, bams, genes)
            check_table(f"{unit}-{label}-4-vs-original-bam-1", baseline, observed, len(bams))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="directory with all pinned airway files")
    parser.add_argument("--kira-bin", type=Path, required=True)
    args = parser.parse_args()
    data = args.data.resolve()
    binary = str(args.kira_bin.resolve())
    try:
        bams, gtf = panel(data)
        print(f"INPUT {len(bams)} checksum-verified BAMs and one GTF with pysam {pysam.__version__}")
        with tempfile.TemporaryDirectory(prefix="kira-airway-expanded-") as tmp:
            work = Path(tmp)
            stranded_profiles(binary, data, work, bams, gtf)
            native_comparisons(binary, data, work, bams, gtf)
    except (OSError, ValueError, RuntimeError, TableError, pysam.SamtoolsError) as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
