#!/usr/bin/env python3
"""Compare airway alignments with pinned counters and an independent block oracle.

Requires pysam, featureCounts 2.1.1 and HTSeq 2.0.5 unless reference outputs
are supplied through --cache. The cache option accepts only the named,
checksum-pinned local reference artifacts recorded below. It verifies their
bytes, not the undocumented invocation or version of the HTSeq artifact.
"""

import argparse
from collections import Counter, defaultdict
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import pysam

from compare_counts import TableError, compare, read_table


CHECKSUMS = Path(__file__).with_name("airway.sha256")
CACHE_HASHES = {
    "real.fc": "0a9d0218b7ec1e7f69e1594bfe7b7c61121a4ae1215a871638ca81d588862e0e",
    "real.fc.summary": "14a1694008ef13f9047470b9721482a95f393c6fa2c225e402564268d4d65cde",
    "real.ht": "8998442dcd8146f27e72219f8f4e3810b2ed4828bb0d45b8264e3de5f404c0f5",
}


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def verify_files(directory, expected):
    for name, sha in expected.items():
        observed = digest(directory / name)
        if observed != sha:
            raise ValueError(f"SHA-256 mismatch for {name}: {observed} != {sha}")


def run(command, cwd, stdout=None):
    print("RUN", " ".join(map(str, command)), flush=True)
    result = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"command failed ({result.returncode}): {result.stderr}")
    if stdout is not None:
        stdout.write_text(result.stdout, encoding="utf-8")
    return result


def exon_index(gtf):
    bins = defaultdict(list)
    genes = set()
    with gtf.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError("invalid annotation row")
            if fields[2] != "exon":
                continue
            match = re.search(r'(?:^|;)\s*gene_id\s+"([^"]+)"', fields[8])
            if not match:
                raise ValueError("exon without gene_id")
            gene = match.group(1)
            start, end = int(fields[3]) - 1, int(fields[4])
            if start < 0 or end <= start:
                raise ValueError("invalid exon coordinates")
            genes.add(gene)
            for bin_number in range(start // 16384, (end - 1) // 16384 + 1):
                bins[(fields[0], bin_number)].append((start, end, gene))
    if not genes:
        raise ValueError("annotation has no exon genes")
    return bins, genes


def native_oracle(bams, gtf, destination):
    bins, genes = exon_index(gtf)
    matrix = {gene: [] for gene in sorted(genes)}
    for bam in bams:
        categories = Counter()
        counts = Counter()
        with pysam.AlignmentFile(bam, "rb") as reader:
            for record in reader.fetch(until_eof=True):
                categories["records"] += 1
                if record.is_unmapped:
                    categories["unmapped"] += 1
                    continue
                if record.has_tag("NH") and record.get_tag("NH") > 1:
                    categories["multimapping"] += 1
                    continue
                hits = set()
                for start, end in record.get_blocks():
                    if start >= end:
                        continue
                    for bin_number in range(start // 16384, (end - 1) // 16384 + 1):
                        for exon_start, exon_end, gene in bins.get((record.reference_name, bin_number), ()):
                            if start < exon_end and exon_start < end:
                                hits.add(gene)
                if len(hits) == 1:
                    counts[next(iter(hits))] += 1
                    categories["assigned"] += 1
                elif hits:
                    categories["ambiguous"] += 1
                else:
                    categories["no_feature"] += 1
        for gene in matrix:
            matrix[gene].append(counts[gene])
        print(f"ORACLE {bam.name} " + " ".join(f"{key}={categories[key]}" for key in
              ("records", "assigned", "unmapped", "multimapping", "ambiguous", "no_feature")))
    with destination.open("w", encoding="utf-8") as out:
        out.write("feature\t" + "\t".join(bam.name for bam in bams) + "\n")
        for gene, values in matrix.items():
            out.write(gene + "\t" + "\t".join(map(str, values)) + "\n")


def totals(label, path):
    names, rows, _ = read_table(path)
    genes = {name: values for name, values in rows.items() if not name.startswith("__")}
    width = len(next(iter(genes.values())))
    totals_per_sample = [sum(row[i] for row in genes.values()) for i in range(width)]
    print(f"TOTAL {label} genes={len(genes)} samples={names} counts={totals_per_sample}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--kira-bin", required=True, type=Path)
    parser.add_argument("--cache", type=Path, help="directory with checksum-pinned real.fc, summary and real.ht")
    args = parser.parse_args()
    data = args.data.resolve()
    binary = str(args.kira_bin.resolve())
    try:
        expected = {}
        for line in CHECKSUMS.read_text(encoding="ascii").splitlines():
            checksum, name = line.split()
            if name in expected or Path(name).name != name:
                raise ValueError("invalid checksum manifest")
            expected[name] = checksum
        verify_files(data, expected)
        bams = sorted(name for name in expected if name.endswith(".bam"))
        gtfs = [name for name in expected if name.endswith(".gtf")]
        if len(bams) != 8 or len(gtfs) != 1:
            raise ValueError("manifest must contain eight BAMs and one GTF")
        gtf = gtfs[0]
        print(f"INPUT verified files={len(expected)} pysam={pysam.__version__}", flush=True)
        with tempfile.TemporaryDirectory(prefix="kira-airway-") as tmp:
            work = Path(tmp)
            if args.cache:
                cache = args.cache.resolve()
                verify_files(cache, CACHE_HASHES)
                fc, ht = cache / "real.fc", cache / "real.ht"
                print("REFERENCE cache SHA-256 verified; HTSeq invocation and version are not encoded in the cached table")
            else:
                fc = work / "real.fc"
                ht = work / "real.ht"
                fc_version = run(["featureCounts", "-v"], data)
                ht_version = run(["htseq-count", "--version"], data)
                if "2.1.1" not in fc_version.stdout + fc_version.stderr:
                    raise ValueError("featureCounts 2.1.1 is required")
                if "2.0.5" not in ht_version.stdout + ht_version.stderr:
                    raise ValueError("HTSeq 2.0.5 is required")
                run(["featureCounts", "-T", "1", "-p", "--countReadPairs", "-a", gtf, "-o", str(fc), *bams], data)
                run(["htseq-count", "-r", "pos", "-s", "no", *bams, gtf], data, ht)
            kfc = work / "kira.fc"
            kht = work / "kira.ht"
            knative = work / "kira.native"
            native = work / "oracle.native"
            run([binary, "featurecounts", "-T", "1", "-p", "--countReadPairs", "-a", gtf, "-o", str(kfc), *bams], data)
            run([binary, "htseq", "-r", "pos", "-s", "no", *bams, gtf], data, kht)
            bam_options = [item for name in bams for item in ("--bam", name)]
            run([binary, "count", *bam_options, "--annotation", gtf, "--unit", "alignment"], data, knative)
            native_oracle([data / name for name in bams], data / gtf, native)
            failed = False
            for label, left, right in [
                ("featureCounts table and metadata", fc, kfc),
                ("featureCounts summary", Path(str(fc) + ".summary"), Path(str(kfc) + ".summary")),
                ("HTSeq table and special counters", ht, kht),
                ("native alignment and pysam blocks", native, knative),
            ]:
                print(f"COMPARE {label}")
                if compare(left, right):
                    failed = True
                if "summary" not in label:
                    totals(label, left)
                    totals("kira " + label, right)
            return int(failed)
    except (OSError, ValueError, RuntimeError, TableError) as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
