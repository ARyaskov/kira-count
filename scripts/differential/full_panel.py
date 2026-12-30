"""Compare complete ENCODE BAMs against featureCounts, including exon metadata."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile

from compare_counts import feature_metadata, read_table


def checked_file(root, name, url, digest, fetch):
    path = root / name
    if fetch and not path.exists():
        with tempfile.TemporaryDirectory(dir=root) as stage:
            tmp = Path(stage) / name
            subprocess.run(["curl", "--retry", "3", "-fsSL", url, "-o", tmp], check=True)
            checked_file(Path(stage), name, url, digest, False)
            tmp.replace(path)
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            sha.update(block)
    if sha.hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return name


def table(path, sample):
    # Hash canonical metadata per gene to avoid retaining millions of exon
    # tuples in Python. Keep the exact count and the merged length separately.
    rows = {}
    with path.open(encoding="utf-8") as src:
        lines = (line.rstrip("\r\n").split("\t") for line in src if not line.startswith("#"))
        if next(lines, None) != ["Geneid", "Chr", "Start", "End", "Strand", "Length", sample]:
            raise ValueError(f"{path}: unexpected header")
        for fields in lines:
            if len(fields) != 7 or not fields[0] or fields[0] in rows or not fields[6].isdecimal():
                raise ValueError(f"{path}: invalid row for {fields[0]!r}")
            length, tuples = feature_metadata(fields, fields[0])
            digest = hashlib.sha256(repr(tuples).encode()).digest()
            rows[fields[0]] = (int(fields[6]), length, digest)
    if not rows:
        raise ValueError(f"{path}: empty counts")
    return rows


def compare_full(reference, candidate, sample):
    left = table(reference, sample)
    right = table(candidate, sample)
    if left.keys() != right.keys():
        raise ValueError(f"{sample}: gene identifiers differ")
    counts = [key for key in left if left[key][0] != right[key][0]]
    metadata = [key for key in left if left[key][1:] != right[key][1:]]
    a, b = (read_table(Path(str(p) + ".summary")) for p in (reference, candidate))
    if counts or metadata or a != b or a[0] != (sample,) or "Assigned" not in a[1]:
        raise ValueError(f"{sample}: {len(counts)} counts {counts[:3]}, "
                         f"{len(metadata)} metadata rows {metadata[:3]}, summaries equal: {a == b}")
    print(f"PASS {candidate.name}: {len(left)} genes, {a[1]['Assigned'][0]} assigned, "
          f"{len(a[1])} summary rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--kira-bin", required=True, type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--sample", action="append")
    args = parser.parse_args()
    root = args.data.resolve()
    root.mkdir(exist_ok=True, parents=True)
    manifest = Path(__file__).with_name("full_panel.tsv")
    files = {}
    for row in manifest.read_text().splitlines()[1:]:
        name, url, digest, annotation, layout = row.split("\t")
        files[name] = (url, digest, annotation, layout)
    samples = args.sample or [name for name in files if name.endswith(".bam")]
    verified = set()
    for sample in samples:
        if sample not in files or not sample.endswith(".bam"):
            parser.error(f"unknown sample: {sample}")
        _, _, gtf, layout = files[sample]
        for name in [gtf, sample]:
            if name not in verified:
                checked_file(root, name, *files[name][:2], args.fetch)
                verified.add(name)
        for mode in (["alignment", "fragment"] if layout == "paired" else ["alignment"]):
            flags = ["-T", "3", "-a", gtf]
            if layout == "paired":
                flags.append("-p")
            if mode == "fragment":
                flags.append("--countReadPairs")
            with tempfile.TemporaryDirectory() as stage:
                reference = Path(stage) / "featureCounts.tsv"
                result = Path(stage) / f"{sample}.{mode}.tsv"
                subprocess.run(["featureCounts", *flags, "-o", reference, sample], cwd=root, check=True)
                subprocess.run([args.kira_bin.resolve(), "featurecounts", "--memory-limit", "512M",
                                "--tmp-dir", stage, *flags, "-o", result, sample], cwd=root, check=True)
                compare_full(reference, result, sample)


if __name__ == "__main__":
    main()
