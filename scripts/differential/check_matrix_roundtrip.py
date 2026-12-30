"""Verify a named sparse matrix through a kira-matrix pseudobulk round trip."""

import argparse
import csv
from decimal import Decimal
import gzip
import json
from pathlib import Path
import subprocess
import tempfile


def labels(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        axis = handle.read().splitlines()
    if not axis or len(axis) != len(set(axis)) or any(not name for name in axis):
        raise ValueError(f"Invalid axis labels in {path}")
    return axis


def bundle(directory):
    feature_ids = labels(directory / "features.tsv.gz")
    sample_ids = labels(directory / "samples.tsv.gz")
    metadata = json.loads((directory / "metadata.json").read_text())
    counts = {}
    with gzip.open(directory / "matrix.mtx.gz", "rt", encoding="utf-8") as handle:
        title = handle.readline().split()
        expected_title = [
            "%%MatrixMarket",
            "matrix",
            "coordinate",
            metadata["matrix_field"],
            "general",
        ]
        if title != expected_title:
            raise ValueError(f"Unexpected matrix kind in {directory}: {title}")
        nfeatures, nsamples, nvalues = map(int, handle.readline().split())
        if [nfeatures, nsamples] != metadata["shape"]:
            raise ValueError(f"Manifest shape differs from matrix in {directory}")
        if nfeatures != len(feature_ids) or nsamples != len(sample_ids):
            raise ValueError(f"Labels disagree with matrix shape in {directory}")
        for line in handle:
            row, column, value = line.split()
            row, column = int(row), int(column)
            if not (1 <= row <= nfeatures and 1 <= column <= nsamples):
                raise ValueError(f"Coordinate out of range in {directory}: {row}, {column}")
            key = (feature_ids[row - 1], sample_ids[column - 1])
            if key in counts:
                raise ValueError(f"Duplicate value in {directory}: {key}")
            value = Decimal(value)
            if not value.is_finite() or value < 0:
                raise ValueError(f"Invalid count at {key} in {directory}")
            if metadata["matrix_field"] == "integer" and value != value.to_integral_value():
                raise ValueError(f"Nonintegral count at {key} in {directory}")
            counts[key] = value
        if len(counts) != nvalues:
            raise ValueError(f"Nonzero count differs from matrix header in {directory}")
    return feature_ids, sample_ids, metadata, counts


def compare_counts(expected, observed):
    for key in sorted(expected.keys() | observed.keys()):
        x, y = expected.get(key, 0), observed.get(key, 0)
        if x != y:
            raise ValueError(f"{key}: expected {x}, observed {y}")


def verify(matrix_bin, source, work):
    genes, samples, source_meta, counts = bundle(source)
    if len(samples) < 2 or len(genes) < 2:
        raise ValueError("Use at least two source samples and features")
    if source_meta["coverage"] != "complete" or source_meta["matrix_field"] != "integer":
        raise ValueError("Use a complete source bundle with integer counts")
    metadata = work / "sample_map.tsv"
    groups = {sample: f"group_{i:06d}" for i, sample in enumerate(reversed(samples), 1)}
    with metadata.open("w", newline="") as handle:
        rows = csv.writer(handle, delimiter="\t", lineterminator="\n")
        rows.writerow(["barcode", "sample_id"])
        rows.writerows(groups.items())
    target = work / "pseudobulk"
    cmd = [
        str(matrix_bin),
        "pseudobulk",
        "--input",
        str(source),
        "--input-state",
        "counts",
        "--bundle",
        "kira-count",
        "--metadata",
        str(metadata),
        "--output",
        str(target),
    ]
    result = subprocess.run(cmd, check=True, text=True, capture_output=True)
    feature_ids, column_ids, target_meta, observed = bundle(target)
    expected_ids = [f"pseudobulk_{i}" for i in range(1, len(samples) + 1)]
    if feature_ids != genes or column_ids != expected_ids:
        raise ValueError("Features or pseudobulk IDs are out of order")
    with (target / "design.tsv").open() as handle:
        design = list(csv.DictReader(handle, delimiter="\t"))
    design_ids = [row["pseudobulk_id"] for row in design]
    design_groups = [row["sample_id"] for row in design]
    if design_ids != expected_ids or design_groups != sorted(groups.values()):
        raise ValueError("Pseudobulk design does not describe the expected sample permutation")
    group_ids = dict(zip(design_groups, design_ids, strict=True))
    expected = {(gene, group_ids[groups[sample]]): count for (gene, sample), count in counts.items()}
    compare_counts(expected, observed)
    if not source_meta.get("row_entity"):
        raise ValueError("Use a source bundle whose matrix row entity was established")
    for key in (
        "annotation_feature_type", "row_entity", "group_by", "counting_unit",
        "source_unit", "matrix_field", "value_units", "coverage",
    ):
        if key not in source_meta or source_meta[key] != target_meta.get(key):
            raise ValueError(f"Mismatched metadata field {key}")
    if target_meta["feature_type"] != source_meta["row_entity"]:
        raise ValueError("The pseudobulk feature label disagrees with the row entity")
    mismatch = next(iter(expected))
    try:
        compare_counts(expected, {**observed, mismatch: expected[mismatch] + 1})
    except ValueError as error:
        if str(mismatch) not in str(error):
            raise
    else:
        raise ValueError("Comparator accepted a one-cell corruption")
    print(result.stdout.strip())
    print(
        f"PASS {len(genes)} features by {len(samples)} permuted samples, "
        f"{len(counts)} serialized coordinates, count values and metadata agree"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix-bin", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="kira-pseudobulk-check-") as temp:
        verify(args.matrix_bin.resolve(), args.source.resolve(), Path(temp))


if __name__ == "__main__":
    main()
