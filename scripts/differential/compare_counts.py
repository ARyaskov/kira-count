"""Compare two kira-count-style count tables feature by feature.

REQUIRED external tool: none beyond Python 3 (stdlib only). The two tables
this script compares are normally produced by ``run_htseq.py`` /
``run_featurecounts.py`` or by the actual reference tools. Correctness of
the comparison itself is covered by ``test_compare_counts.py`` in this
directory.

Deterministic, offline: reads exactly the files named on the command line.
Supported table shapes:
  * HTSeq-style TSV: one count column after the feature id, including
    ``__no_feature`` special-counter rows (no header line);
  * native multi-sample TSV with a ``feature`` header row;
  * featureCounts-style tables with a ``Geneid Chr Start End Strand
    Length <samples>`` header row.
Only ``#`` comment lines and ONE header line (first cell ``Geneid`` or
``feature`` or ``Status``) are skipped; every other non-empty line must carry a full
numeric count vector, so malformed rows and duplicate feature ids fail
the comparison instead of silently passing. For featureCounts output the
per-gene exon tuples are compared as a multiset, with exact merged lengths.

Exit codes: 0 equal within tolerance, 1 mismatch or data error, 2 usage
error.

Usage:
    python scripts/differential/compare_counts.py a.tsv b.tsv [--tol 0]
"""

from __future__ import annotations

import argparse
from decimal import Decimal, InvalidOperation, localcontext
import sys
from pathlib import Path

# Metadata prefix widths for header-bearing tables: featureCounts tables
# carry six metadata columns (Geneid Chr Start End Strand Length); native
# multi-sample tables carry one (`feature`).
METADATA_WIDTHS = {"Geneid": 6, "feature": 1, "Status": 1}


class TableError(Exception):
    """Malformed input that must fail the comparison."""


def number(value: str) -> Decimal:
    try:
        n = Decimal(value)
    except InvalidOperation as exc:
        raise TableError(f"invalid number {value!r}") from exc
    if not n.is_finite() or n < 0 or n.adjusted() > 1000 or n.as_tuple().exponent < -1000:
        raise TableError(f"invalid count or tolerance {value!r}")
    return n


def feature_metadata(fields: list[str], location: str) -> tuple[str, tuple[tuple[str, ...], ...]]:
    """Canonicalize linked exon columns while preserving duplicate entries."""
    axes = [field.split(";") for field in fields[1:5]]
    if not axes[0] or any(len(axis) != len(axes[0]) for axis in axes):
        raise TableError(f"{location}: featureCounts metadata axis lengths differ")
    if any(not value for axis in axes for value in axis) or not fields[5]:
        raise TableError(f"{location}: empty featureCounts metadata value")
    for start, end in zip(axes[1], axes[2]):
        if not start.isascii() or not end.isascii() or not start.isdecimal() or not end.isdecimal():
            raise TableError(f"{location}: invalid featureCounts exon coordinates")
        if int(start) < 1 or int(end) < int(start):
            raise TableError(f"{location}: invalid featureCounts exon interval")
    return fields[5], tuple(sorted(zip(*axes)))


def read_table(path: Path) -> tuple[tuple[str, ...] | None, dict[str, tuple[Decimal, ...]],
                                    dict[str, tuple[str, tuple[tuple[str, ...], ...]]] | None]:
    """Keep sample identity, rejecting malformed tables even when both match."""
    counts = {}
    labels = None
    metadata = None
    start = 1
    width = None
    with path.open(encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            row = line.rstrip("\r\n")
            if not row or row.startswith("#"):
                continue
            fields = row.split("\t")
            feature = fields[0]
            if width is None and feature in METADATA_WIDTHS:
                start = METADATA_WIDTHS[feature]
                if feature == "Geneid":
                    if fields[:6] != ["Geneid", "Chr", "Start", "End", "Strand", "Length"]:
                        raise TableError(f"{path}: invalid featureCounts metadata header")
                    metadata = {}
                names = fields[start:]
                if not names or not all(names) or len(set(names)) != len(names):
                    raise TableError(f"{path}: invalid or duplicate sample names")
                order = sorted(range(len(names)), key=names.__getitem__)
                labels = tuple(names[i] for i in order)
                width = len(fields)
                continue
            if width is None:
                width = len(fields)
                order = range(width - start)
            if not feature or width <= start or len(fields) != width or feature in counts:
                raise TableError(f"{path}:{line_no}: invalid row or duplicate feature {feature!r}")
            counts[feature] = tuple(number(fields[start + i]) for i in order)
            if metadata is not None:
                metadata[feature] = feature_metadata(fields, f"{path}:{line_no}")
    if not counts:
        raise TableError(f"{path}: no data rows")
    return labels, counts, metadata


def compare(a: Path, b: Path, tol: str = "0") -> int:
    labels_a, table_a, metadata_a = read_table(a)
    labels_b, table_b, metadata_b = read_table(b)
    if labels_a != labels_b:
        raise TableError(f"sample names differ: {labels_a} vs {labels_b}")
    if (metadata_a is None) != (metadata_b is None):
        raise TableError("featureCounts metadata is present in only one table")
    tolerance = number(tol)
    mismatches = 0
    with localcontext() as context:
        context.prec = 2010
        for feature in sorted(set(table_a) | set(table_b)):
            va, vb = table_a.get(feature), table_b.get(feature)
            if metadata_a is not None and metadata_a.get(feature) != metadata_b.get(feature):
                print(f"MISMATCH metadata {feature}: {a.name}={metadata_a.get(feature)} "
                      f"{b.name}={metadata_b.get(feature)}")
                mismatches += 1
            if (va is None or vb is None or len(va) != len(vb)
                    or any(abs(x - y) > tolerance for x, y in zip(va, vb))):
                print(f"MISMATCH {feature}: {a.name}={va} {b.name}={vb}")
                mismatches += 1
    if mismatches:
        print(f"{mismatches} mismatching feature(s)")
        return 1
    print(f"OK: {len(table_a)} feature(s) identical within tolerance {tolerance}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("a", type=Path)
    parser.add_argument("b", type=Path)
    parser.add_argument("--tol", default="0", help="absolute tolerance per count")
    args = parser.parse_args()
    try:
        return compare(args.a, args.b, args.tol)
    except (OSError, TableError) as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
