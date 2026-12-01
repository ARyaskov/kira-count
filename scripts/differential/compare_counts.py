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
``feature``) are skipped; every other non-empty line must carry a full
numeric count vector, so malformed rows and duplicate feature ids fail
the comparison instead of silently passing.

Exit codes: 0 equal within tolerance, 1 mismatch or data error, 2 usage
error.

Usage:
    python scripts/differential/compare_counts.py a.tsv b.tsv [--tol 0]
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

# Metadata prefix widths for header-bearing tables: featureCounts tables
# carry six metadata columns (Geneid Chr Start End Strand Length); native
# multi-sample tables carry one (`feature`).
METADATA_WIDTHS = {"Geneid": 6, "feature": 1}


class TableError(Exception):
    """Malformed input that must fail the comparison."""


def read_table(path: Path) -> dict[str, list[float]]:
    """Return feature-id -> full numeric count vector from a TSV."""
    counts: dict[str, list[float]] = {}
    # Width of the metadata prefix; None until a header line is seen.
    metadata_width: int | None = None
    with path.open("r", encoding="utf-8", newline="") as fh:
        for line in fh:
            stripped = line.rstrip("\n").rstrip("\r")
            if not stripped or stripped.startswith("#"):
                continue
            cols = next(csv.reader([stripped], delimiter="\t"))
            if metadata_width is None and cols[0] in METADATA_WIDTHS:
                # One header line pins the metadata prefix width.
                metadata_width = METADATA_WIDTHS[cols[0]]
                continue
            start = metadata_width if metadata_width is not None else 1
            cells = cols[start:]
            if not cells:
                raise TableError(
                    f"{path}: feature {cols[0]!r} has no count column"
                )
            if cols[0] in counts:
                raise TableError(f"{path}: duplicate feature {cols[0]!r}")
            try:
                counts[cols[0]] = [float(cell) for cell in cells]
            except ValueError as error:
                raise TableError(
                    f"{path}: feature {cols[0]!r} has a non-numeric count: {error}"
                ) from error
    if not counts:
        raise TableError(f"{path}: no data rows")
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("a", type=Path)
    parser.add_argument("b", type=Path)
    parser.add_argument("--tol", type=float, default=0.0,
                        help="absolute tolerance per count (default 0)")
    args = parser.parse_args()

    try:
        table_a = read_table(args.a)
        table_b = read_table(args.b)
    except TableError as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 1

    mismatches = 0
    for feature in sorted(set(table_a) | set(table_b)):
        va = table_a.get(feature)
        vb = table_b.get(feature)
        differs = (
            va is None
            or vb is None
            or len(va) != len(vb)
            or any(abs(x - y) > args.tol for x, y in zip(va, vb))
        )
        if differs:
            print(f"MISMATCH {feature}: {args.a.name}={va} {args.b.name}={vb}")
            mismatches += 1
    if mismatches:
        print(f"{mismatches} mismatching feature(s)")
        return 1
    print(f"OK: {len(table_a)} feature(s) identical within tolerance {args.tol}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
