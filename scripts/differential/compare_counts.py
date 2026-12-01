"""Compare two kira-count-style count tables row by row.

REQUIRED external tool: none beyond Python 3 (stdlib only). The two tables
this script compares are normally produced by ``run_htseq.py`` /
``run_featurecounts.py`` or by the actual reference tools; neither was
available in this environment, so this script was NOT executed and no
comparison result is recorded here.

Deterministic, offline: reads exactly the files named on the command line.
Supported table shapes:
  * kira-count TSV (feature-id first column, last column the count),
    including HTSeq-style ``__no_feature`` special-counter rows and
    featureCounts-style tables (count column found after the metadata
    columns).
Exit codes: 0 equal within tolerance, 1 mismatch, 2 usage error.

Usage (NOT run here):
    python scripts/differential/compare_counts.py a.tsv b.tsv [--tol 0]
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def read_table(path: Path) -> dict[str, float]:
    """Return feature-id -> count from a kira-count-style TSV."""
    counts: dict[str, float] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        for line in fh:
            stripped = line.rstrip("\n")
            if not stripped or stripped.startswith("#"):
                continue
            cols = next(csv.reader([stripped], delimiter="\t"))
            if len(cols) < 2:
                continue
            if len(cols) > 2 and cols[1].isdigit():
                # featureCounts-style: Geneid, Chr, Start, End, Strand, ..., counts
                feature, count = cols[0], cols[-1]
            else:
                feature, count = cols[0], cols[-1]
            try:
                counts[feature] = float(count)
            except ValueError:
                print(f"skipping non-numeric row for {feature!r} in {path}", file=sys.stderr)
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("a", type=Path)
    parser.add_argument("b", type=Path)
    parser.add_argument("--tol", type=float, default=0.0,
                        help="absolute tolerance per feature (default 0)")
    args = parser.parse_args()

    table_a = read_table(args.a)
    table_b = read_table(args.b)

    mismatches = 0
    for feature in sorted(set(table_a) | set(table_b)):
        va = table_a.get(feature)
        vb = table_b.get(feature)
        if va is None or vb is None or abs(va - vb) > args.tol:
            print(f"MISMATCH {feature}: {args.a.name}={va} {args.b.name}={vb}")
            mismatches += 1
    if mismatches:
        print(f"{mismatches} mismatching feature(s)")
        return 1
    print(f"OK: {len(table_a)} feature(s) identical within tolerance {args.tol}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
