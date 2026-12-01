"""Run the kira-count `featurecounts` profile on the bundled fixtures.

REQUIRED external tool: `kira-count` itself (default: the
``target/release/kira-count`` binary). A true differential run additionally
requires featureCounts 2.1.1 (override with ``--featurecounts-command``),
which was NOT available in this environment; therefore this script was NOT
executed and no comparison result is recorded here.

Deterministic: reads only ``tests/fixtures/reads.sam`` and
``tests/fixtures/genes.gtf`` and runs the mirror of featureCounts 2.1.1
defaults (``-p -s 0 -t exon -g gene_id``; primary alignments only is
opt-in here via ``--primary``, diverging from featureCounts' on-by-default
filter). No
network access is needed.

Usage (NOT run here):
    python scripts/differential/run_featurecounts.py --out-dir bench-out/featurecounts
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
READS = REPO_ROOT / "tests" / "fixtures" / "reads.sam"
ANNOTATION = REPO_ROOT / "tests" / "fixtures" / "genes.gtf"
DEFAULT_KIRA = REPO_ROOT / "target" / "release" / "kira-count"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / "bench-out" / "featurecounts",
    )
    parser.add_argument("--kira-bin", type=Path, default=DEFAULT_KIRA)
    parser.add_argument(
        "--featurecounts-command",
        default=None,
        help="command producing a featureCounts 2.1.1-style count table from "
        "the same fixture pair (e.g. 'featureCounts -a ... -o ...')",
    )
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()

    if not READS.is_file() or not ANNOTATION.is_file():
        print(f"missing fixtures under {REPO_ROOT / 'tests' / 'fixtures'}", file=sys.stderr)
        return 1

    args.out_dir.mkdir(parents=True, exist_ok=True)
    counts_path = args.out_dir / "featurecounts_counts.tsv"
    cmd = [
        str(args.kira_bin),
        "featurecounts",
        "-p",
        "-s", "0",
        "-t", "exon",
        "-g", "gene_id",
        "-a", str(ANNOTATION),
        "-o", str(counts_path),
        "--countReadPairs",
        str(READS),
    ]
    subprocess.run(cmd, check=True)
    print(f"kira-count table written to {counts_path}")

    if args.featurecounts_command:
        reference_path = args.out_dir / "reference_counts.tsv"
        subprocess.run(
            args.featurecounts_command,
            shell=True,
            check=True,
            cwd=args.out_dir,
        )
        print(f"reference table written to {reference_path}")
        if args.compare:
            return subprocess.call(
                [sys.executable, str(Path(__file__).with_name("compare_counts.py")),
                 str(counts_path), str(reference_path)]
            )
    else:
        print(
            "no reference tool given (--featurecounts-command); this was a "
            "kira-count only run, NOT a differential comparison"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
