"""Run the kira-count `htseq` profile on the bundled fixtures.

REQUIRED external tool: `kira-count` itself (default: the
``target/release/kira-count`` binary built from this repository). The
reference tool HTSeq-count 2.0.5 is also REQUIRED for a true differential
run (override with ``--htseq-command``) but was NOT available in this
environment, so this script was NOT executed and no comparison result is
recorded here.

The script is deterministic: it reads only ``tests/fixtures/reads.sam`` and
``tests/fixtures/genes.gtf``, runs the mirror of HTSeq-count 2.0.5 defaults
(``-r pos -s yes -m union -a 10 -t exon -i gene_id``), and writes the count
table to a scratch directory. No network access is needed.

Usage (NOT run here):
    python scripts/differential/run_htseq.py --out-dir bench-out/htseq
"""

from __future__ import annotations

import argparse
import shutil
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
        default=REPO_ROOT / "bench-out" / "htseq",
        help="scratch output directory (default: bench-out/htseq)",
    )
    parser.add_argument(
        "--kira-bin",
        type=Path,
        default=DEFAULT_KIRA,
        help="path to the kira-count binary",
    )
    parser.add_argument(
        "--htseq-command",
        default=None,
        help="command producing HTSeq-count-compatible counts from the "
        "same fixture pair (e.g. a wrapper for HTSeq-count 2.0.5)",
    )
    parser.add_argument(
        "--compare",
        action="store_true",
        help="after both tables exist, compare them with compare_counts.py",
    )
    args = parser.parse_args()

    if not READS.is_file() or not ANNOTATION.is_file():
        print(f"missing fixtures under {REPO_ROOT / 'tests' / 'fixtures'}", file=sys.stderr)
        return 1
    if shutil.which(str(args.kira_bin)) is None and not args.kira_bin.is_file():
        print(f"kira-count binary not found at {args.kira_bin}", file=sys.stderr)
        return 1

    args.out_dir.mkdir(parents=True, exist_ok=True)
    counts_path = args.out_dir / "htseq_counts.tsv"
    cmd = [
        str(args.kira_bin),
        "htseq",
        "-r", "pos",
        "-s", "yes",
        "-m", "union",
        "-a", "10",
        "-t", "exon",
        "-i", "gene_id",
        str(READS),
        str(ANNOTATION),
        "--counts-output", str(counts_path),
    ]
    subprocess.run(cmd, check=True)
    print(f"kira-count table written to {counts_path}")

    if args.htseq_command:
        reference_path = args.out_dir / "reference_counts.tsv"
        with counts_path.with_name("reference_counts.tsv").open("w", encoding="utf-8") as fh:
            subprocess.run(args.htseq_command, shell=True, stdout=fh, check=True)
        print(f"reference table written to {reference_path}")
        if args.compare:
            return subprocess.call(
                [sys.executable, str(Path(__file__).with_name("compare_counts.py")),
                 str(counts_path), str(reference_path)]
            )
    else:
        print(
            "no reference tool given (--htseq-command); this was a kira-count "
            "only run, NOT a differential comparison"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
