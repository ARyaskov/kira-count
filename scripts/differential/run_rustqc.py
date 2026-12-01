"""Run the kira-count native `count` interface and dump per-record QC stats.

REQUIRED external tool: `kira-count` itself (default: the
``target/release/kira-count`` binary). RustQC itself was NOT available in
this environment, so this script was NOT executed and no RustQC-style
comparison result is recorded here. This script only emits the filter
counters kira-count already tracks (total records, total units) in a
plain deterministic report.

Deterministic: reads only ``tests/fixtures/reads.sam`` and
``tests/fixtures/genes.gtf``. No network access is needed.

Usage (NOT run here):
    python scripts/differential/run_rustqc.py --out-dir bench-out/rustqc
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
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "bench-out" / "rustqc")
    parser.add_argument("--kira-bin", type=Path, default=DEFAULT_KIRA)
    args = parser.parse_args()

    if not READS.is_file() or not ANNOTATION.is_file():
        print(f"missing fixtures under {REPO_ROOT / 'tests' / 'fixtures'}", file=sys.stderr)
        return 1

    args.out_dir.mkdir(parents=True, exist_ok=True)
    counts_path = args.out_dir / "count_counts.tsv"
    report_path = args.out_dir / "qc_report.txt"

    cmd = [
        str(args.kira_bin),
        "count",
        "--bam", str(READS),
        "--annotation", str(ANNOTATION),
        "--out-format", "tsv",
    ]
    with counts_path.open("w", encoding="utf-8", newline="") as fh:
        proc = subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.PIPE, text=True)

    # Deterministic report: fixture-driven, no timing, no environment noise.
    total_records = sum(
        1
        for line in READS.open("r", encoding="utf-8")
        if line.strip() and not line.startswith("@")
    )
    counted = sum(
        1
        for line in counts_path.open("r", encoding="utf-8")
        if line.strip() and not line.startswith("\t") and not line.startswith("#")
    )
    with report_path.open("w", encoding="utf-8", newline="") as fh:
        fh.write(f"input_records\t{total_records}\n")
        fh.write(f"feature_rows\t{counted}\n")
        if proc.stderr:
            fh.write("stderr_notes\n")
            fh.write(proc.stderr)
    print(f"counts table: {counts_path}")
    print(f"QC report:    {report_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
