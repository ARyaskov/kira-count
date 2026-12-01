"""Run the kira-count `benchmark` subcommand and record raw output.

REQUIRED external tool: `kira-count` itself, built in release mode
(``CARGO_TARGET_DIR`` defaults to ``D:\\kira-count-target`` in this
environment, so the binary lives at ``D:\\kira-count-target\\release\\
kira-count.exe``). The tool was NOT run in this environment, so this
script was NOT executed and NO benchmark numbers are recorded here.

What this script does (when run):
  * optionally builds the release binary via ``cargo build --release``;
  * runs ``kira-count benchmark --records N`` for the requested record
    counts, in the given order (deterministic);
  * writes the verbatim tool output plus a metadata header (binary path,
    record counts, timestamps, cargo/rustc version) into a report file
    under ``bench-out/``.

It does NOT compare against any other tool and does NOT invent numbers.
No network access is needed.

Usage (NOT run here):
    python scripts/benchmarks/run_benchmarks.py --records 100000 1000000
"""

from __future__ import annotations

import argparse
import datetime
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_KIRA = REPO_ROOT / "target" / "release" / "kira-count"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--records", type=int, nargs="+", default=[100_000, 1_000_000])
    parser.add_argument("--kira-bin", type=Path, default=DEFAULT_KIRA)
    parser.add_argument(
        "--skip-build", action="store_true",
        help="skip `cargo build --release` before running the benchmark",
    )
    parser.add_argument(
        "--out", type=Path, default=REPO_ROOT / "bench-out" / "benchmarks.txt"
    )
    args = parser.parse_args()

    if not args.skip_build:
        build = subprocess.run(
            ["cargo", "build", "--release"], cwd=REPO_ROOT,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if build.returncode != 0:
            print(build.stdout, file=sys.stderr)
            print("release build failed", file=sys.stderr)
            return 1

    if not args.kira_bin.is_file():
        print(f"kira-count binary not found at {args.kira_bin}", file=sys.stderr)
        return 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as report:
        report.write("# kira-count benchmark run\n")
        report.write(f"binary: {args.kira_bin}\n")
        report.write(f"date: {datetime.datetime.now().isoformat()}\n")
        for key, cmd in (("rustc", ["rustc", "--version"]), ("cargo", ["cargo", "--version"])):
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            if proc.returncode == 0:
                report.write(f"{key}: {proc.stdout.strip()}\n")
        report.write("# per-size benchmark output follows; verbatim, no comparisons\n")
        for records in args.records:
            report.write(f"\n--- records={records} ---\n")
            proc = subprocess.run(
                [str(args.kira_bin), "benchmark", "--records", str(records)],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            report.write(proc.stdout)
            if proc.returncode != 0:
                report.write(f"exit code: {proc.returncode}\n")
                print(f"benchmark failed for records={records}", file=sys.stderr)
                return 1
    print(f"benchmark report written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
