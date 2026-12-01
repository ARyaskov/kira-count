"""Run the kira-count native `count` interface on the bundled fixtures.

REQUIRED external tool: `kira-count` itself (default: the
``target/release/kira-count`` binary). GenSum-style family-level
summation is performed here from the kira-count per-feature table, in the
informed (not mirrored) sense described in docs/COMPATIBILITY.md; the
actual GenSum tool was NOT available in this environment, so this script
was NOT executed and no comparison result is recorded here.

Deterministic: reads only ``tests/fixtures/reads.sam`` and
``tests/fixtures/genes.gtf``. Family groups are derived from the fixture
GTF's ``gene_id`` grouping (every exon block belongs to its gene family)
by re-parsing the annotation text with the standard library only. No
network access is needed.

Usage (NOT run here):
    python scripts/differential/run_gensum.py --out-dir bench-out/gensum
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


def parse_gtf_families(path: Path) -> dict[str, list[str]]:
    """Return gene_id -> ordered feature rows (feature_type, start, end).

    Exon rows only, matching kira-count's default index parameters.
    """
    families: dict[str, list[str]] = {}
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "exon":
                continue
            attrs = cols[8]
            marker = 'gene_id "'
            start = attrs.find(marker)
            if start < 0:
                continue
            start += len(marker)
            end = attrs.find('"', start)
            if end < 0:
                continue
            families.setdefault(attrs[start:end], []).append(f"{cols[3]}-{cols[4]}")
    return families


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "bench-out" / "gensum")
    parser.add_argument("--kira-bin", type=Path, default=DEFAULT_KIRA)
    args = parser.parse_args()

    if not READS.is_file() or not ANNOTATION.is_file():
        print(f"missing fixtures under {REPO_ROOT / 'tests' / 'fixtures'}", file=sys.stderr)
        return 1

    args.out_dir.mkdir(parents=True, exist_ok=True)
    counts_path = args.out_dir / "count_counts.tsv"
    cmd = [
        str(args.kira_bin),
        "count",
        "--bam", str(READS),
        "--annotation", str(ANNOTATION),
        "--out-format", "tsv",
    ]
    with counts_path.open("w", encoding="utf-8", newline="") as fh:
        subprocess.run(cmd, check=True, stdout=fh)

    families = parse_gtf_families(ANNOTATION)
    summed_path = args.out_dir / "gensum_families.tsv"
    with counts_path.open("r", encoding="utf-8") as src, summed_path.open(
        "w", encoding="utf-8", newline=""
    ) as dst:
        for line in src:
            cols = line.rstrip("\n").split("\t")
            if cols and cols[0] in families:
                dst.write(f"{cols[0]}\t{len(families[cols[0]])}\t{line}")
    print(f"per-feature table: {counts_path}")
    print(f"family-level sums (GenSum-style): {summed_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
