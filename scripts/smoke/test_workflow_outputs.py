"""Check two named outputs produced by the checked-in workflow examples."""

import argparse
import json
from pathlib import Path


EXPECTED = {"Zeta": {"G1": 3, "G2": 1}, "Alpha": {"G1": 0, "G2": 2}}


def validate(root: Path) -> None:
    for sample, expected in EXPECTED.items():
        directory = root / f"{sample}.count"
        rows = (directory / "counts.tsv").read_text().splitlines()
        # Native tables have a header in multi-input runs, and may include
        # one for a single input. Validate the data by feature identifier.
        if rows[0].startswith("feature\t"):
            rows = rows[1:]
        actual = {gene: int(count) for gene, count in (row.split("\t") for row in rows)}
        if actual != expected or len(actual) != len(rows):
            raise ValueError(f"{sample}: {actual!r} != {expected!r}")
        summary = json.loads((directory / "summary.json").read_text())
        if summary["assigned"] != sum(expected.values()):
            raise ValueError(f"{sample}: assigned count mismatch")
        step = json.loads((directory / "pipeline_step.json").read_text())
        if step["status"] != "ok" or step["step"] != "count":
            raise ValueError(f"{sample}: pipeline step did not complete")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    validate(parser.parse_args().root)
