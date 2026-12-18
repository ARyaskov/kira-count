"""Validate a real integer 10x MEX directory with Scanpy and Seurat.

The directory must represent actual cells and features. Use the bulk
count-matrix smoke script for sample-wise alignments. Both consumers are
required by default; select one explicitly to test that consumer alone.
"""

from __future__ import annotations

import argparse
import gzip
import subprocess
from pathlib import Path


def read_lines(root: Path, name: str) -> list[str]:
    path = root / name
    gz = path.with_suffix(path.suffix + ".gz")
    if path.is_file() == gz.is_file():
        raise ValueError(f"expected exactly one of {path.name} and {gz.name}")
    if gz.is_file():
        with gzip.open(gz, "rt", encoding="utf-8") as fh:
            return fh.read().splitlines()
    return path.read_text(encoding="utf-8").splitlines()


def inspect_mex(root: Path) -> tuple[list[str], list[str], dict[tuple[int, int], int]]:
    features = [line.split("\t") for line in read_lines(root, "features.tsv")]
    genes = [row[0] for row in features]
    cells = read_lines(root, "barcodes.tsv")
    if any(len(row) != 3 or row[2] != "Gene Expression" for row in features):
        raise ValueError("smoke requires the Gene Expression feature type")
    for axis in (genes, cells):
        if not axis or any(not name for name in axis) or len(set(axis)) != len(axis):
            raise ValueError("empty or duplicate axis label")
    rows = read_lines(root, "matrix.mtx")
    if not rows or rows[0].lower() != "%%matrixmarket matrix coordinate integer general":
        raise ValueError("expected an integer general Matrix Market matrix")
    lines = iter(line for line in rows[1:] if line.strip() and not line.startswith("%"))
    shape = tuple(map(int, next(lines).split()))
    if len(shape) != 3 or shape[:2] != (len(genes), len(cells)):
        raise ValueError("matrix dimensions differ from axis labels")
    entries: dict[tuple[int, int], int] = {}
    for line in lines:
        row, col, count = map(int, line.split())
        if not (1 <= row <= len(genes) and 1 <= col <= len(cells) and count > 0):
            raise ValueError(f"invalid coordinate entry: {line}")
        if (row - 1, col - 1) in entries:
            raise ValueError(f"duplicate coordinate entry: {line}")
        entries[(row - 1, col - 1)] = count
    if len(entries) != shape[2]:
        raise ValueError("matrix entry count mismatch")
    return genes, cells, entries


def check_scanpy(root: Path, outdir: Path, expected) -> None:
    import scanpy as sc

    genes, cells, entries = expected
    compressed = (root / "matrix.mtx.gz").is_file()
    adata = sc.read_10x_mtx(root, var_names="gene_ids", make_unique=False,
                           compressed=compressed)
    if list(adata.var_names) != genes or list(adata.obs_names) != cells:
        raise ValueError("Scanpy changed the matrix axes")
    observed = adata.X.tocoo()
    actual = {(int(gene), int(cell)): value for cell, gene, value
              in zip(observed.row, observed.col, observed.data, strict=True)}
    if actual != entries:
        raise ValueError("Scanpy changed matrix values")
    adata.write_h5ad(outdir / "scanpy.h5ad")


def check_seurat(root: Path, outdir: Path) -> None:
    script = Path(__file__).with_name("seurat_import.R")
    subprocess.run(["Rscript", str(script), str(root), str(outdir)], check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("--out-dir", type=Path, default=Path("bench-out/smoke"))
    parser.add_argument("--consumer", choices=["both", "scanpy", "seurat", "validate"],
                        default="both")
    args = parser.parse_args()
    expected = inspect_mex(args.matrix)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.consumer in ("both", "scanpy"):
        check_scanpy(args.matrix, args.out_dir, expected)
    if args.consumer in ("both", "seurat"):
        check_seurat(args.matrix, args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
