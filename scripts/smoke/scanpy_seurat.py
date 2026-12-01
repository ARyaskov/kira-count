"""Development-only smoke example: Scanpy (and, via rpy2, Seurat) round-trip.

REQUIRED external libraries: scanpy (>= 1.10) for the Scanpy smoke and
rpy2 + R with Seurat for the Seurat smoke. NONE of them were available in
this environment, so this script was NOT executed and NO result is
recorded here. This is the downstream-tool smoke example referenced by
docs/COMPATIBILITY.md; it is development-only and not part of the shipped
tool.

Usage (NOT run here):
    python scripts/smoke/scanpy_seurat.py <matrix.mtx or mex-dir> [outdir]

Input format: a kira-count MatrixMarket file or a kira-count MEX-style
directory (matrix.mtx, features.tsv, barcodes.tsv). Data comes only from
the file argument and the checked-in fixtures under tests/fixtures/;
there is no network access.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def run_scanpy(path: Path, outdir: Path) -> bool:
    """Smoke: load the matrix with scanpy and save an H5AD. NOT executed here."""
    try:
        import scanpy as sc
    except ImportError:
        print("scanpy not installed; skipping (this environment had none)", file=sys.stderr)
        return False
    if path.is_dir():
        adata = sc.read_10x_mtx(path, var_names="gene_symbols", make_unique=True)
    else:
        adata = sc.read(path)
    out = outdir / "scanpy.h5ad"
    adata.write_h5ad(out)
    print(f"scanpy smoke written to {out}")
    return True


def run_seurat(path: Path, outdir: Path) -> bool:
    """Smoke: load the same matrix into Seurat via rpy2. NOT executed here."""
    try:
        import rpy2.robjects as ro
    except ImportError:
        print("rpy2 not installed; skipping (this environment had none)", file=sys.stderr)
        return False
    if path.is_dir():
        script = f"""
        seurat_dir <- "{path.as_posix()}"
        if (!requireNamespace("Seurat", quietly = TRUE)) {{
            message("Seurat not installed; skipping")
        }} else {{
            obj <- Seurat::Read10X(seurat_dir)
            write.csv(as.data.frame(obj), file.path("{outdir.as_posix()}", "seurat_counts.csv"))
        }}
        """
    else:
        script = f"""
        if (!requireNamespace("Seurat", quietly = TRUE)) {{
            message("Seurat not installed; skipping")
        }} else {{
            m <- Seurat::ReadMtx(
                mtx = "{path.as_posix()}",
                cells = "tests/fixtures/barcodes.tsv",
                features = "tests/fixtures/features.tsv",
            )
            write.csv(as.data.frame(m), file.path("{outdir.as_posix()}", "seurat_counts.csv"))
        }}
        """
    ro.r(script)
    print(f"seurat smoke written to {outdir / 'seurat_counts.csv'}")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("matrix", type=Path, help="matrix.mtx file or MEX directory")
    parser.add_argument("--out-dir", type=Path, default=Path("bench-out/smoke"))
    args = parser.parse_args()

    if not args.matrix.exists():
        print(f"matrix input not found: {args.matrix}", file=sys.stderr)
        return 1
    args.out_dir.mkdir(parents=True, exist_ok=True)

    ok_scanpy = run_scanpy(args.matrix, args.out_dir)
    ok_seurat = run_seurat(args.matrix, args.out_dir)
    if not (ok_scanpy or ok_seurat):
        print("no smoke could run: scanpy and rpy2 were both unavailable", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
