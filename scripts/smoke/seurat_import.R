args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: Rscript seurat_import.R mex_dir outdir")
if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is required")
if (!requireNamespace("Matrix", quietly = TRUE)) stop("Matrix is required")
path <- function(name) {
  plain <- file.path(args[1], name)
  if (file.exists(plain)) plain else paste0(plain, ".gz")
}
genes <- read.delim(path("features.tsv"), header = FALSE, sep = "\t",
                    colClasses = "character")[[1]]
cells <- readLines(path("barcodes.tsv"))
matrix_path <- path("matrix.mtx")
con <- if (endsWith(matrix_path, ".gz")) gzfile(matrix_path) else file(matrix_path)
expected <- Matrix::readMM(con)
# ReadMtx supports both compressed and plain input and preserves exact gene IDs.
observed <- Seurat::ReadMtx(mtx = matrix_path, cells = path("barcodes.tsv"),
                            features = path("features.tsv"), feature.column = 1,
                            unique.features = FALSE, strip.suffix = FALSE)
if (!identical(rownames(observed), genes) || !identical(colnames(observed), cells) ||
    !identical(dim(observed), dim(expected)) || Matrix::nnzero(observed - expected) != 0L) {
  stop("Seurat changed the matrix axes or values")
}
saveRDS(observed, file.path(args[2], "seurat_counts.rds"))
