# Development-only smoke example: MultiQC + DESeq2 + edgeR round-trip.
#
# REQUIRED external tools/libraries: R (>= 4.x) with MultiQC (called via
# its Python CLI), DESeq2 and edgeR. NONE of them were available in this
# environment, so this script was NOT executed and NO result is recorded
# here. This is the downstream-tool smoke example referenced by
# docs/COMPATIBILITY.md; it is development-only and not part of the shipped
# tool.
#
# Usage (NOT run here):
#   Rscript scripts/smoke/multiqc_desq2_edgeR.R <counts.tsv> [outdir]
#
# Input format: a kira-count featureCounts-style table
# (Geneid Chr Start End Strand Length <sample columns>) or a
# kira-count htseq-style TSV (feature-id + count). Data comes only from
# the file argument and the checked-in fixtures under tests/fixtures/;
# there is no network access.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: Rscript scripts/smoke/multiqc_desq2_edgeR.R <counts.tsv> [outdir]")
}
counts_path <- args[[1]]
outdir <- if (length(args) >= 2) args[[2]] else "bench-out/smoke"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- DESeq2 smoke (REQUIRED: DESeq2 not available here; NOT executed) ---
run_deseq2 <- function(counts_path, outdir) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    message("DESeq2 not installed; skipping (this environment had none)")
    return(invisible(NULL))
  }
  counts <- read.delim(counts_path, header = TRUE)
  # Keep numeric count columns only (drop Geneid/Chr/Start/End/Strand/Length
  # metadata columns when present).
  if (ncol(counts) > 6) counts <- counts[, 7:ncol(counts), drop = FALSE] else counts <- counts[, -1, drop = FALSE]
  row.names(counts) <- NULL
  coldata <- data.frame(condition = rep(c("A", "B"), length.out = ncol(counts)),
                        row.names = colnames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = as.matrix(counts), colData = coldata, design = ~ condition
  )
  res <- DESeq2::results(DESeq2::DESeq(dds, quiet = TRUE))
  write.csv(as.data.frame(res), file.path(outdir, "deseq2_results.csv"))
  message("DESeq2 smoke written to ", file.path(outdir, "deseq2_results.csv"))
}

# --- edgeR smoke (REQUIRED: edgeR not available here; NOT executed) ---
run_edger <- function(counts_path, outdir) {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    message("edgeR not installed; skipping (this environment had none)")
    return(invisible(NULL))
  }
  counts <- read.delim(counts_path, header = TRUE)
  if (ncol(counts) > 6) counts <- counts[, 7:ncol(counts), drop = FALSE] else counts <- counts[, -1, drop = FALSE]
  y <- edgeR::DGEList(counts = as.matrix(counts))
  y <- edgeR::calcNormFactors(y)
  write.csv(y$counts, file.path(outdir, "edger_counts.csv"))
  message("edgeR smoke written to ", file.path(outdir, "edger_counts.csv"))
}

# --- MultiQC smoke (REQUIRED: multiqc CLI not available here; NOT executed) ---
run_multiqc <- function(counts_dir, outdir) {
  # kira-count writes a MultiQC-friendly `.summary` next to featureCounts
  # tables. If the counts file sits next to one, run multiqc over the dir.
  if (Sys.which("multiqc") == "") {
    message("multiqc CLI not installed; skipping (this environment had none)")
    return(invisible(NULL))
  }
  status <- system2("multiqc", c(counts_dir, "-o", outdir, "--force"))
  if (status != 0) {
    message("multiqc returned status ", status)
  }
}

counts_dir <- dirname(normalizePath(counts_path))
run_deseq2(counts_path, outdir)
run_edger(counts_path, outdir)
run_multiqc(counts_dir, outdir)
message("smoke example complete; artifacts in ", outdir)
