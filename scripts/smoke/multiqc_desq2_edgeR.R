# Import a real count table into DESeq2 and edgeR and verify its axes and values.
# Usage:
# Rscript scripts/smoke/multiqc_desq2_edgeR.R counts.tsv samples.tsv outdir
# samples.tsv must contain sample and condition columns. For headerless HTSeq
# and native single-sample tables, its order defines the column labels.
# Add --validate-only to exercise import validation without loading packages.

import_counts <- function(counts_path, samples_path) {
  samples <- read.delim(samples_path, header = TRUE, check.names = FALSE,
                        colClasses = "character", quote = "", comment.char = "")
  if (!all(c("sample", "condition") %in% colnames(samples)) ||
      nrow(samples) == 0L || anyNA(samples$sample) ||
      any(!nzchar(samples$sample)) || anyDuplicated(samples$sample) ||
      anyNA(samples$condition) || any(!nzchar(samples$condition))) {
    stop("sample metadata requires unique nonempty sample and condition fields")
  }
  text <- readLines(counts_path)
  text <- text[nzchar(text) & !startsWith(text, "#")]
  if (length(text) == 0L) stop("empty count table")
  first <- strsplit(text[1], "\t", fixed = TRUE)[[1]]
  featurecounts <- identical(first[seq_len(min(6L, length(first)))],
                             c("Geneid", "Chr", "Start", "End", "Strand", "Length"))
  native <- first[1] == "feature"
  metadata_width <- if (featurecounts) 6L else 1L
  labels <- if (featurecounts || native) first[-seq_len(metadata_width)] else samples$sample
  if (length(labels) == 0L || any(!nzchar(labels)) || anyDuplicated(labels) ||
      !setequal(labels, samples$sample)) {
    stop("count column labels differ from sample metadata")
  }
  if (featurecounts || native) text <- text[-1]
  if (length(text) == 0L) stop("empty feature axis")
  rows <- strsplit(text, "\t", fixed = TRUE)
  if (any(lengths(rows) != metadata_width + length(labels))) stop("inconsistent count row width")
  ids <- vapply(rows, function(row) row[1], character(1))
  special <- c("__no_feature", "__ambiguous", "__too_low_aQual",
               "__not_aligned", "__alignment_not_unique")
  keep <- if (!featurecounts && !native) !(ids %in% special) else rep(TRUE, length(ids))
  ids <- ids[keep]
  rows <- rows[keep]
  if (!length(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("invalid feature identifiers")
  tokens <- unlist(lapply(rows, function(row) row[-seq_len(metadata_width)]), use.names = FALSE)
  # DESeq2's integer matrix representation has a signed 32-bit upper bound.
  if (any(!grepl("^[0-9]+$", tokens))) stop("expected nonnegative integer assignment counts")
  numeric_counts <- as.numeric(tokens)
  if (any(!is.finite(numeric_counts)) || any(numeric_counts > .Machine$integer.max)) {
    stop("integer count exceeds the DESeq2 matrix range")
  }
  counts <- matrix(as.integer(numeric_counts), nrow = length(ids), byrow = TRUE,
                   dimnames = list(ids, labels))
  samples <- samples[match(labels, samples$sample), , drop = FALSE]
  rownames(samples) <- samples$sample
  samples$condition <- factor(samples$condition)
  list(counts = counts, samples = samples, featurecounts = featurecounts)
}

smoke <- function(args) {
  validate_only <- "--validate-only" %in% args
  args <- args[args != "--validate-only"]
  if (length(args) != 3L) {
    stop("usage: Rscript multiqc_desq2_edgeR.R counts.tsv samples.tsv outdir [--validate-only]")
  }
  imported <- import_counts(args[1], args[2])
  counts <- imported$counts
  samples <- imported$samples
  outdir <- args[3]
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  # This exported table lets the regression test check exact IDs and values.
  write.table(cbind(feature = rownames(counts), as.data.frame(counts, check.names = FALSE)),
              file.path(outdir, "validated_counts.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)
  if (validate_only) return(invisible(NULL))
  for (pkg in c("DESeq2", "edgeR")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop(paste(pkg, "is required"))
  }
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = samples, design = ~1)
  if (!identical(DESeq2::counts(dds), counts)) stop("DESeq2 changed counts or axes")
  dge <- edgeR::DGEList(counts = counts, group = samples$condition)
  if (!identical(dimnames(dge$counts), dimnames(counts)) ||
      !all(dge$counts == counts)) stop("edgeR changed counts or axes")
  if (!all(dge$samples$lib.size == colSums(counts))) stop("edgeR library sum mismatch")

  if (imported$featurecounts) {
    summary_path <- paste0(args[1], ".summary")
    if (!file.exists(summary_path)) stop("featureCounts summary file is required")
    summary <- read.delim(summary_path, check.names = FALSE)
    if (!identical(colnames(summary), c("Status", colnames(counts))) ||
        anyDuplicated(summary$Status) || !("Assigned" %in% summary$Status)) {
      stop("summary categories or sample columns are invalid")
    }
    if (!nzchar(Sys.which("multiqc"))) stop("MultiQC is required for featureCounts summary")
    # Restrict discovery to the specific summary file under validation.
    status <- system2("multiqc", c(shQuote(summary_path), "-o", shQuote(outdir), "--force"))
    if (status != 0L || !file.exists(file.path(outdir, "multiqc_report.html"))) {
      stop("MultiQC did not create its report")
    }
    data_path <- file.path(outdir, "multiqc_data", "multiqc_featurecounts.txt")
    if (!file.exists(data_path)) stop("MultiQC did not parse the featureCounts summary")
  }
  message("DESeq2 and edgeR imported the validated count matrix")
}

if (sys.nframe() == 0L) smoke(commandArgs(trailingOnly = TRUE))
