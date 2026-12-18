# kira-count

`kira-count` counts alignment records (SAM/BAM reads, reads, or fragments) against genomic
annotations (GTF, GFF3, BED, SAF). It assigns each counting unit to annotated features using
exact interval set operations, with HTSeq-count- and featureCounts-compatible interfaces and a
versioned binary annotation index (KCI).

**This is alignment-based read/fragment assignment, not probabilistic transcript
quantification.** `kira-count` does not estimate transcript abundances, does not model
multi-mapping transcript-level probabilities, and is not an equivalent of Salmon, kallisto or
RSEM. If you need transcript-level TPM estimates, use a transcript quantifier; if you need
integer gene-level counts for DESeq2/edgeR-style differential analysis, this tool produces
them.

## Scope

* Alignment input: SAM text and BAM (BGZF), including stdin (`-`). BAM decoding is lazy —
  only refID, POS, FLAG, MAPQ, CIGAR, mate fields, TLEN and the `NH`/`CB`/`UB` tags and long CIGARs in `CG` are
  decoded; SEQ/QUAL bytes are never materialized.
* Annotation input: GTF, GFF3, BED (3/6/12 columns), Subread SAF; gzip-decompressed
  transparently; chromosome-name alias tables apply to every annotation format, including
  BED, and to `index` (`--alias-map` is baked into the KCI).
* Counting units: alignment, read (all records with a QNAME), or fragment (paired records;
  the default).
* Overlap resolution: `union`, `intersection-strict`, `intersection-nonempty` (HTSeq-count
  modes), computed with elementary-interval set arithmetic over annotated segments, not
  per-base iteration.
* Compatibility profiles: `htseq` mirrors HTSeq-count 2.0.5 command-line defaults; the
  `featurecounts` subcommand mirrors featureCounts 2.1.1 defaults. The two reference tools
  have **different** defaults (e.g. strandedness), and this crate keeps the profiles separate.
* Multimapping (`NH`) policy: don't count, count all hits, fractional 1/n per overlapping
  feature (HTSeq `--nonunique fraction`; the NH tag does not divide), or deterministic
  seeded pick. A missing `NH` tag is never treated as a confirmed unique alignment.
* Output: native TSV/CSV, HTSeq-style special counters (`__no_feature`, `__ambiguous`, ...),
  featureCounts-style tables plus `.summary`, MatrixMarket (MEX-style) matrices, plain and
  gzipped, written atomically.
* Determinism: results are identical across thread counts; multimapping picks are seeded;
  counters merge in a fixed worker order; fixed-point arithmetic is exact.

Out of scope (not implemented): CRAM, indexed BAM/BAI/CSI region queries, single-cell/UMI
deduplication (`CB`/`UB` are parsed but unused), HDF5/H5AD output, transcript-level
quantification.

## Quickstart

```sh
cargo build --release
```

The binary is `target/release/kira-count`. Run `kira-count --help` or
`kira-count <subcommand> --help` for the full option list.

### Build an annotation index (optional; direct annotation loading is the default)

```sh
kira-count index --annotation genes.gtf --output genes.kci
kira-count inspect --index genes.kci
```

`index` filters by `--feature-type` (default `exon`) and groups by `--group-by`
(default `gene_id`). `--alias-map` resolves chromosome names at build time and stores
the resolved names in the index. `count --index` rejects `--alias-map` and checks any
explicit `--group-by`, `--feature-type` (alias for `--feature`) or `--format` against the
stored build parameters. The loader checks the file magic, version, CRC32 and
FNV-1a fingerprints before using the index.

### Count alignments

```sh
# Native interface: one counter per input, TSV to stdout
kira-count count --bam sample.bam --annotation genes.gtf --out-format tsv

# Multiple inputs, one output column each, MatrixMarket matrix to a file
kira-count count --bam a.bam --bam b.bam --annotation genes.gtf \
    --out-format mtx --output counts.mtx

# From stdin
samtools view -h sample.bam | kira-count count --bam - --annotation genes.gtf

# Or against a prebuilt index
kira-count count --bam sample.bam --index genes.kci
```

Key `count` options: `--unit alignment|read|fragment`, `--stranded unstranded|forward|reverse`,
`--mode union|intersection-strict|intersection-nonempty`, `--nonunique none|all|fraction|random`,
`--order name|pos|unsorted`, `--min-mapq`, `--min-overlap`, `--frac-overlap`,
`--largest-overlap`, `-O/--assign-all`, `--fraction`, `--primary-only`, `--skip-secondary`,
`--skip-supplementary`, `--skip-duplicate`, `--skip-qc-fail`, `--require-proper-pair`,
`--skip-unmapped-mate`, `--min-fragment-len`, `--max-fragment-len`, `--threads`, `--seed`.

### HTSeq-count-compatible interface

```sh
# Options mirror HTSeq-count 2.0.5: -s yes (forward), union mode, -a 10,
# -t exon, -i gene_id; alignment files first, annotation LAST
kira-count htseq -r pos -s yes -m union -a 10 -t exon -i gene_id \
    sample.bam genes.gtf
```

### featureCounts-compatible interface

```sh
# Options mirror featureCounts 2.1.1 defaults: -s 0 (unstranded), -t exon,
# -g gene_id; -O assigns to all overlapping features. --primary opts in to
# featureCounts' on-by-default primary-alignment filter (off here)
kira-count featurecounts -p -s 1 -t exon -g gene_id -a genes.gtf \
    -o counts.tsv --countReadPairs sample.bam other.bam
```

A `counts.tsv.summary` file is written next to the output table.

### Validate

```sh
kira-count validate --annotation genes.gtf --index genes.kci --bam sample.bam
```

Parses the annotation, verifies the KCI index (CRC and fingerprints) and reads the alignment
file through.

### Benchmark

```sh
kira-count benchmark --records 1000000
```

Runs the counting pipeline on synthetic data and reports throughput. This measures this
machine's synthetic pipeline only; it is not a comparative benchmark against any other tool
(no such comparison has been executed, see Status).

## Formats

* **SAM** text and **BAM** (BGZF): grouping is independent of input order. The native
  default, `--order unsorted`, and `--order pos` collate QNAME groups using temporary
  files. With `--order name`, contiguous QNAME groups stream and are checked for repeated
  names within the configured memory budget. For files, a repeat or budget exhaustion
  causes an automatic recount with external grouping. For stdin, use `--order unsorted`
  when contiguous grouping and validation capacity cannot be guaranteed. Alignment-unit
  counting streams individual records without collating QNAMEs.
* **GTF/GFF3**: 9-column text, 1-based inclusive, attributes parsed as `key "value";` (GTF)
  or `key=value;` (GFF3). Malformed attribute text is an error, never silently dropped.
* **BED**: 3, 6 or 12 columns, already 0-based half-open. BED12 block structure becomes the
  feature's covered blocks. `.bed` file names map to BED6 (with required name/score/strand).
* **SAF**: Subread SAF `GeneID Chr Start End Strand`, 1-based inclusive.
* **KCI**: versioned binary annotation index, little-endian with an endianness mark, section
  directory with per-section CRC32, content and parameter FNV-1a fingerprints, and a bin
  index (default bin size 16,384).
* **Output**: native TSV/CSV; HTSeq-style counts (with `__no_feature`, `__ambiguous`,
  `__too_low_aQual`, `__not_aligned`, `__alignment_not_unique` rows); featureCounts-style
  table plus `.summary`; MatrixMarket with a `.mtx.gz`/`tsv.gz` gzip option; `run` writes
  `counts.tsv`, `summary.json` and `pipeline_step.json` into `--out-dir`.

Internally everything is normalized to 0-based half-open intervals. See
`docs/COUNTING_SEMANTICS.md` for coordinate conversion, strandedness rules, the explicit
filter order and accounting invariants, `docs/ARCHITECTURE.md` for the module map and
pipeline, and `docs/ALGORITHMS.md` for the set arithmetic, index query, partitioning,
fixed-point weighting and SIMD dispatch details.

## Build and test

```sh
cargo build --release          # release build (thin LTO, 1 codegen unit)
cargo test --locked --all-features   # unit, property-based (proptest) and CLI integration tests
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
```

* Rust edition 2024, `rust-version = 1.100.0`. The spec targeted Rust 1.100.1, which is not
  installed in this environment; CI should target the full 1.100.x matrix.
* Pinned dependencies: noodles-bam 0.101.0, noodles-bgzf 0.55.0, noodles-sam 0.96.0,
  flate2 1.1.11, clap 4.6.10.
* SIMD (AVX2/NEON) is selected at runtime only; no compile-time target features are enabled,
  so the portable binary runs on any x86-64 or aarch64 host.
* The `mmap` feature (memmap2) is optional and off by default.

## Status / deferred (honesty contract)

This README and the docs describe **implemented behavior of the source code**, not validated
results. The following have **NOT been executed or verified** in this repository and are
explicitly deferred:

* Differential correctness tests against HTSeq-count, featureCounts, GenSum, RustQC,
  summarizeOverlaps or STAR on real or synthetic shared inputs.
* Real public RNA-seq datasets.
* Comparative benchmarks, throughput or speedup claims against any other tool.
* MultiQC / DESeq2 / edgeR / Scanpy / Seurat smoke tests.
* Fuzz execution beyond the proptest suite checked in.
* aarch64/NEON runtime verification (developed and tested on x86-64 only).
* AVX-512 (not implemented).
* CRAM, single-cell/UMI counting, `expr.bin`, HDF5/H5AD.
* BAI/CSI indexed queries (alignment input is read end-to-end, not by region).
* Single-pass multi-feature counting (`--count gene,exon` in one pass; only one feature
  family is supported).
* Persistent Genomic Maps (PGM) indices.
* `RUSTFLAGS=-Ctarget-cpu=native` builds.
* Official nf-core pipeline acceptance.
* Published Docker image or Bioconda package.
* Spec's Rust 1.100.1 toolchain (effective stable is 1.100.0; treat 1.100.1 as a CI-matrix
  target only).

No Cell Ranger, velocyto, STARsolo or alevin-fry equivalence is claimed. `kira-count` is not
an equivalent of Salmon, kallisto or RSEM: it does exactly alignment-to-feature assignment.

Consulted reference versions: HTSeq-count 2.0.5 documentation (latest 2.1.2), Subread /
featureCounts 2.1.1, noodles-bam 0.101.0 / noodles-bgzf 0.55.0 / noodles-sam 0.96.0, and the
SAM/BAM specification (samtools.github.io/hts-specs). Compatibility means mirroring the
documented defaults of those versions; it does not assert observed output equality.

## License

Dual-licensed under MIT (`LICENSE`) or Apache-2.0 (`LICENSE-APACHE`), at your option.
The dual MIT OR Apache-2.0 choice is proposed because no KIRA licensing convention was
available to follow.
