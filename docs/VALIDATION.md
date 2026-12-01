# Validation status

**What has actually been verified versus what has not.** Nothing in the
"not verified" list may be cited as passing. `CITATION.cff` points to this
file: anyone citing kira-count must read this page first.

Environment note: the spec targeted Rust 1.100.1, which is **not
installed** in this environment (effective stable is 1.100.0); 1.100.1 is a
CI-matrix target only. The toolchain pin is in `rust-toolchain.toml` and
`Cargo.toml` declares `rust-version = 1.100.0`.

## Verified (executed in this repository)

All items below were actually run and passed:

- **`cargo test --locked --all-features` passes: 158 tests total — 149 in
  the library and 9 CLI integration tests.** The 9 integration tests
  (`tests/cli_integration.rs`) run the real built binary:
  1. SAM and its BGZF-BAM equivalent produce byte-identical counts.
  2. Output is byte-identical at `--threads 1/2/4/8`.
  3. `htseq` stdout is exactly sorted feature rows + the five special
     counters in fixed order, with and without `--verbose`.
  4. `featurecounts` writes the count table (`# Program:` header,
     `Geneid Chr Start End Strand Length`) and the `.summary` file.
  5. `index` → `inspect` → `count --index` output equals
     `count --annotation` output byte-for-byte.
  6. Corrupt KCI / corrupt annotation / corrupt alignment inputs exit
     nonzero **without panicking**.
  7. `run` publishes `counts.tsv`, `summary.json`, `pipeline_step.json`;
     `run --count gene,exon` fails explicitly with a "deferred" message.
  8. `benchmark` prints `records/sec` with the `SYNTHETIC` label.
  9. Multiple `--bam` inputs produce one column each, in input order.
- **Internal slow per-base oracle.** `src/counting.rs` contains an
  independent oracle that builds per-base feature sets and scans features
  linearly, and tests compare the interval-set-arithmetic fast path
  against it on synthetic data (unstranded, union/intersection modes).
- **Property-based tests (proptest 1.12.0)** over interval arithmetic,
  CIGAR conversion and related invariants; regressions are pinned under
  `proptest-regressions/`.
- **SAM ≡ BAM:** verified by construction — the integration suite encodes
  the same fixture reads as both SAM text and a hand-built BGZF BAM and
  requires identical output.
- **Determinism across threads:** 1/2/4/8 threads, byte-identical output;
  fixed-point weights (`SCALE = 10^9`) make counter merging order-exact,
  and multimapping picks are seeded SplitMix64.
- **Scalar ≡ AVX2 in UNIT TESTS ONLY:** the AVX2 overlap filter
  (`src/simd.rs`) is implemented and compared against the scalar
  reference in unit tests on the development machine, but it is NOT yet
  wired into the production query path (`FeatureIndex::query` uses the
  scalar entry lists); no speedup is claimed. aarch64/NEON compiles but
  was never run (see below).
- **Corrupted input is a controlled error:** malformed KCI (CRC,
  fingerprint, alignment, count-vs-size, structural checks), malformed
  GTF/GFF3/BED/SAF and non-SAM/BAM garbage all produce nonzero exit and a
  message, never a panic; KCI counts are bounds-checked before
  allocation.
- **Atomic output:** writers buffer fully and rename a temp file into
  place; a test verifies a failed produce leaves no partial file and no
  temp residue.
- **KCI round-trip and corruption handling:** build → load reproduces the
  index; hand-corrupted headers/payloads are rejected with descriptive
  errors (`validate_fails_nonzero_without_panic`).
- **`cargo fmt --check` and `cargo clippy --all-targets --all-features
  -- -D warnings`** pass (see the run record at the bottom of this file).
- **Release build:** `cargo build --release` with thin LTO, 1 codegen
  unit; no compile-time target features, so the binary is portable and
  SIMD stays runtime-detected.

## Not verified (explicitly deferred — never cite as passing)

The following were **NOT executed or verified** in this repository:

- **Differential correctness tests** against HTSeq-count 2.0.5,
  featureCounts 2.1.1, GenSum, RustQC, `summarizeOverlaps`, STAR
  GeneCounts, bedtools, alevin-fry or UMI-tools on shared synthetic or
  real inputs. "Compatible" means documented-default mirroring only
  (`docs/COMPATIBILITY.md`).
- **Real public RNA-seq datasets.** Every accession in
  `docs/BENCHMARKS.md` is a PLANNED placeholder; nothing was downloaded.
- **Comparative benchmarks, throughput or speedup claims** of any kind.
  The one measured number (~625,606 records/sec, `benchmark --records
  2000`, single run, SYNTHETIC) supports no comparison.
- **MultiQC, DESeq2, edgeR, Scanpy, Seurat smoke tests.** The writers emit
  shapes those tools consume (HTSeq-style rows, featureCounts `.summary`,
  MatrixMarket/MEX) but no downstream tool was ever run against the
  output.
- **Fuzz execution** beyond the checked-in proptest suite; no
  `cargo-fuzz`/libFuzzer/AFL campaign was run.
- **aarch64/NEON runtime.** The NEON path compiles for aarch64 targets
  and is architecturally reachable, but was developed and tested only on
  x86-64; it has never executed on an ARM host.
- **AVX-512.** Not implemented.
- **CRAM** input. Not implemented.
- **Single-cell / UMI counting.** `CB`/`UB` tags are parsed but unused;
  no deduplication, no per-barcode matrices.
- **`expr.bin`** and **HDF5/H5AD** output. Not implemented.
- **BAI/CSI indexed region queries.** Alignment input is always read
  end-to-end, never by region.
- **Compressed-gap (CG) long-CIGAR tag.** Not decoded.
- **Single-pass multi-feature counting** (`--count gene,exon`). One
  feature family per pass; multi-family requests fail with an explicit
  "deferred" error (tested).
- **Persistent Genomic Maps (PGM) indices.** Not implemented.
- **`RUSTFLAGS=-Ctarget-cpu=native` builds.** Never built or measured.
- **Official nf-core acceptance.** Never submitted, reviewed or accepted.
- **Published Docker image or Bioconda package.** Neither exists.
- **Rust 1.100.1 toolchain** (not installed here; CI target only).
- **No Cell Ranger, velocyto, STARsolo or alevin-fry equivalence**, and no
  Salmon/kallisto/RSEM equivalence: kira-count does exactly
  alignment-to-feature assignment, not probabilistic transcript
  quantification.

## Re-check instructions

To reproduce the verified list on a machine:

```sh
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --locked --all-features
cargo build --release
```

Latest local run record: 2026-12-01, Rust stable 1.100.0, Windows x86-64;
`fmt` clean, `clippy -D warnings` clean, 158/158 tests passed (149 lib +
9 integration). Re-run and update this section when the tree changes.
