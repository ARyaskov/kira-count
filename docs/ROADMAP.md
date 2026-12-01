# Roadmap

Phases as actually delivered. "Delivered" means implemented in this
source tree and covered by the tests in `docs/VALIDATION.md`; deferred
items are named with their concrete next step. **No differential
comparison, real-dataset run or comparative benchmark has ever been
executed** (see `VALIDATION.md`), so "delivered" never implies
"validated against reference tools".

## Phase 1 — core counting (DELIVERED)

- SAM text and BGZF BAM alignment input, including stdin; lazy BAM
  decoding (only refID, POS, FLAG, MAPQ, CIGAR, mate fields, TLEN,
  `NH`/`CB`/`UB` — SEQ/QUAL never materialized).
- GTF, GFF3, BED (3/6/12), SAF annotation parsing with 1-based→0-based
  conversion at parse time; chromosome alias tables; transparent gzip
  annotation/alias input.
- Counting units: alignment / read (QNAME) / fragment (paired).
- Overlap modes union / intersection-strict / intersection-nonempty via
  elementary-interval set arithmetic.
- HTSeq-count 2.0.5 and featureCounts 2.1.1 profile subcommands with
  explicitly separate defaults (`src/compatibility.rs`).
- Multimapping `NH` policies: none / all / fraction / seeded
  deterministic pick.
- Strandedness, MAPQ, flag filters, overlap-fraction filters, TLEN
  bounds, proper-pair and mate-mapped requirements.

## Phase 2 — outputs and interfaces (DELIVERED)

- Native TSV/CSV tables, single- and multi-input (one column per input,
  input order preserved).
- HTSeq-style output with the five special counters in fixed order.
- featureCounts-style table (`# Program:` header, 1-based back-converted
  spans, merged-exon Length) plus `.summary` (four indistinguishable
  categories written as 0 — see `KNOWN_LIMITATIONS.md`).
- MatrixMarket coordinate output and 10x-MEX-style directory layout
  (single-counter column; no Cell Ranger equivalence claim).
- gzip-compressed output variants; atomic writes everywhere.
- `run` publishing `counts.tsv` + `summary.json` + `pipeline_step.json`
  (provisional KIRA schemas).
- Determinism: byte-identical output across 1/2/4/8 threads; fixed-point
  weights (`SCALE = 10^9`); seeded SplitMix64 multimapping picks.

## Phase 3 — validation and packaging (DELIVERED)

- 157 tests (148 lib + 9 CLI integration) passing under
  `cargo test --locked --all-features`, including the internal slow
  per-base oracle, proptest properties, SAM≡BAM, corrupted-input
  controlled errors, atomic-output behavior and KCI round-trip.
- `cargo fmt --check`, `cargo clippy --all-targets --all-features -- -D
  warnings` clean; release build with thin LTO, 1 codegen unit.
- KCI binary index: magic/version/endian-mark header, CRC32 per section,
  FNV-1a content+params fingerprints, deterministic byte-identical
  builds, panic-free validating parser, optional mmap load, `inspect`
  and `validate` subcommands.
- Honest documentation set: README Status, `COUNTING_SEMANTICS.md`,
  `ARCHITECTURE.md`, `ALGORITHMS.md` plus the six docs referenced here.

## Phase 4 — performance (PARTIAL)

Delivered:

- KCI precompiled index (direct annotation remains the default path).
- Parallel counting with a deterministic merge order (worker-index
  order), bounded by fixed-point exactness.
- AVX2 overlap filtering with runtime detection, scalar fallback for
  coordinates ≥ `i64::MAX` and small candidate sets; portable binary
  (no compile-time target features).
- External-memory pairing: `--order pos/unsorted` partitions input to
  temporary files under `--tmp-dir` with a `--memory-limit` partition
  budget, keeping memory bounded by the largest partition.
- Corrupt-input hardening in the KCI parser (bounded counts before
  allocation).

Deferred within phase 4 (next steps in parentheses):

- **Measured SIMD speedups** — the scalar-vs-AVX2 equivalence is tested,
  no speedup was measured (benchmark both backends over the same
  candidate sets; only then record numbers in `BENCHMARKS.md`).
- **PGO / profile-guided builds** (add a profile-data workflow and
  rebuild with `-Cprofile-generate`/`-Cprofile-use`).
- **AVX-512 paths** (extend `simd.rs` with an AVX-512VL backend behind
  runtime detection once an AVX-512 host is available for testing).
- **PGM (Persistent Genomic Maps) indices** (evaluate against the bin
  index for annotation-update-heavy workloads).
- **`target-cpu=native` builds** (build and measure; portable default
  stays).

## Phase 5 — differential validation and ecosystem (DEFERRED)

Not started. Concrete next steps:

1. Commit the comparison harness scripts under `scripts/` (DONE: the
   differential runners, `compare_counts.py`, benchmark and smoke
   examples, plus the `fuzz/` targets, are committed but still
   UNEXECUTED — no harness run or fuzz campaign has happened). Pin
   HTSeq-count 2.0.5 and featureCounts 2.1.1, then run synthetic
   shared-input differential tests first, then real datasets.
2. Fill the `PLANNED-1..5` dataset slots in `docs/BENCHMARKS.md` with
   real accessions and checksums; record repeats and variance.
3. MultiQC smoke test on the `.summary` output; DESeq2/edgeR round-trip
   on the count matrix.
4. Scanpy/Seurat smoke test only if per-barcode MEX becomes a real
   target (requires per-counter mtx first).
5. Fuzz campaign (`cargo-fuzz`) over the KCI parser and annotation
   parsers, beyond the proptest suite.
6. aarch64/NEON runtime verification on real ARM hardware; scalar≡NEON
   tests there.
7. nf-core submission attempt (rnaseq module proposal) and
   Docker/Bioconda packaging with versioned releases.
8. Once the real KIRA schemas are published, freeze `summary.json` /
   `pipeline_step.json` and remove the provisional-schema caveat.

## Phase 6 — expanded feature scope (DEFERRED)

Not started. Concrete next steps, in rough order of leverage:

1. **CRAM input** (noodles-crate evaluation; keep the lazy-decode
   discipline).
2. **BAI/CSI indexed region queries** (noodles-csi/bam indexed reader;
   requires deciding region-query semantics for fragment grouping).
3. **CG long-CIGAR tag decoding** (extend the CIGAR record model; the
   `D`/`N` block logic already exists).
4. **Single-pass multi-feature counting** (`--count gene,exon`): one
   index per family and one aggregation pass per family; currently a
   multi-family request is an explicit "deferred" error (tested).
5. **UMI-aware counting**: CB/UB parsing already happens; add
   deduplication policies and per-barcode counters (unblocks real per-
   barcode MEX output).
6. **HDF5/H5AD and `expr.bin` outputs** (add `hdf5` writer behind a
   feature flag; keep the atomic-write contract).
7. **PGM indices** (if phase 4 evaluation favors them).

Deliberately out of scope, permanently: probabilistic transcript
quantification (Salmon/kallisto/RSEM territory) and any Cell Ranger /
velocyto / STARsolo / alevin-fry equivalence.
