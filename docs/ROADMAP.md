# Roadmap

See [validation](VALIDATION.md) for the current checks and
[known limitations](KNOWN_LIMITATIONS.md) for unsupported inputs.

## Phase 1 — core counting (DELIVERED)

- SAM text and BGZF BAM alignment input, including stdin; lazy BAM
  decoding (only refID, POS, FLAG, MAPQ, CIGAR, mate fields, TLEN,
  `NH`/`CB`/`UB` — SEQ/QUAL never materialized).
- GTF, GFF3, BED (3/6/12), SAF annotation parsing with 1-based→0-based
  conversion at parse time; chromosome alias tables; transparent gzip
  annotation/alias input.
- Counting units: alignment / read (template and end) / fragment (paired).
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
  spans, merged-exon Length) plus a 14-category `.summary`.
- MatrixMarket coordinate output and 10x-MEX-style directory layout
  with separate sample and barcode interfaces.
- gzip-compressed output variants; atomic writes everywhere.
- `run` publishing `counts.tsv` + `summary.json` + `pipeline_step.json`
  (provisional KIRA schemas).
- Determinism: byte-identical output across 1/2/4/8 threads; fixed-point
  weights (`SCALE = 10^9`); seeded SplitMix64 multimapping picks.

## Phase 3 — validation and packaging (DELIVERED)

- Unit and integration tests under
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

- Block-wise interval pruning, cached feature lengths and validated KCI bin
  offsets. The production query remains scalar.
- Buffered small inputs, recursively split spill partitions, batch assignment,
  lazy fractional counters and parallel BGZF decompression.

## Phase 5 — differential validation and ecosystem

The reference suite exercises featureCounts, HTSeq, bedtools and htslib on
synthetic data. The next step is a versioned public dataset with a matched
reference and annotation, stratified by read layout and ambiguity class.
Track runtime, peak memory, temporary bytes and result hashes separately.
Keep smoke checks for workflow engines and downstream matrix readers distinct
from biological validation.

## Phase 6 — expanded formats

Native count and run support indexed BAM alignment queries and reference-backed
CRAM files. Remaining possibilities include CRAM region access, multi-family
counting, a mapped index layout and additional matrix encodings. A new index
version should have a migration test and a demonstrated workload benefit.
Single-cell quantification would require independent definitions of barcode
correction, UMI deduplication and cell calling.
