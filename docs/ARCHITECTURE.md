# Architecture

How `kira-count` is organized: what each module owns, how the library relates to the thin
CLI, and how data flows through the pipeline. This document describes the code as it exists
in this repository.

## Library vs CLI

The crate is a library (`kira_count`) plus a thin binary that is a two-line wrapper:

* `src/main.rs` calls `kira_count::cli::entry()`, maps `Ok(())` to exit code 0, runtime
  errors to exit code 1 (with `error: ...` on stderr), and clap handles usage errors with
  exit code 2.
* `src/cli.rs` defines the commands, translates flags into library parameters and
  formats their results. The `pipeline` module owns feature loading, input grouping,
  retries and worker scheduling. The `cli::run_count` entry point and its public types
  remain available as re-exports.

All diagnostics and progress go to stderr; stdout carries only machine-readable tables and
reports.

## Module map

| Module | Owns |
|---|---|
| `alignment` | SAM text and BAM (BGZF) readers producing normalized `AlignmentRecord`s. Lazy BAM decoding: only refID, POS, FLAG, MAPQ, CIGAR, mate fields, TLEN and `NH`/`CB`/`UB` are decoded, with long CIGARs reconstructed from `CG`; SEQ/QUAL are skipped by offset arithmetic. Uses noodles-bgzf 0.55.0 for decompression and noodles-bam 0.101.0 for magic/header checks, with manual little-endian record-field decoding (deliberate deviation: noodles record buffers would materialize SEQ/QUAL). |
| `cigar` | CIGAR parsing and aligned-block derivation. Only `M`/`=`/`X` cover reference bases; `D`/`N` split blocks; `N` additionally yields a splice junction. |
| `annotation` | Parsing GTF, GFF3, BED (3/6/12) and SAF into normalized `FeatureRecord`s, coordinate conversion to 0-based half-open, chromosome alias maps. Malformed attributes are errors. |
| `index` | `FeatureIndex`: deterministic interning of chromosome and feature (group) names, per-chromosome block entries sorted by `(start, end, feature_id)` with a prefix maximum of `end` for pruned binary-search queries, merged per-feature segments and strands. |
| `kci` | Versioned binary `.kci` index file: optional caching layer over `annotation` + `index::build`. Magic, version, endianness mark, section directory with per-section CRC32, content and parameter FNV-1a fingerprints, bin index. Full validation precedes transfer of normalized dictionaries and query entries into `FeatureIndex`. |
| `interval` | `Interval` (0-based half-open), `Strand`, `merge_segments`, two-list `overlap_length`, `OverlapMode` and `resolve_mode` (the elementary-interval set arithmetic). |
| `counting` | The counting engine: `CountingUnit`, `Strandedness`, `NonUnique`, `Filters`, the fixed-point `SCALE`, `assign` with its explicit 10-step filter order, and run `Stats`. |
| `aggregate` | `Counter`: per-feature integer and fixed-point fractional vectors, HTSeq-style special counters, `merge_thread_counters`, `fmt_fixed`. |
| `pairing` | Fragment grouping by QNAME with bounded memory: validated streaming for contiguous QNAME groups, external hash partitioning (64 partitions of length-prefixed encoded records) for `pos`/`unsorted`. No record is silently dropped. |
| `simd` | Runtime-detected AVX2/NEON plus portable scalar reference for candidate overlap filtering. No compile-time target features. |
| `compatibility` | Named profiles (`native`, `htseq`, `featurecounts`) that build explicit `CountingConfig`s mirroring HTSeq-count 2.0.5 and featureCounts 2.1.1 defaults. |
| `output` | All writers: native TSV/CSV, HTSeq-style counts (single and multi-sample), featureCounts table plus `.summary`, MatrixMarket, `summary.json` / `pipeline_step.json`, and atomic file placement. Deterministic: sorted rows, caller's input order. |
| `error` | `thiserror` error type (`Io`, `Format`, `InvalidCoordinate`, `Corrupt`, `Unsupported`, `Config`). Input problems are errors, never panics. |
| `cli` | Clap definition, subcommand handlers and compatibility profiles. |
| `pipeline` | Feature loading, counting-unit selection, grouping retries and parallel assignment. |

## Separation of concerns

Counting semantics (`counting`, `interval::resolve_mode`, `aggregate`) are independent of:

* **Decoding** — `alignment` and `cigar` produce plain `AlignmentRecord`s; nothing about
  counting leaks into them.
* **Annotation/index** — `annotation`, `index`, `kci` produce a `FeatureIndex` that is
  shared immutably during counting.
* **Scheduling** — `pairing` decides how records become fragments; `pipeline::count_reader`
  decides how fragments are shipped to workers.
* **Output** — `output` consumes finished `Counter`s only; writers never re-derive counts.

## Pipeline

For each alignment input (one `count_reader` call per input, sequentially):

```
file/stdin
  └─ Reader (SAM text or BAM/BGZF; single-threaded decode)
       └─ pairing::fragment_source          (QNAME grouping; external-memory
       │                                     64-partition spill for pos/unsorted)
            └─ main thread: producer loop
                 │   Fragment (or per-record units when --unit alignment)
                 ▼
             sync_channel::<Fragment>(1024)        (bounded backpressure)
                 ▼
             N worker threads, each with its own Counter, assigning
             fragments against the immutably shared FeatureIndex,
             Header and CountingConfig        (assign(): 10-step filter order)
                 ▼
             merge_thread_counters in fixed worker-index order
                 ▼
             Counter (one per input, in input order) → output writers
             (atomic_write: temp file + rename)
```

Properties:

* **Bounded parallelism**: `--threads` workers each own a `Counter`; no locks are held
  during assignment because the index and config are immutable for the run.
* **Bounded channel**: `sync_channel(1024)` applies backpressure; the producer blocks
  rather than growing memory.
* **Determinism**: weights are exact fixed-point integers and counters merge in a fixed
  worker-index order, so results are identical for any thread count. `--seed` fixes
  multimapping picks.
* **Provenance**: the annotation source is fingerprinted (FNV-1a for `.kci`, file hash for
  direct annotation) and reported with the run.

## What is single-threaded today

* **BGZF/BAM decoding** — the BGZF reader inflates one block stream; background
  decompression is single-threaded, so compressed BAM input is bounded by single-stream
  inflate throughput regardless of `--threads`.
* **Annotation parsing and index building** — one pass, one thread.
* **The pairing producer** — record reading, partitioning/spill and fragment emission run on
  the main thread.
* **Output writing** — one writer per output file, sequential.

Parallelism covers fragment assignment only. `--memory-limit` is an operational budget that
caps each external-memory pairing partition (64 of them) or the nominal QNAME validation
set for explicit name grouping. General heap use, memory-mapped index pages, and reader
buffers are outside the budget.
