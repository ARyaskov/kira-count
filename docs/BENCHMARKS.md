# Benchmarks

**Status up front: the ONLY real measured number in this project is the
synthetic-pipeline throughput below. No comparative benchmark has ever been
executed. No speedup claim of any kind is made against any other tool.**

## The one measured number

| Metric | Value | Context |
|---|---|---|
| Synthetic counting-pipeline throughput | **~625,606 records/sec** | `kira-count benchmark --records 2000`, **single run**, SYNTHETIC data, this development machine, unmeasured statistical confidence |

Labels that apply to this number, unconditionally:

- **SYNTHETIC.** The benchmark generates its own synthetic alignment
  records and annotation; nothing real was processed.
- **NO COMPARATIVE SPEEDUP CLAIM.** This number has no denominator. It was
  not compared with HTSeq-count, featureCounts, STAR, samtools, or any
  other tool, on any input. It cannot be used to claim kira-count is
  faster or slower than anything.
- **Single run, small workload** (2,000 records): it has no error bars, no
  cold/warm distinction and no statistical standing. It exists to prove
  the benchmark path runs and reports, not to characterize performance.

## Reproducible framework (what exists)

The `benchmark` subcommand runs the counting pipeline on synthetic data
generated in-process and reports records/sec on stdout with the SYNTHETIC
label:

```sh
cargo build --release
kira-count benchmark --records 2000        # smoke scale
kira-count benchmark --records 1000000     # where any meaningful number would come from
```

A CLI integration test (`benchmark_reports_synthetic_throughput`) asserts
that the output contains `records/sec` and `SYNTHETIC`. There is no JSON
export, no warmup phase, no repeat loop and no statistical summary in the
current implementation; capture below describes what a *credible* run
must add, most of which does not exist yet.

## Metrics a credible run must capture

- Wall-clock seconds and records/sec, over ≥ 5 repeats with a warmup run
  discarded.
- CPU-seconds and effective parallel efficiency at fixed thread counts.
- Peak RSS (the `summary.json` `peak_memory_bytes` field is `null` unless
  measured; never invented).
- Records/sec split per pipeline stage if measured: BGZF decode, record
  parse, fragment grouping, overlap query, aggregation, output.
- Output file sizes and annotation/index sizes for context.

## Dataset plan — PLANNED, accessions are PLACEHOLDERS ONLY

**Nothing below has been downloaded or run. The accession slots are
`PLANNED-<n>` placeholders. No accession, checksum, file size or metadata
for any real dataset is written here, because none was fetched.**

| Slot | PLANNED placeholder | Purpose (when filled) |
|---|---|---|
| 1 | `PLANNED-1` | small single-lane RNA-seq FASTQ→BAM fixture for CI-scale differential runs vs HTSeq-count 2.0.5 and featureCounts 2.1.1 |
| 2 | `PLANNED-2` | mid-size ENCODE-style paired-end BAM for thread scaling and cold/warm cache runs |
| 3 | `PLANNED-3` | large multi-lane WGS/RNA-seq BAM for external-memory (`--order pos/unsorted` partitioned) pairing measurements |
| 4 | `PLANNED-4` | splice-heavy (long-read-style CIGAR) alignment set to exercise `N`-block splitting and the deferred CG tag |
| 5 | `PLANNED-5` | annotation suites (GENCODE-style GTF, RefSeq GFF, BED12, SAF exports of the same annotation) for cross-format equivalence |

Checksums, mirrors and exact parameters will be recorded in this table
only when the files are actually obtained.

## Measurement matrix (planned, not executed)

- **Cold vs warm cache:** drop OS caches / fresh process per repeat vs
  repeated runs on the same annotation and index; measure annotation
  parse time vs KCI load time separately.
- **Direct annotation vs precompiled index:** `count --annotation` vs
  `index` + `count --index` on identical inputs; report parse, validate,
  load and count phases. (The equivalence `--index == --annotation` is
  verified by a CLI test; the *time* difference is not measured.)
- **Thread scaling:** 1/2/4/8/nproc threads on one input; determinism
  (byte-identical output) is tested at 1/2/4/8 already; *speedup* is not
  measured.
- **Direct-annotation vs index across annotation sizes:** small and
  genome-scale annotation slots above.
- **External memory:** `--order pos/unsorted` with constrained
  `--memory-limit` to force partitioning, measuring peak RSS and total
  time against in-memory name-sorted runs.

## What this document deliberately does not contain

- Any number for HTSeq-count, featureCounts, GenSum, RustQC,
  summarizeOverlaps, STAR GeneCounts, bedtools, alevin-fry or samtools.
- Any ratio, speedup, "N×" or percentile derived from a comparison.
- Any SIM derived from the single synthetic number above.

When differential benchmarks eventually run, each result must land here
with: date, tool version, input accession + checksum, command lines,
machine description, repeats and variance — and a copy of the same setup
run for kira-count on identical inputs.
