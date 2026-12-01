# Known limitations

Every gap in the honesty contract plus observed limitations of the
implementation. Each item states what happens today, not what might be
added later. Items marked **Deferred** are listed in `docs/ROADMAP.md`
and `README.md` as explicitly not executed or not implemented.

## Honesty-contract gaps (unverified or absent)

1. **No differential tests were executed.** Not against HTSeq-count 2.0.5,
   featureCounts 2.1.1, GenSum, RustQC, summarizeOverlaps, STAR
   GeneCounts, bedtools, alevin-fry, UMI-tools or samtools. Compatibility
   claims mean documented-default mirroring only
   (`docs/COMPATIBILITY.md`).
2. **No real public RNA-seq dataset was processed.** All accessions in
   `docs/BENCHMARKS.md` are PLANNED placeholders.
3. **No comparative benchmark, throughput or speedup claim is backed.**
   The only measured number (~625,606 records/sec, `benchmark --records
   2000`, single run, SYNTHETIC data) supports no comparison with
   anything.
4. **No MultiQC / DESeq2 / edgeR / Scanpy / Seurat smoke test.** Output
   shapes are intended to be consumable; none was ever consumed by those
   tools.
5. **No fuzz execution** beyond the checked-in proptest suite.
6. **aarch64/NEON: compile-only, never run.** Developed and tested on
   x86-64 only; the NEON path is architecturally always-present on
   aarch64 but has never executed on ARM hardware.
7. **AVX-512: not implemented.**
8. **CRAM: unsupported.** SAM text and BGZF BAM only.
9. **Single-cell / UMI counting: unsupported.** `CB`/`UB` tags are parsed
   but unused; no deduplication, no per-barcode matrices.
10. **`expr.bin` and HDF5/H5AD output: not implemented.**
11. **BAI/CSI indexed queries: unsupported.** Alignment input is always
    read end-to-end; no region queries.
12. **CG long-CIGAR tag: not decoded.**
13. **Single-pass multi-feature counting: unsupported.** `run --count
    gene,exon` fails with an explicit "deferred" error (one family per
    pass; tested behavior).
14. **PGM indices: not implemented.**
15. **`target-cpu=native` builds: never built or measured.** SIMD stays
    runtime-detected; no compile-time target features.
16. **Official nf-core acceptance: none.** Never submitted or reviewed.
17. **Published Docker / Bioconda artifacts: none exist.**
18. **Rust 1.100.1: not installed.** Effective stable is 1.100.0;
    1.100.1 is a CI-matrix target only. `rust-version = 1.100.0`.
19. **No equivalence claims** with Cell Ranger, velocyto, STARsolo,
    alevin-fry, Salmon, kallisto or RSEM — the tool does exactly
    alignment-to-feature assignment.

## Observed implementation limitations

20. **Raw uncompressed BAM is explicitly unsupported.** A stream starting
    with `BAM\1` (not BGZF-wrapped) is rejected with "uncompressed BAM is
    not supported; BGZF-compressed BAM required"
    (`src/alignment.rs::from_detected`).
21. **gzip ANNOTATION is supported, but gzip SAM alignment input is not.**
    Annotation and alias-table files are transparently MultiGzDecoder'd;
    on the alignment side, any `0x1f 0x8b` leading bytes are treated as
    BAM, so a gzip of SAM text is misread as (malformed) BAM and fails.
    Pipe SAM through `samtools view -b` or uncompress it.
22. **BGZF decompression is single-threaded.** Record decoding and
    counting parallelize, but the noodles-bgzf stream itself has one
    decompression path; a dense BAM's decode stage is a serial front
    end.
23. **`--memory-limit` caps pairing partitions only.** It sizes the
    external-memory partition buffer for `--order pos/unsorted`
    fragmenting (and error messages point to it); there is no global
    allocator accounting, no hard allocation cap, and mmap-backed pages
    (optional `mmap` feature) are not strictly controlled by it. Treat
    it as an operational budget, as the CLI help states — not a hard
    guarantee.
24. **`--order name` streaming trusts name-sorted input.** A QNAME that
    reappears after other QNAMEs is emitted as a second fragment rather
    than merged (`shortcut:` in `src/pairing.rs`). Use
    `--order unsorted`/`pos` when the sort order is unknown.
25. **GTF attribute escaping is minimal.** Backslash escapes inside
    quoted values are kept as-is (`shortcut:` in `src/annotation.rs`);
    escaped quotes or tabs inside attribute values would be misparsed.
    Malformed attribute text is an error, never silently dropped.
26. **`write_mtx` fills a single Counter column.** One counter occupies
    column 1 regardless of the barcode list length (`shortcut:` in
    `src/output.rs`); per-barcode single-cell matrices need per-barcode
    counters, and mtx output for multiple inputs is rejected with an
    explicit error.
27. **featureCounts `.summary` categories that our stats cannot
    distinguish are reported as 0.** `Unassigned_FragmentLength`,
    `Unassigned_Duplicate`, `Unassigned_Secondary` and
    `Unassigned_NonSplit` are always 0 (folded into flag-filter
    counters), rather than invented. A MultiQC report built from this
    file shows those buckets empty by design.
28. **Multi-input mtx is unsupported** (explicit error; use tsv/csv).
29. **KCI stores no attributes or parent links.** Only group id, strand
    and exon blocks survive; anything else must be re-derived from the
    original annotation.
30. **`summary.json` / `pipeline_step.json` schemas are provisional.**
    The final KIRA schemas were unavailable; keys/shapes may change.
31. **No separate gene-name column in MEX `features.tsv`** (name repeats
    the id); format layout only, no Cell Ranger equivalence.
32. **Fractional `--frac-overlap` uses the full query span** (M+I+S+=+X,
    including soft clips) per the documented `Filters` semantics — a
    deliberate definition, but one that other tools may define
    differently; unverified against any of them.
33. **No peak-memory measurement.** `summary.json`'s
    `peak_memory_bytes` is `null` unless a caller measures it; it is
    never invented.
34. **SIMD kernels are unit-verified but not connected to production
    queries.** The AVX2 overlap filter (`src/simd.rs`) passes its
    scalar-equivalence unit tests, but `FeatureIndex::query` calls only
    the scalar entry lists; wiring is deferred until profiling justifies
    it, and no speedup is claimed.
35. **KCI `bins` are stored but never consumed.** The `bins` section is
    written, CRC-checked and structurally validated, but
    `to_feature_index` and `FeatureIndex::query` do not read it
    (queries use the prefix max-end ranges instead). Forward
    compatibility only; no correctness impact.

## `shortcut:` debt ledger

The actual `shortcut:` comments in `src/`, verbatim locations:

| Location | Limit | Upgrade trigger |
|---|---|---|
| `src/pairing.rs:26` | `InputOrder::Name` streams one fragment at a time and assumes a name-sorted input; a QNAME reappearing after other QNAMEs is emitted as a second fragment | when name-ordered streaming must tolerate unsorted input, use `InputOrder::Unsorted`/`Pos` (already supported) or add a bounded reorder buffer |
| `src/annotation.rs:220` | GTF attribute values keep backslash escapes as-is | when escaped quotes or tabs appear in real inputs |
| `src/output.rs:459` | a single Counter fills column 1 only; per-barcode sc matrices need per-barcode counters | when the single-cell pipeline lands |

No `ponytail:`-style older markers exist in `src/`.
