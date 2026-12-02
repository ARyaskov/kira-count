# Compatibility

This document maps `kira-count` 0.1.0 behavior, feature by feature, against the
reference tools whose documented defaults its profiles mirror.

**The central caveat, stated plainly: NO differential test was executed.** No
run of HTSeq-count, featureCounts, GenSum, RustQC, summarizeOverlaps, STAR
GeneCounts, bedtools, alevin-fry, UMI-tools or samtools was made on shared
inputs, and no output of any of them was compared byte-for-byte or
numerically with `kira-count` output. "Compatible" below means *mirroring the
documented defaults and documented output shapes of the pinned versions*;
similar option names are explicitly **not** asserted to have identical
semantics (see the strandedness example under HTSeq/featureCounts below).
The comparison harness scripts referenced by the project plan are **now
committed to this tree** under `scripts/` (differential runners for the
`htseq` and `featurecounts` profiles, GenSum- and RustQC-informed runs,
`compare_counts.py`, benchmark and downstream smoke examples). They are
reference material only and remain **unexecuted**: none of them was run in
the environment where they were written, so no comparison result of any
kind exists.

## Consulted versions (pinned)

| Tool | Version consulted | Notes |
|---|---|---|
| HTSeq-count | 2.0.5 documentation | latest at time of writing is 2.1.2; 2.0.5 is what the `htseq` profile mirrors |
| Subread / featureCounts | 2.1.1 | `featurecounts` subcommand mirrors its documented defaults |
| noodles-bam / noodles-bgzf / noodles-sam | 0.99.0 / 0.53.0 / 0.94.0 | pinned in `Cargo.toml`, exact (`=`) |
| SAM/BAM specification | samtools.github.io/hts-specs | FLAG, CIGAR, BGZF, `NH` semantics |
| GenSum, RustQC, summarizeOverlaps, STAR GeneCounts, bedtools, alevin-fry, UMI-tools, nf-core | documentation only | no code was run |

## Category definitions

- **EXACT semantic** — the same counting rule is implemented per the
  reference's documented behavior; still unverified by differential test.
- **OUTPUT format** — the same on-disk shape is produced; column values may
  differ in unverified edge cases.
- **CLI** — the same option name and documented default exist in this tool's
  matching subcommand.
- **PARTIAL** — implemented, but with a documented divergence listed.
- **UNSUPPORTED** — not implemented; attempting it is an explicit error or
  out of scope.

## HTSeq-count 2.0.5 (`kira-count htseq`)

| HTSeq-count feature | kira-count | Category | Notes |
|---|---|---|---|
| `-m union` / `intersection-strict` / `intersection-nonempty` | `--mode`, same three values, defaults to `union` | EXACT semantic | elementary-interval set arithmetic, not per-base iteration |
| `-s yes` / `no` / `reverse` | mapped to forward / unstranded / reverse | CLI | `-s yes` (forward) is the profile default — *different* from featureCounts |
| `-a 10` (min alignment quality) | `min_mapq = 10` in the `htseq` profile | EXACT semantic | 255 (unavailable) passes the quality filter, matching HTSeq 2.0.5 |
| `-t exon`, `-i gene_id` | `--feature-type exon`, `--group-by gene_id` defaults | CLI | |
| `-r pos` / `name` | `--order pos` / `name`; unsorted input partitions via `--tmp-dir` | PARTIAL | `-r name` streams one fragment at a time assuming name-sorted input; a QNAME reappearing after others becomes a second fragment (`shortcut:` in `src/pairing.rs`) |
| alignment files first, annotation LAST positional | same positional convention | CLI | |
| `--nonunique none/all/fraction` | `none` / `all` / `fraction`, same meaning | EXACT semantic | plus an extra deterministic seeded pick mode not in HTSeq |
| HTSeq default: don't count multimappers | `NonUnique::None` is the `htseq` profile default | EXACT semantic | a missing `NH` tag is never treated as a confirmed unique alignment |
| paired-end fragments count once | paired libraries count fragments (`unit = fragment`), single-end counts reads | EXACT semantic | |
| five special counters `__no_feature`, `__ambiguous`, `__too_low_aQual`, `__not_aligned`, `__alignment_not_unique` | emitted in this fixed order after sorted feature rows | OUTPUT format | missing counters are printed as 0, as HTSeq does |
| `-o` to a file instead of stdout | supported | CLI | |
| `--min-overlap`-style overlap filtering | `--min-overlap` (bases) and fraction filters exist | PARTIAL | HTSeq's exact fractional-overlap semantics were not differentially checked |
| HTSeq "gap" handling via CIGAR `N` | `N`/`D` split aligned blocks | EXACT semantic | |
| HTSeq `--max-read-len`, `-Q`, secondary-alignment options beyond the above | UNSUPPORTED | | not in the mirrored 2.0.5 option set |
| HTSeq Python-ecosystem features (multiple feature types per pass, `--mode` fallbacks) | UNSUPPORTED | | single-pass multi-feature counting is deferred |

## featureCounts 2.1.1 (`kira-count featurecounts`)

| featureCounts feature | kira-count | Category | Notes |
|---|---|---|---|
| `-t exon`, `-g gene_id` | same defaults | CLI | |
| `-s 0/1/2` → unstranded / forward / reverse | mapped; any other value is a configuration error | CLI | `-s 0` (unstranded) is the profile default — *different* from HTSeq's `-s yes`; this is the clearest example of similar option names NOT sharing semantics across profiles |
| `-p` / `--countReadPairs` | supported; fragments counted only when both are set with paired input | EXACT semantic | |
| `--primary` (exclude secondary alignments) | OFF by default; `--primary` sets `skip_secondary` | EXACT semantic | featureCounts 2.1.1 has NO primary filter on by default (observed: defaults keep secondary/supplementary records); `--primary` excludes ONLY 0x100 secondary alignments and keeps supplementary (0x800) records, reported in `Unassigned_Secondary` |
| `-O` (assign to all overlapping features) | `--assign-all`, plus `--fraction` splitting `1/(n*nh)` | EXACT semantic | |
| `-B` (both mates mapped) / `-C` / `-Q` / fragment-length filters | UNSUPPORTED | | corresponding `.summary` categories are written as 0 rather than invented (see `KNOWN_LIMITATIONS.md`) |
| count table: `# Program:` comment, `Geneid Chr Start End Strand Length <samples>` | written with 1-based inclusive back-converted spans and merged-exon `Length` | OUTPUT format | multi-value `Chr/Start/End/Strand` cells joined with `;`, per featureCounts convention |
| `.summary` file with `Status/<sample>` rows and `Assigned`/`Unassigned_*` labels | written next to the output table with MultiQC-friendly labels | OUTPUT format | four indistinguishable categories are always 0; NOT differentially verified |
| `-a` annotation, `-o` output, multiple input BAMs, one column each | supported | CLI | |
| multi-threading | `--threads` exists | PARTIAL | featureCounts' exact thread-ordering behavior is not reproduced, only identical-output determinism |
| `-F SAF/GTF/GFF/BED` annotation formats | GTF, GFF3, BED (3/6/12), SAF supported; format detected from file name | PARTIAL | featureCounts' full format zoo (e.g. `xt` tables) is not implemented |
| index-based random access / annotation caching (`-A`) | replaced by the KCI precompiled index (`kira-count index`) | PARTIAL | different file format, same purpose |
| `--extraAttributes`, long-CIGAR (CG) records | UNSUPPORTED | | CG tag decoding is deferred |

## GenSum / RustQC / summarizeOverlaps / STAR GeneCounts

These four are *informed* interfaces (the native `count`/`run` subcommands
inherit overlap-mode and special-counter concepts from HTSeq-family tools,
and STAR GeneCounts shares the union-mode gene-count problem), not mirrored
CLIs. No differential test was executed against any of them.

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| GenSum's count-then-sum per family | counting is per unit against features; family-level summation is the caller's job | PARTIAL | no GenSum-specific output module |
| RustQC-style per-record QC accounting | `Stats` fields (`total_records`, `total_units`, filter counters) exist | PARTIAL | no RustQC report format is emitted |
| `summarizeOverlaps` (Bioconductor) intersection/union modes | the same three overlap modes exist as native options | EXACT semantic | only for the modes it shares with HTSeq; `summarizeOverlaps`'s weights/`ignore.strand` interplay is unverified |
| STAR `--quantMode GeneCounts` | union-mode gene counts with the native interface | PARTIAL | STAR's fixed column/stride outputs and its `NH` policy are not reproduced |
| STAR GeneCounts multimapper handling | native `--nonunique` policy applies | PARTIAL | |

## bedtools coverage / intersect

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| interval overlap counting against BED features | BED (3/6/12) annotation is supported as input; overlap assignment is the whole tool's purpose | PARTIAL | this is feature-level counting, not per-record `-c`/`-sorted` streaming output |
| bedtools `-split` (BED12 blocks) | BED12 block structure becomes the feature's covered blocks | EXACT semantic | for annotation; read-side splitting is CIGAR-driven |
| `-f` fraction overlap | `--frac-overlap` exists (both read and feature sides) | PARTIAL | bedtools applies `-f` per pair with `--overlapFrac` semantics; not differentially verified |
| per-base output (`-d`), `-hist`, `-wao` classes | UNSUPPORTED | | |
| genome-file sorted-streaming mode | internal per-chromosome bin index replaces it | PARTIAL | |

## alevin-fry / Cell Ranger / STARsolo / velocyto / UMI-tools

**No equivalence is claimed** with alevin-fry, Cell Ranger, STARsolo,
velocyto or any single-cell quantifier. `kira-count` does alignment-to-feature
assignment only.

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| UMI deduplication / correction | UNSUPPORTED | | `CB`/`UB` tags are parsed but unused |
| per-barcode count matrices | UNSUPPORTED | | `write_mtx` fills a single counter column; multi-counter mtx is rejected |
| 10x MEX directory layout | FORMAT layout only (`write_mex_dir`: `matrix.mtx(.gz)`, `features.tsv` with `id\tid\tGene Expression`, `barcodes.tsv`) | OUTPUT format | explicitly makes NO Cell Ranger equivalence claim; no per-barcode semantics |
| probabilistic transcript quantification | UNSUPPORTED | | not an equivalent of Salmon/kallisto/RSEM |
| UMI-tools `dedup`/`extract` | UNSUPPORTED | | |

## samtools / htslib

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| SAM text and BGZF BAM reading, including stdin (`-`) | supported; lazy BAM decoding of only the needed fields | EXACT semantic | SEQ/QUAL bytes are never materialized |
| raw uncompressed BAM (`BAM\1` without BGZF) | UNSUPPORTED | | explicit error: BGZF-compressed BAM required |
| gzip-compressed SAM alignment input | UNSUPPORTED | | any `0x1f 0x8b` alignment input is treated as BAM; a gzip of SAM text will fail as malformed BAM. Gzip is supported for *annotation* and alias tables only |
| BAI/CSI indexed region queries | UNSUPPORTED | | alignment input is always read end-to-end |
| CRAM | UNSUPPORTED | | |
| `samtools view`-style filtering flags | the same FLAG bits (0x100/0x200/0x400/0x800/0x2) are filterable in `count` | PARTIAL | different CLI surface |
| BGZF block structure | handled via noodles-bgzf 0.53.0 | EXACT semantic | decoding is single-threaded (see `KNOWN_LIMITATIONS.md`) |

## noodles (Rust crates)

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| BAM record decoding | noodles-bam 0.99.0, pinned exact | EXACT semantic | |
| BGZF stream handling | noodles-bgzf 0.53.0, pinned exact | EXACT semantic | |
| SAM header/record model | noodles-sam 0.94.0, pinned exact | EXACT semantic | |

## coitrees / interval-tree crates

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| interval-tree overlap queries | implemented with its own per-chromosome sorted entry lists, prefix max-end and fixed-size bins (default 16,384 bp) instead of an external tree crate | PARTIAL | no coitrees dependency; the AVX2 overlap filter exists in `src/simd.rs` (runtime-dispatched inside the module) but is NOT wired into `FeatureIndex::query` (see `KNOWN_LIMITATIONS.md`) |

## nf-core rnaseq / atacseq

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| being runnable from a workflow step (binary in, TSV/summary out) | yes: `run` emits `counts.tsv`, `summary.json`, `pipeline_step.json` | PARTIAL | see `WORKFLOW_INTEGRATION.md`; the `pipeline_step.json` schema is PROVISIONAL |
| official nf-core acceptance | UNSUPPORTED | | never accepted, tested or reviewed by the nf-core community |
| MultiQC integration via featureCounts-style `.summary` | the `.summary` writer uses MultiQC-friendly labels | OUTPUT format | no MultiQC smoke test was executed |
| STAR Salmon featureCounts modules' exact file conventions | only the `.summary` and count-table shapes above | PARTIAL | |

## What compatibility does NOT mean

- It does not assert observed output equality with any reference tool.
- It does not mean the same option flag shares semantics across profiles:
  HTSeq's `-s yes` and featureCounts' `-s 1` are both "forward", but their
  *defaults differ* (`-s yes` vs `-s 0`) and the two profiles keep them
  separate by construction (`src/compatibility.rs` builds each
  `CountingConfig` explicitly).
- It does not cover formats or policies listed as UNSUPPORTED above; see
  `KNOWN_LIMITATIONS.md` for the complete deferred list.
