# Compatibility

This document maps `kira-count` 0.2.0 working-tree behavior, feature by feature, against the
reference tools whose documented defaults its profiles mirror.

## Reproducible differential checks

Build the default features and run the following commands with the reference
versions in the differential CI job. Only small, explicitly constructed
fixtures are covered. A passing run checks 132 table or geometry comparisons.
See [real-data validation](VALIDATION.md) for the independent panels.

```sh
cargo build --locked
python -m unittest discover -s scripts/differential
python scripts/differential/reference_suite.py --kira-bin target/debug/kira-count
```

- featureCounts 2.1.1 checks labeled count vectors and all 14 summary rows.
  The comparator also checks merged length and the multiset of linked exon
  tuples (Chr, Start, End, Strand). Equal coordinates retain their multiplicity.
  The order of exons within a gene may differ.
  Fractional tables allow an absolute difference of 0.005 because the reference
  prints two decimals. Other featureCounts comparisons require exact counts.
- HTSeq-count 2.0.5 checks all genes and all five special counters. The tolerance
  is 0.000001. Headerless Kira input is compared with the same records plus
  a sequence dictionary for HTSeq. The reference featureCounts executable
  rejected headerless input on the test host.
- bedtools 2.31.1 provides independent split-alignment intersections. The
  comparison collapses exon hits to distinct read and gene pairs.
- The htslib bindings in pysam create BAM indexes and reference-backed CRAM.
  Kira queries are compared with htslib fetch results, and Kira CRAM counts
  are compared with their source SAM.
- The in-process small-data oracle expands CIGAR operations per base on each
  reference, checks feature sets and compares fixed-point contributions.
  Counts and labels are the contract. Program comments and formatting can vary.

## Consulted versions (pinned)

| Tool | Version consulted | Notes |
|---|---|---|
| HTSeq-count | 2.0.5 documentation | latest at time of writing is 2.1.2; 2.0.5 is what the `htseq` profile mirrors |
| Subread / featureCounts | 2.1.1 | `featurecounts` subcommand mirrors its documented defaults |
| noodles-bam / noodles-bgzf / noodles-sam | 0.101.0 / 0.55.0 / 0.96.0 | pinned in `Cargo.toml`, exact (`=`) |
| SAM/BAM specification | samtools.github.io/hts-specs | FLAG, CIGAR, BGZF, `NH` semantics |
| GenSum, RustQC, summarizeOverlaps, STAR GeneCounts, alevin-fry, UMI-tools, nf-core | documentation only | no code was run |

## Category definitions

- **EXACT semantic** — the same counting rule is implemented per the
  reference's documented behavior; coverage is limited to the cases above.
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
| `-r pos` / `name` | Same flags and `name` default as HTSeq 2.0.5 | PARTIAL | `-r name` validates contiguous QNAME groups within the memory budget and retries an improperly grouped file with external collation. Stdin requires `-r pos` if the groups are noncontiguous. Exact validation spills names to disk when necessary. |
| alignment files first, annotation LAST positional | same positional convention | CLI | |
| `--nonunique none/all/fraction` | `none` / `all` / `fraction`, same meaning | EXACT semantic | the random policy uses a reproducible Kira seed |
| HTSeq default: don't count multimappers | `NonUnique::None` is the `htseq` profile default | EXACT semantic | a missing `NH` tag is never treated as a confirmed unique alignment |
| paired-end fragments count once | paired libraries count fragments (`unit = fragment`), single-end counts reads | EXACT semantic | |
| five special counters `__no_feature`, `__ambiguous`, `__too_low_aQual`, `__not_aligned`, `__alignment_not_unique` | emitted in this fixed order after sorted feature rows | OUTPUT format | missing counters are printed as 0, as HTSeq does |
| `-o` to a file instead of stdout | supported | CLI | |
| `--min-overlap`-style overlap filtering | `--min-overlap` (bases) and fraction filters exist | PARTIAL | HTSeq's exact fractional-overlap semantics were not differentially checked |
| HTSeq "gap" handling via CIGAR `N` | `N`/`D` split aligned blocks | EXACT semantic | |
| HTSeq `--max-read-len`, `-Q` | UNSUPPORTED | | not in the mirrored 2.0.5 option set |
| HTSeq Python-ecosystem features (multiple feature types per pass, `--mode` fallbacks) | UNSUPPORTED | | single-pass multi-feature counting is deferred |

## featureCounts 2.1.1 (`kira-count featurecounts`)

The checked executable rejects a purely single-end file under `-p`. In a
mixed library it keeps unpaired reads even with `-s 1`. The `-B` option
counts them as singletons. The Kira extension `--exclude-unpaired` counts
them under Read_Type. In default fragment assignment, a feature supported by
both mates wins over one seen by only one mate. The `-O` and `--largestOverlap`
options use their own selection rules. Competing exclusions are tested
separately for alignment and fragment counting.

| featureCounts feature | kira-count | Category | Notes |
|---|---|---|---|
| `-t exon`, `-g gene_id` | same defaults | CLI | |
| `-s 0/1/2` → unstranded / forward / reverse | mapped; any other value is a configuration error | CLI | `-s 0` (unstranded) is the profile default — *different* from HTSeq's `-s yes`; this is the clearest example of similar option names NOT sharing semantics across profiles |
| `-p` / `--countReadPairs` | supported; fragments counted only when both are set with paired input | EXACT semantic | |
| `--primary` (exclude secondary alignments) | OFF by default; `--primary` sets `skip_secondary` | EXACT semantic | featureCounts 2.1.1 has NO primary filter on by default (observed: defaults keep secondary/supplementary records); `--primary` excludes ONLY 0x100 secondary alignments and keeps supplementary (0x800) records, reported in `Unassigned_Secondary` |
| `-B`, `-C`, `-Q`, `-P`, `-d`, `-D`, `--ignoreDup` | paired and quality filters | PARTIAL | select fragment mode for pair-specific flags |
| `-M`, `-O`, `--fraction` | independent locus and feature weights | CLI | combined denominator is NH times the number of selected genes |
| `--fracOverlapFeature` | per annotation interval before grouping | PARTIAL | native mode uses full merged feature length |
| count table: `# Program:` comment, `Geneid Chr Start End Strand Length <samples>` | written with 1-based inclusive back-converted spans and merged-exon `Length` | OUTPUT format | multi-value `Chr/Start/End/Strand` cells joined with `;`, per featureCounts convention |
| `.summary` file with `Status/<sample>` rows and `Assigned`/`Unassigned_*` labels | written next to the output table with MultiQC-friendly labels | OUTPUT format | all summary categories compared on shared fixtures |
| `-a` annotation, `-o` output, multiple input BAMs, one column each | supported | CLI | |
| multi-threading | `--threads` exists | PARTIAL | featureCounts' exact thread-ordering behavior is not reproduced, only identical-output determinism |
| `-F SAF/GTF/GFF/BED` annotation formats | GTF, GFF3, BED (3/6/12), SAF supported; format detected from file name | PARTIAL | featureCounts' full set of formats (e.g. `xt` tables) is not implemented |
| annotation caching | replaced by the KCI precompiled index (`kira-count index`) | PARTIAL | different file format, same purpose |
| `--extraAttributes` | UNSUPPORTED | | |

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
| per-barcode counting from alignments | UNSUPPORTED | | no UMI or barcode correction |
| 10x MEX directories | `write_mex_dir_multi` | OUTPUT format | one supplied integer counter per barcode. Tested via kira-scio in plain and gzip form |
| probabilistic transcript quantification | UNSUPPORTED | | not an equivalent of Salmon/kallisto/RSEM |
| UMI-tools `dedup`/`extract` | UNSUPPORTED | | |

## samtools / htslib

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| SAM text and BGZF BAM reading, including stdin (`-`) | supported; lazy BAM decoding of only the needed fields | EXACT semantic | SEQ/QUAL bytes are never materialized |
| raw uncompressed BAM (`BAM\1` without BGZF) | UNSUPPORTED | | explicit error: BGZF-compressed BAM required |
| gzip-compressed SAM alignment input | UNSUPPORTED | | any `0x1f 0x8b` alignment input is treated as BAM; a gzip of SAM text will fail as malformed BAM. Gzip is supported for *annotation* and alias tables only |
| BAI/CSI queries | native `--region` | PARTIAL | whole alignment units only |
| CRAM | named files with default `hts` feature | PARTIAL | reference FASTA via `--reference` |
| `samtools view`-style filtering flags | the same FLAG bits (0x100/0x200/0x400/0x800/0x2) are filterable in `count` | PARTIAL | different CLI surface |
| BGZF block structure | handled via noodles-bgzf 0.55.0 | EXACT semantic | parallel inflation available on regular BAM files |

## noodles (Rust crates)

| Feature | kira-count | Category | Notes |
|---|---|---|---|
| BAM record decoding | noodles-bam 0.101.0, pinned exact | EXACT semantic | |
| BGZF stream handling | noodles-bgzf 0.55.0, pinned exact | EXACT semantic | |
| SAM header/record model | noodles-sam 0.96.0, pinned exact | EXACT semantic | |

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

- Equality on the fixtures provides no guarantee for unseen input distributions.
- It does not mean the same option flag shares semantics across profiles:
  HTSeq's `-s yes` and featureCounts' `-s 1` are both "forward", but their
  *defaults differ* (`-s yes` vs `-s 0`) and the two profiles keep them
  separate by construction (`src/compatibility.rs` builds each
  `CountingConfig` explicitly).
- It does not cover formats or policies listed as UNSUPPORTED above; see
  `KNOWN_LIMITATIONS.md` for the complete deferred list.
