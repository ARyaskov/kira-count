# Counting semantics

The counting rules as actually implemented in `counting::assign` and the compatibility
profiles. Coordinate conventions first, then units, grouping, the explicit filter order,
ambiguity vs multiplicity, strandedness, profile differences, weighting and the accounting
invariants.

## Coordinate conventions

All intervals are **0-based half-open** internally: `[start, end)`, `start < end`, never
empty. Conversion happens at parse time:

| Source | Native convention | Conversion |
|---|---|---|
| GTF / GFF2.5 | 1-based inclusive | `start - 1` |
| GFF3 | 1-based inclusive | `start - 1` |
| SAF (Subread) | 1-based inclusive | `start - 1` |
| BED (3/6/12) | 0-based half-open | none (pass-through) |
| SAM/BAM `POS` | 1-based inclusive | `pos - 1` (0-based start; `None` when unmapped) |

Consequences: a GTF feature `100 200` covers bases 100–200 (1-based), stored as
`[99, 200)`; a BED feature `100 200` covers bases 101–200 (1-based), stored as
`[100, 200)` — one base less. Group identifiers are preserved exactly as written in the
source. Overlaps between a read and a feature are computed on these normalized intervals;
only `M`, `=` and `X` CIGAR operations cover reference bases, so `D` and `N` split a read's
aligned blocks and `N` additionally marks a splice junction. Deletions and introns are
**not** covered reference bases for counting.

## Counting units

`--unit` decides which records form one counting unit:

* **alignment** streams one record at a time.
* **read** separates first and second ends within each QNAME and read group.
* **fragment** combines mates within the same template and alignment locus.
  Mate blocks come from CIGAR operations. TLEN is used only for length filters.

Read groups separate otherwise identical names. HI identifies alternative
loci when available. A missing mate HI can be recovered from unique
reciprocal coordinates. For paired alternatives with NH but no HI, the
non-strict profiles can use oriented positions of both ends. Strict locus
mode requires HI for multiple hits. Anonymous unpaired records remain separate. Anonymous
paired records cannot be grouped reliably and cause an error.
`--discordant` controls pairs on different references. Split units use RNEXT.
If the mate reference is unresolved and both mapped ends are unavailable,
`exclude` filters the record and `error` stops with a diagnostic.
Strict intersection
requires coverage on every chromosome, whereas nonempty intersection ignores
unannotated positions. The HTSeq profile scores single-end records independently.

## Feature grouping

Annotation records are grouped into meta-features by one attribute (`--group-by`, default
`gene_id`) after a feature-type filter (`--feature`, default `exon` for GTF/GFF3; BED gets a
supplied type; SAF has no type filter). Feature identifiers are interned deterministically
(sorted); isoforms sharing a group id coalesce into one merged, non-overlapping segment
list, so a read touching two exons of the same gene counts that gene **once**.

## The explicit 10-step filter order

`assign` applies these steps in order for each unit; the first failing step determines the
special counter (HTSeq names):

1. **Unmapped** → `__not_aligned` (unit dropped).
2. **Flag filters** — `--primary-only` (drops secondary *and* supplementary),
   `--skip-secondary`, `--skip-supplementary`, `--skip-duplicate`, `--skip-qc-fail`. If all
   records of the unit are filtered, the unit is counted in `stats.filtered` and no special
   counter is bumped.
3. **MAPQ** — records with `MAPQ < --min-mapq` are dropped; **unavailable MAPQ (255) passes
   the filter**, as in HTSeq 2.0.5 (see docs/COMPATIBILITY.md). If all fail →
   `__too_low_aQual`.
4. **Alignment multiplicity (NH)** — `NH > 1` marks the unit multimapping; the policy is
   applied later, at step 10 — except in non-HTSeq profiles with the default `--nonunique
   none`, where the unit is classified `__alignment_not_unique` immediately (real
   featureCounts detects NH>1 reads before feature assignment). A **missing** `NH` tag is
   *not* treated as confirmed unique: it is tracked separately in `stats.missing_nh` and
   uses the missing-NH policy described below.
5. **Pairing / fragment length** — `--require-proper-pair`, `--skip-unmapped-mate`,
   `--min-fragment-len`, `--max-fragment-len` (a TLEN of 0 always passes the length
   bounds). If all fail → counted in `stats.filtered` (no special counter).
6. **Strand eligibility** — features whose strand contradicts the protocol are removed from
   the candidate set (rules below; unstranded features always match).
7. **Overlap resolution** — the union of aligned blocks across all surviving records,
   merged, is queried against the feature index and `resolve_mode` computes the hit set
   under `union` / `intersection-strict` / `intersection-nonempty`. Overlap bases per
   feature are summed across chromosomes.
8. **Overlap thresholds** use independent read and feature fractions.
   `--frac-overlap` counts overlapping query bases per mate and divides by the
   total query length including insertions and soft clips. The native
   `--frac-overlap-feature` compares distinct covered positions with the merged
   feature length across chromosomes. The featureCounts profile applies
   `--fracOverlapFeature` to individual annotation intervals before grouping.
   `--largest-overlap` preserves ties.
9. **Deduplication** — multiple intervals of the same meta-feature count once (feature ids
   are already deduplicated by the index).
10. **NonUnique / ambiguity policy** —
    * multimapping with `--nonunique none` → `__alignment_not_unique`;
    * more than one distinct feature without `-O` → `__ambiguous` (HTSeq semantics);
    * `--nonunique random` picks exactly one candidate deterministically
      (SplitMix64 with the seed, QNAME, read group, end and locus geometry).
      Anonymous reads use occurrence numbers assigned before grouping,
      so a fixed input is reproducible across thread counts.
    * `--nonunique all` counts every hit at full weight;
    * `--nonunique fraction` or `--fraction` splits the weight fractionally (below).

Otherwise the unit is assigned with the computed weight(s) (`stats.assigned`).

## Secondary and supplementary alignments

Native `--secondary` and `--supplementary` accept `ignore` and `score`.
The HTSeq profile ignores both classes by default. The corresponding
controls are `--secondary-alignments` and `--supplementary-alignments`.
The featureCounts profile keeps both classes by default. Its `--primary`
excludes 0x100 secondary alignments and retains 0x800 supplementary records.

## Ambiguity vs alignment multiplicity

Native `--multimapping` resolves loci and `--assignment` resolves features
within a locus. `--multimapping loci` requires a positive NH and, when NH
exceeds one, a positive HI. Strict evidence checks apply after record
eligibility. Scoring supplementary segments as independent loci is rejected.
Native CLI `--missing-nh detect` rejects observed secondary mappings with
incomplete NH under unique-only counting. In alignment mode a primary cannot
see other records. The library default and `include` assume multiplicity one
when no NH exists. Use `exclude` to drop missing evidence or `error` to fail.

For unpaired reads without NH or HI, native `--multimapping all` and
`--nonunique all` count each eligible secondary hit independently in read
and fragment modes. Two hits on the same gene can contribute two counts.
Supplementary segments do not create extra loci in this fallback. If a
scored secondary supplementary segment (0x900) cannot be linked to one
of several secondary hits without HI, counting fails. Use
`--skip-supplementary` to exclude these segments explicitly. Paired
reads still require enough evidence to associate the ends.

The following legacy options are also supported.

* **Feature ambiguity** — one unit overlaps several distinct meta-features. Default: the
  unit goes to `__ambiguous` and no feature gets it. `-O/--assign-all` (featureCounts
  semantics) assigns it to every overlapping feature.
* **Alignment multiplicity (NH)** — the aligner reports several alignments for one read.
  Policy via `--nonunique`: `none` (default, HTSeq), `all`, `fraction` (1/n per overlapping
  feature; the NH tag does not divide), `random` (one deterministic seeded pick).

Native `--multimapping fractional` with the default CLI policy requires
positive NH on eligible records. It skips supplementary segments and checks
for repeated HI, inconsistent NH and excess weights in grouped units.
The explicit `--missing-nh include` fallback treats missing NH as one.
Record-wise alignment mode can reject an individual secondary record with
NH=1, but relies on producer multiplicity across independent records.
Use grouped mode to check the number of reported loci per named template.

## Strandedness

`--stranded` sets the protocol; rules per record:

* **Unstranded** — every feature matches.
* **Forward** — a single-end record must share the feature strand; for pairs, read1 must
  share and read2 must oppose the feature strand.
* **Reverse** — the same with both expectations inverted.

Unstranded features (`.`, missing strand) always match any protocol. Conflicting
known strands within a feature cause an index construction error. HTSeq
stranded counting tests the blocks of each end independently.

## HTSeq vs featureCounts defaults are different

The two compatibility profiles are built independently (`compatibility.rs`) precisely
because similar option names do not share semantics:

| Setting | `htseq` profile (HTSeq-count 2.0.5 defaults) | `featurecounts` profile (featureCounts 2.1.1 defaults) |
|---|---|---|
| Strandedness | **forward** (`-s yes`) | **unstranded** (`-s 0`) |
| Unit | fragment for paired data, read for single-end | read, unless `--countReadPairs` with `-p` (then fragment) |
| Mode | union | union |
| MAPQ | min 10 (`-a 10`) | none |
| Multimappers | `--nonunique none` | `--nonunique none`: NH>1 units are classified `Unassigned_MultiMapping` before feature assignment (observed featureCounts 2.1.1 behavior); secondary/supplementary records are kept unless `--primary` excludes 0x100 secondaries |
| Multi-feature | `__ambiguous` | `-O` assigns to all; `--fraction` splits |

The [comparison matrix](COMPATIBILITY.md) documents the specific shared
fixtures and numerical tolerances.

## Fractional and multiplicative weights

A full assignment contributes `SCALE = 1_000_000_000` fixed-point units.
HTSeq fraction mode divides by the number of overlapping genes. In the
featureCounts profile, `--fraction` uses NH with `-M`, the number of selected
genes with `-O`, and their product when both flags are enabled. Missing NH
is tracked separately and acts as one for this profile. Division truncates
towards zero, losing less than 1e-9 count per inexact contribution.

## Accounting invariants

- In a run summary, `assigned + unassigned == total_units`. A positive
  contribution qualifies as assigned. Filtered units are tracked separately.
- Ambiguity and multiplicity describe the input or hit set. A unit can
  contribute to several genes and still increment an ambiguity or HTSeq
  special counter. These counters must not be added to assigned units as
  if they were mutually exclusive categories.
- `assigned_weight` is the sum of the fixed-point feature columns.
  `rounding_loss_upper_bound` bounds the accumulated truncation error.
  Multiple full assignments can increase the weight above the unit count.
- The featureCounts summary has its own exclusive reason codes. There are
  regression cases for duplicate, fragment length and secondary alignments.

## Set operations run over annotated segments

All overlap arithmetic — elementary-interval breakpoints, index queries, overlap lengths —
operates on the **annotated segments** (merged exon blocks per meta-feature) and the read's
CIGAR-derived blocks. There is no per-base iteration over the genome or over reads; cost is
proportional to breakpoints, not to base counts. See `docs/ALGORITHMS.md` for the formal
definitions and complexity.

## Sample diagnostics

The CLI reports templates and observed read ends per QNAME and RG in grouped
modes. Both fields are null in alignment mode. `total_units` counts processed
units including exclusions. `eligible_units` counts units that reached overlap
lookup. `feature_assignments` counts positive contributions and
`assigned_weight` sums their weights. These quantities may differ.
