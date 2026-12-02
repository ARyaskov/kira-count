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

* **alignment** — every alignment record counts on its own; QNAME groups are split into
  single-record units before assignment.
* **read** — all records sharing a QNAME count as one unit (their covered blocks are
  unioned).
* **fragment** (default) — paired records count as one fragment; records grouped by QNAME
  are counted as one unit.

Grouping is by equal QNAME only; adjacency is never evidence of pairing. TLEN is never
substituted for mate alignment blocks — every record keeps its own CIGAR-derived blocks.
Orphans, cross-chromosome pairs and unmapped mates group by QNAME like any other records.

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
   contributes weight as if `nh == 1`.
5. **Pairing / fragment length** — `--require-proper-pair`, `--skip-unmapped-mate`,
   `--min-fragment-len`, `--max-fragment-len` (a TLEN of 0 always passes the length
   bounds). If all fail → counted in `stats.filtered` (no special counter).
6. **Strand eligibility** — features whose strand contradicts the protocol are removed from
   the candidate set (rules below; unstranded features always match).
7. **Overlap resolution** — the union of aligned blocks across all surviving records,
   merged, is queried against the feature index and `resolve_mode` computes the hit set
   under `union` / `intersection-strict` / `intersection-nonempty`. Overlap bases per
   feature are summed across chromosomes.
8. **Overlap thresholds** — `--min-overlap` (bases), `--frac-overlap` applied to both the
   read fraction (overlap / total query span incl. soft clips and insertions, with a 1e-9
   tolerance) and the feature fraction (overlap / feature length), `--largest-overlap`
   (keeps **all** candidates tied at the maximum overlap — ties are not broken further),
   `-O/--assign-all` (keep every overlapping feature). No survivor → `__no_feature`.
9. **Deduplication** — multiple intervals of the same meta-feature count once (feature ids
   are already deduplicated by the index).
10. **NonUnique / ambiguity policy** —
    * multimapping with `--nonunique none` → `__alignment_not_unique`;
    * more than one distinct feature without `-O` → `__ambiguous` (HTSeq semantics);
    * `--nonunique random` picks exactly one candidate deterministically
      (SplitMix64 seeded from `--seed` and the QNAME);
    * `--nonunique all` counts every hit at full weight;
    * `--nonunique fraction` or `--fraction` splits the weight fractionally (below).

Otherwise the unit is assigned with the computed weight(s) (`stats.assigned`).

## Secondary and supplementary alignments

There is no separate secondary-alignment mode: handling is governed **only** by
`Filters.skip_secondary` / `Filters.skip_supplementary` (and `primary_only`,
which drops both). With the default flags (`false`) those alignments are
**retained** and counted like any other record — this approximates HTSeq's
`score` behavior for secondary alignments and matches featureCounts 2.1.1,
which has NO primary filter on by default (observed). `kira-count
featurecounts --primary` excludes ONLY 0x100 secondary alignments (supplementary
0x800 records are kept) and reports them in `Unassigned_Secondary`.

## Ambiguity vs alignment multiplicity

Two independent notions, deliberately kept separate:

* **Feature ambiguity** — one unit overlaps several distinct meta-features. Default: the
  unit goes to `__ambiguous` and no feature gets it. `-O/--assign-all` (featureCounts
  semantics) assigns it to every overlapping feature.
* **Alignment multiplicity (NH)** — the aligner reports several alignments for one read.
  Policy via `--nonunique`: `none` (default, HTSeq), `all`, `fraction` (1/n per overlapping
  feature; the NH tag does not divide), `random` (one deterministic seeded pick).

**A missing `NH` tag is not "unique".** Records without `NH` are counted in
`stats.missing_nh` and their multiplicity is treated as 1 for weighting, but the fact is
recorded rather than silently equated with a confirmed unique alignment.

## Strandedness

`--stranded` sets the protocol; rules per record:

* **Unstranded** — every feature matches.
* **Forward** — a single-end record must share the feature strand; for pairs, read1 must
  share and read2 must oppose the feature strand.
* **Reverse** — the same with both expectations inverted.

Unstranded features (`.`, missing strand) always match any protocol. A feature with
conflicting strand records in the annotation degrades to unstranded.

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

Compatibility means mirroring the documented defaults of those versions; it does **not**
assert observed output equality (no differential comparison has been executed — see
README Status).

## Fractional and multiplicative weights

A unit assigned to `n` distinct features contributes a fixed-point weight per feature
(`SCALE = 1e9`, `i128` arithmetic; the division is exact unless the denominator does not
divide `SCALE`, in which case the remainder truncates — biasing downward by at most one
count unit). Under `--nonunique fraction` (HTSeq 2.0.5 semantics) the weight is `SCALE / n`
per overlapping feature: the alignment multiplicity `NH` never divides. Under
featureCounts-style `--fraction` splitting the weight is `SCALE / (n · nh)`, where `nh`
comes from the `NH` tag; missing `NH` acts as 1. Full-weight contributions
(`weight == SCALE`) bump the integer vector; everything else the exact fixed-point vector.

## Accounting invariants (and why sum(counts) ≠ assigned units)

* Every record is accounted: pairing reports records read vs placed, and a mismatch warns.
  Every unit ends in exactly one bucket: a feature contribution (integer or fractional
  vector) or one special counter (`__no_feature`, `__ambiguous`, `__too_low_aQual`,
  `__not_aligned`, `__alignment_not_unique`) or `stats.filtered`.
* **Nevertheless, the sum of per-feature counts does not equal the number of assigned
  units** when `-O` or fractional weighting is active, by design:
  * with `-O` one unit contributes to **several** features — feature-side counts exceed the
    number of units;
  * with `--nonunique fraction` one unit's total weight 1 is **split** across features
    (`SCALE / n` each); with featureCounts-style `--fraction` the weight is
    `SCALE / (n·nh)` each — feature-side counts sum to the unit count only in exact
    arithmetic, and truncation can shave up to one count unit overall;
  * with `--nonunique all` one unit contributes full weight to every alignment's hit.
  Conversely, units lost to `__ambiguous` / `__alignment_not_unique` reduce feature-side
  sums below the unit count even in plain `-O`-free runs.
* Fixed-point totals are exact for the weights actually granted; `fmt_fixed` renders them
  without floating point.

## Set operations run over annotated segments

All overlap arithmetic — elementary-interval breakpoints, index queries, overlap lengths —
operates on the **annotated segments** (merged exon blocks per meta-feature) and the read's
CIGAR-derived blocks. There is no per-base iteration over the genome or over reads; cost is
proportional to breakpoints, not to base counts. See `docs/ALGORITHMS.md` for the formal
definitions and complexity.
