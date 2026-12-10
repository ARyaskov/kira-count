# Audit reproduction: alias/BED, pair counting under order, KCI group-by

Audited revision: `c4477ce` (main, clean tree). The before results below
are from that revision. The current checks use the corrected fixtures
and the repository's integration tests. Reference tools
whose documented defaults this tool mirrors: **HTSeq-count 2.0.5**
(<https://htseq.readthedocs.io/en/latest/htseqcount.html>; `-r` default
`name` verified against the primary source
<https://github.com/htseq/htseq/blob/master/HTSeq/scripts/count.py>,
`default="name"`) and **Subread / featureCounts 2.1.1**
(<https://sourceforge.net/projects/subread/>, Users Guide).

## Reference comparison scope

**No direct differential comparison was executed against the reference
tools for this audit.** The `htseq-count`, `featureCounts` and `samtools`
binaries were unavailable in the original probe environment. The
`scripts/differential/*.py` harnesses were outside this verification.
Expected results below come from the contracts named
per defect: HTSeq-count 2.0.5 documented pairing semantics (one fragment
counts once; `-r pos` pairs via the mate buffer), the featureCounts 2.0.5
/ 2.1.1 `--countReadPairs` fragment contract, README.md alias coverage of
the whole annotation input, and KCI_FORMAT.md build-parameter
authoritativeness. Counts were cross-checked across this tool's own
independent routes (native `count`, `htseq`, `featurecounts`, KCI) as an
internal consistency oracle only.

## Fixtures (exact bytes)

All fixtures are LF-terminated ASCII text. In the code blocks, `\t` marks
a tab and `\n` marks a newline. Line breaks between displayed records
are for readability.

`alias.tsv` (7 bytes):

```
1\tchr1\n
```

`ann.bed` (17 bytes) — BED6 on the aliased chromosome `1`:

```
1\t100\t200\tG1\t0\t+\n
```

`ann_direct.bed` (20 bytes) — BED6 with the already-resolved name:

```
chr1\t100\t200\tG1\t0\t+\n
```

`ann.gtf` (39 bytes), `ann.gff3` (42 bytes), `ann.saf` (43 bytes,
canonical header row) — same feature on `1`:

```
1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id "G1";\n
1\tsrc\texon\t101\t200\t.\t+\t.\tID=e1;gene_id=G1\n
GeneID\tChr\tStart\tEnd\tStrand\nG1\t1\t101\t200\t+\n
```

`reads.sam` (101 bytes) — one single-end read at chr1:101, 10M.
The historical probe specified 50M with ten sequence bases. The current
reproduction uses a CIGAR that agrees with SEQ and QUAL.

```
@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n
r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n
```

Pair fixtures — two proper pairs (10M, MAPQ 30, NH:i:1) inside the exon
`chr1 100 300` of `g.gtf` (`chr1\tsrc\texon\t100\t300\t.\t+\t.\tgene_id "G1";\n`):

`pos.sam` (301 bytes) — coordinate-sorted, QNAMEs interleaved:

```
@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n
pairA\t99\tchr1\t110\t30\t10M\t=\t150\t51\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n
pairB\t99\tchr1\t120\t30\t10M\t=\t160\t51\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n
pairA\t147\tchr1\t150\t30\t10M\t=\t110\t-51\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n
pairB\t147\tchr1\t160\t30\t10M\t=\t120\t-51\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n
```

`name.sam` — same records reordered as pairA first mate, pairA second
mate, pairB first mate, pairB second mate.

`y.gtf` (group-by probe) — one gene `G1` and two transcript exons.
Use the alignment from `reads.sam` as `y.sam`.

```
chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n
chr1\tt\texon\t301\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T2";\n
```

## Defects, commands and results

### D1 — alias-map ignored for BED

Root cause: `src/annotation.rs` `parse_bed` did not receive or apply the
alias table (`chr: fields[0]` raw), unlike the GTF/GFF3/SAF parsers.
Fix: alias threaded through `parse` into `parse_bed` (BED3/6/12).

Before (probe run on c4477ce, exit 0, no warning):

| Command | Expected | Actual |
|---|---|---|
| `count --bam reads.sam --annotation ann.gtf --alias-map alias.tsv` | `G1 1` | `G1 1` |
| `count --bam reads.sam --annotation ann_direct.bed --format bed` | `G1 1` | `G1 1` |
| `count --bam reads.sam --annotation ann.bed --format bed --alias-map alias.tsv` | `G1 1` | **`G1 0`** |
| `count --bam reads.sam --index x.kci --alias-map alias.tsv` (KCI built from `ann.bed`) | alias already meaningless at count time | `G1 0` (silent) |
| `index --annotation ann.bed --format bed --alias-map alias.tsv --output x.kci` | accepted | **exit 2, "unexpected argument '--alias-map'"** |

After: BED3/BED6/BED12 with `--alias-map` → `G1 1`; GTF/GFF3/SAF and
BED-without-alias unchanged (`G1 1`); `index --annotation ann.bed
--format bed --alias-map alias.tsv --output x.kci` exits 0 and
`count --bam reads.sam --index x.kci`
returns `G1 1` (plain, unaliased index still returns `G1 0`, proving the
alias is baked, not ignored); `count --index --alias-map` exits nonzero
with an explicit conflict error. Verified by the integration tests
`bed_alias_map_applies_to_all_bed_layouts` and
`index_alias_map_bakes_into_kci_and_conflicting_flags_rejected`
(RED first: literal failures `left: "G1\t0\n"`, and
`error: unexpected argument '--alias-map' found`, exit 2).

### D2 — one fragment counted twice under `-r name` on coordinate-sorted input

Root cause: `src/pairing.rs` name-order streaming assumed all records of
a QNAME are consecutive; a reappearing QNAME became a second fragment.
Current behavior: the name-order strategy checks for repeated QNAME groups
within its memory budget. A repeat or an exhausted validation budget triggers
a recount with external grouping for file inputs. Native `count` defaults
to external grouping for unknown order. The HTSeq-compatible command
retains `-r name` as its default.

Before (probe run on c4477ce, exit 0, no warning):

| Command | Expected | Actual |
|---|---|---|
| `htseq -f sam -s no name.sam g.gtf` | 2 | `G1 2` |
| `htseq -f sam -s no pos.sam g.gtf` (default `-r name`) | 2 | **`G1 4`** |
| `htseq -f sam -s no -r pos pos.sam g.gtf` | 2 | `G1 2` |
| `featurecounts -T 1 -p --countReadPairs -a g.gtf -o p7.tsv pos.sam` | 2 | table `G1 … 2`, summary `Assigned 2` |

Native `count --order name` (also default `name`) on `pos.sam` before
the fix: `G1 4`; `--order pos`: `G1 2` (executed manually on the HEAD
binary).

After: default `htseq` on `pos.sam` → `G1 2` with a stderr note that the
input was recounted with complete external QNAME grouping; explicit
`-r name` on `pos.sam` → `G1 2` as well (no silent 4); `-r pos` and the
name-sorted control stay `G1 2`; native `count` default on `pos.sam` →
`G1 2`; single-end counting unchanged (`G1 1` under default and
`--order pos`). Verified by `htseq_default_counts_coordinate_sorted_pairs_once`
(RED first: `left: Some("G1\t4")` / `right: Some("G1\t2")`).

The current name-order regression `count_groups_repeated_qnames_without_declared_mates`
also covers repeated single-end QNAMEs. A non-replayable stream that requires
external grouping must select it before reading begins.

### D3 — `count --index` silently ignored `--group-by`

Root cause: the stored KCI build parameters were never cross-checked
against the CLI flag. Fix: `load_features` compares `--group-by` with
the `group_by` stored in the `feature_meta` section and rejects a
conflict with an explicit configuration error.

Before (probe on c4477ce): `index --annotation y.gtf --group-by
gene_id --output y3.kci`, then `count --bam y.sam --index y3.kci
--group-by transcript_id` → exit 0, `G1 1`, no diagnostic (control:
`count --bam y.sam --annotation y.gtf --group-by transcript_id` → `T1 1 / T2 0`).

After: conflicting `--group-by` exits nonzero with
`--group-by transcript_id conflicts with the KCI index built with
--group-by gene_id …`; matching and default `--group-by` work; a KCI
built with `--group-by transcript_id` round-trips to `T1 1 / T2 0`,
byte-identical to `count --annotation --group-by transcript_id`.
Verified by `count_index_rejects_conflicting_group_by` (RED first:
`left: 0, right: 0` on the "must fail" assertion).

## Test evidence

Current Windows suite: `cargo test --offline --locked --all-features`
passed 169 library tests and 37 CLI integration tests. Formatting and
Clippy with warnings treated as errors also passed.

Relevant regressions in `tests/cli_integration.rs`:

- `bed_alias_map_applies_to_all_bed_layouts`
- `index_alias_map_bakes_into_kci_and_conflicting_flags_rejected`
- `count_index_rejects_conflicting_group_by`
- `count_index_without_flags_uses_baked_in_group_by`
- `count_index_rejects_conflicting_feature_type_and_format`
- `htseq_default_counts_coordinate_sorted_pairs_once`
- `count_groups_repeated_qnames_without_declared_mates`

## Remaining coverage

- No differential run against live HTSeq-count 2.0.5, featureCounts 2.1.1
  or samtools (binaries absent); all reference expectations are derived
  from the documented contracts listed above.
- The alias fix covers annotation parsing and index building; `validate
  --annotation` still parses without an alias table (it validates the raw
  file, unchanged behavior).
