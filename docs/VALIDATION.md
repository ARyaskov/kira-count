# Validation

## Repeatable checks

Run from the repository root. Reference binaries and Python dependencies
are pinned in the differential CI job. Downstream tools are optional for
the core Rust tests.

```sh
cargo fmt --all -- --check
cargo clippy --locked --all-targets --all-features -- -D warnings
cargo test --locked --all-features
cargo test --locked --no-default-features
cargo build --locked --release
python3 -m unittest discover -s scripts/differential
python3 -m unittest discover -s scripts/smoke
python3 scripts/differential/reference_suite.py --kira-bin target/release/kira-count
```

## Complete alignment files

The weekly differential job downloads the seven files pinned by SHA-256 in
[full_panel.tsv](../scripts/differential/full_panel.tsv). To repeat the check,
run the following command after building the release binary. Omit `--fetch`
for offline use. Select a single file with `--sample ENCFF966BDE.bam`.

```sh
python3 scripts/differential/full_panel.py --fetch --data /path/to/encode \
  --kira-bin target/release/kira-count
```

These are complete public ENCODE BAM files, including every record in the
published file. They are not raw sequencing runs. GRCh38 uses GENCODE v29
primary assembly and mm10 uses UCSC ensGene. These are fixed comparison
annotations, independent of the aligner's original annotation. Both counters
receive the same GTF and BAM. The check uses featureCounts 2.1.1 with exon
grouping by gene_id, unstranded, three threads and paired mode for paired
inputs. A second paired run adds `--countReadPairs`.

| BAM accession | Assembly | Records | Assigned alignments | Assigned fragments |
| --- | --- | ---: | ---: | ---: |
| ENCFF697RJZ | GRCh38 | 213690 | 28199 | 14699 |
| ENCFF801OZA | GRCh38 | 2949374 | 1731480 | 901381 |
| ENCFF265FZX | GRCh38 | 20415737 | 1621389 | single-end |
| ENCFF966BDE | mm10 | 1697637 | 1521913 | 768958 |
| ENCFF695MGR | mm10 | 8188024 | 7173700 | 3623861 |

The local run matched the reference on all 467628 gene counts and 126
summary entries. The comparison checks sample and gene identities, merged
lengths and SHA-256 digests of sorted, linked exon tuples with duplicates.
For ENCFF966BDE, unstranded position-order HTSeq 2.0.5 also matched byte
for byte across 43432 genes and five status rows. Tool agreement under these
profiles is evidence of interoperability. It does not establish the true
biological origin of a read or coverage of other library preparations.

In an artificial stress case with 4096 repeated orphan alignments at one
position and NH=2, the featureCounts fractional profile retains the original
kira-count result of 0.5. Subread 2.1.1 returned 1024. This input reports
more copies than its declared multiplicity. The optimization for duplicate
orphan lookups preserves the prior grouping rule.

## Real paired RNA-seq validation

Use the eight `SRR*_subset.bam` files and `Homo_sapiens.GRCh37.75_subset.gtf`
from [Bioconductor airway](https://bioconductor.org/packages/release/data/experiment/html/airway.html)
in [inst/extdata](https://github.com/bioc/airway/tree/devel/inst/extdata).
The [manifest](../scripts/differential/airway.sha256) pins all nine inputs.
The script rejects missing or altered files before invoking the counters.

```sh
python3 scripts/differential/real_airway.py --data /path/to/extdata --kira-bin target/release/kira-count
```

The release build with all features on macOS ARM64 processed 134,327 alignment
records from eight samples. The subset has 20 gene IDs. Counts matched exactly
in every gene-by-sample cell for each of the following comparisons.

| Reference | Configuration | Assigned total | Additional checks |
| --- | --- | ---: | --- |
| featureCounts 2.1.1 | `-T 1 -p --countReadPairs` | 62,677 | All 14 summary categories per sample, linked exon tuples and merged lengths |
| HTSeq 2.0.5 | `-r pos -s no` | 60,160 | All five special counters per sample |
| pysam 0.24.1 | Native alignment mode, unique gene with exonic overlap | 122,427 | Independent CIGAR block and gene-set calculation |

The old featureCounts profile at `2ea021c` assigned 60,160 fragments.
Seven gene rows differed. The additional 2,517 assignments follow the
reference rule for genes supported by both ends. HTSeq still uses the union
of eligible genes. The alignment total counts individual records. These
three totals have different definitions. This is an agreement test on a
selected region, without biological ground truth or full-library scaling data.

The extended synthetic suite passed 132 comparisons, including mixed
libraries, competing rejections and discordant strand assignments. A separate
integration test used kira-ls-aligner 0.10.3 at `d0d90f7`, the [adapter](ALIGNER_PROFILE.md)
and a generated reference. SAM, BAM and CRAM agreed. The local kira-matrix
reader at `602b271` read six bulk exports from the airway inputs. All eight
column sums matched independently summed coordinates within 1e-7 for read,
fragment and alignment units, both integer and weighted.

## Stranded counts, format changes and a second organism

The extended run used 514,028 alignment records in ten original BAM files.
Re-encoded files and repeated parameter combinations are excluded from that
total. The airway inputs are listed above. For the second panel, place
`untreated1_chr4.bam`, `untreated3_chr4.bam` and `dm3_chr4.fa` from
[pasillaBamSubset](https://github.com/bioc/pasillaBamSubset/tree/devel/inst/extdata)
and [UCSC dm3 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/database/refGene.txt.gz)
in one directory. The pasilla script checks all four SHA-256 digests and
converts chr4 exon starts to one-based GTF coordinates. It groups exons
by gene symbol, yielding 106 rows. An updated UCSC dump may differ from the
pinned file.

```sh
python3 scripts/differential/expanded.py --data /path/to/airway --kira-bin target/release/kira-count
python3 scripts/differential/real_pasilla.py --data /path/to/pasilla --kira-bin target/release/kira-count
python3 scripts/differential/check_matrix_roundtrip.py --matrix-bin /path/to/kira-matrix --source /path/to/bundle
```

The release build agreed exactly with each reference on the following panels.
Each row gives the sum across all genes and samples after cell-wise comparison.

| Input and reference | Unstranded | Forward | Reverse |
| --- | ---: | ---: | ---: |
| airway, featureCounts 2.1.1 paired fragments | 62,677 | 34,100 | 34,282 |
| airway, HTSeq 2.0.5 paired, position order | 60,160 | 34,089 | 34,279 |
| pasilla untreated1, featureCounts 2.1.1 single reads | 144,038 | 74,911 | 74,120 |
| pasilla untreated3, featureCounts 2.1.1 paired fragments | 61,212 | 32,179 | 30,924 |

For featureCounts we checked exon metadata, merged lengths and all 14
summary rows. Only four summary rows had nonzero values in the stranded
airway runs. HTSeq comparisons include the five special counters in sample
argument order. The pasilla paired input exposed an initial forward-strand
deficit of 20 assignments across 14 genes. Checking the strand of each mate
before voting restored agreement. The two assignment paths now have a
regression case with both ends on the same strand.

The independent pysam 0.24.1 block calculation agreed with native alignment
counts for all three panels, including 144,038 and 114,486 assignments on
the two pasilla inputs. Reference-backed CRAM reproduced both pasilla BAM
tables after verifying that every alignment and mapped mate was on chr4.
On airway, native alignment and fragment tables survived sample reversal,
one versus four workers, name-sorted BAM and SAM, and reference-free CRAM.

The local kira-matrix build at `ab10ef5` read integer airway bundles for
fragments, reads and alignments. Each pseudobulk run used eight single-sample
groups in reverse order. The comparison checked every value of the 20 by 8
matrix, row and sample identity, and metadata. A one-cell mutation failed
the comparison. A separate generated-reference test used kira-ls-aligner
at `d891e3b` with SAM, BAM and CRAM and rejected a mismatched reference.
The synthetic reference suite passed 132 comparisons again.

These subsets test agreement under the stated settings. They cannot
establish biological ground truth or predict full-library resource usage.

## Earlier local validation

The local host was macOS on ARM64. Both default-enabled and disabled HTS
paths were exercised. A disabled build rejects unsupported CRAM references
explicitly. The suite includes indexed BAM via BAI and CSI, long CIGARs,
corrupt inputs, recursive collation, multiple workers, feature geometry,
separate weighting policies, gzip matrix export and output publication.
The independent per-base oracle includes two-reference cases and fixed-point
weights. The kira-scio test verifies the full CSC matrix and both sets of
labels, including per-axis marginals.

The original 45 [differential checks](COMPATIBILITY.md) passed with the local debug
and release binaries. An initial discrepancy in the featureCounts feature
fraction led to a regression test using two 200-base exons. A contiguous
ten-base hit reaches four percent on one exon, whereas five bases on each
exon do not. The native whole-feature definition remains separate.

The [workflow examples](COUNT_WORKFLOW_EXAMPLES.md) ran on two distinguishable
samples under Nextflow and Snakemake. Both were repeated to check cache
behavior. DESeq2 and edgeR preserved integer counts and sample identities.
Seurat read plain and compressed exported MEX data.

A synthetic timing check used four threads, 60,000 single-end 90M SAM records,
8,000 nonoverlapping 200-base genes and two runs per version. Compared with
the build after dependency and headerless-SAM changes, the release binary
used 0.121–0.133 s versus 0.498–0.592 s for `--frac-overlap 0.2`.
All output hashes matched. The default-mode ranges overlapped. These figures
describe a small local workload under concurrent machine activity. They
cannot establish a general speedup or a peak memory bound.

The two standalone libFuzzer targets each completed a 1,000-run stable
smoke test with seed 542. The Rust compiler did not instrument these runs
for sanitizer coverage. See [parser harnesses](../fuzz/README.md).

## Evidence still needed

Validation on larger cohorts, broader library protocols, alternate architectures,
large-scale memory profiles and long-running fuzz campaigns remains open.
Local checks do not establish success of the hosted CI matrix.
