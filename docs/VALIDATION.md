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

Validation on full-sized cohorts, broader library protocols, alternate architectures,
large-scale memory profiles and long-running fuzz campaigns remains open.
Local checks do not establish success of the hosted CI matrix.
