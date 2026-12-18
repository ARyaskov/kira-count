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

## Scope of the local validation

The local host was macOS on ARM64. Both default-enabled and disabled HTS
paths were exercised. A disabled build rejects unsupported CRAM references
explicitly. The suite includes indexed BAM via BAI and CSI, long CIGARs,
corrupt inputs, recursive collation, multiple workers, feature geometry,
separate weighting policies, gzip matrix export and output publication.
The independent per-base oracle includes two-reference cases and fixed-point
weights. The kira-scio test verifies the full CSC matrix and both sets of
labels, including per-axis marginals.

All 45 [differential checks](COMPATIBILITY.md) passed with the local debug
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

Validation on real cohorts, broader library protocols, alternate architectures,
large-scale memory profiles and long-running fuzz campaigns remains open.
Local checks do not establish success of the hosted CI matrix.
