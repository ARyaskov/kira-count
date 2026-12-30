# Counting performance

## Airway subset

See [validation](VALIDATION.md) for data provenance, exact input hashes and
checks against external counters. The two native counting units use the same
eight BAMs in lexicographic order. The following command represents one run.
Pass each input with its own `--bam` option.

```sh
cargo build --locked --release --all-features
kira-count count --threads 4 --unit fragment --annotation Homo_sapiens.GRCh37.75_subset.gtf --bam SRR1039508_subset.bam --bam SRR1039509_subset.bam --bam SRR1039512_subset.bam --bam SRR1039513_subset.bam --bam SRR1039516_subset.bam --bam SRR1039517_subset.bam --bam SRR1039520_subset.bam --bam SRR1039521_subset.bam
```

Local development measurements on macOS ARM64 compared `2ea021c` and the
audit implementation before the final eligibility check for optional native
pair filters. Those filters were disabled. Output tables were byte-identical
within each counting unit. Wall times use a monotonic clock and include
process startup and file output. Peak RSS uses the child process value from
`wait4` in MiB. Each row shows both observations in execution order.

| Unit | Build | Wall seconds | Peak RSS, MiB |
| --- | --- | --- | --- |
| Alignment | Baseline | 3.1674, 0.0872 | 9.14, 9.45 |
| Alignment | Audit | 0.3892, 0.1051 | 9.28, 9.36 |
| Fragment | Baseline | 0.2072, 0.2746 | 31.69, 33.41 |
| Fragment | Audit | 0.2339, 0.2102 | 28.28, 27.64 |

The order per unit was baseline, audit, audit, baseline. Other compilation
jobs were active and the filesystem cache was uncontrolled. The alignment
times in particular varied widely. These observations cannot establish a
speedup. The fragment RSS decrease needs confirmation on larger datasets.
Neither the tree pruning nor the cohort export has been profiled in isolation.

## Synthetic smoke check

`kira-count benchmark --records 2000` exercises an in-memory synthetic
workload. Its reported rate excludes real input decoding and is unsuitable
for estimating end-to-end RNA-seq throughput. Compare complete pipelines on
identical inputs and include wall time, CPU time, peak memory, temporary
storage, thread count and output equivalence.
