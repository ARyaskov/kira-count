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

## Paired airway comparison after collation and output changes

Both builds used the locked release profile with all features on macOS ARM64.
The baseline was `f7f3991`. The candidate includes the paired union and
cohort output changes. Each invocation used the eight BAM files and GTF
from [validation](VALIDATION.md) with `featurecounts -p --countReadPairs`.
The count tables and summaries matched byte for byte after removing comment
lines and normalizing line endings. The values below are medians of three
processes per configuration. The middle trial reversed the execution order.
Wall time includes process startup. CPU is user plus system time. Peak RSS
comes from the child process resource usage returned by wait4.

| Threads | Wall s before | Wall s after | CPU s before | CPU s after | Peak MiB before | Peak MiB after |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.545 | 0.338 | 0.448 | 0.364 | 28.86 | 30.92 |
| 4 | 0.342 | 0.314 | 0.514 | 0.376 | 29.81 | 30.80 |
| 8 | 0.300 | 0.308 | 0.521 | 0.371 | 36.58 | 37.83 |

The host had concurrent activity. The one-thread baseline wall time ranged
from 0.314 to 0.791 seconds. Median CPU time declined at all three settings.
Median peak RSS rose slightly, and wall time at eight threads rose slightly.
This 20-row panel cannot demonstrate the memory effect of staging large
cohorts. Temporary disk usage was not measured in these runs.
