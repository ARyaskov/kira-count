# kira-count

`kira-count` is a CLI and Rust library for gene-level RNA-seq quantification. It
assigns reads or paired fragments from SAM, BAM or CRAM alignments to features in
GTF, GFF3, BED or SAF annotations and produces count tables for downstream
expression analysis.

## Installation

Install from [crates.io](https://crates.io/crates/kira-count) with Rust 1.100.1 or newer.

```sh
cargo install kira-count --locked
kira-count --help
```

For the Rust library, add `kira-count` to your dependencies and import
`kira_count`. The `kira_count::pipeline::run_count` function accepts
`&CountParams` and returns counts in input order.

## Scope

The native interface counts unstranded fragments using the union overlap rule by default.

Use the resulting integer counts for gene-level analyses. Fractional and
multi-assignment modes change the meaning of each column total. The tool
does not estimate transcript abundances, call cells or deduplicate UMIs.

* Read SAM and BGZF-compressed BAM from files or stdin (`-`). For CRAM,
  use a named input file and the matching reference FASTA.
* Annotation input: GTF, GFF3, BED (3/6/12 columns), Subread SAF; gzip-decompressed
  transparently; chromosome-name alias tables apply to every annotation format, including
  BED, and to `index` (`--alias-map` is baked into the KCI).
* Counting units: alignment, read (template and mate end), or fragment (paired records;
  the default).
* Overlap resolution: `union`, `intersection-strict`, `intersection-nonempty` (HTSeq-count
  modes), computed with elementary-interval set arithmetic over annotated segments, not
  per-base iteration.
* Compatibility profiles: `htseq` mirrors HTSeq-count 2.0.5 command-line defaults; the
  `featurecounts` subcommand mirrors featureCounts 2.1.1 defaults. The two reference tools
  have **different** defaults (e.g. strandedness), and this crate keeps the profiles separate.
* Control alternative alignments with `--multimapping` and feature ambiguity
  with `--assignment`. The `--missing-nh` policy determines how to handle
  missing alignment multiplicity tags.
* Export a table, a featureCounts summary or a sparse Matrix Market
  matrix. Sample columns follow input order. The MEX library example
  uses precomputed counts per barcode.
* Counts use fixed-point weights with a resolution of 1e-9. Each inexact
  division truncates toward zero. The run summary reports the total assigned
  weight and an upper bound on rounding loss.

## Quickstart

When grouping GTF, GFF3 or KREF annotations, repeated copies of the same group
label are accepted. Distinct values for the selected attribute are rejected by
default. For a multivalued attribute such as `tag`, use
`--group-values first` to take the first source value or `--group-values all`
to group the feature under every distinct value. In GFF3, commas separate
values, while an escaped comma (`%2C`) stays inside one value. Biological
and structural identifiers always use strict resolution. Build a KCI with
the desired grouping policy when using precomputed annotations. Rebuild older
GFF3-derived indexes if they grouped by an attribute with multiple values.

### Build an optional annotation index

```sh
kira-count index --annotation genes.gtf --output genes.kci
kira-count inspect --index genes.kci
```

`index` filters by `--feature-type` (default `exon`) and groups by `--group-by`
(default `gene_id`). `--alias-map` resolves chromosome names at build time and stores
the resolved names in the index. Conflicting definitions and distinct source
chromosomes resolving to the same name within an annotation are rejected. Both library and CLI counting require aliases and
multivalued grouping policy to be configured when building the index. `count --index` checks any
explicit `--group-by`, `--feature-type` (alias for `--feature`) or `--format` against the
stored build parameters. The loader checks the file magic, version, CRC32 and
FNV-1a fingerprints before using the index. For counting with a KCI,
`--memory-limit` caps the estimated decoded table memory, including a
conservative bound for the feature unions. Raise the limit if the tables
exceed it. The estimate covers table payload, including map storage.
Allocator overhead and other process memory are separate. Use `--verbose`
to print the estimate.

With the KREF adapter enabled, indexes built from KREF store a verified
reference dictionary in KCI and can serve `count --strict-reference`.
KCI v3 records the grouping policy, aliases and source annotation fingerprint.
An explicit `--group-values` during KCI counting requires the stored policy
to match. Omit it to inherit the index policy.
KCI v4 also records the original FASTA order when all contigs in the KREF
dictionary have sequence identities.
Existing KCI v1 and v2 files remain readable.

### Count alignments

```sh
# Native interface: one counter per input, TSV to stdout
kira-count count --bam sample.bam --annotation genes.gtf --out-format tsv

# Multiple inputs, one output column each, MatrixMarket matrix to a file
kira-count count --bam a.bam --bam b.bam --annotation genes.gtf \
    --out-format mtx --output counts.mtx

# From stdin
samtools view -h sample.bam | kira-count count --bam - --annotation genes.gtf

# Or against a prebuilt index
kira-count count --bam sample.bam --index genes.kci
```

Key `count` options: `--unit alignment|read|fragment`, `--stranded unstranded|forward|reverse`,
`--mode union|intersection-strict|intersection-nonempty`, `--nonunique none|all|fraction|random`,
`--order name|pos|unsorted`, `--min-mapq`, `--min-overlap`, `--frac-overlap`, `--frac-overlap-feature`,
`--largest-overlap`, `-O/--assign-all`, `--fractional`, `--primary-only`, `--skip-secondary`,
`--skip-supplementary`, `--skip-duplicate`, `--skip-qc-fail`, `--require-proper-pair`,
`--skip-unmapped-mate`, `--min-fragment-len`, `--max-fragment-len`, `--threads`, `--seed`.

### Transcript-compatible gene counts

With single-end RNA alignments and an exon GTF containing `gene_id` and
`transcript_id`, use exact transcript geometry for gene assignment.

```sh
kira-count count --bam sample.bam --annotation genes.gtf --stranded forward \
    --unit read --annotation-policy transcript --resolve-gene-hits
```

Each reference-consuming CIGAR block must fit one exon of the same transcript.
Each splice junction must match two consecutive exon boundaries. A deletion
consumes reference within a block. Compatible transcripts can share a gene.
Multiple compatible genes make the read ambiguous. Overlap behavior remains
the default for native counting and the compatibility commands.

`--resolve-gene-hits` groups records by read name and read group and requires
one primary, positive NH, and unique HI values covering 1 through NH for
multiple loci. Missing, inconsistent, or partial sets fail the run. NH=1
records may omit HI. Supplementary segments are ignored. Missing gene evidence
at one locus does not veto a gene supported by another locus. The primary
controls MAPQ, duplicate and QC flag filters. Without this option, transcript
assignment uses individual primary records and excludes NH>1. Existing
collation limits apply to complete hit resolution, including for coordinate
sorted inputs and stdin. This policy counts reads with integer weights.
The result is independent of cellular barcodes and UMI deduplication.

Rust callers can use `transcript::TranscriptIndex::from_gtf`, `TranscriptScratch`
and `GeneHits`. Group records by read identity and enforce any molecular tag
requirements before submitting each record and its gene evidence to `GeneHits`.

### HTSeq-count-compatible interface

```sh
# Options mirror HTSeq-count 2.0.5: -s yes (forward), union mode, -a 10,
# -t exon, -i gene_id; alignment files first, annotation LAST
kira-count htseq -r pos -s yes -m union -a 10 -t exon -i gene_id \
    sample.bam genes.gtf
```

### featureCounts-compatible interface

```sh
# Unstranded paired-end data, counting one fragment per pair.
kira-count featurecounts -p -s 0 -t exon -g gene_id -a genes.gtf \
    -o counts.tsv --countReadPairs sample.bam other.bam
```

The summary is written to `counts.tsv.summary`. In this profile, `-p`
alone counts reads. Add `--countReadPairs` for fragments. Secondary
alignments are retained by default. The `--primary` flag excludes
secondary records (0x100) and retains supplementary records (0x800).

### Validate

```sh
kira-count validate --annotation genes.gtf --index genes.kci --bam sample.bam
```

Parses the annotation, verifies the KCI index (CRC and fingerprints) and reads the alignment
file through. These are independent format checks. Confirm the reference
assembly and annotation release separately.

### Benchmark

```sh
kira-count benchmark --records 1000000
```

This command reports throughput on synthetic data generated in memory.

## Formats

* **SAM** text and **BAM** (BGZF): grouping is independent of input order. The native
  default, `--order unsorted`, and `--order pos` buffer QNAME groups in memory and
  spill to disk when the grouping budget is exceeded. With `--order name`,
  contiguous groups stream. When the in-memory set fills, validation spills
  exact names to disk. A genuinely repeated group triggers a retry for a
  file. Use `--order unsorted` on stdin if groups may recur. Alignment-unit
  counting streams individual records without collating QNAMEs.
* **GTF/GFF3**: 9-column text, 1-based inclusive, attributes parsed as `key "value";` (GTF)
  or `key=value;` (GFF3). Malformed attribute text is an error, never silently dropped.
* **BED**: 3, 6 or 12 columns, already 0-based half-open. BED12 block structure becomes the
  feature's covered blocks. `.bed` files accept BED3 with generated coordinate identifiers.
* **SAF**: Subread SAF `GeneID Chr Start End Strand`, 1-based inclusive.
* **KCI**: versioned binary annotation index, little-endian with an endianness mark, section
  directory with per-section CRC32, content and parameter FNV-1a fingerprints, and a bin
  index (default bin size 16,384).
* **Output**: native TSV/CSV; HTSeq-style counts (with `__no_feature`, `__ambiguous`,
  `__too_low_aQual`, `__not_aligned`, `__alignment_not_unique` rows); featureCounts-style
  table plus `.summary`; MatrixMarket with a `.mtx.gz`/`tsv.gz` gzip option; `run` writes
  `counts.tsv`, `summary.json` and `pipeline_step.json` into `--out-dir`.

Coordinates are normalized to zero-based, half-open intervals internally.
See the [counting rules](https://github.com/ARyaskov/kira-count/blob/main/docs/COUNTING_SEMANTICS.md),
[architecture](https://github.com/ARyaskov/kira-count/blob/main/docs/ARCHITECTURE.md)
and [algorithms](https://github.com/ARyaskov/kira-count/blob/main/docs/ALGORITHMS.md).

## Building from a checkout

```sh
cargo build --release --locked
cargo test --locked --all-features
cargo fmt --check
cargo clippy --locked --all-targets --all-features -- -D warnings
```

The `hts` feature enables CRAM support by default. Build with
`--no-default-features` for SAM and BAM only. The optional `mmap` feature
allows memory-mapped KCI loading for files the OS can prove immutable.
Other files use buffered reads. The source repository includes the
integration tests, their fixtures and the differential comparison scripts.

## Input selection and interoperability

Native `count` and `run` accept named CRAM files via the default `hts` feature
and kira-bam. Provide the matching FASTA with `--reference`. A BAM query
requires its BAI or CSI index and alignment units. Records are selected by
overlap with the inclusive region and assigned using their complete CIGAR.

```sh
kira-count count --bam reads.cram --reference genome.fa --annotation genes.gtf
kira-count count --bam reads.bam --region chr1:100-200 --unit alignment --annotation genes.gtf
kira-count count --bam a.bam --bam b.bam --annotation genes.gtf --out-format mtx-bundle --output counts-dir
```

See [matrix export](https://github.com/ARyaskov/kira-count/blob/main/docs/MATRIX_EXPORT.md) for sample and barcode axes and
[workflow examples](https://github.com/ARyaskov/kira-count/blob/main/docs/COUNT_WORKFLOW_EXAMPLES.md) for validated sample identities.
Use `--multimapping` and `--assignment` to control the two sources of ambiguity
separately. The native CLI defaults to `--missing-nh detect`. An eligible
secondary hit with incomplete NH evidence rejects the grouped template under
unique-only counting. Alignment mode sees one record at a time. Use
`--missing-nh include` for the old permissive behavior, or `error` when the
producer promises NH. See [aligner interoperability](docs/ALIGNER_PROFILE.md),
[GFF3 topology](docs/GFF3.md) and [bulk export](docs/MATRIX_EXPORT.md).

## Collation limits

`--max-records-per-template` limits a QNAME group to one million records by
default. `--max-bytes-per-template` limits estimated decoded bytes per group
and defaults to the collation budget with a 1 MiB minimum. Both accept
integer values. `--max-temporary-bytes` sets a per-sample limit on live
collation file bytes, including recursive partitions and name validation.
This optional disk quota excludes output staging and final files.
Spill diagnostics report bytes written, peak live bytes and partition depth.
Dispatched batches share a byte budget between the queue and the workers.
One counting unit larger than that budget can run on its own to ensure progress.
These are working limits. Process RSS also includes input buffers, the index,
allocator overhead and the producer's current group and pending batch.

## Validation

[Reference comparisons](https://github.com/ARyaskov/kira-count/blob/main/docs/COMPATIBILITY.md) cover shared synthetic inputs,
including splice junctions, secondary alignments, paired fragments and fractional
weights. The suite checks named counts and complete summary tables. Biological
accuracy on a new dataset depends on library layout, the reference, annotation
and alignment tags. See [limitations](https://github.com/ARyaskov/kira-count/blob/main/docs/KNOWN_LIMITATIONS.md).

## License

Choose either the [MIT license](https://github.com/ARyaskov/kira-count/blob/main/LICENSE)
or the [Apache License 2.0](https://github.com/ARyaskov/kira-count/blob/main/LICENSE-APACHE).
Both license texts are included in the crate.
