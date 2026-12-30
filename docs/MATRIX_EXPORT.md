# Matrix export

`count --out-format mtx` and `mtx.gz` write a sparse coordinate matrix with
features as rows and input samples as columns, in exactly the order provided
to `--bam`. Matrix Market positions are one-based. Empty entries are omitted.
Choose `--out-format mtx-bundle --output counts-dir` to preserve both axes:

- `matrix.mtx.gz` contains the counts.
- `features.tsv.gz` contains one feature identifier per row.
- `samples.tsv.gz` contains one sample label per column.
- `metadata.json` identifies the axis semantics, shape, numeric field and units.
- CLI bundles include `sample_qc.jsonl` in column order, with per-sample
  record counts, assignment diagnostics and decimal weights.

The CLI requires every selected annotation contig in each input dictionary.
Region queries and headerless inputs cannot certify whole-assay coverage.
Dictionary coverage alone does not guarantee that an upstream BAM is complete.
For partial data use a table or plain matrix and retain the run summary.
For each selected contig, the last covered annotation base must fit within
the known reference length, even for a single input. Across samples, known
lengths (LN) and checksums (M5) for the same selected contig must agree.
Header order and unselected decoys do not affect this comparison.

The bundle and run settings report `cohort_reference_status` separately from
coverage. `matched` means all samples provided matching LN and M5 values on
every selected contig. `incomplete` means some evidence was missing, and
`not_applicable` denotes a single input. Matching input dictionaries alone
cannot verify the assembly of a GTF without sequence checksums.

The CLI stages nonzero coordinates on disk and releases each column before
reading the next. Preserve coordinate indices when importing column-major data.

`counting_unit` identifies read, fragment or alignment. `source_unit` equals
that unit for integer counts and is `weighted-count` for real matrices.
Older kira-matrix builds that lack fragment and alignment units reject the
new integer labels. Upgrade the reader together with the producer. The
low-level `write_bulk_bundle` writer labels coverage as unknown. Use
`write_count_run_bundle` with a complete `CountRun` for checked export. The native `run` command records settings in `config` and
per-column QC in `samples` in summary.json.

Provide distinct input paths as sample labels. A bundle destination must be
absent. Integer matrices retain raw assignment counts. Fractional matrices
retain weighted assignments; a fractional value is never silently discarded.

The library offers `write_mex_dir_multi` for an already populated array of
integer per-barcode counters with exactly one counter per barcode. The legacy
single-counter writer requires one barcode. MEX export alone does not provide
single-cell quantification, barcode correction or UMI deduplication.

## Cohort output

Multi-sample CLI tables buffer tiles of sample columns and stage them in
row order for sequential reads during rendering. Allow eight bytes per
cell for integer tables or sixteen for weighted tables on disk. The dense
size is known when the annotation is loaded. Matrix Market output stages
nonzero coordinates with a size that depends on the assigned values.
Both intermediate files use a private directory under `--tmp-dir` or
the system temporary directory.

`--max-output-temporary-bytes` sets a byte limit for each CLI invocation's
output spool. The dense check runs before opening alignments. Sparse
exports check the serialized byte count during writing. This limit is
independent of `--max-temporary-bytes` for read collation and excludes
staged copies of final output files. Single-sample table and standalone
Matrix Market outputs bypass the spool.
The collecting library API `run_count` still returns all counters. Use
`for_each_count_column` when retaining all sample vectors is unnecessary.

## Row identity

`annotation_feature_type` records the selected annotation entries.
`group_by` records the grouping attribute. For example, exon entries grouped
by gene_id produce `row_entity=gene`. Grouping by transcript_id produces
transcript rows. Custom groups can have a null row entity. Schema 1 retains
the original feature_type field. The matching kira-matrix reader preserves
these distinctions and provides `read_complete` to require explicit coverage.
Legacy input without a coverage declaration keeps its unknown observation
counts when regrouped.

## Unverified counters

The raw `write_bulk_bundle` API cannot establish whole-assay coverage.
Its schema 1 metadata declares `coverage=unknown`. The matching
kira-matrix `CountBundle::read` accepts this declaration and preserves the
uncertainty. `read_complete` requires explicit complete coverage. Both
axes require unique labels with at least one non-whitespace character.

## Typed MEX features

Use `write_mex_features` with one `MexFeature` per row to retain distinct
IDs, display names and measurement types. Display names may repeat. IDs
identify rows and must be unique. The original writers still use each ID
as its name and label every row as Gene Expression.

## Collected runs

The public fields of `CountRun` have become read-only accessors. For
example, replace `run.counters[0]` with `run.counters()[0]` and
`run.feature_ids` with `run.feature_ids()`. Use
`run.select(&["B", "A"], &["S2", "S1"])` for a labeled view in the
specified order. Duplicate or unknown labels are errors. The view's
`weight(row, column)` returns an exact integer in units of 1 / SCALE.
Only collected runs contain the sample columns needed to create a view.
