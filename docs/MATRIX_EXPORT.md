# Matrix export

`count --out-format mtx` and `mtx.gz` write a sparse coordinate matrix with
features as rows and input samples as columns, in exactly the order provided
to `--bam`. Matrix Market positions are one-based. Empty entries are omitted.
Choose `--out-format mtx-bundle --output counts-dir` to preserve both axes:

- `matrix.mtx.gz` contains the counts.
- `features.tsv.gz` contains one feature identifier per row.
- `samples.tsv.gz` contains one sample label per column.
- `metadata.json` identifies the axis semantics, shape, numeric field and units.

Provide distinct input paths as sample labels. A bundle destination must be
absent. Integer matrices retain raw assignment counts. Fractional matrices
retain weighted assignments; a fractional value is never silently discarded.

The library offers `write_mex_dir_multi` for an already populated array of
integer per-barcode counters with exactly one counter per barcode. The legacy
single-counter writer requires one barcode. MEX export alone does not provide
single-cell quantification, barcode correction or UMI deduplication.
