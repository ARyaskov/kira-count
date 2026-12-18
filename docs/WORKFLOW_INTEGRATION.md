# Workflow integration

See [the executable examples](COUNT_WORKFLOW_EXAMPLES.md) for Nextflow,
Snakemake and downstream validation commands. The examples use two samples
with distinct gene counts and verify output identity after execution.

## Output files of `kira-count run`

`run --out-dir DIR` stages the three output files before replacing any prior results.
Writers targeting the same directory serialize on `.kira-count.lock`. The old
`pipeline_step.json` is removed before replacement and the new one is installed last.
On a replacement error the tool attempts to restore the old files, then reports the error.
After an interrupted process, rerun the command if the completion marker is absent.
Consumers should wait for a successful process exit before opening the outputs.

| File | Content |
|---|---|
| `DIR/counts.tsv` | native table: `feature\t<sample>...` header row (sample labels are the input paths in CLI order), one row per feature sorted by id; fractional fixed-point totals when `--fraction` is active, plain integers otherwise |
| `DIR/summary.json` | run summary, fixed key order: `tool_version`, `inputs`, `annotation_fingerprint`, `profile`, `counting_unit`, `total_records`, `total_units`, `assigned`, `unassigned`, `ambiguous`, `multimapping`, `filtered`, `missing_nh`, `assigned_weight`, `rounding_loss_upper_bound`, `output_paths`, `runtime_ms`, `peak_memory_bytes` (null when unknown, never invented), `warnings` |
| `DIR/pipeline_step.json` | `{"step":"count","version":"<version>","status":"ok","outputs":[...]}` |

**PROVISIONAL SCHEMA WARNING:** the final KIRA schemas were unavailable
when these writers were written (`write_pipeline_step_json` says so in its
own doc comment). Keys and shapes of `summary.json` and
`pipeline_step.json` may change once the real KIRA schemas are published.
Do not build strict schema validation against them yet.

KIRA TSV conventions reflected above: sample-per-column layout, feature
rows in sorted identifier order, and per-run provenance (fingerprint,
profile, counting unit) in the summary. Any downstream consumer should
parse `summary.json` leniently and treat unknown keys as ignorable.

## Nextflow / Snakemake

The binary is a plain process step: inputs = alignment file(s) +
annotation (or a prebuilt `.kci` index), outputs = the three files above.

The checked-in Nextflow example supports resume. The Snakemake example
declares all three output files per sample. Run the output verifier after
either workflow to check the exact counts, summary and completion record.

## MultiQC

The featureCounts table has a companion `.summary` with 14 categories.
The R import script checks the sample labels and requires a parsed MultiQC
featureCounts data file for this input format. Unsupported split-only
filter categories remain zero.

## DESeq2 and edgeR

Use raw integer tables with explicit sample metadata. The smoke script
checks exact values, labels and library sums. Native two-sample counts
were imported by DESeq2 and edgeR. The checks establish import fidelity.
They do not validate a biological design, normalization or inference.

## Scanpy and Seurat

Use `write_mex_dir_multi` for a supplied integer counter per barcode.
The gene identifier is repeated as the feature name. Both plain and
compressed matrices are supported. The serialization test reads back a
nonsquare matrix with kira-scio. Seurat also imported plain and compressed
MEX outputs. Bulk samples use a separate [labeled matrix bundle](MATRIX_EXPORT.md).
Neither export infers cell identities from bulk samples.

## nf-core-style conventions

- No official nf-core acceptance exists; nothing was submitted, reviewed
  or accepted.
- The examples above follow nf-core's *style* (process + channel, atomic
  outputs, per-sample directories) but are illustrative only.
- Multi-process pipelines should treat `summary.json` as the
  machine-readable provenance record (annotation fingerprint, profile,
  counting unit) — after the provisional-schema caveat above.

## Recommended pipeline hygiene

- Pin the kira-count version in the environment; `tool_version` is
  recorded in `summary.json`.
- Prefer `--index` for repeated runs over the same annotation; rebuild
  the index when `--feature-type`/`--group-by` change (both are encoded
  in the KCI params fingerprint and enforced on load).
- Set `--threads` explicitly for reproducible resource accounting;
  output is byte-identical across thread counts regardless.
- Capture stderr (`--verbose` diagnostics go to stderr only; stdout of
  `htseq` is pure count output).
