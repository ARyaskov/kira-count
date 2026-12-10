# Workflow integration

How kira-count output plugs into pipelines. **Everything downstream in
this document is unexecuted**: no Nextflow or Snakemake run, no MultiQC,
DESeq2, edgeR, Scanpy or Seurat smoke test was performed. This page
describes *shapes* of files the tool emits and how a pipeline would
consume them.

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
| `DIR/summary.json` | run summary, fixed key order: `tool_version`, `inputs`, `annotation_fingerprint`, `profile`, `counting_unit`, `total_records`, `total_units`, `assigned`, `unassigned`, `ambiguous`, `multimapping`, `output_paths`, `runtime_ms`, `peak_memory_bytes` (null when unknown, never invented), `warnings` |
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

Nextflow-style example (illustrative, never executed against nf-core):

```groovy
process KIRA_COUNT {
    input:
    path bam
    path annotation
    output:
    path "counts/*"
    script:
    """
    kira-count run --bam ${bam} --annotation ${annotation} --out-dir counts/
    """
}
```

Snakemake-style example (illustrative, never executed):

```python
rule kira_count:
    input: bam="aligned/{sample}.bam", ann="genes.gtf"
    output: counts="counts/{sample}/counts.tsv",
            summary="counts/{sample}/summary.json",
            step="counts/{sample}/pipeline_step.json"
    shell:
        "kira-count run --bam {input.bam} --annotation {input.ann} "
        "--out-dir counts/{wildcards.sample}"
```

For a prebuilt index shared across samples:

```python
rule index_annotation:
    input: ann="genes.gtf"
    output: idx="genes.kci"
    shell: "kira-count index --annotation {input} --output {output}"
```

`count --index genes.kci` is byte-equivalent to `count --annotation
genes.gtf` on the same annotation (verified by a CLI test); the index
path is the caching optimization for repeated runs.

## MultiQC

The `featurecounts` subcommand writes `counts.txt` with the
featureCounts `# Program:` header and a `counts.txt.summary` with the
MultiQC-friendly `Status/<sample>` rows (`Assigned`,
`Unassigned_Ambiguity`, ...). **A MultiQC smoke test has NOT been
executed.** Additionally, four summary categories our stats cannot
distinguish (FragmentLength, Duplicate, Secondary, NonSplit) are written
as 0 rather than invented — see `KNOWN_LIMITATIONS.md`; a MultiQC plot
built from those rows would show those buckets as empty-by-design.

## DESeq2 / edgeR

The count tables are plain integer gene × sample matrices, which is the
shape DESeq2/edgeR import. **Neither tool has been run against kira-count
output.** Nothing here asserts DESeq2/edgeR compatibility beyond the file
shape; in particular multimapping, fractional-weight and ambiguous
accounting behavior differs between counters and has never been compared
with HTSeq-count or featureCounts numerically.

## Scanpy / Seurat

`write_mex_dir` emits a 10x-MEX-style directory (`matrix.mtx(.gz)`,
`features.tsv` as `id\tid\tGene Expression`, `barcodes.tsv(.gz)`) —
format layout only, features as rows, barcodes as columns, 1-based
indices. **Caveats, all real:**

- There is exactly **one** data column: the single Counter fills column 1
  (`shortcut:` in `src/output.rs`); per-barcode single-cell matrices are
  not supported and mtx output for multiple inputs is an explicit error.
- The features table has no separate gene-name column (name repeats id).
- **No Cell Ranger equivalence is claimed**, and no Scanpy/Seurat run has
  ever read this output. Whether `scanpy.read_10x_mtx` or Seurat's
  `Read10X` accept it is untested.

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
