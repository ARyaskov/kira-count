# Count workflow examples

The Nextflow and Snakemake examples use two distinct input samples.
Both produce a native count table, summary and completed pipeline step
for each sample. The Nextflow process additionally records the version.

From the repository root, with Nextflow and kira-count on PATH:

```sh
nextflow run workflows/nextflow/main.nf -c workflows/nextflow/nextflow.config \
    -work-dir work/count-example --outdir results/kira-nextflow
python3 scripts/smoke/test_workflow_outputs.py results/kira-nextflow
```

With Snakemake and kira-count on PATH:

```sh
snakemake -s workflows/snakemake/Snakefile --cores 2
python3 scripts/smoke/test_workflow_outputs.py results/kira-snakemake
```

The verifier checks both sample identities and exact named gene counts.
Use Nextflow's `-resume` to reuse completed tasks, and Snakemake's usual
rerun mechanism to regenerate missing declared outputs. The example
uses local executable discovery. A production workflow should pin the
software version in its environment and provide sample metadata and
the reference annotation release.

## Downstream import validation

Provide a tab-separated metadata table with explicit `sample` and
`condition` columns. Headerless HTSeq rows follow the manifest sample
order. For featureCounts and headered native tables, the importer checks
the actual column identifiers and reorders metadata by identifier.

```sh
Rscript scripts/smoke/multiqc_desq2_edgeR.R counts.tsv samples.tsv results/import
```

The command checks that DESeq2 and edgeR retain every labeled integer
count. For a featureCounts table it also requires the paired summary and
checks that MultiQC detects it. Missing dependencies fail the respective
smoke test. `--validate-only` exercises the import contract separately.

A true cell barcode MEX directory with integer counts can be checked with:

```sh
python3 scripts/smoke/scanpy_seurat.py cell-matrix --out-dir results/import
```

Both consumers are required by default. The explicit `--consumer` option
allows a Scanpy, Seurat or format-only validation. Use the bulk importer
for sample-wise counts.
