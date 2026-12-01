// nf-core-STYLE example module for kira-count.
// This is NOT official nf-core acceptance; the module and fixtures example
// were NOT executed here. Paths under `params.example_dir` are relative to
// the repository root when run from there; adapt as needed.

nextflow.enable.dsl = 2

process KIRA_COUNT {
    tag "${meta.sample_id}"
    // Version 0.1.0 of the kira-count container is a PLANNED example and
    // has NOT been published to any registry.
    container "${params.container}"

    input:
    tuple val(meta), path(reads), path(annotation)

    output:
    tuple val(meta), path("*.counts.tsv"), emit(counts)
    tuple val(meta), path("*.summary"),    emit(summary)
    path "versions.yml",                   emit(versions)

    script:
    """
    kira-count \\
        htseq \\
        -r pos \\
        -s ${meta.stranded} \\
        -m ${meta.mode} \\
        -a ${meta.minaqual} \\
        -t ${meta.feature_type} \\
        -i ${meta.group_by} \\
        ${reads} \\
        ${annotation} \\
        --counts-output ${meta.sample_id}.counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kira-count: \$(kira-count --version)
    END_VERSIONS
    """
}

// ------------------------------------------------------------------
// Small-fixture example workflow. NOT executed here.
// Reads the checked-in fixtures directly; swap for real inputs.
// ------------------------------------------------------------------
workflow EXAMPLE {
    input:
    String repo_root

    take:
    fixture_reads      // e.g. "${repo_root}/tests/fixtures/reads.sam"
    fixture_annotation // e.g. "${repo_root}/tests/fixtures/genes.gtf"

    main:
    Channel
        .fromPath(fixture_reads)
        .map { reads -> tuple([sample_id: file(reads).baseName], reads, file(fixture_annotation)) }
        .set { counts_ch }

    KIRA_COUNT(counts_ch)
}
