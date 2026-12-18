// Reusable Nextflow DSL2 process. Consumers select an execution profile and
// provide kira-count on PATH or set their own process container.

def quoteShell(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process KIRA_COUNT {
    tag "${meta.id}"
    cpus 1
    memory '2 GB'

    input:
    tuple val(meta), path(reads, stageAs: 'reads/*'), path(annotation, stageAs: 'annotation/*')

    output:
    tuple val(meta), path("${meta.id}.count/counts.tsv"), emit: counts
    tuple val(meta), path("${meta.id}.count/summary.json"), emit: summary
    tuple val(meta), path("${meta.id}.count/pipeline_step.json"), emit: pipeline_step
    path "${meta.id}.count/versions.yml", emit: versions

    script:
    if (!(meta.id instanceof String) || !(meta.id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error("Expected a safe sample identifier in meta.id")
    }
    def strand = meta.stranded ?: 'unstranded'
    def mode = meta.mode ?: 'union'
    def unit = meta.unit ?: 'fragment'
    def feature = meta.feature_type ?: 'exon'
    def group = meta.group_by ?: 'gene_id'
    def minq = meta.containsKey('minaqual') ? meta.minaqual : 0
    if (!(strand in ['unstranded', 'forward', 'reverse']) ||
        !(mode in ['union', 'intersection-strict', 'intersection-nonempty']) ||
        !(unit in ['alignment', 'read', 'fragment']) ||
        !(minq instanceof Number) || minq.intValue() != minq || minq < 0 || minq > 255) {
        error("Invalid counting options in sample metadata")
    }
    // The memory flag bounds the pairing spool, which is only one part
    // of process memory consumption. Reserve half for other allocations.
    def budget = Math.max(1L, (task.memory.toMega() / 2L) as Long)
    def out = "${meta.id}.count"
    """
    kira-count --threads ${task.cpus} --memory-limit ${budget}M run \\
        --bam ${quoteShell(reads)} --annotation ${quoteShell(annotation)} \\
        --stranded ${strand} --mode ${mode} --unit ${unit} \\
        --min-mapq ${minq} --feature ${quoteShell(feature)} --group-by ${quoteShell(group)} \\
        --out-dir ${quoteShell(out)}

    printf 'kira-count: "%s"\\n' "\$(kira-count --version)" > ${quoteShell(out + '/versions.yml')}
    """
}
