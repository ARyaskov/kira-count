nextflow.enable.dsl = 2

include { KIRA_COUNT } from './modules/kira-count/main'

params.annotation = "${projectDir}/../../tests/fixtures/genes.gtf"
params.reads_a = "${projectDir}/../../tests/fixtures/reads.sam"
params.reads_b = "${projectDir}/../../tests/fixtures/workflow_second.sam"

workflow {
    def annotation = file(params.annotation, checkIfExists: true)
    samples = Channel.of(
        tuple([id: 'Zeta', unit: 'alignment'], file(params.reads_a, checkIfExists: true), annotation),
        tuple([id: 'Alpha', unit: 'alignment'], file(params.reads_b, checkIfExists: true), annotation)
    )
    KIRA_COUNT(samples)
}
