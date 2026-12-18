rule kira_count:
    input:
        reads=lambda wildcards: SAMPLES[wildcards.sample],
        annotation=ANNOTATION,
    output:
        counts=OUTDIR + "/{sample}.count/counts.tsv",
        summary=OUTDIR + "/{sample}.count/summary.json",
        step=OUTDIR + "/{sample}.count/pipeline_step.json",
    threads: 1
    resources:
        mem_mb=2048,
    params:
        binary=KIRA,
        outdir=lambda wildcards: OUTDIR + "/" + wildcards.sample + ".count",
        budget=lambda wildcards, resources: str(max(1, resources.mem_mb // 2)) + "M",
    shell:
        "{params.binary:q} --threads {threads} --memory-limit {params.budget:q} run "
        "--unit alignment --bam {input.reads:q} --annotation {input.annotation:q} "
        "--out-dir {params.outdir:q}"
