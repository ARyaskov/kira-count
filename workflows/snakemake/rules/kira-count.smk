# Minimal kira-count rule for Snakemake. Example only; NOT executed here.
# `kira` points at the kira-count binary (defaults to PATH lookup).

rule kira_count:
    input:
        reads="tests/fixtures/reads.sam",
        annotation="tests/fixtures/genes.gtf",
    output:
        counts="results/kira/reads.counts.tsv",
    params:
        extra=config.get("kira_extra", ""),
    shell:
        "{config[kira_bin]:q} htseq -r pos -s yes -m union -a 10 "
        "-t exon -i gene_id {params.extra} "
        "{input.reads:q} {input.annotation:q} "
        "--counts-output {output.counts:q}"
