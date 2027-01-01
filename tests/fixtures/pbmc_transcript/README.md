# PBMC 1k v3 transcript and gene-hit validation

The five reads are from [10x Genomics PBMC 1k v3](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Their alignments
were projected from the chromosome 21 STARsolo 2.7.11b run used by kira-umi.
Read names were replaced and sequences, qualities, and GX labels omitted.
The GTF retains [Ensembl 93](https://ftp.ensembl.org/pub/release-93/gtf/homo_sapiens/)
exons that distinguish transcript compatibility from interval overlap.

Independent STARsolo Gene labels assign the exact junction to ENSG00000279579
and the reverse read to ENSG00000235609. The partial overlap has no assignment.
The two reads with multiple loci contribute one read each to ENSG00000160223
and ENSG00000232010. Only a secondary alignment supports the first gene.
