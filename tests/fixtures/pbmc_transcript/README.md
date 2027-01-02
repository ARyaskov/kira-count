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

## Reference-backed CRAM

`windows.cram` contains the four STARsolo hits for reads a and b from
`pbmc.sam`. The observed bases and quality scores are from pbmc1 and pbmc2
in [the aligner fixture](https://github.com/ARyaskov/kira-ls-aligner/tree/v0.10.4/tests/fixtures/pbmc_hits)
under the same CC BY 4.0 license. The FASTA and projected exons are from
that fixture. Each GRCh38 window starts 80 bases before the original hit.
We moved each hit to position 81 on its window, kept the flags and NH/HI
tags, and reversed the qualities and reverse-complemented the sequence
for reverse-strand hits. SAMtools 1.25 encoded CRAM 3.0 with the external
FASTA. We restored the original window header with M5 checksums using
`samtools reheader -P` to remove machine-specific reference paths.

Only a secondary hit overlaps the assigned gene for read a. Both reads
must count once with complete-hit resolution and neither should count
with the default multimapping policy. The two windows without exons
are intentional.
