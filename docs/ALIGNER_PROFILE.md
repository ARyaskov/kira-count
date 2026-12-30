# Optional alignment profile for counting

This adapter prepares name-collated SAM from `kira-ls-aligner` for counting
policies that need `NH` and `HI`, and verifies the reference sequence identities
used by CRAM. It does not alter the aligner or change its default output.

```sh
kira_ls_aligner mem --index ref.kiraidx -a ref.fa reads.fastq -o alignments.sam
python3 scripts/interop/aligner_profile.py \
  --fasta ref.fa --input alignments.sam --output profiled.sam \
  --observed-alignments
kira-count count --bam profiled.sam --annotation genes.gtf \
  --unit alignment --multimapping loci
```

The explicit `--observed-alignments` flag acknowledges the most important
limit. `NH` counts mapped primary and secondary records emitted for each read
end. It cannot prove that the aligner discovered or emitted every biological
alignment. In the inspected aligner implementation, even `-a` retains a bounded
number of candidates. MAPQ, aligner thresholds and candidate limits still affect
the evidence. In particular, NH=1 does not establish biological uniqueness.
The input must be collated by QNAME, including all emitted primary and secondary
records. The adapter fails on a repeated noncontiguous QNAME.

The FASTA and SAM dictionaries must contain the same unique reference names
and lengths. FASTA sequence bytes are uppercased and whitespace removed before
MD5 calculation. Existing `M5` values must agree. Missing values are added to
the corresponding `@SQ` records. The complete QNAME set is retained in memory
to validate collation, and one template is buffered at a time.

Alternative single-end records receive consecutive `HI` values. For paired
records, the adapter requires a unique reciprocal reference, position, mate
strand and primary/secondary match for each emitted locus. Matched ends share
an `HI`. A mapped singleton must declare its mate unmapped. Ambiguous pairs,
multiple singleton loci, duplicate tags, inconsistent existing `NH` or `HI`,
and any `XA` tag cause an error. The adapter cannot determine whether a missing
`XA` indicates missing alternatives. Supplementary records are kept unchanged
and do not contribute to `NH`. Do not use aligner `-M`, which marks split
segments as secondary and removes the distinction needed by this profile.
Existing unrelated tags and records remain in their original order.

The adapter writes a temporary file in the destination directory and publishes
it only after validation. It refuses an existing output path and does not replace
either input. The filesystem must support creating a hard link in that directory.

Run the dependency-free checks with `python3 -B -m unittest discover -s
scripts/interop -p 'test_aligner_profile.py'`. An additional integration test
requires `pysam` and environment variables `KIRA_ALIGNER_BIN` and
`KIRA_COUNT_BIN` pointing to built executables. It runs the aligner and adapter,
serializes the result as SAM, BAM and CRAM, and checks the named gene count
through each input path.
