# Optional alignment profile for counting

This adapter prepares name-collated SAM from `kira-ls-aligner` for counting
policies that need `NH` and `HI`. It checks any producer-supplied reference
checksums against the supplied FASTA.

```sh
kira_ls_aligner mem --index ref.kiraidx -a ref.fa reads.fastq -o alignments.sam
python3 scripts/interop/aligner_profile.py \
  --fasta ref.fa --input alignments.sam --output profiled.sam \
  --observed-alignments --require-m5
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
MD5 calculation. Existing `M5` values must agree and are preserved. The adapter
reports checksums missing from older SAM files and leaves them absent.
`--require-m5` rejects any missing checksum. Matching names and lengths alone
provide dictionary coverage, with no evidence that the original alignments
used those sequence bases. When the aligner emits M5, it hashes the actual
indexed bases or the reference used by the in-memory alignment.

The wrapper requires kira-count on PATH or an explicit --kira-bin path.
It checks the FASTA header and invokes the Rust tag_observed_loci routine via
the tag-loci subcommand. It needs a seekable SAM file. For a SAM stream whose
reference was already checked, use kira-count tag-loci --observed-alignments
with stdin and stdout. Discard stdout on any error, including a late collation
failure. Name validation uses disk partitions under --tmp-dir, subject to
--max-temporary-bytes. The wrapper defaults to a 64 MiB working budget.
--max-records-per-template and --max-bytes-per-template bound each QNAME.
Within each group, different RG values are processed independently. Compatible
one-based HI permutations are preserved, including values present on one mate.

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

Run the adapter checks with `python3 -B -m unittest discover -s
scripts/interop -p 'test_aligner_profile.py'`. An additional integration test
requires `pysam` and environment variables `KIRA_ALIGNER_BIN` and
`KIRA_COUNT_BIN` pointing to built executables. It runs the aligner and adapter,
rejects a same-length FASTA with one changed base, and checks exact placements
and named gene counts through the SAM, BAM and CRAM paths.
