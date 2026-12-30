# Known limitations

## Evidence and scope

The [reference suite](COMPATIBILITY.md) checks synthetic alignments and
annotations. [Airway validation](VALIDATION.md) covers a small real subset. It does not estimate accuracy on a cohort, validate a reference
assembly or establish equivalence to every version of the reference tools.
The GenSum, RustQC, summarizeOverlaps, STAR, UMI-tools and alevin-fry
interfaces have no corresponding differential result here. There is no
official nf-core acceptance or published package implied by the examples.

## Inputs

- Use BGZF BAM or plain SAM. A named CRAM file requires the `hts` feature.
  Provide the same reference FASTA used for encoding. CRAM stdin, CRAM
  region queries, uncompressed BAM and gzip SAM are outside this interface.
- A BAI or CSI query selects whole alignments. It cannot reconstruct missing
  mates and other loci, so it requires `--unit alignment`.
- Headerless SAM uses the annotation dictionary. Check contig names,
  aliases and assembly separately. Names alone cannot prove assembly identity.
- BAM alignment blocks have a 64 MiB safety limit. Long CIGAR records
  require standard CG encoding. Alignment geometry must agree with SEQ
  when present. Paired records require a usable template name.
- The KCI index keeps normalized geometry and group identity. Original GFF3
  attributes and parent links cannot be reconstructed from that file.
  Reading a memory-mapped file still builds owned query structures.

## Counting

- One annotation family is counted per pass. The program assigns reads
  and fragments to features. It does not infer transcript abundance,
  correct cell barcodes or collapse UMIs. CB and UB tags are carried as data.
- Without NH and HI, alternative alignments can be ambiguous. Use strict
  policies where the aligner promises those tags. A missing NH is reported
  separately. No policy can reconstruct alignments omitted upstream.
- Fractional weights are truncated to multiples of 1e-9 per contribution.
  The summary exposes a bound on the total loss. Use integer counts when a
  downstream method requires them.
- The native feature fraction uses merged feature length. The featureCounts
  compatibility flag applies to individual annotation intervals. Pair and
  flag precedence outside the regression cases can vary by reference version.

## Resources and formats

- The memory setting is a working budget, not an RSS ceiling. See the
  [resource model](ARCHITECTURE.md). A single inseparable template can
  exceed the grouping budget. Name-ordered input requires contiguous names.
  Files can be replayed on validation failure but stdin cannot.
- KCI v1 bins narrow the candidate range. SIMD kernels are tested separately
  and do not accelerate the production index query. No AVX-512 path exists.
- Bulk Matrix Market columns represent samples. MEX barcode columns require
  caller-supplied per-barcode counts. HDF5, H5AD and expr.bin are not native
  outputs. See [matrix export](MATRIX_EXPORT.md).
- Output replacement stages related files and rolls back ordinary write
  errors. Separate filesystem renames cannot give an atomic multi-file
  snapshot to concurrent readers or protect against a power loss.
