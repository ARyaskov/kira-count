# GFF3 annotations

GFF3 coordinates are converted to zero-based half-open blocks. For circular
sequences, identify the sequence with a `region` feature carrying
`Is_circular=true` and provide its length in a `##sequence-region` directive
starting at 1 or in a complete region feature starting at 1. A feature that
crosses the origin is split into two blocks. Intervals spanning more than one
revolution are rejected. Circular topology cannot be inferred from coordinates
alone when the input contains no sequence metadata.

The `?` strand is treated as unknown, like `.`. The annotation parser stops at
`##FASTA` and does not validate the appended sequence data. Parent relationships
and selected feature identifiers are retained during parsing, while a KCI keeps
the normalized geometry and group identities.

Parsing GFF3 currently retains the complete parent graph in memory. The working
memory budget does not cap text annotation parsing or the process RSS.

## Alignment topology

For a whole-file scan, mark each circular alignment reference with
`TP:circular` and a positive `LN` in its SAM sequence dictionary. The reader
projects covered CIGAR blocks onto the circle before overlap resolution.
A query restricted to a circular reference through a linear BAM index is
rejected because the index can omit reads starting near the other end.
Rust callers constructing `Header` literals can use `..Header::default()`
for an all-linear dictionary.

Sequence identifiers in records and sequence-region directives are percent
decoded before alias lookup. Use aliases for decoded names containing spaces.
Linear features must fit the declared bounds, including regions starting
after position one.

Parent links must be acyclic with compatible strands on the same contig.
A child may extend outside a parent span, including discontinuous transcripts
and transcripts shared by several genes. Cross-contig parent models remain
unsupported.
