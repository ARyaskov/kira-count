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
and selected feature identifiers are retained during parsing. A KCI keeps
the normalized geometry, group identities and any explicit topology.

Parsing GFF3 currently retains the complete parent graph in memory. The working
memory budget does not cap text annotation parsing or the process RSS.

## Alignment topology

The reader reconciles circular topology from the alignment dictionary,
GFF3 landmarks and KREF metadata before projecting CIGAR blocks. A full
landmark defines the length. A `sequence-region` may describe a shorter slice
within that length. An absent `TP` inherits known annotation topology, whereas
a contradictory explicit `TP` or `LN` is rejected. When the annotation carries
no evidence, supply `TP:circular` and a positive `LN` in the alignment
dictionary. Rebuild older KCI indexes to include their source topology.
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
