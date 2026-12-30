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
