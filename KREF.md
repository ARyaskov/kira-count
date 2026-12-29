# Local KREF support

The standalone Cargo manifest builds without a checkout of kira-reference.
For the optional KREF v1 adapter, use the integration manifest prepared by
`integrations/prepare.py` from the kira-reference repository. Run Cargo with
`--features kref` against that manifest. The integration build uses the Rust
minimum declared in `package.metadata.kref`.

When counting against a KREF annotation or a KREF-derived KCI, the alignment's
@SQ lengths and M5 checksums are compared with the shared reference dictionary.
Aliases map annotation names to alignment names before comparison.
Known mismatches stop counting. Missing evidence is reported on stderr
unless quiet mode is enabled. Use `count --strict-reference` or
`run --strict-reference` to require matching LN and M5 across the shared
dictionary and at least one verified sequence with selected features.
This check is independent of the reference supplied to decode CRAM.
KCI stores the reference dictionary when built from KREF. Index creation
checks the source identities against the sequence payload when M5 values exist.
Use `kira-count index --annotation reference.kref --output genes.kci` to bake
the verified dictionary into the index. Any alias table is applied at index
creation. Then run `kira-count count --index genes.kci --bam reads.bam --strict-reference`.
KREF v1 remains unchanged. Existing KCI v1 through v3 files are readable.
KCI v3 preserves the grouping rule, canonical alias table and source file
fingerprint. Inspect these fields with `inspect` or read `annotation_provenance`
in `run`'s `summary.json`. The `index` command writes KCI v4 when a KREF has
complete FASTA order evidence. Readers of newly generated ordered indexes
must support v4. Indexes with no sequence identity evidence cannot satisfy
strict reference checking.

Use `--reference-verification sequences` with an original KREF annotation
to verify the sequence identities for contigs carrying selected features.
Use `--reference-verification semantic` to verify the entire KREF. Both levels
also compare the alignment dictionary, and `--strict-reference` controls
whether missing dictionary evidence is fatal. The default `dictionary`
level can use a KREF-derived KCI. The enhanced levels require the sequence
payload, which KCI does not store. The `run` command records the selected
level, missing evidence and skipped dictionary entries in `summary.json`
even with `--quiet`.

Dictionary coverage and identity checking are independent.
`--reference-coverage shared` (the default) permits partial dictionaries.
`selected` requires every contig with selected features in the alignment
header. `complete` also requires identical dictionary name sets.
`ordered` additionally compares the order with the original KREF FASTA
manifest and requires that manifest to cover the entire reference.
The ordered policy can use the order stored in a KCI v4 index. Older KCI
versions support the other coverage policies. Rebuild one from the source
KREF to capture FASTA order. An alias table applies to the KREF
names before comparing either their membership or their order.

The default shared policy preserves subset counting. If any selected
contig is absent from the alignment dictionary, the per-input summary
records incomplete coverage and lists the missing contigs even when
the shared identities match. `coverage_status` describes selected contig
coverage. `identity_status` describes evidence on the shared dictionary.

Rust callers can select the same policies through
`pipeline::run_count_with_options`. Set verification, coverage and strictness
in `ReferenceCheckOptions`. `CountRun::reference_report` returns typed
evidence for each evaluated alignment. The existing `run_count` and
`run_count_strict_reference` wrappers preserve their dictionary defaults and
retain the parsed annotation records. Use `pipeline::run_count_with_group_requirement`
to explicitly require any grouping policy including Strict. The CLI
`--group-values` option carries the same requirement during indexed counts.
