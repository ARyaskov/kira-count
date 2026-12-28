# Local KREF support

The standalone Cargo manifest builds without a checkout of kira-reference.
For the optional KREF v1 adapter, use the integration manifest prepared by
`integrations/prepare.py` from the kira-reference repository. Run Cargo with
`--features kref` against that manifest. The integration build uses the Rust
minimum declared in `package.metadata.kref`.

When counting directly against a KREF annotation, the alignment's @SQ
lengths and M5 checksums are compared with the shared KREF dictionary.
Aliases map annotation names to alignment names before comparison.
Known mismatches stop counting. Missing evidence is reported on stderr
unless quiet mode is enabled. Use `count --strict-reference` or
`run --strict-reference` to require matching LN and M5 across the shared
dictionary and at least one verified sequence with selected features.
This check is independent of the reference supplied to decode CRAM.
KCI indexes and text annotations do not store KREF sequence identities.
