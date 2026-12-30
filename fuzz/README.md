# Parser smoke tests

This standalone workspace builds both libFuzzer binaries against the parent checkout. The KCI target
loads arbitrary bytes and checks successful loads against validation.
The annotation target exercises GTF, GFF3, BED and SAF.

A short stable-toolchain smoke run exercises the harness without sanitizer
coverage. It cannot replace an instrumented fuzz campaign.

```sh
cargo build --locked --manifest-path fuzz/Cargo.toml --bins
fuzz/target/debug/kci_load -runs=1000 -seed=542
fuzz/target/debug/annotation_parse -runs=1000 -seed=542
```

With a custom `CARGO_TARGET_DIR`, use the binaries in its debug directory.
Keep any generated corpora and crash artifacts under the ignored directories
`fuzz/corpus` and `fuzz/artifacts`.
