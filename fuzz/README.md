# Fuzz targets (PROVIDED but NOT executed)

This directory holds cargo-fuzz style targets for the parsers `kira-count`
exposes on untrusted bytes:

* `fuzz_targets/kci_load.rs` — arbitrary bytes into `kira_count::kci::load`
  (magic, version, endianness mark, CRC32 per section, FNV-1a
  fingerprints, bounded counts before allocation).
* `fuzz_targets/annotation_parse.rs` — arbitrary bytes through the
  GTF/GFF3/BED/SAF annotation parsers via `kira_count::annotation::parse`.

Status, plainly: these targets were **written, not executed**. The
authoring environment had no cargo-fuzz and no nightly Rust toolchain, and
the crate is deliberately excluded from the root workspace
(`fuzz/Cargo.toml` carries its own empty `[workspace]` table), so nothing
in this directory affects `cargo test` or the CI matrix.

Invariants each target asserts:

* Malformed input returns `Err`; no panics on malformed bytes.
* No allocation derived from unvalidated lengths (KCI loader contract).

To run them later (requires a nightly toolchain and `cargo-fuzz`):

```sh
cargo +nightly fuzz run kci_load
cargo +nightly fuzz run annotation_parse
```

Corpora and crash artifacts are kept out of version control (see
`.gitignore`: `fuzz/corpus`, `fuzz/artifacts`).
