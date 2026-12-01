//! Fuzz target: feed arbitrary bytes into the KCI index loader.
//!
//! Provided as a cargo-fuzz style example; NOT executed (no cargo-fuzz or
//! nightly toolchain was available in the authoring environment). The
//! invariant under test: `kci::load` must return `Err` on malformed bytes
//! (magic, version, CRC32, fingerprint, bounded counts), never panic and
//! never allocate from unvalidated lengths.

#![no_main]

use libfuzzer_sys::fuzz_target;

use kira_count::kci;

fuzz_target!(|data: &[u8]| {
    // Full validation path: header, CRCs, fingerprints, sections.
    if let Ok(index) = kci::load(data) {
        // A successfully loaded index must still pass `validate`.
        debug_assert!(kci::validate(data).is_ok());
        let _ = index.n_features();
        let _ = index.n_chromosomes();
    }
});
