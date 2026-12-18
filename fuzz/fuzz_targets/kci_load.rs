//! Fuzz target: feed arbitrary bytes into the KCI index loader.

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
