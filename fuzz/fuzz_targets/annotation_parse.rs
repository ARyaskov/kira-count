//! Fuzz target: feed arbitrary bytes through the annotation parsers.
//!
//! Provided as a cargo-fuzz style example; NOT executed (no cargo-fuzz or
//! nightly toolchain was available in the authoring environment). The
//! invariant under test: `annotation::parse` must return `Err` on malformed
//! bytes, never panic.

#![no_main]

use libfuzzer_sys::fuzz_target;

use kira_count::annotation::{self, AnnotationFormat};

fuzz_target!(|data: &[u8]| {
    // AnnotationFormat variants are tried cyclically so every parser sees
    // the same corpus; alias tables are not used here.
    let formats = [
        AnnotationFormat::Gtf,
        AnnotationFormat::Gff3,
        AnnotationFormat::Bed3,
        AnnotationFormat::Saf,
    ];
    let format = formats[data.len() % formats.len()];
    // annotation::parse takes a path, so the corpus bytes round-trip
    // through a temporary file; a harness may swap in a buffer API later.
    let mut corpus = std::env::temp_dir();
    corpus.push(format!("kira_fuzz_annotation_{:x}", std::process::id()));
    if std::fs::write(&corpus, data).is_err() {
        return;
    }
    let _ = annotation::parse(&corpus, format, "exon", "gene_id", None);
    let _ = std::fs::remove_file(&corpus);
});
