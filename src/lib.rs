//! `kira-count` counts alignment records against genomic annotations.
//!
//! The data model uses 0-based half-open intervals internally
//! (`Interval { start, end }` with `start < end`). 1-based inclusive
//! sources (GTF, GFF3, SAF, SAM POS) are converted at parse time;
//! BED coordinates are already 0-based half-open and are kept as-is.
//!
//! Alignment coverage is derived from CIGAR operations: only `M`, `=`
//! and `X` cover reference bases. `D` and `N` advance the reference
//! position without coverage and therefore split aligned blocks; `N`
//! additionally yields a splice junction `(donor, acceptor)`.

pub mod aggregate;
pub mod alignment;
pub mod annotation;
pub mod cigar;
pub mod cli;
pub mod compatibility;
pub mod counting;
pub mod error;
pub mod index;
pub mod interval;
pub mod kci;
pub mod output;
pub mod pairing;
pub mod pipeline;
pub mod profile;
pub mod simd;
pub mod transcript;

/// Crate version, taken from the package manifest at compile time.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
