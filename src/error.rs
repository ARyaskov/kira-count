//! Crate-wide error type.
//!
//! Input and I/O problems are reported as errors, never as panics.

use std::io;

/// Errors produced while parsing, validating or counting.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// File system or stream failure.
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),
    /// Input does not follow the expected text format.
    #[error("format error: {0}")]
    Format(String),
    /// Coordinates are out of range or inconsistently ordered.
    #[error("invalid coordinate: {0}")]
    InvalidCoordinate(String),
    /// Binary data violates the format specification.
    #[error("corrupt data: {0}")]
    Corrupt(String),
    /// A valid input that the current configuration cannot handle.
    #[error("unsupported: {0}")]
    Unsupported(String),
    /// Invalid user configuration or option combination.
    #[error("configuration error: {0}")]
    Config(String),
    /// The declared input order is contradicted by the records themselves
    /// (detected while grouping fragments); callers may retry with a
    /// complete grouping strategy.
    #[error("input-order error: {0}")]
    InputOrder(String),
}

/// Result alias used throughout the crate.
pub type Result<T> = std::result::Result<T, Error>;
