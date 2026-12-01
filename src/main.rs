//! Binary entry point: parses the CLI and maps errors to exit codes.
//!
//! Exit codes: 0 success, 1 runtime error, 2 clap usage error.

use std::process::ExitCode;

fn main() -> ExitCode {
    match kira_count::cli::entry() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::from(1)
        }
    }
}
