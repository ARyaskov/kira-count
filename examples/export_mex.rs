//! Export a nonsquare integer matrix with precomputed barcode counts.
use kira_count::{aggregate::Counter, output::write_mex_dir_multi};
use std::{env, path::PathBuf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let root = PathBuf::from(
        env::args_os()
            .nth(1)
            .ok_or("expected an output directory")?,
    );
    let genes = ["g3".to_owned(), "g1".to_owned(), "g2".to_owned()];
    let barcodes = ["bc2".to_owned(), "bc1".to_owned()];
    let mut first = Counter::new(3);
    first.integer = vec![2, 0, 5];
    let mut second = Counter::new(3);
    second.integer = vec![0, 7, 0];
    write_mex_dir_multi(&root, &genes, &barcodes, &[&first, &second], true)?;
    Ok(())
}
