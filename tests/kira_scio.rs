//! Exercise the published Kira reader on the actual serialized matrix.
use kira_count::{aggregate::Counter, output::write_mex_dir_multi};
use kira_scio::{CanonicalData, Reader};

#[test]
fn mex_round_trips_labels_and_sparse_values_through_kira_scio() {
    let genes = vec!["g3".to_owned(), "g1".to_owned(), "g2".to_owned()];
    let cells = vec!["bc2".to_owned(), "bc1".to_owned()];
    let mut first = Counter::new(3);
    first.integer = vec![2, 0, 5];
    let mut second = Counter::new(3);
    second.integer = vec![0, 7, 0];
    for gzip in [false, true] {
        let dir = std::env::temp_dir().join(format!("kira-mex-{}-{gzip}", std::process::id()));
        write_mex_dir_multi(&dir, &genes, &cells, &[&first, &second], gzip).unwrap();
        let CanonicalData {
            metadata: meta,
            matrix,
        } = Reader::new(&dir).read_all().unwrap();
        assert_eq!(meta.gene_ids, genes);
        assert_eq!(meta.barcodes, cells);
        assert_eq!((matrix.n_genes(), matrix.n_cells()), (3, 2));
        assert_eq!(matrix.col_ptr(), &[0, 2, 3]);
        assert_eq!(matrix.row_idx(), &[0, 2, 1]);
        assert_eq!(matrix.values(), &[2.0, 5.0, 7.0]);
        assert_eq!(meta.marginals.cell_total_counts, [7.0, 7.0]);
        assert_eq!(meta.marginals.gene_total_counts, [2.0, 7.0, 5.0]);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
