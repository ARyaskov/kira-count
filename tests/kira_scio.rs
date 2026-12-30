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

#[test]
fn typed_mex_round_trips_distinct_modalities_and_rejects_invalid_metadata() {
    use kira_count::output::{MexFeature, write_mex_features};
    let mut rows = [
        ("001", "CD3", "Gene Expression"),
        ("ab2", "CD3", "Antibody Capture"),
        ("g3", "Guide", "CRISPR Guide Capture"),
    ]
    .map(|(id, name, feature_type)| MexFeature {
        id: id.into(),
        name: name.into(),
        feature_type: feature_type.into(),
    });
    let dir = std::env::temp_dir().join(format!("kira-mex-typed-{}", std::process::id()));
    let mut a = Counter::new(3);
    let mut b = Counter::new(3);
    a.integer = vec![3, 0, 5];
    b.integer = vec![0, 7, 0];
    let write = |features: &[MexFeature], gz| {
        write_mex_features(&dir, features, &["b".into(), "a".into()], &[&a, &b], gz)
    };
    for gz in [false, true] {
        write(&rows, gz).unwrap();
        let CanonicalData { metadata, matrix } = Reader::new(&dir).read_all().unwrap();
        assert_eq!(metadata.gene_ids, ["001", "ab2", "g3"]);
        assert_eq!(metadata.gene_symbols, ["CD3", "CD3", "Guide"]);
        assert_eq!(
            metadata.feature_types.unwrap(),
            [
                "Gene Expression",
                "Antibody Capture",
                "CRISPR Guide Capture"
            ]
        );
        assert_eq!(metadata.barcodes, ["b", "a"]);
        assert_eq!(matrix.values(), &[3., 5., 7.]);
        assert_eq!(matrix.row_idx(), &[0, 2, 1]);
        assert_eq!(matrix.col_ptr(), &[0, 2, 3]);
        std::fs::remove_dir_all(&dir).unwrap();
    }
    rows[1].name = "CD3\tbroken".into();
    assert!(write(&rows, true).is_err());
    rows[1].name = "CD3".into();
    rows[1].feature_type = "invalid".into();
    assert!(write(&rows, false).is_err());
    assert!(!dir.exists());
}
