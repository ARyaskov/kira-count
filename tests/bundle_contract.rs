use kira_count::{aggregate::Counter, output::write_bulk_bundle};
use std::fs;

#[test]
fn raw_counters_never_assert_coverage_or_publish_blank_labels() {
    let dir = std::env::temp_dir().join(format!("kira-raw-labels-{}", std::process::id()));
    let mut counts = Counter::new(1);
    counts.integer[0] = 42;
    for (id, sample) in [("  ", "A"), ("G", "   ")] {
        assert!(
            write_bulk_bundle(&dir, &[id.into()], &[sample.into()], &[&counts], false).is_err()
        );
        assert!(!dir.exists());
    }
    write_bulk_bundle(&dir, &["G".into()], &["A".into()], &[&counts], false).unwrap();
    let meta: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(meta["coverage"], "unknown");
    if let Some(matrix) = std::env::var_os("KIRA_MATRIX_BIN") {
        let sum = std::process::Command::new(matrix)
            .args(["sum", "--axis", "columns", "--input"])
            .arg(&dir)
            .output()
            .unwrap();
        assert!(sum.status.success(), "{sum:?}");
        assert_eq!(sum.stdout, b"42\n");
    }
    fs::remove_dir_all(dir).unwrap();
}
