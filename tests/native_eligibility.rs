use std::io::Write;
use std::process::{Command, Output, Stdio};

fn count(records: &str, options: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args([
            "count",
            "--annotation",
            "tests/fixtures/genes.gtf",
            "--bam",
            "-",
        ])
        .args(options)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(records.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

fn check(records: &str, options: &[&str], expected: &str) {
    let out = count(records, options);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(out.stdout, expected.as_bytes(), "{options:?}");
}

#[test]
fn distinguish_missing_evidence_from_observed_secondary_hits() {
    let records = "r\t0\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\nr\t256\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII\n";
    check(records, &[], "G1\t0\nG2\t0\n");
    check(records, &["--missing-nh", "include"], "G1\t1\nG2\t1\n");
    check(records, &["--skip-secondary"], "G1\t1\nG2\t0\n");
    check(records, &["--unit", "alignment"], "G1\t1\nG2\t0\n");
    assert!(
        String::from_utf8(count(records, &[]).stderr)
            .unwrap()
            .contains("without complete NH")
    );
}
