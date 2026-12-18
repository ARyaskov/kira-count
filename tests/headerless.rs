use std::io::Write;
use std::process::{Command, Stdio};

#[test]
fn headerless_sam_stdin_uses_the_annotation_dictionary() {
    for prefix in ["", "@SQ\tSN:other\tLN:500\n@SQ\tSN:chr1\tLN:4000\n"] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args([
                "count",
                "--annotation",
                "tests/fixtures/genes.gtf",
                "--bam",
                "-",
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let sam = format!("{prefix}one\t0\tchr1\t101\t30\t4M\t*\t0\t0\tACGT\tIIII\tNH:i:1\n");
        child
            .stdin
            .take()
            .unwrap()
            .write_all(sam.as_bytes())
            .unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success(), "{output:?}");
        assert_eq!(output.stdout, b"G1\t1\nG2\t0\n");
    }
}
