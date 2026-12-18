use std::io::Write;
use std::process::{Command, Stdio};

#[test]
fn counts_full_and_partial_batches_at_multiple_thread_counts() {
    let dir = std::env::temp_dir().join(format!("kira-batches-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let annotation = dir.join("genes.gtf");
    std::fs::write(
        &annotation,
        "chr1\ts\texon\t101\t500\t.\t+\t.\tgene_id \"A\";\n",
    )
    .unwrap();
    let mut sam = String::from("@SQ\tSN:chr1\tLN:1000\n");
    for i in 0..513 {
        sam.push_str(&format!(
            "r{i}\t0\tchr1\t101\t30\t4M\t*\t0\t0\tACGT\tIIII\tNH:i:1\n"
        ));
    }
    for threads in ["1", "4"] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args([
                "--threads",
                threads,
                "count",
                "--unit",
                "alignment",
                "--bam",
                "-",
                "--annotation",
                annotation.to_str().unwrap(),
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(sam.as_bytes())
            .unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success());
        assert_eq!(String::from_utf8(output.stdout).unwrap(), "A\t513\n");
    }
    std::fs::remove_dir_all(dir).unwrap();
}
