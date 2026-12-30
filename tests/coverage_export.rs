use std::{fs, process::Command};

#[test]
fn bulk_export_requires_a_whole_input_and_the_selected_dictionary() {
    let dir = std::env::temp_dir().join(format!("kira-coverage-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        "a\ts\texon\t1\t10\t.\t+\t.\tgene_id \"A\";\nb\ts\texon\t1\t10\t.\t+\t.\tgene_id \"B\";\n",
    )
    .unwrap();
    let sam = dir.join("reads.sam");
    let bundle = dir.join("bundle");
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args([
                "count",
                "--unit",
                "alignment",
                "--out-format",
                "mtx-bundle",
                "--output",
            ])
            .arg(&bundle)
            .arg("--bam")
            .arg(&sam)
            .arg("--annotation")
            .arg(&gtf)
            .args(extra)
            .output()
            .unwrap()
    };
    fs::write(&sam, "@SQ\tSN:a\tLN:100\n").unwrap();
    for extra in [&["--region", "a:1-10"][..], &[]] {
        let out = run(extra);
        assert!(!out.status.success() && !bundle.exists());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("complete coverage"),
            "{out:?}"
        );
    }
    fs::write(&sam, "@SQ\tSN:b\tLN:100\n@SQ\tSN:a\tLN:100\n").unwrap();
    assert!(run(&[]).status.success());
    fs::remove_dir_all(dir).unwrap();
}
