use std::{fs, process::Command};

#[test]
fn fully_overlapping_mates_pass_independent_query_fraction() {
    let dir = std::env::temp_dir().join(format!("kira-overlap-fraction-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    fs::write(&gtf, "chr1\ttest\texon\t1\t20\t.\t+\t.\tgene_id \"A\";\n").unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "r\t99\tchr1\t10\t30\t4M\t=\t10\t4\tAAAA\tIIII\tNH:i:1\n",
            "r\t147\tchr1\t10\t30\t4M\t=\t10\t-4\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    let run = |options: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["count", "--bam"])
            .arg(&sam)
            .arg("--annotation")
            .arg(&gtf)
            .args(options)
            .output()
            .unwrap()
    };
    let out = run(&["--frac-overlap", "0.75"]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t1\n");
    let out = run(&["--frac-overlap", "0.75", "--frac-overlap-feature", "0.5"]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t0\n");
    fs::remove_dir_all(dir).unwrap();
}
