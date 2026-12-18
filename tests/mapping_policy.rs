use std::{fs, process::Command};

#[test]
fn independent_mapping_and_assignment_weights() {
    let dir = std::env::temp_dir().join(format!("kira-mapping-policy-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t1\t90\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ttest\texon\t101\t190\t.\t+\t.\tgene_id \"B\";\n",
            "chr1\ttest\texon\t101\t190\t.\t+\t.\tgene_id \"C\";\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "r\t0\tchr1\t10\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\tHI:i:1\n",
            "r\t256\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\tHI:i:2\n",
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
    for policy in ["fractional", "loci"] {
        let out = run(&["--multimapping", policy, "--assignment", "fractional"]);
        assert!(out.status.success(), "{out:?}");
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            "A\t0.5\nB\t0.25\nC\t0.25\n"
        );
    }
    let out = run(&["--multimapping", "all", "--assignment", "none"]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t1\nB\t0\nC\t0\n");
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t10\t30\t4M\t*\t0\t0\tAAAA\tIIII\n",
    )
    .unwrap();
    let out = run(&["--unit", "alignment", "--missing-nh", "error"]);
    assert!(!out.status.success());
    let out = run(&["--unit", "alignment", "--missing-nh", "exclude"]);
    assert!(out.status.success());
    assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t0\nB\t0\nC\t0\n");
    fs::remove_dir_all(dir).unwrap();
}
