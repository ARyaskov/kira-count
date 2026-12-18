use std::{fs, process::Command};

#[test]
fn ambiguous_but_scored_units_are_assigned() {
    let dir = std::env::temp_dir().join(format!("kira-assignment-summary-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "r\t0\tchr1\t10\t30\t4M\t*\t0\t0\tAAAA\tIIII\n",
            "s\t1024\tchr1\t10\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args(["run", "--bam"])
        .arg(&sam)
        .arg("--annotation")
        .arg(&gtf)
        .args(["--nonunique", "fraction", "--skip-duplicate", "--out-dir"])
        .arg(&dir)
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let summary: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["assigned"], 1);
    assert_eq!(summary["unassigned"], 1);
    assert_eq!(summary["filtered"], 1);
    assert_eq!(summary["ambiguous"], 1);
    assert_eq!(summary["missing_nh"], 1);
    assert_eq!(summary["assigned_weight"], 1);
    assert_eq!(summary["rounding_loss_upper_bound"], 0);
    assert_eq!(
        fs::read_to_string(dir.join("counts.tsv")).unwrap(),
        "A\t0.5\nB\t0.5\n"
    );
    fs::remove_dir_all(dir).unwrap();
}
