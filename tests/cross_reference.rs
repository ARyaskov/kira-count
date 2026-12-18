use std::{fs, process::Command};

#[test]
fn paired_intersection_reduces_across_references() {
    let dir = std::env::temp_dir().join(format!("kira-intersection-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"A\";\n",
            "chr2\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n@SQ\tSN:chr3\tLN:1000\n",
            "r\t65\tchr1\t10\t30\t4M\tchr2\t10\t0\tAAAA\tIIII\tNH:i:1\n",
            "r\t129\tchr2\t10\t30\t4M\tchr1\t10\t0\tAAAA\tIIII\tNH:i:1\n",
            "s\t65\tchr1\t10\t30\t4M\tchr3\t10\t0\tAAAA\tIIII\tNH:i:1\n",
            "s\t129\tchr3\t10\t30\t4M\tchr1\t10\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    for (mode, feature, empty, ambiguous) in [
        ("union", 1, 0, 1),
        ("intersection-strict", 0, 2, 0),
        ("intersection-nonempty", 1, 1, 0),
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["htseq", "-s", "no", "-m", mode])
            .arg(&sam)
            .arg(&gtf)
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        let body = String::from_utf8(out.stdout).unwrap();
        assert!(body.contains(&format!("A\t{feature}\n")), "{body}");
        assert!(body.contains(&format!("__no_feature\t{empty}\n")), "{body}");
        assert!(
            body.contains(&format!("__ambiguous\t{ambiguous}\n")),
            "{body}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}
