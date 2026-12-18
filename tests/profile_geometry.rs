use std::{fs, process::Command};

#[test]
fn profile_modes_share_identical_unambiguous_geometry() {
    let dir = std::env::temp_dir().join(format!("kira-profile-geometry-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t1\t10\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ttest\texon\t21\t30\t.\t+\t.\tgene_id \"A\";\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "r\t0\tchr1\t7\t30\t4M10N4M\t*\t0\t0\tAAAAAAAA\tIIIIIIII\tNH:i:1\n",
            "s\t0\tchr1\t13\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    for mode in ["union", "intersection-strict", "intersection-nonempty"] {
        let native = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["count", "--bam"])
            .arg(&sam)
            .arg("--annotation")
            .arg(&gtf)
            .args(["--unit", "alignment", "--mode", mode])
            .output()
            .unwrap();
        let htseq = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["htseq", "-s", "no", "-m", mode])
            .arg(&sam)
            .arg(&gtf)
            .output()
            .unwrap();
        assert!(
            native.status.success() && htseq.status.success(),
            "{native:?} {htseq:?}"
        );
        assert_eq!(String::from_utf8(native.stdout).unwrap(), "A\t1\n");
        assert!(
            String::from_utf8(htseq.stdout)
                .unwrap()
                .starts_with("A\t1\n__no_feature\t1\n")
        );
    }
    fs::remove_dir_all(dir).unwrap();
}
