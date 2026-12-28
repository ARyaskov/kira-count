#![cfg(feature = "kref")]

use kira_reference::{BuildOptions, ReferenceBuilder, annotation::Format};
use std::{fs, process::Command};

#[test]
fn count_kref_matches_saf_and_does_not_count_introns() {
    let root = std::env::temp_dir().join(format!("kira-count-kref-{}", std::process::id()));
    fs::create_dir(&root).unwrap();
    struct Cleanup(std::path::PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }
    let _cleanup = Cleanup(root.clone());
    let kref = root.join("genes.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            &b"x\t0\t12\tgene1\t0\t+\t0\t0\t0\t2\t3,3\t0,9\n"[..],
            Format::Bed,
        )
        .unwrap();
    builder.finish(&kref).unwrap();
    let saf = root.join("genes.saf");
    fs::write(
        &saf,
        "GeneID\tChr\tStart\tEnd\tStrand\ngene1\tx\t1\t3\t+\ngene1\tx\t10\t12\t+\n",
    )
    .unwrap();
    let sam = root.join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:12\n",
            "exon\t0\tx\t1\t60\t3M\t*\t0\t0\tCCC\tIII\n",
            "intron\t0\tx\t5\t60\t3M\t*\t0\t0\tAAA\tIII\n",
        ),
    )
    .unwrap();
    let count = |annotation: &std::path::Path| {
        let output = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .arg("count")
            .arg("--bam")
            .arg(&sam)
            .arg("--annotation")
            .arg(annotation)
            .args([
                "--group-by",
                "Name",
                "--feature-type",
                "region",
                "--unit",
                "alignment",
                "--out-format",
                "tsv",
            ])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        output.stdout
    };
    assert_eq!(count(&kref), b"gene1\t1\n");
    assert_eq!(count(&saf), b"gene1\t1\n");
}
