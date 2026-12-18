use std::{fs, process::Command};

#[test]
fn featurecounts_weights_loci_and_reports_whole_pair_filtering() {
    let dir =
        std::env::temp_dir().join(format!("kira-featurecounts-options-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    let table = dir.join("counts.tsv");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ttest\texon\t101\t150\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "r\t99\tchr1\t10\t30\t4M\t=\t30\t24\tAAAA\tIIII\tNH:i:2\tHI:i:1\n",
            "r\t147\tchr1\t30\t0\t4M\t=\t10\t-24\tAAAA\tIIII\tNH:i:2\tHI:i:1\n",
            "r\t355\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:2\tHI:i:2\n",
            "r\t403\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:2\tHI:i:2\n",
            "s\t1123\tchr1\t10\t30\t4M\t=\t30\t24\tAAAA\tIIII\tNH:i:1\n",
            "s\t147\tchr1\t30\t30\t4M\t=\t10\t-24\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    let run = |options: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["featurecounts", "-p", "--countReadPairs", "-a"])
            .arg(&gtf)
            .arg("-o")
            .arg(&table)
            .args(options)
            .arg(&sam)
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        (
            fs::read_to_string(&table).unwrap(),
            fs::read_to_string(dir.join("counts.tsv.summary")).unwrap(),
        )
    };
    let (counts, summary) = run(&["-M", "--fraction", "-Q", "10", "--ignoreDup"]);
    assert!(
        counts
            .lines()
            .any(|line| line.starts_with("A\t") && line.ends_with("\t0.5")),
        "{counts}"
    );
    assert!(
        counts
            .lines()
            .any(|line| line.starts_with("B\t") && line.ends_with("\t0.5")),
        "{counts}"
    );
    assert!(summary.contains("Unassigned_Duplicate\t1\n"), "{summary}");
    let (_, summary) = run(&["-M", "--primary", "--ignoreDup"]);
    assert!(summary.contains("Unassigned_Secondary\t1\n"), "{summary}");
    let (_, summary) = run(&["-M", "-P", "-d", "30", "-D", "100"]);
    assert!(
        summary.contains("Unassigned_FragmentLength\t3\n"),
        "{summary}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn feature_fraction_is_checked_per_exon_before_grouping() {
    let dir = std::env::temp_dir().join(format!("kira-exons-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let input = dir.join("junction.sam");
    let output = dir.join("counts.tsv");
    fs::write(
        &input,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4000\n",
            "one\t0\tchr1\t101\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n",
            "split\t0\tchr1\t296\t60\t5M200N5M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n"
        ),
    )
    .unwrap();
    // G1 has two 200-base exons. Both reads cover ten bases of the gene,
    // but only the first reaches four percent of an individual exon.
    let result = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args([
            "featurecounts",
            "--fracOverlapFeature",
            "0.04",
            "-a",
            "tests/fixtures/genes.gtf",
            "-o",
        ])
        .arg(&output)
        .arg(input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    let counts = fs::read_to_string(output).unwrap();
    assert!(
        counts
            .lines()
            .any(|row| row.starts_with("G1\t") && row.ends_with("\t1"))
    );
    let summary = fs::read_to_string(dir.join("counts.tsv.summary")).unwrap();
    assert!(summary.contains("Unassigned_NoFeatures\t1\n"), "{summary}");
    fs::remove_dir_all(dir).unwrap();
}
