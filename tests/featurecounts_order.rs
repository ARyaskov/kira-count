use std::{fs, process::Command};

#[test]
fn competing_featurecounts_filters_follow_summary_precedence() {
    let dir = std::env::temp_dir().join(format!("kira-fc-order-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    let table = dir.join("counts.tsv");
    fs::write(&gtf, "chr1\ttest\texon\t1\t200\t.\t+\t.\tgene_id \"A\";\n").unwrap();

    let cases = [
        (
            "duplicate and mapping quality",
            "r\t1123\tchr1\t10\t0\t4M\t=\t30\t24\tAAAA\tIIII\tNH:i:1\n\
             r\t1171\tchr1\t30\t0\t4M\t=\t10\t-24\tAAAA\tIIII\tNH:i:1\n",
            vec!["-Q", "10", "--ignoreDup"],
            "Unassigned_Duplicate",
        ),
        (
            "duplicate and fragment length",
            "r\t1123\tchr1\t10\t30\t4M\t=\t30\t24\tAAAA\tIIII\tNH:i:1\n\
             r\t1171\tchr1\t30\t30\t4M\t=\t10\t-24\tAAAA\tIIII\tNH:i:1\n",
            vec!["-B", "-P", "-d", "30", "-D", "100", "--ignoreDup"],
            "Unassigned_FragmentLength",
        ),
        (
            "chimera and fragment length",
            "r\t99\tchr1\t10\t30\t4M\tchr2\t30\t24\tAAAA\tIIII\tNH:i:1\n\
             r\t147\tchr2\t30\t30\t4M\tchr1\t10\t-24\tAAAA\tIIII\tNH:i:1\n",
            vec!["-C", "-B", "-P", "-d", "30", "-D", "100"],
            "Unassigned_Chimera",
        ),
        (
            "secondary and mapping quality",
            "r\t355\tchr1\t10\t0\t4M\t=\t30\t24\tAAAA\tIIII\tNH:i:1\n\
             r\t403\tchr1\t30\t0\t4M\t=\t10\t-24\tAAAA\tIIII\tNH:i:1\n",
            vec!["--primary", "-Q", "10"],
            "Unassigned_Secondary",
        ),
    ];
    for (name, records, options, expected) in cases {
        fs::write(
            &sam,
            format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n{records}"),
        )
        .unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["featurecounts", "-p", "--countReadPairs", "-a"])
            .arg(&gtf)
            .arg("-o")
            .arg(&table)
            .args(options)
            .arg(&sam)
            .output()
            .unwrap();
        assert!(out.status.success(), "{name}: {out:?}");
        let summary = fs::read_to_string(dir.join("counts.tsv.summary")).unwrap();
        for line in summary.lines().skip(1) {
            let (category, value) = line.split_once('\t').unwrap();
            let expected_value = if category == expected { "1" } else { "0" };
            assert_eq!(value, expected_value, "{name}, {category}: {summary}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
