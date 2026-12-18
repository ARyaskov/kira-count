use std::fs;
use std::process::Command;

#[test]
fn read_group_mate_end_and_missing_names_are_distinct() {
    let dir = std::env::temp_dir().join(format!("kira-unit-assembly-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    let gtf = dir.join("genes.gtf");
    fs::write(&gtf, "chr1\ttest\texon\t1\t500\t.\t+\t.\tgene_id \"G\";\n").unwrap();
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:A\n@RG\tID:B\n",
            "same\t99\tchr1\t10\t30\t4M\t=\t20\t14\tAAAA\tIIII\tNH:i:1\tRG:Z:A\tHI:i:1\n",
            "same\t147\tchr1\t20\t30\t4M\t=\t10\t-14\tAAAA\tIIII\tNH:i:1\tRG:Z:A\tHI:i:1\n",
            "same\t0\tchr1\t30\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\tRG:Z:B\n",
            "*\t0\tchr1\t40\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "*\t0\tchr1\t50\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n"
        ),
    )
    .unwrap();
    for order in ["name", "unsorted"] {
        for (unit, expected) in [
            ("fragment", "G\t4\n"),
            ("read", "G\t5\n"),
            ("alignment", "G\t5\n"),
        ] {
            let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                .args(["count", "--bam"])
                .arg(&sam)
                .arg("--annotation")
                .arg(&gtf)
                .args(["--unit", unit, "--order", order])
                .output()
                .unwrap();
            assert!(out.status.success(), "{:?}", out);
            assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
