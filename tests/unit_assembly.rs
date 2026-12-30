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

#[test]
fn anonymous_picks_are_independent_and_stable_before_dispatch() {
    let dir = std::env::temp_dir().join(format!("kira-random-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("anonymous.sam");
    let gtf = dir.join("overlap.gtf");
    fs::write(&gtf,"chr1\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"A\";\nchr1\ttest\texon\t1\t50\t.\t+\t.\tgene_id \"B\";\n").unwrap();
    fs::write(
        &sam,
        format!(
            "@SQ\tSN:chr1\tLN:100\n{}",
            "*\t0\tchr1\t10\t30\t4M\t*\t0\t0\tAAAA\tIIII\n".repeat(1000)
        ),
    )
    .unwrap();
    let mut outputs = vec![];
    for (threads, order, unit) in [
        ("1", "name", "read"),
        ("4", "unsorted", "fragment"),
        ("4", "pos", "alignment"),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args([
                "count",
                "--assignment",
                "random",
                "--threads",
                threads,
                "--unit",
                unit,
                "--order",
                order,
                "--seed",
                "17",
                "--bam",
            ])
            .arg(&sam)
            .arg("--annotation")
            .arg(&gtf)
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        let values: Vec<usize> = String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .map(|line| line.split_once('\t').unwrap().1.parse().unwrap())
            .collect();
        assert_eq!(values.iter().sum::<usize>(), 1000);
        assert!((400..600).contains(&values[0]));
        outputs.push(values);
    }
    assert!(outputs.windows(2).all(|x| x[0] == x[1]));
    fs::remove_dir_all(dir).unwrap();
}
