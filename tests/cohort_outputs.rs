use std::{fs, io::Read, path::PathBuf, process::Command};

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("kira-cohort-{name}-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn invoke(args: &[&str]) -> Vec<u8> {
    let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args(args)
        .output()
        .unwrap();
    assert!(out.status.success(), "{args:?}: {out:?}");
    out.stdout
}

fn decode_gzip(bytes: &[u8]) -> String {
    let mut out = String::new();
    flate2::read::GzDecoder::new(bytes)
        .read_to_string(&mut out)
        .unwrap();
    out
}

#[test]
fn all_cohort_formats_preserve_named_values() {
    let temp = TempDir::new("formats");
    let path = &temp.0;
    // Annotation order differs from label order. C has no coverage in the
    // first sample and a different value in the second.
    fs::write(
        path.join("genes.gtf"),
        concat!(
            "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"B\";\n",
            "chr1\ts\texon\t11\t20\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ts\texon\t21\t30\t.\t+\t.\tgene_id \"C\";\n",
        ),
    )
    .unwrap();
    fs::write(
        path.join("z.sam"),
        concat!(
            "@SQ\tSN:chr1\tLN:100\n",
            "a\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "b\t0\tchr1\t11\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "c\t0\tchr1\t11\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    fs::write(
        path.join("a.sam"),
        concat!(
            "@SQ\tSN:chr1\tLN:100\n",
            "d\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\n",
            "e\t0\tchr1\t21\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "f\t0\tchr1\t21\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "g\t0\tchr1\t21\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    let absolute = |name| path.join(name).display().to_string();
    let (z, a, gtf) = (absolute("z.sam"), absolute("a.sam"), absolute("genes.gtf"));
    let scratch = absolute("scratch");
    let flags = [
        "--threads",
        "1",
        "--tmp-dir",
        &scratch,
        "--memory-limit",
        "4096",
    ];
    let inputs = [
        "--unit",
        "alignment",
        "--annotation",
        &gtf,
        "--bam",
        &z,
        "--bam",
        &a,
    ];
    let native = |format| {
        invoke(
            &[
                flags.as_slice(),
                &[
                    "count",
                    "--out-format",
                    format,
                    "--multimapping",
                    "fractional",
                ],
                &inputs,
            ]
            .concat(),
        )
    };
    let tsv = format!("feature\t{z}\t{a}\nA\t2\t0\nB\t1\t0.5\nC\t0\t3\n");
    let csv = format!("feature,{z},{a}\nA,2,0\nB,1,0.5\nC,0,3\n");
    assert_eq!(native("tsv"), tsv.as_bytes());
    assert_eq!(native("csv"), csv.as_bytes());
    assert_eq!(decode_gzip(&native("tsv.gz")), tsv);
    let matrix = concat!(
        "%%MatrixMarket matrix coordinate real general\n3 2 4\n",
        "1 1 2\n2 1 1\n2 2 0.5\n3 2 3\n",
    );
    assert_eq!(native("mtx"), matrix.as_bytes());
    assert_eq!(decode_gzip(&native("mtx.gz")), matrix);

    let run = absolute("run");
    invoke(
        &[
            flags.as_slice(),
            &["run", "--out-dir", &run, "--multimapping", "fractional"],
            &inputs,
        ]
        .concat(),
    );
    assert_eq!(
        fs::read(PathBuf::from(&run).join("counts.tsv")).unwrap(),
        tsv.as_bytes()
    );
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(PathBuf::from(run).join("summary.json")).unwrap())
            .unwrap();
    assert_eq!(summary["assigned_weight"], 6.5);
    assert_eq!(summary["samples"][0]["sample"], z);
    assert_eq!(summary["samples"][1]["sample"], a);

    let htseq = invoke(
        &[
            flags.as_slice(),
            &["htseq", "-s", "no", "--nonunique", "fraction", &z, &a, &gtf],
        ]
        .concat(),
    );
    assert!(htseq.starts_with(b"A\t2\t0\nB\t1\t1\nC\t0\t3\n"));
    assert!(htseq.ends_with(b"__alignment_not_unique\t0\t1\n"));

    let fc = absolute("counts.txt");
    invoke(
        &[
            flags.as_slice(),
            &[
                "featurecounts",
                "-M",
                "--fraction",
                "-a",
                &gtf,
                "-o",
                &fc,
                &z,
                &a,
            ],
        ]
        .concat(),
    );
    let counts = fs::read_to_string(&fc).unwrap();
    assert_eq!(
        counts.lines().skip(1).collect::<Vec<_>>(),
        [
            &format!("Geneid\tChr\tStart\tEnd\tStrand\tLength\t{z}\t{a}"),
            "A\tchr1\t11\t20\t+\t10\t2\t0",
            "B\tchr1\t1\t10\t+\t10\t1\t0.5",
            "C\tchr1\t21\t30\t+\t10\t0\t3",
        ],
    );
    assert!(
        fs::read_to_string(format!("{fc}.summary"))
            .unwrap()
            .contains("Assigned\t3\t4\n")
    );
    assert!(fs::read_dir(scratch).unwrap().next().is_none());
}

#[test]
fn failing_late_input_cleans_the_spool_and_preserves_existing_output() {
    let temp = TempDir::new("failure");
    let path = &temp.0;
    let output = path.join("counts.tsv");
    let scratch = path.join("scratch");
    fs::write(&output, "previous result\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .arg("--tmp-dir")
        .arg(&scratch)
        .args([
            "count",
            "--unit",
            "alignment",
            "--annotation",
            "tests/fixtures/genes.gtf",
            "--bam",
            "tests/fixtures/reads.sam",
            "--bam",
        ])
        .arg(path.join("missing.sam"))
        .arg("--output")
        .arg(&output)
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert_eq!(fs::read_to_string(output).unwrap(), "previous result\n");
    assert!(fs::read_dir(scratch).unwrap().next().is_none());
}
