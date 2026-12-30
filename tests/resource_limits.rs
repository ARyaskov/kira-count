use std::{fs, path::PathBuf, process::Command};

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("kira-resources-{name}-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[cfg(unix)]
#[test]
fn recursive_collation_keeps_sibling_writers_closed() {
    // Pick one name per hash bucket. Everything enters partition zero.
    // Its first child contains 48 records and splits again while the other
    // 48 children have one writer apiece before the recursive pass.
    fn hash(name: &str) -> u64 {
        name.bytes().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3)
        })
    }
    let mut deep = vec![None; 48];
    let mut siblings = vec![None; 48];
    for i in 0..2_000_000 {
        let name = format!("read{i}");
        let digest = hash(&name);
        if digest & 63 != 0 {
            continue;
        }
        match (digest >> 6) & 63 {
            0 => {
                if let Some(slot) = deep.get_mut(((digest >> 12) & 63) as usize) {
                    *slot = Some(name);
                }
            }
            child => {
                if let Some(slot) = siblings.get_mut(child as usize - 1) {
                    *slot = Some(name);
                }
            }
        }
        if deep.iter().chain(&siblings).all(Option::is_some) {
            break;
        }
    }
    let scratch = Scratch::new("descriptors");
    fs::write(
        scratch.0.join("genes.gtf"),
        "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"G\";\n",
    )
    .unwrap();
    let mut sam = String::from("@SQ\tSN:chr1\tLN:100\n");
    for name in deep.into_iter().chain(siblings) {
        sam.push_str(&format!(
            "{}\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            name.expect("occupied hash bucket"),
        ));
    }
    fs::write(scratch.0.join("reads.sam"), sam).unwrap();
    let result = Command::new("sh")
        .current_dir(&scratch.0)
        .args(["-c", "ulimit -n 80 && exec \"$@\"", "kira-count"])
        .arg(env!("CARGO_BIN_EXE_kira-count"))
        .args([
            "count",
            "--bam",
            "reads.sam",
            "--annotation",
            "genes.gtf",
            "--tmp-dir",
            ".",
            "--memory-limit",
            "16000",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{stderr}");
    assert!(stderr.contains("repartition depth=2"), "{stderr}");
    assert_eq!(result.stdout, b"G\t96\n");
    assert_eq!(fs::read_dir(&scratch.0).unwrap().count(), 2);
}

#[test]
fn byte_budget_allows_large_groups_to_make_progress() {
    let scratch = Scratch::new("batch-budget");
    fs::write(
        scratch.0.join("genes.gtf"),
        concat!(
            "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"G1\";\n",
            "chr1\ts\texon\t21\t30\t.\t+\t.\tgene_id \"G2\";\n",
        ),
    )
    .unwrap();
    let mut sam = String::from("@SQ\tSN:chr1\tLN:100\n");
    for (name, position, records) in [("a", 1, 64), ("b", 1, 64), ("c", 21, 1), ("d", 21, 64)] {
        for _ in 0..records {
            sam.push_str(&format!(
                "{name}\t0\tchr1\t{position}\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n"
            ));
        }
    }
    fs::write(scratch.0.join("reads.sam"), sam).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .current_dir(&scratch.0)
        .args([
            "count",
            "--bam",
            "reads.sam",
            "--annotation",
            "genes.gtf",
            "--tmp-dir",
            ".",
            "--order",
            "name",
            "--memory-limit",
            "16384",
            "--threads",
            "4",
        ])
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    assert_eq!(result.stdout, b"G1\t2\nG2\t2\n");
}

#[test]
fn dense_spool_tiles_preserve_counts_and_preflight_exact_size() {
    let scratch = Scratch::new("dense-spool");
    let mut args = vec![
        "count".to_owned(),
        "--annotation".to_owned(),
        "genes.gtf".to_owned(),
        "--unit".to_owned(),
        "alignment".to_owned(),
        "--tmp-dir".to_owned(),
        "tmp".to_owned(),
        "--memory-limit".to_owned(),
        "400".to_owned(),
    ];
    let mut gtf = String::new();
    for row in 0..21 {
        let start = 1 + row * 5;
        gtf.push_str(&format!(
            "chr1\ts\texon\t{start}\t{}\t.\t+\t.\tgene_id \"G{row:02}\";\n",
            start + 3,
        ));
    }
    fs::write(scratch.0.join("genes.gtf"), gtf).unwrap();
    for sample in 0..5 {
        args.push("--bam".into());
        args.push(format!("s{sample}.sam"));
    }
    let run = |quota| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .current_dir(&scratch.0)
            .args(&args)
            .arg("--max-output-temporary-bytes")
            .arg(quota)
            .output()
            .unwrap()
    };

    // Alignments are still absent. The dense size check must fail first.
    let over = run("839");
    assert!(!over.status.success(), "{over:?}");
    assert!(
        String::from_utf8_lossy(&over.stderr).contains("output spool requires 840 bytes"),
        "{over:?}"
    );
    assert!(over.stdout.is_empty());
    assert_eq!(fs::read_dir(scratch.0.join("tmp")).unwrap().count(), 0);

    let mut expected = String::from("feature\ts0.sam\ts1.sam\ts2.sam\ts3.sam\ts4.sam\n");
    for row in 0..21 {
        expected.push_str(&format!("G{row:02}"));
        for sample in 0..5 {
            expected.push_str(&format!("\t{}", (row + 2 * sample) % 5));
        }
        expected.push('\n');
    }
    for sample in 0..5 {
        let mut sam = String::from("@SQ\tSN:chr1\tLN:110\n");
        for row in 0..21 {
            for read in 0..(row + 2 * sample) % 5 {
                sam.push_str(&format!(
                    "r{row}_{read}\t0\tchr1\t{}\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
                    1 + row * 5
                ));
            }
        }
        fs::write(scratch.0.join(format!("s{sample}.sam")), sam).unwrap();
    }
    let exact = run("840");
    assert!(exact.status.success(), "{exact:?}");
    assert_eq!(exact.stdout, expected.as_bytes());
    assert_eq!(fs::read_dir(scratch.0.join("tmp")).unwrap().count(), 0);
}

#[test]
fn bundle_spool_uses_scratch_directory_and_cleans_up_after_quota_error() {
    let scratch = Scratch::new("coordinate-spool");
    fs::write(
        scratch.0.join("genes.gtf"),
        "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"G\";\n",
    )
    .unwrap();
    fs::write(
        scratch.0.join("reads.sam"),
        concat!(
            "@SQ\tSN:chr1\tLN:100\n",
            "a\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .unwrap();
    let run = |dir, quota| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .current_dir(&scratch.0)
            .args([
                "count",
                "--bam",
                "reads.sam",
                "--annotation",
                "genes.gtf",
                "--unit",
                "alignment",
                "--out-format",
                "mtx-bundle",
                "--output",
                "bundle",
                "--tmp-dir",
                dir,
                "--max-output-temporary-bytes",
                quota,
            ])
            .output()
            .unwrap()
    };
    // Alignment mode does not spill grouping data. This failure therefore
    // exercises acquisition of the bundle's scratch directory.
    let invalid_directory = run("reads.sam", "6");
    assert!(!invalid_directory.status.success(), "{invalid_directory:?}");
    assert!(!scratch.0.join("bundle").exists());

    let over = run("tmp", "5");
    assert!(!over.status.success(), "{over:?}");
    assert!(
        String::from_utf8_lossy(&over.stderr).contains("--max-output-temporary-bytes"),
        "{over:?}"
    );
    assert!(!scratch.0.join("bundle").exists());
    assert_eq!(fs::read_dir(scratch.0.join("tmp")).unwrap().count(), 0);

    let exact = run("tmp", "6");
    assert!(exact.status.success(), "{exact:?}");
    assert!(scratch.0.join("bundle/matrix.mtx.gz").is_file());
    assert_eq!(fs::read_dir(scratch.0.join("tmp")).unwrap().count(), 0);
}
