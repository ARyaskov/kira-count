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
