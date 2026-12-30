use std::fs;
use std::path::PathBuf;
use std::process::Command;

use noodles_sam::alignment::io::Write as _;

const HEADER: &str = "@SQ\tSN:c\tLN:100\tTP:circular\n";

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path =
            std::env::temp_dir().join(format!("kira-invalid-geometry-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn malformed_alignment_stops_all_counting_profiles_and_preserves_output() {
    let temp = TempDir::new();
    let sam = temp.0.join("reads.sam");
    let bam = temp.0.join("reads.bam");
    let annotation = temp.0.join("genes.gtf");
    let saved = temp.0.join("output.tsv");
    fs::write(&annotation, "c\ts\texon\t1\t10\t.\t+\t.\tgene_id \"g\";\n").unwrap();
    let records = format!(
        "{HEADER}early\t0\tc\t3\t60\t2M\t*\t0\t0\tAA\t*\tNH:i:1\nlate\t0\tc\t101\t60\t2M\t*\t0\t0\tAA\t*\tNH:i:1\n"
    );
    fs::write(&sam, &records).unwrap();
    {
        let mut reader = noodles_sam::io::Reader::new(records.as_bytes());
        let header = reader.read_header().unwrap();
        let mut writer = noodles_bam::io::Writer::new(fs::File::create(&bam).unwrap());
        writer.write_header(&header).unwrap();
        let mut record = noodles_sam::alignment::RecordBuf::default();
        while reader.read_record_buf(&header, &mut record).unwrap() != 0 {
            writer.write_alignment_record(&header, &record).unwrap();
        }
        writer.try_finish().unwrap();
    }
    let binary = env!("CARGO_BIN_EXE_kira-count");
    let annotation = annotation.to_str().unwrap();
    let saved = saved.to_str().unwrap();

    for input in [&sam, &bam] {
        let input = input.to_str().unwrap();
        for args in [
            vec![
                "count",
                "--bam",
                input,
                "--annotation",
                annotation,
                "--unit",
                "alignment",
            ],
            vec![
                "count",
                "--bam",
                input,
                "--annotation",
                annotation,
                "--min-overlap",
                "2",
            ],
            vec!["htseq", "-s", "no", input, annotation],
            vec!["featurecounts", "-a", annotation, "-o", saved, input],
        ] {
            fs::write(saved, "previous\n").unwrap();
            let output = Command::new(binary).args(&args).output().unwrap();
            assert!(
                !output.status.success() && output.stdout.is_empty(),
                "{args:?} {output:?}"
            );
            let diagnostic = String::from_utf8_lossy(&output.stderr);
            assert!(
                diagnostic.contains("late")
                    && diagnostic.contains("outside circular reference length 100"),
                "{args:?} {diagnostic}"
            );
            assert_eq!(fs::read_to_string(saved).unwrap(), "previous\n");
            assert!(!temp.0.join("output.tsv.summary").exists());
        }
    }
}

#[test]
fn merged_diagnostics_keep_a_bounded_number_of_examples() {
    use kira_count::counting::Stats;

    let left = Stats {
        warnings: (0..16).map(|i| format!("left {i}")).collect(),
        ..Stats::default()
    };
    let right = Stats {
        warnings: (0..16).map(|i| format!("right {i}")).collect(),
        warnings_omitted: 100,
        ..Stats::default()
    };
    let mut merged = Stats::default();
    merged.merge(&left);
    merged.merge(&right);
    assert_eq!(merged.warnings, left.warnings);
    assert_eq!(merged.warnings_omitted, 116);
}
