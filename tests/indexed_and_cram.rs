use std::{fs, io::Cursor, process::Command};

const RECORDS: &str = concat!(
    "a\t0\tchr1\t10\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\tHI:i:1\n",
    "b\t0\tchr1\t60\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\tHI:i:1\n",
);

fn count(dir: &std::path::Path, input: &std::path::Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args(["count", "--bam"])
        .arg(input)
        .arg("--annotation")
        .arg(dir.join("genes.gtf"))
        .args(args)
        .output()
        .unwrap()
}

fn annotation(dir: &std::path::Path) {
    fs::write(
        dir.join("genes.gtf"),
        concat!(
            "chr1\ttest\texon\t1\t40\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ttest\texon\t50\t90\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .unwrap();
}

fn sam(length: usize) -> String {
    format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length}\n{RECORDS}")
}

#[test]
fn indexed_bam_selects_records_through_bai_and_csi() {
    use noodles_sam::alignment::io::Write as _;
    let dir = std::env::temp_dir().join(format!("kira-indexed-bam-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    annotation(&dir);
    // The declared large contig forces noodles to produce CSI.
    for (ln, suffix) in [(1000, "bai"), (600_000_000, "csi")] {
        let path = dir.join(format!("{suffix}.bam"));
        let mut source = noodles_sam::io::Reader::new(Cursor::new(sam(ln)));
        let header = source.read_header().unwrap();
        let mut sink = noodles_bam::io::Writer::new(fs::File::create(&path).unwrap());
        sink.write_header(&header).unwrap();
        let mut record = noodles_sam::alignment::RecordBuf::default();
        while source.read_record_buf(&header, &mut record).unwrap() != 0 {
            sink.write_alignment_record(&header, &record).unwrap();
        }
        sink.try_finish().unwrap();
        drop(sink);
        let index_path = path.with_added_extension(suffix);
        match noodles_bam::fs::index(&path).unwrap() {
            noodles_bam::Index::Bai(index) if suffix == "bai" => {
                noodles_bam::bai::fs::write(&index_path, &index).unwrap()
            }
            noodles_bam::Index::Csi(index) if suffix == "csi" => {
                noodles_csi::fs::write(&index_path, &index).unwrap()
            }
            other => panic!("unexpected index type: {other:?}"),
        }
        let out = count(
            &dir,
            &path,
            &["--region", "chr1:11-11", "--unit", "alignment"],
        );
        assert!(out.status.success(), "{out:?}");
        // The region intersects the read even though it started outside it.
        assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t1\nB\t0\n");
        let out = count(
            &dir,
            &path,
            &[
                "--region",
                "chr1:60-63",
                "--unit",
                "alignment",
                "--multimapping",
                "fractional",
            ],
        );
        assert!(out.status.success(), "{out:?}");
        assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t0\nB\t0.5\n");
        let out = count(
            &dir,
            &path,
            &["--region", "chr1:40-49", "--unit", "alignment"],
        );
        assert!(out.status.success(), "{out:?}");
        assert_eq!(String::from_utf8(out.stdout).unwrap(), "A\t0\nB\t0\n");
        assert!(
            !count(&dir, &path, &["--region", "unknown", "--unit", "alignment"])
                .status
                .success()
        );
        assert!(
            !count(&dir, &path, &["--region", "chr1:11-11"])
                .status
                .success()
        );
        fs::remove_file(index_path).unwrap();
        assert!(
            !count(
                &dir,
                &path,
                &["--region", "chr1:11-11", "--unit", "alignment"]
            )
            .status
            .success()
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[cfg(feature = "hts")]
#[test]
fn reference_backed_cram_retains_counting_fields() {
    let dir = std::env::temp_dir().join(format!("kira-cram-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    annotation(&dir);
    let reference = dir.join("ref.fa");
    fs::write(&reference, format!(">chr1\n{}\n", "A".repeat(1000))).unwrap();
    let source_path = dir.join("reads.sam");
    fs::write(&source_path, sam(1000)).unwrap();
    let cram = dir.join("reads.cram");
    let with_digest = sam(1000).replace(
        "@SQ\tSN:chr1\tLN:1000\n",
        "@SQ\tSN:chr1\tLN:1000\tM5:7644672d049290f0390d9c993c7d343d\n",
    );
    let mut source = noodles_sam::io::Reader::new(Cursor::new(with_digest));
    let header = source.read_header().unwrap();
    let mut writer = kira_bam::BamWriter::create_with_reference(
        Some(&cram),
        header.clone(),
        kira_bam::types::OutputFormat::Cram,
        Some(&reference),
    )
    .unwrap();
    writer.write_header().unwrap();
    let mut record = noodles_sam::alignment::RecordBuf::default();
    while source.read_record_buf(&header, &mut record).unwrap() != 0 {
        writer.write_record_buf(&record).unwrap();
    }
    writer.finish().unwrap();

    let mut options = vec!["--unit", "alignment", "--multimapping", "fractional"];
    let expected = count(&dir, &source_path, &options);
    options.extend(["--reference", reference.to_str().unwrap()]);
    let actual = count(&dir, &cram, &options);
    assert!(
        expected.status.success() && actual.status.success(),
        "{expected:?} {actual:?}"
    );
    assert_eq!(expected.stdout, b"A\t1\nB\t0.5\n");
    assert_eq!(actual.stdout, expected.stdout);
    #[cfg(feature = "kref")]
    {
        use kira_reference::{BuildOptions, ReferenceBuilder};

        for (file, base, matches) in [("ref.kref", "A", true), ("wrong.kref", "C", false)] {
            let kref = dir.join(file);
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            let sequence = format!(">chr1\n{}\n", base.repeat(1000));
            builder.add_fasta(Cursor::new(sequence)).unwrap();
            builder.finish(&kref).unwrap();
            let mut options = options[..options.len() - 2].to_vec();
            options.extend(["--reference", kref.to_str().unwrap()]);
            let result = count(&dir, &cram, &options);
            if matches {
                assert!(result.status.success(), "{result:?}");
                assert_eq!(result.stdout, expected.stdout);
            } else {
                assert!(!result.status.success(), "{result:?}");
                assert!(String::from_utf8_lossy(&result.stderr).contains("checksum"));
            }

            // Keep the CRAM decoding FASTA fixed and compare its dictionary
            // separately against the KREF used for the annotation.
            let annotation = dir.join(format!("annotation-{file}"));
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            builder
                .add_annotation(
                    std::io::BufReader::new(fs::File::open(dir.join("genes.gtf")).unwrap()),
                    kira_reference::annotation::Format::Gtf,
                )
                .unwrap();
            let sequence = format!(">chr1\n{}\n", base.repeat(1000));
            builder.add_fasta(Cursor::new(sequence)).unwrap();
            builder.finish(&annotation).unwrap();
            let result = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                .args(["count", "--bam"])
                .arg(&cram)
                .arg("--reference")
                .arg(&reference)
                .arg("--annotation")
                .arg(&annotation)
                .args([
                    "--unit",
                    "alignment",
                    "--multimapping",
                    "fractional",
                    "--strict-reference",
                ])
                .output()
                .unwrap();
            assert_eq!(result.status.success(), matches, "{result:?}");
            if matches {
                assert_eq!(result.stdout, expected.stdout);
            } else {
                let stderr = String::from_utf8_lossy(&result.stderr);
                assert!(
                    stderr.contains("disagrees with KREF annotation M5"),
                    "{stderr}"
                );
                assert!(result.stdout.is_empty(), "{result:?}");
            }
        }
    }

    fs::remove_dir_all(dir).unwrap();
}

#[cfg(not(feature = "hts"))]
#[test]
fn reference_option_without_hts_has_an_explicit_error() {
    let dir = std::env::temp_dir().join(format!("kira-no-hts-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    annotation(&dir);
    let cram = dir.join("reads.cram");
    fs::write(&cram, b"CRAM").unwrap();
    let reference = dir.join("ref.fa");
    fs::write(&reference, ">chr1\nAAAA\n").unwrap();
    let out = count(&dir, &cram, &["--reference", reference.to_str().unwrap()]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8(out.stderr)
            .unwrap()
            .contains("requires the hts Cargo feature")
    );
    fs::remove_dir_all(dir).unwrap();
}

#[cfg(feature = "hts")]
#[test]
fn pbmc_cram_resolves_complete_star_solo_hits() {
    let input = std::path::Path::new("tests/fixtures/pbmc_transcript");
    let dir = std::env::temp_dir().join(format!("kira-pbmc-cram-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::copy(input.join("windows.gtf"), dir.join("genes.gtf")).unwrap();
    let cram = input.join("windows.cram");
    // The CRAM reader may create a FASTA index next to the reference.
    let fasta = dir.join("windows.fa");
    fs::copy(input.join("windows.fa"), &fasta).unwrap();
    let verify = |reference: &std::path::Path| {
        let mut args = vec![
            "--unit",
            "read",
            "--stranded",
            "forward",
            "--annotation-policy",
            "transcript",
            "--reference",
            reference.to_str().unwrap(),
        ];
        let filtered = count(&dir, &cram, &args);
        assert!(filtered.status.success(), "{filtered:?}");
        assert_eq!(filtered.stdout, b"ENSG00000160223\t0\nENSG00000232010\t0\n");

        args.push("--resolve-gene-hits");
        let resolved = count(&dir, &cram, &args);
        assert!(resolved.status.success(), "{resolved:?}");
        assert_eq!(resolved.stdout, b"ENSG00000160223\t1\nENSG00000232010\t1\n");
    };
    verify(&fasta);
    #[cfg(feature = "kref")]
    {
        use kira_reference::{BuildOptions, ReferenceBuilder};
        let kref = dir.join("windows.kref");
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder
            .add_fasta(Cursor::new(fs::read(fasta).unwrap()))
            .unwrap();
        builder.finish(&kref).unwrap();
        verify(&kref);
    }
    fs::remove_dir_all(dir).unwrap();
}
