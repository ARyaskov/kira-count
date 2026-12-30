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

struct TestDirectory(std::path::PathBuf);

impl TestDirectory {
    fn new(label: &str) -> Self {
        let path = std::env::temp_dir().join(format!("kira-count-{label}-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for TestDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn count_checks_kref_sequence_identities_in_alignment_dictionaries() {
    use noodles_sam::alignment::io::Write as _;
    use std::io::Cursor;

    let root = TestDirectory::new("kref-identity");
    let kref = root.0.join("genes.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            &b"sourceA\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"geneA\";\nsourceB\ttest\texon\t4\t6\t.\t+\t.\tgene_id \"geneB\";\n"[..],
            Format::Gtf,
        )
        .unwrap();
    builder
        .add_fasta(&b">sourceA\nAAAAAAAAAAAA\n>sourceB\nCCCCCCCCCCCC\n"[..])
        .unwrap();
    builder.finish(&kref).unwrap();
    let alias = root.0.join("aliases.tsv");
    fs::write(&alias, "sourceA\tx\nsourceB\ty\n").unwrap();
    let kci = root.0.join("genes.kci");
    let index = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args(["index", "--annotation"])
        .arg(&kref)
        .arg("--alias-map")
        .arg(&alias)
        .arg("--output")
        .arg(&kci)
        .output()
        .unwrap();
    assert!(index.status.success(), "{index:?}");

    const A: &str = "02737E4E8C87D7466B623C1F844FDD71";
    const B: &str = "42b1b7320f7929acb590ba8254085d4d";
    let count = |input: &std::path::Path, extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["count", "--bam"])
            .arg(input)
            .arg("--annotation")
            .arg(&kref)
            .arg("--alias-map")
            .arg(&alias)
            .args(["--unit", "alignment"])
            .args(extra)
            .output()
            .unwrap()
    };

    let count_index = |input: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["count", "--bam"])
            .arg(input)
            .arg("--index")
            .arg(&kci)
            .args(["--unit", "alignment", "--strict-reference"])
            .output()
            .unwrap()
    };

    let sam_path = root.0.join("reads.sam");
    for (length, digest, expected_error) in [
        (12, A, None),
        (13, A, Some("@SQ length 13 disagrees")),
        (12, B, Some("@SQ M5")),
    ] {
        // Reverse the header order relative to the annotation. The reference
        // name, including explicit aliases, is the join key.
        let sam = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:y\tLN:12\tM5:{B}\n@SQ\tSN:x\tLN:{length}\tM5:{digest}\nr\t0\tx\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n"
        );
        fs::write(&sam_path, &sam).unwrap();

        let bam_path = root.0.join(format!("{length}-{digest}.bam"));
        let mut source = noodles_sam::io::Reader::new(Cursor::new(sam));
        let header = source.read_header().unwrap();
        let mut sink = noodles_bam::io::Writer::new(fs::File::create(&bam_path).unwrap());
        sink.write_header(&header).unwrap();
        let mut record = noodles_sam::alignment::RecordBuf::default();
        assert_ne!(source.read_record_buf(&header, &mut record).unwrap(), 0);
        sink.write_alignment_record(&header, &record).unwrap();
        sink.try_finish().unwrap();
        drop(sink);
        let noodles_bam::Index::Bai(index) = noodles_bam::fs::index(&bam_path).unwrap() else {
            panic!("expected BAI for a short reference");
        };
        noodles_bam::bai::fs::write(bam_path.with_added_extension("bai"), &index).unwrap();

        for output in [
            count(&sam_path, &[]),
            count(&bam_path, &[]),
            count(&bam_path, &["--region", "x:1-3", "--strict-reference"]),
            count_index(&bam_path),
        ] {
            let stderr = String::from_utf8_lossy(&output.stderr);
            if let Some(diagnostic) = expected_error {
                assert!(!output.status.success(), "{output:?}");
                assert!(stderr.contains(diagnostic), "{stderr}");
                assert!(output.stdout.is_empty(), "{output:?}");
            } else {
                assert!(output.status.success(), "{stderr}");
                assert_eq!(output.stdout, b"geneA\t1\ngeneB\t0\n");
                assert!(
                    !stderr.contains("reference identity unverified"),
                    "{stderr}"
                );
            }
        }
    }

    for header in ["@SQ\tSN:x\tLN:12\n", ""] {
        fs::write(
            &sam_path,
            format!("{header}r\t0\tx\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n"),
        )
        .unwrap();
        let output = count(&sam_path, &[]);
        assert!(output.status.success(), "{output:?}");
        assert_eq!(output.stdout, b"geneA\t1\ngeneB\t0\n");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("reference identity unverified"),
            "{output:?}"
        );
        for output in [
            count(&sam_path, &["--strict-reference"]),
            count_index(&sam_path),
        ] {
            assert!(!output.status.success(), "{output:?}");
            assert!(output.stdout.is_empty(), "{output:?}");
            assert!(
                String::from_utf8_lossy(&output.stderr).contains("reference identity unverified"),
                "{output:?}"
            );
        }
    }
}

#[test]
fn count_enforces_the_same_explicit_gff3_group_in_text_and_kref() {
    let root = TestDirectory::new("kref-owner");
    let sam = root.0.join("reads.sam");
    fs::write(
        &sam,
        "@SQ\tSN:x\tLN:12\nr\t0\tx\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n",
    )
    .unwrap();
    for (label, expected) in [("gene", true), ("different", false)] {
        let rows = format!(
            "##gff-version 3\nx\ttest\tgene\t1\t12\t.\t+\t.\tID=gene\nx\ttest\tmRNA\t1\t12\t.\t+\t.\tID=transcript;Parent=gene\nx\ttest\texon\t1\t3\t.\t+\t.\tParent=transcript;gene_id={label}\n"
        );
        let gff = root.0.join(format!("{label}.gff3"));
        fs::write(&gff, &rows).unwrap();
        let kref = root.0.join(format!("{label}.kref"));
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder
            .add_annotation(rows.as_bytes(), Format::Gff3)
            .unwrap();
        builder.finish(&kref).unwrap();
        for path in [gff, kref] {
            let output = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                .args(["count", "--bam"])
                .arg(&sam)
                .arg("--annotation")
                .arg(path)
                .args(["--unit", "alignment"])
                .output()
                .unwrap();
            assert_eq!(output.status.success(), expected, "{output:?}");
            if expected {
                assert_eq!(output.stdout, b"gene\t1\n");
            } else {
                assert!(
                    String::from_utf8_lossy(&output.stderr)
                        .contains("disagrees with its parent graph"),
                    "{output:?}"
                );
            }
        }
    }
}

#[test]
fn repeated_tags_group_consistently_in_gtf_and_kref() {
    let root = std::env::temp_dir().join(format!("kira-count-kref-tags-{}", std::process::id()));
    fs::create_dir(&root).unwrap();
    struct Cleanup(std::path::PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }
    let _cleanup = Cleanup(root.clone());
    let gtf = root.join("genes.gtf");
    let kref = root.join("genes.kref");
    let annotation = b"x\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; tag \"z\"; tag \"a\"; tag \"z\";\n";
    fs::write(&gtf, annotation).unwrap();
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(&annotation[..], Format::Gtf)
        .unwrap();
    builder.finish(&kref).unwrap();
    let sam = root.join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:10\n",
            "read\t0\tx\t1\t60\t3M\t*\t0\t0\tCCC\tIII\n",
        ),
    )
    .unwrap();

    for path in [&gtf, &kref] {
        for (policy, expected) in [("first", "z\t1\n"), ("all", "a\t1\nz\t1\n"), ("strict", "")] {
            let output = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                .args(["count", "--bam"])
                .arg(&sam)
                .arg("--annotation")
                .arg(path)
                .args([
                    "--group-by",
                    "tag",
                    "--group-values",
                    policy,
                    "--unit",
                    "alignment",
                    "--assign-all",
                ])
                .output()
                .unwrap();
            assert_eq!(
                output.status.success(),
                policy != "strict",
                "policy {policy}: {}",
                String::from_utf8_lossy(&output.stderr),
            );
            assert_eq!(output.stdout, expected.as_bytes());
        }
    }
}

#[test]
fn reference_verification_can_check_selected_payload_and_report_under_quiet() {
    let root = TestDirectory::new("kref-verification-levels");
    let kref = root.0.join("genes.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            &b"b\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"geneB\";\n"[..],
            Format::Gtf,
        )
        .unwrap();
    let fasta = format!(">a\n{}\n>b\nCCCCCCCCCCCC\n", "A".repeat(65536));
    builder.add_fasta(fasta.as_bytes()).unwrap();
    builder.finish(&kref).unwrap();

    let sam = root.0.join("reads.sam");
    fs::write(
        &sam,
        "@SQ\tSN:b\tLN:12\nr\t0\tb\t1\t60\t3M\t*\t0\t0\tCCC\tIII\n",
    )
    .unwrap();
    let run = |level: &str, output: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["--quiet", "run", "--bam"])
            .arg(&sam)
            .arg("--annotation")
            .arg(&kref)
            .arg("--out-dir")
            .arg(root.0.join(output))
            .args(["--unit", "alignment", "--reference-verification", level])
            .output()
            .unwrap()
    };
    for level in ["dictionary", "sequences", "semantic"] {
        let output = run(level, level);
        assert!(output.status.success(), "{output:?}");
        assert!(output.stderr.is_empty(), "{output:?}");
        let summary: serde_json::Value =
            serde_json::from_slice(&fs::read(root.0.join(level).join("summary.json")).unwrap())
                .unwrap();
        let report = &summary["reference_verification"];
        assert_eq!(report["level"], level);
        assert_eq!(
            report["alignments"][0]["missing_evidence"],
            serde_json::json!(["b"])
        );
        assert_eq!(
            report["alignments"][0]["absent_from_alignment"],
            serde_json::json!(["a"])
        );
        assert!(summary["warnings"].to_string().contains("lack LN or M5"));
    }

    let mut contents = fs::read(&kref).unwrap();
    let a = contents
        .windows(512)
        .position(|bytes| bytes.iter().all(|&byte| byte == b'A'))
        .unwrap();
    contents[a] = b'T';
    fs::write(&kref, &contents).unwrap();
    let out = run("sequences", "selected");
    assert!(out.status.success(), "{out:?}");
    let out = run("semantic", "all");
    assert!(!out.status.success(), "{out:?}");

    // Corrupt the selected contig too. Header-only verification still works
    // because it reads no bases, and selected sequence verification stops.
    let b = contents[a..]
        .windows(12)
        .position(|bytes| bytes == b"CCCCCCCCCCCC")
        .unwrap()
        + a;
    contents[b] = b'G';
    fs::write(&kref, &contents).unwrap();
    let out = run("dictionary", "header-only");
    assert!(out.status.success(), "{out:?}");
    let out = run("sequences", "bad-selected");
    assert!(!out.status.success(), "{out:?}");
}

#[test]
fn reference_coverage_distinguishes_identity_from_missing_and_reordered_contigs() {
    const A: &str = "02737e4e8c87d7466b623c1f844fdd71";
    const B: &str = "42b1b7320f7929acb590ba8254085d4d";
    let root = TestDirectory::new("kref-coverage");
    let reference = root.0.join("genes.kref");
    let index = root.0.join("genes.kci");
    let reads = root.0.join("reads.sam");
    let summary = root.0.join("run");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            concat!(
                "chr1\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"A\";\n",
                "chrM\ttest\texon\t4\t6\t.\t+\t.\tgene_id \"B\";\n",
            )
            .as_bytes(),
            Format::Gtf,
        )
        .unwrap();
    // Deliberately differ from the lexical order of names in the storage tables.
    builder
        .add_fasta(&b">chrM\nCCCCCCCCCCCC\n>chr1\nAAAAAAAAAAAA\n>extra\nAAAAAAAAAAAA\n"[..])
        .unwrap();
    builder.finish(&reference).unwrap();
    let bin = env!("CARGO_BIN_EXE_kira-count");
    assert!(
        Command::new(bin)
            .args(["index", "--annotation"])
            .arg(&reference)
            .arg("--output")
            .arg(&index)
            .output()
            .unwrap()
            .status
            .success()
    );
    let a = format!("@SQ\tSN:chr1\tLN:12\tM5:{A}\n");
    let b = format!("@SQ\tSN:chrM\tLN:12\tM5:{B}\n");
    let extra = format!("@SQ\tSN:extra\tLN:12\tM5:{A}\n");
    let extra_alignment = format!("@SQ\tSN:alignment_only\tLN:12\tM5:{A}\n");
    let input = |header: &str| {
        fs::write(
            &reads,
            format!("{header}r\t0\tchr1\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n"),
        )
        .unwrap()
    };
    let count = |mode, use_index| {
        Command::new(bin)
            .args(["count", "--bam"])
            .arg(&reads)
            .arg(if use_index { "--index" } else { "--annotation" })
            .arg(if use_index { &index } else { &reference })
            .args([
                "--unit",
                "alignment",
                "--strict-reference",
                "--reference-coverage",
                mode,
            ])
            .output()
            .unwrap()
    };
    let check_failure = |output: std::process::Output, reason| {
        assert!(!output.status.success(), "{output:?}");
        assert!(output.stdout.is_empty(), "{output:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(reason),
            "{output:?}"
        );
    };

    input(&a);
    for use_index in [false, true] {
        assert_eq!(count("shared", use_index).stdout, b"A\t1\nB\t0\n");
        check_failure(count("selected", use_index), "chrM");
    }
    let run = Command::new(bin)
        .args(["--quiet", "run", "--bam"])
        .arg(&reads)
        .arg("--annotation")
        .arg(&reference)
        .arg("--out-dir")
        .arg(&summary)
        .args(["--unit", "alignment", "--strict-reference"])
        .output()
        .unwrap();
    assert!(run.status.success(), "{run:?}");
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(summary.join("summary.json")).unwrap()).unwrap();
    let alignment = &report["reference_verification"]["alignments"][0];
    assert_eq!(alignment["identity_status"], "matched");
    assert_eq!(alignment["coverage_status"], "incomplete");
    assert_eq!(alignment["status"], "incomplete");
    assert_eq!(
        alignment["missing_selected_contigs"],
        serde_json::json!(["chrM"])
    );

    input(&format!("{a}{b}"));
    assert_eq!(count("selected", true).stdout, b"A\t1\nB\t0\n");
    check_failure(count("complete", true), "only in annotation");
    input(&format!("{a}{b}{extra}{extra_alignment}"));
    check_failure(count("complete", false), "alignment_only");
    input(&format!("{a}{b}{extra}"));
    assert_eq!(count("complete", true).stdout, b"A\t1\nB\t0\n");
    for use_index in [false, true] {
        check_failure(count("ordered", use_index), "dictionary order disagrees");
    }
    input(&format!("{b}{a}{extra}"));
    for use_index in [false, true] {
        let ordered = count("ordered", use_index);
        assert!(ordered.status.success(), "{ordered:?}");
        assert_eq!(ordered.stdout, b"A\t1\nB\t0\n");
    }
    let inspected = Command::new(bin)
        .args(["inspect", "--index"])
        .arg(&index)
        .output()
        .unwrap();
    assert!(inspected.status.success(), "{inspected:?}");
    let summary = String::from_utf8(inspected.stdout).unwrap();
    assert!(summary.contains("KCI index: version 4"), "{summary}");
    assert!(
        summary.contains("source FASTA order available"),
        "{summary}"
    );
}

#[test]
fn library_count_exposes_verification_options_and_typed_evidence() {
    use kira_count::{
        alignment::LibraryCheck,
        annotation::GroupValuePolicy,
        counting::{CountingUnit, Filters, NonUnique, Strandedness},
        interval::OverlapMode,
        pairing::InputOrder,
        pipeline::{
            CountInput, CountOptions, CountParams, ReferenceCheckOptions, ReferenceCoverage,
            ReferenceSource, ReferenceVerification, run_count, run_count_strict_reference,
            run_count_with_options,
        },
    };
    let root = TestDirectory::new("kref-library");
    let kref = root.0.join("genes.kref");
    let reads = root.0.join("reads.sam");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            &b"chr1\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"A\";\n"[..],
            Format::Gtf,
        )
        .unwrap();
    let source = format!(">unused\n{}\n>chr1\nAAAAAAAAAAAA\n", "C".repeat(65536));
    builder.add_fasta(source.as_bytes()).unwrap();
    builder.finish(&kref).unwrap();
    fs::write(
        &reads,
        concat!(
            "@SQ\tSN:chr1\tLN:12\tM5:02737e4e8c87d7466b623c1f844fdd71\n",
            "r\t0\tchr1\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n",
        ),
    )
    .unwrap();
    let params = CountParams {
        inputs: vec![CountInput {
            path: reads.to_string_lossy().into_owned(),
            name: "test".into(),
        }],
        annotation: Some(kref.clone()),
        index: None,
        alias_map: None,
        annotation_format: None,
        feature_type: "exon".into(),
        group_by: "gene_id".into(),
        feature_type_explicit: false,
        group_by_explicit: false,
        alignment_format: None,
        library_check: LibraryCheck::Any,
        reference: None,
        region: None,
        unit: CountingUnit::Alignment,
        mode: OverlapMode::Union,
        strandedness: Strandedness::Unstranded,
        nonunique: NonUnique::None,
        order: InputOrder::Unsorted,
        filters: Filters::default(),
        htseq_accounting: false,
        seed: 0,
        threads: 1,
        memory_limit: 1 << 20,
        tmp_dir: None,
        quiet: true,
        verbose: false,
    };
    let mut options = CountOptions {
        reference: ReferenceCheckOptions {
            verification: ReferenceVerification::Sequences,
            coverage: ReferenceCoverage::Selected,
            strict: true,
        },
        group_values: GroupValuePolicy::Strict,
        retain_annotation_records: false,
    };
    let run = run_count_with_options(&params, &options).unwrap();
    assert!(run.records().is_empty());
    assert_eq!(run.feature_ids(), ["A"]);
    assert_eq!(run.counters()[0].stats.assigned, 1);
    let report = run.reference_report();
    assert_eq!(report.source, ReferenceSource::Annotation);
    assert_eq!(report.verification, Some(ReferenceVerification::Sequences));
    assert_eq!(report.coverage, ReferenceCoverage::Selected);
    assert!(report.strict_dictionary);
    assert!(report.alignments[0].identity_confirmed);
    assert!(report.alignments[0].selected_coverage_complete());
    assert_eq!(report.alignments[0].matched, ["chr1"]);
    assert_eq!(report.alignments[0].absent_from_alignment, ["unused"]);

    let mut bytes = fs::read(&kref).unwrap();
    let offset = bytes
        .windows(512)
        .position(|part| part.iter().all(|&byte| byte == b'C'))
        .unwrap();
    bytes[offset] = b'T';
    fs::write(&kref, bytes).unwrap();

    assert!(run_count_with_options(&params, &options).is_ok());
    options.reference.verification = ReferenceVerification::Semantic;
    assert!(run_count_with_options(&params, &options).is_err());
    assert_eq!(run_count(&params).unwrap().records().len(), 1);
    let strict = run_count_strict_reference(&params).unwrap();
    assert_eq!(
        strict.reference_report().verification,
        Some(ReferenceVerification::Dictionary)
    );
    assert!(strict.reference_report().strict_dictionary);
}

#[test]
fn biological_owner_contract_matches_text_and_indexed_kref() {
    let root = TestDirectory::new("kref-group-owner");
    let rows = concat!(
        "##gff-version 3\n",
        "x\ts\tgene\t1\t12\t.\t+\t.\tID=gene-locus;gene_id=gene-label\n",
        "x\ts\tmRNA\t1\t12\t.\t+\t.\tID=tx;Parent=gene-locus\n",
        "x\ts\texon\t1\t3\t.\t+\t.\tParent=tx\n",
    );
    let sam = root.0.join("reads.sam");
    fs::write(
        &sam,
        "@SQ\tSN:x\tLN:12\nr\t0\tx\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n",
    )
    .unwrap();
    let text = root.0.join("genes.gff3");
    let kref = root.0.join("genes.kref");
    fs::write(&text, rows).unwrap();
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(rows.as_bytes(), Format::Gff3)
        .unwrap();
    builder.finish(&kref).unwrap();

    for source in [&text, &kref] {
        for (key, expected) in [
            ("gene_id", "gene-label\t1\n"),
            ("gene_locus", "gene-locus\t1\n"),
            ("transcript_id", "tx\t1\n"),
        ] {
            let index = source.with_extension(format!("{key}.kci"));
            let build = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                .args(["index", "--group-by", key, "--annotation"])
                .arg(source)
                .arg("--output")
                .arg(&index)
                .output()
                .unwrap();
            assert!(build.status.success(), "{build:?}");
            for (flag, annotation) in [("--annotation", source), ("--index", &index)] {
                let count = |policy| {
                    Command::new(env!("CARGO_BIN_EXE_kira-count"))
                        .args([
                            "count",
                            "--unit",
                            "alignment",
                            "--group-by",
                            key,
                            "--group-values",
                            policy,
                            "--bam",
                        ])
                        .arg(&sam)
                        .arg(flag)
                        .arg(annotation)
                        .output()
                        .unwrap()
                };
                let valid = count("strict");
                assert!(valid.status.success(), "{valid:?}");
                assert_eq!(valid.stdout, expected.as_bytes());
                if key == "gene_locus" {
                    let bundle = annotation.with_extension("bundle");
                    let run = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                        .args(["count", "--unit", "alignment", "--group-by", key, "--bam"])
                        .arg(&sam)
                        .arg(flag)
                        .arg(annotation)
                        .args(["--out-format", "mtx-bundle", "--output"])
                        .arg(&bundle)
                        .output()
                        .unwrap();
                    assert!(run.status.success(), "{run:?}");
                    let metadata: serde_json::Value =
                        serde_json::from_slice(&fs::read(bundle.join("metadata.json")).unwrap())
                            .unwrap();
                    assert_eq!(metadata["row_entity"], "gene");
                    fs::remove_dir_all(bundle).unwrap();
                }
                for policy in ["first", "all"] {
                    let invalid = count(policy);
                    assert!(!invalid.status.success(), "{invalid:?}");
                    assert!(invalid.stdout.is_empty());
                    let error = String::from_utf8_lossy(&invalid.stderr);
                    assert!(
                        error.contains("strict group value")
                            || error.contains("conflicts with the KCI"),
                        "{error}"
                    );
                }
            }
        }
    }
}

#[test]
fn kref_circular_landmark_guides_alignment_projection() {
    let root = TestDirectory::new("kref-circular");
    let kref = root.0.join("genes.kref");
    let kci = root.0.join("genes.kci");
    let sam = root.0.join("reads.sam");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            &b"##gff-version 3\nc\ts\tregion\t1\t100\t.\t+\t.\tID=c;Is_circular=true\nc\ts\texon\t1\t3\t.\t+\t.\tgene_id=g\n"[..],
            Format::Gff3,
        )
        .unwrap();
    builder.finish(&kref).unwrap();
    fs::write(
        &sam,
        "@SQ\tSN:c\tLN:100\nr\t0\tc\t98\t60\t6M\t*\t0\t0\tAAAAAA\t*\n",
    )
    .unwrap();
    let binary = env!("CARGO_BIN_EXE_kira-count");
    let index = Command::new(binary)
        .args(["index", "--annotation"])
        .arg(&kref)
        .arg("--output")
        .arg(&kci)
        .output()
        .unwrap();
    assert!(index.status.success(), "{index:?}");
    for (flag, source) in [("--annotation", &kref), ("--index", &kci)] {
        let counts = Command::new(binary)
            .args(["count", "--unit", "alignment", "--bam"])
            .arg(&sam)
            .arg(flag)
            .arg(source)
            .output()
            .unwrap();
        assert!(counts.status.success(), "{counts:?}");
        assert_eq!(counts.stdout, b"g\t1\n");
    }
}
