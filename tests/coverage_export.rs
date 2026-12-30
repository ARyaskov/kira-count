use std::{fs, process::Command};

#[test]
fn bulk_export_requires_a_whole_input_and_the_selected_dictionary() {
    let dir = std::env::temp_dir().join(format!("kira-coverage-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        "a\ts\texon\t1\t10\t.\t+\t.\tgene_id \"A\";\nb\ts\texon\t1\t10\t.\t+\t.\tgene_id \"B\";\n",
    )
    .unwrap();
    let sam = dir.join("reads.sam");
    let bundle = dir.join("bundle");
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args([
                "count",
                "--unit",
                "alignment",
                "--out-format",
                "mtx-bundle",
                "--output",
            ])
            .arg(&bundle)
            .arg("--bam")
            .arg(&sam)
            .arg("--annotation")
            .arg(&gtf)
            .args(extra)
            .output()
            .unwrap()
    };
    fs::write(&sam, "@SQ\tSN:a\tLN:100\n").unwrap();
    for extra in [&["--region", "a:1-10"][..], &[]] {
        let out = run(extra);
        assert!(!out.status.success() && !bundle.exists());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("complete coverage"),
            "{out:?}"
        );
    }
    fs::write(&sam, "@SQ\tSN:b\tLN:100\n@SQ\tSN:a\tLN:100\n").unwrap();
    assert!(run(&[]).status.success());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn failed_late_column_never_publishes_the_cohort() {
    let dir = std::env::temp_dir().join(format!("kira-cohort-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let output = dir.join("output");
    let result = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args([
            "count",
            "--annotation",
            "tests/fixtures/genes.gtf",
            "--bam",
            "tests/fixtures/reads.sam",
            "--bam",
        ])
        .arg(dir.join("missing.bam"))
        .args(["--out-format", "mtx-bundle", "--output"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(dir.read_dir().unwrap().next().is_none());
    fs::remove_dir(dir).unwrap();
}

#[test]
fn indexed_region_is_partial_for_library_exports() {
    use std::io::Cursor;

    use kira_count::alignment::LibraryCheck;
    use kira_count::counting::{CountingUnit, Filters, NonUnique, Strandedness};
    use kira_count::interval::OverlapMode;
    use kira_count::output::write_count_run_bundle;
    use kira_count::pairing::InputOrder;
    use kira_count::pipeline::{CountCoverage, CountInput, CountParams, run_count};
    use noodles_sam::alignment::io::Write as _;

    let dir = std::env::temp_dir().join(format!("kira-library-coverage-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let bam = dir.join("reads.bam");
    let gtf = dir.join("genes.gtf");
    let mut source = noodles_sam::io::Reader::new(Cursor::new(concat!(
        "@HD\tVN:1.6\tSO:coordinate\n",
        "@SQ\tSN:chr1\tLN:100\n",
        "a\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n",
        "b\t0\tchr1\t50\t60\t4M\t*\t0\t0\tAAAA\tIIII\n",
    )));
    let header = source.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(fs::File::create(&bam).unwrap());
    writer.write_header(&header).unwrap();
    let mut record = noodles_sam::alignment::RecordBuf::default();
    while source.read_record_buf(&header, &mut record).unwrap() != 0 {
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);
    let noodles_bam::Index::Bai(index) = noodles_bam::fs::index(&bam).unwrap() else {
        panic!("expected a BAI for a short contig");
    };
    noodles_bam::bai::fs::write(bam.with_added_extension("bai"), &index).unwrap();
    fs::write(
        &gtf,
        concat!(
            "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ts\texon\t50\t60\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .unwrap();
    let mut params = CountParams {
        inputs: vec![CountInput {
            path: bam.display().to_string(),
            name: "sample".into(),
        }],
        annotation: Some(gtf),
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
        region: Some("chr1:1-10".into()),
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
    let dest = dir.join("bundle");
    let partial = run_count(&params).unwrap();
    assert_eq!(partial.counters()[0].integer, [1, 0]);
    assert_eq!(partial.coverage(), CountCoverage::Partial);
    assert!(partial.require_complete_coverage().is_err());
    assert!(write_count_run_bundle(&dest, &partial, false).is_err());
    assert!(!dest.exists());

    params.region = None;
    let whole = run_count(&params).unwrap();
    assert_eq!(whole.counters()[0].integer, [1, 1]);
    assert_eq!(whole.coverage(), CountCoverage::Complete);
    write_count_run_bundle(&dest, &whole, false).unwrap();
    let metadata: serde_json::Value =
        serde_json::from_slice(&fs::read(dest.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(metadata["coverage"], "complete");

    let other = dir.join("other.sam");
    fs::write(
        &other,
        "@SQ\tSN:chr1\tLN:100\nc\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n",
    )
    .unwrap();
    params.inputs.push(CountInput {
        path: other.display().to_string(),
        name: "other".into(),
    });
    let cohort = run_count(&params).unwrap();
    let selected = cohort.select(&["B", "A"], &["other", "sample"]).unwrap();
    assert_eq!(selected.features().collect::<Vec<_>>(), ["B", "A"]);
    assert_eq!(selected.samples().collect::<Vec<_>>(), ["other", "sample"]);
    assert_eq!(selected.weight(0, 0), Some(0));
    assert_eq!(selected.weight(1, 0), Some(kira_count::counting::SCALE));
    assert_eq!(selected.weight(0, 1), Some(kira_count::counting::SCALE));
    assert_eq!(selected.weight(2, 0), None);
    assert!(cohort.select(&["B", "B"], &["other"]).is_err());
    assert!(cohort.select(&["A"], &["missing"]).is_err());
    assert_eq!(cohort.samples(), ["sample", "other"]);
    params.inputs.pop();

    let sam = dir.join("headerless.sam");
    fs::write(&sam, "a\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n").unwrap();
    params.inputs[0].path = sam.display().to_string();
    let unknown = run_count(&params).unwrap();
    assert_eq!(unknown.counters()[0].integer, [1, 0]);
    assert_eq!(unknown.coverage(), CountCoverage::Unknown);
    assert!(write_count_run_bundle(&dir.join("unknown"), &unknown, false).is_err());
    fs::remove_dir_all(dir).unwrap();
}
