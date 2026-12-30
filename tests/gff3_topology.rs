use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

static NEXT: AtomicUsize = AtomicUsize::new(0);

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "kira-gff3-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run(args: &[&str]) -> (bool, String, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args(args)
        .output()
        .unwrap();
    (
        output.status.success(),
        String::from_utf8(output.stdout).unwrap(),
        String::from_utf8(output.stderr).unwrap(),
    )
}

fn path(path: &Path) -> &str {
    path.to_str().unwrap()
}

#[test]
fn circular_features_count_at_both_ends_directly_and_in_kci() {
    let tmp = TempDir::new();
    let gff = tmp.0.join("circular.gff3");
    let sam = tmp.0.join("reads.sam");
    let kci = tmp.0.join("circular.kci");
    fs::write(
        &gff,
        concat!(
            "##gff-version 3\n##sequence-region c 1 100\n",
            "c\ts\tregion\t1\t100\t.\t+\t.\tID=c;Is_circular=true\n",
            "c\ts\tgene\t95\t105\t.\t+\t.\tID=g\n",
            "c\ts\tmRNA\t95\t105\t.\t+\t.\tID=t;Parent=g\n",
            "c\ts\texon\t95\t105\t.\t+\t.\tID=e;Parent=t\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        concat!(
            "@SQ\tSN:c\tLN:100\n",
            "a\t0\tc\t2\t60\t2M\t*\t0\t0\tAA\t*\tNH:i:1\n",
            "b\t0\tc\t96\t60\t2M\t*\t0\t0\tAA\t*\tNH:i:1\n",
            "c\t0\tc\t50\t60\t2M\t*\t0\t0\tAA\t*\tNH:i:1\n",
        ),
    )
    .unwrap();
    let (ok, direct, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--annotation",
        path(&gff),
    ]);
    assert!(ok, "{err}");
    assert_eq!(direct, "g\t2\n");
    let (ok, _, err) = run(&["index", "--annotation", path(&gff), "--output", path(&kci)]);
    assert!(ok, "{err}");
    let (ok, indexed, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--index",
        path(&kci),
    ]);
    assert!(ok, "{err}");
    assert_eq!(indexed, direct);
}

#[test]
fn circular_parent_can_contain_a_child_near_origin() {
    let tmp = TempDir::new();
    let gff = tmp.0.join("circular.gff3");
    fs::write(
        &gff,
        concat!(
            "##sequence-region c 1 100\n",
            "c\ts\tregion\t1\t100\t.\t+\t.\tIs_circular=true\n",
            "c\ts\tgene\t95\t105\t.\t+\t.\tID=g\n",
            "c\ts\tmRNA\t95\t105\t.\t+\t.\tID=t;Parent=g\n",
            "c\ts\texon\t2\t3\t.\t+\t.\tParent=t\n",
        ),
    )
    .unwrap();
    let (ok, _, err) = run(&[
        "index",
        "--annotation",
        path(&gff),
        "--output",
        path(&tmp.0.join("out.kci")),
    ]);
    assert!(ok, "{err}");
}

#[test]
fn invalid_circular_geometry_is_rejected() {
    let tmp = TempDir::new();
    let gff = tmp.0.join("invalid.gff3");
    fs::write(
        &gff,
        concat!(
            "##sequence-region c 1 100\n",
            "c\ts\tregion\t1\t100\t.\t+\t.\tIs_circular=true\n",
            "c\ts\texon\t95\t196\t.\t+\t.\tgene_id=g\n",
        ),
    )
    .unwrap();
    let (ok, _, err) = run(&[
        "index",
        "--annotation",
        path(&gff),
        "--output",
        path(&tmp.0.join("out.kci")),
    ]);
    assert!(!ok && err.contains("one revolution"), "{err}");
}

#[test]
fn unknown_strand_and_fasta_are_accepted_by_direct_and_index_paths() {
    let tmp = TempDir::new();
    let gff = tmp.0.join("feature.gff3");
    let sam = tmp.0.join("reads.sam");
    let kci = tmp.0.join("feature.kci");
    fs::write(
        &gff,
        concat!(
            "##gff-version 3\n",
            "c\ts\texon\t2\t5\t.\t?\t.\tgene_id=g\n",
            "##FASTA\n>c\nAAAAAAAAAA\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        "@SQ\tSN:c\tLN:10\nr\t0\tc\t3\t60\t2M\t*\t0\t0\tAA\t*\tNH:i:1\n",
    )
    .unwrap();
    let (ok, direct, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--annotation",
        path(&gff),
    ]);
    assert!(ok, "{err}");
    assert_eq!(direct, "g\t1\n");
    let (ok, _, err) = run(&["index", "--annotation", path(&gff), "--output", path(&kci)]);
    assert!(ok, "{err}");
    let (ok, indexed, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--index",
        path(&kci),
    ]);
    assert!(ok, "{err}");
    assert_eq!(indexed, direct);
}

#[test]
fn circular_alignment_wraps_in_sam_and_bam_with_direct_and_indexed_annotation() {
    use noodles_sam::alignment::io::Write as _;

    let tmp = TempDir::new();
    let gff = tmp.0.join("origin.gff3");
    let kci = tmp.0.join("origin.kci");
    let sam = tmp.0.join("reads.sam");
    let bam = tmp.0.join("reads.bam");
    let records = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100\tTP:circular\n",
        "a\t0\tc\t98\t60\t6M\t*\t0\t0\tAAAAAA\t*\tNH:i:1\n",
        "b\t0\tc\t99\t60\t2M1N2M\t*\t0\t0\tAAAA\t*\tNH:i:1\n",
    );
    fs::write(
        &gff,
        concat!(
            "##sequence-region c 1 100\n",
            "c\ts\tregion\t1\t100\t.\t+\t.\tIs_circular=true\n",
            "c\ts\texon\t1\t3\t.\t+\t.\tgene_id=g\n",
        ),
    )
    .unwrap();
    fs::write(&sam, records).unwrap();
    let mut reader = noodles_sam::io::Reader::new(records.as_bytes());
    let header = reader.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(fs::File::create(&bam).unwrap());
    writer.write_header(&header).unwrap();
    let mut record = noodles_sam::alignment::RecordBuf::default();
    while reader.read_record_buf(&header, &mut record).unwrap() > 0 {
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish().unwrap();

    let (ok, _, err) = run(&["index", "--annotation", path(&gff), "--output", path(&kci)]);
    assert!(ok, "{err}");
    for input in [&sam, &bam] {
        for (option, annotation) in [("--annotation", &gff), ("--index", &kci)] {
            let (ok, output, err) = run(&[
                "count",
                "--unit",
                "alignment",
                "--bam",
                path(input),
                option,
                path(annotation),
            ]);
            assert!(ok, "{err}");
            assert_eq!(output, "g\t2\n");

            let (ok, output, err) = run(&[
                "count",
                "--unit",
                "alignment",
                "--bam",
                path(input),
                option,
                path(annotation),
                "--min-overlap",
                "3",
            ]);
            assert!(ok, "{err}");
            assert_eq!(output, "g\t1\n");
        }
    }

    let (ok, _, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&bam),
        "--annotation",
        path(&gff),
        "--region",
        "c:1-3",
    ]);
    assert!(!ok && err.contains("circular reference"), "{err}");

    fs::write(&sam, records.replace("TP:circular", "TP:linear")).unwrap();
    let (ok, output, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--annotation",
        path(&gff),
    ]);
    assert!(
        !ok && output.is_empty() && err.contains("@SQ TP disagree"),
        "{err}"
    );
}

#[test]
fn escaped_sequence_id_resolves_before_aliases_and_directive_bounds_are_enforced() {
    let tmp = TempDir::new();
    let gff = tmp.0.join("escaped.gff3");
    let sam = tmp.0.join("reads.sam");
    let kci = tmp.0.join("escaped.kci");
    let aliases = tmp.0.join("aliases.tsv");
    let directive = "##sequence-region segment%2F1 101 200\n";
    fs::write(&aliases, "segment/1\tc\nsegment 2\td\n").unwrap();
    fs::write(
        &sam,
        concat!(
            "@SQ\tSN:c\tLN:500\n@SQ\tSN:d\tLN:500\n",
            "r\t0\tc\t101\t60\t1M\t*\t0\t0\tA\t*\tNH:i:1\n",
            "s\t0\td\t201\t60\t1M\t*\t0\t0\tA\t*\tNH:i:1\n",
        ),
    )
    .unwrap();
    fs::write(
        &gff,
        format!(
            "{directive}{}",
            concat!(
                "segment%2f1\ts\texon\t101\t110\t.\t+\t.\tgene_id=g1\n",
                "##sequence-region segment%202 201 300\n",
                "segment%202\ts\texon\t201\t210\t.\t+\t.\tgene_id=g2\n",
            )
        ),
    )
    .unwrap();

    let (ok, direct, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--annotation",
        path(&gff),
        "--alias-map",
        path(&aliases),
    ]);
    assert!(ok, "{err}");
    assert_eq!(direct, "g1\t1\ng2\t1\n");
    let (ok, _, err) = run(&[
        "index",
        "--annotation",
        path(&gff),
        "--output",
        path(&kci),
        "--alias-map",
        path(&aliases),
    ]);
    assert!(ok, "{err}");
    let (ok, indexed, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--index",
        path(&kci),
    ]);
    assert!(ok, "{err}");
    assert_eq!(indexed, direct);

    for (start, end) in [(100, 110), (190, 201)] {
        fs::write(
            &gff,
            format!("{directive}segment%2F1\ts\texon\t{start}\t{end}\t.\t+\t.\tgene_id=g\n"),
        )
        .unwrap();
        let (ok, _, err) = run(&[
            "index",
            "--annotation",
            path(&gff),
            "--output",
            path(&tmp.0.join("invalid.kci")),
        ]);
        assert!(
            !ok && err.contains("outside sequence-region 101..200"),
            "{err}"
        );
    }
}

#[test]
fn polycistronic_and_trans_spliced_transcripts_accept_non_containing_gene_parents() {
    let tmp = TempDir::new();
    let gff = tmp.0.join("parents.gff3");
    let sam = tmp.0.join("reads.sam");
    let kci = tmp.0.join("parents.kci");
    let models = concat!(
        "##gff-version 3\n##sequence-region c 1 1000\n",
        "c\ts\tgene\t100\t120\t.\t+\t.\tID=g1\n",
        "c\ts\tgene\t150\t170\t.\t+\t.\tID=g2\n",
        "c\ts\tmRNA\t100\t170\t.\t+\t.\tID=polycistronic;Parent=g1,g2\n",
        "c\ts\texon\t100\t170\t.\t+\t.\tParent=polycistronic\n",
        "c\ts\tgene\t300\t310\t.\t+\t.\tID=g3\n",
        "c\ts\tgene\t500\t520\t.\t+\t.\tID=g4\n",
        "c\ts\tmRNA\t300\t310\t.\t+\t.\tID=trans_spliced;Parent=g3,g4\n",
        "c\ts\tmRNA\t500\t520\t.\t+\t.\tID=trans_spliced;Parent=g3,g4\n",
        "c\ts\texon\t300\t310\t.\t+\t.\tParent=trans_spliced\n",
        "c\ts\texon\t500\t520\t.\t+\t.\tParent=trans_spliced\n",
    );
    fs::write(&gff, models).unwrap();
    fs::write(
        &sam,
        concat!(
            "@SQ\tSN:c\tLN:1000\n",
            "a\t0\tc\t125\t60\t1M\t*\t0\t0\tA\t*\tNH:i:1\n",
            "b\t0\tc\t305\t60\t1M\t*\t0\t0\tA\t*\tNH:i:1\n",
            "c\t0\tc\t505\t60\t1M\t*\t0\t0\tA\t*\tNH:i:1\n",
            "d\t0\tc\t400\t60\t1M\t*\t0\t0\tA\t*\tNH:i:1\n",
        ),
    )
    .unwrap();
    let (ok, _, err) = run(&[
        "index",
        "--annotation",
        path(&gff),
        "--output",
        path(&kci),
        "--group-by",
        "transcript_id",
    ]);
    assert!(ok, "{err}");
    for (option, annotation) in [("--annotation", &gff), ("--index", &kci)] {
        let mut args = vec![
            "count",
            "--unit",
            "alignment",
            "--bam",
            path(&sam),
            option,
            path(annotation),
        ];
        if option == "--annotation" {
            args.extend(["--group-by", "transcript_id"]);
        }
        let (ok, output, err) = run(&args);
        assert!(ok, "{err}");
        assert_eq!(output, "polycistronic\t1\ntrans_spliced\t2\n");
    }

    let cycle = models.replace("ID=g1\n", "ID=g1;Parent=polycistronic\n");
    fs::write(&gff, cycle).unwrap();
    let (ok, _, err) = run(&[
        "index",
        "--annotation",
        path(&gff),
        "--output",
        path(&tmp.0.join("invalid.kci")),
    ]);
    assert!(!ok && err.contains("cycle in parent graph"), "{err}");
}

#[test]
fn multipart_gff3_parent_sets_ignore_order_and_duplicate_edges() {
    let tmp = TempDir::new();
    let sam = tmp.0.join("reads.sam");
    let gff = tmp.0.join("parts.gff3");
    let kci = tmp.0.join("parts.kci");
    let input = concat!(
        "c\ts\texon\t2\t4\t.\t+\t.\tID=e;Parent=t1,t2\n",
        "c\ts\texon\t7\t9\t.\t+\t.\tID=e;Parent=t2,t1,t2\n",
        "c\ts\tmRNA\t2\t5\t.\t+\t.\tID=t1;Parent=g\n",
        "c\ts\tmRNA\t6\t9\t.\t+\t.\tID=t1;Parent=g\n",
        "c\ts\tmRNA\t2\t9\t.\t+\t.\tID=t2;Parent=g\n",
        "c\ts\tgene\t2\t9\t.\t+\t.\tID=g\n",
    );
    fs::write(&gff, input).unwrap();
    fs::write(
        &sam,
        "@SQ\tSN:c\tLN:100\na\t0\tc\t3\t60\t1M\t*\t0\t0\tA\t*\nb\t0\tc\t8\t60\t1M\t*\t0\t0\tA\t*\n",
    )
    .unwrap();
    let (ok, _, err) = run(&["index", "--annotation", path(&gff), "--output", path(&kci)]);
    assert!(ok, "{err}");
    for (flag, source) in [("--annotation", &gff), ("--index", &kci)] {
        let (ok, counts, err) = run(&[
            "count",
            "--unit",
            "alignment",
            "--bam",
            path(&sam),
            flag,
            path(source),
        ]);
        assert!(ok, "{err}");
        assert_eq!(counts, "g\t2\n");
    }
    for (modified, expected) in [
        (
            input.replace("Parent=t2,t1,t2", "Parent=t2"),
            "inconsistent records",
        ),
        (
            input.replace("ID=g\n", "ID=g;Parent=e\n"),
            "cycle in parent graph",
        ),
    ] {
        fs::write(&gff, modified).unwrap();
        let (ok, out, err) = run(&[
            "count",
            "--unit",
            "alignment",
            "--bam",
            path(&sam),
            "--annotation",
            path(&gff),
        ]);
        assert!(!ok && out.is_empty(), "{out} {err}");
        assert!(err.contains(expected), "{err}");
    }
}

#[test]
fn annotation_topology_is_preserved_and_compared_with_alignment_header() {
    use noodles_sam::alignment::io::Write as _;

    let tmp = TempDir::new();
    let gff = tmp.0.join("origin.gff3");
    let kci = tmp.0.join("origin.kci");
    let reads = "a\t0\tc\t98\t60\t6M\t*\t0\t0\tAAAAAA\t*\tNH:i:1\n";
    let annotation = concat!(
        "##gff-version 3\n##sequence-region c 1 80\n",
        "c\ts\tregion\t1\t100\t.\t+\t.\tID=c;Is_circular=true\n",
        "c\ts\texon\t1\t3\t.\t+\t.\tgene_id=g\n",
    );
    // The directive is shorter than the full landmark because it describes a slice.
    fs::write(&gff, annotation).unwrap();
    let (ok, _, err) = run(&["index", "--annotation", path(&gff), "--output", path(&kci)]);
    assert!(ok, "{err}");
    let contents = fs::read(&kci).unwrap();
    assert_eq!(
        &contents[4..8],
        &kira_count::kci::TOPOLOGY_FORMAT_VERSION.to_le_bytes()
    );
    assert!(
        kira_count::kci::validate(&contents)
            .unwrap()
            .issues
            .is_empty()
    );

    for (label, header, expected) in [
        ("no-tp", "@SQ\tSN:c\tLN:100\n", Ok("g\t1\n")),
        ("circular", "@SQ\tSN:c\tLN:100\tTP:circular\n", Ok("g\t1\n")),
        (
            "wrong-length",
            "@SQ\tSN:c\tLN:110\tTP:circular\n",
            Err("circular length 100"),
        ),
        (
            "linear",
            "@SQ\tSN:c\tLN:100\tTP:linear\n",
            Err("@SQ TP disagree"),
        ),
    ] {
        let sam = tmp.0.join(format!("{label}.sam"));
        let bam = tmp.0.join(format!("{label}.bam"));
        let records = format!("{header}{reads}");
        fs::write(&sam, &records).unwrap();
        let mut reader = noodles_sam::io::Reader::new(records.as_bytes());
        let source_header = reader.read_header().unwrap();
        let mut writer = noodles_bam::io::Writer::new(fs::File::create(&bam).unwrap());
        writer.write_header(&source_header).unwrap();
        let mut record = noodles_sam::alignment::RecordBuf::default();
        reader.read_record_buf(&source_header, &mut record).unwrap();
        writer
            .write_alignment_record(&source_header, &record)
            .unwrap();
        writer.try_finish().unwrap();

        for input in [&sam, &bam] {
            for (flag, source) in [("--annotation", &gff), ("--index", &kci)] {
                let (ok, out, err) = run(&[
                    "count",
                    "--unit",
                    "alignment",
                    "--bam",
                    path(input),
                    flag,
                    path(source),
                ]);
                match expected {
                    Ok(counts) => assert!(ok && out == counts, "{label} {out} {err}"),
                    Err(error) => assert!(
                        !ok && out.is_empty() && err.contains(error),
                        "{label} {out} {err}"
                    ),
                }
            }
        }
    }
    let sam = tmp.0.join("headerless.sam");
    fs::write(&sam, reads).unwrap();
    let (ok, out, err) = run(&[
        "count",
        "--unit",
        "alignment",
        "--bam",
        path(&sam),
        "--index",
        path(&kci),
    ]);
    assert!(ok && out == "g\t1\n", "{out} {err}");

    fs::write(&gff, annotation.replace("c 1 80", "c 1 110")).unwrap();
    let (ok, _, err) = run(&["index", "--annotation", path(&gff), "--output", path(&kci)]);
    assert!(
        !ok && err.contains("sequence-region exceeds the circular landmark"),
        "{err}"
    );
    assert_eq!(fs::read(kci).unwrap(), contents);
}
