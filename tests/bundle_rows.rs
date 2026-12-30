use std::{fs, process::Command};

#[test]
fn direct_and_indexed_bundles_distinguish_annotation_and_matrix_row_types() {
    let dir = std::env::temp_dir().join(format!("kira-bundle-rows-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let gtf = dir.join("genes.gtf");
    let sam = dir.join("reads.sam");
    fs::write(
        &gtf,
        concat!(
            "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n",
            "chr1\ts\texon\t11\t20\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t2\";\n",
        ),
    )
    .unwrap();
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:100\nr\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
    )
    .unwrap();
    for (group_by, entity, rows) in [("gene_id", "gene", 1), ("transcript_id", "transcript", 2)] {
        let idx = dir.join(format!("{entity}.kci"));
        let built = Command::new(env!("CARGO_BIN_EXE_kira-count"))
            .args(["index", "--group-by", group_by, "--annotation"])
            .arg(&gtf)
            .arg("--output")
            .arg(&idx)
            .output()
            .unwrap();
        assert!(built.status.success(), "{built:?}");
        for (flag, source) in [("--annotation", &gtf), ("--index", &idx)] {
            let bundle = dir.join(format!("{entity}{flag}"));
            let counted = Command::new(env!("CARGO_BIN_EXE_kira-count"))
                .args([
                    "count",
                    "--unit",
                    "alignment",
                    "--group-by",
                    group_by,
                    "--out-format",
                    "mtx-bundle",
                    "--output",
                ])
                .arg(&bundle)
                .arg("--bam")
                .arg(&sam)
                .arg(flag)
                .arg(source)
                .output()
                .unwrap();
            assert!(counted.status.success(), "{counted:?}");
            let meta: serde_json::Value =
                serde_json::from_slice(&fs::read(bundle.join("metadata.json")).unwrap()).unwrap();
            let qc: serde_json::Value =
                serde_json::from_str(&fs::read_to_string(bundle.join("sample_qc.jsonl")).unwrap())
                    .unwrap();
            assert_eq!(qc["templates"], serde_json::Value::Null);
            assert_eq!(qc["feature_assignments"], 1);
            assert_eq!(meta["feature_type"], "exon");
            assert_eq!(meta["annotation_feature_type"], "exon");
            assert_eq!(meta["group_by"], group_by);
            assert_eq!(meta["row_entity"], entity);
            assert_eq!(meta["counting_unit"], "alignment");
            assert_eq!(meta["shape"], serde_json::json!([rows, 1]));
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
