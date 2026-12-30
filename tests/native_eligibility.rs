use std::io::Write;
use std::process::{Command, Output, Stdio};

fn count(records: &str, options: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args([
            "count",
            "--annotation",
            "tests/fixtures/genes.gtf",
            "--bam",
            "-",
        ])
        .args(options)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(records.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

fn check(records: &str, options: &[&str], expected: &str) {
    let out = count(records, options);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(out.stdout, expected.as_bytes(), "{options:?}");
}

#[test]
fn distinguish_missing_evidence_from_observed_secondary_hits() {
    let records = "r\t0\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\nr\t256\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII\n";
    check(records, &[], "G1\t0\nG2\t0\n");
    check(records, &["--missing-nh", "include"], "G1\t1\nG2\t1\n");
    check(records, &["--skip-secondary"], "G1\t1\nG2\t0\n");
    check(records, &["--unit", "alignment"], "G1\t1\nG2\t0\n");
    assert!(
        String::from_utf8(count(records, &[]).stderr)
            .unwrap()
            .contains("without complete NH")
    );
}

#[test]
fn headerless_mate_on_unannotated_reference_preserves_strict_coverage() {
    let pair = "x\t65\tchr1\t110\t30\t4M\tchr2\t10\t0\tAAAA\tIIII\nx\t129\tchr2\t10\t30\t4M\tchr1\t110\t0\tAAAA\tIIII\n";
    for header in ["", "@SQ\tSN:chr2\tLN:1000\n@SQ\tSN:chr1\tLN:2000\n"] {
        let records = format!("{header}{pair}");
        check(
            &records,
            &["--mode", "intersection-strict"],
            "G1\t0\nG2\t0\n",
        );
        for mode in ["union", "intersection-nonempty"] {
            check(&records, &["--mode", mode], "G1\t1\nG2\t0\n");
        }
    }
}

#[test]
fn strict_evidence_is_only_required_for_eligible_mappings() {
    let records = "r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:1\nr\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:1\nr\t355\tchr1\t910\t2\t4M\t=\t130\t0\tAAAA\tIIII\nr\t355\tchr1\t930\t2\t4M\t=\t130\t0\tAAAA\tIIII\tNH:i:2\n";
    for opt in ["--skip-secondary", "--primary-only"] {
        check(records, &[opt, "--missing-nh", "error"], "G1\t1\nG2\t0\n");
        check(records, &[opt, "--multimapping", "loci"], "G1\t1\nG2\t0\n");
    }
    check(
        records,
        &[
            "--unit",
            "alignment",
            "--min-mapq",
            "10",
            "--missing-nh",
            "error",
        ],
        "G1\t2\nG2\t0\n",
    );
    let excluded = "r\t65\tchr1\t110\t30\t4M\t=\t140\t34\tAAAA\tIIII\n";
    for flags in [
        &["--require-proper-pair"][..],
        &["--min-fragment-len", "50"][..],
    ] {
        let mut options = vec!["--missing-nh", "error"];
        options.extend_from_slice(flags);
        check(excluded, &options, "G1\t0\nG2\t0\n");
    }
    assert!(!count(records, &["--missing-nh", "error"]).status.success());
    assert!(!count(records, &["--multimapping", "loci"]).status.success());
}

#[test]
fn supplementary_segments_are_not_independent_loci() {
    let records = "r\t0\tchr1\t110\t30\t4M4S\t*\t0\t0\tAAAAAAAA\t*\tNH:i:1\nr\t2048\tchr1\t130\t30\t4S4M\t*\t0\t0\tAAAAAAAA\t*\tNH:i:1\n";
    check(records, &["--multimapping", "loci"], "G1\t1\nG2\t0\n");
    let bad = count(
        records,
        &["--multimapping", "loci", "--supplementary", "score"],
    );
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("supplementary"));
}

#[test]
fn incomplete_hit_index_needs_a_unique_reciprocal_mate() {
    let first = "r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:1\tHI:i:1\n";
    let second = "r\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:1\n";
    let conflict = format!("{first}{}\tHI:i:2\n", second.trim_end());
    assert!(!count(&conflict, &[]).status.success());
    for pair in [format!("{first}{second}"), format!("{second}{first}")] {
        check(&pair, &["--order", "name"], "G1\t1\nG2\t0\n");
        check(&pair, &["--multimapping", "loci"], "G1\t1\nG2\t0\n");
        check(&pair, &["--unit", "read"], "G1\t2\nG2\t0\n");
    }
    for bad in [
        format!("{first}{first}{second}"),
        format!("{first}{}", second.replace("=\t110", "=\t120")),
    ] {
        let out = count(&bad, &[]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("unique reciprocal"));
    }
}

#[test]
fn fractional_mapping_requires_evidence_and_conserves_weight() {
    let opts = ["--multimapping", "fractional"];
    let a = "r\t0\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    let b = "r\t256\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    let supplementary = "r\t2048\tchr1\t930\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\n";
    let missing = format!("{a}\n{b}\n");
    let valid = format!("{a}\tNH:i:2\n{b}\tNH:i:2\n{supplementary}");
    for unit in ["fragment", "read", "alignment"] {
        let options = ["--unit", unit, opts[0], opts[1]];
        assert!(!count(&missing, &options).status.success());
        assert!(
            !count(&valid.replace("NH:i:2", "NH:i:1"), &options)
                .status
                .success()
        );
        check(&valid, &options, "G1\t0.5\nG2\t0.5\n");
    }
    check(
        &missing,
        &["--multimapping", "fractional", "--missing-nh", "exclude"],
        "G1\t0\nG2\t0\n",
    );
    assert!(
        !count(&valid.replace("NH:i:2", "NH:i:1"), &opts)
            .status
            .success()
    );
}

#[test]
fn discordance_survives_unit_splitting() {
    let observed = "r\t65\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\nr\t129\tchr1\t130\t30\t4M\t*\t0\t0\tAAAA\tIIII\n";
    for policy in ["error", "exclude"] {
        check(observed, &["--discordant", policy], "G1\t1\nG2\t0\n");
    }
    let rec = "@SQ\tSN:chr1\tLN:2000\n@SQ\tSN:chr2\tLN:2000\nr\t65\tchr1\t110\t30\t4M\tchr2\t130\t0\tAAAA\tIIII\n";
    for unit in ["fragment", "alignment", "read"] {
        for mate in ["chr2", "*"] {
            let sam = rec.replace("\tchr2\t130", &format!("\t{mate}\t130"));
            check(
                &sam,
                &["--unit", unit, "--discordant", "exclude"],
                "G1\t0\nG2\t0\n",
            );
            assert!(
                !count(&sam, &["--unit", unit, "--discordant", "error"])
                    .status
                    .success()
            );
        }
        check(
            &rec.replace("\tchr2\t130", "\t=\t130"),
            &["--unit", unit, "--discordant", "error"],
            "G1\t1\nG2\t0\n",
        );
    }
}

#[test]
fn paired_alternatives_without_hit_indices_use_reciprocal_positions() {
    let reads = concat!(
        "p\t99\tchr1\t110\t40\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:2\n",
        "p\t99\tchr1\t910\t40\t4M\t=\t930\t24\tAAAA\tIIII\tNH:i:2\n",
        "p\t147\tchr1\t930\t40\t4M\t=\t910\t-24\tAAAA\tIIII\tNH:i:2\n",
        "p\t147\tchr1\t130\t40\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:2\n",
    );
    check(
        reads,
        &["--multimapping", "fractional"],
        "G1\t0.5\nG2\t0.5\n",
    );
    assert!(!count(reads, &["--multimapping", "loci"]).status.success());
}

#[test]
fn cli_group_quota_does_not_block_record_streaming() {
    let sam = "r\t0\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\n".repeat(2);
    let limited = count(
        &sam,
        &["--order", "name", "--max-records-per-template", "1"],
    );
    assert!(!limited.status.success());
    assert!(String::from_utf8_lossy(&limited.stderr).contains("template limit"));
    check(
        &sam,
        &["--unit", "alignment", "--max-records-per-template", "1"],
        "G1\t2\nG2\t0\n",
    );
}

#[test]
fn invalid_counting_plans_fail_before_opening_alignments() {
    for (args, reason) in [
        (
            &["--min-fragment-len", "500", "--max-fragment-len", "100"][..],
            "minimum fragment length",
        ),
        (&["--bam", "-"][..], "stdin may only be used once"),
        (
            &["--multimapping", "fractional", "--supplementary", "score"][..],
            "supplementary",
        ),
    ] {
        let out = count("", args);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
    }
}
