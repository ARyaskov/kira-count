use std::io::Write;
use std::process::{Command, Output, Stdio};

const GTF: &str = "tests/fixtures/genes.gtf";
const HEADER: &str = "@SQ\tSN:chr1\tLN:2000\n";

fn invoke(args: &[&str], records: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    stdin.write_all(records.as_bytes()).unwrap();
    drop(stdin);
    child.wait_with_output().unwrap()
}

fn count(records: &str, options: &[&str]) -> Output {
    let mut args = vec!["count", "--annotation", GTF, "--bam", "-"];
    args.extend_from_slice(options);
    invoke(&args, records)
}

fn counts(output: Output, expected: &str) {
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout, expected.as_bytes());
}

fn rejects(output: Output, diagnostic: &str) {
    assert!(!output.status.success(), "{output:?}");
    assert!(output.stdout.is_empty(), "{output:?}");
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(diagnostic),
        "{output:?}"
    );
}

#[test]
fn strict_loci_rejects_oversubscribed_mapping_weights() {
    let primary = "r\t0\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    let secondary = "r\t256\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    for unit in ["fragment", "read", "alignment"] {
        let opts = ["--unit", unit, "--multimapping", "loci"];
        let malformed = format!("{HEADER}{primary}\tNH:i:1\n{secondary}\tNH:i:1\n");
        rejects(
            count(&malformed, &opts),
            "secondary alignment conflicts with NH=1",
        );

        let valid = format!("{HEADER}{primary}\tNH:i:2\tHI:i:1\n{secondary}\tNH:i:2\tHI:i:2\n");
        counts(count(&valid, &opts), "G1\t0.5\nG2\t0.5\n");
        let incomplete = format!("{HEADER}{primary}\tNH:i:2\tHI:i:1\n");
        counts(count(&incomplete, &opts), "G1\t0.5\nG2\t0\n");
    }

    let two_singletons = format!(
        "{HEADER}r\t73\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\tHI:i:1\n\
         r\t137\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n"
    );
    rejects(
        count(&two_singletons, &["--multimapping", "loci"]),
        "more eligible loci than NH",
    );
}

#[test]
fn legacy_and_explicit_native_fractional_modes_share_weight_checks() {
    let primary = "r\t0\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    let secondary = "r\t256\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    let split = "r\t2048\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII";
    let valid =
        format!("{HEADER}{primary}\tNH:i:2\tHI:i:1\n{secondary}\tNH:i:2\tHI:i:2\n{split}\n");
    let repeated_hit = valid.replace("HI:i:2", "HI:i:1");
    let missing_nh = format!("{HEADER}{primary}\n");
    let invalid_secondary = format!("{HEADER}{secondary}\tNH:i:1\n");
    rejects(
        count(
            &invalid_secondary,
            &[
                "--unit",
                "alignment",
                "--multimapping",
                "fractional",
                "--missing-nh",
                "include",
            ],
        ),
        "secondary alignment conflicts with NH=1",
    );

    let legacy = ["--nonunique", "all", "--fractional"];
    let explicit = ["--multimapping", "fractional", "--assignment", "fractional"];
    for opts in [&legacy[..], &explicit[..]] {
        counts(count(&valid, opts), "G1\t0.5\nG2\t0.5\n");
        rejects(count(&repeated_hit, opts), "repeated locus");
        rejects(count(&missing_nh, opts), "positive NH");
        let mut opts = opts.to_vec();
        opts.extend(["--supplementary", "score"]);
        rejects(count(&valid, &opts), "cannot score supplementary");
    }
}

#[test]
fn explicitly_included_missing_nh_cannot_add_an_unbudgeted_weight() {
    let records = format!(
        "{HEADER}r\t73\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\tHI:i:1\n\
         r\t137\tchr1\t910\t30\t4M\t*\t0\t0\tAAAA\tIIII\tHI:i:2\n"
    );
    rejects(
        count(
            &records,
            &["--multimapping", "fractional", "--missing-nh", "include"],
        ),
        "more eligible loci than NH",
    );
    counts(
        count(
            &records,
            &["--multimapping", "fractional", "--missing-nh", "exclude"],
        ),
        "G1\t0.5\nG2\t0\n",
    );
}

const HTSEQ_COUNTERS: &str = concat!(
    "__no_feature\t0\n",
    "__ambiguous\t0\n",
    "__too_low_aQual\t0\n",
    "__not_aligned\t0\n",
    "__alignment_not_unique\t0\n",
);

fn htseq(records: &str, order: &str, options: &[&str]) -> Output {
    let mut args = vec!["htseq", "-f", "sam", "-s", "no", "-r", order];
    args.extend_from_slice(options);
    args.extend(["-", GTF]);
    invoke(&args, records)
}

#[test]
fn htseq_pairs_reciprocal_mates_independently_of_hi() {
    let first = "r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:1";
    let mate = "r\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:1";
    for (hi1, hi2) in [("", ""), ("\tHI:i:1", ""), ("\tHI:i:1", "\tHI:i:2")] {
        for order in ["name", "pos"] {
            let sam = format!("{HEADER}{first}{hi1}\n{mate}{hi2}\n");
            counts(
                htseq(&sam, order, &[]),
                &format!("G1\t1\nG2\t0\n{HTSEQ_COUNTERS}"),
            );
        }
    }
    let incompatible_tlen = format!("{HEADER}{first}\n{}\n", mate.replace("-24", "-20"));
    counts(
        htseq(&incompatible_tlen, "name", &[]),
        &format!("G1\t1\nG2\t0\n{HTSEQ_COUNTERS}"),
    );
    counts(
        htseq(&incompatible_tlen, "pos", &[]),
        &format!("G1\t2\nG2\t0\n{HTSEQ_COUNTERS}"),
    );
}

#[test]
fn htseq_scores_three_reciprocal_loci_without_hi_in_either_order() {
    let first = |pos, next, flag| {
        format!("r\t{flag}\tchr1\t{pos}\t30\t4M\t=\t{next}\t24\tAAAA\tIIII\tNH:i:3\n")
    };
    let second = |pos, next, flag| {
        format!("r\t{flag}\tchr1\t{pos}\t30\t4M\t=\t{next}\t-24\tAAAA\tIIII\tNH:i:3\n")
    };
    let mut records = [
        first(110, 130, 99),
        first(510, 530, 355),
        first(910, 930, 355),
        second(130, 110, 147),
        second(530, 510, 403),
        second(930, 910, 403),
    ];
    let expected = format!(
        "G1\t2\nG2\t1\n{}",
        HTSEQ_COUNTERS.replace("__alignment_not_unique\t0", "__alignment_not_unique\t3")
    );
    for order in ["name", "pos"] {
        for _ in 0..2 {
            let sam = format!("{HEADER}{}", records.concat());
            counts(
                htseq(
                    &sam,
                    order,
                    &["--secondary-alignments", "score", "--nonunique", "all"],
                ),
                &expected,
            );
            records.reverse();
        }
    }
}

#[test]
fn native_reads_take_mate_hit_indices_before_splitting_ends() {
    let records = format!(
        "{HEADER}r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:2\tHI:i:1\n\
         r\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:2\n"
    );
    for (unit, expected) in [("read", "G1\t1\nG2\t0\n"), ("fragment", "G1\t0.5\nG2\t0\n")] {
        counts(
            count(&records, &["--unit", unit, "--multimapping", "loci"]),
            expected,
        );
    }
}

#[test]
fn htseq_classifies_a_pair_touching_an_unannotated_contig_as_no_feature() {
    let records = concat!(
        "@SQ\tSN:chr1\tLN:2000\n@SQ\tSN:chrUn\tLN:100\n",
        "r\t65\tchr1\t110\t30\t4M\tchrUn\t20\t0\tAAAA\tIIII\tNH:i:1\n",
        "r\t145\tchrUn\t20\t30\t4M\tchr1\t110\t0\tAAAA\tIIII\tNH:i:1\n",
    );
    let expected = format!(
        "G1\t0\nG2\t0\n{}",
        HTSEQ_COUNTERS.replace("__no_feature\t0", "__no_feature\t1")
    );
    for mode in ["union", "intersection-nonempty", "intersection-strict"] {
        counts(htseq(records, "pos", &["-m", mode]), &expected);
    }
    counts(count(records, &[]), "G1\t1\nG2\t0\n");

    let both_annotated = format!(
        "{HEADER}r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:1\n\
         r\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:1\n"
    );
    counts(
        htseq(&both_annotated, "pos", &[]),
        &format!("G1\t1\nG2\t0\n{HTSEQ_COUNTERS}"),
    );
}

#[test]
fn native_pairing_rejects_swapped_hit_indices_in_multiple_loci() {
    let records = [
        "r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:2\tHI:i:1\n",
        "r\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:2\tHI:i:2\n",
        "r\t355\tchr1\t910\t30\t4M\t=\t930\t24\tAAAA\tIIII\tNH:i:2\tHI:i:2\n",
        "r\t403\tchr1\t930\t30\t4M\t=\t910\t-24\tAAAA\tIIII\tNH:i:2\tHI:i:1\n",
    ];
    let malformed = format!("{HEADER}{}", records.concat());
    rejects(
        count(&malformed, &["--multimapping", "loci"]),
        "conflicting HI",
    );
    let valid = format!(
        "{HEADER}{}{}{}{}",
        records[3].replace("HI:i:1", "HI:i:2"),
        records[2],
        records[0],
        records[1].replace("HI:i:2", "HI:i:1")
    );
    counts(
        count(&valid, &["--multimapping", "loci"]),
        "G1\t0.5\nG2\t0.5\n",
    );
}

#[test]
fn filtered_hit_indices_do_not_block_coordinate_based_inference() {
    let records = format!(
        "{HEADER}r\t99\tchr1\t110\t30\t4M\t=\t130\t24\tAAAA\tIIII\tNH:i:2\n\
         r\t147\tchr1\t130\t30\t4M\t=\t110\t-24\tAAAA\tIIII\tNH:i:2\n\
         r\t99\tchr1\t910\t30\t4M\t=\t930\t24\tAAAA\tIIII\tNH:i:2\n\
         r\t147\tchr1\t930\t30\t4M\t=\t910\t-24\tAAAA\tIIII\tNH:i:2\n\
         r\t355\tchr1\t1510\t30\t4M\t=\t1530\t24\tAAAA\tIIII\tNH:i:2\tHI:i:1\n"
    );
    counts(
        count(
            &records,
            &["--multimapping", "fractional", "--skip-secondary"],
        ),
        "G1\t0.5\nG2\t0.5\n",
    );
}

#[test]
fn featurecounts_collapses_only_repeated_orphans_at_the_same_position() {
    let dir = std::env::temp_dir().join(format!("kira-orphan-loci-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let input = dir.join("input.sam");
    let output = dir.join("counts.tsv");
    let args = [
        "featurecounts",
        "-p",
        "--countReadPairs",
        "-M",
        "--fraction",
        "-a",
        GTF,
        "-o",
        output.to_str().unwrap(),
        input.to_str().unwrap(),
    ];
    let orphan = "r\t73\tchr1\t110\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:2\tHI:i:1\n";
    let repeated = format!("{HEADER}{}", orphan.repeat(4096));
    std::fs::write(&input, &repeated).unwrap();
    let result = invoke(&args, "");
    assert!(result.status.success(), "{result:?}");
    let table = std::fs::read_to_string(&output).unwrap();
    assert!(
        table
            .lines()
            .any(|line| line.starts_with("G1\t") && line.ends_with("\t0.5"))
    );
    assert!(
        table
            .lines()
            .any(|line| line.starts_with("G2\t") && line.ends_with("\t0"))
    );
    let summary = std::fs::read_to_string(dir.join("counts.tsv.summary")).unwrap();
    assert!(summary.lines().any(|line| line == "Assigned\t1"));

    let changed = repeated.replacen("\t110\t", "\t111\t", 1);
    std::fs::write(&input, changed).unwrap();
    rejects(invoke(&args, ""), "multiple alignments share one end");
    assert_eq!(std::fs::read_to_string(&output).unwrap(), table);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn unpaired_secondary_hits_without_nh_or_hi_are_independent_under_all() {
    let mut untagged = HEADER.to_owned();
    let mut tagged = HEADER.to_owned();
    for (hit, flag, pos) in [(1, 0, 110), (2, 256, 510), (3, 256, 910)] {
        let record = format!("r\t{flag}\tchr1\t{pos}\t60\t4M\t*\t0\t0\tAAAA\tIIII");
        untagged.push_str(&format!("{record}\n"));
        tagged.push_str(&format!("{record}\tNH:i:3\tHI:i:{hit}\n"));
    }
    for unit in ["read", "fragment", "alignment"] {
        for order in ["name", "unsorted"] {
            let opts = [
                "--unit",
                unit,
                "--order",
                order,
                "--multimapping",
                "all",
                "--assignment",
                "none",
            ];
            for input in [&untagged, &tagged] {
                counts(count(input, &opts), "G1\t2\nG2\t1\n");
            }
        }
        counts(
            count(&untagged, &["--unit", unit, "--nonunique", "all"]),
            "G1\t2\nG2\t1\n",
        );
        counts(
            count(
                &untagged,
                &["--unit", unit, "--multimapping", "all", "--skip-secondary"],
            ),
            "G1\t1\nG2\t0\n",
        );
    }
    let split = format!("{untagged}r\t2048\tchr1\t520\t60\t2S2M\t*\t0\t0\tAAAA\tIIII\n");
    for unit in ["read", "fragment"] {
        counts(count(&untagged, &["--unit", unit]), "G1\t0\nG2\t0\n");
        counts(
            count(&split, &["--unit", unit, "--multimapping", "all"]),
            "G1\t2\nG2\t1\n",
        );
    }
}

#[test]
fn secondary_supplementary_segments_cannot_choose_between_untagged_hits() {
    let segment = "r\t2304\tchr1\t920\t60\t2S2M\t*\t0\t0\tAAAA\tIIII\n";
    let hits = concat!(
        "r\t0\tchr1\t110\t60\t4M\t*\t0\t0\tAAAA\tIIII\n",
        "r\t256\tchr1\t510\t60\t4M\t*\t0\t0\tAAAA\tIIII\n",
        "r\t256\tchr1\t910\t60\t2M2S\t*\t0\t0\tAAAA\tIIII\n",
    );
    for records in [
        format!("{HEADER}{hits}{segment}"),
        format!("{HEADER}{segment}{hits}"),
    ] {
        rejects(
            count(&records, &["--multimapping", "all"]),
            "multiple secondary hits without HI",
        );
        counts(
            count(&records, &["--multimapping", "all", "--skip-supplementary"]),
            "G1\t2\nG2\t1\n",
        );
    }
}
