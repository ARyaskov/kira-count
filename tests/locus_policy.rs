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
