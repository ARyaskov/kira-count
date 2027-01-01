use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

use kira_count::alignment::Reader;
use kira_count::counting::Strandedness;
use kira_count::transcript::{GeneHit, GeneHits, TranscriptIndex, TranscriptScratch};

const FIXTURE: &str = "tests/fixtures/pbmc_transcript";
const SAM: &str = include_str!("fixtures/pbmc_transcript/pbmc.sam");
const GTF: &str = "tests/fixtures/pbmc_transcript/pbmc.gtf";
const OVERLAP: &str = concat!(
    "ENSG00000160223\t0\n",
    "ENSG00000232010\t0\n",
    "ENSG00000235609\t0\n",
    "ENSG00000278932\t1\n",
    "ENSG00000279579\t1\n",
    "ENSG00000281903\t0\n",
);
const TRANSCRIPT: &str = concat!(
    "ENSG00000160223\t0\n",
    "ENSG00000232010\t0\n",
    "ENSG00000235609\t1\n",
    "ENSG00000278932\t0\n",
    "ENSG00000279579\t1\n",
    "ENSG00000281903\t0\n",
);
const COMPLETE_HITS: &str = concat!(
    "ENSG00000160223\t1\n",
    "ENSG00000232010\t1\n",
    "ENSG00000235609\t1\n",
    "ENSG00000278932\t0\n",
    "ENSG00000279579\t1\n",
    "ENSG00000281903\t0\n",
);

fn count(sam: &str, options: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-count"))
        .args([
            "count",
            "--annotation",
            GTF,
            "--bam",
            "-",
            "--unit",
            "read",
            "--stranded",
            "forward",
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
        .write_all(sam.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

fn assert_counts(output: Output, expected: &str) {
    assert!(output.status.success(), "{output:?}");
    assert_eq!(String::from_utf8(output.stdout).unwrap(), expected);
}

fn assert_failure(output: Output, why: &str) {
    assert!(
        !output.status.success() && output.stdout.is_empty(),
        "{output:?}"
    );
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(why),
        "{output:?}"
    );
}

#[test]
fn pbmc_matches_named_star_solo_genes_through_the_cli() {
    assert_counts(count(SAM, &[]), OVERLAP);
    let transcript = ["--annotation-policy", "transcript"];
    assert_counts(count(SAM, &transcript), TRANSCRIPT);
    let complete_hits = ["--annotation-policy", "transcript", "--resolve-gene-hits"];
    assert_counts(count(SAM, &complete_hits), COMPLETE_HITS);
    let mut lines = SAM.lines().collect::<Vec<_>>();
    lines[2..].reverse();
    assert_counts(
        count(&(lines.join("\n") + "\n"), &complete_hits),
        COMPLETE_HITS,
    );
}

#[test]
fn pbmc_requires_all_hits_and_consistent_primary_metadata() {
    let complete_hits = ["--annotation-policy", "transcript", "--resolve-gene-hits"];
    let missing_hit = SAM
        .lines()
        .filter(|line| !line.starts_with("a\t272"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    assert_failure(
        count(&missing_hit, &complete_hits),
        "incomplete or duplicate NH/HI set",
    );
    for (from, to, diagnostic) in [
        ("NH:i:2\tHI:i:2", "NH:i:2\tHI:i:1", "duplicate NH/HI"),
        ("NH:i:2\tHI:i:2", "NH:i:3\tHI:i:2", "inconsistent NH"),
        ("NH:i:2\tHI:i:2", "NH:i:2", "HI must be present"),
        ("a\t272", "a\t16", "multiple primary"),
        ("a\t272", "a\t273", "single-end"),
    ] {
        assert_failure(count(&SAM.replace(from, to), &complete_hits), diagnostic);
    }
    let with_supplementary = format!(
        "{SAM}{}",
        SAM.lines()
            .find(|r| r.starts_with("a\t272"))
            .unwrap()
            .replace("a\t272", "a\t2064")
            + "\n"
    );
    assert_counts(count(&with_supplementary, &complete_hits), COMPLETE_HITS);
}

#[test]
fn pbmc_public_index_and_hit_accumulator_agree_with_labeled_reads() {
    let tx = TranscriptIndex::from_gtf(Path::new(GTF), None).unwrap();
    let path = Path::new(FIXTURE).join("pbmc.sam");
    let mut reader = Reader::open(Some(&path), None, false).unwrap();
    let header = reader.header.clone();
    let mut scratch = TranscriptScratch::default();
    let mut bytes = Vec::new();
    let mut hits = GeneHits::default();
    while let Some(record) = reader.next_record(&mut bytes).unwrap() {
        let evidence = tx
            .assign(&header, Strandedness::Forward, &record, &mut scratch)
            .unwrap();
        match record.qname.as_str() {
            "a" => hits.push(&record, evidence).unwrap(),
            "partial" => assert_eq!(evidence, GeneHit::Missing),
            "splice" => {
                assert_eq!(evidence, GeneHit::Unique("ENSG00000279579"));
                let mut off_boundary = record.clone();
                *off_boundary.pos.as_mut().unwrap() += 1;
                let wrong = tx
                    .assign(&header, Strandedness::Forward, &off_boundary, &mut scratch)
                    .unwrap();
                assert_eq!(wrong, GeneHit::Missing);
            }
            "reverse" => assert_eq!(evidence, GeneHit::Unique("ENSG00000235609")),
            _ => {}
        }
    }
    assert_eq!(
        hits.finish("a").unwrap(),
        GeneHit::Unique("ENSG00000160223")
    );
}
