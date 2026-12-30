//! End-to-end CLI tests against the real binary.
//!
//! Text fixtures live in `tests/fixtures/`; the BAM and the corrupt KCI
//! files are generated at test time from the same fixture reads so SAM and
//! BAM inputs stay equivalent by construction.

use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_kira-count");

/// Process-unique temporary directory, removed on drop.
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("kira-cli-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create temp dir");
        Self(dir)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join(name)
}

fn path_text(path: &Path) -> String {
    path.to_string_lossy().into_owned()
}

/// Runs the real binary; returns (exit code, stdout, stderr).
fn run_cli(args: &[&str]) -> (i32, String, String) {
    let output = Command::new(BIN)
        .args(args)
        .output()
        .expect("spawn kira-count");
    (
        output.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

fn assert_success(code: i32, stderr: &str, context: &str) {
    assert_eq!(code, 0, "{context} failed: {stderr}");
}

/// One BGZF member wrapping `data`, per the BGZF specification.
fn bgzf_block(data: &[u8]) -> Vec<u8> {
    use flate2::Compression;
    use flate2::write::DeflateEncoder;

    let mut compressed = Vec::new();
    {
        let mut encoder = DeflateEncoder::new(&mut compressed, Compression::fast());
        encoder.write_all(data).expect("deflate write");
        encoder.finish().expect("deflate finish");
    }
    let total = 18 + compressed.len() + 8;
    let bsize = (total - 1) as u16;
    let mut out = Vec::with_capacity(total);
    out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff]);
    out.extend_from_slice(&6u16.to_le_bytes());
    out.extend_from_slice(b"BC");
    out.extend_from_slice(&2u16.to_le_bytes());
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&compressed);
    out.extend_from_slice(&crc32fast::hash(data).to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

/// Canonical 28-byte BGZF EOF marker block.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// BAM 4-bit base packing (first base in the high nibble).
fn packed_seq(seq: &str) -> Vec<u8> {
    let nibble = |c: char| -> u8 {
        match c {
            'A' => 1,
            'C' => 2,
            'G' => 4,
            'T' => 8,
            _ => 15,
        }
    };
    let mut chars = seq.chars();
    let mut out = Vec::with_capacity(seq.len().div_ceil(2));
    while let Some(first) = chars.next() {
        let second = chars.next();
        out.push(nibble(first) << 4 | second.map_or(0, nibble));
    }
    out
}

fn cigar_op_code(op: char) -> u8 {
    match op {
        'M' => 0,
        'I' => 1,
        'D' => 2,
        'N' => 3,
        'S' => 4,
        'H' => 5,
        'P' => 6,
        '=' => 7,
        'X' => 8,
        other => panic!("unsupported CIGAR op {other}"),
    }
}

/// Parses a simple `50M2N10M`-style CIGAR into `(length, bam_code)` ops.
fn parse_cigar(text: &str) -> Vec<(u32, u8)> {
    let mut ops = Vec::new();
    let mut number = String::new();
    for c in text.chars() {
        if c.is_ascii_digit() {
            number.push(c);
            continue;
        }
        let len: u32 = number.parse().expect("cigar op length");
        number.clear();
        ops.push((len, cigar_op_code(c)));
    }
    ops
}

/// Encodes one SAM alignment line as a raw BAM record block. Handles
/// exactly what the fixtures contain: `NH:i:...` aux tags only.
fn bam_record_from_sam_line(line: &str, refs: &[(String, u32)]) -> Vec<u8> {
    let fields: Vec<&str> = line.split('\t').collect();
    assert!(fields.len() >= 11, "fixture SAM line: {line}");
    let qname = fields[0];
    let flag: u16 = fields[1].parse().expect("flag");
    let ref_id: i32 = if fields[2] == "*" {
        -1
    } else {
        refs.iter()
            .position(|(name, _)| name == fields[2])
            .expect("fixture reference") as i32
    };
    let pos: i32 = if fields[3] == "*" {
        -1
    } else {
        fields[3].parse::<i32>().expect("pos") - 1
    };
    let mapq: u8 = fields[4].parse().expect("mapq");
    let cigar = if fields[5] == "*" {
        Vec::new()
    } else {
        parse_cigar(fields[5])
    };
    let mate_ref_id: i32 = if fields[6] == "=" {
        ref_id
    } else if fields[6] == "*" {
        -1
    } else {
        refs.iter()
            .position(|(name, _)| name == fields[6])
            .expect("fixture mate reference") as i32
    };
    let mate_pos: i32 = if fields[7] == "*" || fields[7] == "0" {
        -1
    } else {
        fields[7].parse::<i32>().expect("mate pos") - 1
    };
    let tlen: i32 = fields[8].parse().expect("tlen");
    let seq = fields[9];
    let qual = fields[10];

    let mut body = Vec::new();
    body.extend_from_slice(&ref_id.to_le_bytes());
    body.extend_from_slice(&pos.to_le_bytes());
    body.push(qname.len() as u8 + 1);
    body.push(mapq);
    body.extend_from_slice(&0u16.to_le_bytes()); // bin
    body.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    body.extend_from_slice(&flag.to_le_bytes());
    body.extend_from_slice(&(seq.len() as i32).to_le_bytes());
    body.extend_from_slice(&mate_ref_id.to_le_bytes());
    body.extend_from_slice(&mate_pos.to_le_bytes());
    body.extend_from_slice(&tlen.to_le_bytes());
    body.extend_from_slice(qname.as_bytes());
    body.push(0);
    for (len, code) in &cigar {
        body.extend_from_slice(&((len << 4) | u32::from(*code)).to_le_bytes());
    }
    body.extend_from_slice(&packed_seq(seq));
    for base in qual.bytes() {
        body.push(base - b'!');
    }
    for aux in &fields[11..] {
        let mut parts = aux.splitn(3, ':');
        let (Some(tag), Some(ty), Some(value)) = (parts.next(), parts.next(), parts.next()) else {
            continue;
        };
        if tag == "NH" && ty == "i" {
            body.extend_from_slice(b"NH");
            body.push(b'i');
            let nh: i32 = value.parse().expect("nh");
            body.extend_from_slice(&nh.to_le_bytes());
        }
    }
    let mut block = (body.len() as u32).to_le_bytes().to_vec();
    block.extend_from_slice(&body);
    block
}

/// Encodes SAM text (same reads as the fixture) as BGZF-compressed BAM.
fn sam_to_bam(sam: &str) -> Vec<u8> {
    let mut header_text = String::new();
    let mut refs: Vec<(String, u32)> = Vec::new();
    let mut records = Vec::new();
    for line in sam.lines() {
        if line.starts_with('@') {
            header_text.push_str(line);
            header_text.push('\n');
            if let Some(rest) = line.strip_prefix("@SQ") {
                let mut name = None;
                let mut length = 0u32;
                for field in rest.split('\t') {
                    if let Some(value) = field.strip_prefix("SN:") {
                        name = Some(value.to_string());
                    }
                    if let Some(value) = field.strip_prefix("LN:") {
                        length = value.parse().expect("LN");
                    }
                }
                if let Some(name) = name {
                    refs.push((name, length));
                }
            }
            continue;
        }
        records.push(bam_record_from_sam_line(line, &refs));
    }

    let mut payload = Vec::new();
    payload.extend_from_slice(b"BAM\x01");
    payload.extend_from_slice(&(header_text.len() as u32).to_le_bytes());
    payload.extend_from_slice(header_text.as_bytes());
    payload.extend_from_slice(&(refs.len() as u32).to_le_bytes());
    for (name, length) in &refs {
        payload.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
        payload.extend_from_slice(name.as_bytes());
        payload.push(0);
        payload.extend_from_slice(&length.to_le_bytes());
    }
    for record in &records {
        payload.extend_from_slice(record);
    }
    let mut out = bgzf_block(&payload);
    out.extend_from_slice(&BGZF_EOF);
    out
}

fn count_args(bam: &str, annotation: &str, output: &Path) -> Vec<String> {
    vec![
        "count".to_string(),
        "--bam".to_string(),
        bam.to_string(),
        "--annotation".to_string(),
        annotation.to_string(),
        "--output".to_string(),
        path_text(output),
    ]
}

fn run_count_cli(bam: &str, annotation: &str, output: &Path) -> (i32, String, String) {
    let args: Vec<String> = count_args(bam, annotation, output);
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    run_cli(&args)
}

/// SAM and the equivalent BAM must produce byte-identical counts.
#[test]
fn count_sam_and_bam_agree() {
    let tmp = TempDir::new("sam-bam");
    let sam = fixture("reads.sam");
    let bam = tmp.path().join("reads.bam");
    let sam_text = fs::read_to_string(&sam).expect("fixture sam");
    fs::write(&bam, sam_to_bam(&sam_text)).expect("write bam");

    let out_sam = tmp.path().join("sam.tsv");
    let out_bam = tmp.path().join("bam.tsv");
    let gtf = path_text(&fixture("genes.gtf"));
    let (code, _, stderr) = run_count_cli(&path_text(&sam), &gtf, &out_sam);
    assert_success(code, &stderr, "count on sam");
    let args: Vec<String> = count_args(&path_text(&bam), &gtf, &out_bam);
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let (code, _, stderr) = run_cli(&args);
    assert_success(code, &stderr, "count on bam");

    assert_eq!(
        fs::read_to_string(&out_sam).expect("sam output"),
        fs::read_to_string(&out_bam).expect("bam output"),
    );
}

/// The reads.sam fixture must be spec-valid SAM: for every record the SEQ
/// and QUAL lengths match the CIGAR query span (M/I/S/=/X). Real
/// HTSeq-count 2.0.5 reads 0 records from a SAM whose SEQ/QUAL do not
/// match its CIGAR.
#[test]
fn fixture_reads_sam_is_spec_valid() {
    let sam = fs::read_to_string(fixture("reads.sam")).expect("fixture sam");
    for line in sam.lines().filter(|l| !l.starts_with('@')) {
        let fields: Vec<&str> = line.split('\t').collect();
        assert!(fields.len() >= 11, "fixture SAM line: {line}");
        let query_len: usize = parse_cigar(fields[5])
            .iter()
            .filter(|(_, code)| matches!(code, 0 | 1 | 4 | 7 | 8)) // M I S = X
            .map(|(len, _)| usize::try_from(*len).expect("cigar length"))
            .sum();
        assert_eq!(fields[9].len(), query_len, "SEQ vs CIGAR: {line}");
        assert_eq!(fields[10].len(), query_len, "QUAL vs CIGAR: {line}");
    }
}

/// Thread counts must not change a single byte of the output.
#[test]
fn count_is_deterministic_across_thread_counts() {
    let tmp = TempDir::new("threads");
    let sam = path_text(&fixture("reads.sam"));
    let gtf = path_text(&fixture("genes.gtf"));
    let mut outputs = Vec::new();
    for threads in ["1", "2", "4", "8"] {
        let out = tmp.path().join(format!("out-{threads}.tsv"));
        let (code, _, stderr) = run_cli(&[
            "count",
            "--threads",
            threads,
            "--bam",
            &sam,
            "--annotation",
            &gtf,
            "--output",
            &path_text(&out),
        ]);
        assert_success(code, &stderr, "count with threads");
        outputs.push(fs::read(&out).expect("output bytes"));
    }
    for output in outputs.iter().skip(1) {
        assert_eq!(&outputs[0], output, "outputs differ across thread counts");
    }
}

/// `htseq` stdout must be exactly the feature counts plus the five
/// special counters in fixed order, with or without --verbose.
#[test]
fn htseq_stdout_is_clean_and_ordered() {
    let sam = path_text(&fixture("reads.sam"));
    let gtf = path_text(&fixture("genes.gtf"));
    let expected = concat!(
        "G1\t3\n",
        "G2\t0\n",
        "__no_feature\t2\n",
        "__ambiguous\t0\n",
        "__too_low_aQual\t0\n",
        "__not_aligned\t0\n",
        "__alignment_not_unique\t0\n",
    );
    let (code, stdout, stderr) = run_cli(&["htseq", &sam, &gtf]);
    assert_success(code, &stderr, "htseq");
    assert_eq!(stdout, expected);
    // --verbose must only add stderr diagnostics.
    let (code, stdout_verbose, _) = run_cli(&["--verbose", "htseq", &sam, &gtf]);
    assert_success(code, "", "htseq --verbose");
    assert_eq!(stdout_verbose, expected);
}

/// HTSeq 2.0.5 grounding: with `-a 10`, `255 < 10` is false, so a read
/// whose MAPQ is unavailable (255) still counts. kira parses MAPQ 255 to
/// `None`, and `None` must pass the filter the same way. Regression: the
/// filter compared `unwrap_or(0)` and sent such reads to
/// `__too_low_aQual`. Verified against a live HTSeq 2.0.5 run.
#[test]
fn htseq_counts_mapq_255_through_minaqual() {
    let tmp = TempDir::new("mapq255");
    let gtf = path_text(&fixture("genes.gtf"));
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let expected = concat!(
        "G1\t1\n",
        "G2\t0\n",
        "__no_feature\t0\n",
        "__ambiguous\t0\n",
        "__too_low_aQual\t0\n",
        "__not_aligned\t0\n",
        "__alignment_not_unique\t0\n",
    );
    for mapq in ["255", "30"] {
        let sam = tmp.path().join(format!("mapq-{mapq}.sam"));
        fs::write(
            &sam,
            format!(
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4000\nr1\t0\tchr1\t101\t{mapq}\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
        )
        .expect("write sam");
        let (code, stdout, stderr) = run_cli(&["htseq", &path_text(&sam), &gtf]);
        assert_success(code, &stderr, "htseq");
        assert_eq!(stdout, expected, "MAPQ {mapq}");
    }
}

/// `--nonunique fraction` must print fractional counts, not silently
/// round down to the integer vector.
///
/// Verified against a live HTSeq 2.0.5 run: read `m1` has NH=2, one locus
/// inside G1 (chr1:101, 50 bases) and one intergenic locus; the same shape
/// holds for `m2` and G2. HTSeq scores each single-end record
/// independently and accounts every NH>1 record in
/// `__alignment_not_unique` regardless of `--nonunique`, so the
/// `--nonunique fraction` run yields G1 1, G2 1, `__no_feature` 2 and
/// `__alignment_not_unique` 4 (the two intergenic NH=2 loci are scored
/// into `__no_feature`, fractionally at full weight). Default output (no
/// --nonunique) must stay integer: multimappers are dropped and
/// accounted (`__alignment_not_unique` = 4).
#[test]
fn nonunique_fraction_prints_fractional_counts() {
    let tmp = TempDir::new("nonunique-fraction");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\ttest\texon\t901\t1100\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
        ),
    )
    .expect("write gtf");
    let sam = tmp.path().join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "m1\t0\tchr1\t101\t30\t50M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNH:i:2\n",
            "m1\t0\tchr1\t2001\t30\t50M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNH:i:2\n",
            "m2\t0\tchr1\t901\t30\t50M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNH:i:2\n",
            "m2\t0\tchr1\t3001\t30\t50M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNH:i:2\n",
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    let (code, stdout, stderr) = run_cli(&["htseq", "--nonunique", "fraction", &sam, &gtf]);
    assert_success(code, &stderr, "htseq --nonunique fraction");
    assert_eq!(
        stdout,
        concat!(
            "G1\t1\n",
            "G2\t1\n",
            "__no_feature\t2\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t4\n",
        )
    );

    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &gtf,
        "--nonunique",
        "fraction",
    ]);
    assert_success(code, &stderr, "count --nonunique fraction");
    assert!(stdout.contains("G1\t1\n"), "{stdout}");
    assert!(stdout.contains("G2\t1\n"), "{stdout}");

    // Default policy: same fixture without --nonunique stays integer-only.
    // Every NH>1 record is dropped and accounted, so both genes stay 0.
    let (code, stdout, stderr) = run_cli(&["htseq", &sam, &gtf]);
    assert_success(code, &stderr, "htseq default");
    assert_eq!(
        stdout,
        concat!(
            "G1\t0\n",
            "G2\t0\n",
            "__no_feature\t0\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t4\n",
        )
    );
    assert!(
        !stdout.contains('.'),
        "default htseq output must stay integer: {stdout}"
    );
}

/// HTSeq 2.0.5 grounding (executed live): secondary alignments (flag
/// 256) are ignored, every NH>1 record is accounted in
/// `__alignment_not_unique` regardless of `--nonunique` and is scored
/// (fractionally under `fraction`), and single-end records are scored
/// INDEPENDENTLY — no QNAME merging of same-QNAME NH>1 siblings. `m1`
/// has a primary NH=2 locus inside G1 plus an intergenic NH=2 sibling;
/// the unique paired fragment adds one G1 count; the secondary record
/// overlapping G2 must not be scored at all. Rejects the pre-fix
/// behavior (QNAME-merged m1: NU 0, NF 0), an incomplete fix without
/// the single-end split (NU 1, NF 0) and one that scores secondaries
/// (G2 1) or splits paired records (NF 2).
#[test]
fn htseq_multimapper_secondary_and_single_end_accounting() {
    let tmp = TempDir::new("htseq-multimapper");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\ttest\texon\t901\t1100\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
        ),
    )
    .expect("write gtf");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam = tmp.path().join("multimapper.sam");
    fs::write(
        &sam,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:4000\n",
                // Primary NH=2 in G1 and intergenic NH=2 sibling under
                // the same QNAME: each single-end record is scored on
                // its own and accounted in __alignment_not_unique.
                "m1\t0\tchr1\t101\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
                "m1\t0\tchr1\t2001\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
                // Unique paired fragment: read1 in G1, read2 intergenic;
                // paired records must stay grouped as one unit.
                "pair\t99\tchr1\t101\t30\t50M\t=\t2001\t1901\t{seq}\t{qual}\tNH:i:1\n",
                "pair\t147\tchr1\t2001\t30\t50M\t=\t101\t-1901\t{seq}\t{qual}\tNH:i:1\n",
                // Secondary alignment (flag 256) inside G2: ignored by
                // HTSeq 2.0.5, never scored.
                "sec\t256\tchr1\t901\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    // --nonunique fraction: G1 = m1 primary (1.0) + grouped pair (1.0),
    // the intergenic NH>1 sibling lands in __no_feature, both m1
    // records are accounted in __alignment_not_unique, and the
    // secondary record contributes nothing.
    let (code, stdout, stderr) = run_cli(&["htseq", "--nonunique", "fraction", &sam, &gtf]);
    assert_success(code, &stderr, "htseq --nonunique fraction");
    assert_eq!(
        stdout,
        concat!(
            "G1\t2\n",
            "G2\t0\n",
            "__no_feature\t1\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t2\n",
        )
    );

    // Default policy: NH>1 records are dropped but still accounted;
    // only the unique pair is scored and the secondary stays unscored.
    let (code, stdout, stderr) = run_cli(&["htseq", &sam, &gtf]);
    assert_success(code, &stderr, "htseq default");
    assert_eq!(
        stdout,
        concat!(
            "G1\t1\n",
            "G2\t0\n",
            "__no_feature\t0\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t2\n",
        )
    );
}

/// Contrast with the HTSeq fix above: the featureCounts `--fraction`
/// semantics keep the `1/(n*nh)` weight, so a unit with NH=2 still
/// contributes 0.5 to its single distinct feature. `--nonunique all` only
/// prevents the multimapper drop; the division comes from `--fraction`.
#[test]
fn feature_fraction_keeps_nh_division() {
    let tmp = TempDir::new("fraction-nh");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        "chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    )
    .expect("write gtf");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam = tmp.path().join("frac-nh.sam");
    fs::write(
        &sam,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4000\nr1\t0\tchr1\t101\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
        ),
    )
    .expect("write sam");
    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--bam",
        &path_text(&sam),
        "--annotation",
        &path_text(&gtf),
        "--nonunique",
        "all",
        "--fractional",
    ]);
    assert_success(code, &stderr, "count --fractional");
    assert!(stdout.contains("G1\t0.5\n"), "{stdout}");
}

/// HTSeq 2.0.5 grounding (count_features_per_file.py
/// `_update_feature_set_counts`): with `--nonunique fraction`, a unit
/// overlapping N>1 distinct features contributes 1/N to EACH of them AND
/// still records `__ambiguous`. Pre-fix regression: the engine returned a
/// bare ambiguous with empty contributions, so both genes got 0.
#[test]
fn nonunique_fraction_counts_fractionally_across_multi_feature_overlap() {
    let tmp = TempDir::new("nonunique-fraction-overlap");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\ttest\texon\t201\t400\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
        ),
    )
    .expect("write gtf");
    let sam = tmp.path().join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            // No NH tag: a unique alignment covering 200-259, inside the
            // G1/G2 overlap; hand calc 1/len(fs) = 1/2 = 0.5 per gene.
            "q1\t0\tchr1\t200\t30\t60M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    let (code, stdout, stderr) = run_cli(&["htseq", "--nonunique", "fraction", &sam, &gtf]);
    assert_success(code, &stderr, "htseq --nonunique fraction");
    assert_eq!(
        stdout,
        concat!(
            "G1\t0.5\n",
            "G2\t0.5\n",
            "__no_feature\t0\n",
            "__ambiguous\t1\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t0\n",
        )
    );

    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &gtf,
        "--nonunique",
        "fraction",
    ]);
    assert_success(code, &stderr, "count --nonunique fraction");
    assert!(stdout.contains("G1\t0.5\n"), "{stdout}");
    assert!(stdout.contains("G2\t0.5\n"), "{stdout}");
}

/// `featurecounts` writes the count table and the `.summary` file.
#[test]
fn featurecounts_writes_table_and_summary() {
    let tmp = TempDir::new("featurecounts");
    let sam = path_text(&fixture("reads.sam"));
    let gtf = path_text(&fixture("genes.gtf"));
    let counts = tmp.path().join("counts.txt");
    let (code, _, stderr) =
        run_cli(&["featurecounts", "-a", &gtf, "-o", &path_text(&counts), &sam]);
    assert_success(code, &stderr, "featurecounts");

    let table = fs::read_to_string(&counts).expect("counts.txt");
    assert!(table.starts_with("# Program:"), "{table}");
    let header = table
        .lines()
        .find(|line| line.starts_with("Geneid\t"))
        .expect("header line");
    assert!(header.contains(&format!("Length\t{sam}")), "{header}");
    // featureCounts 2.1.1 emits `;`-joined PER-EXON metadata columns
    // (executed reference) while `Length` stays the merged union.
    assert!(
        table.contains("G1\tchr1;chr1\t101;501\t300;700\t+;+\t400\t3"),
        "{table}"
    );
    assert!(table.contains("G2\tchr1\t901\t1100\t-\t200\t1"), "{table}");

    let summary = fs::read_to_string(tmp.path().join("counts.txt.summary")).expect("summary");
    let mut lines = summary.lines();
    assert_eq!(
        lines.next(),
        Some(format!("Status\t{sam}").as_str()),
        "{summary}"
    );
    assert_eq!(lines.next(), Some("Assigned\t4"));
    let status_lines: Vec<&str> = lines.collect();
    for label in [
        "Unassigned_Ambiguity",
        "Unassigned_MultiMapping",
        "Unassigned_NoFeatures",
        "Unassigned_Unmapped",
        "Unassigned_MappingQuality",
        "Unassigned_FragmentLength",
        "Unassigned_Duplicate",
        "Unassigned_Secondary",
        "Unassigned_NonSplit",
    ] {
        assert!(
            status_lines.iter().any(|line| line.starts_with(label)),
            "missing {label}"
        );
    }
}

/// featureCounts 2.1.1 grounding (executed on the pinned reference):
/// `-p` ALONE counts READS — every alignment record is its own unit, so
/// two proper pairs yield GP 4 — and only `-p --countReadPairs` counts
/// fragments (GP 2). kira used to count fragments whenever `-p` was
/// present. The reference also EXITS NONZERO on library mismatches:
/// paired-end records without `-p` and `--countReadPairs` on a
/// single-end library. `-p` alone on single-end input stays accepted.
#[test]
fn featurecounts_p_count_read_pairs_unit_and_library_checks() {
    let tmp = TempDir::new("fc-pairs");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        "chr1\ttest\texon\t101\t400\t.\t+\t.\tgene_id \"GP\"; transcript_id \"T\";\n",
    )
    .expect("write gtf");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let pe = tmp.path().join("pe.sam");
    fs::write(
        &pe,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:5000\n",
                "fragA\t99\tchr1\t110\t30\t50M\t=\t210\t150\t{seq}\t{qual}\tNH:i:1\n",
                "fragA\t147\tchr1\t210\t30\t50M\t=\t110\t-150\t{seq}\t{qual}\tNH:i:1\n",
                "fragB\t99\tchr1\t120\t30\t50M\t=\t220\t150\t{seq}\t{qual}\tNH:i:1\n",
                "fragB\t147\tchr1\t220\t30\t50M\t=\t120\t-150\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write pe sam");
    let se = tmp.path().join("se.sam");
    fs::write(
        &se,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:5000\nr1\t0\tchr1\t110\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write se sam");
    let pe = path_text(&pe);
    let se = path_text(&se);
    let gtf = path_text(&gtf);

    // `-p` alone counts reads: 4 records -> GP 4.
    let out = tmp.path().join("p-only.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-p",
        "-a",
        &gtf,
        "-o",
        &path_text(&out),
        &pe,
    ]);
    assert_success(code, &stderr, "featurecounts -p");
    let table = fs::read_to_string(&out).expect("p-only counts");
    assert!(table.contains("GP\tchr1\t101\t400\t+\t300\t4"), "{table}");

    // `-p --countReadPairs` counts fragments: 2 pairs -> GP 2.
    let out = tmp.path().join("p-countpairs.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-p",
        "--countReadPairs",
        "-a",
        &gtf,
        "-o",
        &path_text(&out),
        &pe,
    ]);
    assert_success(code, &stderr, "featurecounts -p --countReadPairs");
    let table = fs::read_to_string(&out).expect("p-countpairs counts");
    assert!(table.contains("GP\tchr1\t101\t400\t+\t300\t2"), "{table}");

    // Paired-end records without -p: library mismatch, nonzero exit.
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-a",
        &gtf,
        "-o",
        &path_text(&tmp.path().join("no-p.txt")),
        &pe,
    ]);
    assert_ne!(code, 0, "paired-end input without -p must fail");
    assert!(
        stderr.contains("paired-end reads were detected in a single-end read library"),
        "{stderr}"
    );

    // --countReadPairs on a single-end library: library mismatch.
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-p",
        "--countReadPairs",
        "-a",
        &gtf,
        "-o",
        &path_text(&tmp.path().join("se-countpairs.txt")),
        &se,
    ]);
    assert_ne!(code, 0, "--countReadPairs on single-end input must fail");
    assert!(
        stderr.contains("no paired-end reads were detected in a paired-end read library"),
        "{stderr}"
    );

    // The paired library declaration requires at least one paired read.
    let out = tmp.path().join("p-se.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-p",
        "-a",
        &gtf,
        "-o",
        &path_text(&out),
        &se,
    ]);
    assert_ne!(code, 0, "{stderr}");
    assert!(stderr.contains("no paired-end reads"), "{stderr}");
    assert!(!out.exists());
}

/// featureCounts 2.1.1 output fidelity (executed reference): a two-exon
/// gene emits `;`-joined PER-EXON Chr/Start/End/Strand with the merged
/// union `Length`, and the `.summary` file carries all 14 status rows in
/// the reference order (Read_Type, Singleton, Chimera and
/// Overlapping_Length are always 0). Rejects the old merged-span columns
/// and the incomplete fixes that add only the columns or only the
/// summary rows.
#[test]
fn featurecounts_per_exon_columns_and_full_summary() {
    let tmp = TempDir::new("fc-output-fidelity");
    let sam = path_text(&fixture("reads.sam"));
    let gtf = path_text(&fixture("genes.gtf"));
    let counts = tmp.path().join("counts.txt");
    let (code, _, stderr) =
        run_cli(&["featurecounts", "-a", &gtf, "-o", &path_text(&counts), &sam]);
    assert_success(code, &stderr, "featurecounts");

    let table = fs::read_to_string(&counts).expect("counts.txt");
    assert!(
        table.contains("G1\tchr1;chr1\t101;501\t300;700\t+;+\t400\t3"),
        "{table}"
    );
    assert!(table.contains("G2\tchr1\t901\t1100\t-\t200\t1"), "{table}");

    let summary = fs::read_to_string(tmp.path().join("counts.txt.summary")).expect("summary");
    assert_eq!(
        summary,
        format!(
            concat!(
                "Status\t{sam}\n",
                "Assigned\t4\n",
                "Unassigned_Unmapped\t0\n",
                "Unassigned_Read_Type\t0\n",
                "Unassigned_Singleton\t0\n",
                "Unassigned_MappingQuality\t0\n",
                "Unassigned_Chimera\t0\n",
                "Unassigned_FragmentLength\t0\n",
                "Unassigned_Duplicate\t0\n",
                "Unassigned_MultiMapping\t0\n",
                "Unassigned_Secondary\t0\n",
                "Unassigned_NonSplit\t0\n",
                "Unassigned_NoFeatures\t1\n",
                "Unassigned_Overlapping_Length\t0\n",
                "Unassigned_Ambiguity\t0\n",
            ),
            sam = sam
        )
    );
}

/// HTSeq 2.0.5 grounding (executed probe under `-r name -a 10 -s no -m
/// union --nonunique none`): the MAPQ threshold applies to the WHOLE
/// counting unit — a proper pair where ONE mate has MAPQ 5 (below
/// `-a 10`) is rejected entirely to `__too_low_aQual`. Rejects the old
/// defect and the incomplete fix that drops only the low-MAPQ mate and
/// counts the surviving mate for the gene (G 1, TLQ 0).
#[test]
fn htseq_pair_rejected_on_low_mapq_mate() {
    let tmp = TempDir::new("htseq-pair-mapq");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        "chr1\tprobe\texon\t101\t300\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n",
    )
    .expect("write gtf");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam = tmp.path().join("pe.sam");
    fs::write(
        &sam,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:5000\n",
                "fragA\t99\tchr1\t110\t30\t50M\t=\t210\t150\t{seq}\t{qual}\tNH:i:1\n",
                "fragA\t147\tchr1\t210\t5\t50M\t=\t110\t-150\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    let (code, stdout, stderr) = run_cli(&[
        "htseq", "-r", "name", "-a", "10", "-s", "no", "-m", "union", &sam, &gtf,
    ]);
    assert_success(code, &stderr, "htseq pair mapq");
    assert_eq!(
        stdout,
        concat!(
            "G\t0\n",
            "__no_feature\t0\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t1\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t0\n",
        )
    );
}

/// HTSeq 2.0.5 grounding (executed probes): NH>1 is checked BEFORE the
/// MAPQ threshold for single-end units — an NH=2 record with MAPQ 5 goes
/// to `__alignment_not_unique` alone under the default `--nonunique
/// none` (TLQ 0), while `--nonunique all` accounts NU AND still rejects
/// the record at the MAPQ filter (TLQ 1 AND NU 1). Rejects both the old
/// defect (MAPQ filter first: TLQ 1, NU 0) and the incomplete fix that
/// increments both counters under `none`.
#[test]
fn htseq_nh_checked_before_mapq() {
    let tmp = TempDir::new("htseq-nh-before-mapq");
    let gtf = tmp.path().join("genes.gtf");
    fs::write(
        &gtf,
        "chr1\tprobe\texon\t101\t300\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n",
    )
    .expect("write gtf");
    let seq = "A".repeat(30);
    let qual = "I".repeat(30);
    let sam = tmp.path().join("se.sam");
    fs::write(
        &sam,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:5000\nlowq_nh2\t0\tchr1\t110\t5\t30M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    // Default policy: skipped at the NH check, TLQ untouched.
    let (code, stdout, stderr) = run_cli(&[
        "htseq", "-r", "name", "-a", "10", "-s", "no", "-m", "union", &sam, &gtf,
    ]);
    assert_success(code, &stderr, "htseq nh before mapq");
    assert_eq!(
        stdout,
        concat!(
            "G\t0\n",
            "__no_feature\t0\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t1\n",
        )
    );

    // `--nonunique all`: NU accounted AND the MAPQ filter still rejects.
    let (code, stdout, stderr) = run_cli(&[
        "htseq",
        "-r",
        "name",
        "-a",
        "10",
        "-s",
        "no",
        "-m",
        "union",
        "--nonunique",
        "all",
        &sam,
        &gtf,
    ]);
    assert_success(code, &stderr, "htseq nh before mapq (all)");
    assert_eq!(
        stdout,
        concat!(
            "G\t0\n",
            "__no_feature\t0\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t1\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t1\n",
        )
    );
}

/// index -> inspect -> count --index must equal count --annotation.
#[test]
fn index_then_inspect_then_count_matches_annotation() {
    let tmp = TempDir::new("index");
    let gtf = path_text(&fixture("genes.gtf"));
    let kci = tmp.path().join("genes.kci");
    let (code, _, stderr) = run_cli(&["index", "--annotation", &gtf, "--output", &path_text(&kci)]);
    assert_success(code, &stderr, "index");
    let (code, inspected, _) = run_cli(&["inspect", "--index", &path_text(&kci)]);
    assert_success(code, "", "inspect");
    assert!(!inspected.is_empty(), "inspect output must not be empty");

    let sam = path_text(&fixture("reads.sam"));
    let out_index = tmp.path().join("via-index.tsv");
    let out_annotation = tmp.path().join("via-annotation.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&kci),
        "--output",
        &path_text(&out_index),
    ]);
    assert_success(code, &stderr, "count --index");
    let (code, _, stderr) = run_count_cli(&sam, &gtf, &out_annotation);
    assert_success(code, &stderr, "count --annotation");
    assert_eq!(
        fs::read(&out_index).expect("index output"),
        fs::read(&out_annotation).expect("annotation output"),
    );
}

/// Corrupt inputs fail with nonzero exit and without panicking.
#[test]
fn validate_fails_nonzero_without_panic() {
    let tmp = TempDir::new("validate");
    // Corrupt KCI: correct magic but zeroed header and payload.
    let corrupt_kci = tmp.path().join("corrupt.kci");
    let mut bytes = vec![b'K', b'C', b'I', 0];
    bytes.resize(96, 0);
    fs::write(&corrupt_kci, &bytes).expect("write corrupt kci");
    let (code, _, stderr) = run_cli(&["validate", "--index", &path_text(&corrupt_kci)]);
    assert_ne!(code, 0, "corrupt KCI must fail validation");
    assert!(!stderr.contains("panicked"), "{stderr}");

    // Corrupt annotation.
    let corrupt_gtf = tmp.path().join("corrupt.gtf");
    fs::write(&corrupt_gtf, "not\tan\tannotation\n").expect("write corrupt gtf");
    let (code, _, stderr) = run_cli(&["validate", "--annotation", &path_text(&corrupt_gtf)]);
    assert_ne!(code, 0, "corrupt annotation must fail validation");
    assert!(!stderr.contains("panicked"), "{stderr}");

    // Corrupt alignment: text garbage is neither SAM nor BGZF BAM.
    let corrupt_bam = tmp.path().join("corrupt.bam");
    fs::write(&corrupt_bam, "this is not an alignment file\n").expect("write corrupt bam");
    let (code, _, stderr) = run_cli(&["validate", "--bam", &path_text(&corrupt_bam)]);
    assert_ne!(code, 0, "corrupt alignment must fail validation");
    assert!(!stderr.contains("panicked"), "{stderr}");
}

/// `run --count` with more than one family fails explicitly (deferred).
#[test]
fn run_multi_family_fails_explicitly() {
    let tmp = TempDir::new("run");
    let sam = path_text(&fixture("reads.sam"));
    let gtf = path_text(&fixture("genes.gtf"));

    // Single family (default exon) succeeds and publishes all three files.
    let out_dir = tmp.path().join("ok");
    let (code, _, stderr) = run_cli(&[
        "run",
        "--bam",
        &sam,
        "--annotation",
        &gtf,
        "--out-dir",
        &path_text(&out_dir),
    ]);
    assert_success(code, &stderr, "run");
    for name in ["counts.tsv", "summary.json", "pipeline_step.json"] {
        assert!(out_dir.join(name).exists(), "{name} must exist");
    }
    let counts = fs::read_to_string(out_dir.join("counts.tsv")).expect("counts");
    assert!(counts.contains("G1\t3"), "{counts}");
    assert!(counts.contains("G2\t1"), "{counts}");
    let summary = fs::read_to_string(out_dir.join("summary.json")).expect("summary");
    assert!(summary.contains("\"assigned\":4"), "{summary}");

    let details: serde_json::Value = serde_json::from_str(&summary).unwrap();
    assert_eq!(details["samples"][0]["assigned"], 4);
    assert_eq!(details["config"]["filters"]["missing_nh"], "detect");
    assert_eq!(details["config"]["group_by"], "gene_id");
    // More than one family is an explicit failure, never silently ignored.
    let deferred_dir = tmp.path().join("deferred");
    let (code, _, stderr) = run_cli(&[
        "run",
        "--bam",
        &sam,
        "--annotation",
        &gtf,
        "--out-dir",
        &path_text(&deferred_dir),
        "--count",
        "gene,exon",
    ]);
    assert_ne!(code, 0, "multi-family run must fail");
    assert!(stderr.contains("deferred"), "{stderr}");
}

#[test]
fn run_preserves_previous_outputs_when_a_destination_is_blocked() {
    let tmp = TempDir::new("run-output-transaction");
    let sam = path_text(&fixture("reads.sam"));
    let gtf = path_text(&fixture("genes.gtf"));
    let out_dir = tmp.path().join("out");
    let mut args = vec!["run", "--bam", &sam, "--annotation", &gtf, "--out-dir"];
    let out = path_text(&out_dir);
    args.push(&out);
    let (code, _, stderr) = run_cli(&args);
    assert_success(code, &stderr, "initial run");

    let counts = out_dir.join("counts.tsv");
    let summary = out_dir.join("summary.json");
    let step = out_dir.join("pipeline_step.json");
    let old_counts = fs::read(&counts).expect("prior counts");
    let old_summary = fs::read(&summary).expect("prior summary");
    let old_step = fs::read(&step).expect("prior completion marker");
    let unrelated = out_dir.join("notes.txt");
    fs::write(&unrelated, "keep").expect("unrelated file");
    fs::remove_file(&summary).expect("remove prior summary");
    fs::create_dir(&summary).expect("block summary destination");

    args.extend(["--min-mapq", "254"]);
    let (code, _, stderr) = run_cli(&args);
    assert_ne!(code, 0, "{stderr}");
    assert!(stderr.contains("summary.json"), "{stderr}");
    assert_eq!(fs::read(&counts).expect("old counts"), old_counts);
    assert_eq!(fs::read(&step).expect("old marker"), old_step);

    fs::remove_dir(&summary).expect("unblock summary destination");
    fs::write(&summary, old_summary).expect("restore prior summary");
    let (code, _, stderr) = run_cli(&args);
    assert_success(code, &stderr, "retry the run");
    let text = fs::read_to_string(counts).expect("replaced counts");
    assert!(text.lines().any(|row| row == "G1\t0"), "{text}");
    let summary = fs::read_to_string(summary).expect("replaced summary");
    assert!(summary.contains("\"assigned\":0"), "{summary}");
    let step = fs::read_to_string(step).expect("new completion marker");
    assert!(step.contains("\"status\":\"ok\""), "{step}");
    assert_eq!(fs::read_to_string(unrelated).expect("notes"), "keep");
}

#[test]
fn count_groups_repeated_qnames_without_declared_mates() {
    let tmp = TempDir::new("repeated-unpaired-qname");
    let sam = tmp.path().join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "same\t0\tchr1\t101\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "other\t0\tchr1\t1001\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "same\t0\tchr1\t107\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .expect("write noncontiguous QNAMEs");
    let sam = path_text(&sam);
    let bed = path_text(&fixture("genes.bed"));
    let args = ["count", "--bam", &sam, "--annotation", &bed];

    let (code, unknown, stderr) = run_cli(&args);
    assert_success(code, &stderr, "default unknown order");
    assert!(unknown.lines().any(|row| row == "G1\t1"), "{unknown}");
    assert!(unknown.lines().any(|row| row == "G2\t1"), "{unknown}");

    let (code, regrouped, stderr) = run_cli(&[args.as_slice(), &["--order", "name"]].concat());
    assert_success(code, &stderr, "name-order fallback");
    assert_eq!(regrouped, unknown);
    assert!(stderr.contains("recounting"), "{stderr}");

    let (code, separate, stderr) = run_cli(
        &[
            args.as_slice(),
            &["--unit", "alignment", "--memory-limit", "0"],
        ]
        .concat(),
    );
    assert_success(code, &stderr, "alignment units require no grouping budget");
    assert!(separate.lines().any(|row| row == "G1\t2"), "{separate}");
}

/// The benchmark runs on synthetic data and reports throughput with the
/// SYNTHETIC label.
#[test]
fn benchmark_reports_synthetic_throughput() {
    let (code, stdout, stderr) = run_cli(&["benchmark", "--records", "2000"]);
    assert_success(code, &stderr, "benchmark");
    assert!(stdout.contains("records/sec"), "{stdout}");
    assert!(stdout.contains("SYNTHETIC"), "{stdout}");
}

/// Multiple --bam inputs produce one column each in the given order.
#[test]
fn count_multiple_bams_produce_ordered_columns() {
    let tmp = TempDir::new("multi-bam");
    let sam1 = path_text(&fixture("reads.sam"));
    let sam2 = tmp.path().join("reads2.sam");
    fs::write(
        &sam2,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "read6\t0\tchr1\t1001\t30\t50M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write sam2");
    let gtf = path_text(&fixture("genes.gtf"));
    let out = tmp.path().join("multi.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam1,
        "--bam",
        &path_text(&sam2),
        "--annotation",
        &gtf,
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count with two bams");
    let table = fs::read_to_string(&out).expect("multi output");
    let lines: Vec<&str> = table.lines().collect();
    let expected_header = format!("feature\t{sam1}\t{}", path_text(&sam2));
    assert_eq!(lines.first(), Some(&expected_header.as_str()), "{table}");
    assert_eq!(lines.get(1), Some(&"G1\t3\t0"), "{table}");
    assert_eq!(lines.get(2), Some(&"G2\t1\t1"), "{table}");
}

/// featureCounts 2.1.1 grounding (executed reference): an NH:i:2 read at a
/// locus with NO overlapping feature is `Unassigned_MultiMapping=1` with
/// `Unassigned_NoFeatures=0` under the default `-s 0` — real featureCounts
/// detects NH>1 reads before feature assignment. Rejects the old
/// misrouting where such a read was reported as `Unassigned_NoFeatures`.
#[test]
fn featurecounts_multimapper_without_features_is_multi_mapping() {
    let tmp = TempDir::new("fc-multimapper-nofeature");
    let gtf_path = tmp.path().join("genes.gtf");
    fs::write(
        &gtf_path,
        "chr1\tprobe\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T\";\n",
    )
    .expect("write gtf");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam_path = tmp.path().join("multimapper.sam");
    fs::write(
        &sam_path,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:5000\n",
                // NH=2 at an intergenic locus: no feature overlap at all.
                "multi\t0\tchr1\t1500\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
                // NH=1 inside G1: the only counted unit.
                "uniq\t0\tchr1\t110\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam_path);
    let gtf = path_text(&gtf_path);
    let counts = tmp.path().join("counts.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-s",
        "0",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        &sam,
    ]);
    assert_success(code, &stderr, "featurecounts -s 0");

    let table = fs::read_to_string(&counts).expect("counts.txt");
    assert!(table.contains("G1\tchr1\t101\t300\t+\t200\t1"), "{table}");
    let summary = fs::read_to_string(tmp.path().join("counts.txt.summary")).expect("summary");
    assert!(
        summary.contains("Unassigned_MultiMapping\t1\n"),
        "{summary}"
    );
    assert!(summary.contains("Unassigned_NoFeatures\t0\n"), "{summary}");
}

/// featureCounts 2.1.1 grounding (executed reference): `--primary`
/// excludes ONLY 0x100 secondary alignments and KEEPS supplementary
/// (0x800) records — a fixture with primary, secondary and supplementary
/// records in one gene counts G1=2 with `Unassigned_Secondary=1`, while
/// the default (no `--primary`) keeps all three records (G1=3;
/// featureCounts 2.1.1 has NO primary filter on by default). Rejects the
/// old mapping where `--primary` set `primary_only` and dropped BOTH
/// secondary and supplementary records (G1=1, Unassigned_Secondary=0).
#[test]
fn featurecounts_primary_keeps_supplementary_drops_secondary() {
    let tmp = TempDir::new("fc-primary");
    let gtf_path = tmp.path().join("genes.gtf");
    fs::write(
        &gtf_path,
        "chr1\tprobe\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T\";\n",
    )
    .expect("write gtf");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam_path = tmp.path().join("primary.sam");
    fs::write(
        &sam_path,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:5000\n",
                "primary\t0\tchr1\t110\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "secondary\t256\tchr1\t120\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "supplementary\t2048\tchr1\t130\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam_path);
    let gtf = path_text(&gtf_path);

    // Default: all three records count (featureCounts has no primary
    // filter on by default) and Unassigned_Secondary stays 0.
    let counts = tmp.path().join("default.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-s",
        "0",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        &sam,
    ]);
    assert_success(code, &stderr, "featurecounts default");
    let table = fs::read_to_string(&counts).expect("default counts");
    assert!(table.contains("G1\tchr1\t101\t300\t+\t200\t3"), "{table}");
    let summary = fs::read_to_string(tmp.path().join("default.txt.summary")).expect("summary");
    assert!(summary.contains("Unassigned_Secondary\t0\n"), "{summary}");

    // `--primary`: the 0x100 record is excluded (Unassigned_Secondary=1),
    // the 0x800 record is kept and assigned.
    let counts = tmp.path().join("primary.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-s",
        "0",
        "--primary",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        &sam,
    ]);
    assert_success(code, &stderr, "featurecounts --primary");
    let table = fs::read_to_string(&counts).expect("primary counts");
    assert!(table.contains("G1\tchr1\t101\t300\t+\t200\t2"), "{table}");
    let summary = fs::read_to_string(tmp.path().join("primary.txt.summary")).expect("summary");
    assert!(summary.contains("Assigned\t2\n"), "{summary}");
    assert!(summary.contains("Unassigned_Secondary\t1\n"), "{summary}");
}

/// featureCounts 2.1.1 grounding (executed reference): with `--primary`
/// the NH>1 check precedes the 0x100 exclusion, so a multimapping read
/// whose secondary (0x100) record is dropped still lands in
/// `Unassigned_MultiMapping`, not `Unassigned_Secondary`. Fixture: one
/// unique read (NH:i:1, G1) and one multimapping read with a primary and
/// a 0x100 secondary alignment, both `NH:i:2`. Reference `--primary`:
/// G1=1, `Unassigned_MultiMapping=2`, `Unassigned_Secondary=0`; default
/// (no `--primary`): `Unassigned_MultiMapping=2`, `Unassigned_Secondary=0`.
#[test]
fn featurecounts_primary_nh_precedes_secondary_exclusion() {
    let tmp = TempDir::new("fc-mmsec");
    let gtf_path = tmp.path().join("genes.gtf");
    fs::write(
        &gtf_path,
        concat!(
            "chr1\tprobe\texon\t100\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T\";\n",
            "chr1\tprobe\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T\";\n",
            "chr1\tprobe\texon\t500\t599\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T\";\n",
            "chr1\tprobe\texon\t150\t249\t.\t+\t.\tgene_id \"G3\"; transcript_id \"T\";\n",
        ),
    )
    .expect("write gtf");
    let seq = "A".repeat(10);
    let qual = "I".repeat(10);
    let sam_path = tmp.path().join("mmsec.sam");
    fs::write(
        &sam_path,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:5000\n",
                "uniq\t0\tchr1\t120\t60\t10M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "mm\t0\tchr1\t120\t60\t10M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
                "mm\t256\tchr1\t320\t60\t10M\t*\t0\t0\t{seq}\t{qual}\tNH:i:2\n",
            ),
            seq = seq,
            qual = qual,
        ),
    )
    .expect("write sam");
    let sam = path_text(&sam_path);
    let gtf = path_text(&gtf_path);

    // `--primary`: the 0x100 record is excluded but counted as
    // Unassigned_MultiMapping (NH>1 precedes the secondary check in
    // featureCounts 2.1.1); the primary record is also multimapping.
    let counts = tmp.path().join("primary.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-s",
        "0",
        "--primary",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        &sam,
    ]);
    assert_success(code, &stderr, "featurecounts --primary");
    let table = fs::read_to_string(&counts).expect("primary counts");
    assert!(
        table.contains("G1\tchr1;chr1\t100;300\t199;399\t+;+\t200\t1"),
        "{table}"
    );
    let summary = fs::read_to_string(tmp.path().join("primary.txt.summary")).expect("summary");
    assert!(summary.contains("Assigned\t1\n"), "{summary}");
    assert!(
        summary.contains("Unassigned_MultiMapping\t2\n"),
        "{summary}"
    );
    assert!(summary.contains("Unassigned_Secondary\t0\n"), "{summary}");

    // Default (no `--primary`): both NH>1 records are
    // Unassigned_MultiMapping.
    let counts = tmp.path().join("default.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-s",
        "0",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        &sam,
    ]);
    assert_success(code, &stderr, "featurecounts default");
    let summary = fs::read_to_string(tmp.path().join("default.txt.summary")).expect("summary");
    assert!(
        summary.contains("Unassigned_MultiMapping\t2\n"),
        "{summary}"
    );
    assert!(summary.contains("Unassigned_Secondary\t0\n"), "{summary}");
}

/// HTSeq 2.0.5 `--nonunique random` (docs + project COUNTING_SEMANTICS):
/// a unit ambiguous between distinct features is counted as ambiguous
/// (`__ambiguous`) AND ALSO counted uniformly at random to exactly ONE of
/// the candidate features, deterministically for a fixed seed. Rejects
/// the pre-fix behavior of silently dropping the unit (A=0, B=0).
#[test]
fn nonunique_random_scores_ambiguous_unit_to_one_feature() {
    let tmp = TempDir::new("nonunique-random");
    let gtf = tmp.path().join("amb.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tkira\texon\t1\t50\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\tkira\texon\t61\t110\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .expect("write gtf");
    // Read overlaps A (46..50) and B (61..70): two distinct features.
    let sam = tmp.path().join("amb.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:queryname\n",
            "@SQ\tSN:chr1\tLN:1000\n",
            "r1\t0\tchr1\t46\t60\t25M\t*\t0\t0\t",
            "AAAAAAAAAAAAAAAAAAAAAAAAA\t",
            "IIIIIIIIIIIIIIIIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write sam");
    let gtf = path_text(&gtf);
    let sam = path_text(&sam);

    let expected_specials = "__no_feature\t0\n__ambiguous\t1\n__too_low_aQual\t0\n\
                             __not_aligned\t0\n__alignment_not_unique\t0\n";
    let run = || {
        let (code, stdout, stderr) = run_cli(&[
            "htseq",
            "-s",
            "no",
            "-a",
            "0",
            "-r",
            "name",
            "--nonunique",
            "random",
            &sam,
            &gtf,
        ]);
        assert_success(code, &stderr, "htseq --nonunique random");
        stdout
    };
    let first = run();
    // Deterministic for a fixed seed: a second run picks the same feature.
    assert_eq!(first, run(), "random pick must be deterministic");
    let count_of = |id: &str| -> u64 {
        first
            .lines()
            .find(|line| line.starts_with(&format!("{id}\t")))
            .unwrap_or_else(|| panic!("missing {id} row: {first}"))
            .split('\t')
            .nth(1)
            .expect("count cell")
            .parse()
            .expect("integer count")
    };
    let a = count_of("A");
    let b = count_of("B");
    assert_eq!(a + b, 1, "exactly one feature must receive the unit");
    assert!(first.contains(expected_specials), "{}", first);
    assert!(first.ends_with("__alignment_not_unique\t0\n"), "{}", first);

    // Native interface: same contract through `count` (--seed is global).
    let (code, stdout, stderr) = run_cli(&[
        "--seed",
        "0",
        "count",
        "--annotation",
        &gtf,
        "--bam",
        &sam,
        "--order",
        "name",
        "--unit",
        "alignment",
        "--stranded",
        "unstranded",
        "--mode",
        "union",
        "--nonunique",
        "random",
    ]);
    assert_success(code, &stderr, "count --nonunique random");
    let count_of = |id: &str| -> u64 {
        stdout
            .lines()
            .find(|line| line.starts_with(&format!("{id}\t")))
            .unwrap_or_else(|| panic!("missing {id} row: {stdout}"))
            .split('\t')
            .nth(1)
            .expect("count cell")
            .parse()
            .expect("integer count")
    };
    assert_eq!(count_of("A") + count_of("B"), 1, "{stdout}");
    assert_eq!(
        count_of("A"),
        a,
        "the native pick must match the htseq pick"
    );
}

/// `count --order pos|unsorted` routes records through the external
/// partition round-trip (src/pairing.rs encode/decode). MAPQ 0 is a valid
/// SAM 1.6 score and must survive it: with `--min-mapq 10` the read stays
/// filtered out for EVERY input order (`--order` changes only grouping,
/// never per-record fields). MAPQ 255 is unavailable and passes the
/// filter. Rejects the pre-fix conflation of MAPQ 0 with unavailable.
#[test]
fn mapq_zero_survives_partition_round_trip_across_orders() {
    let tmp = TempDir::new("mapq-roundtrip");
    let gtf = tmp.path().join("mapq0.gtf");
    fs::write(
        &gtf,
        "chr1\tkira\texon\t101\t104\t.\t+\t.\tgene_id \"G1\";\n",
    )
    .expect("write gtf");
    // The same record in name, coordinate and unknown order.
    let line = "r1\t0\tchr1\t101\t0\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n";
    let header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
    let mapq255_line = "r1\t0\tchr1\t101\t255\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n";
    let mut files: Vec<(PathBuf, String)> = Vec::new();
    for (name, body) in [
        ("mapq0_name.sam", line.to_string()),
        ("mapq0_pos.sam", line.to_string()),
        ("mapq0_unsorted.sam", line.to_string()),
        ("mapq255_unsorted.sam", mapq255_line.to_string()),
    ] {
        let path = tmp.path().join(name);
        fs::write(&path, format!("{header}{body}")).expect("write sam");
        files.push((path, name.to_string()));
    }
    let gtf = path_text(&gtf);

    for (_, name) in &files {
        let order = name
            .split('_')
            .nth(1)
            .and_then(|token| token.strip_suffix(".sam"))
            .expect("order token in fixture name");
        let sam = path_text(&tmp.path().join(name));
        let (code, stdout, stderr) = run_cli(&[
            "count",
            "--annotation",
            &gtf,
            "--bam",
            &sam,
            "--order",
            order,
            "--min-mapq",
            "10",
            "--unit",
            "alignment",
            "--stranded",
            "unstranded",
            "--mode",
            "union",
        ]);
        assert_success(code, &stderr, "count mapq order matrix");
        if name.starts_with("mapq0") {
            assert!(
                stdout.contains("G1\t0\n"),
                "MAPQ 0 must fail --min-mapq 10: {stdout}"
            );
        } else {
            assert!(
                stdout.contains("G1\t1\n"),
                "MAPQ 255 is unavailable and passes: {stdout}"
            );
        }

        // HTSeq sibling: `-r pos` uses the same partition path; MAPQ 0
        // stays below `-a 10`, MAPQ 255 passes.
        let (code, stdout, stderr) = run_cli(&["htseq", "-r", "pos", "-s", "no", &sam, &gtf]);
        assert_success(code, &stderr, "htseq -r pos mapq");
        if name.starts_with("mapq0") {
            assert!(stdout.contains("G1\t0\n"), "{stdout}");
            assert!(
                stdout.contains("__too_low_aQual\t1\n"),
                "MAPQ 0 must be too low aQual: {stdout}"
            );
        } else {
            assert!(stdout.contains("G1\t1\n"), "{stdout}");
        }
    }

    // Control: `--min-mapq 0` accepts MAPQ 0 again.
    let sam = path_text(&tmp.path().join("mapq0_unsorted.sam"));
    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--annotation",
        &gtf,
        "--bam",
        &sam,
        "--order",
        "unsorted",
        "--min-mapq",
        "0",
        "--unit",
        "alignment",
        "--stranded",
        "unstranded",
        "--mode",
        "union",
    ]);
    assert_success(code, &stderr, "count min-mapq 0");
    assert!(stdout.contains("G1\t1\n"), "{stdout}");
}

/// featureCounts 2.1.1 Users Guide: with location-sorted paired-end
/// input the tool re-orders reads so mates sit next to each other before
/// counting — one read pair is ONE fragment (`-p --countReadPairs`).
/// Rejects the pre-fix double count (G1=2, Assigned=2) for
/// coordinate-sorted input while keeping name-sorted input and the
/// single-end interface at G1=1.
#[test]
fn featurecounts_count_read_pairs_reorders_location_sorted_pairs() {
    let tmp = TempDir::new("fc-pos-pairs");
    let gtf = tmp.path().join("pair.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tsrc\texon\t101\t104\t.\t+\t.\tgene_id \"G1\";\n",
            "chr1\tsrc\texon\t301\t304\t.\t+\t.\tgene_id \"G1\";\n",
        ),
    )
    .expect("write gtf");
    // Coordinate-sorted: mate2 of r1 sits after an unrelated record.
    let pair_pos = tmp.path().join("pair_pos.sam");
    fs::write(
        &pair_pos,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:chr1\tLN:1000\n",
            "r1\t99\tchr1\t101\t30\t4M\t=\t301\t204\tAAAA\tIIII\tNH:i:1\n",
            "other\t0\tchr1\t201\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
            "r1\t147\tchr1\t301\t30\t4M\t=\t101\t-204\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .expect("write pair_pos.sam");
    // Name-sorted: mates adjacent.
    let pair_name = tmp.path().join("pair_name.sam");
    fs::write(
        &pair_name,
        concat!(
            "@HD\tVN:1.6\tSO:queryname\n",
            "@SQ\tSN:chr1\tLN:1000\n",
            "r1\t99\tchr1\t101\t30\t4M\t=\t301\t204\tAAAA\tIIII\tNH:i:1\n",
            "r1\t147\tchr1\t301\t30\t4M\t=\t101\t-204\tAAAA\tIIII\tNH:i:1\n",
            "other\t0\tchr1\t201\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .expect("write pair_name.sam");
    // Single-end control.
    let se = tmp.path().join("se.sam");
    fs::write(
        &se,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
            "s1\t0\tchr1\t101\t30\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n",
        ),
    )
    .expect("write se.sam");
    let gtf = path_text(&gtf);

    for name in ["pair_pos.sam", "pair_name.sam"] {
        let sam = path_text(&tmp.path().join(name));
        let counts = tmp.path().join(format!("{name}.counts.txt"));
        let (code, _, stderr) = run_cli(&[
            "featurecounts",
            "-a",
            &gtf,
            "-o",
            &path_text(&counts),
            "-s",
            "0",
            "-p",
            "--countReadPairs",
            &sam,
        ]);
        assert_success(code, &stderr, "featurecounts -p --countReadPairs");
        let table = fs::read_to_string(&counts).expect("counts");
        assert!(
            table.contains("G1\tchr1;chr1\t101;301\t104;304\t+;+\t8\t1"),
            "{table}"
        );
        let summary = fs::read_to_string(tmp.path().join(format!("{name}.counts.txt.summary")))
            .expect("summary");
        assert!(summary.contains("Assigned\t1\n"), "{summary}");
        assert!(summary.contains("Unassigned_NoFeatures\t1\n"), "{summary}");
    }

    // Single-end control: one record, one count.
    let se = path_text(&se);
    let counts = tmp.path().join("se.counts.txt");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        "-s",
        "0",
        &se,
    ]);
    assert_success(code, &stderr, "featurecounts single-end control");
    let table = fs::read_to_string(&counts).expect("counts");
    assert!(
        table.contains("G1\tchr1;chr1\t101;301\t104;304\t+;+\t8\t1"),
        "{table}"
    );

    // Native fragment counting on the coordinate-sorted input already
    // groups mates correctly; it must stay at G1=1.
    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--annotation",
        &gtf,
        "--bam",
        &path_text(&tmp.path().join("pair_pos.sam")),
        "--order",
        "pos",
        "--unit",
        "fragment",
        "--stranded",
        "unstranded",
        "--mode",
        "union",
    ]);
    assert_success(code, &stderr, "count fragment control");
    assert!(stdout.contains("G1\t1\n"), "{stdout}");
}

/// R4 regression: a standard featureCounts 2.1.1 SAF header row
/// (`GeneID Chr Start End Strand`) is accepted by every SAF consumer
/// (`count`, `htseq`, `index`); a headerless SAF keeps working.
#[test]
fn saf_header_row_is_accepted() {
    let tmp = TempDir::new("saf-header");
    let header_saf = tmp.path().join("genes_hdr.saf");
    fs::write(
        &header_saf,
        concat!(
            "GeneID\tChr\tStart\tEnd\tStrand\n",
            "G1\tchr1\t101\t300\t+\n",
            "G1\tchr1\t501\t700\t+\n",
            "G2\tchr1\t901\t1100\t-\n",
            "G3\tchr1\t1201\t1400\t+\n",
        ),
    )
    .expect("write header SAF");
    let nohdr_saf = tmp.path().join("genes_nohdr.saf");
    fs::write(
        &nohdr_saf,
        concat!(
            "G1\tchr1\t101\t300\t+\n",
            "G1\tchr1\t501\t700\t+\n",
            "G2\tchr1\t901\t1100\t-\n",
            "G3\tchr1\t1201\t1400\t+\n",
        ),
    )
    .expect("write headerless SAF");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam = tmp.path().join("core.sam");
    fs::write(
        &sam,
        format!(
            concat!(
                "@HD\tVN:1.6\tSO:queryname\n",
                "@SQ\tSN:chr1\tLN:2000\n",
                "a_inside\t0\tchr1\t101\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "b_spliced\t0\tchr1\t251\t60\t50M200N50M\t*\t0\t0\t*\t*\tNH:i:1\n",
                "c_ambig\t0\tchr1\t651\t60\t50M200N50M\t*\t0\t0\t*\t*\tNH:i:1\n",
                "d_left_edge\t0\tchr1\t51\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "e_right_edge\t0\tchr1\t301\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "f_at_start\t0\tchr1\t101\t60\t1M\t*\t0\t0\tA\tI\tNH:i:1\n",
                "n_g3_inside\t0\tchr1\t1251\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual
        ),
    )
    .expect("write core.sam");
    let saf = path_text(&header_saf);
    let nohdr = path_text(&nohdr_saf);
    let sam_path = path_text(&sam);

    // Header SAF through `count`.
    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--annotation",
        &saf,
        "--bam",
        &sam_path,
        "--order",
        "name",
        "--unit",
        "alignment",
        "--stranded",
        "unstranded",
        "--mode",
        "union",
    ]);
    assert_success(code, &stderr, "count with header SAF");
    assert!(stdout.contains("G1\t3\n"), "{stdout}");
    assert!(stdout.contains("G2\t0\n"), "{stdout}");
    assert!(stdout.contains("G3\t1\n"), "{stdout}");

    // Header SAF through `htseq`.
    let (code, stdout, stderr) = run_cli(&[
        "htseq", "-s", "no", "-a", "0", "-r", "name", &sam_path, &saf,
    ]);
    assert_success(code, &stderr, "htseq with header SAF");
    assert!(stdout.contains("G1\t3\n"), "{stdout}");
    assert!(stdout.contains("G2\t0\n"), "{stdout}");
    assert!(stdout.contains("G3\t1\n"), "{stdout}");

    // Header SAF through `index`.
    let kci = tmp.path().join("genes_hdr.kci");
    let (code, _, stderr) = run_cli(&["index", "--annotation", &saf, "--output", &path_text(&kci)]);
    assert_success(code, &stderr, "index with header SAF");
    assert!(kci.exists(), "index must be written");

    // Headerless SAF must keep the identical result.
    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--annotation",
        &nohdr,
        "--bam",
        &sam_path,
        "--order",
        "name",
        "--unit",
        "alignment",
        "--stranded",
        "unstranded",
        "--mode",
        "union",
    ]);
    assert_success(code, &stderr, "count with headerless SAF");
    assert!(stdout.contains("G1\t3\n"), "{stdout}");
    assert!(stdout.contains("G2\t0\n"), "{stdout}");
    assert!(stdout.contains("G3\t1\n"), "{stdout}");
}

/// R5 regression: the MatrixMarket field type must match the emitted
/// values — `real` when fractional weights are printed, `integer` when
/// only whole counts are.
#[test]
fn mtx_field_type_matches_value_type() {
    let tmp = TempDir::new("mtx-field");
    let gtf = tmp.path().join("amb.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tkira\texon\t1\t50\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\tkira\texon\t61\t110\t.\t+\t.\tgene_id \"B\";\n",
        ),
    )
    .expect("write amb.gtf");
    let sam = tmp.path().join("amb.sam");
    let seq = "A".repeat(25);
    let qual = "I".repeat(25);
    fs::write(
        &sam,
        format!(
            concat!(
                "@HD\tVN:1.6\tSO:queryname\n",
                "@SQ\tSN:chr1\tLN:1000\n",
                "r1\t0\tchr1\t46\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual
        ),
    )
    .expect("write amb.sam");
    let gtf_path = path_text(&gtf);
    let sam_path = path_text(&sam);
    let base: Vec<&str> = vec![
        "--annotation",
        &gtf_path,
        "--bam",
        &sam_path,
        "--order",
        "name",
        "--unit",
        "alignment",
        "--stranded",
        "unstranded",
        "--mode",
        "union",
    ];

    // Fractional weights: field type must be `real`, values unchanged.
    let fractional_mtx = tmp.path().join("amb.mtx");
    let fractional_out = path_text(&fractional_mtx);
    let mut args = base.clone();
    args.extend([
        "--nonunique",
        "fraction",
        "--out-format",
        "mtx",
        "--output",
        &fractional_out,
    ]);
    let (code, _, stderr) = run_cli(&[&["count"], &args[..]].concat());
    assert_success(code, &stderr, "fractional mtx");
    let matrix = fs::read_to_string(&fractional_mtx).expect("read fractional mtx");
    assert!(
        matrix.starts_with("%%MatrixMarket matrix coordinate real general\n"),
        "{matrix}"
    );
    assert!(matrix.contains("1 1 0.5\n"), "{matrix}");
    assert!(matrix.contains("2 1 0.5\n"), "{matrix}");

    // Integer weights: field type stays `integer`.
    let integer_mtx = tmp.path().join("amb_int.mtx");
    let integer_out = path_text(&integer_mtx);
    let mut args = base.clone();
    args.extend([
        "--nonunique",
        "none",
        "--out-format",
        "mtx",
        "--output",
        &integer_out,
    ]);
    let (code, _, stderr) = run_cli(&[&["count"], &args[..]].concat());
    assert_success(code, &stderr, "integer mtx");
    let matrix = fs::read_to_string(&integer_mtx).expect("read integer mtx");
    assert!(
        matrix.starts_with("%%MatrixMarket matrix coordinate integer general\n"),
        "{matrix}"
    );
    assert_eq!(matrix.lines().nth(1), Some("2 1 0"));
    assert_eq!(matrix.lines().count(), 2);

    // Sibling table outputs keep the fractional values they always had.
    let mut args = base.clone();
    args.extend(["--nonunique", "fraction", "--out-format", "tsv"]);
    let (code, stdout, stderr) = run_cli(&[&["count"], &args[..]].concat());
    assert_success(code, &stderr, "fractional tsv");
    assert!(stdout.contains("A\t0.5\n"), "{stdout}");
    assert!(stdout.contains("B\t0.5\n"), "{stdout}");
}

/// Regression: reads must match annotation chromosomes BY NAME, never by
/// @SQ header position. The feature index interns chromosome names in
/// sorted order (`chr1, chr10, chr2`), so a natural @SQ order that
/// diverges from the sorted order must not swap counts between
/// chromosomes.
#[test]
fn count_matches_chromosomes_by_name_not_header_position() {
    let tmp = TempDir::new("chr-names");
    let gtf = tmp.path().join("chr.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tfixture\texon\t1\t100\t.\t+\t.\tgene_id \"G1\";\n",
            "chr2\tfixture\texon\t1\t100\t.\t+\t.\tgene_id \"G2\";\n",
            "chr10\tfixture\texon\t1\t100\t.\t+\t.\tgene_id \"G10\";\n",
        ),
    )
    .expect("write chr.gtf");
    let gtf = path_text(&gtf);
    let seq = "A".repeat(25);
    let qual = "I".repeat(25);
    let sam_text = |order: [&str; 3]| {
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:{0}\tLN:1000\n",
                "@SQ\tSN:{1}\tLN:1000\n",
                "@SQ\tSN:{2}\tLN:1000\n",
                "r1\t0\tchr1\t1\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "r2a\t0\tchr2\t1\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "r2b\t0\tchr2\t30\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "r10a\t0\tchr10\t1\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "r10b\t0\tchr10\t30\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                "r10c\t0\tchr10\t60\t60\t25M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            order[0],
            order[1],
            order[2],
            seq = seq,
            qual = qual
        )
    };
    // Natural order diverges from the sorted index; the reordered control
    // must give identical counts (header-order independence).
    for (name, text) in [
        ("natural", sam_text(["chr1", "chr2", "chr10"])),
        ("control", sam_text(["chr1", "chr10", "chr2"])),
    ] {
        let sam = tmp.path().join(format!("chr-{name}.sam"));
        fs::write(&sam, &text).expect("write sam");
        let bam = tmp.path().join(format!("chr-{name}.bam"));
        fs::write(&bam, sam_to_bam(&text)).expect("write bam");

        let expected_count = "G1\t1\nG10\t3\nG2\t2\n";
        let out = tmp.path().join(format!("count-{name}.tsv"));
        let (code, _, stderr) = run_count_cli(&path_text(&sam), &gtf, &out);
        assert_success(code, &stderr, "count on sam");
        assert_eq!(
            fs::read_to_string(&out).expect("count output"),
            expected_count,
            "sam {name}"
        );
        let out = tmp.path().join(format!("count-bam-{name}.tsv"));
        let (code, _, stderr) = run_count_cli(&path_text(&bam), &gtf, &out);
        assert_success(code, &stderr, "count on bam");
        assert_eq!(
            fs::read_to_string(&out).expect("count output"),
            expected_count,
            "bam {name}"
        );

        let (code, stdout, stderr) = run_cli(&["htseq", &path_text(&sam), &gtf]);
        assert_success(code, &stderr, "htseq");
        assert_eq!(
            stdout,
            concat!(
                "G1\t1\n",
                "G10\t3\n",
                "G2\t2\n",
                "__no_feature\t0\n",
                "__ambiguous\t0\n",
                "__too_low_aQual\t0\n",
                "__not_aligned\t0\n",
                "__alignment_not_unique\t0\n",
            ),
            "htseq {name}"
        );

        let counts = tmp.path().join(format!("fc-{name}.txt"));
        let (code, _, stderr) = run_cli(&[
            "featurecounts",
            "-a",
            &gtf,
            "-o",
            &path_text(&counts),
            &path_text(&sam),
        ]);
        assert_success(code, &stderr, "featurecounts");
        let table = fs::read_to_string(&counts).expect("featurecounts table");
        assert!(table.contains("G1\tchr1\t1\t100\t+\t100\t1"), "{table}");
        assert!(table.contains("G2\tchr2\t1\t100\t+\t100\t2"), "{table}");
        assert!(table.contains("G10\tchr10\t1\t100\t+\t100\t3"), "{table}");
    }
}

/// Regression: a 12-column BED record must use its block columns
/// (blockCount/blockSizes/blockStarts) — not the full
/// chromStart..chromEnd span — regardless of whether `--format bed` was
/// selected explicitly or the format was auto-detected from the `.bed`
/// extension. Six-column BED records keep full-span semantics.
#[test]
fn bed12_records_use_block_structure() {
    let tmp = TempDir::new("bed12");
    let bed12 = tmp.path().join("blocks.bed");
    fs::write(
        &bed12,
        "chr1\t1000\t2100\tGX\t0\t+\t1000\t2100\t0\t2\t100,100\t0,1000\n",
    )
    .expect("write blocks.bed");
    let bed6 = tmp.path().join("full.bed");
    fs::write(&bed6, "chr1\t1000\t2100\tGX\t0\t+\n").expect("write full.bed");
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    let sam = tmp.path().join("blocks.sam");
    fs::write(
        &sam,
        format!(
            concat!(
                "@HD\tVN:1.6\n",
                "@SQ\tSN:chr1\tLN:3000\n",
                // Block 1: [1000, 1100).
                "b1\t0\tchr1\t1001\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                // Block 2: [2000, 2100).
                "b2\t0\tchr1\t2001\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
                // Intron: [1500, 1550) touches no block.
                "in\t0\tchr1\t1501\t60\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n",
            ),
            seq = seq,
            qual = qual
        ),
    )
    .expect("write blocks.sam");
    let sam = path_text(&sam);

    // Auto-detected format: GX = 2, the intron read is no_feature.
    let (code, stdout, stderr) = run_cli(&["htseq", &sam, &path_text(&bed12)]);
    assert_success(code, &stderr, "htseq bed12 auto-detect");
    assert_eq!(
        stdout,
        concat!(
            "GX\t2\n",
            "__no_feature\t1\n",
            "__ambiguous\t0\n",
            "__too_low_aQual\t0\n",
            "__not_aligned\t0\n",
            "__alignment_not_unique\t0\n",
        )
    );

    // Explicit `--format bed` must behave identically.
    let out = tmp.path().join("bed12-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &path_text(&bed12),
        "--format",
        "bed",
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count bed12 with --format bed");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "GX\t2\n");

    // Explicit `--format bed12` must be accepted with the same result.
    let out = tmp.path().join("bed12-explicit-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &path_text(&bed12),
        "--format",
        "bed12",
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count bed12 with --format bed12");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "GX\t2\n");

    // A 6-column BED keeps full-span semantics: all three reads hit GX.
    let (code, stdout, stderr) = run_cli(&["htseq", &sam, &path_text(&bed6)]);
    assert_success(code, &stderr, "htseq bed6");
    assert!(stdout.starts_with("GX\t3\n"), "{stdout}");
}

/// The alias table applies to every annotation input, including BED
/// (3/6/12 columns): README documents alias support for the whole
/// annotation input surface. Regression: `parse_bed` ignored `--alias-map`,
/// so a BED feature on a non-aliased chromosome silently counted 0.
/// Controls: matching-name BED without alias, GTF, GFF3 and SAF with alias.
#[test]
fn bed_alias_map_applies_to_all_bed_layouts() {
    let tmp = TempDir::new("bed-alias");
    let sam = tmp.path().join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write reads.sam");
    let alias = tmp.path().join("alias.tsv");
    fs::write(&alias, "1\tchr1\n").expect("write alias.tsv");
    let reads = path_text(&sam);
    let alias = path_text(&alias);

    let layouts: &[(&str, &str, &str)] = &[
        (
            "bed3",
            "1\t100\t200\tG1\n",
            "--format bed3 must apply the alias",
        ),
        (
            "ann.bed",
            "1\t100\t200\tG1\t0\t+\n",
            "--format bed (BED6) must apply the alias",
        ),
        (
            "ann.bed12",
            "1\t100\t400\tG1\t0\t+\t100\t400\t0\t2\t50,100,\t0,150,\n",
            "--format bed12 must apply the alias",
        ),
    ];
    for (name, contents, context) in layouts {
        let bed = tmp.path().join(name);
        fs::write(&bed, contents).expect("write bed fixture");
        let format = if name.ends_with(".bed12") {
            "bed12"
        } else if name.ends_with(".bed") {
            "bed"
        } else {
            *name
        };
        let out = tmp.path().join(format!("{name}-count.tsv"));
        let (code, _, stderr) = run_cli(&[
            "count",
            "--bam",
            &reads,
            "--annotation",
            &path_text(&bed),
            "--format",
            format,
            "--alias-map",
            &alias,
            "--output",
            &path_text(&out),
        ]);
        assert_success(code, &stderr, context);
        assert_eq!(
            fs::read_to_string(&out).expect("count output"),
            "G1\t1\n",
            "{context}"
        );
    }

    // Controls: matching names without alias, and the other formats, keep
    // counting the read (no regression from the alias fix).
    let direct = tmp.path().join("direct.bed");
    fs::write(&direct, "chr1\t100\t200\tG1\t0\t+\n").expect("write direct.bed");
    let out = tmp.path().join("direct-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &reads,
        "--annotation",
        &path_text(&direct),
        "--format",
        "bed",
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "BED without alias");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t1\n");

    let gtf = tmp.path().join("ann.gtf");
    fs::write(&gtf, "1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id \"G1\";\n").expect("write gtf");
    let out = tmp.path().join("gtf-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &reads,
        "--annotation",
        &path_text(&gtf),
        "--alias-map",
        &alias,
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "GTF with alias");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t1\n");

    let gff3 = tmp.path().join("ann.gff3");
    fs::write(&gff3, "1\tsrc\texon\t101\t200\t.\t+\t.\tID=e1;gene_id=G1\n").expect("write gff3");
    let out = tmp.path().join("gff3-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &reads,
        "--annotation",
        &path_text(&gff3),
        "--format",
        "gff3",
        "--alias-map",
        &alias,
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "GFF3 with alias");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t1\n");

    let saf = tmp.path().join("ann.saf");
    fs::write(
        &saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1\t1\t101\t200\t+\n",
    )
    .expect("write saf");
    let out = tmp.path().join("saf-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &reads,
        "--annotation",
        &path_text(&saf),
        "--format",
        "saf",
        "--alias-map",
        &alias,
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "SAF with alias");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t1\n");
}

/// `index` accepts `--alias-map` and bakes the aliases into the KCI, so
/// `count --index` counts aliased chromosomes without any runtime flag.
/// `count --index --alias-map` is rejected explicitly (the index already
/// carries resolved names) instead of being silently ignored, and the KCI
/// round-trip equals counting via `--annotation`.
#[test]
fn index_alias_map_bakes_into_kci_and_conflicting_flags_rejected() {
    let tmp = TempDir::new("index-alias");
    let sam = tmp.path().join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write reads.sam");
    let bed = tmp.path().join("ann.bed");
    fs::write(&bed, "1\t100\t200\tG1\t0\t+\n").expect("write ann.bed");
    let alias = tmp.path().join("alias.tsv");
    fs::write(&alias, "1\tchr1\n").expect("write alias.tsv");
    let sam = path_text(&sam);
    let bed = path_text(&bed);
    let alias = path_text(&alias);

    // An index built WITHOUT the alias stores the raw `1` chromosome and
    // counts 0 — proof that the baked alias is what changes the result.
    let plain_kci = tmp.path().join("plain.kci");
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &bed,
        "--format",
        "bed",
        "--output",
        &path_text(&plain_kci),
    ]);
    assert_success(code, &stderr, "index without alias");
    let out = tmp.path().join("plain-count.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&plain_kci),
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count --index without baked alias");
    assert_eq!(
        fs::read_to_string(&out).expect("count output"),
        "G1\t0\n",
        "an index built without the alias must not resolve `1` to chr1"
    );

    let aliased_kci = tmp.path().join("aliased.kci");
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &bed,
        "--format",
        "bed",
        "--alias-map",
        &alias,
        "--output",
        &path_text(&aliased_kci),
    ]);
    assert_success(code, &stderr, "index with --alias-map");

    let out_index = tmp.path().join("via-index.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&aliased_kci),
        "--output",
        &path_text(&out_index),
    ]);
    assert_success(code, &stderr, "count --index with baked alias");
    assert_eq!(
        fs::read_to_string(&out_index).expect("count output"),
        "G1\t1\n",
        "the alias must be baked into the KCI"
    );

    // KCI round-trip: count --index == count --annotation with the alias.
    let out_annotation = tmp.path().join("via-annotation.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &bed,
        "--format",
        "bed",
        "--alias-map",
        &alias,
        "--output",
        &path_text(&out_annotation),
    ]);
    assert_success(code, &stderr, "count --annotation with alias");
    assert_eq!(
        fs::read(&out_index).expect("index output"),
        fs::read(&out_annotation).expect("annotation output"),
        "KCI round-trip must equal direct annotation counting"
    );

    // --alias-map with --index is rejected explicitly, not ignored.
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&aliased_kci),
        "--alias-map",
        &alias,
        "--output",
        &path_text(&out_index),
    ]);
    assert_ne!(code, 0, "count --index --alias-map must be rejected");
    assert!(stderr.contains("alias"), "{stderr}");
}

/// The stored KCI `group_by` is authoritative: a conflicting `--group-by`
/// on `count --index` fails explicitly instead of being silently ignored,
/// a matching `--group-by` works, and the KCI round-trip equals direct
/// annotation counting for both groupings.
#[test]
fn count_index_rejects_conflicting_group_by() {
    let tmp = TempDir::new("index-group-by");
    let sam = tmp.path().join("y.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write y.sam");
    let gtf = tmp.path().join("y.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tt\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n",
        ),
    )
    .expect("write y.gtf");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    // Conflict: index grouped by gene_id, --group-by transcript_id asked.
    let gene_kci = tmp.path().join("gene.kci");
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &gtf,
        "--group-by",
        "gene_id",
        "--output",
        &path_text(&gene_kci),
    ]);
    assert_success(code, &stderr, "index gene_id");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&gene_kci),
        "--group-by",
        "transcript_id",
        "--output",
        &path_text(&tmp.path().join("conflict.tsv")),
    ]);
    assert_ne!(
        code, 0,
        "a --group-by conflicting with the KCI build parameters must fail, not be ignored"
    );
    assert!(stderr.contains("--group-by"), "{stderr}");
    assert!(stderr.contains("gene_id"), "{stderr}");

    // Matching and default --group-by work.
    let out = tmp.path().join("matching.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&gene_kci),
        "--group-by",
        "gene_id",
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count --index with matching --group-by");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t1\n");

    let out = tmp.path().join("default.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&gene_kci),
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count --index with default --group-by");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t1\n");

    // Round-trip for a non-default grouping: index grouped by
    // transcript_id, counted with the matching --group-by, equals
    // counting via --annotation with the same grouping.
    let tx_kci = tmp.path().join("tx.kci");
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &gtf,
        "--group-by",
        "transcript_id",
        "--output",
        &path_text(&tx_kci),
    ]);
    assert_success(code, &stderr, "index transcript_id");
    let out_index = tmp.path().join("via-index.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&tx_kci),
        "--group-by",
        "transcript_id",
        "--output",
        &path_text(&out_index),
    ]);
    assert_success(code, &stderr, "count --index transcript_id");
    assert_eq!(
        fs::read_to_string(&out_index).expect("count output"),
        "T1\t1\nT2\t0\n",
        "the KCI round-trip must reproduce the transcript grouping"
    );
    let out_annotation = tmp.path().join("via-annotation.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &gtf,
        "--group-by",
        "transcript_id",
        "--output",
        &path_text(&out_annotation),
    ]);
    assert_success(code, &stderr, "count --annotation transcript_id");
    assert_eq!(
        fs::read(&out_index).expect("index output"),
        fs::read(&out_annotation).expect("annotation output"),
        "KCI round-trip must equal direct annotation counting"
    );
}

/// A `count --index` run WITHOUT explicit `--feature`/`--group-by` must
/// use the index's baked-in build parameters as-is: the clap defaults
/// must not trigger a spurious conflict with a non-default KCI build.
#[test]
fn count_index_without_flags_uses_baked_in_group_by() {
    let tmp = TempDir::new("index-no-flags");
    let sam = tmp.path().join("y.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write y.sam");
    let gtf = tmp.path().join("y.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tt\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n",
        ),
    )
    .expect("write y.gtf");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    let tx_kci = tmp.path().join("tx.kci");
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &gtf,
        "--group-by",
        "transcript_id",
        "--output",
        &path_text(&tx_kci),
    ]);
    assert_success(code, &stderr, "index transcript_id");

    // No --group-by: the baked-in transcript grouping applies, no
    // cross-check against the clap default "gene_id".
    let out = tmp.path().join("no-flags.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&tx_kci),
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count --index without --group-by");
    assert_eq!(
        fs::read_to_string(&out).expect("count output"),
        "T1\t1\nT2\t0\n",
        "count --index without flags must reproduce the transcript grouping"
    );
}

/// The stored KCI build parameters are authoritative for the whole
/// parse configuration: a conflicting `--feature-type` or `--format` on
/// `count --index` fails explicitly (the cached features cannot serve a
/// different type or format) instead of being silently ignored, matching
/// values and the default path work, and the KCI round-trip stays equal
/// to direct annotation counting. Same defect class as `--group-by`.
#[test]
fn count_index_rejects_conflicting_feature_type_and_format() {
    let tmp = TempDir::new("index-feature-type");
    let sam = tmp.path().join("y.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write y.sam");
    let gtf = tmp.path().join("y.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tt\tCDS\t110\t190\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tt\texon\t901\t1000\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
        ),
    )
    .expect("write y.gtf");
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);

    // Index built with the defaults: feature_type exon, format gtf.
    let kci = tmp.path().join("y.kci");
    let (code, _, stderr) = run_cli(&["index", "--annotation", &gtf, "--output", &path_text(&kci)]);
    assert_success(code, &stderr, "index with defaults");

    // Conflicting --feature-type: the index holds exon features only, a
    // silent exon count would answer a question nobody asked.
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&kci),
        "--feature-type",
        "CDS",
        "--output",
        &path_text(&tmp.path().join("conflict-type.tsv")),
    ]);
    assert_ne!(
        code, 0,
        "a --feature-type conflicting with the KCI build parameters must fail, not be ignored"
    );
    assert!(stderr.contains("--feature-type"), "{stderr}");
    assert!(stderr.contains("exon"), "{stderr}");

    // Conflicting --format: same class.
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&kci),
        "--format",
        "bed",
        "--output",
        &path_text(&tmp.path().join("conflict-format.tsv")),
    ]);
    assert_ne!(
        code, 0,
        "a --format conflicting with the KCI build parameters must fail, not be ignored"
    );
    assert!(stderr.contains("--format"), "{stderr}");
    assert!(stderr.contains("gtf"), "{stderr}");

    // Matching values work and reproduce the annotation run byte-for-byte.
    let out_type = tmp.path().join("matching-type.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&kci),
        "--feature",
        "exon",
        "--output",
        &path_text(&out_type),
    ]);
    assert_success(code, &stderr, "count --index with matching --feature-type");
    let out_format = tmp.path().join("matching-format.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&kci),
        "--format",
        "gtf",
        "--output",
        &path_text(&out_format),
    ]);
    assert_success(code, &stderr, "count --index with matching --format");
    let out_default = tmp.path().join("default.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--index",
        &path_text(&kci),
        "--output",
        &path_text(&out_default),
    ]);
    assert_success(code, &stderr, "count --index with default flags");
    let out_annotation = tmp.path().join("via-annotation.tsv");
    let (code, _, stderr) = run_count_cli(&sam, &gtf, &out_annotation);
    assert_success(code, &stderr, "count --annotation");
    let expected = fs::read(&out_annotation).expect("annotation output");
    for name in ["matching-type", "matching-format", "default"] {
        assert_eq!(
            fs::read(tmp.path().join(format!("{name}.tsv"))).expect("count output"),
            expected,
            "{name} must equal the annotation run"
        );
    }
}

/// One fragment must count once, whatever the record order: two proper
/// pairs inside one exon interleaved by position (coordinate-sorted
/// layout) count 2 under the default `htseq` profile, under explicit
/// `-r name`, under `-r pos`, under the native `count` default order and
/// under `featurecounts -p --countReadPairs`. Regression: the default
/// name-order streaming split each pair's QNAME group into two fragments
/// and silently counted 4. Name-sorted input keeps counting 2, and
/// single-end counting is unchanged.
#[test]
fn htseq_default_counts_coordinate_sorted_pairs_once() {
    let tmp = TempDir::new("pairs-order");
    let gtf = tmp.path().join("g.gtf");
    fs::write(
        &gtf,
        "chr1\tsrc\texon\t100\t300\t.\t+\t.\tgene_id \"G1\";\n",
    )
    .expect("write g.gtf");
    let seq = "A".repeat(10);
    let qual = "I".repeat(10);
    let pair_line = |qname: &str, flag: u16, pos: u64, mate: u64, tlen: i32| {
        format!("{qname}\t{flag}\tchr1\t{pos}\t30\t10M\t=\t{mate}\t{tlen}\t{seq}\t{qual}\tNH:i:1\n")
    };
    let mut pos_sorted = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n");
    pos_sorted.push_str(&pair_line("pairA", 99, 110, 150, 51));
    pos_sorted.push_str(&pair_line("pairB", 99, 120, 160, 51));
    pos_sorted.push_str(&pair_line("pairA", 147, 150, 110, -51));
    pos_sorted.push_str(&pair_line("pairB", 147, 160, 120, -51));
    let pos_sam = tmp.path().join("pos.sam");
    fs::write(&pos_sam, &pos_sorted).expect("write pos.sam");

    let mut name_sorted = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n");
    name_sorted.push_str(&pair_line("pairA", 99, 110, 150, 51));
    name_sorted.push_str(&pair_line("pairA", 147, 150, 110, -51));
    name_sorted.push_str(&pair_line("pairB", 99, 120, 160, 51));
    name_sorted.push_str(&pair_line("pairB", 147, 160, 120, -51));
    let name_sam = tmp.path().join("name.sam");
    fs::write(&name_sam, &name_sorted).expect("write name.sam");

    let single = tmp.path().join("single.sam");
    fs::write(
        &single,
        concat!(
            "@HD\tVN:1.6\n",
            "@SQ\tSN:chr1\tLN:4000\n",
            "r1\t0\tchr1\t101\t30\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tNH:i:1\n",
        ),
    )
    .expect("write single.sam");

    let gtf = path_text(&gtf);
    let pos_sam = path_text(&pos_sam);
    let name_sam = path_text(&name_sam);
    let single = path_text(&single);

    // Default htseq (order name) on coordinate-sorted pairs: 2 fragments.
    let (code, stdout, stderr) = run_cli(&["htseq", "-f", "sam", "-s", "no", &pos_sam, &gtf]);
    assert_success(code, &stderr, "htseq default on pos-sorted pairs");
    assert_eq!(stdout.lines().next(), Some("G1\t2"), "{stdout}");
    assert!(
        stderr.contains("name-sorted") || stderr.contains("grouping"),
        "the fallback to complete QNAME grouping must be reported: {stderr}"
    );

    // Explicit -r name and -r pos agree.
    for order in ["name", "pos"] {
        let (code, stdout, stderr) = run_cli(&[
            "htseq", "-f", "sam", "-s", "no", "-r", order, &pos_sam, &gtf,
        ]);
        assert_success(code, &stderr, "htseq -r on pos-sorted pairs");
        assert_eq!(
            stdout.lines().next(),
            Some("G1\t2"),
            "{stdout} (-r {order})"
        );
    }

    // Name-sorted input under -r name still counts 2 (no regression).
    let (code, stdout, stderr) = run_cli(&[
        "htseq", "-f", "sam", "-s", "no", "-r", "name", &name_sam, &gtf,
    ]);
    assert_success(code, &stderr, "htseq -r name on name-sorted pairs");
    assert_eq!(stdout.lines().next(), Some("G1\t2"), "{stdout}");

    // Native count default order and --order pos agree: one fragment per
    // pair, not one per record.
    let out = tmp.path().join("native-default.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &pos_sam,
        "--annotation",
        &gtf,
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count default order on pos-sorted pairs");
    assert_eq!(
        fs::read_to_string(&out).expect("count output"),
        "G1\t2\n",
        "the native default order must not split QNAME groups"
    );
    let out = tmp.path().join("native-pos.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &pos_sam,
        "--annotation",
        &gtf,
        "--order",
        "pos",
        "--output",
        &path_text(&out),
    ]);
    assert_success(code, &stderr, "count --order pos on pos-sorted pairs");
    assert_eq!(fs::read_to_string(&out).expect("count output"), "G1\t2\n");

    // featureCounts pairs profile agrees (2 fragments, Assigned 2).
    let counts = tmp.path().join("fc.tsv");
    let (code, _, stderr) = run_cli(&[
        "featurecounts",
        "-T",
        "1",
        "-p",
        "--countReadPairs",
        "-a",
        &gtf,
        "-o",
        &path_text(&counts),
        &pos_sam,
    ]);
    assert_success(code, &stderr, "featurecounts pairs");
    let table = fs::read_to_string(&counts).expect("featurecounts table");
    assert!(table.contains("G1\tchr1\t100\t300\t+\t201\t2"), "{table}");
    let summary = fs::read_to_string(tmp.path().join("fc.tsv.summary")).expect("summary");
    assert!(summary.contains("Assigned\t2"), "{summary}");

    // Single-end counting is unchanged: default and pos agree.
    let out_default = tmp.path().join("single-default.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &single,
        "--annotation",
        &gtf,
        "--output",
        &path_text(&out_default),
    ]);
    assert_success(code, &stderr, "count single-end default order");
    assert_eq!(
        fs::read_to_string(&out_default).expect("count output"),
        "G1\t1\n"
    );
    let out_pos = tmp.path().join("single-pos.tsv");
    let (code, _, stderr) = run_cli(&[
        "count",
        "--bam",
        &single,
        "--annotation",
        &gtf,
        "--order",
        "pos",
        "--output",
        &path_text(&out_pos),
    ]);
    assert_success(code, &stderr, "count single-end --order pos");
    assert_eq!(
        fs::read_to_string(&out_pos).expect("count output"),
        "G1\t1\n"
    );
}

#[test]
fn gff3_gene_hierarchy_projected_once_and_cached() {
    let tmp = TempDir::new("gff3-ancestry");
    let gff = tmp.path().join("genes.gff3");
    // Both transcript parents are declared after the shared exon. Its
    // gene must receive exactly one count, even with two parent paths.
    fs::write(
        &gff,
        concat!(
            "##gff-version 3\n",
            "chr1\tfixture\texon\t100\t149\t.\t+\t.\tID=e1;Parent=t1,t2\n",
            "chr1\tfixture\tmRNA\t100\t150\t.\t+\t.\tID=t2;Parent=g1\n",
            "chr1\tfixture\tmRNA\t100\t150\t.\t+\t.\tID=t1;Parent=g1\n",
            "chr1\tfixture\tgene\t100\t150\t.\t+\t.\tID=g1\n",
        ),
    )
    .unwrap();
    let sam = tmp.path().join("reads.sam");
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t110\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*\tNH:i:1\n",
    )
    .unwrap();
    let gff = path_text(&gff);
    let sam = path_text(&sam);
    let (code, stdout, stderr) = run_cli(&["count", "--bam", &sam, "--annotation", &gff]);
    assert_success(code, &stderr, "gene hierarchy");
    assert_eq!(stdout, "g1\t1\n");
    let kci = path_text(&tmp.path().join("genes.kci"));
    let (code, _, stderr) = run_cli(&["index", "--annotation", &gff, "--output", &kci]);
    assert_success(code, &stderr, "index hierarchy");
    let (code, cached, stderr) = run_cli(&["count", "--bam", &sam, "--index", &kci]);
    assert_success(code, &stderr, "cached hierarchy");
    assert_eq!(cached, stdout);
    let (code, by_transcript, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam,
        "--annotation",
        &gff,
        "--group-by",
        "transcript_id",
        "--assign-all",
    ]);
    assert_success(code, &stderr, "transcript hierarchy");
    assert_eq!(by_transcript, "t1\t1\nt2\t1\n");
}

#[test]
fn gff3_invalid_or_unresolved_hierarchy_rejected() {
    let tmp = TempDir::new("gff3-invalid-ancestry");
    let gff = tmp.path().join("genes.gff3");
    let out = path_text(&tmp.path().join("genes.kci"));
    let gff_name = path_text(&gff);
    let cases = [
        (
            "cycle",
            "chr1\ts\texon\t1\t10\t.\t+\t.\tID=e;Parent=t\nchr1\ts\tmRNA\t1\t10\t.\t+\t.\tID=t;Parent=e\n",
        ),
        (
            "unresolved parent",
            "chr1\ts\texon\t1\t10\t.\t+\t.\tID=e;Parent=t\n",
        ),
        (
            "conflicting chromosome",
            "chr1\ts\texon\t1\t10\t.\t+\t.\tParent=g\nchr2\ts\tgene\t1\t10\t.\t+\t.\tID=g\n",
        ),
        (
            "conflicting chromosome or strand",
            "chr1\ts\texon\t1\t10\t.\t+\t.\tParent=g\nchr1\ts\tgene\t1\t10\t.\t-\t.\tID=g\n",
        ),
    ];
    for (expected, annotation) in cases {
        fs::write(&gff, annotation).unwrap();
        let (code, _, stderr) = run_cli(&["index", "--annotation", &gff_name, "--output", &out]);
        assert_ne!(code, 0, "{annotation}");
        assert!(stderr.contains(expected), "{stderr}");
    }
}

#[test]
fn multi_sample_mtx_and_bundle_preserve_axes() {
    let tmp = TempDir::new("mtx-bulk");
    let annotation = tmp.path().join("genes.gtf");
    fs::write(
        &annotation,
        concat!(
            "chr1\ts\texon\t1\t100\t.\t+\t.\tgene_id \"A\";\n",
            "chr1\ts\texon\t101\t200\t.\t+\t.\tgene_id \"B\";\n",
            "chr1\ts\texon\t201\t300\t.\t+\t.\tgene_id \"C\";\n",
        ),
    )
    .unwrap();
    let z = tmp.path().join("z.sam");
    let a = tmp.path().join("a.sam");
    fs::write(
        &z,
        concat!(
            "@SQ\tSN:chr1\tLN:1000\n",
            "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*\tNH:i:1\n",
            "r2\t0\tchr1\t5\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*\tNH:i:1\n",
        ),
    )
    .unwrap();
    fs::write(
        &a,
        concat!(
            "@SQ\tSN:chr1\tLN:1000\n",
            "r1\t0\tchr1\t201\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*\tNH:i:1\n",
        ),
    )
    .unwrap();
    let z = path_text(&z);
    let a = path_text(&a);
    let annotation = path_text(&annotation);
    let args = [
        "count",
        "--bam",
        &z,
        "--bam",
        &a,
        "--annotation",
        &annotation,
    ];
    let (code, stdout, stderr) = run_cli(&[args.as_slice(), &["--out-format", "mtx"]].concat());
    assert_success(code, &stderr, "multi-column matrix");
    let expected = "%%MatrixMarket matrix coordinate integer general\n3 2 2\n1 1 2\n3 2 1\n";
    assert_eq!(stdout, expected);
    let bundle = tmp.path().join("bundle");
    let bundle_name = path_text(&bundle);
    let bundle_args = [
        args.as_slice(),
        &["--out-format", "mtx-bundle", "--output", &bundle_name],
    ]
    .concat();
    let (code, _, stderr) = run_cli(&bundle_args);
    assert_success(code, &stderr, "bulk bundle");
    let decode = |name: &str| {
        use std::io::Read as _;
        let mut text = String::new();
        flate2::read::GzDecoder::new(fs::File::open(bundle.join(name)).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        text
    };
    assert_eq!(decode("matrix.mtx.gz"), expected);
    assert_eq!(decode("features.tsv.gz"), "A\nB\nC\n");
    assert_eq!(decode("samples.tsv.gz"), format!("{z}\n{a}\n"));
    let meta: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(bundle.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(meta["shape"], serde_json::json!([3, 2]));
    assert_eq!(meta["columns"], "samples");
    assert_eq!(meta["coverage"], "complete");
    assert_eq!(meta["source_unit"], meta["counting_unit"]);
    assert_eq!(meta["feature_type"], "exon");
    let qc = fs::read_to_string(bundle.join("sample_qc.jsonl")).unwrap();
    let samples: Vec<serde_json::Value> = qc
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect();
    assert_eq!(samples.len(), 2);
    assert_eq!(samples[0]["assigned"], 2);
    assert_eq!(samples[1]["assigned"], 1);
    let (code, _, _) = run_cli(&bundle_args);
    assert_ne!(code, 0, "existing outputs must be preserved");
    assert_eq!(decode("matrix.mtx.gz"), expected);
}

#[test]
fn input_validation_and_output_pair_transaction() {
    let tmp = TempDir::new("input-validation");
    let sam = tmp.path().join("reads.sam");
    let ann = tmp.path().join("genes.gtf");
    let sam_name = path_text(&sam);
    let ann_name = path_text(&ann);
    let args = ["count", "--bam", &sam_name, "--annotation", &ann_name];
    let valid = "chr1\ts\texon\t1\t50\t.\t+\t.\tgene_id \"G\";\n";
    fs::write(&ann, valid).unwrap();
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t1\t60\t10M\t*\t0\t0\tAAAA\t*\n",
    )
    .unwrap();
    let (code, _, stderr) = run_cli(&args);
    assert_ne!(code, 0);
    assert!(stderr.contains("SEQ length"), "{stderr}");
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*\n",
    )
    .unwrap();
    let (code, stdout, stderr) = run_cli(&args);
    assert_success(code, &stderr, "valid input");
    assert_eq!(stdout, "G\t1\n");
    for (text, why) in [
        (
            "chr1\ts\tCDS\t1\t50\t.\t+\t0\tgene_id \"G\";\n".into(),
            "no selected features",
        ),
        (
            format!("{valid}chr1\ts\texon\t11\t50\t.\t-\t.\tgene_id \"G\";\n"),
            "conflicting strands",
        ),
    ] {
        fs::write(&ann, text).unwrap();
        let (code, _, stderr) = run_cli(&args);
        assert_ne!(code, 0);
        assert!(stderr.contains(why), "{stderr}");
    }
    fs::write(&ann, valid).unwrap();
    let out = tmp.path().join("previous");
    let summary = tmp.path().join("previous.summary");
    fs::write(&out, "old counts").unwrap();
    fs::create_dir(&summary).unwrap();
    let out_name = path_text(&out);
    let fc = ["featurecounts", "-a", &ann_name, "-o", &out_name, &sam_name];
    let (code, _, _) = run_cli(&fc);
    assert_ne!(code, 0);
    assert_eq!(fs::read_to_string(&out).unwrap(), "old counts");
    fs::remove_dir(&summary).unwrap();
    let (code, _, stderr) = run_cli(&fc);
    assert_success(code, &stderr, "publication pair");
    assert!(fs::read_to_string(&out).unwrap().contains("G\tchr1"));
    assert!(
        fs::read_to_string(&summary)
            .unwrap()
            .contains("Assigned\t1")
    );
    let bed = tmp.path().join("genes.bed");
    fs::write(&bed, "chr1\t0\t50\n").unwrap();
    let bed_name = path_text(&bed);
    let (code, stdout, stderr) = run_cli(&[
        "count",
        "--bam",
        &sam_name,
        "--annotation",
        &bed_name,
        "--format",
        "bed3",
    ]);
    assert_success(code, &stderr, "true BED3");
    assert_eq!(stdout, "chr1:0-50\t1\n");
}

#[test]
fn gtf_repeated_group_labels_use_an_explicit_policy() {
    let temp = TempDir::new("gtf-group-values");
    let sam = temp.path().join("reads.sam");
    let gtf = temp.path().join("genes.gtf");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:10\n",
            "read\t0\tx\t1\t60\t3M\t*\t0\t0\tCCC\tIII\n",
        ),
    )
    .unwrap();
    fs::write(
        &gtf,
        "x\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"G\"; gene_id \"G\"; tag \"z\"; tag \"a\"; tag \"z\";\n",
    )
    .unwrap();
    let sam = path_text(&sam);
    let gtf = path_text(&gtf);
    let count = |key, policy| {
        run_cli(&[
            "count",
            "--bam",
            &sam,
            "--annotation",
            &gtf,
            "--group-by",
            key,
            "--group-values",
            policy,
            "--unit",
            "alignment",
            "--assign-all",
        ])
    };
    let (code, got, stderr) = count("gene_id", "strict");
    assert_success(code, &stderr, "same repeated identifier");
    assert_eq!(got, "G\t1\n");

    for (policy, expected) in [("first", "z\t1\n"), ("all", "a\t1\nz\t1\n")] {
        let (code, got, stderr) = count("tag", policy);
        assert_success(code, &stderr, policy);
        assert_eq!(got, expected);
    }
    let (code, _, stderr) = count("tag", "strict");
    assert_ne!(code, 0);
    assert!(stderr.contains("conflicting `tag` values"), "{stderr}");

    fs::write(
        &gtf,
        "x\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"G\"; gene_id \"H\";\n",
    )
    .unwrap();
    let (code, _, stderr) = count("gene_id", "strict");
    assert_ne!(code, 0);
    assert!(stderr.contains("conflicting `gene_id` values"), "{stderr}");
    let (code, _, stderr) = count("gene_id", "all");
    assert_ne!(code, 0);
    assert!(stderr.contains("requires strict"), "{stderr}");
}

#[test]
fn gff3_group_values_are_consistent_across_input_paths() {
    let temp = TempDir::new("gff3-group-values");
    let sam = temp.path().join("reads.sam");
    fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:20\n",
            "read1\t0\tx\t1\t60\t3M\t*\t0\t0\tCCC\tIII\n",
            "read2\t0\tx\t7\t60\t3M\t*\t0\t0\tAAA\tIII\n",
        ),
    )
    .unwrap();
    let sam = path_text(&sam);
    let count_args = ["--bam", &sam, "--unit", "alignment", "--assign-all"];
    for (scenario, first_alias, strict, first, all) in [
        (
            "distinct",
            "Z,A,Z;Alias=A",
            None,
            "A,B\t1\nZ\t1\n",
            "A\t1\nA,B\t1\nZ\t1\n",
        ),
        (
            "repeated",
            "Z,Z;Alias=Z",
            Some("A,B\t1\nZ\t1\n"),
            "A,B\t1\nZ\t1\n",
            "A,B\t1\nZ\t1\n",
        ),
    ] {
        let source = format!(
            "##gff-version 3\nx\ttest\texon\t1\t3\t.\t+\t.\tAlias={first_alias}\nx\ttest\texon\t7\t9\t.\t+\t.\tAlias=A%2CB\n"
        );
        let gff3 = temp.path().join(format!("{scenario}.gff3"));
        fs::write(&gff3, &source).unwrap();
        let annotations = [gff3];
        #[cfg(feature = "kref")]
        let annotations = {
            use kira_reference::{BuildOptions, ReferenceBuilder, annotation::Format};

            let [gff3] = annotations;
            let kref = temp.path().join(format!("{scenario}.kref"));
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            builder
                .add_annotation(source.as_bytes(), Format::Gff3)
                .unwrap();
            builder.finish(&kref).unwrap();
            [gff3, kref]
        };

        for path in annotations {
            let annotation = path_text(&path);
            for (policy, expected) in [
                ("strict", strict),
                ("first", Some(first)),
                ("all", Some(all)),
            ] {
                let group_args = ["--group-by", "Alias", "--group-values", policy];
                let mut direct = vec!["count", "--annotation", &annotation];
                direct.extend(count_args);
                direct.extend(group_args);
                let (code, output, error) = run_cli(&direct);
                let context = format!("{annotation} with {policy}");
                if let Some(expected) = expected {
                    assert_success(code, &error, &context);
                    assert_eq!(output, expected, "{context}");
                } else {
                    assert_ne!(code, 0, "{context}");
                    assert!(output.is_empty(), "{context}");
                    assert!(
                        error.contains("conflicting Alias values")
                            || error.contains("conflicting `Alias` values"),
                        "{context}: {error}"
                    );
                }

                let index = format!("{annotation}.{policy}.kci");
                let mut build = vec!["index", "--annotation", &annotation, "--output", &index];
                build.extend(group_args);
                let (code, _, error) = run_cli(&build);
                if let Some(expected) = expected {
                    assert_success(code, &error, &context);
                    let mut indexed = vec!["count", "--index", &index];
                    indexed.extend(count_args);
                    let (code, output, error) = run_cli(&indexed);
                    assert_success(code, &error, &context);
                    assert_eq!(output, expected, "{context}");
                } else {
                    assert_ne!(code, 0, "{context}");
                    assert!(!Path::new(&index).exists(), "{context}");
                }
            }
        }
    }
}

#[test]
fn strict_reference_refuses_text_derived_kci() {
    let temp = TempDir::new("strict-legacy-kci");
    let kci = path_text(&temp.path().join("genes.kci"));
    let annotation = path_text(&fixture("genes.gtf"));
    let (code, _, stderr) = run_cli(&["index", "--annotation", &annotation, "--output", &kci]);
    assert_success(code, &stderr, "text-derived KCI build");
    assert_eq!(&fs::read(&kci).unwrap()[4..8], &3u32.to_le_bytes());
    let input = path_text(&fixture("reads.sam"));
    let (code, _, stderr) = run_cli(&[
        "count",
        "--index",
        &kci,
        "--bam",
        &input,
        "--strict-reference",
    ]);
    assert_ne!(code, 0);
    assert!(stderr.contains("requires sequence identities"), "{stderr}");
}

#[test]
fn kci_records_grouping_and_alias_provenance() {
    let temp = TempDir::new("kci-provenance");
    let path = |name: &str| path_text(&temp.path().join(name));
    let (annotation, sam, aliases) = (path("test.gtf"), path("test.sam"), path("aliases.tsv"));
    fs::write(
        &annotation,
        "x\ttest\texon\t1\t3\t.\t+\t.\tgene_id \"G\"; tag \"z\"; tag \"a\";\n",
    )
    .unwrap();
    fs::write(
        &sam,
        "@SQ\tSN:chrX\tLN:10\nread\t0\tchrX\t1\t60\t3M\t*\t0\t0\tCCC\tIII\n",
    )
    .unwrap();
    fs::write(&aliases, "x\tchrX\n").unwrap();
    for (policy, expected) in [("first", "z\t1"), ("all", "a\t1\nz\t1")] {
        let kci = path(&format!("{policy}.kci"));
        let (code, _, stderr) = run_cli(&[
            "index",
            "--annotation",
            &annotation,
            "--output",
            &kci,
            "--group-by",
            "tag",
            "--group-values",
            policy,
            "--alias-map",
            &aliases,
        ]);
        assert_success(code, &stderr, "index");
        let (code, inspect, stderr) = run_cli(&["inspect", "--index", &kci]);
        assert_success(code, &stderr, "inspect");
        assert!(inspect.contains("KCI index: version 3"), "{inspect}");
        assert!(
            inspect.contains(&format!("\"group_values\":\"{policy}\"")),
            "{inspect}"
        );
        let out = path(policy);
        let (code, _, stderr) = run_cli(&[
            "--memory-limit",
            "1K",
            "run",
            "--index",
            &kci,
            "--bam",
            &sam,
            "--out-dir",
            &out,
            "--unit",
            "alignment",
            "--assign-all",
        ]);
        assert_success(code, &stderr, "run");
        let counts = fs::read_to_string(Path::new(&out).join("counts.tsv")).unwrap();
        assert!(counts.contains(expected), "{counts}");
        let summary: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(Path::new(&out).join("summary.json")).unwrap(),
        )
        .unwrap();
        let provenance = &summary["annotation_provenance"];
        assert_eq!(provenance["group_values"], policy);
        assert_eq!(provenance["aliases"], serde_json::json!({"x": "chrX"}));
        assert_eq!(
            provenance["source_annotation_fingerprint"]
                .as_str()
                .unwrap()
                .len(),
            16
        );
    }
}

#[test]
fn inspection_and_validation_stream_kci_sections() {
    let temp = TempDir::new("kci-stream");
    let kci = path_text(&temp.path().join("genes.kci"));
    let annotation = path_text(&fixture("genes.gtf"));
    let (code, _, stderr) = run_cli(&["index", "--annotation", &annotation, "--output", &kci]);
    assert_success(code, &stderr, "KCI build");

    let (code, good, stderr) = run_cli(&["--memory-limit", "1024", "inspect", "--index", &kci]);
    assert_success(code, &stderr, "streamed KCI inspection");
    assert!(good.contains("validation: ok"), "{good}");
    assert!(good.contains("build provenance "), "{good}");
    let (code, _, stderr) = run_cli(&["--memory-limit", "1024", "validate", "--index", &kci]);
    assert_success(code, &stderr, "streamed KCI validation");

    let mut bytes = fs::read(&kci).unwrap();
    let n = u32::from_le_bytes(bytes[36..40].try_into().unwrap()) as usize;
    let entry = bytes[40..40 + n * 32]
        .as_chunks::<32>()
        .0
        .iter()
        .find(|row| row[..4] == 9u32.to_le_bytes())
        .unwrap();
    let offset = u64::from_le_bytes(entry[8..16].try_into().unwrap()) as usize;
    let length = u64::from_le_bytes(entry[16..24].try_into().unwrap()) as usize;
    bytes[offset + length - 1] ^= 1;
    fs::write(&kci, bytes).unwrap();

    let (code, header, stderr) = run_cli(&["inspect", "--index", &kci, "--header-only"]);
    assert_success(code, &stderr, "header-only KCI inspection");
    assert!(
        header.contains("validation: not run (header only)"),
        "{header}"
    );
    assert!(header.contains("crc not checked"), "{header}");
    let (code, full, stderr) = run_cli(&["--memory-limit", "1024", "inspect", "--index", &kci]);
    assert_success(code, &stderr, "display KCI corruption");
    assert!(full.contains("build_provenance: CRC mismatch"), "{full}");
    assert!(!full.contains("validation: ok"), "{full}");
    let (code, _, stderr) = run_cli(&["--memory-limit", "1024", "validate", "--index", &kci]);
    assert_ne!(code, 0);
    assert!(
        stderr.contains("build_provenance: CRC mismatch"),
        "{stderr}"
    );
}

#[test]
fn index_input_policy_is_shared_by_library_and_cli() {
    use kira_count::alignment::LibraryCheck;
    use kira_count::annotation::GroupValuePolicy;
    use kira_count::counting::{CountingUnit, Filters, NonUnique, Strandedness};
    use kira_count::error::Error;
    use kira_count::interval::OverlapMode;
    use kira_count::pairing::InputOrder;
    use kira_count::pipeline::{
        CountInput, CountOptions, CountParams, GroupValueRequirement,
        run_count_with_group_requirement, run_count_with_options,
    };

    let root = TempDir::new("index-input-options");
    let reads = root.path().join("reads.sam");
    let annotation = root.path().join("source.gtf");
    let index = root.path().join("built.kci");
    fs::write(
        &reads,
        "@SQ\tSN:chr1\tLN:20\nr\t0\tchr1\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n",
    )
    .unwrap();
    fs::write(
        &annotation,
        "chr1\ttest\texon\t1\t3\t.\t+\t.\ttag \"A\"; tag \"B\";\n",
    )
    .unwrap();
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &path_text(&annotation),
        "--group-by",
        "tag",
        "--group-values",
        "first",
        "--output",
        &path_text(&index),
    ]);
    assert_success(code, &stderr, "build KCI with a nondefault policy");
    let mut params = CountParams {
        inputs: vec![CountInput {
            path: path_text(&reads),
            name: "test".into(),
        }],
        annotation: None,
        index: Some(index.clone()),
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
    let mut options = CountOptions::default();
    let result = run_count_with_options(&params, &options).unwrap();
    assert_eq!(result.feature_ids(), ["A"]);
    assert_eq!(result.counters()[0].stats.assigned, 1);

    let check_group_requirement = |policy, text, matches| {
        let result = run_count_with_group_requirement(
            &params,
            &options,
            GroupValueRequirement::Require(policy),
        );
        let (code, stdout, stderr) = run_cli(&[
            "count",
            "--bam",
            &path_text(&reads),
            "--index",
            &path_text(&index),
            "--group-values",
            text,
        ]);
        if matches {
            let run = result.unwrap();
            assert_eq!(run.feature_ids(), ["A"]);
            assert_eq!(run.counters()[0].stats.assigned, 1);
            assert_success(code, &stderr, "matching grouping requirement");
            assert_eq!(stdout, "A\t1\n");
        } else {
            let failure = result.err().expect("grouping mismatch");
            assert_ne!(code, 0);
            assert!(stderr.contains(&failure.to_string()), "{stderr}");
            assert!(
                stderr.contains("--group-values strict conflicts"),
                "{stderr}"
            );
        }
    };
    check_group_requirement(GroupValuePolicy::Strict, "strict", false);
    check_group_requirement(GroupValuePolicy::First, "first", true);

    for (flag, value) in [("--group-values", "all"), ("--alias-map", "missing.tsv")] {
        if flag == "--group-values" {
            options.group_values = GroupValuePolicy::All;
        } else {
            params.alias_map = Some(value.into());
        }
        let failure = run_count_with_options(&params, &options)
            .err()
            .expect("configuration error");
        assert!(matches!(failure, Error::Config(_)), "{failure}");
        assert!(failure.to_string().contains(flag), "{failure}");
        let (code, _, stderr) = run_cli(&[
            "count",
            "--bam",
            &path_text(&reads),
            "--index",
            &path_text(&index),
            flag,
            value,
        ]);
        assert_ne!(code, 0);
        assert!(stderr.contains(&failure.to_string()), "{stderr}");
        options.group_values = GroupValuePolicy::Strict;
        params.alias_map = None;
    }

    params.feature_type = "CDS".into();
    let failure = run_count_with_options(&params, &options)
        .err()
        .expect("nondefault feature type mismatch");
    assert!(failure.to_string().contains("--feature-type CDS conflicts"));
    params.feature_type = "exon".into();
    params.group_by = "gene_name".into();
    let failure = run_count_with_options(&params, &options)
        .err()
        .expect("nondefault grouping mismatch");
    assert!(
        failure
            .to_string()
            .contains("--group-by gene_name conflicts")
    );
    params.group_by = "tag".into();
    assert!(run_count_with_options(&params, &options).is_ok());

    params.annotation = Some(annotation);
    let failure = run_count_with_options(&params, &options)
        .err()
        .expect("configuration error");
    assert!(failure.to_string().contains("--annotation conflicts"));
}

#[test]
fn counting_enforces_kci_table_budget_independently_of_io_buffer() {
    let root = TempDir::new("kci-decoded-budget");
    let kci = path_text(&root.path().join("genes.kci"));
    let gtf = path_text(&fixture("genes.gtf"));
    let sam = path_text(&fixture("reads.sam"));
    let (code, _, stderr) = run_cli(&["index", "--annotation", &gtf, "--output", &kci]);
    assert_success(code, &stderr, "build KCI");
    let (_, memory) = kira_count::kci::load_file_with_budget(Path::new(&kci), 1, u64::MAX)
        .expect("load independently of the I/O buffer size");
    for limit in [1, memory.decoded_bytes] {
        let (code, _, stderr) = run_cli(&[
            "--memory-limit",
            &limit.to_string(),
            "count",
            "--index",
            &kci,
            "--bam",
            &sam,
            "--unit",
            "alignment",
        ]);
        assert_ne!(code, 0);
        assert!(
            stderr.contains("KCI table memory limit exceeded"),
            "{stderr}"
        );
    }
    let (code, counts, stderr) = run_cli(&[
        "--memory-limit",
        "1M",
        "--verbose",
        "count",
        "--index",
        &kci,
        "--bam",
        &sam,
        "--unit",
        "alignment",
    ]);
    assert_success(
        code,
        &stderr,
        "count with room for decoded and derived tables",
    );
    for label in [
        "KCI table estimate",
        "reading, decoding and checksums",
        "structural validation",
        "feature unions",
        "alignment counting",
    ] {
        assert!(stderr.contains(label), "{label}: {stderr}");
    }
    let (code, direct, stderr) = run_cli(&[
        "count",
        "--annotation",
        &gtf,
        "--bam",
        &sam,
        "--unit",
        "alignment",
    ]);
    assert_success(code, &stderr, "direct annotation control");
    assert_eq!(counts, direct);
}

#[test]
fn chromosome_aliases_cannot_merge_annotation_contigs() {
    let tmp = TempDir::new("alias-collision");
    let aliases = tmp.path().join("alias.tsv");
    let output = tmp.path().join("annotation.kci");
    let sam = path_text(&fixture("reads.sam"));
    let output = path_text(&output);
    let count_output = path_text(&tmp.path().join("counts.tsv"));
    let cases = [
        (
            "gtf",
            "1\ts\texon\t1\t5\t.\t+\t.\tgene_id \"one\";\n2\ts\texon\t1\t5\t.\t+\t.\tgene_id \"two\";\n",
        ),
        (
            "gff3",
            "1\ts\texon\t1\t5\t.\t+\t.\tgene_id=one\n2\ts\texon\t1\t5\t.\t+\t.\tgene_id=two\n",
        ),
        ("bed3", "1\t0\t5\n2\t0\t5\n"),
        ("bed", "1\t0\t5\tone\t0\t+\n2\t0\t5\ttwo\t0\t+\n"),
        (
            "bed12",
            "1\t0\t5\tone\t0\t+\t0\t5\t0\t1\t5\t0\n2\t0\t5\ttwo\t0\t+\t0\t5\t0\t1\t5\t0\n",
        ),
        ("saf", "one\t1\t1\t5\t+\ntwo\t2\t1\t5\t+\n"),
    ];
    for (format, contents) in cases {
        let annotation = tmp.path().join(format!("ann.{format}"));
        fs::write(&annotation, contents).unwrap();
        let annotation = path_text(&annotation);
        let alias_path = path_text(&aliases);
        let input = [
            "--annotation",
            annotation.as_str(),
            "--format",
            format,
            "--alias-map",
            alias_path.as_str(),
        ];

        fs::write(&aliases, "1\tchr1\n1\tchr1\n2\tchr2\n").unwrap();
        let (code, _, stderr) = run_cli(&[&["index"], &input[..], &["--output", &output]].concat());
        assert_success(code, &stderr, format);

        for (aliases_text, expected) in [
            ("1\tchr1\n1\tchrX\n", "conflicting chromosome aliases"),
            ("1\tchr1\n2\tchr1\n", "chromosome alias collision"),
            ("1\t2\n", "chromosome alias collision"),
        ] {
            fs::write(&aliases, aliases_text).unwrap();
            let (code, _, stderr) =
                run_cli(&[&["index"], &input[..], &["--output", &output]].concat());
            assert_ne!(code, 0, "{format} index accepted {aliases_text:?}");
            assert!(stderr.contains(expected), "{format}: {stderr}");
            let (code, _, stderr) = run_cli(
                &[
                    &["count", "--bam", &sam],
                    &input[..],
                    &["--output", &count_output],
                ]
                .concat(),
            );
            assert_ne!(code, 0, "{format} count accepted {aliases_text:?}");
            assert!(stderr.contains(expected), "{format}: {stderr}");
        }
    }
}

#[test]
fn kci_inspection_streams_query_tables_but_enforces_the_metadata_budget() {
    let temp = TempDir::new("kci-budgeted-validation");
    let annotation = temp.path().join("large.gtf");
    let mut contents = String::new();
    use std::fmt::Write as _;
    for chromosome in ["chr1", "chr2"] {
        for i in 0..2_048 {
            let start = i * 20_000 + 1;
            writeln!(
                contents,
                "{chromosome}\ts\texon\t{start}\t{}\t.\t+\t.\tgene_id \"one\";",
                start + 4,
            )
            .unwrap();
        }
    }
    fs::write(&annotation, contents).unwrap();
    let kci_path = temp.path().join("large.kci");
    let kci = path_text(&kci_path);
    let (code, _, stderr) = run_cli(&[
        "index",
        "--annotation",
        &path_text(&annotation),
        "--output",
        &kci,
    ]);
    assert_success(code, &stderr, "KCI build");
    assert!(fs::metadata(&kci_path).unwrap().len() > 100_000);
    assert!(matches!(
        kira_count::kci::load_file_with_budget(&kci_path, 1024, 1024),
        Err(kira_count::error::Error::KciMemoryLimit { .. })
    ));
    for command in ["inspect", "validate"] {
        let (code, stdout, stderr) = run_cli(&["--memory-limit", "1024", command, "--index", &kci]);
        assert_success(code, &stderr, command);
        if command == "inspect" {
            assert!(stdout.contains("validation: ok"), "{stdout}");
        }

        let (code, _, stderr) = run_cli(&["--memory-limit", "1", command, "--index", &kci]);
        assert_ne!(code, 0);
        assert!(
            stderr.contains("KCI table memory limit exceeded"),
            "{stderr}"
        );
    }
    let (code, stdout, stderr) = run_cli(&[
        "--memory-limit",
        "1",
        "inspect",
        "--index",
        &kci,
        "--header-only",
    ]);
    assert_success(code, &stderr, "header-only inspection");
    assert!(stdout.contains("validation: not run (header only)"));
}
