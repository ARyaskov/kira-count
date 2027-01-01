//! Output writers for native, HTSeq-compatible and featureCounts-compatible
//! tables, MatrixMarket/MEX matrices, summaries and atomic file placement.
//!
//! Matrix rows and columns preserve the supplied feature and sample order.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use flate2::Compression;
use flate2::write::GzEncoder;

use crate::aggregate::{Counter, fmt_fixed};
use crate::annotation::FeatureRecord;
use crate::compatibility::HTSEQ_SPECIAL;
use crate::counting::{SCALE, Stats};
use crate::error::{Error, Result};
use crate::index::FeatureIndex;
use crate::interval::{Interval, Strand, merge_segments};
use crate::pipeline::{
    CountParams, CountRun, ExecutionOptions, GroupValueRequirement, for_each_count_column_ready,
};

/// Delimited text table flavor for native output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TableFormat {
    /// Tab-separated values.
    Tsv,
    /// Comma-separated values with minimal quoting.
    Csv,
}

/// Quotes a field for CSV output only when it contains a separator,
/// quote or newline.
fn csv_field(text: &str) -> String {
    if text.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", text.replace('"', "\"\""))
    } else {
        text.to_string()
    }
}

/// Single-character rendering of a strand (`+`, `-`, `.`).
fn strand_char(strand: Strand) -> char {
    match strand {
        Strand::Forward => '+',
        Strand::Reverse => '-',
        Strand::Unknown => '.',
    }
}

/// The count cell for feature `index`: the integer vector when integral
/// output is requested, otherwise the exact fixed-point total
/// (`integer + fractional`) formatted by [`fmt_fixed`].
fn count_cell(counter: &Counter, index: usize, fractional: bool) -> String {
    let integer = counter.integer.get(index).copied().unwrap_or(0);
    if fractional {
        let partial = counter.fractional.get(index).copied().unwrap_or(0);
        fmt_fixed(i128::from(integer) * SCALE + partial)
    } else {
        integer.to_string()
    }
}

fn validate_table_counters(rows: usize, counters: &[&Counter]) -> Result<()> {
    for counter in counters {
        if counter.n_features != rows
            || counter.integer.len() != rows
            || (!counter.fractional.is_empty() && counter.fractional.len() != rows)
        {
            return Err(Error::Config(
                "table counter length differs from feature axis".into(),
            ));
        }
    }
    Ok(())
}

fn validate_table_columns(names: &[String], columns: usize) -> Result<()> {
    if names.len() != columns {
        return Err(Error::Config(
            "table requires one value column per sample name".into(),
        ));
    }
    Ok(())
}

/// Writes the native per-feature table: rows sorted by feature id, one
/// count column. With `fractional` the count is the exact fixed-point
/// total; otherwise only the integer vector is printed.
pub fn write_native(
    w: &mut dyn Write,
    feature_ids: &[String],
    counter: &Counter,
    fmt: TableFormat,
    fractional: bool,
) -> Result<()> {
    validate_table_counters(feature_ids.len(), &[counter])?;
    let mut order: Vec<usize> = (0..feature_ids.len()).collect();
    order.sort_unstable_by(|&a, &b| feature_ids[a].cmp(&feature_ids[b]));
    for i in order {
        let cell = count_cell(counter, i, fractional);
        match fmt {
            TableFormat::Tsv => writeln!(w, "{}\t{cell}", feature_ids[i])?,
            TableFormat::Csv => writeln!(w, "{},{cell}", csv_field(&feature_ids[i]))?,
        }
    }
    Ok(())
}

/// Writes HTSeq-count-style output: features sorted alphabetically as
/// `id\tcount`, then the five special counters in [`HTSEQ_SPECIAL`] order
/// (missing counters as 0). No header and no extra text. With `fractional`
/// the count is the exact fixed-point total (`integer + fractional`,
/// HTSeq `--nonunique fraction` semantics); otherwise only the integer
/// vector is printed.
pub fn write_htseq(
    w: &mut dyn Write,
    feature_ids: &[String],
    counter: &Counter,
    fractional: bool,
) -> Result<()> {
    validate_table_counters(feature_ids.len(), &[counter])?;
    let mut order: Vec<usize> = (0..feature_ids.len()).collect();
    order.sort_unstable_by(|&a, &b| feature_ids[a].cmp(&feature_ids[b]));
    for i in order {
        writeln!(
            w,
            "{}\t{}",
            feature_ids[i],
            count_cell(counter, i, fractional)
        )?;
    }
    for name in HTSEQ_SPECIAL {
        let count = counter.special.get(name).copied().unwrap_or(0);
        writeln!(w, "{name}\t{count}")?;
    }
    Ok(())
}

/// Writes a native table with one count column per sample: a
/// `feature\t<sample>...` header row, then one row per feature in sorted
/// identifier order using the same cell logic as [`write_native`].
pub fn write_native_multi(
    w: &mut dyn Write,
    feature_ids: &[String],
    sample_names: &[String],
    counters: &[&Counter],
    fmt: TableFormat,
    fractional: bool,
) -> Result<()> {
    validate_table_columns(sample_names, counters.len())?;
    validate_table_counters(feature_ids.len(), counters)?;
    let join = |cells: &[String]| match fmt {
        TableFormat::Tsv => cells.join("\t"),
        TableFormat::Csv => cells
            .iter()
            .map(|cell| csv_field(cell))
            .collect::<Vec<_>>()
            .join(","),
    };
    let mut header = vec!["feature".to_string()];
    header.extend(sample_names.iter().cloned());
    writeln!(w, "{}", join(&header))?;
    let mut order: Vec<usize> = (0..feature_ids.len()).collect();
    order.sort_unstable_by(|&a, &b| feature_ids[a].cmp(&feature_ids[b]));
    for i in order {
        let mut cells = vec![feature_ids[i].clone()];
        for counter in counters {
            cells.push(count_cell(counter, i, fractional));
        }
        writeln!(w, "{}", join(&cells))?;
    }
    Ok(())
}

/// Writes HTSeq-count-style output with one count column per alignment
/// input (no header): sorted `id` rows using the same cell logic as
/// [`write_htseq`], then the five special counters in [`HTSEQ_SPECIAL`]
/// order. No extra text on stdout.
pub fn write_htseq_multi(
    w: &mut dyn Write,
    feature_ids: &[String],
    counters: &[&Counter],
    fractional: bool,
) -> Result<()> {
    validate_table_counters(feature_ids.len(), counters)?;
    let mut order: Vec<usize> = (0..feature_ids.len()).collect();
    order.sort_unstable_by(|&a, &b| feature_ids[a].cmp(&feature_ids[b]));
    for i in order {
        let mut cells = vec![feature_ids[i].clone()];
        for counter in counters {
            cells.push(count_cell(counter, i, fractional));
        }
        writeln!(w, "{}", cells.join("\t"))?;
    }
    for name in HTSEQ_SPECIAL {
        let mut cells = vec![name.to_string()];
        for counter in counters {
            cells.push(counter.special.get(name).copied().unwrap_or(0).to_string());
        }
        writeln!(w, "{}", cells.join("\t"))?;
    }
    Ok(())
}

/// One featureCounts count-table row. `chr`, `start`, `end` and `strand`
/// are parallel vectors with one entry per EXON block, in annotation
/// order (executed featureCounts 2.1.1 emits `;`-joined per-exon values,
/// e.g. `chr1;chr1`, `101;301`, `200;400`, `+;+` for a two-exon gene).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FeatureCountsRow {
    /// Group identifier (gene id) exactly as interned.
    pub geneid: String,
    /// Chromosome names, one per exon block.
    pub chr: Vec<String>,
    /// 1-based inclusive exon starts, parallel to `chr`.
    pub start: Vec<u64>,
    /// 1-based inclusive exon ends, parallel to `chr`.
    pub end: Vec<u64>,
    /// Exon strands, parallel to `chr` (each exon keeps its own record's
    /// strand).
    pub strand: Vec<Strand>,
    /// Total length of MERGED non-overlapping exon blocks.
    pub length: u64,
}

/// Groups annotation records by gene id and converts the internal 0-based
/// half-open coordinates BACK to featureCounts' 1-based inclusive
/// `Start`/`End` columns, one value per exon block in annotation order
/// (verified against executed featureCounts 2.1.1). `Length` REMAINS the
/// sum of MERGED non-overlapping exon blocks (overlapping or adjacent
/// exons count once). Rows follow sorted gene ids — the same order as
/// [`FeatureIndex::feature_ids`] and the counter vectors. Only records
/// whose group id is interned in `index` are emitted.
pub fn build_featurecounts_rows(
    index: &FeatureIndex,
    records: &[FeatureRecord],
) -> Result<Vec<FeatureCountsRow>> {
    let mut by_gene: BTreeMap<&str, Vec<&FeatureRecord>> = BTreeMap::new();
    for record in records {
        let interned = index
            .feature_ids
            .binary_search_by(|f| f.as_str().cmp(record.group_id.as_str()))
            .is_ok();
        if interned {
            by_gene
                .entry(record.group_id.as_str())
                .or_default()
                .push(record);
        }
    }
    let mut rows = Vec::with_capacity(by_gene.len());
    for (gene, gene_records) in by_gene {
        let mut chr_col = Vec::new();
        let mut start_col = Vec::new();
        let mut end_col = Vec::new();
        let mut strand_col = Vec::new();
        let mut per_chr_blocks: BTreeMap<&str, Vec<Interval>> = BTreeMap::new();
        for record in &gene_records {
            for block in &record.blocks {
                if block.start >= block.end {
                    return Err(Error::InvalidCoordinate(format!(
                        "feature `{gene}` has invalid block [{}, {})",
                        block.start, block.end
                    )));
                }
                chr_col.push(record.chr.clone());
                // Back-conversion: 0-based half-open [start, end) becomes
                // the 1-based inclusive exon [start + 1, end].
                start_col.push(block.start + 1);
                end_col.push(block.end);
                strand_col.push(record.strand);
                per_chr_blocks
                    .entry(record.chr.as_str())
                    .or_default()
                    .push(*block);
            }
        }
        if chr_col.is_empty() {
            return Err(Error::InvalidCoordinate(format!(
                "feature `{gene}` has no exon blocks"
            )));
        }
        let mut length = 0u64;
        for blocks in per_chr_blocks.values_mut() {
            merge_segments(blocks);
            length += blocks.iter().map(Interval::len).sum::<u64>();
        }
        rows.push(FeatureCountsRow {
            geneid: gene.to_string(),
            chr: chr_col,
            start: start_col,
            end: end_col,
            strand: strand_col,
            length,
        });
    }
    Ok(rows)
}

/// Writes the featureCounts-style count table: a `# Program:` comment
/// line, the `Geneid Chr Start End Strand Length <samples>` header and one
/// row per gene in [`build_featurecounts_rows`] order. Multi-value columns
/// are joined with `;` and sample columns follow `sample_names` (the input
/// order). Rows and counters are indexed in parallel and must have equal lengths.
pub fn write_featurecounts(
    w: &mut dyn Write,
    rows: &[FeatureCountsRow],
    sample_names: &[String],
    counters: &[&Counter],
    fractional: bool,
    program_line: &str,
) -> Result<()> {
    validate_table_columns(sample_names, counters.len())?;
    validate_table_counters(rows.len(), counters)?;
    for row in rows {
        let n = row.chr.len();
        if n != row.start.len() || n != row.end.len() || n != row.strand.len() {
            return Err(Error::Config(
                "featureCounts row metadata lengths differ".into(),
            ));
        }
    }
    writeln!(w, "# Program:{program_line}")?;
    let mut header: Vec<String> = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
        .into_iter()
        .map(String::from)
        .collect();
    header.extend(sample_names.iter().cloned());
    writeln!(w, "{}", header.join("\t"))?;
    for (index, row) in rows.iter().enumerate() {
        write_featurecounts_fields(w, row)?;
        for counter in counters {
            write!(w, "\t{}", count_cell(counter, index, fractional))?;
        }
        writeln!(w)?;
    }
    Ok(())
}

fn write_featurecounts_fields(w: &mut dyn Write, row: &FeatureCountsRow) -> Result<()> {
    fn write_joined<T: std::fmt::Display>(
        w: &mut dyn Write,
        values: impl IntoIterator<Item = T>,
    ) -> Result<()> {
        let mut first = true;
        for value in values {
            if !first {
                write!(w, ";")?;
            }
            first = false;
            write!(w, "{value}")?;
        }
        Ok(())
    }

    write!(w, "{}\t", row.geneid)?;
    write_joined(w, &row.chr)?;
    write!(w, "\t")?;
    write_joined(w, &row.start)?;
    write!(w, "\t")?;
    write_joined(w, &row.end)?;
    write!(w, "\t")?;
    write_joined(w, row.strand.iter().copied().map(strand_char))?;
    write!(w, "\t{}", row.length)?;
    Ok(())
}

/// Writes the featureCounts-style `.summary` table with MultiQC-friendly
/// labels in the row order of executed featureCounts 2.1.1 (14 rows).
/// Categories our [`Stats`] cannot distinguish — read type, singleton,
/// chimera, overlapping length, fragment-length, duplicate and non-split
/// rejections, which fold into the flag-filter counters — are written as 0
/// rather than invented.
pub fn write_featurecounts_summary(
    w: &mut dyn Write,
    sample_names: &[String],
    stats: &[&Stats],
) -> Result<()> {
    validate_table_columns(sample_names, stats.len())?;
    let mut header = vec!["Status".to_string()];
    header.extend(sample_names.iter().cloned());
    writeln!(w, "{}", header.join("\t"))?;
    type Category = (&'static str, fn(&Stats) -> u64);
    let categories: [Category; 14] = [
        ("Assigned", |s| s.assigned),
        ("Unassigned_Unmapped", |s| s.not_aligned),
        ("Unassigned_Read_Type", |s| s.read_type),
        ("Unassigned_Singleton", |s| s.singleton),
        ("Unassigned_MappingQuality", |s| s.too_low_qual),
        ("Unassigned_Chimera", |s| s.chimera),
        ("Unassigned_FragmentLength", |s| s.fragment_length),
        ("Unassigned_Duplicate", |s| s.duplicate),
        ("Unassigned_MultiMapping", |s| s.alignment_not_unique),
        ("Unassigned_Secondary", |s| s.secondary),
        ("Unassigned_NonSplit", |_| 0),
        ("Unassigned_NoFeatures", |s| s.no_feature),
        ("Unassigned_Overlapping_Length", |s| s.overlap_length),
        ("Unassigned_Ambiguity", |s| s.ambiguous),
    ];
    for (label, value) in categories {
        let mut cells = vec![label.to_string()];
        for stats in stats {
            cells.push(value(stats).to_string());
        }
        writeln!(w, "{}", cells.join("\t"))?;
    }
    Ok(())
}

/// Metadata for the run-summary JSON.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SummaryMeta {
    /// `kira-count` version.
    pub tool_version: String,
    /// Input paths in CLI order.
    pub inputs: Vec<String>,
    /// Annotation content fingerprint.
    pub annotation_fingerprint: String,
    /// Profile name used for counting.
    pub profile: String,
    /// Counting unit name.
    pub counting_unit: String,
    /// Raw alignment records observed.
    pub total_records: u64,
    /// Counting units processed.
    pub total_units: u64,
    /// Units assigned to at least one feature.
    pub assigned: u64,
    /// Units not assigned (everything except `Assigned`).
    pub unassigned: u64,
    /// Units ambiguous between distinct features.
    pub ambiguous: u64,
    /// Units with NH > 1.
    pub multimapping: u64,
    /// Units removed by flag or pairing filters.
    pub filtered: u64,
    /// Units with unavailable NH.
    pub missing_nh: u64,
    /// Total assigned counts in exact fixed-point units.
    pub assigned_weight: i128,
    /// Upper bound on the amount lost through fractional weight truncation.
    pub rounding_loss_upper_bound: u64,
    /// Output paths written by this run.
    pub output_paths: Vec<String>,
    /// Wall-clock runtime in milliseconds.
    pub runtime_ms: u64,
    /// Peak memory in bytes; `None` when unknown (serialized as `null`,
    /// never invented).
    pub peak_memory_bytes: Option<u64>,
    /// Non-fatal diagnostics.
    pub warnings: Vec<String>,
}

/// Writes the run-summary JSON with a FIXED key order (the authored order
/// below; `serde_json::json!` alone would sort keys alphabetically without
/// the `preserve_order` feature). `peak_memory_bytes` is `null` when
/// unknown.
pub fn write_summary_json(w: &mut dyn Write, meta: &SummaryMeta) -> Result<()> {
    write_summary_with_provenance(w, meta, None, None, None)
}

fn write_summary_with_provenance(
    w: &mut dyn Write,
    meta: &SummaryMeta,
    provenance: Option<&crate::kci::BuildProvenance>,
    reference_report: Option<&CountRun>,
    details: Option<(&serde_json::Value, &[serde_json::Value])>,
) -> Result<()> {
    let string = |text: &str| serde_json::to_string(text).expect("string escaping cannot fail");
    let array = |values: &[String]| serde_json::json!(values).to_string();
    let mut fields: Vec<String> = Vec::new();
    let mut push = |key: &str, value: String| fields.push(format!("\"{key}\":{value}"));
    push("tool_version", string(&meta.tool_version));
    push("inputs", array(&meta.inputs));
    push(
        "annotation_fingerprint",
        string(&meta.annotation_fingerprint),
    );
    push("profile", string(&meta.profile));
    push("counting_unit", string(&meta.counting_unit));
    push("total_records", meta.total_records.to_string());
    push("total_units", meta.total_units.to_string());
    push("assigned", meta.assigned.to_string());
    push("unassigned", meta.unassigned.to_string());
    push("ambiguous", meta.ambiguous.to_string());
    push("multimapping", meta.multimapping.to_string());
    push("filtered", meta.filtered.to_string());
    push("missing_nh", meta.missing_nh.to_string());
    push("assigned_weight", fmt_fixed(meta.assigned_weight));
    push(
        "rounding_loss_upper_bound",
        fmt_fixed(i128::from(meta.rounding_loss_upper_bound)),
    );
    push("output_paths", array(&meta.output_paths));
    push("runtime_ms", meta.runtime_ms.to_string());
    push(
        "peak_memory_bytes",
        meta.peak_memory_bytes
            .map_or_else(|| "null".to_string(), |v| v.to_string()),
    );
    push("warnings", array(&meta.warnings));
    if let Some(provenance) = provenance {
        push("annotation_provenance", provenance.json().to_string());
    }
    if let Some((settings, samples)) = details {
        push("config", settings.to_string());
        push(
            "samples",
            serde_json::Value::Array(samples.to_vec()).to_string(),
        );
    }
    write!(w, "{{{}", fields.join(","))?;
    if let Some(report) = reference_report {
        write!(w, ",\"reference_verification\":")?;
        report.write_reference_report(w)?;
    }
    writeln!(w, "}}")?;
    Ok(())
}

/// Writes a pipeline-step descriptor using the current provisional schema.
pub fn write_pipeline_step_json(
    w: &mut dyn Write,
    step: &str,
    version: &str,
    status: &str,
    outputs: &[String],
) -> Result<()> {
    let string = |text: &str| serde_json::to_string(text).expect("string escaping cannot fail");
    writeln!(
        w,
        "{{\"step\":{},\"version\":{},\"status\":{},\"outputs\":{}}}",
        string(step),
        string(version),
        string(status),
        serde_json::json!(outputs)
    )?;
    Ok(())
}

/// Writes a MatrixMarket coordinate file for a single column.
pub fn write_mtx(
    w: &mut dyn Write,
    feature_ids: &[String],
    columns: &[String],
    counter: &Counter,
    fractional: bool,
) -> Result<()> {
    write_mtx_multi(w, feature_ids, columns, &[counter], fractional)
}

/// Writes a feature-by-column sparse coordinate matrix. Caller supplies
/// exactly one counter per column in label order. Integer output must not
/// discard any fractional contributions.
pub fn write_mtx_multi(
    w: &mut dyn Write,
    feature_ids: &[String],
    columns: &[String],
    counters: &[&Counter],
    fractional: bool,
) -> Result<()> {
    validate_matrix_axes(feature_ids, columns, counters, fractional)?;
    let nonzero = |counter: &Counter, row: usize| {
        counter.integer[row] != 0 || counter.fractional.get(row).copied().unwrap_or(0) != 0
    };
    let nnz: usize = counters
        .iter()
        .map(|counter| {
            (0..feature_ids.len())
                .filter(|&row| nonzero(counter, row))
                .count()
        })
        .sum();
    let field = if fractional { "real" } else { "integer" };
    writeln!(w, "%%MatrixMarket matrix coordinate {field} general")?;
    writeln!(w, "{} {} {nnz}", feature_ids.len(), columns.len())?;
    for row in 0..feature_ids.len() {
        for (column, counter) in counters.iter().enumerate() {
            if nonzero(counter, row) {
                writeln!(
                    w,
                    "{} {} {}",
                    row + 1,
                    column + 1,
                    count_cell(counter, row, fractional)
                )?;
            }
        }
    }
    Ok(())
}

fn validate_labels(feature_ids: &[String], columns: &[String]) -> Result<()> {
    for (axis, labels) in [("feature", feature_ids), ("column", columns)] {
        let mut seen = BTreeSet::new();
        if labels.iter().any(|label| {
            label.trim().is_empty() || label.contains(['\t', '\n', '\r']) || !seen.insert(label)
        }) {
            return Err(Error::Config(format!(
                "invalid or duplicate matrix {axis} label"
            )));
        }
    }
    Ok(())
}

fn validate_matrix_axes(
    feature_ids: &[String],
    columns: &[String],
    counters: &[&Counter],
    fractional: bool,
) -> Result<()> {
    validate_labels(feature_ids, columns)?;
    if counters.is_empty() || counters.len() != columns.len() {
        return Err(Error::Config(
            "matrix requires one counter per column".into(),
        ));
    }
    let rows = feature_ids.len();
    for counter in counters {
        if counter.n_features != rows
            || counter.integer.len() != rows
            || (!counter.fractional.is_empty() && counter.fractional.len() != rows)
        {
            return Err(Error::Config(
                "matrix counter length differs from feature axis".into(),
            ));
        }
        if counter
            .fractional
            .iter()
            .any(|&x| x < 0 || (!fractional && x != 0))
        {
            return Err(Error::Config(
                "matrix values are incompatible with the requested field type".into(),
            ));
        }
    }
    Ok(())
}

/// Column label used by the single-counter convenience writer.
const SAMPLE_COLUMN: &str = "count";

/// Output ordering required by the native and compatibility profiles.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum CohortOrder {
    /// Feature IDs are sorted lexicographically for native and HTSeq tables.
    Label,
    /// featureCounts rows follow the feature IDs in the index.
    Feature,
    /// Matrix Market coordinates need no particular order.
    Matrix,
}

enum CohortValues {
    Single(Box<Counter>),
    /// One binary file containing consecutive row slabs.
    Table {
        stage: RunStage,
        slab_rows: usize,
    },
    /// Sparse coordinates avoid a dense spool for Matrix Market export.
    Coordinates {
        stage: RunStage,
        nonzero: u64,
    },
}

fn output_spool_size(bytes: u64, limit: Option<u64>) -> io::Result<()> {
    if let Some(limit) = limit
        && bytes > limit
    {
        return Err(io::Error::other(format!(
            "output spool requires {bytes} bytes, exceeding --max-output-temporary-bytes {limit}"
        )));
    }
    Ok(())
}

fn dense_spool_bytes(rows: usize, samples: usize, cell: usize) -> Result<usize> {
    samples
        .checked_mul(cell)
        .and_then(|row_bytes| row_bytes.checked_mul(rows))
        .ok_or_else(|| Error::Config("table spool size overflow".into()))
}

struct CoordinateSpool {
    writer: BufWriter<fs::File>,
    limit: Option<u64>,
    bytes: u64,
}

impl CoordinateSpool {
    fn create(path: &Path, limit: Option<u64>) -> Result<Self> {
        Ok(Self {
            writer: BufWriter::new(fs::File::create_new(path)?),
            limit,
            bytes: 0,
        })
    }
}

impl Write for CoordinateSpool {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let end = self
            .bytes
            .checked_add(buf.len() as u64)
            .ok_or_else(|| io::Error::other("output spool size overflow"))?;
        output_spool_size(end, self.limit)?;
        let written = self.writer.write(buf)?;
        self.bytes += written as u64;
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}

/// Stores column tiles in row-slab order. Each slab keeps adjacent runs of
/// values from the same sample. Writing several columns at once amortizes
/// seeks, and the final renderer reads each slab with a sequential read.
struct TableSpool {
    writer: BufWriter<fs::File>,
    slab_rows: usize,
    tile_columns: usize,
    column_bytes: usize,
    samples: usize,
    next_column: usize,
    tile: Vec<u8>,
}

impl TableSpool {
    fn create(
        path: &Path,
        rows: usize,
        samples: usize,
        fractional: bool,
        block_bytes: usize,
        limit: Option<u64>,
    ) -> Result<Self> {
        let cell = if fractional { 16 } else { 8 };
        let bytes = dense_spool_bytes(rows, samples, cell)?;
        output_spool_size(bytes as u64, limit)?;
        let row_bytes = samples * cell;
        let column_bytes = rows * cell;
        let slab_rows = (block_bytes / row_bytes).max(1).min(rows.max(1));
        let tile_columns = (block_bytes / column_bytes.max(1)).max(1).min(samples);
        Ok(Self {
            writer: BufWriter::new(fs::File::create_new(path)?),
            slab_rows,
            tile_columns,
            column_bytes,
            samples,
            next_column: 0,
            tile: if tile_columns > 1 {
                Vec::with_capacity(column_bytes * tile_columns)
            } else {
                Vec::new()
            },
        })
    }

    fn append(&mut self, counter: &Counter, order: &[usize], fractional: bool) -> Result<()> {
        let cell = if fractional { 16 } else { 8 };
        if self.tile_columns == 1 {
            // A complete column need not fit the tile memory budget.
            for (chunk, rows) in order.chunks(self.slab_rows).enumerate() {
                let start = chunk * self.slab_rows * self.samples;
                let offset = (start + self.next_column * rows.len()) * cell;
                self.writer.seek(SeekFrom::Start(offset as u64))?;
                write_binary_column(&mut self.writer, counter, rows, fractional)?;
            }
            self.next_column += 1;
            return Ok(());
        }

        write_binary_column(&mut self.tile, counter, order, fractional)?;
        self.next_column += 1;
        let full = self.next_column.is_multiple_of(self.tile_columns);
        if full || self.next_column == self.samples {
            let columns = if full {
                self.tile_columns
            } else {
                self.next_column % self.tile_columns
            };
            let first = self.next_column - columns;
            for (chunk, rows) in order.chunks(self.slab_rows).enumerate() {
                let slab_start = chunk * self.slab_rows * cell;
                let slab_bytes = rows.len() * cell;
                let offset = slab_start * self.samples + first * slab_bytes;
                self.writer.seek(SeekFrom::Start(offset as u64))?;
                for column in self.tile.chunks_exact(self.column_bytes) {
                    self.writer
                        .write_all(&column[slab_start..slab_start + slab_bytes])?;
                }
            }
            self.tile.clear();
        }
        Ok(())
    }
}

fn write_binary_column(
    file: &mut dyn Write,
    counter: &Counter,
    rows: &[usize],
    fractional: bool,
) -> Result<()> {
    for &row in rows {
        let integer = counter.integer[row];
        if fractional {
            let part = counter.fractional.get(row).copied().unwrap_or(0);
            file.write_all(&(i128::from(integer) * SCALE + part).to_le_bytes())?;
        } else {
            file.write_all(&integer.to_le_bytes())?;
        }
    }
    Ok(())
}

fn output_scratch(directory: Option<&Path>) -> Result<RunStage> {
    let dir = directory.map_or_else(std::env::temp_dir, Path::to_owned);
    fs::create_dir_all(&dir)?;
    RunStage::create(&dir)
}

/// A counted cohort with at most one retained per-feature counter.
pub(crate) struct CountColumns {
    values: CohortValues,
    order: Vec<usize>,
    pub(crate) names: Vec<String>,
    fractional: bool,
    pub(crate) stats: Vec<Stats>,
    pub(crate) qc: Vec<serde_json::Value>,
    pub(crate) assigned_weight: i128,
    special: Vec<[u64; HTSEQ_SPECIAL.len()]>,
}

pub(crate) fn collect_count_columns(
    params: &CountParams,
    options: &ExecutionOptions,
    group: GroupValueRequirement,
    fractional: bool,
    order: CohortOrder,
    with_qc: bool,
    spool_limit: Option<u64>,
) -> Result<(CountRun, CountColumns)> {
    let names: Vec<_> = params.inputs.iter().map(|i| i.name.clone()).collect();
    let mut stats = Vec::with_capacity(names.len());
    let mut qc = Vec::new();
    let mut assigned_weight = 0;
    let mut special = Vec::with_capacity(names.len());
    let mut row_order = Vec::new();
    let mut nonzero = 0;
    let mut single = None;
    let scratch = (names.len() > 1)
        .then(|| output_scratch(params.tmp_dir.as_deref()))
        .transpose()?;
    let mut coords = scratch
        .as_ref()
        .filter(|_| order == CohortOrder::Matrix)
        .map(|stage| CoordinateSpool::create(&stage.path.join("columns"), spool_limit))
        .transpose()?;
    let mut table = None;
    let preflight = |index: &FeatureIndex| {
        if scratch.is_some() && order != CohortOrder::Matrix {
            let cell = if fractional { 16 } else { 8 };
            let bytes = dense_spool_bytes(index.n_features(), names.len(), cell)?;
            output_spool_size(bytes as u64, spool_limit)?;
        }
        Ok(())
    };
    let run = for_each_count_column_ready(
        params,
        options,
        group,
        false, // Table and bundle writers need GTF coordinates and IDs only.
        preflight,
        |input, index, counter| {
            if stats.is_empty() {
                if order == CohortOrder::Matrix {
                    validate_labels(&index.feature_ids, &names)?;
                }
                row_order.extend(0..index.n_features());
                if order == CohortOrder::Label {
                    row_order.sort_unstable_by_key(|&i| &index.feature_ids[i]);
                }
                if let Some(stage) = &scratch
                    && order != CohortOrder::Matrix
                {
                    table = Some(TableSpool::create(
                        &stage.path.join("columns"),
                        row_order.len(),
                        names.len(),
                        fractional,
                        params.memory_limit.min(8 << 20) as usize,
                        spool_limit,
                    )?);
                }
            }
            validate_table_counters(row_order.len(), &[&counter])?;
            if with_qc {
                qc.push(sample_qc(&input.name, &counter));
                assigned_weight += counter.total_assigned();
            }
            special.push(HTSEQ_SPECIAL.map(|name| counter.special.get(name).copied().unwrap_or(0)));
            if let Some(spool) = &mut coords {
                nonzero += write_coordinates(spool, &counter, stats.len() + 1, fractional)?;
                stats.push(counter.stats);
            } else if let Some(spool) = &mut table {
                spool.append(&counter, &row_order, fractional)?;
                stats.push(counter.stats);
            } else {
                stats.push(counter.stats.clone());
                single = Some(counter);
            }
            Ok(())
        },
    )?;
    if let Some(mut spool) = coords {
        spool.flush()?;
    }
    let slab_rows = match table {
        Some(mut spool) => {
            spool.writer.flush()?;
            spool.slab_rows
        }
        None => 0,
    };
    let values = match (single, scratch) {
        (Some(counter), None) => CohortValues::Single(Box::new(counter)),
        (None, Some(stage)) if order == CohortOrder::Matrix => {
            CohortValues::Coordinates { stage, nonzero }
        }
        (None, Some(stage)) => CohortValues::Table { stage, slab_rows },
        _ => {
            return Err(Error::Config(
                "count run did not produce the expected columns".into(),
            ));
        }
    };
    Ok((
        run,
        CountColumns {
            values,
            order: row_order,
            names,
            fractional,
            stats,
            qc,
            assigned_weight,
            special,
        },
    ))
}

fn write_coordinates(
    out: &mut dyn Write,
    counter: &Counter,
    column: usize,
    fractional: bool,
) -> Result<u64> {
    let mut nonzero = 0;
    for (row, &integer) in counter.integer.iter().enumerate() {
        let part = counter.fractional.get(row).copied().unwrap_or(0);
        if part < 0 || (!fractional && part != 0) {
            return Err(Error::Config(
                "matrix values are incompatible with the requested field type".into(),
            ));
        }
        if integer != 0 || part != 0 {
            writeln!(
                out,
                "{} {} {}",
                row + 1,
                column,
                count_cell(counter, row, fractional)
            )?;
            nonzero += 1;
        }
    }
    Ok(nonzero)
}

fn write_matrix_header(
    w: &mut dyn Write,
    features: usize,
    samples: usize,
    nonzero: u64,
    fractional: bool,
) -> Result<()> {
    let field = if fractional { "real" } else { "integer" };
    writeln!(w, "%%MatrixMarket matrix coordinate {field} general")?;
    writeln!(w, "{features} {samples} {nonzero}")?;
    Ok(())
}

impl CountColumns {
    pub(crate) fn write_matrix(&self, w: &mut dyn Write, features: &[String]) -> Result<()> {
        match &self.values {
            CohortValues::Single(counter) => {
                write_mtx(w, features, &self.names, counter, self.fractional)
            }
            CohortValues::Coordinates { stage, nonzero } => {
                write_matrix_header(
                    w,
                    features.len(),
                    self.names.len(),
                    *nonzero,
                    self.fractional,
                )?;
                io::copy(&mut fs::File::open(stage.path.join("columns"))?, w)?;
                Ok(())
            }
            CohortValues::Table { .. } => Err(Error::Config(
                "matrix columns were spooled as a table".into(),
            )),
        }
    }

    pub(crate) fn write_native(
        &self,
        w: &mut dyn Write,
        features: &[String],
        format: TableFormat,
    ) -> Result<()> {
        if let CohortValues::Single(counter) = &self.values {
            return write_native(w, features, counter, format, self.fractional);
        }
        let (separator, label): (char, fn(&str) -> String) = match format {
            TableFormat::Tsv => ('\t', str::to_owned),
            TableFormat::Csv => (',', csv_field),
        };
        write!(w, "feature")?;
        for name in &self.names {
            write!(w, "{separator}{}", label(name))?;
        }
        writeln!(w)?;
        self.write_table_rows(w, separator, |w, row| {
            write!(w, "{}", label(&features[row]))?;
            Ok(())
        })
    }

    pub(crate) fn write_htseq(&self, w: &mut dyn Write, features: &[String]) -> Result<()> {
        if let CohortValues::Single(counter) = &self.values {
            return write_htseq(w, features, counter, self.fractional);
        }
        self.write_table_rows(w, '\t', |w, row| {
            write!(w, "{}", features[row])?;
            Ok(())
        })?;
        for (i, name) in HTSEQ_SPECIAL.into_iter().enumerate() {
            write!(w, "{name}")?;
            for column in &self.special {
                write!(w, "\t{}", column[i])?;
            }
            writeln!(w)?;
        }
        Ok(())
    }

    pub(crate) fn write_featurecounts(
        &self,
        w: &mut dyn Write,
        rows: &[FeatureCountsRow],
        program: &str,
    ) -> Result<()> {
        if let CohortValues::Single(counter) = &self.values {
            return write_featurecounts(w, rows, &self.names, &[counter], self.fractional, program);
        }
        writeln!(w, "# Program:{program}")?;
        write!(w, "Geneid\tChr\tStart\tEnd\tStrand\tLength")?;
        for name in &self.names {
            write!(w, "\t{name}")?;
        }
        writeln!(w)?;
        self.write_table_rows(w, '\t', |w, row| write_featurecounts_fields(w, &rows[row]))
    }

    fn write_table_rows(
        &self,
        w: &mut dyn Write,
        separator: char,
        mut prefix: impl FnMut(&mut dyn Write, usize) -> Result<()>,
    ) -> Result<()> {
        let CohortValues::Table { stage, slab_rows } = &self.values else {
            return Err(Error::Config("table columns were not spooled".into()));
        };
        let cell_bytes = if self.fractional { 16 } else { 8 };
        let row_bytes = cell_bytes * self.names.len();
        if self.order.is_empty() {
            return Ok(());
        }
        let mut file = fs::File::open(stage.path.join("columns"))?;
        let mut block = vec![0; row_bytes * slab_rows];
        for order in self.order.chunks(*slab_rows) {
            let data = &mut block[..row_bytes * order.len()];
            file.read_exact(data)?;
            for (index, &row) in order.iter().enumerate() {
                prefix(w, row)?;
                for column in data.chunks_exact(order.len() * cell_bytes) {
                    let start = index * cell_bytes;
                    let value = &column[start..start + cell_bytes];
                    if self.fractional {
                        let value = i128::from_le_bytes(value.try_into().expect("16-byte count"));
                        write!(w, "{separator}{}", fmt_fixed(value))?;
                    } else {
                        let value = u64::from_le_bytes(value.try_into().expect("8-byte count"));
                        write!(w, "{separator}{value}")?;
                    }
                }
                writeln!(w)?;
            }
        }
        Ok(())
    }
}

/// Writes a feature-by-sample bundle with the exact matrix axes and value
/// units. Coverage is marked unknown because raw counters carry no evidence
/// of how much of the feature space was measured. Use [`write_count_run_bundle`]
/// to publish a verified whole-assay count.
pub fn write_bulk_bundle(
    dir: &Path,
    feature_ids: &[String],
    samples: &[String],
    counters: &[&Counter],
    fractional: bool,
) -> Result<()> {
    validate_matrix_axes(feature_ids, samples, counters, fractional)?;
    publish_matrix_bundle(dir, |stage| {
        write_compressed(&stage.join("matrix.mtx.gz"), true, |w| {
            write_mtx_multi(w, feature_ids, samples, counters, fractional)
        })?;
        write_bulk_axes(stage, feature_ids, samples, fractional, None)
    })
}

/// Writes a counted cohort only when the run establishes complete coverage.
pub fn write_count_run_bundle(
    dir: &Path,
    run: &crate::pipeline::CountRun,
    fractional: bool,
) -> Result<()> {
    run.require_complete_coverage()?;
    let counters: Vec<_> = run.counters.iter().collect();
    validate_matrix_axes(&run.feature_ids, &run.samples, &counters, fractional)?;
    let mut metadata = run.feature_metadata();
    let (counting_unit, source_unit) = run.count_units(fractional);
    metadata["counting_unit"] = counting_unit.into();
    metadata["source_unit"] = source_unit.into();
    metadata["coverage"] = run.coverage().name().into();
    publish_matrix_bundle(dir, |stage| {
        write_compressed(&stage.join("matrix.mtx.gz"), true, |w| {
            write_mtx_multi(w, &run.feature_ids, &run.samples, &counters, fractional)
        })?;
        write_bulk_axes(
            stage,
            &run.feature_ids,
            &run.samples,
            fractional,
            Some(metadata),
        )
    })
}

/// Spool only nonzero coordinates. Matrix Market requires nnz before data.
pub(crate) fn stream_bulk_bundle(
    dir: &Path,
    params: &crate::pipeline::CountParams,
    options: &ExecutionOptions,
    group: crate::pipeline::GroupValueRequirement,
    fractional: bool,
    spool_limit: Option<u64>,
) -> Result<()> {
    publish_matrix_bundle(dir, |stage| {
        let mut qc = BufWriter::new(fs::File::create_new(stage.join("sample_qc.jsonl"))?);
        let scratch = output_scratch(params.tmp_dir.as_deref())?;
        let coords = scratch.path.join("coordinates");
        let mut out = CoordinateSpool::create(&coords, spool_limit)?;
        let mut samples = Vec::with_capacity(params.inputs.len());
        let mut nnz = 0u64;
        let run = for_each_count_column_ready(
            params,
            options,
            group,
            options.count.retain_annotation_records,
            |_| Ok(()),
            |input, index, counter| {
                if samples.is_empty() {
                    validate_labels(
                        &index.feature_ids,
                        &params
                            .inputs
                            .iter()
                            .map(|i| i.name.clone())
                            .collect::<Vec<_>>(),
                    )?;
                }
                samples.push(input.name.clone());
                writeln!(qc, "{}", sample_qc(&input.name, &counter))?;
                nnz += write_coordinates(&mut out, &counter, samples.len(), fractional)?;
                Ok(())
            },
        )?;
        run.require_complete_coverage()?;
        out.flush()?;
        drop(out);
        write_compressed(&stage.join("matrix.mtx.gz"), true, |w| {
            write_matrix_header(w, run.feature_ids.len(), samples.len(), nnz, fractional)?;
            io::copy(&mut fs::File::open(&coords)?, w)?;
            Ok(())
        })?;
        drop(scratch);
        qc.flush()?;
        let mut settings = run.settings(params, options)?;
        settings["source_unit"] = run.count_units(fractional).1.into();
        settings["sample_qc"] = "sample_qc.jsonl".into();
        write_bulk_axes(
            stage,
            &run.feature_ids,
            &samples,
            fractional,
            Some(settings),
        )
    })
}

pub(crate) fn sample_qc(name: &str, counter: &Counter) -> serde_json::Value {
    let s = &counter.stats;
    serde_json::json!({
        "templates":s.templates, "read_ends":s.read_ends,
        "eligible_units":s.eligible_units, "feature_assignments":s.feature_assignments,
        "sample": name, "total_records": s.total_records, "total_units": s.total_units,
        "assigned": s.assigned, "assigned_weight": fmt_fixed(counter.total_assigned()),
        "unassigned": s.total_units.saturating_sub(s.assigned), "ambiguous": s.ambiguous,
        "no_feature": s.no_feature, "not_aligned": s.not_aligned, "too_low_qual": s.too_low_qual,
        "filtered": s.filtered, "alignment_not_unique": s.alignment_not_unique,
        "missing_nh": s.missing_nh, "multimapping": s.multimapping, "secondary": s.secondary,
        "observed_multimapping": s.observed_multimapping, "unknown_chromosome": s.unknown_chromosome,
        "rounding_loss_upper_bound": fmt_fixed(i128::from(s.rounding_loss_upper_bound)),
        "warnings": s.warnings, "warnings_omitted": s.warnings_omitted
    })
}

fn write_bulk_axes(
    stage: &Path,
    feature_ids: &[String],
    samples: &[String],
    fractional: bool,
    settings: Option<serde_json::Value>,
) -> Result<()> {
    write_compressed(&stage.join("features.tsv.gz"), true, |w| {
        for id in feature_ids {
            writeln!(w, "{id}")?;
        }
        Ok(())
    })?;
    write_compressed(&stage.join("samples.tsv.gz"), true, |w| {
        for sample in samples {
            writeln!(w, "{sample}")?;
        }
        Ok(())
    })?;
    let mut metadata = serde_json::json!({
        "schema_version": 1,
        "tool_version": crate::VERSION,
        "rows": "features",
        "columns": "samples",
        "shape": [feature_ids.len(), samples.len()],
        "coverage": "unknown",
        "matrix_field": if fractional { "real" } else { "integer" },
        "value_units": if fractional { "weighted_assignments" } else { "integer_assignments" }
    });
    if let Some(serde_json::Value::Object(fields)) = settings {
        metadata
            .as_object_mut()
            .expect("bundle metadata object")
            .extend(fields);
    }
    fs::write(
        stage.join("metadata.json"),
        serde_json::to_vec_pretty(&metadata).map_err(|error| Error::Format(error.to_string()))?,
    )?;
    Ok(())
}

/// Writes a 10x-style integer MEX dataset for one column.
pub fn write_mex_dir(
    dir: &Path,
    feature_ids: &[String],
    barcodes: &[String],
    counter: &Counter,
    compress: bool,
) -> Result<()> {
    write_mex_dir_multi(dir, feature_ids, barcodes, &[counter], compress)
}

/// Writes a 10x-style MEX layout from already computed per-barcode integer
/// counters. This export does not perform barcode correction or UMI counting.
pub fn write_mex_dir_multi(
    dir: &Path,
    feature_ids: &[String],
    barcodes: &[String],
    counters: &[&Counter],
    compress: bool,
) -> Result<()> {
    write_mex_rows(dir, feature_ids, barcodes, counters, compress, |w, row| {
        let id = &feature_ids[row];
        writeln!(w, "{id}\t{id}\tGene Expression")?;
        Ok(())
    })
}

/// Metadata for one row of a 10x feature-barcode matrix.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MexFeature {
    pub id: String,
    pub name: String,
    pub feature_type: String,
}

/// Preserve the names, types and original order of all feature modalities.
/// The counters must contain integer counts in the same row order.
pub fn write_mex_features(
    dir: &Path,
    features: &[MexFeature],
    barcodes: &[String],
    counters: &[&Counter],
    compress: bool,
) -> Result<()> {
    for feature in features {
        if feature.name.trim().is_empty()
            || feature.name.chars().any(char::is_control)
            || !matches!(
                feature.feature_type.as_str(),
                "Gene Expression"
                    | "Antibody Capture"
                    | "CRISPR Guide Capture"
                    | "Multiplexing Capture"
                    | "CUSTOM"
            )
        {
            return Err(Error::Config(format!(
                "invalid MEX metadata for feature {:?}",
                feature.id
            )));
        }
    }
    let ids: Vec<_> = features.iter().map(|feature| feature.id.clone()).collect();
    write_mex_rows(dir, &ids, barcodes, counters, compress, |w, row| {
        let f = &features[row];
        writeln!(w, "{}\t{}\t{}", f.id, f.name, f.feature_type)?;
        Ok(())
    })
}

fn write_mex_rows(
    dir: &Path,
    feature_ids: &[String],
    barcodes: &[String],
    counters: &[&Counter],
    compress: bool,
    emit: impl Fn(&mut dyn Write, usize) -> Result<()>,
) -> Result<()> {
    validate_matrix_axes(feature_ids, barcodes, counters, false)?;
    let suffix = if compress { ".gz" } else { "" };
    publish_matrix_bundle(dir, |stage| {
        write_compressed(&stage.join(format!("matrix.mtx{suffix}")), compress, |w| {
            write_mtx_multi(w, feature_ids, barcodes, counters, false)
        })?;
        write_compressed(
            &stage.join(format!("features.tsv{suffix}")),
            compress,
            |w| {
                for row in 0..feature_ids.len() {
                    emit(w, row)?;
                }
                Ok(())
            },
        )?;
        write_compressed(
            &stage.join(format!("barcodes.tsv{suffix}")),
            compress,
            |w| {
                for barcode in barcodes {
                    writeln!(w, "{barcode}")?;
                }
                Ok(())
            },
        )
    })
}

fn write_compressed(
    path: &Path,
    compress: bool,
    write: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    let mut file = BufWriter::new(fs::File::create(path)?);
    if compress {
        let mut encoder = GzEncoder::new(&mut file, Compression::default());
        write(&mut encoder)?;
        encoder.finish()?;
    } else {
        write(&mut file)?;
    }
    file.flush()?;
    Ok(())
}

fn publish_matrix_bundle(dir: &Path, produce: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    if dir.exists() {
        return Err(Error::Config(format!(
            "matrix bundle destination `{}` already exists",
            dir.display()
        )));
    }
    let parent = dir
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(parent)?;
    let stage = loop {
        let id = NEXT_RUN_STAGE.fetch_add(1, Ordering::Relaxed);
        let stage = parent.join(format!(".kira-matrix-{}-{id}", std::process::id()));
        match fs::create_dir(&stage) {
            Ok(()) => break stage,
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error.into()),
        }
    };
    let result = produce(&stage).and_then(|()| {
        if dir.exists() {
            return Err(Error::Config(format!(
                "matrix bundle destination `{}` already exists",
                dir.display()
            )));
        }
        fs::rename(&stage, dir)?;
        Ok(())
    });
    if result.is_err() {
        let _ = fs::remove_dir_all(&stage);
    }
    result
}

/// Local dispatch target for [`write_by_path`].
enum Kind {
    Table(TableFormat),
    Mtx,
}

/// Dispatches on the lower-cased file-name extension: `.tsv`/`.tsv.gz`
/// native TSV, `.csv` native CSV, `.mtx`/`.mtx.gz` MatrixMarket; anything
/// else is [`Error::Unsupported`]. Output goes through [`atomic_write`].
/// Matrix Market files get one data column. For multiple columns, use [`write_mtx_multi`].
pub fn write_by_path(
    path: &Path,
    feature_ids: &[String],
    counter: &Counter,
    fractional: bool,
) -> Result<()> {
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(|| {
            Error::Unsupported(format!("path `{}` has no usable file name", path.display()))
        })?
        .to_ascii_lowercase();
    let compress = name.ends_with(".gz");
    let stem = name.strip_suffix(".gz").unwrap_or(&name);
    let kind = if stem.ends_with(".mtx") {
        Kind::Mtx
    } else if stem.ends_with(".tsv") {
        Kind::Table(TableFormat::Tsv)
    } else if stem.ends_with(".csv") {
        Kind::Table(TableFormat::Csv)
    } else {
        return Err(Error::Unsupported(format!(
            "unknown output extension for `{}`: expected .tsv, .csv or .mtx (optionally .gz)",
            path.display()
        )));
    };
    atomic_write(path, |buffer| {
        if compress {
            let mut encoder = GzEncoder::new(buffer, Compression::default());
            emit(&mut encoder, kind, feature_ids, counter, fractional)?;
            encoder.finish()?;
        } else {
            emit(buffer, kind, feature_ids, counter, fractional)?;
        }
        Ok(())
    })
}

/// Emits one output body into `w` for the dispatched kind.
fn emit(
    w: &mut dyn Write,
    kind: Kind,
    feature_ids: &[String],
    counter: &Counter,
    fractional: bool,
) -> Result<()> {
    match kind {
        Kind::Table(fmt) => write_native(w, feature_ids, counter, fmt, fractional),
        Kind::Mtx => write_mtx(
            w,
            feature_ids,
            &[SAMPLE_COLUMN.to_string()],
            counter,
            fractional,
        ),
    }
}

/// Writes through a hidden temp file in the same directory and then
/// renames onto `path`, so a failed run leaves no complete-looking output.
pub fn atomic_write<F>(path: &Path, produce: F) -> Result<()>
where
    F: FnOnce(&mut dyn Write) -> Result<()>,
{
    atomic_write_file(path, |file| produce(file))
}

pub(crate) fn atomic_write_file(
    path: &Path,
    produce: impl FnOnce(&mut BufWriter<fs::File>) -> Result<()>,
) -> Result<()> {
    let file_name = path.file_name().and_then(|n| n.to_str()).ok_or_else(|| {
        Error::Unsupported(format!("path `{}` has no usable file name", path.display()))
    })?;
    let temp = path.with_file_name(format!(".{file_name}.tmp{}", std::process::id()));
    let result = (|| -> Result<()> {
        let mut file = BufWriter::new(fs::File::create(&temp)?);
        produce(&mut file)?;
        file.flush()?;
        Ok(())
    })();
    if let Err(error) = result {
        let _ = fs::remove_file(&temp);
        return Err(error);
    }
    if let Err(error) = fs::rename(&temp, path) {
        let _ = fs::remove_file(&temp);
        return Err(error.into());
    }
    Ok(())
}

pub(crate) const RUN_OUTPUTS: [&str; 3] = ["counts.tsv", "summary.json", "pipeline_step.json"];
static NEXT_RUN_STAGE: AtomicU64 = AtomicU64::new(0);

/// Prepares one run's outputs before invalidating the previous completion marker.
pub(crate) fn publish_run(
    out_dir: &Path,
    meta: &SummaryMeta,
    provenance: Option<&crate::kci::BuildProvenance>,
    run: &CountRun,
    settings: &serde_json::Value,
    samples: &[serde_json::Value],
    counts: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    // Keep the lock file in place so concurrent publishers all lock the same file.
    let lock = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(out_dir.join(".kira-count.lock"))?;
    lock.lock()?;

    let mut stage = RunStage::create(out_dir)?;
    stage.render(RUN_OUTPUTS[0], counts)?;
    stage.render(RUN_OUTPUTS[1], |w| {
        write_summary_with_provenance(w, meta, provenance, Some(run), Some((settings, samples)))
    })?;
    stage.render(RUN_OUTPUTS[2], |w| {
        write_pipeline_step_json(w, "count", &meta.tool_version, "ok", &meta.output_paths)
    })?;
    stage.publish(out_dir, &RUN_OUTPUTS)
}

/// Prepares both featureCounts artifacts before replacing the previous
/// generation, using the same publication lock and rollback protocol as run.
pub(crate) fn publish_featurecounts(
    output: &Path,
    counts: impl FnOnce(&mut dyn Write) -> Result<()>,
    summary: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    let name = output
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| Error::Config("invalid featureCounts output file name".into()))?;
    if name == ".kira-count.lock" {
        return Err(Error::Config(
            "output cannot use the publication lock name".into(),
        ));
    }
    let dir = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(dir)?;
    let lock = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(dir.join(".kira-count.lock"))?;
    lock.lock()?;
    let mut stage = RunStage::create(dir)?;
    let summary_name = format!("{name}.summary");
    stage.render(name, counts)?;
    stage.render(&summary_name, summary)?;
    stage.publish(dir, &[name, &summary_name])
}

struct RunStage {
    path: PathBuf,
    keep_for_recovery: bool,
}

impl RunStage {
    fn create(out_dir: &Path) -> Result<Self> {
        loop {
            let id = NEXT_RUN_STAGE.fetch_add(1, Ordering::Relaxed);
            let path = out_dir.join(format!(".kira-run-{}-{id}", std::process::id()));
            let mut builder = fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                builder.mode(0o700);
            }
            match builder.create(&path) {
                Ok(()) => {
                    return Ok(Self {
                        path,
                        keep_for_recovery: false,
                    });
                }
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(error.into()),
            }
        }
    }

    fn render(&self, name: &str, produce: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
        let mut writer = BufWriter::new(fs::File::create(self.path.join(name))?);
        produce(&mut writer)?;
        writer.flush()?;
        Ok(())
    }

    fn publish(&mut self, out_dir: &Path, names: &[&str]) -> Result<()> {
        for &name in names {
            match fs::symlink_metadata(out_dir.join(name)) {
                Ok(metadata) if metadata.is_file() || metadata.is_symlink() => {}
                Ok(_) => {
                    return Err(Error::Config(format!(
                        "run output path `{}` is not a file",
                        out_dir.join(name).display()
                    )));
                }
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => return Err(error.into()),
            }
        }

        let backup = loop {
            let id = NEXT_RUN_STAGE.fetch_add(1, Ordering::Relaxed);
            let path = self.path.join(format!(".previous-{id}"));
            match fs::create_dir(&path) {
                Ok(()) => break path,
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(error.into()),
            }
        };
        let mut backed_up = Vec::new();
        let mut published = Vec::new();
        let result = (|| -> io::Result<()> {
            // Remove the old success marker first. Restore or publish it last.
            for &name in names.iter().rev() {
                match fs::rename(out_dir.join(name), backup.join(name)) {
                    Ok(()) => backed_up.push(name),
                    Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                    Err(error) => return Err(error),
                }
            }
            for &name in names {
                fs::rename(self.path.join(name), out_dir.join(name))?;
                published.push(name);
            }
            Ok(())
        })();
        if let Err(error) = result {
            let rollback = || -> io::Result<()> {
                for name in published.into_iter().rev() {
                    fs::rename(out_dir.join(name), self.path.join(name))?;
                }
                for name in backed_up.into_iter().rev() {
                    fs::rename(backup.join(name), out_dir.join(name))?;
                }
                Ok(())
            };
            if let Err(rollback_error) = rollback() {
                self.keep_for_recovery = true;
                return Err(io::Error::other(format!(
                    "could not publish run: {error}; could not restore prior outputs: \
                     {rollback_error}; recovery files are in `{}`",
                    self.path.display()
                ))
                .into());
            }
            return Err(error.into());
        }
        Ok(())
    }
}

impl Drop for RunStage {
    fn drop(&mut self) {
        if !self.keep_for_recovery {
            let _ = fs::remove_dir_all(&self.path);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_transpose_reads_multiple_blocks_and_preserves_integer_precision() {
        let stage = RunStage::create(&std::env::temp_dir()).unwrap();
        let order = vec![2, 0, 1];
        let mut spool =
            TableSpool::create(&stage.path.join("columns"), 3, 2, false, 32, Some(48)).unwrap();
        for counts in [[0, 2, u64::MAX], [4, 5, 3]] {
            let mut counter = Counter::new(3);
            counter.integer.copy_from_slice(&counts);
            spool.append(&counter, &order, false).unwrap();
        }
        spool.writer.flush().unwrap();
        let columns = CountColumns {
            values: CohortValues::Table {
                stage,
                slab_rows: spool.slab_rows,
            },
            order,
            names: vec!["first".into(), "second".into()],
            fractional: false,
            stats: Vec::new(),
            qc: Vec::new(),
            assigned_weight: 0,
            special: Vec::new(),
        };
        let mut out = Vec::new();
        columns
            .write_native(
                &mut out,
                &["A".into(), "B".into(), "C".into()],
                TableFormat::Tsv,
            )
            .unwrap();
        assert_eq!(
            out,
            format!(
                "feature\tfirst\tsecond\nC\t{}\t3\nA\t0\t4\nB\t2\t5\n",
                u64::MAX
            )
            .as_bytes()
        );
    }

    #[test]
    fn run_publication_restores_the_previous_set_after_a_rename_failure() {
        let dir = std::env::temp_dir().join(format!(
            "kira-run-rollback-{}-{}",
            std::process::id(),
            NEXT_RUN_STAGE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&dir).expect("create output directory");
        let mut stage = RunStage::create(&dir).expect("create transaction directory");
        for name in RUN_OUTPUTS {
            fs::write(dir.join(name), name).expect("write previous file");
        }
        // Only the first rename of the new generation can succeed.
        fs::write(stage.path.join(RUN_OUTPUTS[0]), "new counts").expect("stage counts");
        assert!(stage.publish(&dir, &RUN_OUTPUTS).is_err());
        for name in RUN_OUTPUTS {
            assert_eq!(
                fs::read_to_string(dir.join(name)).expect("restored file"),
                name
            );
        }
        drop(stage);
        fs::remove_dir_all(dir).expect("clean test directory");
    }
    use crate::counting::{Assignment, AssignmentStatus};
    use std::path::PathBuf;

    fn assigned(pairs: &[(u32, i128)]) -> Assignment {
        Assignment {
            status: AssignmentStatus::Assigned,
            contributions: pairs.to_vec(),
            multimapped: false,
        }
    }

    fn status(status: AssignmentStatus) -> Assignment {
        Assignment {
            status,
            contributions: Vec::new(),
            multimapped: false,
        }
    }

    fn counter() -> Counter {
        // Feature 0: 2 integer; feature 1: 0.5 fractional; feature 2: 0.
        let mut counter = Counter::new(3);
        counter.add(&assigned(&[(0, SCALE)]));
        counter.add(&assigned(&[(0, SCALE)]));
        counter.add(&assigned(&[(1, SCALE / 2)]));
        counter
    }

    fn temp_dir(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("kira-output-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        dir
    }

    fn out(writer: impl FnOnce(&mut dyn Write) -> Result<()>) -> String {
        let mut buffer = Vec::new();
        writer(&mut buffer).expect("write");
        String::from_utf8(buffer).expect("utf-8")
    }

    #[test]
    fn native_tsv_and_csv() {
        let ids = vec!["a".to_string(), "b".to_string(), "c".to_string()];
        let counter = counter();
        assert_eq!(
            out(|w| write_native(w, &ids, &counter, TableFormat::Tsv, false)),
            "a\t2\nb\t0\nc\t0\n"
        );
        assert_eq!(
            out(|w| write_native(w, &ids, &counter, TableFormat::Tsv, true)),
            "a\t2\nb\t0.5\nc\t0\n"
        );
        assert_eq!(
            out(|w| write_native(w, &ids, &counter, TableFormat::Csv, true)),
            "a,2\nb,0.5\nc,0\n"
        );
    }

    #[test]
    fn htseq_ordering_includes_specials() {
        let ids = vec!["b".to_string(), "a".to_string()];
        let mut counter = Counter::new(2);
        counter.add(&assigned(&[(1, SCALE)]));
        counter.add(&status(AssignmentStatus::NoFeature));
        counter.add(&status(AssignmentStatus::Ambiguous));
        assert_eq!(
            out(|w| write_htseq(w, &ids, &counter, false)),
            concat!(
                "a\t1\n",
                "b\t0\n",
                "__no_feature\t1\n",
                "__ambiguous\t1\n",
                "__too_low_aQual\t0\n",
                "__not_aligned\t0\n",
                "__alignment_not_unique\t0\n"
            )
        );
    }

    #[test]
    fn htseq_prints_fractional_when_requested() {
        // Feature 0 holds a 0.5 fixed-point weight (e.g. a multimapper
        // with NH=2 under --nonunique fraction).
        let ids = vec!["G1".to_string()];
        let mut counter = Counter::new(1);
        counter.add(&assigned(&[(0, SCALE / 2)]));
        let counters = vec![&counter];
        assert_eq!(
            out(|w| write_htseq(w, &ids, &counter, false)),
            concat!(
                "G1\t0\n",
                "__no_feature\t0\n",
                "__ambiguous\t0\n",
                "__too_low_aQual\t0\n",
                "__not_aligned\t0\n",
                "__alignment_not_unique\t0\n"
            )
        );
        assert_eq!(
            out(|w| write_htseq(w, &ids, &counter, true)),
            concat!(
                "G1\t0.5\n",
                "__no_feature\t0\n",
                "__ambiguous\t0\n",
                "__too_low_aQual\t0\n",
                "__not_aligned\t0\n",
                "__alignment_not_unique\t0\n"
            )
        );
        assert_eq!(
            out(|w| write_htseq_multi(w, &ids, &counters, true))
                .lines()
                .next(),
            Some("G1\t0.5")
        );
    }

    #[test]
    fn featurecounts_header_and_merged_length() {
        // Two exon blocks, overlapping: raw sum 100 + 250 = 350, merged
        // length = 300; the metadata columns keep one value PER BLOCK.
        let records = vec![FeatureRecord {
            group_id: "G".to_string(),
            chr: "chr1".to_string(),
            start: 99,
            end: 399,
            strand: Strand::Forward,
            feature_type: "exon".to_string(),
            attrs: Default::default(),
            blocks: vec![
                Interval::new(99, 199).expect("interval"),
                Interval::new(149, 399).expect("interval"),
            ],
            parents: Vec::new(),
        }];
        let index = FeatureIndex::build(&records).expect("index");
        let rows = build_featurecounts_rows(&index, &records).expect("rows");
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].geneid, "G");
        assert_eq!(rows[0].chr, vec!["chr1".to_string(), "chr1".to_string()]);
        // 0-based 99/149 -> 1-based 100/150; exclusive ends stay 199/399.
        assert_eq!(rows[0].start, vec![100, 150]);
        assert_eq!(rows[0].end, vec![199, 399]);
        assert_eq!(rows[0].strand, vec![Strand::Forward, Strand::Forward]);
        assert_eq!(rows[0].length, 300);

        let mut counter = Counter::new(1);
        counter.add(&assigned(&[(0, SCALE)]));
        counter.add(&assigned(&[(0, SCALE)]));
        let samples = vec!["S1".to_string()];
        let counters = vec![&counter];
        assert_eq!(
            out(|w| write_featurecounts(
                w,
                &rows,
                &samples,
                &counters,
                false,
                "kira-count.v0.1.0; args"
            )),
            concat!(
                "# Program:kira-count.v0.1.0; args\n",
                "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1\n",
                "G\tchr1;chr1\t100;150\t199;399\t+;+\t300\t2\n"
            )
        );
    }

    #[test]
    fn table_writers_reject_axis_mismatch_before_writing() {
        let ids = vec!["g1".to_string(), "g2".to_string()];
        let short = Counter::new(1);
        let mut output = Vec::new();
        assert!(write_native(&mut output, &ids, &short, TableFormat::Tsv, false).is_err());
        assert!(output.is_empty());
        assert!(write_htseq(&mut output, &ids, &short, false).is_err());
        assert!(write_htseq_multi(&mut output, &ids, &[&short], false).is_err());
        let correct = Counter::new(2);
        assert!(
            write_native_multi(&mut output, &ids, &[], &[&correct], TableFormat::Tsv, false)
                .is_err()
        );
        assert!(write_featurecounts_summary(&mut output, &[], &[&correct.stats]).is_err());
        let row = FeatureCountsRow {
            geneid: "g".into(),
            chr: vec!["c".into()],
            start: vec![1],
            end: vec![2],
            strand: vec![],
            length: 2,
        };
        assert!(
            write_featurecounts(&mut output, &[row], &["s".into()], &[&short], false, "test")
                .is_err()
        );
        assert!(output.is_empty());
    }

    /// Executed featureCounts 2.1.1 grounding (modes.gtf / GM): a
    /// two-exon gene emits `;`-joined per-exon metadata while `Length`
    /// stays the merged union (200), and single-exon genes are unchanged.
    #[test]
    fn featurecounts_per_exon_metadata() {
        let records = vec![
            FeatureRecord {
                group_id: "G".to_string(),
                chr: "chr1".to_string(),
                start: 100,
                end: 200,
                strand: Strand::Forward,
                feature_type: "exon".to_string(),
                attrs: Default::default(),
                blocks: vec![Interval::new(100, 200).expect("interval")],
                parents: Vec::new(),
            },
            FeatureRecord {
                group_id: "G".to_string(),
                chr: "chr1".to_string(),
                start: 300,
                end: 400,
                strand: Strand::Forward,
                feature_type: "exon".to_string(),
                attrs: Default::default(),
                blocks: vec![Interval::new(300, 400).expect("interval")],
                parents: Vec::new(),
            },
        ];
        let index = FeatureIndex::build(&records).expect("index");
        let rows = build_featurecounts_rows(&index, &records).expect("rows");
        assert_eq!(rows[0].chr, vec!["chr1".to_string(), "chr1".to_string()]);
        assert_eq!(rows[0].start, vec![101, 301]);
        assert_eq!(rows[0].end, vec![200, 400]);
        assert_eq!(rows[0].strand, vec![Strand::Forward, Strand::Forward]);
        assert_eq!(rows[0].length, 200);

        let mut counter = Counter::new(1);
        counter.add(&assigned(&[(0, SCALE)]));
        counter.add(&assigned(&[(0, SCALE)]));
        let samples = vec!["S1".to_string()];
        let counters = vec![&counter];
        assert_eq!(
            out(|w| write_featurecounts(
                w,
                &rows,
                &samples,
                &counters,
                false,
                "kira-count.v0.1.0; args"
            ))
            .lines()
            .nth(2),
            Some("G\tchr1;chr1\t101;301\t200;400\t+;+\t200\t2")
        );
    }

    #[test]
    fn summary_labels_and_zero_categories() {
        let stats = Stats {
            assigned: 1,
            ambiguous: 2,
            alignment_not_unique: 3,
            no_feature: 4,
            not_aligned: 5,
            too_low_qual: 6,
            ..Stats::default()
        };
        let samples = vec!["S1".to_string()];
        // Row order and the four always-0 categories follow executed
        // featureCounts 2.1.1 `.summary` output.
        assert_eq!(
            out(|w| write_featurecounts_summary(w, &samples, &[&stats])),
            concat!(
                "Status\tS1\n",
                "Assigned\t1\n",
                "Unassigned_Unmapped\t5\n",
                "Unassigned_Read_Type\t0\n",
                "Unassigned_Singleton\t0\n",
                "Unassigned_MappingQuality\t6\n",
                "Unassigned_Chimera\t0\n",
                "Unassigned_FragmentLength\t0\n",
                "Unassigned_Duplicate\t0\n",
                "Unassigned_MultiMapping\t3\n",
                "Unassigned_Secondary\t0\n",
                "Unassigned_NonSplit\t0\n",
                "Unassigned_NoFeatures\t4\n",
                "Unassigned_Overlapping_Length\t0\n",
                "Unassigned_Ambiguity\t2\n"
            )
        );
    }

    #[test]
    fn mtx_dims_one_based_and_nonzero_only() {
        let ids = vec!["a".to_string(), "b".to_string(), "c".to_string()];
        let columns = vec!["z".to_string(), "x".to_string()];
        let first = counter();
        let mut second = Counter::new(3);
        second.integer[2] = 7;
        assert_eq!(
            out(|w| write_mtx_multi(w, &ids, &columns, &[&first, &second], true)),
            concat!(
                "%%MatrixMarket matrix coordinate real general\n",
                "3 2 3\n",
                "1 1 2\n",
                "2 1 0.5\n",
                "3 2 7\n"
            )
        );
        let mut buffer = Vec::new();
        assert!(write_mtx_multi(&mut buffer, &ids, &columns, &[&first, &second], false).is_err());
        assert!(buffer.is_empty());
        assert!(write_mtx(&mut buffer, &ids, &columns, &first, true).is_err());
        let duplicate = vec!["a".into(), "a".into(), "c".into()];
        assert!(write_mtx(&mut buffer, &duplicate, &columns[..1], &first, true).is_err());
    }

    #[test]
    fn mex_dir_contents() {
        let ids = vec!["g1".to_string()];
        let barcodes = vec!["bc1".to_string()];
        let mut counter = Counter::new(1);
        counter.integer[0] = 3;
        let dir = temp_dir("mex-plain");
        write_mex_dir(&dir, &ids, &barcodes, &counter, false).expect("mex");
        assert_eq!(
            fs::read_to_string(dir.join("matrix.mtx")).expect("matrix"),
            "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 3\n"
        );
        assert_eq!(
            fs::read_to_string(dir.join("features.tsv")).expect("features"),
            "g1\tg1\tGene Expression\n"
        );
        assert_eq!(
            fs::read_to_string(dir.join("barcodes.tsv")).expect("barcodes"),
            "bc1\n"
        );

        let dir = temp_dir("mex-gz");
        write_mex_dir(&dir, &ids, &barcodes, &counter, true).expect("mex gz");
        let decode = |name: &str| {
            use std::io::Read as _;
            let file = fs::File::open(dir.join(name)).expect("open");
            let mut text = String::new();
            flate2::read::GzDecoder::new(file)
                .read_to_string(&mut text)
                .expect("decode");
            text
        };
        assert_eq!(
            decode("matrix.mtx.gz"),
            "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 3\n"
        );
        assert_eq!(decode("features.tsv.gz"), "g1\tg1\tGene Expression\n");
        assert_eq!(decode("barcodes.tsv.gz"), "bc1\n");
    }

    #[test]
    fn summary_json_has_fixed_key_order() {
        let meta = SummaryMeta {
            tool_version: "0.1.0".to_string(),
            inputs: vec!["a.bam".to_string()],
            annotation_fingerprint: "fp".to_string(),
            profile: "native".to_string(),
            counting_unit: "read".to_string(),
            total_records: 10,
            total_units: 9,
            assigned: 8,
            unassigned: 1,
            ambiguous: 0,
            multimapping: 0,
            filtered: 0,
            missing_nh: 0,
            assigned_weight: 8 * SCALE,
            rounding_loss_upper_bound: 0,
            output_paths: vec!["out.tsv".to_string()],
            runtime_ms: 5,
            peak_memory_bytes: None,
            warnings: vec!["w1".to_string()],
        };
        assert_eq!(
            out(|w| write_summary_json(w, &meta)),
            concat!(
                "{\"tool_version\":\"0.1.0\",\"inputs\":[\"a.bam\"],",
                "\"annotation_fingerprint\":\"fp\",\"profile\":\"native\",",
                "\"counting_unit\":\"read\",\"total_records\":10,",
                "\"total_units\":9,\"assigned\":8,\"unassigned\":1,",
                "\"ambiguous\":0,\"multimapping\":0,",
                "\"filtered\":0,\"missing_nh\":0,\"assigned_weight\":8,\"rounding_loss_upper_bound\":0,",
                "\"output_paths\":[\"out.tsv\"],\"runtime_ms\":5,",
                "\"peak_memory_bytes\":null,\"warnings\":[\"w1\"]}\n"
            )
        );
        // A known peak memory is serialized as a number, never as null.
        let mut measured = meta.clone();
        measured.peak_memory_bytes = Some(1024);
        assert!(out(|w| write_summary_json(w, &measured)).contains("\"peak_memory_bytes\":1024"));
    }

    #[test]
    fn pipeline_step_json() {
        let outputs = vec!["counts.tsv".to_string()];
        assert_eq!(
            out(|w| write_pipeline_step_json(w, "count", "0.1.0", "ok", &outputs)),
            "{\"step\":\"count\",\"version\":\"0.1.0\",\"status\":\"ok\",\"outputs\":[\"counts.tsv\"]}\n"
        );
    }

    #[test]
    fn by_path_dispatches_and_rejects_unknown() {
        let ids = vec!["a".to_string()];
        let mut counter = Counter::new(1);
        counter.integer[0] = 7;
        let dir = temp_dir("by-path");
        fs::create_dir_all(&dir).expect("mkdir");
        for name in ["t.tsv", "t.csv", "t.mtx", "t.tsv.gz"] {
            let path = dir.join(name);
            write_by_path(&path, &ids, &counter, false).expect(name);
            assert!(path.exists(), "{name} must exist");
        }
        assert_eq!(
            fs::read_to_string(dir.join("t.tsv")).expect("tsv"),
            "a\t7\n"
        );
        assert_eq!(fs::read_to_string(dir.join("t.csv")).expect("csv"), "a,7\n");
        assert!(
            fs::read_to_string(dir.join("t.mtx"))
                .expect("mtx")
                .starts_with("%%MatrixMarket")
        );
        let err = write_by_path(&dir.join("t.txt"), &ids, &counter, false)
            .expect_err("unknown extension must fail");
        assert!(matches!(err, Error::Unsupported(_)), "{err:?}");
    }

    #[test]
    fn atomic_write_leaves_no_partial_file_on_error() {
        let dir = temp_dir("atomic");
        fs::create_dir_all(&dir).expect("mkdir");
        let path = dir.join("result.tsv");
        let failure = |buffer: &mut dyn Write| -> Result<()> {
            buffer.write_all(b"partial")?;
            Err(Error::Format("boom".to_string()))
        };
        assert!(atomic_write(&path, failure).is_err());
        assert!(!path.exists(), "target must not exist after failure");
        assert_eq!(
            fs::read_dir(&dir).expect("list").count(),
            0,
            "temp files must be cleaned"
        );

        let success = |buffer: &mut dyn Write| -> Result<()> {
            buffer.write_all(b"payload\n")?;
            Ok(())
        };
        atomic_write(&path, success).expect("atomic write");
        assert_eq!(fs::read_to_string(&path).expect("read"), "payload\n");
        assert!(
            fs::read_dir(&dir).expect("list").count() == 1,
            "temp file must be renamed away"
        );
    }
}
