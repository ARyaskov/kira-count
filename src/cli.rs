//! Command-line interface and the reusable counting pipeline.
//!
//! Operational notes:
//! * All diagnostics and progress go to STDERR; STDOUT carries only
//!   machine-readable tables and reports.
//! * `--memory-limit` is a documented OPERATIONAL budget, not a hard
//!   allocator bound: it caps each external-memory pairing partition (see
//!   [`crate::pairing`]) and nothing else. There is no allocator
//!   accounting, so general heap use, memory-mapped index pages and
//!   reader buffers are NOT included in the bound.
//! * Parallelism covers fragment assignment only. Background BGZF
//!   decompression is SINGLE-THREADED, so compressed BAM input is bounded
//!   by single-stream inflate throughput.
//!
//! Counting is deterministic across thread counts: workers share the
//! feature index immutably, weights are exact fixed-point integers, and
//! worker counters are merged in a fixed worker-index order.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::Compression;

use crate::VERSION;
use crate::aggregate::Counter;
use crate::alignment::{Header, Reader, ReaderKind, SamFlags};
use crate::annotation::{self, AliasMap, AnnotationFormat, FeatureRecord};
use crate::compatibility::{featurecounts_config, htseq_config, htseq_mode, htseq_stranded};
use crate::counting::{
    CountingConfig, CountingUnit, Filters, Fragment, NonUnique, Stats, Strandedness, assign,
};
use crate::error::{Error, Result};
use crate::index::FeatureIndex;
use crate::interval::{Interval, OverlapMode};
use crate::kci::{self, BuildParams};
use crate::output::{
    SummaryMeta, TableFormat, atomic_write, build_featurecounts_rows, write_featurecounts,
    write_featurecounts_summary, write_htseq, write_htseq_multi, write_mtx, write_native,
    write_native_multi, write_pipeline_step_json, write_summary_json,
};
use crate::pairing::{self, InputOrder};

// ---------------------------------------------------------------------------
// Command-line definition
// ---------------------------------------------------------------------------

/// `kira-count` counts alignment records against genomic annotations.
#[derive(Parser, Debug)]
#[command(name = "kira-count", version, propagate_version = true)]
struct Cli {
    /// Suppress progress output on stderr
    #[arg(long, global = true)]
    quiet: bool,
    /// Print resolved settings on stderr
    #[arg(long, global = true)]
    verbose: bool,
    /// Counting worker threads (at least 1)
    #[arg(long, global = true, value_name = "N")]
    threads: Option<usize>,
    /// Operational memory budget, e.g. 2G (bounds pairing partitions;
    /// no allocator accounting, see crate docs)
    #[arg(long, global = true, value_name = "SIZE", default_value = "2G")]
    memory_limit: String,
    /// Directory for external-memory temporary files
    #[arg(long, global = true, value_name = "PATH")]
    tmp_dir: Option<PathBuf>,
    /// Seed for deterministic multimapping picks
    #[arg(long, global = true, value_name = "N", default_value_t = 0)]
    seed: u64,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Build a KCI annotation index from an annotation file.
    Index {
        /// Annotation file (GTF, GFF3, BED, SAF)
        #[arg(long, value_name = "PATH")]
        annotation: PathBuf,
        /// Output index path (.kci)
        #[arg(long, value_name = "PATH")]
        output: PathBuf,
        /// Feature type filter
        #[arg(long, value_name = "TYPE", default_value = "exon")]
        feature_type: String,
        /// Grouping attribute
        #[arg(long, value_name = "ATTR", default_value = "gene_id")]
        group_by: String,
        /// Annotation format (gtf, gff3, bed, bed3, bed12, saf); detected from the file name when omitted
        #[arg(long, value_name = "FORMAT")]
        format: Option<String>,
        /// Genomic bin size in bases
        #[arg(long, value_name = "N", default_value_t = kci::DEFAULT_BIN_SIZE)]
        bin_size: u32,
    },
    /// Count alignment records against features.
    Count {
        #[command(flatten)]
        args: CountArgs,
        /// Output table path; stdout when omitted
        #[arg(long, value_name = "PATH")]
        output: Option<PathBuf>,
        /// Output table format
        #[arg(long = "out-format", value_enum, default_value_t = OutFormatArg::Tsv)]
        out_format: OutFormatArg,
    },
    /// Count features and write counts.tsv, summary.json and pipeline_step.json.
    Run {
        #[command(flatten)]
        args: CountArgs,
        /// Output directory (created when missing)
        #[arg(long = "out-dir", value_name = "DIR")]
        out_dir: PathBuf,
        /// Comma-separated feature families to quantify; only ONE family is
        /// supported (multi-feature is deferred)
        #[arg(long, value_name = "FAMILIES")]
        count: Option<String>,
    },
    /// Print a summary of a KCI index.
    Inspect {
        /// KCI index path
        #[arg(long, value_name = "PATH")]
        index: PathBuf,
    },
    /// Validate an annotation, a KCI index and/or an alignment file.
    Validate {
        /// Annotation file to parse
        #[arg(long, value_name = "PATH")]
        annotation: Option<PathBuf>,
        /// KCI index to check (CRC and fingerprints)
        #[arg(long, value_name = "PATH")]
        index: Option<PathBuf>,
        /// Alignment file to open and read through
        #[arg(long, value_name = "PATH")]
        bam: Option<PathBuf>,
    },
    /// Run the counting pipeline on SYNTHETIC data and report throughput.
    Benchmark {
        /// Number of synthetic alignment records to generate
        #[arg(long, value_name = "N", default_value_t = 100_000)]
        records: u64,
    },
    /// HTSeq-count-compatible interface; the LAST positional argument is
    /// the GTF/GFF annotation, all preceding ones are alignment files.
    Htseq {
        /// Alignment format (sam or bam); detected from the content when omitted
        #[arg(short = 'f', long = "format", value_name = "sam|bam")]
        format: Option<String>,
        /// Sort order of the alignment input (name or pos)
        #[arg(
            short = 'r',
            long = "order",
            value_name = "ORDER",
            default_value = "name"
        )]
        order: String,
        /// Strandedness (yes, no or reverse)
        #[arg(
            short = 's',
            long = "stranded",
            value_name = "S",
            default_value = "yes"
        )]
        stranded: String,
        /// Overlap resolution mode
        #[arg(
            short = 'm',
            long = "mode",
            value_name = "MODE",
            default_value = "union"
        )]
        mode: String,
        /// Minimum alignment quality
        #[arg(short = 'a', long = "minaqual", value_name = "Q", default_value_t = 10)]
        minaqual: u8,
        /// Feature type filter
        #[arg(
            short = 't',
            long = "type",
            value_name = "TYPE",
            default_value = "exon"
        )]
        feature_type: String,
        /// Grouping attribute
        #[arg(
            short = 'i',
            long = "idattr",
            value_name = "ATTR",
            default_value = "gene_id"
        )]
        idattr: String,
        /// Multimapping policy
        #[arg(long, value_enum, default_value_t = NonUniqueArg::None)]
        nonunique: NonUniqueArg,
        /// Suppress progress output on stderr
        #[arg(short = 'q', long = "quiet")]
        quiet: bool,
        /// Write counts to this file instead of stdout
        #[arg(short = 'c', long = "counts-output", value_name = "PATH")]
        counts_output: Option<PathBuf>,
        /// Alignment files followed by the annotation as the last argument
        #[arg(value_name = "ALIGNMENTS... ANNOTATION")]
        args: Vec<String>,
    },
    /// featureCounts-compatible interface over GTF/GFF3/BED/SAF annotations.
    Featurecounts {
        /// Counting worker threads
        #[arg(short = 'T', value_name = "N")]
        threads: Option<usize>,
        /// Input is paired-end
        #[arg(short = 'p')]
        paired: bool,
        /// Count read pairs (fragments) instead of reads
        #[arg(long = "countReadPairs")]
        count_read_pairs: bool,
        /// Strand protocol: 0 unstranded, 1 forward, 2 reverse
        #[arg(short = 's', value_name = "0|1|2", default_value_t = 0)]
        stranded: i32,
        /// Feature type filter
        #[arg(short = 't', value_name = "TYPE", default_value = "exon")]
        feature_type: String,
        /// Grouping attribute
        #[arg(short = 'g', value_name = "ATTR", default_value = "gene_id")]
        group_by: String,
        /// Annotation file
        #[arg(short = 'a', value_name = "PATH")]
        annotation: PathBuf,
        /// Output count table (a `.summary` file is written next to it)
        #[arg(short = 'o', value_name = "PATH")]
        output: PathBuf,
        /// Assign to every overlapping feature
        #[arg(short = 'O')]
        assign_all: bool,
        /// Split counts fractionally across assigned features
        #[arg(long = "fraction")]
        fractional: bool,
        /// Exclude secondary alignments (flag 0x100); supplementary
        /// alignments (0x800) are kept (featureCounts 2.1.1 has no
        /// primary filter on by default)
        #[arg(long)]
        primary: bool,
        /// Alignment files (SAM or BAM), one output column each
        #[arg(value_name = "ALIGNMENT...")]
        bams: Vec<String>,
    },
}

/// Counting options shared by `count` and `run`.
#[derive(Args, Debug)]
struct CountArgs {
    /// Alignment input (SAM or BAM); repeatable; `-` reads stdin
    #[arg(long = "bam", value_name = "PATH")]
    bams: Vec<String>,
    /// Annotation file (alternative to --index)
    #[arg(long, value_name = "PATH", conflicts_with = "index")]
    annotation: Option<PathBuf>,
    /// Prebuilt KCI index (alternative to --annotation)
    #[arg(long, value_name = "PATH")]
    index: Option<PathBuf>,
    /// Feature type filter
    #[arg(long = "feature", value_name = "TYPE", default_value = "exon")]
    feature_type: String,
    /// Grouping attribute
    #[arg(long = "group-by", value_name = "ATTR", default_value = "gene_id")]
    group_by: String,
    /// Annotation format (gtf, gff3, bed, bed3, bed12, saf); detected from the file name when omitted
    #[arg(long, value_name = "FORMAT")]
    format: Option<String>,
    /// Chromosome-name alias table (`from<TAB>to` per line)
    #[arg(long = "alias-map", value_name = "PATH")]
    alias_map: Option<PathBuf>,
    /// Which records form one counting unit
    #[arg(long, value_enum, default_value_t = UnitArg::Fragment)]
    unit: UnitArg,
    /// Strand protocol
    #[arg(long, value_enum, default_value_t = StrandedArg::Unstranded)]
    stranded: StrandedArg,
    /// Overlap resolution mode
    #[arg(long, value_enum, default_value_t = ModeArg::Union)]
    mode: ModeArg,
    /// Multimapping policy
    #[arg(long, value_enum, default_value_t = NonUniqueArg::None)]
    nonunique: NonUniqueArg,
    /// Assumed sort order of the alignment input
    #[arg(long, value_enum, default_value_t = OrderArg::Name)]
    order: OrderArg,
    /// Minimum MAPQ (unavailable MAPQ 255 passes)
    #[arg(long = "min-mapq", value_name = "Q", default_value_t = 0)]
    min_mapq: u8,
    /// Minimum read-feature overlap in bases
    #[arg(long = "min-overlap", value_name = "N", default_value_t = 0)]
    min_overlap: u64,
    /// Minimum overlap fraction, applied to both the read and the feature
    #[arg(long = "frac-overlap", value_name = "F")]
    frac_overlap: Option<f64>,
    /// Keep only the feature(s) with the largest overlap
    #[arg(long = "largest-overlap")]
    largest_overlap: bool,
    /// Assign to every overlapping feature
    #[arg(short = 'O', long = "assign-all")]
    assign_all: bool,
    /// Split counts fractionally across assigned features
    #[arg(long)]
    fractional: bool,
    /// Drop secondary and supplementary alignments
    #[arg(long = "primary-only")]
    primary_only: bool,
    /// Drop secondary alignments
    #[arg(long = "skip-secondary")]
    skip_secondary: bool,
    /// Drop supplementary alignments
    #[arg(long = "skip-supplementary")]
    skip_supplementary: bool,
    /// Drop duplicates
    #[arg(long = "skip-duplicate")]
    skip_duplicate: bool,
    /// Drop QC-failed records
    #[arg(long = "skip-qc-fail")]
    skip_qc_fail: bool,
    /// Require the proper-pair flag
    #[arg(long = "require-proper-pair")]
    require_proper_pair: bool,
    /// Drop records whose mate is unmapped
    #[arg(long = "skip-unmapped-mate")]
    skip_unmapped_mate: bool,
    /// Minimum template length (0-length TLEN passes)
    #[arg(long = "min-fragment-len", value_name = "N")]
    min_fragment_len: Option<u64>,
    /// Maximum template length (0-length TLEN passes)
    #[arg(long = "max-fragment-len", value_name = "N")]
    max_fragment_len: Option<u64>,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
enum UnitArg {
    Alignment,
    Read,
    Fragment,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
enum StrandedArg {
    Unstranded,
    Forward,
    Reverse,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
enum ModeArg {
    Union,
    IntersectionStrict,
    IntersectionNonempty,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
enum NonUniqueArg {
    None,
    All,
    Fraction,
    Random,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
enum OrderArg {
    Name,
    Pos,
    Unsorted,
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
enum OutFormatArg {
    Tsv,
    Csv,
    Mtx,
    #[value(name = "tsv.gz")]
    TsvGz,
    #[value(name = "mtx.gz")]
    MtxGz,
}

/// Top-level options resolved once for the whole invocation.
#[derive(Debug)]
struct Globals {
    threads: Option<usize>,
    memory_limit: u64,
    tmp_dir: Option<PathBuf>,
    seed: u64,
    quiet: bool,
    verbose: bool,
}

// ---------------------------------------------------------------------------
// Reusable counting pipeline
// ---------------------------------------------------------------------------

/// One alignment input for [`run_count`].
#[derive(Debug, Clone)]
pub struct CountInput {
    /// Path, or `-` for stdin.
    pub path: String,
    /// Column/sample label used by multi-input outputs.
    pub name: String,
}

/// Everything [`run_count`] needs.
#[derive(Debug, Clone)]
pub struct CountParams {
    /// Alignment inputs, in output-column order.
    pub inputs: Vec<CountInput>,
    /// Annotation file (alternative to `index`).
    pub annotation: Option<PathBuf>,
    /// Prebuilt KCI index (alternative to `annotation`).
    pub index: Option<PathBuf>,
    /// Chromosome-name alias table.
    pub alias_map: Option<PathBuf>,
    /// Annotation format name; detected from the file name when `None`.
    pub annotation_format: Option<String>,
    /// Feature type filter.
    pub feature_type: String,
    /// Grouping attribute.
    pub group_by: String,
    /// Alignment format hint (`sam`/`bam`); auto-detected when `None`.
    pub alignment_format: Option<String>,
    /// Counting unit.
    pub unit: CountingUnit,
    /// Overlap resolution mode.
    pub mode: OverlapMode,
    /// Strand protocol.
    pub strandedness: Strandedness,
    /// Multimapping policy.
    pub nonunique: NonUnique,
    /// Assumed input order.
    pub order: InputOrder,
    /// Record and overlap filters.
    pub filters: Filters,
    /// HTSeq-profile multimapper accounting and single-end independent
    /// scoring (see [`CountingConfig::htseq_accounting`]).
    pub htseq_accounting: bool,
    /// Seed for `NonUnique::Random`.
    pub seed: u64,
    /// Worker threads (at least 1).
    pub threads: usize,
    /// Operational memory budget (pairing partitions, see module docs).
    pub memory_limit: u64,
    /// Directory for external-memory temporary files.
    pub tmp_dir: Option<PathBuf>,
    /// Suppress progress output.
    pub quiet: bool,
    /// Print resolved settings.
    pub verbose: bool,
}

/// Result of a counting run: one counter per input, in input order.
pub struct CountRun {
    /// Interned feature identifiers (counter row order).
    pub feature_ids: Vec<String>,
    /// Annotation records as parsed (empty when loaded from a KCI index).
    pub records: Vec<FeatureRecord>,
    /// Shared feature index used for the assignments.
    pub index: Arc<FeatureIndex>,
    /// One counter per input, in input order.
    pub counters: Vec<Counter>,
    /// Content fingerprint of the annotation source.
    pub fingerprint: String,
}

/// Runs the counting pipeline: loads features, then counts every input
/// with bounded parallelism and returns one counter per input.
///
/// Parallel model: the MAIN thread is the producer — it reads the
/// alignment stream through a [`pairing::FragmentSource`] and ships
/// fragments into a bounded channel; `threads` worker threads each own a
/// [`Counter`] and assign fragments against the immutably shared feature
/// index, header and configuration. Counters merge in a fixed
/// worker-index order; weights are exact fixed-point integers, so results
/// are identical across thread counts.
pub fn run_count(params: &CountParams) -> Result<CountRun> {
    if params.threads == 0 {
        return Err(Error::Config("--threads must be at least 1".to_string()));
    }
    if params.inputs.is_empty() {
        return Err(Error::Config("no alignment input given".to_string()));
    }
    if fraction_out_of_range(params.filters.min_read_overlap_fraction)
        || fraction_out_of_range(params.filters.min_feature_overlap_fraction)
    {
        return Err(Error::Config(
            "overlap fractions must be within 0.0..=1.0".to_string(),
        ));
    }
    let (records, index, fingerprint) = load_features(params)?;
    let n_features = index.n_features();
    let index = Arc::new(index);
    let config = Arc::new(CountingConfig {
        unit: params.unit,
        mode: params.mode,
        strandedness: params.strandedness,
        nonunique: params.nonunique,
        filters: params.filters.clone(),
        seed: params.seed,
        htseq_accounting: params.htseq_accounting,
    });
    if params.verbose {
        progress(params, format!("resolved counting config: {config:?}"));
    }
    let mut counters = Vec::with_capacity(params.inputs.len());
    for (nth, input) in params.inputs.iter().enumerate() {
        progress(
            params,
            format!(
                "counting input {}/{}: {}",
                nth + 1,
                params.inputs.len(),
                input.path
            ),
        );
        let reader = Reader::open(
            Some(Path::new(&input.path)),
            params.alignment_format.as_deref(),
            true,
        )?;
        let header = reader.header.clone();
        counters.push(count_reader(
            reader, header, params, &index, &config, n_features,
        )?);
    }
    Ok(CountRun {
        feature_ids: index.feature_ids.clone(),
        records,
        index,
        counters,
        fingerprint,
    })
}

/// Counts one alignment stream with bounded producer/consumer parallelism.
fn count_reader(
    reader: Reader,
    header: Header,
    params: &CountParams,
    index: &Arc<FeatureIndex>,
    config: &Arc<CountingConfig>,
    n_features: usize,
) -> Result<Counter> {
    // The budget caps EACH pairing partition (64 of them), see module docs.
    let max_buffer = params.memory_limit as usize;
    let mut source =
        pairing::fragment_source(reader, params.order, max_buffer, params.tmp_dir.clone())?;
    for note in source.notes() {
        progress(params, format!("pairing: {note}"));
    }
    let header = Arc::new(header);
    let (tx, rx) = sync_channel::<Fragment>(1024);
    // Alignment-unit counting splits every QNAME group into single-record
    // units; Read/Fragment units count the whole QNAME group as one. The
    // HTSeq profile scores each single-end record independently (HTSeq
    // does not QNAME-merge NH>1 siblings) while keeping paired records
    // grouped as one fragment unit.
    let split_units = params.unit == CountingUnit::Alignment;
    let htseq_single_end_independent = config.htseq_accounting;
    let mut producer_error: Option<Error> = None;
    let worker_counters = std::thread::scope(|scope| {
        let rx = Arc::new(Mutex::new(rx));
        let handles: Vec<_> = (0..params.threads)
            .map(|_| {
                let rx = Arc::clone(&rx);
                let index = Arc::clone(index);
                let header = Arc::clone(&header);
                let config = Arc::clone(config);
                scope.spawn(move || {
                    let mut counter = Counter::new(n_features);
                    let mut stats = Stats::default();
                    loop {
                        let received = rx.lock().expect("receiver mutex").recv();
                        match received {
                            Ok(fragment) => {
                                let assignment =
                                    assign(&fragment, &index, &header, &config, &mut stats);
                                counter.add(&assignment);
                            }
                            Err(_) => break,
                        }
                    }
                    counter.stats = stats;
                    counter
                })
            })
            .collect();
        loop {
            let fragment = match source.next_fragment() {
                Ok(Some(group)) => group,
                Ok(None) => break,
                Err(error) => {
                    producer_error = Some(error);
                    break;
                }
            };
            if split_units {
                let mut sent = true;
                for record in fragment.records {
                    let unit = Fragment {
                        qname: fragment.qname.clone(),
                        records: vec![record],
                    };
                    if tx.send(unit).is_err() {
                        sent = false;
                        break;
                    }
                }
                if !sent {
                    break;
                }
            } else if htseq_single_end_independent {
                // Single-end records become one unit each; every paired
                // record (flag 0x1) of the QNAME group stays together.
                let mut paired = Vec::new();
                let mut sent = true;
                for record in fragment.records {
                    if SamFlags(record.flag).paired() {
                        paired.push(record);
                        continue;
                    }
                    let unit = Fragment {
                        qname: fragment.qname.clone(),
                        records: vec![record],
                    };
                    if tx.send(unit).is_err() {
                        sent = false;
                        break;
                    }
                }
                if sent && !paired.is_empty() {
                    let unit = Fragment {
                        qname: fragment.qname.clone(),
                        records: paired,
                    };
                    sent = tx.send(unit).is_ok();
                }
                if !sent {
                    break;
                }
            } else if tx.send(fragment).is_err() {
                break;
            }
        }
        drop(tx);
        // Collect in spawn order: the merge order is fixed regardless of
        // which worker consumed which fragment.
        handles
            .into_iter()
            .map(|handle| handle.join().expect("counting worker"))
            .collect::<Vec<Counter>>()
    });
    if let Some(error) = producer_error {
        return Err(error);
    }
    let mut merged = Counter::merge_thread_counters(worker_counters);
    let (read, emitted) = source.record_counts();
    if read != emitted {
        merged.stats.warnings.push(format!(
            "pairing read {read} records but placed {emitted} into fragments"
        ));
    }
    Ok(merged)
}

/// Loads annotation features from `--annotation` or `--index`.
fn load_features(params: &CountParams) -> Result<(Vec<FeatureRecord>, FeatureIndex, String)> {
    if let Some(index_path) = &params.index {
        let bytes = fs::read(index_path)?;
        let kci_index = kci::load(&bytes)?;
        let index = kci_index.to_feature_index()?;
        let fingerprint = format!("kci-{:016x}", kci_index.content_fingerprint());
        return Ok((Vec::new(), index, fingerprint));
    }
    let Some(annotation_path) = &params.annotation else {
        return Err(Error::Config(
            "either --annotation or --index is required".to_string(),
        ));
    };
    let alias = params
        .alias_map
        .as_deref()
        .map(AliasMap::from_file)
        .transpose()?;
    let format = match &params.annotation_format {
        Some(name) => parse_annotation_format(name)?,
        None => AnnotationFormat::detect(annotation_path)?,
    };
    let records = annotation::parse(
        annotation_path,
        format,
        &params.feature_type,
        &params.group_by,
        alias.as_ref(),
    )?;
    let index = FeatureIndex::build(&records)?;
    Ok((records, index, file_fingerprint(annotation_path)?))
}

// ---------------------------------------------------------------------------
// Command handlers
// ---------------------------------------------------------------------------

/// Parses the command line and dispatches one subcommand.
pub fn entry() -> Result<()> {
    let cli = Cli::parse();
    let globals = Globals {
        threads: cli.threads,
        memory_limit: parse_memory_limit(&cli.memory_limit)?,
        tmp_dir: cli.tmp_dir,
        seed: cli.seed,
        quiet: cli.quiet,
        verbose: cli.verbose,
    };
    match cli.command {
        Command::Index {
            annotation,
            output,
            feature_type,
            group_by,
            format,
            bin_size,
        } => cmd_index(
            &annotation,
            &output,
            &feature_type,
            &group_by,
            format.as_deref(),
            bin_size,
        ),
        Command::Count {
            args,
            output,
            out_format,
        } => cmd_count(&args, output.as_deref(), out_format, &globals),
        Command::Run {
            args,
            out_dir,
            count,
        } => cmd_run(&args, &out_dir, count.as_deref(), &globals),
        Command::Inspect { index } => cmd_inspect(&index),
        Command::Validate {
            annotation,
            index,
            bam,
        } => cmd_validate(annotation.as_deref(), index.as_deref(), bam.as_deref()),
        Command::Benchmark { records } => cmd_benchmark(records, &globals),
        Command::Htseq {
            format,
            order,
            stranded,
            mode,
            minaqual,
            feature_type,
            idattr,
            nonunique,
            quiet,
            counts_output,
            args,
        } => cmd_htseq(
            format.as_deref(),
            &order,
            &stranded,
            &mode,
            minaqual,
            &feature_type,
            &idattr,
            nonunique,
            quiet || globals.quiet,
            counts_output.as_deref(),
            &args,
            &globals,
        ),
        Command::Featurecounts {
            threads,
            paired,
            count_read_pairs,
            stranded,
            feature_type,
            group_by,
            annotation,
            output,
            assign_all,
            fractional,
            primary,
            bams,
        } => cmd_featurecounts(
            threads.or(globals.threads),
            paired,
            count_read_pairs,
            stranded,
            &feature_type,
            &group_by,
            &annotation,
            &output,
            assign_all,
            fractional,
            primary,
            &bams,
            &globals,
        ),
    }
}

fn cmd_index(
    annotation: &Path,
    output: &Path,
    feature_type: &str,
    group_by: &str,
    format: Option<&str>,
    bin_size: u32,
) -> Result<()> {
    let resolved = match format {
        Some(name) => parse_annotation_format(name)?,
        None => AnnotationFormat::detect(annotation)?,
    };
    let records = annotation::parse(annotation, resolved, feature_type, group_by, None)?;
    let params = BuildParams {
        feature_type: feature_type.to_string(),
        group_by: group_by.to_string(),
        format: annotation_format_name(resolved).to_string(),
        bin_size,
    };
    kci::write_index(output, &records, &params)
}

fn cmd_count(
    args: &CountArgs,
    output: Option<&Path>,
    out_format: OutFormatArg,
    globals: &Globals,
) -> Result<()> {
    let params = count_params(args, None, globals)?;
    let run = run_count(&params)?;
    let samples: Vec<String> = params.inputs.iter().map(|i| i.name.clone()).collect();
    let counters: Vec<&Counter> = run.counters.iter().collect();
    let fractional = output_fractional(&params.filters, params.nonunique);
    match output {
        Some(path) => atomic_write(path, |buffer| {
            emit_native(
                buffer,
                out_format,
                &run.feature_ids,
                &samples,
                &counters,
                fractional,
            )
        })?,
        None => {
            let stdout = std::io::stdout();
            let mut lock = stdout.lock();
            emit_native(
                &mut lock,
                out_format,
                &run.feature_ids,
                &samples,
                &counters,
                fractional,
            )?;
            lock.flush()?;
        }
    }
    Ok(())
}

fn cmd_run(args: &CountArgs, out_dir: &Path, count: Option<&str>, globals: &Globals) -> Result<()> {
    let feature_type = match count {
        None => None,
        Some(families) => {
            let names: Vec<&str> = families
                .split(',')
                .map(str::trim)
                .filter(|family| !family.is_empty())
                .collect();
            if names.is_empty() {
                return Err(Error::Config(
                    "--count requires at least one feature family".to_string(),
                ));
            }
            if names.len() > 1 {
                return Err(Error::Unsupported(format!(
                    "--count lists {} feature families ({}): single-pass multi-feature \
                     quantification is deferred to Phase 5; run one count per family \
                     (see the documentation)",
                    names.len(),
                    names.join(",")
                )));
            }
            Some(names[0].to_string())
        }
    };
    let params = count_params(args, feature_type.as_deref(), globals)?;
    let started = Instant::now();
    let run = run_count(&params)?;
    let runtime = started.elapsed();
    fs::create_dir_all(out_dir)?;
    let samples: Vec<String> = params.inputs.iter().map(|i| i.name.clone()).collect();
    let counters: Vec<&Counter> = run.counters.iter().collect();
    let fractional = output_fractional(&params.filters, params.nonunique);

    let counts_path = out_dir.join("counts.tsv");
    atomic_write(&counts_path, |buffer| {
        emit_native(
            buffer,
            OutFormatArg::Tsv,
            &run.feature_ids,
            &samples,
            &counters,
            fractional,
        )
    })?;

    let stats = merged_stats(&run.counters);
    let meta = SummaryMeta {
        tool_version: VERSION.to_string(),
        inputs: params.inputs.iter().map(|i| i.path.clone()).collect(),
        annotation_fingerprint: run.fingerprint.clone(),
        profile: "native".to_string(),
        counting_unit: unit_name(params.unit).to_string(),
        total_records: stats.total_records,
        total_units: stats.total_units,
        assigned: stats.assigned,
        unassigned: stats.total_units.saturating_sub(stats.assigned),
        ambiguous: stats.ambiguous,
        multimapping: stats.multimapping,
        output_paths: vec![
            "counts.tsv".to_string(),
            "summary.json".to_string(),
            "pipeline_step.json".to_string(),
        ],
        runtime_ms: u64::try_from(runtime.as_millis()).unwrap_or(u64::MAX),
        // No allocator accounting exists, so peak memory is never invented.
        peak_memory_bytes: None,
        warnings: stats.warnings,
    };
    let summary_path = out_dir.join("summary.json");
    atomic_write(&summary_path, |buffer| write_summary_json(buffer, &meta))?;
    let step_path = out_dir.join("pipeline_step.json");
    atomic_write(&step_path, |buffer| {
        write_pipeline_step_json(
            buffer,
            "count",
            VERSION,
            "ok",
            &[
                "counts.tsv".to_string(),
                "summary.json".to_string(),
                "pipeline_step.json".to_string(),
            ],
        )
    })?;
    Ok(())
}

fn cmd_inspect(index: &Path) -> Result<()> {
    let bytes = fs::read(index)?;
    let text = kci::inspect(&bytes)?;
    println!("{text}");
    Ok(())
}

fn cmd_validate(annotation: Option<&Path>, index: Option<&Path>, bam: Option<&Path>) -> Result<()> {
    let mut failures: Vec<String> = Vec::new();
    if let Some(path) = annotation
        && let Err(error) = validate_annotation(path)
    {
        failures.push(format!("annotation `{}`: {error}", path.display()));
    }
    if let Some(path) = index
        && let Err(error) = validate_kci(path)
    {
        failures.push(format!("index `{}`: {error}", path.display()));
    }
    if let Some(path) = bam
        && let Err(error) = validate_bam(path)
    {
        failures.push(format!("alignment `{}`: {error}", path.display()));
    }
    if failures.is_empty() {
        Ok(())
    } else {
        Err(Error::Format(failures.join("; ")))
    }
}

fn validate_annotation(path: &Path) -> Result<()> {
    let format = AnnotationFormat::detect(path)?;
    annotation::parse(path, format, "exon", "gene_id", None)?;
    Ok(())
}

fn validate_kci(path: &Path) -> Result<()> {
    let bytes = fs::read(path)?;
    let report = kci::validate(&bytes)?;
    if report.all_crc_ok && report.fingerprints_match && report.issues.is_empty() {
        return Ok(());
    }
    Err(Error::Corrupt(format!(
        "KCI validation failed: {}",
        if report.issues.is_empty() {
            "CRC or fingerprint mismatch".to_string()
        } else {
            report.issues.join("; ")
        }
    )))
}

fn validate_bam(path: &Path) -> Result<()> {
    let mut reader = Reader::open(Some(path), None, false)?;
    let mut scratch = Vec::new();
    while reader.next_record(&mut scratch)?.is_some() {}
    Ok(())
}

/// Scans one alignment input for paired-end records (flag 0x1). Used by
/// the `featurecounts` subcommand to mirror featureCounts 2.1.1's
/// paired-end/single-end library mismatch errors; the whole file is read
/// because a paired record may appear anywhere in the input.
fn library_has_paired_records(path: &str) -> Result<bool> {
    let mut reader = Reader::open(Some(Path::new(path)), None, true)?;
    let mut scratch = Vec::new();
    while let Some(record) = reader.next_record(&mut scratch)? {
        if SamFlags(record.flag).paired() {
            return Ok(true);
        }
    }
    Ok(false)
}

fn cmd_benchmark(records: u64, globals: &Globals) -> Result<()> {
    // Synthetic single-end reads over synthetic genes; no external dataset.
    let sam = synthetic_sam(records);
    let annotation = synthetic_annotation();
    let index = Arc::new(FeatureIndex::build(&annotation)?);
    let n_features = index.n_features();
    let config = Arc::new(CountingConfig {
        unit: CountingUnit::Fragment,
        ..CountingConfig::default()
    });
    let params = CountParams {
        inputs: Vec::new(),
        annotation: None,
        index: None,
        alias_map: None,
        annotation_format: None,
        feature_type: String::new(),
        group_by: String::new(),
        alignment_format: None,
        unit: config.unit,
        mode: config.mode,
        strandedness: config.strandedness,
        nonunique: config.nonunique,
        order: InputOrder::Name,
        filters: config.filters.clone(),
        htseq_accounting: false,
        seed: globals.seed,
        threads: effective_threads(globals.threads),
        memory_limit: globals.memory_limit,
        tmp_dir: globals.tmp_dir.clone(),
        quiet: globals.quiet,
        verbose: globals.verbose,
    };
    let reader = Reader::from_stream(ReaderKind::Sam, Box::new(std::io::Cursor::new(sam)))?;
    let header = reader.header.clone();
    let started = Instant::now();
    let counter = count_reader(reader, header, &params, &index, &config, n_features)?;
    let elapsed = started.elapsed();
    let per_second = if elapsed.as_secs_f64() > 0.0 {
        records as f64 / elapsed.as_secs_f64()
    } else {
        0.0
    };
    println!("records\t{records}");
    println!("wall_seconds\t{:.3}", elapsed.as_secs_f64());
    println!("records/sec\t{per_second:.1}");
    println!("assigned\t{}", counter.stats.assigned);
    println!("SYNTHETIC — no external dataset, no comparative speedup claim");
    Ok(())
}

/// Generates `records` deterministic single-end SAM reads spread across
/// the synthetic gene loci of [`synthetic_annotation`].
fn synthetic_sam(records: u64) -> Vec<u8> {
    let mut text = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000000\n");
    for i in 0..records {
        // Prime stride: a deterministic spread where roughly 30% of the
        // reads land inside a gene and the rest are no-feature.
        let pos = 1 + (i.wrapping_mul(7_919) % 900_000);
        text.push_str(&format!(
            "r{i}\t0\tchr1\t{pos}\t30\t50M\t*\t0\t0\tACGT\tIIII\tNH:i:1\n"
        ));
    }
    text.into_bytes()
}

/// 900 synthetic 300 bp genes on one chromosome, 1000 bp apart.
fn synthetic_annotation() -> Vec<FeatureRecord> {
    (0..900)
        .map(|i| FeatureRecord {
            group_id: format!("gene{i}"),
            chr: "chr1".to_string(),
            start: i * 1000,
            end: i * 1000 + 300,
            strand: crate::interval::Strand::Forward,
            feature_type: "exon".to_string(),
            attrs: Default::default(),
            blocks: vec![Interval::new(i * 1000, i * 1000 + 300).expect("interval")],
            parents: Vec::new(),
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn cmd_htseq(
    format: Option<&str>,
    order: &str,
    stranded: &str,
    mode: &str,
    minaqual: u8,
    feature_type: &str,
    idattr: &str,
    nonunique: NonUniqueArg,
    quiet: bool,
    counts_output: Option<&Path>,
    positional: &[String],
    globals: &Globals,
) -> Result<()> {
    if positional.len() < 2 {
        return Err(Error::Config(
            "htseq requires at least one alignment file followed by the annotation \
             as the last argument"
                .to_string(),
        ));
    }
    let alignment_format = match format.map(str::to_ascii_lowercase) {
        None => None,
        Some(kind) if kind == "sam" || kind == "bam" => Some(kind),
        Some(other) => {
            return Err(Error::Config(format!(
                "invalid -f format `{other}`: expected sam or bam"
            )));
        }
    };
    let order = match order {
        "name" => InputOrder::Name,
        "pos" => InputOrder::Pos,
        other => {
            return Err(Error::Config(format!(
                "invalid -r order `{other}`: expected name or pos"
            )));
        }
    };
    let strandedness = htseq_stranded(stranded)?;
    let mode = htseq_mode(mode)?;
    // Grouping is by QNAME in the pipeline, so single-end reads and pairs
    // both form exactly one counting unit per QNAME group; the unit field
    // records the HTSeq contract without changing that behavior.
    let mut config = htseq_config(false);
    config.filters.min_mapq = minaqual;
    config.nonunique = nonunique_from_arg(nonunique);
    let mut alignments = positional.to_vec();
    let annotation_path = alignments.pop().expect("length checked above");
    let params = CountParams {
        inputs: alignments
            .iter()
            .map(|path| CountInput {
                path: path.clone(),
                name: path.clone(),
            })
            .collect(),
        annotation: Some(PathBuf::from(&annotation_path)),
        index: None,
        alias_map: None,
        annotation_format: None,
        feature_type: feature_type.to_string(),
        group_by: idattr.to_string(),
        alignment_format,
        unit: config.unit,
        mode,
        strandedness,
        nonunique: config.nonunique,
        order,
        filters: config.filters,
        htseq_accounting: true,
        seed: globals.seed,
        threads: effective_threads(globals.threads),
        memory_limit: globals.memory_limit,
        tmp_dir: globals.tmp_dir.clone(),
        quiet,
        verbose: globals.verbose,
    };
    let run = run_count(&params)?;
    let counters: Vec<&Counter> = run.counters.iter().collect();
    let feature_ids = &run.feature_ids;
    let fractional = output_fractional(&params.filters, params.nonunique);
    match counts_output {
        Some(path) => atomic_write(path, |buffer| {
            if counters.len() == 1 {
                write_htseq(buffer, feature_ids, counters[0], fractional)
            } else {
                write_htseq_multi(buffer, feature_ids, &counters, fractional)
            }
        }),
        None => {
            let stdout = std::io::stdout();
            let mut lock = stdout.lock();
            if counters.len() == 1 {
                write_htseq(&mut lock, feature_ids, counters[0], fractional)?;
            } else {
                write_htseq_multi(&mut lock, feature_ids, &counters, fractional)?;
            }
            lock.flush()?;
            Ok(())
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn cmd_featurecounts(
    threads: Option<usize>,
    paired: bool,
    count_read_pairs: bool,
    stranded: i32,
    feature_type: &str,
    group_by: &str,
    annotation: &Path,
    output: &Path,
    assign_all: bool,
    fractional: bool,
    primary: bool,
    bams: &[String],
    globals: &Globals,
) -> Result<()> {
    if bams.is_empty() {
        return Err(Error::Config(
            "featurecounts requires at least one alignment file".to_string(),
        ));
    }
    let config = featurecounts_config(
        paired,
        stranded,
        count_read_pairs,
        assign_all,
        fractional,
        primary,
    )?;
    // featureCounts 2.1.1 library checks (executed reference): paired-end
    // records given without `-p` fail with "Paired-end reads were detected
    // in single-end read library", and `--countReadPairs` on a library
    // without paired records fails with "No paired-end reads were detected
    // in paired-end read library". `-p` alone on single-end input is
    // accepted. stdin (`-`) cannot be pre-scanned without consuming it, so
    // it is exempt here.
    for bam in bams {
        if bam == "-" {
            continue;
        }
        let paired_records = library_has_paired_records(bam)?;
        if paired_records && !paired {
            return Err(Error::Config(format!(
                "`{bam}`: paired-end reads were detected in a single-end read library; \
                 pass -p to count paired-end input (featureCounts 2.1.1 behavior)"
            )));
        }
        if paired && count_read_pairs && !paired_records {
            return Err(Error::Config(format!(
                "`{bam}`: no paired-end reads were detected in a paired-end read library; \
                 drop --countReadPairs or check the input"
            )));
        }
    }
    // featureCounts 2.1.1: `-p` alone counts READS — every alignment
    // record is its own unit — and only `-p --countReadPairs` groups a
    // pair into one fragment. The pipeline groups by QNAME for the Read
    // unit, so read-level counting maps to the internal Alignment unit
    // (which splits every record); the native `--unit read` contract is
    // unaffected.
    let unit = match config.unit {
        CountingUnit::Read => CountingUnit::Alignment,
        other => other,
    };
    let params = CountParams {
        inputs: bams
            .iter()
            .map(|path| CountInput {
                path: path.clone(),
                name: path.clone(),
            })
            .collect(),
        annotation: Some(annotation.to_path_buf()),
        index: None,
        alias_map: None,
        annotation_format: None,
        feature_type: feature_type.to_string(),
        group_by: group_by.to_string(),
        alignment_format: None,
        unit,
        mode: config.mode,
        strandedness: config.strandedness,
        nonunique: config.nonunique,
        // featureCounts 2.1.1 Users Guide: location-sorted paired-end
        // input is automatically re-ordered so mates sit next to each
        // other before counting; one read pair is ONE fragment. External
        // QNAME-hash partitioning groups mates regardless of the input
        // order (extra read/write pass over temporary intermediates).
        // Single-end and `-p`-alone counting split every record anyway,
        // so the grouping choice does not change their counts.
        order: InputOrder::Unsorted,
        filters: config.filters.clone(),
        htseq_accounting: false,
        seed: globals.seed,
        threads: threads.unwrap_or_else(|| effective_threads(globals.threads)),
        memory_limit: globals.memory_limit,
        tmp_dir: globals.tmp_dir.clone(),
        quiet: globals.quiet,
        verbose: globals.verbose,
    };
    let run = run_count(&params)?;
    let rows = build_featurecounts_rows(&run.index, &run.records)?;
    let sample_names: Vec<String> = params.inputs.iter().map(|i| i.name.clone()).collect();
    let counters: Vec<&Counter> = run.counters.iter().collect();
    let stats: Vec<&Stats> = run.counters.iter().map(|c| &c.stats).collect();
    let program = format!(
        "kira-count.v{VERSION}; {}",
        std::env::args().skip(1).collect::<Vec<_>>().join(" ")
    );
    atomic_write(output, |buffer| {
        write_featurecounts(
            buffer,
            &rows,
            &sample_names,
            &counters,
            fractional,
            &program,
        )
    })?;
    let summary_path = PathBuf::from(format!("{}.summary", output.display()));
    atomic_write(&summary_path, |buffer| {
        write_featurecounts_summary(buffer, &sample_names, &stats)
    })
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// Builds [`CountParams`] from the shared counting flags; `feature_type`
/// overrides `--feature` when the caller resolved it (e.g. `run --count`).
fn count_params(
    args: &CountArgs,
    feature_type: Option<&str>,
    globals: &Globals,
) -> Result<CountParams> {
    if let Some(fraction) = args.frac_overlap
        && !(0.0..=1.0).contains(&fraction)
    {
        return Err(Error::Config(format!(
            "--frac-overlap must be within 0.0..=1.0, got {fraction}"
        )));
    }
    let filters = Filters {
        min_mapq: args.min_mapq,
        min_overlap_bases: args.min_overlap,
        min_read_overlap_fraction: args.frac_overlap.unwrap_or(0.0),
        min_feature_overlap_fraction: args.frac_overlap.unwrap_or(0.0),
        largest_overlap: args.largest_overlap,
        assign_to_all: args.assign_all,
        fractional: args.fractional,
        skip_secondary: args.skip_secondary,
        skip_supplementary: args.skip_supplementary,
        skip_duplicate: args.skip_duplicate,
        skip_qc_fail: args.skip_qc_fail,
        require_proper_pair: args.require_proper_pair,
        skip_unmapped_mate: args.skip_unmapped_mate,
        primary_only: args.primary_only,
        min_fragment_len: args.min_fragment_len,
        max_fragment_len: args.max_fragment_len,
    };
    Ok(CountParams {
        inputs: args
            .bams
            .iter()
            .map(|path| CountInput {
                path: path.clone(),
                name: path.clone(),
            })
            .collect(),
        annotation: args.annotation.clone(),
        index: args.index.clone(),
        alias_map: args.alias_map.clone(),
        annotation_format: args.format.clone(),
        feature_type: feature_type
            .map(str::to_string)
            .unwrap_or_else(|| args.feature_type.clone()),
        group_by: args.group_by.clone(),
        alignment_format: None,
        unit: unit_from_arg(args.unit),
        mode: mode_from_arg(args.mode),
        strandedness: strandedness_from_arg(args.stranded),
        nonunique: nonunique_from_arg(args.nonunique),
        order: order_from_arg(args.order),
        filters,
        htseq_accounting: false,
        seed: globals.seed,
        threads: effective_threads(globals.threads),
        memory_limit: globals.memory_limit,
        tmp_dir: globals.tmp_dir.clone(),
        quiet: globals.quiet,
        verbose: globals.verbose,
    })
}

fn effective_threads(threads: Option<usize>) -> usize {
    threads.unwrap_or_else(|| {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    })
}

/// Whether a fractional threshold is unusable (NaN or outside 0..=1).
fn fraction_out_of_range(fraction: f64) -> bool {
    fraction.is_nan() || !(0.0..=1.0).contains(&fraction)
}

fn unit_from_arg(unit: UnitArg) -> CountingUnit {
    match unit {
        UnitArg::Alignment => CountingUnit::Alignment,
        UnitArg::Read => CountingUnit::Read,
        UnitArg::Fragment => CountingUnit::Fragment,
    }
}

fn strandedness_from_arg(stranded: StrandedArg) -> Strandedness {
    match stranded {
        StrandedArg::Unstranded => Strandedness::Unstranded,
        StrandedArg::Forward => Strandedness::Forward,
        StrandedArg::Reverse => Strandedness::Reverse,
    }
}

fn mode_from_arg(mode: ModeArg) -> OverlapMode {
    match mode {
        ModeArg::Union => OverlapMode::Union,
        ModeArg::IntersectionStrict => OverlapMode::IntersectionStrict,
        ModeArg::IntersectionNonempty => OverlapMode::IntersectionNonempty,
    }
}

fn nonunique_from_arg(nonunique: NonUniqueArg) -> NonUnique {
    match nonunique {
        NonUniqueArg::None => NonUnique::None,
        NonUniqueArg::All => NonUnique::All,
        NonUniqueArg::Fraction => NonUnique::Fraction,
        NonUniqueArg::Random => NonUnique::Random,
    }
}

/// Output shows fractional weights when explicitly requested
/// (`--fractional`/`--fraction`) or when `--nonunique fraction` produced
/// fractional contributions, and the fractional vector must reach the
/// writers, not only the integer one. Weights (verified against a live
/// HTSeq 2.0.5 run): HTSeq `--nonunique fraction` gives `1/n` per distinct
/// feature without dividing by NH; the featureCounts `--fraction` filter
/// (`filters.fractional`) keeps `1/(n*nh)`.
fn output_fractional(filters: &Filters, nonunique: NonUnique) -> bool {
    filters.fractional || nonunique == NonUnique::Fraction
}

fn order_from_arg(order: OrderArg) -> InputOrder {
    match order {
        OrderArg::Name => InputOrder::Name,
        OrderArg::Pos => InputOrder::Pos,
        OrderArg::Unsorted => InputOrder::Unsorted,
    }
}

fn unit_name(unit: CountingUnit) -> &'static str {
    match unit {
        CountingUnit::Alignment => "alignment",
        CountingUnit::Read => "read",
        CountingUnit::Fragment => "fragment",
    }
}

fn annotation_format_name(format: AnnotationFormat) -> &'static str {
    match format {
        AnnotationFormat::Gtf => "gtf",
        AnnotationFormat::Gff3 => "gff3",
        AnnotationFormat::Bed3 => "bed3",
        AnnotationFormat::Bed6 => "bed",
        AnnotationFormat::Bed12 => "bed12",
        AnnotationFormat::Saf => "saf",
    }
}

fn parse_annotation_format(name: &str) -> Result<AnnotationFormat> {
    match name.to_ascii_lowercase().as_str() {
        "gtf" => Ok(AnnotationFormat::Gtf),
        "gff3" | "gff" => Ok(AnnotationFormat::Gff3),
        "bed" => Ok(AnnotationFormat::Bed6),
        "bed3" => Ok(AnnotationFormat::Bed3),
        "bed12" => Ok(AnnotationFormat::Bed12),
        "saf" => Ok(AnnotationFormat::Saf),
        other => Err(Error::Config(format!(
            "unknown annotation format `{other}`: expected gtf, gff3, bed, bed3, bed12 or saf"
        ))),
    }
}

/// Parses `--memory-limit` values such as `2G`, `2GB`, `512M`, `1T`,
/// `65536K` or a plain byte count.
fn parse_memory_limit(text: &str) -> Result<u64> {
    let lower = text.trim().to_ascii_lowercase();
    let lower = match lower.strip_suffix('b') {
        Some(rest) if rest.ends_with(['k', 'm', 'g', 't']) => rest,
        _ => lower.as_str(),
    };
    let (number, multiplier) = if let Some(rest) = lower.strip_suffix('t') {
        (rest, 1u64 << 40)
    } else if let Some(rest) = lower.strip_suffix('g') {
        (rest, 1u64 << 30)
    } else if let Some(rest) = lower.strip_suffix('m') {
        (rest, 1u64 << 20)
    } else if let Some(rest) = lower.strip_suffix('k') {
        (rest, 1u64 << 10)
    } else {
        (lower, 1u64)
    };
    let value: u64 = number.trim().parse().map_err(|_| {
        Error::Config(format!(
            "invalid --memory-limit `{text}`: expected e.g. 2G, 512M, 65536K or a byte count"
        ))
    })?;
    value.checked_mul(multiplier).ok_or_else(|| {
        Error::Config(format!(
            "--memory-limit `{text}` overflows a u64 byte count"
        ))
    })
}

/// FNV-1a 64 over the file bytes, read in chunks.
fn file_fingerprint(path: &Path) -> Result<String> {
    use std::io::Read as _;
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    let mut file = fs::File::open(path)?;
    let mut buffer = [0u8; 65_536];
    loop {
        let read = file.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        for &byte in &buffer[..read] {
            hash ^= u64::from(byte);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    Ok(format!("{hash:016x}"))
}

/// Sums the per-input stats; warnings are sorted and deduplicated so the
/// summary stays deterministic across thread counts.
fn merged_stats(counters: &[Counter]) -> Stats {
    let mut stats = Stats::default();
    for counter in counters {
        stats.merge(&counter.stats);
    }
    stats.warnings.sort();
    stats.warnings.dedup();
    stats
}

/// Writes one native table in the requested format. Single-input tables
/// keep the headerless `id\tcount` native layout (and support mtx);
/// multi-input tables carry a `feature\t<sample>...` header row.
fn emit_native(
    w: &mut dyn Write,
    format: OutFormatArg,
    feature_ids: &[String],
    sample_names: &[String],
    counters: &[&Counter],
    fractional: bool,
) -> Result<()> {
    let body = |w: &mut dyn Write| -> Result<()> {
        match format {
            OutFormatArg::Mtx | OutFormatArg::MtxGz => {
                if sample_names.len() > 1 {
                    return Err(Error::Unsupported(
                        "mtx output is not supported for multiple inputs; use tsv or csv"
                            .to_string(),
                    ));
                }
                write_mtx(w, feature_ids, sample_names, counters[0], fractional)
            }
            OutFormatArg::Tsv | OutFormatArg::TsvGz => {
                if sample_names.len() == 1 {
                    write_native(w, feature_ids, counters[0], TableFormat::Tsv, fractional)
                } else {
                    write_native_multi(
                        w,
                        feature_ids,
                        sample_names,
                        counters,
                        TableFormat::Tsv,
                        fractional,
                    )
                }
            }
            OutFormatArg::Csv => {
                if sample_names.len() == 1 {
                    write_native(w, feature_ids, counters[0], TableFormat::Csv, fractional)
                } else {
                    write_native_multi(
                        w,
                        feature_ids,
                        sample_names,
                        counters,
                        TableFormat::Csv,
                        fractional,
                    )
                }
            }
        }
    };
    match format {
        OutFormatArg::TsvGz | OutFormatArg::MtxGz => {
            let mut encoder = flate2::write::GzEncoder::new(w, Compression::default());
            let result = body(&mut encoder);
            let inner = encoder.finish()?;
            result?;
            inner.flush()?;
            Ok(())
        }
        _ => body(w),
    }
}

fn progress(params: &CountParams, message: String) {
    if !params.quiet {
        eprintln!("kira-count: {message}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn memory_limit_parser() {
        assert_eq!(parse_memory_limit("2G").expect("2G"), 2 * (1 << 30));
        assert_eq!(parse_memory_limit("512m").expect("512m"), 512 * (1 << 20));
        assert_eq!(parse_memory_limit("2GB").expect("2GB"), 2 * (1 << 30));
        assert_eq!(parse_memory_limit("65536K").expect("65536K"), 1 << 26);
        assert_eq!(parse_memory_limit("4096").expect("bytes"), 4096);
        assert_eq!(parse_memory_limit(" 1T ").expect("1T"), 1u64 << 40);
        assert!(parse_memory_limit("2X").is_err());
        assert!(parse_memory_limit("big").is_err());
        assert!(parse_memory_limit("9999999999999T").is_err());
    }
}
