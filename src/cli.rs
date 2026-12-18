//! Command-line argument parsing, command dispatch and output formatting.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::Compression;

use crate::VERSION;
use crate::aggregate::Counter;
use crate::alignment::{Reader, ReaderKind, SamFlags};
use crate::annotation::{self, AliasMap, AnnotationFormat, FeatureRecord};
use crate::compatibility::{featurecounts_config, htseq_config, htseq_mode, htseq_stranded};
use crate::counting::{
    CountingConfig, CountingUnit, DiscordantPolicy, FeatureAssignmentPolicy, Filters,
    MissingNhPolicy, MultimappingPolicy, NonUnique, RecordPolicy, Stats, Strandedness,
};
use crate::error::{Error, Result};
use crate::index::FeatureIndex;
use crate::interval::{Interval, OverlapMode};
use crate::kci::{self, BuildParams};
use crate::output::{
    RUN_OUTPUTS, SummaryMeta, TableFormat, atomic_write, build_featurecounts_rows, publish_run,
    write_featurecounts, write_featurecounts_summary, write_htseq, write_htseq_multi, write_mtx,
    write_native, write_native_multi,
};
use crate::pairing::InputOrder;
use crate::pipeline::{annotation_format_name, count_reader, parse_annotation_format};

pub use crate::pipeline::{CountInput, CountParams, CountRun, run_count};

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
    /// Grouping budget, e.g. 2G (per spill partition or name validation set)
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
        /// Chromosome-name alias table (`from<TAB>to` per line); the
        /// resolved names are baked into the index
        #[arg(long, value_name = "PATH")]
        alias_map: Option<PathBuf>,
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
    #[arg(long = "feature", visible_alias = "feature-type", value_name = "TYPE")]
    feature_type: Option<String>,
    /// Grouping attribute
    #[arg(long = "group-by", value_name = "ATTR")]
    group_by: Option<String>,
    /// Annotation format (gtf, gff3, bed, bed3, bed12, saf); detected from the file name when omitted
    #[arg(long, value_name = "FORMAT")]
    format: Option<String>,
    /// Chromosome-name alias table (`from<TAB>to` per line)
    #[arg(long = "alias-map", value_name = "PATH", conflicts_with = "index")]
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
    /// Policy for multiple alignment loci, independent of feature assignment.
    #[arg(long, value_enum)]
    multimapping: Option<MultimappingPolicy>,
    /// Policy for one locus overlapping several features.
    #[arg(long, value_enum)]
    assignment: Option<FeatureAssignmentPolicy>,
    /// Policy for an alignment with no NH tag.
    #[arg(long, value_enum, default_value_t = MissingNhPolicy::Include)]
    missing_nh: MissingNhPolicy,
    /// Secondary alignment policy (overrides --skip-secondary).
    #[arg(long, value_enum)]
    secondary: Option<RecordPolicy>,
    /// Supplementary alignment policy (overrides --skip-supplementary).
    #[arg(long, value_enum)]
    supplementary: Option<RecordPolicy>,
    /// Grouping order of the alignment input
    #[arg(long, value_enum, default_value_t = OrderArg::Unsorted)]
    order: OrderArg,
    /// Minimum MAPQ (unavailable MAPQ 255 passes)
    #[arg(long = "min-mapq", value_name = "Q", default_value_t = 0)]
    min_mapq: u8,
    /// Minimum read-feature overlap in bases
    #[arg(long = "min-overlap", value_name = "N", default_value_t = 0)]
    min_overlap: u64,
    /// Minimum fraction of query bases overlapping the feature
    #[arg(long = "frac-overlap", value_name = "F")]
    frac_overlap: Option<f64>,
    /// Minimum fraction of the feature covered by aligned query bases.
    #[arg(long = "frac-overlap-feature", value_name = "F")]
    frac_overlap_feature: Option<f64>,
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
    /// Policy for paired records mapped to different references.
    #[arg(long, value_enum, default_value_t = DiscordantPolicy::Include)]
    discordant: DiscordantPolicy,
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
            alias_map,
        } => cmd_index(
            &annotation,
            &output,
            &feature_type,
            &group_by,
            format.as_deref(),
            bin_size,
            alias_map.as_deref(),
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
    alias_map: Option<&Path>,
) -> Result<()> {
    let resolved = match format {
        Some(name) => parse_annotation_format(name)?,
        None => AnnotationFormat::detect(annotation)?,
    };
    // Aliases are resolved once at build time and baked into the stored
    // chromosome names; `count --index` needs no alias table (and one is
    // rejected there via the --alias-map/--index conflict).
    let alias = alias_map.map(AliasMap::from_file).transpose()?;
    let records = annotation::parse(annotation, resolved, feature_type, group_by, alias.as_ref())?;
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
    let samples: Vec<String> = params.inputs.iter().map(|i| i.name.clone()).collect();
    let counters: Vec<&Counter> = run.counters.iter().collect();
    let fractional = output_fractional(&params.filters, params.nonunique);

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
        filtered: stats.filtered,
        missing_nh: stats.missing_nh,
        assigned_weight: run.counters.iter().map(Counter::total_assigned).sum(),
        rounding_loss_upper_bound: stats.rounding_loss_upper_bound,
        output_paths: RUN_OUTPUTS.map(String::from).into(),
        runtime_ms: u64::try_from(runtime.as_millis()).unwrap_or(u64::MAX),
        // No allocator accounting exists, so peak memory is never invented.
        peak_memory_bytes: None,
        warnings: stats.warnings,
    };
    publish_run(out_dir, &meta, |buffer| {
        emit_native(
            buffer,
            OutFormatArg::Tsv,
            &run.feature_ids,
            &samples,
            &counters,
            fractional,
        )
    })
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
    let index = FeatureIndex::build(&annotation)?;
    let config = CountingConfig {
        unit: CountingUnit::Fragment,
        ..CountingConfig::default()
    };
    let params = CountParams {
        inputs: Vec::new(),
        annotation: None,
        index: None,
        alias_map: None,
        annotation_format: None,
        feature_type: String::new(),
        feature_type_explicit: false,
        group_by: String::new(),
        group_by_explicit: false,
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
    let started = Instant::now();
    let counter = count_reader(reader, &params, &index, &config, params.order)?;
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
        feature_type_explicit: false,
        group_by: idattr.to_string(),
        group_by_explicit: false,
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
        feature_type_explicit: false,
        group_by: group_by.to_string(),
        group_by_explicit: false,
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
        // Single-end and `-p`-alone alignment units bypass grouping.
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
        min_feature_overlap_fraction: args.frac_overlap_feature.unwrap_or(0.0),
        largest_overlap: args.largest_overlap,
        assign_to_all: args.assign_all,
        fractional: args.fractional,
        multimapping_policy: args.multimapping,
        assignment_policy: args.assignment,
        missing_nh: args.missing_nh,
        skip_secondary: args
            .secondary
            .map_or(args.skip_secondary, |policy| policy == RecordPolicy::Ignore),
        skip_supplementary: args.supplementary.map_or(
            args.skip_supplementary || args.multimapping == Some(MultimappingPolicy::Loci),
            |policy| policy == RecordPolicy::Ignore,
        ),
        skip_duplicate: args.skip_duplicate,
        skip_qc_fail: args.skip_qc_fail,
        require_proper_pair: args.require_proper_pair,
        discordant: args.discordant,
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
            .or_else(|| args.feature_type.clone())
            .unwrap_or_else(|| "exon".to_string()),
        feature_type_explicit: feature_type.is_some() || args.feature_type.is_some(),
        group_by: args
            .group_by
            .clone()
            .unwrap_or_else(|| "gene_id".to_string()),
        group_by_explicit: args.group_by.is_some(),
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
    filters.fractional
        || nonunique == NonUnique::Fraction
        || filters.assignment_policy == Some(FeatureAssignmentPolicy::Fractional)
        || matches!(
            filters.multimapping_policy,
            Some(MultimappingPolicy::Fractional | MultimappingPolicy::Loci)
        )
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
