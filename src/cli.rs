//! Command-line argument parsing, command dispatch and output formatting.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::Compression;

use crate::VERSION;
use crate::aggregate::Counter;
use crate::alignment::{LibraryCheck, Reader, ReaderKind};
use crate::annotation::{
    self, AliasMap, AnnotationFormat, AnnotationLoadOptions, FeatureRecord, GroupValuePolicy,
    ReferenceVerification,
};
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
    RUN_OUTPUTS, SummaryMeta, TableFormat, atomic_write, build_featurecounts_rows,
    publish_featurecounts, publish_run, write_bulk_bundle, write_featurecounts,
    write_featurecounts_summary, write_htseq, write_htseq_multi, write_mtx_multi, write_native,
    write_native_multi,
};
use crate::pairing::InputOrder;
use crate::pipeline::{
    CountOptions, GroupValueRequirement, ReferenceCheckOptions, ReferenceCoverage,
    annotation_format_name, count_reader, parse_annotation_format,
    run_count_with_group_requirement, run_count_with_options,
};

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
    /// Working budget for reference and KCI tables, collation, counters and queued batches, e.g. 2G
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
        /// Annotation file (GTF, GFF3, BED, SAF, or KREF with the kref Cargo feature)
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
        /// Policy for repeated grouping attributes in GTF and KREF
        #[arg(long, value_enum, default_value_t = GroupValuePolicy::Strict)]
        group_values: GroupValuePolicy,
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
        /// Read the header and section directory only, without checksumming payloads.
        #[arg(long)]
        header_only: bool,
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
        /// Control scoring of secondary alignments.
        #[arg(long = "secondary-alignments", value_enum, default_value_t = RecordPolicy::Ignore)]
        secondary_alignments: RecordPolicy,
        /// Control scoring of supplementary alignments.
        #[arg(long = "supplementary-alignments", value_enum, default_value_t = RecordPolicy::Ignore)]
        supplementary_alignments: RecordPolicy,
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
        #[command(flatten)]
        options: FeaturecountsOptions,
        /// Alignment files (SAM or BAM), one output column each
        #[arg(value_name = "ALIGNMENT...")]
        bams: Vec<String>,
    },
}

/// Additional featureCounts assignment options.
#[derive(Args, Debug)]
struct FeaturecountsOptions {
    /// Reject unpaired records in a mixed paired-end library.
    #[arg(long, requires = "paired")]
    exclude_unpaired: bool,
    /// Include all reported alignment loci.
    #[arg(short = 'M')]
    multimapping: bool,
    /// Minimum mapping quality (at least one mate in fragment mode).
    #[arg(short = 'Q', default_value_t = 0)]
    min_mapq: u8,
    /// Require both fragment ends mapped.
    #[arg(short = 'B')]
    both_ends: bool,
    /// Exclude chimeric fragments.
    #[arg(short = 'C')]
    exclude_chimeric: bool,
    /// Enforce fragment length limits.
    #[arg(short = 'P')]
    check_length: bool,
    /// Minimum fragment length.
    #[arg(short = 'd', default_value_t = 50)]
    min_fragment_len: u64,
    /// Maximum fragment length.
    #[arg(short = 'D', default_value_t = 600)]
    max_fragment_len: u64,
    /// Exclude duplicate reads or fragments.
    #[arg(long = "ignoreDup")]
    ignore_dup: bool,
    /// Assign to the feature with largest overlap.
    #[arg(long = "largestOverlap")]
    largest_overlap: bool,
    /// Minimum fraction of query bases overlapping the feature.
    #[arg(long = "fracOverlap", default_value_t = 0.0)]
    frac_overlap: f64,
    /// Minimum fraction of feature bases covered by alignments.
    #[arg(long = "fracOverlapFeature", default_value_t = 0.0)]
    frac_overlap_feature: f64,
}

/// Counting options shared by `count` and `run`.
#[derive(Args, Debug)]
struct CountArgs {
    /// Require matching lengths and M5 for the shared KREF or KCI reference dictionary.
    #[arg(long)]
    strict_reference: bool,
    /// Select verification of the KREF dictionary, selected sequence payload, or full semantics.
    #[arg(long, value_enum, default_value = "dictionary")]
    reference_verification: ReferenceVerification,
    /// Require shared, selected, complete, or ordered dictionary coverage.
    #[arg(long, value_enum, default_value = "shared")]
    reference_coverage: ReferenceCoverage,
    /// Alignment input (SAM, BAM or CRAM); repeatable; `-` reads SAM/BAM stdin
    #[arg(long = "bam", value_name = "PATH")]
    bams: Vec<String>,
    /// Reference FASTA for CRAM input.
    #[arg(long, value_name = "FASTA")]
    reference: Option<PathBuf>,
    /// Region of indexed BAM (1-based inclusive; requires --unit alignment).
    #[arg(long, value_name = "REGION")]
    region: Option<String>,
    /// Annotation file (alternative to --index)
    #[arg(long, value_name = "PATH")]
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
    /// Policy for repeated grouping attributes in GTF and KREF
    #[arg(long, value_enum)]
    group_values: Option<GroupValuePolicy>,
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
    /// Policy for multiple alignment loci, independent of feature assignment.
    #[arg(long, value_enum)]
    multimapping: Option<MultimappingPolicy>,
    /// Policy for one locus overlapping several features.
    #[arg(long, value_enum)]
    assignment: Option<FeatureAssignmentPolicy>,
    /// Policy for an alignment with no NH tag.
    #[arg(long, value_enum, default_value_t = MissingNhPolicy::Detect)]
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
    /// Compressed matrix with feature/sample axes and metadata in a directory.
    MtxBundle,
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
            group_values,
            format,
            bin_size,
            alias_map,
        } => cmd_index(
            &annotation,
            &output,
            &feature_type,
            (&group_by, group_values),
            format.as_deref(),
            (bin_size, alias_map.as_deref()),
            &globals,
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
        Command::Inspect { index, header_only } => cmd_inspect(&index, header_only, &globals),
        Command::Validate {
            annotation,
            index,
            bam,
        } => cmd_validate(
            annotation.as_deref(),
            index.as_deref(),
            bam.as_deref(),
            &globals,
        ),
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
            secondary_alignments,
            supplementary_alignments,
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
            secondary_alignments,
            supplementary_alignments,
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
            options,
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
            &options,
            &bams,
            &globals,
        ),
    }
}

fn cmd_index(
    annotation: &Path,
    output: &Path,
    feature_type: &str,
    (group_by, group_values): (&str, GroupValuePolicy),
    format: Option<&str>,
    (bin_size, alias_map): (u32, Option<&Path>),
    globals: &Globals,
) -> Result<()> {
    let resolved = match format {
        Some(name) => parse_annotation_format(name)?,
        None => AnnotationFormat::detect(annotation)?,
    };
    // Aliases are resolved once at build time and baked into the stored
    // chromosome names; `count --index` needs no alias table (and one is
    // rejected there via the --alias-map/--index conflict).
    let alias = alias_map.map(AliasMap::from_file).transpose()?;
    let annotation::ParsedAnnotation {
        records,
        dictionary,
        reference_order,
    } = annotation::parse_for_index(
        annotation,
        resolved,
        feature_type,
        group_by,
        alias.as_ref(),
        group_values,
        AnnotationLoadOptions::new(
            ReferenceVerification::Dictionary,
            usize::try_from(globals.memory_limit).unwrap_or(usize::MAX),
            globals.tmp_dir.as_deref(),
        ),
    )?;
    let params = BuildParams {
        feature_type: feature_type.to_string(),
        group_by: group_by.to_string(),
        format: annotation_format_name(resolved).to_string(),
        bin_size,
    };
    let provenance = kci::BuildProvenance {
        group_values: group_values.name(),
        source_fingerprint: crate::pipeline::file_fingerprint(annotation)?,
        aliases: alias.map(AliasMap::into_map).unwrap_or_default(),
    };
    kci::write_index_with_provenance(
        output,
        &records,
        &params,
        dictionary,
        Some(provenance),
        reference_order,
    )
}

impl CountArgs {
    fn count_options(&self) -> CountOptions {
        CountOptions {
            reference: ReferenceCheckOptions {
                verification: self.reference_verification,
                coverage: self.reference_coverage,
                strict: self.strict_reference,
            },
            group_values: GroupValuePolicy::default(),
            retain_annotation_records: false,
        }
    }
}

fn cmd_count(
    args: &CountArgs,
    output: Option<&Path>,
    out_format: OutFormatArg,
    globals: &Globals,
) -> Result<()> {
    if out_format == OutFormatArg::MtxBundle && output.is_none() {
        return Err(Error::Config("mtx-bundle requires --output DIR".into()));
    }
    if out_format == OutFormatArg::MtxBundle && args.region.is_some() {
        return Err(Error::Config(
            "mtx-bundle requires complete coverage; use run or mtx for --region".into(),
        ));
    }
    let params = count_params(args, None, globals)?;
    let run = run_count_with_group_requirement(
        &params,
        &args.count_options(),
        args.group_values.map_or(
            GroupValueRequirement::Inherit,
            GroupValueRequirement::Require,
        ),
    )?;
    let samples: Vec<String> = params.inputs.iter().map(|i| i.name.clone()).collect();
    let counters: Vec<&Counter> = run.counters.iter().collect();
    let fractional = output_fractional(&params.filters, params.nonunique);
    if out_format == OutFormatArg::MtxBundle {
        run.require_complete_coverage()?;
        return write_bulk_bundle(
            output.expect("bundle destination checked above"),
            &run.feature_ids,
            &samples,
            &counters,
            fractional,
        );
    }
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
    let run = run_count_with_group_requirement(
        &params,
        &args.count_options(),
        args.group_values.map_or(
            GroupValueRequirement::Inherit,
            GroupValueRequirement::Require,
        ),
    )?;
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
    publish_run(
        out_dir,
        &meta,
        run.annotation_provenance.as_ref(),
        &run.reference_report().json(),
        |buffer| {
            emit_native(
                buffer,
                OutFormatArg::Tsv,
                &run.feature_ids,
                &samples,
                &counters,
                fractional,
            )
        },
    )
}

fn cmd_inspect(index: &Path, header_only: bool, globals: &Globals) -> Result<()> {
    let buffer_bytes = usize::try_from(globals.memory_limit).unwrap_or(usize::MAX);
    let text =
        kci::inspect_file_with_budget(index, buffer_bytes, header_only, globals.memory_limit)?;
    println!("{text}");
    Ok(())
}

fn cmd_validate(
    annotation: Option<&Path>,
    index: Option<&Path>,
    bam: Option<&Path>,
    globals: &Globals,
) -> Result<()> {
    let mut failures: Vec<String> = Vec::new();
    if let Some(path) = annotation
        && let Err(error) = validate_annotation(path)
    {
        failures.push(format!("annotation `{}`: {error}", path.display()));
    }
    if let Some(path) = index
        && let Err(error) = validate_kci(path, globals.memory_limit)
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

fn validate_kci(path: &Path, memory_limit: u64) -> Result<()> {
    let buffer_bytes = usize::try_from(memory_limit).unwrap_or(usize::MAX);
    let report = kci::validate_file_with_budget(path, buffer_bytes, memory_limit)?;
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
        reference: None,
        region: None,
        library_check: LibraryCheck::Any,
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
    let seq = "A".repeat(50);
    let qual = "I".repeat(50);
    for i in 0..records {
        // Prime stride: a deterministic spread where roughly 30% of the
        // reads land inside a gene and the rest are no-feature.
        let pos = 1 + (i.wrapping_mul(7_919) % 900_000);
        text.push_str(&format!(
            "r{i}\t0\tchr1\t{pos}\t30\t50M\t*\t0\t0\t{seq}\t{qual}\tNH:i:1\n"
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
    secondary_alignments: RecordPolicy,
    supplementary_alignments: RecordPolicy,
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
    config.filters.skip_secondary = secondary_alignments == RecordPolicy::Ignore;
    config.filters.skip_supplementary = supplementary_alignments == RecordPolicy::Ignore;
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
        reference: None,
        region: None,
        library_check: LibraryCheck::Any,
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
    let run = run_count_with_options(
        &params,
        &CountOptions {
            retain_annotation_records: false,
            ..CountOptions::default()
        },
    )?;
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
    options: &FeaturecountsOptions,
    bams: &[String],
    globals: &Globals,
) -> Result<()> {
    if bams.is_empty() {
        return Err(Error::Config(
            "featurecounts requires at least one alignment file".to_string(),
        ));
    }
    let mut config = featurecounts_config(
        paired,
        stranded,
        count_read_pairs,
        assign_all,
        fractional,
        primary,
    )?;
    if fractional && !assign_all && !options.multimapping {
        return Err(Error::Config("--fraction requires -O or -M".to_string()));
    }
    if options.both_ends && !paired {
        return Err(Error::Config("-B requires -p".into()));
    }
    if (options.exclude_chimeric || options.check_length) && config.unit != CountingUnit::Fragment {
        return Err(Error::Config(
            "-C and -P require -p --countReadPairs".to_string(),
        ));
    }
    if options.check_length && options.min_fragment_len > options.max_fragment_len {
        return Err(Error::Config("-d must not exceed -D".to_string()));
    }
    let filters = &mut config.filters;
    filters.min_mapq = options.min_mapq;
    filters.skip_duplicate = options.ignore_dup;
    filters.featurecounts_profile = true;
    filters.exclude_unpaired = options.exclude_unpaired;
    filters.skip_unmapped_mate = options.both_ends;
    if options.exclude_chimeric {
        filters.discordant = DiscordantPolicy::Exclude;
    }
    if options.check_length {
        filters.min_fragment_len = Some(options.min_fragment_len);
        filters.max_fragment_len = Some(options.max_fragment_len);
    }
    filters.largest_overlap = options.largest_overlap;
    filters.min_read_overlap_fraction = options.frac_overlap;
    filters.min_feature_overlap_fraction = options.frac_overlap_feature;
    filters.multimapping_policy = Some(if options.multimapping {
        if fractional {
            MultimappingPolicy::Fractional
        } else {
            MultimappingPolicy::All
        }
    } else {
        MultimappingPolicy::None
    });
    filters.assignment_policy = Some(if assign_all {
        if fractional {
            FeatureAssignmentPolicy::Fractional
        } else {
            FeatureAssignmentPolicy::All
        }
    } else {
        FeatureAssignmentPolicy::None
    });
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
        reference: None,
        region: None,
        library_check: if !paired {
            LibraryCheck::SingleEnd
        } else {
            LibraryCheck::RequiresPaired
        },
        unit: config.unit,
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
    publish_featurecounts(
        output,
        |buffer| {
            write_featurecounts(
                buffer,
                &rows,
                &sample_names,
                &counters,
                fractional,
                &program,
            )
        },
        |buffer| write_featurecounts_summary(buffer, &sample_names, &stats),
    )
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
        featurecounts_profile: false,
        exclude_unpaired: false,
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
        reference: args.reference.clone(),
        region: args.region.clone(),
        library_check: LibraryCheck::Any,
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
                write_mtx_multi(w, feature_ids, sample_names, counters, fractional)
            }
            OutFormatArg::MtxBundle => Err(Error::Config("mtx-bundle requires a directory".into())),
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
