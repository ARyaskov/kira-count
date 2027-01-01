//! Library entry point for loading features and counting alignment inputs.

use std::collections::HashSet;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Condvar, Mutex, OnceLock};
use std::time::Instant;

use crate::aggregate::Counter;
use crate::alignment::{Header, LibraryCheck, Reader};
use crate::annotation::{
    self, AliasMap, AnnotationFormat, AnnotationLoadOptions, FeatureRecord, GroupValuePolicy,
    ReferenceDictionary, ReferenceTopologies, valid_m5,
};
use crate::counting::{
    AssignmentScratch, CountingConfig, CountingUnit, Filters, Fragment, NonUnique, Stats,
    Strandedness, assign_with_scratch,
};
use crate::error::{Error, Result};
use crate::index::FeatureIndex;
use crate::interval::OverlapMode;
use crate::kci;
use crate::pairing::{self, InputOrder};

mod transcript;
use crate::transcript::TranscriptIndex;

pub use crate::annotation::ReferenceVerification;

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
    /// Require the feature type to match a KCI even for the default
    /// ("exon"). Nondefault values always require a match.
    pub feature_type_explicit: bool,
    /// Require the grouping to match a KCI even for the default
    /// ("gene_id"). Nondefault values always require a match.
    pub group_by_explicit: bool,
    /// Alignment format hint (`sam`/`bam`); auto-detected when `None`.
    pub alignment_format: Option<String>,
    /// Library layout validation performed while streaming the alignment.
    pub library_check: LibraryCheck,
    /// Optional reference FASTA for reference-backed CRAM.
    pub reference: Option<PathBuf>,
    /// Indexed BAM query in 1-based inclusive coordinates.
    pub region: Option<String>,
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
    /// Working budget for KREF and KCI tables, collation, and counting buffers.
    pub memory_limit: u64,
    /// Directory for external-memory temporary files.
    pub tmp_dir: Option<PathBuf>,
    /// Suppress progress output.
    pub quiet: bool,
    /// Print resolved settings.
    pub verbose: bool,
}

impl CountParams {
    /// Resolve and validate the complete counting policy before acquiring input
    /// resources. CLI and library entry points share this operation.
    pub fn resolve_counting_config(&self) -> Result<CountingConfig> {
        if self.region.is_some() && self.unit != CountingUnit::Alignment {
            return Err(Error::Config("--region requires --unit alignment, because a region cannot guarantee that every mate or locus is present".to_string()));
        }
        if self.filters.multimapping_policy == Some(crate::counting::MultimappingPolicy::Loci)
            && !self.filters.skip_supplementary
            && !self.filters.primary_only
        {
            return Err(Error::Config(
                "locus weighting requires supplementary segments to be ignored".into(),
            ));
        }
        if let (Some(min), Some(max)) =
            (self.filters.min_fragment_len, self.filters.max_fragment_len)
            && min > max
        {
            return Err(Error::Config(
                "minimum fragment length must not exceed maximum fragment length".into(),
            ));
        }
        if self.inputs.iter().filter(|i| i.path == "-").count() > 1 {
            return Err(Error::Config("stdin may only be used once".into()));
        }
        let mut names = HashSet::new();
        for input in &self.inputs {
            if input.name.is_empty()
                || input.name.contains(['\r', '\n', '\t'])
                || !names.insert(&input.name)
            {
                return Err(Error::Config(format!(
                    "invalid or duplicate sample name: {:?}",
                    input.name
                )));
            }
        }
        if self.threads == 0 {
            return Err(Error::Config("--threads must be at least 1".to_string()));
        }
        if self.inputs.is_empty() {
            return Err(Error::Config("no alignment input given".to_string()));
        }
        if fraction_out_of_range(self.filters.min_read_overlap_fraction)
            || fraction_out_of_range(self.filters.min_feature_overlap_fraction)
        {
            return Err(Error::Config(
                "overlap fractions must be within 0.0..=1.0".to_string(),
            ));
        }
        let mut config = CountingConfig {
            unit: self.unit,
            mode: self.mode,
            strandedness: self.strandedness,
            nonunique: self.nonunique,
            filters: self.filters.clone(),
            seed: self.seed,
            htseq_accounting: self.htseq_accounting,
        };
        if crate::counting::CountingPlan::new(&config).native_fractional {
            config.filters.skip_supplementary = true;
        }
        Ok(config)
    }
}

/// Required coverage of the annotation and alignment dictionaries.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, clap::ValueEnum)]
pub enum ReferenceCoverage {
    /// Compare identities for names present in both dictionaries.
    #[default]
    Shared,
    /// Also require every contig used by selected annotation features.
    Selected,
    /// Also require that both dictionaries contain exactly the same names.
    Complete,
    /// Also require the alignment dictionary to follow the KREF FASTA order.
    Ordered,
}

impl ReferenceCoverage {
    /// CLI and report name for the coverage policy.
    pub fn name(self) -> &'static str {
        match self {
            Self::Shared => "shared",
            Self::Selected => "selected",
            Self::Complete => "complete",
            Self::Ordered => "ordered",
        }
    }
}

/// Independent policies for comparing alignment and annotation references.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReferenceCheckOptions {
    /// Extent of checking the KREF payload.
    pub verification: ReferenceVerification,
    /// Required coverage when comparing dictionaries.
    pub coverage: ReferenceCoverage,
    /// Require lengths and M5 values for the shared dictionary.
    pub strict: bool,
}

/// Rule used to assign a single-end alignment to one gene.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, clap::ValueEnum)]
pub(crate) enum AnnotationPolicy {
    /// Use the configured interval overlap policy.
    #[default]
    Overlap,
    /// Require every aligned block and splice junction to match a transcript.
    Transcript,
}

/// Optional counting behavior shared by the library and native CLI.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CountOptions {
    /// Selection of reference verification and coverage.
    pub reference: ReferenceCheckOptions,
    /// Policy for repeated grouping attributes in source annotations.
    /// The default (Strict) inherits the baked policy when using KCI.
    /// Nondefault values must match the policy saved in the KCI.
    /// To explicitly require Strict for indexed input, use
    /// [`run_count_with_group_requirement`].
    pub group_values: GroupValuePolicy,
    /// Keep the parsed records alongside the query index.
    pub retain_annotation_records: bool,
}

impl Default for CountOptions {
    fn default() -> Self {
        Self {
            reference: ReferenceCheckOptions::default(),
            group_values: GroupValuePolicy::Strict,
            retain_annotation_records: true,
        }
    }
}

/// Native CLI options kept separate from the stable public counting options.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct ExecutionOptions {
    pub count: CountOptions,
    pub annotation_policy: AnnotationPolicy,
    pub resolve_gene_hits: bool,
}

/// Select how to interpret repeated grouping attributes for a count.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum GroupValueRequirement {
    /// Use the policy stored in KCI, or Strict when reading an annotation.
    #[default]
    Inherit,
    /// Apply this policy to an annotation or require it to match KCI provenance.
    Require(GroupValuePolicy),
}

/// The input that supplied the annotation dictionary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReferenceSource {
    /// Original annotation file.
    Annotation,
    /// Precompiled KCI index.
    Index,
}

/// Per-input evidence for the reference checks in a counting run.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct AlignmentReferenceReport<Names = Vec<String>> {
    /// Alignment input path (or `-` for stdin).
    pub alignment: String,
    /// Shared contigs with matching lengths and M5 values.
    pub matched: Names,
    /// Shared contigs without a comparable length or M5 value.
    pub missing_evidence: Names,
    /// Contigs only present in the alignment dictionary.
    pub absent_from_annotation: Names,
    /// Contigs only present in the annotation dictionary.
    pub absent_from_alignment: Names,
    /// Selected annotation contigs absent from the alignment dictionary.
    pub missing_selected_contigs: Names,
    /// Counted units that refer to an unknown contig.
    pub unknown_reference_units: u64,
    /// Each shared contig was verified and at least one has selected features.
    pub identity_confirmed: bool,
}

impl<Names: AsRef<[String]>> AlignmentReferenceReport<Names> {
    /// Whether the alignment dictionary lists all contigs with selected features.
    pub fn selected_coverage_complete(&self) -> bool {
        self.missing_selected_contigs.as_ref().is_empty()
    }

    fn json(&self) -> serde_json::Value {
        let covered = self.selected_coverage_complete();
        serde_json::json!({
            "alignment": self.alignment,
            "matched": self.matched.as_ref(),
            "missing_evidence": self.missing_evidence.as_ref(),
            "absent_from_annotation": self.absent_from_annotation.as_ref(),
            "absent_from_alignment": self.absent_from_alignment.as_ref(),
            "missing_selected_contigs": self.missing_selected_contigs.as_ref(),
            "unknown_reference_units": self.unknown_reference_units,
            "identity_status": if self.identity_confirmed { "matched" } else { "incomplete" },
            "coverage_status": if covered { "complete" } else { "incomplete" },
            "status": if self.identity_confirmed && covered { "matched" } else { "incomplete" },
        })
    }
}

/// Evidence from dictionary and payload verification when counting.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct ReferenceCheckReport<Names = Vec<String>> {
    /// Effective verification level, absent when no reference dictionary was supplied.
    pub verification: Option<ReferenceVerification>,
    /// Original annotation or a compiled index.
    pub source: ReferenceSource,
    /// Coverage required by the caller.
    pub coverage: ReferenceCoverage,
    /// Whether the caller required matching length and M5 for the shared dictionary.
    pub strict_dictionary: bool,
    /// Evidence per alignment input, in input order, when a dictionary was supplied.
    pub alignments: Vec<AlignmentReferenceReport<Names>>,
}

type SharedNames = Arc<[String]>;

fn share_names(pool: &mut HashSet<SharedNames>, names: Vec<String>) -> SharedNames {
    if let Some(existing) = pool.get(names.as_slice()) {
        return Arc::clone(existing);
    }
    let names = Arc::from(names);
    pool.insert(Arc::clone(&names));
    names
}

impl ReferenceCheckReport<SharedNames> {
    fn to_owned_report(&self) -> ReferenceCheckReport {
        ReferenceCheckReport {
            verification: self.verification,
            source: self.source,
            coverage: self.coverage,
            strict_dictionary: self.strict_dictionary,
            alignments: self
                .alignments
                .iter()
                .map(|a| AlignmentReferenceReport {
                    alignment: a.alignment.clone(),
                    matched: a.matched.to_vec(),
                    missing_evidence: a.missing_evidence.to_vec(),
                    absent_from_annotation: a.absent_from_annotation.to_vec(),
                    absent_from_alignment: a.absent_from_alignment.to_vec(),
                    missing_selected_contigs: a.missing_selected_contigs.to_vec(),
                    unknown_reference_units: a.unknown_reference_units,
                    identity_confirmed: a.identity_confirmed,
                })
                .collect(),
        }
    }

    fn write_json(&self, w: &mut dyn Write) -> Result<()> {
        let header = serde_json::json!({
            "level": self.verification.map_or("none", ReferenceVerification::name),
            "source": match self.source {
                ReferenceSource::Annotation => "annotation",
                ReferenceSource::Index => "index",
            },
            "strict_dictionary": self.strict_dictionary,
            "coverage": self.coverage.name(),
        })
        .to_string();
        write!(w, "{},\"alignments\":[", header.trim_end_matches('}'))?;
        for (i, alignment) in self.alignments.iter().enumerate() {
            if i > 0 {
                write!(w, ",")?;
            }
            serde_json::to_writer(&mut *w, &alignment.json()).map_err(std::io::Error::other)?;
        }
        write!(w, "]}}")?;
        Ok(())
    }
}

/// Coverage of the requested feature space by the completed count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CountCoverage {
    /// All selected contigs are in every input dictionary, with no region restriction.
    Complete,
    /// A region restriction or a known missing selected contig limits the result.
    Partial,
    /// At least one input has no dictionary to establish coverage.
    Unknown,
}

impl CountCoverage {
    /// Stable name used in count metadata.
    pub fn name(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::Partial => "partial",
            Self::Unknown => "unknown",
        }
    }
}

/// An immutable projection of a collected count table in the requested order.
/// Coordinates always refer to the underlying labeled rows and samples.
#[derive(Debug)]
pub struct CountSelection<'a> {
    rows: Vec<(&'a str, usize)>,
    columns: Vec<(&'a str, &'a Counter)>,
}

impl<'a> CountSelection<'a> {
    pub fn features(&self) -> impl ExactSizeIterator<Item = &'a str> + '_ {
        self.rows.iter().map(|(label, _)| *label)
    }

    pub fn samples(&self) -> impl ExactSizeIterator<Item = &'a str> + '_ {
        self.columns.iter().map(|(label, _)| *label)
    }

    /// Exact count in fixed-point units of 1 / SCALE, or None outside the view.
    pub fn weight(&self, row: usize, column: usize) -> Option<i128> {
        let (_, original) = *self.rows.get(row)?;
        let (_, counter) = *self.columns.get(column)?;
        Some(
            i128::from(counter.integer[original]) * crate::counting::SCALE
                + counter
                    .fractional
                    .get(original)
                    .copied()
                    .unwrap_or_default(),
        )
    }
}

fn axis_selection<'a>(labels: &'a [String], requested: &[&str]) -> Result<Vec<(&'a str, usize)>> {
    let mut indices: std::collections::HashMap<_, _> = labels
        .iter()
        .enumerate()
        .map(|(i, name)| (name.as_str(), i))
        .collect();
    requested
        .iter()
        .map(|&name| {
            indices
                .remove_entry(name)
                .ok_or_else(|| Error::Config(format!("unknown or repeated axis label {name:?}")))
        })
        .collect()
}

/// Result of a counting run: one counter per input, in input order.
pub struct CountRun {
    /// Actual annotation selection, including inherited KCI settings.
    pub(crate) feature_type: String,
    /// Actual grouping key used to construct the feature axis.
    pub(crate) group_by: String,
    annotation_format: String,
    counting_unit: CountingUnit,
    /// Interned feature identifiers (counter row order).
    pub(crate) feature_ids: Vec<String>,
    /// Annotation records as parsed (empty when loaded from a KCI index).
    pub(crate) records: Vec<FeatureRecord>,
    /// Shared feature index used for the assignments.
    pub(crate) index: Arc<FeatureIndex>,
    /// One counter per input, in input order.
    pub(crate) counters: Vec<Counter>,
    /// Content fingerprint of the annotation source.
    pub(crate) fingerprint: String,
    pub(crate) annotation_provenance: Option<kci::BuildProvenance>,
    reference_evidence: ReferenceCheckReport<SharedNames>,
    reference_report: OnceLock<ReferenceCheckReport>,
    cohort_identity: Option<bool>,
    coverage_gaps: Vec<(String, SharedNames)>,
    coverage: CountCoverage,
    region: Option<String>,
    pub(crate) samples: Vec<String>,
}

impl CountRun {
    pub fn feature_ids(&self) -> &[String] {
        &self.feature_ids
    }
    pub fn samples(&self) -> &[String] {
        &self.samples
    }
    pub fn counters(&self) -> &[Counter] {
        &self.counters
    }
    pub fn index(&self) -> &FeatureIndex {
        &self.index
    }
    pub fn records(&self) -> &[FeatureRecord] {
        &self.records
    }
    pub fn feature_type(&self) -> &str {
        &self.feature_type
    }
    pub fn group_by(&self) -> &str {
        &self.group_by
    }
    pub fn fingerprint(&self) -> &str {
        &self.fingerprint
    }

    /// Reorder or subset both axes without separating labels from measured values.
    /// A streaming run does not retain the sample columns.
    pub fn select(&self, features: &[&str], samples: &[&str]) -> Result<CountSelection<'_>> {
        if self.counters.len() != self.samples.len() {
            return Err(Error::Config(
                "selection requires a collected count run".into(),
            ));
        }
        let rows = axis_selection(&self.feature_ids, features)?;
        let columns = axis_selection(&self.samples, samples)?
            .into_iter()
            .map(|(name, i)| (name, &self.counters[i]))
            .collect();
        Ok(CountSelection { rows, columns })
    }

    /// Biological entity represented by a row when the grouping identifies one.
    pub fn row_entity(&self) -> Option<&str> {
        match (self.annotation_format.as_str(), self.group_by.as_str()) {
            ("gtf" | "gff3" | "kref", "gene_id") => Some("gene"),
            ("gff3" | "kref", "gene_locus") => Some("gene"),
            ("gtf" | "gff3" | "kref", "transcript_id") => Some("transcript"),
            ("gff3", "ID") => Some(&self.feature_type),
            _ => None,
        }
    }

    pub(crate) fn count_units(&self, fractional: bool) -> (&'static str, &'static str) {
        let counted = self.counting_unit.name();
        (
            counted,
            if fractional {
                "weighted-count"
            } else {
                counted
            },
        )
    }

    pub(crate) fn feature_metadata(&self) -> serde_json::Value {
        serde_json::json!({
            "feature_type": self.feature_type,
            "annotation_feature_type": self.feature_type,
            "group_by": self.group_by,
            "row_entity": self.row_entity(),
            "cohort_reference_status": match self.cohort_identity {
                Some(true) => "matched",
                Some(false) => "incomplete",
                None => "not_applicable",
            },
        })
    }

    pub(crate) fn settings(
        &self,
        params: &CountParams,
        options: &ExecutionOptions,
    ) -> Result<serde_json::Value> {
        let resolved = params.resolve_counting_config()?;
        let policy = resolved.resolved_policy();
        let f = &resolved.filters;
        let filters = serde_json::json!({
            "min_mapq": f.min_mapq, "skip_secondary": f.skip_secondary,
            "skip_supplementary": f.skip_supplementary, "primary_only": f.primary_only,
            "skip_duplicate": f.skip_duplicate, "skip_qc_fail": f.skip_qc_fail,
            "require_proper_pair": f.require_proper_pair, "skip_unmapped_mate": f.skip_unmapped_mate,
            "min_fragment_len": f.min_fragment_len, "max_fragment_len": f.max_fragment_len,
            "min_overlap_bases": f.min_overlap_bases, "min_read_overlap_fraction": f.min_read_overlap_fraction,
            "min_feature_overlap_fraction": f.min_feature_overlap_fraction, "largest_overlap": f.largest_overlap,
            "discordant": format!("{:?}", f.discordant).to_lowercase(),
            "max_records_per_template": f.collation.max_records_per_template,
            "max_bytes_per_template": f.collation.max_bytes_per_template,
            "max_temporary_bytes": f.collation.max_temporary_bytes,
            "missing_nh": format!("{:?}", f.missing_nh).to_lowercase(),
            "assign_all": f.assign_to_all, "fractional": f.fractional,
        });
        let fields = serde_json::json!({
            "group_values": self.annotation_provenance.as_ref().map(|p| &p.group_values),
            "annotation_fingerprint": self.fingerprint, "index": params.index, "annotation": params.annotation,
            "reference": params.reference, "region": self.region, "missing_selected_contigs": self.coverage_gaps.iter()
                .map(|(sample, names)| (sample, names.as_ref())).collect::<Vec<_>>(),
            "coverage": self.coverage.name(),
            "counting_unit": self.counting_unit.name(), "seed": params.seed,
            "mode": match params.mode {
                OverlapMode::Union => "union",
                OverlapMode::IntersectionStrict => "intersection-strict",
                OverlapMode::IntersectionNonempty => "intersection-nonempty",
            },
            "strandedness": format!("{:?}", params.strandedness).to_lowercase(),
            "order": format!("{:?}", params.order).to_lowercase(),
            "nonunique": format!("{:?}", params.nonunique).to_lowercase(),
            "multimapping": format!("{:?}", policy.mapping).to_lowercase(),
            "assignment": format!("{:?}", policy.assignment).to_lowercase(),
            "reference_coverage": options.count.reference.coverage.name(), "strict_reference": options.count.reference.strict,
            "reference_verification": options.count.reference.verification.name(),
            "threads": params.threads, "memory_limit_bytes": params.memory_limit, "filters": filters
        });
        let mut metadata = self.feature_metadata();
        if let (Some(metadata), serde_json::Value::Object(fields)) =
            (metadata.as_object_mut(), fields)
        {
            metadata.extend(fields);
            if options.annotation_policy == AnnotationPolicy::Transcript {
                metadata.insert("annotation_policy".into(), "transcript".into());
                metadata.insert("resolve_gene_hits".into(), options.resolve_gene_hits.into());
            }
        }
        Ok(metadata)
    }

    /// Agreement between input dictionaries on all selected contigs.
    /// None for one input, false for missing LN or M5 evidence. This does
    /// not establish the identity of an annotation without a dictionary.
    pub fn cohort_identity_confirmed(&self) -> Option<bool> {
        self.cohort_identity
    }

    /// Whether this result covers the entire selected feature space.
    pub fn coverage(&self) -> CountCoverage {
        self.coverage
    }

    /// Reject a whole-assay export when coverage is partial or unverified.
    pub fn require_complete_coverage(&self) -> Result<()> {
        if self.coverage == CountCoverage::Complete {
            return Ok(());
        }
        let reason = if let Some(region) = &self.region {
            format!("the count is restricted to region {region}")
        } else if let Some((sample, missing)) = self.coverage_gaps.first() {
            format!("{sample} lacks selected contigs: {}", missing.join(", "))
        } else {
            "an alignment input has no reference dictionary".to_string()
        };
        Err(Error::Config(format!(
            "mtx-bundle requires complete coverage; {reason}"
        )))
    }
    /// Reference checks performed during this run and the associated evidence.
    pub fn reference_report(&self) -> &ReferenceCheckReport {
        self.reference_report
            .get_or_init(|| self.reference_evidence.to_owned_report())
    }

    pub(crate) fn write_reference_report(&self, w: &mut dyn Write) -> Result<()> {
        self.reference_evidence.write_json(w)
    }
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
    run_count_with_options(params, &CountOptions::default())
}

/// Count against a KREF annotation or KREF-derived KCI and require length and
/// M5 agreement for the shared dictionary. At least one counted reference must match.
pub fn run_count_strict_reference(params: &CountParams) -> Result<CountRun> {
    run_count_with_options(
        params,
        &CountOptions {
            reference: ReferenceCheckOptions {
                strict: true,
                ..ReferenceCheckOptions::default()
            },
            ..CountOptions::default()
        },
    )
}

/// Count with the legacy `CountOptions` grouping defaults.
pub fn run_count_with_options(params: &CountParams, options: &CountOptions) -> Result<CountRun> {
    let requirement = if options.group_values == GroupValuePolicy::default() {
        GroupValueRequirement::Inherit
    } else {
        GroupValueRequirement::Require(options.group_values)
    };
    run_count_with_group_requirement(params, options, requirement)
}

/// Count using an explicit grouping requirement, independent of `options.group_values`.
/// This is also the entry point used by the native CLI.
pub fn run_count_with_group_requirement(
    params: &CountParams,
    options: &CountOptions,
    group_requirement: GroupValueRequirement,
) -> Result<CountRun> {
    let mut counters = Vec::with_capacity(params.inputs.len());
    let mut run = for_each_count_column(params, options, group_requirement, |_, _, counter| {
        counters.push(counter);
        Ok(())
    })?;
    run.counters = counters;
    Ok(run)
}

/// Deliver each sample in input order without retaining previous counters.
/// The returned run contains metadata and an empty counter vector. Callers
/// publishing output should stage columns until the entire run succeeds.
pub fn for_each_count_column(
    params: &CountParams,
    options: &CountOptions,
    group_requirement: GroupValueRequirement,
    consume: impl FnMut(&CountInput, &FeatureIndex, Counter) -> Result<()>,
) -> Result<CountRun> {
    for_each_count_column_ready(
        params,
        &ExecutionOptions {
            count: *options,
            ..ExecutionOptions::default()
        },
        group_requirement,
        options.retain_annotation_records,
        |_| Ok(()),
        consume,
    )
}

pub(crate) fn for_each_count_column_ready(
    params: &CountParams,
    options: &ExecutionOptions,
    group_requirement: GroupValueRequirement,
    retain_gtf_attributes: bool,
    ready: impl FnOnce(&FeatureIndex) -> Result<()>,
    mut consume: impl FnMut(&CountInput, &FeatureIndex, Counter) -> Result<()>,
) -> Result<CountRun> {
    let CountOptions {
        reference:
            ReferenceCheckOptions {
                verification: verify,
                coverage,
                strict: strict_reference,
            },
        retain_annotation_records,
        ..
    } = options.count;
    let config = params.resolve_counting_config()?;
    let transcript_assignment = options.annotation_policy == AnnotationPolicy::Transcript;
    if options.resolve_gene_hits && !transcript_assignment {
        return Err(Error::Config(
            "--resolve-gene-hits requires --annotation-policy transcript".into(),
        ));
    }
    if transcript_assignment {
        let Some(annotation) = &params.annotation else {
            return Err(Error::Config(
                "transcript assignment requires a source GTF annotation".into(),
            ));
        };
        let format = match &params.annotation_format {
            Some(format) => parse_annotation_format(format)?,
            None => AnnotationFormat::detect(annotation)?,
        };
        if format != AnnotationFormat::Gtf
            || params.feature_type != "exon"
            || params.group_by != "gene_id"
        {
            return Err(Error::Config(
                "transcript assignment requires GTF exons grouped by gene_id".into(),
            ));
        }
        let f = &config.filters;
        if params.unit != CountingUnit::Read
            || params.region.is_some()
            || params.library_check == LibraryCheck::RequiresPaired
        {
            return Err(Error::Config(
                "transcript assignment requires whole-input single-end --unit read".into(),
            ));
        }
        if params.mode != OverlapMode::Union
            || params.nonunique != NonUnique::None
            || f.assignment_policy.is_some()
            || f.multimapping_policy.is_some()
            || f.fractional
            || f.assign_to_all
            || f.largest_overlap
            || f.min_overlap_bases != 0
            || f.min_read_overlap_fraction != 0.0
            || f.min_feature_overlap_fraction != 0.0
        {
            return Err(Error::Config("transcript assignment cannot use overlap thresholds, alternate overlap modes or weighted assignments".into()));
        }
        if f.require_proper_pair
            || f.skip_unmapped_mate
            || f.min_fragment_len.is_some()
            || f.max_fragment_len.is_some()
            || f.exclude_unpaired
            || f.discordant != crate::counting::DiscordantPolicy::Include
        {
            return Err(Error::Config(
                "transcript assignment cannot use paired-fragment filters".into(),
            ));
        }
        if options.resolve_gene_hits && (f.skip_secondary || f.primary_only) {
            return Err(Error::Config(
                "--resolve-gene-hits requires secondary alignments".into(),
            ));
        }
    }
    let LoadedFeatures {
        feature_type,
        group_by,
        annotation_format,
        records,
        index,
        fingerprint,
        dictionary,
        provenance,
        reference_order,
        topologies,
    } = load_features(
        params,
        group_requirement,
        verify,
        coverage,
        retain_gtf_attributes,
        transcript_assignment,
    )?;
    let transcripts = transcript_assignment
        .then(|| TranscriptIndex::build(&records))
        .transpose()?;
    if strict_reference && dictionary.is_none() {
        return Err(Error::Config(
            "--strict-reference requires sequence identities from a KREF annotation or KCI index"
                .into(),
        ));
    }
    if coverage != ReferenceCoverage::Shared && dictionary.is_none() {
        return Err(Error::Config(
            "--reference-coverage requires a KREF annotation or KREF-derived KCI index".into(),
        ));
    }
    if coverage == ReferenceCoverage::Ordered && reference_order.is_none() {
        return Err(Error::Config(
            "ordered reference coverage requires an original KREF or a KCI with complete FASTA order".into(),
        ));
    }
    let records = if retain_annotation_records {
        records
    } else {
        Vec::new()
    };
    let index = Arc::new(index);
    ready(&index)?;
    if params.verbose {
        progress(params, format!("resolved counting config: {config:?}"));
    }
    let mut names_pool = HashSet::new();
    let mut coverage_gaps = Vec::new();
    let mut cohort = CohortDictionary::new(&index, params.inputs.len());
    let mut unknown_coverage = false;
    let mut reference_inputs = Vec::with_capacity(params.inputs.len());
    let counting = Instant::now();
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
        let decoder_workers = (params.threads / 3).clamp(1, 4);
        let mut open_input = || {
            let mut reader = Reader::open_with_options(
                Some(Path::new(&input.path)),
                params.alignment_format.as_deref(),
                true,
                decoder_workers,
                params.reference.as_deref(),
                params.region.as_deref(),
            )?;
            let check = dictionary
                .as_ref()
                .map(|dict| {
                    check_reference(
                        &reader,
                        dict,
                        &index,
                        &input.path,
                        coverage,
                        reference_order.as_deref(),
                    )
                })
                .transpose()?;
            if let Some(reason) = check.as_ref().and_then(|check| check.warning.as_ref())
                && strict_reference
            {
                return Err(Error::Config(reason.clone()));
            }
            reader.check_topology(&topologies, &index.chromosomes)?;
            let missing = cohort.observe(&reader, &index, &params.inputs, nth)?;
            Ok((reader, check, missing))
        };
        let (reader, check, missing) = open_input()?;
        if reader.header.ref_names.is_empty() && !index.chromosomes.is_empty() {
            unknown_coverage = true;
        } else if !missing.is_empty() {
            coverage_gaps.push((input.name.clone(), share_names(&mut names_pool, missing)));
        }
        if let Some(reason) = check.as_ref().and_then(|check| check.warning.as_ref()) {
            progress(params, format!("warning: {reason}"));
        }
        let count = |reader, order| {
            if let Some(transcripts) = &transcripts {
                transcript::count_transcript_reader(
                    reader,
                    params,
                    &index,
                    transcripts,
                    options.resolve_gene_hits,
                    order,
                )
            } else {
                count_reader(reader, params, &index, &config, order)
            }
        };
        let mut counter = match count(reader, params.order) {
            Ok(counter) => counter,
            // Reopen only when the name validator finds a repeat. Stdin cannot be replayed for external grouping.
            Err(Error::InputOrder(reason)) if input.path != "-" => {
                progress(
                    params,
                    format!("pairing: {reason}; recounting with complete external QNAME grouping"),
                );
                count(open_input()?.0, InputOrder::Unsorted)?
            }
            Err(Error::InputOrder(reason)) => {
                return Err(Error::Config(format!(
                    "{reason}; the input cannot be re-read (stdin): \
                     use --order unsorted (or -r pos with htseq)"
                )));
            }
            Err(error) => return Err(error),
        };
        if counter.stats.observed_multimapping > 0 {
            progress(
                params,
                format!(
                    "warning: {} units have secondary alignments without complete NH evidence",
                    counter.stats.observed_multimapping
                ),
            );
        }
        if counter.stats.unknown_chromosome > 0 {
            progress(
                params,
                format!(
                    "warning: {} units contain references missing from the SAM dictionary or annotation",
                    counter.stats.unknown_chromosome
                ),
            );
        }
        if let Some(check) = check {
            reference_inputs.push(AlignmentReferenceReport {
                alignment: input.path.clone(),
                matched: share_names(&mut names_pool, check.matched),
                missing_evidence: share_names(&mut names_pool, check.missing_evidence),
                absent_from_annotation: share_names(&mut names_pool, check.absent_from_annotation),
                absent_from_alignment: share_names(&mut names_pool, check.absent_from_alignment),
                missing_selected_contigs: share_names(
                    &mut names_pool,
                    check.missing_selected_contigs,
                ),
                unknown_reference_units: counter.stats.unknown_chromosome,
                identity_confirmed: check.warning.is_none(),
            });
            if let Some(reason) = check.warning {
                counter.stats.warn(|| reason);
            }
        }
        consume(input, &index, counter)?;
    }
    if params.verbose {
        progress(
            params,
            format!("alignment counting took {:?}", counting.elapsed()),
        );
    }
    if cohort.confirmed == Some(false) {
        progress(params, "warning: cohort reference identity incomplete; selected contigs lack shared LN or M5 evidence".to_owned());
    }
    let count_coverage = if params.region.is_some() || !coverage_gaps.is_empty() {
        CountCoverage::Partial
    } else if unknown_coverage {
        CountCoverage::Unknown
    } else {
        CountCoverage::Complete
    };
    Ok(CountRun {
        feature_type,
        group_by,
        annotation_format,
        counting_unit: config.unit,
        feature_ids: index.feature_ids.clone(),
        records,
        index,
        counters: Vec::new(),
        fingerprint,
        annotation_provenance: provenance,
        coverage_gaps,
        cohort_identity: cohort.confirmed,
        coverage: count_coverage,
        region: params.region.clone(),
        samples: params
            .inputs
            .iter()
            .map(|input| input.name.clone())
            .collect(),
        reference_report: OnceLock::new(),
        reference_evidence: ReferenceCheckReport {
            verification: dictionary.is_some().then_some(verify),
            source: if params.index.is_some() {
                ReferenceSource::Index
            } else {
                ReferenceSource::Annotation
            },
            strict_dictionary: strict_reference,
            coverage,
            alignments: reference_inputs,
        },
    })
}

/// Counts one alignment stream with bounded producer/consumer parallelism.
/// `order` is the grouping strategy for this stream; the retry after an
/// [`Error::InputOrder`] failure passes a fallback order here.
pub(crate) fn count_reader(
    mut reader: Reader,
    params: &CountParams,
    index: &FeatureIndex,
    config: &CountingConfig,
    order: InputOrder,
) -> Result<Counter> {
    reader.supply_sam_dictionary(&index.chromosomes);
    if !reader.header.ref_names.is_empty()
        && !reader
            .header
            .ref_names
            .iter()
            .any(|name| index.chr_id(name).is_some())
    {
        progress(params, "warning: alignment and annotation have no shared reference names; check the assembly and --alias-map".to_owned());
    }
    reader.set_library_check(params.library_check);
    if config.resolved_policy().assignment == crate::counting::FeatureAssignmentPolicy::Random
        || config.nonunique == NonUnique::Random
    {
        reader.distinguish_anonymous_reads();
    }
    let header = reader.header.clone();
    let budget = usize::try_from(params.memory_limit).unwrap_or(usize::MAX);
    let (counting_threads, max_buffer, in_flight_bytes) = work_budget(
        params.threads.saturating_sub(reader.io_threads()).max(1),
        index.n_features(),
        budget,
    );
    if params.verbose {
        progress(
            params,
            format!(
                "workers={counting_threads}, collation_bytes={max_buffer}, in_flight_bytes={in_flight_bytes}"
            ),
        );
    }
    if config.unit == CountingUnit::Alignment {
        let mut scratch = Vec::new();
        let units = std::iter::from_fn(|| {
            reader.next_record(&mut scratch).transpose().map(|result| {
                result.map(|record| Fragment {
                    qname: record.qname.clone(),
                    records: vec![record],
                })
            })
        });
        return count_units(
            units,
            &header,
            index,
            config,
            counting_threads,
            in_flight_bytes,
            params.order,
        );
    }

    let mut source = pairing::fragment_source_with_limits(
        reader,
        order,
        max_buffer,
        params.tmp_dir.clone(),
        config.filters.collation,
    )?;
    for note in source.notes() {
        progress(params, format!("pairing: {note}"));
    }
    let initial_notes = source.notes().len();
    let fragments = std::iter::from_fn(|| source.next_fragment().transpose());
    let mut merged = count_units(
        fragments,
        &header,
        index,
        config,
        counting_threads,
        in_flight_bytes,
        params.order,
    )?;
    for note in &source.notes()[initial_notes..] {
        progress(params, format!("pairing: {note}"));
    }
    let (read, emitted) = source.record_counts();
    if read != emitted {
        merged
            .stats
            .warn(|| format!("pairing read {read} records but placed {emitted} into fragments"));
    }
    Ok(merged)
}

// Reserve up to a quarter for worker counters (including possible weights),
// a quarter for dispatched batches and half for grouping. One counter and
// one complete unit are the minimum progress guarantees. The index, decoding,
// the producer's pending group and batch, and allocator overhead are additional.
fn work_budget(requested: usize, features: usize, bytes: usize) -> (usize, usize, usize) {
    let counter_size = features.saturating_mul(24).max(1);
    let workers = requested.min((bytes / 4 / counter_size).max(1));
    (workers, bytes / 2, (bytes / 4).max(1))
}

fn unit_heap_bytes(unit: &Fragment) -> usize {
    let allocated = unit.qname.capacity()
        + unit.records.capacity() * size_of::<crate::alignment::AlignmentRecord>();
    unit.records.iter().fold(allocated, |total, r| {
        let strings = [&r.rg, &r.cb, &r.ub]
            .into_iter()
            .flatten()
            .map(String::capacity)
            .sum::<usize>();
        total.saturating_add(
            strings
                + r.qname.capacity()
                + r.cigar.as_ref().map_or(0, |c| {
                    c.0.capacity() * size_of::<(crate::cigar::CigarOp, u32)>()
                }),
        )
    })
}

struct BatchBudget {
    limit: usize,
    used: Mutex<usize>,
    available: Condvar,
}

impl BatchBudget {
    fn new(limit: usize) -> Self {
        Self {
            limit,
            used: Mutex::new(0),
            available: Condvar::new(),
        }
    }

    fn fits(&self, used: usize, bytes: usize) -> bool {
        // A single large unit can proceed when there is no other live batch.
        used == 0 || bytes <= self.limit.saturating_sub(used)
    }

    fn reserve(&self, bytes: usize) -> BatchReservation<'_> {
        let mut used = self
            .available
            .wait_while(self.used.lock().expect("batch budget"), |used| {
                !self.fits(*used, bytes)
            })
            .expect("batch budget");
        *used += bytes;
        BatchReservation {
            budget: self,
            bytes,
        }
    }
}

struct BatchReservation<'a> {
    budget: &'a BatchBudget,
    bytes: usize,
}

impl Drop for BatchReservation<'_> {
    fn drop(&mut self) {
        *self.budget.used.lock().expect("batch budget") -= self.bytes;
        self.budget.available.notify_one();
    }
}

struct QueuedBatch<'a> {
    units: Vec<Fragment>,
    _reservation: BatchReservation<'a>,
}

fn count_units(
    fragments: impl Iterator<Item = Result<Fragment>>,
    header: &Header,
    index: &FeatureIndex,
    config: &CountingConfig,
    threads: usize,
    in_flight_bytes: usize,
    order: InputOrder,
) -> Result<Counter> {
    let plan = crate::counting::CountingPlan::new(config);
    let mut templates = 0;
    let mut read_ends = 0;
    let n_features = index.n_features();
    const QUEUE_SIZE: usize = 4;
    let budget = BatchBudget::new(in_flight_bytes);
    let batch_bytes = (in_flight_bytes / threads.saturating_add(QUEUE_SIZE + 1)).clamp(1, 1 << 20);
    let batch_capacity = (batch_bytes / size_of::<Fragment>()).clamp(1, 256);
    let (tx, rx) = sync_channel::<QueuedBatch<'_>>(QUEUE_SIZE);
    let mut producer_error: Option<Error> = None;
    let worker_counters = std::thread::scope(|scope| {
        let rx = Arc::new(Mutex::new(rx));
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                let rx = Arc::clone(&rx);
                scope.spawn(move || {
                    let mut counter = Counter::new_lazy(n_features);
                    let mut stats = Stats::default();
                    let mut scratch = AssignmentScratch::new(index, header);
                    loop {
                        let received = rx.lock().expect("receiver mutex").recv();
                        match received {
                            Ok(QueuedBatch {
                                units,
                                _reservation,
                            }) => {
                                for fragment in units {
                                    let assignment = assign_with_scratch(
                                        &fragment,
                                        index,
                                        header,
                                        plan,
                                        &mut stats,
                                        &mut scratch,
                                    );
                                    counter.add(&assignment);
                                }
                            }
                            Err(_) => break,
                        }
                    }
                    counter.stats = stats;
                    counter
                })
            })
            .collect();
        drop(rx);
        let mut batch = Vec::with_capacity(batch_capacity);
        let mut heap = 0usize;
        let dispatch = |batch: &mut Vec<Fragment>, heap: &mut usize| {
            let units = std::mem::replace(batch, Vec::with_capacity(batch_capacity));
            let bytes = std::mem::take(heap) + units.capacity() * size_of::<Fragment>();
            let reservation = budget.reserve(bytes);
            tx.send(QueuedBatch {
                units,
                _reservation: reservation,
            })
            .is_ok()
        };
        let mut enqueue = |unit: Fragment| {
            let bytes = unit_heap_bytes(&unit);
            let next = heap
                .saturating_add(bytes)
                .saturating_add((batch.len() + 1) * size_of::<Fragment>());
            if !batch.is_empty() && next > batch_bytes && !dispatch(&mut batch, &mut heap) {
                return false;
            }
            heap = heap.saturating_add(bytes);
            batch.push(unit);
            if batch.len() == batch_capacity
                || heap.saturating_add(batch.capacity() * size_of::<Fragment>()) >= batch_bytes
            {
                dispatch(&mut batch, &mut heap)
            } else {
                true
            }
        };
        'produce: for fragment in fragments {
            let fragment = match fragment {
                Ok(group) => group,
                Err(error) => {
                    producer_error = Some(error);
                    break;
                }
            };
            if config.unit != CountingUnit::Alignment {
                let (groups, ends) = template_counts(&fragment);
                templates += groups;
                read_ends += ends;
            }
            let units = match pairing::assemble_units(fragment, plan, order) {
                Ok(units) => units,
                Err(error) => {
                    producer_error = Some(error);
                    break;
                }
            };
            for unit in units {
                if !enqueue(unit) {
                    break 'produce;
                }
            }
        }
        if producer_error.is_none() && !batch.is_empty() {
            let _ = dispatch(&mut batch, &mut heap);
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
    let mut merged = Counter::try_merge_thread_counters(worker_counters)?;
    if config.unit != CountingUnit::Alignment {
        merged.stats.templates = Some(templates);
        merged.stats.read_ends = Some(read_ends);
    }
    Ok(merged)
}

fn template_counts(fragment: &Fragment) -> (u64, u64) {
    // The common case has one read group. Count observed ends by bit mask
    // and allocate a map only for names shared by different libraries.
    let first = fragment.records[0].rg.as_deref();
    let mask = |r: &crate::alignment::AlignmentRecord| {
        let flags = crate::alignment::SamFlags(r.flag);
        if flags.read1() {
            1u8
        } else if flags.read2() {
            2
        } else {
            4
        }
    };
    if fragment.records.iter().all(|r| r.rg.as_deref() == first) {
        let ends = fragment.records.iter().fold(0u8, |m, r| m | mask(r));
        return (1, u64::from(ends.count_ones()));
    }
    let mut groups = std::collections::HashMap::new();
    for r in &fragment.records {
        *groups.entry(r.rg.as_deref()).or_insert(0u8) |= mask(r);
    }
    (
        groups.len() as u64,
        groups.values().map(|m| u64::from(m.count_ones())).sum(),
    )
}

// Retain the first available source for each field independently. An
// incomplete first sample must not hide conflicts between later samples.
#[derive(Default)]
struct ContigEvidence {
    length: Option<(u64, usize)>,
    md5: Option<(Box<str>, usize)>,
}

struct CohortDictionary {
    evidence: Vec<ContigEvidence>,
    confirmed: Option<bool>,
}

impl CohortDictionary {
    fn new(index: &FeatureIndex, samples: usize) -> Self {
        let mut evidence = Vec::new();
        if samples > 1 {
            evidence.resize_with(index.chromosomes.len(), ContigEvidence::default);
        }
        Self {
            evidence,
            confirmed: (samples > 1).then_some(!index.chromosomes.is_empty()),
        }
    }

    /// Compare by annotation ID, never by the header-local sequence number.
    fn observe(
        &mut self,
        reader: &Reader,
        index: &FeatureIndex,
        inputs: &[CountInput],
        sample: usize,
    ) -> Result<Vec<String>> {
        let mut present = vec![false; index.chromosomes.len()];
        for (name, observed) in reader.reference_dictionary() {
            let Some(chr) = index.chr_id(name) else {
                continue;
            };
            present[chr as usize] = true;
            let path = &inputs[sample].path;
            if let (Some(length), Some(end)) = (observed.length, index.selected_end(chr))
                && end > length
            {
                return Err(Error::Format(format!(
                    "alignment {path}, reference {name}: selected annotation end {end} exceeds @SQ LN {length}"
                )));
            }
            let Some(previous) = self.evidence.get_mut(chr as usize) else {
                continue;
            };
            if let Some(length) = observed.length {
                let (expected, source) = *previous.length.get_or_insert((length, sample));
                if length != expected {
                    return Err(Error::Format(format!(
                        "reference {name}: conflicting @SQ LN between {} ({expected}) and {path} ({length})",
                        inputs[source].path
                    )));
                }
            } else {
                self.confirmed = Some(false);
            }
            if let Some(md5) = observed.md5.as_deref() {
                if !valid_m5(md5) {
                    return Err(Error::Format(format!(
                        "alignment {path}, reference {name}: invalid @SQ M5"
                    )));
                }
                let (expected, source) = previous.md5.get_or_insert_with(|| (md5.into(), sample));
                if !expected.eq_ignore_ascii_case(md5) {
                    return Err(Error::Format(format!(
                        "reference {name}: conflicting @SQ M5 between {} and {path}",
                        inputs[*source].path
                    )));
                }
            } else {
                self.confirmed = Some(false);
            }
        }
        let mut missing = Vec::new();
        if present.contains(&false) {
            if self.confirmed.is_some() {
                self.confirmed = Some(false);
            }
            if !reader.header.ref_names.is_empty() {
                missing.extend(
                    index
                        .chromosomes
                        .iter()
                        .zip(present)
                        .filter(|(_, seen)| !seen)
                        .map(|(name, _)| name.clone()),
                );
            }
        }
        Ok(missing)
    }
}

#[derive(Default)]
struct ReferenceCheck {
    matched: Vec<String>,
    missing_evidence: Vec<String>,
    absent_from_annotation: Vec<String>,
    absent_from_alignment: Vec<String>,
    missing_selected_contigs: Vec<String>,
    warning: Option<String>,
}

/// Distinguish established agreement, incomplete evidence and conflicts.
fn check_reference(
    reader: &Reader,
    dictionary: &ReferenceDictionary,
    index: &FeatureIndex,
    path: &str,
    coverage: ReferenceCoverage,
    reference_order: Option<&[String]>,
) -> Result<ReferenceCheck> {
    let mut shared_counted_reference = false;
    let mut check = ReferenceCheck::default();
    for (name, observed) in reader.reference_dictionary() {
        let Some(expected) = dictionary.get(name) else {
            check.absent_from_annotation.push(name.to_owned());
            continue;
        };
        let location = || format!("alignment {path}, reference {name}");
        if let (Some(actual), Some(required)) = (observed.length, expected.length)
            && actual != required
        {
            return Err(Error::Format(format!(
                "{}: @SQ length {actual} disagrees with KREF annotation length {required}",
                location()
            )));
        }
        if let Some(md5) = observed.md5.as_deref()
            && !valid_m5(md5)
        {
            return Err(Error::Format(format!("{}: invalid @SQ M5", location())));
        }
        match (observed.md5.as_deref(), expected.md5.as_deref()) {
            (Some(actual), Some(required)) if !actual.eq_ignore_ascii_case(required) => {
                return Err(Error::Format(format!(
                    "{}: @SQ M5 {actual} disagrees with KREF annotation M5 {required}",
                    location()
                )));
            }
            (Some(_), Some(_)) if observed.length.is_some() && expected.length.is_some() => {
                shared_counted_reference |= index.chr_id(name).is_some();
                check.matched.push(name.to_owned());
            }
            _ => check.missing_evidence.push(name.to_owned()),
        }
    }
    let alignment_names: std::collections::BTreeSet<_> = reader
        .reference_dictionary()
        .map(|(name, _)| name)
        .collect();
    check.absent_from_alignment.extend(
        dictionary
            .keys()
            .filter(|name| !alignment_names.contains(name.as_str()))
            .cloned(),
    );
    check.missing_selected_contigs = index
        .chromosomes
        .iter()
        .filter(|name| !alignment_names.contains(name.as_str()))
        .cloned()
        .collect();
    if coverage != ReferenceCoverage::Shared && !check.missing_selected_contigs.is_empty() {
        return Err(Error::Config(format!(
            "alignment {path}: selected annotation contigs absent from the alignment dictionary: {}",
            check.missing_selected_contigs.join(", ")
        )));
    }
    if matches!(
        coverage,
        ReferenceCoverage::Complete | ReferenceCoverage::Ordered
    ) && (!check.absent_from_alignment.is_empty() || !check.absent_from_annotation.is_empty())
    {
        return Err(Error::Config(format!(
            "alignment {path}: complete reference coverage requires equal dictionary names (only in annotation: {:?}, only in alignment: {:?})",
            check.absent_from_alignment, check.absent_from_annotation
        )));
    }
    if coverage == ReferenceCoverage::Ordered
        && reader
            .reference_dictionary()
            .map(|(name, _)| name)
            .ne(reference_order
                .ok_or_else(|| Error::Config("missing source FASTA order".into()))?
                .iter()
                .map(String::as_str))
    {
        return Err(Error::Config(format!(
            "alignment {path}: alignment dictionary order disagrees with the KREF FASTA order"
        )));
    }
    let unverified = check.missing_evidence.len();
    if unverified > 0 || !shared_counted_reference {
        let detail = if unverified > 0 {
            format!("{unverified} shared reference(s) lack LN or M5")
        } else {
            "no verifiable shared reference with selected annotation features".to_owned()
        };
        check.warning = Some(format!(
            "alignment {path}: KREF annotation reference identity unverified ({detail})"
        ));
    }
    Ok(check)
}

struct LoadedFeatures {
    feature_type: String,
    group_by: String,
    annotation_format: String,
    records: Vec<FeatureRecord>,
    index: FeatureIndex,
    fingerprint: String,
    dictionary: Option<ReferenceDictionary>,
    provenance: Option<kci::BuildProvenance>,
    reference_order: Option<Vec<String>>,
    topologies: ReferenceTopologies,
}

/// Loads annotation features from `--annotation` or `--index`.
fn load_features(
    params: &CountParams,
    group_requirement: GroupValueRequirement,
    verify: ReferenceVerification,
    coverage: ReferenceCoverage,
    retain_gtf_attributes: bool,
    transcript_exons: bool,
) -> Result<LoadedFeatures> {
    let memory_limit = usize::try_from(params.memory_limit).unwrap_or(usize::MAX);
    if let Some(index_path) = &params.index {
        if params.annotation.is_some() {
            return Err(Error::Config("--annotation conflicts with --index".into()));
        }
        if params.alias_map.is_some() {
            return Err(Error::Config(
                "--alias-map is fixed by the KCI index; set it when building the index".into(),
            ));
        }
        if verify != ReferenceVerification::Dictionary {
            return Err(Error::Config(
                "sequence or semantic verification requires the original KREF annotation".into(),
            ));
        }
        let (kci_index, memory) =
            kci::load_file_with_budget(index_path, memory_limit, params.memory_limit)?;
        check_index_settings(params, &kci_index, group_requirement)?;
        let total = kci_index.ensure_counting_budget(memory)?;
        if params.verbose {
            progress(
                params,
                format!(
                    "KCI table estimate: {} decoded bytes, {total} with feature unions, limit {} bytes",
                    memory.decoded_bytes, memory.limit_bytes
                ),
            );
        }
        let fingerprint = format!("kci-{:016x}", kci_index.content_fingerprint());
        let provenance = kci_index.provenance().cloned();
        let feature_type = kci_index.feature_type().to_owned();
        let group_by = kci_index.group_by().to_owned();
        let annotation_format = kci_index.format().to_owned();
        let load_phases = kci_index.load_phases;
        let unions = Instant::now();
        let (index, dictionary, reference_order, topologies) = kci_index.into_counting_parts();
        if params.verbose
            && let Some(phases) = load_phases
        {
            progress(
                params,
                format!(
                    "KCI reading, decoding and checksums took {:?}, structural validation took {:?}, feature unions took {:?}",
                    phases.read_decode_and_checksums,
                    phases.structural_validation,
                    unions.elapsed()
                ),
            );
        }
        return Ok(LoadedFeatures {
            feature_type,
            group_by,
            annotation_format,
            records: Vec::new(),
            index,
            fingerprint,
            dictionary,
            provenance,
            reference_order,
            topologies,
        });
    }
    let Some(annotation_path) = &params.annotation else {
        return Err(Error::Config(
            "either --annotation or --index is required".to_string(),
        ));
    };
    let group_values = match group_requirement {
        GroupValueRequirement::Inherit => GroupValuePolicy::default(),
        GroupValueRequirement::Require(policy) => policy,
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
    let mut load_options =
        AnnotationLoadOptions::new(verify, memory_limit, params.tmp_dir.as_deref())
            .with_reference_order(coverage == ReferenceCoverage::Ordered);
    load_options.retain_gtf_attributes = retain_gtf_attributes;
    load_options.transcript_exons = transcript_exons;
    let annotation::ParsedAnnotation {
        records,
        dictionary,
        reference_order,
        topologies,
    } = annotation::parse_with_dictionary(
        annotation_path,
        format,
        &params.feature_type,
        &params.group_by,
        alias.as_ref(),
        group_values,
        load_options,
    )?;
    let index = FeatureIndex::build(&records)?;
    let fingerprint = file_fingerprint(annotation_path)?;
    Ok(LoadedFeatures {
        feature_type: params.feature_type.clone(),
        group_by: params.group_by.clone(),
        annotation_format: annotation_format_name(format).into(),
        records,
        index,
        provenance: Some(kci::BuildProvenance {
            group_values: group_values.name(),
            source_fingerprint: fingerprint.clone(),
            aliases: alias.map(AliasMap::into_map).unwrap_or_default(),
        }),
        fingerprint,
        dictionary,
        reference_order,
        topologies,
    })
}

/// Absent requirements inherit the build settings stored in the index.
fn check_index_settings(
    params: &CountParams,
    index: &kci::KciIndex,
    group_requirement: GroupValueRequirement,
) -> Result<()> {
    if let GroupValueRequirement::Require(policy) = group_requirement {
        let expected = policy.name();
        match index.provenance().map(|provenance| provenance.group_values) {
            Some(actual) if actual == expected => {}
            Some(actual) => {
                return Err(Error::Config(format!(
                    "--group-values {expected} conflicts with the KCI index built with --group-values {actual}"
                )));
            }
            None => {
                return Err(Error::Config(format!(
                    "KCI lacks provenance to verify --group-values {expected}; rebuild the index"
                )));
            }
        }
    }
    let format = params
        .annotation_format
        .as_deref()
        .map(parse_annotation_format)
        .transpose()?
        .map(annotation_format_name);
    let requirements = [
        (
            "--feature-type",
            (params.feature_type_explicit || params.feature_type != "exon")
                .then_some(params.feature_type.as_str()),
            index.feature_type(),
        ),
        (
            "--group-by",
            (params.group_by_explicit || params.group_by != "gene_id")
                .then_some(params.group_by.as_str()),
            index.group_by(),
        ),
        ("--format", format, index.format()),
    ];
    for (flag, required, actual) in requirements {
        if let Some(expected) = required
            && expected != actual
        {
            return Err(Error::Config(format!(
                "{flag} {expected} conflicts with the KCI index built with {flag} {actual}; \
                 rebuild the index or pass the matching {flag}"
            )));
        }
    }
    Ok(())
}

/// Whether a fractional threshold is unusable (NaN or outside 0..=1).
fn fraction_out_of_range(fraction: f64) -> bool {
    fraction.is_nan() || !(0.0..=1.0).contains(&fraction)
}

pub(crate) fn annotation_format_name(format: AnnotationFormat) -> &'static str {
    match format {
        AnnotationFormat::Gtf => "gtf",
        AnnotationFormat::Gff3 => "gff3",
        AnnotationFormat::Bed3 => "bed3",
        AnnotationFormat::Bed6 => "bed",
        AnnotationFormat::Bed12 => "bed12",
        AnnotationFormat::Saf => "saf",
        #[cfg(feature = "kref")]
        AnnotationFormat::Kref => "kref",
    }
}

pub(crate) fn parse_annotation_format(name: &str) -> Result<AnnotationFormat> {
    match name.to_ascii_lowercase().as_str() {
        "gtf" => Ok(AnnotationFormat::Gtf),
        "gff3" | "gff" => Ok(AnnotationFormat::Gff3),
        "bed" => Ok(AnnotationFormat::Bed6),
        "bed3" => Ok(AnnotationFormat::Bed3),
        "bed12" => Ok(AnnotationFormat::Bed12),
        "saf" => Ok(AnnotationFormat::Saf),
        #[cfg(feature = "kref")]
        "kref" => Ok(AnnotationFormat::Kref),
        #[cfg(not(feature = "kref"))]
        "kref" => Err(Error::Config(
            "KREF input requires the kref Cargo feature".into(),
        )),
        other => Err(Error::Config(format!(
            "unknown annotation format `{other}`: expected gtf, gff3, bed, bed3, bed12 or saf"
        ))),
    }
}

/// FNV-1a 64 over the file bytes, read in chunks.
pub(crate) fn file_fingerprint(path: &Path) -> Result<String> {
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

fn progress(params: &CountParams, message: String) {
    if !params.quiet {
        eprintln!("kira-count: {message}");
    }
}

#[test]
fn work_budget_limits_counter_replication_and_queue_size() {
    assert_eq!(work_budget(64, 10_000, 0), (1, 0, 1));
    assert_eq!(
        work_budget(64, 10_000, 4_000_000),
        (4, 2_000_000, 1_000_000)
    );
}

#[test]
fn batch_budget_keeps_exclusive_large_reservations_until_drop() {
    let budget = BatchBudget::new(100);
    let first = budget.reserve(30);
    let second = budget.reserve(70);
    assert!(!budget.fits(*budget.used.lock().unwrap(), 1));
    drop(first);
    assert!(budget.fits(*budget.used.lock().unwrap(), 30));
    assert!(!budget.fits(*budget.used.lock().unwrap(), 31));
    drop(second);
    let large = budget.reserve(101);
    assert!(!budget.fits(*budget.used.lock().unwrap(), 1));
    drop(large);
    assert_eq!(*budget.used.lock().unwrap(), 0);
}
