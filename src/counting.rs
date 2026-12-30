//! Counting engine: filters, overlap resolution and assignment.
//!
//! Weights are fixed-point integers scaled by [`SCALE`]. Integer accumulation
//! is independent of thread order. Each inexact division loses less than
//! one fixed-point step. [`Stats::rounding_loss_upper_bound`] tracks the
//! accumulated error bound.
//!
//! In HTSeq fraction mode, each hit receives a share based on the number
//! of overlapping features. With featureCounts `--fraction`, `-M` divides
//! by NH and `-O` divides by the number of assigned features. Enabling
//! both multiplies the denominators. The default policy tracks absent NH
//! in [`Stats::missing_nh`] and uses a multiplicity of one for weighting.
//!
//! Filter order (applied in [`assign`]):
//! 1. unmapped -> `NotAligned`
//! 2. qc_fail / duplicate / secondary / supplementary by flags
//!    (`primary_only` drops both secondary and supplementary)
//! 3. MAPQ < min_mapq -> `TooLowQual` (unavailable MAPQ 255 passes, as in
//!    HTSeq 2.0.5; the `htseq` profile applies the threshold to the whole
//!    counting unit — one low-MAPQ mate rejects the pair)
//! 4. NH > 1 -> tracked as multimapping; policy applied at step 10 (the
//!    `htseq` profile accounts NH>1 units BEFORE the MAPQ check and skips
//!    them there under `--nonunique none`; other profiles with the
//!    default `--nonunique none` classify NH>1 units as `AlignmentNotUnique`
//!    right after the MAPQ check, before feature assignment)
//! 5. proper_pair / mate_unmapped / fragment length bounds
//! 6. strandedness vs feature strand (Forward: single-end reads share the
//!    feature strand, pairs take read1 same + read2 opposite; Reverse
//!    inverts; unstranded features always match)
//! 7. union of `aligned_blocks` across all surviving records ->
//!    `FeatureIndex::query` -> `resolve_mode`
//! 8. min_overlap_bases / min_read_overlap_fraction /
//!    min_feature_overlap_fraction / largest_overlap / assign_to_all
//! 9. multiple intervals of the SAME meta-feature are deduplicated by the
//!    interned feature id and count once
//! 10. `NonUnique` policy. More than one distinct feature is `Ambiguous`
//!     (HTSeq semantics), except that `--nonunique fraction`/`all` share
//!     the unit between all overlapping features while still recording
//!     `__ambiguous`, and `--nonunique random` scores exactly ONE
//!     candidate deterministically (HTSeq 2.0.5: counted as ambiguous AND
//!     ALSO counted uniformly at random to one of the features);
//!     `assign_to_all` implements featureCounts `-O`.

use std::collections::BTreeMap;

use crate::alignment::{AlignmentRecord, Header, SamFlags};
use crate::index::FeatureIndex;
use crate::interval::{
    Interval, OverlapMode, Strand, merge_segments, overlap_length, resolve_mode,
};

/// Which records form one counting unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CountingUnit {
    /// Every alignment record counts on its own.
    Alignment,
    /// Records for a single read end within one named template.
    Read,
    /// Paired records count as one fragment (default HTSeq behavior).
    #[default]
    Fragment,
}

/// Strand protocol of the assay.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Strandedness {
    /// Ignore strand.
    #[default]
    Unstranded,
    /// Forward protocol: read1 shares the feature strand.
    Forward,
    /// Reverse protocol: read1 opposes the feature strand.
    Reverse,
}

impl CountingUnit {
    /// Stable identifier used in run and matrix metadata.
    pub fn name(self) -> &'static str {
        match self {
            Self::Alignment => "alignment",
            Self::Read => "read",
            Self::Fragment => "fragment",
        }
    }
}

/// Policy for alignments with `NH > 1`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NonUnique {
    /// Do not count multimappers (HTSeq default).
    #[default]
    None,
    /// Count every hit at full weight (HTSeq `--nonunique all`).
    All,
    /// Fractional `1/n` per overlapping feature, no NH division (HTSeq
    /// `--nonunique fraction`).
    Fraction,
    /// Pick one hit deterministically (seeded SplitMix64, no rand
    /// dependency).
    Random,
}

/// Independent policy for reads reporting multiple alignment loci.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum MultimappingPolicy {
    None,
    All,
    Fractional,
    /// Weight each explicitly identified locus by 1/NH.
    Loci,
}

/// Independent policy for a locus overlapping multiple feature groups.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum FeatureAssignmentPolicy {
    None,
    All,
    Fractional,
    Random,
}

/// Behavior when an eligible alignment lacks an NH tag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, clap::ValueEnum)]
pub enum MissingNhPolicy {
    /// Reject observed alternative mappings under the native unique-only policy.
    Detect,
    #[default]
    Include,
    Exclude,
    Error,
}

/// Explicit handling of alternative and supplementary records.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum RecordPolicy {
    Ignore,
    Score,
}

/// Policy for paired reads mapping to different references.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, clap::ValueEnum)]
pub enum DiscordantPolicy {
    #[default]
    Include,
    Exclude,
    Error,
}

/// Record filters; `Default` is the NATIVE profile (nothing filtered).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Filters {
    /// Grouping limits applied before assigning paired fragments or reads.
    pub collation: crate::pairing::CollationLimits,
    /// Apply featureCounts fragment-level filters and exclusive reporting.
    pub featurecounts_profile: bool,
    /// Reject unpaired records in a mixed paired-end library.
    pub exclude_unpaired: bool,
    /// Minimum MAPQ; unavailable MAPQ (255) passes the filter (HTSeq
    /// 2.0.5 `-a` comparison).
    pub min_mapq: u8,
    /// Drop secondary alignments (flag 0x100).
    pub skip_secondary: bool,
    /// Drop supplementary alignments (flag 0x800).
    pub skip_supplementary: bool,
    /// Drop duplicates (flag 0x400).
    pub skip_duplicate: bool,
    /// Drop QC failures (flag 0x200).
    pub skip_qc_fail: bool,
    /// Require the proper-pair flag.
    pub require_proper_pair: bool,
    /// Policy for discordant inter-reference fragments.
    pub discordant: DiscordantPolicy,
    /// Drop records whose mate is unmapped.
    pub skip_unmapped_mate: bool,
    /// Drop both secondary and supplementary records.
    pub primary_only: bool,
    /// Minimum template length (0-length TLEN passes).
    pub min_fragment_len: Option<u64>,
    /// Maximum template length (0-length TLEN passes).
    pub max_fragment_len: Option<u64>,
    /// Minimum read-feature overlap in bases.
    pub min_overlap_bases: u64,
    /// Minimum overlap as a fraction of the read's QUERY span: the sum of
    /// all query-consuming CIGAR operations (`M`, `I`, `S`, `=`, `X`), i.e.
    /// the full read length including soft clips and insertions. Applied
    /// per fragment as summed per-read overlap bases divided by query span.
    pub min_read_overlap_fraction: f64,
    /// Minimum overlap as a fraction of the feature length.
    pub min_feature_overlap_fraction: f64,
    /// Keep only the feature(s) with the largest overlap.
    pub largest_overlap: bool,
    /// Assign to every overlapping feature (featureCounts `-O`).
    pub assign_to_all: bool,
    /// Optional independent mapping policy, overriding legacy NonUnique.
    pub multimapping_policy: Option<MultimappingPolicy>,
    /// Optional independent feature policy, overriding legacy NonUnique.
    pub assignment_policy: Option<FeatureAssignmentPolicy>,
    /// Explicit missing-NH behavior.
    pub missing_nh: MissingNhPolicy,
    /// Weight each assigned feature by `1/(n * nh)`.
    pub fractional: bool,
}

/// Complete counting configuration.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CountingConfig {
    /// Grouping unit (evaluated by the caller when building fragments).
    pub unit: CountingUnit,
    /// Overlap resolution mode.
    pub mode: OverlapMode,
    /// Strand protocol.
    pub strandedness: Strandedness,
    /// Multimapping policy.
    pub nonunique: NonUnique,
    /// Record filters.
    pub filters: Filters,
    /// Seed for `NonUnique::Random`.
    pub seed: u64,
    /// HTSeq 2.0.5 multimapper accounting: every NH>1 unit increments
    /// `__alignment_not_unique` before feature categorization and is
    /// skipped entirely under `--nonunique none`; `all`/`fraction`/
    /// `random` still score it. Other profiles keep the per-record MAPQ
    /// filter and evaluate NH afterwards; with the default
    /// `--nonunique none` an NH>1 unit is classified as
    /// `AlignmentNotUnique` immediately after the MAPQ check — before
    /// strand/overlap resolution — so featureCounts separates
    /// `Unassigned_MultiMapping` from `Unassigned_NoFeatures` exactly
    /// like the reference. The pairing pipeline also reads this
    /// flag to score single-end records independently.
    pub htseq_accounting: bool,
}

/// A QNAME group or an assembled unit of records for assignment.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Fragment {
    /// Shared QNAME of the records.
    pub qname: String,
    /// All records of the unit.
    pub records: Vec<AlignmentRecord>,
}

/// Assignment outcome category.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AssignmentStatus {
    /// Fully removed by flag or pairing policies.
    Filtered,
    /// Counted for one or more features.
    Assigned,
    /// No feature overlapped (`__no_feature`).
    NoFeature,
    /// More than one distinct feature without `-O` (`__ambiguous`).
    Ambiguous,
    /// Every record failed the MAPQ filter (`__too_low_aQual`).
    TooLowQual,
    /// Every record unmapped (`__not_aligned`).
    NotAligned,
    /// Multimapping dropped by `NonUnique::None`
    /// (`__alignment_not_unique`).
    AlignmentNotUnique,
}

/// Result of assigning one unit.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Assignment {
    /// Outcome category.
    pub status: AssignmentStatus,
    /// `(feature id, fixed-point weight)` pairs; empty unless `Assigned`.
    pub contributions: Vec<(u32, i128)>,
    /// A multimapping unit that was still SCORED under the HTSeq
    /// accounting (`--nonunique all`/`fraction`/`random`):
    /// [`crate::aggregate::Counter::add`] then records
    /// `__alignment_not_unique` in addition to the status counter.
    /// Dropped multimappers report
    /// [`AssignmentStatus::AlignmentNotUnique`] instead and keep this
    /// false.
    pub multimapped: bool,
}

/// Fixed-point scale: 1.0 == `SCALE`.
pub const SCALE: i128 = 1_000_000_000;

/// Running counters for one counting pass.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Stats {
    /// Raw alignment records observed.
    pub total_records: u64,
    /// Observed (QNAME, RG) templates and distinct read ends. Unavailable
    /// for record-wise counting, which does not collate input.
    pub templates: Option<u64>,
    pub read_ends: Option<u64>,
    /// Units that reached feature lookup, including those without hits.
    pub eligible_units: u64,
    /// Positive contributions before per-feature accumulation.
    pub feature_assignments: u64,
    /// Counting units processed.
    pub total_units: u64,
    /// Units assigned to at least one feature.
    pub assigned: u64,
    /// Units with no overlapping feature.
    pub no_feature: u64,
    /// Upper bound on fixed-point units lost to integer truncation.
    pub rounding_loss_upper_bound: u64,
    /// Units ambiguous between distinct features.
    pub ambiguous: u64,
    /// Units failing the MAPQ filter entirely.
    pub too_low_qual: u64,
    /// Units with no mapped record.
    pub not_aligned: u64,
    /// Units dropped by `NonUnique::None`.
    pub alignment_not_unique: u64,
    /// Alignment records excluded as secondary (flag 0x100); reported as
    /// featureCounts `Unassigned_Secondary`.
    pub secondary: u64,
    /// Fragments rejected for one mapped end.
    pub singleton: u64,
    /// Reads rejected because their type does not match the declared library.
    pub read_type: u64,
    /// Fragments excluded as chimeric.
    pub chimera: u64,
    /// Units rejected by fragment length.
    pub fragment_length: u64,
    /// Units rejected for duplicate flags.
    pub duplicate: u64,
    /// Units failing overlap length thresholds in the presence of eligible overlaps.
    pub overlap_length: u64,
    /// Units fully removed by flag or pairing filters.
    pub filtered: u64,
    /// Units whose NH exceeds 1 (independent of the policy outcome).
    pub multimapping: u64,
    /// Units with at least one record lacking NH.
    pub missing_nh: u64,
    /// Units with explicit alternative mapping evidence and missing NH.
    pub observed_multimapping: u64,
    /// Units with records on references absent from the header.
    pub unknown_chromosome: u64,
    /// Non-fatal diagnostics.
    pub warnings: Vec<String>,
    /// Additional diagnostics beyond the retained examples.
    pub warnings_omitted: u64,
}

impl Stats {
    const MAX_WARNINGS: usize = 16;

    pub(crate) fn warn(&mut self, message: impl FnOnce() -> String) {
        if self.warnings.len() < Self::MAX_WARNINGS {
            self.warnings.push(message());
        } else {
            self.warnings_omitted = self.warnings_omitted.saturating_add(1);
        }
    }

    /// Adds another pass's counters into this one (thread merge).
    pub fn merge(&mut self, other: &Stats) {
        for (total, add) in [
            (&mut self.templates, other.templates),
            (&mut self.read_ends, other.read_ends),
        ] {
            if let Some(n) = add {
                *total.get_or_insert(0) += n;
            }
        }
        self.eligible_units += other.eligible_units;
        self.feature_assignments += other.feature_assignments;
        self.total_records += other.total_records;
        self.total_units += other.total_units;
        self.assigned += other.assigned;
        self.rounding_loss_upper_bound += other.rounding_loss_upper_bound;
        self.no_feature += other.no_feature;
        self.ambiguous += other.ambiguous;
        self.too_low_qual += other.too_low_qual;
        self.not_aligned += other.not_aligned;
        self.alignment_not_unique += other.alignment_not_unique;
        self.secondary += other.secondary;
        self.filtered += other.filtered;
        self.singleton += other.singleton;
        self.read_type += other.read_type;
        self.chimera += other.chimera;
        self.fragment_length += other.fragment_length;
        self.duplicate += other.duplicate;
        self.overlap_length += other.overlap_length;
        self.multimapping += other.multimapping;
        self.missing_nh += other.missing_nh;
        self.observed_multimapping += other.observed_multimapping;
        self.unknown_chromosome += other.unknown_chromosome;
        for message in &other.warnings {
            self.warn(|| message.clone());
        }
        self.warnings_omitted = self.warnings_omitted.saturating_add(other.warnings_omitted);
    }
}

/// Assigns one fragment to features.
///
/// The unit is whatever the caller grouped into `fragment`; `unit` in the
/// config documents the grouping contract. All records in `fragment` are
/// evaluated together (see the module-level filter order).
pub fn assign(
    fragment: &Fragment,
    index: &FeatureIndex,
    header: &Header,
    cfg: &CountingConfig,
    stats: &mut Stats,
) -> Assignment {
    let mut scratch = AssignmentScratch::new(index, header);
    assign_with_scratch(
        fragment,
        index,
        header,
        CountingPlan::new(cfg),
        stats,
        &mut scratch,
    )
}

/// Effective, independent decisions used by assignment and output writers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResolvedPolicy {
    /// Treatment of distinct mapping loci.
    pub mapping: MultimappingPolicy,
    /// Treatment of distinct overlapping features.
    pub assignment: FeatureAssignmentPolicy,
    report_ambiguous: bool,
    ambiguous_status: bool,
    random_multimapper: bool,
}

impl ResolvedPolicy {
    /// Whether a count can carry a non-integral weight.
    pub fn fractional(self) -> bool {
        matches!(
            self.mapping,
            MultimappingPolicy::Fractional | MultimappingPolicy::Loci
        ) || self.assignment == FeatureAssignmentPolicy::Fractional
    }
}

impl CountingConfig {
    /// Resolve legacy flags once per decision. Explicit policies take precedence.
    pub fn resolved_policy(&self) -> ResolvedPolicy {
        let f = &self.filters;
        let legacy = f.assignment_policy.is_none() && f.multimapping_policy.is_none();
        let mapping = f.multimapping_policy.unwrap_or(match self.nonunique {
            NonUnique::None => MultimappingPolicy::None,
            NonUnique::All if legacy && f.fractional => MultimappingPolicy::Fractional,
            _ => MultimappingPolicy::All,
        });
        let assignment = f.assignment_policy.unwrap_or_else(|| {
            if f.assign_to_all {
                if f.fractional || self.nonunique == NonUnique::Fraction {
                    FeatureAssignmentPolicy::Fractional
                } else {
                    FeatureAssignmentPolicy::All
                }
            } else {
                match self.nonunique {
                    NonUnique::None => FeatureAssignmentPolicy::None,
                    NonUnique::All if legacy && f.fractional => FeatureAssignmentPolicy::Fractional,
                    NonUnique::All => FeatureAssignmentPolicy::All,
                    NonUnique::Fraction => FeatureAssignmentPolicy::Fractional,
                    NonUnique::Random => FeatureAssignmentPolicy::Random,
                }
            }
        });
        ResolvedPolicy {
            mapping,
            assignment,
            report_ambiguous: !f.featurecounts_profile && (!legacy || !f.assign_to_all),
            ambiguous_status: legacy || self.htseq_accounting,
            random_multimapper: legacy && self.nonunique == NonUnique::Random,
        }
    }

    fn passes_native_pair_filters(&self, record: &AlignmentRecord) -> bool {
        let p = &self.filters;
        let flag = SamFlags(record.flag);
        let len = u64::from(record.tlen.unsigned_abs());
        (!p.require_proper_pair || flag.proper_pair())
            && (!p.skip_unmapped_mate || !flag.mate_unmapped())
            && (len == 0
                || (p.min_fragment_len.is_none_or(|min| len >= min)
                    && p.max_fragment_len.is_none_or(|max| len <= max)))
    }
}

/// Immutable per-run decisions shared by the producer and all counting workers.
/// Raw options are resolved outside the record loop.
#[derive(Clone, Copy)]
pub(crate) struct CountingPlan<'a> {
    pub config: &'a CountingConfig,
    pub policy: ResolvedPolicy,
    pub require_nh: bool,
    pub strict_loci: bool,
    pub validate_mapping_denominator: bool,
    pub native_fractional: bool,
}

impl<'a> CountingPlan<'a> {
    pub fn new(config: &'a CountingConfig) -> Self {
        let policy = config.resolved_policy();
        let strict_loci = policy.mapping == MultimappingPolicy::Loci;
        let native_fractional = policy.mapping == MultimappingPolicy::Fractional
            && !config.htseq_accounting
            && !config.filters.featurecounts_profile;
        let require_nh = strict_loci
            || config.filters.missing_nh == MissingNhPolicy::Error
            || (native_fractional && config.filters.missing_nh == MissingNhPolicy::Detect);
        Self {
            config,
            policy,
            require_nh,
            strict_loci,
            validate_mapping_denominator: strict_loci || native_fractional,
            native_fractional,
        }
    }

    /// Only eligible mappings need enough evidence to distinguish loci.
    pub(crate) fn needs_locus(self, record: &AlignmentRecord) -> bool {
        !SamFlags(record.flag).supplementary() && self.scored_record(record)
    }

    pub(crate) fn scored_record(self, record: &AlignmentRecord) -> bool {
        let f = SamFlags(record.flag);
        let p = &self.config.filters;
        if f.unmapped()
            || (f.supplementary()
                && (p.skip_supplementary || p.primary_only || self.native_fractional))
            || record.pos.is_none()
            || (f.secondary() && (p.skip_secondary || p.primary_only))
            || (f.qc_fail() && p.skip_qc_fail)
        {
            return false;
        }
        p.featurecounts_profile
            || self.config.htseq_accounting
            || (self.config.passes_native_pair_filters(record)
                && !(p.skip_duplicate && f.duplicate())
                && record.mapq.is_none_or(|q| q >= p.min_mapq))
    }

    pub fn rejects_multimapping(self) -> bool {
        self.policy.mapping == MultimappingPolicy::None
    }
}

/// Worker-local reusable query buffers and header-to-index reference mapping.
pub(crate) struct AssignmentScratch {
    references: Vec<Option<u32>>,
    candidates: Vec<u32>,
    blocks: Vec<Interval>,
    mate_support: Vec<u8>,
}

impl AssignmentScratch {
    pub(crate) fn new(index: &FeatureIndex, header: &Header) -> Self {
        Self {
            references: header
                .ref_names
                .iter()
                .map(|name| index.chr_id(name))
                .collect(),
            candidates: Vec::new(),
            blocks: Vec::new(),
            mate_support: Vec::new(),
        }
    }
}

pub(crate) fn assign_with_scratch(
    fragment: &Fragment,
    index: &FeatureIndex,
    header: &Header,
    plan: CountingPlan<'_>,
    stats: &mut Stats,
    scratch: &mut AssignmentScratch,
) -> Assignment {
    let cfg = plan.config;
    let filters = &cfg.filters;
    stats.total_records += fragment.records.len() as u64;
    stats.total_units += 1;
    // 1. unmapped -> NotAligned.
    let mapped: Vec<&AlignmentRecord> = fragment
        .records
        .iter()
        .filter(|r| !SamFlags(r.flag).unmapped() && r.pos.is_some())
        .collect();
    if mapped.is_empty() {
        stats.not_aligned += 1;
        return Assignment {
            status: AssignmentStatus::NotAligned,
            contributions: Vec::new(),
            multimapped: false,
        };
    }

    // featureCounts reports the first applicable exclusion in a fixed order.
    // Evaluate those exclusions on the complete mapped unit before removing
    // individual records, since one failing mate can determine the result.
    if filters.featurecounts_profile {
        let paired = cfg.unit == CountingUnit::Fragment;
        let low_quality = !mapped
            .iter()
            .any(|r| r.mapq.is_none_or(|q| q >= filters.min_mapq));
        let failure = if filters.exclude_unpaired
            && mapped.iter().any(|r| !SamFlags(r.flag).paired())
        {
            stats.read_type += 1;
            Some(AssignmentStatus::Filtered)
        } else if filters.skip_unmapped_mate
            && (mapped.iter().any(|r| SamFlags(r.flag).mate_unmapped())
                || mapped.iter().any(|r| !SamFlags(r.flag).paired())
                || (paired
                    && (!mapped.iter().any(|r| SamFlags(r.flag).read1())
                        || !mapped.iter().any(|r| SamFlags(r.flag).read2()))))
        {
            stats.singleton += 1;
            Some(AssignmentStatus::Filtered)
        } else if !paired && low_quality {
            stats.too_low_qual += 1;
            Some(AssignmentStatus::TooLowQual)
        } else if filters.discordant == DiscordantPolicy::Exclude && cross_reference_pair(&mapped) {
            stats.chimera += 1;
            Some(AssignmentStatus::Filtered)
        } else if (filters.min_fragment_len.is_some() || filters.max_fragment_len.is_some()) && {
            let len = mapped
                .iter()
                .map(|record| u64::from(record.tlen.unsigned_abs()))
                .max()
                .unwrap_or(0);
            filters.min_fragment_len.is_some_and(|m| len < m)
                || filters.max_fragment_len.is_some_and(|m| len > m)
        } {
            stats.fragment_length += 1;
            Some(AssignmentStatus::Filtered)
        } else if filters.skip_duplicate && mapped.iter().any(|r| SamFlags(r.flag).duplicate()) {
            stats.duplicate += 1;
            Some(AssignmentStatus::Filtered)
        } else if plan.rejects_multimapping()
            && mapped.iter().any(|r| r.nh.is_some_and(|nh| nh > 1))
        {
            stats.multimapping += 1;
            stats.alignment_not_unique += 1;
            Some(AssignmentStatus::AlignmentNotUnique)
        } else if filters.skip_secondary && mapped.iter().all(|r| SamFlags(r.flag).secondary()) {
            stats.secondary += 1;
            Some(AssignmentStatus::Filtered)
        } else if low_quality {
            stats.too_low_qual += 1;
            Some(AssignmentStatus::TooLowQual)
        } else {
            None
        };
        if let Some(status) = failure {
            if status == AssignmentStatus::Filtered {
                stats.filtered += 1;
            }
            return Assignment {
                status,
                contributions: Vec::new(),
                multimapped: false,
            };
        }
    }

    if cfg.htseq_accounting
        && fragment.records.iter().any(|r| {
            let f = SamFlags(r.flag);
            f.paired()
                && ((filters.skip_secondary && f.secondary())
                    || (filters.skip_supplementary && f.supplementary()))
        })
    {
        stats.filtered += 1;
        return Assignment {
            status: AssignmentStatus::Filtered,
            contributions: Vec::new(),
            multimapped: false,
        };
    }

    // 2. flag filters (qc_fail, duplicate, secondary, supplementary).
    // Secondary exclusions are counted per record (featureCounts
    // `Unassigned_Secondary`).
    let mut dropped_secondary = 0u64;
    let mut dropped_multimapping = 0u64;
    let kept: Vec<&AlignmentRecord> = mapped
        .into_iter()
        .filter(|r| {
            let f = SamFlags(r.flag);
            if filters.primary_only && (f.secondary() || f.supplementary()) {
                return false;
            }
            if filters.skip_secondary && f.secondary() {
                // featureCounts 2.1.1 checks NH>1 before the 0x100
                // exclusion (readSummary.c), so under the featureCounts
                // profile a dropped secondary record with NH>1 is
                // `Unassigned_MultiMapping`, not `Unassigned_Secondary`.
                if !cfg.htseq_accounting
                    && plan.rejects_multimapping()
                    && r.nh.is_some_and(|nh| nh > 1)
                {
                    dropped_multimapping += 1;
                } else {
                    dropped_secondary += 1;
                }
                return false;
            }
            if (filters.skip_supplementary || plan.native_fractional) && f.supplementary() {
                return false;
            }
            if filters.skip_duplicate && f.duplicate() && !filters.featurecounts_profile {
                return false;
            }
            if !filters.featurecounts_profile
                && !cfg.htseq_accounting
                && !cfg.passes_native_pair_filters(r)
            {
                return false;
            }
            !(filters.skip_qc_fail && f.qc_fail())
        })
        .collect();
    if filters.featurecounts_profile {
        stats.secondary +=
            u64::from(dropped_secondary > 0 && kept.is_empty() && dropped_multimapping == 0);
        stats.alignment_not_unique += u64::from(dropped_multimapping > 0 && kept.is_empty());
    } else {
        stats.secondary += dropped_secondary;
        stats.alignment_not_unique += dropped_multimapping;
    }
    let mut kept = kept;
    if kept.is_empty() {
        stats.filtered += 1;
        return Assignment {
            status: AssignmentStatus::Filtered,
            contributions: Vec::new(),
            multimapped: false,
        };
    }

    // 3/4. MAPQ and NH multiplicity. The htseq profile follows executed
    // HTSeq 2.0.5 order: NH>1 is accounted in `__alignment_not_unique`
    // BEFORE the MAPQ check (NH=2 with MAPQ 5 lands in
    // `__alignment_not_unique` — and under `--nonunique all` in BOTH that
    // and `__too_low_aQual`), under `--nonunique none` a multimapping
    // unit is skipped there, and the MAPQ threshold applies to the WHOLE
    // counting unit (one mate below `-a` rejects the entire pair).
    // Other profiles keep the per-record MAPQ filter and evaluate NH
    // afterwards.
    let (nh_max, multimapping, any_missing_nh);
    if cfg.htseq_accounting {
        nh_max = kept.iter().filter_map(|r| r.nh).max();
        any_missing_nh = kept.iter().any(|r| r.nh.is_none());
        multimapping = nh_max.is_some_and(|n| n > 1);
        if any_missing_nh {
            stats.missing_nh += 1;
        }
        if multimapping {
            stats.multimapping += 1;
            stats.alignment_not_unique += 1;
            if plan.rejects_multimapping() {
                return Assignment {
                    status: AssignmentStatus::AlignmentNotUnique,
                    contributions: Vec::new(),
                    multimapped: false,
                };
            }
        }
        if fragment
            .records
            .iter()
            .any(|r| r.mapq.is_some_and(|q| q < filters.min_mapq))
        {
            stats.too_low_qual += 1;
            return Assignment {
                status: AssignmentStatus::TooLowQual,
                contributions: Vec::new(),
                multimapped: multimapping,
            };
        }
    } else {
        if !filters.featurecounts_profile {
            kept.retain(|r| r.mapq.is_none_or(|q| q >= filters.min_mapq));
        }
        if kept.is_empty() {
            stats.too_low_qual += 1;
            return Assignment {
                status: AssignmentStatus::TooLowQual,
                contributions: Vec::new(),
                multimapped: false,
            };
        }
        nh_max = kept.iter().filter_map(|r| r.nh).max();
        any_missing_nh = kept.iter().any(|r| r.nh.is_none());
        let observed_multiple = any_missing_nh
            && filters.missing_nh == MissingNhPolicy::Detect
            && kept.iter().any(|r| SamFlags(r.flag).secondary());
        multimapping = nh_max.is_some_and(|n| n > 1) || observed_multiple;
        if any_missing_nh {
            stats.missing_nh += 1;
        }
        if observed_multiple && stats.observed_multimapping == 0 {
            stats.warn(|| "Secondary alignment observed without complete NH evidence".into());
        }
        stats.observed_multimapping += u64::from(observed_multiple);
        if multimapping {
            stats.multimapping += 1;
            // Real featureCounts detects NH>1 alignments before feature
            // assignment: under the default `--nonunique none` the unit is
            // `Unassigned_MultiMapping` even when nothing overlaps it, so
            // classify it here instead of falling through to the
            // no-feature early return.
            if plan.rejects_multimapping() {
                stats.alignment_not_unique += 1;
                return Assignment {
                    status: AssignmentStatus::AlignmentNotUnique,
                    contributions: Vec::new(),
                    multimapped: false,
                };
            }
        }
    }
    if any_missing_nh
        && (filters.missing_nh == MissingNhPolicy::Exclude
            || (plan.native_fractional && filters.missing_nh != MissingNhPolicy::Include))
    {
        stats.alignment_not_unique += 1;
        return Assignment {
            status: AssignmentStatus::AlignmentNotUnique,
            contributions: Vec::new(),
            multimapped: false,
        };
    }
    let nh_effective = i128::from(nh_max.unwrap_or(1).max(1));

    // Multimappers scored past this point still record
    // `__alignment_not_unique` (see [`Assignment::multimapped`]); the
    // NH accounting itself already happened before the MAPQ check.
    let htseq_multimapped = cfg.htseq_accounting && multimapping;
    if !filters.featurecounts_profile
        && filters.discordant == DiscordantPolicy::Exclude
        && unit_discordance(&kept) != Some(false)
    {
        stats.filtered += 1;
        stats.chimera += u64::from(unit_discordance(&kept) == Some(true));
        return Assignment {
            status: AssignmentStatus::Filtered,
            contributions: Vec::new(),
            multimapped: false,
        };
    }

    stats.eligible_units += 1;
    let previous_overlap_length = stats.overlap_length;
    let candidates = overlap_candidates(&kept, index, header, cfg, stats, &fragment.qname, scratch);
    if candidates.is_empty() {
        if stats.overlap_length == previous_overlap_length {
            stats.no_feature += 1;
        }
        return Assignment {
            status: AssignmentStatus::NoFeature,
            contributions: Vec::new(),
            multimapped: htseq_multimapped,
        };
    }

    weight_candidates(
        candidates,
        plan,
        stats,
        fragment,
        header,
        Multiplicity {
            nh: nh_effective,
            multimapping,
            htseq_multimapped,
        },
    )
}

/// Derive the candidate feature set and measure geometry independently of
/// how eligible features and alternative alignment loci are weighted.
fn overlap_candidates(
    kept: &[&AlignmentRecord],
    index: &FeatureIndex,
    header: &Header,
    cfg: &CountingConfig,
    stats: &mut Stats,
    qname: &str,
    scratch: &mut AssignmentScratch,
) -> Vec<(u32, u64)> {
    let filters = &cfg.filters;
    // 7. covered blocks per chromosome across all surviving records.
    // Both compatibility profiles test each end against the selected strand.
    let strand_blocks = (cfg.htseq_accounting || filters.featurecounts_profile)
        && cfg.strandedness != Strandedness::Unstranded;
    let mate_votes = filters.featurecounts_profile
        && cfg.unit == CountingUnit::Fragment
        && !filters.assign_to_all
        && !filters.largest_overlap
        && kept.len() > 1;
    // Without length-dependent filters the union is just a set of IDs.
    // Reuse the worker buffers and skip segment merging and length scans.
    let simple_union = cfg.mode == OverlapMode::Union
        && (!mate_votes
            || (kept.len() == 2
                && kept.iter().all(|r| {
                    let flags = SamFlags(r.flag);
                    flags.read1() != flags.read2()
                })
                && SamFlags(kept[0].flag).read1() != SamFlags(kept[1].flag).read1()))
        && !filters.largest_overlap
        && filters.min_overlap_bases <= 1
        && filters.min_feature_overlap_fraction == 0.0
        && filters.min_read_overlap_fraction == 0.0;
    scratch.candidates.clear();
    if simple_union && mate_votes {
        scratch.mate_support.resize(index.n_features(), 0);
    }
    let mut blocks_by_chr: BTreeMap<(u32, bool), Vec<Interval>> = BTreeMap::new();
    let mut unknown_ref = false;
    let mut unannotated_blocks = false;
    let mut blocks_by_record = Vec::new();
    for record in kept {
        if let Some(ref_id) = record.ref_id
            && ref_id as usize >= header.ref_names.len()
        {
            stats.warn(|| {
                format!(
                    "read `{}`: reference id {ref_id} is outside the header ({} references)",
                    qname,
                    header.ref_names.len()
                )
            });
        }
        if record.ref_id.is_none() {
            if SamFlags(record.flag).unmapped() {
                continue;
            }
            unknown_ref = true;
            unannotated_blocks |= record
                .cigar
                .as_ref()
                .is_some_and(|cigar| cigar.covered_bases().is_ok_and(|n| n > 0));
            continue;
        }
        let (Some(cigar), Some(ref_id), Some(pos)) =
            (record.cigar.as_ref(), record.ref_id, record.pos)
        else {
            continue;
        };
        // The @SQ header order and the index's sorted chromosome interning
        // are different id spaces: match the reference BY NAME. A
        // chromosome present in the header but absent from the annotation
        // contributes no features.
        if let Some(chr_id) = scratch.references.get(ref_id as usize).copied().flatten() {
            if simple_union {
                if let Err(message) = cigar.aligned_blocks_on_reference_into(
                    pos,
                    header.circular_length(ref_id),
                    &mut scratch.blocks,
                ) {
                    stats.warn(|| format!("read `{qname}`: {message}"));
                    continue;
                }
                for block in &scratch.blocks {
                    index.visit_overlaps(chr_id, block, |fid, _| {
                        let strand = index.feature_strands[fid as usize];
                        if cfg.strandedness == Strandedness::Unstranded
                            || if strand_blocks {
                                orientation_ok(record, strand, cfg.strandedness)
                            } else {
                                kept.iter()
                                    .all(|r| orientation_ok(r, strand, cfg.strandedness))
                            }
                        {
                            if mate_votes {
                                let mask = &mut scratch.mate_support[fid as usize];
                                let first = *mask == 0;
                                *mask |= if SamFlags(record.flag).read1() { 1 } else { 2 };
                                if !first {
                                    return;
                                }
                            }
                            scratch.candidates.push(fid);
                        }
                    });
                }
                continue;
            }
            match cigar.aligned_blocks_on_reference(pos, header.circular_length(ref_id)) {
                // A CIGAR without reference-covering ops (only S/I/H/P)
                // aligns zero reference bases; an empty entry would later
                // index an empty merged block list.
                Ok(mut blocks) if !blocks.is_empty() => {
                    if mate_votes
                        || filters.min_read_overlap_fraction > 0.0
                        || (filters.featurecounts_profile && filters.largest_overlap)
                    {
                        merge_segments(&mut blocks);
                        blocks_by_record.push((chr_id, blocks.clone(), *record));
                    }
                    let forward =
                        strand_blocks && orientation_ok(record, Strand::Forward, cfg.strandedness);
                    blocks_by_chr
                        .entry((chr_id, forward))
                        .or_default()
                        .extend(blocks)
                }
                Ok(_) => {}
                Err(message) => stats.warn(|| format!("read `{}`: {message}", qname)),
            }
        } else if cigar.covered_bases().is_ok_and(|n| n > 0) {
            unannotated_blocks = true;
        }
    }
    if unknown_ref {
        stats.unknown_chromosome += 1;
        if stats.unknown_chromosome == 1 {
            stats.warn(|| "reference name missing from SAM dictionary or annotation".into());
        }
    }
    // HTSeq aborts feature lookup for the entire paired unit when any
    // covered block lies on a chromosome absent from the annotation.
    if cfg.htseq_accounting && unannotated_blocks {
        return Vec::new();
    }
    if simple_union {
        scratch.candidates.sort_unstable();
        if mate_votes {
            // Multiple exons and repeated blocks on one end count as one vote.
            // Clear only the touched slots before reusing the worker scratch.
            let shared = scratch
                .candidates
                .iter()
                .any(|&id| scratch.mate_support[id as usize] == 3);
            scratch.candidates.retain(|&id| {
                let mask = std::mem::take(&mut scratch.mate_support[id as usize]);
                !shared || mask == 3
            });
        } else {
            scratch.candidates.dedup();
        }
        return scratch.candidates.iter().map(|&fid| (fid, 1)).collect();
    }
    if blocks_by_chr.is_empty()
        || (cfg.mode == OverlapMode::IntersectionStrict && unannotated_blocks)
    {
        return Vec::new();
    }

    // 6/7. strand eligibility + overlap resolution per chromosome.
    // Reduce local hit sets across all chromosomes. Empty local strict
    // intersections count even if no feature overlaps those positions.
    let mut candidate_overlaps: BTreeMap<u32, u64> = BTreeMap::new();
    let mut intersection: Option<std::collections::BTreeSet<u32>> = None;
    // Subread filters individual annotation intervals before grouping by
    // gene. A junction read can pass for one exon and fail for the next.
    let filter_exons = filters.featurecounts_profile && filters.min_feature_overlap_fraction > 0.0;
    let mut qualifying = BTreeMap::<(u32, u32, bool), Vec<Interval>>::new();
    for ((chr_id, forward), mut merged) in blocks_by_chr {
        merge_segments(&mut merged);
        if filter_exons {
            scratch.candidates.clear();
            let mut parts = std::collections::BTreeSet::new();
            for block in &merged {
                index.visit_overlaps(chr_id, block, |fid, interval| {
                    parts.insert((fid, interval));
                });
            }
            for (fid, interval) in parts {
                let covered = overlap_length(&merged, std::slice::from_ref(&interval));
                if covered as f64 / interval.len() as f64 + 1e-9
                    >= filters.min_feature_overlap_fraction
                {
                    let segments = qualifying.entry((chr_id, fid, forward)).or_default();
                    if segments.is_empty() {
                        scratch.candidates.push(fid);
                    }
                    segments.push(interval);
                }
            }
            for &fid in &scratch.candidates {
                merge_segments(
                    qualifying
                        .get_mut(&(chr_id, fid, forward))
                        .expect("qualified exon"),
                );
            }
        } else {
            index.query_blocks_into(chr_id, &merged, &mut scratch.candidates);
        }
        let segments = |fid| {
            if filter_exons {
                qualifying[&(chr_id, fid, forward)].as_slice()
            } else {
                index.segments(chr_id, fid)
            }
        };
        let eligible: Vec<(u32, &[Interval])> = scratch
            .candidates
            .drain(..)
            .filter(|fid| {
                let feature_strand = index
                    .feature_strands
                    .get(*fid as usize)
                    .copied()
                    .unwrap_or(Strand::Unknown);
                feature_strand == Strand::Unknown
                    || cfg.strandedness == Strandedness::Unstranded
                    || if strand_blocks {
                        forward == (feature_strand == Strand::Forward)
                    } else {
                        kept.iter()
                            .all(|r| orientation_ok(r, feature_strand, cfg.strandedness))
                    }
            })
            .map(|fid| (fid, segments(fid)))
            .collect();
        let hits = resolve_mode(cfg.mode, &merged, &eligible);
        if cfg.mode != OverlapMode::Union {
            let include = cfg.mode == OverlapMode::IntersectionStrict
                || eligible
                    .iter()
                    .any(|(_, segments)| overlap_length(&merged, segments) > 0);
            if include {
                let hit_set: std::collections::BTreeSet<u32> = hits.iter().copied().collect();
                intersection = Some(match intersection.take() {
                    None => hit_set,
                    Some(previous) => previous.intersection(&hit_set).copied().collect(),
                });
            }
        }
        for fid in hits {
            let overlap = overlap_length(&merged, segments(fid));
            *candidate_overlaps.entry(fid).or_insert(0) += overlap;
        }
    }

    if cfg.mode != OverlapMode::Union {
        candidate_overlaps
            .retain(|fid, _| intersection.as_ref().is_some_and(|hits| hits.contains(fid)));
    }

    // 8. overlap thresholds and selection. The read overlap fraction is
    // `overlap_bases / query_span`, where query_span sums every
    // query-consuming CIGAR operation (`M`, `I`, `S`, `=`, `X`) — the full
    // read length including soft clips and insertions
    // (see `Filters::min_read_overlap_fraction`).
    let mut query_span: u64 = 0;
    if filters.min_read_overlap_fraction > 0.0 {
        for record in kept {
            let Some(cigar) = &record.cigar else {
                continue;
            };
            match cigar.query_span() {
                // Saturating on overflow keeps a pathological CIGAR from
                // passing the threshold; real reads never approach u64.
                Ok(span) => query_span = query_span.saturating_add(span),
                Err(message) => stats.warn(|| format!("read `{}`: {message}", qname)),
            }
        }
    }
    let contribution = |chr: u32, blocks: &[Interval], record: &AlignmentRecord, fid: u32| {
        if strand_blocks
            && !orientation_ok(
                record,
                index.feature_strands[fid as usize],
                cfg.strandedness,
            )
        {
            return 0;
        }
        let segments = if filter_exons {
            qualifying
                .get(&(
                    chr,
                    fid,
                    strand_blocks && orientation_ok(record, Strand::Forward, cfg.strandedness),
                ))
                .map_or(&[][..], Vec::as_slice)
        } else {
            index.segments(chr, fid)
        };
        overlap_length(blocks, segments)
    };
    let had_candidates = !candidate_overlaps.is_empty();
    let candidates: Vec<(u32, u64)> = candidate_overlaps
        .into_iter()
        .filter(|(fid, overlap)| {
            if *overlap < filters.min_overlap_bases {
                return false;
            }
            if filters.min_read_overlap_fraction > 0.0 {
                // Count query bases separately for each mate: overlapping
                // mates contribute two observations to the query fraction.
                let read_overlap: u64 = blocks_by_record
                    .iter()
                    .map(|(chr, blocks, record)| contribution(*chr, blocks, record, *fid))
                    .sum();
                let fraction = read_overlap as f64 / query_span.max(1) as f64;
                if fraction + 1e-9 < filters.min_read_overlap_fraction {
                    return false;
                }
            }
            if !filter_exons && filters.min_feature_overlap_fraction > 0.0 {
                let feature_len: u64 = index.feature_length(*fid);
                let fraction = *overlap as f64 / feature_len.max(1) as f64;
                if fraction + 1e-9 < filters.min_feature_overlap_fraction {
                    return false;
                }
            }
            true
        })
        .collect();
    let mut candidates = candidates;
    if candidates.is_empty() && had_candidates && filters.featurecounts_profile {
        stats.overlap_length += 1;
    }
    if filters.featurecounts_profile && filters.largest_overlap {
        for (fid, overlap) in &mut candidates {
            *overlap = blocks_by_record
                .iter()
                .map(|(chr, blocks, record)| contribution(*chr, blocks, record, *fid))
                .sum();
        }
    }
    // A feature supported by both mates wins over a feature seen by
    // one mate in default featureCounts fragment assignment.
    if mate_votes && candidates.len() > 1 {
        for (fid, score) in &mut candidates {
            *score = blocks_by_record
                .iter()
                .filter(|(chr, blocks, record)| contribution(*chr, blocks, record, *fid) > 0)
                .count() as u64;
        }
    }
    if (filters.largest_overlap || mate_votes) && candidates.len() > 1 {
        let best = candidates.iter().map(|(_, o)| *o).max().unwrap_or(0);
        candidates.retain(|(_, o)| *o == best);
    }
    candidates
}

struct Multiplicity {
    nh: i128,
    multimapping: bool,
    htseq_multimapped: bool,
}

/// Apply the resolved assignment and mapping policies to eligible features.
fn weight_candidates(
    candidates: Vec<(u32, u64)>,
    plan: CountingPlan<'_>,
    stats: &mut Stats,
    fragment: &Fragment,
    header: &Header,
    multiplicity: Multiplicity,
) -> Assignment {
    let Multiplicity {
        nh: nh_effective,
        multimapping,
        htseq_multimapped,
    } = multiplicity;
    // 9. distinct meta-features only (fids already deduplicated).

    let cfg = plan.config;
    let policy = plan.policy;
    let ambiguous = candidates.len() > 1;
    let report = ambiguous
        && (policy.assignment == FeatureAssignmentPolicy::None || policy.report_ambiguous);
    stats.ambiguous += u64::from(report);
    let mapping_divisor = if matches!(
        policy.mapping,
        MultimappingPolicy::Fractional | MultimappingPolicy::Loci
    ) {
        nh_effective
    } else {
        1
    };
    let assignment = if multimapping && policy.random_multimapper {
        FeatureAssignmentPolicy::Random
    } else {
        policy.assignment
    };
    let divisor = mapping_divisor
        * if assignment == FeatureAssignmentPolicy::Fractional {
            candidates.len() as i128
        } else {
            1
        };
    let weight = SCALE / divisor;
    let contributions: Vec<_> = match assignment {
        FeatureAssignmentPolicy::None if ambiguous => Vec::new(),
        FeatureAssignmentPolicy::Random => {
            let picked = random_pick(
                fragment,
                header,
                cfg.seed,
                candidates.len(),
                stats.total_units,
            );
            vec![(candidates[picked].0, weight)]
        }
        _ => candidates.iter().map(|(fid, _)| (*fid, weight)).collect(),
    };
    if SCALE % divisor != 0 {
        stats.rounding_loss_upper_bound += contributions.len() as u64;
    }
    stats.feature_assignments += if weight > 0 {
        contributions.len() as u64
    } else {
        0
    };
    stats.assigned += u64::from(!contributions.is_empty() && weight > 0);
    Assignment {
        status: if contributions.is_empty() || (report && policy.ambiguous_status) {
            AssignmentStatus::Ambiguous
        } else {
            AssignmentStatus::Assigned
        },
        contributions,
        multimapped: htseq_multimapped,
    }
}

/// Actual mapped ends settle a missing RNEXT, while a singleton without
/// mate information remains unresolved.
pub(crate) fn unit_discordance(records: &[&AlignmentRecord]) -> Option<bool> {
    if cross_reference_pair(records) || records.iter().any(|r| mate_discordance(r) == Some(true)) {
        return Some(true);
    }
    let mut ends = 0u8;
    for r in records {
        let flags = SamFlags(r.flag);
        if flags.paired() && !flags.unmapped() && r.ref_id.is_some() {
            if flags.read1() {
                ends |= 1;
            }
            if flags.read2() {
                ends |= 2;
            }
        }
    }
    if ends != 3 && records.iter().any(|r| mate_discordance(r).is_none()) {
        None
    } else {
        Some(false)
    }
}

/// A split unit can retain only one end. RNEXT still carries the mate's
/// reference, unless the mate was unmapped or its dictionary entry is absent.
pub(crate) fn mate_discordance(record: &AlignmentRecord) -> Option<bool> {
    let flags = SamFlags(record.flag);
    if !flags.paired() || flags.unmapped() || flags.mate_unmapped() {
        return Some(false);
    }
    Some(record.ref_id? != record.mate_ref_id?)
}

/// True when the retained mapped ends of a paired template use different references.
pub(crate) fn cross_reference_pair(records: &[&AlignmentRecord]) -> bool {
    let mut mapped = records.iter().filter_map(|record| {
        let flag = SamFlags(record.flag);
        if flag.paired() && !flag.unmapped() {
            record.ref_id
        } else {
            None
        }
    });
    mapped
        .next()
        .is_some_and(|first| mapped.any(|other| other != first))
}

/// Whether one record's strand is consistent with a feature under a
/// protocol. Unstranded features always match.
fn orientation_ok(record: &AlignmentRecord, feature: Strand, protocol: Strandedness) -> bool {
    if feature == Strand::Unknown || protocol == Strandedness::Unstranded {
        return true;
    }
    let flags = SamFlags(record.flag);
    // Forward protocol: the read shares the feature strand; Reverse
    // protocol inverts; read2 sits opposite read1.
    let mut expected_reverse = match feature {
        Strand::Forward => false,
        Strand::Reverse => true,
        Strand::Unknown => return true,
    };
    if protocol == Strandedness::Reverse {
        expected_reverse = !expected_reverse;
    }
    if flags.read2() {
        expected_reverse = !expected_reverse;
    }
    flags.reverse() == expected_reverse
}

/// Hash the logical unit independently of mate order, worker scheduling
/// and the numeric order of the reference dictionary.
fn random_pick(fragment: &Fragment, header: &Header, seed: u64, n: usize, ordinal: u64) -> usize {
    let mut state = seed ^ fnv1a(fragment.qname.as_bytes());
    if fragment.qname == "*" {
        // Direct calls to assign() do not pass through the input reader.
        state ^= ordinal;
    }
    for r in &fragment.records {
        let mut key = r.pos.unwrap_or(u64::MAX);
        key ^= u64::from(r.flag & 0xc0) << 48;
        // Hit indices may be synthesized in encounter order.
        key ^= u64::from(r.flag & 0x910) << 32;
        if let Some(rg) = &r.rg {
            key ^= fnv1a(rg.as_bytes()).rotate_left(7);
        }
        if let Some(name) = r.ref_id.and_then(|id| header.ref_names.get(id as usize)) {
            key ^= fnv1a(name.as_bytes()).rotate_left(31);
        }
        state = state.wrapping_add(splitmix64(&mut key));
    }
    let value = splitmix64(&mut state);
    (value % n as u64) as usize
}

fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325;
    for byte in bytes {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aggregate::{Counter, fmt_fixed};
    use crate::annotation::FeatureRecord;
    use crate::cigar::Cigar;
    use crate::index::FeatureIndex;
    use std::collections::BTreeSet;

    /// Builds a record with common defaults.
    fn record(
        qname: &str,
        flag: u16,
        ref_id: Option<u32>,
        pos: Option<u64>,
        cigar: &str,
    ) -> AlignmentRecord {
        AlignmentRecord {
            qname: qname.to_string(),
            flag,
            ref_id,
            pos,
            mapq: Some(30),
            cigar: Some(Cigar::parse_sam(cigar).expect("cigar")),
            mate_ref_id: None,
            mate_pos: None,
            tlen: 0,
            nh: Some(1),
            hi: None,
            rg: None,
            cb: None,
            ub: None,
        }
    }

    fn feature(group: &str, chr: &str, strand: Strand, segments: Vec<Interval>) -> FeatureRecord {
        let start = segments.iter().map(|s| s.start).min().expect("non-empty");
        let end = segments.iter().map(|s| s.end).max().expect("non-empty");
        FeatureRecord {
            group_id: group.to_string(),
            chr: chr.to_string(),
            start,
            end,
            strand,
            feature_type: "exon".to_string(),
            attrs: Default::default(),
            blocks: segments,
            parents: Vec::new(),
        }
    }

    fn iv(start: u64, end: u64) -> Interval {
        Interval::new(start, end).expect("interval")
    }

    /// One-gene index: segments [0,100) on chr0.
    fn single_feature_index() -> FeatureIndex {
        let records = vec![feature("G", "chr0", Strand::Forward, vec![iv(0, 100)])];
        FeatureIndex::build(&records).expect("index")
    }

    fn header_for(index: &FeatureIndex) -> Header {
        Header {
            ref_names: index.chromosomes.clone(),
            ..Header::default()
        }
    }

    fn native() -> CountingConfig {
        CountingConfig::default()
    }

    fn assigned_ids(a: &Assignment) -> Vec<u32> {
        a.contributions.iter().map(|(fid, _)| *fid).collect()
    }

    fn fragment(qname: &str, records: Vec<AlignmentRecord>) -> Fragment {
        Fragment {
            qname: qname.to_string(),
            records,
        }
    }

    #[test]
    fn no_feature_when_read_outside() {
        let index = single_feature_index();
        let header = header_for(&index);
        let cfg = native();
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r1", vec![record("r1", 0, Some(0), Some(500), "50M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
        assert!(a.contributions.is_empty());
        assert_eq!(stats.no_feature, 1);
        assert_eq!(stats.total_units, 1);
    }

    #[test]
    fn cigar_without_reference_ops_gives_no_feature() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut stats = Stats::default();
        // `10S` consumes no reference bases (only S/I/H/P): the read must
        // not panic and must not be assigned to any feature.
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(0), "10S")]),
            &index,
            &header,
            &native(),
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
        assert!(a.contributions.is_empty());
        assert_eq!(stats.no_feature, 1);
        assert_eq!(stats.assigned, 0);
    }

    #[test]
    fn single_gene_counts_once_across_exons_and_splice() {
        let records = vec![feature(
            "G",
            "chr0",
            Strand::Unknown,
            vec![iv(0, 30), iv(1030, 1050)],
        )];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        // Both exon blocks of the same meta-feature, plus the spliced
        // version: each contributes exactly once.
        for read in [
            fragment("r", vec![record("r", 0, Some(0), Some(0), "30M1000N20M")]),
            fragment(
                "r",
                vec![
                    record("r", 0, Some(0), Some(0), "30M"),
                    record("r", 0, Some(0), Some(1030), "20M"),
                ],
            ),
        ] {
            let mut stats = Stats::default();
            let a = assign(&read, &index, &header, &native(), &mut stats);
            assert_eq!(a.status, AssignmentStatus::Assigned);
            assert_eq!(assigned_ids(&a), vec![0]);
            assert_eq!(a.contributions[0].1, SCALE);
            assert_eq!(stats.assigned, 1);
        }
    }

    #[test]
    fn ambiguous_between_distinct_genes_and_o_flag() {
        let records = vec![
            feature("A", "chr0", Strand::Unknown, vec![iv(0, 50)]),
            feature("B", "chr0", Strand::Unknown, vec![iv(60, 110)]),
        ];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        let mut stats = Stats::default();
        let read = fragment("r", vec![record("r", 0, Some(0), Some(45), "25M")]);
        let a = assign(&read, &index, &header, &native(), &mut stats);
        assert_eq!(a.status, AssignmentStatus::Ambiguous);
        assert_eq!(stats.ambiguous, 1);

        let mut cfg = native();
        cfg.filters.assign_to_all = true;
        stats = Stats::default();
        let a = assign(&read, &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::Assigned);
        assert_eq!(assigned_ids(&a), vec![0, 1]);
        assert_eq!(a.contributions[0].1, SCALE);
        assert_eq!(stats.assigned, 1);
    }

    #[test]
    fn fractional_weight_splits_between_features() {
        let records = vec![
            feature("A", "chr0", Strand::Unknown, vec![iv(0, 50)]),
            feature("B", "chr0", Strand::Unknown, vec![iv(60, 110)]),
        ];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        let mut cfg = native();
        cfg.filters.assign_to_all = true;
        cfg.filters.fractional = true;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(45), "25M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);
        assert_eq!(a.contributions[0].1, SCALE / 2);
        assert_eq!(a.contributions[1].1, SCALE / 2);
    }

    #[test]
    fn mapq_filter() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut cfg = native();
        cfg.filters.min_mapq = 10;
        let mut stats = Stats::default();
        let mut rec = record("r", 0, Some(0), Some(10), "50M");
        rec.mapq = Some(5);
        let a = assign(&fragment("r", vec![rec]), &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::TooLowQual);
        assert_eq!(stats.too_low_qual, 1);
        // Unavailable MAPQ (255) passes the filter, matching HTSeq 2.0.5.
        let mut rec = record("r", 0, Some(0), Some(10), "50M");
        rec.mapq = None;
        stats = Stats::default();
        let a = assign(&fragment("r", vec![rec]), &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::Assigned);
    }

    #[test]
    fn multimapping_policies() {
        let records = vec![feature("G", "chr0", Strand::Unknown, vec![iv(0, 100)])];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        let mut rec = record("r", 0, Some(0), Some(10), "50M");
        rec.nh = Some(2);

        // None -> AlignmentNotUnique.
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![rec.clone()]),
            &index,
            &header,
            &native(),
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::AlignmentNotUnique);
        assert_eq!(stats.multimapping, 1);

        // All -> full weight.
        let mut cfg = native();
        cfg.nonunique = NonUnique::All;
        stats = Stats::default();
        let a = assign(
            &fragment("r", vec![rec.clone()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);
        assert_eq!(a.contributions[0].1, SCALE);

        // Fraction -> full weight for the one distinct feature; HTSeq
        // 2.0.5 does not divide by the alignment count.
        cfg.nonunique = NonUnique::Fraction;
        stats = Stats::default();
        let a = assign(
            &fragment("r", vec![rec.clone()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);
        assert_eq!(a.contributions[0].1, SCALE);
    }

    /// HTSeq 2.0.5 accounts every NH>1 unit in `__alignment_not_unique`
    /// BEFORE feature categorization: a strand-mismatched multimapper
    /// lands in NU under `--nonunique none` (skipped, no `__no_feature`)
    /// and in BOTH counters under `all`. Non-HTSeq profiles with the
    /// default `--nonunique none` also classify NH>1 units as
    /// `AlignmentNotUnique` right after the MAPQ check (featureCounts
    /// behavior); `--nonunique all` keeps the late policy.
    #[test]
    fn htseq_accounts_multimappers_before_categorization() {
        let records = vec![feature("G", "chr0", Strand::Forward, vec![iv(0, 100)])];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        // Forward protocol rejects the reverse-stranded read, so the
        // feature is strand-filtered out; NH=2 makes it a multimapper.
        let build = || {
            let mut rec = record("r", 0x10, Some(0), Some(10), "50M");
            rec.nh = Some(2);
            rec
        };
        let mut cfg = native();
        cfg.strandedness = Strandedness::Forward;
        cfg.filters.min_mapq = 10;

        // HTSeq `--nonunique none`: accounted, then skipped.
        cfg.htseq_accounting = true;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![build()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::AlignmentNotUnique);
        assert_eq!(stats.alignment_not_unique, 1);
        assert_eq!(stats.no_feature, 0);

        // HTSeq `--nonunique all`: accounted AND still categorized.
        cfg.nonunique = NonUnique::All;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![build()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
        assert_eq!(stats.alignment_not_unique, 1);
        assert_eq!(stats.no_feature, 1);

        // Native profile, default `--nonunique none`: NH>1 is classified
        // as AlignmentNotUnique before strand resolution, never as
        // NoFeature (matches executed featureCounts 2.1.1).
        cfg.htseq_accounting = false;
        cfg.nonunique = NonUnique::None;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![build()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::AlignmentNotUnique);
        assert_eq!(stats.alignment_not_unique, 1);
        assert_eq!(stats.no_feature, 0);

        // Native profile, `--nonunique all`: late policy, plain
        // __no_feature with NU untouched.
        cfg.nonunique = NonUnique::All;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![build()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
        assert_eq!(stats.no_feature, 1);
        assert_eq!(stats.alignment_not_unique, 0);
    }

    /// Non-HTSeq profiles with `--nonunique none` classify every NH>1
    /// unit as `AlignmentNotUnique` immediately after NH is determined —
    /// even at a locus with NO overlapping feature (executed
    /// featureCounts 2.1.1: `Unassigned_MultiMapping=1`,
    /// `Unassigned_NoFeatures=0`). `stats.multimapping` stays 1 (no
    /// double count). With `--nonunique all` the late policy applies and
    /// the same unit stays a plain `__no_feature`.
    #[test]
    fn non_htseq_multimapper_without_features_is_not_unique() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut cfg = native();
        cfg.filters.min_mapq = 10;
        let build = || {
            let mut rec = record("r", 0, Some(0), Some(500), "50M");
            rec.nh = Some(2);
            rec
        };

        cfg.nonunique = NonUnique::None;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![build()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::AlignmentNotUnique);
        assert_eq!(stats.alignment_not_unique, 1);
        assert_eq!(stats.multimapping, 1);
        assert_eq!(stats.no_feature, 0);

        cfg.nonunique = NonUnique::All;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![build()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
        assert_eq!(stats.no_feature, 1);
        assert_eq!(stats.alignment_not_unique, 0);
    }

    /// `Filters::skip_secondary` counts every excluded 0x100 record in
    /// `stats.secondary` (featureCounts `Unassigned_Secondary`) while the
    /// supplementary record (0x800) is kept and assigned.
    #[test]
    fn skip_secondary_counts_excluded_records() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut cfg = native();
        cfg.filters.skip_secondary = true;
        let mut stats = Stats::default();
        let a = assign(
            &fragment(
                "r",
                vec![
                    record("r", 0, Some(0), Some(10), "50M"),
                    record("r", 0x100, Some(0), Some(10), "50M"),
                    record("r", 0x800, Some(0), Some(20), "50M"),
                ],
            ),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);
        assert_eq!(stats.secondary, 1);
        assert_eq!(stats.multimapping, 0);
    }

    /// featureCounts 2.1.1 checks NH>1 before the 0x100 exclusion, so
    /// with `skip_secondary` (the `--primary` path) a dropped secondary
    /// record with NH>1 is `Unassigned_MultiMapping`
    /// (`alignment_not_unique`), while NH<=1/absent stays
    /// `Unassigned_Secondary`. The HTSeq profile is unaffected.
    #[test]
    fn skip_secondary_multimapper_takes_precedence_over_secondary() {
        let index = single_feature_index();
        let header = header_for(&index);
        let sec_nh = |nh: Option<u32>| {
            let mut rec = record("r", 0x100, Some(0), Some(10), "50M");
            rec.nh = nh;
            fragment("r", vec![rec])
        };

        let mut stats = Stats::default();
        let mut cfg = native(); // featureCounts profile
        cfg.filters.skip_secondary = true;
        let a = assign(&sec_nh(Some(2)), &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::Filtered);
        assert_eq!(stats.alignment_not_unique, 1);
        assert_eq!(stats.secondary, 0);

        let mut stats = Stats::default();
        assign(&sec_nh(Some(1)), &index, &header, &cfg, &mut stats);
        assert_eq!(stats.alignment_not_unique, 0);
        assert_eq!(stats.secondary, 1);

        let mut stats = Stats::default();
        assign(&sec_nh(None), &index, &header, &cfg, &mut stats);
        assert_eq!(stats.alignment_not_unique, 0);
        assert_eq!(stats.secondary, 1);

        // HTSeq profile: classification unchanged.
        let mut htseq = native();
        htseq.htseq_accounting = true;
        htseq.filters.skip_secondary = true;
        let mut stats = Stats::default();
        assign(&sec_nh(Some(2)), &index, &header, &htseq, &mut stats);
        assert_eq!(stats.alignment_not_unique, 0);
        assert_eq!(stats.secondary, 1);
    }

    #[test]
    fn missing_nh_is_tracked_and_counts_as_one() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut stats = Stats::default();
        let mut rec = record("r", 0, Some(0), Some(10), "50M");
        rec.nh = None;
        let a = assign(
            &fragment("r", vec![rec]),
            &index,
            &header,
            &native(),
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);
        assert_eq!(a.contributions[0].1, SCALE);
        assert_eq!(stats.missing_nh, 1);
        assert_eq!(stats.multimapping, 0);
    }

    #[test]
    fn seeded_random_is_deterministic() {
        let records = vec![
            feature("A", "chr0", Strand::Unknown, vec![iv(0, 50)]),
            feature("B", "chr0", Strand::Unknown, vec![iv(60, 110)]),
        ];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        let mut cfg = native();
        cfg.nonunique = NonUnique::Random;
        cfg.seed = 42;
        // The read overlaps both features; -O keeps both candidates so the
        // random policy can pick one.
        cfg.filters.assign_to_all = true;
        let mut rec = record("r", 0, Some(0), Some(45), "25M");
        rec.nh = Some(2);
        let mut stats = Stats::default();
        let first = assign(
            &fragment("r", vec![rec.clone()]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        stats = Stats::default();
        let second = assign(&fragment("r", vec![rec]), &index, &header, &cfg, &mut stats);
        assert_eq!(first.contributions, second.contributions);
        assert_eq!(first.contributions[0].1, SCALE);
    }

    /// `--nonunique random` scores a unit ambiguous between distinct
    /// features (NH=1) to exactly ONE candidate at full weight while
    /// still recording `__ambiguous` (HTSeq 2.0.5: counted as ambiguous
    /// AND ALSO counted uniformly at random to one of the features).
    /// Different QNAMEs must not all collapse onto the same candidate.
    #[test]
    fn random_scores_ambiguous_unit_to_one_feature() {
        let records = vec![
            feature("A", "chr0", Strand::Unknown, vec![iv(0, 50)]),
            feature("B", "chr0", Strand::Unknown, vec![iv(60, 110)]),
        ];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        let mut cfg = native();
        cfg.nonunique = NonUnique::Random;
        cfg.seed = 0;
        let mut picks = BTreeSet::new();
        for qname in ["r1", "r2", "r3", "r4", "r5", "r6", "r7", "r8"] {
            let mut stats = Stats::default();
            let a = assign(
                &fragment(qname, vec![record(qname, 0, Some(0), Some(45), "25M")]),
                &index,
                &header,
                &cfg,
                &mut stats,
            );
            assert_eq!(a.status, AssignmentStatus::Ambiguous, "qname {qname}");
            assert_eq!(stats.ambiguous, 1, "qname {qname}");
            assert_eq!(a.contributions.len(), 1, "random picks one candidate");
            assert_eq!(a.contributions[0].1, SCALE);
            picks.insert(a.contributions[0].0);
        }
        assert!(
            picks.len() > 1,
            "different QNAMEs must not all collapse to the same feature: {picks:?}"
        );
    }

    #[test]
    fn strandedness_single_end_and_pairs() {
        let records = vec![feature("G", "chr0", Strand::Forward, vec![iv(0, 100)])];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);

        // SE: Forward protocol accepts same-strand (non-reverse) reads.
        for (flag, expected) in [(0, true), (0x10, false)] {
            for protocol in [Strandedness::Forward, Strandedness::Reverse] {
                let mut cfg = native();
                cfg.strandedness = protocol;
                let mut stats = Stats::default();
                let a = assign(
                    &fragment("r", vec![record("r", flag, Some(0), Some(10), "50M")]),
                    &index,
                    &header,
                    &cfg,
                    &mut stats,
                );
                let matches = a.status == AssignmentStatus::Assigned;
                let want = match protocol {
                    Strandedness::Forward => expected,
                    Strandedness::Reverse => !expected,
                    Strandedness::Unstranded => true,
                };
                assert_eq!(matches, want, "flag {flag} protocol {protocol:?}");
            }
        }

        // PE: Forward protocol wants read1 same + read2 opposite.
        let mut cfg = native();
        cfg.strandedness = Strandedness::Forward;
        let mut stats = Stats::default();
        let pair = fragment(
            "r",
            vec![
                record("r", 0x1 | 0x2 | 0x40, Some(0), Some(10), "30M"),
                record("r", 0x1 | 0x2 | 0x80 | 0x10, Some(0), Some(150), "30M"),
            ],
        );
        let a = assign(&pair, &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::Assigned);
        // Both reads forward (read2 wrong) -> no feature.
        stats = Stats::default();
        let bad_pair = fragment(
            "r",
            vec![
                record("r", 0x1 | 0x40, Some(0), Some(10), "30M"),
                record("r", 0x1 | 0x80, Some(0), Some(150), "30M"),
            ],
        );
        let a = assign(&bad_pair, &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::NoFeature);
    }

    #[test]
    fn overlap_threshold_filters() {
        let records = vec![feature("G", "chr0", Strand::Unknown, vec![iv(0, 100)])];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);

        // min_overlap_bases: 5 < 10 -> no feature.
        let mut cfg = native();
        cfg.filters.min_overlap_bases = 10;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(98), "5M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);

        // min_read_overlap_fraction: no soft clips, so the query span
        // equals the aligned bases and 5/5 = 1.0 passes 0.9.
        let mut cfg = native();
        cfg.filters.min_read_overlap_fraction = 0.9;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(95), "5M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);

        // Same read with a 45S soft clip: the query span is 50 (M + S),
        // so 5/50 = 0.1 fails 0.9.
        stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(95), "45S5M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);

        // Insertions count into the query span too: 5M2I spans 7 query
        // bases, so 5/7 = 0.71 fails 0.9.
        stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(95), "5M2I")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);

        // min_feature_overlap_fraction: 5/100 = 0.05 fails 0.5.
        let mut cfg = native();
        cfg.filters.min_feature_overlap_fraction = 0.5;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(95), "5M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
    }

    #[test]
    fn largest_overlap_picks_best() {
        let records = vec![
            feature("BIG", "chr0", Strand::Unknown, vec![iv(0, 100)]),
            feature("SMALL", "chr0", Strand::Unknown, vec![iv(95, 110)]),
        ];
        let index = FeatureIndex::build(&records).expect("index");
        let header = header_for(&index);
        let mut cfg = native();
        cfg.filters.assign_to_all = true;
        cfg.filters.largest_overlap = true;
        let mut stats = Stats::default();
        // Read covers 95..100: overlap 5 with both, ties keep both.
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(95), "5M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(assigned_ids(&a), vec![0, 1]);
        // Read covers 90..100: overlap 10 vs 5 -> only BIG.
        stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(90), "10M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(assigned_ids(&a), vec![0]);
    }

    #[test]
    fn flag_filters_drop_or_keep() {
        let index = single_feature_index();
        let header = header_for(&index);
        let cases: [(u16, bool, &str); 5] = [
            (0x100, true, "secondary"),
            (0x800, true, "supplementary"),
            (0x400, true, "duplicate"),
            (0x200, true, "qc fail"),
            (0x0, false, "clean"),
        ];
        for (flag, dropped, name) in cases {
            let mut cfg = native();
            cfg.filters.skip_secondary = true;
            cfg.filters.skip_supplementary = true;
            cfg.filters.skip_duplicate = true;
            cfg.filters.skip_qc_fail = true;
            let mut stats = Stats::default();
            let a = assign(
                &fragment("r", vec![record("r", flag, Some(0), Some(10), "50M")]),
                &index,
                &header,
                &cfg,
                &mut stats,
            );
            assert_eq!(a.contributions.is_empty(), dropped, "case {name}: {a:?}");
        }
        // The default (skip flags false) keeps secondary records.
        let cfg = native();
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0x100, Some(0), Some(10), "50M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::Assigned);
    }

    #[test]
    fn pairing_filters() {
        let index = single_feature_index();
        let header = header_for(&index);

        // require_proper_pair drops SE reads.
        let mut cfg = native();
        cfg.filters.require_proper_pair = true;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, Some(0), Some(10), "50M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert!(a.contributions.is_empty());
        assert_eq!(stats.filtered, 1);

        // skip_unmapped_mate drops records with unmapped mates.
        cfg = native();
        cfg.filters.skip_unmapped_mate = true;
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0x1 | 0x8, Some(0), Some(10), "50M")]),
            &index,
            &header,
            &cfg,
            &mut stats,
        );
        assert!(a.contributions.is_empty());
        assert_eq!(stats.filtered, 1);

        // Fragment length bounds: tlen 500 with max 200 -> filtered.
        cfg = native();
        cfg.filters.max_fragment_len = Some(200);
        let mut stats = Stats::default();
        let mut rec = record("r", 0, Some(0), Some(10), "50M");
        rec.tlen = 500;
        let a = assign(&fragment("r", vec![rec]), &index, &header, &cfg, &mut stats);
        assert!(a.contributions.is_empty());
        assert_eq!(stats.filtered, 1);
        // tlen 0 passes.
        stats = Stats::default();
        let rec = record("r", 0, Some(0), Some(10), "50M");
        let a = assign(&fragment("r", vec![rec]), &index, &header, &cfg, &mut stats);
        assert_eq!(a.status, AssignmentStatus::Assigned);
    }

    #[test]
    fn unmapped_and_unknown_chromosome() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut stats = Stats::default();
        // Fully unmapped fragment.
        let a = assign(
            &fragment("r", vec![record("r", 0x4, None, None, "50M")]),
            &index,
            &header,
            &native(),
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NotAligned);
        assert_eq!(stats.not_aligned, 1);

        // Unknown reference name: ref_id None, diagnostic recorded.
        stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0, None, Some(10), "50M")]),
            &index,
            &header,
            &native(),
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NoFeature);
        assert_eq!(stats.unknown_chromosome, 1);
        assert!(!stats.warnings.is_empty());
    }

    #[test]
    fn not_aligned_takes_precedence_over_no_blocks() {
        let index = single_feature_index();
        let header = header_for(&index);
        let mut stats = Stats::default();
        let a = assign(
            &fragment("r", vec![record("r", 0x4, None, None, "50M")]),
            &index,
            &header,
            &native(),
            &mut stats,
        );
        assert_eq!(a.status, AssignmentStatus::NotAligned);
    }

    /// Independent exhaustive oracle for small unstranded fragments. It
    /// expands CIGARs and annotations to named reference positions,
    /// calculates overlap by set cardinality and computes rational weights.
    mod oracle {
        use super::*;
        use crate::cigar::CigarOp;

        type Position<'a> = (&'a str, u64);
        type NamedWeights = BTreeMap<String, i128>;

        /// Decode reference-covered positions and query length without
        /// invoking the production CIGAR block or span algorithms.
        fn read_positions<'a>(
            record: &AlignmentRecord,
            header: &'a Header,
        ) -> (BTreeSet<Position<'a>>, usize) {
            let mut covered = BTreeSet::new();
            let mut query = 0;
            let mut position = record.pos.expect("mapped position");
            let chr = header.ref_names[record.ref_id.expect("mapped reference") as usize].as_str();
            for &(op, length) in &record.cigar.as_ref().expect("CIGAR").0 {
                match op {
                    CigarOp::M | CigarOp::Eq | CigarOp::X => {
                        for _ in 0..length {
                            covered.insert((chr, position));
                            position += 1;
                            query += 1;
                        }
                    }
                    CigarOp::N | CigarOp::D => position += u64::from(length),
                    CigarOp::I | CigarOp::S => query += length as usize,
                    CigarOp::H | CigarOp::P => {}
                }
            }
            (covered, query)
        }

        pub(super) fn oracle_assign(
            frag: &Fragment,
            features: &[FeatureRecord],
            header: &Header,
            cfg: &CountingConfig,
        ) -> (AssignmentStatus, NamedWeights, bool, u64) {
            let mapped: Vec<_> = frag
                .records
                .iter()
                .filter(|r| r.flag & 4 == 0 && r.pos.is_some())
                .collect();
            if mapped.is_empty() {
                return (AssignmentStatus::NotAligned, BTreeMap::new(), false, 0);
            }
            let nh = mapped.iter().filter_map(|r| r.nh).max().unwrap_or(1);
            let mapping = cfg
                .filters
                .multimapping_policy
                .expect("explicit mapping policy");
            if nh > 1 && mapping == MultimappingPolicy::None {
                return (
                    AssignmentStatus::AlignmentNotUnique,
                    BTreeMap::new(),
                    false,
                    0,
                );
            }

            // Annotation ID is the feature identity, even if a group has
            // multiple overlapping records or spans different references.
            let mut feature_bases: BTreeMap<&str, BTreeSet<Position<'_>>> = BTreeMap::new();
            for feature in features {
                let positions = feature_bases.entry(feature.group_id.as_str()).or_default();
                for block in &feature.blocks {
                    positions
                        .extend((block.start..block.end).map(|pos| (feature.chr.as_str(), pos)));
                }
            }
            let mut read_bases: BTreeSet<Position<'_>> = BTreeSet::new();
            let reads: Vec<_> = mapped.iter().map(|r| read_positions(r, header)).collect();
            for (positions, _) in &reads {
                read_bases.extend(positions.iter().copied());
            }
            let query_bases: usize = reads.iter().map(|(_, length)| length).sum();
            let mut union = BTreeSet::new();
            let mut intersection: Option<BTreeSet<&str>> = None;
            for position in &read_bases {
                let covered: BTreeSet<_> = feature_bases
                    .iter()
                    .filter(|(_, bases)| bases.contains(position))
                    .map(|(id, _)| *id)
                    .collect();
                union.extend(covered.iter().copied());
                if cfg.mode == OverlapMode::IntersectionNonempty && covered.is_empty() {
                    continue;
                }
                intersection = Some(match intersection.take() {
                    Some(current) => current.intersection(&covered).copied().collect(),
                    None => covered,
                });
            }
            let hits = if cfg.mode == OverlapMode::Union {
                union
            } else {
                intersection.unwrap_or_default()
            };
            let mut eligible = BTreeMap::new();
            for id in hits {
                let feature = &feature_bases[id];
                let covered = read_bases.intersection(feature).count();
                let read_covered: usize = reads
                    .iter()
                    .map(|(positions, _)| positions.intersection(feature).count())
                    .sum();
                if covered < cfg.filters.min_overlap_bases as usize
                    || (read_covered as f64)
                        < cfg.filters.min_read_overlap_fraction * query_bases as f64
                    || (covered as f64)
                        < cfg.filters.min_feature_overlap_fraction * feature.len() as f64
                {
                    continue;
                }
                eligible.insert(id.to_string(), covered);
            }
            if cfg.filters.largest_overlap
                && let Some(largest) = eligible.values().copied().max()
            {
                eligible.retain(|_, overlap| *overlap == largest);
            }
            if eligible.is_empty() {
                return (AssignmentStatus::NoFeature, BTreeMap::new(), false, 0);
            }
            let assignment = cfg
                .filters
                .assignment_policy
                .expect("explicit assignment policy");
            let ambiguous = eligible.len() > 1;
            if ambiguous && assignment == FeatureAssignmentPolicy::None {
                return (AssignmentStatus::Ambiguous, BTreeMap::new(), true, 0);
            }
            let denominator = match mapping {
                MultimappingPolicy::Fractional | MultimappingPolicy::Loci => i128::from(nh),
                _ => 1,
            } * match assignment {
                FeatureAssignmentPolicy::Fractional => eligible.len() as i128,
                FeatureAssignmentPolicy::All | FeatureAssignmentPolicy::None => 1,
                FeatureAssignmentPolicy::Random => unreachable!("random is tested separately"),
            };
            let loss = if SCALE % denominator == 0 {
                0
            } else {
                eligible.len() as u64
            };
            let weights = eligible
                .into_keys()
                .map(|id| (id, SCALE / denominator))
                .collect();
            (AssignmentStatus::Assigned, weights, ambiguous, loss)
        }
    }

    fn assert_matches_oracle(
        records: &[FeatureRecord],
        index: &FeatureIndex,
        header: &Header,
        frag: &Fragment,
        cfg: &CountingConfig,
    ) {
        let (status, weights, ambiguous, loss) = oracle::oracle_assign(frag, records, header, cfg);
        let mut stats = Stats::default();
        let actual = assign(frag, index, header, cfg, &mut stats);
        let actual_weights: BTreeMap<_, _> = actual
            .contributions
            .iter()
            .map(|(fid, weight)| (index.feature_ids[*fid as usize].clone(), *weight))
            .collect();
        assert_eq!(actual.status, status, "fragment {frag:?}, config {cfg:?}");
        assert_eq!(actual_weights, weights, "fragment {frag:?}, config {cfg:?}");
        assert_eq!(stats.total_units, 1);
        assert_eq!(stats.total_records, frag.records.len() as u64);
        assert_eq!(stats.assigned, u64::from(!weights.is_empty()));
        assert_eq!(stats.ambiguous, u64::from(ambiguous));
        assert_eq!(
            stats.no_feature,
            u64::from(status == AssignmentStatus::NoFeature)
        );
        assert_eq!(
            stats.alignment_not_unique,
            u64::from(status == AssignmentStatus::AlignmentNotUnique)
        );
        assert_eq!(stats.rounding_loss_upper_bound, loss);
    }

    #[test]
    fn slow_oracle_agrees_with_assign() {
        let records = vec![
            feature("A", "chr0", Strand::Unknown, vec![iv(1, 9), iv(11, 18)]),
            feature("B", "chr0", Strand::Unknown, vec![iv(2, 8)]),
            feature("C", "chr0", Strand::Unknown, vec![iv(4, 10)]),
            feature("A", "chr0", Strand::Unknown, vec![iv(5, 11)]),
            feature("A", "chr1", Strand::Unknown, vec![iv(1, 5)]),
            feature("D", "chr1", Strand::Unknown, vec![iv(3, 12)]),
        ];
        let index = FeatureIndex::build(&records).expect("index");
        // Header order intentionally differs from index order.
        let header = Header {
            ref_names: vec!["chr1".into(), "absent".into(), "chr0".into()],
            ..Header::default()
        };
        let mut reads = [
            (2, 4, "3M"),
            (2, 1, "2M2I2M2N2M"),
            (2, 9, "3S3M2D2M"),
            (2, 20, "3M"),
            (0, 5, "2M"),
            (1, 4, "4M"),
        ]
        .into_iter()
        .map(|(chr, start, cigar)| {
            fragment(
                "read",
                vec![record("read", 0, Some(chr), Some(start), cigar)],
            )
        })
        .collect::<Vec<_>>();
        // Different-feature intersection on different references, unknown
        // reference coverage, and overlapping mates on the same reference.
        for (left, right, a, b) in [(0, 2, 5, 4), (1, 2, 1, 4), (2, 2, 3, 5)] {
            reads.push(fragment(
                "pair",
                vec![
                    record("pair", 0x41, Some(left), Some(a), "3M"),
                    record("pair", 0x81, Some(right), Some(b), "3M"),
                ],
            ));
        }
        let cases = [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)];
        for frag in reads {
            for nh in [1, 2, 3] {
                let mut frag = frag.clone();
                for record in &mut frag.records {
                    record.nh = Some(nh);
                }
                for mode in [
                    OverlapMode::Union,
                    OverlapMode::IntersectionStrict,
                    OverlapMode::IntersectionNonempty,
                ] {
                    for mapping in [
                        MultimappingPolicy::None,
                        MultimappingPolicy::All,
                        MultimappingPolicy::Fractional,
                        MultimappingPolicy::Loci,
                    ] {
                        for assignment in [
                            FeatureAssignmentPolicy::None,
                            FeatureAssignmentPolicy::All,
                            FeatureAssignmentPolicy::Fractional,
                        ] {
                            for (read, feature) in cases {
                                let cfg = CountingConfig {
                                    mode,
                                    filters: Filters {
                                        multimapping_policy: Some(mapping),
                                        assignment_policy: Some(assignment),
                                        min_read_overlap_fraction: read,
                                        min_feature_overlap_fraction: feature,
                                        ..Filters::default()
                                    },
                                    ..CountingConfig::default()
                                };
                                assert_matches_oracle(&records, &index, &header, &frag, &cfg);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn randomized_two_reference_assignments_match_per_base_oracle() {
        // Reproducible small cases with varying overlap, strand-independent
        // feature identity, paired geometry and weighted assignment.
        let mut state = 0x5a17_4bc3_92f1_8241u64;
        let mut draw = |bound: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) % bound
        };
        for _ in 0..256 {
            let mut records = Vec::new();
            for i in 0..8 {
                let chr = if draw(2) == 0 { "chr0" } else { "chr1" };
                let start = draw(16);
                let end = start + draw(8) + 1;
                records.push(feature(
                    &format!("G{}", i % 3),
                    chr,
                    Strand::Unknown,
                    vec![iv(start, end)],
                ));
            }
            let index = FeatureIndex::build(&records).expect("index");
            let header = Header {
                ref_names: vec!["chr1".into(), "chr0".into(), "absent".into()],
                ..Header::default()
            };
            let mut left = record("pair", 0x41, Some(draw(3) as u32), Some(draw(16)), "2M1I2M");
            let mut right = record("pair", 0x81, Some(draw(3) as u32), Some(draw(16)), "2M2N2M");
            let nh = draw(3) as u32 + 1;
            left.nh = Some(nh);
            right.nh = Some(nh);
            let frag = fragment("pair", vec![left, right]);
            for mode in [
                OverlapMode::Union,
                OverlapMode::IntersectionStrict,
                OverlapMode::IntersectionNonempty,
            ] {
                let cfg = CountingConfig {
                    mode,
                    filters: Filters {
                        multimapping_policy: Some(MultimappingPolicy::Fractional),
                        assignment_policy: Some(FeatureAssignmentPolicy::Fractional),
                        min_overlap_bases: draw(5),
                        min_read_overlap_fraction: draw(3) as f64 / 2.0,
                        min_feature_overlap_fraction: draw(3) as f64 / 2.0,
                        largest_overlap: draw(2) == 0,
                        ..Filters::default()
                    },
                    ..CountingConfig::default()
                };
                assert_matches_oracle(&records, &index, &header, &frag, &cfg);
            }
        }
    }

    #[test]
    fn merge_is_order_independent() {
        let mut first = Counter::new(2);
        first.add(&Assignment {
            status: AssignmentStatus::Assigned,
            contributions: vec![(0, SCALE), (1, SCALE / 2)],
            multimapped: false,
        });
        let mut second = Counter::new(2);
        second.add(&Assignment {
            status: AssignmentStatus::NoFeature,
            contributions: Vec::new(),
            multimapped: false,
        });
        second.add(&Assignment {
            status: AssignmentStatus::Assigned,
            contributions: vec![(1, SCALE)],
            multimapped: false,
        });
        let merged_direct = Counter::merge_thread_counters(vec![first.clone(), second.clone()]);
        let merged_swapped = Counter::merge_thread_counters(vec![second, first.clone()]);
        // Fixed thread-index order: direct merge is canonical; swapping the
        // inputs must not change totals.
        assert_eq!(merged_direct.integer, merged_swapped.integer);
        assert_eq!(merged_direct.fractional, merged_swapped.fractional);
        assert_eq!(merged_direct.special, merged_swapped.special);
        assert_eq!(merged_direct.stats, merged_swapped.stats);
        assert_eq!(merged_direct.integer, vec![1, 1]);
        assert_eq!(merged_direct.fractional, vec![0, SCALE / 2]);
        assert_eq!(merged_direct.special.get("__no_feature"), Some(&1));
        let _ = first;
    }

    #[test]
    fn fmt_fixed_matches_expected_strings() {
        assert_eq!(fmt_fixed(0), "0");
        assert_eq!(fmt_fixed(SCALE), "1");
        assert_eq!(fmt_fixed(SCALE / 2), "0.5");
        assert_eq!(fmt_fixed(-SCALE / 2), "-0.5");
        assert_eq!(fmt_fixed(3 * SCALE / 2), "1.5");
        assert_eq!(fmt_fixed(123), "0.000000123");
        assert_eq!(fmt_fixed(1234 * SCALE + 5678), "1234.000005678");
        assert_eq!(fmt_fixed(7 * SCALE), "7");
    }
}
