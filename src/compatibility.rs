//! Compatibility profiles mirroring HTSeq-count and featureCounts defaults.
//!
//! The two reference tools have DIFFERENT default strandedness: HTSeq-count
//! counts with the forward protocol by default (`-s yes`), while
//! featureCounts is unstranded by default (`-s 0`). Similar option names
//! therefore do NOT share semantics across profiles; every profile builds
//! its own explicit [`CountingConfig`] here instead of relying on shared
//! defaults.

use crate::aggregate::{
    SPECIAL_ALIGNMENT_NOT_UNIQUE, SPECIAL_AMBIGUOUS, SPECIAL_NO_FEATURE, SPECIAL_NOT_ALIGNED,
    SPECIAL_TOO_LOW_AQUAL,
};
use crate::counting::{CountingConfig, CountingUnit, Filters, NonUnique, Strandedness};
use crate::error::{Error, Result};
use crate::interval::OverlapMode;

/// Named counting profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Profile {
    /// Native behavior: no record filtering, caller-supplied mode/strand.
    #[default]
    Native,
    /// HTSeq-count 2.0.5 command-line defaults.
    Htseq,
    /// featureCounts 2.1.1 command-line defaults.
    Featurecounts,
}

impl Profile {
    /// Parses a profile name (`native`, `htseq`, `featurecounts`),
    /// case-insensitive.
    pub fn from_name(name: &str) -> Result<Self> {
        match name.to_ascii_lowercase().as_str() {
            "native" => Ok(Self::Native),
            "htseq" => Ok(Self::Htseq),
            "featurecounts" => Ok(Self::Featurecounts),
            other => Err(Error::Config(format!("unknown profile `{other}`"))),
        }
    }
}

/// HTSeq-count 2.0.5 defaults: `-s yes` (forward), `union` mode,
/// `-a 10`, `--nonunique none`. Verified against a live HTSeq 2.0.5 run:
/// secondary (0x100) and supplementary (0x800) alignment records are
/// ignored by default (skipped here), and every NH>1 record is accounted
/// in `__alignment_not_unique` before the policy applies
/// ([`CountingConfig::htseq_accounting`]). Paired-end libraries count
/// fragments (`unit` is [`CountingUnit::Fragment`]) while single-end
/// counts reads.
pub fn htseq_config(paired: bool) -> CountingConfig {
    CountingConfig {
        unit: if paired {
            CountingUnit::Fragment
        } else {
            CountingUnit::Read
        },
        mode: OverlapMode::Union,
        strandedness: Strandedness::Forward,
        nonunique: NonUnique::None,
        filters: Filters {
            min_mapq: 10,
            skip_secondary: true,
            skip_supplementary: true,
            ..Filters::default()
        },
        htseq_accounting: true,
        ..CountingConfig::default()
    }
}

/// featureCounts 2.1.1 defaults: `-t exon -g gene_id`, `union` assignment,
/// `-s {0,1,2}` -> unstranded/forward/reverse, `--countReadPairs` counts
/// fragments for paired data, secondary/supplementary alignments kept by
/// default (featureCounts 2.1.1 has NO primary filter on by default;
/// `--primary` excludes ONLY 0x100 secondary alignments and keeps
/// supplementary ones), `-O` assigns to all overlapping features
/// and `-O` plus fractional weights split contributions. Any other `-s`
/// value is a configuration error.
pub fn featurecounts_config(
    paired: bool,
    stranded: i32,
    count_read_pairs: bool,
    assign_all: bool,
    fractional: bool,
    primary: bool,
) -> Result<CountingConfig> {
    let strandedness = match stranded {
        0 => Strandedness::Unstranded,
        1 => Strandedness::Forward,
        2 => Strandedness::Reverse,
        other => {
            return Err(Error::Config(format!(
                "invalid featureCounts -s value {other}: expected 0, 1 or 2"
            )));
        }
    };
    Ok(CountingConfig {
        unit: if paired && count_read_pairs {
            CountingUnit::Fragment
        } else {
            CountingUnit::Alignment
        },
        mode: OverlapMode::Union,
        strandedness,
        filters: Filters {
            skip_secondary: primary,
            featurecounts_profile: true,
            assign_to_all: assign_all,
            fractional,
            ..Filters::default()
        },
        ..CountingConfig::default()
    })
}

/// Native profile with caller-supplied grouping unit, overlap mode and
/// strand protocol; no record filtering.
pub fn native_config(
    unit: CountingUnit,
    mode: OverlapMode,
    strandedness: Strandedness,
) -> CountingConfig {
    CountingConfig {
        unit,
        mode,
        strandedness,
        ..CountingConfig::default()
    }
}

/// The five HTSeq special counters in HTSeq's fixed output order.
pub const HTSEQ_SPECIAL: [&str; 5] = [
    SPECIAL_NO_FEATURE,
    SPECIAL_AMBIGUOUS,
    SPECIAL_TOO_LOW_AQUAL,
    SPECIAL_NOT_ALIGNED,
    SPECIAL_ALIGNMENT_NOT_UNIQUE,
];

/// Maps HTSeq `-s` values: `yes` -> forward, `no` -> unstranded,
/// `reverse` -> reverse. Any other value is a configuration error.
pub fn htseq_stranded(value: &str) -> Result<Strandedness> {
    match value {
        "yes" => Ok(Strandedness::Forward),
        "no" => Ok(Strandedness::Unstranded),
        "reverse" => Ok(Strandedness::Reverse),
        other => Err(Error::Config(format!(
            "invalid HTSeq -s value `{other}`: expected yes, no or reverse"
        ))),
    }
}

/// Maps HTSeq mode names (`union`, `intersection-strict`,
/// `intersection-nonempty`) to overlap modes.
pub fn htseq_mode(value: &str) -> Result<OverlapMode> {
    OverlapMode::from_name(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn profile_from_name_maps_and_rejects() {
        assert!(matches!(Profile::from_name("native"), Ok(Profile::Native)));
        assert!(matches!(Profile::from_name("htseq"), Ok(Profile::Htseq)));
        assert!(matches!(
            Profile::from_name("FeatureCounts"),
            Ok(Profile::Featurecounts)
        ));
        let err = Profile::from_name("bogus").expect_err("unknown profile must fail");
        assert!(matches!(err, Error::Config(_)), "{err:?}");
    }

    #[test]
    fn htseq_config_defaults() {
        let paired = htseq_config(true);
        assert_eq!(paired.unit, CountingUnit::Fragment);
        assert_eq!(paired.mode, OverlapMode::Union);
        assert_eq!(paired.strandedness, Strandedness::Forward);
        assert_eq!(paired.nonunique, NonUnique::None);
        assert_eq!(paired.filters.min_mapq, 10);
        // Verified against a live HTSeq 2.0.5 run: secondary and
        // supplementary records are ignored by default.
        assert!(paired.filters.skip_secondary);
        assert!(paired.filters.skip_supplementary);
        assert!(paired.htseq_accounting);
        assert_eq!(htseq_config(false).unit, CountingUnit::Read);
    }

    #[test]
    fn featurecounts_config_maps_strandedness_and_flags() {
        for (value, expected) in [
            (0, Strandedness::Unstranded),
            (1, Strandedness::Forward),
            (2, Strandedness::Reverse),
        ] {
            let cfg = featurecounts_config(true, value, true, true, true, false).expect("valid -s");
            assert_eq!(cfg.strandedness, expected, "-s {value}");
            assert_eq!(cfg.mode, OverlapMode::Union);
            // featureCounts 2.1.1 keeps secondary/supplementary records by
            // default; kira-count keeps them unless `--primary` is given.
            assert!(!cfg.filters.primary_only);
            assert!(!cfg.filters.skip_secondary);
            assert!(cfg.filters.assign_to_all);
            assert!(cfg.filters.fractional);
            assert_eq!(cfg.filters.min_mapq, 0);
            assert_eq!(cfg.unit, CountingUnit::Fragment);
        }
        // `--primary` excludes ONLY secondary (0x100) alignments;
        // supplementary records are kept.
        let opted = featurecounts_config(false, 0, false, false, false, true).expect("valid -s");
        assert!(opted.filters.skip_secondary);
        assert!(!opted.filters.skip_supplementary);
        assert!(!opted.filters.primary_only);
        // Read pairs only count as fragments when both -p and
        // --countReadPairs are set.
        let single = featurecounts_config(true, 0, false, false, false, false).expect("valid -s");
        assert_eq!(single.unit, CountingUnit::Alignment);
        let unpaired = featurecounts_config(false, 0, true, false, false, false).expect("valid -s");
        assert_eq!(unpaired.unit, CountingUnit::Alignment);
        let err = featurecounts_config(true, 3, true, false, false, false)
            .expect_err("invalid -s must fail");
        assert!(matches!(err, Error::Config(_)), "{err:?}");
    }

    #[test]
    fn native_config_passes_through() {
        let cfg = native_config(
            CountingUnit::Alignment,
            OverlapMode::IntersectionStrict,
            Strandedness::Reverse,
        );
        assert_eq!(cfg.unit, CountingUnit::Alignment);
        assert_eq!(cfg.mode, OverlapMode::IntersectionStrict);
        assert_eq!(cfg.strandedness, Strandedness::Reverse);
        assert_eq!(cfg.filters, Filters::default());
    }

    #[test]
    fn htseq_option_parsers() {
        assert_eq!(htseq_stranded("yes").expect("valid"), Strandedness::Forward);
        assert_eq!(
            htseq_stranded("no").expect("valid"),
            Strandedness::Unstranded
        );
        assert_eq!(
            htseq_stranded("reverse").expect("valid"),
            Strandedness::Reverse
        );
        let err = htseq_stranded("unstranded").expect_err("invalid -s must fail");
        assert!(matches!(err, Error::Config(_)), "{err:?}");
        assert_eq!(htseq_mode("union").expect("valid"), OverlapMode::Union);
        assert_eq!(
            htseq_mode("intersection-nonempty").expect("valid"),
            OverlapMode::IntersectionNonempty
        );
        assert!(htseq_mode("bogus").is_err());
        // Fixed special-counter order matches HTSeq output.
        assert_eq!(
            HTSEQ_SPECIAL,
            [
                "__no_feature",
                "__ambiguous",
                "__too_low_aQual",
                "__not_aligned",
                "__alignment_not_unique"
            ]
        );
    }
}
