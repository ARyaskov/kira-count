//! Aggregation of assignments into per-feature counters.
//!
//! Weights are fixed-point integers ([`crate::counting::SCALE`]), so sums
//! are exact and merging thread counters in any order yields identical
//! vectors; `merge_thread_counters` still processes them in the given
//! (fixed thread-index) order for reproducible stats/warnings ordering.

use std::collections::BTreeMap;

use crate::counting::{Assignment, AssignmentStatus, SCALE, Stats};
use crate::error::{Error, Result};

/// Special HTSeq-style counters.
pub const SPECIAL_NO_FEATURE: &str = "__no_feature";
pub const SPECIAL_AMBIGUOUS: &str = "__ambiguous";
pub const SPECIAL_TOO_LOW_AQUAL: &str = "__too_low_aQual";
pub const SPECIAL_NOT_ALIGNED: &str = "__not_aligned";
pub const SPECIAL_ALIGNMENT_NOT_UNIQUE: &str = "__alignment_not_unique";

/// Per-feature totals plus special counters and run statistics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Counter {
    /// Number of interned features.
    pub n_features: usize,
    /// Units counted with weight exactly 1.0.
    pub integer: Vec<u64>,
    /// Fixed-point partial weights (1.0 == `SCALE`).
    pub fractional: Vec<i128>,
    /// Special counters (`__no_feature`, ...).
    pub special: BTreeMap<&'static str, u64>,
    /// Run statistics of this counter's inputs.
    pub stats: Stats,
}

impl Counter {
    /// Creates a zero counter for `n_features` features.
    pub fn new(n_features: usize) -> Self {
        Self {
            n_features,
            integer: vec![0; n_features],
            fractional: vec![0; n_features],
            special: BTreeMap::new(),
            stats: Stats::default(),
        }
    }

    /// Creates a counter with an integer vector and lazy fractional storage.
    pub(crate) fn new_lazy(n_features: usize) -> Self {
        Self {
            n_features,
            integer: vec![0; n_features],
            fractional: Vec::new(),
            special: BTreeMap::new(),
            stats: Stats::default(),
        }
    }

    /// Adds one assignment: full-weight contributions bump the integer
    /// vector, partial weights the fixed-point vector; non-assigned
    /// statuses bump the matching special counter. `Ambiguous` under
    /// `--nonunique fraction`/`all` both records the special counter and
    /// carries contributions for every overlapping feature.
    pub fn add(&mut self, assignment: &Assignment) {
        // HTSeq accounting: a multimapping unit that was still scored
        // (`--nonunique all`/`fraction`/`random`) records
        // `__alignment_not_unique` alongside its status counter.
        if assignment.multimapped {
            *self
                .special
                .entry(SPECIAL_ALIGNMENT_NOT_UNIQUE)
                .or_insert(0) += 1;
        }
        match assignment.status {
            AssignmentStatus::Filtered => {}
            AssignmentStatus::Assigned | AssignmentStatus::Ambiguous => {
                for &(fid, weight) in &assignment.contributions {
                    if fid as usize >= self.n_features {
                        self.stats.warn(|| {
                            format!(
                                "contribution references feature id {fid} outside 0..{}",
                                self.n_features
                            )
                        });
                        continue;
                    }
                    if weight == SCALE {
                        self.integer[fid as usize] += 1;
                    } else {
                        if self.fractional.is_empty() {
                            self.fractional.resize(self.n_features, 0);
                        }
                        self.fractional[fid as usize] += weight;
                    }
                }
                if assignment.status == AssignmentStatus::Ambiguous {
                    *self.special.entry(SPECIAL_AMBIGUOUS).or_insert(0) += 1;
                }
            }
            AssignmentStatus::NoFeature => {
                *self.special.entry(SPECIAL_NO_FEATURE).or_insert(0) += 1
            }
            AssignmentStatus::TooLowQual => {
                *self.special.entry(SPECIAL_TOO_LOW_AQUAL).or_insert(0) += 1;
            }
            AssignmentStatus::NotAligned => {
                *self.special.entry(SPECIAL_NOT_ALIGNED).or_insert(0) += 1;
            }
            AssignmentStatus::AlignmentNotUnique => {
                *self
                    .special
                    .entry(SPECIAL_ALIGNMENT_NOT_UNIQUE)
                    .or_insert(0) += 1;
            }
        }
    }

    /// Merges thread counters in the given fixed thread-index order.
    /// Exact integer sums make the result independent of order; the fixed
    /// order only pins stats/warnings ordering.
    pub fn merge_thread_counters(counters: Vec<Counter>) -> Counter {
        Self::try_merge_thread_counters(counters).expect("invalid counters passed to merge")
    }

    /// Merges counters after validating their dimensions and arithmetic bounds.
    pub fn try_merge_thread_counters(counters: Vec<Counter>) -> Result<Counter> {
        let mut iter = counters.into_iter();
        let Some(mut merged) = iter.next() else {
            return Ok(Counter::new(0));
        };
        let validate = |counter: &Counter| -> Result<()> {
            if counter.integer.len() != counter.n_features
                || (!counter.fractional.is_empty()
                    && counter.fractional.len() != counter.n_features)
            {
                return Err(Error::Config(
                    "counter vectors do not match their feature count".into(),
                ));
            }
            Ok(())
        };
        validate(&merged)?;
        for other in iter {
            validate(&other)?;
            if other.n_features != merged.n_features {
                return Err(Error::Config(format!(
                    "counter feature count {} differs from {}",
                    other.n_features, merged.n_features
                )));
            }
            if !other.fractional.is_empty() && merged.fractional.is_empty() {
                merged.fractional.resize(merged.n_features, 0);
            }
            for i in 0..merged.n_features {
                merged.integer[i] = merged.integer[i]
                    .checked_add(other.integer[i])
                    .ok_or_else(|| Error::Config("integer counter overflow".into()))?;
                if !other.fractional.is_empty() {
                    merged.fractional[i] = merged.fractional[i]
                        .checked_add(other.fractional[i])
                        .ok_or_else(|| Error::Config("fractional counter overflow".into()))?;
                }
            }
            for (key, value) in &other.special {
                let slot = merged.special.entry(*key).or_insert(0);
                *slot = slot
                    .checked_add(*value)
                    .ok_or_else(|| Error::Config("special counter overflow".into()))?;
            }
            macro_rules! check_stats {
                ($($field:ident),+ $(,)?) => { $(
                    merged.stats.$field.checked_add(other.stats.$field)
                        .ok_or_else(|| Error::Config(concat!("statistics overflow: ", stringify!($field)).into()))?;
                )+ };
            }
            check_stats!(
                total_records,
                total_units,
                assigned,
                rounding_loss_upper_bound,
                no_feature,
                ambiguous,
                too_low_qual,
                not_aligned,
                alignment_not_unique,
                secondary,
                filtered,
                singleton,
                read_type,
                chimera,
                fragment_length,
                duplicate,
                overlap_length,
                multimapping,
                missing_nh,
                observed_multimapping,
                unknown_chromosome
            );
            merged.stats.merge(&other.stats);
        }
        Ok(merged)
    }

    /// Total assigned units in fixed-point scale (1.0 == `SCALE`).
    pub fn total_assigned(&self) -> i128 {
        let integer: i128 = self.integer.iter().map(|&count| i128::from(count)).sum();
        let fractional: i128 = self.fractional.iter().sum();
        integer * SCALE + fractional
    }
}

/// Formats a fixed-point value as a deterministic decimal string with no
/// floating point. Trailing fractional zeros are trimmed; integral values
/// omit the decimal point.
pub fn fmt_fixed(value: i128) -> String {
    let negative = value < 0;
    let magnitude = value.unsigned_abs();
    let integral = magnitude / SCALE as u128;
    let fractional = magnitude % SCALE as u128;
    let sign = if negative { "-" } else { "" };
    if fractional == 0 {
        return format!("{sign}{integral}");
    }
    let mut text = format!("{sign}{integral}.{fractional:09}");
    while text.ends_with('0') {
        text.pop();
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::counting::{Assignment, AssignmentStatus, SCALE};
    use std::collections::BTreeMap;

    #[test]
    fn checked_merge_rejects_mismatched_axes_and_overflow() {
        assert!(
            Counter::try_merge_thread_counters(vec![Counter::new(1), Counter::new(2)]).is_err()
        );
        let mut malformed = Counter::new(2);
        malformed.integer.pop();
        assert!(Counter::try_merge_thread_counters(vec![malformed]).is_err());
        let mut a = Counter::new(1);
        a.integer[0] = u64::MAX;
        let mut b = Counter::new(1);
        b.integer[0] = 1;
        assert!(Counter::try_merge_thread_counters(vec![a, b]).is_err());
    }

    #[test]
    fn lazy_fractional_counter_allocates_only_when_needed() {
        let mut integer = Counter::new_lazy(2);
        let mut fractional = Counter::new_lazy(2);
        assert!(integer.fractional.is_empty());
        let assigned = |fid, weight| Assignment {
            status: AssignmentStatus::Assigned,
            contributions: vec![(fid, weight)],
            multimapped: false,
        };
        integer.add(&assigned(0, SCALE));
        assert!(integer.fractional.is_empty());
        fractional.add(&assigned(1, SCALE / 2));
        let merged = Counter::merge_thread_counters(vec![integer.clone(), fractional.clone()]);
        assert_eq!(merged.integer, vec![1, 0]);
        assert_eq!(merged.fractional, vec![0, SCALE / 2]);
        assert_eq!(
            Counter::merge_thread_counters(vec![fractional, integer]),
            merged
        );
    }

    fn counter_with(n_features: usize, assignments: &[Assignment]) -> Counter {
        let mut counter = Counter::new(n_features);
        for a in assignments {
            counter.add(a);
        }
        counter
    }

    fn assigned(pairs: &[(u32, i128)]) -> Assignment {
        Assignment {
            status: AssignmentStatus::Assigned,
            contributions: pairs.to_vec(),
            multimapped: false,
        }
    }

    #[test]
    fn add_routes_by_status_and_weight() {
        let counter = counter_with(
            2,
            &[
                assigned(&[(0, SCALE)]),
                assigned(&[(1, SCALE / 4)]),
                Assignment {
                    status: AssignmentStatus::NoFeature,
                    contributions: Vec::new(),
                    multimapped: false,
                },
                Assignment {
                    status: AssignmentStatus::Ambiguous,
                    contributions: Vec::new(),
                    multimapped: false,
                },
                Assignment {
                    status: AssignmentStatus::TooLowQual,
                    contributions: Vec::new(),
                    multimapped: false,
                },
                Assignment {
                    status: AssignmentStatus::NotAligned,
                    contributions: Vec::new(),
                    multimapped: false,
                },
                Assignment {
                    status: AssignmentStatus::AlignmentNotUnique,
                    contributions: Vec::new(),
                    multimapped: false,
                },
            ],
        );
        assert_eq!(counter.integer, vec![1, 0]);
        assert_eq!(counter.fractional, vec![0, SCALE / 4]);
        assert_eq!(counter.special.get(SPECIAL_NO_FEATURE), Some(&1));
        assert_eq!(counter.special.get(SPECIAL_AMBIGUOUS), Some(&1));
        assert_eq!(counter.special.get(SPECIAL_TOO_LOW_AQUAL), Some(&1));
        assert_eq!(counter.special.get(SPECIAL_NOT_ALIGNED), Some(&1));
        assert_eq!(counter.special.get(SPECIAL_ALIGNMENT_NOT_UNIQUE), Some(&1));
        assert_eq!(counter.total_assigned(), SCALE + SCALE / 4);
    }

    /// A scored multimapper (HTSeq `--nonunique all`/`fraction`/`random`)
    /// records `__alignment_not_unique` in addition to its status counter.
    #[test]
    fn scored_multimapper_also_bumps_not_unique() {
        let mut counter = Counter::new(1);
        counter.add(&Assignment {
            status: AssignmentStatus::Assigned,
            contributions: vec![(0, SCALE)],
            multimapped: true,
        });
        assert_eq!(counter.integer, vec![1]);
        assert_eq!(counter.special.get(SPECIAL_ALIGNMENT_NOT_UNIQUE), Some(&1));
    }

    #[test]
    fn merge_is_exact_and_order_independent() {
        let a = counter_with(2, &[assigned(&[(0, SCALE)]), assigned(&[(1, SCALE / 3)])]);
        let b = counter_with(2, &[assigned(&[(0, SCALE / 3)]), assigned(&[(1, SCALE)])]);
        let merged = Counter::merge_thread_counters(vec![a.clone(), b.clone()]);
        assert_eq!(merged.integer, vec![1, 1]);
        assert_eq!(merged.fractional, vec![SCALE / 3, SCALE / 3]);
        // Swapping the input order must not change any total.
        let swapped = Counter::merge_thread_counters(vec![b, a]);
        assert_eq!(merged.integer, swapped.integer);
        assert_eq!(merged.fractional, swapped.fractional);
        assert_eq!(merged.special, swapped.special);
        assert_eq!(merged.stats, swapped.stats);
        assert_eq!(merged.total_assigned(), 2 * SCALE + 2 * (SCALE / 3));
        assert!(merged.stats.warnings.is_empty());
    }

    #[test]
    fn out_of_range_contribution_warns() {
        let mut counter = Counter::new(1);
        counter.add(&assigned(&[(5, SCALE)]));
        assert_eq!(counter.integer, vec![0]);
        assert_eq!(counter.stats.warnings.len(), 1);
    }

    #[test]
    fn empty_merge_yields_zero_counter() {
        let merged = Counter::merge_thread_counters(Vec::new());
        assert_eq!(merged.n_features, 0);
        assert_eq!(merged.total_assigned(), 0);
    }

    #[test]
    fn fmt_fixed_is_deterministic() {
        assert_eq!(fmt_fixed(0), "0");
        assert_eq!(fmt_fixed(SCALE), "1");
        assert_eq!(fmt_fixed(2 * SCALE), "2");
        assert_eq!(fmt_fixed(SCALE / 2), "0.5");
        assert_eq!(fmt_fixed(SCALE / 4), "0.25");
        assert_eq!(fmt_fixed(1), "0.000000001");
        assert_eq!(fmt_fixed(-SCALE), "-1");
        assert_eq!(fmt_fixed(-SCALE / 2), "-0.5");
        assert_eq!(fmt_fixed(3 * SCALE + 125_000_000), "3.125");
        let mut map: BTreeMap<i128, String> = BTreeMap::new();
        for v in [0, SCALE / 2, SCALE, 3 * SCALE / 2] {
            map.insert(v, fmt_fixed(v));
        }
        assert_eq!(
            map.values().collect::<Vec<_>>(),
            vec!["0", "0.5", "1", "1.5"]
        );
    }
}
