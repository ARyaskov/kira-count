//! Genomic intervals, strands and overlap-mode resolution.
//!
//! All intervals are 0-based half-open: `[start, end)` with `start < end`.
//!
//! [`resolve_mode`] computes the set of features hit by a read under the
//! three standard counting modes using elementary-interval set arithmetic
//! instead of per-base iteration:
//!
//! Let `R` be the read blocks and `F_i` the segments of feature `i`. Take
//! the sorted unique boundaries of all `R` and `F_i` endpoints; consecutive
//! boundaries form *elementary intervals* `e`. Because every block and
//! segment boundary is a boundary, each `e` lies entirely inside or entirely
//! outside every block and segment. Let `S(e) = { i : some segment of
//! feature i covers e }` and let `E_read` be the elementary intervals
//! covered by the read. Then:
//!
//! * `Union`: `∪_{e ∈ E_read} S(e)`
//! * `IntersectionStrict`: `∩_{e ∈ E_read} S(e)`; empty if any `S(e)` is
//!   empty, so the read must be covered by the same features everywhere.
//! * `IntersectionNonempty`: `∩_{e ∈ E_read, S(e) ≠ ∅} S(e)`; positions
//!   outside all features are ignored. Empty when no covered position has
//!   a feature.

use crate::error::{Error, Result};

/// DNA strand of a feature or alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Strand {
    /// `+` / sense strand.
    Forward,
    /// `-` / antisense strand.
    Reverse,
    /// Unstranded (`.` or missing).
    #[default]
    Unknown,
}

/// A half-open genomic interval `[start, end)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Interval {
    /// First covered base, inclusive, 0-based.
    pub start: u64,
    /// One past the last covered base, exclusive.
    pub end: u64,
}

impl Interval {
    /// Creates a nonempty interval, rejecting `start >= end`.
    pub fn new(start: u64, end: u64) -> Result<Self> {
        if start >= end {
            return Err(Error::InvalidCoordinate(format!(
                "interval start {start} must be less than end {end}"
            )));
        }
        Ok(Self { start, end })
    }

    /// Number of covered bases. Intervals cannot be empty by construction.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// Always `false`: [`Interval::new`] rejects empty ranges.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// True when the two intervals share at least one base.
    pub fn overlaps(&self, other: &Interval) -> bool {
        self.start < other.end && other.start < self.end
    }

    /// The shared sub-interval, if any.
    pub fn intersect(&self, other: &Interval) -> Option<Interval> {
        let start = self.start.max(other.start);
        let end = self.end.min(other.end);
        if start < end {
            Some(Self { start, end })
        } else {
            None
        }
    }

    /// True when `other` lies entirely within `self`.
    pub fn contains(&self, other: &Interval) -> bool {
        self.start <= other.start && other.end <= self.end
    }
}

/// Sorts intervals and coalesces overlapping or adjacent ones in place.
///
/// Adjacent intervals (`end == next.start`) are merged because they share a
/// boundary base and describe one contiguous covered run.
pub fn merge_segments(segments: &mut Vec<Interval>) {
    if segments.is_empty() {
        return;
    }
    segments.sort_unstable();
    let mut merged: Vec<Interval> = Vec::with_capacity(segments.len());
    merged.push(segments[0]);
    for next in &segments[1..] {
        let last = merged.last_mut().expect("non-empty by construction");
        if next.start <= last.end {
            last.end = last.end.max(next.end);
        } else {
            merged.push(*next);
        }
    }
    *segments = merged;
}

/// Total number of bases covered by both sorted, merged lists.
///
/// Both inputs must be sorted and coalesced (see [`merge_segments`]).
pub fn overlap_length(a: &[Interval], b: &[Interval]) -> u64 {
    let (mut i, mut j, mut total) = (0usize, 0usize, 0u64);
    while i < a.len() && j < b.len() {
        let low = a[i].start.max(b[j].start);
        let high = a[i].end.min(b[j].end);
        if low < high {
            total += high - low;
        }
        if a[i].end <= b[j].end {
            i += 1;
        } else {
            j += 1;
        }
    }
    total
}

/// How a read maps to the set of features it counts for.
///
/// Mirrors HTSeq-count modes: `union`, `intersection-strict` and
/// `intersection-nonempty`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OverlapMode {
    /// A feature counts if any read base falls inside it.
    #[default]
    Union,
    /// The intersection of per-position feature sets over all read bases;
    /// any base without feature coverage empties the result.
    IntersectionStrict,
    /// The intersection of per-position feature sets over bases that have
    /// at least one feature; bases outside all features are ignored.
    IntersectionNonempty,
}

impl OverlapMode {
    /// Parses a mode name as accepted on the command line.
    pub fn from_name(name: &str) -> Result<Self> {
        match name {
            "union" => Ok(Self::Union),
            "intersection-strict" => Ok(Self::IntersectionStrict),
            "intersection-nonempty" => Ok(Self::IntersectionNonempty),
            other => Err(Error::Config(format!("unknown overlap mode `{other}`"))),
        }
    }
}

/// Computes the features hit by a read under `mode`.
///
/// `read_blocks` are the read's covered reference intervals (from
/// [`crate::cigar::Cigar::aligned_blocks`], unmerged). `features` pairs a
/// compact feature id with its reference segments, which may be unsorted.
/// The result is a sorted, deduplicated list of feature ids. Reads without
/// blocks return an empty list.
pub fn resolve_mode(
    mode: OverlapMode,
    read_blocks: &[Interval],
    features: &[(u32, &[Interval])],
) -> Vec<u32> {
    if read_blocks.is_empty() || features.is_empty() {
        return Vec::new();
    }

    // Elementary-interval boundaries: every read-block and feature-segment
    // endpoint, sorted and deduplicated.
    let mut bounds: Vec<u64> = Vec::with_capacity(
        2 * (read_blocks.len() + features.iter().map(|(_, s)| s.len()).sum::<usize>()),
    );
    for block in read_blocks {
        bounds.push(block.start);
        bounds.push(block.end);
    }
    for (_, segments) in features {
        for segment in *segments {
            bounds.push(segment.start);
            bounds.push(segment.end);
        }
    }
    bounds.sort_unstable();
    bounds.dedup();

    let mut union: Vec<u32> = Vec::new();
    let mut intersection: Option<Vec<u32>> = None;

    for window in bounds.windows(2) {
        let (low, high) = (window[0], window[1]);
        // The elementary interval [low, high) is read-covered only when some
        // read block contains it; otherwise it contributes nothing.
        if !read_blocks.iter().any(|r| r.start <= low && high <= r.end) {
            continue;
        }
        let covered: Vec<u32> = features
            .iter()
            .filter(|(_, segments)| segments.iter().any(|s| s.start <= low && high <= s.end))
            .map(|(fid, _)| *fid)
            .collect();
        let mut covered = covered;
        covered.sort_unstable();
        covered.dedup();

        match mode {
            OverlapMode::Union => {
                let mut merged = Vec::with_capacity(union.len() + covered.len());
                let (mut i, mut j) = (0usize, 0usize);
                while i < union.len() && j < covered.len() {
                    match union[i].cmp(&covered[j]) {
                        std::cmp::Ordering::Less => {
                            merged.push(union[i]);
                            i += 1;
                        }
                        std::cmp::Ordering::Greater => {
                            merged.push(covered[j]);
                            j += 1;
                        }
                        std::cmp::Ordering::Equal => {
                            merged.push(union[i]);
                            i += 1;
                            j += 1;
                        }
                    }
                }
                merged.extend_from_slice(&union[i..]);
                merged.extend_from_slice(&covered[j..]);
                union = merged;
            }
            OverlapMode::IntersectionStrict | OverlapMode::IntersectionNonempty => {
                if mode == OverlapMode::IntersectionNonempty && covered.is_empty() {
                    continue;
                }
                intersection = Some(match intersection.take() {
                    None => covered,
                    Some(previous) => previous
                        .into_iter()
                        .filter(|fid| covered.binary_search(fid).is_ok())
                        .collect(),
                });
            }
        }
    }

    match mode {
        OverlapMode::Union => union,
        OverlapMode::IntersectionStrict | OverlapMode::IntersectionNonempty => {
            intersection.unwrap_or_default()
        }
    }
}

/// Bounded proptest strategies shared by interval and downstream tests.
#[cfg(test)]
pub(crate) mod proptest_strategies {
    use super::Interval;
    use proptest::collection;
    use proptest::prelude::*;

    /// Zero or more possibly overlapping intervals with `start` drawn from
    /// `range` and length 1..=3.
    pub fn read_blocks_strategy(
        range: impl Strategy<Value = u64> + Clone,
        max_count: usize,
    ) -> impl Strategy<Value = Vec<Interval>> {
        collection::vec((range, 1u64..4u64), 1..=max_count).prop_map(|pairs| {
            pairs
                .into_iter()
                .map(|(start, len)| Interval {
                    start,
                    end: start + len,
                })
                .collect()
        })
    }

    /// One or more features, each with 1..=3 segments, ids assigned in
    /// generation order.
    pub fn feature_segments(
        range: impl Strategy<Value = u64> + Clone,
        max_features: usize,
    ) -> impl Strategy<Value = Vec<(u32, Vec<Interval>)>> {
        let segment = (range, 1u64..4u64).prop_map(|(start, len)| Interval {
            start,
            end: start + len,
        });
        collection::vec(collection::vec(segment, 1..=3), 1..=max_features).prop_map(|groups| {
            groups
                .into_iter()
                .enumerate()
                .map(|(i, segments)| (i as u32, segments))
                .collect()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;
    use std::collections::BTreeSet;

    fn iv(start: u64, end: u64) -> Interval {
        Interval::new(start, end).expect("valid test interval")
    }

    /// Slow per-base reference oracle. Iterates every base covered by the
    /// read and applies the mode definition literally. Only for small test
    /// inputs.
    pub(crate) fn per_base_oracle(
        mode: OverlapMode,
        read_blocks: &[Interval],
        features: &[(u32, &[Interval])],
    ) -> Vec<u32> {
        let mut merged = read_blocks.to_vec();
        merge_segments(&mut merged);
        let mut sets: Vec<BTreeSet<u32>> = Vec::new();
        for block in &merged {
            for position in block.start..block.end {
                let covered: BTreeSet<u32> = features
                    .iter()
                    .filter(|(_, segments)| {
                        segments
                            .iter()
                            .any(|s| s.start <= position && position < s.end)
                    })
                    .map(|(fid, _)| *fid)
                    .collect();
                sets.push(covered);
            }
        }
        match mode {
            OverlapMode::Union => sets
                .into_iter()
                .flatten()
                .collect::<BTreeSet<u32>>()
                .into_iter()
                .collect(),
            OverlapMode::IntersectionStrict => intersect_sets(sets).into_iter().collect(),
            OverlapMode::IntersectionNonempty => {
                intersect_sets(sets.into_iter().filter(|s| !s.is_empty()).collect())
                    .into_iter()
                    .collect()
            }
        }
    }

    fn intersect_sets(sets: Vec<BTreeSet<u32>>) -> BTreeSet<u32> {
        let mut iter = sets.into_iter();
        let Some(first) = iter.next() else {
            return BTreeSet::new();
        };
        iter.fold(first, |acc, s| acc.intersection(&s).copied().collect())
    }

    pub(crate) fn as_refs(features: &[(u32, Vec<Interval>)]) -> Vec<(u32, &[Interval])> {
        features
            .iter()
            .map(|(fid, v)| (*fid, v.as_slice()))
            .collect()
    }

    fn assert_modes_match(
        read_blocks: &[Interval],
        features: &[(u32, Vec<Interval>)],
        union: &[u32],
        strict: &[u32],
        nonempty: &[u32],
    ) {
        let refs = as_refs(features);
        assert_eq!(resolve_mode(OverlapMode::Union, read_blocks, &refs), union);
        assert_eq!(
            resolve_mode(OverlapMode::IntersectionStrict, read_blocks, &refs),
            strict
        );
        assert_eq!(
            resolve_mode(OverlapMode::IntersectionNonempty, read_blocks, &refs),
            nonempty
        );
        // The oracle must agree with the hand-written expectation too.
        for (mode, expected) in [
            (OverlapMode::Union, union),
            (OverlapMode::IntersectionStrict, strict),
            (OverlapMode::IntersectionNonempty, nonempty),
        ] {
            assert_eq!(
                per_base_oracle(mode, read_blocks, &refs),
                expected,
                "hand expectation wrong for {mode:?}"
            );
        }
    }

    #[test]
    fn single_base_read_inside_one_feature() {
        let read = [iv(5, 6)];
        let features = vec![(0, vec![iv(0, 10)])];
        assert_modes_match(&read, &features, &[0], &[0], &[0]);
    }

    #[test]
    fn adjacent_read_and_feature_do_not_overlap() {
        let read = [iv(0, 5)];
        let features = vec![(0, vec![iv(5, 10)])];
        assert_modes_match(&read, &features, &[], &[], &[]);
    }

    #[test]
    fn identical_spans() {
        let read = [iv(3, 9)];
        let features = vec![(7, vec![iv(3, 9)])];
        assert_modes_match(&read, &features, &[7], &[7], &[7]);
    }

    #[test]
    fn nested_feature_in_read() {
        let read = [iv(0, 10)];
        let features = vec![(1, vec![iv(2, 8)])];
        assert_modes_match(&read, &features, &[1], &[], &[1]);
    }

    #[test]
    fn overlapping_genes() {
        let read = [iv(5, 25)];
        let features = vec![(1, vec![iv(0, 20)]), (2, vec![iv(10, 30)])];
        assert_modes_match(&read, &features, &[1, 2], &[], &[]);
    }

    #[test]
    fn multiple_exons_one_gene() {
        let read = [iv(0, 10), iv(20, 30)];
        let gene = vec![(0, vec![iv(0, 10), iv(20, 30)])];
        assert_modes_match(&read, &gene, &[0], &[0], &[0]);
        // A read whose blocks cover the gene's exons must never count a
        // feature that only spans the intervening intron.
        let intron_gene = vec![(0, vec![iv(10, 20)])];
        assert_modes_match(&read, &intron_gene, &[], &[], &[]);
    }

    #[test]
    fn exon_boundary_partial_overlap() {
        // Read covers the left half of the feature only.
        let read = [iv(0, 10)];
        let features = vec![(0, vec![iv(5, 15)])];
        assert_modes_match(&read, &features, &[0], &[], &[0]);
    }

    #[test]
    fn identical_features_deduplicate() {
        let read = [iv(0, 4)];
        let features = vec![(3, vec![iv(0, 10)]), (3, vec![iv(0, 10)])];
        let refs = as_refs(&features);
        assert_eq!(resolve_mode(OverlapMode::Union, &read, &refs), &[3]);
    }

    #[test]
    fn empty_read_gives_no_features() {
        let features = vec![(0, vec![iv(0, 10)])];
        let refs = as_refs(&features);
        for mode in [
            OverlapMode::Union,
            OverlapMode::IntersectionStrict,
            OverlapMode::IntersectionNonempty,
        ] {
            assert!(resolve_mode(mode, &[], &refs).is_empty());
        }
    }

    #[test]
    fn mode_names_parse() {
        assert!(matches!(
            OverlapMode::from_name("union"),
            Ok(OverlapMode::Union)
        ));
        assert!(matches!(
            OverlapMode::from_name("intersection-strict"),
            Ok(OverlapMode::IntersectionStrict)
        ));
        assert!(matches!(
            OverlapMode::from_name("intersection-nonempty"),
            Ok(OverlapMode::IntersectionNonempty)
        ));
        assert!(OverlapMode::from_name("nope").is_err());
    }

    #[test]
    fn interval_new_rejects_empty() {
        assert!(Interval::new(5, 5).is_err());
        assert!(Interval::new(7, 3).is_err());
        assert_eq!(iv(2, 9).len(), 7);
    }

    #[test]
    fn overlap_intersect_contains() {
        let a = iv(0, 10);
        let b = iv(5, 15);
        assert!(a.overlaps(&b));
        assert_eq!(a.intersect(&b).map(|i| i.len()), Some(5));
        assert!(!a.contains(&b));
        assert!(iv(0, 20).contains(&b));
    }

    #[test]
    fn merge_segments_sorts_and_coalesces() {
        let mut segments = vec![iv(10, 20), iv(0, 5), iv(5, 10), iv(30, 40)];
        merge_segments(&mut segments);
        assert_eq!(segments, vec![iv(0, 20), iv(30, 40)]);
    }

    #[test]
    fn overlap_length_sums_intersections() {
        let a = vec![iv(0, 10), iv(20, 30)];
        let b = vec![iv(5, 15), iv(25, 35)];
        assert_eq!(overlap_length(&a, &b), 10);
        assert_eq!(overlap_length(&a, &a), 20);
        assert_eq!(overlap_length(&a, &[]), 0);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(512))]

        #[test]
        fn overlap_length_is_commutative(
            a in proptest_strategies::read_blocks_strategy(0u64..40, 3),
            b in proptest_strategies::read_blocks_strategy(0u64..40, 3),
        ) {
            let mut am = a.clone();
            merge_segments(&mut am);
            let mut bm = b.clone();
            merge_segments(&mut bm);
            prop_assert_eq!(overlap_length(&am, &bm), overlap_length(&bm, &am));
        }

        #[test]
        fn merge_is_idempotent_and_preserves_union_length(
            segments in proptest_strategies::read_blocks_strategy(0u64..60, 5),
        ) {
            let mut once = segments.clone();
            merge_segments(&mut once);
            let mut twice = once.clone();
            merge_segments(&mut twice);
            let union_len: u64 = once.iter().map(|i| i.len()).sum();
            let per_base: BTreeSet<u64> =
                segments.iter().flat_map(|i| i.start..i.end).collect();
            prop_assert_eq!(once, twice);
            prop_assert_eq!(union_len, per_base.len() as u64);
        }

        #[test]
        fn resolve_mode_matches_per_base_oracle(
            read in proptest_strategies::read_blocks_strategy(0u64..30, 4),
            features in proptest_strategies::feature_segments(0u64..30, 4),
        ) {
            let refs = as_refs(&features);
            for mode in [
                OverlapMode::Union,
                OverlapMode::IntersectionStrict,
                OverlapMode::IntersectionNonempty,
            ] {
                prop_assert_eq!(resolve_mode(mode, &read, &refs), per_base_oracle(mode, &read, &refs));
            }
        }
    }
}
