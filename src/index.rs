//! Compact feature index for interval queries.
//!
//! Features are interned deterministically (sorted by group id, then by
//! chromosome) into compact `u32` ids. Per chromosome, block entries are
//! kept sorted by `(start, end, feature_id)` with a prefix maximum of
//! `end`, enabling pruned binary-search queries. Identical intervals of
//! the same feature on the same chromosome are deduplicated, and its
//! intervals coalesce into one merged segment list per chromosome.

use std::collections::{BTreeMap, BTreeSet};

use crate::annotation::FeatureRecord;
use crate::error::{Error, Result};
use crate::interval::{Interval, Strand};

/// Sorted block entries grouped by chromosome, with query accelerators.
#[derive(Debug, Clone, Default)]
pub(crate) struct IndexEntries {
    pub(crate) starts: Vec<u64>,
    pub(crate) ends: Vec<u64>,
    pub(crate) fids: Vec<u32>,
    pub(crate) chr_index: Vec<(u64, u64)>,
    pub(crate) prefix_max_end: Vec<Vec<u64>>,
}

/// Interned dictionaries and normalized blocks shared by annotation and KCI.
#[derive(Debug, Clone, Default)]
pub(crate) struct IndexData {
    pub(crate) chromosomes: Vec<String>,
    pub(crate) feature_ids: Vec<String>,
    pub(crate) strands: Vec<Strand>,
    pub(crate) entries: IndexEntries,
}

/// Queryable index over parsed feature records.
#[derive(Debug, Clone, Default)]
pub struct FeatureIndex {
    /// Interned chromosome names, sorted; position is the chromosome id.
    pub chromosomes: Vec<String>,
    /// Interned feature (group) identifiers, sorted; position is the
    /// feature id.
    pub feature_ids: Vec<String>,
    /// Merged segments per (chromosome id, feature id). Blocks of one
    /// feature coalesce only within the same reference sequence; a
    /// cross-chromosome merge would fabricate a span covering reads that
    /// touch neither exon.
    pub(crate) feature_segments: BTreeMap<(u32, u32), Vec<Interval>>,
    feature_lengths: Vec<u64>,
    /// Strand per feature ID. Contradictory known strands are rejected
    /// during index construction, while unknown strands adopt a known strand.
    pub feature_strands: Vec<Strand>,
    /// Per-chromosome block entries, private query state.
    entries: IndexEntries,
    bins: Option<(u32, Vec<Vec<u64>>)>,
    block_max_end: Vec<Vec<u64>>,
}

const QUERY_BLOCK_SIZE: usize = 64;

pub(crate) fn query_tree_bytes(chromosomes: &[(u64, u64)]) -> u64 {
    let vectors = (chromosomes.len() as u64).saturating_mul(std::mem::size_of::<Vec<u64>>() as u64);
    chromosomes.iter().fold(vectors, |total, &(_, count)| {
        let leaves = count.div_ceil(QUERY_BLOCK_SIZE as u64);
        if count <= QUERY_BLOCK_SIZE as u64 {
            total
        } else {
            let bytes = leaves
                .checked_next_power_of_two()
                .and_then(|n| n.checked_mul(16))
                .unwrap_or(u64::MAX);
            total.saturating_add(bytes)
        }
    })
}

fn block_max_tree(ends: &[u64]) -> Vec<u64> {
    if ends.len() <= QUERY_BLOCK_SIZE {
        return Vec::new();
    }
    let leaves = ends.len().div_ceil(QUERY_BLOCK_SIZE).next_power_of_two();
    let mut tree = vec![0; leaves * 2];
    for (block, values) in ends.chunks(QUERY_BLOCK_SIZE).enumerate() {
        tree[leaves + block] = values.iter().copied().max().unwrap_or(0);
    }
    for node in (1..leaves).rev() {
        tree[node] = tree[node * 2].max(tree[node * 2 + 1]);
    }
    tree
}

struct BlockQuery<'a, F> {
    tree: &'a [u64],
    range: std::ops::Range<usize>,
    first: usize,
    span: &'a Interval,
    entries: &'a IndexEntries,
    visit: F,
}

impl<F: FnMut(u32, Interval)> BlockQuery<'_, F> {
    fn visit(&mut self, node: usize, begin: usize, end: usize) {
        if end * QUERY_BLOCK_SIZE <= self.range.start
            || begin * QUERY_BLOCK_SIZE >= self.range.end
            || self.tree[node] <= self.span.start
        {
            return;
        }
        if end - begin == 1 {
            let from = (begin * QUERY_BLOCK_SIZE).max(self.range.start);
            let to = (end * QUERY_BLOCK_SIZE).min(self.range.end);
            for local in from..to {
                let i = self.first + local;
                if self.entries.ends[i] > self.span.start {
                    (self.visit)(
                        self.entries.fids[i],
                        Interval {
                            start: self.entries.starts[i],
                            end: self.entries.ends[i],
                        },
                    );
                }
            }
        } else {
            let mid = (begin + end) / 2;
            self.visit(node * 2, begin, mid);
            self.visit(node * 2 + 1, mid, end);
        }
    }
}

impl IndexData {
    pub(crate) fn from_records(records: &[FeatureRecord]) -> Result<Self> {
        let chr_set: BTreeSet<&str> = records.iter().map(|r| r.chr.as_str()).collect();
        let feature_set: BTreeSet<&str> = records.iter().map(|r| r.group_id.as_str()).collect();
        let chromosomes: Vec<String> = chr_set.into_iter().map(str::to_string).collect();
        let feature_ids: Vec<String> = feature_set.into_iter().map(str::to_string).collect();
        let mut per_chr: Vec<Vec<(u64, u64, u32)>> = vec![Vec::new(); chromosomes.len()];
        let mut strands: Vec<Option<Strand>> = vec![None; feature_ids.len()];
        for record in records {
            let chr = chromosomes
                .binary_search(&record.chr)
                .expect("chromosome interned from records");
            let fid = feature_ids
                .binary_search(&record.group_id)
                .expect("feature id interned from records");
            for block in &record.blocks {
                if block.start >= block.end {
                    return Err(Error::InvalidCoordinate(format!(
                        "feature `{}` has invalid block [{}, {})",
                        record.group_id, block.start, block.end
                    )));
                }
                per_chr[chr].push((block.start, block.end, fid as u32));
            }
            let slot = &mut strands[fid];
            match (*slot, record.strand) {
                (None, s) => *slot = Some(s),
                (Some(Strand::Unknown), s) => *slot = Some(s),
                (Some(existing), s) if s != Strand::Unknown && existing != s => {
                    return Err(Error::Format(format!(
                        "feature `{}` has conflicting strands",
                        record.group_id
                    )));
                }
                _ => {}
            }
        }

        let mut entries = IndexEntries::default();
        for mut blocks in per_chr {
            blocks.sort_unstable();
            blocks.dedup();
            entries
                .chr_index
                .push((entries.starts.len() as u64, blocks.len() as u64));
            let mut prefix = Vec::with_capacity(blocks.len());
            let mut max_end = 0;
            for (start, end, fid) in blocks {
                entries.starts.push(start);
                entries.ends.push(end);
                entries.fids.push(fid);
                max_end = max_end.max(end);
                prefix.push(max_end);
            }
            entries.prefix_max_end.push(prefix);
        }
        Ok(Self {
            chromosomes,
            feature_ids,
            strands: strands
                .into_iter()
                .map(|strand| strand.unwrap_or(Strand::Unknown))
                .collect(),
            entries,
        })
    }
}

impl FeatureIndex {
    /// Builds the index from parsed records. Returns an error only when a
    /// record carries invalid coordinates; duplicates are normalized away.
    pub fn build(records: &[FeatureRecord]) -> Result<Self> {
        Ok(Self::from_normalized(IndexData::from_records(records)?))
    }

    /// Builds the per-feature unions from normalized, validated blocks.
    pub(crate) fn from_normalized(data: IndexData) -> Self {
        let IndexData {
            chromosomes,
            feature_ids,
            strands: feature_strands,
            entries,
        } = data;
        let mut feature_segments: BTreeMap<(u32, u32), Vec<Interval>> = BTreeMap::new();
        for (chr, &(first, count)) in entries.chr_index.iter().enumerate() {
            for index in first as usize..(first + count) as usize {
                let segments = feature_segments
                    .entry((chr as u32, entries.fids[index]))
                    .or_default();
                let start = entries.starts[index];
                let end = entries.ends[index];
                // Entries are ordered by start within the chromosome.
                if let Some(last) = segments.last_mut()
                    && start <= last.end
                {
                    last.end = last.end.max(end);
                } else {
                    segments.push(Interval { start, end });
                }
            }
        }
        let mut feature_lengths = vec![0u64; feature_ids.len()];
        for ((_, fid), segments) in &feature_segments {
            for segment in segments {
                feature_lengths[*fid as usize] =
                    feature_lengths[*fid as usize].saturating_add(segment.len());
            }
        }
        let block_max_end = entries
            .chr_index
            .iter()
            .map(|&(first, count)| {
                block_max_tree(&entries.ends[first as usize..(first + count) as usize])
            })
            .collect();
        Self {
            chromosomes,
            feature_ids,
            feature_segments,
            feature_lengths,
            feature_strands,
            entries,
            bins: None,
            block_max_end,
        }
    }

    /// Installs semantically validated, version-1 KCI bin boundaries.
    pub(crate) fn with_bins(mut self, size: u32, bins: Vec<Vec<u64>>) -> Self {
        self.bins = Some((size, bins));
        self
    }

    /// Features whose blocks on chromosome `chr_id` overlap `span`, sorted
    /// and deduplicated.
    pub fn query(&self, chr_id: u32, span: &Interval) -> Vec<u32> {
        let mut hits = Vec::new();
        self.append_query(chr_id, span, &mut hits);
        hits.sort_unstable();
        hits.dedup();
        hits
    }

    fn append_query(&self, chr_id: u32, span: &Interval, fids: &mut Vec<u32>) {
        self.visit_overlaps(chr_id, span, |fid, _| fids.push(fid));
    }

    /// Inspect individual annotation intervals before combining them into genes.
    pub(crate) fn visit_overlaps(
        &self,
        chr_id: u32,
        span: &Interval,
        mut visit: impl FnMut(u32, Interval),
    ) {
        let entries = &self.entries;
        let Some(&(first, count)) = entries.chr_index.get(chr_id as usize) else {
            return;
        };
        let first = first as usize;
        let count = count as usize;
        // Entries sorted by start: candidates with start >= span.end can be
        // dropped from the tail; the nondecreasing prefix-maximum end drops
        // everything before the first entry chain that can still reach into
        // the span.
        let starts = &entries.starts[first..first + count];
        let (left, right) = self
            .bins
            .as_ref()
            .and_then(|(size, by_chr)| {
                let bins = by_chr.get(chr_id as usize)?;
                let last = bins.len().checked_sub(1)?;
                let bin = usize::try_from(span.end / u64::from(*size)).unwrap_or(usize::MAX);
                let left = bins[bin.min(last)] as usize;
                let right = bins
                    .get(bin.saturating_add(1))
                    .map_or(count, |offset| *offset as usize);
                Some((left, right))
            })
            .unwrap_or((0, count));
        let high = first + left + starts[left..right].partition_point(|&s| s < span.end);
        let low =
            first + entries.prefix_max_end[chr_id as usize].partition_point(|&m| m <= span.start);
        if low < high {
            let tree = &self.block_max_end[chr_id as usize];
            if tree.is_empty() {
                for i in low..high {
                    if entries.ends[i] > span.start {
                        visit(
                            entries.fids[i],
                            Interval {
                                start: entries.starts[i],
                                end: entries.ends[i],
                            },
                        );
                    }
                }
            } else {
                BlockQuery {
                    tree,
                    range: (low - first)..(high - first),
                    first,
                    span,
                    entries,
                    visit: &mut visit,
                }
                .visit(1, 0, tree.len() / 2);
            }
        }
    }

    /// Queries only read-covered blocks, excluding introns and mate gaps.
    /// Returns sorted, unique feature IDs.
    pub fn query_blocks(&self, chr_id: u32, blocks: &[Interval]) -> Vec<u32> {
        let mut hits = Vec::new();
        self.query_blocks_into(chr_id, blocks, &mut hits);
        hits
    }

    /// Reuses the caller-owned hit buffer across queries.
    pub fn query_blocks_into(&self, chr_id: u32, blocks: &[Interval], hits: &mut Vec<u32>) {
        hits.clear();
        for block in blocks {
            self.append_query(chr_id, block, hits);
        }
        hits.sort_unstable();
        hits.dedup();
    }

    /// Merged segments of a feature on one chromosome.
    pub fn segments(&self, chr_id: u32, fid: u32) -> &[Interval] {
        self.feature_segments
            .get(&(chr_id, fid))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    /// Read-only access to the normalized chromosome-scoped feature segments.
    pub fn feature_segments(&self) -> &BTreeMap<(u32, u32), Vec<Interval>> {
        &self.feature_segments
    }

    /// Total merged segment length of a feature across all chromosomes;
    /// each chromosome contributes its own coalesced segments.
    pub fn feature_length(&self, fid: u32) -> u64 {
        self.feature_lengths.get(fid as usize).copied().unwrap_or(0)
    }

    /// Number of interned features.
    pub fn n_features(&self) -> usize {
        self.feature_ids.len()
    }

    /// Exclusive upper bound of the selected blocks, including nested intervals.
    pub(crate) fn selected_end(&self, chr: u32) -> Option<u64> {
        self.entries.prefix_max_end[chr as usize].last().copied()
    }

    /// Chromosome id for a name, if interned.
    pub fn chr_id(&self, name: &str) -> Option<u32> {
        self.chromosomes
            .binary_search_by(|c| c.as_str().cmp(name))
            .ok()
            .map(|i| i as u32)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interval::proptest_strategies::read_blocks_strategy;
    use crate::interval::{Interval, Strand};
    use proptest::prelude::*;

    fn record(group: &str, chr: &str, blocks: Vec<Interval>) -> FeatureRecord {
        let start = blocks.iter().map(|b| b.start).min().expect("non-empty");
        let end = blocks.iter().map(|b| b.end).max().expect("non-empty");
        FeatureRecord {
            group_id: group.to_string(),
            chr: chr.to_string(),
            start,
            end,
            strand: Strand::Unknown,
            feature_type: "exon".to_string(),
            attrs: Default::default(),
            blocks,
            parents: Vec::new(),
        }
    }

    fn iv(start: u64, end: u64) -> Interval {
        Interval::new(start, end).expect("valid interval")
    }

    #[test]
    fn coalesces_interleaved_features_in_start_order() {
        let index = FeatureIndex::build(&[
            record("A", "chr1", vec![iv(8, 12), iv(20, 25)]),
            record("A", "chr2", vec![iv(8, 12)]),
            record("B", "chr1", vec![iv(1, 40)]),
            record("A", "chr1", vec![iv(0, 8), iv(2, 3)]),
        ])
        .unwrap();
        assert_eq!(index.segments(0, 0), &[iv(0, 12), iv(20, 25)]);
        assert_eq!(index.segments(0, 1), &[iv(1, 40)]);
        assert_eq!(index.segments(1, 0), &[iv(8, 12)]);
        assert_eq!(index.feature_length(0), 21);
    }

    #[test]
    fn caches_lengths_of_merged_segments_across_chromosomes() {
        let index = FeatureIndex::build(&[
            record("A", "chr1", vec![iv(10, 20), iv(15, 30)]),
            record("B", "chr1", vec![iv(0, 50)]),
            record("A", "chr2", vec![iv(10, 40)]),
        ])
        .expect("index");
        assert_eq!(index.feature_length(0), 50);
        assert_eq!(index.feature_length(1), 50);
        assert_eq!(index.feature_length(2), 0);
    }

    #[test]
    fn block_query_excludes_intronic_candidates() {
        let index = FeatureIndex::build(&[
            record("A", "chr1", vec![iv(100, 200), iv(400, 500)]),
            record("B", "chr1", vec![iv(250, 350)]),
        ])
        .expect("index");
        assert_eq!(
            index.query_blocks(0, &[iv(100, 110), iv(450, 460)]),
            vec![0]
        );
    }

    #[test]
    fn block_tree_preserves_hits_after_a_long_interval() {
        let mut records = vec![record("long", "chr1", vec![iv(0, 20_000)])];
        for i in 1..1000 {
            records.push(record(
                &format!("short{i}"),
                "chr1",
                vec![iv(i * 10, i * 10 + 2)],
            ));
        }
        let index = FeatureIndex::build(&records).unwrap();
        for span in [
            iv(1, 2),
            iv(639, 642),
            iv(4999, 5002),
            iv(9990, 9992),
            iv(15_000, 15_001),
            iv(21_000, 21_001),
        ] {
            let actual: Vec<_> = index
                .query(0, &span)
                .into_iter()
                .map(|fid| index.feature_ids[fid as usize].clone())
                .collect();
            assert_eq!(actual, naive_query(&records, "chr1", &span));
        }
        assert_eq!(
            query_tree_bytes(&index.entries.chr_index),
            std::mem::size_of::<Vec<u64>>() as u64
                + (index.block_max_end[0].len() * std::mem::size_of::<u64>()) as u64
        );
    }

    #[test]
    fn block_queries_reuse_and_clear_scratch() {
        let index = FeatureIndex::build(&[
            record("A", "chr1", vec![iv(10, 20)]),
            record("B", "chr1", vec![iv(40, 50)]),
        ])
        .expect("index");
        let mut hits = Vec::with_capacity(8);
        index.query_blocks_into(0, &[iv(0, 30), iv(10, 15)], &mut hits);
        assert_eq!(hits, vec![0]);
        index.query_blocks_into(0, &[iv(35, 60)], &mut hits);
        assert_eq!(hits, vec![1]);
        index.query_blocks_into(1, &[iv(10, 20)], &mut hits);
        assert!(hits.is_empty());
        assert!(hits.capacity() >= 8);
    }

    /// Deterministic LCG for fixed-seed randomized fixtures.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            self.0 >> 33
        }

        fn below(&mut self, bound: u64) -> u64 {
            self.next() % bound
        }
    }

    /// Naive linear-scan oracle for [`FeatureIndex::query`].
    fn naive_query(records: &[FeatureRecord], chr: &str, span: &Interval) -> Vec<String> {
        let mut hits: BTreeSet<String> = BTreeSet::new();
        for record in records {
            if record.chr != chr {
                continue;
            }
            if record.blocks.iter().any(|b| b.overlaps(span)) {
                hits.insert(record.group_id.clone());
            }
        }
        hits.into_iter().collect()
    }

    #[test]
    fn deterministic_interning_and_query() {
        let records = vec![
            record("G2", "chr2", vec![iv(0, 10)]),
            record("G1", "chr1", vec![iv(5, 15), iv(20, 30)]),
            record("G3", "chr1", vec![iv(100, 200)]),
        ];
        let index = FeatureIndex::build(&records).expect("build");
        assert_eq!(
            index.chromosomes,
            vec!["chr1".to_string(), "chr2".to_string()]
        );
        assert_eq!(
            index.feature_ids,
            vec!["G1".to_string(), "G2".to_string(), "G3".to_string()]
        );
        assert_eq!(index.n_features(), 3);
        assert_eq!(index.chr_id("chr2"), Some(1));
        assert_eq!(index.chr_id("chrX"), None);

        assert_eq!(index.segments(0, 0), &[iv(5, 15), iv(20, 30)]);
        assert_eq!(index.segments(1, 1), &[iv(0, 10)]);

        assert_eq!(index.query(0, &iv(0, 5)), Vec::<u32>::new());
        assert_eq!(index.query(0, &iv(10, 12)), vec![0]);
        assert_eq!(index.query(0, &iv(25, 35)), vec![0]);
        // [15, 20) is adjacent to [5, 15) and overlaps nothing.
        assert_eq!(index.query(0, &iv(15, 20)), Vec::<u32>::new());
        assert_eq!(index.query(0, &iv(150, 160)), vec![2]);
        assert_eq!(index.query(1, &iv(0, 10)), vec![1]);
        assert_eq!(index.query(5, &iv(0, 10)), Vec::<u32>::new());
    }

    #[test]
    fn duplicate_identical_intervals_dedupe() {
        let records = vec![
            record("G1", "chr1", vec![iv(10, 20)]),
            record("G1", "chr1", vec![iv(10, 20)]),
        ];
        let index = FeatureIndex::build(&records).expect("build");
        assert_eq!(index.segments(0, 0), vec![iv(10, 20)]);
        assert_eq!(index.query(0, &iv(10, 20)), vec![0]);
    }

    #[test]
    fn isoform_blocks_coalesce_per_feature() {
        let records = vec![
            record("G1", "chr1", vec![iv(0, 10), iv(20, 30)]),
            record("G1", "chr1", vec![iv(0, 10), iv(40, 50)]),
        ];
        let index = FeatureIndex::build(&records).expect("build");
        assert_eq!(
            index.segments(0, 0),
            vec![iv(0, 10), iv(20, 30), iv(40, 50)]
        );
        // Both records' blocks still answer queries on their own chr.
        assert_eq!(index.query(0, &iv(40, 50)), vec![0]);
    }

    #[test]
    fn cross_chromosome_blocks_stay_scoped() {
        // Adjacent-ish exons on different chromosomes must not merge into
        // one cross-chromosome segment.
        let records = vec![
            record("G1", "chr1", vec![iv(100, 110)]),
            record("G1", "chr2", vec![iv(110, 120)]),
        ];
        let index = FeatureIndex::build(&records).expect("build");
        assert_eq!(index.segments(0, 0), vec![iv(100, 110)]);
        assert_eq!(index.segments(1, 0), vec![iv(110, 120)]);
        assert_eq!(index.feature_length(0), 20);
    }

    #[test]
    fn empty_records_build_empty_index() {
        let index = FeatureIndex::build(&[]).expect("build");
        assert_eq!(index.n_features(), 0);
        assert_eq!(index.query(0, &iv(0, 1)), Vec::<u32>::new());
    }

    #[test]
    fn invalid_record_coordinates_error() {
        let mut blocks = vec![iv(0, 10)];
        blocks.push(Interval { start: 20, end: 5 });
        let records = vec![record("G1", "chr1", blocks)];
        assert!(FeatureIndex::build(&records).is_err());
    }

    #[test]
    fn randomized_query_matches_naive_oracle() {
        let mut rng = Lcg(0x5EED_2026_1201);
        let chroms = ["chr1", "chr2", "chr3"];
        let mut records = Vec::new();
        for fid in 0..8 {
            let chr = chroms[(fid as usize) % chroms.len()];
            let mut blocks = Vec::new();
            for _ in 0..1 + rng.below(3) {
                let start = rng.below(500);
                blocks.push(iv(start, start + 1 + rng.below(50)));
            }
            records.push(record(&format!("G{fid}"), chr, blocks));
        }
        let index = FeatureIndex::build(&records).expect("build");
        for chr in chroms {
            let chr_id = index.chr_id(chr).expect("interned");
            for _ in 0..50 {
                let start = rng.below(550);
                let span = iv(start, start + 1 + rng.below(60));
                let expected: Vec<u32> = naive_query(&records, chr, &span)
                    .iter()
                    .map(|g| index.feature_id_of(g))
                    .collect();
                assert_eq!(
                    index.query(chr_id, &span),
                    expected,
                    "chr {chr} span {span:?}"
                );
            }
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(256))]

        #[test]
        fn query_matches_naive_oracle_on_randomized_annotations(
            blocks_per_feature in proptest::collection::vec(read_blocks_strategy(0u64..100, 3), 1..6),
        ) {
            let chroms = ["chrA", "chrB"];
            let records: Vec<FeatureRecord> = blocks_per_feature
                .iter()
                .enumerate()
                .map(|(i, blocks)| {
                    record(
                        &format!("G{i}"),
                        chroms[i % chroms.len()],
                        blocks.clone(),
                    )
                })
                .collect();
            let index = FeatureIndex::build(&records).expect("build");
            for (ci, chr) in chroms.iter().enumerate() {
                for start in [0u64, 50, 99, 100] {
                    for span in [iv(start, start + 7), iv(0, 200)] {
                        let expected: Vec<u32> = naive_query(&records, chr, &span)
                            .iter()
                            .map(|g| index.feature_id_of(g))
                            .collect();
                        prop_assert_eq!(index.query(ci as u32, &span), expected);
                    }
                }
            }
        }
    }

    /// Feature id for a group id already interned by this index.
    impl FeatureIndex {
        fn feature_id_of(&self, group: &str) -> u32 {
            self.feature_ids
                .binary_search_by(|f| f.as_str().cmp(group))
                .expect("group came from this index") as u32
        }
    }
}
