//! Compact feature index for interval queries.
//!
//! Features are interned deterministically (sorted by group id, then by
//! chromosome) into compact `u32` ids. Per chromosome, block entries are
//! kept sorted by `(start, end, feature_id)` with a prefix maximum of
//! `end`, enabling pruned binary-search queries. Identical block lists of
//! the same feature on the same chromosome are deduplicated; different
//! block lists (isoforms) coalesce into one merged segment list.

use std::collections::BTreeSet;

use crate::annotation::FeatureRecord;
use crate::error::Result;
use crate::interval::{Interval, Strand};

/// Sorted block entries for one chromosome with prefix maximum end.
#[derive(Debug, Clone, Default)]
struct ChrEntries {
    starts: Vec<u64>,
    ends: Vec<u64>,
    fids: Vec<u32>,
    /// prefix_max_end[i] = max end over entries 0..=i (nondecreasing).
    prefix_max_end: Vec<u64>,
}

/// Queryable index over parsed feature records.
#[derive(Debug, Clone, Default)]
pub struct FeatureIndex {
    /// Interned chromosome names, sorted; position is the chromosome id.
    pub chromosomes: Vec<String>,
    /// Interned feature (group) identifiers, sorted; position is the
    /// feature id.
    pub feature_ids: Vec<String>,
    /// Merged segments per feature id, aggregated across chromosomes.
    pub feature_segments: Vec<Vec<Interval>>,
    /// Strand per feature id; conflicting records for one feature degrade
    /// to `Unknown` (stranded counting then treats the feature as
    /// unstranded).
    pub feature_strands: Vec<Strand>,
    /// Per-chromosome block entries, private query state.
    entries: Vec<ChrEntries>,
}

impl FeatureIndex {
    /// Builds the index from parsed records. Returns an error only when a
    /// record carries invalid coordinates; duplicates are normalized away.
    pub fn build(records: &[FeatureRecord]) -> Result<Self> {
        // Deterministic interning: sorted unique chromosome names and group
        // ids.
        let chr_set: BTreeSet<&str> = records.iter().map(|r| r.chr.as_str()).collect();
        let feature_set: BTreeSet<&str> = records.iter().map(|r| r.group_id.as_str()).collect();
        let chromosomes: Vec<String> = chr_set.into_iter().map(str::to_string).collect();
        let feature_ids: Vec<String> = feature_set.into_iter().map(str::to_string).collect();

        let chr_id = |name: &str| -> Option<u32> {
            chromosomes
                .binary_search_by(|c| c.as_str().cmp(name))
                .ok()
                .map(|i| i as u32)
        };
        let fid = |group: &str| -> Option<u32> {
            feature_ids
                .binary_search_by(|f| f.as_str().cmp(group))
                .ok()
                .map(|i| i as u32)
        };

        // Deduplicate identical (chromosome, sorted block list) pairs per
        // feature, then coalesce all blocks of a feature into one segment
        // list.
        let mut unique: BTreeSet<(u32, u32, Vec<Interval>)> = BTreeSet::new();
        let mut segments: Vec<Vec<Interval>> = vec![Vec::new(); feature_ids.len()];
        for record in records {
            for block in &record.blocks {
                if block.start >= block.end {
                    return Err(crate::error::Error::InvalidCoordinate(format!(
                        "feature `{}` has invalid block [{}, {})",
                        record.group_id, block.start, block.end
                    )));
                }
            }
            let (Some(chr), Some(fid)) = (chr_id(&record.chr), fid(&record.group_id)) else {
                continue;
            };
            let mut blocks = record.blocks.clone();
            blocks.sort_unstable();
            unique.insert((chr, fid, blocks));
        }
        // Group by feature: (fid, chr, blocks).
        for (_, fid, blocks) in &unique {
            let entry = &mut segments[*fid as usize];
            entry.extend(blocks.iter().copied());
        }
        for list in &mut segments {
            crate::interval::merge_segments(list);
        }

        // Feature strands: conflicting records for one feature degrade the
        // feature to `Unknown`.
        let mut feature_strands: Vec<Option<Strand>> = vec![None; feature_ids.len()];
        for record in records {
            let Some(fid) = fid(&record.group_id) else {
                continue;
            };
            let slot = &mut feature_strands[fid as usize];
            match (*slot, record.strand) {
                (None, s) => *slot = Some(s),
                (Some(existing), s) if existing != s => *slot = Some(Strand::Unknown),
                _ => {}
            }
        }
        let feature_strands: Vec<Strand> = feature_strands
            .into_iter()
            .map(|s| s.unwrap_or(Strand::Unknown))
            .collect();

        // Per-chromosome entries sorted by (start, end, fid) with prefix
        // maximum end.
        let mut entries: Vec<Vec<(u64, u64, u32)>> = vec![Vec::new(); chromosomes.len()];
        for (chr, fid, blocks) in &unique {
            for block in blocks {
                entries[*chr as usize].push((block.start, block.end, *fid));
            }
        }
        let entries: Vec<ChrEntries> = entries
            .into_iter()
            .map(|mut list| {
                list.sort_unstable();
                let mut chr_entries = ChrEntries::default();
                for (start, end, fid) in list {
                    let max_end = chr_entries
                        .prefix_max_end
                        .last()
                        .copied()
                        .unwrap_or(0)
                        .max(end);
                    chr_entries.starts.push(start);
                    chr_entries.ends.push(end);
                    chr_entries.fids.push(fid);
                    chr_entries.prefix_max_end.push(max_end);
                }
                chr_entries
            })
            .collect();

        Ok(Self {
            chromosomes,
            feature_ids,
            feature_segments: segments,
            feature_strands,
            entries,
        })
    }

    /// Features whose blocks on chromosome `chr_id` overlap `span`, sorted
    /// and deduplicated.
    pub fn query(&self, chr_id: u32, span: &Interval) -> Vec<u32> {
        let Some(entries) = self.entries.get(chr_id as usize) else {
            return Vec::new();
        };
        // Entries sorted by start: candidates with start >= span.end can be
        // dropped from the tail; the nondecreasing prefix-maximum end drops
        // everything before the first entry chain that can still reach into
        // the span.
        let high = entries.starts.partition_point(|&s| s < span.end);
        let low = entries.prefix_max_end.partition_point(|&m| m <= span.start);
        let mut fids = Vec::new();
        if low < high {
            for i in low..high {
                if entries.ends[i] > span.start {
                    fids.push(entries.fids[i]);
                }
            }
            fids.sort_unstable();
            fids.dedup();
        }
        fids
    }

    /// Merged reference segments of a feature, across chromosomes.
    pub fn segments(&self, fid: u32) -> &[Interval] {
        self.feature_segments
            .get(fid as usize)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    /// Number of interned features.
    pub fn n_features(&self) -> usize {
        self.feature_ids.len()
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

        assert_eq!(index.segments(0), &[iv(5, 15), iv(20, 30)]);
        assert_eq!(index.segments(1), &[iv(0, 10)]);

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
        assert_eq!(index.segments(0), vec![iv(10, 20)]);
        assert_eq!(index.query(0, &iv(10, 20)), vec![0]);
    }

    #[test]
    fn isoform_blocks_coalesce_per_feature() {
        let records = vec![
            record("G1", "chr1", vec![iv(0, 10), iv(20, 30)]),
            record("G1", "chr1", vec![iv(0, 10), iv(40, 50)]),
        ];
        let index = FeatureIndex::build(&records).expect("build");
        assert_eq!(index.segments(0), vec![iv(0, 10), iv(20, 30), iv(40, 50)]);
        // Both records' blocks still answer queries on their own chr.
        assert_eq!(index.query(0, &iv(40, 50)), vec![0]);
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
