//! Versioned binary annotation index (`KCI`, file extension `.kci`).
//!
//! NOTE: the precompiled index is OPTIONAL. Direct annotation loading
//! ([`crate::annotation::parse`] plus [`crate::index::FeatureIndex::build`])
//! remains the default path; `.kci` files are a caching optimization for
//! repeated runs over the same annotation.
//!
//! # File layout
//!
//! All integers are little-endian. [`ENDIAN_MARK`] lets a reader detect a
//! byte-swapped file instead of misparsing it. Offsets are absolute file
//! offsets; every section payload starts at an 8-byte-aligned offset and
//! trailing padding bytes are zero. Every field is validated before use and
//! all payloads are parsed into owned Rust values — no borrowed casts, no
//! `transmute`, no `unsafe` in the parser.
//!
//! ```text
//! header (40 bytes):
//!   offset  0  magic "KCI\0"                ([MAGIC])
//!   offset  4  version u32                  ([FORMAT_VERSION])
//!   offset  8  endian_mark u32              ([ENDIAN_MARK])
//!   offset 12  flags u64                    (reserved, must be 0 in v1)
//!   offset 20  content_fingerprint u64      (FNV-1a 64, see below)
//!   offset 28  params_fingerprint u64       (FNV-1a 64 over BuildParams)
//!   offset 36  section_count u32
//! directory (section_count x 32 bytes, starting at offset 40):
//!   tag u32 | reserved u32 (=0) | offset u64 | length u64 |
//!   crc32 u32 (of the payload bytes) | reserved u32 (=0)
//! payloads, in ascending tag order, each 8-byte aligned
//! ```
//!
//! # Sections
//!
//! * `chromosomes` (tag 1): `u32` count, then count x length-prefixed UTF-8
//!   chromosome names, sorted.
//! * `feature_ids` (tag 2): `u32` count, then count x length-prefixed UTF-8
//!   feature (group) identifiers, sorted.
//! * `feature_meta` (tag 3): `u32` feature count, then the [`BuildParams`]
//!   strings `feature_type`, `group_by`, `format` (length-prefixed), then
//!   count x `u8` strand code (0 = `+`, 1 = `-`, 2 = unknown), one per
//!   feature id.
//! * `intervals` (tag 4): `u64` entry count, then entries x
//!   (`u64` start, `u64` end, `u32` feature id), grouped by chromosome in
//!   chromosome-id order and sorted by `(start, end, feature id)` within a
//!   chromosome. Identical intervals of the same feature are deduplicated.
//! * `feature_sets` (tag 5): `u32` feature count, then per feature a
//!   `u64` segment count followed by (`u64` start, `u64` end) pairs — the
//!   merged non-overlapping reference segments of the feature across all
//!   chromosomes.
//! * `chr_index` (tag 6): `u32` chromosome count, then per chromosome a
//!   (`u64` first entry, `u64` entry count) range into the flat `intervals`
//!   entry list followed by entry-count x `u64` prefix maximum end
//!   (nondecreasing).
//! * `bins` (tag 7): `u32` bin size, `u32` chromosome count, then per
//!   chromosome a `u64` bin count followed by bin-count x `u64` first-entry
//!   indices (the index, within the chromosome's entry range, of the first
//!   entry whose start lies in or after the bin). At most one bin per entry
//!   is stored; readers clamp positions beyond the last stored bin.
//!
//! # Fingerprints
//!
//! The content fingerprint is FNV-1a 64 over the canonical deterministic
//! serialization `tag u32 || length u64 || payload bytes` of every section
//! in ascending tag order — that is, over the normalized derived index
//! content (interned names, strands, interval entries, chromosome index,
//! merged segments, bins), which is fully determined by the input records
//! and is recomputable from the file itself. The params fingerprint covers
//! the [`BuildParams`] fields, which are stored inside the `feature_meta`
//! and `bins` sections.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use crate::annotation::FeatureRecord;
use crate::error::{Error, Result};
use crate::index::FeatureIndex;
use crate::interval::{Interval, Strand, merge_segments};

/// Magic bytes at offset 0 of every `.kci` file.
pub const MAGIC: [u8; 4] = *b"KCI\0";
/// Format version written by [`build`] and required by [`load`].
pub const FORMAT_VERSION: u32 = 1;
/// Little-endianness mark; a byte-swapped file shows the reversed value and
/// is rejected with a clear error instead of being misparsed.
pub const ENDIAN_MARK: u32 = 0x0102_0304;

/// Section tag: interned chromosome names (sorted).
pub const SEC_CHROMOSOMES: u32 = 1;
/// Section tag: interned feature (group) identifiers (sorted).
pub const SEC_FEATURE_IDS: u32 = 2;
/// Section tag: per-feature strands plus the build parameter strings.
pub const SEC_FEATURE_META: u32 = 3;
/// Section tag: flat per-chromosome sorted `(start, end, fid)` entries.
pub const SEC_INTERVALS: u32 = 4;
/// Section tag: merged per-feature segment lists.
pub const SEC_FEATURE_SETS: u32 = 5;
/// Section tag: per-chromosome entry ranges and prefix maximum ends.
pub const SEC_CHR_INDEX: u32 = 6;
/// Section tag: genomic bin offsets.
pub const SEC_BINS: u32 = 7;

const HEADER_SIZE: u64 = 40;
const DIRECTORY_ENTRY_SIZE: u64 = 32;
const MAX_SECTIONS: u32 = 64;
const BYTE_SWAPPED_ENDIAN_MARK: u32 = 0x0403_0201;
/// Default genomic bin size ([`BuildParams::bin_size`]).
pub const DEFAULT_BIN_SIZE: u32 = 16_384;

const INTERVAL_STRIDE: u64 = 8 + 8 + 4;
const SEGMENT_STRIDE: u64 = 8 + 8;

/// Build configuration recorded in (and verified against) the file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BuildParams {
    /// Feature-type filter used when the annotation was parsed.
    pub feature_type: String,
    /// Grouping attribute used when the annotation was parsed.
    pub group_by: String,
    /// Annotation format name (`gtf`, `gff3`, `bed`, `saf`).
    pub format: String,
    /// Genomic bin size for the `bins` section, in bases.
    pub bin_size: u32,
}

impl Default for BuildParams {
    fn default() -> Self {
        Self {
            feature_type: String::new(),
            group_by: String::new(),
            format: String::new(),
            bin_size: DEFAULT_BIN_SIZE,
        }
    }
}

impl BuildParams {
    /// FNV-1a 64 over the length-prefixed strings and the bin size.
    fn fingerprint(&self) -> u64 {
        params_fingerprint_of(
            &self.feature_type,
            &self.group_by,
            &self.format,
            self.bin_size,
        )
    }
}

/// FNV-1a 64 over the canonical `BuildParams` serialization.
fn params_fingerprint_of(feature_type: &str, group_by: &str, format: &str, bin_size: u32) -> u64 {
    let mut bytes = Vec::new();
    // Length prefixes cannot fail: the strings came from &str values.
    let _ = push_string(&mut bytes, feature_type);
    let _ = push_string(&mut bytes, group_by);
    let _ = push_string(&mut bytes, format);
    push_u32(&mut bytes, bin_size);
    fnv1a(&bytes)
}

/// FNV-1a 64-bit hash.
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for &byte in bytes {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

// ---------------------------------------------------------------------------
// Little-endian primitives
// ---------------------------------------------------------------------------

fn push_u32(out: &mut Vec<u8>, value: u32) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn push_u64(out: &mut Vec<u8>, value: u64) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn push_string(out: &mut Vec<u8>, value: &str) -> Result<()> {
    let len = u32::try_from(value.len())
        .map_err(|_| Error::Unsupported("string is too long for a KCI section".to_string()))?;
    push_u32(out, len);
    out.extend_from_slice(value.as_bytes());
    Ok(())
}

/// Reads a little-endian `u32` at `offset`; the caller guarantees the range
/// is in bounds (header and directory sizes are validated first).
fn read_u32_at(bytes: &[u8], offset: usize) -> u32 {
    let mut buffer = [0u8; 4];
    buffer.copy_from_slice(&bytes[offset..offset + 4]);
    u32::from_le_bytes(buffer)
}

/// Reads a little-endian `u64` at `offset`; the caller guarantees the range
/// is in bounds.
fn read_u64_at(bytes: &[u8], offset: usize) -> u64 {
    let mut buffer = [0u8; 8];
    buffer.copy_from_slice(&bytes[offset..offset + 8]);
    u64::from_le_bytes(buffer)
}

/// Bounds-checked little-endian cursor over one section payload.
struct Reader<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> Reader<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    fn remaining(&self) -> usize {
        self.data.len() - self.pos
    }

    fn take(&mut self, n: usize) -> std::result::Result<&'a [u8], String> {
        if self.remaining() < n {
            return Err(format!(
                "section ends prematurely: need {n} bytes, {} remain",
                self.remaining()
            ));
        }
        let out = &self.data[self.pos..self.pos + n];
        self.pos += n;
        Ok(out)
    }

    fn u8(&mut self) -> std::result::Result<u8, String> {
        Ok(self.take(1)?[0])
    }

    fn u32(&mut self) -> std::result::Result<u32, String> {
        let bytes = self.take(4)?;
        Ok(u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]))
    }

    fn u64(&mut self) -> std::result::Result<u64, String> {
        let bytes = self.take(8)?;
        let mut buffer = [0u8; 8];
        buffer.copy_from_slice(bytes);
        Ok(u64::from_le_bytes(buffer))
    }

    /// Reads a `u32` count, rejecting values that could not fit into the
    /// remaining bytes even at `min_elem` bytes per element. Prevents
    /// attacker-controlled allocation sizes on corrupt input.
    fn bounded_count(&mut self, min_elem: usize) -> std::result::Result<usize, String> {
        let count = self.u32()?;
        if min_elem > 0 && count as u64 > self.remaining() as u64 / min_elem as u64 {
            return Err(format!(
                "declared count {count} exceeds the remaining section size"
            ));
        }
        Ok(count as usize)
    }

    /// Reads a `u64` count bounded by the remaining bytes at `min_elem`
    /// bytes per element.
    fn bounded_count64(&mut self, min_elem: u64) -> std::result::Result<u64, String> {
        let count = self.u64()?;
        if min_elem > 0 && count > self.remaining() as u64 / min_elem {
            return Err(format!(
                "declared count {count} exceeds the remaining section size"
            ));
        }
        Ok(count)
    }

    /// Reads a length-prefixed UTF-8 string.
    fn string(&mut self) -> std::result::Result<String, String> {
        let len = self.u32()? as usize;
        let bytes = self.take(len)?;
        String::from_utf8(bytes.to_vec())
            .map_err(|_| "section contains invalid UTF-8 in a length-prefixed string".to_string())
    }
}

// ---------------------------------------------------------------------------
// Derived, owned index content shared by build and load
// ---------------------------------------------------------------------------

/// The normalized index content, fully owned. This is what the file stores
/// and what `load` reconstructs; it is exactly what `FeatureIndex` needs
/// plus the query accelerators (prefix max-end, bins).
#[derive(Debug, Clone, Default)]
struct Content {
    chromosomes: Vec<String>,
    feature_ids: Vec<String>,
    // BuildParams strings stored in feature_meta.
    param_feature_type: String,
    param_group_by: String,
    param_format: String,
    /// One strand per feature id.
    strands: Vec<Strand>,
    /// Flat interval entries, grouped per chromosome, sorted by
    /// (start, end, fid) within a chromosome, duplicates removed.
    starts: Vec<u64>,
    ends: Vec<u64>,
    fids: Vec<u32>,
    /// Per chromosome: (first entry index, entry count) into the flat list.
    chr_index: Vec<(u64, u64)>,
    /// Per chromosome: prefix maximum end, one value per entry.
    prefix_max_end: Vec<Vec<u64>>,
    /// Merged segments per feature id, across chromosomes.
    feature_sets: Vec<Vec<Interval>>,
    bin_size: u32,
    /// Per chromosome: first-entry index per bin.
    bins: Vec<Vec<u64>>,
}

/// Human-readable name of a section tag.
fn section_name(tag: u32) -> &'static str {
    match tag {
        SEC_CHROMOSOMES => "chromosomes",
        SEC_FEATURE_IDS => "feature_ids",
        SEC_FEATURE_META => "feature_meta",
        SEC_INTERVALS => "intervals",
        SEC_FEATURE_SETS => "feature_sets",
        SEC_CHR_INDEX => "chr_index",
        SEC_BINS => "bins",
        _ => "unknown",
    }
}

const ALL_TAGS: [u32; 7] = [
    SEC_CHROMOSOMES,
    SEC_FEATURE_IDS,
    SEC_FEATURE_META,
    SEC_INTERVALS,
    SEC_FEATURE_SETS,
    SEC_CHR_INDEX,
    SEC_BINS,
];

/// Encodes one section payload from `content`.
fn encode_payload(tag: u32, content: &Content) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    match tag {
        SEC_CHROMOSOMES => {
            push_u32(&mut out, content.chromosomes.len() as u32);
            for name in &content.chromosomes {
                push_string(&mut out, name)?;
            }
        }
        SEC_FEATURE_IDS => {
            push_u32(&mut out, content.feature_ids.len() as u32);
            for id in &content.feature_ids {
                push_string(&mut out, id)?;
            }
        }
        SEC_FEATURE_META => {
            push_u32(&mut out, content.strands.len() as u32);
            push_string(&mut out, &content.param_feature_type)?;
            push_string(&mut out, &content.param_group_by)?;
            push_string(&mut out, &content.param_format)?;
            for strand in &content.strands {
                out.push(strand_code(*strand));
            }
        }
        SEC_INTERVALS => {
            push_u64(&mut out, content.starts.len() as u64);
            for i in 0..content.starts.len() {
                push_u64(&mut out, content.starts[i]);
                push_u64(&mut out, content.ends[i]);
                push_u32(&mut out, content.fids[i]);
            }
        }
        SEC_FEATURE_SETS => {
            push_u32(&mut out, content.feature_sets.len() as u32);
            for segments in &content.feature_sets {
                push_u64(&mut out, segments.len() as u64);
                for segment in segments {
                    push_u64(&mut out, segment.start);
                    push_u64(&mut out, segment.end);
                }
            }
        }
        SEC_CHR_INDEX => {
            push_u32(&mut out, content.chr_index.len() as u32);
            for (ci, &(first, count)) in content.chr_index.iter().enumerate() {
                push_u64(&mut out, first);
                push_u64(&mut out, count);
                for &max_end in &content.prefix_max_end[ci] {
                    push_u64(&mut out, max_end);
                }
            }
        }
        SEC_BINS => {
            push_u32(&mut out, content.bin_size);
            push_u32(&mut out, content.bins.len() as u32);
            for chr_bins in &content.bins {
                push_u64(&mut out, chr_bins.len() as u64);
                for &entry in chr_bins {
                    push_u64(&mut out, entry);
                }
            }
        }
        other => {
            return Err(Error::Unsupported(format!(
                "cannot encode unknown section tag {other}"
            )));
        }
    }
    Ok(out)
}

/// Strand byte code (`+` = 0, `-` = 1, unknown = 2).
fn strand_code(strand: Strand) -> u8 {
    match strand {
        Strand::Forward => 0,
        Strand::Reverse => 1,
        Strand::Unknown => 2,
    }
}

/// Decodes one section payload into `content`.
fn decode_into(tag: u32, payload: &[u8], content: &mut Content) -> std::result::Result<(), String> {
    let mut reader = Reader::new(payload);
    match tag {
        SEC_CHROMOSOMES | SEC_FEATURE_IDS => {
            let count = reader.bounded_count(4)?;
            let mut values = Vec::with_capacity(count);
            for _ in 0..count {
                values.push(reader.string()?);
            }
            if tag == SEC_CHROMOSOMES {
                content.chromosomes = values;
            } else {
                content.feature_ids = values;
            }
        }
        SEC_FEATURE_META => {
            let count = reader.bounded_count(1)?;
            content.param_feature_type = reader.string()?;
            content.param_group_by = reader.string()?;
            content.param_format = reader.string()?;
            let mut strands = Vec::with_capacity(count);
            for _ in 0..count {
                let code = reader.u8()?;
                let strand = match code {
                    0 => Strand::Forward,
                    1 => Strand::Reverse,
                    2 => Strand::Unknown,
                    other => return Err(format!("invalid strand code {other}")),
                };
                strands.push(strand);
            }
            content.strands = strands;
        }
        SEC_INTERVALS => {
            let total = reader.bounded_count64(INTERVAL_STRIDE)?;
            let mut starts = Vec::with_capacity(total as usize);
            let mut ends = Vec::with_capacity(total as usize);
            let mut fids = Vec::with_capacity(total as usize);
            for _ in 0..total {
                starts.push(reader.u64()?);
                ends.push(reader.u64()?);
                fids.push(reader.u32()?);
            }
            content.starts = starts;
            content.ends = ends;
            content.fids = fids;
        }
        SEC_FEATURE_SETS => {
            let features = reader.bounded_count(8)?;
            let mut sets = Vec::with_capacity(features);
            for _ in 0..features {
                let count = reader.bounded_count64(SEGMENT_STRIDE)?;
                let mut segments = Vec::with_capacity(count as usize);
                for _ in 0..count {
                    let start = reader.u64()?;
                    let end = reader.u64()?;
                    segments.push(Interval { start, end });
                }
                sets.push(segments);
            }
            content.feature_sets = sets;
        }
        SEC_CHR_INDEX => {
            let count = reader.bounded_count(16)?;
            let mut chr_index = Vec::with_capacity(count);
            let mut prefix = Vec::with_capacity(count);
            for _ in 0..count {
                let first = reader.u64()?;
                let entries = reader.bounded_count64(8)?;
                let mut max_ends = Vec::with_capacity(entries as usize);
                for _ in 0..entries {
                    max_ends.push(reader.u64()?);
                }
                chr_index.push((first, entries));
                prefix.push(max_ends);
            }
            content.chr_index = chr_index;
            content.prefix_max_end = prefix;
        }
        SEC_BINS => {
            content.bin_size = reader.u32()?;
            let count = reader.bounded_count(8)?;
            let mut bins = Vec::with_capacity(count);
            for _ in 0..count {
                let entries = reader.bounded_count64(8)?;
                let mut chr_bins = Vec::with_capacity(entries as usize);
                for _ in 0..entries {
                    chr_bins.push(reader.u64()?);
                }
                bins.push(chr_bins);
            }
            content.bins = bins;
        }
        other => return Err(format!("unknown section tag {other}")),
    }
    Ok(())
}

/// Structural cross-checks over the fully decoded content.
fn validate_content(content: &Content) -> std::result::Result<(), String> {
    if content.strands.len() != content.feature_ids.len() {
        return Err(format!(
            "feature_meta declares {} strands for {} feature ids",
            content.strands.len(),
            content.feature_ids.len()
        ));
    }
    if content.feature_sets.len() != content.feature_ids.len() {
        return Err(format!(
            "feature_sets covers {} features for {} feature ids",
            content.feature_sets.len(),
            content.feature_ids.len()
        ));
    }
    if content.starts.len() != content.ends.len() || content.starts.len() != content.fids.len() {
        return Err("intervals entry arrays have mismatched lengths".to_string());
    }
    if content.chr_index.len() != content.chromosomes.len()
        || content.prefix_max_end.len() != content.chromosomes.len()
        || content.bins.len() != content.chromosomes.len()
    {
        return Err("chromosome-indexed sections disagree on chromosome count".to_string());
    }
    if content.bin_size == 0 {
        return Err("bins section declares bin size 0".to_string());
    }
    for ci in 0..content.chromosomes.len() {
        let (first, count) = content.chr_index[ci];
        let end = first.checked_add(count).ok_or_else(|| {
            format!(
                "chromosome {}: entry range overflows",
                content.chromosomes[ci]
            )
        })?;
        if end > content.starts.len() as u64 {
            return Err(format!(
                "chromosome {}: entry range [{first}, {end}) exceeds {} entries",
                content.chromosomes[ci],
                content.starts.len()
            ));
        }
        let (first, end) = (first as usize, end as usize);
        let max_ends = &content.prefix_max_end[ci];
        if max_ends.len() != end - first {
            return Err(format!(
                "chromosome {}: prefix max-end table has {} values for {} entries",
                content.chromosomes[ci],
                max_ends.len(),
                end - first
            ));
        }
        let mut previous = 0u64;
        for k in first..end {
            let fid = content.fids[k] as usize;
            if fid >= content.feature_ids.len() {
                return Err(format!(
                    "chromosome {}: entry {k} references feature id {fid} out of range",
                    content.chromosomes[ci]
                ));
            }
            if content.starts[k] >= content.ends[k] {
                return Err(format!(
                    "chromosome {}: entry {k} has invalid interval [{}, {})",
                    content.chromosomes[ci], content.starts[k], content.ends[k]
                ));
            }
            let max_end = max_ends[k - first];
            if max_end < previous {
                return Err(format!(
                    "chromosome {}: prefix max-end decreases at entry {k}",
                    content.chromosomes[ci]
                ));
            }
            if max_end < content.ends[k] {
                return Err(format!(
                    "chromosome {}: prefix max-end {} is below entry end {} at entry {k}",
                    content.chromosomes[ci], max_end, content.ends[k]
                ));
            }
            previous = max_end;
        }
        let chr_bins = &content.bins[ci];
        if chr_bins.len() > end - first {
            return Err(format!(
                "chromosome {}: {} bins exceed {} entries",
                content.chromosomes[ci],
                chr_bins.len(),
                end - first
            ));
        }
        let mut previous_bin = 0u64;
        for (b, &entry) in chr_bins.iter().enumerate() {
            if entry > count {
                return Err(format!(
                    "chromosome {}: bin {b} first-entry index {entry} exceeds {} entries",
                    content.chromosomes[ci], count
                ));
            }
            if entry < previous_bin {
                return Err(format!(
                    "chromosome {}: bin offsets are not nondecreasing at bin {b}",
                    content.chromosomes[ci]
                ));
            }
            previous_bin = entry;
        }
    }
    Ok(())
}

/// Derives the normalized content from annotation records, mirroring the
/// deterministic interning rules of `FeatureIndex::build` (sorted interning,
/// per-chromosome sorted deduplicated entries, merged segments).
fn derive_content(records: &[FeatureRecord], params: &BuildParams) -> Result<Content> {
    for record in records {
        for block in &record.blocks {
            if block.start >= block.end {
                return Err(Error::InvalidCoordinate(format!(
                    "feature `{}` has invalid block [{}, {})",
                    record.group_id, block.start, block.end
                )));
            }
        }
    }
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

    // Per-chromosome block entries; identical intervals of the same feature
    // are removed by the sort+dedup below.
    let mut per_chr: Vec<Vec<(u64, u64, u32)>> = vec![Vec::new(); chromosomes.len()];
    for record in records {
        let (Some(c), Some(f)) = (chr_id(&record.chr), fid(&record.group_id)) else {
            continue;
        };
        for block in &record.blocks {
            per_chr[c as usize].push((block.start, block.end, f));
        }
    }
    for list in &mut per_chr {
        list.sort_unstable();
        list.dedup();
    }

    // Per-feature strands; conflicting records degrade to Unknown exactly as
    // in FeatureIndex::build. Runs before the interning vectors are moved
    // into `content`, while the lookup closures are still alive.
    let mut strands: Vec<Option<Strand>> = vec![None; feature_ids.len()];
    for record in records {
        let Some(f) = fid(&record.group_id) else {
            continue;
        };
        match (strands[f as usize], record.strand) {
            (None, s) => strands[f as usize] = Some(s),
            (Some(existing), s) if existing != s => strands[f as usize] = Some(Strand::Unknown),
            _ => {}
        }
    }

    // Flatten into parallel arrays with per-chromosome ranges and prefix
    // maximum ends.
    let mut content = Content {
        chromosomes,
        feature_ids,
        strands: strands
            .into_iter()
            .map(|s| s.unwrap_or(Strand::Unknown))
            .collect(),
        ..Default::default()
    };
    let mut prefix_max_end = Vec::with_capacity(per_chr.len());
    for list in per_chr {
        let first = content.starts.len() as u64;
        let mut max_ends = Vec::with_capacity(list.len());
        for (start, end, f) in list {
            let running = max_ends.last().copied().unwrap_or(0).max(end);
            content.starts.push(start);
            content.ends.push(end);
            content.fids.push(f);
            max_ends.push(running);
        }
        content.chr_index.push((first, max_ends.len() as u64));
        prefix_max_end.push(max_ends);
    }
    content.prefix_max_end = prefix_max_end;

    // Merged per-feature segments across chromosomes.
    content.feature_sets = vec![Vec::new(); content.feature_ids.len()];
    for i in 0..content.starts.len() {
        content.feature_sets[content.fids[i] as usize].push(Interval {
            start: content.starts[i],
            end: content.ends[i],
        });
    }
    for segments in &mut content.feature_sets {
        merge_segments(segments);
    }

    // Genomic bins: for each bin the index (within the chromosome's entry
    // range) of the first entry starting in or after the bin. At most one
    // bin per entry is stored; readers clamp beyond the last stored bin.
    content.bin_size = params.bin_size;
    for c in 0..content.chr_index.len() {
        let (first, count) = content.chr_index[c];
        let entries = &content.starts[first as usize..(first + count) as usize];
        let bin_count = match entries.last() {
            None => 0,
            Some(last_start) => (last_start / u64::from(params.bin_size) + 1).min(count),
        };
        let mut chr_bins = Vec::with_capacity(bin_count as usize);
        for b in 0..bin_count {
            let begin = b * u64::from(params.bin_size);
            chr_bins.push(entries.partition_point(|start| *start < begin) as u64);
        }
        content.bins.push(chr_bins);
    }

    content.param_feature_type = params.feature_type.clone();
    content.param_group_by = params.group_by.clone();
    content.param_format = params.format.clone();
    Ok(content)
}

// ---------------------------------------------------------------------------
// Header and directory
// ---------------------------------------------------------------------------

struct Header {
    version: u32,
    flags: u64,
    content_fingerprint: u64,
    params_fingerprint: u64,
    section_count: u32,
}

struct RawSection {
    offset: u64,
    length: u64,
    crc32: u32,
}

/// Parses and validates the fixed header. All failures are descriptive
/// strings; they never indicate a programming error.
fn read_header(bytes: &[u8]) -> std::result::Result<Header, String> {
    if (bytes.len() as u64) < HEADER_SIZE {
        return Err(format!(
            "file too short for a KCI header: {} bytes, need {HEADER_SIZE}",
            bytes.len()
        ));
    }
    if bytes[0..4] != MAGIC {
        return Err("bad magic: not a KCI index".to_string());
    }
    let endian = read_u32_at(bytes, 8);
    if endian == BYTE_SWAPPED_ENDIAN_MARK {
        return Err("byte-swapped (big-endian) KCI file is not supported".to_string());
    }
    if endian != ENDIAN_MARK {
        return Err(format!("unrecognized endianness mark 0x{endian:08X}"));
    }
    let version = read_u32_at(bytes, 4);
    if version != FORMAT_VERSION {
        return Err(format!(
            "unsupported KCI version {version}, expected {FORMAT_VERSION}"
        ));
    }
    let flags = read_u64_at(bytes, 12);
    if flags != 0 {
        return Err(format!("unknown header flag bits 0x{flags:X}"));
    }
    let section_count = read_u32_at(bytes, 36);
    if section_count > MAX_SECTIONS {
        return Err(format!(
            "oversized section_count {section_count} (maximum {MAX_SECTIONS})"
        ));
    }
    let directory_bytes = u64::from(section_count) * DIRECTORY_ENTRY_SIZE;
    if HEADER_SIZE + directory_bytes > bytes.len() as u64 {
        return Err("section directory extends past the end of the file".to_string());
    }
    Ok(Header {
        version,
        flags,
        content_fingerprint: read_u64_at(bytes, 20),
        params_fingerprint: read_u64_at(bytes, 28),
        section_count,
    })
}

/// Parses the section directory, validating tags, alignment and bounds for
/// every entry before any payload is read.
fn read_directory(
    bytes: &[u8],
    header: &Header,
) -> std::result::Result<BTreeMap<u32, RawSection>, String> {
    let mut map = BTreeMap::new();
    let file_len = bytes.len() as u64;
    for i in 0..header.section_count {
        let base = HEADER_SIZE + u64::from(i) * DIRECTORY_ENTRY_SIZE;
        let base = base as usize;
        let tag = read_u32_at(bytes, base);
        let reserved_a = read_u32_at(bytes, base + 4);
        let offset = read_u64_at(bytes, base + 8);
        let length = read_u64_at(bytes, base + 16);
        let crc = read_u32_at(bytes, base + 24);
        let reserved_b = read_u32_at(bytes, base + 28);
        if reserved_a != 0 || reserved_b != 0 {
            return Err(format!(
                "section {tag}: reserved directory fields are nonzero"
            ));
        }
        if !ALL_TAGS.contains(&tag) {
            return Err(format!("unknown section tag {tag}"));
        }
        if map.contains_key(&tag) {
            return Err(format!(
                "duplicate section tag {tag} ({})",
                section_name(tag)
            ));
        }
        if !offset.is_multiple_of(8) {
            return Err(format!(
                "section {} ({tag}): offset {offset} is not 8-byte aligned",
                section_name(tag)
            ));
        }
        if offset > file_len || length > file_len - offset {
            let end = offset + length;
            return Err(format!(
                "section {} ({tag}): payload [{offset}, {end}) is out of bounds \
                 for a {file_len}-byte file",
                section_name(tag)
            ));
        }
        map.insert(
            tag,
            RawSection {
                offset,
                length,
                crc32: crc,
            },
        );
    }
    Ok(map)
}

/// Returns the payload bytes of a validated section. Offsets and lengths
/// were already bounds-checked by `read_directory`.
fn section_payload<'a>(bytes: &'a [u8], section: &RawSection) -> Option<&'a [u8]> {
    let start = section.offset as usize;
    bytes.get(start..start + section.length as usize)
}

/// Recomputes the content fingerprint from the section payloads:
/// FNV-1a 64 over `tag u32 || length u64 || payload` in ascending tag order.
fn content_fingerprint_from(bytes: &[u8], sections: &BTreeMap<u32, RawSection>) -> u64 {
    let mut canonical = Vec::new();
    for (&tag, section) in sections {
        push_u32(&mut canonical, tag);
        push_u64(&mut canonical, section.length);
        let payload = section_payload(bytes, section).unwrap_or_default();
        canonical.extend_from_slice(payload);
    }
    fnv1a(&canonical)
}

/// Decodes every required section into owned content and cross-checks it.
fn decode_content(
    bytes: &[u8],
    sections: &BTreeMap<u32, RawSection>,
) -> std::result::Result<Content, String> {
    let mut content = Content::default();
    for tag in ALL_TAGS {
        let section = sections
            .get(&tag)
            .ok_or_else(|| format!("missing required section {} (tag {tag})", section_name(tag)))?;
        let payload = section_payload(bytes, section)
            .ok_or_else(|| format!("section {} is out of bounds", section_name(tag)))?;
        decode_into(tag, payload, &mut content)
            .map_err(|e| format!("section {}: {e}", section_name(tag)))?;
    }
    validate_content(&content)?;
    Ok(content)
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Builds the deterministic KCI byte stream for `records` under `params`.
///
/// Chromosomes and feature ids are interned in sorted order, per-chromosome
/// interval entries are sorted and deduplicated, and all sections are
/// written in ascending tag order: identical input records and parameters
/// produce byte-identical output regardless of input order.
pub fn build(records: &[FeatureRecord], params: &BuildParams) -> Result<Vec<u8>> {
    if params.bin_size == 0 {
        return Err(Error::Config("KCI bin_size must be positive".to_string()));
    }
    let content = derive_content(records, params)?;
    let mut sections: Vec<(u32, Vec<u8>)> = Vec::with_capacity(ALL_TAGS.len());
    for tag in ALL_TAGS {
        let payload = encode_payload(tag, &content)?;
        sections.push((tag, payload));
    }

    let mut canonical = Vec::new();
    for (tag, payload) in &sections {
        push_u32(&mut canonical, *tag);
        push_u64(&mut canonical, payload.len() as u64);
        canonical.extend_from_slice(payload);
    }
    let content_fingerprint = fnv1a(&canonical);
    let params_fingerprint = params.fingerprint();

    // Layout: header, directory, then payloads with 8-byte-aligned padding.
    let mut directory = Vec::new();
    let mut payloads = Vec::new();
    let mut offset = HEADER_SIZE + sections.len() as u64 * DIRECTORY_ENTRY_SIZE;
    for (tag, payload) in &sections {
        push_u32(&mut directory, *tag);
        push_u32(&mut directory, 0); // reserved
        push_u64(&mut directory, offset);
        push_u64(&mut directory, payload.len() as u64);
        push_u32(&mut directory, crc32fast::hash(payload));
        push_u32(&mut directory, 0); // reserved
        payloads.extend_from_slice(payload);
        let padding = (8 - (payload.len() as u64 % 8)) % 8;
        payloads.resize(payloads.len() + padding as usize, 0);
        offset += payload.len() as u64 + padding;
    }

    let mut out = Vec::with_capacity(HEADER_SIZE as usize + directory.len() + payloads.len());
    out.extend_from_slice(&MAGIC);
    push_u32(&mut out, FORMAT_VERSION);
    push_u32(&mut out, ENDIAN_MARK);
    push_u64(&mut out, 0); // flags
    push_u64(&mut out, content_fingerprint);
    push_u64(&mut out, params_fingerprint);
    push_u32(&mut out, sections.len() as u32);
    out.extend_from_slice(&directory);
    out.extend_from_slice(&payloads);
    Ok(out)
}

/// Builds the index and writes it to `path` atomically via
/// [`crate::output::atomic_write`]: a failed run leaves no complete-looking
/// output behind.
pub fn write_index(path: &Path, records: &[FeatureRecord], params: &BuildParams) -> Result<()> {
    let bytes = build(records, params)?;
    crate::output::atomic_write(path, |buffer| {
        buffer.extend_from_slice(&bytes);
        Ok(())
    })
}

/// A loaded, fully validated KCI index. All parsed data is owned; nothing
/// borrows from the input bytes.
#[derive(Debug, Clone)]
pub struct KciIndex {
    version: u32,
    flags: u64,
    section_count: u32,
    content_fingerprint: u64,
    params_fingerprint: u64,
    content: Content,
}

/// Parses and fully validates a KCI byte stream.
///
/// Every offset, length, alignment, CRC and both fingerprints are checked;
/// any mismatch is [`Error::Corrupt`]. The parser never panics and never
/// uses `unsafe` or borrowed casts on untrusted bytes.
pub fn load(bytes: &[u8]) -> Result<KciIndex> {
    let checked = (|| -> std::result::Result<KciIndex, String> {
        let header = read_header(bytes)?;
        let sections = read_directory(bytes, &header)?;
        for (tag, section) in &sections {
            let payload = section_payload(bytes, section)
                .ok_or_else(|| format!("section {} is out of bounds", section_name(*tag)))?;
            if crc32fast::hash(payload) != section.crc32 {
                return Err(format!("section {}: CRC mismatch", section_name(*tag)));
            }
        }
        let content = decode_content(bytes, &sections)?;
        let actual_content = content_fingerprint_from(bytes, &sections);
        if actual_content != header.content_fingerprint {
            return Err(format!(
                "content fingerprint mismatch: header 0x{:016X}, computed 0x{:016X}",
                header.content_fingerprint, actual_content
            ));
        }
        let actual_params = params_fingerprint_of(
            &content.param_feature_type,
            &content.param_group_by,
            &content.param_format,
            content.bin_size,
        );
        if actual_params != header.params_fingerprint {
            return Err(format!(
                "params fingerprint mismatch: header 0x{:016X}, computed 0x{:016X}",
                header.params_fingerprint, actual_params
            ));
        }
        Ok(KciIndex {
            version: header.version,
            flags: header.flags,
            section_count: header.section_count,
            content_fingerprint: header.content_fingerprint,
            params_fingerprint: header.params_fingerprint,
            content,
        })
    })();
    checked.map_err(Error::Corrupt)
}

/// Loads a KCI index from `path` through a read-only memory map and feeds
/// the mapped bytes through the same validating [`load`] parser.
///
/// The mapping is lazy: the OS pages in sections on access, so `mmap` does
/// not preload the file. No `transmute` and no borrowed casts are used —
/// the mapped bytes go through the identical bounds-checked owned parser.
#[cfg(feature = "mmap")]
pub fn load_mmap(path: &Path) -> Result<KciIndex> {
    let file = std::fs::File::open(path)?;
    // SAFETY: the mapping is file-backed and read-only for the lifetime of
    // `mmap`; nothing mutates the file or the mapping in this scope, so no
    // mutable aliasing is possible. Only `&[u8]` access is taken.
    let mmap = unsafe { memmap2::Mmap::map(&file)? };
    load(&mmap[..])
}

/// Outcome of a non-failing structural validation. `validate` collects
/// problems instead of returning early; it never panics on any input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KciValidationReport {
    /// Declared format version (0 when the header was unreadable).
    pub version: u32,
    /// Declared section count (as written, not as verified).
    pub section_count: u32,
    /// `false` when any section payload failed its CRC32.
    pub all_crc_ok: bool,
    /// `false` when either fingerprint could not be reproduced from the
    /// parsed content.
    pub fingerprints_match: bool,
    /// Number of interned features (0 when sections were unparsable).
    pub n_features: usize,
    /// Number of interned chromosomes (0 when sections were unparsable).
    pub n_chromosomes: usize,
    /// Human-readable problems, in discovery order.
    pub issues: Vec<String>,
}

/// Validates a KCI byte stream without loading it.
///
/// Returns [`Ok`] with a report whenever the header itself is readable;
/// every other defect (bad version, CRC failures, fingerprint mismatches,
/// out-of-bounds or misaligned sections, structural inconsistencies) is
/// recorded in [`KciValidationReport::issues`]. Only a file too short or
/// with an unreadable header is a hard [`Err`]. Never panics.
pub fn validate(bytes: &[u8]) -> Result<KciValidationReport> {
    let header = match read_header(bytes) {
        Ok(header) => header,
        Err(reason) => return Err(Error::Corrupt(reason)),
    };
    let mut report = KciValidationReport {
        version: header.version,
        section_count: header.section_count,
        all_crc_ok: true,
        fingerprints_match: true,
        n_features: 0,
        n_chromosomes: 0,
        issues: Vec::new(),
    };
    let sections = match read_directory(bytes, &header) {
        Ok(sections) => sections,
        Err(issue) => {
            report.all_crc_ok = false;
            report.fingerprints_match = false;
            report.issues.push(issue);
            return Ok(report);
        }
    };
    for (tag, section) in &sections {
        let payload = match section_payload(bytes, section) {
            Some(payload) => payload,
            None => {
                report.all_crc_ok = false;
                report
                    .issues
                    .push(format!("section {}: out of bounds", section_name(*tag)));
                continue;
            }
        };
        if crc32fast::hash(payload) != section.crc32 {
            report.all_crc_ok = false;
            report
                .issues
                .push(format!("section {}: CRC mismatch", section_name(*tag)));
        }
    }
    match decode_content(bytes, &sections) {
        Ok(content) => {
            report.n_features = content.feature_ids.len();
            report.n_chromosomes = content.chromosomes.len();
            if content_fingerprint_from(bytes, &sections) != header.content_fingerprint {
                report.fingerprints_match = false;
                report
                    .issues
                    .push("content fingerprint mismatch".to_string());
            }
            let actual_params = params_fingerprint_of(
                &content.param_feature_type,
                &content.param_group_by,
                &content.param_format,
                content.bin_size,
            );
            if actual_params != header.params_fingerprint {
                report.fingerprints_match = false;
                report
                    .issues
                    .push("params fingerprint mismatch".to_string());
            }
        }
        Err(issue) => {
            report.fingerprints_match = false;
            report.issues.push(issue);
        }
    }
    Ok(report)
}

/// Human-readable summary: header fields, the section table with CRC status
/// and the validation result. Never panics.
pub fn inspect(bytes: &[u8]) -> Result<String> {
    let header = read_header(bytes).map_err(Error::Corrupt)?;
    let mut out = String::new();
    out.push_str(&format!(
        "KCI index: version {}, {} sections, flags 0x{:X}\n",
        header.version, header.section_count, header.flags
    ));
    out.push_str(&format!(
        "content fingerprint 0x{:016X}\n",
        header.content_fingerprint
    ));
    out.push_str(&format!(
        "params fingerprint 0x{:016X}\n",
        header.params_fingerprint
    ));
    match read_directory(bytes, &header) {
        Ok(sections) => {
            out.push_str(&format!("sections ({}):\n", sections.len()));
            for (tag, section) in &sections {
                let crc_ok = section_payload(bytes, section)
                    .is_some_and(|payload| crc32fast::hash(payload) == section.crc32);
                out.push_str(&format!(
                    "  {:12} offset {:>8} length {:>8} crc {}\n",
                    section_name(*tag),
                    section.offset,
                    section.length,
                    if crc_ok { "ok" } else { "FAILED" }
                ));
            }
        }
        Err(issue) => out.push_str(&format!("directory unreadable: {issue}\n")),
    }
    let report = validate(bytes).unwrap_or_else(|error| KciValidationReport {
        version: header.version,
        section_count: header.section_count,
        all_crc_ok: false,
        fingerprints_match: false,
        n_features: 0,
        n_chromosomes: 0,
        issues: vec![error.to_string()],
    });
    if report.issues.is_empty() {
        out.push_str("validation: ok\n");
    } else {
        out.push_str(&format!("validation: {} issue(s)\n", report.issues.len()));
        for issue in &report.issues {
            out.push_str(&format!("  - {issue}\n"));
        }
    }
    Ok(out)
}

impl KciIndex {
    /// Rebuilds a queryable [`FeatureIndex`] from the loaded content.
    ///
    /// The flat per-chromosome entries are regrouped into synthetic
    /// [`FeatureRecord`]s (one per feature per chromosome) and re-derived
    /// through `FeatureIndex::build`, so interning, segment merging and
    /// query behavior follow the exact same code path as a directly built
    /// index.
    pub fn to_feature_index(&self) -> Result<FeatureIndex> {
        let content = &self.content;
        let mut grouped: BTreeMap<(u32, u32), Vec<Interval>> = BTreeMap::new();
        for (ci, &(first, count)) in content.chr_index.iter().enumerate() {
            for k in first..first + count {
                let i = k as usize;
                grouped
                    .entry((content.fids[i], ci as u32))
                    .or_default()
                    .push(Interval {
                        start: content.starts[i],
                        end: content.ends[i],
                    });
            }
        }
        let mut records = Vec::new();
        // Features with no interval entries stay interned (they can come
        // from records with empty block lists), so fill the gaps.
        let mut next_unseen = 0usize;
        for ((fid, ci), blocks) in &grouped {
            while next_unseen < *fid as usize {
                records.push(featureless_record(next_unseen, content));
                next_unseen += 1;
            }
            next_unseen = (*fid as usize) + 1;
            records.push(FeatureRecord {
                group_id: content.feature_ids[*fid as usize].clone(),
                chr: content.chromosomes[*ci as usize].clone(),
                start: blocks.iter().map(|b| b.start).min().unwrap_or(0),
                end: blocks.iter().map(|b| b.end).max().unwrap_or(0),
                strand: content.strands[*fid as usize],
                feature_type: content.param_feature_type.clone(),
                attrs: BTreeMap::new(),
                blocks: blocks.clone(),
                parents: Vec::new(),
            });
        }
        while next_unseen < content.feature_ids.len() {
            records.push(featureless_record(next_unseen, content));
            next_unseen += 1;
        }
        FeatureIndex::build(&records)
    }

    /// One-line header summary (version, sections, fingerprints, counts).
    pub fn header_summary(&self) -> String {
        format!(
            "KCI version {}, {} sections, flags 0x{:X}, content fingerprint 0x{:016X}, \
             params fingerprint 0x{:016X}, {} features, {} chromosomes",
            self.version,
            self.section_count,
            self.flags,
            self.content_fingerprint,
            self.params_fingerprint,
            self.n_features(),
            self.n_chromosomes()
        )
    }

    /// Number of interned features.
    pub fn n_features(&self) -> usize {
        self.content.feature_ids.len()
    }

    /// Number of interned chromosomes.
    pub fn n_chromosomes(&self) -> usize {
        self.content.chromosomes.len()
    }

    /// The verified content fingerprint.
    pub fn content_fingerprint(&self) -> u64 {
        self.content_fingerprint
    }

    /// The verified build-parameters fingerprint.
    pub fn params_fingerprint(&self) -> u64 {
        self.params_fingerprint
    }
}

/// Synthetic record for an interned feature without interval entries; keeps
/// the feature id interned through `FeatureIndex::build`.
fn featureless_record(fid: usize, content: &Content) -> FeatureRecord {
    FeatureRecord {
        group_id: content.feature_ids[fid].clone(),
        chr: content.chromosomes.first().cloned().unwrap_or_default(),
        start: 0,
        end: 0,
        strand: content.strands[fid],
        feature_type: content.param_feature_type.clone(),
        attrs: BTreeMap::new(),
        blocks: Vec::new(),
        parents: Vec::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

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

    fn iv(start: u64, end: u64) -> Interval {
        Interval::new(start, end).expect("valid test interval")
    }

    fn params() -> BuildParams {
        BuildParams {
            feature_type: "exon".to_string(),
            group_by: "gene_id".to_string(),
            format: "gtf".to_string(),
            bin_size: 1024,
        }
    }

    fn record(group: &str, chr: &str, blocks: Vec<Interval>, strand: Strand) -> FeatureRecord {
        let start = blocks.iter().map(|b| b.start).min().expect("non-empty");
        let end = blocks.iter().map(|b| b.end).max().expect("non-empty");
        FeatureRecord {
            group_id: group.to_string(),
            chr: chr.to_string(),
            start,
            end,
            strand,
            feature_type: "exon".to_string(),
            attrs: BTreeMap::new(),
            blocks,
            parents: Vec::new(),
        }
    }

    fn sample_records() -> Vec<FeatureRecord> {
        vec![
            record("G2", "chr2", vec![iv(0, 10)], Strand::Reverse),
            record("G1", "chr1", vec![iv(5, 15), iv(20, 30)], Strand::Forward),
            record("G3", "chr1", vec![iv(100, 200)], Strand::Unknown),
            // Exact duplicate of the second record: must deduplicate.
            record("G1", "chr1", vec![iv(5, 15), iv(20, 30)], Strand::Forward),
            // Same feature on a second chromosome.
            record("G1", "chr2", vec![iv(0, 5)], Strand::Forward),
        ]
    }

    fn valid_bytes() -> Vec<u8> {
        build(&sample_records(), &params()).expect("build")
    }

    fn expect_corrupt(bytes: Vec<u8>) {
        let error = load(&bytes).expect_err("corrupt input must be rejected");
        assert!(matches!(error, Error::Corrupt(_)), "{error:?}");
    }

    #[test]
    fn fnv1a_known_vectors() {
        assert_eq!(fnv1a(b""), 0xcbf2_9ce4_8422_2325);
        assert_eq!(fnv1a(b"a"), 0xaf63_dc4c_8601_ec8c);
    }

    #[test]
    fn round_trip_query_matches_direct_index() {
        let mut rng = Lcg(0x5EED_2026_1202);
        let chroms = ["chr1", "chr2", "chr3"];
        let mut records = Vec::new();
        for f in 0..12u32 {
            let chr = chroms[(f as usize) % chroms.len()];
            let mut blocks = Vec::new();
            for _ in 0..1 + rng.below(3) {
                let start = rng.below(400);
                blocks.push(iv(start, start + 1 + rng.below(60)));
            }
            let strand = match f % 3 {
                0 => Strand::Forward,
                1 => Strand::Reverse,
                _ => Strand::Unknown,
            };
            records.push(record(&format!("G{f}"), chr, blocks, strand));
        }
        // A duplicated record exercises interval deduplication.
        records.push(records[0].clone());

        let bytes = build(&records, &params()).expect("build");
        let kci = load(&bytes).expect("load");
        let rebuilt = kci.to_feature_index().expect("to_feature_index");
        let direct = FeatureIndex::build(&records).expect("direct build");

        assert_eq!(kci.n_features(), direct.n_features());
        assert_eq!(kci.n_chromosomes(), direct.chromosomes.len());
        assert_eq!(rebuilt.chromosomes, direct.chromosomes);
        assert_eq!(rebuilt.feature_ids, direct.feature_ids);
        assert_eq!(rebuilt.feature_segments, direct.feature_segments);
        assert_eq!(rebuilt.feature_strands, direct.feature_strands);
        for chr in chroms.iter() {
            let id = direct.chr_id(chr).expect("interned");
            for _ in 0..60 {
                let start = rng.below(500);
                let span = iv(start, start + 1 + rng.below(80));
                assert_eq!(
                    rebuilt.query(id, &span),
                    direct.query(id, &span),
                    "chr {chr} span {span:?}"
                );
            }
        }
    }

    #[test]
    fn build_is_byte_identical_across_repeats_and_input_orders() {
        let records = sample_records();
        let p = params();
        let first = build(&records, &p).expect("build 1");
        let second = build(&records, &p).expect("build 2");
        let third = build(&records, &p).expect("build 3");
        assert_eq!(first, second);
        assert_eq!(second, third);
        let mut reversed = records.clone();
        reversed.reverse();
        assert_eq!(first, build(&reversed, &p).expect("build reversed"));
    }

    #[test]
    fn different_params_change_params_fingerprint() {
        let records = sample_records();
        let p1 = params();
        let mut p2 = p1.clone();
        p2.bin_size = 4096;
        let bytes1 = build(&records, &p1).expect("build 1");
        let bytes2 = build(&records, &p2).expect("build 2");
        assert_ne!(bytes1, bytes2);
        let index1 = load(&bytes1).expect("load 1");
        let index2 = load(&bytes2).expect("load 2");
        assert_ne!(index1.params_fingerprint(), index2.params_fingerprint());
        // Identical params reproduce the identical fingerprint.
        let index3 = load(&build(&records, &p1).expect("rebuild")).expect("reload");
        assert_eq!(index1.params_fingerprint(), index3.params_fingerprint());
        assert_eq!(index1.content_fingerprint(), index3.content_fingerprint());
    }

    #[test]
    fn rejects_bad_magic() {
        let mut bytes = valid_bytes();
        bytes[0] = b'X';
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_bad_version() {
        let mut bytes = valid_bytes();
        bytes[4] = 9; // version u32 low byte
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_wrong_endian_mark() {
        let mut bytes = valid_bytes();
        // On disk the mark is the LE bytes of 0x01020304; rewrite them as
        // the byte-swapped value 0x04030201.
        bytes[8..12].copy_from_slice(&BYTE_SWAPPED_ENDIAN_MARK.to_le_bytes());
        expect_corrupt(bytes);
        let mut bytes = valid_bytes();
        bytes[8] = 0x00; // unrecognized mark
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_unknown_flag_bits() {
        let mut bytes = valid_bytes();
        bytes[12] = 1; // flags u64 low byte
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_oversized_section_count() {
        let mut bytes = valid_bytes();
        // section_count u32 at offset 36: 10000 far exceeds the file.
        bytes[36..40].copy_from_slice(&10_000u32.to_le_bytes());
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_truncated_file_and_section() {
        let bytes = valid_bytes();
        expect_corrupt(bytes[..20].to_vec()); // shorter than the header
        let mut truncated = bytes.clone();
        truncated.truncate(truncated.len() - 1); // last section loses a byte
        expect_corrupt(truncated);
        expect_corrupt(Vec::new());
    }

    #[test]
    fn rejects_flipped_payload_byte() {
        let mut bytes = valid_bytes();
        // Payloads start at 40 + 7*32 = 264; byte 274 is inside the
        // chromosomes payload (which spans 264..284 for two chromosomes).
        bytes[274] ^= 0xFF;
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_misaligned_offset() {
        let mut bytes = valid_bytes();
        // Directory entry for tag 4 (intervals) is the fourth entry; its
        // offset field sits at 40 + 3*32 + 8.
        let off_pos = (40 + 3 * 32 + 8) as usize;
        let offset = read_u64_at(&bytes, off_pos);
        bytes[off_pos..off_pos + 8].copy_from_slice(&(offset + 1).to_le_bytes());
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_unknown_and_duplicate_section_tags() {
        let mut bytes = valid_bytes();
        bytes[40..44].copy_from_slice(&99u32.to_le_bytes()); // first entry tag
        expect_corrupt(bytes);
        let mut bytes = valid_bytes();
        // Retag the first entry as feature_ids: duplicate tag.
        bytes[40..44].copy_from_slice(&SEC_FEATURE_IDS.to_le_bytes());
        expect_corrupt(bytes);
    }

    #[test]
    fn rejects_zero_bin_size_at_build() {
        let mut p = params();
        p.bin_size = 0;
        let error = build(&sample_records(), &p).expect_err("zero bin size must fail");
        assert!(matches!(error, Error::Config(_)), "{error:?}");
    }

    #[test]
    fn empty_records_round_trip() {
        let bytes = build(&[], &params()).expect("build empty");
        let kci = load(&bytes).expect("load empty");
        assert_eq!(kci.n_features(), 0);
        assert_eq!(kci.n_chromosomes(), 0);
        let index = kci.to_feature_index().expect("to_feature_index");
        assert_eq!(index.n_features(), 0);
        assert_eq!(index.chromosomes.len(), 0);
    }

    #[test]
    fn validate_reports_issues_for_tampered_file() {
        let mut bytes = valid_bytes();
        bytes[274] ^= 0xFF; // flip a chromosomes-payload byte
        let report = validate(&bytes).expect("validate on a readable header");
        assert!(!report.all_crc_ok);
        assert!(!report.issues.is_empty());
        assert_eq!(report.version, FORMAT_VERSION);

        let clean = validate(&valid_bytes()).expect("validate clean file");
        assert!(clean.issues.is_empty(), "{clean:?}");
        assert!(clean.all_crc_ok);
        assert!(clean.fingerprints_match);
        assert_eq!(clean.n_features, 3);
        assert_eq!(clean.n_chromosomes, 2);
        // A file without even a readable header is a hard error.
        assert!(validate(b"nope").is_err());
    }

    #[test]
    fn inspect_lists_version_sections_and_crc_status() {
        let text = inspect(&valid_bytes()).expect("inspect");
        assert!(text.contains("version 1"), "{text}");
        for name in [
            "chromosomes",
            "feature_ids",
            "feature_meta",
            "intervals",
            "feature_sets",
            "chr_index",
            "bins",
        ] {
            assert!(text.contains(name), "missing {name} in:\n{text}");
        }
        assert!(text.contains("crc ok"), "{text}");
        assert!(text.contains("validation: ok"), "{text}");

        let mut bytes = valid_bytes();
        bytes[274] ^= 0xFF;
        let text = inspect(&bytes).expect("inspect tampered");
        assert!(text.contains("crc FAILED"), "{text}");
        assert!(
            text.contains("CRC mismatch") && !text.contains("validation: ok"),
            "{text}"
        );
    }

    #[test]
    fn write_index_produces_a_loadable_file() {
        let dir = std::env::temp_dir().join(format!("kira-kci-write-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("mkdir");
        let path = dir.join("index.kci");
        write_index(&path, &sample_records(), &params()).expect("write_index");
        let bytes = fs::read(&path).expect("read back");
        let kci = load(&bytes).expect("load written index");
        assert_eq!(kci.n_features(), 3);
        assert_eq!(kci.n_chromosomes(), 2);
        assert_eq!(
            fs::read_dir(&dir).expect("list").count(),
            1,
            "no temp files"
        );
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn header_summary_and_accessors() {
        let kci = load(&valid_bytes()).expect("load");
        let summary = kci.header_summary();
        assert!(summary.contains("version 1"), "{summary}");
        assert!(summary.contains("3 features"), "{summary}");
        assert!(summary.contains("2 chromosomes"), "{summary}");
        assert_eq!(kci.n_features(), 3);
        assert_eq!(kci.n_chromosomes(), 2);
        let rebuilt = kci.to_feature_index().expect("to_feature_index");
        assert_eq!(
            rebuilt.segments(rebuilt.chr_id("chr2").expect("chr2") as u32),
            vec![iv(0, 10)]
        );
    }

    #[cfg(feature = "mmap")]
    #[test]
    fn mmap_round_trip() {
        let dir = std::env::temp_dir().join(format!("kira-kci-mmap-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("mkdir");
        let path = dir.join("index.kci");
        write_index(&path, &sample_records(), &params()).expect("write_index");
        let kci = load_mmap(&path).expect("load_mmap");
        assert_eq!(kci.n_features(), 3);
        assert_eq!(kci.n_chromosomes(), 2);
        let in_memory = load(&valid_bytes()).expect("load bytes");
        assert_eq!(kci.content_fingerprint(), in_memory.content_fingerprint());
        assert_eq!(kci.params_fingerprint(), in_memory.params_fingerprint());
        let rebuilt = kci.to_feature_index().expect("to_feature_index");
        assert_eq!(
            rebuilt.feature_ids,
            in_memory.to_feature_index().expect("idx").feature_ids
        );
        let _ = fs::remove_dir_all(&dir);
    }
}
