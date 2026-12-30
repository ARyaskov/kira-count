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
//!   offset  4  version u32                  (1 through 5)
//!   offset  8  endian_mark u32              ([ENDIAN_MARK])
//!   offset 12  flags u64                    (reserved, must be 0)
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
//! * `reference_dictionary` (tag 8, versions 2 through 4): a `u32` entry count,
//!   then the contig name, a `u64` length (0 for unknown), and the M5
//!   checksum (empty for unknown), in sorted contig name order. Names and
//!   checksums are length-prefixed UTF-8. Names include any aliases resolved
//!   at build time. The dictionary may contain additional uncounted contigs.
//! * `build_provenance` (tag 9, versions 3 and 4): length-prefixed grouping policy
//!   and source annotation fingerprint, followed by a u32 pair count and
//!   sorted length-prefixed source and destination names for applied aliases.
//! * `reference_order` (tag 10, version 4): `u32` contig count, then
//!   length-prefixed alias-resolved sequence names in source FASTA order.
//!   A complete dictionary with sequence identities is required.
//!   Each source dictionary name occurs exactly once.
//! * `reference_topology` (tag 11, version 5): positive `u32` count, then
//!   sorted length-prefixed contig names with a `u64` circular length.
//!   A zero length records an explicitly linear contig.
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
//! and `bins` sections. In v3 the provenance fields also contribute to
//! the parameters fingerprint.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, Cursor, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::time::{Duration, Instant};

use crate::alignment::SequenceIdentity;
use crate::annotation::{
    FeatureRecord, ReferenceDictionary, ReferenceTopologies, ReferenceTopology, valid_m5,
};
use crate::error::{Error, Result};
use crate::index::{FeatureIndex, IndexData, IndexEntries};
use crate::interval::{Interval, Strand};

/// Magic bytes at offset 0 of every `.kci` file.
pub const MAGIC: [u8; 4] = *b"KCI\0";
/// Format version for KCI indexes without a source sequence dictionary.
pub const FORMAT_VERSION: u32 = 1;
/// Format version for KCI indexes with a source sequence dictionary.
pub const IDENTITY_FORMAT_VERSION: u32 = 2;
/// Format version for indexes that record annotation provenance.
pub const PROVENANCE_FORMAT_VERSION: u32 = 3;
/// Format version for indexes that preserve the source FASTA order.
pub const ORDERED_FORMAT_VERSION: u32 = 4;
/// Format version for indexes that preserve explicit reference topology.
pub const TOPOLOGY_FORMAT_VERSION: u32 = 5;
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
/// Section tag: source sequence lengths and M5 values.
pub const SEC_REFERENCE_DICTIONARY: u32 = 8;
/// Section tag: grouping policy, source fingerprint and alias map.
pub const SEC_BUILD_PROVENANCE: u32 = 9;
/// Section tag: sequence names in source FASTA order.
pub const SEC_REFERENCE_ORDER: u32 = 10;
/// Section tag: annotation topology and circular length.
pub const SEC_REFERENCE_TOPOLOGY: u32 = 11;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BuildProvenance {
    pub(crate) group_values: &'static str,
    pub(crate) source_fingerprint: String,
    pub(crate) aliases: BTreeMap<String, String>,
}

impl BuildProvenance {
    pub(crate) fn json(&self) -> serde_json::Value {
        serde_json::json!({
            "group_values": self.group_values,
            "source_annotation_fingerprint": self.source_fingerprint,
            "aliases": self.aliases,
        })
    }

    fn encode(&self, out: &mut impl Write) -> Result<()> {
        push_string(out, self.group_values)?;
        push_string(out, &self.source_fingerprint)?;
        let count = u32::try_from(self.aliases.len())
            .map_err(|_| Error::Unsupported("too many KCI aliases".into()))?;
        push_u32(out, count)?;
        for (source, target) in &self.aliases {
            push_string(out, source)?;
            push_string(out, target)?;
        }
        Ok(())
    }

    fn decode(reader: &mut Reader<impl Read>) -> std::result::Result<Self, String> {
        let group_values = match reader.string()?.as_str() {
            "strict" => "strict",
            "first" => "first",
            "all" => "all",
            _ => return Err("invalid grouping policy".into()),
        };
        let source_fingerprint = reader.string()?;
        if source_fingerprint.len() != 16
            || !source_fingerprint
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit())
        {
            return Err("invalid source annotation fingerprint".into());
        }
        let mut aliases = BTreeMap::new();
        let count = reader.bounded_count(8)?;
        reader.reserve(count as u64, map_entry_bytes::<String, String>())?;
        for _ in 0..count {
            let source = reader.string()?;
            let target = reader.string()?;
            if source.is_empty()
                || target.is_empty()
                || aliases
                    .last_key_value()
                    .is_some_and(|(key, _)| key >= &source)
            {
                return Err("invalid or unsorted alias names".into());
            }
            aliases.insert(source, target);
        }
        if reader.remaining() != 0 {
            return Err("trailing build provenance data".into());
        }
        Ok(Self {
            group_values,
            source_fingerprint,
            aliases,
        })
    }
}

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
    /// Annotation format name, such as `gtf`, `gff3`, `bed`, `saf` or `kref`.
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
    fn fingerprint(&self, provenance: Option<&BuildProvenance>) -> Result<u64> {
        params_fingerprint_of(
            &self.feature_type,
            &self.group_by,
            &self.format,
            self.bin_size,
            provenance,
        )
    }
}

/// FNV-1a 64 over the canonical `BuildParams` serialization.
fn params_fingerprint_of(
    feature_type: &str,
    group_by: &str,
    format: &str,
    bin_size: u32,
    provenance: Option<&BuildProvenance>,
) -> Result<u64> {
    let mut hash = FingerprintWriter(FNV_OFFSET);
    push_string(&mut hash, feature_type)?;
    push_string(&mut hash, group_by)?;
    push_string(&mut hash, format)?;
    push_u32(&mut hash, bin_size)?;
    if let Some(provenance) = provenance {
        provenance.encode(&mut hash)?;
    }
    Ok(hash.0)
}

const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;

fn update_fingerprint(hash: &mut u64, bytes: &[u8]) {
    for &byte in bytes {
        *hash ^= u64::from(byte);
        *hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
}

struct FingerprintWriter(u64);

impl Write for FingerprintWriter {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        update_fingerprint(&mut self.0, bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn push_u32(out: &mut impl Write, value: u32) -> Result<()> {
    Ok(out.write_all(&value.to_le_bytes())?)
}

fn push_u64(out: &mut impl Write, value: u64) -> Result<()> {
    Ok(out.write_all(&value.to_le_bytes())?)
}

fn push_string(out: &mut impl Write, value: &str) -> Result<()> {
    let len = u32::try_from(value.len())
        .map_err(|_| Error::Unsupported("KCI string exceeds u32 length".into()))?;
    push_u32(out, len)?;
    Ok(out.write_all(value.as_bytes())?)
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
struct DecodeBudget {
    limit: u64,
    used: u64,
    exceeded: Option<u64>,
}

impl DecodeBudget {
    fn new(limit: u64) -> Self {
        Self {
            limit,
            used: 0,
            exceeded: None,
        }
    }

    fn memory_error(&self) -> Option<Error> {
        self.exceeded.map(|required_bytes| Error::KciMemoryLimit {
            required_bytes,
            limit_bytes: self.limit,
        })
    }

    fn report(&self) -> KciLoadMemory {
        KciLoadMemory {
            decoded_bytes: self.used,
            limit_bytes: self.limit,
        }
    }

    fn reserve(&mut self, bytes: u64) -> bool {
        let required = self.used.saturating_add(bytes);
        if required > self.limit {
            self.exceeded = Some(required);
            false
        } else {
            self.used = required;
            true
        }
    }
}

// Estimate node links and unused allocations in addition to key/value payload.
fn map_entry_bytes<K, V>() -> u64 {
    (3 * size_of::<(K, V)>() + 2 * size_of::<usize>()) as u64
}

struct Reader<'a, R> {
    input: R,
    remaining: u64,
    budget: Option<&'a mut DecodeBudget>,
}

impl<'a, R: Read> Reader<'a, R> {
    fn new(input: R, length: u64) -> Self {
        Self {
            input,
            remaining: length,
            budget: None,
        }
    }

    fn with_budget(mut self, budget: &'a mut DecodeBudget) -> Self {
        self.budget = Some(budget);
        self
    }

    fn reserve(&mut self, count: u64, stride: u64) -> std::result::Result<(), String> {
        if let Some(budget) = self.budget.as_deref_mut()
            && !budget.reserve(count.saturating_mul(stride))
        {
            return Err("decoded KCI table exceeds the memory limit".into());
        }
        Ok(())
    }

    fn vector<T>(&mut self, count: u64) -> std::result::Result<Vec<T>, String> {
        self.reserve(count, size_of::<T>() as u64)?;
        let count = usize::try_from(count).map_err(|_| "decoded table length exceeds usize")?;
        let mut values = Vec::new();
        values
            .try_reserve_exact(count)
            .map_err(|error| format!("could not reserve {count} decoded table entries: {error}"))?;
        Ok(values)
    }

    fn release(&mut self, bytes: usize) {
        if let Some(budget) = self.budget.as_deref_mut() {
            budget.used -= bytes as u64;
        }
    }

    fn remaining(&self) -> u64 {
        self.remaining
    }

    fn read(&mut self, out: &mut [u8]) -> std::result::Result<(), String> {
        let length = out.len() as u64;
        if self.remaining < length {
            return Err(format!(
                "section ends prematurely: need {length} bytes, {} remain",
                self.remaining
            ));
        }
        self.input
            .read_exact(out)
            .map_err(|error| error.to_string())?;
        self.remaining -= length;
        Ok(())
    }

    fn u8(&mut self) -> std::result::Result<u8, String> {
        let mut bytes = [0; 1];
        self.read(&mut bytes)?;
        Ok(bytes[0])
    }

    fn u32(&mut self) -> std::result::Result<u32, String> {
        let mut bytes = [0; 4];
        self.read(&mut bytes)?;
        Ok(u32::from_le_bytes(bytes))
    }

    fn u64(&mut self) -> std::result::Result<u64, String> {
        let mut bytes = [0; 8];
        self.read(&mut bytes)?;
        Ok(u64::from_le_bytes(bytes))
    }

    /// Reads a `u32` count, rejecting values that could not fit into the
    /// remaining bytes even at `min_elem` bytes per element. Prevents
    /// attacker-controlled allocation sizes on corrupt input.
    fn bounded_count(&mut self, min_elem: usize) -> std::result::Result<usize, String> {
        let count = self.u32()?;
        if min_elem > 0 && count as u64 > self.remaining() / min_elem as u64 {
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
        if min_elem > 0 && count > self.remaining() / min_elem {
            return Err(format!(
                "declared count {count} exceeds the remaining section size"
            ));
        }
        Ok(count)
    }

    /// Reads a length-prefixed UTF-8 string.
    fn string(&mut self) -> std::result::Result<String, String> {
        let len = self.bounded_count(1)?;
        let mut bytes = self.vector(len as u64)?;
        bytes.resize(len, 0);
        self.read(&mut bytes)?;
        String::from_utf8(bytes)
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
    index: IndexData,
    // BuildParams strings stored in feature_meta.
    param_feature_type: String,
    param_group_by: String,
    param_format: String,
    feature_set_count: usize,
    feature_id_count: usize,
    strand_count: usize,
    bin_size: u32,
    /// Per chromosome: first-entry index per bin.
    bins: Vec<Vec<u64>>,
    dictionary: Option<ReferenceDictionary>,
    provenance: Option<BuildProvenance>,
    reference_order: Option<Vec<String>>,
    topologies: ReferenceTopologies,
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
        SEC_REFERENCE_DICTIONARY => "reference_dictionary",
        SEC_BUILD_PROVENANCE => "build_provenance",
        SEC_REFERENCE_ORDER => "reference_order",
        SEC_REFERENCE_TOPOLOGY => "reference_topology",
        _ => "unknown",
    }
}

const BASE_TAGS: [u32; 7] = [
    SEC_CHROMOSOMES,
    SEC_FEATURE_IDS,
    SEC_FEATURE_META,
    SEC_INTERVALS,
    SEC_FEATURE_SETS,
    SEC_CHR_INDEX,
    SEC_BINS,
];

/// Encodes one section payload from `content`.
fn encode_payload(tag: u32, content: &Content, out: &mut impl Write) -> Result<()> {
    let index = &content.index;
    let entries = &index.entries;
    match tag {
        SEC_CHROMOSOMES => {
            push_u32(out, index.chromosomes.len() as u32)?;
            for name in &index.chromosomes {
                push_string(out, name)?;
            }
        }
        SEC_FEATURE_IDS => {
            push_u32(out, index.feature_ids.len() as u32)?;
            for id in &index.feature_ids {
                push_string(out, id)?;
            }
        }
        SEC_FEATURE_META => {
            push_u32(out, index.strands.len() as u32)?;
            push_string(out, &content.param_feature_type)?;
            push_string(out, &content.param_group_by)?;
            push_string(out, &content.param_format)?;
            for strand in &index.strands {
                out.write_all(&[strand_code(*strand)])?;
            }
        }
        SEC_INTERVALS => {
            push_u64(out, entries.starts.len() as u64)?;
            for i in 0..entries.starts.len() {
                push_u64(out, entries.starts[i])?;
                push_u64(out, entries.ends[i])?;
                push_u32(out, entries.fids[i])?;
            }
        }
        SEC_CHR_INDEX => {
            push_u32(out, entries.chr_index.len() as u32)?;
            for (ci, &(first, count)) in entries.chr_index.iter().enumerate() {
                push_u64(out, first)?;
                push_u64(out, count)?;
                for &max_end in &entries.prefix_max_end[ci] {
                    push_u64(out, max_end)?;
                }
            }
        }
        SEC_BINS => {
            push_u32(out, content.bin_size)?;
            push_u32(out, content.bins.len() as u32)?;
            for chr_bins in &content.bins {
                push_u64(out, chr_bins.len() as u64)?;
                for &entry in chr_bins {
                    push_u64(out, entry)?;
                }
            }
        }
        SEC_REFERENCE_DICTIONARY => {
            let dictionary = content
                .dictionary
                .as_ref()
                .ok_or_else(|| Error::Config("missing KCI reference dictionary".into()))?;
            let count = u32::try_from(dictionary.len())
                .map_err(|_| Error::Unsupported("too many KCI reference sequences".into()))?;
            push_u32(out, count)?;
            for (name, identity) in dictionary {
                push_string(out, name)?;
                push_u64(out, identity.length.unwrap_or(0))?;
                push_string(out, identity.md5.as_deref().unwrap_or_default())?;
            }
        }
        SEC_REFERENCE_ORDER => {
            let order = content.reference_order.as_deref().unwrap_or_default();
            let count = u32::try_from(order.len())
                .map_err(|_| Error::Unsupported("too many KCI reference sequences".into()))?;
            push_u32(out, count)?;
            for name in order {
                push_string(out, name)?;
            }
        }
        SEC_REFERENCE_TOPOLOGY => {
            let count = u32::try_from(content.topologies.len())
                .map_err(|_| Error::Unsupported("too many KCI reference sequences".into()))?;
            push_u32(out, count)?;
            for (name, topology) in &content.topologies {
                push_string(out, name)?;
                let length = match topology {
                    ReferenceTopology::Linear => 0,
                    ReferenceTopology::Circular(length) => *length,
                };
                push_u64(out, length)?;
            }
        }
        SEC_BUILD_PROVENANCE => {
            content
                .provenance
                .as_ref()
                .ok_or_else(|| Error::Config("missing KCI build provenance".into()))?
                .encode(out)?;
        }
        other => {
            return Err(Error::Unsupported(format!(
                "cannot encode unknown section tag {other}"
            )));
        }
    }
    Ok(())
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
#[derive(Clone, Copy, PartialEq, Eq)]
enum DecodeFor {
    Count,
    Validate,
}

fn decode_into(
    tag: u32,
    mut reader: Reader<impl Read>,
    content: &mut Content,
    purpose: DecodeFor,
) -> std::result::Result<(), String> {
    match tag {
        SEC_CHROMOSOMES | SEC_FEATURE_IDS => {
            let count = reader.bounded_count(4)?;
            if tag == SEC_FEATURE_IDS {
                content.feature_id_count = count;
            }
            if tag == SEC_FEATURE_IDS && purpose == DecodeFor::Validate {
                let mut previous = String::new();
                for i in 0..count {
                    let next = reader.string()?;
                    if i != 0 && previous >= next {
                        return Err(
                            "chromosome and feature dictionaries must be sorted and unique".into(),
                        );
                    }
                    reader.release(previous.len());
                    previous = next;
                }
                reader.release(previous.len());
            } else {
                let mut values = reader.vector(count as u64)?;
                for _ in 0..count {
                    values.push(reader.string()?);
                }
                if tag == SEC_CHROMOSOMES {
                    content.index.chromosomes = values;
                } else {
                    content.index.feature_ids = values;
                }
            }
        }
        SEC_FEATURE_META => {
            let count = reader.bounded_count(1)?;
            content.param_feature_type = reader.string()?;
            content.param_group_by = reader.string()?;
            content.param_format = reader.string()?;
            content.strand_count = count;
            let mut strands = reader.vector(if purpose == DecodeFor::Count {
                count as u64
            } else {
                0
            })?;
            for _ in 0..count {
                let code = reader.u8()?;
                let strand = match code {
                    0 => Strand::Forward,
                    1 => Strand::Reverse,
                    2 => Strand::Unknown,
                    other => return Err(format!("invalid strand code {other}")),
                };
                if purpose == DecodeFor::Count {
                    strands.push(strand);
                }
            }
            content.index.strands = strands;
        }
        SEC_INTERVALS => {
            let total = reader.bounded_count64(INTERVAL_STRIDE)?;
            let mut starts = reader.vector(total)?;
            let mut ends = reader.vector(total)?;
            let mut fids = reader.vector(total)?;
            for _ in 0..total {
                starts.push(reader.u64()?);
                ends.push(reader.u64()?);
                fids.push(reader.u32()?);
            }
            content.index.entries.starts = starts;
            content.index.entries.ends = ends;
            content.index.entries.fids = fids;
        }
        SEC_FEATURE_SETS => {
            let features = reader.bounded_count(8)?;
            for _ in 0..features {
                let count = reader.bounded_count64(SEGMENT_STRIDE)?;
                let mut previous_end = None;
                for _ in 0..count {
                    let start = reader.u64()?;
                    let end = reader.u64()?;
                    if start >= end || previous_end.is_some_and(|previous| previous >= start) {
                        return Err("invalid or unmerged feature segment".into());
                    }
                    previous_end = Some(end);
                }
            }
            content.feature_set_count = features;
        }
        SEC_CHR_INDEX => {
            let count = reader.bounded_count(16)?;
            let mut chr_index = reader.vector(count as u64)?;
            let mut prefix = reader.vector(count as u64)?;
            for _ in 0..count {
                let first = reader.u64()?;
                let entries = reader.bounded_count64(8)?;
                let mut max_ends = reader.vector(entries)?;
                for _ in 0..entries {
                    max_ends.push(reader.u64()?);
                }
                chr_index.push((first, entries));
                prefix.push(max_ends);
            }
            content.index.entries.chr_index = chr_index;
            content.index.entries.prefix_max_end = prefix;
        }
        SEC_BINS => {
            content.bin_size = reader.u32()?;
            let count = reader.bounded_count(8)?;
            let mut bins = reader.vector(count as u64)?;
            for _ in 0..count {
                let entries = reader.bounded_count64(8)?;
                let mut chr_bins = reader.vector(entries)?;
                for _ in 0..entries {
                    chr_bins.push(reader.u64()?);
                }
                bins.push(chr_bins);
            }
            content.bins = bins;
        }
        SEC_REFERENCE_DICTIONARY => {
            let mut dictionary = ReferenceDictionary::new();
            let count = reader.bounded_count(4 + 8 + 4)?;
            reader.reserve(count as u64, map_entry_bytes::<String, SequenceIdentity>())?;
            for _ in 0..count {
                let name = reader.string()?;
                if dictionary
                    .last_key_value()
                    .is_some_and(|(previous, _)| previous >= &name)
                {
                    return Err("reference sequence names must be sorted and unique".into());
                }
                let length = reader.u64()?;
                let md5 = reader.string()?;
                dictionary.insert(
                    name,
                    SequenceIdentity {
                        length: (length > 0).then_some(length),
                        md5: (!md5.is_empty()).then_some(md5),
                        circular: None,
                    },
                );
            }
            if reader.remaining() != 0 {
                return Err("trailing reference dictionary data".into());
            }
            content.dictionary = Some(dictionary);
        }
        SEC_REFERENCE_ORDER => {
            let count = reader.bounded_count(5)?;
            let mut order = reader.vector(count as u64)?;
            for _ in 0..count {
                order.push(reader.string()?);
            }
            let mut sorted_names = reader.vector::<&str>(count as u64)?;
            sorted_names.extend(order.iter().map(String::as_str));
            sorted_names.sort_unstable();
            if sorted_names.windows(2).any(|names| names[0] == names[1]) {
                return Err("duplicate reference order sequence name".into());
            }
            drop(sorted_names);
            reader.release(count * size_of::<&str>());
            content.reference_order = Some(order);
        }
        SEC_REFERENCE_TOPOLOGY => {
            let count = reader.bounded_count(4 + 8)?;
            if count == 0 {
                return Err("empty topology section".into());
            }
            reader.reserve(count as u64, map_entry_bytes::<String, ReferenceTopology>())?;
            for _ in 0..count {
                let name = reader.string()?;
                if content
                    .topologies
                    .last_key_value()
                    .is_some_and(|(previous, _)| previous >= &name)
                {
                    return Err("topology sequence names must be sorted and unique".into());
                }
                let topology = match reader.u64()? {
                    0 => ReferenceTopology::Linear,
                    length => ReferenceTopology::Circular(length),
                };
                content.topologies.insert(name, topology);
            }
        }
        SEC_BUILD_PROVENANCE => {
            content.provenance = Some(BuildProvenance::decode(&mut reader)?);
        }
        other => return Err(format!("unknown section tag {other}")),
    }
    if reader.remaining() != 0 {
        return Err("trailing section payload bytes".into());
    }
    Ok(())
}

/// Checks the metadata used by both validation strategies.
fn validate_metadata(content: &Content) -> std::result::Result<(), String> {
    let index = &content.index;
    if !index
        .chromosomes
        .windows(2)
        .all(|names| names[0] < names[1])
        || !index.feature_ids.windows(2).all(|ids| ids[0] < ids[1])
    {
        return Err("chromosome and feature dictionaries must be sorted and unique".to_string());
    }
    if content.strand_count != content.feature_id_count {
        return Err(format!(
            "feature_meta declares {} strands for {} feature ids",
            content.strand_count, content.feature_id_count
        ));
    }
    if content.feature_set_count != content.feature_id_count {
        return Err(format!(
            "feature_sets covers {} features for {} feature ids",
            content.feature_set_count, content.feature_id_count
        ));
    }
    if content.bin_size == 0 {
        return Err("bins section declares bin size 0".into());
    }
    if let Some(dictionary) = &content.dictionary {
        if content.param_format != "kref" || dictionary.is_empty() {
            return Err("sequence dictionary requires a KREF annotation".into());
        }
        for (name, identity) in dictionary {
            if name.is_empty() || name.chars().any(|ch| ch.is_control() || ch.is_whitespace()) {
                return Err("invalid reference dictionary sequence name".into());
            }
            if identity.length == Some(0)
                || identity
                    .md5
                    .as_deref()
                    .is_some_and(|md5| !valid_m5(md5) || identity.length.is_none())
            {
                return Err(format!("invalid reference dictionary identity for {name}"));
            }
        }
    }
    if let Some(order) = &content.reference_order {
        let Some(dictionary) = &content.dictionary else {
            return Err("reference order requires a sequence dictionary".into());
        };
        if order.len() != dictionary.len()
            || order.iter().any(|name| {
                !dictionary
                    .get(name)
                    .is_some_and(|identity| identity.length.is_some() && identity.md5.is_some())
            })
        {
            return Err("reference order must cover the complete sequence dictionary".into());
        }
    }
    for (name, topology) in &content.topologies {
        if name.is_empty() || name.chars().any(|ch| ch.is_control() || ch.is_whitespace()) {
            return Err("invalid topology sequence name".into());
        }
        if let &ReferenceTopology::Circular(length) = topology
            && (length == 0
                || content
                    .dictionary
                    .as_ref()
                    .and_then(|dict| dict.get(name))
                    .and_then(|entry| entry.length)
                    .is_some_and(|expected| expected != length))
        {
            return Err(format!("invalid circular length for {name}"));
        }
    }
    Ok(())
}

fn chromosome_length(content: &Content, chr: &str) -> std::result::Result<Option<u64>, String> {
    if let Some(&ReferenceTopology::Circular(length)) = content.topologies.get(chr) {
        return Ok(Some(length));
    }
    content.dictionary.as_ref().map_or(Ok(None), |dictionary| {
        dictionary
            .get(chr)
            .map(|identity| identity.length)
            .ok_or_else(|| format!("reference dictionary is missing indexed chromosome {chr}"))
    })
}

fn checked_entry_range(
    chr: &str,
    first: u64,
    count: u64,
    next: u64,
    total: u64,
) -> std::result::Result<u64, String> {
    if first != next {
        return Err(format!(
            "chromosome {chr}: entry range starts at {first}, expected {next}"
        ));
    }
    first
        .checked_add(count)
        .filter(|&end| end <= total)
        .ok_or_else(|| format!("chromosome {chr}: entry range exceeds {total} entries"))
}

fn check_partition_end(next: u64, total: u64) -> std::result::Result<(), String> {
    if next != total {
        return Err(format!(
            "chromosome entry ranges cover {next} of {total} intervals"
        ));
    }
    Ok(())
}

/// Structural cross-checks over the fully decoded content.
fn validate_content(content: &Content) -> std::result::Result<(), String> {
    validate_metadata(content)?;
    let index = &content.index;
    let entries = &index.entries;
    if entries.starts.len() != entries.ends.len() || entries.starts.len() != entries.fids.len() {
        return Err("intervals entry arrays have mismatched lengths".to_string());
    }
    if entries.chr_index.len() != index.chromosomes.len()
        || entries.prefix_max_end.len() != index.chromosomes.len()
        || content.bins.len() != index.chromosomes.len()
    {
        return Err("chromosome-indexed sections disagree on chromosome count".to_string());
    }
    let total = entries.starts.len() as u64;
    let mut next = 0;
    for (ci, chr) in index.chromosomes.iter().enumerate() {
        let length = chromosome_length(content, chr)?;
        let (first, count) = entries.chr_index[ci];
        let end = checked_entry_range(chr, first, count, next, total)?;
        next = end;
        let (first, end) = (first as usize, end as usize);
        let max_ends = &entries.prefix_max_end[ci];
        if max_ends.len() != end - first {
            return Err(format!(
                "chromosome {}: prefix max-end table has {} values for {} entries",
                chr,
                max_ends.len(),
                end - first
            ));
        }
        let mut check = ChromosomeCheck::new(chr, content.feature_id_count, length);
        for k in first..end {
            check.interval(
                k as u64,
                (entries.starts[k], entries.ends[k], entries.fids[k]),
                max_ends[k - first],
            )?;
        }
        let chr_bins = &content.bins[ci];
        check.bin_count(chr_bins.len() as u64, count)?;
        let mut previous_bin = 0;
        for (b, &entry) in chr_bins.iter().enumerate() {
            check.bin_offset(b as u64, entry, previous_bin, count)?;
            let local = entry as usize;
            check.bin_bounds(
                b as u64,
                content.bin_size,
                local.checked_sub(1).map(|i| entries.starts[first + i]),
                (first + local < end).then(|| entries.starts[first + local]),
            )?;
            previous_bin = entry;
        }
    }
    check_partition_end(next, total)
}

struct ChromosomeCheck<'a> {
    name: &'a str,
    features: usize,
    length: Option<u64>,
    previous_entry: Option<(u64, u64, u32)>,
    previous_max_end: u64,
}

impl<'a> ChromosomeCheck<'a> {
    fn new(name: &'a str, features: usize, length: Option<u64>) -> Self {
        Self {
            name,
            features,
            length,
            previous_entry: None,
            previous_max_end: 0,
        }
    }

    fn interval(
        &mut self,
        k: u64,
        (start, end, fid): (u64, u64, u32),
        max_end: u64,
    ) -> std::result::Result<(), String> {
        let chr = self.name;
        if self
            .previous_entry
            .is_some_and(|previous| previous >= (start, end, fid))
        {
            return Err(format!(
                "chromosome {chr}: interval entries must be sorted and unique at entry {k}"
            ));
        }
        if fid as usize >= self.features {
            return Err(format!(
                "chromosome {chr}: entry {k} references feature id {fid} out of range"
            ));
        }
        if start >= end || self.length.is_some_and(|length| end > length) {
            return Err(format!(
                "chromosome {chr}: entry {k} has invalid interval [{start}, {end})"
            ));
        }
        if max_end < self.previous_max_end {
            return Err(format!(
                "chromosome {chr}: prefix max-end decreases at entry {k}"
            ));
        }
        if max_end < end {
            return Err(format!(
                "chromosome {chr}: prefix max-end {max_end} is below entry end {end} at entry {k}"
            ));
        }
        self.previous_entry = Some((start, end, fid));
        self.previous_max_end = max_end;
        Ok(())
    }

    fn bin_count(&self, bins: u64, count: u64) -> std::result::Result<(), String> {
        if bins > count {
            return Err(format!(
                "chromosome {}: {bins} bins exceed {count} entries",
                self.name
            ));
        }
        Ok(())
    }

    fn bin_offset(
        &self,
        bin: u64,
        entry: u64,
        previous: u64,
        count: u64,
    ) -> std::result::Result<(), String> {
        if entry > count {
            return Err(format!(
                "chromosome {}: bin {bin} first-entry index {entry} exceeds {count} entries",
                self.name,
            ));
        }
        if entry < previous {
            return Err(format!(
                "chromosome {}: bin offsets are not nondecreasing at bin {bin}",
                self.name,
            ));
        }
        Ok(())
    }

    fn bin_bounds(
        &self,
        bin: u64,
        size: u32,
        previous_start: Option<u64>,
        current_start: Option<u64>,
    ) -> std::result::Result<(), String> {
        let begin = bin
            .checked_mul(u64::from(size))
            .ok_or_else(|| "bin start coordinate overflow".to_owned())?;
        if previous_start.is_some_and(|start| start >= begin)
            || current_start.is_some_and(|start| start < begin)
        {
            return Err(format!(
                "chromosome {}: incorrect first-entry offset in bin {bin}",
                self.name
            ));
        }
        Ok(())
    }
}

/// Packages normalized index data with the extra sections stored by KCI v1.
fn derive_content(records: &[FeatureRecord], params: &BuildParams) -> Result<Content> {
    let mut content = Content {
        index: IndexData::from_records(records)?,
        ..Default::default()
    };

    let entries = &content.index.entries;
    content.feature_id_count = content.index.feature_ids.len();
    content.strand_count = content.index.strands.len();
    content.feature_set_count = content.feature_id_count;

    // Genomic bins: for each bin the index (within the chromosome's entry
    // range) of the first entry starting in or after the bin. At most one
    // bin per entry is stored; readers clamp beyond the last stored bin.
    content.bin_size = params.bin_size;
    for &(first, count) in &entries.chr_index {
        let starts = &entries.starts[first as usize..(first + count) as usize];
        let bin_count = match starts.last() {
            None => 0,
            Some(last_start) => (last_start / u64::from(params.bin_size) + 1).min(count),
        };
        let mut chr_bins = Vec::with_capacity(bin_count as usize);
        for b in 0..bin_count {
            let begin = b * u64::from(params.bin_size);
            chr_bins.push(starts.partition_point(|start| *start < begin) as u64);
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
    if !matches!(
        version,
        FORMAT_VERSION
            | IDENTITY_FORMAT_VERSION
            | PROVENANCE_FORMAT_VERSION
            | ORDERED_FORMAT_VERSION
            | TOPOLOGY_FORMAT_VERSION
    ) {
        return Err(format!("unsupported KCI version {version}"));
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
    read_directory_for(bytes, header, bytes.len() as u64)
}

fn read_directory_for(
    bytes: &[u8],
    header: &Header,
    file_len: u64,
) -> std::result::Result<BTreeMap<u32, RawSection>, String> {
    let mut map = BTreeMap::new();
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
        let identity_section =
            header.version >= IDENTITY_FORMAT_VERSION && tag == SEC_REFERENCE_DICTIONARY;
        let provenance_section =
            header.version >= PROVENANCE_FORMAT_VERSION && tag == SEC_BUILD_PROVENANCE;
        let order_section = header.version >= ORDERED_FORMAT_VERSION && tag == SEC_REFERENCE_ORDER;
        let topology_section =
            header.version >= TOPOLOGY_FORMAT_VERSION && tag == SEC_REFERENCE_TOPOLOGY;
        if !BASE_TAGS.contains(&tag)
            && !identity_section
            && !provenance_section
            && !order_section
            && !topology_section
        {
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
        if offset < HEADER_SIZE + u64::from(header.section_count) * DIRECTORY_ENTRY_SIZE
            || offset > file_len
            || length > file_len - offset
        {
            let end = offset.saturating_add(length);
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
    if header.version == IDENTITY_FORMAT_VERSION && !map.contains_key(&SEC_REFERENCE_DICTIONARY) {
        return Err("KCI v2 requires a reference dictionary section".into());
    }
    if header.version >= PROVENANCE_FORMAT_VERSION && !map.contains_key(&SEC_BUILD_PROVENANCE) {
        return Err(format!(
            "KCI v{} requires a build provenance section",
            header.version
        ));
    }
    if header.version == ORDERED_FORMAT_VERSION
        && (!map.contains_key(&SEC_REFERENCE_ORDER) || !map.contains_key(&SEC_REFERENCE_DICTIONARY))
    {
        return Err("KCI v4 requires a reference dictionary and source FASTA order".into());
    }
    if header.version == TOPOLOGY_FORMAT_VERSION && !map.contains_key(&SEC_REFERENCE_TOPOLOGY) {
        return Err("KCI v5 requires a reference topology section".into());
    }
    let mut ranges: Vec<_> = map
        .values()
        .map(|sec| (sec.offset, sec.offset + sec.length))
        .collect();
    ranges.sort_unstable();
    if ranges.windows(2).any(|pair| pair[0].1 > pair[1].0) {
        return Err("overlapping section payloads".into());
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
    let mut hash = FNV_OFFSET;
    for (&tag, section) in sections {
        fingerprint_section_header(&mut hash, tag, section.length);
        let payload = section_payload(bytes, section).unwrap_or_default();
        update_fingerprint(&mut hash, payload);
    }
    hash
}

fn fingerprint_section_header(hash: &mut u64, tag: u32, length: u64) {
    update_fingerprint(hash, &tag.to_le_bytes());
    update_fingerprint(hash, &length.to_le_bytes());
}

/// Decodes every required section into owned content and cross-checks it.
fn decode_content(
    bytes: &[u8],
    sections: &BTreeMap<u32, RawSection>,
    budget: &mut DecodeBudget,
) -> std::result::Result<Content, String> {
    let mut content = Content::default();
    for tag in BASE_TAGS.into_iter().chain(
        [
            SEC_REFERENCE_DICTIONARY,
            SEC_BUILD_PROVENANCE,
            SEC_REFERENCE_ORDER,
            SEC_REFERENCE_TOPOLOGY,
        ]
        .into_iter()
        .filter(|tag| sections.contains_key(tag)),
    ) {
        let section = sections
            .get(&tag)
            .ok_or_else(|| format!("missing required section {} (tag {tag})", section_name(tag)))?;
        let payload = section_payload(bytes, section)
            .ok_or_else(|| format!("section {} is out of bounds", section_name(tag)))?;
        decode_into(
            tag,
            Reader::new(payload, section.length).with_budget(budget),
            &mut content,
            DecodeFor::Count,
        )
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
    build_with_provenance(records, params, None, None)
}

fn build_with_provenance(
    records: &[FeatureRecord],
    params: &BuildParams,
    dictionary: Option<ReferenceDictionary>,
    provenance: Option<BuildProvenance>,
) -> Result<Vec<u8>> {
    let mut bytes = Cursor::new(Vec::new());
    write_index_to(
        &mut bytes,
        records,
        params,
        dictionary,
        provenance,
        None,
        ReferenceTopologies::new(),
    )?;
    Ok(bytes.into_inner())
}

/// A compact permutation over existing coordinates for the legacy global
/// feature unions. Counting builds its separate per-contig unions from the
/// original interval section.
struct LegacyFeatureSets<'a> {
    entries: &'a IndexEntries,
    by_feature: Vec<usize>,
    counts: Vec<u64>,
    length: u64,
}

impl<'a> LegacyFeatureSets<'a> {
    fn new(index: &'a IndexData) -> Result<Self> {
        let entries = &index.entries;
        let mut by_feature: Vec<_> = (0..entries.starts.len()).collect();
        by_feature.sort_unstable_by_key(|&i| (entries.fids[i], entries.starts[i], entries.ends[i]));
        let mut sets = Self {
            entries,
            by_feature,
            counts: vec![0; index.feature_ids.len()],
            length: 0,
        };
        for group in sets
            .by_feature
            .chunk_by(|&a, &b| entries.fids[a] == entries.fids[b])
        {
            sets.counts[entries.fids[group[0]] as usize] =
                merged_entry_spans(entries, group).count() as u64;
        }
        sets.length = sets
            .counts
            .iter()
            .try_fold(4u64, |total, &count| {
                total
                    .checked_add(8)?
                    .checked_add(count.checked_mul(SEGMENT_STRIDE)?)
            })
            .ok_or_else(|| Error::Unsupported("KCI feature_sets exceeds 64-bit length".into()))?;
        Ok(sets)
    }

    fn write(&self, out: &mut impl Write) -> Result<()> {
        let count = u32::try_from(self.counts.len())
            .map_err(|_| Error::Unsupported("too many KCI features".into()))?;
        push_u32(out, count)?;
        let mut groups = self
            .by_feature
            .chunk_by(|&a, &b| self.entries.fids[a] == self.entries.fids[b]);
        for &count in &self.counts {
            push_u64(out, count)?;
            if count == 0 {
                continue;
            }
            let group = groups.next().expect("positive count has an entry group");
            for span in merged_entry_spans(self.entries, group) {
                push_u64(out, span.start)?;
                push_u64(out, span.end)?;
            }
        }
        Ok(())
    }
}

fn merged_entry_spans<'a>(
    entries: &'a IndexEntries,
    indexes: &'a [usize],
) -> impl Iterator<Item = Interval> + 'a {
    let mut spans = indexes
        .iter()
        .map(|&i| Interval {
            start: entries.starts[i],
            end: entries.ends[i],
        })
        .peekable();
    std::iter::from_fn(move || {
        let mut span = spans.next()?;
        while let Some(next) = spans.next_if(|next| next.start <= span.end) {
            span.end = span.end.max(next.end);
        }
        Some(span)
    })
}

/// Estimates encoded section lengths without retaining another copy.
#[derive(Default)]
struct CountBytes(u64);

impl Write for CountBytes {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0 = self
            .0
            .checked_add(bytes.len() as u64)
            .ok_or_else(|| io::Error::other("KCI section exceeds 64-bit length"))?;
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

struct CheckedWrite<'a, W> {
    inner: &'a mut W,
    crc: crc32fast::Hasher,
    fingerprint: &'a mut u64,
}

impl<W: Write> Write for CheckedWrite<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(bytes)?;
        self.crc.update(&bytes[..written]);
        update_fingerprint(self.fingerprint, &bytes[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

fn write_index_to(
    out: &mut (impl Write + Seek),
    records: &[FeatureRecord],
    params: &BuildParams,
    dictionary: Option<ReferenceDictionary>,
    provenance: Option<BuildProvenance>,
    reference_order: Option<Vec<String>>,
    topologies: ReferenceTopologies,
) -> Result<()> {
    if params.bin_size == 0 {
        return Err(Error::Config("KCI bin_size must be positive".to_string()));
    }
    let mut content = derive_content(records, params)?;
    content.provenance = provenance;
    content.dictionary = dictionary;
    content.reference_order = reference_order;
    content.topologies = topologies;
    let mut tags = BASE_TAGS.to_vec();
    let mut version = FORMAT_VERSION;
    if content.dictionary.is_some() {
        tags.push(SEC_REFERENCE_DICTIONARY);
        version = IDENTITY_FORMAT_VERSION;
    }
    if content.provenance.is_some() {
        tags.push(SEC_BUILD_PROVENANCE);
        version = PROVENANCE_FORMAT_VERSION;
    }
    if content.reference_order.is_some() {
        if content.provenance.is_none() || content.dictionary.is_none() {
            return Err(Error::Config(
                "KCI reference order requires provenance and a sequence dictionary".into(),
            ));
        }
        tags.push(SEC_REFERENCE_ORDER);
        version = ORDERED_FORMAT_VERSION;
    }

    if !content.topologies.is_empty() {
        if content.provenance.is_none() {
            return Err(Error::Config(
                "KCI topology requires build provenance".into(),
            ));
        }
        tags.push(SEC_REFERENCE_TOPOLOGY);
        version = TOPOLOGY_FORMAT_VERSION;
    }
    if content.dictionary.is_some() || !content.topologies.is_empty() {
        validate_content(&content).map_err(Error::Format)?;
    }

    let mut fingerprint = FNV_OFFSET;
    let params_fingerprint = params.fingerprint(content.provenance.as_ref())?;
    let mut directory = Vec::with_capacity(tags.len() * DIRECTORY_ENTRY_SIZE as usize);
    let mut offset = HEADER_SIZE + tags.len() as u64 * DIRECTORY_ENTRY_SIZE;
    let header_bytes = vec![0; offset as usize];
    out.write_all(&header_bytes)?;
    for &tag in &tags {
        // This extra ordering is only needed while writing the legacy unions.
        let feature_sets = (tag == SEC_FEATURE_SETS)
            .then(|| LegacyFeatureSets::new(&content.index))
            .transpose()?;
        let length = if let Some(sets) = &feature_sets {
            sets.length
        } else {
            let mut size = CountBytes::default();
            encode_payload(tag, &content, &mut size)?;
            size.0
        };
        fingerprint_section_header(&mut fingerprint, tag, length);
        let mut writer = CheckedWrite {
            inner: out,
            crc: crc32fast::Hasher::new(),
            fingerprint: &mut fingerprint,
        };
        if let Some(sets) = feature_sets {
            sets.write(&mut writer)?;
        } else {
            encode_payload(tag, &content, &mut writer)?;
        }

        push_u32(&mut directory, tag)?;
        push_u32(&mut directory, 0)?;
        push_u64(&mut directory, offset)?;
        push_u64(&mut directory, length)?;
        push_u32(&mut directory, writer.crc.finalize())?;
        push_u32(&mut directory, 0)?;
        let padding = (8 - length % 8) % 8;
        out.write_all(&[0; 8][..padding as usize])?;
        offset += length + padding;
    }

    out.seek(SeekFrom::Start(0))?;
    out.write_all(&MAGIC)?;
    push_u32(out, version)?;
    push_u32(out, ENDIAN_MARK)?;
    push_u64(out, 0)?;
    push_u64(out, fingerprint)?;
    push_u64(out, params_fingerprint)?;
    push_u32(out, tags.len() as u32)?;
    out.write_all(&directory)?;
    Ok(())
}

/// Builds the index and writes it to `path` atomically via
/// [`crate::output::atomic_write`]: a failed run leaves no complete-looking
/// output behind.
pub fn write_index(path: &Path, records: &[FeatureRecord], params: &BuildParams) -> Result<()> {
    write_index_with_provenance(
        path,
        records,
        params,
        None,
        None,
        None,
        ReferenceTopologies::new(),
    )
}

pub(crate) fn write_index_with_provenance(
    path: &Path,
    records: &[FeatureRecord],
    params: &BuildParams,
    dictionary: Option<ReferenceDictionary>,
    provenance: Option<BuildProvenance>,
    reference_order: Option<Vec<String>>,
    topologies: ReferenceTopologies,
) -> Result<()> {
    crate::output::atomic_write_file(path, |buffer| {
        write_index_to(
            buffer,
            records,
            params,
            dictionary,
            provenance,
            reference_order,
            topologies,
        )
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
    pub(crate) load_phases: Option<KciLoadPhases>,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct KciLoadPhases {
    pub(crate) read_decode_and_checksums: Duration,
    pub(crate) structural_validation: Duration,
}

/// Parses and fully validates a KCI byte stream.
///
/// Every offset, length, alignment, CRC and both fingerprints are checked;
/// any mismatch is [`Error::Corrupt`]. The parser never panics and never
/// uses `unsafe` or borrowed casts on untrusted bytes.
pub fn load(bytes: &[u8]) -> Result<KciIndex> {
    load_with_budget(bytes, u64::MAX).map(|(index, _)| index)
}

/// Parses a KCI byte stream with a decoded table budget.
pub fn load_with_budget(
    bytes: &[u8],
    decoded_limit_bytes: u64,
) -> Result<(KciIndex, KciLoadMemory)> {
    let mut budget = DecodeBudget::new(decoded_limit_bytes);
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
        let content = decode_content(bytes, &sections, &mut budget)?;
        checked_index(header, content, content_fingerprint_from(bytes, &sections))
    })();
    if let Some(error) = budget.memory_error() {
        return Err(error);
    }
    Ok((checked.map_err(Error::Corrupt)?, budget.report()))
}

fn checked_index(
    header: Header,
    content: Content,
    actual_content: u64,
) -> std::result::Result<KciIndex, String> {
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
        content.provenance.as_ref(),
    )
    .map_err(|error| error.to_string())?;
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
        load_phases: None,
    })
}

struct CheckedRead<'a, R> {
    inner: &'a mut R,
    crc: crc32fast::Hasher,
    fingerprint: &'a mut u64,
}

impl<R: Read> Read for CheckedRead<'_, R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let read = self.inner.read(bytes)?;
        self.crc.update(&bytes[..read]);
        update_fingerprint(self.fingerprint, &bytes[..read]);
        Ok(read)
    }
}

type SectionDirectory = BTreeMap<u32, RawSection>;

fn read_stream_directory(
    source: &mut impl Read,
    size: u64,
) -> Result<(Header, std::result::Result<SectionDirectory, String>)> {
    let mut header_bytes = vec![0; HEADER_SIZE as usize];
    source.read_exact(&mut header_bytes)?;
    let sections = read_u32_at(&header_bytes, 36);
    if sections > MAX_SECTIONS {
        return Err(Error::Corrupt(format!(
            "oversized section_count {sections}"
        )));
    }
    header_bytes.resize(
        (HEADER_SIZE + u64::from(sections) * DIRECTORY_ENTRY_SIZE) as usize,
        0,
    );
    source.read_exact(&mut header_bytes[HEADER_SIZE as usize..])?;
    let header = read_header(&header_bytes).map_err(Error::Corrupt)?;
    let sections = read_directory_for(&header_bytes, &header, size);
    Ok((header, sections))
}

fn open_index(path: &Path) -> Result<(File, u64)> {
    let file = File::open(path)?;
    let size = file.metadata()?.len();
    Ok((file, size))
}

fn read_buffer_size(buffer_bytes: usize) -> usize {
    buffer_bytes.clamp(1, 64 * 1024)
}

/// Estimated heap storage for the decoded KCI tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KciLoadMemory {
    /// Bytes charged for decoded tables, including estimated map storage.
    pub decoded_bytes: u64,
    /// Configured maximum for those tables.
    pub limit_bytes: u64,
}

/// Loads a KCI without materializing the file bytes. The buffer size is
/// independent of the decoded table memory. See [`load_file_with_budget`]
/// to bound both.
pub fn load_file(path: &Path, buffer_bytes: usize) -> Result<KciIndex> {
    load_file_with_budget(path, buffer_bytes, u64::MAX).map(|(index, _)| index)
}

/// Loads a KCI with an independent decoded table budget.
///
/// The estimate charges strings, array payload and estimated map storage
/// before allocating them. It excludes allocator and I/O overhead.
pub fn load_file_with_budget(
    path: &Path,
    buffer_bytes: usize,
    decoded_limit_bytes: u64,
) -> Result<(KciIndex, KciLoadMemory)> {
    let (file, size) = open_index(path)?;
    let mut budget = DecodeBudget::new(decoded_limit_bytes);
    let index = load_buffered(file, size, buffer_bytes, &mut budget)?;
    Ok((index, budget.report()))
}

fn load_buffered(
    mut file: File,
    size: u64,
    buffer_bytes: usize,
    budget: &mut DecodeBudget,
) -> Result<KciIndex> {
    let reading = Instant::now();
    let (header, sections) = read_stream_directory(&mut file, size)?;
    let sections = sections.map_err(Error::Corrupt)?;
    let mut content = Content::default();
    let mut fingerprint = FNV_OFFSET;
    for tag in BASE_TAGS {
        if !sections.contains_key(&tag) {
            return Err(Error::Corrupt(format!(
                "missing required section {}",
                section_name(tag)
            )));
        }
    }
    for (&tag, section) in &sections {
        file.seek(SeekFrom::Start(section.offset))?;
        fingerprint_section_header(&mut fingerprint, tag, section.length);
        let mut section_bytes = (&mut file).take(section.length);
        // Hash the same bytes the parser sees, in chunks instead of one
        // checksum update for every decoded number.
        let mut input = BufReader::with_capacity(
            read_buffer_size(buffer_bytes),
            CheckedRead {
                inner: &mut section_bytes,
                crc: crc32fast::Hasher::new(),
                fingerprint: &mut fingerprint,
            },
        );
        let decoded = decode_into(
            tag,
            Reader::new(&mut input, section.length).with_budget(budget),
            &mut content,
            DecodeFor::Count,
        );
        if let Some(error) = budget.memory_error() {
            return Err(error);
        }
        decoded
            .map_err(|error| Error::Corrupt(format!("section {}: {error}", section_name(tag))))?;
        let checked = input.into_inner();
        if checked.inner.limit() != 0 || checked.crc.finalize() != section.crc32 {
            return Err(Error::Corrupt(format!(
                "section {}: CRC mismatch",
                section_name(tag)
            )));
        }
    }
    let validation = Instant::now();
    validate_content(&content).map_err(Error::Corrupt)?;
    let mut index = checked_index(header, content, fingerprint).map_err(Error::Corrupt)?;
    index.load_phases = Some(KciLoadPhases {
        read_decode_and_checksums: validation.duration_since(reading),
        structural_validation: validation.elapsed(),
    });
    Ok(index)
}

/// Loads a KCI using a read-only mapping when the OS can prove the backing
/// file immutable. Regular mutable files and platforms without that proof
/// use the bounded buffered parser. Both routes return an owned index.
#[cfg(feature = "mmap")]
pub fn load_mmap(path: &Path) -> Result<KciIndex> {
    load_mmap_with_budget(path, u64::MAX).map(|(index, _)| index)
}

/// Applies the same decoded table budget to mapping and buffered fallback.
#[cfg(feature = "mmap")]
pub fn load_mmap_with_budget(
    path: &Path,
    decoded_limit_bytes: u64,
) -> Result<(KciIndex, KciLoadMemory)> {
    let (file, size) = open_index(path)?;
    match memmap2::Mmap::map_if_safe(&file) {
        Ok(mapping) => load_with_budget(&mapping, decoded_limit_bytes),
        Err(error) if error.not_supported() || error.not_safe() => {
            let mut budget = DecodeBudget::new(decoded_limit_bytes);
            let index = load_buffered(file, size, 64 * 1024, &mut budget)?;
            Ok((index, budget.report()))
        }
        Err(error) => Err(io::Error::from(error).into()),
    }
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

struct ValidationScan {
    report: KciValidationReport,
    crc_status: BTreeMap<u32, bool>,
    ordered_dictionary: bool,
    provenance: Option<BuildProvenance>,
}

impl ValidationScan {
    fn new(header: &Header) -> Self {
        Self {
            report: KciValidationReport {
                version: header.version,
                section_count: header.section_count,
                all_crc_ok: true,
                fingerprints_match: true,
                n_features: 0,
                n_chromosomes: 0,
                issues: Vec::new(),
            },
            crc_status: BTreeMap::new(),
            ordered_dictionary: false,
            provenance: None,
        }
    }

    fn unreadable_directory(header: &Header, issue: String) -> Self {
        let mut scan = Self::new(header);
        scan.report.all_crc_ok = false;
        scan.report.fingerprints_match = false;
        scan.report.issues.push(issue);
        scan
    }
}

/// Independent buffered section cursors share one seekable input.
struct SectionStream<'a, S> {
    source: &'a RefCell<S>,
    position: u64,
    end: u64,
}

impl<S: Read + Seek> Read for SectionStream<'_, S> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let mut source = self.source.borrow_mut();
        source.seek(SeekFrom::Start(self.position))?;
        let width = (self.end - self.position).min(bytes.len() as u64) as usize;
        let count = source.read(&mut bytes[..width])?;
        self.position += count as u64;
        Ok(count)
    }
}

fn section_reader<'a, S: Read + Seek>(
    source: &'a RefCell<S>,
    section: &RawSection,
    skip: u64,
    capacity: usize,
) -> Reader<'a, BufReader<SectionStream<'a, S>>> {
    Reader::new(
        BufReader::with_capacity(
            capacity,
            SectionStream {
                source,
                position: section.offset + skip,
                end: section.offset + section.length,
            },
        ),
        section.length - skip,
    )
}

fn scan_query_tables<S: Read + Seek>(
    source: S,
    sections: &SectionDirectory,
    buffer_bytes: usize,
    content: &mut Content,
) -> std::result::Result<(), String> {
    let source = RefCell::new(source);
    let capacity = (read_buffer_size(buffer_bytes) / 3).max(1);
    let interval_section = &sections[&SEC_INTERVALS];
    let mut intervals = section_reader(&source, interval_section, 0, capacity);
    let total = intervals.bounded_count64(INTERVAL_STRIDE)?;
    if intervals.remaining() != total * INTERVAL_STRIDE {
        return Err("trailing interval section payload bytes".into());
    }
    let mut prefixes = section_reader(&source, &sections[&SEC_CHR_INDEX], 0, capacity);
    let mut bins = section_reader(&source, &sections[&SEC_BINS], 0, capacity);
    content.bin_size = bins.u32()?;
    let prefix_chromosomes = prefixes.bounded_count(16)?;
    let bin_chromosomes = bins.bounded_count(8)?;
    if prefix_chromosomes != content.index.chromosomes.len()
        || bin_chromosomes != prefix_chromosomes
    {
        return Err("chromosome-indexed sections disagree on chromosome count".into());
    }
    validate_metadata(content)?;
    let mut next_interval = 0;
    for chr in &content.index.chromosomes {
        let mut check = ChromosomeCheck::new(
            chr,
            content.feature_id_count,
            chromosome_length(content, chr)?,
        );
        let first = prefixes.u64()?;
        let count = prefixes.bounded_count64(8)?;
        let end = checked_entry_range(chr, first, count, next_interval, total)?;
        let bin_count = bins.bounded_count64(8)?;
        check.bin_count(bin_count, count)?;
        let mut bin = 0;
        let mut previous_bin = 0;
        let mut pending = (bin_count != 0).then(|| bins.u64()).transpose()?;
        for k in first..end {
            let entry = (intervals.u64()?, intervals.u64()?, intervals.u32()?);
            let previous_start = check.previous_entry.map(|value| value.0);
            while pending == Some(k - first) {
                check.bin_bounds(bin, content.bin_size, previous_start, Some(entry.0))?;
                previous_bin = k - first;
                bin += 1;
                pending = (bin < bin_count).then(|| bins.u64()).transpose()?;
                if let Some(offset) = pending {
                    check.bin_offset(bin, offset, previous_bin, count)?;
                }
            }
            check.interval(k, entry, prefixes.u64()?)?;
        }
        while let Some(offset) = pending {
            check.bin_offset(bin, offset, previous_bin, count)?;
            if offset != count {
                return Err(format!(
                    "chromosome {chr}: incorrect first-entry offset in bin {bin}"
                ));
            }
            check.bin_bounds(
                bin,
                content.bin_size,
                check.previous_entry.map(|value| value.0),
                None,
            )?;
            previous_bin = offset;
            bin += 1;
            pending = (bin < bin_count).then(|| bins.u64()).transpose()?;
        }
        next_interval = end;
    }
    check_partition_end(next_interval, total)?;
    if prefixes.remaining() != 0 || bins.remaining() != 0 {
        return Err("trailing chromosome index or bin section data".into());
    }
    Ok(())
}

fn scan_index(
    mut source: impl Read + Seek,
    header: &Header,
    sections: &SectionDirectory,
    buffer_bytes: usize,
    decoded_limit_bytes: u64,
) -> Result<ValidationScan> {
    let mut budget = DecodeBudget::new(decoded_limit_bytes);
    let mut scan = ValidationScan::new(header);
    let mut content = Content::default();
    let mut fingerprint = FNV_OFFSET;
    let mut decode_error = BASE_TAGS
        .iter()
        .find(|tag| !sections.contains_key(tag))
        .map(|tag| format!("missing required section {}", section_name(*tag)));
    for (&tag, section) in sections {
        source.seek(SeekFrom::Start(section.offset))?;
        fingerprint_section_header(&mut fingerprint, tag, section.length);
        let mut limit = source.by_ref().take(section.length);
        let mut input = BufReader::with_capacity(
            read_buffer_size(buffer_bytes),
            CheckedRead {
                inner: &mut limit,
                crc: crc32fast::Hasher::new(),
                fingerprint: &mut fingerprint,
            },
        );
        if decode_error.is_none() && !matches!(tag, SEC_INTERVALS | SEC_CHR_INDEX | SEC_BINS) {
            decode_error = decode_into(
                tag,
                Reader::new(&mut input, section.length).with_budget(&mut budget),
                &mut content,
                DecodeFor::Validate,
            )
            .err()
            .map(|issue| format!("section {}: {issue}", section_name(tag)));
        }
        // Continue checking all CRCs even if the structural decoder stopped.
        io::copy(&mut input, &mut io::sink())?;
        let checked = input.into_inner();
        let crc_ok = checked.inner.limit() == 0 && checked.crc.finalize() == section.crc32;
        scan.crc_status.insert(tag, crc_ok);
        if !crc_ok {
            scan.report.all_crc_ok = false;
            scan.report
                .issues
                .push(format!("section {}: CRC mismatch", section_name(tag)));
        }
    }
    if let Some(error) = budget.memory_error() {
        return Err(error);
    }
    if let Some(issue) = decode_error
        .or_else(|| scan_query_tables(source, sections, buffer_bytes, &mut content).err())
    {
        scan.report.fingerprints_match = false;
        scan.report.issues.push(issue);
        return Ok(scan);
    }
    scan.report.n_features = content.feature_id_count;
    scan.report.n_chromosomes = content.index.chromosomes.len();
    if fingerprint != header.content_fingerprint {
        scan.report.fingerprints_match = false;
        scan.report
            .issues
            .push("content fingerprint mismatch".into());
    }
    let params = params_fingerprint_of(
        &content.param_feature_type,
        &content.param_group_by,
        &content.param_format,
        content.bin_size,
        content.provenance.as_ref(),
    );
    if !params.is_ok_and(|hash| hash == header.params_fingerprint) {
        scan.report.fingerprints_match = false;
        scan.report
            .issues
            .push("params fingerprint mismatch".into());
    }
    scan.provenance = content.provenance;
    scan.ordered_dictionary = content.reference_order.is_some();
    Ok(scan)
}

/// Validate a KCI byte stream and report its structural and checksum issues.
pub fn validate(bytes: &[u8]) -> Result<KciValidationReport> {
    let header = read_header(bytes).map_err(Error::Corrupt)?;
    let scan = match read_directory(bytes, &header) {
        Ok(sections) => scan_index(Cursor::new(bytes), &header, &sections, 64 * 1024, u64::MAX)?,
        Err(issue) => ValidationScan::unreadable_directory(&header, issue),
    };
    Ok(scan.report)
}

/// Validate a KCI file with a bounded input buffer.
pub fn validate_file(path: &Path, buffer_bytes: usize) -> Result<KciValidationReport> {
    validate_file_with_budget(path, buffer_bytes, u64::MAX)
}

/// Validate a file with a budget for decoded metadata. Query tables are streamed.
pub fn validate_file_with_budget(
    path: &Path,
    buffer_bytes: usize,
    decoded_limit_bytes: u64,
) -> Result<KciValidationReport> {
    let (mut source, size) = open_index(path)?;
    let (header, sections) = read_stream_directory(&mut source, size)?;
    let scan = match sections {
        Ok(sections) => scan_index(
            source,
            &header,
            &sections,
            buffer_bytes,
            decoded_limit_bytes,
        )?,
        Err(issue) => ValidationScan::unreadable_directory(&header, issue),
    };
    Ok(scan.report)
}

fn describe_index(
    header: &Header,
    sections: std::result::Result<&SectionDirectory, &String>,
    scan: Option<ValidationScan>,
) -> String {
    let mut out = format!(
        "KCI index: version {}, {} sections, flags 0x{:X}\ncontent fingerprint 0x{:016X}\nparams fingerprint 0x{:016X}\n",
        header.version,
        header.section_count,
        header.flags,
        header.content_fingerprint,
        header.params_fingerprint
    );
    match sections {
        Ok(sections) => {
            out.push_str(&format!("sections ({}):\n", sections.len()));
            for (&tag, section) in sections {
                let status = match scan.as_ref().and_then(|scan| scan.crc_status.get(&tag)) {
                    Some(true) => "ok",
                    Some(false) => "FAILED",
                    None => "not checked",
                };
                out.push_str(&format!(
                    "  {:12} offset {:>8} length {:>8} crc {}\n",
                    section_name(tag),
                    section.offset,
                    section.length,
                    status
                ));
            }
        }
        Err(issue) => out.push_str(&format!("directory unreadable: {issue}\n")),
    }
    match scan {
        Some(scan) if scan.report.issues.is_empty() => {
            out.push_str("validation: ok\n");
            if scan.ordered_dictionary {
                out.push_str("source FASTA order available\n");
            }
            if let Some(provenance) = scan.provenance {
                out.push_str(&format!("build provenance {}\n", provenance.json()));
            } else {
                out.push_str("build provenance unavailable\n");
            }
        }
        Some(scan) => {
            out.push_str(&format!(
                "validation: {} issue(s)\n",
                scan.report.issues.len()
            ));
            for issue in &scan.report.issues {
                out.push_str(&format!("  - {issue}\n"));
            }
        }
        None => out.push_str("validation: not run (header only)\n"),
    }
    out
}

/// Summarize a KCI byte stream, including its validation results.
pub fn inspect(bytes: &[u8]) -> Result<String> {
    let header = read_header(bytes).map_err(Error::Corrupt)?;
    let sections = read_directory(bytes, &header);
    let scan = match &sections {
        Ok(sections) => scan_index(Cursor::new(bytes), &header, sections, 64 * 1024, u64::MAX)?,
        Err(issue) => ValidationScan::unreadable_directory(&header, issue.clone()),
    };
    Ok(describe_index(&header, sections.as_ref(), Some(scan)))
}

/// Summarize a file without retaining the serialized bytes. For selective
/// inspection, `header_only` reads just the header and directory.
pub fn inspect_file(path: &Path, buffer_bytes: usize, header_only: bool) -> Result<String> {
    inspect_file_with_budget(path, buffer_bytes, header_only, u64::MAX)
}

/// Summarize a file with a budget for decoded metadata during validation.
pub fn inspect_file_with_budget(
    path: &Path,
    buffer_bytes: usize,
    header_only: bool,
    decoded_limit_bytes: u64,
) -> Result<String> {
    let (mut source, size) = open_index(path)?;
    let (header, sections) = read_stream_directory(&mut source, size)?;
    let scan = match &sections {
        Ok(sections) if !header_only => Some(scan_index(
            source,
            &header,
            sections,
            buffer_bytes,
            decoded_limit_bytes,
        )?),
        Ok(_) => None,
        Err(issue) => Some(ValidationScan::unreadable_directory(&header, issue.clone())),
    };
    Ok(describe_index(&header, sections.as_ref(), scan))
}

impl KciIndex {
    /// Creates a queryable index from the validated normalized contents.
    pub fn to_feature_index(&self) -> Result<FeatureIndex> {
        Ok(FeatureIndex::from_normalized(self.content.index.clone())
            .with_bins(self.content.bin_size, self.content.bins.clone()))
    }

    pub(crate) fn provenance(&self) -> Option<&BuildProvenance> {
        self.content.provenance.as_ref()
    }

    /// Transfers the query arrays and their source sequence dictionary.
    pub(crate) fn into_counting_parts(
        self,
    ) -> (
        FeatureIndex,
        Option<ReferenceDictionary>,
        Option<Vec<String>>,
        ReferenceTopologies,
    ) {
        (
            FeatureIndex::from_normalized(self.content.index)
                .with_bins(self.content.bin_size, self.content.bins),
            self.content.dictionary,
            self.content.reference_order,
            self.content.topologies,
        )
    }

    /// Estimate the extra query data built after decoding the KCI tables.
    /// There can be at most one group per interval. A vector can grow to
    /// four slots per interval.
    pub(crate) fn ensure_counting_budget(&self, memory: KciLoadMemory) -> Result<u64> {
        let entries = self.content.index.entries.starts.len() as u64;
        let unions = entries.saturating_mul(
            4 * size_of::<Interval>() as u64 + map_entry_bytes::<(u32, u32), Vec<Interval>>(),
        );
        let lengths = (self.n_features() as u64).saturating_mul(size_of::<u64>() as u64);
        let query_tree = crate::index::query_tree_bytes(&self.content.index.entries.chr_index);
        let required_bytes = memory
            .decoded_bytes
            .saturating_add(unions)
            .saturating_add(lengths)
            .saturating_add(query_tree);
        if required_bytes > memory.limit_bytes {
            return Err(Error::KciMemoryLimit {
                required_bytes,
                limit_bytes: memory.limit_bytes,
            });
        }
        Ok(required_bytes)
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
        self.content.index.feature_ids.len()
    }

    /// Number of interned chromosomes.
    pub fn n_chromosomes(&self) -> usize {
        self.content.index.chromosomes.len()
    }

    /// The verified content fingerprint.
    pub fn content_fingerprint(&self) -> u64 {
        self.content_fingerprint
    }

    /// The verified build-parameters fingerprint.
    pub fn params_fingerprint(&self) -> u64 {
        self.params_fingerprint
    }

    /// The stored build `group_by` attribute (authoritative for
    /// `count --index --group-by` cross-checks).
    pub fn group_by(&self) -> &str {
        &self.content.param_group_by
    }

    /// The stored build `feature_type` filter (authoritative for
    /// `count --index --feature-type` cross-checks).
    pub fn feature_type(&self) -> &str {
        &self.content.param_feature_type
    }

    /// The stored build annotation-format name (authoritative for
    /// `count --index --format` cross-checks).
    pub fn format(&self) -> &str {
        &self.content.param_format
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
    fn binned_queries_match_direct_queries_at_bin_boundaries() {
        let records = vec![
            record("A", "chr1", vec![iv(1, 250)], Strand::Unknown),
            record(
                "B",
                "chr1",
                vec![iv(99, 110), iv(400, 500)],
                Strand::Unknown,
            ),
            record("C", "chr1", vec![iv(600, 700)], Strand::Unknown),
        ];
        let params = BuildParams {
            bin_size: 100,
            ..BuildParams::default()
        };
        let direct = FeatureIndex::build(&records).expect("index");
        let kci = load(&build(&records, &params).expect("serialize")).expect("load");
        let binned = kci.to_feature_index().expect("index");
        for start in [0, 98, 99, 100, 249, 250, 399, 400, 600, 699, 700, 900] {
            for width in [1, 10, 200, 1000] {
                assert_eq!(
                    binned.query(0, &iv(start, start + width)),
                    direct.query(0, &iv(start, start + width))
                );
            }
        }
    }

    #[test]
    fn binned_query_tree_and_budget_cover_long_interval() {
        let mut records = vec![record("long", "chr1", vec![iv(0, 20_000)], Strand::Unknown)];
        for i in 1..1000 {
            records.push(record(
                &format!("short{i}"),
                "chr1",
                vec![iv(i * 10, i * 10 + 2)],
                Strand::Unknown,
            ));
        }
        let bytes = build(&records, &params()).unwrap();
        let (kci, memory) = load_with_budget(&bytes, u64::MAX).unwrap();
        let required = kci.ensure_counting_budget(memory).unwrap();
        assert!(
            kci.ensure_counting_budget(KciLoadMemory {
                decoded_bytes: memory.decoded_bytes,
                limit_bytes: required - 1
            })
            .is_err()
        );
        let direct = FeatureIndex::build(&records).unwrap();
        let binned = kci.to_feature_index().unwrap();
        for start in [0, 639, 640, 4999, 9990, 15_000, 21_000] {
            assert_eq!(
                binned.query(0, &iv(start, start + 2)),
                direct.query(0, &iv(start, start + 2))
            );
        }
    }

    #[test]
    fn fnv1a_known_vectors() {
        let mut hash = FingerprintWriter(FNV_OFFSET);
        hash.write_all(b"").unwrap();
        assert_eq!(hash.0, 0xcbf2_9ce4_8422_2325);
        hash.write_all(b"a").unwrap();
        assert_eq!(hash.0, 0xaf63_dc4c_8601_ec8c);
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
    fn versions_keep_reference_identity_separate_from_interval_content() {
        let records = sample_records();
        let v1 = build(&records, &params()).unwrap();
        assert_eq!(read_u32_at(&v1, 4), FORMAT_VERSION);
        assert!(load(&v1).unwrap().into_counting_parts().1.is_none());
        let options = BuildParams {
            format: "kref".into(),
            ..params()
        };
        let build_kref = |md5: &str| {
            let entries = [
                (
                    "chr1".into(),
                    SequenceIdentity {
                        length: Some(1000),
                        md5: Some(md5.into()),
                        circular: None,
                    },
                ),
                ("chr2".into(), SequenceIdentity::default()),
            ];
            build_with_provenance(
                &records,
                &options,
                Some(ReferenceDictionary::from(entries)),
                None,
            )
            .unwrap()
        };
        let v2 = build_kref("00000000000000000000000000000000");
        assert_eq!(read_u32_at(&v2, 4), IDENTITY_FORMAT_VERSION);
        assert!(validate(&v2).unwrap().issues.is_empty());
        let index = load(&v2).unwrap();
        let different = load(&build_kref("11111111111111111111111111111111")).unwrap();
        assert_ne!(index.content_fingerprint(), different.content_fingerprint());
        let (index, dictionary, reference_order, _) = index.into_counting_parts();
        assert!(reference_order.is_none());
        let dictionary = dictionary.unwrap();
        assert_eq!(
            dictionary["chr1"].md5.as_deref(),
            Some("00000000000000000000000000000000")
        );
        assert_eq!(dictionary["chr1"].length, Some(1000));
        assert!(dictionary["chr2"].length.is_none());
        assert!(dictionary["chr2"].md5.is_none());
        assert_eq!(index.feature_ids, ["G1", "G2", "G3"]);
        let mut wrong_version = v1;
        wrong_version[4..8].copy_from_slice(&IDENTITY_FORMAT_VERSION.to_le_bytes());
        expect_corrupt(wrong_version);

        let mut damaged = v2;
        let directory_offset = (HEADER_SIZE + 7 * DIRECTORY_ENTRY_SIZE) as usize;
        let offset = read_u64_at(&damaged, directory_offset + 8) as usize;
        damaged[offset + 4] ^= 1;
        expect_corrupt(damaged);
    }

    #[test]
    fn reference_order_is_optional_in_legacy_files_and_checked_in_v4() {
        let params = BuildParams {
            format: "kref".into(),
            ..params()
        };
        let dictionary = ReferenceDictionary::from([
            (
                "chr1".into(),
                SequenceIdentity {
                    length: Some(1_000),
                    md5: Some("00000000000000000000000000000000".into()),
                    circular: None,
                },
            ),
            (
                "chr2".into(),
                SequenceIdentity {
                    length: Some(1_000),
                    md5: Some("11111111111111111111111111111111".into()),
                    circular: None,
                },
            ),
        ]);
        let provenance = BuildProvenance {
            group_values: "strict",
            source_fingerprint: "0123456789abcdef".into(),
            aliases: BTreeMap::new(),
        };
        let build = |order| {
            let mut out = Cursor::new(Vec::new());
            write_index_to(
                &mut out,
                &sample_records(),
                &params,
                Some(dictionary.clone()),
                Some(provenance.clone()),
                order,
                ReferenceTopologies::new(),
            )
            .map(|()| out.into_inner())
        };
        let v3 = build(None).unwrap();
        assert_eq!(read_u32_at(&v3, 4), PROVENANCE_FORMAT_VERSION);
        assert!(load(&v3).unwrap().into_counting_parts().2.is_none());
        assert!(validate(&v3).unwrap().issues.is_empty());

        let order = vec!["chr2".to_owned(), "chr1".to_owned()];
        let mut v4 = build(Some(order.clone())).unwrap();
        assert_eq!(read_u32_at(&v4, 4), ORDERED_FORMAT_VERSION);
        let (index, memory) = load_with_budget(&v4, 8192).unwrap();
        assert_eq!(index.into_counting_parts().2, Some(order));
        assert_eq!(memory.limit_bytes, 8192);
        assert!(matches!(
            load_with_budget(&v4, 1),
            Err(Error::KciMemoryLimit { limit_bytes: 1, .. })
        ));
        assert!(validate(&v4).unwrap().issues.is_empty());

        let header = read_header(&v4).unwrap();
        let sections = read_directory(&v4, &header).unwrap();
        let order = &sections[&SEC_REFERENCE_ORDER];
        let name = order.offset as usize + 4 + 4;
        v4[name..name + 4].copy_from_slice(b"chr1");
        let crc = crc32fast::hash(section_payload(&v4, order).unwrap());
        let order_crc_offset = HEADER_SIZE as usize + 9 * DIRECTORY_ENTRY_SIZE as usize + 24;
        v4[order_crc_offset..order_crc_offset + 4].copy_from_slice(&crc.to_le_bytes());
        let fingerprint = content_fingerprint_from(&v4, &sections);
        v4[20..28].copy_from_slice(&fingerprint.to_le_bytes());
        assert!(
            load(&v4)
                .unwrap_err()
                .to_string()
                .contains("duplicate reference order")
        );
        let report = validate(&v4).unwrap();
        assert!(report.all_crc_ok);
        assert!(
            report
                .issues
                .iter()
                .any(|issue| issue.contains("duplicate reference order"))
        );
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
    fn normalized_index_keeps_empty_chromosomes_and_scopes_feature_segments() {
        let mut empty = record("G0", "chr0", vec![iv(5, 10)], Strand::Forward);
        empty.blocks.clear();
        let records = [
            record("G1", "chr2", vec![iv(0, 15)], Strand::Forward),
            record("G1", "chr1", vec![iv(5, 10), iv(20, 25)], Strand::Forward),
            empty,
        ];
        let bytes = build(&records, &params()).expect("build");
        let kci = load(&bytes).expect("load");
        let borrowed = kci.to_feature_index().expect("borrowed conversion");
        for index in [
            FeatureIndex::build(&records).expect("direct build"),
            borrowed,
            kci.into_counting_parts().0,
        ] {
            assert_eq!(index.chromosomes, ["chr0", "chr1", "chr2"]);
            assert_eq!(index.feature_ids, ["G0", "G1"]);
            assert_eq!(index.feature_strands, [Strand::Forward, Strand::Forward]);
            assert!(index.segments(0, 0).is_empty());
            assert_eq!(index.segments(1, 1), &[iv(5, 10), iv(20, 25)]);
            assert_eq!(index.segments(2, 1), &[iv(0, 15)]);
            assert_eq!(index.feature_length(1), 25);
            assert!(index.query(0, &iv(0, 30)).is_empty());
            assert!(index.query(1, &iv(10, 20)).is_empty());
            assert_eq!(index.query(2, &iv(10, 13)), vec![1]);
        }
    }

    #[test]
    fn rejects_unsorted_normalized_index_entries() {
        let mut bytes = valid_bytes();
        let header = read_header(&bytes).expect("header");
        let sections = read_directory(&bytes, &header).expect("directory");
        let interval_section = &sections[&SEC_INTERVALS];
        let first_start = interval_section.offset as usize + 8;
        let second_start = first_start + INTERVAL_STRIDE as usize;
        // The second entry now starts before the first, but still ends
        // after it and keeps the original prefix max-end valid.
        bytes[second_start..second_start + 8].copy_from_slice(&3u64.to_le_bytes());
        let crc = crc32fast::hash(section_payload(&bytes, interval_section).expect("intervals"));
        let crc_offset = 40 + 3 * 32 + 24;
        bytes[crc_offset..crc_offset + 4].copy_from_slice(&crc.to_le_bytes());
        let fingerprint = content_fingerprint_from(&bytes, &sections);
        bytes[20..28].copy_from_slice(&fingerprint.to_le_bytes());
        let report = validate(&bytes).expect("read structural validation report");
        assert!(report.all_crc_ok);
        assert!(
            report
                .issues
                .iter()
                .any(|issue| issue.contains("interval entries must be sorted"))
        );
        let error = load(&bytes).expect_err("unsorted intervals");
        assert!(
            error
                .to_string()
                .contains("interval entries must be sorted")
        );
    }

    #[test]
    fn rejects_overlapping_and_gapped_chromosome_ranges_with_valid_checksums() {
        let records =
            ["chr1", "chr2", "chr3"].map(|chr| record("G", chr, vec![iv(10, 20)], Strand::Forward));
        let valid = build(&records, &params()).unwrap();
        assert!(validate(&valid).unwrap().issues.is_empty());

        for first in [0u64, 2] {
            let mut bytes = valid.clone();
            let header = read_header(&bytes).unwrap();
            let sections = read_directory(&bytes, &header).unwrap();
            let section = &sections[&SEC_CHR_INDEX];
            // Skip the chromosome count and the first chromosome's range
            // header and single max-end. All three entries have the same
            // geometry, so this change preserves the prefix and bin tables.
            let offset = section.offset as usize + 4 + 16 + 8;
            bytes[offset..offset + 8].copy_from_slice(&first.to_le_bytes());
            let crc = crc32fast::hash(section_payload(&bytes, section).unwrap());
            let crc_offset = HEADER_SIZE as usize + 5 * DIRECTORY_ENTRY_SIZE as usize + 24;
            bytes[crc_offset..crc_offset + 4].copy_from_slice(&crc.to_le_bytes());
            let fingerprint = content_fingerprint_from(&bytes, &sections);
            bytes[20..28].copy_from_slice(&fingerprint.to_le_bytes());

            let expected = format!("chromosome chr2: entry range starts at {first}, expected 1");
            let report = validate(&bytes).unwrap();
            assert!(report.all_crc_ok);
            assert_eq!(report.issues, [expected.as_str()]);
            assert!(load(&bytes).unwrap_err().to_string().contains(&expected));
        }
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
        assert_eq!(
            bytes,
            valid_bytes(),
            "file and in-memory encoding must match"
        );
        let (budgeted, memory) = load_file_with_budget(&path, 3, 8192).unwrap();
        assert_eq!(budgeted.n_features(), 3);
        assert!(memory.decoded_bytes > 3);
        assert_eq!(memory.limit_bytes, 8192);
        let one_byte_short = memory.decoded_bytes - 1;
        assert!(matches!(
            load_file_with_budget(&path, 8192, one_byte_short),
            Err(Error::KciMemoryLimit { required_bytes, limit_bytes })
                if required_bytes == memory.decoded_bytes && limit_bytes == one_byte_short
        ));
        let stream = load_file(&path, 3).expect("load through a tiny buffer");
        let kci = load(&bytes).expect("load written index");
        assert_eq!(kci.n_features(), 3);
        assert_eq!(kci.n_chromosomes(), 2);
        assert_eq!(
            fs::read_dir(&dir).expect("list").count(),
            1,
            "no temp files"
        );
        assert_eq!(stream.content_fingerprint(), kci.content_fingerprint());
        assert_eq!(stream.params_fingerprint(), kci.params_fingerprint());
        assert_eq!(
            stream.to_feature_index().unwrap().feature_ids,
            kci.to_feature_index().unwrap().feature_ids
        );

        let header = read_header(&bytes).unwrap();
        let sections = read_directory(&bytes, &header).unwrap();
        let section = &sections[&SEC_CHROMOSOMES];
        let mut corrupted = bytes.clone();
        corrupted[section.offset as usize + section.length as usize - 1] ^= 1;
        fs::write(&path, &corrupted).unwrap();
        assert!(
            load_file(&path, 3)
                .unwrap_err()
                .to_string()
                .contains("CRC mismatch")
        );
        fs::write(&path, &bytes[..bytes.len() / 2]).unwrap();
        assert!(load_file(&path, 3).is_err());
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
        // G2 lives only on chr2 (interned at 1): its segments must be the
        // chr2 record's blocks.
        assert_eq!(
            rebuilt.segments(rebuilt.chr_id("chr2").expect("chr2") as u32, 1),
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
        let writable = File::options().write(true).open(&path).unwrap();
        let (kci, memory) = load_mmap_with_budget(&path, 8192)
            .expect("load mutable file through the buffered fallback");
        assert!(memory.decoded_bytes > 1);
        assert!(matches!(
            load_mmap_with_budget(&path, 1),
            Err(Error::KciMemoryLimit { limit_bytes: 1, .. })
        ));
        writable.set_len(0).unwrap();
        assert!(
            load_mmap(&path).is_err(),
            "truncated files must fail cleanly"
        );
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
