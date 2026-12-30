//! Grouping and assembly of read and fragment counting units.
//!
//! QNAME determines the initial group. Assembly uses read groups, mate
//! flags and alignment loci to distinguish units within that group.
//! Each mate retains its own CIGAR-derived blocks. TLEN is used only
//! for length filters.
//!
//! For [`InputOrder::Pos`] and [`InputOrder::Unsorted`], small inputs stay
//! in memory. Larger inputs spill length-prefixed records to hash partitions.
//! Oversized partitions split recursively, keeping a QNAME together.
//! Partitioning accounts for encoded bytes and an estimate of decoded memory.
//! Allocator overhead and an indivisible group require additional memory.
//!
//! For [`InputOrder::Name`], one group is buffered and the names of
//! visited groups are retained within an operational budget. Additional names
//! spill to disk and are checked before completion. A name that reappears
//! returns [`Error::InputOrder`], allowing replayable input to be retried.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::fs::{self, File};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::alignment::{AlignmentRecord, Reader, SamFlags};
use crate::cigar::{Cigar, CigarOp};
use crate::counting::{
    CountingUnit, DiscordantPolicy, Fragment, MissingNhPolicy, MultimappingPolicy, NonUnique,
};
use crate::error::{Error, Result};

/// Number of external hash partitions.
const PARTITIONS: usize = 64;

/// Sanity cap on a single encoded record payload (a corrupt length field
/// must not trigger a huge allocation).
const MAX_RECORD_BYTES: u32 = 1 << 26;

/// Assumed sort order of the alignment input.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InputOrder {
    /// Records of one QNAME are consecutive (name-sorted BAM/SAM).
    #[default]
    Name,
    /// Coordinate-sorted input; mates may be far apart.
    Pos,
    /// Unknown order.
    Unsorted,
}

impl InputOrder {
    /// Parses an input-order name (`name`, `pos`, `unsorted`),
    /// case-insensitive.
    pub fn from_name(name: &str) -> Result<Self> {
        match name.to_ascii_lowercase().as_str() {
            "name" => Ok(Self::Name),
            "pos" => Ok(Self::Pos),
            "unsorted" => Ok(Self::Unsorted),
            other => Err(Error::Config(format!(
                "unknown input order `{other}`: expected name, pos or unsorted"
            ))),
        }
    }
}

/// Process-unique tag so concurrent sources never share temp file names.
static NEXT_SOURCE_ID: AtomicU64 = AtomicU64::new(0);

/// FNV-1a over bytes; stable across runs and platforms.
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325;
    for byte in bytes {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

/// One packed CIGAR op is a 4-bit BAM code plus a 28-bit length, mirroring
/// BAM; this is the largest length a single word can carry.
const MAX_CIGAR_OP_LEN: u32 = (1 << 28) - 1;

/// Encodes one record as a length-prefixed frame appended to `out`
/// (`u32` payload length, then the payload). All integers are
/// little-endian.
///
/// Bounds are checked at decode time; encoding fails only for strings
/// longer than `u32::MAX`.
pub fn encode_record(record: &AlignmentRecord, out: &mut Vec<u8>) -> Result<()> {
    let mut payload = Vec::new();
    push_string(&mut payload, &record.qname)?;
    payload.extend_from_slice(&record.flag.to_le_bytes());
    push_opt_u32(&mut payload, record.ref_id);
    push_opt_u64(&mut payload, record.pos);
    push_opt_u8(&mut payload, record.mapq);
    match &record.cigar {
        None => payload.push(0),
        Some(cigar) => {
            payload.push(1);
            // Lengths above the 28-bit limit are split into consecutive
            // chunks; identical neighboring ops merge back downstream, so
            // this stays semantically lossless.
            let total: u64 = cigar
                .0
                .iter()
                .map(|&(_, op_len)| u64::from(op_len.div_ceil(MAX_CIGAR_OP_LEN)))
                .sum();
            let len = u32::try_from(total)
                .map_err(|_| Error::Format("packed CIGAR op count exceeds u32".to_string()))?;
            payload.extend_from_slice(&len.to_le_bytes());
            for (op, op_len) in &cigar.0 {
                let mut remaining = *op_len;
                while remaining > MAX_CIGAR_OP_LEN {
                    let word = (MAX_CIGAR_OP_LEN << 4) | u32::from(bam_code(*op));
                    payload.extend_from_slice(&word.to_le_bytes());
                    remaining -= MAX_CIGAR_OP_LEN;
                }
                let word = (remaining << 4) | u32::from(bam_code(*op));
                payload.extend_from_slice(&word.to_le_bytes());
            }
        }
    }
    push_opt_u32(&mut payload, record.mate_ref_id);
    push_opt_u64(&mut payload, record.mate_pos);
    payload.extend_from_slice(&record.tlen.to_le_bytes());
    push_opt_u32(&mut payload, record.nh);
    push_opt_u32(&mut payload, record.hi);
    push_opt_string(&mut payload, &record.rg)?;
    push_opt_string(&mut payload, &record.cb)?;
    push_opt_string(&mut payload, &record.ub)?;
    let len = u32::try_from(payload.len())
        .map_err(|_| Error::Format("encoded record exceeds u32 bytes".to_string()))?;
    out.extend_from_slice(&len.to_le_bytes());
    out.extend_from_slice(&payload);
    Ok(())
}

/// Bounds-checked cursor over one encoded record payload.
struct DecodeCursor<'a> {
    data: &'a [u8],
    off: usize,
}

impl<'a> DecodeCursor<'a> {
    /// Takes `n` bytes, advancing the cursor.
    fn take(&mut self, n: usize, what: &'static str) -> Result<&'a [u8]> {
        let end = self
            .off
            .checked_add(n)
            .ok_or_else(|| Error::Corrupt(format!("encoded record overflows at {what}")))?;
        let slice = self
            .data
            .get(self.off..end)
            .ok_or_else(|| Error::Corrupt(format!("encoded record truncated at {what}")))?;
        self.off = end;
        Ok(slice)
    }

    fn u16(&mut self, what: &'static str) -> Result<u16> {
        let bytes = self.take(2, what)?;
        Ok(u16::from_le_bytes(
            bytes.try_into().expect("take guarantees 2 bytes"),
        ))
    }

    fn u32(&mut self, what: &'static str) -> Result<u32> {
        let bytes = self.take(4, what)?;
        Ok(u32::from_le_bytes(
            bytes.try_into().expect("take guarantees 4 bytes"),
        ))
    }

    fn u64(&mut self, what: &'static str) -> Result<u64> {
        let bytes = self.take(8, what)?;
        Ok(u64::from_le_bytes(
            bytes.try_into().expect("take guarantees 8 bytes"),
        ))
    }

    fn byte(&mut self, what: &'static str) -> Result<u8> {
        Ok(self.take(1, what)?[0])
    }

    fn opt_u32(&mut self, what: &'static str) -> Result<Option<u32>> {
        match self.byte(what)? {
            0 => Ok(None),
            1 => Ok(Some(self.u32(what)?)),
            b => Err(Error::Corrupt(format!(
                "invalid presence byte {b} at {what}"
            ))),
        }
    }

    fn opt_u64(&mut self, what: &'static str) -> Result<Option<u64>> {
        match self.byte(what)? {
            0 => Ok(None),
            1 => Ok(Some(self.u64(what)?)),
            b => Err(Error::Corrupt(format!(
                "invalid presence byte {b} at {what}"
            ))),
        }
    }

    fn string(&mut self, what: &'static str) -> Result<String> {
        let len = self.u32(what)? as usize;
        Ok(String::from_utf8_lossy(self.take(len, what)?).into_owned())
    }

    fn opt_string(&mut self, what: &'static str) -> Result<Option<String>> {
        match self.byte(what)? {
            0 => Ok(None),
            1 => Ok(Some(self.string(what)?)),
            b => Err(Error::Corrupt(format!(
                "invalid presence byte {b} at {what}"
            ))),
        }
    }
}

/// Decodes one record payload (without the length prefix). Every field
/// read is bounds-checked; corrupt data yields [`Error::Corrupt`], never a
/// panic.
pub fn decode_record(payload: &[u8]) -> Result<AlignmentRecord> {
    let mut cursor = DecodeCursor {
        data: payload,
        off: 0,
    };
    let qname = cursor.string("qname")?;
    let flag = cursor.u16("flag")?;
    let ref_id = cursor.opt_u32("ref_id")?;
    let pos = cursor.opt_u64("pos")?;
    let mapq = match cursor.byte("mapq")? {
        0 => None,
        1 => Some(cursor.byte("mapq value")?),
        b => {
            return Err(Error::Corrupt(format!("invalid presence byte {b} at mapq")));
        }
    };
    let cigar = match cursor.byte("cigar presence")? {
        0 => None,
        1 => {
            let n = cursor.u32("cigar op count")? as usize;
            if n > (cursor.data.len() - cursor.off) / 4 {
                return Err(Error::Corrupt(format!(
                    "CIGAR operation count {n} exceeds the record payload"
                )));
            }
            let mut ops = Vec::with_capacity(n);
            for _ in 0..n {
                let word = cursor.u32("cigar op")?;
                let (len, code) = (word >> 4, (word & 0xF) as u8);
                let op = CigarOp::from_bam_code(code)
                    .ok_or_else(|| Error::Corrupt(format!("invalid CIGAR op code {code}")))?;
                ops.push((op, len));
            }
            Some(Cigar(ops))
        }
        b => return Err(Error::Corrupt(format!("invalid cigar presence byte {b}"))),
    };
    let mate_ref_id = cursor.opt_u32("mate_ref_id")?;
    let mate_pos = cursor.opt_u64("mate_pos")?;
    let tlen = i32::from_le_bytes(cursor.take(4, "tlen")?.try_into().expect("4 bytes"));
    let nh = cursor.opt_u32("nh")?;
    let hi = cursor.opt_u32("hi")?;
    let rg = cursor.opt_string("rg")?;
    let cb = cursor.opt_string("cb")?;
    let ub = cursor.opt_string("ub")?;
    if cursor.off != payload.len() {
        return Err(Error::Corrupt(format!(
            "encoded record has {} trailing bytes",
            payload.len() - cursor.off
        )));
    }
    Ok(AlignmentRecord {
        qname,
        flag,
        ref_id,
        pos,
        mapq,
        cigar,
        mate_ref_id,
        mate_pos,
        tlen,
        nh,
        hi,
        rg,
        cb,
        ub,
    })
}

/// BAM operation code for a CIGAR operation.
fn bam_code(op: CigarOp) -> u8 {
    match op {
        CigarOp::M => 0,
        CigarOp::I => 1,
        CigarOp::D => 2,
        CigarOp::N => 3,
        CigarOp::S => 4,
        CigarOp::H => 5,
        CigarOp::P => 6,
        CigarOp::Eq => 7,
        CigarOp::X => 8,
    }
}

fn push_u32(out: &mut Vec<u8>, value: u32) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn push_opt_u32(out: &mut Vec<u8>, value: Option<u32>) {
    match value {
        None => out.push(0),
        Some(value) => {
            out.push(1);
            push_u32(out, value);
        }
    }
}

fn push_opt_u64(out: &mut Vec<u8>, value: Option<u64>) {
    match value {
        None => out.push(0),
        Some(value) => {
            out.push(1);
            out.extend_from_slice(&value.to_le_bytes());
        }
    }
}

fn push_opt_u8(out: &mut Vec<u8>, value: Option<u8>) {
    // Presence marker like the other optional fields: MAPQ 0 is a valid
    // SAM score and must not collapse into the `None` sentinel byte.
    match value {
        None => out.push(0),
        Some(value) => {
            out.push(1);
            out.push(value);
        }
    }
}

fn push_string(out: &mut Vec<u8>, text: &str) -> Result<()> {
    let len = u32::try_from(text.len())
        .map_err(|_| Error::Format("string field exceeds u32 bytes".to_string()))?;
    push_u32(out, len);
    out.extend_from_slice(text.as_bytes());
    Ok(())
}

fn push_opt_string(out: &mut Vec<u8>, value: &Option<String>) -> Result<()> {
    match value {
        None => out.push(0),
        Some(text) => {
            out.push(1);
            push_string(out, text)?;
        }
    }
    Ok(())
}

/// Limits on a single QNAME and on live temporary collation files.
/// None uses the collation budget for decoded bytes (minimum 1 MiB),
/// one million records, and no separate disk quota.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CollationLimits {
    pub max_records_per_template: Option<usize>,
    pub max_bytes_per_template: Option<usize>,
    pub max_temporary_bytes: Option<u64>,
}

impl CollationLimits {
    pub(crate) fn check(
        self,
        name: &str,
        records: usize,
        bytes: usize,
        budget: usize,
    ) -> Result<()> {
        let record_limit = self.max_records_per_template.unwrap_or(1_000_000);
        let byte_limit = self.max_bytes_per_template.unwrap_or(budget.max(1 << 20));
        if records > record_limit || bytes > byte_limit {
            return Err(Error::Config(format!(
                "QNAME `{name}` exceeds template limit: {records}/{record_limit} records, {bytes}/{byte_limit} estimated bytes"
            )));
        }
        Ok(())
    }
}

pub(crate) fn record_bytes(record: &AlignmentRecord) -> usize {
    let tag_bytes: usize = [&record.rg, &record.cb, &record.ub]
        .into_iter()
        .flatten()
        .map(String::capacity)
        .sum();
    size_of::<AlignmentRecord>() * 2
        + record.qname.capacity()
        + tag_bytes
        + record
            .cigar
            .as_ref()
            .map_or(0, |c| c.0.capacity() * size_of::<(CigarOp, u32)>())
}

/// Temporary partition files, removed on drop (RAII cleanup).
#[derive(Debug)]
struct TempSpill {
    limit: Option<u64>,
    live: u64,
    peak: u64,
    written: u64,
    depth: u32,
    paths: Vec<(usize, PathBuf)>,
    /// Directory created by this source (removed on drop when set).
    created_dir: Option<PathBuf>,
}

impl TempSpill {
    fn new(limit: Option<u64>, created_dir: Option<PathBuf>) -> Self {
        Self {
            limit,
            created_dir,
            paths: Vec::new(),
            live: 0,
            peak: 0,
            written: 0,
            depth: 0,
        }
    }

    fn reserve(&mut self, n: u64) -> Result<()> {
        let next = self
            .live
            .checked_add(n)
            .ok_or_else(|| Error::Config("spill size overflow".into()))?;
        if let Some(limit) = self.limit
            && next > limit
        {
            return Err(Error::Config(format!(
                "collation requires {next} bytes, exceeding --max-temporary-bytes {limit}"
            )));
        }
        self.live = next;
        self.peak = self.peak.max(next);
        self.written = self.written.saturating_add(n);
        Ok(())
    }

    fn remove(&mut self, path: &Path) -> Result<()> {
        let bytes = fs::metadata(path)?.len();
        fs::remove_file(path)?;
        self.live -= bytes;
        Ok(())
    }

    fn report(&self) -> String {
        format!(
            "collation temporary bytes written={}, peak={}, repartition depth={}",
            self.written, self.peak, self.depth
        )
    }
}

impl Drop for TempSpill {
    fn drop(&mut self) {
        for (_, path) in &self.paths {
            let _ = fs::remove_file(path);
        }
        if let Some(dir) = &self.created_dir {
            let _ = fs::remove_dir(dir);
        }
    }
}

/// Split an oversized partition by additional hash bits. Equal QNAMEs
/// always take the same route, including after repartitioning.
fn split_partition(
    path: &Path,
    shift: u32,
    max_buffer: usize,
    estimate_decoded: bool,
    spill: &mut TempSpill,
    leaves: &mut Vec<PathBuf>,
) -> Result<()> {
    let mut input = std::io::BufReader::new(File::open(path)?);
    spill.depth = spill.depth.max(shift / 6);
    type PartitionWriter = (PathBuf, BufWriter<File>, u64, usize);
    let mut writers: Vec<Option<PartitionWriter>> = (0..PARTITIONS).map(|_| None).collect();
    let mut payload = Vec::new();
    let mut first_name: Option<String> = None;
    let mut distinct_name = false;
    loop {
        let mut len_buf = [0u8; 4];
        let n = input.read(&mut len_buf)?;
        if n == 0 {
            break;
        }
        input.read_exact(&mut len_buf[n..])?;
        let len = u32::from_le_bytes(len_buf);
        if len > MAX_RECORD_BYTES || len as usize + 4 > max_buffer {
            return Err(Error::Config(format!(
                "a record exceeds --memory-limit ({max_buffer} bytes); increase the limit or choose --tmp-dir for spill files"
            )));
        }
        payload.resize(len as usize, 0);
        input.read_exact(&mut payload)?;
        let mut cursor = DecodeCursor {
            data: &payload,
            off: 0,
        };
        let name = cursor.string("qname")?;
        if let Some(first) = &first_name {
            distinct_name |= *first != name;
        } else {
            first_name = Some(name.clone());
        }
        let part = ((fnv1a(name.as_bytes()) >> shift) as usize) % PARTITIONS;
        let slot = &mut writers[part];
        if slot.is_none() {
            let child = path.with_file_name(format!(
                "{}.part{shift}-{part}",
                path.file_name()
                    .expect("partition filename")
                    .to_string_lossy()
            ));
            let file = File::create_new(&child)?;
            spill.paths.push((part, child.clone()));
            *slot = Some((child, BufWriter::new(file), 0, 0));
        }
        let (_, writer, bytes, decoded) = slot.as_mut().expect("writer created");
        spill.reserve(u64::from(len) + 4)?;
        writer.write_all(&len_buf)?;
        writer.write_all(&payload)?;
        *bytes += u64::from(len) + 4;
        *decoded = decoded.saturating_add(decoded_frame_estimate(len as usize + 4));
    }
    if !distinct_name && (!estimate_decoded || fs::metadata(path)?.len() > max_buffer as u64) {
        return Err(Error::Config(format!(
            "QNAME `{}` exceeds --memory-limit ({max_buffer} bytes); increase the limit (spill location: --tmp-dir)",
            first_name.unwrap_or_default()
        )));
    }
    drop(input);
    let mut closed = Vec::new();
    for (child, mut writer, bytes, decoded) in writers.into_iter().flatten() {
        writer.flush()?;
        closed.push((child, bytes, decoded));
    }
    // Finish every sibling before opening the next level of partitions.
    // Descriptor usage stays bounded by a single level.
    for (child, bytes, decoded) in closed {
        if bytes > max_buffer as u64 || (estimate_decoded && distinct_name && decoded > max_buffer)
        {
            if shift >= 60 {
                return Err(Error::Config(format!(
                    "hash partition collision exceeded --memory-limit ({max_buffer} bytes); increase the limit"
                )));
            }
            split_partition(
                &child,
                shift + 6,
                max_buffer,
                estimate_decoded,
                spill,
                leaves,
            )?;
            spill.remove(&child)?;
        } else {
            leaves.push(child);
        }
    }
    Ok(())
}

// Conservative accounting for decoded records, duplicated names and per-group
// containers. Allocation slack and exceptionally large single groups are separate.
fn decoded_frame_estimate(frame_bytes: usize) -> usize {
    frame_bytes.saturating_mul(2).saturating_add(
        size_of::<AlignmentRecord>()
            .saturating_mul(2)
            .saturating_add(256),
    )
}

/// Fragment source over one alignment reader.
///
/// For [`InputOrder::Name`] records stream through with one fragment
/// buffered and a set of visited group names. For [`InputOrder::Pos`]
/// and [`InputOrder::Unsorted`] the
/// constructor performs the partition write pass and every
/// `next_fragment()` call reads temporary partitions back (the required
/// extra pass, reported in `notes()`).
#[derive(Debug)]
pub struct FragmentSource {
    order: InputOrder,
    max_buffer: usize,
    limits: CollationLimits,
    current_bytes: usize,
    reader: Reader,
    scratch: Vec<u8>,
    notes: Vec<String>,
    /// Streaming group for name-ordered input.
    current: Option<Fragment>,
    visited_names: HashSet<Box<str>>,
    visited_name_bytes: usize,
    name_validator: Option<NameValidator>,
    tmp_dir: Option<PathBuf>,
    spill: Option<TempSpill>,
    partition_index: usize,
    groups: VecDeque<Fragment>,
    records_in: u64,
    records_emitted: u64,
}

type LocusPosition = (u32, u64);
type PairedCoordinates = (Option<LocusPosition>, Option<LocusPosition>);

fn paired_coordinates(record: &AlignmentRecord) -> Option<PairedCoordinates> {
    let flags = SamFlags(record.flag);
    if !flags.paired() || flags.read1() == flags.read2() {
        return None;
    }
    let here = Some(record.ref_id.zip(record.pos)?);
    let mate = if flags.mate_unmapped() {
        None
    } else {
        Some(record.mate_ref_id.zip(record.mate_pos)?)
    };
    Some(if flags.read1() {
        (here, mate)
    } else {
        (mate, here)
    })
}

/// Resolve and validate mate hit indices within the set of eligible evidence.
fn reconcile_hits(
    records: &mut [AlignmentRecord],
    plan: crate::counting::CountingPlan<'_>,
) -> Result<()> {
    let paired = |r: &AlignmentRecord| {
        let f = SamFlags(r.flag);
        f.paired() && f.read1() != f.read2() && plan.needs_locus(r)
    };
    let explicit_hits = records.iter().any(|r| paired(r) && r.hi.is_some());
    if !explicit_hits {
        // Older producers report NH without HI or the secondary flag.
        // Non-strict profiles may infer keys from oriented mate positions.
        if plan.strict_loci
            || records.len() < 2
            || !records
                .iter()
                .any(|r| paired(r) && r.nh.is_some_and(|n| n > 1))
        {
            return Ok(());
        }
        let reserved: HashSet<_> = records.iter().filter_map(|r| r.hi).collect();
        let mut coordinates = BTreeMap::new();
        let mut candidate = 0u32;
        for record in records.iter_mut().filter(|r| paired(r)) {
            let Some(key) = paired_coordinates(record) else {
                continue;
            };
            let hi = match coordinates.entry(key) {
                std::collections::btree_map::Entry::Occupied(entry) => *entry.get(),
                std::collections::btree_map::Entry::Vacant(entry) => {
                    loop {
                        candidate = candidate
                            .checked_add(1)
                            .ok_or_else(|| Error::Format("too many candidate loci".into()))?;
                        if !reserved.contains(&candidate) {
                            break;
                        }
                    }
                    *entry.insert(candidate)
                }
            };
            record.hi = Some(hi);
        }
        return Ok(());
    }

    let eligible = |r: &AlignmentRecord| paired(r) && !SamFlags(r.flag).mate_unmapped();
    let mut hits = HashMap::new();
    let mut tagged = [false; 2];
    for r in records.iter().filter(|r| eligible(r)) {
        let end = SamFlags(r.flag).read2() as usize;
        tagged[end] |= r.hi.is_some();
        if let Some(positions) = paired_coordinates(r) {
            hits.entry((end, positions))
                .and_modify(|h| *h = None)
                .or_insert(Some(r.hi));
        }
    }
    let mut by_hi: HashMap<u32, [Option<PairedCoordinates>; 2]> = HashMap::new();
    for r in records.iter_mut().filter(|r| eligible(r)) {
        let end = SamFlags(r.flag).read2() as usize;
        let positions = paired_coordinates(r);
        let reciprocal = positions
            .and_then(|positions| hits.get(&(1 - end, positions)))
            .copied();
        if let Some(hi) = r.hi {
            if let Some(Some(Some(other))) = reciprocal
                && hi != other
                && positions
                    .is_some_and(|positions| matches!(hits.get(&(end, positions)), Some(Some(_))))
            {
                return Err(Error::Format(format!(
                    "read `{}`: conflicting HI for reciprocal mates",
                    r.qname
                )));
            }
        } else if tagged[1 - end] {
            match reciprocal {
                Some(Some(hi)) => r.hi = hi,
                _ => {
                    return Err(Error::Format(format!(
                        "read `{}`: incomplete HI without a unique reciprocal mate",
                        r.qname
                    )));
                }
            }
        }
        if let (Some(hi), Some(positions)) = (r.hi, positions) {
            let mates = by_hi.entry(hi).or_default();
            if mates[1 - end].is_some_and(|mate| mate != positions) {
                return Err(Error::Format(format!(
                    "read `{}`: shared HI {hi} does not identify reciprocal mates",
                    r.qname
                )));
            }
            mates[end] = Some(positions);
        }
    }
    Ok(())
}

// HTSeq uses reciprocal positions independent of HI. Position-order pairing
// additionally matches opposite template lengths when both ends are mapped.
type MatePosition = Option<(Option<u32>, Option<u64>)>;
type HtseqMateKey = (bool, MatePosition, MatePosition, i64);

fn htseq_mate_keys(
    record: &AlignmentRecord,
    order: InputOrder,
) -> Result<(HtseqMateKey, HtseqMateKey)> {
    let flags = SamFlags(record.flag);
    if flags.read1() == flags.read2() {
        return Err(Error::Format(format!(
            "read `{}`: HTSeq paired records require exactly one end flag",
            record.qname
        )));
    }
    let mapped = !flags.unmapped();
    let mate_mapped = !flags.mate_unmapped();
    let positional = order != InputOrder::Name;
    let position = mapped.then_some({
        if positional || mate_mapped {
            (record.ref_id, record.pos)
        } else {
            (None, None)
        }
    });
    let mate = mate_mapped.then_some({
        if positional || mapped {
            (record.mate_ref_id, record.mate_pos)
        } else {
            (None, None)
        }
    });
    let tlen = if positional && mapped && mate_mapped {
        i64::from(record.tlen)
    } else {
        0
    };
    Ok((
        (flags.read1(), position, mate, tlen),
        (!flags.read1(), mate, position, -tlen),
    ))
}

fn assemble_htseq_pairs(
    qname: &str,
    mut records: Vec<AlignmentRecord>,
    plan: crate::counting::CountingPlan<'_>,
    order: InputOrder,
    units: &mut Vec<Fragment>,
) -> Result<()> {
    let filters = &plan.config.filters;
    if filters.skip_secondary && filters.skip_supplementary {
        // HTSeq omits these before matching only when both ignore flags apply.
        records.retain(|r| {
            let flags = SamFlags(r.flag);
            !flags.secondary() && !flags.supplementary()
        });
    }
    let emit = |records| Fragment {
        qname: qname.to_owned(),
        records,
    };
    if let [a, b] = records.as_slice()
        && htseq_mate_keys(a, order)?.0 == htseq_mate_keys(b, order)?.1
    {
        if !SamFlags(a.flag).read1() {
            records.swap(0, 1);
        }
        units.push(emit(records));
        return Ok(());
    }

    let mut pending: HashMap<_, VecDeque<usize>> = HashMap::new();
    let mut unmatched: Vec<Option<AlignmentRecord>> = Vec::new();
    for record in records {
        let (own, wanted) = htseq_mate_keys(&record, order)?;
        if let Some(mate) = pending.get_mut(&wanted).and_then(VecDeque::pop_front) {
            let mate = unmatched[mate].take().expect("unmatched mate");
            units.push(emit(if own.0 {
                vec![record, mate]
            } else {
                vec![mate, record]
            }));
        } else {
            pending.entry(own).or_default().push_back(unmatched.len());
            unmatched.push(Some(record));
        }
    }
    units.extend(unmatched.into_iter().flatten().map(|r| emit(vec![r])));
    Ok(())
}

/// Expand a QNAME bucket into independently countable units. A read group
/// scopes the template, and paired ends remain distinct in native read mode.
pub(crate) fn assemble_units(
    fragment: Fragment,
    plan: crate::counting::CountingPlan<'_>,
    order: InputOrder,
) -> Result<Vec<Fragment>> {
    let config = plan.config;
    if plan.require_nh || plan.validate_mapping_denominator {
        for record in &fragment.records {
            if plan.validate_mapping_denominator
                && plan.needs_locus(record)
                && SamFlags(record.flag).secondary()
                && record.nh == Some(1)
            {
                return Err(Error::Format(format!(
                    "read `{}`: secondary alignment conflicts with NH=1",
                    record.qname
                )));
            }
            if plan.require_nh && plan.needs_locus(record) && record.nh.is_none_or(|nh| nh == 0) {
                return Err(Error::Format(format!(
                    "read `{}`: a positive NH tag is required",
                    record.qname
                )));
            }
        }
    }
    if config.unit == CountingUnit::Alignment {
        require_hit_indices(&fragment.records, plan, &fragment.qname)?;
        validate_discordance(&fragment, plan)?;
        return Ok(vec![fragment]);
    }
    let qname = fragment.qname;
    let mut units = Vec::new();
    let mut buckets: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for record in fragment.records {
        let flags = SamFlags(record.flag);
        if qname == "*" && flags.paired() {
            return Err(Error::Format(
                "paired alignment has no QNAME; fragment grouping requires a template name"
                    .to_string(),
            ));
        }
        if qname == "*" || (config.htseq_accounting && !flags.paired()) {
            units.push(Fragment {
                qname: qname.clone(),
                records: vec![record],
            });
            continue;
        }
        buckets.entry(record.rg.clone()).or_default().push(record);
    }
    for (_, mut records) in buckets {
        if config.htseq_accounting {
            assemble_htseq_pairs(&qname, records, plan, order, &mut units)?;
            continue;
        }
        let has_mates = records.iter().any(|r| SamFlags(r.flag).paired());
        if has_mates {
            reconcile_hits(&mut records, plan)?;
        }
        require_hit_indices(&records, plan, &qname)?;
        if has_mates && config.unit == CountingUnit::Read {
            // Resolve mate evidence while both ends are present before
            // applying the per-read weighting and assignment policy.
            let mut ends: BTreeMap<_, Vec<_>> = BTreeMap::new();
            for record in records {
                let flags = SamFlags(record.flag);
                ends.entry((flags.read1(), flags.read2()))
                    .or_default()
                    .push(record);
            }
            for (_, end) in ends {
                append_native_loci(end, &qname, plan, &mut units)?;
            }
        } else {
            append_native_loci(records, &qname, plan, &mut units)?;
        }
    }
    for unit in &units {
        validate_discordance(unit, plan)?;
    }
    Ok(units)
}

fn require_hit_indices(
    records: &[AlignmentRecord],
    plan: crate::counting::CountingPlan<'_>,
    qname: &str,
) -> Result<()> {
    if plan.strict_loci
        && records.iter().any(|r| {
            plan.needs_locus(r) && r.nh.is_some_and(|n| n > 1) && r.hi.is_none_or(|hi| hi == 0)
        })
    {
        return Err(Error::Format(format!(
            "read `{qname}`: a positive HI tag is required for multiple loci"
        )));
    }
    Ok(())
}

#[derive(Default)]
struct LocusRecords {
    records: Vec<AlignmentRecord>,
    eligible_ends: u8,
    // Present only while every record is an orphan at the same position.
    orphan_position: Option<(Option<u32>, Option<u64>)>,
}

fn append_native_loci(
    records: Vec<AlignmentRecord>,
    qname: &str,
    plan: crate::counting::CountingPlan<'_>,
    units: &mut Vec<Fragment>,
) -> Result<()> {
    let config = plan.config;
    // NH is a denominator per template. A filtered input may contain fewer
    // than NH hits, but it must never contribute more than NH weights.
    if plan.validate_mapping_denominator {
        let is_paired = records.iter().any(|record| SamFlags(record.flag).paired());
        let mut denominator = None;
        let mut ends = [0u32; 2];
        let mut seen = HashSet::new();
        for r in records.iter().filter(|r| plan.needs_locus(r)) {
            let Some(nh) = r.nh.or_else(|| {
                (!is_paired && config.filters.missing_nh == MissingNhPolicy::Include).then_some(1)
            }) else {
                continue;
            };
            let end = SamFlags(r.flag).read2() as usize;
            ends[end] += 1;
            if denominator.replace(nh).is_some_and(|n| n != nh)
                || ends[end] > nh
                || r.hi.is_some_and(|hi| !seen.insert((end, hi)))
            {
                return Err(Error::Format(format!(
                    "read `{qname}`: inconsistent NH or repeated locus in a weighted mapping mode"
                )));
            }
        }
    }
    // A secondary alignment is direct evidence of multiple mappings,
    // even when the producer did not report a numerical multiplicity.
    // Keep the evidence in the template until eligibility is known.
    if config.filters.missing_nh == MissingNhPolicy::Detect
        && plan.rejects_multimapping()
        && records.iter().any(|r| r.nh.is_none())
        && records.iter().any(|r| SamFlags(r.flag).secondary())
    {
        units.push(Fragment {
            qname: qname.to_owned(),
            records,
        });
        return Ok(());
    }
    let split_loci = config.filters.multimapping_policy.is_some()
        || config.nonunique != NonUnique::None
        || records
            .iter()
            .any(|record| record.hi.is_some() || SamFlags(record.flag).secondary());
    if !split_loci {
        units.push(Fragment {
            qname: qname.to_owned(),
            records,
        });
        return Ok(());
    }
    let is_paired = records.iter().any(|record| SamFlags(record.flag).paired());
    if !is_paired
        && !plan.strict_loci
        && records
            .iter()
            .any(|record| record.nh.is_some_and(|nh| nh > 1))
    {
        // Each reported single-end alignment is a separate locus.
        units.extend(records.into_iter().map(|record| Fragment {
            qname: qname.to_owned(),
            records: vec![record],
        }));
        return Ok(());
    }
    let mut loci: BTreeMap<(Option<u32>, bool), LocusRecords> = BTreeMap::new();
    let explicit_loci = plan.strict_loci;
    let split_secondary = !is_paired
        && !config.filters.featurecounts_profile
        && plan.policy.mapping == MultimappingPolicy::All;
    if split_secondary
        && records.iter().any(|r| {
            let flags = SamFlags(r.flag);
            r.hi.is_none() && flags.secondary() && flags.supplementary() && plan.scored_record(r)
        })
    {
        let mut candidates = records
            .iter()
            .filter(|r| r.hi.is_none() && SamFlags(r.flag).secondary() && plan.needs_locus(r));
        if candidates.nth(1).is_some() {
            return Err(Error::Format(format!(
                "read `{qname}`: cannot associate a supplementary segment with multiple secondary hits without HI; use --skip-supplementary"
            )));
        }
    }
    for record in records {
        let flags = SamFlags(record.flag);
        if explicit_loci && flags.supplementary() {
            // Supplementary segments are not independent alignment loci.
            // Keep an excluded record separate for filter accounting.
            units.push(Fragment {
                qname: qname.to_owned(),
                records: vec![record],
            });
            continue;
        }
        let key = (record.hi, record.hi.is_none() && flags.secondary());
        let group = loci.entry(key).or_default();
        let orphan = (record.ref_id, record.pos);
        let same_orphan = flags.mate_unmapped()
            && (group.records.is_empty() || group.orphan_position == Some(orphan));
        let repeated_orphan =
            config.filters.featurecounts_profile && same_orphan && record.nh.is_some_and(|n| n > 1);
        if plan.needs_locus(&record) {
            let end = 1 << ((u8::from(flags.read1()) << 1) | u8::from(flags.read2()));
            // Without HI the secondary bit identifies alternatives, not a
            // shared locus. Keep supplementary segments in their existing
            // group and emit each additional eligible hit independently.
            if split_secondary
                && flags.secondary()
                && record.hi.is_none()
                && group.eligible_ends & end != 0
            {
                units.push(Fragment {
                    qname: qname.to_owned(),
                    records: vec![record],
                });
                continue;
            }
            if (is_paired || explicit_loci) && !repeated_orphan && group.eligible_ends & end != 0 {
                return Err(Error::Format(format!(
                    "read `{qname}`: multiple alignments share one end without an unambiguous locus"
                )));
            }
            group.eligible_ends |= end;
        }
        group.orphan_position = same_orphan.then_some(orphan);
        group.records.push(record);
    }
    if plan.validate_mapping_denominator {
        let mut denominator = None;
        let mut known_loci = 0usize;
        let mut fallback_loci = 0usize;
        for group in loci.values() {
            let mut eligible = group
                .records
                .iter()
                .filter(|r| plan.needs_locus(r))
                .peekable();
            if eligible.peek().is_none() {
                continue;
            }
            let mut nh = None;
            let mut missing_nh = false;
            for r in eligible {
                nh = nh.or(r.nh);
                missing_nh |= r.nh.is_none();
            }
            if missing_nh && config.filters.missing_nh == MissingNhPolicy::Exclude {
                continue;
            }
            if let Some(nh) = nh {
                denominator = Some(nh);
                known_loci += 1;
            } else {
                fallback_loci += 1;
            }
        }
        // Include allows one unit-weight locus without NH evidence.
        if fallback_loci > 1
            || (fallback_loci == 1 && known_loci != 0)
            || denominator.is_some_and(|nh| known_loci > nh as usize)
        {
            return Err(Error::Format(format!(
                "read `{qname}`: more eligible loci than NH"
            )));
        }
    }
    for group in loci.into_values() {
        units.push(Fragment {
            qname: qname.to_owned(),
            records: group.records,
        });
    }
    Ok(())
}

fn validate_discordance(unit: &Fragment, plan: crate::counting::CountingPlan<'_>) -> Result<()> {
    if plan.config.filters.discordant != DiscordantPolicy::Error {
        return Ok(());
    }
    let records: Vec<_> = unit
        .records
        .iter()
        .filter(|r| plan.scored_record(r))
        .collect();
    let reason = match crate::counting::unit_discordance(&records) {
        Some(false) => return Ok(()),
        Some(true) => "paired ends align to different references",
        None => "cannot determine mate reference",
    };
    Err(Error::Format(format!("read `{}`: {reason}", unit.qname)))
}

/// Builds a fragment source. For `Pos`/`Unsorted` this runs the full
/// partition pass over the reader immediately; an over-limit partition is
/// recursively subdivided, with an indivisible oversized group rejected.
/// For `Name`, `max_buffer` caps the accounted bytes for tracking group
/// names; hash table slack and allocator overhead are outside that budget.
pub fn fragment_source(
    reader: Reader,
    order: InputOrder,
    max_buffer: usize,
    tmp_dir: Option<PathBuf>,
) -> Result<FragmentSource> {
    fragment_source_with_limits(
        reader,
        order,
        max_buffer,
        tmp_dir,
        CollationLimits::default(),
    )
}

/// Build a grouped input with explicit per-template and disk limits.
pub fn fragment_source_with_limits(
    reader: Reader,
    order: InputOrder,
    max_buffer: usize,
    tmp_dir: Option<PathBuf>,
    limits: CollationLimits,
) -> Result<FragmentSource> {
    let mut source = FragmentSource {
        limits,
        current_bytes: 0,
        order,
        max_buffer,
        reader,
        scratch: Vec::new(),
        notes: Vec::new(),
        current: None,
        visited_names: HashSet::new(),
        visited_name_bytes: 0,
        name_validator: None,
        tmp_dir: tmp_dir.clone(),
        spill: None,
        partition_index: 0,
        groups: VecDeque::new(),
        records_in: 0,
        records_emitted: 0,
    };
    match order {
        InputOrder::Name => {}
        InputOrder::Pos | InputOrder::Unsorted => {
            if max_buffer == 0 {
                return Err(Error::Config(
                    "max_buffer must be greater than zero for pos/unsorted input".to_string(),
                ));
            }
            source.partition_input(tmp_dir)?;
        }
    }
    Ok(source)
}

// Store names in hash partitions once in-memory repeat validation reaches
// its working budget. A final bounded pass checks exact names before success.
#[derive(Debug)]
pub(crate) struct NameValidator {
    // Close open files before the temporary paths are removed on drop.
    writers: Vec<Option<BufWriter<File>>>,
    spill: TempSpill,
    sizes: Vec<u64>,
    directory: PathBuf,
    tag: u64,
}

impl NameValidator {
    pub(crate) fn new(tmp_dir: Option<&Path>, limit: Option<u64>) -> Result<Self> {
        let tag = NEXT_SOURCE_ID.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let directory = match tmp_dir {
            Some(dir) => {
                fs::create_dir_all(dir)?;
                dir.to_path_buf()
            }
            None => {
                let dir = std::env::temp_dir().join(format!("kira-names-{pid}-{tag}"));
                fs::create_dir(&dir)?;
                dir
            }
        };
        Ok(Self {
            spill: TempSpill::new(limit, tmp_dir.is_none().then(|| directory.clone())),
            writers: (0..PARTITIONS).map(|_| None).collect(),
            sizes: vec![0; PARTITIONS],
            directory,
            tag,
        })
    }

    pub(crate) fn insert(&mut self, name: &str) -> Result<()> {
        let partition = (fnv1a(name.as_bytes()) as usize) % PARTITIONS;
        let writer = &mut self.writers[partition];
        if writer.is_none() {
            let path = self.directory.join(format!(
                "kira-names-{}-{}-{partition}.bin",
                std::process::id(),
                self.tag
            ));
            let file = File::create_new(&path)?;
            self.spill.paths.push((partition, path));
            *writer = Some(BufWriter::new(file));
        }
        let len = u32::try_from(name.len())
            .map_err(|_| Error::Format("QNAME exceeds u32 bytes".into()))?;
        let frame_len = len
            .checked_add(4)
            .ok_or_else(|| Error::Format("QNAME exceeds u32 bytes".into()))?;
        self.spill.reserve(u64::from(frame_len) + 4)?;
        let writer = writer.as_mut().expect("name partition writer");
        writer.write_all(&frame_len.to_le_bytes())?;
        writer.write_all(&len.to_le_bytes())?;
        writer.write_all(name.as_bytes())?;
        self.sizes[partition] += u64::from(frame_len) + 4;
        Ok(())
    }

    pub(crate) fn validate(mut self, max_buffer: usize) -> Result<String> {
        for writer in self.writers.iter_mut().flatten() {
            writer.flush()?;
        }
        self.writers.clear();
        // Hash-table capacity, string allocations and metadata exceed the
        // encoded payload. Keep validation partitions much smaller.
        let threshold = (max_buffer / 8).max(64 * 1024);
        let initial = self.spill.paths.clone();
        let mut leaves = Vec::new();
        for (partition, path) in initial {
            if self.sizes[partition] > threshold as u64 {
                match split_partition(&path, 6, threshold, false, &mut self.spill, &mut leaves) {
                    Err(Error::Config(message)) if message.starts_with("QNAME `") => {
                        return Err(Error::InputOrder(
                            "QNAME appears in more than one group".into(),
                        ));
                    }
                    result => result?,
                }
                self.spill.remove(&path)?;
            } else {
                leaves.push(path);
            }
        }
        for path in leaves {
            let mut input = std::io::BufReader::new(File::open(path)?);
            let mut names = HashSet::new();
            let mut len_buf = [0u8; 4];
            loop {
                let n = input.read(&mut len_buf)?;
                if n == 0 {
                    break;
                }
                input.read_exact(&mut len_buf[n..])?;
                let len = u32::from_le_bytes(len_buf) as usize;
                let mut payload = vec![0; len];
                input.read_exact(&mut payload)?;
                let mut cursor = DecodeCursor {
                    data: &payload,
                    off: 0,
                };
                let name = cursor.string("qname")?;
                if !names.insert(name.clone()) {
                    return Err(Error::InputOrder(format!(
                        "QNAME `{name}` appears in more than one group"
                    )));
                }
            }
        }
        Ok(self.spill.report())
    }
}

impl FragmentSource {
    fn remember_group_name(&mut self, name: &str) -> Result<()> {
        if let Some(validator) = &mut self.name_validator {
            return validator.insert(name);
        }
        if self.visited_names.contains(name) {
            return Err(Error::InputOrder(format!(
                "QNAME `{name}` appears in more than one group"
            )));
        }
        let bytes = name.len().saturating_add(size_of::<Box<str>>() + 1);
        if bytes > self.max_buffer.saturating_sub(self.visited_name_bytes) {
            let mut validator =
                NameValidator::new(self.tmp_dir.as_deref(), self.limits.max_temporary_bytes)?;
            for previous in std::mem::take(&mut self.visited_names) {
                validator.insert(&previous)?;
            }
            self.visited_name_bytes = 0;
            validator.insert(name)?;
            self.name_validator = Some(validator);
            return Ok(());
        }
        self.visited_names.try_reserve(1).map_err(|err| {
            Error::InputOrder(format!("could not reserve memory for QNAME groups: {err}"))
        })?;
        self.visited_names.insert(Box::from(name));
        self.visited_name_bytes += bytes;
        Ok(())
    }

    /// Name-ordered streaming grouping: consecutive records with equal
    /// QNAME form one fragment; the fragment is emitted when the QNAME
    /// changes or the input ends. Repeat detection is independent of
    /// mate coordinates and allows any ordering of contiguous groups.
    fn next_name_fragment(&mut self) -> Result<Option<Fragment>> {
        loop {
            let record = match self.reader.next_record(&mut self.scratch)? {
                Some(record) => record,
                None => {
                    if let Some(validator) = self.name_validator.take() {
                        self.notes.push(validator.validate(self.max_buffer)?);
                    }
                    let last = self.current.take();
                    if let Some(frag) = &last {
                        self.records_emitted += frag.records.len() as u64;
                    }
                    return Ok(last);
                }
            };
            self.records_in += 1;
            if record.qname == "*" && SamFlags(record.flag).paired() {
                return Err(Error::Format(
                    "paired alignment has no QNAME; fragment grouping requires a template name"
                        .to_string(),
                ));
            }
            let same = record.qname != "*"
                && self
                    .current
                    .as_ref()
                    .is_some_and(|frag| frag.qname == record.qname);
            let count = if same {
                self.current.as_ref().map_or(0, |f| f.records.len())
            } else {
                0
            };
            self.current_bytes = if same { self.current_bytes } else { 0 };
            self.current_bytes = self.current_bytes.saturating_add(record_bytes(&record));
            self.limits.check(
                &record.qname,
                count + 1,
                self.current_bytes,
                self.max_buffer,
            )?;
            if same {
                self.current
                    .as_mut()
                    .expect("checked same qname")
                    .records
                    .push(record);
            } else {
                if record.qname != "*" {
                    self.remember_group_name(&record.qname)?;
                }
                let next = Fragment {
                    qname: record.qname.clone(),
                    records: vec![record],
                };
                if let Some(previous) = self.current.replace(next) {
                    self.records_emitted += previous.records.len() as u64;
                    return Ok(Some(previous));
                }
            }
        }
    }

    /// Partition-backed grouping: drain decoded groups, loading the next
    /// partition file when the current one is exhausted.
    fn next_partition_fragment(&mut self) -> Result<Option<Fragment>> {
        loop {
            if let Some(frag) = self.groups.pop_front() {
                return Ok(Some(frag));
            }
            let path = match &self.spill {
                Some(spill) if self.partition_index < spill.paths.len() => {
                    spill.paths[self.partition_index].1.clone()
                }
                _ => return Ok(None),
            };
            self.partition_index += 1;
            self.load_partition(&path)?;
        }
    }

    /// Loads one partition file, groups its records by QNAME and queues
    /// the groups in sorted-QNAME order (deterministic for a given record
    /// multiset, independent of input order).
    fn load_partition(&mut self, path: &Path) -> Result<()> {
        self.load_partition_data(std::io::BufReader::new(File::open(path)?))
    }

    fn load_partition_data(&mut self, mut file: impl Read) -> Result<()> {
        let mut map: HashMap<String, (Vec<AlignmentRecord>, usize)> = HashMap::new();
        let mut len_buf = [0u8; 4];
        let mut payload: Vec<u8> = Vec::new();
        loop {
            let first = file.read(&mut len_buf)?;
            if first == 0 {
                break; // clean end of partition
            }
            file.read_exact(&mut len_buf[first..])
                .map_err(|_| Error::Corrupt("partition record length truncated".to_string()))?;
            let len = u32::from_le_bytes(len_buf);
            if len > MAX_RECORD_BYTES {
                return Err(Error::Corrupt(format!(
                    "partition record length {len} exceeds the {MAX_RECORD_BYTES}-byte sanity cap"
                )));
            }
            payload.clear();
            payload.resize(len as usize, 0);
            file.read_exact(&mut payload)
                .map_err(|_| Error::Corrupt("partition record payload truncated".to_string()))?;
            let record = decode_record(&payload)?;
            self.records_emitted += 1;
            let (group, bytes) = map.entry(record.qname.clone()).or_default();
            *bytes = bytes.saturating_add(record_bytes(&record));
            self.limits
                .check(&record.qname, group.len() + 1, *bytes, self.max_buffer)?;
            group.push(record);
        }
        let mut groups: Vec<_> = map.into_iter().collect();
        groups.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        for (mut name, (mut records, _)) in groups {
            // Anonymous unpaired records use a private grouping key while on disk.
            if name.starts_with('\0') {
                name = "*".to_owned();
                for record in &mut records {
                    record.qname = "*".to_owned();
                }
            }
            records.sort_by(|a, b| {
                (a.ref_id, a.pos, a.flag, a.mapq, a.tlen, a.nh)
                    .cmp(&(b.ref_id, b.pos, b.flag, b.mapq, b.tlen, b.nh))
            });
            self.groups.push_back(Fragment {
                qname: name,
                records,
            });
        }
        Ok(())
    }

    /// First pass for `Pos`/`Unsorted`: partitions all records by QNAME
    /// hash into temporary files, bounding each partition at `max_buffer`.
    fn partition_input(&mut self, tmp_dir: Option<PathBuf>) -> Result<()> {
        let tag = NEXT_SOURCE_ID.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let mut spill = TempSpill::new(self.limits.max_temporary_bytes, None);
        let mut writers: Vec<Option<BufWriter<File>>> = (0..PARTITIONS).map(|_| None).collect();
        let mut partition_bytes = vec![0u64; PARTITIONS];
        let mut partition_decoded = vec![0usize; PARTITIONS];
        let mut pending_decoded = 0usize;
        let mut frame = Vec::new();
        // Keep the first bounded batch in memory. Spill files and a
        // directory are only created if a subsequent frame exceeds it.
        let mut pending = Vec::new();
        let mut pending_partitions = Vec::new();
        let mut spill_dir = None;
        let mut write_frame =
            |dir: &Path, partition: usize, frame: &[u8], spill: &mut TempSpill| -> Result<()> {
                let writer_slot = &mut writers[partition];
                if writer_slot.is_none() {
                    let path = dir.join(format!("kira-part-{pid}-{tag}-{partition}.bin"));
                    let file = File::create_new(&path)?;
                    spill.paths.push((partition, path));
                    writer_slot.replace(BufWriter::new(file));
                }
                let writer = writer_slot.as_mut().expect("partition writer just created");
                spill.reserve(frame.len() as u64)?;
                writer.write_all(frame)?;
                partition_bytes[partition] += frame.len() as u64;
                partition_decoded[partition] = partition_decoded[partition]
                    .saturating_add(decoded_frame_estimate(frame.len()));
                Ok(())
            };

        while let Some(mut record) = self.reader.next_record(&mut self.scratch)? {
            self.records_in += 1;
            if record.qname == "*" {
                if SamFlags(record.flag).paired() {
                    return Err(Error::Format(
                        "paired alignment has no QNAME; fragment grouping requires a template name"
                            .to_string(),
                    ));
                }
                // NUL is not permitted in SAM QNAMEs, so this cannot collide
                // with an input name. Restore the public name after grouping.
                record.qname = format!("\0{}", self.records_in);
            }
            let partition = (fnv1a(record.qname.as_bytes()) as usize) % PARTITIONS;
            frame.clear();
            encode_record(&record, &mut frame)?;
            let decoded = decoded_frame_estimate(frame.len());
            if spill_dir.is_none()
                && pending.len().saturating_add(frame.len()) <= self.max_buffer
                && (pending.is_empty()
                    || pending_decoded.saturating_add(decoded) <= self.max_buffer)
            {
                pending_decoded = pending_decoded.saturating_add(decoded);
                pending.extend_from_slice(&frame);
                pending_partitions.push(partition);
                continue;
            }
            if spill_dir.is_none() {
                let dir = match &tmp_dir {
                    Some(dir) => {
                        fs::create_dir_all(dir)?;
                        dir.clone()
                    }
                    None => {
                        let dir = std::env::temp_dir().join(format!("kira-pairing-{pid}-{tag}"));
                        fs::create_dir(&dir)?;
                        spill.created_dir = Some(dir.clone());
                        dir
                    }
                };
                let mut offset = 0;
                for part in pending_partitions.drain(..) {
                    let len = u32::from_le_bytes(
                        pending[offset..offset + 4]
                            .try_into()
                            .expect("frame header"),
                    ) as usize
                        + 4;
                    write_frame(&dir, part, &pending[offset..offset + len], &mut spill)?;
                    offset += len;
                }
                pending = Vec::new();
                spill_dir = Some(dir);
            }
            write_frame(
                spill_dir.as_deref().expect("spill directory"),
                partition,
                &frame,
                &mut spill,
            )?;
        }
        if spill_dir.is_none() {
            let buffered_bytes = pending.len();
            self.load_partition_data(pending.as_slice())?;
            self.notes.push(format!(
                "grouped QNAMEs in memory ({buffered_bytes} encoded bytes)"
            ));
            return Ok(());
        }
        for writer in writers.iter_mut().flatten() {
            writer.flush()?;
        }
        // All writers are dropped here, closing the files before the
        // read-back pass re-opens them.
        drop(writers);
        // Partition-index order: fragment emission must not depend on
        // which partition happened to receive a record first.
        spill
            .paths
            .sort_unstable_by_key(|(partition, _)| *partition);
        let initial_paths = spill.paths.clone();
        let mut leaves = Vec::new();
        for (partition, path) in initial_paths {
            if partition_bytes[partition] > self.max_buffer as u64
                || partition_decoded[partition] > self.max_buffer
            {
                split_partition(&path, 6, self.max_buffer, true, &mut spill, &mut leaves)?;
                spill.remove(&path)?;
            } else {
                leaves.push(path);
            }
        }
        spill.paths = leaves.into_iter().enumerate().collect();
        let used = spill.paths.len();
        self.notes.push(spill.report());
        self.spill = Some(spill);
        self.notes.push(format!(
            "input order {order:?}: grouped QNAMEs via external hash partitioning into {used} \
             temporary file(s); a second pass over the temporary intermediates is performed \
             (extra pass); each partition is bounded at {} bytes",
            self.max_buffer,
            order = self.order,
        ));
        Ok(())
    }

    /// Returns the next fragment, or `None` when the input is exhausted.
    pub fn next_fragment(&mut self) -> Result<Option<Fragment>> {
        match self.order {
            InputOrder::Name => self.next_name_fragment(),
            InputOrder::Pos | InputOrder::Unsorted => self.next_partition_fragment(),
        }
    }

    /// Non-fatal diagnostics about the grouping strategy (e.g. the
    /// required extra pass over temporary intermediates).
    pub fn notes(&self) -> &[String] {
        &self.notes
    }

    /// `(records read from input, records placed into emitted fragments)`.
    /// A full drain always makes these equal; anything else is a bug.
    pub fn record_counts(&self) -> (u64, u64) {
        (self.records_in, self.records_emitted)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment::{ReaderKind, SamFlags};
    use std::io::Cursor;

    /// SAM alignment line; `pos`/`mate_pos` are 1-based SAM values.
    #[allow(clippy::too_many_arguments)] // test fixture mirrors the SAM field layout
    fn line(
        qname: &str,
        flag: u16,
        chr: &str,
        pos: u64,
        cigar: &str,
        mate_chr: &str,
        mate_pos: u64,
        tlen: i32,
    ) -> String {
        format!(
            "{qname}\t{flag}\t{chr}\t{pos}\t30\t{cigar}\t{mate_chr}\t{mate_pos}\t{tlen}\t*\t*\n"
        )
    }

    fn reader(lines: &[String]) -> Reader {
        let mut text =
            String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:100000\n");
        for line in lines {
            text.push_str(line);
        }
        Reader::from_stream(ReaderKind::Sam, Box::new(Cursor::new(text.into_bytes())))
            .expect("reader")
    }

    fn drain(source: &mut FragmentSource) -> Vec<Fragment> {
        let mut fragments = Vec::new();
        while let Some(frag) = source.next_fragment().expect("fragment") {
            fragments.push(frag);
        }
        let (read, emitted) = source.record_counts();
        assert_eq!(read, emitted, "no record may be silently discarded");
        fragments
    }

    #[test]
    fn name_order_rejects_reopened_single_end_group() {
        let lines = [
            line("r1", 0, "chr1", 1, "4M", "*", 0, 0),
            line("r2", 0, "chr1", 21, "4M", "*", 0, 0),
            line("r1", 0x100, "chr1", 41, "4M", "*", 0, 0),
        ];
        let mut source =
            fragment_source(reader(&lines), InputOrder::Name, 1 << 20, None).expect("source");
        assert_eq!(
            source.next_fragment().expect("first group").unwrap().qname,
            "r1"
        );
        assert!(matches!(
            source.next_fragment(),
            Err(Error::InputOrder(message)) if message.contains("r1")
        ));
        let mut external = fragment_source(reader(&lines), InputOrder::Unsorted, 1 << 20, None)
            .expect("external source");
        let fragments = drain(&mut external);
        assert_eq!(fragments.len(), 2);
        let first = fragments
            .iter()
            .find(|fragment| fragment.qname == "r1")
            .unwrap();
        assert_eq!(first.records.len(), 2);
    }

    #[test]
    fn name_order_keeps_first_base_mates_and_accepts_orphans() {
        let lines = [
            line("z", 0x1 | 0x80, "chr1", 101, "4M", "=", 1, -100),
            line("z", 0x1 | 0x40, "chr1", 1, "4M", "=", 101, 100),
            line("a", 0x1 | 0x40, "chr1", 301, "4M", "=", 501, 200),
        ];
        let mut source =
            fragment_source(reader(&lines), InputOrder::Name, 1 << 20, None).expect("source");
        let fragments = drain(&mut source);
        assert_eq!(fragments.len(), 2);
        assert_eq!(fragments[0].qname, "z");
        assert_eq!(fragments[0].records.len(), 2);
        assert_eq!(fragments[0].records[0].mate_pos, Some(0));
        assert_eq!(fragments[0].records[1].pos, Some(0));
        assert_eq!(fragments[1].qname, "a");
        assert_eq!(fragments[1].records.len(), 1);
    }

    #[test]
    fn name_order_spills_validation_when_budget_is_exhausted() {
        let lines = [
            line("a", 0, "chr1", 1, "4M", "*", 0, 0),
            line("b", 0, "chr1", 21, "4M", "*", 0, 0),
        ];
        let budget = size_of::<Box<str>>() + 2;
        let mut source =
            fragment_source(reader(&lines), InputOrder::Name, budget, None).expect("source");
        assert_eq!(drain(&mut source).len(), 2);
    }

    #[test]
    fn input_order_from_name() {
        assert!(matches!(
            InputOrder::from_name("name"),
            Ok(InputOrder::Name)
        ));
        assert!(matches!(InputOrder::from_name("POS"), Ok(InputOrder::Pos)));
        assert!(matches!(
            InputOrder::from_name("unsorted"),
            Ok(InputOrder::Unsorted)
        ));
        assert!(InputOrder::from_name("coordinate").is_err());
    }

    #[test]
    fn name_order_groups_multi_alignment_qname() {
        let lines = [
            line("r1", 0, "chr1", 101, "4M", "=", 301, 200),
            line("r1", 256, "chr1", 121, "4M", "=", 301, 200),
            line("r1", 2048, "chr1", 141, "4M", "=", 301, 200),
            line("r2", 0, "chr1", 501, "4M", "*", 0, 0),
        ];
        let mut source =
            fragment_source(reader(&lines), InputOrder::Name, 1 << 20, None).expect("source");
        let fragments = drain(&mut source);
        assert_eq!(fragments.len(), 2);
        assert_eq!(fragments[0].qname, "r1");
        assert_eq!(fragments[0].records.len(), 3);
        assert!(SamFlags(fragments[0].records[1].flag).secondary());
        assert!(SamFlags(fragments[0].records[2].flag).supplementary());
        assert_eq!(fragments[1].qname, "r2");
        assert_eq!(fragments[1].records.len(), 1);
    }

    #[test]
    fn pos_order_groups_distant_mates() {
        let mut lines = vec![line("r1", 0x1 | 0x40, "chr1", 101, "4M", "=", 901, 800)];
        for i in 0..12 {
            lines.push(line(
                &format!("other{i}"),
                0,
                "chr1",
                201 + i * 10,
                "4M",
                "*",
                0,
                0,
            ));
        }
        lines.push(line("r1", 0x1 | 0x80, "chr1", 901, "4M", "=", 101, -800));
        let mut source =
            fragment_source(reader(&lines), InputOrder::Pos, 1 << 20, None).expect("source");
        assert!(
            !source.notes().is_empty(),
            "the extra pass over temporary intermediates must be reported"
        );
        let fragments = drain(&mut source);
        // 12 orphans plus the reunited r1 pair.
        assert_eq!(fragments.len(), 13);
        let pair = fragments
            .iter()
            .find(|frag| frag.qname == "r1")
            .expect("r1 fragment");
        assert_eq!(pair.records.len(), 2);
    }

    #[test]
    fn orphan_single_record_fragment() {
        let lines = [line("solo", 0, "chr1", 101, "4M", "*", 0, 0)];
        let mut source =
            fragment_source(reader(&lines), InputOrder::Unsorted, 1 << 20, None).expect("source");
        let fragments = drain(&mut source);
        assert_eq!(fragments.len(), 1);
        assert_eq!(fragments[0].qname, "solo");
        assert_eq!(fragments[0].records.len(), 1);
    }

    #[test]
    fn cross_chromosome_pair_groups_by_qname() {
        let lines = [
            line(
                "pair",
                0x1 | 0x2 | 0x40,
                "chr1",
                101,
                "4M",
                "chr2",
                9001,
                8900,
            ),
            line("filler", 0, "chr1", 501, "4M", "*", 0, 0),
            line(
                "pair",
                0x1 | 0x2 | 0x80,
                "chr2",
                9001,
                "4M",
                "chr1",
                101,
                -8900,
            ),
        ];
        let mut source =
            fragment_source(reader(&lines), InputOrder::Pos, 1 << 20, None).expect("source");
        let fragments = drain(&mut source);
        assert_eq!(fragments.len(), 2);
        let pair = fragments
            .iter()
            .find(|frag| frag.qname == "pair")
            .expect("pair fragment");
        assert_eq!(pair.records.len(), 2);
        assert_eq!(pair.records[0].ref_id, Some(0));
        assert_eq!(pair.records[1].ref_id, Some(1));
    }

    #[test]
    fn unmapped_mate_stays_with_its_qname() {
        let lines = [
            line("r1", 0x1 | 0x8 | 0x40, "chr1", 101, "4M", "*", 0, 0),
            line("r1", 0x1 | 0x4 | 0x8 | 0x80, "*", 0, "*", "*", 0, 0),
        ];
        let mut source =
            fragment_source(reader(&lines), InputOrder::Pos, 1 << 20, None).expect("source");
        let fragments = drain(&mut source);
        assert_eq!(fragments.len(), 1);
        assert_eq!(fragments[0].records.len(), 2);
        let unmapped = fragments[0]
            .records
            .iter()
            .find(|record| SamFlags(record.flag).unmapped())
            .expect("unmapped mate kept");
        assert_eq!(unmapped.ref_id, None);
    }

    #[test]
    fn tiny_max_buffer_exercises_partitions_and_cleans_up() {
        let dir =
            std::env::temp_dir().join(format!("kira-pairing-test-{}-spill", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("mkdir");
        let mut lines = Vec::new();
        for i in 0..6 {
            lines.push(line(
                &format!("q{i}"),
                0x1 | 0x40,
                "chr1",
                101 + i * 100,
                "4M",
                "=",
                601 + i * 100,
                500,
            ));
            lines.push(line(
                &format!("q{i}"),
                0x1 | 0x80,
                "chr1",
                601 + i * 100,
                "4M",
                "=",
                101 + i * 100,
                -500,
            ));
        }
        let mut source = fragment_source(reader(&lines), InputOrder::Pos, 512, Some(dir.clone()))
            .expect("source");
        assert!(
            source
                .notes()
                .iter()
                .any(|note| note.contains("second pass")),
            "notes must report the extra pass: {:?}",
            source.notes()
        );
        let fragments = drain(&mut source);
        assert_eq!(fragments.len(), 6);
        for frag in &fragments {
            assert_eq!(frag.records.len(), 2, "fragment {frag:?}");
        }
        drop(source);
        let leftover: Vec<_> = fs::read_dir(&dir).expect("list").collect();
        assert!(
            leftover.is_empty(),
            "temp partition files must be removed on drop: {leftover:?}"
        );
    }

    #[test]
    fn small_input_has_no_spill_directory() {
        let dir = std::env::temp_dir().join(format!("kira-small-no-spill-{}", std::process::id()));
        let lines = vec![line("r1", 0, "chr1", 101, "4M", "*", 0, 0)];
        let mut source = fragment_source(
            reader(&lines),
            InputOrder::Unsorted,
            4096,
            Some(dir.clone()),
        )
        .expect("source");
        assert!(
            !dir.exists(),
            "small inputs must not create spill directories"
        );
        assert_eq!(drain(&mut source).len(), 1);
        assert!(source.notes().iter().any(|note| note.contains("in memory")));
    }

    #[test]
    fn oversized_partition_is_split_without_losing_groups() {
        let names: Vec<String> = (0..2000)
            .map(|i| format!("split{i}"))
            .filter(|name| fnv1a(name.as_bytes()).is_multiple_of(PARTITIONS as u64))
            .collect();
        let lines: Vec<_> = names
            .iter()
            .flat_map(|name| {
                [
                    line(name, 0x41, "chr1", 101, "4M", "=", 201, 110),
                    line(name, 0x81, "chr1", 201, "4M", "=", 101, -110),
                ]
            })
            .collect();
        let mut source = fragment_source(reader(&lines), InputOrder::Pos, 512, None)
            .expect("partition can be subdivided");
        let groups = drain(&mut source);
        assert_eq!(groups.len(), names.len());
        assert!(groups.iter().all(|group| group.records.len() == 2));
    }

    #[test]
    fn partition_overflow_is_an_error_not_truncation() {
        // One QNAME with many records: every record lands in the same
        // partition, so a tiny max_buffer must fail loudly.
        let mut lines = Vec::new();
        for i in 0..200 {
            lines.push(line("heavy", 0, "chr1", 101 + i, "4M", "*", 0, 0));
        }
        let dir =
            std::env::temp_dir().join(format!("kira-pairing-test-{}-overflow", std::process::id()));
        fs::create_dir(&dir).expect("mkdir");
        let sentinel = dir.join("existing.txt");
        fs::write(&sentinel, b"keep").expect("existing file");
        let err = fragment_source(reader(&lines), InputOrder::Pos, 1024, Some(dir.clone()))
            .expect_err("oversize partition must fail");
        let message = err.to_string();
        assert!(matches!(err, Error::Config(_)), "{err:?}");
        assert!(message.contains("--memory-limit"), "{message}");
        assert!(message.contains("--tmp-dir"), "{message}");
        assert!(message.contains("heavy"), "{message}");
        assert_eq!(fs::read(&sentinel).expect("read existing file"), b"keep");
        fs::remove_file(sentinel).expect("remove test file");
        fs::remove_dir(dir).expect("no temporary partition files may remain");
    }

    #[test]
    fn shuffled_input_yields_identical_fragments() {
        let mut lines = Vec::new();
        for i in 0..6 {
            lines.push(line(
                &format!("q{i}"),
                0x1 | 0x40,
                "chr1",
                101 + i * 100,
                "4M",
                "=",
                601 + i * 100,
                500,
            ));
            lines.push(line(
                &format!("q{i}"),
                0x1 | 0x80,
                "chr1",
                601 + i * 100,
                "4M",
                "=",
                101 + i * 100,
                -500,
            ));
        }
        let mut shuffled = lines.clone();
        shuffled.reverse();
        let forward = drain(
            &mut fragment_source(reader(&lines), InputOrder::Unsorted, 1 << 20, None)
                .expect("source"),
        );
        let backward = drain(
            &mut fragment_source(reader(&shuffled), InputOrder::Unsorted, 1 << 20, None)
                .expect("source"),
        );
        assert_eq!(forward, backward);
        assert_eq!(forward.len(), 6);
    }

    #[test]
    fn corrupt_temp_data_is_an_error() {
        let dir =
            std::env::temp_dir().join(format!("kira-pairing-test-{}-corrupt", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("mkdir");
        let mut lines = vec![
            line("r1", 0x1 | 0x40, "chr1", 101, "4M", "=", 201, 100),
            line("r1", 0x1 | 0x80, "chr1", 201, "4M", "=", 101, -100),
        ];
        lines.extend((0..16).map(|i| line(&format!("other{i}"), 0, "chr1", 1, "4M", "*", 0, 0)));
        let mut source =
            fragment_source(reader(&lines), InputOrder::Pos, 512, Some(dir)).expect("source");
        // Corrupt every partition file on disk before draining.
        let spill_dir =
            std::env::temp_dir().join(format!("kira-pairing-test-{}-corrupt", std::process::id()));
        for entry in fs::read_dir(&spill_dir).expect("list") {
            let entry = entry.expect("entry");
            fs::write(entry.path(), [0xFFu8; 16]).expect("corrupt");
        }
        let result = source.next_fragment();
        assert!(
            matches!(result, Err(Error::Corrupt(_))),
            "corrupt temp data must be Corrupt, got {result:?}"
        );
        drop(source);
        let _ = fs::remove_dir_all(&spill_dir);
    }

    #[test]
    fn record_encoding_round_trips() {
        let record = AlignmentRecord {
            qname: "read1".to_string(),
            flag: 0x1 | 0x10 | 0x100,
            ref_id: Some(3),
            pos: Some(123_456),
            mapq: Some(60),
            cigar: Some(Cigar::parse_sam("50M2D50M").expect("cigar")),
            mate_ref_id: Some(1),
            mate_pos: Some(654_321),
            tlen: -300,
            nh: Some(7),
            hi: Some(2),
            rg: Some("library".to_string()),
            cb: Some("AAAC-1".to_string()),
            ub: None,
        };
        let mut frame = Vec::new();
        encode_record(&record, &mut frame).expect("encode");
        let decoded = decode_record(&frame[4..]).expect("decode");
        assert_eq!(decoded, record);

        // None-heavy record round-trips too.
        let sparse = AlignmentRecord {
            qname: "s".to_string(),
            ..AlignmentRecord::default()
        };
        let mut frame = Vec::new();
        encode_record(&sparse, &mut frame).expect("encode");
        assert_eq!(decode_record(&frame[4..]).expect("decode"), sparse);
    }

    /// A CIGAR op longer than the packed 28-bit BAM word limit must survive
    /// the partition encoding split (not silently truncate to 0), with the
    /// decoded CIGAR semantically equal even though the op Vec differs.
    #[test]
    fn oversized_cigar_op_round_trips_semantically() {
        let mut record = AlignmentRecord {
            qname: "big".to_string(),
            cigar: Some(Cigar::parse_sam("268435456M").expect("cigar")),
            ..AlignmentRecord::default()
        };
        let mut frame = Vec::new();
        encode_record(&record, &mut frame).expect("encode");
        let decoded = decode_record(&frame[4..]).expect("decode");
        let decoded_cigar = decoded.cigar.expect("decoded cigar");
        let original = record.cigar.expect("original cigar").clone();
        // Splitting is lossless: total length preserved, spans identical.
        assert_eq!(
            decoded_cigar.0.iter().map(|&(_, l)| l).sum::<u32>(),
            1 << 28,
            "decoded op lengths must sum to the original"
        );
        assert_eq!(
            decoded_cigar.reference_span().expect("span"),
            original.reference_span().expect("span")
        );
        assert_eq!(
            decoded_cigar.query_span().expect("span"),
            original.query_span().expect("span")
        );
        assert_eq!(
            decoded_cigar.covered_bases().expect("covered"),
            original.covered_bases().expect("covered")
        );
        assert_eq!(
            decoded_cigar.aligned_blocks(100).expect("blocks"),
            original.aligned_blocks(100).expect("blocks")
        );
        assert_eq!(decoded_cigar.aligned_blocks(0).expect("blocks").len(), 1);

        // Exactly at the limit: no split, raw op Vec unchanged.
        record.cigar = Some(Cigar::parse_sam("268435455M").expect("cigar"));
        frame.clear();
        encode_record(&record, &mut frame).expect("encode");
        let decoded = decode_record(&frame[4..]).expect("decode");
        assert_eq!(decoded.cigar, record.cigar);
    }

    /// MAPQ 0 is a valid SAM 1.6 score and must survive the external
    /// partition round-trip; MAPQ 255 is parsed as unavailable (`None`)
    /// and stays `None`.
    #[test]
    fn long_cigar_spill_round_trip() {
        let cigar = "1M1I".repeat(32_769);
        let lines = vec![
            line("long", 0, "chr1", 101, &cigar, "*", 0, 0),
            line("control", 0, "chr1", 101, &cigar, "*", 0, 0),
        ];
        let mut source = fragment_source(reader(&lines), InputOrder::Unsorted, 400_000, None)
            .expect("partitioned source");
        let group = source
            .next_fragment()
            .expect("read group")
            .expect("one group");
        let restored = group.records[0].cigar.as_ref().expect("CIGAR");
        assert_eq!(restored.0.len(), 65_538);
        assert_eq!(restored.reference_span().expect("span"), 32_769);
        assert!(source.next_fragment().expect("control").is_some());
        assert!(source.next_fragment().expect("end").is_none());
    }

    #[test]
    fn mapq_zero_round_trips_through_partition_encoding() {
        let zero = AlignmentRecord {
            qname: "z".to_string(),
            mapq: Some(0),
            ..AlignmentRecord::default()
        };
        let mut frame = Vec::new();
        encode_record(&zero, &mut frame).expect("encode");
        assert_eq!(decode_record(&frame[4..]).expect("decode").mapq, Some(0));

        let unavailable = AlignmentRecord {
            qname: "u".to_string(),
            mapq: None,
            ..AlignmentRecord::default()
        };
        let mut frame = Vec::new();
        encode_record(&unavailable, &mut frame).expect("encode");
        assert_eq!(
            decode_record(&frame[4..]).expect("decode").mapq,
            None,
            "unavailable MAPQ stays unavailable"
        );
    }

    #[test]
    fn corrupt_encoding_is_err_not_panic() {
        let record = AlignmentRecord {
            qname: "read1".to_string(),
            flag: 0,
            ref_id: Some(0),
            pos: Some(0),
            mapq: Some(30),
            cigar: Some(Cigar::parse_sam("4M").expect("cigar")),
            mate_ref_id: None,
            mate_pos: None,
            tlen: 0,
            nh: Some(1),
            hi: None,
            rg: None,
            cb: None,
            ub: None,
        };
        let mut frame = Vec::new();
        encode_record(&record, &mut frame).expect("encode");
        let payload = &frame[4..];
        // Truncated payload.
        assert!(decode_record(&payload[..payload.len() - 1]).is_err());
        // Garbage presence bytes.
        let mut garbage = payload.to_vec();
        garbage[0] = 0x7F; // qname length huge
        assert!(decode_record(&garbage).is_err());
        let mut bad_op = payload.to_vec();
        *bad_op.last_mut().expect("nonempty") = 0xFF; // invalid CIGAR op code
        assert!(decode_record(&bad_op).is_err());
        // Empty payload.
        assert!(decode_record(&[]).is_err());
    }
}
