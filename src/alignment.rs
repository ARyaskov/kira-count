//! Readers normalize SAM, BGZF-compressed BAM and reference-backed CRAM records.
//! Indexed BAM queries use BAI or CSI. CRAM decoding requires the `hts` feature.
//!
//! Positions are 0-based (`None` when unmapped). BAM decoding is lazy: the
//! raw record block is read into the caller's scratch buffer and only
//! refID, POS, flag, MAPQ, CIGAR (including the CG overflow tag), mate
//! fields, TLEN and the NH/HI/RG/CB/UB tags are decoded. SEQ/QUAL bytes are
//! skipped by offset arithmetic and never materialized. Records spanning
//! BGZF block boundaries are handled by the BGZF reader.
//!
//! Backend: `noodles-bgzf` 0.55.0 decompression plus `noodles-bam` 0.101.0
//! magic verification and SAM-header parsing, with manual little-endian
//! record-field decoding. Deviation note: the noodles record buffers
//! materialize SEQ/QUAL for every record, which this crate deliberately
//! avoids, so record fields are parsed directly from the raw block per the
//! BAM specification.

use std::collections::{BTreeSet, HashMap, VecDeque};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::num::NonZeroUsize;
use std::path::Path;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_bgzf::io::Seek as _;
use noodles_core::Region;
use noodles_csi::{BinningIndex, binning_index::index::reference_sequence::bin::Chunk};
use noodles_sam::header::record::value::map::reference_sequence::tag::{
    MD5_CHECKSUM, MOLECULE_TOPOLOGY,
};

use crate::annotation::{ReferenceTopologies, ReferenceTopology, sam_pos_to_zero_based};
use crate::cigar::Cigar;
use crate::error::{Error, Result};

/// Reference sequence names in header order (index = ref id).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Header {
    /// `@SQ SN` values, or BAM binary reference names, in order.
    pub ref_names: Vec<String>,
    /// Lengths of explicitly circular references, keyed by reference id.
    pub circular_lengths: HashMap<u32, u64>,
}

impl Header {
    /// Length of an explicitly circular reference.
    pub fn circular_length(&self, ref_id: u32) -> Option<u64> {
        self.circular_lengths.get(&ref_id).copied()
    }

    /// The reference id for `name`, or `None` when absent.
    pub fn ref_id(&self, name: &str) -> Option<u32> {
        self.ref_names
            .iter()
            .position(|n| n == name)
            .map(|i| i as u32)
    }
}

/// Evidence reported by an alignment or annotation sequence dictionary.
#[derive(Debug, Clone, Default)]
pub(crate) struct SequenceIdentity {
    pub length: Option<u64>,
    pub md5: Option<String>,
    pub circular: Option<bool>,
}

fn alignment_dictionary(header: &noodles_sam::Header) -> (Header, Vec<SequenceIdentity>) {
    let references = header.reference_sequences();
    let mut header = Header {
        ref_names: Vec::with_capacity(references.len()),
        ..Header::default()
    };
    let mut sequences = Vec::with_capacity(references.len());
    for (id, (name, entry)) in references.iter().enumerate() {
        let length = entry.length().get() as u64;
        let circular = entry
            .other_fields()
            .get(&MOLECULE_TOPOLOGY)
            .and_then(|value| match value.as_slice() {
                b"circular" => Some(true),
                b"linear" => Some(false),
                _ => None,
            });
        if circular == Some(true) {
            header.circular_lengths.insert(id as u32, length);
        }
        header
            .ref_names
            .push(String::from_utf8_lossy(name).into_owned());
        sequences.push(SequenceIdentity {
            length: Some(length),
            circular,
            md5: entry
                .other_fields()
                .get(&MD5_CHECKSUM)
                .map(|digest| String::from_utf8_lossy(digest).into_owned()),
        });
    }
    (header, sequences)
}

/// One normalized alignment record.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct AlignmentRecord {
    /// QNAME as written in the source (empty only for corrupt input).
    pub qname: String,
    /// Raw SAM FLAG bits.
    pub flag: u16,
    /// Reference id (`None` when unmapped or unknown).
    pub ref_id: Option<u32>,
    /// 0-based alignment start (`None` when unmapped).
    pub pos: Option<u64>,
    /// MAPQ (`None` when 255/unavailable).
    pub mapq: Option<u8>,
    /// Parsed CIGAR (`None` when `*` or empty).
    pub cigar: Option<Cigar>,
    /// Mate reference id (`None` when absent).
    pub mate_ref_id: Option<u32>,
    /// Mate position, 0-based (`None` when absent).
    pub mate_pos: Option<u64>,
    /// Template length.
    pub tlen: i32,
    /// `NH` tag (`None` when missing; missing is not "unique").
    pub nh: Option<u32>,
    /// Reported alignment locus index (HI).
    pub hi: Option<u32>,
    /// Read group identifier (RG).
    pub rg: Option<String>,
    /// `CB` cell barcode tag.
    pub cb: Option<String>,
    /// `UB` UMI tag.
    pub ub: Option<String>,
}

enum CountingTag<'a> {
    Integer(&'a mut Option<u32>),
    Text(&'a mut Option<String>),
}

impl AlignmentRecord {
    fn counting_tag(&mut self, tag: [u8; 2]) -> Option<CountingTag<'_>> {
        match &tag {
            b"NH" => Some(CountingTag::Integer(&mut self.nh)),
            b"HI" => Some(CountingTag::Integer(&mut self.hi)),
            b"RG" => Some(CountingTag::Text(&mut self.rg)),
            b"CB" => Some(CountingTag::Text(&mut self.cb)),
            b"UB" => Some(CountingTag::Text(&mut self.ub)),
            _ => None,
        }
    }
}

/// The spec permits [A-Za-z][A-Za-z0-9]. Use a fixed bitset to detect
/// duplicates without allocating a set per alignment.
struct SeenTags([u64; (52_usize * 62).div_ceil(64)]);

impl SeenTags {
    fn new() -> Self {
        Self([0; (52_usize * 62).div_ceil(64)])
    }

    fn insert(&mut self, [first, second]: [u8; 2]) -> std::result::Result<(), String> {
        fn letter(byte: u8) -> Option<usize> {
            match byte {
                b'A'..=b'Z' => Some(usize::from(byte - b'A')),
                b'a'..=b'z' => Some(usize::from(byte - b'a') + 26),
                _ => None,
            }
        }
        let invalid = || {
            format!(
                "invalid optional tag name {:?}",
                String::from_utf8_lossy(&[first, second])
            )
        };
        let row = letter(first).ok_or_else(invalid)?;
        let column = if second.is_ascii_digit() {
            usize::from(second - b'0') + 52
        } else {
            letter(second).ok_or_else(invalid)?
        };
        let index = row * 62 + column;
        let mask = 1 << (index % 64);
        let word = &mut self.0[index / 64];
        if *word & mask != 0 {
            return Err(format!(
                "duplicate optional tag {}{}",
                first as char, second as char
            ));
        }
        *word |= mask;
        Ok(())
    }
}

fn counting_text(value: &[u8], tag: [u8; 2]) -> std::result::Result<String, String> {
    if value.iter().any(|&b| !(b' '..=b'~').contains(&b)) {
        return Err(format!(
            "invalid string in tag {}{}",
            tag[0] as char, tag[1] as char
        ));
    }
    Ok(String::from_utf8_lossy(value).into_owned())
}

/// SAM FLAG bits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SamFlags(pub u16);

impl SamFlags {
    /// Raw flag bits.
    pub fn bits(self) -> u16 {
        self.0
    }
    /// `0x1` paired.
    pub fn paired(self) -> bool {
        self.0 & 0x1 != 0
    }
    /// `0x2` proper pair.
    pub fn proper_pair(self) -> bool {
        self.0 & 0x2 != 0
    }
    /// `0x4` unmapped.
    pub fn unmapped(self) -> bool {
        self.0 & 0x4 != 0
    }
    /// `0x8` mate unmapped.
    pub fn mate_unmapped(self) -> bool {
        self.0 & 0x8 != 0
    }
    /// `0x10` reverse complemented.
    pub fn reverse(self) -> bool {
        self.0 & 0x10 != 0
    }
    /// `0x20` mate reverse complemented.
    pub fn mate_reverse(self) -> bool {
        self.0 & 0x20 != 0
    }
    /// `0x40` first segment.
    pub fn read1(self) -> bool {
        self.0 & 0x40 != 0
    }
    /// `0x80` last segment.
    pub fn read2(self) -> bool {
        self.0 & 0x80 != 0
    }
    /// `0x100` secondary alignment.
    pub fn secondary(self) -> bool {
        self.0 & 0x100 != 0
    }
    /// `0x200` QC failure.
    pub fn qc_fail(self) -> bool {
        self.0 & 0x200 != 0
    }
    /// `0x400` duplicate.
    pub fn duplicate(self) -> bool {
        self.0 & 0x400 != 0
    }
    /// `0x800` supplementary alignment.
    pub fn supplementary(self) -> bool {
        self.0 & 0x800 != 0
    }
}

/// Alignment input format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReaderKind {
    /// SAM text.
    Sam,
    /// BAM (BGZF-compressed binary).
    Bam,
    /// CRAM (named file).
    Cram,
}

/// Library constraints applied during the primary alignment pass.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum LibraryCheck {
    #[default]
    Any,
    SingleEnd,
    RequiresPaired,
}

/// Sequential alignment reader over SAM text or BAM.
#[derive(Debug)]
pub struct Reader {
    /// Parsed header with reference names in order.
    pub header: Header,
    sequences: Vec<SequenceIdentity>,
    kind: ReaderKind,
    inner: Inner,
    /// Reference names observed in records but absent from the header.
    unknown_refs: BTreeSet<String>,
    /// SAM-only name-to-id lookup; empty for BAM.
    sam_ref_index: HashMap<String, u32>,
    library_check: LibraryCheck,
    seen_paired: bool,
    anonymous_ordinal: Option<u64>,
    io_threads: usize,
}

enum Inner {
    Sam {
        input: Box<dyn BufRead + Send>,
        pending: Option<String>,
    },
    Bam {
        input: Box<dyn Read>,
    },
    IndexedBam(Box<IndexedBamSource>),
    #[cfg(feature = "hts")]
    Cram(Box<CramSource>),
}

impl std::fmt::Debug for Inner {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Inner::Sam { .. } => f.write_str("Sam"),
            Inner::Bam { .. } => f.write_str("Bam"),
            Inner::IndexedBam(_) => f.write_str("IndexedBam"),
            #[cfg(feature = "hts")]
            Inner::Cram(_) => f.write_str("Cram"),
        }
    }
}

/// One raw record read from the stream, before decoding.
enum RawRecord {
    /// A complete SAM text line.
    Sam(String),
    /// A BAM record block copied into `scratch[4..4 + len]`.
    BamBlock { len: usize },
    /// A decoded record from a specialized alignment source.
    Normalized(AlignmentRecord),
}

impl Reader {
    /// Opens an alignment reader.
    ///
    /// `path` `None` or `-` reads stdin, which requires `stdin_ok`.
    /// `hint` (`"sam"`/`"bam"`, case insensitive) selects the format
    /// explicitly; without a hint the leading magic bytes decide (`0x1f8b`
    /// gzip/BGZF, `BAM\1`, otherwise SAM text). On stdin without a hint,
    /// detection blocks until four bytes or EOF arrive.
    pub fn open(path: Option<&Path>, hint: Option<&str>, stdin_ok: bool) -> Result<Self> {
        Self::open_with_options(path, hint, stdin_ok, 1, None, None)
    }

    /// Uses parallel BGZF decompression for file inputs when at least two
    /// decoder workers are requested. Streaming stdin stays synchronous.
    pub fn open_with_options(
        path: Option<&Path>,
        hint: Option<&str>,
        stdin_ok: bool,
        workers: usize,
        reference: Option<&Path>,
        region: Option<&str>,
    ) -> Result<Self> {
        if reference.is_some() && !cfg!(feature = "hts") {
            return Err(Error::Unsupported(
                "--reference requires the hts Cargo feature".to_string(),
            ));
        }
        let named = path.filter(|p| p.as_os_str() != "-");
        if let Some(region) = region {
            if reference.is_some() {
                return Err(Error::Config(
                    "--reference is for CRAM input and cannot be combined with a BAM region"
                        .to_string(),
                ));
            }
            let path = named.ok_or_else(|| {
                Error::Config("indexed region queries require a named BAM file".to_string())
            })?;
            if hint.is_some_and(|value| !value.eq_ignore_ascii_case("bam")) {
                return Err(Error::Config(
                    "indexed region queries require BAM format".to_string(),
                ));
            }
            return Self::open_indexed_bam(path, region);
        }
        if hint.is_some_and(|value| value.eq_ignore_ascii_case("cram")) {
            let path = named.ok_or_else(|| {
                Error::Unsupported("CRAM requires a named input file".to_string())
            })?;
            return Self::open_cram(path, reference);
        }
        if hint.is_none()
            && let Some(path) = named
        {
            let mut input = BufReader::new(File::open(path)?);
            if input.fill_buf()?.starts_with(b"CRAM") {
                return Self::open_cram(path, reference);
            }
            if reference.is_some() {
                return Err(Error::Config(
                    "--reference is only supported for CRAM input".to_string(),
                ));
            }
            return if workers <= 1 {
                Self::from_detected(Box::new(input))
            } else {
                Self::from_detected_with_workers(Box::new(input), workers)
            };
        }
        if reference.is_some() {
            return Err(Error::Config(
                "--reference requires a named CRAM input file".to_string(),
            ));
        }
        let kind = match hint {
            Some(text) => Some(match text.to_ascii_lowercase().as_str() {
                "sam" => ReaderKind::Sam,
                "bam" => ReaderKind::Bam,
                other => {
                    return Err(Error::Config(format!(
                        "unknown alignment format hint `{other}`"
                    )));
                }
            }),
            None => None,
        };

        let input: Box<dyn BufRead + Send> = match path {
            Some(p) if p.as_os_str() != "-" => {
                let file = File::open(p)?;
                Box::new(BufReader::new(file))
            }
            _ => {
                if !stdin_ok {
                    return Err(Error::Config(
                        "stdin input requires explicit opt-in".to_string(),
                    ));
                }
                Box::new(BufReader::new(std::io::stdin()))
            }
        };

        let workers = if path.is_some_and(|p| p.as_os_str() != "-") {
            workers
        } else {
            1
        };
        match kind {
            Some(kind) if workers <= 1 => Self::from_stream(kind, input),
            Some(kind) => Self::from_stream_with_workers(kind, input, workers),
            None if workers <= 1 => Self::from_detected(input),
            None => Self::from_detected_with_workers(input, workers),
        }
    }

    /// Builds a reader, detecting SAM vs BAM from the leading magic bytes.
    pub(crate) fn from_detected(input: Box<dyn BufRead + Send>) -> Result<Self> {
        Self::from_detected_with_workers(input, 1)
    }

    fn from_detected_with_workers(
        mut input: Box<dyn BufRead + Send>,
        workers: usize,
    ) -> Result<Self> {
        let mut magic = Vec::with_capacity(4);
        while magic.len() < 4 {
            let buffered = input.fill_buf()?;
            if buffered.is_empty() {
                break;
            }
            let take = (4 - magic.len()).min(buffered.len());
            magic.extend_from_slice(&buffered[..take]);
            input.consume(take);
        }
        if magic.starts_with(b"CRAM") {
            return Err(Error::Unsupported(
                "CRAM requires a named input file; supply --reference when needed".to_string(),
            ));
        }
        if magic.starts_with(b"BAM\x01") {
            return Err(Error::Unsupported(
                "uncompressed BAM is not supported; BGZF-compressed BAM required".to_string(),
            ));
        }
        let kind = if magic.starts_with(&[0x1f, 0x8b]) {
            ReaderKind::Bam
        } else {
            ReaderKind::Sam
        };
        let prefixed = Box::new(Prefixed {
            prefix: magic,
            pos: 0,
            inner: input,
        });
        Self::from_stream_with_workers(kind, prefixed, workers)
    }

    /// Builds a reader with an explicit format.
    pub(crate) fn from_stream(kind: ReaderKind, input: Box<dyn BufRead + Send>) -> Result<Self> {
        Self::from_stream_with_workers(kind, input, 1)
    }

    fn from_stream_with_workers(
        kind: ReaderKind,
        mut input: Box<dyn BufRead + Send>,
        workers: usize,
    ) -> Result<Self> {
        match kind {
            ReaderKind::Bam => {
                let (bgzf_input, io_threads): (Box<dyn Read>, usize) = if workers > 1 {
                    let worker_count = NonZeroUsize::new(workers).expect("positive workers");
                    (
                        Box::new(bgzf::io::MultithreadedReader::with_worker_count(
                            worker_count,
                            input,
                        )),
                        workers + 1,
                    )
                } else {
                    (Box::new(bgzf::io::Reader::new(input)), 0)
                };
                let mut bam_reader = bam::io::Reader::from(bgzf_input);
                let sam_header = bam_reader.read_header()?;
                let (header, sequences) = alignment_dictionary(&sam_header);
                let input = bam_reader.into_inner();
                Ok(Self {
                    header,
                    sequences,
                    kind,
                    inner: Inner::Bam { input },
                    unknown_refs: BTreeSet::new(),
                    sam_ref_index: HashMap::new(),
                    library_check: LibraryCheck::Any,
                    seen_paired: false,
                    anonymous_ordinal: None,
                    io_threads,
                })
            }
            ReaderKind::Cram => Err(Error::Unsupported(
                "CRAM requires a named input file".to_string(),
            )),
            ReaderKind::Sam => {
                let mut header = Header::default();
                let mut sequences = Vec::new();
                let mut pending = None;
                let mut line = String::new();
                loop {
                    line.clear();
                    let read = input.read_line(&mut line)?;
                    if read == 0 {
                        break;
                    }
                    let trimmed = line.trim_end_matches(['\r', '\n']);
                    if trimmed.starts_with('@') {
                        if let Some(SamReference {
                            name,
                            identity,
                            circular_length,
                        }) = sam_sq(trimmed)?
                        {
                            if let Some(length) = circular_length {
                                header
                                    .circular_lengths
                                    .insert(header.ref_names.len() as u32, length);
                            }
                            header.ref_names.push(name);
                            sequences.push(identity);
                        }
                    } else {
                        pending = Some(trimmed.to_string());
                        break;
                    }
                }
                let mut sam_ref_index = HashMap::with_capacity(header.ref_names.len());
                for (i, name) in header.ref_names.iter().enumerate() {
                    if sam_ref_index.insert(name.clone(), i as u32).is_some() {
                        return Err(Error::Format(format!("duplicate @SQ SN {name}")));
                    }
                }
                Ok(Self {
                    header,
                    sequences,
                    kind,
                    inner: Inner::Sam { input, pending },
                    unknown_refs: BTreeSet::new(),
                    sam_ref_index,
                    library_check: LibraryCheck::Any,
                    seen_paired: false,
                    anonymous_ordinal: None,
                    io_threads: 0,
                })
            }
        }
    }

    /// Returns the source dictionary only, before any inferred SAM names.
    pub(crate) fn reference_dictionary(&self) -> impl Iterator<Item = (&str, &SequenceIdentity)> {
        self.header
            .ref_names
            .iter()
            .map(String::as_str)
            .zip(&self.sequences)
    }

    /// Reconcile explicit annotation topology before any record is read.
    /// Headerless SAM uses the same inferred dictionary as the counter.
    pub(crate) fn check_topology(
        &mut self,
        topologies: &ReferenceTopologies,
        inferred_names: &[String],
    ) -> Result<()> {
        if topologies.is_empty() {
            return Ok(());
        }
        let names = if self.kind == ReaderKind::Sam && self.header.ref_names.is_empty() {
            inferred_names
        } else {
            &self.header.ref_names
        };
        for (id, name) in names.iter().enumerate() {
            let Some(topology) = topologies.get(name) else {
                continue;
            };
            let identity = self.sequences.get(id);
            let annotation_is_circular = matches!(topology, ReferenceTopology::Circular(_));
            if identity
                .and_then(|entry| entry.circular)
                .is_some_and(|actual| actual != annotation_is_circular)
            {
                return Err(Error::Format(format!(
                    "annotation and @SQ TP disagree for reference `{name}`"
                )));
            }
            if let &ReferenceTopology::Circular(length) = topology {
                if let Some(actual) = identity.and_then(|entry| entry.length)
                    && actual != length
                {
                    return Err(Error::Format(format!(
                        "annotation circular length {length} disagrees with @SQ length {actual} for reference `{name}`"
                    )));
                }
                let id = id as u32;
                if matches!(&self.inner, Inner::IndexedBam(source) if source.ref_id == id) {
                    return Err(Error::Unsupported(format!(
                        "indexed region queries do not support circular reference `{name}`; use a whole-file scan"
                    )));
                }
                self.header.circular_lengths.insert(id, length);
            }
        }
        Ok(())
    }

    /// SAM may omit its dictionary (for example, samtools view without -h).
    /// Never reinterpret a BAM id or replace an existing SAM dictionary.
    pub(crate) fn supply_sam_dictionary(&mut self, names: &[String]) {
        if self.kind == ReaderKind::Sam && self.header.ref_names.is_empty() {
            self.header.ref_names = names.to_vec();
            self.sam_ref_index = names
                .iter()
                .enumerate()
                .map(|(i, name)| (name.clone(), i as u32))
                .collect();
        }
    }

    fn open_indexed_bam(path: &Path, region: &str) -> Result<Self> {
        let region: Region = region
            .parse()
            .map_err(|err| Error::Config(format!("invalid region: {err}")))?;
        let mut reader = bam::io::Reader::new(File::open(path)?);
        let header = reader.read_header()?;
        let ref_id = header
            .reference_sequences()
            .get_index_of(region.name())
            .ok_or_else(|| {
                Error::Config(format!(
                    "region reference `{}` is missing from BAM header",
                    region.name()
                ))
            })?;
        let (header, sequences) = alignment_dictionary(&header);
        let ref_id = u32::try_from(ref_id)
            .map_err(|_| Error::Format("BAM reference id exceeds u32".to_string()))?;
        if header.circular_length(ref_id).is_some() {
            return Err(Error::Unsupported(format!(
                "indexed region queries do not support circular reference `{}`; use a whole-file scan",
                region.name()
            )));
        }
        let index = bam::fs::read_associated_index(path)?;
        let interval = region.interval();
        if interval
            .start()
            .zip(interval.end())
            .is_some_and(|(start, end)| start > end)
        {
            return Err(Error::Config("region start exceeds end".to_string()));
        }
        let chunks = index.query(ref_id as usize, interval)?;
        let source = IndexedBamSource {
            reader: reader.into_inner(),
            chunks: chunks.into(),
            active_end: None,
            ref_id,
            start: interval
                .start()
                .map(|start| usize::from(start) as u64 - 1)
                .unwrap_or(0),
            end: interval
                .end()
                .map(|end| usize::from(end) as u64)
                .unwrap_or(u64::MAX),
        };
        Ok(Self {
            header,
            sequences,
            kind: ReaderKind::Bam,
            inner: Inner::IndexedBam(Box::new(source)),
            unknown_refs: BTreeSet::new(),
            sam_ref_index: HashMap::new(),
            library_check: LibraryCheck::Any,
            seen_paired: false,
            anonymous_ordinal: None,
            io_threads: 0,
        })
    }

    #[cfg(feature = "hts")]
    fn open_cram(path: &Path, reference: Option<&Path>) -> Result<Self> {
        let reader = kira_bam::BamReader::open_with_reference(path, reference)
            .map_err(|err| Error::Format(format!("open CRAM: {err:#}")))?;
        let (header, sequences) = alignment_dictionary(reader.header());
        Ok(Self {
            header,
            sequences,
            kind: ReaderKind::Cram,
            inner: Inner::Cram(Box::new(CramSource {
                reader,
                buffer: noodles_sam::alignment::RecordBuf::default(),
            })),
            unknown_refs: BTreeSet::new(),
            sam_ref_index: HashMap::new(),
            library_check: LibraryCheck::Any,
            seen_paired: false,
            anonymous_ordinal: None,
            io_threads: 0,
        })
    }

    #[cfg(not(feature = "hts"))]
    fn open_cram(_path: &Path, _reference: Option<&Path>) -> Result<Self> {
        Err(Error::Unsupported(
            "CRAM requires the hts Cargo feature".to_string(),
        ))
    }

    /// Reads the next raw record into memory; `None` at end of stream.
    fn read_raw(&mut self, scratch: &mut Vec<u8>) -> Result<Option<RawRecord>> {
        match &mut self.inner {
            Inner::Sam { input, pending } => {
                let mut line = pending.take().unwrap_or_default();
                loop {
                    // Blank lines are ignored; comments (`@` lines) are
                    // tolerated anywhere, including after the first record.
                    if !line.is_empty() && !line.starts_with('@') {
                        return Ok(Some(RawRecord::Sam(line)));
                    }
                    line.clear();
                    let read = input.read_line(&mut line)?;
                    if read == 0 {
                        return Ok(None);
                    }
                    let trimmed_len = line.trim_end_matches(['\r', '\n']).len();
                    line.truncate(trimmed_len);
                }
            }
            Inner::Bam { input } => read_bam_raw(input, scratch),
            Inner::IndexedBam(source) => source
                .next_record(scratch, &self.header)
                .map(|record| record.map(RawRecord::Normalized)),
            #[cfg(feature = "hts")]
            Inner::Cram(source) => source
                .next_record()
                .map(|record| record.map(RawRecord::Normalized)),
        }
    }

    /// Reads the next record; `None` at end of stream. `scratch` is reused
    /// as the raw record buffer for BAM.
    ///
    /// # Errors
    /// Returns errors for truncated or corrupt input; never panics on
    /// malformed data.
    pub fn next_record(&mut self, scratch: &mut Vec<u8>) -> Result<Option<AlignmentRecord>> {
        let Some(raw) = self.read_raw(scratch)? else {
            if self.library_check == LibraryCheck::RequiresPaired && !self.seen_paired {
                return Err(Error::Config("no paired-end reads were detected in a paired-end read library; drop --countReadPairs or check the input".to_string()));
            }
            return Ok(None);
        };
        let mut record = match raw {
            RawRecord::Sam(line) => {
                let (record, unknown) = parse_sam_line(&line, &self.sam_ref_index)?;
                for name in unknown {
                    if self.unknown_refs.len() < 16 {
                        self.unknown_refs.insert(name);
                    }
                }
                record
            }
            RawRecord::Normalized(record) => record,
            RawRecord::BamBlock { len } => decode_bam_record(&scratch[4..4 + len], &self.header)?,
        };
        if record.nh == Some(0) && !SamFlags(record.flag).unmapped() {
            return Err(Error::Format(format!(
                "read `{}`: mapped alignment has zero NH",
                record.qname
            )));
        }
        if SamFlags(record.flag).paired() {
            if self.library_check == LibraryCheck::SingleEnd {
                return Err(Error::Config("paired-end reads were detected in a single-end read library; pass -p to count paired-end input".to_string()));
            }
            self.seen_paired = true;
        }
        self.validate_coordinates(&record)?;
        // Supply the occurrence before grouping or dispatch to workers.
        // SOH is outside SAM's printable QNAME alphabet.
        if let Some(ordinal) = self.anonymous_ordinal.as_mut()
            && record.qname == "*"
            && !SamFlags(record.flag).paired()
        {
            *ordinal += 1;
            record.qname = format!("\x01{ordinal}");
        }
        Ok(Some(record))
    }

    fn validate_coordinates(&self, record: &AlignmentRecord) -> Result<()> {
        let Some(start) = record.pos.filter(|_| !SamFlags(record.flag).unmapped()) else {
            return Ok(());
        };
        let span = record.cigar.as_ref().map_or(Ok(0), Cigar::reference_span)?;
        let end = start.checked_add(span).ok_or_else(|| {
            Error::InvalidCoordinate(format!(
                "read `{}`: alignment reference position overflows u64",
                record.qname
            ))
        })?;
        if let Some(id) = record.ref_id {
            let circular = self.header.circular_length(id);
            let known = self
                .sequences
                .get(id as usize)
                .and_then(|identity| identity.length);
            if let Some(length) = circular.or(known)
                && (start >= length || (circular.is_none() && end > length))
            {
                let topology = if circular.is_some() {
                    "circular"
                } else {
                    "linear"
                };
                return Err(Error::InvalidCoordinate(format!(
                    "read `{}`: alignment range [{start}, {end}) is outside {topology} reference length {length}",
                    record.qname
                )));
            }
        }
        Ok(())
    }

    pub(crate) fn distinguish_anonymous_reads(&mut self) {
        self.anonymous_ordinal = Some(0);
    }

    /// Configures library validation before processing records.
    pub fn set_library_check(&mut self, check: LibraryCheck) {
        self.library_check = check;
    }

    /// Reference names observed in records but missing from the header.
    pub fn unknown_references(&self) -> &BTreeSet<String> {
        &self.unknown_refs
    }

    /// Additional workers reserved for BGZF reading/decompression.
    pub(crate) fn io_threads(&self) -> usize {
        self.io_threads
    }

    /// Input format of this reader.
    pub fn kind(&self) -> ReaderKind {
        self.kind
    }
}

/// Buffers already-peeked leading bytes in front of an inner reader.
struct Prefixed {
    prefix: Vec<u8>,
    pos: usize,
    inner: Box<dyn BufRead + Send>,
}

impl Read for Prefixed {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.prefix.len() {
            let n = (self.prefix.len() - self.pos).min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            Ok(n)
        } else {
            self.inner.read(buf)
        }
    }
}

impl BufRead for Prefixed {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos < self.prefix.len() {
            Ok(&self.prefix[self.pos..])
        } else {
            self.inner.fill_buf()
        }
    }

    fn consume(&mut self, amt: usize) {
        let remaining = self.prefix.len() - self.pos;
        if amt < remaining {
            self.pos += amt;
        } else {
            self.pos = self.prefix.len();
            self.inner.consume(amt - remaining);
        }
    }
}

/// Read the next complete BAM block into reusable storage.
fn read_bam_raw(input: &mut impl Read, scratch: &mut Vec<u8>) -> Result<Option<RawRecord>> {
    scratch.clear();
    // A clean end of stream (zero bytes) ends the sequence; a
    // partially read block-size field means truncated input.
    scratch.resize(4, 0);
    let mut got = 0usize;
    while got < 4 {
        match input.read(&mut scratch[got..4])? {
            0 => {
                return if got == 0 {
                    Ok(None)
                } else {
                    Err(Error::Corrupt(format!(
                        "BAM record block size truncated after {got} of 4 bytes"
                    )))
                };
            }
            n => got += n,
        }
    }
    let block_size =
        u32::from_le_bytes(scratch[..4].try_into().expect("scratch holds 4 bytes")) as usize;
    // Do not interpret a corrupt zero length as a clean EOF.
    if block_size < 32 {
        return Err(Error::Corrupt(format!(
            "BAM record block size {block_size} is smaller than the fixed part"
        )));
    }
    // Read only as much as is present. A forged length must not
    // cause a multi-gigabyte allocation before truncation is found.
    const MAX_ALIGNMENT_BYTES: usize = 64 * 1024 * 1024;
    if block_size > MAX_ALIGNMENT_BYTES {
        return Err(Error::Format(format!(
            "BAM block size {block_size} exceeds the {MAX_ALIGNMENT_BYTES}-byte record limit"
        )));
    }
    let size = input.take(block_size as u64).read_to_end(scratch)?;
    if size != block_size {
        return Err(Error::Corrupt("truncated BAM alignment block".into()));
    }
    Ok(Some(RawRecord::BamBlock { len: block_size }))
}

struct IndexedBamSource {
    reader: bgzf::io::Reader<File>,
    chunks: VecDeque<Chunk>,
    active_end: Option<bgzf::VirtualPosition>,
    ref_id: u32,
    start: u64,
    end: u64,
}

impl IndexedBamSource {
    fn next_record(
        &mut self,
        scratch: &mut Vec<u8>,
        header: &Header,
    ) -> Result<Option<AlignmentRecord>> {
        loop {
            if self
                .active_end
                .is_none_or(|end| self.reader.virtual_position() >= end)
            {
                let Some(chunk) = self.chunks.pop_front() else {
                    return Ok(None);
                };
                self.reader.seek_to_virtual_position(chunk.start())?;
                self.active_end = Some(chunk.end());
            }
            let Some(RawRecord::BamBlock { len }) = read_bam_raw(&mut self.reader, scratch)? else {
                return Err(Error::Corrupt(
                    "BAM ended before the indexed chunk boundary".to_string(),
                ));
            };
            let record = decode_bam_record(&scratch[4..4 + len], header)?;
            if record.ref_id != Some(self.ref_id) {
                continue;
            }
            if let Some(start) = record.pos {
                let span = record
                    .cigar
                    .as_ref()
                    .map(Cigar::reference_span)
                    .transpose()?
                    .unwrap_or(0)
                    .max(1);
                let end = start.checked_add(span).ok_or_else(|| {
                    Error::InvalidCoordinate("alignment end overflows u64".to_string())
                })?;
                if start < self.end && end > self.start {
                    return Ok(Some(record));
                }
            }
        }
    }
}

#[cfg(feature = "hts")]
struct CramSource {
    reader: kira_bam::BamReader,
    buffer: noodles_sam::alignment::RecordBuf,
}

#[cfg(feature = "hts")]
impl CramSource {
    fn next_record(&mut self) -> Result<Option<AlignmentRecord>> {
        let has_record = self
            .reader
            .read_record_buf(&mut self.buffer)
            .map_err(|err| Error::Format(format!("decode CRAM: {err:#}")))?;
        if !has_record {
            return Ok(None);
        }
        convert_cram_record(&self.buffer, self.reader.header()).map(Some)
    }
}

#[cfg(feature = "hts")]
fn convert_cram_record(
    record: &impl noodles_sam::alignment::Record,
    header: &noodles_sam::Header,
) -> Result<AlignmentRecord> {
    use noodles_sam::alignment::record::{cigar::op::Kind, data::field::Value};
    let reference_id = |value: Option<io::Result<usize>>| -> Result<Option<u32>> {
        value
            .transpose()?
            .map(|id| {
                if id >= header.reference_sequences().len() {
                    return Err(Error::Corrupt(format!(
                        "CRAM reference id {id} is outside the header"
                    )));
                }
                u32::try_from(id)
                    .map_err(|_| Error::Corrupt("CRAM reference id exceeds u32".to_string()))
            })
            .transpose()
    };
    let position = |value: Option<io::Result<noodles_core::Position>>| -> Result<Option<u64>> {
        Ok(value.transpose()?.map(|pos| usize::from(pos) as u64 - 1))
    };
    let mut operations = Vec::new();
    for op in record.cigar().iter() {
        let op = op?;
        let code = match op.kind() {
            Kind::Match => 0,
            Kind::Insertion => 1,
            Kind::Deletion => 2,
            Kind::Skip => 3,
            Kind::SoftClip => 4,
            Kind::HardClip => 5,
            Kind::Pad => 6,
            Kind::SequenceMatch => 7,
            Kind::SequenceMismatch => 8,
        };
        let len = u32::try_from(op.len())
            .map_err(|_| Error::Format("CRAM CIGAR operation exceeds u32".to_string()))?;
        operations.push((len, code));
    }
    let mut alignment = AlignmentRecord {
        qname: record
            .name()
            .map(|name| String::from_utf8_lossy(name).into_owned())
            .unwrap_or_else(|| "*".to_string()),
        flag: u16::from(record.flags()?),
        ref_id: reference_id(record.reference_sequence_id(header))?,
        pos: position(record.alignment_start())?,
        mapq: record.mapping_quality().transpose()?.map(u8::from),
        cigar: if operations.is_empty() {
            None
        } else {
            Some(Cigar::from_bam(&operations)?)
        },
        mate_ref_id: reference_id(record.mate_reference_sequence_id(header))?,
        mate_pos: position(record.mate_alignment_start())?,
        tlen: record.template_length()?,
        ..AlignmentRecord::default()
    };
    let mut seen_tags = SeenTags::new();
    for field in record.data().iter() {
        let (tag, value) = field?;
        let tag = *tag.as_ref();
        seen_tags.insert(tag).map_err(Error::Corrupt)?;
        let invalid = || {
            Error::Corrupt(format!(
                "invalid CRAM tag {}{}",
                tag[0] as char, tag[1] as char
            ))
        };
        match alignment.counting_tag(tag) {
            Some(CountingTag::Integer(slot)) => {
                *slot = Some(
                    value
                        .as_int()
                        .and_then(|n| u32::try_from(n).ok())
                        .ok_or_else(invalid)?,
                );
            }
            Some(CountingTag::Text(slot)) => {
                let Value::String(value) = value else {
                    return Err(invalid());
                };
                *slot = Some(counting_text(value, tag).map_err(Error::Corrupt)?);
            }
            None => {}
        }
    }
    Ok(alignment)
}

struct SamReference {
    name: String,
    identity: SequenceIdentity,
    circular_length: Option<u64>,
}

/// Extracts the sequence identity and topology fields from an @SQ line.
fn sam_sq(line: &str) -> Result<Option<SamReference>> {
    let Some(fields) = line.strip_prefix("@SQ\t") else {
        return Ok(None);
    };
    let mut name = None;
    let mut length = None;
    let mut md5 = None;
    let mut circular = None;
    for field in fields.split('\t') {
        match field.split_once(':') {
            Some(("SN", value)) if !value.is_empty() && name.is_none() => {
                name = Some(value.to_owned());
            }
            Some(("LN", value)) if length.is_none() => {
                length =
                    Some(
                        value.parse().ok().filter(|&n| n > 0).ok_or_else(|| {
                            Error::Format(format!("invalid @SQ LN field {value}"))
                        })?,
                    );
            }
            Some(("M5", value)) if md5.is_none() => md5 = Some(value.to_owned()),
            Some(("TP", "circular" | "linear")) if circular.is_none() => {
                circular = Some(field == "TP:circular");
            }
            Some(("SN" | "LN" | "M5" | "TP", _)) => {
                return Err(Error::Format(format!(
                    "invalid or repeated @SQ field {field}"
                )));
            }
            _ => {}
        }
    }
    let circular_length = if circular == Some(true) {
        Some(length.ok_or_else(|| Error::Format("circular @SQ requires a positive LN".into()))?)
    } else {
        None
    };
    Ok(name.map(|name| SamReference {
        name,
        identity: SequenceIdentity {
            length,
            md5,
            circular,
        },
        circular_length,
    }))
}

/// Parses one SAM alignment line, returning the record and any reference
/// names absent from the header.
pub(crate) fn parse_sam_line(
    line: &str,
    ref_index: &HashMap<String, u32>,
) -> Result<(AlignmentRecord, Vec<String>)> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 11 {
        return Err(Error::Format(format!(
            "SAM record has {} fields, expected at least 11",
            fields.len()
        )));
    }
    let flag = fields[1]
        .parse::<u16>()
        .map_err(|_| Error::Format(format!("invalid FLAG `{}`", fields[1])))?;
    let mut unknown_refs = Vec::new();
    let ref_id = resolve_ref_name(fields[2], ref_index, &mut unknown_refs);
    let pos = sam_pos_to_zero_based(parse_i64(fields[3], "POS")?)?;
    let mapq_raw = fields[4]
        .parse::<u8>()
        .map_err(|_| Error::Format(format!("invalid MAPQ `{}`", fields[4])))?;
    let cigar = if fields[5] == "*" {
        None
    } else {
        Some(Cigar::parse_sam(fields[5])?)
    };
    let seq = fields[9];
    let qual = fields[10];
    if seq != "*" {
        if seq.is_empty() || !seq.is_ascii() {
            return Err(Error::Format("empty or invalid SAM SEQ".into()));
        }
        if let Some(cigar) = &cigar
            && cigar.query_span()? != seq.len() as u64
        {
            return Err(Error::Format(
                "SAM CIGAR query span differs from SEQ length".into(),
            ));
        }
    }
    if qual != "*" && (seq == "*" || qual.len() != seq.len() || !qual.is_ascii()) {
        return Err(Error::Format(
            "SAM QUAL length differs from SEQ length".into(),
        ));
    }
    let mate_ref_id = if fields[6] == "=" {
        ref_id
    } else if fields[6] == "*" {
        None
    } else {
        resolve_ref_name(fields[6], ref_index, &mut unknown_refs)
    };
    let mate_pos = sam_pos_to_zero_based(parse_i64(fields[7], "PNEXT")?)?;
    let tlen = fields[8]
        .parse::<i32>()
        .map_err(|_| Error::Format(format!("invalid TLEN `{}`", fields[8])))?;

    // The lengths of SEQ (9) and QUAL (10) are checked without copying bases.
    let mut record = AlignmentRecord {
        qname: fields[0].to_string(),
        flag,
        ref_id,
        pos,
        mapq: if mapq_raw == 255 {
            None
        } else {
            Some(mapq_raw)
        },
        cigar,
        mate_ref_id,
        mate_pos,
        tlen,
        nh: None,
        hi: None,
        rg: None,
        cb: None,
        ub: None,
    };
    // Validate tag names and uniqueness even for values counting does not read.
    let mut seen_tags = SeenTags::new();
    for aux in &fields[11..] {
        if aux.is_empty() {
            continue; // trailing tab tolerance
        }
        let mut parts = aux.splitn(3, ':');
        let (Some(tag), Some(ty), Some(value)) = (parts.next(), parts.next(), parts.next()) else {
            return Err(Error::Format(format!("malformed SAM aux field `{aux}`")));
        };
        let bytes: [u8; 2] = tag
            .as_bytes()
            .try_into()
            .map_err(|_| Error::Format(format!("invalid optional tag name {tag:?}")))?;
        seen_tags.insert(bytes).map_err(Error::Format)?;
        match record.counting_tag(bytes) {
            Some(CountingTag::Integer(slot)) if ty == "i" => {
                *slot = Some(
                    value
                        .parse::<u32>()
                        .map_err(|_| Error::Format(format!("invalid {tag} value `{value}`")))?,
                );
            }
            Some(CountingTag::Text(slot)) if ty == "Z" => {
                *slot = Some(counting_text(value.as_bytes(), bytes).map_err(Error::Format)?);
            }
            Some(CountingTag::Integer(_)) => {
                return Err(Error::Format(format!("SAM tag {tag} must be type i")));
            }
            Some(CountingTag::Text(_)) => {
                return Err(Error::Format(format!("SAM tag {tag} must be type Z")));
            }
            None => {}
        }
    }
    Ok((record, unknown_refs))
}

/// Looks up a reference name, collecting unknown names for diagnostics.
fn resolve_ref_name(
    name: &str,
    ref_index: &HashMap<String, u32>,
    unknown_refs: &mut Vec<String>,
) -> Option<u32> {
    if name == "*" {
        return None;
    }
    match ref_index.get(name) {
        Some(id) => Some(*id),
        None => {
            if !unknown_refs.iter().any(|u| u == name) {
                unknown_refs.push(name.to_string());
            }
            None
        }
    }
}

fn parse_i64(text: &str, field: &str) -> Result<i64> {
    text.parse()
        .map_err(|_| Error::Format(format!("invalid {field} `{text}`")))
}

/// BAM fixed-portion field offsets after the 4-byte block size:
/// refID 0, pos 4, l_read_name 8, mapq 9, bin 10, n_cigar_op 12, flag 14,
/// l_seq 16, next_refID 20, next_pos 24, tlen 28.
fn decode_bam_record(data: &[u8], header: &Header) -> Result<AlignmentRecord> {
    let n_refs = header.ref_names.len();
    if data.len() < 32 {
        return Err(Error::Corrupt(format!(
            "BAM record block has {} bytes, expected at least 32",
            data.len()
        )));
    }
    let le_u16 = |off: usize| -> Result<u16> {
        data.get(off..off + 2)
            .and_then(|b| b.try_into().ok())
            .map(u16::from_le_bytes)
            .ok_or_else(|| Error::Corrupt("BAM record truncated".to_string()))
    };
    let le_i32 = |off: usize| -> Result<i32> {
        data.get(off..off + 4)
            .and_then(|b| b.try_into().ok())
            .map(i32::from_le_bytes)
            .ok_or_else(|| Error::Corrupt("BAM record truncated".to_string()))
    };
    let le_byte = |off: usize| -> Result<u8> {
        data.get(off)
            .copied()
            .ok_or_else(|| Error::Corrupt("BAM record truncated".to_string()))
    };

    let ref_id = match le_i32(0)? {
        -1 => None,
        id if usize::try_from(id).is_ok_and(|u| u < n_refs) => Some(id as u32),
        id => {
            return Err(Error::Corrupt(format!(
                "BAM reference id {id} is out of range (0..{n_refs})"
            )));
        }
    };
    // BAM POS and PNEXT are already 0-based; negative means unavailable.
    let pos = match le_i32(4)? {
        p if p < 0 => None,
        p => Some(p as u64),
    };
    let l_read_name = usize::from(le_byte(8)?);
    let mapq_raw = le_byte(9)?;
    let n_cigar = usize::from(le_u16(12)?);
    let flag = le_u16(14)?;
    let l_seq = le_i32(16)?;
    if l_seq < 0 {
        return Err(Error::Corrupt(format!("BAM l_seq {l_seq} is negative")));
    }
    let l_seq = l_seq as usize;
    let mate_ref_id = match le_i32(20)? {
        -1 => None,
        id if usize::try_from(id).is_ok_and(|u| u < n_refs) => Some(id as u32),
        id => {
            return Err(Error::Corrupt(format!(
                "BAM mate reference id {id} is out of range"
            )));
        }
    };
    let mate_pos = match le_i32(24)? {
        p if p < 0 => None,
        p => Some(p as u64),
    };
    let tlen = le_i32(28)?;

    let mut off = 32usize;
    let take = |off: &mut usize, n: usize, what: &str| -> Result<&[u8]> {
        let start = *off;
        let end = start
            .checked_add(n)
            .ok_or_else(|| Error::Corrupt(format!("BAM {what} length overflows")))?;
        let slice = data
            .get(start..end)
            .ok_or_else(|| Error::Corrupt(format!("BAM {what} exceeds record block")))?;
        *off = end;
        Ok(slice)
    };

    if l_read_name == 0 {
        return Err(Error::Corrupt("BAM read name is empty".to_string()));
    }
    let name_bytes = take(&mut off, l_read_name, "read name")?;
    if name_bytes[l_read_name - 1] != 0 {
        return Err(Error::Corrupt(
            "BAM read name is not NUL-terminated".to_string(),
        ));
    }
    let qname = String::from_utf8_lossy(&name_bytes[..l_read_name - 1]).into_owned();

    // One `u32` per CIGAR op: `(length << 4) | op_code`.
    let cigar_words = take(&mut off, n_cigar * 4, "CIGAR")?;

    // Skip sequence (4-bit packed) and quality scores without decoding.
    let _seq = take(&mut off, l_seq.div_ceil(2), "sequence")?;
    let _qual = take(&mut off, l_seq, "quality scores")?;

    let mut record = AlignmentRecord {
        qname,
        flag,
        ref_id,
        pos,
        mapq: if mapq_raw == 255 {
            None
        } else {
            Some(mapq_raw)
        },
        cigar: None,
        mate_ref_id,
        mate_pos,
        tlen,
        nh: None,
        hi: None,
        rg: None,
        cb: None,
        ub: None,
    };

    let mut long_cigar_words = None;
    let mut seen_tags = SeenTags::new();
    while off < data.len() {
        let tag = [le_byte(off)?, le_byte(off + 1)?];
        let ty = le_byte(off + 2)?;
        off += 3;
        seen_tags.insert(tag).map_err(Error::Corrupt)?;
        match record.counting_tag(tag) {
            Some(CountingTag::Integer(slot)) => {
                *slot = Some(read_bam_aux_int(data, &mut off, tag, ty)?);
            }
            Some(CountingTag::Text(slot)) => {
                if ty != b'Z' {
                    return Err(Error::Corrupt(format!(
                        "BAM aux tag {}{} must be type Z, found `{}`",
                        tag[0] as char, tag[1] as char, ty as char
                    )));
                }
                let nul = data[off..].iter().position(|&b| b == 0).ok_or_else(|| {
                    Error::Corrupt("BAM aux Z string is not NUL-terminated".to_string())
                })?;
                *slot = Some(counting_text(&data[off..off + nul], tag).map_err(Error::Corrupt)?);
                off += nul + 1;
            }
            None if tag == *b"CG" => {
                if ty != b'B' || take(&mut off, 1, "CG subtype")? != b"I" {
                    return Err(Error::Corrupt("BAM CG tag must be a B,I array".to_string()));
                }
                let count =
                    u32::from_le_bytes(take(&mut off, 4, "CG count")?.try_into().expect("4 bytes"))
                        as usize;
                let size = count
                    .checked_mul(4)
                    .ok_or_else(|| Error::Corrupt("BAM CG length overflows".to_string()))?;
                long_cigar_words = Some(take(&mut off, size, "CG array")?);
            }
            None => skip_bam_aux(data, &mut off, ty)?,
        }
    }

    record.cigar = if let Some(words) = long_cigar_words {
        // BAM 1.6 section 4.2.2 stores long CIGARs in CG:B,I and puts
        // l_seq S and reference_span N in the core CIGAR field.
        let [clip, skip] = cigar_words.as_chunks::<4>().0 else {
            return Err(Error::Corrupt(
                "BAM CG tag requires a kSmN placeholder".to_string(),
            ));
        };
        let (clip, skip) = (u32::from_le_bytes(*clip), u32::from_le_bytes(*skip));
        if (clip & 0xf) != 4 || (clip >> 4) as usize != l_seq || (skip & 0xf) != 3 {
            return Err(Error::Corrupt(
                "invalid BAM CG kSmN placeholder".to_string(),
            ));
        }
        if words.is_empty() {
            return Err(Error::Corrupt("BAM CG array is empty".to_string()));
        }
        let cigar = decode_bam_cigar(words)?;
        if cigar.reference_span()? != u64::from(skip >> 4)
            || (l_seq != 0 && cigar.query_span()? != l_seq as u64)
        {
            return Err(Error::Corrupt(
                "BAM CG CIGAR spans disagree with the placeholder or sequence length".to_string(),
            ));
        }
        Some(cigar)
    } else if cigar_words.is_empty() {
        None
    } else {
        let cigar = decode_bam_cigar(cigar_words)?;
        if l_seq != 0 && cigar.query_span()? != l_seq as u64 {
            return Err(Error::Corrupt(
                "BAM CIGAR query span differs from sequence length".into(),
            ));
        }
        Some(cigar)
    };

    Ok(record)
}

/// Decodes complete little-endian CIGAR words from the core field or CG.
fn decode_bam_cigar(bytes: &[u8]) -> Result<Cigar> {
    let entries: Vec<_> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|word| {
            let raw = u32::from_le_bytes(*word);
            (raw >> 4, (raw & 0xf) as u8)
        })
        .collect();
    Cigar::from_bam(&entries)
}

/// Reads an integer aux value of any SAM integer type as `u32`.
fn read_bam_aux_int(data: &[u8], off: &mut usize, tag: [u8; 2], ty: u8) -> Result<u32> {
    let mut take_bytes = |n: usize| -> Result<&[u8]> {
        let start = *off;
        let slice = data
            .get(start..start + n)
            .ok_or_else(|| Error::Corrupt("BAM aux truncated".to_string()))?;
        *off = start + n;
        Ok(slice)
    };
    let value = match ty {
        b'c' => i8::from_le_bytes(take_bytes(1)?.try_into().expect("1 byte")) as i64,
        b'C' => u8::from_le_bytes(take_bytes(1)?.try_into().expect("1 byte")) as i64,
        b's' => i16::from_le_bytes(take_bytes(2)?.try_into().expect("2 bytes")) as i64,
        b'S' => u16::from_le_bytes(take_bytes(2)?.try_into().expect("2 bytes")) as i64,
        b'i' => i32::from_le_bytes(take_bytes(4)?.try_into().expect("4 bytes")) as i64,
        b'I' => u32::from_le_bytes(take_bytes(4)?.try_into().expect("4 bytes")) as i64,
        other => {
            return Err(Error::Corrupt(format!(
                "BAM tag {}{} has non-integer type `{}`",
                tag[0] as char, tag[1] as char, other as char
            )));
        }
    };
    if value < 0 {
        return Err(Error::Corrupt(format!(
            "BAM tag {}{} value {value} is negative",
            tag[0] as char, tag[1] as char
        )));
    }
    Ok(value as u32)
}

/// Advances past an aux value that is not decoded.
fn skip_bam_aux(data: &[u8], off: &mut usize, ty: u8) -> Result<()> {
    let fixed = match ty {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'Z' | b'H' => {
            let nul = data[*off..].iter().position(|&b| b == 0).ok_or_else(|| {
                Error::Corrupt("BAM aux Z string is not NUL-terminated".to_string())
            })?;
            *off += nul + 1;
            return Ok(());
        }
        b'B' => {
            let sub = le_byte_at(data, *off)?;
            let elem: usize = match sub {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                other => {
                    return Err(Error::Corrupt(format!(
                        "BAM aux array has unknown subtype `{}`",
                        other as char
                    )));
                }
            };
            let count_off = *off + 1;
            let count = u32::from_le_bytes(
                data.get(count_off..count_off + 4)
                    .ok_or_else(|| Error::Corrupt("BAM aux truncated".to_string()))?
                    .try_into()
                    .expect("4 bytes"),
            ) as usize;
            *off += 5;
            *off =
                (*off)
                    .checked_add(elem.checked_mul(count).ok_or_else(|| {
                        Error::Corrupt("BAM aux array length overflows".to_string())
                    })?)
                    .ok_or_else(|| Error::Corrupt("BAM aux array length overflows".to_string()))?;
            return Ok(());
        }
        other => {
            return Err(Error::Corrupt(format!(
                "BAM aux tag has unknown type `{}`",
                other as char
            )));
        }
    };
    *off += fixed;
    Ok(())
}

fn le_byte_at(data: &[u8], off: usize) -> Result<u8> {
    data.get(off)
        .copied()
        .ok_or_else(|| Error::Corrupt("BAM aux truncated".to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    /// SAM header with two references, mirrored by the BAM binary header.
    const HEADER_TEXT: &str = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:2000\n@SQ\tSN:chr2\tLN:2000\n";

    /// Four records: paired mapped, spliced reverse, unmapped, secondary.
    const SAM_TEXT: &str = concat!(
        "@HD\tVN:1.6\n",
        "@SQ\tSN:chr1\tLN:2000\n",
        "@SQ\tSN:chr2\tLN:2000\n",
        "read1\t0\tchr1\t101\t30\t4M\t=\t105\t300\tACGT\tIIII\tNH:i:1\tCB:Z:AAAC-1\tNM:i:3\n",
        "read2\t16\tchr1\t301\t255\t2M1000N2M\tchr2\t201\t-300\tGGTT\t!!!!\tNH:i:2\tUB:Z:ACGT\n",
        "read3\t4\t*\t0\t0\t*\t*\t0\t0\tNN\t!!\tNH:i:0\n",
        "read4\t256\tchr1\t201\t0\t4M\t*\t0\t0\tACGT\tIIII\n",
    );

    /// Encodes one raw-deflate BGZF block (proper `BC` extra field).
    fn bgzf_block(data: &[u8]) -> Vec<u8> {
        use flate2::Compression;
        use flate2::write::DeflateEncoder;
        use std::io::Write;

        let mut compressed = Vec::new();
        {
            let mut encoder = DeflateEncoder::new(&mut compressed, Compression::fast());
            encoder.write_all(data).expect("deflate write");
            encoder.finish().expect("deflate finish");
        }
        // 18 (header with BC extra) + deflate + 8 (CRC32+ISIZE)
        let total = 18 + compressed.len() + 8;
        let bsize = (total - 1) as u16;
        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff]);
        out.extend_from_slice(&6u16.to_le_bytes());
        out.extend_from_slice(b"BC");
        out.extend_from_slice(&2u16.to_le_bytes());
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&compressed);
        out.extend_from_slice(&crc32fast::hash(data).to_le_bytes());
        out.extend_from_slice(&(data.len() as u32).to_le_bytes());
        out
    }

    /// Canonical 28-byte BGZF EOF marker block.
    fn bgzf_eof_block() -> Vec<u8> {
        vec![
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ]
    }

    /// Serializes the BAM header (magic, text, reference entries with the
    /// NUL byte included in `l_name`, as htslib writes them).
    fn bam_header() -> Vec<u8> {
        bam_header_for(HEADER_TEXT, &[("chr1", 2000), ("chr2", 2000)])
    }

    fn bam_header_for(text: &str, refs: &[(&str, u32)]) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(b"BAM\x01");
        out.extend_from_slice(&(text.len() as u32).to_le_bytes());
        out.extend_from_slice(text.as_bytes());
        out.extend_from_slice(&(refs.len() as u32).to_le_bytes());
        for (name, len) in refs {
            out.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
            out.extend_from_slice(name.as_bytes());
            out.push(0);
            out.extend_from_slice(&len.to_le_bytes());
        }
        out
    }

    /// One aux value for the fixture writer.
    enum Aux<'a> {
        Int(u32),
        Text(&'static str),
        U32Array(&'a [u32]),
    }

    /// Packs bases into BAM 4-bit encoding (first base in the high nibble).
    fn packed_seq(seq: &str) -> Vec<u8> {
        let nibble = |c: char| -> u8 {
            match c {
                '=' => 0,
                'A' => 1,
                'C' => 2,
                'G' => 4,
                'T' => 8,
                _ => 15,
            }
        };
        let mut out = Vec::with_capacity(seq.len().div_ceil(2));
        let mut chars = seq.chars();
        while let Some(first) = chars.next() {
            let second = chars.next();
            out.push(nibble(first) << 4 | second.map_or(0, nibble));
        }
        out
    }

    /// Serializes one BAM record exactly per the BAM spec; `pos` and
    /// `mate_pos` are 0-based (`-1` when unavailable).
    #[allow(clippy::too_many_arguments)] // test fixture mirrors the BAM field layout
    fn bam_record(
        name: &str,
        flag: u16,
        ref_id: i32,
        pos: i32,
        mapq: u8,
        cigar: &[(u32, u8)],
        mate_ref_id: i32,
        mate_pos: i32,
        tlen: i32,
        seq: &str,
        qual: &[u8],
        aux: &[(&str, Aux<'_>)],
    ) -> Vec<u8> {
        assert_eq!(seq.len(), qual.len(), "fixture must store equal SEQ/QUAL");
        let mut body = Vec::new();
        body.extend_from_slice(&ref_id.to_le_bytes());
        body.extend_from_slice(&pos.to_le_bytes());
        body.extend_from_slice(&[(name.len() as u8 + 1), mapq]);
        body.extend_from_slice(&0u16.to_le_bytes()); // bin
        body.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        body.extend_from_slice(&flag.to_le_bytes());
        body.extend_from_slice(&(seq.len() as i32).to_le_bytes());
        body.extend_from_slice(&mate_ref_id.to_le_bytes());
        body.extend_from_slice(&mate_pos.to_le_bytes());
        body.extend_from_slice(&tlen.to_le_bytes());
        body.extend_from_slice(name.as_bytes());
        body.push(0);
        for &(len, code) in cigar {
            body.extend_from_slice(&((len << 4) | u32::from(code)).to_le_bytes());
        }
        body.extend_from_slice(&packed_seq(seq));
        body.extend_from_slice(qual);
        for (tag, value) in aux {
            body.extend_from_slice(tag.as_bytes());
            match value {
                Aux::Int(n) => {
                    body.push(b'i');
                    body.extend_from_slice(&(*n as i32).to_le_bytes());
                }
                Aux::Text(text) => {
                    body.push(b'Z');
                    body.extend_from_slice(text.as_bytes());
                    body.push(0);
                }
                Aux::U32Array(entries) => {
                    body.extend_from_slice(b"BI");
                    body.extend_from_slice(&(entries.len() as u32).to_le_bytes());
                    for entry in *entries {
                        body.extend_from_slice(&entry.to_le_bytes());
                    }
                }
            }
        }
        let mut out = Vec::with_capacity(4 + body.len());
        out.extend_from_slice(&(body.len() as u32).to_le_bytes());
        out.extend_from_slice(&body);
        out
    }

    fn read1_record() -> Vec<u8> {
        bam_record(
            "read1",
            0,
            0,
            100,
            30,
            &[(4, 0)],
            0,
            104,
            300,
            "ACGT",
            b"IIII",
            &[
                ("NH", Aux::Int(1)),
                ("CB", Aux::Text("AAAC-1")),
                ("NM", Aux::Int(3)),
            ],
        )
    }

    fn read2_record() -> Vec<u8> {
        bam_record(
            "read2",
            16,
            0,
            300,
            255,
            &[(2, 0), (1000, 3), (2, 0)],
            1,
            200,
            -300,
            "GGTT",
            b"!!!!",
            &[("NH", Aux::Int(2)), ("UB", Aux::Text("ACGT"))],
        )
    }

    fn read3_record() -> Vec<u8> {
        bam_record(
            "read3",
            4,
            -1,
            -1,
            0,
            &[],
            -1,
            -1,
            0,
            "NN",
            b"!!",
            &[("NH", Aux::Int(0))],
        )
    }

    fn read4_record() -> Vec<u8> {
        bam_record(
            "read4",
            256,
            0,
            200,
            0,
            &[(4, 0)],
            -1,
            -1,
            0,
            "ACGT",
            b"IIII",
            &[],
        )
    }

    fn fixture_records() -> Vec<Vec<u8>> {
        vec![
            read1_record(),
            read2_record(),
            read3_record(),
            read4_record(),
        ]
    }

    /// The full uncompressed BAM payload: header plus all records.
    fn bam_payload() -> Vec<u8> {
        let mut payload = bam_header();
        for record in fixture_records() {
            payload.extend_from_slice(&record);
        }
        payload
    }

    /// The BGZF split point inside record 2, so one record spans members.
    fn bam_split() -> usize {
        bam_header().len() + read1_record().len() + 5
    }

    /// Assembles BAM bytes: payload wrapped in one or two BGZF members
    /// (splitting at `split` within the payload) plus the EOF marker.
    fn assemble_bam(records: Vec<Vec<u8>>, split: Option<usize>) -> Vec<u8> {
        let mut payload = bam_header();
        for record in &records {
            payload.extend_from_slice(record);
        }
        let mut out = Vec::new();
        match split {
            Some(cut) if cut > 0 && cut < payload.len() => {
                out.extend_from_slice(&bgzf_block(&payload[..cut]));
                out.extend_from_slice(&bgzf_block(&payload[cut..]));
            }
            _ => out.extend_from_slice(&bgzf_block(&payload)),
        }
        out.extend_from_slice(&bgzf_eof_block());
        out
    }

    /// Builds the BAM bytes equivalent to [`SAM_TEXT`], splitting the
    /// payload inside record 2 so one record spans a BGZF block boundary.
    fn bam_bytes() -> Vec<u8> {
        assemble_bam(fixture_records(), Some(bam_split()))
    }

    fn collect_records(input: Vec<u8>, kind: ReaderKind) -> Result<Vec<AlignmentRecord>> {
        let mut reader = Reader::from_stream(kind, Box::new(Cursor::new(input)))?;
        let mut scratch = Vec::new();
        let mut records = Vec::new();
        while let Some(record) = reader.next_record(&mut scratch)? {
            records.push(record);
        }
        Ok(records)
    }

    #[test]
    fn parallel_bgzf_matches_serial_decoder() {
        let bytes = bam_bytes();
        let mut parallel = Reader::from_stream_with_workers(
            ReaderKind::Bam,
            Box::new(Cursor::new(bytes.clone())),
            2,
        )
        .expect("parallel reader");
        let mut serial = Reader::from_stream(ReaderKind::Bam, Box::new(Cursor::new(bytes)))
            .expect("serial reader");
        assert_eq!(parallel.io_threads(), 3);
        assert_eq!(serial.io_threads(), 0);
        assert_eq!(parallel.header, serial.header);
        let mut left = Vec::new();
        let mut right = Vec::new();
        loop {
            let actual = parallel.next_record(&mut left).expect("parallel input");
            let expected = serial.next_record(&mut right).expect("serial input");
            assert_eq!(actual, expected);
            if actual.is_none() {
                break;
            }
        }
    }

    #[test]
    fn bgzf_fixture_round_trips_through_noodles() {
        // Independent check of the fixture writer: noodles-bgzf must
        // reproduce the exact payload across the mid-record block split.
        let payload = bam_payload();
        let mut reader = bgzf::io::Reader::new(Cursor::new(bam_bytes()));
        let mut out = Vec::new();
        reader.read_to_end(&mut out).expect("bgzf read");
        assert_eq!(out, payload);
    }

    type FlagCheck = (u16, fn(SamFlags) -> bool);

    #[test]
    fn sam_flags_each_bit() {
        let checks: [FlagCheck; 12] = [
            (0x1, SamFlags::paired),
            (0x2, SamFlags::proper_pair),
            (0x4, SamFlags::unmapped),
            (0x8, SamFlags::mate_unmapped),
            (0x10, SamFlags::reverse),
            (0x20, SamFlags::mate_reverse),
            (0x40, SamFlags::read1),
            (0x80, SamFlags::read2),
            (0x100, SamFlags::secondary),
            (0x200, SamFlags::qc_fail),
            (0x400, SamFlags::duplicate),
            (0x800, SamFlags::supplementary),
        ];
        for (bit, flag) in checks {
            assert!(flag(SamFlags(bit)), "bit {bit:#x} must read itself");
            let neighbor = flag(SamFlags(bit << 1 | bit >> 1));
            assert!(!neighbor, "bit {bit:#x} must not read neighboring flags");
        }
        assert_eq!(SamFlags(0x1 | 0x2 | 0x10 | 0x40 | 0x400).bits(), 0x453);
        assert!(!SamFlags(0).paired());
        assert!(!SamFlags(0).duplicate());
    }

    #[test]
    fn header_ref_names_and_lookup() {
        let header = Header {
            ref_names: vec!["chr1".to_string(), "chr2".to_string()],
            ..Header::default()
        };
        assert_eq!(header.ref_id("chr1"), Some(0));
        assert_eq!(header.ref_id("chr2"), Some(1));
        assert_eq!(header.ref_id("chrZ"), None);

        let sam_reader = Reader::from_stream(
            ReaderKind::Sam,
            Box::new(Cursor::new(SAM_TEXT.as_bytes().to_vec())),
        )
        .expect("sam reader");
        assert_eq!(
            sam_reader.header.ref_names,
            vec!["chr1".to_string(), "chr2".to_string()]
        );
        assert_eq!(sam_reader.header.ref_id("chr2"), Some(1));
        let bam_reader = Reader::from_stream(ReaderKind::Bam, Box::new(Cursor::new(bam_bytes())))
            .expect("bam reader");
        assert_eq!(bam_reader.header.ref_names, sam_reader.header.ref_names);
    }

    #[test]
    fn sam_and_bam_yield_identical_records() {
        let sam_records =
            collect_records(SAM_TEXT.as_bytes().to_vec(), ReaderKind::Sam).expect("sam records");
        let bam_records = collect_records(bam_bytes(), ReaderKind::Bam).expect("bam records");
        assert_eq!(sam_records.len(), 4);
        assert_eq!(sam_records, bam_records);

        let r0 = &sam_records[0];
        assert_eq!(r0.qname, "read1");
        assert_eq!(r0.ref_id, Some(0));
        assert_eq!(r0.pos, Some(100));
        assert_eq!(r0.mapq, Some(30));
        assert_eq!(r0.mate_ref_id, Some(0)); // RNEXT "="
        assert_eq!(r0.mate_pos, Some(104));
        assert_eq!(r0.tlen, 300);
        assert_eq!(r0.nh, Some(1));
        assert_eq!(r0.cb.as_deref(), Some("AAAC-1"));
        assert_eq!(r0.ub, None);

        let r1 = &sam_records[1];
        assert_eq!(r1.pos, Some(300));
        assert_eq!(r1.mapq, None); // 255 means unavailable
        let cigar = r1.cigar.as_ref().expect("spliced cigar");
        assert_eq!(
            cigar.junctions(r1.pos.expect("pos")).expect("junctions"),
            vec![(302, 1302)]
        );
        assert_eq!(r1.mate_ref_id, Some(1));
        assert_eq!(r1.mate_pos, Some(200));
        assert_eq!(r1.tlen, -300);
        assert_eq!(r1.ub.as_deref(), Some("ACGT"));

        let r2 = &sam_records[2];
        assert!(SamFlags(r2.flag).unmapped());
        assert_eq!(r2.ref_id, None);
        assert_eq!(r2.pos, None);
        assert_eq!(r2.cigar, None);
        assert_eq!(r2.nh, Some(0));

        assert!(SamFlags(sam_records[3].flag).secondary());
        assert_eq!(sam_records[3].pos, Some(200));
        assert_eq!(sam_records[3].nh, None);
    }

    #[test]
    fn long_bam_cigar_matches_sam_coverage() {
        const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n";
        const REPEATS: u32 = 32_768;
        let cigar_text = "1M1I".repeat(REPEATS as usize) + "3N2M";
        let mut words = [0x10u32, 0x11].repeat(REPEATS as usize);
        words.extend([0x33, 0x20]);
        assert!(words.len() > usize::from(u16::MAX));
        let query_len = 2 * REPEATS + 2;
        let ref_len = REPEATS + 5;
        let seq = "A".repeat(query_len as usize);
        let sam =
            format!("{HEADER}long\t0\tchr1\t101\t60\t{cigar_text}\t*\t0\t0\t{seq}\t*\tNH:i:1\n");
        let mut bam = bam_header_for(HEADER, &[("chr1", 100_000)]);
        bam.extend(bam_record(
            "long",
            0,
            0,
            100,
            60,
            &[(query_len, 4), (ref_len, 3)],
            -1,
            -1,
            0,
            &seq,
            &vec![0xff; query_len as usize],
            &[("CG", Aux::U32Array(&words)), ("NH", Aux::Int(1))],
        ));
        let sam = collect_records(sam.into_bytes(), ReaderKind::Sam).expect("SAM");
        let bam = collect_records(assemble_bam_raw(bam), ReaderKind::Bam).expect("BAM");
        assert_eq!(sam, bam);

        let cigar = bam[0].cigar.as_ref().expect("restored CIGAR");
        let blocks = cigar.aligned_blocks(100).expect("covered blocks");
        assert_eq!((blocks[0].start, blocks[0].end), (100, 101));
        let tail = blocks.last().expect("terminal match");
        assert_eq!((tail.start, tail.end), (32_871, 32_873));
        assert_eq!(cigar.covered_bases().expect("covered length"), 32_770);
    }

    #[test]
    fn malformed_bam_cg_fails_instead_of_returning_the_placeholder() {
        let encode = |span, cg| {
            bam_record(
                "broken",
                0,
                0,
                100,
                60,
                &[(4, 4), (span, 3)],
                -1,
                -1,
                0,
                "ACGT",
                &[0xff; 4],
                &[("CG", cg)],
            )
        };
        let mut truncated = encode(4, Aux::U32Array(&[0x40]));
        let count = truncated
            .windows(4)
            .position(|bytes| bytes == b"CGBI")
            .expect("CG header")
            + 4;
        truncated[count..count + 4].copy_from_slice(&2u32.to_le_bytes());
        for bad in [
            truncated,
            encode(3, Aux::U32Array(&[0x40])),
            encode(4, Aux::Int(1)),
        ] {
            let result = collect_records(assemble_bam(vec![bad], None), ReaderKind::Bam);
            assert!(matches!(result, Err(Error::Corrupt(message)) if message.contains("CG")));
        }
    }

    #[test]
    fn truncated_bam_returns_err() {
        let mut bytes = bam_bytes();
        bytes.truncate(bytes.len() - 3); // cut into the EOF marker and data
        let result = collect_records(bytes, ReaderKind::Bam);
        assert!(result.is_err(), "truncated BAM must fail, got {result:?}");
    }

    #[test]
    fn truncated_bgzf_member_returns_err() {
        // Keep the first member whole, then only a partial second member:
        // the BGZF reader must report the truncation, not a clean EOF.
        let bytes = bam_bytes();
        let second = bam_split_block_start(&bytes);
        let mut truncated = bytes[..second].to_vec();
        truncated.extend_from_slice(&bytes[second..second + 12]);
        assert!(collect_records(truncated, ReaderKind::Bam).is_err());
    }

    /// Start offset of the second BGZF member in `bytes`.
    fn bam_split_block_start(bytes: &[u8]) -> usize {
        let first = bytes
            .windows(2)
            .position(|w| w == [0x1f, 0x8b])
            .expect("member");
        // Member sizes are authoritative: walk by BSIZE from the first
        // member start instead of scanning for 0x1f8b inside deflate data.
        let bsize = u16::from_le_bytes(bytes[first + 16..first + 18].try_into().expect("2 bytes"));
        first + usize::from(bsize) + 1
    }

    #[test]
    fn zero_and_unbounded_bam_block_lengths_fail() {
        for size in [0u32, u32::MAX] {
            let mut record = read1_record();
            record[..4].copy_from_slice(&size.to_le_bytes());
            assert!(collect_records(assemble_bam(vec![record], None), ReaderKind::Bam).is_err());
        }
    }

    #[test]
    fn bam_query_length_mismatch_fails() {
        let record = bam_record(
            "bad",
            0,
            0,
            100,
            60,
            &[(10, 0)],
            -1,
            -1,
            0,
            "ACGT",
            &[0xff; 4],
            &[],
        );
        assert!(collect_records(assemble_bam(vec![record], None), ReaderKind::Bam).is_err());
    }

    #[test]
    fn corrupt_bam_block_size_returns_err() {
        // Corrupt the raw record's block_size before compression: the
        // reader must fail on the overlong read instead of panicking.
        let mut records = fixture_records();
        let mut record = records.swap_remove(0);
        let true_size = u32::from_le_bytes(record[..4].try_into().expect("4 bytes"));
        record[..4].copy_from_slice(&(true_size + 10_000).to_le_bytes());
        records.insert(0, record);
        let bytes = assemble_bam(records, None);
        assert!(collect_records(bytes, ReaderKind::Bam).is_err());
    }

    #[test]
    fn optional_tag_types_and_duplicates_fail_for_sam_and_bam() {
        for (suffix, aux, problem) in [
            ("NH:Z:1", vec![("NH", Aux::Text("1"))], "NH"),
            ("RG:i:1", vec![("RG", Aux::Int(1))], "RG"),
            (
                "NH:i:2\tNH:i:1",
                vec![("NH", Aux::Int(2)), ("NH", Aux::Int(1))],
                "duplicate optional tag NH",
            ),
            (
                "NM:i:2\tNM:i:1",
                vec![("NM", Aux::Int(2)), ("NM", Aux::Int(1))],
                "duplicate optional tag NM",
            ),
            (
                "NH:i:0",
                vec![("NH", Aux::Int(0))],
                "mapped alignment has zero NH",
            ),
        ] {
            let sam = format!("{HEADER_TEXT}r\t0\tchr1\t101\t60\t1M\t*\t0\t0\tA\tI\t{suffix}\n");
            let bam = assemble_bam(
                vec![bam_record(
                    "r",
                    0,
                    0,
                    100,
                    60,
                    &[(1, 0)],
                    -1,
                    -1,
                    0,
                    "A",
                    b"I",
                    &aux,
                )],
                None,
            );
            for (input, kind) in [(sam.into_bytes(), ReaderKind::Sam), (bam, ReaderKind::Bam)] {
                let error = collect_records(input, kind).unwrap_err().to_string();
                assert!(error.contains(problem), "{kind:?}: {error}");
            }
        }
    }

    #[test]
    fn corrupt_bam_aux_type_returns_err() {
        let mut records = fixture_records();
        let mut record = records.swap_remove(0);
        let aux = record
            .windows(2)
            .position(|w| w == b"NH")
            .expect("NH tag present");
        record[aux + 2] = b'x';
        records.insert(0, record);
        let bytes = assemble_bam(records, None);
        assert!(collect_records(bytes, ReaderKind::Bam).is_err());
    }

    #[test]
    fn corrupt_bam_reference_id_returns_err() {
        let mut record = read1_record();
        record[4..8].copy_from_slice(&7i32.to_le_bytes()); // out of range
        let bytes = assemble_bam(vec![record], None);
        assert!(collect_records(bytes, ReaderKind::Bam).is_err());
    }

    #[test]
    fn corrupt_bam_magic_returns_err() {
        let mut header = bam_header();
        header[3] = b'2';
        let mut payload = header;
        payload.extend_from_slice(&read1_record());
        let bytes = assemble_bam_raw(payload);
        assert!(collect_records(bytes, ReaderKind::Bam).is_err());
    }

    /// Assembles BAM bytes from a raw (possibly corrupt) payload.
    fn assemble_bam_raw(payload: Vec<u8>) -> Vec<u8> {
        let mut out = Vec::new();
        for block in payload.chunks(60 * 1024) {
            out.extend(bgzf_block(block));
        }
        out.extend_from_slice(&bgzf_eof_block());
        out
    }

    #[test]
    fn corrupt_sam_field_returns_err() {
        let bad = "read1\tnotanumber\tchr1\t101\t30\t50M\t*\t0\t0\t*\t*\n";
        let result = collect_records(bad.as_bytes().to_vec(), ReaderKind::Sam);
        assert!(result.is_err(), "bad FLAG must fail");
        let short = "read1\t0\tchr1\t101\t30\t50M\n";
        assert!(collect_records(short.as_bytes().to_vec(), ReaderKind::Sam).is_err());
        let bad_aux_type = "read1\t0\tchr1\t101\t30\t*\t*\t0\t0\t*\t*\tNH:f:1.5\n";
        assert!(collect_records(bad_aux_type.as_bytes().to_vec(), ReaderKind::Sam).is_err());
    }

    #[test]
    fn blank_lines_and_late_comments_are_tolerated() {
        let text = concat!(
            "@SQ\tSN:chr1\tLN:1000\n",
            "\n",
            "read1\t0\tchr1\t1\t30\t*\t*\t0\t0\t*\t*\n",
            "@PG\tID:tool\tVN:1\n",
            "\n",
            "read2\t16\tchr1\t2\t30\t*\t*\t0\t0\t*\t*\n",
        );
        let records = collect_records(text.as_bytes().to_vec(), ReaderKind::Sam).expect("records");
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].qname, "read1");
        assert_eq!(records[1].pos, Some(1));
    }

    #[test]
    fn whitespace_line_is_error() {
        let text = concat!(
            "@SQ\tSN:chr1\tLN:1000\n",
            "read1\t0\tchr1\t1\t30\t*\t*\t0\t0\t*\t*\n",
            "   \n",
        );
        assert!(collect_records(text.as_bytes().to_vec(), ReaderKind::Sam).is_err());
    }

    #[test]
    fn unknown_sam_reference_is_diagnostic_not_silent() {
        let text = concat!(
            "@SQ\tSN:chr1\tLN:1000\n",
            "read1\t0\tchrZ\t101\t30\t50M\t*\t0\t0\t*\t*\n",
        );
        let mut reader = Reader::from_stream(
            ReaderKind::Sam,
            Box::new(Cursor::new(text.as_bytes().to_vec())),
        )
        .expect("reader");
        let mut scratch = Vec::new();
        let record = reader
            .next_record(&mut scratch)
            .expect("record")
            .expect("some");
        assert_eq!(record.ref_id, None);
        assert_eq!(record.pos, Some(100));
        assert_eq!(
            reader.unknown_references(),
            &BTreeSet::from(["chrZ".to_string()])
        );
    }

    #[test]
    fn sam_mate_fields_and_aux_types() {
        let text = concat!(
            "@SQ\tSN:chr1\tLN:1000\n",
            "@SQ\tSN:chr2\tLN:1000\n",
            "r\t99\tchr1\t101\t60\t50M\tchr2\t201\t100\t*\t*\tNH:i:1\tUB:Z:AT\tNM:i:0\n",
        );
        let mut reader = Reader::from_stream(
            ReaderKind::Sam,
            Box::new(Cursor::new(text.as_bytes().to_vec())),
        )
        .expect("reader");
        let mut scratch = Vec::new();
        let record = reader
            .next_record(&mut scratch)
            .expect("record")
            .expect("some");
        assert_eq!(record.mate_ref_id, Some(1));
        assert_eq!(record.mate_pos, Some(200));
        assert_eq!(record.tlen, 100);
        assert_eq!(record.ub.as_deref(), Some("AT"));
        assert!(record.cb.is_none());
        // Unknown aux tag NM must be ignored without error.
    }

    #[test]
    fn format_detection_by_magic_bytes() {
        let sam = Reader::from_detected(Box::new(Cursor::new(SAM_TEXT.as_bytes().to_vec())))
            .expect("detected sam");
        assert_eq!(sam.kind(), ReaderKind::Sam);
        let bam = Reader::from_detected(Box::new(Cursor::new(bam_bytes()))).expect("detected bam");
        assert_eq!(bam.kind(), ReaderKind::Bam);
        assert_eq!(
            bam.header.ref_names,
            vec!["chr1".to_string(), "chr2".to_string()]
        );
        // Raw (non-BGZF) BAM is detected as BAM but reported unsupported.
        let raw = Reader::from_detected(Box::new(Cursor::new(b"BAM\x01junk".to_vec())));
        assert!(matches!(raw, Err(Error::Unsupported(_))), "{raw:?}");
    }

    #[test]
    fn open_requires_stdin_opt_in() {
        assert!(Reader::open(None, Some("sam"), false).is_err());
        assert!(Reader::open(Some(Path::new("-")), Some("bam"), false).is_err());
        assert!(Reader::open(None, Some("nope"), true).is_err());
    }

    #[test]
    fn missing_file_is_io_error() {
        let err = Reader::open(Some(Path::new("tests/tmp/does-not-exist.bam")), None, false)
            .expect_err("missing file");
        assert!(matches!(err, Error::Io(_)), "{err:?}");
    }
}

#[cfg(test)]
mod input_validation_tests {
    use super::*;

    #[test]
    fn malformed_query_and_quality_lengths_are_errors() {
        let refs = HashMap::from([("chr1".into(), 0)]);
        for fields in [
            "r\t0\tchr1\t1\t60\t10M\t*\t0\t0\tAAAA\tIIII",
            "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIII",
            "r\t0\tchr1\t1\t60\t4M\t*\t0\t0\t*\tIIII",
        ] {
            assert!(parse_sam_line(fields, &refs).is_err());
        }
        assert!(parse_sam_line("r\t0\tchr1\t1\t60\t10M\t*\t0\t0\t*\t*", &refs).is_ok());
    }
}
