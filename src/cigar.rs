//! CIGAR parsing and aligned-block derivation.
//!
//! Coordinates are 0-based. Reference-consuming operations are `M`, `D`,
//! `N`, `=` and `X`; query-consuming operations are `M`, `I`, `S`, `=` and
//! `X`. Only `M`, `=` and `X` cover reference bases, so `D` and `N` split
//! aligned blocks, and `N` yields a splice junction.

use crate::error::{Error, Result};
use crate::interval::{Interval, merge_segments};

/// A single CIGAR operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CigarOp {
    /// Alignment match or mismatch (SAM `M`).
    M,
    /// Insertion to the reference.
    I,
    /// Deletion from the reference.
    D,
    /// Skipped region from the reference (splice).
    N,
    /// Soft clipping.
    S,
    /// Hard clipping.
    H,
    /// Padding.
    P,
    /// Sequence match.
    Eq,
    /// Sequence mismatch.
    X,
}

impl CigarOp {
    /// SAM character for this operation.
    pub fn from_char(c: char) -> Option<Self> {
        match c {
            'M' => Some(Self::M),
            'I' => Some(Self::I),
            'D' => Some(Self::D),
            'N' => Some(Self::N),
            'S' => Some(Self::S),
            'H' => Some(Self::H),
            'P' => Some(Self::P),
            '=' => Some(Self::Eq),
            'X' => Some(Self::X),
            _ => None,
        }
    }

    /// BAM operation code (`0..=8`).
    pub fn from_bam_code(code: u8) -> Option<Self> {
        match code {
            0 => Some(Self::M),
            1 => Some(Self::I),
            2 => Some(Self::D),
            3 => Some(Self::N),
            4 => Some(Self::S),
            5 => Some(Self::H),
            6 => Some(Self::P),
            7 => Some(Self::Eq),
            8 => Some(Self::X),
            _ => None,
        }
    }

    /// Whether the operation advances the reference position.
    pub fn consumes_reference(self) -> bool {
        matches!(self, Self::M | Self::D | Self::N | Self::Eq | Self::X)
    }

    /// Whether the operation advances the query position.
    pub fn consumes_query(self) -> bool {
        matches!(self, Self::M | Self::I | Self::S | Self::Eq | Self::X)
    }
}

/// A parsed CIGAR: a nonempty sequence of `(operation, length)` pairs.
///
/// The empty CIGAR represents a record without an alignment (`*` in SAM)
/// and is accepted by the constructors but rejected by [`Cigar::validate`].
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Cigar(pub Vec<(CigarOp, u32)>);

impl Cigar {
    /// Parses a SAM CIGAR string such as `50M2D50M`; `*` yields the empty
    /// CIGAR. Lengths must be in `1..=u32::MAX`.
    pub fn parse_sam(text: &str) -> Result<Self> {
        if text == "*" {
            return Ok(Self(Vec::new()));
        }
        let mut ops = Vec::new();
        let mut value: u64 = 0;
        let mut digits = false;
        for c in text.chars() {
            if c.is_ascii_digit() {
                digits = true;
                value = value
                    .checked_mul(10)
                    .and_then(|v| v.checked_add(u64::from(c as u8 - b'0')))
                    .ok_or_else(|| Error::Corrupt("CIGAR length literal overflows".to_string()))?;
            } else if let Some(op) = CigarOp::from_char(c) {
                if !digits {
                    return Err(Error::Format(format!(
                        "CIGAR operation `{c}` is missing its length"
                    )));
                }
                let length = u32::try_from(value)
                    .map_err(|_| Error::Corrupt(format!("CIGAR length {value} exceeds u32")))?;
                if length == 0 {
                    return Err(Error::Format(
                        "CIGAR operations must have nonzero length".to_string(),
                    ));
                }
                ops.push((op, length));
                value = 0;
                digits = false;
            } else {
                return Err(Error::Format(format!("invalid CIGAR character `{c}`")));
            }
        }
        if digits {
            return Err(Error::Format(
                "CIGAR ends with digits and no operation".to_string(),
            ));
        }
        if ops.is_empty() {
            return Err(Error::Format("CIGAR is empty".to_string()));
        }
        Ok(Self(ops))
    }

    /// Builds a CIGAR from BAM `(length, op-code)` pairs (`0..=8`).
    pub fn from_bam(entries: &[(u32, u8)]) -> Result<Self> {
        let mut ops = Vec::with_capacity(entries.len());
        for &(length, code) in entries {
            let op = CigarOp::from_bam_code(code)
                .ok_or_else(|| Error::Corrupt(format!("invalid BAM CIGAR op code {code}")))?;
            if length == 0 {
                return Err(Error::Format(
                    "BAM CIGAR operations must have nonzero length".to_string(),
                ));
            }
            ops.push((op, length));
        }
        Ok(Self(ops))
    }

    /// Validates structure: nonempty, nonzero lengths, and reference/query
    /// consumption sums representable without overflow.
    pub fn validate(&self) -> Result<()> {
        if self.0.is_empty() {
            return Err(Error::Format("CIGAR is empty".to_string()));
        }
        for &(_, length) in &self.0 {
            if length == 0 {
                return Err(Error::Format(
                    "CIGAR contains a zero-length operation".to_string(),
                ));
            }
        }
        let _ = self.reference_span()?;
        let _ = self.query_span()?;
        Ok(())
    }

    fn checked_sum(&self, f: impl Fn(CigarOp) -> bool) -> Result<u64> {
        self.0
            .iter()
            .filter(|(op, _)| f(*op))
            .try_fold(0u64, |acc, &(_, len)| {
                acc.checked_add(u64::from(len))
                    .ok_or_else(|| Error::Corrupt("CIGAR consumption overflows u64".to_string()))
            })
    }

    /// Total reference bases consumed (`M D N = X`), checked.
    pub fn reference_span(&self) -> Result<u64> {
        self.checked_sum(CigarOp::consumes_reference)
    }

    /// Total query bases consumed (`M I S = X`), checked.
    pub fn query_span(&self) -> Result<u64> {
        self.checked_sum(CigarOp::consumes_query)
    }

    /// Total aligned (covered) bases: `M = X` lengths, checked.
    pub fn covered_bases(&self) -> Result<u64> {
        self.checked_sum(|op| matches!(op, CigarOp::M | CigarOp::Eq | CigarOp::X))
    }

    /// Covered reference blocks as 0-based half-open intervals.
    ///
    /// Consecutive `M`/`=`/`X` operations form one block; any other
    /// operation closes the current block, and `D`/`N` additionally advance
    /// the reference position without coverage.
    pub fn aligned_blocks(&self, ref_start: u64) -> Result<Vec<Interval>> {
        let mut blocks = Vec::new();
        self.aligned_blocks_into(ref_start, &mut blocks)?;
        Ok(blocks)
    }

    /// Covered blocks on a linear or circular reference. A circular length
    /// projects covered coordinates modulo that length and coalesces duplicate
    /// reference bases covered in multiple revolutions.
    pub fn aligned_blocks_on_reference(
        &self,
        ref_start: u64,
        circular_length: Option<u64>,
    ) -> Result<Vec<Interval>> {
        let mut blocks = Vec::new();
        self.aligned_blocks_on_reference_into(ref_start, circular_length, &mut blocks)?;
        Ok(blocks)
    }

    pub(crate) fn aligned_blocks_on_reference_into(
        &self,
        ref_start: u64,
        circular_length: Option<u64>,
        blocks: &mut Vec<Interval>,
    ) -> Result<()> {
        if let Some(length) = circular_length
            && ref_start >= length
        {
            return Err(Error::InvalidCoordinate(format!(
                "alignment start {ref_start} is outside circular reference length {length}"
            )));
        }
        self.aligned_blocks_into(ref_start, blocks)?;
        let Some(length) = circular_length else {
            return Ok(());
        };
        let mut projected = false;
        let original_len = blocks.len();
        for i in 0..original_len {
            let block = blocks[i];
            if block.end <= length {
                continue;
            }
            projected = true;
            if block.len() >= length {
                blocks.clear();
                blocks.push(Interval::new(0, length)?);
                return Ok(());
            }
            let start = block.start % length;
            let first_len = block.len().min(length - start);
            blocks[i] = Interval::new(start, start + first_len)?;
            if first_len < block.len() {
                blocks.push(Interval::new(0, block.len() - first_len)?);
            }
        }
        if projected {
            merge_segments(blocks);
        }
        Ok(())
    }

    pub(crate) fn aligned_blocks_into(
        &self,
        ref_start: u64,
        blocks: &mut Vec<Interval>,
    ) -> Result<()> {
        blocks.clear();
        let mut open: Option<(u64, u64)> = None;
        let mut pos = ref_start;
        for &(op, length) in &self.0 {
            let advance = |pos: &mut u64, len: u32| -> Result<()> {
                *pos = pos.checked_add(u64::from(len)).ok_or_else(|| {
                    Error::Corrupt("reference position overflows u64".to_string())
                })?;
                Ok(())
            };
            match op {
                CigarOp::M | CigarOp::Eq | CigarOp::X => {
                    let end = pos.checked_add(u64::from(length)).ok_or_else(|| {
                        Error::Corrupt("reference position overflows u64".to_string())
                    })?;
                    match &mut open {
                        Some(block) => block.1 = end,
                        None => open = Some((pos, end)),
                    }
                    pos = end;
                }
                CigarOp::D | CigarOp::N => {
                    if let Some(block) = open.take() {
                        blocks.push(Interval::new(block.0, block.1)?);
                    }
                    advance(&mut pos, length)?;
                }
                CigarOp::I | CigarOp::S | CigarOp::H | CigarOp::P => {
                    if let Some(block) = open.take() {
                        blocks.push(Interval::new(block.0, block.1)?);
                    }
                }
            }
        }
        if let Some(block) = open.take() {
            blocks.push(Interval::new(block.0, block.1)?);
        }
        Ok(())
    }

    /// Splice junctions in 0-based half-open coordinates: `donor` is the
    /// intron start (the end of the upstream exon — one past the last
    /// covered reference base before the `N`) and `acceptor` is the intron
    /// end (the first covered reference base after the skipped block).
    pub fn junctions(&self, ref_start: u64) -> Result<Vec<(u64, u64)>> {
        let mut junctions = Vec::new();
        let mut pos = ref_start;
        for &(op, length) in &self.0 {
            if op == CigarOp::N {
                let acceptor = pos.checked_add(u64::from(length)).ok_or_else(|| {
                    Error::Corrupt("reference position overflows u64".to_string())
                })?;
                junctions.push((pos, acceptor));
                pos = acceptor;
            } else if op.consumes_reference() {
                pos = pos.checked_add(u64::from(length)).ok_or_else(|| {
                    Error::Corrupt("reference position overflows u64".to_string())
                })?;
            }
        }
        Ok(junctions)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blocks(text: &str, ref_start: u64) -> Vec<Interval> {
        Cigar::parse_sam(text)
            .expect("valid CIGAR")
            .aligned_blocks(ref_start)
            .expect("blocks")
    }

    #[test]
    fn simple_match_block() {
        let cigar = Cigar::parse_sam("50M").expect("parse");
        assert_eq!(
            blocks("50M", 100),
            vec![Interval::new(100, 150).expect("iv")]
        );
        assert_eq!(cigar.reference_span().expect("span"), 50);
        assert_eq!(cigar.covered_bases().expect("covered"), 50);
        assert!(cigar.junctions(100).expect("junctions").is_empty());
        cigar.validate().expect("valid");
    }

    #[test]
    fn deletion_splits_blocks_without_coverage() {
        let cigar = Cigar::parse_sam("50M2D50M").expect("parse");
        assert_eq!(
            blocks("50M2D50M", 0),
            vec![
                Interval::new(0, 50).expect("iv"),
                Interval::new(52, 102).expect("iv")
            ]
        );
        assert_eq!(cigar.reference_span().expect("span"), 102);
        assert_eq!(cigar.covered_bases().expect("covered"), 100);
    }

    #[test]
    fn splice_yields_junction_and_split_blocks() {
        let cigar = Cigar::parse_sam("30M1000N20M").expect("parse");
        assert_eq!(
            blocks("30M1000N20M", 100),
            vec![
                Interval::new(100, 130).expect("iv"),
                Interval::new(1130, 1150).expect("iv")
            ]
        );
        assert_eq!(cigar.junctions(100).expect("junctions"), vec![(130, 1130)]);
        assert_eq!(cigar.reference_span().expect("span"), 1050);
    }

    #[test]
    fn multiple_junctions_use_half_open_coordinates() {
        let cigar = Cigar::parse_sam("10M20N10M30N5M").expect("parse");
        // donor = intron start (upstream exon end); acceptor = intron end
        // (first covered base after the skipped block).
        assert_eq!(
            cigar.junctions(0).expect("junctions"),
            vec![(10, 30), (40, 70)]
        );
    }

    #[test]
    fn soft_clip_and_insertion() {
        let cigar = Cigar::parse_sam("5S45M3I20M").expect("parse");
        assert_eq!(
            blocks("5S45M3I20M", 0),
            vec![
                Interval::new(0, 45).expect("iv"),
                Interval::new(45, 65).expect("iv")
            ]
        );
        assert_eq!(cigar.reference_span().expect("span"), 65);
        assert_eq!(cigar.covered_bases().expect("covered"), 65);
        assert_eq!(cigar.query_span().expect("query"), 73);
    }

    #[test]
    fn hard_clip_consumes_nothing() {
        let cigar = Cigar::parse_sam("10H50M").expect("parse");
        assert_eq!(blocks("10H50M", 7), vec![Interval::new(7, 57).expect("iv")]);
        assert_eq!(cigar.reference_span().expect("span"), 50);
        assert_eq!(cigar.query_span().expect("query"), 50);
    }

    #[test]
    fn sequence_match_and_mismatch_cover() {
        let cigar = Cigar::parse_sam("10=5X").expect("parse");
        assert_eq!(blocks("10=5X", 0), vec![Interval::new(0, 15).expect("iv")]);
        assert_eq!(cigar.covered_bases().expect("covered"), 15);
        assert_eq!(cigar.reference_span().expect("span"), 15);
    }

    #[test]
    fn padding_and_insertions_close_blocks() {
        let cigar = Cigar::parse_sam("10M5P10M").expect("parse");
        assert_eq!(
            blocks("10M5P10M", 0),
            vec![
                Interval::new(0, 10).expect("iv"),
                Interval::new(10, 20).expect("iv")
            ]
        );
        assert_eq!(cigar.covered_bases().expect("covered"), 20);
    }

    #[test]
    fn malformed_cigars_are_rejected() {
        for text in [
            "", "50", "0M", "50M0D", "50Q", "M50", "50m", "50M2Q", "-3M", "50 M",
        ] {
            assert!(
                Cigar::parse_sam(text).is_err(),
                "expected rejection of `{text}`"
            );
        }
        // Empty CIGAR (from `*`) is constructible but fails validation.
        let empty = Cigar::parse_sam("*").expect("star");
        assert!(empty.aligned_blocks(0).expect("blocks").is_empty());
        assert_eq!(empty.reference_span().expect("span"), 0);
        assert!(empty.validate().is_err());
    }

    #[test]
    fn overflowing_lengths_are_rejected() {
        assert!(Cigar::parse_sam("4294967296M").is_err());
        assert!(Cigar::parse_sam("99999999999999999999M").is_err());
        // A representable maximum length still parses and sums safely.
        let cigar = Cigar::parse_sam("4294967295M").expect("parse");
        assert_eq!(cigar.covered_bases().expect("covered"), 4_294_967_295);
    }

    #[test]
    fn bam_codes_round_trip() {
        let entries: Vec<(u32, u8)> = vec![(50, 0), (2, 2), (50, 0)];
        let cigar = Cigar::from_bam(&entries).expect("from_bam");
        assert_eq!(cigar, Cigar::parse_sam("50M2D50M").expect("parse"));
        assert!(Cigar::from_bam(&[(1, 9)]).is_err());
        assert!(Cigar::from_bam(&[(0, 0)]).is_err());
        assert!(Cigar::from_bam(&[]).expect("empty").0.is_empty());
    }

    #[test]
    fn long_cigar_alternating_match_and_deletion() {
        // 10_000 blocks of one aligned base separated by one deleted base.
        let entries: Vec<(u32, u8)> = (0..10_000)
            .flat_map(|_| [(1u32, 0u8), (1u32, 2u8)])
            .collect();
        let cigar = Cigar::from_bam(&entries).expect("from_bam");
        let aligned = cigar.aligned_blocks(0).expect("blocks");
        assert_eq!(aligned.len(), 10_000);
        assert_eq!(aligned[0], Interval::new(0, 1).expect("iv"));
        assert_eq!(aligned[1], Interval::new(2, 3).expect("iv"));
        assert_eq!(cigar.reference_span().expect("span"), 20_000);
        assert_eq!(cigar.covered_bases().expect("covered"), 10_000);
        cigar.validate().expect("valid");
    }
}

#[test]
fn reused_blocks_do_not_leak_across_spliced_reads_or_overflow() {
    let cigar = Cigar::parse_sam("5M10N3M").unwrap();
    let mut blocks = Vec::new();
    cigar.aligned_blocks_into(10, &mut blocks).unwrap();
    assert_eq!(blocks.len(), 2);
    assert!(
        cigar
            .aligned_blocks_into(u64::MAX - 6, &mut blocks)
            .is_err()
    );
    Cigar::parse_sam("4M")
        .unwrap()
        .aligned_blocks_into(100, &mut blocks)
        .unwrap();
    assert_eq!(blocks, [Interval::new(100, 104).unwrap()]);
}
