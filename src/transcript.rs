//! Transcript-compatible assignment for single-end RNA alignments.

use std::{collections::HashMap, path::Path};

use crate::alignment::{AlignmentRecord, Header, SamFlags};
use crate::annotation::{
    self, AliasMap, AnnotationFormat, AnnotationLoadOptions, FeatureRecord, GroupValuePolicy,
};
use crate::cigar::{Cigar, CigarOp};
use crate::counting::Strandedness;
use crate::error::{Error, Result};
use crate::index::FeatureIndex;
use crate::interval::{Interval, Strand};

/// Gene evidence for one genomic placement or a complete set of placements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeneHit<'a> {
    /// No compatible transcript.
    #[default]
    Missing,
    /// All compatible transcripts belong to this gene.
    Unique(&'a str),
    /// Compatible transcripts belong to distinct genes.
    Ambiguous,
}

#[derive(Debug)]
struct Model {
    gene: String,
    chromosome: String,
    strand: Strand,
    exons: Vec<Interval>,
}

/// Immutable candidate index and exact, unmerged transcript exon chains.
#[derive(Debug)]
pub struct TranscriptIndex {
    index: FeatureIndex,
    models: Vec<Model>,
}

/// Reusable allocation for a transcript query.
#[derive(Default)]
pub struct TranscriptScratch {
    blocks: Vec<Interval>,
    hits: Vec<u32>,
}

impl TranscriptIndex {
    /// Load GTF exons grouped by gene and require exactly one transcript ID
    /// per exon. Apply the same optional chromosome aliases as the gene index.
    pub fn from_gtf(path: &Path, alias: Option<&AliasMap>) -> Result<Self> {
        let mut options = AnnotationLoadOptions::default();
        options.retain_gtf_attributes = false;
        options.transcript_exons = true;
        let records = annotation::parse_with_dictionary(
            path,
            AnnotationFormat::Gtf,
            "exon",
            "gene_id",
            alias,
            GroupValuePolicy::Strict,
            options,
        )?
        .records;
        Self::build(&records)
    }

    /// Index GTF exon records grouped by gene with their `transcript_id`
    /// attributes retained. Duplicate exons are collapsed.
    pub fn build(records: &[FeatureRecord]) -> Result<Self> {
        let mut parents = HashMap::new();
        let mut candidates = Vec::with_capacity(records.len());
        for record in records {
            let id = record
                .attrs
                .get("transcript_id")
                .filter(|id| !id.is_empty() && *id != ".")
                .ok_or_else(|| Error::Format("each GTF exon needs a transcript_id".into()))?;
            if record.feature_type != "exon" || record.group_id.is_empty() || record.group_id == "."
            {
                return Err(Error::Format(
                    "transcript assignment requires gene-grouped exons".into(),
                ));
            }
            let model = parents.entry(id.as_str()).or_insert_with(|| Model {
                gene: record.group_id.clone(),
                chromosome: record.chr.clone(),
                strand: record.strand,
                exons: Vec::new(),
            });
            if model.gene != record.group_id
                || model.chromosome != record.chr
                || model.strand != record.strand
            {
                return Err(Error::Format(format!(
                    "inconsistent gene, chromosome or strand for transcript {id}"
                )));
            }
            let exon = Interval::new(record.start, record.end)?;
            model.exons.push(exon);
            candidates.push(FeatureRecord {
                group_id: id.clone(),
                chr: record.chr.clone(),
                start: exon.start,
                end: exon.end,
                strand: record.strand,
                feature_type: record.feature_type.clone(),
                attrs: Default::default(),
                blocks: vec![exon],
                parents: Vec::new(),
            });
        }
        for (id, model) in &mut parents {
            model.exons.sort_unstable();
            model.exons.dedup();
            if model.exons.windows(2).any(|w| w[0].end > w[1].start) {
                return Err(Error::Format(format!(
                    "overlapping exons in transcript {id}"
                )));
            }
        }
        let index = FeatureIndex::build(&candidates)?;
        let models = index
            .feature_ids
            .iter()
            .map(|id| parents.remove(id.as_str()).expect("indexed transcript"))
            .collect();
        Ok(Self { index, models })
    }

    /// Find a gene whose transcript contains all blocks and exactly matches each
    /// CIGAR N junction. A deletion spans the reference within an exon.
    pub fn assign(
        &self,
        header: &Header,
        strand: Strandedness,
        record: &AlignmentRecord,
        scratch: &mut TranscriptScratch,
    ) -> Result<GeneHit<'_>> {
        let flags = SamFlags(record.flag);
        if flags.paired() {
            return Err(Error::Config(
                "transcript assignment requires single-end records".into(),
            ));
        }
        if flags.unmapped() || flags.supplementary() {
            return Ok(GeneHit::Missing);
        }
        let Some(id) = record.ref_id else {
            return Ok(GeneHit::Missing);
        };
        let name = header
            .ref_names
            .get(id as usize)
            .ok_or_else(|| Error::Format("unknown alignment reference".into()))?;
        let Some(chr) = self.index.chr_id(name) else {
            return Ok(GeneHit::Missing);
        };
        let start = record
            .pos
            .ok_or_else(|| Error::Format("missing alignment position".into()))?;
        let cigar = record
            .cigar
            .as_ref()
            .ok_or_else(|| Error::Format("missing alignment CIGAR".into()))?;
        splice_blocks(start, cigar, &mut scratch.blocks)?;
        if let (Some(length), Some(last)) = (header.circular_length(id), scratch.blocks.last())
            && last.end > length
        {
            return Err(Error::Unsupported(
                "transcript assignment across a circular origin".into(),
            ));
        }
        let Some(first) = scratch.blocks.first() else {
            return Ok(GeneHit::Missing);
        };
        self.index
            .query_blocks_into(chr, std::slice::from_ref(first), &mut scratch.hits);
        let required = match strand {
            Strandedness::Unstranded => None,
            Strandedness::Forward if flags.reverse() => Some(Strand::Reverse),
            Strandedness::Reverse if !flags.reverse() => Some(Strand::Reverse),
            _ => Some(Strand::Forward),
        };
        let mut gene = GeneHit::Missing;
        for &hit in &scratch.hits {
            let model = &self.models[hit as usize];
            if required.is_some_and(|strand| strand != model.strand)
                || !concordant(&scratch.blocks, &model.exons)
            {
                continue;
            }
            gene = gene.merge(GeneHit::Unique(&model.gene));
            if gene == GeneHit::Ambiguous {
                break;
            }
        }
        Ok(gene)
    }
}

impl<'a> GeneHit<'a> {
    fn merge(self, other: Self) -> Self {
        match (self, other) {
            (Self::Missing, hit) | (hit, Self::Missing) => hit,
            (Self::Unique(a), Self::Unique(b)) if a == b => Self::Unique(a),
            _ => Self::Ambiguous,
        }
    }
}

fn splice_blocks(mut pos: u64, cigar: &Cigar, out: &mut Vec<Interval>) -> Result<()> {
    out.clear();
    let mut start = pos;
    let mut covered = false;
    for &(op, len) in &cigar.0 {
        if !op.consumes_reference() {
            continue;
        }
        let next = pos
            .checked_add(u64::from(len))
            .ok_or_else(|| Error::InvalidCoordinate("alignment position overflow".into()))?;
        if op == CigarOp::N {
            if !covered {
                return Err(Error::Format(
                    "empty alignment block before a splice junction".into(),
                ));
            }
            out.push(Interval::new(start, pos)?);
            start = next;
            covered = false;
        } else if op != CigarOp::D {
            covered = true;
        }
        pos = next;
    }
    if covered {
        out.push(Interval::new(start, pos)?);
    } else if !out.is_empty() {
        return Err(Error::Format(
            "empty alignment block after a splice junction".into(),
        ));
    }
    Ok(())
}

fn concordant(blocks: &[Interval], exons: &[Interval]) -> bool {
    let first = exons.partition_point(|exon| exon.end <= blocks[0].start);
    let Some(chain) = exons[first..].get(..blocks.len()) else {
        return false;
    };
    blocks
        .iter()
        .zip(chain)
        .enumerate()
        .all(|(i, (block, exon))| {
            block.start >= exon.start
                && block.end <= exon.end
                && (i == 0 || block.start == exon.start)
                && (i + 1 == blocks.len() || block.end == exon.end)
        })
}

/// Validator and gene consensus for one read's mapped, nonsupplementary hits.
///
/// Callers group hits by read identity and check their molecular tags before
/// counting. The accumulator accepts records in any order.
#[derive(Default)]
pub struct GeneHits<'a> {
    nh: Option<u32>,
    indices: Vec<u32>,
    has_primary: bool,
    gene: GeneHit<'a>,
}

impl<'a> GeneHits<'a> {
    /// Add a hit from the same read. `HI` is optional for a single primary
    /// with `NH=1`. For multimappers, `HI` is required and is one-based.
    pub fn push(&mut self, record: &AlignmentRecord, hit: GeneHit<'a>) -> Result<()> {
        let invalid = |why: &str| Error::Format(format!("read `{}`: {why}", record.qname));
        let flags = SamFlags(record.flag);
        if flags.paired() || flags.unmapped() || flags.supplementary() {
            return Err(invalid(
                "expected a mapped nonsupplementary single-end alignment",
            ));
        }
        let nh = record
            .nh
            .filter(|&n| n > 0)
            .ok_or_else(|| invalid("missing or invalid NH"))?;
        if self.nh.is_some_and(|prior| prior != nh) {
            return Err(invalid("inconsistent NH across hits"));
        }
        let hi = match record.hi {
            Some(hi) if (1..=nh).contains(&hi) => hi,
            None if nh == 1 => 1,
            _ => {
                return Err(invalid(
                    "HI must be present and within 1..=NH for multiple hits",
                ));
            }
        };
        if !flags.secondary() && self.has_primary {
            return Err(invalid("multiple primary alignments"));
        }
        self.has_primary |= !flags.secondary();
        self.nh = Some(nh);
        self.indices.push(hi);
        self.gene = self.gene.merge(hit);
        Ok(())
    }

    /// Return the consensus only if every index is present exactly once and
    /// there is exactly one primary alignment.
    pub fn finish(mut self, qname: &str) -> Result<GeneHit<'a>> {
        self.indices.sort_unstable();
        if !self.has_primary
            || self.nh.is_none_or(|nh| self.indices.len() != nh as usize)
            || self.indices.windows(2).any(|w| w[0] == w[1])
        {
            return Err(Error::Format(format!(
                "read `{qname}`: incomplete or duplicate NH/HI set"
            )));
        }
        Ok(self.gene)
    }
}
