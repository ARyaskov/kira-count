use super::{CountParams, Counter, FeatureIndex, InputOrder, Result, pairing, work_budget};
use std::collections::BTreeMap;

use crate::alignment::{Header, LibraryCheck, Reader, SamFlags};
use crate::counting::{Assignment, AssignmentStatus, MissingNhPolicy, SCALE};
use crate::error::Error;
use crate::transcript::{GeneHit, GeneHits, TranscriptIndex, TranscriptScratch};

pub(super) fn count_transcript_reader(
    mut reader: Reader,
    params: &CountParams,
    index: &FeatureIndex,
    transcripts: &TranscriptIndex,
    resolve_gene_hits: bool,
    order: InputOrder,
) -> Result<Counter> {
    reader.supply_sam_dictionary(&index.chromosomes);
    reader.set_library_check(LibraryCheck::SingleEnd);
    let header = reader.header.clone();
    let gene_ids: BTreeMap<&str, u32> = index
        .feature_ids
        .iter()
        .enumerate()
        .map(|(i, gene)| (gene.as_str(), i as u32))
        .collect();
    let mut counter = Counter::new_lazy(index.n_features());
    let mut scratch = TranscriptScratch::default();
    let mut add = |status, contribution: Option<u32>| {
        let stats = &mut counter.stats;
        stats.total_units += 1;
        match status {
            AssignmentStatus::Assigned => {
                stats.assigned += 1;
                stats.eligible_units += 1;
                stats.feature_assignments += 1;
            }
            AssignmentStatus::NoFeature => {
                stats.no_feature += 1;
                stats.eligible_units += 1;
            }
            AssignmentStatus::Ambiguous => {
                stats.ambiguous += 1;
                stats.eligible_units += 1;
            }
            AssignmentStatus::Filtered => stats.filtered += 1,
            AssignmentStatus::TooLowQual => stats.too_low_qual += 1,
            AssignmentStatus::NotAligned => stats.not_aligned += 1,
            AssignmentStatus::AlignmentNotUnique => stats.alignment_not_unique += 1,
        }
        counter.add(&Assignment {
            status,
            contributions: contribution.into_iter().map(|id| (id, SCALE)).collect(),
            multimapped: false,
        });
    };
    let resolve = |gene| match gene {
        GeneHit::Missing => (AssignmentStatus::NoFeature, None),
        GeneHit::Ambiguous => (AssignmentStatus::Ambiguous, None),
        GeneHit::Unique(name) => (AssignmentStatus::Assigned, Some(gene_ids[name])),
    };
    let primary_status = |record: &crate::alignment::AlignmentRecord| {
        let flags = SamFlags(record.flag);
        if flags.unmapped() {
            Some(AssignmentStatus::NotAligned)
        } else if (params.filters.skip_duplicate && flags.duplicate())
            || (params.filters.skip_qc_fail && flags.qc_fail())
        {
            Some(AssignmentStatus::Filtered)
        } else if record
            .mapq
            .is_some_and(|mapq| mapq < params.filters.min_mapq)
        {
            Some(AssignmentStatus::TooLowQual)
        } else {
            None
        }
    };
    let mut total_records = 0;
    let mut multimapping = 0;
    let mut missing_nh = 0;
    let mut duplicate = 0;
    let mut unknown = 0;
    if resolve_gene_hits {
        let budget = usize::try_from(params.memory_limit).unwrap_or(usize::MAX);
        let (_, max_buffer, _) = work_budget(1, index.n_features(), budget);
        let mut source = pairing::fragment_source_with_limits(
            reader,
            order,
            max_buffer,
            params.tmp_dir.clone(),
            params.filters.collation,
        )?;
        while let Some(fragment) = source.next_fragment()? {
            total_records += fragment.records.len() as u64;
            let mut groups: BTreeMap<Option<&str>, Vec<_>> = BTreeMap::new();
            for record in &fragment.records {
                if !SamFlags(record.flag).supplementary() {
                    groups.entry(record.rg.as_deref()).or_default().push(record);
                }
            }
            for records in groups.values() {
                if let [record] = records.as_slice()
                    && SamFlags(record.flag).unmapped()
                    && !SamFlags(record.flag).secondary()
                {
                    add(AssignmentStatus::NotAligned, None);
                    continue;
                }
                if fragment.qname == "*" || fragment.qname.is_empty() {
                    return Err(Error::Format("gene hit resolution requires a QNAME".into()));
                }
                let mut primary = None;
                let mut hits = GeneHits::default();
                for record in records {
                    if !SamFlags(record.flag).secondary() {
                        primary = Some(*record);
                    }
                    hits.push(
                        record,
                        transcripts.assign(&header, params.strandedness, record, &mut scratch)?,
                    )?;
                }
                let gene = hits.finish(&fragment.qname)?;
                let primary = primary.expect("validated hit group");
                multimapping += u64::from(records.len() > 1);
                unknown += u64::from(records.iter().any(|r| unknown_reference(r, &header, index)));
                if let Some(status) = primary_status(primary) {
                    duplicate += u64::from(
                        status == AssignmentStatus::Filtered
                            && SamFlags(primary.flag).duplicate()
                            && params.filters.skip_duplicate,
                    );
                    add(status, None);
                } else {
                    let (status, id) = resolve(gene);
                    add(status, id);
                }
            }
        }
    } else {
        let mut buffer = Vec::new();
        while let Some(record) = reader.next_record(&mut buffer)? {
            total_records += 1;
            let flags = SamFlags(record.flag);
            if flags.secondary() || flags.supplementary() {
                continue;
            }
            let multiple = record.nh.is_some_and(|nh| nh > 1);
            multimapping += u64::from(multiple);
            missing_nh += u64::from(record.nh.is_none() && !flags.unmapped());
            unknown += u64::from(unknown_reference(&record, &header, index));
            if let Some(status) = primary_status(&record) {
                duplicate += u64::from(
                    status == AssignmentStatus::Filtered
                        && flags.duplicate()
                        && params.filters.skip_duplicate,
                );
                add(status, None);
                continue;
            }
            if record.nh.is_none() && params.filters.missing_nh == MissingNhPolicy::Error {
                return Err(Error::Format(format!(
                    "read `{}`: missing NH",
                    record.qname
                )));
            }
            if multiple
                || (record.nh.is_none() && params.filters.missing_nh == MissingNhPolicy::Exclude)
            {
                add(AssignmentStatus::AlignmentNotUnique, None);
                continue;
            }
            let (status, id) =
                resolve(transcripts.assign(&header, params.strandedness, &record, &mut scratch)?);
            add(status, id);
        }
    }
    counter.stats.total_records = total_records;
    counter.stats.multimapping = multimapping;
    counter.stats.missing_nh = missing_nh;
    counter.stats.duplicate = duplicate;
    counter.stats.unknown_chromosome = unknown;
    if resolve_gene_hits {
        counter.stats.templates = Some(counter.stats.total_units);
        counter.stats.read_ends = Some(counter.stats.total_units);
    }
    Ok(counter)
}

fn unknown_reference(
    record: &crate::alignment::AlignmentRecord,
    header: &Header,
    index: &FeatureIndex,
) -> bool {
    !SamFlags(record.flag).unmapped()
        && record
            .ref_id
            .and_then(|id| header.ref_names.get(id as usize))
            .is_none_or(|name| index.chr_id(name).is_none())
}
