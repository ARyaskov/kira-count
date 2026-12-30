use super::*;

/// Derive the candidate feature set and measure geometry independently of
/// how eligible features and alternative alignment loci are weighted.
pub(super) fn overlap_candidates(
    kept: &[&AlignmentRecord],
    index: &FeatureIndex,
    header: &Header,
    cfg: &CountingConfig,
    stats: &mut Stats,
    qname: &str,
    scratch: &mut AssignmentScratch,
) -> Vec<(u32, u64)> {
    let filters = &cfg.filters;
    // 7. covered blocks per chromosome across all surviving records.
    // Both compatibility profiles test each end against the selected strand.
    let strand_blocks = (cfg.htseq_accounting || filters.featurecounts_profile)
        && cfg.strandedness != Strandedness::Unstranded;
    let mate_votes = filters.featurecounts_profile
        && cfg.unit == CountingUnit::Fragment
        && !filters.assign_to_all
        && !filters.largest_overlap
        && kept.len() > 1;
    // Without length-dependent filters the union is just a set of IDs.
    // Reuse the worker buffers and skip segment merging and length scans.
    let simple_union = cfg.mode == OverlapMode::Union
        && (!mate_votes
            || (kept.len() == 2
                && kept.iter().all(|r| {
                    let flags = SamFlags(r.flag);
                    flags.read1() != flags.read2()
                })
                && SamFlags(kept[0].flag).read1() != SamFlags(kept[1].flag).read1()))
        && !filters.largest_overlap
        && filters.min_overlap_bases <= 1
        && filters.min_feature_overlap_fraction == 0.0
        && filters.min_read_overlap_fraction == 0.0;
    scratch.candidates.clear();
    if simple_union && mate_votes {
        scratch.mate_support.resize(index.n_features(), 0);
    }
    let mut blocks_by_chr: BTreeMap<(u32, bool), Vec<Interval>> = BTreeMap::new();
    let mut unknown_ref = false;
    let mut unannotated_blocks = false;
    let mut blocks_by_record = Vec::new();
    for record in kept {
        if let Some(ref_id) = record.ref_id
            && ref_id as usize >= header.ref_names.len()
        {
            stats.warn(|| {
                format!(
                    "read `{}`: reference id {ref_id} is outside the header ({} references)",
                    qname,
                    header.ref_names.len()
                )
            });
        }
        if record.ref_id.is_none() {
            if SamFlags(record.flag).unmapped() {
                continue;
            }
            unknown_ref = true;
            unannotated_blocks |= record
                .cigar
                .as_ref()
                .is_some_and(|cigar| cigar.covered_bases().is_ok_and(|n| n > 0));
            continue;
        }
        let (Some(cigar), Some(ref_id), Some(pos)) =
            (record.cigar.as_ref(), record.ref_id, record.pos)
        else {
            continue;
        };
        // The @SQ header order and the index's sorted chromosome interning
        // are different id spaces: match the reference BY NAME. A
        // chromosome present in the header but absent from the annotation
        // contributes no features.
        if let Some(chr_id) = scratch.references.get(ref_id as usize).copied().flatten() {
            if simple_union {
                if let Err(message) = cigar.aligned_blocks_on_reference_into(
                    pos,
                    header.circular_length(ref_id),
                    &mut scratch.blocks,
                ) {
                    stats.warn(|| format!("read `{qname}`: {message}"));
                    continue;
                }
                for block in &scratch.blocks {
                    index.visit_overlaps(chr_id, block, |fid, _| {
                        let strand = index.feature_strands[fid as usize];
                        if cfg.strandedness == Strandedness::Unstranded
                            || if strand_blocks {
                                orientation_ok(record, strand, cfg.strandedness)
                            } else {
                                kept.iter()
                                    .all(|r| orientation_ok(r, strand, cfg.strandedness))
                            }
                        {
                            if mate_votes {
                                let mask = &mut scratch.mate_support[fid as usize];
                                let first = *mask == 0;
                                *mask |= if SamFlags(record.flag).read1() { 1 } else { 2 };
                                if !first {
                                    return;
                                }
                            }
                            scratch.candidates.push(fid);
                        }
                    });
                }
                continue;
            }
            match cigar.aligned_blocks_on_reference(pos, header.circular_length(ref_id)) {
                // A CIGAR without reference-covering ops (only S/I/H/P)
                // aligns zero reference bases; an empty entry would later
                // index an empty merged block list.
                Ok(mut blocks) if !blocks.is_empty() => {
                    if mate_votes
                        || filters.min_read_overlap_fraction > 0.0
                        || (filters.featurecounts_profile && filters.largest_overlap)
                    {
                        merge_segments(&mut blocks);
                        blocks_by_record.push((chr_id, blocks.clone(), *record));
                    }
                    let forward =
                        strand_blocks && orientation_ok(record, Strand::Forward, cfg.strandedness);
                    blocks_by_chr
                        .entry((chr_id, forward))
                        .or_default()
                        .extend(blocks)
                }
                Ok(_) => {}
                Err(message) => stats.warn(|| format!("read `{}`: {message}", qname)),
            }
        } else if cigar.covered_bases().is_ok_and(|n| n > 0) {
            unannotated_blocks = true;
        }
    }
    if unknown_ref {
        stats.unknown_chromosome += 1;
        if stats.unknown_chromosome == 1 {
            stats.warn(|| "reference name missing from SAM dictionary or annotation".into());
        }
    }
    // HTSeq aborts feature lookup for the entire paired unit when any
    // covered block lies on a chromosome absent from the annotation.
    if cfg.htseq_accounting && unannotated_blocks {
        return Vec::new();
    }
    if simple_union {
        scratch.candidates.sort_unstable();
        if mate_votes {
            // Multiple exons and repeated blocks on one end count as one vote.
            // Clear only the touched slots before reusing the worker scratch.
            let shared = scratch
                .candidates
                .iter()
                .any(|&id| scratch.mate_support[id as usize] == 3);
            scratch.candidates.retain(|&id| {
                let mask = std::mem::take(&mut scratch.mate_support[id as usize]);
                !shared || mask == 3
            });
        } else {
            scratch.candidates.dedup();
        }
        return scratch.candidates.iter().map(|&fid| (fid, 1)).collect();
    }
    if blocks_by_chr.is_empty()
        || (cfg.mode == OverlapMode::IntersectionStrict && unannotated_blocks)
    {
        return Vec::new();
    }

    // 6/7. strand eligibility + overlap resolution per chromosome.
    // Reduce local hit sets across all chromosomes. Empty local strict
    // intersections count even if no feature overlaps those positions.
    let mut candidate_overlaps: BTreeMap<u32, u64> = BTreeMap::new();
    let mut intersection: Option<std::collections::BTreeSet<u32>> = None;
    // Subread filters individual annotation intervals before grouping by
    // gene. A junction read can pass for one exon and fail for the next.
    let filter_exons = filters.featurecounts_profile && filters.min_feature_overlap_fraction > 0.0;
    let mut qualifying = BTreeMap::<(u32, u32, bool), Vec<Interval>>::new();
    for ((chr_id, forward), mut merged) in blocks_by_chr {
        merge_segments(&mut merged);
        if filter_exons {
            scratch.candidates.clear();
            let mut parts = std::collections::BTreeSet::new();
            for block in &merged {
                index.visit_overlaps(chr_id, block, |fid, interval| {
                    parts.insert((fid, interval));
                });
            }
            for (fid, interval) in parts {
                let covered = overlap_length(&merged, std::slice::from_ref(&interval));
                if covered as f64 / interval.len() as f64 + 1e-9
                    >= filters.min_feature_overlap_fraction
                {
                    let segments = qualifying.entry((chr_id, fid, forward)).or_default();
                    if segments.is_empty() {
                        scratch.candidates.push(fid);
                    }
                    segments.push(interval);
                }
            }
            for &fid in &scratch.candidates {
                merge_segments(
                    qualifying
                        .get_mut(&(chr_id, fid, forward))
                        .expect("qualified exon"),
                );
            }
        } else {
            index.query_blocks_into(chr_id, &merged, &mut scratch.candidates);
        }
        let segments = |fid| {
            if filter_exons {
                qualifying[&(chr_id, fid, forward)].as_slice()
            } else {
                index.segments(chr_id, fid)
            }
        };
        let eligible: Vec<(u32, &[Interval])> = scratch
            .candidates
            .drain(..)
            .filter(|fid| {
                let feature_strand = index
                    .feature_strands
                    .get(*fid as usize)
                    .copied()
                    .unwrap_or(Strand::Unknown);
                feature_strand == Strand::Unknown
                    || cfg.strandedness == Strandedness::Unstranded
                    || if strand_blocks {
                        forward == (feature_strand == Strand::Forward)
                    } else {
                        kept.iter()
                            .all(|r| orientation_ok(r, feature_strand, cfg.strandedness))
                    }
            })
            .map(|fid| (fid, segments(fid)))
            .collect();
        let hits = resolve_mode(cfg.mode, &merged, &eligible);
        if cfg.mode != OverlapMode::Union {
            let include = cfg.mode == OverlapMode::IntersectionStrict
                || eligible
                    .iter()
                    .any(|(_, segments)| overlap_length(&merged, segments) > 0);
            if include {
                let hit_set: std::collections::BTreeSet<u32> = hits.iter().copied().collect();
                intersection = Some(match intersection.take() {
                    None => hit_set,
                    Some(previous) => previous.intersection(&hit_set).copied().collect(),
                });
            }
        }
        for fid in hits {
            let overlap = overlap_length(&merged, segments(fid));
            *candidate_overlaps.entry(fid).or_insert(0) += overlap;
        }
    }

    if cfg.mode != OverlapMode::Union {
        candidate_overlaps
            .retain(|fid, _| intersection.as_ref().is_some_and(|hits| hits.contains(fid)));
    }

    // 8. overlap thresholds and selection. The read overlap fraction is
    // `overlap_bases / query_span`, where query_span sums every
    // query-consuming CIGAR operation (`M`, `I`, `S`, `=`, `X`) for the full
    // read length including soft clips and insertions
    // (see `Filters::min_read_overlap_fraction`).
    let mut query_span: u64 = 0;
    if filters.min_read_overlap_fraction > 0.0 {
        for record in kept {
            let Some(cigar) = &record.cigar else {
                continue;
            };
            match cigar.query_span() {
                // Saturating on overflow keeps a pathological CIGAR from
                // passing the threshold; real reads never approach u64.
                Ok(span) => query_span = query_span.saturating_add(span),
                Err(message) => stats.warn(|| format!("read `{}`: {message}", qname)),
            }
        }
    }
    let contribution = |chr: u32, blocks: &[Interval], record: &AlignmentRecord, fid: u32| {
        if strand_blocks
            && !orientation_ok(
                record,
                index.feature_strands[fid as usize],
                cfg.strandedness,
            )
        {
            return 0;
        }
        let segments = if filter_exons {
            qualifying
                .get(&(
                    chr,
                    fid,
                    strand_blocks && orientation_ok(record, Strand::Forward, cfg.strandedness),
                ))
                .map_or(&[][..], Vec::as_slice)
        } else {
            index.segments(chr, fid)
        };
        overlap_length(blocks, segments)
    };
    let had_candidates = !candidate_overlaps.is_empty();
    let candidates: Vec<(u32, u64)> = candidate_overlaps
        .into_iter()
        .filter(|(fid, overlap)| {
            if *overlap < filters.min_overlap_bases {
                return false;
            }
            if filters.min_read_overlap_fraction > 0.0 {
                // Count query bases separately for each mate: overlapping
                // mates contribute two observations to the query fraction.
                let read_overlap: u64 = blocks_by_record
                    .iter()
                    .map(|(chr, blocks, record)| contribution(*chr, blocks, record, *fid))
                    .sum();
                let fraction = read_overlap as f64 / query_span.max(1) as f64;
                if fraction + 1e-9 < filters.min_read_overlap_fraction {
                    return false;
                }
            }
            if !filter_exons && filters.min_feature_overlap_fraction > 0.0 {
                let feature_len: u64 = index.feature_length(*fid);
                let fraction = *overlap as f64 / feature_len.max(1) as f64;
                if fraction + 1e-9 < filters.min_feature_overlap_fraction {
                    return false;
                }
            }
            true
        })
        .collect();
    let mut candidates = candidates;
    if candidates.is_empty() && had_candidates && filters.featurecounts_profile {
        stats.overlap_length += 1;
    }
    if filters.featurecounts_profile && filters.largest_overlap {
        for (fid, overlap) in &mut candidates {
            *overlap = blocks_by_record
                .iter()
                .map(|(chr, blocks, record)| contribution(*chr, blocks, record, *fid))
                .sum();
        }
    }
    // A feature supported by both mates wins over a feature seen by
    // one mate in default featureCounts fragment assignment.
    if mate_votes && candidates.len() > 1 {
        for (fid, score) in &mut candidates {
            *score = blocks_by_record
                .iter()
                .filter(|(chr, blocks, record)| contribution(*chr, blocks, record, *fid) > 0)
                .count() as u64;
        }
    }
    if (filters.largest_overlap || mate_votes) && candidates.len() > 1 {
        let best = candidates.iter().map(|(_, o)| *o).max().unwrap_or(0);
        candidates.retain(|(_, o)| *o == best);
    }
    candidates
}

/// Whether one record's strand is consistent with a feature under a
/// protocol. Unstranded features always match.
fn orientation_ok(record: &AlignmentRecord, feature: Strand, protocol: Strandedness) -> bool {
    if feature == Strand::Unknown || protocol == Strandedness::Unstranded {
        return true;
    }
    let flags = SamFlags(record.flag);
    // Forward protocol: the read shares the feature strand; Reverse
    // protocol inverts; read2 sits opposite read1.
    let mut expected_reverse = match feature {
        Strand::Forward => false,
        Strand::Reverse => true,
        Strand::Unknown => return true,
    };
    if protocol == Strandedness::Reverse {
        expected_reverse = !expected_reverse;
    }
    if flags.read2() {
        expected_reverse = !expected_reverse;
    }
    flags.reverse() == expected_reverse
}
