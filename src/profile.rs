//! Annotate observed SAM alignments. NH describes emitted hits only.
//! No statement about alignments absent from the stream is possible.

use crate::alignment::{AlignmentRecord, SamFlags, parse_sam_line};
use crate::error::{Error, Result};
use crate::pairing::{CollationLimits, NameValidator, record_bytes};
use std::collections::HashMap;
use std::io::{BufRead, Read, Write};
use std::path::Path;

struct Row {
    line: String,
    record: AlignmentRecord,
    tags: Option<(usize, usize)>,
}

type End = (u32, u64, bool);

fn coordinates(r: &AlignmentRecord) -> Result<(End, End, bool)> {
    let flags = SamFlags(r.flag);
    let (Some(reference), Some(pos), Some(mate), Some(next)) =
        (r.ref_id, r.pos, r.mate_ref_id, r.mate_pos)
    else {
        return Err(Error::Format("missing mapped mate coordinates".into()));
    };
    if flags.mate_unmapped() {
        return Err(Error::Format("contradictory mate flags".into()));
    }
    Ok((
        (reference, pos, flags.reverse()),
        (mate, next, flags.mate_reverse()),
        flags.secondary(),
    ))
}

fn annotate(rows: &mut [Row], ends: [Vec<usize>; 3]) -> Result<()> {
    for end in &ends {
        if !end.is_empty()
            && end
                .iter()
                .filter(|&&i| !SamFlags(rows[i].record.flag).secondary())
                .count()
                != 1
        {
            return Err(Error::Format("expected one primary per mapped end".into()));
        }
    }
    let [single, first, second] = ends;
    let mut hits = Vec::new();
    if !single.is_empty() {
        if !first.is_empty() || !second.is_empty() {
            return Err(Error::Format("mixed paired and unpaired alignments".into()));
        }
        hits.extend(single.into_iter().map(|i| (i, None)));
    } else if first.is_empty() || second.is_empty() {
        if first.len() + second.len() > 1 {
            return Err(Error::Format("alternative singleton loci".into()));
        }
        for i in first.into_iter().chain(second) {
            if !SamFlags(rows[i].record.flag).mate_unmapped() {
                return Err(Error::Format("mapped mate is absent".into()));
            }
            hits.push((i, None));
        }
    } else {
        let mut mates = HashMap::new();
        for j in second {
            let (a, b, secondary) = coordinates(&rows[j].record)?;
            if mates.insert((b, a, secondary), j).is_some() {
                return Err(Error::Format("ambiguous reciprocal mates".into()));
            }
        }
        for i in first {
            let j = mates
                .remove(&coordinates(&rows[i].record)?)
                .ok_or_else(|| Error::Format("nonreciprocal mates".into()))?;
            hits.push((i, Some(j)));
        }
        if !mates.is_empty() {
            return Err(Error::Format("missing reciprocal mate".into()));
        }
    }
    let nh = hits.len();
    let mut available = vec![true; nh + 1];
    // Reserve existing indices before assigning missing ones. SAM order can
    // differ from hit order, and either mate can carry the only known HI.
    for &(i, j) in &hits {
        let mut hi = None;
        for k in [Some(i), j].into_iter().flatten() {
            let r = &rows[k].record;
            if r.nh.is_some_and(|n| n as usize != nh) {
                return Err(Error::Format("NH disagrees with emitted alignments".into()));
            }
            if let Some(h) = r.hi {
                if h == 0 || h as usize > nh || hi.is_some_and(|x| x != h) {
                    return Err(Error::Format("invalid or conflicting HI".into()));
                }
                hi = Some(h);
            }
        }
        if let Some(h) = hi
            && !std::mem::replace(&mut available[h as usize], false)
        {
            return Err(Error::Format("duplicate HI".into()));
        }
    }
    let mut free = (1..=nh).filter(|&h| available[h]);
    for (i, j) in hits {
        let hi = rows[i]
            .record
            .hi
            .or_else(|| j.and_then(|k| rows[k].record.hi))
            .map(|h| h as usize)
            .unwrap_or_else(|| free.next().expect("one slot per hit"));
        for k in [Some(i), j].into_iter().flatten() {
            rows[k].tags = Some((nh, hi));
        }
    }
    Ok(())
}

fn emit(rows: &mut Vec<Row>, out: &mut impl Write) -> Result<()> {
    let mut groups: HashMap<Option<String>, [Vec<usize>; 3]> = HashMap::new();
    for (i, row) in rows.iter().enumerate() {
        let r = &row.record;
        let f = SamFlags(r.flag);
        if (f.paired() && f.read1() == f.read2()) || (!f.paired() && (f.read1() || f.read2())) {
            return Err(Error::Format("inconsistent read end flags".into()));
        }
        if !f.unmapped() && !f.supplementary() {
            let end = if f.read1() {
                1
            } else if f.read2() {
                2
            } else {
                0
            };
            groups.entry(r.rg.clone()).or_default()[end].push(i);
        }
    }
    for ends in groups.into_values() {
        annotate(rows, ends)?;
    }
    for row in rows.drain(..) {
        write!(out, "{}", row.line)?;
        if let Some((nh, hi)) = row.tags {
            if row.record.nh.is_none() {
                write!(out, "\tNH:i:{nh}")?;
            }
            if row.record.hi.is_none() {
                write!(out, "\tHI:i:{hi}")?;
            }
        }
        writeln!(out)?;
    }
    Ok(())
}

/// Stream name-collated SAM, preserving row order and unrelated tags.
/// Discard the output on any error. Final disk-backed QNAME validation can
/// detect a repeated name after output has started. Check FASTA identity
/// separately when the reference is available.
pub fn tag_observed_loci(
    mut input: impl BufRead,
    mut out: impl Write,
    budget: usize,
    tmp_dir: Option<&Path>,
    limits: CollationLimits,
) -> Result<()> {
    let mut refs = HashMap::new();
    let mut names = NameValidator::new(tmp_dir, limits.max_temporary_bytes)?;
    let mut rows: Vec<Row> = Vec::new();
    let mut bytes = 0usize;
    let cap = limits.max_bytes_per_template.unwrap_or(budget.max(1 << 20));
    loop {
        let mut line = String::new();
        if input
            .by_ref()
            .take(cap.saturating_add(1) as u64)
            .read_line(&mut line)?
            == 0
        {
            break;
        }
        if line.len() > cap {
            return Err(Error::Config("SAM line exceeds template budget".into()));
        }
        line.truncate(line.trim_end_matches(['\r', '\n']).len());
        if line.starts_with('@') {
            if !rows.is_empty() {
                return Err(Error::Format("late SAM header".into()));
            }
            if line.starts_with("@SQ\t") {
                let mut sn = line.split('\t').filter_map(|s| s.strip_prefix("SN:"));
                let name = sn
                    .next()
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::Format("missing SN".into()))?;
                if sn.next().is_some() || refs.insert(name.to_owned(), refs.len() as u32).is_some()
                {
                    return Err(Error::Format("duplicate SN".into()));
                }
            }
            writeln!(out, "{line}")?;
            continue;
        }
        let (record, unknown) = parse_sam_line(&line, &refs)?;
        if record.qname.is_empty()
            || record.qname == "*"
            || !unknown.is_empty()
            || (!SamFlags(record.flag).unmapped()
                && (record.ref_id.is_none() || record.pos.is_none()))
            || line
                .split('\t')
                .skip(11)
                .any(|s| s.starts_with("XA:") || s.is_empty())
        {
            return Err(Error::Format(
                "missing QNAME, invalid reference or unsupported alternative tag".into(),
            ));
        }
        if rows.first().is_none_or(|r| r.record.qname != record.qname) {
            emit(&mut rows, &mut out)?;
            names.insert(&record.qname)?;
            bytes = 0;
        }
        bytes = bytes
            .saturating_add(record_bytes(&record))
            .saturating_add(line.capacity())
            .saturating_add(256);
        limits.check(&record.qname, rows.len() + 1, bytes, budget)?;
        rows.push(Row {
            line,
            record,
            tags: None,
        });
    }
    names.validate(budget)?;
    emit(&mut rows, &mut out)?;
    out.flush()?;
    Ok(())
}
