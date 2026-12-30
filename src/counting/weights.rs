use super::*;

pub(super) struct Multiplicity {
    pub(super) nh: i128,
    pub(super) multimapping: bool,
    pub(super) htseq_multimapped: bool,
}

/// Apply the resolved assignment and mapping policies to eligible features.
pub(super) fn weight_candidates(
    candidates: Vec<(u32, u64)>,
    plan: CountingPlan<'_>,
    stats: &mut Stats,
    fragment: &Fragment,
    header: &Header,
    multiplicity: Multiplicity,
) -> Assignment {
    let Multiplicity {
        nh: nh_effective,
        multimapping,
        htseq_multimapped,
    } = multiplicity;
    // 9. distinct meta-features only (fids already deduplicated).

    let cfg = plan.config;
    let policy = plan.policy;
    let ambiguous = candidates.len() > 1;
    let report = ambiguous
        && (policy.assignment == FeatureAssignmentPolicy::None || policy.report_ambiguous);
    stats.ambiguous += u64::from(report);
    let mapping_divisor = if matches!(
        policy.mapping,
        MultimappingPolicy::Fractional | MultimappingPolicy::Loci
    ) {
        nh_effective
    } else {
        1
    };
    let assignment = if multimapping && policy.random_multimapper {
        FeatureAssignmentPolicy::Random
    } else {
        policy.assignment
    };
    let divisor = mapping_divisor
        * if assignment == FeatureAssignmentPolicy::Fractional {
            candidates.len() as i128
        } else {
            1
        };
    let weight = SCALE / divisor;
    let contributions: Vec<_> = match assignment {
        FeatureAssignmentPolicy::None if ambiguous => Vec::new(),
        FeatureAssignmentPolicy::Random => {
            let picked = random_pick(
                fragment,
                header,
                cfg.seed,
                candidates.len(),
                stats.total_units,
            );
            vec![(candidates[picked].0, weight)]
        }
        _ => candidates.iter().map(|(fid, _)| (*fid, weight)).collect(),
    };
    if SCALE % divisor != 0 {
        stats.rounding_loss_upper_bound += contributions.len() as u64;
    }
    stats.feature_assignments += if weight > 0 {
        contributions.len() as u64
    } else {
        0
    };
    stats.assigned += u64::from(!contributions.is_empty() && weight > 0);
    Assignment {
        status: if contributions.is_empty() || (report && policy.ambiguous_status) {
            AssignmentStatus::Ambiguous
        } else {
            AssignmentStatus::Assigned
        },
        contributions,
        multimapped: htseq_multimapped,
    }
}

/// Hash the logical unit independently of mate order, worker scheduling
/// and the numeric order of the reference dictionary.
fn random_pick(fragment: &Fragment, header: &Header, seed: u64, n: usize, ordinal: u64) -> usize {
    let mut state = seed ^ fnv1a(fragment.qname.as_bytes());
    if fragment.qname == "*" {
        // Direct calls to assign() do not pass through the input reader.
        state ^= ordinal;
    }
    for r in &fragment.records {
        let mut key = r.pos.unwrap_or(u64::MAX);
        key ^= u64::from(r.flag & 0xc0) << 48;
        // Hit indices may be synthesized in encounter order.
        key ^= u64::from(r.flag & 0x910) << 32;
        if let Some(rg) = &r.rg {
            key ^= fnv1a(rg.as_bytes()).rotate_left(7);
        }
        if let Some(name) = r.ref_id.and_then(|id| header.ref_names.get(id as usize)) {
            key ^= fnv1a(name.as_bytes()).rotate_left(31);
        }
        state = state.wrapping_add(splitmix64(&mut key));
    }
    let value = splitmix64(&mut state);
    (value % n as u64) as usize
}

fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325;
    for byte in bytes {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}
