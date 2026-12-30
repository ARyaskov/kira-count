use kira_count::{compatibility::featurecounts_config, counting::CountingUnit};

#[test]
fn featurecounts_library_resolves_same_units_as_cli() {
    for (paired, pairs, expected) in [
        (false, false, CountingUnit::Alignment),
        (true, false, CountingUnit::Alignment),
        (true, true, CountingUnit::Fragment),
    ] {
        let config = featurecounts_config(paired, 0, pairs, false, false, false).unwrap();
        assert_eq!(config.unit, expected);
    }
}

#[test]
fn independent_policies_drive_output_and_override_legacy_flags() {
    use kira_count::counting::{
        CountingConfig, FeatureAssignmentPolicy as A, MultimappingPolicy as M, NonUnique,
    };
    let mut cfg = CountingConfig {
        nonunique: NonUnique::Fraction,
        ..Default::default()
    };
    let policy = cfg.resolved_policy();
    assert_eq!((policy.mapping, policy.assignment), (M::All, A::Fractional));
    assert!(policy.fractional());
    cfg.filters.assignment_policy = Some(A::All);
    cfg.filters.multimapping_policy = Some(M::None);
    assert!(!cfg.resolved_policy().fractional());
    cfg.filters.multimapping_policy = Some(M::Loci);
    assert!(cfg.resolved_policy().fractional());
}
