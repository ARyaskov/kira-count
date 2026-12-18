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
