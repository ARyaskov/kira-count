use kira_count::alignment::Reader;
use kira_count::pairing::{InputOrder, fragment_source};

fn input(names: &[&str]) -> Reader {
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10000\n");
    for name in names {
        sam.push_str(&format!(
            "{name}\t0\tchr1\t1\t30\t4M\t*\t0\t0\tAAAA\tIIII\n"
        ));
    }
    let path = std::env::temp_dir().join(format!(
        "kira-names-{}-{:?}.sam",
        std::process::id(),
        std::thread::current().id()
    ));
    std::fs::write(&path, sam).unwrap();
    let reader = Reader::open(Some(&path), Some("sam"), false).unwrap();
    std::fs::remove_file(path).unwrap();
    reader
}

#[test]
fn anonymous_records_are_independent_with_external_grouping() {
    let names = vec!["*"; 400];
    for order in [InputOrder::Name, InputOrder::Unsorted, InputOrder::Pos] {
        let mut source = fragment_source(input(&names), order, 512, None).unwrap();
        let mut count = 0;
        while let Some(fragment) = source.next_fragment().unwrap() {
            assert_eq!(fragment.qname, "*");
            assert_eq!(fragment.records.len(), 1);
            assert_eq!(fragment.records[0].qname, "*");
            count += 1;
        }
        assert_eq!(count, names.len());
        assert_eq!(source.record_counts(), (400, 400));
    }
}

#[test]
fn external_name_validation_detects_reopened_groups() {
    let mut source =
        fragment_source(input(&["a", "b", "c", "a"]), InputOrder::Name, 24, None).unwrap();
    assert_eq!(source.next_fragment().unwrap().unwrap().qname, "a");
    assert_eq!(source.next_fragment().unwrap().unwrap().qname, "b");
    assert_eq!(source.next_fragment().unwrap().unwrap().qname, "c");
    assert!(
        source
            .next_fragment()
            .unwrap_err()
            .to_string()
            .contains("more than one group")
    );
}

#[test]
fn name_validation_with_small_budget_accepts_distinct_groups() {
    let mut source = fragment_source(input(&["a", "b", "c"]), InputOrder::Name, 24, None).unwrap();
    let mut count = 0;
    while source.next_fragment().unwrap().is_some() {
        count += 1;
    }
    assert_eq!(count, 3);
}
