use kira_count::alignment::{LibraryCheck, Reader};
use std::io::Cursor;

#[test]
fn validates_library_layout_during_streaming() {
    let single = b"@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t101\t30\t4M\t*\t0\t0\tACGT\tIIII\n";
    let paired = b"@SQ\tSN:chr1\tLN:1000\nr1\t99\tchr1\t101\t30\t4M\t=\t201\t104\tACGT\tIIII\n";
    // Test through the public reader API using a file containing the same
    // SAM bytes that can arrive from stdin.
    let base = std::env::temp_dir().join(format!("kira-library-{}", std::process::id()));
    std::fs::write(&base, Cursor::new(single).into_inner()).unwrap();
    let mut reader = Reader::open(Some(&base), Some("sam"), false).unwrap();
    reader.set_library_check(LibraryCheck::RequiresPaired);
    let mut scratch = Vec::new();
    assert!(reader.next_record(&mut scratch).unwrap().is_some());
    assert!(
        reader
            .next_record(&mut scratch)
            .unwrap_err()
            .to_string()
            .contains("no paired-end reads")
    );
    std::fs::write(&base, paired).unwrap();
    let mut reader = Reader::open(Some(&base), Some("sam"), false).unwrap();
    reader.set_library_check(LibraryCheck::SingleEnd);
    assert!(
        reader
            .next_record(&mut scratch)
            .unwrap_err()
            .to_string()
            .contains("paired-end reads were detected")
    );
    std::fs::remove_file(base).unwrap();
}
