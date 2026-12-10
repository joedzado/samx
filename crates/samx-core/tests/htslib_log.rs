//! The vendored noodles-sam's htslib log helpers (`samx_log`).

use noodles::sam::samx_log::strprint;

#[test]
fn strprint_matches_htslib() {
    assert_eq!(strprint(40, Some(b'"'), b"chr1"), b"\"chr1\"");
    assert_eq!(
        strprint(40, Some(b'"'), b"a\"b\\\xc3"),
        b"\"a\\\"b\\\\\\xC3\""
    );
    assert_eq!(strprint(40, None, b"a\tb"), b"a\\tb");
    // A 40-byte buffer holds the quote and 34 bytes, then `"...`.
    let mut want = b"\"".to_vec();
    want.extend_from_slice(&[b'x'; 34]);
    want.extend_from_slice(b"\"...");
    assert_eq!(strprint(40, Some(b'"'), &[b'x'; 50]), want);
}
