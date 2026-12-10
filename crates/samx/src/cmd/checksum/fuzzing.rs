//! Entry points for fuzzing `samx checksum` (not a public API).

use super::hash::{RecordHasher, TagSel};
use super::merge::{Groups, sums_parse};
use super::sums::{Sums, checksum_report};
use super::{Opts, Version};

/// `samx checksum -m` on arbitrary report text: the first byte picks the version (bit 0), the
/// tab, QC and bamseqchksum output modes (bits 1 to 3) and whether the same text is merged
/// twice (bit 4); the rest is the report. Must never panic.
pub fn fuzz(data: &[u8]) {
    let Some((&bits, text)) = data.split_first() else {
        return;
    };
    let ver = if bits & 1 != 0 {
        Version { major: 1, minor: 0 }
    } else {
        Version { major: 2, minor: 0 }
    };
    let mut o = Opts {
        tabs: bits & 2 != 0,
        show_pass: bits & 4 != 0,
        show_fail: bits & 4 != 0,
        compat: bits & 8 != 0,
        tag_str: None,
        ..Opts::default()
    };
    let mut s = Sums::default();
    let mut no_rg = Sums::default();
    let mut groups = Groups::default();
    for _ in 0..(1 + usize::from(bits & 16 != 0)) {
        if sums_parse(&mut o, ver, text, &mut s, &mut no_rg, &mut groups).is_err() {
            return;
        }
    }
    let _ = checksum_report(b"merge", &mut o, ver, &s, &no_rg, &groups.list);
}

/// Hash raw BAM record bodies (each: a little-endian `u32` length, then that many bytes
/// after `block_size`) with the tag list given by the first line (`-t`). Records that fail
/// `bam_read1`'s validation are skipped. Must never panic.
pub fn fuzz_records(data: &[u8]) {
    use samx_core::sort::record::from_bam_block;

    let (line, mut body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let o = Opts {
        check_pos: true,
        check_cigar: true,
        check_mate: true,
        in_order: 1,
        ..Opts::default()
    };
    let tokens = super::parse_tags(line).unwrap_or_default();
    let Ok(sel) = TagSel::new(line, &tokens) else {
        return;
    };
    let mut hasher = RecordHasher::new(sel);
    while let Some((len, rest)) = body.split_first_chunk::<4>() {
        let n = u32::from_le_bytes(*len) as usize;
        if n > rest.len() {
            break;
        }
        let mut rec = rest[..n].to_vec();
        body = &rest[n..];
        if from_bam_block(&mut rec, 3).is_ok() {
            let _ = hasher.hash(&rec, &o, 2);
        }
    }
}
