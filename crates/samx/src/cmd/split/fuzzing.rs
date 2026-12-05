//! Entry point for the `split_records` fuzz target (not a public API).

use std::io;
use std::sync::atomic::{AtomicBool, Ordering};

use samx_core::header::Header;
use samx_core::sort::record::from_bam_block;

use super::fmt::{Ext, expand_format_string, input_basename, parse_max_split, parse_zero_pad};
use super::{Opts, split_core};
use crate::cmd::rawbam::MemRecords;

static QUIET: AtomicBool = AtomicBool::new(false);

/// Messages are not printed while fuzzing.
pub(super) fn quiet() -> bool {
    QUIET.load(Ordering::Relaxed)
}

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n@SQ\tSN:c\tLN:500\n\
@RG\tID:rg1\tSM:x\n@RG\tID:rg2\n@RG\tID:3\n";
const HEADER_SS: &str = "@HD\tVN:1.6\tSS:unsorted:RG:query\n@SQ\tSN:a\tLN:1000\n\
@SQ\tSN:b\tLN:100000\n@SQ\tSN:c\tLN:500\n@RG\tID:rg1\tSM:x\n@RG\tID:rg2\n@RG\tID:3\n";

/// Input layout: `<option bits><-f format>\n<-d tag>\n<-M value>\n<-p value>\n<records>`, each
/// record a little-endian `u32` length and that many bytes of BAM record body. The option bits
/// pick `-u`, `-d`, `--no-PG`, a sequential (`SS`) header and the output format; the format
/// string, tag, `-M` and `-p` values go through their parsers; the records through `bam_read1`
/// validation and the split. Must never panic.
pub(super) fn fuzz_records(data: &[u8]) {
    let mut rest = data;
    let mut line = || -> Vec<u8> {
        match rest.iter().position(|&b| b == b'\n') {
            Some(p) => {
                let l = rest[..p].to_vec();
                rest = &rest[p + 1..];
                l
            }
            None => {
                let l = rest.to_vec();
                rest = &rest[rest.len()..];
                l
            }
        }
    };
    let first = line();
    let tag = line();
    let m = String::from_utf8_lossy(&line()).into_owned();
    let p = String::from_utf8_lossy(&line()).into_owned();
    let (bits, fmt) = match first.split_first() {
        Some((b, f)) => (*b, f.to_vec()),
        None => (0, Vec::new()),
    };
    let max_split = parse_max_split(&m).unwrap_or(100);
    let zero_pad = parse_zero_pad(&p).unwrap_or(0);
    let _ = expand_format_string(&fmt, &input_basename(&tag), &tag, 3, zero_pad, Ext::Bam);
    let mut body = rest;
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 512 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    let mut o = Opts::new_for_fuzz();
    o.format = if fmt.is_empty() {
        b"%*_%#.%.".to_vec()
    } else {
        fmt
    };
    o.max_split = max_split;
    o.zero_pad = zero_pad;
    o.no_pg = bits & 4 != 0;
    if bits & 2 != 0 {
        o.tag = Some(if tag.is_empty() { b"XT".to_vec() } else { tag });
    }
    if bits & 1 != 0 {
        o.unaccounted_name = Some("un.bam".into());
    }
    o.ga.write_index = bits & 64 != 0;
    if bits & 128 != 0 {
        o.ga.nthreads = 2;
        o.ga.threads_given = true;
    }
    if bits & 16 != 0 {
        o.ga.out_fmt = Some(crate::cmd::htsopts::OutFmt::Sam {
            bgzf: bits & 32 != 0,
        });
    }
    let text = if bits & 8 != 0 { HEADER_SS } else { HEADER };
    let Ok(header) = Header::from_text(text.as_bytes().to_vec()) else {
        return;
    };
    let Some(header) = super::check_header(header) else {
        return;
    };
    QUIET.store(true, Ordering::Relaxed);
    let pg = (!o.no_pg).then_some("samx split fuzz");
    let mut input = MemRecords(recs);
    let mut open = |_: &[u8]| -> io::Result<samx_core::io::Output> { Ok(Box::new(io::sink())) };
    let mut save = |_: &[u8], _: &[u8]| -> io::Result<()> { Ok(()) };
    let _ = split_core(
        &o,
        b"fuzz.bam",
        &mut input,
        header,
        None,
        pg,
        &mut open,
        &mut save,
    );
}
