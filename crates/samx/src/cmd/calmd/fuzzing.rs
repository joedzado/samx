//! Entry point for the `calmd_records` fuzz target (not a public API).

use std::io;

use samx_core::header::Header;
use samx_core::sort::OutKind;
use samx_core::sort::record::from_bam_block;

use super::baq::Baq;
use super::out::RecOut;
use super::{Opts, fillmd1_core};

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n\
@SQ\tSN:c\tLN:5\n";

/// Input layout: `<option bits><BAQ byte><reference bases>\n<records>`, each record a
/// little-endian `u32` length and that many bytes of BAM record body. The bits pick calmd's
/// -e -A -b -N/-u, -r (BAQ with the flag byte) and -C; every record that passes `bam_read1`
/// validation goes through BAQ, MAPQ capping, `bam_fillmd1_core` and the BAM and SAM writers.
/// Must never panic.
pub fn fuzz_records(data: &[u8]) {
    let (line, mut body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let (bits, baq_flag, rf) = match line {
        [b, f, rest @ ..] => (*b, i32::from(*f) & 0x1f, rest),
        [b] => (*b, 0, &line[..0]),
        [] => (0, 0, line),
    };
    let mut flag = (u32::from(bits) & 7) | 8 | 16;
    if bits & 8 != 0 {
        flag &= !(8 | 16);
    }
    if bits & 16 != 0 {
        flag |= 32;
    }
    let o = Opts {
        flag,
        max_nm: i32::from(bits >> 5),
        quiet: true,
    };
    let realn = bits & 32 != 0;
    let cap_q = if bits & 64 != 0 { 50 } else { 0 };
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 256 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    let Ok(header) = Header::from_text(HEADER.as_bytes().to_vec()) else {
        return;
    };
    let names: Vec<&[u8]> = vec![b"a", b"b", b"c"];
    let mut baq = Baq::default();
    let (mut skipped, mut md) = (0u32, Vec::new());
    for kind in [OutKind::Bam, OutKind::Sam] {
        let mut w = RecOut::new(Box::new(io::sink()), kind, 1, 1);
        let _ = w.write_header(&header);
        for r in &recs {
            let mut rec = r.clone();
            if rec.len() > 4 && i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]) >= 0 {
                if realn && baq.realn(&mut rec, rf, baq_flag) < -3 {
                    continue;
                }
                if cap_q > 10 {
                    let q = baq.cap_mapq(&mut rec, rf, cap_q);
                    if i32::from(rec[9]) > q {
                        rec[9] = q as u8;
                    }
                }
                if fillmd1_core(b"a", &mut rec, rf, &o, &mut skipped, &mut md).is_err() {
                    continue;
                }
            }
            let _ = w.write_record(&header, &names, &rec);
        }
        let _ = w.finish();
    }
}
