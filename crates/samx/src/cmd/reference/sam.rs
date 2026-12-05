//! `MD2ref` on a plain SAM file read from the start (no region): record lines go through the
//! shared strict line parser ([`SamParser`]) and only the fields the MD:Z walk reads are taken
//! from the text, without building a noodles record and a BAM record for every line. A line the
//! parser does not take is read by noodles exactly as the general path reads it.

use std::fs::File;
use std::io::{BufRead, BufReader, Write};

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use samx_core::header::Header;
use samx_core::samline::{Need, Rec, SamParser};

use super::{dump_ref, tid2len, walk_md};
use crate::cmd::depad::HTS_NT16 as SEQ_NT16_TABLE;
use crate::cmd::depth::input::{check_lengths, from_buf, refs_of};

const NEED: Need = Need {
    qual: false,
    qname: false,
};

/// The value of the first `MD:Z` field among a SAM line's optional fields (from the 12th on).
fn md_field(line: &[u8]) -> Option<&[u8]> {
    line.split(|&c| c == b'\t')
        .skip(11)
        .find(|f| f.starts_with(b"MD:"))
        .and_then(|f| f.strip_prefix(b"MD:Z:"))
}

/// `MD2ref` for the plain SAM file `path` (its header already read into `h`): 0 or -1.
pub(super) fn md2ref(path: &str, h: &Header, out: &mut dyn Write, verbose: bool) -> i32 {
    let Ok(f) = File::open(path) else {
        return -1;
    };
    let mut rd = BufReader::with_capacity(1 << 16, f);
    let mut line = Vec::with_capacity(1024);
    // The header lines (already parsed by the caller).
    loop {
        match rd.fill_buf() {
            Ok(b) if b.first() == Some(&b'@') => {
                line.clear();
                if rd.read_until(b'\n', &mut line).is_err() {
                    return -1;
                }
            }
            Ok(_) => break,
            Err(_) => return -1,
        }
    }

    let mut parser = SamParser::new(&refs_of(h));
    let mut rec = Rec::default();
    let mut rb = RecordBuf::default();
    let mut seq_codes: Vec<u8> = Vec::new();
    let mut last_tid = -99i32;
    let mut ref_len = 0usize;
    let mut buf: Vec<u8> = Vec::new();
    let mut read_err = false;
    loop {
        line.clear();
        match rd.read_until(b'\n', &mut line) {
            Ok(0) => break,
            Ok(_) => {}
            Err(_) => {
                read_err = true;
                break;
            }
        }
        let text = line.strip_suffix(b"\n").unwrap_or(&line);
        seq_codes.clear();
        let md: Option<&[u8]> = if parser.parse(text, NEED, &mut rec).is_some() {
            if rec.l_qseq > 0 {
                let seq = text.split(|&c| c == b'\t').nth(9).unwrap_or_default();
                seq_codes.extend(seq.iter().map(|&c| SEQ_NT16_TABLE[usize::from(c)]));
            }
            md_field(text)
        } else {
            let mut r = noodles::sam::io::Reader::new(&line[..]);
            match r.read_record_buf(h.parsed(), &mut rb) {
                Ok(0) => break,
                Ok(_) => {}
                Err(_) => {
                    read_err = true;
                    break;
                }
            }
            rec = from_buf(&rb, NEED);
            if let Some(fl) = samx_core::samline::text_flag(text) {
                rec.flag = fl;
            }
            seq_codes.extend(
                rb.sequence()
                    .as_ref()
                    .iter()
                    .map(|&c| SEQ_NT16_TABLE[usize::from(c)]),
            );
            match rb.data().get(&Tag::MISMATCHED_POSITIONS) {
                Some(Value::String(s)) => Some(s.as_ref()),
                _ => None,
            }
        };
        if check_lengths(&rec).is_err() {
            read_err = true;
            break;
        }
        // htslib's SAM parser drops RNAME when POS is 0.
        let tid = if rec.pos < 0 { -1 } else { rec.tid };
        if tid != last_tid {
            if last_tid >= 0 && !dump_ref(out, h, None, last_tid, &buf, ref_len as u64, verbose) {
                return -1;
            }
            last_tid = tid;
            ref_len = tid2len(h, last_tid) as usize;
            if ref_len > 0 {
                buf.clear();
                buf.resize(ref_len, b'N');
            }
        }
        let Some(md) = md else {
            continue;
        };
        let seq = |i: i32| {
            usize::try_from(i)
                .ok()
                .and_then(|i| seq_codes.get(i))
                .copied()
                .unwrap_or(0)
        };
        if walk_md(
            rec.pos,
            &rec.cigar,
            rec.l_qseq as i32,
            seq,
            md,
            &mut buf[..ref_len],
        ) < 0
        {
            return -1;
        }
    }

    if last_tid >= 0 && !dump_ref(out, h, None, last_tid, &buf, ref_len as u64, verbose) {
        return -1;
    }
    if read_err { -1 } else { 0 }
}
