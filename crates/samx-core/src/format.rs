//! samtools-exact SAM text formatting of records (htslib `sam_format1`).
//!
//! noodles' SAM writer differs from htslib in a few places (`%g` floats, base normalisation
//! through the nt16 table, `*` handling), so `AlignmentWriter` formats SAM records here.

use std::io::{self, Write};

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record_buf::data::field::{Value, value::Array};

use crate::header::Header;

/// htslib `seq_nt16_str`.
const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// htslib `seq_nt16_table`: base character to 4-bit code (anything unknown is `N`).
fn nt16_code(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'=' => 0,
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}

fn push_int(out: &mut Vec<u8>, n: i64) {
    let mut buf = [0u8; 24];
    let mut i = buf.len();
    let neg = n < 0;
    let mut v = n.unsigned_abs();
    if v == 0 {
        i -= 1;
        buf[i] = b'0';
    }
    while v > 0 {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
    }
    if neg {
        i -= 1;
        buf[i] = b'-';
    }
    out.extend_from_slice(&buf[i..]);
}

/// C `printf("%g", v)` (six significant digits).
pub fn format_g(v: f64, out: &mut Vec<u8>) {
    if v.is_nan() {
        out.extend_from_slice(if v.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        });
        return;
    }
    if v.is_infinite() {
        out.extend_from_slice(if v < 0.0 { b"-inf" } else { b"inf" });
        return;
    }
    if v == 0.0 {
        out.extend_from_slice(if v.is_sign_negative() { b"-0" } else { b"0" });
        return;
    }
    // Scientific form with 6 significant digits tells us the exponent after rounding.
    let sci = format!("{:.5e}", v);
    let (mant, exp) = sci.split_once('e').unwrap_or((&sci, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if !(-4..6).contains(&exp) {
        let m = strip(mant);
        let sign = if exp < 0 { '-' } else { '+' };
        out.extend_from_slice(format!("{m}e{sign}{:02}", exp.abs()).as_bytes());
    } else {
        let decimals = (5 - exp).max(0) as usize;
        let s = format!("{:.*}", decimals, v);
        out.extend_from_slice(strip(&s).as_bytes());
    }
}

fn cigar_char(k: Kind) -> u8 {
    match k {
        Kind::Match => b'M',
        Kind::Insertion => b'I',
        Kind::Deletion => b'D',
        Kind::Skip => b'N',
        Kind::SoftClip => b'S',
        Kind::HardClip => b'H',
        Kind::Pad => b'P',
        Kind::SequenceMatch => b'=',
        Kind::SequenceMismatch => b'X',
        Kind::Back => b'B',
    }
}

fn push_array<T: Copy>(out: &mut Vec<u8>, sub: u8, v: &[T], f: impl Fn(T) -> i64) {
    out.extend_from_slice(b"B:");
    out.push(sub);
    for &x in v {
        out.push(b',');
        push_int(out, f(x));
    }
}

fn push_aux(out: &mut Vec<u8>, tag: [u8; 2], value: &Value) {
    out.extend_from_slice(&tag);
    out.push(b':');
    match value {
        Value::Character(c) => {
            out.extend_from_slice(b"A:");
            out.push(*c);
        }
        Value::Int8(n) => {
            out.extend_from_slice(b"i:");
            push_int(out, i64::from(*n));
        }
        Value::UInt8(n) => {
            out.extend_from_slice(b"i:");
            push_int(out, i64::from(*n));
        }
        Value::Int16(n) => {
            out.extend_from_slice(b"i:");
            push_int(out, i64::from(*n));
        }
        Value::UInt16(n) => {
            out.extend_from_slice(b"i:");
            push_int(out, i64::from(*n));
        }
        Value::Int32(n) => {
            out.extend_from_slice(b"i:");
            push_int(out, i64::from(*n));
        }
        Value::UInt32(n) => {
            out.extend_from_slice(b"i:");
            push_int(out, i64::from(*n));
        }
        Value::Float(f) => {
            out.extend_from_slice(b"f:");
            format_g(f64::from(*f), out);
        }
        Value::Double(f) => {
            out.extend_from_slice(b"d:");
            format_g(*f, out);
        }
        Value::String(s) => {
            out.extend_from_slice(b"Z:");
            out.extend_from_slice(s);
        }
        Value::Hex(s) => {
            out.extend_from_slice(b"H:");
            out.extend_from_slice(s);
        }
        Value::Array(a) => match a {
            Array::Int8(v) => push_array(out, b'c', v, i64::from),
            Array::UInt8(v) => push_array(out, b'C', v, i64::from),
            Array::Int16(v) => push_array(out, b's', v, i64::from),
            Array::UInt16(v) => push_array(out, b'S', v, i64::from),
            Array::Int32(v) => push_array(out, b'i', v, i64::from),
            Array::UInt32(v) => push_array(out, b'I', v, i64::from),
            Array::Float(v) => {
                out.extend_from_slice(b"B:f");
                for &x in v {
                    out.push(b',');
                    format_g(f64::from(x), out);
                }
            }
        },
    }
}

/// Append one SAM line (with the trailing `\n`) for `record`, formatted like htslib.
pub fn format_record(header: &Header, record: &RecordBuf, out: &mut Vec<u8>) -> io::Result<()> {
    let refs = header.parsed().reference_sequences();
    let ref_name = |id: usize| -> io::Result<&[u8]> {
        refs.get_index(id)
            .map(|(n, _)| n.as_ref())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "reference id out of range"))
    };

    // An empty name (SAM's empty QNAME, BAM's `l_read_name` 1) prints as nothing, as htslib.
    match record.name() {
        Some(n) => out.extend_from_slice(n),
        None => out.push(b'*'),
    }
    out.push(b'\t');
    push_int(out, i64::from(record.flags().bits()));
    out.push(b'\t');
    match record.reference_sequence_id() {
        Some(id) => out.extend_from_slice(ref_name(id)?),
        None => out.push(b'*'),
    }
    out.push(b'\t');
    push_int(out, record.alignment_start().map_or(0, |p| p.get() as i64));
    out.push(b'\t');
    push_int(
        out,
        record
            .mapping_quality()
            .map_or(255, |q| i64::from(u8::from(q))),
    );
    out.push(b'\t');
    let cigar = record.cigar();
    if cigar.as_ref().is_empty() {
        out.push(b'*');
    } else {
        for op in cigar.as_ref() {
            push_int(out, op.len() as i64);
            out.push(cigar_char(op.kind()));
        }
    }
    out.push(b'\t');
    match (
        record.mate_reference_sequence_id(),
        record.reference_sequence_id(),
    ) {
        (None, _) => out.push(b'*'),
        (Some(m), Some(t)) if m == t => out.push(b'='),
        (Some(m), _) => out.extend_from_slice(ref_name(m)?),
    }
    out.push(b'\t');
    push_int(
        out,
        record.mate_alignment_start().map_or(0, |p| p.get() as i64),
    );
    out.push(b'\t');
    push_int(out, i64::from(record.template_length()));
    out.push(b'\t');
    let seq: &[u8] = record.sequence().as_ref();
    if seq.is_empty() {
        out.extend_from_slice(b"*\t*");
    } else {
        out.extend(seq.iter().map(|&c| NT16[nt16_code(c) as usize]));
        out.push(b'\t');
        let qual: &[u8] = record.quality_scores().as_ref();
        if qual.is_empty() || qual[0] == 0xff {
            out.push(b'*');
        } else {
            out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
        }
    }
    for (tag, value) in record.data().iter() {
        out.push(b'\t');
        push_aux(out, <[u8; 2]>::from(tag), value);
    }
    out.push(b'\n');
    Ok(())
}

/// Format `record` and write it to `w`.
pub fn write_record<W: Write + ?Sized>(
    w: &mut W,
    header: &Header,
    record: &RecordBuf,
) -> io::Result<()> {
    thread_local! {
        static BUF: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
    }
    BUF.with(|b| {
        let mut b = b.borrow_mut();
        b.clear();
        format_record(header, record, &mut b)?;
        w.write_all(&b)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(v: f64) -> String {
        let mut o = Vec::new();
        format_g(v, &mut o);
        String::from_utf8(o).unwrap()
    }

    #[test]
    fn percent_g() {
        assert_eq!(g(1.5), "1.5");
        assert_eq!(g(100000.0), "100000");
        assert_eq!(g(1000000.0), "1e+06");
        assert_eq!(g(123456789.0), "1.23457e+08");
        assert_eq!(g(0.0001), "0.0001");
        assert_eq!(g(0.00001), "1e-05");
        assert_eq!(g(-0.5), "-0.5");
        assert_eq!(g(0.0), "0");
        assert_eq!(g(1.234567891), "1.23457");
        assert_eq!(g(999999.5), "1e+06");
        assert_eq!(g(f64::from(0.1f32)), "0.1");
    }
}
