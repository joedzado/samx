//! samx patch: encode a CRAM record straight into BAM record bytes, without building a
//! `RecordBuf` (see `SAMX_PATCH.md`, patch 9).

use std::io;

use noodles_bam::record::codec::encoder::data::field::{ty, write_value};
use noodles_sam::alignment::record::data::field::Value as SamValue;

use super::{Feature, Record, ReferenceSequence};
use crate::record::data::field::Value as CramValue;
use crate::container::compression_header::preservation_map::substitution_matrix::Base;

const MISSING_QUALITY: u8 = 0xff;
const UNMAPPED_BIN: u16 = 4680;
const MAX_OPS: usize = 0xffff;

// BAM CIGAR op codes.
const OP_M: u32 = 0;
const OP_I: u32 = 1;
const OP_D: u32 = 2;
const OP_N: u32 = 3;
const OP_S: u32 = 4;
const OP_H: u32 = 5;
const OP_P: u32 = 6;

/// `seq_nt16_table`: base to 4-bit code, either case; anything else is `N`.
static NT16: [u8; 256] = {
    const BASES: [u8; 16] = *b"=ACMGRSVTWYHKDBN";
    let mut codes = [15u8; 256];
    let mut i = 0;
    while i < BASES.len() {
        codes[BASES[i] as usize] = i as u8;
        codes[BASES[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    codes
};

/// Scratch space kept between [`Record::encode_bam`] calls.
#[derive(Default)]
pub struct BamScratch {
    /// The read bases as text (as a converted `RecordBuf` would hold them).
    pub seq: Vec<u8>,
    /// The CIGAR as BAM op words.
    pub cigar: Vec<u32>,
    /// Each tag written, with the offset of its first byte in the record (in order; the
    /// trailing `CG` of an overflowing CIGAR is not listed).
    pub fields: Vec<([u8; 2], usize)>,
    /// samx patch: htslib's `fd->prefix` (the file name without its directory): a record
    /// stored without a name is named `<prefix>:<number>` (just the number when empty).
    pub name_prefix: Vec<u8>,
    qual: Vec<u8>,
    name_buf: Vec<u8>,
}

fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

impl Record<'_> {
    /// Encode this record as BAM record bytes (from `refID`, without `block_size`) into `dst`
    /// (cleared first), with the fields `RecordBuf::try_from_alignment_record` would give it
    /// and noodles-bam's encoder would write. A CIGAR over 65535 ops is written as BAM stores
    /// it: a `kSmN` placeholder and a trailing `CG:B,I` tag.
    ///
    /// Qualities whose first score is 0xFF (not stored) are written as all 0xFF, as htslib
    /// holds them. With `core_only` (minimal decoding) the name, sequence, qualities and tags are
    /// left out.
    pub fn encode_bam(
        &self,
        dst: &mut Vec<u8>,
        scratch: &mut BamScratch,
        core_only: bool,
    ) -> io::Result<()> {
        dst.clear();
        self.cigar_words(&mut scratch.cigar);
        scratch.seq.clear();
        scratch.qual.clear();
        scratch.fields.clear();
        if !core_only {
            self.sequence_bytes(&mut scratch.seq)?;
            self.quality_bytes(&mut scratch.qual);
        }
        let l_seq = scratch.seq.len();
        let qual_missing = scratch.qual.first().is_none_or(|&q| q == MISSING_QUALITY);
        if !qual_missing && scratch.qual.len() != l_seq {
            return Err(invalid("sequence-quality scores length mismatch"));
        }

        let mut name_buf = std::mem::take(&mut scratch.name_buf);
        let name: &[u8] = match self.name {
            Some(n) if !core_only && self.name_generated && !scratch.name_prefix.is_empty() => {
                name_buf.clear();
                name_buf.extend_from_slice(&scratch.name_prefix);
                name_buf.push(b':');
                name_buf.extend_from_slice(n);
                &name_buf
            }
            Some(n) if !core_only => n,
            _ => b"*",
        };
        if name.is_empty() || name.len() > 254 {
            return Err(invalid("invalid name"));
        }

        let (rlen, qlen) = cigar_lens(&scratch.cigar);
        if !core_only && !scratch.cigar.is_empty() && l_seq > 0 && qlen != l_seq {
            return Err(invalid("read length-sequence length mismatch"));
        }
        let overflow = scratch.cigar.len() > MAX_OPS;

        let tid = id(self.reference_sequence_id)?;
        let pos = position(self.alignment_start)?;
        let bin = if pos < 0 {
            UNMAPPED_BIN
        } else {
            let beg = pos as i64;
            reg2bin(beg, beg + if rlen == 0 { 1 } else { rlen as i64 })
        };
        let mapq = self.mapping_quality.map_or(255, |q| q.get());

        let n_cigar = if overflow { 2 } else { scratch.cigar.len() as u16 };
        let l_seq32 = u32::try_from(l_seq).map_err(|_| invalid("sequence too long"))?;
        let mtid = id(self.mate_reference_sequence_id)?;
        let mpos = position(self.mate_alignment_start)?;
        // The fixed-size fields, written in one go.
        let mut core = [0u8; 32];
        core[0..4].copy_from_slice(&tid.to_le_bytes());
        core[4..8].copy_from_slice(&pos.to_le_bytes());
        core[8] = (name.len() + 1) as u8;
        core[9] = mapq;
        core[10..12].copy_from_slice(&bin.to_le_bytes());
        core[12..14].copy_from_slice(&n_cigar.to_le_bytes());
        core[14..16].copy_from_slice(&self.bam_flags.bits().to_le_bytes());
        core[16..20].copy_from_slice(&l_seq32.to_le_bytes());
        core[20..24].copy_from_slice(&mtid.to_le_bytes());
        core[24..28].copy_from_slice(&mpos.to_le_bytes());
        core[28..32].copy_from_slice(&self.template_length.to_le_bytes());

        dst.reserve(32 + name.len() + 1 + 4 * scratch.cigar.len().min(2) + l_seq * 2);
        dst.extend_from_slice(&core);
        dst.extend_from_slice(name);
        dst.push(0);
        scratch.name_buf = name_buf;

        if overflow {
            dst.extend_from_slice(&((l_seq32 << 4) | OP_S).to_le_bytes());
            let m = u32::try_from(rlen).map_err(|_| invalid("alignment span too long"))?;
            dst.extend_from_slice(&((m << 4) | OP_N).to_le_bytes());
        } else {
            for &w in &scratch.cigar {
                dst.extend_from_slice(&w.to_le_bytes());
            }
        }

        let (pairs, rest) = scratch.seq.as_chunks::<2>();
        dst.extend(
            pairs
                .iter()
                .map(|&[l, r]| (NT16[usize::from(l)] << 4) | NT16[usize::from(r)]),
        );
        if let &[l] = rest {
            dst.push(NT16[usize::from(l)] << 4);
        }

        if qual_missing {
            dst.resize(dst.len() + l_seq, MISSING_QUALITY);
        } else {
            dst.extend_from_slice(&scratch.qual);
        }

        if !core_only {
            self.write_data(dst, &mut scratch.fields)?;
        }

        if overflow {
            dst.extend_from_slice(b"CGBI");
            dst.extend_from_slice(&(scratch.cigar.len() as u32).to_le_bytes());
            for &w in &scratch.cigar {
                dst.extend_from_slice(&w.to_le_bytes());
            }
        }

        Ok(())
    }

    /// The CIGAR as `Cigar::clone_into_vec` builds it, as BAM op words.
    fn cigar_words(&self, dst: &mut Vec<u32>) {
        dst.clear();
        if self.bam_flags.is_unmapped() {
            return;
        }
        // htslib's `cram_decode_seq`: one op accumulates until a different op comes, and is
        // written only if it has a length. So adjacent features of one op merge, and an op of
        // length 0 (e.g. an empty insertion) is dropped without merging its neighbours
        // (10M 0I 10M decodes as 10M10M).
        let mut cur = (OP_M, 0usize);
        let mut add = |dst: &mut Vec<u32>, op: u32, len: usize| {
            if cur.1 > 0 && cur.0 != op {
                dst.push(((cur.1 as u32) << 4) | cur.0);
                cur.1 = 0;
            }
            cur.0 = op;
            cur.1 += len;
        };
        let mut read_position = 1;
        for feature in self.features {
            let (op, len) = match feature {
                Feature::Insertion { bases, .. } => (OP_I, bases.len()),
                Feature::Deletion { len, .. } => (OP_D, *len),
                Feature::InsertBase { .. } => (OP_I, 1),
                Feature::ReferenceSkip { len, .. } => (OP_N, *len),
                Feature::SoftClip { bases, .. } => (OP_S, bases.len()),
                Feature::Padding { len, .. } => (OP_P, *len),
                Feature::HardClip { len, .. } => (OP_H, *len),
                _ => continue,
            };
            let feature_position = usize::from(feature.position());
            if feature_position > read_position {
                add(dst, OP_M, feature_position - read_position);
                read_position = feature_position;
            }
            if matches!(op, OP_I | OP_S) {
                read_position += len;
            }
            add(dst, op, len);
        }
        if read_position <= self.read_length {
            add(dst, OP_M, self.read_length - read_position + 1);
        }
        if cur.1 > 0 {
            dst.push(((cur.1 as u32) << 4) | cur.0);
        }
    }

    /// The read bases as `Record::sequence` gives them.
    fn sequence_bytes(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        if self.bam_flags.is_unmapped() || self.cram_flags.sequence_is_missing() {
            dst.extend_from_slice(self.sequence);
            return Ok(());
        }
        let start = self
            .alignment_start
            .map(usize::from)
            .ok_or_else(|| invalid("missing alignment start"))?;
        let (reference, mut reference_position) = match self.reference_sequence {
            Some(ReferenceSequence::Embedded {
                reference_start,
                sequence,
            }) => {
                let offset = start
                    .checked_sub(reference_start)
                    .ok_or_else(|| invalid("alignment start before embedded reference"))?;
                (Some(sequence), offset)
            }
            Some(ReferenceSequence::External { sequence }) => (Some(sequence), start - 1),
            None => (None, 0),
        };
        let ref_slice = |s: usize, len: usize| -> io::Result<&[u8]> {
            reference
                .ok_or_else(|| invalid("missing reference sequence"))?
                .get(s..s + len)
                .ok_or_else(|| invalid("read extends past the reference sequence"))
        };
        dst.reserve(self.read_length);
        let mut read_position = 1;
        for feature in self.features {
            if matches!(
                feature,
                Feature::Scores { .. } | Feature::QualityScore { .. }
            ) {
                continue;
            }
            let feature_position = usize::from(feature.position());
            let match_len = feature_position
                .checked_sub(read_position)
                .ok_or_else(|| invalid("overlapping read features"))?;
            if match_len > 0 {
                dst.extend_from_slice(ref_slice(reference_position, match_len)?);
                reference_position += match_len;
                read_position += match_len;
            }
            match feature {
                Feature::Bases { bases, .. } => {
                    dst.extend_from_slice(bases);
                    reference_position += bases.len();
                    read_position += bases.len();
                }
                Feature::ReadBase { base, .. } => {
                    dst.push(*base);
                    reference_position += 1;
                    read_position += 1;
                }
                Feature::Substitution { code, .. } => {
                    let raw = ref_slice(reference_position, 1)?[0];
                    let base = Base::try_from(raw).unwrap_or(Base::N);
                    let read_base = u8::from(self.substitution_matrix.get(base, *code));
                    dst.push(if raw.is_ascii_lowercase() {
                        read_base.to_ascii_lowercase()
                    } else {
                        read_base
                    });
                    reference_position += 1;
                    read_position += 1;
                }
                Feature::Insertion { bases, .. } | Feature::SoftClip { bases, .. } => {
                    dst.extend_from_slice(bases);
                    read_position += bases.len();
                }
                Feature::Deletion { len, .. } | Feature::ReferenceSkip { len, .. } => {
                    reference_position += *len;
                }
                Feature::InsertBase { base, .. } => {
                    dst.push(*base);
                    read_position += 1;
                }
                Feature::Padding { .. } | Feature::HardClip { .. } => {}
                Feature::Scores { .. } | Feature::QualityScore { .. } => unreachable!(),
            }
        }
        if read_position <= self.read_length {
            let len = self.read_length - read_position + 1;
            dst.extend_from_slice(ref_slice(reference_position, len)?);
        }
        Ok(())
    }

    /// The quality scores as `Record::quality_scores` gives them.
    fn quality_bytes(&self, dst: &mut Vec<u8>) {
        if self.bam_flags.is_unmapped() || self.cram_flags.quality_scores_are_stored_as_array() {
            dst.extend_from_slice(self.quality_scores);
            return;
        }
        dst.resize(self.read_length, MISSING_QUALITY);
        for feature in self.features {
            match feature {
                Feature::Scores {
                    position,
                    quality_scores,
                } => {
                    let start = usize::from(*position) - 1;
                    if let Some(d) = dst.get_mut(start..start + quality_scores.len()) {
                        d.copy_from_slice(quality_scores);
                    }
                }
                Feature::ReadBase {
                    position,
                    quality_score,
                    ..
                }
                | Feature::QualityScore {
                    position,
                    quality_score,
                } => {
                    if let Some(d) = dst.get_mut(usize::from(*position) - 1) {
                        *d = *quality_score;
                    }
                }
                _ => {}
            }
        }
    }

    /// The tags as htslib's `cram_decode_aux` gives them: the stored tags as stored (an `RG`
    /// among them is one the header lacks, or another writer's), then the read group from the
    /// RG data series.
    fn write_data(&self, dst: &mut Vec<u8>, fields: &mut Vec<([u8; 2], usize)>) -> io::Result<()> {
        let Some(header) = self.header else {
            return Ok(());
        };
        let rg = match self.read_group_id {
            Some(id) => Some(
                header
                    .read_groups()
                    .get_index(id)
                    .map(|(name, _)| name.as_slice())
                    .ok_or_else(|| invalid("invalid read group ID"))?,
            ),
            None => None,
        };
        for (tag, value) in self.data {
            let t: &[u8; 2] = tag.as_ref();
            fields.push((*t, dst.len()));
            dst.extend_from_slice(t);
            write_typed_value(dst, value)?;
        }
        if let Some(name) = rg {
            fields.push((*b"RG", dst.len()));
            write_rg(dst, name);
        }
        Ok(())
    }
}

/// The BAM type and value bytes of `value`: what `ty::encode` and `write_value` give for its
/// `SamValue` (same validation and errors), without the conversion for scalars and strings.
fn write_typed_value(dst: &mut Vec<u8>, value: &CramValue<'_>) -> io::Result<()> {
    match value {
        CramValue::Character(c) => dst.extend_from_slice(&[b'A', *c]),
        CramValue::Int8(n) => dst.extend_from_slice(&[b'c', *n as u8]),
        CramValue::UInt8(n) => dst.extend_from_slice(&[b'C', *n]),
        CramValue::Int16(n) => {
            dst.push(b's');
            dst.extend_from_slice(&n.to_le_bytes());
        }
        CramValue::UInt16(n) => {
            dst.push(b'S');
            dst.extend_from_slice(&n.to_le_bytes());
        }
        CramValue::Int32(n) => {
            dst.push(b'i');
            dst.extend_from_slice(&n.to_le_bytes());
        }
        CramValue::UInt32(n) => {
            dst.push(b'I');
            dst.extend_from_slice(&n.to_le_bytes());
        }
        CramValue::Float(n) => {
            dst.push(b'f');
            dst.extend_from_slice(&n.to_le_bytes());
        }
        CramValue::String(s) => {
            dst.push(b'Z');
            if !s.iter().all(|b| matches!(b, b' '..=b'~')) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid string",
                ));
            }
            dst.extend_from_slice(s);
            dst.push(0);
        }
        CramValue::Hex(s) => {
            dst.push(b'H');
            if !s.len().is_multiple_of(2) {
                return Err(io::Error::new(io::ErrorKind::InvalidInput, "invalid hex"));
            }
            dst.extend_from_slice(s);
            dst.push(0);
        }
        CramValue::Array(_) => {
            let v = SamValue::from(value);
            dst.push(ty::encode(v.ty()));
            write_value(dst, &v)?;
        }
    }
    Ok(())
}

fn write_rg(dst: &mut Vec<u8>, name: &[u8]) {
    dst.extend_from_slice(b"RGZ");
    dst.extend_from_slice(name);
    dst.push(0);
}

fn id(id: Option<usize>) -> io::Result<i32> {
    match id {
        Some(n) => i32::try_from(n).map_err(|_| invalid("invalid reference sequence ID")),
        None => Ok(-1),
    }
}

fn position(p: Option<noodles_core::Position>) -> io::Result<i32> {
    match p {
        Some(p) => i32::try_from(usize::from(p) - 1).map_err(|_| invalid("invalid position")),
        None => Ok(-1),
    }
}

/// (reference length, query length) of BAM op words.
fn cigar_lens(ops: &[u32]) -> (usize, usize) {
    let (mut r, mut q) = (0usize, 0usize);
    for &w in ops {
        let len = (w >> 4) as usize;
        match w & 0xf {
            0 | 7 | 8 => {
                r += len;
                q += len;
            }
            1 | 4 => q += len,
            2 | 3 => r += len,
            _ => {}
        }
    }
    (r, q)
}

/// `hts_reg2bin(beg, end, 14, 5)`, 0-based half-open.
fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    let bin = if beg >> 14 == end >> 14 {
        ((1 << 15) - 1) / 7 + (beg >> 14)
    } else if beg >> 17 == end >> 17 {
        ((1 << 12) - 1) / 7 + (beg >> 17)
    } else if beg >> 20 == end >> 20 {
        ((1 << 9) - 1) / 7 + (beg >> 20)
    } else if beg >> 23 == end >> 23 {
        ((1 << 6) - 1) / 7 + (beg >> 23)
    } else if beg >> 26 == end >> 26 {
        ((1 << 3) - 1) / 7 + (beg >> 26)
    } else {
        0
    };
    bin as u16
}

#[cfg(test)]
mod typed_value_tests {
    use std::borrow::Cow;

    use super::*;
    use crate::record::data::field::value::{Array, array::Values};

    #[test]
    fn test_write_typed_value_matches_sam_value() {
        let strings: [&[u8]; 4] = [b"", b"ndls ~", b"tab\there", b"\x7f"];
        let mut values = vec![
            CramValue::Character(b'n'),
            CramValue::Int8(-3),
            CramValue::UInt8(250),
            CramValue::Int16(-300),
            CramValue::UInt16(60000),
            CramValue::Int32(i32::MIN),
            CramValue::UInt32(u32::MAX),
            CramValue::Float(-1.5),
            CramValue::Hex(Cow::Borrowed(b"CAFE".into())),
            CramValue::Hex(Cow::Borrowed(b"CAF".into())),
            CramValue::Array(Array::UInt8(Values::new(
                Cow::Borrowed(&[b'C', 2, 0, 0, 0, 1, 7][..]),
                2,
            ))),
        ];
        for s in strings {
            values.push(CramValue::String(Cow::Borrowed(s.into())));
        }
        for v in &values {
            let mut a = Vec::new();
            let ra = write_typed_value(&mut a, v);
            let mut b = Vec::new();
            let sv = SamValue::from(v);
            b.push(ty::encode(sv.ty()));
            let rb = write_value(&mut b, &sv);
            assert_eq!(ra.is_ok(), rb.is_ok(), "{v:?}");
            if let (Err(ea), Err(eb)) = (&ra, &rb) {
                assert_eq!(ea.kind(), eb.kind());
                assert_eq!(ea.to_string(), eb.to_string());
            } else {
                assert_eq!(a, b, "{v:?}");
            }
        }
    }
}
