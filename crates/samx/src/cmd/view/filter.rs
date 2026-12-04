//! Per-record filtering (`process_aln`) and record edits (`change_flag`, `adjust_tags`,
//! unselected-read rewriting) for `samx view`.

use std::collections::HashMap;

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::MappingQuality;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::Data;
use noodles::sam::alignment::record_buf::data::field::Value;
use samx_core::header::{Header, line_tag};

use super::opts::Settings;
use super::util;

const FUNMAP: u16 = 0x4;

/// Reference name of the record, if mapped to a known reference.
pub fn ref_name(header: &Header, id: usize) -> Option<&[u8]> {
    header
        .parsed()
        .reference_sequences()
        .get_index(id)
        .map(|(n, _)| n.as_ref())
}

/// `bam_endpos`: 0-based exclusive end (`pos + 1` for unmapped/zero-length reads).
pub fn end_pos(rec: &RecordBuf) -> i64 {
    let pos = rec.alignment_start().map_or(-1, |p| p.get() as i64 - 1);
    let mut rlen: i64 = 0;
    if rec.flags().bits() & FUNMAP == 0 {
        for op in rec.cigar().as_ref() {
            if matches!(
                op.kind(),
                Kind::Match
                    | Kind::Deletion
                    | Kind::Skip
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
            ) {
                rlen += op.len() as i64;
            }
        }
    }
    if rlen == 0 {
        rlen = 1;
    }
    pos + rlen
}

/// Library (`LB`) of each read group from the header (first `@RG` per `ID`).
pub fn read_group_libraries(header: &Header) -> HashMap<Vec<u8>, Vec<u8>> {
    let mut m = HashMap::new();
    for line in header.text().split(|&b| b == b'\n') {
        if !line.starts_with(b"@RG\t") {
            continue;
        }
        if let (Some(id), Some(lb)) = (line_tag(line, b"ID"), line_tag(line, b"LB")) {
            m.entry(id.to_vec()).or_insert_with(|| {
                let n = lb.len().min(1023);
                lb[..n].to_vec()
            });
        }
    }
    m
}

/// Why a record could not be processed.
pub enum FilterError {
    Expr(String),
}

pub struct Filters<'a> {
    pub s: &'a Settings,
    pub libraries: HashMap<Vec<u8>, Vec<u8>>,
    /// Applies `-L` even in multi-region mode (command-line regions combined with a BED file).
    pub bed_post_filter: bool,
}

impl Filters<'_> {
    /// `process_aln`: `Ok(true)` rejects the record.
    pub fn rejects(&self, header: &Header, b: &RecordBuf) -> Result<bool, FilterError> {
        let s = self.s;
        if let Some(f) = &s.filter {
            match f.passes(header, b) {
                Ok(true) => {}
                Ok(false) => return Ok(true),
                Err(e) => return Err(FilterError::Expr(e.to_string())),
            }
        }
        let flag = i32::from(b.flags().bits());
        if s.min_qlen > 0 {
            let mut qlen: i64 = 0;
            for op in b.cigar().as_ref() {
                let consumes_query = matches!(
                    op.kind(),
                    Kind::Match
                        | Kind::Insertion
                        | Kind::SoftClip
                        | Kind::SequenceMatch
                        | Kind::SequenceMismatch
                );
                if consumes_query || op.kind() == Kind::HardClip {
                    qlen += op.len() as i64;
                }
            }
            if qlen < i64::from(s.min_qlen) {
                return Ok(true);
            }
        }
        let mapq = b.mapping_quality().map_or(255, |q| i32::from(u8::from(q)));
        if mapq < s.min_mapq || (flag & s.flag_on) != s.flag_on || (flag & s.flag_off) != 0 {
            return Ok(true);
        }
        if s.flag_alloff != 0 && (flag & s.flag_alloff) == s.flag_alloff {
            return Ok(true);
        }
        if s.flag_anyon != 0 && (flag & s.flag_anyon) == 0 {
            return Ok(true);
        }
        if let Some(bed) = &s.bed
            && (!s.multi_region || self.bed_post_filter)
        {
            let Some(tid) = b.reference_sequence_id() else {
                return Ok(true);
            };
            let name = ref_name(header, tid).unwrap_or(b"");
            let pos = b.alignment_start().map_or(-1, |p| p.get() as i64 - 1);
            if !bed.overlaps(name, pos, end_pos(b)) {
                return Ok(true);
            }
        }
        if s.subsam_frac > 0.0 {
            let qname: &[u8] = b.name().map_or(&b"*"[..], |n| n.as_ref());
            // C string semantics: the name ends at the first NUL (none expected).
            let k = util::wang_hash(util::x31_hash(qname) ^ s.subsam_seed);
            if f64::from(k & 0xff_ffff) / f64::from(0x100_0000u32) >= s.subsam_frac {
                return Ok(true);
            }
        }
        if s.rghash.is_some() || s.exclude_no_rg {
            match b.data().get(&Tag::from(*b"RG")) {
                Some(Value::String(rg)) => {
                    if let Some(h) = &s.rghash {
                        let found = h.contains::<[u8]>(rg.as_ref());
                        if (!found) != s.rghash_discard {
                            return Ok(true);
                        }
                    }
                }
                _ if s.exclude_no_rg => return Ok(true),
                _ => {}
            }
        }
        if let Some(tag) = s.tag {
            match b.data().get(&Tag::from(tag)) {
                None => return Ok(true),
                Some(v) => {
                    if let Some(tv) = &s.tvhash {
                        let val: Vec<u8> = match v {
                            Value::Int8(_)
                            | Value::UInt8(_)
                            | Value::Int16(_)
                            | Value::UInt16(_)
                            | Value::Int32(_)
                            | Value::UInt32(_) => v.as_int().unwrap_or(0).to_string().into_bytes(),
                            Value::Character(c) => vec![*c],
                            Value::String(x) | Value::Hex(x) => x.to_vec(),
                            // Other types are compared as raw bytes by samtools; they can
                            // never equal a listed text value in practice.
                            _ => return Ok(true),
                        };
                        if !tv.contains::<[u8]>(val.as_slice()) {
                            return Ok(true);
                        }
                    }
                }
            }
        }
        if let Some(rn) = &s.rnhash {
            let name: &[u8] = b.name().map_or(&b"*"[..], |n| n.as_ref());
            if rn.contains::<[u8]>(name) == s.rnhash_discard {
                return Ok(true);
            }
        }
        if let Some(lib) = &s.library {
            let found = match b.data().get(&Tag::from(*b"RG")) {
                Some(Value::String(rg)) => self.libraries.get::<[u8]>(rg.as_ref()),
                _ => None,
            };
            match found {
                Some(l) if l == lib => {}
                _ => return Ok(true),
            }
        }
        Ok(false)
    }
}

/// `change_flag` + `adjust_tags`: the edits applied to selected records. Returns `None` when
/// nothing changes (so the caller can write the record as is).
pub fn edit_selected(s: &Settings, rec: &RecordBuf) -> Option<RecordBuf> {
    let flag_edit = s.add_flag != 0 || s.remove_flag != 0;
    let tag_edit = s.keep_tag.is_some() || s.remove_tag.is_some();
    if !flag_edit && !tag_edit {
        return None;
    }
    let mut out = rec.clone();
    if flag_edit {
        let mut f = i32::from(out.flags().bits());
        f |= s.add_flag;
        f &= !s.remove_flag;
        *out.flags_mut() = Flags::from_bits_truncate(f as u16);
    }
    if let Some(keep) = &s.keep_tag {
        let kept: Vec<(Tag, Value)> = out
            .data()
            .iter()
            .filter(|(t, _)| keep.contains(&<[u8; 2]>::from(*t)))
            .map(|(t, v)| (t, v.clone()))
            .collect();
        *out.data_mut() = kept.into_iter().collect::<Data>();
    } else if let Some(remove) = &s.remove_tag {
        let kept: Vec<(Tag, Value)> = out
            .data()
            .iter()
            .filter(|(t, _)| !remove.contains(&<[u8; 2]>::from(*t)))
            .map(|(t, v)| (t, v.clone()))
            .collect();
        *out.data_mut() = kept.into_iter().collect::<Data>();
    }
    Some(out)
}

/// Rewrite an unselected read for `-p`: set UNMAP, MAPQ 0, TLEN 0 and drop the CIGAR.
pub fn unmap_record(rec: &RecordBuf) -> RecordBuf {
    let mut out = rec.clone();
    let f = out.flags().bits() | FUNMAP;
    *out.flags_mut() = Flags::from_bits_truncate(f);
    *out.mapping_quality_mut() = MappingQuality::new(0);
    *out.template_length_mut() = 0;
    out.cigar_mut().as_mut().clear();
    out
}
