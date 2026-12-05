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
use samx_core::raw::RawRecord;
use samx_core::sort::record::{aux_get, aux2i};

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
        Ok(self.rejects_expr(header, b)? || self.rejects_fields(header, b))
    }

    /// The `-e` expression part of [`Self::rejects`] (samtools runs `-B` after it).
    pub fn rejects_expr(&self, header: &Header, b: &RecordBuf) -> Result<bool, FilterError> {
        if let Some(f) = &self.s.filter {
            match f.passes(header, b) {
                Ok(true) => {}
                Ok(false) => return Ok(true),
                Err(e) => return Err(FilterError::Expr(e.to_string())),
            }
        }
        Ok(false)
    }

    /// [`Self::rejects`] after the expression.
    pub fn rejects_fields(&self, header: &Header, b: &RecordBuf) -> bool {
        let s = self.s;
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
                return true;
            }
        }
        let mapq = b.mapping_quality().map_or(255, |q| i32::from(u8::from(q)));
        if mapq < s.min_mapq || (flag & s.flag_on) != s.flag_on || (flag & s.flag_off) != 0 {
            return true;
        }
        if s.flag_alloff != 0 && (flag & s.flag_alloff) == s.flag_alloff {
            return true;
        }
        if s.flag_anyon != 0 && (flag & s.flag_anyon) == 0 {
            return true;
        }
        if let Some(bed) = &s.bed
            && (!s.multi_region || self.bed_post_filter)
        {
            let Some(tid) = b.reference_sequence_id() else {
                return true;
            };
            let name = ref_name(header, tid).unwrap_or(b"");
            let pos = b.alignment_start().map_or(-1, |p| p.get() as i64 - 1);
            if !bed.overlaps(name, pos, end_pos(b)) {
                return true;
            }
        }
        if s.subsam_frac > 0.0 {
            let qname: &[u8] = b.name().map_or(&b"*"[..], |n| n.as_ref());
            // C string semantics: the name ends at the first NUL (none expected).
            let k = util::wang_hash(util::x31_hash(qname) ^ s.subsam_seed);
            if f64::from(k & 0xff_ffff) / f64::from(0x100_0000u32) >= s.subsam_frac {
                return true;
            }
        }
        if s.rghash.is_some() || s.exclude_no_rg {
            match b.data().get(&Tag::from(*b"RG")) {
                Some(Value::String(rg)) => {
                    if let Some(h) = &s.rghash {
                        let found = h.contains::<[u8]>(rg.as_ref());
                        if (!found) != s.rghash_discard {
                            return true;
                        }
                    }
                }
                _ if s.exclude_no_rg => return true,
                _ => {}
            }
        }
        if let Some(tag) = s.tag {
            match b.data().get(&Tag::from(tag)) {
                None => return true,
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
                            _ => return true,
                        };
                        if !tv.contains::<[u8]>(val.as_slice()) {
                            return true;
                        }
                    }
                }
            }
        }
        if let Some(rn) = &s.rnhash {
            let name: &[u8] = b.name().map_or(&b"*"[..], |n| n.as_ref());
            if rn.contains::<[u8]>(name) == s.rnhash_discard {
                return true;
            }
        }
        if let Some(lib) = &s.library {
            let found = match b.data().get(&Tag::from(*b"RG")) {
                Some(Value::String(rg)) => self.libraries.get::<[u8]>(rg.as_ref()),
                _ => None,
            };
            match found {
                Some(l) if l == lib => {}
                _ => return true,
            }
        }
        false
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

/// The C string at `v` (up to the first NUL).
fn c_str(v: &[u8]) -> &[u8] {
    v.iter().position(|&b| b == 0).map_or(v, |i| &v[..i])
}

impl Filters<'_> {
    /// [`Self::rejects`] on a raw record, ported from samtools' `process_aln` (which reads the
    /// raw record too).
    pub fn rejects_raw(
        &self,
        header: &Header,
        names: &[&[u8]],
        b: &[u8],
    ) -> Result<bool, FilterError> {
        Ok(self.rejects_raw_expr(header, b)? || self.rejects_raw_fields(names, b))
    }

    /// The `-e` expression part of [`Self::rejects_raw`].
    pub fn rejects_raw_expr(&self, header: &Header, b: &[u8]) -> Result<bool, FilterError> {
        if let Some(f) = &self.s.filter {
            match f.passes_raw(header, b) {
                Ok(true) => {}
                Ok(false) => return Ok(true),
                Err(e) => return Err(FilterError::Expr(e.to_string())),
            }
        }
        Ok(false)
    }

    /// [`Self::rejects_raw`] after the expression.
    pub fn rejects_raw_fields(&self, names: &[&[u8]], b: &[u8]) -> bool {
        let s = self.s;
        if s.min_qlen > 0 {
            let mut qlen: i64 = 0;
            for c in samx_core::raw::mem_view(b).0.as_chunks::<4>().0 {
                let c = u32::from_le_bytes(*c);
                let op = c & 0xf;
                // BAM_CIGAR_TYPE bit 1: consumes query; op 5 is BAM_CHARD_CLIP.
                if (0x3C1A7u32 >> (op << 1)) & 1 != 0 || op == 5 {
                    qlen += i64::from(c >> 4);
                }
            }
            if qlen < i64::from(s.min_qlen) {
                return true;
            }
        }
        let flag = i32::from(b.flag());
        let mapq = i32::from(b[9]);
        if mapq < s.min_mapq || (flag & s.flag_on) != s.flag_on || (flag & s.flag_off) != 0 {
            return true;
        }
        if s.flag_alloff != 0 && (flag & s.flag_alloff) == s.flag_alloff {
            return true;
        }
        if s.flag_anyon != 0 && (flag & s.flag_anyon) == 0 {
            return true;
        }
        if let Some(bed) = &s.bed
            && (!s.multi_region || self.bed_post_filter)
        {
            let tid = b.tid();
            if tid < 0 {
                return true;
            }
            let name = names.get(tid as usize).copied().unwrap_or(b"");
            if !bed.overlaps(name, i64::from(b.pos()), samx_core::raw::endpos(b)) {
                return true;
            }
        }
        if s.subsam_frac > 0.0 {
            let k = util::wang_hash(util::x31_hash(b.qname()) ^ s.subsam_seed);
            if f64::from(k & 0xff_ffff) / f64::from(0x100_0000u32) >= s.subsam_frac {
                return true;
            }
        }
        // `bam_aux_get` returns NULL for corrupt aux data too. The aux bytes are only looked up
        // when a filter needs them.
        let get = |tag: [u8; 2]| {
            let aux = samx_core::raw::mem_view(b).1;
            aux_get(aux, tag).ok().flatten().map(|i| &aux[i..])
        };
        if s.rghash.is_some() || s.exclude_no_rg {
            match get(*b"RG") {
                Some(v) if v[0] == b'Z' => {
                    if let Some(h) = &s.rghash
                        && (!h.contains::<[u8]>(c_str(&v[1..]))) != s.rghash_discard
                    {
                        return true;
                    }
                }
                _ if s.exclude_no_rg => return true,
                _ => {}
            }
        }
        if let Some(tag) = s.tag {
            let Some(v) = get(tag) else {
                return true;
            };
            if let Some(tv) = &s.tvhash {
                let found = match v[0] {
                    b'i' | b'I' | b's' | b'S' | b'c' | b'C' => {
                        tv.contains::<[u8]>(aux2i(v).to_string().as_bytes())
                    }
                    b'A' => tv.contains::<[u8]>(&v[1..2]),
                    _ => tv.contains::<[u8]>(c_str(&v[1..])),
                };
                if !found {
                    return true;
                }
            }
        }
        if let Some(rn) = &s.rnhash
            && rn.contains::<[u8]>(b.qname()) == s.rnhash_discard
        {
            return true;
        }
        if let Some(lib) = &s.library {
            // `bam_get_library`: the RG value (any type) looked up in the header.
            let found = get(*b"RG").and_then(|v| self.libraries.get::<[u8]>(c_str(&v[1..])));
            match found {
                Some(l) if l == lib => {}
                _ => return true,
            }
        }
        false
    }
}
