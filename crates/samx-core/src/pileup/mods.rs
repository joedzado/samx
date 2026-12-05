//! Base modifications (`MM`/`ML` tags): htslib 1.25 `bam_parse_basemod`,
//! `bam_mods_at_next_pos` and `bam_mods_at_qpos` (sam_mods.c), with flags 0.
//!
//! htslib keeps pointers into the record's tag data; here the `MM` string (with its NUL) and the
//! `ML` values are copied into the state and positions are indices into those copies.

use super::bam::{BAM_FREVERSE, Bam, SEQ_NT16_STR, SEQ_NT16_TABLE};

const MAX_BASE_MOD: usize = 256;

/// `seqi_rc`
const SEQI_RC: [usize; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// `hts_base_mod`
#[derive(Clone, Copy, Debug, Default)]
pub struct BaseMod {
    pub modified_base: i32,
    pub canonical_base: u8,
    /// 0 = `+`, 1 = `-`
    pub strand: u8,
    /// -1 when unknown
    pub qual: i32,
}

#[derive(Clone, Copy, Default)]
struct ModType {
    typ: i32,
    canonical: u8,
    strand: u8,
    count: i32,
    mm: usize,
    mm_end: Option<usize>,
    ml: Option<isize>,
    stride: isize,
}

/// `hts_base_mod_state`
#[derive(Default)]
pub struct ModState {
    mods: Vec<ModType>,
    seq_pos: usize,
    mm: Vec<u8>,
    ml: Vec<u8>,
}

/// `hts_str2uint(in, &end, 31, &failed)`: (value, end index, failed).
fn str2uint31(s: &[u8], at: usize) -> (u64, usize, bool) {
    let limit: u64 = (1 << 31) - 1;
    let get = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut v = at;
    let mut n: u64 = 0;
    let mut failed = false;
    let mut fast: u32 = 31 * 1000 / 3322 + 1;
    if get(v) == b'+' {
        v += 1;
    }
    loop {
        fast -= 1;
        if fast == 0 || !get(v).is_ascii_digit() {
            break;
        }
        n = n * 10 + u64::from(get(v) - b'0');
        v += 1;
    }
    if get(v).is_ascii_digit() && fast == 0 {
        let (ld, lm) = (limit / 10, limit % 10);
        while get(v).is_ascii_digit() {
            let d = u64::from(get(v) - b'0');
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                v += 1;
            } else {
                loop {
                    v += 1;
                    if !get(v).is_ascii_digit() {
                        break;
                    }
                }
                n = limit;
                failed = true;
                break;
            }
        }
    }
    (n, v, failed)
}

impl ModState {
    /// `bam_parse_basemod`. `Err(())` where htslib returns -1 (it logs why).
    #[allow(clippy::result_unit_err)]
    pub fn parse(&mut self, b: &Bam) -> Result<(), ()> {
        self.seq_pos = 0;
        self.mods.clear();
        self.mm.clear();
        self.ml.clear();
        let mm = match b.aux_get(b"MM").or_else(|| b.aux_get(b"Mm")) {
            Some(v) => v,
            None => return Ok(()),
        };
        if mm[0] != b'Z' {
            return Err(());
        }
        let l_qseq = b.l_qseq() as i64;
        if let Some(mi) = b.aux_get(b"MN")
            && crate::sort::record::aux2i(mi) != l_qseq
            && l_qseq != 0
        {
            return Err(());
        }
        let ml = b.aux_get(b"ML").or_else(|| b.aux_get(b"Ml"));
        let mut has_ml = false;
        if let Some(ml) = ml {
            if ml[0] != b'B' || ml[1] != b'C' {
                return Err(());
            }
            let n = u32::from_le_bytes([ml[2], ml[3], ml[4], ml[5]]) as usize;
            self.ml.extend_from_slice(&ml[6..6 + n.min(ml.len() - 6)]);
            has_ml = true;
        }
        let ml_end = self.ml.len() as isize;
        let s = &mm[1..];
        let z = s.iter().position(|&c| c == 0).unwrap_or(s.len());
        self.mm.extend_from_slice(&s[..z]);
        self.mm.push(0);
        let rev = b.flag() & BAM_FREVERSE != 0;
        let mut freq = [0i64; 16];
        if rev {
            for i in 0..b.l_qseq() {
                freq[b.seqi(i) as usize] += 1;
            }
            freq[15] = l_qseq;
        }
        let m = &self.mm;
        let at = |i: usize| m.get(i).copied().unwrap_or(0);
        let mut cp = 0usize;
        let mut mlp: isize = 0;
        while at(cp) != 0 {
            while at(cp) != 0 {
                let mut btype = at(cp);
                cp += 1;
                if !matches!(btype, b'A' | b'C' | b'G' | b'T' | b'U' | b'N') {
                    return Err(());
                }
                if btype == b'U' {
                    btype = b'T';
                }
                let btype = SEQ_NT16_TABLE[btype as usize];
                if at(cp) != b'+' && at(cp) != b'-' {
                    return Err(());
                }
                let strand = at(cp);
                cp += 1;
                let mut ms = cp;
                let mut chebi: i64 = 0;
                if at(cp).is_ascii_digit() {
                    let (v, end, failed) = str2uint31(m, cp);
                    if end == cp || failed {
                        return Err(());
                    }
                    chebi = v as i64;
                    cp = end;
                    ms = cp - 1;
                } else {
                    while at(cp) != 0 && at(cp).is_ascii_alphabetic() {
                        cp += 1;
                    }
                    if at(cp) == 0 {
                        return Err(());
                    }
                }
                let me = cp;
                // `.` / `?` (implicit / explicit) only matter to `bam_mods_query_type`.
                if at(cp) == b'.' || at(cp) == b'?' {
                    cp += 1;
                } else if at(cp) != b',' && at(cp) != b';' {
                    return Err(());
                }
                let stride = (me - ms) as isize;
                let mut ndelta: isize = 0;
                let delta: i64;
                let mut cp_end: Option<usize> = None;
                if rev {
                    let mut total_seq: i64 = 0;
                    loop {
                        if at(cp) == b',' {
                            cp += 1;
                        }
                        if at(cp) == 0 || at(cp) == b';' {
                            break;
                        }
                        let (v, end, failed) = str2uint31(m, cp);
                        if end == cp || failed {
                            return Err(());
                        }
                        cp = end;
                        cp_end = Some(end);
                        total_seq += v as i64 + 1;
                        ndelta += 1;
                    }
                    delta = freq[SEQI_RC[btype as usize]] - total_seq;
                } else if at(cp) == b',' {
                    let (v, end, failed) = str2uint31(m, cp + 1);
                    if end == cp + 1 || failed {
                        return Err(());
                    }
                    delta = v as i64;
                    cp_end = Some(end);
                } else {
                    delta = i64::from(i32::MAX);
                    cp_end = Some(cp);
                }
                let mut n: isize = 0;
                while ms < me {
                    if delta < 0 {
                        return Err(());
                    }
                    let typ = if chebi != 0 {
                        -(chebi as i32)
                    } else {
                        i32::from(m[ms] as i8)
                    };
                    let (mm_at, mm_end, mlo) = if rev {
                        (
                            me + 1,
                            cp_end,
                            has_ml.then_some(mlp + n + (ndelta - 1) * stride),
                        )
                    } else {
                        (cp_end.unwrap_or(cp), None, has_ml.then_some(mlp + n))
                    };
                    self.mods.push(ModType {
                        typ,
                        canonical: btype,
                        strand: u8::from(strand == b'-'),
                        count: delta as i32,
                        mm: mm_at,
                        mm_end,
                        ml: mlo,
                        stride,
                    });
                    if self.mods.len() >= MAX_BASE_MOD {
                        return Err(());
                    }
                    ms += 1;
                    n += 1;
                }
                if has_ml {
                    if rev {
                        mlp += ndelta * stride;
                    } else {
                        while at(cp) != 0 && at(cp) != b';' {
                            if at(cp) == b',' {
                                mlp += stride;
                            }
                            cp += 1;
                        }
                    }
                    if mlp > ml_end {
                        return Err(());
                    }
                } else if let (Some(e), true) = (cp_end, rev) {
                    cp = e;
                } else {
                    while at(cp) != 0 && at(cp) != b';' {
                        cp += 1;
                    }
                }
                if at(cp) == 0 {
                    return Err(());
                }
                cp += 1;
            }
        }
        if has_ml && mlp != ml_end {
            return Err(());
        }
        Ok(())
    }

    fn ml_at(&self, p: Option<isize>) -> i32 {
        match p {
            None => -1,
            Some(o) if o >= 0 && (o as usize) < self.ml.len() => i32::from(self.ml[o as usize]),
            Some(_) => 0,
        }
    }

    /// `bam_mods_at_next_pos`: mods at the next sequence position (into `out`, cleared first).
    /// `Err` where htslib returns -1.
    #[allow(clippy::result_unit_err)]
    pub fn next_pos(&mut self, b: &Bam, out: &mut Vec<BaseMod>) -> Result<(), ()> {
        out.clear();
        if self.seq_pos >= b.l_qseq() {
            return Ok(());
        }
        let rev = b.flag() & BAM_FREVERSE != 0;
        let mut base = b.seqi(self.seq_pos) as usize;
        self.seq_pos += 1;
        if rev {
            base = SEQI_RC[base];
        }
        let nmods = self.mods.len();
        let mut i = 0;
        while i < nmods {
            let md = self.mods[i];
            if md.canonical as usize != base && md.canonical != 15 {
                i += 1;
                continue;
            }
            let c = self.mods[i].count;
            self.mods[i].count = c.wrapping_sub(1);
            if c > 0 {
                i += 1;
                continue;
            }
            let mm_ptr = md.mm;
            if out.len() < MAX_BASE_MOD {
                out.push(BaseMod {
                    modified_base: md.typ,
                    canonical_base: SEQ_NT16_STR[md.canonical as usize],
                    strand: md.strand,
                    qual: self.ml_at(md.ml),
                });
            }
            let step = if rev { -md.stride } else { md.stride };
            if let Some(p) = &mut self.mods[i].ml {
                *p += step;
            }
            let at = |k: usize| self.mm.get(k).copied().unwrap_or(0);
            if rev {
                let Some(end) = md.mm_end else {
                    return Err(());
                };
                if end < 1 || end - 1 < md.mm {
                    return Err(());
                }
                let mut cp = end - 1;
                while cp != md.mm {
                    if at(cp) == b',' {
                        break;
                    }
                    cp -= 1;
                }
                let count = if cp != md.mm {
                    let (v, _, failed) = str2uint31(&self.mm, cp + 1);
                    if failed {
                        return Err(());
                    }
                    v as i32
                } else {
                    i32::MAX
                };
                self.mods[i].mm_end = Some(cp);
                self.mods[i].count = count;
            } else if at(md.mm) == b',' {
                let (v, end, failed) = str2uint31(&self.mm, md.mm + 1);
                if failed {
                    return Err(());
                }
                self.mods[i].count = v as i32;
                self.mods[i].mm = end;
            } else {
                self.mods[i].count = i32::MAX;
            }
            let mut j = i + 1;
            while j < nmods && self.mods[j].mm == mm_ptr {
                let mj = self.mods[j];
                if out.len() < MAX_BASE_MOD {
                    out.push(BaseMod {
                        modified_base: mj.typ,
                        canonical_base: SEQ_NT16_STR[mj.canonical as usize],
                        strand: mj.strand,
                        qual: self.ml_at(mj.ml),
                    });
                }
                self.mods[j].count = self.mods[i].count;
                self.mods[j].mm = self.mods[i].mm;
                let step = if rev { -mj.stride } else { mj.stride };
                if let Some(p) = &mut self.mods[j].ml {
                    *p += step;
                }
                j += 1;
            }
            i = j;
        }
        Ok(())
    }

    /// `bam_mods_at_qpos`: march forward to `qpos`; `out` holds the mods found at the last
    /// position visited (empty when the state was already past `qpos`).
    #[allow(clippy::result_unit_err)]
    pub fn at_qpos(&mut self, b: &Bam, qpos: usize, out: &mut Vec<BaseMod>) -> Result<(), ()> {
        out.clear();
        while self.seq_pos <= qpos && self.seq_pos < b.l_qseq() {
            self.next_pos(b, out)?;
        }
        Ok(())
    }
}

/// Append `[...]` markup for `mods` as mpileup prints it (`+m200`, `-(76792)`, ...).
pub fn format_mods(mods: &[BaseMod], out: &mut Vec<u8>) {
    out.push(b'[');
    for m in mods {
        out.push(if m.strand != 0 { b'-' } else { b'+' });
        if m.modified_base < 0 {
            out.push(b'(');
            out.extend_from_slice((-i64::from(m.modified_base)).to_string().as_bytes());
            out.push(b')');
        } else {
            out.push(m.modified_base as u8);
        }
        if m.qual >= 0 {
            out.extend_from_slice(m.qual.to_string().as_bytes());
        }
    }
    out.push(b']');
}
