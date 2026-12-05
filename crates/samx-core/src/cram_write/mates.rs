//! What htslib's mate attachment does to decoded records.
//!
//! htslib's encoder (`process_one_read`) links two reads of a template within a slice when their
//! mate fields look consistent and stores the pair "attached": the decoder (`cram_decode_slice_xref`)
//! then rebuilds RNEXT, PNEXT, TLEN and the mate flags from the reads themselves. Its checks miss
//! a few fields and its TLEN rules differ from the input's in places (an unmapped read of an
//! attached pair decodes with TLEN 0, references clip the encoder's alignment ends, ...), so the
//! decoded values can differ from the input. samx stores every read detached; to decode the same,
//! it stores the values htslib's decoder would produce for the reads htslib would attach.
//!
//! With `lossy_names` htslib drops the names of attached reads (the decoder makes them up from
//! the file name), so there samx attaches the same reads for real: [`Attached::link`].

use std::collections::HashMap;
use std::collections::hash_map::Entry;

const PAIRED: u16 = 0x1;
const UNMAP: u16 = 0x4;
const MUNMAP: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MREVERSE: u16 = 0x20;
const READ1: u16 = 0x40;
const READ2: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// A read as the encoder sees it.
pub(super) struct MateIn<'a> {
    pub name: &'a [u8],
    pub flags: u16,
    pub ref_id: i32,
    /// 1-based position (`cr->apos`).
    pub apos: i64,
    /// The encoder's alignment end (`cr->aend`, clipped to the reference).
    pub aend: i64,
    /// The decoder's alignment end.
    pub aend_dec: i64,
    /// RNEXT as stored when detached.
    pub mate_ref: i32,
    /// `MAX(bam_mate_pos + 1, 0)`
    pub np: i64,
    pub tlen: i64,
    /// `CRAM_FLAG_DISCARD_NAME` (`lossy_read_names`).
    pub discard: bool,
}

/// How a read is stored when attached for real.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Link {
    Detached,
    /// Attached; the next read of the template is this slice record (`CRAM_FLAG_MATE_DOWNSTREAM`).
    Downstream(usize),
    /// Attached, last of its template.
    Last,
}

pub(super) struct Attached {
    /// What the decoder makes of each attached read (`None`: detached).
    pub dec: Vec<Option<MateOut>>,
    pub link: Vec<Link>,
}

/// Decoded mate fields of an attached read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct MateOut {
    pub flags: u16,
    pub mate_ref: i32,
    /// 1-based (`NP`).
    pub np: i64,
    pub tlen: i64,
}

#[derive(Clone, Copy)]
struct State {
    detached: bool,
    downstream: bool,
    mate_line: usize,
    mate_pos: i64,
    mate_unmap: bool,
    mate_rev: bool,
    tlen: i64,
}

/// One slice: which reads htslib attaches (`process_one_read`) and their decoded mate fields.
/// `lossy` is the `lossy_names` option, which also sets `tlen_approx` and `tlen_zero`.
pub(super) fn attach(recs: &[MateIn<'_>], lossy: i32) -> Attached {
    let tz = lossy != 0;
    let approx = i64::from(lossy);
    let n = recs.len();
    let mut st: Vec<State> = Vec::with_capacity(n);
    let mut pairs: [HashMap<&[u8], u32>; 2] = [HashMap::new(), HashMap::new()];
    let mut any = false;
    for (rnum, r) in recs.iter().enumerate() {
        st.push(State {
            detached: true,
            downstream: false,
            mate_line: 0,
            mate_pos: r.np,
            mate_unmap: r.flags & MUNMAP != 0,
            mate_rev: r.flags & MREVERSE != 0,
            tlen: r.tlen,
        });
        if r.flags & PAIRED == 0 {
            continue;
        }
        let r12 = (u32::from(r.flags & READ1 != 0) << 30) | (u32::from(r.flags & READ2 != 0) << 31);
        let sec = usize::from(r.flags & SECONDARY != 0);
        let mut e = match pairs[sec].entry(r.name) {
            Entry::Vacant(v) => {
                v.insert(rnum as u32 | r12);
                continue;
            }
            Entry::Occupied(o) => o,
        };
        let v = *e.get();
        let pi = (v & ((1 << 30) - 1)) as usize;
        let (p, ps) = (&recs[pi], st[pi]);
        let aleft = r.apos.min(p.apos);
        let aright = r.aend.max(p.aend);
        let sign: i64 = if r.apos < p.apos {
            1
        } else if r.apos > p.apos {
            -1
        } else if r.flags & READ1 != 0 {
            1
        } else {
            -1
        };
        let span = aright - aleft + 1;
        let tlen_bad = |t: i64, want: i64| (t != 0 && (t - want).abs() > approx) || (t == 0 && !tz);
        let ok = !(v & (1 << 30) != 0 && r.flags & READ1 != 0)
            && !(v & (1 << 31) != 0 && r.flags & READ2 != 0)
            && (tz || r.np == p.apos)
            && (r.flags & MUNMAP != 0) == (p.flags & UNMAP != 0)
            && (r.flags & MREVERSE != 0) == (p.flags & REVERSE != 0)
            && (p.ref_id == r.ref_id || (tz && p.ref_id == -1))
            && (ps.mate_pos == r.apos || (tz && ps.mate_pos == 0))
            && (p.flags & MUNMAP != 0) == ps.mate_unmap
            && (p.flags & MREVERSE != 0) == ps.mate_rev
            && (r.flags | p.flags) & SUPPLEMENTARY == 0
            && !(tz && !(r.discard && p.discard))
            && !tlen_bad(r.tlen, sign * span)
            && !tlen_bad(ps.tlen, -sign * span);
        if !ok {
            continue;
        }
        any = true;
        st[rnum] = State {
            detached: false,
            downstream: false,
            mate_line: 0,
            mate_pos: p.apos,
            mate_unmap: p.flags & MUNMAP != 0,
            mate_rev: p.flags & MREVERSE != 0,
            tlen: sign * span,
        };
        st[pi].detached = false;
        st[pi].downstream = true;
        st[pi].mate_line = rnum;
        e.insert(rnum as u32 | (v & (3 << 30)) | r12);
    }
    let link = st
        .iter()
        .map(|s| match (s.detached, s.downstream) {
            (true, _) => Link::Detached,
            (false, true) => Link::Downstream(s.mate_line),
            (false, false) => Link::Last,
        })
        .collect();
    let mut out = vec![None; n];
    if !any {
        return Attached { dec: out, link };
    }

    // The decoder.
    let mut ml: Vec<Option<usize>> = st
        .iter()
        .map(|s| s.downstream.then_some(s.mate_line))
        .collect();
    let mut tl: Vec<Option<i64>> = vec![None; n];
    for rec in 0..n {
        if st[rec].detached {
            continue;
        }
        let Some(mate) = ml[rec] else {
            // Not reached: a chain's last read is linked back once its first is decoded.
            out[rec] = Some(MateOut {
                flags: recs[rec].flags,
                mate_ref: if recs[rec].flags & PAIRED != 0 { 0 } else { -1 },
                np: 0,
                tlen: 0,
            });
            continue;
        };
        if tl[rec].is_none() {
            let mut aleft = recs[rec].apos;
            let mut aright = recs[rec].aend_dec;
            let (mut left_cnt, mut right_cnt) = (0, 0);
            let mut rf = recs[rec].ref_id;
            let mut id2 = rec;
            loop {
                let c = &recs[id2];
                if aleft > c.apos {
                    aleft = c.apos;
                    left_cnt = 1;
                } else if aleft == c.apos {
                    left_cnt += 1;
                }
                if aright < c.aend_dec {
                    aright = c.aend_dec;
                    right_cnt = 1;
                } else if aright == c.aend_dec {
                    right_cnt += 1;
                }
                match ml[id2] {
                    None => {
                        ml[id2] = Some(rec);
                        break;
                    }
                    Some(m) => id2 = m,
                }
                if recs[id2].ref_id != rf {
                    rf = -1;
                }
                if id2 == rec {
                    break;
                }
            }
            let mut t = if rf != -1 { aright - aleft + 1 } else { 0 };
            if rf != -1 {
                let c = &recs[rec];
                if c.apos == aleft && (c.aend_dec < aright || left_cnt <= 1) {
                    tl[rec] = Some(t);
                    t = -t;
                } else if c.apos == aleft && c.aend_dec == aright && left_cnt > 1 && right_cnt > 1 {
                    if c.flags & READ1 != 0 {
                        tl[rec] = Some(t);
                        t = -t;
                    } else {
                        tl[rec] = Some(-t);
                    }
                } else {
                    tl[rec] = Some(-t);
                }
            } else {
                tl[rec] = Some(0);
            }
            let mut id2 = ml[rec].unwrap_or(rec);
            while id2 != rec {
                tl[id2] = Some(t);
                id2 = ml[id2].unwrap_or(rec);
            }
        }
        let m = ml[rec].unwrap_or(mate);
        let c = &recs[rec];
        let mut flags = c.flags | PAIRED;
        let mut t = tl[rec].unwrap_or(0);
        if recs[m].flags & UNMAP != 0 {
            flags |= MUNMAP;
            t = 0;
        }
        if c.flags & UNMAP != 0 {
            t = 0;
        }
        if recs[m].flags & REVERSE != 0 {
            flags |= MREVERSE;
        }
        out[rec] = Some(MateOut {
            flags,
            mate_ref: recs[m].ref_id,
            np: recs[m].apos,
            tlen: t,
        });
    }
    Attached { dec: out, link }
}

/// `lossy_read_names`: the reads whose whole template (`expected` reads, from the flags, `TC` and
/// `SA`) is in this slice, which may lose their names. `recs` gives each read's name and expected
/// template count.
pub(super) fn discardable(recs: &[(&[u8], i32)]) -> Vec<bool> {
    // htslib's union of the expected and observed counts; (-1, -1) once complete, (0, 0) when
    // inconsistent or over.
    let mut seen: HashMap<&[u8], (i32, i32)> = HashMap::with_capacity(recs.len());
    for &(name, e) in recs {
        match seen.entry(name) {
            Entry::Vacant(v) => {
                v.insert((e, 1));
            }
            Entry::Occupied(mut o) => {
                let (oe, oc) = *o.get();
                *o.get_mut() = if oe != e {
                    (0, 0)
                } else if oc.wrapping_add(1) == e {
                    (-1, -1)
                } else {
                    (oe, oc.wrapping_add(1))
                };
            }
        }
    }
    recs.iter()
        .map(|(name, _)| seen[name] == (-1, -1))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(
        name: &'static [u8],
        flags: u16,
        apos: i64,
        aend: i64,
        np: i64,
        tlen: i64,
    ) -> MateIn<'static> {
        MateIn {
            name,
            flags,
            ref_id: 0,
            apos,
            aend,
            aend_dec: if flags & UNMAP != 0 { apos } else { aend },
            mate_ref: 0,
            np,
            tlen,
            discard: true,
        }
    }

    #[test]
    fn proper_pair_decodes_as_stored() {
        let r = [
            rec(b"a", 0x63, 100, 174, 200, 175),
            rec(b"a", 0x93, 200, 274, 100, -175),
        ];
        let o = attach(&r, 0).dec;
        assert_eq!(
            o[0],
            Some(MateOut {
                flags: 0x63,
                mate_ref: 0,
                np: 200,
                tlen: 175
            })
        );
        assert_eq!(
            o[1],
            Some(MateOut {
                flags: 0x93,
                mate_ref: 0,
                np: 100,
                tlen: -175
            })
        );
    }

    #[test]
    fn unmapped_mate_gets_tlen_zero() {
        // samtools view.fetch-pairs: 69/137 with TLEN 183/-183; the unmapped read's encoder end
        // is 0 in no-ref mode.
        let r = [
            rec(b"a", 69, 25019918, 0, 25020026, 183),
            rec(b"a", 137, 25020026, 25020100, 25019918, -183),
        ];
        let o = attach(&r, 0).dec;
        assert_eq!(o[0].map(|m| m.tlen), Some(0));
        assert_eq!(o[1].map(|m| m.tlen), Some(0));
    }

    #[test]
    fn inconsistent_pairs_stay_detached() {
        let r = [
            rec(b"a", 0x63, 100, 174, 200, 170),
            rec(b"a", 0x93, 200, 274, 100, -175),
        ];
        assert_eq!(attach(&r, 0).dec, vec![None, None]);
        // lossy_names=1 allows TLEN one out, and links the pair.
        let a = attach(&r, 0);
        assert_eq!(a.link, vec![Link::Detached, Link::Detached]);
        let r = [
            rec(b"a", 0x63, 100, 174, 200, 174),
            rec(b"a", 0x93, 200, 274, 100, -175),
        ];
        assert_eq!(attach(&r, 1).link, vec![Link::Downstream(1), Link::Last]);
    }

    #[test]
    fn discard_needs_the_whole_template() {
        let d = discardable(&[
            (b"a", 2),
            (b"b", 2),
            (b"a", 2),
            (b"c", 1),
            (b"d", 2),
            (b"d", 2),
            (b"d", 2),
        ]);
        assert_eq!(d, vec![true, false, true, false, false, false, false]);
    }
}
