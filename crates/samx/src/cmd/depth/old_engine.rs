//! The depth engine as it was before the difference-array rewrite (a count per base), kept
//! for tests: `tests::engine_matches_the_per_base_engine` compares the two on random input.

#![allow(dead_code)]

use std::io::{self, Write};

use super::input::{Itr, Rec};
use super::{Fail, Opt, err, slot, tid2len, tid2name};
use samx_core::rawbam::RefSeq;

/// kstring with C semantics: `l` can move back over bytes that stay in memory.
pub(super) struct OldKStr {
    mem: Vec<u8>,
    l: usize,
}

impl OldKStr {
    fn put(&mut self, b: &[u8]) {
        let end = self.l + b.len();
        if end > self.mem.len() {
            self.mem.resize(end, 0);
        }
        self.mem[self.l..end].copy_from_slice(b);
        self.l = end;
    }
    fn putc(&mut self, c: u8) {
        self.put(&[c]);
    }
    fn put_num(&mut self, v: u64) {
        let mut tmp = [0u8; 20];
        let mut i = tmp.len();
        let mut v = v;
        loop {
            i -= 1;
            tmp[i] = b'0' + (v % 10) as u8;
            v /= 10;
            if v == 0 {
                break;
            }
        }
        self.put(&tmp[i..]);
    }
    fn put_i64(&mut self, v: i64) {
        if v < 0 {
            self.putc(b'-');
        }
        self.put_num(v.unsigned_abs());
    }
    fn line(&self) -> &[u8] {
        &self.mem[..self.l]
    }
}

pub(super) struct OldHist {
    size: usize,
    hist: Vec<Vec<i32>>,
    end_pos: Vec<i64>,
    last_output: i64,
    last_ref: i32,
    nfiles: usize,
    ref_name: Vec<u8>,
    ks: OldKStr,
    beg: i64,
    end: i64,
    tid: i32,
}

pub(super) struct OldDepth<'a, W: Write> {
    opt: &'a Opt,
    out: W,
    dh: OldHist,
}

impl<W: Write> OldDepth<'_, W> {
    fn bed_skip(&self, name: &[u8], i: i64) -> bool {
        self.opt
            .bed
            .as_ref()
            .is_some_and(|b| !b.overlaps(name, i, i + 1))
    }

    fn zero_region(&mut self, name: &[u8], mut start: i64, mut end: i64) -> io::Result<()> {
        let dh = &mut self.dh;
        dh.ks.l = 0;
        dh.ks.put(name);
        dh.ks.putc(b'\t');
        let cur_l = dh.ks.l;
        if dh.beg >= 0 && start < dh.beg {
            start = dh.beg;
        }
        if dh.end >= 0 && end > dh.end {
            end = dh.end;
        }
        let mut i = start;
        while i < end {
            if let Some(b) = &self.opt.bed
                && !b.overlaps(name, i, i + 1)
            {
                i += 1;
                continue;
            }
            dh.ks.l = cur_l;
            dh.ks.put_i64(i + 1);
            for _ in 0..dh.nfiles {
                dh.ks.put(b"\t0");
            }
            dh.ks.putc(b'\n');
            self.out.write_all(dh.ks.line())?;
            i += 1;
        }
        dh.ks.l = cur_l;
        Ok(())
    }

    /// Print rows from `last_output` up to (not including) `stop` while any file has data
    /// there; returns where it stopped.
    fn flush_rows(&mut self, stop: Option<i64>) -> io::Result<i64> {
        let hmask = self.dh.size.wrapping_sub(1);
        let cur_l = self.dh.ks.l;
        let mut i = self.dh.last_output;
        loop {
            if let Some(s) = stop
                && i >= s
            {
                break;
            }
            let nf = self.dh.end_pos.iter().filter(|&&e| i < e).count();
            if nf == 0 {
                break;
            }
            if self.bed_skip(&self.dh.ref_name, i) {
                i += 1;
                continue;
            }
            let dh = &mut self.dh;
            dh.ks.l = cur_l;
            dh.ks.put_i64(i + 1);
            for n in 0..dh.nfiles {
                dh.ks.putc(b'\t');
                let d = if i < dh.end_pos[n] {
                    dh.hist[n][slot(i, hmask)]
                } else {
                    0
                };
                dh.ks.put_num(u64::from(d as u32));
            }
            dh.ks.putc(b'\n');
            self.out.write_all(dh.ks.line())?;
            i += 1;
        }
        self.dh.ks.l = cur_l;
        Ok(i)
    }

    /// `add_depth`. `b == None` flushes the end of the data.
    fn add(
        &mut self,
        h: &[RefSeq],
        b: Option<&Rec>,
        overlap_clip: i64,
        file: usize,
    ) -> Result<(), Fail> {
        self.add_inner(h, b, overlap_clip, file)
    }

    fn add_inner(
        &mut self,
        h: &[RefSeq],
        b: Option<&Rec>,
        overlap_clip: i64,
        file: usize,
    ) -> Result<(), Fail> {
        let io = |_e: io::Error| Fail;
        let new_ref = b.is_none_or(|b| b.tid != self.dh.last_ref);
        if new_ref {
            if self.dh.last_ref >= 0 {
                let cur_l = self.dh.ks.l;
                let i = self.flush_rows(None).map_err(io)?;
                if self.opt.all_pos > 0 {
                    let lr = self.dh.last_ref;
                    self.zero_region(tid2name(h, lr), i, tid2len(h, lr))
                        .map_err(io)?;
                }
                self.dh.ks.l = cur_l;
            }
            if self.opt.all_pos > 1 && self.opt.reg.is_none() {
                let lr = if self.dh.last_ref < 0 {
                    0
                } else {
                    self.dh.last_ref + 1
                };
                let rr = b.map_or(h.len() as i32, |b| b.tid);
                for r in lr..rr {
                    self.zero_region(tid2name(h, r), 0, tid2len(h, r))
                        .map_err(io)?;
                }
            }
            let Some(b) = b else {
                if self.opt.all_pos > 0 && self.opt.reg.is_some() && self.dh.last_ref < 0 {
                    let t = self.dh.tid;
                    let (beg, end) = (self.dh.beg, self.dh.end.min(tid2len(h, t)));
                    self.zero_region(tid2name(h, t), beg, end).map_err(io)?;
                }
                return Ok(());
            };
            self.dh.end_pos.fill(0);
            self.dh.last_output = if self.dh.beg >= 0 {
                b.pos.max(self.dh.beg)
            } else {
                b.pos
            };
            self.dh.last_ref = b.tid;
            self.dh.ref_name = tid2name(h, b.tid).to_vec();
            self.dh.ks.l = 0;
            let name = self.dh.ref_name.clone();
            self.dh.ks.put(&name);
            self.dh.ks.putc(b'\t');
            if self.opt.all_pos > 0 {
                self.zero_region(&name, 0, b.pos).map_err(io)?;
            }
        } else if let Some(b) = b
            && self.dh.last_output < b.pos
        {
            let cur_l = self.dh.ks.l;
            let i = self.flush_rows(Some(b.pos)).map_err(io)?;
            if self.opt.all_pos > 0 && i < b.pos {
                let name = self.dh.ref_name.clone();
                self.zero_region(&name, i, b.pos).map_err(io)?;
            }
            self.dh.ks.l = cur_l;
            self.dh.last_output = b.pos;
        }
        let b = b.expect("record");

        let mut end_pos = b.endpos();
        if b.tid < self.dh.last_ref || (self.dh.last_ref == b.tid && end_pos < self.dh.last_output)
        {
            err("Data is not position sorted: No such file or directory");
            return Err(Fail);
        }

        // Grow the ring buffer if this record spans it.
        let span = (end_pos + 1 - b.pos) as u64;
        if span >= self.dh.size as u64 {
            let old_size = self.dh.size;
            let old_mask = old_size.wrapping_sub(1);
            while span >= self.dh.size as u64 {
                self.dh.size = if self.dh.size == 0 {
                    2048
                } else {
                    2 * self.dh.size
                };
            }
            let mask = self.dh.size - 1;
            let lo = self.dh.last_output;
            for n in 0..self.dh.nfiles {
                let mut nh = vec![0i32; self.dh.size];
                if old_size > 0 {
                    let old = &self.dh.hist[n];
                    for i in lo..lo + old_size as i64 {
                        nh[slot(i, mask)] = old[slot(i, old_mask)];
                    }
                }
                self.dh.hist[n] = nh;
            }
        }
        let size = self.dh.size;
        let hmask = size - 1;
        let skip_del = self.opt.skip_del;
        let min_qual = self.opt.min_qual;
        let file_end = self.dh.end_pos[file];
        let hist = &mut self.dh.hist[file];

        // Zero coordinates this file hasn't seen yet.
        let start = file_end.max(b.pos);
        let mut i = start;
        while i < end_pos {
            hist[slot(i, hmask)] = 0;
            i += 1;
        }

        let qual = &b.qual;
        let qat = |k: usize| -> i32 { qual.get(k).map_or(0, |&q| i32::from(q)) };
        let mut i = b.pos;
        let mut spos: usize = 0;
        for &c in &b.cigar {
            let op = c & 0xf;
            let mut oplen = (c >> 4) as i64;
            match op {
                2 | 3 => {
                    if op != 2 || skip_del {
                        if i + oplen >= file_end {
                            for _ in 0..oplen {
                                if i >= file_end {
                                    hist[slot(i, hmask)] = 0;
                                }
                                i += 1;
                            }
                        } else {
                            i += oplen;
                        }
                    } else {
                        let mut k = 0;
                        if overlap_clip != 0 {
                            if i + oplen <= overlap_clip {
                                i += oplen;
                                continue;
                            } else if i < overlap_clip {
                                k = overlap_clip - i;
                                i = overlap_clip;
                            }
                        }
                        if spos < b.l_qseq {
                            let pass = i32::from(qat(spos) >= min_qual);
                            while k < oplen {
                                hist[slot(i, hmask)] += pass;
                                k += 1;
                                i += 1;
                            }
                        } else {
                            while k < oplen {
                                hist[slot(i, hmask)] += 1;
                                k += 1;
                                i += 1;
                            }
                        }
                    }
                }
                0 | 7 | 8 => {
                    if overlap_clip != 0 {
                        if i + oplen <= overlap_clip {
                            i += oplen;
                            spos += oplen as usize;
                            continue;
                        } else if i < overlap_clip {
                            oplen -= overlap_clip - i;
                            spos += (overlap_clip - i) as usize;
                            i = overlap_clip;
                        }
                    }
                    let s0 = slot(i, hmask);
                    let len = if s0 < slot(i + oplen, hmask) {
                        oplen as usize
                    } else {
                        size - s0
                    };
                    old_incr(hist, s0, len, qual, spos, min_qual);
                    if oplen as usize > len {
                        old_incr(hist, 0, oplen as usize - len, qual, spos + len, min_qual);
                    }
                    spos += oplen as usize;
                    i += oplen;
                }
                1 | 4 => spos += oplen as usize,
                5 | 6 => {}
                _ => {
                    err(format!("Unsupported cigar op '{op}'"));
                    return Err(Fail);
                }
            }
        }

        if self.dh.end >= 0 && end_pos > self.dh.end {
            end_pos = self.dh.end;
        }
        if self.dh.end_pos[file] < end_pos {
            self.dh.end_pos[file] = end_pos;
        }
        Ok(())
    }
}

/// `incr_hist_qual` from `hist[at]` for `len` counts (wrapping, never past the buffer).
#[inline]
fn old_incr(hist: &mut [i32], at: usize, len: usize, qual: &[u8], spos: usize, min_qual: i32) {
    let n = hist.len();
    if at + len <= n {
        let h = &mut hist[at..at + len];
        if min_qual == 0 {
            for x in h {
                *x += 1;
            }
        } else if spos + len <= qual.len() {
            for (x, &q) in h.iter_mut().zip(&qual[spos..spos + len]) {
                *x += i32::from(i32::from(q) >= min_qual);
            }
        } else {
            for (k, x) in h.iter_mut().enumerate() {
                let q = qual.get(spos + k).map_or(0, |&q| i32::from(q));
                *x += i32::from(q >= min_qual);
            }
        }
    } else {
        // Only reachable with CIGARs longer than the record's span (e.g. on unmapped
        // records); htslib would write past its buffer.
        for k in 0..len {
            let q = qual.get(spos + k).map_or(0, |&q| i32::from(q));
            if min_qual == 0 || q >= min_qual {
                hist[(at + k) % n] += 1;
            }
        }
    }
}

impl<'a, W: Write> OldDepth<'a, W> {
    pub(super) fn new(opt: &'a Opt, out: W, nfiles: usize, itr: Option<Itr>) -> Self {
        OldDepth {
            opt,
            out,
            dh: OldHist {
                size: 0,
                hist: vec![Vec::new(); nfiles],
                end_pos: vec![0; nfiles],
                last_output: itr.map_or(0, |t| t.beg),
                last_ref: -99,
                nfiles,
                ref_name: Vec::new(),
                ks: OldKStr {
                    mem: Vec::with_capacity(256),
                    l: 0,
                },
                beg: itr.map_or(-1, |t| t.beg),
                end: itr.map_or(-1, |t| t.end),
                tid: itr.map_or(0, |t| t.tid),
            },
        }
    }

    pub(super) fn push(
        &mut self,
        h: &[RefSeq],
        b: Option<&Rec>,
        clip: i64,
        file: usize,
    ) -> Result<(), Fail> {
        self.add(h, b, clip, file)
    }

    pub(super) fn into_out(self) -> W {
        self.out
    }
}
