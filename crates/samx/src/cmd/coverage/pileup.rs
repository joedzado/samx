//! htslib 1.25 `bam_plp_*` / `bam_mplp_*` (sam.c), reduced to what `samtools coverage` reads
//! from each pileup position: how many reads cover it, how many of those are deletions or
//! reference skips, and the base qualities of the rest.
//!
//! Kept exactly: the buffer and its removal timing, `maxcnt` (a record starting at the current
//! pileup position is dropped while the buffer holds more than `maxcnt` records, counting the
//! spare tail node), the CIGAR state machine of `resolve_cigar2` (one operation step per
//! position), the sort checks, and the multi-file merge on (tid as unsigned, pos).

use std::io;

use crate::cmd::depth::input::Rec;
use samx_core::rawbam::cigar_type;

const MEX: u32 = (1 << 0) | (1 << 7) | (1 << 8);
const MEXDN: u32 = MEX | (1 << 2) | (1 << 3);
const IS: u32 = (1 << 1) | (1 << 4);

#[derive(Default)]
struct Node {
    tid: i32,
    beg: i64,
    end: i64,
    cigar: Vec<u32>,
    qual: Vec<u8>,
    l_qseq: usize,
    /// cstate_t
    k: i32,
    x: i64,
    y: i64,
}

impl Node {
    /// `resolve_cigar2` at `pos`: (is deletion or ref skip, qpos).
    fn resolve(&mut self, pos: i64) -> (bool, i64) {
        let n = self.cigar.len() as i32;
        let op = |k: i32| self.cigar[k as usize] & 0xf;
        let ln = |k: i32| i64::from(self.cigar[k as usize] >> 4);
        if self.k == -1 {
            if n == 1 && MEX & (1 << op(0)) != 0 {
                self.k = 0;
                self.x = self.beg;
                self.y = 0;
            } else {
                self.x = self.beg;
                self.y = 0;
                let mut k = 0;
                while k < n {
                    let t = cigar_type(op(k));
                    if t & 2 != 0 {
                        break;
                    } else if t & 1 != 0 {
                        self.y += ln(k);
                    }
                    k += 1;
                }
                self.k = k;
            }
        } else if self.k < n {
            let l = ln(self.k);
            if pos - self.x >= l && self.k + 1 < n {
                if MEX & (1 << op(self.k)) != 0 {
                    self.y += l;
                }
                self.x += l;
                if MEXDN & (1 << op(self.k + 1)) != 0 {
                    self.k += 1;
                } else {
                    let mut k = self.k + 1;
                    while k < n {
                        let o = op(k);
                        if MEXDN & (1 << o) != 0 {
                            break;
                        } else if IS & (1 << o) != 0 {
                            self.y += ln(k);
                        }
                        k += 1;
                    }
                    self.k = k;
                }
            }
        }
        if self.k >= n {
            // htslib asserts here; unreachable for records that cover `pos`.
            return (false, self.y);
        }
        let o = op(self.k);
        if MEX & (1 << o) != 0 {
            (false, self.y + (pos - self.x))
        } else if o == 2 || o == 3 {
            (true, self.y)
        } else {
            (false, 0)
        }
    }
}

/// What `coverage` takes from one file's reads at one position.
#[derive(Clone, Copy, Debug, Default)]
pub struct Summary {
    pub n_plp: i32,
    /// `n_plp` minus deletions/ref skips and bases under the quality threshold.
    pub depth: i32,
    pub summed_baseq: u64,
    pub quality_bases: u64,
    /// A read had no quality at its query position (SEQ `*`).
    pub missing_qual: bool,
}

/// One file's `bam_plp_t`.
pub struct Plp {
    slab: Vec<Node>,
    list: Vec<u32>,
    free: Vec<u32>,
    tail: u32,
    tid: i32,
    pos: i64,
    max_tid: i32,
    max_pos: i64,
    is_eof: bool,
    pub error: bool,
    maxcnt: i32,
    min_baseq: i32,
    scratch: Rec,
}

impl Plp {
    pub fn new(maxcnt: i32, min_baseq: i32) -> Self {
        Plp {
            slab: vec![Node::default()],
            list: Vec::new(),
            free: Vec::new(),
            tail: 0,
            tid: 0,
            pos: 0,
            max_tid: -1,
            max_pos: -1,
            is_eof: false,
            error: false,
            maxcnt,
            min_baseq,
            scratch: Rec::default(),
        }
    }

    fn alloc(&mut self) -> u32 {
        match self.free.pop() {
            Some(i) => i,
            None => {
                self.slab.push(Node::default());
                (self.slab.len() - 1) as u32
            }
        }
    }

    /// `bam_plp_push`. `Err` = unsorted input (an error is printed).
    fn push(&mut self, b: Option<&Rec>) -> Result<(), ()> {
        let Some(b) = b else {
            self.is_eof = true;
            return Ok(());
        };
        if b.tid < 0 || b.flag & 4 != 0 {
            return Ok(());
        }
        let cnt = self.list.len() as i64 + 1;
        if self.tid == b.tid && self.pos == b.pos && cnt > i64::from(self.maxcnt) {
            return Ok(());
        }
        let t = &mut self.slab[self.tail as usize];
        t.tid = b.tid;
        t.beg = b.pos;
        t.end = b.pos + b.rlen();
        t.cigar.clear();
        t.cigar.extend_from_slice(&b.cigar);
        t.qual.clear();
        t.qual.extend_from_slice(&b.qual);
        t.l_qseq = b.l_qseq;
        t.k = -1;
        t.x = 0;
        t.y = 0;
        let (tid, beg, end) = (t.tid, t.beg, t.end);
        if tid < self.max_tid {
            eprintln!("[E::bam_plp_push] The input is not sorted (chromosomes out of order)");
            self.error = true;
            return Err(());
        }
        if tid == self.max_tid && beg < self.max_pos {
            eprintln!("[E::bam_plp_push] The input is not sorted (reads out of order)");
            self.error = true;
            return Err(());
        }
        self.max_tid = tid;
        self.max_pos = beg;
        if end > self.pos || tid > self.tid {
            let next = self.alloc();
            self.list.push(self.tail);
            self.tail = next;
        }
        Ok(())
    }

    /// `bam_plp64_next`: the next position with reads, if the buffer can tell yet.
    fn next(&mut self, out: &mut Summary) -> Result<Option<(i32, i64)>, ()> {
        if self.error {
            return Err(());
        }
        *out = Summary::default();
        if self.is_eof && self.list.is_empty() {
            return Ok(None);
        }
        while self.is_eof
            || self.max_tid > self.tid
            || (self.max_tid == self.tid && self.max_pos > self.pos)
        {
            let (tid, pos) = (self.tid, self.pos);
            let mut s = Summary::default();
            let mut w = 0;
            for r in 0..self.list.len() {
                let id = self.list[r];
                let node = &mut self.slab[id as usize];
                if node.tid < tid || (node.tid == tid && node.end <= pos) {
                    self.free.push(id);
                    continue;
                }
                if node.tid == tid && node.beg <= pos {
                    s.n_plp += 1;
                    let (is_del, qpos) = node.resolve(pos);
                    if is_del {
                        s.depth -= 1;
                    } else if qpos >= 0 && (qpos as u64) < node.l_qseq as u64 {
                        let q = node.qual.get(qpos as usize).map_or(0xff, |&q| q);
                        if i32::from(q) < self.min_baseq {
                            s.depth -= 1;
                        } else {
                            s.summed_baseq += u64::from(q);
                            s.quality_bases += 1;
                        }
                    } else {
                        s.missing_qual = true;
                    }
                }
                self.list[w] = id;
                w += 1;
            }
            self.list.truncate(w);
            s.depth += s.n_plp;
            *out = s;
            let head = self.list.first().copied().unwrap_or(self.tail);
            let (htid, hbeg) = {
                let h = &self.slab[head as usize];
                (h.tid, h.beg)
            };
            if !self.list.is_empty() && self.tid > htid {
                eprintln!("[E::bam_plp64_next] Unsorted input. Pileup aborts");
                self.error = true;
                return Err(());
            }
            if self.tid < htid {
                self.tid = htid;
                self.pos = hbeg;
            } else if self.pos < hbeg {
                self.pos = hbeg;
            } else {
                self.pos += 1;
            }
            if s.n_plp > 0 {
                return Ok(Some((tid, pos)));
            }
            if self.is_eof && self.list.is_empty() {
                break;
            }
        }
        *out = Summary::default();
        Ok(None)
    }

    /// `bam_plp64_auto` with `read` as the record callback (`Ok(false)` at the end).
    fn auto<F>(&mut self, read: &mut F, out: &mut Summary) -> Result<Option<(i32, i64)>, ()>
    where
        F: FnMut(&mut Rec) -> io::Result<bool>,
    {
        if self.error {
            return Err(());
        }
        if let Some(p) = self.next(out)? {
            return Ok(Some(p));
        }
        if self.is_eof {
            return Ok(None);
        }
        let mut b = std::mem::take(&mut self.scratch);
        let result = loop {
            match read(&mut b) {
                Ok(true) => {
                    if self.push(Some(&b)).is_err() {
                        break Err(());
                    }
                    match self.next(out) {
                        Ok(Some(p)) => break Ok(Some(p)),
                        Ok(None) => {}
                        Err(()) => break Err(()),
                    }
                }
                Ok(false) => {
                    let _ = self.push(None);
                    break self.next(out);
                }
                Err(e) => {
                    eprintln!("samtools coverage: {e}");
                    self.error = true;
                    break Err(());
                }
            }
        };
        self.scratch = b;
        result
    }
}

/// `bam_mplp_t` over several files.
pub struct Mplp {
    pub iters: Vec<Plp>,
    min_tid: i32,
    min_pos: i64,
    tid: Vec<i32>,
    pos: Vec<i64>,
    has: Vec<bool>,
    pub summary: Vec<Summary>,
}

impl Mplp {
    pub fn new(n: usize, maxcnt: i32, min_baseq: i32) -> Self {
        Mplp {
            iters: (0..n).map(|_| Plp::new(maxcnt, min_baseq)).collect(),
            min_tid: -1,
            min_pos: i64::MAX,
            tid: vec![-1; n],
            pos: vec![i64::MAX; n],
            has: vec![false; n],
            summary: vec![Summary::default(); n],
        }
    }

    /// `bam_mplp64_auto`: the next position over all files; `active[i]` tells whether file `i`
    /// has reads there (its [`Summary`] is in `self.summary[i]`). `read(i, rec)` reads file `i`.
    pub fn auto<F>(&mut self, active: &mut [bool], mut read: F) -> Result<Option<(i32, i64)>, ()>
    where
        F: FnMut(usize, &mut Rec) -> io::Result<bool>,
    {
        let mut new_min_pos = i64::MAX;
        let mut new_min_tid = u32::MAX;
        for i in 0..self.iters.len() {
            if self.pos[i] == self.min_pos && self.tid[i] == self.min_tid {
                let r = self.iters[i].auto(&mut |b: &mut Rec| read(i, b), &mut self.summary[i]);
                let r = match r {
                    Ok(r) => r,
                    Err(()) => return Err(()),
                };
                if self.iters[i].error {
                    return Err(());
                }
                match r {
                    Some((t, p)) => {
                        self.tid[i] = t;
                        self.pos[i] = p;
                        self.has[i] = true;
                    }
                    None => {
                        self.tid[i] = 0;
                        self.pos[i] = 0;
                        self.has[i] = false;
                    }
                }
            }
            if self.has[i] {
                let t = self.tid[i] as u32;
                if t < new_min_tid {
                    new_min_tid = t;
                    new_min_pos = self.pos[i];
                } else if t == new_min_tid && self.pos[i] < new_min_pos {
                    new_min_pos = self.pos[i];
                }
            }
        }
        self.min_pos = new_min_pos;
        self.min_tid = new_min_tid as i32;
        if new_min_pos == i64::MAX {
            return Ok(None);
        }
        // bam_mplp_auto: positions must fit an int.
        if new_min_pos >= i64::from(i32::MAX) {
            eprintln!("[E::bam_mplp_auto] Position {new_min_pos} too large");
            return Err(());
        }
        for i in 0..self.iters.len() {
            active[i] = self.has[i] && self.pos[i] == self.min_pos && self.tid[i] == self.min_tid;
        }
        Ok(Some((self.min_tid, self.min_pos)))
    }
}
