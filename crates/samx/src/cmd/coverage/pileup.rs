//! htslib 1.25 `bam_plp_*` / `bam_mplp_*` (sam.c), reduced to what `samtools coverage` reads
//! from each pileup position: how many reads cover it, how many of those are deletions or
//! reference skips, and the base qualities of the rest.
//!
//! htslib walks every buffered read at every position. Here each read adds its counts to a
//! ring of per-position cells once, when the pileup reaches its first position, and a position
//! reads its cell. What decides which reads count and when is kept exactly as htslib has it: the
//! buffer and its removal timing (a read leaves when the pileup reaches its end, found with a
//! heap instead of a scan), `maxcnt` (a record starting at the current pileup position is dropped
//! while the buffer holds more than `maxcnt` records, counting the spare tail node), the jumps to
//! the oldest buffered read, the sort checks, and the multi-file merge on (tid as unsigned, pos).
//! A read's counts follow `resolve_cigar2`: a CIGAR whose reference-consuming operations all
//! have a length is walked operation by operation (what `resolve_cigar2`'s one-step-per-position
//! state machine gives for it); any other CIGAR replays the state machine position by position.
//! [`super::pileup_ref::RefPlp`] is the line-by-line port this is checked against.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::io;

use crate::cmd::depth::input::Rec;
use samx_core::rawbam::cigar_type;

const MEX: u32 = (1 << 0) | (1 << 7) | (1 << 8);
const MEXDN: u32 = MEX | (1 << 2) | (1 << 3);
const IS: u32 = (1 << 1) | (1 << 4);

/// What `coverage` takes from one file's reads at one position.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Summary {
    pub n_plp: i32,
    /// `n_plp` minus deletions/ref skips and bases under the quality threshold.
    pub depth: i32,
    pub summed_baseq: u64,
    pub quality_bases: u64,
    /// A read had no quality at its query position (SEQ `*`).
    pub missing_qual: bool,
}

/// One file's pileup (`bam_plp_t`), as [`Mplp`] drives it.
pub trait Engine {
    fn new(maxcnt: i32, min_baseq: i32) -> Self;
    /// `bam_plp64_auto` with `read` as the record callback (`Ok(false)` at the end).
    fn auto(
        &mut self,
        read: &mut dyn FnMut(&mut Rec) -> io::Result<bool>,
        out: &mut Summary,
    ) -> Result<Option<(i32, i64)>, ()>;
    fn failed(&self) -> bool;
}

/// Per-position counts while reads are added to them, for positions `pos..pos + len` of the
/// current reference (position `p` is slot `p & (len - 1)`). One array per count, so a run of
/// aligned bases is a loop the compiler can vectorise.
struct Ring {
    n_plp: Vec<i32>,
    /// deletions, reference skips and bases under the quality threshold
    out: Vec<i32>,
    /// bases whose query position is past the read's quality string (SEQ `*`)
    missing: Vec<i32>,
    summed_baseq: Vec<u64>,
}

impl Ring {
    fn new(len: usize) -> Self {
        debug_assert!(len.is_power_of_two());
        Ring {
            n_plp: vec![0; len],
            out: vec![0; len],
            missing: vec![0; len],
            summed_baseq: vec![0; len],
        }
    }

    fn len(&self) -> usize {
        self.n_plp.len()
    }

    fn slot(&self, p: i64) -> usize {
        p as usize & (self.len() - 1)
    }

    /// Read out and clear position `p`.
    fn take(&mut self, p: i64) -> Summary {
        let i = self.slot(p);
        let n_plp = std::mem::take(&mut self.n_plp[i]);
        let out = std::mem::take(&mut self.out[i]);
        let missing = std::mem::take(&mut self.missing[i]);
        let summed_baseq = std::mem::take(&mut self.summed_baseq[i]);
        Summary {
            n_plp,
            depth: n_plp.wrapping_sub(out),
            summed_baseq,
            quality_bases: u64::from(n_plp.wrapping_sub(out).wrapping_sub(missing) as u32),
            missing_qual: missing != 0,
        }
    }

    /// Copy positions `pos..pos + self.len()` into a ring of `cap` slots.
    fn grown(&self, pos: i64, cap: usize) -> Ring {
        let mut r = Ring::new(cap);
        for p in pos..pos + self.len() as i64 {
            let (i, j) = (self.slot(p), r.slot(p));
            r.n_plp[j] = self.n_plp[i];
            r.out[j] = self.out[i];
            r.missing[j] = self.missing[i];
            r.summed_baseq[j] = self.summed_baseq[i];
        }
        r
    }

    /// A deletion or reference skip at positions `p..p + len`.
    fn add_gap(&mut self, p: i64, len: usize) {
        self.for_runs(p, len, |r, i, k| {
            for x in &mut r.n_plp[i..i + k] {
                *x = x.wrapping_add(1);
            }
            for x in &mut r.out[i..i + k] {
                *x = x.wrapping_add(1);
            }
        });
    }

    /// Bases with qualities `quals` at positions `p..p + quals.len()`.
    fn add_quals(&mut self, p: i64, quals: &[u8], min_baseq: i32) {
        let mut done = 0;
        self.for_runs(p, quals.len(), |r, i, k| {
            let q = &quals[done..done + k];
            done += k;
            let n = &mut r.n_plp[i..i + k];
            let s = &mut r.summed_baseq[i..i + k];
            if min_baseq <= 0 {
                for ((n, s), &q) in n.iter_mut().zip(s.iter_mut()).zip(q) {
                    *n = n.wrapping_add(1);
                    *s = s.wrapping_add(u64::from(q));
                }
            } else {
                let o = &mut r.out[i..i + k];
                for (((n, o), s), &q) in n.iter_mut().zip(o.iter_mut()).zip(s.iter_mut()).zip(q) {
                    let low = i32::from(q) < min_baseq;
                    *n = n.wrapping_add(1);
                    *o = o.wrapping_add(i32::from(low));
                    *s = s.wrapping_add(if low { 0 } else { u64::from(q) });
                }
            }
        });
    }

    /// One base at position `p`: quality `q`, or none (query position past the qualities).
    fn add_base(&mut self, p: i64, q: Option<u8>, min_baseq: i32) {
        let i = self.slot(p);
        self.n_plp[i] = self.n_plp[i].wrapping_add(1);
        match q {
            Some(q) if i32::from(q) < min_baseq => self.out[i] = self.out[i].wrapping_add(1),
            Some(q) => self.summed_baseq[i] = self.summed_baseq[i].wrapping_add(u64::from(q)),
            None => self.missing[i] = self.missing[i].wrapping_add(1),
        }
    }

    /// Call `f(self, slot, count)` for the (at most two) contiguous slot runs of `p..p + len`.
    fn for_runs(&mut self, p: i64, len: usize, mut f: impl FnMut(&mut Ring, usize, usize)) {
        let i = self.slot(p);
        let first = len.min(self.len() - i);
        f(self, i, first);
        if first < len {
            f(self, 0, len - first);
        }
    }
}

#[derive(Default)]
struct Node {
    tid: i32,
    beg: i64,
    end: i64,
    cigar: Vec<u32>,
    qual: Vec<u8>,
    l_qseq: usize,
    removed: bool,
}

/// `resolve_cigar2`'s `cstate_t` for one read, stepped one position at a time.
struct CState {
    k: i32,
    x: i64,
    y: i64,
}

impl CState {
    /// `resolve_cigar2` at `pos`: (is deletion or ref skip, qpos).
    fn resolve(&mut self, cigar: &[u32], beg: i64, pos: i64) -> (bool, i64) {
        let n = cigar.len() as i32;
        let op = |k: i32| cigar[k as usize] & 0xf;
        let ln = |k: i32| i64::from(cigar[k as usize] >> 4);
        if self.k == -1 {
            if n == 1 && MEX & (1 << op(0)) != 0 {
                self.k = 0;
                self.x = beg;
                self.y = 0;
            } else {
                self.x = beg;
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

/// Whether walking `cigar` operation by operation gives what `resolve_cigar2` gives: only
/// operations M I D N S H P = X, and every reference-consuming one has a length (so the state
/// machine's single step per position always lands in the right operation).
fn plain(cigar: &[u32]) -> bool {
    cigar.iter().all(|&c| {
        let op = c & 0xf;
        op <= 8 && (MEXDN & (1 << op) == 0 || c >> 4 != 0)
    })
}

/// One file's `bam_plp_t`.
pub struct Plp {
    slab: Vec<Node>,
    free: Vec<u32>,
    /// Buffered reads in insertion order (removed ones leave from the front).
    order: VecDeque<u32>,
    /// How many reads at the front of `order` have had their counts added (or never will).
    added: usize,
    /// Buffered reads by (tid, end), for removal.
    ends: BinaryHeap<Reverse<(i32, i64, u32)>>,
    live: usize,
    ring: Ring,
    /// The spare tail node's record: the last one pushed (htslib's head when the buffer is empty).
    tail_tid: i32,
    tail_beg: i64,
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
            slab: Vec::new(),
            free: Vec::new(),
            order: VecDeque::new(),
            added: 0,
            ends: BinaryHeap::new(),
            live: 0,
            ring: Ring::new(1024),
            tail_tid: 0,
            tail_beg: 0,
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

    /// `bam_plp_push`. `Err` = unsorted input (an error is printed).
    fn push(&mut self, b: Option<&Rec>) -> Result<(), ()> {
        let Some(b) = b else {
            self.is_eof = true;
            return Ok(());
        };
        if b.tid < 0 || b.flag & 4 != 0 {
            return Ok(());
        }
        let cnt = self.live as i64 + 1;
        if self.tid == b.tid && self.pos == b.pos && cnt > i64::from(self.maxcnt) {
            return Ok(());
        }
        let (tid, beg, end) = (b.tid, b.pos, b.pos + b.rlen());
        self.tail_tid = tid;
        self.tail_beg = beg;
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
            let id = match self.free.pop() {
                Some(i) => i,
                None => {
                    self.slab.push(Node::default());
                    (self.slab.len() - 1) as u32
                }
            };
            let n = &mut self.slab[id as usize];
            n.tid = tid;
            n.beg = beg;
            n.end = end;
            n.cigar.clear();
            n.cigar.extend_from_slice(&b.cigar);
            n.qual.clear();
            n.qual.extend_from_slice(&b.qual);
            n.l_qseq = b.l_qseq;
            n.removed = false;
            self.order.push_back(id);
            self.ends.push(Reverse((tid, end, id)));
            self.live += 1;
        }
        Ok(())
    }

    /// Make the ring hold positions `pos..end`.
    fn reserve(&mut self, pos: i64, end: i64) {
        let need = (end - pos) as usize;
        if need <= self.ring.len() {
            return;
        }
        self.ring = self.ring.grown(pos, need.next_power_of_two());
    }

    /// Add read `id`'s counts for its positions (all at or after `pos`).
    fn add(&mut self, id: u32, pos: i64) {
        let n = &self.slab[id as usize];
        let (beg, end) = (n.beg, n.end);
        if end <= beg {
            return;
        }
        self.reserve(pos, end.max(pos));
        let n = &self.slab[id as usize];
        let min_baseq = self.min_baseq;
        let ring = &mut self.ring;
        // Quality at query position `qpos`: none past `l_qseq`; 0xff past a short quality string.
        let qual = |qpos: i64| {
            (qpos >= 0 && (qpos as u64) < n.l_qseq as u64)
                .then(|| n.qual.get(qpos as usize).map_or(0xff, |&q| q))
        };
        // htslib resolves a read's CIGAR at every processed position from the first one at or
        // after its start, with no gaps in between (the buffer's oldest read sets the jumps). A
        // read pushed after the pileup passed its start (`beg < pos`) is first resolved at `pos`,
        // from a fresh state, which `resolve` steps through as htslib does.
        if beg >= pos && plain(&n.cigar) {
            let (mut p, mut q) = (beg, 0i64);
            for &op in &n.cigar {
                let l = i64::from(op >> 4);
                match op & 0xf {
                    0 | 7 | 8 => {
                        // Query positions with a stored quality take the vectorised path.
                        let fast_end = (q + l).min(n.l_qseq.min(n.qual.len()) as i64).max(q);
                        let k = (fast_end - q) as usize;
                        if k > 0 {
                            ring.add_quals(p, &n.qual[q as usize..fast_end as usize], min_baseq);
                        }
                        for i in k as i64..l {
                            ring.add_base(p + i, qual(q + i), min_baseq);
                        }
                        p += l;
                        q += l;
                    }
                    1 | 4 => q += l,
                    2 | 3 => {
                        ring.add_gap(p, l as usize);
                        p += l;
                    }
                    _ => {}
                }
            }
            debug_assert_eq!(p, end);
        } else {
            let mut s = CState { k: -1, x: 0, y: 0 };
            for p in beg.max(pos)..end {
                let (is_del, qpos) = s.resolve(&n.cigar, beg, p);
                if is_del {
                    ring.add_gap(p, 1);
                } else {
                    ring.add_base(p, qual(qpos), min_baseq);
                }
            }
        }
    }

    /// `bam_plp64_next`: the next position with reads, if the buffer can tell yet.
    fn next(&mut self, out: &mut Summary) -> Result<Option<(i32, i64)>, ()> {
        if self.error {
            return Err(());
        }
        *out = Summary::default();
        if self.is_eof && self.live == 0 {
            return Ok(None);
        }
        while self.is_eof
            || self.max_tid > self.tid
            || (self.max_tid == self.tid && self.max_pos > self.pos)
        {
            let (tid, pos) = (self.tid, self.pos);
            // Reads that end here (or on an earlier reference) leave the buffer.
            while let Some(&Reverse((t, e, id))) = self.ends.peek() {
                if t < tid || (t == tid && e <= pos) {
                    self.ends.pop();
                    self.slab[id as usize].removed = true;
                    self.live -= 1;
                } else {
                    break;
                }
            }
            // Reads that start here add their counts.
            while let Some(&id) = self.order.get(self.added) {
                let n = &self.slab[id as usize];
                if n.removed || n.tid < tid {
                    self.added += 1;
                } else if n.tid == tid && n.beg <= pos {
                    self.add(id, pos);
                    self.added += 1;
                } else {
                    break;
                }
            }
            let s = self.ring.take(pos);
            *out = s;
            while let Some(&id) = self.order.front() {
                if !self.slab[id as usize].removed {
                    break;
                }
                self.order.pop_front();
                self.free.push(id);
                self.added = self.added.saturating_sub(1);
            }
            let (htid, hbeg) = match self.order.front() {
                Some(&id) => (self.slab[id as usize].tid, self.slab[id as usize].beg),
                None => (self.tail_tid, self.tail_beg),
            };
            if self.live > 0 && self.tid > htid {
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
            if self.is_eof && self.live == 0 {
                break;
            }
        }
        *out = Summary::default();
        Ok(None)
    }
}

impl Engine for Plp {
    fn new(maxcnt: i32, min_baseq: i32) -> Self {
        Plp::new(maxcnt, min_baseq)
    }

    fn auto(
        &mut self,
        read: &mut dyn FnMut(&mut Rec) -> io::Result<bool>,
        out: &mut Summary,
    ) -> Result<Option<(i32, i64)>, ()> {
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
                    if !crate::cmd::depth::input::is_out_of_range(&e) {
                        eprintln!("samtools coverage: {e}");
                    }
                    self.error = true;
                    break Err(());
                }
            }
        };
        self.scratch = b;
        result
    }

    fn failed(&self) -> bool {
        self.error
    }
}

/// `bam_mplp_t` over several files.
pub struct Mplp<P: Engine = Plp> {
    pub iters: Vec<P>,
    min_tid: i32,
    min_pos: i64,
    tid: Vec<i32>,
    pos: Vec<i64>,
    has: Vec<bool>,
    pub summary: Vec<Summary>,
}

impl<P: Engine> Mplp<P> {
    pub fn new(n: usize, maxcnt: i32, min_baseq: i32) -> Self {
        Mplp {
            iters: (0..n).map(|_| P::new(maxcnt, min_baseq)).collect(),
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
                if self.iters[i].failed() {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::coverage::pileup_ref::RefPlp;

    /// xorshift64*: deterministic test input.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// Sorted reads (mostly) with plain and odd CIGARs, short or missing qualities, unmapped
    /// reads, several references and piles at one position.
    fn reads(rng: &mut Rng) -> Vec<Rec> {
        let n = rng.below(60) as usize;
        let (mut tid, mut pos) = (0i32, rng.below(5) as i64);
        let mut out = Vec::with_capacity(n);
        for _ in 0..n {
            match rng.below(20) {
                0 => {
                    tid += 1;
                    pos = rng.below(5) as i64;
                }
                1..=6 => {}
                _ => pos += rng.below(8) as i64,
            }
            let mut cigar = Vec::new();
            let mut qlen = 0usize;
            for _ in 0..1 + rng.below(5) {
                let op = match rng.below(12) {
                    0..=5 => 0,
                    6 => 1,
                    7 => 2,
                    8 => 4,
                    9 => [3, 5, 6, 7, 8, 9][rng.below(6) as usize],
                    _ => [0, 2][rng.below(2) as usize],
                };
                let len = if rng.below(10) == 0 {
                    0
                } else {
                    1 + rng.below(12) as u32
                };
                if cigar_type(op) & 1 != 0 {
                    qlen += len as usize;
                }
                cigar.push((len << 4) | op);
            }
            let l_qseq = match rng.below(8) {
                0 => 0,
                1 => qlen.saturating_sub(2),
                _ => qlen,
            };
            let qual = match rng.below(6) {
                0 => Vec::new(),
                1 => (0..l_qseq / 2).map(|_| rng.below(50) as u8).collect(),
                _ => (0..l_qseq).map(|_| rng.below(50) as u8).collect(),
            };
            let back = rng.below(40) == 0;
            out.push(Rec {
                tid: if rng.below(50) == 0 { -1 } else { tid },
                pos: if back { pos - 3 } else { pos },
                flag: if rng.below(25) == 0 { 4 } else { 0 },
                cigar,
                qual,
                l_qseq,
                ..Rec::default()
            });
        }
        out
    }

    fn run<E: Engine>(
        reads: &[Rec],
        maxcnt: i32,
        min_baseq: i32,
    ) -> (Vec<(i32, i64, Summary)>, bool) {
        let mut e = E::new(maxcnt, min_baseq);
        let mut it = reads.iter();
        let mut read = |b: &mut Rec| -> io::Result<bool> {
            Ok(match it.next() {
                Some(r) => {
                    *b = r.clone();
                    true
                }
                None => false,
            })
        };
        let mut got = Vec::new();
        let mut s = Summary::default();
        loop {
            match e.auto(&mut read, &mut s) {
                Ok(Some((tid, pos))) => got.push((tid, pos, s)),
                Ok(None) => return (got, false),
                Err(()) => return (got, true),
            }
        }
    }

    #[test]
    fn matches_the_htslib_port() {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        for case in 0..20_000 {
            let reads = reads(&mut rng);
            let maxcnt = [1_000_000, 1, 2, 3, 8][rng.below(5) as usize];
            let min_baseq = [0, 0, 13, 30][rng.below(4) as usize];
            let fast = run::<Plp>(&reads, maxcnt, min_baseq);
            let reference = run::<RefPlp>(&reads, maxcnt, min_baseq);
            if fast != reference {
                let i = (0..fast.0.len().max(reference.0.len()))
                    .find(|&i| fast.0.get(i) != reference.0.get(i))
                    .unwrap_or(0);
                panic!(
                    "case {case} (maxcnt {maxcnt}, q {min_baseq}): first difference at {i}: fast \
                     {:?} vs port {:?} (errors {} / {})\n{reads:?}",
                    fast.0.get(i),
                    reference.0.get(i),
                    fast.1,
                    reference.1
                );
            }
        }
    }
}
