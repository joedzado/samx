//! A port of htslib 1.25's pileup engine (`bam_plp_*` and `bam_mplp_*` in `sam.c`), shared by
//! the per-base subcommands (`mpileup`, `bedcov`; `depth` and `coverage` have their own reduced
//! copies for now).
//!
//! Kept exactly as htslib behaves, because output depends on it:
//! - the read buffer and when records leave it, `maxcnt` (a record starting at the current
//!   position is dropped while the buffer holds more than `maxcnt` records, counting the spare
//!   tail node), the sort checks and their messages;
//! - `resolve_cigar2`'s state machine (one CIGAR step per position), `qpos`, `indel`, head/tail;
//! - overlapping read pairs (`bam_plp_init_overlaps`): the pending-mate table keyed by read name,
//!   `tweak_overlap_quality` with its name-hash choice of which mate keeps the quality;
//! - the multi-file merge on (tid as unsigned, pos).
//!
//! Records are owned [`Bam`]s; pushing one swaps it into the buffer, so buffers are recycled
//! instead of copied (`bam_copy1`).

pub mod bam;
pub mod baq;
pub mod input;
pub mod mods;

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

pub use bam::Bam;
use bam::{
    BAM_CDEL, BAM_CINS, BAM_CPAD, BAM_CREF_SKIP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR,
    BAM_FUNMAP, cigar_type,
};

const MEX: u32 = (1 << 0) | (1 << 7) | (1 << 8);
const MEXDN: u32 = MEX | (1 << 2) | (1 << 3);
const IS: u32 = (1 << 1) | (1 << 4);

/// One read at one pileup position (`bam_pileup1_t`).
#[derive(Clone, Copy, Debug, Default)]
pub struct Entry {
    /// The buffer slot holding the read ([`Plp::bam`], [`Plp::data`]).
    pub node: u32,
    pub qpos: i32,
    pub indel: i32,
    pub is_del: bool,
    pub is_refskip: bool,
    pub is_head: bool,
    pub is_tail: bool,
    pub cigar_ind: i32,
}

/// Why pileup stopped (htslib prints these with `hts_log_error`; the caller decides).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PlpError {
    /// "The input is not sorted (chromosomes out of order)" and friends.
    Unsorted(&'static str),
    /// "Excessive element size in CIGAR"
    Cigar,
    /// The overlap tweak found a CIGAR running off the sequence.
    Overlap,
    /// The record source failed (`func` returned < -1).
    Read,
    /// `bam_mplp_auto` (32-bit): "Position %d too large".
    PosTooLarge(i64),
}

impl std::fmt::Display for PlpError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PlpError::Unsorted(m) => f.write_str(m),
            PlpError::Cigar => f.write_str("Excessive element size in CIGAR"),
            PlpError::Overlap => f.write_str("overlapping mates with an inconsistent CIGAR"),
            PlpError::Read => f.write_str("error reading from input file"),
            PlpError::PosTooLarge(p) => write!(f, "Position {p} too large"),
        }
    }
}

#[derive(Default)]
struct Node<D> {
    b: Bam,
    data: D,
}

/// The per-position state of a buffered read (`lbnode_t`'s `cstate_t`, `beg`, `end`, `s.end`),
/// apart from the record so the scan over a deep pileup stays in L1: one cache line per read.
#[derive(Clone, Copy)]
#[repr(align(64))]
struct Hot {
    /// `b.tid()`
    tid: i32,
    /// cstate_t
    k: i32,
    /// `cigar[k]`, or 0 (an `M` of length 0, which never takes the fast path) when `k` is not
    /// an operation index.
    cur: u32,
    beg: i64,
    end: i64,
    x: i64,
    y: i64,
    s_end: i64,
}

impl Default for Hot {
    fn default() -> Self {
        Hot {
            tid: 0,
            k: -1,
            cur: 0,
            beg: 0,
            end: 0,
            x: 0,
            y: 0,
            s_end: 0,
        }
    }
}

/// FNV-1a over the read name: the table only needs exact lookups.
#[derive(Default)]
struct NameHasher(u64);

impl Hasher for NameHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        let mut h = if self.0 == 0 {
            0xcbf2_9ce4_8422_2325
        } else {
            self.0
        };
        for &b in bytes {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x100_0000_01b3);
        }
        self.0 = h;
    }
}

type NameMap = HashMap<Vec<u8>, u32, BuildHasherDefault<NameHasher>>;

/// One file's `bam_plp_t`. `D` is per-read client data (`bam_pileup_cd`), reset to
/// `D::default()` whenever a read enters the buffer (the constructor callback).
pub struct Plp<D = ()> {
    nodes: Vec<Node<D>>,
    /// The scan state of each node (same index).
    hot: Vec<Hot>,
    /// Buffered reads in order (htslib's linked list from head to the spare tail).
    list: Vec<u32>,
    free: Vec<u32>,
    tail: u32,
    tid: i32,
    pos: i64,
    max_tid: i32,
    max_pos: i64,
    is_eof: bool,
    error: Option<PlpError>,
    maxcnt: i32,
    overlaps: Option<NameMap>,
    plp: Vec<Entry>,
    /// Count the reads at each position instead of listing them ([`Self::set_count_only`]).
    count_only: bool,
    /// Count-only mode: reads at the last position, and how many of them are deletions or
    /// reference skips.
    n_cov: u32,
    n_dn: u32,
    /// Reads that entered the buffer (calls of the constructor callback).
    pub kept: u64,
    scratch: Bam,
}

impl<D: Default> Default for Plp<D> {
    fn default() -> Self {
        Self::new()
    }
}

/// `__ac_X31_hash_string` (characters as signed `char`, like x86 C).
fn x31_hash(s: &[u8]) -> u32 {
    let mut it = s.iter();
    let Some(&first) = it.next() else {
        return 0;
    };
    let mut h = first as i8 as i32 as u32;
    if h != 0 {
        for &c in it {
            h = (h << 5).wrapping_sub(h).wrapping_add(c as i8 as i32 as u32);
        }
    }
    h
}

/// `__ac_Wang_hash`
fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

impl<D: Default> Plp<D> {
    pub fn new() -> Self {
        Plp {
            nodes: vec![Node::default()],
            hot: vec![Hot::default()],
            list: Vec::new(),
            free: Vec::new(),
            tail: 0,
            tid: 0,
            pos: 0,
            max_tid: -1,
            max_pos: -1,
            is_eof: false,
            error: None,
            maxcnt: 8000,
            overlaps: None,
            plp: Vec::new(),
            count_only: false,
            n_cov: 0,
            n_dn: 0,
            kept: 0,
            scratch: Bam::default(),
        }
    }

    /// `bam_plp_init_overlaps`
    pub fn init_overlaps(&mut self) {
        self.overlaps = Some(NameMap::default());
    }

    /// `bam_plp_set_maxcnt`
    pub fn set_maxcnt(&mut self, maxcnt: i32) {
        self.maxcnt = maxcnt;
    }

    pub fn error(&self) -> Option<&PlpError> {
        self.error.as_ref()
    }

    /// The reads at the last position returned (empty in count-only mode).
    pub fn entries(&self) -> &[Entry] {
        &self.plp
    }

    /// Only count the reads at each position (for callers that need no more than
    /// `n_plp` and `is_del`/`is_refskip`, like `bedcov`): [`Self::counts`] instead of
    /// [`Self::entries`]. The buffer and every CIGAR state step are exactly as in full mode.
    pub fn set_count_only(&mut self, on: bool) {
        self.count_only = on;
    }

    /// Count-only mode: (reads, deletions or reference skips among them) at the last position.
    pub fn counts(&self) -> (usize, usize) {
        (self.n_cov as usize, self.n_dn as usize)
    }

    pub fn bam(&self, node: u32) -> &Bam {
        &self.nodes[node as usize].b
    }

    pub fn data(&self, node: u32) -> &D {
        &self.nodes[node as usize].data
    }

    pub fn data_mut(&mut self, node: u32) -> &mut D {
        &mut self.nodes[node as usize].data
    }

    /// The record and client data of a read, both at once.
    pub fn bam_data_mut(&mut self, node: u32) -> (&Bam, &mut D) {
        let n = &mut self.nodes[node as usize];
        (&n.b, &mut n.data)
    }

    fn alloc(&mut self) -> u32 {
        match self.free.pop() {
            Some(i) => i,
            None => {
                self.nodes.push(Node::default());
                self.hot.push(Hot::default());
                (self.nodes.len() - 1) as u32
            }
        }
    }

    /// `overlap_remove` for one read.
    fn overlap_remove(&mut self, b: &Bam) {
        let Some(map) = &mut self.overlaps else {
            return;
        };
        if b.flag() & BAM_FUNMAP != 0 || b.flag() & BAM_FPROPER_PAIR == 0 {
            return;
        }
        if !map.is_empty() {
            map.remove(b.qname());
        }
    }

    /// `overlap_push` for the tail node.
    fn overlap_push(&mut self) -> Result<(), PlpError> {
        let Some(map) = &mut self.overlaps else {
            return Ok(());
        };
        let tail = self.tail;
        let node = &self.nodes[tail as usize];
        let b = &node.b;
        let flag = b.flag();
        if flag & BAM_FMUNMAP != 0 || flag & BAM_FPROPER_PAIR == 0 {
            return Ok(());
        }
        if (b.mtid() >= 0 && b.tid() != b.mtid())
            || (b.isize().abs() >= 2 * b.l_qseq() as i64 && b.mpos() >= self.hot[tail as usize].end)
        {
            return Ok(());
        }
        match map.get(b.qname()) {
            None => {
                if b.mpos() >= b.pos() || (flag & BAM_FPAIRED != 0 && b.mpos() == -1) {
                    map.insert(b.qname().to_vec(), tail);
                }
                Ok(())
            }
            Some(&a) => {
                map.remove(b.qname());
                if a == tail {
                    return Ok(());
                }
                let (an, tn) = two_mut(&mut self.nodes, a as usize, tail as usize);
                tweak_overlap_quality(&mut an.b, &mut tn.b)
            }
        }
    }

    /// `bam_plp_push`. The record is swapped into the buffer; `b` gets a spare record back.
    pub fn push(&mut self, b: &mut Bam) -> Result<(), PlpError> {
        if let Some(e) = &self.error {
            return Err(e.clone());
        }
        if b.tid() < 0 || b.flag() & BAM_FUNMAP != 0 {
            self.overlap_remove(b);
            return Ok(());
        }
        let cnt = self.list.len() as i64 + 1;
        if self.tid == b.tid() && self.pos == b.pos() && cnt > i64::from(self.maxcnt) {
            self.overlap_remove(b);
            return Ok(());
        }
        let tail = self.tail as usize;
        std::mem::swap(&mut self.nodes[tail].b, b);
        let nb = &self.nodes[tail].b;
        let (tid, beg) = (nb.tid(), nb.pos());
        let end = beg + nb.rlen();
        self.hot[tail] = Hot {
            tid,
            k: -1,
            cur: 0,
            beg,
            end,
            x: 0,
            y: 0,
            s_end: end - 1,
        };
        if tid < self.max_tid {
            let e = PlpError::Unsorted("The input is not sorted (chromosomes out of order)");
            self.error = Some(e.clone());
            return Err(e);
        }
        if tid == self.max_tid && beg < self.max_pos {
            let e = PlpError::Unsorted("The input is not sorted (reads out of order)");
            self.error = Some(e.clone());
            return Err(e);
        }
        self.max_tid = tid;
        self.max_pos = beg;
        if end > self.pos || tid > self.tid {
            self.nodes[tail].data = D::default();
            self.kept += 1;
            if let Err(e) = self.overlap_push() {
                self.error = Some(e.clone());
                return Err(e);
            }
            let next = self.alloc();
            self.list.push(self.tail);
            self.tail = next;
        }
        Ok(())
    }

    /// `bam_plp_push(iter, NULL)`
    pub fn push_eof(&mut self) {
        self.is_eof = true;
    }

    /// `bam_plp64_next`: the next position with reads, if the buffer can tell yet.
    pub fn next_pos(&mut self) -> Result<Option<(i32, i64)>, PlpError> {
        if self.count_only {
            self.scan::<false>()
        } else {
            self.scan::<true>()
        }
    }

    /// [`Self::next_pos`], listing the reads (`ENTRIES`) or counting them.
    fn scan<const ENTRIES: bool>(&mut self) -> Result<Option<(i32, i64)>, PlpError> {
        if let Some(e) = &self.error {
            return Err(e.clone());
        }
        self.plp.clear();
        self.n_cov = 0;
        self.n_dn = 0;
        if self.is_eof && self.list.is_empty() {
            return Ok(None);
        }
        while self.is_eof
            || self.max_tid > self.tid
            || (self.max_tid == self.tid && self.max_pos > self.pos)
        {
            let (tid, pos) = (self.tid, self.pos);
            self.plp.clear();
            let (mut n_cov, mut n_dn) = (0u32, 0u32);
            // Entries are written in place into reserved capacity: building one on the stack
            // and copying it (`push`) costs a store-forwarding stall per read and position.
            if ENTRIES {
                self.plp.reserve(self.list.len());
            }
            let out = self.plp.as_mut_ptr();
            let mut np = 0usize;
            let mut w = 0;
            for r in 0..self.list.len() {
                let id = self.list[r];
                let h = &mut self.hot[id as usize];
                let ntid = h.tid;
                if ntid < tid || (ntid == tid && h.end <= pos) {
                    // leaves the buffer
                    if self.overlaps.is_some() {
                        let b = std::mem::take(&mut self.nodes[id as usize].b);
                        self.overlap_remove(&b);
                        self.nodes[id as usize].b = b;
                    }
                    self.free.push(id);
                    continue;
                }
                if ntid == tid && h.beg <= pos {
                    // resolve_cigar2's fast path: inside the current M/=/X operation and not at
                    // its last base (no step to the next operation, no indel to report). `cur`
                    // is 0 unless `k` indexes the CIGAR.
                    let c = h.cur;
                    let d = pos - h.x;
                    if MEX & (1 << (c & 0xf)) != 0
                        && d < i64::from(c >> 4) - 1
                        && h.y <= i64::from(i32::MAX)
                    {
                        if ENTRIES {
                            // SAFETY: capacity for every buffered read was reserved above;
                            // every field is written.
                            unsafe {
                                let p = out.add(np);
                                (&raw mut (*p).node).write(id);
                                (&raw mut (*p).qpos).write((h.y + d) as i32);
                                (&raw mut (*p).indel).write(0);
                                (&raw mut (*p).cigar_ind).write(h.k);
                                (&raw mut (*p).is_del).write(false);
                                (&raw mut (*p).is_refskip).write(false);
                                (&raw mut (*p).is_head).write(pos == h.beg);
                                (&raw mut (*p).is_tail).write(pos == h.s_end);
                            }
                            np += 1;
                        } else {
                            n_cov += 1;
                        }
                    } else {
                        match resolve_cigar2(h, &self.nodes[id as usize].b.cigar, pos) {
                            Some(mut e) => {
                                if ENTRIES {
                                    e.node = id;
                                    // SAFETY: as above.
                                    unsafe { out.add(np).write(e) };
                                    np += 1;
                                } else {
                                    n_cov += 1;
                                    n_dn += u32::from(e.is_del | e.is_refskip);
                                }
                            }
                            None => {
                                if ENTRIES {
                                    // SAFETY: the first `np` entries are written.
                                    unsafe { self.plp.set_len(np) };
                                }
                                self.error = Some(PlpError::Cigar);
                                return Err(PlpError::Cigar);
                            }
                        }
                    }
                }
                self.list[w] = id;
                w += 1;
            }
            self.list.truncate(w);
            if ENTRIES {
                // SAFETY: the first `np` entries are written.
                unsafe { self.plp.set_len(np) };
            }
            let (htid, hbeg) = match self.list.first() {
                Some(&h) => (self.nodes[h as usize].b.tid(), self.hot[h as usize].beg),
                None => {
                    // head == tail: htslib reads the spare tail node's fields.
                    let n = &self.nodes[self.tail as usize];
                    if n.b.data.len() >= 32 {
                        (n.b.tid(), self.hot[self.tail as usize].beg)
                    } else {
                        (0, 0)
                    }
                }
            };
            if !self.list.is_empty() && self.tid > htid {
                let e = PlpError::Unsorted("Unsorted input. Pileup aborts");
                self.error = Some(e.clone());
                return Err(e);
            }
            if self.tid < htid {
                self.tid = htid;
                self.pos = hbeg;
            } else if self.pos < hbeg {
                self.pos = hbeg;
            } else {
                self.pos += 1;
            }
            if if ENTRIES {
                !self.plp.is_empty()
            } else {
                n_cov > 0
            } {
                self.n_cov = n_cov;
                self.n_dn = n_dn;
                return Ok(Some((tid, pos)));
            }
            if self.is_eof && self.list.is_empty() {
                break;
            }
        }
        self.plp.clear();
        Ok(None)
    }

    /// `bam_plp64_auto` with `read` as the record callback (`Ok(false)` at the end, `Err` for
    /// a read failure).
    pub fn auto<F, E>(&mut self, read: &mut F) -> Result<Option<(i32, i64)>, PlpError>
    where
        F: FnMut(&mut Bam) -> Result<bool, E>,
    {
        if let Some(e) = &self.error {
            return Err(e.clone());
        }
        if let Some(p) = self.next_pos()? {
            return Ok(Some(p));
        }
        if self.is_eof {
            return Ok(None);
        }
        let mut b = std::mem::take(&mut self.scratch);
        let result = loop {
            match read(&mut b) {
                Ok(true) => {
                    if let Err(e) = self.push(&mut b) {
                        break Err(e);
                    }
                    match self.next_pos() {
                        Ok(Some(p)) => break Ok(Some(p)),
                        Ok(None) => {}
                        Err(e) => break Err(e),
                    }
                }
                Ok(false) => {
                    self.push_eof();
                    break self.next_pos();
                }
                Err(_) => {
                    self.error = Some(PlpError::Read);
                    break Err(PlpError::Read);
                }
            }
        };
        self.scratch = b;
        result
    }
}

fn two_mut<T>(v: &mut [T], a: usize, b: usize) -> (&mut T, &mut T) {
    if a < b {
        let (l, r) = v.split_at_mut(b);
        (&mut l[a], &mut r[0])
    } else {
        let (l, r) = v.split_at_mut(a);
        (&mut r[0], &mut l[b])
    }
}

/// `resolve_cigar2` outside its fast path (which [`Plp::scan`] inlines): the read's state at
/// `pos`; `None` on a 32-bit overflow. Keeps `cur` in step with `k`.
#[inline]
fn resolve_cigar2(s: &mut Hot, cigar: &[u32], pos: i64) -> Option<Entry> {
    let e = resolve_cigar2_slow(s, cigar, pos);
    s.cur = usize::try_from(s.k)
        .ok()
        .and_then(|k| cigar.get(k))
        .copied()
        .unwrap_or(0);
    e
}

#[inline(never)]
fn resolve_cigar2_slow(s: &mut Hot, cigar: &[u32], pos: i64) -> Option<Entry> {
    let n = cigar.len() as i32;
    let op = |k: i32| cigar[k as usize] & 0xf;
    let ln = |k: i32| i64::from(cigar[k as usize] >> 4);
    let mut e = Entry::default();
    if s.k == -1 {
        if n == 1 && MEX & (1 << op(0)) != 0 {
            s.k = 0;
            s.x = s.beg;
            s.y = 0;
        } else {
            s.x = s.beg;
            s.y = 0;
            let mut k = 0;
            while k < n {
                let t = cigar_type(op(k));
                if t & 2 != 0 {
                    break;
                } else if t & 1 != 0 {
                    s.y += ln(k);
                }
                k += 1;
            }
            s.k = k;
        }
    } else if s.k < n {
        let l = ln(s.k);
        if pos - s.x >= l && s.k + 1 < n {
            if MEX & (1 << op(s.k)) != 0 {
                s.y += l;
            }
            s.x += l;
            if MEXDN & (1 << op(s.k + 1)) != 0 {
                s.k += 1;
            } else {
                let mut k = s.k + 1;
                while k < n {
                    let o = op(k);
                    if MEXDN & (1 << o) != 0 {
                        break;
                    } else if IS & (1 << o) != 0 {
                        s.y += ln(k);
                    }
                    k += 1;
                }
                s.k = k;
            }
        }
    }
    if s.k >= n {
        // htslib asserts here; only reachable for CIGARs whose ops do not add up.
        e.qpos = s.y.min(i64::from(i32::MAX)) as i32;
        e.cigar_ind = s.k;
        e.is_head = pos == s.beg;
        e.is_tail = pos == s.s_end;
        return Some(e);
    }
    let o = op(s.k);
    let l = ln(s.k);
    let mut indel: i64 = 0;
    if s.x + l - 1 == pos && s.k + 1 < n {
        let op_next = op(s.k + 1);
        let l_next = ln(s.k + 1);
        if op_next == BAM_CDEL && o != BAM_CDEL {
            indel = -l_next;
            let mut k = s.k + 2;
            while k < n {
                if op(k) == BAM_CDEL {
                    indel -= ln(k);
                } else {
                    break;
                }
                k += 1;
            }
        } else if op_next == BAM_CINS {
            indel = l_next;
            let mut k = s.k + 2;
            while k < n {
                let o2 = op(k);
                if o2 == BAM_CINS {
                    indel += ln(k);
                } else if o2 != BAM_CPAD {
                    break;
                }
                k += 1;
            }
        } else if op_next == BAM_CPAD && s.k + 2 < n {
            let mut k = s.k + 2;
            while k < n {
                let o2 = op(k);
                if o2 == BAM_CINS {
                    indel += ln(k);
                } else if cigar_type(o2) & 2 != 0 {
                    break;
                }
                k += 1;
            }
        }
    }
    let mut qpos = 0i64;
    if MEX & (1 << o) != 0 {
        qpos = s.y + (pos - s.x);
    } else if o == BAM_CDEL || o == BAM_CREF_SKIP {
        e.is_del = true;
        qpos = s.y;
        e.is_refskip = o == BAM_CREF_SKIP;
    }
    e.is_head = pos == s.beg;
    e.is_tail = pos == s.s_end;
    e.cigar_ind = s.k;
    // htslib stores qpos in an int (wrapping); it fails only on y > INT_MAX or indel overflow.
    e.qpos = qpos as i32;
    let mut ok = s.y <= i64::from(i32::MAX);
    if indel >= i64::from(i32::MIN) && indel <= i64::from(i32::MAX) {
        e.indel = indel as i32;
    } else {
        ok = false;
    }
    ok.then_some(e)
}

/// `cigar_iref2iseq_set`. Returns (ret, cigar index, icig, iseq, iref).
fn iref2iseq_set(
    cigar: &[u32],
    ci: &mut usize,
    icig: &mut i64,
    iseq: &mut i64,
    iref: &mut i64,
) -> i32 {
    let mut pos = *iref;
    if pos < 0 {
        return -1;
    }
    *icig = 0;
    *iseq = 0;
    *iref = 0;
    while *ci < cigar.len() {
        let cig = cigar[*ci] & 0xf;
        let ncig = i64::from(cigar[*ci] >> 4);
        match cig {
            4 => {
                *ci += 1;
                *iseq += ncig;
                *icig = 0;
            }
            5 | 6 => {
                *ci += 1;
                *icig = 0;
            }
            0 | 7 | 8 => {
                pos -= ncig;
                if pos < 0 {
                    *icig = ncig + pos;
                    *iseq += *icig;
                    *iref += *icig;
                    return 0;
                }
                *ci += 1;
                *iseq += ncig;
                *icig = 0;
                *iref += ncig;
            }
            1 => {
                *ci += 1;
                *iseq += ncig;
                *icig = 0;
            }
            2 | 3 => {
                pos -= ncig;
                if pos < 0 {
                    pos = 0;
                }
                *ci += 1;
                *icig = 0;
                *iref += ncig;
            }
            _ => return -2,
        }
    }
    *iseq = -1;
    -1
}

/// `cigar_iref2iseq_next`
fn iref2iseq_next(
    cigar: &[u32],
    ci: &mut usize,
    icig: &mut i64,
    iseq: &mut i64,
    iref: &mut i64,
) -> i32 {
    while *ci < cigar.len() {
        let cig = cigar[*ci] & 0xf;
        let ncig = i64::from(cigar[*ci] >> 4);
        match cig {
            0 | 7 | 8 => {
                if *icig >= ncig - 1 {
                    *icig = -1;
                    *ci += 1;
                    continue;
                }
                *iseq += 1;
                *icig += 1;
                *iref += 1;
                return 0;
            }
            2 | 3 => {
                *ci += 1;
                *iref += ncig;
                *icig = -1;
            }
            1 | 4 => {
                *ci += 1;
                *iseq += ncig;
                *icig = -1;
            }
            5 | 6 => {
                *ci += 1;
                *icig = -1;
            }
            _ => return -2,
        }
    }
    *iseq = -1;
    *iref = -1;
    -1
}

#[inline]
fn scale08(q: u8) -> u8 {
    // `q * 0.8` (or `0.8 * q`) assigned to uint8_t: truncation toward zero.
    (f64::from(q) * 0.8) as u8
}

/// `tweak_overlap_quality(a, b)`: `a` is the earlier mate (left), `b` the one just pushed.
fn tweak_overlap_quality(a: &mut Bam, b: &mut Bam) -> Result<(), PlpError> {
    let a_cig = std::mem::take(&mut a.cigar);
    let b_cig = std::mem::take(&mut b.cigar);
    let r = tweak_inner(a, b, &a_cig, &b_cig);
    a.cigar = a_cig;
    b.cigar = b_cig;
    r
}

fn tweak_inner(a: &mut Bam, b: &mut Bam, ac: &[u32], bc: &[u32]) -> Result<(), PlpError> {
    let (mut a_ci, mut b_ci) = (0usize, 0usize);
    let (mut a_icig, mut a_iseq) = (0i64, 0i64);
    let (mut b_icig, mut b_iseq) = (0i64, 0i64);
    let (a_pos, b_pos) = (a.pos(), b.pos());
    let mut iref = b_pos;
    let mut a_iref = iref - a_pos;
    let mut b_iref = iref - b_pos;
    let mut a_ret = iref2iseq_set(ac, &mut a_ci, &mut a_icig, &mut a_iseq, &mut a_iref);
    if a_ret < 0 {
        return if a_ret < -1 {
            Err(PlpError::Overlap)
        } else {
            Ok(())
        };
    }
    let mut b_ret = iref2iseq_set(bc, &mut b_ci, &mut b_icig, &mut b_iseq, &mut b_iref);
    if b_ret < 0 {
        return if b_ret < -1 {
            Err(PlpError::Overlap)
        } else {
            Ok(())
        };
    }
    let (amul, bmul): (u8, u8) = if wang_hash(x31_hash(a.qname())) & 1 != 0 {
        (1, 0)
    } else {
        (0, 1)
    };
    let fail = |r: i32| {
        if r < -1 {
            Err(PlpError::Overlap)
        } else {
            Ok(())
        }
    };
    loop {
        while a_ret >= 0 && a_iref >= 0 && a_iref < iref - a_pos {
            a_ret = iref2iseq_next(ac, &mut a_ci, &mut a_icig, &mut a_iseq, &mut a_iref);
        }
        if a_ret < 0 {
            return fail(a_ret);
        }
        while b_ret >= 0 && b_iref >= 0 && b_iref < iref - b_pos {
            b_ret = iref2iseq_next(bc, &mut b_ci, &mut b_icig, &mut b_iseq, &mut b_iref);
        }
        if b_ret < 0 {
            return fail(b_ret);
        }
        if iref < a_iref + a_pos {
            iref = a_iref + a_pos;
        }
        if iref < b_iref + b_pos {
            iref = b_iref + b_pos;
        }
        iref += 1;

        if a_iref + a_pos != b_iref + b_pos {
            if a_iref + a_pos < b_iref + b_pos && b_ci > 0 && bc[b_ci - 1] & 0xf == BAM_CDEL {
                loop {
                    let q = a.qual_at(a_iseq as usize);
                    a.set_qual_at(a_iseq as usize, if amul != 0 { scale08(q) } else { 0 });
                    a_ret = iref2iseq_next(ac, &mut a_ci, &mut a_icig, &mut a_iseq, &mut a_iref);
                    if a_ret < 0 {
                        return fail(a_ret);
                    }
                    if a_iref + a_pos >= b_iref + b_pos {
                        break;
                    }
                }
            } else if a_ci > 0 && ac[a_ci - 1] & 0xf == BAM_CDEL {
                loop {
                    let q = b.qual_at(b_iseq as usize);
                    b.set_qual_at(b_iseq as usize, if bmul != 0 { scale08(q) } else { 0 });
                    b_ret = iref2iseq_next(bc, &mut b_ci, &mut b_icig, &mut b_iseq, &mut b_iref);
                    if b_ret < 0 {
                        return fail(b_ret);
                    }
                    if b_iref + b_pos >= a_iref + a_pos {
                        break;
                    }
                }
            } else {
                continue;
            }
        }

        if a_iseq > a.l_qseq() as i64 || b_iseq > b.l_qseq() as i64 {
            return Err(PlpError::Overlap);
        }
        let (ai, bi) = (a_iseq as usize, b_iseq as usize);
        let (aq, bq) = (a.qual_at(ai), b.qual_at(bi));
        if a.seqi(ai) == b.seqi(bi) {
            let qual = (i32::from(aq) + i32::from(bq)).min(200) as u8;
            a.set_qual_at(ai, amul * qual);
            b.set_qual_at(bi, bmul * qual);
        } else if aq > bq {
            a.set_qual_at(ai, scale08(aq));
            b.set_qual_at(bi, 0);
        } else if aq < bq {
            b.set_qual_at(bi, scale08(bq));
            a.set_qual_at(ai, 0);
        } else {
            a.set_qual_at(ai, (f64::from(amul) * 0.8 * f64::from(aq)) as u8);
            b.set_qual_at(bi, (f64::from(bmul) * 0.8 * f64::from(bq)) as u8);
        }
    }
}

/// `bam_plp_insertion_mod` without base modifications: the padded inserted sequence after
/// this position (into `ins`), the number of inserted bases, and the length of a deletion that
/// directly follows the insertion (`del_len`). `None` on a deletion length overflow.
pub fn insertion(e: &Entry, b: &Bam, ins: &mut Vec<u8>, del_len: &mut i32) -> Option<i32> {
    insertion_with(e, b, ins, del_len, |_, _| {})
}

/// [`insertion`] with a hook that may append text after each inserted base (`mods(qpos,
/// ins)`), for `bam_plp_insertion_mod`'s base modification markup.
pub fn insertion_with<M>(
    e: &Entry,
    b: &Bam,
    ins: &mut Vec<u8>,
    del_len: &mut i32,
    mut mods: M,
) -> Option<i32>
where
    M: FnMut(usize, &mut Vec<u8>),
{
    ins.clear();
    if e.indel <= 0 {
        return Some(0);
    }
    *del_len = 0;
    let cigar = &b.cigar;
    let n = cigar.len();
    let mut nb: i64 = 0;
    let mut k = (e.cigar_ind + 1) as usize;
    while k < n {
        match cigar[k] & 0xf {
            BAM_CPAD | BAM_CINS => nb += i64::from(cigar[k] >> 4),
            _ => break,
        }
        k += 1;
    }
    let mut j: i64 = 1;
    let mut k = (e.cigar_ind + 1) as usize;
    let l_qseq = b.l_qseq() as i64;
    while k < n {
        let l = cigar[k] >> 4;
        match cigar[k] & 0xf {
            BAM_CPAD => {
                for _ in 0..l {
                    ins.push(b'*');
                }
            }
            BAM_CINS => {
                for _ in 0..l {
                    let q = i64::from(e.qpos) + j - i64::from(e.is_del);
                    let c = if q < l_qseq {
                        bam::SEQ_NT16_STR[b.seqi(q as usize) as usize]
                    } else {
                        b'N'
                    };
                    ins.push(c);
                    if q >= 0 {
                        mods(q as usize, ins);
                    }
                    j += 1;
                }
            }
            BAM_CDEL => {
                let mut len64 = u64::from(l);
                while k + 1 < n && cigar[k + 1] & 0xf == BAM_CDEL {
                    k += 1;
                    len64 += u64::from(cigar[k] >> 4);
                }
                if len64 < i32::MAX as u64 {
                    *del_len = len64 as i32;
                } else {
                    return None;
                }
                break;
            }
            _ => break,
        }
        k += 1;
    }
    Some(nb as i32)
}

/// `bam_mplp_t`: several [`Plp`]s merged by position.
pub struct Mplp<D = ()> {
    pub iters: Vec<Plp<D>>,
    min_tid: u32,
    min_pos: i64,
    tid: Vec<i32>,
    pos: Vec<i64>,
    has: Vec<bool>,
    active: Vec<bool>,
}

impl<D: Default> Mplp<D> {
    /// `bam_mplp_init` over `n` files.
    pub fn new(n: usize) -> Self {
        Mplp {
            iters: (0..n).map(|_| Plp::new()).collect(),
            min_tid: u32::MAX,
            min_pos: i64::MAX,
            tid: vec![-1; n],
            pos: vec![i64::MAX; n],
            has: vec![false; n],
            active: vec![false; n],
        }
    }

    pub fn init_overlaps(&mut self) {
        for p in &mut self.iters {
            p.init_overlaps();
        }
    }

    pub fn set_maxcnt(&mut self, maxcnt: i32) {
        for p in &mut self.iters {
            p.set_maxcnt(maxcnt);
        }
    }

    /// [`Plp::set_count_only`] for every file.
    pub fn set_count_only(&mut self, on: bool) {
        for p in &mut self.iters {
            p.set_count_only(on);
        }
    }

    /// File `i`'s [`Plp::counts`] at the last position ((0, 0) when not [`Self::active`]).
    pub fn counts(&self, i: usize) -> (usize, usize) {
        if self.active[i] {
            self.iters[i].counts()
        } else {
            (0, 0)
        }
    }

    /// Whether file `i` has reads at the last position returned (else its `n_plp` is 0).
    pub fn active(&self, i: usize) -> bool {
        self.active[i]
    }

    /// File `i`'s reads at the last position (empty when not [`Self::active`]).
    pub fn entries(&self, i: usize) -> &[Entry] {
        if self.active[i] {
            self.iters[i].entries()
        } else {
            &[]
        }
    }

    /// `bam_mplp64_auto`: the next position over all files. `read(i, b)` reads file `i`.
    pub fn auto<F, E>(&mut self, mut read: F) -> Result<Option<(i32, i64)>, PlpError>
    where
        F: FnMut(usize, &mut Bam) -> Result<bool, E>,
    {
        let mut new_min_pos = i64::MAX;
        let mut new_min_tid = u32::MAX;
        for i in 0..self.iters.len() {
            if self.pos[i] == self.min_pos && self.tid[i] as u32 == self.min_tid {
                let r = self.iters[i].auto(&mut |b: &mut Bam| read(i, b));
                match r? {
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
        self.min_tid = new_min_tid;
        if new_min_pos == i64::MAX {
            self.active.fill(false);
            return Ok(None);
        }
        for i in 0..self.iters.len() {
            self.active[i] =
                self.has[i] && self.pos[i] == self.min_pos && self.tid[i] as u32 == self.min_tid;
        }
        Ok(Some((self.min_tid as i32, self.min_pos)))
    }

    /// `bam_mplp_auto` (32-bit positions, as `bedcov` uses).
    pub fn auto32<F, E>(&mut self, read: F) -> Result<Option<(i32, i64)>, PlpError>
    where
        F: FnMut(usize, &mut Bam) -> Result<bool, E>,
    {
        let r = self.auto(read)?;
        if let Some((_, p)) = r
            && p >= i64::from(i32::MAX)
        {
            return Err(PlpError::PosTooLarge(p));
        }
        Ok(r)
    }
}
