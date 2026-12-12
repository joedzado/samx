//! A port of samtools 1.25 `consensus_pileup.c`: the column-by-column pileup `consensus` uses
//! (Gap5's, not htslib's `bam_plp`).
//!
//! Pileup entries live in slots that are recycled through a free list exactly as samtools'
//! `pileup_t` structs are, because the engine reads fields a recycled entry still holds from its
//! previous read: a read that starts with a deletion takes `MIN(p->qual, ...)` of the old
//! quality, and a read with no CIGAR operations keeps the old base and quality for its column.
//!
//! samtools keeps the active entries in a linked list (new reads appended at the tail, finished
//! ones unlinked in place) and its free list as a stack. Here the active list is a vector of
//! slot numbers in the same order and the free list a vector used as the same stack; each slot
//! is split into the state the walk touches at every column ([`Hot`], one cache line) and the
//! record with its client data ([`Read`]).

use samx_core::pileup::bam::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FREVERSE, BAM_FUNMAP, Bam,
};

/// What [`pileup_loop`] returns when a read stopped it (see [`STUCK`]). samtools never
/// finishes on such a read; samx reports it and stops.
pub const PILEUP_STUCK: i32 = -2;
/// What `get_next_base` returns for a read samtools never gets past:
/// - a zero-length `D` or `N` inside the position walk, where samtools steps `cigar_len` from
///   0 to -1 and then counts down through every int, one column per step;
/// - a CIGAR operation past `X` (`B`, 9..15) of non-zero length, which samtools reports
///   ("Unhandled cigar_op") at every later column without moving on. A zero-length one is
///   reported once and passed over, as in samtools.
const STUCK: i32 = -2;

const OP_M: i32 = BAM_CMATCH as i32;
const OP_I: i32 = BAM_CINS as i32;
const OP_D: i32 = BAM_CDEL as i32;
const OP_N: i32 = BAM_CREF_SKIP as i32;
const OP_S: i32 = BAM_CSOFT_CLIP as i32;
const OP_H: i32 = BAM_CHARD_CLIP as i32;
const OP_P: i32 = BAM_CPAD as i32;
const OP_EQ: i32 = BAM_CEQUAL as i32;
const OP_X: i32 = BAM_CDIFF as i32;

/// `seq_nt16_str`
const NT16: [u8; 16] = *b"NACMGRSVTWYHKDBN";

/// The part of `pileup_t` the walk and the consensus read at every column, one cache line per
/// read. A new read resets everything but `qual`, `base`, `base4`, `ref_skip`, `padding` and
/// `nth`, which keep what the slot's previous read left there (see the module comment).
#[derive(Clone, Copy, Default)]
#[repr(C, align(64))]
pub struct Hot {
    pub pos: i64,
    cigar_len: i32,
    cigar_ind: i32,
    /// `b.cigar.len()`, and (`seq_at`, `qual_at`) where the packed sequence and the qualities
    /// start in `b.data`.
    n_cigar: i32,
    pub seq_offset: i32,
    pub nth: i32,
    pub qual: i32,
    pub base4: i32,
    /// `b.l_qseq()`, cached when the record is added.
    pub l_qseq: i32,
    seq_at: u32,
    qual_at: u32,
    /// `b.tid()`, cached when the record is added.
    pub tid: i32,
    pub eof: i8,
    cigar_op: i8,
    pub start: i8,
    first_del: i8,
    pub ref_skip: i8,
    pub padding: i8,
    pub base: u8,
    /// The read's MAPQ, kept here as samtools has it in the inline `bam1_t` core.
    pub mapq: u8,
    /// The read's [`Item`] flags: `I_REV`, and taken after `seq_init` (which may change the
    /// qualities and adds the client data) `I_Q0_FF` and `I_NM`.
    pub iflags: u8,
}

/// The rest of a pileup slot: the record and the client data.
#[derive(Default)]
pub struct Read {
    pub b: Bam,
    /// Client data (`nm_init`'s local NM / homopolymer array), valid when `has_cd`. The buffer
    /// stays allocated while the slot is recycled.
    pub cd: Vec<i32>,
    pub has_cd: bool,
}

/// What the consensus reads of one read in one column (`flags`: the `I_*` bits).
#[derive(Clone, Copy, Default)]
#[repr(C)]
pub struct Item {
    /// The entry of the read's local NM array for this column (with `I_NM`).
    pub nm: i32,
    pub qual: u8,
    pub base4: u8,
    pub base: u8,
    pub mapq: u8,
    pub flags: u8,
}

/// `ref_skip != 0` (the bit is that value).
pub const I_REF_SKIP: u8 = 1;
/// `bam_get_qual(b)[0] == 255`
pub const I_Q0_FF: u8 = 2;
pub const I_REV: u8 = 4;
/// The read has a local NM array; `nm` holds its entry for this column.
pub const I_NM: u8 = 8;
/// The column's sequence position lies inside the read (else `nm` is the clamped end entry).
pub const I_NM_IN: u8 = 16;

/// `bam_get_qual(b)[i]` for any `i`, reading on into the tags (or the sequence for `i < 0`)
/// like the C pointer arithmetic does; 0 outside the record.
#[inline]
pub fn qual_at(b: &Bam, i: i64) -> u8 {
    if i >= 0 {
        b.qual_at(i as usize)
    } else {
        let off = b.data.len() as i64 - b.aux().len() as i64 - b.l_qseq() as i64 + i;
        usize::try_from(off)
            .ok()
            .and_then(|o| b.data.get(o))
            .copied()
            .unwrap_or(0)
    }
}

/// The pileup: slots (hot and cold halves, indexed alike), the active list in samtools' list
/// order, and the free list (a stack: its top is samtools' `pfree` head).
#[derive(Default)]
pub struct Plp {
    pub hot: Vec<Hot>,
    pub cold: Vec<Read>,
    pub active: Vec<u32>,
    free: Vec<u32>,
}

impl Plp {
    /// A fresh, zeroed slot (samtools' `calloc`). Record buffers of earlier loops are reused:
    /// a record is always fetched into before it is read.
    fn alloc(&mut self) -> u32 {
        let s = self.hot.len();
        self.hot.push(Hot::default());
        if self.cold.len() <= s {
            self.cold.push(Read::default());
        }
        self.cold[s].has_cd = false;
        s as u32
    }

    /// The `tid` of the first read in the list (what the column callbacks print).
    pub fn head_tid(&self) -> i32 {
        self.active.first().map_or(0, |&s| self.hot[s as usize].tid)
    }
}

/// What the consensus reads of a read in the current column.
#[inline(always)]
fn item(h: &Hot, r: &Read) -> Item {
    let mut flags = h.iflags | u8::from(h.ref_skip != 0);
    let mut nm = 0;
    if flags & I_NM != 0 {
        // nm_local and poly_len read the same entry of the read's local NM array.
        let pos = i64::from(h.seq_offset) + 1;
        let l = i64::from(h.l_qseq);
        let at = |i: i64| r.cd.get(i as usize).copied().unwrap_or(0);
        nm = if pos < 0 {
            at(0)
        } else if pos >= l {
            at(l - 1)
        } else {
            flags |= I_NM_IN;
            at(pos)
        };
    }
    // `qual` is always 0..=255 and `base4` 0..=16 (bytes, 0, 15, 16 and 0xff).
    Item {
        nm,
        qual: h.qual as u8,
        base4: h.base4 as u8,
        base: h.base,
        mapq: h.mapq,
        flags,
    }
}

/// What a `seq_fetch` callback returns: a record, the end, or a read error (`r < -1`).
pub enum Fetch {
    Rec,
    Eof,
    Err,
}

/// What the walk of a column produces for the consensus.
pub enum Out<'a> {
    /// Nothing: the column callback will not call it.
    None,
    /// Append each read's [`Item`].
    Items(&'a mut Vec<Item>),
}

/// One read of the column walked, handed to an [`Out`].
trait Sink {
    fn put(&mut self, e: &Hot, r: &Read);
}

impl Sink for () {
    #[inline(always)]
    fn put(&mut self, _: &Hot, _: &Read) {}
}

impl Sink for std::slice::IterMut<'_, Item> {
    #[inline(always)]
    fn put(&mut self, e: &Hot, r: &Read) {
        if let Some(o) = self.next() {
            *o = item(e, r);
        }
    }
}

/// The callbacks of `pileup_loop`.
pub trait Client {
    /// Read the next record into `b`.
    fn fetch(&mut self, b: &mut Bam) -> Fetch;
    /// `seq_init`: 1 keep, 0 drop, -1 error. `None` = no callback.
    fn init(&mut self, _r: &mut Read) -> Option<i32> {
        None
    }
    /// What the walk of column (`pos`, `nth`) does with each read, in list order.
    fn out(&mut self, pos: i64, nth: i32) -> Out<'_>;
    /// `seq_column` over `plp.active` (`depth` reads): 0 ok, 1 stop, other = error.
    fn column(&mut self, plp: &Plp, depth: i32, pos: i64, nth: i32, is_insert: i32) -> i32;
}

#[inline(always)]
fn is_match(op: i32) -> bool {
    // M (0), = (7) and X (8); `op` is -1 before the first operation.
    (op as u32) < 9 && (0x181u32 >> op) & 1 != 0
}

/// Load the next CIGAR operation.
#[inline(always)]
fn next_op(p: &mut Hot, b: &Bam) -> i32 {
    let c = b.cigar[p.cigar_ind as usize];
    let op = (c & 0xf) as i32;
    p.cigar_op = op as i8;
    p.cigar_len = (c >> 4) as i32;
    p.cigar_ind += 1;
    op
}

/// The base and quality at `seq_offset` of an `M`/`=`/`X` operation.
#[inline(always)]
fn match_base(p: &mut Hot, b: &Bam) {
    let l_qseq = i64::from(p.l_qseq);
    let so = i64::from(p.seq_offset);
    if (0..l_qseq).contains(&so) {
        let su = so as usize;
        let d = &b.data;
        if let (Some(&q), Some(&sb)) = (
            d.get(p.qual_at as usize + su),
            d.get(p.seq_at as usize + (su >> 1)),
        ) {
            // A base inside the read (what the general case below reads too).
            let code = usize::from(sb >> ((!su & 1) << 2)) & 0xf;
            p.qual = i32::from(q);
            p.base4 = code as i32;
            p.base = NT16[code];
            return;
        }
    }
    if so < l_qseq {
        p.qual = i32::from(qual_at(b, so));
        // b_seq[so/2] >> ((~so&1)<<2) & 0xf, with C's signed division.
        let byte_i = so / 2;
        let shift = ((!so) & 1) << 2;
        let byte = seq_byte(b, byte_i);
        p.base4 = i32::from((byte >> shift) & 0xf);
        p.base = NT16[p.base4 as usize];
    } else {
        p.base = b'N';
        p.base4 = 15;
        p.qual = 0xff;
    }
}

/// `get_next_base`
#[inline(always)]
fn get_next_base(p: &mut Hot, b: &Bam, pos: i64, nth: i32, is_insert: &mut i32) -> i32 {
    let mut op = i32::from(p.cigar_op);

    // The usual step: one column further inside an M/=/X operator that goes on past it, in
    // a read that is not ending or leaving a skip. Every test of the general path below is
    // decided up front; what is left is exactly what it does then.
    if nth == 0
        && p.eof == 0
        && p.cigar_len > 1
        && is_match(op)
        && p.pos < pos
        && p.pos.wrapping_add(1) == pos
    {
        p.start -= (p.start > 0) as i8;
        p.first_del = 0;
        *is_insert = 0;
        p.nth = 0;
        p.seq_offset = p.seq_offset.wrapping_add(1);
        p.pos = pos;
        p.cigar_len -= 1;
        p.ref_skip = 0;
        p.padding = 0;
        match_base(p, b);
        return 1;
    }

    let n_cigar = p.n_cigar;
    p.start -= (p.start > 0) as i8;
    if p.first_del != 0 && op != OP_P {
        p.first_del = 0;
    }
    *is_insert = 0;

    // Find pos first. One column further inside an M/=/X operator is the loop's single pass
    // with its tests decided up front.
    if p.pos < pos && p.pos.wrapping_add(1) == pos && p.cigar_len > 1 && is_match(op) {
        p.nth = 0;
        p.seq_offset = p.seq_offset.wrapping_add(1);
        p.pos = pos;
        p.cigar_len -= 1;
    }
    while p.pos < pos {
        p.nth = 0;
        if p.cigar_len == 0 {
            if p.cigar_ind >= n_cigar {
                p.eof = 1;
                return 0;
            }
            op = next_op(p, b);
        }
        if is_match(op) && i64::from(p.cigar_len) <= pos - p.pos {
            p.seq_offset = p.seq_offset.wrapping_add(p.cigar_len);
            p.pos += i64::from(p.cigar_len);
            p.cigar_len = 0;
        } else {
            match op {
                OP_M | OP_EQ | OP_X => {
                    p.seq_offset = p.seq_offset.wrapping_add(1);
                    p.pos += 1;
                    p.cigar_len = p.cigar_len.wrapping_sub(1);
                }
                OP_D | OP_N => {
                    if p.cigar_len == 0 {
                        return STUCK;
                    }
                    p.pos += 1;
                    p.cigar_len -= 1;
                }
                OP_I | OP_S => {
                    p.seq_offset = p.seq_offset.wrapping_add(p.cigar_len);
                    p.cigar_len = 0;
                }
                OP_P | OP_H => p.cigar_len = 0,
                _ => {
                    if p.cigar_len != 0 {
                        return STUCK;
                    }
                    eprintln!("Unhandled cigar_op {op}");
                    return -1;
                }
            }
        }
    }

    // Now at pos, find nth base
    while p.nth < nth {
        if p.cigar_len == 0 {
            if p.cigar_ind >= n_cigar {
                p.eof = 1;
                return 0;
            }
            op = next_op(p, b);
        }
        match op {
            OP_M | OP_EQ | OP_X | OP_S | OP_D | OP_N => break,
            OP_I => {
                p.seq_offset = p.seq_offset.wrapping_add(1);
                p.cigar_len = p.cigar_len.wrapping_sub(1);
                p.nth += 1;
            }
            OP_P => {
                p.cigar_len = p.cigar_len.wrapping_sub(1);
                p.nth += 1;
            }
            OP_H => p.cigar_len = 0,
            _ => {
                if p.cigar_len != 0 {
                    return STUCK;
                }
                eprintln!("Unhandled cigar_op {op}");
                return -1;
            }
        }
    }

    // at_nth: fill out base & qual fields
    let l_qseq = i64::from(p.l_qseq);
    let so = i64::from(p.seq_offset);
    p.ref_skip = 0;
    if p.nth < nth && op != OP_I {
        p.base = b'*';
        p.base4 = 16;
        p.padding = 1;
        if so < l_qseq {
            p.qual = p.qual.min(i32::from(qual_at(b, so + 1)));
        } else {
            p.qual = 0;
        }
    } else {
        p.padding = 0;
        match op {
            OP_D | OP_P => {
                p.base = b'*';
                p.base4 = 16;
                if so + 1 < l_qseq {
                    p.qual = p.qual.min(i32::from(qual_at(b, so + 1)));
                } else {
                    p.qual = p.qual.min(i32::from(qual_at(b, so)));
                }
            }
            OP_N => {
                p.base = b'.';
                p.base4 = 0;
                p.qual = 0;
                // end of fragment, but not sequence
                p.eof = if p.eof != 0 { 2 } else { 3 };
                p.ref_skip = 1;
            }
            _ => match_base(p, b),
        }
    }

    // Handle moving out of N (skip) into sequence again
    if p.eof != 0 && p.base != b'.' {
        p.start = 1;
        p.ref_skip = 1;
        p.eof = 0;
    }

    // Starting with an indel needs a minor fudge
    if p.start != 0 && i32::from(p.cigar_op) == OP_D {
        p.first_del = 1;
    }

    // Check if next op is an insertion of some sort
    if p.cigar_len == 0 {
        if p.cigar_ind < n_cigar {
            op = next_op(p, b);
            if op == OP_N {
                p.eof = 3;
                p.ref_skip = 1;
            }
        } else {
            p.eof = 1;
        }
    }

    match op {
        OP_P | OP_I => *is_insert = p.cigar_len,
        OP_S => {
            let ci = p.cigar_ind;
            p.eof = i8::from(
                ci == n_cigar || (ci + 1 == n_cigar && (b.cigar[ci as usize] & 0xf) as i32 == OP_H),
            );
        }
        OP_H => p.eof = 1,
        _ => {}
    }
    1
}

/// `b_seq[i]` for any `i` (reading on past the sequence like C; 0 outside the record).
#[inline]
fn seq_byte(b: &Bam, i: i64) -> u8 {
    let seq_off = b.data.len() as i64
        - b.aux().len() as i64
        - b.l_qseq() as i64
        - (b.l_qseq() as i64 + 1) / 2;
    usize::try_from(seq_off + i)
        .ok()
        .and_then(|o| b.data.get(o))
        .copied()
        .unwrap_or(0)
}

/// Move every active read on to column (`col`, `nth`), handing each to `out`.
/// `(is_insert, some read ended)`, or the slot of a read that is stuck.
#[inline(always)]
fn walk<S: Sink>(
    hot: &mut [Hot],
    cold: &[Read],
    active: &[u32],
    col: i64,
    nth: i32,
    mut out: S,
) -> Result<(i32, bool), usize> {
    let mut is_insert: i32 = 0;
    let mut dead = false;
    for &s in active {
        let s = s as usize;
        let e = &mut hot[s];
        let r = &cold[s];
        let mut ins = 0;
        match get_next_base(e, &r.b, col, nth, &mut ins) {
            0 => e.eof = 1,
            STUCK => return Err(s),
            _ => {}
        }
        out.put(e, r);
        dead |= e.eof == 1;
        if is_insert < ins {
            is_insert = ins;
        }
    }
    Ok((is_insert, dead))
}

/// `pileup_loop`. Returns 0 on success, -1 on failure.
pub fn pileup_loop<C: Client>(client: &mut C, plp: &mut Plp) -> i32 {
    // The slots start empty for every loop: samtools callocs fresh structs per call.
    plp.hot.clear();
    plp.active.clear();
    plp.free.clear();
    let mut nth: i32 = 0;
    let mut col: i64 = 0;
    let mut last_ref: i32 = -1;

    let mut pnew = plp.alloc() as usize;
    let mut ret = -1;

    'outer: loop {
        let r = client.fetch(&mut plp.cold[pnew].b);
        if matches!(r, Fetch::Err) {
            eprintln!("pileup_loop() seq_fetch failure.");
            break 'outer;
        }
        let got = matches!(r, Fetch::Rec);
        let mut pos: i64;
        {
            let b = &plp.cold[pnew].b;
            if got {
                if b.flag() & BAM_FUNMAP != 0 || b.tid() == -1 {
                    continue;
                } else if b.tid() == last_ref {
                    pos = b.pos() + 1;
                } else {
                    pos = i64::MAX;
                }
            } else {
                pos = i64::MAX;
            }
        }

        if col > pos {
            eprintln!("BAM/SAM file is not sorted by position. Aborting");
            break 'outer;
        }

        // Process data between the last column and our latest addition
        while col < pos && !plp.active.is_empty() {
            let walked = {
                let Plp {
                    hot, cold, active, ..
                } = &mut *plp;
                match client.out(col, nth) {
                    Out::Items(v) => {
                        let n0 = v.len();
                        v.resize(n0 + active.len(), Item::default());
                        let r = walk(hot, cold, active, col, nth, v[n0..].iter_mut());
                        if r.is_err() {
                            // The column is never handed over.
                            v.truncate(n0);
                        }
                        r
                    }
                    Out::None => walk(hot, cold, active, col, nth, ()),
                }
            };
            let (is_insert, dead) = match walked {
                Ok(w) => w,
                Err(s) => {
                    let name = String::from_utf8_lossy(plp.cold[s].b.qname());
                    match i32::from(plp.hot[s].cigar_op) {
                        op @ (OP_D | OP_N) => eprintln!(
                            "samx consensus: read \"{name}\" has a zero-length {} CIGAR \
                             operation, which samtools never finishes on",
                            if op == OP_D { 'D' } else { 'N' }
                        ),
                        op => eprintln!(
                            "samx consensus: read \"{name}\" has CIGAR operation {op}, \
                             which samtools never finishes on (\"Unhandled cigar_op {op}\")"
                        ),
                    }
                    ret = PILEUP_STUCK;
                    break 'outer;
                }
            };
            let depth = plp.active.len() as i32;

            let v = client.column(plp, depth, col, nth, is_insert);

            // Remove dead seqs: they go onto the free list in list order, as samtools
            // unlinks its `eof` chain.
            if dead {
                let Plp {
                    hot, active, free, ..
                } = &mut *plp;
                active.retain(|&s| {
                    if hot[s as usize].eof == 1 {
                        free.push(s);
                        false
                    } else {
                        true
                    }
                });
            }

            if v == 1 {
                break;
            }
            if v != 0 {
                break 'outer;
            }

            if is_insert != 0 {
                nth += 1;
            } else {
                nth = 0;
                col += 1;
            }
        }

        // May happen if we have a hole in the contig
        col = pos;

        // New contig
        {
            let b = &plp.cold[pnew].b;
            let tid = if b.data.len() >= 32 { b.tid() } else { 0 };
            if tid != last_ref {
                last_ref = tid;
                let bpos = if b.data.len() >= 32 { b.pos() } else { 0 };
                pos = bpos + 1;
                nth = 0;
                col = pos;
            }
        }

        if got {
            let p = pnew;
            {
                let r = &mut plp.cold[p];
                r.has_cd = false;
                let b = &r.b;
                let e = &mut plp.hot[p];
                e.eof = 0;
                e.start = 2;
                e.pos = pos - 1;
                e.cigar_ind = 0;
                e.cigar_len = 0;
                e.cigar_op = -1;
                e.seq_offset = -1;
                e.first_del = 0;
                e.iflags = if b.flag() & BAM_FREVERSE != 0 {
                    I_REV
                } else {
                    0
                };
                e.mapq = b.mapq();
                e.tid = b.tid();
                e.l_qseq = b.l_qseq() as i32;
                e.n_cigar = b.cigar.len() as i32;
                // As `qual_at` and `seq_byte` place them (0 for a malformed record: the fast
                // path then finds nothing and the general one runs).
                let l = b.l_qseq() as i64;
                let qa = b.data.len() as i64 - b.aux().len() as i64 - l;
                let sa = qa - (l + 1) / 2;
                e.qual_at = u32::try_from(qa).unwrap_or(u32::MAX);
                e.seq_at = u32::try_from(sa).unwrap_or(u32::MAX);
            }
            let keep = match client.init(&mut plp.cold[p]) {
                None => 1,
                Some(-1) => break 'outer,
                Some(v) => v,
            };
            {
                let r = &plp.cold[p];
                let e = &mut plp.hot[p];
                if qual_at(&r.b, 0) == 255 {
                    e.iflags |= I_Q0_FF;
                }
                if r.has_cd {
                    e.iflags |= I_NM;
                }
            }
            if keep == 1 {
                plp.active.push(p as u32);
            } else {
                plp.free.push(p as u32);
            }

            // Allocate the next pileup rec
            pnew = match plp.free.pop() {
                Some(s) => s as usize,
                None => plp.alloc() as usize,
            };
        } else {
            ret = 0;
            break;
        }
    }
    ret
}
