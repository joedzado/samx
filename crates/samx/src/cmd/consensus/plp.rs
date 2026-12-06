//! A port of samtools 1.25 `consensus_pileup.c`: the column-by-column pileup `consensus` uses
//! (Gap5's, not htslib's `bam_plp`).
//!
//! Pileup entries live in an arena and are recycled through a free list exactly as samtools'
//! `pileup_t` structs are, because the engine reads fields a recycled entry still holds from its
//! previous read: a read that starts with a deletion takes `MIN(p->qual, ...)` of the old
//! quality, and a read with no CIGAR operations keeps the old base and quality for its column.

use samx_core::pileup::bam::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FREVERSE, BAM_FUNMAP, Bam,
};

pub const NIL: u32 = u32::MAX;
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

/// `pileup_t`. `repr(C)` in this order so the fields every column reads share cache lines: the
/// first 64 bytes hold everything the consensus model reads per entry, the next line the rest of
/// what `get_next_base` reads (with the start of `b`, its data vector).
#[derive(Default)]
#[repr(C)]
pub struct Entry {
    /// Client data (`nm_init`'s local NM / homopolymer array).
    pub cd: Option<Vec<i32>>,
    pub next: u32,
    pub qual: i32,
    pub base4: i32,
    pub seq_offset: i32,
    /// `b.l_qseq()`, cached when the record is added.
    pub l_qseq: i32,
    pub ref_skip: i8,
    /// The read's MAPQ, kept here as samtools has it in the inline `bam1_t` core.
    pub mapq: u8,
    pub start: i8,
    pub base: u8,
    pub eof: i32,
    pub nth: i32,
    cigar_len: i32,
    cigar_op: i32,
    pub pos: i64,
    cigar_ind: i32,
    first_del: i32,
    /// `b.cigar.len()`, and where the packed sequence and the qualities start in `b.data`.
    n_cigar: i32,
    eofn: u32,
    eofl: u32,
    seq_at: u32,
    qual_at: u32,
    pub padding: i8,
    pub b_is_rev: bool,
    pub b: Bam,
}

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

/// The arena of pileup entries.
pub struct Plp {
    pub e: Vec<Entry>,
}

impl Plp {
    /// Iterate a list from `head` (entry indices).
    pub fn iter(&self, head: u32) -> ListIter<'_> {
        ListIter {
            plp: self,
            at: head,
        }
    }
}

pub struct ListIter<'a> {
    plp: &'a Plp,
    at: u32,
}

impl<'a> Iterator for ListIter<'a> {
    type Item = &'a Entry;
    #[inline]
    fn next(&mut self) -> Option<&'a Entry> {
        if self.at == NIL {
            return None;
        }
        let e = &self.plp.e[self.at as usize];
        self.at = e.next;
        Some(e)
    }
}

/// What a `seq_fetch` callback returns: a record, the end, or a read error (`r < -1`).
pub enum Fetch {
    Rec,
    Eof,
    Err,
}

/// The callbacks of `pileup_loop`.
pub trait Client {
    /// Read the next record into `b`.
    fn fetch(&mut self, b: &mut Bam) -> Fetch;
    /// `seq_init`: 1 keep, 0 drop, -1 error. `None` = no callback.
    fn init(&mut self, _p: &mut Entry) -> Option<i32> {
        None
    }
    /// `seq_column`: 0 ok, 1 stop, other = error.
    fn column(
        &mut self,
        plp: &Plp,
        head: u32,
        depth: i32,
        pos: i64,
        nth: i32,
        is_insert: i32,
    ) -> i32;
    /// `seq_free`
    fn free(&mut self, _p: &mut Entry) {}
}

/// `get_next_base`
#[inline(always)]
fn get_next_base(p: &mut Entry, pos: i64, nth: i32, is_insert: &mut i32) -> i32 {
    let n_cigar = p.n_cigar;
    let mut op = p.cigar_op;

    p.start -= (p.start > 0) as i8;
    if p.first_del != 0 && op != OP_P {
        p.first_del = 0;
    }
    *is_insert = 0;

    // Find pos first. The usual step, one column further inside an M/=/X operator, is the
    // loop's single pass with its tests decided up front.
    if p.pos < pos
        && p.pos.wrapping_add(1) == pos
        && p.cigar_len > 1
        && (op == OP_M || op == OP_EQ || op == OP_X)
    {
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
            let c = p.b.cigar[p.cigar_ind as usize];
            op = (c & 0xf) as i32;
            p.cigar_op = op;
            p.cigar_len = (c >> 4) as i32;
            p.cigar_ind += 1;
        }
        if (op == OP_M || op == OP_EQ || op == OP_X) && i64::from(p.cigar_len) <= pos - p.pos {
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
            let c = p.b.cigar[p.cigar_ind as usize];
            op = (c & 0xf) as i32;
            p.cigar_op = op;
            p.cigar_len = (c >> 4) as i32;
            p.cigar_ind += 1;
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
            p.qual = p.qual.min(i32::from(qual_at(&p.b, so + 1)));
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
                    p.qual = p.qual.min(i32::from(qual_at(&p.b, so + 1)));
                } else {
                    p.qual = p.qual.min(i32::from(qual_at(&p.b, so)));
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
            _ => {
                let fast = if (0..l_qseq).contains(&so) {
                    let su = so as usize;
                    let d = &p.b.data;
                    match (
                        d.get(p.qual_at as usize + su),
                        d.get(p.seq_at as usize + (su >> 1)),
                    ) {
                        (Some(&q), Some(&sb)) => Some((q, (sb >> ((!su & 1) << 2)) & 0xf)),
                        _ => None,
                    }
                } else {
                    None
                };
                if let Some((q, code)) = fast {
                    // A base inside the read (what the general case below reads too).
                    p.qual = i32::from(q);
                    p.base4 = i32::from(code);
                    p.base = b"NACMGRSVTWYHKDBN"[code as usize];
                } else if so < l_qseq {
                    p.qual = i32::from(qual_at(&p.b, so));
                    // b_seq[so/2] >> ((~so&1)<<2) & 0xf, with C's signed division.
                    let byte_i = so / 2;
                    let shift = ((!so) & 1) << 2;
                    let byte = seq_byte(&p.b, byte_i);
                    p.base4 = i32::from((byte >> shift) & 0xf);
                    p.base = b"NACMGRSVTWYHKDBN"[p.base4 as usize];
                } else {
                    p.base = b'N';
                    p.base4 = 15;
                    p.qual = 0xff;
                }
            }
        }
    }

    // Handle moving out of N (skip) into sequence again
    if p.eof != 0 && p.base != b'.' {
        p.start = 1;
        p.ref_skip = 1;
        p.eof = 0;
    }

    // Starting with an indel needs a minor fudge
    if p.start != 0 && p.cigar_op == OP_D {
        p.first_del = 1;
    }

    // Check if next op is an insertion of some sort
    if p.cigar_len == 0 {
        if p.cigar_ind < n_cigar {
            let c = p.b.cigar[p.cigar_ind as usize];
            op = (c & 0xf) as i32;
            p.cigar_op = op;
            p.cigar_len = (c >> 4) as i32;
            p.cigar_ind += 1;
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
            p.eof = i32::from(
                ci == n_cigar
                    || (ci + 1 == n_cigar && (p.b.cigar[ci as usize] & 0xf) as i32 == OP_H),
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

/// `pileup_loop`. Returns 0 on success, -1 on failure.
pub fn pileup_loop<C: Client>(client: &mut C, plp: &mut Plp) -> i32 {
    // The arena starts empty for every loop: samtools callocs fresh structs per call.
    plp.e.clear();
    let mut phead = NIL;
    let mut pfree = NIL;
    let mut ptail = NIL;
    let mut nth: i32 = 0;
    let mut col: i64 = 0;
    let mut last_ref: i32 = -1;

    plp.e.push(Entry {
        next: NIL,
        eofn: NIL,
        eofl: NIL,
        ..Entry::default()
    });
    let mut pnew: u32 = 0;
    let mut ret = -1;

    'outer: loop {
        let r = client.fetch(&mut plp.e[pnew as usize].b);
        if matches!(r, Fetch::Err) {
            eprintln!("pileup_loop() seq_fetch failure.");
            break 'outer;
        }
        let got = matches!(r, Fetch::Rec);
        let mut pos: i64;
        {
            let b = &plp.e[pnew as usize].b;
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
        while col < pos && phead != NIL {
            let mut eof_head = NIL;
            let mut eofp = NIL;
            let mut depth: i32 = 0;
            let mut is_insert: i32 = 0;
            let mut last = NIL;
            let mut p = phead;
            while p != NIL {
                let e = &mut plp.e[p as usize];
                let pnext = e.next;
                let mut ins = 0;
                match get_next_base(e, col, nth, &mut ins) {
                    0 => e.eof = 1,
                    STUCK => {
                        let name = String::from_utf8_lossy(e.b.qname());
                        match e.cigar_op {
                            OP_D | OP_N => eprintln!(
                                "samx consensus: read \"{name}\" has a zero-length {} CIGAR \
                                 operation, which samtools never finishes on",
                                if e.cigar_op == OP_D { 'D' } else { 'N' }
                            ),
                            op => eprintln!(
                                "samx consensus: read \"{name}\" has CIGAR operation {op}, \
                                 which samtools never finishes on (\"Unhandled cigar_op {op}\")"
                            ),
                        }
                        ret = PILEUP_STUCK;
                        break 'outer;
                    }
                    _ => {}
                }
                if e.eof == 1 {
                    e.eofl = last;
                    if eofp != NIL {
                        plp.e[eofp as usize].eofn = p;
                    }
                    eofp = p;
                    if eof_head == NIL {
                        eof_head = eofp;
                    }
                } else {
                    last = p;
                }
                if is_insert < ins {
                    is_insert = ins;
                }
                depth += 1;
                p = pnext;
            }
            ptail = if last == NIL { phead } else { last };

            let v = client.column(plp, phead, depth, col, nth, is_insert);

            // Remove dead seqs
            let mut p = eof_head;
            while p != NIL {
                let (eofl, pnext_list, eofn) = {
                    let e = &plp.e[p as usize];
                    (e.eofl, e.next, e.eofn)
                };
                if eofl != NIL {
                    plp.e[eofl as usize].next = pnext_list;
                } else {
                    phead = pnext_list;
                }
                plp.e[p as usize].next = pfree;
                pfree = p;
                client.free(&mut plp.e[p as usize]);
                p = eofn;
            }
            // `eofn` links are left as they are, like samtools (they are only followed from
            // `eof_head` within one column).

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
            let b = &plp.e[pnew as usize].b;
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
                let e = &mut plp.e[p as usize];
                e.next = NIL;
                e.cd = None;
                e.eofn = NIL;
                e.eofl = NIL;
                e.start = 2;
                e.eof = 0;
                e.pos = pos - 1;
                e.cigar_ind = 0;
                e.cigar_len = 0;
                e.cigar_op = -1;
                e.seq_offset = -1;
                e.first_del = 0;
                e.b_is_rev = e.b.flag() & BAM_FREVERSE != 0;
                e.mapq = e.b.mapq();
                e.l_qseq = e.b.l_qseq() as i32;
                e.n_cigar = e.b.cigar.len() as i32;
                // As `qual_at` and `seq_byte` place them (0 for a malformed record: the fast
                // path then finds nothing and the general one runs).
                let l = e.b.l_qseq() as i64;
                let qa = e.b.data.len() as i64 - e.b.aux().len() as i64 - l;
                let sa = qa - (l + 1) / 2;
                e.qual_at = u32::try_from(qa).unwrap_or(u32::MAX);
                e.seq_at = u32::try_from(sa).unwrap_or(u32::MAX);
            }
            let keep = match client.init(&mut plp.e[p as usize]) {
                None => 1,
                Some(-1) => {
                    plp.e[p as usize].next = pfree;
                    pfree = p;
                    break 'outer;
                }
                Some(v) => v,
            };
            if keep == 1 {
                if phead != NIL {
                    plp.e[ptail as usize].next = p;
                } else {
                    phead = p;
                }
                ptail = p;
            } else {
                plp.e[p as usize].next = pfree;
                pfree = p;
            }

            // Allocate the next pileup rec
            if pfree != NIL {
                pnew = pfree;
                pfree = plp.e[pfree as usize].next;
            } else {
                plp.e.push(Entry {
                    next: NIL,
                    eofn: NIL,
                    eofl: NIL,
                    ..Entry::default()
                });
                pnew = (plp.e.len() - 1) as u32;
            }
        } else {
            ret = 0;
            break;
        }
    }

    // Tidy up: samtools calls seq_free on the free list only.
    let mut p = pfree;
    while p != NIL {
        let next = plp.e[p as usize].next;
        client.free(&mut plp.e[p as usize]);
        p = next;
    }
    ret
}
