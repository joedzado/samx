//! samtools 1.25 `base_draw_aln` and `tv_pl_func` (`bam_tview.c`): one screen of alignments,
//! drawn through a [`Screen`] (the HTML/text buffer or the interactive terminal).

use std::collections::HashSet;

use samx_core::faidx::Faidx;
use samx_core::header::Header;
use samx_core::pileup::bam::{
    BAM_CDEL, BAM_CHARD_CLIP, BAM_CINS, BAM_CPAD, BAM_CREF_SKIP, BAM_FPAIRED, BAM_FPROPER_PAIR,
    SEQ_NT16_INT, SEQ_NT16_STR,
};
use samx_core::pileup::input::Input;
use samx_core::pileup::{Bam, Entry, Plp};

use super::call::{CallRet, Caller};
use super::lpl::Lpl;
// htslib's table exactly (FASTA digits '0'..'3' are A, C, G, T for a read's `=` bases).
use crate::cmd::depad::HTS_NT16 as SEQ_NT16_TABLE;

const BAM_FSECONDARY: u16 = 256;
/// Positions from here on get a scale mark every 20 columns instead of 10.
const TEN_DIGITS: i64 = 1_000_000_000;
const TV_MIN_ALNROW: i32 = 2;

pub const TV_COLOR_MAPQ: i32 = 0;
pub const TV_COLOR_BASEQ: i32 = 1;
pub const TV_COLOR_NUCL: i32 = 2;
pub const TV_COLOR_COL: i32 = 3;
pub const TV_COLOR_COLQ: i32 = 4;
pub const TV_BASE_NUCL: i32 = 0;
pub const TV_BASE_COLOR_SPACE: i32 = 1;

/// The drawing calls of `tview_t` (`my_mvprintw`, `my_mvaddch`, …).
pub trait Screen {
    /// `my_mvaddch`
    fn mvaddch(&mut self, y: i32, x: i32, ch: u8);
    /// `my_mvprintw(tv, y, x, "%s", s)` (`mcol` is the view's width).
    fn mvprintw(&mut self, mcol: i32, y: i32, x: i32, s: &[u8]);
    fn attron(&mut self, a: u32);
    fn attroff(&mut self, a: u32);
    fn clear(&mut self);
    fn colorpair(&self, n: i32) -> u32;
    fn underline(&self) -> u32;
}

/// Why a draw stopped the program (samtools exits 1 after printing these).
pub enum DrawError {
    /// "Could not read the reference sequence. …"
    Reference,
    /// "samtools tview: could not read from input file"
    Read,
}

/// `tview_t` without the callbacks.
pub struct Tview {
    pub mrow: i32,
    pub mcol: i32,
    pub header: Header,
    pub input: Input,
    pub fai: Option<Faidx>,
    pub caller: Caller,
    pub lpl: Lpl,
    pub left_pos: i64,
    pub last_pos: i64,
    pub l_ref: i64,
    pub curr_tid: i32,
    pub ccol: i32,
    pub row_shift: i32,
    pub base_for: i32,
    pub color_for: i32,
    pub is_dot: bool,
    pub ins: bool,
    pub no_skip: bool,
    pub show_name: bool,
    pub inverse: bool,
    pub reference: Option<Vec<u8>>,
    /// `-s`: the read groups to show (`rg_hash`).
    pub rg: Option<HashSet<Vec<u8>>>,
    // scratch
    levels: Vec<i32>,
    ht: Vec<(bool, bool)>,
    ins_len: Vec<i32>,
    ins_seq: Vec<Vec<u8>>,
    bcr: CallRet,
}

pub fn tid2name(h: &Header, tid: i32) -> Option<&[u8]> {
    let t = usize::try_from(tid).ok()?;
    h.parsed()
        .reference_sequences()
        .get_index(t)
        .map(|(n, _)| n.as_ref())
}

/// The read-name character `r` mode draws at query position `q`, as samtools reads it from
/// htslib's in-memory name: NUL-padded to a multiple of 4 bytes, so past the name's end it draws
/// NULs (curses shows `^@`) until the last byte, then spaces.
fn name_char(b: &Bam, q: i64) -> u8 {
    let l = i64::from(b.data[8]);
    let padded = (l + 3) & !3;
    if q + 1 >= padded {
        b' '
    } else if q < l {
        b.data[32 + q as usize]
    } else {
        0
    }
}

fn toupper(c: u8) -> u8 {
    c.to_ascii_uppercase()
}

fn tolower(c: u8) -> u8 {
    c.to_ascii_lowercase()
}

/// `bam_plp_insertion(p, &ks, NULL)`: the inserted (and padded) bases after this position and
/// their count (C `int` arithmetic).
fn insertion(e: &Entry, b: &Bam, ins: &mut Vec<u8>) -> i32 {
    ins.clear();
    if e.indel <= 0 {
        return 0;
    }
    let cigar = &b.cigar;
    let n = cigar.len();
    let mut nb: i32 = 0;
    let mut k = (e.cigar_ind + 1) as usize;
    while k < n {
        match cigar[k] & 0xf {
            BAM_CPAD | BAM_CINS => nb = nb.wrapping_add((cigar[k] >> 4) as i32),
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
            BAM_CPAD => ins.extend(std::iter::repeat_n(b'*', l as usize)),
            BAM_CINS => {
                for _ in 0..l {
                    let q = i64::from(e.qpos) + j - i64::from(e.is_del);
                    ins.push(if q < l_qseq {
                        SEQ_NT16_STR[b.seqi(q as usize) as usize]
                    } else {
                        b'N'
                    });
                    j += 1;
                }
            }
            _ => break,
        }
        k += 1;
    }
    nb
}

/// `bam_aux_get(b, tag)` as a C string (`bam_aux2Z`: `None` unless type `Z`).
fn aux_z<'a>(b: &'a Bam, tag: &[u8; 2]) -> Option<&'a [u8]> {
    let v = b.aux_get(tag)?;
    if v.first() != Some(&b'Z') {
        return None;
    }
    let s = &v[1..];
    Some(&s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())])
}

/// Byte `i` of a C string (its NUL at `len`; out of range reads as 0 here, where C reads past
/// the string).
fn cs_at(s: &[u8], i: i64) -> u8 {
    usize::try_from(i)
        .ok()
        .and_then(|i| s.get(i).copied())
        .unwrap_or(0)
}

fn leading_hard_clip(b: &Bam) -> i64 {
    match b.cigar.first() {
        Some(&c) if c & 0xf == BAM_CHARD_CLIP => i64::from(c >> 4),
        _ => 0,
    }
}

fn seq_char(b: &Bam, i: i64) -> u8 {
    if i >= 0 && (i as usize) < b.l_qseq() {
        SEQ_NT16_STR[b.seqi(i as usize) as usize]
    } else {
        b'='
    }
}

/// `bam_aux_getCSi`
fn cs_i(b: &Bam, i: i64) -> u8 {
    let Some(cs) = aux_z(b, b"CS") else { return 0 };
    let i = if b.is_rev() {
        cs.len() as i64 - 1 - i - leading_hard_clip(b)
    } else {
        i + 1
    };
    cs_at(cs, i)
}

/// `bam_aux_getCQi`
fn cq_i(b: &Bam, i: i64) -> u8 {
    let Some(cq) = aux_z(b, b"CQ") else { return 0 };
    let i = if b.is_rev() {
        cq.len() as i64 - 1 - i - leading_hard_clip(b)
    } else {
        i
    };
    cs_at(cq, i)
}

fn nt2int(a: u8) -> u8 {
    match a.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

/// `bam_aux_getCEi`
fn ce_i(b: &Bam, i: i64) -> u8 {
    let Some(cs) = aux_z(b, b"CS") else { return 0 };
    let (cur_color, prev_b, cur_b);
    if b.is_rev() {
        let csi = cs.len() as i64 - 1 - i - leading_hard_clip(b);
        cur_color = cs_at(cs, csi);
        prev_b = if csi == 1 {
            b"TGCAN"[nt2int(cs_at(cs, 0)) as usize]
        } else {
            seq_char(b, i + 1)
        };
        cur_b = seq_char(b, i);
    } else {
        cur_color = cs_at(cs, i + 1);
        prev_b = if i == 0 {
            cs_at(cs, 0)
        } else {
            seq_char(b, i - 1)
        };
        cur_b = seq_char(b, i);
    }
    let (a, c) = (nt2int(prev_b), nt2int(cur_b));
    let cor = if a == 4 || c == 4 {
        b'4'
    } else {
        b"0123"[(a ^ c) as usize]
    };
    if cur_color == cor { b'-' } else { cur_color }
}

/// `bam_get_qual(b)[i]`, reading on into the tags as C does for a read without qualities.
fn qual_at(b: &Bam, i: i32) -> i32 {
    let off = 32 + usize::from(b.data[8]) + 4 * b.cigar.len() + b.l_qseq().div_ceil(2);
    b.data
        .get(off + i.max(0) as usize)
        .map_or(0, |&q| i32::from(q))
}

impl Tview {
    pub fn new(header: Header, input: Input, fai: Option<Faidx>) -> Tview {
        Tview {
            mrow: 24,
            mcol: 80,
            header,
            input,
            fai,
            caller: Caller::new(0.83, 13),
            lpl: Lpl::new(),
            left_pos: 0,
            last_pos: 0,
            l_ref: 0,
            curr_tid: 0,
            ccol: 0,
            row_shift: 0,
            base_for: TV_BASE_NUCL,
            color_for: TV_COLOR_MAPQ,
            is_dot: true,
            ins: true,
            no_skip: false,
            show_name: false,
            inverse: false,
            reference: None,
            rg: None,
            levels: Vec::new(),
            ht: Vec::new(),
            ins_len: Vec::new(),
            ins_seq: Vec::new(),
            bcr: CallRet::default(),
        }
    }

    /// `tv_push_aln`'s read group filter.
    fn keep(&self, b: &Bam) -> bool {
        let Some(rg) = &self.rg else { return true };
        match aux_z(b, b"RG") {
            Some(v) => rg.contains(v),
            None => false,
        }
    }

    fn ref_at(&self, i: i64) -> u8 {
        match &self.reference {
            Some(r) => cs_at(r, i),
            None => b'N',
        }
    }

    /// `base_draw_aln`
    pub fn draw_aln<S: Screen>(
        &mut self,
        scr: &mut S,
        tid: i32,
        pos: i64,
    ) -> Result<(), DrawError> {
        scr.clear();
        self.curr_tid = tid;
        self.left_pos = pos;
        self.last_pos = self.left_pos - 1;
        self.ccol = 0;
        if let Some(fai) = &mut self.fai {
            self.reference = None;
            let name = tid2name(&self.header, self.curr_tid)
                .unwrap_or_default()
                .to_vec();
            match fai.fetch_seq64(
                &name,
                self.left_pos,
                self.left_pos + i64::from(self.mcol) - 1,
            ) {
                Ok(r) => {
                    self.l_ref = r.len() as i64;
                    self.reference = Some(r);
                }
                Err(_) => return Err(DrawError::Reference),
            }
        }
        self.lpl.reset();
        let mut plp: Plp<()> = Plp::new();
        // htslib's iterator for a reference the header does not have returns nothing.
        let n_targets = self.header.parsed().reference_sequences().len();
        let have_ref = usize::try_from(self.curr_tid).is_ok_and(|t| t < n_targets);
        if have_ref {
            self.input.query(
                self.curr_tid,
                self.left_pos,
                self.left_pos + i64::from(self.mcol),
            );
        }
        let mut b = Bam::default();
        let mut failed = false;
        if have_ref {
            loop {
                match self.input.next(&mut b) {
                    Ok(true) => {}
                    Ok(false) => break,
                    Err(_) => return Err(DrawError::Read),
                }
                if !self.keep(&b) {
                    continue;
                }
                if self.no_skip {
                    for c in b.cigar.iter_mut() {
                        if *c & 0xf == BAM_CREF_SKIP {
                            *c = (*c >> 4 << 4) | BAM_CDEL;
                        }
                    }
                }
                if failed || plp.push(&mut b).is_err() {
                    // samtools ignores the pileup's error; nothing more is drawn.
                    failed = true;
                    continue;
                }
                self.drain(scr, &mut plp, &mut failed);
            }
        }
        plp.push_eof();
        self.drain(scr, &mut plp, &mut failed);

        while self.ccol < self.mcol {
            let pos = self.last_pos + 1;
            let interval = if pos < TEN_DIGITS { 10 } else { 20 };
            if pos % interval == 0 && self.mcol - self.ccol >= 10 {
                scr.mvprintw(self.mcol, 0, self.ccol, format!("{}", pos + 1).as_bytes());
            }
            let c = if self.reference.is_some() && pos - self.left_pos < self.l_ref {
                self.ref_at(pos - self.left_pos)
            } else {
                b'N'
            };
            scr.mvaddch(1, self.ccol, c);
            self.ccol += 1;
            self.last_pos += 1;
        }
        Ok(())
    }

    fn drain<S: Screen>(&mut self, scr: &mut S, plp: &mut Plp<()>, failed: &mut bool) {
        if *failed {
            return;
        }
        loop {
            match plp.next_pos() {
                Ok(Some((_tid, pos))) => {
                    let pl = plp.entries();
                    self.ht.clear();
                    self.ht.extend(pl.iter().map(|e| (e.is_head, e.is_tail)));
                    let ht = std::mem::take(&mut self.ht);
                    let mut levels = std::mem::take(&mut self.levels);
                    let max_level = self.lpl.assign(&ht, &mut levels);
                    self.pl_func(scr, pos, pl, &levels, plp);
                    self.lpl.finish(&ht, max_level);
                    self.levels = levels;
                    self.ht = ht;
                }
                Ok(None) => return,
                Err(_) => {
                    *failed = true;
                    return;
                }
            }
        }
    }

    /// `tv_pl_func`
    fn pl_func<S: Screen>(
        &mut self,
        scr: &mut S,
        pos: i64,
        pl: &[Entry],
        levels: &[i32],
        plp: &Plp<()>,
    ) {
        if pos < self.left_pos || self.ccol > self.mcol {
            return;
        }
        let rb = if self.reference.is_some() && pos - self.left_pos < self.l_ref {
            self.ref_at(pos - self.left_pos)
        } else {
            b'N'
        };
        let mut cp = self.last_pos + 1;
        while cp < pos {
            let interval = if cp < TEN_DIGITS { 10 } else { 20 };
            if cp % interval == 0 && self.mcol - self.ccol >= 10 {
                scr.mvprintw(self.mcol, 0, self.ccol, format!("{}", cp + 1).as_bytes());
            }
            let c = self.ref_at(cp - self.left_pos);
            scr.mvaddch(1, self.ccol, c);
            self.ccol += 1;
            cp += 1;
        }
        let interval = if pos < TEN_DIGITS { 10 } else { 20 };
        if pos % interval == 0 && self.mcol - self.ccol >= 10 {
            scr.mvprintw(self.mcol, 0, self.ccol, format!("{}", pos + 1).as_bytes());
        }
        // call consensus
        let call: u32;
        {
            let bcr = &mut self.bcr;
            self.caller.glfgen(
                pl,
                |n| plp.bam(n),
                i32::from(SEQ_NT16_TABLE[rb as usize]),
                bcr,
            );
            let mut qsum = [0i32; 4];
            for (i, q) in qsum.iter_mut().enumerate() {
                *q = ((bcr.qsum[i] as i32) << 2) | i as i32;
            }
            for i in 1..4 {
                let mut j = i;
                while j > 0 && qsum[j] > qsum[j - 1] {
                    qsum.swap(j, j - 1);
                    j -= 1;
                }
            }
            let a1 = (qsum[0] & 3) as usize;
            let a2 = (qsum[1] & 3) as usize;
            let prior = 30f64;
            let mut p = [
                f64::from(bcr.p[a1 * 5 + a1]),
                f64::from(bcr.p[a1 * 5 + a2]) + prior,
                f64::from(bcr.p[a2 * 5 + a2]),
            ];
            if b"ACGT"[a1] != toupper(rb) {
                p[0] += prior + 3.;
            }
            if b"ACGT"[a2] != toupper(rb) {
                p[2] += prior + 3.;
            }
            call = if p[0] < p[1] && p[0] < p[2] {
                ((1u32 << a1) << 16) | ((p[1].min(p[2]) - p[0] + 0.499) as i32 as u32)
            } else if p[2] < p[1] && p[2] < p[0] {
                ((1u32 << a2) << 16) | ((p[0].min(p[1]) - p[2] + 0.499) as i32 as u32)
            } else {
                ((1u32 << a1 | 1u32 << a2) << 16) | ((p[0].min(p[2]) - p[1] + 0.499) as i32 as u32)
            };
        }
        let mut attr = scr.underline();
        let mut chr = b",ACMGRSVTWYHKDBN"[(call >> 16 & 0xf) as usize];
        let i = ((call & 0xffff) / 10 + 1).min(4) as i32;
        attr |= scr.colorpair(i);
        if chr == toupper(rb) {
            chr = b'.';
        }
        scr.attron(attr);
        scr.mvaddch(2, self.ccol, chr);
        scr.attroff(attr);

        let mut max_ins = 0i32;
        self.ins_len.clear();
        if self.ins {
            self.ins_seq
                .resize_with(pl.len().max(self.ins_seq.len()), Vec::new);
            for (k, p) in pl.iter().enumerate() {
                let len = insertion(p, plp.bam(p.node), &mut self.ins_seq[k]);
                self.ins_len.push(len);
                if max_ins < len {
                    max_ins = len;
                }
            }
        }
        // core loop
        let mut j = 0i32;
        while j <= max_ins {
            for (k, p) in pl.iter().enumerate() {
                let b = plp.bam(p.node);
                let row = TV_MIN_ALNROW + levels[k] - self.row_shift;
                let rev = b.is_rev();
                let dot = if rev { b',' } else { b'.' };
                let mut chr: u8;
                if j == 0 {
                    if !p.is_del {
                        let cs = if self.base_for == TV_BASE_COLOR_SPACE {
                            cs_i(b, i64::from(p.qpos))
                        } else {
                            0
                        };
                        if cs != 0 {
                            chr = cs;
                            if self.is_dot && ce_i(b, i64::from(p.qpos)) == b'-' {
                                chr = dot;
                            }
                        } else if self.show_name {
                            chr = name_char(b, i64::from(p.qpos));
                        } else {
                            chr = if (p.qpos as usize) < b.l_qseq() {
                                SEQ_NT16_STR[b.seqi(p.qpos as usize) as usize]
                            } else {
                                b'N'
                            };
                            if self.is_dot && toupper(chr) == toupper(rb) {
                                chr = dot;
                            }
                        }
                    } else {
                        chr = if p.is_refskip {
                            if rev { b'<' } else { b'>' }
                        } else {
                            b'*'
                        };
                    }
                } else {
                    // padding
                    let len = self.ins_len[k];
                    if j > len {
                        chr = b'*';
                    } else if self.base_for == TV_BASE_NUCL {
                        if self.show_name {
                            chr = name_char(b, i64::from(p.qpos) + i64::from(j));
                        } else {
                            chr = self.ins_seq[k][(j - 1) as usize];
                        }
                    } else {
                        let q = i64::from(p.qpos) + i64::from(j);
                        chr = cs_i(b, q);
                        if self.is_dot && ce_i(b, q) == b'-' {
                            chr = dot;
                        }
                    }
                }
                if row > TV_MIN_ALNROW && row < self.mrow {
                    let mut attr = 0u32;
                    let flag = b.flag();
                    if (flag & BAM_FPAIRED != 0 && flag & BAM_FPROPER_PAIR == 0)
                        || flag & BAM_FSECONDARY != 0
                    {
                        attr |= scr.underline();
                    }
                    let x = match self.color_for {
                        TV_COLOR_BASEQ => Some((qual_at(b, p.qpos) / 10 + 1).min(4)),
                        TV_COLOR_MAPQ => Some((i32::from(b.mapq()) / 10 + 1).min(4)),
                        TV_COLOR_NUCL => Some(if (p.qpos as usize) < b.l_qseq() {
                            i32::from(SEQ_NT16_INT[b.seqi(p.qpos as usize) as usize]) + 5
                        } else {
                            4
                        }),
                        TV_COLOR_COL => {
                            let x = match cs_i(b, i64::from(p.qpos)) {
                                c @ b'0'..=b'4' => i32::from(c - b'0'),
                                _ => i32::from(
                                    SEQ_NT16_INT[if (p.qpos as usize) < b.l_qseq() {
                                        b.seqi(p.qpos as usize) as usize
                                    } else {
                                        0
                                    }],
                                ),
                            };
                            Some(x + 5)
                        }
                        TV_COLOR_COLQ => {
                            let mut x = cq_i(b, i64::from(p.qpos)) as i8 as i32;
                            if x == 0 {
                                x = qual_at(b, p.qpos);
                            }
                            Some((x / 10 + 1).min(4))
                        }
                        _ => None,
                    };
                    if let Some(x) = x {
                        attr |= scr.colorpair(x);
                    }
                    scr.attron(attr);
                    scr.mvaddch(
                        row,
                        self.ccol,
                        if rev { tolower(chr) } else { toupper(chr) },
                    );
                    scr.attroff(attr);
                }
            }
            let c = if j != 0 { b'*' } else { rb };
            if c == b'*' {
                let attr = scr.colorpair(8);
                scr.attron(attr);
                scr.mvaddch(1, self.ccol, c);
                scr.attroff(attr);
            } else {
                scr.mvaddch(1, self.ccol, c);
            }
            self.ccol += 1;
            j += 1;
        }
        self.last_pos = pos;
    }
}
