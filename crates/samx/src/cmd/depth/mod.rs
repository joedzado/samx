//! `samx depth`: per-base read depth, a port of samtools 1.25 `bam2depth.c` (the 2021
//! "fastdepth" rewrite: a ring buffer of counts per input file filled from each record's CIGAR,
//! no pileup engine).
//!
//! Quirks kept on purpose (each matches samtools 1.25):
//! - `-H` prints the input names as given; with `-X` the names printed are the last `nfiles`
//!   arguments (the index names).
//! - `-d`/`-m` take a value and are ignored; `-o` given twice keeps the first.
//! - Unsorted input is only detected when a record ends before the last printed position.
//! - Zero-depth rows inside a reference come only with `-a`; rows between records print while
//!   any file still has coverage there.

mod cramp;
pub mod fuzzing;
pub(crate) mod getopt;
pub(crate) mod input;

use std::collections::HashMap;
use std::io::{self, Write};

use anyhow::Result;

use crate::cmd::view::bed::Bed;
use getopt::{Ev, LongOpt, code};
use input::{Input, OpenError, OpenOpts, Rec};
use samx_core::rawbam::RefSeq;

const USAGE: &str = "\
Usage: samtools depth [options] in.bam [in.bam ...]

Options:
  -a           Output all positions (including zero depth)
  -a -a, -aa   Output absolutely all positions, including unused ref seqs
  -r REG       Specify a region in chr or chr:from-to syntax
  -b FILE      Use bed FILE for list of regions
  -f FILE      Specify list of input BAM/SAM/CRAM filenames
  -X           Use custom index files (in -X *.bam *.bam.bai order)
  -g INT       Remove specified flags from default filter-out flag list
  -G, --excl-flags FLAGS
               Add specified flags to the  default filter-out flag list
               [UNMAP,SECONDARY,QCFAIL,DUP]
      --incl-flags FLAGS
               Only include records with at least one the FLAGs present [0]
      --require-flags FLAGS
               Only include records with all of the FLAGs present [0]
  -H           Print a file header line
  -l INT       Minimum read length [0]
  -o FILE      Write output to FILE [stdout]
  -q, --min-BQ INT
               Filter bases with base quality smaller than INT [0]
  -Q, --min-MQ INT
               Filter alignments with mapping quality smaller than INT [0]
  -J           Include reads with deletions in depth computation
  -s           Do not count overlapping reads within a template
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

const SHORT: &str = "@:q:Q:JHd:m:l:g:G:o:ar:Xf:b:s";
const INCL_FLAGS: i32 = 1;
const REQUIRE_FLAGS: i32 = 2;
const LONG: &[LongOpt] = &[
    ("min-MQ", true, 'Q' as i32),
    ("min-mq", true, 'Q' as i32),
    ("min-BQ", true, 'q' as i32),
    ("min-bq", true, 'q' as i32),
    ("excl-flags", true, 'G' as i32),
    ("incl-flags", true, INCL_FLAGS),
    ("require-flags", true, REQUIRE_FLAGS),
    // SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 0, '@')
    ("input-fmt", true, code::DISABLED),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, code::DISABLED),
    ("output-fmt-option", true, code::DISABLED),
    ("reference", true, code::REFERENCE),
    ("threads", true, '@' as i32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

fn err(msg: impl std::fmt::Display) {
    eprintln!("samtools depth: {msg}");
}

/// htslib `hts_opt_add` acceptance for `--input-fmt-option` (the value checks samtools makes
/// before it would apply the option). Returns the `reference=` value if that's what was set.
pub(crate) fn fmt_option(arg: &str) -> Result<Option<String>, ()> {
    let (name, val) = match arg.split_once('=') {
        Some((n, v)) => (n, v),
        None => (arg, "1"),
    };
    let int_range = |lo: i64, hi: i64| -> bool {
        let t = val.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
        let d = t.strip_prefix(['+', '-']).unwrap_or(t);
        !d.is_empty()
            && d.bytes().all(|b| b.is_ascii_digit())
            && t.parse::<i64>().is_ok_and(|v| v >= lo && v <= hi)
    };
    let ok = match name.to_ascii_lowercase().as_str() {
        "decode_md" | "no_ref" | "pos_delta" | "ignore_md5" | "use_bzip2" | "use_rans"
        | "use_lzma" | "use_tok" | "use_fqz" | "use_arith" | "store_md" | "store_nm"
        | "remove_ur" => int_range(0, 1),
        "verbosity" => int_range(0, i32::MAX as i64),
        "seqs_per_slice" => int_range(1, (i32::MAX / 512) as i64),
        "bases_per_slice" => int_range(1, i32::MAX as i64),
        "slices_per_container" => int_range(1, 512),
        "embed_ref" => int_range(-1, 2),
        "multi_seq_per_slice" => int_range(-1, 1),
        "nthreads" => int_range(0, (i32::MAX / 2) as i64),
        "level" => int_range(-1, i32::MAX as i64),
        "lossy_names" => int_range(0, i32::MAX as i64),
        "required_fields" => int_range(0, 1 << 20),
        "reference" => return Ok(Some(val.to_string())),
        "fast" | "normal" | "small" | "archive" | "version" | "name_prefix" | "filter"
        | "fastq_aux" | "fastq_barcode" | "fastq_rnum" | "fastq_casava" | "fastq_name2"
        | "fastq_umi" | "fastq_umi_regex" | "cache_size" | "block_size" => true,
        _ => {
            eprintln!("[E::hts_opt_add] Unknown option '{name}'");
            false
        }
    };
    if ok { Ok(None) } else { Err(()) }
}

/// samtools `parse_int_value`.
pub(crate) fn parse_int_value(s: &str) -> Option<i32> {
    let t = s.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
    let d = t.strip_prefix(['+', '-']).unwrap_or(t);
    if d.is_empty() || !d.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    t.parse::<i64>().ok().and_then(|v| i32::try_from(v).ok())
}

struct Opt {
    header: bool,
    flag: u32,
    incl_flag: u32,
    require_flag: u32,
    min_qual: i32,
    min_mqual: i32,
    min_len: i32,
    skip_del: bool,
    all_pos: u32,
    remove_overlaps: bool,
    reg: Option<String>,
    bed: Option<Bed>,
}

/// kstring with C semantics: `l` can move back over bytes that stay in memory.
struct KStr {
    mem: Vec<u8>,
    l: usize,
}

impl KStr {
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

struct DepthHist {
    size: usize,
    hist: Vec<Vec<i32>>,
    end_pos: Vec<i64>,
    last_output: i64,
    last_ref: i32,
    nfiles: usize,
    ref_name: Vec<u8>,
    ks: KStr,
    beg: i64,
    end: i64,
    tid: i32,
}

fn tid2name(h: &[RefSeq], tid: i32) -> &[u8] {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.get(t))
        .map_or(&b""[..], |r| r.name.as_slice())
}

fn tid2len(h: &[RefSeq], tid: i32) -> i64 {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.get(t))
        .map_or(0, |r| r.len)
}

#[inline]
fn slot(i: i64, mask: usize) -> usize {
    (i as u64 as usize) & mask
}

struct Depth<'a, W: Write> {
    opt: &'a Opt,
    out: W,
    dh: DepthHist,
}

/// Depth error: input not sorted, bad CIGAR, or I/O.
struct Fail;

impl<W: Write> Depth<'_, W> {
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
            err("Data is not position sorted");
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
                    incr(hist, s0, len, qual, spos, min_qual);
                    if oplen as usize > len {
                        incr(hist, 0, oplen as usize - len, qual, spos + len, min_qual);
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
fn incr(hist: &mut [i32], at: usize, len: usize, qual: &[u8], spos: usize, min_qual: i32) {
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

/// `qlen_used`: query bases aligned in some way (soft clips excluded).
fn qlen_used(b: &Rec) -> i64 {
    if b.l_qseq > 0 {
        let mut l = b.l_qseq as i64;
        let n = b.cigar.len();
        let mut kl = 0;
        while kl < n {
            if b.cigar[kl] & 0xf == 4 {
                l -= i64::from(b.cigar[kl] >> 4);
                kl += 1;
            } else {
                break;
            }
        }
        let mut kr = n as isize - 1;
        while kr > kl as isize {
            let c = b.cigar[kr as usize];
            if c & 0xf == 4 {
                l -= i64::from(c >> 4);
                kr -= 1;
            } else {
                break;
            }
        }
        l
    } else {
        b.cigar
            .iter()
            .filter(|&&c| matches!(c & 0xf, 0 | 1 | 7 | 8))
            .map(|&c| i64::from(c >> 4))
            .sum()
    }
}

fn keep(opt: &Opt, b: &Rec) -> bool {
    if b.tid < 0 {
        return false;
    }
    let flag = u32::from(b.flag);
    if flag & opt.flag != 0 {
        return false;
    }
    if opt.incl_flag != 0 && flag & opt.incl_flag == 0 {
        return false;
    }
    if flag & opt.require_flag != opt.require_flag {
        return false;
    }
    if i32::from(b.mapq) < opt.min_mqual {
        return false;
    }
    if opt.min_len != 0 && qlen_used(b) < i64::from(opt.min_len) {
        return false;
    }
    true
}

/// Next record of input `i` that passes the filters; `Ok(false)` at its end.
fn next_kept(opt: &Opt, input: &mut Input, b: &mut Rec) -> Result<bool, Fail> {
    loop {
        match input.next(b) {
            Ok(false) => return Ok(false),
            Ok(true) => {
                if keep(opt, b) {
                    return Ok(true);
                }
            }
            Err(e) => {
                if !input::is_out_of_range(&e) {
                    err(e);
                }
                return Err(Fail);
            }
        }
    }
}

fn fastdepth_core<W: Write>(
    opt: &Opt,
    names: &[String],
    inputs: &mut [Input],
    out: W,
) -> Result<(), Fail> {
    let nfiles = inputs.len();
    let itr = inputs.first().and_then(|i| i.itr);
    let mut d = Depth {
        opt,
        out,
        dh: DepthHist {
            size: 0,
            hist: vec![Vec::new(); nfiles],
            end_pos: vec![0; nfiles],
            last_output: itr.map_or(0, |t| t.beg),
            last_ref: -99,
            nfiles,
            ref_name: Vec::new(),
            ks: KStr {
                mem: Vec::with_capacity(256),
                l: 0,
            },
            beg: itr.map_or(-1, |t| t.beg),
            end: itr.map_or(-1, |t| t.end),
            tid: itr.map_or(0, |t| t.tid),
        },
    };
    let io = |_e: io::Error| Fail;
    if opt.header {
        let mut line = b"#CHROM\tPOS".to_vec();
        for n in names {
            line.push(b'\t');
            line.extend_from_slice(n.as_bytes());
        }
        line.push(b'\n');
        d.out.write_all(&line).map_err(io)?;
    }
    let mut overlaps: Option<Vec<HashMap<Vec<u8>, i64>>> =
        opt.remove_overlaps.then(|| vec![HashMap::new(); nfiles]);
    let mut recs: Vec<Rec> = vec![Rec::default(); nfiles];
    let mut finished = vec![false; nfiles];
    let mut to_go = nfiles;
    for i in 0..nfiles {
        if !next_kept(opt, &mut inputs[i], &mut recs[i])? {
            finished[i] = true;
            to_go -= 1;
        }
    }
    while to_go > 0 {
        let (mut best_tid, mut best_pos, mut best) = (i32::MAX, i64::MAX, 0usize);
        for (i, b) in recs.iter().enumerate() {
            if finished[i] {
                continue;
            }
            if best_tid > b.tid {
                best_tid = b.tid;
                best_pos = b.pos;
                best = i;
            } else if best_tid == b.tid && best_pos > b.pos {
                best_pos = b.pos;
                best = i;
            }
        }
        let i = best;
        let b = &recs[i];
        let mut clip = 0;
        if let Some(ov) = overlaps.as_mut()
            && b.flag & 1 != 0
            && b.flag & 8 == 0
        {
            match ov[i].remove(&b.qname) {
                Some(e) => clip = e,
                None => {
                    let endpos = b.endpos();
                    if b.mpos == -1 || (b.tid == b.mtid && b.mpos <= endpos) {
                        ov[i].insert(b.qname.clone(), endpos);
                    }
                }
            }
        }
        d.add(&inputs[i].refs, Some(&recs[i]), clip, i)?;
        if !finished[i] && !next_kept(opt, &mut inputs[i], &mut recs[i])? {
            finished[i] = true;
            to_go -= 1;
        }
    }
    let h0: &[RefSeq] = inputs.first().map_or(&[], |i| i.refs.as_slice());
    d.add(h0, None, 0, 0)?;
    d.out.flush().map_err(io)?;
    Ok(())
}

fn usage_exit(to_stdout: bool, code: u8) -> Result<u8> {
    if to_stdout {
        print!("{USAGE}");
        let _ = io::stdout().flush();
    } else {
        eprint!("{USAGE}");
    }
    Ok(code)
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt::parse(args, SHORT, LONG);
    let mut opt = Opt {
        header: false,
        flag: 0x4 | 0x100 | 0x400 | 0x200,
        incl_flag: 0,
        require_flag: 0,
        min_qual: 0,
        min_mqual: 0,
        min_len: 0,
        skip_del: true,
        all_pos: 0,
        remove_overlaps: false,
        reg: None,
        bed: None,
    };
    let mut file_list: Option<String> = None;
    let mut has_index_file = false;
    let mut out_file: Option<(String, std::fs::File)> = None;
    let mut reference: Option<String> = None;
    let mut nthreads: Option<i32> = None;
    for ev in parsed.events {
        let (c, arg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("samtools depth: {m}");
                return usage_exit(false, 1);
            }
        };
        let flag_arg = |s: &str| -> Option<u32> {
            let f = input::str2flag(s);
            if f < 0 {
                err(format!("Unknown flag '{s}'"));
                None
            } else {
                Some(f as u32)
            }
        };
        match c {
            x if x == 'a' as i32 => opt.all_pos += 1,
            x if x == 'b' as i32 => match Bed::read(&arg) {
                Ok(b) => opt.bed = Some(b),
                Err(e) => {
                    err(format!("Could not read file \"{arg}\": {e}"));
                    return Ok(1);
                }
            },
            x if x == 'f' as i32 => file_list = Some(arg),
            x if x == 'd' as i32 || x == 'm' as i32 => {}
            x if x == 'g' as i32 => match flag_arg(&arg) {
                Some(f) => opt.flag &= !f,
                None => return Ok(1),
            },
            x if x == 'G' as i32 => match flag_arg(&arg) {
                Some(f) => opt.flag |= f,
                None => return Ok(1),
            },
            INCL_FLAGS => match flag_arg(&arg) {
                Some(f) => opt.incl_flag |= f,
                None => return Ok(1),
            },
            REQUIRE_FLAGS => match flag_arg(&arg) {
                Some(f) => opt.require_flag |= f,
                None => return Ok(1),
            },
            x if x == 'l' as i32 => opt.min_len = input::atoi(&arg),
            x if x == 'H' as i32 => opt.header = true,
            x if x == 'q' as i32 => opt.min_qual = input::atoi(&arg),
            x if x == 'Q' as i32 => opt.min_mqual = input::atoi(&arg),
            x if x == 'J' as i32 => opt.skip_del = false,
            x if x == 'o' as i32 => {
                if out_file.is_none() {
                    match std::fs::File::create(&arg) {
                        Ok(f) => out_file = Some((arg, f)),
                        Err(e) => {
                            err(format!("Cannot open \"{arg}\" for writing.: {e}"));
                            return Ok(1);
                        }
                    }
                }
            }
            x if x == 'r' as i32 => opt.reg = Some(arg),
            x if x == 's' as i32 => opt.remove_overlaps = true,
            x if x == 'X' as i32 => has_index_file = true,
            x if x == '@' as i32 => match parse_int_value(&arg) {
                Some(n) => nthreads = Some(n),
                None => {
                    eprintln!("Invalid threads value.");
                    return usage_exit(false, 1);
                }
            },
            code::INPUT_FMT_OPTION => match fmt_option(&arg) {
                Ok(Some(r)) => reference = Some(r),
                Ok(None) => {}
                Err(()) => return usage_exit(false, 1),
            },
            code::REFERENCE => reference = Some(arg),
            code::WRITE_INDEX => {}
            code::VERBOSITY => {
                if parse_int_value(&arg).is_none() {
                    eprintln!("Invalid verbosity value.");
                    return usage_exit(false, 1);
                }
            }
            _ => return usage_exit(false, 1),
        }
    }

    let positional = parsed.positional;
    if positional.is_empty() && file_list.is_none() {
        return usage_exit(true, 0);
    }
    // (argv, argc - optind) as samtools sees them after option parsing.
    let argv: Vec<String> = if let Some(list) = &file_list {
        if has_index_file {
            err("The -f option cannot be combined with -X");
            return Ok(1);
        }
        match input::read_file_list(list) {
            Ok(v) => v,
            Err(m) => {
                eprintln!("{m}");
                return Ok(1);
            }
        }
    } else {
        positional
    };
    let total = argv.len();
    let nfiles = if has_index_file { total / 2 } else { total };
    let needs_names = opt.remove_overlaps;
    let opts = OpenOpts {
        reference: reference.map(Into::into),
        // -@ N: N inflate threads per file, as samtools; without -@, samx's default budget
        // (samx_core::threads) shared between the files.
        threads: nthreads.map_or_else(
            || samx_core::threads::default_extra() / nfiles.max(1),
            |n| n.max(0) as usize,
        ),
        minimal_cram: !(opt.remove_overlaps || opt.min_qual != 0 || opt.min_len != 0),
        need: input::Need {
            qual: opt.min_qual != 0,
            qname: needs_names,
        },
        cram_qual_ff: false,
        hts_pool: nthreads.is_some_and(|n| n > 0),
    };
    let mut inputs = Vec::with_capacity(nfiles);
    for i in 0..nfiles {
        let fname = &argv[i];
        let index = if has_index_file && opt.reg.is_some() {
            Some(argv[i + nfiles].as_str())
        } else {
            None
        };
        match Input::open(fname, index, opt.reg.as_deref(), &opts) {
            Ok(inp) => inputs.push(inp),
            Err(OpenError::Open(m)) => {
                err(format!("Cannot open input file \"{fname}\": {m}"));
                return Ok(1);
            }
            Err(OpenError::Index(_)) => {
                err(format!("cannot load index for \"{fname}\""));
                return Ok(1);
            }
            Err(OpenError::Region) => {
                err(format!(
                    "cannot parse region \"{}\"",
                    opt.reg.as_deref().unwrap_or("")
                ));
                return Ok(1);
            }
        }
    }
    let names = &argv[total - nfiles..];
    let result = match &out_file {
        Some((_, f)) => fastdepth_core(
            &opt,
            names,
            &mut inputs,
            io::BufWriter::with_capacity(1 << 16, f),
        ),
        None => {
            let stdout = io::stdout();
            fastdepth_core(
                &opt,
                names,
                &mut inputs,
                io::BufWriter::with_capacity(1 << 16, stdout.lock()),
            )
        }
    };
    Ok(if result.is_ok() { 0 } else { 1 })
}
