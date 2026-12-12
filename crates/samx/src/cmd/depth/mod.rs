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
#[cfg(test)]
mod old_engine;

use std::collections::HashMap;
use std::io::{self, Write};

use anyhow::Result;

use crate::cmd::htsopts;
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
/// before it would apply the option).
pub(crate) fn fmt_option(arg: &str) -> Result<FmtOpt, ()> {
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
        "reference" => return Ok(FmtOpt::Reference(val.to_string())),
        "filter" => return Ok(FmtOpt::Filter(val.to_string())),
        "fast" | "normal" | "small" | "archive" | "version" | "name_prefix" | "fastq_aux"
        | "fastq_barcode" | "fastq_rnum" | "fastq_casava" | "fastq_name2" | "fastq_umi"
        | "fastq_umi_regex" | "cache_size" | "block_size" => true,
        _ => {
            eprintln!("[E::hts_opt_add] Unknown option '{name}'");
            false
        }
    };
    if ok { Ok(FmtOpt::Other) } else { Err(()) }
}

/// An `--input-fmt-option` [`fmt_option`] accepted.
pub(crate) enum FmtOpt {
    /// `reference=FILE`
    Reference(String),
    /// `filter=EXPR` (the last one wins)
    Filter(String),
    Other,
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

/// Two decimal digits per entry.
const DIGITS2: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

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
}

/// The counts of one input file: a ring of depth changes (a difference array) and the running
/// depth read off it as rows print. samtools keeps a count per base (`incr_hist_qual` adds one
/// per aligned base); here a run of bases costs two updates.
#[derive(Clone, Default)]
struct FileHist {
    /// Depth changes by position, in a ring of `DepthHist::size` slots.
    diff: Vec<i32>,
    /// The next position to read into `run`, and the depth at `next - 1`.
    next: i64,
    run: i32,
    /// Slots from `next` (or the last record's start) up to `clean` hold changes; others are
    /// stale. `i64::MIN` before the first record on a reference.
    clean: i64,
}

impl FileHist {
    /// The depth at `i` (`next <= i < clean`).
    #[inline]
    fn depth_at(&mut self, i: i64, mask: usize) -> i32 {
        while self.next <= i {
            self.run = self.run.wrapping_add(self.diff[slot(self.next, mask)]);
            self.next += 1;
        }
        self.run
    }

    /// Add `w` to the depth of `[a, b)`, cut at `vis` (`clean > vis`).
    #[inline]
    fn range(&mut self, a: i64, b: i64, w: i32, vis: i64, mask: usize) {
        let b = b.min(vis);
        if a < b {
            let d = &mut self.diff;
            d[slot(a, mask)] = d[slot(a, mask)].wrapping_add(w);
            d[slot(b, mask)] = d[slot(b, mask)].wrapping_sub(w);
        }
    }
}

struct DepthHist {
    /// Slots in each `FileHist` ring.
    size: usize,
    files: Vec<FileHist>,
    /// samtools' ring of counts per base, used from the first record its quirks reach (see
    /// [`Depth::needs_per_base`]), and its size, which follows samtools' growth throughout.
    per_base: bool,
    hist: Vec<Vec<i32>>,
    qsize: usize,
    end_pos: Vec<i64>,
    last_output: i64,
    last_ref: i32,
    nfiles: usize,
    ref_name: Vec<u8>,
    ks: KStr,
    /// Rows formatted and not yet written: `rows[..rl]` (`rows` only grows).
    rows: Vec<u8>,
    rl: usize,
    beg: i64,
    end: i64,
    tid: i32,
}

/// `v` in decimal at `buf[at..]`; the end.
#[inline]
fn put_dec(buf: &mut [u8], at: usize, mut v: u64) -> usize {
    let n = v.checked_ilog10().map_or(1, |l| l as usize + 1);
    let mut e = at + n;
    let end = e;
    while v >= 100 {
        let r = (v % 100) as usize * 2;
        v /= 100;
        buf[e - 2..e].copy_from_slice(&DIGITS2[r..r + 2]);
        e -= 2;
    }
    if v >= 10 {
        let r = v as usize * 2;
        buf[e - 2..e].copy_from_slice(&DIGITS2[r..r + 2]);
    } else {
        buf[e - 1] = b'0' + v as u8;
    }
    end
}

impl DepthHist {
    /// Start a row at 1-based `pos` after the line prefix `ks[..cur_l]` (the reference name and a
    /// tab), writing out the rows waiting first if the buffer is full.
    #[inline]
    fn row_start<W: Write>(&mut self, out: &mut W, cur_l: usize, pos: i64) -> io::Result<()> {
        let max = cur_l + 22 + 11 * self.nfiles;
        if self.rl + max > self.rows.len() {
            self.rows_out(out)?;
            if max > self.rows.len() {
                self.rows.resize(max.max(1 << 16), 0);
            }
        }
        let rl = self.rl;
        self.rows[rl..rl + cur_l].copy_from_slice(&self.ks.mem[..cur_l]);
        let mut at = rl + cur_l;
        if pos < 0 {
            self.rows[at] = b'-';
            at += 1;
        }
        self.rl = put_dec(&mut self.rows, at, pos.unsigned_abs());
        Ok(())
    }

    /// A tab and a depth.
    #[inline]
    fn row_depth(&mut self, d: u32) {
        self.rows[self.rl] = b'\t';
        self.rl = put_dec(&mut self.rows, self.rl + 1, u64::from(d));
    }

    #[inline]
    fn row_end(&mut self) {
        self.rows[self.rl] = b'\n';
        self.rl += 1;
    }

    fn rows_out<W: Write>(&mut self, out: &mut W) -> io::Result<()> {
        let rl = std::mem::take(&mut self.rl);
        out.write_all(&self.rows[..rl])
    }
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

impl<'a, W: Write> Depth<'a, W> {
    fn new(opt: &'a Opt, out: W, nfiles: usize, itr: Option<input::Itr>) -> Self {
        Depth {
            opt,
            out,
            dh: DepthHist {
                size: 0,
                files: vec![
                    FileHist {
                        clean: i64::MIN,
                        ..FileHist::default()
                    };
                    nfiles
                ],
                per_base: false,
                hist: vec![Vec::new(); nfiles],
                qsize: 0,
                end_pos: vec![0; nfiles],
                last_output: itr.map_or(0, |t| t.beg),
                last_ref: -99,
                nfiles,
                ref_name: Vec::new(),
                ks: KStr {
                    mem: Vec::with_capacity(256),
                    l: 0,
                },
                rows: Vec::new(),
                rl: 0,
                beg: itr.map_or(-1, |t| t.beg),
                end: itr.map_or(-1, |t| t.end),
                tid: itr.map_or(0, |t| t.tid),
            },
        }
    }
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
            dh.row_start(&mut self.out, cur_l, i + 1)?;
            for _ in 0..dh.nfiles {
                dh.row_depth(0);
            }
            dh.row_end();
            i += 1;
        }
        dh.ks.l = cur_l;
        dh.rows_out(&mut self.out)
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
            dh.row_start(&mut self.out, cur_l, i + 1)?;
            for n in 0..dh.nfiles {
                let d = if i >= dh.end_pos[n] {
                    0
                } else if dh.per_base {
                    dh.hist[n][slot(i, dh.qsize - 1)]
                } else if dh.files[n].clean != i64::MIN {
                    dh.files[n].depth_at(i, hmask)
                } else {
                    0
                };
                dh.row_depth(d as u32);
            }
            dh.row_end();
            i += 1;
        }
        self.dh.ks.l = cur_l;
        self.dh.rows_out(&mut self.out)?;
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
            for fh in &mut self.dh.files {
                fh.clean = i64::MIN;
            }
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

        let p = b.pos;
        // samtools' ring buffer size (`DepthHist::per_base` follows it).
        let q_old = self.dh.qsize;
        let span = (end_pos + 1 - p) as u64;
        while span >= self.dh.qsize as u64 {
            self.dh.qsize = if self.dh.qsize == 0 {
                2048
            } else {
                2 * self.dh.qsize
            };
        }
        if self.dh.per_base {
            if self.dh.qsize != q_old {
                self.grow_per_base(q_old);
            }
        } else if self.needs_per_base(b, file, end_pos) {
            self.switch_to_per_base();
        }
        if self.dh.per_base {
            self.add_per_base(b, overlap_clip, file, end_pos)?;
        } else {
            self.add_diff(b, overlap_clip, file, end_pos)?;
        }

        if self.dh.end >= 0 && end_pos > self.dh.end {
            end_pos = self.dh.end;
        }
        if self.dh.end_pos[file] < end_pos {
            self.dh.end_pos[file] = end_pos;
        }
        Ok(())
    }

    /// Whether samtools' ring buffer could give this record's bases to other positions than
    /// its own: a zero-length match (`incr_hist_qual` then counts to the end of the buffer), or
    /// positions read or written that span the whole buffer (unsorted input, or an unmapped
    /// record with a CIGAR).
    fn needs_per_base(&self, b: &Rec, file: usize, end_pos: i64) -> bool {
        let mut walk = 0i64;
        for &c in &b.cigar {
            let len = i64::from(c >> 4);
            match c & 0xf {
                0 | 7 | 8 if len == 0 => return true,
                0 | 2 | 3 | 7 | 8 => walk += len,
                _ => {}
            }
        }
        let lo = b.pos.min(self.dh.last_output);
        let hi = self.dh.end_pos[file].max(end_pos).max(b.pos + walk);
        hi - lo >= self.dh.qsize as i64
    }

    /// Switch to samtools' ring of counts per base, with the depths still to print.
    fn switch_to_per_base(&mut self) {
        let dh = &mut self.dh;
        let (mask, qmask) = (dh.size.wrapping_sub(1), dh.qsize - 1);
        for n in 0..dh.nfiles {
            let mut h = vec![0i32; dh.qsize];
            let fh = &mut dh.files[n];
            if fh.clean != i64::MIN {
                for y in dh.last_output.max(fh.next)..dh.end_pos[n].min(fh.clean) {
                    h[slot(y, qmask)] = fh.depth_at(y, mask);
                }
            }
            dh.hist[n] = h;
        }
        dh.files = Vec::new();
        dh.per_base = true;
    }

    /// samtools' ring buffer growth (from `old` slots to `qsize`).
    fn grow_per_base(&mut self, old: usize) {
        let dh = &mut self.dh;
        let (old_mask, mask) = (old.wrapping_sub(1), dh.qsize - 1);
        let lo = dh.last_output;
        for n in 0..dh.nfiles {
            let mut nh = vec![0i32; dh.qsize];
            if old > 0 {
                let h = &dh.hist[n];
                for i in lo..lo + old as i64 {
                    nh[slot(i, mask)] = h[slot(i, old_mask)];
                }
            }
            dh.hist[n] = nh;
        }
    }

    /// The record's bases into the ring of changes (see [`FileHist`]).
    fn add_diff(
        &mut self,
        b: &Rec,
        overlap_clip: i64,
        file: usize,
        end_pos: i64,
    ) -> Result<(), Fail> {
        // samtools zeroes the counts this file hasn't reached yet (from its end position) and
        // adds the record's bases; bases it adds past both ends, or before the positions still
        // to print, are never printed, so the changes here stay in `[next, vis)`.
        let file_end = self.dh.end_pos[file];
        let vis = file_end.max(end_pos);
        let p = b.pos;
        let mut mask = self.dh.size.wrapping_sub(1);
        {
            let fh = &mut self.dh.files[file];
            if p >= fh.clean {
                // Every earlier change is behind `p`: the depth there is 0.
                (fh.next, fh.run, fh.clean) = (p, 0, p);
            } else if fh.next < p {
                fh.depth_at(p - 1, mask);
            }
        }
        let new_clean = self.dh.files[file].clean.max(vis + 1);
        // Grow the ring buffer if the live changes don't fit.
        if (new_clean - p) as u64 >= self.dh.size as u64 {
            let old_size = self.dh.size;
            while (new_clean - p) as u64 >= self.dh.size as u64 {
                self.dh.size = if self.dh.size == 0 {
                    2048
                } else {
                    2 * self.dh.size
                };
            }
            let new_mask = self.dh.size - 1;
            for (n, fh) in self.dh.files.iter_mut().enumerate() {
                let mut nd = vec![0i32; self.dh.size];
                let lo = if n == file { p.max(fh.next) } else { fh.next };
                if old_size > 0 && fh.clean != i64::MIN {
                    for i in lo..fh.clean {
                        nd[slot(i, new_mask)] = fh.diff[slot(i, mask)];
                    }
                }
                fh.diff = nd;
            }
            mask = new_mask;
        }
        let skip_del = self.opt.skip_del;
        let min_qual = self.opt.min_qual;
        let fh = &mut self.dh.files[file];
        let mut i = fh.clean;
        while i < new_clean {
            fh.diff[slot(i, mask)] = 0;
            i += 1;
        }
        fh.clean = new_clean;
        let first = fh.next;

        let qual = &b.qual;
        let qat = |k: usize| -> i32 { qual.get(k).map_or(0, |&q| i32::from(q)) };
        let mut i = p;
        let mut spos: usize = 0;
        for &c in &b.cigar {
            let op = c & 0xf;
            let mut oplen = (c >> 4) as i64;
            match op {
                2 | 3 => {
                    if op != 2 || skip_del {
                        i += oplen;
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
                        let w = if spos < b.l_qseq {
                            i32::from(qat(spos) >= min_qual)
                        } else {
                            1
                        };
                        fh.range(i.max(first), i + (oplen - k), w, vis, mask);
                        i += oplen - k;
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
                    if min_qual == 0 {
                        fh.range(i.max(first), i + oplen, 1, vis, mask);
                    } else {
                        // One change per base: each adds its pass (0 or 1) minus the last's.
                        let k0 = (first - i).max(0);
                        let n = oplen.min(vis - i);
                        if n > k0 {
                            let mut prev = 0;
                            for k in k0..n {
                                let v = i32::from(qat(spos + k as usize) >= min_qual);
                                let s = slot(i + k, mask);
                                fh.diff[s] = fh.diff[s].wrapping_add(v - prev);
                                prev = v;
                            }
                            let s = slot(i + n, mask);
                            fh.diff[s] = fh.diff[s].wrapping_sub(prev);
                        }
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
        Ok(())
    }

    /// The record's bases into samtools' ring of counts per base, as `add_depth` adds them.
    fn add_per_base(
        &mut self,
        b: &Rec,
        overlap_clip: i64,
        file: usize,
        end_pos: i64,
    ) -> Result<(), Fail> {
        let size = self.dh.qsize;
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
                        let pass = if spos < b.l_qseq {
                            i32::from(qat(spos) >= min_qual)
                        } else {
                            1
                        };
                        while k < oplen {
                            let s = slot(i, hmask);
                            hist[s] = hist[s].wrapping_add(pass);
                            k += 1;
                            i += 1;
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
        Ok(())
    }
}

/// `incr_hist_qual` from `hist[at]` for `len` counts (wrapping, never past the buffer).
#[inline]
fn incr(hist: &mut [i32], at: usize, len: usize, qual: &[u8], spos: usize, min_qual: i32) {
    let n = hist.len();
    for k in 0..len {
        let q = qual.get(spos + k).map_or(0, |&q| i32::from(q));
        if min_qual == 0 || q >= min_qual {
            let s = (at + k) % n;
            hist[s] = hist[s].wrapping_add(1);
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
    let mut d = Depth::new(opt, out, nfiles, itr);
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
    let mut filter: Option<String> = None;
    let mut nthreads: Option<i32> = None;
    for ev in parsed.events {
        let (c, arg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("depth: {m}");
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
                    let suffix = if samx_core::hts_log::is_os_error(&e) {
                        format!(": {}", htsopts::errno_text(&e))
                    } else {
                        String::new()
                    };
                    err(format!("Could not read file \"{arg}\"{suffix}"));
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
                    match samx_core::io::create_file(&arg) {
                        Ok(f) => out_file = Some((arg, f)),
                        Err(e) => {
                            err(format!(
                                "Cannot open \"{arg}\" for writing.: {}",
                                htsopts::errno_text(&e)
                            ));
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
                Ok(FmtOpt::Reference(r)) => reference = Some(r),
                Ok(FmtOpt::Filter(e)) => filter = Some(e),
                Ok(FmtOpt::Other) => {}
                Err(()) => return usage_exit(false, 1),
            },
            code::REFERENCE => reference = Some(arg),
            code::WRITE_INDEX => {}
            code::VERBOSITY => {
                if let Some(n) = parse_int_value(&arg) {
                    samx_core::hts_log::set_verbosity(n);
                }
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
                eprintln!("{}", htsopts::errno_str(&m));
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
        filter,
        cram_fields: {
            use input::cram_fields::*;
            FLAG | RNAME
                | POS
                | CIGAR
                | if opt.remove_overlaps {
                    QNAME | RNEXT | PNEXT
                } else {
                    0
                }
                | if opt.min_mqual != 0 { MAPQ } else { 0 }
                | if opt.min_len != 0 { SEQ } else { 0 }
                | if opt.min_qual != 0 { QUAL } else { 0 }
        },
    };
    let mut inputs = Vec::with_capacity(nfiles);
    for i in 0..nfiles {
        let fname = &argv[i];
        let index = if has_index_file && opt.reg.is_some() {
            Some(argv[i + nfiles].as_str())
        } else {
            None
        };
        if htsopts::garbage_text_input(fname) {
            return Ok(1);
        }
        match Input::open(fname, index, opt.reg.as_deref(), &opts) {
            Ok(inp) => inputs.push(inp),
            // htslib opens an empty file but finds no header; depth says nothing.
            Err(OpenError::Open(m)) if m == "empty file" => return Ok(1),
            Err(OpenError::Open(m)) => {
                err(format!(
                    "Cannot open input file \"{fname}\": {}",
                    htsopts::open_errno_str(fname, &m)
                ));
                return Ok(1);
            }
            Err(OpenError::Index(_)) => {
                samx_core::hts_log::idx_failure(fname, index);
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

#[cfg(test)]
mod tests {
    use super::input::Itr;
    use super::old_engine::OldDepth;
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn n(&mut self, n: u64) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 33) % n.max(1)
        }
    }

    /// One random record on `tid` at `pos`.
    fn record(r: &mut Rng, tid: i32, pos: i64, nref: i32, wild: bool) -> Rec {
        let unmapped = wild && r.n(25) == 0;
        let mut cigar = Vec::new();
        for _ in 0..1 + r.n(6) {
            let op = [0, 0, 0, 1, 2, 2, 3, 4, 5, 6, 7, 8][r.n(12) as usize];
            // Now and then a long one, to grow the ring buffer, or an empty one.
            let len = match r.n(40) {
                0 => 1500 + r.n(3000),
                1 | 2 if wild => 0,
                _ => 1 + r.n(30),
            };
            cigar.push((len as u32) << 4 | op);
        }
        let mut b = Rec {
            tid,
            pos,
            flag: [0u16, 1, 1, 1 | 8, 16][r.n(5) as usize] | if unmapped { 4 } else { 0 },
            mapq: 60,
            mtid: if r.n(8) == 0 { (tid + 1) % nref } else { tid },
            mpos: if r.n(10) == 0 {
                -1
            } else {
                pos + r.n(200) as i64 - 50
            },
            l_qseq: 0,
            cigar,
            qual: Vec::new(),
            qname: format!("q{}", r.n(12)).into_bytes(),
        };
        let ql = b.qlen().max(0) as usize;
        b.l_qseq = if r.n(10) == 0 { 0 } else { ql };
        // QUAL as the input gives it: sometimes `*` (0xFF), sometimes short.
        let nq = if r.n(15) == 0 { ql / 2 } else { b.l_qseq };
        b.qual = (0..nq)
            .map(|_| if r.n(20) == 0 { 0xff } else { r.n(41) as u8 })
            .collect();
        b
    }

    /// `fastdepth_core`'s merge of the inputs (overlap clipping included) over `add`.
    fn drive(
        opt: &Opt,
        refs: &[RefSeq],
        files: &[Vec<Rec>],
        mut add: impl FnMut(&[RefSeq], Option<&Rec>, i64, usize) -> Result<(), Fail>,
    ) -> Result<(), Fail> {
        let nfiles = files.len();
        let mut at = vec![0usize; nfiles];
        let mut overlaps: Option<Vec<HashMap<Vec<u8>, i64>>> =
            opt.remove_overlaps.then(|| vec![HashMap::new(); nfiles]);
        loop {
            let mut best: Option<usize> = None;
            for (i, f) in files.iter().enumerate() {
                let Some(b) = f.get(at[i]) else { continue };
                match best {
                    None => best = Some(i),
                    Some(j) => {
                        let c = &files[j][at[j]];
                        if c.tid > b.tid || (c.tid == b.tid && c.pos > b.pos) {
                            best = Some(i);
                        }
                    }
                }
            }
            let Some(i) = best else { break };
            let b = &files[i][at[i]];
            at[i] += 1;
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
            add(refs, Some(b), clip, i)?;
        }
        add(refs, None, 0, 0)
    }

    #[test]
    fn engine_matches_the_per_base_engine() {
        let mut r = Rng(17);
        for case in 0..6000 {
            let nref = 1 + r.n(3) as i32;
            let refs: Vec<RefSeq> = (0..nref)
                .map(|t| RefSeq {
                    name: format!("c{t}").into_bytes(),
                    len: 50 + r.n(400) as i64,
                })
                .collect();
            let itr = (r.n(3) == 0).then(|| {
                let tid = r.n(nref as u64) as i32;
                let beg = r.n(200) as i64;
                Itr {
                    tid,
                    beg,
                    end: beg + 1 + r.n(300) as i64,
                }
            });
            let mut bed = None;
            if r.n(6) == 0 {
                let mut b = Bed::default();
                for _ in 0..1 + r.n(3) {
                    let s = r.n(300);
                    b.add(
                        format!("c{}", r.n(nref as u64)).as_bytes(),
                        s,
                        s + 1 + r.n(80),
                    );
                }
                b.finish();
                bed = Some(b);
            }
            let opt = Opt {
                header: false,
                flag: 0,
                incl_flag: 0,
                require_flag: 0,
                min_qual: [0, 0, 0, 20, -1][r.n(5) as usize],
                min_mqual: 0,
                min_len: 0,
                skip_del: r.n(2) == 0,
                all_pos: r.n(3) as u32,
                remove_overlaps: r.n(3) == 0,
                reg: itr.map(|_| "r".to_string()),
                bed,
            };
            let nfiles = 1 + r.n(3) as usize;
            // Inputs that put samtools' ring of counts per base to use, in a quarter of cases.
            let wild = r.n(4) == 0;
            let files: Vec<Vec<Rec>> = (0..nfiles)
                .map(|_| {
                    let mut recs = Vec::new();
                    for _ in 0..r.n(40) {
                        let tid = r.n(nref as u64) as i32;
                        let pos = r.n(refs[tid as usize].len as u64 + 20) as i64;
                        recs.push(record(&mut r, tid, pos, nref, wild));
                    }
                    recs.sort_by_key(|b| (b.tid, b.pos));
                    // Unsorted neighbours now and then (samtools only notices some).
                    for k in 1..recs.len() {
                        if wild && r.n(25) == 0 {
                            recs.swap(k - 1, k);
                        }
                    }
                    if let Some(t) = itr {
                        recs.retain(|b| b.tid == t.tid && b.pos < t.end && b.endpos() > t.beg);
                    }
                    recs
                })
                .collect();
            let mut new = Depth::new(&opt, Vec::new(), nfiles, itr);
            let rn = drive(&opt, &refs, &files, |h, b, c, f| new.add(h, b, c, f)).is_ok();
            let mut old = OldDepth::new(&opt, Vec::new(), nfiles, itr);
            let ro = drive(&opt, &refs, &files, |h, b, c, f| old.push(h, b, c, f)).is_ok();
            let (a, b) = (new.out, old.into_out());
            assert_eq!(rn, ro, "case {case}");
            assert!(
                a == b,
                "case {case}: outputs differ\nnew:\n{}\nold:\n{}",
                String::from_utf8_lossy(&a),
                String::from_utf8_lossy(&b)
            );
        }
    }

    #[test]
    fn put_dec_writes_decimal() {
        let mut buf = [b'x'; 24];
        for v in [0u64, 9, 10, 99, 100, 101, 999, 1000, 12345, u64::MAX] {
            let end = put_dec(&mut buf, 2, v);
            assert_eq!(&buf[2..end], v.to_string().as_bytes());
            assert_eq!(buf[..2], *b"xx");
        }
    }
}
