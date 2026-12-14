//! `samx phase`: samtools 1.25 `phase.c` (`main_phase`).
//!
//! Heterozygous sites are called from the pileup with htslib's error model; reads (fragments,
//! keyed by a 64-bit X31 hash of the read name, so mates share one) collect their alleles at
//! those sites; a phase set ends where no read reaches over from the previous site, and is
//! phased by dynamic programming over `-k`-site local haplotypes. Output: the CC/PS/FL/M/EV text
//! report, and with `-b` the reads split into `PREFIX.0`, `PREFIX.1` and `PREFIX.chimera`.
//!
//! Ported step by step because the output depends on samtools' internals:
//! - the fragment table is htslib's khash ([`khash`]): counting, phasing and the EV listing walk
//!   it in bucket order, and EV lines are sorted with `ks_introsort` (not stable);
//! - glibc `drand48` (unseeded) picks the output file for unphased reads and the per-block
//!   swap of files 0 and 1, and the same generator downsamples piles over 255 bases in
//!   `errmod_cal` ([`super::targetcut::errmod`]);
//! - reads are buffered as the pileup reads them and written once a block ends; reads still
//!   buffered when the input ends after a block with no sites are dropped, as in samtools.
//!
//! Input is decoded on its own thread; BAM/CRAM output compresses on worker threads.

pub mod fuzzing;
mod khash;

use std::collections::{HashMap, HashSet, VecDeque};
use std::io::{self, BufWriter, Read, Write};

use anyhow::Result;
use khash::{KhMap, Put};
use samx_core::header::Header;
use samx_core::pileup::bam::SEQ_NT16_INT;
use samx_core::pileup::input::{Input, InputOpts, OpenError};
use samx_core::pileup::{Bam, Plp};
use samx_core::sort::{OutKind, RecordWriter, errno_text};

use super::collate::ksort::introsort;
use super::htsopts::{self, Ev, Global, code};
use super::targetcut::errmod::{Drand48, ErrMod, c_int};
use super::targetcut::{SKIP_FLAGS, global_help, plp_auto32, report_plp_error, tid2name};

const MAX_VARS: usize = 256;
const FLIP_PENALTY: i32 = 2;
const FLIP_THRES: i32 = 4;
const MASK_THRES: i32 = 3;

const FLAG_FIX_CHIMERA: i32 = 0x1;
const FLAG_LIST_EXCL: i32 = 0x4;
const FLAG_DROP_AMBI: i32 = 0x8;

const NO_PG: u32 = 1;
const SHORT: &str = "Q:eFq:k:b:l:D:A";

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 0, 0, 0, '-')` plus phase's own long options.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, code::REFERENCE),
    ("threads", true, '?' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("min-BQ", true, 'Q' as u32),
    ("min-bq", true, 'Q' as u32),
    ("no-PG", false, NO_PG),
];

/// `frag_t`
#[derive(Clone, Copy)]
struct Frag {
    seq: [i8; MAX_VARS],
    vpos: i32,
    beg: i32,
    end: i32,
    vlen: u16,
    single: bool,
    flip: bool,
    phase: u8,
    phased: bool,
    ambig: bool,
    in_: u16,
    out: u16,
}

impl Default for Frag {
    fn default() -> Self {
        Frag {
            seq: [0; MAX_VARS],
            vpos: 0,
            beg: 0,
            end: 0,
            vlen: 0,
            single: false,
            flip: false,
            phase: 0,
            phased: false,
            ambig: false,
            in_: 0,
            out: 0,
        }
    }
}

/// phase.c's `X31_hash_string`: 64-bit, characters as signed `char` (x86).
fn x31_hash64(s: &[u8]) -> u64 {
    let Some(&first) = s.first() else {
        return 0;
    };
    let mut h = first as i8 as i64 as u64;
    if h != 0 {
        for &c in &s[1..] {
            h = (h << 5).wrapping_sub(h).wrapping_add(c as i8 as i64 as u64);
        }
    }
    h
}

fn print_error(msg: &str) {
    let _ = io::stdout().flush();
    eprintln!("samtools phase: {msg}");
}

fn usage() -> Result<u8> {
    let _ = io::stdout().flush();
    eprint!(
        "\nUsage:   samtools phase [options] <in.bam>\n\n\
Options: -k INT    block length [13]\n\
\x20        -b STR    prefix of BAMs to output [null]\n\
\x20        -q INT    min het phred-LOD [37]\n\
\x20        -Q, --min-BQ INT\n\
\x20                  min base quality in het calling [13]\n\
\x20        -D INT    max read depth [256]\n\
\x20        -F        do not attempt to fix chimeras\n\
\x20        -A        drop reads with ambiguous phase\n\
\x20        --no-PG   do not add a PG line\n\n"
    );
    eprint!("{}", global_help("-....--."));
    Ok(1)
}

/// One `-b` output file.
struct OutFile {
    name: String,
    w: RecordWriter,
}

struct State {
    flag: i32,
    k: i32,
    vpos_shift: i32,
    hash: KhMap<Frag>,
    /// `cns[i]`: `pos<<32 | gl2cns` of the block's i-th site.
    cns: Vec<u64>,
    rng: Drand48,
    /// Reads read so far and not yet written (`g->b`), with `-b` only.
    buf: VecDeque<Bam>,
    /// Recycled `Bam` buffers from `buf` (`dump_aln`), avoiding heap allocations per kept read.
    spare: Vec<Bam>,
    outs: Option<Vec<OutFile>>,
    header: Header,
    text: Vec<u8>,
    /// Scratch for the written form of long-CIGAR records.
    rec: Vec<u8>,
}

/// Why the run stops early (the messages are printed where it happens).
struct Fail;

pub fn run(args: &[String]) -> Result<u8> {
    run_to(
        args,
        &mut io::stdout().lock(),
        samx_core::threads::default_extra(),
    )
}

/// `run` writing the text output to `out`, with `threads` extra threads (0 for the fuzz target).
pub(crate) fn run_to(args: &[String], out: &mut dyn Write, threads: usize) -> Result<u8> {
    let parsed = htsopts::getopt(args, SHORT, LONG);
    let mut flag = FLAG_FIX_CHIMERA;
    let (mut min_var_lod, mut k, mut min_baseq, mut max_depth) = (37i32, 13i32, 13i32, 256i32);
    let mut no_pg = false;
    let mut pre: Option<String> = None;
    let mut fn_list: Option<String> = None;
    let mut ga = Global::default();
    let mut bad = false;
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("phase: {m}");
                bad = true;
                break;
            }
        };
        if c == NO_PG {
            no_pg = true;
            continue;
        }
        match char::from_u32(c).unwrap_or('\0') {
            'D' => max_depth = htsopts::atoi(&v),
            'q' => min_var_lod = htsopts::atoi(&v),
            'Q' => min_baseq = htsopts::atoi(&v),
            'k' => k = htsopts::atoi(&v),
            'F' => flag &= !FLAG_FIX_CHIMERA,
            'e' => flag |= FLAG_LIST_EXCL,
            'A' => flag |= FLAG_DROP_AMBI,
            'b' => pre = Some(v),
            'l' => fn_list = Some(v),
            '?' => {
                bad = true;
                break;
            }
            _ => {
                if !ga.apply(c, &v) {
                    bad = true;
                    break;
                }
            }
        }
    }
    if bad || parsed.positional.is_empty() {
        return usage();
    }
    let path = parsed.positional[0].clone();
    let opts = InputOpts {
        reference: ga.input_reference(),
        threads,
        // htslib decodes MD/NM from CRAM unless `decode_md=0`; they show in the -b output.
        decode_md: ga.decode_md(),
        shared_reference: false,
        filter: samx_core::pileup::input::input_filter(
            ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        ),
    };
    let mut input = match Input::open(&path, None, false, &opts) {
        Ok(i) => i,
        Err(OpenError::Open(m)) => {
            print_error(&format!("Couldn't open '{path}': {m}"));
            return Ok(1);
        }
        Err(_) => {
            let _ = io::stdout().flush();
            eprintln!("[main_phase] Failed to read header for '{path}'");
            return Ok(1);
        }
    };
    input.stream_all();
    let header = input.header.clone();
    let set = match &fn_list {
        Some(f) => match loadpos(f, &header) {
            Some(s) => Some(s),
            None => return Ok(1),
        },
        None => {
            flag &= !FLAG_LIST_EXCL;
            None
        }
    };
    let mut st = State {
        flag,
        k,
        vpos_shift: 0,
        hash: KhMap::new(),
        cns: Vec::new(),
        rng: Drand48::new(),
        buf: VecDeque::new(),
        spare: Vec::new(),
        outs: None,
        header: header.clone(),
        text: Vec::with_capacity(1 << 16),
        rec: Vec::new(),
    };
    if let Some(pre) = &pre {
        match start_outputs(pre, &ga, &header, no_pg, &path, threads > 0) {
            Ok(o) => st.outs = Some(o),
            Err(Fail) => return Ok(1),
        }
    }
    let code = main_loop(
        &mut st,
        &mut input,
        out,
        &path,
        set.as_ref(),
        max_depth,
        min_baseq,
        min_var_lod,
    );
    let mut status = code;
    if let Some(outs) = st.outs.take() {
        for o in outs {
            if o.w.finish().is_err() {
                let _ = io::stdout().flush();
                eprintln!("[main_phase] error on closing '{}'", o.name);
                status = 1;
            }
        }
    }
    Ok(status)
}

/// `start_output` for the three files.
fn start_outputs(
    pre: &str,
    ga: &Global,
    header: &Header,
    no_pg: bool,
    path: &str,
    threaded: bool,
) -> Result<Vec<OutFile>, Fail> {
    let (kind, level) = match ga.out_kind("b", None) {
        Ok(k) => k,
        Err(m) => {
            print_error(m);
            return Err(Fail);
        }
    };
    let ext = match kind {
        OutKind::Bam => "bam",
        OutKind::Cram => "cram",
        OutKind::Sam | OutKind::SamGz => "sam",
        // htslib's `hts_format_file_extension`.
        OutKind::Fastx(samx_core::fastq::Kind::Fastq, _) => "fq",
        OutKind::Fastx(samx_core::fastq::Kind::Fasta, _) => "fa",
    };
    let cram = if kind == OutKind::Cram {
        Some(ga.cram_options(None).ok_or(Fail)?)
    } else {
        None
    };
    let threads = if threaded { ga.io_threads(kind).1 } else { 0 };
    let mut hdr = header.clone();
    let sam_text = input_is_sam_text(path);
    let mut outs = Vec::with_capacity(3);
    for middle in ["0", "1", "chimera"] {
        let name = format!("{pre}.{middle}.{ext}");
        let f = match samx_core::io::create_file(&name) {
            Ok(f) => f,
            Err(e) => {
                samx_core::hts_log::create_failed(&name, &e);
                print_error(&format!(
                    "Failed to open output file '{name}': {}",
                    errno_text(&e)
                ));
                return Err(Fail);
            }
        };
        let out: samx_core::io::Output = Box::new(BufWriter::with_capacity(1 << 16, f));
        let mut w = RecordWriter::open(out, kind, level, threads, cram.as_ref(), &name);
        w.set_pool(false);
        if middle == "0" {
            if !no_pg && hdr.add_pg(&samx_core::pg::command_line()).is_err() {
                print_error("failed to add PG line to header");
                return Err(Fail);
            }
            if (!no_pg || sam_text) && htsopts::hd_to_top(&mut hdr).is_err() {
                print_error("failed to add PG line to header");
                return Err(Fail);
            }
        }
        if let Err(e) = w.write_header(&hdr) {
            print_error(&format!(
                "Failed to write header for '{name}': {}",
                errno_text(&e)
            ));
            return Err(Fail);
        }
        outs.push(OutFile { name, w });
    }
    Ok(outs)
}

/// Whether htslib reads `path`'s header as SAM text (then it is parsed, and a duplicated header
/// is written from its records with `@HD` first).
fn input_is_sam_text(path: &str) -> bool {
    if path == "-" {
        return false;
    }
    let Ok(mut f) = samx_core::io::open_file(path) else {
        return false;
    };
    let mut head = [0u8; 4];
    let n = f.read(&mut head).unwrap_or(0);
    if n >= 4 && &head == b"CRAM" {
        return false;
    }
    if n >= 2 && head[..2] == [0x1f, 0x8b] {
        let Ok(f2) = samx_core::io::open_file(path) else {
            return false;
        };
        let mut d = flate2::read::MultiGzDecoder::new(f2);
        let mut m = [0u8; 4];
        return match d.read_exact(&mut m) {
            Ok(()) => &m != b"BAM\x01",
            Err(_) => true,
        };
    }
    true
}

/// Copy `src` into `dst`, reusing `dst`'s `data` and `cigar` allocations when the CIGAR
/// count matches the in-record `n_cigar` (falls back to `clone` for stripped `CG` tags).
fn copy_bam(dst: &mut Bam, src: &Bam) {
    if src.data.len() >= 32
        && usize::from(u16::from_le_bytes([src.data[12], src.data[13]])) == src.cigar.len()
    {
        dst.data.clear();
        dst.data.extend_from_slice(&src.data);
        if dst.parse().is_ok() {
            dst.set_wide(src.pos(), src.mpos(), src.isize());
            return;
        }
    }
    *dst = src.clone();
}

#[allow(clippy::too_many_arguments)]
fn main_loop(
    st: &mut State,
    input: &mut Input,
    stdout: &mut dyn Write,
    path: &str,
    set: Option<&HashSet<u64>>,
    max_depth: i32,
    min_baseq: i32,
    min_var_lod: i32,
) -> u8 {
    let header = st.header.clone();
    let n_targets = header.parsed().reference_sequences().len() as i32;
    let mut em = ErrMod::default();
    if max_depth < 0 {
        // calloc(max_depth, 2) fails.
        print_error("Couldn't start: Cannot allocate memory");
        return 1;
    }
    st.text.extend_from_slice(
        b"CC\n\
CC\tDescriptions:\nCC\n\
CC\t  CC      comments\n\
CC\t  PS      start of a phase set\n\
CC\t  FL      filtered region\n\
CC\t  M[012]  markers; 0 for singletons, 1 for phased and 2 for filtered\n\
CC\t  EV      supporting reads; SAM format\n\
CC\t  //      end of a phase set\nCC\n\
CC\tFormats of PS, FL and M[012] lines (1-based coordinates):\nCC\n\
CC\t  PS  chr  phaseSetStart  phaseSetEnd\n\
CC\t  FL  chr  filterStart    filterEnd\n\
CC\t  M?  chr  PS  pos  allele0  allele1  hetIndex  #supports0  #errors0  #supp1  #err1\n\
CC\nCC\n",
    );
    let mut plp: Plp<()> = Plp::new();
    let mut bases: Vec<u16> = Vec::new();
    let keep = st.outs.is_some();
    let mut lasttid = -1i32;
    let mut last_returned: Option<i32> = None;
    let mut vpos: i32 = 0;
    let mut read_failed = false;
    let r: Result<(), Fail> = (|| {
        loop {
            let buf = &mut st.buf;
            let spare = &mut st.spare;
            let mut read = |b: &mut Bam| -> io::Result<bool> {
                loop {
                    if !input.next(b)? {
                        return Ok(false);
                    }
                    input.check_range(b, n_targets)?;
                    if b.flag() & SKIP_FLAGS != 0 {
                        continue;
                    }
                    if keep {
                        let mut dst = spare.pop().unwrap_or_default();
                        copy_bam(&mut dst, b);
                        buf.push_back(dst);
                    }
                    return Ok(true);
                }
            };
            let (tid, pos) = match plp_auto32(&mut plp, &mut read) {
                Ok(Some(p)) => p,
                Ok(None) => break,
                Err(e) => {
                    report_plp_error(&e);
                    read_failed = true;
                    break;
                }
            };
            last_returned = Some(tid);
            if tid < 0 {
                break;
            }
            if tid != lasttid {
                st.vpos_shift = 0;
                if lasttid >= 0 {
                    st.phase(tid2name(&header, lasttid), vpos)?;
                    st.update_vpos(0x7fff_ffff);
                }
                lasttid = tid;
                vpos = 0;
            }
            let in_set = set.is_some_and(|s| s.contains(&((tid as u64) << 32 | pos as u64)));
            let entries = plp.entries();
            if entries.len() as i64 > i64::from(max_depth) {
                continue;
            }
            bases.clear();
            for p in entries {
                let b = plp.bam(p.node);
                if p.is_del || p.is_refskip || p.qpos as usize >= b.l_qseq() {
                    continue;
                }
                let qpos = p.qpos as usize;
                let base_q = i32::from(b.qual()[qpos]);
                if base_q < min_baseq {
                    continue;
                }
                let base = SEQ_NT16_INT[b.seqi(qpos) as usize];
                if base > 3 {
                    continue;
                }
                let q = base_q.min(i32::from(b.mapq())).clamp(4, 63);
                bases.push((q << 5 | i32::from(b.is_rev()) << 4 | i32::from(base)) as u16);
            }
            if bases.is_empty() {
                continue;
            }
            let q = em.cal(&mut bases, &mut st.rng);
            let c = gl2cns(&q);
            if set.is_some() && st.flag & FLAG_LIST_EXCL != 0 && !in_set {
                continue;
            }
            if !in_set && (c & 0xffff) >> 2 < min_var_lod {
                continue;
            }
            let vp = vpos as usize;
            if st.cns.len() <= vp {
                st.cns.resize(vp + 1, 0);
            }
            let cv = (pos as u32 as u64) << 32 | c as i64 as u64;
            st.cns[vp] = cv;
            let mut dophase = true;
            for p in entries {
                if p.is_del || p.is_refskip {
                    continue;
                }
                let b = plp.bam(p.node);
                if b.mapq() == 0 {
                    continue;
                }
                let base = u64::from(SEQ_NT16_INT[b.seqi(p.qpos as usize) as usize]);
                let a: i8 = if base == cv & 3 {
                    1
                } else if base == cv >> 16 & 3 {
                    2
                } else {
                    0
                };
                let key = x31_hash64(b.qname());
                let (kb, put) = st.hash.put(key);
                let f = st.hash.val_mut(kb);
                if put == Put::Present {
                    if vpos - f.vpos + 1 < MAX_VARS as i32 {
                        f.vlen = (vpos - f.vpos + 1) as u16;
                        f.seq[f.vlen as usize - 1] = a;
                        f.end = b.endpos() as i32;
                    }
                    dophase = false;
                } else {
                    f.seq = [0; MAX_VARS];
                    f.beg = b.pos() as i32;
                    f.end = b.endpos() as i32;
                    f.vpos = vpos;
                    f.vlen = 1;
                    f.seq[0] = a;
                    f.single = false;
                    f.phased = false;
                    f.flip = false;
                    f.ambig = false;
                }
            }
            if dophase {
                st.phase(tid2name(&header, tid), vpos)?;
                st.update_vpos(vpos);
                st.cns[0] = st.cns[vp];
                vpos = 0;
            }
            vpos += 1;
            if st.text.len() >= 1 << 16 {
                let _ = stdout.write_all(&st.text);
                st.text.clear();
            }
        }
        if let Some(t) = last_returned
            && t >= 0
        {
            st.phase(tid2name(&header, t), vpos)?;
        }
        Ok(())
    })();
    let _ = stdout.write_all(&st.text);
    st.text.clear();
    let _ = stdout.flush();
    if r.is_err() {
        return 1;
    }
    if read_failed {
        print_error(&format!("error reading from '{path}'"));
        return 1;
    }
    0
}

/// `gl2cns`: `1<<18 | allele1<<16 | allele0 | LOD<<2` for a heterozygous call, else 0.
fn gl2cns(q: &[f32; 16]) -> i32 {
    let (mut min, mut min2) = (1e30f32, 1e30f32);
    let mut min_ij: i32 = -1;
    for i in 0..4usize {
        for j in i..4usize {
            let v = q[i << 2 | j];
            if v < min {
                min_ij = (i << 2 | j) as i32;
                min2 = min;
                min = v;
            } else if v < min2 {
                min2 = v;
            }
        }
    }
    if (min_ij >> 2 & 3) == (min_ij & 3) {
        0
    } else {
        1 << 18
            | (min_ij >> 2 & 3) << 16
            | (min_ij & 3)
            | c_int(f64::from(min2 - min) + 0.499).wrapping_shl(2)
    }
}

/// `count1`: add the local haplotypes a fragment's `l` alleles allow (0 = either) to `cnt`.
fn count1(l: usize, seq: &[u8], cnt: &mut [i32]) {
    if seq[l - 1] == 0 {
        return;
    }
    let mut base = 0usize;
    let mut amask = 0usize;
    let mut n_ambi = 0;
    for (i, &s) in seq[..l].iter().enumerate() {
        let bit = 1usize << (l - 1 - i);
        if s == 0 {
            amask |= bit;
            n_ambi += 1;
        } else if s == 2 {
            base |= bit;
        }
    }
    if l - n_ambi <= 1 {
        return;
    }
    // Every assignment of the ambiguous alleles: the submasks of `amask`.
    let mut s = 0usize;
    loop {
        cnt[base | s] += 1;
        s = s.wrapping_sub(amask) & amask;
        if s == 0 {
            break;
        }
    }
}

impl State {
    fn out(&mut self, s: &[u8]) {
        self.text.extend_from_slice(s);
    }

    /// `clean_seqs`: trim unknown alleles off both ends of each fragment before `vpos`, drop
    /// empty ones. True if some fragment starts at or after `vpos`.
    fn clean_seqs(&mut self, vpos: i32) -> bool {
        let mut ret = false;
        for k in 0..self.hash.end() {
            if !self.hash.exists(k) {
                continue;
            }
            let f = self.hash.val_mut(k);
            if f.vpos >= vpos {
                ret = true;
                continue;
            }
            let vlen = f.vlen as usize;
            let beg = f.seq[..vlen].iter().position(|&s| s != 0).unwrap_or(vlen);
            let end = f.seq[..vlen]
                .iter()
                .rposition(|&s| s != 0)
                .map_or(0, |i| i + 1);
            if end <= beg {
                self.hash.del(k);
            } else {
                if beg != 0 {
                    f.seq.copy_within(beg..end, 0);
                }
                f.vpos += beg as i32;
                f.vlen = (end - beg) as u16;
                f.single = f.vlen == 1;
            }
        }
        ret
    }

    /// `update_vpos`: drop fragments before `vpos`, shift the rest.
    fn update_vpos(&mut self, vpos: i32) {
        for k in 0..self.hash.end() {
            if !self.hash.exists(k) {
                continue;
            }
            let f = self.hash.val_mut(k);
            if f.vpos < vpos {
                self.hash.del(k);
            } else {
                f.vpos -= vpos;
            }
        }
    }

    /// `count_all`: local haplotype counts, `cnt[i * 2^l + z]`.
    fn count_all(&mut self, l: usize, vpos: usize) -> Result<Vec<i32>, Fail> {
        let cnt_sz = 1usize << l;
        let Some(total) = cnt_sz.checked_mul(vpos).filter(|&t| t <= 1 << 36) else {
            print_error("Couldn't allocate memory for counts: Cannot allocate memory");
            return Err(Fail);
        };
        let mut cnt = vec![0i32; total];
        let mut seq = vec![0u8; l];
        for k in 0..self.hash.end() {
            if !self.hash.exists(k) {
                continue;
            }
            let f = self.hash.val_mut(k);
            if f.vpos as i64 >= vpos as i64 || f.single {
                continue;
            }
            if f.vlen == 1 {
                f.single = true;
                continue;
            }
            let fv = f.vpos as usize;
            for j in 1..f.vlen as usize {
                for (i, s) in seq.iter_mut().enumerate() {
                    let back = l - 1 - i;
                    *s = if j < back { 0 } else { f.seq[j - back] as u8 };
                }
                let row = (fv + j) * cnt_sz;
                count1(l, &seq, &mut cnt[row..row + cnt_sz]);
            }
        }
        Ok(cnt)
    }

    /// `fragphase`: each fragment's phase against `path`, chimera flipping with `flip`; returns
    /// the per-site support counts (four 16-bit fields).
    fn fragphase(&mut self, vpos: usize, path: &[i8], flip: bool) -> Vec<u64> {
        let mut pcnt = vec![0u64; vpos];
        let mut left: Vec<u32> = Vec::new();
        let mut rght: Vec<u32> = Vec::new();
        for k in 0..self.hash.end() {
            if !self.hash.exists(k) {
                continue;
            }
            let f = self.hash.val_mut(k);
            if f.vpos as i64 >= vpos as i64 {
                continue;
            }
            let fv = f.vpos as usize;
            let vlen = f.vlen as usize;
            let mut c = [0i32; 2];
            for i in 0..vlen {
                if f.seq[i] == 0 {
                    continue;
                }
                c[usize::from(i32::from(f.seq[i]) != i32::from(path[fv + i]) + 1)] += 1;
            }
            f.phase = if c[0] > c[1] { 0 } else { 1 };
            let ph = usize::from(f.phase);
            f.in_ = c[ph] as u16;
            f.out = c[1 - ph] as u16;
            f.phased = f.in_ != f.out;
            f.ambig = f.in_ != 0 && f.out != 0 && f.out < 3 && f.in_ <= f.out + 1;
            f.flip = false;
            if flip && c[0] >= 3 && c[1] >= 3 {
                if left.len() < vlen {
                    left.resize(vlen, 0);
                    rght.resize(vlen, 0);
                }
                let allele = |s: i8| -> i32 {
                    if f.phase != 0 {
                        2 - i32::from(s)
                    } else {
                        i32::from(s) - 1
                    }
                };
                let mut sum = [0u32; 2];
                for i in 0..vlen {
                    if f.seq[i] != 0 {
                        sum[usize::from(allele(f.seq[i]) != i32::from(path[fv + i]))] += 1;
                    }
                    left[i] = sum[1] << 16 | sum[0];
                }
                sum = [0, 0];
                for i in (0..vlen).rev() {
                    if f.seq[i] != 0 {
                        sum[usize::from(allele(f.seq[i]) != i32::from(path[fv + i]))] += 1;
                    }
                    rght[i] = sum[1] << 16 | sum[0];
                }
                let (mut m, mut mi, mut md) = (0i32, -1i32, -1i32);
                for i in 0..vlen - 1 {
                    let (l0, l1) = ((left[i] & 0xffff) as i32, (left[i] >> 16 & 0xffff) as i32);
                    let (r0, r1) = (
                        (rght[i + 1] & 0xffff) as i32,
                        (rght[i + 1] >> 16 & 0xffff) as i32,
                    );
                    let a0 = l0 + r1 - r0 * FLIP_PENALTY;
                    let a1 = l1 + r0 - r1 * FLIP_PENALTY;
                    if a0 > a1 {
                        if a0 > m {
                            m = a0;
                            md = 0;
                            mi = i as i32;
                        }
                    } else if a1 > m {
                        m = a1;
                        md = 1;
                        mi = i as i32;
                    }
                }
                if m - c[0] >= FLIP_THRES && m - c[1] >= FLIP_THRES {
                    f.flip = true;
                    let range = if md == 0 {
                        (mi + 1) as usize..vlen
                    } else {
                        0..(mi + 1) as usize
                    };
                    for s in &mut f.seq[range] {
                        *s = match *s {
                            1 => 2,
                            2 => 1,
                            x => x,
                        };
                    }
                }
            }
            if !f.single {
                for i in 0..vlen {
                    if f.seq[i] == 0 {
                        continue;
                    }
                    let a = if f.phase != 0 {
                        2 - i32::from(f.seq[i])
                    } else {
                        i32::from(f.seq[i]) - 1
                    };
                    let inc: u64 = match (a == i32::from(path[fv + i]), f.phase) {
                        (true, 0) => 1,
                        (true, _) => 1 << 32,
                        (false, 0) => 1 << 16,
                        (false, _) => 1 << 48,
                    };
                    pcnt[fv + i] = pcnt[fv + i].wrapping_add(inc);
                }
            }
        }
        pcnt
    }

    /// `phase`: phase and report the block of `vpos` sites before `cns[vpos]`, then write the
    /// reads that end before the next site. Returns the number of sites done.
    fn phase(&mut self, chr: &[u8], vpos: i32) -> Result<i32, Fail> {
        if vpos == 0 {
            return Ok(0);
        }
        let vp = vpos as usize;
        let n_seqs = self.hash.size() as usize;
        let any_later = self.clean_seqs(vpos);
        let pos1 = |x: u64| ((x >> 32) as u32 as i32).wrapping_add(1);
        let min_pos = if any_later {
            (self.cns.get(vp).copied().unwrap_or(0) >> 32) as u32 as i32
        } else {
            0x7fff_ffff
        };
        let cns0 = self.cns[0];
        if vpos == 1 {
            let p = pos1(cns0);
            let mut line = Vec::with_capacity(128);
            line.extend_from_slice(b"PS\t");
            line.extend_from_slice(chr);
            let _ = writeln!(line, "\t{p}\t{p}");
            line.extend_from_slice(b"M0\t");
            line.extend_from_slice(chr);
            let _ = write!(
                line,
                "\t{p}\t{p}\t{}\t{}\t{}\t0\t0\t0\t0\n//\n",
                b"ACGTX"[(cns0 & 3) as usize] as char,
                b"ACGTX"[(cns0 >> 16 & 3) as usize] as char,
                self.vpos_shift.wrapping_add(1)
            );
            self.out(&line);
            for k in 0..self.hash.end() {
                if !self.hash.exists(k) {
                    continue;
                }
                let f = self.hash.val_mut(k);
                if f.vpos != 0 {
                    continue;
                }
                f.flip = false;
                if f.seq[0] == 0 {
                    f.phased = false;
                } else {
                    f.phased = true;
                    f.phase = (f.seq[0] - 1) as u8;
                }
            }
            self.dump_aln(min_pos)?;
            self.vpos_shift += 1;
            return Ok(1);
        }
        let mut line = Vec::with_capacity(256);
        line.extend_from_slice(b"PS\t");
        line.extend_from_slice(chr);
        let _ = writeln!(line, "\t{}\t{}", pos1(cns0), pos1(self.cns[vp - 1]));
        self.out(&line);
        let mut sitemask = vec![0u8; vp];
        let l = self.k;
        if !(1..=30).contains(&l) {
            print_error("Couldn't allocate memory for counts: Cannot allocate memory");
            return Err(Fail);
        }
        let l = l as usize;
        let cnt = self.count_all(l, vp)?;
        let path = dynaprog(l, vp, &cnt);
        drop(cnt);
        let mut pcnt = self.fragphase(vp, &path, false);
        let mask = genmask(vp, &pcnt);
        let regmask: Vec<u64> = mask
            .iter()
            .map(|&m| {
                let (b, e) = ((m >> 32) as usize, m as u32 as usize);
                for s in &mut sitemask[b..=(m as u32 as i32) as usize] {
                    *s = 1;
                }
                self.cns[b] >> 32 << 32 | self.cns[e] >> 32
            })
            .collect();
        if self.flag & FLAG_FIX_CHIMERA != 0 {
            pcnt = self.fragphase(vp, &path, true);
        }
        for &r in &regmask {
            line.clear();
            line.extend_from_slice(b"FL\t");
            line.extend_from_slice(chr);
            let _ = writeln!(
                line,
                "\t{}\t{}",
                ((r >> 32) as u32 as i32).wrapping_add(1),
                (r as u32 as i32).wrapping_add(1)
            );
            self.out(&line);
        }
        for i in 0..vp {
            let x = pcnt[i];
            let ci = self.cns[i];
            let c = [
                if (ci & 0xffff) >> 2 == 0 { 4 } else { ci & 3 },
                if (ci >> 16 & 0xffff) >> 2 == 0 {
                    4
                } else {
                    ci >> 16 & 3
                },
            ];
            let p = path[i] as u8;
            line.clear();
            let _ = write!(line, "M{}\t", sitemask[i] + 1);
            line.extend_from_slice(chr);
            let _ = writeln!(
                line,
                "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                pos1(cns0),
                pos1(ci),
                b"ACGTX"[c[usize::from(p)] as usize] as char,
                b"ACGTX"[c[usize::from(1u8.wrapping_sub(p))] as usize] as char,
                (i as i32).wrapping_add(self.vpos_shift).wrapping_add(1),
                x & 0xffff,
                x >> 16 & 0xffff,
                x >> 32 & 0xffff,
                x >> 48 & 0xffff
            );
            self.out(&line);
        }
        drop(path);
        let mut seqs: Vec<u32> = Vec::with_capacity(n_seqs);
        for k in 0..self.hash.end() {
            if self.hash.exists(k) {
                let f = self.hash.val(k);
                if f.vpos < vpos && !f.single {
                    seqs.push(k);
                }
            }
        }
        let hash = &self.hash;
        introsort(&mut seqs, &mut |a: &u32, b: &u32| {
            hash.val(*a).vpos < hash.val(*b).vpos
        });
        for &k in &seqs {
            let f = self.hash.val(k);
            line.clear();
            line.extend_from_slice(b"EV\t0\t");
            line.extend_from_slice(chr);
            let _ = write!(
                line,
                "\t{}\t40\t{}M\t*\t0\t0\t",
                f.vpos.wrapping_add(1).wrapping_add(self.vpos_shift),
                f.vlen
            );
            for j in 0..f.vlen as usize {
                let c = self.cns[f.vpos as usize + j] as u32;
                line.push(match f.seq[j] {
                    0 => b'N',
                    1 => b"ACGT"[(c & 3) as usize],
                    _ => b"ACGT"[(c >> 16 & 3) as usize],
                });
            }
            let _ = writeln!(
                line,
                "\t*\tYP:i:{}\tYF:i:{}\tYI:i:{}\tYO:i:{}\tYS:i:{}",
                f.phase,
                u8::from(f.flip),
                f.in_,
                f.out,
                f.beg.wrapping_add(1)
            );
            self.text.extend_from_slice(&line);
        }
        self.out(b"//\n");
        self.vpos_shift = self.vpos_shift.wrapping_add(vpos);
        self.dump_aln(min_pos)?;
        Ok(vpos)
    }

    /// `dump_aln`: write the buffered reads that end by `min_pos`, each to file 0 or 1 by its
    /// fragment's phase (randomly swapped per call), `chimera`, or a random one.
    fn dump_aln(&mut self, min_pos: i32) -> Result<(), Fail> {
        let drop_ambi = self.flag & FLAG_DROP_AMBI != 0;
        let is_flip = self.rng.next_f64() < 0.5;
        let mut done = 0;
        while done < self.buf.len() {
            let b = &mut self.buf[done];
            let key = x31_hash64(b.qname());
            let end = b.endpos() as i32;
            if end > min_pos {
                break;
            }
            let k = self.hash.get(key);
            let mut which: usize;
            if k == self.hash.end() {
                which = 3;
            } else {
                let f = self.hash.val(k);
                if f.ambig {
                    which = if drop_ambi { 2 } else { 3 };
                } else if f.phased && f.flip {
                    which = 2;
                } else if !f.phased {
                    which = 3;
                } else {
                    which = usize::from(f.phase);
                    b.aux_append(b"ZP", b'A', b"Y");
                }
                if which < 2 && is_flip {
                    which = 1 - which;
                }
            }
            if which == 3 {
                which = usize::from(self.rng.next_f64() < 0.5);
            }
            if let Some(outs) = self.outs.as_mut() {
                let o = &mut outs[which];
                let rec = written_form(b, &mut self.rec);
                if let Err(e) = o.w.write_record(&self.header, rec) {
                    print_error(&format!(
                        "error writing to '{}': {}",
                        o.name,
                        errno_text(&e)
                    ));
                    return Err(Fail);
                }
            }
            done += 1;
        }
        for _ in 0..done {
            if let Some(b) = self.buf.pop_front() {
                self.spare.push(b);
            }
        }
        Ok(())
    }
}

/// A record as `bam_write1` writes it: a CIGAR of more than 65535 operations goes to a `CG`
/// tag at the end, with `<l_qseq>S<rlen>N` in its place.
fn written_form<'a>(b: &'a Bam, scratch: &'a mut Vec<u8>) -> &'a [u8] {
    if b.cigar.len() <= 0xffff {
        return &b.data;
    }
    let d = &b.data;
    let l_qname = d[8] as usize;
    let seq_off = 32 + l_qname + 4 * b.cigar.len();
    scratch.clear();
    scratch.extend_from_slice(&d[..32 + l_qname]);
    scratch[12..14].copy_from_slice(&2u16.to_le_bytes());
    let l_qseq = b.l_qseq() as u32;
    scratch.extend_from_slice(&(l_qseq << 4 | 4).to_le_bytes());
    scratch.extend_from_slice(&((b.rlen() as u32) << 4 | 3).to_le_bytes());
    scratch.extend_from_slice(&d[seq_off..]);
    scratch.extend_from_slice(b"CGBI");
    scratch.extend_from_slice(&(b.cigar.len() as u32).to_le_bytes());
    for c in &b.cigar {
        scratch.extend_from_slice(&c.to_le_bytes());
    }
    scratch
}

/// `dynaprog`: the best pair of complementary haplotypes through the block (one bit per site).
fn dynaprog(l: usize, vpos: usize, w: &[i32]) -> Vec<i8> {
    let cnt_sz = 1usize << l;
    let z = 1usize << (l - 1);
    let mask = cnt_sz - 1;
    let mut prev = vec![0i32; z];
    let mut curr = vec![0i32; z];
    let mut b = vec![0u8; vpos * z];
    for i in 0..vpos {
        let wi = &w[i * cnt_sz..(i + 1) * cnt_sz];
        let bi = &mut b[i * z..(i + 1) * z];
        for x in 0..z {
            let xc = !x & mask;
            let (y0, y1) = (x >> 1, xc >> 1);
            let s = wi[x].wrapping_add(wi[xc]);
            let c0 = prev[y0].wrapping_add(s);
            let c1 = prev[y1].wrapping_add(s);
            if c0 > c1 {
                bi[x] = 0;
                curr[x] = c0;
            } else {
                bi[x] = 1;
                curr[x] = c1;
            }
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    let mut h = vec![0i8; vpos];
    let (mut max, mut max_x) = (0i32, 0usize);
    for (x, &v) in prev.iter().enumerate() {
        if v > max {
            max = v;
            max_x = x;
        }
    }
    let mut which = false;
    let mut x = max_x;
    for i in (0..vpos).rev() {
        h[i] = if which { (!x & 1) as i8 } else { (x & 1) as i8 };
        let bx = b[i * z + x] != 0;
        if bx {
            which = !which;
        }
        x = if bx { (!x & mask) >> 1 } else { x >> 1 };
    }
    h
}

/// `genmask`: runs of sites whose support looks wrong (`beg<<32 | end`, inclusive).
fn genmask(vpos: usize, pcnt: &[u64]) -> Vec<u64> {
    let mut list = Vec::new();
    let (mut max, mut max_i, mut beg, mut score) = (0i32, -1i32, 0i32, 0i32);
    let vpos = vpos as i32;
    let mut i: i32 = 0;
    while i < vpos {
        let x = pcnt[i as usize];
        let c = [
            (x & 0xffff) as i32,
            (x >> 16 & 0xffff) as i32,
            (x >> 32 & 0xffff) as i32,
            (x >> 48 & 0xffff) as i32,
        ];
        let pre = score;
        let mut s = if c[1] + c[3] == 0 {
            -(c[0] + c[2])
        } else {
            c[1] + c[3] - 1
        };
        if c[3] > c[2] {
            s += c[3] - c[2];
        }
        if c[1] > c[0] {
            s += c[1] - c[0];
        }
        score = score.wrapping_add(s);
        if score < 0 {
            score = 0;
        }
        if pre == 0 && score > 0 {
            beg = i;
        }
        if (i == vpos - 1 || score == 0) && max >= MASK_THRES {
            list.push((beg as u64) << 32 | max_i as i64 as u64);
            i = max_i;
            score = 0;
        } else if score > max {
            max = score;
            max_i = i;
        }
        if score == 0 {
            max = 0;
        }
        i += 1;
    }
    list
}

/// `loadpos`: the `-l` sites (`tid<<32 | pos-1`), from a plain or gzipped file (`-` = stdin).
fn loadpos(name: &str, h: &Header) -> Option<HashSet<u64>> {
    let raw = if name == "-" {
        let mut v = Vec::new();
        io::stdin().lock().read_to_end(&mut v).map(|_| v)
    } else {
        samx_core::io::read_file(name)
    };
    let raw = match raw {
        Ok(r) => r,
        Err(e) => {
            print_error(&format!(
                "Couldn't open site file '{name}': {}",
                errno_text(&e)
            ));
            return None;
        }
    };
    let data = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut d = flate2::read::MultiGzDecoder::new(&raw[..]);
        let mut v = Vec::new();
        if d.read_to_end(&mut v).is_err() {
            print_error(&format!(
                "Failed to read \"{}\": Input/output error",
                if name == "-" { "stdin" } else { name }
            ));
            return None;
        }
        v
    } else {
        raw
    };
    let names = name_table(h);
    let mut set = HashSet::new();
    let mut ks = KStream { d: &data, at: 0 };
    let cstr =
        |t: &[u8]| -> Vec<u8> { t[..t.iter().position(|&c| c == 0).unwrap_or(t.len())].to_vec() };
    while let Some((tok, mut dret)) = ks.getuntil_space() {
        let tid = names.get(&cstr(tok)).copied().unwrap_or(-1);
        if tid >= 0 && dret != i32::from(b'\n') {
            match ks.getuntil_space() {
                Some((t2, d2)) => {
                    let p = htsopts::atoi(&String::from_utf8_lossy(&cstr(t2))).wrapping_sub(1);
                    set.insert((tid as u64) << 32 | p as i64 as u64);
                    dret = d2;
                }
                None => break,
            }
        }
        if dret != i32::from(b'\n') {
            loop {
                dret = ks.getc();
                if !(dret > 0 && dret != i32::from(b'\n')) {
                    break;
                }
            }
        }
        if dret < 0 {
            break;
        }
    }
    Some(set)
}

/// `bam_name2id` lookups: `@SQ` names, then their `AN` alternative names.
fn name_table(h: &Header) -> HashMap<Vec<u8>, i32> {
    let mut m: HashMap<Vec<u8>, i32> = HashMap::new();
    for (i, (n, _)) in h.parsed().reference_sequences().iter().enumerate() {
        m.entry(n.to_vec()).or_insert(i as i32);
    }
    let mut tid = 0i32;
    for line in h.text().split(|&c| c == b'\n') {
        if !line.starts_with(b"@SQ\t") {
            continue;
        }
        for t in line.split(|&c| c == b'\t').skip(1) {
            if let Some(an) = t.strip_prefix(b"AN:") {
                for a in an.split(|&c| c == b',').filter(|a| !a.is_empty()) {
                    m.entry(a.to_vec()).or_insert(tid);
                }
            }
        }
        tid += 1;
    }
    m
}

/// The parts of klib's `kstream` that `loadpos` uses, over the whole (decompressed) input.
struct KStream<'a> {
    d: &'a [u8],
    at: usize,
}

impl<'a> KStream<'a> {
    /// `ks_getuntil(ks, KS_SEP_SPACE, …)`: the token and the delimiter (0 at the end of input);
    /// `None` when nothing is left.
    fn getuntil_space(&mut self) -> Option<(&'a [u8], i32)> {
        if self.at >= self.d.len() {
            return None;
        }
        let rest = &self.d[self.at..];
        match rest
            .iter()
            .position(|&c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'))
        {
            Some(i) => {
                self.at += i + 1;
                Some((&rest[..i], i32::from(rest[i])))
            }
            None => {
                self.at = self.d.len();
                Some((rest, 0))
            }
        }
    }

    /// `ks_getc`: the next byte, -1 at the end.
    fn getc(&mut self) -> i32 {
        match self.d.get(self.at) {
            Some(&c) => {
                self.at += 1;
                i32::from(c)
            }
            None => -1,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `count1` as phase.c writes it, against the submask enumeration.
    fn count1_ref(l: usize, seq: &[u8], cnt: &mut [i32]) {
        if seq[l - 1] == 0 {
            return;
        }
        let n_ambi = seq.iter().filter(|&&s| s == 0).count();
        if l - n_ambi <= 1 {
            return;
        }
        for x in 0..(1u32 << n_ambi) {
            let (mut j, mut z) = (0, 0usize);
            for &s in seq {
                let c = if s != 0 {
                    usize::from(s - 1)
                } else {
                    let c = (x >> j & 1) as usize;
                    j += 1;
                    c
                };
                z = z << 1 | c;
            }
            cnt[z] += 1;
        }
    }

    #[test]
    fn count1_matches_reference() {
        let mut state = 12345u64;
        for _ in 0..2000 {
            let l = 1 + (state % 9) as usize;
            let mut seq = vec![0u8; l];
            for s in seq.iter_mut() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                *s = (state >> 33) as u8 % 3;
            }
            let mut a = vec![0; 1 << l];
            let mut b = vec![0; 1 << l];
            count1(l, &seq, &mut a);
            count1_ref(l, &seq, &mut b);
            assert_eq!(a, b, "{seq:?}");
        }
    }

    #[test]
    fn drand48_matches_glibc() {
        // glibc, unseeded: the first values are 11/2^48, then X1 = a*11 + 11 ...
        let mut r = Drand48::new();
        let x1 = r.next_f64();
        assert_eq!(x1, 11.0 / (1u64 << 48) as f64);
        let x2 = r.next_f64();
        let want = ((0x5DEECE66Du64 * 11 + 11) & ((1 << 48) - 1)) as f64 / (1u64 << 48) as f64;
        assert_eq!(x2, want);
    }
}
