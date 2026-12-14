//! `samx fixmate`: a port of samtools 1.25 `bam_mating` (`bam_mate.c`).
//!
//! Records are read as raw BAM (the same reader as `samx sort`), grouped by read name, fixed up
//! as `bam_mating_core` does (mate fields, flags, TLEN, `MC`/`MQ`, optional `ct`/`ms`, the
//! `-z` sanitizer and `-M` base-modification tags) and written in input order.

pub mod basemod;
pub mod fuzzing;
pub mod sanitize;

use std::io::{BufWriter, Write};

use anyhow::Result;
use samx_core::header::Header;
use samx_core::sort::record::{RawRecord, ReadError};
use samx_core::sort::{OpenError, OutKind, RecordWriter, errno_text};

use super::htsopts::{self, Ev, Global};
use super::rawbam::{self as rb, *};
use sanitize::{FIX_ALL, sanitize, sanitize_options};

const USAGE: &str = "\
Usage: samtools fixmate <in.nameSrt.bam> <out.nameSrt.bam>
Options:
  -r           Remove unmapped reads and secondary alignments
  -p           Disable FR proper pair check
  -c           Add template cigar ct tag
  -m           Add mate score tag
  -u           Uncompressed output
  -z, --sanitize FLAG[,FLAG]
               Sanitize alignment fields [defaults to all types]
  -M           Fix base modification tags (MM/ML/MN)
  --no-PG      do not add a PG line
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

As elsewhere in samtools, use '-' as the filename for stdin/stdout. The input
file must be grouped by read name (e.g. sorted by name). Coordinated sorted
input is not accepted.
";

const NO_PG: u32 = 1;

fn usage_err() -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}");
    Ok(1)
}

fn print_error(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools fixmate: {msg}");
}

/// What `bam_mating_core` was asked to do.
pub struct Opts {
    pub remove_reads: bool,
    pub proper_pair_check: bool,
    pub add_ct: bool,
    pub mate_score: bool,
    pub sanitize: u32,
    pub base_mods: bool,
}

pub fn run(args: &[String]) -> Result<u8> {
    if args.is_empty() {
        let _ = write!(std::io::stdout(), "{USAGE}");
        return Ok(0);
    }
    let long: Vec<(&str, bool, u32)> = htsopts::GLOBAL_LONG
        .iter()
        .copied()
        .chain([("no-PG", false, NO_PG)])
        .collect();
    let parsed = htsopts::getopt(args, "rpcmMO:@:uz:", &long);
    let mut opts = Opts {
        remove_reads: false,
        proper_pair_check: true,
        add_ct: false,
        mate_score: false,
        sanitize: FIX_ALL,
        base_mods: false,
    };
    let mut uncompressed = false;
    let mut no_pg = false;
    let mut ga = Global::default();
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("fixmate: {m}");
                return usage_err();
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'r' => opts.remove_reads = true,
            'p' => opts.proper_pair_check = false,
            'c' => opts.add_ct = true,
            'm' => opts.mate_score = true,
            'M' => opts.base_mods = true,
            'u' => uncompressed = true,
            'z' => match sanitize_options(&optarg) {
                Ok(f) => opts.sanitize = f,
                Err(m) => {
                    let _ = std::io::stdout().flush();
                    eprintln!("samtools sanitize: {m}");
                    return Ok(1);
                }
            },
            '?' => return usage_err(),
            _ if c == NO_PG => no_pg = true,
            _ => {
                if !ga.apply(c, &optarg) {
                    return usage_err();
                }
            }
        }
    }
    let pos = &parsed.positional;
    if pos.len() < 2 {
        return usage_err();
    }
    let (in_fn, out_fn) = (&pos[0], &pos[1]);

    // wmode "wb" (+ "0" for -u); a known extension's letters are strcpy'd over the "b", which
    // also drops the "0".
    let (letters, digit) = match htsopts::mode_from_extension(out_fn) {
        Some(l) => (l, None),
        None => ("b", uncompressed.then_some(0)),
    };
    let (kind, level) = match ga.out_kind(letters, digit) {
        Ok(k) => k,
        Err(m) => {
            print_error(m);
            return Ok(1);
        }
    };
    let (read_threads, threads) = ga.io_threads(kind);
    let (mut input, mut header) = match ga.open_input_checked(in_fn, read_threads) {
        Ok(x) => x,
        Err(OpenError::Open(e)) => {
            print_error(&format!("cannot open input file: {}", errno_text(&e)));
            return Ok(1);
        }
        Err(OpenError::Header) => {
            eprintln!("[bam_mating_core] ERROR: Couldn't read header");
            return Ok(1);
        }
    };
    // Looking `SO` up builds htslib's header records from the reference list: an `@SQ` length the
    // input reference sanitised is written as the list has it.
    if header.sync_ln().is_err() {
        eprintln!("[bam_mating_core] ERROR: Couldn't read header");
        return Ok(1);
    }
    let path = out_fn
        .split_once("##idx##")
        .map_or(out_fn.as_str(), |(f, _)| f);
    let out: samx_core::io::Output = if path == "-" {
        Box::new(BufWriter::with_capacity(1 << 16, std::io::stdout()))
    } else {
        match samx_core::io::create_file(path) {
            Ok(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
            Err(e) => {
                samx_core::hts_log::open_failed_io(path, &e);
                print_error(&format!("cannot open output file: {}", errno_text(&e)));
                return Ok(1);
            }
        }
    };
    let cram = if kind == OutKind::Cram {
        match ga.cram_options(digit) {
            Some(o) => Some(o),
            None => return Ok(1),
        }
    } else {
        None
    };
    let mut w = RecordWriter::open(out, kind, level, threads, cram.as_ref(), out_fn);
    // `--output-fmt-option fastq_*` settings for FASTQ/FASTA output (hts_opt_apply).
    if let Err(m) = w.set_fastq_options(ga.out_opts.iter().map(|(n, v)| (n.as_str(), v.as_str()))) {
        let _ = std::io::stdout().flush();
        eprintln!("{m}");
        return Ok(1);
    }
    let pg = (!no_pg).then(samx_core::pg::command_line);
    let res = mating_core(&mut input, &mut header, &mut w, &opts, pg.as_deref());
    let closed = w.finish();
    let mut code = match res {
        Ok(()) => 0,
        Err(Fail::Msg(lines)) => {
            let _ = std::io::stdout().flush();
            for l in lines {
                eprintln!("{l}");
            }
            1
        }
    };
    if closed.is_err() {
        eprintln!("[bam_mating] error while closing output file");
        code = 1;
    }
    Ok(code)
}

enum Fail {
    Msg(Vec<String>),
}

fn fail(m: impl Into<String>) -> Fail {
    Fail::Msg(vec![m.into()])
}

/// `bam_mating_core`
fn mating_core(
    input: &mut impl Records,
    header: &mut Header,
    w: &mut RecordWriter,
    o: &Opts,
    pg: Option<&str>,
) -> Result<(), Fail> {
    if htsopts::hd_so(header).as_deref() == Some(b"coordinate") {
        return Err(fail(
            "[bam_mating_core] ERROR: Coordinate sorted, require grouped/sorted by queryname.",
        ));
    }
    htsopts::hd_to_top(header)
        .map_err(|_| fail("samtools fixmate: failed to update the header"))?;
    if let Some(cl) = pg {
        header
            .add_pg(cl)
            .map_err(|_| fail("samtools fixmate: failed to add PG line to the header"))?;
    }
    let write_fail = |e: std::io::Error| {
        fail(format!(
            "samtools fixmate: Couldn't write to output file: {}",
            errno_text(&e)
        ))
    };
    w.write_header(header).map_err(write_fail)?;
    let ref_lens: Vec<i64> = header
        .parsed()
        .reference_sequences()
        .values()
        .map(|r| usize::from(r.length()) as i64)
        .collect();

    let hdr = header.clone();
    let mut group: Vec<Vec<u8>> = Vec::new();
    let mut flush = |group: &mut Vec<Vec<u8>>| -> Result<(), Fail> {
        process_template(group, o)?;
        for rec in group.iter_mut() {
            if o.remove_reads && rec.flag() & (BAM_FSECONDARY | BAM_FUNMAP) != 0 {
                continue;
            }
            rb::cg_last(rec);
            w.write_record(&hdr, rec).map_err(write_fail)?;
        }
        group.clear();
        Ok(())
    };
    let read = input.each(&hdr, |rec| -> Result<(), Fail> {
        let mut r = std::mem::take(rec);
        if sanitize(&ref_lens, &mut r, o.sanitize).is_err() {
            return Err(fail("samtools fixmate: Couldn't read from input file"));
        }
        if let Some(first) = group.first()
            && first.qname() != r.qname()
        {
            flush(&mut group)?;
        }
        group.push(r);
        Ok(())
    });
    match read {
        Ok(()) => {}
        Err(Ok(e)) => return Err(e),
        Err(Err(ReadError(m))) => {
            let mut lines: Vec<String> = [m].into_iter().filter(|m| !m.is_empty()).collect();
            lines.push("samtools fixmate: Couldn't read from input file".into());
            return Err(Fail::Msg(lines));
        }
    }
    if !group.is_empty() {
        flush(&mut group)?;
    }
    Ok(())
}

/// Two distinct elements of `v`, mutably.
fn pair_mut<T>(v: &mut [T], i: usize, j: usize) -> (&mut T, &mut T) {
    assert!(i != j);
    if i < j {
        let (a, b) = v.split_at_mut(j);
        (&mut a[i], &mut b[0])
    } else {
        let (a, b) = v.split_at_mut(i);
        (&mut b[0], &mut a[j])
    }
}

fn is_r2(rec: &[u8]) -> usize {
    (rec.flag() & BAM_FREAD2 != 0) as usize
}

/// `sync_unmapped_pos_inner`
fn sync_unmapped_pos_inner(src: &[u8], dest: &mut [u8]) {
    if dest.flag() & BAM_FUNMAP != 0 && src.flag() & BAM_FUNMAP == 0 {
        set_tid(dest, src.tid());
        set_pos(dest, src.pos());
    }
}

/// `sync_mate_inner`
fn sync_mate_inner(src: &[u8], dest: &mut [u8]) {
    set_mtid(dest, src.tid());
    set_mpos(dest, src.pos());
    if src.flag() & BAM_FREVERSE != 0 {
        or_flag(dest, BAM_FMREVERSE);
    } else {
        clear_flag(dest, BAM_FMREVERSE);
    }
    if src.flag() & BAM_FUNMAP != 0 {
        or_flag(dest, BAM_FMUNMAP);
    }
}

/// `sync_mq_mc`
fn sync_mq_mc(src: &[u8], dest: &mut Vec<u8>) {
    if src.flag() & BAM_FUNMAP == 0 {
        if let Some(s) = rb::find(dest, b"MQ") {
            let _ = rb::del(dest, s);
        }
        rb::append(dest, b"MQ", b'i', &(rb::mapq(src) as u32).to_le_bytes());
    }
    if src.flag() & BAM_FUNMAP == 0 || dest.flag() & BAM_FUNMAP == 0 {
        if let Some(s) = rb::find(dest, b"MC") {
            let _ = rb::del(dest, s);
        }
        let mut mc = rb::cigar_string(&rb::cigar_ops(src));
        mc.push(0);
        rb::append(dest, b"MC", b'Z', &mc);
    }
}

/// `sync_mate`
fn sync_mate(a: &mut Vec<u8>, b: &mut Vec<u8>) {
    sync_unmapped_pos_inner(a, b);
    sync_unmapped_pos_inner(b, a);
    sync_mate_inner(a, b);
    sync_mate_inner(b, a);
    sync_mq_mc(a, b);
    sync_mq_mc(b, a);
}

/// `plausibly_properly_paired`
fn plausibly_properly_paired(a: &[u8], b: &[u8]) -> bool {
    if a.flag() & BAM_FUNMAP != 0 || b.flag() & BAM_FUNMAP != 0 {
        return false;
    }
    if a.tid() != b.tid() {
        return false;
    }
    let a_pos = if is_rev(a) { endpos(a) } else { a.pos() as i64 };
    let b_pos = if is_rev(b) { endpos(b) } else { b.pos() as i64 };
    let (first, second) = if a_pos > b_pos { (b, a) } else { (a, b) };
    !is_rev(first) && is_rev(second)
}

/// `bam_template_cigar`: the `ct` tag on the leftmost of two primaries.
fn template_cigar(p: &mut Vec<u8>, c: &mut Vec<u8>) {
    let unusable = |r: &[u8]| r.pos() < 0 || r.flag() & BAM_FUNMAP != 0;
    if p.tid() != c.tid() || p.tid() < 0 || unusable(p) || unusable(c) {
        return;
    }
    let (b1, b2): (&mut Vec<u8>, &mut Vec<u8>) = if p.pos() > c.pos() { (c, p) } else { (p, c) };
    let mut s = Vec::new();
    let seg = |r: &[u8], s: &mut Vec<u8>| {
        s.push(if r.flag() & BAM_FREAD1 != 0 {
            b'1'
        } else {
            b'2'
        });
        s.push(if is_rev(r) { b'R' } else { b'F' });
        for op in rb::cigar_ops(r) {
            s.extend_from_slice((op >> 4).to_string().as_bytes());
            s.push(CIGAR_STR[(op & 0xf) as usize]);
        }
    };
    seg(b1, &mut s);
    let gap = (b2.pos() as i64 - endpos(b1)) as i32;
    s.extend_from_slice(gap.to_string().as_bytes());
    s.push(b'T');
    seg(b2, &mut s);
    for r in [&mut *b1, &mut *b2] {
        if let Some(at) = rb::find(r, b"ct") {
            let _ = rb::del(r, at);
        }
    }
    s.push(0);
    rb::append(b1, b"ct", b'Z', &s);
}

/// `add_mate_score`
fn add_mate_score(src: &[u8], dest: &mut Vec<u8>) {
    let score = rb::quality_score(src) as u32;
    if let Some(s) = rb::find(dest, b"ms") {
        let _ = rb::del(dest, s);
    }
    rb::append(dest, b"ms", b'i', &score.to_le_bytes());
}

/// The body of `bam_mating_core`'s template loop.
fn process_template(b: &mut [Vec<u8>], o: &Opts) -> Result<(), Fail> {
    let mut pre: Option<usize> = None;
    let mut cur: Option<usize> = None;
    let mut rnum: [Option<usize>; 2] = [None, None];
    let mut pre_end: i64 = 0;
    let mut state: [basemod::MmState; 2] = Default::default();

    for n in 0..b.len() {
        let r2 = is_r2(&b[n]);
        if b[n].flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
            continue;
        }
        if o.base_mods && basemod::fix_mm(None, &mut b[n], Some(&mut state[r2])).is_err() {
            return Err(Fail::Msg(Vec::new()));
        }
        let Some(p) = pre else {
            pre = Some(n);
            rnum[is_r2(&b[n])] = Some(n);
            pre_end = if b[n].flag() & BAM_FUNMAP == 0 {
                endpos(&b[n])
            } else {
                0
            };
            continue;
        };
        cur = Some(n);
        rnum[is_r2(&b[n])] = Some(n);
        let cur_end = if b[n].flag() & BAM_FUNMAP == 0 {
            endpos(&b[n])
        } else {
            0
        };
        let (pr, cr) = pair_mut(b, p, n);
        or_flag(pr, BAM_FPAIRED);
        or_flag(cr, BAM_FPAIRED);
        sync_mate(pr, cr);

        let bad = BAM_FUNMAP | BAM_FMUNMAP;
        if pr.tid() == cr.tid() && cr.flag() & bad == 0 && pr.flag() & bad == 0 {
            let cur5 = if is_rev(cr) { cur_end } else { cr.pos() as i64 };
            let pre5 = if is_rev(pr) { pre_end } else { pr.pos() as i64 };
            set_isize(cr, (pre5 - cur5) as i32);
            set_isize(pr, (cur5 - pre5) as i32);
        } else {
            set_isize(cr, 0);
            set_isize(pr, 0);
        }

        if o.add_ct {
            template_cigar(pr, cr);
        }
        if o.proper_pair_check && !plausibly_properly_paired(pr, cr) {
            clear_flag(pr, BAM_FPROPER_PAIR);
            clear_flag(cr, BAM_FPROPER_PAIR);
        }
        if o.mate_score {
            add_mate_score(pr, cr);
            add_mate_score(cr, pr);
        }
        if o.remove_reads {
            if pr.flag() & BAM_FUNMAP != 0 {
                clear_flag(cr, BAM_FMREVERSE | BAM_FPROPER_PAIR);
            }
            if cr.flag() & BAM_FUNMAP != 0 {
                clear_flag(pr, BAM_FMREVERSE | BAM_FPROPER_PAIR);
            }
        }
    }

    if cur.is_none()
        && let Some(p) = pre
    {
        let r = &mut b[p];
        set_mtid(r, -1);
        set_mpos(r, -1);
        set_isize(r, 0);
        clear_flag(r, BAM_FMREVERSE | BAM_FPROPER_PAIR);
    }

    for n in 0..b.len() {
        if b[n].flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) == 0 {
            continue;
        }
        let r2 = is_r2(&b[n]);
        let primary = rnum[r2];
        if b[n].flag() & BAM_FSUPPLEMENTARY != 0
            && b[n].flag() & BAM_FPAIRED != 0
            && let Some(m) = rnum[1 - r2]
        {
            let (mp, sr) = pair_mut(b, m, n);
            sync_mate_inner(mp, sr);
            sync_mq_mc(mp, sr);
        }
        if o.base_mods {
            match primary {
                Some(p) => {
                    let (pr, sr) = pair_mut(b, p, n);
                    let _ = basemod::fix_mm(Some(pr), sr, Some(&mut state[r2]));
                }
                None => {
                    let _ = basemod::fix_mm(None, &mut b[n], None);
                }
            }
        }
    }
    Ok(())
}
