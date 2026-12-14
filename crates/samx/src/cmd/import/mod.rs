//! `samtools import`: FASTQ/FASTA files to unmapped SAM/BAM records (`bam_import.c`).
//!
//! Inputs are read with htslib's FASTQ parser ([`samx_core::fastq`]), one record from each
//! file in turn (index files first, so their bases annotate the read that follows).

use std::io::{self, Write};

use anyhow::Result;
use samx_core::fastq;
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, Format, ReaderOptions, open_output};
use samx_core::sort::record::RawRecord;
use samx_core::sort::{OutKind, RecordWriter};

use super::htsopts::{self, Ev, Global, code};
use super::rawbam;

pub mod fuzzing;

const USAGE: &str = "Usage: samtools import [options] [file.fastq ...]

Options:
  -s FILE      Read paired-ended data from single FILE
  -0 FILE      Read single-ended data from FILE
  -1 FILE      Read-1 from FILE
  -2 FILE      Read-2 from FILE
  --i1 FILE    Index-1 from FILE
  --i2 FILE    Index-2 from FILE
  -i           Parse CASAVA identifier
  -U, --UMI    Parse UMI from read name
  --UMI-tag TAG
               Tag to use for UMI sequences [RX]
  --barcode-tag TAG
               Tag to use with barcode sequences [BC]
  --quality-tag TAG
               Tag to use with barcode qualities [QT]
  -N, --name2  Use 2nd field as read name (SRA format)
  -r STRING    Build up a complete @RG line
  -R STRING    Add a simple RG line of \"@RG\\tID:STRING\"
  -T TAGLIST   Parse tags in SAM format; list of '*' for all
  -o FILE      Output to FILE instead of stdout
  -u           Uncompressed output
  --order TAG  Store Nth record count in TAG
  -E, --allow-empty
               Permit the input file to be empty

      --no-PG  Do not add a PG line
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
  -@, --threads INT
               Number of additional threads to use [0]

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

A single fastq file will be interpreted as -s, -0 or -1 depending on
file contents, and a pair of fastq files as \"-1 FILE1 -2 FILE2\".
";

const NO_PG: u32 = 9;
const I1: u32 = 1;
const I2: u32 = 2;
const ORDER: u32 = 3;
const BARCODE_TAG: u32 = 4;
const QUALITY_TAG: u32 = 5;
const UMI_TAG: u32 = 6;

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, '-', '@')` plus import's own long options.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, '?' as u32),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("no-PG", false, NO_PG),
    ("i1", true, I1),
    ("i2", true, I2),
    ("r1", true, '1' as u32),
    ("r2", true, '2' as u32),
    ("rg", true, 'R' as u32),
    ("rg-line", true, 'r' as u32),
    ("order", true, ORDER),
    ("barcode-tag", true, BARCODE_TAG),
    ("quality-tag", true, QUALITY_TAG),
    ("UMI-tag", true, UMI_TAG),
    ("name2", false, 'N' as u32),
    ("umi", false, 'U' as u32),
    ("allow-empty", false, 'E' as u32),
];

// File slots in reading order (`enum fileno`).
const FQ_I1: usize = 0;
const FQ_I2: usize = 1;
const FQ_R0: usize = 2;
const FQ_R1: usize = 3;
const FQ_R2: usize = 4;
const FQ_SINGLE: usize = 5;
const FQ_END: usize = 6;

const BAM_FPAIRED: u16 = 1;
const BAM_FMUNMAP: u16 = 8;
const BAM_FREAD1: u16 = 64;
const BAM_FREAD2: u16 = 128;

struct Opts {
    ga: Global,
    no_pg: bool,
    fns: [Option<String>; FQ_END],
    fn_out: String,
    idx_both: bool,
    casava: bool,
    barcode_seq: String,
    barcode_qual: String,
    umi: bool,
    umi_tag: String,
    aux: Option<String>,
    rg: Option<String>,
    rg_line: Option<String>,
    order: Option<String>,
    order_str: i32,
    uncompressed: bool,
    name2: bool,
    allow_empty: bool,
}

fn usage(to_stdout: bool, status: u8) -> Result<u8> {
    if to_stdout {
        let _ = io::stdout().write_all(USAGE.as_bytes());
        let _ = io::stdout().flush();
    } else {
        let _ = io::stdout().flush();
        eprint!("{USAGE}");
    }
    Ok(status)
}

fn print_error(msg: &str) {
    let _ = io::stdout().flush();
    eprintln!("samtools import: {msg}");
}

/// An error that carries no `errno` (samx's own wording) as the ENOENT htslib leaves behind.
fn norm_errno(e: io::Error) -> io::Error {
    let t = htsopts::errno_text(&e);
    let code = if samx_core::hts_log::is_os_error(&e) {
        return e;
    } else if t.contains("Permission denied") {
        13
    } else if t.contains("Is a directory") {
        21
    } else {
        2
    };
    samx_core::hts_log::os_error(code)
}

/// C `perror(name)`.
fn perror(name: &str, e: &io::Error) {
    let s = htsopts::errno_text(e);
    let _ = io::stdout().flush();
    eprintln!("{name}: {s}");
}

pub fn run(argv: &[String]) -> Result<u8> {
    let parsed = htsopts::getopt(argv, "1:2:s:0:bhiT:r:R:o:O:u@:NUE", LONG);
    let mut o = Opts {
        ga: Global::default(),
        no_pg: false,
        fns: Default::default(),
        fn_out: "-".into(),
        idx_both: false,
        casava: false,
        barcode_seq: "BC".into(),
        barcode_qual: "QT".into(),
        umi: false,
        umi_tag: "RX".into(),
        aux: None,
        rg: None,
        rg_line: None,
        order: None,
        order_str: 0,
        uncompressed: false,
        name2: false,
        allow_empty: false,
    };
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("import: {m}");
                return usage(false, 1);
            }
        };
        match c {
            I1 => o.fns[FQ_I1] = Some(v),
            I2 => o.fns[FQ_I2] = Some(v),
            ORDER => {
                if v.len() > 3 && v.as_bytes()[2] == b':' {
                    o.order_str = htsopts::atoi(&v[3..]);
                }
                o.order = Some(v);
            }
            BARCODE_TAG => o.barcode_seq = v,
            QUALITY_TAG => o.barcode_qual = v,
            UMI_TAG => o.umi_tag = v,
            NO_PG => o.no_pg = true,
            _ => match char::from_u32(c).unwrap_or('\0') {
                'b' => o.idx_both = true,
                '0' => o.fns[FQ_R0] = Some(v),
                '1' => o.fns[FQ_R1] = Some(v),
                '2' => o.fns[FQ_R2] = Some(v),
                's' => o.fns[FQ_SINGLE] = Some(v),
                'o' => o.fn_out = v,
                'i' => o.casava = true,
                'U' => o.umi = true,
                'T' => o.aux = Some(v),
                'u' => o.uncompressed = true,
                'R' => o.rg = Some(v),
                'r' => {
                    let mut line = o.rg_line.take().unwrap_or_default();
                    if !v.starts_with('@') && line.is_empty() {
                        line.push_str("@RG");
                    }
                    if !line.is_empty() {
                        line.push('\t');
                    }
                    line.push_str(&v);
                    o.rg_line = Some(line);
                }
                'N' => o.name2 = true,
                'E' => o.allow_empty = true,
                'h' => return usage(true, 0),
                '?' => return usage(false, 1),
                _ => {
                    if !o.ga.apply(c, &v) {
                        return usage(false, 1);
                    }
                }
            },
        }
    }
    let pos = parsed.positional;
    Ok(if import(&pos, &mut o)? { 0 } else { 1 })
}

/// One input file.
enum Src {
    Fastx(Box<AlignmentReader>),
    /// htslib's `empty_format`: `sam_read1` fails, but `--allow-empty` takes it as EOF.
    Empty,
    /// SAM, BAM or CRAM: `sam_read1` without a header fails at the first record.
    Other,
    /// SAM text: `sam_read1_sam` parses its first line (header lines are records here) against
    /// no references, and fails.
    SamText(Vec<u8>),
}

impl Src {
    /// `sam_read1` into `rec`: 0 = record, -1 = EOF, < -1 = error.
    fn read(&mut self, rec: &mut Vec<u8>, allow_empty: bool) -> i32 {
        match self {
            Src::Fastx(r) => match r.fastx_reader().expect("FASTQ input").read(rec) {
                Ok(true) => 0,
                Ok(false) => -1,
                Err(e) => {
                    if let Some(m) = e
                        .get_ref()
                        .and_then(|i| i.downcast_ref::<fastq::ParseError>())
                        .and_then(|p| p.0.as_deref())
                    {
                        let _ = io::stdout().flush();
                        eprintln!("{m}");
                    }
                    -2
                }
            },
            Src::Empty if allow_empty => -1,
            Src::SamText(line) => {
                // htslib's lines for it, then `Parse error at line 1`.
                let _ = io::stdout().flush();
                if noodles::sam::io::reader::record_buf::sam_parse1(line, 0, &|_| None).is_err() {
                    noodles::sam::samx_log::log(b"[W::sam_read1_sam] Parse error at line 1");
                }
                -3
            }
            Src::Empty | Src::Other => -3,
        }
    }
}

fn open_src(path: &str, o: &Opts) -> io::Result<Src> {
    let (read_threads, _) = o.ga.io_threads(OutKind::Sam);
    let ropts = ReaderOptions {
        threads: if read_threads > 1 { read_threads } else { 0 },
        ..ReaderOptions::default()
    };
    let mut r = AlignmentReader::open(path, &ropts)?;
    match r.format() {
        Format::Fastq | Format::Fasta => {}
        Format::Sam | Format::SamGz => {
            let empty = r.sam_body().map(|b| b.fill_buf().map(<[u8]>::is_empty));
            if matches!(empty, Some(Ok(true))) {
                return Ok(Src::Empty);
            }
            // No header is read: the first line of the file is the first record.
            let mut line = Vec::new();
            if let Some(b) = r.sam_body() {
                b.read_until(b'\n', &mut line)?;
            }
            if line.ends_with(b"\n") {
                line.pop();
                if line.ends_with(b"\r") {
                    line.pop();
                }
            }
            return Ok(Src::SamText(line));
        }
        _ => return Ok(Src::Other),
    }
    // `sam_open_format(fn, "r", &ga.in)` applies the input options, then import's own.
    r.set_fastq_options(o.ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())))
        .map_err(|m| {
            let _ = io::stdout().flush();
            eprintln!("{m}");
            io::Error::new(io::ErrorKind::InvalidInput, "Invalid argument")
        })?;
    let aux = match o.aux.as_deref() {
        None => None,
        Some(a) if a.starts_with('*') || a.is_empty() => Some("1"),
        Some(a) => Some(a),
    };
    let mut set: Vec<(&str, &str)> = Vec::new();
    if o.name2 {
        set.push(("fastq_name2", "1"));
    }
    if o.casava {
        set.push(("fastq_casava", "1"));
    }
    if o.umi {
        set.push(("fastq_umi", &o.umi_tag));
    }
    set.push(("fastq_barcode", &o.barcode_seq));
    if let Some(a) = aux {
        set.push(("fastq_aux", a));
    }
    // hts_set_opt results are not checked by samtools (only a bad regex can fail, and that
    // comes from the input options above).
    let _ = r.set_fastq_options(set);
    Ok(Src::Fastx(Box::new(r)))
}

/// Two bytes of a C tag string (`tag[0]`, `tag[1]`), NUL past its end.
fn tag2(s: &str) -> [u8; 2] {
    let b = s.as_bytes();
    let t0 = b.first().copied().unwrap_or(0);
    let t1 = if t0 == 0 {
        0
    } else {
        b.get(1).copied().unwrap_or(0)
    };
    [t0, t1]
}

/// `append_index`: add a record's bases (`-`-separated) and qualities (space-separated) to the
/// NUL-terminated barcode strings.
fn append_index(s: &mut Vec<u8>, q: &mut Vec<u8>, rec: &[u8]) {
    const NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    if !s.is_empty() {
        *s.last_mut().expect("non-empty") = b'-';
    }
    if !q.is_empty() {
        *q.last_mut().expect("non-empty") = b' ';
    }
    let l = rec.l_seq();
    let seq = rawbam::seq_off(rec);
    let qual = seq + l.div_ceil(2);
    for i in 0..l {
        let b = rec[seq + i / 2];
        let code = if i % 2 == 0 { b >> 4 } else { b & 15 };
        s.push(NT16_STR[code as usize]);
        q.push(rec[qual + i].wrapping_add(b'!'));
    }
    s.push(0);
    q.push(0);
}

/// `snprintf(buf, 25, "%0*" PRIu64, width, n)`.
fn order_string(width: i32, n: u64) -> Vec<u8> {
    let digits = n.to_string();
    let w = width.unsigned_abs() as usize;
    let mut s = if width < 0 {
        format!("{digits:<w$}")
    } else {
        format!("{digits:0>w$}")
    }
    .into_bytes();
    s.truncate(24);
    s
}

/// The lines of `-r`/`-R` as `sam_hdr_add_lines` checks them (`sam_hrecs_parse_lines`, logging
/// what htslib logs). `false` is htslib's parse error.
fn header_lines_ok(text: &[u8]) -> bool {
    let _ = io::stdout().flush();
    samx_core::hrecs::parse_lines(text).is_ok()
}

/// `import_fastq`: `Ok(true)` for success (exit 0).
fn import(pos: &[String], o: &mut Opts) -> Result<bool> {
    if pos.len() == 1 {
        o.fns[FQ_SINGLE] = Some(pos[0].clone());
    } else {
        for (i, p) in pos.iter().take(2).enumerate() {
            o.fns[FQ_R1 + i] = Some(p.clone());
        }
    }
    let mut srcs: Vec<(usize, Src)> = Vec::new();
    let mut read_str = String::new();
    let mut index_str = String::new();
    for i in 0..FQ_END {
        let Some(path) = o.fns[i].clone() else {
            continue;
        };
        match open_src(&path, o) {
            Ok(s) => srcs.push((i, s)),
            Err(e) if e.to_string().contains("incomplete deflate stream") => {
                // htslib opens the file fine and only fails when reading it.
                print_error("truncated file. Aborting");
                return Ok(false);
            }
            Err(e) => {
                // `AlignmentReader::open` logged the failures of the open itself.
                let logged = e.get_ref().is_some_and(|i| {
                    i.is::<samx_core::hts_log::Errno>()
                        || i.is::<samx_core::hts_log::ReferenceLoadFailed>()
                });
                // htslib leaves a stale ENOENT behind when it fails for another reason.
                let e = norm_errno(e);
                if !logged {
                    samx_core::hts_log::open_failed_io(&path, &e);
                }
                perror(&path, &e);
                return Ok(false);
            }
        }
        match i {
            FQ_I1 => {
                read_str.push_str(" --i1 I1.fastq");
                index_str.push_str("i*");
            }
            FQ_I2 => {
                read_str.push_str(" --i2 I2.fastq");
                index_str.push_str("i*");
            }
            FQ_R0 => read_str.push_str(" -0 unpaired.fastq"),
            FQ_R1 => read_str.push_str(" -1 R1.fastq"),
            FQ_R2 => read_str.push_str(" -2 R2.fastq"),
            _ => read_str.push_str(" -n -o paired.fastq"),
        }
    }
    if srcs.is_empty() {
        usage(true, 0)?;
        return Ok(true);
    }
    if o.casava {
        read_str.push_str(" -i");
        if index_str.is_empty() {
            read_str.push_str(" --index-format 'i*i*'");
        }
    }
    if o.umi {
        read_str.push_str(&format!(" -U --UMI-tag {}", o.umi_tag));
    }

    // Output: "w" + "0" for -u + the extension's letters, then -O.
    let mut letters = String::new();
    if o.uncompressed {
        letters.push('0');
    }
    letters.push_str(htsopts::mode_from_extension(&o.fn_out).unwrap_or(""));
    let (kind, level) = match o.ga.out_kind(&letters, o.uncompressed.then_some(0)) {
        Ok(k) => k,
        Err(m) => {
            print_error(m);
            return Ok(false);
        }
    };
    let out = match open_output(&o.fn_out) {
        Ok(w) => w,
        Err(e) => {
            // samtools jumps to its error exit with the status still 0.
            let e = norm_errno(e);
            samx_core::hts_log::open_failed_io(&o.fn_out, &e);
            perror(&o.fn_out, &e);
            return Ok(true);
        }
    };
    let (_, threads) = o.ga.io_threads(kind);
    let cram = if kind == OutKind::Cram {
        match o.ga.cram_options(o.uncompressed.then_some(0)) {
            Some(c) => Some(c),
            None => {
                samx_core::hts_log::open_failed(&o.fn_out, samx_core::hts_log::EINVAL, false);
                let _ = io::stdout().flush();
                eprintln!("{}: Invalid argument", o.fn_out);
                return Ok(true);
            }
        }
    } else {
        None
    };
    let mut w = RecordWriter::open(out, kind, level, threads, cram.as_ref(), &o.fn_out);
    w.set_pool(o.ga.nthreads > 0);
    if let Err(m) = w.set_fastq_options(o.ga.out_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())))
    {
        let _ = io::stdout().flush();
        eprintln!("{m}");
        perror(&o.fn_out, &io::Error::from(io::ErrorKind::InvalidInput));
        return Ok(true);
    }

    // Header: @HD first, the @CO "Reverse with" line, @PG, then the read group lines.
    let mut co = if index_str.is_empty() {
        format!("@CO\tReverse with: samtools fastq{read_str}\n")
    } else {
        format!("@CO\tReverse with: samtools fastq{read_str} --index-format=\"{index_str}\"\n")
    }
    .into_bytes();
    co.truncate(2099);
    if co.last() != Some(&b'\n') {
        co.push(b'\n');
    }
    let mut text = b"@HD\tVN:1.6\tSO:unsorted\tGO:query\n".to_vec();
    text.extend_from_slice(&co);
    let mut header = Header::from_text(text)?;
    if !o.no_pg {
        header.add_pg(&samx_core::pg::command_line())?;
    }
    let rg_line = match (&o.rg_line, &o.rg) {
        (Some(l), _) if !l.starts_with('@') => Some(format!("@RG\t{l}")),
        (Some(l), _) => Some(l.clone()),
        (None, Some(r)) => Some(format!("@RG\tID:{r}")),
        (None, None) => None,
    };
    let mut rg: Option<Vec<u8>> = o.rg.as_ref().map(|r| r.as_bytes().to_vec());
    if let Some(line) = &rg_line {
        let lb = line.as_bytes();
        let lb = &lb[..lb.iter().position(|&b| b == 0).unwrap_or(lb.len())];
        let mut text = header.text().to_vec();
        text.extend_from_slice(lb);
        if !text.ends_with(b"\n") {
            text.push(b'\n');
        }
        if !header_lines_ok(lb) || header.set_text(text).is_err() {
            // samtools leaves through its error exit with the status still 0, having written
            // no header or records.
            let _ = w.finish(); // sam_close: a BGZF file still gets its EOF block
            return Ok(true);
        }
        let Some(at) = memchr::memmem::find(lb, b"\tID:") else {
            let _ = io::stdout().flush();
            eprintln!("\"-r RG-LINE\" option contained no ID field");
            let _ = w.finish(); // sam_close: a BGZF file still gets its EOF block
            return Ok(true);
        };
        let v = &lb[at + 4..];
        rg = Some(v[..v.iter().position(|&b| b == b'\t').unwrap_or(v.len())].to_vec());
    }
    if w.write_header(&header).is_err() {
        return Ok(false);
    }

    let n = srcs.len();
    let ids: Vec<usize> = srcs.iter().map(|(i, _)| *i).collect();
    let bc_tag = tag2(&o.barcode_seq);
    let qt_tag = tag2(&o.barcode_qual);
    let order_tag = o.order.as_deref().map(tag2);
    let rg_nul: Option<Vec<u8>> = rg.map(|mut v| {
        v.push(0);
        v
    });
    let mut rec = Vec::new();
    let mut idx_seq: Vec<u8> = Vec::new();
    let mut idx_qual: Vec<u8> = Vec::new();
    let mut read_num: u64 = 0;
    let mut eof = 0usize;
    let mut ok = true;
    let mut res;
    'outer: loop {
        idx_seq.clear();
        idx_qual.clear();
        res = 0;
        for i in 0..n {
            res = srcs[i].1.read(&mut rec, o.allow_empty);
            if res < 0 {
                if res == -1 {
                    eof += 1;
                    continue;
                }
                break;
            }
            let id = ids[i];
            if id == FQ_I1 || id == FQ_I2 {
                append_index(&mut idx_seq, &mut idx_qual, &rec);
                continue;
            }
            if !idx_seq.is_empty() && (o.idx_both || id == FQ_SINGLE || id == FQ_R0 || id == FQ_R1)
            {
                rawbam::append(&mut rec, &bc_tag, b'Z', &idx_seq);
                rawbam::append(&mut rec, &qt_tag, b'Z', &idx_qual);
            }
            let mut flag = rec.flag();
            match id {
                FQ_R1 => {
                    if flag & (BAM_FREAD1 | BAM_FREAD2) == 0 {
                        flag |= BAM_FREAD1;
                    }
                    flag |= BAM_FPAIRED;
                    if i + 1 < n && ids[i + 1] == FQ_R2 {
                        flag |= BAM_FMUNMAP;
                    }
                }
                FQ_R2 => {
                    flag |= BAM_FPAIRED | BAM_FREAD2;
                    if i > 0 && ids[i - 1] == FQ_R1 {
                        flag |= BAM_FMUNMAP;
                    }
                }
                _ => {}
            }
            rawbam::set_flag(&mut rec, flag);
            if let Some(r) = &rg_nul {
                rawbam::append(&mut rec, b"RG", b'Z', r);
            }
            if let Some(tag) = &order_tag {
                let r = if o.order_str != 0 {
                    rawbam::update_str(&mut rec, tag, &order_string(o.order_str, read_num))
                } else {
                    rawbam::update_int(&mut rec, tag, read_num as i64)
                };
                read_num += 1;
                if o.order_str == 0 && read_num == u64::from(u32::MAX) {
                    let _ = io::stdout().flush();
                    eprintln!(
                        "Warning: --order tag has overflowed.  Consider using TAG:LENGTH instead"
                    );
                }
                if r.is_err() {
                    ok = false;
                    break 'outer;
                }
            }
            if let Err(e) = w.write_record(&header, &rec) {
                let _ = io::stdout().flush();
                eprintln!("samtools import: {e}");
                res = -1;
                ok = false;
                break 'outer;
            }
            res = 0;
        }
        if res < 0 {
            break;
        }
    }
    if ok && res != -1 {
        print_error("truncated file. Aborting");
        ok = false;
    } else if ok && eof != n {
        print_error("input files with differing number of records");
        ok = false;
    }
    if let Err(e) = w.finish() {
        perror(&o.fn_out, &e);
        ok = false;
    }
    Ok(ok)
}
