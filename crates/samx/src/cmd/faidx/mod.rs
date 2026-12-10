//! `samx faidx`: a port of samtools 1.25 `faidx_core` (faidx.c) on top of `samx_core::faidx`.

mod getopt;

use std::fs::File;
use std::io::{self, BufWriter, Read, Write};

use anyhow::Result;
use samx_core::faidx::bgzf::{Writer, gzi_bytes};
use samx_core::faidx::index::{Format, POS_MAX, set_verbosity};
use samx_core::faidx::{Faidx, build3, write_file};

use getopt::{Ev, code};

const DEFAULT_FASTA_LINE_LEN: i64 = 60;

const OPTIONS_HELP: &str =
    "  -c, --continue           Continue after trying to retrieve missing region.
  -r, --region-file FILE   File of regions.  Format is chr:from-to. One per line.
  -i, --reverse-complement Reverse complement sequences.
      --mark-strand TYPE   Add strand indicator to sequence name
                           TYPE = rc   for /rc on negative strand (default)
                                  no   for no strand indicator
                                  sign for (+) / (-)
                                  custom,<pos>,<neg> for custom indicator
";

/// samtools' `usage()` for `faidx` (`fastq == false`) or `fqidx`.
fn usage_text(fastq: bool) -> String {
    let (tool, file_type, index_name) = if fastq {
        ("fqidx <file.fq|file.fq.gz>", "FASTQ", "file.fq")
    } else {
        ("faidx <file.fa|file.fa.gz>", "FASTA", "file.fa")
    };
    let mut s = String::new();
    s.push_str(&format!("Usage: samtools {tool} [<reg> [...]]\n"));
    s.push_str("Option: \n");
    s.push_str(&format!(
        "  -o, --output FILE        Write {file_type} to file.\n"
    ));
    s.push_str(&format!(
        "  -n, --length INT         Length of {file_type} sequence line. [60]\n"
    ));
    s.push_str(OPTIONS_HELP);
    s.push_str(&format!(
        "      --fai-idx      FILE  name of the index file (default {index_name}.fai).\n"
    ));
    s.push_str(&format!(
        "      --gzi-idx      FILE  name of compressed file index (default {index_name}.gz.gzi).\n"
    ));
    if !fastq {
        s.push_str("  -f, --fastq              File and index in FASTQ format.\n");
    }
    s.push_str("  -h, --help               This message.\n");
    s.push_str(
        "      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
  -@, --threads INT
               Number of additional threads to use [0]
      --write-index
               Automatically index the output files [off]

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
",
    );
    s
}

fn usage(to_stdout: bool, fastq: bool) -> u8 {
    let text = usage_text(fastq);
    if to_stdout {
        let mut o = io::stdout().lock();
        let _ = o.write_all(text.as_bytes());
        let _ = o.flush();
        0
    } else {
        eprint!("{text}");
        1
    }
}

/// C `strtol(s, NULL, 10)` (saturating).
fn strtol(s: &str) -> i64 {
    parse_long(s).0
}

/// C `strtol`: value, and whether the whole string was consumed with at least one digit.
fn parse_long(s: &str) -> (i64, bool) {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let start = i;
    let mut v: i128 = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        v = (v * 10 + i128::from(b[i] - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    if i == start {
        return (0, false);
    }
    let v = if neg { -v } else { v };
    let v = v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64;
    (v, i == b.len())
}

/// samtools `parse_int_value`.
fn parse_int_value(s: &str) -> Option<i32> {
    let (v, whole) = parse_long(s);
    if !whole {
        return None;
    }
    i32::try_from(v).ok()
}

const KNOWN_FMT_OPTIONS: &[&str] = &[
    "decode_md",
    "verbosity",
    "seqs_per_slice",
    "bases_per_slice",
    "slices_per_container",
    "embed_ref",
    "no_ref",
    "pos_delta",
    "ignore_md5",
    "use_bzip2",
    "use_rans",
    "use_lzma",
    "use_tok",
    "use_fqz",
    "use_arith",
    "fast",
    "normal",
    "small",
    "archive",
    "reference",
    "version",
    "multi_seq_per_slice",
    "nthreads",
    "cache_size",
    "required_fields",
    "lossy_names",
    "name_prefix",
    "store_md",
    "store_nm",
    "block_size",
    "level",
    "filter",
    "fastq_aux",
    "fastq_barcode",
    "fastq_rnum",
    "fastq_casava",
    "fastq_name2",
    "fastq_umi",
    "fastq_umi_regex",
    "remove_ur",
];

/// `hts_opt_add` for an output-format option. Returns the compression level if `arg` is `level`.
/// Value validation is exact for `level` and not performed for the CRAM-only options.
fn add_fmt_option(arg: &str) -> Result<Option<i32>, ()> {
    // htslib's own checks (and their `[E::...]` lines) first.
    if !super::htsopts::add_fmt_option(&mut Vec::new(), arg) {
        return Err(());
    }
    let (name, val) = match arg.split_once('=') {
        Some((n, v)) => (n, v),
        None => (arg, "1"),
    };
    if name == "level" || name == "LEVEL" {
        // get_int(val, -1, INT_MAX): strtol must consume the whole value (an empty one is 0).
        let (v, whole) = if val.is_empty() {
            (0, true)
        } else {
            parse_long(val)
        };
        if !whole || !(-1..=i64::from(i32::MAX)).contains(&v) {
            return Err(());
        }
        return Ok(Some(v as i32));
    }
    if KNOWN_FMT_OPTIONS
        .iter()
        .any(|k| *k == name || k.to_ascii_uppercase() == name)
    {
        return Ok(None);
    }
    Err(())
}

/// The complement table of `faidx.c` (`comp_base`): IUPAC codes complement, case is kept,
/// everything else maps to itself.
fn comp(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'B' => b'V',
        b'C' => b'G',
        b'D' => b'H',
        b'G' => b'C',
        b'H' => b'D',
        b'K' => b'M',
        b'M' => b'K',
        b'R' => b'Y',
        b'T' | b'U' => b'A',
        b'V' => b'B',
        b'Y' => b'R',
        b'a' => b't',
        b'b' => b'v',
        b'c' => b'g',
        b'd' => b'h',
        b'g' => b'c',
        b'h' => b'd',
        b'k' => b'm',
        b'm' => b'k',
        b'r' => b'y',
        b't' | b'u' => b'a',
        b'v' => b'b',
        b'y' => b'r',
        other => other,
    }
}

fn reverse_complement(s: &mut [u8]) {
    s.reverse();
    for c in s.iter_mut() {
        *c = comp(*c);
    }
}

struct IdxEntry {
    name: Vec<u8>,
    seq_offset: u64,
    seq_length: u64,
    qual_offset: u64,
    line_length: u64,
}

struct Out {
    w: Writer,
    write_index: bool,
    idx: Vec<IdxEntry>,
    idx_format: Format,
    offset: u64,
}

struct Params<'a> {
    ignore: bool,
    length: i64,
    rev: bool,
    pos_strand: &'a [u8],
    neg_strand: &'a [u8],
    format: Format,
}

fn show(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn write_line(
    fai: &Faidx,
    out: &mut Out,
    line: &[u8],
    name: &[u8],
    ignore: bool,
    length: i64,
    seq_len: i64,
) -> i32 {
    if seq_len < 0 {
        eprintln!("[faidx] Failed to fetch sequence in {}", show(name));
        return if ignore && seq_len == -2 { 0 } else { -1 };
    } else if seq_len == 0 {
        eprintln!("[faidx] Zero length sequence: {}", show(name));
    } else if let Some((_, beg, end)) = fai.parse_region(name)
        && end < POS_MAX
        && seq_len != end.wrapping_sub(beg)
    {
        eprintln!("[faidx] Truncated sequence: {}", show(name));
    }
    let mut i: i64 = 0;
    while i < seq_len {
        let len = if i.saturating_add(length) < seq_len {
            length
        } else {
            seq_len - i
        };
        let (a, b) = (i as usize, (i + len) as usize);
        if let Err(e) = out
            .w
            .write_all(&line[a..b])
            .and_then(|()| out.w.write_all(b"\n"))
        {
            eprintln!("samtools faidx: failed to write output: {e}");
            return -1;
        }
        i = i.saturating_add(length);
    }
    0
}

fn fetch_result(r: Result<Vec<u8>, samx_core::faidx::FetchError>) -> (Vec<u8>, i64) {
    match r {
        Ok(v) => {
            let l = v.len() as i64;
            (v, l)
        }
        Err(e) => (Vec::new(), e.code()),
    }
}

/// `write_output`: returns true for EXIT_SUCCESS.
fn write_output(fai: &mut Faidx, out: &mut Out, name: &[u8], p: &Params) -> bool {
    let fastq = p.format == Format::Fastq;
    let mut wrap_len = p.length;
    if wrap_len < 0 {
        wrap_len = fai.line_length(name);
    }
    if wrap_len <= 0 {
        wrap_len = POS_MAX;
    }

    let (mut seq, mut seq_len) = fetch_result(fai.fetch(name));
    if p.rev && seq_len > 0 {
        reverse_complement(&mut seq);
    }

    let mut hdr = vec![if fastq { b'@' } else { b'>' }];
    hdr.extend_from_slice(name);
    hdr.extend_from_slice(if p.rev { p.neg_strand } else { p.pos_strand });
    hdr.push(b'\n');
    let idx_name = out.write_index.then(|| hdr[1..hdr.len() - 1].to_vec());
    if out.w.write_all(&hdr).is_err() {
        eprintln!("[faidx] Failed to write buffer.");
        return false;
    }

    if write_line(fai, out, &seq, name, p.ignore, wrap_len, seq_len) < 0 {
        return false;
    }

    let seq_sz = seq_len
        .wrapping_add(seq_len / wrap_len)
        .wrapping_add(i64::from(seq_len % wrap_len != 0)) as u64;

    if fastq {
        let (mut qual, ql) = fetch_result(fai.fetch_qual(name));
        seq_len = ql;
        if p.rev && seq_len > 0 {
            qual.reverse();
        }
        if out.w.write_all(b"+\n").is_err() {
            eprintln!("[faidx] Failed to write buffer");
            return false;
        }
        if write_line(fai, out, &qual, name, p.ignore, wrap_len, seq_len) < 0 {
            return false;
        }
    }

    if out.write_index {
        let seq_offset = out.offset.wrapping_add(hdr.len() as u64);
        let mut e = IdxEntry {
            name: idx_name.unwrap_or_default(),
            seq_offset,
            seq_length: seq_len as u64,
            qual_offset: 0,
            line_length: (if seq_len < wrap_len {
                seq_len
            } else {
                wrap_len
            }) as u64,
        };
        if out.idx_format == Format::Fasta {
            out.offset = e.seq_offset.wrapping_add(seq_sz);
        } else {
            e.qual_offset = e.seq_offset.wrapping_add(seq_sz).wrapping_add(2);
            out.offset = e.qual_offset.wrapping_add(seq_sz);
        }
        out.idx.push(e);
    }
    true
}

/// `read_regions_from_file`: returns true for EXIT_SUCCESS (an empty file is a failure).
fn read_regions(fai: &mut Faidx, out: &mut Out, data: &[u8], p: &Params) -> bool {
    let mut ret = false;
    let mut rest = data;
    while !rest.is_empty() {
        let (line, next) = match rest.iter().position(|&b| b == b'\n') {
            Some(i) => (&rest[..i], &rest[i + 1..]),
            None => (rest, &rest[rest.len()..]),
        };
        rest = next;
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        ret = write_output(fai, out, line, p);
        if !ret {
            break;
        }
    }
    ret
}

/// `writeindex`: the `.fai` (and `.gzi`) of the output file.
fn write_index(out: &mut Out, output_file: &str, bgzf: bool) -> bool {
    let fainame = format!("{output_file}.fai");
    let mut text = Vec::new();
    for e in &out.idx {
        text.extend_from_slice(&e.name);
        if out.idx_format == Format::Fasta {
            let _ = writeln!(
                text,
                "\t{}\t{}\t{}\t{}",
                e.seq_length,
                e.seq_offset,
                e.line_length,
                e.line_length.wrapping_add(1)
            );
        } else {
            let _ = writeln!(
                text,
                "\t{}\t{}\t{}\t{}\t{}",
                e.seq_length,
                e.seq_offset,
                e.line_length,
                e.line_length.wrapping_add(1),
                e.qual_offset
            );
        }
    }
    let mut ok = true;
    if File::create(&fainame)
        .and_then(|mut f| f.write_all(&text))
        .is_err()
    {
        eprintln!("[faidx] Failed to create index file for output.");
        return false;
    }
    if bgzf {
        let gzi_ok = out.w.flush().is_ok()
            && out
                .w
                .gzi()
                .map(|g| write_file(format!("{output_file}.gzi"), &gzi_bytes(g)).is_ok())
                .unwrap_or(false);
        if !gzi_ok {
            eprintln!("[faidx] Failed to create index gzi file for output.");
            ok = false;
        }
    }
    ok
}

pub fn run(argv: &[String]) -> Result<u8> {
    Ok(run_inner(argv, false))
}

/// `samx fqidx`: `faidx` with FASTQ as the default format (samtools `fqidx_main`).
pub fn run_fqidx(argv: &[String]) -> Result<u8> {
    Ok(run_inner(argv, true))
}

fn run_inner(argv: &[String], fqidx: bool) -> u8 {
    let parsed = getopt::parse(argv);

    let mut ignore_error = false;
    let mut rev = false;
    let mut line_len: i64 = -DEFAULT_FASTA_LINE_LEN;
    let mut output_file: Option<String> = None;
    let mut region_file: Option<String> = None;
    let mut pos_strand: Vec<u8> = Vec::new();
    let mut neg_strand: Vec<u8> = b"/rc".to_vec();
    let mut fai_name: Option<String> = None;
    let mut gzi_name: Option<String> = None;
    let mut format = if fqidx { Format::Fastq } else { Format::Fasta };
    let mut isbgzip = false;
    let mut write_idx = false;
    let mut level: Option<i32> = None;

    for ev in &parsed.events {
        let (c, arg) = match ev {
            Ev::Bad(msg) => {
                if let Some(m) = msg {
                    match m.strip_prefix("faidx:") {
                        Some(rest) if fqidx => eprintln!("fqidx:{rest}"),
                        _ => eprintln!("{m}"),
                    }
                }
                return usage(false, format == Format::Fastq);
            }
            Ev::Opt(c, a) => (*c, a.as_deref().unwrap_or("")),
        };
        match c {
            c if c == 'o' as u32 => {
                output_file = Some(arg.to_string());
                if let Some(dot) = arg.rfind('.') {
                    let ext = &arg[dot..];
                    if ext == ".gz" || ext == ".bgz" || ext == ".bgzf" {
                        isbgzip = true;
                    }
                }
            }
            c if c == 'n' as u32 => {
                line_len = strtol(arg);
                if line_len < 0 {
                    eprintln!(
                        "[faidx] bad line length '{arg}', using default:{DEFAULT_FASTA_LINE_LEN}"
                    );
                    line_len = DEFAULT_FASTA_LINE_LEN;
                }
            }
            c if c == 'c' as u32 => ignore_error = true,
            c if c == 'r' as u32 => region_file = Some(arg.to_string()),
            c if c == 'f' as u32 => format = Format::Fastq,
            c if c == 'i' as u32 => rev = true,
            c if c == 'h' as u32 => return usage(true, format == Format::Fastq),
            code::MARK_STRAND => match arg {
                "no" => {
                    pos_strand = Vec::new();
                    neg_strand = Vec::new();
                }
                "sign" => {
                    pos_strand = b"(+)".to_vec();
                    neg_strand = b"(-)".to_vec();
                }
                "rc" => {
                    pos_strand = Vec::new();
                    neg_strand = b"/rc".to_vec();
                }
                _ if arg.starts_with("custom,") => {
                    let rest = &arg.as_bytes()["custom,".len()..];
                    let comma = rest.iter().position(|&b| b == b',').unwrap_or(rest.len());
                    pos_strand = rest[..comma].to_vec();
                    neg_strand = if comma < rest.len() {
                        rest[comma + 1..].to_vec()
                    } else {
                        Vec::new()
                    };
                }
                _ => {
                    eprintln!("[faidx] Unknown --mark-strand option \"{arg}\"");
                    return usage(false, format == Format::Fastq);
                }
            },
            code::FAI_IDX => fai_name = Some(arg.to_string()),
            code::GZI_IDX => gzi_name = Some(arg.to_string()),
            code::WRITE_INDEX => write_idx = true,
            code::VERBOSITY => match parse_int_value(arg) {
                Some(v) => {
                    set_verbosity(v);
                    samx_core::hts_log::set_verbosity(v);
                }
                None => {
                    eprintln!("Invalid verbosity value.");
                    eprintln!("[faidx] Invalid option \"{arg}\"");
                    return 1;
                }
            },
            code::OUTPUT_FMT_OPTION => match add_fmt_option(arg) {
                Ok(l) => {
                    if level.is_none() {
                        level = l;
                    }
                }
                Err(()) => {
                    eprintln!("[faidx] Invalid option \"{arg}\"");
                    return 1;
                }
            },
            c if c == '@' as u32 => {
                if parse_int_value(arg).is_none() {
                    eprintln!("Invalid threads value.");
                    eprintln!("[faidx] Invalid option \"{arg}\"");
                    return 1;
                }
            }
            _ => return usage(false, format == Format::Fastq),
        }
    }

    let pos = parsed.positional;
    if pos.is_empty() {
        return usage(true, format == Format::Fastq);
    }
    let input = &pos[0];

    if pos.len() == 1 && region_file.is_none() {
        if output_file.is_some() && fai_name.is_none() {
            fai_name = output_file.clone();
        }
        if build3(input, fai_name.as_deref(), gzi_name.as_deref()).is_err() {
            let fai_shown = fai_name.clone().unwrap_or_else(|| format!("{input}.fai"));
            match &gzi_name {
                Some(g) => eprintln!(
                    "[faidx] Could not build fai index {fai_shown} or compressed index {g}"
                ),
                None => eprintln!("[faidx] Could not build fai index {fai_shown}"),
            }
            return 1;
        }
        return 0;
    }

    let mut fai = match Faidx::load3(input, fai_name.as_deref(), gzi_name.as_deref(), format) {
        Ok(f) => f,
        Err(()) => {
            let fai_shown = fai_name.clone().unwrap_or_else(|| format!("{input}.fai"));
            match &gzi_name {
                Some(g) => eprintln!(
                    "[faidx] Could not load fai index {fai_shown} or compressed index {g}"
                ),
                None => eprintln!("[faidx] Could not load fai index {fai_shown}"),
            }
            return 1;
        }
    };

    let mut idx_format = Format::Fasta;
    let mut writer = if let Some(of) = &output_file {
        if of == input {
            eprintln!("[faidx] Same input/output : {of}");
            return 1;
        }
        let lvl = if isbgzip { level.unwrap_or(4) } else { 0 };
        if isbgzip && lvl < 0 {
            eprintln!("[faidx] Cannot open \"{of}\" for writing :Invalid argument.");
            return 1;
        }
        let file = if of == "-" {
            Ok(Box::new(BufWriter::new(io::stdout())) as Box<dyn Write>)
        } else {
            File::create(of)
                .map(|f| Box::new(BufWriter::with_capacity(1 << 16, f)) as Box<dyn Write>)
        };
        match file {
            Err(e) => {
                let msg = e.to_string();
                let msg = msg.split(" (os error").next().unwrap_or("").to_string();
                eprintln!("[faidx] Cannot open \"{of}\" for writing :{msg}.");
                return 1;
            }
            Ok(sink) => {
                if write_idx {
                    idx_format = format;
                }
                if isbgzip {
                    // htslib builds "w%d" and reads back the first digit.
                    let digit = lvl.to_string().as_bytes()[0] - b'0';
                    Writer::bgzf(sink, digit, write_idx)
                } else {
                    Writer::plain(sink)
                }
            }
        }
    } else {
        Writer::plain(Box::new(BufWriter::with_capacity(1 << 16, io::stdout())))
    };
    // `-o` file being written while `of` equals stdout name is handled above.
    let mut out = Out {
        w: std::mem::replace(&mut writer, Writer::plain(Box::new(io::sink()))),
        write_index: write_idx,
        idx: Vec::new(),
        idx_format,
        offset: 0,
    };

    let params = Params {
        ignore: ignore_error,
        length: line_len,
        rev,
        pos_strand: &pos_strand,
        neg_strand: &neg_strand,
        format,
    };

    let mut skip_regions = false;
    if let Some(rf) = &region_file {
        let data: io::Result<Vec<u8>> = if rf == "-" {
            let mut v = Vec::new();
            io::stdin().lock().read_to_end(&mut v).map(|_| v)
        } else {
            std::fs::read(rf)
        };
        match data {
            Ok(d) => {
                if !read_regions(&mut fai, &mut out, &d, &params) {
                    skip_regions = true;
                }
            }
            Err(_) => {
                eprintln!("[faidx] Failed to open \"{rf}\" for reading.");
                skip_regions = true;
            }
        }
    }
    let mut status_ok = false;
    if !skip_regions {
        status_ok = true;
        for name in &pos[1..] {
            if !status_ok {
                break;
            }
            status_ok = write_output(&mut fai, &mut out, name.as_bytes(), &params);
        }
        if out.w.flush().is_err() {
            eprintln!("samtools faidx: Failed to flush output");
            status_ok = false;
        }
    }

    if write_idx
        && let Some(of) = &output_file
        && !write_index(&mut out, of, isbgzip)
    {
        eprintln!("samtools faidx: Failed to create index");
        status_ok = false;
    }
    if out.w.close().is_err() {
        eprintln!("samtools faidx: Failed to close output");
        status_ok = false;
    }
    u8::from(!status_ok)
}
