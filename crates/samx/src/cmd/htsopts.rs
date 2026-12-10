//! Command-line plumbing shared by `fixmate` and `markdup`: GNU `getopt_long` for a given option
//! string and long-option table, samtools' global options (`sam_opts.c`), and the htslib output
//! mode rules (`sam_open_mode`, `hts_open_format`).

use std::path::PathBuf;

use samx_core::cram_write::CramOptions;
use samx_core::header::{Header, line_tag};
use samx_core::sort::{Input, OpenError, OutKind};

/// Long-option codes of `SAM_OPT_GLOBAL_OPTIONS` (`--input-fmt` is `?`, i.e. rejected).
pub mod code {
    pub const INPUT_FMT_OPTION: u32 = 129;
    pub const OUTPUT_FMT_OPTION: u32 = 131;
    pub const REFERENCE: u32 = 132;
    pub const WRITE_INDEX: u32 = 134;
    pub const VERBOSITY: u32 = 135;
}

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, 0, '@')`
pub const GLOBAL_LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, code::REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

/// One getopt result: an option and its value, or an error with GNU getopt's message.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(u32, Option<String>),
    Bad(String),
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
}

enum Long {
    Found(bool, u32),
    Ambiguous,
    Unknown,
}

fn find_long(table: &[(&str, bool, u32)], name: &str) -> Long {
    if let Some(&(_, a, c)) = table.iter().find(|(n, _, _)| *n == name) {
        return Long::Found(a, c);
    }
    let mut found: Option<(bool, u32)> = None;
    for &(n, a, c) in table {
        if n.starts_with(name) {
            match found {
                None => found = Some((a, c)),
                Some(f) if f == (a, c) => {}
                Some(_) => return Long::Ambiguous,
            }
        }
    }
    match found {
        Some((a, c)) => Long::Found(a, c),
        None => Long::Unknown,
    }
}

/// GNU `getopt_long(argc, argv, short, long)` with argument permutation. `short` uses getopt's
/// syntax (`x:` takes a value). Stops at the first error.
pub fn getopt(args: &[String], short: &str, table: &[(&str, bool, u32)]) -> Parsed {
    getopt_impl(args, short, table, true)
}

/// [`getopt`] for callers that, like GNU getopt's own loop, carry on after an error (`?`):
/// every bad option is an [`Ev::Bad`] and parsing goes on.
pub fn getopt_all(args: &[String], short: &str, table: &[(&str, bool, u32)]) -> Parsed {
    getopt_impl(args, short, table, false)
}

fn getopt_impl(args: &[String], short: &str, table: &[(&str, bool, u32)], stop: bool) -> Parsed {
    let sb = short.as_bytes();
    let short_kind = |ch: char| -> Option<bool> {
        if ch == ':' || !ch.is_ascii() {
            return None;
        }
        let p = sb.iter().position(|&b| b == ch as u8)?;
        Some(sb.get(p + 1) == Some(&b':'))
    };
    let mut events = Vec::new();
    let mut positional = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "--" {
            positional.extend(args[i..].iter().cloned());
            break;
        }
        if let Some(body) = a.strip_prefix("--") {
            let (name, value) = match body.split_once('=') {
                Some((n, v)) => (n, Some(v.to_string())),
                None => (body, None),
            };
            let (takes_arg, c) = match find_long(table, name) {
                Long::Found(t, c) => (t, c),
                Long::Ambiguous => {
                    events.push(Ev::Bad(format!("option '{a}' is ambiguous")));
                    if stop {
                        break;
                    }
                    continue;
                }
                Long::Unknown => {
                    events.push(Ev::Bad(format!("unrecognized option '{a}'")));
                    if stop {
                        break;
                    }
                    continue;
                }
            };
            if takes_arg {
                let v = match value {
                    Some(v) => v,
                    None if i < args.len() => {
                        i += 1;
                        args[i - 1].clone()
                    }
                    None => {
                        events.push(Ev::Bad(format!("option '--{name}' requires an argument")));
                        if stop {
                            break;
                        }
                        continue;
                    }
                };
                events.push(Ev::Opt(c, Some(v)));
            } else if value.is_some() {
                events.push(Ev::Bad(format!(
                    "option '--{name}' doesn't allow an argument"
                )));
                if stop {
                    break;
                }
            } else {
                events.push(Ev::Opt(c, None));
            }
        } else if a.len() > 1 && a.starts_with('-') {
            let chars: Vec<char> = a[1..].chars().collect();
            let mut k = 0;
            let mut bad = None;
            while k < chars.len() {
                let ch = chars[k];
                k += 1;
                match short_kind(ch) {
                    Some(true) => {
                        let value = if k < chars.len() {
                            let v: String = chars[k..].iter().collect();
                            k = chars.len();
                            v
                        } else if i < args.len() {
                            i += 1;
                            args[i - 1].clone()
                        } else {
                            bad = Some(format!("option requires an argument -- '{ch}'"));
                            break;
                        };
                        events.push(Ev::Opt(ch as u32, Some(value)));
                    }
                    Some(false) => events.push(Ev::Opt(ch as u32, None)),
                    None => {
                        let m = format!("invalid option -- '{ch}'");
                        if stop {
                            bad = Some(m);
                            break;
                        }
                        events.push(Ev::Bad(m));
                    }
                }
            }
            if let Some(m) = bad {
                events.push(Ev::Bad(m));
                if stop {
                    break;
                }
            }
        } else {
            positional.push(a.clone());
        }
    }
    Parsed { events, positional }
}

/// samtools' `parse_int_value`: `strtol(…, 10)` that must consume the whole string and fit an
/// `int`.
pub fn parse_int_value(s: &str) -> Option<i32> {
    let t = s.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
    let (neg, digits) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let mut v: i64 = 0;
    for b in digits.bytes() {
        v = v.checked_mul(10)?.checked_add((b - b'0') as i64)?;
    }
    i32::try_from(if neg { -v } else { v }).ok()
}

/// The input reference from `--input-fmt-option reference=` (or `--reference`, which adds that
/// option): the last one wins.
pub fn input_reference(in_opts: &[(String, String)]) -> Option<PathBuf> {
    in_opts
        .iter()
        .rev()
        .find(|(n, _)| n == "reference")
        .map(|(_, v)| PathBuf::from(v))
}

/// htslib `CRAM_OPT_DECODE_MD` from `--input-fmt-option decode_md=N` (the last one wins; on
/// unless it is 0). Off, CRAM records come without generated `MD`/`NM`.
pub fn decode_md(in_opts: &[(String, String)]) -> bool {
    !in_opts
        .iter()
        .rev()
        .find(|(n, _)| n.eq_ignore_ascii_case("decode_md"))
        .is_some_and(|(_, v)| atoi(v) == 0)
}

/// C `atoi` (glibc: `(int) strtol(s, NULL, 10)`, the `long` truncated to 32 bits).
pub fn atoi(s: &str) -> i32 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    let mut overflow = false;
    while i < b.len() && b[i].is_ascii_digit() {
        if !overflow {
            match v
                .checked_mul(10)
                .and_then(|x| x.checked_add((b[i] - b'0') as i64))
            {
                Some(x) => v = x,
                None => overflow = true,
            }
        }
        i += 1;
    }
    let l: i64 = if overflow {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        -v
    } else {
        v
    };
    l as i32
}

/// htslib `hts_opt_add` validation (values are checked, then only `level` and `reference` are
/// used).
pub fn add_fmt_option(opts: &mut Vec<(String, String)>, arg: &str) -> bool {
    let (name, val) = match arg.split_once('=') {
        Some((n, v)) => (n, v.to_string()),
        None => (arg, "1".to_string()),
    };
    let lname = name.to_ascii_lowercase();
    let int_range = |lo: i64, hi: i64| -> bool {
        let t = val.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
        let d = t.strip_prefix(['+', '-']).unwrap_or(t);
        if d.is_empty() || !d.bytes().all(|b| b.is_ascii_digit()) {
            return false;
        }
        match t.parse::<i64>() {
            Ok(v) => v >= lo && v <= hi,
            Err(_) => false,
        }
    };
    let ok = match lname.as_str() {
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
        "fast" | "normal" | "small" | "archive" | "reference" | "version" | "name_prefix"
        | "filter" | "fastq_aux" | "fastq_barcode" | "fastq_rnum" | "fastq_casava"
        | "fastq_name2" | "fastq_umi" | "fastq_umi_regex" | "cache_size" | "block_size" => true,
        _ => {
            eprintln!("[E::hts_opt_add] Unknown option '{name}'");
            false
        }
    };
    if ok {
        opts.push((lname, val));
    }
    ok
}

/// `-O` format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFmt {
    Sam {
        bgzf: bool,
    },
    Bam,
    Cram,
    /// `fastq`/`fq` (or `fasta`/`fa`); a `.gz` form asks for BGZF but `hts_open_format` only
    /// applies that to SAM, so it is the same format.
    Fastx(samx_core::fastq::Kind),
}

/// What `hts_open_format(fn, "w" + letters, fmt)` writes: `hts_open_format` moves `b`/`c` to
/// the end and replaces that letter by `fmt`'s, `hts_hopen` picks the format by the first of
/// `b`, `c`, `f`, `F` in the mode and BGZF by `z`, then an explicit SAM/BAM/FASTQ/FASTA `fmt`
/// overrides the format (compression stays).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Written {
    Sam { bgzf: bool },
    Bam,
    Cram,
    Fastx(samx_core::fastq::Kind, bool),
}

pub fn written_format(letters: &str, fmt: Option<OutFmt>) -> Written {
    use samx_core::fastq::Kind;
    let mut fmt_code = None;
    let mut simple = String::new();
    for c in letters.chars() {
        match c {
            'b' | 'c' => fmt_code = Some(c),
            _ => simple.push(c),
        }
    }
    let mode_c = match fmt {
        None => fmt_code,
        Some(OutFmt::Sam { bgzf }) => bgzf.then_some('z'),
        Some(OutFmt::Bam) => Some('b'),
        Some(OutFmt::Cram) => Some('c'),
        Some(OutFmt::Fastx(Kind::Fastq)) => Some('f'),
        Some(OutFmt::Fastx(Kind::Fasta)) => Some('F'),
    };
    simple.extend(mode_c);
    let z = simple.contains('z');
    let format = if simple.contains('b') {
        Written::Bam
    } else if simple.contains('c') {
        Written::Cram
    } else if simple.contains('f') {
        Written::Fastx(Kind::Fastq, z)
    } else if simple.contains('F') {
        Written::Fastx(Kind::Fasta, z)
    } else {
        Written::Sam { bgzf: z }
    };
    match fmt {
        Some(OutFmt::Sam { .. }) if format != Written::Bam && format != Written::Cram => {
            Written::Sam { bgzf: z }
        }
        Some(OutFmt::Fastx(k)) => Written::Fastx(k, z),
        _ => format,
    }
}

/// htslib `hts_parse_format`: `fmt[,opt[=val]]...`.
pub fn parse_out_format(
    fmt: &mut Option<OutFmt>,
    opts: &mut Vec<(String, String)>,
    s: &str,
) -> bool {
    let (kw, rest) = match s.find(',') {
        Some(p) => (&s[..p], &s[p..]),
        None => (s, ""),
    };
    let kw: String = kw.chars().take(8).collect::<String>().to_ascii_lowercase();
    *fmt = Some(match kw.as_str() {
        "sam" => OutFmt::Sam { bgzf: false },
        "sam.gz" => OutFmt::Sam { bgzf: true },
        "bam" => OutFmt::Bam,
        "cram" => OutFmt::Cram,
        "fastq" | "fq" | "fastq.gz" | "fq.gz" => OutFmt::Fastx(samx_core::fastq::Kind::Fastq),
        "fasta" | "fa" | "fasta.gz" | "fa.gz" => OutFmt::Fastx(samx_core::fastq::Kind::Fasta),
        _ => {
            eprintln!("[E::hts_parse_format] Format '{kw}' not recognised");
            return false;
        }
    });
    rest.split(',')
        .filter(|p| !p.is_empty())
        .all(|part| add_fmt_option(opts, part))
}

/// htslib `find_file_extension` + `sam_open_mode`: the mode letters for `name`'s extension
/// (`None` when the extension is not an alignment format: the mode is left alone).
pub fn mode_from_extension(name: &str) -> Option<&'static str> {
    let name = name.split_once("##idx##").map_or(name, |(f, _)| f);
    let b = name.as_bytes();
    let delim = b.len();
    let at = |i: usize| b.get(i).copied().unwrap_or(0);
    let mut ext = delim;
    while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
        ext -= 1;
    }
    if at(ext) == b'.'
        && ext > 0
        && ((delim - ext == 3 && at(ext + 1) == b'g' && at(ext + 2) == b'z')
            || (delim - ext == 4 && &b[ext + 1..] == b"bgz"))
    {
        ext -= 1;
        while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
            ext -= 1;
        }
    }
    if at(ext) != b'.' || delim - ext > 9 || delim - ext < 3 {
        return None;
    }
    match name[ext + 1..].to_ascii_lowercase().as_str() {
        "bam" => Some("b"),
        "cram" => Some("c"),
        "sam" => Some(""),
        "sam.gz" => Some("z"),
        "fastq" | "fq" => Some("f"),
        "fastq.gz" | "fq.gz" => Some("fz"),
        "fasta" | "fa" => Some("F"),
        "fasta.gz" | "fa.gz" => Some("Fz"),
        _ => None,
    }
}

/// htslib's CRAM writer settings for `hts_open(fn, "wc<digit>")` followed by `opts` (the
/// `--output-fmt-option`s and `--reference`, in the order given). `None` after printing the
/// message for a value samx cannot write.
pub fn cram_options(digit: Option<i32>, opts: &[(String, String)]) -> Option<CramOptions> {
    let mut o = CramOptions::new(digit.map(|d| d.min(9)));
    match o.apply(opts) {
        Ok(()) => Some(o),
        Err(m) => {
            eprintln!("{m}");
            None
        }
    }
}

/// samtools' global options as parsed by `parse_sam_global_opt`.
#[derive(Default)]
pub struct Global {
    pub out_fmt: Option<OutFmt>,
    pub out_opts: Vec<(String, String)>,
    pub in_opts: Vec<(String, String)>,
    pub reference: Option<String>,
    pub nthreads: i32,
    /// `-@` was given: then `-@ 0` means one thread, as in samtools; without it samx uses its
    /// default threads (samx_core::threads).
    pub threads_given: bool,
    pub write_index: bool,
}

impl Global {
    /// Handle global option `c`; `false` is `parse_sam_global_opt` failing (usage error).
    pub fn apply(&mut self, c: u32, optarg: &str) -> bool {
        let ok = match c {
            _ if c == 'O' as u32 => parse_out_format(&mut self.out_fmt, &mut self.out_opts, optarg),
            code::INPUT_FMT_OPTION => add_fmt_option(&mut self.in_opts, optarg),
            code::OUTPUT_FMT_OPTION => add_fmt_option(&mut self.out_opts, optarg),
            code::REFERENCE => {
                self.in_opts.push(("reference".into(), optarg.into()));
                self.out_opts.push(("reference".into(), optarg.into()));
                self.reference = Some(optarg.into());
                true
            }
            _ if c == '@' as u32 => match parse_int_value(optarg) {
                Some(n) => {
                    self.nthreads = n;
                    self.threads_given = true;
                    samx_core::hts_log::set_pool(n > 0);
                    true
                }
                None => {
                    eprintln!("Invalid threads value.");
                    false
                }
            },
            code::WRITE_INDEX => {
                self.write_index = true;
                true
            }
            code::VERBOSITY => {
                match parse_int_value(optarg) {
                    Some(n) => {
                        samx_core::hts_log::set_verbosity(n);
                        true
                    }
                    None => {
                        eprintln!("Invalid verbosity value.");
                        false
                    }
                }
            }
            _ => {
                eprintln!("Unexpected global option.");
                false
            }
        };
        // SAM format with compression enabled implies SAM.bgzf
        if let Some(OutFmt::Sam { bgzf }) = &mut self.out_fmt
            && self.out_opts.iter().any(|(n, _)| n == "level")
        {
            *bgzf = true;
        }
        ok
    }

    /// The input reference (`--input-fmt-option reference=` or `--reference`, last wins).
    /// [`cram_options`] for this command's output (`digit`: the mode's level digit).
    pub fn cram_options(&self, digit: Option<i32>) -> Option<CramOptions> {
        cram_options(digit, &self.out_opts)
    }

    pub fn input_reference(&self) -> Option<PathBuf> {
        input_reference(&self.in_opts)
    }

    /// [`decode_md`] from this command's `--input-fmt-option`s.
    pub fn decode_md(&self) -> bool {
        decode_md(&self.in_opts)
    }

    /// `sam_open_format(path, "r", &ga.in)` and `sam_hdr_read` for a record reader: the input
    /// reference (`reference=` / `--reference`) and `decode_md` applied.
    pub fn open_input(&self, path: &str, threads: usize) -> Result<(Input, Header), OpenError> {
        let (mut input, header) = Input::open(path, self.input_reference(), threads)?;
        input.set_decode_md(self.decode_md());
        Ok((input, header))
    }

    /// Output kind and compression level for `hts_open_format(fn, mode, &ga.out)` where `mode`
    /// is `w<letters>[<digit>]`: `letters` are the format letters (`b`, `c`, `z` or none),
    /// `digit` an optional level from the mode. `Err` names the unsupported format.
    pub fn out_kind(
        &self,
        letters: &str,
        digit: Option<i32>,
    ) -> Result<(OutKind, i32), &'static str> {
        let kind = match written_format(letters, self.out_fmt) {
            Written::Bam => OutKind::Bam,
            Written::Cram => OutKind::Cram,
            Written::Fastx(k, z) => OutKind::Fastx(k, z),
            Written::Sam { bgzf: true } => OutKind::SamGz,
            Written::Sam { bgzf: false } => OutKind::Sam,
        };
        let mut level = digit.map_or(-1, |d| d.min(9));
        if let Some((_, v)) = self.out_opts.iter().rev().find(|(n, _)| n == "level") {
            level = v.trim().parse().unwrap_or(level);
        }
        Ok((kind, level))
    }

    /// Threads for samx's BGZF reader and writer, `(read, write)`. With `-@ N` both get samtools'
    /// pool (it attaches one for any `N > 0`). Without `-@`, samx still uses a few threads
    /// ([`samx_core::threads::default_extra`]) where the result is the same as single-threaded
    /// samtools: decoding the input and compressing BAM. SAM and BGZF SAM output stay on one
    /// thread, as htslib's threaded SAM writer and index amending differ from its plain path.
    pub fn io_threads(&self, kind: OutKind) -> (usize, usize) {
        if self.nthreads > 0 {
            let n = (self.nthreads as usize).max(2);
            return (n, n);
        }
        if self.threads_given {
            return (1, 1);
        }
        // As `-@ default_extra()`, so the total stays at min(4, cores) busy threads.
        let n = match samx_core::threads::default_extra() {
            0 => 1,
            e => e.max(2),
        };
        (
            n,
            if matches!(kind, OutKind::Bam | OutKind::Cram) {
                n
            } else {
                1
            },
        )
    }
}

/// `sam_hdr_find_tag_hd(h, "SO")`: the SO value of the first `@HD` line.
pub fn hd_so(header: &Header) -> Option<Vec<u8>> {
    let line = header
        .text()
        .split(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
        .find(|l| l.starts_with(b"@HD\t") || *l == b"@HD")?;
    line_tag(line, b"SO").map(<[u8]>::to_vec)
}

/// htslib writes a parsed header from its records, where the first `@HD` line sits at the top
/// (`sam_hrecs_global_list_add`). `fixmate` and `markdup` parse the header (looking up `SO`),
/// so their output has it there.
pub fn hd_to_top(header: &mut Header) -> std::io::Result<()> {
    let text = header.text();
    let lines: Vec<&[u8]> = text.split_inclusive(|&b| b == b'\n').collect();
    let is_hd = |l: &[u8]| {
        let l = l.strip_suffix(b"\n").unwrap_or(l);
        l.starts_with(b"@HD\t") || l == b"@HD"
    };
    match lines.iter().position(|l| is_hd(l)) {
        None | Some(0) => Ok(()),
        Some(i) => {
            let mut out = Vec::with_capacity(text.len() + 1);
            out.extend_from_slice(lines[i]);
            if !out.ends_with(b"\n") {
                out.push(b'\n');
            }
            for (j, l) in lines.iter().enumerate() {
                if j != i {
                    out.extend_from_slice(l);
                }
            }
            header.set_text(out)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(a: &[&str], short: &str) -> Parsed {
        let long: Vec<(&str, bool, u32)> = GLOBAL_LONG
            .iter()
            .copied()
            .chain([("no-PG", false, 1)])
            .collect();
        getopt(
            &a.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            short,
            &long,
        )
    }

    #[test]
    fn options() {
        let r = p(&["in", "-rpz", "pos", "--no", "out", "-@2"], "rpcmMO:@:uz:");
        assert_eq!(r.positional, vec!["in", "out"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('r' as u32, None),
                Ev::Opt('p' as u32, None),
                Ev::Opt('z' as u32, Some("pos".into())),
                Ev::Opt(1, None),
                Ev::Opt('@' as u32, Some("2".into())),
            ]
        );
        assert!(matches!(p(&["-q"], "r").events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["-:"], "r:").events[..], [Ev::Bad(_)]));
    }

    #[test]
    fn atoi_like_c() {
        assert_eq!(atoi("12abc"), 12);
        assert_eq!(atoi("  -5"), -5);
        assert_eq!(atoi("x"), 0);
        assert_eq!(atoi("4294967297"), 1);
        assert_eq!(atoi("99999999999999999999"), -1);
    }
}
