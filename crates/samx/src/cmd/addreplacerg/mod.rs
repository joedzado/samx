//! `samx addreplacerg`: a port of samtools 1.25 `main_addreplacerg` (`bam_addrprg.c`).
//!
//! Records are read and written raw (the reader and writer of `samx sort`); only their `RG` tag
//! changes. Header edits follow htslib's header-record functions (`sam_hdr_add_lines`,
//! `sam_hdr_remove_line_id`, `sam_hdr_remove_except`), which rebuild the text with `@HD` first.

use std::io::{BufWriter, Write};

use anyhow::Result;
use samx_core::header::{Header, line_tag};
use samx_core::index::IdxFormat;
use samx_core::sort::record::ReadError;
use samx_core::sort::{Input, OpenError, OutKind, errno_text};

use super::calmd::out::RecOut;
use super::htsopts::{self, Ev, Global};
use super::rawbam as rb;

const USAGE: &str = "\
Usage: samtools addreplacerg [options] [-r <@RG line> | -R <existing id>] [-m orphan_only|overwrite_all] [-o <output.bam>] <input.bam>

Options:
  -m MODE   Set the mode of operation from one of overwrite_all, orphan_only [overwrite_all]
  -o FILE   Where to write output to [stdout]
  -r STRING @RG line text
  -R STRING ID of @RG line in existing header to use
  -u        Output uncompressed data
  -w        Overwrite an existing @RG line
  --no-PG   Do not add a PG line
      --input-fmt FORMAT[,OPT[=VAL]]...
               Specify input format (SAM, BAM, CRAM)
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
      --write-index
               Automatically index the output files [off]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

const NO_PG: u32 = 1;
const INPUT_FMT: u32 = 128;

fn print_error(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools addreplacerg: {msg}");
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    OverwriteAll,
    OrphanOnly,
}

/// `basic_unescape`: `\\` and `\t`; anything else after a backslash is an error.
fn basic_unescape(s: &str) -> Option<Vec<u8>> {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'\\' {
            i += 1;
            match b.get(i) {
                None => {
                    eprintln!("[basic_unescape] Unterminated escape sequence.");
                    return None;
                }
                Some(b'\\') => out.push(b'\\'),
                Some(b't') => out.push(b'\t'),
                Some(b'n') => {
                    eprintln!("[basic_unescape] \\n in escape sequence is not supported.");
                    return None;
                }
                Some(_) => {
                    eprintln!("[basic_unescape] Unsupported escape sequence.");
                    return None;
                }
            }
        } else {
            out.push(b[i]);
        }
        i += 1;
    }
    Some(out)
}

/// `get_rg_id`: the text after the first `\tID:` up to the next tab. The line ends at a NUL, as
/// a C string.
fn get_rg_id(line: &[u8]) -> Option<Vec<u8>> {
    let line = line
        .iter()
        .position(|&b| b == 0)
        .map_or(line, |p| &line[..p]);
    let at = line.windows(4).position(|w| w == b"\tID:")? + 4;
    let rest = &line[at..];
    Some(
        rest.iter()
            .position(|&b| b == b'\t')
            .map_or(rest, |p| &rest[..p])
            .to_vec(),
    )
}

/// The `-r` text after `basic_unescape`: its ID and the line (a C string, so cut at a NUL).
/// `None` when it does not unescape or has no ID.
fn parse_rg_line(line: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let un = basic_unescape(&String::from_utf8_lossy(line))?;
    let id = get_rg_id(&un)?;
    let end = un.iter().position(|&b| b == 0).unwrap_or(un.len());
    Some((id, un[..end].to_vec()))
}

/// Lines of the header text (without `\n`).
fn lines(text: &[u8]) -> Vec<&[u8]> {
    text.split_inclusive(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\n").unwrap_or(l))
        .collect()
}

fn is_rg(l: &[u8]) -> bool {
    l.starts_with(b"@RG\t") || l == b"@RG"
}

/// The index (among all lines) of the `@RG` line htslib's ID hash holds for `id` (the first).
fn find_rg(text: &[u8], id: &[u8]) -> Option<usize> {
    lines(text)
        .iter()
        .position(|l| is_rg(l) && line_tag(l, b"ID") == Some(id))
}

/// `sam_hdr_add_lines(h, text)` without the hashes' side effects: the header lines `text` adds,
/// or `None` where htslib fails. `sam_hrecs_parse_lines` (each line `@` + two letters, then
/// tab-separated `XX:value` fields, or a comment) and `sam_hrecs_update_hashes` (`@SQ` needs SN,
/// a positive LN given once and a name not already in the header; `@RG` and `@PG` need ID).
/// Like htslib, a fragment of three bytes or fewer after the last line is dropped.
fn parse_added<'a>(text: &'a [u8], header: &[u8]) -> Option<Vec<&'a [u8]>> {
    let len = text.len();
    if len < 3 {
        return (len == 0).then(Vec::new);
    }
    let mut sq_names: Vec<&[u8]> = lines(header)
        .into_iter()
        .filter(|l| l.starts_with(b"@SQ\t"))
        .filter_map(|l| line_tag(l, b"SN"))
        .collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < len - 3 {
        let h = &text[i..];
        if h[0] != b'@'
            || !h[1].is_ascii_alphabetic()
            || !h[2].is_ascii_alphabetic()
            || h[3] == b'\n'
        {
            return None;
        }
        let ty = &h[1..3];
        let end = h.iter().position(|&b| b == b'\n').unwrap_or(h.len());
        let line = &h[..end];
        let body = &line[3..];
        let fields: Vec<&[u8]> = if ty == b"CO" {
            if body.first() != Some(&b'\t') {
                return None;
            }
            Vec::new()
        } else {
            if body.first() != Some(&b'\t') {
                return None;
            }
            let fields: Vec<&[u8]> = body[1..].split(|&b| b == b'\t').collect();
            if fields.iter().any(|f| f.len() < 3 || f[2] != b':') {
                return None;
            }
            fields
        };
        let tag = |k: &[u8]| fields.iter().find(|f| &f[..2] == k).map(|f| &f[3..]);
        match ty {
            b"SQ" => {
                let name = fields
                    .iter()
                    .rev()
                    .find(|f| f.starts_with(b"SN"))
                    .map(|f| &f[3..])?;
                let mut ln: Option<i64> = None;
                for f in fields.iter().filter(|f| f.starts_with(b"LN")) {
                    let v = strtoll(&f[3..]);
                    if ln.is_some_and(|x| x != v) {
                        return None;
                    }
                    ln = Some(v);
                }
                if ln.is_none_or(|v| v <= 0) || sq_names.contains(&name) {
                    return None;
                }
                sq_names.push(name);
            }
            b"RG" | b"PG" => {
                tag(b"ID")?;
            }
            _ => {}
        }
        out.push(line);
        i += end + 1;
    }
    Some(out)
}

/// C `strtoll(s, NULL, 10)`: optional blanks and sign, then digits (saturating).
fn strtoll(s: &[u8]) -> i64 {
    let s = s.trim_ascii_start();
    let (neg, d) = match s.first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    let mut v: i64 = 0;
    for &c in d.iter().take_while(|c| c.is_ascii_digit()) {
        v = v.saturating_mul(10).saturating_add(i64::from(c - b'0'));
    }
    if neg { -v } else { v }
}

fn set_lines(h: &mut Header, ls: &[&[u8]]) -> std::io::Result<()> {
    let mut text = Vec::new();
    for l in ls {
        text.extend_from_slice(l);
        text.push(b'\n');
    }
    h.set_text(text)
}

pub fn run(args: &[String]) -> Result<u8> {
    if args.is_empty() {
        // samtools prints the usage on stdout but still fails: cleanup_state(NULL) is false.
        let _ = std::io::stdout().write_all(USAGE.as_bytes());
        let _ = std::io::stdout().flush();
        return Ok(1);
    }
    let long: Vec<(&str, bool, u32)> = htsopts::GLOBAL_LONG
        .iter()
        .map(|&(n, a, c)| {
            if n == "input-fmt" {
                (n, a, INPUT_FMT)
            } else {
                (n, a, c)
            }
        })
        .chain([("no-PG", false, NO_PG)])
        .collect();
    let parsed = htsopts::getopt(args, "r:R:m:o:O:h@:uw", &long);
    let mut rg_line: Option<Vec<u8>> = None;
    let mut rg_id: Option<Vec<u8>> = None;
    let mut mode = Mode::OverwriteAll;
    let mut out_name: Option<String> = None;
    let (mut no_pg, mut uncompressed, mut overwrite_hdr_rg) = (false, false, false);
    let mut ga = Global::default();
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("addreplacerg: {m}");
                eprint!("{USAGE}");
                return Ok(1);
            }
        };
        match c {
            NO_PG => no_pg = true,
            INPUT_FMT => {
                let (mut f, mut o) = (None, Vec::new());
                if !htsopts::parse_out_format(&mut f, &mut o, &optarg) {
                    eprint!("{USAGE}");
                    return Ok(1);
                }
            }
            _ => match char::from_u32(c).unwrap_or('\0') {
                'r' => {
                    let line = rg_line.get_or_insert_with(Vec::new);
                    let b = optarg.as_bytes();
                    if line.is_empty() {
                        // samtools' test: `strlen < 3 || (o[0] != '@' && o[1] != 'R' && o[2] != 'G')`.
                        if b.len() < 3 || (b[0] != b'@' && b[1] != b'R' && b[2] != b'G') {
                            line.extend_from_slice(b"@RG\t");
                        }
                    } else {
                        line.push(b'\t');
                    }
                    line.extend_from_slice(b);
                }
                'R' => rg_id = Some(optarg.into_bytes()),
                'm' => match optarg.as_str() {
                    "overwrite_all" => mode = Mode::OverwriteAll,
                    "orphan_only" => mode = Mode::OrphanOnly,
                    _ => {
                        eprint!("{USAGE}");
                        return Ok(1);
                    }
                },
                'o' => out_name = Some(optarg),
                'h' => {
                    let _ = std::io::stdout().write_all(USAGE.as_bytes());
                    let _ = std::io::stdout().flush();
                    return Ok(1);
                }
                'u' => uncompressed = true,
                'w' => overwrite_hdr_rg = true,
                _ => {
                    if !ga.apply(c, &optarg) {
                        eprint!("{USAGE}");
                        return Ok(1);
                    }
                }
            },
        }
    }
    // An empty `-r ""` leaves an empty line, which is "no line" (ks_release of an empty string
    // is a NULL-free empty string in samtools, but strlen 0 lines have no ID either way).
    let Some(in_name) = parsed.positional.first().cloned() else {
        eprintln!("You must specify an input file.");
        eprint!("{USAGE}");
        return Ok(1);
    };
    if rg_id.is_some() && rg_line.is_some() {
        eprintln!("The options -r and -R are mutually exclusive.");
        return Ok(1);
    }
    if let Some(line) = rg_line.take() {
        let Some((id, line)) = parse_rg_line(&line) else {
            eprintln!("[parse_args] The supplied RG line lacks an ID tag.");
            return Ok(1);
        };
        rg_id = Some(id);
        rg_line = Some(line);
    }

    // init(): open input, read header, open output.
    let (read_threads, write_threads_hint) = {
        // The output kind is only known after the mode; threads only change speed.
        ga.io_threads(samx_core::sort::OutKind::Bam)
    };
    let (mut input, header) = match ga.open_input(&in_name, read_threads) {
        Ok((i, h)) => (i, Some(h)),
        Err(OpenError::Open(e)) => {
            print_error(&format!("could not open \"{in_name}\": {}", errno_text(&e)));
            return Ok(1);
        }
        Err(OpenError::Header) => {
            // samtools carries on with a NULL header, which fails at the first header lookup.
            if let Some(id) = &rg_id {
                if rg_line.is_some() {
                    eprintln!(
                        "[init] Error adding RG line with ID:{} to the output header.",
                        String::from_utf8_lossy(id)
                    );
                } else {
                    eprintln!(
                        "RG ID supplied does not exist in header. Supply full @RG line with -r instead?"
                    );
                }
            } else {
                eprintln!("No RG specified on command line or in existing header.");
            }
            return Ok(1);
        }
    };
    let mut header = header.expect("header read");

    // Mode letters: "w", "0" for -u, then the output name's extension letters.
    let (letters, digit): (&str, Option<i32>) = {
        let ext = out_name
            .as_deref()
            .and_then(htsopts::mode_from_extension)
            .unwrap_or("");
        (ext, uncompressed.then_some(0))
    };
    let (kind, level) = match ga.out_kind(letters, digit) {
        Ok(k) => k,
        Err(m) => {
            print_error(m);
            return Ok(1);
        }
    };
    let write_threads = if kind == samx_core::sort::OutKind::Bam {
        write_threads_hint
    } else {
        ga.io_threads(kind).1
    };
    let shown = out_name.clone().unwrap_or_else(|| "-".into());
    let path = shown
        .split_once("##idx##")
        .map_or(shown.as_str(), |(f, _)| f);
    let out: samx_core::io::Output = if path == "-" {
        Box::new(BufWriter::with_capacity(1 << 16, std::io::stdout()))
    } else {
        match samx_core::io::create_file(path) {
            Ok(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
            Err(e) => {
                samx_core::hts_log::open_failed_io(path, &e);
                print_error(&format!(
                    "could not create \"{}\": {}",
                    out_name.as_deref().unwrap_or("(null)"),
                    errno_text(&e)
                ));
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
    let mut w = RecOut::open(out, kind, level, write_threads, cram.as_ref(), &shown);
    if !ga.threads_given && kind == OutKind::Bam {
        w.set_pool(false);
    }

    // Header edits.
    let Some(id) = edit_header(
        &mut header,
        rg_line.as_deref(),
        rg_id.as_deref(),
        overwrite_hdr_rg,
        mode,
    ) else {
        let _ = w.finish();
        return Ok(1);
    };
    // Every path above looked the header up by record, so htslib rebuilds its text.
    if !no_pg && header.add_pg(&samx_core::pg::command_line()).is_err() {
        let _ = w.finish();
        return Ok(1);
    }
    if htsopts::hd_to_top(&mut header).is_err() {
        let _ = w.finish();
        return Ok(1);
    }

    let code = readgroupise(
        &mut input,
        &header,
        &mut w,
        &id,
        mode,
        ga.write_index,
        kind == OutKind::Cram,
        out_name.as_deref(),
        super::ampliconstats::stale_filter_errno(&ga.in_opts, &in_name),
    );
    let (code, index) = match code {
        Ok(ix) => (0u8, ix),
        Err(()) => (1u8, None),
    };
    let closed = w.finish();
    let mut code = code;
    match closed {
        Err(e) => {
            print_error(&format!(
                "[cleanup_state] Error closing SAM output file: {}",
                errno_text(&e)
            ));
            code = 1;
        }
        Ok(idx) => {
            if code == 0
                && let (Some(name), Some(idx)) = (index, idx)
            {
                let saved = idx.and_then(|idx| {
                    let raw = idx.serialize();
                    let bytes = match idx.format() {
                        IdxFormat::Bai => raw,
                        IdxFormat::Csi => {
                            samx_core::index::bgzf_compress(&raw).map_err(|e| e.to_string())?
                        }
                    };
                    samx_core::io::create_file(&name)
                        .and_then(|mut f| f.write_all(&bytes))
                        .map_err(|e| errno_text(&e))
                });
                if let Err(m) = saved {
                    print_error(&format!("[readgroupise] Writing index failed: {m}"));
                    code = 1;
                }
            }
        }
    }
    Ok(code)
}

/// Entry point for the `addreplacerg_header` fuzz target (not a public API). Input layout:
/// `<option bits><-r text or -R ID>\n<header text>`; the header goes through the `-r` / `-R` /
/// default header edits, the @PG line and `@HD` reordering. Must never panic.
pub mod fuzzing {
    use super::*;

    pub fn fuzz_header(data: &[u8]) {
        let (line, text) = match data.iter().position(|&b| b == b'\n') {
            Some(p) => (&data[..p], &data[p + 1..]),
            None => (data, &data[..0]),
        };
        let (bits, arg) = match line {
            [b, rest @ ..] => (*b, rest),
            [] => (0, line),
        };
        let Ok(mut header) = Header::from_text(text.to_vec()) else {
            return;
        };
        let mode = if bits & 2 != 0 {
            Mode::OrphanOnly
        } else {
            Mode::OverwriteAll
        };
        let parsed = parse_rg_line(arg);
        let (rg_line, rg_id) = match bits & 0x0c {
            0 => match &parsed {
                Some((id, l)) => (Some(&l[..]), Some(&id[..])),
                None => return,
            },
            4 => (None, Some(arg)),
            _ => (None, None),
        };
        if edit_header(&mut header, rg_line, rg_id, bits & 1 != 0, mode).is_some() {
            let _ = header.add_pg("samx addreplacerg fuzz");
            let _ = htsopts::hd_to_top(&mut header);
        }
    }
}

/// The header edits of `init()`: add the `-r` line (replacing an existing one with `-w`, and with
/// `-m overwrite_all` dropping the other `@RG` lines), check the `-R` ID, or take the first
/// `@RG` ID. Returns the read group ID, or `None` after printing samtools' message.
fn edit_header(
    header: &mut Header,
    rg_line: Option<&[u8]>,
    rg_id: Option<&[u8]>,
    overwrite_hdr_rg: bool,
    mode: Mode,
) -> Option<Vec<u8>> {
    let id: Vec<u8>;
    // The output header is a copy without htslib's records (`sam_hdr_dup`): the first lookup
    // below builds them again, logging what reading the input logged.
    let targets: Vec<(Vec<u8>, i64)> = header
        .parsed()
        .reference_sequences()
        .iter()
        .map(|(n, r)| (n.to_vec(), usize::from(r.length()) as i64))
        .collect();
    let mut hrecs = samx_core::hrecs::Hashes::fill(
        targets.iter().map(|(n, l)| (n.as_slice(), *l)),
        header.text(),
    );
    if let Some(line) = rg_line {
        let rid = rg_id.expect("set with the line").to_vec();
        let text = header.text().to_vec();
        let mut ls = lines(&text);
        if let Some(i) = find_rg(&text, &rid) {
            if overwrite_hdr_rg {
                ls.remove(i);
                if let Some(h) = &mut hrecs {
                    h.remove_rg(&rid);
                }
            } else {
                eprintln!(
                    "[init] RG line with ID:{} already present in the header. Use -w to overwrite.",
                    String::from_utf8_lossy(&rid)
                );
                return None;
            }
        }
        let kept: Vec<u8> = ls
            .iter()
            .flat_map(|l| l.iter().chain(b"\n"))
            .copied()
            .collect();
        // `sam_hdr_add_lines`' messages.
        if let Some(h) = &mut hrecs {
            let _ = samx_core::hrecs::parse_lines_into(h, line);
        }
        let Some(added) = parse_added(line, &kept) else {
            eprintln!(
                "[init] Error adding RG line with ID:{} to the output header.",
                String::from_utf8_lossy(&rid)
            );
            return None;
        };
        // sam_hdr_add_lines appends at the end (unlike sam_hdr_add_line, which goes after the
        // last line of the same type). The read group htslib's ID hash then holds is the added
        // line: an older line with the ID was removed above (-w) or stopped the run; a second
        // older one (a duplicate ID) never made it into the hash.
        let first_new = ls.len();
        let keep = added
            .iter()
            .position(|l| is_rg(l) && line_tag(l, b"ID") == Some(&rid[..]))
            .map(|k| first_new + k);
        ls.extend(added);
        if mode == Mode::OverwriteAll {
            // sam_hdr_remove_except: every other @RG line (all of them without a match).
            let mut i = 0;
            ls.retain(|l| {
                let k = i;
                i += 1;
                !is_rg(l) || Some(k) == keep
            });
        }
        if set_lines(header, &ls).is_err() {
            return None;
        }
        id = rid;
    } else if let Some(rid) = rg_id {
        if find_rg(header.text(), rid).is_none() {
            eprintln!(
                "RG ID supplied does not exist in header. Supply full @RG line with -r instead?"
            );
            return None;
        }
        id = rid.to_vec();
    } else {
        let first = lines(header.text())
            .into_iter()
            .find(|l| is_rg(l))
            .and_then(|l| line_tag(l, b"ID").map(<[u8]>::to_vec));
        match first {
            Some(x) => id = x,
            None => {
                eprintln!("No RG specified on command line or in existing header.");
                return None;
            }
        }
    }
    Some(id)
}

/// `readgroupise`: header, optional index, then every record with its RG tag set. Returns the
/// index file name when one is being built.
#[allow(clippy::too_many_arguments)]
fn readgroupise(
    input: &mut Input,
    header: &Header,
    w: &mut RecOut,
    id: &[u8],
    mode: Mode,
    write_index: bool,
    is_cram: bool,
    out_name: Option<&str>,
    read_errno: &str,
) -> Result<Option<String>, ()> {
    if let Err(e) = w.write_header(header) {
        print_error(&format!(
            "[readgroupise] Could not write header to output file: {}",
            errno_text(&e)
        ));
        return Err(());
    }
    let mut index_name = None;
    if write_index {
        // auto_index: no index for stdout; `##idx##` names it (.bai → BAI), else `<out>.crai`
        // for CRAM or `<out>.csi`.
        let fname = out_name.unwrap_or("");
        if fname.is_empty() || fname == "-" {
            return Err(());
        }
        let (name, min_shift) = match fname.split_once("##idx##") {
            Some((_, i)) => (
                i.to_string(),
                if i.len() >= 4 && i.ends_with(".bai") {
                    0
                } else {
                    14
                },
            ),
            None if is_cram => (format!("{fname}.crai"), 14),
            None => (format!("{fname}.csi"), 14),
        };
        if !w.start_index_named(header, min_shift, &name) {
            let _ = std::io::stdout().flush();
            eprintln!(
                "samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory"
            );
            return Err(());
        }
        index_name = Some(name);
    }
    let mut val = id.to_vec();
    val.push(0);
    let names = samx_core::raw::ref_names(header);
    let res = input.for_each(header, |rec| -> Result<(), std::io::Error> {
        match mode {
            Mode::OverwriteAll => {
                if let Some(s) = rb::find(rec, b"RG") {
                    let _ = rb::del(rec, s);
                }
                rb::append(rec, b"RG", b'Z', &val);
            }
            Mode::OrphanOnly => {
                if rb::find(rec, b"RG").is_none() {
                    rb::append(rec, b"RG", b'Z', &val);
                }
            }
        }
        rb::cg_last(rec);
        w.write_record(header, &names, rec)
    });
    match res {
        Ok(()) => Ok(index_name),
        Err(Ok(e)) => {
            print_error(&format!(
                "[readgroupise] Could not write read to output file: {}",
                errno_text(&e)
            ));
            Err(())
        }
        Err(Err(ReadError(m))) => {
            let _ = std::io::stdout().flush();
            if !m.is_empty() {
                eprintln!("{m}");
            }
            let errno = if m.is_empty() { read_errno } else { "" };
            print_error(&format!(
                "[readgroupise] Error reading from input file{errno}"
            ));
            Err(())
        }
    }
}
