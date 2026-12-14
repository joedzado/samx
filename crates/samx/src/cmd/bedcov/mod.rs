//! `samx bedcov`: samtools 1.25 `bedcov.c` on the shared pileup engine.
//!
//! For each BED line every input is queried by its index and piled up (no overlap removal,
//! depth cap `--max-depth`, default unlimited); the summed depth over `[start, end)` is
//! appended to the line. Quirks kept on purpose (each matches samtools 1.25):
//! - Reference names come from the first input's header; its reference id is used for all.
//! - `-d` also drops deletions and reference skips from the depth, as `-j` does.
//! - A position counts towards `-d` when no read of that file covers it but another file's do.
//! - Lines are C strings: a NUL byte ends the printed line (and drops the counts).
//! - Positions are read as 32-bit (`bam_mplp_auto`): a pileup past 2^31 - 1 is a read error.

pub mod fuzzing;

use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read, Write};

use anyhow::Result;

use super::htsopts::{self, Ev, Global, atoi, code};
use super::mpileup::util::{bam_str2flag, kputw};
use samx_core::header::Header;
use samx_core::pileup::Mplp;
use samx_core::pileup::bam::Bam;
use samx_core::pileup::input::{Input, InputOpts, OpenError};

const SHORT: &str = "Q:Xg:G:jd:Hc";

/// bedcov's long options and `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 0, '-')`.
const LONG: &[(&str, bool, u32)] = &[
    ("min-MQ", true, 'Q' as u32),
    ("min-mq", true, 'Q' as u32),
    ("max-depth", true, 1),
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, code::REFERENCE),
    ("threads", true, '?' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

const USAGE: &str = "Usage: samtools bedcov [options] <in.bed> <in1.bam> [...]

Options:
      -Q, --min-MQ <int>  mapping quality threshold [0]
      -X                  use customized index files
      -g <flags>          remove the specified flags from the set used to filter out reads
      -G <flags>          add the specified flags to the set used to filter out reads
                          The default set is UNMAP,SECONDARY,QCFAIL,DUP or 0x704
      -j                  do not include deletions (D) and ref skips (N) in bedcov computation
      --max-depth <int>   sets the maximum depth used in the mpileup algorithm
      -d <int>            depth threshold. Number of reference bases with coverage above and
                          including this value will be displayed in a separate column
      -c                  add an additional column showing read count
      -H                  print a comment/header line with column information.
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

const BED_COLS: [&str; 12] = [
    "chrom",
    "chromStart",
    "chromEnd",
    "name",
    "score",
    "strand",
    "thickStart",
    "thickEnd",
    "itemRgb",
    "blockCount",
    "blockSizes",
    "blockStarts",
];

struct Opts {
    min_mq: i32,
    flags: u32,
    skip_dn: bool,
    min_depth: i32,
    max_depth: i32,
    rcount: bool,
}

fn usage() -> Result<u8> {
    eprint!("{USAGE}");
    Ok(1)
}

pub fn run(args: &[String]) -> Result<u8> {
    let stdout = io::stdout();
    let mut out = io::BufWriter::with_capacity(1 << 16, stdout.lock());
    let r = run_to(args, &mut out, samx_core::threads::default_extra());
    let _ = out.flush();
    r
}

/// [`run`] writing the table to `out`, with `extra` decode threads (the fuzz target uses none).
pub(crate) fn run_to(args: &[String], out: &mut dyn Write, extra: usize) -> Result<u8> {
    let mut o = Opts {
        min_mq: 0,
        // UNMAP, SECONDARY, QCFAIL, DUP
        flags: 0x704,
        skip_dn: false,
        min_depth: -1,
        max_depth: i32::MAX,
        rcount: false,
    };
    let mut has_index_file = false;
    let mut print_header = false;
    let mut ga = Global::default();
    let parsed = htsopts::getopt(args, SHORT, LONG);
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("bedcov: {m}");
                return usage();
            }
        };
        match (c, char::from_u32(c).unwrap_or('\0')) {
            (_, 'Q') => o.min_mq = atoi(&v),
            (_, 'X') => has_index_file = true,
            (_, 'c') => o.rcount = true,
            (_, 'H') => print_header = true,
            (_, 'g') | (_, 'G') => {
                let f = bam_str2flag(&v);
                if !(0..=0xfff).contains(&f) {
                    eprintln!("samtools bedcov: Flag value \"{v}\" is not supported");
                    return Ok(1);
                }
                if c == 'g' as u32 {
                    o.flags &= !(f as u32);
                } else {
                    o.flags |= f as u32;
                }
            }
            (_, 'j') => o.skip_dn = true,
            (_, 'd') => o.min_depth = atoi(&v),
            (1, _) => o.max_depth = atoi(&v),
            (_, '?') => return usage(),
            _ => {
                if !ga.apply(c, &v) {
                    return usage();
                }
            }
        }
    }
    let pos = parsed.positional;
    if pos.len() < 2 {
        return usage();
    }
    let n = if has_index_file {
        if !(pos.len() - 1).is_multiple_of(2) {
            eprintln!(
                "ERROR: odd number of filenames detected! Each BAM file should have an index file"
            );
            return Ok(1);
        }
        (pos.len() - 1) / 2
    } else {
        pos.len() - 1
    };
    let names = &pos[1..=n];
    let filter = samx_core::pileup::input::input_filter(
        ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
    );
    let bed = &pos[0];
    let default_threads = extra.saturating_sub(n - 1) / n;
    let cram_threaded = default_threads > 0 && cram_wants_threads(bed);
    let opts = InputOpts {
        reference: ga.input_reference(),
        threads: default_threads,
        // bedcov only reads tid/pos/cigar/flag/mapq; skip MD/NM generation unless a filter can inspect tags.
        decode_md: filter.is_some() && ga.decode_md(),
        shared_reference: false,
        filter,
    };
    let mut inputs = Vec::with_capacity(n);
    for (i, f) in names.iter().enumerate() {
        let index = has_index_file.then(|| pos[1 + n + i].as_str());
        let mut file_opts = opts.clone();
        if default_threads > 0 && !cram_threaded && is_cram_file(f) {
            // Avoid spawning CRAM container worker pools per 1 kb BED window.
            file_opts.threads = 0;
        }
        match Input::open_logged(f, index, true, &file_opts) {
            Ok(x) => inputs.push(x),
            Err(OpenError::Header) => {
                eprintln!("ERROR: failed to read header for '{f}'");
                return Ok(2);
            }
            Err(_) => {
                eprintln!("ERROR: fail to open index BAM file '{f}'");
                return Ok(2);
            }
        }
    }
    let reader = match open_bed(bed) {
        Ok(r) => r,
        Err(e) => {
            eprintln!(
                "samtools bedcov: can't open BED file '{bed}': {}",
                samx_core::sort::errno_text(&e)
            );
            return Ok(2);
        }
    };
    let tids = name_map(&inputs[0].header);
    Ok(bedcov(
        &o,
        &mut inputs,
        names,
        &tids,
        print_header,
        reader,
        out,
    ))
}

/// Whether `path` looks like a CRAM file by its 4-byte magic (ignoring open/read errors so
/// `Input::open_logged` reports them unchanged).
fn is_cram_file(path: &str) -> bool {
    let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
    if path == "-" || samx_core::io::unix_dev(std::path::Path::new(path)).is_some() {
        return false;
    }
    let Ok(mut file) = samx_core::io::open_file(path) else {
        return false;
    };
    let mut magic = [0u8; 4];
    file.read_exact(&mut magic).is_ok() && &magic == b"CRAM"
}

/// Whether `bed` is a small regular BED file of large intervals (where CRAM container-level
/// threading pays off instead of spawning threads per 1 kb window).
fn cram_wants_threads(bed: &str) -> bool {
    if bed == "-" || samx_core::io::unix_dev(std::path::Path::new(bed)).is_some() {
        return false;
    }
    let Ok(meta) = std::fs::metadata(bed) else {
        return false;
    };
    if !meta.is_file() || meta.len() > 8192 {
        return false;
    }
    let Ok(file) = samx_core::io::open_file(bed) else {
        return false;
    };
    let mut sample = Vec::with_capacity(meta.len() as usize);
    if file.take(8193).read_to_end(&mut sample).is_err() || sample.len() > 8192 {
        return false;
    }
    if sample.starts_with(&[0x1f, 0x8b]) {
        return false;
    }
    let mut count = 0u64;
    let mut total_span = 0u64;
    for raw_line in sample.split(|&c| c == b'\n') {
        let line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        if line.is_empty() {
            continue;
        }
        let s = &line[..line.iter().position(|&c| c == 0).unwrap_or(line.len())];
        if line[0] == b'#' || s.starts_with(b"track ") || s.starts_with(b"browser ") {
            continue;
        }
        let Some(p) = s.iter().position(|&c| is_space(c)) else {
            continue;
        };
        let rest = &s[p + 1..];
        let Some((beg, used)) = scan_i64(rest) else {
            continue;
        };
        let Some((end, _)) = scan_i64(&rest[used..]) else {
            continue;
        };
        if end >= beg {
            count += 1;
            if count > 32 {
                return false;
            }
            total_span = total_span.saturating_add(end.abs_diff(beg));
        }
    }
    count > 0 && total_span / count >= 50_000
}

/// `gzopen(fn, "rb")`: plain, gzip or BGZF.
fn open_bed(path: &str) -> io::Result<Box<dyn BufRead>> {
    let mut f = BufReader::with_capacity(1 << 16, samx_core::io::open_file(path)?);
    let gz = f.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    Ok(if gz {
        Box::new(BufReader::with_capacity(
            1 << 16,
            flate2::bufread::MultiGzDecoder::new(f),
        ))
    } else {
        Box::new(f)
    })
}

/// `sam_hdr_name2tid`'s table: reference names, each followed by the `AN` alternative names of
/// its `@SQ` line (the first entry for a name wins).
fn name_map(h: &Header) -> HashMap<Vec<u8>, i32> {
    let refs = h.parsed().reference_sequences();
    let mut m: HashMap<Vec<u8>, i32> = HashMap::new();
    for line in h.text().split(|&c| c == b'\n') {
        let Some(rest) = line.strip_prefix(b"@SQ\t") else {
            continue;
        };
        let field = |tag: &[u8]| {
            rest.split(|&c| c == b'\t')
                .find_map(|f| f.strip_prefix(tag))
        };
        let Some(tid) = field(b"SN:").and_then(|n| refs.get_index_of(n)) else {
            continue;
        };
        let tid = tid as i32;
        let (name, _) = refs.get_index(tid as usize).expect("tid from get_index_of");
        m.entry(name.to_vec()).or_insert(tid);
        if let Some(an) = field(b"AN:") {
            for alt in an.split(|&c| c == b',').filter(|a| !a.is_empty()) {
                m.entry(alt.to_vec()).or_insert(tid);
            }
        }
    }
    for (i, (name, _)) in refs.iter().enumerate() {
        m.entry(name.to_vec()).or_insert(i as i32);
    }
    m
}

/// C `isspace` in the C locale.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// One `%SCNd64` conversion of `sscanf`: leading white space, optional sign, decimal digits
/// (saturating on overflow, as glibc's `strtoll`). Returns the value and the bytes used.
fn scan_i64(s: &[u8]) -> Option<(i64, usize)> {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let st = i;
    let mut v: i64 = 0;
    let mut over = false;
    while let Some(&c) = s.get(i) {
        if !c.is_ascii_digit() {
            break;
        }
        let d = i64::from(c - b'0');
        match v.checked_mul(10).and_then(|x| x.checked_sub(d)) {
            Some(x) => v = x,
            None => over = true,
        }
        i += 1;
    }
    if i == st {
        return None;
    }
    // Accumulated as a negative number so that i64::MIN fits.
    let v = if over {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        v
    } else {
        v.checked_neg().unwrap_or(i64::MAX)
    };
    Some((v, i))
}

/// The header line `output_header` prints: the BED file's own `#chrom` line, or BED column
/// names for `fields` columns.
fn header_line(o: &Opts, own: Option<&[u8]>, fields: usize, names: &[String]) -> Vec<u8> {
    let mut s = Vec::new();
    match own {
        Some(h) => s.extend_from_slice(h),
        None => {
            for i in 0..fields {
                s.extend_from_slice(if i > 0 { b"\t" } else { b"#" });
                s.extend_from_slice(BED_COLS.get(i).unwrap_or(&".").as_bytes());
            }
        }
    }
    let mut cols = |suffix: &str| {
        for n in names {
            s.push(b'\t');
            s.extend_from_slice(n.as_bytes());
            s.extend_from_slice(suffix.as_bytes());
        }
    };
    cols("_cov");
    if o.min_depth >= 0 {
        cols("_depth");
    }
    if o.rcount {
        cols("_count");
    }
    s.push(b'\n');
    s
}

/// Read one line as `ks_getuntil(ks, KS_SEP_LINE, ...)`: `false` at the end of the input
/// (a read error ends it too). A trailing `\r` is dropped from lines longer than one byte.
fn get_line(r: &mut dyn BufRead, line: &mut Vec<u8>) -> bool {
    line.clear();
    match r.read_until(b'\n', line) {
        Ok(0) | Err(_) => false,
        Ok(_) => {
            if line.last() == Some(&b'\n') {
                line.pop();
            }
            if line.len() > 1 && line.last() == Some(&b'\r') {
                line.pop();
            }
            true
        }
    }
}

/// The main loop of `main_bedcov`; returns the exit status.
fn bedcov(
    o: &Opts,
    inputs: &mut [Input],
    names: &[String],
    tids: &HashMap<Vec<u8>, i32>,
    print_header: bool,
    mut bed: Box<dyn BufRead>,
    out: &mut dyn Write,
) -> u8 {
    let n = inputs.len();
    let mut status = 0u8;
    let mut hdr = !print_header;
    let mut line = Vec::new();
    let mut cnt = vec![0i64; n];
    let mut pcov = vec![0i64; n];
    let mut ob = Vec::with_capacity(1 << 10);
    let maxcnt = if o.min_depth > o.max_depth {
        o.min_depth
    } else {
        o.max_depth
    };
    let count_dn = o.skip_dn || o.min_depth >= 0;
    while get_line(&mut *bed, &mut line) {
        if line.is_empty() {
            continue;
        }
        // The line as a C string.
        let s = &line[..line.iter().position(|&c| c == 0).unwrap_or(line.len())];
        if line[0] == b'#' {
            if !hdr && s.starts_with(b"#chrom\t") {
                let _ = out.write_all(&header_line(o, Some(s), 0, names));
                hdr = true;
            }
            continue;
        }
        if s.starts_with(b"track ") || s.starts_with(b"browser ") {
            continue;
        }
        if !hdr {
            let fields = s.iter().filter(|&&c| c == b'\t').count() + 1;
            let _ = out.write_all(&header_line(o, None, fields, names));
            hdr = true;
        }
        let parsed = (|| {
            let p = s.iter().position(|&c| is_space(c))?;
            let tid = *tids.get(&s[..p])?;
            let rest = &s[p + 1..];
            let (beg, used) = scan_i64(rest)?;
            let (end, _) = scan_i64(&rest[used..])?;
            (end >= beg).then_some((tid, beg, end))
        })();
        let Some((tid, beg, end)) = parsed else {
            let _ = out.flush();
            eprintln!("Errors in BED line '{}'", String::from_utf8_lossy(s));
            status = 2;
            continue;
        };
        for inp in inputs.iter_mut() {
            inp.query(tid, beg, end);
        }
        let mut mplp: Mplp = Mplp::new(n);
        mplp.set_maxcnt(maxcnt);
        mplp.set_count_only(true);
        cnt.fill(0);
        pcov.fill(0);
        let mut failed = false;
        loop {
            let r = mplp.auto32(|i, b: &mut Bam| -> io::Result<bool> {
                let inp = &mut inputs[i];
                loop {
                    if !inp.next(b)? {
                        return Ok(false);
                    }
                    if u32::from(b.flag()) & o.flags != 0 || i32::from(b.mapq()) < o.min_mq {
                        continue;
                    }
                    return Ok(true);
                }
            });
            let pos = match r {
                Ok(Some((_, p))) => p,
                Ok(None) => break,
                Err(e) => {
                    if let samx_core::pileup::PlpError::Unsorted(m) = &e {
                        eprintln!("[E::bam_plp_push] {m}");
                    }
                    failed = true;
                    break;
                }
            };
            if pos < beg || pos >= end {
                continue;
            }
            for i in 0..n {
                let (n_plp, n_dn) = mplp.counts(i);
                let m = if count_dn { n_dn } else { 0 };
                let pd = (n_plp - m) as i64;
                cnt[i] += pd;
                if o.min_depth >= 0 && pd >= i64::from(o.min_depth) {
                    pcov[i] += 1;
                }
            }
        }
        if failed {
            let _ = out.flush();
            eprintln!("samtools bedcov: error reading from input file");
            status = 2;
            break;
        }
        ob.clear();
        ob.extend_from_slice(s);
        if s.len() == line.len() {
            let mut put = |v: i64| {
                ob.push(b'\t');
                kputw(v, &mut ob);
            };
            cnt.iter().for_each(|&v| put(v));
            if o.min_depth >= 0 {
                pcov.iter().for_each(|&v| put(v));
            }
            if o.rcount {
                mplp.iters.iter().for_each(|p| put(p.kept as i64));
            }
        }
        ob.push(b'\n');
        let _ = out.write_all(&ob);
    }
    status
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scan() {
        assert_eq!(scan_i64(b" 12 34"), Some((12, 3)));
        assert_eq!(scan_i64(b"\t-5x"), Some((-5, 3)));
        assert_eq!(scan_i64(b"+7"), Some((7, 2)));
        assert_eq!(scan_i64(b" x"), None);
        assert_eq!(scan_i64(b"-"), None);
        assert_eq!(scan_i64(b""), None);
        assert_eq!(scan_i64(b"99999999999999999999"), Some((i64::MAX, 20)));
        assert_eq!(scan_i64(b"-99999999999999999999"), Some((i64::MIN, 21)));
        assert_eq!(scan_i64(b"-9223372036854775808"), Some((i64::MIN, 20)));
        assert_eq!(scan_i64(b"9223372036854775807"), Some((i64::MAX, 19)));
    }
}
