//! `samx checksum`: a port of samtools 1.25 `bam_checksum.c`. Order-agnostic checksums of the
//! sequence, name, quality and selected aux tags of every read (optionally also position, CIGAR
//! and mate fields), reported per read group; `-m` combines reports written earlier.
//!
//! Records are read raw (the reader of `samx sort`) and hashed without allocating per record:
//! the table-driven nibble decoding of `fill_seq_qual` and libdeflate's CRC-32, as htslib does.
//!
//! Quirks kept on purpose (each matches samtools 1.25):
//! - a bad `-t` list is reported and then ignored: no tag is selected (or, with a leading `*`,
//!   every tag is), while the report still prints the list;
//! - `-O` counts: the first is order mode 1, any more order mode 2;
//! - `-a` after `-O` resets the mode to 1 and `-O` after `-a` makes it 2;
//! - merging reports without an "Aux tags" line prints `(null)` for the tags;
//! - a failed merge exits with status 255 (`main` returns -1), a failed file with 1.

mod crc;
pub mod fuzzing;
mod hash;
mod merge;
mod sums;

use std::io::{BufWriter, IsTerminal, Write};

use anyhow::Result;
use samx_core::sort::record::{RawRecord, ReadError};
use samx_core::sort::{OpenError, OutKind, errno_text, strtol0};

use super::fixmate::sanitize::{FIX_ALL, FIX_CIGARX, sanitize, sanitize_options};
use super::htsopts::{self, Ev, Global};
use hash::{RecordHasher, TagSel};
use merge::{Groups, sums_parse};
use sums::{Sums, checksum_report};

const USAGE: &str = "\
Usage: samtools checksum [options] [file.bam ...]
or     samtools checksum [options] -m [file.chk ...]

Options:
  -F, --exclude-flags FLAG    Filter if any FLAGs are present [0x900]
  -f, --require-flags FLAG    Filter unless all FLAGs are present [0]
  -b, --flag-mask FLAG        BAM FLAGs to use in checksums [0x0c1]
  -c, --no-rev-comp           Do not reverse-complement sequences [off]
  -t, --tags STR[,STR]        Select tags to checksum [BC,FI,QT,RT,TC]
  -O, --in-order              Use order-specific checksumming [off]
  -P, --check-pos             Also checksum CHR / POS [off]
  -C, --check-cigar           Also checksum MAPQ / CIGAR [off]
  -M, --check-mate            Also checksum PNEXT / RNEXT / TLEN [off]
  -z, --sanitize FLAGS        Perform sanity checks and fix records [off]
  -N, --count INT             Stop after INT number of records [0]
  -o, --output FILE           Write report to FILE [stdout]
  -q, --show-qc               Also show QC pass/fail lines
  -v, --verbose               Increase verbosity: show lines with 0 counts
  -a, --all                   Check all: -PCMOc -b 0xfff -f0 -F0 -z all,cigarx
  -T, --tabs                  Format output as tab delimited text
  -m, --merge FILE            Merge checksum output (-o opt) files
  -B, --bamseqchksum          Report in bamseqchksum format
  -V  --version-1             Use version 1 checksums
";

const GLOBAL_USAGE: &str = "\nGlobal options:
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -@, --threads INT
               Number of additional threads to use [0]

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

/// The checksum format version (`-V` selects 1.0).
#[derive(Clone, Copy)]
pub struct Version {
    pub major: i32,
    pub minor: i32,
}

/// `opts`
pub struct Opts {
    pub req_flags: i32,
    pub excl_flags: i32,
    pub flag_mask: i32,
    pub rev_comp: bool,
    pub in_order: i32,
    pub sanitize: u32,
    pub check_pos: bool,
    pub check_cigar: bool,
    pub check_mate: bool,
    /// The `-t` list; `None` only after merging reports that have no "Aux tags" line.
    pub tag_str: Option<Vec<u8>>,
    pub nrec: i64,
    pub verbose: i32,
    pub show_pass: bool,
    pub show_fail: bool,
    pub show_combine: bool,
    pub tabs: bool,
    pub merge: bool,
    pub compat: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Self {
            req_flags: 0,
            excl_flags: 0x900,
            flag_mask: 0xc1,
            rev_comp: true,
            in_order: 0,
            sanitize: 0,
            check_pos: false,
            check_cigar: false,
            check_mate: false,
            tag_str: Some(b"BC,FI,QT,RT,TC".to_vec()),
            nrec: 0,
            verbose: 0,
            show_pass: false,
            show_fail: false,
            show_combine: true,
            tabs: false,
            merge: false,
            compat: false,
        }
    }
}

/// `bam_str2flag`: a number (`strtol`, base 0) or flag names separated by commas; -1 when
/// neither.
pub fn bam_str2flag(s: &[u8]) -> i32 {
    const NAMES: [(&str, i32); 12] = [
        ("PAIRED", 1),
        ("PROPER_PAIR", 2),
        ("UNMAP", 4),
        ("MUNMAP", 8),
        ("REVERSE", 16),
        ("MREVERSE", 32),
        ("READ1", 64),
        ("READ2", 128),
        ("SECONDARY", 256),
        ("QCFAIL", 512),
        ("DUP", 1024),
        ("SUPPLEMENTARY", 2048),
    ];
    let (v, used) = strtol0(s);
    if used != 0 {
        return v as i32;
    }
    let mut flag = 0;
    if s.is_empty() {
        return 0;
    }
    let mut beg = 0;
    loop {
        let end = s[beg..]
            .iter()
            .position(|&b| b == b',')
            .map_or(s.len(), |p| beg + p);
        let tok = &s[beg..end];
        match NAMES
            .iter()
            .find(|(n, _)| n.as_bytes().eq_ignore_ascii_case(tok))
        {
            Some((_, bit)) => flag |= bit,
            None => return -1,
        }
        if end >= s.len() {
            break;
        }
        beg = end + 1;
    }
    flag
}

/// `parse_tags`: the tag tokens of the list; `Err` for a malformed list.
fn parse_tags(s: &[u8]) -> Result<Vec<[u8; 2]>, ()> {
    let mut out = Vec::new();
    let mut t = 0;
    while t < s.len() {
        let l = t;
        while t < s.len() && s[t] != b',' {
            t += 1;
        }
        let n = t - l;
        if n != 2 && !(n == 1 && s[l] == b'*') {
            return Err(());
        }
        out.push([s[l], if n == 2 { s[l + 1] } else { 0 }]);
        if t >= s.len() {
            break;
        }
        t += 1;
    }
    Ok(out)
}

fn usage_exit(to_stdout: bool, ret: u8) -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}");
    if to_stdout {
        let _ = write!(std::io::stdout(), "{GLOBAL_USAGE}");
    } else {
        eprint!("{GLOBAL_USAGE}");
    }
    Ok(ret)
}

fn print_error(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools checksum: {msg}");
}

/// Why reading a file stopped early.
enum Stop {
    /// `-N` records done.
    Done,
    Fail,
}

struct State<'a> {
    o: &'a Opts,
    ver: Version,
    hasher: RecordHasher,
    ref_lens: Vec<i64>,
    all: Sums,
    no_rg: Sums,
    groups: Groups,
    last_rg: Option<(Vec<u8>, usize)>,
    nrec: i64,
}

impl State<'_> {
    fn record(&mut self, rec: &mut Vec<u8>) -> Result<(), Stop> {
        let o = self.o;
        let flag = i32::from(rec.flag());
        if flag & o.excl_flags != 0 || (flag & o.req_flags) != o.req_flags {
            return Ok(());
        }
        if o.sanitize != 0 {
            // bam_sanitize's result is not looked at
            let _ = sanitize(&self.ref_lens, rec, o.sanitize);
        }
        let h = self
            .hasher
            .hash(rec, o, self.ver.major)
            .map_err(|_| Stop::Fail)?;
        let qcfail = rec.flag() & 512 != 0;

        let group = match h.rg {
            Some((s, l)) => {
                let key = &rec[s..s + l];
                let idx = match &self.last_rg {
                    Some((k, i)) if k.as_slice() == key => *i,
                    _ => {
                        let i = self.groups.get_or_add(key);
                        self.last_rg = Some((key.to_vec(), i));
                        i
                    }
                };
                &mut self.groups.list[idx].1
            }
            None => &mut self.no_rg,
        };
        let count = group.count[0];
        group.update(qcfail, &h.crcs, o, count);
        self.all.update(qcfail, &h.crcs, o, count);

        if self.nrec != 0 {
            self.nrec -= 1;
            if self.nrec == 0 {
                return Err(Stop::Done);
            }
        }
        Ok(())
    }
}

/// `checksum`: report one input to `out`. `false` is samtools' -1.
fn checksum(ga: &Global, o: &mut Opts, ver: Version, fn_: &str, out: &mut dyn Write) -> bool {
    let tokens = match o.tag_str.as_deref().map(parse_tags) {
        Some(Ok(t)) => t,
        // a bad list is ignored: nothing is selected
        _ => Vec::new(),
    };
    let tag_str = o.tag_str.clone().unwrap_or_default();
    let sel = match TagSel::new(&tag_str, &tokens) {
        Ok(s) => s,
        Err(t) => {
            eprintln!(
                "[checksum] Illegal tag ID '{}'",
                String::from_utf8_lossy(&t)
            );
            return false;
        }
    };

    let (read_threads, _) = ga.io_threads(OutKind::Sam);
    let (mut input, header) = match ga.open_input(fn_, read_threads) {
        Ok(x) => x,
        Err(OpenError::Open(e)) => {
            print_error(&format!(
                "Cannot open input file \"{fn_}\": {}",
                htsopts::open_errno_str(fn_, &e.to_string())
            ));
            return false;
        }
        Err(OpenError::Header) => return false,
    };
    let ref_lens: Vec<i64> = header
        .parsed()
        .reference_sequences()
        .values()
        .map(|r| usize::from(r.length()) as i64)
        .collect();

    let mut st = State {
        o,
        ver,
        hasher: RecordHasher::new(sel),
        ref_lens,
        all: Sums::default(),
        no_rg: Sums::default(),
        groups: Groups::default(),
        last_rg: None,
        nrec: o.nrec,
    };
    match input.for_each(&header, |rec| st.record(rec)) {
        Ok(()) | Err(Ok(Stop::Done)) => {}
        Err(Ok(Stop::Fail)) => return false,
        Err(Err(ReadError(m))) => {
            if !m.is_empty() {
                eprintln!("{m}");
            }
            return false;
        }
    }
    let (all, no_rg, groups) = (st.all, st.no_rg, st.groups.list);
    let report = checksum_report(fn_.as_bytes(), o, ver, &all, &no_rg, &groups);
    let _ = out.write_all(&report);
    true
}

/// `combine`: the report of the merged files; the `Err` is the exit status.
fn combine(o: &mut Opts, ver: Version, files: &[String], out: &mut dyn Write) -> Result<(), u8> {
    let mut s = Sums::default();
    let mut no_rg = Sums::default();
    o.tag_str = None;
    let mut groups = Groups::default();
    for f in files {
        // A file that opens but cannot be read (a directory) is an empty report to samtools.
        // (On Windows a directory does not open: EISDIR from `open_file`.)
        let opened = match samx_core::io::open_file(f) {
            Err(e) if samx_core::hts_log::errno_of(&e) == Some(samx_core::hts_log::EISDIR) => {
                Ok(Vec::new())
            }
            r => r.map(|mut h| {
                let mut data = Vec::new();
                let _ = std::io::Read::read_to_end(&mut h, &mut data);
                data
            }),
        };
        let res = match opened {
            Ok(data) => sums_parse(o, ver, &data, &mut s, &mut no_rg, &mut groups),
            Err(e) => {
                eprintln!("{f}: {}", errno_text(&e));
                Err(merge::ParseError(None))
            }
        };
        if let Err(merge::ParseError(m)) = res {
            if let Some(mut m) = m {
                m.push(b'\n');
                let _ = std::io::stderr().lock().write_all(&m);
            }
            eprintln!("Failed to parse checksum file '{f}'");
            return Err(255);
        }
    }
    let report = checksum_report(b"merge", o, ver, &s, &no_rg, &groups.list);
    let _ = out.write_all(&report);
    Ok(())
}

pub fn run(args: &[String]) -> Result<u8> {
    let mut o = Opts::default();
    let mut ga = Global::default();
    let mut ver = Version { major: 2, minor: 0 };
    let mut out: Box<dyn Write> = Box::new(BufWriter::new(std::io::stdout()));
    let mut to_file = false;

    if args.is_empty() && std::io::stdin().is_terminal() {
        return usage_exit(true, 0);
    }

    let long: &[(&str, bool, u32)] = &[
        ("input-fmt", true, '?' as u32),
        ("input-fmt-option", true, htsopts::code::INPUT_FMT_OPTION),
        ("output-fmt", true, '?' as u32),
        ("output-fmt-option", true, '?' as u32),
        ("reference", true, htsopts::code::REFERENCE),
        ("threads", true, '@' as u32),
        ("write-index", false, htsopts::code::WRITE_INDEX),
        ("verbosity", true, htsopts::code::VERBOSITY),
        ("exclude-flags", true, 'F' as u32),
        ("require-flags", true, 'f' as u32),
        ("flag-mask", true, 'b' as u32),
        ("tags", true, 't' as u32),
        ("no-rev-comp", false, 'c' as u32),
        ("in-order", false, 'O' as u32),
        ("check-pos", false, 'P' as u32),
        ("check-cigar", false, 'C' as u32),
        ("check-mate", false, 'M' as u32),
        ("count", true, 'N' as u32),
        ("sanitize", true, 'z' as u32),
        ("output", true, 'o' as u32),
        ("show-qc", false, 'q' as u32),
        ("verbose", false, 'v' as u32),
        ("all", false, 'a' as u32),
        ("tabs", false, 'T' as u32),
        ("merge", false, 'm' as u32),
        ("bamseqchksum", false, 'B' as u32),
        ("version-1", false, 'V' as u32),
    ];
    let parsed = htsopts::getopt(args, "@:f:F:t:cPCMOb:z:aN:vqo:TmBV", long);
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("checksum: {m}");
                return usage_exit(false, 1);
            }
        };
        let flag_arg = || -> Result<i32, ()> {
            match bam_str2flag(optarg.as_bytes()) {
                f if f < 0 => {
                    print_error(&format!("could not parse flag {optarg}"));
                    Err(())
                }
                f => Ok(f),
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'O' => o.in_order += 1,
            'F' => match flag_arg() {
                Ok(f) => o.excl_flags = f,
                Err(()) => return Ok(1),
            },
            'f' => match flag_arg() {
                Ok(f) => o.req_flags = f,
                Err(()) => return Ok(1),
            },
            'b' => match flag_arg() {
                Ok(f) => o.flag_mask = f,
                Err(()) => return Ok(1),
            },
            'P' => o.check_pos = true,
            'C' => o.check_cigar = true,
            'M' => o.check_mate = true,
            't' => o.tag_str = Some(optarg.into_bytes()),
            'c' => o.rev_comp = false,
            'N' => o.nrec = strtol0(optarg.as_bytes()).0,
            'B' => {
                o.compat = true;
                o.show_pass = true;
            }
            'v' => o.verbose += 1,
            'q' => {
                o.show_pass = true;
                o.show_fail = true;
            }
            'T' => o.tabs = true,
            'm' => o.merge = true,
            'z' => match sanitize_options(&optarg) {
                Ok(f) => o.sanitize = f,
                Err(m) => {
                    eprintln!("samtools sanitize: {m}");
                    return Ok(1);
                }
            },
            'a' => {
                o.req_flags = 0;
                o.excl_flags = 0;
                o.flag_mask = -1;
                o.rev_comp = false;
                o.in_order = 1;
                o.check_pos = true;
                o.check_cigar = true;
                o.check_mate = true;
                o.sanitize = FIX_ALL | FIX_CIGARX;
                o.tag_str = Some(b"*,cF,MD,NM".to_vec());
            }
            'o' => match samx_core::io::create_file(&optarg) {
                Ok(f) => {
                    out = Box::new(BufWriter::new(f));
                    to_file = true;
                }
                Err(e) => {
                    let _ = std::io::stdout().flush();
                    // `perror(optarg)`: an empty name prints the message alone.
                    if optarg.is_empty() {
                        eprintln!("{}", errno_text(&e));
                    } else {
                        eprintln!("{optarg}: {}", errno_text(&e));
                    }
                    return Ok(1);
                }
            },
            'V' => ver = Version { major: 1, minor: 0 },
            '?' => return usage_exit(false, 1),
            _ => {
                if !ga.apply(c, &optarg) {
                    return usage_exit(false, 1);
                }
            }
        }
    }
    let files = parsed.positional;

    // A malformed -t list is only reported, and checksum() then selects nothing.
    if let Some(t) = &o.tag_str
        && parse_tags(t).is_err()
    {
        eprintln!("Bad tag string.  Should be XX,YY,... syntax");
    }

    let mut ret: u8 = 0;
    if o.merge {
        if let Err(code) = combine(&mut o, ver, &files, &mut *out) {
            ret = code;
        }
    } else if files.is_empty() {
        if !checksum(&ga, &mut o, ver, "-", &mut *out) {
            ret = 1;
        }
    } else {
        for f in &files {
            if !checksum(&ga, &mut o, ver, f, &mut *out) {
                ret = 1;
            }
        }
    }

    if out.flush().is_err() && to_file {
        ret = if ret == 255 { 255 } else { 1 };
    }
    drop(out);
    if ret != 0 {
        let _ = std::io::stdout().flush();
        eprintln!("[checksum] Failed to process data");
    }
    Ok(ret)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flags() {
        assert_eq!(bam_str2flag(b"0x900"), 0x900);
        assert_eq!(bam_str2flag(b"PAIRED,read1"), 65);
        assert_eq!(bam_str2flag(b"PAIRED,"), -1);
        assert_eq!(bam_str2flag(b"nope"), -1);
        assert_eq!(bam_str2flag(b""), 0);
        assert_eq!(bam_str2flag(b"-1"), -1);
        assert_eq!(bam_str2flag(b"0x100000000"), 0);
    }

    #[test]
    fn tag_lists() {
        assert_eq!(parse_tags(b"BC,FI"), Ok(vec![*b"BC", *b"FI"]));
        assert_eq!(parse_tags(b"BC,"), Ok(vec![*b"BC"]));
        assert_eq!(parse_tags(b"*,cF"), Ok(vec![[b'*', 0], *b"cF"]));
        assert_eq!(parse_tags(b""), Ok(vec![]));
        assert!(parse_tags(b"BCD").is_err());
        assert!(parse_tags(b",BC").is_err());
        assert!(parse_tags(b"B").is_err());
    }
}
