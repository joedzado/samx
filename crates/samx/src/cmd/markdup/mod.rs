//! `samx markdup`: a port of samtools 1.25 `bam_markdup` (`bam_markdup.c`).
//!
//! Input must be coordinate sorted and carry the `MC` and `ms` tags `samx fixmate -m` adds.
//! Records stay in raw BAM form (the reader and writer of `samx sort`).

mod core;
pub mod fuzzing;
pub mod names;

use std::io::{BufWriter, Write};

use anyhow::Result;
use samx_core::index::IdxFormat;
use samx_core::sort::{OpenError, OutKind, RecordWriter, errno_text};

use self::core::{Fail, Params, mark_duplicates};
use super::htsopts::{self, Ev, Global};
use super::view::expr::posix;
use names::{CoordRegex, print_error};

/// The input with its `filter=` applied as htslib's `sam_read1` does, and markdup's quirk of it:
/// the record buffer for the read that hits end of file keeps the last record the filter
/// rejected after the final accepted one, and markdup goes on to process that buffer as a read.
/// On BAM input `bam_read1` has set its data length to 0 before finding the end of the file, so
/// the record is cut short before its aux data; SAM (plain or BGZF) and CRAM readers leave it
/// whole.
struct StaleTail {
    input: samx_core::sort::Input,
    filter: Option<samx_core::filter::RecordFilter>,
}

impl super::rawbam::Records for StaleTail {
    fn each<E, F>(
        &mut self,
        header: &samx_core::header::Header,
        mut f: F,
    ) -> Result<(), Result<E, samx_core::sort::record::ReadError>>
    where
        F: FnMut(&mut Vec<u8>) -> Result<(), E>,
    {
        let Some(flt) = self.filter.clone() else {
            return self.input.for_each(header, f);
        };
        let mut tail: Option<Vec<u8>> = None;
        self.input
            .for_each(header, |rec| {
                match flt.keep_raw(rec) {
                    Ok(true) => {
                        tail = None;
                        f(rec).map_err(Ok)
                    }
                    Ok(false) => {
                        tail = Some(rec.clone());
                        Ok(())
                    }
                    // The filter printed why.
                    Err(_) => Err(Err(samx_core::sort::record::ReadError(String::new()))),
                }
            })
            .map_err(|e| match e {
                Ok(r) => r,
                Err(r) => Err(r),
            })?;
        match tail {
            Some(mut t) => {
                if self.input.is_bam() {
                    // ... without its aux data.
                    let keep =
                        t.len() - samx_core::sort::record::RawRecord::aux(t.as_slice()).len();
                    t.truncate(keep);
                }
                f(&mut t).map_err(Ok)
            }
            None => Ok(()),
        }
    }
}

const USAGE: &str = "
Usage:  samtools markdup <input.bam> <output.bam>

Option: 
  -r                 Remove duplicate reads
  -l INT             Max read length (default 300 bases)
  -S                 Mark supplementary alignments of duplicates as duplicates (slower).
  -s                 Report stats.
  -f NAME            Write stats to named file.  Implies -s.
  --json             Output stats in JSON.  Also implies -s
  -T PREFIX          Write temporary files to PREFIX.samtools.nnnn.nnnn.tmp.
  -d INT             Optical distance (if set, marks with dt tag)
  -c                 Clear previous duplicate settings and tags.
  -m --mode TYPE     Duplicate decision method for paired reads.
                     TYPE = t measure positions based on template start/end (default).
                            s measure positions based on sequence start.
  -u                 Output uncompressed data
  --include-fails    Include quality check failed reads.
  --no-PG            Do not add a PG line
  --no-multi-dup     Reduced duplicates of duplicates checking.
  --read-coords STR  Regex for coords from read name.
  --coords-order STR Order of regex elements. txy (default).  With t being a part of
                     the read names that must be equal and x/y being coordinates.
  --barcode-tag STR  Use barcode a tag that duplicates much match.
  --barcode-name     Use the UMI/barcode in the read name (eighth colon-delimited part).
  --barcode-rgx STR  Regex for barcode in the readname (alternative to --barcode-name).
  --move-umi-to-tag  Move UMI from read name to RX tag (use with --barcode-name/--barcode-rgx).
  --umi-separator CHAR   Separator for UMI (default ':').
  --use-read-groups  Use the read group tags in duplicate matching.
  -t                 Mark primary duplicates with the name of the original in a 'do' tag. Mainly for information and debugging.
  --duplicate-count  Record the original primary read duplication count(include itself) in a 'dc' tag.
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

The input file must be coordinate sorted and must have gone through fixmates with the mate scoring option on.
";

const INCLUDE_FAILS: u32 = 1001;
const NO_PG: u32 = 1002;
const NO_MULTI_DUP: u32 = 1003;
const READ_COORDS: u32 = 1004;
const COORDS_ORDER: u32 = 1005;
const BARCODE_TAG: u32 = 1006;
const BARCODE_NAME: u32 = 1007;
const BARCODE_RGX: u32 = 1008;
const USE_READ_GROUPS: u32 = 1009;
const JSON: u32 = 1010;
const DUPLICATE_COUNT: u32 = 1011;
const MOVE_UMI: u32 = 1012;
const UMI_SEP: u32 = 1013;

/// Illumina UMI: the eighth colon-delimited field of the read name.
const BC_NAME_RGX: &str = "[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)";

fn usage() -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}");
    Ok(1)
}

fn err(msg: &str) -> Result<u8> {
    let _ = std::io::stdout().flush();
    print_error(msg);
    Ok(1)
}

pub fn run(args: &[String]) -> Result<u8> {
    let long: Vec<(&str, bool, u32)> = htsopts::GLOBAL_LONG
        .iter()
        .copied()
        .chain([
            ("include-fails", false, INCLUDE_FAILS),
            ("no-PG", false, NO_PG),
            ("mode", true, 'm' as u32),
            ("no-multi-dup", false, NO_MULTI_DUP),
            ("read-coords", true, READ_COORDS),
            ("coords-order", true, COORDS_ORDER),
            ("barcode-tag", true, BARCODE_TAG),
            ("barcode-name", false, BARCODE_NAME),
            ("barcode-rgx", true, BARCODE_RGX),
            ("use-read-groups", false, USE_READ_GROUPS),
            ("json", false, JSON),
            ("duplicate-count", false, DUPLICATE_COUNT),
            ("move-umi-to-tag", false, MOVE_UMI),
            ("umi-separator", true, UMI_SEP),
        ])
        .collect();
    let parsed = htsopts::getopt(args, "rsl:StT:O:@:f:d:cm:u", &long);
    let mut p = Params {
        remove_dups: false,
        max_length: 300,
        do_stats: false,
        supp: false,
        tag: false,
        opt_dist: 0,
        clear: false,
        mode_seq: false,
        include_fails: false,
        check_chain: true,
        stats_file: None,
        arg_list: String::new(),
        coords: None,
        barcode: None,
        bc_rgx: None,
        read_groups: false,
        json: false,
        dc: false,
        move_umi: false,
        umi_sep: b':',
        prefix: String::new(),
        no_pg: false,
        pg: None,
    };
    let mut uncompressed = false;
    let mut tmpprefix = String::new();
    let mut regex: Option<String> = None;
    let mut regex_order = String::from("txy");
    let mut bc_name = false;
    let mut bc_regex: Option<String> = None;
    let mut ga = Global::default();
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("markdup: {m}");
                return usage();
            }
        };
        match c {
            _ if c == 'r' as u32 => p.remove_dups = true,
            _ if c == 'l' as u32 => p.max_length = htsopts::atoi(&optarg),
            _ if c == 's' as u32 => p.do_stats = true,
            _ if c == 'T' as u32 => tmpprefix.push_str(&optarg),
            _ if c == 'S' as u32 => p.supp = true,
            _ if c == 't' as u32 => p.tag = true,
            _ if c == 'f' as u32 => {
                p.stats_file = Some(optarg);
                p.do_stats = true;
            }
            _ if c == 'd' as u32 => p.opt_dist = htsopts::atoi(&optarg),
            _ if c == 'c' as u32 => p.clear = true,
            _ if c == 'm' as u32 => match optarg.as_str() {
                "t" => p.mode_seq = false,
                "s" => p.mode_seq = true,
                _ => {
                    print_error(&format!("error, unknown mode '{optarg}'.\n"));
                    return usage();
                }
            },
            _ if c == 'u' as u32 => uncompressed = true,
            INCLUDE_FAILS => p.include_fails = true,
            NO_PG => p.no_pg = true,
            NO_MULTI_DUP => p.check_chain = false,
            READ_COORDS => regex = Some(optarg),
            COORDS_ORDER => regex_order = optarg,
            BARCODE_TAG => {
                let b = optarg.as_bytes();
                // param.barcode is used as a two-character tag name.
                p.barcode = Some([
                    b.first().copied().unwrap_or(0),
                    if b.is_empty() {
                        0
                    } else {
                        b.get(1).copied().unwrap_or(0)
                    },
                ]);
            }
            BARCODE_NAME => bc_name = true,
            BARCODE_RGX => {
                bc_name = true;
                bc_regex = Some(optarg);
            }
            USE_READ_GROUPS => p.read_groups = true,
            JSON => {
                p.json = true;
                p.do_stats = true;
            }
            DUPLICATE_COUNT => p.dc = true,
            MOVE_UMI => p.move_umi = true,
            UMI_SEP => p.umi_sep = optarg.as_bytes().first().copied().unwrap_or(0),
            _ if c == '?' as u32 => return usage(),
            _ => {
                if !ga.apply(c, &optarg) {
                    return usage();
                }
            }
        }
    }
    let pos = &parsed.positional;
    if pos.len() < 2 {
        return usage();
    }
    if p.barcode.is_some() && bc_name {
        return err(
            "error, cannot specify --barcode-tag and --barcode-name (or --barcode-rgx) at same time.\n",
        );
    }
    if p.move_umi && !bc_name {
        return err("error, --move-umi-to-tag requires --barcode-name or --barcode-rgx.\n");
    }
    if p.move_umi && p.barcode.is_some() {
        return err(
            "error, --move-umi-to-tag cannot be used with --barcode-tag (UMI is already in a tag).\n",
        );
    }
    if p.opt_dist < 0 {
        p.opt_dist = 0;
    }
    if p.max_length < 0 {
        p.max_length = 300;
    }
    if let Some(rx) = &regex {
        let o = regex_order.as_bytes();
        let starts = |s: &[u8]| o.len() >= s.len() && &o[..s.len()] == s;
        let (x, y, t) = if starts(b"txy") || starts(b"tyx") {
            (2, 3, 1)
        } else if starts(b"xyt") || starts(b"yxt") {
            (1, 2, 3)
        } else if starts(b"xty") || starts(b"ytx") {
            (1, 3, 2)
        } else if starts(b"xy") || starts(b"yx") {
            (1, 2, 0)
        } else {
            return err(&format!(
                "error,  could not recognise regex coordinate order \"{regex_order}\".\n"
            ));
        };
        match posix::compile(rx.as_bytes()) {
            Ok(re) => p.coords = Some(CoordRegex { re, x, y, t }),
            Err(m) => return err(&format!("error, regex fail \"{m}\"\n")),
        }
    }
    if bc_name {
        let rx = bc_regex.as_deref().unwrap_or(BC_NAME_RGX);
        match posix::compile(rx.as_bytes()) {
            Ok(re) => p.bc_rgx = Some(re),
            Err(m) => return err(&format!("error, barcode regex fail \"{m}\"\n")),
        }
    }
    let (in_fn, out_fn) = (&pos[0], &pos[1]);
    // wmode "w" + ("0" with -u) + "b"; a known extension replaces only the final "b".
    let letters = htsopts::mode_from_extension(out_fn).unwrap_or("b");
    let out_kind = ga.out_kind(letters, uncompressed.then_some(0));
    let (read_threads, threads) = ga.io_threads(out_kind.map_or(OutKind::Sam, |k| k.0));
    let (mut input, mut header) = match ga.open_input_checked(in_fn, read_threads) {
        Ok(x) => x,
        Err(OpenError::Open(e)) => {
            return err(&format!(
                "error, failed to open \"{in_fn}\" for input: {}",
                errno_text(&e)
            ));
        }
        Err(OpenError::Header) => return err("error reading header\n"),
    };
    // The input filter moves into the reader below, which keeps what htslib leaves behind.
    let filter = ga.input_filter(&header);
    input.set_filter(None);
    let mut input = StaleTail { input, filter };
    // Looking `SO` up builds htslib's header records from the reference list: an `@SQ` length the
    // input reference sanitised is written as the list has it.
    if header.sync_ln().is_err() {
        return err("error reading header\n");
    }
    let (kind, level) = match out_kind {
        Ok(k) => k,
        Err(m) => return err(&format!("error, {m}.\n")),
    };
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
                return err(&format!(
                    "error, failed to open \"{out_fn}\" for output: {}",
                    errno_text(&e)
                ));
            }
        }
    };

    if tmpprefix.is_empty() {
        if out_fn != "-" {
            tmpprefix = format!("{out_fn}.");
        } else {
            tmpprefix.push('.');
        }
    }
    if std::fs::metadata(&tmpprefix).is_ok_and(|m| m.is_dir()) && !tmpprefix.ends_with('/') {
        tmpprefix.push('/');
    }
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as u32 ^ d.subsec_nanos());
    tmpprefix.push_str(&format!(
        "samtools.{}.{}.tmp",
        std::process::id(),
        t % 10000
    ));
    p.prefix = tmpprefix;
    p.arg_list = samx_core::pg::command_line();
    if !p.no_pg {
        p.pg = Some(p.arg_list.clone());
    }

    // auto_index: no index for stdout; `##idx##` names it (.bai → BAI), else `<out>.csi`.
    let index = ga.write_index.then(|| {
        if out_fn.is_empty() || out_fn == "-" {
            return Err(());
        }
        Ok(match out_fn.split_once("##idx##") {
            Some((_, i)) => {
                let ms = if i.len() >= 4 && i.ends_with(".bai") {
                    0
                } else {
                    14
                };
                (i.to_string(), ms)
            }
            None if kind == OutKind::Cram => (format!("{out_fn}.crai"), 14),
            None => (format!("{out_fn}.csi"), 14),
        })
    });

    let cram = if kind == OutKind::Cram {
        match ga.cram_options(uncompressed.then_some(0)) {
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
    let res = mark_duplicates(&mut p, &mut input, &mut header, &mut w, index);
    let closed = w.finish();
    let mut code = 0u8;
    let index_name = match res {
        Ok(n) => n,
        Err(Fail(lines)) => {
            let _ = std::io::stdout().flush();
            for l in lines {
                eprintln!("{l}");
                // The C messages end in "\n", which `print_error` turns into a blank line.
                if l.starts_with("samtools markdup: error") {
                    eprintln!();
                }
            }
            code = 1;
            None
        }
    };
    match closed {
        Err(_) => {
            print_error("error closing output file.\n");
            code = 1;
        }
        Ok(idx) => {
            if let (Some(name), Some(idx)) = (index_name, idx) {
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
                    print_error(&format!("error, writing index failed: {m}\n"));
                    code = 1;
                }
            }
        }
    }
    Ok(code)
}
