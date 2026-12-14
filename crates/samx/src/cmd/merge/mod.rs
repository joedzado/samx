//! `samx merge`: a port of samtools 1.25 `bam_merge` (`bam_sort.c`). The merge itself is
//! `samx_core::sort::merge`.

use std::io::Write;
use std::path::PathBuf;

use anyhow::Result;
use samx_core::region::Region;
use samx_core::sort::{self, Diag, MergeConfig, OutKind, SortOrder};

use super::sort::getopt::{self, Ev, code};
use super::sort::{OutFmt, add_fmt_option, mode_from_extension, parse_int_value, parse_out_format};
use super::view::bed::Bed;

const USAGE: &str = "\
Usage: samtools merge [options] -o <out.bam> [options] <in1.bam> ... <inN.bam>
   or: samtools merge [options] <out.bam> <in1.bam> ... <inN.bam>

Options:
  -n         Input files are sorted by read name (natural)
  -N         Input files are sorted by read name (ASCII)
  -t TAG     Input files are sorted by TAG value
  -r         Attach RG tag (inferred from file names)
  -u         Uncompressed BAM output
  -f         Overwrite the output BAM if exist
  -o FILE    Specify output file via option instead of <out.bam> argument
  -1         Compress level 1
  -l INT     Compression level, from 0 to 9 [-1]
  -R STR     Merge file in the specified region STR [all]
  -h FILE    Copy the header in FILE to <out.bam> [in1.bam]
  -c         Combine @RG headers with colliding IDs [alter IDs to be distinct]
  -p         Combine @PG headers with colliding IDs [alter IDs to be distinct]
  -s VALUE   Override random seed
  -b FILE    List of input BAM filenames, one per line [null]
  -X         Use customized index files
  -L FILE    Specify a BED file for multiple region filtering [null]
  --no-PG    do not add a PG line
  --template-coordinate Input files are sorted by template-coordinate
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

fn usage_err() -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}");
    Ok(1)
}

fn error(msg: impl std::fmt::Display) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools merge: {msg}");
}

/// samtools' `parse_long_value(optarg, &v, 10)`: all of the string is a `long`.
fn parse_long_value(s: &str) -> Option<i64> {
    let t = s.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
    let digits = t.strip_prefix(['+', '-']).unwrap_or(t);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    t.parse::<i64>().ok()
}

/// `hts_readlines`: the lines of a (plain or gzip) text file, or the comma separated list after a
/// leading `:` when no such file can be opened. Empty lines are skipped.
fn read_lines(name: &str) -> Option<Vec<String>> {
    use std::io::Read;
    if let Ok(raw) = samx_core::io::read_file(name) {
        let data = if raw.starts_with(&[0x1f, 0x8b]) {
            let mut out = Vec::new();
            flate2::read::MultiGzDecoder::new(&raw[..])
                .read_to_end(&mut out)
                .ok()?;
            out
        } else {
            raw
        };
        return Some(
            data.split(|&b| b == b'\n')
                .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
                .filter(|l| !l.is_empty())
                .map(|l| String::from_utf8_lossy(l).into_owned())
                .collect(),
        );
    }
    name.strip_prefix(':')
        .map(|l| l.split(',').map(str::to_string).collect())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Coordinate,
    QueryName,
    Template,
}

pub fn run(args: &[String]) -> Result<u8> {
    if args.is_empty() {
        let _ = write!(std::io::stdout(), "{USAGE}");
        return Ok(0);
    }
    let parsed = getopt::parse_with(args, "hRo@lsbOtL", "nNru1fcpX");
    let mut ret: u8 = 0;
    let (mut attach_rg, mut force, mut uncomp) = (false, false, false);
    let (mut combine_rg, mut combine_pg) = (false, false);
    let mut level: i32 = -1;
    let mut kind = Kind::Coordinate;
    let mut natural = true;
    let mut sort_tag: Option<String> = None;
    let mut fn_headers: Option<String> = None;
    let mut reg: Option<String> = None;
    let mut fn_bed: Option<String> = None;
    let mut fnout: Option<String> = None;
    let mut seed: i64 = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    let mut files: Vec<String> = Vec::new();
    let mut has_index_file = false;
    let mut no_pg = false;
    let mut out_fmt: Option<OutFmt> = None;
    let mut out_opts: Vec<(String, String)> = Vec::new();
    let mut in_opts: Vec<(String, String)> = Vec::new();
    let mut reference: Option<String> = None;
    let mut nthreads: i32 = samx_core::threads::default_extra() as i32; // `-@` overrides
    let mut write_index = false;

    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("merge: {m}");
                return usage_err();
            }
        };
        match c {
            code::NO_PG => no_pg = true,
            code::TEMPLATE_COORDINATE => kind = Kind::Template,
            code::INPUT_FMT_OPTION => {
                if !add_fmt_option(&mut in_opts, &optarg) {
                    return usage_err();
                }
            }
            code::OUTPUT_FMT_OPTION => {
                if !add_fmt_option(&mut out_opts, &optarg) {
                    return usage_err();
                }
            }
            code::REFERENCE => {
                in_opts.push(("reference".into(), optarg.clone()));
                out_opts.push(("reference".into(), optarg.clone()));
                reference = Some(optarg);
            }
            code::WRITE_INDEX => write_index = true,
            code::VERBOSITY => {
                if let Some(n) = parse_int_value(&optarg) {
                    samx_core::hts_log::set_verbosity(n);
                }
                if parse_int_value(&optarg).is_none() {
                    eprintln!("Invalid verbosity value.");
                    return usage_err();
                }
            }
            _ => match char::from_u32(c).unwrap_or('\0') {
                'r' => attach_rg = true,
                'f' => force = true,
                'h' => fn_headers = Some(optarg),
                'N' => {
                    natural = false;
                    kind = Kind::QueryName;
                }
                'n' => kind = Kind::QueryName,
                'o' => fnout = Some(optarg),
                't' => sort_tag = Some(optarg),
                '1' => level = 1,
                'u' => {
                    uncomp = true;
                    level = 0;
                }
                'R' => reg = Some(optarg),
                'l' => match parse_int_value(&optarg) {
                    Some(l) => level = l,
                    None => {
                        eprintln!("Invalid compression level");
                        return Ok(1);
                    }
                },
                'c' => combine_rg = true,
                'p' => combine_pg = true,
                's' => match parse_long_value(&optarg) {
                    Some(s) => seed = s,
                    None => {
                        eprintln!("Invalid random seed");
                        return Ok(1);
                    }
                },
                'X' => has_index_file = true,
                'L' => fn_bed = Some(optarg),
                'b' => {
                    if has_index_file {
                        eprintln!("Error: The -b option cannot be combined with -X");
                        return Ok(1);
                    }
                    match read_lines(&optarg) {
                        Some(l) => files.extend(l),
                        None => {
                            error(format!("Invalid file list \"{optarg}\""));
                            ret = 1;
                        }
                    }
                }
                'O' => {
                    if !parse_out_format(&mut out_fmt, &mut out_opts, &optarg) {
                        return usage_err();
                    }
                }
                '@' => match parse_int_value(&optarg) {
                    Some(n) => nthreads = n,
                    None => {
                        eprintln!("Invalid threads value.");
                        return usage_err();
                    }
                },
                _ => return usage_err(),
            },
        }
        // SAM format with compression enabled implies SAM.bgzf
        if let Some(OutFmt::Sam { bgzf }) = &mut out_fmt
            && out_opts.iter().any(|(n, _)| n == "level")
        {
            *bgzf = true;
        }
    }

    let order = match (&sort_tag, kind) {
        (Some(t), k) => {
            let b = t.as_bytes();
            let t0 = b.first().copied().unwrap_or(0);
            let t1 = if t0 != 0 {
                b.get(1).copied().unwrap_or(0)
            } else {
                0
            };
            SortOrder::Tag {
                tag: [t0, t1],
                by_name: k == Kind::QueryName,
                natural,
            }
        }
        (None, Kind::QueryName) => SortOrder::QueryName { natural },
        (None, Kind::Template) => SortOrder::TemplateCoordinate,
        (None, Kind::Coordinate) => SortOrder::Coordinate,
    };

    let mut positional = parsed.positional.into_iter();
    if fnout.is_none() {
        fnout = positional.next();
    }
    let rest: Vec<String> = positional.collect();
    let Some(fnout) = fnout else {
        error("You must at least specify the output file");
        return usage_err();
    };

    if !force && fnout != "-" && std::fs::metadata(&fnout).is_ok_and(|m| m.is_file()) {
        let _ = std::io::stdout().flush();
        eprintln!("[bam_merge] File '{fnout}' exists. Please apply '-f' to overwrite. Abort.");
        return Ok(1);
    }

    let n_from_list = files.len();
    let mut index_files = None;
    if has_index_file {
        if !rest.len().is_multiple_of(2) {
            eprintln!("Odd number of filenames detected! Each BAM file should have an index file");
            return Ok(1);
        }
        let n = rest.len() / 2;
        let mut idx = vec![String::new(); n_from_list];
        idx.extend(rest[n..].iter().cloned());
        index_files = Some(idx);
        files.extend(rest[..n].iter().cloned());
    } else {
        files.extend(rest);
    }
    if files.is_empty() {
        error("You must specify at least one (and usually two or more) input files");
        return usage_err();
    }
    if reg.is_some() && fn_bed.is_some() {
        error("You must specify either a BED file or a region");
        return Ok(1);
    }

    // The output format, as `sort` works it out: "wb", the extension's letters, the level digit,
    // then -O.
    let letters = mode_from_extension(&fnout).unwrap_or("b");
    let mut fmt_code = if letters.contains('b') {
        Some('b')
    } else if letters.contains('c') {
        Some('c')
    } else {
        None
    };
    let mut z = letters.contains('z');
    let fastx = letters.contains('f') || letters.contains('F');
    match out_fmt {
        Some(OutFmt::Bam) => fmt_code = Some('b'),
        Some(OutFmt::Cram) => fmt_code = Some('c'),
        Some(OutFmt::Sam { bgzf }) => {
            fmt_code = None;
            z |= bgzf;
        }
        None => {}
    }
    let out_kind = match fmt_code {
        Some('b') => OutKind::Bam,
        Some(_) => OutKind::Cram,
        None if fastx => {
            error("FASTQ/FASTA output is not supported");
            return Ok(1);
        }
        None if z => OutKind::SamGz,
        None => OutKind::Sam,
    };
    let mut out_level = if level >= 0 { level.min(9) } else { -1 };
    if let Some((_, v)) = out_opts.iter().rev().find(|(n, _)| n == "level") {
        out_level = v.trim().parse().unwrap_or(out_level);
    }
    let cram = if out_kind == OutKind::Cram {
        match super::htsopts::cram_options((level >= 0).then_some(level), &out_opts) {
            Some(o) => Some(o),
            None => return Ok(1),
        }
    } else {
        None
    };

    let bed_regions = match &fn_bed {
        None => None,
        Some(path) => match Bed::read(path) {
            Ok(b) => Some(
                b.merged()
                    .into_iter()
                    .map(|(name, beg, end)| Region::Ref {
                        name,
                        start: beg + 1,
                        end: Some(end),
                    })
                    .collect::<Vec<_>>(),
            ),
            Err(_) => {
                eprintln!("[bam_merge_core2] Could not read BED file: \"{path}\"");
                return Ok(1);
            }
        },
    };

    let reference = in_opts
        .iter()
        .rev()
        .find(|(n, _)| n == "reference")
        .map(|(_, v)| v.clone())
        .or(reference)
        .map(PathBuf::from);
    let cfg = MergeConfig {
        inputs: files,
        index_files,
        header_file: fn_headers,
        reference,
        decode_md: super::htsopts::decode_md(&in_opts),
        filter_expr: samx_core::sort::filter_expr(
            in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        ),
        order,
        output: fnout,
        out_kind,
        level: out_level,
        cram,
        write_index,
        threads: if uncomp { 1 } else { nthreads.max(1) as usize },
        attach_rg,
        combine_rg,
        combine_pg,
        region: reg,
        bed_regions,
        seed,
        pg: (!no_pg).then(samx_core::pg::command_line),
    };
    match sort::merge(&cfg) {
        Ok(()) => Ok(ret),
        Err(e) => {
            let _ = std::io::stdout().flush();
            for d in &e.0 {
                match d {
                    Diag::Sort(m) => eprintln!("samtools merge: {m}"),
                    Diag::Raw(m) if m.is_empty() => {}
                    Diag::Raw(m) => eprintln!("{m}"),
                }
            }
            Ok(1)
        }
    }
}
