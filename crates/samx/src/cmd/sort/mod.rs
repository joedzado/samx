//! `samx sort`: a port of samtools 1.25 `bam_sort` (`bam_sort.c`). The sort itself is
//! `samx_core::sort`.

pub(crate) mod getopt;

use std::io::{IsTerminal, Write};
use std::path::PathBuf;

use anyhow::Result;
use samx_core::sort::{self, Diag, OutKind, SortConfig, SortOrder};

use getopt::{Ev, code};

/// `SORT_DEFAULT_MEGS_PER_THREAD`
const SORT_DEFAULT_MEGS_PER_THREAD: usize = 768;
/// `SORT_MIN_MEGS_PER_THREAD`
const SORT_MIN_MEGS_PER_THREAD: usize = 1;

const USAGE: &str = "\
Usage: samtools sort [options...] [in.bam]
Options:
  -l INT     Set compression level, from 0 (uncompressed) to 9 (best)
  -u         Output uncompressed data (equivalent to -l 0)
  -m INT     Set maximum memory per thread; suffix K/M/G recognized [768M]
  -M         Use minimiser for clustering unaligned/unplaced reads
  -R         Do not use reverse strand (only compatible with -M)
  -K INT     Kmer size to use for minimiser [20]
  -I FILE    Order minimisers by their position in FILE FASTA
  -w INT     Window size for minimiser indexing via -I ref.fa [100]
  -H         Squash homopolymers when computing minimiser
  -n         Sort by read name (natural): cannot be used with samtools index
  -N         Sort by read name (ASCII): cannot be used with samtools index
  -t TAG     Sort by value of TAG. Uses position as secondary index (or read name if -n is set)
  -o FILE    Write final output to FILE rather than standard output
  -T PREFIX  Write temporary files to PREFIX.nnnn.bam
      --no-PG
               Do not add a PG line
      --template-coordinate
               Sort by template-coordinate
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
    eprintln!("samtools sort: {msg}");
}

/// samtools' `parse_int_value`: `strtol(…, 10)` that must consume the whole string and fit an
/// `int`.
pub(crate) fn parse_int_value(s: &str) -> Option<i32> {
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

/// htslib `hts_opt_add` validation (values are checked, then only `level` and `reference` are
/// used).
pub(crate) fn add_fmt_option(opts: &mut Vec<(String, String)>, arg: &str) -> bool {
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

/// `-O` format: `None` is SAM (with whether BGZF was asked for), `Some('b')` BAM, `Some('c')`
/// CRAM.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OutFmt {
    Sam { bgzf: bool },
    Bam,
    Cram,
}

/// htslib `hts_parse_format`: `fmt[,opt[=val]]...`.
pub(crate) fn parse_out_format(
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
/// (`None` when the extension is not an alignment format, leaving samtools' "wb").
pub(crate) fn mode_from_extension(name: &str) -> Option<&'static str> {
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

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt::parse(args);
    let mut max_mem: usize = SORT_DEFAULT_MEGS_PER_THREAD << 20;
    let mut o_seen = false;
    let mut level: i32 = -1;
    let mut no_pg = false;
    // SamOrder before -t is applied: Coordinate, QueryName, TemplateCoordinate or MinHash.
    let mut query_name = false;
    let mut template = false;
    let mut minhash = false;
    let mut natural = true;
    let mut sort_tag: Option<String> = None;
    let mut fnout = String::from("-");
    let mut tmpprefix = String::new();
    let mut out_fmt: Option<OutFmt> = None;
    let mut out_opts: Vec<(String, String)> = Vec::new();
    let mut in_opts: Vec<(String, String)> = Vec::new();
    let mut reference: Option<String> = None;
    let mut nthreads: i32 = 0;
    let mut threads_given = false;
    let mut write_index = false;
    let mut verbosity: i32 = 3;

    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("sort: {m}");
                return usage_err();
            }
        };
        let ch = char::from_u32(c).unwrap_or('\0');
        match c {
            _ if ch == 'o' => {
                fnout = optarg;
                o_seen = true;
            }
            _ if ch == 'N' => {
                natural = false;
                set_order(&mut query_name, &mut template, &mut minhash, 'n');
            }
            _ if ch == 'n' => set_order(&mut query_name, &mut template, &mut minhash, 'n'),
            _ if ch == 't' => sort_tag = Some(optarg),
            _ if ch == 'm' => max_mem = sort::parse_mem_arg(&optarg),
            _ if ch == 'T' => tmpprefix.push_str(&optarg),
            _ if ch == 'l' => match parse_int_value(&optarg) {
                Some(l) => level = l,
                None => {
                    eprintln!("Invalid compression level");
                    return usage_err();
                }
            },
            _ if ch == 'u' => level = 0,
            code::NO_PG => no_pg = true,
            code::TEMPLATE_COORDINATE => {
                set_order(&mut query_name, &mut template, &mut minhash, 't')
            }
            _ if ch == 'M' || ch == 'I' => {
                set_order(&mut query_name, &mut template, &mut minhash, 'M')
            }
            _ if ch == 'H' || ch == 'R' => {}
            _ if ch == 'w' => {
                if parse_int_value(&optarg).is_none() {
                    eprintln!("Invalid window");
                    return usage_err();
                }
            }
            _ if ch == 'K' => {
                if parse_int_value(&optarg).is_none() {
                    eprintln!("Invalid kmer");
                    return usage_err();
                }
            }
            _ if ch == 'O' => {
                if !parse_out_format(&mut out_fmt, &mut out_opts, &optarg) {
                    return usage_err();
                }
            }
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
            _ if ch == '@' => match parse_int_value(&optarg) {
                Some(n) => {
                    nthreads = n;
                    threads_given = true;
                }
                None => {
                    eprintln!("Invalid threads value.");
                    return usage_err();
                }
            },
            code::WRITE_INDEX => write_index = true,
            code::VERBOSITY => match parse_int_value(&optarg) {
                Some(v) => verbosity = v,
                None => {
                    eprintln!("Invalid verbosity value.");
                    return usage_err();
                }
            },
            _ => return usage_err(),
        }
        // SAM format with compression enabled implies SAM.bgzf
        if let Some(OutFmt::Sam { bgzf }) = &mut out_fmt
            && out_opts.iter().any(|(n, _)| n == "level")
        {
            *bgzf = true;
        }
    }

    let order = match (&sort_tag, query_name, template) {
        (Some(t), _, _) => {
            let b = t.as_bytes();
            let t0 = b.first().copied().unwrap_or(0);
            let t1 = if t0 != 0 {
                b.get(1).copied().unwrap_or(0)
            } else {
                0
            };
            Some(SortOrder::Tag {
                tag: [t0, t1],
                by_name: query_name,
                natural,
            })
        }
        (None, true, _) => Some(SortOrder::QueryName { natural }),
        (None, _, true) => Some(SortOrder::TemplateCoordinate),
        _ if minhash => None,
        _ => Some(SortOrder::Coordinate),
    };

    let positional = parsed.positional;
    let nargs = positional.len();
    if nargs == 0 && std::io::stdin().is_terminal() {
        print!("{}", USAGE);
        return Ok(0);
    } else if nargs >= 2 {
        if nargs == 2 {
            let _ = std::io::stdout().flush();
            eprintln!(
                "[bam_sort] Use -T PREFIX / -o FILE to specify temporary and final output files"
            );
        }
        return usage_err();
    }

    if write_index && !matches!(order, Some(SortOrder::Coordinate) | None) {
        eprintln!(
            "[W::bam_sort] Ignoring --write-index as it only works for position sorted files."
        );
        write_index = false;
    }

    if max_mem < (SORT_MIN_MEGS_PER_THREAD << 20) {
        complain_about_memory_setting(max_mem);
        return Ok(1);
    }

    let Some(order) = order else {
        error("minimiser sorting (-M / -I) is not supported yet");
        return Ok(1);
    };

    // modeout: "wb", the extension's letters over the "b", then the level digit; -O then sets
    // the format code (hts_open_format).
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

    if tmpprefix.is_empty() {
        if fnout != "-" {
            let base = fnout
                .split_once("##idx##")
                .map_or(fnout.as_str(), |(f, _)| f);
            tmpprefix.push_str(base);
            tmpprefix.push_str(".tmp");
        } else {
            tmpprefix.push('.');
        }
    }
    if std::fs::metadata(&tmpprefix).is_ok_and(|m| m.is_dir()) {
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_secs() as u32 ^ d.subsec_micros())
            .unwrap_or(0);
        if !tmpprefix.ends_with('/') && !(cfg!(windows) && tmpprefix.ends_with('\\')) {
            tmpprefix.push('/');
        }
        tmpprefix.push_str(&format!(
            "samtools.{}.{}.tmp",
            std::process::id(),
            t % 10000
        ));
    }

    let input = positional.first().cloned().unwrap_or_else(|| "-".into());
    let reference = in_opts
        .iter()
        .rev()
        .find(|(n, _)| n == "reference")
        .map(|(_, v)| v.clone())
        .or(reference)
        .map(PathBuf::from);
    let cfg = SortConfig {
        input: input.clone(),
        reference,
        decode_md: super::htsopts::decode_md(&in_opts),
        order,
        max_mem,
        threads: nthreads.max(1) as usize,
        // Without `-@`, a few threads for (de)compression only (samx_core::threads).
        io_threads: if threads_given {
            nthreads.max(1) as usize
        } else {
            samx_core::threads::default_extra().max(1)
        },
        tmp_prefix: tmpprefix,
        output: fnout,
        out_kind,
        level: out_level,
        cram,
        write_index,
        pg: (!no_pg).then(samx_core::pg::command_line),
        verbose: verbosity >= 2,
    };
    match sort::sort(&cfg) {
        Ok(()) => Ok(0),
        Err(e) => {
            let _ = std::io::stdout().flush();
            for d in &e.0 {
                match d {
                    Diag::Sort(m) => eprintln!("samtools sort: {m}"),
                    Diag::Raw(m) if m.is_empty() => {}
                    Diag::Raw(m) => eprintln!("{m}"),
                }
            }
            if e.open_failed() && o_seen && nargs > 0 && mode_from_extension(&input).is_none() {
                eprintln!(
                    "[bam_sort] Note the <out.prefix> argument has been replaced by -T/-o options"
                );
            }
            Ok(1)
        }
    }
}

/// The `sam_order` switch: `n` QueryName, `t` TemplateCoordinate, `M` MinHash (last one wins).
fn set_order(query_name: &mut bool, template: &mut bool, minhash: &mut bool, o: char) {
    *query_name = o == 'n';
    *template = o == 't';
    *minhash = o == 'M';
}

fn complain_about_memory_setting(max_mem: usize) {
    let mut m = max_mem;
    let mut suffix = "";
    let nine_k = 9usize << 10;
    if m > nine_k {
        m >>= 10;
        suffix = "K";
    }
    if m > nine_k {
        m >>= 10;
        suffix = "M";
    }
    let _ = std::io::stdout().flush();
    eprint!(
        "[bam_sort] -m setting ({m}{suffix} bytes) is less than the minimum required ({SORT_MIN_MEGS_PER_THREAD}M).\n\n\
Trying to run with -m too small can lead to the creation of a very large number\n\
of temporary files.  This may make sort fail due to it exceeding limits on the\n\
number of files it can have open at the same time.\n\n\
Please check your -m parameter.  It should be an integer followed by one of the\n\
letters K (for kilobytes), M (megabytes) or G (gigabytes).  You should ensure it\n\
is at least the minimum above, and much higher if you are sorting a large file.\n"
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extensions() {
        assert_eq!(mode_from_extension("a.bam"), Some("b"));
        assert_eq!(mode_from_extension("a.SAM"), Some(""));
        assert_eq!(mode_from_extension("a.sam.gz"), Some("z"));
        assert_eq!(mode_from_extension("a.bam##idx##a.bai"), Some("b"));
        assert_eq!(mode_from_extension("-"), None);
        assert_eq!(mode_from_extension("x.txt"), None);
        assert_eq!(mode_from_extension("dir.bam/x"), None);
    }

    #[test]
    fn ints() {
        assert_eq!(parse_int_value("12"), Some(12));
        assert_eq!(parse_int_value("012"), Some(12));
        assert_eq!(parse_int_value("-3"), Some(-3));
        assert_eq!(parse_int_value("0x10"), None);
        assert_eq!(parse_int_value("1k"), None);
        assert_eq!(parse_int_value(""), None);
        assert_eq!(parse_int_value("99999999999"), None);
    }
}
