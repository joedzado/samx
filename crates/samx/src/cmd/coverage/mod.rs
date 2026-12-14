//! `samx coverage`: per-reference coverage table or ASCII/UTF-8 histogram, a port of samtools
//! 1.25 `coverage.c` on top of a port of htslib's multi-file pileup (`pileup.rs`).
//!
//! Quirks kept on purpose (each matches samtools 1.25):
//! - Option errors and `-h` print the usage to stdout and exit 0.
//! - `--rf` keeps reads with *any* of the flags set; `--ff` replaces the default filter.
//! - References with pileup output are reported first (in data order), then the others.
//! - The histogram width defaults to the terminal width of stderr (or `$COLUMNS`) minus 40, but
//!   `-o` (any value) makes it 50; `-w` <= 0 means the terminal width again.
//! - `Mean mapQ` of a histogram with no reads is `-nan`.

mod cfmt;
pub mod fuzzing;
mod pileup;
mod pileup_ref;

use std::io::{self, Write};

use anyhow::Result;

use crate::cmd::depth::getopt::{self, Ev, LongOpt, code};
use crate::cmd::depth::input::{self, Input, OpenError, OpenOpts, Rec};
use crate::cmd::depth::{FmtOpt, fmt_option, parse_int_value};
use pileup::{Engine, Mplp, Plp};
use pileup_ref::RefPlp;
use samx_core::rawbam::RefSeq;

const USAGE: &str = "\
Usage: samtools coverage [options] in1.bam [in2.bam [...]]

Input options:
  -b, --bam-list FILE     list of input BAM filenames, one per line
  -l, --min-read-len INT  ignore reads shorter than INT bp [0]
  -q, --min-MQ INT        mapping quality threshold [0]
  -Q, --min-BQ INT        base quality threshold [0]
  --rf <int|str>          required flags: skip reads with mask bits unset []
  --ff <int|str>          filter flags: skip reads with mask bits set\x20
                                      [UNMAP,SECONDARY,QCFAIL,DUP]
  -d, --depth INT         maximum allowed coverage depth [1000000].
                          If 0, depth is set to the maximum integer value,
                          effectively removing any depth limit.
      --min-depth INT     minimum coverage depth below which a position\x20
                          to be ignored [1]
Output options:
  -m, --histogram         show histogram instead of tabular output
  -D, --plot-depth        plot depth instead of tabular output
  -A, --ascii             show only ASCII characters in histogram
  -o, --output FILE       write output to FILE [stdout]
  -H, --no-header         don't print a header in tabular mode
  -w, --n-bins INT        number of bins in histogram [terminal width - 40]
  -r, --region REG        show specified region. Format: chr:start-end.\x20
  -h, --help              help (this page)

Generic options:
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

See manpage for additional details.
  rname       Reference name / chromosome
  startpos    Start position
  endpos      End position (or sequence length)
  numreads    Number reads aligned to the region (after filtering)
  covbases    Number of covered bases with depth >= 1
  coverage    Percentage of covered bases [0..100]
  meandepth   Mean depth of coverage
  meanbaseq   Mean baseQ in covered region
  meanmapq    Mean mapQ of selected reads
";

const RF: i32 = 1;
const FF: i32 = 2;
const MIN_DEPTH: i32 = 3;
const SHORT: &str = "Ao:l:q:Q:hHw:r:b:md:D";
const LONG: &[LongOpt] = &[
    // SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 0, '-')
    ("input-fmt", true, code::DISABLED),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, code::DISABLED),
    ("output-fmt-option", true, code::DISABLED),
    ("reference", true, code::REFERENCE),
    ("threads", true, code::DISABLED),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("rf", true, RF),
    ("ff", true, FF),
    ("incl-flags", true, RF),
    ("excl-flags", true, FF),
    ("bam-list", true, 'b' as i32),
    ("min-read-len", true, 'l' as i32),
    ("min-MQ", true, 'q' as i32),
    ("min-mq", true, 'q' as i32),
    ("min-BQ", true, 'Q' as i32),
    ("min-bq", true, 'Q' as i32),
    ("histogram", false, 'm' as i32),
    ("ascii", false, 'A' as i32),
    ("plot-depth", false, 'D' as i32),
    ("output", true, 'o' as i32),
    ("no-header", false, 'H' as i32),
    ("n-bins", true, 'w' as i32),
    ("region", true, 'r' as i32),
    ("help", false, 'h' as i32),
    ("depth", true, 'd' as i32),
    ("min-depth", true, MIN_DEPTH),
];

fn usage() -> Result<u8> {
    print!("{USAGE}");
    let _ = io::stdout().flush();
    Ok(0)
}

/// What coverage.c prints for a `?` from `getopt_long` with `opterr = 0`: a bad short option
/// (or a long option missing or refusing its argument, whose `optopt` is its value) is
/// `invalid option -- 'c'`, any other bad long option `unrecognised option '<word>'`.
fn getopt_error(m: &str) -> Option<String> {
    if m.starts_with("invalid option -- ") {
        return Some(m.to_string());
    }
    if let Some(r) = m.strip_prefix("option requires an argument -- ") {
        return Some(format!("invalid option -- {r}"));
    }
    if let Some(r) = m.strip_prefix("unrecognized option ") {
        return Some(format!("unrecognised option {r}"));
    }
    let word = m.strip_prefix("option '")?;
    if let Some(w) = word
        .split("' is ambiguous")
        .next()
        .filter(|_| m.contains("is ambiguous"))
    {
        return Some(format!("unrecognised option '{w}'"));
    }
    let name = word.strip_prefix("--")?.split('\'').next()?;
    let c = LONG.iter().find(|(n, _, _)| *n == name)?.2;
    Some(format!("invalid option -- '{}'", char::from_u32(c as u32)?))
}

fn err(msg: impl std::fmt::Display) {
    eprintln!("samtools coverage: {msg}");
}

#[derive(Clone, Copy, Default)]
struct Stats {
    n_covered_bases: u64,
    summed_coverage: u64,
    summed_baseq: u64,
    summed_mapq: u64,
    quality_bases: u64,
    n_reads: u32,
    n_selected_reads: u32,
    covered: bool,
    beg: i64,
    end: i64,
    bin_width: i64,
}

struct Filter {
    min_mapq: i32,
    min_len: i32,
    fail_flags: i32,
    required_flags: i32,
}

/// `read_bam`: next record passing the filters, counting reads per reference on the way.
fn read_bam(input: &mut Input, f: &Filter, stats: &mut [Stats], b: &mut Rec) -> io::Result<bool> {
    let nref = input.refs.len() as i32;
    loop {
        if !input.next(b)? {
            return Ok(false);
        }
        let counted = b.tid >= 0 && b.tid < nref;
        let st = if counted {
            stats.get_mut(b.tid as usize)
        } else {
            None
        };
        if let Some(s) = st {
            s.n_reads = s.n_reads.wrapping_add(1);
        }
        let flag = i32::from(b.flag);
        if f.fail_flags != 0 && flag & f.fail_flags != 0 {
            continue;
        }
        if f.required_flags != 0 && flag & f.required_flags == 0 {
            continue;
        }
        if i32::from(b.mapq) < f.min_mapq {
            continue;
        }
        if f.min_len != 0 && b.qlen() < i64::from(f.min_len) {
            continue;
        }
        if counted && let Some(s) = stats.get_mut(b.tid as usize) {
            s.n_selected_reads = s.n_selected_reads.wrapping_add(1);
            s.summed_mapq += u64::from(b.mapq);
        }
        return Ok(true);
    }
}

fn readable_bps(mut bp: f64) -> String {
    const UNITS: [&str; 5] = ["", "K", "M", "G", "T"];
    let mut i = 0;
    while bp >= 1000.0 && i < UNITS.len() - 1 {
        bp /= 1000.0;
        i += 1;
    }
    format!("{bp:.i$}{}", UNITS[i])
}

/// `center_text(text, buf, 10)`.
fn center_text(text: &str) -> String {
    let len = text.len() as i32;
    let width = 10;
    let padding = (width - len) / 2;
    let padding_ex = (width - len) % 2;
    if padding >= 1 {
        let w1 = (len + padding) as usize;
        let w2 = (padding - 1 + padding_ex).max(1) as usize;
        format!(" {text:>w1$}{:>w2$}", " ")
    } else {
        text.to_string()
    }
}

fn ratio(num: f64, den: f64) -> f64 {
    if den == 0.0 && num == 0.0 {
        // x86 0.0/0.0 is the negative default NaN (printed "-nan").
        -f64::NAN
    } else {
        num / den
    }
}

fn print_tabular_line<W: Write>(
    out: &mut W,
    h: &[RefSeq],
    s: &Stats,
    tid: usize,
    header: &mut bool,
) -> io::Result<()> {
    if *header {
        out.write_all(b"#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n")?;
        *header = false;
    }
    let region_len = (s.end - s.beg) as f64;
    out.write_all(&h[tid].name)?;
    let baseq = if s.quality_bases > 0 {
        s.summed_baseq as f64 / s.quality_bases as f64
    } else {
        0.0
    };
    let mapq = if s.n_selected_reads > 0 {
        s.summed_mapq as f64 / f64::from(s.n_selected_reads)
    } else {
        0.0
    };
    writeln!(
        out,
        "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        s.beg + 1,
        s.end,
        s.n_selected_reads,
        s.n_covered_bases,
        cfmt::g(ratio(100.0 * s.n_covered_bases as f64, region_len), 6),
        cfmt::g(ratio(s.summed_coverage as f64, region_len), 6),
        cfmt::g(baseq, 3),
        cfmt::g(mapq, 3),
    )
}

#[allow(clippy::too_many_arguments)]
fn print_hist<W: Write>(
    out: &mut W,
    h: &[RefSeq],
    s: &Stats,
    tid: usize,
    hist: &[u32],
    hist_size: usize,
    full_utf: bool,
    plot_coverage: bool,
) -> io::Result<()> {
    const BLOCK8: [&str; 8] = ["▁", "▂", "▃", "▄", "▅", "▆", "▇", "█"];
    const BLOCK2: [&str; 2] = [".", ":"];
    let blocks: &[&str] = if full_utf { &BLOCK8 } else { &BLOCK2 };
    let blockchar_len = blocks.len() as i32;
    let n_rows = 10;
    let region_len = (s.end - s.beg) as f64;
    let mult: u32 = if plot_coverage { 1 } else { 100 };
    let mut max_val = 0.0f64;
    let data: Vec<f64> = hist[..hist_size.min(hist.len())]
        .iter()
        .map(|&v| {
            let d = ratio(f64::from(mult.wrapping_mul(v)), s.bin_width as f64);
            if d > max_val {
                max_val = d;
            }
            d
        })
        .collect();
    writeln!(
        out,
        "{} ({}bp)",
        String::from_utf8_lossy(&h[tid].name),
        readable_bps(h[tid].len as f64)
    )?;
    let vline = if full_utf { "│" } else { "|" };
    let row_bin_size = max_val / f64::from(n_rows);
    let mut line = String::new();
    for i in (0..n_rows).rev() {
        line.clear();
        let current_bin = row_bin_size * f64::from(i);
        if plot_coverage {
            line.push_str(&format!(">{:8.1} ", f64::from(i) * row_bin_size));
        } else {
            line.push_str(&format!(">{current_bin:7.2}% "));
        }
        line.push_str(vline);
        for &d in &data {
            let v = (f64::from(blockchar_len) * (d - current_bin) / row_bin_size).round() - 1.0;
            let mut c = cfmt::to_int(v);
            if c < 0 {
                line.push(' ');
            } else {
                if c >= blockchar_len {
                    c = blockchar_len - 1;
                }
                line.push_str(blocks[c as usize]);
            }
        }
        line.push_str(vline);
        line.push(' ');
        match i {
            9 => line.push_str(&format!("Number of reads: {}", s.n_selected_reads)),
            8 => {
                let f = s.n_reads.wrapping_sub(s.n_selected_reads);
                if f > 0 {
                    line.push_str(&format!("    ({} filtered)", f as i32));
                }
            }
            7 => line.push_str(&format!(
                "Covered bases:   {}bp",
                readable_bps(s.n_covered_bases as f64)
            )),
            6 => line.push_str(&format!(
                "Percent covered: {}%",
                cfmt::g(ratio(100.0 * s.n_covered_bases as f64, region_len), 4)
            )),
            5 => line.push_str(&format!(
                "Mean coverage:   {}x",
                cfmt::g(ratio(s.summed_coverage as f64, region_len), 3)
            )),
            4 => {
                let v = if s.quality_bases > 0 {
                    s.summed_baseq as f64 / s.quality_bases as f64
                } else {
                    0.0
                };
                line.push_str(&format!("Mean baseQ:      {}", cfmt::g(v, 3)));
            }
            3 => line.push_str(&format!(
                "Mean mapQ:       {}",
                cfmt::g(
                    ratio(s.summed_mapq as f64, f64::from(s.n_selected_reads)),
                    3
                )
            )),
            1 => line.push_str(&format!(
                "Histo bin width: {}bp",
                readable_bps(s.bin_width as f64)
            )),
            0 => {
                if plot_coverage {
                    line.push_str(&format!("Histo max cov:   {}", cfmt::g(max_val, 5)));
                } else {
                    line.push_str(&format!("Histo max bin:   {}%", cfmt::g(max_val, 5)));
                }
            }
            _ => {}
        }
        line.push('\n');
        out.write_all(line.as_bytes())?;
    }
    let mut axis = format!("     {}", center_text(&readable_bps((s.beg + 1) as f64)));
    let mut rest = 10usize;
    while rest < 10 * (hist_size / 10) {
        axis.push_str(&center_text(&readable_bps(
            (s.beg + s.bin_width * rest as i64) as f64,
        )));
        rest += 10;
    }
    let last_padding = (hist_size % 10).max(1);
    axis.push_str(&format!("{:>last_padding$}", " "));
    axis.push_str(&center_text(&readable_bps(s.end as f64)));
    axis.push('\n');
    out.write_all(axis.as_bytes())
}

/// Terminal width as samtools finds it: `$COLUMNS`, else the size of the terminal on stderr
/// (Windows: the console on stdout); 0 if unknown.
fn terminal_columns() -> i32 {
    if let Ok(c) = std::env::var("COLUMNS") {
        return input::atoi(&c);
    }
    term::columns()
}

#[cfg(unix)]
mod term {
    use std::io::IsTerminal;

    #[repr(C)]
    struct Winsize {
        row: u16,
        col: u16,
        xpixel: u16,
        ypixel: u16,
    }
    #[cfg(target_env = "musl")]
    type IoctlReq = std::ffi::c_int;
    #[cfg(not(target_env = "musl"))]
    type IoctlReq = std::ffi::c_ulong;

    unsafe extern "C" {
        fn ioctl(fd: std::ffi::c_int, request: IoctlReq, ...) -> std::ffi::c_int;
    }

    #[cfg(any(
        target_os = "macos",
        target_os = "ios",
        target_os = "freebsd",
        target_os = "netbsd",
        target_os = "openbsd",
        target_os = "dragonfly",
        all(
            any(target_os = "linux", target_os = "android"),
            any(
                target_arch = "powerpc",
                target_arch = "powerpc64",
                target_arch = "sparc",
                target_arch = "sparc64",
                target_arch = "mips",
                target_arch = "mips64",
            )
        )
    ))]
    const TIOCGWINSZ: IoctlReq = 0x4008_7468;

    #[cfg(any(target_os = "solaris", target_os = "illumos"))]
    const TIOCGWINSZ: IoctlReq = 0x5468;

    #[cfg(not(any(
        target_os = "macos",
        target_os = "ios",
        target_os = "freebsd",
        target_os = "netbsd",
        target_os = "openbsd",
        target_os = "dragonfly",
        target_os = "solaris",
        target_os = "illumos",
        all(
            any(target_os = "linux", target_os = "android"),
            any(
                target_arch = "powerpc",
                target_arch = "powerpc64",
                target_arch = "sparc",
                target_arch = "sparc64",
                target_arch = "mips",
                target_arch = "mips64",
            )
        )
    )))]
    const TIOCGWINSZ: IoctlReq = 0x5413;

    pub fn columns() -> i32 {
        if !std::io::stderr().is_terminal() {
            return 0;
        }
        let mut w = Winsize {
            row: 0,
            col: 0,
            xpixel: 0,
            ypixel: 0,
        };
        // SAFETY: TIOCGWINSZ writes one `struct winsize` to the pointer, which is valid.
        let r = unsafe { ioctl(2, TIOCGWINSZ, &mut w as *mut Winsize) };
        if r == 0 { i32::from(w.col) } else { 0 }
    }
}

#[cfg(windows)]
mod term {
    #[repr(C)]
    #[derive(Default)]
    struct Info {
        size: [i16; 2],
        cursor: [i16; 2],
        attributes: u16,
        window: [i16; 4],
        max_size: [i16; 2],
    }
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetStdHandle(n: u32) -> *mut std::ffi::c_void;
        fn GetConsoleScreenBufferInfo(h: *mut std::ffi::c_void, info: *mut Info) -> i32;
    }
    pub fn columns() -> i32 {
        let mut info = Info::default();
        // SAFETY: plain Win32 calls; `info` is a valid CONSOLE_SCREEN_BUFFER_INFO.
        unsafe {
            let h = GetStdHandle(-11i32 as u32);
            if GetConsoleScreenBufferInfo(h, &mut info) != 0 {
                return i32::from(info.window[2]) - i32::from(info.window[0]) + 1;
            }
        }
        0
    }
}

#[cfg(not(any(unix, windows)))]
mod term {
    pub fn columns() -> i32 {
        0
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt::parse(args, SHORT, LONG);
    let mut max_depth: i32 = 1_000_000;
    let mut min_baseq = 0;
    let mut min_mapq = 0;
    let mut min_len = 0;
    let mut opt_n_bins: i32 = 50;
    let mut full_width = true;
    let mut output_file: Option<String> = None;
    let mut reg: Option<String> = None;
    let mut file_list: Option<String> = None;
    let mut fail_flags: i32 = 0x4 | 0x100 | 0x200 | 0x400;
    let mut required_flags: i32 = 0;
    let mut mindepth: i32 = 1;
    let mut print_header = true;
    let mut print_tabular = true;
    let mut print_histogram = false;
    let mut plot_coverage = false;
    let mut full_utf = true;
    let mut reference: Option<String> = None;
    let mut filter: Option<String> = None;
    for ev in parsed.events {
        let (c, arg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                if let Some(m) = getopt_error(&m) {
                    err(m);
                }
                return usage();
            }
        };
        match c {
            RF => {
                required_flags = input::str2flag(&arg);
                if required_flags < 0 {
                    eprintln!("Could not parse --rf {arg}");
                    return Ok(1);
                }
            }
            FF => {
                fail_flags = input::str2flag(&arg);
                if fail_flags < 0 {
                    eprintln!("Could not parse --ff {arg}");
                    return Ok(1);
                }
            }
            MIN_DEPTH => {
                let i = input::atoi(&arg);
                if i > 0 {
                    mindepth = i;
                }
            }
            x if x == 'o' as i32 => {
                output_file = Some(arg);
                full_width = false;
            }
            x if x == 'l' as i32 => min_len = input::atoi(&arg),
            x if x == 'q' as i32 => min_mapq = input::atoi(&arg),
            x if x == 'Q' as i32 => min_baseq = input::atoi(&arg),
            x if x == 'd' as i32 => max_depth = input::atoi(&arg),
            x if x == 'w' as i32 => {
                opt_n_bins = input::atoi(&arg);
                full_width = false;
                print_histogram = true;
                print_tabular = false;
            }
            x if x == 'r' as i32 => reg = Some(arg),
            x if x == 'b' as i32 => file_list = Some(arg),
            x if x == 'm' as i32 => {
                print_histogram = true;
                print_tabular = false;
            }
            x if x == 'A' as i32 => {
                full_utf = false;
                print_histogram = true;
                print_tabular = false;
            }
            x if x == 'D' as i32 => {
                print_histogram = true;
                print_tabular = false;
                plot_coverage = true;
            }
            x if x == 'H' as i32 => print_header = false,
            x if x == 'h' as i32 => return usage(),
            code::INPUT_FMT_OPTION => match fmt_option(&arg) {
                Ok(FmtOpt::Reference(r)) => reference = Some(r),
                Ok(FmtOpt::Filter(e)) => filter = Some(e),
                Ok(FmtOpt::Other) => {}
                Err(()) => return usage(),
            },
            code::REFERENCE => reference = Some(arg),
            code::WRITE_INDEX => {}
            code::VERBOSITY => {
                if let Some(n) = parse_int_value(&arg) {
                    samx_core::hts_log::set_verbosity(n);
                }
                if parse_int_value(&arg).is_none() {
                    eprintln!("Invalid verbosity value.");
                    return usage();
                }
            }
            _ => return usage(),
        }
    }
    if parsed.positional.is_empty() && file_list.is_none() {
        return usage();
    }

    let out_file = match &output_file {
        Some(p) if p != "-" => match samx_core::io::create_file(p) {
            Ok(f) => Some(f),
            Err(e) => {
                err(format!(
                    "Cannot open \"{p}\" for writing.: {}",
                    super::htsopts::errno_text(&e)
                ));
                return Ok(1);
            }
        },
        _ => None,
    };

    if opt_n_bins <= 0 || full_width {
        let columns = terminal_columns();
        opt_n_bins = if columns > 60 { columns - 40 } else { 40 };
    }

    let files: Vec<String> = match &file_list {
        Some(list) => match input::read_file_list(list) {
            Ok(v) => v,
            Err(m) => {
                eprintln!("{m}");
                // `read_file_list` left errno ENOENT (the missing list or the missing file in it).
                err(format!(
                    "Cannot open file list \"{list}\".: No such file or directory"
                ));
                return Ok(1);
            }
        },
        None => parsed.positional,
    };
    if files.is_empty() {
        // samtools dereferences the first input here.
        err("no input files");
        return Ok(1);
    }

    let opts = OpenOpts {
        reference: reference.map(Into::into),
        // coverage has no -@; samx's default threads (samx_core::threads) shared between the
        // files.
        threads: samx_core::threads::default_extra() / files.len().max(1),
        minimal_cram: false,
        need: input::Need {
            qual: true,
            qname: false,
        },
        // samtools asks CRAM for qualities only with -Q; htslib then gives 0xFF for every base.
        cram_qual_ff: min_baseq == 0,
        hts_pool: false,
        filter,
        cram_fields: {
            use input::cram_fields::*;
            FLAG | RNAME | POS | MAPQ | CIGAR | SEQ | if min_baseq != 0 { QUAL } else { 0 }
        },
    };
    let mut inputs = Vec::with_capacity(files.len());
    for f in &files {
        match Input::open(f, None, reg.as_deref(), &opts) {
            Ok(i) => inputs.push(i),
            Err(OpenError::Open(m)) if m == "empty file" => {
                err(format!("Could not read header for \"{f}\": Broken pipe"));
                return Ok(1);
            }
            Err(OpenError::Open(m)) => {
                err(format!(
                    "Could not open \"{f}\": {}",
                    super::htsopts::open_errno_str(f, &m)
                ));
                return Ok(1);
            }
            Err(OpenError::Index(m)) => {
                let found = samx_core::hts_log::idx_failure(f, None);
                let m = if found {
                    m
                } else {
                    "No such file or directory".to_string()
                };
                err(format!("Failed to load index for \"{f}\": {m}"));
                return Ok(1);
            }
            Err(OpenError::Region) => {
                err(format!(
                    "Failed to parse region \"{}\". Check the region format or region name presence in the file \"{f}\"",
                    reg.as_deref().unwrap_or("")
                ));
                return Ok(1);
            }
        }
    }

    let params = Params {
        reg: reg.as_deref(),
        filter: Filter {
            min_mapq,
            min_len,
            fail_flags,
            required_flags,
        },
        max_depth,
        min_baseq,
        mindepth,
        opt_n_bins,
        print_header,
        print_tabular,
        print_histogram,
        plot_coverage,
        full_utf,
        reference_pileup: false,
    };
    let status = match out_file {
        Some(f) => coverage(
            &mut inputs,
            io::BufWriter::with_capacity(1 << 16, f),
            &params,
        ),
        None => {
            let stdout = io::stdout();
            coverage(
                &mut inputs,
                io::BufWriter::with_capacity(1 << 16, stdout.lock()),
                &params,
            )
        }
    };
    Ok(status)
}

struct Params<'a> {
    reg: Option<&'a str>,
    filter: Filter,
    max_depth: i32,
    min_baseq: i32,
    mindepth: i32,
    opt_n_bins: i32,
    print_header: bool,
    print_tabular: bool,
    print_histogram: bool,
    plot_coverage: bool,
    full_utf: bool,
    /// Use the line-by-line pileup port (the fuzz target's oracle) instead of the fast one.
    reference_pileup: bool,
}

fn coverage<W: Write>(inputs: &mut [Input], mut out: W, p: &Params<'_>) -> u8 {
    match coverage_inner(inputs, &mut out, p) {
        Ok(status) => {
            if out.flush().is_err() {
                return 1;
            }
            status
        }
        Err(e) => {
            let _ = out.flush();
            if !input::is_out_of_range(&e) {
                err(e);
            }
            1
        }
    }
}

fn coverage_inner<W: Write>(inputs: &mut [Input], out: &mut W, p: &Params<'_>) -> io::Result<u8> {
    if p.reference_pileup {
        coverage_with::<W, RefPlp>(inputs, out, p)
    } else {
        coverage_with::<W, Plp>(inputs, out, p)
    }
}

fn coverage_with<W: Write, E: Engine>(
    inputs: &mut [Input],
    out: &mut W,
    p: &Params<'_>,
) -> io::Result<u8> {
    let h: Vec<RefSeq> = inputs[0].refs.clone();
    let n_targets = h.len();
    let mut stats = vec![Stats::default(); n_targets];
    let len_of = |tid: usize| h.get(tid).map_or(0, |r| r.len);
    let opt_n_bins = i64::from(p.opt_n_bins);
    let mut n_bins: i64 = opt_n_bins;
    let itr0 = inputs[0].itr;
    if let Some(itr) = itr0
        && itr.tid >= 0
        && let Some(s) = stats.get_mut(itr.tid as usize)
    {
        s.beg = itr.beg;
        s.end = itr.end;
        if s.end == i64::MAX {
            s.end = len_of(itr.tid as usize);
        }
        if opt_n_bins > s.end - s.beg {
            n_bins = s.end - s.beg;
        }
        s.bin_width = (s.end - s.beg) / if n_bins > 0 { n_bins } else { 1 };
    }

    let maxcnt = if p.max_depth > 0 {
        p.max_depth
    } else if p.max_depth == 0 {
        i32::MAX
    } else {
        8000
    };
    let mut mplp = Mplp::<E>::new(inputs.len(), maxcnt, p.min_baseq);
    let mut hist = vec![0u32; p.opt_n_bins.max(0) as usize];
    let mut active = vec![false; inputs.len()];
    let mut header = p.print_header;
    let mut warn = false;
    let (mut tid, mut old_tid): (i32, i32) = (-1, -1);
    let mut current_bin: i64 = 0;
    let mut failed = false;
    loop {
        let r = {
            let stats = &mut stats;
            let filter = &p.filter;
            mplp.auto(&mut active, |i, b| {
                read_bam(&mut inputs[i], filter, stats, b)
            })
        };
        let pos = match r {
            Err(()) => {
                failed = true;
                break;
            }
            Ok(None) => break,
            Ok(Some((t, pos))) => {
                tid = t;
                pos
            }
        };
        if tid != old_tid {
            if old_tid >= 0 && (old_tid as usize) < n_targets {
                let o = old_tid as usize;
                if p.print_histogram {
                    print_hist(
                        out,
                        &h,
                        &stats[o],
                        o,
                        &hist,
                        n_bins.max(0) as usize,
                        p.full_utf,
                        p.plot_coverage,
                    )?;
                    out.write_all(b"\n")?;
                } else if p.print_tabular {
                    print_tabular_line(out, &h, &stats[o], o, &mut header)?;
                }
                if p.print_histogram {
                    let nb = (n_bins.max(0) as usize).min(hist.len());
                    hist[..nb].fill(0);
                }
            }
            if let Some(s) = stats.get_mut(tid as usize) {
                s.covered = true;
                if p.reg.is_none() {
                    s.end = len_of(tid as usize);
                }
                if p.print_histogram {
                    n_bins = if opt_n_bins > s.end - s.beg {
                        s.end - s.beg
                    } else {
                        opt_n_bins
                    };
                    s.bin_width = if n_bins != 0 {
                        (s.end - s.beg) / n_bins
                    } else {
                        0
                    };
                }
            }
            old_tid = tid;
        }
        let Some(s) = stats.get(tid as usize) else {
            continue;
        };
        if pos < s.beg || pos >= s.end {
            continue;
        }
        if p.print_histogram {
            current_bin = if s.bin_width != 0 {
                (pos - s.beg) / s.bin_width
            } else {
                i64::MAX
            };
        }
        let mut count_base = false;
        let (mut summed_baseq, mut quality_bases, mut depth) = (0u64, 0u64, 0u64);
        for (i, &a) in active.iter().enumerate() {
            let sm = if a {
                mplp.summary[i]
            } else {
                pileup::Summary::default()
            };
            if sm.missing_qual {
                warn = true;
            }
            summed_baseq += sm.summed_baseq;
            quality_bases += sm.quality_bases;
            if sm.depth > 0 {
                count_base = true;
                depth += sm.depth as u64;
            }
            if current_bin < n_bins
                && p.plot_coverage
                && current_bin >= 0
                && let Some(x) = hist.get_mut(current_bin as usize)
            {
                *x = x.wrapping_add(sm.depth as u32);
            }
        }
        if count_base && depth >= p.mindepth as u64 {
            let s = &mut stats[tid as usize];
            s.summed_coverage += depth;
            s.summed_baseq += summed_baseq;
            s.quality_bases += quality_bases;
            s.n_covered_bases += 1;
            if p.print_histogram
                && current_bin < n_bins
                && !p.plot_coverage
                && current_bin >= 0
                && let Some(x) = hist.get_mut(current_bin as usize)
            {
                *x = x.wrapping_add(1);
            }
        }
    }
    if failed {
        return Ok(1);
    }
    if tid == -1
        && let Some(r) = p.reg
        && !r.starts_with('*')
        && let Some(itr) = itr0
    {
        tid = itr.tid;
    }
    if tid >= 0 && (tid as usize) < n_targets {
        let t = tid as usize;
        if p.print_histogram {
            print_hist(
                out,
                &h,
                &stats[t],
                t,
                &hist,
                n_bins.max(0) as usize,
                p.full_utf,
                p.plot_coverage,
            )?;
        } else if p.print_tabular {
            print_tabular_line(out, &h, &stats[t], t, &mut header)?;
        }
    }
    if p.reg.is_none() && p.print_tabular {
        for (i, s) in stats.iter_mut().enumerate().take(n_targets) {
            if !s.covered {
                s.end = len_of(i);
                print_tabular_line(out, &h, s, i, &mut header)?;
            }
        }
    }
    if warn {
        err(
            "Warning:  Missing quality values in alignments.  Mean base quality calculated only on available values.",
        );
    }
    Ok(0)
}
