//! `samx collate`: a port of samtools 1.25 `collate` (`bamshuf.c`).
//!
//! The output order is samtools': records are spread over `-n` buckets by `hash_X31_Wang` of the
//! read name and each bucket is ordered with htslib's (unstable) `ks_introsort` on the hash, the
//! name and the READ1/READ2 bits. Fast mode (`-f`) writes pairs as they complete from a ring of
//! `-r` waiting reads and sends the rest through the buckets. Records stay raw BAM bytes
//! throughout; buckets live in memory up to a budget (see [`bins`]).

mod bins;
mod fast;
pub(crate) mod ksort;
mod out;

use std::io::{BufWriter, IsTerminal, Write};
use std::path::PathBuf;

use anyhow::Result;
use out::{Out, SamOut};
use samx_core::cram_write::CramOptions;
use samx_core::header::Header;
use samx_core::sort::record::ReadError;
use samx_core::sort::{Input, OpenError, OutKind, RecordWriter, errno_text, update_hd};

use super::htsopts::{self, Ev, Global, OutFmt, code};
use super::rawbam::Records;
use bins::{Bins, MEM_BUDGET};
use fast::{FastFail, collate_fast};

const USAGE_HEAD: &str = "\
Usage: samtools collate [options...] <in.bam> [<prefix>]

Options:
      -O       Output to stdout
      -o       Output file name (use prefix if not set)
      -u       Uncompressed BAM output
      -f       Fast (only primary alignments)
";

const USAGE_GLOBAL: &str = "      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
  <prefix> is required unless the -o or -O options are used.
";

/// `DEF_CLEVEL`
const DEF_CLEVEL: i32 = 1;
const NO_PG: u32 = 1;
/// `SAM_OPT_OUTPUT_FMT` (long-only here: `-O` is "output to stdout").
const OUTPUT_FMT: u32 = 130;

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 0, 0, 0, '@')` plus `--no-PG`.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, OUTPUT_FMT),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, code::REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("no-PG", false, NO_PG),
];

static NON_ALIGNMENT_FMT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// `usage()`: always returns 1.
fn usage(to_stdout: bool, n_files: i32, reads_store: i32) -> u8 {
    let text = format!(
        "{USAGE_HEAD}      -r       Working reads stored (with -f) [{reads_store}]\n      -l INT   \
         Compression level [{DEF_CLEVEL}]\n      -n INT   Number of temporary files [{n_files}]\n      \
         -T PREFIX\n               Write temporary files to PREFIX.nnnn.bam\n      --no-PG  do not \
         add a PG line\n{USAGE_GLOBAL}"
    );
    if to_stdout {
        let _ = write!(std::io::stdout(), "{text}");
    } else {
        let _ = std::io::stdout().flush();
        eprint!("{text}");
    }
    1
}

fn print_error(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools collate: {msg}");
}

/// Everything `bamshuf` gets from the command line.
pub struct Config {
    pub input: String,
    /// Temporary file prefix (`-T`, the second argument, or generated).
    pub prefix: String,
    /// Output file (`-` is stdout), without any `##idx##` part.
    pub out_path: String,
    /// Name in "Cannot open output file" messages: `-O` uses stdout, else `<prefix>.bam`.
    pub is_stdout: bool,
    /// `-o` as given (for the "failed to add PG line" message).
    pub output_file: Option<String>,
    pub out_kind: OutKind,
    pub level: i32,
    /// CRAM writer settings (`--output-fmt-option`s, `--reference`) for CRAM output.
    pub cram: Option<CramOptions>,
    pub n_files: u32,
    pub fast: bool,
    pub store_max: i32,
    pub no_pg: bool,
    pub reference: Option<PathBuf>,
    /// `--input-fmt-option decode_md` (htslib `CRAM_OPT_DECODE_MD`).
    pub decode_md: bool,
    /// `--input-fmt-option filter=EXPR` (the last one; the input only, not the temporary bins).
    pub filter_expr: Option<String>,
    pub read_threads: usize,
    pub write_threads: usize,
    /// Helper threads for spilling and sorting buckets (0 = all on the main thread).
    pub workers: usize,
    /// `--output-fmt-option` settings (the `fastq_*` ones apply to FASTQ/FASTA output).
    pub out_opts: Vec<(String, String)>,
}

/// `generate_prefix`
fn generate_prefix(out_fn: Option<&str>) -> String {
    let pid = std::process::id();
    if let Some(o) = out_fn
        && o != "-"
    {
        return format!("{o}.collate{pid:x}");
    }
    #[cfg(windows)]
    {
        // GetTempPathA (ends in a backslash), then "\\%x".
        let mut t = std::env::temp_dir().to_string_lossy().into_owned();
        if !t.ends_with('\\') {
            t.push('\\');
        }
        format!("{t}\\{pid:x}")
    }
    #[cfg(not(windows))]
    {
        let tmp = std::env::var_os("TMPDIR")
            .map(|t| t.to_string_lossy().into_owned())
            .unwrap_or_else(|| "/tmp".to_string());
        format!("{tmp}/collate{pid:x}")
    }
}

/// `main_bamshuf`'s option handling. `Err` is the exit code (messages already printed).
pub fn parse(args: &[String]) -> Result<Config, u8> {
    let mut n_files = 64i32;
    let mut clevel = DEF_CLEVEL;
    let mut is_stdout = false;
    let mut is_un = false;
    let mut fast = false;
    let mut reads_store = 10000i32;
    let mut no_pg = false;
    let mut output_file: Option<String> = None;
    let mut prefix: Option<String> = None;
    let mut ga = Global::default();

    let parsed = htsopts::getopt(args, "n:l:uOo:@:fr:T:", LONG);
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("collate: {m}");
                return Err(usage(false, n_files, reads_store));
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'n' => n_files = htsopts::atoi(&optarg),
            'l' => clevel = htsopts::atoi(&optarg),
            'u' => is_un = true,
            'O' => is_stdout = true,
            'o' => output_file = Some(optarg),
            'f' => fast = true,
            'r' => reads_store = htsopts::atoi(&optarg),
            'T' => prefix = Some(optarg),
            '?' => return Err(usage(false, n_files, reads_store)),
            _ if c == NO_PG => no_pg = true,
            _ => {
                let c = if c == OUTPUT_FMT { 'O' as u32 } else { c };
                // `vcf`/`bcf` parse as formats; samtools fails only when writing the header.
                let kw = optarg.split(',').next().unwrap_or("").to_ascii_lowercase();
                if c == 'O' as u32 && (kw == "vcf" || kw == "bcf") {
                    NON_ALIGNMENT_FMT.store(true, std::sync::atomic::Ordering::Relaxed);
                    continue;
                }
                if !ga.apply(c, &optarg) {
                    return Err(usage(false, n_files, reads_store));
                }
            }
        }
    }
    if is_un {
        clevel = 0;
    }
    let pos = &parsed.positional;
    if pos.len() >= 2 {
        prefix = Some(pos[1].clone());
    }
    if pos.is_empty() {
        let to_err = !args.is_empty() || !std::io::stdin().is_terminal();
        if to_err {
            let _ = std::io::stdout().flush();
            eprintln!("collate: no input filename specified.");
        }
        return Err(usage(!to_err, n_files, reads_store));
    }
    if prefix.is_none() && !is_stdout && output_file.is_none() {
        return Err(usage(false, n_files, reads_store));
    }
    if is_stdout && output_file.is_some() {
        let _ = std::io::stdout().flush();
        eprintln!("collate: -o and -O options cannot be used together.");
        return Err(usage(false, n_files, reads_store));
    }
    if n_files < 1 {
        let _ = std::io::stdout().flush();
        eprintln!("collate: -n number of files must be greater than 0.");
        return Err(usage(false, n_files, reads_store));
    }
    let prefix = prefix.unwrap_or_else(|| generate_prefix(output_file.as_deref()));

    let level_digit = if (0..=9).contains(&clevel) {
        clevel
    } else {
        DEF_CLEVEL
    };
    let (out_name, letters) = if is_stdout {
        ("-".to_string(), "b")
    } else if let Some(o) = &output_file {
        // "w" + sam_open_mode's letters for the extension (none for an unknown one: SAM).
        (o.clone(), htsopts::mode_from_extension(o).unwrap_or(""))
    } else {
        let ext = match ga.out_fmt {
            None | Some(OutFmt::Bam) => "bam",
            Some(OutFmt::Sam { .. }) => "sam",
            Some(OutFmt::Cram) => "cram",
            // hts_format_file_extension
            Some(OutFmt::Fastx(samx_core::fastq::Kind::Fastq)) => "fq",
            Some(OutFmt::Fastx(samx_core::fastq::Kind::Fasta)) => "fa",
        };
        (format!("{prefix}.{ext}"), "b")
    };
    let (out_kind, level) = match ga.out_kind(letters, Some(level_digit)) {
        Ok(k) => k,
        Err(m) => {
            print_error(m);
            return Err(1);
        }
    };
    let cram = if out_kind == OutKind::Cram {
        match ga.cram_options(Some(level_digit)) {
            Some(o) => Some(o),
            None => return Err(1),
        }
    } else {
        None
    };
    let out_path = out_name
        .split_once("##idx##")
        .map_or(out_name.as_str(), |(f, _)| f)
        .to_string();
    let (read_threads, write_threads) = ga.io_threads(out_kind);
    let workers = if ga.nthreads > 0 {
        ga.nthreads as usize
    } else if ga.threads_given {
        0
    } else {
        samx_core::threads::default_extra()
    };
    Ok(Config {
        input: pos[0].clone(),
        prefix,
        out_path,
        is_stdout,
        output_file,
        out_kind,
        level,
        cram,
        n_files: n_files as u32,
        fast,
        store_max: reads_store,
        no_pg,
        reference: ga.input_reference(),
        decode_md: ga.decode_md(),
        filter_expr: samx_core::sort::filter_expr(
            ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        ),
        read_threads,
        write_threads,
        workers,
        out_opts: ga.out_opts.clone(),
    })
}

pub fn run(args: &[String]) -> Result<u8> {
    let cfg = match parse(args) {
        Ok(c) => c,
        Err(code) => return Ok(code),
    };
    let (mut input, mut header) =
        match Input::open(&cfg.input, cfg.reference.clone(), cfg.read_threads) {
            Ok(x) => x,
            Err(OpenError::Open(e)) => {
                print_error(&format!(
                    "Cannot open input file \"{}\": {}",
                    cfg.input,
                    errno_text(&e)
                ));
                return Ok(1);
            }
            Err(OpenError::Header) => {
                let _ = std::io::stdout().flush();
                eprintln!("Couldn't read header for '{}'", cfg.input);
                return Ok(1);
            }
        };
    input.set_decode_md(cfg.decode_md);
    input.set_filter(
        cfg.filter_expr
            .as_deref()
            .map(|e| samx_core::filter::RecordFilter::new(e, &header)),
    );
    if set_hd(&mut header).is_err() {
        print_error("failed to update HD line");
        return Ok(1);
    }
    if NON_ALIGNMENT_FMT.load(std::sync::atomic::Ordering::Relaxed) {
        print_error("Couldn't write header: Bad file descriptor");
        return Ok(1);
    }
    let out: samx_core::io::Output = if cfg.out_path == "-" {
        Box::new(BufWriter::with_capacity(1 << 16, std::io::stdout()))
    } else {
        match samx_core::io::create_file(&cfg.out_path) {
            Ok(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
            Err(e) => {
                samx_core::hts_log::open_failed_io(&cfg.out_path, &e);
                let what = if cfg.is_stdout {
                    "Cannot open standard output".to_string()
                } else {
                    format!("Cannot open output file \"{}.bam\"", cfg.prefix)
                };
                print_error(&format!("{what}: {}", errno_text(&e)));
                return Ok(1);
            }
        }
    };
    let mut w = match open_out_checked(out, &cfg) {
        Ok(w) => w,
        Err(m) => {
            let _ = std::io::stdout().flush();
            eprintln!("{m}");
            eprintln!(
                "[E::hts_open_format] Failed to open file \"{}\" : No such file or directory",
                cfg.out_path
            );
            let what = if cfg.is_stdout {
                "Cannot open standard output".to_string()
            } else {
                format!("Cannot open output file \"{}.bam\"", cfg.prefix)
            };
            print_error(&format!("{what}: No such file or directory"));
            return Ok(1);
        }
    };
    if !cfg.no_pg && header.add_pg(&samx_core::pg::command_line()).is_err() {
        print_error(&format!(
            "failed to add PG line to header of \"{}\"",
            cfg.output_file.as_deref().unwrap_or("(null)")
        ));
        let _ = w.finish();
        return Ok(1);
    }
    if let Err(e) = w.write_header(&header) {
        print_error(&format!("Couldn't write header: {}", errno_text(&e)));
        let _ = w.finish();
        return Ok(1);
    }
    let res = collate(&mut input, &header, &mut w, &cfg, MEM_BUDGET);
    let closed = w.finish();
    match res {
        Ok(()) => {}
        Err(lines) => {
            let _ = std::io::stdout().flush();
            for l in lines {
                eprintln!("{l}");
            }
            return Ok(1);
        }
    }
    if closed.is_err() {
        eprintln!("Error on closing output");
        return Ok(1);
    }
    Ok(0)
}

/// `sam_hdr_update_hd(h, "SO", "unsorted", "GO", "query")`, or a new `@HD` line with them.
fn set_hd(header: &mut Header) -> std::io::Result<()> {
    update_hd(
        header,
        &[(*b"SO", b"unsorted".to_vec()), (*b"GO", b"query".to_vec())],
        &[],
    )
}

/// The output writer: plain SAM is formatted here (on `cfg.workers` threads), the rest by
/// [`RecordWriter`].
fn open_out<'h>(out: samx_core::io::Output, cfg: &Config) -> Out<'h> {
    open_out_checked(out, cfg).expect("output options")
}

/// [`open_out`]; `Err` is htslib's message for an output option `hts_opt_apply` rejects (a
/// `fastq_umi_regex` that does not compile on FASTQ/FASTA output), which fails `sam_open_format`.
fn open_out_checked<'h>(out: samx_core::io::Output, cfg: &Config) -> Result<Out<'h>, String> {
    Ok(match cfg.out_kind {
        OutKind::Sam => Out::Sam(SamOut::new(out, cfg.workers)),
        kind => {
            let mut w = RecordWriter::open(
                out,
                kind,
                cfg.level,
                cfg.write_threads,
                cfg.cram.as_ref(),
                &cfg.out_path,
            );
            // hts_opt_apply
            w.set_fastq_options(cfg.out_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())))?;
            Out::Rec(Box::new(w))
        }
    })
}

/// `bamshuf` from the temporary files on: distribute the records (or collate pairs with `-f`),
/// then sort each bucket into `out`. `Err` holds the lines to print; the temporary files are
/// left as samtools leaves them.
fn collate(
    input: &mut impl Records,
    header: &Header,
    out: &mut Out<'_>,
    cfg: &Config,
    budget: usize,
) -> Result<(), Vec<String>> {
    let mut bins = Bins::new(cfg.n_files, header, budget, cfg.workers);
    if let Err(m) = bins.create_files(&cfg.prefix) {
        bins.abandon();
        return Err(vec![m]);
    }
    let read_fail = |m: String| {
        let mut v: Vec<String> = [m].into_iter().filter(|m| !m.is_empty()).collect();
        v.push("Error reading input file".to_string());
        v
    };
    if cfg.fast {
        match collate_fast(input, header, out, &mut bins, cfg.store_max) {
            Ok(()) => {}
            Err(FastFail::Stop(m)) => {
                bins.abandon();
                return Err(m);
            }
            Err(FastFail::Read(m)) => {
                bins.abandon();
                return Err(read_fail(m));
            }
        }
    } else {
        let read = input.each(header, |rec| bins.push(rec));
        match read {
            Ok(()) => {}
            Err(Ok(m)) => {
                bins.abandon();
                return Err(vec![m]);
            }
            Err(Err(ReadError(m))) => {
                bins.abandon();
                return Err(read_fail(m));
            }
        }
    }
    bins.write_sorted(out).map_err(|m| vec![m])
}

/// Fuzz entry point (fuzz/fuzz_targets/collate_records.rs). Must never panic.
///
/// Input layout: `<args>\n<b0><b1><b2><records>`. `args` (space separated) go through the option
/// parser. `b0` bit 0 picks fast mode, bits 1-3 the bucket count, bits 4-7 the in-memory budget
/// (tiny budgets force spilling); `b1` is `-r`; `b2` bit 0 adds a helper thread. Records are
/// little-endian `u32` lengths and BAM record bodies, validated like `bam_read1`, then collated
/// to BAM and SAM sinks through real temporary files. The sort itself is checked against its
/// comparator.
pub fn fuzz(data: &[u8]) {
    let (line, rest) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let args: Vec<String> = String::from_utf8_lossy(line)
        .split(' ')
        .filter(|s| !s.is_empty())
        .take(16)
        .map(str::to_string)
        .collect();
    if !args.is_empty() {
        let _ = parse(&args);
    }
    let (b0, b1, b2, mut body) = match rest {
        [a, b, c, tail @ ..] => (*a, *b, *c, tail),
        _ => return,
    };
    // The sort on raw keys: sorted under its comparator, and a permutation.
    {
        let mut v: Vec<(u8, usize)> = body.iter().copied().zip(0..).take(4096).collect();
        ksort::introsort(&mut v, &mut |x: &(u8, usize), y: &(u8, usize)| x.0 < y.0);
        assert!(v.windows(2).all(|w| w[0].0 <= w[1].0));
        let mut idx: Vec<usize> = v.iter().map(|x| x.1).collect();
        idx.sort_unstable();
        assert!(idx.iter().enumerate().all(|(i, &x)| i == x));
    }
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 512 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if samx_core::sort::record::from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    let Ok(dir) = fuzz_dir() else {
        return;
    };
    let Ok(header) = Header::from_text(
        b"@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n\
@SQ\tSN:c\tLN:5\n"
            .to_vec(),
    ) else {
        return;
    };
    let budget = match b0 >> 4 {
        0 => MEM_BUDGET,
        k => 1usize << (k + 4),
    };
    for kind in [OutKind::Bam, OutKind::Sam] {
        let cfg = Config {
            input: String::new(),
            prefix: dir.join("t").to_string_lossy().into_owned(),
            out_path: "-".into(),
            is_stdout: true,
            output_file: None,
            out_kind: kind,
            level: 1,
            cram: None,
            n_files: ((b0 >> 1) & 7) as u32 + 1,
            fast: b0 & 1 != 0,
            store_max: b1 as i32 - 2,
            no_pg: true,
            reference: None,
            decode_md: true,
            filter_expr: None,
            read_threads: 1,
            write_threads: 1,
            workers: (b2 & 1) as usize * 2,
            out_opts: Vec::new(),
        };
        let mut w = open_out(Box::new(std::io::sink()), &cfg);
        let _ = w.write_header(&header);
        let mut input = super::rawbam::MemRecords(recs.clone());
        let res = collate(&mut input, &header, &mut w, &cfg, budget);
        let _ = w.finish();
        let left = std::fs::read_dir(&dir).map_or(0, |d| d.count());
        if res.is_ok() {
            assert_eq!(left, 0, "temporary files left after success");
        }
        for e in std::fs::read_dir(&dir).into_iter().flatten().flatten() {
            let _ = std::fs::remove_file(e.path());
        }
    }
}

/// A private, empty directory for the fuzz target's temporary files.
fn fuzz_dir() -> std::io::Result<PathBuf> {
    let d = std::env::temp_dir().join(format!("samx-collate-fuzz-{}", std::process::id()));
    std::fs::create_dir_all(&d)?;
    Ok(d)
}

#[cfg(test)]
mod tests;
