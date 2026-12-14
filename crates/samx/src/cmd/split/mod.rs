//! `samx split`: a port of samtools 1.25 `split` (`bam_split.c`).
//!
//! Records are read as raw BAM (the same reader as `samx sort`), the `RG` (or `-d TAG`) value of
//! each decides which output it goes to, and every output has its own BGZF writer (compression
//! on worker threads). The state machine follows `bam_split.c` closely, quirks included: files
//! are opened as the reads need them (`-d`), or up front for the `@RG` lines of the header;
//! an input whose header says `SS:unsorted:<TAG>:...` is split sequentially with a single
//! output open at a time.

pub mod fmt;
mod fuzzing;

use std::collections::{HashMap, HashSet};
use std::io::{self, BufWriter, Write};

use anyhow::Result;
use samx_core::header::{Header, line_tag};
use samx_core::index::IdxFormat;
use samx_core::io::Output;
use samx_core::sort::record::{RawRecord, ReadError};
use samx_core::sort::{Input, OpenError, OutKind, RecordWriter, errno_text};

use super::htsopts::{self, Ev, Global};
use super::rawbam::{self as rb, Records};
use fmt::{Ext, expand_format_string, input_basename, parse_max_split, parse_zero_pad};

/// Fuzz entry point (fuzz/fuzz_targets/split_records.rs). Must never panic.
pub fn fuzz(data: &[u8]) {
    fuzzing::fuzz_records(data);
}

const USAGE_HEAD: &str = "\
Usage: samtools split [-u <unaccounted.bam>] [-h <unaccounted_header.sam>]
                      [-f <format_string>] [-v] <merged.bam>
Options:
  -f STRING           output filename format string [\"%*_%#.%.\"]
  -u FILE1            put left-over reads in FILE1
  -h FILE2            ... and override the header with FILE2 (-u file only)
  -d TAG              split by TAG value. TAG value must be a string.
  -p NUMBER           zero-pad numbers in filenames to NUMBER digits
  -M,--max-split NUM  limit number of output files from -d to NUM [100]
  -v                  verbose output
  --no-PG             do not add a PG line
";

const USAGE_TAIL: &str = "      --input-fmt-option OPT[=VAL]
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
      --write-index
               Automatically index the output files [off]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

Format string expansions:
  %%     %
  %*     basename
  %#     index (of @RG in the header, or count of TAG values seen so far)
  %!     @RG ID or TAG value
  %.     filename extension for output format
";

fn usage(to_stdout: bool) {
    let text = format!("{USAGE_HEAD}{USAGE_TAIL}");
    if to_stdout {
        let _ = write!(io::stdout(), "{text}");
        let _ = io::stdout().flush();
    } else {
        let _ = io::stdout().flush();
        eprint!("{text}");
    }
}

/// `print_error("split", ...)`.
fn print_error(msg: impl std::fmt::Display) {
    if fuzzing::quiet() {
        return;
    }
    let _ = io::stdout().flush();
    eprintln!("samtools split: {msg}");
}

/// `print_error_errno("split", ...)`.
fn print_error_errno(msg: impl std::fmt::Display, e: &io::Error) {
    print_error(format!("{msg}: {}", errno_text(e)));
}

fn warn(msg: impl std::fmt::Display) {
    if fuzzing::quiet() {
        return;
    }
    let _ = io::stdout().flush();
    eprintln!("{msg}");
}

const NO_PG: u32 = 1;

/// The parsed command line (`parsed_opts_t`).
pub(crate) struct Opts {
    unaccounted_header_name: Option<String>,
    unaccounted_name: Option<String>,
    format: Vec<u8>,
    tag: Option<Vec<u8>>,
    max_split: i64,
    verbose: bool,
    no_pg: bool,
    zero_pad: usize,
    ga: Global,
}

impl Opts {
    fn new() -> Self {
        Opts {
            unaccounted_header_name: None,
            unaccounted_name: None,
            format: Vec::new(),
            tag: None,
            max_split: 100,
            verbose: false,
            no_pg: false,
            zero_pad: 0,
            ga: Global::default(),
        }
    }

    pub(crate) fn new_for_fuzz() -> Self {
        Self::new()
    }

    fn is_rg(&self) -> bool {
        self.tag.as_deref().is_none_or(|t| t == b"RG")
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    if args.is_empty() {
        usage(true);
        return Ok(1);
    }
    let long: Vec<(&str, bool, u32)> = htsopts::GLOBAL_LONG
        .iter()
        .copied()
        .chain([
            ("no-PG", false, NO_PG),
            ("max-split", true, 'M' as u32),
            ("zero-pad", true, 'p' as u32),
        ])
        .collect();
    let parsed = htsopts::getopt(args, "vf:h:u:d:M:p:@:", &long);
    let mut o = Opts::new();
    let mut format: Option<Vec<u8>> = None;
    let mut default_format: &[u8] = b"%*_%#.%.";
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("split: {m}");
                usage(true);
                return Ok(1);
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'f' => format = Some(optarg.into_bytes()),
            'h' => o.unaccounted_header_name = Some(optarg),
            'v' => o.verbose = true,
            'u' => o.unaccounted_name = Some(optarg),
            'd' => {
                o.tag = Some(optarg.into_bytes());
                default_format = b"%*_%!.%.";
            }
            'M' => match parse_max_split(&optarg) {
                Some(v) => o.max_split = v,
                None => {
                    print_error(format!("Invalid -M argument: \"{optarg}\""));
                    return Ok(1);
                }
            },
            'p' => match parse_zero_pad(&optarg) {
                Some(v) => o.zero_pad = v,
                None => {
                    print_error(format!("Invalid -p argument: \"{optarg}\""));
                    return Ok(1);
                }
            },
            _ if c == NO_PG => o.no_pg = true,
            '?' => {
                usage(true);
                return Ok(1);
            }
            _ => {
                if !o.ga.apply(c, &optarg) {
                    usage(true);
                    return Ok(1);
                }
            }
        }
    }
    o.format = format.unwrap_or_else(|| default_format.to_vec());
    if parsed.positional.len() != 1 {
        print_error(format!(
            "Invalid number of arguments: {}",
            parsed.positional.len()
        ));
        usage(false);
        return Ok(1);
    }
    let input_name = &parsed.positional[0];
    let arg_list = (!o.no_pg).then(samx_core::pg::command_line);

    // `init`: the input, then the `-h` header.
    let (read_threads, _) = o.ga.io_threads(OutKind::Bam);
    let (mut input, header) = match o.ga.open_input_checked(input_name, read_threads) {
        Ok(x) => x,
        Err(OpenError::Open(e)) => {
            print_error_errno(format!("Could not open \"{input_name}\""), &e);
            return Ok(1);
        }
        Err(OpenError::Header) => {
            print_error(format!("Could not read header from \"{input_name}\""));
            return Ok(1);
        }
    };
    let Some(header) = check_header(header) else {
        print_error(format!("Could not read header from \"{input_name}\""));
        return Ok(1);
    };
    let unaccounted_header = match (&o.unaccounted_name, &o.unaccounted_header_name) {
        (Some(_), Some(hname)) => {
            if super::htsopts::garbage_text_input(hname) {
                print_error(format!("Could not read header from \"{hname}\""));
                return Ok(1);
            }
            let h = match Input::open(hname, o.ga.input_reference(), 1) {
                Ok((_, h)) => h,
                Err(OpenError::Open(e)) => {
                    print_error_errno(
                        format!("Could not open unaccounted header file \"{hname}\""),
                        &e,
                    );
                    return Ok(1);
                }
                Err(OpenError::Header) => {
                    print_error(format!("Could not read header from \"{hname}\""));
                    return Ok(1);
                }
            };
            let Some(h) = check_header(h) else {
                print_error(format!("Could not read header from \"{hname}\""));
                return Ok(1);
            };
            if header_compatible(&header, &h).is_err() {
                return Ok(1);
            }
            Some(h)
        }
        _ => None,
    };

    let mut opener = |name: &[u8]| -> io::Result<Output> {
        if name == b"-" {
            return Ok(Box::new(BufWriter::with_capacity(1 << 16, io::stdout())));
        }
        let f = samx_core::io::create_file(path_of(name))?;
        Ok(Box::new(BufWriter::with_capacity(1 << 16, f)))
    };
    let ok = split_core(
        &o,
        input_name.as_bytes(),
        &mut input,
        header,
        unaccounted_header,
        arg_list.as_deref(),
        &mut opener,
        &mut save_index_file,
    );
    Ok(if ok { 0 } else { 1 })
}

fn path_of(name: &[u8]) -> std::path::PathBuf {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        std::path::PathBuf::from(std::ffi::OsStr::from_bytes(name))
    }
    #[cfg(not(unix))]
    {
        std::path::PathBuf::from(String::from_utf8_lossy(name).into_owned())
    }
}

fn save_index_file(name: &[u8], data: &[u8]) -> io::Result<()> {
    samx_core::io::create_file(path_of(name)).and_then(|mut f| f.write_all(data))
}

fn lossy(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// What htslib's header parser (`sam_hrecs_update_hashes`) does that matters here: an `@RG`
/// line without an `ID` fails the read (a repeated `@RG` ID was warned about as the header was
/// read; an empty `ID:` passes, and fails `count_RG` later). The header is also kept the way htslib writes a parsed header: `@HD` first.
fn check_header(mut h: Header) -> Option<Header> {
    for l in h.text().split(|&b| b == b'\n') {
        // htslib reads an `@RG` line with an empty `ID:` (`init` then fails on it).
        if l.starts_with(b"@RG\t") {
            line_tag(l, b"ID")?;
        }
    }
    // htslib builds the records from the reference list first: an `@SQ` length the input
    // reference sanitised is written as the list has it (in every output, `-u` too).
    h.sync_ln().ok()?;
    htsopts::hd_to_top(&mut h).ok()?;
    Some(h)
}

/// `sam_hdr_dup` drops htslib's records, so the copy's first lookup parses the text again,
/// logging what reading it logged (a repeated `@RG` ID, say).
fn log_fill(h: &Header) {
    if fuzzing::quiet() {
        return;
    }
    let targets: Vec<(Vec<u8>, i64)> = h
        .parsed()
        .reference_sequences()
        .iter()
        .map(|(n, r)| (n.to_vec(), usize::from(r.length()) as i64))
        .collect();
    let _ = io::stdout().flush();
    let _ =
        samx_core::hrecs::Hashes::fill(targets.iter().map(|(n, l)| (n.as_slice(), *l)), h.text());
}

/// The `ID` of an `@RG` line; an empty value counts as missing.
fn rg_id(line: &[u8]) -> Option<&[u8]> {
    line_tag(line, b"ID").filter(|v| !v.is_empty())
}

/// `header_compatible`: same references, in the same order, with the same lengths.
fn header_compatible(h1: &Header, h2: &Header) -> Result<(), ()> {
    let r1 = h1.parsed().reference_sequences();
    let r2 = h2.parsed().reference_sequences();
    if r1.len() != r2.len() {
        print_error("Unaccounted header contains wrong number of references");
        return Err(());
    }
    for (n, ((_, m1), (name2, m2))) in r1.iter().zip(r2.iter()).enumerate() {
        if usize::from(m1.length()) != usize::from(m2.length()) {
            print_error(format!(
                "Unaccounted header reference {} \"{}\" is not the same length as in the input file",
                n + 1,
                lossy(name2)
            ));
            return Err(());
        }
    }
    Ok(())
}

/// `sam_hdr_find_tag_id(h, "HD", NULL, NULL, "SS", &ss)`: the SS value of the first `@HD` line.
fn hd_ss(h: &Header) -> Option<Vec<u8>> {
    let line = h
        .text()
        .split(|&b| b == b'\n')
        .find(|l| l.starts_with(b"@HD\t"))?;
    line_tag(line, b"SS").map(<[u8]>::to_vec)
}

/// The `@RG` IDs of the header in order (`count_RG`); a repeated ID is counted once.
fn rg_ids(h: &Header) -> Vec<Vec<u8>> {
    let mut seen: HashSet<&[u8]> = HashSet::new();
    h.text()
        .split(|&b| b == b'\n')
        .filter(|l| l.starts_with(b"@RG\t"))
        .filter_map(rg_id)
        .filter(|id| seen.insert(id))
        .map(<[u8]>::to_vec)
        .collect()
}

/// One output file (`output_file[i]`, `output_header[i]`, ...).
struct Out {
    name: Vec<u8>,
    hdr: Header,
    w: RecordWriter,
    /// Index file name and whether the index was started.
    idx_name: Option<Vec<u8>>,
    /// CRAM output (indexed as `.crai`).
    cram: bool,
}

enum OpenErr {
    Io(io::Error),
    /// A format samx cannot write (FASTQ), or CRAM options it cannot apply.
    Unsupported(&'static str),
}

type OpenFn<'a> = &'a mut dyn FnMut(&[u8]) -> io::Result<Output>;
type SaveFn<'a> = &'a mut dyn FnMut(&[u8], &[u8]) -> io::Result<()>;

/// `##idx##` split of an output name: the file and an explicit index name.
fn output_names(name: &[u8]) -> (&[u8], Option<&[u8]>) {
    const DELIM: &[u8] = b"##idx##";
    match name.windows(DELIM.len()).position(|w| w == DELIM) {
        Some(p) => (&name[..p], Some(&name[p + DELIM.len()..])),
        None => (name, None),
    }
}

/// The first few writers get the full compression thread count, a middle tier gets 2 workers,
/// and later ones compress on the calling thread so splitting into many files does not spawn
/// hundreds of threads.
const MAX_FULL_THREADED_WRITERS: usize = 4;
const MAX_THREADED_WRITERS: usize = 16;

struct Split<'a> {
    o: &'a Opts,
    /// `merged_input_header`, with `@HD` first as htslib writes it.
    merged: Header,
    rg_ids: HashSet<Vec<u8>>,
    arg_list: Option<&'a str>,
    base: Vec<u8>,
    open: OpenFn<'a>,
    save: SaveFn<'a>,
    ext: Ext,
    sorted: bool,
    /// The unaccounted-reads output.
    un: Option<Out>,
    /// `output_file[]`; sequential (sorted) processing only uses slot 0.
    files: Vec<Option<Out>>,
    /// `tag_val_hash`: value -> slot.
    hash: HashMap<Vec<u8>, usize>,
    /// `state->output_count` (stays 0 when processing sequentially).
    output_count: usize,
    /// prep_sam_file's static `cnt`.
    cnt: i32,
    threaded: usize,
    max_split: i64,
    /// The last value looked up in `hash` and its slot.
    last: Option<(Vec<u8>, usize)>,
    headers_written: bool,
}

/// `init` (after the input and `-h` header are read), `split` and `cleanup_state`. `true` is exit
/// status 0.
#[allow(clippy::too_many_arguments)]
pub(crate) fn split_core<R: Records>(
    o: &Opts,
    input_name: &[u8],
    input: &mut R,
    merged: Header,
    unaccounted_header: Option<Header>,
    arg_list: Option<&str>,
    open: OpenFn<'_>,
    save: SaveFn<'_>,
) -> bool {
    let ext = match o.ga.out_fmt {
        None | Some(htsopts::OutFmt::Bam) => Ext::Bam,
        Some(htsopts::OutFmt::Sam { .. }) => Ext::Sam,
        Some(htsopts::OutFmt::Cram) => Ext::Cram,
        Some(htsopts::OutFmt::Fastx(samx_core::fastq::Kind::Fastq)) => Ext::Fq,
        Some(htsopts::OutFmt::Fastx(samx_core::fastq::Kind::Fasta)) => Ext::Fa,
    };
    let sorted = {
        let want = format!("unsorted:{}:", o.tag.as_deref().map_or("RG".into(), lossy));
        hd_ss(&merged).is_some_and(|ss| ss.starts_with(want.as_bytes()))
    };
    let mut st = Split {
        o,
        rg_ids: rg_ids(&merged).into_iter().collect(),
        merged,
        arg_list,
        base: input_basename(input_name),
        open,
        save,
        ext,
        sorted,
        un: None,
        files: Vec::new(),
        hash: HashMap::new(),
        output_count: 0,
        cnt: 0,
        threaded: 0,
        max_split: o.max_split,
        last: None,
        headers_written: false,
    };
    let ok = st.run(input, unaccounted_header);
    // `cleanup_state`: close everything, whatever happened.
    let closed = st.close_all(ok);
    ok && closed
}

impl Split<'_> {
    fn run<R: Records>(&mut self, input: &mut R, unaccounted_header: Option<Header>) -> bool {
        if self.init(unaccounted_header).is_err() {
            return false;
        }
        self.split(input).is_ok()
    }

    /// A copy of the merged header with a `@PG` line unless `--no-PG` (`sam_hdr_dup` +
    /// `samtools_add_pg_line`).
    fn dup_header(&self) -> Result<Header, ()> {
        let mut h = self.merged.clone();
        log_fill(&h);
        if let Some(cl) = self.arg_list {
            h.add_pg(cl).map_err(|_| ())?;
        }
        Ok(h)
    }

    /// Open `name` for writing with `hdr` (not yet written).
    fn open_out(&mut self, name: Vec<u8>, hdr: Header) -> Result<Out, OpenErr> {
        let (path, _) = output_names(&name);
        let letters = htsopts::mode_from_extension(&lossy(&name)).unwrap_or("");
        let (kind, level) = self
            .o
            .ga
            .out_kind(letters, None)
            .map_err(OpenErr::Unsupported)?;
        let (_, wthreads) = self.o.ga.io_threads(kind);
        let threads = if wthreads <= 1 {
            1
        } else if self.sorted || self.threaded < MAX_FULL_THREADED_WRITERS {
            wthreads
        } else if self.threaded < MAX_THREADED_WRITERS {
            wthreads.min(2)
        } else {
            1
        };
        let cram = if kind == OutKind::Cram {
            let digit = (level >= 0).then_some(level.min(9));
            // `cram_options` printed htslib's message.
            Some(
                htsopts::cram_options(digit, &self.o.ga.out_opts)
                    .ok_or(OpenErr::Unsupported("invalid CRAM output option"))?,
            )
        } else {
            None
        };
        let out = (self.open)(path).map_err(OpenErr::Io)?;
        self.threaded += 1;
        let mut w = RecordWriter::open(out, kind, level, threads, cram.as_ref(), &lossy(path));
        w.set_pool(self.o.ga.nthreads > 0);
        // hts_opt_apply: a `fastq_umi_regex` that does not compile fails `sam_open_format`
        // (the file has been created by then).
        if let Err(m) = w.set_fastq_options(
            self.o
                .ga
                .out_opts
                .iter()
                .map(|(n, v)| (n.as_str(), v.as_str())),
        ) {
            let _ = io::stdout().flush();
            eprintln!("{m}");
            return Err(OpenErr::Io(samx_core::hts_log::os_error(2)));
        }
        Ok(Out {
            name,
            hdr,
            w,
            idx_name: None,
            cram: kind == OutKind::Cram,
        })
    }

    /// `sam_hdr_write` and, with `--write-index`, `auto_index`. `Err(true)` is the header
    /// failing, `Err(false)` the index.
    fn begin_out(&mut self, out: &mut Out) -> Result<(), (bool, Option<io::Error>)> {
        out.w.write_header(&out.hdr).map_err(|e| (true, Some(e)))?;
        if self.o.ga.write_index {
            let (path, idx) = output_names(&out.name);
            if path == b"-" || path.is_empty() {
                return Err((false, None));
            }
            let (name, min_shift) = match idx {
                Some(i) => (i.to_vec(), if i.ends_with(b".bai") { 0 } else { 14 }),
                None => {
                    let mut n = path.to_vec();
                    n.extend_from_slice(if out.cram { b".crai" } else { b".csi" });
                    (n, 14)
                }
            };
            let started = if out.cram {
                out.w.start_index_named(&out.hdr, min_shift, &lossy(&name))
            } else {
                out.w.start_index(&out.hdr, min_shift)
            };
            if started.is_err() {
                warn(format!(
                    "samtools auto_index: failed to open index \"{}\" for writing: No such file or directory",
                    lossy(&name)
                ));
                return Err((false, None));
            }
            out.idx_name = Some(name);
        }
        Ok(())
    }

    /// Close one output, saving its index when it has one (`sam_idx_save` + `sam_close`).
    fn close_out(&mut self, out: Out, save_index: bool) -> bool {
        let Out {
            name, w, idx_name, ..
        } = out;
        let res = w.finish();
        let mut ok = true;
        match res {
            Err(e) => {
                print_error_errno(
                    format!("Error on closing output file \"{}\"", lossy(&name)),
                    &e,
                );
                ok = false;
            }
            Ok(index) => {
                if let (true, Some(iname), Some(index)) = (save_index, idx_name, index) {
                    let iname_s = lossy(&iname);
                    match index {
                        Err(m) => {
                            print_error(format!("writing index \"{iname_s}\" failed: {m}"));
                            ok = false;
                        }
                        Ok(idx) => {
                            let raw = idx.serialize();
                            let bytes = match idx.format() {
                                IdxFormat::Bai => Ok(raw),
                                IdxFormat::Csi => samx_core::index::bgzf_compress(&raw),
                            };
                            match bytes.and_then(|b| (self.save)(&iname, &b)) {
                                Ok(()) => {}
                                Err(e) => {
                                    warn(format!(
                                        "[E::hts_idx_save_core] Failed to save index \"{iname_s}\""
                                    ));
                                    print_error_errno(
                                        format!("writing index \"{iname_s}\" failed"),
                                        &e,
                                    );
                                    ok = false;
                                }
                            }
                        }
                    }
                }
            }
        }
        ok
    }

    fn close_all(&mut self, success: bool) -> bool {
        let mut ok = true;
        if let Some(u) = self.un.take() {
            ok &= self.close_out(u, success);
        }
        let files = std::mem::take(&mut self.files);
        for f in files.into_iter().flatten() {
            ok &= self.close_out(f, success);
        }
        ok
    }

    fn init(&mut self, unaccounted_header: Option<Header>) -> Result<(), ()> {
        let o = self.o;
        if let Some(uname) = &o.unaccounted_name {
            let hdr = match unaccounted_header {
                Some(h) => h,
                None => match self.dup_header() {
                    Ok(h) => h,
                    Err(()) => {
                        print_error(format!("Could not rewrite header for \"{uname}\""));
                        return Err(());
                    }
                },
            };
            match self.open_out(uname.clone().into_bytes(), hdr) {
                Ok(f) => self.un = Some(f),
                Err(OpenErr::Io(e)) => {
                    samx_core::hts_log::open_failed_io(uname, &e);
                    print_error_errno(
                        format!("Could not open unaccounted output file \"{uname}\""),
                        &e,
                    );
                    return Err(());
                }
                Err(OpenErr::Unsupported(m)) => {
                    print_error(m);
                    return Err(());
                }
            }
        }

        let is_rg = o.is_rg();
        let mut ids: Vec<Vec<u8>> = Vec::new();
        if is_rg && !self.sorted {
            // `count_RG`: `sam_hdr_find_tag_pos` fails on an empty `ID:` value, reported with
            // the `errno` htslib left (ENOENT; none once a thread pool exists).
            let empty_id = self
                .merged
                .text()
                .split(|&b| b == b'\n')
                .any(|l| l.starts_with(b"@RG\t") && rg_id(l).is_none());
            if empty_id {
                if samx_core::hts_log::pool() {
                    print_error("Failed to get @RG IDs");
                } else {
                    print_error_errno(
                        "Failed to get @RG IDs",
                        &samx_core::hts_log::os_error(samx_core::hts_log::ENOENT),
                    );
                }
                return Err(());
            }
            ids = rg_ids(&self.merged);
            self.output_count = ids.len();
            if o.verbose {
                warn(format!("@RG's found {}", self.output_count));
            }
        }
        if self.sorted {
            self.files.push(None);
        }
        if !is_rg || self.sorted {
            return Ok(());
        }
        // Raise the limit to the number of read groups in the header.
        if (self.max_split as i128) < self.output_count as i128 {
            self.max_split = self.output_count as i64;
        }
        for (i, id) in ids.iter().enumerate() {
            let fname = match expand_format_string(
                &o.format, &self.base, id, i as i32, o.zero_pad, self.ext,
            ) {
                Ok(n) => n,
                Err(e) => {
                    print_error(e.0);
                    return Err(());
                }
            };
            // `sam_hdr_remove_except` + `samtools_add_pg_line`
            let mut hdr = self.merged.clone();
            log_fill(&hdr);
            let mut found = false;
            hdr.retain_lines(|l| {
                if !l.starts_with(b"@RG\t") {
                    return true;
                }
                let keep = !found && rg_id(l) == Some(id.as_slice());
                found |= keep;
                keep
            })
            .map_err(|_| ())?;
            if let Some(cl) = self.arg_list
                && hdr.add_pg(cl).is_err()
            {
                print_error(format!(
                    "Could not rewrite header for \"{}\"",
                    lossy(&fname)
                ));
                return Err(());
            }
            match self.open_out(fname.clone(), hdr) {
                Ok(f) => self.files.push(Some(f)),
                Err(OpenErr::Io(e)) => {
                    samx_core::hts_log::open_failed_io(&lossy(&fname), &e);
                    print_error_errno(format!("Could not open \"{}\"", lossy(&fname)), &e);
                    return Err(());
                }
                Err(OpenErr::Unsupported(m)) => {
                    print_error(m);
                    return Err(());
                }
            }
            self.hash.insert(id.clone(), i);
        }
        Ok(())
    }

    /// The headers the first record triggers (`split` writes them after reading it).
    fn write_headers(&mut self) -> Result<(), ()> {
        if self.headers_written {
            return Ok(());
        }
        self.headers_written = true;
        if !self.o.is_rg() || self.sorted {
            return Ok(());
        }
        for i in 0..self.files.len() {
            let Some(mut f) = self.files[i].take() else {
                continue;
            };
            let r = self.begin_out(&mut f);
            let name = lossy(&f.name);
            self.files[i] = Some(f);
            match r {
                Ok(()) => {}
                Err((true, e)) => {
                    let e = e.unwrap_or_else(|| io::Error::other("write failed"));
                    print_error_errno(format!("Could not write file header to \"{name}\""), &e);
                    return Err(());
                }
                Err((false, e)) => {
                    match e {
                        Some(e) => print_error_errno(
                            format!("Could not create index for file \"{name}\""),
                            &e,
                        ),
                        None => print_error(format!(
                            "Could not create index for file \"{name}\": No such file or directory"
                        )),
                    }
                    return Err(());
                }
            }
        }
        Ok(())
    }

    fn split<R: Records>(&mut self, input: &mut R) -> Result<(), ()> {
        // The unaccounted file's header goes out before the first read.
        if let Some(mut u) = self.un.take() {
            let r = self.begin_out(&mut u);
            let uname = self.o.unaccounted_name.clone().unwrap_or_default();
            self.un = Some(u);
            match r {
                Ok(()) => {}
                Err((true, e)) => {
                    let e = e.unwrap_or_else(|| io::Error::other("write failed"));
                    print_error_errno("Could not write output file header", &e);
                    return Err(());
                }
                Err((false, _)) => {
                    print_error(format!(
                        "Creating index file for file \"{uname}\" failed: No such file or directory"
                    ));
                    return Err(());
                }
            }
        }
        let hdr = self.merged.clone();
        let mut first = true;
        let res = input.each(&hdr, |rec| {
            if first {
                first = false;
                self.write_headers()?;
            }
            self.record(rec)
        });
        match res {
            Ok(()) => {}
            Err(Ok(())) => return Err(()),
            Err(Err(ReadError(m))) => {
                if !m.is_empty() {
                    warn(m);
                }
                print_error(if first {
                    "Could not read first input record"
                } else {
                    "Could not read input record"
                });
                return Err(());
            }
        }
        // An empty input still gets its headers.
        self.write_headers()
    }

    /// One read: find its output and write it.
    fn record(&mut self, rec: &mut Vec<u8>) -> Result<(), ()> {
        let is_rg = self.o.is_rg();
        let tagname: [u8; 2] = if is_rg {
            *b"RG"
        } else {
            let t = self.o.tag.as_deref().unwrap_or_default();
            [
                t.first().copied().unwrap_or(0),
                t.get(1).copied().unwrap_or(0),
            ]
        };
        let tag_at = rb::find(rec, &tagname);
        let mut number = [0u8; 40];
        let mut val: Option<&[u8]> = None;
        if let Some(at) = tag_at {
            let v = &rec[at..];
            match v[0] {
                b'Z' | b'H' => val = rb::aux2z(v),
                b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
                    let n = rb::aux2i(v);
                    let s = if self.o.zero_pad == 0 {
                        n.to_string()
                    } else {
                        let w = if n < 0 {
                            self.o.zero_pad + 1
                        } else {
                            self.o.zero_pad
                        };
                        format!("{n:0w$}")
                    };
                    let n = s.len().min(number.len());
                    number[..n].copy_from_slice(&s.as_bytes()[..n]);
                    val = Some(&number[..n]);
                }
                _ => {}
            }
        }
        let mut slot: Option<usize> = None;
        let mut new_rg_file = false;
        if let Some(v) = val {
            slot = match &self.last {
                Some((k, s)) if k.as_slice() == v => Some(*s),
                _ => self.hash.get(v).copied(),
            };
            if self.sorted && self.o.tag.is_none() && slot.is_none() {
                // A new RG with implicit tag selection gets a file only when the header has it.
                new_rg_file = self.rg_ids.contains(v);
            }
        }
        if let Some(v) = val
            && (self.output_count as i128) < self.max_split as i128
            && slot.is_none()
            && (self.o.tag.is_some() || new_rg_file)
        {
            let v = v.to_vec();
            match self.prep_sam_file(&v, is_rg) {
                Some(s) => slot = Some(s),
                None => {
                    // The tag is shown the way bam_aux2Z does: as a string.
                    print_error(format!(
                        "Could not create output file for tag \"{}:{}\"",
                        self.o.tag.as_deref().map_or("(null)".into(), lossy),
                        lossy(&v)
                    ));
                    return Err(());
                }
            }
        }
        if let (Some(v), Some(s)) = (val, slot)
            && self.last.as_ref().is_none_or(|(k, _)| k.as_slice() != v)
        {
            self.last = Some((v.to_vec(), s));
        }
        match slot {
            Some(s) => {
                let Some(f) = self.files[s].as_mut() else {
                    return Err(());
                };
                if let Err(e) = f.w.write_record(&f.hdr, rec) {
                    print_error_errno(format!("Could not write to \"{}\"", lossy(&f.name)), &e);
                    return Err(());
                }
            }
            None => match self.un.as_mut() {
                None => {
                    let qname = lossy(rec.as_slice().qname());
                    match tag_at {
                        Some(at) => {
                            let shown = rb::aux2z(&rec[at..]).map_or("(null)".into(), lossy);
                            warn(format!(
                                "Read \"{qname}\" with unaccounted for tag \"{shown}\"."
                            ));
                        }
                        None => warn(format!(
                            "Read \"{qname}\" has no {} tag.",
                            if is_rg {
                                "RG".into()
                            } else {
                                lossy(self.o.tag.as_deref().unwrap_or_default())
                            }
                        )),
                    }
                    return Err(());
                }
                Some(u) => {
                    if let Err(e) = u.w.write_record(&u.hdr, rec) {
                        print_error_errno("Could not write to unaccounted output file", &e);
                        return Err(());
                    }
                }
            },
        }
        Ok(())
    }

    /// `prep_sam_file`: open the output for a new tag value; its slot, or `None` on failure.
    fn prep_sam_file(&mut self, tag: &[u8], is_rg: bool) -> Option<usize> {
        let o = self.o;
        let idx = if self.sorted {
            self.cnt
        } else {
            self.hash.len() as i32
        };
        let fname =
            match expand_format_string(&o.format, &self.base, tag, idx, o.zero_pad, self.ext) {
                Ok(n) => n,
                Err(e) => {
                    print_error(e.0);
                    print_error("Filename creation failed: No such file or directory");
                    return None;
                }
            };
        let shown = lossy(&fname);
        let Ok(mut hdr) = self.dup_header() else {
            print_error(format!("Adding PG line to file \"{shown}\" failed"));
            return None;
        };
        if is_rg {
            // An RG value without a matching @RG line, or sequential processing: the header
            // keeps a single @RG line with just the ID.
            let r = hdr
                .retain_lines(|l| !l.starts_with(b"@RG\t"))
                .and_then(|()| {
                    let mut line = b"@RG\tID:".to_vec();
                    line.extend_from_slice(tag);
                    hdr.add_line(&line)
                });
            if r.is_err() {
                print_error(format!("Failed to add @RG line to file \"{shown}\""));
                return None;
            }
        }
        let mut f = match self.open_out(fname, hdr) {
            Ok(f) => f,
            Err(OpenErr::Io(e)) => {
                print_error_errno(
                    format!("Opening filename for writing \"{shown}\" failed"),
                    &e,
                );
                return None;
            }
            Err(OpenErr::Unsupported(m)) => {
                print_error(m);
                return None;
            }
        };
        match self.begin_out(&mut f) {
            Ok(()) => {}
            Err((true, e)) => {
                let e = e.unwrap_or_else(|| io::Error::other("write failed"));
                print_error_errno(format!("Couldn't write header to \"{shown}\""), &e);
                return None;
            }
            Err((false, e)) => {
                match e {
                    Some(e) => print_error_errno(
                        format!("Creating index file for file \"{shown}\" failed"),
                        &e,
                    ),
                    None => print_error(format!(
                        "Creating index file for file \"{shown}\" failed: No such file or directory"
                    )),
                }
                return None;
            }
        }
        self.last = None;
        let slot;
        if self.sorted {
            // Sequential processing: close the previous output (saving its index) first.
            if let Some(prev) = self.files[0].take()
                && !self.close_out(prev, true)
            {
                return None;
            }
            self.hash.clear();
            slot = 0;
            self.cnt += 1;
            self.files[0] = Some(f);
        } else {
            slot = self.output_count;
            self.output_count += 1;
            self.files.push(Some(f));
        }
        self.hash.insert(tag.to_vec(), slot);
        Some(slot)
    }
}
