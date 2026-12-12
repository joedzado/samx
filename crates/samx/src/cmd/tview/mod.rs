//! `samx tview`: samtools 1.25 `bam_tview.c` with its back ends `bam_tview_html.c` (`-d H`,
//! `-d T`) and `bam_tview_curses.c` (`-d C`, the default), on the shared pileup engine.
//!
//! What it draws (kept exactly as samtools does it):
//! - row 0 the position scale, row 1 the reference (`N` without a FASTA), row 2 the consensus
//!   from samtools' `bcf_call_glfgen` + htslib `errmod` ([`call`]), then one row per level from
//!   samtools' `bam_lpileup` ([`lpl`]);
//! - the window is `mcol` columns wide: 80, or `$COLUMNS` (when at least 10) for `-d H`/`-d T`,
//!   or `-w`; the terminal's width for the interactive view;
//! - `-X` opens the argument after the alignment file as the alignment *and* its index (so the
//!   first file name is never read), and with `-d C` the index is looked up next to it.
//!
//! `-d C` (and no `-d`) is interactive when standard input and output are terminals
//! ([`curses`], on crossterm so it also runs on Windows). Otherwise it prints what the pinned
//! samtools 1.25 reference (built without curses) prints there: the `-d T` text, with the
//! index looked up next to the opened file.

mod call;
mod curses;
mod draw;
pub mod fuzzing;
mod html;
mod lpl;
mod region;

use std::collections::HashSet;
use std::io::IsTerminal;

use anyhow::Result;

use super::htsopts::{self, Ev, Global, code};
use draw::{DrawError, Tview, tid2name};
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::pileup::input::{Input, InputOpts, OpenError};

const SHORT: &str = "s:p:d:Xw:i";

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 0, '-')`
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, code::REFERENCE),
    ("threads", true, '?' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

const USAGE: &str = "Usage: samtools tview [options] <aln.bam> [ref.fasta]
Options:
   -d display      output as (H)tml or (C)urses or (T)ext 
   -X              include customized index file
   -p chr:pos      go directly to this position
   -s STR          display only reads from this sample or group
   -w INT          display width (with -d T only)
   -i              hide inserts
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

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Curses,
    Html,
    Text,
}

fn usage_exit() -> Result<u8> {
    eprint!("{USAGE}");
    Ok(1)
}

/// glibc `strtol(s, &end, 10)`: the value (saturating) and whether the whole string was used
/// and held digits.
fn strtol(s: &str) -> (i64, bool) {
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
    let start = i;
    let mut v: i64 = 0;
    let mut over = false;
    while i < b.len() && b[i].is_ascii_digit() {
        match v
            .checked_mul(10)
            .and_then(|x| x.checked_add(i64::from(b[i] - b'0')))
        {
            Some(x) if !over => v = x,
            _ => over = true,
        }
        i += 1;
    }
    if i == start {
        return (0, false);
    }
    let v = match (over, neg) {
        (true, false) => i64::MAX,
        (true, true) => i64::MIN,
        (false, true) => -v,
        (false, false) => v,
    };
    (v, i == b.len())
}

/// `get_rg_sample`: the IDs of the `@RG` lines whose ID or SM is `sample`.
fn rg_sample(h: &Header, sample: &str) -> HashSet<Vec<u8>> {
    let mut set = HashSet::new();
    for line in h.text().split(|&c| c == b'\n') {
        let Some(rest) = line.strip_prefix(b"@RG\t") else {
            continue;
        };
        let field = |tag: &[u8]| {
            rest.split(|&c| c == b'\t')
                .find_map(|f| f.strip_prefix(tag))
        };
        let Some(id) = field(b"ID:") else { continue };
        if id != sample.as_bytes() && field(b"SM:") != Some(sample.as_bytes()) {
            continue;
        }
        set.insert(id.to_vec());
    }
    set
}

pub fn run(args: &[String]) -> Result<u8> {
    run_impl(args, samx_core::threads::default_extra(), true)
}

/// [`run`] with `extra` decode threads; `print` off builds the output without writing it (the
/// fuzz target).
pub(crate) fn run_impl(args: &[String], extra: usize, print: bool) -> Result<u8> {
    let mut mode = Mode::Curses;
    let mut display_width: i32 = 0;
    let mut samples: Option<String> = None;
    let mut position: Option<String> = None;
    let mut show_inserts = true;
    let mut has_index_file = false;
    let mut ga = Global::default();

    let parsed = htsopts::getopt(args, SHORT, LONG);
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("tview: {m}");
                return usage_exit();
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'w' => {
                let (w, ok) = strtol(&v);
                display_width = w as i32;
                if !ok || display_width < 1 {
                    eprintln!("Could not parse: -w {v}");
                    return Ok(1);
                }
            }
            's' => samples = Some(v),
            'p' => position = Some(v),
            'X' => has_index_file = true,
            'i' => show_inserts = false,
            'd' => {
                mode = match v.as_bytes().first() {
                    Some(b'H' | b'h') => Mode::Html,
                    Some(b'T' | b't') => Mode::Text,
                    _ => Mode::Curses,
                }
            }
            '?' => return usage_exit(),
            _ => {
                if !ga.apply(c, &v) {
                    return usage_exit();
                }
            }
        }
    }
    let pos = parsed.positional;
    if pos.is_empty() {
        return usage_exit();
    }
    if display_width != 0 && mode == Mode::Curses {
        eprintln!("The -w option is currently supported only with -d T and -d H");
        return Ok(1);
    }
    let (fasta, fn_idx, aln) = if !has_index_file {
        (
            pos.get(1).cloned().or(ga.reference.clone()),
            None,
            pos[0].clone(),
        )
    } else {
        let r = pos.get(2).cloned().or(ga.reference.clone());
        if pos.len() < 2 {
            eprintln!("Incorrect number of arguments provided! Aborting...");
            return Ok(1);
        }
        (r, Some(pos[1].clone()), pos[1].clone())
    };
    let interactive = print
        && mode == Mode::Curses
        && std::io::stdin().is_terminal()
        && std::io::stdout().is_terminal();
    // The curses back end (and its no-curses fallback) never passes the index file name on.
    let fn_idx = if mode == Mode::Curses { None } else { fn_idx };

    // base_tv_init
    let opts = InputOpts {
        reference: ga.input_reference(),
        threads: extra,
        decode_md: ga.decode_md(),
        shared_reference: false,
        filter: samx_core::pileup::input::input_filter(
            ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        ),
    };
    // `-X` with `-d T`/`-d H`: samtools loads the index from the very file it opened as the
    // alignment (`sam_index_load2(fp, fn, fn)` with `fn` the second argument, `##idx##` and all),
    // which no alignment file can satisfy.
    let index_is_aln = fn_idx.is_some();
    if super::htsopts::hopen_exec_format_error(&aln) {
        eprintln!("samtools tview: can't open \"{aln}\": Exec format error");
        return Ok(1);
    }
    let input = match Input::open(&aln, None, !index_is_aln, &opts) {
        Ok(i) => i,
        Err(OpenError::Open(m)) => {
            eprintln!("samtools tview: can't open \"{aln}\": {m}");
            return Ok(1);
        }
        Err(OpenError::Header) => {
            eprintln!("samtools tview: cannot read \"{aln}\"");
            return Ok(1);
        }
        Err(OpenError::Index) => {
            samx_core::hts_log::idx_failure(&aln, None);
            eprintln!("samtools tview: cannot read index for \"{aln}\"");
            return Ok(1);
        }
    };
    if index_is_aln {
        samx_core::hts_log::idx_load_failed(std::path::Path::new(&aln));
        eprintln!("samtools tview: cannot read index for \"{aln}\"");
        return Ok(1);
    }
    let header = input.header.clone();
    let fai = fasta
        .as_deref()
        .and_then(|f| Faidx::load3(f, None, None, FaFormat::Fasta).ok());
    let mut tv = Tview::new(header, input, fai);
    if let Some(s) = &samples {
        let set = rg_sample(&tv.header, s);
        if set.is_empty() {
            eprintln!("samtools tview: The sample or read group \"{s}\" not present.");
            return Ok(1);
        }
        tv.rg = Some(set);
    }
    if mode != Mode::Curses || !interactive {
        tv.mrow = 99999;
        if let Ok(c) = std::env::var("COLUMNS") {
            tv.mcol = htsopts::atoi(&c);
            if tv.mcol < 10 {
                tv.mcol = 80;
            }
        }
        if display_width != 0 {
            tv.mcol = display_width;
        }
    }
    tv.ins = show_inserts;

    let mut term = if interactive {
        match curses::Term::init(&mut tv) {
            Ok(t) => Some(t),
            Err(e) => {
                eprintln!("samtools tview: cannot initialise the terminal: {e}");
                return Ok(1);
            }
        }
    } else {
        None
    };
    let fail = |term: &mut Option<curses::Term>, msg: &str| -> Result<u8> {
        if let Some(t) = term.take() {
            t.end();
        }
        eprint!("{msg}");
        Ok(1)
    };
    if let Some(p) = &position {
        let names = region::Names::new(&tv.header);
        match region::parse_region(p.as_bytes(), &names) {
            Some((tid, beg, _)) => {
                tv.curr_tid = tid;
                tv.left_pos = beg;
            }
            None => return fail(&mut term, "Unknown reference or malformed region\n"),
        }
    } else if let Some(fai) = &tv.fai {
        let n = tv.header.parsed().reference_sequences().len();
        let first = (0..n).find(|&i| {
            tid2name(&tv.header, i as i32).is_some_and(|name| fai.index.id(name).is_some())
        });
        match first {
            Some(i) => tv.curr_tid = i as i32,
            None => {
                return fail(
                    &mut term,
                    "None of the BAM sequence names present in the fasta file\n",
                );
            }
        }
    }

    let draw_err = |term: &mut Option<curses::Term>, e: DrawError| -> Result<u8> {
        match e {
            DrawError::Reference => fail(
                term,
                "Could not read the reference sequence. Is it seekable (plain text or compressed + .gzi indexed with bgzip)?\n",
            ),
            DrawError::Read => fail(term, "samtools tview: could not read from input file\n"),
        }
    };
    let (tid, left) = (tv.curr_tid, tv.left_pos);
    if let Some(t) = &mut term {
        if let Err(e) = t.run(&mut tv, tid, left) {
            return draw_err(&mut term, e);
        }
        if let Some(t) = term.take() {
            t.end();
        }
        return Ok(0);
    }
    let mut grid = html::Grid::new(tv.mcol);
    if let Err(e) = tv.draw_aln(&mut grid, tid, left) {
        return draw_err(&mut term, e);
    }
    let mut out = Vec::new();
    match mode {
        Mode::Html => {
            let title = match tid2name(&tv.header, tid) {
                Some(n) => n.to_vec(),
                None => b"(null)".to_vec(),
            };
            html::write_html(&grid, &title, left + 1, &mut out);
        }
        _ => html::write_text(&grid, print && std::io::stdout().is_terminal(), &mut out),
    }
    if print {
        html::flush(&out);
    }
    Ok(0)
}
