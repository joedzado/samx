//! `samx depad`: samtools 1.25 `padding.c` (`bam_pad2unpad`).
//!
//! Reads aligned to a padded reference are moved onto the unpadded one: each read's CIGAR is
//! rebuilt against the reference's gaps (pads become `P`, read gaps `D`, read bases over a
//! reference gap `I`), positions go through the padded-to-unpadded map, and with `-T` the
//! `@SQ` lengths are corrected. The reference comes from the FASTA (`-T`) or from embedded
//! reference reads (a read named like its reference at position 1).

pub mod fuzzing;

use std::io::{BufWriter, Write};

use anyhow::Result;
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::index::IdxFormat;
use samx_core::sort::record::{RawRecord, ReadError};
use samx_core::sort::{Input, OpenError, OutKind, RecordWriter, errno_text};

use super::htsopts::{self, Ev, Global, OutFmt, code};
use super::rawbam::{self as rb, *};

const SHORT: &str = "SCso:u1T:?";
const NO_PG: u32 = 1;

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 0, 0, 'T', '-')` and `--no-PG`.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, 'T' as u32),
    ("threads", true, '?' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("no-PG", false, NO_PG),
];

const BAM_FUNMAP: u16 = 4;
const BAM_CINS: u32 = 1;
const BAM_CDEL: u32 = 2;
const BAM_CREF_SKIP: u32 = 3;
const BAM_CPAD: u32 = 6;

fn usage(is_long_help: bool) -> Result<u8> {
    let _ = std::io::stdout().flush();
    let mut s = String::from(
        "\nUsage:   samtools depad <in.bam>\n\n\
Options:\n\
\x20 -s           Output is SAM (default is BAM)\n\
\x20 -S           Input is SAM (default is BAM)\n\
\x20 -u           Uncompressed BAM output (can't use with -s)\n\
\x20 -1           Fast compression BAM output (can't use with -s)\n\
\x20 -T, --reference FILE\n\
\x20              Padded reference sequence file [null]\n\
\x20 -o FILE      Output file name [stdout]\n\
\x20 --no-PG      do not add a PG line\n\
\x20 -?           Longer help\n\
\x20     --input-fmt-option OPT[=VAL]\n\
\x20              Specify a single input file format option in the form\n\
\x20              of OPTION or OPTION=VALUE\n\
\x20     --output-fmt FORMAT[,OPT[=VAL]]...\n\
\x20              Specify output format (SAM, BAM, CRAM)\n\
\x20     --output-fmt-option OPT[=VAL]\n\
\x20              Specify a single output file format option in the form\n\
\x20              of OPTION or OPTION=VALUE\n\
\x20     --write-index\n\
\x20              Automatically index the output files [off]\n\
\x20     --verbosity INT\n\
\x20              Set level of verbosity\n\
\n\
See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\n\
for more details.\n",
    );
    if is_long_help {
        s.push_str(
            "Notes:\n\n\
1. Requires embedded reference sequences (before the reads for that reference),\n   \
or ideally a FASTA file of the padded reference sequences (via a -T option).\n\n\
2. Input padded alignment reads' CIGAR strings must not use P or I operators.\n\n",
        );
    }
    eprint!("{s}");
    Ok(1)
}

pub fn run(args: &[String]) -> Result<u8> {
    run_threads(args, true)
}

/// [`run`], on one thread unless `threaded` (the fuzz target uses none).
pub(crate) fn run_threads(args: &[String], threaded: bool) -> Result<u8> {
    let io_threads = |ga: &Global, k: OutKind| if threaded { ga.io_threads(k) } else { (1, 1) };
    let mut compress_level = -1i32;
    let mut is_long_help = false;
    let mut no_pg = false;
    let mut fn_out: Option<String> = None;
    let mut ga = Global::default();

    let parsed = htsopts::getopt_all(args, SHORT, LONG);
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("depad: {m}");
                is_long_help = true;
                continue;
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'S' => {}
            'C' => ga.out_fmt = Some(OutFmt::Cram),
            's' => {
                if compress_level != -1 {
                    // samtools aborts on `assert(compress_level == -1)` (exit 134); samx exits 1
                    // with a message instead (KNOWN_DIFFERENCES #2).
                    let _ = std::io::stdout().flush();
                    eprintln!(
                        "samx depad: -s cannot follow -u or -1 (samtools aborts on an assertion)"
                    );
                    std::process::exit(1);
                }
                ga.out_fmt = Some(OutFmt::Sam { bgzf: false });
            }
            'o' => fn_out = Some(v),
            'u' | '1' => {
                compress_level = if c == 'u' as u32 { 0 } else { 1 };
                if ga.out_fmt.is_none() {
                    ga.out_fmt = Some(OutFmt::Bam);
                }
            }
            '?' => is_long_help = true,
            'T' => {
                ga.apply(code::REFERENCE, &v);
            }
            _ if c == NO_PG => no_pg = true,
            _ => {
                if !ga.apply(c, &v) {
                    let ch = char::from_u32(c)
                        .filter(char::is_ascii_graphic)
                        .unwrap_or('?');
                    eprintln!("[bam_fillmd] unrecognized option '-{ch}'\n");
                    return usage(is_long_help);
                }
            }
        }
    }
    let Some(in_fn) = parsed.positional.first() else {
        return usage(is_long_help);
    };

    let letters = fn_out
        .as_deref()
        .and_then(htsopts::mode_from_extension)
        .unwrap_or("b");
    let digit = (compress_level >= 0).then_some(compress_level);
    let kind_level = ga.out_kind(letters, digit);

    // `fai_path` + `fai_load3(.., FAI_CREATE)`: a FASTA that cannot be loaded is no FASTA.
    let reference = ga.reference.clone();
    let mut fai = reference.as_deref().and_then(|r| {
        let fn_fai = samx_core::faidx::fai_path(r);
        Faidx::load3(r, fn_fai.as_deref(), None, FaFormat::Fasta).ok()
    });

    let (read_threads, _) = match &kind_level {
        Ok((k, _)) => io_threads(&ga, *k),
        Err(_) => (1, 1),
    };
    let (mut input, h) = match ga.open_input(in_fn, read_threads) {
        Ok(x) => x,
        Err(OpenError::Open(e)) => {
            eprintln!(
                "samtools depad: failed to open \"{in_fn}\" for reading: {}",
                errno_text(&e)
            );
            return Ok(1);
        }
        Err(OpenError::Header) => {
            eprintln!("[depad] failed to read the header from \"{in_fn}\".");
            return Ok(1);
        }
    };

    // The last sequence `fix_header` fetched, kept for the first load of that reference.
    let mut kept: Kept = None;
    let mut h_fix = match fai.as_mut() {
        Some(f) => match fix_header(&h, f, &mut kept) {
            Some(x) => x,
            None => {
                eprintln!("[depad] failed to fix the header from");
                return Ok(1);
            }
        },
        None => {
            eprintln!(
                "[depad] Warning - reference lengths will not be corrected without FASTA reference"
            );
            h.clone()
        }
    };

    let (kind, level) = match kind_level {
        Ok(k) => k,
        Err(m) => {
            eprintln!("samtools depad: {m}");
            return Ok(1);
        }
    };
    let (_, threads) = io_threads(&ga, kind);
    let out_name = fn_out.as_deref().unwrap_or("-");
    let path = out_name.split_once("##idx##").map_or(out_name, |(f, _)| f);
    // BGZF output arrives a block at a time: a buffer smaller than a block passes each one
    // straight to the file instead of copying it once more.
    let cap = if kind == OutKind::Sam {
        1 << 16
    } else {
        1 << 12
    };
    let out: samx_core::io::Output = if path == "-" {
        Box::new(BufWriter::with_capacity(cap, std::io::stdout()))
    } else {
        match samx_core::io::create_file(path) {
            Ok(f) => Box::new(BufWriter::with_capacity(cap, f)),
            Err(e) => {
                samx_core::hts_log::open_failed_io(path, &e);
                eprintln!(
                    "samtools depad: failed to open \"{}\" for writing: {}",
                    fn_out.as_deref().unwrap_or("standard output"),
                    errno_text(&e)
                );
                return Ok(1);
            }
        }
    };
    let cram = if kind == OutKind::Cram {
        match ga.cram_options(digit) {
            Some(mut o) => {
                // samtools depad (`padding.c`): when CRAM is selected explicitly (-C or
                // --output-fmt cram) without -T, default to no_ref unless overridden.
                if ga.out_fmt == Some(OutFmt::Cram)
                    && ga.reference.is_none()
                    && !ga
                        .out_opts
                        .iter()
                        .any(|(k, _)| k == "no_ref" || k == "embed_ref" || k == "reference")
                {
                    o.no_ref = true;
                }
                Some(o)
            }
            None => return Ok(1),
        }
    } else {
        None
    };
    let mut w = if kind == OutKind::Sam && !ga.write_index {
        Out::Sam(out)
    } else {
        let mut w = RecordWriter::open(out, kind, level, threads, cram.as_ref(), out_name);
        w.set_pool(false);
        Out::Rw(Box::new(w))
    };

    let mut ret = 0u8;
    let mut index_name: Option<String> = None;
    'run: {
        if !no_pg && h_fix.add_pg(&samx_core::pg::command_line()).is_err() {
            eprintln!("[depad] failed to add PG line to header");
            ret = 1;
            break 'run;
        }
        let header_written = match &mut w {
            Out::Rw(w) => w.write_header(&h_fix),
            Out::Sam(o) => o.write_all(h_fix.text()),
        };
        if header_written.is_err() {
            eprintln!("[depad] failed to write header.");
            ret = 1;
            break 'run;
        }
        if ga.write_index
            && let Out::Rw(w) = &mut w
        {
            match auto_index(w, fn_out.as_deref(), &h_fix, kind == OutKind::Cram) {
                Some(n) => index_name = Some(n),
                None => {
                    ret = 1;
                    break 'run;
                }
            }
        }
        let mut st = Depad {
            h: &h,
            fai: fai.as_mut(),
            r: Vec::new(),
            q: Vec::new(),
            r_tid: -1,
            ranks: Vec::new(),
            map_len: 0,
            map_bases: 0,
            cigar2: Vec::new(),
            cig_in: Vec::new(),
            runs: Vec::new(),
            kept,
        };
        if pad2unpad(&mut st, &mut input, &h_fix, &mut w) != 0 {
            ret = 1;
        }
    }

    let closed = match w {
        Out::Rw(w) => w.finish(),
        Out::Sam(mut o) => o.flush().map(|()| None),
    };
    match closed {
        Err(_) => {
            eprintln!("[depad] error on closing output file.");
            ret = 1;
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
                    eprintln!("samtools depad: writing index failed: {m}");
                    ret = 1;
                }
            }
        }
    }
    Ok(ret)
}

/// samtools `auto_index`: no index for stdout; `##idx##` names it (`.bai` gives a BAI), else
/// `<out>.crai` for CRAM or `<out>.csi`. `None` (with samtools' message) where it fails.
fn auto_index(
    w: &mut RecordWriter,
    fn_out: Option<&str>,
    h: &Header,
    is_cram: bool,
) -> Option<String> {
    let f = fn_out.filter(|f| !f.is_empty() && *f != "-")?;
    let (name, ms) = match f.split_once("##idx##") {
        Some((_, i)) => (i.to_string(), if i.ends_with(".bai") { 0 } else { 14 }),
        None if is_cram => (format!("{f}.crai"), 14),
        None => (format!("{f}.csi"), 14),
    };
    if w.start_index_named(h, ms, &name).is_err() {
        eprintln!(
            "samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory"
        );
        return None;
    }
    Some(name)
}

/// `seq_nt16_str`
const SEQ_NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn tid2name(h: &Header, tid: i32) -> Option<&[u8]> {
    let t = usize::try_from(tid).ok()?;
    h.parsed()
        .reference_sequences()
        .get_index(t)
        .map(|(n, _)| n.as_ref())
}

fn tid2len(h: &Header, tid: i32) -> i64 {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.parsed().reference_sequences().get_index(t))
        .map_or(0, |(_, r)| r.length().get() as i64)
}

fn lossy(b: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(b)
}

/// `fai_fetch64(fai, name, &len)`: the sequence, or `None` (htslib's negative length).
fn fai_fetch(fai: &mut Faidx, name: &[u8]) -> Option<Vec<u8>> {
    fai.fetch(name).ok()
}

/// A FASTA byte as `load_unpadded_ref` stores it: gaps (`-`, `*`) 0, bases their 4-bit code,
/// `INVALID` for what `seq_nt16_table` maps to 0 (`=`).
const INVALID: u8 = 0xff;
/// htslib's `seq_nt16_table` exactly: the shared pileup table lacks its `'0'..='3'` entries
/// (A, C, G, T as 1, 2, 4, 8).
pub(crate) static HTS_NT16: [u8; 256] = {
    let mut t = samx_core::pileup::bam::SEQ_NT16_TABLE;
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t
};

static REF_CODE: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        let c = HTS_NT16[i];
        t[i] = if i == b'-' as usize || i == b'*' as usize {
            0
        } else if c == 0 {
            INVALID
        } else {
            c
        };
        i += 1;
    }
    t
};

/// The first byte of `data` that is neither a gap nor a base. Most FASTA bytes are A, C, G,
/// T, N or a gap, so each 64-byte chunk is tested for those first (a test that vectorises).
fn invalid_base(data: &[u8]) -> Option<u8> {
    let common = |b: u8| {
        let l = b | 0x20;
        l == b'a' || l == b'c' || l == b'g' || l == b't' || l == b'n' || b == b'*' || b == b'-'
    };
    data.chunks(64)
        .filter(|c| !c.iter().fold(true, |a, &b| a & common(b)))
        .find_map(|c| {
            c.iter()
                .copied()
                .find(|&b| REF_CODE[usize::from(b)] == INVALID)
        })
}

/// The number of bases (not gaps) in `data`, which [`invalid_base`] passed.
fn count_bases(data: &[u8]) -> i64 {
    let gaps: usize = data
        .chunks(255)
        .map(|c| {
            usize::from(
                c.iter()
                    .fold(0u8, |a, &b| a + u8::from(b == b'*' || b == b'-')),
            )
        })
        .sum();
    (data.len() - gaps) as i64
}

/// A fetched FASTA sequence (name, bases) kept so the next load of it needs no second read.
type Kept = Option<(Vec<u8>, Vec<u8>)>;

/// `load_unpadded_ref`: `name`'s padded FASTA sequence as 4-bit codes, gaps as 0.
fn load_unpadded_ref(
    fai: &mut Faidx,
    name: &[u8],
    ref_len: i64,
    seq: &mut Vec<u8>,
    kept: &mut Kept,
) -> bool {
    // A kept sequence already passed `invalid_base` in `get_unpadded_len`.
    let (data, checked) = match kept.take() {
        Some((n, d)) if n == name => (Some(d), true),
        _ => (fai_fetch(fai, name), false),
    };
    let got = data.as_ref().map_or(-2, |d| d.len() as i64);
    if got != ref_len {
        eprintln!(
            "[depad] ERROR: FASTA sequence {} length {got}, expected {ref_len}",
            lossy(name)
        );
        return false;
    }
    let data = data.unwrap_or_default();
    if let Some(base) = if checked { None } else { invalid_base(&data) } {
        eprintln!(
            "[depad] ERROR: Invalid character {} (ASCII {}) in FASTA sequence {}",
            base as char,
            base as i8,
            lossy(name)
        );
        return false;
    }
    seq.clear();
    seq.extend(data.iter().map(|&b| REF_CODE[usize::from(b)]));
    true
}

/// `get_unpadded_len`: the number of bases (not gaps) of `name`, or -1.
fn get_unpadded_len(fai: &mut Faidx, name: &[u8], padded_len: i64, kept: &mut Kept) -> i64 {
    let data = fai_fetch(fai, name);
    let got = data.as_ref().map_or(-2, |d| d.len() as i64);
    if got != padded_len {
        eprintln!(
            "[depad] ERROR: FASTA sequence '{}' length {got}, expected {padded_len}",
            lossy(name)
        );
        return -1;
    }
    let data = data.unwrap_or_default();
    if let Some(base) = invalid_base(&data) {
        eprintln!(
            "[depad] ERROR: Invalid character {} (ASCII {}) in FASTA sequence '{}'",
            base as char,
            base as i8,
            lossy(name)
        );
        return -1;
    }
    let n = count_bases(&data);
    *kept = Some((name.to_vec(), data));
    n
}

/// `fix_header`: `@SQ` lengths without the FASTA's gaps. `None` when an update fails.
fn fix_header(old: &Header, fai: &mut Faidx, kept: &mut Kept) -> Option<Header> {
    let refs = old.parsed().reference_sequences().clone();
    let mut new_lens: Vec<(Vec<u8>, i64)> = Vec::new();
    for (name, map) in &refs {
        let len = usize::from(map.length()) as i64;
        let un = get_unpadded_len(fai, name, len, kept);
        if un < 0 {
            eprintln!(
                "[depad] ERROR getting unpadded length of '{}', padded length {len}",
                lossy(name)
            );
        } else {
            new_lens.push((name.to_vec(), un));
        }
    }
    if new_lens.is_empty() {
        return Some(old.clone());
    }
    // sam_hdr_update_line(header, "SQ", "SN", name, "LN", len): the LN value of that @SQ line.
    let mut text = Vec::with_capacity(old.text().len());
    let mut updated = vec![false; new_lens.len()];
    for line in old.text().split_inclusive(|&b| b == b'\n') {
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let sn = body
            .starts_with(b"@SQ\t")
            .then(|| samx_core::header::line_tag(body, b"SN"))
            .flatten();
        let hit = sn.and_then(|sn| new_lens.iter().position(|(n, _)| n.as_slice() == sn));
        match hit {
            Some(k) if !updated[k] => {
                updated[k] = true;
                let ln = format!("LN:{}", new_lens[k].1);
                let mut fields: Vec<Vec<u8>> =
                    body.split(|&b| b == b'\t').map(<[u8]>::to_vec).collect();
                match fields.iter().position(|f| f.starts_with(b"LN:")) {
                    Some(i) => fields[i] = ln.into_bytes(),
                    None => fields.push(ln.into_bytes()),
                }
                text.extend_from_slice(&fields.join(&b'\t'));
                text.push(b'\n');
            }
            _ => text.extend_from_slice(line),
        }
    }
    if let Some(k) = updated.iter().position(|u| !u) {
        let (name, un) = &new_lens[k];
        eprintln!(
            "[depad] Error updating length of '{}' from {} to {un}",
            lossy(name),
            tid2len(
                old,
                refs.get_index_of(name.as_slice()).map_or(-1, |i| i as i32)
            )
        );
        return None;
    }
    let mut new_refs = refs.clone();
    for (name, un) in &new_lens {
        if let (Some(m), Some(n)) = (
            new_refs.get_mut(name.as_slice()),
            std::num::NonZeroUsize::new(*un as usize),
        ) {
            *m = noodles::sam::header::record::value::Map::<
                noodles::sam::header::record::value::map::ReferenceSequence,
            >::new(n);
        }
    }
    Header::from_text_and_refs(text, new_refs).ok()
}

struct Depad<'a> {
    h: &'a Header,
    fai: Option<&'a mut Faidx>,
    /// The current reference (4-bit codes, gaps 0) and its reference id.
    r: Vec<u8>,
    q: Vec<u8>,
    r_tid: i32,
    /// samtools' `posmap` (padded position to unpadded position for `r`) as a rank table:
    /// the bases of `r` before each 64-position block. `posmap[i]` is the block's rank plus
    /// the bases of `r` from the block start to `i` (see [`Depad::pm`]).
    ranks: Vec<u32>,
    /// `r.len()` and its number of bases when `ranks` was built (`posmap`'s length and end).
    map_len: usize,
    map_bases: i64,
    cigar2: Vec<u32>,
    /// The input CIGAR (reused).
    cig_in: Vec<u32>,
    /// Per-base operator runs of the read being depadded (reused).
    runs: Vec<(u32, i64)>,
    kept: Kept,
}

impl Depad<'_> {
    /// `update_posmap`
    fn update_posmap(&mut self) {
        self.ranks.clear();
        let mut k = 0u32;
        let mut total = 0i64;
        for c in self.r.chunks(64) {
            self.ranks.push(k);
            let n = count_nonzero(c);
            k = k.wrapping_add(n);
            total += i64::from(n);
        }
        self.map_len = self.r.len();
        self.map_bases = total;
    }

    /// `posmap[i]`. Positions past the reference (where samtools reads past its map) carry on
    /// one unpadded base per padded one.
    fn pm(&self, i: i64) -> i32 {
        match usize::try_from(i) {
            Ok(u) if u < self.map_len => {
                let b = u / 64;
                // An int in samtools: wraps past 2^31 bases.
                self.ranks[b].wrapping_add(count_nonzero(&self.r[b * 64..u])) as i32
            }
            _ => (self.map_bases + (i - self.map_len as i64)) as i32,
        }
    }

    fn load(&mut self, tid: i32) -> bool {
        let Some(fai) = self.fai.as_deref_mut() else {
            return false;
        };
        let name = tid2name(self.h, tid).unwrap_or_default().to_vec();
        load_unpadded_ref(
            fai,
            &name,
            tid2len(self.h, tid),
            &mut self.r,
            &mut self.kept,
        )
    }
}

/// `bam_seqi(bam_get_seq(b), i)`, reading on into the record's later bytes as htslib does for a
/// CIGAR longer than SEQ.
fn seqi_any(rec: &[u8], i: usize) -> u8 {
    let at = seq_off(rec) + i / 2;
    let b = rec.get(at).copied().unwrap_or(0);
    if i & 1 == 0 { b >> 4 } else { b & 0xf }
}

/// `unpad_seq`: the read's bases along the padded reference (4-bit codes, 0 for D/N). 0 on
/// success, -1 on a CIGAR operation it cannot take.
fn unpad_seq(rec: &[u8], cigar: &[u32], s: &mut Vec<u8>) -> i32 {
    let mut warned = false;
    let length: i64 = cigar
        .iter()
        .filter(|&&c| cigar_type(c & 0xf) & 2 != 0)
        .map(|&c| (c >> 4) as i64)
        .sum();
    s.clear();
    s.reserve(usize::try_from(length).unwrap_or(0));
    let seq = &rec[seq_off(rec).min(rec.len())..];
    let mut j = 0usize;
    for &c in cigar {
        let (op, ol) = (c & 0xf, (c >> 4) as usize);
        match op {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                if (j + ol).div_ceil(2) <= seq.len() {
                    s.extend((j..j + ol).map(|i| {
                        let b = seq[i / 2];
                        if i & 1 == 0 { b >> 4 } else { b & 0xf }
                    }));
                } else {
                    s.extend((j..j + ol).map(|i| seqi_any(rec, i)));
                }
                j += ol;
            }
            BAM_CSOFT_CLIP => j += ol,
            BAM_CHARD_CLIP => {}
            BAM_CDEL => s.resize(s.len() + ol, 0),
            BAM_CREF_SKIP => {
                s.resize(s.len() + ol, 0);
                if !warned {
                    warned = true;
                    eprintln!(
                        "[depad] WARNING: CIGAR op N treated as op D in read {}",
                        lossy(rec.qname())
                    );
                }
            }
            _ => {
                eprintln!(
                    "[depad] ERROR: Didn't expect CIGAR op {} in read {}",
                    CIGAR_STR[op as usize] as char,
                    lossy(rec.qname())
                );
                return -1;
            }
        }
    }
    (length != s.len() as i64) as i32
}

fn cig_op(len: u32, op: u32) -> u32 {
    (len << 4) | op
}

/// Replace the record's CIGAR as htslib writes it: inline, or for more than 65535 operations a
/// stand-in `<qlen>S<rlen>N` with the real one in a `CG` tag at the end.
fn put_cigar(rec: &mut Vec<u8>, cigar: &[u32]) {
    if cigar.len() <= 0xffff {
        set_cigar(rec, cigar);
        return;
    }
    let rlen: u32 = cigar
        .iter()
        .filter(|&&c| cigar_type(c & 0xf) & 2 != 0)
        .map(|&c| c >> 4)
        .sum();
    let qlen = rec.l_seq() as u32;
    set_cigar(
        rec,
        &[cig_op(qlen, BAM_CSOFT_CLIP), cig_op(rlen, BAM_CREF_SKIP)],
    );
    let mut data = Vec::with_capacity(5 + 4 * cigar.len());
    data.push(b'I');
    data.extend_from_slice(&(cigar.len() as u32).to_le_bytes());
    for c in cigar {
        data.extend_from_slice(&c.to_le_bytes());
    }
    rb::append(rec, b"CG", b'B', &data);
}

/// The CIGAR htslib holds for a record read from BAM (a `CG` tag replaces a stand-in), into
/// `out`, with the `CG` tag removed from `rec` when it was used.
fn take_cigar(rec: &mut Vec<u8>, out: &mut Vec<u32>) {
    out.clear();
    out.extend(samx_core::sort::record::real_cigar(rec).ops());
    let inline = rec.cigar_bytes().as_chunks::<4>().0.iter();
    if !out
        .iter()
        .copied()
        .eq(inline.map(|c| u32::from_le_bytes(*c)))
        && let Some(s) = rb::find(rec, b"CG")
    {
        let _ = rb::del(rec, s);
    }
}

/// `replace_cigar`: the inline CIGAR becomes `ops`, in place when the length is unchanged.
fn set_cigar(rec: &mut Vec<u8>, ops: &[u32]) {
    let s = cigar_off(rec);
    let n = rec.n_cigar();
    if ops.len() == n {
        for (d, o) in rec[s..s + 4 * n].as_chunks_mut::<4>().0.iter_mut().zip(ops) {
            d.copy_from_slice(&o.to_le_bytes());
        }
        return;
    }
    rec.splice(s..s + 4 * n, ops.iter().flat_map(|o| o.to_le_bytes()));
    rec[12..14].copy_from_slice(&(ops.len() as u16).to_le_bytes());
}

/// `bam_endpos`
fn endpos(rec: &[u8], cigar: &[u32]) -> i64 {
    let pos = rec.pos() as i64;
    if rec.flag() & BAM_FUNMAP == 0 && !cigar.is_empty() {
        let rlen: i64 = cigar
            .iter()
            .filter(|&&c| cigar_type(c & 0xf) & 2 != 0)
            .map(|&c| (c >> 4) as i64)
            .sum();
        // `if (rlen == 0) rlen = 1;`
        pos + rlen.max(1)
    } else {
        pos + 1
    }
}

/// Whether the read's 4-bit bases `j..j + n` are all non-zero (not `=`).
fn bases_nonzero(seq: &[u8], mut j: usize, n: usize) -> bool {
    let end = j + n;
    if j & 1 == 1 && j < end {
        if seq[j / 2] & 0xf == 0 {
            return false;
        }
        j += 1;
    }
    let full = (end - j) / 2;
    if !seq[j / 2..j / 2 + full]
        .iter()
        .all(|&b| b & 0xf0 != 0 && b & 0x0f != 0)
    {
        return false;
    }
    j += 2 * full;
    j == end || seq[j / 2] >> 4 != 0
}

/// The bytes of `s` that are not 0 (a count that vectorises).
fn count_nonzero(s: &[u8]) -> u32 {
    s.iter().fold(0u32, |a, &x| a + u32::from(x != 0))
}

/// No byte of `s` is 0 (a whole-slice test without early exit, which vectorises).
fn all_nonzero(s: &[u8]) -> bool {
    s.iter().fold(true, |a, &x| a & (x != 0))
}

/// One pass of what `unpad_seq`, the per-base classification against the padded reference and
/// its run-length encoding produce together: the runs of M/D/I/P per aligned base, merged. Only
/// for CIGARs of M, =, X, S, H and D whose reference span `r[pos..]` and sequence are in range
/// (no message `unpad_seq` would print); `false` otherwise, leaving the general path to run.
fn fused_runs(rec: &[u8], cigar: &[u32], r: &[u8], pos: i64, runs: &mut Vec<(u32, i64)>) -> bool {
    runs.clear();
    let (mut len, mut qlen) = (0usize, 0usize);
    for &c in cigar {
        let ol = (c >> 4) as usize;
        match c & 0xf {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                len += ol;
                qlen += ol;
            }
            BAM_CSOFT_CLIP => qlen += ol,
            BAM_CHARD_CLIP => {}
            BAM_CDEL => len += ol,
            _ => return false,
        }
    }
    let seq = &rec[seq_off(rec).min(rec.len())..];
    if qlen.div_ceil(2) > seq.len() {
        return false;
    }
    let Some(rr) = usize::try_from(pos)
        .ok()
        .and_then(|p| r.get(p..p.checked_add(len)?))
    else {
        return false;
    };
    let mut push = |op: u32, n: usize| match runs.last_mut() {
        Some(last) if last.0 == op => last.1 += n as i64,
        _ => runs.push((op, n as i64)),
    };
    const CODE: [u32; 4] = [BAM_CPAD, BAM_CDEL, BAM_CINS, BAM_CMATCH];
    let (mut i, mut j) = (0usize, 0usize);
    for &c in cigar {
        let ol = (c >> 4) as usize;
        if ol == 0 {
            continue; // no bases, so no run (an empty one would split the CIGAR)
        }
        match c & 0xf {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let rs = &rr[i..i + ol];
                if all_nonzero(rs) && bases_nonzero(seq, j, ol) {
                    push(BAM_CMATCH, ol);
                } else {
                    for (t, &x) in rs.iter().enumerate() {
                        let k = j + t;
                        let b = if k & 1 == 0 {
                            seq[k / 2] >> 4
                        } else {
                            seq[k / 2] & 0xf
                        };
                        push(CODE[usize::from(b != 0) << 1 | usize::from(x != 0)], 1);
                    }
                }
                i += ol;
                j += ol;
            }
            BAM_CSOFT_CLIP => j += ol,
            BAM_CDEL => {
                let rs = &rr[i..i + ol];
                if rs.iter().all(|&x| x == 0) {
                    push(BAM_CPAD, ol);
                } else if all_nonzero(rs) {
                    push(BAM_CDEL, ol);
                } else {
                    for &x in rs {
                        push(if x != 0 { BAM_CDEL } else { BAM_CPAD }, 1);
                    }
                }
                i += ol;
            }
            _ => {}
        }
    }
    true
}

/// One record of `bam_pad2unpad`. `Err` is samtools' -1 (message printed).
fn depad_record(st: &mut Depad, rec: &mut Vec<u8>) -> Result<(), ()> {
    let h = st.h;
    let mut cigar = std::mem::take(&mut st.cig_in);
    take_cigar(rec, &mut cigar);
    let tid = rec.tid();
    let qname = rec.qname();
    // The new CIGAR: unchanged (no CIGAR), one M over an embedded reference, or `st.cigar2`.
    let mut cig_ref: Option<u32> = None;
    let mut cig_new = false;
    if rec.pos() == 0 && tid >= 0 && tid2name(h, tid) == Some(qname) {
        st.r_tid = tid;
        let mut r = std::mem::take(&mut st.r);
        let bad = unpad_seq(rec, &cigar, &mut r) != 0;
        st.r = r;
        if bad {
            eprintln!(
                "[depad] ERROR: Problem parsing SEQ and/or CIGAR in reference {}",
                lossy(qname)
            );
            return Err(());
        }
        if tid2len(h, tid) != st.r.len() as i64 {
            eprintln!(
                "[depad] ERROR: (Padded) length of '{}' is {} in BAM header, but {} in embedded reference",
                lossy(qname),
                tid2len(h, tid),
                st.r.len()
            );
            return Err(());
        }
        if let Some(fai) = st.fai.as_deref_mut() {
            let name = tid2name(h, tid).unwrap_or_default();
            if !load_unpadded_ref(fai, name, tid2len(h, tid), &mut st.q, &mut st.kept) {
                eprintln!(
                    "[depad] ERROR: Failed to load embedded reference '{}' from FASTA",
                    lossy(name)
                );
                return Err(());
            }
            for i in 0..st.r.len() {
                if st.r[i] != st.q[i] {
                    let show = |c: u8| {
                        if c != 0 {
                            SEQ_NT16_STR[c as usize]
                        } else {
                            b'-'
                        }
                    };
                    eprintln!(
                        "[depad] ERROR: Embedded sequence and reference FASTA don't match for {} base {}, '{}' vs '{}'",
                        lossy(name),
                        i + 1,
                        show(st.r[i]) as char,
                        show(st.q[i]) as char
                    );
                    return Err(());
                }
            }
        }
        cig_ref = Some(cig_op(rec.l_seq() as u32, BAM_CMATCH));
        st.update_posmap();
    } else if !cigar.is_empty() {
        if tid < 0 {
            eprintln!(
                "[depad] ERROR: Read '{}' has CIGAR but no RNAME",
                lossy(qname)
            );
            return Err(());
        } else if tid == st.r_tid {
        } else if st.fai.is_some() {
            if !st.load(tid) {
                eprintln!(
                    "[depad] ERROR: Failed to load '{}' from reference FASTA",
                    lossy(tid2name(h, tid).unwrap_or_default())
                );
                return Err(());
            }
            st.update_posmap();
            st.r_tid = tid;
        } else {
            eprintln!(
                "[depad] ERROR: Missing {} embedded reference sequence (and no FASTA file)",
                lossy(tid2name(h, tid).unwrap_or(b"(null)"))
            );
            return Err(());
        }
        let pos = rec.pos() as i64;
        let mut runs = std::mem::take(&mut st.runs);
        let fused = fused_runs(rec, &cigar, &st.r, pos, &mut runs);
        let mut q = std::mem::take(&mut st.q);
        if !fused && unpad_seq(rec, &cigar, &mut q) != 0 {
            st.q = q;
            st.runs = runs;
            eprintln!(
                "[depad] ERROR: Problem parsing SEQ and/or CIGAR in read {}",
                lossy(qname)
            );
            return Err(());
        }
        let c2 = &mut st.cigar2;
        c2.clear();
        let n = cigar.len();
        let op_of = |c: u32| c & 0xf;
        if op_of(cigar[0]) == BAM_CSOFT_CLIP {
            c2.push(cigar[0]);
        } else if op_of(cigar[0]) == BAM_CHARD_CLIP {
            c2.push(cigar[0]);
            if n > 2 && op_of(cigar[1]) == BAM_CSOFT_CLIP {
                c2.push(cigar[1]);
            }
        }
        let r = &st.r;
        let rk = |k: i64| -> bool {
            usize::try_from(k)
                .ok()
                .and_then(|k| r.get(k))
                .is_some_and(|&c| c != 0)
        };
        if !fused {
            // The CIGAR operator for each base of the aligned read.
            let span = usize::try_from(pos)
                .ok()
                .and_then(|p| r.get(p..p.checked_add(q.len())?));
            if let Some(rr) = span {
                const CODE: [u8; 4] = [
                    BAM_CPAD as u8,
                    BAM_CDEL as u8,
                    BAM_CINS as u8,
                    BAM_CMATCH as u8,
                ];
                for (c, &x) in q.iter_mut().zip(rr) {
                    *c = CODE[usize::from(*c != 0) << 1 | usize::from(x != 0)];
                }
            }
            if span.is_none() {
                // Past either end of the reference: htslib reads its buffer there; no base.
                for (i, c) in q.iter_mut().enumerate() {
                    let k = pos + i as i64;
                    *c = if *c != 0 {
                        if rk(k) {
                            BAM_CMATCH as u8
                        } else {
                            BAM_CINS as u8
                        }
                    } else if rk(k) {
                        BAM_CDEL as u8
                    } else {
                        BAM_CPAD as u8
                    };
                }
            }
            runs.clear();
            for &c in &q {
                match runs.last_mut() {
                    Some(last) if last.0 == u32::from(c) => last.1 += 1,
                    _ => runs.push((u32::from(c), 1)),
                }
            }
        }
        let first = runs.first().map_or(BAM_CMATCH, |r| r.0);
        let lead_pads = || -> i64 {
            let mut k = 0i64;
            while k + 1 < pos && !rk(pos - k - 1) {
                k += 1;
            }
            k
        };
        let k: i64 = if first == BAM_CINS {
            let k = lead_pads();
            if k != 0 {
                c2.push(cig_op(k as u32, BAM_CPAD));
            }
            0
        } else if first == BAM_CPAD {
            lead_pads()
        } else {
            0
        };
        // The runs, the first one after any leading pads it absorbs (one M when there are none).
        match runs.split_first() {
            None => c2.push(cig_op((k + 1) as u32, first)),
            Some((&(op0, n0), rest)) => {
                c2.push(cig_op((k + n0) as u32, op0));
                for &(op, n) in rest {
                    c2.push(cig_op(n as u32, op));
                }
            }
        }
        st.runs = runs;
        if op_of(cigar[n - 1]) == BAM_CSOFT_CLIP {
            c2.push(cigar[n - 1]);
        } else if op_of(cigar[n - 1]) == BAM_CHARD_CLIP {
            if n > 2 && op_of(cigar[n - 2]) == BAM_CSOFT_CLIP {
                c2.push(cigar[n - 2]);
            }
            c2.push(cigar[n - 1]);
        }
        // Redundant P operators between M/D ones, e.g. 5M2P10M -> 15M.
        for i in 2..c2.len() {
            if op_of(c2[i - 1]) == BAM_CPAD {
                let pre = op_of(c2[i - 2]);
                let post = op_of(c2[i]);
                if (pre == BAM_CMATCH || pre == BAM_CDEL)
                    && (post == BAM_CMATCH || post == BAM_CDEL)
                {
                    c2[i - 1] = 0;
                    if pre == post {
                        c2[i] = cig_op((c2[i - 2] >> 4).wrapping_add(c2[i] >> 4), post);
                        c2[i - 2] = 0;
                    }
                }
            }
        }
        c2.retain(|&c| c != 0);
        cig_new = true;
        st.q = q;
    }

    // Even unmapped reads can have a POS value, e.g. if their mate was mapped.
    if rec.pos() != -1 {
        if st.map_len == 0 && st.r.is_empty() {
            eprintln!(
                "[depad] ERROR: No reference sequence for read {}",
                lossy(qname)
            );
            return Err(());
        }
        let p = st.pm(rec.pos() as i64);
        set_pos(rec, p);
    }
    let (mtid, mpos) = (rec.mtid(), rec.mpos());
    if mtid < 0 || mpos < 0 {
        set_mtid(rec, -1);
        set_mpos(rec, -1);
    } else if mtid == rec.tid() {
        let p = st.pm(mpos as i64);
        set_mpos(rec, p);
    } else {
        if st.fai.is_none() {
            eprintln!(
                "[depad] ERROR: Needed reference {} sequence for mate (and no FASTA file)",
                lossy(tid2name(h, mtid).unwrap_or(b"(null)"))
            );
            return Err(());
        }
        if !st.load(mtid) {
            eprintln!(
                "[depad] ERROR: Failed to load '{}' from reference FASTA",
                lossy(tid2name(h, mtid).unwrap_or(b"(null)"))
            );
            return Err(());
        }
        st.update_posmap();
        let p = st.pm(mpos as i64);
        set_mpos(rec, p);
        if !st.load(rec.tid()) {
            eprintln!(
                "[depad] ERROR: Failed to load '{}' from reference FASTA",
                lossy(tid2name(h, rec.tid()).unwrap_or(b"(null)"))
            );
            return Err(());
        }
        st.update_posmap();
    }
    let one;
    let out: &[u32] = if let Some(c) = cig_ref {
        one = [c];
        &one
    } else if cig_new {
        &st.cigar2
    } else {
        &cigar
    };
    if cig_ref.is_some() || cig_new {
        put_cigar(rec, out);
    }
    // `bam_reg2bin`
    let bin = samx_core::index::reg2bin(rec.pos() as i64, endpos(rec, out), 14, 5) as u16;
    rec[10..12].copy_from_slice(&bin.to_le_bytes());
    st.cig_in = cigar;
    Ok(())
}

/// The output. Plain SAM is formatted straight from the record bytes (`sam_format1`); the
/// other formats, and an index request, go through the shared writer.
enum Out {
    Rw(Box<RecordWriter>),
    Sam(samx_core::io::Output),
}

/// `bam_pad2unpad`: 0, 1 (truncated input) or -1.
fn pad2unpad(st: &mut Depad, input: &mut Input, h_out: &Header, w: &mut Out) -> i32 {
    let h = st.h;
    let names = samx_core::raw::ref_names(h_out);
    let mut line: Vec<u8> = Vec::new();
    let res = input.for_each(h, |rec| -> Result<(), i32> {
        // Cannot depad unmapped CRAM data
        if rec.flag() & BAM_FUNMAP == 0 {
            depad_record(st, rec).map_err(|()| -1)?;
        } else {
            rb::cg_last(rec);
        }
        let written = match w {
            // `sam_write1(out, h, b)` gets the input header, not the fixed one written.
            Out::Rw(w) => w.write_record(h, rec),
            Out::Sam(o) => {
                line.clear();
                samx_core::raw::sam::format_record(&names, rec, &mut line)
                    .and_then(|()| o.write_all(&line))
            }
        };
        if let Err(e) = written {
            // An index push failure logs its own lines first; `errno` is then a stale ENOENT.
            let why = match e
                .get_ref()
                .and_then(|x| x.downcast_ref::<samx_core::sort::IndexPushError>())
            {
                Some(m) => {
                    eprintln!("{}", m.0);
                    "No such file or directory".to_string()
                }
                None => errno_text(&e),
            };
            eprintln!("samtools depad: error writing to output: {why}");
            return Err(-1);
        }
        Ok(())
    });
    match res {
        Ok(()) => 0,
        Err(Ok(code)) => code,
        Err(Err(ReadError(m))) => {
            if !m.is_empty() {
                eprintln!("{m}");
            }
            eprintln!("[depad] truncated file.");
            1
        }
    }
}
