//! `samtools reset`: undo alignment. Records become unmapped and in read orientation, aligner
//! tags and secondary/supplementary records are dropped, and the header keeps only `@RG`/`@PG`
//! lines (`reset.c`).

use std::collections::HashSet;
use std::io::{self, IsTerminal, Write};

use anyhow::Result;
use samx_core::fastq::build_unmapped;
use samx_core::header::{Header, line_tag};
use samx_core::io::open_output;
use samx_core::sort::record::{RawRecord, skip_aux};
use samx_core::sort::{Input, OpenError, OutKind, RecordWriter};

use super::htsopts::{self, Ev, Global, code};
use super::rawbam;

const USAGE: &str = "Usage: samtools reset [options]
  -o FILE      Output file
  -x, --remove-tag STR
               Aux tags to be removed
      --keep-tag STR
               Aux tags to be retained. Equivalent to -x ^STR
      --reject-PG ID
               Removes PG line with ID matching to input and succeeding PG lines
      --no-RG  To have RG lines or not
      --no-PG  To have PG entry or not for reset operation
      --dupflag
               Keeps the duplicate flag as it is
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
  -T, --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

const KEEP_TAG: u32 = 128 + 'x' as u32;
const NO_RG: u32 = 1;
const NO_PG: u32 = 2;
const DUPFLAG: u32 = 3;

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, 'T', '@')` plus reset's options.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, 'T' as u32),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("keep-tag", true, KEEP_TAG),
    ("remove-tag", true, 'x' as u32),
    ("no-RG", false, NO_RG),
    ("reject-PG", true, 'p' as u32),
    ("no-PG", false, NO_PG),
    ("dupflag", false, DUPFLAG),
];

/// Aux tags reset removes by default (besides `RG` with `--no-RG`).
const DEFAULT_TAGS: [&[u8; 2]; 15] = [
    b"AS", b"CC", b"CG", b"CP", b"H1", b"H2", b"HI", b"H0", b"IH", b"MC", b"MD", b"MQ", b"NM",
    b"SA", b"TS",
];

const BAM_FPAIRED: u16 = 1;
const BAM_FPROPER_PAIR: u16 = 2;
const BAM_FUNMAP: u16 = 4;
const BAM_FMUNMAP: u16 = 8;
const BAM_FREVERSE: u16 = 16;
const BAM_FMREVERSE: u16 = 32;
const BAM_FSECONDARY: u16 = 256;
const BAM_FDUP: u16 = 1024;
const BAM_FSUPPLEMENTARY: u16 = 2048;

fn usage(to_stdout: bool) {
    let _ = io::stdout().flush();
    if to_stdout {
        let _ = io::stdout().write_all(USAGE.as_bytes());
        let _ = io::stdout().flush();
    } else {
        eprint!("{USAGE}");
    }
}

/// samtools `parse_aux_list`: comma-separated two-character tags added to `set`.
fn parse_aux_list(set: &mut Option<HashSet<[u8; 2]>>, arg: &str) -> bool {
    let h = set.get_or_insert_with(HashSet::new);
    let mut s = arg.as_bytes();
    while s.len() >= 2 {
        h.insert([s[0], s[1]]);
        s = &s[2..];
        if s.first() == Some(&b',') {
            s = &s[1..];
        } else if !s.is_empty() {
            break;
        }
    }
    if !s.is_empty() {
        let _ = io::stdout().flush();
        eprintln!(
            "main_reset: Error parsing option, auxiliary tags should be exactly two characters long."
        );
        *set = None;
        return false;
    }
    true
}

pub fn run(argv: &[String]) -> Result<u8> {
    let parsed = htsopts::getopt(argv, "o:@:x:O:T:", LONG);
    let mut ga = Global::default();
    let mut keep_rgs = true;
    let mut no_pg = false;
    let mut keep_dup = false;
    let mut pgid: Option<String> = None;
    let mut outname: Option<String> = None;
    let mut keep: Option<HashSet<[u8; 2]>> = None;
    let mut remove: Option<HashSet<[u8; 2]>> = None;
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("reset: {m}");
                usage(false);
                return Ok(1);
            }
        };
        let ok = match c {
            NO_RG => std::mem::replace(&mut keep_rgs, false),
            NO_PG => !std::mem::replace(&mut no_pg, true),
            DUPFLAG => {
                keep_dup = true;
                true
            }
            KEEP_TAG => parse_aux_list(&mut keep, &v),
            _ => match char::from_u32(c).unwrap_or('\0') {
                'p' => pgid.replace(v).is_none(),
                'o' => outname.replace(v).is_none(),
                'x' => match v.strip_prefix('^') {
                    Some(rest) => parse_aux_list(&mut keep, rest),
                    None => parse_aux_list(&mut remove, &v),
                },
                'T' => ga.apply(code::REFERENCE, &v),
                '?' => false,
                _ => ga.apply(c, &v),
            },
        };
        if !ok {
            usage(false);
            return Ok(1);
        }
    }
    if argv.is_empty() && io::stdin().is_terminal() {
        usage(true);
        return Ok(0);
    }
    if parsed.positional.len() > 1 {
        usage(false);
        return Ok(1);
    }
    let inname = parsed.positional.first().map_or("-", String::as_str);
    let outname = outname.unwrap_or_else(|| "-".into());

    // update_aux_conf
    if keep.is_none() && remove.is_none() {
        remove = Some(HashSet::new());
    }
    if let Some(k) = &mut keep
        && !keep_rgs
    {
        k.remove(b"RG");
    }
    if let Some(r) = &mut remove {
        if !keep_rgs {
            r.insert(*b"RG");
        }
        r.extend(DEFAULT_TAGS.iter().map(|t| **t));
    }

    // sam_open_format of both files before either is checked.
    let letters = htsopts::mode_from_extension(&outname).unwrap_or("");
    let out_kind = ga.out_kind(letters, None);
    let (read_threads, write_threads) =
        ga.io_threads(out_kind.map_or(samx_core::sort::OutKind::Sam, |k| k.0));
    let input = match ga.open_input(inname, read_threads) {
        Ok(x) => Some(Ok(x)),
        // `open_input` logged htslib's lines.
        Err(OpenError::Open(_)) => None,
        Err(e) => Some(Err(e)),
    };
    let output = match out_kind {
        Ok((kind, level)) => match open_output(&outname) {
            Ok(o) => {
                if kind == OutKind::Cram {
                    match ga.cram_options(None) {
                        Some(c) => Some((o, kind, level, Some(c))),
                        None => {
                            samx_core::hts_log::open_failed(
                                &outname,
                                samx_core::hts_log::EINVAL,
                                false,
                            );
                            None
                        }
                    }
                } else {
                    Some((o, kind, level, None))
                }
            }
            Err(e) => {
                samx_core::hts_log::create_failed(&outname, &e);
                None
            }
        },
        Err(m) => {
            let _ = io::stdout().flush();
            eprintln!("samtools reset: {m}");
            None
        }
    };
    let (input_failed, output_failed) = (input.is_none(), output.is_none());
    let (Some(input), Some((out, kind, level, cram))) = (input, output) else {
        let _ = io::stdout().flush();
        eprintln!(
            "Could not open {}{}{}",
            if input_failed { inname } else { "" },
            if input_failed && output_failed {
                ", "
            } else {
                ""
            },
            if output_failed { &outname[..] } else { "" }
        );
        return Ok(1);
    };
    let mut w = RecordWriter::open(out, kind, level, write_threads, cram.as_ref(), &outname);
    w.set_pool(ga.nthreads > 0);
    if let Err(m) = w.set_fastq_options(ga.out_opts.iter().map(|(n, v)| (n.as_str(), v.as_str()))) {
        let _ = io::stdout().flush();
        eprintln!("{m}");
        eprintln!("Could not open {outname}");
        return Ok(1);
    }
    let ret = reset(
        input,
        &mut w,
        &ga,
        ResetConf {
            keep_rgs,
            no_pg,
            keep_dup,
            pgid: pgid.as_deref(),
            keep: keep.as_ref(),
            remove: remove.as_ref(),
        },
    );
    if w.finish().is_err() && ret == 0 {
        return Ok(1);
    }
    Ok(ret)
}

struct ResetConf<'a> {
    keep_rgs: bool,
    no_pg: bool,
    keep_dup: bool,
    pgid: Option<&'a str>,
    keep: Option<&'a HashSet<[u8; 2]>>,
    remove: Option<&'a HashSet<[u8; 2]>>,
}

/// The tags `removeauxtags` drops, as a bitmap over all 65536 two-byte tags. A keep list wins
/// over the remove list.
fn dropped_tags(c: &ResetConf) -> Vec<u64> {
    let mut bits = vec![0u64; 1024];
    let mut set = |t: [u8; 2]| {
        let i = usize::from(u16::from_be_bytes(t));
        bits[i / 64] |= 1 << (i % 64);
    };
    match (c.keep, c.remove) {
        (Some(k), _) => {
            for hi in 0..=255u8 {
                for lo in 0..=255u8 {
                    if !k.contains(&[hi, lo]) {
                        set([hi, lo]);
                    }
                }
            }
        }
        (None, Some(r)) => r.iter().for_each(|&t| set(t)),
        (None, None) => {}
    }
    bits
}

/// `removeauxtags` on a copy of `aux` in `buf`; the surviving bytes are `buf[..end]` (the
/// returned `end`). Followed step by step: after a removal htslib looks at the bytes moved into
/// place even when only one or two are left (a tag name read partly from stale bytes), and
/// corrupt aux data stops the scan with the rest kept as it is.
fn kept_aux(aux: &[u8], dropped: &[u64], buf: &mut Vec<u8>) -> usize {
    buf.clear();
    buf.extend_from_slice(aux);
    let mut end = buf.len();
    let is_dropped = |t: [u8; 2]| {
        let i = usize::from(u16::from_be_bytes(t));
        dropped[i / 64] & (1 << (i % 64)) != 0
    };
    // bam_aux_first: a tag needs more than two bytes.
    let mut s = (end > 2).then_some(2);
    while let Some(p) = s {
        let Some(next) = skip_aux(&buf[..end], p) else {
            break;
        };
        if is_dropped([buf[p - 2], buf[p - 1]]) {
            // bam_aux_remove
            if next >= end {
                end = p - 2;
                break;
            }
            buf.copy_within(next..end, p - 2);
            end -= next - (p - 2);
            s = Some(p);
        } else {
            // bam_aux_next
            s = (end - next > 2).then_some(next + 2);
        }
    }
    end
}

/// `bam_set1` refused the record (already reported).
#[derive(Debug)]
struct SetFailed;

impl std::fmt::Display for SetFailed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Failed to set output data")
    }
}

impl std::error::Error for SetFailed {}

/// The 4-bit base codes of `packed` (`l` bases) reverse-complemented, packed again. The
/// complement of a code is its bit reversal (A 1 <-> T 8, C 2 <-> G 4, ...).
fn push_revcomp(out: &mut Vec<u8>, packed: &[u8], l: usize) {
    const COMP: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];
    let base = |i: usize| {
        let b = packed[i / 2];
        if i.is_multiple_of(2) { b >> 4 } else { b & 15 }
    };
    if l.is_multiple_of(2) {
        // Whole bytes: swap the nibbles of each byte, complemented, in reverse byte order.
        out.extend(
            packed
                .iter()
                .rev()
                .map(|&b| COMP[usize::from(b & 15)] << 4 | COMP[usize::from(b >> 4)]),
        );
        return;
    }
    let mut j = 0;
    while j + 1 < l {
        out.push(COMP[usize::from(base(l - 1 - j))] << 4 | COMP[usize::from(base(l - 2 - j))]);
        j += 2;
    }
    out.push(COMP[usize::from(base(0))] << 4);
}

#[derive(Debug)]
struct FuzzLimit;

impl std::fmt::Display for FuzzLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Fuzz limit reached")
    }
}

impl std::error::Error for FuzzLimit {}

fn reset(
    input: std::result::Result<(Input, Header), OpenError>,
    w: &mut RecordWriter,
    ga: &Global,
    c: ResetConf,
) -> u8 {
    reset_limited(input, w, ga, c, None)
}

fn reset_limited(
    input: std::result::Result<(Input, Header), OpenError>,
    w: &mut RecordWriter,
    ga: &Global,
    c: ResetConf,
    limit: Option<usize>,
) -> u8 {
    let Ok((mut input, in_header)) = input else {
        let _ = io::stdout().flush();
        eprintln!("Failed to read header from file!");
        return 1;
    };
    if input.is_unrecognised() {
        let _ = io::stdout().flush();
        eprintln!("Failed to read header from file!");
        return 1;
    }
    if input
        .set_fastq_options(ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())))
        .is_err()
    {
        return 1;
    }
    // Output header: @HD, the input's @RG lines, its @PG lines up to --reject-PG, a new @PG.
    let mut text = b"@HD\tVN:1.6\n".to_vec();
    let lines = || {
        in_header
            .text()
            .split(|&b| b == b'\n')
            .filter(|l| !l.is_empty())
    };
    if c.keep_rgs {
        for l in lines().filter(|l| l.starts_with(b"@RG\t")) {
            text.extend_from_slice(l);
            text.push(b'\n');
        }
    }
    for l in lines().filter(|l| l.starts_with(b"@PG\t")) {
        if let Some(id) = c.pgid.filter(|p| !p.is_empty()) {
            match line_tag(l, b"ID") {
                None => break,
                Some(v) if v == id.as_bytes() => break,
                _ => {}
            }
        }
        text.extend_from_slice(l);
        text.push(b'\n');
    }
    let header = match Header::from_text(text) {
        Ok(mut h) => {
            if !c.no_pg && h.add_pg(&samx_core::pg::command_line()).is_err() {
                return 1;
            }
            h
        }
        Err(_) => return 1,
    };
    if w.write_header(&header).is_err() {
        let _ = io::stdout().flush();
        eprintln!("samtools reset: Output header write failed!");
        return 1;
    }

    let mut out = Vec::new();
    let mut aux = Vec::new();
    let dropped = dropped_tags(&c);
    let any_dropped = dropped.iter().any(|&w| w != 0);
    let mut count = 0usize;
    let res = input.for_each(&in_header, |rec| -> io::Result<()> {
        if let Some(max) = limit
            && count >= max
        {
            return Err(io::Error::other(FuzzLimit));
        }
        if limit.is_some() && rec.l_seq() > (1 << 20) {
            return Err(io::Error::other(FuzzLimit));
        }
        count += 1;
        let flag = rec.flag();
        if flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
            return Ok(());
        }
        let mut flags = (flag & !BAM_FPROPER_PAIR) | BAM_FUNMAP;
        if flag & BAM_FPAIRED != 0 {
            flags |= BAM_FMUNMAP;
        }
        flags &= !BAM_FMREVERSE;
        if !c.keep_dup {
            flags &= !BAM_FDUP;
        }
        let reverse = flag & BAM_FREVERSE != 0;
        if reverse {
            flags &= !BAM_FREVERSE;
        }
        // `bam_read1` drops the CG tag of a long CIGAR.
        let rec_aux = samx_core::raw::mem_view(rec).1;
        // Nothing to drop: `removeauxtags` keeps the aux data as it is.
        let kept = if any_dropped {
            let end = kept_aux(rec_aux, &dropped, &mut aux);
            &aux[..end]
        } else {
            rec_aux
        };
        // `bam_set1` gets the stored name without its last byte (`strncpy` semantics) and
        // rejects one over 254 bytes.
        let name = &rec[32..32 + rec.l_read_name().saturating_sub(1)];
        if name.len() > 254 {
            let _ = io::stdout().flush();
            eprintln!("[E::bam_set1] Query name too long");
            eprintln!("samtools reset: Failed to set output data (22)!");
            eprintln!(": Invalid argument");
            return Err(io::Error::other(SetFailed));
        }
        // samtools decodes SEQ to text (reverse-complemented for a reverse read) and `bam_set1`
        // encodes it again: the same 4-bit codes, with a zero pad nibble.
        build_unmapped(&mut out, name, flags, &[], Some(&[][..]));
        let l = rec.l_seq();
        out[16..20].copy_from_slice(&(l as u32).to_le_bytes());
        let so = rawbam::seq_off(rec);
        let qo = so + l.div_ceil(2);
        let packed = &rec[so..qo];
        if reverse {
            push_revcomp(&mut out, packed, l);
            let at = out.len();
            out.extend_from_slice(&rec[qo..qo + l]);
            out[at..].reverse();
        } else {
            out.extend_from_slice(packed);
            if !l.is_multiple_of(2) {
                *out.last_mut().expect("odd length") &= 0xf0;
            }
            out.extend_from_slice(&rec[qo..qo + l]);
        }
        out.extend_from_slice(kept);
        w.write_record(&header, &out)
    });
    match res {
        Ok(()) => 0,
        Err(Ok(e)) => {
            if e.get_ref().is_some_and(|i| i.is::<FuzzLimit>()) {
                return 0;
            }
            let _ = io::stdout().flush();
            if e.to_string().is_empty() || e.to_string() == "ENOENT" {
                // A failed `-e`/`filter=` expression is a read failure (already reported).
                eprintln!("Error during read!");
                return 1;
            }
            if e.get_ref().is_none_or(|i| !i.is::<SetFailed>()) {
                eprintln!("samtools reset: Failed to write output data: {e}");
            }
            eprintln!("Error during write!");
            1
        }
        Err(Err(_)) => {
            let _ = io::stdout().flush();
            eprintln!("Error during read!");
            1
        }
    }
}

/// Entry point for the `reset` fuzz target (not a public API).
pub mod fuzzing {
    use std::collections::HashSet;
    use std::io::{self, Read};
    use std::path::PathBuf;
    use std::sync::OnceLock;

    use samx_core::fastq::Kind as FastxKind;
    use samx_core::sort::{OutKind, RecordWriter};

    use super::{DEFAULT_TAGS, Global, ResetConf, parse_aux_list, reset_limited};

    const MAX_INPUT: usize = 1 << 20;
    const MAX_RECORDS: usize = 4096;

    fn scratch() -> Option<&'static PathBuf> {
        static DIR: OnceLock<Option<PathBuf>> = OnceLock::new();
        DIR.get_or_init(|| {
            let d = std::env::temp_dir().join(format!("samx-reset-fuzz-{}", std::process::id()));
            std::fs::create_dir_all(&d).ok().map(|_| d)
        })
        .as_ref()
    }

    fn within_gzip_limit(bytes: &[u8]) -> bool {
        if !bytes.starts_with(&[0x1f, 0x8b]) {
            return true;
        }
        let mut out = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(bytes)
            .take((MAX_INPUT as u64) + 1)
            .read_to_end(&mut out);
        out.len() <= MAX_INPUT
    }

    /// Fuzz `samx reset`: two option bytes, optional aux-tag line when `o0 >> 6 == 3`, then
    /// alignment bytes (SAM, BGZF-wrapped BAM, raw BAM, or CRAM). Covers record mutation, tag
    /// keep/remove, `--dupflag`, `--no-RG`, `--no-PG`, `--reject-PG`, reverse-complementing, and
    /// aux filtering without panics or OOM.
    pub fn fuzz_input(data: &[u8]) {
        let Some((&[o0, o1], rest)) = data.split_first_chunk::<2>() else {
            return;
        };
        let (aux_arg, body) = if (o0 >> 6) == 3 {
            match rest.iter().position(|&b| b == b'\n') {
                Some(p) => (&rest[..p], &rest[p + 1..]),
                None => (rest, &rest[..0]),
            }
        } else {
            (&[][..], rest)
        };
        if body.len() > MAX_INPUT || !within_gzip_limit(body) {
            return;
        }
        let Some(dir) = scratch() else {
            return;
        };
        let (path, bytes) = match o0 & 3 {
            0 => (dir.join("in.sam"), body.to_vec()),
            1 => {
                let Ok(z) = samx_core::index::bgzf_compress(body) else {
                    return;
                };
                (dir.join("in.bam"), z)
            }
            2 => (dir.join("in.bam"), body.to_vec()),
            _ => (dir.join("in.cram"), body.to_vec()),
        };
        if std::fs::write(&path, &bytes).is_err() {
            return;
        }

        let keep_rgs = o0 & 4 == 0;
        let no_pg = o0 & 8 != 0;
        let keep_dup = o0 & 16 != 0;
        let pgid = (o0 & 32 != 0).then_some("p1");

        let mut keep: Option<HashSet<[u8; 2]>> = None;
        let mut remove: Option<HashSet<[u8; 2]>> = None;
        match o0 >> 6 {
            0 => {
                let mut r = HashSet::new();
                if !keep_rgs {
                    r.insert(*b"RG");
                }
                r.extend(DEFAULT_TAGS.iter().map(|t| **t));
                remove = Some(r);
            }
            1 => {
                let _ = parse_aux_list(&mut keep, "RG,NM,XB");
                if !keep_rgs && let Some(k) = &mut keep {
                    k.remove(b"RG");
                }
            }
            2 => {
                let mut r = HashSet::new();
                if !keep_rgs {
                    r.insert(*b"RG");
                }
                r.extend(DEFAULT_TAGS.iter().map(|t| **t));
                r.insert(*b"XB");
                r.insert(*b"XA");
                remove = Some(r);
            }
            _ => {
                let arg = String::from_utf8_lossy(aux_arg);
                let _ = parse_aux_list(&mut remove, &arg);
                let mut r = remove.unwrap_or_default();
                if !keep_rgs {
                    r.insert(*b"RG");
                }
                r.extend(DEFAULT_TAGS.iter().map(|t| **t));
                remove = Some(r);
            }
        }

        let out_kind = match o1 & 3 {
            0 => OutKind::Sam,
            1 => OutKind::Bam,
            2 => OutKind::SamGz,
            _ => OutKind::Fastx(FastxKind::Fastq, false),
        };
        let ga = Global {
            threads_given: true,
            nthreads: 0,
            ..Global::default()
        };
        let path_str = path.to_string_lossy();
        let input = ga.open_input(&path_str, 1);
        let mut w = RecordWriter::open(Box::new(io::sink()), out_kind, -1, 0, None, "-");
        w.set_pool(false);
        let ret = reset_limited(
            input,
            &mut w,
            &ga,
            ResetConf {
                keep_rgs,
                no_pg,
                keep_dup,
                pgid,
                keep: keep.as_ref(),
                remove: remove.as_ref(),
            },
            Some(MAX_RECORDS),
        );
        if ret == 0 {
            let _ = w.finish();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dropped(tags: &[&[u8; 2]]) -> Vec<u64> {
        let set: HashSet<[u8; 2]> = tags.iter().map(|t| **t).collect();
        dropped_tags(&ResetConf {
            keep_rgs: true,
            no_pg: true,
            keep_dup: false,
            pgid: None,
            keep: None,
            remove: Some(&set),
        })
    }

    fn kept(aux: &[u8], d: &[u64]) -> Vec<u8> {
        let mut buf = Vec::new();
        let end = kept_aux(aux, d, &mut buf);
        buf.truncate(end);
        buf
    }

    /// `removeauxtags` byte for byte, including the remainders htslib leaves behind.
    #[test]
    fn remove_aux_tags() {
        let d = dropped(&[b"NM", b"AS"]);
        assert_eq!(kept(b"XAZx\0NMc\x01ASc\x02", &d), b"XAZx\0");
        assert_eq!(kept(b"NMc\x01XBc\x05", &d), b"XBc\x05");
        // After NM goes, "AS" (two bytes) is read as a tag name and removed too.
        assert_eq!(kept(b"XBZy\0NMc\x01AS", &d), b"XBZy\0");
        // One byte left: its name is 'A' plus the stale 'M' of NM; "AM" is kept.
        assert_eq!(kept(b"NMc\x01A", &d), b"A");
        // Without a removal the remainder is never looked at.
        assert_eq!(kept(b"XBc\x01AS", &d), b"XBc\x01AS");
        // Corrupt data stops the scan; the rest stays.
        assert_eq!(kept(b"NMc\x01XBq\x01NMc\x01", &d), b"XBq\x01NMc\x01");
        assert_eq!(kept(b"", &d), b"");
        assert_eq!(kept(b"NM", &d), b"NM");
    }

    #[test]
    fn revcomp_packed() {
        let codes = b"=ACMGRSVTWYHKDBN";
        let comp = b"=TGKCYSBAWRDMHVN";
        for l in 0..9usize {
            let seq: Vec<u8> = (0..l).map(|i| ((i * 7 + 3) % 16) as u8).collect();
            let mut packed = vec![0u8; l.div_ceil(2)];
            for (i, &c) in seq.iter().enumerate() {
                packed[i / 2] |= c << if i % 2 == 0 { 4 } else { 0 };
            }
            let mut out = Vec::new();
            push_revcomp(&mut out, &packed, l);
            let mut want = vec![0u8; l.div_ceil(2)];
            for (j, &c) in seq.iter().rev().enumerate() {
                let ch = comp[c as usize];
                let code = codes.iter().position(|&x| x == ch).unwrap() as u8;
                want[j / 2] |= code << if j % 2 == 0 { 4 } else { 0 };
            }
            assert_eq!(out, want, "length {l}");
        }
    }
}
