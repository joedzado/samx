//! `samx calmd`: a port of samtools 1.25 `bam_fillmd` (`bam_md.c`).
//!
//! Records are read raw (the reader of `samx sort`), MD/NM are rebuilt from the reference as
//! `bam_fillmd1_core` does, optionally after BAQ (`-r`, htslib `sam_prob_realn`) and mapping
//! quality capping (`-C`, `sam_cap_mapq`), and written to standard output.

mod baq;
pub mod fuzzing;
pub mod out;

use std::io::{BufWriter, Write};

use anyhow::Result;
use samx_core::faidx::Faidx;
use samx_core::header::Header;
use samx_core::raw::RawRecord;
use samx_core::sort::record::{ReadError, real_cigar};
use samx_core::sort::{OpenError, OutKind, errno_text};

use super::htsopts::{self, Ev, Global};
use super::rawbam as rb;
use out::RecOut;

const USAGE: &str = "\
Usage: samtools calmd [-eubrAESQ] <aln.bam> <ref.fasta>
Options:
  -e       change identical bases to '='
  -u       uncompressed BAM output (for piping)
  -b       compressed BAM output
  -S       ignored (input format is auto-detected)
  -A       modify the quality string
  -Q       use quiet mode to output less debug info to stdout
  -r       compute the BQ tag (without -A) or cap baseQ by BAQ (with -A)
  -E       extended BAQ for better sensitivity but lower specificity
  --no-PG  do not add a PG line
      --input-fmt-option OPT[=VAL]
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
";

const USE_EQUAL: u32 = 1;
const DROP_TAG: u32 = 2;
const BIN_QUAL: u32 = 4;
const UPDATE_NM: u32 = 8;
const UPDATE_MD: u32 = 16;
const HASH_QNM: u32 = 32;

const NO_PG: u32 = 1;

const BAM_CMATCH: u32 = 0;
const BAM_CINS: u32 = 1;
const BAM_CDEL: u32 = 2;
const BAM_CREF_SKIP: u32 = 3;
const BAM_CSOFT_CLIP: u32 = 4;
const BAM_CEQUAL: u32 = 7;
const BAM_CDIFF: u32 = 8;
const BAM_FUNMAP: u16 = 4;

/// htslib `seq_nt16_table`.
pub(crate) const SEQ_NT16_TABLE: [u8; 256] = {
    let mut t = [15u8; 256];
    let map: [(u8, u8); 16] = [
        (b'=', 0),
        (b'A', 1),
        (b'C', 2),
        (b'M', 3),
        (b'G', 4),
        (b'R', 5),
        (b'S', 6),
        (b'V', 7),
        (b'T', 8),
        (b'W', 9),
        (b'Y', 10),
        (b'H', 11),
        (b'K', 12),
        (b'D', 13),
        (b'B', 14),
        (b'N', 15),
    ];
    let mut i = 0;
    while i < 16 {
        let (c, v) = map[i];
        t[c as usize] = v;
        if c.is_ascii_uppercase() {
            t[c.to_ascii_lowercase() as usize] = v;
        }
        i += 1;
    }
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    t
};

fn usage() -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}");
    Ok(1)
}

fn print_error(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools calmd: {msg}");
}

/// What `bam_fillmd1_core` is asked to do.
pub struct Opts {
    pub flag: u32,
    pub max_nm: i32,
    pub quiet: bool,
}

/// The `CG` tag of a record whose CIGAR is too long for the record (htslib holds the real CIGAR
/// in memory and the tag is not part of the aux data there): removed, returned for re-adding.
fn take_cg(rec: &mut Vec<u8>) -> Option<Vec<u8>> {
    let real = real_cigar(rec);
    let inline = rec.n_cigar();
    let long = real.ops().len() != inline || {
        let off = rb::cigar_off(rec);
        real.ops().enumerate().any(|(i, op)| {
            u32::from_le_bytes(rec[off + 4 * i..off + 4 * i + 4].try_into().expect("4")) != op
        })
    };
    if !long {
        return None;
    }
    let s = rb::find(rec, b"CG")?;
    let e = rb::skip_aux(rec, s)?;
    Some(rec.drain(s - 2..e).collect())
}

/// `bam_aux_drop_other(b, bam_aux_get(b, "RG"))`: keep only the RG tag (or nothing).
fn drop_other(rec: &mut Vec<u8>) {
    let off = rb::aux_off(rec);
    match rb::find(rec, b"RG") {
        Some(s) => {
            let Some(e) = rb::skip_aux(rec, s) else {
                return;
            };
            let tag: Vec<u8> = rec[s - 2..e].to_vec();
            rec.truncate(off);
            rec.extend_from_slice(&tag);
        }
        None => rec.truncate(off),
    }
}

/// Why `bam_fillmd1_core` failed (the message is printed).
pub struct Fail;

/// `bam_fillmd1_core`. `ref_name` is used in messages; `rf` is the whole reference sequence.
pub fn fillmd1_core(
    ref_name: &[u8],
    rec: &mut Vec<u8>,
    rf: &[u8],
    o: &Opts,
    skipped: &mut u32,
    md: &mut Vec<u8>,
) -> Result<(), Fail> {
    let l_qseq = rec.l_seq();
    if l_qseq == 0 {
        if !o.quiet {
            let _ = std::io::stdout().flush();
            eprintln!(
                "[bam_fillmd1] no sequence in alignment record for '{}' at {}:{}, skipped",
                String::from_utf8_lossy(rec.qname()),
                String::from_utf8_lossy(ref_name),
                i64::from(rec.pos()) + 1
            );
        }
        *skipped += 1;
        return Ok(());
    }
    let cg = take_cg(rec);
    let cigar: Vec<u32> = match &cg {
        // The tag bytes: tag(2) 'B' 'I' count(4) ops.
        Some(t) => t[8..]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
            .collect(),
        None => rb::cigar_ops(rec),
    };
    let flag = o.flag;
    let ref_len = rf.len() as i64;
    let seq_off = rb::seq_off(rec);
    let qual_off = seq_off + l_qseq.div_ceil(2);
    let pos = i64::from(rec.pos());
    // `ref[rpos+j]` for an in-range position; a NUL ends the reference like `ref_len`.
    let ref_at = |p: i64| -> u8 { if p < 0 { 0 } else { rf[p as usize] } };

    md.clear();
    let mut matched: i32 = 0;
    let mut nm: i32 = 0;
    let (mut qpos, mut rpos) = (0usize, pos);
    for &c in &cigar {
        let (op, oplen) = (c & 0xf, (c >> 4) as i64);
        match op {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                // htslib stops at the first base past the reference or the sequence, or at a NUL
                // in the reference: work out that bound once, then run the bases unchecked.
                let n = match_run(rf, rpos, oplen, l_qseq - qpos.min(l_qseq));
                let seq = &mut rec[seq_off..qual_off];
                let refs = if n == 0 {
                    &[][..]
                } else {
                    &rf[rpos as usize..][..n]
                };
                let mut j = 0;
                while j < n {
                    let run = matching_run(seq, qpos + j, &refs[j..]);
                    if flag & USE_EQUAL != 0 {
                        set_equal(seq, qpos + j, qpos + j + run);
                    }
                    matched += run as i32;
                    j += run;
                    if j < n {
                        push_num(md, matched);
                        md.push(refs[j].to_ascii_uppercase());
                        matched = 0;
                        nm += 1;
                        j += 1;
                    }
                }
                if (n as i64) < oplen {
                    break;
                }
                rpos += oplen;
                qpos += oplen as usize;
            }
            BAM_CDEL => {
                push_num(md, matched);
                md.push(b'^');
                let mut j = 0;
                while j < oplen {
                    if rpos + j >= ref_len || ref_at(rpos + j) == 0 {
                        break;
                    }
                    md.push(ref_at(rpos + j).to_ascii_uppercase());
                    j += 1;
                }
                matched = 0;
                rpos += j;
                nm = nm.wrapping_add(j as i32);
                if j < oplen {
                    break;
                }
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                qpos += oplen as usize;
                if op == BAM_CINS {
                    nm = nm.wrapping_add(oplen as i32);
                }
            }
            BAM_CREF_SKIP => rpos += oplen,
            _ => {}
        }
    }
    push_num(md, matched);

    // apply max_nm
    if o.max_nm > 0 && nm >= o.max_nm {
        let (mut qpos, mut rpos) = (0usize, pos);
        for &c in &cigar {
            let (op, oplen) = (c & 0xf, (c >> 4) as i64);
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    let mut j = 0;
                    while j < oplen {
                        let z = qpos + j as usize;
                        if rpos + j >= ref_len || z >= l_qseq || ref_at(rpos + j) == 0 {
                            break;
                        }
                        let byte = rec[seq_off + z / 2];
                        let c1 = if z & 1 == 1 { byte & 0xf } else { byte >> 4 };
                        let c2 = SEQ_NT16_TABLE[ref_at(rpos + j) as usize];
                        if (c1 == c2 && c1 != 15 && c2 != 15) || c1 == 0 {
                            rec[seq_off + z / 2] |= if z & 1 == 1 { 0x0f } else { 0xf0 };
                            rec[qual_off + z] = 0;
                        }
                        j += 1;
                    }
                    if j < oplen {
                        break;
                    }
                    rpos += oplen;
                    qpos += oplen as usize;
                }
                BAM_CDEL | BAM_CREF_SKIP => rpos += oplen,
                BAM_CINS | BAM_CSOFT_CLIP => qpos += oplen as usize,
                _ => {}
            }
        }
    }

    let unmapped = rec.flag() & BAM_FUNMAP != 0;
    let aux_fail = || {
        print_error("Corrupt aux data");
        Fail
    };
    // update NM
    if flag & UPDATE_NM != 0 && !unmapped {
        match rb::find(rec, b"NM") {
            None => rb::append(rec, b"NM", b'i', &nm.to_le_bytes()),
            Some(s) => {
                let old = aux2i(&rec[s..]);
                if i64::from(nm) != old {
                    if !o.quiet {
                        let _ = std::io::stdout().flush();
                        eprintln!(
                            "[bam_fillmd1] different NM for read '{}': {} -> {}",
                            String::from_utf8_lossy(rec.qname()),
                            old as i32,
                            nm
                        );
                    }
                    rb::del(rec, s).map_err(|_| aux_fail())?;
                    rb::append(rec, b"NM", b'i', &nm.to_le_bytes());
                }
            }
        }
    }
    // update MD
    if flag & UPDATE_MD != 0 && !unmapped {
        let n = md.len();
        md.push(0);
        let (md, val) = (&md[..n], &md[..]);
        match rb::find(rec, b"MD") {
            None => rb::append(rec, b"MD", b'Z', val),
            Some(s) => {
                let old_z = rec[s] == b'Z';
                let old = &rec[s + 1..];
                let old_str = &old[..old.iter().position(|&b| b == 0).unwrap_or(old.len())];
                let same = old_z && old_str.eq_ignore_ascii_case(md);
                if !same {
                    if !o.quiet {
                        let _ = std::io::stdout().flush();
                        eprintln!(
                            "[bam_fillmd1] different MD for read '{}': '{}' -> '{}'",
                            String::from_utf8_lossy(rec.qname()),
                            if old_z {
                                String::from_utf8_lossy(old_str).into_owned()
                            } else {
                                "?".into()
                            },
                            String::from_utf8_lossy(md)
                        );
                    }
                    rb::del(rec, s).map_err(|_| aux_fail())?;
                    rb::append(rec, b"MD", b'Z', val);
                }
            }
        }
    }
    // drop all tags but RG
    if flag & DROP_TAG != 0 {
        drop_other(rec);
    }
    // reduce the resolution of base quality
    if flag & BIN_QUAL != 0 {
        for q in &mut rec[qual_off..qual_off + l_qseq] {
            if *q >= 3 {
                *q = (*q / 10 * 10).wrapping_add(7);
            }
        }
    }
    if let Some(t) = cg {
        rec.extend_from_slice(&t);
    }
    Ok(())
}

/// `kputw`
fn push_num(md: &mut Vec<u8>, n: i32) {
    let mut buf = [0u8; 11];
    let mut i = buf.len();
    let mut v = n.unsigned_abs();
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    if n < 0 {
        md.push(b'-');
    }
    md.extend_from_slice(&buf[i..]);
}

/// Bases `[a, b)` of the packed sequence become `=` (code 0): whole bytes at once.
fn set_equal(seq: &mut [u8], mut a: usize, b: usize) {
    if a >= b {
        return;
    }
    if a & 1 == 1 {
        seq[a / 2] &= 0xf0;
        a += 1;
    }
    seq[a / 2..b / 2].fill(0);
    if b & 1 == 1 && a < b {
        seq[b / 2] &= 0x0f;
    }
}

/// How many bases from query position `z` match `refs` in `bam_fillmd1_core`'s sense: equal and
/// not N, or `=` in the read.
#[inline]
fn matching_run(seq: &[u8], z: usize, refs: &[u8]) -> usize {
    let one = |j: usize| -> bool {
        let z = z + j;
        let c1 = (seq[z / 2] >> ((!z & 1) << 2)) & 0xf;
        let c2 = SEQ_NT16_TABLE[refs[j] as usize];
        (c1 == c2 && c1 != 15) || c1 == 0
    };
    let n = refs.len();
    let mut j = 0;
    if z & 1 == 1 && n > 0 {
        if !one(0) {
            return 0;
        }
        j = 1;
    }
    // Two bases per sequence byte: a byte equal to the two reference codes, neither N, is two
    // matches; anything else is looked at base by base.
    let pairs = (n - j) / 2;
    let start = (z + j) / 2;
    for (k, (&sb, r)) in seq[start..start + pairs]
        .iter()
        .zip(refs[j..j + 2 * pairs].as_chunks::<2>().0)
        .enumerate()
    {
        let e = (SEQ_NT16_TABLE[r[0] as usize] << 4) | SEQ_NT16_TABLE[r[1] as usize];
        if sb == e && e & 0x0f != 0x0f && e < 0xf0 {
            continue;
        }
        let at = j + 2 * k;
        if !one(at) {
            return at;
        }
        if !one(at + 1) {
            return at + 1;
        }
    }
    j += 2 * pairs;
    if j < n && !one(j) {
        return j;
    }
    n
}

/// How many bases of an M/=/X operation of `oplen` at reference `rpos` htslib compares: it stops
/// at the end of the reference, after `left` more query bases, or at a NUL in the reference.
fn match_run(rf: &[u8], rpos: i64, oplen: i64, left: usize) -> usize {
    if rpos < 0 || rpos >= rf.len() as i64 || oplen <= 0 {
        return 0;
    }
    let n = (oplen as u64)
        .min((rf.len() as i64 - rpos) as u64)
        .min(left as u64) as usize;
    let s = &rf[rpos as usize..][..n];
    s.iter().position(|&b| b == 0).unwrap_or(n)
}

/// `bam_aux2i` on a value (type byte first); 0 for non-integer types.
fn aux2i(v: &[u8]) -> i64 {
    samx_core::sort::record::aux2i(v)
}

/// `get_ref`'s cache: the current reference in streaming mode, every loaded one once the input
/// goes back to an earlier reference.
struct RefCache {
    caching: bool,
    refs: Vec<Option<std::rc::Rc<Vec<u8>>>>,
    last: Option<std::rc::Rc<Vec<u8>>>,
    last_tid: i32,
}

pub fn run(args: &[String]) -> Result<u8> {
    let long: Vec<(&str, bool, u32)> = htsopts::GLOBAL_LONG
        .iter()
        .copied()
        .chain([("no-PG", false, NO_PG)])
        .collect();
    let parsed = htsopts::getopt(args, "EqQreuNhbSC:n:Ad@:", &long);
    let mut flag = UPDATE_NM | UPDATE_MD;
    let (mut is_bam_out, mut is_uncompressed, mut is_realn) = (false, false, false);
    let (mut max_nm, mut cap_q, mut baq_flag) = (0i32, 0i32, 0i32);
    let (mut quiet, mut no_pg) = (false, false);
    let mut ga = Global::default();
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("calmd: {m}");
                return usage();
            }
        };
        if c == NO_PG {
            no_pg = true;
            continue;
        }
        match char::from_u32(c).unwrap_or('\0') {
            'r' => is_realn = true,
            'e' => flag |= USE_EQUAL,
            'd' => flag |= DROP_TAG,
            'q' => flag |= BIN_QUAL,
            'h' => flag |= HASH_QNM,
            'N' => flag &= !(UPDATE_MD | UPDATE_NM),
            'b' => is_bam_out = true,
            'u' => {
                is_uncompressed = true;
                is_bam_out = true;
            }
            'S' => {}
            'n' => max_nm = htsopts::atoi(&optarg),
            'C' => cap_q = htsopts::atoi(&optarg),
            'A' => baq_flag |= 1,
            'E' => baq_flag |= 2,
            'Q' => quiet = true,
            // `--input-fmt` is disabled for calmd: getopt_long returns '?'.
            '?' => return usage(),
            _ => {
                if !ga.apply(c, &optarg) {
                    let _ = std::io::stdout().flush();
                    // `%c` of an int: the low byte, written as is.
                    let mut m = b"[bam_fillmd] unrecognized option '-".to_vec();
                    m.push(c as u8);
                    m.extend_from_slice(b"'\n\n");
                    let _ = std::io::stderr().write_all(&m);
                    return usage();
                }
            }
        }
    }
    let pos = &parsed.positional;
    if pos.len() < 1 + usize::from(ga.reference.is_none()) {
        return usage();
    }
    let opts = Opts {
        flag,
        max_nm,
        quiet,
    };
    let in_name = &pos[0];
    let letters = if is_bam_out { "b" } else { "" };
    let digit = is_uncompressed.then_some(0);
    let (kind, level) = match ga.out_kind(letters, digit) {
        Ok(k) => k,
        Err(m) => {
            print_error(m);
            return Ok(1);
        }
    };
    let (read_threads, write_threads) = ga.io_threads(kind);
    let sam_text = input_is_sam_text(in_name);
    let (mut input, header) = match ga.open_input(in_name, read_threads) {
        Ok((i, h)) => (i, Some(h)),
        Err(OpenError::Open(e)) => {
            print_error(&format!(
                "Failed to open input file '{in_name}': {}",
                errno_text(&e)
            ));
            return Ok(1);
        }
        Err(OpenError::Header) => {
            let _ = std::io::stdout().flush();
            eprintln!("[bam_fillmd] warning: input SAM does not have header, performing a no-op.");
            // samtools then fails to add the @PG line (or to write the NULL header).
            if no_pg {
                print_error("Failed to write sam header");
            } else {
                print_error("failed to add PG line to header");
            }
            return Ok(1);
        }
    };
    let mut header: Header = header.expect("read");
    if header.parsed().reference_sequences().is_empty() {
        let _ = std::io::stdout().flush();
        eprintln!("[bam_fillmd] warning: input SAM does not have header, performing a no-op.");
    }

    let out: samx_core::io::Output = Box::new(BufWriter::with_capacity(1 << 16, std::io::stdout()));
    let cram = if kind == OutKind::Cram {
        match ga.cram_options(digit) {
            Some(o) => Some(o),
            None => {
                samx_core::hts_log::open_failed("-", samx_core::hts_log::EINVAL, false);
                print_error("Failed to open output: Invalid argument");
                return Ok(1);
            }
        }
    } else {
        None
    };
    let mut w = RecOut::open(out, kind, level, write_threads, cram.as_ref(), "-");
    if !ga.threads_given {
        w.set_pool(false);
    }
    if !no_pg && header.add_pg(&samx_core::pg::command_line()).is_err() {
        print_error("failed to add PG line to header");
        return Ok(1);
    }
    if (!no_pg || sam_text) && htsopts::hd_to_top(&mut header).is_err() {
        return Ok(1);
    }
    if let Err(e) = w.write_header(&header) {
        print_error(&format!("Failed to write sam header: {}", errno_text(&e)));
        return Ok(1);
    }

    let ref_file = pos
        .get(1)
        .cloned()
        .or_else(|| ga.reference.clone())
        .unwrap_or_default();
    let mut fai = match Faidx::load3(
        &ref_file,
        None,
        None,
        samx_core::faidx::index::Format::Fasta,
    ) {
        Ok(f) => f,
        Err(()) => {
            print_error(&format!(
                "Failed to open reference file '{ref_file}': No such file or directory"
            ));
            let _ = w.finish();
            return Ok(1);
        }
    };

    let names = samx_core::raw::ref_names(&header);
    let nref = names.len();
    let mut cache = RefCache {
        caching: false,
        refs: Vec::new(),
        last: None,
        last_tid: -2,
    };
    let mut cur: Option<std::rc::Rc<Vec<u8>>> = None;
    let mut cur_name: Vec<u8> = Vec::new();
    let hdr = header.clone();
    // `-r` runs BAQ on the extra threads (`-@`, or the default ones), over batches of records.
    let baq_workers = if !is_realn || !input.is_bam() {
        0
    } else if ga.nthreads > 0 {
        ga.nthreads as usize
    } else if ga.threads_given {
        0
    } else {
        samx_core::threads::default_extra()
    };
    let mut sink = Sink {
        w: &mut w,
        hdr: &hdr,
        names: &names,
        opts: &opts,
        skipped: 0,
        md: Vec::with_capacity(256),
        cap_q,
        baq_flag,
        is_realn,
        baqs: (0..=baq_workers).map(|_| baq::Baq::default()).collect(),
        batch: Vec::new(),
        spare: Vec::new(),
    };
    let res = input.for_each(&hdr, |rec| -> Result<(), Stop> {
        let tid = rec.tid();
        if tid >= 0 && cache.last_tid != tid {
            // Records read so far use the previous reference: finish them first, so fetch
            // messages and failures come where `bam_fillmd` prints them.
            sink.flush(cur.as_deref().map(Vec::as_slice), &cur_name)?;
            {
                // get_ref
                let name: Option<&[u8]> = names.get(tid as usize).copied();
                cur_name = name.map_or_else(Vec::new, <[u8]>::to_vec);
                let cached = if cache.caching {
                    cache.refs.get(tid as usize).cloned().flatten()
                } else {
                    None
                };
                let got = match cached {
                    Some(r) => Some(r),
                    None => {
                        let fetched = name.and_then(|n| fai.fetch(n).ok()).map(std::rc::Rc::new);
                        if let Some(r) = &fetched {
                            if !cache.caching && cache.last_tid > tid {
                                cache.caching = true;
                                cache.refs = vec![None; nref];
                                if cache.last_tid >= 0 && (cache.last_tid as usize) < nref {
                                    cache.refs[cache.last_tid as usize] = cache.last.take();
                                }
                                cache.last = None;
                            }
                            if cache.caching {
                                if (tid as usize) < nref {
                                    cache.refs[tid as usize] = Some(r.clone());
                                }
                            } else {
                                cache.last = Some(r.clone());
                            }
                        }
                        fetched
                    }
                };
                // htslib's get_ref leaves last_tid alone when the sequence is missing, so the
                // reads that follow on the previous reference are not filled either.
                if got.is_some() {
                    cache.last_tid = tid;
                }
                cur = got;
                if cur.is_none() {
                    let _ = std::io::stdout().flush();
                    eprintln!(
                        "[bam_fillmd] fail to find sequence '{}' in the reference.",
                        if name.is_some() {
                            String::from_utf8_lossy(&cur_name).into_owned()
                        } else {
                            "(unknown)".into()
                        }
                    );
                    if is_realn || cap_q > 10 {
                        return Err(Stop::Fail);
                    }
                }
            }
        }
        let rf = cur.as_deref().map(Vec::as_slice);
        if sink.baqs.len() < 2 {
            return sink.tail(rec, None, rf, &cur_name);
        }
        sink.push(rec);
        if sink.batch.len() >= BAQ_BATCH {
            sink.flush(rf, &cur_name)?;
        }
        Ok(())
    });
    // The last batch, unless processing already stopped (a read error comes after it).
    let res = match res {
        Err(Ok(stop)) => Err(Ok(stop)),
        other => match sink.flush(cur.as_deref().map(Vec::as_slice), &cur_name) {
            Err(stop) => Err(Ok(stop)),
            Ok(()) => other,
        },
    };
    let skipped = sink.skipped;
    drop(sink);
    let mut code = 0u8;
    match res {
        Ok(()) => {}
        Err(Ok(Stop::Fail)) => code = 1,
        Err(Ok(Stop::Write(e))) => {
            print_error(&format!(
                "failed to write to output file: {}",
                errno_text(&e)
            ));
            code = 1;
        }
        Err(Err(ReadError(m))) => {
            let _ = std::io::stdout().flush();
            if !m.is_empty() {
                eprintln!("{m}");
            }
            eprintln!("[bam_fillmd] Error reading input.");
            code = 1;
        }
    }
    if code == 0 && skipped > 0 {
        eprintln!("[calmd] Warning: {skipped} records skipped due to no query sequence");
    }
    if w.finish().is_err() && code == 0 {
        eprintln!("[bam_fillmd] error when closing output file");
        code = 1;
    }
    Ok(code)
}

/// Whether `path` holds SAM text (plain or BGZF): htslib parses those headers into records, so
/// their text is rebuilt with `@HD` first even without an added `@PG`.
fn input_is_sam_text(path: &str) -> bool {
    use std::io::Read;
    if path == "-" {
        return false;
    }
    let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
    let Ok(mut f) = samx_core::io::open_file(path) else {
        return false;
    };
    let mut head = [0u8; 4];
    let n = f.read(&mut head).unwrap_or(0);
    if n >= 4 && &head == b"CRAM" {
        return false;
    }
    if n >= 2 && head[..2] == [0x1f, 0x8b] {
        let Ok(f2) = samx_core::io::open_file(path) else {
            return false;
        };
        let mut r = flate2::read::MultiGzDecoder::new(f2);
        let mut b = [0u8; 4];
        return r.read_exact(&mut b).is_ok() && &b != b"BAM\x01";
    }
    n > 0
}

/// The value (type byte first, to the end of the aux data) of aux tag `tag` in a raw BAM record,
/// as `bam_aux_get` finds it.
fn aux_value<'a>(rec: &'a [u8], tag: &[u8; 2]) -> Option<&'a [u8]> {
    let aux = rec.aux();
    let at = samx_core::sort::record::aux_get(aux, *tag).ok()??;
    aux.get(at..)
}

/// Records `-r` reads before running BAQ on them in parallel.
const BAQ_BATCH: usize = 2048;

enum Stop {
    Fail,
    Write(std::io::Error),
}

/// A record waiting for BAQ: the `realn_check_tag` messages (from the record before BAQ) and,
/// after the batch's BAQ, `sam_prob_realn`'s result.
struct Pending {
    rec: Vec<u8>,
    tags: Vec<(char, String)>,
    r: i32,
}

/// What `bam_fillmd` does to each record once its reference is known, and the output.
struct Sink<'a> {
    w: &'a mut RecOut,
    hdr: &'a Header,
    names: &'a [&'a [u8]],
    opts: &'a Opts,
    skipped: u32,
    md: Vec<u8>,
    cap_q: i32,
    baq_flag: i32,
    is_realn: bool,
    /// One BAQ state per thread; with more than one, records are batched (`push`, `flush`).
    baqs: Vec<baq::Baq>,
    batch: Vec<Pending>,
    spare: Vec<Vec<u8>>,
}

impl Sink<'_> {
    /// Take `rec` into the batch (`rec` gets a spare buffer to read into).
    #[inline(never)]
    fn push(&mut self, rec: &mut Vec<u8>) {
        let mut owned = self.spare.pop().unwrap_or_default();
        std::mem::swap(&mut owned, rec);
        let tags = if owned.tid() >= 0 {
            realn_tag_msgs(&owned, self.baq_flag)
        } else {
            Vec::new()
        };
        self.batch.push(Pending {
            rec: owned,
            tags,
            r: 0,
        });
    }

    /// BAQ for the batch on the worker threads, then the rest of each record in file order,
    /// stopping where `bam_fillmd` would. `rf` is the batch's reference (`name`).
    #[inline(never)]
    fn flush(&mut self, rf: Option<&[u8]>, name: &[u8]) -> Result<(), Stop> {
        if self.batch.is_empty() {
            return Ok(());
        }
        let mut batch = std::mem::take(&mut self.batch);
        let (r0, flag) = (rf.unwrap_or(&[]), self.baq_flag);
        samx_core::threads::chunked(&mut batch, &mut self.baqs, |chunk, baq| {
            for p in chunk {
                if p.rec.tid() >= 0 {
                    p.r = baq.realn(&mut p.rec, r0, flag);
                }
            }
        });
        let mut res = Ok(());
        for p in &mut batch {
            res = self.tail(&mut p.rec, Some((p.r, &p.tags)), rf, name);
            if res.is_err() {
                break;
            }
        }
        if self.spare.len() < BAQ_BATCH {
            self.spare.extend(batch.into_iter().map(|p| p.rec));
        }
        res
    }

    /// `bam_fillmd` after the reference fetch: BAQ (`done` holds its result and tag messages
    /// when it already ran), `-C`, MD/NM, then the output. `rf` is `None` without a reference.
    #[inline(always)]
    fn tail(
        &mut self,
        rec: &mut Vec<u8>,
        done: Option<(i32, &[(char, String)])>,
        rf: Option<&[u8]>,
        name: &[u8],
    ) -> Result<(), Stop> {
        if rec.tid() >= 0 {
            let r: &[u8] = rf.unwrap_or(&[]);
            if self.is_realn {
                let res = match done {
                    Some((res, tags)) => {
                        log_tag_msgs(tags);
                        res
                    }
                    None => {
                        log_tag_msgs(&realn_tag_msgs(rec, self.baq_flag));
                        self.baqs[0].realn(rec, r, self.baq_flag)
                    }
                };
                if res < -3 {
                    print_error("BAQ alignment failed");
                    return Err(Stop::Fail);
                }
            }
            if self.cap_q > 10 {
                let q = self.baqs[0].cap_mapq(rec, r, self.cap_q);
                if i32::from(rec[9]) > q {
                    rec[9] = q as u8;
                }
            }
            if rf.is_some()
                && fillmd1_core(name, rec, r, self.opts, &mut self.skipped, &mut self.md).is_err()
            {
                return Err(Stop::Fail);
            }
        }
        self.w
            .write_record(self.hdr, self.names, rec)
            .map_err(Stop::Write)
    }
}

fn log_tag_msgs(msgs: &[(char, String)]) {
    for (sev, m) in msgs {
        if *sev == 'W' {
            samx_core::hts_log::warning("realn_check_tag", m.clone());
        } else {
            samx_core::hts_log::error("realn_check_tag", m.clone());
        }
    }
}

/// htslib `realn_check_tag` for the BQ (warning) and ZQ (error) tags `sam_prob_realn` inspects:
/// the messages it logs for `rec`, in order.
fn realn_tag_msgs(rec: &[u8], flag: i32) -> Vec<(char, String)> {
    let mut out = Vec::new();
    let l_seq = rec.l_seq();
    if rec.flag() & 4 != 0 || l_seq == 0 {
        return out;
    }
    let qual_at = 32 + rec.l_read_name() + 4 * rec.n_cigar() + l_seq.div_ceil(2);
    if rec.get(qual_at) == Some(&0xff) {
        return out;
    }
    let name = String::from_utf8_lossy(rec.qname()).into_owned();
    let mut check = |v: &[u8], sev: char, ty: &str| {
        if v[0] != b'Z' {
            out.push((
                sev,
                format!("Incorrect {ty} tag type ({}) for read {name}", v[0] as char),
            ));
            return;
        }
        let n = v[1..].iter().position(|&c| c == 0).unwrap_or(v.len() - 1);
        if n != l_seq {
            out.push((sev, format!("Read {name} {ty} tag is wrong length")));
        }
    };
    // BAQ_REDO is bit 2 of the flag.
    if let Some(v) = aux_value(rec, b"BQ")
        && flag & 4 == 0
    {
        check(v, 'W', "BQ");
    }
    if let Some(v) = aux_value(rec, b"ZQ") {
        check(v, 'E', "ZQ");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::{SEQ_NT16_TABLE, match_run, matching_run, push_num, set_equal};

    #[test]
    fn matching_run_matches_per_base() {
        let one = |seq: &[u8], z: usize, r: u8| {
            let c1 = (seq[z / 2] >> ((!z & 1) << 2)) & 0xf;
            let c2 = SEQ_NT16_TABLE[r as usize];
            (c1 == c2 && c1 != 15) || c1 == 0
        };
        // Random packed reads (with =, N and ambiguity codes) against random references.
        let codes = [0u8, 1, 2, 4, 8, 15, 3];
        let bases = b"ACGTNacgtnRX=";
        let mut state = 12345u64;
        let mut rnd = |n: usize| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize % n
        };
        for _ in 0..20000 {
            let len = rnd(12);
            let z = rnd(3);
            let nib: Vec<u8> = (0..z + len).map(|_| codes[rnd(codes.len())]).collect();
            let mut seq = vec![0u8; (z + len).div_ceil(2) + 1];
            for (i, &c) in nib.iter().enumerate() {
                seq[i / 2] |= c << ((!i & 1) << 2);
            }
            let refs: Vec<u8> = (0..len).map(|_| bases[rnd(bases.len())]).collect();
            let want = (0..len)
                .position(|j| !one(&seq, z + j, refs[j]))
                .unwrap_or(len);
            assert_eq!(matching_run(&seq, z, &refs), want, "{nib:?} {refs:?} {z}");
        }
    }

    #[test]
    fn set_equal_matches_per_base() {
        for a in 0..9 {
            for b in a..10 {
                let mut fast = vec![0xffu8; 5];
                let mut slow = fast.clone();
                set_equal(&mut fast, a, b);
                for z in a..b {
                    slow[z / 2] &= if z & 1 == 1 { 0xf0 } else { 0x0f };
                }
                assert_eq!(fast, slow, "{a}..{b}");
            }
        }
    }

    #[test]
    fn numbers_print_like_kputw() {
        let mut v = Vec::new();
        for n in [0, 7, 10, 65535, i32::MAX, -1, i32::MIN] {
            v.clear();
            push_num(&mut v, n);
            assert_eq!(v, n.to_string().as_bytes());
        }
    }

    #[test]
    fn match_run_stops_where_htslib_does() {
        let rf = b"ACGT\0ACGT";
        assert_eq!(match_run(rf, 0, 3, 10), 3);
        assert_eq!(match_run(rf, 0, 9, 10), 4); // NUL
        assert_eq!(match_run(rf, 5, 9, 10), 4); // reference end
        assert_eq!(match_run(rf, 5, 9, 2), 2); // query end
        assert_eq!(match_run(rf, -1, 3, 10), 0);
        assert_eq!(match_run(rf, 9, 3, 10), 0);
        assert_eq!(match_run(rf, 20, 3, 10), 0);
        assert_eq!(match_run(rf, 0, 0, 10), 0);
    }
}
