//! `samx flagstat`: a port of samtools 1.25 `bam_flagstat` (`bam_stat.c`). Records come from
//! `samx_core::stats` (htslib-exact BAM reading; CRAM decodes only flag, MAPQ and mate fields).

pub mod getopt;

use std::io::Write;

use anyhow::Result;
use samx_core::stats::{Core, OpenError, StatReader};

use getopt::{Ev, FLAGSTAT, code};

const BAM_FPAIRED: u16 = 1;
const BAM_FPROPER_PAIR: u16 = 2;
const BAM_FUNMAP: u16 = 4;
const BAM_FMUNMAP: u16 = 8;
const BAM_FREAD1: u16 = 0x40;
const BAM_FREAD2: u16 = 0x80;
const BAM_FSECONDARY: u16 = 0x100;
const BAM_FQCFAIL: u16 = 0x200;
const BAM_FDUP: u16 = 0x400;
const BAM_FSUPPLEMENTARY: u16 = 0x800;

/// The `usage_exit` text (`sam_global_opt_help(fp, "-.---@-.")` plus `-O`).
const USAGE: &str = "\
Usage: samtools flagstat [options] <in.bam>
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (json, tsv)
";

/// `bam_flagstat_t`: index 0 counts QC-passed reads, 1 QC-failed ones.
#[derive(Default)]
struct Stat {
    n_reads: [i64; 2],
    n_mapped: [i64; 2],
    n_pair_all: [i64; 2],
    n_pair_map: [i64; 2],
    n_pair_good: [i64; 2],
    n_sgltn: [i64; 2],
    n_read1: [i64; 2],
    n_read2: [i64; 2],
    n_dup: [i64; 2],
    n_diffchr: [i64; 2],
    n_diffhigh: [i64; 2],
    n_secondary: [i64; 2],
    n_supp: [i64; 2],
    n_primary: [i64; 2],
    n_pmapped: [i64; 2],
    n_pdup: [i64; 2],
}

impl Stat {
    /// `flagstat_loop`
    fn add(&mut self, c: &Core) {
        let f = c.flag;
        let w = usize::from(f & BAM_FQCFAIL != 0);
        self.n_reads[w] += 1;
        if f & BAM_FSECONDARY != 0 {
            self.n_secondary[w] += 1;
        } else if f & BAM_FSUPPLEMENTARY != 0 {
            self.n_supp[w] += 1;
        } else {
            self.n_primary[w] += 1;
            if f & BAM_FPAIRED != 0 {
                self.n_pair_all[w] += 1;
                if f & BAM_FPROPER_PAIR != 0 && f & BAM_FUNMAP == 0 {
                    self.n_pair_good[w] += 1;
                }
                if f & BAM_FREAD1 != 0 {
                    self.n_read1[w] += 1;
                }
                if f & BAM_FREAD2 != 0 {
                    self.n_read2[w] += 1;
                }
                if f & BAM_FMUNMAP != 0 && f & BAM_FUNMAP == 0 {
                    self.n_sgltn[w] += 1;
                }
                if f & BAM_FUNMAP == 0 && f & BAM_FMUNMAP == 0 {
                    self.n_pair_map[w] += 1;
                    if c.mtid != c.tid {
                        self.n_diffchr[w] += 1;
                        if c.mapq >= 5 {
                            self.n_diffhigh[w] += 1;
                        }
                    }
                }
            }
            if f & BAM_FUNMAP == 0 {
                self.n_pmapped[w] += 1;
            }
            if f & BAM_FDUP != 0 {
                self.n_pdup[w] += 1;
            }
        }
        if f & BAM_FUNMAP == 0 {
            self.n_mapped[w] += 1;
        }
        if f & BAM_FDUP != 0 {
            self.n_dup[w] += 1;
        }
    }
}

/// The OS error text without Rust's ` (os error N)` suffix, like `strerror`.
pub(crate) fn errno_text(e: &std::io::Error) -> String {
    let s = e.to_string();
    match s.find(" (os error") {
        Some(p) => s[..p].to_string(),
        None => s,
    }
}

/// `percent`: `%.2f%%` of `(float)n / total * 100.0`, or `N/A`.
fn percent(n: i64, total: i64) -> String {
    if total != 0 {
        format!("{:.2}%", ratio(n, total))
    } else {
        "N/A".into()
    }
}

/// `percent_json`: `%.2f`, or `null`.
fn percent_json(n: i64, total: i64) -> String {
    if total != 0 {
        format!("{:.2}", ratio(n, total))
    } else {
        "null".into()
    }
}

fn ratio(n: i64, total: i64) -> f64 {
    // C: `(float)n / total * 100.0` (float division, then a double multiply).
    f64::from(n as f32 / total as f32) * 100.0
}

fn out_fmt_default(s: &Stat, o: &mut String) {
    use std::fmt::Write as _;
    let [r0, r1] = s.n_reads;
    let _ = write!(
        o,
        "{} + {} in total (QC-passed reads + QC-failed reads)\n\
         {} + {} primary\n\
         {} + {} secondary\n\
         {} + {} supplementary\n\
         {} + {} duplicates\n\
         {} + {} primary duplicates\n\
         {} + {} mapped ({} : {})\n\
         {} + {} primary mapped ({} : {})\n\
         {} + {} paired in sequencing\n\
         {} + {} read1\n\
         {} + {} read2\n\
         {} + {} properly paired ({} : {})\n\
         {} + {} with itself and mate mapped\n\
         {} + {} singletons ({} : {})\n\
         {} + {} with mate mapped to a different chr\n\
         {} + {} with mate mapped to a different chr (mapQ>=5)\n",
        r0,
        r1,
        s.n_primary[0],
        s.n_primary[1],
        s.n_secondary[0],
        s.n_secondary[1],
        s.n_supp[0],
        s.n_supp[1],
        s.n_dup[0],
        s.n_dup[1],
        s.n_pdup[0],
        s.n_pdup[1],
        s.n_mapped[0],
        s.n_mapped[1],
        percent(s.n_mapped[0], r0),
        percent(s.n_mapped[1], r1),
        s.n_pmapped[0],
        s.n_pmapped[1],
        percent(s.n_pmapped[0], s.n_primary[0]),
        percent(s.n_pmapped[1], s.n_primary[1]),
        s.n_pair_all[0],
        s.n_pair_all[1],
        s.n_read1[0],
        s.n_read1[1],
        s.n_read2[0],
        s.n_read2[1],
        s.n_pair_good[0],
        s.n_pair_good[1],
        percent(s.n_pair_good[0], s.n_pair_all[0]),
        percent(s.n_pair_good[1], s.n_pair_all[1]),
        s.n_pair_map[0],
        s.n_pair_map[1],
        s.n_sgltn[0],
        s.n_sgltn[1],
        percent(s.n_sgltn[0], s.n_pair_all[0]),
        percent(s.n_sgltn[1], s.n_pair_all[1]),
        s.n_diffchr[0],
        s.n_diffchr[1],
        s.n_diffhigh[0],
        s.n_diffhigh[1],
    );
}

fn out_fmt_tsv(s: &Stat, o: &mut String) {
    use std::fmt::Write as _;
    let [r0, r1] = s.n_reads;
    let _ = write!(
        o,
        "{}\t{}\ttotal (QC-passed reads + QC-failed reads)\n\
         {}\t{}\tprimary\n\
         {}\t{}\tsecondary\n\
         {}\t{}\tsupplementary\n\
         {}\t{}\tduplicates\n\
         {}\t{}\tprimary duplicates\n\
         {}\t{}\tmapped\n\
         {}\t{}\tmapped %\n\
         {}\t{}\tprimary mapped\n\
         {}\t{}\tprimary mapped %\n\
         {}\t{}\tpaired in sequencing\n\
         {}\t{}\tread1\n\
         {}\t{}\tread2\n\
         {}\t{}\tproperly paired\n\
         {}\t{}\tproperly paired %\n\
         {}\t{}\twith itself and mate mapped\n\
         {}\t{}\tsingletons\n\
         {}\t{}\tsingletons %\n\
         {}\t{}\twith mate mapped to a different chr\n\
         {}\t{}\twith mate mapped to a different chr (mapQ>=5)\n",
        r0,
        r1,
        s.n_primary[0],
        s.n_primary[1],
        s.n_secondary[0],
        s.n_secondary[1],
        s.n_supp[0],
        s.n_supp[1],
        s.n_dup[0],
        s.n_dup[1],
        s.n_pdup[0],
        s.n_pdup[1],
        s.n_mapped[0],
        s.n_mapped[1],
        percent(s.n_mapped[0], r0),
        percent(s.n_mapped[1], r1),
        s.n_pmapped[0],
        s.n_pmapped[1],
        percent(s.n_pmapped[0], s.n_primary[0]),
        percent(s.n_pmapped[1], s.n_primary[1]),
        s.n_pair_all[0],
        s.n_pair_all[1],
        s.n_read1[0],
        s.n_read1[1],
        s.n_read2[0],
        s.n_read2[1],
        s.n_pair_good[0],
        s.n_pair_good[1],
        percent(s.n_pair_good[0], s.n_pair_all[0]),
        percent(s.n_pair_good[1], s.n_pair_all[1]),
        s.n_pair_map[0],
        s.n_pair_map[1],
        s.n_sgltn[0],
        s.n_sgltn[1],
        percent(s.n_sgltn[0], s.n_pair_all[0]),
        percent(s.n_sgltn[1], s.n_pair_all[1]),
        s.n_diffchr[0],
        s.n_diffchr[1],
        s.n_diffhigh[0],
        s.n_diffhigh[1],
    );
}

fn out_fmt_json(s: &Stat, o: &mut String) {
    use std::fmt::Write as _;
    o.push_str("{\n");
    for (w, title, last) in [(0, "QC-passed reads", false), (1, "QC-failed reads", true)] {
        let _ = write!(
            o,
            " \"{title}\": {{ \n\
             \x20 \"total\": {}, \n\
             \x20 \"primary\": {}, \n\
             \x20 \"secondary\": {}, \n\
             \x20 \"supplementary\": {}, \n\
             \x20 \"duplicates\": {}, \n\
             \x20 \"primary duplicates\": {}, \n\
             \x20 \"mapped\": {}, \n\
             \x20 \"mapped %\": {}, \n\
             \x20 \"primary mapped\": {}, \n\
             \x20 \"primary mapped %\": {}, \n\
             \x20 \"paired in sequencing\": {}, \n\
             \x20 \"read1\": {}, \n\
             \x20 \"read2\": {}, \n\
             \x20 \"properly paired\": {}, \n\
             \x20 \"properly paired %\": {}, \n\
             \x20 \"with itself and mate mapped\": {}, \n\
             \x20 \"singletons\": {}, \n\
             \x20 \"singletons %\": {}, \n\
             \x20 \"with mate mapped to a different chr\": {}, \n\
             \x20 \"with mate mapped to a different chr (mapQ >= 5)\": {} \n\
             \x20}}{}\n",
            s.n_reads[w],
            s.n_primary[w],
            s.n_secondary[w],
            s.n_supp[w],
            s.n_dup[w],
            s.n_pdup[w],
            s.n_mapped[w],
            percent_json(s.n_mapped[w], s.n_reads[w]),
            s.n_pmapped[w],
            percent_json(s.n_pmapped[w], s.n_primary[w]),
            s.n_pair_all[w],
            s.n_read1[w],
            s.n_read2[w],
            s.n_pair_good[w],
            percent_json(s.n_pair_good[w], s.n_pair_all[w]),
            s.n_pair_map[w],
            s.n_sgltn[w],
            percent_json(s.n_sgltn[w], s.n_pair_all[w]),
            s.n_diffchr[w],
            s.n_diffhigh[w],
            if last { "" } else { "," },
        );
    }
    o.push_str("}\n");
}

fn usage_err() -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}");
    Ok(1)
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

/// `filter=EXPR` makes htslib skip non-matching records while reading; samx doesn't apply it yet
/// (`samx view` ignores it too), so the statistics commands refuse it rather than count wrongly.
pub(crate) fn is_filter_option(arg: &str) -> bool {
    arg.split_once('=')
        .map_or(arg, |(n, _)| n)
        .eq_ignore_ascii_case("filter")
}

/// htslib `hts_opt_add` validation of one `--input-fmt-option` (the values only matter to the
/// formats samx reads when they are valid; none changes what these commands print).
pub(crate) fn valid_fmt_option(arg: &str) -> bool {
    let (name, val) = match arg.split_once('=') {
        Some((n, v)) => (n, v),
        None => (arg, "1"),
    };
    let lname = name.to_ascii_lowercase();
    let int_range = |lo: i64, hi: i64| -> bool {
        let t = val.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
        let d = t.strip_prefix(['+', '-']).unwrap_or(t);
        if d.is_empty() || !d.bytes().all(|b| b.is_ascii_digit()) {
            return false;
        }
        t.parse::<i64>().is_ok_and(|v| v >= lo && v <= hi)
    };
    match lname.as_str() {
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
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt::parse(args, &FLAGSTAT);
    let mut out_fmt = "default".to_string();
    let mut threads: Option<i32> = None;
    for ev in parsed.events {
        match ev {
            Ev::Opt(c, Some(v)) if c == 'O' as u32 => out_fmt = v,
            Ev::Opt(code::INPUT_FMT_OPTION, Some(v)) => {
                if !valid_fmt_option(&v) {
                    return usage_err();
                }
                if is_filter_option(&v) {
                    eprintln!(
                        "samtools flagstat: --input-fmt-option filter is not implemented yet"
                    );
                    return Ok(1);
                }
            }
            Ev::Opt(c, Some(v)) if c == '@' as u32 => match parse_int_value(&v) {
                Some(n) => threads = Some(n),
                None => {
                    eprintln!("Invalid threads value.");
                    return usage_err();
                }
            },
            Ev::Opt(code::WRITE_INDEX, _) => {}
            Ev::Opt(code::VERBOSITY, Some(v)) => {
                if parse_int_value(&v).is_none() {
                    eprintln!("Invalid verbosity value.");
                    return usage_err();
                }
            }
            _ => return usage_err(),
        }
    }

    let files = parsed.positional;
    if files.len() != 1 {
        if files.is_empty() {
            print!("{USAGE}");
            return Ok(0);
        }
        return usage_err();
    }
    let input = &files[0];
    let mut reader = match StatReader::open(
        input,
        threads.map_or_else(samx_core::threads::default_extra, |n| n.max(0) as usize),
        true,
    ) {
        Ok(r) => r,
        Err(OpenError::Open(e)) => {
            let _ = std::io::stdout().flush();
            eprintln!(
                "samtools flagstat: Cannot open input file \"{input}\": {}",
                errno_text(&e)
            );
            return Ok(1);
        }
        Err(OpenError::Header) => {
            let _ = std::io::stdout().flush();
            eprintln!("Failed to read header for \"{input}\"");
            return Ok(1);
        }
    };
    reader.set_hts_thread_pool(threads.is_some_and(|n| n > 0));
    let mut s = Stat::default();
    if reader
        .for_each(|c| {
            s.add(c);
            true
        })
        .is_err()
    {
        eprintln!("samtools flagstat: error reading from \"{input}\"");
        return Ok(1);
    }
    let mut o = String::new();
    match out_fmt.as_str() {
        "json" | "JSON" => out_fmt_json(&s, &mut o),
        "tsv" | "TSV" => out_fmt_tsv(&s, &mut o),
        _ => out_fmt_default(&s, &mut o),
    }
    let mut stdout = std::io::stdout().lock();
    let _ = stdout.write_all(o.as_bytes());
    let _ = stdout.flush();
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn percents() {
        assert_eq!(percent(0, 0), "N/A");
        assert_eq!(percent_json(0, 0), "null");
        assert_eq!(percent(1, 3), "33.33%");
        assert_eq!(percent(2, 3), "66.67%");
        assert_eq!(percent(5, 5), "100.00%");
        // float (not double) division: 1/3 as f32 is 0.33333334
        assert_eq!(percent_json(1, 7), "14.29");
    }

    #[test]
    fn counts() {
        let mut s = Stat::default();
        // paired, both mapped, mate on another chromosome with MAPQ 5
        s.add(&Core {
            tid: 0,
            mtid: 1,
            flag: BAM_FPAIRED | BAM_FREAD1,
            mapq: 5,
        });
        // QC-failed duplicate secondary
        s.add(&Core {
            tid: 0,
            mtid: 0,
            flag: BAM_FQCFAIL | BAM_FDUP | BAM_FSECONDARY,
            mapq: 0,
        });
        assert_eq!(s.n_reads, [1, 1]);
        assert_eq!(s.n_diffchr, [1, 0]);
        assert_eq!(s.n_diffhigh, [1, 0]);
        assert_eq!(s.n_secondary, [0, 1]);
        assert_eq!(s.n_dup, [0, 1]);
        assert_eq!(s.n_pdup, [0, 0]);
    }
}
