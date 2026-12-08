//! `samx idxstats`: a port of samtools 1.25 `bam_idxstats` (`bam_index.c`). BAM with a loadable
//! BAI/CSI prints the counts stored in the index; everything else (and an index that fails to
//! load) counts the records (`slow_idxstats`).

use std::io::Write;

use anyhow::Result;
use samx_core::io::Format;
use samx_core::region::find_index;
use samx_core::stats::{OpenError, StatReader, load_index};

use super::flagstat::getopt::{self, Ev, IDXSTATS, code};
use super::flagstat::{errno_text, is_filter_option, parse_int_value};

const USAGE: &str = "\
Usage: samtools idxstats [options] <in.bam>
  -X           Include customized index file
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -@, --threads INT
               Number of additional threads to use [0]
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
    eprintln!("samtools idxstats: {msg}");
}

/// The index file to try for a BAM: the `-X` file, the part after `##idx##`, else htslib's
/// local lookup (`X.csi`, `X-without-ext.csi`, `X.bai`, `X-without-ext.bai`).
fn index_path(input: &str, explicit: Option<&str>) -> Option<String> {
    if let Some(i) = explicit {
        return Some(i.to_string());
    }
    if let Some((_, i)) = input.split_once("##idx##") {
        return Some(i.to_string());
    }
    find_index(input, ".bai").map(|p| p.to_string_lossy().into_owned())
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt::parse(args, &IDXSTATS);
    let mut has_index_file = false;
    let mut threads: Option<i32> = None;
    let mut in_opts = Vec::new();
    for ev in parsed.events {
        match ev {
            Ev::Opt(c, None) if c == 'X' as u32 => has_index_file = true,
            Ev::Opt(code::INPUT_FMT_OPTION, Some(v)) => {
                if !super::htsopts::add_fmt_option(&mut in_opts, &v) {
                    return usage_err();
                }
                if is_filter_option(&v) {
                    error("--input-fmt-option filter is not implemented yet");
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
    let n_names = if has_index_file { 2 } else { 1 };
    if files.len() != n_names {
        if files.is_empty() {
            print!("{USAGE}");
            return Ok(0);
        }
        return usage_err();
    }
    let input = &files[0];
    let explicit_index = if has_index_file {
        Some(files[1].as_str())
    } else {
        None
    };

    let mut reader = match StatReader::open(
        input,
        threads.map_or_else(samx_core::threads::default_extra, |n| n.max(0) as usize),
        true,
        super::htsopts::input_reference(&in_opts),
    ) {
        Ok(r) => r,
        Err(OpenError::Open(e)) => {
            error(format!("failed to open \"{input}\": {}", errno_text(&e)));
            return Ok(1);
        }
        Err(OpenError::Header) => {
            error(format!("failed to read header for \"{input}\""));
            return Ok(1);
        }
    };
    reader.set_hts_thread_pool(threads.is_some_and(|n| n > 0));
    let targets = reader.targets().to_vec();
    let mut out = Vec::new();

    if reader.format() == Format::Bam {
        let stats = index_path(input, explicit_index).and_then(|p| load_index(&p));
        match stats {
            Some(stats) => {
                for (i, (name, len)) in targets.iter().enumerate() {
                    out.extend_from_slice(name);
                    let (u, v) = stats.get(i);
                    out.extend_from_slice(format!("\t{len}\t{u}\t{v}\n").as_bytes());
                }
                out.extend_from_slice(format!("*\t0\t0\t{}\n", stats.n_no_coor()).as_bytes());
                let mut stdout = std::io::stdout().lock();
                let _ = stdout.write_all(&out);
                let _ = stdout.flush();
                return Ok(0);
            }
            None => error(format!(
                "fail to load index for \"{input}\", reverting to slow method"
            )),
        }
    }

    // slow_idxstats: count the records; counts[0] is the unplaced (tid -1) entry.
    let nref = targets.len();
    let mut counts = vec![[0u64; 2]; nref + 1];
    let mut last_tid: i32 = -2;
    let mut failure: Option<Option<&str>> = None;
    let r = reader.for_each(|c| {
        if c.tid >= nref as i32 || c.tid < -1 {
            failure = Some(None);
            return false;
        }
        let slot = (c.tid + 1) as usize;
        if c.tid != last_tid {
            if last_tid >= -1 && counts[slot][0] + counts[slot][1] != 0 {
                failure = Some(Some("file is not position sorted"));
                return false;
            }
            last_tid = c.tid;
        }
        counts[slot][usize::from(c.flag & 4 != 0)] += 1;
        true
    });
    if r.is_err() || failure.is_some() {
        if let Some(Some(msg)) = failure {
            error(msg);
        }
        error(format!("failed to process \"{input}\""));
        return Ok(1);
    }
    for (i, (name, len)) in targets.iter().enumerate() {
        out.extend_from_slice(name);
        out.extend_from_slice(
            format!("\t{len}\t{}\t{}\n", counts[i + 1][0], counts[i + 1][1]).as_bytes(),
        );
    }
    out.extend_from_slice(format!("*\t0\t{}\t{}\n", counts[0][0], counts[0][1]).as_bytes());
    let mut stdout = std::io::stdout().lock();
    let _ = stdout.write_all(&out);
    let _ = stdout.flush();
    Ok(0)
}
