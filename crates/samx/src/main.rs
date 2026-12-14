use std::io::{self, Write};
use std::path::Path;
use std::process::ExitCode;

use anyhow::Result;
use samx::cmd;

const USAGE_COMMANDS: &str = "\
Commands:
  view           SAM<->BAM<->CRAM conversion
  faidx          index/extract FASTA
  fqidx          index/extract FASTQ
  dict           create a sequence dictionary file
  index          index alignment
  sort           sort alignment file
  flagstat       simple stats
  idxstats       BAM index stats
  stats          produce stats for plot-bamstats
  depth          compute the depth
  coverage       alignment depth and percent coverage
  merge          merge sorted alignment files
  fixmate        fix mate information
  markdup        mark duplicates
  import         Converts FASTA or FASTQ files to SAM/BAM/CRAM
  reset          Reverts aligner changes in reads
  samples        list the samples in a set of SAM/BAM/CRAM files
  cram-size      list CRAM Content-ID and Data-Series sizes
  checksum       produce order-agnostic checksums of sequence content
  calmd          recalculate MD/NM tags and '=' bases
  reheader       replace BAM header
  addreplacerg   adds or replaces RG tags
  mpileup        multi-way pileup
  bedcov         read depth per BED region
  flags          explain BAM flags
  head           header viewer
  quickcheck     quickly check if SAM/BAM/CRAM file appears intact
  fastq          converts a BAM to a FASTQ
  fasta          converts a BAM to a FASTA
  collate        shuffle and group alignments by name
  cat            concatenate BAMs
  split          splits a file by read group
  consensus      produce a consensus Pileup/FASTA/FASTQ
  reference      generate a reference from aligned data
  depad          convert padded BAM to unpadded BAM
  tview          text alignment viewer
  phase          phase heterozygotes
  targetcut      cut fosmid regions (for fosmid pool only)
  ampliconclip   clip oligos from the end of reads
  ampliconstats  generate amplicon specific stats
";

fn format_usage(as_samtools: bool) -> String {
    let ver = samx_core::VERSION;
    if as_samtools {
        format!(
            "Program: samtools (samx {ver}, samtools 1.25 compatible)\n\
             Version: 1.25\n\n\
             Usage:   samtools <command> [options]\n\n\
             {USAGE_COMMANDS}"
        )
    } else {
        format!(
            "Program: samx (samtools-compatible tools for SAM/BAM/CRAM)\n\
             Version: {ver}\n\n\
             Usage:   samx <command> [options]\n\n\
             {USAGE_COMMANDS}"
        )
    }
}

fn invoked_as_samtools(args: &[String]) -> bool {
    args.first()
        .and_then(|a| Path::new(a).file_stem())
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.eq_ignore_ascii_case("samtools"))
}

/// Restore the OS default `SIGPIPE` disposition so downstream closed pipes terminate cleanly
/// instead of returning `EPIPE` errors and triggering Rust `println!`/`print!` panics.
#[cfg(unix)]
fn reset_sigpipe() {
    const SIGPIPE: i32 = 13;
    const SIG_DFL: usize = 0;
    unsafe extern "C" {
        fn signal(sig: i32, handler: usize) -> usize;
    }
    // SAFETY: restoring the default SIGPIPE handler before any threads or I/O.
    unsafe {
        signal(SIGPIPE, SIG_DFL);
    }
}

#[cfg(not(unix))]
fn reset_sigpipe() {}

/// glibc malloc keeps freed memory (up to 256 MiB) for reuse and serves allocations up to
/// 32 MiB from the heap. With its defaults the multi-megabyte buffers CRAM decoding allocates
/// per block were unmapped and faulted back in each time (a third of the time of `view` on a
/// CRAM with `-@3` was spent in the kernel). Speed only; no output depends on it.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn tune_malloc() {
    const M_TRIM_THRESHOLD: i32 = -1;
    const M_MMAP_THRESHOLD: i32 = -3;
    unsafe extern "C" {
        fn mallopt(param: i32, value: i32) -> i32;
    }
    // SAFETY: `mallopt` only changes allocator parameters; called before any thread starts.
    unsafe {
        mallopt(M_MMAP_THRESHOLD, 32 << 20);
        mallopt(M_TRIM_THRESHOLD, 256 << 20);
    }
}

#[cfg(not(all(target_os = "linux", target_env = "gnu")))]
fn tune_malloc() {}

/// Use mimalloc on static Linux musl builds: musl's default `mallocng` contends heavily across
/// worker threads and glibc's `mallopt` is unavailable, so mimalloc keeps multi-threaded
/// allocation (especially CRAM block buffers) fast.
#[cfg(all(target_os = "linux", target_env = "musl"))]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn dispatch_subcommand(sub: &str, rest: &[String]) -> Option<Result<u8>> {
    let res = match sub {
        "view" => cmd::view::run(rest),
        "faidx" => cmd::faidx::run(rest),
        "index" => cmd::index::run(rest),
        "sort" => cmd::sort::run(rest),
        "flagstat" => cmd::flagstat::run(rest),
        "idxstats" => cmd::idxstats::run(rest),
        "stats" => cmd::stats::run(rest),
        "depth" => cmd::depth::run(rest),
        "coverage" => cmd::coverage::run(rest),
        "merge" => cmd::merge::run(rest),
        "fixmate" => cmd::fixmate::run(rest),
        "markdup" => cmd::markdup::run(rest),
        "fqidx" => cmd::faidx::run_fqidx(rest),
        "dict" => cmd::dict::run(rest),
        "import" => cmd::import::run(rest),
        "reset" => cmd::reset::run(rest),
        "samples" => cmd::samples::run(rest),
        "cram-size" => cmd::cram_size::run(rest),
        "checksum" => cmd::checksum::run(rest),
        "calmd" | "fillmd" => cmd::calmd::run(rest),
        "reheader" => cmd::reheader::run(rest),
        "addreplacerg" => cmd::addreplacerg::run(rest),
        "mpileup" => cmd::mpileup::run(rest),
        "bedcov" => cmd::bedcov::run(rest),
        "flags" | "flag" => cmd::flags::run(rest),
        "head" => cmd::head::run(rest),
        "quickcheck" => cmd::quickcheck::run(rest),
        "fastq" => cmd::fastq::run(rest),
        "fasta" => cmd::fastq::run_fasta(rest),
        "bam2fq" => cmd::fastq::run_bam2fq(rest),
        "collate" => cmd::collate::run(rest),
        "cat" => cmd::cat::run(rest),
        "split" => cmd::split::run(rest),
        "consensus" => cmd::consensus::run(rest),
        "reference" => cmd::reference::run(rest),
        "depad" => cmd::depad::run(rest),
        "tview" => cmd::tview::run(rest),
        "phase" => cmd::phase::run(rest),
        "targetcut" => cmd::targetcut::run(rest),
        "ampliconclip" => cmd::ampliconclip::run(rest),
        "ampliconstats" => cmd::ampliconstats::run(rest),
        _ => return None,
    };
    Some(res)
}

fn main() -> ExitCode {
    reset_sigpipe();
    tune_malloc();
    // std::env::args() panics on arguments that are not valid Unicode; report them instead.
    let Some(args) = std::env::args_os()
        .map(|a| a.into_string().ok())
        .collect::<Option<Vec<String>>>()
    else {
        eprintln!("[main] arguments that are not valid UTF-8 are not supported yet");
        return ExitCode::from(1);
    };
    let as_samtools = invoked_as_samtools(&args);
    let Some(sub) = args.get(1) else {
        eprint!("{}", format_usage(as_samtools));
        return ExitCode::from(1);
    };
    let rest = &args[2..];
    let (err_label, result) = match sub.as_str() {
        "--version" | "version" => {
            if as_samtools {
                let _ = writeln!(
                    io::stdout(),
                    "samtools 1.25\nUsing samx {} (htslib 1.25 compatible)",
                    samx_core::VERSION
                );
            } else {
                let _ = writeln!(io::stdout(), "samx {}", samx_core::VERSION);
            }
            let _ = io::stdout().flush();
            (sub.as_str(), Ok(0))
        }
        "--version-only" => {
            if as_samtools {
                let _ = writeln!(io::stdout(), "1.25+htslib-1.25");
            } else {
                let _ = writeln!(io::stdout(), "{}", samx_core::VERSION);
            }
            let _ = io::stdout().flush();
            (sub.as_str(), Ok(0))
        }
        "help" if !rest.is_empty() => {
            let target = rest[0].as_str();
            let help_args = [String::from("--help")];
            let res = match dispatch_subcommand(target, &help_args) {
                Some(r) => r,
                None => {
                    eprintln!("[main] unrecognized command '{target}'");
                    Ok(1)
                }
            };
            (target, res)
        }
        "help" | "--help" | "-h" => {
            let _ = write!(io::stdout(), "{}", format_usage(as_samtools));
            let _ = io::stdout().flush();
            (sub.as_str(), Ok(0))
        }
        other => {
            let res = match dispatch_subcommand(other, rest) {
                Some(r) => r,
                None => {
                    eprintln!("[main] unrecognized command '{other}'");
                    Ok(1)
                }
            };
            (other, res)
        }
    };
    match result {
        Ok(code) => ExitCode::from(code),
        Err(e) => {
            if e.chain().any(|c| {
                c.downcast_ref::<io::Error>()
                    .is_some_and(|ioe| ioe.kind() == io::ErrorKind::BrokenPipe)
            }) {
                ExitCode::SUCCESS
            } else {
                eprintln!("[{err_label}] {e:#}");
                ExitCode::from(1)
            }
        }
    }
}
