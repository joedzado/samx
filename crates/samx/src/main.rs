use std::process::ExitCode;

use samx::cmd;

const USAGE: &str = "\
Program: samx (samtools-compatible tools for SAM/BAM/CRAM)
Version: {VERSION}

Usage:   samx <command> [options]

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

fn main() -> ExitCode {
    tune_malloc();
    // std::env::args() panics on arguments that are not valid Unicode; report them instead.
    let Some(args) = std::env::args_os()
        .map(|a| a.into_string().ok())
        .collect::<Option<Vec<String>>>()
    else {
        eprintln!("[main] arguments that are not valid UTF-8 are not supported yet");
        return ExitCode::from(1);
    };
    let Some(sub) = args.get(1) else {
        eprint!("{}", USAGE.replace("{VERSION}", samx_core::VERSION));
        return ExitCode::from(1);
    };
    let rest = &args[2..];
    let result = match sub.as_str() {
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
        "--version" | "version" => {
            println!("samx {}", samx_core::VERSION);
            Ok(0)
        }
        "help" | "--help" | "-h" => {
            print!("{}", USAGE.replace("{VERSION}", samx_core::VERSION));
            Ok(0)
        }
        other => {
            eprintln!("[main] unrecognized command '{other}'");
            Ok(1)
        }
    };
    match result {
        Ok(code) => ExitCode::from(code),
        Err(e) => {
            eprintln!("[{sub}] {e:#}");
            ExitCode::from(1)
        }
    }
}
