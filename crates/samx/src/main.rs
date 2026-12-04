use std::process::ExitCode;

use samx::cmd;

const USAGE: &str = "\
Program: samx (samtools-compatible tools for SAM/BAM/CRAM)
Version: {VERSION}

Usage:   samx <command> [options]

Commands:
  view           SAM<->BAM<->CRAM conversion
  faidx          index/extract FASTA
  index          index alignment
  sort           sort alignment file
  depth          compute the depth
  coverage       alignment depth and percent coverage
";

fn main() -> ExitCode {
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
        "depth" => cmd::depth::run(rest),
        "coverage" => cmd::coverage::run(rest),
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
