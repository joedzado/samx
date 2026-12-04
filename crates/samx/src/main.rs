use std::process::ExitCode;

use samx::cmd;

const USAGE: &str = "\
Program: samx (samtools-compatible tools for SAM/BAM/CRAM)
Version: {VERSION}

Usage:   samx <command> [options]

Commands:
  view           SAM<->BAM<->CRAM conversion
  faidx          index/extract FASTA
";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let Some(sub) = args.get(1) else {
        eprint!("{}", USAGE.replace("{VERSION}", samx_core::VERSION));
        return ExitCode::from(1);
    };
    let rest = &args[2..];
    let result = match sub.as_str() {
        "view" => cmd::view::run(rest),
        "faidx" => cmd::faidx::run(rest),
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
