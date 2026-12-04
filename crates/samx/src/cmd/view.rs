//! `samx view` — scaffold version: SAM/BAM/CRAM in, SAM out, -h/-H/-c/--no-PG/-o.
//! The full option set is tracked in docs/spec/view.md.

use anyhow::Result;
use clap::Parser;
use std::io::Write;

#[derive(Parser, Debug)]
#[command(
    name = "samx view",
    disable_help_flag = true,
    disable_version_flag = true
)]
struct Args {
    /// Include header in SAM output
    #[arg(short = 'h', long = "with-header")]
    with_header: bool,
    /// Print SAM header only (no alignments)
    #[arg(short = 'H', long = "header-only")]
    header_only: bool,
    /// Print only the count of matching records
    #[arg(short = 'c', long = "count")]
    count: bool,
    /// Do not add a @PG line to the header
    #[arg(long = "no-PG")]
    no_pg: bool,
    /// Reference FASTA (CRAM input)
    #[arg(short = 'T', long = "reference")]
    reference: Option<std::path::PathBuf>,
    /// Output file
    #[arg(short = 'o', long = "output", default_value = "-")]
    output: String,
    #[arg(long = "help", action = clap::ArgAction::Help)]
    help: Option<bool>,
    /// Input file followed by optional regions
    #[arg(default_value = "-")]
    input: String,
}

pub fn run(argv: &[String]) -> Result<u8> {
    let args =
        Args::try_parse_from(std::iter::once("view".to_string()).chain(argv.iter().cloned()))?;
    let mut reader = samx_core::io::AlignmentReader::open(
        &args.input,
        &samx_core::io::ReaderOptions {
            reference: args.reference.clone(),
        },
    )?;
    let mut header = reader.read_header()?;
    if !args.no_pg {
        samx_core::pg::add_pg(&mut header, &samx_core::pg::command_line());
    }
    let out = samx_core::io::open_output(&args.output)?;

    if args.count {
        let mut n: u64 = 0;
        reader.for_each_record(&header, |_| {
            n += 1;
            Ok(true)
        })?;
        let mut out = out;
        writeln!(out, "{n}")?;
        out.flush()?;
        return Ok(0);
    }

    let mut writer = noodles::sam::io::Writer::new(out);
    if args.with_header || args.header_only {
        writer.write_header(&header)?;
    }
    if !args.header_only {
        use noodles::sam::alignment::io::Write as _;
        reader.for_each_record(&header, |record| {
            writer.write_alignment_record(&header, record)?;
            Ok(true)
        })?;
    }
    writer.get_mut().flush()?;
    Ok(0)
}
