//! `samtools dict`: a sequence dictionary (`@HD` + one `@SQ` per sequence with its length and
//! MD5) from a FASTA or FASTQ file, plain or gzip-compressed (`dict.c`).

use std::io::{self, BufRead, BufReader, IsTerminal, Read, Write};

use anyhow::Result;
use md5::{Digest, Md5};

use super::htsopts::{self, Ev};

mod kseq;
use kseq::Kseq;

const USAGE: &str = "
About:   Create a sequence dictionary file from a fasta file
Usage:   samtools dict [options] <file.fa|file.fa.gz>

Options: -a, --assembly STR    assembly
         -A, --alias, --alternative-name
                               add AN tag by adding/removing 'chr'
         -H, --no-header       do not print @HD line
         -l, --alt FILE        add AH:* tag to alternate locus sequences
         -o, --output FILE     file to write out dict file [stdout]
         -s, --species STR     species
         -u, --uri STR         URI [file:///abs/path/to/file.fa]

";

const LONG: &[(&str, bool, u32)] = &[
    ("help", false, 'h' as u32),
    ("no-header", false, 'H' as u32),
    ("alias", false, 'A' as u32),
    ("alt", true, 'l' as u32),
    ("alternative-name", false, 'A' as u32),
    ("assembly", true, 'a' as u32),
    ("species", true, 's' as u32),
    ("uri", true, 'u' as u32),
    ("output", true, 'o' as u32),
];

#[derive(Default)]
struct Args {
    output: Option<String>,
    alt: Option<String>,
    assembly: Option<String>,
    species: Option<String>,
    uri: Option<String>,
    alias: bool,
    no_header: bool,
}

fn usage() -> u8 {
    let _ = io::stdout().flush();
    eprint!("{USAGE}");
    1
}

fn print_error(msg: impl std::fmt::Display) {
    let _ = io::stdout().flush();
    eprintln!("samtools dict: {msg}");
}

/// C `strerror` text for an I/O error.
fn errno(e: &io::Error) -> String {
    samx_core::hts_log::errno_text(e)
}

pub fn run(argv: &[String]) -> Result<u8> {
    let parsed = htsopts::getopt(argv, "?AhHa:l:s:u:o:", LONG);
    let mut a = Args::default();
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("dict: {m}");
                return Ok(usage());
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'A' => a.alias = true,
            'a' => a.assembly = Some(v),
            'l' => a.alt = Some(v),
            's' => a.species = Some(v),
            'u' => a.uri = Some(v),
            'o' => a.output = Some(v),
            'H' => a.no_header = true,
            _ => return Ok(usage()),
        }
    }
    let fname = match parsed.positional.first() {
        Some(f) => f.clone(),
        None if !io::stdin().is_terminal() => "-".to_string(),
        None => return Ok(usage()),
    };
    let alt = match &a.alt {
        Some(f) => match read_alt_file(f) {
            Ok(set) => Some(set),
            Err(e) => {
                samx_core::hts_log::open_failed_io(f, &e);
                print_error(format!("Cannot open {f}: {}", errno(&e)));
                return Ok(1);
            }
        },
        None => None,
    };
    Ok(write_dict(&fname, &a, alt.as_ref()))
}

/// `read_alt_file`: the first tab-separated field of every non-empty line not starting with `@`.
fn read_alt_file(path: &str) -> io::Result<std::collections::HashSet<Vec<u8>>> {
    let mut set = std::collections::HashSet::new();
    let (mut r, gz) = open_maybe_gz(path)?;
    let mut line = Vec::new();
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        // hts_getline: the newline goes, then a `\r` before it (`\r` stays on an unterminated
        // last line of plain text, but compressed input drops it there too).
        if line.last() == Some(&b'\n') {
            line.pop();
            if line.last() == Some(&b'\r') {
                line.pop();
            }
        } else if gz && line.last() == Some(&b'\r') {
            line.pop();
        }
        if line.is_empty() || line[0] == b'@' {
            continue;
        }
        let end = line.iter().position(|&b| b == b'\t').unwrap_or(line.len());
        // A C string: the name stops at a NUL.
        let name = &line[..end];
        let name = &name[..name.iter().position(|&b| b == 0).unwrap_or(name.len())];
        set.insert(name.to_vec());
    }
    Ok(set)
}

/// A file or stdin (`-`), decompressing gzip like zlib's `gzread` (plain data passes through);
/// `true` when it was compressed.
fn open_maybe_gz(path: &str) -> io::Result<(Box<dyn BufRead>, bool)> {
    let raw: Box<dyn Read> = if path == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(samx_core::io::open_file(path)?)
    };
    let mut br = BufReader::with_capacity(1 << 16, raw);
    let head = br.fill_buf()?;
    if head.starts_with(&[0x1f, 0x8b]) {
        Ok((
            Box::new(BufReader::with_capacity(
                1 << 16,
                flate2::bufread::MultiGzDecoder::new(br),
            )),
            true,
        ))
    } else {
        Ok((Box::new(br), false))
    }
}

fn hex(d: &[u8]) -> String {
    d.iter().map(|b| format!("{b:02x}")).collect()
}

fn write_dict(fname: &str, a: &Args, alt: Option<&std::collections::HashSet<Vec<u8>>>) -> u8 {
    let input = match open_maybe_gz(fname) {
        Ok((r, _)) => r,
        Err(e) => {
            print_error(format!("Cannot open {fname}: {}", errno(&e)));
            return 1;
        }
    };
    let mut out: Box<dyn Write> = match &a.output {
        Some(o) => match samx_core::io::create_file(o) {
            Ok(f) => Box::new(io::BufWriter::with_capacity(1 << 16, f)),
            Err(e) => {
                print_error(format!("Cannot open {o} for writing: {}", errno(&e)));
                return 1;
            }
        },
        None => Box::new(io::BufWriter::with_capacity(1 << 16, io::stdout().lock())),
    };
    let ur = match &a.uri {
        Some(u) => Some(u.clone()),
        None if fname != "-" => std::fs::canonicalize(fname)
            .ok()
            .map(|p| format!("file://{}", plain_path(&p.display().to_string()))),
        None => None,
    };
    let mut seq = Kseq::new(input);
    let mut line = Vec::with_capacity(256);
    let mut res: io::Result<()> = (|| {
        if !a.no_header {
            out.write_all(b"@HD\tVN:1.0\tSO:unsorted\n")?;
        }
        Ok(())
    })();
    let mut filtered = Vec::new();
    while res.is_ok() {
        match seq.read() {
            Ok(Some(_)) => {}
            Ok(None) => break,
            // kseq_read < 0 (truncated quality or read error) ends the loop silently.
            Err(_) => break,
        }
        filtered.clear();
        filtered.extend(
            seq.seq
                .iter()
                .filter(|&&b| (b'!'..=b'~').contains(&b))
                .map(u8::to_ascii_uppercase),
        );
        let digest = Md5::digest(&filtered);
        let name = &seq.name[..seq
            .name
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(seq.name.len())];
        line.clear();
        line.extend_from_slice(b"@SQ\tSN:");
        line.extend_from_slice(name);
        line.extend_from_slice(
            format!("\tLN:{}\tM5:{}", filtered.len() as i32, hex(&digest)).as_bytes(),
        );
        if alt.is_some_and(|s| s.contains(name)) {
            line.extend_from_slice(b"\tAH:*");
        }
        if a.alias {
            let short = match name.strip_prefix(b"chr") {
                Some(rest) => {
                    line.extend_from_slice(b"\tAN:");
                    line.extend_from_slice(rest);
                    rest
                }
                None => {
                    line.extend_from_slice(b"\tAN:chr");
                    line.extend_from_slice(name);
                    name
                }
            };
            if short == b"M" {
                line.extend_from_slice(b",chrMT,MT");
            } else if short == b"MT" {
                line.extend_from_slice(b",chrM,M");
            }
        }
        if let Some(u) = &ur {
            line.extend_from_slice(b"\tUR:");
            line.extend_from_slice(u.as_bytes());
        }
        if let Some(s) = &a.assembly {
            line.extend_from_slice(b"\tAS:");
            line.extend_from_slice(s.as_bytes());
        }
        if let Some(s) = &a.species {
            line.extend_from_slice(b"\tSP:");
            line.extend_from_slice(s.as_bytes());
        }
        line.push(b'\n');
        res = out.write_all(&line);
    }
    if let Err(e) = res.and_then(|()| out.flush()) {
        let shown = a.output.as_deref().unwrap_or("stdout");
        print_error(format!("Error writing to \"{shown}\": {}", errno(&e)));
        return 1;
    }
    0
}

/// `realpath`'s form of a canonical path: Windows' `canonicalize` gives extended-length paths
/// (`\\?\C:\…`, `\\?\UNC\server\…`), which C's `_fullpath` does not.
fn plain_path(p: &str) -> String {
    if let Some(unc) = p.strip_prefix(r"\\?\UNC\") {
        format!(r"\\{unc}")
    } else {
        p.strip_prefix(r"\\?\").unwrap_or(p).to_string()
    }
}
