//! `samx quickcheck`: a port of samtools 1.25 `main_quickcheck` (`bam_quickcheck.c`).
//!
//! For each file: can htslib open it ([`detect`] is `hts_detect_format2`), is it sequence data,
//! does its header read (and name any references, unless `-u`), does it end with an EOF marker
//! (BGZF and CRAM only), and does it close cleanly (a BGZF read error while reading the header
//! makes `bgzf_close` fail). The exit status is the bitwise OR of every file's failures.

pub(crate) mod detect;
pub(crate) mod samhdr;
pub(crate) mod stream;

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom, Write};

use anyhow::Result;
use samx_core::io::{AlignmentReader, ReaderOptions};

use crate::cmd::htsopts::{Ev, getopt};
use detect::{Category, Compression, Exact, Format};
use stream::{Bgzf, Src};

const QC_FAIL_OPEN: u8 = 2;
const QC_NOT_SEQUENCE: u8 = 4;
const QC_BAD_HEADER: u8 = 8;
const QC_NO_EOF_BLOCK: u8 = 16;
const QC_FAIL_CLOSE: u8 = 32;

const USAGE: &str = "\
Usage: samtools quickcheck [options] <input> [...]
Options:
  -v              verbose output (repeat for more verbosity)
  -q              suppress warning messages
  -u              unmapped input (do not require targets in header)

Notes:

1. By default quickcheck will emit a warning message if and only if a file
   fails the checks, in which case the exit status is non-zero.  Under normal
   behaviour with valid data it will be silent and has a zero exit status.
   The warning messages are purely for manual inspection and should not be\x20
   parsed by scripts.

2. In order to use this command programmatically, you should check its exit
   status.  One way to use quickcheck might be as a check that all BAM files in
   a directory are okay:

\tsamtools quickcheck *.bam && echo 'all ok' \\
\t   || echo 'fail!'

   The first level of verbosity lists only files that fail to stdout.
   To obtain a parsable list of files that have failed, use this option:

\tsamtools quickcheck -qv *.bam > bad_bams.fofn \\
\t   && echo 'all ok' \\
\t   || echo 'some files failed check, see bad_bams.fofn'
";

/// The standard input as a `File` (a duplicate of fd 0), so it can be sought when it is a
/// regular file, as htslib's `hopen("-")` can.
pub(crate) fn stdin_file() -> io::Result<File> {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        Ok(File::from(io::stdin().as_fd().try_clone_to_owned()?))
    }
    #[cfg(windows)]
    {
        use std::os::windows::io::AsHandle;
        Ok(File::from(io::stdin().as_handle().try_clone_to_owned()?))
    }
}

/// `hopen(fn, "r")` (the `##idx##` part of a name is dropped first, as `hts_open` does).
pub(crate) fn hopen(name: &str) -> io::Result<File> {
    let path = name.split_once("##idx##").map_or(name, |(p, _)| p);
    if path == "-" {
        stdin_file()
    } else {
        File::open(path)
    }
}

/// `bgzf_check_EOF`: 1 = EOF marker present, 0 = absent, 2 = not seekable, -1 = error.
fn bgzf_check_eof(f: &mut File) -> i32 {
    match f.seek(SeekFrom::End(-28)) {
        Ok(_) => {}
        Err(e) if e.kind() == io::ErrorKind::NotSeekable => return 2,
        // A file shorter than 28 bytes (EINVAL) has no EOF block.
        Err(e) if e.kind() == io::ErrorKind::InvalidInput => return 0,
        Err(_) => return -1,
    }
    let mut buf = [0u8; 28];
    if stream_read_full(f, &mut buf) != Some(28) {
        return -1;
    }
    i32::from(&buf == samx_eof_block())
}

fn samx_eof_block() -> &'static [u8; 28] {
    b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
}

fn stream_read_full(f: &mut File, buf: &mut [u8]) -> Option<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(_) => return None,
        }
    }
    Some(n)
}

/// `cram_check_EOF`: as [`bgzf_check_eof`], 3 for CRAM before 2.1 (no EOF container).
fn cram_check_eof(f: &mut File, major: i32, minor: i32) -> i32 {
    const T21: [u8; 30] = [
        0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
    ];
    const T3: [u8; 38] = [
        0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00,
        0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
    ];
    let template: &[u8] = if major < 2 || (major == 2 && minor == 0) {
        return 3;
    } else if major == 2 && minor == 1 {
        &T21
    } else {
        &T3
    };
    match f.seek(SeekFrom::End(-(template.len() as i64))) {
        Ok(_) => {}
        Err(e) if e.kind() == io::ErrorKind::NotSeekable => return 2,
        Err(_) => return -1,
    }
    let mut buf = vec![0u8; template.len()];
    if stream_read_full(f, &mut buf) != Some(template.len()) {
        return -1;
    }
    buf[8] &= 0x0f;
    i32::from(buf == template)
}

/// An open input as `hts_open` leaves it: the detected format and the reader positioned at the
/// start (for CRAM, after the header `cram_dopen` read: its reference count).
pub(crate) enum Opened {
    Cram {
        nref: usize,
        header: Box<samx_core::header::Header>,
        reader: Box<AlignmentReader>,
    },
    Other(Src<File>),
}

/// `hts_open(fn, "r")`: `None` when htslib cannot open the file.
pub(crate) fn hts_open(name: &str, file: File, ropts: &ReaderOptions) -> Option<(Format, Opened)> {
    let mut src = Src::new(file);
    let head = src.peek(2048).ok()?.to_vec();
    let path = name.split_once("##idx##").map_or(name, |(p, _)| p);
    let fmt = detect::detect(&head, path)?;
    if !fmt.openable() {
        return None;
    }
    if fmt.exact == Exact::Cram {
        // `cram_dopen` reads the file definition and the header container from the raw file.
        if !head.starts_with(b"CRAM") || head.len() < 26 || head[4] > 4 {
            return None;
        }
        let input: Box<dyn io::BufRead> = Box::new(BufReader::new(src.into_rest()));
        let mut reader = AlignmentReader::from_reader(input, ropts).ok()?;
        let header = reader.read_header().ok()?;
        let lines = samhdr::parse_lines(header.text()).ok()?;
        let nref = lines.iter().filter(|l| l.typ == *b"SQ").count();
        return Some((
            fmt,
            Opened::Cram {
                nref,
                header: Box::new(header),
                reader: Box::new(reader),
            },
        ));
    }
    // Formats read through `bgzf_hopen` refuse legacy RAZF files.
    if fmt.compression == Compression::Razf {
        return None;
    }
    Some((fmt, Opened::Other(src)))
}

/// What `sam_hdr_read` makes of a SAM header (`sam_hdr_build_from_sam_file`): the header, or
/// `Err` when htslib fails. Lines are read up to the first one not starting with `@`; that line
/// (if any) is returned too, as htslib keeps it for the first record.
pub(crate) fn read_sam_header(
    fmt: &Format,
    text: &mut TextIn,
) -> Result<(samhdr::SamFileHeader, Option<Vec<u8>>), ()> {
    if !matches!(
        fmt.compression,
        Compression::None | Compression::Gzip | Compression::Bgzf
    ) {
        // `hts_getline`: "Unsupported compressed format".
        return Err(());
    }
    let mut h = samhdr::SamFileHeader::default();
    let mut pending = None;
    let mut next_c = Some(b'@');
    while next_c == Some(b'@') {
        let Some(line) = text.getline()? else {
            break;
        };
        if line.first() != Some(&b'@') {
            pending = Some(line);
            break;
        }
        h.add_line(&line)?;
        next_c = text.peek()?;
    }
    Ok((h, pending))
}

/// Text input after `hts_open`: uncompressed through the `hFILE`, or through BGZF.
pub(crate) enum TextIn {
    Raw(Src<File>),
    Bgzf(Box<Bgzf<File>>),
}

impl TextIn {
    pub(crate) fn new(fmt: &Format, src: Src<File>) -> io::Result<Self> {
        Ok(if fmt.compression == Compression::None {
            TextIn::Raw(src)
        } else {
            TextIn::Bgzf(Box::new(Bgzf::new(src)?))
        })
    }

    pub(crate) fn getline(&mut self) -> Result<Option<Vec<u8>>, ()> {
        match self {
            TextIn::Raw(s) => s.getline().map_err(|_| ()),
            TextIn::Bgzf(b) => b.getline(),
        }
    }

    /// `bgzf_peek` / `hpeek(…, 1)`: the next byte, `None` at EOF.
    pub(crate) fn peek(&mut self) -> Result<Option<u8>, ()> {
        match self {
            TextIn::Raw(s) => s.peek(1).map(|b| b.first().copied()).map_err(|_| ()),
            TextIn::Bgzf(b) => b.peek(),
        }
    }

    /// Whether a BGZF read failed (`bgzf_close` then fails).
    fn read_error(&self) -> bool {
        matches!(self, TextIn::Bgzf(b) if b.err)
    }
}

struct Check {
    verbose: u32,
    quiet: bool,
    unmapped: bool,
}

impl Check {
    fn err(&self, state: &mut u8, flag: u8, msg: String) {
        *state |= flag;
        if !self.quiet || self.verbose >= 2 {
            eprint!("{msg}");
        }
    }

    fn note(&self, msg: String) {
        if self.verbose >= 3 {
            eprint!("{msg}");
        }
    }

    /// One file's failures.
    fn file(&self, name: &str) -> u8 {
        let mut state = 0u8;
        self.note(format!("checking {name}\n"));
        let opened = hopen(name).ok().and_then(|f| {
            let eof_handle = f.try_clone().ok()?;
            let ropts = ReaderOptions::default();
            hts_open(name, f, &ropts).map(|o| (o, eof_handle))
        });
        let Some(((fmt, opened), mut eof_handle)) = opened else {
            self.err(
                &mut state,
                QC_FAIL_OPEN,
                format!("{name} could not be opened for reading.\n"),
            );
            return state;
        };
        self.note(format!("opened {name}\n"));
        let mut read_error = false;
        if fmt.category != Category::Sequence {
            self.err(
                &mut state,
                QC_NOT_SEQUENCE,
                format!("{name} was not identified as sequence data.\n"),
            );
        } else {
            self.note(format!("{name} is sequence data\n"));
            let nref: Option<usize> = match opened {
                Opened::Cram { nref, .. } => Some(nref),
                Opened::Other(src) => match fmt.exact {
                    Exact::Fasta | Exact::Fastq => Some(0),
                    Exact::Bam => match Bgzf::new(src) {
                        Ok(mut bg) => {
                            let h = samhdr::bam_hdr_read(&mut |b| bg.read(b));
                            read_error = bg.err;
                            h.filter(|h| samhdr::sanitise(&h.text).is_ok())
                                .map(|h| h.refs.len())
                        }
                        Err(_) => None,
                    },
                    _ => match TextIn::new(&fmt, src) {
                        Ok(mut t) => {
                            let r = read_sam_header(&fmt, &mut t)
                                .and_then(|(h, _)| h.finish())
                                .ok()
                                .map(|(_, refs)| refs.len());
                            read_error = t.read_error();
                            r
                        }
                        Err(_) => None,
                    },
                },
            };
            match nref {
                None => self.err(
                    &mut state,
                    QC_BAD_HEADER,
                    format!("{name} caused an error whilst reading its header.\n"),
                ),
                Some(0) if !self.unmapped => self.err(
                    &mut state,
                    QC_BAD_HEADER,
                    format!("{name} had no targets in header.\n"),
                ),
                Some(n) => self.note(format!("{name} has {n} targets in header.\n")),
            }
        }
        let eof = if fmt.compression == Compression::Bgzf {
            bgzf_check_eof(&mut eof_handle)
        } else if fmt.exact == Exact::Cram {
            cram_check_eof(&mut eof_handle, fmt.major, fmt.minor)
        } else {
            3
        };
        match eof {
            r if r < 0 => self.err(
                &mut state,
                QC_NO_EOF_BLOCK,
                format!("{name} caused an error whilst checking for EOF block.\n"),
            ),
            0 => self.err(
                &mut state,
                QC_NO_EOF_BLOCK,
                format!("{name} was missing EOF block when one should be present.\n"),
            ),
            1 => self.note(format!("{name} has good EOF block.\n")),
            2 => self.note(format!(
                "{name} cannot be checked for EOF block as it is not seekable.\n"
            )),
            _ => self.note(format!(
                "{name} cannot be checked for EOF block because its filetype does not contain one.\n"
            )),
        }
        if read_error {
            self.err(
                &mut state,
                QC_FAIL_CLOSE,
                format!("{name} did not close cleanly.\n"),
            );
        }
        state
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt(args, "vqu", &[]);
    let mut c = Check {
        verbose: 0,
        quiet: false,
        unmapped: false,
    };
    for ev in parsed.events {
        match ev {
            Ev::Opt(o, _) if o == 'u' as u32 => c.unmapped = true,
            Ev::Opt(o, _) if o == 'v' as u32 => c.verbose += 1,
            Ev::Opt(o, _) if o == 'q' as u32 => c.quiet = true,
            Ev::Opt(..) => {}
            Ev::Bad(m) => {
                eprintln!("quickcheck: {m}");
                eprint!("{USAGE}");
                return Ok(1);
            }
        }
    }
    let files = parsed.positional;
    if files.is_empty() {
        print!("{USAGE}");
        let _ = io::stdout().flush();
        return Ok(1);
    }
    if c.verbose >= 2 {
        eprintln!("verbosity set to {}", c.verbose);
    }
    let mut ret = 0u8;
    let stdout = io::stdout();
    for name in &files {
        let state = c.file(name);
        if state > 0 && c.verbose >= 1 {
            let mut o = stdout.lock();
            let _ = writeln!(o, "{name}");
            let _ = o.flush();
        }
        ret |= state;
    }
    Ok(ret)
}
