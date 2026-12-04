//! Opening alignment inputs (SAM/BAM/CRAM, auto-detected like htslib) and outputs.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use noodles::sam::alignment::RecordBuf;
use noodles::{bam, bgzf, cram, fasta, sam};

/// Path value samtools uses for stdin/stdout.
pub const STDIO: &str = "-";

/// Detected on-disk format of an alignment input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Sam,
    /// BGZF-compressed SAM.
    SamGz,
    Bam,
    Cram,
}

type Input = Box<dyn BufRead>;

enum Inner {
    Sam(sam::io::Reader<Input>),
    SamGz(sam::io::Reader<bgzf::io::Reader<Input>>),
    Bam(bam::io::Reader<bgzf::io::Reader<Input>>),
    Cram(cram::io::Reader<Input>),
}

/// Options for opening an alignment input.
#[derive(Clone, Debug, Default)]
pub struct ReaderOptions {
    /// Reference FASTA (with `.fai`) for CRAM decoding (`-T/--reference`).
    pub reference: Option<PathBuf>,
}

/// A sequential reader over SAM, BGZF-SAM, BAM or CRAM.
pub struct AlignmentReader {
    inner: Inner,
    format: Format,
}

fn open_input(path: &str) -> io::Result<Input> {
    if path == STDIO {
        return Ok(Box::new(BufReader::with_capacity(1 << 16, io::stdin())));
    }
    let file = File::open(Path::new(path)).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("failed to open \"{path}\" for reading: {e}"),
        )
    })?;
    Ok(Box::new(BufReader::with_capacity(1 << 16, file)))
}

fn reference_repository(reference: Option<&Path>) -> io::Result<fasta::Repository> {
    match reference {
        None => Ok(fasta::Repository::default()),
        Some(p) => {
            let reader = fasta::io::indexed_reader::Builder::default().build_from_path(p)?;
            Ok(fasta::Repository::new(
                fasta::repository::adapters::IndexedReader::new(reader),
            ))
        }
    }
}

impl AlignmentReader {
    /// Open `path` (`-` for stdin) and detect its format from magic bytes.
    pub fn open(path: &str, opts: &ReaderOptions) -> io::Result<Self> {
        let mut input = open_input(path)?;
        let head = input.fill_buf()?;
        let (inner, format) = if head.starts_with(b"CRAM") {
            let repo = reference_repository(opts.reference.as_deref())?;
            let r = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_reader(input);
            (Inner::Cram(r), Format::Cram)
        } else if head.starts_with(&[0x1f, 0x8b]) {
            let mut bgzf_reader = bgzf::io::Reader::new(input);
            let peek = bgzf_reader.fill_buf()?;
            if peek.starts_with(b"BAM\x01") {
                (Inner::Bam(bam::io::Reader::from(bgzf_reader)), Format::Bam)
            } else {
                (
                    Inner::SamGz(sam::io::Reader::new(bgzf_reader)),
                    Format::SamGz,
                )
            }
        } else {
            (Inner::Sam(sam::io::Reader::new(input)), Format::Sam)
        };
        Ok(Self { inner, format })
    }

    pub fn format(&self) -> Format {
        self.format
    }

    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        match &mut self.inner {
            Inner::Sam(r) => r.read_header(),
            Inner::SamGz(r) => r.read_header(),
            Inner::Bam(r) => r.read_header(),
            Inner::Cram(r) => r.read_header(),
        }
    }

    /// Visit every record in file order. `f` returns `Ok(false)` to stop early.
    pub fn for_each_record<F>(&mut self, header: &sam::Header, mut f: F) -> io::Result<()>
    where
        F: FnMut(&RecordBuf) -> io::Result<bool>,
    {
        let mut record = RecordBuf::default();
        match &mut self.inner {
            Inner::Sam(r) => {
                while r.read_record_buf(header, &mut record)? != 0 {
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::SamGz(r) => {
                while r.read_record_buf(header, &mut record)? != 0 {
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Bam(r) => {
                while r.read_record_buf(header, &mut record)? != 0 {
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Cram(r) => {
                for result in r.records(header) {
                    if !f(&result?)? {
                        break;
                    }
                }
            }
        }
        Ok(())
    }
}

/// Open an output sink (`-` for stdout). Bytes are written verbatim on every
/// platform (Rust never applies text-mode newline translation on Windows).
pub fn open_output(path: &str) -> io::Result<Box<dyn Write>> {
    if path == STDIO {
        Ok(Box::new(BufWriter::with_capacity(
            1 << 16,
            io::stdout().lock(),
        )))
    } else {
        let file = File::create(Path::new(path)).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("failed to open \"{path}\" for writing: {e}"),
            )
        })?;
        Ok(Box::new(BufWriter::with_capacity(1 << 16, file)))
    }
}

/// Read a whole input into memory.
pub fn read_all(path: &str) -> io::Result<Vec<u8>> {
    let mut buf = Vec::new();
    open_input(path)?.read_to_end(&mut buf)?;
    Ok(buf)
}
