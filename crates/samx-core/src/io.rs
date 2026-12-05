//! Opening alignment inputs (SAM/BAM/CRAM, auto-detected like htslib) and outputs.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use std::num::NonZero;

use noodles::sam::alignment::RecordBuf;
use noodles::{bam, bgzf, cram, fasta, sam};

use crate::header::Header;
use crate::index::bgzf::Reader as BgzfReader;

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
    /// FASTQ (plain or compressed), read as unmapped records.
    Fastq,
    /// FASTA (plain or compressed), read as unmapped records.
    Fasta,
}

type Input = Box<dyn BufRead>;

enum Inner {
    Sam(sam::io::Reader<Input>),
    SamGz(sam::io::Reader<BgzfReader<Input>>),
    Bam(bam::io::Reader<BgzfReader<Input>>),
    Cram(cram::io::Reader<Input>),
    Fastx(crate::fastq::Reader<Input>),
}

/// The CRAM file definition and SAM header container: the header, keeping its raw text.
pub(crate) fn read_cram_header<R: Read>(r: &mut cram::io::Reader<R>) -> io::Result<Header> {
    let mut text = Vec::new();
    let mut hr = r.header_reader();
    hr.read_magic_number()?;
    hr.read_format_version()?;
    hr.read_file_id()?;
    let mut cr = hr.container_reader()?;
    {
        let mut raw = cr.raw_sam_header_reader()?;
        raw.read_to_end(&mut text)?;
    }
    cr.discard_to_end()?;
    Header::from_text(text)
}

/// Options for opening an alignment input.
#[derive(Clone, Debug, Default)]
pub struct ReaderOptions {
    /// Reference FASTA (with `.fai`) for CRAM decoding (`-T/--reference`).
    pub reference: Option<PathBuf>,
    /// Reference name/length list (`-t`, or `<-T>.fai`): htslib builds `@SQ` lines from it when
    /// a SAM header has none (`sam_hdr_create` with `fn_aux`).
    pub fai_list: Option<PathBuf>,
    /// Extra BGZF inflate threads for BAM / SAM.gz input (`-@`); 0 = inflate on this thread.
    pub threads: usize,
    /// Decode only what counting needs (CRAM): flags, positions, CIGAR, MAPQ and mate fields,
    /// no names, bases, qualities or tags, and no reference (so no MD/NM). Like htslib's
    /// `CRAM_OPT_REQUIRED_FIELDS` for `samtools view -c`. Other formats ignore it.
    pub minimal: bool,
}

/// A sequential reader over SAM, BGZF-SAM, BAM or CRAM.
pub struct AlignmentReader {
    inner: Inner,
    format: Format,
    /// Reference for CRAM MD/NM generation (htslib decode_md=auto); `None` when only counting.
    reference: Option<fasta::Repository>,
    /// CRAM `@SQ` M5/UR fields for the reference lookup, set when the header is read.
    header_refs: Option<crate::cram_ref::HeaderRefs>,
    fai_list: Option<PathBuf>,
    /// CRAM minimal decoding ([`ReaderOptions::minimal`]).
    minimal: bool,
    /// Extra threads ([`ReaderOptions::threads`]): CRAM containers are decoded on this many
    /// worker threads.
    threads: usize,
}

pub(crate) fn open_input(path: &str) -> io::Result<Input> {
    Ok(open_input_send(path)?)
}

/// Like [`open_input`], for consumers that read on another thread.
pub(crate) fn open_input_send(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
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

/// How many bytes format detection looks at (htslib's `hts_detect_format2` peek).
const PEEK: usize = 1024;

/// `input` with at least `n` bytes (or all of a shorter stream) in its first `fill_buf`.
fn peekable(mut input: Input, n: usize) -> io::Result<Input> {
    if input.fill_buf()?.len() >= n {
        return Ok(input);
    }
    let mut head = Vec::with_capacity(n);
    while head.len() < n {
        let buf = input.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let take = buf.len().min(n - head.len());
        head.extend_from_slice(&buf[..take]);
        input.consume(take);
    }
    Ok(Box::new(BufReader::with_capacity(
        1 << 16,
        io::Cursor::new(head).chain(input),
    )))
}

impl AlignmentReader {
    /// Open `path` (`-` for stdin) and detect its format from magic bytes.
    /// A `file##idx##index` name opens `file` (htslib `hts_open` drops the index part).
    pub fn open(path: &str, opts: &ReaderOptions) -> io::Result<Self> {
        let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
        Self::from_reader(open_input(path)?, opts)
    }

    /// Wrap an already-open input (used by fuzzing and tests).
    pub fn from_reader(input: Box<dyn BufRead>, opts: &ReaderOptions) -> io::Result<Self> {
        // htslib peeks up to 1024 bytes (`hpeek` waits for them); a pipe may deliver less per
        // read.
        let mut input = peekable(input, PEEK)?;
        let head = input.fill_buf()?;
        let mut reference = None;
        let mut header_refs = None;
        let (inner, format) = if head.starts_with(b"CRAM") {
            let (repo, refs) = crate::cram_ref::repository(opts.reference.as_deref())?;
            if !opts.minimal {
                reference = Some(repo.clone());
            }
            header_refs = Some(refs);
            let mut r = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_reader(input);
            r.set_minimal_decoding(opts.minimal);
            (Inner::Cram(r), Format::Cram)
        } else if crate::index::bgzf::check_header(head) == Some(false) {
            // Plain (non-BGZF) gzip: htslib reads FASTQ/FASTA through zlib.
            let gz: Input = Box::new(BufReader::with_capacity(
                1 << 16,
                flate2::bufread::MultiGzDecoder::new(input),
            ));
            let mut gz = peekable(gz, PEEK)?;
            let peek = gz.fill_buf()?;
            if peek.starts_with(b"BAM\x01") {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "BAM compressed with plain gzip (not BGZF) is not supported",
                ));
            }
            match crate::fastq::detect(peek) {
                Some(kind) => Self::fastx(gz, kind, true),
                None => (Inner::Sam(sam::io::Reader::new(gz)), Format::Sam),
            }
        } else if head.starts_with(&[0x1f, 0x8b]) {
            // htslib's BGZF reader semantics with libdeflate (much faster than inflating with
            // noodles' flate2 backend).
            let bgzf_reader = BgzfReader::with_threads(input, opts.threads.min(64) as i32);
            return Self::from_bgzf(bgzf_reader, opts);
        } else if let Some(kind) = crate::fastq::detect(head) {
            Self::fastx(input, kind, false)
        } else {
            (Inner::Sam(sam::io::Reader::new(input)), Format::Sam)
        };
        Ok(Self {
            inner,
            format,
            reference,
            header_refs,
            fai_list: opts.fai_list.clone(),
            minimal: opts.minimal,
            threads: opts.threads,
        })
    }

    /// Wrap an already-open BGZF stream (BAM or BGZF SAM).
    pub(crate) fn from_bgzf(
        mut bgzf_reader: BgzfReader<Input>,
        opts: &ReaderOptions,
    ) -> io::Result<Self> {
        let peek = bgzf_reader.fill_buf()?;
        let (inner, format) = if peek.starts_with(b"BAM\x01") {
            (Inner::Bam(bam::io::Reader::from(bgzf_reader)), Format::Bam)
        } else if let Some(kind) = crate::fastq::detect(peek) {
            Self::fastx(Box::new(bgzf_reader), kind, true)
        } else {
            (
                Inner::SamGz(sam::io::Reader::new(bgzf_reader)),
                Format::SamGz,
            )
        };
        Ok(Self {
            inner,
            format,
            reference: None,
            header_refs: None,
            fai_list: opts.fai_list.clone(),
            minimal: opts.minimal,
            threads: opts.threads,
        })
    }

    fn fastx(input: Input, kind: crate::fastq::Kind, gz: bool) -> (Inner, Format) {
        let format = match kind {
            crate::fastq::Kind::Fastq => Format::Fastq,
            crate::fastq::Kind::Fasta => Format::Fasta,
        };
        (
            Inner::Fastx(crate::fastq::Reader::new(input, kind, gz)),
            format,
        )
    }

    pub fn format(&self) -> Format {
        self.format
    }

    /// The FASTQ/FASTA parser of such an input (records come out as unmapped raw BAM records,
    /// [`crate::fastq::Reader::read`]); `None` for other formats.
    pub fn fastx_reader(&mut self) -> Option<&mut crate::fastq::Reader<Input>> {
        match &mut self.inner {
            Inner::Fastx(r) => Some(r),
            _ => None,
        }
    }

    /// `hts_opt_apply` of `--input-fmt-option` settings: the `fastq_*` ones configure a
    /// FASTQ/FASTA input; other formats ignore them.
    pub fn set_fastq_options<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        match &mut self.inner {
            Inner::Fastx(r) => r.opts_mut().apply_all(list),
            _ => Ok(()),
        }
    }

    /// The BGZF stream of a BAM input, positioned after the header once it has been read (for
    /// reading raw records with [`crate::raw::next_record`]). `None` for other formats.
    pub fn bam_stream(&mut self) -> Option<&mut BgzfReader<Input>> {
        match &mut self.inner {
            Inner::Bam(r) => Some(r.get_mut()),
            _ => None,
        }
    }

    /// Read the header, keeping its raw text (see [`Header`]).
    pub fn read_header(&mut self) -> io::Result<Header> {
        let mut text = Vec::new();
        match &mut self.inner {
            Inner::Sam(r) => {
                r.header_reader().read_to_end(&mut text)?;
                sam_header(text, self.fai_list.as_deref())
            }
            Inner::SamGz(r) => {
                r.header_reader().read_to_end(&mut text)?;
                sam_header(text, self.fai_list.as_deref())
            }
            Inner::Bam(r) => {
                let mut hr = r.header_reader();
                hr.read_magic_number()?;
                {
                    let mut raw = hr.raw_sam_header_reader()?;
                    raw.read_to_end(&mut text)?;
                    raw.discard_to_end()?;
                }
                let refs = hr.read_reference_sequences()?;
                Header::from_text_and_refs(text, refs)
            }
            Inner::Cram(r) => {
                let header = read_cram_header(r)?;
                if let Some(refs) = &self.header_refs {
                    refs.set(header.parsed());
                }
                Ok(header)
            }
            // FASTQ and FASTA have no header (`sam_hdr_read` gives an empty one).
            Inner::Fastx(_) => Header::from_text(Vec::new()),
        }
    }

    /// The core fields of every CRAM record (reference id, mate reference id, flag, MAPQ as
    /// htslib decodes them), straight from the decoded record without building a `RecordBuf`
    /// (always core-only decoding, whatever the reader's `minimal`: no names, bases,
    /// qualities, tags or CIGARs, and no reference). `f` returns `Ok(false)` to stop. `None` when the input is
    /// not CRAM, else whether every record was visited.
    pub fn for_each_cram_core<F>(
        &mut self,
        header: &sam::Header,
        mut f: F,
    ) -> io::Result<Option<bool>>
    where
        F: FnMut(i32, i32, u16, u8) -> io::Result<bool>,
    {
        use sam::alignment::Record as _;

        let Inner::Cram(r) = &mut self.inner else {
            return Ok(None);
        };
        let id = |v: Option<io::Result<usize>>| -> io::Result<i32> {
            Ok(v.transpose()?.map_or(-1, |i| i as i32))
        };
        let mut done = true;
        r.for_each_record_core(header, |rec| {
            let flags = rec.flags()?;
            let tid = id(rec.reference_sequence_id(header))?;
            // htslib decodes the mate reference of an unpaired record as `*`.
            let mtid = if flags.is_segmented() {
                id(rec.mate_reference_sequence_id(header))?
            } else {
                -1
            };
            // ... and unmapped records with MAPQ 0 (the MQ series is not stored for them).
            let mapq = match rec.mapping_quality().transpose()? {
                Some(m) => u8::from(m),
                None if flags.is_unmapped() => 0,
                None => 255,
            };
            let more = f(tid, mtid, flags.bits(), mapq)?;
            done &= more;
            Ok(more)
        })?;
        Ok(Some(done))
    }

    /// Every CRAM record in file order as a raw BAM record (see [`crate::raw::cram`]). `f`
    /// returns `Ok(false)` to stop. `None` when the input is not CRAM, else whether every
    /// record was visited.
    pub fn for_each_raw_cram<F>(
        &mut self,
        header: &sam::Header,
        mut f: F,
    ) -> io::Result<Option<bool>>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        let Inner::Cram(r) = &mut self.inner else {
            return Ok(None);
        };
        if self.threads > 0 {
            return crate::raw::cram::for_each_threaded(
                r,
                header,
                self.reference.as_ref(),
                self.minimal,
                self.threads,
                f,
            )
            .map(Some);
        }
        let mut conv =
            crate::raw::cram::CramRaw::new(header, self.reference.as_ref(), self.minimal);
        let mut done = true;
        r.for_each_record(header, |rec| {
            let more = f(conv.encode(rec)?)?;
            done &= more;
            Ok(more)
        })?;
        Ok(Some(done))
    }

    /// The text after the header of a SAM or SAM.gz input, for callers that parse record lines
    /// themselves (call after [`AlignmentReader::read_header`]); `None` for BAM and CRAM.
    pub fn sam_body(&mut self) -> Option<&mut dyn BufRead> {
        match &mut self.inner {
            Inner::Sam(r) => Some(r.get_mut()),
            Inner::SamGz(r) => Some(r.get_mut()),
            _ => None,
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
                    normalize_sam_sequence(&mut record);
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::SamGz(r) => {
                while r.read_record_buf(header, &mut record)? != 0 {
                    normalize_sam_sequence(&mut record);
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Bam(r) => {
                let n_targets = header.reference_sequences().len() as i32;
                let mut raw = Vec::new();
                while crate::raw::next_record_buf(r.get_mut(), n_targets, &mut raw, &mut record)? {
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Cram(r) => {
                let mut cache = RefCache::default();
                for result in r.records(header) {
                    let mut record = result?;
                    fill_cram_md(&mut record, header, self.reference.as_ref(), &mut cache)?;
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Fastx(r) => {
                let mut raw = Vec::new();
                let mut framed = Vec::new();
                while r.read(&mut raw)? {
                    framed.clear();
                    framed.extend_from_slice(&(raw.len() as u32).to_le_bytes());
                    framed.extend_from_slice(&raw);
                    bam::io::Reader::from(&framed[..]).read_record_buf(header, &mut record)?;
                    if !f(&record)? {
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
/// htslib stores SAM SEQ as 4-bit codes (`seq_nt16_table`), so on output every base comes back
/// as one of `=ACMGRSVTWYHKDBN`: lowercase is uppercased, `U` becomes `T`, anything else `N`.
/// A SAM header; without `@SQ` lines, they come from the `fai_list` (name and length columns),
/// appended at the end like htslib's `sam_hdr_create`. A missing list file is ignored.
fn sam_header(mut text: Vec<u8>, fai_list: Option<&Path>) -> io::Result<Header> {
    let has_sq = text.starts_with(b"@SQ\t") || text.windows(5).any(|w| w == b"\n@SQ\t");
    if let (false, Some(list)) = (has_sq, fai_list)
        && let Ok(data) = std::fs::read(list)
    {
        if !text.is_empty() && !text.ends_with(b"\n") {
            text.push(b'\n');
        }
        for line in data.split(|&b| b == b'\n') {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            let mut cols = line.split(|&b| b == b'\t');
            let (Some(name), Some(len)) = (cols.next(), cols.next()) else {
                continue;
            };
            if name.is_empty() {
                continue;
            }
            text.extend_from_slice(b"@SQ\tSN:");
            text.extend_from_slice(name);
            text.extend_from_slice(b"\tLN:");
            text.extend_from_slice(len);
            text.push(b'\n');
        }
    }
    Header::from_text(text)
}

pub(crate) fn normalize_sam_sequence(record: &mut RecordBuf) {
    const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    fn code(b: u8) -> usize {
        match b.to_ascii_uppercase() {
            b'=' => 0,
            b'A' => 1,
            b'C' => 2,
            b'M' => 3,
            b'G' => 4,
            b'R' => 5,
            b'S' => 6,
            b'V' => 7,
            b'T' | b'U' => 8,
            b'W' => 9,
            b'Y' => 10,
            b'H' => 11,
            b'K' => 12,
            b'D' => 13,
            b'B' => 14,
            _ => 15,
        }
    }
    let seq = record.sequence_mut().as_mut();
    if seq.iter().all(|&b| NT16[code(b)] == b) {
        return;
    }
    for b in seq.iter_mut() {
        *b = NT16[code(*b)];
    }
}

/// htslib-compatible fix-ups of a decoded CRAM record: missing qualities, MD/NM auto-generation
/// (MD/NM need the reference).
/// The reference sequence of the previous CRAM record (records come sorted, so this saves a
/// repository lookup per record).
#[derive(Default)]
pub(crate) struct RefCache {
    tid: Option<usize>,
    seq: Option<std::sync::Arc<fasta::record::Sequence>>,
}

pub(crate) fn fill_cram_md(
    record: &mut RecordBuf,
    header: &sam::Header,
    repo: Option<&fasta::Repository>,
    cache: &mut RefCache,
) -> io::Result<()> {
    // htslib decodes the mate reference of an unpaired CRAM record as `*` (it keeps PNEXT/TLEN).
    if !record.flags().is_segmented() {
        *record.mate_reference_sequence_id_mut() = None;
    }
    // Quality scores not stored in the CRAM come back as 0xFF (patched noodles-cram); htslib
    // prints those as `*`, i.e. no qualities.
    if record.quality_scores().as_ref().first() == Some(&0xff) {
        *record.quality_scores_mut() = Default::default();
    }
    // htslib decodes unmapped CRAM records with MAPQ 0 (the MQ series is not stored for them).
    if record.flags().is_unmapped() && record.mapping_quality().is_none() {
        *record.mapping_quality_mut() = sam::alignment::record::MappingQuality::new(0);
    }
    let (Some(repo), Some(tid)) = (repo, record.reference_sequence_id()) else {
        return Ok(());
    };
    if let Some(seq) = cache.get(header, repo, tid)? {
        crate::cram_md::fill(record, seq, header);
    }
    Ok(())
}

impl RefCache {
    /// The sequence of reference `tid` (`None` if the header or the repository lacks it).
    pub(crate) fn get(
        &mut self,
        header: &sam::Header,
        repo: &fasta::Repository,
        tid: usize,
    ) -> io::Result<Option<&[u8]>> {
        if self.tid != Some(tid) {
            let Some((name, _)) = header.reference_sequences().get_index(tid) else {
                return Ok(None);
            };
            self.seq = repo.get(name.as_ref()).transpose()?;
            self.tid = Some(tid);
        }
        Ok(self.seq.as_ref().map(|s| s.as_ref().as_ref()))
    }
}

/// Output sink type: `Send` so it can sit under a multithreaded BGZF writer.
pub type Output = Box<dyn Write + Send>;

pub fn open_output(path: &str) -> io::Result<Output> {
    if path == STDIO {
        Ok(Box::new(BufWriter::with_capacity(1 << 16, io::stdout())))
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

/// Output alignment format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFormat {
    Sam,
    Bam,
    /// FASTQ or FASTA text (`fastq_format1`); compress by wrapping the output.
    Fastx(crate::fastq::Kind),
}

/// Options for [`AlignmentWriter::new`].
#[derive(Clone, Copy, Debug)]
pub struct WriterOptions {
    pub format: OutFormat,
    /// BGZF compression level 0-9 (BAM). `None` = default (htslib uses 6... noodles' default).
    pub level: Option<u8>,
    /// Extra compression threads (`-@`). 0 = single-threaded.
    pub threads: usize,
}

impl Default for WriterOptions {
    fn default() -> Self {
        Self {
            format: OutFormat::Sam,
            level: None,
            threads: 0,
        }
    }
}

enum Sink {
    Sam(Output),
    Bam(bam::io::Writer<bgzf::io::Writer<Output>>),
    BamMt(bam::io::Writer<bgzf::io::MultithreadedWriter<Output>>),
    Fastx(Box<Fastx>),
}

struct Fastx {
    out: Output,
    kind: crate::fastq::Kind,
    opts: crate::fastq::Opts,
    line: Vec<u8>,
    enc: bam::io::Writer<Vec<u8>>,
}

impl Fastx {
    fn write_raw(&mut self, rec: &[u8]) -> io::Result<()> {
        self.line.clear();
        crate::fastq::format_record(&self.opts, self.kind, rec, &mut self.line)
            .map_err(|()| io::Error::other("failed to format a FASTQ/FASTA record"))?;
        self.out.write_all(&self.line)
    }
}

/// Writes SAM or BAM. The header is written from its raw text, so tag order and unknown
/// lines survive exactly as samtools keeps them.
pub struct AlignmentWriter {
    sink: Sink,
}

impl AlignmentWriter {
    pub fn new(out: Output, opts: WriterOptions) -> io::Result<Self> {
        let level = match opts.level {
            Some(n) => Some(
                bgzf::io::writer::CompressionLevel::try_from(n.min(9)).map_err(|e| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid compression level: {e}"),
                    )
                })?,
            ),
            None => None,
        };
        let sink = match opts.format {
            OutFormat::Sam => Sink::Sam(out),
            OutFormat::Fastx(kind) => Sink::Fastx(Box::new(Fastx {
                out,
                kind,
                opts: crate::fastq::Opts::default(),
                line: Vec::new(),
                enc: bam::io::Writer::from(Vec::new()),
            })),
            OutFormat::Bam if opts.threads > 0 => {
                let mut b = bgzf::io::multithreaded_writer::Builder::default()
                    .set_worker_count(NonZero::new(opts.threads).unwrap_or(NonZero::<usize>::MIN));
                if let Some(l) = level {
                    b = b.set_compression_level(l);
                }
                Sink::BamMt(bam::io::Writer::from(b.build_from_writer(out)))
            }
            OutFormat::Bam => {
                let mut b = bgzf::io::writer::Builder::default();
                if let Some(l) = level {
                    b = b.set_compression_level(l);
                }
                Sink::Bam(bam::io::Writer::from(b.build_from_writer(out)))
            }
        };
        Ok(Self { sink })
    }

    /// `hts_opt_apply` of `--output-fmt-option` settings: the `fastq_*` ones configure FASTQ or
    /// FASTA output; other formats ignore them.
    pub fn set_fastq_options<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        match &mut self.sink {
            Sink::Fastx(f) => f.opts.apply_all(list),
            _ => Ok(()),
        }
    }

    /// Write the header. For SAM this is the raw text; for BAM the binary header block;
    /// FASTQ and FASTA have none.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        match &mut self.sink {
            Sink::Fastx(_) => Ok(()),
            Sink::Sam(w) => w.write_all(header.text()),
            Sink::Bam(w) => w.get_mut().write_all(&header.to_bam_bytes()),
            Sink::BamMt(w) => w.get_mut().write_all(&header.to_bam_bytes()),
        }
    }

    pub fn write_record(&mut self, header: &Header, record: &RecordBuf) -> io::Result<()> {
        use noodles::sam::alignment::io::Write as _;
        match &mut self.sink {
            Sink::Sam(w) => crate::format::write_record(w, header, record),
            Sink::Bam(w) => w.write_alignment_record(header.parsed(), record),
            Sink::BamMt(w) => w.write_alignment_record(header.parsed(), record),
            Sink::Fastx(f) => {
                f.enc.get_mut().clear();
                f.enc.write_alignment_record(header.parsed(), record)?;
                let raw = std::mem::take(f.enc.get_mut());
                let r = f.write_raw(&raw[4..]);
                *f.enc.get_mut() = raw;
                r
            }
        }
    }

    /// Write a raw record (see [`crate::raw`]): BAM copies the bytes (`bam_write1`), SAM formats
    /// them (`sam_format1`). `names` are the reference names by id.
    pub fn write_raw(&mut self, names: &[&[u8]], rec: &[u8]) -> io::Result<()> {
        use crate::raw::RawRecord;
        let bam = |w: &mut dyn Write| -> io::Result<()> {
            if rec.l_read_name() > 255 {
                eprintln!(
                    "[E::bam_write1] QNAME \"{}\" is longer than 254 characters",
                    String::from_utf8_lossy(rec.qname())
                );
                return Err(io::Error::other("Value too large for defined data type"));
            }
            w.write_all(&(rec.len() as u32).to_le_bytes())?;
            w.write_all(rec)
        };
        match &mut self.sink {
            Sink::Sam(w) => {
                thread_local! {
                    static LINE: std::cell::RefCell<Vec<u8>> =
                        const { std::cell::RefCell::new(Vec::new()) };
                }
                LINE.with(|l| {
                    let mut l = l.borrow_mut();
                    l.clear();
                    crate::raw::sam::format_record(names, rec, &mut l)?;
                    w.write_all(&l)
                })
            }
            Sink::Bam(w) => bam(w.get_mut()),
            Sink::BamMt(w) => bam(w.get_mut()),
            Sink::Fastx(f) => f.write_raw(rec),
        }
    }

    /// Flush and, for BAM, write the BGZF EOF block.
    pub fn finish(self) -> io::Result<()> {
        match self.sink {
            Sink::Sam(mut w) => w.flush(),
            Sink::Fastx(mut f) => f.out.flush(),
            Sink::Bam(w) => {
                let mut inner = w.into_inner().finish()?;
                inner.flush()
            }
            Sink::BamMt(w) => {
                let mut inner = w.into_inner().finish()?;
                inner.flush()
            }
        }
    }
}

/// Read a whole input into memory.
pub fn read_all(path: &str) -> io::Result<Vec<u8>> {
    let mut buf = Vec::new();
    open_input(path)?.read_to_end(&mut buf)?;
    Ok(buf)
}
