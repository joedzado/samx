//! Parallel CRAM decoding for `depth` and `coverage` (with inflate threads, `-@` or samx's
//! default): the reader thread cuts the stream into raw containers and worker threads decode
//! them with noodles exactly as the sequential path does (minimal or full decoding, same
//! reference repository), handing records back in file order. Errors come out in the same order
//! as sequential decoding would raise them: the records of every earlier container first.
//!
//! Region queries pick containers like noodles' CRAM query (the `.crai` entries that intersect,
//! in index order) and let noodles' own query filter each container's records, then apply the
//! same overlap test as `samx_core::region`.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufReader, Cursor, Read, Seek, SeekFrom};
use std::sync::{Arc, Mutex, mpsc};

use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::cram;
use noodles::fasta;
use noodles::sam::{self, alignment::RecordBuf};
use samx_core::header::Header;

use super::input::{Need, Rec, convert};

/// The CRAM 3.x end-of-file container: appended to a single container so a worker's reader
/// stops after it.
const EOF_CONTAINER: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// Keeps every byte read through it, so a container read by noodles can be shipped raw.
struct Recorder<R> {
    inner: R,
    buf: Vec<u8>,
}

impl<R: Read> Read for Recorder<R> {
    fn read(&mut self, b: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(b)?;
        self.buf.extend_from_slice(&b[..n]);
        Ok(n)
    }
}

impl<R: Seek> Seek for Recorder<R> {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.buf.clear();
        self.inner.seek(pos)
    }
}

/// What the records of one container are filtered to.
#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub tid: usize,
    /// 0-based, half-open; `end` is `i64::MAX` for an open end.
    pub beg: u64,
    pub end: u64,
}

struct Job {
    bytes: Vec<u8>,
    /// For a region: the container's `.crai` entry (offset rewritten to 0).
    entry: Option<cram::crai::Record>,
    reply: mpsc::SyncSender<(Vec<Rec>, Option<io::Error>)>,
}

struct Shared {
    header: sam::Header,
    repo: fasta::Repository,
    /// As `fill_cram_md` does: with a reference and full decoding, fetch each record's
    /// reference sequence (once per tid change), so a missing one fails at the same record.
    fetch_refs: bool,
    minimal: bool,
    need: Need,
    qual_ff: bool,
    span: Option<(Span, Interval)>,
}

/// htslib's view of a decoded CRAM record, as `samx_core::io::fill_cram_md` makes it (MD/NM are
/// not needed here).
fn fixups(r: &mut RecordBuf) {
    if !r.flags().is_segmented() {
        *r.mate_reference_sequence_id_mut() = None;
    }
    if r.quality_scores().as_ref().first() == Some(&0xff) {
        *r.quality_scores_mut() = Default::default();
    }
    if r.flags().is_unmapped() && r.mapping_quality().is_none() {
        *r.mapping_quality_mut() = sam::alignment::record::MappingQuality::new(0);
    }
}

/// `samx_core::region`'s overlap test (htslib `bam_endpos` semantics).
fn overlaps(r: &RecordBuf, s: &Span) -> bool {
    use noodles::sam::alignment::record::cigar::op::Kind;
    if r.reference_sequence_id() != Some(s.tid) {
        return false;
    }
    let Some(p) = r.alignment_start().map(|p| usize::from(p) as u64 - 1) else {
        return false;
    };
    let rlen: u64 = if r.flags().is_unmapped() {
        0
    } else {
        r.cigar()
            .as_ref()
            .iter()
            .filter(|op| {
                matches!(
                    op.kind(),
                    Kind::Match
                        | Kind::Deletion
                        | Kind::Skip
                        | Kind::SequenceMatch
                        | Kind::SequenceMismatch
                )
            })
            .map(|op| op.len() as u64)
            .sum()
    };
    p < s.end && p + rlen.max(1) > s.beg
}

fn decode(job: Job, sh: &Shared) {
    let mut out = Vec::new();
    let mut last_tid = None;
    let mut add = |mut r: RecordBuf| -> io::Result<()> {
        fixups(&mut r);
        if sh.fetch_refs
            && let Some(tid) = r.reference_sequence_id()
            && last_tid != Some(tid)
        {
            if let Some((name, _)) = sh.header.reference_sequences().get_index(tid) {
                sh.repo.get(name.as_ref()).transpose()?;
            }
            last_tid = Some(tid);
        }
        if let Some((s, _)) = &sh.span
            && !overlaps(&r, s)
        {
            return Ok(());
        }
        out.push(convert(&r, sh.need, sh.qual_ff)?);
        Ok(())
    };
    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(sh.repo.clone())
        .build_from_reader(Cursor::new(job.bytes));
    reader.set_minimal_decoding(sh.minimal);
    let result = (|| -> io::Result<()> {
        match (&job.entry, &sh.span) {
            (Some(entry), Some((_, interval))) => {
                let index = vec![entry.clone()];
                let name = sh
                    .header
                    .reference_sequences()
                    .get_index(entry.reference_sequence_id().unwrap_or(usize::MAX))
                    .map(|(n, _)| n.to_vec())
                    .ok_or_else(|| io::Error::other("bad reference id"))?;
                let region = noodles::core::Region::new(name, *interval);
                for r in reader.query(&sh.header, &index, &region)?.records() {
                    add(r?)?;
                }
            }
            _ => {
                for r in reader.records(&sh.header) {
                    add(r?)?;
                }
            }
        }
        Ok(())
    })();
    let _ = job.reply.send((out, result.err()));
}

/// The reference repository `samx_core::io` builds for CRAM, with a faster loader for plain
/// FASTA files.
fn repository(reference: Option<&std::path::Path>) -> io::Result<fasta::Repository> {
    match reference {
        None => Ok(fasta::Repository::default()),
        Some(p) => {
            let reader = fasta::io::indexed_reader::Builder::default().build_from_path(p)?;
            let plain = !matches!(p.extension().and_then(|e| e.to_str()), Some("gz" | "bgz"));
            let file = if plain { File::open(p).ok() } else { None };
            Ok(fasta::Repository::new(FastRef {
                reader,
                file,
                served: Default::default(),
            }))
        }
    }
}

/// noodles' `IndexedReader` repository adapter, which reads a whole sequence line by line, with a
/// fast path: when the sequence's lines are exactly as its `.fai` entry describes them (and the
/// next record or the end of the file follows), it reads the bytes in one go and drops the line
/// ends. Anything else goes to noodles, so the bases are always the ones noodles returns.
///
/// `Repository::get` calls the adapter under its write lock without looking at its cache again,
/// so workers that missed the cache together each load the sequence in turn, and the repository
/// keeps the first. A sequence already served is in the cache, so a repeat call gets an empty
/// record that the repository drops.
struct FastRef {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
    file: Option<File>,
    served: std::collections::HashSet<Vec<u8>>,
}

impl fasta::repository::Adapter for FastRef {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        let region = noodles::core::Region::new(name, ..);
        let def = || fasta::record::Definition::new(region.to_string(), None);
        if self.served.contains(name) {
            return Some(Ok(fasta::Record::new(def(), Default::default())));
        }
        let r = self.load(name, &region);
        if r.is_ok() {
            self.served.insert(name.to_vec());
        }
        Some(r)
    }
}

impl FastRef {
    fn load(&mut self, name: &[u8], region: &noodles::core::Region) -> io::Result<fasta::Record> {
        if let Some(file) = &mut self.file
            && let Some(rec) = self
                .reader
                .index()
                .as_ref()
                .iter()
                .find(|r| r.name() == name)
            && let Some(seq) = read_regular(
                file,
                rec.position(),
                rec.length(),
                rec.line_base_count().get(),
                rec.line_width().get(),
            )
        {
            let def = fasta::record::Definition::new(region.to_string(), None);
            return Ok(fasta::Record::new(def, seq.into()));
        }
        self.reader.query(region)
    }
}

/// The `len` bases of a sequence at `offset` with lines of `lb` bases and `lw` bytes, if the file
/// has exactly that layout: every line ends in `\n` or `\r\n` (as `lw - lb` says), no line holds
/// `\r`, `\n` or starts with `>`, and after the last line comes the end of the file or `>`.
/// `None` (including on read errors) leaves the sequence to noodles.
fn read_regular(file: &mut File, offset: u64, len: u64, lb: u64, lw: u64) -> Option<Vec<u8>> {
    let term: &[u8] = match lw.checked_sub(lb)? {
        1 => b"\n",
        2 => b"\r\n",
        _ => return None,
    };
    if len == 0 || lb == 0 {
        return None;
    }
    let lines = len.div_ceil(lb);
    let last = len - (lines - 1) * lb;
    // The bytes of every line with its end, plus one byte of what follows; a `.fai` claiming
    // more than the file holds goes to noodles.
    let body = (lines - 1).checked_mul(lw)?.checked_add(last)?;
    let span = body.checked_add(term.len() as u64 + 1)?;
    if offset.checked_add(body)? > file.metadata().ok()?.len() {
        return None;
    }
    let span = usize::try_from(span).ok()?;
    let mut buf = Vec::with_capacity(span);
    file.seek(SeekFrom::Start(offset)).ok()?;
    (&mut *file).take(span as u64).read_to_end(&mut buf).ok()?;
    let body = usize::try_from(body).ok()?;
    if buf.len() < body {
        return None;
    }
    let tail = &buf[body..];
    let tail = tail.strip_suffix(b">").unwrap_or(tail);
    if !(buf.len() == body || tail == term) {
        return None;
    }
    let (lb, lw) = (lb as usize, lw as usize);
    // Drop the line ends in place.
    let mut w = 0;
    let mut at = 0;
    while at < body {
        let n = lb.min(body - at);
        let bases = &buf[at..at + n];
        if bases.first() == Some(&b'>') || memchr::memchr2(b'\n', b'\r', bases).is_some() {
            return None;
        }
        if at + n < body && &buf[at + n..at + lw] != term {
            return None;
        }
        buf.copy_within(at..at + n, w);
        w += n;
        at += lw;
    }
    buf.truncate(w);
    Some(buf)
}

/// htslib-style region interval for noodles (`samx_core::region::interval`).
fn interval(beg: u64, end: u64) -> io::Result<Interval> {
    let start = Position::try_from(beg as usize + 1).map_err(io::Error::other)?;
    if end >= i64::MAX as u64 {
        Ok((start..).into())
    } else {
        let stop = Position::try_from(end as usize).map_err(io::Error::other)?;
        Ok((start..=stop).into())
    }
}

/// noodles' `index_record_intersects`.
fn entry_intersects(e: &cram::crai::Record, tid: usize, iv: Interval) -> bool {
    if e.reference_sequence_id() != Some(tid) {
        return false;
    }
    let Some(start) = e.alignment_start() else {
        return false;
    };
    let span = e.alignment_span();
    if span == 0 {
        return false;
    }
    let Some(end) = start.checked_add(span - 1) else {
        return false;
    };
    iv.intersects((start..=end).into())
}

pub(crate) struct Params<'a> {
    pub path: &'a str,
    pub header: &'a Header,
    pub reference: Option<&'a std::path::Path>,
    pub minimal: bool,
    pub need: Need,
    pub qual_ff: bool,
    pub workers: usize,
    /// A region: the span and the `.crai` index.
    pub region: Option<(Span, &'a cram::crai::Index)>,
}

/// Decode `p.path` and pass every record, in file order, to `f` (`false` stops).
pub(crate) fn run(p: Params<'_>, f: &mut dyn FnMut(Rec) -> bool) -> io::Result<()> {
    let span = match &p.region {
        Some((s, _)) => Some((*s, interval(s.beg, s.end)?)),
        None => None,
    };
    let shared = Arc::new(Shared {
        header: p.header.parsed().clone(),
        repo: repository(p.reference)?,
        fetch_refs: p.reference.is_some() && !p.minimal,
        minimal: p.minimal,
        need: p.need,
        qual_ff: p.qual_ff,
        span,
    });
    let file = BufReader::with_capacity(1 << 16, File::open(p.path)?);
    let mut reader = cram::io::Reader::new(Recorder {
        inner: file,
        buf: Vec::new(),
    });
    // Past the file definition and the header container, as `AlignmentReader::read_header`.
    {
        let mut hr = reader.header_reader();
        hr.read_magic_number()?;
        hr.read_format_version()?;
        hr.read_file_id()?;
        let mut cr = hr.container_reader()?;
        {
            let mut raw = cr.raw_sam_header_reader()?;
            io::copy(&mut raw, &mut io::sink())?;
        }
        cr.discard_to_end()?;
    }

    let (job_tx, job_rx) = mpsc::channel::<Job>();
    let job_rx = Arc::new(Mutex::new(job_rx));
    let workers: Vec<_> = (0..p.workers.max(1))
        .map(|_| {
            let rx = Arc::clone(&job_rx);
            let sh = Arc::clone(&shared);
            std::thread::spawn(move || {
                loop {
                    let job = match rx.lock() {
                        Ok(g) => g.recv(),
                        Err(_) => return,
                    };
                    match job {
                        Ok(job) => decode(job, &sh),
                        Err(_) => return,
                    }
                }
            })
        })
        .collect();

    let max_inflight = 2 * workers.len() + 2;
    let mut inflight: VecDeque<mpsc::Receiver<(Vec<Rec>, Option<io::Error>)>> = VecDeque::new();
    // Deliver the oldest container's records; Ok(false) once `f` wants no more.
    let mut deliver = |rx: mpsc::Receiver<(Vec<Rec>, Option<io::Error>)>| -> io::Result<bool> {
        let (recs, err) = rx
            .recv()
            .map_err(|_| io::Error::other("CRAM decoding thread failed"))?;
        for r in recs {
            if !f(r) {
                return Ok(false);
            }
        }
        match err {
            Some(e) => Err(e),
            None => Ok(true),
        }
    };
    let mut container = cram::io::reader::Container::default();
    let mut entries = p.region.map(|(s, idx)| (s, idx.iter()));
    // Read and hand out containers until the end, `f` stopping, or a read error; a read error
    // is reported after the records of every container before it, as sequential decoding does.
    let mut read_err = None;
    let mut stopped = false;
    loop {
        let shipped = (|| -> io::Result<bool> {
            let entry = match &mut entries {
                None => None,
                Some((s, it)) => {
                    let iv = shared.span.as_ref().map(|x| x.1).expect("region interval");
                    let Some(e) = it.by_ref().find(|e| entry_intersects(e, s.tid, iv)) else {
                        return Ok(false);
                    };
                    reader.seek(SeekFrom::Start(e.offset()))?;
                    Some(cram::crai::Record::new(
                        e.reference_sequence_id(),
                        e.alignment_start(),
                        e.alignment_span(),
                        0,
                        e.landmark(),
                        e.slice_length(),
                    ))
                }
            };
            reader.get_mut().buf.clear();
            if reader.read_container(&mut container)? == 0 {
                return Ok(false);
            }
            let mut bytes = std::mem::take(&mut reader.get_mut().buf);
            if entry.is_none() {
                bytes.extend_from_slice(&EOF_CONTAINER);
            }
            let (tx, rx) = mpsc::sync_channel(1);
            job_tx
                .send(Job {
                    bytes,
                    entry,
                    reply: tx,
                })
                .map_err(|_| io::Error::other("CRAM decoding threads stopped"))?;
            inflight.push_back(rx);
            Ok(true)
        })();
        match shipped {
            Ok(true) => {}
            Ok(false) => break,
            Err(e) => {
                read_err = Some(e);
                break;
            }
        }
        if inflight.len() >= max_inflight
            && let Some(rx) = inflight.pop_front()
        {
            match deliver(rx) {
                Ok(true) => {}
                Ok(false) => {
                    stopped = true;
                    break;
                }
                Err(e) => {
                    inflight.clear();
                    drop(job_tx);
                    for w in workers {
                        let _ = w.join();
                    }
                    return Err(e);
                }
            }
        }
    }
    let mut result = Ok(());
    if !stopped {
        while let Some(rx) = inflight.pop_front() {
            match deliver(rx) {
                Ok(true) => {}
                Ok(false) => {
                    stopped = true;
                    break;
                }
                Err(e) => {
                    result = Err(e);
                    break;
                }
            }
        }
        if result.is_ok()
            && !stopped
            && let Some(e) = read_err
        {
            result = Err(e);
        }
    }
    drop(job_tx);
    drop(inflight);
    for w in workers {
        let _ = w.join();
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eof_container_ends_a_reader() {
        let mut r = cram::io::Reader::new(Cursor::new(EOF_CONTAINER.to_vec()));
        let mut c = cram::io::reader::Container::default();
        assert_eq!(r.read_container(&mut c).unwrap(), 0);
    }

    /// `FastRef` gives the bases noodles' own adapter gives, for regular and irregular layouts.
    #[test]
    fn fast_reference_matches_noodles() {
        use fasta::repository::Adapter;
        let fa = |name: &str, lines: &[&str], sep: &str| {
            let mut s = format!(">{name} x{sep}");
            for l in lines {
                s += l;
                s += sep;
            }
            s
        };
        let cases: Vec<(String, String)> = vec![
            (
                fa("a", &["ACGT", "ACGT", "AC"], "\n") + &fa("b", &["GGGG"], "\n"),
                "a\t10\t5\t4\t5\nb\t4\t23\t4\t5\n".into(),
            ),
            (
                fa("a", &["ACGT", "ACGT"], "\r\n") + &fa("b", &["T"], "\r\n"),
                "a\t8\t6\t4\t6\nb\t1\t24\t1\t3\n".into(),
            ),
            (">a\nACGT\nAC".into(), "a\t6\t3\t4\t5\n".into()),
            // Stale index: more bases than the .fai length.
            (
                fa("a", &["ACGT", "ACGT", "ACGT"], "\n"),
                "a\t8\t5\t4\t5\n".into(),
            ),
            // A blank line, a short middle line, a lone CR.
            (
                fa("a", &["ACGT", "", "ACGT"], "\n"),
                "a\t8\t5\t4\t5\n".into(),
            ),
            (fa("a", &["ACG", "ACGTA"], "\n"), "a\t8\t5\t4\t5\n".into()),
            (fa("a", &["AC\rT", "ACGT"], "\n"), "a\t8\t5\t4\t5\n".into()),
            // A .fai length far beyond the file (and one that overflows the layout sums).
            (
                fa("a", &["ACGT", "AC"], "\n"),
                "a\t1000000000000\t5\t4\t5\n".into(),
            ),
            (
                fa("a", &["ACGT", "AC"], "\n"),
                "a\t18446744073709551615\t5\t4\t5\n".into(),
            ),
            (
                fa("a", &["ACGT", "AC"], "\n") + "\n\n>b\nA\n",
                "a\t6\t5\t4\t5\nb\t1\t18\t1\t2\n".into(),
            ),
        ];
        let dir = std::env::temp_dir().join(format!("samx-fastref-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (i, (text, fai)) in cases.iter().enumerate() {
            let p = dir.join(format!("{i}.fa"));
            std::fs::write(&p, text).unwrap();
            std::fs::write(dir.join(format!("{i}.fa.fai")), fai).unwrap();
            let open = || {
                fasta::io::indexed_reader::Builder::default()
                    .build_from_path(&p)
                    .unwrap()
            };
            let mut fast = FastRef {
                reader: open(),
                file: Some(File::open(&p).unwrap()),
                served: Default::default(),
            };
            // The first three are regular and take the fast path; the rest fall back.
            let rec = &fast.reader.index().as_ref()[0];
            let (off, len) = (rec.position(), rec.length());
            let (lb, lw) = (rec.line_base_count().get(), rec.line_width().get());
            let hit = read_regular(fast.file.as_mut().unwrap(), off, len, lb, lw).is_some();
            assert_eq!(hit, i < 3, "case {i}");
            let mut slow = fasta::repository::adapters::IndexedReader::new(open());
            for name in [&b"a"[..], b"b", b"zz"] {
                let f = fast
                    .get(name)
                    .unwrap()
                    .map(|r| r.sequence().as_ref().to_vec());
                let s = slow
                    .get(name)
                    .unwrap()
                    .map(|r| r.sequence().as_ref().to_vec());
                match (f, s) {
                    (Ok(f), Ok(s)) => assert_eq!(f, s, "case {i} {name:?}"),
                    (Err(_), Err(_)) => {}
                    (f, s) => panic!("case {i} {name:?}: {f:?} vs {s:?}"),
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
