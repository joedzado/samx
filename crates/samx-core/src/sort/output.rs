//! Writing sorted records as BAM, SAM or BGZF-SAM, with an optional on-the-fly index.

use std::io::{self, Write};

use noodles::bam;
use noodles::sam::alignment::RecordBuf;

use super::bgzf_out::{BgzfWriter, IdxParams};
use super::record::{BAM_FUNMAP, RawRecord, endpos};
use crate::header::Header;
use crate::index::{HtsIdx, IdxFormat, adjust_csi_settings};
use crate::io::Output;

/// An `hts_idx_push` failure (its message) while writing a record.
#[derive(Debug)]
pub struct IndexPushError(pub String);

impl std::fmt::Display for IndexPushError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for IndexPushError {}

/// Output format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutKind {
    Sam,
    SamGz,
    Bam,
    /// FASTQ or FASTA text, BGZF-compressed when `true`.
    Fastx(crate::fastq::Kind, bool),
}

enum Sink {
    Plain(Output),
    Bgzf(Box<BgzfWriter>),
}

pub struct RecordWriter {
    kind: OutKind,
    sink: Sink,
    /// samtools' thread pool is on (`-@` > 1): changes the index offsets of SAM.gz output.
    pool: bool,
    indexing: bool,
    /// `hts_idx_push` run as each record is written, so an index error stops the output at that
    /// record as in `sam_write1` (the real index gets the entries once their block is placed).
    check: Option<HtsIdx>,
    line: Vec<u8>,
    framed: Vec<u8>,
    rb: RecordBuf,
    /// Reference names for the raw SAM formatter (set by `write_header`).
    names: Option<Vec<Box<[u8]>>>,
    fastq: crate::fastq::Opts,
}

impl RecordWriter {
    /// `level` is htslib's compression level (-1 = default); `threads` > 1 compresses on worker
    /// threads.
    pub fn new(out: Output, kind: OutKind, level: i32, threads: usize) -> Self {
        let sink = match kind {
            OutKind::Sam | OutKind::Fastx(_, false) => Sink::Plain(out),
            OutKind::SamGz | OutKind::Bam | OutKind::Fastx(_, true) => {
                Sink::Bgzf(Box::new(BgzfWriter::new(out, level, threads)))
            }
        };
        Self {
            kind,
            sink,
            pool: threads > 1,
            indexing: false,
            check: None,
            line: Vec::new(),
            framed: Vec::new(),
            rb: RecordBuf::default(),
            names: None,
            fastq: crate::fastq::Opts::default(),
        }
    }

    /// `hts_opt_apply` of `--output-fmt-option` settings: the `fastq_*` ones configure FASTQ or
    /// FASTA output; other formats ignore them.
    pub fn set_fastq_options<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        match self.kind {
            OutKind::Fastx(..) => self.fastq.apply_all(list),
            _ => Ok(()),
        }
    }

    /// Whether samtools' thread pool is on (default: `threads > 1`). With samx's default
    /// threads the writer compresses on workers but behaves like samtools without `-@`.
    pub fn set_pool(&mut self, pool: bool) {
        self.pool = pool;
    }

    /// `sam_hdr_write`.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        if self.kind != OutKind::Bam && self.names.is_none() {
            let names: Vec<Box<[u8]>> = header
                .parsed()
                .reference_sequences()
                .keys()
                .map(|k| k.to_vec().into_boxed_slice())
                .collect();
            self.names = Some(names);
        }
        match (&mut self.sink, self.kind) {
            (_, OutKind::Fastx(..)) => Ok(()),
            (Sink::Plain(w), _) => w.write_all(header.text()),
            (Sink::Bgzf(w), OutKind::Bam) => {
                w.write(&header.to_bam_bytes())?;
                w.flush()
            }
            (Sink::Bgzf(w), _) => {
                w.write(header.text())?;
                w.flush()
            }
        }
    }

    /// `sam_idx_init` after the header: `min_shift` 0 means BAI, otherwise CSI. Fails for
    /// uncompressed SAM, which cannot be indexed.
    #[allow(clippy::result_unit_err)]
    pub fn start_index(&mut self, header: &Header, min_shift: i32) -> Result<(), ()> {
        let Sink::Bgzf(w) = &mut self.sink else {
            return Err(());
        };
        if matches!(self.kind, OutKind::Fastx(..)) {
            return Err(());
        }
        let n_refs = header.parsed().reference_sequences().len();
        let (fmt, min_shift, n_lvls) = if min_shift > 0 {
            let max_len = header
                .parsed()
                .reference_sequences()
                .values()
                .map(|r| usize::from(r.length()) as i64)
                .max()
                .unwrap_or(0);
            let mut ms = min_shift;
            let mut n_lvls = 0;
            if let Some(warn) = adjust_csi_settings(max_len, &mut ms, &mut n_lvls) {
                eprintln!("[W::hts_adjust_csi_settings] {warn}");
            }
            (IdxFormat::Csi, ms, n_lvls)
        } else {
            (IdxFormat::Bai, 14, 5)
        };
        self.check = Some(HtsIdx::new(n_refs, fmt, 0, min_shift, n_lvls));
        w.start_index(IdxParams {
            fmt,
            n_refs,
            min_shift,
            n_lvls,
            // htslib's threaded BGZF writer amends for any format (`bgzf_idx_flush`).
            amend: self.kind == OutKind::Bam || self.pool,
        });
        self.indexing = true;
        Ok(())
    }

    /// `sam_write1` for a record in written form.
    pub fn write_record(&mut self, header: &Header, rec: &[u8]) -> io::Result<()> {
        match self.kind {
            OutKind::Fastx(kind, _) => {
                self.line.clear();
                crate::fastq::format_record(&self.fastq, kind, rec, &mut self.line)
                    .map_err(|()| io::Error::other("failed to format a FASTQ/FASTA record"))?;
                match &mut self.sink {
                    Sink::Plain(w) => w.write_all(&self.line)?,
                    Sink::Bgzf(w) => {
                        w.flush_try(self.line.len())?;
                        w.write(&self.line)?;
                    }
                }
            }
            OutKind::Bam => {
                let Sink::Bgzf(w) = &mut self.sink else {
                    unreachable!("BAM output is BGZF")
                };
                if rec.l_read_name() > 255 {
                    eprintln!(
                        "[E::bam_write1] QNAME \"{}\" is longer than 254 characters",
                        String::from_utf8_lossy(rec.qname())
                    );
                    return Err(io::Error::other("Value too large for defined data type"));
                }
                w.flush_try(4 + rec.len())?;
                w.write(&(rec.len() as u32).to_le_bytes())?;
                w.write(rec)?;
            }
            OutKind::Sam | OutKind::SamGz if self.names.is_some() => {
                self.line.clear();
                let names = self.names.as_deref().unwrap_or(&[]);
                crate::raw::sam::format_record(names, rec, &mut self.line)?;
                match &mut self.sink {
                    Sink::Plain(w) => w.write_all(&self.line)?,
                    Sink::Bgzf(w) => {
                        w.flush_try(self.line.len())?;
                        w.write(&self.line)?;
                    }
                }
            }
            OutKind::Sam | OutKind::SamGz => {
                let sub = stand_in(rec);
                let body = sub.as_deref().unwrap_or(rec);
                self.framed.clear();
                self.framed
                    .extend_from_slice(&(body.len() as u32).to_le_bytes());
                self.framed.extend_from_slice(body);
                let mut r = bam::io::Reader::from(&self.framed[..]);
                r.read_record_buf(header.parsed(), &mut self.rb)?;
                self.line.clear();
                crate::format::format_record(header, &self.rb, &mut self.line)?;
                if sub.is_some() {
                    put_back_fields(&mut self.line, rec);
                }
                match &mut self.sink {
                    Sink::Plain(w) => w.write_all(&self.line)?,
                    Sink::Bgzf(w) => {
                        w.flush_try(self.line.len())?;
                        w.write(&self.line)?;
                    }
                }
            }
        }
        if self.indexing
            && let Sink::Bgzf(w) = &mut self.sink
        {
            let (tid, beg, end) = (rec.tid(), rec.pos() as i64, endpos(rec));
            let mapped = rec.flag() & BAM_FUNMAP == 0;
            if let Some(c) = self.check.as_mut() {
                c.push(tid, beg, end, 0, mapped)
                    .map_err(|m| io::Error::other(IndexPushError(m)))?;
            }
            w.push_index(tid, beg, end, mapped);
        }
        Ok(())
    }

    /// Flush and close; returns the finished index when one was built (`Err` holds the
    /// `hts_idx_push` error).
    pub fn finish(self) -> io::Result<Option<Result<HtsIdx, String>>> {
        match self.sink {
            Sink::Plain(mut w) => {
                w.flush()?;
                Ok(None)
            }
            Sink::Bgzf(w) => Ok(w.finish()?.index),
        }
    }
}

/// A stand-in for a record noodles cannot decode but htslib prints: POS or PNEXT below -1, or
/// the 256-byte read name `bam_read1` makes of an unterminated 255-character one. `None` when
/// the record decodes as it is.
fn stand_in(rec: &[u8]) -> Option<Vec<u8>> {
    let long = rec.l_read_name() > 255;
    if !long && rec.pos() >= -1 && rec.mpos() >= -1 {
        return None;
    }
    let mut v = Vec::with_capacity(rec.len());
    v.extend_from_slice(&rec[..32]);
    if long {
        v[8] = 2;
        v.extend_from_slice(b"x\0");
        v.extend_from_slice(&rec[32 + rec.l_read_name()..]);
    } else {
        v.extend_from_slice(&rec[32..]);
    }
    for at in [4, 24] {
        if i32::from_le_bytes([v[at], v[at + 1], v[at + 2], v[at + 3]]) < -1 {
            v[at..at + 4].copy_from_slice(&(-1i32).to_le_bytes());
        }
    }
    Some(v)
}

/// Put the real QNAME, POS and PNEXT (`sam_format1`: the name, `pos+1`, `mpos+1`) into a line
/// formatted from a [`stand_in`].
fn put_back_fields(line: &mut Vec<u8>, rec: &[u8]) {
    let mut fields: Vec<Vec<u8>> = line
        .splitn(9, |&b| b == b'\t')
        .map(<[u8]>::to_vec)
        .collect();
    if fields.len() < 9 {
        return;
    }
    fields[0] = rec.qname().to_vec();
    fields[3] = (rec.pos() as i64 + 1).to_string().into_bytes();
    fields[7] = (rec.mpos() as i64 + 1).to_string().into_bytes();
    *line = fields.join(&b'\t');
}
