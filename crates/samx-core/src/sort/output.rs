//! Writing sorted records as BAM, SAM or BGZF-SAM, with an optional on-the-fly index.

use std::io::{self, Write};

use noodles::bam;
use noodles::sam::alignment::RecordBuf;

use super::bgzf_out::{BgzfWriter, IdxParams};
use super::record::{BAM_FUNMAP, RawRecord, endpos};
use crate::header::Header;
use crate::index::{HtsIdx, IdxFormat, adjust_csi_settings};
use crate::io::Output;

/// Output format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutKind {
    Sam,
    SamGz,
    Bam,
}

enum Sink {
    Plain(Output),
    Bgzf(Box<BgzfWriter>),
}

pub struct RecordWriter {
    kind: OutKind,
    sink: Sink,
    indexing: bool,
    line: Vec<u8>,
    framed: Vec<u8>,
    rb: RecordBuf,
}

impl RecordWriter {
    /// `level` is htslib's compression level (-1 = default); `threads` > 1 compresses on worker
    /// threads.
    pub fn new(out: Output, kind: OutKind, level: i32, threads: usize) -> Self {
        let sink = match kind {
            OutKind::Sam => Sink::Plain(out),
            OutKind::SamGz | OutKind::Bam => {
                Sink::Bgzf(Box::new(BgzfWriter::new(out, level, threads)))
            }
        };
        Self {
            kind,
            sink,
            indexing: false,
            line: Vec::new(),
            framed: Vec::new(),
            rb: RecordBuf::default(),
        }
    }

    /// `sam_hdr_write`.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        match (&mut self.sink, self.kind) {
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
    pub fn start_index(&mut self, header: &Header, min_shift: i32) -> Result<(), ()> {
        let Sink::Bgzf(w) = &mut self.sink else {
            return Err(());
        };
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
        w.start_index(IdxParams {
            fmt,
            n_refs,
            min_shift,
            n_lvls,
            amend: self.kind == OutKind::Bam,
        });
        self.indexing = true;
        Ok(())
    }

    /// `sam_write1` for a record in written form.
    pub fn write_record(&mut self, header: &Header, rec: &[u8]) -> io::Result<()> {
        match self.kind {
            OutKind::Bam => {
                let Sink::Bgzf(w) = &mut self.sink else {
                    unreachable!("BAM output is BGZF")
                };
                w.flush_try(4 + rec.len())?;
                w.write(&(rec.len() as u32).to_le_bytes())?;
                w.write(rec)?;
            }
            OutKind::Sam | OutKind::SamGz => {
                self.framed.clear();
                self.framed
                    .extend_from_slice(&(rec.len() as u32).to_le_bytes());
                self.framed.extend_from_slice(rec);
                let mut r = bam::io::Reader::from(&self.framed[..]);
                r.read_record_buf(header.parsed(), &mut self.rb)?;
                self.line.clear();
                crate::format::format_record(header, &self.rb, &mut self.line)?;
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
            w.push_index(
                rec.tid(),
                rec.pos() as i64,
                endpos(rec),
                rec.flag() & BAM_FUNMAP == 0,
            );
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
