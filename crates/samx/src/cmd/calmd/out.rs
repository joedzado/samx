//! Record output for `calmd` and `addreplacerg`: plain SAM is formatted straight from the raw
//! record (`samx_core::raw::sam`, as `view` does); BAM and BGZF SAM go through
//! [`RecordWriter`] (BGZF on worker threads, `--write-index`).

use std::io::{self, Write};

use samx_core::cram_write::CramOptions;
use samx_core::header::Header;
use samx_core::index::HtsIdx;
use samx_core::io::Output;
use samx_core::sort::{OutKind, RecordWriter};

pub enum RecOut {
    Sam { w: Output, line: Vec<u8> },
    Rec(Box<RecordWriter>),
}

impl RecOut {
    pub fn new(out: Output, kind: OutKind, level: i32, threads: usize) -> Self {
        Self::open(out, kind, level, threads, None, "")
    }

    pub fn open(
        out: Output,
        kind: OutKind,
        level: i32,
        threads: usize,
        cram: Option<&CramOptions>,
        file_name: &str,
    ) -> Self {
        match kind {
            OutKind::Sam => RecOut::Sam {
                w: out,
                line: Vec::with_capacity(1024),
            },
            _ => RecOut::Rec(Box::new(RecordWriter::open(
                out, kind, level, threads, cram, file_name,
            ))),
        }
    }

    /// Whether samtools' thread pool is on (see [`RecordWriter::set_pool`]).
    pub fn set_pool(&mut self, pool: bool) {
        if let RecOut::Rec(w) = self {
            w.set_pool(pool);
        }
    }

    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        match self {
            RecOut::Sam { w, .. } => w.write_all(header.text()),
            RecOut::Rec(w) => w.write_header(header),
        }
    }

    /// `sam_idx_init`; `false` when it fails (plain SAM cannot be indexed).
    pub fn start_index(&mut self, header: &Header, min_shift: i32) -> bool {
        match self {
            RecOut::Sam { .. } => false,
            RecOut::Rec(w) => w.start_index(header, min_shift).is_ok(),
        }
    }

    /// `sam_idx_init` named `name` (`auto_index`): CRAM output writes a `.crai` there whatever
    /// `min_shift` says; the others as [`Self::start_index`].
    pub fn start_index_named(&mut self, header: &Header, min_shift: i32, name: &str) -> bool {
        match self {
            RecOut::Sam { .. } => false,
            RecOut::Rec(w) => w.start_index_named(header, min_shift, name).is_ok(),
        }
    }

    /// `sam_write1` for a record in written form; `names` are the reference names by id
    /// ([`samx_core::raw::ref_names`]).
    pub fn write_record(&mut self, header: &Header, names: &[&[u8]], rec: &[u8]) -> io::Result<()> {
        match self {
            RecOut::Sam { w, line } => {
                line.clear();
                samx_core::raw::sam::format_record(names, rec, line)?;
                w.write_all(line)
            }
            RecOut::Rec(w) => w.write_record(header, rec),
        }
    }

    pub fn finish(self) -> io::Result<Option<Result<HtsIdx, String>>> {
        match self {
            RecOut::Sam { mut w, .. } => {
                w.flush()?;
                Ok(None)
            }
            RecOut::Rec(w) => w.finish(),
        }
    }
}
