//! collate's output: BAM and BGZF SAM through samx-core's [`RecordWriter`]; plain SAM formatted
//! straight from the raw records (`samx_core::raw::sam`, htslib's `sam_format1`), on worker
//! threads when there are any (the text is the same; lines are written in record order).

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::JoinHandle;

use samx_core::header::Header;
use samx_core::io::Output;
use samx_core::sort::RecordWriter;

/// Record bytes per formatting job.
const BATCH_BYTES: usize = if cfg!(test) { 4096 } else { 1 << 20 };

pub enum Out<'h> {
    Rec(Box<RecordWriter>),
    Sam(SamOut<'h>),
}

pub struct SamOut<'h> {
    /// The reference names, set with the header.
    refs: Vec<&'h [u8]>,
    threads: usize,
    /// The output while it is written on this thread (always, without threads).
    out: Option<Output>,
    line: Vec<u8>,
    pool: Option<Pool>,
}

type Done = (u64, Vec<u8>, Option<io::Error>);

struct Pool {
    /// Framed records (`u32` length + record) waiting for a job.
    batch: Vec<u8>,
    seq: u64,
    jobs: Option<SyncSender<(u64, Vec<u8>)>>,
    workers: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<io::Result<()>>>,
    /// Set by the writer thread at the first formatting or write error.
    failed: Arc<Mutex<Option<(io::ErrorKind, String)>>>,
    /// Jobs the writer thread has handled (written, or skipped after an error).
    progress: Arc<(Mutex<u64>, Condvar)>,
}

fn name_refs(names: &[Vec<u8>]) -> Vec<&[u8]> {
    names.iter().map(Vec::as_slice).collect()
}

fn format_batch(names: &[&[u8]], batch: &[u8], text: &mut Vec<u8>) -> io::Result<()> {
    let mut off = 0;
    while off + 4 <= batch.len() {
        let len = u32::from_le_bytes([batch[off], batch[off + 1], batch[off + 2], batch[off + 3]])
            as usize;
        samx_core::raw::sam::format_record(names, &batch[off + 4..off + 4 + len], text)?;
        off += 4 + len;
    }
    Ok(())
}

impl Pool {
    fn new(out: Output, names: &Arc<Vec<Vec<u8>>>, threads: usize) -> Self {
        let (jtx, jrx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        let (dtx, drx) = sync_channel::<Done>(threads * 2);
        let jrx = Arc::new(Mutex::new(jrx));
        let workers = (0..threads)
            .map(|_| {
                let jrx = Arc::clone(&jrx);
                let dtx = dtx.clone();
                let names = Arc::clone(names);
                std::thread::spawn(move || {
                    let refs = name_refs(&names);
                    loop {
                        let job = match jrx.lock() {
                            Ok(r) => r.recv(),
                            Err(_) => return,
                        };
                        let Ok((seq, batch)) = job else {
                            return;
                        };
                        let mut text = Vec::with_capacity(batch.len() * 2);
                        let err = format_batch(&refs, &batch, &mut text).err();
                        if dtx.send((seq, text, err)).is_err() {
                            return;
                        }
                    }
                })
            })
            .collect();
        drop(dtx);
        let failed = Arc::new(Mutex::new(None));
        let progress = Arc::new((Mutex::new(0u64), Condvar::new()));
        let f = Arc::clone(&failed);
        let pr = Arc::clone(&progress);
        let writer = std::thread::spawn(move || write_in_order(out, drx, &f, &pr));
        Self {
            batch: Vec::with_capacity(BATCH_BYTES + (1 << 16)),
            seq: 0,
            jobs: Some(jtx),
            workers,
            writer: Some(writer),
            failed,
            progress,
        }
    }

    /// Send what is batched and wait until the writer thread has handled every job, then report
    /// its first error. Called at the end of each bucket, so a failing record stops the merge
    /// loop in the same bucket as `sam_write1` would without threads.
    fn sync(&mut self) -> io::Result<()> {
        self.send()?;
        let (lock, cv) = &*self.progress;
        let mut done = lock
            .lock()
            .map_err(|_| io::Error::other("SAM writer failed"))?;
        while *done < self.seq {
            done = cv
                .wait(done)
                .map_err(|_| io::Error::other("SAM writer failed"))?;
        }
        drop(done);
        self.check()
    }

    fn check(&self) -> io::Result<()> {
        match self.failed.lock().as_deref() {
            Ok(None) => Ok(()),
            Ok(Some((kind, msg))) => Err(io::Error::new(*kind, msg.clone())),
            Err(_) => Err(io::Error::other("SAM writer failed")),
        }
    }

    fn send(&mut self) -> io::Result<()> {
        if self.batch.is_empty() {
            return Ok(());
        }
        let batch = std::mem::replace(&mut self.batch, Vec::with_capacity(BATCH_BYTES + (1 << 16)));
        let tx = self
            .jobs
            .as_ref()
            .ok_or_else(|| io::Error::other("SAM writer closed"))?;
        tx.send((self.seq, batch))
            .map_err(|_| io::Error::other("SAM formatting threads stopped"))?;
        self.seq += 1;
        Ok(())
    }

    fn finish(mut self) -> io::Result<()> {
        let sent = self.send();
        self.jobs = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        let written = match self.writer.take().map(JoinHandle::join) {
            Some(Ok(r)) => r,
            _ => Err(io::Error::other("SAM writer thread failed")),
        };
        sent.and(written)
    }
}

/// Write formatted jobs in sequence order and stop at the first error, keeping the text before
/// the failing record (`sam_write1` stops there).
fn write_in_order(
    mut out: Output,
    rx: Receiver<Done>,
    failed: &Mutex<Option<(io::ErrorKind, String)>>,
    progress: &(Mutex<u64>, Condvar),
) -> io::Result<()> {
    let mut next = 0u64;
    let mut held: BTreeMap<u64, (Vec<u8>, Option<io::Error>)> = BTreeMap::new();
    let mut err: Option<io::Error> = None;
    for (seq, text, e) in rx {
        held.insert(seq, (text, e));
        while let Some((text, e)) = held.remove(&next) {
            next += 1;
            if err.is_some() {
                continue;
            }
            if let Err(we) = out.write_all(&text) {
                err = Some(we);
            } else if let Some(fe) = e {
                err = Some(fe);
            }
            if let Some(e) = &err
                && let Ok(mut g) = failed.lock()
            {
                *g = Some((e.kind(), e.to_string()));
            }
        }
        if let Ok(mut d) = progress.0.lock() {
            *d = next;
        }
        progress.1.notify_all();
    }
    let flushed = out.flush();
    match err {
        Some(e) => Err(e),
        None => flushed,
    }
}

impl SamOut<'_> {
    /// `threads` > 0 formats on that many worker threads.
    pub fn new(out: Output, threads: usize) -> Self {
        Self {
            refs: Vec::new(),
            threads,
            out: Some(out),
            line: Vec::new(),
            pool: None,
        }
    }
}

impl<'h> Out<'h> {
    /// `sam_hdr_write`
    pub fn write_header(&mut self, header: &'h Header) -> io::Result<()> {
        match self {
            Out::Rec(w) => w.write_header(header),
            Out::Sam(s) => {
                let Some(w) = s.out.as_mut() else {
                    return Err(io::Error::other("SAM header written twice"));
                };
                w.write_all(header.text())?;
                s.refs = samx_core::raw::ref_names(header);
                if s.threads > 0
                    && let Some(w) = s.out.take()
                {
                    let names: Vec<Vec<u8>> = s.refs.iter().map(|n| n.to_vec()).collect();
                    s.pool = Some(Pool::new(w, &Arc::new(names), s.threads));
                }
                Ok(())
            }
        }
    }

    /// `sam_write1`
    pub fn write_record(&mut self, header: &Header, rec: &[u8]) -> io::Result<()> {
        match self {
            Out::Rec(w) => w.write_record(header, rec),
            Out::Sam(s) => {
                if let Some(p) = s.pool.as_mut() {
                    p.check()?;
                    p.batch.extend_from_slice(&(rec.len() as u32).to_le_bytes());
                    p.batch.extend_from_slice(rec);
                    if p.batch.len() >= BATCH_BYTES {
                        p.send()?;
                    }
                    return Ok(());
                }
                let Some(w) = s.out.as_mut() else {
                    return Err(io::Error::other("SAM output closed"));
                };
                s.line.clear();
                samx_core::raw::sam::format_record(&s.refs, rec, &mut s.line)?;
                w.write_all(&s.line)
            }
        }
    }

    /// Wait until every record written so far is formatted and written, and report the first
    /// error (a no-op without formatting threads).
    pub fn sync(&mut self) -> io::Result<()> {
        match self {
            Out::Sam(SamOut { pool: Some(p), .. }) => p.sync(),
            _ => Ok(()),
        }
    }

    /// `sam_close`
    pub fn finish(self) -> io::Result<()> {
        match self {
            Out::Rec(w) => w.finish().map(|_| ()),
            Out::Sam(s) => match (s.pool, s.out) {
                (Some(p), _) => p.finish(),
                (None, Some(mut w)) => w.flush(),
                (None, None) => Ok(()),
            },
        }
    }
}
