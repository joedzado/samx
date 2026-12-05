//! CRAM records as raw BAM records: noodles-cram decodes each record, `encode_bam` (vendored
//! patch) writes its BAM bytes, and htslib's CRAM decode fix-ups are applied to the bytes. The
//! result is what [`crate::io::fill_cram_md`] gives on a converted `RecordBuf`, without building
//! one.

use std::collections::BTreeMap;
use std::io::{self, Read};
use std::panic::{self, AssertUnwindSafe};
use std::sync::{Mutex, mpsc};

use noodles::cram;
use noodles::cram::record::bam::BamScratch;
use noodles::{fasta, sam};

use crate::io::RefCache;
use crate::sort::record::{RawRecord, aux2i, aux2z};

const BAM_FPAIRED: u16 = 1;
const BAM_FUNMAP: u16 = 4;

/// Converts CRAM records to raw BAM records (see the module docs).
pub struct CramRaw<'a> {
    header: &'a sam::Header,
    repo: Option<&'a fasta::Repository>,
    n_targets: usize,
    core_only: bool,
    cache: RefCache,
    scratch: BamScratch,
    md: Vec<u8>,
    tail: Vec<u8>,
    rec: Vec<u8>,
}

impl<'a> CramRaw<'a> {
    /// `repo` is the reference for MD/NM (`None`: no MD/NM, as with minimal decoding);
    /// `core_only` leaves out names, sequences, qualities and tags (minimal decoding).
    pub fn new(
        header: &'a sam::Header,
        repo: Option<&'a fasta::Repository>,
        core_only: bool,
    ) -> Self {
        Self {
            header,
            repo,
            n_targets: header.reference_sequences().len(),
            core_only,
            cache: RefCache::default(),
            scratch: BamScratch::default(),
            md: Vec::new(),
            tail: Vec::new(),
            rec: Vec::new(),
        }
    }

    /// The raw BAM record for `record`.
    pub fn encode(&mut self, record: &cram::Record<'_>) -> io::Result<&[u8]> {
        record.encode_bam(&mut self.rec, &mut self.scratch, self.core_only)?;
        self.fixup()?;
        Ok(&self.rec)
    }

    fn fixup(&mut self) -> io::Result<()> {
        let rec = &mut self.rec;
        let (tid, mtid) = (rec.tid(), rec.mtid());
        if tid >= self.n_targets as i32 || mtid >= self.n_targets as i32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid reference sequence ID",
            ));
        }
        let flag = rec.flag();
        // htslib decodes the mate reference of an unpaired CRAM record as `*` (it keeps
        // PNEXT/TLEN).
        if flag & BAM_FPAIRED == 0 {
            rec[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        }
        // Unmapped CRAM records decode with MAPQ 0 (the MQ series is not stored for them).
        if flag & BAM_FUNMAP != 0 && rec[9] == 255 {
            rec[9] = 0;
        }
        let (Some(repo), Ok(tid)) = (self.repo, usize::try_from(tid)) else {
            return Ok(());
        };
        let Some(reference) = self.cache.get(self.header, repo, tid)? else {
            return Ok(());
        };
        fill_md(
            rec,
            &self.scratch,
            reference,
            self.header,
            &mut self.md,
            &mut self.tail,
        );
        Ok(())
    }
}

/// [`crate::cram_md::fill`] on raw bytes: drop `cF`, then add `MD`/`NM` (unless present or
/// `cF` says not to) after the stored tags, with a read group from the header moved after them.
fn fill_md(
    rec: &mut Vec<u8>,
    scratch: &BamScratch,
    reference: &[u8],
    header: &sam::Header,
    md: &mut Vec<u8>,
    tail: &mut Vec<u8>,
) {
    // An overflowing CIGAR's CG tag stays last (where `encode_bam` put it).
    tail.clear();
    if scratch.cigar.len() > 0xffff {
        let cg = rec.len() - (8 + 4 * scratch.cigar.len());
        tail.extend_from_slice(&rec[cg..]);
        rec.truncate(cg);
    }
    // The tags as `encode_bam` wrote them: no scan of the aux data needed.
    let fields = &scratch.fields;
    let len = rec.len();
    let range = |i: usize| (fields[i].1, fields.get(i + 1).map_or(len, |f| f.1));
    let cf_at = fields.iter().position(|f| f.0 == *b"cF");
    let cf_range = cf_at.map(range);
    let cf = cf_range.map_or(0, |(s, _)| aux2i(&rec[s + 2..]) as u32);
    let has_md = cf & 1 != 0 || fields.iter().any(|f| f.0 == *b"MD");
    let has_nm = cf & 2 != 0 || fields.iter().any(|f| f.0 == *b"NM");
    let flag = rec.flag();
    if (has_md && has_nm) || flag & BAM_FUNMAP != 0 || rec.l_seq() == 0 || rec.pos() < 0 {
        if let Some((s, e)) = cf_range {
            rec.drain(s..e);
        }
        rec.extend_from_slice(tail);
        return;
    }

    let seq = &scratch.seq[..];
    let mut rpos = rec.pos() as usize;
    let mut qpos = 0usize;
    md.clear();
    let mut dist: u32 = 0;
    let mut nm: u64 = 0;
    let rbase = |i: usize| reference.get(i).map(|b| b.to_ascii_uppercase());
    for &w in &scratch.cigar {
        let len = (w >> 4) as usize;
        match w & 0xf {
            0 | 7 | 8 => {
                // Fast path: the whole op matches the reference (the common case).
                if let (Some(q), Some(r)) =
                    (seq.get(qpos..qpos + len), reference.get(rpos..rpos + len))
                    && (q == r || q.eq_ignore_ascii_case(r))
                {
                    dist += len as u32;
                } else {
                    let mut k = 0;
                    while k < len {
                        // Identical bytes match; skip them a word at a time.
                        let q = seq.get(qpos + k..).unwrap_or_default();
                        let r = reference.get(rpos + k..).unwrap_or_default();
                        let n = (len - k).min(q.len()).min(r.len());
                        let same = common_prefix(&q[..n], &r[..n]);
                        dist += same as u32;
                        k += same;
                        if k >= len {
                            break;
                        }
                        let q = seq.get(qpos + k).map(|b| b.to_ascii_uppercase());
                        match (q, rbase(rpos + k)) {
                            (Some(q), Some(r)) if q == r => dist += 1,
                            (_, Some(r)) => {
                                push_u32(md, dist);
                                md.push(r);
                                dist = 0;
                                nm += 1;
                            }
                            (_, None) => dist += 1,
                        }
                        k += 1;
                    }
                }
                qpos += len;
                rpos += len;
            }
            1 => {
                qpos += len;
                nm += len as u64;
            }
            4 => qpos += len,
            2 => {
                push_u32(md, dist);
                md.push(b'^');
                for k in 0..len {
                    md.push(rbase(rpos + k).unwrap_or(b'N'));
                }
                dist = 0;
                nm += len as u64;
                rpos += len;
            }
            3 => rpos += len,
            _ => {}
        }
    }
    push_u32(md, dist);

    // The read group decoded from the CRAM RG data series comes last; htslib adds it after the
    // generated MD/NM. An RG naming a read group missing from the header was stored as a plain
    // tag, so it stays before MD/NM. "Last" is after dropping `cF`.
    let rg_range = (0..fields.len())
        .rev()
        .find(|&i| Some(i) != cf_at)
        .map(range)
        .filter(|&(s, e)| {
            rec[s..s + 2] == *b"RG"
                && rec[s + 2] == b'Z'
                && aux2z(&rec[s + 2..e])
                    .is_some_and(|id| header.read_groups().keys().any(|k| k.as_slice() == id))
        });
    // Keep RG's bytes after the CG tail in `tail`, drop cF and RG (the later range first),
    // then append MD, NM, RG and CG.
    let cg_len = tail.len();
    if let Some((s, e)) = rg_range {
        tail.extend_from_slice(&rec[s..e]);
    }
    let mut cut = [cf_range, rg_range];
    cut.sort_by_key(|r| std::cmp::Reverse(r.map(|(s, _)| s)));
    for (s, e) in cut.into_iter().flatten() {
        rec.drain(s..e);
    }
    if !has_md {
        rec.extend_from_slice(b"MDZ");
        rec.extend_from_slice(md);
        rec.push(0);
    }
    if !has_nm {
        // htslib stores NM with the smallest integer type that fits; SAM prints `i` anyway.
        rec.extend_from_slice(b"NM");
        if nm <= u64::from(u8::MAX) {
            rec.push(b'C');
            rec.push(nm as u8);
        } else if nm <= u64::from(u16::MAX) {
            rec.push(b'S');
            rec.extend_from_slice(&(nm as u16).to_le_bytes());
        } else {
            rec.push(b'I');
            rec.extend_from_slice(&(nm as u32).to_le_bytes());
        }
    }
    rec.extend_from_slice(&tail[cg_len..]);
    rec.extend_from_slice(&tail[..cg_len]);
}

/// The length of the common prefix of `a` and `b` (equal lengths), compared 8 bytes at a time.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    let n = a.len().min(b.len());
    let (wa, _) = a[..n].as_chunks::<8>();
    let (wb, _) = b[..n].as_chunks::<8>();
    let mut i = 0;
    for (x, y) in wa.iter().zip(wb) {
        let d = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if d != 0 {
            return i + (d.trailing_zeros() / 8) as usize;
        }
        i += 8;
    }
    while i < n && a[i] == b[i] {
        i += 1;
    }
    i
}

/// Append the decimal digits of `n`.
/// One container's records as raw BAM records (concatenated; `ends[i]` is where record `i`
/// ends), and the error that stopped decoding it, if any.
#[derive(Default)]
struct Batch {
    recs: Vec<u8>,
    ends: Vec<usize>,
    err: Option<io::Error>,
}

/// What the decode threads need: the header, the reference for MD/NM (`repo`) and for slice
/// decoding (`decode_repo`), minimal decoding, and how many threads.
pub(crate) struct Threads<'a> {
    pub header: &'a sam::Header,
    pub repo: Option<&'a fasta::Repository>,
    pub decode_repo: &'a fasta::Repository,
    pub minimal: bool,
    pub workers: usize,
}

/// [`crate::io::AlignmentReader::for_each_raw_cram`] with containers decoded on worker
/// threads.
pub(crate) fn for_each_threaded<R, F>(
    reader: &mut cram::io::Reader<R>,
    header: &sam::Header,
    repo: Option<&fasta::Repository>,
    minimal: bool,
    workers: usize,
    f: F,
) -> io::Result<bool>
where
    R: Read,
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    let decode_repo = reader.reference_sequence_repository().clone();
    let t = Threads {
        header,
        repo,
        decode_repo: &decode_repo,
        minimal,
        workers,
    };
    for_each_threaded_with(
        &t,
        |c| reader.read_container(c).map(|n| (n != 0).then_some(())),
        &|_, _| true,
        &|_, _| true,
        f,
    )
}

/// The threaded loop. `next` reads the next container (in the order a sequential loop would
/// visit them) with a value `Q` that goes with it, or `None` at the end. A worker encodes the
/// records `pre` keeps and passes on the raw records `post` keeps. This thread passes them to
/// `f` in container order, so what `f` sees and the error returned are those of the sequential
/// loop: a container's decode error comes after its records decoded before it, and a read error
/// after every container before it. Reading runs a few containers ahead of `f`.
pub(crate) fn for_each_threaded_with<Q, N, P, K, F>(
    t: &Threads<'_>,
    next: N,
    pre: &P,
    post: &K,
    f: F,
) -> io::Result<bool>
where
    Q: Send,
    N: FnMut(&mut cram::io::reader::Container) -> io::Result<Option<Q>>,
    P: Fn(&Q, &cram::Record<'_>) -> bool + Sync,
    K: Fn(&Q, &[u8]) -> bool + Sync,
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    let (job_tx, job_rx) = mpsc::channel::<(usize, cram::io::reader::Container, Q)>();
    let (done_tx, done_rx) = mpsc::channel();
    let job_rx = Mutex::new(job_rx);

    std::thread::scope(|s| {
        for _ in 0..t.workers.max(1) {
            let done_tx = done_tx.clone();
            let job_rx = &job_rx;
            s.spawn(move || {
                let mut conv = CramRaw::new(t.header, t.repo, t.minimal);
                loop {
                    let job = job_rx.lock().expect("unpoisoned").recv();
                    let Ok((i, container, q)) = job else { break };
                    let mut batch = Batch::default();
                    let result = panic::catch_unwind(AssertUnwindSafe(|| {
                        cram::io::reader::visit_container_with(
                            t.header,
                            &container,
                            t.decode_repo,
                            t.minimal,
                            &mut |rec| {
                                if pre(&q, rec) {
                                    let raw = conv.encode(rec)?;
                                    if post(&q, raw) {
                                        batch.recs.extend_from_slice(raw);
                                        batch.ends.push(batch.recs.len());
                                    }
                                }
                                Ok(true)
                            },
                        )
                    }));
                    match result {
                        Ok(r) => batch.err = r.err(),
                        Err(p) => {
                            // Unblock the reading thread (it stops on this error), then let the
                            // scope re-raise the panic, as the sequential loop would panic.
                            let failed = Batch {
                                err: Some(io::Error::other("CRAM decode thread panicked")),
                                ..Batch::default()
                            };
                            let _ = done_tx.send((i, container, failed));
                            panic::resume_unwind(p);
                        }
                    }
                    if done_tx.send((i, container, batch)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(done_tx);
        // `job_tx` is dropped when this returns, which ends the workers.
        run_in_order(next, job_tx, &done_rx, 2 * t.workers.max(1), f)
    })
}

type Job<Q> = (usize, cram::io::reader::Container, Q);

/// The reading and in-order side of [`for_each_threaded_with`]: at most `ahead` containers are
/// being decoded at once.
fn run_in_order<Q, N, F>(
    mut next_container: N,
    job_tx: mpsc::Sender<Job<Q>>,
    done_rx: &mpsc::Receiver<(usize, cram::io::reader::Container, Batch)>,
    ahead: usize,
    mut f: F,
) -> io::Result<bool>
where
    N: FnMut(&mut cram::io::reader::Container) -> io::Result<Option<Q>>,
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    let mut spare: Vec<cram::io::reader::Container> = Vec::new();
    let mut ready = BTreeMap::new();
    let (mut sent, mut next) = (0, 0);
    let mut read_err = None;
    let mut eof = false;
    loop {
        while !eof && read_err.is_none() && sent - next < ahead {
            let mut container = spare.pop().unwrap_or_default();
            match next_container(&mut container) {
                Ok(None) => eof = true,
                Ok(Some(q)) => {
                    if job_tx.send((sent, container, q)).is_err() {
                        return Err(io::Error::other("CRAM decode thread failed"));
                    }
                    sent += 1;
                }
                Err(e) => read_err = Some(e),
            }
        }
        if next == sent {
            break;
        }
        let batch = loop {
            if let Some(b) = ready.remove(&next) {
                break b;
            }
            let Ok((i, container, b)) = done_rx.recv() else {
                return Err(io::Error::other("CRAM decode thread failed"));
            };
            spare.push(container);
            ready.insert(i, b);
        };
        next += 1;
        let Batch { recs, ends, err } = batch;
        let mut start = 0;
        for end in ends {
            if !f(&recs[start..end])? {
                return Ok(false);
            }
            start = end;
        }
        if let Some(e) = err {
            return Err(e);
        }
    }
    read_err.map_or(Ok(true), Err)
}

fn push_u32(out: &mut Vec<u8>, n: u32) {
    super::sam::push_u64(out, u64::from(n));
}

#[cfg(test)]
mod tests {
    use super::common_prefix;

    #[test]
    fn common_prefix_matches_bytewise() {
        let a = b"ACGTACGTACGTACGTACGTAC";
        for i in 0..=a.len() {
            for j in 0..a.len() {
                let mut b = a.to_vec();
                b[j] ^= 0x20;
                let n = i.min(b.len());
                let want = (0..n).find(|&k| a[k] != b[k]).unwrap_or(n);
                assert_eq!(common_prefix(&a[..n], &b[..n]), want, "{i} {j}");
            }
        }
    }
}
