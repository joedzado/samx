//! BGZF reading and writing with htslib's exact semantics.
//!
//! * [`Reader`] reports `bgzf_tell` virtual offsets the way htslib does: when a read ends exactly
//!   at the end of a block the offset moves to the start of the next block, empty blocks are
//!   skipped, and reaching EOF leaves the offset where the last data ended. Index chunk
//!   boundaries are these offsets, so they must match.
//! * [`compress`] writes BGZF the way `bgzf_write` + `bgzf_close` do in a single thread with
//!   htslib's default level (6, which htslib maps to libdeflate level 7).

use std::collections::VecDeque;
use std::io::{self, BufRead, Read, Seek, SeekFrom};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use super::deflate::{Compressor, Decompressor, crc32};

const BLOCK_HEADER_LENGTH: usize = 18;
const BLOCK_FOOTER_LENGTH: usize = 8;
/// `BGZF_MAX_BLOCK_SIZE`
const MAX_BLOCK_SIZE: usize = 0x10000;
/// `BGZF_BLOCK_SIZE`: uncompressed bytes per written block.
const BLOCK_SIZE: usize = 0xff00;
/// Upper bound on inflate threads; more only costs memory.
const MAX_THREADS: i32 = 64;
const MAGIC: &[u8; 16] = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00";
pub const EOF_BLOCK: &[u8; 28] = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00";

/// htslib `check_header`: `Some(true)` for a BGZF block header, `Some(false)` for plain gzip,
/// `None` when not gzip at all.
pub fn check_header(h: &[u8]) -> Option<bool> {
    if h.len() < 3 || h[0] != 31 || h[1] != 139 || h[2] != 8 {
        return None;
    }
    Some(
        h.len() >= BLOCK_HEADER_LENGTH
            && h[3] & 4 != 0
            && u16::from_le_bytes([h[10], h[11]]) == 6
            && h[12] == b'B'
            && h[13] == b'C'
            && u16::from_le_bytes([h[14], h[15]]) == 2,
    )
}

fn bgzf_err(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Read until `buf` is full or EOF; returns the count.
pub fn read_full<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// Read one raw BGZF block that starts at compressed offset `address` into `out`; returns its
/// length, or 0 at a clean EOF. Errors match `bgzf_read_block`.
fn read_raw_block<R: Read>(r: &mut R, address: u64, out: &mut [u8]) -> io::Result<usize> {
    let mut header = [0u8; BLOCK_HEADER_LENGTH];
    let count = read_full(r, &mut header)?;
    if count == 0 {
        return Ok(0);
    }
    if count != BLOCK_HEADER_LENGTH || check_header(&header) != Some(true) {
        let what = if count == BLOCK_HEADER_LENGTH && check_header(&header).is_none() {
            "Invalid"
        } else if count == BLOCK_HEADER_LENGTH {
            "Non-BGZF (plain gzip)"
        } else {
            "Failed to read"
        };
        return Err(bgzf_err(format!(
            "[E::bgzf_read_block] {what} BGZF header at offset {address}"
        )));
    }
    let block_length = u16::from_le_bytes([header[16], header[17]]) as usize + 1;
    if block_length < BLOCK_HEADER_LENGTH {
        return Err(bgzf_err(format!(
            "[E::bgzf_read_block] Invalid BGZF block length at offset {address}"
        )));
    }
    out[..BLOCK_HEADER_LENGTH].copy_from_slice(&header);
    let remaining = block_length - BLOCK_HEADER_LENGTH;
    let got = read_full(r, &mut out[BLOCK_HEADER_LENGTH..block_length])?;
    if got != remaining {
        return Err(bgzf_err(format!(
            "[E::bgzf_read_block] Failed to read BGZF block data at offset \
             {address} expected {remaining} bytes; hread returned {got}"
        )));
    }
    Ok(block_length)
}

/// Inflate a whole raw block (header included) into `out` and check its CRC; returns the
/// uncompressed length.
fn inflate_block(
    decomp: &mut Decompressor,
    block: &[u8],
    out: &mut [u8],
    address: u64,
) -> io::Result<usize> {
    // As in htslib the CRC is read 8 bytes before the end even for a (bogus) block shorter than
    // header + footer; `read_raw_block` guarantees at least the 18 header bytes.
    let n = block.len();
    let expected_crc = u32::from_le_bytes([block[n - 8], block[n - 7], block[n - 6], block[n - 5]]);
    let Some(count) = decomp.deflate_decompress(&block[BLOCK_HEADER_LENGTH..n], out) else {
        return Err(bgzf_err(format!(
            "[E::bgzf_uncompress] Inflate operation failed for block at offset {address}"
        )));
    };
    if crc32(&out[..count]) != expected_crc {
        return Err(bgzf_err(
            "[E::bgzf_uncompress] CRC32 checksum mismatch".into(),
        ));
    }
    Ok(count)
}

/// A block-sized buffer (compressed or inflated), recycled through [`Pool`].
type Buf = Box<[u8; MAX_BLOCK_SIZE]>;

fn new_buf() -> Buf {
    // `vec!` of zeros is a calloc: the pages are zeroed lazily, not written here.
    vec![0u8; MAX_BLOCK_SIZE]
        .into_boxed_slice()
        .try_into()
        .expect("MAX_BLOCK_SIZE bytes")
}

/// Buffers shared by the reading thread and the inflate workers, so the threaded reader neither
/// allocates nor copies whole blocks: compressed blocks are read straight into a pooled buffer,
/// and an inflated block is swapped into the reader rather than copied.
#[derive(Clone, Default)]
struct Pool(Arc<Mutex<Vec<Buf>>>);

impl Pool {
    fn get(&self) -> Buf {
        self.0
            .lock()
            .ok()
            .and_then(|mut v| v.pop())
            .unwrap_or_else(new_buf)
    }

    fn put(&self, b: Buf) {
        if let Ok(mut v) = self.0.lock() {
            v.push(b);
        }
    }
}

/// One decoded block, or how the stream ended, in file order.
enum Item {
    /// `data[..len]` is the block's content.
    Block {
        start: u64,
        end: u64,
        data: Buf,
        len: usize,
    },
    Eof,
    Err(io::Error),
}

/// Raw blocks (address, buffer, length) and where to send them inflated.
type Job = (Vec<(u64, Buf, usize)>, mpsc::Sender<Vec<Item>>);

/// Blocks per job handed to a worker.
const BATCH_BLOCKS: usize = 16;

/// Parallel inflation for `-@`: the caller's thread reads raw blocks in order and hands batches
/// to worker threads; decoded batches are consumed strictly in file order, so offsets and the
/// first error reported are the same as on the single-threaded path.
struct Pipeline {
    jobs: Option<mpsc::Sender<Job>>,
    workers: Vec<thread::JoinHandle<()>>,
    inflight: VecDeque<mpsc::Receiver<Vec<Item>>>,
    ready: VecDeque<Item>,
    /// How the raw stream ended (EOF or a read error), delivered after every pending batch.
    tail: Option<Item>,
    raw_done: bool,
    raw_pos: u64,
    max_inflight: usize,
    pool: Pool,
}

impl Pipeline {
    fn new(threads: usize) -> Option<Self> {
        let (tx, rx) = mpsc::channel::<Job>();
        let rx = Arc::new(Mutex::new(rx));
        let pool = Pool::default();
        let workers: Vec<_> = (0..threads)
            .filter_map(|i| {
                let rx = Arc::clone(&rx);
                let pool = pool.clone();
                thread::Builder::new()
                    .name(format!("bgzf-inflate-{i}"))
                    .spawn(move || worker(&rx, &pool))
                    .ok()
            })
            .collect();
        if workers.is_empty() {
            return None;
        }
        let max_inflight = (workers.len() * 2).min(32);
        Some(Self {
            jobs: Some(tx),
            workers,
            inflight: VecDeque::new(),
            ready: VecDeque::new(),
            tail: None,
            raw_done: false,
            raw_pos: 0,
            max_inflight,
            pool,
        })
    }

    fn submit<R: Read>(&mut self, inner: &mut R) {
        let mut blocks = Vec::with_capacity(BATCH_BLOCKS);
        while blocks.len() < BATCH_BLOCKS {
            let mut buf = self.pool.get();
            match read_raw_block(inner, self.raw_pos, &mut buf[..]) {
                Ok(0) => {
                    self.pool.put(buf);
                    self.raw_done = true;
                    self.tail = Some(Item::Eof);
                    break;
                }
                Ok(n) => {
                    blocks.push((self.raw_pos, buf, n));
                    self.raw_pos += n as u64;
                }
                Err(e) => {
                    self.pool.put(buf);
                    self.raw_done = true;
                    self.tail = Some(Item::Err(e));
                    break;
                }
            }
        }
        if blocks.is_empty() {
            return;
        }
        let (tx, rx) = mpsc::channel();
        let sent = self
            .jobs
            .as_ref()
            .is_some_and(|j| j.send((blocks, tx)).is_ok());
        if sent {
            self.inflight.push_back(rx);
        } else {
            self.raw_done = true;
            self.tail = Some(Item::Err(io::Error::other("BGZF worker threads stopped")));
        }
    }

    fn next_item<R: Read>(&mut self, inner: &mut R) -> Item {
        loop {
            if let Some(item) = self.ready.pop_front() {
                return item;
            }
            while !self.raw_done && self.inflight.len() < self.max_inflight {
                self.submit(inner);
            }
            if let Some(rx) = self.inflight.pop_front() {
                match rx.recv() {
                    Ok(items) => self.ready.extend(items),
                    Err(_) => return Item::Err(io::Error::other("BGZF worker thread failed")),
                }
                continue;
            }
            return self.tail.take().unwrap_or(Item::Eof);
        }
    }
}

fn worker(rx: &Mutex<mpsc::Receiver<Job>>, pool: &Pool) {
    let mut decomp = Decompressor::new();
    loop {
        let job = match rx.lock() {
            Ok(guard) => guard.recv(),
            Err(_) => return,
        };
        let Ok((blocks, reply)) = job else { return };
        let mut items = Vec::with_capacity(blocks.len());
        let mut blocks = blocks.into_iter();
        for (start, raw, n) in blocks.by_ref() {
            let mut data = pool.get();
            let r = inflate_block(&mut decomp, &raw[..n], &mut data[..], start);
            pool.put(raw);
            match r {
                Ok(len) => {
                    let end = start + n as u64;
                    items.push(Item::Block {
                        start,
                        end,
                        data,
                        len,
                    });
                }
                Err(e) => {
                    pool.put(data);
                    items.push(Item::Err(e));
                    break;
                }
            }
        }
        for (_, raw, _) in blocks {
            pool.put(raw);
        }
        let _ = reply.send(items);
    }
}

impl Drop for Pipeline {
    fn drop(&mut self) {
        self.jobs = None; // the workers exit once the queue is empty
        self.inflight.clear();
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

/// A BGZF reader with htslib's virtual-offset bookkeeping.
pub struct Reader<R> {
    inner: R,
    /// Compressed bytes consumed from `inner` (`htell`).
    htell: u64,
    block_address: u64,
    block_offset: usize,
    block_length: usize,
    data: Box<[u8; MAX_BLOCK_SIZE]>,
    cblock: Box<[u8; MAX_BLOCK_SIZE]>,
    decomp: Decompressor,
    /// Whether the most recently read block was empty (an EOF marker).
    pub last_block_eof: bool,
    /// Uncompressed bytes consumed so far.
    upos: u64,
    pipeline: Option<Pipeline>,
}

impl<R: Read> Reader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            htell: 0,
            block_address: 0,
            block_offset: 0,
            block_length: 0,
            data: Box::new([0; MAX_BLOCK_SIZE]),
            cblock: Box::new([0; MAX_BLOCK_SIZE]),
            decomp: Decompressor::new(),
            last_block_eof: false,
            upos: 0,
            pipeline: None,
        }
    }

    /// Like [`Reader::new`], inflating blocks on `threads` worker threads (`-@`). Offsets and
    /// errors are identical to the single-threaded reader.
    pub fn with_threads(inner: R, threads: i32) -> Self {
        let mut r = Self::new(inner);
        if threads > 0 {
            r.pipeline = Pipeline::new(threads.min(MAX_THREADS) as usize);
        }
        r
    }

    /// Uncompressed bytes consumed so far.
    pub fn upos(&self) -> u64 {
        self.upos
    }

    /// The unread rest of the current block (empty when it is used up; [`Self::peek`] loads the
    /// next one).
    pub fn block_rest(&self) -> &[u8] {
        &self.data[self.block_offset..self.block_length]
    }

    /// Consume `n` bytes of [`Self::block_rest`] (at most what is left), moving the offsets as a
    /// read of those bytes would.
    pub fn consume_block(&mut self, n: usize) {
        self.consume_in_block(n);
    }

    /// Copy the start of the unread data of the current (or next) block into `buf` without
    /// consuming it.
    pub fn peek_into(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.peek()?.is_none() {
            return Ok(0);
        }
        let avail = &self.data[self.block_offset..self.block_length];
        let n = avail.len().min(buf.len());
        buf[..n].copy_from_slice(&avail[..n]);
        Ok(n)
    }

    /// `bgzf_tell`
    pub fn tell(&self) -> u64 {
        (self.block_address << 16) | (self.block_offset as u64 & 0xffff)
    }

    /// `bgzf_read_block`: load the next non-empty block; at EOF `block_length` becomes 0 and the
    /// address is left alone.
    fn read_block(&mut self) -> io::Result<()> {
        if let Some(pipe) = self.pipeline.as_mut() {
            loop {
                match pipe.next_item(&mut self.inner) {
                    Item::Eof => {
                        self.block_length = 0;
                        return Ok(());
                    }
                    Item::Err(e) => return Err(e),
                    Item::Block {
                        start,
                        end,
                        data,
                        len,
                    } => {
                        self.htell = end;
                        self.last_block_eof = len == 0;
                        if len == 0 {
                            pipe.pool.put(data);
                        } else {
                            pipe.pool.put(std::mem::replace(&mut self.data, data));
                            self.block_offset = 0;
                            self.block_address = start;
                            self.block_length = len;
                            return Ok(());
                        }
                    }
                }
            }
        }
        loop {
            let block_address = self.htell;
            let block_length =
                read_raw_block(&mut self.inner, block_address, &mut self.cblock[..])?;
            if block_length == 0 {
                self.block_length = 0;
                return Ok(());
            }
            self.htell += block_length as u64;
            let count = inflate_block(
                &mut self.decomp,
                &self.cblock[..block_length],
                &mut self.data[..],
                block_address,
            )?;
            self.last_block_eof = count == 0;
            if count != 0 {
                self.block_offset = 0;
                self.block_address = block_address;
                self.block_length = count;
                return Ok(());
            }
            // an empty block: try the next one
        }
    }

    /// `bgzf_read`: fill `buf` as far as possible; a short count means EOF.
    pub fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut done = 0;
        while done < buf.len() {
            let mut available = self.block_length - self.block_offset;
            if available == 0 {
                self.read_block()?;
                available = self.block_length - self.block_offset;
                if available == 0 {
                    break; // EOF
                }
            }
            let n = (buf.len() - done).min(available);
            buf[done..done + n]
                .copy_from_slice(&self.data[self.block_offset..self.block_offset + n]);
            self.block_offset += n;
            self.upos += n as u64;
            done += n;
            if self.block_offset == self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            }
        }
        Ok(done)
    }

    /// Skip `n` bytes like a `bgzf_read` into a scratch buffer; returns how many were skipped.
    pub fn skip(&mut self, mut n: u64) -> io::Result<u64> {
        let mut scratch = [0u8; 4096];
        let mut done = 0;
        while n > 0 {
            let want = n.min(scratch.len() as u64) as usize;
            let got = self.read(&mut scratch[..want])?;
            done += got as u64;
            if got < want {
                break;
            }
            n -= got as u64;
        }
        Ok(done)
    }

    /// `bgzf_peek`: next byte without consuming it, `None` at EOF.
    pub fn peek(&mut self) -> io::Result<Option<u8>> {
        if self.block_offset >= self.block_length {
            self.read_block()?;
            if self.block_length == 0 {
                return Ok(None);
            }
        }
        Ok(Some(self.data[self.block_offset]))
    }

    /// `bgzf_getline` with `\n`: the line (without `\n`, and without a trailing `\r`) is put in
    /// `line`. Returns `false` at EOF with nothing read.
    pub fn getline(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        let mut any = false;
        loop {
            if self.block_offset >= self.block_length {
                self.read_block()?;
                if self.block_length == 0 {
                    break;
                }
            }
            any = true;
            let avail = &self.data[self.block_offset..self.block_length];
            let (take, found) = match avail.iter().position(|&b| b == b'\n') {
                Some(i) => (i, true),
                None => (avail.len(), false),
            };
            line.extend_from_slice(&avail[..take]);
            self.block_offset += take + usize::from(found);
            self.upos += (take + usize::from(found)) as u64;
            if self.block_offset >= self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            }
            if found {
                break;
            }
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        Ok(any)
    }
}

impl<R: Read> Reader<R> {
    /// Advance past `n` bytes of the current block (`BufRead::consume`), moving to the next
    /// block's address at the block end exactly like [`Reader::read`].
    fn consume_in_block(&mut self, n: usize) {
        let n = n.min(self.block_length - self.block_offset);
        self.block_offset += n;
        self.upos += n as u64;
        if self.block_length != 0 && self.block_offset == self.block_length {
            self.block_address = self.htell;
            self.block_offset = 0;
            self.block_length = 0;
        }
    }
}

impl<R: Read> Read for Reader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        Reader::read(self, buf)
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        // Fast path: the whole request is inside the current block.
        let avail = self.block_length - self.block_offset;
        if buf.len() <= avail {
            buf.copy_from_slice(&self.data[self.block_offset..self.block_offset + buf.len()]);
            self.consume_in_block(buf.len());
            return Ok(());
        }
        if Reader::read(self, buf)? == buf.len() {
            Ok(())
        } else {
            Err(io::Error::from(io::ErrorKind::UnexpectedEof))
        }
    }
}

impl<R: Read> BufRead for Reader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.block_offset >= self.block_length {
            self.read_block()?;
        }
        Ok(&self.data[self.block_offset..self.block_length])
    }

    fn consume(&mut self, n: usize) {
        self.consume_in_block(n);
    }
}

impl<R: Read + Seek> Reader<R> {
    /// `bgzf_seek` to a virtual offset (compressed block address << 16 | offset in block).
    /// A multithreaded reader restarts its read-ahead from the new address.
    pub fn seek_virtual(&mut self, voffset: u64) -> io::Result<()> {
        let address = voffset >> 16;
        let offset = (voffset & 0xffff) as usize;
        let threads = self.pipeline.as_ref().map(|p| p.workers.len());
        self.pipeline = None;
        self.inner.seek(SeekFrom::Start(address))?;
        self.htell = address;
        self.block_address = address;
        self.block_offset = 0;
        self.block_length = 0;
        if let Some(n) = threads {
            self.pipeline = Pipeline::new(n);
            if let Some(p) = self.pipeline.as_mut() {
                p.raw_pos = address;
            }
        }
        if offset > 0 {
            self.read_block()?;
            if offset > self.block_length {
                return Err(bgzf_err(format!(
                    "[E::bgzf_seek] offset {offset} is past the end of the block at {address}"
                )));
            }
            self.block_offset = offset;
        }
        Ok(())
    }
}

/// BGZF-compress `data` as htslib's `bgzf_open(fn, "w")`, `bgzf_write`, `bgzf_close` do:
/// 0xff00-byte blocks at libdeflate level 7, then the EOF marker block.
pub fn compress(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(data.len() / 2 + 64);
    let mut comp = Compressor::new(7);
    let mut block = vec![0u8; MAX_BLOCK_SIZE];
    for chunk in data.chunks(BLOCK_SIZE) {
        let avail = MAX_BLOCK_SIZE - BLOCK_HEADER_LENGTH - BLOCK_FOOTER_LENGTH;
        let Some(clen) = comp.deflate_compress(
            chunk,
            &mut block[BLOCK_HEADER_LENGTH..BLOCK_HEADER_LENGTH + avail],
        ) else {
            return Err(io::Error::other(
                "[E::bgzf_compress] Call to libdeflate_deflate_compress failed",
            ));
        };
        let dlen = clen + BLOCK_HEADER_LENGTH + BLOCK_FOOTER_LENGTH;
        block[..16].copy_from_slice(MAGIC);
        block[16..18].copy_from_slice(&((dlen - 1) as u16).to_le_bytes());
        block[dlen - 8..dlen - 4].copy_from_slice(&crc32(chunk).to_le_bytes());
        block[dlen - 4..dlen].copy_from_slice(&(chunk.len() as u32).to_le_bytes());
        out.extend_from_slice(&block[..dlen]);
    }
    out.extend_from_slice(EOF_BLOCK);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_and_tell() {
        let data: Vec<u8> = (0..200_000u32).map(|i| (i % 251) as u8).collect();
        let z = compress(&data).unwrap();
        assert!(z.ends_with(EOF_BLOCK));
        let mut r = Reader::new(&z[..]);
        let mut buf = vec![0u8; BLOCK_SIZE];
        assert_eq!(r.read(&mut buf).unwrap(), BLOCK_SIZE);
        // A read ending at a block end moves to the next block's start.
        let first_len = u16::from_le_bytes([z[16], z[17]]) as u64 + 1;
        assert_eq!(r.tell(), first_len << 16);
        let mut rest = Vec::new();
        let mut tmp = [0u8; 1000];
        loop {
            let n = r.read(&mut tmp).unwrap();
            rest.extend_from_slice(&tmp[..n]);
            if n < tmp.len() {
                break;
            }
        }
        assert_eq!(buf.len() + rest.len(), data.len());
        // At EOF the offset stays at the EOF marker block.
        assert_eq!(r.tell(), ((z.len() - EOF_BLOCK.len()) as u64) << 16);
    }

    /// Read everything in uneven pieces, recording each `tell()` and the final result.
    fn trace(z: &[u8], threads: i32) -> (Vec<u64>, Vec<u8>, Result<(), String>) {
        let mut r = Reader::with_threads(z, threads);
        let mut tells = Vec::new();
        let mut out = Vec::new();
        let mut buf = vec![0u8; 70_000];
        let mut step = 1usize;
        loop {
            step = (step * 7919 + 13) % buf.len() + 1;
            match r.read(&mut buf[..step]) {
                Ok(n) => {
                    out.extend_from_slice(&buf[..n]);
                    tells.push(r.tell());
                    if n < step {
                        return (tells, out, Ok(()));
                    }
                }
                Err(e) => return (tells, out, Err(e.to_string())),
            }
        }
    }

    #[test]
    fn threaded_reader_matches_serial() {
        let data: Vec<u8> = (0..3_000_000u32)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 27) as u8)
            .collect();
        let z = compress(&data).unwrap();
        let serial = trace(&z, 0);
        assert_eq!(serial.1, data);
        assert_eq!(serial.2, Ok(()));
        for threads in [1, 3, 8] {
            assert_eq!(trace(&z, threads), serial, "threads={threads}");
        }
        // Damage: a corrupt block in the middle, a truncated block, trailing garbage.
        let second = u16::from_le_bytes([z[16], z[17]]) as usize + 1;
        let mut corrupt = z.clone();
        corrupt[second * 20 + 40] ^= 0x55;
        let mut garbage = z[..z.len() - EOF_BLOCK.len()].to_vec();
        garbage.extend_from_slice(b"not bgzf at all, but long enough");
        for bad in [corrupt, z[..z.len() / 2].to_vec(), garbage] {
            let serial = trace(&bad, 0);
            assert!(serial.2.is_err());
            for threads in [1, 4] {
                assert_eq!(trace(&bad, threads), serial, "threads={threads}");
            }
        }
    }

    #[test]
    fn lines() {
        let z = compress(b"@HD\tVN:1.6\r\nabc\nlast").unwrap();
        let mut r = Reader::new(&z[..]);
        let mut l = Vec::new();
        assert_eq!(r.peek().unwrap(), Some(b'@'));
        assert!(r.getline(&mut l).unwrap());
        assert_eq!(l, b"@HD\tVN:1.6");
        assert!(r.getline(&mut l).unwrap());
        assert_eq!(l, b"abc");
        assert_eq!(r.tell(), 16);
        assert!(r.getline(&mut l).unwrap());
        assert_eq!(l, b"last");
        assert!(!r.getline(&mut l).unwrap());
    }
}
